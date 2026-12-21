# SPDX-License-Identifier: MIT OR Apache-2.0
"""Release springrep. Run in a disposable full checkout; see doc/releasing.md."""

import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tarfile
import time
import tomllib
import urllib.request
from pathlib import Path

REPO = "springcraft-ai/springrep"
MAIN = "refs/remotes/origin/main"
VERSION = re.compile(r"(?:0|[1-9][0-9]{0,19})(?:\.(?:0|[1-9][0-9]{0,19})){2}")


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def number(text):
    require(VERSION.fullmatch(text), "Expected a stable version like 2.6.0 (no v prefix)")
    parts = tuple(map(int, text.split(".")))
    require(max(parts) < 2**64, "Version component too large")
    return parts


def check_step(old, new):
    a, b, c = number(old)
    require(number(new) in {(a, b, c + 1), (a, b + 1, 0), (a + 1, 0, 0)},
            f"{old} -> {new} is not a single patch, minor or major bump")


def run(*args):
    return subprocess.check_output(args, text=True).rstrip("\n")


def git(*args):
    return run("git", *args)


def api(path, *args):
    return json.loads(run("gh", "api", f"repos/{REPO}/{path}", *args))


def output(key, value):
    print(f"{key}: {value}", flush=True)
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as f:
            print(f"{key}={value}", file=f)


def read(ref, path):
    return subprocess.check_output(["git", "show", f"{ref}:{path}"], text=True)


def manifest(ref):
    package = tomllib.loads(read(ref, "Cargo.toml"))["package"]
    version = package["version"]
    number(version)
    lock = tomllib.loads(read(ref, "Cargo.lock"))
    require(package["name"] == "springrep" and
            lock["package"] == [{"name": "springrep", "version": version}],
            f"{ref}: unexpected package or inconsistent lockfile")
    return version


def version_files(base, old, new):
    declared = manifest(base)
    require(number(old) <= number(declared) <= number(new),
            f"Cannot release {new} from declared version {declared} after {old}")
    if declared == new:
        return {}
    result = {}
    for path in ("Cargo.toml", "Cargo.lock"):
        text = read(base, path)
        line = f'version = "{declared}"'
        require(text.count(line) == 1, f"Unexpected version lines in {path}")
        result[path] = text.replace(line, f'version = "{new}"')
    return result


def latest_heading(ref):
    # A source PR can change Cargo's version. Only a release PR rolls Unreleased.
    headings = re.findall(r"^## (.+)$", read(ref, "CHANGELOG.md"), re.MULTILINE)
    require(len(headings) >= 2 and headings[0] == "Unreleased", "Missing changelog headings")
    number(headings[1])
    return headings[1]


def bumped(base, old, new):
    result = version_files(base, old, new)
    log = read(base, "CHANGELOG.md")
    heading = "## Unreleased\n\n"
    require(log.count(heading) == 1 and f"## {new}\n" not in log,
            "Unexpected changelog headings")
    history = f"## {old}\n"
    require(log.startswith("# Changelog\n\n" + heading) and log.count(history) == 1,
            "Missing previous changelog entry")
    notes = log.split(heading)[1].split(history)[0].strip()
    if not notes:
        notes = f"[Changes since {old}](https://github.com/{REPO}/compare/{old}...{new})."
    result["CHANGELOG.md"] = (f"# Changelog\n\n{heading}## {new}\n\n{notes}\n\n"
                              + history + log.split(history)[1])
    return result


def verify_bump(base, commit, new):
    old = latest_heading(base)
    check_step(old, new)
    require(manifest(commit) == new, "Wrong release version")
    expected = version_files(base, old, new)
    require(set(git("diff", "--name-only", base, commit).splitlines()) == {*expected, "CHANGELOG.md"},
            "Release must change only the changelog and any necessary version lines")
    require(not git("diff", "--summary", base, commit), "Unexpected file mode or rename")
    for path, text in expected.items():
        require(read(commit, path) == text, f"Unexpected change to {path}")
    # A reviewer may expand the release notes before approving the PR.
    log = read(commit, "CHANGELOG.md")
    prefix = f"# Changelog\n\n## Unreleased\n\n## {new}\n\n"
    history = f"## {old}\n"
    notes, _, prior = log[len(prefix):].partition(history)
    require(log.startswith(prefix) and notes.strip() and not re.search(r"^## ", notes, re.MULTILINE)
            and log.count(history) == 1 and prior == read(base, "CHANGELOG.md").partition(history)[2],
            "Missing release notes, duplicate heading or changed release history")
    return old


def download(url):
    request = urllib.request.Request(url, headers={
        "User-Agent": f"springrep-release (https://github.com/{REPO})",
        "Cache-Control": "no-cache",
    })
    with urllib.request.urlopen(request, timeout=30) as response:
        return response.read()


def registry():
    data = download("https://index.crates.io/sp/ri/springrep")
    rows = {v["vers"]: v for v in map(json.loads, data.splitlines())}
    require(rows, "Empty registry response")
    return rows


def published_commit(version, row):
    require(not row["yanked"], f"{version} was yanked; resolve manually")
    name = f"springrep-{version}"
    data = download(f"https://static.crates.io/crates/springrep/{name}.crate")
    require(hashlib.sha256(data).hexdigest() == row["cksum"], "Registry checksum mismatch")
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        info = json.load(archive.extractfile(f"{name}/.cargo_vcs_info.json"))
    require(not info["git"].get("dirty") and info["path_in_vcs"] == "",
            "Published crate was not built from a clean repository root")
    return info["git"]["sha1"]


def github_state():
    tags = {}
    for line in git("ls-remote", "--tags", "origin").splitlines():
        sha, ref = line.split()
        tag = ref.removeprefix("refs/tags/").removesuffix("^{}")
        require(not (tag.startswith("v") and VERSION.fullmatch(tag[1:])),
                f"Unexpected version tag {tag}; check for a duplicate")
        if VERSION.fullmatch(tag):
            tags[tag] = sha  # peeled target follows an annotated tag
    pages = json.loads(run("gh", "api", "--paginate", "--slurp",
                           f"repos/{REPO}/releases?per_page=100"))
    releases = {}
    for release in (r for page in pages for r in page):
        tag = release["tag_name"]
        if VERSION.fullmatch(tag):
            require(tag not in releases, f"Duplicate release for {tag}")
            releases[tag] = release
    return tags, releases


def pending(target):
    branch = f"release/v{target}"
    owner = REPO.split("/")[0]
    prs = api(f"pulls?state=all&base=main&head={owner}:{branch}")
    require(not prs or (len(prs) == 1 and prs[0]["state"] == "open"),
            "Release PR closed or ambiguous; resolve manually")
    if not git("ls-remote", "--heads", "origin", f"refs/heads/{branch}"):
        require(not prs, "Open PR has no branch")
        return None, None
    git("fetch", "--no-tags", "origin", f"refs/heads/{branch}")
    head = git("rev-parse", "FETCH_HEAD")
    base = git("rev-parse", MAIN)
    require(git("merge-base", base, head) == base,
            "Release branch is stale; update it and get a fresh review")
    verify_bump(base, head, target)
    if prs:
        require(prs[0]["head"]["sha"] == head and prs[0]["head"]["repo"]["full_name"] == REPO,
                "Release branch changed")
        print("Reuse", prs[0]["html_url"])
    else:
        print("Reuse branch", branch)
    return head, prs[0] if prs else None


def plan(target):
    number(target)
    git("fetch", "--no-tags", "origin", f"refs/heads/main:{MAIN}")
    declared = manifest(MAIN)
    current = latest_heading(MAIN)
    require(number(declared) >= number(current), "Manifest is behind the changelog")
    # Pin retries to the commit that introduced the release heading, not an earlier
    # API change that set Cargo's version or a later fix on main.
    bump = git("log", "--first-parent", "-1", "--format=%H", "-G", f"^## {re.escape(current)}$",
               MAIN, "--", "CHANGELOG.md")
    require(bump, "Cannot identify the release commit on main")
    previous = verify_bump(bump + "^", bump, current)
    tags, releases = github_state()
    rows = registry()
    published = max(rows, key=number)
    require(max(map(number, tags.keys() | releases.keys() | rows.keys())) <= number(current),
            "A newer tag, release or crate already exists; reconcile it with main")
    tag = tags.get(current)
    release = releases.get(current)
    require(not tag or tag == bump, f"Tag {current} points at the wrong commit")
    require(not release or (tag and not release["draft"] and not release["prerelease"]),
            "Existing release is a draft, prerelease or has no matching tag")
    if current in rows:
        require(published_commit(current, rows[current]) == bump,
                "Published crate came from a different commit")
    else:
        require(previous == published and tags.get(previous) and previous in releases
                and not releases[previous]["draft"] and not releases[previous]["prerelease"],
                "Previous release incomplete; resolve it first")
        require(published_commit(previous, rows[previous]) == tags[previous],
                "Previous crate and tag disagree")
    missing = [name for name, present in (("tag", tag), ("GitHub release", release),
                                        ("crate", current in rows)) if not present]
    # Only an interrupted release can finish behind a later declaration.
    if target == current and missing:
        print(f"Resume {current} at {bump}: missing {', '.join(missing)}")
        return "finish", bump, previous
    require(number(target) >= number(declared),
            f"Requested {target} is below declared version {declared}")
    if current != target:
        require(not missing, f"Finish {current} first: missing {', '.join(missing)}")
        check_step(published, target)
        changes = bumped(MAIN, published, target)
        pending(target)
        print(f"Propose {published} -> {target} from {git('rev-parse', MAIN)} "
              f"(declared {declared}; update {', '.join(changes)})")
        return "propose", "", published
    print(f"{current} at {bump}: complete")
    return "done", bump, previous


def proposal(target, old):
    branch = f"release/v{target}"
    base = git("rev-parse", MAIN)
    title = (f"[release] Prepare springrep v{target}" if manifest(base) == target
             else f"[release] Bump springrep to v{target}")
    head, pr = pending(target)
    if not head:
        git("switch", "--detach", base)
        changes = bumped(base, old, target)
        for path, content in changes.items():
            Path(path).write_text(content)
        git("add", "--", *sorted(changes))
        git("diff", "--cached", "--check")
        git("-c", "user.name=github-actions[bot]", "-c",
            "user.email=41898282+github-actions[bot]@users.noreply.github.com",
            "commit", "-m", title)
        head = git("rev-parse", "HEAD")
        verify_bump(base, head, target)
        git("push", f"--force-with-lease=refs/heads/{branch}:", "origin",
            f"{head}:refs/heads/{branch}")
    if not pr:
        provenance = read(base, ".github/pull_request_template.md").split("## Provenance")[1]
        body = (f"## Summary\n\nPrepare springrep {target} following {old} and roll Unreleased "
                "into the changelog. Review the version and release notes before approving.\n\n"
                "## Test plan\n\n- [x] Verified manifest, lockfile and release diff.\n"
                "- CI runs the platform tests before merge.\n\n## Provenance"
                + provenance.replace("[ ]", "[x]"))
        pr = api("pulls", "-f", f"title={title}", "-f", f"body={body}",
                 "-f", f"head={branch}", "-f", "base=main")
    require(pr["head"]["sha"] == head and pr["head"]["repo"]["full_name"] == REPO,
            "Release branch changed")
    print(pr["html_url"], flush=True)
    return pr["number"], head, base


def ready(pr, head, base):
    require(pr["state"] == "OPEN" and not pr["isDraft"] and pr["headRefOid"] == head
            and pr["baseRefName"] == "main" and pr["baseRefOid"] == base,
            "Release PR or main changed; review and dispatch again")
    require(pr["mergeable"] != "CONFLICTING" and pr["reviewDecision"] != "CHANGES_REQUESTED",
            "Release PR needs attention")
    checks = pr["statusCheckRollup"]
    require(not any(c.get("conclusion") in {"FAILURE", "CANCELLED", "TIMED_OUT", "ACTION_REQUIRED"}
                    or c.get("state") in {"ERROR", "FAILURE"} for c in checks), "CI failed")
    return (pr["reviewDecision"] == "APPROVED" and pr["mergeStateStatus"] == "CLEAN"
            and pr["mergeable"] == "MERGEABLE" and checks
            and all(c.get("conclusion", c.get("state")) == "SUCCESS" for c in checks))


def approved(n, head):
    # gh pr view's latestReviews omits the commit, even when the review has one.
    query = """query($n:Int!) {
      repository(owner:"springcraft-ai", name:"springrep") {
        pullRequest(number:$n) { latestReviews(first:100) { nodes { state commit { oid } } } }
      }
    }"""
    data = json.loads(run("gh", "api", "graphql", "-f", f"query={query}", "-F", f"n={n}"))
    reviews = data["data"]["repository"]["pullRequest"]["latestReviews"]["nodes"]
    return any(r["state"] == "APPROVED" and r["commit"] and r["commit"]["oid"] == head
               for r in reviews)


def merge(target, old):
    n, head, base = proposal(target, old)
    deadline = time.monotonic() + 45 * 60
    while time.monotonic() < deadline:
        pr = json.loads(run("gh", "pr", "view", str(n), "-R", REPO, "--json",
                            "state,isDraft,headRefOid,baseRefName,baseRefOid,mergeable,"
                            "mergeStateStatus,reviewDecision,statusCheckRollup"))
        if ready(pr, head, base) and approved(n, head):
            require(plan(target)[0] == "propose" and git("rev-parse", MAIN) == base,
                    "Release state changed before merge")
            result = api(f"pulls/{n}/merge", "-X", "PUT", "-f", "merge_method=squash",
                         "-f", f"sha={head}")
            require(result["merged"], "Merge refused")
            git("fetch", "--no-tags", "origin", f"refs/heads/main:{MAIN}")
            require(git("rev-parse", result["sha"] + "^{tree}") == git("rev-parse", head + "^{tree}"),
                    "Merged tree differs from reviewed tree; inspect before resuming")
            output("merged", result["sha"])
            return
        time.sleep(30)
    raise SystemExit("Waiting for approval or CI timed out. Dispatch the same version to resume.")


def main():
    mode, target = sys.argv[1:]
    require(os.environ.get("GITHUB_REPOSITORY") == REPO and
            os.environ.get("GITHUB_REF") == "refs/heads/main", "Run on springrep main only")
    state, bump, old = plan(target)
    output("state", state)
    output("bump", bump)
    if mode == "plan" or state == "done":
        return
    if mode == "propose":
        require(state == "propose", "Release state changed; run again")
        merge(target, old)
        return
    require(state == "finish" and bump == os.environ.get("EXPECTED_BUMP", ""),
            "Version commit changed; run again")
    tags, releases = github_state()
    if mode == "release":
        if target not in tags:
            api("git/refs", "-f", f"ref=refs/tags/{target}", "-f", f"sha={bump}")
        require(github_state()[0].get(target) == bump, "Tag does not match bump")
        if target not in releases:
            print(run("gh", "release", "create", target, "-R", REPO, "--verify-tag",
                      "--target", bump, "--title", f"v{target}", "--generate-notes",
                      "--notes-start-tag", old))
        state, actual, _ = plan(target)
        require(actual == bump and target in github_state()[1], "Could not verify GitHub release")
        if state == "finish":
            output("publish", bump)
    elif mode == "build":
        require(tags.get(target) == bump and target in releases, "GitHub release not ready")
        git("switch", "--detach", bump)
        require(not git("status", "--porcelain"), "Dirty release checkout")
        run("cargo", "build", "--release", "--locked")
        require(not git("status", "--porcelain") and git("rev-parse", "HEAD") == bump,
                "Build changed checkout")
        state, actual, _ = plan(target)
        tags, releases = github_state()
        require(actual == bump and tags.get(target) == bump and target in releases,
                "Tag or release changed during the build")
        if state == "finish":
            output("publish", bump)
    else:
        raise SystemExit("Unknown release mode")


if __name__ == "__main__":
    main()
