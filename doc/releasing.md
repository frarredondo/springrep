# Releasing springrep

Use **Actions → Release → Run workflow** on `main`. Enter a stable version without a `v`.
Leave **Show the plan** checked for a read-only preview. Check the version and the changes
under `Unreleased` before running again with the box unchecked.

```sh
gh workflow run release.yml --ref main -f version=2.6.0
gh workflow run release.yml --ref main -f version=2.6.0 -f dry_run=false
```

From `2.5.0` on crates.io, the only new versions are `2.5.1`, `2.6.0` and `3.0.0`. The
maintainer chooses the size of the bump. A source PR may already have raised the version in
both Cargo files for compatibility. Keep its notes under `Unreleased`. That version is a
lower bound, not a release: if it is `2.6.0`, you can release `2.6.0` or go straight to
`3.0.0`, but not `2.5.1` or `2.7.0`.

1. The workflow opens or reuses `release/v2.6.0`. It updates the Cargo files only if needed and
   puts the unreleased entries under `## 2.6.0`. If there are no entries it adds a comparison
   link instead. Review the notes and expand them on the branch if necessary.
2. A maintainer reviews and approves the exact PR head. The workflow waits up to 45 minutes
   for approval and green checks, then squash-merges through normal branch protection. It
   cannot approve the PR or bypass a failing check. A change to the PR or `main` stops the run.
3. It tags the merged release PR `2.6.0` and creates a GitHub release titled `v2.6.0` with
   generated notes. It builds that commit with `cargo build --release --locked`, then obtains
   a short-lived crates.io token and runs `cargo publish --locked`.

## Resume

Dispatch **the same version** again from `main`. Preview first. There is one release run at a
time. A failure leaves the completed steps in place.

| State | Next action |
| --- | --- |
| Branch pushed, no PR | Check the diff and open the PR. |
| PR open | Reuse it. If stale, update it against `main` and get a fresh review first. |
| Version declared by a source PR | Prepare the release notes on current `main` without bumping again. |
| Release PR merged | Recover the commit that added the version heading, even if `main` has moved. |
| Tag exists, release missing | Create the GitHub release at that tag. |
| GitHub release exists, crate missing | Build and publish the tagged commit. |
| Crate already published | Check the registry checksum and packaged Git commit; skip publication. |
| Everything matches | Exit successfully without writes. |

Finish a merged release PR before starting another. A closed, unmerged PR must be reopened
manually. Conflicting tags, a draft or prerelease, a yanked crate, a different packaged commit,
or a release heading added alongside source edits need investigation. Never move a published
tag to get past a check. If publication was interrupted, allow the crates.io index to catch up
before retrying.

## One-time maintainer setup

- Create GitHub environments `release` and `crates-io`, restricting deployments to the
  `main` branch only. Configure environment reviewers if desired.
- Install a private, organization-owned GitHub App on `springcraft-ai/springrep` only.
  Grant **Contents** and
  **Pull requests** read/write, **Checks** and **Commit statuses** read-only. Give it no
  ruleset bypass. Set `RELEASE_APP_CLIENT_ID` in the `release` environment to the App's
  client ID. No private key is needed.
- In the App's **Credentials → Workload federation**, create a GitHub Actions policy for
  `springcraft-ai/springrep`, workflow `.github/workflows/release.yml`, branch `main`,
  selected event `workflow_dispatch` only. Add the claim `environment_node_id` equal to the
  `release` environment's node ID so the publishing job cannot authenticate as the App.
  Get it with `gh api repos/springcraft-ai/springrep/environments/release --jq .node_id`.
  If the environment is recreated, update the policy. Using the App for the release PR lets
  ordinary PR CI run. Tagging and the GitHub release use the job's built-in token.
- In the `springrep` crate settings on crates.io, add a GitHub trusted publisher for owner
  `springcraft-ai`, repository `springrep`, workflow `release.yml`, environment `crates-io`.
  The environment name must match. No permanent registry token is needed.
- After merging the workflow, preview the already published version and a valid next version.
  Previews need only read access. Only a real run exercises the App's workload federation
  and the crates.io trusted publisher.

Run `python3 -B .github/test_release.py` with Python 3.11 or later to exercise the release
logic against disposable Git repositories without network access.
