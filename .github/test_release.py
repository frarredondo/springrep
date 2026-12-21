# SPDX-License-Identifier: MIT OR Apache-2.0
"""Use a local bare remote; never call GitHub or crates.io."""

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import release as r


class Release(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        self.enterContext(patch.dict(os.environ, {
            "GITHUB_REPOSITORY": r.REPO, "GITHUB_REF": "refs/heads/main",
            "GITHUB_OUTPUT": "", "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_ALLOW_PROTOCOL": "file",
        }))
        r.git("init", "-q", "--bare", "remote")
        r.git("init", "-q", "-b", "main", "work")
        os.chdir("work")
        r.git("remote", "add", "origin", "../remote")
        r.git("config", "user.email", "release@example.org")
        r.git("config", "user.name", "Release test")
        Path("Cargo.toml").write_text('[package]\nname = "springrep"\nversion = "2.4.0"\n')
        Path("Cargo.lock").write_text('version = 4\n[[package]]\nname = "springrep"\nversion = "2.4.0"\n')
        Path("CHANGELOG.md").write_text("# Changelog\n\n## Unreleased\n\nA fix.\n\n## 2.4.0\n\nOld.\n")
        Path(".github").mkdir()
        Path(".github/pull_request_template.md").write_text("## Provenance\n- [ ] Test")
        self.old = self.commit()
        for path, text in r.bumped("HEAD", "2.4.0", "2.5.0").items():
            Path(path).write_text(text)
        self.bump = self.commit()
        Path("CHANGELOG.md").write_text(Path("CHANGELOG.md").read_text().replace(
            "## Unreleased\n", "## Unreleased\n\nNext fix.\n"))
        self.main = self.commit()
        self.tags = {"2.4.0": self.old}
        self.releases = {"2.4.0": {"draft": False, "prerelease": False}}
        self.rows = {"2.4.0": self.old}
        self.enterContext(patch.object(r, "github_state", return_value=(self.tags, self.releases)))
        self.enterContext(patch.object(r, "registry", return_value=self.rows))
        self.enterContext(patch.object(r, "published_commit", side_effect=lambda v, row: row))
        self.enterContext(patch.object(r, "download", side_effect=AssertionError("network")))
        self.api = self.enterContext(patch.object(r, "api", return_value=[]))

    def commit(self):
        r.git("add", ".")
        r.git("commit", "-qm", "fixture")
        r.git("push", "-q", "origin", "main")
        return r.git("rev-parse", "HEAD")

    def complete(self):
        self.tags["2.5.0"] = self.rows["2.5.0"] = self.bump
        self.releases["2.5.0"] = self.releases["2.4.0"]

    def declare(self, version):
        for path in ("Cargo.toml", "Cargo.lock"):
            text = Path(path).read_text().replace(r.manifest("HEAD"), version)
            Path(path).write_text(text)
        Path("api.rs").write_text(f"// New API for {version}\n")
        self.commit()

    def prepare(self, version):
        state, _, published = r.plan(version)
        self.assertEqual((state, published), ("propose", "2.5.0"))
        changes = r.bumped("HEAD", published, version)
        for path, text in changes.items():
            Path(path).write_text(text)
        return self.commit(), set(changes)

    def test_declared_version_needs_only_notes_and_includes_later_fixes(self):
        self.complete()
        self.declare("2.6.0")
        Path("fix.rs").write_text("// Later fix\n")
        fix = self.commit()
        for target in ("2.5.0", "2.5.1", "2.7.0"):
            with self.subTest(target=target), self.assertRaises(SystemExit):
                r.plan(target)
        release, paths = self.prepare("2.6.0")
        self.assertEqual(paths, {"CHANGELOG.md"})
        self.assertEqual(r.git("rev-parse", release + "^"), fix)
        Path("fix.rs").write_text("// Not in this release\n")
        self.commit()
        self.assertEqual(r.plan("2.6.0"), ("finish", release, "2.5.0"))
        with self.assertRaises(SystemExit):
            r.plan("3.0.0")
        self.tags["2.6.0"] = self.rows["2.6.0"] = release
        self.releases["2.6.0"] = self.releases["2.5.0"]
        self.assertEqual(r.plan("2.6.0"), ("done", release, "2.5.0"))
        self.assertEqual(r.plan("2.7.0")[0], "propose")

    def test_skip_unpublished_minor_in_release_pr(self):
        self.complete()
        self.declare("2.6.0")
        release, paths = self.prepare("3.0.0")
        self.assertEqual(paths, {"Cargo.toml", "Cargo.lock", "CHANGELOG.md"})
        self.assertEqual(r.manifest(release), "3.0.0")
        self.assertNotIn("## 2.6.0", r.read(release, "CHANGELOG.md"))
        self.assertEqual(r.plan("3.0.0"), ("finish", release, "2.5.0"))

    def test_skip_unpublished_minor_in_source_pr(self):
        self.complete()
        self.declare("2.6.0")
        self.declare("3.0.0")
        for target in ("2.6.0", "3.0.1", "4.0.0"):
            with self.subTest(target=target), self.assertRaises(SystemExit):
                r.plan(target)
        release, paths = self.prepare("3.0.0")
        self.assertEqual(paths, {"CHANGELOG.md"})
        self.assertEqual(r.plan("3.0.0"), ("finish", release, "2.5.0"))

    def test_declaration_does_not_authorize_a_jump_or_a_tag(self):
        self.complete()
        self.declare("2.7.0")
        with self.assertRaises(SystemExit):
            r.plan("2.7.0")
        self.tags["2.7.0"] = r.git("rev-parse", "HEAD")
        with self.assertRaises(SystemExit):
            r.plan("3.0.0")

    def test_interrupted_release_precedes_new_declaration(self):
        self.complete()
        self.declare("2.6.0")
        release, _ = self.prepare("2.6.0")
        self.declare("3.0.0")
        with self.assertRaisesRegex(SystemExit, "Finish 2.6.0 first"):
            r.plan("3.0.0")
        self.assertEqual(r.plan("2.6.0"), ("finish", release, "2.5.0"))

    def test_changelog_only_pr_is_reviewed_and_reusable(self):
        self.complete()
        self.declare("2.6.0")
        r.plan("2.6.0")
        base = r.git("rev-parse", "HEAD")
        prs = []

        def pulls(path, *fields):
            if path == "pulls":
                self.assertFalse(prs)
                head = r.git("rev-parse", "HEAD")
                self.assertEqual(r.git("diff", "--name-only", base, head), "CHANGELOG.md")
                prs.append({"number": 8, "state": "open", "html_url": "local",
                            "head": {"repo": {"full_name": r.REPO}, "sha": head}})
                return prs[0]
            return prs

        self.api.side_effect = pulls
        first = r.proposal("2.6.0", "2.5.0")
        self.assertEqual(first, (8, r.git("rev-parse", "HEAD"), base))
        self.assertEqual(r.proposal("2.6.0", "2.5.0"), first)
        Path("api.rs").write_text("// Changed after preparation\n")
        r.git("commit", "-qam", "extra change")
        with self.assertRaises(SystemExit):
            r.verify_bump(base, "HEAD", "2.6.0")

    def test_versions(self):
        for target in ("2.5.1", "2.6.0", "3.0.0"):
            r.check_step("2.5.0", target)
        for target in ("2.4.9", "2.5.0", "2.5.2", "2.6.1", "2.7.0", "3.1.0",
                       "4.0.0", "v2.6.0", "2.06.0", "2.6.0-rc1", "2.6.0\n", "2.6.0+build"):
            with self.subTest(target=target), self.assertRaises(SystemExit):
                r.check_step("2.5.0", target)

    def test_resume_at_original_bump_or_noop(self):
        for tagged, released, published in ((False, False, False), (True, False, False),
                                            (True, True, False), (False, False, True),
                                            (True, False, True), (True, True, True)):
            with self.subTest(tagged=tagged, released=released, published=published):
                self.complete()
                for present, where in ((tagged, self.tags), (released, self.releases),
                                       (published, self.rows)):
                    if not present:
                        del where["2.5.0"]
                state, commit, old = r.plan("2.5.0")
                self.assertEqual((commit, old), (self.bump, "2.4.0"))
                if tagged and released and published:
                    self.assertEqual(state, "done")
                    self.assertEqual(r.plan("2.6.0")[0], "propose")
                else:
                    self.assertEqual(state, "finish")
                    with self.assertRaises(SystemExit):
                        r.plan("2.6.0")

    def test_refuse_conflicts(self):
        for where, value in ((self.tags, self.main), (self.rows, self.old),
                             (self.releases, {"draft": True, "prerelease": False})):
            self.complete()
            where["2.5.0"] = value
            with self.assertRaises(SystemExit):
                r.plan("2.5.0")
        self.complete()
        self.tags["2.6.0"] = self.main
        with self.assertRaises(SystemExit):
            r.plan("2.6.0")

    def test_reuse_branch_and_pr_without_pushing(self):
        self.complete()
        r.plan("2.5.1")
        self.api.side_effect = [[], {"number": 7, "html_url": "local", "head": {
            "repo": {"full_name": r.REPO}, "sha": "wrong"}}]
        with self.assertRaisesRegex(SystemExit, "branch changed"):
            r.proposal("2.5.1", "2.5.0")
        head = r.git("rev-parse", "HEAD")
        self.assertEqual(r.manifest(head), "2.5.1")
        self.assertIn("## 2.5.1\n\nNext fix.", r.read(head, "CHANGELOG.md"))
        self.api.side_effect = [[{"state": "open", "number": 7, "html_url": "local",
                                 "head": {"repo": {"full_name": r.REPO}, "sha": head}}]]
        self.assertEqual(r.proposal("2.5.1", "2.5.0"), (7, head, self.main))
        Path("extra.rs").write_text("unexpected")
        r.git("add", "extra.rs")
        r.git("commit", "-qm", "unreviewed")
        with self.assertRaises(SystemExit):
            r.verify_bump(self.main, "HEAD", "2.5.1")

    def test_release_recreates_only_missing_github_release(self):
        self.complete()
        del self.releases["2.5.0"]
        os.environ["EXPECTED_BUMP"] = self.bump
        commands = []
        original = r.run

        def record(*args):
            if args[0] == "gh":
                commands.append(args)
                self.releases["2.5.0"] = self.releases["2.4.0"]
                return "local"
            return original(*args)

        with patch.object(sys, "argv", ["release.py", "release", "2.5.0"]), \
                patch.object(r, "run", side_effect=record), patch.object(r, "output") as out:
            r.main()
            self.assertEqual(len(commands), 1)
            self.assertEqual(commands[0][:4], ("gh", "release", "create", "2.5.0"))
            self.assertIn(self.bump, commands[0])
            self.assertNotIn("publish", [c.args[0] for c in out.call_args_list])

    def test_publish_only_from_original_bump(self):
        self.complete()
        del self.rows["2.5.0"]
        original = r.run

        def fake_build(*args):
            if args[0] == "cargo":
                self.assertEqual(args, ("cargo", "build", "--release", "--locked"))
                self.assertEqual(r.git("rev-parse", "HEAD"), self.bump)
                return ""
            return original(*args)

        with patch.object(sys, "argv", ["release.py", "build", "2.5.0"]), \
                patch.object(r, "output") as out, patch.object(r, "run", side_effect=fake_build) as calls:
            os.environ["EXPECTED_BUMP"] = self.main
            with self.assertRaises(SystemExit):
                r.main()
            os.environ["EXPECTED_BUMP"] = self.bump
            r.main()
            calls.assert_any_call("cargo", "build", "--release", "--locked")
            out.assert_called_with("publish", self.bump)

    def test_missing_tag_created_once(self):
        original = r.run

        def create(path, *fields):
            self.assertEqual(path, "git/refs")
            self.assertIn("ref=refs/tags/2.5.0", fields)
            self.assertIn(f"sha={self.bump}", fields)
            self.tags["2.5.0"] = self.bump

        def create_release(*args):
            if args[0] == "gh":
                self.assertEqual(self.tags["2.5.0"], self.bump)
                self.assertNotIn("2.5.0", self.releases)
                self.releases["2.5.0"] = self.releases["2.4.0"]
                return "local"
            return original(*args)

        self.api.side_effect = create
        os.environ["EXPECTED_BUMP"] = self.bump
        with patch.object(sys, "argv", ["release.py", "release", "2.5.0"]), \
                patch.object(r, "run", side_effect=create_release), patch.object(r, "output") as out:
            r.main()
            r.main()
            self.api.assert_called_once()
            out.assert_called_with("publish", self.bump)

    def test_stale_approval(self):
        review = {"state": "APPROVED", "commit": {"oid": "original"}}
        response = {"data": {"repository": {"pullRequest": {"latestReviews": {"nodes": [review]}}}}}
        with patch.object(r, "run", return_value=r.json.dumps(response)):
            self.assertTrue(r.approved(42, "original"))
            self.assertFalse(r.approved(42, "new"))

    def test_ci_and_review_gates(self):
        pr = {"state": "OPEN", "isDraft": False, "headRefOid": "head", "baseRefName": "main",
              "baseRefOid": "base", "reviewDecision": "APPROVED", "mergeStateStatus": "CLEAN",
              "mergeable": "MERGEABLE", "statusCheckRollup": [{"conclusion": "SUCCESS"}]}
        self.assertTrue(r.ready(pr, "head", "base"))
        for update in ({"reviewDecision": "REVIEW_REQUIRED"}, {"mergeStateStatus": "BLOCKED"},
                       {"statusCheckRollup": []}, {"statusCheckRollup": [{"conclusion": ""}]}):
            self.assertFalse(r.ready(pr | update, "head", "base"))
        for update in ({"headRefOid": "changed"}, {"baseRefOid": "changed"},
                       {"statusCheckRollup": [{"conclusion": "FAILURE"}]}):
            with self.assertRaises(SystemExit):
                r.ready(pr | update, "head", "base")


if __name__ == "__main__":
    unittest.main()
