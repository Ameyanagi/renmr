"""Release safety checks run without GitHub credentials or native builds."""
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest
import zipfile

import yaml

ROOT = Path(__file__).resolve().parents[2]
VERSION = tomllib.loads((ROOT / "Cargo.toml").read_text())["workspace"]["package"]["version"]
TAG = f"v{VERSION}"
PLATFORMS = {"web", "linux-x86_64", "windows-x86_64", "macos-arm64", "macos-x86_64"}
SHA = "0123456789abcdef" * 2 + "01234567"


class Distribution(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.dist = self.root / "dist"
        self.dist.mkdir()
        self.script = self.root / "scripts/verify-release.py"
        self.script.parent.mkdir()
        shutil.copyfile(ROOT / "scripts/verify-release.py", self.script)
        shutil.copyfile(ROOT / "Cargo.toml", self.root / "Cargo.toml")
        self.notes = self.root / f".github/release-notes/{TAG}.md"
        self.notes.parent.mkdir(parents=True)
        self.notes.touch()
        (self.root / "docs").mkdir()
        (self.root / "docs/ReNMR-DE.html").write_bytes(b"offline tutorial")

    def verify(self, *args, valid=True):
        p = subprocess.run([sys.executable, self.script, *(args or [TAG]), self.dist],
                           text=True, capture_output=True)
        self.assertEqual(p.returncode == 0, valid, p.stderr)
        return p.stderr

    def create_archives(self, dev=False):
        for platform in PLATFORMS:
            prefix = f"ReNMR-{'dev-0123456789ab' if dev else TAG}-{platform}"
            with zipfile.ZipFile(self.dist / f"{prefix}.zip", "w") as package:
                executable = {"linux-x86_64": "renmr", "windows-x86_64": "renmr.exe",
                              "web": "ReNMR.html"}.get(platform, "ReNMR.app/Contents/MacOS/ReNMR")
                package.writestr(f"{prefix}/{executable}", platform)
                if dev:
                    package.writestr(f"{prefix}/ReNMR-DE.html", b"offline tutorial")
                    package.writestr(f"{prefix}/COMMIT.txt", SHA + "\n")

    def assert_manifest(self, *args):
        self.verify(*args)
        self.verify(*args)
        expected = [f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}"
                    for path in sorted(self.dist.glob("*.zip"))]
        self.assertEqual((self.dist / "SHA256SUMS").read_text().splitlines(), expected)

    def test_manifest_is_exact_and_repeatable(self):
        self.create_archives()
        self.assert_manifest()

    def test_dev_checksums_without_release_notes(self):
        self.notes.unlink()
        self.create_archives(dev=True)
        self.assert_manifest("--dev", SHA)

    def test_dev_rejects_wrong_commit_tutorial_and_directory(self):
        self.create_archives(dev=True)
        self.assertIn("SHA", self.verify("--dev", SHA[:12], valid=False))
        self.assertIn("COMMIT.txt", self.verify("--dev", SHA[:12] + "f" * 28, valid=False))
        prefix = "ReNMR-dev-0123456789ab-windows-x86_64"
        path = self.dist / f"{prefix}.zip"
        with zipfile.ZipFile(path, "a") as package:
            package.writestr("other/file", b"unexpected")
        self.assertIn("Unexpected directory", self.verify("--dev", SHA, valid=False))
        for page in (None, b"stale tutorial"):
            with zipfile.ZipFile(path, "w") as package:
                package.writestr(f"{prefix}/COMMIT.txt", SHA + "\n")
                package.writestr(f"{prefix}/renmr.exe", b"program")
                if page:
                    package.writestr(f"{prefix}/ReNMR-DE.html", page)
            self.assertIn("ReNMR-DE.html", self.verify("--dev", SHA, valid=False))
        with zipfile.ZipFile(path, "w") as package:
            package.writestr(f"{prefix}/COMMIT.txt", SHA + "\n")
            package.writestr(f"{prefix}/ReNMR-DE.html", b"offline tutorial")
        self.assertIn("renmr.exe", self.verify("--dev", SHA, valid=False))
        self.assertFalse((self.dist / "SHA256SUMS").exists())

    def test_rejects_wrong_version_missing_extra_or_corrupt_artifact(self):
        self.create_archives()
        self.assertIn(TAG, self.verify("v99.0.0", valid=False))
        self.notes.unlink()
        self.assertIn("Missing release notes", self.verify(valid=False))
        self.notes.touch()
        web = self.dist / f"ReNMR-{TAG}-web.zip"
        extra = self.dist / "unrelated.zip"
        extra.write_bytes(web.read_bytes())
        self.assertIn(extra.name, self.verify(valid=False))
        web.unlink()
        extra.unlink()
        self.assertIn(web.name, self.verify(valid=False))
        web.write_bytes(b"partial download")
        self.assertIn(web.name, self.verify(valid=False))
        self.assertFalse((self.dist / "SHA256SUMS").exists())

    def test_workflows_and_notes_match_the_packages(self):
        workflow = ROOT / ".github/workflows"
        release = yaml.load((workflow / "release.yml").read_text(), Loader=yaml.BaseLoader)
        nightly = yaml.load((workflow / "nightly.yml").read_text(), Loader=yaml.BaseLoader)
        jobs = nightly["jobs"]
        self.assertEqual(nightly["permissions"], {"contents": "read"})
        self.assertTrue(all("permissions" not in job for job in jobs.values()))
        self.assertEqual(nightly["on"]["schedule"], [{"cron": "17 18 * * *"}])
        self.assertIn("workflow_dispatch", nightly["on"])
        self.assertIn("workflow_call", nightly["on"])
        self.assertEqual({x["platform"] for x in jobs["build"]["strategy"]["matrix"]["include"]},
                         PLATFORMS)
        self.assertIn("checks", jobs["build"]["needs"])
        self.assertEqual(jobs["checks"]["uses"], "./.github/workflows/checks.yml")
        self.assertEqual(jobs["build"]["env"]["RENMR_DEV_REVISION"],
                         "${{ github.ref_type != 'tag' && github.sha || '' }}")
        self.assertIn('verify-release.py "$GITHUB_REF_NAME"', str(jobs["changes"]["steps"]))
        self.assertEqual(jobs["verify"]["needs"], "build")
        self.assertIn("--dev", str(jobs["build"]["steps"]))
        self.assertIn("--dev", str(jobs["verify"]["steps"]))
        self.assertIn("sha256sum -c SHA256SUMS", str(jobs["verify"]["steps"]))
        jobs = release["jobs"]
        self.assertEqual(jobs["packages"]["uses"], "./.github/workflows/nightly.yml")
        self.assertEqual(jobs["publish"]["needs"], "packages")
        self.assertEqual(jobs["publish"]["if"],
                         "github.event_name == 'push' && startsWith(github.ref, 'refs/tags/v')")
        self.assertIn("workflow_dispatch", release["on"])
        self.assertEqual(release["permissions"], {"contents": "read"})
        self.assertEqual(jobs["publish"]["permissions"]["contents"], "write")
        self.assertIn("--draft", str(jobs["publish"]["steps"]))
        self.assertTrue((ROOT / f".github/release-notes/{TAG}.md").is_file())

    def test_pages_is_read_only_on_pull_requests(self):
        pages = yaml.load((ROOT / ".github/workflows/pages.yml").read_text(), Loader=yaml.BaseLoader)
        self.assertIn("pull_request", pages["on"])
        self.assertEqual(pages["permissions"], {"contents": "read"})
        self.assertIn("refs/heads/main", pages["jobs"]["deploy"]["if"])
        self.assertIn("pull_request", pages["jobs"]["deploy"]["if"])

    def test_pages_keeps_the_pinned_app_with_the_guides(self):
        pages = yaml.load((ROOT / ".github/workflows/pages.yml").read_text(), Loader=yaml.BaseLoader)
        build = pages["jobs"]["build"]
        self.assertRegex(build["env"]["RENMR_DEV_REVISION"], r"^[0-9a-f]{40}$")
        steps = build["steps"]
        checkout = next(step for step in steps if step.get("with", {}).get("path") == "dev-source")
        self.assertEqual(checkout["with"]["ref"], "${{ env.RENMR_DEV_REVISION }}")
        self.assertEqual(checkout["with"]["persist-credentials"], "false")
        compile_step = next(step for step in steps if step.get("working-directory") == "dev-source")
        self.assertEqual(compile_step["if"], checkout["if"])
        self.assertIn(pages["jobs"]["deploy"]["if"], checkout["if"])
        self.assertIn("scripts/check-web.py", compile_step["run"])
        self.assertIn("target/pages/dev", compile_step["run"])
        self.assertIn("actions/upload-pages-artifact@", steps[-1]["uses"])
        self.assertEqual(steps[-1]["with"]["path"], "target/pages")
