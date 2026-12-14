"""Test the release CLI with small stand-ins for the build outputs."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

SHA = "0123456789abcdef" * 2 + "01234567"


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.script = self.root / "scripts/package-release.py"
        self.script.parent.mkdir()
        shutil.copyfile(Path(__file__).parents[1] / self.script.name, self.script)
        self.script.with_name("notices.py").write_text(
            "import sys, pathlib\n"
            "pathlib.Path(sys.argv[2]).write_text(sys.argv[1])\n"
        )
        (self.root / "Cargo.toml").write_text('[workspace.package]\nversion = "2.3.4"\n')
        for name in ("LICENSE-MIT", "LICENSE-APACHE"):
            (self.root / name).write_text(name)
        self.release = self.root / "target/release"
        self.release.mkdir(parents=True)
        (self.release / "unrelated").touch()
        self.tutorial = self.root / "docs/ReNMR-DE.html"
        self.tutorial.parent.mkdir()
        self.tutorial.write_bytes(b"offline tutorial")

    def package(self, platform, executable, notices, extras=None):
        for version, args in [("v2.3.4", []), ("dev-0123456789ab", ["--dev", SHA])]:
            subprocess.run([sys.executable, self.script, platform, *args], check=True, cwd=self.root)
            prefix = f"ReNMR-{version}-{platform}"
            files = {"LICENSE-MIT": b"LICENSE-MIT", "LICENSE-APACHE": b"LICENSE-APACHE",
                     "NOTICES.txt": notices, executable: b"program", **(extras or {})}
            if args:
                files["ReNMR-DE.html"] = b"offline tutorial"
                files["COMMIT.txt"] = f"{SHA}\n".encode()
            with ZipFile(self.root / "target/dist" / f"{prefix}.zip") as archive:
                self.assertCountEqual(archive.namelist(), [f"{prefix}/{name}" for name in files])
                for name, content in files.items():
                    self.assertEqual(archive.read(f"{prefix}/{name}"), content)
                if os.name == "posix" and not executable.endswith((".exe", ".html")):
                    self.assertTrue(archive.getinfo(f"{prefix}/{executable}").external_attr >> 16 & 0o111)

    def test_native(self):
        for platform, name, triple in [
            ("windows-x86_64", "renmr.exe", b"x86_64-pc-windows-msvc"),
            ("linux-x86_64", "renmr", b"x86_64-unknown-linux-gnu"),
        ]:
            with self.subTest(platform=platform):
                binary = self.release / name
                binary.write_bytes(b"program")
                binary.chmod(0o755)
                self.package(platform, name, triple)

    def test_macos_preserves_signed_bundle(self):
        app = "ReNMR.app/Contents/"
        name = app + "MacOS/ReNMR"
        extras = {app + "_CodeSignature/CodeResources": b"signature",
                  app + "Info.plist": b"metadata",
                  app + "Resources/NOTICES.txt": b"signed notices"}
        for path, content in {name: b"program", **extras}.items():
            (self.release / path).parent.mkdir(parents=True, exist_ok=True)
            (self.release / path).write_bytes(content)
        (self.release / name).chmod(0o755)
        for platform in ("macos-arm64", "macos-x86_64"):
            with self.subTest(platform=platform):
                self.package(platform, name, b"signed notices", extras)

    def test_web_ships_standalone_html(self):
        pkg = self.root / "web/pkg"
        pkg.mkdir(parents=True)
        (pkg / "ReNMR.html").write_bytes(b"program")
        (pkg / "NOTICES.txt").write_bytes(b"web notices")
        (pkg / "renmr_bg.wasm").touch()
        self.package("web", "ReNMR.html", b"web notices")

    def test_missing_input_fails_without_publishing_an_archive(self):
        result = subprocess.run([sys.executable, self.script, "linux-x86_64"],
                                cwd=self.root, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"renmr", result.stderr)
        self.assertFalse(list((self.root / "target/dist").glob("*.zip")))

    def test_dev_requires_full_commit_and_tutorial(self):
        (self.release / "renmr").write_bytes(b"program")
        self.tutorial.unlink()
        for sha, error in [(SHA[:12], b"SHA"), ("z" * 40, b"SHA"), (SHA, b"ReNMR-DE.html")]:
            with self.subTest(sha=sha):
                result = subprocess.run([sys.executable, self.script, "linux-x86_64", "--dev", sha],
                                        cwd=self.root, capture_output=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)
                self.assertFalse(list((self.root / "target/dist").glob("*.zip")))
