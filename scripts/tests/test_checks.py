"""Check the shared quality gate without a GitHub runner."""
from pathlib import Path
import unittest

import yaml


WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/checks.yml"


class ChecksTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.workflow = yaml.load(WORKFLOW.read_text(), Loader=yaml.BaseLoader)

    def test_read_only_and_reusable_without_inputs(self):
        events = self.workflow["on"]
        self.assertEqual(events["push"]["branches"], ["main"])
        self.assertIn("pull_request", events)
        self.assertIn("workflow_dispatch", events)
        self.assertFalse(events["workflow_call"])
        self.assertEqual(self.workflow["permissions"], {"contents": "read"})
        for job in self.workflow["jobs"].values():
            for step in job["steps"]:
                if "uses" in step:
                    self.assertRegex(step["uses"], r"@[0-9a-f]{40}$")

    def test_full_release_suite_runs_on_each_platform(self):
        job = self.workflow["jobs"]["native"]
        platforms = {os.split("-")[0] for os in job["strategy"]["matrix"]["os"]}
        self.assertEqual(platforms, {"ubuntu", "macos", "windows"})
        self.assertEqual(job["runs-on"], "${{ matrix.os }}")
        # Debug builds skip the nine-heavy-atom formula search.
        self.assertIn("cargo test --workspace --locked --release",
                      [step.get("run") for step in job["steps"] if "if" not in step])

    def test_quality_checks(self):
        steps = self.workflow["jobs"]["quality"]["steps"]
        commands = [step.get("run") for step in steps]
        self.assertIn("cargo fmt --all -- --check", commands)
        self.assertIn("cargo clippy --workspace --all-targets --locked -- -D warnings", commands)
        self.assertIn("cargo deny --locked check licenses", commands)
        self.assertIn("cargo check --workspace --locked --target wasm32-unknown-unknown", commands)
        self.assertIn("uv run --no-project --with pyyaml python -m unittest discover -s scripts/tests",
                      commands)
        self.assertTrue(any(step.get("working-directory") == "fixtures"
                            and step.get("run") == "sha256sum --check SHA256SUMS"
                            for step in steps))
