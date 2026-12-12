import os
from pathlib import Path
import subprocess
import sys
import unittest

import yaml


GITHUB = Path(__file__).resolve().parents[2] / ".github"


class CommunityTests(unittest.TestCase):
    def test_issue_forms(self):
        for name, fields in [
            ("bug_report", {"problem", "reproduce", "environment"}),
            ("feature_request", {"use_case"}),
        ]:
            with self.subTest(name=name):
                form = yaml.safe_load((GITHUB / "ISSUE_TEMPLATE" / f"{name}.yml").read_text())
                self.assertTrue(form["name"] and form["description"])
                warning = form["body"][0]["attributes"]["value"].lower()
                self.assertIn("public", warning)
                self.assertIn("metadata", warning)
                inputs = [item for item in form["body"] if item["type"] != "markdown"]
                self.assertEqual(len(inputs), len({item["id"] for item in inputs}))
                required = {item["id"] for item in inputs if item.get("validations", {}).get("required")}
                self.assertLessEqual(fields, required)

    def test_release_categories(self):
        notes = yaml.safe_load((GITHUB / "release.yml").read_text())
        categories = notes["changelog"]["categories"]
        self.assertEqual(categories[-1]["labels"], ["*"])
        labels = {label for category in categories for label in category["labels"]}
        self.assertLessEqual({"bug", "enhancement", "documentation"}, labels)

    def test_contribution_check_against_pr_template(self):
        workflow = yaml.load(
            (GITHUB / "workflows/contribution-license.yml").read_text(), Loader=yaml.BaseLoader
        )
        self.assertEqual(workflow["permissions"], {})
        self.assertIn("edited", workflow["on"]["pull_request"]["types"])
        step, = workflow["jobs"]["agreement"]["steps"]
        self.assertEqual(step["shell"], "python")
        self.assertEqual(step["env"]["PR_BODY"], "${{ github.event.pull_request.body }}")
        self.assertNotIn("${{", step["run"])

        template = (GITHUB / "pull_request_template.md").read_text()
        self.assertEqual(template.count("- [ ]"), 2)
        checked = template.replace("- [ ]", "- [x]")
        for body, expected in [
            (template, 1),
            (template.replace("- [ ]", "- [x]", 1), 1),
            (checked.replace("- [x]", "- [ ]", 1), 1),
            (checked.replace("Apache-2.0", "other terms"), 1),
            (checked, 0),
            (checked.replace("[x]", "[X]").replace("\n", "\r\n"), 0),
        ]:
            with self.subTest(body=body):
                result = subprocess.run(
                    [sys.executable, "-c", step["run"]],
                    env={**os.environ, "PR_BODY": body},
                    capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
