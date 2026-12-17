"""Check accounting for structure-linked assignment exports."""
import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory
import unittest


summary = runpy.run_path(str(Path(__file__).resolve().parents[1] / "summarize-structure-fits.py"))


class StructureFitTests(unittest.TestCase):
    def test_distinct_positions_include_the_tolerance_boundary(self):
        hits = summary["position_hits"]
        self.assertEqual(hits([2.08, 2.0], [2.04]), 1)
        self.assertEqual(hits([2.08, 2.0], [2.04, 1.95]), 2)
        self.assertEqual(hits([2.08, 2.0], []), 0)

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.results = self.folder / "results.tsv"
        self.sites = self.folder / "sites.tsv"
        self.header = "entry\tmode\tsites\taccurate\twrong\tmissing\tresidual_pct\n"
        self.sites.write_text(
            "entry\tparent\treference_class\treference_ppm\tfit_ppm\tsupport\tstatus\n"
            "A\tC1\tprimary\t2\t-\t-\tmissing\n"
        )

    def test_failed_fits_keep_their_primary_targets(self):
        self.results.write_text(
            self.header + "A\tfailed\t1\t0\t0\t1\t-\nB\tunsupported\t0\t0\t0\t0\t-\n"
        )
        result = summary["summarize"](self.results, self.sites, self.folder)
        self.assertEqual(result["failed_fits"], ["A"])
        self.assertEqual(result["unsupported_inputs"], ["B"])
        self.assertEqual(result["all"]["primary_targets"], 1)
        self.assertEqual(result["all"]["primary_accuracy_pct"], 0)
        self.assertIsNone(result["all"]["median_full_residual_pct"])

    def test_duplicate_or_missing_rows_fail(self):
        self.results.write_text(self.header + "A\tfailed\t1\t0\t0\t1\t-\n" * 2)
        with self.assertRaisesRegex(ValueError, "duplicate recording"):
            summary["summarize"](self.results, self.sites, self.folder)
        self.results.write_text(self.header + "A\tfailed\t2\t0\t0\t2\t-\n")
        with self.assertRaisesRegex(ValueError, "inconsistent site"):
            summary["summarize"](self.results, self.sites, self.folder)

    def test_a_successful_export_must_have_drawing_ids(self):
        self.results.write_text(self.header + "A\twhole\t1\t0\t0\t1\t0\n")
        export = {
            "entry": "A",
            "mode": "whole",
            "prediction": {"atom_ids": [[]]},
            "fit": {"system": {"spins": [{}]}, "support": [0.8]},
        }
        (self.folder / "A.json").write_text(json.dumps(export))
        with self.assertRaisesRegex(ValueError, "drawing IDs"):
            summary["summarize"](self.results, self.sites, self.folder)
        export["correction_ppm"] = 0.0
        export["fit"]["system"]["spins"] = [{"ppm": 0.9, "copies": 1}]
        export["prediction"]["atom_ids"] = [[2]]
        export["fit"]["simulated"] = [0.0]
        export["measured"] = [1.0]
        (self.folder / "A.json").write_text(json.dumps(export))
        with self.assertRaisesRegex(ValueError, "inconsistent full residual"):
            summary["summarize"](self.results, self.sites, self.folder)

    def test_pairing_freezes_the_small_set_and_checks_the_drawing_and_targets(self):
        base = self.folder / "base"
        base.mkdir()
        self.results.write_text(self.header + "A\twhole\t1\t0\t0\t1\t0\n")
        old_sites = base / "sites.tsv"
        old_sites.write_text(self.sites.read_text())
        for dest, n in [(base, 5), (self.folder, 6)]:
            export = {
                "entry": "A", "mode": "whole",
                "prediction": {"atom_ids": [[i + 2] for i in range(n)], "revision": "original"},
                "fit": {"system": {"spins": [{"ppm": 1.2, "copies": 1}] * n},
                        "support": [0.8] * n, "simulated": [1.0]},
                "correction_ppm": 0.0,
                "measured": [1.0],
            }
            (dest / "A.json").write_text(json.dumps(export))
        args = (self.results, self.sites, self.folder, (self.results, old_sites, base))
        result = summary["summarize"](*args)
        self.assertEqual(result["whole_with_at_most_five_sites"]["recordings"], 0)
        self.assertEqual(result["paired"]["small_current"]["primary_targets"], 1)
        self.assertEqual(result["paired"]["changed_measured_samples"], [])
        export["measured"] = export["fit"]["simulated"] = [2.0]
        (self.folder / "A.json").write_text(json.dumps(export))
        self.assertEqual(summary["summarize"](*args)["paired"]["changed_measured_samples"], ["A"])
        self.assertEqual(summary["summarize"](*args)["paired"]["fixed_model"]["primary_targets"], 0)
        export["prediction"]["revision"] = "other"
        (self.folder / "A.json").write_text(json.dumps(export))
        with self.assertRaisesRegex(ValueError, "drawing revisions"):
            summary["summarize"](*args)
        old_sites.write_text(old_sites.read_text().replace("primary\t2", "primary\t3"))
        with self.assertRaisesRegex(ValueError, "different primary targets"):
            summary["summarize"](*args)

    def test_repeated_primary_parent_and_position_cannot_inflate_the_score(self):
        self.results.write_text(self.header + "A\tfailed\t2\t0\t0\t2\t-\n")
        self.sites.write_text(self.sites.read_text() + "A\tC1\tprimary\t2.0\t-\t-\tmissing\n")
        with self.assertRaisesRegex(ValueError, "duplicate primary"):
            summary["summarize"](self.results, self.sites, self.folder)

    def test_axis_only_comparison_counts_symmetry_copies_and_checks_the_export(self):
        before = self.folder / "before"
        before.mkdir()
        for dest, shift, status, counts in [
            (before, 1.9, "wrong", "0\t2"),
            (self.folder, 2.0, "accurate", "2\t0"),
        ]:
            (dest / "results.tsv").write_text(self.header + f"A\twhole\t2\t{counts}\t0\t0\n")
            (dest / "sites.tsv").write_text(
                self.sites.read_text().splitlines()[0] + "\n"
                + "".join(f"A\tC{i}\tprimary\t2\t{shift}\t0.4\t{status}\n" for i in [1, 2])
            )
            export = {
                "entry": "A", "mode": "whole", "measured": [1.0],
                "correction_ppm": 0.0 if dest == before else 0.1,
                "prediction": {"atom_ids": [[1, 3, 2, 4]], "revision": "same"},
                "fit": {"system": {"spins": [{"ppm": shift, "copies": 2}]},
                        "support": [0.4], "simulated": [1.0]},
            }
            (dest / "A.json").write_text(json.dumps(export))
        args = (self.results, self.sites, self.folder,
                (before / "results.tsv", before / "sites.tsv", before))
        fixed = summary["summarize"](*args)["paired"]["fixed_model"]
        self.assertEqual(fixed["offset_changes_ppm"], {"A": 0.1})
        self.assertEqual(fixed["baseline_correct"], 0)
        self.assertEqual(fixed["axis_only_correct"], 2)
        self.assertEqual(fixed["current_correct"], 2)
        export["prediction"]["atom_ids"] = [[1, 3, 5, 4]]
        (self.folder / "A.json").write_text(json.dumps(export))
        with self.assertRaisesRegex(ValueError, "inconsistent with the fitted model"):
            summary["summarize"](*args)

    def test_same_positions_on_swapped_carbons_do_not_count(self):
        targets = [("C1", 1.0), ("C2", 2.0)]
        centers = [("C1", 2.0), ("C2", 1.0)]
        self.assertEqual(summary["parent_hits"](targets, centers), 0)
        self.results.write_text(self.header + "A\twhole\t2\t2\t0\t0\t0\n")
        self.sites.write_text(
            self.sites.read_text().splitlines()[0] + "\n"
            "A\tC1\tprimary\t1\t2\t1\taccurate\n"
            "A\tC2\tprimary\t2\t1\t1\taccurate\n"
        )
        with self.assertRaisesRegex(ValueError, "inconsistent parent"):
            summary["summarize"](self.results, self.sites, self.folder)
