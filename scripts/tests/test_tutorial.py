"""Check the offline tutorial against the public five-spin calculation."""
from hashlib import sha256
import json
from pathlib import Path
import unittest


class Tutorial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        html = (Path(__file__).parents[2] / "docs/ReNMR-DE.html").read_text(encoding="utf-8")
        cls.data = json.loads(html.split('<script type="application/json" id="replay">')[1]
                              .split("</script>")[0])

    def test_practice_input_and_signed_couplings(self):
        # Only the synthetic JCAMP used for this replay may ship in the tutorial.
        dx = self.data["dx"].encode()
        self.assertEqual(sha256(dx).hexdigest(), "2abbc5d02d63addd5c66807418a328fbd2a451d406b88d99043d1873c0dbfc68")
        self.assertLess(self.data["local"], 0.01)
        self.assertGreater(self.data["full"], 0.9)  # intentionally strong, unassigned singlet
        for fitted, generated in zip(self.data["fit"]["j"],
                                     [11.5, 4.2, -13.7, 2.2, 6.4, 8.7, 3.1, -11.6], strict=True):
            self.assertAlmostEqual(fitted, generated, delta=0.01)

    def test_replay(self):
        self.assertEqual(len(self.data["gen"]), 159 + 3)
        for lo, hi in [(0, 18), (19, 58), (59, 158)]:
            costs = [row[1] for row in self.data["gen"][lo:hi+1]]
            self.assertEqual(costs, sorted(costs, reverse=True))
        for accepted, trial in zip([True, False], self.data["examples"], strict=True):
            self.assertEqual(trial["score"][1] < trial["score"][0], accepted)
            self.assertTrue(trial["mask"][trial["forced"]])
            for i, selected in enumerate(trial["mask"]):
                v = trial["v"][i]
                donor = v + trial["f"] * (trial["best"][i] - v + trial["a"][i] - trial["b"][i])
                lo, hi = (-4, 4) if i < 5 else (-19, -4) if i in (7, 12) else (0, 16)
                self.assertAlmostEqual(trial["donor"][i], max(lo, min(hi, donor)), delta=0.00005)
                self.assertEqual(trial["mix"][i], trial["donor"][i] if selected else v)
