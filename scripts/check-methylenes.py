#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Blind PGMEA stress test. Build the release find_fragment example first.

The independent NumPy Hamiltonian in sample-measurements.py produces a
temporary JCAMP spectrum. Only this spectrum and a SMILES string go to the
assignment executable. All truth-based checks happen after it has exited.
"""
import argparse
import csv
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

synthesis = runpy.run_path(str(Path(__file__).with_name("sample-measurements.py")))
X = synthesis["X"]
# Methyl, methine, methylene, methoxy and acetyl parent IDs for three
# traversals of the same graph. Swapping the two methylene labels is allowed.
GRAPHS = [
    ("CC(COC)OC(=O)C", (1, 2, 3, 5, 9)),
    ("COCC(C)OC(C)=O", (5, 4, 3, 1, 8)),
    ("CC(=O)OC(C)COC", (6, 5, 7, 9, 1)),
]


def trial(rng, index, directory, binary):
    field = (300, 400, 500, 600)[index % 4]
    smiles, parents = GRAPHS[index % 3]
    me, ch, mid, ac = rng.uniform([1.1, 4.85, 3.34, 1.95], [1.34, 5.2, 3.57, 2.18])
    gap = rng.uniform(13, 45)
    width = rng.uniform(1.2, 2.8)
    ome = mid + (rng.choice([-1, 1]) * gap / 2 + rng.uniform(-1.5, 1.5) * width) / field
    jme, ja, jb, jab = rng.uniform([5.8, 2.5, 6.2, -14], [7.4, 6, 10.5, -9])
    if rng.random() < 0.5:
        ja, jb = jb, ja
    noise = rng.normal(0, rng.uniform(0.00035, 0.0016), len(X))
    for case in ("split", "equivalent", "impurity", "unresolved"):
        sep = gap if case == "split" else 1.2 if case == "unresolved" else 0
        a, b = mid - sep / (2 * field), mid + sep / (2 * field)
        ax, bx = (ja, jb) if case == "split" else ((ja + jb) / 2,) * 2
        edges = [(i, 3, jme) for i in range(3)] + [(3, 4, ax), (3, 5, bx), (4, 5, jab)]
        backbone = synthesis["transitions"](np.array([me] * 3 + [ch, a, b]) * field, edges)
        lines = [("chain", hz, area) for hz, area in backbone]
        lines += [("methoxy", ome * field, 3), ("acetyl", ac * field, 3)]
        if case == "impurity":
            for _ in range(4):
                lines.append(("extra", mid * field + rng.uniform(-25, 25), rng.uniform(0.05, 0.4)))
        synthesis["export"](directory, "test", field, width, lines, noise)
        (directory / "test.truth.csv").unlink()
        fit = json.loads(subprocess.check_output([binary, directory / "test.dx", smiles]))
        sites = sorted(fit["sites"], key=lambda s: (parents.index(s["parent"]), s["fit_ppm"]))
        if fit["mode"] != "whole" or sum(s["count"] for s in sites) != 12:
            raise ValueError("Unexpected model for PGMEA")
        split = [s["count"] for s in sites] == [3, 1, 1, 1, 3, 3]
        df = dj = ""
        if split and case == "split":
            df = field * max(abs(s["fit_ppm"] - x) for s, x in zip(sites, (me, ch, a, b, ome, ac)))
            index_by_id = {s["site"]: i for i, s in enumerate(sites)}
            fitted = {tuple(sorted(index_by_id[i] for i in j["sites"])): j["j_hz"]
                      for j in fit["couplings"]}
            truth = {(0, 1): jme, (1, 2): ja, (1, 3): jb, (2, 3): jab}
            dj = max(abs(fitted[edge] - value) for edge, value in truth.items())
        yield (index, case, smiles, field, sep, width, int(split), fit["full_error"], df, dj)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--count", type=int, default=12, help="four spectra per draw")
    parser.add_argument("--seed", type=int, default=29472061)
    args = parser.parse_args()
    if args.count < 1:
        parser.error("count must be positive")
    rng = np.random.default_rng(args.seed)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("index", "case", "smiles", "field_mhz", "gap_hz", "width_hz", "split",
                     "residual", "max_shift_error_hz", "max_j_error_hz"))
    with TemporaryDirectory() as tmp:
        for i in range(args.count):
            writer.writerows(trial(rng, i, Path(tmp), args.binary.resolve()))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
