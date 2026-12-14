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


def trial(rng, index, directory, binary, signs=False, keep=None, phase=0.0):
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
    cases = (("split", "all_flipped", "geminal_flipped", "one_vicinal_flipped")
             if signs else ("split", "equivalent", "impurity", "unresolved"))
    for case in cases:
        distinct = signs or case == "split"
        sep = gap if distinct else 1.2 if case == "unresolved" else 0
        a, b = mid - sep / (2 * field), mid + sep / (2 * field)
        ax, bx = (ja, jb) if distinct else ((ja + jb) / 2,) * 2
        jm, gem = jme, jab
        if case == "all_flipped":
            jm, ax, bx, gem = -jm, -ax, -bx, -gem
        elif case == "geminal_flipped":
            gem = -gem
        elif case == "one_vicinal_flipped":
            ax = -ax
        edges = [(i, 3, jm) for i in range(3)] + [(3, 4, ax), (3, 5, bx), (4, 5, gem)]
        backbone = synthesis["transitions"](np.array([me] * 3 + [ch, a, b]) * field, edges)
        lines = [("chain", hz, area) for hz, area in backbone]
        lines += [("methoxy", ome * field, 3), ("acetyl", ac * field, 3)]
        if case == "impurity":
            for _ in range(4):
                lines.append(("extra", mid * field + rng.uniform(-25, 25), rng.uniform(0.05, 0.4)))
        background = noise
        if phase:
            # Positive angle adds dispersion on the high-ppm side. Use the
            # same noise samples for all four sign combinations.
            dispersion = np.zeros_like(X)
            for _, hz, area in lines:
                x = X * field - hz
                dispersion += area * x / (np.pi * (x * x + (width / 2) ** 2))
            angle = np.deg2rad(phase)
            background = (noise + np.sin(angle) * dispersion
                          + (np.cos(angle) - 1) * synthesis["profile"](field, width, lines))
        synthesis["export"](directory, "test", field, width, lines, background)
        truth_file = directory / "test.truth.csv"
        if keep:
            line_truth = truth_file.read_bytes()
        truth_file.unlink()
        fit = json.loads(subprocess.check_output([binary, directory / "test.dx", smiles]))
        if keep:
            name = keep / f"trace-{index:04d}-{case}"
            name.with_suffix(".dx").write_bytes((directory / "test.dx").read_bytes())
            name.with_suffix(".truth.csv").write_bytes(line_truth)
            expected = {"smiles": smiles, "frequency_mhz": field, "width_hz": width,
                        "injected_phase_deg": phase,
                        "shifts_ppm": dict(zip(("methyl", "CH", "a", "b", "methoxy", "acetyl"),
                                               (me, ch, a, b, ome, ac))),
                        "j_hz": {"methyl-CH": jm, "CH-a": ax, "CH-b": bx, "a-b": gem}}
            name.with_suffix(".json").write_text(json.dumps(
                {"expected": expected, "result": fit}, indent=2) + "\n")
        sites = sorted(fit["sites"], key=lambda s: (parents.index(s["parent"]), s["fit_ppm"]))
        if fit["mode"] != "whole" or sum(s["count"] for s in sites) != 12:
            raise ValueError("Unexpected model for PGMEA")
        split = [s["count"] for s in sites] == [3, 1, 1, 1, 3, 3]
        df = dj = alt_error = ""
        if split and distinct:
            df = field * max(abs(s["fit_ppm"] - x) for s, x in zip(sites, (me, ch, a, b, ome, ac)))
            index_by_id = {s["site"]: i for i, s in enumerate(sites)}
            fitted = {tuple(sorted(index_by_id[i] for i in j["sites"])): j["j_hz"]
                      for j in fit["couplings"]}
            truth = {(0, 1): jm, (1, 2): ax, (1, 3): bx, (2, 3): gem}
            comparison = (fit.get("methylene") or {}).get("magnitude_comparison")
            if comparison:
                alternate = {tuple(sorted(index_by_id[i] for i in pair["sites"])): pair["alternative_abs_hz"]
                             for pair in comparison["pairs"]}
                alt_error = max(abs(alternate[k] - abs(v)) for k, v in truth.items())
            # Relative sign changes can bias even the magnitudes.
            if signs:
                dj = max(abs(abs(fitted[k]) - abs(v)) for k, v in truth.items())
            else:
                dj = max(abs(fitted[k] - v) for k, v in truth.items())
        yield (index, case, smiles, field, sep, width, int(split), fit["full_error"], df, dj,
               (fit.get("methylene") or {}).get("relative_sign_check", ""),
               (fit.get("methylene") or {}).get("diagnostic_dispersion_deg"), alt_error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--count", type=int, default=12, help="four spectra per draw")
    parser.add_argument("--seed", type=int, default=29472061)
    parser.add_argument("--signs", action="store_true",
                        help="pair each split with three changes of J sign, score |J| only")
    parser.add_argument("--phase", type=float, default=0.0, metavar="DEG",
                        help="add uniform dispersion to each test spectrum in degrees")
    parser.add_argument("--keep", type=Path,
                        help="save JCAMP inputs and post-fit truth/results in a new directory")
    args = parser.parse_args()
    if not np.isfinite(args.phase):
        parser.error("phase must be finite")
    if args.count < 1:
        parser.error("count must be positive")
    if args.keep:
        args.keep.mkdir(parents=True)
    rng = np.random.default_rng(args.seed)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("index", "case", "smiles", "field_mhz", "gap_hz", "width_hz", "split",
                     "residual", "max_shift_error_hz", "max_abs_j_error_hz" if args.signs else "max_j_error_hz",
                     "relative_sign_check", "diagnostic_dispersion_deg", "alternative_max_abs_j_error_hz"))
    with TemporaryDirectory() as tmp:
        for i in range(args.count):
            writer.writerows(trial(rng, i, Path(tmp), args.binary.resolve(), args.signs, args.keep, args.phase))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
