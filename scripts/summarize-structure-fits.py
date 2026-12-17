#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Check the complete natural_products exports and summarize structure-first fits."""

from __future__ import annotations

import argparse
from array import array
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median


def position_hits(targets, centers):
    """Maximum one-to-one coverage without carbon identity, on the unchanged axis."""
    # Equal tolerance intervals have the same order at both ends. The earliest
    # eligible center can always be assigned to the earliest remaining target.
    remaining = iter(sorted(centers))
    center = next(remaining, math.inf)
    hits = 0
    for target in sorted(targets):
        while center < target - 0.05:
            center = next(remaining, math.inf)
        if center <= target + 0.05:
            hits += 1
            center = next(remaining, math.inf)
    return hits


def parent_hits(targets, centers, offset=0.0):
    shifts = defaultdict(list)
    supported = defaultdict(list)
    for parent, ppm in targets:
        shifts[parent].append(ppm)
    for parent, ppm in centers:
        supported[parent].append(ppm + offset)
    return sum(position_hits(refs, supported[parent]) for parent, refs in shifts.items())


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


@dataclass(frozen=True)
class Recording:
    targets: frozenset
    centers: tuple
    hits: int
    positions: int
    nsites: int | None
    residual: float | None
    revision: str | None
    measurement: bytes | None
    correction: float | None

    @property
    def small(self):
        return self.residual is not None and self.nsites <= 5


def read_panel(results, sites, folder):
    details = defaultdict(list)
    for row in records(sites):
        details[row["entry"]].append(row)

    seen = set()
    excluded = []
    failed = []
    local = []
    panel = {}
    for row in records(results):
        key = row["entry"]
        if not key or Path(key).name != key or key in seen:
            raise ValueError(f"Invalid or duplicate recording ID {key!r}")
        seen.add(key)
        labels = details.pop(key, [])
        primary = [r for r in labels if r["reference_class"] == "primary"]
        counts = Counter(r["status"] for r in primary)
        hits = counts["accurate"]
        if (len(primary), hits, counts["wrong"], counts["weak"] + counts["missing"]) != (
            int(row["sites"]), int(row["accurate"]), int(row["wrong"]), int(row["missing"])
        ):
            raise ValueError(f"{key} has inconsistent site and recording scores")
        mode = row["mode"]
        if mode == "unsupported":
            excluded.append(key)
            continue
        targets = frozenset((r["parent"], float(r["reference_ppm"])) for r in primary)
        if len(targets) != len(primary):
            raise ValueError(f"{key} has duplicate primary positions on a carbon")
        reported = [
            (r["parent"], float(r["fit_ppm"]), float(r["support"]))
            for r in labels if r["fit_ppm"] != "-"
        ]
        centers = tuple((parent, ppm) for parent, ppm, support in reported if support >= 0.4)
        if parent_hits(targets, centers) != hits:
            raise ValueError(f"{key} has inconsistent parent and shift matches")
        positions = position_hits([v for _, v in targets], [v for _, v in centers])
        nsites = residual = revision = measurement = correction = None
        if mode == "failed":
            # The known graph and answers were read. Retain all its targets.
            if reported:
                raise ValueError(f"{key} has fitted positions for a failed fit")
            failed.append(key)
        else:
            export = json.loads((folder / f"{key}.json").read_text(encoding="utf-8"))
            wanted = "local" if mode == "ambiguous" else mode
            if wanted not in ("local", "whole") or (export["entry"], export["mode"]) != (key, wanted):
                raise ValueError(f"{key} has a mismatched fit export")
            fit = export["fit"]
            ids = export["prediction"]["atom_ids"]
            revision = export["prediction"].get("revision")
            spins = fit["system"]["spins"]
            nsites = len(spins)
            if not ids or not all(ids) or len(ids) != nsites or nsites != len(fit["support"]):
                raise ValueError(f"{key} needs drawing IDs for each fitted site")
            # The TSV covers carbon-bound sites, including extra and ambiguous
            # ones. Each equivalent copy starts with its own parent atom ID.
            parents = {r["parent"] for r in labels}
            exported = Counter()
            for atoms, spin, support in zip(ids, spins, fit["support"]):
                copies = spin["copies"]
                if copies < 1 or len(atoms) % copies:
                    raise ValueError(f"{key} has inconsistent symmetry copies")
                for atom in atoms[::len(atoms) // copies]:
                    parent = f"C{atom}"
                    if parent in parents:
                        exported[parent, spin["ppm"], support] += 1
            if exported != Counter(reported):
                raise ValueError(f"{key} has site rows inconsistent with the fitted model")
            if wanted == "whole":
                measured, simulated = export["measured"], fit["simulated"]
                energy = math.fsum(y * y for y in measured)
                if not math.isfinite(energy) or energy <= 0 or len(measured) != len(simulated):
                    raise ValueError(f"{key} has an invalid full-trace comparison")
                measurement = sha256(array("d", measured)).digest()
                correction = export["correction_ppm"]
                error = math.fsum((y - s) ** 2 for y, s in zip(measured, simulated))
                residual = 100 * math.sqrt(error / energy)
                if not math.isfinite(residual) or not math.isclose(
                    residual, float(row["residual_pct"]), abs_tol=0.000501
                ):
                    raise ValueError(f"{key} has inconsistent full residuals")
            else:
                local.append(key)
        panel[key] = Recording(targets, centers, hits, positions, nsites, residual,
                               revision, measurement, correction)
    if details:
        raise ValueError(f"Unexpected site rows for {', '.join(sorted(details))}")
    if not panel:
        raise ValueError("No supported structure and recording pairs")
    return panel, failed, local, excluded


def metrics(rows):
    targets = sum(len(r.targets) for r in rows)
    accurate = sum(r.hits for r in rows)
    full = [r.residual for r in rows if r.residual is not None]
    return {
        "recordings": len(rows),
        "whole_fits": len(full),
        "median_full_residual_pct": median(full) if full else None,
        "recordings_with_targets": sum(bool(r.targets) for r in rows),
        "all_primary_correct": sum(len(r.targets) == r.hits > 0 for r in rows),
        "none_correct": sum(bool(r.targets) and not r.hits for r in rows),
        "primary_targets": targets,
        "correct_parent_and_shift": accurate,
        "primary_accuracy_pct": 100 * accurate / targets if targets else None,
        "position_only_hits": sum(r.positions for r in rows),
    }


def summarize(results, sites, folder, baseline=None):
    panel, failed, local, excluded = read_panel(results, sites, folder)
    report = {
        "all": metrics(panel.values()),
        "whole_with_at_most_five_sites": metrics([r for r in panel.values() if r.small]),
        "failed_fits": failed,
        "local_fits": local,
        "unsupported_inputs": excluded,
    }
    if baseline is None:
        return report

    before, _, _, omitted = read_panel(*baseline)
    if before.keys() != panel.keys() or set(omitted) != set(excluded):
        raise ValueError("Baseline and current recording sets differ")
    changed = []
    axis_only = {}
    offsets = {}
    for key, old in before.items():
        new = panel[key]
        if old.targets != new.targets:
            raise ValueError(f"{key} has different primary targets in the baseline")
        if old.nsites is not None and new.nsites is not None:
            if not old.revision or old.revision != new.revision:
                raise ValueError(f"{key} needs identical drawing revisions")
            if old.measurement is not None and new.measurement is not None:
                if old.measurement != new.measurement:
                    changed.append(key)
                else:
                    delta = new.correction - old.correction
                    if delta:
                        offsets[key] = delta
                    axis_only[key] = parent_hits(old.targets, old.centers, delta)

    # Freeze membership before a split or a failed refit can move the cutoff.
    small = sorted(k for k, old in before.items() if old.small)
    report["paired"] = {
        "baseline": metrics(before.values()),
        "small_recordings": small,
        "small_baseline": metrics([before[k] for k in small]),
        "small_current": metrics([panel[k] for k in small]),
        "more_correct": sorted(k for k in panel if panel[k].hits > before[k].hits),
        "fewer_correct": sorted(k for k in panel if panel[k].hits < before[k].hits),
        "changed_measured_samples": sorted(changed),
        "fixed_model": {
            "identical_whole_trace_pairs": len(axis_only),
            "offset_changes_ppm": offsets,
            "primary_targets": sum(len(before[k].targets) for k in axis_only),
            "baseline_correct": sum(before[k].hits for k in axis_only),
            "axis_only_correct": sum(axis_only.values()),
            "current_correct": sum(panel[k].hits for k in axis_only),
        },
    }
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="TSV redirected from natural_products stdout")
    parser.add_argument("sites", type=Path, help="TSV written by --sites")
    parser.add_argument("folder", type=Path, help="JSON directory written by --fits")
    parser.add_argument(
        "--baseline", type=Path, nargs=3, metavar=("RESULTS", "SITES", "FOLDER"),
        help="Compare the same recordings and targets with an earlier export",
    )
    args = parser.parse_args()
    try:
        report = summarize(args.results, args.sites, args.folder, args.baseline)
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))
    print(json.dumps(report, indent=2, allow_nan=False))
