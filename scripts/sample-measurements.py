#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Create synthetic 1H JCAMP spectra. Requires Python 3 and NumPy only.

All coordinates, linewidths and couplings are original challenge parameters.
No external spectra, spectral fitting code or peak picker are used.
"""
import argparse
from collections import defaultdict
from itertools import product
from math import fsum
from pathlib import Path
import csv

import numpy as np

SEED = 20261214
X_SCALE = 0.00025
Y_SCALE = 1e-8
X = np.arange(32000, -1, -1) * X_SCALE  # 8.00000 to 0.00000 ppm inclusive


def transitions(shifts_hz, couplings):
    """Exact high-temperature isotropic spin-1/2 absorption stick spectrum.

    The product basis uses bit i for spin i. The Hamiltonian in Hz contains
    nu_i Iz_i and J_ij I_i dot I_j. Exchange of unlike spins has matrix
    element J/2. Detection and excitation use the total raising operator.
    """
    n = len(shifts_hz)
    size = 2**n
    h = np.zeros((size, size))
    raise_spin = np.zeros_like(h)
    for state in range(size):
        z = [0.5 if state & (1 << i) else -0.5 for i in range(n)]
        h[state, state] = sum(nu * m for nu, m in zip(shifts_hz, z))
        for i, m in enumerate(z):
            if m < 0:
                raise_spin[state | (1 << i), state] = 1.0
        for i, j, hz in couplings:
            h[state, state] += hz * z[i] * z[j]
            if z[i] != z[j]:
                swapped = state ^ (1 << i) ^ (1 << j)
                h[swapped, state] += hz / 2

    energy, basis = np.linalg.eigh(h)
    excited = np.einsum("ij,jk->ik", raise_spin, basis)
    weights = np.einsum("ki,kj->ij", basis, excited)**2 / (size / 2)
    # Degenerate lines from equivalent spins add incoherently. Round the
    # frequency only to remove floating-point differences below 0.1 microHz.
    by_hz = defaultdict(list)
    for i, j in product(range(size), repeat=2):
        hz = round(float(energy[i] - energy[j]), 7)
        by_hz[hz].append(float(weights[i, j]))
    lines = [(hz, round(fsum(w), 13)) for hz, w in sorted(by_hz.items())]
    return [(hz, area) for hz, area in lines if area > 1e-12]


def profile(mhz, width, lines):
    """Lorentzians with unit integral in Hz and common FWHM."""
    y = np.zeros_like(X)
    half = width / 2
    for _, hz, area in lines:
        y += area * (half / np.pi) / ((X * mhz - hz)**2 + half**2)
    return y


def export(output, name, mhz, width, lines, background):
    # AFFN integer data. Each row starts with the scaled abscissa of sample 1.
    y = profile(mhz, width, lines) + background
    samples = np.rint(y / Y_SCALE).astype(np.int64)
    header = f"""##TITLE=Synthetic {name}
##JCAMP-DX=5.00
##DATA TYPE=NMR SPECTRUM
##ORIGIN=ReNMR synthetic measurement controls
##OWNER=Original synthetic data
##.OBSERVE FREQUENCY={mhz}
##.OBSERVE NUCLEUS=^1H
##XUNITS=PPM
##YUNITS=ARBITRARY UNITS
##XFACTOR={X_SCALE:.5f}
##YFACTOR={Y_SCALE:.8f}
##FIRSTX={X[0]}
##LASTX={X[-1]}
##FIRSTY={samples[0]*Y_SCALE:.8f}
##DELTAX={-X_SCALE:.5f}
##NPOINTS={len(X)}
##XYDATA=(X++(Y..Y))
"""
    with (output / f"{name}.dx").open("w", encoding="ascii", newline="\n") as dx:
        dx.write(header)
        for i in range(0, len(samples), 6):
            dx.write(f"{len(X)-1-i} " + " ".join(map(str, samples[i:i+6])) + "\n")
        dx.write("##END=\n")

    with (output / f"{name}.truth.csv").open("w", newline="") as truth:
        writer = csv.writer(truth, lineterminator="\n")
        writer.writerow(("source", "frequency_hz", "ppm", "area_h_equivalent", "fwhm_hz"))
        for label, hz, area in sorted(lines, key=lambda row: -row[1]):
            writer.writerow((label, f"{hz:.7f}", f"{hz/mhz:.11f}", f"{area:.13f}", width))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for four DX spectra and truth tables")
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=False)
    rng = np.random.Generator(np.random.PCG64(SEED))

    # CH3-X-A/B = CH3-CH-CH2. Methyl protons are three coupled spins.
    # No long-range couplings to either remote methyl group are assumed.
    shifts_ppm = [1.2254] * 3 + [5.0387, 3.4567, 3.5138]
    j = [(i, 3, 6.30) for i in range(3)]
    j += [(3, 4, 3.80), (3, 5, 6.80), (4, 5, -11.10)]
    sticks = transitions(np.array(shifts_ppm) * 400, j)
    backbone = [("CH3-CH-CH2", hz, area) for hz, area in sticks]
    noise = rng.normal(0, 0.00040, len(X))
    for name, ome, width in [("PGMEA-ABX", 3.3682, 0.85), ("PGMEA-overlap", 3.4601, 2.30)]:
        lines = backbone + [("OCH3", ome * 400, 3), ("COCH3", 2.0322 * 400, 3)]
        export(output, name, 400, width, lines, noise)

    # Synthetic isotope partition p=1.1% of the 3H integral. The separate
    # reference and the impurity are unsplit, without additional satellites.
    center = 3.48137 * 500
    side = 141.30 / 2
    lines = [
        ("reference", 5.23147 * 500, 1.0),
        ("carrier", center, 3 * 0.989),
        ("satellite_high_ppm", center + side, 3 * 0.011 / 2),
        ("satellite_low_ppm", center - side, 3 * 0.011 / 2),
    ]
    width = 0.90
    main_height = 3 * 0.989 * 2 / (np.pi * width)
    baseline = (0.00017 * np.cos(2*np.pi*(X-3.18)/5.7)
                + 0.00005 * (X-4)/4 + 0.000035 * np.sin(2*np.pi*X/0.63))
    background = main_height * (baseline + rng.normal(0, 0.000025, len(X)))
    export(output, "dynamic-blank", 500, width, lines, background)
    impurity = ("impurity", 3.64591 * 500, 3 * 0.00055)
    export(output, "dynamic-range", 500, width, lines + [impurity], background)


if __name__ == "__main__":
    main()
