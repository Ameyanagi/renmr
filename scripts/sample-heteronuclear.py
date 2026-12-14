#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Write five original synthetic 1D NMR JCAMP-DX tutorials with Python 3.8+.

These analytical high-field patterns assume equivalent spin-1/2 partners,
Lorentzian broadening and no metal isotope effects. They use no ReNMR code,
external spectra, reference shifts or fitted parameters.
"""
import argparse
from math import comb, fsum, pi
from pathlib import Path
from random import Random


def pattern(mhz, ppm, width, area, *partners):
    """Return (frequency Hz, half-width Hz, area) for each projection."""
    sticks = [(ppm * mhz, area)]
    for count, coupling in partners:
        sticks = [
            (hz + (i - count / 2) * coupling, weight * comb(count, i) / 2**count)
            for hz, weight in sticks
            for i in range(count + 1)
        ]
    return [(hz, width / 2, weight) for hz, weight in sticks]


def export(output, name, nucleus, mhz, first, last, lines, clean):
    # Descending integer millippm checkpoints, ordinates in 10^-8 units.
    axis = range(first * 1000, last * 1000 - 1, -1)
    rng = Random(20261214)
    samples = []
    for x in axis:
        hz = x * mhz / 1000
        y = fsum(area * half / (pi * ((hz - center)**2 + half**2))
                 for center, half, area in lines)
        if not clean:
            y += rng.gauss(0, 0.00001)
        samples.append(round(y * 1e8))

    header = f"""##TITLE=Synthetic {name}
##JCAMP-DX=5.00
##DATA TYPE=NMR SPECTRUM
##ORIGIN=ReNMR synthetic heteronuclear tutorials
##OWNER=Original synthetic data
##.OBSERVE FREQUENCY={mhz}
##.OBSERVE NUCLEUS=^{nucleus}
##XUNITS=PPM
##YUNITS=ARBITRARY UNITS
##XFACTOR=0.001
##YFACTOR=0.00000001
##FIRSTX={first}
##LASTX={last}
##FIRSTY={samples[0] * 1e-8:.8f}
##DELTAX=-0.001
##NPOINTS={len(samples)}
##XYDATA=(X++(Y..Y))
"""
    with (output / f"{name}.dx").open("w", encoding="ascii", newline="\n") as dx:
        dx.write(header)
        for i in range(0, len(samples), 6):
            dx.write(f"{axis[i]} " + " ".join(map(str, samples[i:i+6])) + "\n")
        dx.write("##END=\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for five DX spectra")
    parser.add_argument("--clean", action="store_true", help="Omit deterministic weak noise")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)

    # [P-](F)(F)(F)(F)(F)F. The two 19F files share the same noise realization.
    jp_f = 713.20
    export(args.output, "PF6-31P", "31P", 162, -125, -161,
           pattern(162, -143.80, 2.60, 1, (6, jp_f)), args.clean)
    for name, partners in [("PF6-19F", [(1, jp_f)]), ("PF6-19F-decoupled", [])]:
        export(args.output, name, "19F", 376.5, -68, -75,
               pattern(376.5, -72.55, 2.20, 6, *partners), args.clean)

    # [PH](F)F. Two equivalent F and one H split the observed P independently.
    export(args.output, "PHF2-31P", "31P", 162, 93, 81,
           pattern(162, 87.30, 2.85, 1, (2, 582.40), (1, 174.60)), args.clean)

    # [H][Pt](Cl)([NH3])P(C)(C)C. Zoom to the entire hydride doublet.
    # The larger phosphine methyl doublet is a deliberate competing signal.
    hydride = pattern(500, -12.36, 1.50, 1, (1, 24.60))
    methyls = pattern(500, 1.54, 1.80, 9, (1, 10.90))
    ammine = pattern(500, 3.21, 12, 3)
    export(args.output, "Pt-hydride-1H", "1H", 500, 6, -15,
           hydride + methyls + ammine, args.clean)


if __name__ == "__main__":
    main()
