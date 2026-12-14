"""Generate a 400 MHz integral control with 2:3:3 areas, plus a diluted line.

Load either DX file and paste CCOC(=O)C. These are idealized, synthetic
ethyl acetate patterns. The second file reduces only the acetyl singlet
to check that applying a count to the ethyl group preserves a disagreement.
"""
import argparse
from pathlib import Path
import random


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for both DX files")
    root = parser.parse_args().output
    root.mkdir(parents=True, exist_ok=False)
    for name, acetyl in [("ethyl-acetate", 3), ("biased-singlet", 1.8)]:
        noise = random.Random(76133)
        # Area proportional to weight, independent of linewidth.
        lines = [(2.046, acetyl, 1.1)]
        for center, count, pattern in [(1.255, 3, [1, 2, 1]), (4.123, 2, [1, 3, 3, 1])]:
            for i, weight in enumerate(pattern):
                delta = (i - (len(pattern) - 1) / 2) * 7.14 / 400
                lines.append((center + delta, count * weight / sum(pattern), 1.0))
        with (root / f"{name}.dx").open("w", encoding="ascii", newline="\n") as out:
            out.write(f"""##TITLE=Synthetic {name}
##JCAMP-DX=5.00
##DATA TYPE=NMR SPECTRUM
##.OBSERVE FREQUENCY=400
##.OBSERVE NUCLEUS=1H
##NPOINTS=32001
##FIRSTX=8
##LASTX=0
##XUNITS=PPM
##YUNITS=ARBITRARY UNITS
##XFACTOR=0.00025
##YFACTOR=0.0000001
##XYDATA=(X++(Y..Y))
""")
            for start in range(32000, -1, -8):
                values = []
                for k in range(start, max(start - 8, -1), -1):
                    y = sum(weight / width / (1 + (800 * (k / 4000 - ppm) / width)**2)
                            for ppm, weight, width in lines)
                    values.append(round((y + noise.gauss(0, 0.0002)) * 1e7))
                print(start, *values, file=out)
            print("##END=", file=out)


if __name__ == "__main__":
    main()
