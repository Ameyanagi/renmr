"""Generate a proton-count stress test for Cc1ccc(Cl)c(Cl)c1Cl.

The input is a synthetic sum of lines. The six-line envelope tests an
ambiguous overlap. It does not model a particular molecule's spin physics.
"""
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for two DX files")
    root = parser.parse_args().output
    root.mkdir(parents=True, exist_ok=False)
    envelope = [(-8, 0.25), (-6, 0.25), (0, 0.5), (2, 0.5), (8, 0.4), (14, 0.1)]
    for name, scale in [("two-protons", 1), ("one-proton", 0.5)]:
        signals = [(2.35, 3)] + [(7.25 + f / 400, a * scale) for f, a in envelope]
        with (root / f"{name}.dx").open("w", encoding="ascii", newline="\n") as out:
            out.write(f"""##TITLE=Overlap control {name}
##JCAMP-DX=5.00
##DATA TYPE=NMR SPECTRUM
##.OBSERVE FREQUENCY=400
##.OBSERVE NUCLEUS=1H
##NPOINTS=20001
##FIRSTX=10
##LASTX=0
##XUNITS=PPM
##YUNITS=ARBITRARY UNITS
##XFACTOR=0.0005
##YFACTOR=0.0000001
##XYDATA=(X++(Y..Y))
""")
            for start in range(20000, -1, -8):
                values = []
                for k in range(start, max(start - 8, -1), -1):
                    y = sum(a / (1 + (800 * (k / 2000 - ppm))**2) for ppm, a in signals)
                    values.append(round(y * 1e7))
                print(start, *values, file=out)
            print("##END=", file=out)


if __name__ == "__main__":
    main()
