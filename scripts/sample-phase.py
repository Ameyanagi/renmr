"""Write two synthetic Bruker 13C raw datasets for inspecting phase correction.

Open each folder separately in ReNMR. The DEPT-like control includes two
inverted lines. Their relative sign is known. A global inversion is possible.
"""
import argparse
import cmath
import math
from pathlib import Path
import struct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for the controls")
    root = parser.parse_args().output
    root.mkdir(parents=True, exist_ok=False)
    sw, mhz, center = 26000, 125, 100
    n, delay = 4096, 19.625
    # Fraction of the descending sweep from the carrier, height, intrinsic FWHM (Hz).
    lines = [
        (-0.3316, 1, 0.77), (-0.2085, 0.83, 0.4), (-0.0557, 0.5, 1),
        (0.1054, 0.76, 1.1), (0.2171, 0.7, 0.43), (0.3178, 0.9, 0.66),
    ]
    for seq, p0, p1 in [("zgpg30", 124, -177), ("dept135", 54, 136)]:
        folder = root / seq
        folder.mkdir()
        params = {
            "BYTORDA": 0, "DTYPA": 0, "TD": 2 * n, "NUC1": "<13C>", "BF1": mhz,
            "O1": mhz * center, "SW_h": sw, "GRPDLY": delay, "PULPROG": f"<{seq}>",
        }
        (folder / "acqus").write_text(
            "".join(f"##${key}= {value}\n" for key, value in params.items()), encoding="ascii"
        )
        print(f"{seq} correction {p0:+d} deg at carrier, {p1:+d} deg per sweep")
        fids = [complex(5, 15)] * round(delay) + [0j] * (n - round(delay))
        for index, (x, height, width) in enumerate(lines):
            if seq == "dept135" and index in (1, 4):
                height = -height
            print(f"  {center - x * sw / mhz:.4f} ppm  sign {'+' if height > 0 else '-'}")
            decay = math.pi * width / sw
            phase = math.radians(p0 + p1 * x)
            for k in range(round(delay), n):
                t = k - delay
                fids[k] += height * decay * cmath.exp(complex(-decay * t, phase - math.tau * x * t))
        with (folder / "fid").open("wb") as f:
            for z in fids:
                f.write(struct.pack("<ii", round(1e8 * z.real), round(1e8 * z.imag)))


if __name__ == "__main__":
    main()
