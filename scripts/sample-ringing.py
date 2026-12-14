"""Generate a truncated 13C FID and a matched control in Bruker format.

Both acquisitions end during a strong oscillation. The control has only the
central resonance. The other has six additional lines at integer multiples
of 1/T. The outer lines can coincide with the truncation pattern.
"""

import argparse
import cmath
import math
from pathlib import Path
import struct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Create a new directory here")
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=False)
    width, freq, carrier = 22300, 150, 100
    n, delay = 3072, 11.75
    step = width / (n - math.ceil(delay))
    print(f"Acquisition resolution {step:.3f} Hz, carrier {carrier} ppm")
    for kind, heights in [
        ("seven", [0.06, 0.3, 0.6, 1.0, 0.6, 0.3, 0.06]),
        ("one", [1.0]),
    ]:
        folder = out / kind
        folder.mkdir()
        params = {
            "BYTORDA": 0, "DTYPA": 0, "TD": 2 * n, "NUC1": "<13C>", "BF1": freq,
            "O1": freq * carrier, "SW_h": width, "GRPDLY": delay, "PULPROG": "<zgpg30>",
        }
        (folder / "acqus").write_text(
            "".join(f"##${key}= {value}\n" for key, value in params.items()),
            encoding="ascii",
        )
        fid = [0j] * n
        for j, height in enumerate(heights):
            hz = width * 0.071234 + step * (j - len(heights) // 2)
            print(f"  {kind}  {carrier - hz / freq:.5f} ppm")
            for k in range(math.ceil(delay), n):
                t = (k - delay) / width
                fid[k] += height * cmath.exp(complex(-math.pi * 0.7, -math.tau * hz) * t)
        with (folder / "fid").open("wb") as f:
            for z in fid:
                f.write(struct.pack("<ii", round(1e8 * z.real), round(1e8 * z.imag)))


if __name__ == "__main__":
    main()
