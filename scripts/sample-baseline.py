"""Create two raw 1H FIDs with identical broad peaks, one with a receiver transient."""
import argparse
import cmath
import math
from pathlib import Path
import random
import struct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    root = parser.parse_args().output
    root.mkdir(parents=True, exist_ok=False)
    n, sw, mhz = 16384, 6000, 500
    # ppm, Lorentzian FWHM in Hz, relative peak height before apodization
    peaks = [(9.14, 28, 0.38), (7.62, 43, 0.85), (6.02, 17, 0.7),
             (4.51, 25, 0.25), (2.57, 32, 1), (0.92, 48, 0.55)]
    rng = random.Random(460)
    for kind in ["clean", "transient"]:
        path = root / kind
        path.mkdir()
        params = {
            "BYTORDA": 0, "DTYPA": 0, "TD": 2 * n, "NUC1": "<1H>", "BF1": mhz,
            "O1": mhz * 5, "SW_h": sw, "GRPDLY": 0, "PULPROG": "<zg>",
        }
        (path / "acqus").write_text(
            "".join(f"##${key}= {v}\n" for key, v in params.items()), encoding="ascii"
        )
        with (path / "fid").open("wb") as out:
            for i in range(n):
                # ReNMR applies the half weight at the time origin.
                signal = 0j
                for ppm, width, height in peaks:
                    d = math.pi * width / sw
                    phase = math.tau * mhz * (ppm - 5) / sw
                    signal += height * d * cmath.exp(complex(-d, phase) * i)
                if kind == "transient":
                    signal += 0.034 * cmath.exp(complex(-i / 4, 0.73 - 0.24 * i))
                    signal += complex(rng.gauss(0, 1e-6), rng.gauss(0, 1e-6))
                out.write(struct.pack("<ii", round(signal.real * 1e8), round(signal.imag * 1e8)))


if __name__ == "__main__":
    main()
