"""Generate a small 500 MHz VNMR 1D delay array with known intensity ratios.

Run python3 scripts/sample-vnmr-array.py OUTPUT.fid and open that directory.
d2 is a pulse sequence setting in seconds. It is not an elapsed-time axis.
Both acquisitions at 0.5 s should be retained and agree within noise.
"""
import argparse
import cmath
import math
from pathlib import Path
import random
import struct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New experiment directory")
    args = parser.parse_args()
    steps = [0.05, 0.25, 0.50, 0.50, 1.0, 2.0]
    n = 8192
    sw = 5000
    rng = random.Random(39701)
    args.output.mkdir(parents=True, exist_ok=False)
    with (args.output / "procpar").open("w", encoding="ascii", newline="\n") as f:
        for key, values in {
            "tn": ["H1"], "seqfil": ["s2pul"], "solvent": ["CDCl3"],
            "sfrq": [500], "np": [2 * n], "sw": [sw], "rfl": [0], "rfp": [0],
            "ni": [0], "gain": [32], "nt": [8],
            "array": ["d2"], "arraydim": [len(steps)], "d2": steps,
        }.items():
            kind = 2 if isinstance(values[0], str) else 1
            text = " ".join(f'"{v}"' if kind == 2 else str(v) for v in values)
            f.write(f"{key} {kind} {kind} 1e6 0 0 2 1 0 1 64\n{len(values)} {text}\n0\n")
    with (args.output / "fid").open("wb") as f:
        size = 8 * n
        status = 0x45  # big-endian 32-bit integer FID
        f.write(struct.pack(">6i2hi", len(steps), 1, 2*n, 4, size, size+28, 0, status, 1))
        for i, delay in enumerate(steps, 1):
            f.write(struct.pack(">4hi4f", 0, status, i, 0, 8, 0, 0, 0, 0))
            a = math.exp(-delay)
            for j in range(n):
                t = j / sw
                # VNMR quadrature runs from high to low ppm after the forward FFT.
                signal = sum(
                    weight * cmath.exp(complex(-1.1 * math.pi, math.tau * 500 * (5 - ppm)) * t)
                    for ppm, weight in [(1.25, a), (3.75, 1-a), (6.50, 0.4)]
                )
                f.write(struct.pack(">2i", *[
                    round(x * 100000 + rng.gauss(0, 40))
                    for x in (signal.real, signal.imag)
                ]))


if __name__ == "__main__":
    main()
