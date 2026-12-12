"""Original synthetic Bruker-format 1H FIDs. Run with Python 3 from any directory."""
from pathlib import Path
from cmath import exp, pi
import struct

root = Path(__file__).resolve().parent
for name, lines in [
    ("01 Sample", [(1.5, 1.0), (3.25, 0.6), (6.5, 0.75)]),
    ("02 Blank", [(6.5, 0.75)]),
]:
    directory = root / name
    directory.mkdir(exist_ok=True)
    (directory / "acqus").write_text("""##TITLE= Synthetic matched background test
##$PULPROG= <synthetic>
##$NUC1= <1H>
##$BYTORDA= 0
##$DTYPA= 0
##$AQ_mod= 3
##$BF1= 500
##$SW_h= 5000
##$O1= 2000
##$TD= 8192
##$NS= 8
##$RG= 32
##$GRPDLY= 0
##END=
""")
    with (directory / "fid").open("wb") as f:
        for index in range(4096):
            t = index / 5000
            z = sum(a * exp((2j * pi * 500 * (p - 4) - 2 * pi) * t) for p, a in lines)
            f.write(struct.pack("<ii", round(1e7*z.real), round(1e7*z.imag)))
