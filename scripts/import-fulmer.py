# /// script
# requires-python = ">=3.10"
# dependencies = ["pdfplumber==0.11.11"]
# ///
"""Convert a local copy of the Fulmer et al. supporting PDF to a private TSV."""

import argparse
from bisect import bisect
from decimal import Decimal
import hashlib
import io
from pathlib import Path
import re

import pdfplumber

# This parser uses the page geometry of ACS Figshare file 4465249.
PDF_SHA256 = "cdc17678d106f9bd8b130b167bf62f09703f6c1f667652cdd34d53b7ac3874bd"
SOLVENTS = (
    "THF-d8", "CD2Cl2", "CDCl3", "toluene-d8", "C6D6", "C6D5Cl",
    "acetone-d6", "DMSO-d6", "CD3CN", "TFE-d3", "CD3OD", "D2O",
)
NOTICE = """# Gregory R. Fulmer, Alexander J. M. Miller, Nathaniel H. Sherden, Hugo E. Gottlieb,
# Abraham Nudelman, Brian M. Stoltz, John E. Bercaw and Karen I. Goldberg.
# Organometallics (2010), https://doi.org/10.1021/om100106e
# Supporting information: https://doi.org/10.1021/om100106e.s001
# Source license: CC BY-NC 4.0 https://creativecommons.org/licenses/by-nc/4.0/
# Attribution required. Noncommercial use only under this license.
# Adapted to TSV from S1–S26. Solvent names standardized, footnotes omitted,
# ranges represented by midpoints with original bounds in the site field.
"""


def rows(page, cuts, top, bottom, size):
    # Separate the two font sizes used for table content from titles and headers.
    # Superscripts refer to notes. Subscripts belong inside chemical formulas.
    lines = []
    for char in sorted(page.chars, key=lambda c: c["top"]):
        y = char["top"]
        if not top < y < bottom or char["size"] > size + 0.5:
            continue
        if char["size"] < size - 1 and "Italic" in char["fontname"]:
            continue
        if not lines or y - lines[-1][0]["top"] > 4.5:
            lines.append([])
        lines[-1].append(char)

    for line in lines:
        fields = [""] * (len(cuts) + 1)
        for char in sorted(line, key=lambda c: c["x0"]):
            if char["size"] < size - 1 and char["top"] < line[0]["top"] + 1:
                continue
            field = bisect(cuts, (char["x0"] + char["x1"]) / 2)
            text = char["text"]
            if "BoldItalic" in char["fontname"] and text.strip():
                text = f"[{text}]"
            fields[field] += text
        yield [field.strip() for field in fields]


def summary(pdf):
    # S1 and S2 each span two pages. Carry compound labels across site rows.
    for page in pdf.pages[2:6]:
        proton = page.page_number < 5
        left, width = (168.24, 35.1) if proton else (127.8, 38.16)
        cuts = [94, 133] if proton else [94]
        cuts.extend(left + i * width for i in range(len(SOLVENTS)))
        top = 30 if page.page_number % 2 else 13
        nucleus = "1H" if proton else "13C"
        for row in rows(page, cuts, top, 730, 7.4):
            if row[0]:
                compound = row[0] if row[1] else "residual solvent"
            for solvent, value in zip(SOLVENTS, row[-len(SOLVENTS):]):
                if value not in ("", "-"):
                    yield solvent, nucleus, value, compound, row[1], row[2] if proton else ""


def by_solvent(pdf):
    # S3–S26 have three parallel 1H lists and four parallel 13C lists per page.
    # Derive their positions from the headers as the page margins vary.
    for solvent, page in zip(SOLVENTS, pdf.pages[6:18]):
        headers = [
            word for word in page.extract_words(extra_attrs=["size"])
            if word["text"] == "shift" and round(word["size"]) == 8
        ]
        if len(headers) != 7:
            raise ValueError(f"Unexpected headings on page {page.page_number}")
        for nucleus, group, bottom in [
            ("1H", headers[:3], headers[3]["top"] - 22),
            ("13C", headers[3:], 725),
        ]:
            count = 4 if nucleus == "1H" else 3
            cuts = []
            for header in group:
                center = (header["x0"] + header["x1"]) / 2
                cuts.extend(center - 16 + 32 * i for i in range(count))
            for row in rows(page, cuts[1:], group[0]["top"] + 7, bottom, 6):
                for i in range(0, len(row), count):
                    value, *mult, site, compound = row[i:i + count]
                    if not value:
                        continue
                    if compound.endswith((" residual", " signal")):
                        compound = "residual solvent"
                    if nucleus == "13C" and " (" in value:
                        value, pattern = value.split(" (")
                        mult = [pattern.removesuffix(")")]
                    yield solvent, nucleus, value, compound, site, "".join(mult)


def convert(pdf):
    # Preserve coincident peaks. The two presentations each have one additional
    # proton signal. S1/S2 supply compound names if the presentations disagree.
    records = {}
    summary_shifts = set()
    matched = 0
    for table in (summary, by_solvent):
        count = 0
        for solvent, nucleus, raw, compound, site, pattern in table(pdf):
            count += 1
            match = re.fullmatch(r"([–-]?\d+\.\d+)(?:–(\d+\.\d+))?", raw)
            if not match:
                raise ValueError(f"Unexpected shift format for {solvent} {nucleus}: {raw!r}")
            low = Decimal(match[1].replace("–", "-"))
            high = Decimal(match[2]) if match[2] else low
            shift = (solvent, nucleus, low, high)
            plain = site.replace("[", "").replace("]", "").replace(" ", "")
            index = (*shift, compound, "" if compound == "residual solvent" else plain)
            if table is summary:
                summary_shifts.add(shift)
                records[index] = site, pattern
            elif index in records:
                matched += 1
                label, mult = records[index]
                records[index] = label or site, pattern or mult
            elif shift not in summary_shifts:
                records[index] = site, pattern
        if count != 2768:
            raise ValueError(f"Unexpected signal count in {table.__name__} tables")

    if len(records) != 2769 or matched != 2765:
        raise ValueError("Unexpected overlap between summary and solvent tables")
    for (solvent, nucleus, low, high, compound, _), (site, pattern) in records.items():
        if low != high:
            site += f" [{low}–{high} ppm]"
        yield solvent, nucleus, compound, site, str((low + high) / 2), pattern


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path, help="original om100106e_si_001.pdf")
    parser.add_argument("tsv", type=Path, help="new local output file")
    args = parser.parse_args()
    try:
        data = args.pdf.read_bytes()
        if hashlib.sha256(data).hexdigest() != PDF_SHA256:
            parser.error("Expected the original ACS Figshare PDF, file 4465249. See docs/fulmer.md.")
        with pdfplumber.open(io.BytesIO(data)) as pdf:
            records = list(convert(pdf))
        with args.tsv.open("x", encoding="utf-8", newline="\n") as output:
            output.write(NOTICE)
            output.write("solvent\tnucleus\tcompound\tsite\tppm\tmultiplicity\n")
            for record in records:
                output.write("\t".join(record) + "\n")
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote {len(records)} rows to {args.tsv}. Source license CC BY-NC 4.0.")


if __name__ == "__main__":
    main()
