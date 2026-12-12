# Optional local impurity reference

The [converter](../scripts/import-fulmer.py) reads a local copy of the supporting information for [Fulmer et al., *Organometallics* (2010)](https://doi.org/10.1021/om100106e). It creates a UTF-8 peak list for ReNMR’s [reference table reader](../crates/renmr/src/reference.rs).

## Source and permitted use

[ACS Figshare](https://doi.org/10.1021/om100106e.s001) lists the supporting information under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). That license requires attribution, a link to the license and an indication of changes when sharing, and permits noncommercial use only. Check that you have the rights needed for your intended use. The converter carries the project’s MIT or Apache-2.0 terms. Those terms do not relicense the source data.

Obtain the original `om100106e_si_001.pdf` from the linked record if permitted. Keep the PDF and generated TSV in a private directory outside the repository and release packages. Retain the attribution and source information at the top of the TSV.

## Conversion

Run from the repository root. The first command lets uv prepare Python 3.10 or newer and the optional pinned pdfplumber dependency. This setup can require network access. The conversion runs offline.

```sh
uv run scripts/import-fulmer.py --help
uv run --offline scripts/import-fulmer.py \
  "$HOME/Documents/om100106e_si_001.pdf" \
  "$HOME/Documents/fulmer.tsv"
```

The script reads only a local PDF and creates a new file. Choose an unused output path. Because extraction depends on the page layout, it checks the SHA-256 digest of ACS Figshare file 4465249 before parsing. Reprinted, rescanned or modified PDFs will fail this check.

## Coverage and interpretation

The original PDF produces **2,769 distinct rows** across 12 solvents, with 1,288 proton and 1,481 carbon observations. This includes 58 impurity labels and 41 residual solvent observations. After the attribution lines beginning with `#`, the header names six tab-separated fields in order.

| Field | Interpretation |
| --- | --- |
| `solvent` | ASCII solvent name, such as `CDCl3` or `DMSO-d6` |
| `nucleus` | `1H` or `13C` |
| `compound` | Impurity name or `residual solvent` |
| `site` | Formula with inline digits and brackets around a typographically emphasized atom where available |
| `ppm` | Signed decimal shift, or the arithmetic midpoint of a reported interval |
| `multiplicity` | Source pattern and any accompanying coupling values in Hz, blank where unspecified |

The converter keeps the original bounds of all 85 intervals in the site field. A midpoint can have an extra decimal place from arithmetic. It does not indicate an individually resolved peak or greater measurement precision.

Tables S1–S2 and S3–S26 each contribute 2,768 observations. The converter matches 2,765 across both presentations by solvent, nucleus, shift or interval, compound and site. Each presentation has one additional proton observation, and the output retains both. Two carbon observations have conflicting compound labels in S2 and S8. The converter keeps the S2 labels. It uses the individual solvent tables for solvent sites and solvent-specific multiplicities. Different sites and compounds can share a shift.

Missing cells and observations mentioned only in prose or footnotes are excluded. Consult the original notes for qualifications, reactions and exchange effects. Treat a match as a candidate for review against the recorded spectrum.
