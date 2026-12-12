# NMR test data

Run `shasum -a 256 -c SHA256SUMS` from this directory to verify all 26 data files. Four are synthetic sample and blank files. The JEOL fixture omits the embedded pulse program. The remaining 21 files are unmodified selections from the deposits below. Data licenses are separate from the software license. Keep provenance, terms, changes and checksums with each addition. Exclude data without clear redistribution terms.

## Ethyl acetoacetate · Bruker · CDCl₃ · 500 MHz

[BMSE000944](https://bmrb.io/metabolomics/mol_summary/show_data.php?id=bmse000944), DOI [10.13018/BMSE000944](https://doi.org/10.13018/BMSE000944). Francisca Jofre, Mark E. Anderson and John L. Markley, National Magnetic Resonance Facility at Madison. [BMRB distribution terms](https://bmrb.io/bmrb/distribution.shtml) adopt the [wwPDB data policy](https://www.wwpdb.org/about/usage-policies) ([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)). Paths under `bmse000944/` mirror the [archive directory](https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/bmse000944/). Only selected acquisition, spectrum and reference files are included. No pulse program source is bundled.

| Directory under `nmr/set01/` | Direct TD | Indirect TD | Indirect FnMODE |
| --- | ---: | ---: | ---: |
| 1H | 32768 | — | — |
| 13C | 65536 | — | — |
| HH_COSY | 2048 | 128 | 1 |
| 1H_13C_HSQC | 1024 | 256 | 6 |
| 1H_13C_HMBC | 4096 | 128 | 1 |

TD counts stored values along the direct axis, including real and imaginary components. Each raw file contains little-endian 32-bit integers. The ¹H experiment also includes a processed real trace (`pdata/1/1r`) and `procs`.

For a blind processing check, load only `1H/acqus` and `1H/fid`. Compare against the processed trace and the NMR-STAR assignments **after** processing. The deposited centers are 1.290, 2.280, 3.457 and 4.209 ppm. The major triplet and quartet share a spacing of about 7.1 Hz. Weaker lines interleave with the quartet. Taking consecutive maxima across the entire region gives the wrong coupling.

The MOL file represents the keto form. Extra signals around 1.96, 4.98 and 12.12 ppm are consistent with a minor enol form. Leave them unassigned in a keto-only fit and keep them visible in the residual. The enol interpretation is provisional. Keep the STAR file out of the fit. Compare MOL atom numbers against the numeric suffix of `_Atom_chem_shift.Atom_ID`. The `Auth_atom_ID` column uses a different numbering scheme.

## Positional isomers · JCAMP-DX · CDCl₃ · 400 MHz

[Zenodo 24366286, version 1.0.0](https://doi.org/10.5281/zenodo.24366286), Célia Moenho Dos Anjos, Jean-Charles Cousty, Guillaume Malherbe, Alice Gauthier and Pascal Miéville, EPFL. [Record metadata](https://zenodo.org/api/records/24366286) specifies `cc-zero` ([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)). Files in `zenodo-24366286/` retain the original basenames from `FID_dx.zip` under `processed_dx/`. Both are raw ¹H FIDs, with separate real and imaginary NTUPLES pages of 32768 points each. Referencing was not standardized across this collection.

| Filename prefix | Deposited identity | Candidate SMILES |
| --- | --- | --- |
| 4373-61-9 | 2-(m-tolyl)pyridine | `Cc1cccc(-c2ccccn2)c1` |
| 4467-06-5 | 2-(p-tolyl)pyridine | `Cc1ccc(-c2ccccn2)cc1` |

Pass only the FID and acquisition parameters to the analysis. Exclude paths, titles and sample identifiers. Process once per measurement. Account for the digital filter using each acquisition’s GRPDLY (76 here, about 67.98 in the Bruker set).

1. Fit both candidates with identical referencing and parameter constraints. Require the deposited isomer to rank first for both measurements.
2. Supply only the other isomer. Require a poor-match warning on the original data. A system that always abstains fails the first test.
3. Broaden the lines or add noise until diagnostic features disappear. Accept ambiguity and check that confidence does not increase.

Set ranking margins and rejection thresholds on a separate calibration set before scoring. These are depositor identities, not independent per-atom assignments or a statistical validation set.

## Gallic acid · JEOL Delta · DMSO-d₆ · 400 MHz

The [JEOL fixture notes](jeol/README.md) document the CC0 deposit, original checksum and removal of the pulse program from `jeol/1H.jdf`. The raw ¹H experiment retains both 32,768-point float64 planes and the original acquisition parameters.

## HtpG N-terminal domain · Varian VNMR · D₂O · 600 MHz

The [Varian fixture notes](varian/README.md) document the CC0 deposit and reference settings for the ¹H–¹³C HSQC. Load `varian/bmr27037/fid` and `procpar` together. Each of the 256 indirect increments has two alternating States traces of 512 complex points each. Check the ppm calibration before comparing peak positions with the depositor’s spectrum.

## Initial reader check

Using [Ferric b91148c](https://github.com/debsahu/ferric/tree/b91148c1fded3d35fe51b0897b87a3ea18e7699b), `nmr_core::fid::read_fid_auto` read all five Bruker directories with the expected nuclei, dimensions and indirect modes. Its `octet_analyt::jcamp_spec1d::read_jcamp` rejected both raw JCAMP files. Keep raw complex FIDs and processed JCAMP spectra as separate support claims. This check did not validate processing or assignment.

## Matched blank and sample

[Generator](subtraction/generate.py) and four generated files are original ReNMR test material under MIT OR Apache-2.0. These are synthetic Bruker-format complex ¹H recordings, with a 500 MHz observation frequency and a 5 kHz sweep. Open the entire `subtraction` directory and choose **01 Sample**. With **Process → Subtract a recorded blank**, use **02 Blank** at scale 1. The line at 6.500 ppm should disappear. Lines at 3.250 and 1.500 ppm should remain. This demonstrates phase-coherent subtraction in a controlled case. It does not test the drift or gain mismatch of independent measurements.
