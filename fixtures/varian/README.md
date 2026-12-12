# Varian VNMR raw data

## Included experiment

Theresa A. Ramelot and colleagues, Northeast Structural Genomics Consortium, [BMRB 27037](https://bmrb.io/data_library/summary/index.php?bmrbId=27037), HtpG N-terminal domain. The two files in `bmr27037/` are unmodified copies of `fid` and `procpar` from the [constant-time ¹H–¹³C HSQC directory](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr27037/timedomain_data/bmr27037td/ER697A_Chsqc_ct_4_13_15_600v.fid/). No pulse program or processing scripts are bundled. The [BMRB distribution terms](https://bmrb.io/bmrb/distribution.shtml) apply the [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies) and [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) to these data.

The binary header reports 512 blocks with one trace each, status 0x45 (big-endian signed 32-bit integers), and 1,024 scalar values per trace. The first complex point is (3162, −1285). The 256 increments each contain two alternating States traces. The [depositor’s conversion settings](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr27037/timedomain_data/bmr27037td/ER697A_Chsqc_ct_4_13_15_600v.fid/fid.com) confirm the layout and spectral widths.

The acquisition parameters give centers of 4.623 and 40.101 ppm using `(sw / 2 - rfl + rfp) / sfrq` and its indirect analogue. The depositor used 4.677 and 34.874 ppm in NMRPipe. Check the reference before comparing peak positions. The reader preserves measured samples without applying block-level drift or phase corrections.

## External 1D checks

The [nmrXiv S325 record](https://doi.org/10.57992/nmrxiv.p57.s325) provides ¹H, ¹³C and DEPT float32 experiments in [3b_Varian.zip](https://s3.uni-jena.de/nmrxiv/production/archive/0fbc919c-c394-409d-94d4-8b04aee92a36/3b_Varian.zip). Its [metadata](https://nmrxiv.org/api/v1/S325) specifies CC BY 4.0. These files are external to this repository. The ¹H trace has 16,384 complex points, the two carbon traces 32,768 each. A forward FFT of the stored pairs places the CDCl₃ carbon triplet near 77 ppm on a descending axis.

## Format references

- [VNMR 6.1C Getting Started, frequency referencing](https://www2.chem.wisc.edu/~cic/nmr/Guides/Varian_VNMR_manuals/VNMR_Getting_Started--VNMR_6_1C_01-999160-00_rev_A0800--0199916000a.pdf#page=235)
- [VNMR 6.1C Liquids NMR, phase cycling and storage order](https://www2.chem.wisc.edu/~cic/nmr/Guides/Varian_VNMR_manuals/VNMR_Liquids_NMR_User_Guide--VNMR_6_1C--01-999161-00_Rev_B0801--0199916100b.pdf#page=94)
- [OpenReadout VNMR header and procpar layout](https://openreadout.github.io/openreadout/formats/varian-nmr.html). Its corpus table labels the BMRB example float32. The archived status word has the integer bit set and the float bit clear.
