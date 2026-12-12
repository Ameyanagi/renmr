# Reference and alignment workflow

Open a processed ¹H or ¹³C trace and choose **Reference**. The solvent field starts from the acquisition metadata. Correcting this field affects local suggestions only. It does not rewrite the acquisition or change the reference.

**Check the pattern first.** A proposed anchor shows the observed center and proposed correction. **Use** fills in the target. Review it, then choose **Set reference** to shift the axis. **Undo** restores the previous analysis. A structure fit and a solvent suggestion are independent. The existing provisional TMS option is separate and can be removed.

ReNMR recognizes eight common solvent names and aliases for CDCl₃, DMSO-d₆, CD₃OD, CD₃CN, acetone-d₆, C₆D₆, CD₂Cl₂ and THF-d₈. The [anchor list](../crates/renmr/src/reference.rs) uses typical practice values. For example, the CDCl₃ targets are 7.26 and 77.16 ppm. Published numbers differ with conditions and conventions. See the [University of Southampton solvent properties sheet](https://www.southampton.ac.uk/assets/imported/transforms/content-block/UsefulDownloads_Download/A5FAA916F61B48B39A9BB314B4C24D2D/Properties%20of%20Selected%20Deuterated%20Solvents%20for%20NMR%20Spectroscopy.pdf) and [residual peak reference](https://nmr.chemicalhelper.com/nmr-solvent-residual-peaks).

The search allows ±0.04 ppm for proton centers and ±0.25 ppm for carbon centers. The CDCl₃ carbon test needs a triplet with both spacings within 5 Hz of 32 Hz. With no declared solvent, the other supported patterns need at least two distinct centers suggesting a common correction. A lone proton singlet cannot identify an unknown solvent. Water and exchangeable OH signals are excluded from the built-in anchors. Large offsets need a known line entered manually. These are indirect solvent suggestions from ¹H and ¹³C, without a ²H lock measurement.

## Compare local data

Under **Local references → Open reference file…** choose one file.

* A UTF-8 TSV compares the selected line to candidate impurities, keeping all hits in the named solvent within ±0.04 ppm for ¹H or ±0.5 ppm for ¹³C. The table remains available when switching spectra in this session. [Table format and optional Fulmer conversion](fulmer.md) describe the fields and licensing.
* An [nmrshiftdb2 SDF with signals](shiftdb.md) compares all picked positions, using multiplet centers when available for protons. The app searches all solvents, including unreported ones, and shows up to five candidate spectra, the number of matched positions, mean absolute error and InChIKey. The solvent box filters the TSV and anchor lookup only. For a curated peak list and explicit solvent filter use the CLI. The native build streams the local SDF. The browser loads the selected file into memory and may pause during search.

The database search compares shift lists. It supplies no guaranteed coupling network or purity estimate. Use a [spin library](validation.md) containing shifts, multiplicities of equivalent nuclei and coupling constants for a quantitative comparison of line shapes. The app does not upload the spectrum or send a query to a remote service.
