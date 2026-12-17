# Reference and alignment workflow

Open a ¹H or ¹³C trace and press **R**. You can also choose **Reference**, **Check DSS** or **Check TMS** in the toolbar. The solvent field starts from the acquisition metadata. Correcting this field affects local suggestions only. It does not rewrite the acquisition or change the reference.

## Check VNMR metadata

For a Varian proton axis, ReNMR keeps the center calculated from `rfl` and `rfp` when available. If `reffrq` implies a center more than 0.2 ppm away, the import warning shows both values. Either reference can be stale. Compare a known peak with a related acquisition before applying a correction. An incorrect reference can put the solvent entirely outside the automatic search window.

An additional warning identifies proton homodecoupling (`homo=y`). For 1D protons, the offset in Hz is `hdof − tof`. Older files can supply `dof` on an identified proton decoupler channel, including one setting per array step. If the frequency is unknown or outside the sweep, the warning omits the offset. Compare the irradiated trace with an ordinary acquisition before interpreting a missing splitting as zero coupling.

For single-phase VNMR `gCOSY` with `phase=1`, `refsource1=sfrq` and proton F1, ReNMR reverses the indirect frequency direction during processing. Check the diagonal before using cross-peaks. If the saved centers differ by more than one acquired F1 bin, the reader flags the difference and retains both centers.

## Inspect a possible standard

Look at the sample preparation record first. **Select for review** selects the line and fills in its target. The axis stays fixed. Choose **Set reference** after confirming the identity of the standard. ReNMR adds the target minus the observed shift to every position on the direct axis. This reprocesses the trace and clears affected fits, manual picks and custom integrals. **Undo** returns to the previous analysis. The report records the original evidence and whether you used the proposal.

On eligible raw 1D proton acquisitions, **Automatic ¹H reference** can apply a provisional correction before manual offsets. In CDCl₃ a single line within 0.02 ppm of zero with a compatible chloroform signal can pass the near-zero check. For larger TMS offsets in CDCl₃ and for DSS in D₂O, the [automatic check](../crates/renmr/src/process/proton_reference.rs) requires carbon satellite evidence and a matching pattern in the rest of the spectrum. A lower-signal DSS proposal based on the split propyl groups alone requires manual review. These checks never use the water peak as an anchor. If no standard was added, choose **Remove assumed reference**. A fitted singlet at the standard may draw all its support from the reference.

The low-signal DSS check requires all eleven expected propyl lines. If both expected carbon satellite positions also show plausible weak signal, the line-height limit allows one noise standard deviation of uncertainty. This can add a suggestion for review. It leaves the automatic correction unchanged.

If your sample record identifies the internal standard, press **R** and choose **My sample contains DSS** or **My sample contains TMS** on an unreferenced proton spectrum. When the program already has a candidate, use **Select for review** instead. Check the proposed line, then choose **Set reference** to apply the offset. Set the reference before assigning shifts. Applying it clears fits and pending starts. Undo restores the previous analysis.

The same check is available through `process::declared_proton_reference` and the [batch evaluator](fit-validation.md). The declaration supplies only the identity. The processed spectrum must contain a narrow, isolated line with signal-to-noise of at least 25, within 0.25 ppm for DSS in D₂O or 0.10 ppm for TMS in CDCl₃, DMSO-d₆, CD₃OD or acetone-d₆. The check skips offsets below 0.005 ppm, unsupported combinations and traces with an existing automatic correction. Skip manually referenced spectra too. The automatic check still uses its own spectral evidence.

The fit warns when a singlet lies within one sample or half its fitted linewidth of the marked standard, whichever is larger. The intensity of an overlapping standard can make an unsupported molecular assignment appear convincing.

In the [BMRB 5-methyluridine recording](https://doi.org/10.13018/BMSE000759), the proposed DSS shift is −0.15560 ppm. Taking that line as zero adds 0.15560 ppm to each proton shift. The doublet at 5.7524 moves to 5.9080 ppm. Its 4.712 Hz line spacing stays the same.

[![DSS selected for review on the original proton axis with automatic referencing off.](images/reference-dss.png)](images/reference-dss.png)

* **¹H**. The program checks for a strong, isolated line and signal at both expected ¹³C satellite positions. Those two positions are test locations. In D₂O it also looks for three groups compatible with the propyl chain of DSS. In CDCl₃, methanol-d₄, acetone-d₆ or DMSO-d₆ it checks a silicon satellite pair and a solvent signal. Other silanes and mixtures can mimic these patterns. The 118.4 Hz satellite separation and −0.0017 ppm displacement are empirical search settings.
* **¹³C**. A CDCl₃ triplet or a CD₃OD, acetone-d₆ or DMSO-d₆ septet can support a comparison with an isolated possible zero marker. Solvent-only estimates and a near-zero line in D₂O carry a high-risk warning. D₂O supplies no independent carbon line. Check the measured pattern, solvent conditions and offset before proceeding. Signed spectra such as DEPT are excluded.

In the [BMRB ethyl acetoacetate recording](https://doi.org/10.13018/BMSE000944), setting a possible TMS line to zero gives −0.0101 ppm. Using the solvent center at 77.0631 ppm with a target of 77.16 ppm would give +0.0969 ppm. The difference exceeds 0.1 ppm. Verify which reference the experiment used before matching to a shift list.

[![A possible carbon zero marker and the measured CDCl₃ pattern give different offsets.](images/reference-carbon.png)](images/reference-carbon.png)

A manual nonzero offset suppresses fresh proposals. On an automatically referenced trace, review **Assumed TMS** or **Assumed DSS** first. The marker checks use the original solvent metadata and measured trace, independently of the edited peak list or lookup filter. See the [IUPAC recommendations](https://bmrb.io/standards/iupac_2008.pdf) and [Fulmer et al.](https://doi.org/10.1021/om100106e) for conventions and typical solvent shifts.

## Check a solvent peak

**Check the pattern first.** A proposed anchor shows the observed center and proposed correction. **Use** fills in the target. Review it, then choose **Set reference** to shift the axis. **Undo** restores the previous analysis. A structure fit and a solvent suggestion are independent. The provisional automatic correction can be removed independently.

ReNMR recognizes eight common solvent names and aliases for CDCl₃, DMSO-d₆, CD₃OD, CD₃CN, acetone-d₆, C₆D₆, CD₂Cl₂ and THF-d₈. The [anchor list](../crates/renmr/src/reference.rs) uses typical practice values. For example, the CDCl₃ targets are 7.26 and 77.16 ppm. Published numbers differ with conditions and conventions. See the [University of Southampton solvent properties sheet](https://www.southampton.ac.uk/assets/imported/transforms/content-block/UsefulDownloads_Download/A5FAA916F61B48B39A9BB314B4C24D2D/Properties%20of%20Selected%20Deuterated%20Solvents%20for%20NMR%20Spectroscopy.pdf) and [residual peak reference](https://nmr.chemicalhelper.com/nmr-solvent-residual-peaks).

The solvent lookup allows ±0.04 ppm for proton centers and ±0.25 ppm for carbon centers. The CDCl₃ carbon test needs a triplet with both spacings within 5 Hz of 32 Hz. With no declared solvent, the other supported patterns need at least two distinct centers suggesting a common correction. A lone proton singlet cannot identify an unknown solvent. Water and exchangeable OH signals are excluded from the built-in anchors. For larger offsets, verify a standard as above or supply a known line manually. These are indirect solvent suggestions from ¹H and ¹³C, without a ²H lock measurement.

## Compare local data

Under **Local references → Open reference file…** choose one file.

* A UTF-8 TSV compares the selected line to candidate impurities, keeping all hits in the named solvent within ±0.04 ppm for ¹H or ±0.5 ppm for ¹³C. The table remains available when switching spectra in this session. [Table format and optional Fulmer conversion](fulmer.md) describe the fields and licensing.
* An [nmrshiftdb2 SDF with signals](shiftdb.md) compares all picked positions, using multiplet centers when available for protons. The app searches all solvents, including unreported ones, and shows up to five candidate spectra, the number of matched positions, mean absolute error and InChIKey. The solvent box filters the TSV and anchor lookup only. For a curated peak list and explicit solvent filter use the CLI. The native build streams the local SDF. The browser loads the selected file into memory and may pause during search.

The database search compares shift lists. It supplies no guaranteed coupling network or purity estimate. Use a [spin library](validation.md) containing shifts, multiplicities of equivalent nuclei and coupling constants for a quantitative comparison of line shapes. The app does not upload the spectrum or send a query to a remote service.
