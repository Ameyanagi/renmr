# Your first spectrum

ReNMR opens to a blank workspace ready for your experiment folders, files, ZIP archives, `.renmr` studies, or `.nmrium` files. To try the walkthrough below, click **Explore the example** on the start screen (or choose **Open → Explore example (BMRB 000944)**) to load three recordings of **ethyl acetoacetate**, then use the proton spectrum to test the proposed structure and follow an unexplained line into the HSQC and carbon spectra. Use **Open → New blank workspace** at any time to clear back to a blank screen (undoable with **Cmd/Ctrl+Z**). The whole exercise runs locally.

[Download ReNMR](releases.md){ .md-button .md-button--primary } [Open your own files](formats.md){ .md-button } [Build from source](install.md)

[![Proton spectrum with a selected quartet, measured coupling and ReShiki drawing](images/workspace.png)](images/workspace.png)

When you drop your own 1D proton recording, ReNMR can [fit a drawing or propose local spin groups](fitting.md). The [fit checks](fit-validation.md) explain how to distinguish a convincing overlay from a supported assignment.

## 1. Check the recording

Start on **¹H**. Choose **Process** or press **B**. The lower pane shows the original complex signal, called the free induction decay (FID). The strip below it records the filter delay, window, FFT size, phase and baseline settings.

In this example, the tail still contains signal. Check for ripples either side of a strong peak. Use [phase and baseline correction](processing.md) if needed. Press **Esc** to return.

## 2. Choose the evidence

In **Experiments**, include only recordings from the same sample. A raw acquisition and its vendor-processed spectrum represent the same measurement. Keep just one as evidence. Changing the included set clears current structure fits. To compare multiple 1D spectra of the same nucleus (such as reaction timepoints, VT series, or Varian arrays), toggle individual traces or click **Stack all** to switch between **Overlay**, **Stack**, and **Staggered** array views (with **Normalized** or **Same scale** intensity), and use **Process → Apply to compared / all spectra** to propagate compatible processing settings in one undoable batch (preserving individual chemical shift offsets unless edited).

With **Find by formula**, compare candidates using the same selected experiments. If even the leader has conflicting evidence, check which spectra control its lead. For example, *Ambiguous without HSQC* means the best candidate changes or the lead falls below 0.05 when HSQC is omitted. ReNMR tests each omission against the full candidate pool, including structures outside the 100 displayed. The reported order and scores still use all selected experiments. These scores are heuristic.

For a secondary alkyl ester, the proton on R₂CH–O–C(=O) starts near 4.9 ppm. The starting values for methyl and primary alkyl esters are 3.75 and 4.1 ppm. These are approximate priors. Compare the methine signals in the [supplementary spectra from Britton, Dalziel and Raston](https://doi.org/10.1039/C4RA11777H), entries 10–12.

The example already has a structure. When using your own data, paste a drawing or SMILES under **Structure**, or open the analysis from [ReShiki](reshiki.md). You can inspect peaks and integrals without a candidate.

### Examine the structure

Choose **Larger** beside **Structure** to widen the drawing. Click an atom or a label to follow the same site in the spectrum. Choose **Compact** to return to the usual panel. These controls change the display only.

[![ReShiki draws 5-methyluridine from the supplied MOL file beside its recorded proton spectrum.](images/structure-large.png)](images/structure-large.png)

The example above uses the [5-methyluridine acquisition and MOL file from BMRB](https://doi.org/10.13018/BMSE000759). ReShiki uses a two-dimensional drawing for display. Loading coordinates does not establish the solution conformation or the absolute stereochemistry.

If a drawing has disconnected parts, select an atom and choose **Inspect part**. Use the arrows for the other parts and **All parts** to restore the complete drawing. The full structure always goes into the analysis. Two parts of a salt need not represent two independently observable compounds.

[![The organic ion is enlarged. The part indicator and caption explain that both parts remain in the drawing.](images/structure-part.png)](images/structure-part.png)

The [serotonin spectrum from BMRB](https://doi.org/10.13018/BMSE000757) illustrates this view with a manually drawn hydrochloride hypothesis. The proton spectrum alone cannot identify the counterion.

## 3. Fit the proton spectrum

Choose **Fit & assign** for a fresh automatic fit. To guide the optimizer, [assign one or more shifts by clicking the drawing](fitting.md#start-a-fit-by-clicking-the-structure). The measured trace is black, the fitted trace blue and the difference red. Choose **Offset** to separate the traces vertically. Open **Simulation** to compare each start with its fitted value, including linewidth.

[![Provisional assignment with measured and fitted traces, residuals and the linked structure](images/assignment.png)](images/assignment.png)

The four main proton groups can agree with the drawing while smaller signals remain unexplained. Check the [fit and its residuals](fitting.md) before accepting assignments.

## 4. Follow an unexplained line & carbon multiplicity typing

1. Open **Residuals** and select the line near **1.96 ppm**.
2. Follow the HSQC link near **1.97 / 21.2 ppm**.
3. Follow the nearby **¹³C** line around **21.23 ppm**.

The extra correlation is evidence worth investigating. The deposited drawing shows the keto form. A minor enol form could account for some extra signals, but this comparison alone cannot identify them.

When a ¹³C spectrum is opened alongside linked **DEPT-135**, **DEPT-90**, **DEPT-45**, **DEPTQ-135**, **APT**, or **¹H–¹³C HSQC** (standard or multiplicity-edited) experiments, the **¹³C Peaks** table shows a **Type** column (`C`, `CH`, `CH₂`, `CH₃`, or explicit unresolved badges such as `CH/CH₃`, `C/CH₂`, and `CHn`) together with polarity-sanity warnings and one-click **Invert ±180°** toggles. Confirm or override any carbon multiplicity in the peak inspector, set non-standard experiment roles under **Experiments → Carbon editing role**, and export unambiguous `(C)`, `(CH)`, `(CH₂)`, `(CH₃)` annotations in **Journal SI text** and **Analysis report** (while keeping unresolved ambiguities omitted with explicit warnings).

For quantitative NMR (**qNMR**), click **qNMR** in any 1D results table bar to calculate internal-standard **purity (% w/w)**, **molar ratio (n_x / n_std)**, **analyte mmol/mg**, and **NMR reaction yield %** with curated internal-standard presets (TMB, DMSO₂, maleic acid, 1,4-DNB, benzyl benzoate, TCNB, PhCF₃, Ph₃PO), automatic molar-mass calculation from the loaded chemical structure, multi-signal averaging, first-order **GUM uncertainty propagation** (with Welch–Satterthwaite Student's t coverage factor when small-sample scatter dominates) and variance-share breakdown, and a **relaxation-delay guard** (T_R = d₁ + AQ read from Bruker `acqus`, Varian `procpar`, or JCAMP `$D`/`$D1` vs. standard and analyte T₁ and pulse flip angle). qNMR setups are included in the **Analysis report** and persisted in `.renmr` study archives.

## 5. Save the analysis

Use **Export → Save study (.renmr)…** to save the open experiments, raw acquisitions, processing settings, reference evidence, manual peak edits, integral ranges, 2D external trace selections and volume boxes, signal tags, multiplet overrides, custom signal grouping, excluded heteronuclear coupling partners, zoom views and linked structure in a single versioned `.renmr` archive. Reopen a saved `.renmr` study or import an **NMRium `.nmrium` workspace** (plain JSON or zipped archive, with 1D/2D spectra, embedded V2000/V3000 structures, and 1D integral/multiplet ranges) through **Open → Open files, ZIP, .renmr, .nmrium…** or by dropping it onto the workspace; opening a study over existing work can be undone with **Cmd/Ctrl+Z**. Active spin fits, mixture fits, simulation drafts and formula search rankings are not saved in v1—export the **Analysis report** before closing if you need to archive fitted parameters and residuals. Use **Export → Publication figure…** to export 1D and 2D figures as vector **SVG**, vector **PDF**, or high-DPI **PNG** with physical dimensions, zoomed multiplet insets, external 1D marginal traces, 2D volume boxes, and embedded ReShiki structures, **Export → Spectrum JCAMP-DX (.jdx)…** for processed 1D spectra in IUPAC JCAMP-DX 5.00 format (HZ abscissa + `.SHIFT REFERENCE`, real XYDATA or complex NTUPLES), **Export → NMReDATA (.nmredata.sdf)…** for NMReDATA v2.0 `.nmredata.sdf` records (V2000 structure, assignments, Level 0/1 interchangeable labels, 1D/2D peak lists with `Spectrum_Location=none`, requiring at least one assignment), or **Export → Spectrum CSV…** for raw traces.

[![Export menu showing Save study (.renmr) alongside Spectrum CSV and Analysis report](images/study-export.png)](images/study-export.png)

### Identify the input behind a report

Under **Experiments → Acquisition**, the first 16 hexadecimal digits of **Input ID** identify the decoded spectrum or FID. Compare the complete SHA-256 in the study report when two acquisitions have the same display name. Reprocessing or changing the structure leaves that ID unchanged. Subtraction produces a new signal, with its own ID. The report identifies the current structure even before fitting. Development packages record the source commit when the build provides it.

The input ID does not cover filenames, vendor file headers, individual processing steps or the structure. Retain the vendor data for reproduction. To recompute version 1, hash these bytes in order, with little-endian unsigned 64-bit counts and IEEE 754 binary64 values.

1. ASCII `ReNMR input v1`, one zero byte, one byte for the processed flag, then the axis count.
2. For each axis, direct first, append the UTF-8 nucleus byte count and bytes, point count, sweep width in Hz, frequency in MHz, center in ppm and delay in points. Append a mode byte (Direct 0, QF 1, States 2, States-TPPI 3, Echo-Antiecho 4, TPPI 5) and one conjugation flag byte. Flags use 0 or 1.
3. Append each decoded complex sample as real then imaginary, direct axis fastest.


The example recordings and structure come from [BMRB bmse000944](https://doi.org/10.13018/BMSE000944). See [licenses and attribution](licenses.md).
