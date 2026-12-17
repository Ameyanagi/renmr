# Choosing and checking 1D NMR corrections

Start with the complex acquisition when available. Compare the same weak multiplet and the same broad line after each change. A quiet baseline alone can reward a method that removes part of the signal.

## Separate acquisition effects from phase

* **Digital filter.** [nmrglue’s Bruker reader](https://nmrglue.readthedocs.io/en/latest/reference/generated/nmrglue.fileio.bruker.rm_dig_filter.html) distinguishes an explicit group delay from a firmware and decimation lookup. [RSpin’s automatic pipeline](https://github.com/Ameyanagi/RSpin/blob/51ef8949a1bc46c8448ef1732a090fedef9c67c9/crates/rspin-processing/src/auto_processing.rs) separates time origin, transform settings and residual phase. [ReNMR](../crates/renmr/src/process.rs) skips whole samples before zero filling and rotates the transformed signal for the fractional remainder. One unaccounted dwell produces a full turn across the sweep. Check delay metadata before accepting a large fitted slope.
* **Window and sampling.** [NMRPipe EM](https://spin.niddk.nih.gov/NMRPipe/ref/nmrpipe/em.html) specifies exponential weighting as `exp(−π × LB × t)` with LB in Hz and time in seconds. ReNMR fixes the first retained 1D sample weight at 0.5 independently of LB. Compare with LB zero when checking a close splitting. Stronger damping suppresses the tail and broadens lines. Zero filling samples the Fourier transform more finely but cannot recover a missing decay.
* **Truncation and noise.** The [MR spectroscopy consensus on signal processing and S/N](https://pmc.ncbi.nlm.nih.gov/articles/PMC7887137/) describes ringing from a non-decayed FID and the importance of specifying the peak and noise measure. [ReNMR’s checks](../crates/renmr/src/process/quality.rs) look for coherent power in the unwindowed tail and compare the largest spectral excursion with a robust noise estimate from local windows. A solvent line can dominate that ratio. Inspect the analyte against nearby noise before relying on a weak integral. These checks are screening heuristics.

## What determines the phase?

| Approach | Evidence and practical limit |
| --- | --- |
| Regional phases | [Zorin, Bernstein and Cobas (2017)](https://pubmed.ncbi.nlm.nih.gov/28218950/) describe automatic high-resolution phasing. [RSpin’s Regions implementation](https://github.com/Ameyanagi/RSpin/blob/51ef8949a1bc46c8448ef1732a090fedef9c67c9/crates/rspin-processing/src/auto_phase/regions.rs) estimates local phases against endpoint baselines and fits a line with outlier rejection. A single cluster constrains local phase much better than slope. |
| Complex line shape | The [DISPA approach of Herring and Phillips (1984)](https://doi.org/10.1016/0022-2364%2884%2990083-0) exploits the geometry of absorption and dispersion for an isolated Lorentzian. [ReNMR’s own estimator](../crates/renmr/src/process/phase.rs) fits complex lines with a local background and uses robust circular regression. Check overlapped or distorted lines independently. For edited spectra a fit modulo 180° leaves the overall polarity ambiguous. |
| Global entropy | [Chen et al. (2002)](https://doi.org/10.1016/S1090-7807%2802%2900069-1) developed ACME to minimize entropy derived from normalized spectral derivatives. [nmrglue](https://github.com/jjhelmus/nmrglue/blob/master/nmrglue/process/proc_autophase.py) adds a penalty for negative intensity and permits bounds on first-order phase. A positivity penalty conflicts with genuine negative peaks. |
| Joint optimization | [Sawall et al. (2018)](https://pubmed.ncbi.nlm.nih.gov/29510348/) optimize phase and baseline together. For a sequential workflow, inspect the phased spectrum with baseline subtraction disabled to expose dispersive wings that a flexible curve might absorb. |

For unsigned 1D data, the [phase estimator](../crates/renmr/src/process/phase.rs) compares the phase of resolved lines with the phase inferred from their wings. If neither estimate has strong support it also tests a coherent moment over the sweep. A weakly supported wing estimate must at least halve negative power relative to both alternatives after the same baseline correction. This positivity check is skipped on signed traces. Strong lines concentrated near one frequency can leave the phase slope uncertain.

### Check a short carbon acquisition

An FID can end before the signal decays. Its Fourier transform then has side lobes, even with the correct phase. The 1D estimator uses the duration remaining after the digital filter delay. In units of a sampled frequency bin, it multiplies a candidate complex line at pole `p` by `1 − exp(−i k (x − p))` with `k = 2π × retained points / FFT size`. At coarser spacings, `k` scales with the spacing. The fit includes a complex offset and slope. Imported frequency spectra lack this acquisition history and keep the ordinary pole model.

For a crowded positive multiplet, the phases of individual lines can disagree. ReNMR checks the phase of the two outer wings across several separated regions. For edited spectra it uses relative signs and declines ambiguous phase ramps. A single known CH or CH₂ can help verify which polarity corresponds to each group. The pulse program and acquisition still determine the interpretation.

1. Run `python3 scripts/sample-phase.py phase-example` and open each generated directory. Both contain synthetic, deliberately short FIDs.
2. Check **Process** or the exported study. The ordinary carbon control uses +124° at the carrier and −177° per sweep. The DEPT-like control uses +54° and +136°. Its second and fifth main lines have the opposite sign to the other four. A global inversion can be equivalent for the phase estimate.
3. Zoom in around 169 ppm. The tail warning and satellite-like oscillations are expected. Try a stronger exponential window and inspect the wider peak. The [Stanford NMR facility guide](https://web.stanford.edu/group/chem-NMR/help_docs/apodization.htm) describes the weighting trade-off.
4. Run `cargo run --release --locked -p renmr --example phase_challenge -- 157970123 100` for 1,200 synthetic acquisitions. Each row records the applied and estimated angles, phase error across the signal windows, and separate shape and area errors. Missing estimates receive zero correction. The DEPT error allows one global polarity reversal.

## Baseline choice

[Whittaker smoothing as developed by Eilers (2003)](https://pubmed.ncbi.nlm.nih.gov/14570219/) balances fit against roughness. With a second-difference penalty, increasing λ makes the fit resist curvature. The spacing of the fitted samples matters, so a λ tuned on a full spectrum need not transfer to a grid of medians.

[ReNMR’s baseline code](../crates/renmr/src/process/baseline.rs) uses the [baselines Rust crate](https://github.com/Ameyanagi/baselines/tree/a70e70fbe39329b17672866ec6e550ea6ce0baa1/src/whittaker). Its default robust method uses the crate’s [second-order solver](https://github.com/Ameyanagi/baselines/blob/a70e70fbe39329b17672866ec6e550ea6ce0baa1/src/linalg/pentadiagonal.rs) with ReNMR weights that suppress active windows and large residuals of either sign. Check broad resonances with fewer smoothing intervals and with correction off. For predominantly positive absorption spectra, two alternatives use a finer median grid.

On complex 1D data with at least 1,536 points, **Robust** first checks for well resolved absorption lines of either sign. A single profile must agree within 2% RMS of the fitted height after allowing for a linear background. For a pair of broad lines, a joint fit to the complex data must agree within 5% RMS of the weaker peak, with near-absorption phase and distinct centers. These local tests protect areas during background estimation. They do not assign a multiplet. Conforming lines are set aside during baseline estimation and added back at their original amplitude. The correction estimates drift on up to four median windows per requested interval, with at least 32 samples per window. Real-only input and shorter traces retain the coarser grid.

The robust method also reduces baseline weights farther around consecutive active windows that may contain an unresolved broad signal. With little evidence for narrow peaks it keeps wider protection. Inspect the removed curve for any signal lost from broad envelopes.

Run `cargo run --locked --release -p renmr --example baseline_challenge -- 61772003 80` for 1,360 synthetic acquisitions. The example compares signed integrated areas, line shapes and quiet windows with known clean data. It fixes phase to isolate the baseline response. Broad overlapping signals can still lose area. Comparing the removed curve with the input can reveal overcorrection.

* [AsLS, Eilers and Boelens (2005)](https://prod-dcd-datasets-public-files-eu-west-1.s3.eu-west-1.amazonaws.com/dd7c1919-302c-4ba0-8f88-8aa61e86bb9d) assigns smaller weight above the fit. Strong asymmetry can pull the fit below the center of the noise.
* [arPLS, Baek et al. (2015)](https://pubmed.ncbi.nlm.nih.gov/25382860/) updates logistic weights using estimated noise. Negative resonances or phase errors can contaminate that estimate.

An NMR-specific comparator, [Xi and Rocke (2008)](https://dmrocke.ucdavis.edu/papers/Xi%20and%20Rocke%20Baseline%202008.pdf), estimates noise variance with local regression and uses it to tune a penalized lower-envelope fit. This suggests testing the same spectrum at several noise levels while tracking area retention.

## Workflow requests worth testing

These are examples from other projects and proposals for validation here.

* NMRium users requested a [movable pivot](https://github.com/cheminfo/nmrium/issues/3482) and reported [phasing trouble with excluded zones](https://github.com/cheminfo/nmrium/issues/4235). Test excluding solvent from scoring while keeping the original frequency coordinates and full-sweep phase ramp.
* Requests to [show the median window](https://github.com/cheminfo/nmrium/issues/4303) and [remember anchors](https://github.com/cheminfo/nmrium/issues/4312) suggest displaying the samples used and saving their positions. [RSpin’s serializable operations](https://github.com/Ameyanagi/RSpin/blob/51ef8949a1bc46c8448ef1732a090fedef9c67c9/crates/rspin-processing/src/recipe_1d.rs) provide an example of replaying processing steps.
* [MetaboLabPy](https://pmc.ncbi.nlm.nih.gov/articles/PMC11767891/) compared independent phasing with using a manually phased first spectrum to guide a series. For matched acquisitions, compare both approaches on weak lines before applying one recipe to a batch.

Run `cargo run --locked --release -p renmr --example correction_quality` for [synthetic controls and a Bruker comparison](../crates/renmr/examples/correction_quality.rs). Synthetic errors use known inputs. Agreement with the deposited `1r` depends on processing choices and frequency alignment.

## Applied workflow and interpretation

The [NMRium processing overview](https://docs.nmrium.org/help/processing/), [phase tool](https://docs.nmrium.org/help/phase/), [baseline controls](https://docs.nmrium.org/help/baseline/) and [Mnova guidance for quantitative work](https://support.mestrelab.com/kb/article/498-qnmr-purity-recipes-book/) informed the workflow. The goal is to open on a useful transform and make each consequential decision inspectable. ReNMR implements its own processing and UI.

1. Inspect the raw decay, delay and first transform. ReNMR estimates 1D phase with a fixed exponential window of 1 Hz for ¹³C and 0.15 Hz otherwise. Changing only display broadening leaves this estimate unchanged. A single informative region constrains only the constant phase. For JEOL data, [the interpretation of filter metadata](https://openreadout.github.io/openreadout/guides/nmr.html) is provisional. Starting at zero, each stage updates the delay to (previous delay + (tap count − 1)/2) / decimation. Verify on known lines. Incomplete metadata or a trimmed FID leaves the delay unresolved.
2. Check the strongest and a weak peak far away. Use **Process → Use peak** or Shift-click to hold one frequency fixed while adjusting the first-order phase. Preview, discard or apply. Saved phase angles are expressed at the carrier. A real-only imported spectrum lacks the imaginary channel required for this rotation.
3. Compare the applied trace with the trace before baseline subtraction. Check the shoulders and integral of a broad line. **Robust** weights both signs symmetrically. AsLS and arPLS can bias genuine negative resonances. For a blank use the separate time-domain subtraction operation with matched acquisitions.
4. Read **Applied signal** before fitting. The 1D checks flag peak S/N below 10, quiet-region offsets above both 3 noise SD and 0.3% of peak magnitude, or unexpected negative excursions above both 6 noise SD and 2% of peak excursion. The offset statistic uses the 80th percentile of absolute median levels in the quieter half of the windows. Signal persisting in the unwindowed tail can cause ringing. These thresholds are initial review prompts. A dominant solvent peak can conceal poor analyte S/N.

## Signed data

[DEPT-135](https://nmr.chem.ucsb.edu/protocols/DEPT.html) normally places methylenes opposite CH and CH₃ and suppresses quaternary sites. Check **Mixed signs** when acquisition names are ambiguous. ReNMR estimates the phase modulo 180°, keeps negative lines in picking and avoids penalizing missing sites in edited carbon screening. Check a known resonance before interpreting sign. Validation currently includes synthetic DEPT, with limited evidence for transfers between instruments.

For paired States, States-TPPI and echo/antiecho data, select **Signed 2D spectrum → Estimate both phase axes**. [Quadrature conventions](https://spin.niddk.nih.gov/bax-apps/NMRPipe/ref/nmrpipe/tp.html) matter. The [2D estimator](../crates/renmr/src/process/plane.rs) works before real projection, combines phase information at doubled angles and estimates the two ramps from signal regions. If an estimate fails, check the warning and adjust manually. Magnitude remains the general import default. The bundled HSQC opens with an acquisition-specific −90° F2 setting. Its four main cross-peaks survive automatic estimation. The axis signs still need confirmation, and the pulse name alone cannot establish multiplicity. The plane baseline uses robust row correction and conditional column offsets for persistent ridges. Check broad or crowded planes with this switched off.

## Reproducing the checks

Run the correction example above with display broadening zero and automatic referencing off. Each synthetic condition averages four paired phase ramps and noise seeds. Relative shape error is the L2 norm of the difference divided by the target norm per signal window. Area error is the absolute fractional difference of the integrals. Average each over the four windows with equal weights. The solvent lies outside those windows. Empty-band RMS uses samples more than six linewidths and more than 60 Hz from every line. The real Bruker comparison uses one global gain and matched FFT bins around four groups. The deposited spectrum is a processing reference with its own choices.

Run `cargo test --locked --release -p renmr --test strong_coupling -- --nocapture` for the [spin equation and independent checks](spin.md). The exact aromatic control has a different field, reference and acquisition model from the synthetic correction example. Run `cargo test --locked --release -p renmr --test synthetic_raw` for acquisition, signed spectra, noise and filter-delay cases. A noise-only trace should remain unphased. Successful tests on these controls alone cannot certify general performance on a new probe, sample or pulse sequence.
