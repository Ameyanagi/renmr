# Testing a spin hypothesis

Start with a measured 1D spectrum. Check its phase and reference before using a structure. In **Simulation**, edit the starting shifts, J values and common full width at half maximum. **Fit spectrum** optimizes against the recording. **Fit & assign** and the keyboard shortcut run the same optimizer. For a full-trace fit the prior and the edited start are distinct. [Fit near starts](fitting.md#refine-a-fragment-from-a-structure) instead centers the priors on the supplied starts and scores only the specified site windows. A shift locked in Assignments remains fixed during refinement.

Read the full residual first. Check the residual in the fitted regions and the local residual at each site. A small numerical error cannot identify a compound. Different models may be indistinguishable at a given field, especially if lines overlap. A fitted J sign may be unidentifiable. The strongest contribution to a mixed transition is only a display association. Relative areas can also depend on acquisition and processing.

## What is fitted

The [spin solver](../crates/renmr/src/spin/quantum.rs) uses an isotropic solution Hamiltonian in frequency units,

    H/h = Σᵢ νᵢ Iᵢz + Σᵢ<ⱼ Jᵢⱼ [Iᵢz Iⱼz + (Iᵢ⁺ Iⱼ⁻ + Iᵢ⁻ Iⱼ⁺)/2]

The exchange of spin projections in the second term mixes states. Diagonalizing the Hamiltonian retains second-order effects, including roofing, transition shifts and intensity redistribution. Transition frequencies are energy differences between adjacent magnetization blocks. Intensities come from the squared total raising-operator matrix element. Disconnected components factor exactly. Each site of n magnetically equivalent spin-½ nuclei contributes sectors I = n/2 − k with multiplicity C(n,k) − C(n,k−1). Equal shifts alone do not establish magnetic equivalence.

The [fitter](../crates/renmr/src/spin.rs) uses first-order templates only to propose starts. The user start and all trial scores use the quantum solver. Multistart coordinate search minimizes robust whole-trace loss with penalties for deviations from the prior. Sites share the penalty weight evenly, except that for couplings the weight of a site never exceeds six times the share of the predicted signal energy in its own multiplet. A weak one-proton multiplet beside tall singlets can then still move its J values, while shift priors keep sites from drifting onto unrelated signals. Up to four damped Gauss–Newton updates (with Levenberg–Marquardt damping retries on rejected steps) jointly refine the best coordinate-search result and, independently, the supplied start. The joint step requires grid spacing no larger than the fitted linewidth and compresses Jacobian columns to active samples inside the model's line-shape support, supporting up to 64 active coordinates (within a 4 million active Jacobian entry budget). Larger models with more than 12 active coordinates use up to three coordinate passes per step size. The deterministic objective does not give Bayesian probabilities or uncertainty intervals. Observed multiplet spacings are a separate descriptive readout.

Exact simulation and local refinement allow up to 128 states per magnetization block and 4,096 total sector basis states per connected component. They reject larger components. Whole-structure assignment can use the approximation below. Very weak transitions below the numerical intensity threshold are omitted. The renderer samples Lorentzians out to approximately 32 linewidths on either side. This is a numerical line-shape cutoff. It does not remove weak couplings from the Hamiltonian.

Before fitting, **Signals** flags possible ¹³C satellites beside strong proton singlets and [resolved doublets, triplets and quartets](processing.md#inspect-a-possible-13c-satellite-of-a-proton-multiplet). Select either flagged group to inspect the spacing, visit its partner or return to the parent. The annotation preserves all measured lines and areas. Edit a pick to update the hints. Undo restores them.

This [profile check](../crates/renmr/src/spin/satellite_review.rs) requires both flanks, separated by 100–180 Hz, to resemble the parent at natural abundance. It measures the midpoint displacement directly and accepts −0.003 to 0 ppm with one sample of tolerance. It skips signed spectra, grids coarser than 0.5 Hz per point and competing partners. Unrelated signals can pass these tests. Treat the separation as a reason to investigate. Confirm the coupling independently before removing any signal.

The [local review](fitting.md#review-a-local-fit) can suggest a missing weak coupling or a ¹³C satellite pair. In local mode the [detector](../crates/renmr/src/spin/detect.rs) screens intense, narrow external singlets on grids up to 0.5 Hz per point. It screens separations of 100–180 Hz. A single isolated satellite constrains only the sum of the midpoint displacement and half the signed separation. Automatic detection assumes a midpoint shift of −0.002 ppm, in the range of [typical one-bond isotope effects](https://chem.ch.huji.ac.il/nmr/techniques/other/isotope/isotope.html). This is a working assumption, not a universal value. An offset error of 0.001 ppm moves the predicted partner by 0.002 ppm. Enter an independently estimated displacement in **Simulation** when available.

Only the isolated side determines J. A residual maximum within 0.6 Hz of the predicted partner must corroborate it. After local baseline removal, squared mismatch must be at most 10% of each signal’s power for the isolated line and 35% for the partner. Competing isolated partners suppress the suggestion. Every suggestion must also pass the [calibration check](fitting.md#account-for-13c-satellites-from-an-external-singlet). The same recording is used to screen and fit a pair, so the improvement needs independent confirmation.

Positive residual flags use the local height after subtracting modeled satellites. Within merged windows each fitted site sets its own scale up to the midpoint between sites. A peak needs at least 15% of that height, six estimated noise standard deviations and prominence above 12% of the local height. These are screening rules and cannot distinguish a missing coupling from another species by themselves.

Weak-coupling trials consider absent pairs and editable zeros. They require separate ±22 Hz windows, at least 40% supported intensity at each site and an initial relative residual of at least 2%. A proposed edge must reduce residual power in each window by more than 1%, lower the penalized score, and reduce the combined window residual by more than both 0.2 percentage points and 2% relative. Displayed signs follow the trial convention. Two signs can be indistinguishable. Check the result against a separate acquisition before interpreting a small change.

For mixtures, see [reference fitting and blind tests](validation.md). Each component retains its own quantum line pattern and fitted linewidth.

### Larger spin networks

When a connected component exceeds an exact Hilbert-space size limit (128 states per magnetization block or 4,096 total sector states), **Fit & assign**, whole-trace refinement and structure comparison partition that component into work-budgeted [local quantum clusters](../crates/renmr/src/spin/quantum/cluster.rs). Smaller disconnected components keep the full Hilbert-space Hamiltonian. The fit summary, Simulation tab, review notes and report flag the approximation whenever cluster boundaries are active. Read the full-trace residual and inspect each site's overlay before interpreting the result. Independent confirmation of a reference integral is especially important here.

Strongly coupled subsets of the component are grouped together using |J| / √(Δν² + Γ²) (with strict exact Hilbert-space cubic-work, block-size, and transition-count budgets per group) and solved with the exact isotropic spin-½ Hilbert Hamiltonian inside each group, while weakly coupled external neighbors enter via exact secular spin projections J·mₓ (capped at 256 external spin-state configurations per cluster). Transitions of the same spin are linearly distributed across adjacent 0.02 Hz frequency buckets before Lorentzian rendering, preserving total intensity, first moment, exact per-site projection sums, and smooth derivatives for Gauss–Newton refinement. Three-slot LRU parameter memoization per cluster keeps the baseline point hot across ±δ coordinate steps and Gauss–Newton finite-difference columns so unchanged clusters are reused without re-diagonalization.

Whenever a component spans multiple clusters, the review notes list boundary couplings and flag pairs with Δν < 10|J|, unequal external couplings, or crossing shifts exceeding 15% of the fitted linewidth.

For other treatments of large spin systems, see [Castillo et al. on fragmentation](https://doi.org/10.1016/j.jmr.2010.12.008) and [Kuprov on simulation methods](https://doi.org/10.1002/mrc.4660). The limits and basis rules above describe ReNMR.

## When the fitted peaks are too short

Compare the apex, the wings and the residual together. At fixed area, a narrower line grows taller and loses intensity in its wings. Increasing the area raises the whole line. A shoulder confined to one side can indicate overlap or a phase or line-shape error. Check other signals from the same group and any available 2D correlations before assigning another component.

**Line broadening** in Process changes the measured spectrum by multiplying the FID by a window. **FWHM** in Simulation is the starting width of the calculated lines. Fitting refines this width. Increasing processing broadening just to match a simulation can hide a real discrepancy.

The whole-structure ¹H solver starts with a shared Lorentzian width Γ and a single area scale. It can then test [effective group widths](linewidth-study.md). Two sites share a width if separated by less than max(24 Hz, 8Γ) or coupled with Δν < 10|J|. These ties are transitive. A group needs at least 40% observed intensity at each site to vary. A group more than 60 Hz from every other site may instead show at least 40% of its predicted area within ±10 Hz above a local flank baseline (the average median of the outer ±10–20 Hz flanks) together with a peak exceeding both four times the flank MAD noise and 8% of the predicted common-width peak height, since a line much broader than the base width is low at its center while a missing line or flat baseline offset has no real peak. Such an isolated group settles its width on the samples within ±20 Hz of its own lines. Other groups retain the base width. The solver searches bounded log-width ratios while preserving the quantum transition weights and refitting one area scale. A transition uses the width of its dominant spin. Use `Fit::width_hz(site)` for this value and `Fit::group_widths` for the original comparison. The fitted `System` alone contains only the base width.

The [implementation](../crates/renmr/src/spin/linewidth.rs) requires 2–32 groups including at least two supported groups, a common FWHM ≥1.4 samples and a starting residual ≥2.5%. Acceptance requires a width ratio above 1.12, the same grouping, a loss no higher than at the start before the penalty on unequal widths, and either a whole-trace relative residual drop exceeding both 0.5 percentage points and 10% of the starting value (together with a penalized loss decrease above 0.001), or a supported group whose local ±20 Hz residual drops by more than 2 percentage points and at least 15% of its starting value: a one-proton multiplet beside a tall singlet or an unassigned solvent line cannot move the residual of the trace. Squared error must fall on both odd and even samples. These are engineering checks on the same trace. They give no independent validation of a model or assignment.

Local fits and direct simulation of a `System` use a common width. A [Voigt profile](https://mr.copernicus.org/articles/4/19/2023/mr-4-19-2023.html) convolves a Lorentzian with a Gaussian. To test the distinction, compare both shapes with the same freedom in width and area while keeping the quantum transitions fixed. A freely scaled local fit can absorb extra signal from a second species. Treat it as a diagnostic and retain the area mismatch when checking proton counts.

## From the Hamiltonian to an FID

The library call `spin::simulate_fid(&system, &axis, [p0, p1])` uses the same quantum transitions as the fit. For the direct, unconjugated axis, define xₖ = (δcarrier − δₖ) ν₀ / SW, with shifts in ppm, ν₀ in MHz and spectral width SW in Hz. After an ideal nonselective excitation the complex samples follow

    s[n] = Σₖ Iₖ exp(−π Γ n / SW) exp(i (2π n xₖ − φ₀ − φ₁ xₖ)).

Γ is the common Lorentzian FWHM in Hz. The API accepts correction angles in degrees and converts them to radians in the equation. The sign accounts for the correction to be applied later. The spin evolution is exact within the stated Hamiltonian and numerical limits. The decay is a model. Exchange, pulse imperfections, filter delay and instrumental artifacts need separate treatment.

The [aromatic control](../crates/renmr/tests/strong_coupling.rs) compares the samples with independent 16-state time propagation. At 60 MHz, 0.16 ppm is 9.6 Hz, close to the 8.5 Hz coupling. The blind processing test adds two isolated lines for phase leverage, a fast transient and noise. Processing sees only the acquisition. The two imposed phase ramps are compared with the estimates, and the 6.85–7.55 ppm interval is scored for shape and area. An isolated cluster alone can leave the sweep-wide slope poorly determined.

## Checking an AB system

Run the independent [AB control](../crates/renmr/examples/ab_check.rs) using the following command.

```sh
cargo run --locked --release -p renmr --example ab_check
```

The input comes from analytic transition frequencies and intensities in Becker, *High Resolution NMR*, chapter 6, table 6.1. For positive J and D = √(Δν² + J²), offsets from the midpoint are ±(D − J)/2 and ±(D + J)/2. Relative intensities are 1 + J/D and 1 − J/D, respectively. The check fits separate 200, 400 and 800 MHz traces and prints the fitted parameters and relative residual for each. The separate offline workflow report plots them when built with the review captures. The example does not run the forward solver to synthesize the reference data.

## Read overlapping assignments

Choose a row in **Assignments**. A pair such as C3a and C3b stays together as you step through the table with the arrow keys. The two shifts on the structure follow a/b order, even if the b shift is higher. The letters identify model sites and do not establish stereochemistry.

When fitted proton patterns crowd together, each row and the detail view include the neighboring trace. A thin blue guide marks the selected center. Follow the leader from a displaced label to its actual ppm, then zoom for individual lines. Question marks and muted assignment labels identify a fit with conflicting evidence. Consult the residual and the full table when the drawing or overview has too little room.

## Where the model can be wrong

The structure predictor groups protons sharing a parent atom, except that neutral sp³ CH₂ carbons inside diastereotopic 5–8 membered saturated rings (or 4–8 membered single-face haptic rings) split automatically into individual 1H sites with geminal coupling. A constitutional symmetry of the drawn structure that maps one coupled spin system onto another separate, uncoupled one pools them: each shared site carries a copy count, its atom list holds one run of IDs per copy, and one solution is scaled by the number of copies. This assumes that the copies are isochronous. Groups exchanged only by a symmetry that would keep a neighboring stereocenter or planar center fixed with its other arms in place, such as the methyls of an isopropyl group on a stereocenter or the N-methyls of an amide, stay separate. Other diastereotopic protons may need separate sites and a geminal J. In the library, supply a separate Spin for each inequivalent site, including distinct coupling partners, via spin::System. In **Simulation → Edit model**, split a pooled pair into a and b. Each inherits the parent’s couplings. The new geminal interaction starts at −12 Hz with a 4 Hz prior width and shifts start 0.02 ppm on either side of the pooled center. Added interactions start at 2 Hz with a 4 Hz prior width. These are editable heuristics. No stereospecific proton identity is inferred. Merging averages both shifts and shared neighbor couplings while removing couplings specific to b. Review the result before fitting. A change in full-trace residual compares fits to the same recorded data. It is not a penalized test for selecting the best structure. Prediction omits many long-range and exchangeable-proton interactions. Carbon predictions assume proton decoupling. The 1D model uses spin-½ nuclei and Lorentzian lines. It does not fit 2D pulse sequences, exchange kinetics, quadrupolar nuclei or relaxation dynamics.

## Comparing trial models

Change one assumption at a time. Save each result before restoring the same starting fit. The native study export records the active analysis and its retained processing settings. It excludes rejected fits and undone edits.

In an earlier build of the bundled ¹H example, a C1–C3 starting value of 7.200 Hz refined to 7.145 Hz. The full-trace relative residual was 16.4%. Splitting C3 alone gave 16.4% at the displayed precision. Adding C2–C4 alone gave 13.6% with J = 0.383 Hz and a common linewidth of 0.889 Hz. Changing both gave 18.6%. The runs can settle in different local minima. Linewidth and small couplings can compensate for one another. These numbers cannot establish the presence of a particular interaction.

For the Signals table, ReNMR measures areas from the trace using [linewidths and neighboring valleys](processing.md#read-the-1d-peaks-and-signals). The model count sums supported fitted site centers inside that same interval, including both members of a split pair. A dash indicates no fitted center or inadequate support for at least one center. Areas include any overlapping signals. This comparison does not change the fit.

## Methods and independent implementations

- [Quantum Mechanical NMR Full Spin Analysis in Pharmaceutical Identity Testing and Quality Control](https://pmc.ncbi.nlm.nih.gov/articles/PMC7750297/) explains iteration between a spin model and the recorded spectrum.
- [Karplus, Vicinal Proton Coupling in Nuclear Magnetic Resonance](https://doi.org/10.1021/ja00901a059) motivates angle-dependent initial couplings. Values in ReNMR are starting estimates.
- Garbisch and Griffith, Proton couplings in cyclohexane, *J. Am. Chem. Soc.* 1968, 90, 6543, report 13.1, 3.7 and 3.0 Hz for the axial–axial, axial–equatorial and equatorial–equatorial pairs. The idealized chair starts from 12.0, 3.7 and 3.0 Hz, since substituents lower the anti value.
- [Spinach, Journal of Magnetic Resonance 208 (2011), 179–194](https://spindynamics.org/publications/025_kuprov_2011.pdf#page=5) describes symmetry reduction for equivalent spins.
- [nmrsim](https://nmrsim.readthedocs.io/en/latest/nmrsim.html) provides independent second-order and analytic AB calculations.
- [Total lineshape analysis of high-resolution NMR spectra powered by simulated annealing](https://pubmed.ncbi.nlm.nih.gov/27597147/) describes another optimization strategy.

These sources provide scientific context. ReNMR implements its solver in Rust without linking or redistributing those simulation packages.
