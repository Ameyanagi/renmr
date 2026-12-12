# Testing a spin hypothesis

Start with a measured 1D spectrum. Check its phase and reference before using a structure. In **Simulation**, edit the starting shifts, J values and common full width at half maximum. **Fit spectrum** optimizes against the recording. **Fit & assign** and the keyboard shortcut run the same optimizer. The prior and the edited start are distinct. A shift locked in Assignments remains fixed during refinement.

Read the full residual first. Check the residual in the fitted regions and the local residual at each site. A small numerical error cannot identify a compound. Different models may be indistinguishable at a given field, especially if lines overlap. A fitted J sign may be unidentifiable. The strongest contribution to a mixed transition is only a display association. Relative areas can also depend on acquisition and processing.

## What is fitted

The [spin solver](../crates/renmr/src/spin/quantum.rs) uses an isotropic solution Hamiltonian in frequency units,

    H/h = Σᵢ νᵢ Iᵢz + Σᵢ<ⱼ Jᵢⱼ [Iᵢz Iⱼz + (Iᵢ⁺ Iⱼ⁻ + Iᵢ⁻ Iⱼ⁺)/2]

The exchange of spin projections in the second term mixes states. Diagonalizing the Hamiltonian retains second-order effects, including roofing, transition shifts and intensity redistribution. Transition frequencies are energy differences between adjacent magnetization blocks. Intensities come from the squared total raising-operator matrix element. Disconnected components factor exactly. Each site of n magnetically equivalent spin-½ nuclei contributes sectors I = n/2 − k with multiplicity C(n,k) − C(n,k−1). Equal shifts alone do not establish magnetic equivalence.

The [fitter](../crates/renmr/src/spin.rs) uses first-order templates only to propose starts. The user start and all trial scores use the quantum solver. Multistart coordinate search minimizes robust whole-trace loss with penalties for deviations from the prior. Up to four damped Gauss–Newton updates jointly refine the best coordinate-search result and, independently, the supplied start. This applies to small, resolved models with at most 12 active coordinates and grid spacing no larger than the fitted linewidth. Larger models with more than 12 active coordinates use up to three coordinate passes per step size. The deterministic objective does not give Bayesian probabilities or uncertainty intervals. Observed multiplet spacings are a separate descriptive readout.

The limit per connected component is 128 states in any magnetization block and 4,096 total sector basis states. ReNMR rejects models exceeding those limits. Very weak transitions below the numerical intensity threshold are omitted. The renderer samples Lorentzians out to approximately 32 linewidths on either side. This is a numerical line-shape cutoff. It does not remove weak couplings from the Hamiltonian.

For mixtures, see [reference fitting and blind tests](validation.md). Each component retains its own quantum line pattern and fitted linewidth.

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

## Where the model can be wrong

The structure predictor groups protons sharing a parent atom. Diastereotopic protons may need separate sites and a geminal J. In the library, supply a separate Spin for each inequivalent site, including distinct coupling partners, via spin::System. In **Simulation → Edit model**, split a pooled pair into a and b. Each inherits the parent’s couplings. The new geminal interaction starts at −12 Hz with a 4 Hz prior width and shifts start 0.02 ppm on either side of the pooled center. Added interactions start at 2 Hz with a 4 Hz prior width. These are editable heuristics. No stereospecific proton identity is inferred. Merging averages the shifts and keeps the a site’s couplings. Review the result before fitting. A change in full-trace residual compares fits to the same recorded data. It is not a penalized test for selecting the best structure. Prediction omits many long-range and exchangeable-proton interactions. Carbon predictions assume proton decoupling. This is a 1D spin-½ model with a shared Lorentzian width. It does not fit 2D pulse sequences, exchange kinetics, quadrupolar nuclei or relaxation dynamics.

## Comparing trial models

Change one assumption at a time. Save each result before restoring the same starting fit. The native study export records the active analysis and its retained processing settings. It excludes rejected fits and undone edits.

In an earlier build of the bundled ¹H example, a C1–C3 starting value of 7.200 Hz refined to 7.145 Hz. The full-trace relative residual was 16.4%. Splitting C3 alone gave 16.4% at the displayed precision. Adding C2–C4 alone gave 13.6% with J = 0.383 Hz and a common linewidth of 0.889 Hz. Changing both gave 18.6%. The runs can settle in different local minima. Linewidth and small couplings can compensate for one another. These numbers cannot establish the presence of a particular interaction.

For the Signals table, the measured area uses the picked group plus 5 Hz on either side. The model count sums supported fitted site centers inside that same interval, including both members of a split pair. A dash indicates no fitted center or inadequate support for at least one center. Areas include any overlapping signals. This comparison does not change the fit.

## Methods and independent implementations

- [Quantum Mechanical NMR Full Spin Analysis in Pharmaceutical Identity Testing and Quality Control](https://pmc.ncbi.nlm.nih.gov/articles/PMC7750297/) explains iteration between a spin model and the recorded spectrum.
- [Karplus, Vicinal Proton Coupling in Nuclear Magnetic Resonance](https://doi.org/10.1021/ja00901a059) motivates angle-dependent initial couplings. Values in ReNMR are starting estimates.
- [Spinach, Journal of Magnetic Resonance 208 (2011), 179–194](https://spindynamics.org/publications/025_kuprov_2011.pdf#page=5) describes symmetry reduction for equivalent spins.
- [nmrsim](https://nmrsim.readthedocs.io/en/latest/nmrsim.html) provides independent second-order and analytic AB calculations.
- [Total lineshape analysis of high-resolution NMR spectra powered by simulated annealing](https://pubmed.ncbi.nlm.nih.gov/27597147/) describes another optimization strategy.

These sources provide scientific context. ReNMR implements its solver in Rust without linking or redistributing those simulation packages.
