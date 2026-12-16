# Why the fit undershoots the 1.290 ppm triplet

**The fitted triplet was too broad.** In this recording the narrower model raises all three peaks while leaving the coupling at 7.145 Hz. ReNMR keeps the same calculated area ratios across groups. Red is the measured trace minus the calculation, plotted here at the same scale.

## Reproduce the comparison

Open the bundled [ethyl acetoacetate recording](https://doi.org/10.13018/BMSE000944) and its MOL drawing. Keep processing fixed. Choose **Fit & assign** and zoom to C1 at 1.290 ppm. The fit uses the drawing and spectrum, with no supplied shifts or couplings.

![Group widths on the recorded C1 triplet. The 0.92 Hz row has a 10.7% local residual under a 15% Gaussian pseudo-Voigt profile.](images/width-groups.png)

The effective C1 width is **0.922 Hz** with a **15% Gaussian** pseudo-Voigt profile. The full-trace residual is **13.42%**. The area-ratio warning and four unassigned lines remain relevant.

In **Simulation**, choose **Refit with one width**. This repeats the search with the original starts. The width and shared pseudo-Voigt fraction are still fitted.

![The shared-width replay button in Simulation](images/width-choice.png)

![A common width leaves three positive residual peaks and a 20.0% local residual.](images/width-shared.png)

The common width is **1.199 Hz** (**18% Gaussian**) and the full residual is **16.25%**. The C1 residual in the ±20 Hz window rises from 10.7% to 20.0%. Choose **Undo** to return to the group fit. The [model description](spin.md) gives the acceptance checks.

## When to doubt a width

On [γ-terpinene](https://doi.org/10.13018/BMSE000778), C5 and C6 reach the same **6.746 Hz** limit (21% Gaussian, 27.6% full residual). Check for unresolved structure, overlap or a wrong placement before interpreting a broad line. This result remains a poor match.

![γ-Terpinene. Asterisks beside C5 and C6 mark the width limit.](images/width-terpinene.png)

## Separate research comparison with a Voigt model

The experiment below predates both the group-width option and ReNMR's built-in shared pseudo-Voigt lineshape (`(1 − η) L + η G`). Its separate optimizer, ordinary-least-squares scoring windows, and exact Voigt convolution give slightly different numbers from the app.

The raw [BMRB bmse000944](https://doi.org/10.13018/BMSE000944) ¹H recording was processed with ReNMR defaults. The ketone structure gives a fitted common width of 1.109 Hz and J of 7.145 Hz. The C1 triplet has a local residual of 18.71%. All three calculated apex heights are about 23% low. Their interpolated positions agree closely, but the displayed grid interval is 0.245 Hz. Sub-grid agreement between two fits to the same data gives no independent measure of frequency accuracy.

The production optimizer uses a robust whole-spectrum objective with parameter penalties. For a fair comparison across profiles, the research script refits **all** models by ordinary least squares on the same four ±20 Hz windows. It holds the fitted quantum frequencies and weights fixed. The reference Lorentzian renderer is checked numerically against ReNMR. A Voigt is computed as a convolution with Gaussian standard deviation equal to Gaussian FWHM divided by √(8 ln 2).

| Trial | Four windows, fitted | C1 triplet, omitted | C3 quartet, omitted | Both ethyl groups, omitted |
| --- | ---: | ---: | ---: | ---: |
| One Lorentzian width | 13.16% | 19.96% | 11.87% | 18.58% |
| One Voigt profile | 12.75% | 20.88% | 13.13% | 19.54% |
| Lorentzian width per group | 9.50% | 10.47% | 11.78% | 10.76% |
| Group widths with a common Gaussian | 9.06% | 12.26% | 12.75% | 12.36% |
| Voigt per group | 8.57% | 12.46% | 11.11% | 12.20% |
| Group widths and independent areas | 8.04% | 6.73% | 11.15% | 7.84% |
| Group Voigts and independent areas | 6.06% | 6.73% | 11.15% | 7.84% |
| Group widths and an extra ethyl pattern | 8.25% | 7.23% | 7.47% | 7.28% |
| Group Voigts and an extra ethyl pattern | 6.55% | 8.61% | 6.04% | 8.15% |

**How to read the errors.** Each percentage is 100 × ‖measured − model‖₂ / ‖measured‖₂ over the indicated points. For each of seven refits, exclude a band around one triplet or quartet line, splitting at midpoints based on J. Predict the band from the remaining data. Pool the omitted predictions before taking norms. The two singlets remain in every training set. Compare models within one column. The first column includes those singlets and scores fitted points, so it answers a different question.

This checks how well profile parameters transfer between lines on one recording. The shifts and J came from the complete trace, adjacent points are correlated, and the extra pattern was motivated by the observed residual. Independent spectra are still needed for validation.

## Is a second component plausible?

The extra pattern translates the C1 and C3 quantum line lists by separate frequency offsets, retaining their relative weights, widths and J. One nonnegative scale links both groups. The exploratory shift bounds are −3 to +3 Hz for C1 and −13 to −8 Hz for C3. The group-width trial found −1.12 and −10.27 Hz respectively. It predicts a weak quartet line around 4.1661 ppm outside the ±20 Hz fitting window. ReNMR picks a line at 4.1662 ppm. This is a useful consistency check on an already inspected spectrum.

Separate 2D acquisitions support an additional environment. At 1% of the strongest magnitude peak, HSQC shows approximately 1.967/21.27 and 4.989/89.80 ppm. HMBC links both proton regions to carbon near 175.4 ppm. There is also a weak ¹H signal at 12.115 ppm. The enol is plausible given [Caprio et al., Fig. 5](https://journals.azbuki.bg/science/structural-elucidation-of-unknowns-a-spectroscopic-investigation-with-an-emphasis-on-1d-and-2d-1h-nuclear-magnetic-resonance-spectroscopy/view). The extra template models only an ethyl fragment. It cannot identify a tautomer or resolve a second methyl triplet on its own.

**Why a lower residual cannot establish composition.** In ten noise realizations per condition with noise SD equal to 1/500 of the maximum and fixed transition positions, the extra amplitude had a median of 0.0014 for a pure synthetic spectrum and 0.1003 when 0.10 was added. For a pure spectrum with the two singlets attenuated by 10%, the median jumped to 0.0674. Those are fitted signal coefficients relative to a unit input scale. The controls use the same line model as the fitter and test one specific confounder. The real experiment used [zgcppr presaturation](https://imserc.northwestern.edu/guide/tutorials/solvent/zgcppr.html) and a 2 s delay. The available parameters do not establish quantitative recovery for each proton. See [quantitative NMR acquisition considerations](https://pmc.ncbi.nlm.nih.gov/articles/PMC12029823/).

## How to improve the fitter

1. **Fit widths conservatively.** Start with the common width, allow well-resolved groups to move away from it with a penalty on log-width differences, and tie weak or unresolved groups. [HiFSA](https://pmc.ncbi.nlm.nih.gov/articles/PMC6452441/) iterates shifts, couplings and widths. [ChemAdder QMSA, p. 11](https://www.chemadder.com/presentations/ChemAdder_QMSA%20BASICS.pdf#page=11) describes different widths per spin particle. ReNMR's [Line.spin](../crates/renmr/src/spin.rs) is a display association. Strongly mixed transitions can change their dominant spin as shifts move. Keep a common width for those coupled blocks until a continuous transition-weight model is validated on strong-coupling controls.
2. **Test Voigt only where it helps.** Require repeatable gains on withheld or independent data. Check phase, shimming and acquisition truncation when several unrelated peaks have similar shoulders. [Voigt Fitter1D](https://mr.copernicus.org/articles/4/19/2023/) discusses these artifacts. An isolated and confirmed reference can support [reference deconvolution](https://doi.org/10.1002/cem.2607). An assumed TMS peak alone is insufficient.
3. **Test complete second structures.** Fit a nonnegative coefficient for each component with its quantum transition ratios intact, following the approach of [QM-qHNMR of mixtures](https://pmc.ncbi.nlm.nih.gov/articles/PMC5368683/). Seek support in additional resonances and signed or magnitude 2D data as appropriate. Show the change in residual and any remaining unassigned peaks. Keep the one-component fit available for comparison. Independent areas are useful for diagnosing response bias.
4. **Validate before changing Auto.** Test blinded spectra with known ratios, wrong structures, isolated and strongly coupled systems, phase errors and asymmetric artifacts. Measure false component calls, recovery of J and shifts, and runtime in addition to fit error. [Hughes et al.](https://doi.org/10.1371/journal.pone.0134474) illustrate the overfitting risk in a different application, protein ¹⁹F NMR.

## Reproduce

From the repository root with Rust and uv installed, run

```sh
uv run scripts/lineshape-study.py
```

The [research script](../scripts/lineshape-study.py) runs the [Rust example](../crates/renmr/examples/lineshape_data.rs) and uses NumPy and SciPy in an isolated environment. Open `target/lineshape-study.html` to inspect the curves or `target/lineshape-study.json` for the measured points, quantum line lists, 2D peak coordinates, fitted and omitted predictions, scores and synthetic controls. The diagnostic libraries are independent of the application build.
