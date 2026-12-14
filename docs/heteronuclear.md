# Measure a P–F or metal hydride splitting

Compare two independent measurements of the same interaction. Open the phosphorus trace of a PF₆⁻ salt, then repeat on fluorine. A ³¹P septet and a ¹⁹F doublet should give the same line spacing in Hz. Their spacings in ppm differ because the observed frequencies differ.

## From structure to spectrum

1. Open a 1D ³¹P or ¹⁹F acquisition. Check the positive absorption signal, baseline, sampling and decoupling in the acquisition record. Zoom to one complete multiplet with a little baseline on both sides. Include the weak outer lines.
2. Paste the structure from ReShiki or enter SMILES. For hexafluorophosphate use `[P-](F)(F)(F)(F)(F)F`. Check the drawing, charge, visible isotope and number of equivalent partners.
3. In **Structure**, clear the checkbox for each partner decoupled during observation. **Assume coupled** starts with all modeled partners on. A drawing alone cannot establish which channels were decoupled. Reprocessing keeps your choice for this acquisition.
4. Choose **Fit visible range** or press **Ctrl+Enter** (**⌘Enter** on macOS). **Simulation** shows a center, linewidth, fitted magnitude for each supported group, and the local precision under that model. Compare **Overlay** with **Offset**. A systematic residual is a reason to check the entire pattern and phase.
5. Zoom out. The overlay disappears outside the fitted interval. Use **Return to fitted range** to recover the comparison. The analysis report records the interval, active and excluded groups and limitations. Spectrum CSV keeps the measured trace everywhere and leaves the window columns blank outside the fit.

![A synthetic ³¹P septet with a fitted 713.20 Hz splitting, its residual and the enabled six-fluorine partner](images/phosphorus-fit.png)

In this synthetic case the seven lines arise from six equivalent spin-½ partners. The two outer lines are only 1/20 of the height of the middle one at equal linewidth. Cropping them can make a visually convincing fit unreliable.

### Metal hydride

Draw the P–metal and metal–H bonds explicitly. On **¹H**, open **Hydride** in the table or **Fit a metal hydride…** next to the structure. When ligand protons are present, first zoom to the hydride signal. The ordinary ligand model and this window fit have separate scopes. A ligand P–H splitting or another isotope can give similar spacing.

![An isolated synthetic Pt hydride doublet with a conditional 24.60 Hz splitting. The metal isotope warning stays in view.](images/hydride-fit.png)

The drawing supplies a candidate bond path. **Metal isotope couplings, isotope populations, exchange and transfer experiments are outside this model.** A resolved fit to a doublet cannot distinguish a phosphorus partner from an omitted spin-½ metal. Check reciprocal spectra and selective decoupling before interpreting the assignment.

Run the generator with Python 3.8 or later and an unused output directory. It needs only the standard library.

```sh
python3 scripts/sample-heteronuclear.py hetero-demo
```

Use `--clean` to omit the seeded weak noise. Each file contains an absorption spectrum with an observed nucleus, frequency and descending ppm axis. The generator constructs high-field projection weights analytically and samples area-normalized Lorentzians. It has no dependency on the fitter. There are no fitted parameters or answer tables to import.

## Try the five spectra

Open a DX file, use the corresponding SMILES below and fit the full displayed pattern. **For the Pt hydride, zoom to −12.65 through −12.05 ppm first.** Leave center and coupling values for the fit to find.

| File | Structure SMILES | Observed MHz | Center, ppm | FWHM, Hz | Expected evidence and splitting magnitude |
|---|---|---:|---:|---:|---|
| `PF6-31P.dx` | `[P-](F)(F)(F)(F)(F)F` | 162.0 | −143.80 | 2.60 | Resolved ³¹P septet, 713.20 Hz |
| `PF6-19F.dx` | `[P-](F)(F)(F)(F)(F)F` | 376.5 | −72.55 | 2.20 | Resolved ¹⁹F doublet, 713.20 Hz |
| `PF6-19F-decoupled.dx` | `[P-](F)(F)(F)(F)(F)F` | 376.5 | −72.55 | 2.20 | Unresolved splitting, one line |
| `PHF2-31P.dx` | `[PH](F)F` | 162.0 | +87.30 | 2.85 | Resolved ³¹P triplet of doublets, P–F 582.40 Hz and P–H 174.60 Hz |
| `Pt-hydride-1H.dx` | `[H][Pt](Cl)([NH3])P(C)(C)C` | 500.0 | −12.36 | 1.50 | Resolved hydride ¹H doublet, H–Pt–P 24.60 Hz |

### What to check

* **Same coupling, different observed nucleus.** Six equivalent fluorines split phosphorus into seven lines with relative areas 1, 6, 15, 20, 15, 6, 1. The six fluorines share one environment and each sees one phosphorus, giving a single 1:1 doublet. Compare spacings in Hz. The ppm spacings change with observed frequency. Keep both weak outer septet lines in view.
* **Decoupled control.** The two ¹⁹F files share the same noise realization, grid, center, width and total area. The singlet simulates ideal ³¹P decoupling. An unsupported splitting can also reflect insufficient resolution. A drawing cannot determine acquisition settings or establish that a physical coupling is zero.
* **Two partner groups.** In `[PH](F)F` the bracket H is intentional. Two equivalent fluorines produce three groups with areas 1:2:1, each split into a doublet by one H. Both groups are coupled in this example.
* **Metal hydride.** The two hydride lines lie at −12.3846 and −12.3354 ppm. The much larger nine-proton methyl doublet at +1.54 ppm (10.90 Hz) and broad ammine signal at +3.21 ppm are deliberate distractors. The structure model targets only the isolated hydride. **Metal isotope coupling and satellites, exchange, relaxation effects and further ligand couplings are omitted.** The synthetic drawing is a connectivity hypothesis. Verify the coordination, diamagnetism and acquisition before interpreting real data. A doublet alone does not establish which nucleus caused it.

The patterns constrain splitting magnitudes. They do not identify coupling signs. For these generated spectra a center within 0.001 ppm and supported magnitudes within 0.05 Hz are useful numerical checks. These tolerances are not experimental uncertainties.

## What is fitted

The graphical tool handles one observed environment, with terminal P–F, P–H, P–metal–F or P–metal–H paths. It rejects unsupported graphs such as multiple candidate phosphorus centers. Equivalent partners are an assumption to check in solution. The Rust solver also supports small coupled active networks.

The search begins at the midpoint of the selected interval with zero splitting and generates further candidates from the measured lines. Each subset of enabled groups competes with an unsplit model. For a spin-½ partner group of size *n*, the solver enumerates total projections *m* from −*n*/2 to +*n*/2. Each shifts the active frequencies by *mJ* and has weight binomial(*n*, *m* + *n*/2) / 2ⁿ. ReNMR solves the [active spin Hamiltonian](spin.md) at every projection. This assumes a high field, well separated isotopes, conserved partner projections and no partial decoupling.

The solver refines the shifts, splitting magnitudes and Lorentzian width against the measured samples. It also estimates intensity and a straight baseline. The residual percentage divides the norm of the difference by the norm of the measured trace after linear detrending. The local standard error comes from the residual sensitivity to each parameter after accounting for the others. It omits model choice, reference and processing uncertainty. The status checks compare competing solutions, line resolution, signal strength and truncation at the window edges. Reversing the signs of one partner group leaves this projection average unchanged. Two groups of the same size can exchange magnitudes. Treat unresolved values as candidates.

### When a wide spectrum gives a spurious splitting

An unrelated group or even noise in a long, mostly quiet window can look like a doublet. **Poor window fit** withholds the center, width, splitting and its precision. You can still compare the curves and inspect the residual. Check the proposed structure, observed nucleus and decoupling. If one pattern is isolated, zoom to include its outer lines and a little baseline on both sides. Refit that complete interval.

ReNMR fits a straight baseline. Let P be the sum of squared intensities after detrending, R the sum of squared residuals, N the sample count and σ the estimated noise. The fit must pass both `R ≤ 1.5 N σ² + 0.04 P` and `R ≤ 0.5 P`. The second limit corresponds to a residual norm of 70.71% and prevents a large noise allowance from accepting a fit that explains little of the window. A pattern missing more than 1% of its modeled transition intensity outside the interval also fails. These are screening rules. A genuine weak splitting can fail the test, and a clean doublet alone cannot identify the partner.

[![A deliberately mismatched phosphine model on a public palladium sample. The window residual is 99.51% and coupling values are withheld.](images/window-mismatch.png)](images/window-mismatch.png)

**Negative control.** Use [Sherstiuk et al., CORA replication data](https://doi.org/10.34810/data1275) (CC0). Run `python3 scripts/fetch-multinuclear.py` and open the raw spectra under `target/multinuclear/input/`. Keep the full view and the default 2× zero fill. Enter `CP(F)C` as a deliberately incorrect structure to test rejection. The two mixtures contain phosphorus and fluorine. The tested direct P–F fragment is an intentional mismatch.

| Raw acquisition | Detrended residual | Result |
|---|---:|---|
| `data1275-PSS_2DTE-c-C6F5-Pd/31P` | 99.51% | Withheld |
| `data1275-PSS_2DTE-c-COCF3-Pd/31P-1H` | 98.76% | Withheld |

### Repeat the comparison on recorded data

With Bruker `31P/` and `19F/` subdirectories each containing `acqus` and `fid`, run the following from the project root. The last two arguments specify exponential broadening in Hz and the FFT length multiplier.

```sh
cargo run --locked --release -p renmr --example heteronuclear_fit -- path/to/salt 2 4
```

Both fits use the complete trace and assume PF₆⁻ as the only observed environment. Compare at several window settings, especially when the FID tail still contains signal. Zero filling samples the Fourier transform more densely. The measured acquisition time still limits resolution.
