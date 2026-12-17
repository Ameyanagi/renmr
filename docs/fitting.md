# Fit a spin system and inspect the residual

Drop a 1D ¹H file, folder or ZIP onto the workspace. After a successful import, ReNMR starts a fit for the first eligible absorption trace. Other eligible dropped traces run once when first selected. Check the phase, reference and same-sample selection in **Experiments** before interpreting the result. A saved study, an import with errors or a comparison in progress does not start this fit.

* **With a drawing**, inspect the proposed assignments and the full residual. To run the fit yourself, paste a drawing or SMILES under **Structure**, choose **Fit & assign** and open **Simulation**.
* **Without a drawing**, open **Simulation → Infer spin groups** to repeat the [local search](../crates/renmr/src/spin/provisional.rs). It tests isolated lines, reciprocal splitting patterns and strongly coupled AB quartets. Singlets get a unit count. Multiplet counts are relative within each group. Only coupling magnitudes are reported. Overlap and competing partners can leave signals unresolved. No atom labels are assigned.
* Inspect the residual over the whole sweep, including water, standards and impurities. **Spectrum CSV** saves the data, provisional fit and residual. **Analysis report** includes group parameters. Export before reprocessing or closing. See [how fit quality is tested](fit-validation.md).

For a proposed pair of broad doublets or marginally different spacings, the local search checks that both inner lines are stronger and that the two fitted profiles independently support the same splitting. A strong partner can otherwise hide a poor match on the weaker side. This check can leave a plausible pair unresolved.

**If Fit & assign is missing**, check the nucleus beside the spectrum name. For a 1D proton spectrum, ReNMR recognizes labels such as `proton`, `H1`, `^1H` and `¹H`. Paste a SMILES string under **Structure**. For example, `CC(COC)OC(=O)C` (PGMEA) starts with five proton-bearing sites and twelve protons. **Structure** and **Simulation** show the same explanation if the nucleus is missing or the drawing has no suitable sites. Check the acquisition metadata before correcting a missing label.

To reproduce the import check, run the command below and open the resulting `.dx` file. It is a synthetic 500 MHz example with the two CH₂ protons deliberately pooled. The file contains intensities and an axis labeled `proton`. Only the simulation that creates it uses the known shifts and couplings.

```sh
cargo run --locked --release -p renmr --example pgmea > PGMEA-proton.dx
```

## Start a fit by clicking the structure

Open a 1D ¹H absorption spectrum and paste the structure under **Structure**. You can start with just one reliable assignment. Check the reference and phase first, especially before fixing a shift.

1. Choose **Assign shifts** beside the drawing. Click a measured signal in the plot or the **Signals** table, then click its atom on the drawing. ReNMR uses the signal center, so you can click a line within a multiplet. Repeat for other sites. Click the same signal and atom again to remove the label.
2. If the spin groups are uncertain, choose **Auto fit first** while assigning a fresh drawing. This runs **Fit & assign** independently of the clicked labels and keeps them for review. It can find separate CH₂ shifts, remove exchangeable sites or suggest a local fragment. Skip this step to start directly from the drawing. The option disappears once you have a fit, a starting model or pending edits.
3. Choose **Use as starts** to let the fit move those shifts, or **Fix assigned** to hold them at the measured centers. The first option preserves any locks you already set. **Done** leaves the labels as annotations. Use either action again to copy later changes.
4. Check the values in **Simulation**. Each shift and J coupling has a padlock. Click it to fix or release that value. You can also edit a free value before locking it. Unassigned sites keep their current starts. Linewidth stays free.
5. Choose **Refine** for the full trace. A free shift can move away from your click as the optimizer tests alternatives within the structure priors. When all starts are close, **Fit near starts** restricts the comparison to ±22 Hz around each start. A fragment or imported local model defaults to this mode. Inspect the full residual in either case.

Try **Explore the example**. Assign the singlet near **2.280 ppm** to **C2** and the quartet near **4.208 ppm** to **C3**. Choose **Fix assigned**, leave the C1–C3 coupling free and refine. Inspect C1 near 1.29 ppm and C4 near 3.46 ppm, then review the remaining lines. Only C1 and C4 test how well this run located previously unassigned sites.

If two signals share one measured center, zoom in and click between their picked lines. In **Signals → Edit multiplet**, choose **Split at … ppm** to use the displayed valley between those lines. **Auto split** searches the whole signal. Splitting clears the original label. If you already copied it to a locked start, release its padlock in **Simulation**. Select the new signal and assign it again.

**Manual → last fit** compares the clicked and fitted positions. Select a row to inspect the measured signal. Orange highlights an offset larger than both 2 Hz and the fitted linewidth, low line support (below 40%), or a missing or ambiguous site. A **fixed** shift can still have low support when the simulated lines miss the measured pattern. The analysis report lists every comparison, including those below the first three rows.

For a CH₂ with two distinct shifts, assign both signals to the same parent. The higher ppm becomes **a**, the lower **b**. These labels indicate frequency order and carry no stereochemical claim. A single click on an already split pair uses the closest starting shift. If both starts are equally close, assign both. Resolve conflicting labels on equivalent sites and unlock a fixed value before replacing it.

**Save study** keeps the clicked labels. Reopen and choose **Use as starts** or **Fix assigned** to prepare another fit. Export the **Analysis report** for the numerical result and fixed values. Fits, pending starts and locks last only for the current session.

### What a movable start does

When you change some free shifts and leave others at their predictions, ReNMR tries the supplied model and the ordinary global starts. It also tries placing the unassigned sites after accounting for lines at the clicked positions. Every movable shift can then refine under the original structure priors. A start can lose to a different placement, so check **Manual → last fit** after refinement.

Uncoupled singlets with identical shift predictions, uncertainties and total proton counts can exchange labels without changing the simulated trace. For a partial start, ReNMR uses the edited positions to choose among those equivalent labels. It keeps fixed shifts and symmetry groups intact and warns when the assignment needs independent evidence.

## Fit isolated extra lines

In **Simulation**, choose **Fit extra lines** after fitting a drawing, a library or provisional groups. The second overlay fits isolated positive peaks independently. **Hide extra lines** restores the original overlay. The assignments, couplings and integral calibration stay unchanged.

The combined residual includes all measured points. The original residual still measures agreement with the proposed spin model. A small combined residual can result from modeling solvent, a standard or an unrelated component. Check the reference and review each extra line before drawing a chemical conclusion.

The [line review](../crates/renmr/src/spin/isolated.rs) compares a symmetric profile with a shoulder shape learned from two other peaks when available. A shared shoulder describes asymmetry. It supplies no coupling evidence. Select a line to zoom in. **Spectrum CSV** keeps the original columns and adds the combined prediction and residual. **Analysis report** lists the fitted widths, areas and any peaks used to estimate a shared shoulder.

## Does the fit optimize linewidth?

**Yes.** Look for **FWHM · Start → fit** in **Simulation**. Full width at half maximum (FWHM) is the width in Hz of a single transition measured halfway up its peak. ReNMR first optimizes one shared width alongside free shifts and couplings, and tests an area-preserving, FWHM-preserving shared pseudo-Voigt Gaussian fraction (`% G`) when Gaussian shimming or apodization improves the fit on both interleaved sample halves. In whole-structure ¹H assignment, it can also refine effective widths for separated groups (up to 3× for coupled or crowded groups, and up to 8× — gated on ≥80% recovered area and empirical half-height width above 2.7× the base width — for genuinely broad isolated uncoupled singlets such as bridging hydrides). A quartet's total span includes the coupling and is much wider than the linewidth.

| Setting | What it changes |
| --- | --- |
| Process → Line broadening | Weights the measured FID before the Fourier transform. Changing this can broaden every peak. |
| Simulation → FWHM | Supplies a starting width. The optimizer can move it during fitting. |
| Simulation → Fit mixture | Fits a separate width for each reference component. Site spacings and J values within a reference stay fixed. |

If **Group widths** appears, inspect **Assignments → FWHM (Hz)** for the widths that actually draw the trace. The number beside the starting width is the fitted base, which individual groups can scale. An asterisk marks a constraint. If the model has no locks or pending edits, choose **Simulation → Refit with one width** to compare the original starts with a common fitted width. Undo restores the prior result. See the [recorded triplet example](linewidth-study.md) for both fits.

Compare models on the **same processed trace**. The fitted width includes effects of processing, instrument and sample. It cannot by itself measure relaxation or identify the compound.

See the [linewidth study](linewidth-study.md) for a worked comparison of Lorentzian, Voigt and overlapping ethyl signals in the example.

## Assign multiplets from a drawing

[Replay a five-spin fit](ReNMR-DE.html){ .md-button .md-button--primary }

The interactive guide runs offline in English or Japanese. Choose **Download practice spectrum (.dx)**, open that file in a development build of ReNMR and paste `ClC(Br)CCCl` into **Structure**. Choose **Fit & assign** without entering shifts or couplings. The **?** panel can also save a copy of the guide.

The practice trace is a synthetic 500 MHz spectrum with noise and a strong unrelated singlet. The recorded search reaches a local residual of 0.82% while the whole trace still has a 96.08% residual. The unmodeled singlet at 6.80 ppm dominates that difference. Use **Search & fit → Restart** in the animation to see why the initial population can miss a coupling even after 158 generations.

### Fit your spectrum

1. Open a raw 1D ¹H acquisition and check the automatic phase and baseline. Under **Structure**, paste a ReShiki drawing or enter SMILES. Check the carbon hydrogen counts, especially at cut bonds.
2. Choose **Fit & assign** or press **⌘/Ctrl + Enter**. A fresh fit needs no starting shifts, J values, parameter file, assigned peaks or selected windows. Subsequent fits respect manual edits and locks. **Simulation → Search fragment again** starts a separate search when there are no pending changes or locks.
3. Select a site in **Assignments** to inspect its multiplet. In **Simulation**, compare **Overlay** and **Offset**. For a fragment, **Start** comes from searching the measured spectrum. The next column reports the result of local refinement. The combined ±22 Hz error counts overlapping windows once. The full-trace error also includes unrelated peaks.
4. For a weak, ambiguous or poor match, inspect the residual and independent correlations. The order of a/b labels does not establish stereochemistry. Test alternative coupling signs explicitly. A local fit cannot verify the whole compound.

### How the automatic fit chooses a model

The usual whole-trace fit pools protons on each parent, except that neutral sp³ CH₂ carbons inside diastereotopic 5–8 membered saturated rings (single-bond non-aromatic rings containing a stereocenter or a ring carbon with two distinct exocyclic substituents, excluding O–CH₂–O acetals and symmetric cages such as bicyclo[2.2.2]octane, quinuclidine, adamantane and norbornane C7), 4–8 membered single-face haptic-coordinated rings (at most 8 ring protons), and unsubstituted η²-ethylene ligands bound to a chiral metal center (excluding 4-coordinate planar d⁸ Pt/Pd/Ni/Au/Rh/Ir centers without a polyhaptic ring) are split automatically into individual 1H sites with geminal and vicinal priors (per-H 3D Karplus vicinal priors when 3D coordinates are supplied, plus −10 Hz for O–CH₂, −13 Hz for other ring CH₂, and 0.5 ± 2.0 / 8.5 ± 2.5 / 11.5 ± 2.5 Hz geminal/cis/trans for split η²-ethylene). Rigid 3D trans-coplanar H–C–C–C–H paths also receive a four-bond W-coupling prior (1.8 ± 1.0 Hz); 1,4-cyclohexadiene rings receive homoallylic ⁵J (8.0 ± 2.5 Hz) and cross-ring ⁴J (1.5 ± 0.8 Hz) priors; substituted η⁵-cyclopentadienyl ring CH protons start near 4.8 ± 0.65 ppm with ³J (2.5 ± 1.0 Hz) and ⁴J (2.0 ± 1.0 Hz) priors; and deshielded η²-alkenes (μ-η¹:η² alkenyl or heteroatom-substituted η²-C=C) start near 3.0 ± 1.1 ppm versus 2.4 ± 1.2 ppm for alkyl-substituted η²-alkenes. A saturated six-membered ring whose geometry cannot carry these estimates takes an [idealized chair](../crates/renmr/src/structure/chair.rs) instead: a 3D ring flattened to a mean ring torsion below 30°, or a flat drawing. The ring faces of the supplied coordinates, or wedge bonds that start at the ring, say which substituents are cis. Chair flips that would place both bonds of a trans-fused ring axial are rejected; otherwise the chair with the lower sum of approximate A-values is used if it wins by at least 1 kcal/mol. That gives 12.0 Hz for carbocyclic axial–axial, 3.7 Hz for axial–equatorial and 3.0 Hz for equatorial–equatorial protons (reduced by 1.3, 0.2 and 0.3 Hz respectively per directly attached electronegative heteroatom, capped at three, for oxygenated rings such as pyranoses), a W-coupling between equatorial protons two ring atoms apart and an axial proton 0.5 ppm upfield of its geminal partner. One substituted ring carbon needs no wedge. With two or more, a drawing without wedges leaves cis and trans open and keeps the empirical values, as do SMILES stereo descriptors, which are not read for this. Bridged rings, rings fused to three- or four-membered rings, rings with an sp²-conjugated ring N or O (such as lactams, lactones and N-acyl or N-nitroso piperidines), rings with more than one sp² atom and evenly balanced chairs are left alone. Fast-inverting symmetric rings such as cyclohexane, piperidine, morpholine and 1,4-dioxane remain pooled even with 3D coordinates. Symmetry-equivalent spin systems that do not couple to each other, such as the two ligand rings of a C₂- or Cₛ-symmetric complex, [share one set of sites](spin.md#where-the-model-can-be-wrong) with a copy count instead of being fitted as independent copies, while constitutionally equivalent spins *within* one coupled network (such as rotating biaryl or heteroatom-substituted aryl AA'BB' rings, or mirror-equivalent sites of an achiral haptic ring or cis η²-alkene, excluding improper reflections when any stereogenic element is present in the connected component — chiral metal center, exocyclic stereocenter, planar-chiral haptic ring, prochiral or trans/unknown-geometry η²-alkene, or axially chiral biaryl — and excluding whole-alkene swaps blocked by two distinct fixed ligands in a square plane; octahedral Λ/Δ chelate twist is not inferred from 2D connectivity alone) share tied shift and coupling coordinates during refinement and common-width replay. Every drawing first runs the whole-trace model (including metal complexes); only a single connected network of 2–5 carbon-bound CH and CH₂ protons with no uncoupled proton sites falls back to local fragment search when the whole-trace result is unsatisfactory (any site support below 70%, poor-match flag, or full residual above 25%). Larger networks, exchangeable groups, and drawings that also contain uncoupled proton sites keep the whole-trace model. One additional whole-trace test covers a single coupled CH₃–CH–CH₂ chain with optional singlets.

When the starting model has at least three sites and automatic placement is available, ReNMR also tries four [area-based starting arrangements](../crates/renmr/src/spin/placement.rs) calibrated over the union of the spins' prior bands (excluding distant signals outside the prior windows and the TMS region unless an upfield site is predicted), plus a broadened area-balanced basin-hopping start (1 Hz/bin Gaussian-smoothed trace with multi-start global coordinate scans, 2-opt swaps, and coarse-to-fine shift settling). During whole-structure ¹H search, residuals inside the Huber objective are weighted by the inverse square root of the local ±15 Hz peak envelope (floored at max(8 × MAD noise, 0.03)) so small 1H multiplets carry area-comparable weight beside tall methyl, tert-butyl, or Cp* singlets without distorting line shapes inside each multiplet, and tetrahedral CH–CH₂ vicinal pairs include a Karplus minimum-sum floor (3.5 Hz) during search to avoid collapsing both vicinal couplings onto a narrow singlet; the final reported score, poor-match flag, and close-alternative check are evaluated back on the unweighted Huber scale with the search floor removed. Each proposed site accounts for part of the available area near measured peaks, discouraging stacking unrelated groups on one tall line. The guesses assume different amounts of broadening and usable signal. They compete with the usual starts under the same quantum fit objective. Your saved integrals, picked lines and reference count stay separate.

For an isolated AB quartet the [two-spin initializer](../crates/renmr/src/spin/ab.rs) estimates the two chemical shifts and coupling from the spacings between transitions. Three-spin candidates also use [spectral moments](../crates/renmr/src/spin/ab/moments.rs). For a small coupled component the search tests alternative placements and relative coupling signs, then evaluates the resolved spectrum. A plausible line shape alone cannot select between equivalent site labels.

An exact model with up to six sites can also try a [three-way exchange](../crates/renmr/src/spin/placement.rs). A two-site swap can make a coupled network worse even when rotating three shifts together improves it. This move uses isolated envelopes of equal proton count in the same component, keeps atom identities and couplings attached, and respects shift locks, symmetry ties and prior bounds.

For a resolved terminal R–CH=CH₂ group, the [split test](../crates/renmr/src/spin/hypothesis/vinyl.rs) checks for two distinct partner signals sharing the CH splittings. The fitter keeps the pooled hypothesis when the pattern has competing matches. A successful split proposes separate proton shifts. It does not determine stereochemistry or coupling signs.

An intense isolated line can attract several sites. If the terminal split fits its three multiplets better but loses on the full trace, the fitter can compare both models with a common isolated line shape and a separate nonnegative amplitude for each. It requires a reduction of more than 10% in residual energy after that comparison and improvement outside the line window. A warning gives the line position and both full residuals. The molecular simulation and reported full residual include no correction for this line.

An otherwise isolated [CH₂–OH pair](../crates/renmr/src/spin/hypothesis/hydroxyl.rs) can show a CH₂ doublet and an OH triplet. The extra coupling requires a unique pair in the drawing and a unique pair of resolved patterns with matching splittings and compatible areas per proton. The trial must improve both the whole-trace score and the full residual. Each partner must fit closely and their average normalized residual energy must drop by more than 25%. The warning identifies both sites. Check exchange and solvent conditions. The fitted coupling uses an assumed positive sign.

The [conditional fit](../crates/renmr/src/spin/conditional.rs) adjusts well-supported, isolated singlets on their own samples at the fitted widths. It can temporarily subtract their contributions while refining the coupled signals. The final model keeps the common intensity scale and is checked on the original data. A strong overlapping line is still part of the evidence. The [structure search](../crates/renmr/src/spin/hypothesis.rs) also tests whether weak exchangeable sites should be omitted and whether weak aromatic para couplings improve the fit. A warning identifies indistinguishable singlet labels. Review any site on an assumed standard before assigning it to the molecule.

Additional moves help escape local minima. Placement options include relocating a free site onto the highest-ranked smoothed positive residual envelopes within its prior window (up to 24 sites, probing the top six candidates per site) and up to five improving pairwise exchanges of free equal-count sites (up to 16 sites, with a brief 2-shift and incident-coupling local settle on near-miss pairs so a few-Hz line offset or coupling mismatch does not discard a better assignment). Next, for a free one-proton site with up to four one-proton partners, a detected multiplet region containing only that site proposes its center and every attribution of its measured first-order splittings (including lower-effective-degree attributions with zero couplings when a dihedral approaches 90° and wide even-line doublet-of-submultiplets with implied splitting up to 20 Hz kept intact); the two best proposals are refined locally. Multiplets that share a coupling are then attributed together, including those with four partners: a shared coupling must read the same in both multiplets within 0.75 Hz. Each trial is refined on the samples of these multiplets at their measured line width and judged by the shape of every multiplet it touches, each counting alike, so that a one-proton multiplet beside a tall singlet or an unassigned line still decides; a trial replaces the incumbent when its window-shape misfit drops by at least 10% (preferring the trial nearest the priors among close ties), after which the whole system is refined again under the exact quantum objective with clean matched multiplets held near their measured values before restoring the original priors. An exchange then swaps the values of two couplings meeting at one site (up to 40 free couplings). Finally, for any small untied 1H coupled component (2–6 sites) that still shows appreciable local residual or weak support, [coupled-component global refinement](../crates/renmr/src/spin/component.rs) runs up to three passes that subtract well-fitted sites outside the component, generate alternative shift starts (including multiplet-first joint placements and overlap swaps), seed mutually consistent multiplet attributions plus coarse-to-fine exact-Hamiltonian Differential Evolution on compact local patches, and screen finalists on the exact full-trace objective with connected-cluster collider eviction and overlapping-neighbor re-centering, followed by up to two improving pairwise exchanges when global loss did not increase. A severely broken component trapped on a foreign unassigned singlet can also escape onto a cleanly supported multiplet network when background sites remain undisturbed and global loss stays within a tight bound against the initial score, keeping any displaced lower-score fit as a competing finalist for ambiguity review. Connections stay attached to their atoms. Fixed shifts stay put. A partial start with some edited and some untouched free shifts keeps this wider search available for the other sites.

The empirical starts distinguish protons next to one or two nonaromatic double bonds. See the [discussion of allylic and bis-allylic shifts](https://doi.org/10.3390/molecules22101663) for the chemical motivation. Carboxylic OH starts at 11.5 ppm with a 1 ppm prior width to keep a missing acid proton from moving into the aliphatic signals. These settings are heuristics. Check the solvent, reference, exchange and overlap before interpreting a match.

### How the drawing changes the start

The [structural predictor](../crates/renmr/src/structure/predict.rs) distinguishes an aromatic carbon next to an acyl group or a conjugated alkene–carbonyl chain from one next to an alkyl group. Five- and six-membered conjugated N rings can be drawn with explicit single and double bonds. Eligible CH sites next to N get a broad 7.35 ppm start even when the importer leaves the ring nonaromatic. These rules affect the starting shifts. They leave connectivity and coupling signs intact.

For a neutral X–CH=C–C(=O) fragment with X equal to O, N or a conjugated carbon, the β proton can search the combined ranges of the ordinary alkene and aromatic CH priors. Its starting shift is their midpoint, 6.425 ppm. This leaves the α proton, terminal CH₂ groups, carbon shifts and coupling graph unchanged. Separately, an alternating ten-atom perimeter with a single bond splitting it into two six-membered rings can contain neutral, two-coordinate pyridine-like nitrogen. Recognizing the fused aromatic system can change both the starting shifts and the proposed couplings.

For a neutral saturated methine with one carbon neighbor, ReNMR adds the existing single-substituent increments for O–CH–O or O–CH–N. This gives provisional ¹H starts of 5.60 and 4.75 ppm and ¹³C starts of 109 and 83 ppm, respectively. The widths of these priors grow by √2. The numbers are model heuristics. A sugar's actual shift depends on its environment. For background see [Primary Structure of Glycans by NMR Spectroscopy](https://doi.org/10.1021/acs.chemrev.2c00580).

**Example with a recorded flavonoid.** Load the deposited MOL and raw ¹H experiment from [BMRB bmse001124](https://doi.org/10.13018/BMSE001124). Look at C1 and C2 in Assignments. The old alkyl-like start of 7.20 ppm placed both near 6.93 ppm even though the measured doublet at 7.929 ppm was visible.

![Earlier fit with the two aromatic protons near 6.93 ppm](images/conjugation-before.png)

The conjugated start of 7.75 ppm places both near 7.93 ppm. All seven eligible sites now fall within 0.05 ppm of the reported values, up from four. The whole-trace residual actually rises from 36.55% to 36.83%. The extra signals and the **Poor match** warning still need attention.

![Both aromatic protons now align with the doublet near 7.93 ppm. The poor-match warning remains.](images/conjugation-after.png)

On [5-methyluridine](https://doi.org/10.13018/BMSE000759), automatic processing of the raw recording assumes DSS and adds 0.15560 ppm. The fitted ring CH is then near 7.696 ppm. The 1D model can still miss the 5.909 ppm sugar proton. Check referencing, exchange and correlations before assigning the sugar.

### Inspect the two methylene protons in PGMEA

1. Run `python3 scripts/sample-measurements.py target/practice` with NumPy installed. Open **PGMEA-overlap.dx**. Paste `CC(COC)OC(=O)C` in **Structure** and select **Fit & assign**. Leave all starts at their defaults.
2. Zoom around 3.46 ppm. **Assignments** lists two protons on C3 and a methoxy group on C5. The measured area covers all five protons together. A good total area alone cannot separate these sites.
3. In **Simulation**, compare the estimated starts and the fitted shifts, couplings and width. Use **Offset** to check whether the smaller lines near 3.52 ppm agree. Inspect the methine near 5.04 ppm too. Both regions constrain the vicinal couplings.
4. Check the report for the pooled and split residuals. In this synthetic 400 MHz example they are 18.65% and 1.25%. The methine couplings to C3a and C3b fit at 3.77 and 6.80 Hz, against 3.80 and 6.80 Hz in the generator. The geminal J fits at −11.10 Hz. **Simulation** and the report show the sign assumptions. The a/b labels do not establish stereochemistry.

The [split test](../crates/renmr/src/spin/fragment/methylene.rs) estimates the overlapping singlet two ways. One uses its measured apex and the other uses the proton count at the pooled signal scale. A methylene line can inflate the apex. Each search uses a temporary subtraction to find candidate parameters and then refits **the original unsubtracted spectrum** with a common intensity scale and width. No peak is removed from the measurement.

A single vicinal estimate for pooled CH₂ protons cannot supply two independent measurements. The split fit uses the prior widths to limit the search, with at least a 4 Hz search scale for the free vicinal couplings. It removes the quadratic J penalty on edges touching the split pair. The methyl coupling retains its ordinary prior. This trial assumes −18 to −5 Hz for the geminal J and 0 to 14 Hz for each vicinal J to the methine. It cannot determine those signs. A different relative sign can also bias the fitted magnitudes.

**Read the cautions.** The trial needs resolved inner lines and at least 70% signal support at every site. The whole-trace residual must fall by at least two percentage points and by at least a quarter of its original value. Both local checks must pass. A singlet sensitivity warning means only one start passed or the accepted shifts or couplings differ by more than half the pooled linewidth after matching a/b by shift. If that happens and significant local intensity remains unexplained, ReNMR keeps the pooled result for review. The warning about a pooled doublet means the data may still support different interpretations.

The independent count screen keeps its original observations and score. Extra centers explained by resolved transitions of the same well-supported, low-residual split fit receive a review note. Separate missing sites, major unexplained lines and conflicts in other experiments remain visible.

For a reproducible stress test, build the `find_fragment` example and run the generated spectra through it.

```sh
cargo build --release --locked -p renmr --example find_fragment
python3 scripts/check-methylenes.py target/release/examples/find_fragment --count 120 --seed 29472061
```

Each random draw produces a resolved split, an equivalent pair, an equivalent pair with impurities and an unresolved pair. The generator and scorer use Python and NumPy. The fitting process receives only an anonymous JCAMP spectrum and one of three SMILES orderings. Errors are maxima across the whole model in Hz. A blank error cell means the split was absent or the control has no resolved split to score.

Add `--keep target/inspect-pgmea` for a new directory of JCAMP inputs, analytic line lists and JSON results. Compare the shift-ordered methylene couplings with the generated truth only after the fit. The generator keeps the answer files out of the fitting process. The four spectra in each `--signs` draw instead use identical shift, width and noise draws with the original signs, all signs reversed, the geminal sign reversed and one vicinal sign reversed. This mode scores **magnitudes** and includes pooled outcomes as missing estimates.

```sh
python3 scripts/check-methylenes.py target/release/examples/find_fragment --signs --count 64 --seed 2130849
```

**Can a small residual hide a wrong J?** In the first draw of this sign test, both simulations use the same shifts, noise and line width. Changing a single vicinal J from +8.083 to −8.083 Hz increases the whole-trace residual only from 2.39% to 2.92%. The magnitude of another coupling moves from 5.035 to 3.936 Hz. Its true value stays at 5.035 Hz. Large singlets can obscure this error in the whole-trace number.

After a supported split, ReNMR keeps the methyl–CH sign positive and locally refits the eight sign combinations of the three remaining edges. Each trial starts at the accepted magnitudes, allows shifts within two linewidths and shares the same linewidth and coupling bounds. These are local checks. The displayed fit keeps its original signs. Inspect the CH₂ and CH residuals, confirm the phase and check the drawing before interpreting any difference.

- **Other J signs fit better** means an alternative reduced the sum of the CH₂ and CH mean squared residuals by more than one third and by more than one estimated noise variance. Its RMS residual was within 1.5 estimated noise standard deviations in each region, including the remaining comparison windows. These thresholds are review heuristics.
- **Check phase and overlap** means every trial left substantial residual in at least one region. The test cannot attribute that residual to a sign change. Noise is estimated from the median absolute residual about zero, divided by 0.6745. A bad baseline or correlated noise can compromise that estimate.
- The check skips unstable singlet removal, excess local intensity and insufficient window coverage. A skipped or inconclusive comparison leaves the same sign assumptions in place.

#### When phase and sign compete

Residual dispersion on a large singlet can make every sign trial fail. If that happens, the check estimates one dispersion coefficient on control peaks outside the ±22 Hz CH and CH₂ windows. Projecting out the line-center derivative limits confusion with a small shift. The check requires residual RMS above 1.5 noise SD, a projection above five times its estimated noise and a dispersion magnitude at most 5°. These are screening thresholds.

The eight profiles are then compared on a copy. A sign alert still requires the original improvement tests. A phase-only explanation also requires a satisfactory profile with the assumed signs and every J within one quarter linewidth of the displayed value. The phase link opens **Process**. With a complex trace, preview a phase adjustment before reprocessing. For a real-only import, reload the complex spectrum or original FID to make that comparison. The angle in the sign test describes dispersion with positive values on the high-ppm side. It is separate from the phase setting.

[![A 2° phase perturbation on synthetic PGMEA produces a link to phase review and a separate warning for a competing sign pattern.](images/phase-and-sign.png)](images/phase-and-sign.png)

In this example a vicinal coupling was also reversed. A small full-trace residual alone cannot confirm its magnitude. The spectrum, assignments and fitted J values stay unchanged during the check. First-order phase, contaminants, line-shape differences and correlated baseline errors can still confound it.

To regenerate paired sign trials with uniform dispersion, append `--phase 2` to the `check-methylenes.py --signs` command above. Compare with the same seed and `--phase 0`.

In this isotropic homonuclear model, reversing every J and flipping all spin projections takes the Hamiltonian to its negative. The reversed transitions have the same frequencies and intensities. A comparison can therefore probe some **relative** signs, while absolute signs require independent evidence. [Bax and Freeman (1981)](https://doi.org/10.1016/0022-2364(81)90113-X) discuss relative signs and describe a separate 2D experiment.

#### Compare coupling magnitudes

Open **Compare coupling magnitudes** in the fit inspector when ReNMR offers it. Read across a pair in the table. **Current** uses the displayed fit. **Trial** uses the best local refit among four sign patterns. The overlay, assignment and signed values stay unchanged. The analysis export includes the same comparison. The affected coupling rows carry a caution even when you inspect just one signal. A model that depends on the assumed signs or singlet intensity can produce misleading coupling magnitudes despite a small residual.

[![A selected C3b assignment with a sign-sensitive coupling and its competing magnitude.](images/coupling-caution.png)](images/coupling-caution.png)

A change of at least one quarter of the fitted linewidth gets the **sign-sensitive** label. The smaller changes are marked **sign trial**. This is a display rule for one set of trials. It gives no bound on the true coupling. An **unstable split** means the two starting estimates for the overlapping singlet did not lead to consistent accepted fits.

**Local RMS** compares two local refits, first with the assumed signs and then with the best competing signs. Each value is the square root of the mean of the CH₂ and CH regional mean squared errors, divided by the estimated noise scale. The noise scale uses 1.4826 times the median absolute residual of the original fitted spectrum with a floor of 10⁻⁵ times its peak. This is a diagnostic for that comparison. The plotted fit and its full-trace residual stay unchanged.

[![Synthetic PGMEA. The fitted C2–C3b coupling magnitude is 3.42 Hz. The trial gives 4.86 Hz.](images/compare-magnitude.png)](images/compare-magnitude.png)

This example starts with a drawing and a simulated trace. The generator used 4.86 Hz for that pair. The largest spread (0.07 Hz) is the largest within-pair range across the four refits. It measures sensitivity to these sign choices. All trials can share a bias.

The comparison requires all four opposite-vicinal-sign profiles to meet the residual checks and all four same-sign profiles to fail. Each trial must keep the two methylene sites resolved and in order, sample the linewidth with at least four intervals and avoid coupling limits. Shift differences between trials, differences from the original linewidth and within-pair magnitude spreads must stay within one quarter of the fitted linewidth. At least one magnitude must change by that much. A missing comparison leaves the original warnings in force. Absolute signs remain undetermined.

To reproduce the figure, use the build above, then open `trace-0000-one_vicinal_flipped.dx` and paste `CC(COC)OC(=O)C`. The JSON file contains the generator values for checking after fitting.

```sh
python3 scripts/check-methylenes.py target/release/examples/find_fragment --signs --seed 1441823 --count 1 --phase 2 --keep target/inspect-alt
```

Explicitly bonded metals such as Fe, Ru, Rh, Pd and Pt can supply ligand connectivity in ReShiki, MDL V2000/V3000 or bracketed SMILES. The ligand predictor stops at metals and supplies no metal shifts or couplings. Inspect hydrogen counts when coordination is drawn differently from ordinary single bonds. The [automatic search](../crates/renmr/src/spin/fragment.rs) first fits the whole model, including isolated sites. A poor fit can trigger local search only for a single eligible 2–5 proton CH/CH₂ network with no isolated sites. Use the separate [heteronuclear fit](heteronuclear.md) for an isolated phosphorus-coupled metal hydride, a phosphorus multiplet or a fluorine multiplet. Neither procedure simulates the full metal complex.

The local search considers up to 24 multiplet envelopes. It combines splitting patterns, intensities, approximate areas per proton and broad structural shift predictions to shortlist up to 20 placements. One envelope may contain two sites. First-order spacings propose starting magnitudes. Differential evolution scores exact spin-Hamiltonian transitions on a reduced grid with decreasing broadening. It tests alternative placements of the splittings, restarts candidates and refines up to four finalists at full resolution. A broad J prior helps distinguish similar placements. The search assumes negative geminal and positive intercarbon couplings. It cannot resolve all sign combinations, especially for weak coupling, alkenes and small rings.

The acceptance checks are heuristic. A local relative residual above 35%, site support below 40% or the poor-match flag rejects the result. A competing placement within 0.02 of the selected penalized score triggers an ambiguity warning. The finalists may cover different windows. Strong overlap, unresolved equivalent groups, missing couplings or large impurities can defeat the search.

The automatic local fit tests detected ¹³C pairs against their isolated partners. It includes them when the combined residual falls by more than one percentage point and site support remains adequate. The report records both results. Use **Simulation → Edit model…** to remove pairs and refit. No extra impurity peaks are added to hide a residual.

### Reproduce a fresh assignment

Pass the acquisition and structure to the example. Its JSON includes the fit scope, site numbers, parent atom IDs, shifts, signed J values, linewidth, residuals and warnings.

```sh
cargo run --locked --release -p renmr --example find_fragment -- sample.fid 'ClC(Br)CCl'
cargo run --locked --release -p renmr --example fragment_challenge -- 19001
```

The second command runs a synthetic recovery and rejection benchmark. It uses the same simulator as the fitter. For an independent experiment, freeze the fit before looking up reference values. Compare shifts and couplings under a consistent exchange of methylene labels. Count all failures.

## Refine a fragment from a structure

When a spectrum contains intense signals outside the model, use **Fit near starts** on a 1D proton recording. This requires approximate site assignments. Chemical shifts predicted from a fragment can be far from those of the intact compound, especially near metals.

1. Paste a ReShiki drawing or enter SMILES under **Structure**. Check the atom numbers and the hydrogen counts. For a fragment, specify the hydrogen count at any cut bond so the program does not add a spurious proton.
2. Choose **Simulation → Edit model…**. Split an inequivalent CH₂ pair, remove unwanted couplings or add missing long-range pairs. The suffixes a and b identify separate sites on a common parent, without assigning stereochemistry.
3. Choose **Done**. Enter approximate shifts in ppm, signed J values and the starting FWHM in Hz. Click **Fit near starts**. The fit uses the union of ±22 Hz windows centered on the entered shifts, counting overlaps once. It jointly refines the free shifts, coupling magnitudes, shared width (with optional pseudo-Voigt mixing) and amplitude using the quantum model. The spin fit uses only those windows. If you supply external satellite pairs, their calibration uses separate regions described below.
4. Click a fitted site label in **Simulation** to zoom to the corresponding signal. Compare the measured trace, fit and residual. **Start windows** reports the error over the original windows. **Residual · full trace** includes everything outside them. A fragment fit cannot establish the identity of the whole molecule.
5. To compare signs, repeat from the same starting parameters and reverse only the trial J. Check both residuals in the same windows. Changing just one fitted value and refitting starts the other parameters at their most recent values and can shift the windows.

The local fit uses 0.004 ppm as the free shift prior width. For free J values the prior width is the smaller of 0.6 Hz and 28% of the absolute starting J. The ±3.5σ bounds retain each starting sign. A zero start stays zero. The active fit preserves the listed pairs. The separate [local review](#review-a-local-fit) can suggest a missing weak coupling for an explicit trial.

### Reuse a starting model

Choose **Simulation → Open model…** on a 1D proton spectrum. If the mixture comparison is open, first choose **Close mixture**. The following JSON example loads an editable structure and its starting parameters. Opening a model replaces the workspace structure and resets its assignments. Use Undo to restore the previous state.

```json
{
  "structure": "CCCl",
  "shifts_ppm": [["C1", 1.5], ["C2", 3.5]],
  "couplings_hz": [["C1", "C2", 7.2]],
  "width_hz": 1.2
}
```

Use the atom labels shown by ReNMR. Give each proton-bearing parent one starting shift, or two entries such as `C2a` and `C2b` for separate CH₂ protons. List every modeled pair exactly once, including any geminal coupling. Only listed pairs enter the Hamiltonian. **Open model…** supplies initial values for refinement. **Fit mixture…** accepts a separate [library format](validation.md) with fixed internal couplings.

### Review a local fit

After **Fit near starts**, check the structure panel for suggestions. ReNMR keeps the original fit until you choose a trial. Undo restores the previous analysis.

- **Include satellites and refit** tests ¹³C pairs from strong external singlets. The detector looks for two lines with plausible heights, shapes and spacing, one isolated and one in the residual. ReNMR assumes a −0.002 ppm midpoint displacement and uses only the isolated side to estimate and refine |¹JCH|. The partner in the residual can rule out a suggestion but cannot move it. Check **Offset** in **Simulation** if this assumption is unsuitable. This is a hypothesis from the same data. The detector does not infer a chemical identity for the parent.
- **Try coupling** tests an absent coupling or an editable zero in the supplied table. A locked zero stays fixed. The suggested percentage is the residual of a separate trial using the original ±22 Hz windows. For a local model with up to five individual protons, ReNMR tries missing pairs in separate windows with starts of ±0.5 and ±1.0 Hz. A trial must improve both regions, the robust fit score and the combined residual. If satellite suggestions are pending, review those first. With an unsuitable suggestion, use **Edit model…** to make an independent comparison.
- **Signal detail** flags positive peaks remaining after the fit. **Extra intensity** indicates little modeled signal there. **Overlap or height mismatch** means the simulation accounts for a substantial part of the line. Click a shift to inspect it. The display scales these flags to nearby signals after removing modeled satellites. Neither label identifies the source of a discrepancy.

These are screening heuristics. Weak J, broadening and unresolved overlap can mimic one another. Verify a trial against another acquisition and consider testing a different line shape. The search can miss strongly coupled, crowded, grouped or poorly sampled signals. Candidate signs are relative to the starting spin system. No concentration, uncertainty interval or assignment confidence follows from a lower residual.

### Account for ¹³C satellites from an external singlet

Use this option for a proton spectrum with an intense, isolated singlet outside the spin system. The singlet must be unsaturated, correctly phased and present on the same measured trace. Leave this off for ¹³C-decoupled data, complex parent multiplets, or if the model already includes these satellites.

1. Select the parent singlet. In **Simulation → Edit model…**, add its pair and choose the isolated satellite at higher or lower ppm. Repeat for other parents.
2. Scroll below the **J** couplings. Enter the separation |¹JCH| in Hz. **Range ±** at zero fixes J. A positive range lets ReNMR refine J within that many Hz of the start using the chosen side only. **Offset** is the midpoint displacement from the singlet in Hz, positive toward higher ppm. Set it independently. One satellite alone cannot determine both the isotope shift and J.
3. Choose **Fit near starts**. The measured trace stays intact. In **Signal detail** blue shows the combined prediction and green shows the included satellite contribution where it overlaps the view. Check the residual and rerun with the pair removed if the assignment is uncertain. The report records the calibration settings and final J.

For reuse, add an optional array to a starting model. For example, this parent uses the higher-ppm satellite (+1) for calibration. Use −1 for lower ppm. The numerical values illustrate one experiment.

```json
{"satellites":[{"parent_ppm":2.226697,"j_hz":126.0,"refine_hz":2.0,"isolated_side":1,"isotope_shift_hz":-0.75,"abundance":0.0107}]}
```

ReNMR removes a straight local baseline from a ±5 Hz copy of the parent and scales each shifted copy by p / [2(1 − p)] relative to the measured parent. At p = 0.0107 each partner is about 0.54% of the parent area, consistent with [natural-abundance satellite intensities](https://pubs.acs.org/ancham/article/89/22/11898/817792/13C-Satellite-Free-1H-NMR-Spectra). The parent itself stays outside the spin model. The template and any calibration window must be outside the ±22 Hz spin windows. Refinement requires more than a 90% reduction in squared error over a blank in the isolated window. The largest absolute residual there must be at most half the predicted satellite height. Check for overlap or set the range to zero with an independently known J. This is a quality check, not a statistical confidence level.

## Check a fit

[![Measured proton spectrum with the fitted trace in blue and signed residual in red](images/assignment.png)](images/assignment.png)

1. Compare **Overlay** and **Offset**. The vertical offset separates lines without changing their ppm values. Check the residual scale label.
2. Open **Assignments**. Compare fitted positions and local residuals with **Signals**. A measured multiplet spacing can differ from a fitted J in a strongly coupled system.
3. Compare the full-trace residual with the residual inside the fitted windows. The latter counts the union of ±20 Hz windows around supported sites. A low local error can coexist with missing components elsewhere.
4. Check **Residuals** for both lines near fitted sites and unassigned signals. Look for evidence in other experiments before proposing another species.

### Compare vicinal ³J with a 3D model

When the loaded structure includes populated 3D conformers with explicit or attached hydrogen coordinates, ReNMR compares each fitted vicinal `|³JHH|` against the generic Karplus estimate from the [3D geometry review](../crates/renmr/src/structure/stereo.rs). The check is advisory only: it leaves the fitted shifts, couplings, residuals and scores unchanged.

A **Check ³J** prompt appears in **Structure** only when a resolved single H–C–C–H pair differs by more than 4 Hz outside the supplied conformer range and passes quality checks. Choosing **Karplus…** opens **Fit review** with the fitted magnitude, 3D estimate and caveats.

[![A synthetic 3.55 Hz doublet fitted against an anti 180° 3D conformer triggers Check ³J · C1–C5 and the Karplus… link.](images/karplus-mismatch.png)](images/karplus-mismatch.png)

[![Fit review compares the fitted 3.55 Hz magnitude with the 14.00 Hz estimate from the supplied anti conformer.](images/karplus-review.png)](images/karplus-review.png)

Loading the 60° gauche conformer for the same 3.55 Hz spectrum clears the warning (`3.55 vs 3.50 Hz`, within the 4 Hz review scale).

[![The same 3.55 Hz spectrum compared against the 60° gauche 3D conformer stays within the 4 Hz review scale.](images/karplus-consistent.png)](images/karplus-consistent.png)

**When ReNMR declines to flag a discrepancy.** The check abstains—and records the exclusion in **Fit review** and the analysis export—whenever the measurement or model cannot support a stereochemical comparison:

- Flat drawings, SMILES, alkenes, metal-bonded carbons, stale revisions or incomplete/non-tetrahedral 3D coordinates.
- Geminal pairs, methyl averages, pooled CH₂ groups or split `a`/`b` labels whose 3D hydrogens are not uniquely mapped.
- Fixed couplings, values outside or within one digital bin of the optimizer's search bounds, or search intervals narrower than twice the effective linewidth.
- Approximate cluster fits, poor overall or per-site ±20 Hz residuals (> 35%), low site support (< 70%), broad or under-sampled lines, overlapping/strongly coupled multiplets or ambiguous multi-coupling fragment placements.

**Interpretation limits.** The 3D geometry may already have informed the starting prior, so agreement cannot independently establish a configuration. A single 3D model can miss conformational averaging in solution, and electronegative substituent effects (such as those modeled by [Haasnoot et al., 1980](https://doi.org/10.1016/0040-4020(80)80155-4)) lie outside the generic [Karplus (1963)](https://doi.org/10.1021/ja00901a059) curve. Never invert a coupling alone to assign a torsion or absolute configuration. Run `cargo test --locked -p renmr --test stereo` to replay the unit and guardrail checks.

## Integrate and refine

Imported ¹H spectra start with **Area ratio**. An area of 1.00 is the current reference. For a signal with integrated area A and a reference with area R and known count n, **Relative H** is n × A/R. The built-in teaching example declares its own reference.

1. Under **Signals**, click the target on an isolated line group and choose a count. Selecting **1 H** explicitly matters. The count buttons include 6 H and 9 H. Use − or + for other counts. **Auto** returns to ratios.
2. After fitting, compare **Relative H** with **Model H**. A split site's counts add within a single window. A difference above 15% gets an asterisk. Select either shift next to a mismatch to inspect the signal or its reference. **Excl. ref** sums the other supported model windows. It excludes the calibration window and suspected references and solvents. A ratio alone cannot tell which window is biased. Unmodeled lines inside those windows can still bias the sum.
3. The pattern column shows how many extra lines were picked outside the main pattern. Check for overlap before interpreting the spacing or area. The extra lines remain in the group.
4. **Use model count** is optional. It sets the reference from a single supported site in a clean window of a whole-trace fit. The suggestion requires a local residual at most 15%, at least 80% site support and clear structure checks. Accept it only if you recognize the group. The report records this choice. The resulting scale depends on the proposed structure and cannot independently confirm it.
5. For manual regions, press **I** and drag across each group. Set the count in **Integrals**. Relaxation, overlap, phase and baseline can bias areas. Verify that the acquisition supports quantitative use.

For a check with known areas, run `python3 scripts/sample-areas.py target/area-demo`. Open `ethyl-acetate.dx`, paste `CCOC(=O)C`, and choose **Fit & assign**. Set the 1.255 ppm triplet to 3 H. Expect about 2, 3 and 3 H in descending ppm order. Repeat with `biased-singlet.dx`. The synthetic singlet has only 1.8 H of intensity. Calibrating the triplet should expose this difference.

If one shift or J value is reliable, [lock it in Simulation](#start-a-fit-by-clicking-the-structure) before or after fitting. You can also lock a fitted shift in **Assignments**. Change one assumption at a time. The last fitted trace remains visible while edits are pending. **Restore previous fit** recovers the preceding result when offered. Export each trial separately to keep a record.

### Which site contributes to an overlapping peak?

In **Assignments**, click a row in a crowded region. The inset shows the observation in black, the total fit in blue and the selected site's calculated contribution in purple. The three curves share one vertical scale. In this synthetic PGMEA example the nearby methoxy singlet dominates the window around C3b.

[![The C3b model contribution under the measured PGMEA envelope, using the overlay scale.](images/pgmea-site-pair.png)](images/pgmea-site-pair.png)

Choose **C3b only** to expand the purple trace. **Signed site · auto Y** indicates that the inset has its own intensity scale. Spin mixing can give negative contributions on this projection. The residual in the inspector always evaluates the total fit within ±20 Hz of the selected site. Click another overlapping assignment to compare its pattern, then choose **Overlay** to recover the common scale. The main trace, fit, integrals and export stay fixed.

[![The C3b contribution alone. Notice the shallow negative lobes near C3a.](images/pgmea-site-solo.png)](images/pgmea-site-solo.png)

Coupled spins can share a transition. For each transition let `aᵢ` be the raising amplitude on site i and `A = Σᵢ aᵢ`. With ReNMR's real Hamiltonian and uniform excitation, the site contribution is `w A aᵢ` for block weight w. Summing the contributions gives `w A²`, the fitted intensity. A negative lobe can come from terms of opposing sign. It does not indicate a negative concentration or a phase error. The breakdown describes the chosen model and cannot by itself establish a unique assignment. External satellite corrections are separate.

### When two CH signals share a region

The independent ¹H screen looks for an observed group for each expected site. A weak outer line can disappear from a 4% peak list after a small phase change. A broad multiplet then counts as a single group even when two neighboring CH sites could contribute.

**Check ¹H overlap** means one such site lacks an independent group. To suggest overlap the screen needs two resolved lines above the cutoff on each side of its 18 Hz counting boundary, compatible shift ranges for both neighboring CH sites, and an isolated methyl singlet consistent with a 2:3 area ratio. The missing prediction stays in the evidence and score. The line-shape fit and any disagreement with other experiments still apply. Inspect the residual, vary the integration limits, and check COSY or HSQC. Relaxation, impurities and an incorrect reference can distort this ratio.

Try `python3 scripts/sample-overlap.py overlap-example` with the drawing `Cc1ccc(Cl)c(Cl)c1Cl`. These artificial spectra test signal counting. They do not predict this compound’s chemical shifts or couplings. Open `two-protons.dx` and use **Fit & assign → Review fit**. Repeat with `one-proton.dx`, which has half the envelope area. The first should request an overlap check and the second should retain a conflict.

## When the model looks wrong

- **Most peaks miss by a similar amount.** Check [referencing](references.md) before editing individual shifts.
- **The fit misses one side of many lines.** Check [phase and baseline](processing.md). A larger linewidth can hide a phase problem.
- **A proton pair needs separate environments.** Use **Edit model** to test a split only if chemically plausible. The a/b labels carry no stereochemical assignment.
- **Several signals remain.** Try **Compare…** with alternative structures, or [fit a mixture](validation.md) if you have reference systems. Every candidate may be wrong.

### When the drawing contains a large coupled network

**Fit & assign** can now process a network too large for exact diagonalization using [local quantum clusters](spin.md#larger-spin-networks). Open **Review fit** to map the numbered boundary pairs back to the drawing. Check the residual and the highlighted strong-mixing risks before using a fitted J. Exact simulation still stops at its size limit.

Run the [recorded-sample check](../crates/renmr/examples/natural_products.rs) with `cargo run --locked --release -p renmr --example natural_products -- --sites sites.tsv fixtures`. Only the raw ¹H data and the molecular connection table enter the fit. After every fit finishes, the scorer opens the deposited NMR-STAR assignments. It counts each uncontested carbon-bound proton shift (ambiguity code 1) once, requires support of at least 0.4 and a shift error up to 0.05 ppm on the same parent, and includes missing sites in the denominator. Multiple possibilities are reported separately. A low residual by itself cannot confirm atom identity. [L-menthone](https://doi.org/10.13018/BMSE000375) has no uncontested shifts under this rule. Use it to inspect line shapes and the cluster warning, and [jasmonic acid](https://doi.org/10.13018/BMSE000525) to check for misplaced assignments.

### Organometallic ReShiki drawings

ReNMR reads ReShiki multi-center (`ηⁿ`) π-bonds, dative and projected coordination bonds (`order: 5`, including `dashed`, `wedge_end` and `hash_end`), partial bonds (`order: 7`), bridging metal hydrides (`M–H–M`), and contracted haptic abbreviations such as `Cp`, `Cp*` and `Cp‡`.

- **¹H site pooling:** Symmetric haptic `Cp*` (15 H) and `Cp` (5 H) rings, freely rotating `tBu` / `SiMe₃` groups (9 H), and bridging `M–H–M` hydrides (1 H, broad −12 ± 8 ppm start) are detected as single sites while retaining their full underlying atom lists for formula, report and structure selection.
- **V2000/V3000 safety:** MDL V2000 query bond codes (`5` and `7`) remain rejected; dative bonds come from explicit ReShiki drawings (`order: 5`) or MDL V3000 coordination bonds (`TYPE=9`), and haptic multi-center bonds from ReShiki or MDL V3000 `ENDPTS=(...) ATTACH=ALL`.
- **Review cautions:** Haptic/multi-center ligands use broadened empirical priors and metal oxidation states are left as entered by the drawing; inspect metal-shifted resonances, ligand equivalence and any unentered metal formal charges in the report.

[![Organometallic diruthenium complex with Cp*, tBuNC, bridging μ-H and η² multi-center π-bond rendered in ReNMR.](images/organometallic-reshiki-trans71a.png)](images/organometallic-reshiki-trans71a.png)

[![Diruthenium diimine complex with Cp‡ and dual η⁴ multi-center π-bonds rendered in ReNMR.](images/organometallic-reshiki-75a.png)](images/organometallic-reshiki-75a.png)

See [spin equations and numerical limits](spin.md) for strong coupling, expected line shapes and fitting assumptions.
