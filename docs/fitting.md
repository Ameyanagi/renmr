# Fit a spin system and inspect the residual

Start from a phased, referenced 1D spectrum. Select the recordings for the same sample in **Experiments** first. Paste your proposed structure under **Structure** or use the bundled example. Choose **Fit & assign**, then open **Simulation**.

## Does the fit optimize linewidth?

**Yes.** Look for **FWHM · Start → fit** in **Simulation**. Full width at half maximum (FWHM) is the width in Hz of a single transition measured halfway up its peak. ReNMR optimizes one shared Lorentzian width for the whole spin system alongside free shifts and couplings. A quartet's total span includes the coupling and is much wider than the linewidth.

| Setting | What it changes |
| --- | --- |
| Process → Line broadening | Weights the measured FID before the Fourier transform. Changing this can broaden every peak. |
| Simulation → FWHM | Supplies a starting width. The optimizer can move it during fitting. |
| Simulation → Fit mixture | Fits a separate width for each reference component. Site spacings and J values within a reference stay fixed. |

Compare models on the **same processed trace**. The fitted width includes effects of processing, instrument and sample. It cannot by itself measure relaxation or identify the compound.

## Check a fit

[![Measured proton spectrum with the fitted trace in blue and signed residual in red](images/assignment.png)](images/assignment.png)

1. Compare **Overlay** and **Offset**. The vertical offset separates lines without changing their ppm values. Check the residual scale label.
2. Open **Assignments**. Compare fitted positions and local residuals with **Signals**. A measured multiplet spacing can differ from a fitted J in a strongly coupled system.
3. Compare the full-trace residual with the residual inside the fitted windows. The latter counts the union of ±20 Hz windows around supported sites. A low local error can coexist with missing components elsewhere.
4. Check **Residuals** for both lines near fitted sites and unassigned signals. Look for evidence in other experiments before proposing another species.

## Integrate and refine

Under **Signals**, set the target icon on an isolated signal and choose its proton count. Check that overlap or solvent does not bias this reference. For manual regions, press **I** and drag across each group. Set the count in **Integrals**. Relative areas depend on acquisition, phase and baseline.

If one chemical shift is reliable, lock it under **Assignments** after the first fit. Change one parameter or assumption at a time under **Simulation**, then choose **Fit spectrum**. The last fitted trace remains visible while edits are pending. **Restore previous fit** recovers the preceding result when offered. Export each trial separately to keep a record.

## When the model looks wrong

- **Most peaks miss by a similar amount.** Check [referencing](references.md) before editing individual shifts.
- **The fit misses one side of many lines.** Check [phase and baseline](processing.md). A larger linewidth can hide a phase problem.
- **A proton pair needs separate environments.** Use **Edit model** to test a split only if chemically plausible. The a/b labels carry no stereochemical assignment.
- **Several signals remain.** Try **Compare…** with alternative structures, or [fit a mixture](validation.md) if you have reference systems. Every candidate may be wrong.

See [spin equations and numerical limits](spin.md) for strong coupling, expected line shapes and fitting assumptions.
