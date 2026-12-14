# Phase and baseline correction

Start with the complex acquisition whenever possible. ReNMR corrects supported digital filter delays, applies an exponential window, zero fills, Fourier transforms and estimates phase before subtracting a baseline. Open **Process** with **B** to inspect the result.

[![Applied signal checks, robust baseline, phase and direct FID](images/processing.png)](images/processing.png)

## Decide what needs correction

| Observation | First check |
| --- | --- |
| Peak tails point in opposite directions | Inspect phase with baseline correction off. |
| Peaks look right at one end and dispersive at the other | Set a pivot and adjust first-order phase. |
| A broad feature disappears after correction | Compare the uncorrected trace and reduce baseline flexibility. |
| Ripples repeat beside strong lines | Inspect the FID tail, filter delay and line broadening. |
| Negative peaks in an edited experiment | Check the [pulse sequence and polarity](signed.md) before changing phase. |
| All peaks have the same ppm offset | Check the [chemical shift reference](references.md). |

**Applied signal** summarizes the current result. A strong solvent can dominate peak S/N. Inspect weak signals locally even when this number is large. Review warnings help locate issues and cannot certify sample purity.

## Read the 1D peaks and signals

**Peaks** lists detected line positions. **Signals** groups positive ¹H lines into candidate multiplets. An individual line, the center of its group and a fitted shift can differ. A doublet can also be two separate singlets. Use the experimental trace and independent correlations to test a proposed assignment.

* ReNMR tests local maxima after a three-point triangular filter. Both height above background and prominence must reach six quiet-window standard deviations and 0.1% of the largest absolute excursion. A valley must drop by at least 3% of the local height. For a signed experiment such as DEPT-135 it applies these tests in both directions. The app keeps up to 500 strongest detections and reports the cutoff and original count.
* Areas come from the unfiltered, processed trace between the outer lines of each group with a margin of eight estimated full widths at half maximum per side. Valleys, nearby stronger lines and acquisition boundaries can shorten that margin. All groups expand together towards twenty widths only when every margin is clear and its additional area is small and positive. Changing one peak can therefore change several windows. Always check weak signals, especially beside a large peak.
* A weak pair flanking a much stronger ¹³C peak can reflect satellites, ringing or a second species. ReNMR retains the lines and labels them **Weak flank pair**. The automatic HSQC link excludes a flank only when the stronger line also falls in that search window. Two ordinary neighbors continue to share a window. The heuristic requires each offset to be 3–50 Hz when that member is screened, a relative offset ratio of 0.8–1.25, comparable flank heights within a factor of two and a parent at least 60 times higher.
* The teaching example uses the 2.280 ppm singlet as a 3 H reference because the ethyl triplet can overlap a second component. Verify the reference and peak boundaries before interpreting relative integrals. Additional lines, relaxation and baseline shape can all bias the result.

### Test the automatic measurements

Run `cargo run --locked --release -p renmr --example measurement_challenge -- 888193 160`. The [generator and scorer](../crates/renmr/examples/measurement_challenge.rs) use the same noisy trace for the automatic picker and a fixed 2% cutoff. Both use the same grouping and integration routine. Add `--detail` to inspect individual seeds.

Across 1,920 synthetic processed traces, the automatic picker matched 18,294 of 19,520 physical lines, including 2,178 of 2,240 negative lines. Neither noise-only set produced a pick. The fixed 2% cutoff matched 15,083 lines and 1,575 negative lines. A fraction of the maximum alone is particularly unreliable on pure noise.

The automatic method recovered 3,927 of 4,960 areas and 2,820 of 4,000 ratios within 10%. The isolated 3 H reference was specified for scoring. A missing or merged group still counts against recovery. All 640 ratios in the clear condition passed, compared with 160 of 800 in the overlap condition. In the latter, 1,407 of 1,432 observable maxima matched. Finding the maximum of an unresolved envelope does not determine the individual component areas. These synthetic checks isolate line measurement from acquisition, phasing and baseline errors.

## Return one step to Auto

Open **Process** and look for the **A inside a circular arrow**. Blue means you can restore that step. Gray means the automatic setting is already selected. Hover for the exact action. Review the changes, then choose **Apply changes** or **Discard**. **Apply all defaults** resets the entire processing chain immediately.

| Auto control | What changes |
| --- | --- |
| Automatic phase | Re-estimate both angles and clear their offsets. Keep the pivot. A real-only import cannot be phased. |
| Signed 2D spectrum | Enable signed reconstruction and estimate F2 and F1 together on supported raw quadrature data. Verify polarity. |
| Mixed signs | Use the experiment metadata to decide whether to preserve both signs. |
| Baseline correction | Enable correction and restore default flexibility. In 1D this also selects Robust. |
| Zero fill | Restore 2× zero filling. |
| Line broadening | Use the default exponential window of 0.15 Hz for ¹H, 1 Hz for ¹³C or 0 Hz additional broadening for 2D. |
| Automatic TMS reference | Clear the direct offset and run the TMS check for eligible ¹H data in CDCl₃. |
| Shift offset | Clear only the indicated axis offset. The TMS setting stays as selected. |

The Auto controls in the results table act immediately. They restore the 2% cross-peak threshold or return a manually selected integral reference to automatic selection at 1 H.

## Repair the phase

Open **Process** (B) on a complex 1D spectrum. The **Zoom** tool supports both navigation and manual phase adjustment. Start the drag in the direction you want. If you switched to **Pan** or **Integrate**, press Z first.

| Gesture on the spectrum | Result |
| --- | --- |
| Shift-click | Place the pivot, snapping to a nearby displayed peak |
| Left-drag vertically | Change zero order across the spectrum |
| Right-drag vertically or Shift + vertical left-drag | Change first order while holding the phase at the pivot fixed |
| Hold Alt or Option before dragging | Reduce the adjustment to one tenth of its usual rate |
| Drag horizontally with the left or right button | Zoom or pan, respectively |

Drag upward to increase the angle and downward to decrease it. The degree fields and sliders edit the same preview. For exact values, type in the fields.

1. Select an isolated line and choose **Use peak**, or Shift-click the spectrum. The pivot marks the frequency that stays fixed as first order changes.
2. Adjust zero order until the line has symmetric wings. Inspect a second line far from the pivot and adjust first order.
3. Compare the orange preview with the applied trace. Choose **Discard** to cancel, or **Apply changes** to recalculate from the input. The preview uses the current sampling grid.
4. With automatic phase enabled, the fields are adjustments to the estimate. With it disabled, edit the absolute angles. The report expresses the saved phase at the carrier.

[![A first-order phase adjustment shown in orange, pivoted at 4.208 ppm](images/pivot.png)](images/pivot.png)

A real-only spectrum has no measured quadrature channel for this correction. Reopen the original FID. Changing only 1D display broadening preserves the automatic phase estimate.

## Inspect a weak ³¹P or ¹⁹F acquisition

When ordinary phase estimation cannot identify usable lines, ReNMR tries progressively shorter, exponentially weighted views of the raw FID. Two or more well-separated broad lines must agree on phase and pass polarity and interference checks. This supplies a **constant** rotation only. No first-order ramp is extrapolated from the cluster. The filter delay, full recorded points and requested display window stay in force.

1. Open a raw acquisition and press **B**. Check the uncertainty notice, polarity and original line broadening. A decoupler channel in the metadata does not establish that decoupling was active. Verify the pulse sequence before interpreting splittings.
2. If a trial is offered, zoom to the broad lines, click **Try … Hz** and **Apply changes**. The button fills in the exponential window. The phase estimate uses the same input in both views. Applying processing will clear affected measurements and fits.
3. Inspect shoulders and narrow features. **Undo** restores the preceding analysis. **Restore … Hz** followed by **Apply changes** returns just the window to its default. **Auto** beside phase restores automatic phase separately.

[![Three picked lines and the original 0.15 Hz window in a weak phosphorus acquisition](images/weak-phosphorus.png)](images/weak-phosphorus.png)

[![Optional 4.36 Hz trial with the same constant phase and a visible restore control](images/weak-phosphorus-trial.png)](images/weak-phosphorus-trial.png)

The illustrated PSS mixture from [Sherstiuk et al., CORA data1275](https://doi.org/10.34810/data1275) is a proton-coupled ³¹P experiment acquired with `zg30`. The estimated phase is −82.0° at both settings. Peak S/N rises from 6.4 to 15.3, but one of three major maxima moves outside the matching tolerance. More visible peaks do not guarantee more accurate positions.

### Review separated fluorine multiplets

On an unsigned raw ¹⁹F sweep, several crowded multiplets can point to a phase slope that an isolated line cannot determine. The second check compares each group's central area with its complex wings and looks for a common phase ramp. It runs only with 3–12 strong groups spanning 5–10% of the sweep and an existing automatic phase estimate. The maximum phase discrepancy must fall below 0.12 radians, and the revised negative excursion must be less than half its original size. The first-order estimate can exceed one turn over the entire sweep.

[![Original constant phase on ¹⁹F of a PSS mixture. Some intense groups point down.](images/fluorine-before.png)](images/fluorine-before.png)

[![The same FID phased from several multiplets. A notice asks for an independent polarity check.](images/fluorine-after.png)](images/fluorine-after.png)

This ¹⁹F experiment from [Sherstiuk et al., CORA data1275](https://doi.org/10.34810/data1275) is `PSS_2DTE-c-C6F5-Pd`. Its negative excursion fell from 52.5% to 5.9% and its major peak matches increased from 6 to 25 of 27. For the free ligand, negative excursion fell from 45.0% to 0.37% while major matches fell from 4 to 3 of 8. Inspect the weak signals away from the strong groups. A smaller negative excursion alone cannot establish the correct phase.

To test a manual variation, switch off **Automatic phase**. The fields now hold the applied angles. Shift-click near a trusted peak, drag vertically to rotate the phase and check the distant groups. Use **Auto** beside phase to revert the draft, or **Undo** after applying. Manual and mixed-sign data bypass this automatic revision.

For a reproducible stress test, run `cargo run --release --locked -p renmr --example fluorine_phase -- 523641880 192`. It builds 19 families of synthetic time signals. Each trial reports the worst angular error across all injected transitions. Include missing estimates and unchanged trials when assessing overall coverage.

### Check against deposited spectra

The [panel downloader](../scripts/fetch-multinuclear.py) fetches 52 CC0 Bruker acquisitions, including palladium complexes and free phosphines, from [CORA data1275](https://doi.org/10.34810/data1275), [CORA data1278](https://doi.org/10.34810/data1278), Chemotion and [GRO.data](https://doi.org/10.25625/AQY3SI). It records the source IDs and archive members under `target/multinuclear/index.tsv`. Use Python 3 and `bsdtar` with RAR5 support for the GRO.data pair. Run these commands from the repository root.

```sh
python3 scripts/fetch-multinuclear.py
python3 scripts/fetch-multinuclear.py --verify
cargo run --release --locked -p renmr --example multinuclear > default.tsv
cargo run --release --locked -p renmr --example multinuclear -- --review-broadening > trial.tsv
```

The comparison freezes every prediction from raw inputs before opening any processed reference. It excludes two spacings-only experiments and one missing processed trace from absolute coverage. For each remaining experiment, compare **major_hit** and **major_total** at the same physical frequency relative to the transmitter. **major_display_hit** compares displayed ppm, which also depends on referencing. A reference maximum needs 20% of the highest positive reference intensity. Each match uses a distinct automatic pick within one coarser bin or 1 Hz, whichever is larger. The reference is a different processing of the same acquisition. The counts measure processing agreement. They do not identify compounds or establish concentrations.

## Preserve broad peaks

Select **Before correction** to see the input to the applied baseline step. Select **Removed curve** to see exactly what was subtracted on the same intensity scale. Both views follow the applied phase and grid, even while you edit settings. Toggle the active view off to return to the corrected trace alone.

If the removed curve follows a resonance, compare the wings and area with correction on and off. Start with **Robust**, which downweights peaks of either sign. Fewer smoothing intervals make the baseline less flexible. Try **AsLS** or **arPLS** for mostly positive spectra. The [methods guide](processing-research.md) explains the weighting and diagnostics.

## Subtract a recorded blank

Open the sample and blank as separate raw 1D acquisitions. Check the sampling grid, phase, scans and receiver gain. Choose the sample, then **Process → Subtract a recorded blank**. Set the scale and choose the blank.

The new trace starts from the complex sample FID minus the scaled blank FID, before the FFT. Compare the difference with the original at the same scale. If expected sample peaks also shrink or acquire dispersive tails, check the scale and phase before interpreting the difference.

!!! warning "Save a fit before reprocessing"
    Applying changes clears the affected integrals and fits. Reprocessing a shared experiment can clear fits elsewhere in the study. **Undo** restores the previous analysis.
