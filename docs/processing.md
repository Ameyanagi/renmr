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
* Areas come from the unfiltered, processed trace between the outer lines of each group with a margin of eight estimated full widths at half maximum per side. Valleys, nearby stronger lines and acquisition boundaries can shorten that margin. All groups expand together towards twenty widths only when every margin is clear and its additional area is small and positive. This shared margin rule applies when calculating the full set of automatic ranges. Always check weak signals, especially beside a large peak.
* A weak pair flanking a much stronger ¹³C peak can reflect satellites, ringing or a second species. ReNMR retains the lines and labels them **Weak flank pair**. The automatic HSQC link excludes a flank only when the stronger line also falls in that search window. Two ordinary neighbors continue to share a window. The heuristic requires each offset to be 3–50 Hz when that member is screened, a relative offset ratio of 0.8–1.25, comparable flank heights within a factor of two and a parent at least 60 times higher.
* The teaching example uses the 2.280 ppm singlet as a 3 H reference because the ethyl triplet can overlap a second component. Verify the reference and peak boundaries before interpreting relative integrals. Additional lines, relaxation and baseline shape can all bias the result.

### Edit the 1D peak list

1. Press **P** or choose **Pick**. Zoom first to separate nearby lines. A click snaps to the nearest qualifying extremum within four screen pixels. The click threshold is the automatic cutoff constrained to 3–10% of the strongest local extremum. Zoom in to isolate a much weaker neighbor. Its position is interpolated. **Height (%)** is the signed sample value relative to the largest absolute sample on the entire trace.
2. To add several lines, drag across a range at the minimum height. Start above zero for positive peaks or below zero for negative peaks such as a DEPT methylene. Check the signed threshold while dragging. Weak manual peaks can fall below the automatic cutoff. Inspect the local noise and baseline.
3. Select a row and press **Delete** or **Backspace** to remove that line. **Clear peaks** empties the list. **Reset to auto** replaces manual picks with the original automatic list. Use **Undo** to reverse an edit or reset. **Esc** returns to zoom.
4. Check **Signals** again. A line position can differ from its multiplet center. Adding or removing a peak can change grouping and the integration reference. The spectrum, custom integrals and fitted spin model stay intact. The study report distinguishes manual and automatic picks.

**Incomplete** means an automatic positive peak lies inside this signal’s integration range but is absent from **Peaks**. Its intensity still contributes to the measured area. ReNMR leaves the pattern and spacing unresolved. Inspect the raw trace before deciding whether to add the suggested line. It could be a shoulder or an artifact.

[![One doublet member was removed. Signal detail shows both maxima and offers to add the missing peak.](images/incomplete-picks.png)](images/incomplete-picks.png)

In this synthetic PGMEA example, select the incomplete row and choose **Add peak at 1.23326 ppm**. ReNMR regroups the current list and recovers the doublet at 1.22538 ppm. Other deleted peaks stay deleted. Undo restores the previous list and ranges. The check can only find omissions among the automatic detections, including candidates beyond the first 500. A full list needs a free slot before you add another peak.

**Weak** marks a manual line that the automatic height and prominence checks did not resolve after smoothing and background subtraction. ReNMR checks both signs before filtering possible ripples or limiting the list to 500 lines. Compare it with local noise and the tails of nearby peaks. Its measured area can be biased even when the apex is clear. ReNMR keeps the value in the report with a caution and skips that group when choosing an automatic reference. Inspect the picked coordinates at the precision supported by the digital grid. Numeric exports retain interpolated positions for reproducibility.

If the only line left is below the automatic cutoff, **Signals** and linked **Integrals** leave its ratio empty. A dash means no reference. Choose a suitable reference with a row's target icon. When you delete a custom reference, select another explicitly. **Undo** restores both the reference and its count.

[![One weak manual line remains. Its area is available and the ratio is blank until a reference is selected.](images/weak-reference.png)](images/weak-reference.png)

If you remove automatic lines, Peaks and Signals indicate how many listed detections were omitted. The notice identifies the strongest if it was removed. A threshold drag affects only the displayed ppm interval you dragged across. A partial pick list can still produce plausible ratios.

To practice, run `python3 scripts/sample-measurements.py target/measurements` with NumPy installed. Open `dynamic-range.dx` and zoom near 3.646 ppm. Click the small apex and compare against `dynamic-blank.dx` with identical background. Both include the large 3.48137 ppm line and two satellites. The added line has 0.055% of the family's total area. Use the paired PGMEA examples to see how line broadening and overlap merge transitions. The CSV files provide synthetic truth for checking your results.

### What changes after deleting a peak?

Local edits recalculate groups. ReNMR keeps the previous limits for an unchanged group if its center and picked lines are identical and its old window still fits between its neighbors. A new peak inside the window, a changed group or an overlap with a newly calculated range requires fresh limits. A change to a calibrated reference also clears the count. The status bar flags a change of automatic reference.

[![After deleting one doublet line, the status bar reports the automatic reference change and retained boundaries.](images/pick-stable-removed.png)](images/pick-stable-removed.png)

In this deliberately incomplete PGMEA peak list, deleting the 1.23326 ppm line changes the doublet and the automatic reference. The 2.03220 ppm singlet retains its 2.07497–1.98943 ppm window and area. The remaining line at 1.21751 ppm has a boundary warning. Its neighbor remains in the acquired trace even though it is missing from the edited peak list.

[![The singlet keeps its area. Auto ranges in the linked Integrals view recomputes all boundaries with a common rule.](images/pick-stable-area.png)](images/pick-stable-area.png)

Use **Integrals → Auto ranges** on the linked list to apply the same margin rule across the spectrum again. This matters when comparing ratios because retained and new bounds can have different margins. Custom integrals remain independent. **Reset to auto** in Peaks restores the automatic list and ranges.

### Inspect a weak peak on a sloping background

1. In the practice trace above, pick the weak line near 3.646 ppm. Open **Integrals**, choose **Start blank** and drag over 3.6561–3.6361 ppm. The measured area includes the rising background. Check how much the result changes with a straight line between the endpoints.
2. With exactly one picked line in the region, choose **Fit one line** beside its bounds. Purple marks the fitted profile and straight local baseline over the samples used for the fit. The estimate integrates the Lorentzian alone to both boundaries. It leaves the measured area, H count, reference and structure fit unchanged.
3. Move either boundary to clear the check. Repeating the fit on a badly clipped line should withhold the estimate. The report includes the last requested check, the fitted span, width and sensitivity to a shorter fit and a curved background. **Clear check** removes this comparison.

[![One measured area, its endpoint comparison and the fitted feature on the same synthetic trace.](images/local-line.png)](images/local-line.png)

Here the measured integral is 9.48 × 10⁻⁶ intensity × ppm. Joining the endpoints gives 2.52 × 10⁻⁶. Fitting a single isolated line gives 3.12 × 10⁻⁶, close to the 3.11 × 10⁻⁶ obtained by integrating the exact same range after subtracting the matching synthetic blank. This example has a known background.

[![Moving the right boundary onto a line wing leaves too little support for a one-line estimate.](images/local-line-cut.png)](images/local-line-cut.png)

Use the estimate only when an isolated Lorentzian is plausible. ReNMR checks the sampling, noise, shape, boundaries and stability of the estimate. An unresolved pair, a broad underlying peak or ringing can still pass. The alternative fits show sensitivity to assumptions. They provide no statistical error bounds or component identification.

### Undo and redo an analysis change

Hover over **Undo** or **Redo** to see the action and experiment. Use **⌘/Ctrl + Z** to undo and **⌘/Ctrl + Shift + Z** to redo. **Ctrl + Y** also redoes an edit. The bottom line names the change you just restored.

[![Undo a peak deletion and inspect the three edited lines. The other automatic detections are listed as omitted.](images/undo-peak.png)](images/undo-peak.png)

Try dragging a shared integral boundary, undoing the drag, then redoing it. The boundary, reference and warnings return together. Zoom, switching experiments and saving a report keep Redo available. A new applied edit or a new simulation start clears the redo branch.

[![Redo restores a boundary on an ethyl acetate quartet, including both edge warnings and the endpoint comparison.](images/redo-boundary.png)](images/redo-boundary.png)

The study shares one history. Undo can return to a different experiment. It holds up to 12 edits, or three if the study includes a 2D matrix. Adding spectra clears this history. Processing previews are temporary. Apply the change first to put it in the history.

### Compare areas before assigning a proton count

An uncalibrated area ratio can test a proposed model. If a window contains 5 modeled H and the reference contains 3, the expected ratio is 5 ÷ 3 = 1.67. Select that window in **Signals** to compare it with the observed ratio. **5 total** means several sites contribute to one measurement. This comparison leaves calibration unchanged. A missing or unsupported count on either side prevents the test.

[![An observed ratio of 1.99 against an expected 1.67 in a five-proton window of synthetic PGMEA.](images/model-ratio.png)](images/model-ratio.png)

Here the window contains an added impurity. The measured ratio exceeds the expected ratio by about 19%. A star marks discrepancies above 15%. Check both windows, baseline, overlap and relaxation. After calibration, the star compares relative H with model H. The software withholds the shortcut for a model-derived count when a CH₂ split remains unresolved or the coupling review needs attention.

[![The satellite inspector shows the pair spacing, midpoint and both areas relative to the parent.](images/satellite-window-areas.png)](images/satellite-window-areas.png)

For a proposed satellite pair, **high / low** orders the two windows by ppm. Each percentage divides the measured area by the parent window area. In this synthetic trace, tails and the baseline inflate both fractions. Use the numbers to inspect the windows. They cannot establish isotopic abundance.

### Inspect a possible ¹³C satellite of a proton multiplet

Select the **1.290 ppm** triplet in **Signals** on the unmodified [BMSE000944 recording](https://doi.org/10.13018/BMSE000944) (Jofre, Anderson and Markley). Click **High** or **Low** in Signal detail to inspect the weaker groups. Each repeats the approximately 7.15 Hz spacing. The two groups are 127.21 Hz apart and their midpoint is 0.89 Hz upfield of the parent. Another component could imitate this pattern.

[![Signals shows the parent triplet between two possible satellites, with spacing and measured areas at right.](images/triplet-review.png)](images/triplet-review.png)

ReNMR compares the measured profiles of both flanks with a scaled copy of an isolated doublet, triplet or quartet. It checks separations of 100–180 Hz and allows a small upfield offset. If the peak list misses both outer lines of a weak triplet or quartet, the sampled trace must still resolve them. The table keeps the pattern that was actually picked. A missing hint leaves the relationship open.

These labels leave the peak list, integration windows, reference and spin fit unchanged. Nearby tails and processing choices can strongly bias the two percentages. The recorded high- and low-ppm windows contain 0.23% and 1.25% of the parent area. Their 5.4-fold difference warrants checking the baseline, omitted lines and overlap. A twofold difference triggers this review cue. Zero or negative areas receive a separate warning. The percentages describe the current windows and cannot establish isotope abundance.

In **Assignments** the inspector repeats this evidence only if a single supported fitted site occupies the parent window and lies within one digital bin of its center. A pattern match can survive even if the measured areas are unreliable.


### Adjust integration ranges

Press **I** or open **Integrals**. For a ¹H experiment with grouped signals, the initial ranges follow **Signals**. Select the target icon on a row and supply the proton count only if you know it. With no count, 1.00 means one reference area. While linked, changing the reference or its count updates both tables. The reference stays at the chosen count by definition.

**Use model count** applies a hypothesis to the reference and returns you to Signals. Reopen Integrals to see the linked scale. The report records the origin of the count, including for a custom copy. Changing the structure, replacing the fit or clearing the analysis returns model-derived counts to area ratios. Confirm the count again against the new result. Reprocessing checks that the same lines remain under a manual reference after accounting for any shift offset. A changed group or an area change above 15% from the original calibration clears the count. An independently entered count survives a change of structure. Undo restores the previous fit and measurement state.

* **Resize.** Drag a green edge. The first boundary edit creates a custom set and leaves the previous signal areas available for comparison. The detail shows the two boundaries, picked lines and the integral over that interval. The colored strip marks the whole range.
* **Split.** Choose **Split** and click within a range, or Shift-click while integrating. Move the shared edge to test the division. The two signed areas still add to the original integral. A graphical split cannot establish the individual contributions of overlapping compounds. **Signal at shared edge** flags a boundary more than six estimated noise standard deviations from the line between the two outer ends and at least 10% of the smaller side’s maximum deviation. Inspect the trace on both sides. A quiet boundary cannot rule out overlap.
* **Read the edge warnings.** An amber edge is above six estimated noise standard deviations and at least 10% of the absolute peak height in the interval, or meets the shared-edge check above. Check for a clipped line or a sloping baseline. An ≈ sign marks an area requiring review. The measured area and normalization stay unchanged.
* **Check the baseline.** In Integral region, **Compare endpoint baseline** draws the straight line between the interpolated endpoints in the spectrum and the detail view. Compare the signed area above this line with the area relative to zero. If the sign changes, zoom in and move the ends onto clear baseline. A peak tail or noise at either end can bias the comparison. Only the original areas are used for calibration, since the endpoint estimates can change when a range is split. The report records both values for custom regions.
* **Draw.** Choose **Start blank** to replace the linked set with an empty custom list, then drag across each signal. Delete a selected row to remove it. The first drawn region is the reference until you select another. Negative areas keep their sign. Scaling uses the absolute reference area. Splitting the reference, changing the peaks it contains or changing its integrated area by more than 15% since calibration clears its count. Several small edits count toward the same limit, even if you send the areas back to Signals in between.
* **Compare and restore.** Custom ranges appear only on **Integrals**. Choose **Apply to Signals** on the Integrals toolbar when each signal has one positive range containing its original picked lines. This updates measured areas and counts without refitting. Changing the peak list rebuilds the signal bounds. **Reset to Signals** discards a custom list. **Auto ranges** recalculates applied bounds and returns to area ratios. **Undo** restores the previous state.

[![After moving the boundary on the middle singlet, Apply to Signals is available above the table.](images/apply-areas.png)](images/apply-areas.png)

Hover over the grey **Apply to Signals** control for the reason it is unavailable. In this example the quartet has been split into two intervals. The user can still measure or export the separate intervals. Undo the split to apply one area per signal.

[![A split quartet stays separate from the Signals table. The tooltip explains why.](images/split-areas.png)](images/split-areas.png)

The report includes numerical bounds and distinguishes custom measurements from signal areas. All areas use straight-line interpolation between processed samples and trapezoidal integration at the exact boundaries. Sloping baselines and unpicked lines can contribute. Check the baseline, especially when tracing a weak peak next to a solvent resonance.

The check runs even with the line hidden. For peaks above six noise standard deviations, a sign reversal always merits review. A change greater than 15% is also flagged when the mean endpoint intensity exceeds three noise standard deviations in magnitude. Both are screening rules. A line through two noisy endpoints can be misleading, especially for a weak signal beside a large one.

[![A shared edge on the side of a quartet line carries an amber marker on both integral rows.](images/flank-cut.png)](images/flank-cut.png)

With this synthetic ethyl acetate quartet, moving the cut from a valley to a flank changes the two relative integrals from 1.00 and 1.00 to 1.07 and 0.93. The total stays near 2 H. The two halves belong to the same proton environment.

[![An endpoint line crosses a weak peak when the right boundary reaches the adjacent peak.](images/endpoint-on-tail.png)](images/endpoint-on-tail.png)

Here the endpoint line crosses the weak peak near 3.646 ppm. Moving the right boundary away from the strong neighbor changes the estimate substantially. Check the tails of adjacent lines before using this integral as a reference.

### Check for truncation ripples

A recording can end while a strong line is still oscillating. Its [truncation sidelobes](https://pmc.ncbi.nlm.nih.gov/articles/PMC5776146/) can look like regularly spaced weak peaks. In **Process**, inspect the end of the FID. Compare **2×** and **4×** zero fill to see how the sampled line shape changes. A denser frequency grid adds no acquisition time. The 1D controls also offer 1× and 8×.

When a complex 1D trace has both the original FID and at least 2× integer zero fill, ReNMR checks for a coherent signal at the parent frequency near the end of the recording. It predicts ripple spacing as 1/T in Hz, using the duration T in seconds after digital filter delay removal. A matching line must also follow the local complex oscillation over three periods, including the phase and amplitude expected from its parent. A low **Mismatch** means little unexplained complex RMS relative to the modeled ripple. It gives no probability of a chemical assignment.

Review **Ripples** if the tab appears. Suspected lines go there before the 500-line limit in **Peaks**. Inspect a row and choose **Keep** if a real resonance may overlap the ripple. This restores the line to the list and recomputes the groups. **Undo** restores the previous measurements. The trace stays unchanged. The study report includes each candidate, its parent and the review decision. A processed-only import lacks this check. Dense, evenly spaced signals can leave no clear parent and no warning.

### Test the automatic measurements

Run `cargo run --locked --release -p renmr --example measurement_challenge -- 888193 160`. The [generator and scorer](../crates/renmr/examples/measurement_challenge.rs) use the same noisy trace for the automatic picker and a fixed 2% cutoff. Both use the same grouping and integration routine. Add `--detail` to inspect individual seeds.

Across 1,920 synthetic processed traces, the automatic picker matched 18,294 of 19,520 physical lines, including 2,178 of 2,240 negative lines. Neither noise-only set produced a pick. The fixed 2% cutoff matched 15,083 lines and 1,575 negative lines. A fraction of the maximum alone is particularly unreliable on pure noise.

The automatic method recovered 3,927 of 4,960 areas and 2,820 of 4,000 ratios within 10%. The isolated 3 H reference was specified for scoring. A missing or merged group still counts against recovery. All 640 ratios in the clear condition passed, compared with 160 of 800 in the overlap condition. In the latter, 1,407 of 1,432 observable maxima matched. Finding the maximum of an unresolved envelope does not determine the individual component areas. These synthetic checks isolate line measurement from acquisition, phasing and baseline errors.

Run `cargo run --locked --release -p renmr --example ringing_challenge -- 1298953 324` to check ripple review separately. The [generator](../crates/renmr/examples/ringing_challenge.rs) uses known phase and counts one distinct maximum of the same sign within 0.28/T of each component. Across 2,268 synthetic acquisitions the picker missed 831 of 9,396 components before review. The check flagged 0 of the 8,565 matched maxima and 221,890 of 292,265 other maxima. The latter include unresolved lines and noise. An earlier run (seed 573359, 216 per class) flagged a match where a weak line coincided with a strong ripple. Always inspect weak signals before interpreting them.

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

The Auto controls in the results table act immediately. They restore the 2% cross-peak threshold or return signal integrals to area ratios with an automatically chosen reference. An automatic area of 1.00 has no assigned proton count.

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

## Preserve broad peaks

Select **Before correction** to see the input to the applied baseline step. Select **Removed curve** to see exactly what was subtracted on the same intensity scale. Both views follow the applied phase and grid, even while you edit settings. Toggle the active view off to return to the corrected trace alone.

If the removed curve follows a resonance, compare the wings and area with correction on and off. Start with **Robust**, which downweights peaks of either sign. Fewer smoothing intervals make the baseline less flexible. Try **AsLS** or **arPLS** for mostly positive spectra. The [methods guide](processing-research.md) explains the weighting and diagnostics.

## Subtract a recorded blank

Open the sample and blank as separate raw 1D acquisitions. Check the sampling grid, phase, scans and receiver gain. Choose the sample, then **Process → Subtract a recorded blank**. Set the scale and choose the blank.

The new trace starts from the complex sample FID minus the scaled blank FID, before the FFT. Compare the difference with the original at the same scale. If expected sample peaks also shrink or acquire dispersive tails, check the scale and phase before interpreting the difference.

!!! warning "Save a fit before reprocessing"
    Applying changes clears the affected integrals and fits. Reprocessing a shared experiment can clear fits elsewhere in the study. **Undo** restores the previous analysis.
