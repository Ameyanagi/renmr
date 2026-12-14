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

## Preserve broad peaks

Use **Show trace before baseline correction**. Compare the wings and area of a broad feature with correction on and off. Start with **Robust**, which downweights peaks of either sign. Fewer anchors make the baseline less flexible. Try **AsLS** or **arPLS** for mostly positive spectra. The [methods guide](processing-research.md) explains the weighting and diagnostics.

## Open a Varian array

Open a VNMR `.fid` directory containing `fid` and `procpar`. In **Experiments**, choose a step by its acquisition number and parameter value. Repeated settings stay separate. Each raw trace has its own processing settings, scan count when recorded, and export. Check the carrier and phase in each step. The ordinary overlay normalizes peak heights, so compare unscaled integrals or exported intensities for quantitative work.

The reader supports a single array of `d1`, `d2`, `d3`, `d4` or `pad` (seconds) or `dof` or `dof2` (Hz), with one complex FID per block. A delay is an instrument setting. Establish the reaction time from the experimental log. See the [VNMR command and parameter reference](https://www.agilent.com/cs/library/usermanuals/public/0199934600b.pdf). Multiple array variables, arrayed phase cycles and block-scale changes are unsupported. The library functions `import` and `open_all` return the series in acquisition order. Use `varian::read_all` for a raw pair of buffers.

Generate six synthetic acquisitions with `python3 scripts/sample-vnmr-array.py delay.fid`. The 1.25 ppm line decreases with delay, 3.75 ppm increases and 6.50 ppm stays constant in stored units. Steps three and four are independent acquisitions at the same 0.5 s delay.

## Subtract a recorded blank

Open the sample and blank as separate raw 1D acquisitions. Check the sampling grid, phase, scans and receiver gain. Choose the sample, then **Process → Subtract a recorded blank**. Set the scale and choose the blank.

The new trace starts from the complex sample FID minus the scaled blank FID, before the FFT. Compare the difference with the original at the same scale. If expected sample peaks also shrink or acquire dispersive tails, check the scale and phase before interpreting the difference.

!!! warning "Save a fit before reprocessing"
    Applying changes clears the affected integrals and fits. Reprocessing a shared experiment can clear fits elsewhere in the study. **Undo** restores the previous analysis.
