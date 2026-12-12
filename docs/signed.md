# Signed 2D spectra and DEPT

## Phase a paired 2D acquisition

New raw 2D imports start in magnitude mode. Magnitude is useful for locating signals but loses their sign. The example HSQC opens with an acquisition-specific phase setting.

1. Open **Process**. For States, States-TPPI or echo/antiecho pairs, select **Signed 2D spectrum**.
2. Choose **Estimate both phase axes** and **Apply changes**. Check the reported angles and warnings. The editable values now adjust the estimates.
3. Zoom into a known correlation. Examine both dimensions for dispersive lobes. **F2** is the direct axis and **F1** is the indirect axis. Verify polarity against a known signal.
4. If the estimate is uncertain, turn estimation off and enter absolute zero- and first-order phases for each axis. The pivots are at their carriers.

[![HSQC contours, cross-peak markers, F2 and F1 phase estimates, and the first FID](images/hsqc.png)](images/hsqc.png)

## Read the contours

Blue and red indicate opposite signs. The apex reports the picked value. The opposite column shows nearby intensity of the other sign. An opposite lobe can arise from phase error, overlap or truncation. Inspect the contour before interpreting an extra pick as a new correlation.

Check whether your pulse sequence encodes multiplicity. Positive and negative contours alone cannot establish CH, CH₂ or CH₃. A shared HSQC window can include more than one carbon candidate. Follow each nearby 1D line and inspect its offset.

## Keep negative DEPT peaks

For edited ¹³C data, verify **Mixed signs · DEPT / APT** under **Process**. The phase estimator allows opposing signs. **Robust** baseline correction protects both polarities. An overall 180° ambiguity remains.

In conventional [DEPT-135](https://nmr.chem.ucsb.edu/protocols/DEPT.html), CH₂ has opposite sign to CH and CH₃. Quaternary carbons can be absent. Check the pulse sequence and a known resonance before assigning multiplicity. ReNMR excludes missing edited-carbon signals from the missing-site penalty in structure screening.
