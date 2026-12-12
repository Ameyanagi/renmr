"""Assemble the offline walkthrough using unedited PNGs from the capture example."""
from pathlib import Path
import base64
import json
import csv
import subprocess

root = Path(__file__).resolve().parents[1]
reviews = root / "target/reviews"
output = root / "target/release/ReNMR-workflow.html"
frames = []
def step(group, title, caption, frame, folder="round-11"):
    path = reviews / folder / f"{frame:02}.png"
    frames.append([group, title, caption, "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode()])

step("Process", "Open a saved recording", "The real Bruker sample opens with a processed ¹H trace, relative integrals and the ReShiki structure. Check the assumed reference before interpreting small shifts.", 1)
step("Process", "Check the time and frequency domains", "Press B. The input FID contains 16,384 complex samples. The applied strip shows a 67.98-point filter delay, 0.15 Hz window, 32,768-point FFT, automatic phase and baseline correction.", 2)
step("Process", "Inspect the start of the FID", "First 512 points reveals the filter transient. The shaded interval marks the discarded whole samples. The raw data remain intact.", 3)
step("Process", "Change a default", "Set line broadening to 1 Hz and press Enter. The top trace is recalculated from the recording. The bottom strip reports the applied window and whether automatic phase changed.", 4)
step("Process", "Undo processing", "Undo returns to the earlier spectrum and settings. Compare the window and phase readouts with the initial processing screen.", 5)
step("Process", "Check baseline correction", "Reduce the baseline target from 48 to 24 median anchors and apply. The strip confirms 24. Undo returns to 48 before the fit. The report records active settings and omits undone edits.", 6)
step("Process", "Verify the reference", "Press R. Check the proposed TMS assignment. Remove the assumed reference or select a known line and set its chemical shift.",7)
step("Blank", "Start with the synthetic control", "The sample contains two target lines and a known background at 6.500 ppm. Both recordings were generated on the same grid, with matching phase and unit scale.",1,"blank11")
step("Blank", "Choose the blank explicitly", "Select Process → Subtract a recorded blank. For this matched test, choose 02 Blank with scale 1. No automatic blank is selected.",2,"blank11")
step("Blank", "Check the difference against the original", "The black difference trace retains 1.500 and 3.250 ppm. Only the violet original has the 6.500 ppm line. The overlay uses the same scale. The difference inherits the sample phase and reference.",3,"blank11")
step("Blank", "Recover the starting state", "Undo removes the derived experiment and restores all three peaks. The subtraction panel stays open for another scale choice.",4,"blank11")
step("Simulation","Inspect the spin system","Choose Simulation. Each site has a shift and nucleus count. The pair table gives J in Hz. The linewidth is the full width at half maximum.",8)
step("Simulation","Edit the starting values","Change C1–C3 from 7.016 to 7.200 Hz. This is one starting point in the multistart search. Fit spectrum optimizes the entire measured trace. Reset clears the draft. The plotted model updates after fitting.",9)
step("Fit","Fit and check the structure","Fit spectrum yields a provisional model. Compare the 16.4% full-trace residual with 13.1% in the fitted windows. These quantify mismatch, not identification confidence.",10)
step("Fit","Read the parameter changes","Return to Simulation. The 7.200 Hz start refined to 7.145 Hz. The shift and linewidth arrows also describe the last completed fit.",26)
step("Fit","Separate the traces","Choose Offset to place the fitted trace below the measured spectrum. Only the vertical position changes. Both traces use the same scale.",27)
step("Fit","Inspect the quartet","Zoom to 4.208 ppm. The blue four-line fit misses smaller peaks near 4.195 and 4.180 ppm. These peaks are also visible in the residual.",28)
step("Fit","Adjust the offset","Move the slider to change separation without changing the ppm alignment, gain, or fitted values.",29)
step("Fit","Check peak alignment","Choose Overlay. The fitted peaks now coincide with the dominant quartet. The mismatches around it remain visible in the residual.",30)
step("Fit","Check relative H counts","Open Signals with J. Check observed areas against the proposed model. A discrepancy over 15% is marked for review. Check overlap, relaxation and the integration reference before assigning a cause.",8,"round-12")
step("Trials","Change one assumption at a time","Start from the four-site fit. Split C3 only and keep the original coupling to C1 for both protons. The previous trace is still displayed until you fit.",3,"trials")
step("Trials","Fit the split alone","The two shifts move toward one another. The full-trace residual is still 16.4% at the precision shown. This spectrum gives little reason to prefer the split from this start.",5,"trials")
step("Trials","Undo the split","Check that the original sites, 7.145 Hz J and full residual have returned before the next experiment.",6,"trials")
step("Trials","Add one trial interaction","Keep C3 pooled. Add only C2–C4, starting at 2 Hz. Treat this as a sensitivity test for unexplained peak shape.",8,"trials")
step("Trials","Fit the added coupling alone","The trial coupling reaches 0.383 Hz and the common width decreases to 0.889 Hz. The full residual falls to 13.6%. An improved fit can reflect a change in line shape. It cannot establish a coupling by itself.",10,"trials")
step("Trials","Restore the common starting point","Undo returns to the original 16.4% fit. The following combined trial begins from that same result.",11,"trials")
step("Model","Test a different spin model","Open Simulation → Edit model. This example deliberately tests an alternative explanation for the leftover intensity. An editable model is a hypothesis.",10,"round-12")
step("Model","Give the protons independent shifts","Split the C3 proton pair. C3a and C3b share a parent. The proposed geminal coupling starts at −12 Hz. The displayed fit is still the previous result.",11,"round-12")
step("Model","Try a missing coupling","In Edit model choose From C2. The available partners exclude existing pairs. A new coupling starts at 2 Hz and can be edited.",13,"round-12")
step("Model","Review the proposed system","Add C2–C4 and check all four couplings. This deliberately more complex model is a test, not a claim that the sample has this coupling.",14,"round-12")
step("Model","Spot a worse fit","Fit spectrum. The full relative residual rises from 16.4% to 18.6%. The fitted blue trace creates extra lines absent from the experiment. The added flexibility did not improve this result.",15,"round-12")
step("Model","Recheck the quartet area","The two fitted shifts straddle the measured center. They fall in one integration window, so the table still compares 2.35 measured H with 2 model H. Both area warnings remain visible after the split.",16,"round-12")
step("Model","Trace C3b to its parent","Select the C3b row. The two sites share carbon C3. Their large local residuals are a reason to revisit the hypothesis.",17,"round-12")
step("Model","Inspect fitted parameters","The two C3 shifts and their independent couplings are now visible. A fitted number alone is insufficient evidence of a physical interaction.",18,"round-12")
step("Model","Recover the previous result","Restore previous fit returns the four-site model, the earlier J and the 16.4% residual. After restoration, the exported CSV matched the original fit byte for byte across all 32,768 data rows.",19,"round-12")
step("Residuals","Triage residuals","Open Residuals. Four lines outside the fitted sites remain. Three closer lines may reflect overlap or line shape. Reference and solvent candidates are reported separately.",11)
step("Residuals","Inspect a surplus line","Choose 1.959 ppm. The measured signal is absent from the simulation. A nearby HSQC cross-peak is evidence to inspect, not proof of a specific tautomer.",12)
step("HSQC","Follow the correlation","The selected HSQC coordinate is 1.9677 / 21.2078 ppm. Compare it with the nearby 1D lines. This sequence is displayed signed without assigning multiplicity from polarity.",13)
step("HSQC","Inspect the ¹³C spectrum","Follow 21.226 ppm. The table and trace locate the independent carbon measurement. The signed offset uses unrounded HSQC minus 1D positions.",14)
step("HSQC","Check the full carbon range","F restores the full spectrum. Possible CDCl₃ at 77.063 ppm is a reference check. ReNMR has not silently moved the carbon spectrum.",15)
step("HSQC","Inspect nearby picks","Select the C3 correlation at 4.215 / 61.365 ppm. Its detail links to the weaker, opposite-sign peak nearby.",16)
step("HSQC","Check a possible sidelobe","Zoom to 4.215 / 64.169 ppm. The stronger nearby feature remains available. The weaker peak stays visible but does not generate an assignment.",17)
step("HSQC","Compare the two carbon candidates","Select the 1.298 / 14.247 correlation. The weaker carbon is closer in shift. Height and proximity alone cannot resolve the ambiguity.",18)
step("HSQC","Keep an ambiguous result open","Follow the 14.105 ppm candidate. The neighboring 14.286 line remains visible. Neither carbon receives an unqualified assignment.",19)
step("Export", "Confirm the settings behind the fit", "Reopen Process. The active strip confirms 48 anchors after undoing the earlier baseline change. Reprocessing clears the fit and integrals. Undo restores them.",24)
step("Export", "Try phase correction without committing it", "Drag the phase slider. The amber preview uses the displayed pivot. Compare it to the applied spectrum, then apply or leave the panel to discard the preview.", 25)
step("Export","Save the analysis","Return to ¹H and open Export. Spectrum CSV provides numerical data. The native analysis report saved during this check is also embedded at the end of this page.",21)
step("Export","Check the shortcuts","Press ? to see shortcuts. The small panel leaves the measured spectrum visible while you look up a command.",22)
template = (root / "docs/workflow.template.html").read_text()
report = (output.parent / "ReNMR-study-12.txt").read_text()
import html
page = template.replace("/*FRAMES*/[]", json.dumps(frames,ensure_ascii=False))
ab = subprocess.check_output(["cargo","run","--locked","--release","--quiet","-p","renmr","--example","ab_check"],cwd=root,text=True)
page = page.replace("/*AB*/[]",json.dumps(json.loads(ab),separators=(",",":")))
with (output.parent / "ReNMR-fitted.csv").open() as f:
    rows = csv.reader(f)
    assert next(rows) == ["ppm","measured","simulated","residual"]
    trace = [list(map(float,r)) for r in rows]
assert len(trace) == 32768 and all(y-fit == res for _,y,fit,res in trace)
assert (output.parent / "ReNMR-fitted.csv").read_bytes() == (output.parent / "ReNMR-restored.csv").read_bytes()
regions = [
    ("4.208 ppm · Quartet",4.208,0.075,"The fitted quartet misses smaller lines near 4.195 and 4.180 ppm. Check for overlapping signals before changing phase or linewidth."),
    ("1.290 ppm · Triplet",1.29,0.060,"The triplet includes a weak extra line. The automatic integration reference now favors the isolated 2.280 ppm singlet."),
    ("2.280 ppm · Singlet",2.28,0.04,"The center aligns closely. Compare the flanks of the measured and fitted lines."),
    ("3.457 ppm · Singlet",3.457,0.04,"Check the common linewidth against the width of this singlet."),
    ("1.959 ppm · Unassigned",1.959,0.04,"The fitted trace is flat here. The corresponding HSQC peak at 1.968 / 21.208 ppm is a reason to investigate another component."),
    ("4.982 ppm · Unassigned",4.982,0.04,"A second unassigned line has an HSQC partner near 89.6 ppm in the carbon dimension."),
]
page=page.replace("/*TRACE*/[]",json.dumps([[name,note,[r for r in trace if abs(r[0]-c)<span]] for name,c,span,note in regions],ensure_ascii=False))
page = page.replace("</main>", '<details class="details"><summary>Read the exported study report with linked HSQC and carbon evidence</summary><pre style="white-space:pre-wrap;overflow-wrap:anywhere;font-size:11px">'+html.escape(report)+'</pre></details></main>')
output.write_text(page)
print(output, len(frames), "captures")
