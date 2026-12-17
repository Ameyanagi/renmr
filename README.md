# ReNMR

[Documentation](https://ameyanagi.github.io/renmr/) · [Releases](https://github.com/Ameyanagi/renmr/releases) · [Contributing](CONTRIBUTING.md) · [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE)

ReNMR is a local NMR workspace for small-molecule solution experiments. The [Rust library](crates/renmr/src/lib.rs) handles acquisition data, processing, spin simulation and structure tests. The [Iced 0.14 workspace](crates/desktop/src/lib.rs) runs as a standalone desktop application, a WebAssembly build and an optional [native ReShiki integration](integrations/reshiki/README.md). The GUI depends on the pinned ReShiki Rust model crate for molecular layout and drawing. It needs no installed editor, account or external prediction service.

## Try it

**Development build** · Choose **ReNMR Dev** in [GitHub Releases](https://github.com/Ameyanagi/renmr/releases) for the latest published development snapshot. Open the [interactive fitting tutorial](https://ameyanagi.github.io/renmr/ReNMR-DE.html) or the bundled `ReNMR-DE.html`, download its five-spin practice spectrum, and try **Fit & assign** with `ClC(Br)CCCl`. Both the practice data and tutorial work offline.

For a prebuilt application, see [downloads and verification](https://ameyanagi.github.io/renmr/releases.html). To build from source, use a current stable Rust toolchain. Run the following from the repository root.

```sh
cargo run --locked --release --bin renmr
```

ReNMR starts on a blank workspace ready for your files or folders. Click **Explore the example** (or **Open → Explore example (BMRB 000944)**) to load the bundled structure and three Bruker acquisitions for ethyl acetoacetate (BMRB bmse000944), or use **Open → New blank workspace** to clear back to a blank screen at any time. Choose **Fit & assign → Residuals**. Select the line at 1.959 ppm, follow the HSQC link, then follow the nearby ¹³C line at 21.226 ppm. Neither a cross-peak nor a fit establishes identity. The drawing contains only the keto form. The extra lines near 1.96, 4.98 and 12.12 ppm could come from a minor enol form.

1. **Open recorded data.** Drop a file, folder or ZIP, use **Open**, or pass paths on the command line. If you opened the example, importing your own data replaces it. Dropping eligible 1D ¹H data starts a fit when you select the trace. With a drawing, inspect the proposed assignments. Without one, **Simulation** shows [provisional spin groups](docs/fitting.md) and unresolved signals. Use folders or ZIP for acquisitions with identical filenames. ReNMR starts from saved data. Acquisition and instrument control stay on the spectrometer.
2. **Check processing.** Open **Process** to see the direct FID (first trace in 2D), digital filter delay, line broadening, FFT length and phase. The lower strip reports applied settings. The [processing guide](docs/processing-research.md) explains the quality checks. For 1D data, compare **Robust** Whittaker smoothing with **AsLS**, **arPLS** or the uncorrected trace. Fewer anchors can protect broad signals. With complex data, Shift-click the spectrum or choose **Use peak** to set the pivot. On complex 1D spectra, drag vertically with the left button for zero order or with the right button for first order. Shift-drag also adjusts first order. Hold Option/Alt for finer control, or enter degrees in the fields. Choose **Apply changes** to reprocess the input. **Undo** restores the previous analysis, including its assignments and regions. For DEPT and APT check **Mixed signs** and verify polarity on a known peak. Review any **Assumed TMS** in CDCl₃ or **Assumed DSS** in D₂O. Check the [reference evidence](docs/references.md) and choose **Remove assumed reference** if the assignment is doubtful.
3. **Subtract a blank when appropriate.** Open a matched pair of raw 1D acquisitions, select the sample, then choose **Process → Subtract a recorded blank**. Confirm phase, receiver gain, scan count and calibration, enter the scale and choose the blank. A new experiment contains the complex difference before processing. Try the [synthetic example](fixtures/subtraction). Scale 1 removes the 6.5 ppm background and leaves 1.5 and 3.25 ppm intact.
4. **Inspect, integrate & qNMR purity.** Drag to zoom, right-drag to pan and double-click to reset. Press **P** to pick peaks. **Signals** gives area ratios until you set a reference count. The teaching example uses 3 H. Press **I** to [edit 1D integration ranges](docs/processing.md#adjust-integration-ranges) or drag 2D cross-peak volume boxes (or click **Auto-box picks** in the **Volumes** sheet). On 2D contour maps, click the **F2** / **F1** margin chips to switch between linked external 1D spectra and internal max projections. A split shares one boundary between the two integrals. Click **qNMR** in the 1D sheet bar to calculate internal-standard **purity (% w/w)**, **molar ratio**, and **NMR reaction yield %** with curated standard presets (TMB, DMSO₂, maleic acid, 1,4-DNB, benzyl benzoate, TCNB, PhCF₃, Ph₃PO), automatic structure molar mass, multi-signal averaging, **GUM uncertainty propagation ($k = 2$)**, and **relaxation-delay guards** ($d_1 + \text{AQ}$ from Bruker `acqus` / Varian `procpar` vs. $T_1$ and flip angle). Routine ¹³C areas (without inverse-gated `zgig`) and magnitude 2D volumes may be nonquantitative.
5. **Test a structure.** Before fitting, include only same-sample experiments in **Experiments**. Changing this selection clears current structure fits. Use **Structure → Paste** for a native ReShiki drawing, MDL V2000 or V3000 MOL (including coordination/dative bonds and `ATTACH=ALL` haptic multi-center bonds), or supported SMILES. In ReShiki, double-click an atom to select the molecule and copy it. For the browser, choose **Copy as → SMILES** or **MOL** and paste the text. Generate or refresh geometry in ReShiki before copying for geometry-based couplings. For 1D ¹H, [assign shifts by clicking signals and atoms](docs/fitting.md#start-a-fit-by-clicking-the-structure). Choose **Use as starts** or **Fix assigned**. In **Simulation**, edit shifts, couplings and linewidth. Lock individual shifts or J values before refinement. Use **Fit & assign** for a fresh automatic fit. Compare **Overlay** and **Offset** at the same chemical shift and gain, then inspect the residual. **Edit model** splits or rejoins a proton pair and adds or removes couplings. A refit on the same trace offers **Restore previous fit** when the residual changes appreciably. Reset clears draft values. The fitted overlay only changes on success. Review the full residual and the residual within ±20 Hz of supported sites. Overlapping windows count once. A local mismatch can still reflect overlapping species, phase or line shape.
6. **Check related evidence & ¹³C multiplicity typing.** The active spectrum is always included. Avoid counting raw and vendor-processed copies twice. For HSQC inspection, proton tolerance is 0.015 ppm. Carbon tolerance is one indirect bin clamped to 0.15–0.70 ppm. Competing carbon lines stay available. Suspected axial sidelobes remain inspectable, but do not generate tentative site links. This visual heuristic is separate from structural scoring. Linked **DEPT-135**, **DEPT-90**, **DEPT-45**, **DEPTQ-135**, **APT**, and **HSQC** (standard or multiplicity-edited) spectra automatically classify ¹³C peaks (`C`, `CH`, `CH₂`, `CH₃`), preserve unresolved ambiguities (`CH/CH₃`, `C/CH₂`, `CHn`), flag inverted polarity with one-click ±180° inversion, support manual per-peak overrides and experiment-role assignment, and feed unambiguous multiplicities into **Journal SI text** and the **Analysis report**.
7. **Compare alternatives.** In **Compare…**, enter one SMILES per field or choose **Formula** and try `C6H10O3`. Supplied structures on a ¹H trace receive separate whole-trace fits at the same reference. Lower fit loss and higher peak support are preferred. Every candidate can be wrong.
8. **Save & export.** Use **Export → Save study (.renmr)…** to save open experiments, raw acquisitions, processing settings, manual peaks, clicked assignments, integrals, signal tags, multiplet overrides, custom signal grouping, zoom views and linked structure into a single versioned `.renmr` archive, and reopen it via **Open** or drag-and-drop. Active spin fits, simulation drafts and formula search rankings are not saved in v1—export the UTF-8 **Analysis report** before closing to archive fitted parameters, residuals, comparisons and warnings. Use **Export → Publication figure…** to export 1D and 2D figures as vector **SVG**, vector **PDF**, or high-DPI **PNG** with physical journal dimensions, zoomed multiplet insets, and embedded ReShiki structures. Use **Export → Spectrum JCAMP-DX (.jdx)…** to write processed 1D spectra in IUPAC JCAMP-DX 5.00 format (HZ abscissa + `.SHIFT REFERENCE`, real XYDATA or complex NTUPLES), **Export → NMReDATA (.nmredata.sdf)…** to export an NMReDATA v2.0 record (V2000 MOL block, mandatory assignments with Level 0/1 interchangeable labels, 1D/2D peak lists with `Spectrum_Location=none`, ¹³C attached-H counts, and couplings), or **Export → Spectrum CSV…** for the full trace with simulation and signed residual when fitted, or a 2D matrix with direct ppm across columns.

### Keyboard controls

| Action | Keys |
| --- | --- |
| Show help / return | ? / Esc |
| Zoom / pan / full / previous view | Z / H / F / comma |
| Gain | [ and ] or Option/Alt + scroll |
| Integrate / signals / peaks | I / J / K or P |
| Structure / process / reference | A / B / R |
| Previous / next row | ↑ / ↓ |
| With Command on macOS or Ctrl elsewhere | O files, Shift+O folder, V paste, Enter fit, Z undo, B inspector, S report |

The [Mnova manual](https://mestrelab.com/wp-content/uploads/2021/09/mnova-2024-05-24-mnova-2.pdf#page=93), [NMRium toolbar](https://docs.nmrium.org/general/basic_toolbar/) and [assignment guide](https://docs.nmrium.org/help/assignment/) informed the interaction design. Their bindings differ. ReNMR uses R for referencing and A for the structure inspector.

## Mixtures and local references

Use **Simulation → Fit mixture…** to fit multiple quantum reference profiles to one ¹H spectrum. Inspect the offset view and the signed residual before interpreting the fitted scales. See [the synthetic suite, scoring and custom library format](docs/validation.md).

**Reference → Open reference file…** reads local [nmrshiftdb2 spectra](docs/shiftdb.md) and [impurity peak tables](docs/fulmer.md). The [alignment guide](docs/references.md) explains solvent suggestions and manual correction. These optional data have their own licenses and are excluded from the builds.

## Data readers

| Family | Time domain | Frequency domain and limits |
| --- | --- | --- |
| Bruker | 1D `fid`, 2D `ser`, `acqus` and `acqu2s`. Supports QF, TPPI, States, States-TPPI and echo/antiecho | Real `1r` and tiled `2rr` with processing parameters. Uses explicit GRPDLY or documented [DSPFVS/DECIM pairs](https://nietlispach.bioc.cam.ac.uk/sites/default/files/cambridge_cs_embo2019.pdf#page=22) for firmware 10–13 and 20 |
| Varian / Agilent VNMR | `fid` with `procpar`, big-endian int16, int32 and float32, selected 1D and 2D phase cycles | No processed VNMR, arbitrary arrays or block-specific correction. Verify the carrier against the acquisition |
| JEOL Delta | JDF 1.x complex 1D, tiled 2D QF and recognized `hsqc_dec_en.jxp` echo/antiecho | Filter delay is estimated from complete stage metadata for untrimmed direct FIDs. Unsupported quadrature and listed axes are rejected. No processed JDF |
| Magritek Spinsolve | 1D `data.1d` or `fid.1d` with `acqu.par` | Prospa 1D spectra and vendor semicolon CSV. Synthetic tests |
| JCAMP-DX | Complex 1D real/imaginary FID pages including compressed data | Selected 1D XYDATA and NTUPLES |
| NMRPipe | Uniform 1D and 2D quadrature data | Fully transformed 1D and 2D with real indirect axis. No partial transforms |
| UCSF / Sparky | — | Tiled real 1D and 2D. Synthetic tests |
| NMRium (`.nmrium`) | Plain JSON or zipped `.nmrium` with 1D FIDs or bundled vendor files | 1D processed spectra, 2D `rr` planes, embedded V2000/V3000 structures, and 1D integral/multiplet ranges |

For a Varian 1D array of one delay or decoupler offset (or any set of matching-nucleus 1D spectra), open **Experiments** to select individual traces, switch by nucleus group, or choose **Stack all** to compare traces in **Overlay**, **Vertical Stack**, or **Staggered** array view with **Normalized** or **Same scale** amplitude scaling. Use **Process → Apply to compared / all spectra** to propagate compatible phase, baseline, line broadening and edited shift settings across matching 1D spectra in one undoable batch (preserving individual shifts unless edited and adapting safely between raw and vendor-processed data). Each step keeps the recorded setting, including repeats.

Support is specific to these layouts. No 3D or higher-dimensional analysis, NUS reconstruction, or universal vendor compatibility is claimed. The file import budget is 512 MiB per selected native path or unpacked ZIP. A browser selection shares one 512 MiB budget. Processing and zero filling require additional RAM.

Raw 2D defaults to magnitude, which discards editing signs. **Process → Signed 2D** is available for paired States, States-TPPI and echo/antiecho data. Choose **Estimate both phase axes** for automatic direct and indirect phase estimates. Editable angles then adjust each estimate. With estimation off, enter absolute angles. Both pivots are at the respective carriers. Verify polarity on a known correlation. The bundled Bruker HSQC gives its four main correlations with direct zero-order phase −90° and the other angles at zero. This setting is specific to that acquisition. Imported real frequency-domain planes retain signed intensities.

## Interpretation and limits

- Shift estimates are broad empirical priors for ¹H and proton-decoupled ¹³C. Attached protons are pooled by parent, except that neutral sp³ CH₂ carbons inside diastereotopic 5–8 membered saturated rings (or 4–8 membered single-face haptic rings) split automatically into individual 1H sites with geminal coupling, and symmetry-equivalent uncoupled spin systems share one copy-weighted spin network. Most long-range couplings are omitted. With explicit 3D H–C–C–H geometries, the model averages applicable Karplus estimates over equivalent pairs and supplied conformer weights under fast exchange. Otherwise it uses empirical estimates. ReNMR does not generate conformers internally.
- The spin simulator diagonalizes the full isotropic spin-½ Hamiltonian for each connected component, including second-order mixing. Only the initial peak search uses first-order templates. Oversized models return an error instead of dropping interactions. See [model limits, references and validation](docs/spin.md). The multistart fitter refines shifts, couplings, a common linewidth (with optional shared pseudo-Voigt mixing), and—in whole-structure ¹H assignment—effective group widths with a robust loss and prior penalties. This is deterministic optimization. The prior widths, site support, residual and ranking gaps are not posterior probabilities. See [iterative full spin analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC7750297/) and [conformer-based simulation](https://pmc.ncbi.nlm.nih.gov/articles/PMC5698732/) for background.
- Peak screening uses one-to-one matches to picked ¹H and ¹³C centers and checks COSY, HSQC and HMBC correlations against possible bond paths. The provisional reference is excluded from peak screening. Suspected solvent coincidences and unexplained peaks stay visible. Weak extra proton groups below half the weakest matched group's summed line height are flagged for review as possible minor components. This approximation depends on comparable linewidths. The entire measured trace remains in the residual.
- A peak score gap below 0.05 or a fit loss gap below 0.02 flags a close ranking. Missing expected signals, strong surplus signals near predictions, weak evidence or a poor fit can flag a mismatch even for a single hypothesis. These are heuristics without independent calibration. The formula generator covers neutral C/H/N/O structures with carbon, up to nine heavy atoms and one ring. It caps enumeration at 20,000 graphs and retains up to 100 candidates. It does not establish stability, stereochemistry or identity. Generated candidates are screened by peaks before individual refinement.
- The native app runs work through an executor. Synchronous calculations in the browser can stall the interface on large datasets. The native ReShiki adapter transfers a snapshot on opening the workspace. Assignment edits remain local to ReNMR.

## Library use

```rust
use renmr::{case, open, process, spin};
use std::path::Path;

fn main() -> renmr::Result<()> {
    let raw = open(Path::new("fixtures/bmse000944/nmr/set01/1H/fid"))?;
    let spectrum = process::process(&raw, &Default::default())?;
    let alternatives = ["CCOC(=O)CC(C)=O", "COC"];
    let scored = case::rank(&alternatives, &[&spectrum])?;
    let fits = spin::compare(&alternatives, &spectrum)?;
    println!("{} checked, {} fitted", scored.examined, fits.candidates.len());
    Ok(())
}
```

Use `open_all` to retain every experiment and individual reader errors. Use `import` for named byte buffers or `read` for one acquisition. Axes are direct first with descending ppm. The direct dimension varies fastest. Raw quadrature pairs alternate rows. Tests never supply the deposited assignment file to the fitter.

## Builds and checks

- Run `scripts/build-docs.sh` with [uv](https://docs.astral.sh/uv/) to generate and check the GitHub Pages site in `target/pages/`. The build uses the guides in `docs/`, the ReShiki guide and selected sections of this README. The [Pages workflow](.github/workflows/pages.yml) publishes the site after documentation changes land on `main`. It also supports manual deployment.

- On macOS, `scripts/package-macos.sh release` builds an ad hoc signed `target/release/ReNMR.app` for the current machine. It is not notarized.
- For the browser, install the target with `rustup target add wasm32-unknown-unknown` and run `scripts/build-web.sh`. The script prints the exact install command if the matching wasm-bindgen CLI is missing. Open the self-contained `web/pkg/ReNMR.html` locally, or serve the contents of `web/` over HTTP. Packaging uses Python 3.
- Run `scripts/build-reshiki-macos.sh` to package the combined native app from a sibling ReShiki checkout. The [integration guide](integrations/reshiki/README.md) also covers applying the patch directly and using **Open ReNMR** from the command palette.
- `cargo run --locked --release -p renmr --example benchmark` reports the median of five warm library runs for the bundled proton and HSQC acquisitions, structure fit and formula search.
- `cargo run --locked --release --example capture` renders the public example and its fit into `target/workspace.png` and `target/assignment.png`.

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --locked --release
cargo deny --locked check licenses
(cd fixtures && shasum -a 256 -c SHA256SUMS)
```

Release tests include enumeration over 16,788 structures for the five-experiment Bruker sample. The [fixture index](fixtures/README.md) records acquisition details, expected signals, ambiguity checks, licensing and provenance. These data are regression cases, not an independent validation cohort.

## Licensing and source discrepancies

Original ReNMR code is available under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE). The [license allowlist](deny.toml) checks declared Cargo licenses. Packaging includes dependency notices, the [Fira Sans font license](notices/FiraSans-OFL.txt) and attribution for the bundled CC0 example. Review notices, assets and data separately when redistributing. Readers and analysis routines are implemented in this repository. Ferric and Mnova are not linked or bundled.

- [Ferric b91148c](https://github.com/debsahu/ferric/tree/b91148c1fded3d35fe51b0897b87a3ea18e7699b) describes JCAMP support. Its tested 1D JCAMP entry point rejected both raw complex fixtures. ReNMR tests raw and processed data separately.
- The [VNMR reference table and deposited conversion settings](fixtures/varian/README.md) disagree with the raw header type and acquisition-derived carriers respectively. The reader uses int32 from status 0x45 and the procpar-derived centers, with a warning to verify calibration.
- In the target ReShiki revision, the comment above `duplicate` also describes inserting a source document. The implementation delegates insertion to `append`. The adapter follows the implemented selection behavior and preserves source IDs.
