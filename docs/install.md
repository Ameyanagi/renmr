# Setup and builds

If you already have ReNMR, launch the desktop application or open the standalone **ReNMR.html** in a current browser and [try the bundled study](index.md).

## Development builds

[Open ReNMR Dev](https://ameyanagi.github.io/renmr/dev/){ .md-button .md-button--primary } [Download the offline web build](https://ameyanagi.github.io/renmr/dev/ReNMR-dev-web.zip){ .md-button }

The browser edition runs on your device. For offline use, extract the ZIP and open **ReNMR.html**. It includes the practice guide **ReNMR-DE.html**, licenses and the source revision. Check the [commit](https://ameyanagi.github.io/renmr/dev/COMMIT.txt) and [SHA-256 checksums](https://ameyanagi.github.io/renmr/dev/SHA256SUMS). The first 12 characters of the commit appear in the app title.

### Assign shifts and refine

1. Choose **Explore the example**. For your own 1D ¹H spectrum, check the phase and reference, then paste the structure under **Structure**.
2. Click **Assign shifts**, click the singlet near **2.280 ppm**, then click **C2** on the drawing. Repeat for the quartet near **4.208 ppm** and **C3**. Click the same signal and atom again to remove a label.
3. If the spin groups are uncertain, choose **Auto fit first** while assigning a fresh structure. This runs **Fit & assign** independently and keeps your labels. Check the proposed groups before applying your labels. Skip this step to start directly from the drawing.
4. Choose **Use as starts** to let those shifts move or **Fix assigned** to hold them at their measured centers. The padlocks in **Simulation** let you fix or release individual shifts and J values. Existing locks stay in effect until you release them.
5. Choose **Refine**. Check the other two sites and the red residual. **Manual → last fit** flags displaced shifts and weak line support. Click a comparison to inspect the signal. Several lines in this recording remain unexplained. The two fixed sites cannot independently confirm that the structure is correct.

With a partial set of movable shifts, the solver tries to place the remaining sites around those signals. It also tries the original structure predictions. Similar singlets can give the same spectrum with different labels. Review the labels after fitting.

**If two signals were grouped together**, zoom in and click between their picked lines. Choose **Signals → Edit multiplet → Split at … ppm** to split at the nearby valley. The original label is cleared. Release any lock copied from the old group, then assign the new signal. Keep a genuine multiplet together, even if its center falls between lines.

**Check the reference first.** If the sample record identifies an internal standard, press **R** and choose **My sample contains DSS** or **My sample contains TMS** when available. Review the selected line before choosing **Set reference**. This clears fits and pending starts. Undo restores the prior analysis. An isolated line near zero cannot establish the identity of a standard.

In this experimental build, saved studies keep your manual assignments. Reapply them after opening the study. Export the analysis report to keep fitted parameters and lock information. Keep your original data and check the result against independent measurements.

## Desktop

The commands here and in the methods pages require a full ReNMR source checkout with its Cargo workspace, scripts and fixtures. Use a current stable Rust toolchain. If you already have a checkout, start in its root and skip the first two commands. Cargo downloads dependencies on the first build.

```sh
git clone https://github.com/Ameyanagi/renmr.git
cd renmr
cargo run --locked --release --bin renmr
```

The app opens to a blank workspace when no paths are supplied (click **Explore the example** for the bundled ethyl acetoacetate study). To open an experiment directly, add a path after `--`.

```sh
cargo run --locked --release --bin renmr -- fixtures/bmse000944/nmr/set01/1H
```

On macOS, `scripts/package-macos.sh release` builds a locally signed `target/release/ReNMR.app`. This build is not notarized. The [ReShiki guide](reshiki.md) covers the integrated application.

## Browser

Install the WebAssembly target and use the project build script. Packaging requires Python 3. If the matching wasm-bindgen CLI is missing, follow the version-specific install command printed by the script and run it again.

```sh
rustup target add wasm32-unknown-unknown
scripts/build-web.sh
```

Open `web/pkg/ReNMR.html` locally. To load a vendor study, select its whole folder or ZIP so the browser has the parameter files as well as the binary data. In the browser, paste structures as text. Spin fitting, structure screening and mixture fitting run in a background Web Worker so the workspace stays responsive and **Cancel** interrupts immediately.

## Check the build

```sh
cargo test --workspace --locked --release
(cd fixtures && shasum -a 256 -c SHA256SUMS)
```

Release tests include the full five-experiment structure search. For analysis outside the GUI, see the [Rust library guide](library.md).
