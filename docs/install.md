# Setup and builds

If you already have ReNMR, launch the desktop application or open the standalone **ReNMR.html** in a current browser and [try the bundled study](index.md). This documentation site does not run the analysis.

## Development builds

Look for **ReNMR Dev** on the [downloads page](https://github.com/Ameyanagi/renmr/releases). The 12 characters after `dev-` in each filename identify the source commit. The same revision appears in the window title and Help panel. The analysis report and `COMMIT.txt` include the full commit ID. Extract the archive in its own folder to keep other installations intact.

Start the application for your platform, or open **ReNMR.html** in the Web package. The separate [ReNMR-DE.html](ReNMR-DE.html) works offline and includes a practice spectrum for automatic assignment. Development snapshots are experimental. Keep your original data and check assignments against the spectrum.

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
