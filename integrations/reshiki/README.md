# ReNMR inside ReShiki

This opt-in patch adds a **ReNMR** button to ReShiki’s native command bar and **Open ReNMR** to the command palette. All ReNMR interfaces use ReShiki’s Rust model crate for molecular drawings. The integrated app uses the host checkout’s copy of the crate. Cargo fetches the pinned revision for standalone and browser builds.

## Copy a molecule into standalone ReNMR

1. In ReShiki, double-click an atom to select the whole molecule. Use **Copy** (⌘C or Ctrl+C). Copying only part of the drawing transfers that fragment.
2. In desktop ReNMR, open the spectrum and choose **Structure → Paste** or press ⌘V or Ctrl+V outside a text field. Native paste prefers the drawing data, including atom IDs and available geometry.
3. To revise the structure, edit it in ReShiki and copy it again. The standalone app receives a snapshot each time. If you want to move between the editor and the spectrum in one window, use the integrated build below.

For the browser, use **Copy as → SMILES** or **MOL** in ReShiki. Paste the text over the workspace. If the browser blocks the **Paste** button, use ⌘V or Ctrl+V. Pasting a SMILES string into the structure entry field leaves it available to edit before choosing **Use structure**.

## Build a separate macOS application

With a sibling ReShiki checkout, Rust, the ReShiki native build prerequisites and Python 3.11 or later, run `scripts/build-reshiki-macos.sh` from the ReNMR root. An alternate ReShiki path can be passed as the first argument. The optional second argument selects a host commit. The script archives the same revision as the Cargo dependency by default (`590f0618d`), applies the patch in a temporary directory and builds `target/release/ReShiki-NMR.app`. Neither source edits nor lockfile changes are made in the original ReShiki checkout. This application has a separate bundle identifier and leaves file associations to the regular editor. It uses a local ad hoc signature and omits the optional xTB engine.

## Apply to a development checkout

Use sibling directories named `ReShiki` and `renmr`. The patch targets ReShiki 0.17.1 at `590f0618d`. Run these commands from the ReShiki checkout with its usual Rust toolchain and native build prerequisites.

```sh
git apply --check ../renmr/integrations/reshiki/renmr.patch
git apply ../renmr/integrations/reshiki/renmr.patch
cargo test -p reshiki --bin reshiki --features renmr app::renmr::
cargo run -p reshiki --bin reshiki --features renmr
```

The first Cargo command updates ReShiki's lockfile for the local dependency. Cargo needs the sibling directory to resolve that path even with the feature disabled. To remove the integration, run `git apply -R ../renmr/integrations/reshiki/renmr.patch` and run Cargo again to refresh the lockfile.

## Use

1. Select an atom in one molecule, or leave the selection empty if there is only one molecule. Start with a blank drawing to try the bundled example.
2. Click **ReNMR** at the top right of the drawing window. Alternatively, press **⌘K** on macOS or **Ctrl+K** on Windows or Linux, type **Open ReNMR** and press Enter.
3. Drop an experiment into the workspace or open files or a folder. In the **Structure** inspector, hover over an atom or click a site label to follow its assignment in the spectrum.
4. Choose **Edit drawing** to return to ReShiki. Make your changes, then click **ReNMR** again. The spectra stay open. A changed molecule clears fits for the previous structure. Use **⌘Z** or **Ctrl+Z** in ReNMR to restore the previous analysis while keeping your drawing edits.

ReShiki transfers the complete selected molecule using its NMR selection rules, including the 128-atom limit. The snapshot preserves drawing atom IDs. A blank or unchanged drawing leaves the current analysis intact, including any local candidate or restored assignment. Changes in ReNMR stay in the analysis workspace.

The **Structure** inspector uses ReShiki’s scene and SVG rendering code with its default JACS / ACS style for bonds and atom labels, including the example molecule. ReNMR positions the preview and draws the interactive site annotations. Custom drawing styles and unrelated page objects stay in the editor.

All drawing tabs share one in-memory workspace. Save reports before quitting. The integration is available in the native app only.
