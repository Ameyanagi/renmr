# Contributing to ReNMR

Open pull requests against `main`. Explain the change and how you tested it.
Use a descriptive PR title so readers can understand it in the release notes.

## Testing

Use stable Rust and run the relevant tests from the repository root.

```sh
cargo test --locked --release -p renmr
cargo test --locked --release -p renmr-desktop
```

The first command tests the Rust library. The second tests the GUI. For browser
changes, also build the WebAssembly app and try the affected workflow. See
[Builds and checks](README.md#builds-and-checks) for setup and workspace checks.

After `scripts/build-web.sh`, check the offline app with software rendering.
The check verifies that the bundled study draws its trace, axis values,
signal centers and magnified multiplet. Use `--screenshot workspace.png`
to keep a capture, or `--executable PATH` to select an existing browser.

```sh
uv run --no-project --with playwright==1.65.3 python -m playwright install --only-shell chromium
uv run --no-project --with playwright==1.65.3 --with Pillow==13.0.0 python scripts/check-web.py
```

For a numerical fix, add a regression test with a known result, units and a
justified tolerance. For a visible change, compare the same input at the same
scale before and after.

## Data and privacy

Issues and pull requests are public. Prefer an existing [fixture](fixtures/README.md)
or a small synthetic example. Check acquisition headers, paths, structures and
screenshots for sensitive details. Only include data with clear redistribution
terms. Document the source, license and modifications in the fixture index and
update [SHA256SUMS](fixtures/SHA256SUMS) when adding or changing data.

## Licensing

Submit original contributions under both [MIT](LICENSE-MIT) and
[Apache-2.0](LICENSE-APACHE) so recipients can choose either license
(`MIT OR Apache-2.0`). Check that you have the right to do so.

Third-party code and data retain their own terms. List the source, version,
license and any modifications in the PR. Preserve required attribution and
[notices](notices/README.md). Check both boxes in the PR description even
when you add no third-party material.

## Project checks

Run the same packaging and workflow tests as CI with Python 3.11 or later.

```sh
uv run --no-project --python 3.12 --with pyyaml python -m unittest discover -s scripts/tests
scripts/build-docs.sh
```

The Pages job builds documentation on pull requests and publishes from main. Nightly builds use the same test and packaging jobs as tagged releases and keep artifacts for seven days. They skip days without a recent commit. A manual **Nightly builds** or **Release builds** run on a branch produces a verified development build without publishing a GitHub release.

## Development builds

Select a successful [Nightly builds](https://github.com/Ameyanagi/renmr/actions/workflows/nightly.yml) run on `main` and download **verified-release** for all five ZIPs and their SHA-256 manifest. Each development archive contains `COMMIT.txt` with the full Git revision and `ReNMR-DE.html` with the offline exercise. Extract a development application into its own folder.

For a local macOS development build from a clean checkout on Apple silicon, use Python 3.11 or newer for packaging.

```sh
export RENMR_DEV_REVISION="$(git rev-parse HEAD)"
scripts/package-macos.sh release
uv run --no-project --python 3.12 python scripts/package-release.py macos-arm64 --dev "$RENMR_DEV_REVISION"
```

Use `macos-x86_64` on Intel. Unset `RENMR_DEV_REVISION` before building a versioned release.

## Preparing a prerelease

1. Match the workspace version in `Cargo.toml` with a release note such as `.github/release-notes/v0.1.0.md`. Refresh the lockfile and test the staged sources.
2. Run **Release builds** manually for a rehearsal. Check each archive, both licenses, notices and SHA-256 manifest.
3. For a reviewed version, push its matching `vX.Y.Z` tag. This triggers the full checks and packages. Only the tag job can create a GitHub Release. It uploads all five archives and the manifest to a draft before marking it as a public prerelease.

See the [shared build workflow](.github/workflows/nightly.yml) for the platform matrix, the [release workflow](.github/workflows/release.yml) for tag publication and the [Pages configuration](mkdocs.yml) for the published guides.
