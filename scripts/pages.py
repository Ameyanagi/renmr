"""Build the site from the guides and canonical workspace documentation."""
from importlib.metadata import distribution
from pathlib import Path
import re

from mkdocs.structure.files import File

ROOT = Path(__file__).resolve().parents[1]


def on_files(files, config):
    readme = (ROOT / "README.md").read_text()

    def add(name, text):
        files.append(File.generated(config, name, content=text))

    for name in ("LICENSE-MIT", "LICENSE-APACHE"):
        add(name + ".txt", (ROOT / name).read_text())

    notices = []
    for pkg in ("mkdocs", "mkdocs-material"):
        dist = distribution(pkg)
        license_path = next(f for f in dist.files if ".dist-info/" in str(f)
                            and f.name.lower().startswith("license"))
        notices.append(f"{pkg} {dist.version}\n{license_path.read_text()}")
    add("site-notices.txt", "\n".join(notices))

    notes = sorted((ROOT / ".github/release-notes").glob("v*.md"),
                   key=lambda f: tuple(map(int, f.stem[1:].split("."))), reverse=True)
    releases = ["# Releases", "[Browse all downloads on GitHub](https://github.com/Ameyanagi/renmr/releases){ .md-button .md-button--primary }",
                "Choose the prerelease that matches your operating system. Extract the ZIP before launching the application.",
                "## Development snapshots",
                "Choose **ReNMR Dev** for automatic multiplet assignment and the [interactive fitting guide](ReNMR-DE.html). "
                "See [development builds](install.md#development-builds) to identify the source revision and try the practice spectrum."]
    for note in notes:
        releases.append(re.sub(r"^#", "##", note.read_text(), flags=re.MULTILINE))
    releases += ["## Verify a download",
                 "Download SHA256SUMS beside your ZIP. Compare the line for your archive with the digest from one of these commands. Replace FILE.zip with the downloaded filename.",
                 "```sh\n# macOS\nshasum -a 256 FILE.zip\n# Linux\nsha256sum FILE.zip\n```",
                 "```powershell\nGet-FileHash -Algorithm SHA256 FILE.zip\n```"]
    add("releases.md", "\n\n".join(releases))
    add("reshiki.md", (ROOT / "integrations/reshiki/README.md").read_text())
    keyboard = readme.split("### Keyboard controls\n", 1)[1].split("\n## ", 1)[0]
    add("shortcuts.md", "# Keyboard shortcuts\n" + keyboard)
    formats = readme.split("## Data readers\n", 1)[1].split("\n## ", 1)[0]
    add("formats.md", """# Open a recording

Drop an experiment folder or ZIP onto ReNMR, or choose **Open**. Keep vendor parameter files next to their binary data. The desktop can find companion files beside a selected FID. In a browser select the entire folder or ZIP. If you opened the example, importing your own data replaces it.

Use a complex acquisition for phase correction. A processed real trace is useful for checking peak positions and comparing a vendor result.

## Supported formats
""" + formats)
    library = readme.split("## Library use\n", 1)[1].split("\n## ", 1)[0]
    add("library.md", """# Use the Rust library

The `renmr` crate provides data readers, processing and fitting independently of Iced. Run this example from the root of a full workspace checkout with the bundled Bruker data.
""" + library + """
## Inspect the result

Call `process::quality(&spectrum)` for 1D quality measurements and warnings. Check the residual and missing sites before accepting a candidate. Use `spin::simulate_fid` for a complex time-domain control. See [spin equations](spin.md) and [processing research](processing-research.md).

Build local API documentation with `cargo doc --locked -p renmr --no-deps --open`.
""")


def on_page_markdown(markdown, page, config, files):
    # Keep source links relative in the repository and absolute on Pages.
    def source(match):
        label, path = match.groups()
        if not (ROOT / path).is_file():
            raise ValueError(f"Broken source link in {page.file.src_uri}: {path}")
        return f"[{label}]({config.repo_url}/blob/main/{path})"

    return re.sub(r"\[([^\]]+)\]\(\.\./([^)]+)\)", source, markdown)
