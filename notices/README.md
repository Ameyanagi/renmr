# Third-party notices

The Fira Sans regular face bundled by Iced identifies The Mozilla Foundation and Telefonica S.A., 2012–2016, in its font metadata. The [OFL text](https://github.com/google/fonts/blob/main/ofl/firasans/OFL.txt) includes the upstream 2012–2015 notice as well.

Some crates omit license files from their Cargo archives. The [supplement inventory](rust/manifest.json) records the package versions, source URLs, revisions and SHA-256 digests. The inventory uses the format and applicable upstream license records from [ReShiki](https://github.com/Ameyanagi/ReShiki/tree/72abe3aad8f2678ffe5060b6863728ac91d36685/licenses/rust). Additional Lyon, objc2 and [clipboard-win](https://github.com/DoumanAsh/clipboard-win/blob/a71229f8eab05000491982a0e6b4b3e66b3e0c6c/LICENSE) revisions were checked against upstream texts. Each notice retains its original terms. The metadata and inventory arrangement follow the accompanying [ReShiki MIT license](ReShiki-MIT.txt).

The packaging scripts combine these supplements with notices shipped by dependencies and the demo attribution. Changing a dependency that lacks license files requires reviewing its version and upstream license text. The Cargo license check covers declared Rust package licenses. It does not audit embedded data or artwork.
