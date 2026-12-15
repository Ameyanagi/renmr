//! Native ReShiki Copy publishes the drawing itself as UTF-8 JSON. Preserve
//! that document (including atom IDs and geometry) ahead of text exports.
use clipboard_rs::{Clipboard, ClipboardContext};

const FORMATS: &[&str] = &[
    "dev.reshiki.drawing",
    "application/x-reshiki-drawing+json",
    "dev.moruno.drawing",
    "com.mdli.molfile",
    "chemical/x-mdl-molfile",
    "MDLCT",
    "org.opensmiles.smiles",
    "chemical/x-daylight-smiles",
    "SMILES",
];

fn preferred(available: &[String]) -> Option<&'static str> {
    FORMATS
        .iter()
        .copied()
        .find(|kind| available.iter().any(|s| s == kind))
}

fn decode(kind: &str, mut bytes: Vec<u8>) -> Result<String, String> {
    // Windows MDLCT encodes a byte count before each MOL line, including
    // blank lines. ReShiki's chemical/x-mdl-molfile is ordinary text.
    if kind == "MDLCT" {
        let mut remaining = bytes.as_slice();
        let mut mol = Vec::new();
        while let Some((&len, rest)) = remaining.split_first() {
            let (line, tail) = rest
                .split_at_checked(len as usize)
                .ok_or("Truncated clipboard MOL line")?;
            mol.extend_from_slice(line);
            mol.push(b'\n');
            if line == b"M  END" {
                break;
            }
            remaining = tail;
        }
        bytes = mol;
    }
    // Registered Windows formats may have trailing NUL padding.
    while bytes.last() == Some(&0) {
        bytes.pop();
    }
    String::from_utf8(bytes).map_err(|_| format!("Clipboard {kind} is not UTF-8"))
}

/// Called from an Iced task only when the user requests a paste. The shared
/// structure parser handles chemistry and validates the selected document.
pub async fn paste() -> Result<String, String> {
    let clipboard = ClipboardContext::new().map_err(|e| format!("Cannot open clipboard: {e}"))?;
    let formats = clipboard
        .available_formats()
        .map_err(|e| format!("Cannot inspect clipboard: {e}"))?;
    let text = if let Some(kind) = preferred(&formats) {
        let bytes = clipboard
            .get_buffer(kind)
            .map_err(|e| format!("Cannot read clipboard {kind}: {e}"))?;
        decode(kind, bytes)?
    } else {
        clipboard
            .get_text()
            .map_err(|_| "Copy a ReShiki drawing, MOL or SMILES first")?
    };
    if text.trim().is_empty() {
        return Err("Copy a ReShiki drawing, MOL or SMILES first".into());
    }
    Ok(text)
}

pub async fn copy(text: String) -> Result<(), String> {
    let clipboard = ClipboardContext::new().map_err(|e| format!("Cannot open clipboard: {e}"))?;
    clipboard
        .set_text(text)
        .map_err(|e| format!("Cannot copy to clipboard: {e}"))
}

pub async fn paste_text() -> Result<String, String> {
    let clipboard = ClipboardContext::new().map_err(|e| format!("Cannot open clipboard: {e}"))?;
    let text = clipboard
        .get_text()
        .map_err(|_| "Copy SI NMR text to the clipboard first.")?;
    if text.trim().is_empty() {
        return Err("Clipboard is empty. Copy SI NMR text first.".into());
    }
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_copy_preserves_drawing_identity() {
        let json = r#"{"atoms":[{"id":42,"element":"C"},{"id":8,"element":"O"}],"bonds":[{"a":42,"b":8,"order":1}]}"#;
        for native in ["dev.reshiki.drawing", "application/x-reshiki-drawing+json"] {
            let offered = [
                "SMILES",
                "public.utf8-plain-text",
                "com.mdli.molfile",
                native,
            ]
            .map(String::from);
            let kind = preferred(&offered).unwrap();
            assert_eq!(kind, native);
            let text = decode(kind, format!("{json}\0\0").into_bytes()).unwrap();
            assert_eq!(text, json);
            let molecule = renmr::structure::parse(&text).unwrap();
            assert_eq!(molecule.atoms[0].id, 42);
            assert_eq!(molecule.atoms[1].id, 8);
        }
    }

    #[test]
    fn mdlct_preserves_blank_lines_and_stops_before_padding() {
        let mut bytes = Vec::new();
        for line in [
            "",
            "ReNMR",
            "",
            "  1  0  0  0  0  0            999 V2000",
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0",
            "M  END",
        ] {
            bytes.push(line.len() as u8);
            bytes.extend_from_slice(line.as_bytes());
        }
        bytes.extend([0, 0]);
        let text = decode("MDLCT", bytes).unwrap();
        assert!(text.starts_with("\nReNMR\n\n"));
        assert!(text.ends_with("M  END\n"));
        assert_eq!(renmr::structure::parse(&text).unwrap().atoms.len(), 1);
        assert!(decode("MDLCT", vec![4, b'A']).is_err());
    }

    #[test]
    fn text_exports_and_plain_text_fallback() {
        let offered = ["chemical/x-daylight-smiles", "chemical/x-mdl-molfile"].map(String::from);
        assert_eq!(preferred(&offered), Some("chemical/x-mdl-molfile"));
        assert_eq!(preferred(&offered[..1]), Some("chemical/x-daylight-smiles"));
        assert_eq!(preferred(&["public.utf8-plain-text".into()]), None);
        assert_eq!(decode("SMILES", b"CCO\0".to_vec()).unwrap(), "CCO");
        assert!(decode("dev.reshiki.drawing", vec![255]).is_err());
    }
}
