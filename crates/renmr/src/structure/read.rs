//! Only the drawing and geometry fields used by the independent library.
use super::*;
use serde::Deserialize;

#[derive(Deserialize)]
struct Drawing {
    atoms: Vec<Vertex>,
    bonds: Vec<Edge>,
    #[serde(default)]
    abbreviations: Vec<Abbrev>,
    #[serde(default)]
    models: Vec<Model>,
}

#[derive(Deserialize)]
struct Abbrev {
    label: String,
    #[serde(default)]
    reverse_label: String,
    anchor: u64,
    exit: Option<u64>,
    #[serde(default)]
    members: Vec<u64>,
}

#[derive(Deserialize)]
struct Vertex {
    id: u64,
    element: String,
    position: Option<Position>,
    #[serde(default)]
    centroid: Vec<u64>,
    attachment: Option<String>,
    charge: Option<i8>,
    isotope: Option<u32>,
    explicit_h: Option<usize>,
    no_implicit: Option<bool>,
    map_num: Option<u32>,
    aromatic: Option<bool>,
    stereo: Option<Winding>,
    radical_electrons: Option<u8>,
}

#[derive(Deserialize)]
struct Position {
    x: f64,
    y: f64,
}
#[derive(Deserialize)]
struct Winding {
    winding: String,
    neighbors: Vec<u64>,
}

#[derive(Deserialize)]
struct Edge {
    a: u64,
    b: u64,
    order: u8,
    stereo: Option<String>,
    stereo_atoms: Option<Vec<u64>>,
    display: Option<String>,
    #[serde(default)]
    projection: bool,
}

#[derive(Deserialize)]
struct Model {
    atoms: Vec<Placed>,
    generated: Option<Generated>,
    #[serde(default)]
    hydrogens: Vec<Hydrogen>,
    #[serde(default)]
    coordination_guess: bool,
    #[serde(default)]
    drawing_seeds: Vec<bool>,
}
#[derive(Deserialize)]
struct Generated {
    sources: Vec<Option<u64>>,
    elements: Vec<String>,
    bonds: Vec<[usize; 2]>,
}
#[derive(Deserialize)]
struct Placed {
    id: u64,
    xyz: Point3,
}
#[derive(Deserialize)]
struct Hydrogen {
    parent: u64,
    xyz: Point3,
}

pub(super) fn reshiki(text: &str) -> Result<Molecule> {
    let drawing: Drawing =
        serde_json::from_str(text).map_err(|e| format!("Invalid ReShiki drawing: {e}"))?;
    let mut m = Molecule::default();
    let mut indices = BTreeMap::new();
    let mut multi_centers: BTreeMap<u64, (Vec<u64>, [f64; 2])> = BTreeMap::new();
    let mut fixed = vec![];
    for a in drawing.atoms {
        if indices.contains_key(&a.id) || multi_centers.contains_key(&a.id) {
            return Err("Duplicate ReShiki atom ID".into());
        }
        if a.attachment.as_deref() == Some("variable") {
            return Err("Variable attachment points have ambiguous connectivity".into());
        }
        if a.element == "*" {
            if a.attachment.as_deref() == Some("multi_center") && !a.centroid.is_empty() {
                let xy = a.position.map_or([0.; 2], |p| [p.x, p.y]);
                multi_centers.insert(a.id, (a.centroid, xy));
                continue;
            }
            return Err("Unsupported atom *".into());
        }
        if a.radical_electrons.unwrap_or(0) != 0 {
            return Err("Radicals are outside the prediction model".into());
        }
        indices.insert(a.id, m.atoms.len());
        let explicit = a.explicit_h.unwrap_or_default();
        fixed.push(a.no_implicit.unwrap_or(false) || explicit > 0);
        let (stereo, stereo_neighbors) = a
            .stereo
            .map(|s| (s.winding, s.neighbors))
            .unwrap_or_default();
        m.atoms.push(Atom {
            id: a.id,
            element: a.element,
            xy: a.position.map_or([0.; 2], |p| [p.x, p.y]),
            hydrogens: explicit,
            aromatic: a.aromatic.unwrap_or_default(),
            charge: a.charge.unwrap_or_default(),
            isotope: a.isotope.unwrap_or_default(),
            map_num: a.map_num.unwrap_or_default(),
            stereo,
            stereo_neighbors,
        });
    }
    let mut bonded_mc = HashSet::new();
    for edge in drawing.bonds {
        if edge.order == 0 {
            continue;
        } // noncovalent interaction
        let a_mc = multi_centers.get(&edge.a);
        let b_mc = multi_centers.get(&edge.b);
        if a_mc.is_some() || b_mc.is_some() {
            if a_mc.is_some() && b_mc.is_some() {
                return Err("Cannot connect two multi-center attachment points directly".into());
            }
            let (anchor, (member_ids, xy), other_id, from_anchor) = match (a_mc, b_mc) {
                (Some(mc), None) => (edge.a, mc, edge.b, true),
                (None, Some(mc)) => (edge.b, mc, edge.a, false),
                _ => unreachable!(),
            };
            let endpoint = *indices
                .get(&other_id)
                .ok_or("Missing ReShiki bond endpoint")?;
            let members = member_ids
                .iter()
                .map(|id| {
                    indices
                        .get(id)
                        .copied()
                        .ok_or_else(|| "Missing ReShiki multi-center member".to_string())
                })
                .collect::<Result<Vec<_>>>()?;
            if members.is_empty() {
                return Err("Empty ReShiki multi-center attachment".into());
            }
            bonded_mc.insert(anchor);
            m.attachments.push(Attachment {
                anchor,
                endpoint: Some(endpoint),
                members,
                order: edge.order,
                display: edge.display.filter(|s| s != "plain").unwrap_or_default(),
                projection: edge.projection,
                from_anchor,
                xy: *xy,
            });
            continue;
        }
        m.bonds.push(Bond {
            a: *indices
                .get(&edge.a)
                .ok_or("Missing ReShiki bond endpoint")?,
            b: *indices
                .get(&edge.b)
                .ok_or("Missing ReShiki bond endpoint")?,
            order: edge.order,
            stereo: edge.stereo.unwrap_or_default(),
            stereo_atoms: edge.stereo_atoms.unwrap_or_default(),
            display: edge.display.filter(|s| s != "plain").unwrap_or_default(),
            projection: edge.projection,
        });
    }
    // Retain unbonded multi-center anchors (e.g. an isolated contracted Cp*).
    for (&anchor, (member_ids, xy)) in &multi_centers {
        if bonded_mc.contains(&anchor) {
            continue;
        }
        let members = member_ids
            .iter()
            .map(|id| {
                indices
                    .get(id)
                    .copied()
                    .ok_or_else(|| "Missing ReShiki multi-center member".to_string())
            })
            .collect::<Result<Vec<_>>>()?;
        if !members.is_empty() {
            m.attachments.push(Attachment {
                anchor,
                endpoint: None,
                members,
                order: 0,
                display: String::new(),
                projection: false,
                from_anchor: false,
                xy: *xy,
            });
        }
    }
    for abbrev in drawing.abbreviations {
        if !abbrev.members.is_empty()
            && (indices.contains_key(&abbrev.anchor) || multi_centers.contains_key(&abbrev.anchor))
            && abbrev
                .exit
                .is_none_or(|id| indices.contains_key(&id) || multi_centers.contains_key(&id))
            && abbrev
                .members
                .iter()
                .all(|id| indices.contains_key(id) || multi_centers.contains_key(id))
        {
            let reverse_label = if abbrev.reverse_label.is_empty() {
                abbrev.label.clone()
            } else {
                abbrev.reverse_label
            };
            m.abbreviations.push(Abbreviation {
                label: abbrev.label,
                reverse_label,
                anchor: abbrev.anchor,
                exit: abbrev.exit,
                members: abbrev.members,
            });
        }
    }
    let mut m = m.finish(fixed)?;
    for model in drawing.models {
        if model.coordination_guess || model.drawing_seeds.iter().any(|&b| b) {
            m.warnings.push(
                "Skipped unoptimized ReShiki 3D seed/coordination guess geometry. Optimize the 3D conformer before using Karplus priors."
                    .into(),
            );
            continue;
        }
        match model.conformer(&m, &indices, &multi_centers) {
            Some(c) => m.conformers.push(c),
            None => m.warnings.push("Skipped incomplete or inconsistent ReShiki geometry. Update the model after edits.".into()),
        }
    }
    if !m.conformers.is_empty() {
        m.warnings.push(
            "Check that ReShiki geometry is current. Refresh 3D after chemical or stereo edits."
                .into(),
        );
    }
    Ok(m)
}

impl Model {
    /// Generated geometry uses local indices, imported geometry uses live IDs.
    /// A deleted source must never alias a different live atom.
    fn conformer(
        self,
        m: &Molecule,
        indices: &BTreeMap<u64, usize>,
        multi_centers: &BTreeMap<u64, (Vec<u64>, [f64; 2])>,
    ) -> Option<Conformer> {
        let source = |id: u64| match &self.generated {
            Some(g) => *g.sources.get(usize::try_from(id).ok()?)?,
            None => Some(id),
        };
        let mut xyz = BTreeMap::new();
        for a in self.atoms {
            let id = source(a.id)?;
            if multi_centers.contains_key(&id) {
                continue;
            }
            let index = *indices.get(&id)?;
            if let Some(g) = &self.generated
                && g.elements.get(a.id as usize)? != &m.atoms[index].element
            {
                return None;
            }
            xyz.insert(id, a.xyz);
        }
        if xyz.len() != m.atoms.len() {
            return None;
        }
        if let Some(g) = &self.generated {
            let mut regular_bonds = 0usize;
            let mut matched_attachments = Vec::new();
            for &[a, b] in &g.bonds {
                let sa = source(a as u64)?;
                let sb = source(b as u64)?;
                if multi_centers.contains_key(&sa) || multi_centers.contains_key(&sb) {
                    let (anchor, other) = if multi_centers.contains_key(&sa) {
                        (sa, sb)
                    } else {
                        (sb, sa)
                    };
                    let other_idx = *indices.get(&other)?;
                    let att_idx = m
                        .attachments
                        .iter()
                        .position(|att| att.anchor == anchor && att.endpoint == Some(other_idx))?;
                    if !matched_attachments.contains(&att_idx) {
                        matched_attachments.push(att_idx);
                    }
                    continue;
                }
                let i = *indices.get(&sa)?;
                let j = *indices.get(&sb)?;
                if !m
                    .bonds
                    .iter()
                    .any(|e| (e.a, e.b) == (i, j) || (e.a, e.b) == (j, i))
                {
                    return None;
                }
                regular_bonds += 1;
            }
            let expected_attachments = m
                .attachments
                .iter()
                .filter(|att| att.endpoint.is_some())
                .count();
            if regular_bonds != m.bonds.len() || matched_attachments.len() != expected_attachments {
                return None;
            }
        }
        let mut hydrogens = BTreeMap::new();
        for h in self.hydrogens {
            let parent = source(h.parent)?;
            let hs = hydrogens.entry(parent).or_insert_with(Vec::new);
            hs.push(h.xyz);
            if hs.len() > m.atoms[*indices.get(&parent)?].hydrogens {
                return None;
            }
        }
        Some(Conformer {
            xyz,
            hydrogens,
            weight: 1.,
        })
    }
}

pub(super) fn mol(text: &str) -> Result<Molecule> {
    let mut lines = text.lines();
    let counts = lines
        .find(|s| s.trim_end().ends_with("V2000"))
        .ok_or("No counts line")?;
    let field = |line: &str, i: usize| -> Result<usize> {
        line.get(i..i + 3)
            .unwrap_or("")
            .trim()
            .parse()
            .map_err(|_| "Malformed V2000 integer".into())
    };
    let n = field(counts, 0)?;
    let e = field(counts, 3)?;
    let mut m = Molecule::default();
    let mut xyz = BTreeMap::new();
    let mut fixed = vec![];
    for i in 1..=n {
        let line = lines.next().ok_or("Missing V2000 atom")?;
        let mut p = [0.; 3];
        for (axis, x) in p.iter_mut().enumerate() {
            *x = line
                .get(axis * 10..axis * 10 + 10)
                .unwrap_or("")
                .trim()
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite())
                .ok_or("Invalid V2000 coordinates")?;
        }
        let id = i as u64;
        xyz.insert(id, p);
        let symbol = line.get(31..34).ok_or("Missing V2000 element")?.trim();
        // V2000 permits an isotope offset in the atom block. An absolute
        // M  ISO property below takes precedence.
        let offset = line.get(34..36).unwrap_or("").trim();
        let (element, isotope) = match symbol {
            "D" => ("H", 2),
            "T" => ("H", 3),
            _ if matches!(offset, "" | "0") => (symbol, 0),
            _ => {
                let base = match symbol {
                    "H" => 1,
                    "B" => 11,
                    "C" => 12,
                    "N" => 14,
                    "O" => 16,
                    "F" => 19,
                    "Si" => 28,
                    "P" => 31,
                    "S" => 32,
                    "Cl" => 35,
                    "Br" => 79,
                    "I" => 127,
                    _ => return Err(format!("Unsupported atom {symbol}")),
                };
                let mass = base
                    + offset
                        .parse::<i32>()
                        .map_err(|_| "Invalid V2000 mass offset")?;
                if mass < 1 {
                    return Err("Invalid V2000 isotope".into());
                }
                (symbol, mass as u32)
            }
        };
        let charge = match field(line, 36).unwrap_or(0) {
            0 => 0,
            c @ (1..=3 | 5..=7) => 4 - c as i8,
            _ => return Err("Unsupported V2000 radical or charge".into()),
        };
        let parity = field(line, 39).unwrap_or(0);
        let h = field(line, 42).unwrap_or(0);
        fixed.push(h > 0);
        m.atoms.push(Atom {
            id,
            element: element.to_owned(),
            xy: [p[0], -p[1]],
            charge,
            isotope,
            hydrogens: h.saturating_sub(1),
            map_num: field(line, 60).unwrap_or(0) as u32,
            stereo: if parity > 0 {
                parity.to_string()
            } else {
                String::new()
            },
            ..Atom::default()
        });
    }
    for _ in 0..e {
        let line = lines.next().ok_or("Missing V2000 bond")?;
        let stereo = field(line, 9).unwrap_or(0);
        let order = u8::try_from(field(line, 6)?).map_err(|_| "Invalid V2000 bond order")?;
        // V2000 codes 5..=8 are query bonds ("single or double", etc.), not concrete orders.
        if !(1..=4).contains(&order) {
            return Err("Unsupported V2000 bond order".into());
        }
        m.bonds.push(Bond {
            a: field(line, 0)?
                .checked_sub(1)
                .ok_or("Invalid V2000 atom index")?,
            b: field(line, 3)?
                .checked_sub(1)
                .ok_or("Invalid V2000 atom index")?,
            order,
            stereo: if stereo > 0 {
                stereo.to_string()
            } else {
                String::new()
            },
            ..Bond::default()
        });
    }
    loop {
        let line = lines.next().ok_or("Missing V2000 M  END")?;
        if line.starts_with("M  END") {
            break;
        }
        let mut fields = line.split_whitespace();
        if fields.next() != Some("M") {
            continue;
        }
        let kind = fields.next().unwrap_or("");
        if kind == "RAD" {
            return Err("Radicals are outside the prediction model".into());
        }
        if !matches!(kind, "ISO" | "CHG") {
            continue;
        }
        let mut number = || {
            fields
                .next()
                .and_then(|s| s.parse::<i32>().ok())
                .ok_or("Invalid V2000 property")
        };
        for _ in 0..number()? {
            let i = number()?;
            let atom = m
                .atoms
                .get_mut((i as usize).wrapping_sub(1))
                .ok_or("Invalid V2000 property index")?;
            if kind == "ISO" {
                atom.isotope = number()?.try_into().map_err(|_| "Invalid isotope")?;
            } else {
                atom.charge = number()?.try_into().map_err(|_| "Invalid charge")?;
            }
        }
    }
    if xyz.values().any(|p| p[2] != 0.) {
        m.conformers.push(Conformer {
            xyz,
            weight: 1.,
            hydrogens: BTreeMap::new(),
        });
    }
    m.finish(fixed)
}

/// Tokenize one logical V3000 record body, keeping parenthesized lists `(...)`
/// and double-quoted strings `"..."` (with `""` escape) intact as single tokens.
fn tokenize_v30(line: &str) -> Result<Vec<String>> {
    let mut tokens = Vec::new();
    let mut chars = line.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_ascii_whitespace() {
            chars.next();
            continue;
        }
        let mut tok = String::new();
        let mut paren_depth = 0usize;
        let mut in_quotes = false;
        while let Some(&ch) = chars.peek() {
            if in_quotes {
                chars.next();
                if ch == '"' {
                    if chars.peek() == Some(&'"') {
                        chars.next();
                        tok.push('"');
                    } else {
                        in_quotes = false;
                    }
                } else {
                    tok.push(ch);
                }
            } else if ch == '"' {
                chars.next();
                in_quotes = true;
            } else if ch == '(' {
                chars.next();
                paren_depth += 1;
                tok.push(ch);
            } else if ch == ')' {
                if paren_depth == 0 {
                    return Err("Unmatched ')' in V3000 record".into());
                }
                chars.next();
                paren_depth -= 1;
                tok.push(ch);
            } else if ch.is_ascii_whitespace() && paren_depth == 0 {
                break;
            } else {
                chars.next();
                tok.push(ch);
            }
        }
        if in_quotes || paren_depth != 0 {
            return Err("Unclosed quote or parenthesis in V3000 record".into());
        }
        tokens.push(tok);
    }
    Ok(tokens)
}

/// Parse an MDL CTfile V3000 molfile (or the first record of a V3000 SDF),
/// including coordination/dative bonds (type 9), haptic multi-center bonds
/// (`ENDPTS=(...) ATTACH=ALL`), explicit valence/isotopes/charges, 3D conformers,
/// and stereochemical bond configurations (`CFG=1/2/3`).
pub(super) fn mol_v3000(text: &str) -> Result<Molecule> {
    let mut lines = text.lines();
    let _counts = lines
        .find(|s| s.trim_end().ends_with("V3000"))
        .ok_or("No V3000 counts line")?;

    // Collect logical `M  V30 ` records up to `M  END`, joining trailing `-` continuations.
    let mut records: Vec<String> = Vec::new();
    let mut saw_m_end = false;
    let mut pending: Option<String> = None;
    for raw in lines {
        let line = raw.trim_end_matches('\r');
        if line.starts_with("M  END") {
            saw_m_end = true;
            break;
        }
        if let Some(body) = line.strip_prefix("M  V30 ") {
            let trimmed_end = body.trim_end();
            if let Some(mut acc) = pending.take() {
                acc.push_str(trimmed_end);
                if let Some(stripped) = acc.strip_suffix('-') {
                    pending = Some(stripped.to_owned());
                } else {
                    records.push(acc);
                }
            } else if let Some(stripped) = trimmed_end.strip_suffix('-') {
                pending = Some(stripped.to_owned());
            } else {
                records.push(trimmed_end.to_owned());
            }
        }
    }
    if pending.is_some() {
        return Err("Unterminated V3000 continuation line".into());
    }
    if !saw_m_end {
        return Err("Missing V3000 M  END".into());
    }

    let mut iter = records.iter().map(String::as_str);
    if !iter.any(|r| r.trim() == "BEGIN CTAB") {
        return Err("Missing V3000 BEGIN CTAB".into());
    }

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Section {
        Ctab,
        Atom,
        Bond,
        Sgroup,
        Collection,
        Other,
    }

    let mut section = Section::Ctab;
    let mut saw_counts = false;
    let mut saw_end_ctab = false;
    let mut expected_atoms = 0usize;
    let mut expected_bonds = 0usize;
    let mut parsed_atoms = 0usize;
    let mut parsed_bonds = 0usize;

    let mut m = Molecule::default();
    let mut v30_to_idx: BTreeMap<u64, usize> = BTreeMap::new();
    let mut dummy_atoms: BTreeMap<u64, [f64; 2]> = BTreeMap::new();
    let mut used_dummies: HashSet<u64> = HashSet::new();
    let mut xyz: BTreeMap<u64, Point3> = BTreeMap::new();
    let mut fixed: Vec<bool> = Vec::new();
    let mut explicit_valences: Vec<Option<i32>> = Vec::new();
    let mut skipped_hbonds = false;
    let mut noted_sgroup = false;
    let mut noted_enhanced_stereo = false;

    for rec in iter {
        let trimmed = rec.trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed == "END CTAB" {
            if section != Section::Ctab {
                return Err("V3000 END CTAB before inner block ended".into());
            }
            saw_end_ctab = true;
            break;
        }
        if let Some(block) = trimmed.strip_prefix("BEGIN ") {
            if section != Section::Ctab {
                return Err(format!("Nested V3000 block BEGIN {block} is unsupported"));
            }
            section = match block.trim() {
                "ATOM" => Section::Atom,
                "BOND" => Section::Bond,
                "SGROUP" => Section::Sgroup,
                "COLLECTION" => Section::Collection,
                _ => Section::Other,
            };
            continue;
        }
        if let Some(block) = trimmed.strip_prefix("END ") {
            let matches = matches!(
                (section, block.trim()),
                (Section::Atom, "ATOM")
                    | (Section::Bond, "BOND")
                    | (Section::Sgroup, "SGROUP")
                    | (Section::Collection, "COLLECTION")
                    | (Section::Other, _)
            );
            if !matches {
                return Err(format!("Mismatched V3000 END {block}"));
            }
            section = Section::Ctab;
            continue;
        }

        match section {
            Section::Ctab => {
                if let Some(rest) = trimmed.strip_prefix("COUNTS ") {
                    let parts: Vec<_> = rest.split_whitespace().collect();
                    if parts.len() < 2 {
                        return Err("Malformed V3000 COUNTS line".into());
                    }
                    expected_atoms = parts[0].parse().map_err(|_| "Invalid V3000 atom count")?;
                    expected_bonds = parts[1].parse().map_err(|_| "Invalid V3000 bond count")?;
                    if expected_atoms > 1024 || expected_bonds > 4096 {
                        return Err("Select a molecule with 1–512 atoms".into());
                    }
                    saw_counts = true;
                }
            }
            Section::Atom => {
                let toks = tokenize_v30(trimmed)?;
                if toks.len() < 6 {
                    return Err("Malformed V3000 ATOM line".into());
                }
                let id: u64 = toks[0]
                    .parse()
                    .ok()
                    .filter(|&v: &u64| v > 0)
                    .ok_or("Invalid V3000 atom index")?;
                if v30_to_idx.contains_key(&id) || dummy_atoms.contains_key(&id) {
                    return Err(format!("Duplicate V3000 atom index {id}"));
                }
                let raw_sym = toks[1].as_str();
                let mut p = [0.0_f64; 3];
                for (axis, slot) in p.iter_mut().enumerate() {
                    *slot = toks[2 + axis]
                        .parse::<f64>()
                        .ok()
                        .filter(|v| v.is_finite())
                        .ok_or("Invalid V3000 coordinates")?;
                }
                let map_num: u32 = toks[5]
                    .parse()
                    .map_err(|_| "Invalid V3000 atom-atom mapping number")?;

                parsed_atoms += 1;

                if raw_sym == "*" {
                    // May serve as a multi-center haptic dummy anchor (ATTACH=ALL).
                    dummy_atoms.insert(id, [p[0], -p[1]]);
                    continue;
                }
                if raw_sym.starts_with('[')
                    || raw_sym.starts_with("NOT[")
                    || matches!(raw_sym, "A" | "Q" | "R#" | "L" | "LP")
                {
                    return Err(format!("Unsupported V3000 query or generic atom {raw_sym}"));
                }

                let (element, mut isotope) = match raw_sym {
                    "D" => ("H".to_owned(), 2_u32),
                    "T" => ("H".to_owned(), 3_u32),
                    other => (other.to_owned(), 0_u32),
                };
                let mut charge = 0_i8;
                let mut stereo = String::new();
                let mut val_prop: Option<i32> = None;

                for kv in &toks[6..] {
                    let Some((k, v)) = kv.split_once('=') else {
                        continue;
                    };
                    match k {
                        "CHG" => {
                            charge = v.parse::<i8>().map_err(|_| "Invalid V3000 CHG")?;
                        }
                        "RAD" => {
                            let rad: u8 = v.parse().map_err(|_| "Invalid V3000 RAD")?;
                            if rad != 0 {
                                return Err("Radicals are outside the prediction model".into());
                            }
                        }
                        "MASS" => {
                            isotope = v.parse::<u32>().map_err(|_| "Invalid V3000 MASS")?;
                        }
                        "CFG" => {
                            let cfg: u8 = v.parse().map_err(|_| "Invalid V3000 atom CFG")?;
                            if cfg > 0 {
                                stereo = cfg.to_string();
                            }
                        }
                        "VAL" => {
                            let val: i32 = v.parse().map_err(|_| "Invalid V3000 VAL")?;
                            if !(-1..=14).contains(&val) {
                                return Err(format!("Invalid V3000 VAL={val}"));
                            }
                            if val != 0 {
                                val_prop = Some(val);
                            }
                        }
                        "HCOUNT" | "SUBST" | "UNSAT" | "RBCNT" => {
                            let qv: i32 =
                                v.parse().map_err(|_| format!("Invalid V3000 {k} value"))?;
                            if qv != 0 {
                                return Err(format!("Unsupported V3000 query property {k}={qv}"));
                            }
                        }
                        _ => {}
                    }
                }

                let idx = m.atoms.len();
                v30_to_idx.insert(id, idx);
                xyz.insert(id, p);
                fixed.push(val_prop.is_some());
                explicit_valences.push(val_prop);
                m.atoms.push(Atom {
                    id,
                    element,
                    xy: [p[0], -p[1]],
                    charge,
                    isotope,
                    map_num,
                    stereo,
                    ..Atom::default()
                });
            }
            Section::Bond => {
                let toks = tokenize_v30(trimmed)?;
                if toks.len() < 4 {
                    return Err("Malformed V3000 BOND line".into());
                }
                let _bond_id: u64 = toks[0]
                    .parse()
                    .ok()
                    .filter(|&v: &u64| v > 0)
                    .ok_or("Invalid V3000 bond index")?;
                let raw_type: u8 = toks[1].parse().map_err(|_| "Invalid V3000 bond type")?;
                let a_id: u64 = toks[2].parse().map_err(|_| "Invalid V3000 bond atom 1")?;
                let b_id: u64 = toks[3].parse().map_err(|_| "Invalid V3000 bond atom 2")?;
                parsed_bonds += 1;

                if raw_type == 10 {
                    // Noncovalent hydrogen bond in V3000: skip without altering valence.
                    skipped_hbonds = true;
                    continue;
                }
                let order = match raw_type {
                    1..=4 => raw_type,
                    9 => 5, // V3000 coordination/dative bond (a -> b)
                    _ => return Err(format!("Unsupported V3000 bond type {raw_type}")),
                };

                let mut stereo = String::new();
                let mut endpts: Vec<u64> = Vec::new();
                let mut attach = String::new();
                for kv in &toks[4..] {
                    let Some((k, v)) = kv.split_once('=') else {
                        continue;
                    };
                    match k {
                        "CFG" => {
                            let cfg: u8 = v.parse().map_err(|_| "Invalid V3000 bond CFG")?;
                            // V3000 CFG:
                            // - Single bond: 1 = up (wedge), 2 = either (wavy -> "4"), 3 = down (hash -> "6").
                            // - Double bond: 2 = cis/trans either ("3" in V2000 / NMReDATA).
                            stereo = match (order, cfg) {
                                (_, 0) => String::new(),
                                (_, 1) => "1".to_owned(),
                                (2, 2) => "3".to_owned(),
                                (_, 2) => "4".to_owned(),
                                (_, 3) => "6".to_owned(),
                                _ => return Err(format!("Unsupported V3000 bond CFG={cfg}")),
                            };
                        }
                        "ATTACH" => attach = v.to_ascii_uppercase(),
                        "ENDPTS" => {
                            let inner = v
                                .strip_prefix('(')
                                .and_then(|s| s.strip_suffix(')'))
                                .ok_or("Malformed V3000 ENDPTS list")?;
                            let nums: Vec<u64> = inner
                                .split_whitespace()
                                .map(|s| {
                                    s.parse::<u64>()
                                        .map_err(|_| "Invalid V3000 ENDPTS entry".to_owned())
                                })
                                .collect::<Result<Vec<_>>>()?;
                            if nums.is_empty() {
                                return Err("Empty V3000 ENDPTS list".into());
                            }
                            let count = nums[0] as usize;
                            if count == 0 || nums.len() != count + 1 {
                                return Err("Mismatched V3000 ENDPTS count".into());
                            }
                            endpts = nums[1..].to_vec();
                        }
                        "TOPO" => {
                            let topo: i32 = v.parse().map_err(|_| "Invalid V3000 bond TOPO")?;
                            if topo != 0 {
                                return Err(format!(
                                    "Unsupported V3000 query property TOPO={topo}"
                                ));
                            }
                        }
                        "RXCTR" | "STBOX" => {}
                        _ => {}
                    }
                }

                if attach == "ANY" {
                    return Err(
                        "Variable attachment points (ATTACH=ANY) have ambiguous connectivity"
                            .into(),
                    );
                }

                let a_dummy = dummy_atoms.get(&a_id).copied();
                let b_dummy = dummy_atoms.get(&b_id).copied();
                if a_dummy.is_some() || b_dummy.is_some() || !endpts.is_empty() {
                    if a_dummy.is_some() && b_dummy.is_some() {
                        return Err(
                            "Cannot connect two V3000 multi-center dummy atoms directly".into()
                        );
                    }
                    if attach != "ALL" || endpts.is_empty() {
                        return Err("V3000 dummy atom bond requires ENDPTS=(...) ATTACH=ALL".into());
                    }
                    let (anchor, xy, real_id, from_anchor) = match (a_dummy, b_dummy) {
                        (Some(xy), None) => (a_id, xy, b_id, true),
                        (None, Some(xy)) => (b_id, xy, a_id, false),
                        _ => {
                            return Err(
                                "V3000 multi-center bond must connect a * dummy atom to a real atom"
                                    .into(),
                            );
                        }
                    };
                    let endpoint = *v30_to_idx
                        .get(&real_id)
                        .ok_or("Missing V3000 multi-center bond endpoint")?;
                    let mut members = Vec::with_capacity(endpts.len());
                    for id in &endpts {
                        let idx = *v30_to_idx
                            .get(id)
                            .ok_or_else(|| "Missing V3000 ENDPTS member atom".to_owned())?;
                        if members.contains(&idx) {
                            return Err("Duplicate atom index in V3000 ENDPTS list".into());
                        }
                        members.push(idx);
                    }
                    used_dummies.insert(anchor);
                    let display = match stereo.as_str() {
                        "1" => "wedge".to_owned(),
                        "6" => "hash".to_owned(),
                        "4" => "wavy".to_owned(),
                        _ => String::new(),
                    };
                    m.attachments.push(Attachment {
                        anchor,
                        endpoint: Some(endpoint),
                        members,
                        order,
                        display,
                        projection: false,
                        from_anchor,
                        xy,
                    });
                    continue;
                }

                let a = *v30_to_idx
                    .get(&a_id)
                    .ok_or("Invalid V3000 bond atom 1 index")?;
                let b = *v30_to_idx
                    .get(&b_id)
                    .ok_or("Invalid V3000 bond atom 2 index")?;
                m.bonds.push(Bond {
                    a,
                    b,
                    order,
                    stereo,
                    ..Bond::default()
                });
            }
            Section::Sgroup => {
                if let Ok(toks) = tokenize_v30(trimmed)
                    && let Some(kind) = toks.get(1)
                    && matches!(kind.as_str(), "SRU" | "MUL" | "COP" | "MON" | "MER")
                {
                    noted_sgroup = true;
                }
            }
            Section::Collection => {
                if trimmed.contains("STERAC") || trimmed.contains("STEREL") {
                    noted_enhanced_stereo = true;
                }
            }
            Section::Other => {}
        }
    }

    if !saw_end_ctab {
        return Err("Missing V3000 END CTAB".into());
    }
    if saw_counts && (parsed_atoms != expected_atoms || parsed_bonds != expected_bonds) {
        return Err(format!(
            "V3000 COUNTS mismatch (expected {expected_atoms} atoms / {expected_bonds} bonds, found {parsed_atoms} / {parsed_bonds})"
        ));
    }
    if dummy_atoms.keys().any(|id| !used_dummies.contains(id)) {
        return Err("Unsupported atom *".into());
    }

    // Reconcile explicit V3000 `VAL=` entries against parsed bonds before `finish()`.
    // Never derive hydrides from `VAL=` on metals (RDKit writes `VAL` on every metal counting
    // dative/covalent ligands, which would otherwise create phantom M-H hydrogens).
    let mut noted_aromatic_val = false;
    for (i, val_opt) in explicit_valences.into_iter().enumerate() {
        let Some(val) = val_opt else { continue };
        if is_metal(&m.atoms[i].element) {
            fixed[i] = false;
            continue;
        }
        if val < 0 {
            // VAL=-1 means explicit zero valence (0 implicit hydrogens).
            m.atoms[i].hydrogens = 0;
            continue;
        }
        let mut bond_sum = 0i32;
        let mut has_aromatic = false;
        for b in &m.bonds {
            if b.a == i || b.b == i {
                match b.order {
                    1..=3 => bond_sum += i32::from(b.order),
                    4 => has_aromatic = true,
                    // RDKit counts an incoming dative bond as +1 at the acceptor (e.g. H3N->BH3 VAL=4)
                    // and 0 at the donor.
                    5 if b.b == i => bond_sum += 1,
                    _ => {}
                }
            }
        }
        for att in &m.attachments {
            if att.endpoint == Some(i) {
                bond_sum += 1;
            }
        }
        if has_aromatic {
            fixed[i] = false;
            noted_aromatic_val = true;
            continue;
        }
        if bond_sum > val {
            return Err(format!(
                "V3000 VAL={val} below bond order sum {bond_sum} at {}{}",
                m.atoms[i].element, m.atoms[i].id
            ));
        }
        m.atoms[i].hydrogens = (val - bond_sum) as usize;
    }
    if noted_aromatic_val {
        m.warnings.push(
            "V3000 explicit VAL on aromatic atom(s) was ignored; verify implicit hydrogens.".into(),
        );
    }

    if xyz.values().any(|p| p[2] != 0.) {
        m.conformers.push(Conformer {
            xyz,
            weight: 1.,
            hydrogens: BTreeMap::new(),
        });
    }
    if skipped_hbonds {
        m.warnings
            .push("Ignored noncovalent V3000 hydrogen bonds (type 10).".into());
    }
    if noted_sgroup {
        m.warnings
            .push("V3000 polymer/multiple SGROUPs are outside the single-molecule model.".into());
    }
    if noted_enhanced_stereo {
        m.warnings.push(
            "V3000 enhanced stereochemistry collections (racemic/relative) are informational only."
                .into(),
        );
    }
    m.finish(fixed)
}

#[derive(Default)]
struct Link {
    order: Option<u8>,
    stereo: String,
}

impl Link {
    fn connect(self, m: &mut Molecule, a: usize, b: usize) {
        let aromatic = m.atoms[a].aromatic && m.atoms[b].aromatic;
        m.bonds.push(Bond {
            a,
            b,
            order: self.order.unwrap_or(if aromatic { 4 } else { 1 }),
            stereo: self.stereo,
            ..Bond::default()
        });
    }
}

type Chars<'a> = std::iter::Peekable<std::str::Chars<'a>>;

fn digits(chars: &mut Chars<'_>) -> Result<Option<u32>> {
    let mut n = String::new();
    while chars.peek().is_some_and(char::is_ascii_digit) {
        n.push(chars.next().unwrap());
    }
    if n.is_empty() {
        Ok(None)
    } else {
        n.parse()
            .map(Some)
            .map_err(|_| "Oversize SMILES number".into())
    }
}

fn smiles_atom(chars: &mut Chars<'_>, id: u64) -> Result<(Atom, bool)> {
    let bracket = chars.next_if_eq(&'[').is_some();
    let isotope = if bracket {
        digits(chars)?.unwrap_or(0)
    } else {
        0
    };
    let letter = chars.next().ok_or("Empty atom")?;
    let aromatic = matches!(letter, 'c' | 'n' | 's' | 'o' | 'b' | 'p');
    if !aromatic && !letter.is_ascii_uppercase() {
        return Err(format!("Unsupported SMILES character {letter:?}"));
    }
    let mut element = letter.to_ascii_uppercase().to_string();
    if matches!(
        (letter, chars.peek()),
        ('C', Some('l')) | ('B', Some('r')) | ('S', Some('i'))
    ) || (bracket && !aromatic && chars.peek().is_some_and(char::is_ascii_lowercase))
    {
        element.push(chars.next().unwrap());
    }
    if !bracket && is_metal(&element) {
        return Err(format!("Use brackets for metal [{element}]"));
    }
    let mut a = Atom {
        id,
        element,
        isotope,
        aromatic,
        ..Atom::default()
    };
    if bracket {
        if chars.next_if_eq(&'@').is_some() {
            a.stereo = if chars.next_if_eq(&'@').is_some() {
                "@@"
            } else {
                "@"
            }
            .into();
        }
        if chars.next_if_eq(&'H').is_some() {
            a.hydrogens = digits(chars)?.unwrap_or(1) as usize;
        }
        if let Some(sign) = chars.next_if(|c| matches!(c, '+' | '-')) {
            let q = digits(chars)?.unwrap_or(if chars.next_if_eq(&sign).is_some() {
                2
            } else {
                1
            });
            a.charge =
                i8::try_from(q).map_err(|_| "Bad charge")? * if sign == '+' { 1 } else { -1 };
        }
        if chars.next_if_eq(&':').is_some() {
            a.map_num = digits(chars)?.ok_or("Missing map number")?;
        }
        if chars.next() != Some(']') {
            return Err("Unclosed or unsupported bracket atom".into());
        }
    }
    Ok((a, bracket))
}

pub(super) fn smiles(text: &str) -> Result<Molecule> {
    let mut chars = text.chars().peekable();
    let mut m = Molecule::default();
    let mut current = None;
    let mut branches = vec![];
    let mut rings: BTreeMap<u32, (usize, Link)> = BTreeMap::new();
    let mut link = Link::default();
    let mut fixed = vec![];
    while let Some(&c) = chars.peek() {
        match c {
            '(' => {
                chars.next();
                if link.order.is_some() {
                    return Err("Bond before branch".into());
                }
                branches.push(current.ok_or("Missing branch parent")?);
            }
            ')' => {
                chars.next();
                let parent = branches.pop().ok_or("Unexpected )")?;
                if current == Some(parent) || link.order.is_some() {
                    return Err("Incomplete branch".into());
                }
                current = Some(parent);
            }
            '.' => {
                chars.next();
                if link.order.is_some() || current.take().is_none() {
                    return Err("Bad fragment boundary".into());
                }
            }
            '-' | '=' | '#' | ':' | '/' | '\\' => {
                chars.next();
                if current.is_none() || link.order.is_some() {
                    return Err("Unexpected bond".into());
                }
                link.order = Some(match c {
                    '=' => 2,
                    '#' => 3,
                    ':' => 4,
                    _ => 1,
                });
                if matches!(c, '/' | '\\') {
                    link.stereo = c.to_string();
                }
            }
            '%' | '0'..='9' => {
                let i = current.ok_or("Ring without atom")?;
                if c == '%' {
                    chars.next();
                }
                let mut digit = || {
                    chars
                        .next()
                        .and_then(|c| c.to_digit(10))
                        .ok_or("Invalid ring number")
                };
                let k = if c == '%' {
                    10 * digit()? + digit()?
                } else {
                    digit()?
                };
                let pending = std::mem::take(&mut link);
                if let Some((j, start)) = rings.remove(&k) {
                    if start.order.is_some()
                        && pending.order.is_some()
                        && start.order != pending.order
                    {
                        return Err("Inconsistent ring bond".into());
                    }
                    if pending.order.is_some() {
                        pending.connect(&mut m, i, j);
                    } else {
                        start.connect(&mut m, j, i);
                    }
                } else {
                    rings.insert(k, (i, pending));
                }
            }
            _ => {
                let i = m.atoms.len();
                let (a, exact) = smiles_atom(&mut chars, (i + 1) as u64)?;
                m.atoms.push(a);
                fixed.push(exact);
                if let Some(j) = current.replace(i) {
                    std::mem::take(&mut link).connect(&mut m, j, i);
                }
            }
        }
    }
    if !rings.is_empty() || !branches.is_empty() || link.order.is_some() || current.is_none() {
        return Err("Incomplete SMILES, branch or ring".into());
    }
    m.finish(fixed)
}
