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
            if g.bonds.len() != m.bonds.len() {
                return None;
            }
            for &[a, b] in &g.bonds {
                let i = *indices.get(&source(a as u64)?)?;
                let j = *indices.get(&source(b as u64)?)?;
                if !m
                    .bonds
                    .iter()
                    .any(|e| (e.a, e.b) == (i, j) || (e.a, e.b) == (j, i))
                {
                    return None;
                }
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
