//! NMReDATA v2.0 (`.nmredata.sdf`) writer with MDL V2000 structure serialization.
//!
//! Follows the NMReDATA Initiative v2.0 specification (Pupier et al.,
//! *Magn. Reson. Chem.* 2018, 56(8), 703–715; https://nmredata.org) and
//! matches the NMReDATA Java reference reader (`NmredataReader.java`):
//! - `NMREDATA_VERSION`: `2.0\`
//! - `NMREDATA_LEVEL`: `0\` (unambiguous) or `1\` (when interchangeable labels are present)
//! - `NMREDATA_ID`: `key=value\` lines (`Title=`, `DB_ID=`, `Comment=`)
//! - `NMREDATA_ASSIGNMENT`: mandatory; implicit H uses `H<heavy_index>` with
//!   `Interchangeable=` for unresolved diastereotopic pairs
//! - `NMREDATA_1D_<nuc>`: `S, J, N, L, E` attribute order (`N=` rounded count or
//!   ¹³C attached-H count `0..3`; `E=` unrounded calibrated integral)
//! - `NMREDATA_2D_<F1>_<1J|NJ|TJ|D>_<F2>`: `F1/F2` axis order with label substitution
//!   (e.g. `C2/H2`) rather than `L=`

use crate::{Result, process::CarbonType, structure::Molecule};
use std::collections::{BTreeMap, HashSet};
use std::fmt::Write as _;

/// Atom target inside an `NMREDATA_ASSIGNMENT` entry.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum NmredataAtomRef {
    /// 1-based MOL atom index (e.g. `3` for heavy atom C3 or an explicit H atom).
    AtomIndex(usize),
    /// Implicit proton attached to heavy atom at 1-based MOL index `heavy_index` (`H3`).
    AttachedH(usize),
}

impl NmredataAtomRef {
    fn format(&self) -> String {
        match *self {
            Self::AtomIndex(i) => i.to_string(),
            Self::AttachedH(heavy) => format!("H{heavy}"),
        }
    }
}

/// One entry in `>  <NMREDATA_ASSIGNMENT>`.
#[derive(Clone, Debug)]
pub struct NmredataAssignment {
    /// Unique label referenced via `L=<label>` in 1D tags or `F1/F2` in 2D tags.
    pub label: String,
    pub shift_ppm: f64,
    pub atoms: Vec<NmredataAtomRef>,
    /// Optional inline semicolon comment (e.g. `"provisional spin fit"`).
    pub note: Option<String>,
}

/// One signal in a 1D NMReDATA tag (`NMREDATA_1D_1H`, `NMREDATA_1D_13C`, etc.).
#[derive(Clone, Debug)]
pub struct NmredataSignal1d {
    pub ppm: f64,
    /// Optional `[hi_ppm, lo_ppm]` range for wide multiplets (ignored if either bound is negative).
    pub range: Option<[f64; 2]>,
    /// Multiplicity code for ¹H (e.g. `"s"`, `"d"`, `"dd"`, `"m"`, `"bs"`).
    pub multiplicity: Option<String>,
    /// Scalar couplings in Hz.
    pub j_hz: Vec<f64>,
    /// Integer nucleus count (`N=`): rounded H count for ¹H (when calibrated),
    /// or attached-H count `0..=3` for ¹³C from unambiguous DEPT/APT/HSQC typing.
    pub count_n: Option<usize>,
    /// Unrounded calibrated relative integral (`E=`), omitted when uncalibrated.
    pub integral_e: Option<f64>,
    /// Unambiguous ¹³C carbon multiplicity (`C`→0, `CH`→1, `CH2`→2, `CH3`→3) used when `count_n` is None.
    pub carbon_type: Option<CarbonType>,
    /// Zero, one, or multiple assignment labels (`L=H2` or `L=H2, H3` for overlap).
    pub labels: Vec<String>,
    /// Optional inline semicolon comment (e.g. `"provisional spin fit"`).
    pub note: Option<String>,
}

/// One 1D spectrum block (`NMREDATA_1D_<nuc>`).
#[derive(Clone, Debug)]
pub struct Nmredata1d {
    /// Canonical nucleus token preserving element case, e.g. `"1H"`, `"13C"`, `"19F"`, `"29Si"`.
    pub nucleus: String,
    pub larmor_mhz: f64,
    pub pulse_program: Option<String>,
    /// Optional sequence tag (e.g. `"DEPT135"`, `"APT"`).
    pub sequence: Option<String>,
    pub signals: Vec<NmredataSignal1d>,
}

/// One cross-peak in a 2D NMReDATA tag (`NMREDATA_2D_<F1>_<1J|NJ|TJ|D>_<F2>`).
/// Axis order is always **F1 first, F2 second** (`f1/f2`) per the NMReDATA v2.0 spec.
#[derive(Clone, Debug)]
pub struct NmredataPeak2d {
    pub f1_ppm: f64,
    pub f2_ppm: f64,
    /// Optional assignment label replacing `f1_ppm` (must match F1 nucleus and exist in `NMREDATA_ASSIGNMENT`).
    pub f1_label: Option<String>,
    /// Optional assignment label replacing `f2_ppm` (must match F2 nucleus and exist in `NMREDATA_ASSIGNMENT`).
    pub f2_label: Option<String>,
    /// Relative intensity (percent of strongest pick), optional.
    pub rel_intensity: Option<f64>,
    pub note: Option<String>,
}

/// One 2D correlation block (`NMREDATA_2D_<F1>_<interaction>_<F2>`).
#[derive(Clone, Debug)]
pub struct Nmredata2d {
    /// Correlation type, e.g. `"HSQC"`, `"HMQC"`, `"HMBC"`, `"COSY"`, `"TOCSY"`, `"HSQC-TOCSY"`, `"NOESY"`, `"ROESY"`.
    pub cor_type: String,
    pub f2_nucleus: String,
    pub f1_nucleus: String,
    pub larmor_mhz: f64,
    pub peaks: Vec<NmredataPeak2d>,
}

/// One verified scalar coupling entry in `NMREDATA_J`.
#[derive(Clone, Debug)]
pub struct NmredataCoupling {
    pub label_a: String,
    pub label_b: String,
    pub j_hz: f64,
    pub note: Option<String>,
}

/// Complete NMReDATA v2.0 export payload.
#[derive(Clone, Debug)]
pub struct NmredataDocument<'a> {
    pub title: String,
    pub id: String,
    pub solvent: Option<String>,
    pub molecule: &'a Molecule,
    pub assignments: Vec<NmredataAssignment>,
    /// Groups of interchangeable labels (e.g. diastereotopic implicit `CH₂` pairs `["H3a", "H3b"]`).
    /// When non-empty, `NMREDATA_LEVEL` is set to `1`.
    pub interchangeable: Vec<Vec<String>>,
    pub spectra_1d: Vec<Nmredata1d>,
    pub spectra_2d: Vec<Nmredata2d>,
    pub couplings: Vec<NmredataCoupling>,
    pub comments: Vec<String>,
}

/// Sanitize an NMReDATA value so it cannot break SDF tags (`\n`, `$$$$`),
/// NMReDATA line terminators (`\`), or inline comment delimiters (`;`).
fn sanitize_value(text: &str) -> String {
    let mut s = text
        .replace(['\r', '\n'], " ")
        .replace('\\', "/")
        .replace(';', ",");
    while s.contains("$$$$") {
        s = s.replace("$$$$", "$ $ $ $");
    }
    s.trim().to_owned()
}

fn sanitize_label(label: &str) -> String {
    let cleaned: String = label
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-'))
        .collect();
    if cleaned.is_empty() {
        "L".to_owned()
    } else {
        cleaned
    }
}

fn normalize_multiplicity(code: &str) -> String {
    let trimmed = code.trim();
    if trimmed.eq_ignore_ascii_case("br s") || trimmed.eq_ignore_ascii_case("br. s") {
        return "bs".to_owned();
    }
    if trimmed.eq_ignore_ascii_case("br d") {
        return "bd".to_owned();
    }
    if trimmed.eq_ignore_ascii_case("br t") {
        return "bt".to_owned();
    }
    if trimmed.eq_ignore_ascii_case("br m") {
        return "bm".to_owned();
    }
    sanitize_value(trimmed)
}

/// Standard V2000 default neutral/charged valences so we only write the explicit
/// `vvv` valence field when the atom's actual valence differs from V2000 defaults.
fn v2000_default_valence(element: &str, charge: i8) -> Option<usize> {
    let base: i32 = match element {
        "H" | "F" | "Cl" | "Br" | "I" => 1,
        "O" | "S" => 2,
        "B" | "N" | "P" => 3,
        "C" | "Si" => 4,
        _ => return None,
    };
    let adjusted = match (element, charge) {
        ("C" | "Si", c) => base - i32::from(c.abs()),
        ("B", -1) => 4,
        ("B", c) => base - i32::from(c.abs()),
        ("N" | "P" | "O" | "S", c) => base + i32::from(c),
        ("F" | "Cl" | "Br" | "I", c) => base + i32::from(c),
        _ => base,
    };
    (adjusted >= 0).then_some(adjusted as usize)
}

/// Attempt to assign concrete Kekulé single (`1`) / double (`2`) orders to all
/// aromatic (`order == 4`) bonds so MDL V2000 receives no query bond code `4`.
fn kekulize_aromatic_bonds(m: &Molecule, orders: &mut [u8]) -> bool {
    let arom_bonds: Vec<usize> = m
        .bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| b.order == 4)
        .map(|(i, _)| i)
        .collect();
    if arom_bonds.is_empty() {
        return true;
    }

    // Track which aromatic atoms need exactly one aromatic double bond.
    let mut needs_double = vec![false; m.atoms.len()];
    let mut non_arom_order = vec![0usize; m.atoms.len()];
    for (idx, b) in m.bonds.iter().enumerate() {
        if b.order != 4 {
            let ord = usize::from(orders[idx]);
            non_arom_order[b.a] += ord;
            non_arom_order[b.b] += ord;
        }
    }
    let mut arom_deg = vec![0usize; m.atoms.len()];
    for &bi in &arom_bonds {
        arom_deg[m.bonds[bi].a] += 1;
        arom_deg[m.bonds[bi].b] += 1;
    }
    for (i, atom) in m.atoms.iter().enumerate() {
        if arom_deg[i] == 0 {
            continue;
        }
        let target_v = v2000_default_valence(&atom.element, atom.charge).unwrap_or(0);
        let used = non_arom_order[i] + atom.hydrogens + arom_deg[i];
        if target_v == used + 1 {
            needs_double[i] = true;
        } else if target_v != used {
            // Heteroatoms like pyrrole N (used = 3 = target_v) or furan O (used = 2 = target_v)
            // take zero aromatic double bonds. Anything else fails cleanly.
            return false;
        }
    }

    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); m.atoms.len()];
    for &bi in &arom_bonds {
        let (a, b) = (m.bonds[bi].a, m.bonds[bi].b);
        if needs_double[a] && needs_double[b] {
            adj[a].push((b, bi));
            adj[b].push((a, bi));
        }
    }
    let to_match: Vec<usize> = (0..m.atoms.len()).filter(|&i| needs_double[i]).collect();
    if !to_match.len().is_multiple_of(2) {
        return false;
    }

    let mut matched = vec![false; m.atoms.len()];
    let mut chosen_double = vec![false; m.bonds.len()];
    fn dfs(
        pos: usize,
        to_match: &[usize],
        adj: &[Vec<(usize, usize)>],
        matched: &mut [bool],
        chosen: &mut [bool],
    ) -> bool {
        let mut p = pos;
        while p < to_match.len() && matched[to_match[p]] {
            p += 1;
        }
        if p == to_match.len() {
            return true;
        }
        let u = to_match[p];
        matched[u] = true;
        for &(v, bi) in &adj[u] {
            if !matched[v] {
                matched[v] = true;
                chosen[bi] = true;
                if dfs(p + 1, to_match, adj, matched, chosen) {
                    return true;
                }
                chosen[bi] = false;
                matched[v] = false;
            }
        }
        matched[u] = false;
        false
    }

    if !dfs(0, &to_match, &adj, &mut matched, &mut chosen_double) {
        return false;
    }
    for &bi in &arom_bonds {
        orders[bi] = if chosen_double[bi] { 2 } else { 1 };
    }
    true
}

/// Serialize a `Molecule` to an MDL V2000 Molfile block (up to `M  END\n`).
///
/// Returns `(mol_block, atom_id_to_1based_index, warnings)`.
/// - Y coordinates are negated to match V2000's Y-up convention.
/// - Aromatic bonds (`order == 4`) are kekulized to concrete `1`/`2` bonds where possible.
/// - Explicit V2000 `vvv` valence fields are written whenever an atom's actual valence
///   differs from V2000 defaults (preserving `[CH3]`, pyrrole `nH`, and dative `NH₃→M`).
/// - Double bonds on `auto_layout` structures receive stereo code `3` (E/Z unspecified)
///   so spring-layout 2D coordinates never imply false E/Z stereochemistry.
pub fn write_mol_v2000(
    title: &str,
    m: &Molecule,
) -> Result<(String, BTreeMap<u64, usize>, Vec<String>)> {
    if m.atoms.is_empty() {
        return Err("Cannot write V2000 MOL block for an empty structure.".into());
    }
    if m.atoms.len() > 999 || m.bonds.len() > 999 {
        return Err(format!(
            "Structure ({} atoms, {} bonds) exceeds MDL V2000 limit of 999.",
            m.atoms.len(),
            m.bonds.len()
        ));
    }

    let mut id_to_idx = BTreeMap::new();
    for (i, atom) in m.atoms.iter().enumerate() {
        if atom.element.is_empty() || atom.element.len() > 3 || !atom.element.is_ascii() {
            return Err(format!(
                "Invalid element symbol {:?} for V2000 MOL export.",
                atom.element
            ));
        }
        if !atom.xy[0].is_finite() || !atom.xy[1].is_finite() {
            return Err("Non-finite 2D coordinates cannot be exported to V2000 MOL.".into());
        }
        id_to_idx.insert(atom.id, i + 1);
    }

    let mut warnings = Vec::new();
    let mut orders: Vec<u8> = Vec::with_capacity(m.bonds.len());
    let mut simplified_bonds = 0usize;
    for bond in &m.bonds {
        if bond.a >= m.atoms.len() || bond.b >= m.atoms.len() {
            return Err("Bond atom index out of range in structure.".into());
        }
        let ord = match bond.order {
            1..=4 => bond.order,
            5 | 7 => {
                simplified_bonds += 1;
                1
            }
            other => {
                return Err(format!(
                    "Unsupported bond order {other} for V2000 MOL export."
                ));
            }
        };
        orders.push(ord);
    }

    if !kekulize_aromatic_bonds(m, &mut orders) {
        warnings
            .push("Aromatic ring could not be kekulized and retained V2000 bond order 4.".into());
    }

    // Compute per-atom explicit bond-order sum (using concrete exported orders) to decide
    // whether an explicit V2000 `vvv` valence column is needed to preserve hydrogen counts.
    let mut bond_sum = vec![0usize; m.atoms.len()];
    for (bond, &ord) in m.bonds.iter().zip(&orders) {
        let contribution = usize::from(if ord == 4 { 1 } else { ord });
        bond_sum[bond.a] += contribution;
        bond_sum[bond.b] += contribution;
    }

    let mut out = String::with_capacity(m.atoms.len() * 72 + m.bonds.len() * 24 + 256);
    let clean_title = sanitize_value(if title.trim().is_empty() {
        "ReNMR Structure"
    } else {
        title
    });
    writeln!(out, "{clean_title}").unwrap();
    // V2000 header line 2: program name (cols 3..10), timestamp (cols 11..20), "2D" at cols 21..22.
    writeln!(out, "  ReNMR             2D").unwrap();
    writeln!(out).unwrap();
    writeln!(
        out,
        "{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000",
        m.atoms.len(),
        m.bonds.len()
    )
    .unwrap();

    let mut unexpressed_stereo = false;
    for (i, atom) in m.atoms.iter().enumerate() {
        if m.auto_layout && !atom.stereo.is_empty() {
            unexpressed_stereo = true;
        }
        let x = atom.xy[0];
        let y = -atom.xy[1]; // V2000 Y points up; internal ReNMR/ReShiki Y points down.
        let z = 0.0_f64;
        let actual_valence = bond_sum[i] + atom.hydrogens;
        let vvv: u8 = match v2000_default_valence(&atom.element, atom.charge) {
            Some(def) if actual_valence != def => {
                if actual_valence == 0 {
                    15
                } else {
                    actual_valence.min(14) as u8
                }
            }
            _ => 0,
        };
        writeln!(
            out,
            "{x:>10.4}{y:>10.4}{z:>10.4} {:<3} 0  0  0  0  0{:>3}  0  0  0  0  0  0",
            atom.element, vvv
        )
        .unwrap();
    }

    for (bond, &order) in m.bonds.iter().zip(&orders) {
        if m.auto_layout && !bond.stereo.is_empty() && order == 2 {
            unexpressed_stereo = true;
        }
        let stereo = if order == 2 {
            if bond.stereo == "3" || m.auto_layout {
                3
            } else {
                0
            }
        } else {
            match bond.stereo.as_str() {
                "1" => 1,
                "4" => 4,
                "6" => 6,
                _ => match bond.display.to_ascii_lowercase().as_str() {
                    "wedge" | "up" => 1,
                    "hash" | "down" => 6,
                    "wavy" | "either" => 4,
                    _ => 0,
                },
            }
        };
        writeln!(
            out,
            "{:>3}{:>3}{:>3}{:>3}  0  0  0",
            bond.a + 1,
            bond.b + 1,
            order,
            stereo
        )
        .unwrap();
    }

    if unexpressed_stereo {
        warnings.push(
            "2D coordinates were auto-generated from SMILES; stereocenters and E/Z geometry are not encoded in the V2000 coordinates."
                .into(),
        );
    }
    if simplified_bonds > 0 {
        warnings.push(format!(
            "{simplified_bonds} dative/partial coordination bond(s) were written as single bonds in the V2000 MOL block."
        ));
    }
    if !m.attachments.is_empty() {
        warnings.push(format!(
            "{} haptic / multi-center attachment(s) cannot be represented in standard MDL V2000 and were omitted from the MOL block.",
            m.attachments.len()
        ));
    }

    let charges: Vec<(usize, i8)> = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.charge != 0)
        .map(|(i, a)| (i + 1, a.charge.clamp(-15, 15)))
        .collect();
    for chunk in charges.chunks(8) {
        write!(out, "M  CHG{:>3}", chunk.len()).unwrap();
        for &(idx, chg) in chunk {
            write!(out, " {:>3} {:>3}", idx, chg).unwrap();
        }
        out.push('\n');
    }

    let isotopes: Vec<(usize, u32)> = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.isotope != 0)
        .map(|(i, a)| (i + 1, a.isotope))
        .collect();
    for chunk in isotopes.chunks(8) {
        write!(out, "M  ISO{:>3}", chunk.len()).unwrap();
        for &(idx, iso) in chunk {
            write!(out, " {:>3} {:>3}", idx, iso).unwrap();
        }
        out.push('\n');
    }

    writeln!(out, "M  END").unwrap();
    Ok((out, id_to_idx, warnings))
}

fn write_tag(out: &mut String, name: &str, lines: &[String]) {
    if lines.is_empty() {
        return;
    }
    writeln!(out, ">  <{name}>").unwrap();
    for line in lines {
        writeln!(out, "{line}\\").unwrap();
    }
    writeln!(out).unwrap();
}

/// Preserve chemical element case (`1H`, `13C`, `29Si`, `195Pt`) and reject unknown/empty nuclei.
fn tag_nucleus(nuc: &str) -> Result<String> {
    let clean: String = nuc
        .trim_start_matches('^')
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect();
    if clean.is_empty() {
        return Err("Cannot export NMReDATA: spectrum observe nucleus is unknown.".into());
    }
    Ok(clean)
}

fn two_d_interaction_code(cor_type: &str) -> &'static str {
    let lower = cor_type.to_ascii_lowercase();
    if lower.contains("noesy") || lower.contains("roesy") {
        "D"
    } else if lower.contains("tocsy") {
        "TJ"
    } else if lower.contains("hsqc") || lower.contains("hmqc") {
        "1J"
    } else {
        "NJ"
    }
}

/// Write a complete NMReDATA v2.0 `.nmredata.sdf` record.
///
/// Validates that at least one assignment exists (mandatory per NMReDATA v2.0) and that
/// every label referenced in `NMREDATA_J`, `Interchangeable=`, or 2D peaks is declared in
/// `NMREDATA_ASSIGNMENT`.
pub fn write_sdf(doc: &NmredataDocument<'_>) -> Result<String> {
    let (mol_block, _id_map, mol_warnings) = write_mol_v2000(&doc.title, doc.molecule)?;

    let valid_assignments: Vec<&NmredataAssignment> = doc
        .assignments
        .iter()
        .filter(|a| a.shift_ppm.is_finite() && !a.atoms.is_empty())
        .collect();
    if valid_assignments.is_empty() {
        return Err(
            "NMReDATA v2.0 requires at least one atom assignment. Assign a signal (or run Fit & assign) before exporting."
                .into(),
        );
    }

    let mut declared_labels: HashSet<String> = HashSet::new();
    let mut assign_lines = Vec::with_capacity(valid_assignments.len() + doc.interchangeable.len());
    for a in &valid_assignments {
        let lbl = sanitize_label(&a.label);
        if !declared_labels.insert(lbl.clone()) {
            return Err(format!("Duplicate NMReDATA assignment label '{lbl}'."));
        }
        let refs = a
            .atoms
            .iter()
            .map(NmredataAtomRef::format)
            .collect::<Vec<_>>()
            .join(", ");
        let mut line = format!("{lbl}, {:.4}, {refs}", a.shift_ppm);
        if let Some(note) = &a.note {
            let n = sanitize_value(note);
            if !n.is_empty() {
                let _ = write!(line, " ; {n}");
            }
        }
        assign_lines.push(line);
    }

    let mut has_interchangeable = false;
    for group in &doc.interchangeable {
        let clean: Vec<String> = group.iter().map(|s| sanitize_label(s)).collect();
        if clean.len() >= 2 {
            for lbl in &clean {
                if !declared_labels.contains(lbl) {
                    return Err(format!(
                        "NMReDATA Interchangeable references unknown assignment label '{lbl}'."
                    ));
                }
            }
            assign_lines.push(format!("Interchangeable={}", clean.join(", ")));
            has_interchangeable = true;
        }
    }

    for c in &doc.couplings {
        let la = sanitize_label(&c.label_a);
        let lb = sanitize_label(&c.label_b);
        if !declared_labels.contains(&la) || !declared_labels.contains(&lb) {
            return Err(format!(
                "NMReDATA_J references undeclared assignment label ({la}, {lb})."
            ));
        }
    }

    let mut out = String::with_capacity(mol_block.len() + 2048);
    out.push_str(&mol_block);

    write_tag(&mut out, "NMREDATA_VERSION", &["2.0".into()]);
    let level = if has_interchangeable { "1" } else { "0" };
    write_tag(&mut out, "NMREDATA_LEVEL", &[level.into()]);

    // NMREDATA_ID requires every line to be `key=value\` (verified against NmredataReader.java).
    let mut id_lines = Vec::new();
    let title = sanitize_value(if doc.title.trim().is_empty() {
        "ReNMR Study"
    } else {
        &doc.title
    });
    id_lines.push(format!("Title={title}"));
    let db_id = sanitize_value(if doc.id.trim().is_empty() {
        "ReNMR"
    } else {
        &doc.id
    });
    id_lines.push(format!("DB_ID={db_id}"));
    let mut all_comments: Vec<String> = doc.comments.iter().map(|c| sanitize_value(c)).collect();
    all_comments.extend(mol_warnings.into_iter().map(|w| sanitize_value(&w)));
    all_comments.retain(|c| !c.is_empty());
    if !all_comments.is_empty() {
        id_lines.push(format!("Comment={}", all_comments.join(" | ")));
    }
    write_tag(&mut out, "NMREDATA_ID", &id_lines);

    if let Some(sol) = &doc.solvent {
        let s = sanitize_value(sol);
        if !s.is_empty() {
            write_tag(&mut out, "NMREDATA_SOLVENT", &[s]);
        }
    }

    write_tag(&mut out, "NMREDATA_ASSIGNMENT", &assign_lines);

    if !doc.couplings.is_empty() {
        let mut lines = Vec::with_capacity(doc.couplings.len());
        for c in &doc.couplings {
            if c.j_hz.is_finite() {
                let mut line = format!(
                    "{}, {}, {:.2}",
                    sanitize_label(&c.label_a),
                    sanitize_label(&c.label_b),
                    c.j_hz
                );
                if let Some(note) = &c.note {
                    let n = sanitize_value(note);
                    if !n.is_empty() {
                        let _ = write!(line, " ; {n}");
                    }
                }
                lines.push(line);
            }
        }
        write_tag(&mut out, "NMREDATA_J", &lines);
    }

    let mut tag_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut unique_tag = |base: String| -> String {
        let count = tag_counts.entry(base.clone()).or_insert(0);
        *count += 1;
        if *count == 1 {
            base
        } else {
            format!("{base}#{count}")
        }
    };

    for spec in &doc.spectra_1d {
        if spec.signals.is_empty() || !spec.larmor_mhz.is_finite() || spec.larmor_mhz <= 0.0 {
            continue;
        }
        let nuc = tag_nucleus(&spec.nucleus)?;
        let mut lines = Vec::with_capacity(spec.signals.len() + 4);
        lines.push(format!("Larmor={:.4}", spec.larmor_mhz));
        if let Some(seq) = &spec.sequence {
            let clean_seq = sanitize_value(seq);
            if !clean_seq.is_empty() {
                lines.push(format!("Sequence={clean_seq}"));
            }
        }
        if let Some(pp) = &spec.pulse_program {
            let clean_pp = sanitize_value(pp);
            if !clean_pp.is_empty() {
                lines.push(format!("Pulseprogram={clean_pp}"));
            }
        }
        lines.push("Spectrum_Location=none".into());
        for sig in &spec.signals {
            if !sig.ppm.is_finite() {
                continue;
            }
            let mut parts = Vec::new();
            // Never write negative ranges with '-' (unparseable by NmredataReader, e.g. -8.1--8.2).
            if let Some([hi, lo]) = sig.range
                && hi.is_finite()
                && lo.is_finite()
                && hi >= 0.0
                && lo >= 0.0
            {
                parts.push(format!("{hi:.4}-{lo:.4}"));
            } else {
                parts.push(format!("{:.4}", sig.ppm));
            }
            // Canonical attribute order: S, J, N, L, E.
            if let Some(mult) = &sig.multiplicity {
                let m = normalize_multiplicity(mult);
                if !m.is_empty() {
                    parts.push(format!("S={m}"));
                }
            }
            if !sig.j_hz.is_empty() {
                let js = sig
                    .j_hz
                    .iter()
                    .filter(|j| j.is_finite())
                    .map(|j| format!("{j:.2}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                if !js.is_empty() {
                    parts.push(format!("J={js}"));
                }
            }
            let n_val = sig.count_n.or_else(|| {
                sig.carbon_type.and_then(|ct| match ct {
                    CarbonType::C => Some(0),
                    CarbonType::CH => Some(1),
                    CarbonType::CH2 => Some(2),
                    CarbonType::CH3 => Some(3),
                    _ => None,
                })
            });
            if let Some(n) = n_val {
                parts.push(format!("N={n}"));
            }
            let clean_labels: Vec<String> = sig
                .labels
                .iter()
                .map(|l| sanitize_label(l))
                .filter(|l| declared_labels.contains(l))
                .collect();
            if !clean_labels.is_empty() {
                parts.push(format!("L={}", clean_labels.join(", ")));
            }
            if let Some(e) = sig.integral_e
                && e.is_finite()
            {
                parts.push(format!("E={e:.2}"));
            }
            let mut line = parts.join(", ");
            if let Some(note) = &sig.note {
                let n = sanitize_value(note);
                if !n.is_empty() {
                    let _ = write!(line, " ; {n}");
                }
            }
            lines.push(line);
        }
        let tag = unique_tag(format!("NMREDATA_1D_{nuc}"));
        write_tag(&mut out, &tag, &lines);
    }

    for spec in &doc.spectra_2d {
        if spec.peaks.is_empty() || !spec.larmor_mhz.is_finite() || spec.larmor_mhz <= 0.0 {
            continue;
        }
        let f2 = tag_nucleus(&spec.f2_nucleus)?;
        let f1 = tag_nucleus(&spec.f1_nucleus)?;
        let cor = sanitize_value(&spec.cor_type);
        let code = two_d_interaction_code(&cor);
        let base_tag = format!("NMREDATA_2D_{f1}_{code}_{f2}");
        let mut lines = Vec::with_capacity(spec.peaks.len() + 3);
        lines.push(format!("CorType={cor}"));
        lines.push(format!("Larmor={:.4}", spec.larmor_mhz));
        lines.push("Spectrum_Location=none".into());
        for pk in &spec.peaks {
            if !pk.f1_ppm.is_finite() || !pk.f2_ppm.is_finite() {
                continue;
            }
            let f1_str = pk
                .f1_label
                .as_deref()
                .map(sanitize_label)
                .filter(|l| declared_labels.contains(l))
                .unwrap_or_else(|| format!("{:.4}", pk.f1_ppm));
            let f2_str = pk
                .f2_label
                .as_deref()
                .map(sanitize_label)
                .filter(|l| declared_labels.contains(l))
                .unwrap_or_else(|| format!("{:.4}", pk.f2_ppm));
            let mut parts = vec![format!("{f1_str}/{f2_str}")];
            if let Some(inten) = pk.rel_intensity
                && inten.is_finite()
            {
                parts.push(format!("I={inten:.1}"));
            }
            let mut line = parts.join(", ");
            if let Some(note) = &pk.note {
                let n = sanitize_value(note);
                if !n.is_empty() {
                    let _ = write!(line, " ; {n}");
                }
            }
            lines.push(line);
        }
        let tag = unique_tag(base_tag);
        write_tag(&mut out, &tag, &lines);
    }

    writeln!(out, "$$$$").unwrap();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure;

    #[test]
    fn mol_v2000_round_trips_upright_kekulizes_aromatics_and_preserves_pyrrole_nh() {
        let m = structure::parse("c1cc[nH]c1").expect("parse pyrrole");
        let (mol_text, id_map, warnings) = write_mol_v2000("Pyrrole", &m).unwrap();
        assert!(warnings.is_empty(), "warnings: {warnings:?}");
        assert_eq!(id_map.len(), m.atoms.len());
        let line2 = mol_text.lines().nth(1).unwrap();
        assert_eq!(
            &line2[20..22],
            "2D",
            "V2000 2D marker must sit at cols 21-22"
        );
        let reparsed = structure::parse(&mol_text).expect("reparse pyrrole V2000");
        assert_eq!(reparsed.atoms.len(), m.atoms.len());
        // No query bond order 4 should remain in the kekulized pyrrole MOL block.
        assert!(reparsed.bonds.iter().all(|b| b.order == 1 || b.order == 2));
        // Pyrrole N keeps its 1 H!
        let n_atom = reparsed.atoms.iter().find(|a| a.element == "N").unwrap();
        assert_eq!(n_atom.hydrogens, 1);
    }

    #[test]
    fn write_sdf_emits_spec_compliant_nmredata_v2_and_validates_labels() {
        let mut m = structure::parse("CCO").expect("ethanol");
        // Simulate a dative coordination bond & haptic attachment to verify V2000 safety.
        m.bonds[0].order = 5;
        m.attachments.push(structure::Attachment {
            anchor: 99,
            endpoint: Some(0),
            members: vec![1, 2],
            order: 1,
            ..Default::default()
        });

        let doc = NmredataDocument {
            title: "Ethanol test".into(),
            id: "ReNMR-test-01".into(),
            solvent: Some("CDCl3".into()),
            molecule: &m,
            assignments: vec![
                NmredataAssignment {
                    label: "H1".into(),
                    shift_ppm: 1.24,
                    atoms: vec![NmredataAtomRef::AttachedH(1)],
                    note: None,
                },
                NmredataAssignment {
                    label: "H2a".into(),
                    shift_ppm: 3.71,
                    atoms: vec![NmredataAtomRef::AttachedH(2)],
                    note: None,
                },
                NmredataAssignment {
                    label: "H2b".into(),
                    shift_ppm: 3.65,
                    atoms: vec![NmredataAtomRef::AttachedH(2)],
                    note: None,
                },
                NmredataAssignment {
                    label: "C2".into(),
                    shift_ppm: 58.3,
                    atoms: vec![NmredataAtomRef::AtomIndex(2)],
                    note: None,
                },
            ],
            interchangeable: vec![vec!["H2a".into(), "H2b".into()]],
            spectra_1d: vec![
                Nmredata1d {
                    nucleus: "1H".into(),
                    larmor_mhz: 500.13,
                    pulse_program: Some("zg30".into()),
                    sequence: None,
                    signals: vec![
                        NmredataSignal1d {
                            ppm: 3.71,
                            range: None,
                            multiplicity: Some("br s".into()),
                            j_hz: vec![7.0],
                            count_n: Some(1),
                            integral_e: Some(1.04),
                            carbon_type: None,
                            labels: vec!["H2a".into()],
                            note: None,
                        },
                        // Negative hydride range must emit center shift, never `-8.1--8.2`
                        NmredataSignal1d {
                            ppm: -8.15,
                            range: Some([-8.10, -8.20]),
                            multiplicity: Some("m".into()),
                            j_hz: vec![],
                            count_n: Some(1),
                            integral_e: None,
                            carbon_type: None,
                            labels: vec![],
                            note: None,
                        },
                    ],
                },
                Nmredata1d {
                    nucleus: "13C".into(),
                    larmor_mhz: 125.77,
                    pulse_program: Some("zgpg30".into()),
                    sequence: None,
                    signals: vec![NmredataSignal1d {
                        ppm: 58.3,
                        range: None,
                        multiplicity: None,
                        j_hz: vec![],
                        count_n: None,
                        integral_e: None,
                        carbon_type: Some(CarbonType::CH2),
                        labels: vec!["C2".into()],
                        note: None,
                    }],
                },
            ],
            spectra_2d: vec![Nmredata2d {
                cor_type: "HSQC".into(),
                f2_nucleus: "1H".into(),
                f1_nucleus: "13C".into(),
                larmor_mhz: 500.13,
                peaks: vec![NmredataPeak2d {
                    f1_ppm: 58.3,
                    f2_ppm: 3.71,
                    f1_label: Some("C2".into()),
                    f2_label: Some("H2a".into()),
                    rel_intensity: Some(100.0),
                    note: None,
                }],
            }],
            couplings: vec![NmredataCoupling {
                label_a: "H2a".into(),
                label_b: "H1".into(),
                j_hz: 7.0,
                note: None,
            }],
            comments: vec!["Exported by ReNMR".into()],
        };

        let sdf = write_sdf(&doc).expect("write NMReDATA SDF");
        assert!(sdf.contains(">  <NMREDATA_VERSION>\n2.0\\"));
        assert!(sdf.contains(">  <NMREDATA_LEVEL>\n1\\"));
        assert!(sdf.contains(">  <NMREDATA_ID>\nTitle=Ethanol test\\\nDB_ID=ReNMR-test-01\\"));
        assert!(sdf.contains("Comment=Exported by ReNMR"));
        assert!(sdf.contains("H2a, 3.7100, H2\\"));
        assert!(sdf.contains("Interchangeable=H2a, H2b\\"));
        assert!(sdf.contains("3.7100, S=bs, J=7.00, N=1, L=H2a, E=1.04\\"));
        assert!(sdf.contains("-8.1500, S=m, N=1\\"));
        assert!(!sdf.contains("-8.1000--8.2000"));
        assert!(sdf.contains("58.3000, N=2, L=C2\\"));
        assert!(sdf.contains(">  <NMREDATA_2D_13C_1J_1H>\nCorType=HSQC\\"));
        assert!(sdf.contains("Spectrum_Location=none\\"));
        assert!(sdf.contains("C2/H2a, I=100.0\\"));
        assert!(sdf.contains(">  <NMREDATA_J>\nH2a, H1, 7.00\\"));
        assert!(sdf.trim_end().ends_with("$$$$"));

        // Rejects empty assignments (B5)
        let mut no_assign = doc.clone();
        no_assign.assignments.clear();
        no_assign.interchangeable.clear();
        no_assign.couplings.clear();
        assert!(write_sdf(&no_assign).is_err());

        // Rejects undeclared coupling label
        let mut bad_j = doc;
        bad_j.couplings[0].label_b = "NO_SUCH_LABEL".into();
        assert!(write_sdf(&bad_j).is_err());
    }
}
