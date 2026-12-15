//! Structure hypotheses. Drawing IDs survive fitting. Bond endpoints index
//! `atoms` and each spin maps to a parent ID followed by explicit proton IDs.
//! Parse a fresh revision on edit and discard assignments to older revisions.
use crate::{Result, spin::System};
use std::collections::{BTreeMap, HashSet};

pub mod heteronuclear;
mod predict;
mod read;
mod stereo;
pub use stereo::KarplusCheck;
#[cfg(test)]
mod tests;

#[derive(Clone, Debug, Default)]
pub struct Atom {
    pub id: u64,
    pub element: String,
    pub xy: [f64; 2],
    pub charge: i8,
    pub isotope: u32,
    pub map_num: u32,
    /// Protium on this atom *without* its own drawing vertex.
    pub hydrogens: usize,
    pub aromatic: bool,
    /// Source winding/parity and ordered stereo neighbors, where provided.
    pub stereo: String,
    pub stereo_neighbors: Vec<u64>,
}

#[derive(Clone, Debug, Default)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    /// Single, double, triple, aromatic (4), dative a→b (5) or partial 1.5 (7).
    pub order: u8,
    pub stereo: String,
    pub stereo_atoms: Vec<u64>,
    pub display: String,
    pub projection: bool,
}

/// Multi-center (haptic / π) coordination from a ReShiki drawing.
/// `endpoint` is `None` for an unbonded contracted haptic ligand such as isolated `Cp*`.
#[derive(Clone, Debug, Default)]
pub struct Attachment {
    pub anchor: u64,
    pub endpoint: Option<usize>,
    pub members: Vec<usize>,
    pub order: u8,
    pub display: String,
    pub projection: bool,
    /// True when the source bond ran from the multi-center anchor to `endpoint`.
    pub from_anchor: bool,
    pub xy: [f64; 2],
}

/// Contracted ReShiki group label retained for faithful depiction.
#[derive(Clone, Debug, Default)]
pub struct Abbreviation {
    pub label: String,
    pub reverse_label: String,
    pub anchor: u64,
    pub exit: Option<u64>,
    pub members: Vec<u64>,
}

pub type Point3 = [f64; 3];

/// Coordinates in Å indexed by drawing ID. Added hydrogens are indexed
/// separately by parent ID and ordinal. Weights need not sum to one.
#[derive(Clone, Debug)]
pub struct Conformer {
    pub xyz: BTreeMap<u64, Point3>,
    pub hydrogens: BTreeMap<u64, Vec<Point3>>,
    pub weight: f64,
}

#[derive(Clone, Debug, Default)]
pub struct Molecule {
    /// True when the 2D display coordinates were generated rather than supplied.
    pub auto_layout: bool,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub attachments: Vec<Attachment>,
    pub abbreviations: Vec<Abbreviation>,
    pub conformers: Vec<Conformer>,
    /// Content fingerprint of the pasted input, including geometry.
    pub revision: String,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Prediction {
    pub system: System,
    /// Indexed in spin order. The parent always comes first, even for
    /// protons with explicit IDs. Fit results preserve this order.
    pub atom_ids: Vec<Vec<u64>>,
    pub warnings: Vec<String>,
    pub revision: String,
}

impl Prediction {
    pub fn spin_for_atom(&self, atom_id: u64) -> Option<usize> {
        self.atom_ids.iter().position(|ids| ids.contains(&atom_id))
    }
}

/// Metal boundaries supported in ligand graphs. Symbols are case-sensitive.
/// This classifies connectivity, without assigning oxidation states or geometry.
pub fn is_metal(element: &str) -> bool {
    matches!(
        element,
        "Li" | "Na" | "K" | "Rb" | "Cs" | "Be" | "Mg" | "Ca" | "Sr" | "Ba"
    ) || matches!(
        element,
        "Sc" | "Ti" | "V" | "Cr" | "Mn" | "Fe" | "Co" | "Ni" | "Cu" | "Zn"
    ) || matches!(
        element,
        "Y" | "Zr" | "Nb" | "Mo" | "Tc" | "Ru" | "Rh" | "Pd" | "Ag" | "Cd"
    ) || matches!(
        element,
        "La" | "Ce" | "Pr" | "Nd" | "Pm" | "Sm" | "Eu" | "Gd"
    ) || matches!(element, "Tb" | "Dy" | "Ho" | "Er" | "Tm" | "Yb" | "Lu")
        || matches!(
            element,
            "Hf" | "Ta" | "W" | "Re" | "Os" | "Ir" | "Pt" | "Au" | "Hg"
        )
        || matches!(element, "Al" | "Ga" | "In" | "Tl" | "Sn" | "Pb" | "Bi")
}

/// Paste a ReShiki clipboard string, native JSON document, MDL V2000 or V3000
/// molecule, or small SMILES with bracketed metals. Drawing coordinates use y down.
pub fn parse(text: &str) -> Result<Molecule> {
    let mut m = parse_unlaid(text)?;
    if m.atoms.iter().all(|a| a.xy == [0.; 2]) {
        m.layout();
    }
    Ok(m)
}

/// As [parse], skipping the automatic sketch for screening many hypotheses.
pub fn parse_unlaid(text: &str) -> Result<Molecule> {
    let source = text.trim();
    let mut m = if source.starts_with('{')
        || source.starts_with("RESHIKI_DRAWING_V1")
        || source.starts_with("MORUNO_DRAWING_V1")
    {
        read::reshiki(&source[source.find('{').ok_or("Missing drawing JSON")?..])?
    } else if text
        .lines()
        .take(4)
        .any(|s| s.trim_end().ends_with("V3000"))
    {
        read::mol_v3000(text)?
    } else if text
        .lines()
        .take(4)
        .any(|s| s.trim_end().ends_with("V2000"))
    {
        read::mol(text)?
    } else {
        read::smiles(source)?
    };
    // Stable FNV-1a change detector. The file format version alone is not
    // a revision, and e.g. a stereo-only edit must invalidate assignments.
    let hash = source.bytes().fold(0xcbf29ce484222325_u64, |x, b| {
        (x ^ b as u64).wrapping_mul(0x100000001b3)
    });
    m.revision = format!("{hash:016x}");
    Ok(m)
}

type Neighbors = Vec<Vec<(usize, u8)>>;
impl Molecule {
    // Count metal substitution locally. Ring and shift analysis must never
    // traverse a metal to another ligand.
    fn ligand_neighbors(&self) -> Neighbors {
        let mut graph = vec![vec![]; self.atoms.len()];
        for &Bond { a, b, order, .. } in &self.bonds {
            if !is_metal(&self.atoms[a].element) {
                graph[a].push((b, order));
            }
            if !is_metal(&self.atoms[b].element) {
                graph[b].push((a, order));
            }
        }
        graph
    }

    /// Reconcile explicit vertices, bracket hydrogen counts and normal
    /// organic valence after all ring closures and charge records are read.
    fn finish(mut self, fixed: Vec<bool>) -> Result<Self> {
        let n = self.atoms.len();
        if !(1..=512).contains(&n) {
            return Err("Select a molecule with 1–512 atoms".into());
        }
        let mut seen = HashSet::new();
        for &Bond { a, b, order, .. } in &self.bonds {
            if a >= n
                || b >= n
                || a == b
                || !matches!(order, 1..=5 | 7)
                || !seen.insert((a.min(b), a.max(b)))
            {
                return Err("Invalid, duplicate or unsupported chemical bond".into());
            }
            if order == 4 {
                self.atoms[a].aromatic = true;
                self.atoms[b].aromatic = true;
            }
        }
        for att in &self.attachments {
            if att.members.is_empty() || att.members.iter().any(|&i| i >= n) {
                return Err("Invalid, duplicate or unsupported chemical bond".into());
            }
            if let Some(ep) = att.endpoint
                && (ep >= n || att.members.contains(&ep) || !matches!(att.order, 1..=5 | 7))
            {
                return Err("Invalid, duplicate or unsupported chemical bond".into());
            }
        }
        let graph = self.ligand_neighbors();
        let metal: Vec<_> = self.atoms.iter().map(|a| is_metal(&a.element)).collect();
        let mut dative_donated = vec![0_i32; n];
        let mut dative_accepted = vec![0_i32; n];
        for b in &self.bonds {
            if b.order == 5 {
                dative_donated[b.a] += 1;
                dative_accepted[b.b] += 1;
            }
        }
        let mut hydrides = Vec::new();
        for (i, atom) in self.atoms.iter_mut().enumerate() {
            let q = atom.charge as i32;
            if q.abs() > 3 {
                return Err(format!("Unsupported charge at {}{}", atom.element, atom.id));
            }
            if atom.hydrogens > 6 {
                return Err(format!("Invalid valence at {}{}", atom.element, atom.id));
            }
            if metal[i] {
                if atom.aromatic {
                    return Err(format!("Aromatic {} bonds are unsupported", atom.element));
                }
                let label = format!("{}–H", atom.element);
                if !hydrides.contains(&label) {
                    hydrides.push(label);
                }
                continue;
            }
            let mut valence = match atom.element.as_str() {
                "H" | "F" | "Cl" | "Br" | "I" => 1 + q,
                "B" => 3 - q,
                "C" | "Si" => 4 - q.abs(),
                "N" | "P" => 3 + q,
                "O" | "S" => 2 + q,
                e => return Err(format!("Unsupported atom {e}")),
            };
            let edges = &graph[i];
            if atom.element == "B" && q == 0 && dative_accepted[i] > 0 {
                valence += dative_accepted[i];
            }
            let partial = edges.iter().any(|&(_, order)| matches!(order, 4 | 7));
            let partial_o = atom.element == "O"
                && q == 0
                && !fixed[i]
                && edges.iter().any(|&(_, order)| order == 7);
            // Only atoms carrying a lone pair may donate via an order-5 dative bond.
            let can_donate_dative = match (atom.element.as_str(), q) {
                ("N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I", q) if q <= 0 => true,
                ("C" | "H", -1) => true,
                _ => false,
            };
            if dative_donated[i] > 0 && !can_donate_dative {
                return Err(format!("Invalid valence at {}{}", atom.element, atom.id));
            }
            let mut used = edges
                .iter()
                .map(|&(_, order)| match order {
                    4 | 5 | 7 => 1,
                    _ => order as i32,
                })
                .sum::<i32>()
                - dative_donated[i]
                + i32::from(
                    partial_o
                        || (partial && (atom.element == "C" || (atom.element == "N" && !fixed[i]))),
                );
            // Bridging metal hydrides (M–H–M, μ₃-H) share one H across metals.
            if atom.element == "H"
                && q == 0
                && edges.len() >= 2
                && edges
                    .iter()
                    .all(|&(j, order)| metal[j] && matches!(order, 1 | 5))
            {
                valence = edges.len() as i32;
            }
            // A saturated lone-pair donor may have one extra single bond to
            // a metal. In particular, a bound trialkylphosphine is still
            // trivalent. Keep the actual bond in the drawing and graph.
            let occupied = used + atom.hydrogens as i32;
            let donor = match (atom.element.as_str(), q) {
                ("N" | "O" | "P" | "S", 0) => true,
                ("H" | "F" | "Cl" | "Br" | "I" | "O" | "S", -1) => true,
                // Charge-separated CO or cyanide drawn as M–[C-]≡X.
                ("C", -1) => edges.iter().any(|&(_, order)| order == 3),
                _ => false,
            };
            if donor
                && occupied == valence + 1
                && edges.iter().any(|&(j, order)| metal[j] && order == 1)
            {
                used -= 1;
            }
            if atom.element == "S" && used > 2 {
                valence = if used <= 4 { 4 } else { 6 };
            }
            if atom.element == "P" {
                valence = match (q, used + atom.hydrogens as i32) {
                    (0, 4 | 5) => 5,
                    (-1, 4) => 4,
                    (-1, 6) if edges.iter().all(|&(_, order)| order == 1) => 6,
                    _ => valence,
                };
            }
            if !fixed[i] && atom.element != "H" {
                atom.hydrogens = (valence - used).max(0) as usize;
            }
            if used + atom.hydrogens as i32 > valence {
                return Err(format!("Invalid valence at {}{}", atom.element, atom.id));
            }
        }
        if !hydrides.is_empty() {
            self.warnings.push(format!(
                "Review coordination, ligand hydrogen counts, metal-induced shifts, metal couplings and any hydride signals ({}).",
                hydrides.join(", ")
            ));
        }

        // Drawn benzene and pyridine rings often use alternating orders.
        // Keep their source bond orders for rendering.
        for i in 0..n {
            if !self.atoms[i].aromatic && alternating_cycle(&graph, i, &mut vec![i], 2) {
                self.atoms[i].aromatic = true;
            }
        }
        Ok(self)
    }

    /// Deterministic spring sketch when input has no drawing. Never used as
    /// geometry or to infer stereochemistry.
    pub fn layout(&mut self) {
        self.auto_layout = true;
        let n = self.atoms.len();
        let mut positions: Vec<_> = (0..n)
            .map(|i| {
                let (x, y) = (std::f64::consts::TAU * i as f64 / n as f64).sin_cos();
                [x * (n as f64).sqrt(), y * (n as f64).sqrt()]
            })
            .collect();
        let mut forces = vec![[0.; 2]; n];
        for iteration in 0..100 {
            forces.fill([0.; 2]);
            for (i, &[x, y]) in positions.iter().enumerate() {
                for (j, &[u, v]) in positions[..i].iter().enumerate() {
                    let d2 = ((x - u).powi(2) + (y - v).powi(2)).max(0.001);
                    for (axis, d) in [x - u, y - v].into_iter().enumerate() {
                        let f = d / (d2 * d2);
                        forces[i][axis] += f;
                        forces[j][axis] -= f;
                    }
                }
            }
            for &Bond { a, b, .. } in &self.bonds {
                for axis in 0..2 {
                    let f = positions[b][axis] - positions[a][axis];
                    forces[a][axis] += f;
                    forces[b][axis] -= f;
                }
            }
            for (p, [x, y]) in positions.iter_mut().zip(&forces) {
                let scale = 0.17 * (1. - iteration as f64 / 100.) / x.hypot(*y).max(1.);
                p[0] += x * scale;
                p[1] += y * scale;
            }
        }
        for (atom, xy) in self.atoms.iter_mut().zip(positions) {
            atom.xy = xy;
        }
    }

    /// Total number of ¹H/H atoms attached to `atom_id` (implicit + explicit bonded H).
    pub fn total_hydrogens(&self, atom_id: u64) -> usize {
        let Some(idx) = self.atoms.iter().position(|a| a.id == atom_id) else {
            return 0;
        };
        let explicit = self
            .bonds
            .iter()
            .filter(|b| {
                (b.a == idx && self.atoms[b.b].element == "H" && self.atoms[b.b].isotope <= 1)
                    || (b.b == idx
                        && self.atoms[b.a].element == "H"
                        && self.atoms[b.a].isotope <= 1)
            })
            .count();
        self.atoms[idx].hydrogens + explicit
    }

    /// True if `atom_id` is a methylene (`CH₂`) carbon capable of carrying
    /// two diastereotopic ¹H shifts (`a/b`).
    pub fn is_ch2(&self, atom_id: u64) -> bool {
        self.atoms
            .iter()
            .find(|a| a.id == atom_id)
            .is_some_and(|a| a.element == "C" && self.total_hydrogens(atom_id) == 2)
    }

    /// For an explicit terminal ¹H attached to a C/N/O/S atom (such as a
    /// stereochemical C–H or explicit OH/NH), return the parent heavy atom's ID
    /// so manual assignments align with `Prediction::atom_ids`. Bridging or
    /// terminal metal hydrides and heavy atoms return their own ID.
    pub fn canonical_assignment_atom(&self, atom_id: u64) -> Option<u64> {
        let idx = self.atoms.iter().position(|a| a.id == atom_id)?;
        let atom = &self.atoms[idx];
        if atom.element == "H" && atom.isotope <= 1 {
            let neighbors: Vec<usize> = self
                .bonds
                .iter()
                .filter_map(|b| {
                    if b.a == idx {
                        Some(b.b)
                    } else if b.b == idx {
                        Some(b.a)
                    } else {
                        None
                    }
                })
                .collect();
            if neighbors.len() == 1
                && matches!(
                    self.atoms[neighbors[0]].element.as_str(),
                    "C" | "N" | "O" | "S"
                )
            {
                return Some(self.atoms[neighbors[0]].id);
            }
        }
        Some(atom.id)
    }

    /// Constitutionally symmetry-equivalent partner atom IDs for `atom_id`
    /// within the same connected component, computed via 1-WL color refinement
    /// over Kekulé- and haptic-normalized bonds. Excludes `atom_id` itself and
    /// terminal explicit ¹H atoms.
    pub fn symmetric_partners(&self, atom_id: u64) -> Vec<u64> {
        use std::collections::BTreeMap;
        let n = self.atoms.len();
        let Some(target) = self.atoms.iter().position(|a| a.id == atom_id) else {
            return Vec::new();
        };
        let mut degree = vec![0usize; n];
        for b in &self.bonds {
            degree[b.a] += 1;
            degree[b.b] += 1;
        }
        let is_terminal_h = |i: usize| {
            let a = &self.atoms[i];
            a.element == "H" && a.isotope <= 1 && a.charge == 0 && degree[i] == 1
        };
        if is_terminal_h(target) {
            return Vec::new();
        }
        let mut haptic_member = vec![false; n];
        for att in &self.attachments {
            for &m in &att.members {
                if m < n {
                    haptic_member[m] = true;
                }
            }
        }
        let same_attachment = |a: usize, b: usize| {
            self.attachments
                .iter()
                .any(|att| att.members.contains(&a) && att.members.contains(&b))
        };
        let mut adj: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n];
        for b in &self.bonds {
            if is_terminal_h(b.a) || is_terminal_h(b.b) {
                continue;
            }
            let order = if same_attachment(b.a, b.b)
                || (self.atoms[b.a].aromatic
                    && self.atoms[b.b].aromatic
                    && matches!(b.order, 1 | 2 | 4))
            {
                4
            } else {
                b.order
            };
            adj[b.a].push((b.b, order));
            adj[b.b].push((b.a, order));
        }
        // Include haptic attachment membership as synthetic neighbor edges
        // linking each member to the attachment endpoint (if any) and peer count.
        let mut att_links: Vec<Vec<(Option<usize>, usize)>> = vec![Vec::new(); n];
        for att in &self.attachments {
            let count = att.members.len();
            for &m in &att.members {
                att_links[m].push((att.endpoint, count));
            }
            if let Some(ep) = att.endpoint {
                for &m in &att.members {
                    att_links[ep].push((Some(m), count));
                }
            }
        }
        // Restrict partners to the same connected component (including haptic links)
        // so disconnected fragments like co-drawn cyclohexane and cyclopentane never merge.
        let mut in_component = vec![false; n];
        let mut stack = vec![target];
        in_component[target] = true;
        while let Some(u) = stack.pop() {
            for &(v, _) in &adj[u] {
                if !in_component[v] {
                    in_component[v] = true;
                    stack.push(v);
                }
            }
            for att in &self.attachments {
                let connected = att.endpoint == Some(u) || att.members.contains(&u);
                if connected {
                    if let Some(ep) = att.endpoint
                        && !in_component[ep]
                    {
                        in_component[ep] = true;
                        stack.push(ep);
                    }
                    for &m in &att.members {
                        if !in_component[m] {
                            in_component[m] = true;
                            stack.push(m);
                        }
                    }
                }
            }
        }
        let mut initial_map: BTreeMap<(&str, i8, u32, bool, usize), usize> = BTreeMap::new();
        let mut colors = vec![0usize; n];
        for (i, a) in self.atoms.iter().enumerate() {
            if is_terminal_h(i) || !in_component[i] {
                continue;
            }
            // Multi-center haptic rings (e.g. Cp/Cp*) carry localized Kekule charges
            // on one ring carbon; ignore formal charge and aromaticity on members.
            let (charge, aromatic) = if haptic_member[i] {
                (0, true)
            } else {
                (a.charge, a.aromatic)
            };
            let key = (
                a.element.as_str(),
                charge,
                a.isotope,
                aromatic,
                self.total_hydrogens(a.id),
            );
            let next_id = initial_map.len() + 1;
            colors[i] = *initial_map.entry(key).or_insert(next_id);
        }
        type Signature = (usize, Vec<(u8, usize)>, Vec<(usize, usize)>);
        let mut prev_classes = 0usize;
        for _ in 0..n {
            let mut sig_map: BTreeMap<Signature, usize> = BTreeMap::new();
            let mut next_colors = vec![0usize; n];
            for i in 0..n {
                if is_terminal_h(i) || !in_component[i] {
                    continue;
                }
                let mut nbrs: Vec<(u8, usize)> =
                    adj[i].iter().map(|&(j, o)| (o, colors[j])).collect();
                nbrs.sort_unstable();
                let mut haptics: Vec<(usize, usize)> = att_links[i]
                    .iter()
                    .map(|&(ep, cnt)| (ep.map_or(0, |e| colors[e]), cnt))
                    .collect();
                haptics.sort_unstable();
                let next_id = sig_map.len() + 1;
                next_colors[i] = *sig_map.entry((colors[i], nbrs, haptics)).or_insert(next_id);
            }
            let classes = sig_map.len();
            colors = next_colors;
            if classes == prev_classes {
                break;
            }
            prev_classes = classes;
        }
        let target_color = colors[target];
        let mut partners: Vec<u64> = self
            .atoms
            .iter()
            .enumerate()
            .filter(|&(i, _)| {
                i != target && in_component[i] && !is_terminal_h(i) && colors[i] == target_color
            })
            .map(|(_, a)| a.id)
            .collect();
        partners.sort_unstable();
        partners
    }
}

fn alternating_cycle(graph: &Neighbors, i: usize, path: &mut Vec<usize>, order: u8) -> bool {
    for &(j, o) in &graph[i] {
        if o != order {
            continue;
        }
        if path.len() == 6 && j == path[0] {
            return true;
        }
        if path.len() < 6 && !path.contains(&j) {
            path.push(j);
            if alternating_cycle(graph, j, path, 3 - order) {
                return true;
            }
            path.pop();
        }
    }
    false
}
