//! Idealized chairs for saturated six-membered rings whose supplied
//! geometry cannot carry a Karplus estimate: a flat drawing, or a 3D ring
//! flattened by a crude embedding. The ring faces still say which
//! substituents are cis, the bulkier set goes equatorial, and the chair
//! then fixes every H–C–C–H relation in the ring.
use super::{Bond, Molecule, Neighbors, Point3, is_metal};

/// Cyclohexane itself has 13.1, 3.7 and 3.0 Hz (Garbisch and Griffith,
/// 1968). Substituents lower the anti value, and electronegative atoms on the
/// H–C–C–H fragment reduce it further (Haasnoot–Altona effect).
const AXIAL_AXIAL_HZ: f64 = 12.0;
const AXIAL_EQUATORIAL_HZ: f64 = 3.7;
const EQUATORIAL_EQUATORIAL_HZ: f64 = 3.0;
/// A chair has ring torsions near 55° and a twist-boat averages above 40°.
const FLAT_DEG: f64 = 30.;
/// Conformational energy difference, in kcal/mol, that holds one chair.
const LOCKED: f64 = 1.0;

/// An exocyclic position: a drawn atom or an implicit hydrogen ordinal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Slot {
    Atom(usize),
    Implicit(usize),
}

pub(super) struct Chair {
    ring: [usize; 6],
    /// Both exocyclic positions of a tetrahedral ring atom, axial flagged.
    axial: [Option<[(Slot, bool); 2]>; 6],
}

impl Chair {
    fn axial(&self, k: usize, slot: Slot) -> Option<bool> {
        self.axial[k]?
            .iter()
            .find(|(s, _)| *s == slot)
            .map(|&(_, axial)| axial)
    }

    fn position(&self, atom: usize) -> Option<usize> {
        self.ring.iter().position(|&i| i == atom)
    }
}

/// Whether a ring proton is axial in the first chair that holds its parent.
pub(super) fn axial(chairs: &[Chair], atom: usize, slot: Slot) -> Option<bool> {
    chairs.iter().find_map(|c| c.axial(c.position(atom)?, slot))
}

/// Whether two atoms are adjacent members of a ring overridden by an idealized chair.
pub(super) fn covers_bond(chairs: &[Chair], a: usize, b: usize) -> bool {
    chairs.iter().any(|c| {
        let (Some(i), Some(j)) = (c.position(a), c.position(b)) else {
            return false;
        };
        matches!((i + 6 - j) % 6, 1 | 5)
    })
}

/// ³J of two protons on neighboring atoms of one chair.
/// `heteroatoms` is the count of electronegative substituents (O, N, F, Cl, Br)
/// directly attached to the two ring carbons (including any ring heteroatom).
pub(super) fn vicinal(
    chairs: &[Chair],
    a: (usize, Slot),
    b: (usize, Slot),
    heteroatoms: usize,
) -> Option<f64> {
    let het = heteroatoms.min(3) as f64;
    chairs.iter().find_map(|c| {
        let (i, j) = (c.position(a.0)?, c.position(b.0)?);
        if !matches!((i + 6 - j) % 6, 1 | 5) {
            return None;
        }
        Some(match (c.axial(i, a.1)?, c.axial(j, b.1)?) {
            (true, true) => AXIAL_AXIAL_HZ - 1.3 * het,
            (false, false) => EQUATORIAL_EQUATORIAL_HZ - 0.3 * het,
            _ => AXIAL_EQUATORIAL_HZ - 0.2 * het,
        })
    })
}

/// Whether two protons across the ring atom `mid` form the planar W of two
/// equatorial bonds. `None` when no chair holds all three atoms in a row.
pub(super) fn w_path(
    chairs: &[Chair],
    a: (usize, Slot),
    mid: usize,
    b: (usize, Slot),
) -> Option<bool> {
    chairs.iter().find_map(|c| {
        let (i, m, j) = (c.position(a.0)?, c.position(mid)?, c.position(b.0)?);
        if (i + 1) % 6 != m && (m + 1) % 6 != i || (j + 1) % 6 != m && (m + 1) % 6 != j {
            return None;
        }
        Some(!c.axial(i, a.1)? && !c.axial(j, b.1)?)
    })
}

fn sub(p: Point3, q: Point3) -> Point3 {
    [p[0] - q[0], p[1] - q[1], p[2] - q[2]]
}

fn dot(p: Point3, q: Point3) -> f64 {
    p[0] * q[0] + p[1] * q[1] + p[2] * q[2]
}

fn cross(p: Point3, q: Point3) -> Point3 {
    [
        p[1] * q[2] - p[2] * q[1],
        p[2] * q[0] - p[0] * q[2],
        p[0] * q[1] - p[1] * q[0],
    ]
}

/// Mean absolute ring torsion in degrees.
pub(super) fn pucker(p: &[Point3; 6]) -> f64 {
    (0..6)
        .map(|k| {
            let [a, b, c, d] = [0, 1, 2, 3].map(|n| p[(k + n) % 6]);
            let (m, n) = (cross(sub(b, a), sub(c, b)), cross(sub(c, b), sub(d, c)));
            (dot(m, n) / (dot(m, m) * dot(n, n)).sqrt())
                .clamp(-1., 1.)
                .acos()
                .to_degrees()
        })
        .sum::<f64>()
        / 6.
}

impl Molecule {
    /// Chairs for every eligible six-membered ring that needs one.
    pub(super) fn chairs(&self, graph: &Neighbors) -> Vec<Chair> {
        let member = |i: usize| {
            let a = &self.atoms[i];
            matches!(a.element.as_str(), "C" | "N" | "O") && !a.aromatic
        };
        let mut chairs = vec![];
        // Each cycle of six single bonds once: from its lowest atom, in the
        // direction of its lower neighbor.
        for start in (0..self.atoms.len()).filter(|&i| member(i)) {
            let mut stack = vec![vec![start]];
            while let Some(path) = stack.pop() {
                for &(next, order) in &graph[path[path.len() - 1]] {
                    if order != 1 {
                        continue;
                    }
                    if path.len() == 6 {
                        if next == start && path[1] < path[5] {
                            let ring = [0, 1, 2, 3, 4, 5].map(|k| path[k]);
                            chairs.extend(self.chair(graph, ring));
                        }
                    } else if next > start && member(next) && !path.contains(&next) {
                        let mut longer = path.clone();
                        longer.push(next);
                        stack.push(longer);
                    }
                }
            }
        }
        chairs
    }

    fn chair(&self, graph: &Neighbors, ring: [usize; 6]) -> Option<Chair> {
        if self
            .attachments
            .iter()
            .any(|a| a.members.iter().any(|i| ring.contains(i)))
        {
            return None;
        }
        let mut slots: [Vec<Slot>; 6] = Default::default();
        let mut planar = 0;
        for (k, &i) in ring.iter().enumerate() {
            if graph[i]
                .iter()
                .any(|&(j, _)| is_metal(&self.atoms[j].element))
            {
                return None;
            }
            // An sp²-conjugated ring N or O (lactam, lactone, N-acyl or
            // N-nitroso piperidine, enamine, aryl amine/ether) flattens the
            // ring or introduces A(1,3) strain that inverts simple A-values.
            if matches!(self.atoms[i].element.as_str(), "N" | "O")
                && graph[i].iter().any(|&(j, _)| {
                    self.atoms[j].aromatic || graph[j].iter().any(|&(_, order)| order != 1)
                })
            {
                return None;
            }
            // A carbonyl or exocyclic alkene carbon has no axial position.
            if graph[i].iter().any(|&(_, order)| order != 1) {
                planar += 1;
                continue;
            }
            slots[k].extend(
                graph[i]
                    .iter()
                    .filter(|(j, _)| !ring.contains(j))
                    .map(|&(j, _)| Slot::Atom(j)),
            );
            slots[k].extend((0..self.atoms[i].hydrogens).map(Slot::Implicit));
            if slots[k].len() > 2 || (self.atoms[i].element == "C" && slots[k].len() != 2) {
                return None;
            }
        }
        // A second short path between ring atoms forces a boat, as in
        // norbornane, or flattens the ring, as an epoxide does. A fused
        // ring of five or more atoms leaves the chair alone.
        let strained = ring.iter().enumerate().any(|(k, &i)| {
            let (mut seen, mut frontier) = (vec![i], vec![i]);
            for outside in 0..4 {
                let mut next = vec![];
                for &u in &frontier {
                    for &(v, _) in &graph[u] {
                        if let Some(m) = ring.iter().position(|&r| r == v) {
                            let adjacent = matches!((m + 6 - k) % 6, 1 | 5);
                            if m != k
                                && if adjacent {
                                    (1..3).contains(&outside)
                                } else {
                                    true
                                }
                            {
                                return true;
                            }
                        } else if !seen.contains(&v) {
                            seen.push(v);
                            next.push(v);
                        }
                    }
                }
                frontier = next;
            }
            false
        });
        if planar > 1 || strained {
            return None;
        }
        // Rough A-values in kcal/mol.
        let cost = |slot: Slot, from: usize| match slot {
            Slot::Implicit(_) => 0.,
            Slot::Atom(j) => {
                let a = &self.atoms[j];
                match a.element.as_str() {
                    "H" => 0.,
                    "C" if a.aromatic => 2.8,
                    "C" if graph[j].iter().any(|&(_, order)| order == 3) => 0.3,
                    "C" if graph[j].iter().any(|&(_, order)| order != 1) => 1.5,
                    "C" => {
                        let heavy: Vec<_> = graph[j]
                            .iter()
                            .filter(|&&(n, _)| n != from && self.atoms[n].element != "H")
                            .collect();
                        if heavy.len() == 3
                            && heavy.iter().all(|&&(n, _)| self.atoms[n].element == "F")
                        {
                            2.4
                        } else {
                            [1.7, 1.8, 2.2, 4.9][heavy.len().min(3)]
                        }
                    }
                    "N" => 1.4,
                    "O" => 0.7,
                    "F" => 0.3,
                    "Cl" | "Br" | "I" => 0.5,
                    _ => 1.0,
                }
            }
        };
        // Whether the first slot of each tetrahedral ring atom lies on the upper face.
        let mut up = [None; 6];
        let populated: Vec<_> = self.conformers.iter().filter(|c| c.weight > 0.).collect();
        if let Some(first) = populated.first() {
            // A puckered ring carries its own Karplus estimates.
            for c in &populated {
                let mut p = [[0.; 3]; 6];
                for (p, &i) in p.iter_mut().zip(&ring) {
                    *p = *c.xyz.get(&self.atoms[i].id)?;
                }
                if pucker(&p) >= FLAT_DEG {
                    return None;
                }
            }
            let at = |i: usize| first.xyz[&self.atoms[i].id];
            let centre = ring
                .iter()
                .fold([0.; 3], |s, &i| [0, 1, 2].map(|d| s[d] + at(i)[d] / 6.));
            let normal = (0..6).fold([0.; 3], |s, k| {
                let n = cross(sub(at(ring[k]), centre), sub(at(ring[(k + 1) % 6]), centre));
                [0, 1, 2].map(|d| s[d] + n[d])
            });
            let length = dot(normal, normal).sqrt();
            if length < 1e-6 {
                return None;
            }
            for (k, &i) in ring.iter().enumerate() {
                if slots[k].len() != 2 {
                    continue;
                }
                let height = |slot: Slot| {
                    let p = match slot {
                        Slot::Atom(j) => first.xyz.get(&self.atoms[j].id),
                        Slot::Implicit(n) => first.hydrogens.get(&self.atoms[i].id)?.get(n),
                    }?;
                    Some(dot(sub(*p, at(i)), normal) / length)
                };
                // Å. Bonds of a tetrahedral atom differ by far more.
                // Equal unmarked implicit hydrogens (CH₂ without 3D H coords)
                // stay None, matching the 2D drawing branch.
                up[k] = match (height(slots[k][0]), height(slots[k][1])) {
                    (Some(a), Some(b)) if (a - b).abs() > 0.2 => Some(a > b),
                    (Some(a), None) if a.abs() > 0.2 => Some(a > 0.),
                    (None, Some(b)) if b.abs() > 0.2 => Some(b < 0.),
                    (None, None) if cost(slots[k][0], i) == cost(slots[k][1], i) => None,
                    _ => return None,
                };
            }
        } else {
            // A drawing shows the faces by wedges that start at the ring.
            let wedge = |i: usize, slot: Slot| {
                let Slot::Atom(j) = slot else { return None };
                let Bond {
                    stereo, display, ..
                } = self.bonds.iter().find(|b| (b.a, b.b) == (i, j))?;
                match (stereo.as_str(), display.to_ascii_lowercase().as_str()) {
                    ("1", _) | ("", "wedge" | "up") => Some(true),
                    ("6", _) | ("", "hash" | "down") => Some(false),
                    _ => None,
                }
            };
            let mut unknown = 0;
            let mut decisive = 0;
            for (k, &i) in ring.iter().enumerate() {
                if slots[k].len() != 2 {
                    continue;
                }
                let (first, second) = (wedge(i, slots[k][0]), wedge(i, slots[k][1]));
                if first.is_some() && first == second {
                    return None;
                }
                up[k] = first.or(second.map(|up| !up));
                if cost(slots[k][0], i) != cost(slots[k][1], i) {
                    decisive += 1;
                    unknown += usize::from(up[k].is_none());
                }
            }
            // The mirror image has the same spectrum, so one unmarked
            // center is free. Two leave cis and trans open.
            if unknown > 0 && decisive > 1 {
                return None;
            }
            if unknown == 1 {
                let k = (0..6).find(|&k| {
                    slots[k].len() == 2 && cost(slots[k][0], ring[k]) != cost(slots[k][1], ring[k])
                })?;
                up[k] = Some(true);
            }
        }
        // Detect adjacent ring-fusion pairs (5–7 membered fused rings outside
        // `ring`). A trans-diaxial ring fusion is geometrically impossible, so
        // any chair flip that puts both fusion bonds axial must be rejected.
        let outside_linked = |u: usize, v: usize| -> bool {
            let (mut seen, mut frontier) = (vec![u], vec![u]);
            for _ in 0..4 {
                let mut next = vec![];
                for &x in &frontier {
                    for &(y, _) in &graph[x] {
                        if y == v {
                            return true;
                        }
                        if !ring.contains(&y) && !seen.contains(&y) {
                            seen.push(y);
                            next.push(y);
                        }
                    }
                }
                frontier = next;
                if frontier.is_empty() {
                    break;
                }
            }
            false
        };
        let mut fused_pairs: Vec<(usize, usize, usize, usize)> = vec![];
        for k in 0..6 {
            let m = (k + 1) % 6;
            if slots[k].len() != 2 || slots[m].len() != 2 {
                continue;
            }
            for (ia, &sa) in slots[k].iter().enumerate() {
                let Slot::Atom(u) = sa else { continue };
                for (ib, &sb) in slots[m].iter().enumerate() {
                    let Slot::Atom(v) = sb else { continue };
                    if u != v && outside_linked(u, v) {
                        fused_pairs.push((k, ia, m, ib));
                    }
                }
            }
        }
        // Axial bonds alternate between the faces around the ring.
        let first_axial = |k: usize, up: bool, flip: bool| (up == k.is_multiple_of(2)) != flip;
        let valid = |flip: bool| -> bool {
            fused_pairs.iter().all(|&(k, ia, m, ib)| {
                let (Some(uk), Some(um)) = (up[k], up[m]) else {
                    return false;
                };
                let a_axial = first_axial(k, uk, flip) == (ia == 0);
                let b_axial = first_axial(m, um, flip) == (ib == 0);
                !(a_axial && b_axial)
            })
        };
        let strain = |flip: bool| -> f64 {
            (0..6)
                .filter_map(|k| {
                    let axial = slots[k][usize::from(!first_axial(k, up[k]?, flip))];
                    Some(cost(axial, ring[k]))
                })
                .sum()
        };
        let flip = match (valid(false), valid(true)) {
            (false, false) => return None,
            (true, false) => false,
            (false, true) => true,
            (true, true) => {
                let (kept, flipped) = (strain(false), strain(true));
                if (kept - flipped).abs() < LOCKED {
                    return None;
                }
                flipped < kept
            }
        };
        let mut axial = [None; 6];
        for k in 0..6 {
            if slots[k].len() == 2 {
                // Equal unmarked positions, such as the protons of a drawn CH₂,
                // have no identity yet: the first is the axial one.
                let first = up[k].is_none_or(|up| first_axial(k, up, flip));
                axial[k] = Some([(slots[k][0], first), (slots[k][1], !first)]);
            }
        }
        Some(Chair { ring, axial })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure::parse;

    /// Methylcyclohexane with explicit hydrogens in V2000 text. Ring carbons
    /// alternate by `pucker` Å above and below the mean plane, the methyl
    /// group stands above the first ring carbon and its hydrogen below.
    fn methylcyclohexane(pucker: f64) -> Molecule {
        let mut atoms = vec![];
        let mut bonds = vec![];
        let ring = |k: usize| {
            let angle = std::f64::consts::FRAC_PI_3 * k as f64;
            let z = if k.is_multiple_of(2) { pucker } else { -pucker };
            ([1.45 * angle.cos(), 1.45 * angle.sin(), z], angle)
        };
        for k in 0..6 {
            atoms.push(("C", ring(k).0));
            bonds.push((k + 1, (k + 1) % 6 + 1));
        }
        for k in 0..6 {
            let ([x, y, z], angle) = ring(k);
            for (n, up) in [1., -1.].into_iter().enumerate() {
                let element = if (k, n) == (0, 0) { "C" } else { "H" };
                atoms.push((
                    element,
                    [x + 0.5 * angle.cos(), y + 0.5 * angle.sin(), z + up],
                ));
                bonds.push((k + 1, atoms.len()));
            }
        }
        for n in 0..3 {
            atoms.push(("H", [2.4 + 0.5 * n as f64, 0.3 * n as f64, 1.6]));
            bonds.push((7, atoms.len()));
        }
        let mut text = format!(
            "\n  test\n\n{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n",
            atoms.len(),
            bonds.len()
        );
        for (element, [x, y, z]) in atoms {
            text += &format!("{x:>10.4}{y:>10.4}{z:>10.4} {element:<3} 0  0  0  0  0  0\n");
        }
        for (a, b) in bonds {
            text += &format!("{a:>3}{b:>3}  1  0\n");
        }
        parse(&(text + "M  END\n")).unwrap()
    }

    fn coupling(m: &Molecule, a: u64, b: u64) -> Option<f64> {
        let p = m.predict("1H").unwrap();
        let site = |h: u64| p.atom_ids.iter().position(|ids| ids[1..] == [h]).unwrap();
        let (a, b) = (site(a), site(b));
        p.system
            .couplings
            .iter()
            .find(|j| (j.a, j.b) == (a, b) || (j.a, j.b) == (b, a))
            .map(|j| j.hz)
    }

    #[test]
    fn a_flattened_ring_takes_chair_couplings_with_the_methyl_group_equatorial() {
        let m = methylcyclohexane(0.);
        assert_eq!(m.chairs(&m.ligand_neighbors()).len(), 1);
        // Atom 8 is the methine proton below the ring: axial, since the
        // methyl group above it goes equatorial. On the next carbon the
        // proton above (9) is then axial and the one below (10) equatorial.
        assert_eq!(coupling(&m, 8, 9), Some(AXIAL_AXIAL_HZ));
        assert_eq!(coupling(&m, 8, 10), Some(AXIAL_EQUATORIAL_HZ));
        // Third carbon: below (12) is axial, above (11) equatorial.
        assert_eq!(coupling(&m, 9, 12), Some(AXIAL_AXIAL_HZ));
        assert_eq!(coupling(&m, 10, 11), Some(EQUATORIAL_EQUATORIAL_HZ));
        // Equatorial protons two carbons apart form a W. Axial ones do not.
        assert_eq!(coupling(&m, 10, 14), Some(1.8));
        assert_eq!(coupling(&m, 9, 13), None);
        // The axial proton of each pair starts upfield.
        let p = m.predict("1H").unwrap();
        let ppm = |h: u64| {
            let site = p.atom_ids.iter().position(|ids| ids[1..] == [h]).unwrap();
            p.system.spins[site].ppm
        };
        assert!(ppm(9) < ppm(10) && ppm(12) < ppm(11));
        assert!(p.warnings.iter().any(|w| w.contains("Idealized chair")));
    }

    #[test]
    fn a_puckered_ring_keeps_its_own_geometry() {
        let m = methylcyclohexane(0.25);
        let p: Vec<_> = (0..6)
            .map(|k| m.conformers[0].xyz[&m.atoms[k].id])
            .collect();
        let degrees = pucker(&[p[0], p[1], p[2], p[3], p[4], p[5]]);
        assert!((45. ..65.).contains(&degrees), "{degrees}");
        assert!(m.chairs(&m.ligand_neighbors()).is_empty());
        let flat = methylcyclohexane(0.);
        let p: Vec<_> = (0..6)
            .map(|k| flat.conformers[0].xyz[&flat.atoms[k].id])
            .collect();
        assert!(pucker(&[p[0], p[1], p[2], p[3], p[4], p[5]]) < 1e-6);
    }

    #[test]
    fn drawings_need_wedges_only_where_cis_and_trans_differ() {
        let count = |text: &str| {
            let m = parse(text).unwrap();
            m.chairs(&m.ligand_neighbors()).len()
        };
        // One substituted carbon: its mirror image has the same spectrum.
        assert_eq!(count("CC1CCCCC1"), 1);
        // A lone hydroxyl group leaves both chairs populated.
        assert_eq!(count("OC1CCCCC1"), 0);
        // Two centers without wedges leave cis and trans open.
        assert_eq!(count("CC1CCC(C(C)(C)C)CC1"), 0);
        // Rings that cannot be chairs, or need none.
        for other in [
            "C1CC2CCC1C2",
            "C1CCC2OC2C1",
            "C1CCC=CC1",
            "c1ccccc1",
            "O=C1CCC(=O)CC1",
        ] {
            assert_eq!(count(other), 0, "{other}");
        }
        // trans-Decalin has two chairs. Without wedges the fusion is open.
        assert_eq!(count("C1CCC2CCCCC2C1"), 0);
    }

    /// A flat 4-tert-butyl-1-methylcyclohexane drawing. Both substituents
    /// leave their ring carbon by a stereo bond.
    fn drawn(methyl: u8, butyl: u8) -> Molecule {
        let mut text = String::from("\n  test\n\n 11 11  0  0  0  0  0  0  0  0999 V2000\n");
        for (k, element) in ["C"; 11].into_iter().enumerate() {
            let (x, y) = match k {
                0..6 => {
                    let angle = std::f64::consts::FRAC_PI_3 * k as f64;
                    (1.4 * angle.cos(), 1.4 * angle.sin())
                }
                6 => (2.8, 0.),
                7 => (-2.8, 0.),
                _ => (-3.6, k as f64 - 9.),
            };
            text += &format!(
                "{x:>10.4}{y:>10.4}{:>10.4} {element:<3} 0  0  0  0  0  0\n",
                0.
            );
        }
        for k in 0..6 {
            text += &format!("{:>3}{:>3}  1  0\n", k + 1, (k + 1) % 6 + 1);
        }
        text += &format!("  1  7  1{methyl:>3}\n  4  8  1{butyl:>3}\n");
        text += "  8  9  1  0\n  8 10  1  0\n  8 11  1  0\nM  END\n";
        parse(&text).unwrap()
    }

    #[test]
    fn wedges_place_the_smaller_cis_substituent_axial() {
        // Sites: tert-butyl, C1–H, the four ring CH₂ pairs, methyl, C4–H.
        let methine = |m: &Molecule| {
            let p = m.predict("1H").unwrap();
            let site = p
                .atom_ids
                .iter()
                .position(|ids| ids[0] == m.atoms[0].id)
                .unwrap();
            let mut hz: Vec<_> = p
                .system
                .couplings
                .iter()
                .filter(|j| {
                    let other = if j.a == site { j.b } else { j.a };
                    (j.a == site || j.b == site) && p.system.spins[other].count == 1
                })
                .map(|j| j.hz)
                .collect();
            hz.sort_by(f64::total_cmp);
            hz
        };
        // trans (one wedge, one hash across the ring): both equatorial, so
        // the methine proton is axial with two anti neighbors.
        assert_eq!(
            methine(&drawn(1, 6)),
            [
                AXIAL_EQUATORIAL_HZ,
                AXIAL_EQUATORIAL_HZ,
                AXIAL_AXIAL_HZ,
                AXIAL_AXIAL_HZ
            ]
        );
        // cis: the tert-butyl group holds the chair and the methyl group
        // is axial, so the methine proton is equatorial, with a W to the
        // equatorial proton two carbons away on either side.
        assert_eq!(
            methine(&drawn(1, 1)),
            [
                1.8,
                1.8,
                EQUATORIAL_EQUATORIAL_HZ,
                EQUATORIAL_EQUATORIAL_HZ,
                AXIAL_EQUATORIAL_HZ,
                AXIAL_EQUATORIAL_HZ
            ]
        );
    }

    #[test]
    fn skips_sp2_conjugated_heteroatom_rings_and_low_a_value_groups() {
        let count = |text: &str| {
            let m = parse(text).unwrap();
            m.chairs(&m.ligand_neighbors()).len()
        };
        // N-acyl and N-nitroso piperidines, lactams, and lactones are planar
        // or governed by A(1,3) strain rather than simple chair A-values.
        for skipped in [
            "CC(=O)N1CCCCC1C",
            "O=NN1CCCCC1C",
            "CC1CCCC(=O)N1",
            "CC1CCCC(=O)O1",
            // Nitrile and alkynyl have tiny A-values (~0.2–0.5 kcal/mol).
            "N#CC1CCCCC1",
            "C#CC1CCCCC1",
        ] {
            assert_eq!(count(skipped), 0, "expected no chair for {skipped}");
        }
        // Saturated piperidine and CF3-cyclohexane remain chair-locked.
        assert_eq!(count("CC1CCCCN1"), 1);
        assert_eq!(count("FC(F)(F)C1CCCCC1"), 1);
    }

    #[test]
    fn cis_cf3_tert_butyl_places_cf3_axial_and_tert_butyl_equatorial() {
        // 4-tert-butyl-1-(trifluoromethyl)cyclohexane drawn cis (both wedged):
        // tBu (4.9) must beat CF3 (2.4) by > 1 kcal/mol, locking the chair.
        let mut text = String::from("\n  test\n\n 14 14  0  0  0  0  0  0  0  0999 V2000\n");
        let elems = [
            "C", "C", "C", "C", "C", "C", "C", "F", "F", "F", "C", "C", "C", "C",
        ];
        for (k, element) in elems.into_iter().enumerate() {
            let (x, y) = match k {
                0..6 => {
                    let angle = std::f64::consts::FRAC_PI_3 * k as f64;
                    (1.4 * angle.cos(), 1.4 * angle.sin())
                }
                6 => (2.8, 0.),
                7..10 => (3.6, k as f64 - 8.),
                10 => (-2.8, 0.),
                _ => (-3.6, k as f64 - 12.),
            };
            text += &format!(
                "{x:>10.4}{y:>10.4}{:>10.4} {element:<3} 0  0  0  0  0  0\n",
                0.
            );
        }
        for k in 0..6 {
            text += &format!("{:>3}{:>3}  1  0\n", k + 1, (k + 1) % 6 + 1);
        }
        // Both wedged (cis)
        text += "  1  7  1  1\n  7  8  1  0\n  7  9  1  0\n  7 10  1  0\n";
        text += "  4 11  1  1\n 11 12  1  0\n 11 13  1  0\n 11 14  1  0\nM  END\n";
        let m = parse(&text).unwrap();
        let chairs = m.chairs(&m.ligand_neighbors());
        assert_eq!(chairs.len(), 1);
        // C1-CF3 (atom 6) is axial; C4-tBu (atom 10) is equatorial.
        assert_eq!(axial(&chairs, 0, Slot::Atom(6)), Some(true));
        assert_eq!(axial(&chairs, 3, Slot::Atom(10)), Some(false));
    }

    #[test]
    fn trans_fused_ring_rejects_impossible_diaxial_fusion_flip() {
        // Wedged trans-decalin carrying an axial tert-butyl on Ring A:
        // A-values alone would flip Ring A to put tBu equatorial and both
        // fusion bonds (atoms 6 and 9) axial, which is geometrically impossible.
        let mut text = String::from("\n  test\n\n 16 17  0  0  0  0  0  0  0  0999 V2000\n");
        let coords = [
            // Ring A: 0..6 (atoms 1..6), fusion at 0 (atom 1) and 1 (atom 2)
            (0.0, 0.7),
            (0.0, -0.7),
            (-1.2, -1.4),
            (-2.4, -0.7),
            (-2.4, 0.7),
            (-1.2, 1.4),
            // Ring B extension: 6..10 (atoms 7..10): 1-6-7-8-9-0
            (1.2, -1.4),
            (2.4, -0.7),
            (2.4, 0.7),
            (1.2, 1.4),
            // Explicit fusion H's: 10 on atom 0 (wedge=up), 11 on atom 1 (hash=down)
            (0.2, 0.9),
            (0.2, -0.9),
            // Axial tBu on atom 3 (k=3, opposite parity to k=0): down (hash=6) puts it axial
            (-3.6, -0.7),
            (-4.4, -1.5),
            (-4.4, 0.0),
            (-4.4, 0.7),
        ];
        let elems = [
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "H", "H", "C", "C", "C", "C",
        ];
        for (element, (x, y)) in elems.into_iter().zip(coords) {
            text += &format!(
                "{x:>10.4}{y:>10.4}{:>10.4} {element:<3} 0  0  0  0  0  0\n",
                0.
            );
        }
        // Ring A bonds
        text +=
            "  1  2  1  0\n  2  3  1  0\n  3  4  1  0\n  4  5  1  0\n  5  6  1  0\n  6  1  1  0\n";
        // Ring B bonds
        text += "  2  7  1  0\n  7  8  1  0\n  8  9  1  0\n  9 10  1  0\n 10  1  1  0\n";
        // Fusion H stereobonds: H11 wedged on C1 (so C10 is down), H12 hashed on C2 (so C7 is up)
        // -> C10 (at k=0) is down and C7 (at k=1) is up -> trans fusion!
        text += "  1 11  1  1\n  2 12  1  6\n";
        // tBu hashed (down) on C4 (atom 4, k=3): on k=0 down is eq, k=1 up is eq, k=2 down is eq, k=3 up is eq -> down is axial!
        text += "  4 13  1  6\n 13 14  1  0\n 13 15  1  0\n 13 16  1  0\nM  END\n";
        let m = parse(&text).unwrap();
        let chairs = m.chairs(&m.ligand_neighbors());
        assert_eq!(
            chairs.len(),
            2,
            "both rings of trans-decalin should get valid chairs"
        );
        // In Ring A, neither fusion bond (C1->C10 [atom 9] nor C2->C7 [atom 6]) may be axial!
        let ring_a = chairs
            .iter()
            .find(|c| c.position(3).is_some())
            .expect("ring A chair");
        assert_eq!(
            ring_a.axial(ring_a.position(0).unwrap(), Slot::Atom(9)),
            Some(false)
        );
        assert_eq!(
            ring_a.axial(ring_a.position(1).unwrap(), Slot::Atom(6)),
            Some(false)
        );
        // Consequently, the trans-fused chair keeps the axial tBu axial rather than flipping to diaxial fusion.
        assert_eq!(
            ring_a.axial(ring_a.position(3).unwrap(), Slot::Atom(12)),
            Some(true)
        );
    }

    #[test]
    fn flat_3d_ring_with_implicit_hydrogens_still_takes_chair() {
        // Flat 3D methylcyclohexane with NO explicit hydrogens: C1..C6 at z=0,
        // methyl carbon at z=+1.0 (clearly above the ring plane).
        let mut text = String::from("\n  test\n\n  7  7  0  0  0  0  0  0  0  0999 V2000\n");
        for k in 0..6 {
            let angle = std::f64::consts::FRAC_PI_3 * k as f64;
            let (x, y) = (1.45 * angle.cos(), 1.45 * angle.sin());
            text += &format!("{x:>10.4}{y:>10.4}{:>10.4} C   0  0  0  0  0  0\n", 0.);
        }
        text += &format!(
            "{:>10.4}{:>10.4}{:>10.4} C   0  0  0  0  0  0\n",
            2.1, 0., 1.0
        );
        for k in 0..6 {
            text += &format!("{:>3}{:>3}  1  0\n", k + 1, (k + 1) % 6 + 1);
        }
        text += "  1  7  1  0\nM  END\n";
        let m = parse(&text).unwrap();
        assert!(!m.conformers.is_empty());
        let chairs = m.chairs(&m.ligand_neighbors());
        assert_eq!(chairs.len(), 1);
        assert_eq!(axial(&chairs, 0, Slot::Atom(6)), Some(false));
        let p = m.predict("1H").unwrap();
        assert!(p.warnings.iter().any(|w| w.contains("Idealized chair")));
        assert!(
            !p.warnings
                .iter()
                .any(|w| w.contains("No complete sp³ H–C–C–H geometry used")),
            "should not emit contradictory warning alongside Idealized chair: {:?}",
            p.warnings
        );
    }

    #[test]
    fn oxygenated_pyranose_lowers_axial_axial_vicinal_prior() {
        // Flat 2D tetrahydropyran with an equatorial hydroxy on C2 (anomeric-like)
        // and a locking equatorial C6 methyl on C5: trans wedged -> both eq,
        // C1-H and C2-H are diaxial with 2 oxygens attached (ring O + C2-OH) or 3 at C1(O)(OH)-C2(OH).
        let mut text = String::from("\n  test\n\n  9  9  0  0  0  0  0  0  0  0999 V2000\n");
        let elems = ["C", "C", "C", "C", "C", "O", "O", "O", "C"];
        for (k, elem) in elems.into_iter().enumerate() {
            let (x, y) = match k {
                0..6 => {
                    let angle = std::f64::consts::FRAC_PI_3 * k as f64;
                    (1.4 * angle.cos(), 1.4 * angle.sin())
                }
                6 => (2.8, 0.),    // OH on C1 (k=0)
                7 => (1.4, 2.4),   // OH on C2 (k=1)
                _ => (-1.4, -2.4), // Me on C5 (k=4)
            };
            text += &format!(
                "{x:>10.4}{y:>10.4}{:>10.4} {elem:<3} 0  0  0  0  0  0\n",
                0.
            );
        }
        for k in 0..6 {
            text += &format!("{:>3}{:>3}  1  0\n", k + 1, (k + 1) % 6 + 1);
        }
        // k=0 (C1-OH) wedge=up, k=1 (C2-OH) hash=down, k=4 (C5-Me) wedge=up -> all three equatorial!
        text += "  1  7  1  1\n  2  8  1  6\n  5  9  1  1\nM  END\n";
        let m = parse(&text).unwrap();
        let p = m.predict("1H").unwrap();
        let c1 = p
            .atom_ids
            .iter()
            .position(|ids| ids[0] == m.atoms[0].id)
            .unwrap();
        let c2 = p
            .atom_ids
            .iter()
            .position(|ids| ids[0] == m.atoms[1].id)
            .unwrap();
        let j12 = p
            .system
            .couplings
            .iter()
            .find(|j| (j.a, j.b) == (c1, c2) || (j.a, j.b) == (c2, c1))
            .expect("C1-C2 vicinal coupling");
        // Three oxygens on C1–C2 (ring O, C1-OH, C2-OH) -> 12.0 - 3*1.3 = 8.1 Hz
        assert!((j12.hz - 8.1).abs() < 1e-6, "got {} Hz", j12.hz);
    }
}
