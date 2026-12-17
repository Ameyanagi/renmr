//! Broad empirical starting values, in ppm and Hz. These hand-set priors
//! are not calibrated confidence intervals. No fixture or reference data
//! enters prediction.
use super::*;
use crate::spin::{Coupling, Spin};

impl Prediction {
    /// Expand a two-proton site in both the empirical model and a matching
    /// starting system. Each proton gets an independent edge to its neighbors.
    /// The new site is appended so other site indices are stable.
    pub fn split_proton_pair(&mut self, i: usize, start: &mut System) -> Result<()> {
        if !start
            .spins
            .get(i)
            .is_some_and(|s| s.count == 2 && !s.pinned)
            || !self
                .system
                .spins
                .iter()
                .map(|s| s.count)
                .eq(start.spins.iter().map(|s| s.count))
            || self.atom_ids.get(i).is_none_or(Vec::is_empty)
        {
            return Err("Select an unlocked pair of equivalent protons.".into());
        }
        let b = start.spins.len();
        for system in [&mut self.system, &mut *start] {
            system.spins[i].count = 1;
            system.spins.push(system.spins[i].clone());
            // Each proton inherits its own independent J to every former neighbor.
            for k in 0..system.couplings.len() {
                let mut j = system.couplings[k].clone();
                if j.a == i {
                    j.a = b;
                } else if j.b == i {
                    j.b = b;
                } else {
                    continue;
                }
                system.couplings.push(j);
            }
            system.couplings.push(Coupling {
                a: i,
                b,
                hz: -12.,
                sigma_hz: 4.,
            });
        }
        // Break the symmetry of the start, leaving both shift priors centered
        // on the pooled prediction. The a/b labels have no stereochemical meaning.
        start.spins[i].ppm -= 0.02;
        start.spins[b].ppm += 0.02;
        // Both halves keep the parent of every symmetry copy.
        let ids = &mut self.atom_ids[i];
        let parent = ids[0];
        let size = (ids.len() / self.system.spins[i].copies).max(1);
        let (parents, explicit): (Vec<_>, Vec<_>) =
            ids.iter().enumerate().partition(|(k, _)| k % size == 0);
        let [parents, explicit] =
            [parents, explicit].map(|v| v.into_iter().map(|(_, &id)| id).collect::<Vec<_>>());
        *ids = parents.clone();
        self.atom_ids.push(parents);
        let mut warning = format!(
            "Split parent {parent} into two proton sites. Labels a/b do not assign stereochemistry."
        );
        if !explicit.is_empty() {
            warning.push_str(&format!(" Unassigned proton IDs {explicit:?}."));
        }
        self.warnings.push(warning);
        Ok(())
    }
}

impl Molecule {
    /// Generate empirical starting spin parameters for ¹H or ¹³C. For ¹H,
    /// neutral sp³ CH₂ carbons inside diastereotopic 5–8 membered saturated
    /// rings (or 4–8 membered single-face haptic-coordinated rings with at most
    /// 8 ring protons) are automatically split into individual proton sites with
    /// geminal and per-H 3D Karplus priors; other attached protons remain pooled.
    /// Symmetry-equivalent groups in separate, mutually uncoupled spin systems
    /// with identical priors share one site with a copy count.
    /// The carbon model assumes proton decoupling and ignores isotope
    /// satellites and relaxation.
    pub fn predict(&self, nucleus: &str) -> Result<Prediction> {
        self.predict_inner(nucleus, true)
    }

    /// Generate one pooled site per parent atom (without automatic ring CH₂
    /// splitting or symmetry copies). Used by structure screens and
    /// parent-level merges.
    pub fn predict_pooled(&self, nucleus: &str) -> Result<Prediction> {
        self.predict_inner(nucleus, false)
    }

    /// Optional ⁵J trials for opposite aromatic CH sites in a proton prediction.
    /// Keep the initial coupling network unchanged during placement.
    pub(crate) fn aromatic_para_couplings(&self, prediction: &Prediction) -> Vec<Coupling> {
        let graph = self.ligand_neighbors();
        let system = &prediction.system;
        let mut sites = Vec::new();
        for (site, ids) in prediction.atom_ids.iter().enumerate() {
            let Some(i) = self.atoms.iter().position(|a| a.id == ids[0]) else {
                continue;
            };
            if !self.atoms[i].aromatic
                || self.atoms[i].element != "C"
                || system.spins[site].count != 1
            {
                continue;
            }
            let neighbors: Vec<_> = graph[i]
                .iter()
                .filter_map(|&(k, _)| self.atoms[k].aromatic.then_some(k))
                .collect();
            if let &[u, v] = neighbors.as_slice() {
                sites.push((site, i, [u, v]));
            }
        }
        let bonded = |u: usize, v| graph[u].iter().any(|&(k, _)| k == v);
        let mut extra = Vec::new();
        for (index, &(b, j, [x, y])) in sites.iter().enumerate() {
            for &(a, i, [u, v]) in &sites[..index] {
                // The two three-bond paths must have four distinct internal
                // atoms. One path alone could cross a biaryl bridge.
                if [u, v].contains(&j)
                    || [x, y].contains(&i)
                    || [u, v].contains(&x)
                    || [u, v].contains(&y)
                    || !(bonded(u, x) && bonded(v, y) || bonded(u, y) && bonded(v, x))
                    || system
                        .couplings
                        .iter()
                        .any(|c| (c.a, c.b) == (a, b) || (c.a, c.b) == (b, a))
                {
                    continue;
                }
                extra.push(Coupling {
                    a,
                    b,
                    hz: 0.5,
                    sigma_hz: 0.5,
                });
            }
        }
        extra
    }

    /// Neutral furan and thiophene rings, ordered from the donor around
    /// C2–C5. Recognize both aromatic bonds and O/S–C=C–C=C–O/S closure.
    pub(super) fn five_member_aromatics(&self, graph: &Neighbors) -> Vec<[usize; 5]> {
        let carbon = |i: usize| self.atoms[i].element == "C" && self.atoms[i].charge == 0;
        let mut rings = Vec::new();
        for (x, atom) in self.atoms.iter().enumerate() {
            if atom.charge != 0 || !matches!(atom.element.as_str(), "O" | "S") {
                continue;
            }
            let &[(a, left), (d, right)] = graph[x].as_slice() else {
                continue;
            };
            if !carbon(a) || !carbon(d) || left != right || !matches!(left, 1 | 4) {
                continue;
            }
            let double = if left == 4 { 4 } else { 2 };
            for &(b, ab) in &graph[a] {
                if ab != double || !carbon(b) || b == d {
                    continue;
                }
                for &(c, cd) in &graph[d] {
                    if cd != double || !carbon(c) || c == a || !graph[b].contains(&(c, left)) {
                        continue;
                    }
                    let ring = [x, a, b, c, d];
                    // Avoid fused aromatic junctions and coordinated ligands.
                    if ring.iter().any(|&i| {
                        self.atoms[i].aromatic != atom.aromatic
                            || self.attachments.iter().any(|att| att.members.contains(&i))
                            || graph[i].iter().any(|&(k, order)| {
                                !ring.contains(&k)
                                    && (order != 1 || is_metal(&self.atoms[k].element))
                            })
                    }) {
                        continue;
                    }
                    rings.push(ring);
                }
            }
        }
        rings
    }

    fn predict_inner(&self, nucleus: &str, auto_split_rings: bool) -> Result<Prediction> {
        let nucleus = crate::canonical_nucleus(nucleus);
        let proton = match nucleus {
            "1H" => true,
            "13C" => false,
            "" => return Err("Missing nucleus label. Select a ¹H or ¹³C spectrum.".into()),
            _ => {
                return Err(format!(
                    "Fitting is unavailable for “{nucleus}”. Select a ¹H or ¹³C spectrum."
                ));
            }
        };
        if self
            .conformers
            .iter()
            .any(|c| !c.weight.is_finite() || c.weight < 0.)
            || (!self.conformers.is_empty() && !self.conformers.iter().any(|c| c.weight > 0.))
        {
            return Err("Supply finite, nonnegative conformer weights with positive total".into());
        }
        let mut graph = self.ligand_neighbors();
        let mut warnings = self.warnings.clone();
        let mut five_member = vec![None; self.atoms.len()];
        for ring in self.five_member_aromatics(&graph) {
            let [donor, a, _, _, d] = ring;
            for &i in &ring {
                // Only the prediction graph changes. In particular the ring
                // oxygen must not be counted as an alkoxy substituent.
                for (j, order) in &mut graph[i] {
                    if ring.contains(j) {
                        *order = 4;
                    }
                }
                if i != donor {
                    five_member[i] = Some((donor, i == a || i == d));
                }
            }
        }
        if proton && five_member.iter().any(Option::is_some) {
            warnings.push("Furan and thiophene use parent-ring ¹H and J estimates with approximate aryl substituent shifts.".into());
        }
        let mut spins = vec![];
        let mut atom_ids = vec![];
        let mut parents = vec![];
        let mut implicit_h_index: Vec<Option<usize>> = vec![];
        let mut split_ordinal: Vec<Option<u8>> = vec![];
        let mut exchange = false;
        let mut pooled = vec![false; self.atoms.len()];
        let mut haptic_cp_ring = vec![false; self.atoms.len()];
        let mut haptic_cp_group: Vec<Option<usize>> = vec![None; self.atoms.len()];
        let mut haptic_pi2 = vec![false; self.atoms.len()];
        let mut split_pi2_ch2: Vec<Option<(usize, u8)>> = vec![None; self.atoms.len()];

        if proton {
            let explicit_h_ids = |idx: usize| -> Vec<u64> {
                graph[idx]
                    .iter()
                    .filter_map(|&(j, _)| {
                        let h = &self.atoms[j];
                        (h.element == "H" && h.isotope <= 1).then_some(h.id)
                    })
                    .collect()
            };
            let total_h =
                |idx: usize| -> usize { self.atoms[idx].hydrogens + explicit_h_ids(idx).len() };
            let is_terminal_methyl = |idx: usize, parent: usize| -> bool {
                let a = &self.atoms[idx];
                a.element == "C"
                    && a.charge == 0
                    && a.isotope == 0
                    && total_h(idx) == 3
                    && graph[idx]
                        .iter()
                        .filter(|&&(n, _)| self.atoms[n].element != "H")
                        .collect::<Vec<_>>()
                        == vec![&(parent, 1)]
            };

            // 1. Pool symmetric η⁵-Cp* (15H) and η⁵-Cp (5H) rings, and flag substituted
            //    haptic rings (e.g. Cp‡) and η²-alkenes for broadened organometallic priors.
            for (att_idx, att) in self.attachments.iter().enumerate() {
                if att.members.len() == 5
                    && att.members.iter().all(|&i| {
                        self.atoms[i].element == "C"
                            && graph[i]
                                .iter()
                                .filter(|&&(n, _)| att.members.contains(&n))
                                .count()
                                == 2
                    })
                {
                    let ring_me: Vec<Option<usize>> = att
                        .members
                        .iter()
                        .map(|&c| {
                            if total_h(c) != 0 {
                                return None;
                            }
                            let exo: Vec<_> = graph[c]
                                .iter()
                                .copied()
                                .filter(|&(n, _)| {
                                    !att.members.contains(&n) && self.atoms[n].element != "H"
                                })
                                .collect();
                            match exo.as_slice() {
                                &[(me, 1)] if !pooled[me] && is_terminal_methyl(me, c) => Some(me),
                                _ => None,
                            }
                        })
                        .collect();
                    if ring_me.iter().all(Option::is_some) {
                        let methyls: Vec<usize> = ring_me.into_iter().flatten().collect();
                        let mut ids = Vec::new();
                        for &me in &methyls {
                            pooled[me] = true;
                            ids.push(self.atoms[me].id);
                            ids.extend(explicit_h_ids(me));
                        }
                        spins.push(Spin {
                            ppm: 1.70,
                            sigma_ppm: 1.0,
                            count: 15,
                            pinned: false,
                            copies: 1,
                        });
                        parents.push(methyls[0]);
                        atom_ids.push(ids);
                        implicit_h_index.push(None);
                        split_ordinal.push(None);
                        continue;
                    }
                    let all_ch = att.members.iter().all(|&c| {
                        !pooled[c]
                            && total_h(c) == 1
                            && graph[c].iter().all(|&(n, _)| {
                                att.members.contains(&n) || self.atoms[n].element == "H"
                            })
                    });
                    if all_ch {
                        let mut ids = Vec::new();
                        for &c in &att.members {
                            pooled[c] = true;
                            ids.push(self.atoms[c].id);
                            ids.extend(explicit_h_ids(c));
                        }
                        spins.push(Spin {
                            ppm: 5.0,
                            sigma_ppm: 1.5,
                            count: 5,
                            pinned: false,
                            copies: 1,
                        });
                        parents.push(att.members[0]);
                        atom_ids.push(ids);
                        implicit_h_index.push(None);
                        split_ordinal.push(None);
                        continue;
                    }
                    for &c in &att.members {
                        haptic_cp_ring[c] = true;
                        haptic_cp_group[c] = Some(att_idx);
                    }
                } else if att.members.len() == 2 && att.endpoint.is_some() {
                    for &c in &att.members {
                        haptic_pi2[c] = true;
                    }
                }
            }

            // 2. Pool freely rotating tert-butyl (-C(CH3)3 -> 9H) and SiMe3 (-Si(CH3)3 -> 9H) methyls.
            for (q, qatom) in self.atoms.iter().enumerate() {
                if !matches!(qatom.element.as_str(), "C" | "Si")
                    || qatom.charge != 0
                    || total_h(q) != 0
                {
                    continue;
                }
                let methyls: Vec<usize> = graph[q]
                    .iter()
                    .filter_map(|&(n, order)| {
                        (order == 1 && !pooled[n] && is_terminal_methyl(n, q)).then_some(n)
                    })
                    .collect();
                if matches!(methyls.len(), 3 | 4) {
                    let mut ids = Vec::new();
                    for &me in &methyls {
                        pooled[me] = true;
                        ids.push(self.atoms[me].id);
                        ids.extend(explicit_h_ids(me));
                    }
                    let ((mut ppm, mut sigma_ppm), _) = self.shifts(methyls[0], &graph);
                    if qatom.element == "Si" {
                        ppm = 0.1;
                        sigma_ppm = 0.6;
                    } else if graph[q].iter().any(|&(n, _)| {
                        haptic_cp_ring[n] || matches!(self.atoms[n].element.as_str(), "N" | "O")
                    }) {
                        ppm = 1.35;
                        sigma_ppm = 0.9;
                    }
                    spins.push(Spin {
                        ppm,
                        sigma_ppm,
                        count: 3 * methyls.len(),
                        pinned: false,
                        copies: 1,
                    });
                    parents.push(methyls[0]);
                    atom_ids.push(ids);
                    implicit_h_index.push(None);
                    split_ordinal.push(None);
                }
            }
        }

        if !self.attachments.is_empty() {
            warnings.push(
                "Haptic/multi-center ligands use broadened empirical priors. Review metal-shifted and equivalent ring signals."
                    .into(),
            );
        }
        let split_ring_ch2 = if proton && auto_split_rings {
            self.diastereotopic_ring_methylenes(&graph, &pooled)
        } else {
            vec![false; self.atoms.len()]
        };
        // Split coordinated η²-ethylene (CH₂=CH₂) bound to an asymmetric metal
        // center (>= 3 distinct other coordination sites) into four individual
        // diastereotopic proton spins with cis/trans/geminal couplings.
        if proton && auto_split_rings && !self.attachments.is_empty() {
            let sk = self.skeleton(None);
            let total_h = |idx: usize| -> usize {
                self.atoms[idx].hydrogens
                    + graph[idx]
                        .iter()
                        .filter(|&&(j, _)| {
                            self.atoms[j].element == "H" && self.atoms[j].isotope <= 1
                        })
                        .count()
            };
            for (att_idx, att) in self.attachments.iter().enumerate() {
                if att.members.len() != 2 {
                    continue;
                }
                let Some(metal) = att.endpoint else {
                    continue;
                };
                let (c0, c1) = (att.members[0], att.members[1]);
                let is_ch2_end = |c: usize, peer: usize| -> bool {
                    let a = &self.atoms[c];
                    !pooled[c]
                        && !split_ring_ch2[c]
                        && a.element == "C"
                        && !a.aromatic
                        && a.charge == 0
                        && total_h(c) == 2
                        && graph[c]
                            .iter()
                            .filter(|&&(n, _)| self.atoms[n].element != "H")
                            .all(|&(n, o)| n == peer && matches!(o, 1 | 2))
                        && graph[c]
                            .iter()
                            .filter(|&&(n, _)| self.atoms[n].element != "H")
                            .count()
                            == 1
                };
                if is_ch2_end(c0, c1)
                    && is_ch2_end(c1, c0)
                    && self.metal_is_asymmetric(&sk, metal, att_idx)
                {
                    split_pi2_ch2[c0] = Some((att_idx, 0));
                    split_pi2_ch2[c1] = Some((att_idx, 1));
                }
            }
        }
        let chairs = if proton { self.chairs(&graph) } else { vec![] };
        let mut auto_split = 0usize;
        let mut bridging_hydride = false;
        for (i, atom) in self.atoms.iter().enumerate() {
            if proton && pooled[i] {
                continue;
            }
            let mut ids = vec![atom.id];
            if proton
                && atom.element == "H"
                && atom.isotope <= 1
                && atom.charge == 0
                && graph[i].len() >= 2
                && graph[i]
                    .iter()
                    .all(|&(j, _)| is_metal(&self.atoms[j].element))
            {
                bridging_hydride = true;
                spins.push(Spin {
                    ppm: -12.0,
                    sigma_ppm: 3.2,
                    count: 1,
                    pinned: false,
                    copies: 1,
                });
                parents.push(i);
                atom_ids.push(ids);
                implicit_h_index.push(None);
                split_ordinal.push(None);
                continue;
            }
            let count = if proton {
                if atom.element == "H" || is_metal(&atom.element) {
                    continue;
                }
                ids.extend(graph[i].iter().filter_map(|&(j, _)| {
                    let h = &self.atoms[j];
                    (h.element == "H" && h.isotope <= 1).then_some(h.id)
                }));
                let count = atom.hydrogens + ids.len() - 1;
                if count == 0 {
                    continue;
                }
                exchange |= matches!(atom.element.as_str(), "N" | "O" | "S");
                count
            } else {
                if atom.element != "C" || !matches!(atom.isotope, 0 | 13) {
                    continue;
                }
                1
            };
            // Parent ¹H shifts and the four ring J classes below follow
            // Pretsch, Bühlmann & Badertscher, Structure Determination of
            // Organic Compounds, 4th ed., §5.6 p.184, doi:10.1007/978-3-540-93810-1.
            let (h, c) = if let Some((donor, alpha)) = five_member[i] {
                let base = match (self.atoms[donor].element.as_str(), alpha) {
                    ("O", true) => 7.42,
                    ("O", false) => 6.38,
                    (_, true) => 7.31,
                    (_, false) => 7.09,
                };
                self.aromatic_shifts(i, &graph, base)
            } else {
                self.shifts(i, &graph)
            };
            let (ppm, sigma_ppm) = if proton {
                if haptic_cp_ring[i] {
                    (4.8, 0.65)
                } else if haptic_pi2[i] {
                    // Bridging μ-η¹:η²-alkenyls (M–C=CH–) and heteroatom-substituted
                    // η²-alkenes (e.g. η²-enol ethers) resonate significantly downfield
                    // of unfunctionalized η²-alkenes.
                    let deshielded_pi2 = self.attachments.iter().any(|att| {
                        att.members.len() == 2
                            && att.endpoint.is_some()
                            && att.members.contains(&i)
                            && att.members.iter().any(|&c| {
                                graph[c].iter().any(|&(n, _)| {
                                    matches!(self.atoms[n].element.as_str(), "O" | "N")
                                }) || self.bonds.iter().any(|b| {
                                    (b.a == c && is_metal(&self.atoms[b.b].element))
                                        || (b.b == c && is_metal(&self.atoms[b.a].element))
                                })
                            })
                    });
                    let heavy_nbrs = graph[i]
                        .iter()
                        .filter(|&&(j, _)| self.atoms[j].element != "H")
                        .count();
                    if deshielded_pi2 {
                        (3.0, 1.1)
                    } else if heavy_nbrs >= 2 {
                        (2.4, 1.2)
                    } else {
                        (1.8, 1.0)
                    }
                } else {
                    h
                }
            } else {
                c
            };
            if proton
                && let Some((_, end_ord)) = split_pi2_ch2[i]
                && count == 2
                && (ids.len() == 3 || (ids.len() == 1 && atom.hydrogens == 2))
            {
                let explicit = ids.len() == 3;
                let (d_a, d_b) = if end_ord == 0 {
                    (-0.35, 0.05)
                } else {
                    (-0.15, 0.25)
                };
                let base_ppm = 1.5;
                let ids_a = if explicit {
                    vec![atom.id, ids[1]]
                } else {
                    vec![atom.id]
                };
                let ids_b = if explicit {
                    vec![atom.id, ids[2]]
                } else {
                    vec![atom.id]
                };
                for (ord, (delta, site_ids)) in [(d_a, ids_a), (d_b, ids_b)].into_iter().enumerate()
                {
                    spins.push(Spin {
                        ppm: base_ppm + delta,
                        sigma_ppm: 1.0,
                        count: 1,
                        pinned: false,
                        copies: 1,
                    });
                    parents.push(i);
                    atom_ids.push(site_ids);
                    implicit_h_index.push((!explicit).then_some(ord));
                    split_ordinal.push(Some(ord as u8));
                }
                auto_split += 1;
                continue;
            }
            if proton
                && split_ring_ch2[i]
                && count == 2
                && (ids.len() == 3 || (ids.len() == 1 && atom.hydrogens == 2))
            {
                let split_sigma = sigma_ppm.hypot(0.25);
                let explicit = ids.len() == 3;
                let first = if explicit {
                    let h = self.atoms.iter().position(|a| a.id == ids[1]);
                    h.map(chair::Slot::Atom)
                } else {
                    Some(chair::Slot::Implicit(0))
                };
                // An axial ring proton resonates upfield of its equatorial partner.
                let (d_a, d_b) =
                    if let Some(axial) = first.and_then(|slot| chair::axial(&chairs, i, slot)) {
                        if axial { (-0.25, 0.25) } else { (0.25, -0.25) }
                    } else if explicit {
                        let ja = self.max_ring_vicinal_j(i, Some(ids[1]), None, &graph);
                        let jb = self.max_ring_vicinal_j(i, Some(ids[2]), None, &graph);
                        match (ja, jb) {
                            (Some(a), Some(b)) if a - b >= 2.0 => (-0.25, 0.25),
                            (Some(a), Some(b)) if b - a >= 2.0 => (0.25, -0.25),
                            _ => (-0.12, 0.12),
                        }
                    } else {
                        let ja = self.max_ring_vicinal_j(i, None, Some(0), &graph);
                        let jb = self.max_ring_vicinal_j(i, None, Some(1), &graph);
                        match (ja, jb) {
                            (Some(a), Some(b)) if a - b >= 2.0 => (-0.25, 0.25),
                            (Some(a), Some(b)) if b - a >= 2.0 => (0.25, -0.25),
                            _ => (-0.15, 0.15),
                        }
                    };
                let ids_a = if explicit {
                    vec![atom.id, ids[1]]
                } else {
                    vec![atom.id]
                };
                let ids_b = if explicit {
                    vec![atom.id, ids[2]]
                } else {
                    vec![atom.id]
                };
                spins.push(Spin {
                    ppm: ppm + d_a,
                    sigma_ppm: split_sigma,
                    count: 1,
                    pinned: false,
                    copies: 1,
                });
                parents.push(i);
                atom_ids.push(ids_a);
                implicit_h_index.push((!explicit).then_some(0));
                split_ordinal.push(Some(0));
                spins.push(Spin {
                    ppm: ppm + d_b,
                    sigma_ppm: split_sigma,
                    count: 1,
                    pinned: false,
                    copies: 1,
                });
                parents.push(i);
                atom_ids.push(ids_b);
                implicit_h_index.push((!explicit).then_some(1));
                split_ordinal.push(Some(1));
                auto_split += 1;
                continue;
            }
            spins.push(Spin {
                ppm,
                sigma_ppm,
                count,
                pinned: false,
                copies: 1,
            });
            parents.push(i);
            atom_ids.push(ids);
            implicit_h_index.push(None);
            split_ordinal.push(None);
        }
        if bridging_hydride {
            warnings.push(
                "Bridging metal hydrides (M–H–M) start at −12 ± 3.2 ppm (−23.2 to −0.8 ppm search window); verify assignment and couplings."
                    .into(),
            );
        }
        if spins.is_empty() {
            return Err(format!(
                "No {nucleus} sites found. Check the structure and isotope labels."
            ));
        }
        let mut couplings = vec![];
        if proton {
            if auto_split > 0 {
                warnings.push(format!(
                    "Empirical ¹H shifts automatically split {auto_split} diastereotopic ring CH₂ site(s) into individual proton spins with geminal coupling; other parents stay pooled."
                ));
            } else {
                warnings.push("Empirical ¹H shifts start with one site per parent. The initial model omits most long-range couplings.".into());
            }
            if exchange {
                warnings.push("Exchangeable OH/NH/SH positions and integrals can vary. The starting model omits their couplings.".into());
            }
            let mut geometric = 0;
            let mut idealized = 0;
            let mut w_couplings = 0;
            let slot = |s: usize| {
                let slot = match (implicit_h_index[s], atom_ids[s].as_slice()) {
                    _ if spins[s].count != 1 => return None,
                    (Some(k), _) => chair::Slot::Implicit(k),
                    (None, [_]) => chair::Slot::Implicit(0),
                    (None, [_, h]) => {
                        chair::Slot::Atom(self.atoms.iter().position(|a| a.id == *h)?)
                    }
                    _ => return None,
                };
                Some((parents[s], slot))
            };
            for (b, &j) in parents.iter().enumerate() {
                for (a, &i) in parents[..b].iter().enumerate() {
                    if self.atoms[i].element != "C" || self.atoms[j].element != "C" {
                        continue;
                    }
                    if i == j {
                        if split_pi2_ch2[i].is_some() {
                            // Coordinated η²-ethylene geminal ²J lies near 0 Hz (-2 to +3 Hz).
                            couplings.push(Coupling {
                                a,
                                b,
                                hz: 0.5,
                                sigma_hz: 2.0,
                            });
                            continue;
                        }
                        let alpha_o = graph[i]
                            .iter()
                            .any(|&(k, o)| o == 1 && self.atoms[k].element == "O");
                        couplings.push(Coupling {
                            a,
                            b,
                            hz: if alpha_o { -10.0 } else { -13.0 },
                            sigma_hz: 3.5,
                        });
                        continue;
                    }
                    let aromatic = self.atoms[i].aromatic && self.atoms[j].aromatic;
                    let order = graph[i].iter().find(|&&(k, _)| k == j).map(|&(_, o)| o);
                    if let (Some((x, alpha_i)), Some((y, alpha_j))) =
                        (five_member[i], five_member[j])
                        && x == y
                    {
                        // Two alpha protons couple across the donor. Two beta
                        // protons are adjacent. Alpha–beta pairs can be either
                        // vicinal or separated by an intervening carbon.
                        let furan = self.atoms[x].element == "O";
                        let (o, s) = match (alpha_i, alpha_j) {
                            (true, true) => (1.5, 2.8),
                            (false, false) => (3.4, 3.5),
                            _ if order.is_some() => (1.8, 4.8),
                            _ => (0.9, 1.0),
                        };
                        couplings.push(Coupling {
                            a,
                            b,
                            hz: if furan { o } else { s },
                            sigma_hz: 0.7,
                        });
                        continue;
                    }
                    let same_cp =
                        haptic_cp_group[i].is_some() && haptic_cp_group[i] == haptic_cp_group[j];
                    let same_split_pi2 = split_pi2_ch2[i].is_some()
                        && split_pi2_ch2[j].is_some()
                        && split_pi2_ch2[i].unwrap().0 == split_pi2_ch2[j].unwrap().0;
                    let (hz, sigma_hz) = match order {
                        _ if same_split_pi2 => match (split_ordinal[a], split_ordinal[b]) {
                            (Some(x), Some(y)) if x == y => (8.5, 2.5),
                            _ => (11.5, 2.5),
                        },
                        Some(_) if same_cp => (2.5, 1.0),
                        None if same_cp => (2.0, 1.0),
                        Some(_) if aromatic => {
                            let alpha = [i, j].iter().any(|&k| {
                                graph[k].iter().any(|&(l, _)| self.atoms[l].element == "N")
                            });
                            // A five-membered aromatic ring can have a
                            // smaller vicinal J than a benzenoid ortho pair.
                            // Do not cut off resolved 3–4 Hz splittings.
                            let small_ring =
                                self.has_other_ring_path(&graph, i, j, usize::MAX, true, 4);
                            (if alpha || small_ring { 5. } else { 7.8 }, 1.)
                        }
                        Some(2) => (12., 4.),
                        Some(1) => {
                            let saturated = [i, j]
                                .iter()
                                .all(|&k| graph[k].iter().all(|&(_, o)| o == 1));
                            let het = [i, j]
                                .iter()
                                .map(|&k| {
                                    graph[k]
                                        .iter()
                                        .filter(|&&(l, _)| {
                                            matches!(
                                                self.atoms[l].element.as_str(),
                                                "O" | "N" | "F" | "Cl" | "Br"
                                            )
                                        })
                                        .count()
                                })
                                .sum::<usize>();
                            if let (Some(x), Some(y)) = (slot(a), slot(b))
                                && let Some(hz) = chair::vicinal(&chairs, x, y, het)
                            {
                                idealized += 1;
                                (hz, if het >= 2 { 2.0 } else { 1.8 })
                            } else if saturated
                                && let Some(hz) = self.vicinal_indexed(
                                    &atom_ids[a],
                                    &atom_ids[b],
                                    spins[a].count,
                                    spins[b].count,
                                    implicit_h_index[a],
                                    implicit_h_index[b],
                                )
                            {
                                geometric += 1;
                                (hz, 1.8)
                            } else {
                                match (split_ordinal[a], split_ordinal[b]) {
                                    (Some(x), Some(y)) if x == y => (9.5, 3.0),
                                    (Some(_), Some(_)) => (5.5, 3.0),
                                    // Ordinal 0 starts upfield (axial-like, larger ³J), matching the 3D rule.
                                    (Some(0), None) | (None, Some(0)) => (9.5, 3.0),
                                    (Some(1), None) | (None, Some(1)) => (5.5, 3.0),
                                    _ => (7., 2.),
                                }
                            }
                        }
                        None if aromatic
                            && graph[i].iter().any(|&(k, _)| {
                                self.atoms[k].aromatic && graph[j].iter().any(|&(l, _)| l == k)
                            }) =>
                        {
                            (1.7, 0.8)
                        }
                        None if spins[a].count == 1
                            && spins[b].count == 1
                            && split_ring_ch2[i].max(split_ring_ch2[j])
                            && !self.atoms[i].aromatic
                            && !self.atoms[j].aromatic
                            && graph[i].iter().all(|&(_, o)| o == 1)
                            && graph[j].iter().all(|&(_, o)| o == 1) =>
                        {
                            // Detect rigid 3D all-trans W-coupling (⁴J_W ≈ 1.8 Hz) across a
                            // shared saturated ring carbon C_i–C_m–C_j when both H–C–C–C
                            // dihedrals exceed 145° in every populated conformer.
                            let shared_mid = graph[i].iter().find_map(|&(m, o1)| {
                                (o1 == 1
                                    && self.atoms[m].element == "C"
                                    && !self.atoms[m].aromatic
                                    && graph[m].iter().all(|&(_, o)| o == 1)
                                    && graph[j].iter().any(|&(l, o2)| l == m && o2 == 1))
                                .then_some(m)
                            });
                            let Some(mid) = shared_mid else { continue };
                            let ideal = slot(a)
                                .zip(slot(b))
                                .and_then(|(x, y)| chair::w_path(&chairs, x, mid, y));
                            if ideal.unwrap_or_else(|| {
                                self.is_planar_w_path(
                                    &atom_ids[a],
                                    &atom_ids[b],
                                    self.atoms[mid].id,
                                    implicit_h_index[a],
                                    implicit_h_index[b],
                                )
                            }) {
                                w_couplings += 1;
                                (1.8, 1.0)
                            } else {
                                continue;
                            }
                        }
                        None if self.is_cyclohexadiene_14_homoallylic(i, j, &graph) => (8.0, 2.5),
                        None if self.is_cyclohexadiene_14_allylic(i, j, &graph) => (1.5, 0.8),
                        _ => continue,
                    };
                    couplings.push(Coupling { a, b, hz, sigma_hz });
                }
            }
            if geometric > 0 {
                warnings.push(format!("Karplus estimates for {geometric} vicinal coupling(s), averaged over equivalent H pairs and supplied conformer weights. Fast exchange assumed."));
            } else if idealized == 0 && !couplings.is_empty() {
                warnings.push("Empirical couplings. No complete sp³ H–C–C–H geometry used.".into());
            }
            if idealized > 0 {
                warnings.push(format!("Idealized chair estimates for {idealized} vicinal coupling(s) in six-membered ring(s) without usable 3D pucker. The bulkier substituents are placed equatorial."));
            }
            if w_couplings > 0 {
                warnings.push(format!(
                    "Included {w_couplings} four-bond W-coupling prior(s) (1.8 ± 1.0 Hz) for rigid trans-coplanar H–C–C–C–H paths."
                ));
            }
        } else {
            warnings.push(
                "Broad ¹³C priors assume ¹H decoupling. Equal intensities are schematic.".into(),
            );
        }
        let mut system = System {
            spins,
            couplings,
            linewidth_hz: 1.,
        };
        if proton && auto_split_rings {
            let pooled = self.pool_copies(&mut system, &mut atom_ids);
            if pooled > 0 {
                warnings.push(format!(
                    "Pooled {pooled} symmetry-equivalent site(s) from separate, uncoupled spin systems into shared sites with a copy count. Equivalent groups are assumed isochronous."
                ));
            }
        }
        Ok(Prediction {
            system,
            atom_ids,
            warnings,
            revision: self.revision.clone(),
        })
    }

    fn shifts(&self, i: usize, g: &Neighbors) -> ((f64, f64), (f64, f64)) {
        let atom = &self.atoms[i];
        let attached = |i: usize, element: &str, order: u8| {
            g[i].iter()
                .any(|&(j, o)| self.atoms[j].element == element && o == order)
        };
        let carbonyl = |i: usize| self.atoms[i].element == "C" && attached(i, "O", 2);
        if atom.element != "C" {
            let h = match atom.element.as_str() {
                // An absent acid proton should remain unsupported instead of
                // moving to a crowded aliphatic band under the general OH prior.
                "O" if g[i].iter().any(|&(j, _)| carbonyl(j)) => return ((11.5, 1.), (0., 0.)),
                "O" if g[i].iter().any(|&(j, _)| self.atoms[j].aromatic) => 8.,
                "O" => 4.,
                "N" => 3.,
                _ => 2.,
            };
            return ((h, 3.), (0., 0.));
        }
        if atom.aromatic {
            return self.aromatic_shifts(i, g, 7.35);
        }
        let heavy = g[i]
            .iter()
            .filter(|&&(j, _)| self.atoms[j].element != "H")
            .count();
        // O–CH–O and O–CH–N centers: add the two mono-substitution
        // increments relative to a tertiary CH. Widen both starting
        // distributions in quadrature. These are empirical analogies.
        if atom.charge == 0
            && heavy == 3
            && attached(i, "O", 1)
            && g[i].iter().all(|&(j, order)| {
                order == 1
                    && self.atoms[j].charge == 0
                    && matches!(self.atoms[j].element.as_str(), "C" | "H" | "N" | "O")
            })
            && g[i]
                .iter()
                .filter(|&&(j, _)| self.atoms[j].element == "C")
                .count()
                == 1
        {
            let (h, c) = if attached(i, "N", 1) {
                (2.8, 46.)
            } else {
                (3.65, 72.)
            };
            return (
                (3.65 + (h - 1.7), 0.45 * 2_f64.sqrt()),
                (72. + (c - 35.), 10. * 2_f64.sqrt()),
            );
        }

        // Five- and six-membered donor-N rings can be conjugated
        // without a fully alternating cycle. Use a broad aromatic
        // starting H shift without changing atom flags or J topology.
        if atom.charge == 0
            && heavy == 2
            && (attached(i, "N", 1) || attached(i, "N", 2))
            && (attached(i, "C", 2) || attached(i, "N", 2))
        {
            let mut paths = vec![vec![i]];
            while let Some(path) = paths.pop() {
                for &(j, order) in &g[*path.last().unwrap()] {
                    if j == i && path.len() >= 5 && order != 3 {
                        return ((7.35, 0.45), (135., 10.));
                    }
                    if path.len() == 6 || path.contains(&j) || order == 3 {
                        continue;
                    }
                    let other = &self.atoms[j];
                    if other.charge == 0
                        && (other.element == "N"
                            || other.element == "C"
                                && (other.aromatic || g[j].iter().any(|&(_, o)| o == 2)))
                    {
                        let mut next = path.clone();
                        next.push(j);
                        paths.push(next);
                    }
                }
            }
        }
        let metal_bound = |idx: usize| -> bool {
            g[idx]
                .iter()
                .any(|&(m, _)| is_metal(&self.atoms[m].element))
                || self.attachments.iter().any(|att| {
                    att.endpoint
                        .is_some_and(|e| is_metal(&self.atoms[e].element))
                        && att.members.contains(&idx)
                })
        };
        let mut sigma_override: Option<f64> = None;
        let (h, c) = if carbonyl(i) {
            let ester = attached(i, "O", 1) || attached(i, "N", 1);
            (
                9.7,
                if ester {
                    170.
                } else if heavy == 2 {
                    195.
                } else {
                    205.
                },
            )
        } else if g[i].iter().any(|&(_, o)| o == 3) {
            (2.5, if attached(i, "N", 3) { 118. } else { 80. })
        } else if g[i].iter().any(|&(_, o)| o == 2) {
            // X–CH=C–C(=O) with a donor or a continuing π system at X.
            // Give the β proton the union of the generic alkene and aryl
            // search intervals. Leave α, terminal CH₂, ¹³C and J alone.
            if heavy == 2
                && atom.charge == 0
                && !metal_bound(i)
                && g[i].iter().any(|&(j, order)| {
                    let other = &self.atoms[j];
                    order == 1
                        && other.charge == 0
                        && (matches!(other.element.as_str(), "N" | "O")
                            || other.element == "C"
                                && (other.aromatic || attached(j, "C", 2) || attached(j, "N", 2)))
                })
                && g[i].iter().any(|&(j, order)| {
                    order == 2
                        && self.atoms[j].element == "C"
                        && self.atoms[j].charge == 0
                        && !self.atoms[j].aromatic
                        && !metal_bound(j)
                        && g[j]
                            .iter()
                            .any(|&(k, o)| o == 1 && carbonyl(k) && self.atoms[k].charge == 0)
                })
            {
                let center = 5.5_f64.midpoint(7.35);
                return ((center, 0.45 + (center - 5.5) / 3.5), (135., 10.));
            }
            (
                if heavy == 1 { 5. } else { 5.5 },
                if heavy == 1 { 115. } else { 135. },
            )
        } else if attached(i, "O", 1) {
            let ester = g[i].iter().any(|&(j, _)| {
                self.atoms[j].element == "O" && g[j].iter().any(|&(k, _)| k != i && carbonyl(k))
            });
            let h = if ester {
                // R₂CH–O–C(=O) is further downfield than RCH₂–O–C(=O).
                // Compare the sec-butyl esters in DOI 10.1039/C4RA11777H, ESI.
                let secondary = heavy == 3
                    && atom.charge == 0
                    && g[i]
                        .iter()
                        .filter(|&&(j, o)| self.atoms[j].element == "C" && o == 1)
                        .count()
                        == 2;
                if secondary {
                    4.9
                } else if heavy == 1 {
                    3.75
                } else {
                    4.1
                }
            } else if heavy == 1 {
                3.4
            } else {
                3.65
            };
            (
                h,
                match heavy {
                    1 => 54.,
                    2 => 62.,
                    _ => 72.,
                },
            )
        } else if attached(i, "N", 1) {
            if let Some(im_n) = g[i].iter().find_map(|&(j, o)| {
                (o == 1
                    && self.atoms[j].element == "N"
                    && !self.atoms[j].aromatic
                    && g[j]
                        .iter()
                        .any(|&(k, o2)| o2 == 2 && self.atoms[k].element == "C"))
                .then_some(j)
            }) {
                sigma_override = Some(if metal_bound(im_n) { 0.65 } else { 0.55 });
                (3.5, 52.)
            } else {
                (2.8, 46.)
            }
        } else if attached(i, "F", 1) {
            (4.5, 82.)
        } else if attached(i, "Cl", 1) || attached(i, "Br", 1) || attached(i, "I", 1) {
            (3.5, 38.)
        } else if attached(i, "S", 1) {
            (2.6, 32.)
        } else {
            let acyl = g[i].iter().filter(|&&(j, _)| carbonyl(j)).count();
            // Adjacent non-aromatic C=C bonds shift even saturated sites.
            // See doi:10.3390/molecules22101663 for isolated and bis-allylic CH₂.
            let alkenes = g[i]
                .iter()
                .filter(|&&(j, _)| {
                    self.atoms[j].element == "C" && !self.atoms[j].aromatic && attached(j, "C", 2)
                })
                .count();
            let imine_pair = g[i].iter().find_map(|&(j, _)| {
                (self.atoms[j].element == "C" && !self.atoms[j].aromatic)
                    .then(|| {
                        g[j].iter()
                            .find(|&&(k, o)| {
                                o == 2 && self.atoms[k].element == "N" && !self.atoms[k].aromatic
                            })
                            .map(|&(k, _)| (j, k))
                    })
                    .flatten()
            });
            if acyl >= 2 {
                (3.4, 50.)
            } else if acyl == 1 {
                (
                    if heavy == 1 { 2.2 } else { 2.45 },
                    if heavy == 1 { 27. } else { 40. },
                )
            } else if g[i].iter().any(|&(j, _)| self.atoms[j].aromatic) {
                if heavy == 1 { (2.35, 21.) } else { (2.7, 35.) }
            } else if alkenes >= 2 {
                (2.75, 26.)
            } else if alkenes == 1 {
                match heavy {
                    1 => (1.7, 20.),
                    2 => (2.05, 30.),
                    _ => (2.2, 35.),
                }
            } else if let Some((im_c, im_n)) = imine_pair {
                sigma_override = Some(if metal_bound(im_c) || metal_bound(im_n) {
                    0.65
                } else {
                    0.55
                });
                (if heavy == 1 { 2.05 } else { 2.35 }, 32.)
            } else if heavy == 1 {
                let beta = g[i]
                    .iter()
                    .any(|&(j, _)| attached(j, "O", 1) || attached(j, "N", 1));
                (if beta { 1.25 } else { 0.95 }, 14.)
            } else if heavy == 2 {
                let beta_carbonyl = g[i].iter().any(|&(j, _)| {
                    self.atoms[j].element == "C"
                        && !self.atoms[j].aromatic
                        && g[j].iter().any(|&(k, _)| k != i && carbonyl(k))
                });
                (if beta_carbonyl { 1.65 } else { 1.4 }, 28.)
            } else {
                (1.7, 35.)
            }
        };
        let sigma_h = if atom.charge == 0 {
            sigma_override.unwrap_or(0.45)
        } else {
            1.
        };
        ((h, sigma_h), (c, 10.))
    }

    // Traverse within a ring, accounting for the position of aza sites,
    // alkyl substituents, alkoxy groups and adjacent aromatic rings.
    fn aromatic_shifts(&self, i: usize, g: &Neighbors, mut h: f64) -> ((f64, f64), (f64, f64)) {
        let mut c = 128.;
        let mut ring = vec![(i, 0)];
        let mut cursor = 0;
        while cursor < ring.len() {
            let (j, d) = ring[cursor];
            cursor += 1;
            if self.atoms[j].element == "N" {
                let (dh, dc) = match d {
                    1 => (1.25, 22.),
                    2 => (-0.15, -5.),
                    _ => (0.32, 9.),
                };
                h += dh;
                c += dc;
            }
            for &(k, order) in &g[j] {
                let other = &self.atoms[k];
                if other.element == "H" || ring.iter().any(|&(id, _)| id == k) {
                    continue;
                }
                if other.aromatic
                    && (order == 4
                        || !g[j].iter().any(|&(_, o)| o == 4)
                            && !g[k].iter().any(|&(_, o)| o == 4)
                            && (order == 2
                                || self.has_other_ring_path(g, j, k, usize::MAX, true, 6)))
                {
                    if d < 3 {
                        ring.push((k, d + 1));
                    }
                    continue;
                }
                let (dh, dc) = match other.element.as_str() {
                    "C" if other.aromatic => {
                        let aza = g[k].iter().any(|&(l, _)| self.atoms[l].element == "N");
                        match d {
                            0 => (0., 10.),
                            1 => (if aza { 0.55 } else { 0.4 }, -1.),
                            2 => (0.02, 0.),
                            _ => (0., 0.),
                        }
                    }
                    // Use the existing aryl / azaaryl H increments as broad
                    // first approximations for an extended carbonyl pi system.
                    // Keep all carbon priors and the coupling model unchanged.
                    "C" => {
                        // Compare the two conjugated substituents to the existing
                        // aryl and azaaryl H increments. Keep the C priors.
                        let acyl = |u: usize| {
                            self.atoms[u].element == "C"
                                && g[u]
                                    .iter()
                                    .any(|&(v, o)| o == 2 && self.atoms[v].element == "O")
                        };
                        let direct = order == 1 && acyl(k);
                        let conjugated = direct
                            || order == 1
                                && g[k].iter().any(|&(l, o)| {
                                    o == 2
                                        && self.atoms[l].element == "C"
                                        && g[l].iter().any(|&(r, b)| b == 1 && acyl(r))
                                });
                        match d {
                            0 => (0., 10.),
                            1 if direct => (0.55, 1.),
                            1 if conjugated => (0.4, 1.),
                            1 => (-0.15, 1.),
                            2 => (if conjugated { 0.02 } else { -0.05 }, 0.),
                            _ => (if conjugated { 0. } else { -0.17 }, -3.),
                        }
                    }
                    "O" | "N" => match d {
                        0 => (0., 26.),
                        1 => (-0.5, -13.),
                        2 => (0., 2.),
                        _ => (-0.4, -7.),
                    },
                    _ => (0., 0.),
                };
                h += dh;
                c += dc;
            }
        }
        ((h, 0.32), (c, 7.))
    }

    /// Average J, never the angle. Every populated conformer must supply
    /// every proton of both sites or the empirical fallback applies.
    /// `idx_a` / `idx_b` select a single proton from `c.hydrogens` when an
    /// implicit-H ring CH₂ has been split into individual sites.
    fn vicinal_indexed(
        &self,
        a: &[u64],
        b: &[u64],
        na: usize,
        nb: usize,
        idx_a: Option<usize>,
        idx_b: Option<usize>,
    ) -> Option<f64> {
        let mut sum = 0.;
        let mut total = 0.;
        for c in self.conformers.iter().filter(|c| c.weight > 0.) {
            let protons = |ids: &[u64], implicit_idx: Option<usize>| -> Option<Vec<Point3>> {
                if let Some(k) = implicit_idx {
                    let pts = c.hydrogens.get(&ids[0])?;
                    return pts.get(k).copied().map(|p| vec![p]);
                }
                let mut points = c.hydrogens.get(&ids[0]).cloned().unwrap_or_default();
                for id in &ids[1..] {
                    points.push(*c.xyz.get(id)?);
                }
                Some(points)
            };
            let ha = protons(a, idx_a)?;
            let hb = protons(b, idx_b)?;
            if ha.len() != na || hb.len() != nb {
                return None;
            }
            for &x in &ha {
                for &y in &hb {
                    sum += c.weight * karplus(x, *c.xyz.get(&a[0])?, *c.xyz.get(&b[0])?, y)?;
                    total += c.weight;
                }
            }
        }
        (total > 0.)
            .then_some(sum / total)
            .filter(|x| x.is_finite())
    }

    fn is_planar_w_path(
        &self,
        a: &[u64],
        b: &[u64],
        mid_id: u64,
        idx_a: Option<usize>,
        idx_b: Option<usize>,
    ) -> bool {
        let mut seen = false;
        for c in self.conformers.iter().filter(|c| c.weight > 0.) {
            let single_h = |ids: &[u64], implicit_idx: Option<usize>| -> Option<Point3> {
                if let Some(k) = implicit_idx {
                    return c.hydrogens.get(&ids[0])?.get(k).copied();
                }
                if ids.len() == 2 {
                    return c.xyz.get(&ids[1]).copied();
                }
                let pts = c.hydrogens.get(&ids[0])?;
                (pts.len() == 1).then(|| pts[0])
            };
            let (Some(ha), Some(hb), Some(ca), Some(cm), Some(cb)) = (
                single_h(a, idx_a),
                single_h(b, idx_b),
                c.xyz.get(&a[0]).copied(),
                c.xyz.get(&mid_id).copied(),
                c.xyz.get(&b[0]).copied(),
            ) else {
                return false;
            };
            let (Some(cos1), Some(cos2)) =
                (dihedral_cos(ha, ca, cm, cb), dihedral_cos(ca, cm, cb, hb))
            else {
                return false;
            };
            // Both H_a–C_a–C_m–C_b and C_a–C_m–C_b–H_b must be nearly antiperiplanar (> 145°).
            if cos1 > -0.82 || cos2 > -0.82 {
                return false;
            }
            seen = true;
        }
        seen
    }

    /// Identify neutral sp³ CH₂ carbons belonging to either:
    /// 1. a 5–8 membered saturated ring (all ring bonds single, non-aromatic;
    ///    excludes O–CH₂–O acetals, fast-flipping symmetric rings like
    ///    cyclohexane/piperidine/dioxane, and symmetric cages such as
    ///    bicyclo[2.2.2]octane, quinuclidine, adamantane, or norbornane C7)
    ///    whose two ring faces are topologically diastereotopic because the
    ///    ring contains a tetrahedral stereocenter or a ring carbon carrying
    ///    two distinct exocyclic substituents; or
    /// 2. a 4–8 membered non-aromatic ring (bonds of order 1 or 2) coordinated
    ///    on one face by a single metal haptic `Attachment` touching at least
    ///    two ring atoms, with at most 8 total protons in the ring.
    fn diastereotopic_ring_methylenes(&self, graph: &Neighbors, pooled: &[bool]) -> Vec<bool> {
        let n = self.atoms.len();
        let mut flags = vec![false; n];
        if n < 4 {
            return flags;
        }
        let total_h = |idx: usize| -> usize {
            self.atoms[idx].hydrogens
                + graph[idx]
                    .iter()
                    .filter(|&&(j, _)| self.atoms[j].element == "H" && self.atoms[j].isotope <= 1)
                    .count()
        };
        let heavy_neighbors = |idx: usize| -> Vec<(usize, u8)> {
            graph[idx]
                .iter()
                .copied()
                .filter(|&(j, _)| self.atoms[j].element != "H")
                .collect()
        };
        let in_metal_attachment = |idx: usize| -> bool {
            self.attachments.iter().any(|att| {
                att.endpoint
                    .is_some_and(|e| is_metal(&self.atoms[e].element))
                    && att.members.contains(&idx)
            })
        };

        // 5-round Weisfeiler-Lehman topological equivalence refinement on heavy atoms.
        let mut classes: Vec<u64> = (0..n)
            .map(|i| {
                let a = &self.atoms[i];
                let mut h = 14695981039346656037_u64;
                let mix = |acc: &mut u64, v: u64| {
                    *acc ^= v;
                    *acc = acc.wrapping_mul(1099511628211);
                };
                for b in a.element.bytes() {
                    mix(&mut h, b as u64);
                }
                mix(&mut h, (a.charge as i64 as u64).wrapping_add(16));
                mix(&mut h, u64::from(a.aromatic));
                mix(&mut h, u64::from(in_metal_attachment(i)));
                mix(&mut h, total_h(i) as u64);
                mix(&mut h, heavy_neighbors(i).len() as u64);
                h
            })
            .collect();
        for _ in 0..5 {
            let mut next = vec![0u64; n];
            for i in 0..n {
                if self.atoms[i].element == "H" {
                    continue;
                }
                let mut nbr_tags: Vec<(u8, u64)> = heavy_neighbors(i)
                    .into_iter()
                    .map(|(j, order)| (order, classes[j]))
                    .collect();
                nbr_tags.sort_unstable();
                let mut h = classes[i].wrapping_mul(1099511628211);
                for (order, c) in nbr_tags {
                    h ^= (order as u64).wrapping_mul(0x9e3779b97f4a7c15) ^ c;
                    h = h.wrapping_mul(1099511628211);
                }
                next[i] = h;
            }
            classes = next;
        }

        let is_stereocenter = |c: usize| -> bool {
            let a = &self.atoms[c];
            if a.element != "C" || a.aromatic || a.charge != 0 {
                return false;
            }
            let th = total_h(c);
            if th > 1 {
                return false;
            }
            let heavies = heavy_neighbors(c);
            if heavies.len() + th != 4 || heavies.iter().any(|&(_, o)| o != 1) {
                return false;
            }
            let mut seen: Vec<u64> = heavies.iter().map(|&(j, _)| classes[j]).collect();
            seen.sort_unstable();
            seen.dedup();
            seen.len() == heavies.len()
        };
        let stereocenter: Vec<bool> = (0..n).map(is_stereocenter).collect();

        // A ring carbon `node` breaks face symmetry of `excluded` when its two exocyclic
        // substituents (heavy neighbors outside `excluded`, plus any attached H) are distinct.
        let has_distinct_exocyclic = |node: usize, excluded: &[usize]| -> bool {
            let a = &self.atoms[node];
            if a.element != "C" || a.aromatic || a.charge != 0 {
                return false;
            }
            let th = total_h(node);
            let heavies = heavy_neighbors(node);
            if heavies.len() + th != 4 || heavies.iter().any(|&(_, o)| o != 1) {
                return false;
            }
            let mut exo_tags: Vec<u64> = heavies
                .iter()
                .filter(|&&(j, _)| !excluded.contains(&j))
                .map(|&(j, _)| classes[j].max(1))
                .collect();
            exo_tags.extend(std::iter::repeat_n(0, th)); // sentinel for hydrogen
            exo_tags.len() == 2 && exo_tags[0] != exo_tags[1]
        };

        let is_haptic_ring = |path: &[usize]| -> bool {
            if !(4..=8).contains(&path.len()) {
                return false;
            }
            let ring_protons: usize = path.iter().map(|&node| total_h(node)).sum();
            if ring_protons > 8 {
                return false;
            }
            let mut metals = Vec::new();
            for att in &self.attachments {
                let Some(endpoint) = att.endpoint else {
                    continue;
                };
                if !is_metal(&self.atoms[endpoint].element) {
                    continue;
                }
                let hits = path
                    .iter()
                    .filter(|&&node| att.members.contains(&node))
                    .count();
                if hits >= 2 && !metals.contains(&endpoint) {
                    metals.push(endpoint);
                }
            }
            metals.len() == 1
        };

        for i in 0..n {
            if pooled[i] {
                continue;
            }
            let a = &self.atoms[i];
            if a.element != "C"
                || a.aromatic
                || a.charge != 0
                || total_h(i) != 2
                || graph[i].iter().any(|&(_, o)| o != 1)
            {
                continue;
            }
            let heavies = heavy_neighbors(i);
            if heavies.len() != 2 {
                continue;
            }
            // Exclude O–CH₂–O acetals whose geminal J is near 0 to -1.5 Hz.
            if heavies.iter().all(|&(j, _)| self.atoms[j].element == "O") {
                continue;
            }
            let (u, v) = (heavies[0].0, heavies[1].0);
            let mut cycles: Vec<(Vec<usize>, bool)> = Vec::new();
            let mut stack: Vec<(usize, Vec<usize>, bool)> = vec![(u, vec![i, u], true)];
            let mut expanded = 0usize;
            while let Some((cur, path, all_single)) = stack.pop() {
                if cur == v {
                    if (4..=8).contains(&path.len()) {
                        cycles.push((path, all_single));
                        if cycles.len() >= 64 {
                            break;
                        }
                    }
                    continue;
                }
                if path.len() >= 8 || expanded >= 4096 {
                    continue;
                }
                expanded += 1;
                for &(nxt, order) in &graph[cur] {
                    if !matches!(order, 1 | 2)
                        || self.atoms[nxt].element == "H"
                        || self.atoms[nxt].aromatic
                        || is_metal(&self.atoms[nxt].element)
                        || nxt == i
                        || path.contains(&nxt)
                    {
                        continue;
                    }
                    let mut next_path = path.clone();
                    next_path.push(nxt);
                    stack.push((nxt, next_path, all_single && order == 1));
                }
            }
            if cycles.is_empty() {
                continue;
            }
            // Symmetric-cage guard: if two shortest cycles through (u, i, v) share the
            // same WL atom-class multiset and no atom on their shared spine carries
            // distinct exocyclic substituents outside their union, reflection swaps the
            // two cycles and renders the CH₂ protons equivalent (e.g. bicyclo[2.2.2]octane,
            // quinuclidine, adamantane, norbornane C7).
            let min_len = cycles.iter().map(|(p, _)| p.len()).min().unwrap();
            let shortest: Vec<&Vec<usize>> = cycles
                .iter()
                .filter(|(p, _)| p.len() == min_len)
                .map(|(p, _)| p)
                .collect();
            if shortest.len() >= 2 {
                let multisets: Vec<Vec<u64>> = shortest
                    .iter()
                    .map(|p| {
                        let mut m: Vec<u64> = p.iter().map(|&idx| classes[idx]).collect();
                        m.sort_unstable();
                        m
                    })
                    .collect();
                let mut symmetric_cage = false;
                'cage: for a_idx in 0..shortest.len() {
                    for b_idx in (a_idx + 1)..shortest.len() {
                        if multisets[a_idx] != multisets[b_idx] {
                            continue;
                        }
                        let mut union = shortest[a_idx].clone();
                        for &node in shortest[b_idx] {
                            if !union.contains(&node) {
                                union.push(node);
                            }
                        }
                        let spine_asymmetric = shortest[a_idx]
                            .iter()
                            .filter(|&&node| shortest[b_idx].contains(&node))
                            .any(|&node| has_distinct_exocyclic(node, &union));
                        if !spine_asymmetric {
                            symmetric_cage = true;
                            break 'cage;
                        }
                    }
                }
                if symmetric_cage {
                    continue;
                }
            }

            let face_asymmetric = cycles.iter().any(|(path, all_single)| {
                let saturated_diastereotopic = *all_single
                    && (5..=8).contains(&path.len())
                    && path
                        .iter()
                        .any(|&node| stereocenter[node] || has_distinct_exocyclic(node, path));
                saturated_diastereotopic || is_haptic_ring(path)
            });
            if face_asymmetric {
                flags[i] = true;
            }
        }
        flags
    }

    fn max_ring_vicinal_j(
        &self,
        parent: usize,
        h_id: Option<u64>,
        implicit_idx: Option<usize>,
        graph: &Neighbors,
    ) -> Option<f64> {
        let mut best: Option<f64> = None;
        let a_ids: Vec<u64> = match h_id {
            Some(id) => vec![self.atoms[parent].id, id],
            None => vec![self.atoms[parent].id],
        };
        for &(nbr, order) in &graph[parent] {
            if order != 1 || self.atoms[nbr].element != "C" || self.atoms[nbr].aromatic {
                continue;
            }
            let nbr_hs: Vec<u64> = graph[nbr]
                .iter()
                .filter_map(|&(k, _)| {
                    let h = &self.atoms[k];
                    (h.element == "H" && h.isotope <= 1).then_some(h.id)
                })
                .collect();
            if !nbr_hs.is_empty() {
                for &nh in &nbr_hs {
                    if let Some(j) = self.vicinal_indexed(
                        &a_ids,
                        &[self.atoms[nbr].id, nh],
                        1,
                        1,
                        implicit_idx,
                        None,
                    ) {
                        best = Some(best.map_or(j, |b| b.max(j)));
                    }
                }
            } else if self.atoms[nbr].hydrogens > 0 {
                for nh_idx in 0..self.atoms[nbr].hydrogens {
                    if let Some(j) = self.vicinal_indexed(
                        &a_ids,
                        &[self.atoms[nbr].id],
                        1,
                        1,
                        implicit_idx,
                        Some(nh_idx),
                    ) {
                        best = Some(best.map_or(j, |b| b.max(j)));
                    }
                }
            }
        }
        best
    }

    // Two sp³ ring carbons i and j at positions 1 and 4 of a non-aromatic
    // 1,4-cyclohexadiene ring (i — a == b — j — c == d — i) carry a large
    // homoallylic ⁵J coupling (~7–10 Hz) enforced by the planar ring.
    fn is_cyclohexadiene_14_homoallylic(&self, i: usize, j: usize, graph: &Neighbors) -> bool {
        let is_sp3_c = |u: usize| {
            let a = &self.atoms[u];
            a.element == "C" && !a.aromatic && graph[u].iter().all(|&(_, o)| o == 1)
        };
        if !is_sp3_c(i) || !is_sp3_c(j) {
            return false;
        }
        let mut bridges: Vec<(usize, usize)> = Vec::new();
        for &(a, o1) in &graph[i] {
            if o1 != 1 || self.atoms[a].element != "C" || self.atoms[a].aromatic || a == j {
                continue;
            }
            for &(b, o2) in &graph[a] {
                if o2 != 2
                    || self.atoms[b].element != "C"
                    || self.atoms[b].aromatic
                    || b == i
                    || b == j
                {
                    continue;
                }
                if graph[b].iter().any(|&(k, o3)| k == j && o3 == 1) {
                    bridges.push((a, b));
                }
            }
        }
        for idx in 0..bridges.len() {
            let (a1, b1) = bridges[idx];
            for &(a2, b2) in &bridges[idx + 1..] {
                if a1 != a2 && a1 != b2 && b1 != a2 && b1 != b2 {
                    // Exclude bridged bicyclic systems (norbornadiene,
                    // bicyclo[2.2.2]octadiene, bicyclo[4.2.2]deca-7,9-diene,
                    // barrelene, etc.) where a short non-metal bridge (<= 5
                    // bonds) outside the 1,4-diene ring locks the ring into a
                    // boat rather than a planar 1,4-diene.
                    let mut dist = vec![usize::MAX; self.atoms.len()];
                    let mut queue = std::collections::VecDeque::new();
                    dist[i] = 0;
                    queue.push_back(i);
                    let mut bridged = false;
                    while let Some(u) = queue.pop_front() {
                        if dist[u] >= 5 {
                            continue;
                        }
                        for &(v, _) in &graph[u] {
                            if v == a1
                                || v == b1
                                || v == a2
                                || v == b2
                                || is_metal(&self.atoms[v].element)
                            {
                                continue;
                            }
                            if v == j {
                                bridged = true;
                                break;
                            }
                            if dist[v] == usize::MAX {
                                dist[v] = dist[u] + 1;
                                queue.push_back(v);
                            }
                        }
                        if bridged {
                            break;
                        }
                    }
                    if !bridged {
                        return true;
                    }
                }
            }
        }
        false
    }

    // Allylic ⁴J path (i — a == b) inside a non-aromatic 1,4-cyclohexadiene
    // ring between an sp³ ring CH/CH₂ and the alkene =CH across a double bond.
    fn is_cyclohexadiene_14_allylic(&self, i: usize, j: usize, graph: &Neighbors) -> bool {
        let check = |sp3: usize, alk: usize| -> bool {
            if self.atoms[sp3].element != "C"
                || self.atoms[sp3].aromatic
                || !graph[sp3].iter().all(|&(_, o)| o == 1)
                || self.atoms[alk].element != "C"
                || self.atoms[alk].aromatic
            {
                return false;
            }
            for &(mid, o1) in &graph[sp3] {
                if o1 != 1
                    || self.atoms[mid].element != "C"
                    || self.atoms[mid].aromatic
                    || mid == alk
                {
                    continue;
                }
                if !graph[mid].iter().any(|&(k, o2)| k == alk && o2 == 2) {
                    continue;
                }
                // Confirm sp3 — mid == alk is one arm of a 1,4-cyclohexadiene ring.
                for &(opp, o3) in &graph[alk] {
                    if o3 == 1
                        && opp != sp3
                        && opp != mid
                        && self.is_cyclohexadiene_14_homoallylic(sp3, opp, graph)
                    {
                        return true;
                    }
                }
            }
            false
        };
        check(i, j) || check(j, i)
    }
}

fn dihedral_cos(h: Point3, a: Point3, b: Point3, k: Point3) -> Option<f64> {
    let sub = |p: Point3, q: Point3| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    let dot = |p: Point3, q: Point3| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    let axis = sub(b, a);
    let aa = dot(axis, axis);
    if aa <= 1e-12 {
        return None;
    }
    let project = |v: Point3| sub(v, axis.map(|x| x * dot(v, axis) / aa));
    let x = project(sub(h, a));
    let y = project(sub(k, b));
    let denom = (dot(x, x) * dot(y, y)).sqrt();
    (denom > 1e-12)
        .then_some(dot(x, y) / denom)
        .filter(|c| c.is_finite())
}

/// Approximate saturated vicinal proton coupling. Project both C–H vectors
/// perpendicular to the C–C axis. The generic Karplus coefficients (12, −1,
/// 1) give about 7 Hz under free rotation. No substituent corrections.
pub(super) fn karplus(h: Point3, a: Point3, b: Point3, k: Point3) -> Option<f64> {
    let cos = dihedral_cos(h, a, b, k)?;
    Some(12. * cos * cos - cos + 1.)
}
