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
        let ids = &mut self.atom_ids[i];
        let parent = ids[0];
        let explicit = ids.split_off(1);
        self.atom_ids.push(vec![parent]);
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
    /// Generate one site per parent atom. Attached protons are pooled,
    /// including potentially diastereotopic pairs. The carbon model assumes
    /// proton decoupling and ignores isotope satellites and relaxation.
    pub fn predict(&self, nucleus: &str) -> Result<Prediction> {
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
        let graph = self.ligand_neighbors();
        let mut warnings = self.warnings.clone();
        let mut spins = vec![];
        let mut atom_ids = vec![];
        let mut parents = vec![];
        let mut exchange = false;
        let mut pooled = vec![false; self.atoms.len()];
        let mut haptic_cp_ring = vec![false; self.atoms.len()];
        let mut haptic_pi2 = vec![false; self.atoms.len()];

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
            for att in &self.attachments {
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
                        });
                        parents.push(methyls[0]);
                        atom_ids.push(ids);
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
                        });
                        parents.push(att.members[0]);
                        atom_ids.push(ids);
                        continue;
                    }
                    for &c in &att.members {
                        haptic_cp_ring[c] = true;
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
                    });
                    parents.push(methyls[0]);
                    atom_ids.push(ids);
                }
            }
        }

        if !self.attachments.is_empty() {
            warnings.push(
                "Haptic/multi-center ligands use broadened empirical priors. Review metal-shifted and equivalent ring signals."
                    .into(),
            );
        }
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
                    sigma_ppm: 8.0,
                    count: 1,
                    pinned: false,
                });
                parents.push(i);
                atom_ids.push(ids);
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
            let (h, c) = self.shifts(i, &graph);
            let (ppm, sigma_ppm) = if proton {
                if haptic_cp_ring[i] {
                    (4.8, 1.5)
                } else if haptic_pi2[i] {
                    (2.2, 2.0)
                } else {
                    h
                }
            } else {
                c
            };
            spins.push(Spin {
                ppm,
                sigma_ppm,
                count,
                pinned: false,
            });
            parents.push(i);
            atom_ids.push(ids);
        }
        if bridging_hydride {
            warnings.push(
                "Bridging metal hydrides (M–H–M) start at −12 ± 8 ppm; verify assignment and couplings."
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
            warnings.push("Empirical ¹H shifts start with one site per parent. The initial model omits most long-range couplings.".into());
            if exchange {
                warnings.push("Exchangeable OH/NH/SH positions and integrals can vary. Their couplings are omitted.".into());
            }
            let mut geometric = 0;
            for (b, &j) in parents.iter().enumerate() {
                for (a, &i) in parents[..b].iter().enumerate() {
                    if self.atoms[i].element != "C" || self.atoms[j].element != "C" {
                        continue;
                    }
                    let aromatic = self.atoms[i].aromatic && self.atoms[j].aromatic;
                    let order = graph[i].iter().find(|&&(k, _)| k == j).map(|&(_, o)| o);
                    let (hz, sigma_hz) = match order {
                        Some(_) if aromatic => {
                            let alpha = [i, j].iter().any(|&k| {
                                graph[k].iter().any(|&(l, _)| self.atoms[l].element == "N")
                            });
                            (if alpha { 5. } else { 7.8 }, 1.)
                        }
                        Some(2) => (12., 4.),
                        Some(1) => {
                            let saturated = [i, j]
                                .iter()
                                .all(|&k| graph[k].iter().all(|&(_, o)| o == 1));
                            if saturated
                                && let Some(hz) = self.vicinal(
                                    &atom_ids[a],
                                    &atom_ids[b],
                                    spins[a].count,
                                    spins[b].count,
                                )
                            {
                                geometric += 1;
                                (hz, 1.8)
                            } else {
                                (7., 2.)
                            }
                        }
                        None if aromatic
                            && graph[i].iter().any(|&(k, _)| {
                                self.atoms[k].aromatic && graph[j].iter().any(|&(l, _)| l == k)
                            }) =>
                        {
                            (1.7, 0.8)
                        }
                        _ => continue,
                    };
                    couplings.push(Coupling { a, b, hz, sigma_hz });
                }
            }
            if geometric > 0 {
                warnings.push(format!("Karplus estimates for {geometric} vicinal coupling(s), averaged over equivalent H pairs and supplied conformer weights. Fast exchange assumed."));
            } else if !couplings.is_empty() {
                warnings.push("Empirical couplings. No complete sp³ H–C–C–H geometry used.".into());
            }
        } else {
            warnings.push(
                "Broad ¹³C priors assume ¹H decoupling. Equal intensities are schematic.".into(),
            );
        }
        Ok(Prediction {
            system: System {
                spins,
                couplings,
                linewidth_hz: 1.,
            },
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
            return self.aromatic_shifts(i, g);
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
            (2.8, 46.)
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
            } else if heavy == 1 {
                let beta = g[i]
                    .iter()
                    .any(|&(j, _)| attached(j, "O", 1) || attached(j, "N", 1));
                (if beta { 1.25 } else { 0.95 }, 14.)
            } else if heavy == 2 {
                (1.4, 28.)
            } else {
                (1.7, 35.)
            }
        };
        ((h, if atom.charge == 0 { 0.45 } else { 1. }), (c, 10.))
    }

    // Traverse within a ring, accounting for the position of aza sites,
    // alkyl substituents, alkoxy groups and adjacent aromatic rings.
    fn aromatic_shifts(&self, i: usize, g: &Neighbors) -> ((f64, f64), (f64, f64)) {
        let mut h = 7.35;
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
                            && (order == 2 || alternating_cycle(g, k, &mut vec![j, k], 2)))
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
    fn vicinal(&self, a: &[u64], b: &[u64], na: usize, nb: usize) -> Option<f64> {
        let mut sum = 0.;
        let mut total = 0.;
        for c in self.conformers.iter().filter(|c| c.weight > 0.) {
            let protons = |ids: &[u64]| -> Option<Vec<Point3>> {
                let mut points = c.hydrogens.get(&ids[0]).cloned().unwrap_or_default();
                for id in &ids[1..] {
                    points.push(*c.xyz.get(id)?);
                }
                Some(points)
            };
            let ha = protons(a)?;
            let hb = protons(b)?;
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
}

/// Approximate saturated vicinal proton coupling. Project both C–H vectors
/// perpendicular to the C–C axis. The generic Karplus coefficients (12, −1,
/// 1) give about 7 Hz under free rotation. No substituent corrections.
pub(super) fn karplus(h: Point3, a: Point3, b: Point3, k: Point3) -> Option<f64> {
    let sub = |p: Point3, q: Point3| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    let dot = |p: Point3, q: Point3| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    let axis = sub(b, a);
    let project = |v: Point3| sub(v, axis.map(|x| x * dot(v, axis) / dot(axis, axis)));
    let x = project(sub(h, a));
    let y = project(sub(k, b));
    let cos = dot(x, y) / (dot(x, x) * dot(y, y)).sqrt();
    cos.is_finite().then_some(12. * cos * cos - cos + 1.)
}
