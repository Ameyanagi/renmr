use super::Model;
use crate::work::Document;
use renmr::{Result, structure::Molecule};
use std::collections::BTreeMap;

impl Model {
    /// Apply to a temporary draft. Discard it on error, including any splits.
    pub(crate) fn apply_assignments(
        &mut self,
        molecule: &Molecule,
        doc: &Document,
        lock: bool,
    ) -> Result<Vec<usize>> {
        if !doc.proton_absorption() {
            return Err("Select a 1D ¹H absorption spectrum to use manual assignments.".into());
        }
        if self.prediction.revision != molecule.revision {
            return Err("Reset the model to match the current structure first.".into());
        }
        let tol = doc.annotation_tol();
        let mut assigned: BTreeMap<u64, Vec<f64>> = BTreeMap::new();
        for entry in &doc.manual_assignments {
            if entry.indirect_ppm.is_some() {
                continue;
            }
            let parent = molecule
                .canonical_assignment_atom(entry.atom_id)
                .ok_or_else(|| {
                    format!("Reassign atom #{} on the current structure.", entry.atom_id)
                })?;
            doc.validate_manual_atom(molecule, parent)?;
            let Some((ppm, _)) = doc.resolvable_manual_target(entry.ppm, None) else {
                return Err(format!(
                    "Reassign atom #{parent} to an observed signal or picked peak."
                ));
            };
            if let Some(tag) = doc.signal_tag(ppm) {
                return Err(format!(
                    "Signal at {ppm:.3} ppm is tagged {}. Set it back to Analyte first.",
                    tag.label()
                ));
            }
            let shifts = assigned.entry(parent).or_default();
            if !shifts.iter().any(|p| (p - ppm).abs() <= tol) {
                shifts.push(ppm);
            }
        }
        if assigned.is_empty() {
            return Err("Assign a ¹H signal to an atom on this spectrum first.".into());
        }

        // Check every ID. A tBu site, for instance, has three methyl parents
        // even within one copy. Only a pair on the same CH₂ justifies a split.
        let mut affected = Vec::new();
        let n = self.start.spins.len();
        for a in 0..n {
            let parents: Vec<_> = self.prediction.atom_ids[a]
                .iter()
                .filter_map(|&id| assigned.remove(&id).map(|shifts| (id, shifts)))
                .collect();
            let Some(&(parent, ref shifts)) = parents.iter().max_by_key(|(_, s)| s.len()) else {
                continue;
            };
            for (other, observed) in &parents {
                if observed
                    .iter()
                    .any(|p| !shifts.iter().any(|q| (p - q).abs() <= tol))
                {
                    return Err(format!(
                        "Atoms #{parent} and #{other} share a shift. Resolve their conflicting assignments first."
                    ));
                }
            }
            let b = (a + 1..n).find(|&i| self.prediction.atom_ids[i].contains(&parent));
            let targets = match shifts.as_slice() {
                [ppm] => {
                    let mut site = a;
                    if let Some(b) = b {
                        let da = (self.start.spins[a].ppm - ppm).abs();
                        let db = (self.start.spins[b].ppm - ppm).abs();
                        if (da - db).abs() <= tol {
                            return Err(format!(
                                "Both shifts for atom #{parent} are equally close. Assign both signals first."
                            ));
                        }
                        if db < da {
                            site = b;
                        }
                    }
                    vec![(site, *ppm)]
                }
                [x, y] if molecule.is_ch2(parent) => {
                    let b = if let Some(b) = b {
                        b
                    } else {
                        if self.start.spins[a].pinned {
                            return Err(format!("Unlock C{parent} before splitting its shift."));
                        }
                        self.split(a)?;
                        self.start.spins.len() - 1
                    };
                    // Match Document::manual_diastereotopic_label regardless of click order.
                    vec![(a, x.max(*y)), (b, x.min(*y))]
                }
                _ => {
                    return Err(format!(
                        "Clear extra manual shifts for atom #{parent} first."
                    ));
                }
            };
            for (i, ppm) in targets {
                let spin = &mut self.start.spins[i];
                if spin.pinned && spin.ppm != ppm {
                    return Err(format!(
                        "Unlock the shift at {:.3} ppm for atom #{parent} before changing it.",
                        spin.ppm
                    ));
                }
                spin.ppm = ppm;
                spin.pinned |= lock;
                affected.push(i);
            }
        }
        if let Some(parent) = assigned.keys().next() {
            return Err(format!(
                "Atom #{parent} is missing from this model. Reset to the full structure or clear its assignment."
            ));
        }
        Ok(affected)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Msg, Workspace,
        work::{ManualAssignment, SignalTag},
    };

    fn demo() -> Workspace {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        w
    }

    fn assignment(atom_id: u64, ppm: f64) -> ManualAssignment {
        ManualAssignment {
            atom_id,
            ppm,
            indirect_ppm: None,
        }
    }

    fn rejected(model: &Model, m: &Molecule, doc: &Document, reason: &str) {
        let error = model.clone().apply_assignments(m, doc, true).unwrap_err();
        assert!(error.contains(reason), "{error}");
    }

    #[test]
    fn seed_and_lock_preserve_priors_other_edits_and_existing_locks() {
        let mut w = demo();
        let m = w.molecule.as_ref().unwrap();
        let mut model = Model::predicted(m, "1H").unwrap();
        let original = model.prediction.system.spins[0].ppm;
        let doc = &mut w.docs[0];
        let ppm = doc.groups[0].ppm;
        // H10 belongs to C1 in the example structure.
        doc.manual_assignments = vec![assignment(10, ppm)];
        model.start.spins[1].ppm = 2.1;
        model.start.spins[1].pinned = true;
        model.start.linewidth_hz = 1.8;
        for (lock, pinned) in [(false, false), (true, true), (false, true)] {
            assert_eq!(model.apply_assignments(m, doc, lock).unwrap(), [0]);
            assert_eq!(model.start.spins[0].ppm, ppm);
            assert_eq!(model.prediction.system.spins[0].ppm, original);
            assert!(!model.prediction.system.spins[0].pinned);
            assert_eq!(model.start.spins[1].ppm, 2.1);
            assert!(model.start.spins[1].pinned);
            assert_eq!(model.start.linewidth_hz, 1.8);
            assert_eq!(model.start.spins[0].pinned, pinned);
        }
        doc.manual_assignments[0].ppm = doc.groups[1].ppm;
        rejected(&model, m, doc, "Unlock");
    }

    #[test]
    fn symmetry_copies_agree_or_fail_and_only_a_paired_parent_splits() {
        let mut w = demo();
        let doc = &mut w.docs[0];
        let m = renmr::structure::parse("CCOCC").unwrap();
        let mut model = Model::predicted(&m, "1H").unwrap();
        let a = model.prediction.spin_for_atom(4).unwrap();
        let b = model.start.spins.len();
        let low = doc.groups[0].ppm.min(doc.groups[1].ppm);
        let high = doc.groups[0].ppm.max(doc.groups[1].ppm);
        doc.manual_assignments = vec![assignment(4, low), assignment(2, high)];
        rejected(&model, &m, doc, "conflicting");

        doc.manual_assignments[1].ppm = low;
        assert_eq!(model.apply_assignments(&m, doc, false).unwrap(), [a]);
        assert_eq!(model.start.spins[a].ppm, low);
        assert!(!model.start.spins[a].pinned);
        let prior = model.prediction.system.spins[a].ppm;
        model.start.couplings[0].hz = 7.35;
        doc.manual_assignments.push(assignment(4, high));
        model.start.spins[a].pinned = true;
        rejected(&model, &m, doc, "Unlock");
        model.start.spins[a].pinned = false;
        for lock in [false, true] {
            assert_eq!(model.apply_assignments(&m, doc, lock).unwrap(), [a, b]);
            assert_eq!(model.start.spins.len(), b + 1);
            assert_eq!(model.start.spins[a].ppm, high);
            assert_eq!(model.start.spins[b].ppm, low);
            for i in [a, b] {
                assert_eq!(model.start.spins[i].pinned, lock);
                assert_eq!(model.prediction.system.spins[i].ppm, prior);
                assert_eq!(model.prediction.atom_ids[i], [2, 4]);
            }
            assert_eq!(model.start.couplings[0].hz, 7.35);
            assert_eq!(model.start.couplings[1].hz, 7.35);
            assert_eq!(model.start.couplings[2].hz, -12.);
        }
    }

    #[test]
    fn pooled_methyls_can_share_one_site_within_a_single_copy() {
        let mut w = demo();
        let doc = &mut w.docs[0];
        let m = renmr::structure::parse("CC(C)(C)O").unwrap();
        let mut model = Model::predicted(&m, "1H").unwrap();
        let ppm = doc.groups[0].ppm;
        doc.manual_assignments = vec![assignment(4, ppm)];
        assert_eq!(model.apply_assignments(&m, doc, true).unwrap(), [0]);
        assert_eq!(model.start.spins[0].ppm, ppm);
        assert_eq!(model.start.spins[0].count, 9);
        doc.manual_assignments
            .push(assignment(1, doc.groups[1].ppm));
        rejected(&model, &m, doc, "conflicting");
    }

    #[test]
    fn one_assignment_on_split_pair_needs_a_unique_closest_shift() {
        let mut w = demo();
        let doc = &mut w.docs[0];
        let m = w.molecule.as_ref().unwrap();
        let mut model = Model::predicted(m, "1H").unwrap();
        let a = model.prediction.spin_for_atom(3).unwrap();
        let b = model.start.spins.len();
        let ppm = doc.groups[0].ppm;
        doc.manual_assignments = vec![assignment(3, ppm)];
        model.start.spins[a].ppm = ppm;
        model.split(a).unwrap();
        rejected(&model, m, doc, "both signals");
        model.start.spins[a].ppm = ppm + 0.5;
        assert_eq!(model.apply_assignments(m, doc, true).unwrap(), [b]);
        assert_eq!(model.start.spins[a].ppm, ppm + 0.5);
        assert!(!model.start.spins[a].pinned);
        assert_eq!(model.start.spins[b].ppm, ppm);
        assert!(model.start.spins[b].pinned);
    }

    #[test]
    fn only_current_observed_proton_assignments_can_seed_the_model() {
        let mut w = demo();
        let m = w.molecule.as_ref().unwrap();
        let mut model = Model::predicted(m, "1H").unwrap();
        for doc in &w.docs[1..] {
            rejected(&model, m, doc, "1D ¹H");
        }
        let doc = &mut w.docs[0];
        let ppm = doc.groups[0].ppm;
        doc.manual_assignments = vec![ManualAssignment {
            indirect_ppm: Some(50.),
            ..assignment(1, ppm)
        }];
        assert!(model.apply_assignments(m, doc, false).is_err());
        doc.manual_assignments.push(assignment(2, ppm));
        assert_eq!(model.apply_assignments(m, doc, false).unwrap(), [1]);
        doc.signal_tags.push((ppm, SignalTag::Solvent));
        rejected(&model, m, doc, "Solvent");
        doc.signal_tags.clear();
        doc.manual_assignments = vec![assignment(2, 500.)];
        rejected(&model, m, doc, "observed");
        doc.manual_assignments = vec![assignment(4, ppm)];
        model.prediction.atom_ids.pop();
        model.prediction.system.spins.pop();
        model.start.spins.pop();
        rejected(&model, m, doc, "missing");
    }
}
