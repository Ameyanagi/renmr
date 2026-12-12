//! Editable initial conditions, kept separate from predictions and fitted values.
use crate::{Workspace, work::Analysis};
use renmr::{
    Result, spin,
    structure::{Molecule, Prediction},
};
use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SimulationField {
    Shift(usize),
    Coupling(usize),
    Linewidth,
}

pub(crate) fn spin_suffix(model: &Prediction, i: usize) -> &'static str {
    let parent = model.atom_ids[i][0];
    if model.atom_ids[..i].iter().any(|ids| ids[0] == parent) {
        "b"
    } else if model.atom_ids[i + 1..].iter().any(|ids| ids[0] == parent) {
        "a"
    } else {
        ""
    }
}

pub(crate) fn site_label(w: &Workspace, model: &Prediction, i: usize) -> String {
    format!(
        "{}{}",
        w.site_name(model.atom_ids[i][0]),
        spin_suffix(model, i)
    )
}

#[derive(Clone, Debug)]
pub(crate) struct Model {
    pub prediction: Prediction,
    pub start: spin::System,
}

impl Model {
    pub fn predicted(molecule: &Molecule, nucleus: &str) -> Result<Self> {
        let prediction = molecule.predict(nucleus)?;
        Ok(Self {
            start: prediction.system.clone(),
            prediction,
        })
    }

    pub fn split(&mut self, i: usize) -> Result<()> {
        let spin = &self.start.spins[i];
        if spin.count != 2 || spin.pinned {
            return Err("Select an unlocked pair of equivalent protons.".into());
        }
        let b = self.start.spins.len();
        for system in [&mut self.prediction.system, &mut self.start] {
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
            system.couplings.push(spin::Coupling {
                a: i,
                b,
                hz: -12.,
                sigma_hz: 4.,
            });
        }
        // Break the symmetry of the start, leaving both shift priors centered
        // on the pooled prediction. The a/b labels have no stereochemical meaning.
        self.start.spins[i].ppm -= 0.02;
        self.start.spins[b].ppm += 0.02;
        let ids = &mut self.prediction.atom_ids[i];
        let parent = ids[0];
        let explicit = ids.split_off(1);
        self.prediction.atom_ids.push(vec![parent]);
        let mut warning = format!(
            "Split parent {parent} into two proton sites. Labels a/b do not assign stereochemistry."
        );
        if !explicit.is_empty() {
            warning.push_str(&format!(" Unassigned proton IDs {explicit:?}."));
        }
        self.prediction.warnings.push(warning);
        Ok(())
    }

    fn join(&mut self, i: usize, molecule: &Molecule) -> Result<()> {
        let parent = self.prediction.atom_ids[i][0];
        let b = self
            .prediction
            .atom_ids
            .iter()
            .enumerate()
            .skip(i + 1)
            .find(|(_, ids)| ids[0] == parent)
            .map(|(k, _)| k)
            .ok_or("Select the first member of a split pair.")?;
        if self.start.spins[i].pinned || self.start.spins[b].pinned {
            return Err("Unlock both proton shifts before merging.".into());
        }
        let original = molecule.predict("1H")?;
        let old = original
            .spin_for_atom(parent)
            .ok_or("Parent missing from the structure.")?;
        self.prediction.atom_ids[i] = original.atom_ids[old].clone();
        self.prediction.atom_ids.remove(b);
        for system in [&mut self.prediction.system, &mut self.start] {
            let second = system.spins.remove(b);
            system.spins[i].count = 2;
            system.spins[i].ppm = (system.spins[i].ppm + second.ppm) / 2.;
            system.couplings.retain_mut(|j| {
                if j.a == b || j.b == b {
                    return false;
                }
                j.a -= usize::from(j.a > b);
                j.b -= usize::from(j.b > b);
                true
            });
        }
        self.prediction
            .warnings
            .retain(|s| !s.starts_with(&format!("Split parent {parent} into ")));
        self.prediction.warnings.push(format!(
            "Rejoined parent {parent}. Retained the a site's couplings."
        ));
        Ok(())
    }

    pub fn add_pair(&mut self, a: usize, b: usize) -> Result<()> {
        if a == b
            || a.max(b) >= self.start.spins.len()
            || self
                .start
                .couplings
                .iter()
                .any(|j| (j.a == a && j.b == b) || (j.a == b && j.b == a))
        {
            return Err("Choose two different sites without an existing coupling.".into());
        }
        let j = spin::Coupling {
            a,
            b,
            hz: 2.,
            sigma_hz: 4.,
        };
        self.prediction.system.couplings.push(j.clone());
        self.start.couplings.push(j);
        self.prediction.warnings.push(format!(
            "User-added coupling between sites {} and {}.",
            a + 1,
            b + 1
        ));
        Ok(())
    }
}

#[derive(Clone, Default, Debug)]
pub(crate) struct Draft {
    pub edits: HashMap<SimulationField, String>,
    pub error: Option<String>,
    pub model: Option<Model>,
    pub editing: bool,
    pub partner: Option<usize>,
}

impl Draft {
    pub fn model(
        &self,
        molecule: &Molecule,
        nucleus: &str,
        previous: Option<&Analysis>,
    ) -> Result<Model> {
        let mut model = if let Some(model) = &self.model {
            model.clone()
        } else if let Some(a) = previous {
            Model {
                prediction: a.prediction.clone(),
                start: a.fit.system.clone(),
            }
        } else {
            Model::predicted(molecule, nucleus)?
        };
        model.start = self.initial(model.start)?;
        Ok(model)
    }

    pub fn change_model(
        &mut self,
        molecule: &Molecule,
        nucleus: &str,
        previous: Option<&Analysis>,
        change: crate::Msg,
    ) -> Result<()> {
        let model = if matches!(change, crate::Msg::ResetModel) {
            Model::predicted(molecule, nucleus)?
        } else {
            let mut model = self.model(molecule, nucleus, previous)?;
            match change {
                crate::Msg::SplitSite(i) => model.split(i)?,
                crate::Msg::JoinSite(i) => model.join(i, molecule)?,
                crate::Msg::RemoveCoupling(i) => {
                    let j = model.start.couplings.remove(i);
                    model.prediction.system.couplings.remove(i);
                    model.prediction.warnings.push(format!(
                        "Removed coupling between parents {} and {}.",
                        model.prediction.atom_ids[j.a][0], model.prediction.atom_ids[j.b][0]
                    ));
                }
                crate::Msg::AddCoupling(a, b) => model.add_pair(a, b)?,
                _ => unreachable!(),
            }
            model
        };
        *self = Self {
            model: Some(model),
            ..Self::default()
        };
        Ok(())
    }

    pub fn initial(&self, mut system: spin::System) -> Result<spin::System> {
        // Preserve full precision for values that were only rounded for display.
        for (&field, text) in &self.edits {
            let value = text
                .trim()
                .parse::<f64>()
                .ok()
                .filter(|n| n.is_finite())
                .ok_or("Enter a finite number for each parameter.")?;
            match field {
                SimulationField::Shift(i) => {
                    if system.spins[i].pinned {
                        return Err("Unlock the shift in Assignments before editing it.".into());
                    }
                    system.spins[i].ppm = value;
                }
                SimulationField::Coupling(i) => system.couplings[i].hz = value,
                SimulationField::Linewidth => system.linewidth_hz = value,
            }
        }

        if system.linewidth_hz <= 0. {
            return Err("Enter a positive linewidth in Hz.".into());
        }
        Ok(system)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Msg, Workspace};

    #[test]
    fn split_and_add_couplings_keep_parent_mapping_across_refits_and_restore() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let _ = w.update(Msg::EditStart(SimulationField::Coupling(0), "7.3".into()));
        let _ = w.update(Msg::SplitSite(2));
        let model = w.simulation.model.as_ref().unwrap();
        let prediction = &model.prediction;
        assert_eq!(site_label(&w, prediction, 2), "C3a");
        assert_eq!(site_label(&w, prediction, 4), "C3b");
        assert_eq!(prediction.atom_ids[2], vec![3]);
        assert_eq!(prediction.atom_ids[4], vec![3]);
        assert!(prediction.spin_for_atom(16).is_none());
        assert!(prediction.spin_for_atom(17).is_none());
        assert_eq!(prediction.spin_for_atom(18), Some(3));
        assert_eq!(model.start.spins.iter().map(|s| s.count).sum::<usize>(), 10);
        assert_eq!(model.start.couplings[1].hz, 7.3);
        assert_eq!(model.start.couplings[2].hz, -12.);
        assert_eq!(model.start.couplings[2].b, 4);
        let _ = w.update(Msg::AddCoupling(1, 3));
        let _ = w.update(Msg::AddCoupling(3, 1));
        assert!(w.simulation.error.is_some());
        let _ = w.update(Msg::EditStart(SimulationField::Coupling(3), "1.6".into()));
        let model = w
            .simulation
            .model(w.molecule.as_ref().unwrap(), "1H", None)
            .unwrap();
        assert_eq!(model.prediction.system.couplings[3].hz, 2.);
        assert_eq!(model.start.couplings[3].hz, 1.6);
        let ppm: Vec<_> = (0..1000).map(|i| i as f64 / 200.).collect();
        let y = spin::simulate(&model.start, &ppm, 100.).unwrap();
        let fit = spin::fit_from_with_cancel(
            &model.prediction.system,
            &model.start,
            &ppm,
            &y,
            100.,
            || false,
        )
        .unwrap();
        w.docs[0].analysis = Some(std::sync::Arc::new(Analysis {
            lines: spin::lines(&fit.system, 100.).unwrap(),
            fit,
            prediction: model.prediction,
            initial: model.start,
            checks: Err(String::new()),
        }));
        let _ = w.update(Msg::ResetStart);
        let _ = w.update(Msg::Pin(4));
        let _ = w.update(Msg::Restore);
        let previous = w.docs[0].analysis.as_deref().unwrap();
        let next = w
            .simulation
            .model(w.molecule.as_ref().unwrap(), "1H", Some(previous))
            .unwrap();
        assert!(!next.start.spins[4].pinned);
        assert_eq!(next.start.spins[4].ppm, previous.fit.system.spins[4].ppm);
        assert_eq!(next.prediction.system.couplings.len(), 4);
        let _ = w.update(Msg::RemoveCoupling(3));
        assert_eq!(
            w.simulation.model.as_ref().unwrap().start.couplings.len(),
            3
        );
        let _ = w.update(Msg::JoinSite(2));
        let merged = w.simulation.model.as_ref().unwrap();
        assert_eq!(merged.start.spins.len(), 4);
        assert_eq!(merged.start.spins[2].count, 2);
        assert_eq!(merged.prediction.atom_ids[2].len(), 3);
        assert_eq!(merged.start.couplings.len(), 1);
        let _ = w.update(Msg::ResetModel);
        assert_eq!(w.simulation.model.as_ref().unwrap().start.spins.len(), 4);
        let _ = w.update(Msg::Pin(4));
        assert!(!w.docs[0].analysis.as_ref().unwrap().fit.system.spins[4].pinned);
        assert!(w.status.contains("pending model"));
        assert_eq!(
            w.docs[0].analysis.as_ref().unwrap().fit.system.spins.len(),
            5
        );
    }

    #[test]
    fn edited_start_is_distinct_from_prior_and_measurement() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let prior = w.molecule.as_ref().unwrap().predict("1H").unwrap().system;
        for (field, value) in [
            (SimulationField::Shift(0), "1.67"),
            (SimulationField::Coupling(0), "9.5"),
            (SimulationField::Linewidth, "2.4"),
        ] {
            let _ = w.update(Msg::EditStart(field, value.into()));
        }
        let start = w.simulation.initial(prior.clone()).unwrap();
        assert_eq!(start.spins[0].ppm, 1.67);
        assert_eq!(start.couplings[0].hz, 9.5);
        assert_eq!(start.linewidth_hz, 2.4);
        assert_ne!(prior.couplings[0].hz, 9.5);
        assert!(w.docs[0].analysis.is_none());
        for value in ["0", "-1", "NaN", ""] {
            let _ = w.update(Msg::EditStart(SimulationField::Linewidth, value.into()));
            assert!(w.simulation.initial(prior.clone()).is_err());
        }
        let _ = w.update(Msg::ResetStart);
        assert!(w.simulation.edits.is_empty());
        let mut locked = prior;
        locked.spins[0].pinned = true;
        let _ = w.update(Msg::EditStart(SimulationField::Shift(0), "2.8".into()));
        assert!(w.simulation.initial(locked).is_err());
        let _ = w.update(Msg::Switch(1));
        assert!(w.simulation.edits.is_empty());
    }
}
