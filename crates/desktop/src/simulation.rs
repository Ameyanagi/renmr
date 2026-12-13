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
    SatelliteJ(usize),
    SatelliteRange(usize),
    IsotopeShift(usize),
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
    pub local: bool,
    pub satellites: Vec<spin::SatellitePair>,
    pub prediction: Prediction,
    pub start: spin::System,
}

impl Model {
    /// A structure supplies atom IDs and proton counts. User shifts identify
    /// which CH2 pairs to split. Only the listed couplings are modeled.
    pub fn from_file(bytes: &[u8]) -> Result<(String, Self)> {
        #[derive(serde::Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Input {
            structure: String,
            shifts_ppm: Vec<(String, f64)>,
            couplings_hz: Vec<(String, String, f64)>,
            width_hz: f64,
            #[serde(default)]
            satellites: Vec<spin::SatellitePair>,
        }
        let data: Input = serde_json::from_slice(bytes)
            .map_err(|e| format!("Expected a structure and starting parameters. {e}"))?;
        let molecule = renmr::structure::parse(&data.structure)?;
        let mut model = Self::predicted(&molecule, "1H")?;
        let shifts = data.shifts_ppm;
        let mut indices = HashMap::new();
        for i in 0..model.start.spins.len() {
            let id = model.prediction.atom_ids[i][0];
            let atom = molecule.atoms.iter().find(|a| a.id == id).unwrap();
            let label = format!("{}{id}", atom.element);
            if shifts.iter().any(|(s, _)| s == &format!("{label}a")) {
                model.split(i)?;
                indices.insert(format!("{label}a"), i);
                indices.insert(format!("{label}b"), model.start.spins.len() - 1);
            } else {
                indices.insert(label, i);
            }
        }
        let mut seen = std::collections::HashSet::new();
        let index = |label: &String| {
            indices.get(label).copied().ok_or_else(|| {
                format!(
                    "No site {label} in this structure. Check the atom numbers and a/b suffixes."
                )
            })
        };
        for (name, ppm) in shifts {
            let i = index(&name)?;
            if !seen.insert(i) {
                return Err(format!("Duplicate shift for {name}"));
            }
            model.start.spins[i].ppm = ppm;
        }
        if let Some((label, _)) = indices.iter().find(|(_, i)| !seen.contains(*i)) {
            return Err(format!("Missing starting shift for {label}."));
        }
        if data.width_hz <= 0. {
            return Err("Enter a positive starting width in Hz.".into());
        }
        model.start.linewidth_hz = data.width_hz;
        model.start.couplings.clear();
        model.prediction.system.couplings.clear();
        for (a, b, hz) in data.couplings_hz {
            let (i, j) = (index(&a)?, index(&b)?);
            model.add_pair(i, j)?;
            model.start.couplings.last_mut().unwrap().hz = hz;
        }
        model
            .prediction
            .warnings
            .retain(|s| s.starts_with("Split parent"));
        model.prediction.warnings.push(
            "Starting parameters supplied with the structure. Only listed J pairs included.".into(),
        );
        model.prediction.system = model.start.clone();
        model.satellites = data.satellites;
        model.local = true;
        Ok((data.structure, model))
    }

    pub fn predicted(molecule: &Molecule, nucleus: &str) -> Result<Self> {
        let prediction = molecule.predict(nucleus)?;
        Ok(Self {
            local: false,
            satellites: Vec::new(),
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
    pub fn prefers_local(&self, previous: Option<&Analysis>) -> bool {
        self.model.as_ref().map_or_else(
            || previous.is_some_and(|a| a.local_error.is_some()),
            |m| m.local,
        )
    }

    pub fn model(
        &self,
        molecule: &Molecule,
        nucleus: &str,
        previous: Option<&Analysis>,
    ) -> Result<Model> {
        let mut model = if let Some(model) = &self.model {
            model.clone()
        } else if let Some(a) = previous {
            let mut start = a.fit.system.clone();
            if a.local_error.is_some() {
                // Local refinement holds every zero J at zero. Retain the
                // user's original lock state when building the next start.
                for (j, input) in start.couplings.iter_mut().zip(&a.initial.couplings) {
                    if input.hz == 0. {
                        j.sigma_hz = input.sigma_hz;
                    }
                }
            }
            Model {
                local: a.local_error.is_some(),
                satellites: a
                    .fit
                    .satellites
                    .iter()
                    .map(|(pair, _)| pair.clone())
                    .collect(),
                prediction: a.prediction.clone(),
                start,
            }
        } else {
            Model::predicted(molecule, nucleus)?
        };
        model.start = self.initial(model.start, &mut model.satellites)?;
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
                crate::Msg::AddSatellite(parent_ppm, isolated_side) => {
                    model.local = true;
                    model.satellites.push(spin::SatellitePair {
                        parent_ppm,
                        isolated_side,
                        j_hz: 125.,
                        isotope_shift_hz: 0.,
                        refine_hz: 0.,
                        abundance: 0.0107,
                    });
                }
                crate::Msg::RemoveSatellite(i) => {
                    model.satellites.remove(i);
                }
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

    fn initial(
        &self,
        mut system: spin::System,
        satellites: &mut [spin::SatellitePair],
    ) -> Result<spin::System> {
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
                SimulationField::SatelliteJ(i) => satellites[i].j_hz = value,
                SimulationField::SatelliteRange(i) => satellites[i].refine_hz = value,
                SimulationField::IsotopeShift(i) => satellites[i].isotope_shift_hz = value,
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
    fn mapped_start_respects_atom_ids_splits_and_signed_pairs() {
        let input = r#"{"structure":"CCO","shifts_ppm":[["O3",3.0],["C2b",4.1],["C1",1.2],["C2a",3.9]],"couplings_hz":[["C2a","C2b",-11.3]],"width_hz":1.2}"#;
        let (_, m) = Model::from_file(input.as_bytes()).unwrap();
        assert_eq!(
            m.prediction.atom_ids,
            vec![vec![1], vec![2], vec![3], vec![2]]
        );
        assert_eq!(m.start.spins[3].ppm, 4.1);
        assert_eq!(m.start.spins[0].count, 3);
        assert_eq!(m.start.couplings.len(), 1);
        let j = &m.start.couplings[0];
        assert_eq!((j.a, j.b, j.hz), (1, 3, -11.3));
        for bad in [
            input.replace("C2b", "C2a"),
            input.replace("O3", "C9"),
            input.replace("C2a", "C1a"),
            input.replace("-11.3]", "-11.3],[\"C2b\",\"C2a\",1.2]"),
        ] {
            assert!(Model::from_file(bad.as_bytes()).is_err());
        }
    }

    #[test]
    fn repeated_local_start_keeps_editable_and_fixed_zeros_distinct() {
        let input = br#"{"structure":"CCO","shifts_ppm":[["C1",1.2],["C2",3.9],["O3",3.0]],"couplings_hz":[["C1","O3",0.0],["C2","O3",0.0]],"width_hz":1.2}"#;
        let (source, mut model) = Model::from_file(input).unwrap();
        model.start.couplings[1].sigma_hz = 0.;
        let ppm: Vec<_> = (0..1000).map(|i| i as f64 / 200.).collect();
        let y = spin::simulate(&model.start, &ppm, 100.).unwrap();
        let fit = spin::fit_near_with_cancel(&model.start, &ppm, &y, 100., || false).unwrap();
        let analysis = Analysis {
            fragment: None,
            local_error: Some(0.),
            lines: vec![],
            fit,
            prediction: model.prediction,
            initial: model.start,
            checks: Err(String::new()),
        };
        let molecule = renmr::structure::parse(&source).unwrap();
        let next = Draft::default()
            .model(&molecule, "1H", Some(&analysis))
            .unwrap();
        assert_eq!(analysis.fit.system.couplings[0].sigma_hz, 0.);
        assert_eq!(next.start.couplings[0].sigma_hz, 4.);
        assert_eq!(next.start.couplings[1].sigma_hz, 0.);
    }

    #[test]
    #[ignore = "requires local structure starts and their recorded proton spectrum"]
    fn recorded_structure_refinement() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/private/signed-j");
        let raw = renmr::open(&root.join("raw/spin-candidates/400mr/shimo-0570-60deg-proton.fid"))
            .unwrap();
        let s = renmr::process::process(&raw, &Default::default()).unwrap();
        let a = &s.axes[0];
        let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
        let measured: Vec<_> = s.data.iter().map(|v| v.re).collect();
        let mut errors = vec![];
        for file in ["0570-ring.json", "0570-ring-positive.json"] {
            let (_, model) = Model::from_file(&std::fs::read(root.join(file)).unwrap()).unwrap();
            let start = &model.start;
            let fit = spin::fit_near_with_cancel(start, &ppm, &measured, a.frequency_mhz, || false)
                .unwrap();
            let error =
                spin::local_relative_error(start, &ppm, &measured, &fit.residual, a.frequency_mhz)
                    .unwrap();
            let j = &fit.system.couplings[0];
            assert_eq!(
                model.prediction.atom_ids[j.a][0],
                model.prediction.atom_ids[j.b][0]
            );
            assert_eq!(j.hz.signum(), start.couplings[0].hz.signum());
            assert!((j.hz - start.couplings[0].hz).abs() > 0.01);
            eprintln!(
                "{file} J {:+.4} Hz, width {:.4} Hz, window error {:.3}%",
                j.hz,
                fit.system.linewidth_hz,
                100. * error
            );
            errors.push(error);
        }
        assert!(errors[0] < 0.27 && errors[0] < errors[1]);
    }

    #[test]
    #[ignore = "requires the two private proton spectra and ring-only starting model"]
    fn recorded_automatic_satellites_and_weak_edge() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/private/signed-j");
        let (_, model) =
            Model::from_file(&std::fs::read(root.join("0570-ring.json")).unwrap()).unwrap();
        assert!(model.satellites.is_empty());
        let start = &model.start;
        for file in [
            "shimo-0570-60deg-proton.fid",
            "inova/shimo-0559-column-toluene.fid",
        ] {
            let raw = renmr::open(&root.join("raw/spin-candidates/400mr").join(file)).unwrap();
            let s = renmr::process::process(&raw, &Default::default()).unwrap();
            let a = &s.axes[0];
            let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
            let y: Vec<_> = s.data.iter().map(|v| v.re).collect();
            let base =
                spin::fit_near_with_cancel(start, &ppm, &y, a.frequency_mhz, || false).unwrap();
            let suggestions = &base.local_review.as_ref().unwrap().suggestions;
            assert_eq!(suggestions.len(), 2);
            for parent in [2.227, 1.938] {
                assert!(
                    suggestions.iter().any(
                        |p| (p.parent_ppm - parent).abs() < 0.003 && (p.j_hz - 126.).abs() < 1.
                    )
                );
            }
            for first in 0..2 {
                let partial = spin::fit_near_with_satellites(
                    start,
                    &ppm,
                    &y,
                    a.frequency_mhz,
                    &suggestions[first..=first],
                    || false,
                )
                .unwrap();
                let next = &partial.local_review.as_ref().unwrap().suggestions;
                assert_eq!(next.len(), 1);
                assert_eq!(next[0].j_hz, suggestions[1 - first].j_hz);
                assert!((next[0].isotope_shift_hz + 0.002 * a.frequency_mhz).abs() < 1e-9);
            }
            // The table supplies explicit zeros for J_ac and J_ae.
            let mut tabulated = start.clone();
            for b in [3, 4] {
                tabulated.couplings.push(spin::Coupling {
                    a: 0,
                    b,
                    hz: 0.,
                    sigma_hz: 4.,
                });
            }
            let start = &tabulated;
            let fit = spin::fit_near_with_satellites(
                start,
                &ppm,
                &y,
                a.frequency_mhz,
                suggestions,
                || false,
            )
            .unwrap();
            let error = spin::local_relative_error(start, &ppm, &y, &fit.residual, a.frequency_mhz)
                .unwrap();
            let review = fit.local_review.as_ref().unwrap();
            assert!(review.suggestions.is_empty());
            assert!(review.extra_ppm.iter().any(|p| (p - 2.103).abs() < 0.002));
            assert_eq!(
                review.extra_ppm.iter().any(|p| (p - 2.125).abs() < 0.002),
                file.contains("0570")
            );
            if file.contains("0559") {
                assert!(
                    review
                        .overlap_ppm
                        .iter()
                        .any(|p| (p - 2.1115).abs() < 0.001)
                );
            }
            let trial = review.weak_trial.as_ref().unwrap();
            eprintln!(
                "{file} satellite residual {:.3}%, trial {trial:?}",
                error * 100.
            );
            assert_eq!((trial.a, trial.b), (0, 3));
            assert!(trial.window_error < error && (0.3..0.7).contains(&trial.fitted_hz));
        }
    }

    #[test]
    fn editing_a_satellite_preserves_the_spin_network() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let _ = w.update(Msg::AddSatellite(2.75, -1));
        let mut model = w.simulation.model.clone().unwrap();
        assert!(model.local);
        let count = model.start.spins.len();
        assert_eq!(model.satellites[0].refine_hz, 0.);
        for (field, text) in [
            (SimulationField::SatelliteJ(0), "128"),
            (SimulationField::SatelliteRange(0), "2"),
            (SimulationField::IsotopeShift(0), "-0.7"),
        ] {
            let _ = w.update(Msg::EditStart(field, text.into()));
        }
        w.simulation
            .initial(model.start, &mut model.satellites)
            .unwrap();
        let pair = &model.satellites[0];
        assert_eq!(
            (pair.j_hz, pair.refine_hz, pair.isotope_shift_hz),
            (128., 2., -0.7)
        );
        let _ = w.update(Msg::RemoveSatellite(0));
        let after = w.simulation.model.as_ref().unwrap();
        assert!(after.satellites.is_empty());
        assert_eq!(after.start.spins.len(), count);
    }

    #[test]
    #[ignore = "requires private parent lines and satellite models"]
    fn recorded_satellite_comparison() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/private/signed-j");
        let raw = renmr::open(&root.join("raw/spin-candidates/400mr/shimo-0570-60deg-proton.fid"))
            .unwrap();
        let s = renmr::process::process(&raw, &Default::default()).unwrap();
        let a = &s.axes[0];
        let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
        let measured: Vec<_> = s.data.iter().map(|v| v.re).collect();
        let mut errors = Vec::new();
        for file in [
            "0570-ring-satellites.json",
            "0570-ring-positive-satellites.json",
        ] {
            let (_, model) = Model::from_file(&std::fs::read(root.join(file)).unwrap()).unwrap();
            let fit = spin::fit_near_with_satellites(
                &model.start,
                &ppm,
                &measured,
                a.frequency_mhz,
                &model.satellites,
                || false,
            )
            .unwrap();
            let error = spin::local_relative_error(
                &model.start,
                &ppm,
                &measured,
                &fit.residual,
                a.frequency_mhz,
            )
            .unwrap();
            assert_eq!(fit.satellites.len(), 2);
            assert!(fit.satellites.iter().all(|(_, j)| (j - 126.).abs() < 0.5));
            eprintln!(
                "{file} J {:.4} Hz, residual {:.3}%",
                fit.system.couplings[0].hz,
                100. * error
            );
            errors.push(error);
        }
        assert!(errors[0] < 0.22 && errors[0] < errors[1]);
    }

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
            fragment: None,
            local_error: None,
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
        let start = w.simulation.initial(prior.clone(), &mut []).unwrap();
        assert_eq!(start.spins[0].ppm, 1.67);
        assert_eq!(start.couplings[0].hz, 9.5);
        assert_eq!(start.linewidth_hz, 2.4);
        assert_ne!(prior.couplings[0].hz, 9.5);
        assert!(w.docs[0].analysis.is_none());
        for value in ["0", "-1", "NaN", ""] {
            let _ = w.update(Msg::EditStart(SimulationField::Linewidth, value.into()));
            assert!(w.simulation.initial(prior.clone(), &mut []).is_err());
        }
        let _ = w.update(Msg::ResetStart);
        assert!(w.simulation.edits.is_empty());
        let mut locked = prior;
        locked.spins[0].pinned = true;
        let _ = w.update(Msg::EditStart(SimulationField::Shift(0), "2.8".into()));
        assert!(w.simulation.initial(locked, &mut []).is_err());
        let _ = w.update(Msg::Switch(1));
        assert!(w.simulation.edits.is_empty());
    }
}
