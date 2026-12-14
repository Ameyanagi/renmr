//! One observed nuclear environment coupled to explicitly enabled partner groups.
use super::*;
use renmr::{
    spin::heteronuclear::{self, Evidence},
    structure::heteronuclear::{Model, model_window},
};
use std::ops::Range;

#[derive(Debug, Clone, Default)]
pub struct Coupled {
    pub excluded: Vec<&'static str>,
    pub result: Option<Arc<Splitting>>,
}

#[derive(Debug)]
pub struct Splitting {
    pub model: Model,
    pub fit: heteronuclear::Fit,
    pub groups: Vec<usize>,
    pub window: Range<usize>,
    pub x: [f64; 2],
    // Padded once to index with the original axis. Only shown when the
    // entire viewport lies inside the fitted interval.
    traces: [Vec<f64>; 2],
}

impl Splitting {
    pub fn label(&self) -> &'static str {
        match self.fit.evidence {
            Evidence::Resolved => "Splitting resolved",
            Evidence::Unresolved if self.fit.poor_window => "Poor window fit",
            Evidence::Unresolved => "Splitting uncertain",
            Evidence::NoSignal => "No supported signal",
        }
    }

    pub fn visible(&self, d: &Document) -> bool {
        let range = d.visible_samples();
        self.window.start <= range.start && self.window.end >= range.end
    }

    pub fn traces(&self, d: &Document) -> Option<(&Vec<f64>, &Vec<f64>)> {
        (self.visible(d) && self.fit.evidence != Evidence::NoSignal)
            .then_some((&self.traces[0], &self.traces[1]))
    }

    pub fn run(d: &Document, model: Model) -> Result<Self> {
        let window = d.visible_samples();
        let s = &d.spectrum;
        let axis = &s.axes[0];
        if model.requires_window && window.len() == axis.points {
            return Err(
                "Zoom to the isolated hydride multiplet, including both edges and some baseline."
                    .into(),
            );
        }
        let groups: Vec<usize> = (0..model.passive.len())
            .filter(|&i| !d.coupled.excluded.contains(&model.passive_nuclei[i]))
            .collect();
        if groups.is_empty() {
            return Err("All modeled partners are decoupled. No splitting to fit.".into());
        }
        let partners: Vec<_> = groups.iter().map(|&i| model.passive[i].clone()).collect();
        let ppm: Vec<_> = window.clone().map(|i| axis.ppm(i)).collect();
        let data: Vec<_> = s.data[window.clone()].iter().map(|z| z.re).collect();
        let fit = heteronuclear::fit(
            &model.active,
            &partners,
            &ppm,
            &data,
            axis.frequency_mhz,
            model.passive_sigma_hz,
        )?;
        let traces = [&fit.simulated, &fit.residual].map(|values| {
            let mut full = vec![0.; axis.points];
            full[window.clone()].copy_from_slice(values);
            full
        });
        Ok(Self {
            model,
            fit,
            window,
            x: d.view.x,
            traces,
            groups,
        })
    }
}

impl Document {
    pub fn visible_samples(&self) -> Range<usize> {
        let n = self.spectrum.axes[0].points;
        let [a, b] = self.view.x.map(|v| v * (n - 1) as f64);
        a.floor() as usize..(b.ceil() as usize + 1).min(n)
    }

    pub fn coupling_channel(&self) -> bool {
        self.spectrum.axes.len() == 1
            && matches!(self.spectrum.axes[0].nucleus.as_str(), "31P" | "19F")
    }
    pub fn has_hydride(&self, m: &structure::Molecule) -> bool {
        self.spectrum.axes.len() == 1
            && self.spectrum.axes[0].nucleus == "1H"
            && m.atoms.iter().any(|a| a.element == "P")
            && m.atoms.iter().enumerate().any(|(i, a)| {
                structure::is_metal(&a.element)
                    && (a.hydrogens > 0
                        || m.bonds.iter().any(|b| {
                            (b.a == i && m.atoms[b.b].element == "H")
                                || (b.b == i && m.atoms[b.a].element == "H")
                        }))
            })
    }
    pub fn coupling_model(&self, m: &structure::Molecule) -> Result<Model> {
        let axis = &self.spectrum.axes[0];
        let samples = self.visible_samples();
        if self.spectrum.axes.len() != 1 || samples.len() < 32 {
            return Err("Include at least 32 measured samples in a 1D window.".into());
        }
        model_window(
            m,
            &axis.nucleus,
            [axis.ppm(samples.start), axis.ppm(samples.end - 1)],
            samples.len(),
            axis.frequency_mhz,
        )
    }
}

impl Workspace {
    pub(super) fn fit_splitting(&mut self) -> Task<Msg> {
        let Some(m) = self.molecule.as_ref() else {
            self.status = "Enter a structure first.".into();
            return Task::none();
        };
        let d = &self.docs[self.active];
        if self.busy.is_some() || !(d.coupling_channel() || d.has_hydride(m)) {
            return Task::none();
        }
        self.sheet = Sheet::Couplings;
        self.sheet_hidden = false;
        self.closed = false;
        self.tab = Tab::Structure;
        self.cache.clear();
        match d.coupling_model(m) {
            Err(e) => {
                self.status = e;
                Task::none()
            }
            Ok(model) => {
                let d = d.clone();
                self.run("Fitting visible splitting", move |_| {
                    Ok(Work::Coupled(Arc::new(Splitting::run(&d, model)?)))
                })
            }
        }
    }
}

impl Splitting {
    pub fn write_report(&self, out: &mut String, d: &Document) {
        use std::fmt::Write;
        let s = &d.spectrum;
        let axis = &s.axes[0];
        let fit = &self.fit;
        let model = &self.model;
        writeln!(
            out,
            "\nCoupled window · {} · {:.6} to {:.6} ppm · {} samples",
            axis.nucleus,
            axis.ppm(self.window.start),
            axis.ppm(self.window.end - 1),
            self.window.len()
        )
        .unwrap();
        writeln!(
            out,
            "{} · one modeled environment · drawing IDs {:?} · {} observed spin(s)",
            self.label(),
            model.active_ids,
            model.active.spins[0].count
        )
        .unwrap();
        out.push_str("Structure and selected range supply the topology and center bounds. All |J| start at zero. Alternatives include no splitting.\n");
        if fit.poor_window {
            writeln!(out,"Window residual {:.3}% of detrended L2 norm. Center, width and coupling estimates withheld.",100.*fit.relative_error).unwrap();
        } else if fit.evidence != Evidence::NoSignal {
            writeln!(
                out,
                "Center {:.6} ppm   FWHM {:.4} Hz   Window residual {:.3}% of detrended L2 norm",
                fit.system.spins[0].ppm,
                fit.system.linewidth_hz,
                100. * fit.relative_error
            )
            .unwrap();
        }
        for (i, n) in model.passive_nuclei.iter().enumerate() {
            write!(
                out,
                "{} × {} · model IDs {:?}   ",
                n, model.passive[i].count, model.passive_ids[i]
            )
            .unwrap();
            match self.groups.iter().position(|&g| g == i) {
                None => out.push_str("excluded as decoupled\n"),
                Some(_) if fit.poor_window => out.push_str("withheld for window mismatch\n"),
                Some(j) => {
                    let hz = fit.passive[j].couplings[0].1.abs();
                    if hz == 0. || fit.evidence == Evidence::NoSignal {
                        out.push_str("no resolved splitting\n");
                    } else {
                        write!(out, "candidate |J| {hz:.4} Hz").unwrap();
                        if let Some(sd) = fit.passive_sd_hz[j][0] {
                            writeln!(out, "   conditional local SE {sd:.4} Hz").unwrap();
                        } else {
                            out.push_str("   unresolved\n");
                        }
                    }
                }
            }
        }
        out.push_str("Magnitudes are conditional on the selected partners. Verify decoupling independently. The 1D fit cannot establish partner identity or absolute signs. Local SE excludes model and processing uncertainty.\n");
        for w in fit.warnings.iter().chain(&model.warnings) {
            writeln!(out, "- {w}").unwrap();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use renmr::{Axis, C};

    #[test]
    fn the_coupled_window_and_decoupling_choice_follow_the_acquisition() {
        let raw = Arc::new(Dataset {
            processed: true,
            axes: vec![Axis {
                nucleus: "19F".into(),
                frequency_mhz: 375.,
                points: 2048,
                width_hz: 2048.,
                center_ppm: -75.,
                ..Default::default()
            }],
            data: (0..2048)
                .map(|i| {
                    let h = i as f64 - 1024.;
                    let doublet: f64 = [-313., 313.]
                        .iter()
                        .map(|offset| 1. / (1. + ((h - offset) / 2.).powi(2)))
                        .sum();
                    C::new(doublet, 0.)
                })
                .collect(),
            ..Default::default()
        });
        let settings = Document::defaults(&raw);
        let input = || Document::new("Fluorine".into(), raw.clone(), settings.clone()).unwrap();
        let mut w = Workspace {
            docs: vec![input(), input()],
            ..Default::default()
        };
        w.select(0);
        w.set_structure("[P-](F)(F)(F)(F)(F)F".into());
        let d = &mut w.docs[0];
        d.view.x = [0.2, 0.8];
        let model = d.coupling_model(w.molecule.as_ref().unwrap()).unwrap();
        let fit = Arc::new(Splitting::run(d, model).unwrap());
        assert_eq!(fit.fit.evidence, Evidence::Resolved);
        assert!((fit.fit.passive[0].couplings[0].1.abs() - 626.).abs() < 0.01);
        let _ = w.update(Msg::Finished(w.job, Ok(Work::Coupled(fit.clone()))));
        assert_eq!(w.sheet, Sheet::Couplings);
        w.docs[0].view.x = [0., 1.];
        assert!(fit.traces(&w.docs[0]).is_none());
        let _ = w.update(Msg::FittedWindow);
        let d = &w.docs[0];
        assert!(fit.traces(d).is_some());
        let csv = String::from_utf8(crate::export::encode(d, false, "", None).1).unwrap();
        let mut rows = csv.lines();
        assert_eq!(
            rows.next(),
            Some("ppm,measured,window_fit,window_residual,window_baseline")
        );
        for (i, line) in rows.enumerate() {
            let columns: Vec<_> = line.split(',').collect();
            assert_eq!(columns.len(), 5);
            if fit.window.contains(&i) {
                let v: Vec<f64> = columns.iter().map(|x| x.parse().unwrap()).collect();
                assert!((v[1] - v[2] - v[3]).abs() < 1e-9);
            } else {
                assert_eq!(&columns[2..], &["", "", ""]);
            }
        }
        let _ = w.update(Msg::Partner("31P"));
        assert!(w.docs[0].coupled.result.is_none());
        assert!(Splitting::run(&w.docs[0], fit.model.clone()).is_err());
        let _ = w.update(Msg::Restore);
        assert!(w.docs[0].coupled.result.is_some());
        assert!(w.docs[0].coupled.excluded.is_empty());
        let _ = w.update(Msg::Partner("31P"));
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(input()), false)),
        ));
        assert_eq!(w.docs[0].coupled.excluded, ["31P"]);
        assert!(w.docs[1].coupled.excluded.is_empty());
    }
}
