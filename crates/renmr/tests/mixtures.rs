//! CI subset of the reproducible challenge, plus identifiability controls.
#[path = "../examples/challenge/source.rs"]
mod source;
use renmr::spin::{self, Evidence, System};

fn grid() -> Vec<f64> {
    (0..8192).map(|i| 8.5 - i as f64 / 1024.).collect()
}

#[test]
fn library_screen_and_recovery() {
    let ppm = grid();
    let references = source::references();
    for mode in 0..source::CASES.len() {
        let (truth, measured) = source::generate(12345, mode).unwrap();
        let fit = spin::fit_mixture(&references, &ppm, &measured, truth.field, 0.1).unwrap();
        assert_eq!(fit.components.len(), references.len());
        assert!(fit.relative_error.is_finite());
        for ((m, y), r) in measured.iter().zip(&fit.simulated).zip(&fit.residual) {
            assert!((m - y - r).abs() < 1e-12);
        }
        for (i, &model) in fit.simulated.iter().enumerate() {
            let sum = fit.baseline[i]
                + fit
                    .components
                    .iter()
                    .filter_map(|c| c.trace.as_ref())
                    .map(|v| v[i])
                    .sum::<f64>();
            assert!((model - sum).abs() < 1e-10);
        }
        if let Some((x, _, _)) = truth.unknown {
            assert!((fit.unexplained_ppm.unwrap() - x).abs() * truth.field < 1.);
        }
        if [13, 15].contains(&mode) {
            // Complete numerical recovery is not required for deliberate damage.
            assert!(!fit.warnings.is_empty());
            continue;
        }
        if mode == 14 {
            assert!(fit.unexplained_ppm.is_some());
            assert!(fit.components.iter().all(|c| c.scale.is_none()));
            continue;
        }
        if mode >= 16 {
            continue;
        }
        for (i, c) in fit.components.iter().enumerate() {
            let label = format!("{} / {}", truth.scenario, source::NAMES[i]);
            let scale = truth.scales[i];
            if scale == 0. {
                assert_eq!(c.evidence, Evidence::BelowThreshold, "{label}");
            } else {
                assert_eq!(c.evidence, Evidence::Detected, "{label}");
                assert!((c.scale.unwrap() / scale - 1.).abs() < 0.10, "{label}");
                assert!(
                    (c.shift_ppm - truth.offsets[i]).abs() * truth.field < 0.30,
                    "{label}"
                );
                assert!(
                    (c.linewidth_hz / truth.widths[i] - 1.).abs() < 0.15,
                    "{label}"
                );
            }
        }
    }
}

#[test]
fn duplicate_library_patterns_cannot_determine_individual_amounts() {
    let library = source::references();
    let ppm = grid();
    let (_, measured) = source::generate(888, 0).unwrap();
    let candidates = [library[0].clone(), library[0].clone(), library[3].clone()];
    let fit = spin::fit_mixture(&candidates, &ppm, &measured, 60., 0.1).unwrap();
    assert!(fit.relative_error < 0.01);
    assert_eq!(fit.components[2].evidence, Evidence::BelowThreshold);
    for c in &fit.components[..2] {
        assert_eq!(c.evidence, Evidence::Ambiguous);
        assert!(c.scale.is_none())
    }
}

#[test]
fn reversing_axis_and_candidate_order_preserves_the_answer() {
    let (truth, mut measured) = source::generate(12345, 9 + source::CASES.len() * 2).unwrap();
    let mut ppm = grid();
    let mut refs = source::references();
    let fit = spin::fit_mixture(&refs, &ppm, &measured, truth.field, 0.1).unwrap();
    refs.reverse();
    ppm.reverse();
    measured.reverse();
    let other = spin::fit_mixture(&refs, &ppm, &measured, truth.field, 0.1).unwrap();
    for (a, b) in fit.components.iter().zip(other.components.iter().rev()) {
        assert!(
            (a.scale.unwrap() - b.scale.unwrap()).abs() < 1e-5,
            "{a:?} vs {b:?}"
        );
        assert!((a.shift_ppm - b.shift_ppm).abs() < 1e-6)
    }
}

#[test]
fn empty_trace_negative_bounds_invalid_models_and_nonfinite_inputs() {
    let ppm = grid();
    let mut y = vec![0.; ppm.len()];
    let lib = source::references();
    let fit = |models: &[System], y: &[f64], max| spin::fit_mixture(models, &ppm, y, 400., max);
    let empty = fit(&lib, &y, 0.).unwrap();
    assert_eq!(empty.relative_error, 0.);
    assert!(empty.components.iter().all(|p| p.scale.is_none()));
    assert!(fit(&[], &y, 0.1).is_err());
    assert!(fit(&lib, &y, -0.1).is_err());
    assert!(fit(&lib, &y, 10.).is_err());
    assert!(fit(&lib, &y[1..], 0.).is_err());
    y[45] = f64::NAN;
    assert!(fit(&lib, &y, 0.1).is_err());
}

#[test]
fn local_spin_library_applies_the_supplied_shift_bound_and_signed_j() {
    use renmr::{Axis, C, Dataset};
    let model = source::references().pop().unwrap();
    let y = spin::simulate(&model, &grid(), 400.).unwrap();
    let mut d = Dataset {
        axes: vec![Axis {
            points: y.len(),
            width_hz: 3200.,
            center_ppm: 4.5,
            frequency_mhz: 400.,
            nucleus: "1H".into(),
            ..Default::default()
        }],
        data: y.into_iter().map(|v| C::new(v, 0.)).collect(),
        processed: true,
        ..Default::default()
    };
    let mut reference = serde_json::json!({"max_shift_ppm":0.0,"library":[{
        "name":"ABX", "sites":[[2.916,1],[2.930,1],[3.094,1]],
        "J":model.couplings.iter().map(|j|(j.a,j.b,j.hz)).collect::<Vec<_>>(),
        "width":model.linewidth_hz
    }]});
    let run = |v: &serde_json::Value, d: &Dataset| spin::fit_library(v.to_string().as_bytes(), d);
    let result = run(&reference, &d).unwrap();
    assert_eq!(result.names, ["ABX"]);
    assert_eq!(result.site_labels[0], ["1", "2", "3"]);
    reference["library"][0]["labels"] = serde_json::json!(["Ha", "Hb", "Hx"]);
    let labeled = run(&reference, &d).unwrap();
    assert_eq!(labeled.site_labels[0], ["Ha", "Hb", "Hx"]);
    assert_eq!(labeled.fit.simulated, result.fit.simulated);
    for (actual, expected) in labeled.systems[0].couplings.iter().zip(&model.couplings) {
        assert_eq!(actual.hz, expected.hz);
    }
    for invalid in [
        serde_json::json!(["Ha"]),
        serde_json::json!(["Ha", "Ha", "Hx"]),
    ] {
        reference["library"][0]["labels"] = invalid;
        assert!(run(&reference, &d).is_err());
    }
    reference["library"][0]
        .as_object_mut()
        .unwrap()
        .remove("labels");
    assert!(result.fit.relative_error < 1e-6);
    assert_eq!(result.fit.components[0].shift_ppm, 0.);
    d.processed = false;
    assert!(run(&reference, &d).is_err());
    d.processed = true;
    reference["library"][0]["J"][0][0] = 10.into();
    assert!(run(&reference, &d).is_err());
}

#[test]
fn misaligned_strong_lines_do_not_establish_a_weak_pattern() {
    let ppm = grid();
    let site = |ppm| spin::Spin {
        ppm,
        count: 1,
        sigma_ppm: 0.,
        pinned: false,
        copies: 1,
    };
    let pair = |offset_hz: f64| System {
        spins: vec![site(2. - offset_hz / 400.), site(3. + offset_hz / 400.)],
        couplings: Vec::new(),
        linewidth_hz: 1.4,
    };
    let mut weak = pair(1.);
    weak.spins.push(site(4.));
    let library = [pair(0.), weak];

    // The strong lines drift apart. Their shoulders alone could support
    // two lines of the weak reference, but its isolated line is absent.
    let mut y = spin::simulate(&pair(0.05), &ppm, 400.).unwrap();
    let fit = spin::fit_mixture(&library, &ppm, &y, 400., 0.).unwrap();
    assert_eq!(fit.components[0].evidence, Evidence::Detected);
    assert_eq!(fit.components[1].evidence, Evidence::BelowThreshold);
    assert!(fit.components[1].trace.is_none());
    assert!(fit.relative_error > 0.);

    // An actual trace impurity supplies independent evidence at 4 ppm.
    for (sample, line) in y
        .iter_mut()
        .zip(spin::simulate(&library[1], &ppm, 400.).unwrap())
    {
        *sample += 0.01 * line;
    }
    let fit = spin::fit_mixture(&library, &ppm, &y, 400., 0.).unwrap();
    assert_eq!(fit.components[1].evidence, Evidence::Detected);
}

#[test]
fn common_phase_and_drift_preserve_the_original_samples_and_library() {
    use renmr::{Axis, C, Dataset, worker};
    let models = source::references();
    let (truth, y) = source::generate(930178401, 33).unwrap();
    let spectrum = Dataset {
        axes: vec![Axis {
            points: y.len(),
            width_hz: 8. * truth.field,
            center_ppm: 4.5,
            frequency_mhz: truth.field,
            nucleus: "1H".into(),
            ..Default::default()
        }],
        data: y.iter().map(|&v| C::new(v, 0.)).collect(),
        processed: true,
        ..Default::default()
    };
    let library = models
        .iter()
        .zip(source::NAMES)
        .map(|(s, name)| {
            serde_json::json!({
                "name":name,
                "sites":s.spins.iter().map(|v|(v.ppm,v.count)).collect::<Vec<_>>(),
                "J":s.couplings.iter().map(|j|(j.a,j.b,j.hz)).collect::<Vec<_>>(),
                "width":s.linewidth_hz
            })
        })
        .collect::<Vec<_>>();
    let original = serde_json::json!({"max_shift_ppm":0.10,"library":library});
    let rigid = spin::fit_library(original.to_string().as_bytes(), &spectrum).unwrap();
    assert!(!rigid.refine_profiles && rigid.fit.refinement.is_none());
    let request = worker::encode_job(&worker::Job::FitMixture {
        library: rigid.reference_json(true).unwrap(),
        spectrum: worker::DatasetWire::from_dataset(&spectrum),
    })
    .unwrap();
    let worker::JobResult::FitMixture(test) =
        worker::decode_result(&worker::execute_frame(&request)).unwrap()
    else {
        panic!("expected a library fit")
    };
    assert!(test.refine_profiles);
    let fit = &test.fit;
    let refinement = fit.refinement.as_ref().unwrap();
    assert!(refinement.adjusted);
    assert!((refinement.phase_deg - truth.phase_deg).abs() < 0.5);
    assert!((refinement.rigid_relative_error - rigid.fit.relative_error).abs() < 1e-8);
    assert!(fit.relative_error < 0.08 && fit.relative_error < 0.5 * rigid.fit.relative_error);
    for (i, c) in fit.components.iter().enumerate() {
        assert_eq!(c.evidence == Evidence::Detected, truth.scales[i] > 0.);
        assert_eq!(refinement.systems[i].is_some(), c.scale.is_some());
        if let Some(s) = &refinement.systems[i] {
            let shift = s
                .spins
                .iter()
                .zip(&models[i].spins)
                .map(|(b, a)| b.ppm - a.ppm)
                .sum::<f64>()
                / s.spins.len() as f64;
            assert!((shift - c.shift_ppm).abs() < 1e-9 && shift.abs() <= test.max_shift_ppm);
            assert!((s.linewidth_hz - c.linewidth_hz).abs() < 1e-8);
            assert!((c.scale.unwrap() / truth.scales[i] - 1.).abs() < 0.10);
        }
    }
    for (k, &v) in y.iter().enumerate() {
        let sum = fit.baseline[k]
            + fit
                .components
                .iter()
                .filter_map(|c| c.trace.as_ref())
                .map(|s| s[k])
                .sum::<f64>();
        assert!((sum - fit.simulated[k]).abs() < 1e-9);
        assert!((v - fit.residual[k] - fit.simulated[k]).abs() < 1e-9);
    }
    let restored =
        spin::fit_library(test.reference_json(false).unwrap().as_slice(), &spectrum).unwrap();
    assert_eq!(restored.names, rigid.names);
    assert_eq!(restored.site_labels, rigid.site_labels);
    assert_eq!(restored.fit.simulated, rigid.fit.simulated);
}

#[test]
fn independent_patterns_must_agree_on_phase_in_either_axis_direction() {
    // Two narrow, isolated reference lines with independently imposed rotations.
    let library = [2.6, 6.1].map(|ppm| System {
        spins: vec![spin::Spin {
            ppm,
            count: 1,
            sigma_ppm: 0.02,
            pinned: false,
            copies: 1,
        }],
        couplings: vec![],
        linewidth_hz: 1.6,
    });
    let ppm = grid();
    for (phase_a, phase_b, accept) in [
        (18., 18., true),
        (-15., -15., true),
        (18., -18., false),
        (18., 0., false),
        (0., 0., false),
    ] {
        let y = ppm
            .iter()
            .map(|x| {
                let mut y = 0.;
                for (m, p) in library.iter().zip([phase_a, phase_b]) {
                    let (s, c) = (p * std::f64::consts::PI / 180.).sin_cos();
                    let t = (x - m.spins[0].ppm) * 800. / m.linewidth_hz;
                    y += (c + t * s) / (1. + t * t);
                }
                y
            })
            .collect::<Vec<_>>();
        let mut axis = ppm.clone();
        let mut data = y;
        for _ in 0..2 {
            let fit = spin::fit_mixture_with_drift(&library, &axis, &data, 400., 0.).unwrap();
            assert_eq!(
                fit.refinement.is_some(),
                accept,
                "phases {phase_a}, {phase_b}"
            );
            if let Some(r) = fit.refinement {
                assert!((r.phase_deg - phase_a).abs() < 0.5);
                for (m, g) in r.systems.iter().zip(&library) {
                    assert_eq!(m.as_ref().unwrap().spins[0].ppm, g.spins[0].ppm);
                }
            } else {
                let fixed = spin::fit_mixture(&library, &axis, &data, 400., 0.).unwrap();
                assert_eq!(fixed.simulated, fit.simulated);
            }
            data.reverse();
            axis.reverse();
        }
    }
}
