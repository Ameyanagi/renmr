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
