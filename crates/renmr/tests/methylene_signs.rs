//! Post-fit sign review. The simulated system is never passed to assignment.
use renmr::{
    spin::{self, Fit, MethyleneReview, ProtonAssignment},
    structure,
};
const SMILES: &str = "CC(COC)OC(=O)C";
const FIELD: f64 = 400.;

fn spectrum(js: [f64; 4]) -> (Vec<f64>, Vec<f64>) {
    phased(js, 0.)
}
fn phased(js: [f64; 4], degrees: f64) -> (Vec<f64>, Vec<f64>) {
    let mut model = structure::parse(SMILES).unwrap().predict("1H").unwrap();
    let mut truth = model.system.clone();
    model.split_proton_pair(2, &mut truth).unwrap();
    for (spin, ppm) in truth
        .spins
        .iter_mut()
        .zip([1.2254, 5.0387, 3.4567, 3.3682, 2.0322, 3.5138])
    {
        spin.ppm = ppm;
    }
    for (edge, j) in truth.couplings.iter_mut().zip(js) {
        edge.hz = j
    }
    truth.linewidth_hz = 1.5;
    let ppm: Vec<_> = (0..=32000).map(|i| 8. - i as f64 / 4000.).collect();
    let mut y = spin::simulate(&truth, &ppm, FIELD).unwrap();
    if degrees != 0. {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let lines = spin::lines(&truth, FIELD).unwrap();
        for (&p, v) in ppm.iter().zip(&mut y) {
            let dispersion = lines
                .iter()
                .map(|line| {
                    let x = (p - line.ppm) * FIELD;
                    line.intensity * x / (std::f64::consts::PI * (x * x + 0.75 * 0.75))
                })
                .sum::<f64>();
            *v = cos * *v + sin * dispersion;
        }
    }
    let mut seed = 73129_u32;
    for yi in &mut y {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        *yi += 0.002 * (seed as f64 / u32::MAX as f64 - 0.5);
    }
    (ppm, y)
}
fn assign((ppm, y): (Vec<f64>, Vec<f64>)) -> Fit {
    let molecule = structure::parse(SMILES).unwrap();
    let ProtonAssignment::Whole { fit, .. } =
        spin::assign_protons(&molecule, &ppm, &y, FIELD, || false).unwrap()
    else {
        panic!()
    };
    fit
}
fn sign_warning(fit: &Fit) -> bool {
    fit.warnings
        .iter()
        .any(|w| w.contains("different relative J sign"))
}

#[test]
fn global_reversal_does_not_change_absorption() {
    let js = [6.3, -3.8, 6.8, -11.1];
    let (_, plus) = spectrum(js);
    let (_, minus) = spectrum(js.map(|j| -j));
    assert!(plus.iter().zip(minus).all(|(y, z)| (y - z).abs() < 1e-8));
}
#[test]
fn check_relative_signs_without_replacing_the_fit() {
    for (j, expected) in [(3.8, false), (-3.8, true)] {
        let fit = assign(spectrum([6.3, j, 6.8, -11.1]));
        assert!(
            matches!(
                fit.methylene,
                Some(MethyleneReview::Split {
                    local_residual: false,
                    sensitive_to_singlet: false,
                    ..
                })
            ),
            "{:?}",
            fit.warnings
        );
        assert_eq!(sign_warning(&fit), expected, "{:?}", fit.warnings);
        assert!(fit.system.couplings[1].hz > 0. && fit.system.couplings[3].hz < 0.);
    }
}
#[test]
fn extra_peak_is_not_sign_evidence() {
    let (ppm, mut y) = spectrum([6.3, 3.8, 6.8, -11.1]);
    for (&p, v) in ppm.iter().zip(&mut y) {
        *v += 0.06 / (1. + ((p - 3.50) * FIELD / 0.75).powi(2));
    }
    let fit = assign((ppm, y));
    assert!(!sign_warning(&fit));
}

#[test]
fn unrelated_intensity_error_blocks_inference_about_relative_signs() {
    let (ppm, mut y) = spectrum([6.3, -3.8, 6.8, -11.1]);
    // The prominent acetyl singlet is outside the two coupling regions.
    for (&p, v) in ppm.iter().zip(&mut y) {
        if (p - 2.0322).abs() < 0.04 {
            *v *= 0.95;
        }
    }
    let fit = assign((ppm, y));
    assert!(
        matches!(
            fit.methylene,
            Some(MethyleneReview::Split {
                relative_signs: spin::RelativeSigns::PoorProfiles,
                ..
            })
        ),
        "{:?}",
        fit.methylene
    );
    assert!(!sign_warning(&fit));
}

#[test]
fn phase_is_a_diagnostic_nuisance_and_does_not_replace_the_fit() {
    for (degrees, j, expected) in [
        (2., 3.8, spin::RelativeSigns::NoPreference),
        (-2., -3.8, spin::RelativeSigns::Sensitive),
    ] {
        let (ppm, y) = phased([6.3, j, 6.8, -11.1], degrees);
        let fit = assign((ppm, y.clone()));
        let Some(MethyleneReview::Split {
            relative_signs,
            diagnostic_dispersion_deg: Some(estimate),
            ..
        }) = fit.methylene
        else {
            panic!("Expected split")
        };
        assert!((degrees - estimate).abs() < 0.25, "{degrees} vs {estimate}");
        assert_eq!(relative_signs, expected, "{:?}", fit.warnings);
        assert!(fit.warnings.iter().any(|w| w.contains("common dispersion")));
        assert!(fit.system.couplings[1].hz > 0.);
        assert!(
            fit.simulated
                .iter()
                .zip(&fit.residual)
                .zip(y)
                .all(|((&m, &r), v)| (m + r - v).abs() < 1e-12)
        );
    }
}

#[test]
fn alternate_magnitudes_are_separate_from_the_assumed_sign_fit() {
    for js in [[6.3, -3.8, 6.8, -11.1], [6.3, 3.8, -6.8, -11.1]] {
        let fit = assign(spectrum(js));
        assert!(sign_warning(&fit));
        let trial = fit.methylene_alternative.expect("agreeing sign trials");
        let [assumed, alternative] = trial.profile_rms;
        assert!(alternative > 0. && alternative <= 1.5);
        assert!(1.5 * alternative.powi(2) < assumed.powi(2));
        assert!(trial.max_spread_hz <= 0.25 * fit.system.linewidth_hz);
        assert!(fit.system.couplings[1].hz >= 0. && fit.system.couplings[2].hz >= 0.);
        assert!(fit.system.couplings[3].hz < 0.);
        for (&value, expected) in trial.magnitude_hz.iter().zip(js) {
            assert!((value - expected.abs()).abs() < 0.2, "{trial:?}");
        }
    }
}

#[test]
fn no_alternative_for_nominal_or_coarsely_sampled_data() {
    let nominal = assign(spectrum([6.3, 3.8, 6.8, -11.1]));
    assert!(nominal.methylene_alternative.is_none());
    let (ppm, y) = spectrum([6.3, -3.8, 6.8, -11.1]);
    let coarse = assign((
        ppm.into_iter().step_by(8).collect(),
        y.into_iter().step_by(8).collect(),
    ));
    assert!(coarse.methylene_alternative.is_none());
}
