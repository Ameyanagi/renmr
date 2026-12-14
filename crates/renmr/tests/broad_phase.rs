//! Weak, broad, phase-coherent lines against a full-acquisition noise floor.
use renmr::{
    Axis, C, Dataset,
    process::{self, Options, process_with_phase},
};
use std::f64::consts::{PI, TAU};

fn weak(nucleus: &str, phases: &[f64]) -> Dataset {
    let points = 32768;
    let width_hz = 64000.;
    let delay = 25.725_f64;
    let mut state = 10131_u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 11) as f64 + 0.5) / 9007199254740992.
    };
    let mut data = vec![C::ZERO; points];
    for (i, z) in data.iter_mut().enumerate().skip(delay.round() as usize) {
        let t = i as f64 - delay;
        *z = C::from_polar((-2. * random().ln()).sqrt(), TAU * random());
        for (j, phase) in phases.iter().enumerate() {
            let f = 0.01725 + 0.0041 * j as f64;
            *z += C::from_polar(
                (-PI * 22. * t / width_hz).exp(),
                TAU * f * t - phase.to_radians(),
            );
        }
        *z = z.conj();
    }
    Dataset {
        data,
        axes: vec![Axis {
            points,
            width_hz,
            delay,
            conjugate: true,
            nucleus: nucleus.into(),
            frequency_mhz: 162.,
            ..Default::default()
        }],
        ..Default::default()
    }
}
#[test]
fn early_signal_supports_only_a_constant_and_preserves_the_display_window() {
    for nucleus in ["31P", "19F"] {
        let raw = weak(nucleus, &[-82., -82., -82.]);
        let (s, estimates) = process::process_with_estimates(&raw, &Options::default()).unwrap();
        let phase = estimates.direct;
        assert!(
            estimates
                .review_broadening_hz
                .is_some_and(|v| v > process::default_broadening(&raw))
        );
        let [a, b] = phase.unwrap();
        assert!((a + 82.).abs() < 10. && b == 0., "{phase:?}");
        assert!(
            process::quality(&s)
                .unwrap()
                .issues
                .iter()
                .any(|w| w.contains("broad lines") && w.contains("restore"))
        );
        let (manual, estimate) = process_with_phase(
            &raw,
            &Options {
                auto_phase: false,
                phase0: a,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(estimate, None);
        for (x, y) in manual.data.iter().zip(&s.data) {
            assert!((x - y).norm() < 1e-7);
        }
        let (review, estimate) = process_with_phase(
            &raw,
            &Options {
                lb_hz: Some(8.),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(phase, estimate);
        assert_ne!(s.data, review.data);
    }
}
#[test]
fn no_broad_rescue_for_noise_insufficient_support_or_conflicting_phase() {
    for phases in [
        &[][..],
        &[-82.],
        &[-82., 98.],
        &[-82., -22., -82.],
        &[-82., 98., -82.],
    ] {
        let raw = weak("31P", phases);
        let (s, p) = process_with_phase(&raw, &Options::default()).unwrap();
        assert_eq!(p, None, "{phases:?} {:?}", s.warnings);
    }
    for (nucleus, signed) in [("31P", true), ("1H", false)] {
        let raw = weak(nucleus, &[-82., -82., -82.]);
        let (_, p) = process_with_phase(
            &raw,
            &Options {
                mixed_sign: Some(signed),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(p, None);
    }
}
