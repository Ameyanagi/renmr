//! Independent complex decays on a wide fluorine sweep.
use renmr::{
    Axis, C, Dataset,
    process::{Options, process_with_phase},
};
use std::f64::consts::{PI, TAU};

const SITES: [f64; 3] = [0.1043, 0.1574, 0.1767];
fn acquisition(slope: f64, polarities: [f64; 3]) -> Dataset {
    let points = 32768;
    let width_hz = 95000.;
    let delay = 32.42_f64;
    let mut data = vec![C::ZERO; points];
    for (i, &x) in SITES.iter().enumerate() {
        // Splittings in Hz. Equal doublets superpose in the middle pattern.
        let (j, k) = [(19.7, 7.4), (18.3, 18.3), (20.6, 16.9)][i];
        for gap in [j + k, j - k, -j + k, -j - k] {
            let f = x + 0.5 * gap / width_hz;
            let phase = (73. + slope * f).to_radians();
            for (p, z) in data.iter_mut().enumerate().skip(delay.round() as usize) {
                let t = p as f64 - delay;
                *z += C::from_polar(
                    polarities[i] * (-PI * 4. * t / width_hz).exp(),
                    phase - TAU * f * t,
                );
            }
        }
    }
    Dataset {
        data,
        axes: vec![Axis {
            points,
            width_hz,
            frequency_mhz: 376.,
            nucleus: "19F".into(),
            delay,
            conjugate: true,
            ..Default::default()
        }],
        ..Default::default()
    }
}

#[test]
fn three_separated_fluorine_multiplets_constrain_a_steep_ramp() {
    for slope in [-1380., 1380.] {
        let raw = acquisition(slope, [1., 0.5, 1.]);
        for lb_hz in [None, Some(1.5)] {
            let (s, p) = process_with_phase(
                &raw,
                &Options {
                    lb_hz,
                    ..Default::default()
                },
            )
            .unwrap();
            let [a, b] = p.unwrap();
            for x in SITES {
                let err = (a - 73. + (b - slope) * x + 180.).rem_euclid(360.) - 180.;
                assert!(err.abs() < 4., "{a} / {b}, {x} error {err}°");
            }
            assert!(s.warnings.iter().any(|w| w.contains("separated ¹⁹F")));
        }
    }
}

#[test]
fn do_not_extrapolate_from_a_pair_or_change_signed_or_manual_phase() {
    for (signs, signed, auto) in [
        ([1., 0., 1.], false, true),
        ([1., -0.5, 1.], false, true),
        ([1., 0.5, 1.], true, true),
        ([1., 0.5, 1.], false, false),
    ] {
        let raw = acquisition(-1380., signs);
        let (s, p) = process_with_phase(
            &raw,
            &Options {
                mixed_sign: Some(signed),
                auto_phase: auto,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(!s.warnings.iter().any(|w| w.contains("separated ¹⁹F")));
        if !auto {
            assert_eq!(p, None);
        }
    }
}
