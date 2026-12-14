//! Raw integrals stay additive. Chord comparisons are signed, local diagnostics.
use renmr::{
    Axis, C, Dataset,
    process::{integral_diagnostics, integral_review, integrate, signal_at_cut},
};

fn trace(f: impl Fn(f64) -> f64) -> Dataset {
    let axis = Axis {
        points: 101,
        frequency_mhz: 400.,
        width_hz: 404.,
        center_ppm: 0.495,
        ..Default::default()
    };
    let data = (0..axis.points).map(|i| C::from(f(axis.ppm(i)))).collect();
    Dataset {
        axes: vec![axis],
        data,
        processed: true,
        ..Default::default()
    }
}

#[test]
fn clipped_and_fractional_endpoints_preserve_sign_and_interpolate_the_line() {
    let ramp = trace(|x| 4. * x - 1.);
    let check = integral_review(&ramp, 0.037, 0.984).unwrap();
    assert!((check.heights[0] - 2.936).abs() < 1e-12);
    assert!((check.heights[1] + 0.852).abs() < 1e-12);
    assert!((check.area - 1.042 * 0.947).abs() < 1e-12);
    assert!(check.above_line.abs() < 1e-12);
    assert_eq!(check.area, integrate(&ramp, 0.984, 0.037));
    let check = integral_review(&ramp, -2., 2.).unwrap();
    assert!((check.area - 1.).abs() < 1e-12);
    assert!(check.above_line.abs() < 1e-12);
    assert!(integral_review(&ramp, -3., -1.).is_none());
    assert!(integral_review(&ramp, f64::NAN, 0.1).is_none());
    assert!(!signal_at_cut(&ramp, 0.95, 0.444, 0.15, 0.00001));
}

#[test]
fn signed_area_and_split_diagnostics_are_independent_of_a_sloping_baseline() {
    for direction in [-1., 1.] {
        let sample = trace(|x| 3. + x + direction * (1. - 10. * (x - 0.5).abs()).max(0.));
        let check = integral_review(&sample, 1., 0.).unwrap();
        assert_eq!(check.sign_changed(), direction < 0.);
        assert!((check.above_line - direction * 0.1).abs() < 1e-12);
        assert!((check.area - 3.5 - direction * 0.1).abs() < 1e-12);
        let cut = 0.4975;
        assert!(signal_at_cut(&sample, 1., cut, 0., 0.02));
        assert!(!signal_at_cut(&sample, 0., cut, 1., 0.2));
        assert!(!signal_at_cut(&sample, 1., 0.1, 0., 0.02));
        let left = integral_review(&sample, 0., cut).unwrap();
        let right = integral_review(&sample, cut, 1.).unwrap();
        assert!((left.area + right.area - check.area).abs() < 1e-12);
        assert!((left.above_line + right.above_line - check.above_line).abs() > 0.4);
    }
}

#[test]
fn a_weaker_neighbor_still_matters_when_the_edge_cuts_its_peak() {
    let sample = trace(|x| {
        (1. - 15. * (x - 0.25).abs()).max(0.) + 0.06 * (1. - 16. * (x - 0.72).abs()).max(0.)
    });
    assert!(signal_at_cut(&sample, 0., 0.72, 1., 0.005));
    assert!(!signal_at_cut(&sample, 0., 0.5, 1., 0.005));
    assert!(!signal_at_cut(&sample, 0.72, 0.72, 1., 0.005));
    assert!(!signal_at_cut(&sample, 0., 1.001, 1., 0.005));
}

#[test]
fn flank_is_high_from_either_side_but_valley_is_clear() {
    for sign in [-1., 1.] {
        let sample = trace(|x| {
            let line = |p: f64| (1. - 10. * (x - p).abs()).max(0.);
            sign * (line(0.39) + line(0.61))
        });
        let cut = 0.477; // 13% of maximum at a fractional sample
        assert!(signal_at_cut(&sample, 0., cut, 1., 0.01));
        assert!(!signal_at_cut(&sample, 0., 0.5, 1., 0.01));
        for (a, b, expected) in [
            (0., cut, [true, false]),
            (1., cut, [false, true]),
            (0.5, 1., [false, false]),
        ] {
            let check = integral_diagnostics(&sample, a, b, 0.01).unwrap();
            assert_eq!(check.high_edges, expected);
            assert_eq!(check.review.area, integrate(&sample, a, b));
        }
    }
}

#[test]
fn endpoint_sensitivity_is_distinct_from_high_edges_and_random_sign_changes() {
    for sign in [-1., 1.] {
        let sample = trace(|x| 0.03 + sign * (1. - 10. * (x - 0.5).abs()).max(0.));
        let check = integral_diagnostics(&sample, 0., 1., 0.005).unwrap();
        assert!(check.baseline_sensitive);
        assert!(!check.review.sign_changed());
        assert_eq!(check.high_edges, [false; 2]);
    }
    let sample = trace(|x| 0.001 + 0.003 * (std::f64::consts::TAU * x).cos());
    for (noise, sensitive) in [(0.001, false), (0.0001, true)] {
        let check = integral_diagnostics(&sample, 1., 0., noise).unwrap();
        assert!(check.review.sign_changed());
        assert_eq!(check.baseline_sensitive, sensitive);
    }
}
