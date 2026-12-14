use renmr::{
    Axis, C, Dataset,
    process::{integrate, local_line_area, peaks_in_range},
};

fn trace(sign: f64, gamma: f64, other: f64) -> Dataset {
    let points = 160;
    let axis = Axis {
        points,
        width_hz: 160.,
        frequency_mhz: 500.,
        ..Default::default()
    };
    let data = (0..points)
        .map(|i| {
            let x = i as f64 - 80.;
            let line = 1. / (1. + ((x - 0.21) / gamma).powi(2));
            let neighbour = other / (1. + ((x - 11.) / 3.).powi(2));
            C::new(sign * (line + 0.33 + 0.002 * x + neighbour), 0.)
        })
        .collect();
    Dataset {
        axes: vec![axis],
        data,
        processed: true,
        ..Default::default()
    }
}

#[test]
fn finite_component_only_on_signed_sloping_background() {
    for sign in [-1., 1.] {
        let s = trace(sign, 3., 0.);
        let peaks = peaks_in_range(&s, 0.06, -0.055, sign * 0.1);
        let raw = integrate(&s, -0.055, 0.06);
        let estimate = local_line_area(&s, &peaks, -0.055, 0.06, 0.01).unwrap();
        let expected =
            sign * 3. / 500. * (((27.5_f64 - 0.21) / 3.).atan() + ((30. + 0.21_f64) / 3.).atan());
        assert!((estimate.area - expected).abs() < 1e-6);
        assert!((estimate.slope + sign).abs() < 1e-5);
        assert!((estimate.height - sign).abs() < 1e-5);
        assert!((estimate.background - sign * (0.33 + 0.002 * 0.21)).abs() < 1e-5);
        assert!((estimate.fwhm_ppm - 6. / 500.).abs() < 1e-6);
        assert_eq!(integrate(&s, -0.055, 0.06), raw);
        assert!((raw - expected).abs() > expected.abs());
    }
}

#[test]
fn withhold_for_blends_clips_or_unsupported_peaks() {
    let region = |s: &Dataset| peaks_in_range(s, 0.06, -0.055, 0.1);
    let blend = trace(1., 3., 0.5);
    let peaks = region(&blend);
    assert_eq!(peaks.len(), 2);
    assert!(local_line_area(&blend, &peaks, 0.06, -0.055, 0.01).is_none());
    assert!(local_line_area(&blend, &peaks[..1], 0.06, -0.055, 0.01).is_none());
    let spike = trace(1., 0.8, 0.);
    assert!(local_line_area(&spike, &region(&spike), 0.06, -0.055, 0.01).is_none());
    let s = trace(1., 3., 0.);
    let peaks = region(&s);
    for (high, low, sd) in [
        (0.06, -0.01, 0.01),
        (0.2, -0.055, 0.01),
        (0.06, -0.055, 0.11),
        (0.06, -0.055, 0.),
        (0.06, -0.055, f64::NAN),
    ] {
        assert!(local_line_area(&s, &peaks, high, low, sd).is_none());
    }
    assert!(local_line_area(&s, &[], 0.06, -0.055, 0.01).is_none());
}

#[test]
fn refuse_when_a_gaussian_explains_the_feature() {
    let mut s = trace(1., 3., 0.);
    for (i, v) in s.data.iter_mut().enumerate() {
        let t = (i as f64 - 80.2) / 3.;
        v.re = 0.4 + (-std::f64::consts::LN_2 * t * t).exp();
    }
    let peaks = peaks_in_range(&s, 0.06, -0.055, 0.1);
    assert_eq!(peaks.len(), 1);
    assert!(local_line_area(&s, &peaks, 0.06, -0.055, 0.045).is_none());
}

#[test]
fn an_apparent_area_cannot_separate_coincident_lines() {
    let mut s = trace(1., 3., 0.);
    for (i, v) in s.data.iter_mut().enumerate() {
        v.re += 0.5 / (1. + ((i as f64 - 80.21) / 3.).powi(2));
    }
    let peaks = peaks_in_range(&s, 0.06, -0.055, 0.1);
    let a = local_line_area(&s, &peaks, 0.06, -0.055, 0.01).unwrap();
    let single = 3. / 500. * (((27.5_f64 - 0.21) / 3.).atan() + ((30. + 0.21_f64) / 3.).atan());
    for area in [a.area, a.inner_area, a.curved_area] {
        assert!((area / single - 1.5).abs() < 0.0001);
    }
}
