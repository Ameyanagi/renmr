use renmr::{Axis, C, Dataset, spin::review_isolated_lines};

fn trace(lines: &[(f64, f64, f64)]) -> Dataset {
    let axis = Axis {
        nucleus: "1H".into(),
        points: 32768,
        frequency_mhz: 400.,
        width_hz: 3200.,
        center_ppm: 3.,
        ..Default::default()
    };
    let data = (0..axis.points)
        .map(|i| {
            let ppm = axis.ppm(i);
            let value = lines
                .iter()
                .map(|(position, height, width)| {
                    height / (1. + (800. * (ppm - position) / width).powi(2))
                })
                .sum();
            C::new(value, 0.)
        })
        .collect();
    Dataset {
        processed: true,
        axes: vec![axis],
        data,
        ..Default::default()
    }
}

#[test]
fn isolated_line_has_its_own_scale_and_leaves_the_input_intact() {
    let data = trace(&[(1., 0.6, 1.), (4.125, 1., 0.8)]);
    let model: Vec<_> = trace(&[(1., 0.6, 1.)]).data.iter().map(|z| z.re).collect();
    let original = data.data.clone();
    let saved = model.clone();
    let fit = review_isolated_lines(&data, &model).unwrap();
    assert_eq!(fit.lines.len(), 1);
    let line = &fit.lines[0];
    assert!((line.ppm - 4.125).abs() < 1e-5);
    assert!((line.area - 0.4 * std::f64::consts::PI).abs() < 0.001);
    assert!(line.shoulder.is_none());
    assert!(fit.relative_error < 0.002);
    assert!(
        data.data
            .iter()
            .zip(fit.simulated)
            .zip(fit.residual)
            .all(|((v, s), r)| (v.re - s - r).abs() < 1e-12)
    );
    assert_eq!(data.data, original);
    assert_eq!(model, saved);
}

#[test]
fn never_independently_fits_a_wing_or_a_resolved_doublet() {
    let data = trace(&[
        (1., 1., 1.),
        (1.02, 1., 1.),
        (4., 1., 1.),
        (5., 1., 1.),
        (5.01, -0.3, 1.),
    ]);
    let model: Vec<_> = trace(&[(4., 0.4, 1.)]).data.iter().map(|z| z.re).collect();
    let fit = review_isolated_lines(&data, &model).unwrap();
    assert!(fit.lines.is_empty(), "{:?}", fit.lines);
    assert_eq!(fit.simulated, model);
}

#[test]
fn asymmetry_needs_two_other_lines_with_matching_response() {
    let mut lines = Vec::new();
    for (i, position) in [4.123, 2.087, 1.113].into_iter().enumerate() {
        lines.push((position, 1., 0.55));
        lines.push((position + 0.50 / 400., 0.42, 0.55));
        let data = trace(&lines);
        let fit = review_isolated_lines(&data, &vec![0.; data.data.len()]).unwrap();
        if i < 2 {
            assert!(fit.lines.iter().all(|r| r.shoulder.is_none()));
        } else {
            assert_eq!(fit.lines.len(), 3, "{:?}", fit.lines);
            for line in &fit.lines {
                let shoulder = line.shoulder.unwrap();
                assert!((shoulder.displacement_hz - 0.5).abs() < 0.01);
                assert!((shoulder.height_ratio - 0.42).abs() < 0.01);
                assert!(
                    shoulder
                        .anchors_ppm
                        .iter()
                        .all(|c| (line.ppm - c).abs() > 0.1)
                );
            }
            assert!(fit.relative_error < 0.01);
        }
    }
}

#[test]
fn rejects_missing_or_inapplicable_data() {
    let mut data = trace(&[(1., 1., 0.8)]);
    let blank = vec![0.; data.data.len()];
    assert!(review_isolated_lines(&data, &[]).is_err());
    data.mixed_sign = Some(true);
    assert!(review_isolated_lines(&data, &blank).is_err());
    data.mixed_sign = None;
    data.axes[0].nucleus = "13C".into();
    assert!(review_isolated_lines(&data, &blank).is_err());
    data.axes[0].nucleus = "1H".into();
    data.data[1].re = f64::NAN;
    assert!(review_isolated_lines(&data, &blank).is_err());
}
