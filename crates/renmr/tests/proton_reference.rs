use renmr::{
    Axis, C, Dataset,
    process::{ProtonStandard, declared_proton_reference, proton_reference},
};

fn spectrum(solvent: &str) -> Dataset {
    let axis = Axis {
        nucleus: "1H".into(),
        frequency_mhz: 500.,
        width_hz: 5000.,
        points: 32768,
        center_ppm: 4.,
        ..Default::default()
    };
    let mut seed = 163_u32;
    let data = (0..axis.points)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            C::from(0.0002 * (seed as f64 / u32::MAX as f64 - 0.5))
        })
        .collect();
    Dataset {
        solvent: solvent.into(),
        processed: true,
        axes: vec![axis],
        data,
        ..Default::default()
    }
}

fn line(data: &mut Dataset, ppm: f64, height: f64) {
    line_with_width(data, ppm, height, 0.8)
}

fn line_with_width(data: &mut Dataset, ppm: f64, height: f64, fwhm: f64) {
    let axis = &data.axes[0];
    for (i, z) in data.data.iter_mut().enumerate() {
        let x = (axis.ppm(i) - ppm) * axis.frequency_mhz * 2. / fwhm;
        z.re += height / (1. + x * x);
    }
}

fn methyl(data: &mut Dataset, p: f64, silicon: bool) {
    line(data, p, 1.);
    for sign in [-1., 1.] {
        line(data, p - 0.0016 + sign * 59.1 / 500., 0.0053);
        if silicon {
            line(data, p + sign * 3.25 / 500., 0.024);
        }
    }
}

fn dss(p: f64) -> Dataset {
    let mut data = spectrum("D2O");
    methyl(&mut data, p, true);
    for (center, j) in [(0.620, 8.4), (2.91, 8.)] {
        for (i, h) in [1., 2., 1.].into_iter().enumerate() {
            line(&mut data, p + center + (i as f64 - 1.) * j / 500., h / 18.);
        }
    }
    for (i, h) in [1., 4., 6., 4., 1.].into_iter().enumerate() {
        line(&mut data, p + 1.75 + (i as f64 - 2.) * 8.2 / 500., h / 72.);
    }
    data
}

#[test]
fn a_declared_standard_can_locate_an_isolated_line_without_changing_the_default() {
    for (solvent, standard, other, p) in [
        ("D2O", ProtonStandard::Dss, ProtonStandard::Tms, -0.12),
        ("DMSO-d6", ProtonStandard::Tms, ProtonStandard::Dss, 0.04),
    ] {
        let mut s = spectrum(solvent);
        line(&mut s, 4.7, 2.);
        assert!(declared_proton_reference(&s, standard).is_none());
        line(&mut s, p, 0.006);
        assert!(proton_reference(&s).is_none());
        assert!(declared_proton_reference(&s, other).is_none());
        let r = declared_proton_reference(&s, standard).unwrap();
        assert!((r.offset_ppm + p).abs() < 0.0001);
        assert!(r.evidence_ppm.is_empty());
        s.assumed_tms_ppm = Some(0.);
        assert!(declared_proton_reference(&s, standard).is_none());
        s.assumed_tms_ppm = None;
        line(&mut s, -p, 0.004);
        assert!(declared_proton_reference(&s, standard).is_none());
    }
}

#[test]
fn a_standard_declaration_still_needs_a_narrow_line_above_noise() {
    for (height, width) in [(0.0008, 0.9), (0.02, 6.)] {
        let mut s = spectrum("D2O");
        line_with_width(&mut s, 0.11, height, width);
        line(&mut s, 4.7, 1.);
        assert!(declared_proton_reference(&s, ProtonStandard::Dss).is_none());
    }
}

#[test]
fn dss_uses_both_isotope_wings_and_three_distinct_groups() {
    for p in [-0.191, 0.124] {
        let mut data = dss(p);
        line(&mut data, 4.56, 7.);
        line(&mut data, 2.08, 4.);
        let candidate = proton_reference(&data).unwrap();
        assert_eq!(candidate.standard, "DSS candidate");
        assert_eq!(candidate.target_ppm, 0.);
        assert!((candidate.observed_ppm - p).abs() < 0.0001);
        assert!((candidate.offset_ppm + p).abs() < 0.0001);
        assert_eq!(candidate.evidence_ppm.len(), 5);
        for (pos, expected) in candidate.evidence_ppm[2..].iter().zip([0.62, 1.75, 2.91]) {
            assert!((pos - p - expected).abs() < 0.001);
        }
        for &center in &candidate.evidence_ppm {
            let mut missing = data.clone();
            for (i, z) in missing.data.iter_mut().enumerate() {
                if (missing.axes[0].ppm(i) - center).abs() < 0.05 {
                    z.re = 0.;
                }
            }
            assert!(proton_reference(&missing).is_none(), "{center}");
        }
    }
}

#[test]
fn water_acetyl_and_unrelated_silyl_methyl_are_insufficient() {
    let mut data = spectrum("D2O");
    line(&mut data, 4.79, 5.);
    line(&mut data, 2.05, 8.);
    assert!(proton_reference(&data).is_none());
    methyl(&mut data, -0.14, true);
    assert!(proton_reference(&data).is_none());
    let mut competing = dss(-0.14);
    line(&mut competing, 0.06, 0.6);
    assert!(proton_reference(&competing).is_none());
}

#[test]
fn organic_candidate_requires_silicon_and_independent_solvent_pattern() {
    let p = 0.031;
    let mut data = spectrum("CDCl3");
    methyl(&mut data, p, true);
    assert!(proton_reference(&data).is_none());
    line(&mut data, p + 7.265, 0.3);
    let candidate = proton_reference(&data).unwrap();
    assert_eq!(candidate.standard, "TMS candidate");
    assert!(candidate.reason.contains("silanes"));
    assert!((candidate.offset_ppm + p).abs() < 0.0001);
    assert!((candidate.evidence_ppm[4] - p - 7.265).abs() < 0.0001);
    let mut nonsilyl = spectrum("CDCl3");
    methyl(&mut nonsilyl, p, false);
    line(&mut nonsilyl, p + 7.265, 0.3);
    assert!(proton_reference(&nonsilyl).is_none());
    let mut dmso = spectrum("DMSO-d6");
    methyl(&mut dmso, p, true);
    line(&mut dmso, p + 2.50, 0.3);
    assert!(proton_reference(&dmso).is_none());
    for (i, h) in [0.1, 0.2, 0., 0.2, 0.1].into_iter().enumerate() {
        line(&mut dmso, p + 2.50 + (i as f64 - 2.) * 1.8 / 500., h);
    }
    assert!(proton_reference(&dmso).is_some());
}

#[test]
fn already_referenced_or_unsupported_axes_abstain() {
    assert!(proton_reference(&dss(0.001)).is_none());
    let mut data = dss(-0.16);
    assert!(proton_reference(&data).is_some());
    data.assumed_tms_ppm = Some(-0.16);
    assert!(proton_reference(&data).is_none());
    data.assumed_tms_ppm = None;
    data.mixed_sign = Some(true);
    assert!(proton_reference(&data).is_none());
    data.mixed_sign = None;
    data.processed = false;
    assert!(proton_reference(&data).is_none());
    data.processed = true;
    data.axes[0].nucleus = "13C".into();
    assert!(proton_reference(&data).is_none());
    data.axes[0].nucleus = "1H".into();
    data.solvent.clear();
    assert!(proton_reference(&data).is_none());
}

fn invert(mut raw: Dataset) -> Dataset {
    // Invert the FFT and first-point weighting to exercise raw processing.
    let n = raw.data.len();
    raw.data.rotate_left(n / 2);
    rustfft::FftPlanner::new()
        .plan_fft_inverse(n)
        .process(&mut raw.data);
    raw.data[0] *= 2.;
    raw.processed = false;
    raw
}

#[test]
fn deuterated_dss_requires_carbon_satellites_and_all_three_residual_bands() {
    let p = -0.146;
    let mut data = spectrum("D2O");
    for z in &mut data.data {
        z.re *= 0.3;
    }
    methyl(&mut data, p, true);
    // Broad, weak bands relative to the intense methyl singlet.
    for (ppm, h) in [(0.58, 0.00035), (1.715, 0.00060), (2.88, 0.00010)] {
        for (i, y) in data.data.iter_mut().enumerate() {
            let hz = (data.axes[0].ppm(i) - p - ppm) * 500.;
            y.re += h * (-0.5 * (hz / 1.7).powi(2)).exp();
        }
    }
    let c = proton_reference(&data).expect("supporting isotope and propyl features");
    assert!(c.reason.contains("deuterated DSS"));
    for ppm in c.evidence_ppm {
        let mut missing = data.clone();
        for (i, z) in missing.data.iter_mut().enumerate() {
            if (data.axes[0].ppm(i) - ppm).abs() < 0.02 {
                *z = C::ZERO;
            }
        }
        assert!(proton_reference(&missing).is_none(), "Missing {ppm:.4} ppm");
    }
    let corrected = renmr::process::process(
        &invert(data),
        &renmr::process::Options {
            auto_phase: false,
            baseline: false,
            zero_fill: 1,
            lb_hz: Some(0.),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(corrected.assumed_proton_standard(), Some("DSS"));
    assert!((corrected.axes[0].center_ppm - (4. - p)).abs() < 0.0002);
}

#[test]
fn automatic_dss_is_provisional_and_preserves_manual_offsets() {
    use renmr::process::{Options, process};
    let raw = invert(dss(-0.124));
    let mut opt = Options {
        auto_phase: false,
        baseline: false,
        zero_fill: 1,
        lb_hz: Some(0.),
        shift_ppm: 0.03,
        ..Default::default()
    };
    let referenced = process(&raw, &opt).unwrap();
    let center = raw.axes[0].center_ppm;
    assert_eq!(referenced.assumed_proton_standard(), Some("DSS"));
    assert_eq!(referenced.assumed_tms_ppm, Some(0.03));
    assert!((referenced.axes[0].center_ppm - center - 0.154).abs() < 1e-4);
    assert!(
        referenced
            .warnings
            .iter()
            .any(|w| w.contains("Assumed DSS"))
    );
    let again = process(&referenced, &Options::default()).unwrap();
    assert_eq!(again.axes[0].center_ppm, referenced.axes[0].center_ppm);
    opt.mixed_sign = Some(true);
    assert!(
        process(&raw, &opt)
            .unwrap()
            .assumed_proton_standard()
            .is_none()
    );
    opt.mixed_sign = None;
    opt.auto_reference = false;
    let original = process(&raw, &opt).unwrap();
    assert_eq!(original.axes[0].center_ppm, center + 0.03);
    assert!(original.assumed_proton_standard().is_none());
    assert_eq!(original.data, referenced.data);
}

#[test]
#[cfg(not(target_arch = "wasm32"))]
fn recorded_tms_with_satellites_can_correct_a_larger_offset() {
    use renmr::process::{Options, process};
    let input = renmr::open(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/bmse000503/nmr/set01/1H"),
    )
    .unwrap();
    let raw_axis = process(
        &input,
        &Options {
            auto_reference: false,
            ..Default::default()
        },
    )
    .unwrap();
    let corrected = process(&input, &Options::default()).unwrap();
    assert_eq!(corrected.assumed_proton_standard(), Some("TMS"));
    assert!((corrected.axes[0].center_ppm - raw_axis.axes[0].center_ppm + 0.0552).abs() < 0.0002);
    assert_eq!(raw_axis.data, corrected.data);
    assert!(raw_axis.assumed_proton_standard().is_none());
}

#[test]
fn weak_propyl_evidence_is_review_only() {
    use renmr::process::{Options, process};
    let p = -0.121;
    let mut data = dss(p);
    for (z, noise) in data.data.iter_mut().zip(spectrum("D2O").data) {
        z.re += 54. * noise.re;
    }
    let candidate = proton_reference(&data).unwrap();
    assert!(candidate.reason.contains("below reliable detection"));
    assert!((candidate.observed_ppm - p).abs() < 0.0002);
    let mut missing = data.clone();
    for (k, z) in missing.data.iter_mut().enumerate() {
        if (missing.axes[0].ppm(k) - p - 1.75).abs() < 0.07 {
            z.re = 0.;
        }
    }
    assert!(proton_reference(&missing).is_none());

    let data = invert(data);
    let spectrum = process(
        &data,
        &Options {
            auto_phase: false,
            baseline: false,
            zero_fill: 1,
            lb_hz: Some(0.),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(spectrum.axes[0].center_ppm, data.axes[0].center_ppm);
    assert!(spectrum.assumed_proton_standard().is_none());
    assert!(proton_reference(&spectrum).is_some());
}

#[test]
fn weak_dss_profile_slack_requires_both_isotope_projections() {
    let p = -0.121;
    let mut data = spectrum("D2O");
    for z in &mut data.data {
        z.re *= 43.;
    }
    // At this noise level one of the weak inner lines projects just
    // above the profile limit, while all eleven lines are detectable.
    line(&mut data, p, 1.);
    for (center, j, heights) in [
        (0.625, 8.5, &[0.05, 0.03, 0.05][..]),
        (1.755, 8.25, &[0.013, 0.010, 0.035, 0.019, 0.013][..]),
        (2.910, 8.0, &[0.06, 0.05, 0.06][..]),
    ] {
        for (i, &h) in heights.iter().enumerate() {
            let offset = (i as f64 - (heights.len() / 2) as f64) * j;
            line(&mut data, p + center + offset / 500., h);
        }
    }
    assert!(proton_reference(&data).is_none());
    line(&mut data, p - 0.0017 - 59.2 / 500., 0.005);
    assert!(proton_reference(&data).is_none());
    line(&mut data, p - 0.0017 + 59.2 / 500., 0.005);
    let candidate = proton_reference(&data).unwrap();
    assert!(candidate.reason.contains("below reliable detection"));
    assert!((candidate.offset_ppm + p).abs() < 0.0002);
    line(&mut data, p + 1.755 + 8.25 / 500., 0.010);
    assert!(proton_reference(&data).is_none());
}

#[test]
fn unresolved_tms_shoulders_need_both_sides_and_solvent() {
    let p = 0.056;
    let mut data = spectrum("CDCl3");
    let w = 1.4;
    line_with_width(&mut data, p, 1., w);
    for sign in [-1., 1.] {
        line_with_width(&mut data, p - 0.0017 + sign * 59.2 / 500., 0.0053, w);
    }
    line_with_width(&mut data, p - 3.25 / 500., 0.024, w);
    let mut one_sided = data.clone();
    line(&mut one_sided, p + 7.26, 0.5);
    assert!(proton_reference(&one_sided).is_none());
    line_with_width(&mut data, p + 3.25 / 500., 0.024, w);
    assert!(proton_reference(&data).is_none());
    line(&mut data, p + 7.26, 0.5);
    let maxima = renmr::process::peaks(&data, 0.01);
    assert!(
        maxima
            .iter()
            .filter(|q| ((q.ppm - p).abs() * 500. - 3.25).abs() < 0.45)
            .count()
            < 2
    );
    let candidate = proton_reference(&data).expect("two silicon shoulders");
    assert_eq!(candidate.standard, "TMS candidate");
    assert!((candidate.offset_ppm + p).abs() < 0.0001);
}

#[test]
fn an_isolated_analyte_at_a_marked_reference_has_no_independent_evidence() {
    use renmr::spin::{Spin, System, fit, simulate};

    let mut data = spectrum("D2O");
    let axis = &data.axes[0];
    let center = 0.071;
    let model = System {
        spins: vec![Spin {
            ppm: center,
            count: 2,
            copies: 1,
            sigma_ppm: 0.05,
            pinned: false,
        }],
        linewidth_hz: 1.2,
        couplings: vec![],
    };
    let ppm: Vec<_> = (0..axis.points).map(|k| axis.ppm(k)).collect();
    let y = simulate(&model, &ppm, axis.frequency_mhz).unwrap();
    let fit = fit(&model, &ppm, &y, axis.frequency_mhz).unwrap();
    data.data = y.into_iter().map(C::from).collect();
    assert!(fit.support[0] > 0.95);
    assert!(fit.reference_warning(&data).is_none());
    let declared = fit.reference_warning_at(axis, center, "DSS").unwrap();
    assert!(declared.contains("overlap DSS"));
    assert!(!declared.contains("assumed"));
    assert!(fit.reference_warning_at(axis, 0., "DSS").is_none());
    data.assumed_tms_ppm = Some(0.);
    assert!(fit.reference_warning(&data).is_none());
    data.assumed_tms_ppm = Some(center + axis.step_ppm() * 0.4);
    let warning = fit.reference_warning(&data).unwrap();
    assert!(warning.contains("DSS") && warning.contains("[1]"));
    // A resolved standard can still sit inside a singlet's FWHM several
    // samples away. Use the actual fitted width on this grid.
    let half_width = 0.5 * fit.width_hz(0) / axis.frequency_mhz;
    assert!(0.8 * half_width > axis.step_ppm());
    data.assumed_tms_ppm = Some(fit.system.spins[0].ppm + 1.2 * half_width);
    assert!(fit.reference_warning(&data).is_none());
    data.assumed_tms_ppm = Some(fit.system.spins[0].ppm + 0.8 * half_width);
    data.solvent = "CDCl3".into();
    assert!(fit.reference_warning(&data).unwrap().contains("TMS"));
}
