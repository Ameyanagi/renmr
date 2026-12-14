use renmr::{Axis, C, Dataset, process::proton_reference};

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
    let axis = &data.axes[0];
    for (i, z) in data.data.iter_mut().enumerate() {
        let x = (axis.ppm(i) - ppm) * axis.frequency_mhz / 0.4;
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
