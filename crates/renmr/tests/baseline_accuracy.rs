//! Area recovery tests with independently known signed signal and drift.
use renmr::{
    Axis, C, Dataset,
    process::{BaselineMethod, Options, process},
};
use std::f64::consts::{PI, TAU};

fn imported() -> (Dataset, Vec<C>) {
    let points = 32768;
    let mut input = Dataset {
        processed: true,
        mixed_sign: Some(true),
        axes: vec![Axis {
            nucleus: "13C".into(),
            points,
            width_hz: 24000.,
            frequency_mhz: 125.,
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut truth = vec![];
    for i in 0..points {
        let x = i as f64 / points as f64;
        let mut z = C::ZERO;
        for (center, width, height) in [
            (0.16, 0.003, 0.7),
            (0.33, 0.0001, 1.),
            (0.53, 0.004, -0.6),
            (0.69, 0.002, 0.4),
            (0.89, 0.003, -0.3),
        ] {
            z += height / C::new(1., (x - center) / width);
        }
        truth.push(z);
        z.re += 0.05 * (10. * x).sin() + 0.13 * (x - 0.65).powi(2) - 0.015;
        input.data.push(z);
    }
    (input, truth)
}

fn ratio(data: &Dataset, truth: &[C], center: f64, radius: f64) -> f64 {
    let start = ((center - radius) * truth.len() as f64) as usize;
    let end = ((center + radius) * truth.len() as f64) as usize;
    data.data[start..end].iter().map(|z| z.re).sum::<f64>()
        / truth[start..end].iter().map(|z| z.re).sum::<f64>()
}

#[test]
fn signed_broad_and_narrow_areas_survive_curved_drift() {
    let (input, truth) = imported();
    let options = Options {
        reprocess_1d: true,
        auto_phase: false,
        ..Default::default()
    };
    let corrected = process(&input, &options).unwrap();
    for (center, radius) in [
        (0.16, 0.024),
        (0.33, 0.003),
        (0.53, 0.032),
        (0.69, 0.016),
        (0.89, 0.024),
    ] {
        let r = ratio(&corrected, &truth, center, radius);
        assert!((r - 1.).abs() < 0.015, "{center}: {r}");
    }
    assert!(
        input
            .data
            .iter()
            .zip(corrected.data)
            .all(|(before, after)| before.im == after.im)
    );
}

#[test]
fn explicit_methods_anchor_count_and_disabled_processing_are_preserved() {
    let (input, _) = imported();
    let mut real = input.clone();
    for z in &mut real.data {
        z.im = 0.;
    }
    let settings = Options {
        auto_phase: false,
        reprocess_1d: true,
        ..Default::default()
    };
    for method in [BaselineMethod::Asls, BaselineMethod::Arpls] {
        let opt = Options {
            baseline_method: method,
            ..settings.clone()
        };
        let complex = process(&input, &opt).unwrap();
        let real_only = process(&real, &opt).unwrap();
        assert!(
            complex
                .data
                .iter()
                .zip(real_only.data)
                .all(|(a, b)| a.re == b.re)
        );
    }
    let coarse = process(
        &input,
        &Options {
            baseline_anchors: 12,
            ..settings.clone()
        },
    )
    .unwrap();
    let fine = process(
        &input,
        &Options {
            baseline_anchors: 96,
            ..settings.clone()
        },
    )
    .unwrap();
    assert_ne!(coarse.data, fine.data);
    assert_eq!(
        process(
            &input,
            &Options {
                baseline: false,
                ..settings
            }
        )
        .unwrap()
        .data,
        input.data
    );
}

#[test]
fn short_carbon_fid_keeps_its_areas_after_removing_receiver_transient() {
    let n = 4096;
    let sw = 26000.;
    let mut clean = Dataset {
        axes: vec![Axis {
            nucleus: "13C".into(),
            points: n,
            width_hz: sw,
            frequency_mhz: 125.,
            ..Default::default()
        }],
        ..Default::default()
    };
    let frequencies = [-0.3467, -0.2187, -0.0934, 0.0642, 0.1945, 0.3551];
    for i in 0..n {
        let t = i as f64;
        clean.data.push(
            frequencies
                .iter()
                .enumerate()
                .map(|(k, x)| {
                    let d = PI * (0.7 + 0.15 * k as f64) / sw;
                    C::from_polar(0.5 * d * (-d * t).exp(), TAU * x * t)
                })
                .sum(),
        );
    }
    let mut raw = clean.clone();
    for (i, z) in raw.data.iter_mut().enumerate() {
        let t = i as f64;
        *z += C::from_polar(0.018 * (-t / 4.).exp(), 0.5 * t + 0.25);
    }
    let opt = Options {
        auto_phase: false,
        ..Default::default()
    };
    let s = process(&raw, &opt).unwrap();
    let truth = process(
        &clean,
        &Options {
            baseline: false,
            ..opt
        },
    )
    .unwrap();
    let error = frequencies
        .iter()
        .map(|&x| (ratio(&s, &truth.data, x + 0.5, 24. / sw) - 1.).abs())
        .sum::<f64>()
        / frequencies.len() as f64;
    assert!(error < 0.04, "mean absolute area error {error}");
}

#[test]
fn protected_broad_peaks_do_not_mask_a_short_receiver_transient() {
    let n = 16384;
    let sw = 6000.;
    let peaks = [
        (9.14, 28., 0.38),
        (7.62, 43., 0.85),
        (6.02, 17., 0.70),
        (4.51, 25., 0.25),
        (2.57, 32., 1.00),
        (0.92, 48., 0.55),
    ];
    let mut clean = Dataset {
        axes: vec![Axis {
            nucleus: "1H".into(),
            points: n,
            width_hz: sw,
            frequency_mhz: 500.,
            center_ppm: 5.,
            ..Default::default()
        }],
        ..Default::default()
    };
    for i in 0..n {
        let t = i as f64;
        clean.data.push(
            peaks
                .iter()
                .map(|&(ppm, width, amp)| {
                    let decay = PI * width / sw;
                    C::from_polar(
                        amp * decay * (-decay * t).exp(),
                        TAU * (5. - ppm) * 500. * t / sw,
                    )
                })
                .sum(),
        );
    }
    let mut raw = clean.clone();
    for (i, z) in raw.data.iter_mut().enumerate() {
        let t = i as f64;
        *z += C::from_polar(0.034 * (-t / 4.).exp(), 0.24 * t - 0.73);
    }
    let truth = process(
        &clean,
        &Options {
            auto_phase: false,
            baseline: false,
            ..Default::default()
        },
    )
    .unwrap();
    let corrected = process(&raw, &Options::default()).unwrap();
    for (ppm, width, _) in peaks {
        let center = 0.5 + (5. - ppm) * 500. / sw;
        let r = ratio(&corrected, &truth.data, center, 4. * width / sw);
        assert!((r - 1.).abs() < 0.04, "{ppm} ppm area ratio {r}");
    }
}

#[test]
fn areas_of_broad_pairs_survive_when_both_signs_are_present() {
    let points = 32768;
    let mut input = Dataset {
        processed: true,
        mixed_sign: Some(true),
        axes: vec![Axis {
            nucleus: "13C".into(),
            points,
            width_hz: 24000.,
            frequency_mhz: 125.,
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut truth = Vec::with_capacity(points);
    let groups = [
        (0.14, 0.003, 1.),
        (0.31, 0.0018, -0.8),
        (0.47, 0.0023, 0.4),
        (0.68, 0.0027, -0.6),
        (0.88, 0.0039, 0.5),
    ];
    for i in 0..points {
        let x = i as f64 / points as f64;
        let mut z = C::ZERO;
        for (center, width, height) in groups {
            let u = (x - center) / width;
            z += height / C::new(1., u + 1.2);
            z += 0.65 * height / C::new(1., (u - 1.2) / 0.9);
        }
        truth.push(z);
        // A broad background from an oscillating receiver transient.
        z += 0.12 / C::new(1., (x - 0.44) / 0.045);
        input.data.push(z);
    }
    let corrected = process(
        &input,
        &Options {
            reprocess_1d: true,
            auto_phase: false,
            ..Default::default()
        },
    )
    .unwrap();
    for (center, width, _) in groups {
        let q = ratio(&corrected, &truth, center, 8. * width);
        assert!((q - 1.).abs() < 0.02, "{center} ratio {q}");
    }
}
