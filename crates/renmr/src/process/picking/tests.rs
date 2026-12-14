use super::*;
use crate::{Axis, C, process};
use std::f64::consts::TAU;

fn spectrum(lines: &[(f64, f64, f64)], noise: f64, mut seed: u32) -> Dataset {
    let points = 8192;
    let mut uniform = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (seed as f64 + 0.5) / 4294967296.
    };
    let data = (0..points)
        .map(|i| {
            let signal = lines
                .iter()
                .map(|&(center, height, width)| {
                    height / (1. + ((i as f64 - center) * 2. / width).powi(2))
                })
                .sum::<f64>();
            let z = (-2. * uniform().ln()).sqrt() * (TAU * uniform()).cos();
            C::new(signal + noise * z, 0.)
        })
        .collect();
    Dataset {
        axes: vec![Axis {
            points,
            width_hz: 1024.,
            frequency_mhz: 400.,
            ..Default::default()
        }],
        data,
        processed: true,
        ..Default::default()
    }
}

#[test]
fn manual_range_uses_refined_apex_and_outside_neighbors() {
    let mut d = spectrum(&[], 0., 1);
    for (i, height) in [
        (99, 2.),
        (100, 5.),
        (101, 4.),
        (109, -7.),
        (117, 1.),
        (119, 2.),
        (120, 2.),
    ] {
        d.data[i].re = height;
    }
    let axis = &d.axes[0];
    let apex = axis.ppm(100) - 0.25 * axis.step_ppm();
    let p = peaks_in_range(&d, apex, apex, 5.1);
    assert_eq!(p.len(), 1);
    assert_eq!(p[0].height, 5.125);
    assert!((p[0].ppm - apex).abs() < 1e-12);
    let (lo, hi) = (axis.ppm(121), axis.ppm(98));
    let indices = |d: &Dataset, a, b, h| {
        peaks_in_range(d, a, b, h)
            .iter()
            .map(|p| p.index)
            .collect::<Vec<_>>()
    };
    assert_eq!(indices(&d, lo, hi, 0.), [100, 117]);
    assert_eq!(indices(&d, hi, lo, -7.), [109]);
    assert!(indices(&d, lo, hi, -7.1).is_empty());
    assert!(indices(&d, hi, axis.ppm(100), 0.).is_empty());
    d.mixed_sign = Some(true);
    assert_eq!(indices(&d, hi, lo, 0.), [109, 100, 117]);
    assert_eq!(indices(&d, hi, lo, 1.1), [100]);
}

#[test]
fn weak_resolved_lines_survive_a_noisy_broad_peak_and_edited_polarity() {
    let mut d = spectrum(
        &[(1200., 1., 120.), (2500.25, 0.008, 6.), (5000., -0.5, 4.)],
        0.0005,
        31,
    );
    d.experiment = "DEPT135".into();
    let peaks = auto_peaks(&d);
    assert_eq!(peaks.len(), 3, "{peaks:?}");
    for (p, expected) in peaks.iter().zip([1200, 5000, 2500]) {
        assert!(p.index.abs_diff(expected) <= 2);
    }
    assert!(peaks[1].height < 0.);
    d.mixed_sign = Some(false);
    assert_eq!(auto_peaks(&d).len(), 2);
    assert_eq!(
        process::peaks(&d, 0.025)
            .iter()
            .filter(|p| p.index > 2000)
            .count(),
        0
    );
}

#[test]
fn reject_noise_only_and_keep_resolved_doublets() {
    for seed in 0..16 {
        let d = spectrum(&[], 1., seed);
        assert!(auto_peaks(&d).is_empty());
    }
    let d = spectrum(
        &[
            (1000., 1., 10.),
            (1004., 1., 10.),
            (4000., 1., 10.),
            (4014., 1., 10.),
        ],
        0.003,
        2,
    );
    let p = auto_peaks(&d);
    assert_eq!(p.len(), 3, "{p:?}");
    for i in [1002, 4000, 4014] {
        assert!(p.iter().any(|p| p.index.abs_diff(i) <= 1));
    }
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn automatic_picks_retain_minor_bruker_lines_and_reject_termination_ripples() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures");
    for file in [
        "bmse000944/nmr/set01/1H/fid",
        "bmse000944/nmr/set01/1H/pdata/1/1r",
    ] {
        let raw = crate::open(&root.join(file)).unwrap();
        let data = process::process(&raw, &Default::default()).unwrap();
        let p = auto_peaks(&data);
        for ppm in [
            1.275, 1.290, 1.304, 1.960, 2.280, 3.457, 4.187, 4.201, 4.216, 4.230, 4.982, 12.115,
        ] {
            assert!(
                p.iter().any(|v| (v.ppm - ppm).abs() < 0.003),
                "{file} {ppm}"
            );
        }
        assert_eq!(
            p.iter().filter(|v| (v.ppm - 2.280).abs() < 0.012).count(),
            1
        );
    }
    let raw = crate::open(&root.join("subtraction/01 Sample")).unwrap();
    let data = process::process(&raw, &Default::default()).unwrap();
    assert_eq!(auto_peaks(&data).len(), 3);
}

#[test]
fn slow_baseline_wander_is_not_a_resolved_line() {
    let mut d = spectrum(&[], 0., 0);
    for (i, z) in d.data.iter_mut().enumerate() {
        z.re = (TAU * i as f64 / 8192.).sin();
    }
    assert!(auto_peaks(&d).is_empty());
}

#[test]
fn reviewing_both_signs_preserves_automatic_polarity_and_raw_apex_indices() {
    let mut d = spectrum(
        &[(800., 1., 4.), (3000., -0.8, 4.), (5000., 0.0006, 4.)],
        0.,
        0,
    );
    for signed in [false, true] {
        d.mixed_sign = Some(signed);
        let (auto, resolved) = PeakDetection::with_manual_review(&d);
        assert_eq!(resolved, [800, 3000]);
        let previous = detect_peaks(&d);
        assert_eq!(auto.threshold, previous.threshold);
        let indices = |v: &[Peak]| v.iter().map(|p| p.index).collect::<Vec<_>>();
        assert_eq!(indices(&auto.peaks), indices(&previous.peaks));
        assert_eq!(auto.peaks.len(), if signed { 2 } else { 1 });
    }
}
