//! Independent first-order lines. Their positions and areas come from the
//! input patterns alone, without using the quantum simulator or a drawing.
use renmr::{
    Axis, C, Dataset,
    spin::{infer_protons, simulate_voigt},
};

fn spectrum(mhz: f64, width: f64, patterns: &[(f64, f64, f64, usize)]) -> Dataset {
    let axis = Axis {
        points: 16384,
        nucleus: "1H".into(),
        frequency_mhz: mhz,
        center_ppm: 2.,
        width_hz: 6. * mhz,
        ..Default::default()
    };
    let mut data = vec![C::ZERO; axis.points];
    for &(ppm, area, spacing, count) in patterns {
        let weights: &[f64] = match count {
            1 => &[1.],
            2 => &[0.5, 0.5],
            3 => &[0.25, 0.5, 0.25],
            4 => &[0.125, 0.375, 0.375, 0.125],
            5 => &[1. / 16., 4. / 16., 6. / 16., 4. / 16., 1. / 16.],
            6 => &[1. / 32., 5. / 32., 10. / 32., 10. / 32., 5. / 32., 1. / 32.],
            7 => &[
                1. / 64.,
                6. / 64.,
                15. / 64.,
                20. / 64.,
                15. / 64.,
                6. / 64.,
                1. / 64.,
            ],
            _ => unreachable!(),
        };
        for (j, &weight) in weights.iter().enumerate() {
            let center = (j as f64 - (count - 1) as f64 / 2.) * spacing;
            for (k, z) in data.iter_mut().enumerate() {
                let d = (axis.ppm(k) - ppm) * mhz - center;
                let half = width / 2.;
                z.re += area * weight * half / (std::f64::consts::PI * (d * d + half * half));
            }
        }
    }
    Dataset {
        processed: true,
        axes: vec![axis],
        data,
        ..Default::default()
    }
}

#[test]
fn reciprocal_patterns_determine_relative_counts_at_different_fields() {
    for (mhz, m, n) in [
        (300., 1, 1),
        (500., 2, 1),
        (700., 3, 1),
        (400., 3, 2),
        (500., 4, 1),
        (500., 5, 1),
        (500., 6, 1),
    ] {
        let trace = spectrum(
            mhz,
            1.1,
            &[
                (1.127, m as f64, 7.23, n + 1),
                (3.684, n as f64, 7.23, m + 1),
            ],
        );
        let fit = infer_protons(&trace, || false).unwrap();
        assert_eq!(fit.groups.len(), 1, "{mhz} MHz {m}:{n} {:?}", fit.warnings);
        let group = &fit.groups[0];
        let system = &group.system;
        assert!(fit.unassigned_ppm.is_empty());
        assert!(fit.relative_error < 0.05 && group.relative_error < 0.05);
        assert_eq!(system.spins.len(), 2);
        assert_eq!(system.couplings.len(), 1);
        assert!((system.couplings[0].hz - 7.23).abs() < 0.08);
        for (site, (ppm, count)) in system.spins.iter().zip([(3.684, n), (1.127, m)]) {
            assert!((site.ppm - ppm).abs() * mhz < 0.1);
            assert_eq!(site.count, count);
        }
    }
}

#[test]
fn independent_areas_reconstruct_the_overlay_and_leave_the_reference_in_the_residual() {
    let mut trace = spectrum(
        500.,
        1.,
        &[
            (1.193, 3., 7.1, 3),
            (3.723, 2., 7.1, 4),
            (2.17, 5., 0., 1),
            (0., 10., 0., 1),
        ],
    );
    trace.assumed_tms_ppm = Some(0.);
    let fit = infer_protons(&trace, || false).unwrap();
    assert_eq!(fit.groups.len(), 2);
    assert!(fit.unassigned_ppm.is_empty());
    let axis = &trace.axes[0];
    let ppm: Vec<_> = (0..axis.points).map(|k| axis.ppm(k)).collect();
    let mut sum = vec![0.; axis.points];
    for group in &fit.groups {
        if group.system.spins.len() == 1 {
            let site = &group.system.spins[0];
            assert!((site.ppm - 2.17).abs() < 0.001 && site.count == 1);
            assert!((group.scale - 5.).abs() < 0.1);
        }
        let line = simulate_voigt(
            &group.system,
            &ppm,
            axis.frequency_mhz,
            group.gaussian_fraction,
        )
        .unwrap();
        for (total, value) in sum.iter_mut().zip(line) {
            *total += value * group.scale;
        }
    }
    let (mut error, mut power) = (0., 0.);
    for (i, z) in trace.data.iter().enumerate() {
        assert!((sum[i] - fit.simulated[i]).abs() < 1e-8);
        assert!((z.re - sum[i] - fit.residual[i]).abs() < 1e-8);
        error += fit.residual[i].powi(2);
        power += z.re.powi(2);
    }
    assert!((fit.relative_error - (error / power).sqrt()).abs() < 1e-10);
    assert!(fit.relative_error > 0.8);
}

#[test]
fn ambiguous_unmatched_overlapping_and_unresolved_patterns_are_not_linked() {
    let triplet = (1.23, 3., 7., 3);
    let quartet = (3.62, 2., 7., 4);
    for (width, patterns) in [
        (1., vec![triplet]),
        (1., vec![triplet, (3.62, 2., 7.8, 4)]),
        (1., vec![triplet, (3.62, 2., 7.15, 4)]),
        (1., vec![triplet, quartet, (2.55, 2., 7.15, 4)]),
        (1., vec![triplet, (3.62, 1., 7., 4)]),
        (1., vec![triplet, quartet, (2.55, 2., 7., 4)]),
        (1., vec![triplet, quartet, (1.235, 1., 0., 1)]),
        (1., vec![(1.23, 1., 7., 2), (1.244, 1., 7., 2)]),
        (3., vec![(1.23, 3., 2.4, 3), (3.62, 2., 2.4, 4)]),
        (1., vec![(-0.992, 3., 7., 3), quartet]),
    ] {
        let trace = spectrum(500., width, &patterns);
        let fit = infer_protons(&trace, || false).unwrap();
        assert!(fit.groups.is_empty(), "{patterns:?} {:?}", fit.groups);
        assert!(!fit.unassigned_ppm.is_empty());
        assert_eq!(fit.relative_error, 1.);
        assert!(fit.simulated.iter().all(|&x| x == 0.));
    }
}

#[test]
fn require_unsigned_calibrated_proton_data_and_honor_cancellation() {
    let mut trace = spectrum(400., 1., &[(2., 1., 0., 1)]);
    assert!(
        infer_protons(&trace, || true)
            .unwrap_err()
            .contains("cancelled")
    );
    trace.mixed_sign = Some(true);
    assert!(infer_protons(&trace, || false).is_err());
    trace.mixed_sign = None;
    trace.axes[0].nucleus = "13C".into();
    assert!(infer_protons(&trace, || false).is_err());
    trace.axes[0].nucleus = "1H".into();
    trace.data[0].re = f64::NAN;
    assert!(infer_protons(&trace, || false).is_err());
}

#[test]
fn distinct_ab_roofing_recovers_the_shift_separation_but_regular_quartets_stay_open() {
    let mhz = 400.;
    // A doublet at ±10 Hz with 20% of the total area, and an inner
    // doublet at ±2.5 Hz with the remaining 80%. The two uncoupled
    // shifts are separated by sqrt(20 × 5) Hz.
    let trace = spectrum(mhz, 0.9, &[(2., 0.4, 20., 2), (2., 1.6, 5., 2)]);
    let fit = infer_protons(&trace, || false).unwrap();
    assert_eq!(fit.groups.len(), 1, "{:?}", fit.warnings);
    let model = &fit.groups[0].system;
    assert!((model.couplings[0].hz - 7.5).abs() < 0.1);
    assert!(((model.spins[0].ppm - model.spins[1].ppm) * mhz - 10.).abs() < 0.1);
    assert!(fit.relative_error < 0.02);
    for inner in [6., 6.6] {
        let trace = spectrum(mhz, 1., &[(2., 0.5, 18., 2), (2., 1.5, inner, 2)]);
        let fit = infer_protons(&trace, || false).unwrap();
        assert!(fit.groups.is_empty());
        assert_eq!(fit.unassigned_ppm.len(), 1);
    }
}

#[test]
fn symmetric_carbon_satellites_are_not_independent_singlets() {
    let trace = spectrum(
        500.,
        1.,
        &[(2., 1., 0., 1), (1.998, 0.0107 / 0.9893, 125., 2)],
    );
    let fit = infer_protons(&trace, || false).unwrap();
    assert_eq!(fit.groups.len(), 1);
    assert!((fit.groups[0].system.spins[0].ppm - 2.).abs() < 0.001);
    assert_eq!(fit.unassigned_ppm.len(), 2);
}

#[test]
fn noise_and_zero_signal_do_not_create_a_group() {
    let mut trace = spectrum(500., 1., &[]);
    for noisy in [false, true] {
        if noisy {
            let mut seed = 131_u32;
            for z in &mut trace.data {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                z.re = seed as f64 / 4294967296. - 0.5;
            }
        }
        let fit = infer_protons(&trace, || false).unwrap();
        assert!(fit.groups.is_empty());
        assert_eq!(fit.relative_error, if noisy { 1. } else { 0. });
    }
}

#[test]
fn two_distinct_doublets_must_explain_every_line_of_the_central_group() {
    // For n = 1, 2 and 3 the central spin gives dd, dt and dq respectively.
    let mhz = 500.;
    for n in 1..=3 {
        let main = [
            (1.103, n as f64, 7.1, 2),
            (4.123, 1., 3.25, 2),
            (2.382 - 3.25 / (2. * mhz), 0.5, 7.1, n + 1),
            (2.382 + 3.25 / (2. * mhz), 0.5, 7.1, n + 1),
        ];
        let trace = spectrum(mhz, 0.85, &main);
        let fit = infer_protons(&trace, || false).unwrap();
        assert_eq!(
            fit.groups.len(),
            1,
            "n={n} {:?} {:?}",
            fit.unassigned_ppm,
            fit.warnings
        );
        let system = &fit.groups[0].system;
        assert_eq!(system.spins.len(), 3);
        assert_eq!(system.couplings.len(), 2);
        assert!(fit.relative_error < 0.05);
        let methyl = &system.spins.iter().find(|s| s.ppm < 2.).unwrap();
        assert_eq!(methyl.count, n);
        for expected in [7.1, 3.25] {
            assert!(
                system
                    .couplings
                    .iter()
                    .any(|j| (j.hz - expected).abs() < 0.08)
            );
        }
        let mut rival = main.to_vec();
        rival.push((0.382, 1., 3.25, 2));
        let ambiguous = infer_protons(&spectrum(mhz, 0.85, &rival), || false).unwrap();
        assert!(ambiguous.groups.is_empty());
        let mut wrong = main;
        wrong[1].2 = 4.1;
        let mismatch = infer_protons(&spectrum(mhz, 0.85, &wrong), || false).unwrap();
        assert!(mismatch.groups.is_empty());
    }
}

#[test]
fn a_closed_triangle_of_doublets_of_doublets_is_left_open() {
    let mut peaks = vec![];
    for (ppm, j, k) in [(1., 8., 4.), (2., 11., 4.), (3., 11., 8.)] {
        for sign in [-1., 1.] {
            peaks.push((ppm + sign * k / 1000., 0.5, j, 2));
        }
    }
    let fit = infer_protons(&spectrum(500., 0.8, &peaks), || false).unwrap();
    assert!(fit.groups.is_empty());
    assert_eq!(fit.unassigned_ppm.len(), 3);
}

#[test]
fn trial_limit_does_not_hide_a_competing_partner() {
    let mut peaks = vec![(0.12, 3., 7., 3), (0.45, 2., 7., 4)];
    for i in 0..10 {
        peaks.push((1. + 0.25 * i as f64, 1., 0., 1));
    }
    peaks.push((4., 2., 7., 4));
    let fit = infer_protons(&spectrum(400., 1., &peaks), || false).unwrap();
    assert_eq!(fit.groups.len(), 8);
    assert!(fit.groups.iter().all(|g| g.system.couplings.is_empty()));
    assert_eq!(fit.unassigned_ppm.len(), 5);
}

#[test]
fn weak_picks_do_not_hide_a_reciprocal_pair_or_disappear_from_the_residual() {
    let mut peaks = [(1.12, 2., 7., 3), (3.68, 2., 7., 3), (1.154, 0.025, 0., 1)];
    let trace = spectrum(500., 1.5, &peaks);
    let fit = infer_protons(&trace, || false).unwrap();
    assert_eq!(fit.groups.len(), 1);
    assert_eq!(fit.groups[0].system.spins.len(), 2);
    let (i, _) = trace
        .data
        .iter()
        .enumerate()
        .min_by(|(i, _), (j, _)| {
            let distance = |k| (trace.axes[0].ppm(k) - peaks[2].0).abs();
            distance(*i).total_cmp(&distance(*j))
        })
        .unwrap();
    assert!(fit.residual[i] > 0.5 * trace.data[i].re);
    peaks[2].1 = 0.30;
    let strong = infer_protons(&spectrum(500., 1.5, &peaks), || false).unwrap();
    assert!(strong.groups.is_empty());
}

#[test]
fn single_flank_isotope_replicas_cannot_form_a_second_reciprocal_pair() {
    let trace = spectrum(
        500.,
        1.25,
        &[
            (1.12, 2., 7., 3),
            (3.68, 2., 7., 3),
            (1.246, 0.011, 7., 3),
            (3.546, 0.011, 7., 3),
        ],
    );
    let fit = infer_protons(&trace, || false).unwrap();
    assert_eq!(fit.groups.len(), 1);
    assert_eq!(fit.groups[0].system.spins.len(), 2);
    assert!(fit.groups[0].scale > 0.9);
    assert_eq!(fit.unassigned_ppm.len(), 2);
}

#[test]
fn a_resolved_small_splitting_needs_two_consistent_partners() {
    // The 2 Hz arm is 34 Hz from the central dd. The 8 Hz arm is distant.
    let mut peaks = [
        (2.068, 1., 2., 2),
        (3., 1., 8., 2),
        (2.002, 0.5, 8., 2),
        (1.998, 0.5, 8., 2),
    ];
    let fit = infer_protons(&spectrum(500., 1.5, &peaks), || false).unwrap();
    assert_eq!(fit.groups.len(), 1);
    assert_eq!(fit.groups[0].system.couplings.len(), 2);
    assert!(fit.relative_error < 0.1);
    peaks[0].2 = 3.1;
    let wrong = infer_protons(&spectrum(500., 1.5, &peaks), || false).unwrap();
    assert!(wrong.groups.is_empty());
}

#[test]
fn negative_artifacts_must_be_localized_and_outside_a_model() {
    for (center, area, accepted) in [(4., -0.08, true), (2.03, -0.08, false), (4., -0.3, false)] {
        let trace = spectrum(500., 1., &[(2., 1., 0., 1), (center, area, 0., 1)]);
        let fit = infer_protons(&trace, || false).unwrap();
        assert_eq!(fit.groups.len(), usize::from(accepted));
        if accepted {
            assert!(fit.relative_error > 0.07);
            assert!(fit.warnings.iter().any(|w| w.contains("Negative")));
        }
    }
}

#[test]
fn tentative_singlets_near_solvent_and_zero_are_flagged_individually() {
    let mut trace = spectrum(500., 1., &[(0.02, 1., 0., 1), (4.71, 2., 0., 1)]);
    trace.solvent = "D₂O".into();
    let fit = infer_protons(&trace, || false).unwrap();
    assert_eq!(fit.groups.len(), 2);
    assert!(
        fit.warnings
            .iter()
            .any(|w| w.contains("0.020") && w.contains("standard"))
    );
    assert!(
        fit.warnings
            .iter()
            .any(|w| w.contains("4.710") && w.contains("solvent"))
    );
}

#[test]
fn broad_single_lines_require_quiet_margins_and_are_flagged() {
    let broad = [(1.55, 1., 0., 1)];
    let fit = infer_protons(&spectrum(500., 4.5, &broad), || false).unwrap();
    assert_eq!(fit.groups.len(), 1);
    let system = &fit.groups[0].system;
    assert_eq!(system.spins.len(), 1);
    assert!((system.linewidth_hz - 4.5).abs() < 0.1);
    assert!(fit.warnings.iter().any(|w| w.contains("unresolved")));
    for trace in [
        spectrum(500., 7., &broad),
        spectrum(500., 4.5, &[broad[0], (1.598, 1., 0., 1)]),
    ] {
        assert!(infer_protons(&trace, || false).unwrap().groups.is_empty());
    }
}

#[test]
fn nearby_doublet_requires_the_complete_three_site_pattern() {
    // A doublet 18 Hz from the dd falls inside its fit window.
    let peaks = [
        (2.036, 1., 2., 2),
        (3., 1., 8., 2),
        (2.002, 0.5, 8., 2),
        (1.998, 0.5, 8., 2),
    ];
    let fit = infer_protons(&spectrum(500., 1.2, &peaks), || false).unwrap();
    assert_eq!(fit.groups.len(), 1);
    assert_eq!(fit.groups[0].system.spins.len(), 3);
    assert_eq!(fit.groups[0].system.couplings.len(), 2);
    assert!(fit.relative_error < 0.12);
    let mut extra = peaks.to_vec();
    extra.push((1.967, 0.5, 0., 1));
    for rejected in [&peaks[1..], &extra] {
        let fit = infer_protons(&spectrum(500., 1.2, rejected), || false).unwrap();
        assert!(fit.groups.iter().all(|g| g.system.couplings.is_empty()));
    }
}

#[test]
fn broad_doublets_need_inward_roofing_and_agreeing_profiles() {
    let mhz = 400.;
    let j = 8.;
    let span = 160.;
    let run = |sign: f64, disparity: f64| {
        let mut peaks = vec![];
        // The apparent doublet centers are separated by D = hypot(Δν, J).
        // Their two inner lines have intensity 1 + J/D, the outer 1 - J/D.
        for side in [-1., 1.] {
            let split = if side < 0. { j } else { j + disparity };
            for wing in [-1., 1.] {
                let ppm = 2. + (side * span + wing * split) / (2. * mhz);
                let intensity = 1. - sign * side * wing * split / span;
                peaks.push((ppm, intensity, 0., 1));
            }
        }
        infer_protons(&spectrum(mhz, 4.2, &peaks), || false).unwrap()
    };
    let fit = run(1., 0.);
    assert_eq!(fit.groups.len(), 1);
    assert!((fit.groups[0].system.couplings[0].hz - j).abs() < 0.05);
    assert!(fit.groups[0].relative_error < 0.05);
    for unsupported in [run(-1., 0.), run(0., 0.), run(1., 0.15)] {
        assert!(
            unsupported
                .groups
                .iter()
                .all(|g| g.system.couplings.is_empty())
        );
    }
}
