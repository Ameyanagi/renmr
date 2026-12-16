//! Known integrated strengths from independently sampled Lorentzian lines.
//! The fitter sees one measured trace, one scale and broad starting priors.
use renmr::spin::{self, Spin, System};
use std::f64::consts::PI;

fn example(centers: [f64; 3], widths: [f64; 3]) -> (Vec<f64>, Vec<f64>, System) {
    let counts = [2, 3, 3];
    let x: Vec<_> = (0..16384).map(|i| 6. - i as f64 * 0.0004).collect();
    let y = x
        .iter()
        .map(|&p| {
            (0..3)
                .map(|i| {
                    let offset = 500. * (p - centers[i]);
                    let half = widths[i] / 2.;
                    counts[i] as f64 * half / PI / (offset * offset + half * half)
                })
                .sum::<f64>()
        })
        .collect();
    let spins = centers
        .into_iter()
        .zip(counts)
        .enumerate()
        .map(|(i, (p, count))| Spin {
            ppm: p + [0.18, -0.15, 0.3][i],
            count,
            sigma_ppm: 0.4,
            pinned: false,
            copies: 1,
        })
        .collect();
    (
        x,
        y,
        System {
            spins,
            couplings: vec![],
            linewidth_hz: 1.,
        },
    )
}

#[test]
fn distinct_relaxation_recovers_linewidths_using_one_area_scale() {
    let centers = [1.123, 2.314, 4.719];
    let widths = [0.85, 1.23, 2.3];
    let (x, y, system) = example(centers, widths);
    let single = spin::fit(&system, &x, &y, 500.).unwrap();
    let fit =
        spin::refine_assignment_with_cancel(&system, &system, &x, &y, 500., || false).unwrap();
    let widths_fit = fit.group_widths.as_ref().unwrap();
    let common = fit
        .refit_common_width(&system, &x, &y, 500., || false)
        .unwrap();
    assert!(common.group_widths.is_none());
    assert_eq!(fit.gaussian_fraction, 0.0);
    assert!((common.relative_error - widths_fit.shared_error).abs() < 1e-9);
    assert!((common.system.linewidth_hz - widths_fit.shared_hz).abs() < 1e-9);
    assert!(single.relative_error > 0.15);
    assert!(fit.relative_error < 0.035, "{}", fit.relative_error);
    assert!((fit.scale - 1.).abs() < 0.03);
    for (i, site) in fit.system.spins.iter().enumerate() {
        assert!((site.ppm - centers[i]).abs() < 0.0001);
        assert!((fit.width_hz(i) - widths[i]).abs() < 0.10);
    }
}

#[test]
fn pseudo_voigt_distinct_widths_keep_common_comparison_consistent() {
    let centers = [1.123, 2.314, 4.719];
    let widths = [0.85, 1.35, 2.4];
    let eta = 0.55;
    let counts = [2, 3, 3];
    let x: Vec<_> = (0..16384).map(|i| 6. - i as f64 * 0.0004).collect();
    let lorentz_norm = 2. / PI;
    let gauss_norm = 2. * (std::f64::consts::LN_2 / PI).sqrt();
    let y: Vec<_> = x
        .iter()
        .map(|&p| {
            (0..3)
                .map(|i| {
                    let t = 500. * (p - centers[i]) / (widths[i] / 2.);
                    let l = (1. - eta) * lorentz_norm / widths[i] / (1. + t * t);
                    let g = eta * gauss_norm / widths[i] * (-std::f64::consts::LN_2 * t * t).exp();
                    counts[i] as f64 * (l + g)
                })
                .sum::<f64>()
        })
        .collect();
    let spins = centers
        .into_iter()
        .zip(counts)
        .enumerate()
        .map(|(i, (p, count))| Spin {
            ppm: p + [0.18, -0.15, 0.3][i],
            count,
            sigma_ppm: 0.4,
            pinned: false,
            copies: 1,
        })
        .collect();
    let system = System {
        spins,
        couplings: vec![],
        linewidth_hz: 1.,
    };
    let fit =
        spin::refine_assignment_with_cancel(&system, &system, &x, &y, 500., || false).unwrap();
    let widths_fit = fit.group_widths.as_ref().unwrap();
    let common = fit
        .refit_common_width(&system, &x, &y, 500., || false)
        .unwrap();
    assert!(common.group_widths.is_none());
    assert!((common.relative_error - widths_fit.shared_error).abs() < 1e-9);
    assert!((common.system.linewidth_hz - widths_fit.shared_hz).abs() < 1e-9);
    assert!(
        (common.gaussian_fraction - widths_fit.shared_gaussian_fraction).abs() < 1e-9,
        "{} vs {}",
        common.gaussian_fraction,
        widths_fit.shared_gaussian_fraction
    );
    assert!(
        (fit.gaussian_fraction - eta).abs() < 0.06,
        "expected eta ~{eta}, got {}",
        fit.gaussian_fraction
    );
    assert!(fit.relative_error < 0.035, "{}", fit.relative_error);
    assert!((fit.scale - 1.).abs() < 0.03);
    for (i, site) in fit.system.spins.iter().enumerate() {
        assert!((site.ppm - centers[i]).abs() < 0.0001);
        assert!(
            (fit.width_hz(i) - widths[i]).abs() < 0.08,
            "site {i}: got {}, want {}",
            fit.width_hz(i),
            widths[i]
        );
    }
}

#[test]
fn second_width_sweep_refines_widths_when_voigt_fraction_shifts_after_grouping() {
    // Large 4x width heterogeneity (0.75 Hz vs 3.0 Hz) under pure Gaussian
    // lines (η = 1.0): the common-width fit underestimates η because one width
    // cannot match both peaks, then group widths unlock η ≈ 1.0 and the second
    // width sweep tightens both widths to within 0.05 Hz.
    let centers = [1.2, 4.4];
    let widths = [0.75, 3.0];
    let counts = [3, 3];
    let x: Vec<_> = (0..16384).map(|i| 6. - i as f64 * 0.0004).collect();
    let gauss_norm = 2. * (std::f64::consts::LN_2 / PI).sqrt();
    let y: Vec<_> = x
        .iter()
        .map(|&p| {
            (0..2)
                .map(|i| {
                    let t = 500. * (p - centers[i]) / (widths[i] / 2.);
                    counts[i] as f64 * gauss_norm / widths[i]
                        * (-std::f64::consts::LN_2 * t * t).exp()
                })
                .sum::<f64>()
        })
        .collect();
    let system = System {
        spins: centers
            .into_iter()
            .zip(counts)
            .map(|(ppm, count)| Spin {
                ppm,
                count,
                sigma_ppm: 0.2,
                pinned: true,
                copies: 1,
            })
            .collect(),
        couplings: vec![],
        linewidth_hz: 1.0,
    };
    let fit =
        spin::refine_assignment_with_cancel(&system, &system, &x, &y, 500., || false).unwrap();
    let gw = fit.group_widths.as_ref().unwrap();
    assert!(
        fit.gaussian_fraction > 0.90,
        "expected ~1.0 Gaussian fraction, got {} (common was {})",
        fit.gaussian_fraction,
        gw.shared_gaussian_fraction
    );
    assert!(
        (fit.gaussian_fraction - gw.shared_gaussian_fraction).abs() > 0.05,
        "test requires η to shift after grouping: common={} final={}",
        gw.shared_gaussian_fraction,
        fit.gaussian_fraction
    );
    for (i, &want) in widths.iter().enumerate() {
        assert!(
            (fit.width_hz(i) - want).abs() < 0.05,
            "site {i}: got {}, want {want} (eta={}, common_eta={})",
            fit.width_hz(i),
            fit.gaussian_fraction,
            gw.shared_gaussian_fraction
        );
    }
    assert!(fit.relative_error < 0.015, "{}", fit.relative_error);
}

#[test]
fn common_width_is_sufficient_on_uniform_lines() {
    let (x, y, system) = example([1.123, 2.314, 4.719], [1.2; 3]);
    let fit =
        spin::refine_assignment_with_cancel(&system, &system, &x, &y, 500., || false).unwrap();
    assert!((fit.system.linewidth_hz - 1.2).abs() < 0.02);
    assert!(fit.relative_error < 0.01);
}

#[test]
fn absent_site_cannot_broaden_away() {
    let centers = [1.123, 2.314, 4.719];
    let (x, y, mut model) = example(centers, [0.85, 1.23, 2.3]);
    for (s, center) in model.spins.iter_mut().zip(centers) {
        s.pinned = true;
        s.ppm = center;
    }
    let mut missing = model.spins[0].clone();
    missing.ppm = 3.8;
    missing.count = 1;
    model.spins.push(missing);
    let fit = spin::refine_assignment_with_cancel(&model, &model, &x, &y, 500., || false).unwrap();
    assert!(fit.support[3] < 0.4);
    assert_eq!(fit.width_hz(3), fit.system.linewidth_hz);
}
