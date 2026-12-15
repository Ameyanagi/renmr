//! Independent high-field controls. Frequencies in these examples are
//! illustrative parameters, not measured compound assignments.
use renmr::spin::{
    self, Coupling, Line, Spin, System,
    heteronuclear::{self as hetero, PassiveGroup},
};

fn system(spins: &[(f64, usize)], edges: &[(usize, usize, f64)]) -> System {
    System {
        spins: spins
            .iter()
            .map(|&(ppm, count)| Spin {
                ppm,
                count,
                sigma_ppm: 0.,
                pinned: false,
                copies: 1,
            })
            .collect(),
        couplings: edges
            .iter()
            .map(|&(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .collect(),
        linewidth_hz: 1.,
    }
}

fn group(count: usize, edges: &[(usize, f64)]) -> PassiveGroup {
    PassiveGroup {
        count,
        couplings: edges.to_vec(),
    }
}

fn check(lines: &[Line], mhz: f64, center: f64, mut expected: Vec<(f64, f64)>) {
    let mut actual: Vec<_> = lines
        .iter()
        .map(|l| ((l.ppm - center) * mhz, l.intensity))
        .collect();
    actual.sort_by(|a, b| a.0.total_cmp(&b.0));
    expected.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(actual.len(), expected.len());
    for (observed, predicted) in actual.iter().zip(&expected) {
        assert!(
            (observed.0 - predicted.0).abs() < 1e-8 && (observed.1 - predicted.1).abs() < 1e-9,
            "{actual:?} vs {expected:?}"
        );
    }
}

#[test]
fn hexafluorophosphate_both_channels_and_ideal_decoupling() {
    let phosphorus = system(&[(-144., 1)], &[]);
    let fluorines = system(&[(-74., 6)], &[]);
    let p = hetero::lines(&phosphorus, &[group(6, &[(0, 710.)])], 162.).unwrap();
    let weights = [1., 6., 15., 20., 15., 6., 1.];
    check(
        &p,
        162.,
        -144.,
        weights
            .into_iter()
            .enumerate()
            .map(|(i, w)| ((i as f64 - 3.) * 710., w / 64.))
            .collect(),
    );
    let f = hetero::lines(&fluorines, &[group(1, &[(0, -710.)])], 376.).unwrap();
    check(&f, 376., -74., vec![(-355., 3.), (355., 3.)]);
    let f_decoupled = hetero::lines(&fluorines, &[], 376.).unwrap();
    check(&f_decoupled, 376., -74., vec![(0., 6.)]);
}

#[test]
fn equivalent_and_independent_passive_sets_give_a_triplet_of_doublets() {
    let h = system(&[(-10., 1)], &[]);
    let lines = hetero::lines(&h, &[group(2, &[(0, 20.)]), group(1, &[(0, -8.)])], 500.).unwrap();
    check(
        &lines,
        500.,
        -10.,
        vec![
            (-24., 0.125),
            (-16., 0.125),
            (-4., 0.25),
            (4., 0.25),
            (16., 0.125),
            (24., 0.125),
        ],
    );
}

// The two antiparallel states have energies -J/4 ± R/2. The squares of
// the sums of the two eigenvector entries are 1 ± J/R. Each connects to
// both parallel states. This calculation uses no Hamiltonian implementation.
fn ab(a: f64, b: f64, j: f64, weight: f64) -> Vec<(f64, f64)> {
    let r = (a - b).hypot(j);
    let center = 0.5 * (a + b);
    let mut sticks = vec![];
    for branch in [-1., 1.] {
        let intensity = weight * 0.5 * (1. + branch * j / r);
        let offset = 0.5 * (branch * r - j);
        sticks.push((center + offset, intensity));
        sticks.push((center - offset, intensity));
    }
    sticks
}

#[test]
fn a_shared_phosphorus_changes_mixing_and_roofing_of_coupled_hydrides() {
    let field = 500.;
    for gap in [0., 5.3] {
        for j in [-11., 11.] {
            let h = system(&[(-11., 1), (-11. + gap / field, 1)], &[(0, 1, j)]);
            let shared = hetero::lines(&h, &[group(1, &[(0, 20.), (1, -4.)])], field).unwrap();
            let separate =
                hetero::lines(&h, &[group(1, &[(0, 20.)]), group(1, &[(1, -4.)])], field).unwrap();
            let mut same = vec![];
            let mut independent = vec![];
            for m in [-0.5, 0.5] {
                same.extend(ab(20. * m, gap - 4. * m, j, 0.5));
                for n in [-0.5, 0.5] {
                    independent.extend(ab(20. * m, gap - 4. * n, j, 0.25));
                }
            }
            check(&shared, field, -11., same);
            check(&separate, field, -11., independent);
            assert!((shared.iter().map(|l| l.intensity).sum::<f64>() - 2.).abs() < 1e-10);
        }
    }
}

#[test]
fn signed_active_system_is_preserved_and_cached_lines_render_on_both_axes() {
    let active = system(
        &[(7., 1), (7.013, 1), (7.021, 1)],
        &[(0, 1, -8.7), (0, 2, 1.3), (1, 2, 4.2)],
    );
    let field = 400.;
    let ppm: Vec<_> = (0..4096).map(|i| 7.2 - i as f64 / 10240.).collect();
    let original = spin::simulate(&active, &ppm, field).unwrap();
    for passive in [vec![], vec![group(1, &[(1, 0.)])]] {
        assert_eq!(
            original,
            hetero::simulate(&active, &passive, &ppm, field).unwrap()
        );
    }
    // A common passive offset commutes with the active Hamiltonian. The
    // entire strongly coupled pattern must translate without redistribution.
    let groups = [group(1, &[(0, 18.), (1, 18.), (2, 18.)])];
    let lines = hetero::lines(&active, &groups, field).unwrap();
    let y = hetero::simulate(&active, &groups, &ppm, field).unwrap();
    assert_eq!(
        y,
        hetero::render(&lines, &ppm, field, active.linewidth_hz).unwrap()
    );
    let mut expected = vec![0.; ppm.len()];
    for shift in [-9., 9.] {
        let mut conditional = active.clone();
        for s in &mut conditional.spins {
            s.ppm += shift / field;
        }
        for (v, z) in expected
            .iter_mut()
            .zip(spin::simulate(&conditional, &ppm, field).unwrap())
        {
            *v += 0.5 * z;
        }
    }
    let reversed: Vec<_> = ppm.iter().copied().rev().collect();
    let other = hetero::render(&lines, &reversed, field, 1.).unwrap();
    for ((a, b), c) in y.iter().zip(&expected).zip(other.iter().rev()) {
        assert!((a - b).abs() < 1e-10 && (a - c).abs() < 1e-10);
    }
    let mut flipped = active;
    flipped.couplings[0].hz = 8.7;
    let different = hetero::simulate(&flipped, &groups, &ppm, field).unwrap();
    assert!(y.iter().zip(different).any(|(a, b)| (a - b).abs() > 0.01));
}

#[test]
fn projection_cost_is_bounded_per_connected_active_component() {
    let independent = system(&[(1., 1); 9], &[]);
    let mut passive: Vec<_> = (0..9).map(|i| group(1, &[(i, 8.)])).collect();
    // 512 joint combinations, only two projections per independent site.
    let lines = hetero::lines(&independent, &passive, 400.).unwrap();
    for site in 0..9 {
        let at: Vec<_> = lines.iter().copied().filter(|l| l.spin == site).collect();
        check(&at, 400., 1., vec![(-4., 0.5), (4., 0.5)]);
    }
    for g in &mut passive {
        g.couplings[0].0 = 0;
    }
    let one = system(&[(1., 1)], &[]);
    assert_eq!(
        hetero::lines(&one, &passive[..8], 400.).unwrap().len(),
        hetero::MAX_PROJECTIONS
    );
    assert!(
        hetero::lines(&one, &passive, 400.)
            .unwrap_err()
            .contains("passive projections")
    );
    let edges: Vec<_> = (0..9).map(|i| (i, i + 1, 8.)).collect();
    let large = system(&[(1., 1); 10], &edges);
    assert!(
        hetero::lines(&large, &passive[..1], 400.)
            .unwrap_err()
            .contains("magnetization block")
    );
}

#[test]
fn reject_invalid_passive_metadata_and_invalid_render_inputs() {
    let h = system(&[(1., 1)], &[]);
    for invalid in [
        group(0, &[(0, 1.)]),
        group(65, &[(0, 1.)]),
        group(1, &[(1, 1.)]),
        group(1, &[(0, f64::NAN)]),
        group(1, &[(0, 1.), (0, 2.)]),
    ] {
        assert!(hetero::lines(&h, &[invalid], 400.).is_err());
    }
    let mut lines = hetero::lines(&h, &[group(64, &[(0, 2.)])], 400.).unwrap();
    assert_eq!(lines.len(), 65);
    assert!((lines.iter().map(|l| l.intensity).sum::<f64>() - 1.).abs() < 1e-12);
    assert!(hetero::render(&lines, &[1., 1.1, 1.3], 400., 1.).is_err());
    assert!(hetero::render(&lines, &[1., 1.1], 400., 0.).is_err());
    lines[0].intensity = -1.;
    assert!(hetero::render(&lines, &[1., 1.1], 400., 1.).is_err());
}

// Independent, untruncated Lorentzians with drift and Gaussian noise.
// Stick frequencies are offsets in Hz from the middle of the sweep.
fn measured(
    axis: &[f64],
    mhz: f64,
    center: f64,
    sticks: &[(f64, f64)],
    width: f64,
    noise: f64,
) -> Vec<f64> {
    let mut state = 57843219_u64;
    let mut rng = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    axis.iter()
        .enumerate()
        .map(|(i, &ppm)| {
            let mut y = 0.01 + 0.012 * i as f64 / axis.len() as f64;
            for &(f, w) in sticks {
                let x = 2. * ((ppm - center) * mhz - f) / width;
                y += w * 2. / (std::f64::consts::PI * width * (1. + x * x));
            }
            y + noise * (-2. * (1. - rng()).ln()).sqrt() * (std::f64::consts::TAU * rng()).cos()
        })
        .collect()
}

#[test]
fn fit_pf6_both_channels_from_zero_and_distant_nonzero_starts() {
    for (mhz, center, count, passive, span) in
        [(162., -144., 1, 6, 6000.), (376., -74., 6, 1, -2000.)]
    {
        let ppm: Vec<_> = (0..8192)
            .map(|i| center + (i as f64 / 8192. - 0.5) * span / mhz)
            .collect();
        let sticks: Vec<_> = if passive == 6 {
            [1., 6., 15., 20., 15., 6., 1.]
                .into_iter()
                .enumerate()
                .map(|(i, w)| (68. + (i as f64 - 3.) * 705.3, w / 64.))
                .collect()
        } else {
            vec![(68. - 352.65, 3.), (68. + 352.65, 3.)]
        };
        let mut previous_sd = 0.;
        for (start, prior, noise) in [(0., -1.4, 0.00006), (-252., 2.1, 0.00025)] {
            let y = measured(&ppm, mhz, center, &sticks, 3.1, noise);
            let mut active = system(&[(center + prior, count)], &[]);
            active.spins[0].sigma_ppm = 2.;
            let f = hetero::fit(
                &active,
                &[group(passive, &[(0, start)])],
                &ppm,
                &y,
                mhz,
                300.,
            )
            .unwrap();
            assert_eq!(f.evidence, hetero::Evidence::Resolved, "{:?}", f.warnings);
            let value = f.passive[0].couplings[0].1;
            assert_eq!(value.is_sign_negative(), start.is_sign_negative());
            assert!((value.abs() - 705.3).abs() < 0.05);
            assert!(((f.system.spins[0].ppm - center) * mhz - 68.).abs() < 0.05);
            assert!((f.system.linewidth_hz - 3.1).abs() < 0.08 && (f.scale - 1.).abs() < 0.02);
            let sd = f.passive_sd_hz[0][0].unwrap();
            assert!(sd > previous_sd && sd < 0.1);
            previous_sd = sd;
            let pure = hetero::render(&f.lines, &ppm, mhz, f.system.linewidth_hz).unwrap();
            for (i, v) in pure.iter().enumerate() {
                assert!((f.scale * v + f.baseline[i] - f.simulated[i]).abs() < 1e-9);
                assert!((f.residual[i] + f.simulated[i] - y[i]).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn fit_hydrides_sharing_phosphorus_and_detect_an_alternative_ab_pairing() {
    let ppm: Vec<_> = (0..2048)
        .map(|i| -11. + (i as f64 - 1024.) / 5000.)
        .collect();
    let sticks: Vec<_> = [-0.5, 0.5]
        .into_iter()
        .flat_map(|m| ab(-14. + 21.4 * m, 14. - 5.3 * m, -11.2, 0.5))
        .collect();
    let y = measured(&ppm, 500., -11., &sticks, 0.83, 0.0002);
    for (shift_sd, j_sd) in [(0.003, 6.), (0.02, 20.)] {
        let mut active = system(
            &[(-11. - 16. / 500., 1), (-11. + 10. / 500., 1)],
            &[(0, 1, -5.8)],
        );
        active.couplings[0].sigma_hz = 2.;
        for s in &mut active.spins {
            s.sigma_ppm = shift_sd;
        }
        let f = hetero::fit(
            &active,
            &[group(1, &[(0, 0.), (1, -2.)])],
            &ppm,
            &y,
            500.,
            j_sd,
        )
        .unwrap();
        assert!(
            f.relative_error < 0.04,
            "{:?}, {:?}, {}",
            f.system,
            f.passive,
            f.relative_error
        );
        assert!((f.system.couplings[0].hz + 11.2).abs() < 0.02);
        if j_sd == 6. {
            assert_eq!(f.evidence, hetero::Evidence::Resolved, "{:?}", f.warnings);
            assert!((f.passive[0].couplings[0].1 - 21.4).abs() < 0.02);
            assert!((f.passive[0].couplings[1].1 + 5.3).abs() < 0.02);
        } else {
            // Swapping labels in just one projection preserves both quartets.
            assert_eq!(f.evidence, hetero::Evidence::Unresolved);
            assert_eq!(f.passive_sd_hz[0], vec![None, None]);
        }
    }
}

#[test]
fn fit_two_passive_groups_including_partial_or_complete_decoupling() {
    let ppm: Vec<_> = (0..2048)
        .map(|i| -11. + (i as f64 - 1024.) / 5000.)
        .collect();
    let mut active = system(&[(-11.03, 1)], &[]);
    active.spins[0].sigma_ppm = 0.025;
    let groups = [group(2, &[(0, 0.)]), group(1, &[(0, 10.)])];
    for (jp, jf) in [(19., 5.), (19., 0.), (0., 0.)] {
        let mut sticks = vec![];
        for (m, w) in [(-1., 0.25), (0., 0.5), (1., 0.25)] {
            for p in [-0.5, 0.5] {
                sticks.push((2.3 + m * jp + p * jf, 0.5 * w));
            }
        }
        let y = measured(&ppm, 500., -11., &sticks, 1.05, 0.0003);
        let f = hetero::fit(&active, &groups, &ppm, &y, 500., 12.).unwrap();
        assert_eq!(
            f.evidence == hetero::Evidence::Resolved,
            jp > 0.,
            "{:?}",
            f.warnings
        );
        for (i, j) in [jp, jf].into_iter().enumerate() {
            assert!((f.passive[i].couplings[0].1 - j).abs() < 0.02);
            assert_eq!(f.passive_sd_hz[i][0].is_some(), j > 0.);
        }
    }
}

#[test]
fn no_splitting_claim_from_noise_underresolved_doublets_or_invalid_input() {
    let ppm: Vec<_> = (0..1024).map(|i| i as f64 / 5000.).collect();
    let mut active = system(&[(0.08, 1)], &[]);
    active.spins[0].sigma_ppm = 0.02;
    let groups = [group(1, &[(0, 2.)])];
    let fit = |y: &[f64]| hetero::fit(&active, &groups, &ppm, y, 500., 12.);
    let noise = measured(&ppm, 500., 0.1, &[], 1., 0.01);
    let f = fit(&noise).unwrap();
    assert_eq!(f.evidence, hetero::Evidence::NoSignal);
    assert!(f.lines.is_empty() && f.scale == 0.);
    for (j, width) in [(0.15, 1.2), (9., 0.12)] {
        let y = measured(
            &ppm,
            500.,
            0.1,
            &[(-0.5 * j, 0.5), (0.5 * j, 0.5)],
            width,
            0.0001,
        );
        let f = fit(&y).unwrap();
        assert_eq!(f.evidence, hetero::Evidence::Unresolved, "{:?}", f.system);
        assert_eq!(f.passive_sd_hz[0][0], None);
    }
    assert!(fit(&noise[..1000]).is_err());
    assert!(hetero::fit(&active, &groups, &ppm, &noise, 500., 0.).is_err());
    assert!(hetero::fit(&active, &[group(32, &[(0, 2.)])], &ppm, &noise, 500., 12.).is_err());
}

#[test]
fn indistinguishable_passive_labels_are_not_magnitude_assignments() {
    let ppm: Vec<_> = (0..1024).map(|i| i as f64 / 5000.).collect();
    let mut active = system(&[(0.08, 1)], &[]);
    active.spins[0].sigma_ppm = 0.02;
    let groups = [group(1, &[(0, 0.)]), group(1, &[(0, 2.)])];
    let y = measured(
        &ppm,
        500.,
        0.1,
        &[(-13., 0.25), (-7., 0.25), (7., 0.25), (13., 0.25)],
        1.1,
        0.0001,
    );
    let f = hetero::fit(&active, &groups, &ppm, &y, 500., 12.).unwrap();
    assert!(f.relative_error < 0.02);
    assert_eq!(f.evidence, hetero::Evidence::Unresolved);
    assert!(f.passive_sd_hz.iter().flatten().all(Option::is_none));
}
