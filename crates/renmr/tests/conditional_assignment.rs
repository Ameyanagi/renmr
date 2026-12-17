use renmr::spin::{Coupling, Spin, System, refine_assignment_with_cancel, simulate_voigt};

fn grid(mhz: f64) -> Vec<f64> {
    (0..4096)
        .map(|i| 2. + (390. - i as f64 * 0.2) / mhz)
        .collect()
}

fn network(mhz: f64, center: f64, offsets: [f64; 4], js: [f64; 4], singlet: Option<f64>) -> System {
    let spin = |x, count| Spin {
        ppm: center + x / mhz,
        count,
        copies: 1,
        sigma_ppm: 0.08,
        pinned: false,
    };
    let mut spins = offsets.map(|x| spin(x, 1)).to_vec();
    if let Some(x) = singlet {
        spins.push(spin(x, 15));
    }
    System {
        spins,
        couplings: [(0, 1), (0, 2), (1, 2), (2, 3)]
            .into_iter()
            .zip(js)
            .map(|((a, b), hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 3.8,
            })
            .collect(),
        linewidth_hz: 1.1,
    }
}

#[test]
fn unmodeled_and_independent_singlets_do_not_replace_the_weak_network() {
    let mhz = 600.;
    let ppm = grid(mhz);
    let truth = network(
        mhz,
        2.,
        [-1.535, 14.686, 123.295, 193.403],
        [-12.117, 5.219, 10.066, 6.526],
        Some(-235.),
    );
    let observed = simulate_voigt(&truth, &ppm, mhz, 0.24).unwrap();
    for modeled in [true, false] {
        let prior = network(
            mhz,
            2.,
            [-11.058, 23.729, 113.577, 198.106],
            [-12.534, -6.792, 8.74, 6.159],
            modeled.then_some(-241.),
        );
        let fit =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &observed, mhz, || false).unwrap();
        assert_eq!(fit.system.spins.len(), prior.spins.len());
        for (s, t) in fit.system.spins.iter().zip(&truth.spins) {
            assert!(
                (s.ppm - t.ppm).abs() * mhz < 0.15,
                "{modeled} {:?}",
                fit.system
            );
        }
        for (j, t) in fit.system.couplings.iter().zip(&truth.couplings) {
            assert!((j.hz - t.hz).abs() < 0.25, "{modeled} {j:?}");
        }
        assert!(fit.gaussian_fraction > 0.1);
        assert!(fit.site_error.unwrap() < 0.05);
        for ((y, s), r) in observed.iter().zip(&fit.simulated).zip(&fit.residual) {
            assert!((y - s - r).abs() < 1e-10);
        }
        if modeled {
            assert!(fit.relative_error < 0.01);
        } else {
            assert!(fit.relative_error > 0.95 && fit.poor_match);
            assert!(
                fit.unexplained_ppm
                    .iter()
                    .any(|p| (p - truth.spins[4].ppm).abs() * mhz < 1.)
            );
        }
    }
}

#[test]
fn moment_seed_keeps_outer_lines_of_an_apparently_collapsed_pair() {
    // Four-spin challenge, seed 28. At the trapped starting separation
    // the short scoring window omits two transitions worth ~0.12 H.
    let mhz = 500.;
    let center = 1.99908213212993;
    let ppm = grid(mhz);
    let prior = network(
        mhz,
        center,
        [-7.219, 20.668, 103.537, 194.556],
        [-13.269, -6.125, 8.490, 5.152],
        Some(-221.459),
    );
    let mut truth = network(
        mhz,
        center,
        [-0.716, 13.677, 120.624, 193.762],
        [-12.025, 4.765, 9.998, 6.169],
        Some(-235.),
    );
    truth.linewidth_hz = 1.2031146733323113;
    let mut observed = simulate_voigt(&truth, &ppm, mhz, 0.).unwrap();
    // Keep exactly the same noise state as that trial, independent of
    // the random draws used to generate its original priors.
    let mut state = 3_359_715_668_676_973_375_u64;
    let mut noise = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 32) as f64 + 0.5) / 2147483648. - 1.
    };
    let mut coupled = truth.clone();
    coupled.spins.pop();
    let scale = simulate_voigt(&coupled, &ppm, mhz, 0.)
        .unwrap()
        .into_iter()
        .fold(0., f64::max)
        * 0.0015;
    for y in &mut observed {
        *y += scale * (noise() + noise() + noise());
    }
    let fit =
        refine_assignment_with_cancel(&prior, &prior, &ppm, &observed, mhz, || false).unwrap();
    for (s, t) in fit.system.spins.iter().zip(&truth.spins) {
        assert!((s.ppm - t.ppm).abs() * mhz < 0.1, "{s:?}");
    }
    for (j, t) in fit.system.couplings.iter().zip(&truth.couplings) {
        assert!((j.hz - t.hz).abs() < 0.1, "{j:?}");
    }
}
