use renmr::spin::{Coupling, Spin, System, refine_assignment_with_cancel, simulate};

#[test]
fn recovers_roofed_pair_with_both_priors_on_the_same_side() {
    let mhz = 500.;
    let site = |hz, count| Spin {
        ppm: 2. + hz / mhz,
        count,
        copies: 1,
        sigma_ppm: 0.08,
        pinned: false,
    };
    let pair = System {
        spins: vec![site(0., 1), site(15., 1)],
        couplings: vec![Coupling {
            a: 0,
            b: 1,
            hz: -12.,
            sigma_hz: 2.5,
        }],
        linewidth_hz: 1.2,
    };
    let mut prior = pair.clone();
    prior.spins = vec![site(21., 1), site(27., 1)];
    prior.couplings[0].hz = -13.5;
    prior.linewidth_hz = 1.1;
    for foreign in [false, true] {
        let mut ppm: Vec<_> = (0..4096)
            .map(|i| 2. + (390. - i as f64 * 0.2) / mhz)
            .collect();
        let mut sample = pair.clone();
        if foreign {
            ppm.reverse();
            sample.spins.push(site(-235., 9));
        }
        let data = simulate(&sample, &ppm, mhz).unwrap();
        let fit =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &data, mhz, || false).unwrap();
        let mut shifts = fit.system.spins.iter().map(|s| s.ppm).collect::<Vec<_>>();
        shifts.sort_by(f64::total_cmp);
        for (shift, expected) in shifts.iter().zip(&pair.spins) {
            assert!(
                (shift - expected.ppm).abs() * mhz < 0.1,
                "{foreign}: {shifts:?}"
            );
        }
        // The quartet gives |J|. The displayed sign should follow the prior.
        let j = fit.system.couplings[0].hz;
        assert!((j + 12.).abs() < 0.2, "{foreign}: {j}");
        assert!(fit.site_error.unwrap() < 0.05);
        if foreign {
            // The unmodeled singlet must remain unexplained.
            assert!(fit.relative_error > 0.9);
        }
    }
}

#[test]
fn recovers_resolved_triangles_with_a_wrong_relative_sign() {
    // Two ABX systems and a more strongly mixed ABC system. The weak
    // coupling starts on the wrong side of zero in each triangle.
    for (x, j, px, pj, width, mhz, bg) in [
        (
            [1.1, 14.2, 156.9],
            [-12.2, 5.2, 8.9],
            [-7., 25.5, 162.7],
            [-10.7, -6.4, 7.8],
            1.,
            400.,
            "foreign",
        ),
        (
            [1.1, 14.2, 156.9],
            [-12.2, 5.2, 8.9],
            [-7., 25.5, 162.7],
            [-10.7, -6.4, 7.8],
            1.,
            400.,
            "15H",
        ),
        (
            [1., 12.6, 159.3],
            [-12.9, 4.2, 9.6],
            [3., 9., 158.3],
            [-12.2, -5.7, 8.2],
            0.86,
            500.,
            "clean",
        ),
        (
            [0.1, 12.3, 28.4],
            [9.2, 3.5, 6.],
            [2.7, 8.6, 24.],
            [9.4, -4.8, 6.3],
            0.94,
            500.,
            "modeled",
        ),
    ] {
        let site = |hz, count| Spin {
            ppm: 2. + hz / mhz,
            count,
            copies: 1,
            sigma_ppm: 0.08,
            pinned: false,
        };
        let system = |shifts: [f64; 3], js: [f64; 3], linewidth_hz| System {
            spins: shifts.into_iter().map(|hz| site(hz, 1)).collect(),
            couplings: [(0, 1), (0, 2), (1, 2)]
                .into_iter()
                .zip(js)
                .map(|((a, b), hz)| Coupling {
                    a,
                    b,
                    hz,
                    sigma_hz: 3.8,
                })
                .collect(),
            linewidth_hz,
        };
        let mut prior = system(px, pj, 1.1);
        let mut truth = system(x, j, width);
        let count = if bg == "15H" { 15 } else { 9 };
        if bg != "clean" {
            truth.spins.push(site(-235., count));
        }
        if bg == "modeled" || bg == "15H" {
            prior.spins.push(site(-232., count));
        }
        let ppm: Vec<_> = (0..4096)
            .map(|i| 2. + (390. - 0.2 * i as f64) / mhz)
            .collect();
        let data = renmr::spin::simulate_voigt(&truth, &ppm, mhz, 0.24).unwrap();
        let fit =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &data, mhz, || false).unwrap();
        // A common permutation and a global reversal of all J are invisible.
        let mut order = [0, 1, 2];
        order.sort_by(|&a, &b| fit.system.spins[a].ppm.total_cmp(&fit.system.spins[b].ppm));
        for (i, k) in order.into_iter().enumerate() {
            assert!(
                (fit.system.spins[k].ppm - truth.spins[i].ppm).abs() * mhz < 0.15,
                "{bg}: {:?}",
                fit.system
            );
        }
        let mut signs = vec![];
        for edge in &truth.couplings {
            let pair = [order[edge.a], order[edge.b]];
            let hz = fit
                .system
                .couplings
                .iter()
                .find(|j| pair.contains(&j.a) && pair.contains(&j.b))
                .unwrap()
                .hz;
            assert!(
                (hz.abs() - edge.hz.abs()).abs() < 0.25,
                "{bg}: {:?}",
                fit.system
            );
            signs.push((hz * edge.hz).signum());
        }
        assert!(
            signs.iter().all(|&s| s == signs[0]),
            "{bg}: {:?}",
            fit.system
        );
        if bg == "foreign" {
            assert!(fit.relative_error > 0.9);
        }
        if bg == "clean" {
            // A clear spectral match still cannot override user locks.
            prior.spins[0].pinned = true;
            prior.couplings[1].sigma_hz = 0.;
            let locked =
                refine_assignment_with_cancel(&prior, &prior, &ppm, &data, mhz, || false).unwrap();
            assert_eq!(locked.system.spins[0].ppm, prior.spins[0].ppm);
            assert_eq!(locked.system.couplings[1].hz, prior.couplings[1].hz);
        }
    }
}
