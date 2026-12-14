use renmr::{
    spin::heteronuclear::{self as spin, Evidence},
    structure::{heteronuclear::model, parse_unlaid},
};

#[test]
fn two_similar_splittings_can_be_resolved_without_identifying_either_group() {
    // One P–F and one P–H. Their exchange leaves a doublet of doublets
    // invariant, including when the two inner lines are closer than a FWHM.
    let m = parse_unlaid("[PH](F)C").unwrap();
    let mhz = 162.;
    let ppm: Vec<_> = (0..8192).map(|i| (i as f64 - 4096.) * 0.25 / mhz).collect();
    let mut t = model(&m, "31P", &ppm, mhz).unwrap();
    assert_eq!(t.passive_nuclei, ["19F", "1H"]);
    for (j, k) in [(99., 97.), (519., 143.), (147., 0.)] {
        let y: Vec<f64> = ppm
            .iter()
            .map(|x| {
                [-0.5, 0.5]
                    .into_iter()
                    .flat_map(|a| [-0.5, 0.5].map(|b| a * j + b * k))
                    .map(|d| 1. / (1. + ((x * mhz - 7.22 - d) / 1.41).powi(2)))
                    .sum()
            })
            .collect();
        let fit = spin::fit(&t.active, &t.passive, &ppm, &y, mhz, t.passive_sigma_hz).unwrap();
        assert!(fit.relative_error < 0.01);
        assert_eq!(fit.evidence, Evidence::Unresolved, "{j} {k}");
        assert!(fit.passive_sd_hz.iter().flatten().all(Option::is_none));
        assert!(fit.warnings.iter().any(|s| s.contains("exchange")));
        // External data may instead constrain the two groups to
        // non-overlapping magnitudes. Retain that distinct hypothesis.
        if j == 519. {
            t.passive[0].couplings[0].1 = 520.;
            t.passive[1].couplings[0].1 = 145.;
            let fit = spin::fit(&t.active, &t.passive, &ppm, &y, mhz, 10.).unwrap();
            assert_eq!(fit.evidence, Evidence::Resolved);
            assert!((fit.passive[0].couplings[0].1 - j).abs() < 0.01);
            for group in &mut t.passive {
                group.couplings[0].1 = 0.;
            }
        }
    }
}

#[test]
fn a_bond_only_stereocenter_can_break_pf2_equivalence() {
    let drawing = r#"{"atoms":[{"id":1,"element":"C"},{"id":2,"element":"C"},{"id":3,"element":"Cl"},
        {"id":4,"element":"P"},{"id":5,"element":"F"},{"id":6,"element":"F"}],
        "bonds":[{"a":1,"b":2,"order":1},{"a":2,"b":3,"order":1,"display":"wedge"},
        {"a":2,"b":4,"order":1},{"a":4,"b":5,"order":1},{"a":4,"b":6,"order":1}]}"#;
    let ppm: Vec<_> = (0..64).map(|i| i as f64).collect();
    for mark in ["wedge", "hash", "wavy"] {
        let m = parse_unlaid(&drawing.replace("wedge", mark)).unwrap();
        assert!(model(&m, "19F", &ppm, 376.).is_err());
    }
    let mut m = parse_unlaid("CC(Cl)P(F)F").unwrap();
    // V2000 encodes wedges on single bonds even with zero atom parity.
    m.bonds[1].stereo = "1".into();
    assert!(model(&m, "31P", &ppm, 162.).is_err());
    let mut m = parse_unlaid("CC(Cl)Br.CP(F)F").unwrap();
    m.bonds[1].stereo = "6".into();
    assert!(model(&m, "31P", &ppm, 162.).is_ok());
}

#[test]
fn wide_noise_allowance_cannot_hide_an_unrelated_peak() {
    let mol = parse_unlaid("CP(F)C").unwrap();
    let mhz = 162.;
    let ppm: Vec<_> = (-4096..4096).map(|i| i as f64 * 0.5 / mhz).collect();
    let mut seed = 671321u64;
    let mut uniform = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 11) as f64 + 0.5) / 9007199254740992.
    };
    let y: Vec<_> = ppm
        .iter()
        .map(|p| {
            let noise = (-2. * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos();
            let line = |hz: f64| 1. / (1. + ((p * mhz - hz) / 2.0_f64).powi(2));
            noise + 12. * (line(-50.) + line(50.)) + 9. * line(350.)
        })
        .collect();
    let fit = |r: std::ops::Range<usize>| {
        let m = model(&mol, "31P", &ppm[r.clone()], mhz).unwrap();
        spin::fit(
            &m.active,
            &m.passive,
            &ppm[r.clone()],
            &y[r],
            mhz,
            m.passive_sigma_hz,
        )
        .unwrap()
    };
    let isolated = fit(3836..4357);
    assert_eq!(isolated.evidence, Evidence::Resolved);
    assert!((isolated.passive[0].couplings[0].1 - 100.).abs() < 1.);
    let wide = fit(0..ppm.len());
    assert!(wide.relative_error > 0.8);
    assert!(wide.poor_window && !isolated.poor_window);
    assert_eq!(wide.evidence, Evidence::Unresolved);
    assert_eq!(wide.passive_sd_hz[0][0], None);
}
