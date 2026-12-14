use renmr::{
    spin::heteronuclear::{self as spin, Evidence},
    structure::{
        heteronuclear::{Model, model},
        parse_unlaid,
    },
};

fn hypothesis(smiles: &str, channel: &str) -> Result<Model, String> {
    let m = parse_unlaid(smiles)?;
    let ppm: Vec<_> = (0..1024).map(|i| 10. - i as f64 / 512.).collect();
    model(&m, channel, &ppm, 400.)
}

#[test]
fn pf6_both_directions_fit_without_reference_shifts_or_j() {
    let m = parse_unlaid("[Na+].[P-](F)(F)(F)(F)(F)F").unwrap();
    for (channel, mhz, carrier, span, count, passive) in [
        ("31P", 162., -130., 11000., 1, 6),
        ("19F", 376., -86., 12000., 6, 1),
    ] {
        let ppm: Vec<_> = (0..16384)
            .map(|i| carrier + (0.5 - i as f64 / 16384.) * span / mhz)
            .collect();
        let model = model(&m, channel, &ppm, mhz).unwrap();
        assert_eq!(model.revision, m.revision);
        assert_eq!(model.active.spins[0].count, count);
        assert_eq!(model.passive[0].count, passive);
        assert_eq!(model.passive[0].couplings, [(0, 0.)]);
        assert!(model.warnings.iter().any(|w| w.contains("Disconnected")));
        assert!(model.warnings.iter().any(|w| w.contains("Decoupling")));
        assert!(!model.requires_window);
        let (p, f) = (vec![2], vec![3, 4, 5, 6, 7, 8]);
        if channel == "31P" {
            assert_eq!(model.active_ids, p);
            assert_eq!(model.passive_ids, [f]);
            assert_eq!(model.passive_nuclei, ["19F"]);
        } else {
            assert_eq!(model.active_ids, f);
            assert_eq!(model.passive_ids, [p]);
            assert_eq!(model.passive_nuclei, ["31P"]);
        }
        // Independent sampled Lorentzian sticks with a displaced center.
        let weights: &[f64] = if channel == "31P" {
            &[1., 6., 15., 20., 15., 6., 1.]
        } else {
            &[1., 1.]
        };
        let y: Vec<_> = ppm
            .iter()
            .map(|x| {
                weights
                    .iter()
                    .enumerate()
                    .map(|(i, h)| {
                        let gap = (i as f64 - 0.5 * passive as f64) * 697.3;
                        h / (1. + (((x - carrier) * mhz + 1453. - gap) / 2.1).powi(2))
                    })
                    .sum::<f64>()
            })
            .collect();
        let fit = spin::fit(
            &model.active,
            &model.passive,
            &ppm,
            &y,
            mhz,
            model.passive_sigma_hz,
        )
        .unwrap();
        assert_eq!(fit.evidence, Evidence::Resolved, "{:?}", fit.warnings);
        assert_eq!(fit.lines.len(), passive + 1);
        assert!((fit.lines.iter().map(|l| l.intensity).sum::<f64>() - count as f64).abs() < 1e-9);
        assert!((fit.passive[0].couplings[0].1 - 697.3).abs() < 0.01);
        assert!(((fit.system.spins[0].ppm - carrier) * mhz + 1453.).abs() < 0.01);
    }
}

#[test]
fn phosphorus_fluorides_and_two_passive_sets_keep_their_counts() {
    for (smiles, count) in [
        ("[31P]([19F])(F)F", 3),
        ("CP(F)F", 2),
        ("CP(C)F", 1),
        ("OP(=O)(F)F", 2),
        ("[Pt]P(F)(F)F", 3),
    ] {
        let f = hypothesis(smiles, "¹⁹F").unwrap();
        let p = hypothesis(smiles, "P31").unwrap();
        assert_eq!(f.active.spins[0].count, count);
        assert_eq!(f.passive[0].count, 1);
        assert_eq!(p.passive[0].count, count);
        assert_eq!(p.passive_ids[0], f.active_ids);
        assert_eq!(f.passive_ids[0], p.active_ids);
    }
    let ph = hypothesis("[PH2]F", "31P").unwrap();
    assert_eq!(ph.passive_nuclei, ["19F", "1H"]);
    assert_eq!(ph.passive[1].count, 2);
    assert_eq!(ph.passive_ids, [vec![2], vec![1]]);
    let labelled = hypothesis("[H][31P](F)C", "31P").unwrap();
    assert_eq!(labelled.active_ids, [2]);
    assert_eq!(labelled.passive_ids, [vec![3], vec![1]]);
}

#[test]
fn a_unique_metal_hydride_uses_its_own_window_and_ion() {
    for (smiles, hydride, phosphorus) in [
        ("[RuH]P(C)(C)C", 1, 2),
        ("[H-][Pt]P(C)(C)C", 1, 3),
        ("[H][Rh]P(C)(C)C.[P-](F)(F)(F)(F)(F)F", 1, 3),
    ] {
        let h = hypothesis(smiles, "1H").unwrap();
        assert_eq!(h.active_ids, [hydride]);
        assert_eq!(h.passive_ids, [vec![phosphorus]]);
        assert_eq!(h.passive_nuclei, ["31P"]);
        assert!(h.requires_window);
        assert!(h.warnings.iter().any(|w| w.contains("Metal isotope")));
        assert!(h.warnings.iter().any(|w| w.contains("isolated hydride")));
    }
    let p = hypothesis("[H][Rh]P(C)(C)C", "31P").unwrap();
    assert_eq!(p.passive_ids, [vec![1]]);
    assert!(!p.requires_window);
    let f = hypothesis("[F-][Pt]P(C)(C)C", "19F").unwrap();
    assert_eq!(f.passive_ids, [vec![3]]);
    assert_eq!(f.active_ids, [1]);
    let ph = hypothesis("[H][Pt]P(F)(F)F", "31P").unwrap();
    assert_eq!(ph.passive_nuclei, ["19F", "1H"]);
    assert_eq!(ph.passive_ids, [vec![4, 5, 6], vec![1]]);
}

#[test]
fn disconnected_counterions_are_filtered_by_observed_nucleus() {
    let ions = "[P+](C)(C)(C)C.[P-](F)(F)(F)(F)(F)F";
    let f = hypothesis(ions, "19F").unwrap();
    assert_eq!(f.active.spins[0].count, 6);
    assert_eq!(f.passive_ids, [vec![6]]);
    assert!(hypothesis(ions, "31P").unwrap_err().contains("fragments"));
    assert!(hypothesis("[F-].P(C)(C)C", "19F").is_err());
}

#[test]
fn unsupported_structures_fail_before_optimizing_a_spectrum() {
    assert!(
        hypothesis("[Pd]P(C)(C)C", "1H")
            .unwrap_err()
            .contains("metal–H")
    );
    for (smiles, nucleus) in [
        ("[Pd]P(C)(C)C", "31P"),
        ("[PtH2]P(C)(C)C", "1H"),
        ("[PtH](P(C)(C)C)P(C)(C)C", "1H"),
        ("[PtH][Pd]P(C)(C)C", "1H"),
        ("[2H][Pt]P(C)(C)C", "1H"),
        ("[195PtH]P(C)(C)C", "1H"),
        ("[13CH3]P(C)F", "31P"),
        ("P(F)(F)(F)(F)F", "19F"),
        ("[Pt](F)(F)P(C)(C)C", "19F"),
        ("[Pt](F)P(C)(C)F", "19F"),
        ("FP(C)CF", "19F"),
        ("[P-](F)(F)(F)(F)(F)F", "13C"),
        ("[P-](F)(F)(F)(F)(F)F", "31P{1H}"),
    ] {
        parse_unlaid(smiles).unwrap();
        assert!(hypothesis(smiles, nucleus).is_err(), "{smiles} {nucleus}");
    }
}

#[test]
fn isolated_hydride_window_keeps_drawing_ids_and_distinguishes_a_decoupled_control() {
    let drawing = r#"{"atoms":[{"id":81,"element":"Ru"},{"id":14,"element":"P","isotope":31},
        {"id":55,"element":"C"},{"id":17,"element":"C"},{"id":23,"element":"C"},
        {"id":29,"element":"H"}],"bonds":[{"a":14,"b":81,"order":1},
        {"a":14,"b":55,"order":1},{"a":14,"b":17,"order":1},{"a":14,"b":23,"order":1},
        {"a":81,"b":29,"order":1}]}"#;
    let m = parse_unlaid(drawing).unwrap();
    let ppm: Vec<_> = (0..2048)
        .map(|i| -11. + (i as f64 - 1024.) / 5000.)
        .collect();
    let h = model(&m, "1H", &ppm, 500.).unwrap();
    assert_eq!(h.active_ids, [29]);
    assert_eq!(h.passive_ids, [vec![14]]);
    assert!(h.requires_window);
    for j in [0., 24.72] {
        let y: Vec<_> = ppm
            .iter()
            .map(|x| {
                [-0.5, 0.5]
                    .iter()
                    .map(|m| {
                        let d = (x + 11.) * 500. - 32.1 - m * j;
                        1. / (1. + (d / 0.56).powi(2))
                    })
                    .sum::<f64>()
            })
            .collect();
        let f = spin::fit(&h.active, &h.passive, &ppm, &y, 500., h.passive_sigma_hz).unwrap();
        assert_eq!(f.evidence == Evidence::Resolved, j > 0.);
        assert!((f.passive[0].couplings[0].1 - j).abs() < 0.005);
    }
}
