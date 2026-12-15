//! Fresh whole-spectrum assignment with an overlapping singlet and an AB pair.
//! Only the measured grid, field and connectivity reach the solver.
use renmr::{
    spin::{Coupling, ProtonAssignment, Spin, System, assign_protons, simulate},
    structure::parse,
};

fn sample(mhz: f64, gap: f64, j: [f64; 3], width: f64, singlet: f64) -> (Vec<f64>, Vec<f64>) {
    let delta = 0.5 * gap / mhz;
    let truth = System {
        spins: [
            (1.218, 3),
            (5.102, 1),
            (3.42 - delta, 1),
            (singlet, 3),
            (2.078, 3),
            (3.42 + delta, 1),
        ]
        .map(|(ppm, count)| Spin {
            ppm,
            count,
            sigma_ppm: 0.,
            pinned: false,
            copies: 1,
        })
        .to_vec(),
        couplings: [(0, 1, 6.3), (1, 2, j[0]), (1, 5, j[1]), (2, 5, j[2])]
            .map(|(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .to_vec(),
        linewidth_hz: width,
    };
    let ppm: Vec<_> = (0..=24000).map(|i| 8. - i as f64 / 3000.).collect();
    let mut y = simulate(&truth, &ppm, mhz).unwrap();
    let mut seed = 6891_u32;
    for value in &mut y {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        *value += 0.001 * (seed as f64 / f64::from(u32::MAX) - 0.5);
    }
    (ppm, y)
}

#[test]
fn resolved_pair_uses_one_parent_and_two_vicinal_couplings() {
    for (smiles, parent, mhz, gap, j, width, singlet) in [
        ("CC(COC)OC(=O)C", 3, 400., 16., [4.1, 5.9, -10.7], 1.1, 3.37),
        ("COCC(C)OC(C)=O", 3, 500., 40., [7.6, 4.4, -11.3], 1.0, 3.37),
        ("CC(=O)OC(C)COC", 7, 400., 8., [4.3, 6.7, -10.5], 1.05, 3.37),
        // Broad lines. One AB transition sits under the methoxy singlet.
        (
            "CC(COC)OC(=O)C",
            3,
            400.,
            23.4,
            [3.5, 6.7, -11.4],
            2.25,
            3.394,
        ),
        // A singlet over one AB transition, then just outside the pair.
        (
            "CC(COC)OC(=O)C",
            3,
            300.,
            57.,
            [5.3, 5.5, -13.6],
            0.82,
            3.334,
        ),
        ("CC(COC)OC(=O)C", 3, 500., 44., [4., 8., -13.], 1.5, 3.33),
    ] {
        let mol = parse(smiles).unwrap();
        let (mut ppm, mut y) = sample(mhz, gap, j, width, singlet);
        if mhz == 500. {
            ppm.reverse();
            y.reverse();
        }
        let ProtonAssignment::Whole { prediction, fit } =
            assign_protons(&mol, &ppm, &y, mhz, || false).unwrap()
        else {
            panic!("Expected a whole-trace fit")
        };
        let mut pair: Vec<_> = prediction
            .atom_ids
            .iter()
            .enumerate()
            .filter_map(|(i, ids)| (ids[0] == parent).then_some(i))
            .collect();
        pair.sort_by(|&a, &b| fit.system.spins[a].ppm.total_cmp(&fit.system.spins[b].ppm));
        assert_eq!(pair.len(), 2, "{smiles} {fit:?}", fit = fit.system);
        assert_eq!(fit.system.spins.iter().map(|s| s.count).sum::<usize>(), 12);
        assert!(
            !fit.poor_match && fit.relative_error < 0.02,
            "{smiles} {}",
            fit.relative_error
        );
        for (k, &i) in pair.iter().enumerate() {
            let center = 3.42 + (k as f64 - 0.5) * gap / mhz;
            assert!((fit.system.spins[i].ppm - center).abs() * mhz < 0.2);
            for link in fit.system.couplings.iter().filter(|c| c.a == i || c.b == i) {
                let expected = if pair.contains(&link.a) && pair.contains(&link.b) {
                    j[2]
                } else {
                    j[k]
                };
                assert!(
                    (link.hz - expected).abs() < 0.35,
                    "{smiles} {link:?} {expected}"
                );
            }
        }
    }
}

#[test]
fn an_extra_singlet_does_not_justify_a_split() {
    let mol = parse("CC(COC)OC(=O)C").unwrap();
    let (ppm, mut y) = sample(400., 0., [5.8, 5.8, -11.], 1., 3.37);
    for (x, v) in ppm.iter().zip(&mut y) {
        *v += 0.32 / (1. + (800. * (x - 3.455)).powi(2));
    }
    let ProtonAssignment::Whole { fit, .. } =
        assign_protons(&mol, &ppm, &y, 400., || false).unwrap()
    else {
        panic!("Expected a whole-trace fit")
    };
    assert_eq!(fit.system.spins[2].count, 2);
    assert!(
        fit.unexplained_ppm
            .iter()
            .any(|&p| (p - 3.455).abs() < 0.001)
    );
}

#[test]
fn unresolved_ab_inner_lines_stay_pooled_with_impurities() {
    let mol = parse("CC(COC)OC(=O)C").unwrap();
    let (ppm, mut y) = sample(400., 2., [5., 5., -12.], 1.1, 3.37);
    for (x, v) in ppm.iter().zip(&mut y) {
        for p in [3.35, 3.393, 3.44, 3.456] {
            *v += 0.09 / (1. + (800. * (x - p)).powi(2));
        }
    }
    let ProtonAssignment::Whole { fit, .. } =
        assign_protons(&mol, &ppm, &y, 400., || false).unwrap()
    else {
        panic!("Expected a whole-trace fit")
    };
    assert_eq!(fit.system.spins[2].count, 2);
}

#[test]
fn a_ch2_like_overlay_does_not_replace_the_equivalent_pair() {
    let mol = parse("CC(COC)OC(=O)C").unwrap();
    let (ppm, mut y) = sample(400., 0., [5.1, 5.1, -11.4], 2.25, 3.394);
    let (_, alternative) = sample(400., 23.4, [3.5, 6.7, -11.4], 2.25, 3.0);
    // Add local extra lines, with no corresponding change at the methine.
    for ((v, extra), &p) in y.iter_mut().zip(alternative).zip(&ppm) {
        *v += 0.4 * extra * (-((p - 3.42) / 0.12).powi(4)).exp();
    }
    let ProtonAssignment::Whole { fit, .. } =
        assign_protons(&mol, &ppm, &y, 400., || false).unwrap()
    else {
        panic!()
    };
    assert_eq!(fit.system.spins[2].count, 2);
}
