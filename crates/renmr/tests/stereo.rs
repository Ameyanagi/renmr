use renmr::{
    Axis,
    spin::{self, Fit},
    structure::{Conformer, Molecule, Prediction, parse},
};
use std::{collections::BTreeMap, f64::consts::TAU};

fn axis() -> Axis {
    Axis {
        nucleus: "1H".into(),
        frequency_mhz: 400.,
        width_hz: 2000.,
        center_ppm: 2.,
        points: 8192,
        ..Default::default()
    }
}

// Two tetrahedral CH centers, rotation about x. The explicit H version
// has a different drawing ID sequence but the same physical geometry.
fn model(theta: f64, explicit: bool) -> Molecule {
    let mut m = parse(if explicit {
        "ClC([H])(Br)C([H])(Cl)Br"
    } else {
        "ClC(Br)C(Cl)Br"
    })
    .unwrap();
    let mut c = Conformer {
        weight: 1.,
        xyz: BTreeMap::new(),
        hydrogens: BTreeMap::new(),
    };
    let ids = if explicit {
        [[2, 3, 1, 4], [5, 6, 7, 8]]
    } else {
        [[2, 0, 1, 3], [4, 0, 5, 6]]
    };
    for (side, [parent, h, cl, br]) in ids.into_iter().enumerate() {
        let x = side as f64 * 1.54;
        c.xyz.insert(parent, [x, 0., 0.]);
        for (i, (id, length)) in [(h, 1.09), (cl, 1.77), (br, 1.94)].into_iter().enumerate() {
            let a = i as f64 * TAU / 3. + side as f64 * theta.to_radians();
            let r = length * (8f64).sqrt() / 3.;
            let point = [
                x + (2. * side as f64 - 1.) * length / 3.,
                r * a.cos(),
                r * a.sin(),
            ];
            if id == 0 {
                c.hydrogens.insert(parent, vec![point]);
            } else {
                c.xyz.insert(id, point);
            }
        }
    }
    m.conformers.push(c);
    m
}

fn fit(p: &Prediction) -> Fit {
    let a = axis();
    let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
    let measured = spin::simulate(&p.system, &ppm, a.frequency_mhz).unwrap();
    spin::fit(&p.system, &ppm, &measured, a.frequency_mhz).unwrap()
}

fn pair(m: &Molecule, hz: f64) -> (Prediction, Fit) {
    let mut p = m.predict("1H").unwrap();
    for (s, ppm) in p.system.spins.iter_mut().zip([1., 3.]) {
        s.ppm = ppm;
        s.pinned = true;
    }
    // A user-supplied start and prior may disagree with the conformers.
    p.system.couplings[0].hz = hz;
    let f = fit(&p);
    (p, f)
}

#[test]
fn compare_a_simulated_fit_with_geometry_without_reusing_the_prior() {
    for explicit in [true, false] {
        let m = model(180., explicit);
        for hz in [14., -14., 4., -4.] {
            let (p, f) = pair(&m, hz);
            let checks = m.karplus_review(&p, &f, &axis());
            let c = &checks[0];
            assert_eq!(c.sites, [0, 1]);
            assert_eq!(c.parents, if explicit { [2, 5] } else { [2, 4] });
            assert!((c.expected_hz.unwrap() - 14.).abs() < 1e-8);
            assert!((c.fitted_hz - hz).abs() < 0.05);
            assert!((c.delta_hz.unwrap() - (hz.abs() - 14.)).abs() < 0.05);
            assert_eq!(c.review, hz.abs() == 4., "{c:?}");
            assert!(c.note.contains("prior"));
        }
    }
}

#[test]
fn population_weights_apply_to_each_j_and_ambiguous_populations_cannot_flag_stereo() {
    let mut m = model(180., false);
    let mut other = model(90., false).conformers.pop().unwrap();
    other.weight = 3.;
    m.conformers.push(other);
    m.conformers.push(Conformer {
        xyz: BTreeMap::new(),
        hydrogens: BTreeMap::new(),
        weight: 0.,
    });
    let (p, f) = pair(&m, 12.);
    let checks = m.karplus_review(&p, &f, &axis());
    assert_eq!(checks[0].conformers, 2);
    assert!((checks[0].expected_hz.unwrap() - 4.25).abs() < 1e-8);
    assert!(!checks[0].review);
    assert!(checks[0].note.contains("weights"));
    m.conformers[2].weight = 1.;
    assert!(m.karplus_review(&p, &f, &axis())[0].expected_hz.is_none());
}

#[test]
fn no_stereo_from_smiles_alkenes_or_flat_or_incomplete_coordinates() {
    for smiles in ["ClC(Br)C(Cl)Br", "ClC=CCl"] {
        let m = parse(smiles).unwrap();
        let (p, f) = pair(&m, 4.);
        let c = &m.karplus_review(&p, &f, &axis())[0];
        assert!(!c.review && c.expected_hz.is_none() && !c.note.is_empty());
    }
    let mut m = model(180., false);
    let (p, f) = pair(&m, 4.);
    for xyz in m.conformers[0].xyz.values_mut() {
        xyz[2] = 0.;
    }
    assert!(m.karplus_review(&p, &f, &axis())[0].expected_hz.is_none());
    m.conformers[0].hydrogens.clear();
    assert!(m.karplus_review(&p, &f, &axis())[0].expected_hz.is_none());
    m.revision = "edited".into();
    assert!(m.karplus_review(&p, &f, &axis()).is_empty());
}

#[test]
fn pooled_or_split_hydrogens_do_not_assign_stereospecific_labels() {
    let m = parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol")).unwrap();
    let mut p = m.predict("1H").unwrap();
    let f = fit(&p);
    let c = &m.karplus_review(&p, &f, &axis())[0];
    assert_eq!(c.pairs, 6);
    assert!((6.5..7.5).contains(&c.expected_hz.unwrap()));
    assert!(!c.review && c.note.contains("Methyl"));
    let mut start = p.system.clone();
    p.split_proton_pair(2, &mut start).unwrap();
    p.system = start;
    let f = fit(&p);
    let checks = m.karplus_review(&p, &f, &axis());
    assert_eq!(checks.len(), 3);
    assert!(checks.iter().all(|c| !c.review && c.expected_hz.is_none()));
}

#[test]
fn review_requires_supported_resolved_splitting_and_a_free_fit() {
    let m = model(180., false);
    let (p, base) = pair(&m, 4.);
    for kind in [
        "weak",
        "overlap",
        "width",
        "sampling",
        "fixed",
        "clustered",
        "poor",
    ] {
        let mut f = base.clone();
        let mut a = axis();
        match kind {
            "weak" => f.support[1] = 0.4,
            "overlap" => f.system.spins[1].ppm = f.system.spins[0].ppm + 0.005,
            "width" => {
                f.group_widths = Some(spin::GroupWidths {
                    hz: vec![1., 3.5],
                    shared_hz: 1.,
                    shared_error: 0.1,
                    limited: vec![false, false],
                })
            }
            "sampling" => a.points = 500,
            "fixed" => f.system.couplings[0].sigma_hz = 0.,
            "clustered" => f.clustered = true,
            _ => f.poor_match = true,
        }
        let c = &m.karplus_review(&p, &f, &a)[0];
        assert!(!c.review && c.expected_hz.is_some(), "{kind}: {c:?}");
    }
}

#[test]
fn clipping_toward_geometry_cannot_create_a_marginal_flag() {
    let m = model(180., true);
    let a = axis();
    let grid: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
    for sign in [-1., 1.] {
        for (prior, sigma, actual, warn) in [
            (6.4, 1., 10.05, false),
            (9.8, 0.03, 10.1, false),
            (9.25, 0.03, 9.5, true),
            (7.5, 1., 3.85, true),
            (4., 1.8, 4., true),
        ] {
            let (p, _) = pair(&m, sign * prior);
            let mut base = p.system.clone();
            base.couplings[0].sigma_hz = sigma;
            let mut generator = base.clone();
            generator.couplings[0].hz = sign * actual;
            let data = spin::simulate(&generator, &grid, a.frequency_mhz).unwrap();
            let mut start = base.clone();
            if sigma == 1. {
                start.couplings[0].hz = sign * (actual + if actual < prior { 0.5 } else { -0.5 });
            }
            let f =
                spin::fit_from_with_cancel(&base, &start, &grid, &data, a.frequency_mhz, || false)
                    .unwrap();
            let c = &m.karplus_review(&p, &f, &a)[0];
            assert_eq!(c.review, warn, "{c:?}");
            if sigma == 1. {
                assert!(c.note.contains("limit"), "{c:?}");
            }
        }
    }
}

#[test]
fn a_large_residual_at_one_member_of_a_pair_can_hide_in_the_union() {
    let m = model(180., true);
    let a = axis();
    let mut grid: Vec<_> = (100..a.points - 100).map(|i| a.ppm(i)).collect();
    grid.reverse();
    let (p, _) = pair(&m, 4.);
    let mut y = spin::simulate(&p.system, &grid, a.frequency_mhz).unwrap();
    // A third line lies between the peaks of the first doublet.
    for (v, &ppm) in y.iter_mut().zip(&grid) {
        let offset = (ppm - 1.) * a.frequency_mhz;
        *v += 0.80 * std::f64::consts::FRAC_1_PI / (1. + 4. * offset.powi(2));
    }
    let f = spin::fit(&p.system, &grid, &y, a.frequency_mhz).unwrap();
    let c = &m.karplus_review(&p, &f, &a)[0];
    assert!(f.site_error.unwrap() < 0.35 && f.support.iter().all(|&s| s > 0.7));
    assert!(!c.review && c.note.contains("site window"), "{c:?}");
}

#[test]
fn retained_start_outside_the_search_interval_cannot_flag_stereo() {
    let m = model(180., true);
    let a = axis();
    let grid: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
    for sign in [-1., 1.] {
        let (p, _) = pair(&m, sign * 12.);
        let mut prior = p.system.clone();
        prior.couplings[0].sigma_hz = 1.;
        let mut start = prior.clone();
        start.couplings[0].hz = sign * 6.;
        let data = spin::simulate(&start, &grid, a.frequency_mhz).unwrap();
        let f = spin::fit_from_with_cancel(&prior, &start, &grid, &data, a.frequency_mhz, || false)
            .unwrap();
        let c = &m.karplus_review(&p, &f, &a)[0];
        assert!(
            !c.review && c.note.contains("outside the search interval"),
            "{c:?}"
        );
    }
}
