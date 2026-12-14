use super::*;
use crate::{Axis, C};

#[test]
fn enumerates_unique_constitutions() {
    for (f, n, h) in [
        ("CH4", 1, 4),
        ("C2H6O", 2, 6),
        ("C4H8", 5, 8),
        ("C3H6O", 9, 6),
        ("C6H14", 5, 14),
        ("C2H7N", 2, 7),
    ] {
        let result = search(f, &[]).unwrap();
        assert_eq!(result.examined, n, "{f}");
        for c in result.candidates {
            let parsed = structure::parse_unlaid(&c.smiles).unwrap();
            assert_eq!(parsed.atoms.iter().map(|a| a.hydrogens).sum::<usize>(), h);
        }
    }
    for f in ["", "CH5", "C0H2", "C2H8", "C20H42", "CH3Cl", "C2H300"] {
        assert!(search(f, &[]).is_err(), "{f}");
    }
}

fn spectrum(name: &str, nuclei: &[&str], peaks: &[(f64, f64)]) -> Dataset {
    let axes: Vec<_> = nuclei
        .iter()
        .map(|&n| {
            let span = if n == "1H" { 10. } else { 250. };
            Axis {
                nucleus: n.into(),
                points: 500,
                width_hz: 500. * span,
                frequency_mhz: 500.,
                center_ppm: span / 2.,
                ..Axis::default()
            }
        })
        .collect();
    let mut data = vec![C::default(); axes.iter().map(|a| a.points).product()];
    let index = |axis: &Axis, x: f64| ((axis.ppm(0) - x) / axis.step_ppm()).round() as usize;
    for &(x, y) in peaks {
        let i = index(&axes[0], x) + axes.get(1).map_or(0, |a| index(a, y) * axes[0].points);
        data[i].re = 1.;
    }
    Dataset {
        experiment: name.into(),
        axes,
        data,
        processed: true,
        ..Dataset::default()
    }
}

#[test]
fn independent_evidence_distinguishes_ether_and_alcohol() {
    let proton = spectrum("1H", &["1H"], &[(1.25, 0.), (3.65, 0.), (4., 0.)]);
    let carbon = spectrum("13C", &["13C"], &[(14., 0.), (62., 0.)]);
    let cosy = spectrum(
        "cosy",
        &["1H", "1H"],
        &[(1.25, 3.65), (3.65, 1.25), (1.25, 1.25), (3.65, 6.)],
    );
    let hsqc = spectrum("hsqc", &["13C", "1H"], &[(14., 1.25), (62., 3.65)]);
    let hmbc = spectrum("hmbc", &["1H", "13C"], &[(3.65, 14.), (1.25, 62.)]);
    let spectra = [&proton, &carbon, &cosy, &hsqc, &hmbc];
    let result = search("C2H6O", &spectra).unwrap();
    let best = &result.candidates[0];
    assert_eq!(best.smiles, "OCC");
    assert_eq!(best.evidence.len(), 5);
    assert_eq!(best.evidence[2].matched, 1);
    assert!(result.warnings.iter().any(|w| w.contains("one-sided COSY")));
    assert!(best.score > 0.99);
    let wrong = check("COC", &spectra).unwrap();
    assert!(wrong.score < 0.5);
    assert!(wrong.warnings.iter().any(|w| w.contains("Poor match")));
    assert!(check("COC", &[&Dataset::default()]).is_err());
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn positional_isomer_ranking_and_conflicts() {
    use std::path::Path;
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/zenodo-24366286");
    let structures = ["Cc1cccc(-c2ccccn2)c1", "Cc1ccc(-c2ccccn2)cc1"];
    for (i, file) in [
        "4373-61-9__2-(M-tolyl)pyridine__PROTON__CDCl3__10__0.dx",
        "4467-06-5__2-(4-Methylphenyl)pyridine__PROTON__CDCl3__10__0.dx",
    ]
    .iter()
    .enumerate()
    {
        let raw = crate::open(&root.join(file)).unwrap();
        let data = process::process(&raw, &Default::default()).unwrap();
        let r = rank(&structures, &[&data]).unwrap();
        assert_eq!(r.candidates[0].smiles, structures[i]);
        let gap = r.candidates[0].score - r.candidates[1].score;
        assert!(gap > 0.);
        assert_eq!(
            r.warnings.iter().any(|w| w.contains("Ambiguous")),
            gap < 0.05
        );
        assert!(
            !r.candidates[0]
                .warnings
                .iter()
                .any(|w| w.contains("Poor match"))
        );
        let wrong = check(structures[1 - i], &[&data]).unwrap();
        assert!(wrong.warnings.iter().any(|w| w.contains("Poor match")));
    }
}

#[test]
fn conflict_and_a_lead_depending_on_one_spectrum_require_review() {
    let proton = spectrum("1H", &["1H"], &[(1.25, 0.), (3.65, 0.), (4., 0.)]);
    let conflicting = spectrum("13C", &["13C"], &[(210., 0.)]);
    let r = rank(&["CCO", "COC"], &[&proton, &conflicting]).unwrap();
    assert!(r.candidates[0].poor_match);
    assert!(r.candidates[0].score - r.candidates[1].score > 0.05);
    assert!(
        r.warnings
            .iter()
            .any(|w| w.contains("Ambiguous without ¹H"))
    );
    assert!(!r.warnings.iter().any(|w| w.contains("Ambiguous ranking")));
    let carbon = spectrum("13C", &["13C"], &[(14., 0.), (62., 0.)]);
    let r = rank(&["CCO", "COC"], &[&proton, &carbon]).unwrap();
    assert!(!r.candidates[0].poor_match);
    assert!(!r.warnings.iter().any(|w| w.contains("Ambiguous")));
}

#[test]
fn unresolved_adjacent_protons_need_both_wings_and_area_evidence() {
    let axis = Axis {
        nucleus: "1H".into(),
        points: 20000,
        width_hz: 4000.,
        frequency_mhz: 400.,
        center_ppm: 5.,
        ..Axis::default()
    };
    let source = "Cc1ccc(Cl)c(Cl)c1Cl";
    for (scale, wing, conflict) in [(1., true, false), (0.5, true, true), (1., false, true)] {
        let data = (0..axis.points)
            .map(|i| {
                let line = |ppm: f64| (1. + (800. * (axis.ppm(i) - ppm)).powi(2)).recip();
                let shape = [
                    (-8., 0.25),
                    (-6., 0.25),
                    (0., 0.5),
                    (2., 0.5),
                    (8., 0.4),
                    (14., if wing { 0.1 } else { 0. }),
                ];
                C::from(
                    3. * line(2.35)
                        + scale
                            * shape
                                .iter()
                                .map(|(hz, h)| h * line(7.25 + hz / 400.))
                                .sum::<f64>(),
                )
            })
            .collect();
        let d = Dataset {
            axes: vec![axis.clone()],
            data,
            processed: true,
            ..Dataset::default()
        };
        let result = check(source, &[&d]).unwrap();
        assert_eq!(result.evidence[0].missing.len(), 1);
        assert_eq!(result.poor_match, conflict, "{:?}", result.warnings);
        if !conflict {
            assert!(result.warnings.iter().any(|w| w.contains("overlap")));
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn bruker_spectra() -> Vec<Dataset> {
    use std::path::Path;
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures");
    ["1H", "13C", "HH_COSY", "1H_13C_HSQC", "1H_13C_HMBC"]
        .iter()
        .map(|s| {
            let raw = crate::open(&root.join("bmse000944/nmr/set01").join(s)).unwrap();
            process::process(&raw, &Default::default()).unwrap()
        })
        .collect()
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn mol_and_five_bruker_spectra() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures");
    let spectra = bruker_spectra();
    let mol = std::fs::read_to_string(root.join("bmse000944/bmse000944.mol")).unwrap();
    let r = rank(&[&mol, "COC"], &spectra.iter().collect::<Vec<_>>()).unwrap();
    assert_eq!(r.candidates[0].smiles, mol);
    assert_eq!(r.candidates[0].evidence.len(), 5);
    let proton = check(&mol, &[&spectra[0]]).unwrap();
    assert!(
        proton.evidence[0]
            .unexplained
            .iter()
            .any(|(ppm, _)| (ppm - 1.96).abs() < 0.01)
    );
    assert!(
        !proton.evidence[0]
            .unexplained
            .iter()
            .any(|(ppm, _)| (ppm - 4.21).abs() < 0.02)
    );
    assert!(
        !proton.warnings.iter().any(|w| w.starts_with("Poor match")),
        "{:?}",
        proton.warnings
    );
    assert!(r.candidates[0].score > r.candidates[1].score);
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "Full nine-atom search runs in release tests"
)]
fn formula_and_five_bruker_spectra() {
    let spectra = bruker_spectra();
    let result = search("C6H10O3", &spectra.iter().collect::<Vec<_>>()).unwrap();
    assert_eq!(result.examined, 16_788);
    assert_eq!(result.candidates[0].smiles, "O(C(=O)CC(=O)C)CC");
    assert!(result.warnings.iter().any(|w| w.contains("Ambiguous")));
}
