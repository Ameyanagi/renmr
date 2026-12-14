use renmr::structure::parse_unlaid;

fn center(smiles: &str, id: u64, channel: &str) -> f64 {
    let p = parse_unlaid(smiles).unwrap().predict(channel).unwrap();
    p.system.spins[p.spin_for_atom(id).unwrap()].ppm
}
#[test]
fn saturated_centers_require_both_substituents() {
    for (structure, h, c) in [
        ("CC(OC)N", 4.75, 83.),
        ("CC(O)OC", 5.6, 109.),
        ("CC(O)C", 3.65, 72.),
        ("CC(N)C", 2.8, 46.),
        ("CC(=O)OC", 9.7, 170.),
    ] {
        if !structure.contains("=O") {
            assert!((center(structure, 2, "1H") - h).abs() < 1e-6, "{structure}");
        }
        assert!(
            (center(structure, 2, "13C") - c).abs() < 1e-6,
            "{structure}"
        );
    }
}
#[test]
fn conjugated_ring_only() {
    assert_eq!(center("N1C=CC=C1", 2, "1H"), 7.35);
    assert_eq!(center("NC=CC=C", 2, "1H"), 5.5);
    assert_eq!(center("N1C=CCC1", 2, "1H"), 5.5);
    assert_eq!(center("N1C=CC=C1", 2, "13C"), 135.);
    assert_eq!(center("c1ccccc1", 2, "1H"), 7.35);
}
#[test]
fn aryl_ortho_starts_distinguish_conjugated_and_saturated_substituents() {
    for (r, h) in [
        ("C(=O)C", 7.90),
        ("C=CC(=O)O", 7.75),
        ("CC(=O)C", 7.20),
        ("C", 7.20),
    ] {
        let drawing = format!("c1ccccc1{r}");
        assert!((center(&drawing, 1, "1H") - h).abs() < 1e-6, "{drawing}");
        assert!(
            (center(&drawing, 1, "13C") - 129.).abs() < 1e-6,
            "{drawing}"
        );
    }
}
