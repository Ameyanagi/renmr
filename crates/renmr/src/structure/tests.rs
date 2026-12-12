use super::*;

#[test]
fn fixture_preserves_hydrogen_assignments_and_uses_geometry() {
    let m = parse(include_str!(
        "../../../../fixtures/bmse000944/bmse000944.mol"
    ))
    .unwrap();
    assert_eq!(m.conformers.len(), 1);
    let p = m.predict("1H").unwrap();
    assert_eq!(
        p.atom_ids,
        [
            vec![1, 10, 11, 12],
            vec![2, 13, 14, 15],
            vec![3, 16, 17],
            vec![4, 18, 19]
        ]
    );
    assert_eq!(p.spin_for_atom(16), Some(2));
    assert_eq!(p.spin_for_atom(5), None);
    assert_eq!(p.system.couplings.len(), 1);
    let j = &p.system.couplings[0];
    assert_eq!((j.a, j.b), (0, 2));
    assert!((6.5..7.5).contains(&j.hz));
    assert!(p.warnings.iter().any(|s| s.contains("Karplus")));
    assert_eq!(m.predict("13C").unwrap().system.spins.len(), 6);
    let implicit = parse("CC(=O)CC(=O)OCC").unwrap().predict("1H").unwrap();
    let shifts = |pred: &Prediction| {
        let mut v: Vec<_> = pred.system.spins.iter().map(|s| (s.ppm, s.count)).collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        v
    };
    assert_eq!(shifts(&p), shifts(&implicit));
    assert!(implicit.warnings.iter().all(|s| !s.contains("Karplus")));
}

#[test]
fn generated_model_maps_local_indices_and_averages_j_not_angle() {
    let text = r#"RESHIKI_DRAWING_V1
    {"version":15,"atoms":[
        {"id":55,"element":"C","map_num":7,"position":{"x":2,"y":9},"explicit_h":1,"no_implicit":true},
        {"id":81,"element":"C","explicit_h":1,"no_implicit":true}
    ],"bonds":[{"a":55,"b":81,"order":1,"display":"wedge"}],
    "models":[{"atoms":[{"id":0,"xyz":[1,0,0]},{"id":1,"xyz":[0,0,0]}],
    "generated":{"sources":[81,55],"elements":["C","C"],"bonds":[[0,1]]},
    "hydrogens":[{"parent":0,"xyz":[1,-1,0]},{"parent":1,"xyz":[0,1,0]}]}]}"#;
    let mut m = parse(text).unwrap();
    assert_eq!(m.atoms[0].xy, [2., 9.]);
    assert_eq!(m.atoms[0].map_num, 7);
    assert_eq!(m.bonds[0].display, "wedge");
    assert_eq!(m.conformers[0].xyz[&55], [0., 0., 0.]);
    assert_eq!(m.predict("1H").unwrap().system.couplings[0].hz, 14.);
    let mut other = m.conformers[0].clone();
    other.weight = 3.;
    other.hydrogens.get_mut(&81).unwrap()[0] = [1., 0., 1.];
    m.conformers.push(other);
    assert_eq!(m.predict("1H").unwrap().system.couplings[0].hz, 4.25);
    m.conformers[0].weight = -1.;
    assert!(m.predict("1H").is_err());
    let edited = parse(&text.replace("[81,55]", "[null,55]")).unwrap();
    assert!(edited.conformers.is_empty());
    assert_ne!(m.revision, edited.revision);
}

#[test]
fn aromatic_valence_symmetric_shifts_and_connectivity() {
    let para = parse("Cc1ccc(-c2ccccn2)cc1").unwrap();
    let meta = parse("Cc1cccc(-c2ccccn2)c1").unwrap();
    let p = para.predict("1H").unwrap();
    let m = meta.predict("1H").unwrap();
    assert_eq!(p.system.spins.len(), 9);
    assert_eq!(p.system.spins[0].count, 3);
    assert_eq!(p.system.spins[1].ppm, p.system.spins[8].ppm);
    assert_eq!(p.system.spins[2].ppm, p.system.spins[7].ppm);
    assert_ne!(m.system.spins[1].ppm, m.system.spins[8].ppm);
    let benzene = parse("C1=CC=CC=C1").unwrap().predict("1H").unwrap();
    assert!(
        benzene
            .system
            .spins
            .iter()
            .all(|s| s.ppm == 7.35 && s.count == 1)
    );
    assert_eq!(benzene.system.couplings.len(), 12);
    let pyrrole = parse("c1cc[nH]c1").unwrap().predict("1H").unwrap();
    assert_eq!(pyrrole.system.spins.len(), 5);
}

#[test]
fn stereochemistry_isotope_and_charge() {
    let m = parse("N[C@@H:3](F)C(=O)[O-]").unwrap();
    assert_eq!(m.atoms[1].stereo, "@@");
    assert_eq!(m.atoms[1].map_num, 3);
    assert_eq!(m.atoms.last().unwrap().charge, -1);
    assert_eq!(m.atoms.last().unwrap().hydrogens, 0);
    let d = parse("[2H]C([2H])([2H])Cl").unwrap();
    assert!(d.predict("1H").is_err());
    assert_eq!(d.predict("13C").unwrap().atom_ids, [vec![2]]);
}

#[test]
fn invalid_input_is_rejected() {
    for bad in [
        "",
        "CC(",
        "C1CCC",
        "CC=",
        "C(C)(C)(C)(C)C",
        "C11",
        "C@F",
        r#"{"atoms":[{"id":5,"element":"O"}],"bonds":[{"a":5,"b":9,"order":1}]}"#,
        "title\n\n\n  1  0 V2000\nM  END",
    ] {
        assert!(parse(bad).is_err(), "{bad:?}");
    }
}

#[test]
fn mol_isotope_offsets_and_absolute_properties() {
    let input = "test\n\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   1  0  0  0\n    1.0000    0.0000    0.0000 H   1  0  0  0\n  1  2  1  0\nM  END";
    let m = parse(input).unwrap();
    assert_eq!(m.atoms[0].isotope, 13);
    assert_eq!(m.atoms[1].isotope, 2);
    assert_eq!(m.predict("1H").unwrap().system.spins[0].count, 3);
    let iso = parse(&input.replace("M  END", "M  ISO  1   2   1\nM  END")).unwrap();
    assert_eq!(iso.predict("1H").unwrap().system.spins[0].count, 4);
    assert!(parse(input.trim_end_matches("M  END")).is_err());
}
