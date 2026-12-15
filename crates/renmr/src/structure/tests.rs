use super::*;

#[test]
fn distinguish_allylic_and_exchangeable_environments() {
    let h = |smiles: &str, parent| {
        let p = parse(smiles).unwrap().predict("1H").unwrap();
        p.system.spins[p.spin_for_atom(parent).unwrap()].ppm
    };
    assert!((1.5..=1.9).contains(&h("CC=CC", 1)));
    assert!((1.9..=2.3).contains(&h("CCC=CC", 2)));
    assert!((2.5..=3.0).contains(&h("C=CCC=C", 3)));
    assert!(h("CCC=CC", 1) < 1.2);
    let acid = parse("CC(=O)O").unwrap().predict("1H").unwrap();
    let oh = &acid.system.spins[acid.spin_for_atom(4).unwrap()];
    assert!(oh.ppm - 3.5 * oh.sigma_ppm >= 8.);
    assert!(h("Oc1ccccc1", 1) > 6.);
    assert_eq!(h("CO", 2), 4.);
    assert_eq!(h("Cc1ccccc1", 1), 2.35);
}

#[test]
fn secondary_ester_methines_are_distinct_from_ester_methylenes_and_ethers() {
    let shift = |smiles: &str, parent| {
        let p = parse(smiles).unwrap().predict("1H").unwrap();
        p.system.spins[p.spin_for_atom(parent).unwrap()].ppm
    };
    for s in ["CC(C)OC(=O)C", "CC(CC)OC(=O)CC", "CC([H])(C)OC(=O)C"] {
        assert!((4.7..=5.1).contains(&shift(s, 2)), "{s}");
    }
    assert_eq!(shift("COC(=O)C", 1), 3.75);
    assert_eq!(shift("CCOC(=O)C", 2), 4.1);
    assert_eq!(shift("CC(C)OC", 2), 3.65);
    assert_eq!(shift("CC(C)O", 2), 3.65);
}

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
fn reshiki_keeps_ru_bonds_and_ligand_ids_but_omits_hydrides() {
    let m = parse(
        r#"RESHIKI_DRAWING_V1
    {"atoms":[{"id":71,"element":"Ru","charge":2},{"id":36,"element":"H"},
              {"id":12,"element":"C"},{"id":94,"element":"H"},{"id":55,"element":"C"}],
     "bonds":[{"a":71,"b":36,"order":1},{"a":12,"b":71,"order":1},
              {"a":12,"b":94,"order":1},{"a":12,"b":55,"order":2}]}"#,
    )
    .unwrap();
    assert_eq!(
        (m.atoms[0].id, m.atoms[0].charge, m.atoms[0].hydrogens),
        (71, 2, 0)
    );
    assert_eq!((m.bonds[1].a, m.bonds[1].b), (2, 0));
    let p = m.predict("1H").unwrap();
    assert_eq!(p.atom_ids, [vec![12, 94], vec![55]]);
    assert_eq!((p.system.spins[0].count, p.system.spins[1].count), (1, 2));
    assert_eq!(p.system.couplings.len(), 1);
    assert!(m.warnings.iter().any(|s| s.contains("Ru–H")));
    assert!(p.warnings.iter().any(|s| s.contains("metal couplings")));
}

#[test]
fn ru_substitution_leaves_five_ring_protons() {
    let m = parse("[Ru]C1=CCCO1").unwrap();
    let p = m.predict("1H").unwrap();
    assert_eq!(p.atom_ids, [vec![3], vec![4], vec![5]]);
    assert_eq!(
        p.system.spins.iter().map(|s| s.count).collect::<Vec<_>>(),
        [1, 2, 2]
    );
    assert_eq!(p.system.couplings.len(), 2);
    assert_eq!(
        m.predict("13C").unwrap().atom_ids,
        [vec![2], vec![3], vec![4], vec![5]]
    );
}

#[test]
fn ligand_priors_stop_at_ru() {
    let p = parse("C[RuH2]C").unwrap().predict("1H").unwrap();
    assert_eq!(p.atom_ids, [vec![1], vec![3]]);
    assert!(p.system.couplings.is_empty());
    assert!(parse("[Ru][H]").unwrap().predict("1H").is_err());
    // Oxygen on another ligand is not a beta substituent on the methyl.
    let methoxy = parse("C[Ru]OC").unwrap().predict("1H").unwrap();
    assert_eq!(p.system.spins[0].ppm, methoxy.system.spins[0].ppm);
}

#[test]
fn mol_ru_bond_uses_carbon_valence() {
    let input = "test\n\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Ru  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0\n  1  2  1  0\nM  END";
    let m = parse(input).unwrap();
    assert_eq!(m.atoms[0].hydrogens, 0);
    assert_eq!(m.predict("1H").unwrap().system.spins[0].count, 3);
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
        "RuC",
        "[Xe]C",
        "[Ru]:c1ccccc1",
        "[Ru]C(C)(C)(C)C",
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

#[test]
fn symmetric_partners_and_ch2_detection() {
    // Ethyl acetoacetate: all 9 heavy atoms are topologically distinct, 2 CH2 carbons.
    let eaa = parse("CC(=O)CC(=O)OCC").unwrap();
    for a in &eaa.atoms {
        assert!(
            eaa.symmetric_partners(a.id).is_empty(),
            "unexpected partner for {}{}",
            a.element,
            a.id
        );
    }
    let ch2: Vec<u64> = eaa
        .atoms
        .iter()
        .filter(|a| eaa.is_ch2(a.id))
        .map(|a| a.id)
        .collect();
    assert_eq!(ch2.len(), 2);

    // para-Xylene: Kekule-normalized aromatic ring yields 2 equivalent methyls,
    // 2 equivalent ipso carbons, and 4 equivalent ring CH carbons.
    let xylene = parse("Cc1ccc(C)cc1").unwrap();
    let methyls: Vec<u64> = xylene
        .atoms
        .iter()
        .filter(|a| xylene.total_hydrogens(a.id) == 3)
        .map(|a| a.id)
        .collect();
    assert_eq!(methyls.len(), 2);
    assert_eq!(xylene.symmetric_partners(methyls[0]), vec![methyls[1]]);

    let ring_ch: Vec<u64> = xylene
        .atoms
        .iter()
        .filter(|a| xylene.total_hydrogens(a.id) == 1)
        .map(|a| a.id)
        .collect();
    assert_eq!(ring_ch.len(), 4);
    assert_eq!(xylene.symmetric_partners(ring_ch[0]).len(), 3);

    // tert-Butanol: 3 equivalent methyl carbons.
    let tbuoh = parse("CC(C)(C)O").unwrap();
    let tbu_me: Vec<u64> = tbuoh
        .atoms
        .iter()
        .filter(|a| tbuoh.total_hydrogens(a.id) == 3)
        .map(|a| a.id)
        .collect();
    assert_eq!(tbu_me.len(), 3);
    assert_eq!(tbuoh.symmetric_partners(tbu_me[0]).len(), 2);

    // Co-drawn cyclohexane and cyclopentane must NOT merge across components.
    let rings = parse("C1CCCCC1.C1CCCC1").unwrap();
    assert_eq!(rings.symmetric_partners(rings.atoms[0].id).len(), 5);
    assert_eq!(rings.symmetric_partners(rings.atoms[6].id).len(), 4);
}
