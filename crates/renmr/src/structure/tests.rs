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
fn fused_ten_pi_rings_distinguish_aromatic_and_olefinic_shifts() {
    for (drawing, five_ring_edges) in [("C12=CC=CC2=CC=CC=C1", 2), ("C12=CC=CC=C2C=CC=C1", 0)] {
        let m = parse(drawing).unwrap();
        assert!(m.atoms.iter().all(|a| a.aromatic), "{drawing}");
        let p = m.predict("1H").unwrap();
        assert_eq!(p.system.spins.len(), 8);
        assert!(p.system.spins.iter().all(|s| s.ppm == 7.35));
        let smaller = p.system.couplings.iter().filter(|j| j.hz == 5.).count();
        assert_eq!(smaller, five_ring_edges, "{drawing}");
    }
    for drawing in ["C12=NC=CC=C2C=CC=C1", "C12=CC=CC=C2N=CC=C1"] {
        let m = parse(drawing).unwrap();
        assert!(m.atoms.iter().all(|a| a.aromatic), "{drawing}");
        let p = m.predict("1H").unwrap();
        assert_eq!(p.system.spins.len(), 7);
        assert!(p.system.spins.iter().all(|s| s.ppm > 6.));
    }
    for drawing in [
        "C1=CC=CC=CC=CC=C1",
        "N1=CC=CC=CC=CC=C1",
        "C12=CC=CC2=CCCC=C1",
        "C1=CC=CC=CC=C1",
    ] {
        let m = parse(drawing).unwrap();
        assert!(m.atoms.iter().all(|a| !a.aromatic), "{drawing}");
    }
}

#[test]
fn conjugated_carbonyl_broadens_only_the_supported_beta_ch() {
    for drawing in ["O=C1C=COC=C1", "O=CC=CNC", "O=CC=Cc1ccccc1", "O=CC=CC=C"] {
        let m = parse(drawing).unwrap();
        let p = m.predict("1H").unwrap();
        let alpha = &p.system.spins[p.spin_for_atom(3).unwrap()];
        let beta = &p.system.spins[p.spin_for_atom(4).unwrap()];
        assert_eq!(alpha.ppm, 5.5, "{drawing}");
        assert!((beta.ppm - 3.5 * beta.sigma_ppm - (5.5 - 3.5 * 0.45)).abs() < 1e-9);
        assert!((beta.ppm + 3.5 * beta.sigma_ppm - (7.35 + 3.5 * 0.45)).abs() < 1e-9);
        let c = m.predict("13C").unwrap();
        assert_eq!(c.system.spins[c.spin_for_atom(4).unwrap()].ppm, 135.);
    }
    for (drawing, ppm) in [("O=CC=C", 5.), ("O=CC=CC", 5.5), ("OCC=CO", 5.5)] {
        let p = parse(drawing).unwrap().predict("1H").unwrap();
        let s = &p.system.spins[p.spin_for_atom(4).unwrap()];
        assert_eq!((s.ppm, s.sigma_ppm), (ppm, 0.45), "{drawing}");
    }
}

#[test]
fn aromatic_para_trials_require_opposite_ch_sites_on_the_same_six_ring() {
    for (smiles, expected) in [
        ("C1=CC=CC=C1", vec![(1, 4), (2, 5), (3, 6)]),
        ("n1ccccc1", vec![(2, 5), (3, 6)]),
        ("Cc1ccc(-c2ccccn2)cc1", vec![(7, 10), (3, 12), (4, 13)]),
        ("Cc1cccc(-c2ccccn2)c1", vec![(8, 11), (4, 13)]),
        ("c1cc[nH]c1", vec![]),
        ("C1CCCCC1", vec![]),
    ] {
        let mol = parse(smiles).unwrap();
        let mut pred = mol.predict("1H").unwrap();
        let mut extra = mol.aromatic_para_couplings(&pred);
        let parents: Vec<_> = extra
            .iter()
            .map(|c| {
                assert_eq!((c.hz, c.sigma_hz), (0.5, 0.5));
                (pred.atom_ids[c.a][0], pred.atom_ids[c.b][0])
            })
            .collect();
        assert_eq!(parents, expected, "{smiles}");
        for c in &mut extra {
            std::mem::swap(&mut c.a, &mut c.b);
        }
        pred.system.couplings.extend(extra);
        assert!(mol.aromatic_para_couplings(&pred).is_empty());
    }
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
    // Both methyls are one site with two symmetry copies.
    assert_eq!(p.atom_ids, [vec![1, 3]]);
    assert_eq!((p.system.spins[0].count, p.system.spins[0].copies), (3, 2));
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
fn pools_symmetry_copies_of_separate_spin_systems() {
    let sites = |smiles: &str| {
        let m = parse(smiles).unwrap();
        let hydrogens: usize = m.atoms.iter().map(|a| m.total_hydrogens(a.id)).sum();
        let p = m.predict("1H").unwrap();
        // Pooling keeps every nucleus and one run of atom IDs per copy.
        assert_eq!(
            p.system.spins.iter().map(|s| s.nuclei()).sum::<usize>(),
            hydrogens,
            "{smiles}"
        );
        for (i, (ids, s)) in p.atom_ids.iter().zip(&p.system.spins).enumerate() {
            assert_eq!(ids.len() % s.copies, 0, "{smiles}");
            assert_eq!(p.copies(i).count(), s.copies, "{smiles}");
        }
        assert!(
            p.system
                .couplings
                .iter()
                .all(|j| { p.system.spins[j.a].copies == p.system.spins[j.b].copies })
        );
        let unpooled = m.predict_pooled("1H").unwrap();
        assert!(unpooled.system.spins.iter().all(|s| s.copies == 1));
        let mut v: Vec<_> = p.system.spins.iter().map(|s| (s.count, s.copies)).collect();
        v.sort_unstable();
        (v, p)
    };
    // Acetone and diethyl ether: a mirror exchanges the two uncoupled halves.
    assert_eq!(sites("CC(C)=O").0, [(3, 2)]);
    let (ether, p) = sites("CCOCC");
    assert_eq!(ether, [(2, 2), (3, 2)]);
    assert_eq!(p.system.couplings.len(), 1);
    assert!(
        p.warnings
            .iter()
            .any(|w| w.starts_with("Pooled 2 symmetry-equivalent"))
    );
    // Copies pair atom by atom: each run is one ethyl group.
    let methyl = p.system.spins.iter().position(|s| s.count == 3).unwrap();
    assert_eq!(p.atom_ids[methyl], [1, 5]);
    // An atom of either copy selects the shared site.
    assert_eq!(p.spin_for_atom(5), Some(methyl));
    assert_eq!(p.atom_ids[1 - methyl], [2, 4]);
    // 1,4-Diethylbenzene keeps one coupled ethyl with 2 copies beside the ring.
    let (v, _) = sites("CCc1ccc(CC)cc1");
    assert!(v.contains(&(3, 2)) && v.contains(&(2, 2)));
    // A C2-symmetric diamine pools both coupled CH–CH3 arms.
    let (v, _) = sites("CC(c1ccccc1)NCCNC(C)c1ccccc1");
    assert!(v.contains(&(3, 2)));

    // Not a symmetry of any conformer: the exchange would fix a center
    // while moving only two of its arms.
    for (smiles, methyls) in [
        // N,N-dimethylformamide: cis and trans to oxygen.
        ("CN(C)C=O", 2),
        // Acetone oxime: syn and anti to OH.
        ("CC(C)=NO", 2),
        // Camphor: the bridge methyls face different rings.
        ("CC1(C)C2CCC1(C)C(=O)C2", 3),
        // Diastereotopic geminal methyls beside a stereocenter.
        ("CC(C)(Cl)C(O)(F)Br", 2),
    ] {
        let (v, _) = sites(smiles);
        assert_eq!(
            v.iter().filter(|&&x| x == (3, 1)).count(),
            methyls,
            "{smiles}"
        );
        assert!(v.iter().all(|x| x.1 == 1), "{smiles}");
    }
    // Methyls on one rotor were already a single site.
    assert_eq!(sites("CC(C)(C)Cl").0, [(9, 1)]);

    // Swapped-half molecules whose halves each carry a non-exchangeable pair
    // must pool symmetrically into equal-copy pairs (never 3+1 or 7+1).
    assert_eq!(sites("CC(C)=NN=C(C)C").0, [(3, 2), (3, 2)]); // acetone azine: 6H + 6H
    assert_eq!(sites("CN(C)C(=O)N(C)C").0, [(3, 2), (3, 2)]); // tetramethylurea: 6H + 6H
    assert_eq!(sites("CC1(C)OBOC1(C)C").0, [(1, 1), (3, 2), (3, 2)]); // HBpin: 1H + 6H + 6H
    assert_eq!(sites("CC(C)(O)C(C)(C)O").0, [(1, 2), (3, 2), (3, 2)]); // pinacol: 2×OH + 6H + 6H
    assert_eq!(
        sites("CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C").0,
        [(3, 4), (3, 4)]
    ); // B2pin2: 12H + 12H
    assert_eq!(
        sites("CCN(CC)C(=O)N(CC)CC").0,
        [(2, 2), (2, 2), (3, 2), (3, 2)]
    ); // tetraethylurea: 2 + 2 ethyls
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

#[test]
fn v3000_parses_stereo_isotopes_3d_continuations_and_organometallic_haptic_dative() {
    // 1. Organic V3000 with 3D coordinates, MASS, CHG, VAL, CFG=1/2/3, line continuation, and COLLECTION
    let organic = "\n  ReNMR\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 4 3 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 10 C 0.0 0.0 0.25 1 MASS=13\n\
M  V30 20 C 1.5 0.0 0.0 0 CFG=1\n\
M  V30 30 O 2.2 1.2 0.0 0 CHG=-1\n\
M  V30 40 N 2.2 -1.2 0.0 0 -\n\
M  V30 CHG=1\n\
M  V30 END ATOM\n\
M  V30 BEGIN BOND\n\
M  V30 1 1 10 20 CFG=1\n\
M  V30 2 1 20 30 CFG=3\n\
M  V30 3 1 20 40 CFG=2\n\
M  V30 END BOND\n\
M  V30 BEGIN COLLECTION\n\
M  V30 MDLV30/STERAC1 ATOMS=(1 20)\n\
M  V30 END COLLECTION\n\
M  V30 END CTAB\n\
M  END\n";
    let m = parse(organic).expect("parse organic V3000");
    assert_eq!(m.atoms.len(), 4);
    assert_eq!(m.atoms[0].id, 10);
    assert_eq!(m.atoms[0].isotope, 13);
    assert_eq!(m.atoms[0].map_num, 1);
    assert_eq!(m.atoms[2].charge, -1);
    assert_eq!(m.atoms[3].charge, 1);
    assert_eq!(m.bonds[0].stereo, "1"); // CFG=1 -> wedge
    assert_eq!(m.bonds[1].stereo, "6"); // CFG=3 -> hash
    assert_eq!(m.bonds[2].stereo, "4"); // CFG=2 -> wavy
    assert_eq!(m.conformers.len(), 1);
    assert!(
        m.warnings
            .iter()
            .any(|w| w.contains("enhanced stereochemistry"))
    );

    // 2. Organometallic V3000: eta5-CpRu(PH3)Cl with haptic ENDPTS=(5 ...) ATTACH=ALL and dative TYPE=9
    let organometallic = "\n  ReNMR\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 9 8 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 1 C -0.8 1.0 0.0 0\n\
M  V30 2 C 0.8 1.0 0.0 0\n\
M  V30 3 C 1.2 2.2 0.0 0\n\
M  V30 4 C 0.0 3.0 0.0 0\n\
M  V30 5 C -1.2 2.2 0.0 0\n\
M  V30 6 * 0.0 1.8 0.0 0\n\
M  V30 7 Ru 0.0 0.0 0.0 0 CHG=1\n\
M  V30 8 P 1.5 -1.0 0.0 0\n\
M  V30 9 Cl -1.5 -1.0 0.0 0\n\
M  V30 END ATOM\n\
M  V30 BEGIN BOND\n\
M  V30 1 4 1 2\n\
M  V30 2 4 2 3\n\
M  V30 3 4 3 4\n\
M  V30 4 4 4 5\n\
M  V30 5 4 5 1\n\
M  V30 6 1 6 7 ENDPTS=(5 1 2 3 4 5) ATTACH=ALL\n\
M  V30 7 9 8 7\n\
M  V30 8 1 7 9\n\
M  V30 END BOND\n\
M  V30 END CTAB\n\
M  END\n";
    let cp_ru = parse(organometallic).expect("parse organometallic V3000");
    assert_eq!(cp_ru.atoms.len(), 8);
    assert_eq!(cp_ru.attachments.len(), 1);
    assert_eq!(cp_ru.attachments[0].members.len(), 5);
    assert_eq!(cp_ru.attachments[0].endpoint, Some(5)); // Ru index
    assert!(cp_ru.bonds.iter().any(|b| b.order == 5)); // P -> Ru dative bond
    assert!(cp_ru.predict("1H").is_ok());

    // 3. RDKit-style V3000 metal complex with VAL=2 on Ru (P->Ru-Cl) must NOT create phantom Ru-H,
    //    H3N->BH3 with VAL=4 on B must yield 3 H on B, double bond CFG=2 -> "3", HCOUNT=0 accepted,
    //    and trailing spaces after continuation `-` handled cleanly.
    let rdkit_v3000 = "\n  RDKit\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 5 4 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 1 Ru 0.0 0.0 0.0 0 VAL=2 HCOUNT=0\n\
M  V30 2 P 1.5 0.0 0.0 0 -   \n\
M  V30 VAL=3\n\
M  V30 3 Cl -1.5 0.0 0.0 0\n\
M  V30 4 C 2.5 1.0 0.0 0\n\
M  V30 5 C 3.5 1.0 0.0 0\n\
M  V30 END ATOM\n\
M  V30 BEGIN BOND\n\
M  V30 1 9 2 1\n\
M  V30 2 1 1 3\n\
M  V30 3 1 2 4\n\
M  V30 4 2 4 5 CFG=2\n\
M  V30 END BOND\n\
M  V30 END CTAB\n\
M  END\n";
    let rdkit_m = parse(rdkit_v3000).expect("parse RDKit-style V3000 metal complex");
    assert_eq!(
        rdkit_m.atoms[0].hydrogens, 0,
        "VAL on metal must never create phantom M-H hydrides"
    );
    assert_eq!(
        rdkit_m.atoms[1].hydrogens, 2,
        "P with VAL=3 and 1 C bond has 2 H"
    );
    assert_eq!(
        rdkit_m.bonds[3].stereo, "3",
        "V3000 double-bond CFG=2 must map to V2000/NMReDATA code 3"
    );

    let nh3_bh3 = "\n  RDKit\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 2 1 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 1 N 0.0 0.0 0.0 0 VAL=3\n\
M  V30 2 B 1.5 0.0 0.0 0 VAL=4\n\
M  V30 END ATOM\n\
M  V30 BEGIN BOND\n\
M  V30 1 9 1 2\n\
M  V30 END BOND\n\
M  V30 END CTAB\n\
M  END\n";
    let adduct = parse(nh3_bh3).expect("parse H3N->BH3 with VAL=4 on B");
    assert_eq!(adduct.atoms[0].hydrogens, 3);
    assert_eq!(adduct.atoms[1].hydrogens, 3);

    // 4. Rejections: query bond (type 5), ATTACH=ANY, RAD=2, HCOUNT=1, TOPO=1, missing M END
    let bad_query = organometallic.replace("M  V30 8 1 7 9", "M  V30 8 5 7 9");
    assert!(parse(&bad_query).is_err());
    let bad_any = organometallic.replace("ATTACH=ALL", "ATTACH=ANY");
    assert!(parse(&bad_any).is_err());
    let bad_rad = organic.replace("MASS=13", "RAD=2");
    assert!(parse(&bad_rad).is_err());
    let bad_hcount = organic.replace("MASS=13", "HCOUNT=1");
    assert!(parse(&bad_hcount).is_err());
    let bad_topo = organic.replace("CFG=1", "TOPO=1");
    assert!(parse(&bad_topo).is_err());
    let bad_end = organic.replace("M  END\n", "");
    assert!(parse(&bad_end).is_err());
}
