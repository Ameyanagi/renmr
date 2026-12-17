use renmr::structure::{is_metal, parse, parse_unlaid};

#[test]
fn bracketed_metal_hydrides_are_excluded_from_ligand_shift_estimates() {
    for metal in ["Pt", "Rh", "Pd", "Fe", "Ru"] {
        let m = parse(&format!("C[{metal}H2]C")).unwrap();
        let p = m.predict("1H").unwrap();
        // Both methyls are one site with two symmetry copies.
        assert_eq!(p.atom_ids, [vec![1, 3]], "{metal}");
        assert_eq!(p.system.spins[0].copies, 2, "{metal}");
        assert!(p.warnings.iter().any(|w| w.contains("hydride")));
    }
}

#[test]
fn metal_substitution_consumes_carbon_valence_and_stops_ligand_paths() {
    for metal in ["Pt", "Rh", "Pd", "Fe", "Ru", "Ni", "Cu", "Au", "Mg", "La"] {
        assert!(is_metal(metal));
        let m = parse(&format!("C[{metal}]c1ccccc1")).unwrap();
        assert_eq!(m.atoms[0].hydrogens, 3);
        assert_eq!(m.atoms[1].element, metal);
        assert_eq!(m.atoms[1].hydrogens, 0);
        assert_eq!(m.atoms[2].hydrogens, 0);
        assert!(m.atoms[2..].iter().all(|a| a.aromatic));
        assert_eq!(m.atoms[3..].iter().map(|a| a.hydrogens).sum::<usize>(), 5);
        let p = m.predict("1H").unwrap();
        assert_eq!(p.atom_ids.len(), 6);
        assert!(p.system.couplings.iter().all(|j| j.a != 0 && j.b != 0));
        assert!(m.warnings.iter().any(|w| w.contains("coordination")));
    }
}

#[test]
fn metal_metal_and_charged_ligand_bonds_are_retained() {
    let m = parse("C[Pt+2]([Cl-])[Rh+3]([H-])C").unwrap();
    assert_eq!(m.bonds.len(), 5);
    assert_eq!((m.bonds[2].a, m.bonds[2].b), (1, 3));
    assert_eq!(m.atoms[3].charge, 3);
    assert_eq!(m.atoms[4].charge, -1);
    let p = m.predict("1H").unwrap();
    assert_eq!(p.atom_ids, [vec![1], vec![6]]);
    assert!(p.system.couplings.is_empty());
    assert!(!is_metal("P") && !is_metal("F") && !is_metal("fe"));
    let carbonyl = parse_unlaid("[Fe]([C-]#[O+])([C-]#N)C").unwrap();
    assert!(carbonyl.atoms[1..5].iter().all(|a| a.hydrogens == 0));
    assert_eq!(carbonyl.atoms[5].hydrogens, 3);
}

#[test]
fn hexafluorophosphate_requires_the_negative_charge_in_all_readers() {
    let drawing = r#"{"atoms":[{"id":1,"element":"P","charge":-1},
        {"id":2,"element":"F"},{"id":3,"element":"F"},{"id":4,"element":"F"},
        {"id":5,"element":"F"},{"id":6,"element":"F"},{"id":7,"element":"F"}],
        "bonds":[{"a":1,"b":2,"order":1},{"a":1,"b":3,"order":1},{"a":1,"b":4,"order":1},
                 {"a":1,"b":5,"order":1},{"a":1,"b":6,"order":1},{"a":1,"b":7,"order":1}]}"#;
    let mol = format!(
        "  7  6  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 P   0  0  0  0\n{}{}M  CHG  1   1  -1\nM  END",
        "    0.0000    0.0000    0.0000 F   0  0  0  0\n".repeat(6),
        (2..=7)
            .map(|i| format!("  1  {i}  1  0\n"))
            .collect::<String>()
    );
    for text in [drawing, &mol, "[P-](F)(F)(F)(F)(F)F"] {
        let m = parse_unlaid(text).unwrap();
        assert_eq!(m.atoms[0].charge, -1);
        assert!(m.atoms.iter().all(|a| a.hydrogens == 0));
        let neutral = text.replace("-1", "0").replace("P-", "P");
        assert_eq!(parse_unlaid(&neutral).unwrap_err(), "Invalid valence at P1");
    }
}

#[test]
fn coordinated_donors_do_not_gain_implicit_hydrogens() {
    for s in [
        "[Pt]P(C)(C)C",
        "[Rh]P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "[Pd]N(C)(C)C",
        "[Fe]n1ccccc1",
        "[Ru]OC",
        "[Pt]O(C)C",
    ] {
        let m = parse_unlaid(s).unwrap();
        assert_eq!(m.atoms[1].hydrogens, 0, "{s}");
    }
    let m = parse("[H][RhH2]([31PH](C)C)[19F]").unwrap();
    assert_eq!(m.atoms[0].element, "H");
    assert_eq!(m.atoms[1].hydrogens, 2);
    assert_eq!((m.atoms[2].isotope, m.atoms[2].hydrogens), (31, 1));
    assert_eq!(m.atoms[5].isotope, 19);
    assert!(m.warnings.iter().any(|w| w.contains("hydride")));
}

#[test]
fn phosphorus_charge_and_valence_are_reconciled() {
    for s in [
        "P(=O)(O)(O)O",
        "P(F)(F)(F)(F)F",
        "[P+](C)(C)(C)C",
        "[31P](F)(F)F",
    ] {
        let m = parse(s).unwrap();
        assert_eq!(m.atoms[0].hydrogens, 0, "{s}");
    }
    assert_eq!(parse("P(=O)(C)C").unwrap().atoms[0].hydrogens, 1);
    for bad in [
        "P(F)(F)(F)(F)(F)F",
        "[P+](F)(F)(F)(F)F",
        "[P-](F)(F)(F)(F)(F)(F)F",
        "[Pt]C(C)(C)(C)C",
        "C[C-]#[O+]",
        "[Fe]:c1ccccc1",
        "[Pd]F[Rh]",
        "[Pt]N(C)(C)(C)C",
        "[Rh]O(C)(C)C",
        "VC",
        "[Xe]C",
    ] {
        assert!(parse_unlaid(bad).is_err(), "{bad}");
    }
}

#[test]
fn reshiki_and_v2000_retain_the_same_labeled_ligands_and_hydride() {
    let drawing = r#"RESHIKI_DRAWING_V1
    {"atoms":[{"id":81,"element":"Pt"},{"id":14,"element":"P","isotope":31},
              {"id":55,"element":"F","isotope":19},{"id":17,"element":"F"},
              {"id":23,"element":"F"},{"id":29,"element":"H"}],
     "bonds":[{"a":14,"b":81,"order":1},{"a":14,"b":55,"order":1},
              {"a":14,"b":17,"order":1},{"a":14,"b":23,"order":1},
              {"a":81,"b":29,"order":1}]}"#;
    let mol = "test\n\n\n  6  5  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 Pt  0  0  0  0
    1.0000    0.0000    0.0000 P   0  0  0  0
    2.0000    0.0000    0.0000 F   0  0  0  0
    1.0000    1.0000    0.0000 F   0  0  0  0
    1.0000   -1.0000    0.0000 F   0  0  0  0
   -1.0000    0.0000    0.0000 H   0  0  0  0
  2  1  1  0
  2  3  1  0
  2  4  1  0
  2  5  1  0
  1  6  1  0
M  ISO  2   2  31   3  19
M  END";
    for metal in ["Pt", "Rh", "Pd", "Fe"] {
        for text in [drawing, mol] {
            let m = parse(&text.replace("Pt", metal)).unwrap();
            assert_eq!(m.atoms[0].element, metal);
            assert_eq!(m.atoms[1].isotope, 31);
            assert_eq!(m.atoms[2].isotope, 19);
            assert!(m.atoms.iter().all(|a| a.hydrogens == 0));
            assert_eq!(m.atoms[5].element, "H");
            assert_eq!((m.bonds[4].a, m.bonds[4].b), (0, 5));
        }
    }
}

#[test]
fn reshiki_multicenter_dative_partial_and_bridging_hydride_parse_cleanly() {
    // Diruthenium core with:
    // - bridging hydride Ru1–H–Ru2 (order 1 on both sides)
    // - η² π-bond from Ru1 to C=C via MultiCenter "*" anchor (dashed)
    // - η⁵ Cp* MultiCenter abbreviation
    // - dative ligand bond (order 5) from neutral N to Ru2
    // - partial 1.5 bond (order 7) between two ring carbons
    let drawing = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
            {"id": 2, "element": "Ru", "position": {"x": 2.0, "y": 0.0}, "no_implicit": true},
            {"id": 3, "element": "H",  "position": {"x": 1.0, "y": 1.0}, "no_implicit": true},
            {"id": 4, "element": "C",  "position": {"x": 1.5, "y": -1.2}},
            {"id": 5, "element": "C",  "position": {"x": 0.5, "y": -1.5}},
            {"id": 6, "element": "*",  "position": {"x": 1.0, "y": -1.35}, "centroid": [4, 5], "attachment": "multi_center", "no_implicit": true},
            {"id": 7, "element": "N",  "position": {"x": 3.2, "y": 0.0}},
            {"id": 8, "element": "C",  "position": {"x": 4.2, "y": 0.0}},
            {"id": 9, "element": "C",  "position": {"x": 4.2, "y": 1.0}},
            {"id": 10, "element": "C", "position": {"x": 4.2, "y": -1.0}},
            {"id": 11, "element": "C", "position": {"x": -1.5, "y": -1.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
            {"id": 12, "element": "C", "position": {"x": -2.0, "y": -0.3}, "explicit_h": 1, "no_implicit": true},
            {"id": 13, "element": "C", "position": {"x": -1.7, "y": 0.5},  "explicit_h": 1, "no_implicit": true},
            {"id": 14, "element": "C", "position": {"x": -0.8, "y": 0.4},  "explicit_h": 1, "no_implicit": true},
            {"id": 15, "element": "C", "position": {"x": -0.7, "y": -0.5}, "explicit_h": 1, "no_implicit": true},
            {"id": 16, "element": "*", "position": {"x": -1.34, "y": -0.18}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 1, "b": 3, "order": 1},
            {"a": 2, "b": 3, "order": 1},
            {"a": 2, "b": 4, "order": 1},
            {"a": 4, "b": 5, "order": 7},
            {"a": 6, "b": 1, "order": 5, "display": "dashed"},
            {"a": 7, "b": 2, "order": 5},
            {"a": 7, "b": 8, "order": 1},
            {"a": 7, "b": 9, "order": 1},
            {"a": 7, "b": 10, "order": 1},
            {"a": 11, "b": 12, "order": 1},
            {"a": 12, "b": 13, "order": 2},
            {"a": 13, "b": 14, "order": 1},
            {"a": 14, "b": 15, "order": 2},
            {"a": 15, "b": 11, "order": 1},
            {"a": 1, "b": 16, "order": 1, "display": "hash"}
        ],
        "abbreviations": [
            {"label": "Cp", "reverse_label": "Cp", "anchor": 16, "members": [16, 11, 12, 13, 14, 15]}
        ]
    }"#;
    let m = parse(drawing).expect("organometallic ReShiki drawing should parse");
    // Multi-center "*" anchors are stored in `attachments`, never as real atoms.
    assert!(m.atoms.iter().all(|a| a.element != "*"));
    assert_eq!(m.atoms.len(), 14);
    assert_eq!(m.attachments.len(), 2);
    assert_eq!(m.attachments[0].anchor, 6);
    assert_eq!(m.attachments[0].order, 5);
    assert_eq!(m.attachments[0].display, "dashed");
    assert!(m.attachments[0].from_anchor);
    assert_eq!(m.attachments[1].anchor, 16);
    assert_eq!(m.attachments[1].display, "hash");
    assert_eq!(m.attachments[1].members.len(), 5);
    assert_eq!(m.abbreviations.len(), 1);
    assert_eq!(m.abbreviations[0].label, "Cp");
    // Neutral N donating a lone pair via order=5 keeps 0 implicit H (3 C bonds = valence 3).
    let n_atom = m.atoms.iter().find(|a| a.id == 7).unwrap();
    assert_eq!(n_atom.hydrogens, 0);
    // Bridging hydride H is preserved with zero charge and 0 extra implicit H.
    let h_atom = m.atoms.iter().find(|a| a.id == 3).unwrap();
    assert_eq!(h_atom.element, "H");
    assert_eq!(h_atom.hydrogens, 0);
}

#[test]
fn reshiki_rejects_variable_attachment_and_bare_star() {
    let variable = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}},
            {"id": 3, "element": "*", "position": {"x": 0.5, "y": 0.5}, "centroid": [1, 2], "attachment": "variable", "no_implicit": true},
            {"id": 4, "element": "Cl", "position": {"x": 0.5, "y": 1.5}}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 2},
            {"a": 3, "b": 4, "order": 1}
        ]
    }"#;
    assert!(
        parse(variable)
            .unwrap_err()
            .contains("Variable attachment points")
    );

    let bare_star = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "*", "position": {"x": 0.0, "y": 0.0}}
        ],
        "bonds": []
    }"#;
    assert!(parse(bare_star).unwrap_err().contains("Unsupported atom *"));

    let plain_centroid = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}},
            {"id": 3, "element": "*", "position": {"x": 0.5, "y": 0.0}, "centroid": [1, 2], "no_implicit": true}
        ],
        "bonds": [{"a": 1, "b": 2, "order": 2}]
    }"#;
    assert!(
        parse(plain_centroid)
            .unwrap_err()
            .contains("Unsupported atom *")
    );
}

#[test]
fn v2000_mol_rejects_query_bond_orders_5_and_7() {
    for order in [5, 7] {
        let mol = format!(
            "\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n\
             {:>10.4}{:>10.4}{:>10.4} C   0  0  0  0  0  0  0  0  0  0  0  0\n\
             {:>10.4}{:>10.4}{:>10.4} C   0  0  0  0  0  0  0  0  0  0  0  0\n\
             {:>3}{:>3}{:>3}  0  0  0  0\n\
             M  END\n",
            0.0, 0.0, 0.0, 1.4, 0.0, 0.0, 1, 2, order
        );
        assert!(
            parse(&mol)
                .unwrap_err()
                .contains("Unsupported V2000 bond order"),
            "V2000 query bond order {order} must be rejected"
        );
    }
}

#[test]
fn dative_valence_rejects_non_donors_and_accepts_lewis_adducts_and_partial_carboxylate() {
    // CH4 -> Ru (carbon has no lone pair) must be rejected.
    let bad_c = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 4, "no_implicit": true},
            {"id": 2, "element": "Ru", "position": {"x": 1.5, "y": 0.0}, "no_implicit": true}
        ],
        "bonds": [{"a": 1, "b": 2, "order": 5}]
    }"#;
    assert!(parse(bad_c).is_err());

    // Et2O -> BF3 Lewis adduct must parse with 0 implicit H on O and B.
    let bf3 = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": -2.0, "y": 0.0}},
            {"id": 2, "element": "O", "position": {"x": -1.0, "y": 0.0}},
            {"id": 3, "element": "C", "position": {"x": -1.0, "y": 1.0}},
            {"id": 4, "element": "B", "position": {"x": 0.5, "y": 0.0}},
            {"id": 5, "element": "F", "position": {"x": 1.5, "y": 0.0}},
            {"id": 6, "element": "F", "position": {"x": 0.5, "y": 1.0}},
            {"id": 7, "element": "F", "position": {"x": 0.5, "y": -1.0}}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 2, "b": 3, "order": 1},
            {"a": 2, "b": 4, "order": 5},
            {"a": 4, "b": 5, "order": 1},
            {"a": 4, "b": 6, "order": 1},
            {"a": 4, "b": 7, "order": 1}
        ]
    }"#;
    let m = parse(bf3).expect("Me2O->BF3 should parse");
    assert_eq!(m.atoms[1].hydrogens, 0);
    assert_eq!(m.atoms[3].hydrogens, 0);

    // Partial-bond carboxylate C(~O)(~O-) must not add a false OH.
    let carb = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": -1.0, "y": 0.0}},
            {"id": 2, "element": "C", "position": {"x": 0.0, "y": 0.0}},
            {"id": 3, "element": "O", "position": {"x": 1.0, "y": 0.8}},
            {"id": 4, "element": "O", "position": {"x": 1.0, "y": -0.8}, "charge": -1}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 2, "b": 3, "order": 7},
            {"a": 2, "b": 4, "order": 7}
        ]
    }"#;
    let m = parse(carb).expect("partial-bond carboxylate should parse");
    assert_eq!(m.atoms[2].hydrogens, 0);
    assert_eq!(m.atoms[3].hydrogens, 0);
}

#[test]
fn heteronuclear_supports_dative_phosphine_and_rejects_haptically_bridged_dimetal() {
    use renmr::structure::heteronuclear;
    // Dative Me3P -> Ir–H should build a valid 1H hydride coupling model.
    let ir_dative = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "P", "position": {"x": 0.0, "y": 0.0}},
            {"id": 2, "element": "C", "position": {"x": -1.0, "y": 0.0}},
            {"id": 3, "element": "C", "position": {"x": -0.5, "y": 1.0}},
            {"id": 4, "element": "C", "position": {"x": -0.5, "y": -1.0}},
            {"id": 5, "element": "Ir", "position": {"x": 1.5, "y": 0.0}, "no_implicit": true},
            {"id": 6, "element": "H", "position": {"x": 2.5, "y": 0.0}, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 1, "b": 3, "order": 1},
            {"a": 1, "b": 4, "order": 1},
            {"a": 1, "b": 5, "order": 5},
            {"a": 5, "b": 6, "order": 1}
        ]
    }"#;
    let m = parse(ir_dative).unwrap();
    let ppm: Vec<f64> = (0..64).map(|i| -14.0 - i as f64 * 0.05).collect();
    heteronuclear::model(&m, "1H", &ppm, 400.0).expect("dative P->Ir-H should be supported");

    // Two Ru centers bridged only via an η² C=C MultiCenter attachment must still trigger the multi-metal guard.
    let bridged_two_metal = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "P", "position": {"x": -1.5, "y": 0.0}},
            {"id": 2, "element": "C", "position": {"x": -2.5, "y": 0.0}},
            {"id": 3, "element": "C", "position": {"x": -2.0, "y": 1.0}},
            {"id": 4, "element": "C", "position": {"x": -2.0, "y": -1.0}},
            {"id": 5, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
            {"id": 6, "element": "H", "position": {"x": 0.0, "y": 1.0}, "no_implicit": true},
            {"id": 7, "element": "C", "position": {"x": 1.0, "y": -0.5}},
            {"id": 8, "element": "C", "position": {"x": 2.0, "y": -0.5}},
            {"id": 9, "element": "*", "position": {"x": 1.5, "y": -0.5}, "centroid": [7, 8], "attachment": "multi_center", "no_implicit": true},
            {"id": 10, "element": "Ru", "position": {"x": 3.0, "y": 0.0}, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 1, "b": 3, "order": 1},
            {"a": 1, "b": 4, "order": 1},
            {"a": 1, "b": 5, "order": 5},
            {"a": 5, "b": 6, "order": 1},
            {"a": 5, "b": 7, "order": 1},
            {"a": 7, "b": 8, "order": 2},
            {"a": 9, "b": 10, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m = parse(bridged_two_metal).unwrap();
    assert!(
        heteronuclear::model(&m, "1H", &ppm, 400.0)
            .unwrap_err()
            .contains("Multiple metal centers")
    );
}

#[test]
fn organometallic_h_detection_pools_cp_star_tbu_and_detects_bridging_hydride() {
    // 1. tert-butyl pools 3 equivalent CH3 carbons into one 9H singlet.
    let tbu = parse("CC(C)(C)O").unwrap().predict("1H").unwrap();
    let counts: Vec<usize> = tbu.system.spins.iter().map(|s| s.count).collect();
    assert_eq!(counts, vec![9, 1]);

    // 2. Haptic Cp* (15H) + tBu (9H) + bridging μ-H (1H) + η²-C2H4 (2×2H) = 29H across 5 sites.
    let drawing = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
            {"id": 2, "element": "Ru", "position": {"x": 2.0, "y": 0.0}, "no_implicit": true},
            {"id": 3, "element": "H",  "position": {"x": 1.0, "y": 1.0}, "no_implicit": true},
            {"id": 4, "element": "C",  "position": {"x": -1.5, "y": -0.8}, "charge": -1, "explicit_h": 0, "no_implicit": true},
            {"id": 5, "element": "C",  "position": {"x": -2.0, "y": -0.1}, "explicit_h": 0, "no_implicit": true},
            {"id": 6, "element": "C",  "position": {"x": -1.7, "y": 0.7},  "explicit_h": 0, "no_implicit": true},
            {"id": 7, "element": "C",  "position": {"x": -0.8, "y": 0.6},  "explicit_h": 0, "no_implicit": true},
            {"id": 8, "element": "C",  "position": {"x": -0.7, "y": -0.3}, "explicit_h": 0, "no_implicit": true},
            {"id": 9, "element": "C",  "position": {"x": -1.6, "y": -1.8}, "explicit_h": 3, "no_implicit": true},
            {"id": 10, "element": "C", "position": {"x": -3.0, "y": -0.1}, "explicit_h": 3, "no_implicit": true},
            {"id": 11, "element": "C", "position": {"x": -2.2, "y": 1.6},  "explicit_h": 3, "no_implicit": true},
            {"id": 12, "element": "C", "position": {"x": -0.3, "y": 1.5},  "explicit_h": 3, "no_implicit": true},
            {"id": 13, "element": "C", "position": {"x": 0.2, "y": -0.8},  "explicit_h": 3, "no_implicit": true},
            {"id": 14, "element": "*", "position": {"x": -1.34, "y": 0.02}, "centroid": [4, 5, 6, 7, 8], "attachment": "multi_center", "no_implicit": true},
            {"id": 15, "element": "C", "position": {"x": 3.0, "y": -0.5}, "charge": -1, "explicit_h": 0, "no_implicit": true},
            {"id": 16, "element": "N", "position": {"x": 4.0, "y": -0.5}, "charge": 1,  "explicit_h": 0, "no_implicit": true},
            {"id": 17, "element": "C", "position": {"x": 5.0, "y": -0.5}, "explicit_h": 0, "no_implicit": true},
            {"id": 18, "element": "C", "position": {"x": 5.8, "y": -0.5}, "explicit_h": 3, "no_implicit": true},
            {"id": 19, "element": "C", "position": {"x": 5.0, "y": 0.5},  "explicit_h": 3, "no_implicit": true},
            {"id": 20, "element": "C", "position": {"x": 5.0, "y": -1.5}, "explicit_h": 3, "no_implicit": true},
            {"id": 21, "element": "C", "position": {"x": 2.0, "y": -1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 22, "element": "C", "position": {"x": 3.0, "y": -1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 23, "element": "*", "position": {"x": 2.5, "y": -1.5}, "centroid": [21, 22], "attachment": "multi_center", "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 3, "order": 1},
            {"a": 2, "b": 3, "order": 1},
            {"a": 4, "b": 5, "order": 1},
            {"a": 5, "b": 6, "order": 2},
            {"a": 6, "b": 7, "order": 1},
            {"a": 7, "b": 8, "order": 2},
            {"a": 8, "b": 4, "order": 1},
            {"a": 4, "b": 9, "order": 1},
            {"a": 5, "b": 10, "order": 1},
            {"a": 6, "b": 11, "order": 1},
            {"a": 7, "b": 12, "order": 1},
            {"a": 8, "b": 13, "order": 1},
            {"a": 1, "b": 14, "order": 1},
            {"a": 15, "b": 2, "order": 5},
            {"a": 15, "b": 16, "order": 3},
            {"a": 16, "b": 17, "order": 1},
            {"a": 17, "b": 18, "order": 1},
            {"a": 17, "b": 19, "order": 1},
            {"a": 17, "b": 20, "order": 1},
            {"a": 21, "b": 22, "order": 2},
            {"a": 23, "b": 2, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m = parse(drawing).unwrap();
    let pred = m.predict("1H").unwrap();
    let mut site_counts: Vec<usize> = pred.system.spins.iter().map(|s| s.count).collect();
    site_counts.sort_unstable();
    assert_eq!(site_counts, vec![1, 2, 2, 9, 15]);
    assert_eq!(site_counts.iter().sum::<usize>(), 29);
    // Bridging hydride site at id=3 starts in negative ppm hydride region
    let h_idx = pred.spin_for_atom(3).expect("bridging hydride site");
    assert!(pred.system.spins[h_idx].ppm < 0.0);
    // Cp* 15H site maps all 5 methyl carbons to the same spin
    let cp_idx = pred.spin_for_atom(9).expect("Cp* site");
    assert_eq!(pred.system.spins[cp_idx].count, 15);
    assert_eq!(pred.spin_for_atom(13), Some(cp_idx));
    // tBu 9H site maps all 3 methyl carbons to the same spin
    let tbu_idx = pred.spin_for_atom(18).expect("tBu site");
    assert_eq!(pred.system.spins[tbu_idx].count, 9);
    assert_eq!(pred.spin_for_atom(20), Some(tbu_idx));
    // Coordinated η²-C2H4 uses broadened organometallic prior (< 3.5 ppm)
    let eth_idx = pred.spin_for_atom(21).expect("ethylene site");
    assert!(pred.system.spins[eth_idx].ppm < 3.5);
}

#[test]
fn linked_imines_with_unlike_ends_can_exchange_as_whole_units() {
    let mut m = parse_unlaid("N=C(C)C(C)=N.[Ru]Cl.[CH-]1C=CC=C1").unwrap();
    for members in [vec![0, 1], vec![3, 5], (8..13).collect()] {
        m.attachments.push(renmr::structure::Attachment {
            endpoint: Some(6),
            members,
            order: 5,
            ..Default::default()
        });
    }
    let p = m.predict("1H").unwrap();
    let methyl = p.spin_for_atom(3).unwrap();
    assert_eq!(p.spin_for_atom(5), Some(methyl));
    assert_eq!(p.system.spins[methyl].copies, 2);
}

#[test]
fn separate_bridging_alkenes_still_pool_across_a_piano_stool_mirror() {
    // Each vinyl group is σ-bound to the first metal and η²-bound to
    // the second. Their only connecting paths run through the metals.
    let mut m = parse_unlaid("[Ru](C=C)C=C.[Ru]Cl.[CH-]1C=CC=C1").unwrap();
    for members in [vec![1, 2], vec![3, 4], (7..12).collect()] {
        m.attachments.push(renmr::structure::Attachment {
            endpoint: Some(5),
            members,
            order: 5,
            ..Default::default()
        });
    }
    let p = m.predict("1H").unwrap();
    for (a, b) in [(2, 4), (3, 5)] {
        let s = p.spin_for_atom(a).unwrap();
        assert_eq!(p.spin_for_atom(b), Some(s));
        assert_eq!(p.system.spins[s].copies, 2);
    }
}

#[test]
fn haptic_coordinated_rings_split_with_imine_oxygen_and_guard_rules() {
    // 1. η²-(C=N) coordinated 5-membered cyclic imine (6 ring protons <= 8):
    //    splits all 3 CH2 sites (C2, C3, C4 -> 6 sites), uses broadened metal-imine priors
    //    (N-CH2 ~3.50 ± 0.65, CH2-C=N ~2.35 ± 0.65) and asymmetric vicinal starts.
    let imine_ru = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 3, "element": "C", "position": {"x": 1.5, "y": 1.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 4, "element": "C", "position": {"x": 0.5, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 5, "element": "N", "position": {"x": -0.3, "y": 0.8}, "explicit_h": 0, "no_implicit": true},
            {"id": 6, "element": "C", "position": {"x": -1.0, "y": -0.5}, "explicit_h": 3, "no_implicit": true},
            {"id": 7, "element": "*", "position": {"x": -0.15, "y": 0.4}, "centroid": [1, 5], "attachment": "multi_center", "no_implicit": true},
            {"id": 8, "element": "Ru", "position": {"x": -1.2, "y": 1.0}, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 2, "b": 3, "order": 1},
            {"a": 3, "b": 4, "order": 1},
            {"a": 4, "b": 5, "order": 1},
            {"a": 5, "b": 1, "order": 2},
            {"a": 1, "b": 6, "order": 1},
            {"a": 7, "b": 8, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m = parse(imine_ru).unwrap();
    let pred = m.predict("1H").unwrap();
    // 3 split CH2 (6×1H) + 1 CH3 (3H) = 7 sites, 9H total.
    assert_eq!(pred.system.spins.len(), 7);
    assert_eq!(pred.system.spins.iter().map(|s| s.count).sum::<usize>(), 9);
    // Check =N-CH2 (atom 4) midpoint is 3.50 and CH2-C=N (atom 2) midpoint is 2.35.
    let avg_ppm = |atom_id: u64| -> f64 {
        let vals: Vec<f64> = pred
            .atom_ids
            .iter()
            .enumerate()
            .filter(|(_, ids)| ids.first() == Some(&atom_id))
            .map(|(idx, _)| pred.system.spins[idx].ppm)
            .collect();
        assert_eq!(vals.len(), 2, "atom {atom_id} should be split");
        0.5 * (vals[0] + vals[1])
    };
    assert!((avg_ppm(4) - 3.50).abs() < 1e-6);
    assert!((avg_ppm(2) - 2.35).abs() < 1e-6);

    // 2. η²-(C=C) dihydrofuran ring: O-CH2 gets -10 Hz geminal prior, C-CH2-C gets -13 Hz.
    let dhf_ru = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 3, "element": "C", "position": {"x": 1.5, "y": 1.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 4, "element": "C", "position": {"x": 0.5, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 5, "element": "O", "position": {"x": -0.3, "y": 0.8}, "explicit_h": 0, "no_implicit": true},
            {"id": 6, "element": "Ru", "position": {"x": -1.2, "y": 0.0}, "no_implicit": true},
            {"id": 7, "element": "Ru", "position": {"x": 0.5, "y": -1.2}, "no_implicit": true},
            {"id": 8, "element": "*", "position": {"x": 0.5, "y": 0.0}, "centroid": [1, 2], "attachment": "multi_center", "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 2},
            {"a": 2, "b": 3, "order": 1},
            {"a": 3, "b": 4, "order": 1},
            {"a": 4, "b": 5, "order": 1},
            {"a": 5, "b": 1, "order": 1},
            {"a": 6, "b": 1, "order": 1},
            {"a": 8, "b": 7, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m_dhf = parse(dhf_ru).unwrap();
    let p_dhf = m_dhf.predict("1H").unwrap();
    assert_eq!(p_dhf.system.spins.len(), 5); // C2(1H) + C3(2×1H) + C4(2×1H)
    let gem_for = |atom_id: u64| -> f64 {
        p_dhf
            .system
            .couplings
            .iter()
            .find(|j| p_dhf.atom_ids[j.a][0] == atom_id && p_dhf.atom_ids[j.b][0] == atom_id)
            .expect("geminal coupling")
            .hz
    };
    assert!((gem_for(3) + 13.0).abs() < 1e-6);
    assert!((gem_for(4) + 10.0).abs() < 1e-6);

    // 3. Dual-metal opposite-face haptic attachment on the same ring stays pooled.
    let dual_face = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 3, "element": "C", "position": {"x": 1.5, "y": 1.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 4, "element": "C", "position": {"x": 0.5, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 5, "element": "C", "position": {"x": -0.3, "y": 0.8}, "explicit_h": 2, "no_implicit": true},
            {"id": 6, "element": "*", "position": {"x": 0.5, "y": 0.0}, "centroid": [1, 2], "attachment": "multi_center", "no_implicit": true},
            {"id": 7, "element": "*", "position": {"x": 0.5, "y": 0.1}, "centroid": [1, 2], "attachment": "multi_center", "no_implicit": true},
            {"id": 8, "element": "Ru", "position": {"x": 0.5, "y": -1.2}, "no_implicit": true},
            {"id": 9, "element": "Ru", "position": {"x": 0.5, "y": 2.4}, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 2},
            {"a": 2, "b": 3, "order": 1},
            {"a": 3, "b": 4, "order": 1},
            {"a": 4, "b": 5, "order": 1},
            {"a": 5, "b": 1, "order": 1},
            {"a": 6, "b": 8, "order": 5, "display": "dashed"},
            {"a": 7, "b": 9, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m_dual = parse(dual_face).unwrap();
    assert_eq!(
        m_dual.predict("1H").unwrap().system.spins.len(),
        m_dual.predict_pooled("1H").unwrap().system.spins.len(),
        "dual-metal haptic ring should remain pooled"
    );

    // 4. η⁴-1,5-cyclooctadiene (12 ring protons > 8) stays pooled.
    let cod = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 3, "element": "C", "position": {"x": 2.0, "y": 0.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 4, "element": "C", "position": {"x": 2.0, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 5, "element": "C", "position": {"x": 1.0, "y": 2.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 6, "element": "C", "position": {"x": 0.0, "y": 2.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 7, "element": "C", "position": {"x": -1.0, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 8, "element": "C", "position": {"x": -1.0, "y": 0.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 9, "element": "*", "position": {"x": 0.5, "y": 1.0}, "centroid": [1, 2, 5, 6], "attachment": "multi_center", "no_implicit": true},
            {"id": 10, "element": "Rh", "position": {"x": 0.5, "y": 1.0}, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 2},
            {"a": 2, "b": 3, "order": 1},
            {"a": 3, "b": 4, "order": 1},
            {"a": 4, "b": 5, "order": 1},
            {"a": 5, "b": 6, "order": 2},
            {"a": 6, "b": 7, "order": 1},
            {"a": 7, "b": 8, "order": 1},
            {"a": 8, "b": 1, "order": 1},
            {"a": 9, "b": 10, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m_cod = parse(cod).unwrap();
    assert_eq!(
        m_cod.predict("1H").unwrap().system.spins.len(),
        m_cod.predict_pooled("1H").unwrap().system.spins.len(),
        "η⁴-COD (12H ring) should stay pooled"
    );
}

#[test]
fn reshiki_3d_conformer_imports_multicenter_bonds_and_skips_unoptimized_guesses() {
    // Optimized 3D model containing a multi-center "*" anchor bond should import cleanly.
    let optimized = r#"{
        "version": 15,
        "atoms": [
            {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 3, "element": "*", "position": {"x": 0.5, "y": 0.0}, "centroid": [1, 2], "attachment": "multi_center", "no_implicit": true},
            {"id": 4, "element": "Ru", "position": {"x": 0.5, "y": 1.5}, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 2},
            {"a": 3, "b": 4, "order": 5, "display": "dashed"}
        ],
        "models": [
            {
                "atoms": [
                    {"id": 0, "xyz": [0.0, 0.0, 0.0]},
                    {"id": 1, "xyz": [1.4, 0.0, 0.0]},
                    {"id": 2, "xyz": [0.7, 0.0, 0.0]},
                    {"id": 3, "xyz": [0.7, 2.1, 0.2]}
                ],
                "generated": {
                    "sources": [1, 2, 3, 4],
                    "elements": ["C", "C", "*", "Ru"],
                    "bonds": [[0, 1], [2, 3]]
                },
                "hydrogens": [
                    {"parent": 0, "xyz": [-0.5, -0.8, 0.4]},
                    {"parent": 0, "xyz": [-0.5, 0.8, -0.4]},
                    {"parent": 1, "xyz": [1.9, -0.8, 0.4]},
                    {"parent": 1, "xyz": [1.9, 0.8, -0.4]}
                ]
            },
            {
                "coordination_guess": true,
                "atoms": [
                    {"id": 1, "xyz": [0.0, 0.0, 0.0]},
                    {"id": 2, "xyz": [1.4, 0.0, 0.0]},
                    {"id": 4, "xyz": [0.7, 2.1, 0.2]}
                ]
            }
        ]
    }"#;
    let m = parse(optimized).unwrap();
    assert_eq!(
        m.conformers.len(),
        1,
        "optimized multi-center 3D model should import while coordination_guess is skipped"
    );
    assert_eq!(m.conformers[0].xyz.len(), 3);
    assert_eq!(m.conformers[0].hydrogens[&1].len(), 2);
    assert!(
        m.warnings
            .iter()
            .any(|w| w.contains("unoptimized ReShiki 3D"))
    );

    // Stale 3D model missing the multi-center haptic bond must be rejected.
    let stale_missing_haptic = optimized.replace("[[0, 1], [2, 3]]", "[[0, 1]]");
    let m_stale = parse(&stale_missing_haptic).unwrap();
    assert!(
        m_stale.conformers.is_empty(),
        "stale 3D model missing an expected haptic bond must be skipped"
    );
}

#[test]
fn organometallic_haptic_cp_chiral_ethylene_and_cyclohexadiene_priors() {
    // 1. 1,4-cyclohexadiene and γ-terpinene emit homoallylic 5J (~8 Hz) and
    //    allylic 4J (~1.5 Hz) priors, whereas bridged bicyclic dienes
    //    (norbornadiene, bicyclo[2.2.2]octadiene) must NOT receive them.
    for smiles in ["C1=CCC=CC1", "CC1=CCC(=CC1)C(C)C"] {
        let chd = parse(smiles).unwrap();
        let p_chd = chd.predict("1H").unwrap();
        assert!(
            p_chd
                .system
                .couplings
                .iter()
                .any(|c| (c.hz - 8.0).abs() < 0.5),
            "{smiles} should emit 5J homoallylic prior: {:?}",
            p_chd.system.couplings
        );
        assert!(
            p_chd
                .system
                .couplings
                .iter()
                .any(|c| (c.hz - 1.5).abs() < 0.3),
            "{smiles} should emit 4J cross-ring prior: {:?}",
            p_chd.system.couplings
        );
    }
    for (name, smiles) in [
        ("norbornadiene", "C1=CC2C=CC1C2"),
        ("bicyclo[2.2.2]octadiene", "C1=CC2C=CC1CC2"),
        ("bicyclo[4.2.2]deca-7,9-diene", "C1=CC2C=CC1CCCC2"),
    ] {
        let m = parse(smiles).unwrap();
        let p = m.predict("1H").unwrap();
        assert!(
            !p.system.couplings.iter().any(|c| (c.hz - 8.0).abs() < 0.5),
            "{name} must not emit planar 1,4-cyclohexadiene 5J prior: {:?}",
            p.system.couplings
        );
        assert!(
            !p.system.couplings.iter().any(|c| (c.hz - 1.5).abs() < 0.3),
            "{name} must not emit planar 1,4-cyclohexadiene 4J prior: {:?}",
            p.system.couplings
        );
    }

    // 2. Substituted η⁵-Cp ring CH prior stays near 4.8 ± 0.65 ppm with 3J/4J priors.
    let cp_chiral = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
            {"id": 2, "element": "Cl", "position": {"x": 1.2, "y": 0.8}, "no_implicit": true},
            {"id": 3, "element": "Br", "position": {"x": 1.2, "y": -0.8}, "no_implicit": true},
            {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
            {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
            {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
            {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
            {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 0, "no_implicit": true},
            {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
            {"id": 17, "element": "C", "position": {"x": -0.9, "y": 0.5}, "explicit_h": 3, "no_implicit": true},
            {"id": 18, "element": "C", "position": {"x": -1.2, "y": -1.6}, "explicit_h": 3, "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 1, "b": 3, "order": 1},
            {"a": 1, "b": 16, "order": 5, "display": "dashed"},
            {"a": 11, "b": 12, "order": 2},
            {"a": 12, "b": 13, "order": 1},
            {"a": 13, "b": 14, "order": 1},
            {"a": 14, "b": 15, "order": 2},
            {"a": 15, "b": 11, "order": 1},
            {"a": 11, "b": 17, "order": 1},
            {"a": 15, "b": 18, "order": 1}
        ]
    }"#;
    let m_chiral = parse(cp_chiral).unwrap();
    let p_chiral = m_chiral.predict("1H").unwrap();
    let cp_ch_idx = p_chiral
        .atom_ids
        .iter()
        .position(|ids| ids == &[12])
        .unwrap();
    assert!((p_chiral.system.spins[cp_ch_idx].ppm - 4.8).abs() < 0.1);
    assert!((p_chiral.system.spins[cp_ch_idx].sigma_ppm - 0.65).abs() < 0.05);
    assert!(
        p_chiral
            .system
            .couplings
            .iter()
            .any(|c| (c.hz - 2.5).abs() < 0.1)
    );
    assert!(
        p_chiral
            .system
            .couplings
            .iter()
            .any(|c| (c.hz - 2.0).abs() < 0.1)
    );

    // 3. η²-ethylene on a chiral metal center splits into 4 distinct 1H sites, while
    //    on an achiral mirror-symmetric center it stays pooled.
    let eth_template = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
            {"id": 2, "element": "Cl", "position": {"x": 1.2, "y": 0.8}, "no_implicit": true},
            {"id": 3, "element": "LIG2", "position": {"x": 1.2, "y": -0.8}, "no_implicit": true},
            {"id": 4, "element": "LIG3", "position": {"x": -1.2, "y": 0.8}, "no_implicit": true},
            {"id": 5, "element": "C", "position": {"x": -1.0, "y": -1.2}, "explicit_h": 2, "no_implicit": true},
            {"id": 6, "element": "C", "position": {"x": 0.0, "y": -1.6}, "explicit_h": 2, "no_implicit": true},
            {"id": 7, "element": "*", "position": {"x": -0.5, "y": -1.4}, "centroid": [5, 6], "attachment": "multi_center", "no_implicit": true}
        ],
        "bonds": [
            {"a": 1, "b": 2, "order": 1},
            {"a": 1, "b": 3, "order": 1},
            {"a": 1, "b": 4, "order": 1},
            {"a": 5, "b": 6, "order": 2},
            {"a": 1, "b": 7, "order": 5, "display": "dashed"}
        ]
    }"#;
    let eth_chiral = parse(&eth_template.replace("LIG2", "Br").replace("LIG3", "I")).unwrap();
    let p_eth_chiral = eth_chiral.predict("1H").unwrap();
    assert_eq!(
        p_eth_chiral.system.spins.len(),
        4,
        "chiral-metal η²-C₂H₄ should split into 4 distinct 1H sites"
    );
    assert_eq!(p_eth_chiral.system.couplings.len(), 6);
    let eth_achiral = parse(&eth_template.replace("LIG2", "Cl").replace("LIG3", "Cl")).unwrap();
    let p_eth_achiral = eth_achiral.predict("1H").unwrap();
    assert_eq!(
        p_eth_achiral.system.spins.len(),
        2,
        "achiral-metal η²-C₂H₄ should stay pooled as two CH₂ sites"
    );
    assert!(p_eth_achiral.system.spins.iter().all(|s| s.count == 2));

    // Square-planar 4-coordinate Pt(Cl)(Br)(I)(η²-C₂H₄) lies in a mirror plane
    // and must not be flagged as a chiral metal center.
    let eth_pt_planar = parse(
        &eth_template
            .replace("\"Ru\"", "\"Pt\"")
            .replace("LIG2", "Br")
            .replace("LIG3", "I"),
    )
    .unwrap();
    let p_eth_pt = eth_pt_planar.predict("1H").unwrap();
    assert_eq!(
        p_eth_pt.system.spins.len(),
        2,
        "square-planar Pt(Cl)(Br)(I)(η²-C₂H₄) should stay pooled as two CH₂ sites"
    );
    assert!(p_eth_pt.system.spins.iter().all(|s| s.count == 2));

    // 4. Oxygen-substituted η²-alkene receives a deshielded ~3.0 ppm shift prior vs ~2.4 ppm alkyl.
    let o_alkene = r#"{
        "version": 10,
        "atoms": [
            {"id": 1, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
            {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 3, "element": "C", "position": {"x": 2.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
            {"id": 4, "element": "O", "position": {"x": 0.5, "y": -1.0}, "no_implicit": true},
            {"id": 5, "element": "C", "position": {"x": 1.5, "y": -1.5}, "explicit_h": 2, "no_implicit": true},
            {"id": 6, "element": "C", "position": {"x": 2.5, "y": -1.0}, "explicit_h": 2, "no_implicit": true},
            {"id": 7, "element": "*", "position": {"x": 1.5, "y": 0.0}, "centroid": [2, 3], "attachment": "multi_center", "no_implicit": true}
        ],
        "bonds": [
            {"a": 2, "b": 3, "order": 2},
            {"a": 2, "b": 4, "order": 1},
            {"a": 4, "b": 5, "order": 1},
            {"a": 5, "b": 6, "order": 1},
            {"a": 6, "b": 3, "order": 1},
            {"a": 1, "b": 7, "order": 5, "display": "dashed"}
        ]
    }"#;
    let m_o_alk = parse(o_alkene).unwrap();
    let p_o_alk = m_o_alk.predict("1H").unwrap();
    let c2_idx = p_o_alk.atom_ids.iter().position(|ids| ids == &[2]).unwrap();
    assert!(
        (p_o_alk.system.spins[c2_idx].ppm - 3.0).abs() < 0.2,
        "heteroatom-substituted η²-C=C should start near 3.0 ppm, got {}",
        p_o_alk.system.spins[c2_idx].ppm
    );
}
