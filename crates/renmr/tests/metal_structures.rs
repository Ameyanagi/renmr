use renmr::structure::{is_metal, parse, parse_unlaid};

#[test]
fn bracketed_metal_hydrides_are_excluded_from_ligand_shift_estimates() {
    for metal in ["Pt", "Rh", "Pd", "Fe", "Ru"] {
        let m = parse(&format!("C[{metal}H2]C")).unwrap();
        let p = m.predict("1H").unwrap();
        assert_eq!(p.atom_ids, [vec![1], vec![3]], "{metal}");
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
