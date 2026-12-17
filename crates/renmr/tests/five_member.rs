use renmr::structure::parse_unlaid;

#[test]
fn alternating_mol_and_aromatic_smiles_agree_on_all_six_proton_pairs() {
    for (donor, smiles, alpha, beta, [j23, j24, j25, j34]) in [
        ("O", "o1cccc1", 7.42, 6.38, [1.8, 0.9, 1.5, 3.4]),
        ("S", "s1cccc1", 7.31, 7.09, [4.8, 1.0, 2.8, 3.5]),
    ] {
        let mol = format!(
            "  5  5  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 {donor}   0  0  0  0\n{}  1  2  1  0\n  2  3  2  0\n  3  4  1  0\n  4  5  2  0\n  5  1  1  0\nM  END",
            "    0.0000    0.0000    0.0000 C   0  0  0  0\n".repeat(4)
        );
        let drawn = parse_unlaid(&mol).unwrap();
        assert_eq!(drawn.bonds.iter().filter(|b| b.order == 2).count(), 2);
        for ring in [drawn, parse_unlaid(smiles).unwrap()] {
            assert!(ring.atoms.iter().all(|a| a.aromatic));
            let p = ring.predict("1H").unwrap();
            let shifts: Vec<_> = p.system.spins.iter().map(|s| s.ppm).collect();
            assert_eq!(shifts, [alpha, beta, beta, alpha]);
            let mut pairs: Vec<_> = p
                .system
                .couplings
                .iter()
                .map(|j| (j.a, j.b, j.hz))
                .collect();
            pairs.sort_by_key(|&(a, b, _)| (a, b));
            assert_eq!(
                pairs,
                [
                    (0, 1, j23),
                    (0, 2, j24),
                    (0, 3, j25),
                    (1, 2, j34),
                    (1, 3, j24),
                    (2, 3, j23)
                ]
            );
        }
    }
}

#[test]
fn substituent_effects_and_remaining_couplings_are_representation_independent() {
    for (aromatic, alternating) in [
        ("Cc1ccc(C=O)o1", "CC1=CC=C(C=O)O1"),
        ("O=C(O)c1cccs1", "O=C(O)C1=CC=CS1"),
        ("O=C(O)c1cocc1", "O=C(O)C1=COC=C1"),
    ] {
        for nucleus in ["1H", "13C"] {
            let system = |s| {
                let p = parse_unlaid(s).unwrap().predict(nucleus).unwrap();
                serde_json::to_value(p.system).unwrap()
            };
            assert_eq!(
                system(aromatic),
                system(alternating),
                "{aromatic} {nucleus}"
            );
        }
    }
}

#[test]
fn no_parent_ring_model_for_other_dienes_or_metal_bound_carbons() {
    for input in ["O1CC=CC1", "O=S1(=O)C=CC=C1", "C1=CC=CC1", "O1C=CC=C1[Ru]"] {
        let m = parse_unlaid(input).unwrap();
        assert!(m.atoms.iter().all(|a| !a.aromatic), "{input}");
        let p = m.predict("1H").unwrap();
        assert!(p.system.couplings.iter().any(|j| j.hz == 12.), "{input}");
    }
    let benzene = parse_unlaid("C1=CC=CC=C1").unwrap().predict("1H").unwrap();
    assert!(benzene.system.spins.iter().all(|s| s.ppm == 7.35));
    assert_eq!(
        benzene
            .system
            .couplings
            .iter()
            .filter(|j| j.hz == 7.8)
            .count(),
        6
    );
}
