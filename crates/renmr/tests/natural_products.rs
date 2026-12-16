//! Real acquisitions. Only the drawing and raw ¹H files enter a fit.
//! The independent STAR table is evaluated after fitting by examples/natural_products.
use renmr::{open, process, spin, structure};
use std::path::Path;

fn entry(id: &str) -> (renmr::Dataset, structure::Molecule) {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(id);
    let input = open(&dir.join("nmr/set01/1H")).unwrap();
    let molecule =
        structure::parse(&std::fs::read_to_string(dir.join(format!("{id}.mol"))).unwrap()).unwrap();
    (input, molecule)
}

#[test]
fn large_natural_products_produce_traceable_fits_without_changing_exact_simulation() {
    for id in ["bmse000375", "bmse000525"] {
        let (raw, molecule) = entry(id);
        let spectrum = process::process(&raw, &Default::default()).unwrap();
        let a = &spectrum.axes[0];
        let x: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
        let y: Vec<_> = spectrum.data.iter().map(|v| v.re).collect();
        let sites = molecule.predict("1H").unwrap();
        assert!(spin::lines(&sites.system, a.frequency_mhz).is_err());
        let spin::ProtonAssignment::Whole { prediction, fit } =
            spin::assign_protons(&molecule, &x, &y, a.frequency_mhz, || false).unwrap()
        else {
            panic!("Missing the full structure")
        };
        assert!(fit.warnings.iter().any(|n| n.contains("cluster")));
        assert_eq!(prediction.atom_ids.len(), fit.system.spins.len());
        assert!(fit.clustered);
        assert_eq!(fit.simulated.len(), y.len());
        let mut combined = vec![0.; x.len()];
        for i in 0..fit.system.spins.len() {
            let contribution = fit.site_projection(i, &x, a.frequency_mhz).unwrap();
            for (v, part) in combined.iter_mut().zip(contribution) {
                *v += part;
            }
        }
        let error: f64 = fit
            .simulated
            .iter()
            .zip(combined)
            .map(|(full, sum)| (full - sum).powi(2))
            .sum();
        let energy: f64 = fit.simulated.iter().map(|v| v * v).sum();
        assert!(
            (error / energy).sqrt() < 1e-6,
            "Site traces for {id} do not reproduce the fit"
        );
        let limit = if id == "bmse000375" { 0.25 } else { 0.50 };
        assert!(
            fit.relative_error < limit,
            "{id} left residual {} (limit {limit})",
            fit.relative_error
        );
        for (i, &measured) in y.iter().enumerate() {
            assert!(
                (fit.simulated[i] + fit.residual[i] - measured).abs()
                    < 1e-6 * measured.abs().max(1.)
            );
        }
    }
}

#[test]
fn methyl_doublet_does_not_absorb_allylic_protons_or_a_reference() {
    let (raw, mol) = entry("bmse000778");
    let spectrum = process::process(&raw, &Default::default()).unwrap();
    let a = &spectrum.axes[0];
    let x: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
    let y: Vec<_> = spectrum.data.iter().map(|v| v.re).collect();
    let spin::ProtonAssignment::Whole { prediction, fit } =
        spin::assign_protons(&mol, &x, &y, a.frequency_mhz, || false).unwrap()
    else {
        panic!("Expected a whole-structure fit")
    };
    let shift = |parent| fit.system.spins[prediction.spin_for_atom(parent).unwrap()].ppm;
    for (id, value) in [
        (1, 1.014),
        (2, 1.014),
        (4, 5.439),
        (5, 2.601),
        (6, 2.601),
        (7, 5.439),
        (8, 2.202),
    ] {
        assert!(
            (shift(id) - value).abs() < 0.05,
            "C{id} fitted to {}",
            shift(id)
        );
    }
    // C3 is absent from the deposit's proton shift table. Do not score it.
    assert!(shift(3).abs() > 0.1);
}

#[test]
fn auto_splits_diastereotopic_ring_methylenes_only() {
    // L-menthone (bmse000375) has 3 diastereotopic cyclohexanone CH2 carbons -> 12 proton sites,
    // 3 geminal couplings at -13 Hz, per-proton vicinal estimates and a W-coupling.
    let (_, menthone) = entry("bmse000375");
    let pred = menthone.predict("1H").unwrap();
    assert_eq!(pred.system.spins.len(), 12);
    assert_eq!(pred.system.spins.iter().map(|s| s.count).sum::<usize>(), 18);
    let geminal: Vec<_> = pred
        .system
        .couplings
        .iter()
        .filter(|j| pred.atom_ids[j.a][0] == pred.atom_ids[j.b][0])
        .collect();
    assert_eq!(geminal.len(), 3);
    assert!(geminal.iter().all(|j| (j.hz + 13.0).abs() < 1e-9));
    // The deposited ring is nearly flat, so its ten H–C–C–H pairs take chair
    // values with both alkyl groups equatorial. Each ring methine proton is
    // then axial, anti to one proton of every ring CH₂ beside it.
    let ring = |hz: f64| {
        let chair = |j: &&renmr::spin::Coupling| j.sigma_hz == 1.8 && j.hz == hz;
        pred.system.couplings.iter().filter(chair).count()
    };
    assert_eq!((ring(12.0), ring(3.7), ring(3.0)), (4, 5, 1));
    // Pooled prediction preserves one site per parent for structure screening.
    assert_eq!(menthone.predict_pooled("1H").unwrap().system.spins.len(), 9);

    // Ethyl acetoacetate (bmse000944), PGMEA (acyclic chiral), epoxide, O-CH2-O acetal,
    // piperidine, 1,4-dioxane, and cyclohexane (including a 3D chair with explicit H!)
    // must keep their CH2 protons pooled in initial prediction.
    let (_, eaa) = entry("bmse000944");
    assert_eq!(eaa.predict("1H").unwrap().system.spins.len(), 4);
    for smiles in [
        "CC(COC)OC(=O)C",
        "C1CCCCC1",
        "C1CCNCC1",
        "C1COCCO1",
        "CC1OC1",
        "C1OCCO1",
    ] {
        let mol = structure::parse(smiles).unwrap();
        let p = mol.predict("1H").unwrap();
        let pooled = mol.predict_pooled("1H").unwrap();
        // Symmetry copies share a site. Count every parent once.
        assert_eq!(
            p.system.spins.iter().map(|s| s.copies).sum::<usize>(),
            pooled.system.spins.len(),
            "{smiles} should stay pooled"
        );
    }

    // Chiral 4-methyl-1,3-dioxolane (CC1COCO1): the O-CH2-O acetal stays pooled (2H),
    // while the O-CH2-CH(Me) carbon splits into 2x1H (total 5 sites: CH3, CH, O-CH2-O, CH2a, CH2b).
    let dioxolane = structure::parse("CC1COCO1").unwrap();
    let diox_pred = dioxolane.predict("1H").unwrap();
    assert_eq!(diox_pred.system.spins.len(), 5);
    assert_eq!(
        diox_pred
            .system
            .spins
            .iter()
            .filter(|s| s.count == 2)
            .count(),
        1,
        "O-CH2-O acetal in chiral 4-methyl-1,3-dioxolane must stay pooled"
    );

    // Ideal 3D chair cyclohexane with explicit axial/equatorial H must NOT split
    // (rapid ring inversion averages ax/eq at room temperature).
    let mut chair =
        structure::parse("C1([H])([H])C([H])([H])C([H])([H])C([H])([H])C([H])([H])C1([H])[H]")
            .unwrap();
    let mut xyz = std::collections::BTreeMap::new();
    let r_c = 1.45;
    let z_c = 0.25;
    let c_ids: Vec<u64> = chair
        .atoms
        .iter()
        .filter(|a| a.element == "C")
        .map(|a| a.id)
        .collect();
    for (k, &cid) in c_ids.iter().enumerate() {
        let ang = (k as f64) * std::f64::consts::TAU / 6.0;
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        let cx = r_c * ang.cos();
        let cy = r_c * ang.sin();
        let cz = sign * z_c;
        xyz.insert(cid, [cx, cy, cz]);
        let h_ids: Vec<u64> = chair
            .bonds
            .iter()
            .filter_map(|b| {
                if chair.atoms[b.a].id == cid && chair.atoms[b.b].element == "H" {
                    Some(chair.atoms[b.b].id)
                } else if chair.atoms[b.b].id == cid && chair.atoms[b.a].element == "H" {
                    Some(chair.atoms[b.a].id)
                } else {
                    None
                }
            })
            .collect();
        assert_eq!(h_ids.len(), 2);
        xyz.insert(h_ids[0], [cx, cy, cz + sign * 1.09]);
        xyz.insert(
            h_ids[1],
            [
                cx + 1.02 * ang.cos(),
                cy + 1.02 * ang.sin(),
                cz - sign * 0.36,
            ],
        );
    }
    chair.conformers.push(structure::Conformer {
        weight: 1.0,
        xyz,
        hydrogens: std::collections::BTreeMap::new(),
    });
    let chair_pred = chair.predict("1H").unwrap();
    assert_eq!(
        chair_pred.system.spins.len(),
        6,
        "3D chair cyclohexane must stay pooled"
    );
    assert!(chair_pred.system.spins.iter().all(|s| s.count == 2));

    // Monosubstituted methylcyclohexane has genuinely diastereotopic cis/trans ring faces.
    let me_cy = structure::parse("CC1CCCCC1").unwrap();
    assert_eq!(me_cy.predict("1H").unwrap().system.spins.len(), 12);

    // Symmetric polycyclic cages (bicyclo[2.2.2]octane, quinuclidine, adamantane) must
    // keep every bridge CH2 pooled.
    for smiles in [
        "C1CC2CCC1CC2",       // bicyclo[2.2.2]octane
        "C1CN2CCC1CC2",       // quinuclidine
        "C1C2CC3CC1CC(C2)C3", // adamantane
    ] {
        let mol = structure::parse(smiles).unwrap();
        let p = mol.predict("1H").unwrap();
        let pooled = mol.predict_pooled("1H").unwrap();
        assert_eq!(
            p.system.spins.len(),
            pooled.system.spins.len(),
            "symmetric cage {smiles} should stay pooled"
        );
    }

    // Norbornane: C7 (1-carbon bridge) has two identical 5-rings -> stays pooled (2H),
    // while C2/C3/C5/C6 have genuine exo/endo diastereotopic faces -> split into 8 sites (1H each).
    // Total sites: 2 CH bridgeheads + 1 pooled C7 (2H) + 8 exo/endo (1H) = 11 sites, 12H.
    let norbornane = structure::parse("C1CC2CCC1C2").unwrap();
    let norb_pred = norbornane.predict("1H").unwrap();
    assert_eq!(norb_pred.system.spins.len(), 11);
    assert_eq!(
        norb_pred
            .system
            .spins
            .iter()
            .map(|s| s.count)
            .sum::<usize>(),
        12
    );
    assert_eq!(
        norb_pred
            .system
            .spins
            .iter()
            .filter(|s| s.count == 2)
            .count(),
        1,
        "only the symmetric C7 bridge of norbornane should remain pooled"
    );

    // 2-Norbornanone breaks symmetry between the two 5-rings of C7 -> C7 also splits.
    let norbornanone = structure::parse("O=C1CC2CCC1C2").unwrap();
    let ket_pred = norbornanone.predict("1H").unwrap();
    assert!(
        ket_pred.system.spins.iter().all(|s| s.count == 1),
        "all CH2 carbons in 2-norbornanone (including C7) are diastereotopic"
    );

    // 2-Methylbicyclo[2.2.2]octane breaks mirror symmetry on its substituted bridge -> splits.
    let me_bco = structure::parse("CC1CC2CCC1CC2").unwrap();
    assert!(
        me_bco.predict("1H").unwrap().system.spins.len()
            > me_bco.predict_pooled("1H").unwrap().system.spins.len()
    );

    // Organic cyclic imine (1-pyrroline) gets =N-CH2 (~3.5 ppm) and CH2-C=N (~2.35 ppm) priors.
    let pyrroline = structure::parse("CC1=NCCC1").unwrap();
    let pyr_pred = pyrroline.predict("1H").unwrap();
    let n_ch2 = pyr_pred.spin_for_atom(4).unwrap();
    let c_ch2 = pyr_pred.spin_for_atom(6).unwrap();
    assert!(
        (pyr_pred.system.spins[n_ch2].ppm - 3.5).abs() < 1e-6,
        "=N-CH2 should start at 3.50 ppm, got {}",
        pyr_pred.system.spins[n_ch2].ppm
    );
    assert!(
        (pyr_pred.system.spins[c_ch2].ppm - 2.35).abs() < 1e-6,
        "CH2-C=N should start at 2.35 ppm, got {}",
        pyr_pred.system.spins[c_ch2].ppm
    );
}
