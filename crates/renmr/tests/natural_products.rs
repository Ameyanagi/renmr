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
        assert!(
            fit.relative_error < 0.65,
            "{id} left residual {}",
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
