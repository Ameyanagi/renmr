use renmr::process::{CarbonReferenceTier, Options, carbon_reference, process};
use renmr::{Axis, C, Dataset};

// Independent Lorentzians, specified in displayed ppm and peak height.
fn spectrum(solvent: &str, lines: &[(f64, f64)]) -> Dataset {
    let axis = Axis {
        nucleus: "13C".into(),
        frequency_mhz: 100.,
        center_ppm: 100.,
        width_hz: 24_000.,
        points: 65_536,
        ..Axis::default()
    };
    let data = (0..axis.points)
        .map(|i| {
            let ppm = axis.ppm(i);
            let y = lines
                .iter()
                .map(|&(p, h)| {
                    let hz = (ppm - p) * axis.frequency_mhz;
                    h / (1. + (hz / 0.8).powi(2))
                })
                .sum();
            C::new(y, 0.)
        })
        .collect();
    Dataset {
        processed: true,
        solvent: solvent.into(),
        axes: vec![axis],
        data,
        ..Dataset::default()
    }
}

const CHLOROFORM: [(f64, f64); 3] = [(76.78, 9.), (77.10, 10.), (77.42, 9.)];

fn septet(center: f64, j_hz: f64) -> impl Iterator<Item = (f64, f64)> {
    [1., 3., 6., 7., 6., 3., 1.]
        .into_iter()
        .enumerate()
        .map(move |(k, h)| (center + (k as f64 - 3.) * j_hz / 100., h))
}

#[test]
fn applying_a_proposal_adds_to_the_current_manual_offset() {
    let mut lines = CHLOROFORM.to_vec();
    lines.extend([(0.12, 2.), (148., 3.)]);
    let input = spectrum("CDCl₃", &lines);
    let mut options = Options {
        shift_ppm: 2.6,
        ..Options::default()
    };
    let current = process(&input, &options).unwrap();
    let proposal = carbon_reference(&current).unwrap();
    assert_eq!(proposal.tier, CarbonReferenceTier::Corroborated);
    assert_eq!(proposal.solvent_target_ppm, Some(77.16));
    assert_eq!(proposal.solvent_pattern_ppm.len(), 3);
    for (observed, (expected, _)) in proposal.solvent_pattern_ppm.iter().zip(CHLOROFORM) {
        assert!((observed - (expected + 2.6)).abs() < 0.001);
    }
    assert!((proposal.observed_ppm - 2.72).abs() < 0.001);
    assert_eq!(proposal.target_ppm, 0.);
    assert_eq!(proposal.offset_ppm, -proposal.observed_ppm);
    assert_eq!(current.axes[0].center_ppm, 102.6);
    assert_eq!(current.data, input.data);
    options.shift_ppm += proposal.offset_ppm;
    let corrected = process(&input, &options).unwrap();
    assert!(carbon_reference(&corrected).unwrap().offset_ppm.abs() < 0.001);
    assert_eq!(corrected.data, input.data);
}

#[test]
fn missing_conflicting_and_ambiguous_markers_leave_only_a_risky_solvent_estimate() {
    for markers in [
        &[][..],
        &[(2.5, 1.)],
        &[(0.05, 1.), (0.22, 2.)],
        &[(0.05, 1.), (0.10, 2.)],
    ] {
        let mut lines = CHLOROFORM.to_vec();
        lines.extend_from_slice(markers);
        let proposal = carbon_reference(&spectrum("CDCl3", &lines)).unwrap();
        assert_eq!(proposal.tier, CarbonReferenceTier::SolventOnly);
        assert!((proposal.observed_ppm - 77.10).abs() < 0.001);
        assert_eq!(proposal.target_ppm, 77.16);
        assert!((proposal.offset_ppm - 0.06).abs() < 0.001);
        assert!(!proposal.reason.is_empty());
    }
}

#[test]
fn competing_multiplets_and_inconsistent_solvent_labels_block_the_proposal() {
    let mut lines = CHLOROFORM.to_vec();
    lines.extend([(0., 5.), (134., 6.)]);
    for solvent in ["", "CDCl3/MeOD", "MeOD", "D2O", "H2O", "CHCl3"] {
        assert!(
            carbon_reference(&spectrum(solvent, &lines)).is_none(),
            "{solvent}"
        );
    }
    // The second complete triplet is below even the fifth strongest pick.
    lines.extend([(77.84, 2.), (78.16, 2.), (78.48, 2.)]);
    assert!(carbon_reference(&spectrum("CDCl3", &lines)).is_none());
}

#[test]
fn neither_a_weak_decoy_nor_a_mixture_qualifies_as_a_single_solvent() {
    let mut lines = CHLOROFORM.to_vec();
    lines.extend([
        (0., 3.),
        (10., 11.),
        (20., 12.),
        (30., 13.),
        (40., 14.),
        (50., 15.),
    ]);
    assert!(carbon_reference(&spectrum("CDCl3", &lines)).is_none());

    // The metadata declare only CDCl3, but methanol-d4 is also resolved.
    let mut mixture = CHLOROFORM.to_vec();
    mixture.push((0., 3.));
    mixture.extend(septet(49., 21.4));
    assert!(carbon_reference(&spectrum("CDCl3", &mixture)).is_none());
}

#[test]
fn carbon_deuterium_splitting_is_checked_in_hz() {
    let mut s = spectrum("CDCl3", &CHLOROFORM);
    // Preserve ppm spacing but change the field, so the lines are 48 Hz apart.
    s.axes[0].frequency_mhz *= 1.5;
    s.axes[0].width_hz *= 1.5;
    assert!(carbon_reference(&s).is_none());
}

#[test]
fn reject_incomplete_or_implausible_patterns_even_with_a_zero_marker() {
    for pattern in [
        &[][..],
        &CHLOROFORM[1..],
        &[(76.90, 9.), (77.10, 10.), (77.30, 9.)],
        &[(76.78, 0.1), (77.10, 10.), (77.42, 9.)],
    ] {
        let mut lines = pattern.to_vec();
        lines.extend([(0., 2.), (130., 1.)]);
        assert!(carbon_reference(&spectrum("CDCl3", &lines)).is_none());
    }
}

#[test]
fn deuterated_methyl_centers_require_a_complete_septet() {
    for (name, target, j) in [
        ("CD3OD", 49., 21.4),
        ("DMSO-d6", 39.52, 21.),
        ("Acetone", 29.84, 19.4),
    ] {
        let mut lines = vec![(-1.4, 2.)];
        lines.extend(septet(target - 1.4, j));
        let proposal = carbon_reference(&spectrum(name, &lines)).unwrap();
        assert_eq!(proposal.tier, CarbonReferenceTier::Corroborated);
        assert_eq!(proposal.solvent_pattern_ppm.len(), 7);
        assert_eq!(proposal.solvent_target_ppm, Some(target));
        assert!((proposal.offset_ppm - 1.4).abs() < 0.001);
        lines.pop();
        assert!(carbon_reference(&spectrum(name, &lines)).is_none());
    }
}

#[test]
fn heavy_water_alone_cannot_confirm_a_carbon_standard() {
    let s = spectrum("D2O", &[(-2.8, 3.), (35., 1.)]);
    let proposal = carbon_reference(&s).unwrap();
    assert_eq!(proposal.tier, CarbonReferenceTier::AqueousCandidate);
    assert!(proposal.solvent_pattern_ppm.is_empty());
    assert_eq!(proposal.solvent_target_ppm, None);
    assert!((proposal.offset_ppm - 2.8).abs() < 0.001);
    for lines in [
        &[(-2.8, 3.)][..],
        &[(35., 1.)],
        &[(-2.8, 3.), (0., 1.), (35., 1.)],
    ] {
        assert!(carbon_reference(&spectrum("D2O", lines)).is_none());
    }
}

#[test]
fn only_processed_positive_one_dimensional_carbon_spectra_are_eligible() {
    let mut s = spectrum("CDCl3", &CHLOROFORM);
    s.processed = false;
    assert!(carbon_reference(&s).is_none());
    s.processed = true;
    s.axes[0].nucleus = "1H".into();
    assert!(carbon_reference(&s).is_none());
    s.axes[0].nucleus = "¹³C".into();
    s.experiment = "dept135".into();
    assert!(carbon_reference(&s).is_none());
    s.experiment.clear();
    s.mixed_sign = Some(true);
    assert!(carbon_reference(&s).is_none());
    s.mixed_sign = None;
    assert!(carbon_reference(&s).is_some());
    s.axes.push(Axis::default());
    assert!(carbon_reference(&s).is_none());
}
