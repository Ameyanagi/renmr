//! Independent signal counts and whole-trace fit feedback.
use renmr::{
    Axis, C, Dataset, case,
    spin::{self, ProtonAssignment},
    structure,
};

const SOURCE: &str = "CC(COC)OC(=O)C";

fn sample() -> (Dataset, structure::Prediction, spin::Fit) {
    let axis = Axis {
        nucleus: "1H".into(),
        points: 24001,
        width_hz: 24001. * 500. / 3000.,
        frequency_mhz: 500.,
        center_ppm: 4. - 1. / 6000.,
        ..Default::default()
    };
    let ppm = (0..axis.points).map(|i| axis.ppm(i)).collect::<Vec<_>>();
    let molecule = structure::parse(SOURCE).unwrap();
    let mut model = molecule.predict("1H").unwrap();
    let mut truth = model.system.clone();
    model.split_proton_pair(2, &mut truth).unwrap();
    for (s, x) in truth
        .spins
        .iter_mut()
        .zip([1.218, 5.102, 3.376, 3.33, 2.078, 3.464])
    {
        s.ppm = x;
    }
    for (j, hz) in truth.couplings.iter_mut().zip([6.3, 4., 8., -13.]) {
        j.hz = hz;
    }
    truth.linewidth_hz = 1.5;
    let y = spin::simulate(&truth, &ppm, axis.frequency_mhz).unwrap();
    let ProtonAssignment::Whole { prediction, fit } =
        spin::assign_protons(&molecule, &ppm, &y, axis.frequency_mhz, || false).unwrap()
    else {
        panic!("Expected a whole-trace assignment");
    };
    let data = Dataset {
        axes: vec![axis],
        data: y.into_iter().map(C::from).collect(),
        processed: true,
        ..Default::default()
    };
    (data, prediction, fit)
}

#[test]
fn a_split_fit_can_explain_surplus_centers_without_rescoring_the_screen() {
    let (d, prediction, fit) = sample();
    let before = case::check(SOURCE, &[&d]).unwrap();
    assert!(before.poor_match && before.evidence[0].missing.is_empty());
    assert!(!before.evidence[0].unexplained.is_empty());
    assert!(fit.relative_error < 0.02);
    let Some(spin::MethyleneReview::Split { pooled_error, .. }) = fit.methylene else {
        panic!("Expected an explicit comparison to the pooled fit")
    };
    assert!(pooled_error > fit.relative_error + 0.02);
    assert!(
        fit.warnings
            .iter()
            .any(|s| s.contains("cannot establish the signs"))
    );
    let after = case::check_after_fit(SOURCE, &[&d], &prediction, &fit).unwrap();
    assert!(!after.poor_match, "{:?}", after.warnings);
    assert_eq!(after.score, before.score);
    assert_eq!(
        after.evidence[0].unexplained,
        before.evidence[0].unexplained
    );
    assert!(after.warnings.iter().any(|w| w.contains("split")));
}

#[test]
fn another_structure_or_trace_cannot_borrow_a_good_fit() {
    let (d, prediction, fit) = sample();
    let wrong = "CC(OC)COC(=O)C";
    let before = case::check(wrong, &[&d]).unwrap();
    assert!(before.poor_match);
    let after = case::check_after_fit(wrong, &[&d], &prediction, &fit).unwrap();
    assert_eq!(before.warnings, after.warnings);
    assert!(after.poor_match);
    let axis = &d.axes[0];
    let ppm = (0..axis.points).map(|i| axis.ppm(i)).collect::<Vec<_>>();
    let y = d.data.iter().map(|v| v.re).collect::<Vec<_>>();
    let ProtonAssignment::Whole {
        prediction: other,
        fit: trial,
    } = spin::assign_protons(
        &structure::parse(wrong).unwrap(),
        &ppm,
        &y,
        axis.frequency_mhz,
        || false,
    )
    .unwrap()
    else {
        panic!("Expected whole-trace comparison");
    };
    assert!(
        case::check_after_fit(wrong, &[&d], &other, &trial)
            .unwrap()
            .poor_match
    );
    let mut changed = d.clone();
    changed.data[0].re += 0.0001;
    assert!(
        case::check_after_fit(SOURCE, &[&changed], &prediction, &fit)
            .unwrap()
            .poor_match
    );
    let mut missing = d.clone();
    for (i, v) in missing.data.iter_mut().enumerate() {
        if missing.axes[0].ppm(i) > 4.8 {
            *v = C::default();
        }
    }
    for spectra in [vec![&missing], vec![&d, &missing]] {
        let check = case::check_after_fit(SOURCE, &spectra, &prediction, &fit).unwrap();
        assert!(check.poor_match);
        assert!(!check.evidence.last().unwrap().missing.is_empty());
    }
}

#[test]
fn a_narrow_unassigned_signal_blocks_reconciliation_even_at_low_rms_error() {
    let (mut d, prediction, mut fit) = sample();
    let i = 13500;
    d.data[i].re += 0.16;
    fit.residual[i] = d.data[i].re - fit.simulated[i];
    fit.relative_error = (fit.residual.iter().map(|r| r * r).sum::<f64>()
        / d.data.iter().map(|v| v.re * v.re).sum::<f64>())
    .sqrt();
    assert!(fit.relative_error < 0.04);
    assert!(
        case::check_after_fit(SOURCE, &[&d], &prediction, &fit)
            .unwrap()
            .poor_match
    );
}

#[test]
fn a_small_ripple_on_a_blended_shoulder_does_not_count_as_an_extra_spin() {
    let axis = Axis {
        nucleus: "1H".into(),
        points: 32001,
        width_hz: 32001. * 0.1,
        frequency_mhz: 400.,
        center_ppm: 4. - 0.000125,
        ..Default::default()
    };
    let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let molecule = structure::parse(SOURCE).unwrap();
    let mut model = molecule.predict("1H").unwrap();
    let mut truth = model.system.clone();
    model.split_proton_pair(2, &mut truth).unwrap();
    for (s, x) in truth
        .spins
        .iter_mut()
        .zip([1.2254, 5.0387, 3.4567, 3.4601, 2.0322, 3.5138])
    {
        s.ppm = x;
    }
    for (j, hz) in truth.couplings.iter_mut().zip([6.3, 3.8, 6.8, -11.1]) {
        j.hz = hz;
    }
    truth.linewidth_hz = 2.3;
    let mut y = spin::simulate(&truth, &ppm, axis.frequency_mhz).unwrap();
    // Small local maximum between the methoxy singlet and a methylene line.
    let i = ppm
        .iter()
        .position(|v| (*v - 3.48025).abs() < 0.0001)
        .unwrap();
    y[i] = y[i - 1].max(y[i + 1]) + 0.00035;
    let ProtonAssignment::Whole { prediction, fit } =
        spin::assign_protons(&molecule, &ppm, &y, axis.frequency_mhz, || false).unwrap()
    else {
        panic!()
    };
    let d = Dataset {
        axes: vec![axis],
        data: y.into_iter().map(C::from).collect(),
        processed: true,
        ..Default::default()
    };
    assert!(renmr::process::peaks(&d, 0.04).iter().any(|p| p.index == i));
    assert!(!renmr::process::auto_peaks(&d).iter().any(|p| p.index == i));
    assert!(case::check(SOURCE, &[&d]).unwrap().poor_match);
    let c = case::check_after_fit(SOURCE, &[&d], &prediction, &fit).unwrap();
    assert!(!c.poor_match, "{:?}", c.warnings);
}
