//! Exercise the public search path. The generator's shifts, J values and
//! site map never cross the input boundary.
use renmr::{
    spin::{Coupling, Spin, System, find_fragment, simulate},
    structure::parse,
};

#[test]
fn find_inequivalent_pair_in_the_presence_of_a_dominant_singlet() {
    let mol = parse("ClC(Br)CCl").unwrap();
    let ppm: Vec<_> = (0..20001).map(|i| i as f64 / 2500.).collect();
    let system = System {
        spins: [5.33, 3.12, 3.71]
            .map(|ppm| Spin {
                ppm,
                count: 1,
                sigma_ppm: 0.,
                pinned: false,
                copies: 1,
            })
            .to_vec(),
        couplings: [(0, 1, 8.5), (0, 2, 3.8), (1, 2, -13.)]
            .map(|(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .to_vec(),
        linewidth_hz: 1.1,
    };
    let mut y = simulate(&system, &ppm, 400.).unwrap();
    for (v, p) in y.iter_mut().zip(&ppm) {
        *v += 10. / (1. + ((p - 1.24) * 800.).powi(2));
    }
    let found = find_fragment(&mol, &ppm, &y, 400., || false).unwrap();
    assert!(
        found.window_error < 0.1,
        "{} {:?}",
        found.window_error,
        found.fit.system
    );
    assert_eq!(found.start.system.spins.len(), 3);
    for s in &system.spins {
        assert!(
            found
                .fit
                .system
                .spins
                .iter()
                .any(|p| (p.ppm - s.ppm).abs() < 0.002)
        );
    }
}

#[test]
fn shared_splittings_recover_a_faint_three_spin_network_amid_doublets() {
    let molecule = parse("BrC(Cl)CBr").unwrap();
    let ppm: Vec<_> = (0..=16000).map(|i| i as f64 / 2000.).collect();
    let system = System {
        spins: [5.6, 3.4, 3.9]
            .map(|ppm| Spin {
                ppm,
                count: 1,
                sigma_ppm: 0.,
                pinned: false,
                copies: 1,
            })
            .to_vec(),
        couplings: [(0, 1, 11.8), (0, 2, 4.1), (1, 2, -10.8)]
            .map(|(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .to_vec(),
        linewidth_hz: 1.2,
    };
    let mut y = simulate(&system, &ppm, 400.).unwrap();
    // The isolated CH is farther from the drawing prior and weaker than
    // any of these unrelated doublets. Both its splittings recur on the CH₂.
    for (k, center) in [2.4, 2.7, 3.0, 4.3, 4.6, 4.9].into_iter().enumerate() {
        let half = 2. + k as f64 * 0.6;
        for (v, p) in y.iter_mut().zip(&ppm) {
            for offset in [-half, half] {
                *v += 0.55 / (1. + (((p - center) * 400. - offset) / 0.6).powi(2));
            }
        }
    }
    let result = find_fragment(&molecule, &ppm, &y, 400., || false).unwrap();
    let fit = &result.fit.system;
    assert!((fit.spins[0].ppm - system.spins[0].ppm).abs() < 0.001);
    assert!((fit.couplings[2].hz + 10.8).abs() < 0.1);
    assert!(result.alternative.is_some());
}

#[test]
fn no_solution_without_spectral_evidence() {
    let mol = parse("ClCCCl").unwrap();
    let x: Vec<_> = (0..4096).map(|i| i as f64 / 500.).collect();
    assert!(find_fragment(&mol, &x, &vec![0.; x.len()], 400., || false).is_err());
    assert!(
        find_fragment(&mol, &x, &x, 400., || true)
            .unwrap_err()
            .contains("cancel")
    );
}

fn five_spin_trace() -> (System, Vec<f64>, Vec<f64>) {
    let x: Vec<_> = (0..32001).map(|i| 8. - i as f64 / 4000.).collect();
    let known = System {
        spins: [5.90, 1.64, 2.35, 3.21, 3.78]
            .map(|ppm| Spin {
                ppm,
                count: 1,
                sigma_ppm: 0.,
                pinned: false,
                copies: 1,
            })
            .to_vec(),
        couplings: [
            (0, 1, 4.2),
            (0, 2, 11.5),
            (1, 2, -13.7),
            (1, 3, 6.4),
            (1, 4, 3.1),
            (2, 3, 2.2),
            (2, 4, 8.7),
            (3, 4, -11.6),
        ]
        .map(|(a, b, hz)| Coupling {
            a,
            b,
            hz,
            sigma_hz: 0.,
        })
        .to_vec(),
        linewidth_hz: 1.05,
    };
    let mut y = simulate(&known, &x, 500.).unwrap();
    let mut state = 37564u32;
    for (v, p) in y.iter_mut().zip(&x) {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        *v += 0.001 * (state as f64 / u32::MAX as f64 - 0.5)
            + 2. / (1. + ((p - 6.8) * 1000.).powi(2));
    }
    (known, x, y)
}

#[test]
fn five_spin_recovery_from_shifted_noisy_trace() {
    let (known, x, y) = five_spin_trace();
    check_five_spin_assignment(&known, &x, &y);
}

#[test]
fn five_spin_recovery_after_jcamp_round_trip() {
    use std::fmt::Write;

    let (known, _, y) = five_spin_trace();
    let mut dx = String::from(
        "##DATA TYPE=NMR SPECTRUM
##.OBSERVE FREQUENCY=500
##.OBSERVE NUCLEUS=^1H
##NPOINTS=32001
##FIRSTX=8
##LASTX=0
##XUNITS=PPM
##XFACTOR=0.00025
##YFACTOR=0.0000001
##XYDATA=(X++(Y..Y))
",
    );
    for (i, chunk) in y.chunks(8).enumerate() {
        write!(dx, "{}", 32000 - 8 * i).unwrap();
        for value in chunk {
            write!(dx, " {}", (value * 1e7).round() as i32).unwrap();
        }
        dx.push('\n');
    }
    dx.push_str("##END=\n");
    let raw = renmr::read(&[("sample.dx", dx.as_bytes())]).unwrap();
    let data = renmr::process::process(&raw, &Default::default()).unwrap();
    let axis = &data.axes[0];
    let x: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let y: Vec<_> = data.data.iter().map(|v| v.re).collect();
    check_five_spin_assignment(&known, &x, &y);
}

fn check_five_spin_assignment(known: &System, x: &[f64], y: &[f64]) {
    let mol = parse("ClC(Br)CCCl").unwrap();
    let renmr::spin::ProtonAssignment::Local(found) =
        renmr::spin::assign_protons(&mol, x, y, 500., || false).unwrap()
    else {
        panic!("should find separate methylene resonances")
    };
    let fit = &found.fit.system;
    assert!(found.window_error < 0.1, "{} {:?}", found.window_error, fit);
    let order: Vec<_> = known
        .spins
        .iter()
        .map(|s| {
            fit.spins
                .iter()
                .position(|a| (a.ppm - s.ppm).abs() < 0.001)
                .unwrap()
        })
        .collect();
    for edge in &known.couplings {
        let (a, b) = (order[edge.a], order[edge.b]);
        let j = fit
            .couplings
            .iter()
            .find(|j| j.a == a.min(b) && j.b == a.max(b))
            .unwrap();
        assert!((j.hz - edge.hz).abs() < 0.5, "{j:?} vs {edge:?}");
    }
}

#[test]
fn strongly_coupled_abx_in_two_envelopes() {
    let mol = parse("ClC(Br)CCl").unwrap();
    let x: Vec<_> = (0..16001).map(|i| 7. - i as f64 / 3200.).collect();
    let known = System {
        spins: [5.42, 3.44, 3.47]
            .map(|ppm| Spin {
                ppm,
                count: 1,
                sigma_ppm: 0.,
                pinned: false,
                copies: 1,
            })
            .to_vec(),
        couplings: [(0, 1, 5.8), (0, 2, 10.2), (1, 2, -13.2)]
            .map(|(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .to_vec(),
        linewidth_hz: 1.25,
    };
    let y = simulate(&known, &x, 400.).unwrap();
    let result = find_fragment(&mol, &x, &y, 400., || false).unwrap();
    let fit = &result.fit.system;
    assert!(
        result.window_error < 0.05,
        "{} {:?}",
        result.window_error,
        fit
    );
    assert!((fit.spins[0].ppm - 5.42).abs() < 0.001);
    assert!((fit.couplings[2].hz + 13.2).abs() < 0.3);
}

#[test]
fn inconsistent_doublets_are_not_a_confident_network() {
    let m = parse("ClC(Br)CCl").unwrap();
    let x: Vec<_> = (0..20001).map(|i| i as f64 / 2500.).collect();
    let y: Vec<_> = x
        .iter()
        .map(|&p| {
            let mut v = 0.;
            for (center, a, b) in [(5.3, 8.5, 3.8), (3.1, 13., 6.), (3.7, 13., 2.)] {
                for f in [-a - b, -a + b, a - b, a + b] {
                    v += 1. / (1. + (800. * (p - center) - f).powi(2));
                }
            }
            v
        })
        .collect();
    if let Ok(result) = find_fragment(&m, &x, &y, 400., || false) {
        assert!(
            result.alternative.is_some(),
            "{} {:?}",
            result.window_error,
            result.fit.system
        );
    }
}

#[test]
fn automatic_fit_keeps_equivalent_methylene_pooled() {
    let m = parse("CCCl").unwrap();
    let known = m.predict("1H").unwrap();
    let ppm: Vec<_> = (0..16001).map(|i| 6. - i as f64 / 3000.).collect();
    let y = simulate(&known.system, &ppm, 500.).unwrap();
    let renmr::spin::ProtonAssignment::Whole { fit, .. } =
        renmr::spin::assign_protons(&m, &ppm, &y, 500., || false).unwrap()
    else {
        panic!("unexpected split")
    };
    assert_eq!(fit.system.spins[1].count, 2);
    assert!(fit.relative_error < 0.01);
}
