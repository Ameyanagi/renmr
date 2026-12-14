use renmr::spin::check_satellites;
use renmr::{Axis, C, Dataset, spin};
fn trace(lines: &[(f64, f64)]) -> Dataset {
    let a = Axis {
        nucleus: "1H".into(),
        points: 4096,
        frequency_mhz: 500.,
        center_ppm: 3.,
        width_hz: 512.,
        ..Default::default()
    };
    let data = (0..a.points)
        .map(|i| {
            let hz = (a.ppm(i) - 3.) * a.frequency_mhz;
            let y = lines
                .iter()
                .map(|&(x, h)| h / (1. + 4. * (x - hz).powi(2)))
                .sum::<f64>();
            C::from(y + 0.00002 * (i as f64 * 2.553).sin() + hz * 0.000001)
        })
        .collect();
    Dataset {
        processed: true,
        axes: vec![a],
        data,
        ..Default::default()
    }
}
const R: f64 = 0.0107 / (2. * (1. - 0.0107));
#[test]
fn read_only_with_two_measured_sides() {
    let d = trace(&[(0., 1.), (-64.5, R), (63., R)]);
    let mut g = spin::multiplets(&d);
    assert_eq!(g.len(), 3);
    g.reverse();
    let area: Vec<_> = g.iter().map(|p| p.area.to_bits()).collect();
    let h = check_satellites(&d, &g);
    assert_eq!(h.len(), 1);
    let h = h[0];
    assert_eq!((h.parent, h.high, h.low), (1, 2, 0));
    assert!((h.separation_hz - 127.5).abs() < 0.02);
    assert!((h.midpoint_offset_hz + 0.75).abs() < 0.02);
    assert_eq!(area, g.iter().map(|p| p.area.to_bits()).collect::<Vec<_>>());
    for i in 0..3 {
        let mut changed = g.clone();
        changed[i].additional_lines = 1;
        assert!(check_satellites(&d, &changed).is_empty());
        let mut changed = g.clone();
        changed[i].interval_ppm[0] = changed[i].ppm - 0.0001;
        assert!(check_satellites(&d, &changed).is_empty());
    }
}
#[test]
fn balanced_weak_triplets_and_impurities() {
    let clean = [(0., 1.), (-60., R), (60., R)];
    let check = |lines: &[(f64, f64)]| {
        let d = trace(lines);
        check_satellites(&d, &spin::multiplets(&d)).len()
    };
    assert_eq!(check(&clean), 1);
    for bad in [
        vec![(0., 1.), (-60., R)],
        vec![(0., 1.), (-60., R * 0.75), (60., R * 1.25)],
        vec![(0., 1.), (-60., R), (60., R), (61., 0.5 * R)],
        vec![(0., 1.), (-60., R), (60., R), (-84., R), (84., R)],
        vec![(0., 1.), (-60., R), (60., R), (7., 1.)],
    ] {
        assert_eq!(check(&bad), 0, "{bad:?}");
    }
}
#[test]
fn shared_partner_declines_both() {
    let mut lines = vec![(-60., 1.), (-120., R), (0., R)];
    let d = trace(&lines);
    assert_eq!(check_satellites(&d, &spin::multiplets(&d)).len(), 1);
    lines.extend([(60., 1.), (120., R)]);
    let d = trace(&lines);
    assert!(check_satellites(&d, &spin::multiplets(&d)).is_empty());
}
#[test]
fn disjoint_pairs_allowed() {
    let d = trace(&[
        (-100., 1.),
        (-160., R),
        (-40., R),
        (100., 1.),
        (160., R),
        (40., R),
    ]);
    assert_eq!(check_satellites(&d, &spin::multiplets(&d)).len(), 2);
}
fn repeated(weights: &[f64], partial: bool) -> Vec<(f64, f64)> {
    let mut lines = vec![];
    for (center, scale) in [(0., 1.), (64., R), (-66., R)] {
        for (i, weight) in weights.iter().enumerate() {
            let hz = 7. * (i as f64 - (weights.len() - 1) as f64 * 0.5);
            lines.push((center + hz, scale * weight));
        }
    }
    if partial {
        // Raises the automatic pick threshold above both weak outer lines.
        lines.push((135., 3.65));
    }
    lines
}
#[test]
fn repeated_profiles_need_trace_support_for_every_line() {
    for (weights, pattern, partial) in [
        (&[1., 1.][..], "d", "d"),
        (&[0.5, 1., 0.5], "t", "s"),
        (&[1. / 3., 1., 1., 1. / 3.], "q", "d"),
    ] {
        for reduced in [false, true] {
            let mut lines = repeated(weights, reduced);
            let data = trace(&lines);
            let mut groups = spin::multiplets(&data);
            groups.reverse();
            let hints = check_satellites(&data, &groups);
            assert_eq!(hints.len(), 1, "{groups:?}");
            let h = hints[0];
            assert_eq!(groups[h.parent].label, pattern);
            for index in [h.high, h.low] {
                assert_eq!(groups[index].label, if reduced { partial } else { pattern });
            }
            assert!((h.separation_hz - 130.).abs() < 0.05);
            assert!((h.midpoint_offset_hz + 1.).abs() < 0.05);
            // Remove a predicted outer transition without touching any picked
            // centers. The label alone must never stand in for the missing line.
            lines.remove(weights.len());
            let one_missing = trace(&lines);
            assert!(check_satellites(&one_missing, &groups).is_empty());
        }
    }
}
#[test]
fn extra_transition_and_uncertain_parent_veto_a_repeated_triplet() {
    let mut lines = repeated(&[0.5, 1., 0.5], true);
    let data = trace(&lines);
    let mut groups = spin::multiplets(&data);
    let h = check_satellites(&data, &groups)[0];
    groups[h.parent].additional_lines = 1;
    assert!(check_satellites(&data, &groups).is_empty());
    lines.push((72.5, 0.18 * R));
    let impure = trace(&lines);
    assert!(check_satellites(&impure, &spin::multiplets(&impure)).is_empty());
}
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn ethyl_acetoacetate_triplets_repeat_but_quartet_is_mixed() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures/bmse000944/nmr/set01/1H");
    let raw = renmr::open(&path).unwrap();
    let data = renmr::process::process(&raw, &Default::default()).unwrap();
    let groups = spin::multiplets(&data);
    let hints = check_satellites(&data, &groups);
    assert_eq!(hints.len(), 1);
    let h = hints[0];
    assert!((groups[h.parent].ppm - 1.290).abs() < 0.002);
    assert_eq!(groups[h.high].label, "t");
    assert_eq!(groups[h.low].label, "t");
    assert!((h.separation_hz - 127.2).abs() < 0.1);
    assert!(h.agreement >= 0.90);
}
