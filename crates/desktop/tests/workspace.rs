//! Public workspace interactions on the same acquisitions used by the app.
use iced::keyboard::{Key, Modifiers};
use renmr_desktop::{Msg, Sheet, Tab, Workspace, plot};

fn demo() -> Workspace {
    let mut w = Workspace::default();
    let _ = w.update(Msg::Demo);
    assert_eq!(w.docs.len(), 3);
    w
}
#[test]
fn unlinked_imports_cannot_confirm_an_unknown() {
    let mut w = demo();
    assert!((w.docs[0].initial_signal().unwrap() - 4.208).abs() < 0.003);
    let carbon = &w.docs[1];
    assert!((carbon.carbon_solvent().unwrap() - 77.063).abs() < 0.01);
    assert!(carbon.initial_signal().unwrap() > 100.);
    let (i, hit) = w.correlation(carbon, 61.43).unwrap();
    assert_eq!(i, 2);
    assert!((hit.x_ppm - 4.215).abs() < 0.01);
    w.demo = false;
    assert!(w.correlation(&w.docs[1], 61.43).is_none());
    w.docs[2].include = true;
    assert!(w.correlation(&w.docs[1], 61.43).is_some());
    let duplicate = w.docs[2].clone();
    w.docs.push(duplicate);
    assert!(w.correlation(&w.docs[1], 61.43).is_none());
}
#[test]
fn minor_line_links_without_becoming_an_assignment() {
    let mut w = demo();
    let (i, c) = w.correlation(&w.docs[0], 1.959).unwrap();
    let (x, y) = (c.x_ppm, c.y_ppm);
    let _ = w.update(Msg::Follow(i, x, Some(y)));
    assert_eq!(w.selected, Some(x));
    assert_eq!(w.indirect_selected, Some(y));
    assert!(w.atom.is_none());
    let links = w.nearby_1d(&w.docs[i], x, y);
    assert!(
        links
            .iter()
            .any(|&(j, p)| j == 1 && (p - 21.226).abs() < 0.01)
    );
    let _ = w.update(Msg::PickLevel(10));
    assert!(w.correlation(&w.docs[0], 1.959).is_none());
    assert_eq!(w.docs[2].cross.len(), 4);
    let _ = w.update(Msg::FocusPair(x, y));
    assert!(w.docs[2].view.y[1] - w.docs[2].view.y[0] < 0.2);
    let _ = w.update(Msg::BackView);
    assert_eq!(w.docs[2].view.y, [0., 1.]);
}
#[test]
fn keyboard_shortcuts_obey_experiment_dimension() {
    let mut w = demo();
    let key = |s: &str| Msg::Shortcut(Key::Character(s.into()), Modifiers::empty());
    let _ = w.update(key("p"));
    assert_eq!(w.tool, plot::Tool::Pick);
    let _ = w.update(key("i"));
    assert_eq!(w.tool, plot::Tool::Integrate);
    let _ = w.update(Msg::Switch(2));
    // Peak picking is 1D-only; 2D stays in Zoom when `p` is pressed.
    let _ = w.update(key("p"));
    assert_ne!(w.tool, plot::Tool::Pick);
    // 2D supports cross-peak volume integration via `i`.
    let _ = w.update(key("i"));
    assert_eq!(w.tool, plot::Tool::Integrate);
    assert_eq!(w.sheet, Sheet::Integrals);
    let _ = w.update(Msg::Escape);
    assert_eq!(w.tool, plot::Tool::Zoom);
    let _ = w.update(Msg::Sheet(Sheet::Signals));
    let _ = w.update(Msg::Step(1));
    let p = &w.docs[2].cross[1];
    assert_eq!(
        (w.selected, w.indirect_selected),
        (Some(p.x_ppm), Some(p.y_ppm))
    );
    let _ = w.update(Msg::Shortcut(Key::Character("/".into()), Modifiers::SHIFT));
    assert_eq!(w.tab, Tab::Help);
    let _ = w.update(Msg::Escape);
    assert_eq!(w.tab, Tab::Structure);
}
#[test]
fn undo_restores_normalization_and_regions() {
    let mut w = demo();
    let p = w.docs[0].groups[1].ppm;
    let _ = w.update(Msg::Normalize(p));
    assert_eq!(w.docs[0].area_group().unwrap().ppm, p);
    assert!(!w.docs[0].area_calibrated());
    let _ = w.update(Msg::AreaUnits(2));
    let _ = w.update(Msg::Plot(plot::Action::Integrate(4.3, 4.1)));
    assert_eq!(w.sheet, Sheet::Integrals);
    let _ = w.update(Msg::Restore);
    assert!(w.docs[0].regions.is_empty());
    assert_eq!(w.docs[0].area_units, 2);
    assert!(w.docs[0].area_calibrated());
    let _ = w.update(Msg::Restore);
    assert_eq!(w.docs[0].area_units, 1);
    assert!(!w.docs[0].area_calibrated());
    let _ = w.update(Msg::Restore);
    assert_eq!(w.docs[0].area_units, 3);
    assert!(w.docs[0].area_calibrated());
    assert!((w.docs[0].area_reference.unwrap() - 2.280).abs() < 0.01);
}

#[test]
fn confirming_one_h_pins_the_automatic_signal_and_ignores_invalid_changes() {
    let mut w = demo();
    let _ = w.update(Msg::AutoArea);
    let ppm = w.docs[0].area_group().unwrap().ppm;
    assert_eq!(w.docs[0].area_units, 1);
    assert_eq!(w.docs[0].area_reference, None);
    assert!(!w.docs[0].area_calibrated());
    let _ = w.update(Msg::AreaUnits(1));
    assert_eq!(w.docs[0].area_reference, Some(ppm));
    assert!(w.docs[0].area_calibrated());
    let _ = w.update(Msg::AreaUnits(0));
    let _ = w.update(Msg::Normalize(ppm + 100.));
    let _ = w.update(Msg::AreaUnits(1));
    assert_eq!(w.docs[0].area_units, 1);
    assert_eq!(w.docs[0].area_reference, Some(ppm));
    let _ = w.update(Msg::Restore);
    assert_eq!(w.docs[0].area_reference, None);
    assert!(!w.docs[0].area_calibrated());
    let _ = w.update(Msg::Restore);
    assert_eq!(w.docs[0].area_units, 3);
    assert!(w.docs[0].area_calibrated());
}

#[test]
fn signed_peak_and_neighboring_lobe_are_independent_measurements() {
    let w = demo();
    let d = &w.docs[2];
    let peak = d
        .cross
        .iter()
        .find(|p| (p.y_ppm - 61.365).abs() < 0.01)
        .unwrap();
    let secondary = d
        .cross
        .iter()
        .find(|p| (p.y_ppm - 64.169).abs() < 0.01)
        .unwrap();
    assert!(peak.height > 0. && secondary.height < 0.);
    let (low, high) = plot::extrema(&d.spectrum, peak.x_ppm, peak.y_ppm);
    assert_eq!(high, peak.height);
    assert!(low < 0. && low.abs() < peak.height * 0.1);
    let _ = plot::extrema(
        &d.spectrum,
        d.spectrum.axes[0].ppm(0),
        d.spectrum.axes[1].ppm(0),
    );
}

#[test]
fn failed_candidate_and_missing_structure_leave_the_observations_intact() {
    let mut w = demo();
    let measured = w.docs[0].spectrum.clone();
    let source = w.source.clone();
    let _ = w.update(Msg::Pasted(Ok("invalid!()".to_owned())));
    assert_eq!(w.source, source);
    assert!(!w.status.is_empty());
    let _ = w.update(Msg::ClearStructure);
    assert!(w.molecule.is_none());
    assert!(std::sync::Arc::ptr_eq(&measured, &w.docs[0].spectrum));
    let _ = w.update(Msg::Restore);
    assert_eq!(w.source, source);
    assert!(w.molecule.is_some());
}

#[test]
fn side_lobes_stay_inspectable_without_counting_as_site_evidence() {
    let w = demo();
    let map = &w.docs[2];
    let mut flagged = 0;
    for c in &map.cross {
        if let Some((stronger, ratio)) = map.stronger_neighbor(c.x_ppm, c.y_ppm) {
            assert!(ratio >= 10.);
            assert!(stronger.height.abs() > c.height.abs());
            assert!(
                w.correlation(&w.docs[1], c.y_ppm)
                    .is_none_or(|(_, p)| p.x_ppm != c.x_ppm || p.y_ppm != c.y_ppm)
            );
            flagged += 1;
        }
    }
    assert!(flagged >= 3);
    assert!(w.docs[1].shared_carbon_window(14.247, map));
    let carbon = &w.docs[1];
    for (hsqc, center) in [(61.365, 61.429), (50.191, 50.168), (30.178, 30.192)] {
        assert!(!carbon.shared_carbon_window(hsqc, map));
        let flank = carbon
            .peaks
            .iter()
            .copied()
            .find(|&x| {
                carbon
                    .weak_flank_parent(x)
                    .is_some_and(|p| (p - center).abs() < 0.005)
            })
            .unwrap();
        assert!(w.correlation(carbon, flank).is_none());
        assert!(w.correlation(carbon, center).is_some());
    }
    assert_eq!(carbon.weak_flank_parent(14.286), None);
    assert_eq!(carbon.weak_flank_parent(14.105), None);
}
#[test]
fn carbon_proximity_uses_the_dominant_peak_without_silently_picking_between_alternatives() {
    let w = demo();
    let carbon = &w.docs[1];
    let peak = w.correlation(carbon, 30.192);
    assert!(peak.is_some(), "{:?}", w.docs[2].cross);
    let (_, c) = peak.unwrap();
    assert!((c.x_ppm - 2.288).abs() < 0.01);
}

#[test]
fn secondary_picks_remain_navigable_and_shared_carbons_are_all_listed() {
    let mut w = demo();
    let map = &w.docs[2];
    assert_eq!(map.secondary_start, 8);
    let first_secondary = map.cross[map.secondary_start];
    let last_main = map.cross[map.secondary_start - 1];
    let candidates = w.nearby_1d(map, 1.298, 14.247);
    for carbon in [14.105, 14.286] {
        assert!(
            candidates
                .iter()
                .any(|&(i, p)| i == 1 && (p - carbon).abs() < 0.001)
        );
    }
    let _ = w.update(Msg::Follow(2, last_main.x_ppm, Some(last_main.y_ppm)));
    let _ = w.update(Msg::Step(1));
    assert_eq!(w.selected, Some(first_secondary.x_ppm));
    assert_eq!(w.indirect_selected, Some(first_secondary.y_ppm));
    let _ = w.update(Msg::PickLevel(10));
    assert_eq!(w.docs[2].secondary_start, 4);
}

#[test]
fn phase_preview_is_disposable_and_does_not_change_the_processed_trace() {
    let mut w = demo();
    let original = w.docs[0].spectrum.clone();
    assert_eq!(w.docs[0].raw.scans, Some(8));
    assert_eq!(w.docs[0].raw.receiver_gain, Some(40.3));
    let _ = w.update(Msg::Tab(renmr_desktop::Tab::Process));
    let _ = w.update(Msg::Phase(0, 12.));
    let preview = w.phase_preview.as_ref().unwrap();
    assert_eq!(preview.len(), original.data.len());
    assert!(
        preview
            .iter()
            .zip(&original.data)
            .any(|(x, y)| (x - y.re).abs() > 0.1)
    );
    assert!(std::sync::Arc::ptr_eq(&original, &w.docs[0].spectrum));
    let _ = w.update(Msg::Escape);
    assert!(w.phase_preview.is_none());
    assert_eq!(w.docs[0].settings.phase0, 0.);
}

#[test]
fn offset_changes_only_display_and_overlay_restores_registration() {
    let mut w = demo();
    let original = w.docs[0].spectrum.clone();
    let x = w.docs[0].view.x;
    let _ = w.update(Msg::FitOffset(70));
    assert_eq!(w.fit_offset, 70);
    let _ = w.update(Msg::FitOffset(100));
    assert_eq!(w.fit_offset, 100);
    let _ = w.update(Msg::FitOffset(0));
    assert_eq!(w.fit_offset, 0);
    assert!(std::sync::Arc::ptr_eq(&original, &w.docs[0].spectrum));
    assert_eq!(x, w.docs[0].view.x);
}
