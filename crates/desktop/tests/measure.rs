//! Public editing operations on the packaged, measured ¹H acquisition.
use iced::keyboard::{Key, Modifiers, key::Named};
use renmr::process;
use renmr_desktop::{
    Msg, Sheet, Workspace,
    plot::{Action, Tool},
};

fn demo() -> Workspace {
    let mut w = Workspace::default();
    let _ = w.update(Msg::Demo);
    w
}
fn press(s: &str) -> Msg {
    Msg::Shortcut(Key::Character(s.into()), Modifiers::empty())
}
fn send(w: &mut Workspace, msg: Msg) {
    let _ = w.update(msg);
}

#[test]
fn manual_picks_can_be_removed_recovered_and_reset_without_changing_data() {
    let mut w = demo();
    let auto = w.docs[0].peaks.clone();
    let trace = w.docs[0].spectrum.clone();
    let integral = w.docs[0]
        .groups
        .iter()
        .find(|g| g.label == "t" && (g.ppm - 1.29).abs() < 0.003)
        .unwrap()
        .area;
    send(&mut w, press("p"));
    assert_eq!(w.tool, Tool::Pick);
    assert_eq!(w.sheet, Sheet::Peaks);
    send(&mut w, Msg::ClearPeaks);
    assert!(w.docs[0].groups.is_empty());
    assert!(w.docs[0].peaks.is_empty());
    let pick = || Msg::Plot(Action::Pick(1.295, 1.285, None));
    send(&mut w, pick());
    assert_eq!(w.docs[0].peaks.len(), 1);
    let picked = w.selected.unwrap();
    assert!((picked - 1.290).abs() < 0.001);
    send(&mut w, pick());
    assert_eq!(w.docs[0].peaks, vec![picked]);
    send(&mut w, Msg::Restore);
    assert!(
        w.docs[0].peaks.is_empty(),
        "a duplicate must not consume an Undo"
    );
    assert_eq!(w.tool, Tool::Pick);
    let max = trace.data.iter().map(|s| s.re).fold(0., f64::max);
    send(&mut w, Msg::Plot(Action::Pick(1.25, 1.33, Some(0.2 * max))));
    assert_eq!(w.docs[0].peaks.len(), 3);
    let group = &w.docs[0].groups[0];
    assert_eq!(group.label, "t");
    assert!((group.area - integral).abs() < integral * 0.01);
    send(
        &mut w,
        Msg::Shortcut(Key::Named(Named::Backspace), Modifiers::empty()),
    );
    assert_eq!(w.docs[0].peaks.len(), 2);
    send(&mut w, Msg::AutoPeaks);
    assert_eq!(w.docs[0].peaks, auto);
    assert!(std::sync::Arc::ptr_eq(&trace, &w.docs[0].spectrum));
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].peaks.len(), 2);
    send(&mut w, Msg::Switch(2));
    send(&mut w, press("k"));
    assert_eq!(w.tool, Tool::Zoom);
    assert_eq!(w.docs[2].spectrum.axes.len(), 2);
}
#[test]
fn independent_integrals_resize_split_and_preserve_the_chosen_reference() {
    let mut w = demo();
    send(&mut w, press("i"));
    assert_eq!(w.tool, Tool::Integrate);
    assert_eq!(w.sheet, Sheet::Integrals);
    assert_eq!(w.docs[0].regions.len(), w.docs[0].groups.len());
    send(&mut w, Msg::Clear);
    send(&mut w, Msg::Plot(Action::Integrate(4.1, 4.3)));
    send(&mut w, Msg::Plot(Action::Integrate(2.34, 2.22)));
    send(&mut w, Msg::RegionReference(1));
    send(&mut w, Msg::Units(3));
    let first = w.docs[0].regions[0];
    assert_eq!(first.0, 4.3);
    assert_eq!(first.1, 4.1);
    assert!((w.docs[0].relative_integral(1).unwrap() - 3.).abs() < 1e-8);
    send(&mut w, Msg::Plot(Action::Resize(0, 4.28, 4.12)));
    let d = &w.docs[0];
    let area = d.regions[0].2;
    assert_eq!(area, process::integrate(&d.spectrum, 4.28, 4.12));
    send(&mut w, Msg::Plot(Action::Split(4.201)));
    let d = &w.docs[0];
    assert_eq!(d.regions.len(), 3);
    assert!((d.regions[0].2 + d.regions[1].2 - area).abs() < 1e-7 * area);
    assert_eq!(d.region_reference, Some(2));
    send(&mut w, Msg::RemoveRegion(0));
    assert_eq!(w.docs[0].region_reference, Some(1));
    assert_eq!(w.docs[0].integral_units, Some(3));
    send(&mut w, Msg::RemoveRegion(1));
    assert!(w.docs[0].region_reference.is_none());
    assert_eq!(w.docs[0].relative_integral(0), None);
    assert!(w.docs[0].integral_units.is_none());
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].integral_units, Some(3));
    assert_eq!(w.tool, Tool::Integrate);
    send(&mut w, Msg::Escape);
    assert_eq!(w.tool, Tool::Zoom);
}
#[test]
fn measurement_edits_prevent_double_counting_and_make_auto_ranges_editable() {
    let mut w = demo();
    send(&mut w, Msg::AutoIntegrals);
    let d = &w.docs[0];
    assert_eq!(d.regions.len(), d.groups.len());
    assert_eq!(d.integral_units, Some(3));
    assert!((d.relative_integral(d.region_reference.unwrap()).unwrap() - 3.).abs() < 1e-6);
    for (r, g) in d.regions.iter().zip(&d.groups) {
        assert_eq!(r.2, g.area);
    }
    let original = d.regions.clone();
    send(&mut w, Msg::Plot(Action::Integrate(2.4, 2.1)));
    assert!(w.status.to_lowercase().contains("overlap"));
    assert_eq!(w.docs[0].regions, original);
    send(&mut w, Msg::Plot(Action::Integrate(2.4, 2.4)));
    send(&mut w, Msg::Plot(Action::Resize(0, 7.5, 0.1)));
    assert_eq!(w.docs[0].regions, original);
    send(&mut w, Msg::Restore);
    assert!(w.docs[0].regions.is_empty());
}

#[test]
fn click_targets_the_nearest_limb_and_drag_selects_a_new_line() {
    let mut w = demo();
    send(&mut w, press("p"));
    send(&mut w, Msg::ClearPeaks);
    // At low zoom the center of a triplet is inside the snap radius.
    // It is taller than the limb the cursor actually points to.
    send(&mut w, Msg::Plot(Action::Pick(1.324, 1.284, None)));
    let limb = w.selected.unwrap();
    assert!((limb - 1.304).abs() < 0.001, "{limb}");
    send(&mut w, Msg::Plot(Action::Pick(1.295, 1.285, None)));
    let center = w.selected.unwrap();
    let max = w.docs[0]
        .spectrum
        .data
        .iter()
        .map(|v| v.re)
        .fold(0., f64::max);
    send(&mut w, Msg::Plot(Action::Pick(1.27, 1.31, Some(max * 0.2))));
    let added = w.selected.unwrap();
    assert!((added - 1.275).abs() < 0.001, "{added}");
    send(
        &mut w,
        Msg::Shortcut(Key::Named(Named::Delete), Modifiers::empty()),
    );
    assert_eq!(w.docs[0].peaks, [limb, center]);
    send(&mut w, Msg::ClearPeaks);
    send(&mut w, Msg::Sheet(Sheet::Signals));
    assert_eq!(w.sheet, Sheet::Signals);
}

#[test]
fn zoom_on_an_integral_frames_its_bounds_without_inferring_a_site() {
    let mut w = demo();
    send(&mut w, Msg::Plot(Action::Integrate(2.35, 1.885)));
    let p = w.selected.unwrap();
    send(&mut w, Msg::Inspect(p));
    let d = &w.docs[0];
    let a = &d.spectrum.axes[0];
    let [left, right] = d
        .view
        .x
        .map(|u| a.ppm(0) - u * (a.points - 1) as f64 * a.step_ppm());
    assert!(
        left > 2.35 && right < 1.885 && left - right < 0.6,
        "{left} to {right}"
    );
    assert_eq!(w.focused_atom(), None);
}

#[test]
fn moving_a_shared_edge_preserves_total_area_and_invalidates_a_cut_reference() {
    let mut w = demo();
    send(&mut w, Msg::Plot(Action::Integrate(1.40, 1.26)));
    let area = w.docs[0].regions[0].2;
    send(&mut w, Msg::Plot(Action::Split(1.32)));
    send(&mut w, Msg::RegionReference(1));
    send(&mut w, Msg::Units(3));
    send(&mut w, Msg::Plot(Action::Resize(0, 1.4, 1.298)));
    let d = &w.docs[0];
    assert_eq!(d.regions[0].1, 1.298);
    assert_eq!(d.regions[1].0, 1.298);
    assert!((d.regions[0].2 + d.regions[1].2 - area).abs() < 1e-7 * area);
    assert_eq!(d.integral_units, None);
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].integral_units, Some(3));
    send(&mut w, Msg::Plot(Action::Resize(1, 1.317, 1.26)));
    assert_eq!(w.docs[0].integral_units, Some(3));
    assert_eq!(w.docs[0].regions[0].1, 1.317);
}

#[test]
fn endpoint_comparison_is_display_only_and_a_cut_through_a_line_warns() {
    let mut w = demo();
    send(&mut w, press("i"));
    send(&mut w, Msg::Clear);
    send(&mut w, Msg::Plot(Action::Integrate(2.34, 2.22)));
    send(&mut w, Msg::Units(3));
    let original = w.docs[0].regions.clone();
    assert!(!w.compare_integral);
    send(&mut w, Msg::CompareIntegral);
    assert!(w.compare_integral);
    assert_eq!(w.docs[0].regions, original);
    assert_eq!(w.docs[0].integral_units, Some(3));
    send(&mut w, Msg::Plot(Action::Split(2.280)));
    assert!(w.status.contains("Signal at shared edge"), "{}", w.status);
    send(&mut w, Msg::CompareIntegral);
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].regions, original);
    assert_eq!(w.docs[0].integral_units, Some(3));
}

#[test]
fn integral_tab_tracks_signals_until_boundaries_change() {
    let mut w = demo();
    send(&mut w, Msg::Sheet(Sheet::Integrals));
    assert_eq!(w.tool, Tool::Integrate);
    let count = w.docs[0].groups.len();
    assert_eq!(w.docs[0].regions.len(), count);
    let i = w.docs[0].region_reference.unwrap();
    send(&mut w, Msg::Units(6));
    assert_eq!(w.docs[0].area_units, 6);
    let (hi, lo, area) = w.docs[0].regions[i];
    send(&mut w, Msg::SplitIntegral);
    assert_eq!(w.tool, Tool::Split);
    send(&mut w, Msg::Plot(Action::Split((hi + lo) * 0.5)));
    assert_eq!(w.tool, Tool::Integrate);
    let d = &w.docs[0];
    assert!(d.custom_ranges);
    assert_eq!(d.integral_units, None);
    assert!((d.regions[i].2 + d.regions[i + 1].2 - area).abs() < area.abs() * 1e-8);
    assert_eq!(d.groups.len(), count);
    let custom = d.regions.clone();
    send(&mut w, Msg::Sheet(Sheet::Signals));
    send(&mut w, Msg::AreaUnits(9));
    send(&mut w, Msg::Sheet(Sheet::Integrals));
    assert_eq!(w.docs[0].regions, custom);
    assert_eq!(w.docs[0].integral_units, None);
    send(&mut w, Msg::AutoIntegrals);
    assert_eq!(w.docs[0].integral_units, Some(9));
    assert!(!w.docs[0].custom_ranges);
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].regions, custom);
    send(&mut w, Msg::Clear);
    send(&mut w, Msg::Sheet(Sheet::Signals));
    send(&mut w, Msg::Sheet(Sheet::Integrals));
    assert!(w.docs[0].regions.is_empty());
}

#[test]
fn apply_area_edits_requires_intact_line_membership_and_is_reversible() {
    let mut w = demo();
    send(&mut w, Msg::Integration);
    let i = w.docs[0].region_reference.unwrap();
    let (hi, lo, original) = w.docs[0].regions[i];
    let ppm = w.docs[0].groups[i].ppm;
    send(&mut w, Msg::Plot(Action::Resize(i, hi + 0.004, lo)));
    let edited = w.docs[0].regions[i].2;
    assert_ne!(edited, original);
    assert_eq!(w.docs[0].groups[i].area, original);
    send(&mut w, Msg::ApplySignalRanges);
    assert_eq!(w.sheet, Sheet::Signals);
    assert_eq!(w.docs[0].groups[i].area, edited);
    assert_eq!(w.docs[0].area_group().unwrap().ppm, ppm);
    send(&mut w, Msg::Integration);
    send(&mut w, Msg::AutoIntegrals);
    assert_eq!(w.docs[0].groups[i].area, original);
    assert!(w.docs[0].integral_units.is_none());
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].groups[i].area, edited);
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].groups[i].area, original);
    assert!(w.docs[0].custom_ranges);
    send(&mut w, Msg::Plot(Action::Resize(i, hi, ppm + 0.003)));
    send(&mut w, Msg::ApplySignalRanges);
    assert!(w.status.contains("signal center"));
    assert!(w.docs[0].custom_ranges);
    assert_eq!(w.docs[0].groups[i].area, original);
    send(&mut w, Msg::Plot(Action::Split((hi + ppm + 0.003) / 2.)));
    send(&mut w, Msg::ApplySignalRanges);
    assert!(w.status.contains("one range per signal"));
    assert_eq!(w.docs[0].regions.len(), w.docs[0].groups.len() + 1);
    assert!(w.docs[0].custom_ranges);
}

#[test]
fn integral_midpoints_never_become_apparent_signal_shifts() {
    let mut w = demo();
    send(&mut w, Msg::Integration);
    send(&mut w, Msg::Clear);
    send(&mut w, Msg::Plot(Action::Integrate(2.32, 2.16)));
    let center = w.selected.unwrap();
    assert!((center - 2.24).abs() < 1e-8);
    send(&mut w, Msg::Sheet(Sheet::Signals));
    assert!(
        w.selected.is_some_and(|v| (v - 2.28).abs() < 0.002),
        "{:?}",
        w.docs[0].groups.iter().map(|g| g.ppm).collect::<Vec<_>>()
    );
    send(&mut w, Msg::Integration);
    send(&mut w, Msg::Clear);
    // The slightly wider range includes a weak 2.150 ppm line. There
    // is no longer a unique signal target, even with the same midpoint.
    send(&mut w, Msg::Plot(Action::Integrate(2.4, 2.08)));
    send(&mut w, Msg::Sheet(Sheet::Signals));
    assert_eq!(w.selected, None);
}

#[test]
fn reopening_edits_does_not_reset_the_calibrated_area_for_drift_checks() {
    let mut w = demo();
    send(&mut w, Msg::Integration);
    send(&mut w, Msg::Units(6));
    let d = &w.docs[0];
    let i = d.region_reference.unwrap();
    let (hi, lo, area) = d.regions[i];
    let center = d.area_group().unwrap().ppm;
    let bound = |fraction: f64| {
        let (mut low, mut high) = (lo, center);
        for _ in 0..32 {
            let mid = (low + high) / 2.;
            if process::integrate(&d.spectrum, hi, mid) > fraction * area {
                low = mid;
            } else {
                high = mid;
            }
        }
        assert!(high < center);
        high
    };
    let (first, second) = (bound(0.9), bound(0.81));
    send(&mut w, Msg::Plot(Action::Resize(i, hi, first)));
    assert_eq!(w.docs[0].integral_units, Some(6));
    send(&mut w, Msg::ApplySignalRanges);
    assert_eq!(w.sheet, Sheet::Signals);
    send(&mut w, Msg::Integration);
    send(&mut w, Msg::Plot(Action::Resize(i, hi, second)));
    assert_eq!(w.docs[0].integral_units, None);
    assert!(w.status.contains("confirm"));
    send(&mut w, Msg::Restore);
    assert_eq!(w.docs[0].integral_units, Some(6));
    send(&mut w, Msg::Candidate("CCOC".into()));
    assert!(w.docs[0].area_calibrated());
    assert_eq!(w.docs[0].integral_units, Some(6));
}

#[test]
fn redo_tracks_measurements_across_experiments_and_discards_branches() {
    let mut w = demo();
    send(&mut w, Msg::PeakPicking);
    let original = w.docs[0].peaks.clone();
    let trace = w.docs[0].spectrum.clone();
    send(&mut w, Msg::ClearPeaks);
    assert_eq!(w.undo_name(), Some("clear peaks"));
    send(&mut w, Msg::Plot(Action::Pick(1.295, 1.285, None)));
    let manual = w.docs[0].peaks.clone();
    assert_eq!(manual.len(), 1);
    let picked = w.selected;
    let undo = || Msg::Shortcut(Key::Character("z".into()), Modifiers::COMMAND);
    let redo = || {
        Msg::Shortcut(
            Key::Character("Z".into()),
            Modifiers::COMMAND | Modifiers::SHIFT,
        )
    };
    send(&mut w, undo());
    assert!(w.docs[0].peaks.is_empty());
    assert_eq!(w.redo_name(), Some("peak picking"));
    send(&mut w, undo());
    assert_eq!(w.docs[0].peaks, original);
    assert_eq!(w.redo_name(), Some("clear peaks"));
    send(&mut w, redo());
    send(&mut w, redo());
    assert_eq!(w.docs[0].peaks, manual);
    assert_eq!(w.selected, picked);
    assert_eq!(w.tool, Tool::Pick);
    assert_eq!(w.redo_name(), None);
    assert!(std::sync::Arc::ptr_eq(&trace, &w.docs[0].spectrum));

    w.select(1);
    send(&mut w, undo());
    assert_eq!(w.active, 0);
    assert!(w.docs[0].peaks.is_empty());
    send(&mut w, redo());
    assert_eq!(w.active, 1);
    assert_eq!(w.docs[0].peaks, manual);
    send(&mut w, undo());
    send(&mut w, Msg::ClearPeaks); // no-op
    assert_eq!(w.redo_name(), Some("peak picking"));
    send(&mut w, Msg::AutoPeaks);
    send(&mut w, redo());
    assert_eq!(w.docs[0].peaks, original);
    assert_eq!(w.redo_name(), None);
}
