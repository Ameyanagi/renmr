//! Public editing operations on the packaged, measured ¹H acquisition.
use iced::keyboard::{Key, Modifiers, key::Named};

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
