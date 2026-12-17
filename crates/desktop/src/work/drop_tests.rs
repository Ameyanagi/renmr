//! Route a real JCAMP import through the iced task and native worker. The
//! production UI uses the same messages with an async browser worker.
use super::*;
use iced::futures::{StreamExt, executor::block_on};
use iced_runtime::{Action, task::into_stream};

fn run(w: &mut Workspace, msg: Msg) {
    let task = w.update(msg);
    finish(w, task);
}

fn finish(w: &mut Workspace, task: Task<Msg>) {
    let mut tasks = vec![task];
    while let Some(task) = tasks.pop() {
        if let Some(mut stream) = into_stream(task) {
            while let Some(action) = block_on(stream.next()) {
                if let Action::Output(m) = action {
                    tasks.push(w.update(m));
                }
            }
        }
    }
    assert!(w.busy.is_none(), "{}", w.status);
    assert!(w.errors.is_empty(), "{:?}", w.errors);
}

fn ethyl() -> (String, Vec<u8>) {
    ethyl_with_extra(0.)
}

fn ethyl_with_extra(height: f64) -> (String, Vec<u8>) {
    let axis = renmr::Axis {
        points: 16384,
        nucleus: "1H".into(),
        width_hz: 2400.,
        frequency_mhz: 400.,
        center_ppm: 2.,
        ..Default::default()
    };
    let mut system = structure::parse("CCCl")
        .unwrap()
        .predict("1H")
        .unwrap()
        .system;
    for spin in &mut system.spins {
        spin.ppm = if spin.count == 3 { 1.42 } else { 3.52 };
    }
    system.couplings[0].hz = 7.2;
    system.linewidth_hz = 1.15;
    let grid: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let mut y = spin::simulate(&system, &grid, 400.).unwrap();
    for (v, ppm) in y.iter_mut().zip(&grid) {
        *v += height / (1. + (800. * (ppm - 4.6)).powi(2));
    }
    let trace = Dataset {
        processed: true,
        axes: vec![axis],
        data: y.into_iter().map(|v| renmr::C::new(v, 0.)).collect(),
        ..Default::default()
    };
    (
        "ethyl.jdx".into(),
        renmr::jcamp::write(&trace, "ethyl").unwrap().into_bytes(),
    )
}

#[test]
fn documented_standard_needs_a_line_and_confirmation_before_the_axis_moves() {
    use renmr::process::ProtonStandard::{Dss, Tms};
    for (solvent, kind, observed) in [("D2O", Dss, -0.12), ("DMSO-d6", Tms, 0.04)] {
        let axis = renmr::Axis {
            points: 32768,
            nucleus: "1H".into(),
            width_hz: 5000.,
            frequency_mhz: 500.,
            center_ppm: 4.,
            ..Default::default()
        };
        let mut seed = 163_u32;
        let water: Vec<_> = (0..axis.points)
            .map(|i| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                let noise = 0.0002 * (seed as f64 / u32::MAX as f64 - 0.5);
                renmr::C::from(noise + 2. / (1. + ((axis.ppm(i) - 4.7) * 1250.).powi(2)))
            })
            .collect();
        let mut trace = Dataset {
            processed: true,
            solvent: solvent.into(),
            axes: vec![axis.clone()],
            data: water,
            ..Default::default()
        };
        let mut w = Workspace::default();
        w.docs.push(
            Document::new(
                "No standard".into(),
                Arc::new(trace.clone()),
                Document::defaults(&trace),
            )
            .unwrap(),
        );
        w.select(0);
        run(&mut w, Msg::Tab(Tab::Reference));
        assert_eq!(w.docs[0].standard_option(), Some(kind));
        run(&mut w, Msg::DeclareStandard);
        assert!(w.docs[0].marker.is_none() && w.reference.is_empty());
        for (i, z) in trace.data.iter_mut().enumerate() {
            z.re += 0.006 / (1. + ((axis.ppm(i) - observed) * 1250.).powi(2));
        }
        w.docs.push(
            Document::new(
                "Known sample".into(),
                Arc::new(trace.clone()),
                Document::defaults(&trace),
            )
            .unwrap(),
        );
        w.select(1);
        run(&mut w, Msg::Tab(Tab::Reference));
        let before = w.docs[1].spectrum.clone();
        assert!(w.docs[1].marker.is_none());
        run(&mut w, Msg::DeclareStandard);
        let line = w.selected.unwrap();
        assert!((line - observed).abs() < 0.0001);
        assert_eq!(w.reference, "0");
        assert!(Arc::ptr_eq(&w.docs[1].spectrum, &before));
        assert_eq!(w.docs[1].settings.shift_ppm, 0.);
        assert!(w.docs[1].marker.is_some());
        run(&mut w, Msg::SetReference);
        let d = &w.docs[1];
        assert!((d.spectrum.axes[0].center_ppm - (axis.center_ppm - line)).abs() < 1e-9);
        assert!(d.standard_option().is_none());
        assert_eq!(d.spectrum.data, before.data);
        assert_eq!(d.marker.as_ref().unwrap().observed, line);
        run(&mut w, Msg::Restore);
        assert_eq!(w.docs[1].settings.shift_ppm, 0.);
        run(&mut w, Msg::Restore);
        assert!(w.docs[1].marker.is_none());
    }
}

fn overlapping_signals(edge_height: f64) -> Workspace {
    // Two unequal lines about 14 Hz apart in one unresolved 400 MHz group.
    let axis = renmr::Axis {
        points: 16384,
        nucleus: "1H".into(),
        width_hz: 2400.,
        frequency_mhz: 400.,
        center_ppm: 2.,
        ..Default::default()
    };
    let trace = Dataset {
        processed: true,
        data: (0..axis.points)
            .map(|i| {
                let line = |ppm: f64| 1. / (1. + ((axis.ppm(i) - ppm) * 200.).powi(2));
                renmr::C::from(
                    line(1.684) + 0.65 * line(1.719) + edge_height * line(1.757) + 0.3 * line(1.0),
                )
            })
            .collect(),
        axes: vec![axis],
        ..Default::default()
    };
    let mut w = Workspace::default();
    let options = Document::defaults(&trace);
    w.docs
        .push(Document::new("Overlap".into(), Arc::new(trace), options).unwrap());
    w.select(0);
    w.set_structure("CCCl".into());
    run(&mut w, Msg::BeginAssignments);
    w
}

#[test]
fn guided_signals_select_the_measured_group_from_either_outer_line() {
    let mut w = overlapping_signals(0.);
    let group = &w.docs[0].groups[0];
    assert_eq!(group.label, "m");
    let center = group.ppm;
    let next = w.docs[0].groups[1].ppm;
    for apex in [1.684, 1.719] {
        run(&mut w, Msg::Locate(plot::Action::Select(apex)));
        let d = &w.docs[0];
        assert_eq!(w.selected, Some(apex));
        assert!(d.group(apex).is_none());
        let row = d.measured_group(w.focus().unwrap()).unwrap();
        assert_eq!(row.ppm, center);
        assert!(d.can_split_signal(row.ppm));
        assert_eq!(d.resolvable_manual_target(apex, None), Some((center, None)));
        run(&mut w, Msg::Step(1));
        assert_eq!(w.selected, Some(next));
    }
    run(&mut w, Msg::Locate(plot::Action::Select(1.35)));
    assert!(w.docs[0].measured_group(w.focus().unwrap()).is_none());
    run(&mut w, Msg::SplitSignal(center));
    for apex in [1.684, 1.719] {
        let group = w.docs[0].measured_group(apex).unwrap();
        assert!((group.ppm - apex).abs() < 0.001);
    }
    run(&mut w, Msg::Locate(plot::Action::Select(1.719)));
    run(&mut w, Msg::Atom(1));
    assert!((w.docs[0].manual_assignments[0].ppm - 1.719).abs() < 0.001);
}

#[test]
fn guided_split_at_click_separates_the_strong_lines_instead_of_a_weak_edge() {
    use iced::keyboard::{Key, Modifiers};

    let mut w = overlapping_signals(0.07);
    let d = &w.docs[0];
    let groups = d.groups.clone();
    let peaks = d.peaks.clone();
    let center = groups[0].ppm;
    let click = 1.7013;
    let cut = d.signal_cut_at(click).unwrap();
    assert!((1.684..1.719).contains(&cut));
    assert_eq!(d.signal_cut_at(center), Some(cut));
    assert_eq!(d.signal_cut_at(1.690), Some(cut));
    assert_eq!(d.signal_cut_at(peaks[0]), None);
    assert_eq!(d.signal_cut_at(1.35), None);

    run(&mut w, Msg::SplitSignal(center));
    let d = &w.docs[0];
    assert_eq!(d.groups.len(), groups.len() + 1);
    assert_eq!(d.manual_anchor_1d(1.684), d.manual_anchor_1d(1.719));
    assert_ne!(d.manual_anchor_1d(1.719), d.manual_anchor_1d(1.757));
    run(&mut w, Msg::Restore);

    run(&mut w, Msg::BeginAssignments);
    run(&mut w, Msg::Locate(plot::Action::Select(click)));
    run(&mut w, Msg::Atom(1));
    let assignment = w.docs[0].manual_assignments[0].clone();
    assert_eq!(assignment.ppm, center);
    run(&mut w, Msg::SplitSignalAt(click));
    let d = &w.docs[0];
    assert_eq!(d.groups.len(), groups.len() + 1);
    assert_eq!(d.measured_group(1.719).unwrap().interval_ppm[0], cut);
    assert_eq!(d.measured_group(1.684).unwrap().interval_ppm[1], cut);
    assert_eq!(d.peaks, peaks);
    assert!(d.manual_assignments.is_empty());
    let undo = Msg::Shortcut(Key::Character("z".into()), Modifiers::COMMAND);
    run(&mut w, undo);
    assert_eq!(w.docs[0].groups, groups);
    assert_eq!(w.docs[0].manual_assignments, [assignment]);
    let redo = Msg::Shortcut(Key::Character("y".into()), Modifiers::CTRL);
    run(&mut w, redo);
    assert_eq!(w.docs[0].groups.len(), groups.len() + 1);
    assert!(w.docs[0].manual_assignments.is_empty());
}

#[test]
fn guided_auto_fit_keeps_labels_separate_until_the_user_applies_them() {
    let mut w = Workspace::default();
    run(&mut w, Msg::Picked(Ok(vec![ethyl()])));
    w.set_structure("CCCl".into());
    run(&mut w, Msg::BeginAssignments);
    // Deliberately label the quartet as the methyl. The independent search
    // should still put the methyl on the triplet.
    run(&mut w, Msg::Plot(plot::Action::Select(3.52)));
    run(&mut w, Msg::Atom(1));
    let label = w.docs[0].manual_assignments[0].clone();
    assert!((label.ppm - 3.52).abs() < 0.005);
    run(&mut w, Msg::Fit);
    let result = w.docs[0].analysis.as_ref().unwrap().clone();
    let methyl = result.prediction.spin_for_atom(1).unwrap();
    assert!((result.fit.system.spins[methyl].ppm - 1.42).abs() < 0.005);
    assert_eq!(w.docs[0].manual_assignments[0], label);
    assert!(!w.assign_mode && w.simulation.model.is_none());

    run(&mut w, Msg::UseAssignments { lock: true });
    let draft = &w.simulation.model.as_ref().unwrap().start;
    assert!(draft.spins[methyl].pinned);
    assert_eq!(draft.spins[methyl].ppm, label.ppm);
    run(&mut w, Msg::Restore);
    assert!(w.simulation.model.is_none());
    assert_eq!(w.docs[0].manual_assignments, [label]);
    let restored = &w.docs[0].analysis.as_ref().unwrap().fit.system.spins[methyl];
    assert!(!restored.pinned);
    assert_eq!(restored.ppm, result.fit.system.spins[methyl].ppm);
}

#[test]
fn guided_clicks_seed_then_lock_a_partial_fit_and_allow_another_pass() {
    use crate::SimulationField::{Coupling, Shift};
    for local in [false, true] {
        let mut w = Workspace::default();
        run(&mut w, Msg::Picked(Ok(vec![ethyl()])));
        w.set_structure("CCCl".into());
        w.selected = None;
        run(&mut w, Msg::BeginAssignments);
        assert!(w.assign_mode && !w.sheet_hidden);
        assert_eq!(w.sheet, Sheet::Signals);
        run(&mut w, Msg::Plot(plot::Action::Select(1.42)));
        run(&mut w, Msg::Atom(1));
        assert_eq!(w.docs[0].manual_assignments.len(), 1, "{}", w.status);
        let measured = w.docs[0].manual_assignments[0].ppm;
        assert!((measured - 1.42).abs() < 0.005);
        run(&mut w, Msg::EditStart(Shift(1), "3.52231".into()));
        run(&mut w, Msg::UseAssignments { lock: false });
        assert_eq!(w.sheet, Sheet::Simulation);
        assert!(!w.assign_mode && w.docs[0].analysis.is_none());
        let start = &w.simulation.model.as_ref().unwrap().start;
        assert_eq!(start.spins[0].ppm, measured);
        assert!(!start.spins[0].pinned);
        assert_eq!(start.spins[1].ppm, 3.52231);
        run(&mut w, Msg::UseAssignments { lock: true });
        run(&mut w, Msg::EditStart(Coupling(0), "-7.201234".into()));
        run(&mut w, Msg::ToggleStartLock(Coupling(0)));
        assert_eq!(
            w.simulation.model.as_ref().unwrap().start.couplings[0].sigma_hz,
            0.
        );
        run(&mut w, Msg::Restore);
        assert_eq!(w.simulation.edits[&Coupling(0)], "-7.201234");
        run(&mut w, Msg::ToggleStartLock(Coupling(0)));
        run(&mut w, if local { Msg::FitNear } else { Msg::Fit });
        let a = w.docs[0]
            .analysis
            .clone()
            .unwrap_or_else(|| panic!("{}", w.status));
        assert_eq!(a.local_error.is_some(), local);
        assert_eq!(a.initial.spins[0].ppm, measured);
        assert_eq!(a.fit.system.spins[0].ppm, measured);
        assert!(a.fit.system.spins[0].pinned);
        assert_eq!(a.initial.couplings[0].hz, -7.201234);
        assert_eq!(a.fit.system.couplings[0].hz, -7.201234);
        assert!(a.coupling_locked(0));
        assert!((a.fit.system.spins[1].ppm - 3.52).abs() < 0.001);
        assert!(
            String::from_utf8(crate::export::workspace_report(&w).1)
                .unwrap()
                .contains("\tFixed")
        );
        run(&mut w, Msg::ToggleStartLock(Shift(0)));
        run(&mut w, Msg::ToggleStartLock(Coupling(0)));
        assert!(Arc::ptr_eq(&a, w.docs[0].analysis.as_ref().unwrap()));
        run(&mut w, Msg::EditStart(Coupling(0), "7.07".into()));
        run(&mut w, Msg::FitFull);
        let next = w.docs[0].analysis.as_ref().unwrap();
        assert!(!next.has_locks());
        assert_eq!(next.initial.couplings[0].hz, 7.07);
        assert!((next.fit.system.couplings[0].hz.abs() - 7.2).abs() < 0.05);
        assert_eq!(w.docs[0].manual_assignments.len(), 1);
    }
}

#[test]
fn guided_assignments_use_the_bundled_recording_and_survive_a_failed_edit() {
    use crate::SimulationField::{Linewidth, Shift};
    let mut w = Workspace::default();
    run(&mut w, Msg::Demo);
    let measured = w.docs[0]
        .groups
        .iter()
        .find(|g| (g.ppm - 2.28).abs() < 0.01)
        .unwrap()
        .ppm;
    let mol = w.molecule.as_ref().unwrap();
    let m = mol.predict("1H").unwrap();
    let i = m.spin_for_atom(2).unwrap();
    run(&mut w, Msg::BeginAssignments);
    run(&mut w, Msg::Locate(plot::Action::Select(measured)));
    run(&mut w, Msg::Atom(m.atom_ids[i][0]));
    run(&mut w, Msg::EditStart(Linewidth, "-".into()));
    run(&mut w, Msg::UseAssignments { lock: true });
    assert!(w.simulation.error.is_some());
    assert!(w.simulation.model.is_none() && w.assign_mode);
    assert_eq!(w.simulation.edits[&Linewidth], "-");
    run(&mut w, Msg::EditStart(Linewidth, "1.234".into()));
    run(&mut w, Msg::UseAssignments { lock: true });
    let start = &w.simulation.model.as_ref().unwrap().start;
    assert_eq!(start.spins[i].ppm, measured);
    assert_eq!(start.linewidth_hz, 1.234);
    assert!(start.spins[i].pinned);
    // A newly unlocked draft must not be consumed by an old worker.
    let _ = w.update(Msg::Fit);
    let stop = w.stop.clone();
    assert!(w.busy.is_some());
    run(&mut w, Msg::ToggleStartLock(Shift(i)));
    assert!(stop.load(Ordering::Relaxed));
    assert!(!w.simulation.model.as_ref().unwrap().start.spins[i].pinned);
    assert_eq!(w.docs[0].manual_assignments[0].ppm, measured);
    let _ = w.update(Msg::FindFragment);
    let stop = w.stop.clone();
    assert_eq!(w.busy, Some(FRAGMENT_SEARCH));
    run(&mut w, Msg::UseAssignments { lock: true });
    assert!(stop.load(Ordering::Relaxed));
    assert!(w.simulation.model.as_ref().unwrap().start.spins[i].pinned);
}

#[test]
fn guided_recorded_singlet_and_quartet_leave_the_other_two_shifts_free() {
    let mut w = Workspace::default();
    run(&mut w, Msg::Demo);
    run(&mut w, Msg::BeginAssignments);
    // bmse000944, ethyl acetoacetate. Click at the displayed precision.
    for (id, ppm) in [(2, 2.280), (3, 4.208)] {
        run(&mut w, Msg::Locate(plot::Action::Select(ppm)));
        run(&mut w, Msg::Atom(id));
    }
    assert_eq!(w.docs[0].manual_assignments.len(), 2, "{}", w.status);
    run(&mut w, Msg::UseAssignments { lock: true });
    run(&mut w, Msg::Fit);
    let d = &w.docs[0];
    let a = d.analysis.as_ref().unwrap();
    for entry in &d.manual_assignments {
        let i = a.prediction.spin_for_atom(entry.atom_id).unwrap();
        let spin = &a.fit.system.spins[i];
        assert!(spin.pinned);
        assert_eq!(spin.ppm, entry.ppm);
        let check = d.manual_fit_check(entry).unwrap();
        assert!(
            check.text.contains("fixed") && !check.review,
            "{}",
            check.text
        );
    }
    for (id, ppm) in [(1, 1.290), (4, 3.457)] {
        let i = a.prediction.spin_for_atom(id).unwrap();
        let spin = &a.fit.system.spins[i];
        assert!(!spin.pinned);
        assert!((spin.ppm - ppm).abs() < 0.01, "C{id}: {}", spin.ppm);
    }
    assert!(a.fit.relative_error < 0.16, "{}", a.fit.relative_error);
    let archive = crate::project::prepare_save(&w).unwrap().encode().unwrap();
    let mut reloaded = Workspace::default();
    run(&mut reloaded, Msg::Picked(Ok(vec![archive])));
    assert!(reloaded.docs[0].analysis.is_none());
    assert_eq!(reloaded.docs[0].manual_assignments.len(), 2);
    run(&mut reloaded, Msg::UseAssignments { lock: false });
    let model = reloaded.simulation.model.as_ref().unwrap();
    for entry in &d.manual_assignments {
        let i = model.prediction.spin_for_atom(entry.atom_id).unwrap();
        assert!(!model.start.spins[i].pinned);
        assert_eq!(model.start.spins[i].ppm, entry.ppm);
    }
    let indices = [2, 3].map(|id| a.prediction.spin_for_atom(id).unwrap());
    for i in indices {
        run(&mut w, Msg::Pin(i));
    }
    let a = w.docs[0].analysis.as_ref().unwrap();
    assert!(!a.has_locks() && !a.can_replay());
    let _ = w.update(Msg::FitShared);
    assert!(w.busy.is_none());
    run(&mut w, Msg::Fit);
    let next = w.docs[0].analysis.as_ref().unwrap();
    assert!(next.can_replay());
}

#[test]
fn guided_review_distinguishes_fixed_positions_from_observed_line_support() {
    let mut w = Workspace::default();
    w.set_structure("CCCl".into());
    run(&mut w, Msg::Dropped(Ok(vec![ethyl()])));
    run(&mut w, Msg::BeginAssignments);
    run(&mut w, Msg::Locate(plot::Action::Select(1.42)));
    run(&mut w, Msg::Atom(1));
    run(&mut w, Msg::UseAssignments { lock: true });
    run(&mut w, Msg::Fit);
    let entry = w.docs[0].manual_assignments[0].clone();
    let a = Arc::make_mut(w.docs[0].analysis.as_mut().unwrap());
    let i = a.prediction.spin_for_atom(entry.atom_id).unwrap();
    a.fit.support[i] = 0.39;
    let check = w.docs[0].manual_fit_check(&entry).unwrap();
    assert!(check.review && check.text.contains("fixed") && check.text.contains("Low support"));
    let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
    assert!(report.contains("Last fit (ppm) and offset"));
    assert!(report.contains("fixed · Low support"));
    // Changing the next-run lock must not rewrite the last fit's constraint.
    run(&mut w, Msg::Pin(i));
    assert!(
        w.docs[0]
            .manual_fit_check(&entry)
            .unwrap()
            .text
            .contains("fixed")
    );
    let a = Arc::make_mut(w.docs[0].analysis.as_mut().unwrap());
    a.initial.spins[i].pinned = false;
    a.fit.support[i] = 0.9;
    a.fit.system.spins[i].ppm = entry.ppm - 0.02;
    let check = w.docs[0].manual_fit_check(&entry).unwrap();
    assert!(check.review && check.text.contains("-8.0 Hz"));
    assert!(!check.text.contains("fixed"));
}

#[test]
fn guided_model_import_replaces_edits_even_when_the_drawing_is_unchanged() {
    use crate::SimulationField::{Coupling, Shift};
    let mut w = Workspace::default();
    run(&mut w, Msg::Picked(Ok(vec![ethyl()])));
    w.set_structure("CCCl".into());
    run(&mut w, Msg::EditStart(Coupling(0), "7.25".into()));
    let model = br#"{"structure":"CCCl","shifts_ppm":[["C1",1.4],["C2",3.5]],"couplings_hz":[],"width_hz":1.2}"#;
    run(
        &mut w,
        Msg::ModelFile(Ok(vec![("no-j.json".into(), model.to_vec())])),
    );
    assert!(w.simulation.edits.is_empty());
    run(&mut w, Msg::ToggleStartLock(Shift(0)));
    let start = &w.simulation.model.as_ref().unwrap().start;
    assert!(start.couplings.is_empty());
    assert!(start.spins[0].pinned);
    assert_eq!(start.spins[0].ppm, 1.4);
}

#[test]
fn dropping_without_a_structure_never_assigns_atoms_or_calibrates_counts() {
    let mut w = Workspace::default();
    run(&mut w, Msg::Dropped(Ok(vec![ethyl()])));
    assert_eq!(w.sheet, Sheet::Simulation, "{}", w.status);
    let d = &w.docs[w.active];
    let p = d.provisional.as_ref().unwrap();
    assert!(p.relative_error < 0.05, "{:?}", p.warnings);
    assert_eq!(p.groups.len(), 1);
    assert!((p.groups[0].system.couplings[0].hz - 7.2).abs() < 0.1);
    assert!(d.analysis.is_none() && d.manual_assignments.is_empty());
    assert!(!d.area_calibrated() && d.suggested_count().is_err());
    let csv = String::from_utf8(crate::export::encode(d, false, "", None).1).unwrap();
    assert!(csv.starts_with("ppm,measured,provisional_fit,residual\n"));
    assert_eq!(csv.lines().count(), d.spectrum.data.len() + 1);
    let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
    assert!(report.contains("Provisional proton groups") && report.contains("|J| 7.2"));
    let saved = crate::project::prepare_save(&w).unwrap();
    assert!(saved.has_unsaved_fits);
    let study = saved.encode().unwrap();
    let mut restored = Workspace::default();
    run(&mut restored, Msg::Dropped(Ok(vec![study])));
    assert!(restored.docs[0].provisional.is_none());
    assert!(restored.docs[0].analysis.is_none());
    run(&mut w, Msg::Restore);
    assert!(w.docs[0].provisional.is_none());
    run(&mut w, Msg::Redo);
    assert!(w.docs[0].provisional.is_some());
    w.set_structure("CCCl".into());
    assert!(w.docs[0].provisional.is_none());
}

#[test]
fn review_keeps_structure_evidence_separate_and_exports_both_residuals() {
    let mut w = Workspace::default();
    w.set_structure("CCCl".into());
    run(&mut w, Msg::Dropped(Ok(vec![ethyl_with_extra(0.27)])));
    let original = w.docs[0].analysis.clone().unwrap();
    run(&mut w, Msg::ToggleIsolatedLines);
    let d = &w.docs[0];
    assert!(Arc::ptr_eq(d.analysis.as_ref().unwrap(), &original));
    let review = d
        .isolated
        .as_ref()
        .unwrap_or_else(|| panic!("{}", w.status));
    assert_eq!(review.lines.len(), 1);
    assert!((review.lines[0].ppm - 4.6).abs() < 0.001);
    assert!(review.relative_error < original.fit.relative_error);
    let csv = String::from_utf8(crate::export::encode(d, false, "", None).1).unwrap();
    assert!(
        csv.starts_with(
            "ppm,measured,simulated,residual,with_unassigned_lines,combined_residual\n"
        )
    );
    for row in csv.lines().skip(1) {
        let v: Vec<f64> = row.split(',').map(|x| x.parse().unwrap()).collect();
        assert!((v[1] - v[2] - v[3]).abs() < 1e-9);
        assert!((v[1] - v[4] - v[5]).abs() < 1e-9);
    }
    let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
    assert!(report.contains("Isolated extra lines"));
    run(&mut w, Msg::ToggleIsolatedLines);
    assert!(w.docs[0].isolated.is_none());
    run(&mut w, Msg::ToggleIsolatedLines);
    w.set_structure("CCO".into());
    assert!(w.docs[0].isolated.is_none());
}

#[test]
fn drawing_at_drop_assigns_a_real_molecule_and_a_later_edit_cancels_that_job() {
    let mut w = Workspace::default();
    w.set_structure("CCCl".into());
    run(&mut w, Msg::Dropped(Ok(vec![ethyl()])));
    let d = &w.docs[w.active];
    assert!(d.provisional.is_none());
    let a = d.analysis.clone().unwrap_or_else(|| panic!("{}", w.status));
    assert_eq!(a.prediction.atom_ids.len(), 2);
    assert!(a.fit.relative_error < 0.05, "{}", a.fit.relative_error);
    let _ = w.update(Msg::Fit);
    let old = w.job;
    let stop = w.stop.clone();
    let key = crate::SimulationField::Linewidth;
    let _ = w.update(Msg::EditStart(key, "2.3".into()));
    assert!(stop.load(Ordering::Relaxed));
    let _ = w.update(Msg::Finished(old, Ok(Work::Fit(a))));
    assert_eq!(w.simulation.edits[&key], "2.3");
}

#[test]
fn open_is_manual_and_folder_drops_fit_once_per_proton_trace() {
    let mut w = Workspace::default();
    let input = ethyl();
    run(&mut w, Msg::Picked(Ok(vec![input.clone()])));
    assert!(w.docs[0].provisional.is_none());
    let mut second = input.clone();
    second.0 = "another.jdx".into();
    run(&mut w, Msg::Dropped(Ok(vec![input, second])));
    assert_eq!(w.docs.len(), 3);
    assert!(w.docs[1].provisional.is_some());
    assert!(w.docs[2].provisional.is_none());
    let _ = w.update(Msg::Switch(2));
    assert!(w.busy.is_some());
    let old = w.job;
    let result = w.docs[1].provisional.clone().unwrap();
    run(&mut w, Msg::Switch(0));
    run(&mut w, Msg::Finished(old, Ok(Work::Provisional(result))));
    assert!(w.docs[0].provisional.is_none());
    run(&mut w, Msg::Switch(2));
    assert!(w.docs[2].provisional.is_none());
    run(&mut w, Msg::Fit);
    assert!(w.docs[2].provisional.is_some());
    run(&mut w, Msg::Apply(false));
    assert!(w.docs[2].provisional.is_some()); // No change.
    run(&mut w, Msg::Parameter(2, "0.08".into()));
    run(&mut w, Msg::Apply(false));
    assert!(w.docs[2].provisional.is_none());
}

#[test]
fn automatic_fits_exclude_mixed_sign_other_nuclei_and_planes() {
    let Work::Load(mut docs, _) = prepare(vec![ethyl()]).unwrap() else {
        unreachable!()
    };
    let d = &mut docs[0];
    assert!(d.proton_absorption());
    Arc::make_mut(&mut d.spectrum).mixed_sign = Some(true);
    assert!(!d.proton_absorption());
    let s = Arc::make_mut(&mut d.spectrum);
    s.mixed_sign = None;
    s.axes[0].nucleus = "13C".into();
    assert!(!d.proton_absorption());
    let s = Arc::make_mut(&mut d.spectrum);
    s.axes[0].nucleus = "1H".into();
    s.axes.push(s.axes[0].clone());
    assert!(!d.proton_absorption());
}

#[test]
fn separate_drop_events_keep_the_first_proton_and_picker_imports_stay_manual() {
    let mut w = Workspace::default();
    let mut other = ethyl();
    other.0 = "other.jdx".into();
    let task = w.update(Msg::Dropped(Ok(vec![ethyl()])));
    let _ = w.update(Msg::Dropped(Ok(vec![other.clone()])));
    finish(&mut w, task);
    assert_eq!(w.active, 0);
    assert!(w.docs[0].provisional.is_some());
    assert!(w.docs[1].fit_on_select);

    let mut w = Workspace::default();
    let task = w.update(Msg::Picked(Ok(vec![ethyl()])));
    let _ = w.update(Msg::Dropped(Ok(vec![other])));
    let _ = w.update(Msg::Picked(Ok(vec![ethyl()])));
    finish(&mut w, task);
    assert_eq!(w.docs.len(), 3);
    assert_eq!(w.active, 2);
    assert!(!w.docs[0].fit_on_select && !w.docs[2].fit_on_select);
    assert!(w.docs.iter().all(|d| d.provisional.is_none()));
    run(&mut w, Msg::Switch(1));
    assert!(w.docs[1].provisional.is_some());
}
