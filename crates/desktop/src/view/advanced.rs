//! Secondary inspector screens share the current experiment and selection.
use super::*;
use iced::widget::column;
use renmr::process::BaselineMethod;

fn entry<'a>(placeholder: &str, value: &str) -> iced::widget::TextInput<'a, Msg> {
    text_input(placeholder, value)
        .font(NUM_FONT)
        .size(12)
        .padding([8, 9])
        .style(|theme, status| {
            let mut style = text_input::default(theme, status);
            style.value = INK;
            style.selection = PALE;
            style.border = Border::default().rounded(5).width(1).color(match status {
                text_input::Status::Focused { .. } => BLUE,
                text_input::Status::Hovered => MUTED,
                _ => LINE,
            });
            style
        })
}

fn detail<'a>(label: &str, value: impl Into<String>) -> El<'a> {
    row![sub(label), gap(), num(value)]
        .align_y(Center)
        .spacing(8)
        .into()
}

fn warning<'a>(message: &str) -> El<'a> {
    row![
        icon(Icon::Warning, WARN, 14.),
        txt(message, 12., WARN).width(Fill)
    ]
    .spacing(7)
    .into()
}

fn qnmr_card(_: &Theme) -> container::Style {
    container::Style {
        background: Some(PANEL.into()),
        border: Border::default().rounded(7).width(1).color(LINE),
        ..Default::default()
    }
}

impl Workspace {
    // An experiment's folder is a navigation aid only. Inclusion is always
    // decided by the active experiment and the user's explicit choices.
    fn evidence<'a>(&'a self, d: &'a Document) -> Column<'a, Msg> {
        let browse = self.tab == Tab::Experiments;
        let mut folders = Vec::<(String, Vec<usize>)>::new();
        let mut included = Vec::new();
        for (i, doc) in self.docs.iter().enumerate() {
            let folder = sample_group(doc);
            if let Some((_, indices)) = folders.iter_mut().find(|(name, _)| *name == folder) {
                indices.push(i);
            } else {
                folders.push((folder, vec![i]));
            }
            if i == self.active || doc.include {
                included.push(doc);
            }
        }
        let mut top = row![
            title("Evidence"),
            sub(format!("{} of {}", included.len(), self.docs.len())),
            gap()
        ]
        .spacing(8)
        .align_y(Center);
        if browse {
            top = top.push(hint(
                button(
                    row![
                        icon(Icon::Molecule, BLUE, 15.),
                        txt("Structure", 13., BLUE).font(MED),
                        sub("A")
                    ]
                    .spacing(6)
                    .align_y(Center),
                )
                .padding([6, 5])
                .style(flat(false))
                .on_press(Msg::Tab(Tab::Structure)),
                "Return to the structure   A",
            ));
        }
        let mut list = column![top].spacing(8).width(Fill);
        if self.docs.len() > 1 {
            if browse {
                let groups = self.nucleus_groups();
                if groups.len() > 1 {
                    let mut pills = row![].spacing(4).align_y(Center);
                    for (nuc_label, idxs) in groups {
                        let is_cur = idxs.contains(&self.active);
                        let target = idxs[0];
                        pills = pills.push(
                            button(
                                txt(
                                    format!("{nuc_label} ({})", idxs.len()),
                                    11.,
                                    if is_cur { BLUE } else { MUTED },
                                )
                                .font(MED),
                            )
                            .padding([3, 7])
                            .style(flat(is_cur))
                            .on_press_maybe((!is_cur).then_some(Msg::Switch(target))),
                        );
                    }
                    list = list.push(pills.wrap());
                }
                let peers = self.same_nucleus_1d_peers(self.active);
                if !peers.is_empty() {
                    let all_stacked = peers.iter().all(|p| self.overlays.contains(p));
                    let total = 1 + peers.len();
                    let stack_label = if all_stacked {
                        "Clear stack".to_owned()
                    } else {
                        format!("Stack all {total} {}", d.label())
                    };
                    let mut bar = row![hint(
                        button(
                            row![
                                icon(Icon::Spectra, if all_stacked { TEAL } else { BLUE }, 14.),
                                txt(stack_label, 12., if all_stacked { TEAL } else { BLUE })
                                    .font(MED)
                            ]
                            .spacing(5)
                            .align_y(Center)
                        )
                        .padding([5, 8])
                        .style(flat(all_stacked))
                        .on_press(Msg::StackAllSameNucleus),
                        "Compare all same-nucleus 1D spectra in overlay, stack or staggered array view",
                    )]
                    .spacing(6)
                    .align_y(Center);
                    if !self.overlays.is_empty() && !all_stacked {
                        bar = bar.push(ghost("Clear", Msg::ClearOverlays));
                    }
                    list = list.push(bar);
                }
            }
            if let Some(step) = &d.raw.array_step {
                list = list.push(sub(format!(
                    "Series · {} of {}   {} = {} {}",
                    step.number, step.total, step.parameter, step.value, step.unit
                )));
                list = list.push(sub(if step.unit == "s" {
                    "Delays are instrument settings. Verify elapsed time separately. Compare intensities in Same scale only when scans and gain match."
                } else {
                    "The parameter is the decoupler setting. Choose Normalized or Same scale in the comparison bar."
                }));
            } else {
                list = list.push(sub("Include only spectra from the same sample. Folder names alone cannot verify a match."));
            }
            if self.results.is_some() || self.docs.iter().any(|doc| doc.analysis.is_some()) {
                list = list.push(warning("Changing evidence clears fits and rankings."));
            }
            let mut sources = std::collections::HashSet::new();
            if included.iter().any(|doc| {
                let source = doc
                    .name
                    .split_once("/pdata/")
                    .map_or(doc.name.as_str(), |(name, _)| name);
                !sources.insert(source)
            }) {
                list = list.push(warning("These selections may count one acquisition twice. Use either its raw or processed spectrum."));
            }
            let active_folder = sample_group(d);
            if included
                .iter()
                .any(|doc| sample_group(doc) != active_folder)
            {
                list = list.push(warning("Evidence spans folders. Verify the sample and chemical shift references before comparing."));
            }
        }
        for (folder, indices) in folders {
            let mut rows = column![].spacing(2);
            let name = if folder.is_empty() { "Files" } else { &folder };
            let heading = row![
                icon(Icon::Folder, MUTED, 14.),
                sub(shorten(name, 26)).font(MED),
                gap(),
                sub("Include").width(56).align_x(Center)
            ]
            .spacing(6)
            .align_y(Center);
            rows = rows.push(container(heading).padding([4, 0]));
            for i in indices {
                let doc = &self.docs[i];
                let active = i == self.active;
                let color = if active { BLUE } else { INK };
                let leaf = sample(doc);
                let nucleus = doc.label();
                let title = if leaf == doc.spectrum.axes[0].nucleus && doc.spectrum.axes.len() == 1
                {
                    nucleus.clone()
                } else {
                    leaf
                };
                let mut info = Vec::new();
                if title != nucleus {
                    info.push(nucleus);
                }
                if let Some(kind) = doc.effective_edit_kind() {
                    let role = if doc.invert_edit_sign {
                        format!("{} ±180°", kind.label())
                    } else {
                        kind.label().to_owned()
                    };
                    info.push(role);
                }
                if !doc.spectrum.experiment.is_empty() {
                    info.push(doc.spectrum.experiment.clone());
                } else if info.is_empty() {
                    info.push(
                        if doc.raw.processed {
                            "Processed"
                        } else {
                            "Raw"
                        }
                        .into(),
                    );
                }
                if let Some(step) = &doc.raw.array_step {
                    let unit = if step.unit.is_empty() {
                        String::new()
                    } else {
                        format!(" {}", step.unit)
                    };
                    info.push(format!("{} = {}{unit}", step.parameter, step.value));
                }
                let overlay = browse
                    && !active
                    && d.spectrum.axes.len() == 1
                    && doc.spectrum.axes.len() == 1
                    && doc.spectrum.axes[0]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case(d.spectrum.axes[0].nucleus.trim_start_matches('^'));
                let max = if overlay { 18 } else { 25 };
                let mut name = column![txt(shorten(&title, max), 13., color).font(MED)]
                    .width(Fill)
                    .spacing(2);
                if browse {
                    name = name.push(sub(shorten(&info.join(" · "), max + 2)));
                }
                let action = if browse {
                    Msg::Switch(i)
                } else {
                    Msg::Include(i)
                };
                let label = button(name)
                    .width(Fill)
                    .padding([6, 7])
                    .style(flat(active))
                    .on_press_maybe((!active).then_some(action));
                let mut item = row![hint(label, &doc.name)]
                    .align_y(Center)
                    .spacing(4)
                    .width(Fill);
                if overlay {
                    let on = self.overlays.contains(&i);
                    let swatch = if on {
                        plot::stack_color(self.overlay_color_slot(i))
                    } else {
                        MUTED
                    };
                    item = item.push(hint(
                        button(icon(Icon::Spectra, swatch, 16.))
                            .padding([6, 7])
                            .style(flat(on))
                            .on_press(Msg::Overlay(i)),
                        if on {
                            "Remove from comparison stack"
                        } else {
                            "Add to comparison stack / overlay by ppm. Evidence stays unchanged."
                        },
                    ));
                }
                let mark = if active {
                    hint(
                        row![icon(Icon::Check, BLUE, 12.), txt("Active", 12., BLUE)]
                            .align_y(Center)
                            .spacing(4),
                        "The active spectrum is always included.",
                    )
                } else {
                    hint(
                        check("Use", doc.include, Msg::Include(i), BLUE),
                        if doc.include {
                            "Exclude this experiment from structure evidence"
                        } else {
                            "Include this experiment as evidence for the same sample"
                        },
                    )
                };
                rows = rows.push(item.push(container(mark).center_x(56)));
            }
            list = list.push(rows);
        }
        list
    }

    pub(super) fn advanced<'a>(&'a self, d: &'a Document) -> Column<'a, Msg> {
        let s = &d.spectrum;
        let axis = &s.axes[0];
        let two = s.axes.len() == 2;
        let mut body = column![].spacing(12).width(Fill);
        match self.tab {
            Tab::Process => {
                if !two
                    && d.quality.is_none()
                    && d.settings
                        .mixed_sign
                        .unwrap_or_else(|| renmr::process::phase_sensitive(s))
                {
                    body = body.push(warning(
                        "Mixed signs · verify polarity against a known peak.",
                    ));
                }
                if let Some(q) = &d.quality {
                    let mut checks = column![
                        title("Applied signal"),
                        detail("Peak S/N", snr_label(q.snr)),
                        hint(
                            detail("Negative peak", format!("{:.2}%", q.negative_percent)),
                            "Deepest negative excursion as a percentage of maximum absolute intensity.",
                        ),
                        hint(
                            detail("Baseline level", format!("{:.2}%", q.baseline_percent)),
                            "80th percentile of absolute levels in quiet regions, relative to maximum absolute intensity.",
                        ),
                    ].spacing(5);
                    if q.issues.is_empty() {
                        checks = checks.push(sub(
                            "No trace-wide flags. Review weak signals and areas separately.",
                        ));
                    }
                    for issue in &q.issues {
                        checks = checks.push(warning(issue));
                    }
                    if let Some(trial) = d.review_broadening_hz {
                        let original = renmr::process::default_broadening(&d.raw);
                        let field = self.params[3].trim().parse::<f64>().ok();
                        let use_default = field.is_some_and(|v| (v - trial).abs() <= 0.005);
                        let (label, step) = if use_default {
                            (
                                format!("Restore {original} Hz"),
                                Msg::Auto(ProcessStep::Window),
                            )
                        } else {
                            (
                                format!("Try {trial:.2} Hz"),
                                Msg::Parameter(3, format!("{trial:.2}")),
                            )
                        };
                        checks = checks.push(
                            row![
                                ghost(label, step),
                                sub(if field != Some(d.settings.lb_hz.unwrap_or(original)) {
                                    "Apply to update"
                                } else {
                                    "Review broad lines"
                                })
                            ]
                            .align_y(Center)
                            .spacing(4),
                        );
                    }
                    body = body.push(checks).push(hair());
                }
                if !two && axis.nucleus == "13C" {
                    body=body.push(tool(Icon::Integral,"Integrate carbon spectrum",Msg::Integration,self.tool==Tool::Integrate)).push(sub("Routine ¹³C areas may be nonquantitative. Check relaxation and decoupling conditions."));
                }
                let o = &self.opts;
                let raw = !d.raw.processed;
                if let Some(diff) = &d.difference {
                    body=body.push(txt(diff.clone(),13.,INK).font(MED)).push(sub("Started from the sample’s phase and reference. Both recordings are preserved.")).push(hair());
                }
                if raw && !two && self.background {
                    body=body.push(title("Subtract a recorded blank"))
                        .push(sub("Choose a separate blank FID acquired with the same settings. Check receiver phase, gain and scan count first."))
                        .push(detail("Sample",shorten(&sample(d),25)))
                        .push(sub(d.acquisition_levels()))
                        .push(sub("Scale factor for the blank"))
                        .push(entry("1", &self.blank_scale).on_input(Msg::BlankScale))
                        .push(sub("Create a new spectrum from sample − scale × blank before FFT. Both inputs stay open."));
                    let mut count = 0;
                    for (i, other) in self.docs.iter().enumerate() {
                        if i != self.active
                            && !other.raw.processed
                            && other.raw.axes.len() == 1
                            && other.raw.axes[0].nucleus == axis.nucleus
                        {
                            count += 1;
                            body = body
                                .push(hair())
                                .push(txt(other.name.clone(), 12., INK))
                                .push(sub(other.acquisition_levels()));
                            if other
                                .raw
                                .scans
                                .zip(d.raw.scans)
                                .is_some_and(|(a, b)| a != b)
                                || other
                                    .raw
                                    .receiver_gain
                                    .zip(d.raw.receiver_gain)
                                    .is_some_and(|(a, b)| a != b)
                            {
                                body=body.push(warning("Acquisition levels differ. Verify the scale before subtracting."));
                            }
                            body = body
                                .push(primary("Subtract this blank", Msg::Subtract(i)).width(Fill));
                        }
                    }
                    if count == 0 {
                        body=body.push(warning("No other raw acquisition for this nucleus. Open the blank, then return to your sample."));
                    }
                    return body.push(ghost("Back to processing", Msg::Background));
                }
                let window = renmr::process::default_broadening(&d.raw);
                let reference_tip = if raw && !two && axis.nucleus == "1H" {
                    match renmr::reference::solvent_key(&s.solvent).as_str() {
                        "cdcl3" => Some("Check for TMS near 0 ppm and chloroform near 7.26 ppm."),
                        "d2o" => Some(
                            "Check for DSS near 0 ppm using carbon satellites and three propyl signals. Confirm DSS was added.",
                        ),
                        _ => None,
                    }
                } else {
                    None
                };
                let zero = |i: usize| self.params[i].trim().parse::<f64>() == Ok(0.);
                let auto = |step, automatic, tip: &str| auto_icon(Msg::Auto(step), automatic, tip);
                let label =
                    |control: El<'a>, reset: El<'a>| row![control, gap(), reset].align_y(Center);
                let field = |i: usize, label: &str, placeholder: &str| {
                    let input = entry(placeholder, &self.params[i])
                        .on_input(move |value| Msg::Parameter(i, value))
                        .on_submit(Msg::Apply(false));
                    let mut line = row![input].spacing(3).align_y(Center);
                    match i {
                        3 => {
                            let value = self.params[3].trim();
                            let default = o.lb_hz.is_none() && value.parse::<f64>() == Ok(window);
                            line = line.push(auto(
                                ProcessStep::Window,
                                default,
                                &format!(
                                    "Auto · restore the {window} Hz window for this experiment"
                                ),
                            ));
                        }
                        2 => {
                            line = line.push(auto(
                                ProcessStep::DirectOffset,
                                zero(2),
                                "Auto · clear only the direct-axis ppm offset",
                            ))
                        }
                        4 => {
                            line = line.push(auto(
                                ProcessStep::IndirectReference,
                                zero(4),
                                "Auto · use the original F1 reference",
                            ))
                        }
                        _ => {}
                    }
                    column![sub(label), line].width(Fill).spacing(5)
                };
                if !raw {
                    body = body.push(sub(if two {
                        "Imported 2D spectrum. Open the raw acquisition to reprocess the data."
                    } else if d.can_phase_1d {
                        "Imported complex spectrum. Corrections start from the original file."
                    } else {
                        "Imported real spectrum. Open the complex data to adjust phase."
                    }));
                }
                if raw || !two {
                    let mut options = column![].spacing(1);
                    if d.can_phase_1d {
                        options = options.push(label(
                            check("Automatic phase", o.auto_phase, Msg::Toggle(0), BLUE),
                            auto(
                                ProcessStep::Phase,
                                o.auto_phase && zero(0) && zero(1),
                                "Auto · estimate phase with no manual offsets. Keep the pivot.",
                            ),
                        ));
                        if d.quality.is_none() {
                            for message in s
                                .warnings
                                .iter()
                                .filter(|w| w.starts_with("Automatic phase"))
                            {
                                options = options.push(warning(message));
                            }
                        }
                    } else if two
                        && matches!(
                            d.raw.axes[1].mode,
                            renmr::Mode::States
                                | renmr::Mode::StatesTppi
                                | renmr::Mode::EchoAntiecho
                        )
                    {
                        options = options.push(label(
                            hint(
                                check("Signed 2D spectrum", o.signed_2d, Msg::Toggle(4), BLUE),
                                "Phase both dimensions to show positive and negative contours.",
                            ),
                            auto(ProcessStep::Phase, o.auto_phase_2d && [0,1,5,6].into_iter().all(zero),
                                "Auto · enable signed 2D, estimate F2 and F1 and clear both phase offsets"),
                        ));
                        if o.signed_2d {
                            options = options.push(check(
                                "Estimate both phase axes",
                                o.auto_phase_2d,
                                Msg::Estimate2D,
                                BLUE,
                            ));
                            if o.auto_phase_2d {
                                options = options.push(sub("Angles below are offsets from the estimates. Verify peak signs after applying."));
                            }
                        }
                        for message in s.warnings.iter().filter(|w| w.starts_with("2D phase")) {
                            options = options.push(warning(message));
                        }
                    }
                    if !two && (axis.nucleus == "13C" || renmr::process::phase_sensitive(s)) {
                        let mixed = o
                            .mixed_sign
                            .unwrap_or_else(|| renmr::process::phase_sensitive(&d.raw));
                        options = options.push(label(
                            hint(check("Mixed signs · DEPT / APT",mixed,Msg::Toggle(5),BLUE),
                                "Keep negative peaks and estimate phase modulo 180°. Verify overall polarity."),
                            auto(ProcessStep::Signs, o.mixed_sign.is_none(), "Auto · use the sign convention from the experiment metadata"),
                        ));
                        if mixed && o.baseline && o.baseline_method != BaselineMethod::Robust {
                            options=options.push(warning("Asymmetric smoothing may suppress negative peaks. Compare with Robust."));
                        }
                    }
                    let defaults = renmr::process::Options::default();
                    options = options.push(label(
                        check("Baseline correction", o.baseline, Msg::Toggle(1), BLUE),
                        auto(
                            ProcessStep::Baseline,
                            o.baseline
                                && o.baseline_method == defaults.baseline_method
                                && o.baseline_anchors == defaults.baseline_anchors,
                            if two {
                                "Auto · restore the 2D baseline and default flexibility"
                            } else {
                                "Auto · fit a robust baseline with the default flexibility"
                            },
                        ),
                    ));
                    if o.baseline {
                        if !two {
                            let method = |m, tip: &str| {
                                let active = o.baseline_method == m;
                                hint(
                                    button(
                                        txt(baseline_name(m), 12., if active { BLUE } else { INK })
                                            .font(MED)
                                            .align_x(Center)
                                            .width(Fill),
                                    )
                                    .style(flat(active))
                                    .on_press(Msg::BaselineMethod(m))
                                    .width(Fill),
                                    tip,
                                )
                            };
                            options = options.push(
                                row![
                                    method(
                                        BaselineMethod::Robust,
                                        "Reduce the influence of peaks of either sign."
                                    ),
                                    method(
                                        BaselineMethod::Asls,
                                        "Asymmetric least squares for positive peaks."
                                    ),
                                    method(
                                        BaselineMethod::Arpls,
                                        "Adapt the weights to noise beneath positive peaks."
                                    ),
                                ]
                                .spacing(3),
                            );
                        }
                        let anchors = o.baseline_anchors;
                        options = options.push(hint(
                            row![
                                sub("Flexibility"),
                                gap(),
                                tool(
                                    Icon::Minus,
                                    "",
                                    Msg::BaselineAnchors((anchors / 2).max(6)),
                                    false
                                )
                                .padding(4),
                                num(format!("{anchors} intervals")),
                                tool(
                                    Icon::Plus,
                                    "",
                                    Msg::BaselineAnchors((anchors * 2).min(384)),
                                    false
                                )
                                .padding(4)
                            ]
                            .spacing(4)
                            .align_y(Center),
                            "Fewer intervals protect broad peaks. More intervals follow local drift.",
                        ));
                    }
                    if !two && d.settings.baseline {
                        let shown =
                            |mode| self.correction_view == mode && self.phase_preview.is_some();
                        options = options.push(
                            row![
                                hint(
                                    check(
                                        "Before correction",
                                        shown(CorrectionView::BeforeBaseline),
                                        Msg::BeforeBaseline,
                                        plot::PREVIEW
                                    ),
                                    "Overlay the trace before the applied baseline correction.",
                                ),
                                hint(
                                    check(
                                        "Removed curve",
                                        shown(CorrectionView::RemovedBaseline),
                                        Msg::RemovedBaseline,
                                        plot::PREVIEW
                                    ),
                                    "Overlay the subtracted baseline at the same intensity scale.",
                                )
                            ]
                            .spacing(12),
                        );
                    }
                    if raw {
                        options = options.push(label(
                            if two {
                                check("Zero fill ×2", o.zero_fill == 2, Msg::Toggle(3), BLUE)
                            } else {
                                let mut fill = row![sub("Zero fill")].align_y(Center).spacing(3);
                                for n in [1, 2, 4, 8] {
                                    let active = o.zero_fill == n;
                                    fill = fill.push(button(txt(format!("{n}×"),13.,if active {BLUE} else {INK}))
                                        .padding([5,7]).style(flat(active)).on_press(Msg::ZeroFill(n)));
                                }
                                hint(fill, "A finer frequency grid makes line shapes easier to inspect. Acquisition time is unchanged.")
                            },
                            auto(
                                ProcessStep::ZeroFill,
                                o.zero_fill == defaults.zero_fill,
                                "Auto · restore 2× zero filling",
                            ),
                        ));
                    }
                    if let Some(tip) = reference_tip {
                        options = options.push(label(
                            hint(
                                check("Automatic ¹H reference", o.auto_reference, Msg::Toggle(2), BLUE),
                                tip,
                            ),
                            auto(ProcessStep::Reference, o.auto_reference && zero(2),
                                "Auto · clear the direct ppm offset and check the ¹H reference again"),
                        ));
                    }
                    body = body.push(options).push(hair());
                }
                if d.can_phase_1d || o.signed_2d {
                    body = body.push(title(if two && o.auto_phase_2d {
                        "Direct offsets · F2"
                    } else if two {
                        "Direct phase · F2"
                    } else if o.auto_phase {
                        "Offsets from automatic phase"
                    } else {
                        "Manual phase"
                    }));
                    if !two {
                        let pivot = self.phase_pivot.unwrap_or(axis.center_ppm);
                        let mut controls =
                            row![num(format!("Pivot {pivot:.3} ppm")), gap()].align_y(Center);
                        if let Some(ppm) = self.selected {
                            controls = controls.push(hint(
                                tool(Icon::Target, "Use peak", Msg::PhasePivot(Some(ppm)), self.phase_pivot == Some(ppm)).padding(4),
                                format!("Keep the phase at {ppm:.4} ppm fixed when adjusting first order."),
                            ));
                        }
                        if self.phase_pivot.is_some() {
                            controls = controls.push(hint(
                                tool(Icon::Undo, "", Msg::PhasePivot(None), false).padding(4),
                                "Return the pivot to the carrier",
                            ));
                        }
                        body = body.push(controls);
                    }
                    body = body.push(
                        row![
                            field(0, "Zero order (°)", "0"),
                            field(1, "First order (°)", "0")
                        ]
                        .spacing(10),
                    );
                    if two {
                        body = body
                            .push(title(if o.auto_phase_2d {
                                "Indirect offsets · F1"
                            } else {
                                "Indirect phase · F1"
                            }))
                            .push(
                                row![
                                    field(5, "Zero order (°)", "0"),
                                    field(6, "First order (°)", "0")
                                ]
                                .spacing(10),
                            );
                    } else {
                        let adjust = |i: usize, range: f64| {
                            let value = self.params[i].trim().parse::<f64>().unwrap_or(0.);
                            // A wideband 19F correction can exceed a turn. Keep a
                            // stable range when switching from Auto to manual.
                            let range =
                                if !o.auto_phase && i == 1 && d.applied_phase()[1].abs() > range {
                                    range * (d.applied_phase()[1].abs() / range).ceil()
                                } else {
                                    range
                                };
                            let slider = iced::widget::slider(
                                -range..=range,
                                value.clamp(-range, range),
                                move |value| Msg::Phase(i, value),
                            )
                            .step(0.5)
                            .width(Fill);
                            row![
                                hint(
                                    tool(Icon::Minus, "", Msg::Phase(i, value - 0.1), false)
                                        .padding(3),
                                    "−0.1°"
                                ),
                                slider,
                                hint(
                                    tool(Icon::Plus, "", Msg::Phase(i, value + 0.1), false)
                                        .padding(3),
                                    "+0.1°"
                                )
                            ]
                            .width(Fill)
                            .align_y(Center)
                            .spacing(3)
                        };
                        let [p0, p1] = d.applied_phase();
                        body = body
                            .push(row![adjust(0, 180.), adjust(1, 360.)].spacing(10))
                            .push(sub(format!(
                                "Applied at carrier {p0:.1}° / {p1:.1}°. Shift-click to set the pivot. Drag vertically with the left button for zero order, or the right button or Shift-drag for first order."
                            )));
                    }
                }
                if raw {
                    body = body.push(field(3, "Line broadening (Hz)", &window.to_string()));
                }
                if two {
                    body = body.push(
                        row![
                            field(2, "F2 shift (ppm)", "0"),
                            field(4, "F1 shift (ppm)", "0")
                        ]
                        .spacing(10),
                    );
                } else {
                    body = body.push(field(2, "Shift offset (ppm)", "0"));
                }
                let mut actions =
                    row![ghost("Apply all defaults", Msg::Apply(true))].align_y(Center);
                if !self.can_restore() && !d.history.is_empty() {
                    actions = actions
                        .push(gap())
                        .push(tool(Icon::Undo, "Undo", Msg::Undo, false));
                }
                body = body.push(hair()).push(actions);
                if d.mixture.is_none()
                    && self.spin_library.is_some()
                    && !two
                    && axis.nucleus == "1H"
                    && !self.processing_changed(d)
                {
                    body = body.push(ghost("Fit last library", Msg::RefitMixture));
                }
                if raw && !two && d.difference.is_none() {
                    body = body.push(hair()).push(tool(
                        Icon::Spectra,
                        "Subtract a recorded blank…",
                        Msg::Background,
                        false,
                    ));
                }
            }
            Tab::Reference => {
                let supported = !two && matches!(axis.nucleus.as_str(), "1H" | "13C");
                if let Some(standard) = d.standard_option() {
                    let name = match standard {
                        renmr::process::ProtonStandard::Dss => "DSS",
                        renmr::process::ProtonStandard::Tms => "TMS",
                    };
                    body = body
                        .push(title("Internal standard"))
                        .push(sub("Use only if your sample record confirms the standard. Review the line before setting zero."))
                        .push(tool(
                            Icon::Target,
                            &format!("My sample contains {name}"),
                            Msg::DeclareStandard,
                            false,
                        ))
                        .push(hair());
                }
                if let Some(m) = &d.marker {
                    let applied = d.settings.shift_ppm != 0.;
                    body = body
                        .push(title(format!(
                            "{} · {}",
                            m.standard,
                            if applied {
                                "offset applied"
                            } else {
                                "proposal only"
                            }
                        )))
                        .push(detail(
                            if applied {
                                "Original line"
                            } else {
                                "Observed line"
                            },
                            format!("{:.5} ppm", m.observed),
                        ))
                        .push(detail("Target", format!("{:.5} ppm", m.target)))
                        .push(detail(
                            if applied {
                                "Applied offset"
                            } else {
                                "Proposed offset"
                            },
                            format!("{:+.5} ppm", m.target - m.observed),
                        ))
                        .push(sub(&m.evidence))
                        .push(warning(&m.reason));
                    if !applied {
                        let staged = self.selected == Some(m.observed)
                            && self.reference.parse().ok() == Some(m.target);
                        body = body.push(tool(
                            Icon::Target,
                            if staged {
                                "Selected · confirm below"
                            } else {
                                "Select for review"
                            },
                            Msg::SolventReference(m.observed, m.target),
                            staged,
                        ));
                    }
                    body = body.push(hair());
                }
                if let Some((standard, position)) =
                    s.assumed_proton_standard().zip(s.assumed_tms_ppm)
                {
                    body = body
                        .push(warning(&format!(
                            "The assumed {standard} line is currently at {position:.4} ppm. Check its identity before using this reference."
                        )))
                        .push(hint(
                            tool(
                                Icon::Undo,
                                "Remove assumed reference",
                                Msg::UndoReference,
                                false,
                            ),
                            "Keep manual offsets and remove the automatic reference correction.",
                        ))
                        .push(hair());
                }
                body = body.push(row![
                        sub("Manual offset"), gap(), num(format!("{:+.4} ppm", d.settings.shift_ppm)),
                        auto_icon(
                            Msg::Auto(ProcessStep::Reference),
                            d.settings.shift_ppm == 0. && d.settings.auto_reference,
                            "Auto · review the default direct reference in Processing before applying",
                        )
                    ].spacing(6).align_y(Center))
                    .push(title(if two {"Direct reference · F2"} else {"Set from a line"}))
                    .push(sub("Select a known line on the spectrum or in the peak table, then enter its correct shift."));
                let ready = self.selected.is_some()
                    && self
                        .reference
                        .trim()
                        .parse::<f64>()
                        .is_ok_and(f64::is_finite);
                if ready
                    && (d.analysis.is_some()
                        || d.mixture.is_some()
                        || d.provisional.is_some()
                        || self.simulation.model.is_some()
                        || !self.simulation.edits.is_empty()
                        || d.custom_ranges
                        || d.adjusted_signals
                        || d.picks.edited())
                {
                    body = body.push(warning("Referencing clears fits, pending starts, edited picks and custom ranges. Undo restores the analysis."));
                }
                if let Some(ppm) = self.selected {
                    body = body.push(detail("Selected position", format!("{ppm:.4} ppm")));
                }
                body = body
                    .push(
                        column![
                            sub("Reference shift (ppm)"),
                            entry("Enter known shift", &self.reference)
                                .on_input(Msg::Reference)
                                .on_submit_maybe(ready.then_some(Msg::SetReference))
                        ]
                        .spacing(5),
                    )
                    .push(
                        primary("Set reference", Msg::SetReference)
                            .width(Fill)
                            .on_press_maybe(ready.then_some(Msg::SetReference)),
                    );
                if !d.history.is_empty() {
                    body = body.push(tool(Icon::Undo, "Undo last change", Msg::Undo, false));
                }
                if !two
                    && axis.nucleus == "1H"
                    && self.spin_library.is_some()
                    && d.mixture.is_none()
                {
                    body = body.push(ghost("Fit last library", Msg::RefitMixture));
                }
                if two {
                    body = body.push(ghost("Adjust both axes in Process", Msg::Tab(Tab::Process)));
                }
                if supported {
                    body = body.push(hair()).push(sub("Solvent for peak lookup")).push(
                        entry("e.g. CDCl3", &self.solvent_filter).on_input(Msg::SolventFilter),
                    );
                    for a in renmr::reference::anchors(
                        &self.solvent_filter,
                        &axis.nucleus,
                        axis.frequency_mhz,
                        &d.peaks,
                    ) {
                        body = body
                            .push(sub(format!(
                                "{} {} at {:.4} ppm · check identity before applying {:+.4} ppm.",
                                if a.from_metadata {
                                    "Possible"
                                } else {
                                    "Pattern suggests"
                                },
                                a.solvent,
                                a.observed,
                                a.target - a.observed
                            )))
                            .push(tool(
                                Icon::Target,
                                &format!("Use {} · {:.2} ppm", a.solvent, a.target),
                                Msg::SolventReference(a.observed, a.target),
                                false,
                            ));
                    }
                    let tolerance = crate::work::reference_tolerance(&axis.nucleus);
                    body = body.push(hair()).push(title("Local references"))
                        .push(ghost("Open reference file…", Msg::PickReferenceFile))
                        .push(sub(format!("TSV for the selected line or nmrshiftdb2 SDF for all picked positions (±{tolerance} ppm).")));
                    if !self.peak_table.is_empty() {
                        if let Some(ppm) = self.selected {
                            let matches = renmr::reference::nearby(
                                &self.peak_table,
                                &self.solvent_filter,
                                &axis.nucleus,
                                ppm,
                                tolerance,
                            );
                            body = body.push(sub(format!(
                                "{} of {} table entries near {ppm:.4} ppm in this solvent",
                                matches.len(),
                                self.peak_table.len()
                            )));
                            for hit in matches {
                                body = body.push(sub(format!(
                                    "{:.3} ppm · {} {} {}",
                                    hit.ppm, hit.compound, hit.site, hit.multiplicity
                                )));
                            }
                        } else {
                            body = body.push(sub("Choose a solvent and select a peak to compare with the local table."));
                        }
                    }
                    if let Some(search) = &self.library_hits {
                        body = body.push(hair()).push(title("nmrshiftdb2"))
                            .push(sub(format!("{} observed positions · {} spectra across all solvents. Similarity alone cannot confirm identity.", search.observed_count, search.spectra_compared)));
                        if search.hits.is_empty() {
                            body = body.push(sub("No matching positions."));
                        }
                        for hit in &search.hits {
                            body = body.push(sub(format!(
                                "#{} · spectrum {} · {}
{} of {} reference positions matched · mean error {:.4} ppm
{}",
                                hit.molecule_id,
                                hit.spectrum,
                                hit.solvent.as_deref().unwrap_or("Solvent unknown"),
                                hit.matched,
                                hit.reference_count,
                                hit.mean_error_ppm,
                                hit.inchi_key
                            )));
                        }
                        body = body.push(sub(renmr::shiftdb::NOTICE));
                    }
                }
            }
            Tab::Experiments => {
                let expand = if self.acquisition {
                    Icon::Down
                } else {
                    Icon::Right
                };
                body = body.push(self.evidence(d));
                let is_1d_13c = !two
                    && axis
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case("13C");
                let is_2d_hc = two
                    && s.axes[0]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case("1H")
                    && s.axes[1]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case("13C");
                if is_1d_13c || is_2d_hc {
                    let active_idx = self.active;
                    let current_kind = d.effective_edit_kind();
                    let role_txt = match d.edit_role {
                        renmr::process::CarbonEditRole::Standard => "Standard (not edited)",
                        _ => current_kind.map_or("Standard / Auto", |k| k.label()),
                    };
                    let mut choices: Vec<renmr::process::CarbonEditRole> = vec![
                        renmr::process::CarbonEditRole::Auto,
                        renmr::process::CarbonEditRole::Standard,
                    ];
                    if is_1d_13c {
                        choices.extend(
                            renmr::process::CarbonEditKind::ALL_1D
                                .into_iter()
                                .map(renmr::process::CarbonEditRole::from_kind),
                        );
                    } else if d.raw.processed || d.settings.signed_2d {
                        choices.push(renmr::process::CarbonEditRole::EditedHsqc);
                        choices.push(renmr::process::CarbonEditRole::Hsqc);
                    } else {
                        choices.push(renmr::process::CarbonEditRole::Hsqc);
                    }
                    let mut role_chips = row![].spacing(4).align_y(Center);
                    for role in choices {
                        let on = d.edit_role == role;
                        role_chips = role_chips.push(
                            button(txt(role.label(), 12., if on { BLUE } else { INK }).font(MED))
                                .padding([3, 7])
                                .style(flat(on))
                                .on_press(Msg::SetEditRole(active_idx, role)),
                        );
                    }
                    body = body
                        .push(hair())
                        .push(
                            row![title("Carbon editing role"), gap(), sub(role_txt)]
                                .align_y(Center),
                        )
                        .push(role_chips.wrap());
                    if current_kind.is_some_and(renmr::process::CarbonEditKind::is_signed_edited) {
                        if let Some(warn) = d
                            .carbon_edit_source()
                            .and_then(|src| src.polarity_warning())
                        {
                            body = body.push(warning(&warn));
                        }
                        body = body.push(check(
                            "Invert edited peak signs (±180°)",
                            d.invert_edit_sign,
                            Msg::ToggleEditPolarity(active_idx),
                            WARN,
                        ));
                    }
                }
                body = body.push(hair()).push(
                    button(
                        row![
                            icon(expand, MUTED, 13.),
                            title("Acquisition"),
                            gap(),
                            sub(if d.raw.processed { "Processed" } else { "Raw" })
                        ]
                        .align_y(Center)
                        .spacing(6),
                    )
                    .on_press(Msg::Acquisition)
                    .padding([5, 0])
                    .width(Fill)
                    .style(flat(false)),
                );
                if self.acquisition {
                    body=body.push(hint(detail("Input ID",d.input_id()[..16].to_owned()),
                        "First 16 digits of the decoded input SHA-256. Export the study report for the full ID."));
                    for (label, value) in [
                        ("Vendor", s.vendor.clone()),
                        ("Experiment", s.experiment.clone()),
                        ("Solvent", solvent(&s.solvent)),
                    ] {
                        if !value.is_empty() {
                            let item = detail(label, shorten(&value, 20));
                            body = body.push(if value.chars().count() > 20 {
                                hint(item, value)
                            } else {
                                item
                            });
                        }
                    }
                    for (i, a) in s.axes.iter().enumerate() {
                        if two {
                            body = body.push(title(format!(
                                "{} · {}",
                                if i == 0 { "F2" } else { "F1" },
                                a.nucleus
                            )));
                        }
                        body = body
                            .push(detail("Frequency", format!("{:.3} MHz", a.frequency_mhz)))
                            .push(detail("Sweep width", format!("{:.2} Hz", a.width_hz)))
                            .push(detail("Center", format!("{:.4} ppm", a.center_ppm)))
                            .push(detail("Input points", d.raw.axes[i].points.to_string()))
                            .push(detail("Displayed points", a.points.to_string()));
                    }
                }
                if !s.warnings.is_empty() {
                    body = body.push(hair()).push(title("Acquisition notes"));
                    for message in &s.warnings {
                        body = body.push(warning(message));
                    }
                }
                if !self.errors.is_empty() {
                    body = body.push(hair()).push(title("Import issues"));
                    for error in &self.errors {
                        body = body.push(warning(error));
                    }
                }
            }
            Tab::Search => {
                let mode = |name: &str, compare| {
                    let on = self.compare == compare;
                    button(
                        txt(name, 13., if on { BLUE } else { MUTED })
                            .font(MED)
                            .width(Fill)
                            .align_x(Center),
                    )
                    .padding([8, 4])
                    .style(flat(on))
                    .width(Fill)
                    .on_press_maybe(
                        (!on && self.busy.is_none()).then_some(Msg::CompareMode(compare)),
                    )
                };
                body = body.push(
                    row![mode("Formula", false), mode("Compare structures", true)].spacing(3),
                );
                let runnable = self.busy.is_none()
                    && if self.compare {
                        self.choices.iter().filter(|s| !s.trim().is_empty()).count() >= 2
                    } else {
                        !self.formula.trim().is_empty()
                    };
                if self.compare {
                    body = body.push(sub(
                        "Enter one SMILES per field. Supply at least two structures.",
                    ));
                    let mut choices = column![].spacing(6);
                    for (i, value) in self.choices.iter().enumerate() {
                        choices = choices.push(
                            row![
                                num((i + 1).to_string()).width(20),
                                entry(
                                    match i {
                                        0 => "CCO",
                                        1 => "COC",
                                        _ => "SMILES",
                                    },
                                    value
                                )
                                .on_input(move |v| Msg::Choice(i, v))
                                .on_submit_maybe(runnable.then_some(Msg::Search))
                            ]
                            .align_y(Center),
                        );
                    }
                    body = body.push(choices).push(tool(
                        Icon::Plus,
                        "Add structure",
                        Msg::AddChoice,
                        false,
                    ));
                } else {
                    body = body.push(column![sub("Molecular formula"),
                        entry("C6H10O3", &self.formula).on_input(Msg::Formula).on_submit_maybe(runnable.then_some(Msg::Search))
                    ].spacing(5)).push(sub("Neutral C, H, N and O structures with up to nine heavy atoms and one ring."));
                }
                body = body.push(hair()).push(self.evidence(d));
                let run = if self.compare {
                    "Compare structures"
                } else {
                    "Find candidates"
                };
                body = body.push(
                    primary(run, Msg::Search)
                        .width(Fill)
                        .on_press_maybe(runnable.then_some(Msg::Search)),
                );
                if let Some(results) = &self.results {
                    let search = &results.evidence;
                    let fitted = !results.fits.is_empty();
                    body = body
                        .push(hair())
                        .push(title(format!("{} structures screened", search.examined)));
                    for message in &search.warnings {
                        body = body.push(warning(message));
                    }
                    body = body.push(sub(if fitted {
                        "Sorted by lowest fit loss. Higher peak support means more agreement with the selected experiments."
                    } else {
                        "Higher peak support indicates more agreement. Select a structure to inspect it."
                    }));
                    let mut heading = row![
                        sub("Structure").width(Fill),
                        sub("Support").width(58).align_x(Right)
                    ];
                    if fitted {
                        heading = heading.push(sub("Fit loss").width(66).align_x(Right));
                    }
                    let mut rows = column![container(heading).padding([0, 6])].spacing(4);
                    let mut candidates: Vec<_> = search
                        .candidates
                        .iter()
                        .map(|c| {
                            let fit = results
                                .fits
                                .iter()
                                .find(|(name, _)| name == &c.smiles)
                                .map(|(_, a)| &a.fit);
                            (c, fit)
                        })
                        .collect();
                    if fitted {
                        candidates.sort_by(|(_, a), (_, b)| {
                            a.map_or(f64::INFINITY, |f| f.score)
                                .total_cmp(&b.map_or(f64::INFINITY, |f| f.score))
                        });
                    }
                    for (c, fit) in candidates {
                        let active = self.source == c.smiles;
                        let conflict = c.poor_match || fit.is_some_and(|f| f.poor_match);
                        let mut item = row![].align_y(Center);
                        if conflict {
                            item = item
                                .push(icon(Icon::Warning, WARN, 14.))
                                .push(Space::new().width(4));
                        }
                        item = item
                            .push(num(shorten(&c.smiles, if fitted { 14 } else { 22 })).width(Fill))
                            .push(
                                num(format!("{:.0}%", 100. * c.score))
                                    .width(58)
                                    .align_x(Right),
                            );
                        if let Some(f) = fit {
                            item =
                                item.push(num(format!("{:.3}", f.score)).width(66).align_x(Right));
                        }
                        let mut tip = c.smiles.clone();
                        for warning in c
                            .warnings
                            .iter()
                            .chain(fit.into_iter().flat_map(|f| f.warnings.iter()))
                        {
                            tip.push('\n');
                            tip.push_str(warning);
                        }
                        rows = rows.push(hint(
                            button(item)
                                .padding([8, 6])
                                .width(Fill)
                                .style(flat(active))
                                .on_press(Msg::Candidate(c.smiles.clone())),
                            tip,
                        ));
                    }
                    body = body.push(rows);
                }
            }
            Tab::Si => {
                let out = crate::si::generate(self, self.si_options);
                let mut styles = row![].spacing(4).align_y(Center);
                for style in crate::si::SiStyle::ALL {
                    let active = self.si_options.style == style;
                    styles = styles.push(
                        button(txt(style.label(), 12., if active { BLUE } else { INK }).font(MED))
                            .padding([4, 9])
                            .style(flat(active))
                            .on_press(Msg::SiStyle(style)),
                    );
                }
                let linked_1d_count = self
                    .docs
                    .iter()
                    .enumerate()
                    .filter(|(i, doc)| {
                        doc.spectrum.axes.len() == 1 && (*i == self.active || self.is_linked(doc))
                    })
                    .count();
                body = body
                    .push(title("Generate experimental text"))
                    .push(styles.wrap())
                    .push(check(
                        "Exclude tagged / solvent signals",
                        self.si_options.exclude_tagged,
                        Msg::ToggleSiExcludeTagged,
                        BLUE,
                    ))
                    .push(check(
                        "Hide trace / satellites (< 0.35 H)",
                        self.si_options.hide_trace,
                        Msg::ToggleSiHideTrace,
                        BLUE,
                    ))
                    .push(check(
                        "Include atom assignments",
                        self.si_options.include_assignments,
                        Msg::ToggleSiAssignments,
                        TEAL,
                    ));
                let has_13c_in_si = (!two
                    && axis
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case("13C"))
                    || (self.si_options.all_linked_1d
                        && self.docs.iter().enumerate().any(|(i, doc)| {
                            doc.spectrum.axes.len() == 1
                                && doc.spectrum.axes[0]
                                    .nucleus
                                    .trim_start_matches('^')
                                    .eq_ignore_ascii_case("13C")
                                && (i == self.active || self.is_linked(doc))
                        }));
                if has_13c_in_si {
                    body = body.push(check(
                        "Include ¹³C multiplicities (C/CH/CH₂/CH₃)",
                        self.si_options.include_carbon_types,
                        Msg::ToggleSiCarbonTypes,
                        TEAL,
                    ));
                }
                if linked_1d_count > 1 || (two && linked_1d_count > 0) {
                    body = body.push(check(
                        &format!("All linked 1D experiments ({linked_1d_count})"),
                        self.si_options.all_linked_1d,
                        Msg::ToggleSiAllLinked,
                        BLUE,
                    ));
                }
                if !out.text.is_empty() {
                    let mut meta = format!("{} signal(s)", out.included_count);
                    if out.excluded_count > 0 {
                        meta.push_str(&format!(" · {} excluded", out.excluded_count));
                    }
                    if let Some(h) = out.total_h_reported {
                        meta.push_str(&format!(" · {h}H total"));
                    }
                    body = body.push(sub(meta)).push(
                        container(txt(out.text.clone(), 12.5, INK).font(NUM_FONT))
                            .padding([10, 12])
                            .width(Fill)
                            .style(|_| {
                                container::Style::default()
                                    .background(PANEL)
                                    .border(Border::default().rounded(6).width(1).color(LINE))
                            }),
                    );
                    let actions = row![
                        primary("Copy text", Msg::CopySiText).width(110).padding(8),
                        ghost(
                            format!(
                                "Save .{}",
                                self.si_options
                                    .style
                                    .extension()
                                    .rsplit('.')
                                    .next()
                                    .unwrap_or("txt")
                            ),
                            Msg::SaveSiText
                        ),
                        gap(),
                    ]
                    .spacing(6)
                    .align_y(Center);
                    body = body.push(actions);
                }
                for w in &out.warnings {
                    body = body.push(sub(w).color(WARN));
                }

                body = body
                    .push(hair())
                    .push(title("Check pasted SI text"))
                    .push(sub(
                        "Paste an NMR line (ACS, RSC, LaTeX, or Markdown) to check shifts, J, integrals, and total H against the spectrum and structure.",
                    ))
                    .push(
                        text_input(
                            "¹H NMR (500 MHz, CDCl₃): δ 4.21 (q, J = 7.1 Hz, 2H), …",
                            &self.si_check_input,
                        )
                        .id("si-check-input")
                        .on_input(Msg::EditSiCheck)
                        .on_submit(Msg::RunSiCheck)
                        .padding(8)
                        .size(12.5),
                    );
                let mut check_actions = row![
                    primary("Check text", Msg::RunSiCheck).width(105).padding(8),
                    tool(Icon::Paste, "Paste", Msg::PasteSiCheck, false),
                ]
                .spacing(6)
                .align_y(Center);
                if !self.si_check_input.is_empty() || self.si_checked {
                    check_actions = check_actions.push(ghost("Clear", Msg::ClearSiCheck));
                }
                body = body.push(check_actions);

                if self.si_checked {
                    let rep =
                        crate::si::check_si_text(&self.si_check_input, d, self.molecule.as_ref());
                    let mut summary = row![
                        txt(format!("{} matched", rep.matched), 12.5, TEAL).font(MED),
                        txt(
                            format!("{} warnings", rep.warnings),
                            12.5,
                            if rep.warnings > 0 { WARN } else { MUTED }
                        )
                        .font(MED),
                        txt(
                            format!("{} mismatches", rep.mismatches),
                            12.5,
                            if rep.mismatches > 0 { RED } else { MUTED }
                        )
                        .font(MED),
                    ]
                    .spacing(10)
                    .align_y(Center);
                    if let Some(rh) = rep.reported_h {
                        let h_str = match rep.expected_h {
                            Some((_, total)) => format!("{rh}/{total}H"),
                            None => format!("{rh}H"),
                        };
                        summary = summary.push(gap()).push(num(h_str));
                    }
                    body = body.push(summary);

                    for finding in &rep.findings {
                        let (badge, color): (El<'_>, Color) = match finding.severity {
                            crate::si::Severity::Ok => (icon(Icon::Check, TEAL, 12.), TEAL),
                            crate::si::Severity::Warn => {
                                (txt("!", 12.5, WARN).font(BOLD).into(), WARN)
                            }
                            crate::si::Severity::Mismatch => {
                                (txt("×", 12.5, RED).font(BOLD).into(), RED)
                            }
                        };
                        let content =
                            row![badge, txt(finding.message.clone(), 12., color).width(Fill)]
                                .spacing(6)
                                .align_y(Center);
                        if let Some(ppm) = finding.ppm {
                            body = body.push(
                                button(content)
                                    .width(Fill)
                                    .padding([4, 6])
                                    .style(flat(false))
                                    .on_press(Msg::Inspect(ppm)),
                            );
                        } else {
                            body = body.push(container(content).padding([3, 6]).width(Fill));
                        }
                    }
                }
            }
            Tab::Figure => {
                let fo = &self.figure_options;
                if let Some((handle, summary)) = self.figure_preview() {
                    let aspect = (summary.height_mm / summary.width_mm.max(1.0)) as f32;
                    let preview_h = (288.0 * aspect).clamp(112.0, 224.0);
                    body = body.push(
                        container(
                            iced::widget::svg(handle)
                                .width(Fill)
                                .height(Length::Fixed(preview_h)),
                        )
                        .padding(4)
                        .width(Fill)
                        .style(|_| {
                            container::Style::default()
                                .background(WHITE)
                                .border(Border::default().rounded(6).width(1).color(LINE))
                        }),
                    );
                    let mut meta = format!(
                        "{} × {} {}",
                        fo.unit.format_mm(summary.width_mm),
                        fo.unit.format_mm(summary.height_mm),
                        fo.unit.label()
                    );
                    if fo.format == crate::figure::FigureFormat::Png {
                        let (pw, ph, eff_dpi, _) = fo.effective_png_size();
                        meta.push_str(&format!(" · {pw} × {ph} px ({eff_dpi} DPI)"));
                    } else {
                        meta.push_str(&format!(
                            " ({:.0} × {:.0} pt)",
                            summary.width_pt.round(),
                            summary.height_pt.round()
                        ));
                    }
                    if summary.insets_drawn > 0 {
                        meta.push_str(&format!(
                            " · {} inset{}",
                            summary.insets_drawn,
                            if summary.insets_drawn == 1 { "" } else { "s" }
                        ));
                    }
                    if summary.is_2d && summary.contour_segments > 0 {
                        meta.push_str(&format!(" · {} segs", summary.contour_segments));
                    }
                    body = body.push(sub(meta));
                    if fo.format == crate::figure::FigureFormat::Png {
                        let (pw, ph, eff_dpi, clamped) = fo.effective_png_size();
                        if clamped {
                            body = body.push(warning(&format!(
                                "PNG capped to {pw} × {ph} px (effective {eff_dpi} DPI) for safe memory usage."
                            )));
                        }
                    }
                    if summary.contours_floor_raised {
                        body = body.push(warning(
                            "2D contour floor was raised to stay within the vector segment budget; weak cross-peaks may be hidden.",
                        ));
                    }
                    if summary.omitted_labels > 0 {
                        body = body.push(warning(&format!(
                            "{} label{} omitted due to tight figure dimensions.",
                            summary.omitted_labels,
                            if summary.omitted_labels == 1 { "" } else { "s" }
                        )));
                    }
                }

                let mut formats = row![].spacing(4);
                for fmt in crate::figure::FigureFormat::ALL {
                    let active = fo.format == fmt;
                    formats = formats.push(
                        button(txt(fmt.label(), 12.5, if active { BLUE } else { INK }).font(MED))
                            .padding([4, 10])
                            .style(flat(active))
                            .on_press(Msg::FigureFormat(fmt)),
                    );
                }
                let mut presets = row![].spacing(4);
                for preset in crate::figure::SizePreset::ALL {
                    let active = fo.preset == preset;
                    presets = presets.push(
                        button(txt(preset.label(), 12., if active { BLUE } else { INK }).font(MED))
                            .padding([3, 7])
                            .style(flat(active))
                            .on_press(Msg::FigurePreset(preset)),
                    );
                }
                let mut units = row![].spacing(3);
                for u in crate::figure::FigureUnit::ALL {
                    let active = fo.unit == u;
                    units = units.push(
                        button(txt(u.label(), 12., if active { BLUE } else { MUTED }).font(MED))
                            .padding([4, 7])
                            .style(flat(active))
                            .on_press(Msg::FigureUnit(u)),
                    );
                }
                let dim_row = row![
                    column![
                        sub("Width"),
                        text_input("178", &self.figure_width_draft)
                            .on_input(Msg::FigureWidth)
                            .padding(6)
                            .size(12.5),
                    ]
                    .spacing(3)
                    .width(Fill),
                    column![
                        sub("Height"),
                        text_input("100", &self.figure_height_draft)
                            .on_input(Msg::FigureHeight)
                            .padding(6)
                            .size(12.5),
                    ]
                    .spacing(3)
                    .width(Fill),
                    column![sub("Unit"), units].spacing(3),
                ]
                .spacing(8)
                .align_y(iced::Bottom);

                body = body
                    .push(hair())
                    .push(title("Format & size"))
                    .push(formats)
                    .push(presets.wrap())
                    .push(dim_row);
                if let Some(err) = &self.figure_dim_error {
                    body = body.push(warning(err));
                }

                if fo.format == crate::figure::FigureFormat::Png {
                    let mut dpis = row![sub("Resolution")].spacing(5).align_y(Center);
                    for dpi in crate::figure::FigureOptions::DPI_CHOICES {
                        let active = fo.dpi == dpi;
                        dpis = dpis.push(
                            button(
                                txt(format!("{dpi} DPI"), 12., if active { BLUE } else { INK })
                                    .font(MED),
                            )
                            .padding([3, 7])
                            .style(flat(active))
                            .on_press(Msg::FigureDpi(dpi)),
                        );
                    }
                    body = body.push(dpis);
                }

                body = body
                    .push(hair())
                    .push(title("Figure contents"))
                    .push(check(
                        "Use current zoom & gain",
                        fo.use_current_view,
                        Msg::ToggleFigureCurrentView,
                        BLUE,
                    ))
                    .push(check(
                        "Header title & formula",
                        fo.show_title,
                        Msg::ToggleFigureTitle,
                        BLUE,
                    ))
                    .push(check(
                        "Peak & assignment labels",
                        fo.show_labels,
                        Msg::ToggleFigureLabels,
                        BLUE,
                    ));
                if !two {
                    if !d.regions.is_empty() {
                        body = body.push(check(
                            "Integral curves & values",
                            fo.show_integrals,
                            Msg::ToggleFigureIntegrals,
                            TEAL,
                        ));
                    }
                    body = body.push(check(
                        "Zoomed multiplet insets",
                        fo.show_insets,
                        Msg::ToggleFigureInsets,
                        BLUE,
                    ));
                    if !self.overlays.is_empty() {
                        body = body.push(check(
                            "Compared spectra & stack",
                            fo.show_overlays,
                            Msg::ToggleFigureOverlays,
                            BLUE,
                        ));
                    }
                    if d.analysis.is_some() {
                        body = body.push(check(
                            "Fitted trace & residual",
                            fo.show_fit,
                            Msg::ToggleFigureFit,
                            BLUE,
                        ));
                    }
                } else if !d.volumes_2d.is_empty() {
                    body = body.push(check(
                        "2D volume boxes & values",
                        fo.show_integrals,
                        Msg::ToggleFigureIntegrals,
                        TEAL,
                    ));
                }
                if self.molecule.is_some() {
                    body = body.push(check(
                        "Embed ReShiki structure",
                        fo.show_structure,
                        Msg::ToggleFigureStructure,
                        TEAL,
                    ));
                }
                if fo.format == crate::figure::FigureFormat::Svg {
                    body = body.push(check(
                        "Outline text (font-independent)",
                        fo.outline_text_svg,
                        Msg::ToggleFigureOutlineText,
                        BLUE,
                    ));
                }

                let save_label = format!("Save {}…", fo.format.label());
                let mut actions = row![primary(&save_label, Msg::SaveFigure).width(120).padding(8)]
                    .spacing(6)
                    .align_y(Center);
                if fo.format == crate::figure::FigureFormat::Svg {
                    actions = actions.push(ghost("Copy SVG", Msg::CopyFigureSvg));
                }
                body = body.push(hair()).push(actions);
            }
            Tab::Qnmr => {
                use crate::work::QnmrField;
                use renmr::qnmr::{RelaxationStatus, STANDARDS};

                if two {
                    body = body.push(sub(
                        "Select a 1D spectrum (¹H, ¹⁹F, ³¹P, or inverse-gated ¹³C) to run quantitative NMR purity, molar-ratio, or reaction-yield analysis.",
                    ));
                    return body;
                }

                let q = &d.qnmr;
                let eval = d.qnmr_evaluate();

                // 1. Live Result / Guidance Card
                match &eval {
                    Some(Ok((_input, res))) => {
                        let mut card = column![].spacing(6).width(Fill);
                        let k_badge = match res.effective_dof {
                            Some(dof) if dof <= 30.0 => {
                                format!("k = {:.2} (ν = {:.1})", res.coverage_k, dof)
                            }
                            _ => format!("k = {:.2} (~95% CI)", res.coverage_k),
                        };
                        if let (Some(p), Some(u2)) = (res.purity_pct, res.purity_expanded_u_pct) {
                            let color = if p > 100.0 + u2 { WARN } else { TEAL };
                            card = card
                                .push(
                                    row![sub("Purity (% w/w)"), gap(), txt(k_badge, 11., MUTED)]
                                        .align_y(Center),
                                )
                                .push(txt(format!("{p:.2} ± {u2:.2}%"), 20., color).font(NUM_FONT));
                        } else {
                            card = card
                                .push(
                                    row![
                                        sub("Molar ratio (n_x / n_std)"),
                                        gap(),
                                        txt(k_badge, 11., MUTED),
                                    ]
                                    .align_y(Center),
                                )
                                .push(
                                    txt(
                                        format!(
                                            "{:.4} ± {:.4}",
                                            res.molar_ratio, res.molar_ratio_expanded_u
                                        ),
                                        18.,
                                        TEAL,
                                    )
                                    .font(NUM_FONT),
                                )
                                .push(detail(
                                    "Analyte mol% (vs. std)",
                                    format!("{:.2} mol%", res.mol_percent),
                                ));
                        }
                        if res.purity_pct.is_some() {
                            card = card
                                .push(detail(
                                    "Molar ratio (n_x / n_std)",
                                    format!(
                                        "{:.4} ± {:.4}",
                                        res.molar_ratio, res.molar_ratio_expanded_u
                                    ),
                                ))
                                .push(detail(
                                    "Analyte mol% (vs. std)",
                                    format!("{:.2} mol%", res.mol_percent),
                                ));
                        }
                        if let (Some(mmol), Some(u_mmol)) = (res.analyte_mmol, res.analyte_mmol_u) {
                            card = card.push(detail(
                                "Analyte amount",
                                format!("{mmol:.4} ± {:.4} mmol", res.coverage_k * u_mmol),
                            ));
                        }
                        if let (Some(mg), Some(u_mg)) = (res.analyte_mass_mg, res.analyte_mass_u_mg)
                        {
                            card = card.push(detail(
                                "Analyte mass",
                                format!("{mg:.2} ± {:.2} mg", res.coverage_k * u_mg),
                            ));
                        }
                        if let (Some(y), Some(uy)) = (res.yield_pct, res.yield_expanded_u_pct) {
                            card = card
                                .push(detail("NMR reaction yield", format!("{y:.1} ± {uy:.1}%")));
                        }
                        if res.per_signal_ratios.len() >= 2 {
                            let parts = q
                                .analyte_signals
                                .iter()
                                .zip(&res.per_signal_ratios)
                                .map(|(s, r)| format!("{:.2} ppm: {r:.3}", s.ppm))
                                .collect::<Vec<_>>()
                                .join(" · ");
                            card = card.push(sub(format!("Per-signal ratios: {parts}")));
                        }
                        if res.purity_pct.is_none()
                            && (!q.sample_mass_mg.trim().is_empty()
                                || !q.std_mass_mg.trim().is_empty()
                                || !q.analyte_mw.trim().is_empty()
                                || !q.std_mw.trim().is_empty())
                        {
                            card = card.push(sub(
                                "Enter Std MW, Std mass, Analyte MW, and Sample mass for % w/w purity.",
                            ));
                        }

                        // Relaxation compliance badge
                        let (rel_badge, rel_color) = match res.relaxation.status {
                            RelaxationStatus::Quantitative => ("Quantitative relaxation", TEAL),
                            RelaxationStatus::Caution => ("Borderline relaxation", WARN),
                            RelaxationStatus::Incomplete => ("Incomplete relaxation", RED),
                            RelaxationStatus::Unchecked => ("Relaxation unchecked", MUTED),
                        };
                        let tr_note = res.relaxation.tr_over_t1.map_or_else(
                            || {
                                res.relaxation
                                    .recycle_time_s
                                    .map_or_else(String::new, |tr| format!("TR = {tr:.2} s"))
                            },
                            |r| format!("{r:.1} × T₁"),
                        );
                        card = card.push(hair()).push(
                            row![
                                txt(rel_badge, 12., rel_color).font(MED),
                                gap(),
                                txt(tr_note, 11.5, rel_color).font(NUM_FONT),
                            ]
                            .align_y(Center),
                        );
                        let rel_detail = res
                            .relaxation
                            .message
                            .strip_prefix("Quantitative relaxation: ")
                            .or_else(|| {
                                res.relaxation
                                    .message
                                    .strip_prefix("Borderline relaxation: ")
                            })
                            .or_else(|| {
                                res.relaxation
                                    .message
                                    .strip_prefix("Incomplete relaxation: ")
                            })
                            .unwrap_or(&res.relaxation.message);
                        card = card.push(txt(rel_detail, 11.5, rel_color));

                        if !res.contributors.is_empty() {
                            card = card
                                .push(hair())
                                .push(sub("GUM uncertainty budget (variance share)").font(MED));
                            for c in res.contributors.iter().take(4) {
                                card = card.push(detail(c.label, format!("{:.0}%", c.share_pct)));
                            }
                        }

                        let extra_warnings: Vec<&String> = res
                            .warnings
                            .iter()
                            .filter(|w| w.as_str() != res.relaxation.message.as_str())
                            .collect();
                        if !extra_warnings.is_empty() {
                            card = card.push(hair());
                            for w in extra_warnings {
                                card = card.push(warning(w));
                            }
                        }

                        body = body.push(container(card).padding(11).width(Fill).style(qnmr_card));
                    }
                    Some(Err(err)) => {
                        body = body.push(
                            container(warning(err))
                                .padding(10)
                                .width(Fill)
                                .style(qnmr_card),
                        );
                    }
                    None => {
                        body = body.push(
                            container(
                                column![
                                    txt("Quantitative NMR assay", 12.5, INK).font(MED),
                                    sub("1. Select a peak or integral row and click Use selected for the internal standard."),
                                    sub("2. Select one or more analyte peaks and click Add selected."),
                                    sub("3. Enter masses and molar masses for % w/w purity, or read molar ratio directly."),
                                ]
                                .spacing(4),
                            )
                            .padding(10)
                            .width(Fill)
                            .style(qnmr_card),
                        );
                    }
                }

                // 2. Internal standard presets (matching nucleus first)
                let nuc = d.spectrum.axes[0].nucleus.trim_start_matches('^');
                let mut ordered_presets: Vec<_> = STANDARDS.iter().collect();
                ordered_presets.sort_by_key(|s| {
                    if s.nucleus.eq_ignore_ascii_case(nuc) {
                        0_u8
                    } else {
                        1_u8
                    }
                });
                let mut preset_row = row![].spacing(4).align_y(Center);
                for st in ordered_presets {
                    let active = q.std_name == st.name;
                    let compatible = st.nucleus.eq_ignore_ascii_case(nuc);
                    let tip = if compatible {
                        format!(
                            "{} · MW {:.2} · N = {} · {} · typ. T₁ ≈ {:.1} s",
                            st.name,
                            st.molar_mass,
                            st.nuclei_count,
                            st.typical_ppm,
                            st.typical_t1_s
                        )
                    } else {
                        format!(
                            "{} preset is for {} spectra (active: {})",
                            st.name,
                            st.nucleus,
                            d.label()
                        )
                    };
                    preset_row = preset_row.push(hint(
                        button(
                            txt(
                                st.short_name,
                                11.5,
                                if active {
                                    BLUE
                                } else if compatible {
                                    MUTED
                                } else {
                                    LINE
                                },
                            )
                            .font(MED),
                        )
                        .padding([3, 7])
                        .style(flat(active))
                        .on_press_maybe(compatible.then_some(Msg::QnmrPreset(st.id))),
                        tip,
                    ));
                }
                body = body
                    .push(sub("Internal standard presets").font(MED))
                    .push(preset_row.wrap());

                // 3. Signals selection
                let area_source = if d.custom_ranges || d.groups.is_empty() {
                    "Live areas from Integrals"
                } else {
                    "Live areas from Signals"
                };
                body = body
                    .push(hair())
                    .push(row![title("Signals"), gap(), sub(area_source)].align_y(Center));

                let std_row: El<'_> = if let Some(p) = q.std_ppm {
                    let info = d.qnmr_resolve_signal(p).map_or_else(
                        || format!("{p:.3} ppm · unmatched"),
                        |r| format!("{:.3} ppm · {:.2e}", r.center_ppm, r.area),
                    );
                    row![
                        button(txt(info, 11.5, BLUE).font(NUM_FONT))
                            .padding([4, 6])
                            .style(flat(true))
                            .width(Fill)
                            .on_press(Msg::Inspect(p)),
                        hint(
                            ghost("Replace", Msg::QnmrSetStandard),
                            "Replace standard signal with the currently selected signal or integral",
                        ),
                        hint(
                            tool(Icon::Remove, "", Msg::QnmrClearStandard, false),
                            "Clear internal standard signal",
                        ),
                    ]
                    .spacing(4)
                    .align_y(Center)
                    .into()
                } else {
                    row![
                        sub("Standard: not selected"),
                        gap(),
                        primary("Use selected", Msg::QnmrSetStandard)
                            .padding([5, 10])
                            .width(Length::Shrink),
                    ]
                    .spacing(6)
                    .align_y(Center)
                    .into()
                };
                body = body.push(std_row);

                body = body.push(
                    row![
                        sub("Standard N (nuclei)").width(Fill),
                        entry("e.g. 6", &q.std_n)
                            .width(86)
                            .on_input(|s| Msg::QnmrField(QnmrField::StdN, s)),
                    ]
                    .spacing(8)
                    .align_y(Center),
                );

                let analyte_hdr = row![
                    sub(format!("Analyte signals ({})", q.analyte_signals.len())).font(MED),
                    gap(),
                    hint(
                        ghost("Add selected", Msg::QnmrAddAnalyte),
                        "Add the currently selected signal or integral to the analyte average",
                    ),
                ]
                .spacing(6)
                .align_y(Center);
                body = body.push(analyte_hdr);
                if q.analyte_signals.is_empty() {
                    body = body.push(sub(
                        "Click a signal or integral row in the table, then click Add selected.",
                    ));
                } else {
                    for (idx, sig) in q.analyte_signals.iter().enumerate() {
                        let resolved = d.qnmr_resolve_signal(sig.ppm);
                        let label_txt = resolved.as_ref().map_or_else(
                            || format!("{:.3} ppm · unmatched", sig.ppm),
                            |r| format!("{:.3} ppm · {:.2e}", r.center_ppm, r.area),
                        );
                        body = body.push(
                            row![
                                button(
                                    txt(
                                        label_txt,
                                        11.5,
                                        if resolved.is_some() { INK } else { WARN },
                                    )
                                    .font(NUM_FONT),
                                )
                                .padding([4, 6])
                                .style(flat(false))
                                .width(Fill)
                                .on_press(Msg::Inspect(sig.ppm)),
                                sub("N"),
                                entry("1", &sig.n_text)
                                    .width(52)
                                    .on_input(move |s| Msg::QnmrAnalyteN(idx, s)),
                                hint(
                                    tool(Icon::Remove, "", Msg::QnmrRemoveAnalyte(idx), false),
                                    "Remove this analyte signal",
                                ),
                            ]
                            .spacing(5)
                            .align_y(Center),
                        );
                    }
                }

                // 4. Masses & Molar Masses
                let labeled_input = |lbl: &'static str,
                                     ph: &'static str,
                                     val: &str,
                                     field: QnmrField|
                 -> Column<'_, Msg> {
                    column![
                        sub(lbl),
                        entry(ph, val).on_input(move |s| Msg::QnmrField(field, s)),
                    ]
                    .spacing(3)
                    .width(Fill)
                };

                body = body
                    .push(hair())
                    .push(title("Standard & sample"))
                    .push(labeled_input(
                        "Standard name",
                        "e.g. Dimethyl sulfone",
                        &q.std_name,
                        QnmrField::StdName,
                    ))
                    .push(
                        row![
                            labeled_input("Std MW (g/mol)", "94.13", &q.std_mw, QnmrField::StdMw),
                            labeled_input(
                                "Std mass (mg)",
                                "e.g. 5.00",
                                &q.std_mass_mg,
                                QnmrField::StdMass,
                            ),
                        ]
                        .spacing(8),
                    )
                    .push(
                        row![
                            labeled_input(
                                "Std purity (%)",
                                "99.90",
                                &q.std_purity_pct,
                                QnmrField::StdPurity,
                            ),
                            labeled_input(
                                "Std purity u (%)",
                                "0.05",
                                &q.std_purity_u_pct,
                                QnmrField::StdPurityU,
                            ),
                        ]
                        .spacing(8),
                    );

                let struct_mw = self.molecule.as_ref().and_then(renmr::qnmr::molar_mass);
                let mut an_hdr = row![sub("Analyte").font(MED), gap()].align_y(Center);
                if let Some(mw) = struct_mw {
                    an_hdr = an_hdr.push(hint(
                        ghost(format!("From structure ({mw:.2})"), Msg::QnmrUseStructureMw),
                        "Fill analyte MW from the loaded chemical structure (IUPAC atomic weights)",
                    ));
                }
                body = body
                    .push(an_hdr)
                    .push(labeled_input(
                        "Analyte name",
                        "e.g. Product / crude sample",
                        &q.analyte_name,
                        QnmrField::AnalyteName,
                    ))
                    .push(
                        row![
                            labeled_input(
                                "Analyte MW (g/mol)",
                                "e.g. 200.24",
                                &q.analyte_mw,
                                QnmrField::AnalyteMw,
                            ),
                            labeled_input(
                                "Sample mass (mg)",
                                "e.g. 12.50",
                                &q.sample_mass_mg,
                                QnmrField::SampleMass,
                            ),
                        ]
                        .spacing(8),
                    )
                    .push(labeled_input(
                        "Theoretical amount (mmol, optional for NMR yield %)",
                        "e.g. 0.100",
                        &q.theoretical_mmol,
                        QnmrField::TheoreticalMmol,
                    ));

                // 5. Relaxation & Uncertainty
                let aq_text = d
                    .qnmr_aq_s()
                    .map_or_else(|| "—".to_owned(), |a| format!("{a:.2} s"));
                let d1_from_file = d.raw.relaxation_delay_s.is_some_and(|raw_d1| {
                    q.d1_s
                        .trim()
                        .parse::<f64>()
                        .ok()
                        .is_some_and(|v| (v - raw_d1).abs() < 1e-3)
                });
                let d1_label = if d1_from_file {
                    "d₁ (s, from file)"
                } else {
                    "Relaxation delay d₁ (s)"
                };
                body = body
                    .push(hair())
                    .push(title("Relaxation & uncertainty"))
                    .push(
                        row![
                            labeled_input(d1_label, "e.g. 30", &q.d1_s, QnmrField::D1),
                            column![
                                sub("Acquisition AQ"),
                                container(num(aq_text)).padding([8, 4])
                            ]
                            .spacing(3)
                            .width(105),
                        ]
                        .spacing(8),
                    )
                    .push(
                        row![
                            labeled_input("T₁ std (s)", "e.g. 4.0", &q.t1_std_s, QnmrField::T1Std),
                            labeled_input(
                                "T₁ analyte (s)",
                                "e.g. 3.5",
                                &q.t1_analyte_s,
                                QnmrField::T1Analyte,
                            ),
                        ]
                        .spacing(8),
                    )
                    .push(
                        row![
                            sub("Pulse flip angle"),
                            gap(),
                            button(
                                txt(
                                    "90°",
                                    12.,
                                    if (q.flip_angle_deg - 90.0).abs() < 1.0 {
                                        BLUE
                                    } else {
                                        MUTED
                                    },
                                )
                                .font(MED),
                            )
                            .padding([3, 8])
                            .style(flat((q.flip_angle_deg - 90.0).abs() < 1.0))
                            .on_press(Msg::QnmrFlipAngle(90)),
                            button(
                                txt(
                                    "30°",
                                    12.,
                                    if (q.flip_angle_deg - 30.0).abs() < 1.0 {
                                        BLUE
                                    } else {
                                        MUTED
                                    },
                                )
                                .font(MED),
                            )
                            .padding([3, 8])
                            .style(flat((q.flip_angle_deg - 30.0).abs() < 1.0))
                            .on_press(Msg::QnmrFlipAngle(30)),
                        ]
                        .spacing(5)
                        .align_y(Center),
                    )
                    .push(
                        row![
                            labeled_input(
                                "Balance u (mg)",
                                "0.02",
                                &q.balance_u_mg,
                                QnmrField::BalanceU,
                            ),
                            labeled_input(
                                "Integral u (%)",
                                "0.5",
                                &q.integral_rel_u_pct,
                                QnmrField::IntegralRelU,
                            ),
                        ]
                        .spacing(8),
                    );

                // 6. Actions
                let can_copy = matches!(eval, Some(Ok(_)));
                body = body.push(hair()).push(
                    row![
                        primary("Copy summary", Msg::CopyQnmrSummary)
                            .on_press_maybe(can_copy.then_some(Msg::CopyQnmrSummary))
                            .padding([7, 12]),
                        ghost("Reset", Msg::QnmrReset),
                    ]
                    .spacing(8)
                    .align_y(Center),
                );
            }
            Tab::Help => {
                let cmd = if cfg!(target_os = "macos") {
                    "⌘"
                } else {
                    "Ctrl+"
                };
                body = body
                    .push(sub(crate::build_title()))
                    .push(tool(Icon::Upload, "Save fitting tutorial…", Msg::SaveTutorial, false))
                    .push(sub("Open the saved HTML in a browser to replay a five-spin search or download the practice spectrum."))
                    .push(hair())
                    .push(sub("Hover over a row, atom or site label to preview a linked assignment. Click to keep the selection."))
                    .push(title("Spectrum"));
                for (name, key) in [
                    ("Zoom into a region", "Z · drag"),
                    ("Pan", "H · drag or right-drag"),
                    ("Zoom at cursor", "Scroll"),
                    (
                        "Vertical gain",
                        if cfg!(target_os = "macos") {
                            "[  ]  or ⌥ scroll"
                        } else {
                            "[  ]  or Alt+scroll"
                        },
                    ),
                    ("Integrate a 1D region or 2D volume", "I · drag"),
                    ("Full range", "F or double-click"),
                    ("Previous view", ","),
                    ("Previous / next row", "↑  ↓"),
                ] {
                    body = body.push(detail(name, key));
                }
                body = body
                    .push(hair())
                    .push(title("1D phase · Process (B)"))
                    .push(detail("Set pivot", "Shift-click"))
                    .push(detail("Zero / first order", "Vertical left / right drag"))
                    .push(detail(
                        "Fine adjustment",
                        "Hold Alt / Option before dragging",
                    ));
                body = body.push(hair()).push(title("Workspace"));
                for (name, key) in [
                    (
                        if two {
                            "Cross-peaks"
                        } else if d.groups.is_empty() {
                            "Picked lines"
                        } else {
                            "Signals"
                        },
                        "J",
                    ),
                    ("Pick lines · click or drag a threshold", "P or K"),
                    ("Remove selected line or range", "Delete"),
                    ("Split an integral", "Shift + click"),
                    ("Structure", "A"),
                    ("Processing", "B"),
                    ("Reference", "R"),
                    ("Show shortcuts", "?"),
                    ("Cancel or return", "Esc"),
                ] {
                    body = body.push(detail(name, key));
                }
                body = body.push(hair()).push(title("Actions"));
                for (name, key) in [
                    ("Open files", "O"),
                    ("Open folder", "Shift+O"),
                    ("Paste structure", "V"),
                    ("Fit 1D structure", "Enter"),
                    ("Undo analysis change", "Z"),
                    ("Redo analysis change", "Shift+Z"),
                    ("Toggle inspector", "B"),
                    ("Save analysis report", "S"),
                ] {
                    body = body.push(detail(name, format!("{cmd}{key}")));
                }
            }
            _ => unreachable!("primary inspector screen"),
        }
        body
    }
}
