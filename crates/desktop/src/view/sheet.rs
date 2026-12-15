use super::*;
use iced::widget::column;

pub(super) fn table_height(height: f32) -> f32 {
    (height * 0.32).clamp(172., 272.)
}

pub(super) fn shift(p: f64) -> String {
    format!("{:.3}", if p.abs() < 0.0005 { 0. } else { p })
}
fn cell<'a>(v: impl Into<String>) -> El<'a> {
    num(v).width(Fill).align_x(Right).into()
}
fn area_cell<'a>(value: Option<f64>, places: usize, issue: Option<&str>) -> El<'a> {
    let Some(v) = value else {
        return cell("—");
    };
    let text = crate::work::area_number(v, places);
    match issue {
        Some(note) => hint(
            num(format!("≈{text}"))
                .width(Fill)
                .align_x(Right)
                .color(WARN),
            format!("{note}. Inspect both edges in Integrals."),
        ),
        None => cell(text),
    }
}
fn label<'a>(v: &str) -> El<'a> {
    txt(v, 13., INK).width(Fill).into()
}
fn mini(d: &Document, p: f64, sheet: Sheet) -> El<'_> {
    let window = if sheet == Sheet::Assignments {
        d.fitted_window(p, 44.)
    } else {
        None
    };
    let lens: Element<'_, ()> = canvas(Lens {
        line_model: None,
        endpoint_line: None,
        highlight: window.map(|_| [p, p]),
        site: None,
        satellites: None,
        data: &d.spectrum,
        center: window.map_or(p, |(center, _)| center),
        span_hz: if let Some((_, span)) = window {
            span
        } else if d.origin(p) == "Possible CDCl₃" {
            120.
        } else if d.spectrum.axes[0].nucleus == "13C" {
            let mhz = d.spectrum.axes[0].frequency_mhz;
            d.peaks
                .iter()
                .filter(|&&other| other != p)
                .map(|&other| (p - other).abs() * mhz)
                .fold(36., f64::min)
        } else if sheet == Sheet::Peaks || sheet == Sheet::Signals && d.picks.below_cutoff([p, p]) {
            Lens::line_span_hz(&d.spectrum.axes[0], &d.peaks, p, 44.)
        } else {
            44.
        },
        simulation: None,
        residual: d
            .analysis
            .as_ref()
            .filter(|_| sheet == Sheet::Residual)
            .map(|a| a.fit.residual.as_slice()),
        j: None,
        mini: true,
    })
    .width(72)
    .height(25)
    .into();
    lens.map(move |_| Msg::Inspect(p))
}
impl Workspace {
    pub(super) fn sheet_view<'a>(
        &'a self,
        d: &'a Document,
        w: f32,
        height: f32,
        prediction: ModelView<'_>,
    ) -> El<'a> {
        use Sheet::*;
        let one = d.spectrum.axes.len() == 1;
        let fitted = d.analysis.as_ref();
        let proton = one && d.spectrum.axes[0].nucleus == "1H";
        let peak_list = one && (self.sheet == Peaks || self.sheet == Signals && !proton);
        let model = prediction.ok().flatten();
        let mut tabs = row![].spacing(4).align_y(Center);
        let mut tab = |s, name: &str| {
            let on = if peak_list {
                s == Peaks
            } else {
                self.sheet == s
            };
            let t = button(txt(name, 13., if on { BLUE } else { MUTED }).font(MED))
                .padding([10, 8])
                .on_press(Msg::Sheet(s))
                .style(flat(false));
            tabs = std::mem::replace(&mut tabs, row![].spacing(4).align_y(Center)).push(
                column![
                    t,
                    container(Space::new())
                        .height(2)
                        .width(Fill)
                        .style(surface(if on { BLUE } else { WHITE }))
                ]
                .width(Length::Shrink),
            );
        };
        if !one {
            tab(Signals, "Cross-peaks");
            let vol_label = if d.volumes_2d.is_empty() {
                "Volumes".to_owned()
            } else {
                format!("Volumes ({})", d.volumes_2d.len())
            };
            tab(Integrals, &vol_label);
        }
        if one {
            if proton {
                tab(Signals, "Signals");
            }
            tab(Peaks, "Peaks");
            if !d.picks.ripples.is_empty() {
                tab(Ripples, &format!("Ripples ({})", d.picks.ripples.len()));
            }
            if d.spectrum.axes[0].nucleus != "13C"
                || self.sheet == Integrals
                || !d.regions.is_empty()
            {
                tab(
                    Integrals,
                    if d.custom_ranges && !d.regions.is_empty() {
                        "Integrals · custom"
                    } else {
                        "Integrals"
                    },
                );
            }
            if model.is_some() {
                tab(
                    Assignments,
                    if fitted.is_some() {
                        "Assignments"
                    } else {
                        "Predictions"
                    },
                )
            }
            if fitted.is_some() {
                tab(Residual, "Residuals")
            }
            if d.coupling_channel() {
                tab(Couplings, "Simulation")
            } else {
                if self.molecule.as_ref().is_some_and(|m| d.has_hydride(m)) {
                    tab(Couplings, "Hydride")
                }
                tab(Simulation, "Simulation")
            }
        }
        tabs = tabs.push(gap());
        if !one && self.sheet == Integrals {
            if !d.raw.processed && !d.settings.signed_2d && w > 780. {
                tabs = tabs.push(hint(
                    txt("Magnitude · non-quantitative", 12., WARN).font(MED),
                    "Magnitude 2D spectra discard phase and bias volumes. Enable Signed 2D in Process when quadrature pairs are available.",
                ));
            } else if !d.volumes_2d.is_empty() && d.volume_reference.is_none() && w > 880. {
                tabs = tabs.push(sub("Auto-scaled to largest box"));
            }
            tabs = tabs.push(hint(
                ghost("Auto-box picks", Msg::AutoVolumes2D),
                "Place tight non-overlapping integration boxes around primary picked cross-peaks",
            ));
            for u in [1_usize, 2, 3] {
                let active = d.volume_units == u;
                tabs = tabs.push(
                    button(txt(format!("{u}×"), 12., if active { BLUE } else { MUTED }).font(MED))
                        .padding([3, 6])
                        .style(flat(active))
                        .on_press(Msg::VolumeUnits2D(u)),
                );
            }
            if !d.volumes_2d.is_empty() {
                tabs = tabs.push(ghost("Clear", Msg::ClearVolumes2D));
            }
        } else if !one {
            tabs = tabs
                .push(sub(format!(
                    "{}{} picked at ≥ {}%",
                    d.cross.len(),
                    if d.cross.len() == 500 { " (limit)" } else { "" },
                    d.pick_percent
                )))
                .push(hint(
                    tool(
                        Icon::Minus,
                        "",
                        Msg::PickLevel(d.pick_percent.saturating_sub(1).max(1)),
                        false,
                    ),
                    "Lower pick threshold (% of absolute maximum)",
                ))
                .push(hint(
                    tool(
                        Icon::Plus,
                        "",
                        Msg::PickLevel((d.pick_percent + 1).min(100)),
                        false,
                    ),
                    "Raise pick threshold (% of absolute maximum)",
                ))
                .push(auto_icon(
                    Msg::PickLevel(2),
                    d.pick_percent == 2,
                    "Auto · restore the 2% cross-peak threshold",
                ));
        } else if !self.sheet_hidden
            && self.sheet == Simulation
            && d.spectrum.axes[0].nucleus == "1H"
        {
            if d.mixture.is_none() {
                tabs = tabs.push(hint(
                    ghost("Open model…", Msg::PickModel),
                    "Load a structure with starting shifts and couplings from JSON.",
                ));
            }
            tabs = tabs.push(hint(
                ghost(
                    if d.mixture.is_some() {
                        "Change library…"
                    } else {
                        "Fit mixture…"
                    },
                    Msg::PickReferenceFile,
                ),
                "Choose a JSON spin library to fit multiple references simultaneously.",
            ));
            if d.mixture.is_some() {
                tabs = tabs.push(ghost("Close mixture", Msg::ClearMixture));
            } else if self.spin_library.is_some() {
                tabs = tabs.push(primary("Fit last library", Msg::RefitMixture));
            } else if self.simulation.model.is_some() && w > 980. {
                tabs = tabs.push(sub(if fitted.is_some() {
                    "Pending model · last fit still shown"
                } else {
                    "Starting model"
                }));
            }
        } else if !self.sheet_hidden && w > if fitted.is_some() { 880. } else { 780. } {
            if matches!(self.sheet, Peaks | Signals)
                && let Some(note) = d.picks.missing_notice()
            {
                tabs = tabs.push(hint(sub(if w < 990. {note.split(" · ").next().unwrap().to_owned()} else {note.clone()}).color(WARN),format!("{note}. Signals and integrals may be incomplete. Reset to auto in Peaks to restore the original list.")));
            } else {
                tabs = tabs.push(sub(match self.sheet {
                    Signals if d.adjusted_signals => "Edited area bounds".into(),
                    Signals | Peaks => format!(
                        "{} {} · {}",
                        d.peaks.len(),
                        if d.peaks.len() == 1 { "line" } else { "lines" },
                        if d.picks.edited() {
                            "edited"
                        } else {
                            "automatic"
                        }
                    ),
                    Ripples => "Possible truncation · trace unchanged".into(),
                    Assignments
                        if fitted.is_some_and(|a| {
                            a.fit
                                .group_widths
                                .as_ref()
                                .is_some_and(|g| g.limited.contains(&true))
                        }) =>
                    {
                        "* Width limit · residual ±20 Hz".into()
                    }
                    Assignments if fitted.is_some() => "Local residual · ±20 Hz".into(),
                    Assignments => "Select a site to locate its prediction".into(),
                    Residual => "Height relative to measured maximum".into(),
                    Simulation if self.simulation.model.is_some() => {
                        "Pending model · last fit still shown".into()
                    }
                    Simulation if fitted.is_some_and(|a| a.fit.clustered) => {
                        "Cluster approximation · last fit".into()
                    }
                    Simulation if fitted.is_some() => "Quantum fit · last result".into(),
                    Simulation if model.is_some() => "Quantum fit · starting estimates".into(),
                    Couplings => "Single site · visible range".into(),
                    Simulation => String::new(),
                    Integrals if d.regions.is_empty() => {
                        "Drag across a signal to measure it".into()
                    }
                    Integrals if !d.custom_ranges && d.adjusted_signals => {
                        "Edited · linked to Signals".into()
                    }
                    Integrals if !d.custom_ranges => "Linked to Signals".into(),
                    Integrals if d.groups.is_empty() => "Custom ranges".into(),
                    Integrals => "Custom · Signals unchanged".into(),
                }));
            }
        }
        if one {
            let qnmr_on = self.tab == Tab::Qnmr && !self.closed;
            let qnmr_ready = d.qnmr.std_ppm.is_some() && !d.qnmr.analyte_signals.is_empty();
            tabs = tabs.push(hint(
                button(
                    txt(
                        if qnmr_ready { "qNMR · active" } else { "qNMR" },
                        12.,
                        if qnmr_on || qnmr_ready { TEAL } else { BLUE },
                    )
                    .font(MED),
                )
                .padding([4, 8])
                .style(flat(qnmr_on))
                .on_press(Msg::Tab(Tab::Qnmr)),
                "Quantitative NMR purity (% w/w), molar ratio, reaction yield & relaxation guard",
            ));
        }
        tabs = tabs.push(hint(
            tool(
                if self.sheet_hidden {
                    Icon::Up
                } else {
                    Icon::Down
                },
                "",
                Msg::Collapse,
                false,
            ),
            "Toggle results table",
        ));
        let mut sheet = column![container(tabs).padding([0, 11]).width(Fill)];
        if self.sheet_hidden {
            return sheet.into();
        }
        let sheet_height = table_height(height);
        if peak_list {
            let mut controls = row![tool(
                Icon::Peak,
                if self.tool == Tool::Pick {
                    "Picking"
                } else {
                    "Pick peaks"
                },
                Msg::PeakPicking,
                self.tool == Tool::Pick
            ),]
            .align_y(Center)
            .spacing(5)
            .padding([0, 12]);
            if d.picks.edited() {
                controls = controls.push(hint(
                    tool(Icon::Auto, "Reset to auto", Msg::AutoPeaks, false),
                    "Replace manual picks and signal ranges. Undo restores edits.",
                ));
            }
            if w > 610. {
                let instruction = if d.picks.total > 500 {
                    format!("Auto limit · 500 of {} peaks", d.picks.total)
                } else if self.tool == Tool::Pick {
                    "Click a line or drag above (+) or below (−) zero".into()
                } else {
                    format!(
                        "Auto · ≥6σ and ≥0.1% · cutoff {:.3}% of max",
                        d.picks.percent * d.picks.threshold
                    )
                };
                controls = controls.push(sub(instruction));
            }
            if !d.peaks.is_empty() {
                controls = controls.push(gap()).push(hint(
                    ghost("Clear peaks", Msg::ClearPeaks),
                    "Clear peaks and grouped signals. Retain integrals and fits.",
                ));
            }
            sheet = sheet.push(controls);
        }
        let mut rows: Vec<El> = Vec::new();
        let mut head: Vec<&str>;
        let mut waveform = one;
        let mut pinned = false;
        let right_from = 1;
        // The plot can select a fitted position or an individual line.
        // Keep the original coordinate for Peaks and the inspector.
        let focus = if self.sheet == Signals && !d.groups.is_empty() {
            self.focus().and_then(|p| d.group(p)).map(|g| g.ppm)
        } else {
            self.focus()
        };
        let mut record =
            |p: f64, id: Option<u64>, content: Row<'a, Msg>, lock: Option<(usize, bool)>| {
                let msg = if self.sheet == Residual {
                    Msg::Inspect(p)
                } else if lock.is_some() {
                    Msg::Plot(plot::Action::Select(p))
                } else {
                    id.map_or(Msg::Plot(plot::Action::Select(p)), Msg::Atom)
                };
                let active = if let Some((index, _)) = lock {
                    self.focus().and_then(|p| d.spin_at(p)) == Some(index)
                } else if let Some(id) = id {
                    self.focused_atom() == Some(id)
                } else {
                    focus.is_some_and(|x| (p - x).abs() < 0.0005)
                };
                let body = button(content.align_y(Center).spacing(14).height(28))
                    .style(flat(active))
                    .padding([1, 10])
                    .width(Fill)
                    .on_press(msg);
                let mut controls = row![body].align_y(Center);
                if let Some((i, locked)) = lock {
                    controls = controls.push(hint(
                        tool(
                            if locked { Icon::Lock } else { Icon::Unlock },
                            "",
                            Msg::Pin(i),
                            locked,
                        ),
                        if locked {
                            "Unlock chemical shift"
                        } else {
                            "Lock chemical shift during refinement"
                        },
                    ))
                }
                if self.sheet == Signals && !d.groups.is_empty() {
                    let active = Some(p) == d.area_group().map(|g| g.ppm);
                    if d.group(p).is_some_and(|g| g.area > 0.) {
                        controls = controls.push(hint(
                            tool(Icon::Target, "", Msg::Normalize(p), active),
                            if d.area_reference == Some(p) {
                                "Reset to automatic reference"
                            } else {
                                "Use as integration reference"
                            },
                        ))
                    } else {
                        controls = controls.push(Space::new().width(32))
                    }
                }
                if peak_list {
                    controls = controls.push(hint(
                        tool(Icon::Remove, "", Msg::DeletePeak(p), false),
                        "Remove this peak",
                    ));
                }
                if self.sheet == Integrals
                    && let Some(i) = d.region_at(p)
                {
                    controls = controls
                        .push(hint(
                            tool(
                                Icon::Target,
                                "",
                                Msg::RegionReference(i),
                                Some(i) == d.region_reference,
                            ),
                            "Set this region as the area reference",
                        ))
                        .push(hint(
                            tool(Icon::Remove, "", Msg::RemoveRegion(i), false),
                            "Remove this integral",
                        ));
                }
                controls = controls.push(hint(
                    tool(Icon::Focus, "", Msg::Inspect(p), false),
                    if self.sheet == Integrals {
                        "Zoom to integral"
                    } else {
                        "Zoom to signal"
                    },
                ));
                rows.push(
                    mouse_area(controls)
                        .on_enter(Msg::Hover(Some(p), id))
                        .on_exit(Msg::Hover(None, None))
                        .into(),
                );
            };
        if !one && self.sheet == Integrals {
            head = vec![
                "Box",
                "F2 range (ppm)",
                "F1 range (ppm)",
                "Volume",
                "Relative",
            ];
            let scale = d.volume_scale();
            if d.volumes_2d.is_empty() {
                rows.push(
                    container(sub(
                        "Drag a box on the 2D plane (Volume tool · I) or click Auto-box picks to integrate cross-peak volumes.",
                    ))
                    .padding([12, 10])
                    .width(Fill)
                    .into(),
                );
            }
            for (index, b) in d.volumes_2d.iter().enumerate() {
                let (cx, cy) = b.center();
                let active = self.selected_volume_2d == Some(index);
                let manual_lbl = d.format_manual_atoms(cx, Some(cy), self.molecule.as_ref());
                let box_name = if let Some(m) = manual_lbl {
                    format!("#{} · {m}", index + 1)
                } else if let Some(id) = self.linked_site(d, cx, Some(cy)) {
                    format!("#{} · {}", index + 1, self.site_name(id))
                } else {
                    format!("Box #{}", index + 1)
                };
                let rel_cell: El<'_> = match scale {
                    Some(sc) => {
                        let txt_v = crate::work::area_number(b.volume * sc, 2);
                        if b.caution() {
                            let tip = match (b.mixed_sign, b.border_sensitive) {
                                (true, true) => {
                                    "Mixed positive/negative signals and perimeter intensity shift (>15%) inside box. Resize or split the box."
                                }
                                (true, false) => {
                                    "Mixed positive and negative signals inside box partially cancel. Resize or split the box."
                                }
                                _ => {
                                    "Perimeter intensity shifts this volume by >15% or flips its sign. Resize or re-draw the box."
                                }
                            };
                            hint(
                                num(format!("≈{txt_v}"))
                                    .width(Fill)
                                    .align_x(Right)
                                    .color(WARN),
                                tip,
                            )
                        } else {
                            num(txt_v)
                                .width(Fill)
                                .align_x(Right)
                                .color(if b.volume < 0. { RED } else { TEAL })
                                .into()
                        }
                    }
                    None => cell("—"),
                };
                let content = row![
                    label(&box_name),
                    cell(format!("{:.3}–{:.3}", b.x_ppm[0], b.x_ppm[1])),
                    cell(format!("{:.2}–{:.2}", b.y_ppm[0], b.y_ppm[1])),
                    cell(format!("{:.2e}", b.volume)),
                    rel_cell,
                ]
                .spacing(14);
                let body = button(content)
                    .height(30)
                    .padding([7, 10])
                    .width(Fill)
                    .style(flat(active))
                    .on_press(Msg::SelectVolume2D(index));
                rows.push(
                    row![
                        body,
                        hint(
                            tool(
                                Icon::Target,
                                "",
                                Msg::VolumeReference2D(index),
                                d.volume_reference == Some(index),
                            ),
                            "Use this box as the 2D volume reference",
                        ),
                        hint(
                            tool(Icon::Focus, "", Msg::FocusPair(cx, cy), false),
                            "Zoom to volume box",
                        ),
                        hint(
                            tool(Icon::Remove, "", Msg::RemoveVolume2D(index), false),
                            "Remove this 2D volume box",
                        ),
                    ]
                    .align_y(Center)
                    .into(),
                );
            }
        } else if !one {
            let signed = d.raw.processed || d.settings.signed_2d;
            head = vec!["Observation", "F2 (ppm)", "F1 (ppm)", "Height (%)"];
            if signed {
                head.push("Opposite (%)");
                head[3] = "Apex (%)";
            }

            let max = d.cross.first().map_or(1., |c| c.height.abs());
            for (index, c) in d.cross.iter().enumerate() {
                if index == d.secondary_start {
                    rows.push(
                        container(sub(format!(
                            "{} other picks · possible sidelobes or split reference",
                            d.cross.len() - index
                        )))
                        .padding([6, 10])
                        .width(Fill)
                        .style(surface(PANEL))
                        .into(),
                    );
                }
                let (x, y) = (c.x_ppm, c.y_ppm);
                let active = self.selected == Some(x) && self.indirect_selected == Some(y);
                let manual_text = d.format_manual_atoms(x, Some(y), self.molecule.as_ref());
                let is_manual = manual_text.is_some();
                let note = if let Some(m) = manual_text {
                    format!("{m} · manual")
                } else if let Some((parent, _)) = d.stronger_neighbor(x, y) {
                    if (parent.x_ppm - x).abs() <= d.spectrum.axes[0].step_ppm() {
                        "F1 sidelobe?".into()
                    } else {
                        "F2 sidelobe?".into()
                    }
                } else if let Some(id) = self.linked_site(d, x, Some(y)) {
                    format!("{} · near ¹H fit", self.site_name(id))
                } else if d.origin(x) == "Possible CHCl₃"
                    && d.spectrum.axes[1].nucleus == "13C"
                    && (y - 77.16).abs() < 0.9
                {
                    "Possible CHCl₃".to_owned()
                } else if d.hsqc()
                    && d.spectrum.solvent.eq_ignore_ascii_case("CDCl3")
                    && x.abs() < 0.05
                    && y.abs() < 0.5
                {
                    if d.cross
                        .iter()
                        .find(|p| p.x_ppm.abs() < 0.05 && p.y_ppm.abs() < 0.5)
                        .is_some_and(|p| p.x_ppm == x && p.y_ppm == y)
                    {
                        "Possible TMS".into()
                    } else {
                        "Near origin".into()
                    }
                } else if let Some(r) = self.nearby_residual(d, x) {
                    format!("Residual · {r:.3} ¹H")
                } else if c.height.abs() < 0.1 * max {
                    "Weak".to_owned()
                } else {
                    "Cross-peak".to_owned()
                };
                let obs_cell: El<'_> = if is_manual {
                    txt(note, 13., TEAL).font(MED).width(Fill).into()
                } else {
                    label(&note)
                };
                let mut content = row![obs_cell, cell(shift(x)), cell(shift(y))].spacing(14);
                if signed {
                    let (low, high) = plot::extrema(&d.spectrum, x, y);
                    let opposite = if c.height < 0. { high } else { low };
                    content = content
                        .push(
                            num(format!("{:+.1}", 100. * c.height / max))
                                .width(Fill)
                                .align_x(Right)
                                .color(if c.height < 0. { RED } else { BLUE }),
                        )
                        .push(cell(if opposite.abs() / max < 0.0005 {
                            "–".into()
                        } else {
                            format!("{:+.1}", opposite * 100. / max)
                        }));
                } else {
                    content = content.push(cell(format!("{:.1}", 100. * c.height.abs() / max)))
                }
                let body = button(content)
                    .height(30)
                    .padding([7, 10])
                    .width(Fill)
                    .style(flat(active))
                    .on_press(Msg::Plot(plot::Action::CrossPeak(x, y)));
                rows.push(
                    row![
                        body,
                        hint(
                            tool(Icon::Focus, "", Msg::FocusPair(x, y), false),
                            "Zoom to correlation"
                        )
                    ]
                    .align_y(Center)
                    .into(),
                )
            }
        } else {
            match self.sheet {
                Ripples => {
                    waveform = false;
                    head = vec!["Line (ppm)", "Height (%)", "Parent (ppm)", "Mismatch (%)"];
                    let p = &d.picks;
                    let n = Picks::PAGE_SIZE;
                    let start = n * p.page;
                    let count = p.ripples.len();
                    let spacing = p.ripples.first().map_or(0., |r| r.spacing_hz);
                    let mut info = row![hint(sub(format!("FID ripple spacing {spacing:.2} Hz · Keep restores a peak")), "A real line can overlap a ripple. Mismatch measures the unexplained complex amplitude relative to the modeled ripple."),gap()].spacing(4).align_y(Center);
                    if count > n {
                        if p.page > 0 {
                            info = info.push(ghost("Previous", Msg::RipplePage(p.page - 1)));
                        }
                        info = info.push(sub(format!(
                            "{}–{} of {}",
                            start + 1,
                            (start + n).min(count),
                            count
                        )));
                        if start + n < count {
                            info = info.push(ghost("Next", Msg::RipplePage(p.page + 1)));
                        }
                    }
                    sheet = sheet.push(container(info).padding([2, 19]));
                    for (i, r) in p.ripples.iter().enumerate().skip(start).take(n) {
                        let x = r.peak.ppm;
                        let kept = p.kept(r.peak);
                        let body = button(
                            row![
                                label(&format!("{x:.5}")),
                                cell(format!(
                                    "{:+.3}",
                                    d.spectrum.data[r.peak.index].re * p.percent
                                )),
                                cell(format!("{:.5}", r.parent)),
                                cell(format!("{:.1}", 100. * r.residual_fraction)),
                            ]
                            .spacing(14)
                            .align_y(Center),
                        )
                        .padding([6, 10])
                        .style(flat(self.selected == Some(x)))
                        .width(Fill)
                        .on_press(Msg::Inspect(x));
                        rows.push(
                            row![
                                body,
                                hint(
                                    button(txt(if kept { "Kept" } else { "Keep" }, 13., BLUE))
                                        .style(flat(kept))
                                        .padding([6, 10])
                                        .width(64.)
                                        .on_press(Msg::KeepRipple(i)),
                                    if kept {
                                        "Return this line to ripple review"
                                    } else {
                                        "Include this line in Peaks and regroup Signals"
                                    }
                                )
                            ]
                            .align_y(Center)
                            .into(),
                        );
                    }
                }
                Couplings => {
                    return sheet
                        .push(self.coupled_view(d, w))
                        .height(sheet_height)
                        .width(Fill)
                        .into();
                }
                Simulation => {
                    return sheet
                        .push(self.simulation_view(d, prediction, w))
                        .height(sheet_height)
                        .width(Fill)
                        .into();
                }
                Signals if proton => {
                    let reference = d.area_group();
                    if let Some(g) = reference {
                        let automatic = d.area_reference.is_none() && !d.area_calibrated();
                        let mut controls = row![
                            hint(
                                sub(format!("{} · {} ppm", if automatic { "Auto ref" } else if matches!(d.area_basis, AreaBasis::Model(_)) { "Model ref" } else { "Ref" }, shift(g.ppm))).width(155),
                                "Set a known H count for this signal. Use a target in the table to choose another signal.",
                            )
                        ].align_y(Center).spacing(4).padding([1, 16]);
                        for n in [1, 2, 3, 4, 6, 9] {
                            let selected = d.area_calibrated() && d.area_units == n;
                            controls = controls.push(
                                button(txt(format!("{n} H"), 13., BLUE).font(MED))
                                    .padding([5, 7])
                                    .style(flat(selected))
                                    .on_press(Msg::AreaUnits(n)),
                            );
                        }
                        if d.area_calibrated() {
                            controls = controls
                                .push(tool(
                                    Icon::Minus,
                                    "",
                                    Msg::AreaUnits(d.area_units.saturating_sub(1)),
                                    false,
                                ))
                                .push(num(format!("{} H", d.area_units)))
                                .push(tool(
                                    Icon::Plus,
                                    "",
                                    Msg::AreaUnits(d.area_units.saturating_add(1)),
                                    false,
                                ));
                        }
                        controls = controls.push(auto_icon(
                            Msg::AutoArea,
                            automatic,
                            "Auto · choose a reference automatically and return to area ratios",
                        ));
                        if w > 795. {
                            controls = controls.push(gap());
                            if let Some((value, count)) = d.matched_h() {
                                controls = controls.push(hint(sub(format!("Excl. ref · {value:.2} / {count} H")),
                                    "Supported model windows excluding the calibration signal. An asterisk marks a difference above 15%."));
                            } else if !d.area_calibrated() {
                                controls=match d.suggested_count(){
                                    Ok(n)=>controls.push(ghost(format!("Use model count · {n} H"),Msg::UseModelCount)),
                                    Err(why) if d.analysis.is_some()=>controls.push(hint(sub(why).color(WARN),
                                    "Use model count requires one isolated, supported site with a local residual of at most 15%. You can always set a known count manually.")),
                                    Err(_)=>controls.push(sub("Set a known H count for this signal")),
                                };
                            }
                        }
                        sheet = sheet.push(controls);
                        if let Some(missing) = d.picks.omission(g.interval_ppm) {
                            sheet = sheet.push(
                                container(
                                    sub(format!(
                                        "Reference pattern incomplete. {}",
                                        missing.note()
                                    ))
                                    .color(WARN),
                                )
                                .padding([4, 20]),
                            );
                        } else if g.additional_lines > 0 {
                            sheet=sheet.push(container(txt(format!("Reference at {:.3} ppm includes {} extra line(s). Check overlap or choose another target.",g.ppm,g.additional_lines),12.,WARN)).padding([4,20]));
                        }
                    } else if !d.groups.is_empty() {
                        sheet = sheet.push(container(sub("No automatic reference · choose a reliable signal with its target icon").color(WARN)).padding([5,16]));
                    }
                    waveform = w > 600.;
                    head = vec!["Pattern", "Center (ppm)", "J (Hz)", d.area_label()];
                    if fitted.is_some() {
                        head.push("Model H");
                    }
                    for g in &d.groups {
                        let p = g.ppm;
                        let reading = d.area_reading(g, reference);
                        let missing = d.picks.omission(g.interval_ppm);
                        let ov = d.multiplet_override(p);
                        let code = d.display_multiplet_code(g);
                        let user_tag = d.signal_tag(p);
                        let manual_text = d.format_manual_atoms(p, None, self.molecule.as_ref());
                        let satellite;
                        let edited_label;
                        let note = if let Some(tag) = user_tag {
                            tag.label()
                        } else {
                            match reading.origin {
                                "Unexplained" if d.satellite_for(p).is_some() => {
                                    satellite = format!("{code} · ¹³C satellite?");
                                    &satellite
                                }
                                "Unexplained" if ov.is_some() => {
                                    edited_label = format!("{} · edited", inspector::pattern(code));
                                    &edited_label
                                }
                                "Unexplained" => inspector::pattern(code),
                                s => s,
                            }
                        };
                        let weak = d.picks.below_cutoff(g.interval_ppm);
                        let mut content = row![];
                        if waveform {
                            content = content.push(mini(d, p, self.sheet));
                        }
                        content = content
                            .push(if let Some(tag) = user_tag {
                                hint(
                                    txt(tag.label(), 13., WARN).width(Fill),
                                    "Tagged non-analyte signal · excluded from automatic H-count reference.",
                                )
                            } else if let Some(m) = manual_text {
                                hint(
                                    txt(format!("{m} · {note}"), 13., TEAL).font(MED).width(Fill),
                                    format!("User-assigned to {m}"),
                                )
                            } else if let Some(missing) = missing {
                                let text = if ov.is_some() {
                                    format!("{note} · incomplete")
                                } else {
                                    "Incomplete".into()
                                };
                                hint(txt(text, 13., WARN).width(Fill), missing.note())
                            } else if g.additional_lines > 0 {
                                let suffix = if weak {" · weak"} else {""};
                                hint(txt(format!("{note} +{} extra{suffix}",g.additional_lines),13.,WARN).width(Fill),
                                 "Additional lines outside the main pattern. Check overlap before using the spacing or area.")
                            } else if weak {
                                hint(txt(format!("{note} · weak"),13.,WARN).width(Fill), "Weak or unresolved after smoothing. Check noise, baseline and nearby tails.")
                            } else {
                                label(note)
                            })
                            .push(cell(shift(p)))
                            .push(cell(
                                if ov.is_some_and(|o| !o.j_hz.is_empty() || o.label.is_some()) {
                                    d.display_j_text(g, 2).unwrap_or_else(|| "–".into())
                                } else {
                                    g.j_hz
                                        .filter(|_| missing.is_none())
                                        .map_or_else(|| "–".into(), |j| format!("{j:.2}"))
                                },
                            ))
                            .push(area_cell(reading.value, 2, d.signal_issue(g)));
                        if fitted.is_some() {
                            let count = reading
                                .model_h
                                .map_or_else(|| "—".into(), |n| n.to_string());
                            let count = if reading.combined {
                                format!("{count} total")
                            } else {
                                count
                            };
                            content = content.push(if reading.discrepancy {
                            let tip = reading.expected_ratio.map_or_else(
                                || "Relative H differs from model H by over 15%. Check the reference, overlap or relaxation.".into(),
                                |ratio| format!("Model area ratio {ratio:.2}. Difference above 15%. Check the reference, overlap or relaxation.")
                            );
                            hint(num(format!("{count} *")).width(Fill).align_x(Right).color(WARN), tip)
                        } else if reading.combined {
                            hint(cell(count), "Combined window. Several fitted sites contribute to this area.")
                        } else {
                            cell(count)
                        });
                        }
                        record(p, None, content, None);
                    }
                }
                Signals | Peaks
                    if self.tool != Tool::Pick && d.spectrum.axes[0].nucleus == "13C" =>
                {
                    let edit_sources = self.carbon_edit_sources(self.active);
                    let polarity_warnings =
                        Workspace::carbon_polarity_warnings_from_sources(&edit_sources);
                    let show_types = !edit_sources.is_empty() || !d.carbon_types.is_empty();
                    if show_types {
                        let mut bar = row![].spacing(6).align_y(Center);
                        if !edit_sources.is_empty() {
                            let names = edit_sources
                                .iter()
                                .map(|(_, s)| {
                                    if s.inverted {
                                        format!("{} (±180°)", s.kind.label())
                                    } else {
                                        s.kind.label().to_owned()
                                    }
                                })
                                .collect::<Vec<_>>()
                                .join(" · ");
                            bar = bar.push(sub(format!("Multiplicity · {names}")));
                        } else {
                            bar = bar.push(sub("Multiplicity · manual overrides"));
                        }
                        for &(src_idx, ref src) in &edit_sources {
                            if src.kind.is_signed_edited() {
                                let warn = polarity_warnings
                                    .iter()
                                    .find(|(idx, _)| *idx == src_idx)
                                    .map(|(_, m)| m.as_str());
                                let (label_txt, color, tip) = if let Some(w_msg) = warn {
                                    (
                                        format!(
                                            "Verify {} polarity · Invert ±180°",
                                            src.kind.label()
                                        ),
                                        WARN,
                                        w_msg.to_owned(),
                                    )
                                } else if src.inverted {
                                    (
                                        format!("{} inverted ±180°", src.kind.label()),
                                        WARN,
                                        "Flip ±180° sign convention back to standard".to_owned(),
                                    )
                                } else {
                                    (
                                        format!("Invert {}", src.kind.label()),
                                        BLUE,
                                        "Flip ±180° sign convention for this edited spectrum"
                                            .to_owned(),
                                    )
                                };
                                bar = bar.push(hint(
                                    button(txt(label_txt, 11.5, color).font(MED))
                                        .padding([3, 7])
                                        .style(flat(src.inverted || warn.is_some()))
                                        .on_press(Msg::ToggleEditPolarity(src_idx)),
                                    tip,
                                ));
                            }
                        }
                        sheet = sheet.push(container(bar.wrap()).padding([2, 16]).width(Fill));
                    }
                    head = if show_types {
                        vec!["Observation", "Type", "Shift (ppm)", "Height (%)"]
                    } else {
                        vec!["Observation", "Shift (ppm)", "Height (%)"]
                    };

                    let solvent = d.carbon_solvent();
                    for &p in &d.peaks {
                        let manual_text = d.format_manual_atoms(p, None, self.molecule.as_ref());
                        let is_manual = manual_text.is_some();
                        let note = if let Some(tag) = d.signal_tag(p) {
                            tag.label().to_string()
                        } else if let Some(m) = manual_text {
                            format!("{m} · manual")
                        } else if d.weak_flank_parent(p).is_some() {
                            "Weak flank pair".into()
                        } else if d.origin(p) == "Possible CDCl₃" {
                            if solvent.is_some_and(|c| c != p) {
                                continue;
                            }
                            "CDCl₃ triplet?".to_string()
                        } else if let Some(id) = self.linked_site(d, p, None) {
                            format!(
                                "{} · {}",
                                self.site_name(id),
                                if d.analysis.is_some() {
                                    "fit"
                                } else {
                                    "via HSQC"
                                }
                            )
                        } else if let Some((i, c)) = self.correlation(d, p) {
                            if d.shared_carbon_window(c.y_ppm, &self.docs[i]) {
                                if let Some(site) =
                                    self.linked_site(&self.docs[i], c.x_ppm, Some(c.y_ppm))
                                {
                                    format!("Shared HSQC · {}?", self.site_name(site))
                                } else {
                                    format!("Shared HSQC · {:.3}", c.x_ppm)
                                }
                            } else {
                                format!("HSQC · {:.3} ¹H", c.x_ppm)
                            }
                        } else {
                            "Unassigned".to_string()
                        };
                        let obs: El<'_> = if is_manual {
                            txt(note, 13., TEAL).font(MED).width(Fill).into()
                        } else {
                            label(&note)
                        };
                        let mut content = row![mini(d, p, self.sheet), obs];
                        if show_types {
                            let type_cell: El<'_> = if let Some(t) =
                                self.carbon_typing_from_sources(self.active, p, &edit_sources)
                            {
                                let color = if t.kind.is_unambiguous() { TEAL } else { WARN };
                                let mut tip = t.evidence.join(" · ");
                                if let Some(c) = &t.caution {
                                    if !tip.is_empty() {
                                        tip.push('\n');
                                    }
                                    tip.push_str(c);
                                }
                                let mut badge =
                                    txt(t.kind.code(), 12.5, color).width(Fill).align_x(Right);
                                if t.kind.is_unambiguous() {
                                    badge = badge.font(MED);
                                }
                                if tip.is_empty() {
                                    badge.into()
                                } else {
                                    hint(badge, tip)
                                }
                            } else {
                                cell("—")
                            };
                            content = content.push(type_cell);
                        }
                        content = content
                            .push(cell(shift(p)))
                            .push(cell(format!("{:.1}", d.carbon_height(p))));
                        record(p, None, content, None);
                    }
                }
                Residual => {
                    if let Some(note) = self.component_hint(d) {
                        sheet = sheet.push(container(txt(note, 12., WARN)).padding([4, 20]));
                    }
                    head = vec!["Source", "Position (ppm)", "HSQC · ¹³C (ppm)", "Height (%)"];

                    let max = d
                        .spectrum
                        .data
                        .iter()
                        .map(|v| v.re.abs())
                        .fold(f64::MIN_POSITIVE, f64::max);
                    let mut other = false;
                    let mut near_start = None;
                    for (n, (p, value)) in d.residual_peaks().into_iter().enumerate() {
                        let source = d.origin(p);
                        if source == "Unexplained"
                            && d.near_fit(p).is_some()
                            && near_start.is_none()
                        {
                            near_start = Some(n)
                        }
                        let boundary = source != "Unexplained" && !other;
                        other |= boundary;
                        let link = if source == "Unexplained" {
                            self.correlation(d, p)
                                .map_or_else(|| "–".into(), |(_, c)| shift(c.y_ppm))
                        } else {
                            "–".into()
                        };
                        record(
                            p,
                            None,
                            row![
                                mini(d, p, self.sheet),
                                label(&if source != "Unexplained" {
                                    source.into()
                                } else if let Some(id) = d.near_fit(p) {
                                    format!("Near {} fit", self.site_name(id))
                                } else {
                                    "Unassigned line".to_string()
                                }),
                                cell(shift(p)),
                                cell(link),
                                cell(format!("{:.2}", 100. * value / max))
                            ],
                            None,
                        );
                    }
                    if other {
                        let i = d
                            .residual_peaks()
                            .iter()
                            .take_while(|(p, _)| d.origin(*p) == "Unexplained")
                            .count();
                        rows.insert(
                            i,
                            container(sub(
                                "Possible solvent and reference · retained in the residual",
                            ))
                            .padding([6, 10])
                            .width(Fill)
                            .style(surface(PANEL))
                            .into(),
                        );
                    }
                    if let Some(i) = near_start {
                        rows.insert(
                            i,
                            container(sub(
                                "Near fitted sites (±22 Hz) · check overlap, phase and line shape",
                            ))
                            .padding([6, 10])
                            .width(Fill)
                            .style(surface(PANEL))
                            .into(),
                        );
                    }
                }
                Signals | Peaks => {
                    head = vec!["Source", "Line (ppm)", "Hz from 0 ppm", "Height (%)"];

                    let axis = &d.spectrum.axes[0];
                    for peak in d.picks.lines() {
                        let p = peak.ppm;
                        let source = if d.picks.below_cutoff([p, p]) {
                            "Manual · weak"
                        } else if d.picks.manual(p) {
                            "Manual"
                        } else if d.satellite_for(p).is_some() {
                            "Auto · ¹³C satellite?"
                        } else {
                            match d.origin(p) {
                                "Unexplained" => "Auto",
                                s => s,
                            }
                        };
                        record(
                            p,
                            None,
                            row![
                                mini(d, p, self.sheet),
                                label(source),
                                cell(d.line_shift(p)),
                                cell(format!("{:.2}", p * axis.frequency_mhz)),
                                cell(format!(
                                    "{:.3}",
                                    d.spectrum.data[peak.index].re * d.picks.percent
                                ))
                            ],
                            None,
                        );
                    }
                }
                Assignments => {
                    let proton = d.spectrum.axes[0].nucleus == "1H";
                    let prior = if fitted.is_some_and(|a| a.local_error.is_some()) {
                        "Start (ppm)"
                    } else {
                        "Pred. (ppm)"
                    };
                    head = vec!["Site", if proton { "nH" } else { "Nuclei" }, prior];

                    pinned = fitted.is_some();
                    let widths = fitted.is_some_and(|a| a.fit.group_widths.is_some());
                    if pinned {
                        head.extend(["Fit (ppm)", "Local residual"]);
                        if widths {
                            head.push("FWHM (Hz)");
                        }
                    }
                    if let Some(a) = model {
                        for i in crate::simulation::site_order(a) {
                            let s = &a.system.spins[i];
                            let id = a.atom_ids[i][0];
                            let spin = fitted.map(|f| &f.fit.system.spins[i]);
                            let p = spin.unwrap_or(s).ppm;
                            let mut content = row![
                                mini(d, p, self.sheet),
                                label(&if proton {
                                    format!("H on {}", crate::simulation::site_label(self, a, i))
                                } else {
                                    self.site_name(id)
                                }),
                                cell(s.nuclei().to_string()),
                                cell(shift(s.ppm))
                            ];
                            if let Some(result) = fitted {
                                let fit = &result.fit;
                                content = content
                                    .push(cell(shift(p)))
                                    .push(cell(d.site_residual(fit, i)));
                                if widths {
                                    content = content.push(cell(if fit.support[i] < 0.4 {
                                        "—".to_string()
                                    } else {
                                        let at_bound =
                                            fit.group_widths.as_ref().is_some_and(|w| w.limited[i]);
                                        format!(
                                            "{:.2}{}",
                                            fit.width_hz(i),
                                            if at_bound { " *" } else { "" }
                                        )
                                    }));
                                }
                            }
                            record(p, Some(id), content, spin.map(|s| (i, s.pinned)));
                        }
                    }
                }
                Integrals => {
                    waveform = false;
                    let proton = d.spectrum.axes[0].nucleus == "1H";
                    let unit = if proton { " H" } else { "" };
                    let mut controls = row![].align_y(Center).spacing(4).padding([0, 12]);
                    if d.regions.is_empty() {
                        controls = controls.push(tool(
                            Icon::Integral,
                            "Drag to integrate",
                            Msg::Integration,
                            self.tool == Tool::Integrate,
                        ));
                    } else if let Some(reference) = d.region_reference {
                        let label = if !d.custom_ranges && w > 915. {
                            format!("Ref {} ppm", shift(d.groups[reference].ppm))
                        } else {
                            format!("Ref #{}", reference + 1)
                        };
                        controls = controls.push(sub(label));
                        for n in [1, 2, 3, 4, 6, 9] {
                            if n > 3 && w < 845. {
                                continue;
                            }
                            controls = controls.push(
                                button(txt(format!("{n}{unit}"), 13., BLUE).font(MED))
                                    .padding([5, 6])
                                    .style(flat(d.integral_units == Some(n)))
                                    .on_press(Msg::Units(n)),
                            );
                        }
                        if let Some(n) = d.integral_units {
                            controls = controls
                                .push(tool(
                                    Icon::Minus,
                                    "",
                                    Msg::Units(n.saturating_sub(1)),
                                    false,
                                ))
                                .push(num(format!("{n}{unit}")))
                                .push(tool(Icon::Plus, "", Msg::Units(n.saturating_add(1)), false))
                                .push(auto_icon(
                                    Msg::Units(0),
                                    false,
                                    "Clear calibration and show area ratios",
                                ));
                        }
                    } else {
                        controls = controls.push(
                            sub("Choose a reference with the target icon to show ratios")
                                .color(WARN),
                        );
                    }
                    controls = controls.push(gap());
                    if d.custom_ranges && !d.regions.is_empty() && !d.groups.is_empty() {
                        let label = if w < 820. {
                            "Apply"
                        } else {
                            "Apply to Signals"
                        };
                        controls=controls.push(match d.matching_ranges() {
                        Ok(_) => hint(tool(Icon::Right, label,Msg::ApplySignalRanges,true),
                            "Copy limits, areas and calibration to Signals. Picked lines and fit stay fixed. Undo restores both lists."),
                        Err(reason) => hint(row![icon(Icon::Right, MUTED,16.),txt(label,13.,MUTED)].align_y(Center).spacing(6).padding([5,8]),reason)
                    });
                    }
                    if !d.regions.is_empty() {
                        controls = controls.push(hint(button(txt(if self.tool == Tool::Split {"Click to split"} else {"Split"},13.,BLUE).font(MED))
                            .padding([5,8]).style(flat(self.tool==Tool::Split)).on_press(Msg::SplitIntegral),
                            "Click inside a region to divide it. Shortcut · Shift-click while integrating."));
                    }
                    if !d.custom_ranges && d.adjusted_signals {
                        controls = controls.push(hint(
                            tool(
                                Icon::Auto,
                                if w > 835. { "Auto ranges" } else { "" },
                                Msg::AutoIntegrals,
                                false,
                            ),
                            "Recalculate signal ranges and clear the H count. Undo restores them.",
                        ));
                    }
                    if !d.groups.is_empty() && d.custom_ranges {
                        controls=controls.push(hint(tool(Icon::Auto, if w>785. {"Reset to Signals"}else{""},Msg::AutoIntegrals,false),
                            "Replace these integrals with the current signal ranges and calibration. Undo restores custom bounds."));
                    }
                    if !d.regions.is_empty() {
                        controls = controls.push(hint(ghost(if d.custom_ranges || w<690. {"Clear"}else{"Start blank"}, Msg::Clear), "Clear only this integral list and draw custom ranges. Undo restores it."));
                    }
                    sheet = sheet.push(controls);
                    if let Some(warning) = d.integral_reference_warning() {
                        sheet = sheet.push(container(sub(warning).color(WARN)).padding([3, 16]));
                    }
                    head = vec![
                        "Region",
                        "From (ppm)",
                        "To (ppm)",
                        "Area (a.u. × ppm)",
                        if d.integral_units.is_none() {
                            "Area ratio"
                        } else if proton {
                            "Relative H"
                        } else {
                            "Relative area"
                        },
                    ];

                    for (i, &(a, b, v)) in d.regions.iter().enumerate() {
                        record(
                            (a + b) * 0.5,
                            None,
                            row![
                                {
                                    let name = if Some(i) == d.region_reference {
                                        format!("{} · ref", i + 1)
                                    } else {
                                        (i + 1).to_string()
                                    };
                                    if d.split_multiplet(i) {
                                        hint(
                                            txt(format!("{name} · partial"), 13., WARN).width(Fill),
                                            "Partial multiplet. A shared cut divides one picked pattern. Review both regions.",
                                        )
                                    } else if let Some(note) = d.region_issue(i) {
                                        let why = if d.region_checks[i]
                                            .is_some_and(|c| c.high_edges.contains(&true))
                                        {
                                            "edge"
                                        } else {
                                            "baseline"
                                        };
                                        hint(
                                            txt(format!("{name} · {why}"), 13., WARN).width(Fill),
                                            note,
                                        )
                                    } else {
                                        label(&name)
                                    }
                                },
                                cell(format!("{a:.4}")),
                                cell(format!("{b:.4}")),
                                cell(format!("{v:.3e}")),
                                area_cell(d.relative_integral(i), 3, d.region_issue(i))
                            ],
                            None,
                        );
                    }
                }
            }
        }
        let mut headers = row![].spacing(14);
        if waveform {
            headers = headers.push(
                sub(if self.sheet == Residual {
                    "Residual"
                } else {
                    "Trace"
                })
                .width(72),
            )
        }
        for (i, key) in head.into_iter().enumerate() {
            headers = headers.push(sub(key).width(Fill).align_x(if i < right_from {
                iced::Left
            } else {
                Right
            }));
        }
        let pad = if self.sheet == Integrals {
            96.
        } else if peak_list
            || self.sheet == Ripples
            || pinned
            || self.sheet == Signals && !d.groups.is_empty()
        {
            64.
        } else {
            32.
        };
        sheet = sheet.push(
            container(headers)
                .padding(Padding::new(5.).left(20.).right(23. + pad))
                .width(Fill)
                .style(surface(PANEL)),
        );
        if rows.is_empty() {
            rows.push(
                container(sub(if self.sheet == Integrals {
                    "Drag across the trace in either direction. Drag an edge to resize. Shift-click inside to split."
                } else {
                    if peak_list {"Choose Pick peaks, then click a line or drag at the minimum height."}else if self.sheet == Signals {"No grouped signals. Pick positive lines or reset to auto on Peaks."}else{"No signals in this list."}
                }))
                .padding(14)
                .into(),
            );
        }
        sheet
            .push(
                scrollable(
                    column(rows)
                        .spacing(1)
                        .padding(Padding::new(3.).left(10.).right(13.)),
                )
                .id("results-list")
                .height(Fill),
            )
            .height(sheet_height)
            .width(Fill)
            .into()
    }
}
