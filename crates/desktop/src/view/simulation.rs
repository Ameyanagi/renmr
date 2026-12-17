use super::*;
use crate::SimulationField::{self, Coupling, Linewidth, Shift};
use iced::widget::column;

fn isolated_lines(d: &Document) -> El<'static> {
    let Some(r) = &d.isolated else {
        return hint(
            ghost("Fit extra lines", Msg::ToggleIsolatedLines),
            "Fit isolated positive peaks left in the residual. Keep the original spin model and assignments.",
        );
    };
    let mut content = column![
        ghost("Hide extra lines", Msg::ToggleIsolatedLines),
        txt(
            format!("{:.2}% combined residual", 100. * r.relative_error),
            13.,
            INK
        )
        .font(MED),
        sub("Unassigned. May include solvent, standards or unresolved multiplets."),
    ]
    .spacing(4);
    for line in &r.lines {
        let text = format!(
            "{:.4} ppm   ·   {:.2} Hz   ·   {:.1}%",
            line.ppm,
            line.linewidth_hz,
            100. * line.relative_error
        );
        let detail = match line.shoulder {
            Some(s) => format!(
                "Local error and main width. Shared asymmetry from {:.4} and {:.4} ppm. The shoulder is not a J measurement.",
                s.anchors_ppm[0], s.anchors_ppm[1]
            ),
            None => {
                "Inspect this peak. Values show its center, width and local residual.".to_owned()
            }
        };
        content = content.push(hint(ghost(text, Msg::Inspect(line.ppm)), detail));
    }
    content.into()
}

impl Workspace {
    pub(super) fn simulation_view<'a>(
        &'a self,
        d: &Document,
        prediction: ModelView<'_>,
        width: f32,
    ) -> El<'a> {
        if let Some(m) = &d.mixture {
            let fit = &m.fit;
            let parameters = match &fit.refinement {
                Some(r) if r.adjusted => "mean shift per reference · fitted internal shifts and J",
                _ => "per reference · fixed internal shifts and J",
            };
            let mut notes = column![
                txt(
                    format!(
                        "Provisional mixture · {:.2}% residual",
                        100. * fit.relative_error
                    ),
                    13.,
                    INK
                )
                .font(MED),
                sub(format!(
                    "±{} ppm {parameters}. Scales are in signal units.",
                    m.max_shift_ppm
                ))
            ]
            .spacing(5);
            if let Some(r) = &fit.refinement {
                notes = notes.push(sub(format!(
                    "Common phase {:+.2}° in the model · fixed fit {:.2}% residual",
                    r.phase_deg,
                    100. * r.rigid_relative_error
                )));
            } else if m.refine_profiles {
                notes = notes.push(sub(
                    "Insufficient evidence for a shared phase. Kept the fixed fit.",
                ));
            }
            if m.refine_profiles || fit.components.iter().filter(|v| v.scale.is_some()).count() >= 2
            {
                notes = notes.push(hint(
                    ghost(if m.refine_profiles { "Refit fixed references" } else { "Test phase and drift" }, Msg::ToggleProfileDrift),
                    "Compare the original library with a common phase and small changes to site shifts and J. Measured data stay unchanged.",
                ));
            }
            if d.proton_absorption() {
                notes = notes.push(isolated_lines(d));
            }
            if let Some(p) = fit.unexplained_ppm {
                notes = notes.push(ghost(
                    format!("Inspect residual at {p:.4} ppm"),
                    Msg::SeeDifference(p),
                ));
            }
            if self.tab != Tab::Mixture || self.closed {
                notes = notes.push(ghost("Review differences…", Msg::Tab(Tab::Mixture)));
            }
            for warning in &fit.warnings {
                notes = notes.push(txt(warning, 12., WARN));
            }
            let mut results = column![row![
                sub("Reference").width(Fill),
                sub("Scale").width(84),
                sub("Δ (ppm)").width(98),
                sub("FWHM (Hz)").width(90)
            ]]
            .spacing(5);
            for (i, (name, c)) in m.names.iter().zip(&fit.components).enumerate() {
                let active = self.component == Some(i);
                let label: El = if c.scale.is_some() {
                    hint(
                        button(
                            row![
                                icon(Icon::Focus, plot::COMPONENT, 13.),
                                txt(name, 13., if active { plot::COMPONENT } else { INK })
                            ]
                            .spacing(7)
                            .align_y(Center),
                        )
                        .style(flat(active))
                        .padding([2, 4])
                        .width(Fill)
                        .on_press(Msg::SeeComponent(i)),
                        "Zoom to this contribution. Select again to hide it.",
                    )
                } else {
                    txt(name, 13., MUTED).width(Fill).into()
                };
                let mut line = row![container(label).width(Fill)].align_y(Center);
                if let Some(scale) = c.scale {
                    let scale_text = if scale == 0. || (0.001..10_000.).contains(&scale) {
                        format!("{scale:.4}")
                    } else {
                        format!("{scale:.3e}")
                    };
                    line = line
                        .push(hint(num(scale_text).width(84), format!("Scale {scale}")))
                        .push(num(format!("{:+.5}", c.shift_ppm)).width(98))
                        .push(num(format!("{:.3}", c.linewidth_hz)).width(90));
                } else {
                    line = line.push(
                        sub(if c.evidence == renmr::spin::Evidence::Ambiguous {
                            "Indistinguishable"
                        } else {
                            "Below threshold"
                        })
                        .width(272),
                    );
                }
                results = results.push(line);
            }
            let body: El = if width > 720. {
                row![
                    results.width(iced::Length::FillPortion(3)),
                    notes.width(iced::Length::FillPortion(2))
                ]
                .spacing(20)
                .into()
            } else {
                column![notes, results].spacing(10).into()
            };
            return scrollable(container(body).padding([10, 18]).width(Fill))
                .height(Fill)
                .into();
        }
        if let Some(p) = &d.provisional {
            let pairs = p
                .groups
                .iter()
                .filter(|g| !g.system.couplings.is_empty())
                .count();
            let mut notes = column![
                txt("Provisional proton groups", 14., INK).font(MED),
                sub(format!("{pairs} coupled · {} singlets · {} unresolved",
                    p.groups.len() - pairs, p.unassigned_ppm.len())),
                txt(format!("{:.2}% full residual", p.relative_error * 100.), 13., INK).font(MED),
                sub("Each row shows a shift and its relative count. Couplings refer to the first signal in each group."),
                sub("Add a drawing to assign atoms."),
                ghost("Add structure…", Msg::Tab(Tab::Edit)),
            ].spacing(5);
            notes = notes.push(isolated_lines(d));
            for warning in &p.warnings {
                notes = notes.push(txt(warning, 12., WARN));
            }
            let mut results = column![].spacing(4);
            if p.groups.is_empty() {
                results = results.push(txt("No unique spin groups found", 13., WARN));
            } else {
                results = results.push(
                    row![
                        sub("Group").width(50),
                        sub("Shift (ppm) · count").width(Fill),
                        sub("|J| (Hz)").width(68),
                        sub("FWHM (Hz)").width(80),
                        sub("Local error").width(78),
                    ]
                    .align_y(Center),
                );
            }
            for (i, g) in p.groups.iter().enumerate() {
                if i > 0 {
                    results = results.push(hair());
                }
                for (k, s) in g.system.spins.iter().enumerate() {
                    let label = if g.system.spins.len() == 1 {
                        format!("{:.4} · s", s.ppm)
                    } else {
                        format!("{:.4} · {}", s.ppm, s.count)
                    };
                    let shift = hint(
                        button(txt(label, 13., BLUE).font(MED))
                            .style(flat(false))
                            .padding([3, 4])
                            .on_press(Msg::Inspect(s.ppm)),
                        "Inspect this signal in the measured spectrum",
                    );
                    let j = g
                        .system
                        .couplings
                        .iter()
                        .find(|j| j.b == k)
                        .map_or_else(|| "—".to_string(), |j| format!("{:.2}", j.hz.abs()));
                    let group = |value| if k == 0 { value } else { String::new() };
                    results = results.push(
                        row![
                            num(group((i + 1).to_string())).width(50),
                            container(shift).width(Fill),
                            num(j).width(68),
                            num(group(format!("{:.2}", g.system.linewidth_hz))).width(80),
                            num(group(format!("{:.1}%", g.relative_error * 100.))).width(78),
                        ]
                        .align_y(Center),
                    );
                }
            }
            if !p.unassigned_ppm.is_empty() {
                results = results
                    .push(hair())
                    .push(sub("Unresolved signals (ppm) · select to inspect"));
                let columns = if width > 820. { 5 } else { 4 };
                for chunk in p.unassigned_ppm.chunks(columns) {
                    let mut line = row![].spacing(4);
                    for &ppm in chunk {
                        line = line.push(ghost(format!("{ppm:.4}"), Msg::Inspect(ppm)));
                    }
                    results = results.push(line);
                }
            }
            let body: El = if width > 820. {
                row![
                    results.width(iced::Length::FillPortion(2)),
                    notes.width(iced::Length::FillPortion(1))
                ]
                .spacing(20)
                .into()
            } else {
                column![notes, results].spacing(10).into()
            };
            return scrollable(container(body).padding([10, 18]).width(Fill))
                .height(Fill)
                .into();
        }
        let model = match prediction {
            Ok(Some(model)) => model,
            Ok(None) => {
                let mut content = row![ghost("Add structure…", Msg::Tab(Tab::Edit))]
                    .spacing(12)
                    .align_y(Center);
                if d.proton_absorption() {
                    content = content.push(
                        primary("Infer spin groups", Msg::Fit)
                            .on_press_maybe(self.busy.is_none().then_some(Msg::Fit)),
                    );
                } else {
                    content = content.push(sub("Add a structure for a single-component fit."));
                }
                return container(content).padding(16).into();
            }
            Err(reason) => return container(txt(reason, 13., WARN)).padding(16).into(),
        };
        let (model, system, fitted) = if let Some(pending) = &self.simulation.model {
            (&pending.prediction, &pending.start, None)
        } else if let Some(a) = d.analysis.as_deref() {
            (model, &a.fit.system, Some(a))
        } else {
            (model, &model.system, None)
        };
        let satellites: Vec<_> = if let Some(pending) = &self.simulation.model {
            pending.satellites.iter().map(|p| (p, None)).collect()
        } else if let Some(a) = fitted {
            a.fit
                .satellites
                .iter()
                .map(|(p, j)| (p, Some(*j)))
                .collect()
        } else {
            Vec::new()
        };
        let site = |index: usize| crate::simulation::site_label(self, model, index);
        let input = |field: SimulationField, initial: f64| {
            let value = self
                .simulation
                .edits
                .get(&field)
                .cloned()
                .unwrap_or_else(|| {
                    if matches!(field, Shift(_)) {
                        format!("{initial:.5}")
                    } else {
                        format!("{initial:.3}")
                    }
                });
            text_input("Value", &value)
                .on_input(move |text| Msg::EditStart(field, text))
                .on_submit(Msg::Fit)
                .font(NUM_FONT)
                .size(12)
                .padding([5, 8])
                .align_x(Right)
                .width(if width >= 780. { 108 } else { 82 })
                .style(|theme, status| {
                    let mut style = text_input::default(theme, status);
                    style.value = INK;
                    style.selection = PALE;
                    let color = match status {
                        text_input::Status::Focused { .. } => BLUE,
                        text_input::Status::Hovered => MUTED,
                        _ => LINE,
                    };
                    style.border = Border::default().rounded(4).width(1).color(color);
                    style
                })
        };
        let heading = |left: &str, right: &str| {
            container(row![sub(left), gap(), sub(right)].align_y(Center))
                .width(Fill)
                .padding([6, 16])
                .style(surface(PANEL))
        };
        if self.simulation.editing {
            let mut split = column![].spacing(4).padding([7, 16]);
            let mut partners = column![].spacing(4).padding([7, 16]);
            let mut available = false;
            for i in crate::simulation::site_order(model) {
                let spin = &system.spins[i];
                if crate::simulation::spin_suffix(model, i) == "a" {
                    let parents: Vec<_> = model
                        .copies(i)
                        .filter_map(|c| c.first().map(|&id| self.site_name(id)))
                        .collect();
                    split=split.push(hint(ghost(format!("Merge {} a/b", parents.join("/")),Msg::JoinSite(i)), "Average both shifts and shared neighbor couplings. Couplings specific to b are removed."));
                    available = true;
                }
                if spin.count == 2 {
                    split = split.push(if spin.pinned {
                        sub(format!("{} · Unlock in Simulation", site(i))).into()
                    } else {
                        El::from(ghost(
                            format!("Split {} into a/b", site(i)),
                            Msg::SplitSite(i),
                        ))
                    });
                    available = true;
                }
                if let Some(a) = self.simulation.partner {
                    if i != a
                        && !system
                            .couplings
                            .iter()
                            .any(|j| (j.a == i && j.b == a) || (j.a == a && j.b == i))
                    {
                        partners = partners.push(ghost(
                            format!("Add {}–{}", site(a), site(i)),
                            Msg::AddCoupling(a, i),
                        ));
                    }
                } else {
                    partners = partners.push(ghost(
                        format!("From {}…", site(i)),
                        Msg::ChoosePartner(Some(i)),
                    ));
                }
            }
            if !available {
                split = split.push(sub("No pooled proton pairs."));
            }
            if self.simulation.partner.is_some() {
                partners = partners.push(ghost("Choose another site", Msg::ChoosePartner(None)));
            }
            if !system.couplings.is_empty() {
                split = split.push(hair()).push(sub("Remove coupling"));
                for (i, j) in system.couplings.iter().enumerate() {
                    split = split.push(ghost(
                        format!("Remove {}–{}", site(j.a), site(j.b)),
                        Msg::RemoveCoupling(i),
                    ));
                }
            }
            let mut options = column![
                row![ghost("Done", Msg::EditModel), ghost("Reset model", Msg::ResetModel)].spacing(6),
                sub("Edit the new starts before fitting. Geminal J starts at −12 Hz. Other new couplings start at 2 Hz."),
                sub("Keep equivalent protons together. Split only to test distinct environments. The a/b labels do not assign stereochemistry.")
            ]
            .padding([7, 16])
            .spacing(6);
            if d.spectrum.axes[0].nucleus == "1H" {
                options = options
                    .push(hair())
                    .push(sub("External ¹³C satellites · local fit"));
                for (i, (pair, _)) in satellites.iter().enumerate() {
                    options = options.push(ghost(
                        format!("Remove pair at {:.5} ppm", pair.parent_ppm),
                        Msg::RemoveSatellite(i),
                    ));
                }
                if let Some(ppm) = self.selected {
                    options = options
                        .push(sub(format!(
                            "Parent at {ppm:.5} ppm. Choose the isolated satellite for calibration."
                        )))
                        .push(
                            row![
                                ghost("Add · higher ppm", Msg::AddSatellite(ppm, 1)),
                                ghost("Add · lower ppm", Msg::AddSatellite(ppm, -1))
                            ]
                            .wrap(),
                        );
                } else {
                    options = options.push(sub(
                        "Select an isolated singlet outside the fit windows to add its satellites.",
                    ));
                }
            }
            return row![
                column![
                    heading("Proton pairs and J", ""),
                    scrollable(split).height(Fill)
                ]
                .width(Fill),
                divider(Fill),
                column![
                    heading("Add coupling", ""),
                    scrollable(partners).height(Fill)
                ]
                .width(Fill),
                divider(Fill),
                column![heading("Edit model", ""), scrollable(options).height(Fill)].width(Fill)
            ]
            .width(Fill)
            .height(Fill)
            .into();
        }
        let parameter = |field: SimulationField, value: f64, locked: bool| {
            let display: El<'_> = if locked {
                let label = match field {
                    Shift(_) => format!("{value:.5}"),
                    _ => format!("{value:.3}"),
                };
                hint(
                    txt(label, 12., BLUE).font(NUM_FONT),
                    format!("Fixed at {value}"),
                )
            } else {
                input(field, value).into()
            };
            row![
                display,
                hint(
                    tool(
                        if locked { Icon::Lock } else { Icon::Unlock },
                        "",
                        Msg::ToggleStartLock(field),
                        locked
                    )
                    .padding([5, 6]),
                    if locked {
                        "Unlock for refinement"
                    } else {
                        "Hold this value fixed during refinement"
                    },
                )
            ]
            .spacing(3)
            .align_y(Center)
        };
        let mut shifts = column![].spacing(5).padding([7, 16]);
        for i in crate::simulation::site_order(model) {
            let spin = &system.spins[i];
            let mut line = row![
                button(txt(site(i), 13., BLUE).font(MED))
                    .padding([3, 2])
                    .style(flat(false))
                    .on_press(if fitted.is_some() || self.simulation.model.is_some() {
                        Msg::Inspect(spin.ppm)
                    } else {
                        Msg::Atom(model.atom_ids[i][0])
                    })
            ]
            .align_y(Center)
            .spacing(6);
            if let Some(a) = fitted {
                line = line.push(
                    sub(format!("{:.4} → {:.4}", a.initial.spins[i].ppm, spin.ppm)).font(NUM_FONT),
                );
            } else if width >= 700. && d.spectrum.axes[0].nucleus == "1H" {
                line = line.push(sub(format!("· {} H", spin.nuclei())));
            }
            shifts = shifts.push(
                line.push(gap())
                    .push(parameter(Shift(i), spin.ppm, spin.pinned)),
            );
        }
        let mut pairs = column![].spacing(5).padding([7, 16]);
        if let Some(renmr::spin::MethyleneReview::Split { .. }) =
            fitted.and_then(|a| a.fit.methylene)
        {
            pairs = pairs.push(sub("CH₂ signs assumed · ²J negative, ³J ≥ 0").color(WARN));
        }
        for (i, j) in system.couplings.iter().enumerate() {
            let mut pair = row![txt(format!("{}–{}", site(j.a), site(j.b)), 13., INK).font(MED)]
                .align_y(Center)
                .spacing(8);
            if let Some(a) = fitted {
                let value =
                    sub(format!("{:.3} → {:.3}", a.initial.couplings[i].hz, j.hz)).font(NUM_FONT);
                pair = if let Some(reason) = d.coupling_caution(i) {
                    let why = a.fit.methylene_alternative.map_or_else(
                        || reason.to_string(),
                        |alt| format!("{reason} · trial |J| {:.3} Hz", alt.magnitude_hz[i]),
                    );
                    pair.push(hint(value.color(WARN), why))
                } else {
                    pair.push(value)
                };
            }
            let locked = fitted.map_or_else(|| j.sigma_hz == 0., |a| a.coupling_locked(i));
            pairs = pairs.push(pair.push(gap()).push(parameter(Coupling(i), j.hz, locked)));
        }
        if system.couplings.is_empty() {
            pairs = pairs.push(sub("No couplings in this model."));
        }
        if !satellites.is_empty() {
            pairs = pairs
                .push(hair())
                .push(sub("External ¹³C satellites · Hz"))
                .push(sub(
                    "Set range to 0 for a fixed J. Offset shifts the pair midpoint.",
                ));
            for (i, (pair, result)) in satellites.iter().enumerate() {
                let side = if pair.isolated_side > 0 {
                    "higher"
                } else {
                    "lower"
                };
                pairs = pairs.push(sub(format!(
                    "{:.5} ppm · {:.2}% ¹³C · {side} ppm side",
                    pair.parent_ppm,
                    100. * pair.abundance
                )));
                let label = result.map_or_else(|| "¹JCH".to_string(), |j| format!("¹JCH → {j:.3}"));
                for (name, field, value) in [
                    (label, SimulationField::SatelliteJ(i), pair.j_hz),
                    (
                        "Range ±".into(),
                        SimulationField::SatelliteRange(i),
                        pair.refine_hz,
                    ),
                    (
                        "Offset".into(),
                        SimulationField::IsotopeShift(i),
                        pair.isotope_shift_hz,
                    ),
                ] {
                    pairs = pairs.push(row![sub(name), gap(), input(field, value)].align_y(Center));
                }
            }
        }
        let note = if let Some(error) = &self.simulation.error {
            txt(error, 12., RED)
        } else if !satellites.is_empty() {
            sub(format!(
                "External ¹³C pairs · {} · settings below J couplings",
                satellites.len()
            ))
        } else if self.simulation.model.is_some() && d.analysis.is_none() {
            sub("Lock the shifts and J values you trust. Refine can move all other values.")
        } else if self.simulation.model.is_some() {
            sub(
                "Lock values to keep them fixed. The plot shows the last completed fit until you refine.",
            )
        } else if d.analysis.is_some() {
            if d.analysis.as_ref().is_some_and(|a| a.local_error.is_some()) {
                sub("Local fit · ±22 Hz. Use Fit near starts to refine again.")
            } else if fitted.is_some_and(|a| a.fit.group_widths.is_some()) {
                sub("Group widths in Assignments. Edit the shared start here.")
            } else {
                sub("Edit the next start. The plot and arrows show the last completed fit.")
            }
        } else {
            sub(
                "Structure estimates. Use Assign shifts on the drawing or lock any shift or J before fitting.",
            )
        };
        let local = self.simulation.prefers_local(d.analysis.as_deref());
        let mut controls = column![
            row![
                sub(fitted.map_or_else(
                    || "FWHM".into(),
                    |a| {
                        let voigt = if a.fit.gaussian_fraction > 0. {
                            format!(" · {:.0}% G", 100. * a.fit.gaussian_fraction)
                        } else {
                            String::new()
                        };
                        if a.fit.group_widths.is_some() {
                            format!("{:.3} → groups{voigt}", a.initial.linewidth_hz)
                        } else {
                            format!(
                                "{:.3} → {:.3}{voigt}",
                                a.initial.linewidth_hz, system.linewidth_hz
                            )
                        }
                    },
                ))
                .font(NUM_FONT),
                gap(),
                input(Linewidth, system.linewidth_hz)
            ]
            .align_y(Center),
            row![
                primary(
                    if local {
                        "Fit near starts"
                    } else if self.simulation.model.is_some() {
                        "Refine"
                    } else if fitted.is_none()
                        && self.simulation.edits.is_empty()
                        && self.simulation.model.is_none()
                    {
                        "Fit & assign"
                    } else {
                        "Fit spectrum"
                    },
                    Msg::Fit
                )
                .padding([7, 10])
                .width(Fill),
                ghost("Reset", Msg::ResetStart)
            ]
            .spacing(8)
            .align_y(Center),
        ];
        if d.spectrum.axes[0].nucleus == "1H" {
            if fitted.is_some() && d.proton_absorption() {
                controls = controls.push(isolated_lines(d));
            }
            if fitted.is_some_and(|a| a.fit.group_widths.is_some() && a.can_replay())
                && self.simulation.edits.is_empty()
            {
                controls=controls.push(hint(ghost("Refit with one width",Msg::FitShared),"Replay the original starts with a shared FWHM. Undo restores the group widths."));
            } else if fitted.is_some_and(|a| !a.has_locks())
                && self.simulation.model.is_none()
                && self.simulation.edits.is_empty()
            {
                controls=controls.push(hint(ghost("Search fragment again",Msg::FindFragment),"Start from the drawing and spectrum only. Excludes isolated sites. Undo restores your fit."));
            }
            if satellites.is_empty() {
                controls = controls.push(row![
                if local {
                    hint(ghost("Fit full trace",Msg::FitFull),"Use the entire spectrum, including signals outside this model.")
                }else{
                    hint(ghost("Fit near starts",Msg::FitNear),"Use ±22 Hz around each starting shift. Keep the starting signs while refining J, shifts and width.")
                },
                ghost("Edit model…", Msg::EditModel)
            ].spacing(3).wrap());
            } else {
                controls = controls.push(ghost("Edit model…", Msg::EditModel));
            }
        }
        let controls = controls.push(note).spacing(8).padding([7, 16]);
        row![
            column![
                heading(
                    if fitted.is_some() {
                        "Site · Start → fit"
                    } else {
                        "Site"
                    },
                    "Shift (ppm)"
                ),
                scrollable(shifts).height(Fill)
            ]
            .width(Fill),
            divider(Fill),
            column![
                heading(
                    if fitted.is_some() {
                        "Pair · Start → fit"
                    } else {
                        "Pair"
                    },
                    "J (Hz)"
                ),
                scrollable(pairs).height(Fill)
            ]
            .width(Fill),
            divider(Fill),
            column![
                heading(
                    if fitted.is_some() {
                        "FWHM · Start → fit"
                    } else {
                        "Linewidth"
                    },
                    "Hz"
                ),
                scrollable(controls).height(Fill)
            ]
            .width(Fill)
        ]
        .height(Fill)
        .width(Fill)
        .into()
    }
}
