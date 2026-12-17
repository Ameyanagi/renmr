use super::sheet::shift;
use super::*;
use iced::widget::column;

fn pair<'a>(key: &str, value: impl Into<String>) -> El<'a> {
    row![sub(key), gap(), num(value)].align_y(Center).into()
}
fn chip<'a>(label: &'a str, msg: Msg, active: bool) -> El<'a> {
    button(txt(label, 12., if active { BLUE } else { MUTED }))
        .padding([3, 7])
        .style(flat(active))
        .on_press(msg)
        .into()
}
pub(super) fn pattern(code: &str) -> &str {
    match code {
        "s" => "Singlet",
        "d" => "Doublet",
        "t" => "Triplet",
        "q" => "Quartet",
        "m" => "Multiplet",
        "dd" => "dd",
        "dt" => "dt",
        "td" => "td",
        "ddd" => "ddd",
        "br s" => "Broad singlet",
        "br d" => "Broad doublet",
        "br m" => "Broad multiplet",
        other if !other.is_empty() => other,
        _ => "Unresolved",
    }
}

impl Workspace {
    pub(super) fn inspector<'a>(
        &'a self,
        d: &'a Document,
        width: f32,
        height: f32,
        shared: &[usize],
        model: ModelView<'_>,
    ) -> El<'a> {
        let mut header = row![].align_y(Center).spacing(4);
        let one = d.spectrum.axes.len() == 1;
        if self.tab == Tab::Structure {
            header = header
                .push(icon(Icon::Molecule, INK, 17.))
                .push(Space::new().width(1))
                .push(title("Structure"))
                .push(gap());
            if self.molecule.is_some() {
                header = header.push(hint(
                    tool(
                        Icon::Expand,
                        if self.large_structure {
                            "Compact"
                        } else if width >= 335. && !self.embedded {
                            "Larger"
                        } else {
                            ""
                        },
                        Msg::ExpandStructure,
                        self.large_structure,
                    ),
                    if self.large_structure {
                        "Return to the compact structure"
                    } else {
                        "Enlarge the structure and inspect connected parts"
                    },
                ));
            }
            if self.embedded {
                header = header.push(tool(Icon::Edit, "Edit drawing", Msg::EditDrawing, false));
            } else {
                header = header
                    .push(hint(
                        tool(Icon::Paste, "Paste", Msg::Paste, false),
                        "Paste a ReShiki drawing, MOL (V2000/V3000) or SMILES",
                    ))
                    .push(hint(
                        tool(Icon::More, "", Msg::Tab(Tab::Edit), false),
                        "Change or clear the structure",
                    ));
            }
        } else {
            let name = match self.tab {
                Tab::Search => "Find structures",
                Tab::Edit => "Change structure",
                Tab::Help => "Help and shortcuts",
                Tab::Review => "Fit review",
                Tab::Mixture => "Mixture review",
                Tab::Experiments => "Experiments",
                Tab::Process => "Processing",
                Tab::Reference => "Chemical shift reference",
                Tab::Si => "Journal SI text",
                Tab::Figure => "Publication figure",
                Tab::Qnmr => "qNMR purity & ratio",
                _ => unreachable!(),
            };
            header = header
                .push(hint(
                    tool(Icon::Back, "", Msg::Tab(Tab::Structure), false),
                    "Return to structure   Esc",
                ))
                .push(title(name));
        }
        let mut items = column![].spacing(
            if d.analysis.is_some() && self.tab == Tab::Structure && height < 890. {
                6
            } else if d.analysis.is_some() || !one {
                9
            } else {
                12
            },
        );
        match self.tab {
            Tab::Structure => {
                if let Some(m) = &self.molecule {
                    let predicted = model.ok().flatten();
                    let mut labels: Vec<_> = predicted
                        .map(|p| {
                            (0..p.atom_ids.len())
                                .flat_map(|i| {
                                    p.copies(i).filter_map(move |c| {
                                        let id = *c.first()?;
                                        Some((
                                            id,
                                            self.site_name(id),
                                            d.analysis.as_ref().map(|a| {
                                                format!("δ {:.3}", a.fit.system.spins[i].ppm)
                                            }),
                                        ))
                                    })
                                })
                                .collect()
                        })
                        .unwrap_or_default();
                    let mut diastereotopic_atoms: Vec<u64> = Vec::new();
                    if let Some(a) = &d.analysis {
                        let mut seen = std::collections::HashSet::new();
                        labels.retain_mut(|(id, name, shift)| {
                            if !seen.insert(*id) {
                                return false;
                            }
                            let mut sites = (0..a.prediction.atom_ids.len())
                                .filter(|&i| a.prediction.copies(i).any(|c| c.first() == Some(id)))
                                .map(|i| a.fit.system.spins[i].ppm);
                            if let (Some(first), Some(second)) = (sites.next(), sites.next()) {
                                name.push_str(" a/b");
                                *shift = Some(format!("{first:.3}/{second:.3}"));
                                if !diastereotopic_atoms.contains(id) {
                                    diastereotopic_atoms.push(*id);
                                }
                            }
                            if a.conflict() {
                                name.push('?');
                            }
                            true
                        });
                    }
                    let mut via_hsqc = false;
                    if one && d.spectrum.axes[0].nucleus == "13C" && d.analysis.is_none() {
                        for &ppm in &d.peaks {
                            if d.manual_assignments_at(ppm, None).is_empty()
                                && let Some(id) = self.linked_site(d, ppm, None)
                                && let Some((_, name, shift)) =
                                    labels.iter_mut().find(|(site, _, _)| *site == id)
                            {
                                via_hsqc = true;
                                *shift = Some(format!("δ {ppm:.3}"));
                                name.push('?');
                            }
                        }
                    }
                    let mut manual_atoms: Vec<u64> = Vec::new();
                    for entry in &d.manual_assignments {
                        if !manual_atoms.contains(&entry.atom_id) {
                            manual_atoms.push(entry.atom_id);
                        }
                    }
                    for &atom_id in &manual_atoms {
                        let entries = d.manual_assignments_for_atom(atom_id);
                        let (mut name, shift_text) = (self.site_name(atom_id), {
                            if one {
                                let shifts: Vec<f64> = entries
                                    .iter()
                                    .filter(|e| e.indirect_ppm.is_none())
                                    .map(|e| e.ppm)
                                    .collect();
                                if shifts.len() >= 2 && m.is_ch2(atom_id) {
                                    if !diastereotopic_atoms.contains(&atom_id) {
                                        diastereotopic_atoms.push(atom_id);
                                    }
                                    (
                                        Some("a/b"),
                                        Some(format!("{:.3}/{:.3}", shifts[0], shifts[1])),
                                    )
                                } else if let Some(&first) = shifts.first() {
                                    diastereotopic_atoms.retain(|&id| id != atom_id);
                                    (None, Some(format!("δ {first:.3}")))
                                } else {
                                    diastereotopic_atoms.retain(|&id| id != atom_id);
                                    (None, None)
                                }
                            } else {
                                let pairs: Vec<(f64, f64)> = entries
                                    .iter()
                                    .filter_map(|e| e.indirect_ppm.map(|y| (e.ppm, y)))
                                    .collect();
                                if let Some(&(fx, fy)) = pairs.first() {
                                    let extra = if pairs.len() > 1 {
                                        format!(" +{}", pairs.len() - 1)
                                    } else {
                                        String::new()
                                    };
                                    (None, Some(format!("{fx:.2}/{fy:.1}{extra}")))
                                } else {
                                    (None, None)
                                }
                            }
                        });
                        if let Some(suffix) = shift_text.0 {
                            name.push(' ');
                            name.push_str(suffix);
                        }
                        if let Some(slot) = labels.iter_mut().find(|(id, _, _)| *id == atom_id) {
                            slot.1 = name;
                            slot.2 = shift_text.1;
                        } else {
                            labels.push((atom_id, name, shift_text.1));
                        }
                    }
                    let mut symmetric: Vec<u64> = Vec::new();
                    if let Some(focused) = self.focused_atom() {
                        let canon = m.canonical_assignment_atom(focused).unwrap_or(focused);
                        symmetric = m.symmetric_partners(canon);
                        if let Some(pred) = predicted {
                            for ids in &pred.atom_ids {
                                if ids.contains(&canon) {
                                    for &id in ids {
                                        if id != canon
                                            && m.atoms
                                                .iter()
                                                .any(|a| a.id == id && a.element != "H")
                                            && !symmetric.contains(&id)
                                        {
                                            symmetric.push(id);
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if m.atoms.len() <= 24 {
                        for atom in m.atoms.iter().filter(|atom| atom.element == "C") {
                            if !labels.iter().any(|(id, _, _)| *id == atom.id) {
                                labels.push((atom.id, self.site_name(atom.id), None));
                            }
                        }
                    }
                    if self.large_structure {
                        let parts = molecule::parts(m);
                        if parts.len() > 1 {
                            let current = self.structure_part.and_then(|id| {
                                parts
                                    .iter()
                                    .position(|part| part.iter().any(|&i| m.atoms[i].id == id))
                            });
                            let target = |i: usize| Msg::ShowPart(Some(m.atoms[parts[i][0]].id));
                            let mut controls = row![
                                button(txt("All parts", 13., BLUE).font(MED))
                                    .style(flat(current.is_none()))
                                    .on_press(Msg::ShowPart(None)),
                                gap()
                            ]
                            .align_y(Center)
                            .spacing(4);
                            if let Some(i) = current {
                                controls = controls
                                    .push(hint(
                                        tool(
                                            Icon::Back,
                                            "",
                                            target((i + parts.len() - 1) % parts.len()),
                                            false,
                                        ),
                                        "Previous connected part",
                                    ))
                                    .push(sub(format!("Part {} of {}", i + 1, parts.len())))
                                    .push(hint(
                                        tool(Icon::Right, "", target((i + 1) % parts.len()), false),
                                        "Next connected part",
                                    ));
                            } else {
                                let i = self
                                    .atom
                                    .and_then(|id| {
                                        parts.iter().position(|part| {
                                            part.iter().any(|&j| m.atoms[j].id == id)
                                        })
                                    })
                                    .unwrap_or(0);
                                controls = controls.push(ghost(
                                    format!("Inspect part {} of {}  ›", i + 1, parts.len()),
                                    target(i),
                                ));
                            }
                            items = items.push(controls);
                            if current.is_some() {
                                items = items
                                    .push(sub("Display only · analysis uses the full structure"));
                            }
                        }
                    }
                    let has_manual = !manual_atoms.is_empty();
                    let has_diastereo = !diastereotopic_atoms.is_empty();
                    let has_selected_symmetric = self.atom.is_some_and(|sel| {
                        let canon = m.canonical_assignment_atom(sel).unwrap_or(sel);
                        !m.symmetric_partners(canon).is_empty()
                    });
                    let drawing = molecule::Drawing {
                        molecule: m,
                        selected: self.focused_atom(),
                        focus: self.structure_part,
                        labels,
                        manual: manual_atoms,
                        diastereotopic: diastereotopic_atoms,
                        symmetric,
                        assign_mode: self.assign_mode,
                    };
                    let h = if self.large_structure {
                        drawing
                            .natural_size()
                            .height
                            .clamp(218., (height * 0.47).max(218.))
                    } else {
                        (height * 0.20).clamp(128., 204.)
                    };
                    let drawing: Element<'_, molecule::Action> =
                        canvas(drawing).width(Fill).height(h).into();
                    items = items.push(drawing.map(|a| match a {
                        molecule::Action::Select(id) => Msg::Atom(id),
                        molecule::Action::Hover(id) => Msg::Hover(None, id),
                    }));
                    if self.assign_mode {
                        let instruction = match (one, self.selected, self.indirect_selected) {
                            (true, Some(p), _) => match d.resolvable_manual_target(p, None) {
                                Some((ppm, _)) if d.signal_tag(ppm).is_none() => {
                                    format!("{ppm:.3} ppm · click its atom")
                                }
                                _ => "Click an analyte signal, then its atom".into(),
                            },
                            (false, Some(x), Some(y)) => {
                                format!("{x:.3} / {y:.3} ppm · click an atom")
                            }
                            _ => "Click a signal, then its atom".into(),
                        };
                        let banner = container(
                            row![
                                txt(instruction, 12., TEAL).font(MED).width(Fill),
                                button(txt("Done", 12., TEAL).font(MED))
                                    .padding([3, 8])
                                    .style(flat(false))
                                    .on_press(Msg::ToggleAssignMode),
                            ]
                            .align_y(Center)
                            .spacing(6),
                        )
                        .padding([6, 9])
                        .width(Fill)
                        .style(|_| {
                            container::Style::default().background(TEAL_PALE).border(
                                Border::default()
                                    .rounded(5)
                                    .width(1)
                                    .color(TEAL.scale_alpha(0.4)),
                            )
                        });
                        items = items.push(banner);
                    }
                    let mut legend_parts = Vec::new();
                    if has_manual {
                        legend_parts.push("Teal · user-assigned");
                    }
                    if has_diastereo {
                        legend_parts.push("Purple ring · CH₂ a/b");
                    }
                    if has_selected_symmetric {
                        legend_parts.push("Blue ring · constitutionally equivalent");
                    }
                    if !legend_parts.is_empty() {
                        items = items.push(sub(legend_parts.join(" · ")));
                    }
                    if via_hsqc {
                        items = items.push(sub("δ on marked sites · tentative via HSQC"));
                    }
                    if one && (d.coupling_channel() || self.sheet == Sheet::Couplings) {
                        items = items.push(self.coupling_inspector(d, m));
                    } else if one {
                        if d.has_hydride(m) {
                            items = items
                                .push(ghost("Fit a metal hydride…", Msg::Sheet(Sheet::Couplings)));
                        }
                        let guided =
                            d.proton_absorption() && d.mixture.is_none() && predicted.is_some();
                        if guided && has_manual {
                            let mut choices = row![
                                hint(
                                    button(txt("Use as starts", 13., BLUE).font(MED))
                                        .on_press(Msg::UseAssignments { lock: false })
                                        .style(flat(true))
                                        .padding([6, 9]),
                                    "Copy assigned shifts to Simulation. Existing locks stay fixed."
                                ),
                                hint(
                                    ghost("Fix assigned", Msg::UseAssignments { lock: true }),
                                    "Copy assigned shifts and keep them fixed during refinement."
                                ),
                            ]
                            .spacing(6);
                            // The ordinary fit can change the spin groups. Offer it
                            // before a draft exists, never in place of a refinement.
                            if self.assign_mode
                                && self.busy.is_none()
                                && d.analysis.is_none()
                                && self.simulation.model.is_none()
                                && self.simulation.edits.is_empty()
                            {
                                choices = choices.push(hint(
                                    ghost("Auto fit first", Msg::Fit),
                                    "Find spin groups without using the labels. Your labels stay available as starts or locks after review.",
                                ));
                            }
                            items = items.push(choices.wrap());
                        }
                        let mut actions = row![].spacing(5).align_y(Center);
                        if predicted.is_some() {
                            if self.simulation.model.is_some() {
                                actions = actions.push(
                                    primary(
                                        if self.simulation.prefers_local(d.analysis.as_deref()) {
                                            "Refine locally"
                                        } else {
                                            "Refine"
                                        },
                                        Msg::Fit,
                                    )
                                    .width(125)
                                    .padding(8),
                                );
                            } else if d.analysis.is_some() {
                                actions = actions.push(
                                    primary("Review fit", Msg::Tab(Tab::Review))
                                        .width(105)
                                        .padding(8),
                                );
                                actions = actions.push(
                                    if d.analysis.as_ref().is_some_and(|a| a.local_error.is_some())
                                    {
                                        ghost("Refine locally", Msg::FitNear)
                                    } else {
                                        ghost("Refine", Msg::Fit)
                                    },
                                );
                            } else {
                                actions = actions.push(
                                    primary(
                                        if self.simulation.prefers_local(None) {
                                            "Fit near starts"
                                        } else {
                                            "Fit & assign"
                                        },
                                        Msg::Fit,
                                    )
                                    .width(125)
                                    .padding(9),
                                );
                            }
                        }
                        if guided && !self.assign_mode {
                            actions = actions.push(hint(
                                ghost("Assign shifts", Msg::BeginAssignments),
                                "Click a signal and its atom to set a starting shift.",
                            ));
                        }
                        if !guided || !self.assign_mode {
                            items =
                                items.push(actions.push(ghost("Compare…", Msg::Compare)).wrap());
                        }
                        if let Some(a) = &d.analysis {
                            items = items
                                .push(
                                    row![
                                        txt(
                                            if a.local_error.is_some() {
                                                a.local_title()
                                            } else if a.conflict() {
                                                "Poor match"
                                            } else if a.pooled_overlap() {
                                                "Review CH₂ overlap"
                                            } else if a.unresolved_protons() {
                                                "Check ¹H overlap"
                                            } else {
                                                "Provisional fit"
                                            },
                                            14.,
                                            if a.conflict() {
                                                RED
                                            } else if a.local_error.is_some()
                                                || a.unresolved_protons()
                                                || a.pooled_overlap()
                                            {
                                                WARN
                                            } else {
                                                INK
                                            }
                                        )
                                        .font(MED),
                                        gap(),
                                        sub(
                                            match (
                                                a.fit.group_widths.is_some(),
                                                a.fit.gaussian_fraction > 0.,
                                            ) {
                                                (true, true) => format!(
                                                    "Group widths · {:.0}% G",
                                                    100. * a.fit.gaussian_fraction
                                                ),
                                                (true, false) => "Group widths".into(),
                                                (false, true) => format!(
                                                    "{:.2} Hz · {:.0}% G",
                                                    a.fit.system.linewidth_hz,
                                                    100. * a.fit.gaussian_fraction
                                                ),
                                                (false, false) => {
                                                    format!(
                                                        "{:.2} Hz width",
                                                        a.fit.system.linewidth_hz
                                                    )
                                                }
                                            }
                                        )
                                    ]
                                    .align_y(Center),
                                )
                                .push(pair(
                                    "Residual · full trace",
                                    format!("{:.1}%", 100. * a.fit.relative_error),
                                ))
                                .push(pair(
                                    if a.local_error.is_some() {
                                        "Start windows · ±22 Hz"
                                    } else {
                                        "Fitted windows · ±20 Hz"
                                    },
                                    a.local_error.or(a.fit.site_error).map_or_else(
                                        || "–".into(),
                                        |e| format!("{:.1}%", 100. * e),
                                    ),
                                ));
                            if guided && has_manual && !self.assign_mode {
                                let mut checks: Vec<_> = d
                                    .manual_assignments
                                    .iter()
                                    .filter_map(|entry| {
                                        d.manual_fit_check(entry).map(|check| (entry, check))
                                    })
                                    .collect();
                                checks.sort_by_key(|(_, c)| !c.review);
                                let warnings = checks.iter().filter(|(_, c)| c.review).count();
                                let heading = if warnings == 0 {
                                    "Manual → last fit (ppm)".to_string()
                                } else {
                                    format!("Manual → last fit (ppm) · {warnings} to check")
                                };
                                items = items.push(hint(sub(heading),
                                    "Review offsets over one fitted linewidth or 2 Hz, whichever is larger. Low support means the observed lines are weak relative to the simulation. A fixed center alone cannot confirm an assignment."));
                                for (entry, check) in checks.iter().take(3) {
                                    items = items.push(
                                        button(txt(
                                            format!(
                                                "{}  {:.4} → {}",
                                                self.site_name(entry.atom_id),
                                                entry.ppm,
                                                check.text
                                            ),
                                            12.,
                                            if check.review { WARN } else { BLUE },
                                        ))
                                        .padding([1, 0])
                                        .style(flat(false))
                                        .on_press(Msg::Inspect(entry.ppm)),
                                    );
                                }
                                if checks.len() > 3 {
                                    items = items.push(sub(format!(
                                        "{} more in the analysis report",
                                        checks.len() - 3
                                    )));
                                }
                            }
                            if let Some(m) =
                                self.molecule.as_ref().filter(|m| !m.conformers.is_empty())
                                && let Some(c) = a
                                    .geometry_review(m, &d.spectrum.axes[0])
                                    .iter()
                                    .find(|c| c.review)
                            {
                                let [u, v] = c
                                    .sites
                                    .map(|i| crate::simulation::site_label(self, &a.prediction, i));
                                items = items.push(
                                    row![
                                        sub(format!("Check ³J · {u}–{v}")).color(WARN),
                                        gap(),
                                        ghost("Karplus…", Msg::Tab(Tab::Review))
                                    ]
                                    .align_y(Center),
                                );
                            }
                            if a.fit.clustered {
                                items = items.push(sub("Local quantum cluster approximation · review J and boundary notes before use.").color(WARN));
                            }
                            if let Some(review) = a.fit.methylene {
                                use renmr::spin::{MethyleneReview, RelativeSigns};
                                let (note, color) = match review {
                                    MethyleneReview::Unresolved => (
                                        "Pooled CH₂ · inspect overlapping lines before using J",
                                        WARN,
                                    ),
                                    MethyleneReview::Split {
                                        local_residual: true,
                                        ..
                                    } => ("CH₂ split · extra intensity may bias J", WARN),
                                    MethyleneReview::Split {
                                        sensitive_to_singlet: true,
                                        ..
                                    } => ("CH₂ split depends on the singlet estimate", WARN),
                                    MethyleneReview::Split {
                                        relative_signs: RelativeSigns::Sensitive,
                                        ..
                                    } => ("CH₂ · other J signs fit better", WARN),
                                    MethyleneReview::Split {
                                        relative_signs: RelativeSigns::PoorProfiles,
                                        ..
                                    } => ("CH₂ · check phase and overlap before J", WARN),
                                    MethyleneReview::Split { .. } => {
                                        ("CH₂ split · assumes ²J < 0 and ³J ≥ 0", MUTED)
                                    }
                                };
                                items = items.push(sub(note).color(color));
                                if a.fit.methylene_alternative.is_some() {
                                    items = items.push(tool(
                                        Icon::Right,
                                        "Compare coupling magnitudes",
                                        Msg::Tab(Tab::Review),
                                        true,
                                    ));
                                }
                                if let MethyleneReview::Split {
                                    diagnostic_dispersion_deg: Some(angle),
                                    ..
                                } = review
                                {
                                    let (label, help) = if d.can_phase_1d {
                                        (
                                            "Check phase",
                                            "Preview phasing in Process before reporting J. The sign test used a copy. The fit is unchanged.",
                                        )
                                    } else {
                                        (
                                            "Phase review · need complex data",
                                            "Open the original FID or complex spectrum to adjust phase. This sign test used a copy. The fit is unchanged.",
                                        )
                                    };
                                    items = items.push(hint(
                                        button(
                                            row![
                                                icon(Icon::Adjust, BLUE, 14.),
                                                txt(
                                                    format!("{label} · {:.1}°", angle.abs()),
                                                    13.,
                                                    BLUE
                                                )
                                                .font(MED)
                                            ]
                                            .align_y(Center)
                                            .spacing(5),
                                        )
                                        .padding([3, 4])
                                        .style(flat(false))
                                        .on_press(Msg::Tab(Tab::Process)),
                                        help,
                                    ));
                                }
                            }
                            if a.local_error.is_some()
                                && let Err(note) = &a.checks
                            {
                                items = items.push(sub(note).color(WARN));
                                if a.fragment.is_some() {
                                    if !a.fit.satellites.is_empty() {
                                        items = items.push(sub(format!(
                                            "{} modeled ¹³C pairs · edit in Simulation",
                                            a.fit.satellites.len()
                                        )));
                                    }
                                    if m.atoms.iter().any(|atom| atom.element == "Ru") {
                                        items = items.push(sub(
                                            "Ligand only · Ru–H and metal couplings omitted",
                                        ));
                                    }
                                }
                            }
                            if let Some(review) = &a.fit.local_review
                                && !review.suggestions.is_empty()
                                && a.can_replay()
                                && self.simulation.model.is_none()
                                && self.simulation.edits.is_empty()
                            {
                                let parents = review
                                    .suggestions
                                    .iter()
                                    .map(|p| format!("{:.3}", p.parent_ppm))
                                    .collect::<Vec<_>>()
                                    .join(", ");
                                items=items.push(sub(format!("Possible ¹³C satellites from {parents} ppm")))
                                  .push(hint(ghost("Include satellites and refit",Msg::ApplySatellites),"Assumes a −0.002 ppm midpoint shift. Only the isolated side sets J. Edit the offset in Simulation. Undo restores the previous fit."));
                            }
                            if let Some(trial) = a
                                .fit
                                .local_review
                                .as_ref()
                                .and_then(|r| r.weak_trial.as_ref())
                                && a.can_replay()
                                && self.simulation.model.is_none()
                                && self.simulation.edits.is_empty()
                            {
                                let site =
                                    |i| crate::simulation::site_label(self, &a.prediction, i);
                                items=items.push(sub(format!("Possible J · {}–{} {:+.2} Hz",site(trial.a),site(trial.b),trial.fitted_hz)))
                                    .push(hint(ghost(format!("Try coupling · {:.1}% residual",100.*trial.window_error),Msg::TryWeakCoupling),"Both regions improve. Signs are relative to the starting model. Verify independently. Undo restores the previous fit."));
                            }
                            if let Some(previous) = self.previous_fit_error() {
                                let worse = a.fit.relative_error > previous;
                                items = items.push(
                                    button(
                                        row![
                                            txt(
                                                format!(
                                                    "{} from {:.1}%",
                                                    if worse {
                                                        "Residual rose"
                                                    } else {
                                                        "Residual fell"
                                                    },
                                                    previous * 100.
                                                ),
                                                12.,
                                                if worse { WARN } else { MUTED }
                                            ),
                                            gap(),
                                            txt("Restore previous fit", 12., BLUE).font(MED)
                                        ]
                                        .align_y(Center),
                                    )
                                    .width(Fill)
                                    .on_press(Msg::Restore)
                                    .style(flat(false))
                                    .padding([2, 0]),
                                );
                            }
                            if let Some(g) = d.area_group() {
                                if let Ok(n) = d.suggested_count() {
                                    items = items.push(hint(button(txt(format!("Use model count · {:.3} ppm = {n} H",g.ppm),13.,BLUE).font(MED)).style(flat(false)).on_press(Msg::UseModelCount).padding([3,0]),
                                        "Use this proposed count only if you recognize the reference. This assumption will set the scale for all signal areas."));
                                } else {
                                    let mut issues = d
                                        .groups
                                        .iter()
                                        .filter(|m| d.area_reading(m, Some(g)).discrepancy);
                                    if let Some(first) = issues.next() {
                                        let count = 1 + issues.count();
                                        let kind = if d.area_calibrated() { "H" } else { "ratio" };
                                        let noun =
                                            if count == 1 { "mismatch" } else { "mismatches" };
                                        let mut links = row![
                                            txt(format!("{count} {kind} {noun}"), 12., WARN),
                                            button(txt(format!("{:.3} ›", first.ppm), 12., BLUE))
                                                .on_press(Msg::ReviewArea(first.ppm))
                                                .style(flat(false))
                                                .padding([1, 0]),
                                        ]
                                        .spacing(8)
                                        .align_y(Center);
                                        if first.ppm != g.ppm {
                                            links = links.push(
                                                button(txt(
                                                    format!("Ref {:.3} ›", g.ppm),
                                                    12.,
                                                    BLUE,
                                                ))
                                                .on_press(Msg::ReviewArea(g.ppm))
                                                .style(flat(false))
                                                .padding([1, 0]),
                                            );
                                        }
                                        items = items.push(links);
                                    } else {
                                        let label = if d.area_calibrated() {
                                            format!(
                                                "H reference · {:.3} ppm = {} H ›",
                                                g.ppm, d.area_units
                                            )
                                        } else {
                                            format!("Set H count for {:.3} ppm in Signals ›", g.ppm)
                                        };
                                        items = items.push(
                                            button(txt(label, 12., BLUE))
                                                .on_press(Msg::ReviewArea(g.ppm))
                                                .style(flat(false))
                                                .padding([1, 0]),
                                        );
                                    }
                                }
                            }
                            let unresolved: Vec<_> = d
                                .residual_peaks()
                                .into_iter()
                                .map(|(p, _)| p)
                                .filter(|&p| d.origin(p) == "Unexplained")
                                .collect();
                            if !unresolved.is_empty() {
                                let separate = unresolved
                                    .iter()
                                    .filter(|&&p| d.near_fit(p).is_none())
                                    .count();
                                let near = unresolved.len() - separate;
                                items = items.push(
                                    button(
                                        row![
                                            txt(unassigned_label(separate), 12., WARN).font(MED),
                                            gap(),
                                            sub(format!("{near} near fit")),
                                            icon(Icon::Right, MUTED, 13.)
                                        ]
                                        .align_y(Center)
                                        .spacing(5),
                                    )
                                    .width(Fill)
                                    .padding([5, 0])
                                    .style(flat(false))
                                    .on_press(Msg::Sheet(Sheet::Residual)),
                                );
                            }
                        } else if let Some(model) = &self.simulation.model {
                            items = items.push(pair(
                                "Starting model",
                                format!(
                                    "{} site{} · {} pair{}",
                                    model.start.spins.len(),
                                    if model.start.spins.len() == 1 {
                                        ""
                                    } else {
                                        "s"
                                    },
                                    model.start.couplings.len(),
                                    if model.start.couplings.len() == 1 {
                                        ""
                                    } else {
                                        "s"
                                    }
                                ),
                            ));
                        } else if let Some(p) = predicted {
                            items = items.push(
                                row![
                                    sub(format!("{} predicted sites", p.system.spins.len())),
                                    gap(),
                                    sub(if m.conformers.is_empty() {
                                        "Empirical shifts"
                                    } else {
                                        "3D geometry loaded"
                                    })
                                ]
                                .align_y(Center),
                            );
                        } else if let Err(reason) = model {
                            items = items.push(txt(reason, 13., WARN));
                        }
                    } else {
                        items = items.push(tool(
                            Icon::Molecule,
                            "Search with correlations…",
                            Msg::Tab(Tab::Search),
                            true,
                        ));
                    }
                } else {
                    if d.proton_absorption() && d.mixture.is_none() {
                        if let Some(p) = &d.provisional {
                            items = items
                                .push(sub(format!(
                                    "{} provisional groups · {} unresolved signals",
                                    p.groups.len(),
                                    p.unassigned_ppm.len()
                                )))
                                .push(ghost("Review spin groups", Msg::Sheet(Sheet::Simulation)));
                        } else {
                            items = items.push(
                                primary("Infer spin groups", Msg::Fit)
                                    .on_press_maybe(self.busy.is_none().then_some(Msg::Fit))
                                    .width(Fill),
                            );
                        }
                    }
                    items=items.push(sub("Paste a ReShiki drawing or enter a structure to test against the spectrum."))
                    .push(text_input("SMILES",&self.draft).id("structure-input").on_input(Msg::Input).on_submit(Msg::ApplyStructure).padding(9).size(14))
                    .push(row![primary("Use structure",Msg::ApplyStructure).width(Fill),ghost("Find by formula",Msg::Tab(Tab::Search))].align_y(Center).spacing(6));
                }
                if one && self.sheet != Sheet::Couplings {
                    items = items.push(Space::new().height(4)).push(hair());
                    if self.sheet == Sheet::Ripples {
                        if let Some(p) = self.selected
                            && let Some((i, r)) = d
                                .picks
                                .ripples
                                .iter()
                                .enumerate()
                                .find(|(_, r)| r.peak.ppm == p)
                        {
                            let kept = d.picks.kept(r.peak);
                            let lens: Element<'_, ()> = canvas(Lens {
                                data: &d.spectrum,
                                center: p,
                                line_model: None,
                                endpoint_line: None,
                                highlight: None,
                                span_hz: 9. * r.spacing_hz,
                                simulation: None,
                                site: None,
                                satellites: None,
                                residual: None,
                                j: None,
                                mini: false,
                            })
                            .width(Fill)
                            .height((height * 0.16).clamp(100., 150.))
                            .into();
                            items = items
                                .push(row![title("Possible ripple"),gap(),tool(Icon::Focus, "Zoom", Msg::Inspect(p), false)].align_y(Center))
                                .push(row![txt(format!("{p:.5}"),22.,INK).font(MED),sub("ppm"),gap(),sub(if kept {"In Peaks"} else {"In review"})].spacing(5).align_y(Center))
                                .push(lens.map(move |_| Msg::Inspect(p)))
                                .push(pair("Parent line",format!("{:.5} ppm", r.parent)))
                                .push(pair("Ripple spacing",format!("{:.2} Hz",r.spacing_hz)))
                                .push(pair("Mismatch",format!("{:.1}%",100. * r.residual_fraction)))
                                .push(sub("A real line can overlap a ripple. Smaller mismatch means the local signal follows the expected ripple more closely."))
                                .push(ghost(if kept { "Return to review" } else { "Keep in Peaks" },Msg::KeepRipple(i)));
                        } else {
                            items = items
                                .push(sub("Choose a possible ripple to inspect the local trace."));
                        }
                    } else if self.sheet == Sheet::Integrals {
                        if let Some(i) = self.focus().and_then(|p| d.region_at(p)) {
                            let (hi, lo, area) = d.regions[i];
                            let diagnostics = d.region_checks[i];
                            let review = diagnostics
                                .map(|c| c.review)
                                .filter(|_| self.compare_integral);
                            let center = (hi + lo) * 0.5;
                            let axis = &d.spectrum.axes[0];
                            let line = d.line_review.filter(|(index, _)| *index == i);
                            let lens: Element<'_, ()> = canvas(Lens {
                                data: &d.spectrum,
                                center,
                                line_model: line.and_then(|(_, x)| x),
                                endpoint_line: review.map(|v| v.heights),
                                highlight: Some([hi, lo]),
                                span_hz: ((hi - lo) * 1.16).max(4. * axis.step_ppm())
                                    * axis.frequency_mhz,
                                simulation: None,
                                site: None,
                                satellites: None,
                                residual: None,
                                j: None,
                                mini: false,
                            })
                            .width(Fill)
                            .height((height * 0.18).clamp(111., 166.))
                            .into();
                            let one_pick = d
                                .peaks
                                .iter()
                                .filter(|p| (lo..=hi).contains(p))
                                .take(2)
                                .count()
                                == 1;
                            let unit = match (d.integral_units, axis.nucleus.as_str()) {
                                (None, _) => "Area ratio",
                                (Some(_), "1H") => "Relative H",
                                _ => "Relative area",
                            };
                            let relative = d.relative_integral(i).map_or_else(
                                || "—".into(),
                                |value| {
                                    let text = crate::work::area_number(value, 3);
                                    if d.region_issue(i).is_some() {
                                        format!("≈{text}")
                                    } else {
                                        text
                                    }
                                },
                            );
                            items = items
                                .push(
                                    row![
                                        title("Integral region"),
                                        num(format!("{}", i + 1)),
                                        gap(),
                                        tool(Icon::Focus, "Zoom", Msg::Inspect(center), false)
                                    ]
                                    .spacing(6)
                                    .align_y(Center),
                                )
                                .push({
                                    let mut range = row![txt(format!("{hi:.4} – {lo:.4} ppm"), 16., INK).font(MED),gap()].align_y(Center);
                                    if one_pick {
                                        range=range.push(hint(ghost(if line.is_some() {"Clear check"}else{"Fit one line"},Msg::ReviewLine(i)),"Estimate the area above a local baseline assuming one isolated Lorentzian. Leaves measurements and calibration unchanged."));
                                    }
                                    range
                                })
                                .push(lens.map(move |_| Msg::Inspect(center)))
                                .push(pair("Measured · a.u. × ppm", format!("{area:.3e}")));
                            if let Some(c) = diagnostics
                                && (c.baseline_sensitive || self.compare_integral)
                            {
                                items = items.push(pair(
                                    "Endpoint baseline",
                                    format!("{:.2e}", c.review.above_line),
                                ));
                            }
                            if let Some((_, estimate)) = line {
                                if let Some(x) = estimate {
                                    items = items.push(row![txt("One Lorentzian",13.,crate::lens::SITE),gap(),num(format!("≈{:.2e}",x.area))].align_y(Center))
                                       .push(sub("Purple shows the fitted line and local baseline. Overlap or ringing can bias this estimate. Calibration uses measured area."));
                                } else {
                                    items=items.push(sub("No reliable one-line estimate. Check resolution, overlap, noise and edges.").color(WARN));
                                }
                            }
                            items = items.push(pair(unit, relative));
                            if let Some(warning) = d.integral_reference_warning() {
                                items = items.push(sub(warning).color(WARN));
                            }
                            if d.split_multiplet(i) {
                                items = items.push(
                                    sub("Partial multiplet. Review both regions before assigning separate sites.").color(WARN),
                                );
                            }
                            if let Some(c) = diagnostics {
                                let [left, right] = c.high_edges;
                                if left || right {
                                    let at = match (left, right) {
                                        (true, true) => "both edges".to_owned(),
                                        (true, false) => format!("{hi:.4} ppm"),
                                        _ => format!("{lo:.4} ppm"),
                                    };
                                    items = items.push(sub(format!("Signal at {at}. Check for a clipped line or sloping baseline.")).color(WARN));
                                }
                                if c.baseline_sensitive {
                                    let delta = if c.review.sign_changed() {
                                        "Area changes sign".to_string()
                                    } else if area == 0. {
                                        "Zero area becomes nonzero".to_string()
                                    } else {
                                        format!(
                                            "Area changes by {:.0}%",
                                            100. * (c.review.above_line - area).abs() / area.abs()
                                        )
                                    };
                                    items = items.push(
                                        sub(format!("{delta} with the endpoint baseline."))
                                            .color(WARN),
                                    );
                                }
                            }
                            items = items.push(check(
                                "Compare endpoint baseline",
                                self.compare_integral,
                                Msg::CompareIntegral,
                                BLUE,
                            ));
                            if review.is_some() {
                                items = items.push(sub("The brown line joins the endpoints. Noise or a nearby peak can distort this comparison."));
                            }
                            if d.picks.below_cutoff([lo, hi]) {
                                items = items.push(sub("Weak or unresolved manual line inside. Check noise and baseline before trusting the area.").color(WARN));
                            }
                            let mut inside =
                                d.peaks.iter().copied().filter(|p| (lo..=hi).contains(p));
                            if let Some(p) = inside.next() {
                                let more = inside.count();
                                if more == 0 {
                                    items = items.push(pair("Picked line", format!("{p:.5} ppm")));
                                } else {
                                    items =
                                        items.push(pair("Picked lines", (more + 1).to_string()));
                                }
                            } else {
                                items = items.push(sub("No picked lines in this range."));
                            }
                        } else {
                            items=items.push(sub("Select a region in the table or drag across the spectrum to measure an area."));
                        }
                    } else if let Some(p) = self.focus() {
                        let line = self.sheet == Sheet::Peaks && d.peaks.contains(&p);
                        let group = if line || self.sheet == Sheet::Signals {
                            d.measured_group(p)
                        } else {
                            d.group(p)
                        };
                        let p = if self.sheet == Sheet::Signals {
                            group.map_or(p, |g| g.ppm)
                        } else {
                            p
                        };
                        let fitted = d.analysis.as_ref().and_then(|a| {
                            a.fit
                                .system
                                .spins
                                .iter()
                                .position(|s| (s.ppm - p).abs() < 1e-7)
                                .map(|i| (i, crate::simulation::site_label(self, &a.prediction, i)))
                        });
                        let fitted_site = fitted.as_ref().map(|(_, label)| label.as_str());
                        let freq = d.spectrum.axes[0].frequency_mhz;
                        let missing = group.and_then(|g| d.picks.omission(g.interval_ppm));
                        let j = group.filter(|_| missing.is_none()).and_then(|g| g.j_hz);
                        let span = (j.unwrap_or(if d.origin(p) == "Possible CDCl₃" {
                            24.
                        } else {
                            0.
                        }) * 6.)
                            .max(40.)
                            .max(18. * d.spectrum.axes[0].step_ppm() * freq);
                        let span = if (line || d.picks.below_cutoff([p, p]))
                            && missing.is_none()
                            && group.is_none_or(|g| g.label == "s")
                        {
                            Lens::line_span_hz(&d.spectrum.axes[0], &d.peaks, p, span)
                        } else {
                            span
                        };
                        let window = if !line && fitted_site.is_some() {
                            d.fitted_window(p, span)
                        } else {
                            None
                        };
                        let (center, span) = window.unwrap_or((p, span));
                        let satellites = d
                            .analysis
                            .as_ref()
                            .filter(|a| {
                                !self.hide_simulation
                                    && a.fit.satellites.iter().any(|(pair, j)| {
                                        let offset =
                                            (p - pair.parent_ppm) * freq - pair.isotope_shift_hz;
                                        (offset.abs() - j / 2.).abs() <= span / 2.
                                    })
                            })
                            .map(|a| a.fit.satellite_signal.as_slice());
                        let site = fitted
                            .as_ref()
                            .filter(|_| window.is_some() && !self.hide_simulation)
                            .and_then(|(i, _)| self.site_trace(d, *i));
                        let projected = site.is_some();
                        let solo = projected && self.isolate_site;
                        let satellites = satellites.filter(|_| !solo);
                        let lens: Element<'_, ()> = canvas(Lens {
                            site,
                            satellites,
                            data: &d.spectrum,
                            simulation: d
                                .analysis
                                .as_ref()
                                .filter(|_| !self.hide_simulation && !solo)
                                .map(|a| a.fit.simulated.as_slice()),
                            center: if line {
                                group.map_or(p, |g| g.ppm)
                            } else {
                                center
                            },
                            line_model: None,
                            endpoint_line: None,
                            highlight: (line || window.is_some()).then_some([p, p]),
                            span_hz: if line {
                                span.max(group.map_or(0., |g| (g.ppm - p).abs() * freq * 2.5))
                            } else {
                                span
                            },
                            j: j.filter(|_| !solo),
                            mini: false,
                            residual: None,
                        })
                        .height(
                            if d.analysis
                                .as_ref()
                                .is_some_and(|a| a.fit.methylene_alternative.is_some())
                            {
                                (height * 0.18 - 54.).clamp(91., 166.)
                            } else {
                                (height * 0.18).clamp(111., 166.)
                            },
                        )
                        .width(Fill)
                        .into();
                        let label = if solo {
                            "Signed site · auto Y"
                        } else if line {
                            "Peak line"
                        } else if self.focused_atom().is_some()
                            && d.analysis.is_none()
                            && self.linked_site(d, p, None).is_none()
                        {
                            "Predicted shift"
                        } else {
                            "Signal detail"
                        };
                        items = items
                            .push(
                                row![
                                    title(label),
                                    gap(),
                                    hint(
                                        tool(Icon::Focus, "Zoom", Msg::Inspect(p), false),
                                        "Expand this signal on the main axis"
                                    )
                                ]
                                .align_y(Center),
                            )
                            .push(
                                row![
                                    txt(if line { d.line_shift(p) } else { shift(p) }, 22., INK)
                                        .font(MED),
                                    sub("ppm"),
                                    gap(),
                                    if let Some(label) = fitted_site.filter(|_| projected) {
                                        let legend: El<'_> = row![
                                           button(txt("Overlay",12.,BLUE)).padding([4,6]).style(flat(!solo)).on_press(Msg::IsolateSite(false)),
                                           button(txt(format!("{label} only"),12.,crate::lens::SITE)).padding([4,6]).style(flat(solo)).on_press(Msg::IsolateSite(true))
                                        ].spacing(2).into();
                                        hint(legend,"Black measured · blue fit · purple site contribution. Coupling can give negative values. Site only rescales this inset.")
                                    } else {
                                        let manual_label =
                                            d.format_manual_atoms(p, None, self.molecule.as_ref());
                                        let (badge_text, badge_color) = if let Some(m) = manual_label
                                        {
                                            (format!("Manual · {m}"), TEAL)
                                        } else if line {
                                            (
                                                if d.origin(p) != "Unexplained" {
                                                    d.origin(p).to_owned()
                                                } else if d.picks.manual(p) {
                                                    "Manual".into()
                                                } else {
                                                    "Auto".into()
                                                },
                                                MUTED,
                                            )
                                        } else if let Some(site) = &fitted_site {
                                            (format!("Model · {site}"), MUTED)
                                        } else if let Some(tag) = d.signal_tag(p) {
                                            (tag.label().to_owned(), WARN)
                                        } else if d.origin(p) != "Unexplained" {
                                            (d.origin(p).to_owned(), MUTED)
                                        } else if let Some(g) = group {
                                            (pattern(d.display_multiplet_code(g)).to_owned(), MUTED)
                                        } else if missing.is_some() {
                                            ("Incomplete".to_owned(), WARN)
                                        } else {
                                            (String::new(), MUTED)
                                        };
                                        txt(badge_text, 13., badge_color).into()
                                    }
                                ]
                                .spacing(5)
                                .align_y(Center),
                            )
                            .push(lens.map(move |_| Msg::Inspect(p)));
                        if solo {
                            items = items.push(sub("Spin mixing can give negative contributions."));
                        }
                        if line && d.picks.below_cutoff([p, p])
                            || !line && group.is_some_and(|g| d.picks.below_cutoff(g.interval_ppm))
                        {
                            items = items.push(sub("Weak or unresolved after smoothing. Check noise and nearby tails before trusting this area.").color(WARN));
                        }
                        if let Some(issue) = group.and_then(|g| d.signal_issue(g)) {
                            items = items.push(
                                sub(format!("{issue}. Review the limits in Integrals."))
                                    .color(WARN),
                            );
                        }
                        if let Some(missing) = missing {
                            items = items.push(
                                sub(format!("Pattern incomplete. {}", missing.note())).color(WARN),
                            );
                            if matches!(self.sheet, Sheet::Signals | Sheet::Peaks) {
                                let add = ghost(
                                    format!("Add peak at {} ppm", d.line_shift(missing.peak.ppm)),
                                    Msg::RestoreOmitted(missing.peak.ppm),
                                );
                                items = items.push(hint(add, "Regroup after adding this peak. Undo restores the previous picks and bounds."));
                            }
                        } else if line && let Some(g) = group {
                            items = items.push(pair(
                                &format!("{} center", pattern(&g.label)),
                                format!("{} ppm", shift(g.ppm)),
                            ));
                        }
                        if matches!(self.sheet, Sheet::Signals | Sheet::Peaks)
                            && let Some(g) = group
                            && g.additional_lines > 0
                        {
                            items = items.push(
                                sub(format!(
                                    "{} extra in this group · check overlap",
                                    g.additional_lines
                                ))
                                .color(WARN),
                            );
                        }
                        if self.sheet == Sheet::Signals
                            && let Some(g) = group
                        {
                            let r = d.area_reading(g, d.area_group());
                            if let Some((observed, expected)) = r.value.zip(r.expected_ratio) {
                                items = items.push(pair(
                                    "Ratio · area / model",
                                    format!(
                                        "{} / {}",
                                        crate::work::area_number(observed, 2),
                                        crate::work::area_number(expected, 2)
                                    ),
                                ));
                            }
                            if r.combined {
                                items = items.push(sub(
                                    "Combined window · several sites contribute to this area.",
                                ));
                            }
                            if r.discrepancy {
                                items = items.push(sub("Over 15% from model. Check reference, overlap and relaxation.").color(WARN));
                            }
                        }
                        if let Some(hint) = d.satellite_detail(self.sheet, p) {
                            let mut links = row![].spacing(4).align_y(Center);
                            for (i, label) in [
                                (hint.high, "High"),
                                (hint.parent, "Parent"),
                                (hint.low, "Low"),
                            ] {
                                let ppm = d.groups[i].ppm;
                                if ppm != p {
                                    links = links.push(ghost(
                                        format!("{label} {ppm:.4}"),
                                        Msg::Inspect(ppm),
                                    ));
                                }
                            }
                            let (areas, warning) = d.satellite_windows(hint);
                            items = items.push(sub("Possible ¹³C satellite pair").color(WARN));
                            if let Some(warning) = warning {
                                items = items.push(sub(warning).color(WARN));
                            }
                            items = items
                                .push(pair("High / low · % of parent", areas))
                                .push(pair(
                                    "Pair separation",
                                    format!("{:.2} Hz", hint.separation_hz),
                                ))
                                .push(pair(
                                    "Midpoint − parent",
                                    format!("{:+.3} Hz", hint.midpoint_offset_hz),
                                ));
                            items = items.push(links.wrap())
                                .push(sub("Other signals can mimic this pair. Tails or missed lines can bias the window areas."));
                        }
                        if satellites.is_some() {
                            items = items.push(
                                row![
                                    txt("Total fit", 12., BLUE),
                                    txt("¹³C satellites", 12., crate::lens::SATELLITE)
                                ]
                                .spacing(14),
                            );
                        }
                        if let Some((i, _)) = &fitted
                            && let Some(a) = &d.analysis
                        {
                            items = items.push(pair(
                                "Total-fit residual · ±20 Hz",
                                d.site_residual(&a.fit, *i),
                            ));
                            if a.fit.group_widths.is_some() && a.fit.support[*i] >= 0.4 {
                                items = items.push(pair(
                                    "Group FWHM",
                                    format!("{:.3} Hz", a.fit.width_hz(*i)),
                                ));
                            }
                        }
                        if let Some(review) = d
                            .analysis
                            .as_ref()
                            .and_then(|a| a.fit.local_review.as_ref())
                        {
                            for (kind, positions) in [
                                ("Extra intensity", &review.extra_ppm),
                                ("Overlap or height mismatch", &review.overlap_ppm),
                            ] {
                                let mut links = row![sub(kind)].align_y(Center).spacing(4);
                                let mut found = false;
                                for &v in positions
                                    .iter()
                                    .filter(|&&v| (v - p).abs() * freq <= span / 2.)
                                {
                                    links = links.push(ghost(format!("{v:.3}"), Msg::Inspect(v)));
                                    found = true;
                                }
                                if found {
                                    items = items.push(links.wrap());
                                }
                            }
                        }
                        if d.origin(p) == "Unexplained"
                            && let Some((i, c)) = self.correlation(d, p)
                        {
                            if d.spectrum.axes[0].nucleus == "13C"
                                && d.analysis.is_none()
                                && d.manual_assignments_at(p, None).is_empty()
                                && let Some(id) = self.linked_site(d, p, None)
                            {
                                items = items.push(txt(
                                    format!(
                                        "Tentative · HSQC near the ¹H fit for {}",
                                        self.site_name(id)
                                    ),
                                    12.,
                                    BLUE,
                                ));
                            }
                            if d.shared_carbon_window(c.y_ppm, &self.docs[i]) {
                                items=items.push(txt("Several ¹³C lines share this HSQC window. The correlation cannot distinguish them.",12.,WARN));
                            }
                            let delta = if d.spectrum.axes[0].nucleus == "1H" {
                                c.x_ppm - p
                            } else {
                                c.y_ppm - p
                            };
                            let caption = format!("HSQC  {:.3} / {:.3} ppm", c.x_ppm, c.y_ppm);
                            items = items
                                .push(tool(
                                    Icon::Right,
                                    &caption,
                                    Msg::Follow(i, c.x_ppm, Some(c.y_ppm)),
                                    true,
                                ))
                                .push(pair("HSQC − 1D", format!("{delta:+.4} ppm")));
                            if d.analysis.is_some() && d.near_fit(p).is_none() {
                                items = items
                                    .push(sub("Extra correlation · possible second component."));
                            }
                        }
                        if let Some(j) = j {
                            items = items.push(pair("Measured J", format!("{j:.2} Hz")));
                        }
                        if let Some(a) = &d.analysis
                            && let Some(i) = d.spin_at(p)
                        {
                            for (k, c) in a
                                .fit
                                .system
                                .couplings
                                .iter()
                                .enumerate()
                                .filter(|(_, c)| i == c.a || i == c.b)
                            {
                                let sites = format!(
                                    "{}–{}",
                                    crate::simulation::site_label(self, &a.prediction, c.a),
                                    crate::simulation::site_label(self, &a.prediction, c.b)
                                );
                                if let Some(reason) = d.coupling_caution(k) {
                                    let value = if let Some(alt) = a.fit.methylene_alternative {
                                        format!(
                                            "{:.2} · trial {:.2} Hz",
                                            c.hz.abs(),
                                            alt.magnitude_hz[k]
                                        )
                                    } else {
                                        format!("{:.2} Hz", c.hz)
                                    };
                                    let label = if a.fit.methylene_alternative.is_some() {
                                        "|J|"
                                    } else {
                                        "J"
                                    };
                                    items = items.push(
                                        row![
                                            sub(format!("{label} {sites} · {reason}")).color(WARN),
                                            gap(),
                                            num(value)
                                        ]
                                        .align_y(Center),
                                    );
                                } else {
                                    items = items.push(pair(
                                        &format!("Fitted J  ·  {sites}"),
                                        format!("{:.2} Hz", c.hz),
                                    ));
                                }
                            }
                        }
                        if self.hover.is_none()
                            && matches!(self.sheet, Sheet::Signals | Sheet::Peaks)
                            && let Some((tag_anchor, _)) = d.resolvable_manual_target(p, None)
                        {
                            let current_tag = d.signal_tag(tag_anchor);
                            if self.molecule.is_some() && current_tag.is_none() {
                                let assigned_ids = d.manual_assignments_at(tag_anchor, None);
                                let mut assign_row = row![].spacing(5).align_y(Center);
                                for atom_id in assigned_ids {
                                    let ab = d.manual_diastereotopic_label(
                                        atom_id,
                                        tag_anchor,
                                        self.molecule.as_ref(),
                                    );
                                    let chip_label = match ab {
                                        Some(s) => format!("{} ({s}) ×", self.site_name(atom_id)),
                                        None => format!("{} ×", self.site_name(atom_id)),
                                    };
                                    assign_row = assign_row.push(hint(
                                        button(txt(chip_label, 12., TEAL).font(MED))
                                            .padding([4, 8])
                                            .style(|_, s| button::Style {
                                                background: Some(
                                                    match s {
                                                        button::Status::Hovered => color!(0xc5ede3),
                                                        _ => TEAL_PALE,
                                                    }
                                                    .into(),
                                                ),
                                                text_color: TEAL,
                                                border: Border::default()
                                                    .rounded(5)
                                                    .width(1)
                                                    .color(TEAL.scale_alpha(0.45)),
                                                ..Default::default()
                                            })
                                            .on_press(Msg::ClearManualAssignment(
                                                tag_anchor, None, atom_id,
                                            )),
                                        "Remove this manual assignment",
                                    ));
                                }
                                let toggle_btn = button(
                                    txt(
                                        if self.assign_mode {
                                            "Done assigning"
                                        } else {
                                            "Assign to atom"
                                        },
                                        12.,
                                        if self.assign_mode { WHITE } else { TEAL },
                                    )
                                    .font(MED),
                                )
                                .padding([5, 9])
                                .style({
                                    let on = self.assign_mode;
                                    move |_, s| button::Style {
                                        background: Some(
                                            if on {
                                                match s {
                                                    button::Status::Hovered => color!(0x006556),
                                                    _ => TEAL,
                                                }
                                            } else {
                                                match s {
                                                    button::Status::Hovered => TEAL_PALE,
                                                    _ => PANEL,
                                                }
                                            }
                                            .into(),
                                        ),
                                        text_color: if on { WHITE } else { TEAL },
                                        border: Border::default()
                                            .rounded(5)
                                            .width(1)
                                            .color(TEAL.scale_alpha(if on { 0.85 } else { 0.35 })),
                                        ..Default::default()
                                    }
                                })
                                .on_press(Msg::ToggleAssignMode);
                                assign_row = assign_row.push(hint(
                                    toggle_btn,
                                    "Click an atom on the structure to pin this signal (click CH₂ twice for diastereotopic a/b)",
                                ));
                                items = items.push(hair()).push(assign_row.wrap());
                            }
                            let mut tags = row![chip(
                                "Analyte",
                                Msg::TagSignal(tag_anchor, None),
                                current_tag.is_none()
                            )]
                            .spacing(4)
                            .align_y(Center);
                            for tag in crate::work::SignalTag::ALL {
                                tags = tags.push(chip(
                                    tag.label(),
                                    Msg::TagSignal(tag_anchor, Some(tag)),
                                    current_tag == Some(tag),
                                ));
                            }
                            items = items.push(hair()).push(sub("Type")).push(tags.wrap());
                            if d.spectrum.axes[0]
                                .nucleus
                                .trim_start_matches('^')
                                .eq_ignore_ascii_case("13C")
                                && current_tag.is_none()
                            {
                                let edit_sources = self.carbon_edit_sources(self.active);
                                let typing = self.carbon_typing_from_sources(
                                    self.active,
                                    tag_anchor,
                                    &edit_sources,
                                );
                                let manual_ty = d.manual_carbon_type(tag_anchor);
                                let summary_txt = match &typing {
                                    Some(t) if t.manual => format!("{} · manual", t.kind.code()),
                                    Some(t) => t.kind.code().to_owned(),
                                    None if edit_sources.is_empty() => {
                                        "No linked DEPT / HSQC".into()
                                    }
                                    None => "Out of sweep / untyped".into(),
                                };
                                let summary_col = match &typing {
                                    Some(t) if t.kind.is_unambiguous() => TEAL,
                                    Some(_) => WARN,
                                    None => MUTED,
                                };
                                items = items.push(hair()).push(
                                    row![
                                        sub("Carbon multiplicity"),
                                        gap(),
                                        txt(summary_txt, 12.5, summary_col).font(MED)
                                    ]
                                    .align_y(Center),
                                );
                                if let Some(t) = &typing {
                                    if !t.evidence.is_empty() {
                                        items = items.push(sub(t.evidence.join(" · ")));
                                    }
                                    if let Some(caution) = &t.caution {
                                        items = items.push(sub(caution).color(WARN));
                                    }
                                }
                                let mut type_chips = row![chip(
                                    "Auto",
                                    Msg::SetCarbonType(tag_anchor, None),
                                    manual_ty.is_none()
                                )]
                                .spacing(4)
                                .align_y(Center);
                                for ct in renmr::process::CarbonType::EXPLICIT {
                                    type_chips = type_chips.push(chip(
                                        ct.code(),
                                        Msg::SetCarbonType(tag_anchor, Some(ct)),
                                        manual_ty == Some(ct),
                                    ));
                                }
                                items = items.push(type_chips.wrap());
                                let pol_warns =
                                    Workspace::carbon_polarity_warnings_from_sources(&edit_sources);
                                for &(src_idx, ref src) in &edit_sources {
                                    if src.kind.is_signed_edited() {
                                        if let Some((_, warn)) =
                                            pol_warns.iter().find(|(idx, _)| *idx == src_idx)
                                        {
                                            items = items.push(sub(warn).color(WARN));
                                        }
                                        let label = if src.inverted {
                                            format!("{} signs inverted (±180°)", src.kind.label())
                                        } else {
                                            format!("Invert {} signs (±180°)", src.kind.label())
                                        };
                                        items = items.push(hint(
                                            ghost(label, Msg::ToggleEditPolarity(src_idx)),
                                            "Flip ±180° polarity for this edited experiment",
                                        ));
                                    }
                                }
                            }
                        }
                        if self.hover.is_none()
                            && self.sheet == Sheet::Signals
                            && let Some(g) = group
                        {
                            let ov = d.multiplet_override(g.ppm);
                            let open = self.edit_multiplet || ov.is_some();
                            items = items.push(
                                row![
                                    sub("Multiplet"),
                                    gap(),
                                    ghost(
                                        if open {
                                            "Hide editor"
                                        } else {
                                            "Edit multiplet"
                                        },
                                        Msg::ToggleMultipletEditor,
                                    )
                                ]
                                .align_y(Center),
                            );
                            if open {
                                let active_label = ov.and_then(|o| o.label.as_deref());
                                let mut mults = row![chip(
                                    "Auto",
                                    Msg::SetMultipletLabel(g.ppm, None),
                                    active_label.is_none()
                                )]
                                .spacing(4)
                                .align_y(Center);
                                for code in crate::work::MultipletOverride::LABELS {
                                    mults = mults.push(chip(
                                        code,
                                        Msg::SetMultipletLabel(g.ppm, Some(code.into())),
                                        active_label == Some(code),
                                    ));
                                }
                                items = items.push(mults.wrap());
                                let tol = d.annotation_tol();
                                let draft_val = self
                                    .j_draft
                                    .as_ref()
                                    .filter(|(anchor, _)| (*anchor - g.ppm).abs() <= tol)
                                    .map(|(_, s)| s.as_str())
                                    .unwrap_or("");
                                let manual_j = ov
                                    .filter(|o| !o.j_hz.is_empty())
                                    .map(|o| {
                                        o.j_hz
                                            .iter()
                                            .map(|j| format!("{j:.2}"))
                                            .collect::<Vec<_>>()
                                            .join(", ")
                                    })
                                    .unwrap_or_default();
                                let shown_j = if self
                                    .j_draft
                                    .as_ref()
                                    .is_some_and(|(anchor, _)| (*anchor - g.ppm).abs() <= tol)
                                {
                                    draft_val
                                } else {
                                    manual_j.as_str()
                                };
                                let placeholder = g.j_hz.map_or_else(
                                    || "J (Hz), e.g. 14.2, 7.1".to_owned(),
                                    |j| format!("Auto {j:.2} Hz · enter manual J"),
                                );
                                let anchor_ppm = g.ppm;
                                let j_row = row![
                                    text_input(&placeholder, shown_j)
                                        .on_input(move |s| Msg::EditMultipletJ(anchor_ppm, s))
                                        .on_submit(Msg::ApplyMultipletJ(anchor_ppm))
                                        .padding([4, 8])
                                        .size(12)
                                        .width(Fill),
                                    ghost("Set J", Msg::ApplyMultipletJ(anchor_ppm)),
                                ]
                                .spacing(6)
                                .align_y(Center);
                                items = items.push(j_row);
                                let mut group_actions = row![].spacing(6).align_y(Center);
                                let mut has_action = false;
                                if d.can_split_signal(g.ppm) {
                                    if let Some(click) = self.selected
                                        && let Some(cut) = d.signal_cut_at(click)
                                    {
                                        group_actions = group_actions.push(ghost(
                                            format!("Split at {cut:.4} ppm"),
                                            Msg::SplitSignalAt(click),
                                        ));
                                    }
                                    group_actions = group_actions.push(hint(
                                        ghost("Auto split", Msg::SplitSignal(g.ppm)),
                                        "Find a valley across the whole signal. To choose a gap, click between two picked lines on the plot.",
                                    ));
                                    has_action = true;
                                }
                                if let Some(next_ppm) = d.merge_next_target(g.ppm) {
                                    group_actions = group_actions.push(ghost(
                                        format!("Merge with {next_ppm:.2} ppm"),
                                        Msg::MergeNextSignal(g.ppm),
                                    ));
                                    has_action = true;
                                }
                                if d.adjusted_signals {
                                    group_actions = group_actions
                                        .push(ghost("Reset grouping", Msg::ResetSignalGrouping));
                                    has_action = true;
                                }
                                if has_action {
                                    items = items.push(group_actions.wrap());
                                }
                            }
                        }
                    } else {
                        items =
                            items.push(sub("Select a signal on the spectrum to inspect it here."));
                    }
                } else if !one {
                    items = items.push(hair()).push(title("Cross-peak detail"));
                    if let (Some(x), Some(y)) = (self.selected, self.indirect_selected) {
                        if let Some((parent, ratio)) = d.stronger_neighbor(x, y) {
                            items = items
                                .push(
                                    txt(
                                        format!(
                                            "Possible sidelobe · {ratio:.0}× stronger peak nearby"
                                        ),
                                        13.,
                                        WARN,
                                    )
                                    .font(MED),
                                )
                                .push(tool(
                                    Icon::Right,
                                    &format!(
                                        "Inspect {:.3} / {:.3} ppm",
                                        parent.x_ppm, parent.y_ppm
                                    ),
                                    Msg::Follow(self.active, parent.x_ppm, Some(parent.y_ppm)),
                                    false,
                                ));
                        } else if let Some(manual_text) =
                            d.format_manual_atoms(x, Some(y), self.molecule.as_ref())
                        {
                            items = items.push(
                                txt(format!("Assigned · {manual_text}"), 13., TEAL).font(MED),
                            );
                        } else if let Some(id) = self.linked_site(d, x, Some(y)) {
                            items = items.push(txt(
                                format!("Near the ¹H fit for {} (±0.015 ppm)", self.site_name(id)),
                                13.,
                                BLUE,
                            ));
                        }
                        if self.molecule.is_some() {
                            let assigned_ids = d.manual_assignments_at(x, Some(y));
                            let mut assign_row = row![].spacing(5).align_y(Center);
                            for atom_id in assigned_ids {
                                assign_row = assign_row.push(hint(
                                    button(
                                        txt(format!("{} ×", self.site_name(atom_id)), 12., TEAL)
                                            .font(MED),
                                    )
                                    .padding([4, 8])
                                    .style(|_, s| button::Style {
                                        background: Some(
                                            match s {
                                                button::Status::Hovered => color!(0xc5ede3),
                                                _ => TEAL_PALE,
                                            }
                                            .into(),
                                        ),
                                        text_color: TEAL,
                                        border: Border::default()
                                            .rounded(5)
                                            .width(1)
                                            .color(TEAL.scale_alpha(0.45)),
                                        ..Default::default()
                                    })
                                    .on_press(Msg::ClearManualAssignment(x, Some(y), atom_id)),
                                    "Remove this manual assignment",
                                ));
                            }
                            let on = self.assign_mode;
                            assign_row = assign_row.push(hint(
                                button(
                                    txt(
                                        if on {
                                            "Done assigning"
                                        } else {
                                            "Assign to atom"
                                        },
                                        12.,
                                        if on { WHITE } else { TEAL },
                                    )
                                    .font(MED),
                                )
                                .padding([5, 9])
                                .style(move |_, s| button::Style {
                                    background: Some(
                                        if on {
                                            match s {
                                                button::Status::Hovered => color!(0x006556),
                                                _ => TEAL,
                                            }
                                        } else {
                                            match s {
                                                button::Status::Hovered => TEAL_PALE,
                                                _ => PANEL,
                                            }
                                        }
                                        .into(),
                                    ),
                                    text_color: if on { WHITE } else { TEAL },
                                    border: Border::default()
                                        .rounded(5)
                                        .width(1)
                                        .color(TEAL.scale_alpha(if on { 0.85 } else { 0.35 })),
                                    ..Default::default()
                                })
                                .on_press(Msg::ToggleAssignMode),
                                "Click an atom on the structure to pin this cross-peak",
                            ));
                            items = items.push(assign_row.wrap());
                        }
                        items = items
                            .push(pair("Direct · F2", format!("{x:.4} ppm")))
                            .push(pair("Indirect · F1", format!("{y:.4} ppm")));
                        if let Some(apex) = d.cross.first() {
                            let (lo, hi) = plot::extrema(&d.spectrum, x, y);
                            let max = apex.height.abs();
                            if (d.raw.processed || d.settings.signed_2d)
                                && let Some(c) =
                                    d.cross.iter().find(|p| p.x_ppm == x && p.y_ppm == y)
                            {
                                let opposite = if c.height < 0. { hi } else { lo };
                                items = items.push(pair(
                                    "Apex / opposite",
                                    format!(
                                        "{:+.1}% / {:+.1}%",
                                        c.height * 100. / max,
                                        opposite * 100. / max
                                    ),
                                ));
                                if opposite.abs() > c.height.abs() * 0.25 {
                                    items = items.push(txt(
                                        "Strong opposite sign nearby. Check phase and overlap.",
                                        12.,
                                        WARN,
                                    ));
                                }
                            }
                            if shared.len() > 1 {
                                items = items.push(sub("Related picks · zoom to inspect"));
                                for &j in shared {
                                    let alt = &d.cross[j];
                                    if alt.x_ppm != x || alt.y_ppm != y {
                                        items = items.push(tool(
                                            Icon::Focus,
                                            &format!(
                                                "{:.3} / {:.3}   {:+.1}%{}",
                                                alt.x_ppm,
                                                alt.y_ppm,
                                                100. * alt.height / max,
                                                if d.stronger_neighbor(alt.x_ppm, alt.y_ppm)
                                                    .is_some()
                                                {
                                                    " · sidelobe?"
                                                } else {
                                                    ""
                                                }
                                            ),
                                            Msg::FocusPair(alt.x_ppm, alt.y_ppm),
                                            false,
                                        ));
                                    }
                                }
                            }
                        }
                        let nearby = self.nearby_1d(d, x, y);
                        if !nearby.is_empty() {
                            items = items.push(title("Nearby 1D lines"));
                            if nearby
                                .iter()
                                .any(|(i, _)| self.docs[*i].shared_carbon_window(y, d))
                            {
                                items = items.push(txt(
                                    "Shared HSQC window · multiple carbon candidates",
                                    12.,
                                    WARN,
                                ));
                            }
                            for (i, p) in nearby {
                                let other = &self.docs[i];
                                if other.shared_carbon_window(y, d) {
                                    items = items.push(tool(
                                        Icon::Right,
                                        &format!(
                                            "¹³C  {p:.3}   ·   {:.1}%   ·   {:+.3} ppm",
                                            other.carbon_height(p),
                                            y - p
                                        ),
                                        Msg::Follow(i, p, None),
                                        true,
                                    ));
                                    continue;
                                }
                                items = items.push(tool(
                                    Icon::Right,
                                    &format!(
                                        "{}   {:.3} ppm{}",
                                        self.docs[i].label(),
                                        p,
                                        self.docs[i]
                                            .group(p)
                                            .filter(|g| (g.ppm - p).abs() > 0.0005)
                                            .map_or(String::new(), |g| format!(
                                                "  ·  center {:.3}",
                                                g.ppm
                                            ))
                                    ),
                                    Msg::Follow(i, p, None),
                                    true,
                                ));
                            }
                            if self.docs.iter().any(|s| {
                                self.is_linked(s)
                                    && s.spectrum.axes.len() == 1
                                    && s.shared_carbon_window(y, d)
                            }) {
                                items=items.push(sub("¹³C height (% of max) · HSQC − 1D. Height alone cannot identify a site."));
                            }
                        }
                    } else {
                        items = items.push(sub("Select a cross-peak on the map or in the table."));
                    }
                    items=items.push(sub(if !d.raw.processed&&!d.settings.signed_2d{"Magnitude mode hides peak signs. Check processing before interpreting edited spectra."}else{"Apex and opposite sign are relative to the strongest pick. Opposite shows the largest opposite-sign value in a 7 × 7 point window."}));
                }
                if self.embedded && self.molecule.is_some() {
                    items = items.push(ghost("Use another structure…", Msg::Tab(Tab::Edit)));
                }
            }
            Tab::Edit => {
                items=items.push(sub("Type SMILES or paste a drawing from ReShiki. The current fit stays in place while you edit."))
                  .push(text_input("SMILES",&self.draft).id("structure-input").on_input(Msg::Input).on_submit(Msg::ApplyStructure).padding(9).size(14))
                  .push(primary("Use structure",Msg::ApplyStructure).width(Fill))
                  .push(tool(Icon::Paste,"Paste from clipboard",Msg::Paste,false))
                  .push(ghost("Clear structure",Msg::ClearStructure));
            }
            Tab::Mixture => {
                if let Some(m) = &d.mixture {
                    let fit = &m.fit;
                    let detected = fit.components.iter().filter(|c| c.scale.is_some()).count();
                    items = items.push(pair("Detected references",format!("{detected} of {}",m.names.len())))
                        .push(pair("Relative residual",format!("{:.2}%",100.*fit.relative_error)))
                        .push(sub("Choose a reference in Simulation to see its contribution in green. The residual always uses the total fit."));
                    if let Some(i) = self.component {
                        items = items.push(tool(
                            Icon::Focus,
                            &format!("Hide {}", shorten(&m.names[i], 22)),
                            Msg::SeeComponent(i),
                            true,
                        ));
                    }
                    let mut coupled = m
                        .systems
                        .iter()
                        .enumerate()
                        .filter(|(_, s)| !s.couplings.is_empty())
                        .map(|(i, _)| i);
                    let single = coupled.next().filter(|_| coupled.next().is_none());
                    if let Some(i) = self.component.or(single)
                        && !m.systems[i].couplings.is_empty()
                    {
                        let refined = fit.refinement.as_ref().and_then(|r| r.systems[i].as_ref());
                        let system = refined.unwrap_or(&m.systems[i]);
                        let labels = &m.site_labels[i];
                        items = items
                            .push(hair())
                            .push(title(shorten(&m.names[i], 34)))
                            .push(sub(
                                if refined.is_some()
                                    && fit.refinement.as_ref().is_some_and(|r| r.adjusted)
                                {
                                    "Signed J (Hz) · provisional refinement"
                                } else {
                                    "Signed J (Hz) · fixed in this reference fit"
                                },
                            ));
                        for j in &system.couplings {
                            items = items.push(pair(
                                &format!(
                                    "{} – {}",
                                    shorten(&labels[j.a], 10),
                                    shorten(&labels[j.b], 10)
                                ),
                                format!("{:+.2}", j.hz),
                            ));
                        }
                        let component = &fit.components[i];
                        if component.scale.is_some() {
                            let mut sites = iced::widget::Row::new().spacing(4);
                            for (spin, label) in system.spins.iter().zip(labels) {
                                let ppm = if refined.is_some() {
                                    spin.ppm
                                } else {
                                    spin.ppm + component.shift_ppm
                                };
                                sites = sites.push(hint(
                                    ghost(shorten(label, 8), Msg::Inspect(ppm)),
                                    format!("Zoom to {ppm:.4} ppm"),
                                ));
                            }
                            items = items.push(sub("Zoom to a site")).push(sites.wrap());
                        }
                    }
                    items = items.push(hair()).push(title("Where the traces differ"));
                    if m.differences.is_empty() {
                        items = items.push(sub("No distinct difference above the display threshold. Check weak peaks at higher gain."));
                    } else {
                        items=items.push(sub("Select a region to zoom. Positive values mean the measured line is higher."));
                        for &(p, frac) in &m.differences {
                            items = items.push(
                                button(
                                    row![
                                        icon(Icon::Focus, BLUE, 14.),
                                        num(format!("{p:.4} ppm")),
                                        gap(),
                                        txt(format!("{frac:+.2}%"), 13., RED).font(NUM_FONT)
                                    ]
                                    .align_y(Center)
                                    .spacing(9),
                                )
                                .width(Fill)
                                .padding([6, 8])
                                .style(flat(self.selected == Some(p)))
                                .on_press(Msg::SeeDifference(p)),
                            );
                        }
                    }
                    items=items.push(sub("Up to five maxima, 8 Hz apart, above both 5× noise and 0.5% of measured peak height."))
                       .push(hair()).push(title("Check before refitting"))
                       .push(sub("For a common shift, check the reference. For opposite lobes around most lines, check phase."))
                       .push(row![ghost("Reference…", Msg::Tab(Tab::Reference)),ghost("Process…",Msg::Tab(Tab::Process))].spacing(8))
                       .push(sub("For an extra pattern, add a candidate to your JSON library and choose Change library."));
                }
            }
            Tab::Review => {
                if let Some(a) = &d.analysis {
                    if let Some(m) = self.molecule.as_ref().filter(|m| !m.conformers.is_empty()) {
                        let mut checks = a.geometry_review(m, &d.spectrum.axes[0]);
                        if !checks.is_empty() {
                            checks.sort_by_key(|c| {
                                (!c.review, c.pairs != 1, c.expected_hz.is_none())
                            });
                            items = items
                                .push(title("Karplus · vicinal ³J"))
                                .push(sub("Fitted |J| and the 3D estimate in Hz. Geometry can also influence the fit. This checks consistency only."));
                            for c in checks
                                .iter()
                                .filter(|c| c.expected_hz.is_some() && c.pairs == 1)
                                .take(4)
                            {
                                let [u, v] = c
                                    .sites
                                    .map(|i| crate::simulation::site_label(self, &a.prediction, i));
                                let color = if c.review { WARN } else { INK };
                                items = items
                                    .push(
                                        row![
                                            txt(format!("{u}–{v}"), 14., color).font(MED),
                                            gap(),
                                            num(format!(
                                                "{:.2} vs {:.2} Hz",
                                                c.fitted_hz.abs(),
                                                c.expected_hz.unwrap()
                                            ))
                                            .color(color)
                                        ]
                                        .align_y(Center),
                                    )
                                    .push(sub(&c.note).color(if c.review { WARN } else { MUTED }));
                            }
                            let shown = checks
                                .iter()
                                .filter(|c| c.expected_hz.is_some() && c.pairs == 1)
                                .count()
                                .min(4);
                            if shown == 0 {
                                items = items.push(sub(
                                    "No mapped single H–C–C–H pair with usable 3D coordinates.",
                                ));
                            }
                            if checks.len() > shown {
                                items = items.push(sub(if checks.len() == 1 {
                                    "Exclusion detail in the analysis report.".into()
                                } else {
                                    format!(
                                        "All {} couplings and exclusions in the analysis report.",
                                        checks.len()
                                    )
                                }));
                            }
                            items = items.push(hair());
                        }
                    } else if d.spectrum.axes[0].nucleus == "1H"
                        && !a.fit.system.couplings.is_empty()
                    {
                        items = items.push(sub("For a Karplus check, load a 3D MOL with hydrogen positions. A flat drawing leaves the torsion unknown."));
                    }
                    if let Some(alt) = a.fit.methylene_alternative {
                        let site = |i| crate::simulation::site_label(self, &a.prediction, i);
                        let cell = |v: String| num(v).width(78).align_x(iced::Right);
                        items=items.push(title("Compare |J| · Hz"))
                            .push(sub("Four opposite-sign trials agree on magnitudes. The two vicinal J signs differ in each trial."))
                            .push(row![sub("Pair").width(Fill),sub("Current").width(78).align_x(iced::Right),sub("Trial").width(78).align_x(iced::Right)].align_y(Center))
                            .push(hair());
                        for (edge, value) in a.fit.system.couplings.iter().zip(alt.magnitude_hz) {
                            items = items.push(
                                row![
                                    txt(format!("{}–{}", site(edge.a), site(edge.b)), 13., INK)
                                        .width(Fill),
                                    cell(format!("{:.2}", edge.hz.abs())),
                                    cell(format!("{value:.2}")).color(BLUE)
                                ]
                                .align_y(Center),
                            );
                        }
                        items=items.push(hair())
                            .push(pair("Local RMS · noise units", format!("{:.2} → {:.2}", alt.profile_rms[0],alt.profile_rms[1])))
                            .push(pair("Trial linewidth", format!("{:.2} Hz", alt.linewidth_hz)))
                            .push(pair("Largest spread", if alt.max_spread_hz<0.01 {"<0.01 Hz".into()} else {format!("{:.2} Hz",alt.max_spread_hz)}))
                            .push(sub("RMS compares the refitted starting signs with the best trial. CH₂ and CH carry equal weight. Spread covers four trials. Shared bias can remain."))
                            .push(sub("Signs unresolved · plot and fitted values unchanged.").color(WARN))
                            .push(hair());
                    }
                    items=items.push(title(if a.local_error.is_some(){a.local_title()}else if a.conflict(){"Poor match"}else if a.unresolved_protons(){"Check ¹H overlap"}else{"Provisional assignments"}))
                       .push(sub("Lower residual means closer agreement. No universal threshold establishes a structure."))
                       .push(sub("Local residual compares residual and measured L2 norms within ±20 Hz. Overlap, phase and line shape can all increase it. The fit does not establish identity."))
                       .push(pair("Residual · full trace",format!("{:.1}%",a.fit.relative_error*100.)))
                       .push(pair("Fitted windows · ±20 Hz",a.fit.site_error.map_or_else(||"–".into(),|e|format!("{:.1}%",100.*e))))
                       .push(sub("Fitted windows include supported sites only. Overlapping points count once. The full trace includes solvent and unassigned signals."))
                       .push(pair("Fit evaluations",a.fit.evaluations.to_string()));
                    if let Some(error) = a.local_error {
                        items = items.push(pair(
                            "Local fit · starts ±22 Hz",
                            format!("{:.2}%", error * 100.),
                        ));
                    }
                    if a.fit.clustered {
                        let key = (0..a.prediction.atom_ids.len())
                            .map(|i| {
                                format!(
                                    "{} = {}",
                                    i + 1,
                                    crate::simulation::site_label(self, &a.prediction, i)
                                )
                            })
                            .collect::<Vec<_>>()
                            .join(" · ");
                        items = items.push(sub(format!("Cluster site numbers    {key}")));
                    }
                    for warning in &a.fit.warnings {
                        items = items.push(sub(warning).color(WARN))
                    }
                    if let Ok(c) = &a.checks {
                        for ev in &c.evidence {
                            items = items
                                .push(hair())
                                .push(title(format!("{:?} evidence", ev.experiment)))
                                .push(sub(format!(
                                    "{} supported   ·   {} missing   ·   {} extra",
                                    ev.matched,
                                    ev.missing.len(),
                                    ev.unexplained.len()
                                )));
                            for (label, signals) in
                                [("Missing", &ev.missing), ("Extra", &ev.unexplained)]
                            {
                                for (x, y) in signals {
                                    let detail = y.map_or_else(
                                        || format!("{x:.3} ppm"),
                                        |y| format!("{x:.3} / {y:.3} ppm"),
                                    );
                                    items = items.push(pair(label, detail))
                                }
                            }
                        }
                        for w in &c.warnings {
                            items = items.push(sub(w).color(WARN))
                        }
                    } else if let Err(e) = &a.checks {
                        items = items.push(sub(e).color(WARN))
                    }
                    items = items.push(ghost("Compare other structures…", Msg::Compare));
                } else {
                    items = items.push(sub("Fit a structure to review its evidence."))
                }
            }
            _ => items = self.advanced(d),
        }
        let mut panel = column![
            container(header).padding([0, 14]).center_y(45).width(Fill),
            hair(),
            scrollable(items.padding(Padding::new(18.).right(20))).height(Fill)
        ];
        if self.tab == Tab::Process && !self.background {
            let changed = self.processing_changed(d);
            let mut buttons = row![].align_y(Center).spacing(8);
            if changed || self.phase_preview.is_some() {
                buttons = buttons.push(ghost("Discard", Msg::DiscardProcessing));
            }
            buttons = buttons.push(
                primary("Apply changes", Msg::Apply(false))
                    .on_press_maybe(changed.then_some(Msg::Apply(false)))
                    .width(Fill),
            );
            let mut actions = column![].spacing(8);
            if changed
                && (d.analysis.is_some()
                    || d.mixture.is_some()
                    || d.provisional.is_some()
                    || d.custom_ranges && !d.regions.is_empty())
            {
                actions = actions.push(sub(
                    "Reprocessing clears the fit and integrals. Undo restores them.",
                ));
            }
            actions = actions.push(buttons);
            if d.spectrum.axes.len() == 1 {
                let batch_targets = self.batch_processing_targets();
                if batch_targets.len() > 1 {
                    let clears_peers = batch_targets.iter().any(|&i| {
                        i != self.active
                            && self.docs.get(i).is_some_and(|p| {
                                p.analysis.is_some()
                                    || p.mixture.is_some()
                                    || p.provisional.is_some()
                                    || (p.custom_ranges && !p.regions.is_empty())
                            })
                    });
                    if clears_peers {
                        actions = actions.push(sub(
                            "Batch apply also clears fits and custom integrals on updated peer spectra. Undo restores all.",
                        ));
                    }
                    let batch_label = if !self.overlays.is_empty() {
                        format!("Apply to {} compared spectra", batch_targets.len())
                    } else {
                        format!("Apply to all {} {} spectra", batch_targets.len(), d.label())
                    };
                    actions = actions.push(hint(
                        button(
                            txt(batch_label, 12., BLUE)
                                .font(MED)
                                .align_x(Center)
                                .width(Fill),
                        )
                        .padding([6, 10])
                        .style(flat(false))
                        .width(Fill)
                        .on_press(Msg::BatchApplyProcessing),
                        "Propagate compatible processing settings to matching 1D spectra in one undoable batch (preserves each spectrum's shift unless edited)",
                    ));
                }
            }
            panel = panel.push(hair()).push(actions.padding([12, 18]));
        }
        container(panel)
            .width(width)
            .height(Fill)
            .style(surface(WHITE))
            .into()
    }
}
