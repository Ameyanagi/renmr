use super::*;
use iced::widget::column;
use renmr::{spin::heteronuclear::Evidence, structure::Molecule};

fn isotope(n: &str) -> &'static str {
    match n {
        "1H" => "¹H",
        "19F" => "¹⁹F",
        "31P" => "³¹P",
        _ => unreachable!(),
    }
}

impl Workspace {
    pub(super) fn coupling_inspector<'a>(&'a self, d: &'a Document, m: &'a Molecule) -> El<'a> {
        let axis = &d.spectrum.axes[0];
        let mut controls = column![].spacing(8);
        let model = match d.coupling_model(m) {
            Ok(model) => model,
            Err(e) => {
                return column![
                    txt("Heteronuclear fit", 14., INK).font(MED),
                    sub(e).color(WARN),
                    ghost("Change structure…", Msg::Tab(Tab::Edit))
                ]
                .spacing(8)
                .into();
            }
        };
        let fit = d.coupled.result.as_deref();
        let missing_window = model.requires_window && d.visible_samples().len() == axis.points;
        let active = model
            .passive_nuclei
            .iter()
            .any(|n| !d.coupled.excluded.contains(n));
        controls = controls.push(
            row![
                title(if axis.nucleus == "1H" {
                    "Hydride coupling"
                } else {
                    "Heteronuclear fit"
                }),
                gap(),
                sub(format!(
                    "Observe {} × {}",
                    isotope(&axis.nucleus),
                    model.active.spins[0].count
                ))
            ]
            .align_y(Center),
        );
        let mut partners = row![sub("Assume coupled")].align_y(Center).spacing(12);
        for (g, n) in model.passive.iter().zip(&model.passive_nuclei) {
            partners = partners.push(check(
                &format!("{} × {}", isotope(n), g.count),
                !d.coupled.excluded.contains(n),
                Msg::Partner(n),
                BLUE,
            ));
        }
        controls = controls.push(partners);
        if !active {
            controls = controls.push(
                sub("No active partners. A decoupled trace cannot measure these splittings.")
                    .color(WARN),
            );
        } else if missing_window {
            controls = controls.push(
                sub("Zoom to the complete hydride multiplet with a little baseline on each side.")
                    .color(WARN),
            );
        } else {
            let mut actions = row![
                primary(
                    if fit.is_none() {
                        "Fit visible range"
                    } else {
                        "Refit visible range"
                    },
                    Msg::FitCoupled
                )
                .padding([8, 12])
                .width(150)
            ]
            .align_y(Center)
            .spacing(4);
            if self.sheet != Sheet::Couplings {
                actions = actions.push(ghost("Show details", Msg::Sheet(Sheet::Couplings)));
            }
            controls = controls.push(actions);
        }
        if let Some(r) = fit {
            let ok = r.fit.evidence == Evidence::Resolved;
            let mut head = row![
                txt(r.label(), 14., if ok { INK } else { WARN }).font(MED),
                gap()
            ]
            .align_y(Center);
            if r.fit.evidence != Evidence::NoSignal {
                head = head.push(num(format!("{:.2}% residual", r.fit.relative_error * 100.)));
            }
            controls = controls.push(hair()).push(head);
            if !r.visible(d) {
                controls = controls.push(ghost("Return to fitted range", Msg::FittedWindow));
            }
            if !ok && let Some(w) = r.fit.warnings.last() {
                controls = controls.push(sub(w).color(WARN));
            }
        }
        controls=controls.push(sub("Check decoupling and peak overlap. Splitting alone cannot identify the partner or the sign of J."));
        if m.atoms
            .iter()
            .any(|a| renmr::structure::is_metal(&a.element))
        {
            controls = controls.push(
                sub("Metal isotope couplings are omitted and could give the same pattern.")
                    .color(WARN),
            );
        }
        controls.into()
    }

    pub(super) fn coupled_view<'a>(&'a self, d: &'a Document, w: f32) -> El<'a> {
        let Some(m) = &self.molecule else {
            return container(sub(
                "Paste a drawing or enter a SMILES structure to model a coupled window.",
            ))
            .padding(12)
            .into();
        };
        let mut content = column![].spacing(8);
        let Some(r) = d.coupled.result.as_deref() else {
            match d.coupling_model(m) {
                Err(e) => content = content.push(sub(e)),
                Ok(model) => {
                    content=content.push(title("Fit one resolved environment"))
                        .push(sub("Zoom to the entire pattern. Clear any decoupled partner, then choose Fit visible range. The fit compares the coupled pattern with an unsplit line."));
                    for note in model.warnings {
                        content = content.push(sub(note));
                    }
                }
            }
            return scrollable(container(content).padding([8, 16])).into();
        };
        let axis = &d.spectrum.axes[0];
        let f = &r.fit;
        let mut head = row![
            title(r.label()),
            sub(format!(
                "{}   {:.3} to {:.3} ppm",
                isotope(&axis.nucleus),
                axis.ppm(r.window.start),
                axis.ppm(r.window.end - 1)
            ))
        ]
        .align_y(Center)
        .spacing(15);
        if f.poor_window {
            head = head.push(sub(format!("{:.2}% residual", 100. * f.relative_error)).color(WARN));
        } else if f.evidence != Evidence::NoSignal {
            head = head
                .push(num(format!("δ {:.4}", f.system.spins[0].ppm)))
                .push(num(format!("FWHM {:.2} Hz", f.system.linewidth_hz)));
        }
        content = content.push(head.wrap()).push(hair());
        for (i, &n) in r.model.passive_nuclei.iter().enumerate() {
            let label = format!(
                "{} – {}   × {}",
                isotope(&axis.nucleus),
                isotope(n),
                r.model.passive[i].count
            );
            let mut line = row![txt(label, 13., INK).font(MED).width(124)]
                .align_y(Center)
                .spacing(16);
            if let Some(j) = r.groups.iter().position(|&g| g == i) {
                let hz = f.passive[j].couplings[0].1.abs();
                if f.poor_window {
                    line = line.push(sub("Coupling withheld · check the fitted range").color(WARN));
                } else if f.evidence == Evidence::NoSignal || hz == 0. {
                    line = line.push(sub("No resolved splitting").color(WARN));
                } else {
                    line = line.push(num(format!("|J| {hz:.2} Hz")).width(134));
                    if let Some(sd) = f.passive_sd_hz[j][0] {
                        line = line.push(sub(if sd < 0.01 {
                            "Local SE <0.01 Hz".into()
                        } else {
                            format!("Local SE {sd:.2} Hz")
                        }));
                    } else {
                        line = line.push(sub("Candidate only · unresolved").color(WARN));
                    }
                }
            } else {
                line = line.push(sub("Excluded as decoupled"));
            }
            content = content.push(line.wrap());
        }
        if !r.visible(d) {
            content=content.push(sub("Overlay hidden outside fitted range. Return to that range to compare the curves.").color(WARN));
        }
        if f.passive_sd_hz.iter().flatten().any(Option::is_some) {
            content=content.push(sub("Local SE describes precision within this model. It excludes assignment and processing errors."));
        }
        for note in f.warnings.iter().chain(&r.model.warnings) {
            content = content.push(sub(note));
        }
        scrollable(container(content).width(w - 18.).padding([8, 16])).into()
    }
}
