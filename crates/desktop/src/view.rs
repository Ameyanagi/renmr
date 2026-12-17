//! The measured trace stays in place as the chemist changes tools.
use crate::plot::Tool;
use crate::{
    NUM_FONT, UI_FONT,
    icons::{Icon, IconArt},
    lens::Lens,
    molecule, plot,
    work::*,
};
use iced::{
    Border, Center, Color, Element, Fill, Font, Length, Padding, Right, Size, Theme, color, font,
    widget::{
        Column, Row, Space, button, canvas, column, container, mouse_area, opaque, pin, responsive,
        row, scrollable, stack, text, text_input, tooltip,
    },
};
mod advanced;
mod coupled;
mod inspector;
mod recording;
mod sheet;
mod simulation;

pub(super) const INK: Color = color!(0x202939);
const MUTED: Color = color!(0x586779);
const LINE: Color = color!(0xdfe4ec);
const PANEL: Color = color!(0xf6f8fb);
const WHITE: Color = Color::WHITE;
const BLUE: Color = color!(0x245eea);
const PALE: Color = color!(0xeaf1ff);
const TEAL: Color = color!(0x007c69);
const TEAL_PALE: Color = color!(0xdff5ef);
const WARN: Color = color!(0x864607);
const RED: Color = color!(0xb43145);
const VIOLET: Color = color!(0x8051bb);
const MED: Font = Font {
    weight: font::Weight::Medium,
    ..UI_FONT
};
const BOLD: Font = Font {
    weight: font::Weight::Bold,
    ..UI_FONT
};
type El<'a> = Element<'a, Msg>;
// Both panes must show the same prediction or the same reason it failed.
type ModelView<'a> = Result<Option<&'a renmr::structure::Prediction>, &'a str>;
fn txt<'a>(v: impl Into<String>, size: f32, c: Color) -> iced::widget::Text<'a> {
    text(v.into()).font(UI_FONT).size(size).color(c)
}
fn sub<'a>(v: impl Into<String>) -> iced::widget::Text<'a> {
    txt(v, 12., MUTED)
}
fn title<'a>(v: impl Into<String>) -> iced::widget::Text<'a> {
    txt(v, 15., INK).font(MED)
}
fn num<'a>(v: impl Into<String>) -> iced::widget::Text<'a> {
    txt(v, 12., INK).font(NUM_FONT)
}
fn shorten(v: &str, n: usize) -> String {
    if v.chars().count() > n {
        format!("{}…", v.chars().take(n - 1).collect::<String>())
    } else {
        v.to_owned()
    }
}
fn solvent(v: &str) -> String {
    v.replace("CDCl3", "CDCl₃")
        .replace("DMSO-d6", "DMSO-d₆")
        .replace("D2O", "D₂O")
        .replace("CD3", "CD₃")
}
fn gap() -> Space {
    Space::new().width(Fill)
}
fn surface(bg: Color) -> impl Fn(&Theme) -> container::Style {
    move |_| container::Style::default().background(bg)
}
fn hair<'a>() -> El<'a> {
    container(Space::new())
        .height(1)
        .width(Fill)
        .style(surface(LINE))
        .into()
}
fn divider<'a>(height: Length) -> El<'a> {
    container(Space::new())
        .width(1)
        .height(height)
        .style(surface(LINE))
        .into()
}
fn sep<'a>() -> El<'a> {
    container(divider(Length::Fixed(18.)))
        .padding([0, 5])
        .into()
}
fn icon<'a>(i: Icon, c: Color, n: f32) -> El<'a> {
    canvas(IconArt(i, c)).width(n).height(n).into()
}
fn hint<'a>(content: impl Into<El<'a>>, tip: impl Into<String>) -> El<'a> {
    tooltip(
        content,
        container(txt(tip, 12., WHITE)).padding([6, 9]).style(|_| {
            container::Style::default()
                .background(INK)
                .border(Border::default().rounded(4))
        }),
        tooltip::Position::Bottom,
    )
    .gap(5)
    .delay(iced::time::Duration::from_millis(400))
    .into()
}
fn flat(active: bool) -> impl Fn(&Theme, button::Status) -> button::Style {
    move |_, status| {
        let fill = match status {
            button::Status::Pressed => color!(0xdce6f9),
            button::Status::Hovered if !active => color!(0xeef1f6),
            _ if active => PALE,
            _ => Color::TRANSPARENT,
        };
        button::Style {
            background: Some(fill.into()),
            text_color: if active { BLUE } else { INK },
            border: Border::default().rounded(5),
            ..Default::default()
        }
    }
}
fn ghost<'a>(v: impl Into<String>, m: Msg) -> iced::widget::Button<'a, Msg> {
    button(txt(v, 13., INK).font(MED))
        .padding([6, 9])
        .on_press(m)
        .style(flat(false))
}
fn tool<'a>(i: Icon, v: &str, m: Msg, on: bool) -> iced::widget::Button<'a, Msg> {
    let c = if on { BLUE } else { INK };
    let mut contents = row![icon(i, c, 16.)].align_y(Center).spacing(6);
    if !v.is_empty() {
        contents = contents.push(txt(v, 13., c).font(MED))
    }
    button(contents).padding([7, 8]).style(flat(on)).on_press(m)
}
fn auto_icon<'a>(action: Msg, automatic: bool, tip: impl Into<String>) -> El<'a> {
    let color = if automatic { MUTED } else { BLUE };
    hint(
        button(icon(Icon::Auto, color, 17.))
            .padding(5)
            .style(flat(false))
            .on_press_maybe((!automatic).then_some(action)),
        tip,
    )
}
fn primary<'a>(label: &str, action: Msg) -> iced::widget::Button<'a, Msg> {
    button(txt(label, 13., WHITE).font(MED).align_x(Center).width(Fill))
        .style(|_, s| button::Style {
            text_color: WHITE,
            background: Some(
                match s {
                    button::Status::Hovered => color!(0x1c4fcc),
                    button::Status::Pressed => color!(0x133da6),
                    button::Status::Disabled => MUTED,
                    _ => BLUE,
                }
                .into(),
            ),
            border: Border::default().rounded(6),
            ..Default::default()
        })
        .padding([10, 13])
        .on_press(action)
}
fn check<'a>(name: &str, active: bool, action: Msg, c: Color) -> El<'a> {
    let mark = container(if active {
        icon(Icon::Check, WHITE, 10.)
    } else {
        Space::new().into()
    })
    .center(14)
    .style(move |_| {
        container::Style::default()
            .background(if active { c } else { WHITE })
            .border(Border::default().rounded(3).width(1).color(if active {
                c
            } else {
                color!(0xa8b3c4)
            }))
    });
    button(
        row![mark, txt(name, 12., if active { INK } else { MUTED })]
            .align_y(Center)
            .spacing(6),
    )
    .padding([6, 5])
    .style(flat(false))
    .on_press(action)
    .into()
}
fn status_text<'a>(s: &str) -> El<'a> {
    let c = if s.starts_with("Assigning ")
        || s.starts_with("Assigned ")
        || s.starts_with("Copied ")
        || s.starts_with("Value fixed ")
        || s.starts_with("Value free ")
        || s.starts_with("Click a signal,")
    {
        TEAL
    } else if !s.contains("failed")
        && (s.starts_with("Opened")
            || s.starts_with("Fit complete")
            || s.starts_with("Example")
            || s.ends_with("restored")
            || s.starts_with("Screened")
            || s.starts_with("Spectrum updated")
            || s.starts_with("Applied processing")
            || s.starts_with("Comparing ")
            || s.starts_with("Cleared spectrum")
            || s.starts_with("Unassigned")
            || s.starts_with("Reassigned")
            || s.starts_with("Cleared manual")
            || s.starts_with("SI check"))
    {
        MUTED
    } else {
        WARN
    };
    txt(s, 12., c).into()
}
fn sample_group(d: &Document) -> String {
    let path = d
        .name
        .rsplit_once("/pdata/")
        .map_or(d.name.as_str(), |(a, _)| a);
    path.rsplit_once('/')
        .map_or_else(String::new, |(a, _)| a.to_owned())
}
fn sample(d: &Document) -> String {
    let mut parts = d.name.rsplit('/');
    let name = parts.next().unwrap_or_default();
    if let Some("pdata") = parts.next() {
        format!("{} · processed {name}", parts.next().unwrap_or("Bruker"))
    } else {
        name.to_string()
    }
}
impl Workspace {
    pub fn view(&self) -> El<'_> {
        responsive(move |size| self.layout(size)).into()
    }
    fn layout(&self, size: Size) -> El<'_> {
        let narrow = size.width < 1000.;
        let left = if narrow { 10 } else { 17 };
        let current = self.docs.get(self.active);
        let mut head = row![
            icon(Icon::Wave, BLUE, 23.),
            txt("ReNMR", 18., INK).font(BOLD),
            sep(),
            button(
                row![
                    icon(Icon::Folder, INK, 17.),
                    txt("Open", 13., INK).font(MED),
                    icon(Icon::Down, MUTED, 11.)
                ]
                .align_y(Center)
                .spacing(6)
            )
            .on_press(Msg::OpenMenu(Some(Menu::Open)))
            .padding([7, 8])
            .style(flat(self.menu == Some(Menu::Open)))
        ]
        .spacing(7)
        .align_y(Center);
        if let Some(d) = current {
            head = head.push(sep());
            let multiple = self.docs.len() > 1;
            let group = sample_group(d);
            let caption = if multiple && !group.is_empty() {
                group.rsplit('/').next().unwrap().to_owned()
            } else {
                sample(d)
            };
            let mut name =
                row![txt(shorten(&caption, if narrow { 16 } else { 27 }), 15., INK).font(MED)]
                    .align_y(Center)
                    .spacing(5);
            if multiple {
                name = name.push(icon(Icon::Down, INK, 12.));
            }
            head = head.push(hint(
                button(name)
                    .on_press(if multiple {
                        Msg::OpenMenu(Some(Menu::Switcher))
                    } else {
                        Msg::Tab(Tab::Experiments)
                    })
                    .style(flat(false))
                    .padding([5, 4]),
                format!("{}  ·  Switch experiment", d.name),
            ));
            if self.demo && !narrow {
                head = head.push(sub("Example"))
            }
            if multiple {
                let compact = size.width < 1130. || self.docs.len() > 4;
                for (i, doc) in self
                    .docs
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| !compact || *i == self.active)
                {
                    let active = self.active == i;
                    let caption = shorten(&sample(doc), if compact { 18 } else { 11 });
                    head = head.push(hint(
                        button(txt(caption, 13., if active { BLUE } else { MUTED }).font(MED))
                            .padding([6, 9])
                            .style(flat(active))
                            .on_press(if compact {
                                Msg::OpenMenu(Some(Menu::Switcher))
                            } else {
                                Msg::Switch(i)
                            }),
                        doc.name.clone(),
                    ));
                }
            }
            if !narrow && self.busy.is_none() {
                head = head.push(sub(format!(
                    "{}   {:.2} MHz    {}",
                    if multiple { String::new() } else { d.label() },
                    d.spectrum.axes[0].frequency_mhz,
                    solvent(&d.spectrum.solvent)
                )));
            }
            head = head.push(gap());
            if let Some(busy) = self.busy {
                head = head.push(sub(busy)).push(ghost("Cancel", Msg::Cancel));
            }
            for (redo, icon, verb, msg) in [
                (false, Icon::Undo, "Undo", Msg::Restore),
                (true, Icon::Redo, "Redo", Msg::Redo),
            ] {
                if let Some(tip) = self.history_tip(redo) {
                    head = head.push(hint(
                        tool(icon, if size.width > 1210. { verb } else { "" }, msg, false),
                        tip,
                    ));
                }
            }
            head = head
                .push(hint(
                    tool(
                        Icon::Spectra,
                        if size.width > 1150. {
                            "Experiments"
                        } else {
                            ""
                        },
                        Msg::Tab(Tab::Experiments),
                        self.tab == Tab::Experiments && !self.closed,
                    ),
                    "Experiments, overlays and acquisition",
                ))
                .push(hint(
                    tool(
                        Icon::Help,
                        "",
                        Msg::Tab(Tab::Help),
                        self.tab == Tab::Help && !self.closed,
                    ),
                    "Fitting tutorial and keyboard shortcuts   ?",
                ))
                .push(sep())
                .push(tool(
                    Icon::Upload,
                    "Export",
                    Msg::OpenMenu(Some(Menu::Export)),
                    self.menu == Some(Menu::Export),
                ))
                .push(hint(
                    tool(Icon::Side, "", Msg::Panel, self.closed),
                    "Toggle inspector   Cmd+B / Ctrl+B",
                ));
        } else {
            head = head.push(gap());
            for (redo, icon, verb, msg) in [
                (false, Icon::Undo, "Undo", Msg::Restore),
                (true, Icon::Redo, "Redo", Msg::Redo),
            ] {
                if let Some(tip) = self.history_tip(redo) {
                    head = head.push(hint(
                        tool(icon, if size.width > 1210. { verb } else { "" }, msg, false),
                        tip,
                    ));
                }
            }
            if self.embedded {
                head = head.push(tool(Icon::Edit, "Edit drawing", Msg::EditDrawing, false));
            }
        }
        let bar = container(head)
            .height(51)
            .center_y(51)
            .width(Fill)
            .padding([0, left])
            .style(surface(PANEL));
        let mut base = column![bar, hair()];
        if let Some(d) = current {
            let side = if self.closed {
                0.
            } else if self.large_structure && self.molecule.is_some() && self.tab == Tab::Structure
            {
                (size.width * 0.4)
                    .clamp(295., 628.)
                    .min((size.width - 760.).max(295.))
            } else {
                (size.width * 0.26).clamp(295., 386.)
            };
            let w = size.width - side;
            let mut work = column![self.toolbar(d, w), hair()];
            let phase_mode =
                self.tab == Tab::Process && !self.closed && d.can_phase_1d && !self.background;
            let preview = self
                .phase_preview
                .as_deref()
                .filter(|_| self.tab == Tab::Process && !self.closed);
            let mixture = d
                .mixture
                .as_deref()
                .filter(|_| self.sheet == Sheet::Simulation);
            let part = mixture
                .zip(self.component)
                .filter(|_| preview.is_none() && !self.hide_simulation);
            let coupled = d
                .coupled
                .result
                .as_ref()
                .filter(|_| self.sheet == Sheet::Couplings);
            let isolated = d
                .isolated
                .as_deref()
                .filter(|_| self.sheet == Sheet::Simulation);
            let traces = if self.sheet == Sheet::Couplings {
                coupled.and_then(|x| x.traces(d))
            } else if let Some(r) = isolated {
                Some((&r.simulated, &r.residual))
            } else {
                mixture
                    .map(|m| (&m.fit.simulated, &m.fit.residual))
                    .or_else(|| {
                        d.analysis
                            .as_ref()
                            .map(|a| (&a.fit.simulated, &a.fit.residual))
                    })
                    .or_else(|| {
                        d.provisional
                            .as_ref()
                            .filter(|p| !p.groups.is_empty())
                            .map(|p| (&p.simulated, &p.residual))
                    })
            };
            // Reserve the legend while phasing so the first preview does not
            // move or recreate the canvas under an active drag.
            let has_overlays = !self.overlays.is_empty() && d.spectrum.axes.len() == 1;
            if phase_mode
                || d.difference.is_some()
                || has_overlays
                || traces.is_some()
                || preview.is_some()
            {
                let mut layers = row![
                    container(Space::new())
                        .width(17)
                        .height(2)
                        .style(surface(INK)),
                    txt(
                        if preview.is_some() {
                            "Applied".into()
                        } else if d.difference.is_some() {
                            "Difference".into()
                        } else if has_overlays {
                            shorten(&self.trace_label_for(self.active), 16)
                        } else {
                            "Measured".into()
                        },
                        12.,
                        INK
                    )
                    .font(MED)
                ]
                .align_y(Center)
                .spacing(9);
                if traces.is_some() && preview.is_none() {
                    layers = layers
                        .push(check(
                            if coupled.is_some() {
                                "Window fit"
                            } else if isolated.is_some() {
                                "Fit + unassigned lines"
                            } else if mixture.is_some() {
                                "Mixture fit"
                            } else if d.provisional.is_some() {
                                "Provisional fit"
                            } else {
                                "Fitted trace"
                            },
                            !self.hide_simulation,
                            Msg::Simulation,
                            BLUE,
                        ))
                        .push(check(
                            "Residual",
                            !self.hide_residual,
                            Msg::ShowResidual,
                            RED,
                        ));
                }
                if let Some((m, i)) = part {
                    layers = layers.push(check(
                        &shorten(&m.names[i], 17),
                        true,
                        Msg::SeeComponent(i),
                        plot::COMPONENT,
                    ));
                }
                if preview.is_some() {
                    layers = layers
                        .push(
                            container(Space::new())
                                .width(17)
                                .height(2)
                                .style(surface(plot::PREVIEW)),
                        )
                        .push(
                            txt(
                                match self.correction_view {
                                    CorrectionView::Pending => "Correction preview · current grid",
                                    CorrectionView::BeforeBaseline => "Before baseline correction",
                                    CorrectionView::RemovedBaseline => {
                                        "Removed baseline · same scale"
                                    }
                                },
                                12.,
                                plot::PREVIEW,
                            )
                            .font(MED),
                        );
                }
                if has_overlays {
                    let max_chips = if w < 780. { 2 } else { 3 };
                    for &i in self.overlays.iter().take(max_chips) {
                        if self.docs.get(i).is_some() {
                            layers = layers.push(check(
                                &shorten(&self.trace_label_for(i), 15),
                                true,
                                Msg::Overlay(i),
                                plot::stack_color(self.overlay_color_slot(i)),
                            ));
                        }
                    }
                    if self.overlays.len() > max_chips {
                        layers =
                            layers.push(sub(format!("+{} more", self.overlays.len() - max_chips)));
                    }
                    layers = layers.push(ghost("Clear", Msg::ClearOverlays));
                }
                if traces.is_some() && !self.hide_simulation && preview.is_none() {
                    let offset = self.fit_offset;
                    let mode = |name: &str, value, on| {
                        button(txt(name, 12., if on { BLUE } else { INK }).font(MED))
                            .padding([4, 7])
                            .style(flat(on))
                            .on_press(Msg::FitOffset(value))
                    };
                    let mut compare = row![
                        mode("Overlay", 0, offset == 0),
                        mode("Offset", 70, offset != 0),
                    ]
                    .align_y(Center)
                    .spacing(4);
                    if offset != 0 {
                        compare = compare
                            .push(
                                iced::widget::slider(0..=100, offset, Msg::FitOffset)
                                    .step(5_u8)
                                    .width(90),
                            )
                            .push(
                                txt(format!("{offset}%"), 12., BLUE)
                                    .font(NUM_FONT)
                                    .width(40),
                            );
                    }
                    if w < 740. || (part.is_some() && w < 860.) || has_overlays || preview.is_some()
                    {
                        work = work.push(container(layers).padding([2, 20]));
                        layers = compare;
                    } else {
                        layers = layers.push(gap()).push(compare);
                    }
                }
                if phase_mode
                    && self.tool == Tool::Zoom
                    && traces.is_none()
                    && preview.is_none()
                    && w > 585.
                    && !has_overlays
                {
                    layers = layers.push(gap()).push(sub(
                        "Shift-click to set pivot    ·    Drag vertically to phase",
                    ));
                }
                work = work.push(container(layers.wrap()).padding([2, 20]));
                if has_overlays {
                    use crate::work::{StackMode, StackScale};
                    let mode_btn = |m: StackMode| {
                        let on = self.stack.mode == m;
                        button(txt(m.label(), 12., if on { BLUE } else { INK }).font(MED))
                            .padding([3, 7])
                            .style(flat(on))
                            .on_press(Msg::StackMode(m))
                    };
                    let is_diff = d.difference.is_some();
                    let same_scale = is_diff || self.stack.scale == StackScale::TrueScale;
                    let norm_btn = button(
                        txt(
                            "Normalized",
                            12.,
                            if !same_scale {
                                TEAL
                            } else if is_diff {
                                LINE
                            } else {
                                MUTED
                            },
                        )
                        .font(MED),
                    )
                    .padding([3, 7])
                    .style(flat(!same_scale))
                    .on_press_maybe((!is_diff).then_some(Msg::StackScale(StackScale::Normalized)));
                    let same_btn = button(
                        txt("Same scale", 12., if same_scale { TEAL } else { MUTED }).font(MED),
                    )
                    .padding([3, 7])
                    .style(flat(same_scale))
                    .on_press(Msg::StackScale(StackScale::TrueScale));
                    let mut bar = row![
                        mode_btn(StackMode::Overlay),
                        mode_btn(StackMode::Vertical),
                        mode_btn(StackMode::Staggered),
                        sep(),
                        hint(
                            norm_btn,
                            if is_diff {
                                "Difference spectra always share one scale"
                            } else {
                                "Scale each trace to the same peak height for shape comparison"
                            }
                        ),
                        hint(
                            same_btn,
                            "Share one amplitude scale (compare concentrations only when scans, receiver gain and processing match)"
                        ),
                    ]
                    .align_y(Center)
                    .spacing(4);
                    if same_scale && self.stack_acquisition_mismatch() && w > 880. {
                        bar = bar.push(hint(
                            txt("Scans/gain differ", 11., WARN).font(MED),
                            "Compared acquisitions have different scan counts or receiver gains; raw amplitudes are not calibrated concentrations.",
                        ));
                    }
                    if self.stack.mode != StackMode::Overlay && w > 640. {
                        bar = bar.push(sep()).push(sub("Spacing")).push(
                            iced::widget::slider(20..=120, self.stack.spacing, Msg::StackSpacing)
                                .step(5_u8)
                                .width(72),
                        );
                    }
                    if self.stack.mode == StackMode::Staggered && w > 760. {
                        bar = bar.push(sub("Skew")).push(
                            iced::widget::slider(0..=35, self.stack.stagger, Msg::StackStagger)
                                .step(2_u8)
                                .width(60),
                        );
                    }
                    work = work.push(container(bar.wrap()).padding([2, 20]));
                }
            }
            let s = &d.spectrum;
            let f2_ext = (s.axes.len() == 2)
                .then(|| self.resolved_2d_trace(d, 0))
                .flatten();
            let f1_ext = (s.axes.len() == 2)
                .then(|| self.resolved_2d_trace(d, 1))
                .flatten();
            let f2_in_range =
                f2_ext.is_some_and(|(_, ds)| plot::external_trace_covers(ds, &s.axes[0], d.view.x));
            let f1_in_range =
                f1_ext.is_some_and(|(_, ds)| plot::external_trace_covers(ds, &s.axes[1], d.view.y));
            if s.axes.len() == 2 {
                let mut banner = row![].spacing(6).align_y(Center);
                if !d.raw.processed && !d.settings.signed_2d {
                    banner = banner.push(txt("Magnitude · signs unavailable", 12., WARN).font(MED));
                    if w > 760. {
                        banner = banner.push(ghost("Check phase…", Msg::Tab(Tab::Process)))
                    }
                } else {
                    banner = banner
                        .push(txt("Positive", 12., BLUE).font(MED))
                        .push(txt("Negative", 12., RED).font(MED))
                        .push(sep());
                    if w > 880. {
                        banner = banner.push(sub(if d.raw.processed {
                            "Imported plane · verify phase"
                        } else if s.experiment.eq_ignore_ascii_case("hsqcetgp") {
                            "hsqcetgp · signed"
                        } else {
                            "Signed · verify phase"
                        }));
                    }
                    banner = banner.push(ghost("Check phase…", Msg::Tab(Tab::Process)));
                }
                banner = banner.push(gap());
                let trace_chip = |dim: usize,
                                  axis_tag: &str,
                                  nuc: &str,
                                  resolved: Option<(usize, &std::sync::Arc<renmr::Dataset>)>,
                                  in_range: bool|
                 -> El<'_> {
                    let has_candidates = !self.external_trace_candidates(nuc).is_empty();
                    let active = resolved.is_some() && in_range;
                    let label = match resolved {
                        Some((idx, _)) if in_range => {
                            format!("{axis_tag}: 1D {}", shorten(&sample(&self.docs[idx]), 14))
                        }
                        Some(_) => format!("{axis_tag}: Max proj (off-range)"),
                        None => format!("{axis_tag}: Max proj"),
                    };
                    let tip = match resolved {
                        Some((idx, _)) if !in_range => format!(
                            "Selected 1D {} does not overlap this zoomed {axis_tag} range; showing internal max projection. Click to switch.",
                            sample(&self.docs[idx])
                        ),
                        _ if has_candidates => format!(
                            "Click to switch {axis_tag} margin between matching open 1D {nuc} spectra and internal max projection"
                        ),
                        _ => format!(
                            "Open a 1D {nuc} spectrum to attach an external {axis_tag} marginal trace"
                        ),
                    };
                    let btn = button(txt(label, 12., if active { TEAL } else { MUTED }).font(MED))
                        .padding([3, 7])
                        .style(flat(active));
                    hint(
                        if has_candidates {
                            btn.on_press(Msg::CycleTrace2D(dim))
                        } else {
                            btn
                        },
                        tip,
                    )
                };
                banner = banner
                    .push(trace_chip(0, "F2", &s.axes[0].nucleus, f2_ext, f2_in_range))
                    .push(trace_chip(1, "F1", &s.axes[1].nucleus, f1_ext, f1_in_range));
                work = work.push(container(banner).padding([0, 20]).center_y(30).width(Fill));
            }
            let plot = plot::Plot {
                data: s,
                preview,
                true_scale: d.difference.is_some(),
                active_label: self.trace_label_for(self.active),
                overlays: self
                    .overlays
                    .iter()
                    .filter_map(|&i| {
                        self.docs.get(i).map(|doc| plot::OverlayTrace {
                            data: doc.spectrum.as_ref(),
                            label: self.trace_label_for(i),
                            color: plot::stack_color(self.overlay_color_slot(i)),
                        })
                    })
                    .collect(),
                stack: self.stack,
                f2_trace: f2_ext.filter(|_| f2_in_range).map(|(_, ds)| ds.as_ref()),
                f1_trace: f1_ext.filter(|_| f1_in_range).map(|(_, ds)| ds.as_ref()),
                volumes_2d: &d.volumes_2d,
                volume_scale: d.volume_scale(),
                selected_volume_2d: self.selected_volume_2d,
                fit_offset: self.fit_offset,
                component: part.and_then(|(m, i)| m.fit.components[i].trace.as_deref()),
                simulation: traces
                    .filter(|_| !self.hide_simulation && preview.is_none())
                    .map(|(fit, _)| fit.as_slice()),
                residual: traces
                    .filter(|_| !self.hide_residual && preview.is_none())
                    .map(|(_, r)| r.as_slice()),
                groups: &d.groups,
                signal_tags: d.tagged_intervals(),
                cross: &d.cross,
                secondary_start: d.secondary_start,
                assignments: {
                    let tol = d.annotation_tol();
                    let mut out: Vec<(f64, String, bool)> = Vec::new();
                    let mut seen_manual: Vec<f64> = Vec::new();
                    if s.axes.len() == 1 {
                        for m in &d.manual_assignments {
                            if m.indirect_ppm.is_some() {
                                continue;
                            }
                            if seen_manual.iter().any(|&p| (p - m.ppm).abs() <= tol) {
                                continue;
                            }
                            seen_manual.push(m.ppm);
                            if let Some(label) =
                                d.format_manual_atoms(m.ppm, None, self.molecule.as_ref())
                            {
                                out.push((m.ppm, label, true));
                            }
                        }
                    }
                    if self.sheet != Sheet::Couplings
                        && mixture.is_none()
                        && let Some(a) = &d.analysis
                    {
                        for (i, x) in a.fit.system.spins.iter().enumerate() {
                            if a.fit.support[i] < 0.4 {
                                continue;
                            }
                            let site_atom = a.prediction.atom_ids[i][0];
                            if d.manual_assignments_at(x.ppm, None).contains(&site_atom) {
                                continue;
                            }
                            let mut label = crate::simulation::site_label(self, &a.prediction, i);
                            if a.conflict() {
                                label.push('?');
                            }
                            out.push((x.ppm, label, false));
                        }
                    }
                    out
                },
                manual_cross: if s.axes.len() == 2 {
                    let tol = d.annotation_tol();
                    let y_tol = d.indirect_annotation_tol();
                    let mut seen: Vec<(f64, f64)> = Vec::new();
                    let mut out = Vec::new();
                    for m in &d.manual_assignments {
                        let Some(y) = m.indirect_ppm else {
                            continue;
                        };
                        if seen
                            .iter()
                            .any(|&(sx, sy)| (sx - m.ppm).abs() <= tol && (sy - y).abs() <= y_tol)
                        {
                            continue;
                        }
                        seen.push((m.ppm, y));
                        if let Some(label) =
                            d.format_manual_atoms(m.ppm, Some(y), self.molecule.as_ref())
                        {
                            out.push((m.ppm, y, label));
                        }
                    }
                    out
                } else {
                    Vec::new()
                },
                peaks: if self.hide_labels { &[] } else { &d.peaks },
                auto_cutoff: d.picks.threshold,
                peak_percent: d.picks.percent,
                regions: if self.sheet == Sheet::Integrals {
                    &d.regions
                } else {
                    &[]
                },
                integral_scale: d.integral_scale(),
                checks: &d.region_checks,
                compare_integral: self.compare_integral,
                selected: self.focus(),
                pivot: phase_mode.then_some(self.phase_pivot.unwrap_or(s.axes[0].center_ppm)),
                phase_angles: if phase_mode {
                    self.phase_angles()
                } else {
                    None
                },
                indirect_selected: self.indirect_selected,
                cache: &self.cache,
                view: d.view,
                tool: self.tool,
            };
            let recording = self.tab == Tab::Process && !self.closed && !d.raw.processed;
            let sheet_height = if self.sheet_hidden && !recording {
                39.
            } else {
                sheet::table_height(size.height)
            };
            let shared = if s.axes.len() == 2 && !self.closed {
                plot.clusters(Size::new(w - 1., size.height - 158. - sheet_height))
                    .into_iter()
                    .find(|(_, indices)| {
                        indices.iter().any(|&i| {
                            self.selected == Some(d.cross[i].x_ppm)
                                && self.indirect_selected == Some(d.cross[i].y_ppm)
                        })
                    })
                    .map_or_else(Vec::new, |(_, indices)| indices)
            } else {
                vec![]
            };
            let chart: Element<'_, plot::Action> = canvas(plot).width(Fill).height(Fill).into();
            let prediction = self
                .molecule
                .as_ref()
                .filter(|_| {
                    d.analysis.is_none()
                        && (s.axes.len() == 1 || (!self.closed && self.tab == Tab::Structure))
                })
                .map(|m| m.predict(&s.axes[0].nucleus));
            let model = match &prediction {
                Some(Ok(p)) => Ok(Some(p)),
                Some(Err(reason)) => Err(reason.as_str()),
                None => Ok(d.analysis.as_ref().map(|a| &a.prediction)),
            };
            work = work
                .push(chart.map(|action| match action {
                    plot::Action::CrossPeak(..) | plot::Action::Select(_) => Msg::Locate(action),
                    _ => Msg::Plot(action),
                }))
                .push(hair())
                .push(if recording {
                    self.recording(d, w, sheet_height)
                } else {
                    self.sheet_view(d, w, size.height, model)
                });
            let mut body = row![work.width(Fill).height(Fill)];
            if !self.closed {
                body = body.push(divider(Fill)).push(self.inspector(
                    d,
                    side,
                    size.height,
                    &shared,
                    model,
                ))
            }
            let mode = if self.tool == Tool::Pick {
                "Click a peak   ·   Drag at a threshold   ·   Delete removes   ·   Esc to finish"
            } else if self.tool == Tool::Split {
                "Click inside an integral to divide its area   ·   Esc to cancel"
            } else if self.tool == Tool::Integrate {
                if d.spectrum.axes.len() == 2 {
                    "Drag a box to integrate 2D cross-peak volume   ·   Click to select   ·   Delete removes   ·   Esc to finish"
                } else {
                    "Drag a range or its edge   ·   Shift-click to split   ·   Delete removes   ·   Esc to finish"
                }
            } else if self.tool == Tool::Pan {
                "Drag to pan   ·   Esc to zoom"
            } else if phase_mode {
                "Vertical drag    ·    Left = zero order    ·    Right = first order    ·    Alt / Option for fine control"
            } else {
                "Drag to zoom    ·    Scroll to zoom    ·    Alt / Option scroll for gain"
            };
            let mut foot = row![].align_y(Center).spacing(9);
            if let Some(err) = self.errors.first() {
                foot = foot.push(ghost(
                    format!("{} import issue(s)", self.errors.len()),
                    Msg::Tab(Tab::Experiments),
                ));
                if self.status.is_empty() {
                    foot = foot.push(sub(shorten(err, 56)));
                }
            }
            if !self.status.is_empty()
                && !self.status.starts_with("Example")
                && !self.status.starts_with("Fit complete")
            {
                foot = foot.push(status_text(&shorten(
                    &self.status,
                    (size.width / 10.) as usize,
                )));
            } else if self.errors.is_empty() {
                foot = foot.push(sub(mode));
            }
            foot = foot.push(gap());
            if let Some(q) = &d.quality {
                let (mark, label, color) = if matches!(
                    d.picks.ringing,
                    renmr::process::RingingStatus::CoherentWings { .. }
                ) {
                    (Icon::Warning, "Check ripples", WARN)
                } else if q.issues.is_empty() {
                    (Icon::Adjust, "Trace checks", MUTED)
                } else {
                    (Icon::Warning, "Review signal", WARN)
                };
                foot = foot.push(hint(
                    button(
                        row![icon(mark, color, 14.), txt(label, 12., color).font(MED)]
                            .align_y(Center)
                            .spacing(5),
                    )
                    .padding([3, 6])
                    .style(flat(false))
                    .on_press(Msg::Tab(Tab::Process)),
                    q.issues.first().cloned().unwrap_or_else(|| {
                        "View processing checks. Inspect weak lines and areas separately.".into()
                    }),
                ));
            }
            if size.width > 1040. || (d.quality.is_none() && size.width > 900.) {
                foot = foot.push(sub(format!(
                    "{}   ·   {}    {}    {} pt",
                    s.vendor,
                    s.experiment,
                    d.label(),
                    s.axes
                        .iter()
                        .map(|a| a.points.to_string())
                        .collect::<Vec<_>>()
                        .join(" × ")
                )));
            }
            base = base.push(body.height(Fill)).push(hair()).push(
                container(foot)
                    .padding([0, 17])
                    .center_y(28)
                    .width(Fill)
                    .style(surface(PANEL)),
            );
        } else {
            let mut intro = column![
                icon(Icon::Wave, BLUE, 42.),
                txt(
                    if self.molecule.is_some() {
                        "Drawing connected"
                    } else {
                        "Open a spectrum"
                    },
                    25.,
                    INK
                )
                .font(MED),
                txt(
                    "Drop an experiment folder, file, ZIP, .renmr or .nmrium study here.",
                    15.,
                    MUTED,
                ),
                row![
                    primary("Open folder", Msg::Pick(true)).width(135),
                    ghost("Open files…", Msg::Pick(false))
                ]
                .spacing(12)
                .align_y(Center)
            ]
            .align_x(Center)
            .spacing(16);
            if self.molecule.is_none() {
                intro = intro.push(ghost("Explore the example", Msg::Demo))
            }
            if let Some(b) = self.busy {
                intro = intro.push(sub(b)).push(ghost("Cancel", Msg::Cancel));
            }
            if !self.status.is_empty() {
                intro = intro.push(status_text(&self.status));
            }
            base = base.push(container(intro).center(Fill));
        }
        let screen = container(base)
            .width(Fill)
            .height(Fill)
            .style(surface(WHITE));
        let Some(menu) = self.menu else {
            return screen.into();
        };
        let (x, options) = match menu {
            Menu::Switcher => {
                let mut items = column![].spacing(2);
                for (i, doc) in self.docs.iter().enumerate() {
                    let name = sample(doc);
                    let info = if doc.spectrum.experiment.is_empty() {
                        doc.label()
                    } else {
                        format!("{} · {}", doc.label(), doc.spectrum.experiment)
                    };
                    items = items.push(
                        button(
                            column![
                                txt(shorten(&name, 26), 13., INK).font(MED),
                                sub(shorten(&info, 27))
                            ]
                            .spacing(2),
                        )
                        .padding(7)
                        .width(Fill)
                        .style(flat(self.active == i))
                        .on_press(Msg::Switch(i)),
                    )
                }
                (
                    233.,
                    column![
                        scrollable(items)
                            .height((self.docs.len() as f32 * 50.).min(size.height * 0.55)),
                        hair(),
                        ghost("Manage evidence…", Msg::Tab(Tab::Experiments))
                    ],
                )
            }
            Menu::Open => {
                let mut items = column![
                    tool(
                        Icon::Folder,
                        "Open experiment folder…",
                        Msg::Pick(true),
                        false
                    )
                    .width(Fill),
                    tool(
                        Icon::Spectra,
                        "Open files, ZIP, .renmr, .nmrium…",
                        Msg::Pick(false),
                        false,
                    )
                    .width(Fill),
                ];
                let show_blank = current.is_some() || (self.molecule.is_some() && !self.embedded);
                let show_demo = !self.demo && !self.embedded;
                if show_blank || show_demo {
                    items = items.push(hair());
                }
                if show_blank {
                    items = items.push(
                        tool(
                            Icon::Remove,
                            "New blank workspace",
                            Msg::NewWorkspace,
                            false,
                        )
                        .width(Fill),
                    );
                }
                if show_demo {
                    items = items.push(
                        tool(
                            Icon::Wave,
                            "Explore example (BMRB 000944)",
                            Msg::Demo,
                            false,
                        )
                        .width(Fill),
                    );
                }
                (99., items)
            }
            Menu::Export => (
                (size.width - 290.).max(0.),
                column![
                    tool(Icon::Upload, "Spectrum CSV…", Msg::Export(false), false).width(Fill),
                    tool(Icon::Upload, "Analysis report…", Msg::Export(true), false).width(Fill),
                    tool(Icon::Upload, "Save study (.renmr)…", Msg::SaveStudy, false).width(Fill),
                    tool(Icon::Upload, "Journal SI text…", Msg::Tab(Tab::Si), false).width(Fill),
                    tool(
                        Icon::Upload,
                        "Publication figure…",
                        Msg::Tab(Tab::Figure),
                        false,
                    )
                    .width(Fill),
                    tool(
                        Icon::Upload,
                        "Spectrum JCAMP-DX (.jdx)…",
                        Msg::ExportJcamp,
                        false,
                    )
                    .width(Fill),
                    tool(
                        Icon::Upload,
                        "NMReDATA (.nmredata.sdf)…",
                        Msg::ExportNmredata,
                        false,
                    )
                    .width(Fill)
                ],
            ),
        };
        let popup = container(options.spacing(2))
            .padding(6)
            .width(if matches!(self.menu, Some(Menu::Export | Menu::Open)) {
                252
            } else {
                223
            })
            .style(|_| {
                container::Style::default()
                    .background(WHITE)
                    .border(Border::default().color(LINE).width(1).rounded(8))
                    .shadow(iced::Shadow {
                        color: INK.scale_alpha(0.14),
                        offset: iced::Vector::new(0., 5.),
                        blur_radius: 16.,
                    })
            });
        stack![
            screen,
            opaque(mouse_area(Space::new().width(Fill).height(Fill)).on_press(Msg::OpenMenu(None))),
            pin(opaque(popup)).x(x).y(45)
        ]
        .into()
    }
    fn toolbar(&self, d: &Document, w: f32) -> El<'_> {
        let short = w < 851.;
        let one = d.spectrum.axes.len() == 1;
        let mut r = row![
            hint(
                tool(
                    Icon::Zoom,
                    if short { "" } else { "Zoom" },
                    Msg::Zoom,
                    self.tool == Tool::Zoom
                ),
                "Drag to zoom   Z"
            ),
            hint(
                tool(
                    Icon::Hand,
                    if short { "" } else { "Pan" },
                    Msg::Pan,
                    self.tool == Tool::Pan
                ),
                "Drag to pan   H"
            )
        ]
        .spacing(3)
        .align_y(Center);
        if one {
            r = r.push(hint(
                tool(
                    Icon::Peak,
                    if short { "" } else { "Pick" },
                    Msg::PeakPicking,
                    self.tool == Tool::Pick,
                ),
                "Click an apex or drag a threshold across peaks   P or K",
            ));
        }
        if !one || d.spectrum.axes[0].nucleus != "13C" || self.sheet == Sheet::Integrals {
            r = r.push(hint(
                tool(
                    Icon::Integral,
                    if short {
                        ""
                    } else if !one {
                        "Volume"
                    } else {
                        "Integrate"
                    },
                    Msg::Integration,
                    self.tool == Tool::Integrate,
                ),
                if !one {
                    "Drag a box to integrate 2D cross-peak volume   I"
                } else if d.spectrum.axes[0].nucleus == "13C" {
                    "Integrate · routine ¹³C areas may be nonquantitative   I"
                } else {
                    "Drag to integrate   I"
                },
            ))
        }
        r = r.push(sep());
        if self.can_back() {
            r = r.push(hint(
                tool(
                    Icon::Back,
                    if short { "" } else { "Prev view" },
                    Msg::BackView,
                    false,
                ),
                "Previous view   ,",
            ))
        }
        r = r.push(hint(
            tool(
                Icon::Expand,
                if short { "" } else { "Full" },
                Msg::Plot(plot::Action::View(Default::default())),
                false,
            ),
            "Full range   F",
        ));
        if w > 625. {
            r = r
                .push(sep())
                .push(sub(if one && w > 900. {
                    "Auto Y · Gain"
                } else if one {
                    "Gain"
                } else {
                    "Contour gain"
                }))
                .push(tool(Icon::Minus, "", Msg::Gain(1. / 1.4), false))
                .push(hint(
                    num(format!("{:.2}×", d.view.gain)),
                    "Vertical gain   [ / ]",
                ))
                .push(tool(Icon::Plus, "", Msg::Gain(1.4), false));
        }
        r = r.push(gap());
        if one {
            r = r.push(hint(
                tool(
                    Icon::Label,
                    if w < 1010. { "" } else { "Labels" },
                    Msg::ShowPeaks,
                    !self.hide_labels,
                ),
                "Toggle spectral labels",
            ));
        }
        r = r.push(tool(
            Icon::Adjust,
            if short { "" } else { "Process" },
            Msg::Tab(Tab::Process),
            self.tab == Tab::Process && !self.closed,
        ));
        if w > 460. {
            let standard = d.spectrum.assumed_proton_standard();
            let proposal = d.marker.as_ref().filter(|_| d.settings.shift_ppm == 0.);
            let solvent = d.settings.shift_ppm == 0. && d.carbon_solvent().is_some();
            let auto = standard.is_some() || proposal.is_some() || solvent;
            r = r.push(sep()).push(hint(
                button(
                    row![
                        icon(Icon::Target, if auto { WARN } else { MUTED }, 15.),
                        txt(
                            if let Some(name) = standard {
                                if name == "DSS" {
                                    "Assumed DSS"
                                } else {
                                    "Assumed TMS"
                                }
                            } else if let Some(m) = proposal {
                                match m.standard.as_ref() {
                                    "DSS candidate" => "Check DSS",
                                    "TMS candidate" => "Check TMS",
                                    "CDCl₃" => "Check CDCl₃",
                                    _ => "Check reference",
                                }
                            } else if solvent {
                                "Check CDCl₃"
                            } else if d.settings.shift_ppm != 0. {
                                "Referenced"
                            } else {
                                "Reference"
                            },
                            12.,
                            if auto { WARN } else { INK }
                        )
                    ]
                    .align_y(Center)
                    .spacing(6),
                )
                .on_press(Msg::Tab(Tab::Reference))
                .padding([6, 7])
                .style(flat(false)),
                "Check or change the chemical shift reference   R",
            ));
        }
        container(r)
            .padding([0, 13])
            .center_y(45)
            .width(Fill)
            .into()
    }
    pub(crate) fn site_name(&self, id: u64) -> String {
        self.molecule
            .as_ref()
            .and_then(|m| m.atoms.iter().find(|a| a.id == id))
            .map_or_else(|| format!("#{id}"), |a| format!("{}{id}", a.element))
    }
}
