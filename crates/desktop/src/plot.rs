//! Shared desktop and browser spectrum canvas.
pub(crate) mod callouts;
use crate::{NUM_FONT, UI_FONT};
use callouts::{Caption, Placement};
use iced::{
    Color, Point, Rectangle, Renderer, Size, Theme, color, mouse,
    time::Instant,
    widget::canvas::{self, Event, Frame, Geometry, Path, Stroke, Text},
};
use renmr::{
    Axis, Dataset,
    process::{self, Peak2D},
    spin::Multiplet,
};

const INK: Color = color!(0x202939);
const BLUE: Color = color!(0x245eea);
pub(crate) const PREVIEW: Color = color!(0xbd6016);
const CORAL: Color = color!(0xbe4854);
const GUIDE: Color = color!(0xedf0f4);
const RULE: Color = color!(0xa8b1c0);
const MUTED: Color = color!(0x536075);
pub(crate) const COMPONENT: Color = color!(0x007c69);
const INTEGRAL: Color = color!(0x137669);

/// Distinct high-contrast palette for multi-spectrum overlays, vertical stacks, and staggered arrays.
pub(crate) const STACK_PALETTE: [Color; 8] = [
    color!(0x7c3aed), // Violet
    color!(0x1d4ed8), // Royal Blue
    color!(0x0f766e), // Teal
    color!(0xdc2626), // Crimson
    color!(0xb45309), // Ochre
    color!(0x4338ca), // Indigo
    color!(0xbe185d), // Magenta
    color!(0x475569), // Slate
];

pub(crate) const fn stack_color(slot: usize) -> Color {
    STACK_PALETTE[slot % STACK_PALETTE.len()]
}

pub struct OverlayTrace<'a> {
    pub data: &'a Dataset,
    pub label: String,
    pub color: Color,
}

#[derive(Debug, Clone, Copy)]
pub struct View {
    /// Visible fractions of sample indices, direct and indirect.
    pub x: [f64; 2],
    pub y: [f64; 2],
    pub gain: f32,
}

impl Default for View {
    fn default() -> Self {
        Self {
            x: [0., 1.],
            y: [0., 1.],
            gain: 1.,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Tool {
    #[default]
    Zoom,
    Pan,
    Pick,
    Integrate,
    Split,
}

#[derive(Debug, Clone)]
pub enum Action {
    View(View),
    Select(f64),
    Pivot(f64),
    Phase(usize, f64),
    Hover(Option<f64>),
    CrossPeak(f64, f64),
    /// Click takes one apex. A drag sets a signed threshold in trace units.
    Pick(f64, f64, Option<f64>),
    Integrate(f64, f64),
    Integrate2D([f64; 2], [f64; 2]),
    SelectVolume2D(usize),
    Resize(usize, f64, f64),
    Split(f64),
}

pub struct Plot<'a> {
    pub data: &'a Dataset,
    pub true_scale: bool,
    pub active_label: String,
    pub overlays: Vec<OverlayTrace<'a>>,
    pub stack: crate::work::StackSettings,
    pub f2_trace: Option<&'a Dataset>,
    pub f1_trace: Option<&'a Dataset>,
    pub volumes_2d: &'a [crate::work::VolumeBox2D],
    pub volume_scale: Option<f64>,
    pub selected_volume_2d: Option<usize>,
    pub fit_offset: u8,
    pub simulation: Option<&'a [f64]>,
    pub component: Option<&'a [f64]>,
    pub preview: Option<&'a [f64]>,
    pub residual: Option<&'a [f64]>,
    pub peaks: &'a [f64],
    pub auto_cutoff: f64,
    pub peak_percent: f64,
    pub secondary_start: usize,
    pub cross: &'a [Peak2D],
    pub groups: &'a [Multiplet],
    pub signal_tags: Vec<([f64; 2], &'static str)>,
    /// 1D callouts: `(ppm, label, is_manual)`.
    pub assignments: Vec<(f64, String, bool)>,
    /// 2D user-pinned cross-peak callouts: `(x_ppm, y_ppm, label)`.
    pub manual_cross: Vec<(f64, f64, String)>,
    pub integral_scale: Option<f64>,
    pub checks: &'a [Option<process::IntegralDiagnostics>],
    pub compare_integral: bool,
    pub regions: &'a [(f64, f64, f64)],
    pub selected: Option<f64>,
    pub pivot: Option<f64>,
    pub phase_angles: Option<[f64; 2]>,
    pub indirect_selected: Option<f64>,
    pub cache: &'a canvas::Cache,
    pub view: View,
    pub tool: Tool,
}

/// A hover and a click must snap to the same apex, even when a stronger
/// neighbor is in reach. Suppress tiny ripples next to a clear maximum,
/// but let users select lines below the automatic threshold.
pub(crate) fn nearest_peak(data: &Dataset, a: f64, b: f64, cutoff: f64) -> Option<process::Peak> {
    let peaks = process::peaks_in_range(data, a, b, 0.);
    // The global cutoff alone admits fluctuations on the foot of
    // a large peak. Scale the snap floor to the local neighborhood.
    let high = peaks.first()?.height.abs();
    let level = cutoff.clamp(0.03 * high, 0.1 * high);
    let cursor = 0.5 * (a + b);
    peaks
        .into_iter()
        .take_while(|p| p.height.abs() >= level)
        .min_by(|p, q| (p.ppm - cursor).abs().total_cmp(&(q.ppm - cursor).abs()))
}

#[derive(Clone, Copy)]
struct PhaseDrag {
    order: usize,
    initial: f64,
    degrees_per_pixel: f64,
    vertical: bool,
}

impl PhaseDrag {
    fn adjust(self, delta: iced::Vector) -> Option<Action> {
        if !self.vertical && (delta.y.abs() < 5. || delta.y.abs() <= delta.x.abs()) {
            return None;
        }
        let degrees = -(f64::from(delta.y) * self.degrees_per_pixel * 10.).round() / 10.;
        Some(Action::Phase(self.order, self.initial + degrees))
    }
}

#[derive(Default)]
pub struct State {
    phase_drag: Option<PhaseDrag>,
    threshold: Option<f64>,
    // Region and opposite fixed edge in ppm.
    edge: Option<(usize, f64)>,
    drag: Option<(mouse::Button, Point, View)>,
    last_click: Option<(Point, Instant)>,
    hovered: Option<f64>,
    alt: bool,
    shift: bool,
}

fn window([a, b]: [f64; 2], anchor: f64, scale: f64, pan: f64, samples: usize) -> [f64; 2] {
    let size = ((b - a) * scale).max(2. / samples as f64).min(1.);
    let start = (a + anchor * (b - a - size) + pan * (b - a)).clamp(0., 1. - size);
    [start, start + size]
}

/// A descending chemical shift scale. For F1 the first sample is at the bottom.
#[derive(Clone, Copy)]
struct Scale<'a> {
    axis: &'a Axis,
    samples: [f64; 2],
    origin: f32,
    length: f32,
}

impl<'a> Scale<'a> {
    fn new(axis: &'a Axis, range: [f64; 2], origin: f32, length: f32) -> Self {
        Self {
            axis,
            samples: range.map(|v| v * (axis.points - 1) as f64),
            origin,
            length,
        }
    }

    fn indices(self) -> std::ops::RangeInclusive<usize> {
        self.samples[0].floor() as usize..=self.samples[1].ceil() as usize
    }

    fn sample(self, pixel: f32) -> f64 {
        let [a, b] = self.samples;
        a + ((pixel - self.origin) / self.length).clamp(0., 1.) as f64 * (b - a)
    }

    fn pixel(self, sample: f64) -> f32 {
        let [a, b] = self.samples;
        self.origin + self.length * ((sample - a) / (b - a)) as f32
    }

    fn ppm(self, pixel: f32) -> f64 {
        self.axis.ppm(0) - self.sample(pixel) * self.axis.step_ppm()
    }

    fn at_ppm(self, ppm: f64) -> f32 {
        self.pixel((self.axis.ppm(0) - ppm) / self.axis.step_ppm())
    }

    // A 7 Hz splitting spans 28 px at this threshold. In closer views,
    // expose individual lines and allow precise, unsnapped referencing.
    fn overview(self) -> bool {
        let [a, b] = self.samples;
        (b - a) * self.axis.step_ppm() * self.axis.frequency_mhz / f64::from(self.length) > 0.25
    }

    fn nearest(self, pixel: f32, radius: f32, shifts: impl Iterator<Item = f64>) -> Option<f64> {
        shifts
            .filter_map(|ppm| {
                let px = self.at_ppm(ppm);
                let dx = (pixel - px).abs();
                (dx <= radius && (self.origin..=self.origin + self.length).contains(&px))
                    .then_some((dx, ppm))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, ppm)| ppm)
    }

    // Keep the other spectrum's native samples, including its sweep limits.
    fn aligned(self, axis: &'a Axis) -> Option<Self> {
        let left = self.at_ppm(axis.ppm(0)).max(self.origin);
        let right = self
            .at_ppm(axis.ppm(axis.points - 1))
            .min(self.origin + self.length);
        (right > left).then(|| Self {
            axis,
            samples: [left, right].map(|p| {
                ((axis.ppm(0) - self.ppm(p)) / axis.step_ppm()).clamp(0., (axis.points - 1) as f64)
            }),
            origin: left,
            length: right - left,
        })
    }

    fn ticks(self, spacing: f32) -> impl Iterator<Item = (f32, Option<String>)> {
        let hi = self.ppm(self.origin);
        let lo = self.ppm(self.origin + self.length);
        let target = (hi - lo) * f64::from(spacing / self.length.abs());
        let magnitude = 10_f64.powf(target.log10().floor());
        let step = [1., 2., 5., 10.]
            .into_iter()
            .map(|v| v * magnitude)
            .find(|&v| v >= target)
            .unwrap_or(magnitude * 10.);
        let digits = (-step.log10().floor()).max(0.) as usize;
        let minor = step / 5.;
        ((lo / minor).ceil() as i64..=(hi / minor).floor() as i64).map(move |n| {
            let value = n as f64 * minor;
            (
                self.at_ppm(value),
                (n % 5 == 0).then(|| format!("{value:.digits$}")),
            )
        })
    }
}

/// Signed extrema near a picked apex, including opposite-phase lobes.
/// The 7 × 7 sample neighborhood is independent of screen zoom.
pub fn extrema(s: &Dataset, x: f64, y: f64) -> (f64, f64) {
    let span = |axis: &Axis, p: f64| {
        let center = ((axis.ppm(0) - p) / axis.step_ppm()).round() as usize;
        center.saturating_sub(3)..=(center + 3).min(axis.points - 1)
    };
    let n = s.axes[0].points;
    span(&s.axes[1], y)
        .flat_map(|j| span(&s.axes[0], x).map(move |i| s.data[j * n + i].re))
        .fold((0_f64, 0_f64), |(lo, hi), v| (lo.min(v), hi.max(v)))
}

impl Plot<'_> {
    fn nearest_cross(&self, x: Scale<'_>, y: Scale<'_>, cursor: Point) -> Option<Peak2D> {
        // Compare screen distances: the two nuclei can have very different
        // spectral widths, and one click must always choose a single real pair.
        self.cross
            .iter()
            .filter_map(|peak| {
                let p = Point::new(x.at_ppm(peak.x_ppm), y.at_ppm(peak.y_ppm));
                let distance = p.distance(cursor);
                (distance <= 10.
                    && (x.origin..=x.origin + x.length).contains(&p.x)
                    && (y.origin + y.length..=y.origin).contains(&p.y))
                .then_some((distance, *peak))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, peak)| peak)
    }

    /// Screen clusters follow the viewport. Membership depends on display
    /// resolution, not a chemical or spectral equivalence test.
    pub fn clusters(&self, size: Size) -> Vec<(Point, Vec<usize>)> {
        let Some(axis) = self.data.axes.get(1) else {
            return Vec::new();
        };
        let area = self.area(size);
        let x = Scale::new(&self.data.axes[0], self.view.x, area.x, area.width);
        let y = Scale::new(axis, self.view.y, area.y + area.height, -area.height);
        let mut clusters: Vec<(Point, Vec<usize>)> = vec![];
        for (i, peak) in self.cross.iter().enumerate() {
            let p = Point::new(x.at_ppm(peak.x_ppm), y.at_ppm(peak.y_ppm));
            if !area.contains(p) {
                continue;
            }
            if let Some((_, indices)) = clusters.iter_mut().find(|(q, _)| p.distance(*q) < 13.) {
                indices.push(i)
            } else {
                clusters.push((p, vec![i]))
            }
        }
        clusters
    }
    fn stagger_total_dx(&self, area_width: f32) -> f32 {
        if self.data.axes.len() == 1
            && !self.overlays.is_empty()
            && self.stack.mode == crate::work::StackMode::Staggered
        {
            (area_width * (f32::from(self.stack.stagger.min(35)) / 100.)).min(area_width * 0.35)
        } else {
            0.
        }
    }

    fn x_width(&self, area_width: f32) -> f32 {
        (area_width - self.stagger_total_dx(area_width)).max(40.)
    }

    fn is_stacked(&self) -> bool {
        self.data.axes.len() == 1
            && !self.overlays.is_empty()
            && self.stack.mode != crate::work::StackMode::Overlay
    }

    fn area(&self, size: Size) -> Rectangle {
        let (left, top, right) = if self.data.axes.len() > 1 {
            (65., 68., 60.)
        } else {
            (20., 24., 20.)
        };
        Rectangle::new(
            Point::new(left, top),
            Size::new(
                (size.width - left - right).max(1.),
                (size.height - top - 36.).max(1.),
            ),
        )
    }
}

impl Plot<'_> {
    fn edge_at(&self, x: Scale<'_>, pixel: f32) -> Option<(usize, f64)> {
        if self.tool != Tool::Integrate {
            return None;
        }
        self.regions
            .iter()
            .enumerate()
            .flat_map(|(i, &(a, b, _))| [(i, a, b), (i, b, a)])
            .filter_map(|(i, edge, other)| {
                let px = x.at_ppm(edge);
                let dx = (px - pixel).abs();
                let active = self
                    .selected
                    .is_some_and(|p| (edge.min(other)..=edge.max(other)).contains(&p));
                (dx <= 5. && (x.origin..=x.origin + x.length).contains(&px))
                    .then_some((dx, !active, i, other))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
            .map(|(_, _, i, other)| (i, other))
    }
}
impl canvas::Program<Action> for Plot<'_> {
    type State = State;

    fn update(
        &self,
        state: &mut State,
        event: &Event,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> Option<canvas::Action<Action>> {
        use mouse::{Button::*, Event::*, ScrollDelta};
        let area = self.area(bounds.size());
        let pos = cursor.position_from(bounds.position());
        let x = &self.data.axes[0];
        let y = self.data.axes.get(1);
        let mut view = self.view;
        let x_w = self.x_width(area.width);
        let active_area = if y.is_none() {
            Rectangle::new(area.position(), Size::new(x_w, area.height))
        } else {
            area
        };
        let inside = pos.filter(|&p| active_area.contains(p));
        let shift = Scale::new(x, view.x, area.x, x_w);
        let assignment = |pixel| shift.nearest(pixel, 10., self.assignments.iter().map(|a| a.0));
        // An active highlight can move away from a stationary cursor on zoom.
        if matches!(event, Event::Mouse(CursorMoved { .. }))
            || (state.hovered.is_some()
                && matches!(
                    event,
                    Event::Window(iced::window::Event::RedrawRequested(_))
                ))
        {
            let hovered = inside
                .filter(|_| state.drag.is_none() && self.tool == Tool::Zoom)
                .and_then(|p| assignment(p.x));
            if hovered != state.hovered {
                state.hovered = hovered;
                return Some(canvas::Action::publish(Action::Hover(hovered)));
            }
        }
        let action = match *event {
            Event::Keyboard(iced::keyboard::Event::ModifiersChanged(modifiers)) => {
                state.alt = modifiers.alt();
                state.shift = modifiers.shift();
                return None;
            }
            Event::Keyboard(iced::keyboard::Event::KeyPressed {
                key: iced::keyboard::Key::Named(iced::keyboard::key::Named::Escape),
                ..
            }) if state.drag.is_some() => {
                state.drag = None;
                state.edge = None;
                state.threshold = None;
                state.phase_drag = None;
                return Some(canvas::Action::request_redraw().and_capture());
            }
            Event::Mouse(ButtonPressed(button @ (Left | Right | Middle))) => {
                let origin = inside?;
                state.drag = Some((button, origin, view));
                state.edge = self.edge_at(shift, origin.x);
                state.threshold =
                    (self.tool == Tool::Pick && button == Left && y.is_none()).then(|| {
                        let g = self.geometry(shift, area);
                        f64::from(g.zero - origin.y) / g.scale.max(f64::EPSILON)
                    });
                state.phase_drag = self
                    .phase_angles
                    .filter(|_| self.pivot.is_some() && self.tool == Tool::Zoom && button != Middle)
                    .map(|angles| {
                        let order = usize::from(button == Right || state.shift);
                        PhaseDrag {
                            order,
                            initial: angles[order],
                            degrees_per_pixel: [0.5, 1.0][order] * if state.alt { 0.1 } else { 1. },
                            vertical: false,
                        }
                    });
                if state.hovered.take().is_some() {
                    return Some(canvas::Action::publish(Action::Hover(None)).and_capture());
                }
                return Some(canvas::Action::request_redraw().and_capture());
            }
            Event::Mouse(ButtonReleased(button)) => {
                let (pressed, start, _) = state.drag?;
                if pressed != button {
                    return None;
                }
                state.drag = None;
                // A short flick can arrive as press and release in a single frame.
                if let Some(drag) = state.phase_drag.take() {
                    if self.pivot.is_some()
                        && let Some(end) = pos
                        && let Some(phase) = drag.adjust(end - start)
                    {
                        state.last_click = None;
                        return Some(canvas::Action::publish(phase).and_capture());
                    }
                    if drag.vertical {
                        return Some(canvas::Action::request_redraw().and_capture());
                    }
                }
                if button != Left {
                    return Some(canvas::Action::request_redraw().and_capture());
                }
                let end = pos?;
                let dx = (end.x - start.x).abs();
                let dy = (end.y - start.y).abs();
                if self.tool == Tool::Pan && (dx >= 5. || dy >= 5.) {
                    return Some(canvas::Action::request_redraw().and_capture());
                }
                if self.tool == Tool::Pick && y.is_none() {
                    state.last_click = None;
                    if dx < 5. {
                        Action::Pick(shift.ppm(end.x - 4.), shift.ppm(end.x + 4.), None)
                    } else {
                        Action::Pick(shift.ppm(start.x), shift.ppm(end.x), state.threshold.take())
                    }
                } else if self.tool == Tool::Split && y.is_none() {
                    state.last_click = None;
                    Action::Split(shift.ppm(end.x))
                } else if self.tool == Tool::Integrate
                    && let Some(axis) = y
                {
                    state.last_click = None;
                    let f1 = Scale::new(axis, view.y, area.y + area.height, -area.height);
                    if dx < 4. && dy < 4. {
                        let xp = shift.ppm(end.x);
                        let yp = f1.ppm(end.y);
                        if let Some((idx, _)) = self
                            .volumes_2d
                            .iter()
                            .enumerate()
                            .rev()
                            .find(|(_, b)| b.contains(xp, yp))
                        {
                            Action::SelectVolume2D(idx)
                        } else if let Some(peak) = self.nearest_cross(shift, f1, end) {
                            Action::CrossPeak(peak.x_ppm, peak.y_ppm)
                        } else {
                            Action::CrossPeak(xp, yp)
                        }
                    } else if dx < 4. || dy < 4. {
                        return Some(canvas::Action::request_redraw().and_capture());
                    } else {
                        let x_hi = shift.ppm(start.x.min(end.x));
                        let x_lo = shift.ppm(start.x.max(end.x));
                        let y_a = f1.ppm(start.y);
                        let y_b = f1.ppm(end.y);
                        Action::Integrate2D(
                            [x_hi.max(x_lo), x_hi.min(x_lo)],
                            [y_a.max(y_b), y_a.min(y_b)],
                        )
                    }
                } else if self.tool == Tool::Integrate && y.is_none() {
                    state.last_click = None;
                    let ppm = shift.ppm(end.x);
                    if dx < 3. {
                        if state.shift {
                            Action::Split(ppm)
                        } else {
                            let mid = self
                                .regions
                                .iter()
                                .find(|&&(hi, lo, _)| (lo..=hi).contains(&ppm))
                                .map_or(ppm, |&(a, b, _)| (a + b) * 0.5);
                            Action::Select(mid)
                        }
                    } else if let Some((i, fixed)) = state.edge.take() {
                        Action::Resize(i, fixed.max(ppm), fixed.min(ppm))
                    } else {
                        Action::Integrate(
                            shift.ppm(start.x.min(end.x)),
                            shift.ppm(start.x.max(end.x)),
                        )
                    }
                } else if dx < 5. && (y.is_none() || dy < 5.) {
                    if state.shift && self.pivot.is_some() && area.contains(end) {
                        let ppm = shift
                            .nearest(end.x, 5., self.peaks.iter().copied())
                            .unwrap_or_else(|| shift.ppm(end.x));
                        return Some(canvas::Action::publish(Action::Pivot(ppm)).and_capture());
                    }
                    let now = Instant::now();
                    if state.last_click.take().is_some_and(|(p, t)| {
                        p.distance(end) < 6. && now.duration_since(t).as_millis() < 350
                    }) {
                        Action::View(View::default())
                    } else {
                        state.last_click = Some((end, now));
                        if let Some(axis) = y {
                            let f1 = Scale::new(axis, view.y, area.y + area.height, -area.height);
                            if let Some(peak) = self.nearest_cross(shift, f1, end) {
                                Action::CrossPeak(peak.x_ppm, peak.y_ppm)
                            } else {
                                Action::CrossPeak(shift.ppm(end.x), f1.ppm(end.y))
                            }
                        } else if shift.overview() {
                            let nearest = assignment(end.x).or_else(|| {
                                shift.nearest(end.x, 6., self.groups.iter().map(|g| g.ppm))
                            });
                            Action::Select(nearest.unwrap_or_else(|| shift.ppm(end.x)))
                        } else {
                            Action::Select(shift.ppm(end.x))
                        }
                    }
                } else {
                    let zoom = |range, a: f32, b: f32, n| {
                        let lo = a.min(b).max(0.) as f64;
                        let hi = a.max(b).min(1.) as f64;
                        window(range, 0.5, hi - lo, (hi + lo - 1.) / 2., n)
                    };
                    if dx >= 5. {
                        view.x = zoom(
                            view.x,
                            (start.x - area.x) / x_w,
                            (end.x - area.x) / x_w,
                            x.points,
                        );
                    }
                    if let Some(y) = y
                        && dy >= 5.
                    {
                        view.y = zoom(
                            view.y,
                            1. - (start.y - area.y) / area.height,
                            1. - (end.y - area.y) / area.height,
                            y.points,
                        );
                    }
                    Action::View(view)
                }
            }
            Event::Mouse(CursorMoved { .. }) => {
                // Lock the first deliberate movement. Diagonal drift during
                // phasing must never pan, select a line or create a zoom box.
                if let Some((_, start, _)) = state.drag
                    && let Some(drag) = &mut state.phase_drag
                {
                    let delta = pos? - start;
                    if !drag.vertical && delta.x.abs().max(delta.y.abs()) < 5. {
                        return Some(canvas::Action::capture());
                    }
                    if let Some(phase) = drag.adjust(delta) {
                        drag.vertical = true;
                        state.last_click = None;
                        return Some(if self.pivot.is_some() {
                            canvas::Action::publish(phase).and_capture()
                        } else {
                            canvas::Action::capture()
                        });
                    }
                    state.phase_drag = None;
                }
                if let Some((button, start, initial)) = state.drag
                    && (button != Left || self.tool == Tool::Pan)
                {
                    let delta = pos? - start;
                    view.x = window(initial.x, 0., 1., -f64::from(delta.x / x_w), x.points);
                    if let Some(y) = y {
                        view.y = window(
                            initial.y,
                            0.,
                            1.,
                            f64::from(delta.y / area.height),
                            y.points,
                        );
                    }
                    Action::View(view)
                } else {
                    return (inside.is_some() || state.drag.is_some())
                        .then(canvas::Action::request_redraw);
                }
            }
            Event::Mouse(WheelScrolled { delta }) => {
                let p = inside?;
                let (pan, amount) = match delta {
                    ScrollDelta::Lines { x, y } => (-x / 12., y),
                    ScrollDelta::Pixels { x, y } => (-x / x_w, y / 55.),
                };
                if state.alt {
                    view.gain = (view.gain * 1.25_f32.powf(amount)).clamp(0.05, 200.);
                } else {
                    let scale = 0.8_f64.powf(amount.into());
                    let anchor = ((p.x - area.x) / x_w).clamp(0., 1.);
                    view.x = window(view.x, anchor.into(), scale, pan.into(), x.points);
                    if let Some(y) = y {
                        view.y = window(
                            view.y,
                            (1. - (p.y - area.y) / area.height).into(),
                            scale,
                            0.,
                            y.points,
                        );
                    }
                }
                Action::View(view)
            }
            Event::Window(iced::window::Event::Unfocused) | Event::Mouse(CursorLeft) => {
                if matches!(event, Event::Window(_)) {
                    state.drag = None;
                    state.phase_drag = None;
                    state.shift = false;
                    state.alt = false;
                }
                if state.hovered.take().is_some() {
                    return Some(canvas::Action::publish(Action::Hover(None)));
                }
                return Some(canvas::Action::request_redraw());
            }
            _ => return None,
        };
        Some(canvas::Action::publish(action).and_capture())
    }

    fn mouse_interaction(
        &self,
        state: &State,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> mouse::Interaction {
        if self.tool == Tool::Split && cursor.is_over(bounds) {
            return mouse::Interaction::Crosshair;
        }
        if self.tool == Tool::Integrate
            && let Some(p) = cursor.position_in(bounds)
        {
            let area = self.area(bounds.size());
            let x = Scale::new(
                &self.data.axes[0],
                self.view.x,
                area.x,
                self.x_width(area.width),
            );
            if (state.drag.is_some() && state.edge.is_some())
                || (area.contains(p) && self.edge_at(x, p.x).is_some())
            {
                return mouse::Interaction::ResizingHorizontally;
            }
        }
        if state.phase_drag.is_some_and(|drag| drag.vertical) {
            return mouse::Interaction::ResizingVertically;
        }
        if state
            .drag
            .is_some_and(|(button, ..)| button != mouse::Button::Left || self.tool == Tool::Pan)
        {
            mouse::Interaction::Grabbing
        } else if cursor
            .position_in(bounds)
            .is_some_and(|p| self.area(bounds.size()).contains(p))
        {
            if self.tool == Tool::Pan {
                mouse::Interaction::Grab
            } else {
                mouse::Interaction::Crosshair
            }
        } else {
            mouse::Interaction::default()
        }
    }

    fn draw(
        &self,
        state: &State,
        renderer: &Renderer,
        _: &Theme,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> Vec<Geometry> {
        let area = self.area(bounds.size());
        let bottom = area.y + area.height;
        let right = area.x + area.width;
        let x_w = self.x_width(area.width);
        let axis_right = area.x + x_w;
        let active_area = if self.data.axes.len() == 1 {
            Rectangle::new(area.position(), Size::new(x_w, area.height))
        } else {
            area
        };
        let x = Scale::new(&self.data.axes[0], self.view.x, area.x, x_w);
        let y = self
            .data
            .axes
            .get(1)
            .map(|a| Scale::new(a, self.view.y, bottom, -area.height));
        let stagger_geom = (y.is_none() && self.is_stacked()).then(|| self.geometry(x, area));
        let base = self.cache.draw(renderer, bounds.size(), |frame| {
            frame.fill_rectangle(Point::ORIGIN, bounds.size(), Color::WHITE);
            let mut previous_guide = axis_right + 100.;
            for (px, value) in x.ticks(52.) {
                if px < area.x - 0.5 || px > axis_right + 0.5 {
                    continue;
                }
                let length = if value.is_some() { 6. } else { 3. };
                line(frame, px, bottom, px, bottom + length, RULE);
                if let Some(value) = value {
                    if previous_guide - px >= 80. {
                        if let Some(g) = stagger_geom
                            .as_ref()
                            .filter(|g| g.stacked && g.total_dx > 1.)
                        {
                            line(frame, px, g.zero, px, bottom, GUIDE);
                            line(
                                frame,
                                px,
                                g.zero,
                                (px + g.total_dx).min(right),
                                (g.zero - g.total_rise).max(area.y),
                                GUIDE,
                            );
                        } else {
                            line(frame, px, area.y, px, bottom, GUIDE);
                        }
                        previous_guide = px;
                    }
                    let half = 3.8 * value.len() as f32;
                    if px >= half && px + half < axis_right - 60. {
                        label(frame, px, bottom + 20., value, MUTED);
                    }
                }
            }
            line(frame, area.x, bottom, axis_right, bottom, RULE);
            caption(
                frame,
                axis_right - 24.,
                bottom + 20.,
                axis_title(x.axis),
                MUTED,
            );
            if let Some(ppm) = self.pivot {
                let px = x.at_ppm(ppm);
                if (area.x..=axis_right).contains(&px) {
                    line(frame, px, area.y, px, bottom, PREVIEW.scale_alpha(0.8));
                    caption(
                        frame,
                        px.clamp(area.x, (axis_right - 1.).max(area.x)),
                        12.,
                        "Pivot".into(),
                        PREVIEW,
                    );
                }
            }
            // A range midpoint is only an internal row key. Highlight the
            // complete interval without placing a chemical shift marker there.
            if let Some(ppm) = self.selected
                && self.regions.is_empty()
            {
                let px = x.at_ppm(ppm);
                if (area.x..=axis_right).contains(&px) {
                    if y.is_none() {
                        let l = (px - 11.).max(area.x);
                        let r = (px + 11.).min(axis_right);
                        frame.fill_rectangle(
                            Point::new(l, area.y),
                            Size::new(r - l, area.height),
                            BLUE.scale_alpha(0.08),
                        );
                    }
                    let top = if y.is_some() { area.y - 42. } else { area.y };
                    line(frame, px, top, px, bottom, BLUE.scale_alpha(0.55));
                    frame.fill(&Path::circle(Point::new(px, bottom), 3.), BLUE);
                }
            }
            if let Some(y) = y {
                let has_f2 = self
                    .f2_trace
                    .is_some_and(|ext| external_trace_covers(ext, x.axis, self.view.x));
                let has_f1 = self
                    .f1_trace
                    .is_some_and(|ext| external_trace_covers(ext, y.axis, self.view.y));
                let trace_caption = match (has_f2, has_f1) {
                    (true, true) => "External 1D traces",
                    (true, false) => "F2 1D trace · F1 max projection",
                    (false, true) => "F2 max projection · F1 1D trace",
                    (false, false) => "Absolute max projections",
                };
                caption(
                    frame,
                    area.x + 86.,
                    13.,
                    trace_caption.into(),
                    if has_f2 || has_f1 { INTEGRAL } else { MUTED },
                );
                for (py, value) in y.ticks(42.) {
                    let length = if value.is_some() { 6. } else { 3. };
                    line(frame, area.x - length, py, area.x, py, RULE);
                    if let Some(value) = value {
                        line(frame, area.x, py, right, py, GUIDE);
                        label(frame, area.x / 2. - 2., py, value, MUTED);
                    }
                }
                line(frame, area.x, area.y, area.x, bottom, RULE);
                caption(frame, area.x / 2., area.y - 25., axis_title(y.axis), MUTED);
                if let Some(ppm) = self.indirect_selected {
                    let py = y.at_ppm(ppm);
                    if (area.y..=bottom).contains(&py) {
                        line(frame, area.x, py, right + 42., py, BLUE.scale_alpha(0.55));
                        frame.fill(&Path::circle(Point::new(area.x, py), 3.), BLUE);
                    }
                }
                self.contours(frame, x, y);
                let mut labels: Vec<Rectangle> = self.draw_volumes_2d(frame, x, y, area);
                let clusters = self.clusters(bounds.size());
                let visible: usize = clusters.iter().map(|(_, indices)| indices.len()).sum();
                let picks: Vec<_> = clusters
                    .iter()
                    .map(|(p, indices)| {
                        let selected = indices.iter().copied().find(|&i| {
                            self.selected == Some(self.cross[i].x_ppm)
                                && self.indirect_selected == Some(self.cross[i].y_ppm)
                        });
                        (*p, &self.cross[selected.unwrap_or(indices[0])])
                    })
                    .collect();
                let centers: Vec<_> = clusters.iter().map(|(p, _)| *p).collect();
                if visible > picks.len() && area.width > 415. {
                    caption(
                        frame,
                        right - 162.,
                        13.,
                        format!(
                            "{} rings · {} additional picks in detail",
                            picks.len(),
                            visible - picks.len()
                        ),
                        MUTED,
                    );
                }
                let x_tol = (x.axis.step_ppm() * 2.0).max(1e-4);
                let y_tol = (y.axis.step_ppm() * 2.0).max(1e-3);
                // Place selected cluster labels first so manual labels on nearby clusters
                // never crowd out the user's currently selected cross-peak.
                let mut order: Vec<usize> = (0..picks.len()).collect();
                order.sort_by_key(|&index| {
                    let is_sel = clusters[index].1.iter().any(|&i| {
                        self.selected == Some(self.cross[i].x_ppm)
                            && self.indirect_selected == Some(self.cross[i].y_ppm)
                    });
                    !is_sel
                });
                for index in order {
                    let (p, peak) = picks[index];
                    let selected = clusters[index].1.iter().any(|&i| {
                        self.selected == Some(self.cross[i].x_ppm)
                            && self.indirect_selected == Some(self.cross[i].y_ppm)
                    });
                    let manual_tag = self
                        .manual_cross
                        .iter()
                        .find(|(mx, my, _)| {
                            (mx - peak.x_ppm).abs() <= x_tol && (my - peak.y_ppm).abs() <= y_tol
                        })
                        .or_else(|| {
                            clusters[index].1.iter().find_map(|&ci| {
                                let cp = &self.cross[ci];
                                self.manual_cross.iter().find(|(mx, my, _)| {
                                    (mx - cp.x_ppm).abs() <= x_tol && (my - cp.y_ppm).abs() <= y_tol
                                })
                            })
                        })
                        .map(|(_, _, lbl)| lbl.as_str());
                    let ink = if manual_tag.is_some() {
                        COMPONENT
                    } else if peak.height < 0. {
                        CORAL
                    } else {
                        BLUE
                    };
                    let stroke = Stroke::default()
                        .with_color(if selected || manual_tag.is_some() {
                            ink
                        } else {
                            ink.scale_alpha(0.45)
                        })
                        .with_width(if selected {
                            1.6
                        } else if manual_tag.is_some() {
                            1.4
                        } else {
                            1.
                        });
                    frame.stroke(
                        &Path::circle(
                            p,
                            if selected || manual_tag.is_some() || picks.len() <= 12 {
                                10.
                            } else {
                                7.
                            },
                        ),
                        stroke,
                    );
                    let main_picks = clusters[index]
                        .1
                        .iter()
                        .filter(|&&i| i < self.secondary_start)
                        .count();
                    if main_picks > 1 && picks.len() <= 12 {
                        let pos = [(10., -9.), (-10., -9.), (10., 9.), (-10., 9.)]
                            .into_iter()
                            .map(|(dx, dy)| Point::new(p.x + dx, p.y + dy))
                            .find(|pos| centers.iter().all(|q| *q == p || pos.distance(*q) > 18.))
                            .unwrap_or(Point::new(p.x + 10., p.y - 9.));
                        frame.fill(&Path::circle(pos, 7.), Color::WHITE);
                        caption(frame, pos.x, pos.y, format!("+{}", main_picks - 1), MUTED);
                    }
                    if picks.len() > 12 && !selected && manual_tag.is_none() {
                        continue;
                    }
                    let tms = self.data.solvent.eq_ignore_ascii_case("CDCl3")
                        && x.axis.nucleus == "1H"
                        && y.axis.nucleus == "13C"
                        && peak.x_ppm.abs() < 0.05
                        && peak.y_ppm.abs() < 0.5;
                    let solvent = crate::work::origin(self.data, peak.x_ppm) == "Possible CHCl₃"
                        && y.axis.nucleus == "13C"
                        && (peak.y_ppm - 77.16).abs() < 0.9;
                    let text = if let Some(m) = manual_tag {
                        format!("{m}  {:.3} / {:.3}", peak.x_ppm, peak.y_ppm)
                    } else {
                        format!(
                            "{}{:.3} / {:.3}",
                            if solvent {
                                "CHCl₃?  "
                            } else if tms {
                                "TMS?  "
                            } else {
                                ""
                            },
                            peak.x_ppm,
                            peak.y_ppm
                        )
                    };
                    let text = if tms && !selected && manual_tag.is_none() {
                        "TMS?".to_owned()
                    } else {
                        text
                    };
                    let w = text.len() as f32 * 7.4 + 6.;
                    let offset = w / 2. + 10.;
                    for (dx, dy) in [
                        (-offset - 8., 0.),
                        (offset + 8., 0.),
                        (0., 30.),
                        (0., -30.),
                        (offset + 8., 22.),
                        (-offset - 8., -22.),
                        (-offset - 8., 22.),
                        (offset + 8., -22.),
                        (0., 49.),
                        (0., -49.),
                        (-offset - 10., 40.),
                        (offset + 10., 40.),
                        (-offset - 10., -40.),
                        (offset + 10., -40.),
                    ] {
                        let cx = if area.width > w + 4. {
                            (p.x + dx).clamp(area.x + w / 2. + 1., right - w / 2. - 1.)
                        } else {
                            p.x + dx
                        };
                        let cy = p.y + dy;
                        let rect =
                            Rectangle::new(Point::new(cx - w / 2., cy - 9.), Size::new(w, 18.));
                        if rect.x < area.x
                            || rect.x + w > right
                            || rect.y < area.y
                            || rect.y + rect.height > bottom
                            || labels.iter().any(|l| l.intersects(&rect))
                            || picks.iter().any(|(q, _)| {
                                *q != p && (q.x - cx).abs() < w / 2. + 17. && (q.y - cy).abs() < 23.
                            })
                        {
                            continue;
                        }
                        let end = Point::new(
                            p.x.clamp(rect.x + 2., rect.x + rect.width - 2.),
                            p.y.clamp(rect.y, rect.y + rect.height),
                        );
                        let k = 10. / end.distance(p).max(10.);
                        let start = Point::new(p.x + (end.x - p.x) * k, p.y + (end.y - p.y) * k);
                        let mid = Point::new((start.x + end.x) * 0.5, (start.y + end.y) * 0.5);
                        if centers
                            .iter()
                            .any(|q| *q != p && (q.distance(mid) < 10. || q.distance(start) < 9.))
                        {
                            continue;
                        }
                        line(
                            frame,
                            start.x,
                            start.y,
                            end.x,
                            end.y,
                            if selected || manual_tag.is_some() {
                                ink
                            } else {
                                RULE
                            },
                        );
                        labels.push(rect);
                        frame.fill_rectangle(
                            rect.position(),
                            rect.size(),
                            Color::WHITE.scale_alpha(0.94),
                        );
                        label(
                            frame,
                            cx,
                            cy,
                            text,
                            if selected || manual_tag.is_some() {
                                ink
                            } else {
                                MUTED
                            },
                        );
                        break;
                    }
                }
            } else {
                self.traces(frame, x, area);
            }
        });

        let mut layers = vec![base];
        let Some(mut p) = cursor.position_from(bounds.position()) else {
            return layers;
        };
        let mut overlay = Frame::new(renderer, bounds.size());
        // Keep the live readout clear of the pivot label, including when the
        // carrier sits at the center of a full-width spectrum.
        let readout_x = match self.pivot.map(|p| x.at_ppm(p)) {
            Some(px) if px >= area.x && px <= area.center_x() => right - 111.,
            Some(px) if px > area.center_x() && px <= right => area.x + 111.,
            _ => area.center_x(),
        };
        if let Some(drag) = state.phase_drag.filter(|drag| drag.vertical)
            && let Some(angles) = self.phase_angles
        {
            let order = ["Zero", "First"][drag.order];
            let value = angles[drag.order];
            caption(
                &mut overlay,
                readout_x,
                13.,
                format!("{order} order  {value:+.2}°"),
                PREVIEW,
            );
            layers.push(overlay.into_geometry());
            return layers;
        }
        if self.tool == Tool::Pick
            && y.is_none()
            && state.drag.is_none()
            && area.contains(p)
            && let Some(peak) = nearest_peak(
                self.data,
                x.ppm(p.x - 4.),
                x.ppm(p.x + 4.),
                self.auto_cutoff,
            )
        {
            let px = x.at_ppm(peak.ppm);
            line(&mut overlay, px, area.y, px, bottom, BLUE.scale_alpha(0.6));
            label(
                &mut overlay,
                readout_x,
                13.,
                format!(
                    "{:.5} ppm    {:+.3}% of max",
                    peak.ppm,
                    self.data.data[peak.index].re * self.peak_percent
                ),
                BLUE,
            );
            layers.push(overlay.into_geometry());
            return layers;
        }
        if let Some((mouse::Button::Left, start, _)) = state.drag
            && self.tool != Tool::Pan
        {
            p.x =
                p.x.clamp(area.x, if y.is_none() { axis_right } else { right });
            p.y = p.y.clamp(area.y, bottom);
            if self.tool == Tool::Integrate
                && let Some(y) = y
            {
                let dx = (p.x - start.x).abs();
                let dy = (p.y - start.y).abs();
                if dx >= 4. && dy >= 4. {
                    let rect = Rectangle {
                        x: start.x.min(p.x),
                        y: start.y.min(p.y),
                        width: dx,
                        height: dy,
                    };
                    overlay.fill_rectangle(rect.position(), rect.size(), INTEGRAL.scale_alpha(0.1));
                    overlay.stroke_rectangle(
                        rect.position(),
                        rect.size(),
                        Stroke::default().with_color(INTEGRAL),
                    );
                    let xa = x.ppm(rect.x);
                    let xb = x.ppm(rect.x + rect.width);
                    let ya = y.ppm(rect.y);
                    let yb = y.ppm(rect.y + rect.height);
                    let vol = process::integrate_2d(
                        self.data,
                        [xa.max(xb), xa.min(xb)],
                        [ya.max(yb), ya.min(yb)],
                    )
                    .map_or(0., |v| v.volume);
                    label(
                        &mut overlay,
                        readout_x,
                        13.,
                        format!(
                            "{:.3}–{:.3} × {:.2}–{:.2} ppm    Vol {vol:.3e}",
                            xa.max(xb),
                            xa.min(xb),
                            ya.max(yb),
                            ya.min(yb)
                        ),
                        INTEGRAL,
                    );
                    layers.push(overlay.into_geometry());
                    return layers;
                }
            } else {
                let drag_y = y.is_some() && (p.y - start.y).abs() >= 5.;
                let drag_x =
                    (p.x - start.x).abs() >= if self.tool == Tool::Integrate { 3. } else { 5. };
                let origin = if self.tool == Tool::Integrate
                    && let Some((_, fixed)) = state.edge
                {
                    Point::new(x.at_ppm(fixed).clamp(area.x, right), start.y)
                } else {
                    start
                };
                if drag_x || drag_y {
                    let rect = Rectangle {
                        x: if drag_x { origin.x.min(p.x) } else { area.x },
                        y: if drag_y { start.y.min(p.y) } else { area.y },
                        width: if drag_x {
                            (origin.x - p.x).abs()
                        } else {
                            area.width
                        },
                        height: if drag_y {
                            (start.y - p.y).abs()
                        } else {
                            area.height
                        },
                    };
                    if self.tool == Tool::Pick
                        && let Some(cutoff) = state.threshold
                    {
                        let color = if cutoff < 0. { CORAL } else { BLUE };
                        let left = rect.x;
                        let right = rect.x + rect.width;
                        line(&mut overlay, left, start.y, right, start.y, color);
                        for px in [left, right] {
                            line(
                                &mut overlay,
                                px,
                                area.y,
                                px,
                                bottom,
                                color.scale_alpha(0.45),
                            );
                        }
                        label(
                            &mut overlay,
                            readout_x,
                            13.,
                            format!(
                                "Threshold {:+.3}%    {:.4}–{:.4} ppm",
                                cutoff * self.peak_percent,
                                x.ppm(left),
                                x.ppm(right)
                            ),
                            color,
                        );
                        layers.push(overlay.into_geometry());
                        return layers;
                    }
                    let shade = if self.tool == Tool::Integrate {
                        INTEGRAL
                    } else {
                        BLUE
                    };
                    overlay.fill_rectangle(rect.position(), rect.size(), shade.scale_alpha(0.1));
                    overlay.stroke_rectangle(
                        rect.position(),
                        rect.size(),
                        Stroke::default().with_color(shade),
                    );
                }
            }
        } else if !active_area.contains(p) {
            return layers;
        }
        let picked = y
            .filter(|_| state.drag.is_none())
            .and_then(|y| self.nearest_cross(x, y, p));
        if let (Some(y), Some(peak)) = (y, picked) {
            p = Point::new(x.at_ppm(peak.x_ppm), y.at_ppm(peak.y_ppm));
        }
        let cross = MUTED.scale_alpha(0.42);
        let top = if y.is_some() { area.y - 42. } else { area.y };
        if let Some(g) = stagger_geom
            .as_ref()
            .filter(|g| g.stacked && g.total_dx > 1.)
        {
            line(&mut overlay, p.x, g.zero, p.x, bottom, cross);
            line(
                &mut overlay,
                p.x,
                g.zero,
                (p.x + g.total_dx).min(right),
                (g.zero - g.total_rise).max(area.y),
                cross,
            );
        } else {
            line(&mut overlay, p.x, top, p.x, bottom, cross);
        }
        let i = x.sample(p.x).round() as usize;
        let readout = if let Some(y) = y {
            line(&mut overlay, area.x, p.y, right + 42., p.y, cross);
            let j = y.sample(p.y).round() as usize;
            format!(
                "{:.4} × {:.3} ppm    I  {:.3e}",
                picked.map_or_else(|| x.ppm(p.x), |q| q.x_ppm),
                picked.map_or_else(|| y.ppm(p.y), |q| q.y_ppm),
                picked.map_or_else(|| self.data.data[j * x.axis.points + i].re, |q| q.height)
            )
        } else if let Some((mouse::Button::Left, start, _)) = state.drag
            && self.tool != Tool::Pan
        {
            let hz = (x.ppm(p.x) - x.ppm(start.x)).abs() * x.axis.frequency_mhz;
            if self.tool == Tool::Integrate {
                let edge = state.edge.map_or(x.ppm(start.x), |(_, edge)| edge);
                let other = x.ppm(p.x);
                let sum = process::integrate(self.data, edge, other);
                label(
                    &mut overlay,
                    readout_x,
                    13.,
                    format!(
                        "{:.4}–{:.4} ppm    Area {sum:.3e}",
                        edge.max(other),
                        edge.min(other)
                    ),
                    INTEGRAL,
                );
                layers.push(overlay.into_geometry());
                return layers;
            }
            format!("{:.4} ppm    Δ  {hz:.2} Hz", x.ppm(p.x))
        } else {
            format!("{:.4} ppm    I  {:.3e}", x.ppm(p.x), self.data.data[i].re)
        };
        label(&mut overlay, readout_x, 13., readout, INK);
        layers.push(overlay.into_geometry());
        layers
    }
}

fn line(frame: &mut Frame, x: f32, y: f32, x2: f32, y2: f32, color: Color) {
    frame.stroke(
        &Path::line(Point::new(x, y), Point::new(x2, y2)),
        Stroke::default().with_color(color),
    );
}

fn axis_title(axis: &Axis) -> String {
    let mut title = String::new();
    for c in axis.nucleus.trim_start_matches('^').chars() {
        title.push(match c.to_digit(10) {
            Some(d) => ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'][d as usize],
            None => c,
        });
    }
    title.push_str(" ppm");
    title
}

fn caption(frame: &mut Frame, x: f32, y: f32, content: String, color: Color) {
    frame.fill_text(Text {
        content,
        position: Point::new(x, y),
        size: 12.into(),
        color,
        font: UI_FONT,
        shaping: iced::widget::text::Shaping::Advanced,
        align_x: iced::Center.into(),
        align_y: iced::Center.into(),
        ..Text::default()
    });
}

fn label(frame: &mut Frame, x: f32, y: f32, content: String, color: Color) {
    frame.fill_text(Text {
        content,
        position: Point::new(x, y),
        size: 12.into(),
        font: NUM_FONT,
        color,
        align_x: iced::Center.into(),
        align_y: iced::Center.into(),
        ..Text::default()
    });
}

// Picking and drawing must use the same amplitude transform at every gain,
// including after a fit changes the residual strip or the overlay offset.
struct TraceGeometry<'a> {
    end: f32,
    main_end: f32,
    label_top: f32,
    close: bool,
    top: f32,
    gap: f32,
    zero: f32,
    scale: f64,
    stacked: bool,
    lane_step: f32,
    total_rise: f32,
    total_dx: f32,
    carbon_solvent: Option<f64>,
    overlays: Vec<(&'a Dataset, Scale<'a>, f64, Color, usize)>,
}

fn callout(frame: &mut Frame, placement: &Placement, ink: Color) {
    for pair in placement.leader.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if a != b {
            // A long solid vertical guide can be mistaken for a spectral line.
            let mut stroke = Stroke::default().with_color(ink);
            if a.y - b.y > 15. {
                stroke.line_dash.segments = &[3., 3.];
            }
            frame.stroke(&Path::line(a, b), stroke);
        }
    }
    let r = placement.rect;
    frame.fill_rectangle(r.position(), r.size(), Color::WHITE);
}

impl<'a> Plot<'a> {
    fn geometry(&self, x: Scale<'a>, area: Rectangle) -> TraceGeometry<'a> {
        let bottom = area.y + area.height;
        let end = bottom
            - if self.regions.is_empty() {
                0.
            } else {
                46_f32.min(area.height * 0.25)
            };
        let close =
            self.residual.is_some() && (self.view.x[1] - self.view.x[0]) * x.axis.width_hz <= 120.;
        let main_end = if self.residual.is_some() {
            end - (end - area.y) * if close { 0.46 } else { 0.24 }
        } else {
            end
        };
        let data = &self.data.data;
        let (mut lo, mut hi) = x
            .indices()
            .flat_map(|i| {
                [
                    data[i].re,
                    self.simulation.map_or(0., |sim| sim[i]),
                    self.preview.map_or(0., |preview| preview[i]),
                ]
            })
            .fold((0_f64, 0_f64), |(lo, hi), v| (lo.min(v), hi.max(v)));
        // Normalize once per spectrum, so panning does not alter the relative
        // intensities. Zoom and gain still act on all compared traces together.
        // Retain zero-amplitude overlays (e.g. blank timepoints) as flat baselines.
        let same_scale = self.true_scale || self.stack.scale == crate::work::StackScale::TrueScale;
        let active_max = self.data.data.iter().map(|v| v.re.abs()).fold(0., f64::max);
        let mut overlays = Vec::with_capacity(self.overlays.len());
        for (ov_idx, ov) in self.overlays.iter().enumerate() {
            let Some(aligned) = x.aligned(&ov.data.axes[0]) else {
                continue;
            };
            let reference = ov.data.data.iter().map(|v| v.re.abs()).fold(0., f64::max);
            let factor = if same_scale || active_max == 0. || reference == 0. {
                1.
            } else {
                active_max / reference
            };
            for i in aligned.indices() {
                let v = ov.data.data[i].re * factor;
                lo = lo.min(v);
                hi = hi.max(v);
            }
            overlays.push((ov.data, aligned, factor, ov.color, ov_idx));
        }
        let stacked = self.is_stacked() && !overlays.is_empty();
        let carbon_solvent = crate::work::carbon_solvent(self.data, self.peaks);
        let pad = if self.peaks.is_empty() || stacked {
            6.
        } else if self.peaks.len() + self.groups.len() + self.assignments.len() >= 4 {
            // A crowded cluster can use two 18 px rows plus the leader band.
            50.
        } else if self.assignments.is_empty() && carbon_solvent.is_none() {
            36.
        } else {
            46.
        };
        // Give cumulative integrals a separate strip above the annotations.
        // Short views retain the bounds and values without obscuring peaks.
        let label_top = if !self.regions.is_empty() && main_end - area.y >= 200. {
            area.y + 36.
        } else {
            area.y
        };
        let top = (label_top + pad).min(main_end);
        let extent = if hi > lo { hi - lo } else { 1. };
        let (gap, zero, scale, lane_step, total_rise, total_dx) = if stacked {
            let count = 1 + overlays.len();
            let avail = (main_end - top - 10.).max(0.);
            let max_rise = avail * 0.84;
            let lane_step = (max_rise / (count - 1) as f32)
                * (f32::from(self.stack.spacing.clamp(20, 120)) / 120.);
            let total_rise = lane_step * (count - 1) as f32;
            let headroom = (avail - total_rise).max(16.).min(avail.max(1.));
            let peak_height = headroom.min((lane_step * 1.65).max(36.).min(avail.max(1.)));
            let neg_pad = peak_height * (-lo / extent).clamp(0., 1.) as f32;
            let lo_z = (top + total_rise + 4.).min(main_end);
            let hi_z = (main_end - 4.).max(lo_z);
            let bottom_zero = (main_end - 6. - neg_pad).clamp(lo_z, hi_z);
            let stack_scale = if avail >= 16. {
                f64::from(peak_height * self.view.gain) / extent
            } else {
                0.
            };
            (
                0.,
                bottom_zero,
                stack_scale,
                lane_step,
                total_rise,
                self.stagger_total_dx(area.width),
            )
        } else {
            // Translate only the fitted path. Both spectra use one gain and one
            // frequency mapping. Reserve headroom instead of clipping the lower trace.
            let separation = if self.simulation.is_some() {
                f32::from(self.fit_offset) / 100.
            } else {
                0.
            };
            let height = (main_end - top - 12.).max(0.) / (1. + separation);
            let gap = separation * height;
            let zero = top + height * (hi / extent) as f32;
            let scale = f64::from(height * self.view.gain) / extent;
            (gap, zero, scale, 0., 0., 0.)
        };
        TraceGeometry {
            end,
            main_end,
            label_top,
            close,
            top,
            gap,
            zero,
            scale,
            stacked,
            lane_step,
            total_rise,
            total_dx,
            carbon_solvent,
            overlays,
        }
    }

    fn traces(&self, frame: &mut Frame, x: Scale<'a>, area: Rectangle) {
        let right = area.x + area.width;
        let axis_right = x.origin + x.length;
        let data = &self.data.data;
        let TraceGeometry {
            end,
            main_end,
            label_top,
            close,
            top,
            gap,
            zero,
            scale,
            stacked,
            lane_step,
            total_rise,
            total_dx,
            carbon_solvent,
            overlays,
        } = self.geometry(x, area);
        let y_lo = if stacked {
            (area.y + 2.).min(main_end)
        } else {
            top.min((main_end - gap).max(top))
        };
        let y_hi = if stacked {
            (main_end - 2.).max(y_lo)
        } else {
            (main_end - gap).max(y_lo)
        };
        let value_y = |v: f64| (zero - (v * scale) as f32).clamp(y_lo, y_hi);
        let fit_y = |v: f64| value_y(v) + gap;

        let mut regions = Vec::new();
        let mut curves = Vec::new();
        // Use one signed scale for every integral, including clipped windows
        // and non-monotone curves whose extrema exceed their final area.
        let (mut min_area, mut max_area) = (0_f64, 0_f64);
        for (index, &(a, b, area_value)) in self.regions.iter().enumerate() {
            let check = self.checks.get(index).copied().flatten();
            let high = check.map_or([false; 2], |c| c.high_edges);
            let caution = high.contains(&true) || check.is_some_and(|c| c.baseline_sensitive);
            min_area = min_area.min(area_value);
            max_area = max_area.max(area_value);
            let l = x.at_ppm(a.max(b)).max(area.x);
            let r = x.at_ppm(a.min(b)).min(axis_right);
            if l >= r {
                continue;
            }
            let active = self.selected.is_some_and(|p| (b..=a).contains(&p));
            regions.push((active, (l + r) * 0.5, area_value, caution));
            frame.fill_rectangle(
                Point::new(l, area.y),
                Size::new(r - l, main_end - area.y),
                INTEGRAL.scale_alpha(if active { 0.14 } else { 0.055 }),
            );
            if label_top > area.y {
                let mut previous = a.max(b);
                let mut sum = 0.;
                let steps = ((r - l) * 2.).ceil() as usize;
                let mut points = Vec::with_capacity(steps + 1);
                for i in 0..=steps {
                    let px = l + (r - l) * (i as f32 / steps as f32);
                    let ppm = x.ppm(px).clamp(a.min(b), a.max(b));
                    // The first trapezoid sum includes the offscreen prefix.
                    sum += process::integrate(self.data, previous, ppm);
                    previous = ppm;
                    min_area = min_area.min(sum);
                    max_area = max_area.max(sum);
                    points.push((px, sum));
                }
                curves.push(points);
            }
            if self.compare_integral
                && active
                && let Some(c) = check
            {
                let [from, to] = c.review.heights;
                // Clip in ppm so a zoomed view still shows the original chord.
                let y =
                    |px| value_y(from + (to - from) * ((x.ppm(px) - a) / (b - a)).clamp(0., 1.));
                line(frame, l, y(l), r, y(r), PREVIEW);
            }
            for (px, risk) in [x.at_ppm(a), x.at_ppm(b)].into_iter().zip(high) {
                if px < area.x || px > axis_right {
                    continue;
                }
                let edge = if risk { PREVIEW } else { INTEGRAL };
                if self.tool == Tool::Integrate || risk {
                    line(
                        frame,
                        px,
                        area.y,
                        px,
                        end,
                        edge.scale_alpha(if risk { 0.8 } else { 0.34 }),
                    );
                    frame.fill_rectangle(Point::new(px - 2., end - 7.), Size::new(4., 12.), edge);
                }
                line(frame, px, end, px, end + 6., edge);
            }
            line(frame, l, end + 6., r, end + 6., INTEGRAL);
        }
        if max_area > min_area {
            for points in curves {
                let curve = Path::new(|path| {
                    for (i, (px, sum)) in points.into_iter().enumerate() {
                        let fraction = ((max_area - sum) / (max_area - min_area)) as f32;
                        let p = Point::new(px, area.y + 2. + (label_top - area.y - 8.) * fraction);
                        if i == 0 {
                            path.move_to(p);
                        } else {
                            path.line_to(p);
                        }
                    }
                });
                frame.stroke(
                    &curve,
                    Stroke::default().with_color(INTEGRAL).with_width(1.25),
                );
            }
        }
        let mut requests = Vec::new();
        let mut values = Vec::new();
        regions.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.2.abs().total_cmp(&a.2.abs())));
        for (_, px, area_value, caution) in regions {
            let value = self.integral_scale.map_or_else(
                || "—".into(),
                |scale| crate::work::area_number(area_value * scale, 2),
            );
            let value = if caution && self.integral_scale.is_some() {
                format!("≈{value}")
            } else {
                value
            };
            requests.push(Caption {
                anchor: Point::new(px, end + 6.),
                half: 2. + 3.7 * value.chars().count() as f32,
                height: 16.,
            });
            values.push((value, if caution { PREVIEW } else { INTEGRAL }));
        }
        let room = Size::new(frame.width(), area.y + area.height - end - 6.);
        for placed in callouts::layout(&requests, room, true, |_, _| end) {
            let (value, color) = &values[placed.index];
            callout(frame, &placed, INTEGRAL.scale_alpha(0.75));
            label(
                frame,
                placed.rect.center_x(),
                placed.rect.center_y(),
                value.clone(),
                *color,
            );
        }
        // Emit both extrema of each bucket in acquisition order. Taking every
        // nth sample would lose lines narrower than a screen pixel.
        let trace = |x: Scale<'_>, y: &dyn Fn(usize) -> f32| {
            Path::new(|path| {
                let indices = x.indices();
                let first = *indices.start();
                let last = *indices.end();
                let step = ((last - first) / x.length.max(1.) as usize).max(1);
                let point = |i: usize| {
                    Point::new(x.pixel(i as f64).clamp(x.origin, x.origin + x.length), y(i))
                };
                path.move_to(point(first));
                for i in (first + 1..last).step_by(step) {
                    let (mut min, mut max) = (i, i);
                    for j in i + 1..(i + step).min(last) {
                        if y(j) < y(min) {
                            min = j;
                        }
                        if y(j) > y(max) {
                            max = j;
                        }
                    }
                    path.line_to(point(min.min(max)));
                    if min != max {
                        path.line_to(point(min.max(max)));
                    }
                }
                path.line_to(point(last));
            })
        };
        let pen = |color, width| {
            Stroke::default()
                .with_color(color)
                .with_width(width)
                .with_line_join(canvas::LineJoin::Round)
        };
        if stacked {
            if main_end - area.y < 16. || scale <= 0. {
                return;
            }
            let count = 1 + overlays.len();
            let h = 14.;
            let min_cy = area.y + h * 0.5 + 1.;
            let max_cy = (main_end - h * 0.5 - 1.).max(min_cy);
            let mut last_label_y: Option<f32> = None;
            let mut draw_trace_label =
                |frame: &mut Frame, ox: f32, zy: f32, text: &str, col: Color| {
                    if text.is_empty() {
                        return;
                    }
                    let cy = (zy - 9.).clamp(min_cy, max_cy);
                    if last_label_y.is_some_and(|prev| (cy - prev).abs() < h + 1.) {
                        return;
                    }
                    last_label_y = Some(cy);
                    let shown: String = if text.chars().count() > 22 {
                        let mut s: String = text.chars().take(21).collect();
                        s.push('…');
                        s
                    } else {
                        text.to_owned()
                    };
                    let w = shown.chars().count() as f32 * 6.5 + 8.;
                    let min_cx = ox + w * 0.5 + 4.;
                    let max_cx = (right - w * 0.5 - 2.).max(min_cx);
                    let cx = (ox + x.length - w * 0.5 - 4.).clamp(min_cx, max_cx);
                    frame.fill_rectangle(
                        Point::new(cx - w * 0.5, cy - h * 0.5),
                        Size::new(w, h),
                        Color::WHITE.scale_alpha(0.88),
                    );
                    caption(frame, cx, cy, shown, col);
                };
            if total_dx > 1. {
                line(
                    frame,
                    area.x + x.length,
                    zero,
                    area.x + total_dx + x.length,
                    zero - total_rise,
                    RULE.scale_alpha(0.6),
                );
            }
            // Draw back-to-front (top trace down to active trace 0) so foreground traces stay crisp.
            for k in (0..count).rev() {
                let frac = k as f32 / (count - 1) as f32;
                let ox = area.x + total_dx * frac;
                let zero_k = zero - lane_step * k as f32;
                let base_color = if k == 0 { RULE } else { GUIDE };
                line(frame, ox, zero_k, ox + x.length, zero_k, base_color);
                let y_k = |v: f64| (zero_k - (v * scale) as f32).clamp(y_lo, y_hi);
                if k == 0 {
                    if let Some(sim) = self.simulation {
                        frame.stroke(
                            &trace(x, &|i| y_k(sim[i])),
                            pen(BLUE.scale_alpha(0.75), 1.15),
                        );
                    }
                    if let Some(preview) = self.preview {
                        frame.stroke(&trace(x, &|i| y_k(preview[i])), pen(PREVIEW, 1.55));
                    }
                    frame.stroke(&trace(x, &|i| y_k(data[i].re)), pen(INK, 1.35));
                    if let Some(part) = self.component {
                        frame.stroke(&trace(x, &|i| y_k(part[i])), pen(COMPONENT, 1.65));
                    }
                    draw_trace_label(frame, ox, zero_k, &self.active_label, INK);
                } else {
                    let (other, _, factor, color, ov_idx) = overlays[k - 1];
                    let lbl = self.overlays[ov_idx].label.as_str();
                    let shifted = Scale::new(&self.data.axes[0], self.view.x, ox, x.length);
                    if let Some(aligned) = shifted.aligned(&other.axes[0]) {
                        frame.stroke(
                            &trace(aligned, &|i| y_k(other.data[i].re * factor)),
                            pen(color.scale_alpha(0.92), 1.2),
                        );
                    }
                    draw_trace_label(frame, ox, zero_k, lbl, color);
                }
            }
        } else {
            line(frame, area.x, zero, axis_right, zero, RULE);
            for &(other, aligned, factor, color, _) in &overlays {
                frame.stroke(
                    &trace(aligned, &|i| value_y(other.data[i].re * factor)),
                    pen(color.scale_alpha(0.88), 1.2),
                );
            }
            // A solid underlay preserves the fitted extrema even when they
            // fall in a dash gap. The dashes distinguish coincident traces.
            let fitted = self.simulation.map(|sim| trace(x, &|i| fit_y(sim[i])));
            if let Some(path) = &fitted {
                frame.stroke(path, pen(BLUE.scale_alpha(0.66), 1.15));
            }
            if let Some(preview) = self.preview {
                frame.stroke(&trace(x, &|i| value_y(preview[i])), pen(PREVIEW, 1.65));
            }
            frame.stroke(&trace(x, &|i| value_y(data[i].re)), pen(INK, 1.35));
            if let Some(path) = &fitted {
                let mut dash = pen(BLUE, 1.2);
                if gap == 0. {
                    dash.line_dash.segments = &[4., 5.];
                }
                frame.stroke(path, dash);
            }
            if let Some(part) = self.component {
                frame.stroke(&trace(x, &|i| fit_y(part[i])), pen(COMPONENT, 1.75));
            }
        }
        if let Some(res) = self.residual {
            let max = x.indices().map(|i| res[i].abs()).fold(0., f64::max);
            let show_scale = end - main_end >= 50. && max > 0.;
            let start = main_end + if show_scale { 17. } else { 0. };
            let (lo, hi) = x.indices().fold((0_f64, 0_f64), |(lo, hi), i| {
                (lo.min(res[i]), hi.max(res[i]))
            });
            let shared = (hi - lo) * scale <= f64::from(end - start - 4.)
                && (close || max * scale > f64::from(end - start) * 0.3);
            let mid = if shared {
                ((start + end) / 2.).clamp(
                    start + 2. + (hi * scale) as f32,
                    end - 2. + (lo * scale) as f32,
                )
            } else {
                (start + end) / 2.
            };
            let residual_scale = if shared {
                scale
            } else if max > 0. {
                f64::from((end - start) * 0.44 * self.view.gain) / max
            } else {
                0.
            };
            line(frame, area.x, main_end, axis_right, main_end, GUIDE);
            line(frame, area.x, mid, axis_right, mid, RULE);
            if show_scale {
                caption(
                    frame,
                    area.x + 93.,
                    main_end + 11.,
                    if shared {
                        "Residual · same scale as trace".into()
                    } else {
                        format!("Residual · ×{:.2} vs trace", residual_scale / scale)
                    },
                    CORAL,
                );
            }
            frame.stroke(
                &trace(x, &|i| {
                    (mid - (res[i] * residual_scale) as f32).clamp(start, end)
                }),
                pen(CORAL, 1.1),
            );
        }

        if self.peaks.is_empty() {
            return;
        }
        // Keep group centers while individual splittings are unresolved on
        // screen. At higher magnification the picked lines become useful.
        let overview = x.overview() && self.tool != Tool::Pick;
        if self.tool == Tool::Pick {
            for &ppm in self.peaks {
                let px = x.at_ppm(ppm);
                if !(area.x..=axis_right).contains(&px) {
                    continue;
                }
                let v = data[x.sample(px).round() as usize].re;
                let y = value_y(v);
                let ink = if v < 0. { CORAL } else { BLUE };
                frame.fill(&Path::circle(Point::new(px, y), 2.5), ink);
            }
        }
        if stacked {
            return;
        }
        let mut peaks = Vec::new();
        let mut add = |ppm: f64, site: Option<&str>, manual: bool, priority: u8| {
            let px = x.at_ppm(ppm);
            if !(area.x..=right).contains(&px) {
                return;
            }
            let high = x.sample(px - 3.).floor() as usize;
            let low = x.sample(px + 3.).ceil() as usize;
            let intensity = (high..=low)
                .map(|i| data[i].re.max(self.simulation.map_or(0., |s| s[i])))
                .fold(0., f64::max);
            let rank = (self.selected == Some(ppm), site.is_some(), priority);
            peaks.push((rank, intensity, ppm, px, site.map(str::to_owned), manual));
        };
        if self.tool != Tool::Pick {
            for (ppm, site, manual) in &self.assignments {
                add(*ppm, Some(site), *manual, if *manual { 3 } else { 2 });
            }
        }
        // Give the center of a resolved solvent triplet priority over its
        // side lines, which often share the same pixel in a full ¹³C sweep.
        if let Some(center) = carbon_solvent {
            add(center, None, false, 1);
        }
        if overview {
            for m in self.groups {
                add(m.ppm, None, false, 1);
            }
        }
        for &ppm in self.peaks {
            if !overview
                || self.selected == Some(ppm)
                || !self
                    .groups
                    .iter()
                    .any(|g| (g.ppm - ppm).abs() * x.axis.frequency_mhz <= 16.)
            {
                add(ppm, None, false, 0);
            }
        }
        // Nearby lines can share one pixel and the same collision envelope.
        // In that case label the stronger line, not the first one in ppm order.
        let amplitude =
            |ppm| data[(x.sample(x.at_ppm(ppm)).round() as usize).min(data.len() - 1)].re;
        peaks.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.total_cmp(&a.1))
                .then_with(|| amplitude(b.2).total_cmp(&amplitude(a.2)))
        });
        // Only collapse anchors that are visually unresolved. Do this before
        // placing text so a displaced label cannot hide its neighbor's anchor.
        let mut anchors: Vec<f32> = Vec::new();
        peaks.retain(|&(rank, _, _, px, _, _)| {
            // Overview multiplets can remain distinct even at two pixels.
            // Keep the wider exclusion for individual lines of a multiplet.
            let separation = match rank.2 {
                3 | 2 => 0.,
                1 => 2.,
                _ => 8.,
            };
            if anchors.iter().any(|other| (other - px).abs() < separation) {
                return false;
            }
            anchors.push(px);
            true
        });
        let mut requests = Vec::new();
        let mut values = Vec::new();
        let mut used_tags = vec![false; self.signal_tags.len()];
        for (_, intensity, ppm, px, site, is_manual) in &peaks {
            let (ppm, px) = (*ppm, *px);
            let user_tag = self
                .signal_tags
                .iter()
                .enumerate()
                .find(|(idx, ([lo, hi], _))| !used_tags[*idx] && (*lo..=*hi).contains(&ppm))
                .map(|(idx, (_, label))| {
                    used_tags[idx] = true;
                    *label
                });
            let (tag, color) = if let Some(tag) = user_tag {
                (tag, PREVIEW)
            } else if let Some(site) = site.as_deref() {
                (
                    site,
                    if *is_manual {
                        COMPONENT
                    } else if site.ends_with('?') {
                        MUTED
                    } else {
                        BLUE
                    },
                )
            } else if carbon_solvent.is_some_and(|center| (ppm - center).abs() < 0.02) {
                ("CDCl₃?", MUTED)
            } else {
                match crate::work::origin(self.data, ppm) {
                    "Assumed TMS" => ("TMS?", MUTED),
                    "Assumed DSS" => ("DSS?", MUTED),
                    "Possible CHCl₃" => ("CHCl₃?", MUTED),
                    _ => ("", INK),
                }
            };
            let ppm = if ppm.abs() < 0.0005 { 0. } else { ppm };
            let value = format!("{ppm:.3}");
            let half = 2. + 3.7 * value.len().max(tag.chars().count()) as f32;
            requests.push(Caption {
                anchor: Point::new(px, value_y(*intensity) - 3.),
                half,
                height: if tag.is_empty() { 18. } else { 33. },
            });
            values.push((tag, value, color));
        }
        // Clear the full horizontal footprint of the captions and their
        // leaders, including neighboring lines clipped by high gain.
        let trace_top = |left, right| {
            let mut peak_top = main_end;
            let range = |axis: Scale<'_>| {
                axis.sample(left).floor() as usize..=axis.sample(right).ceil() as usize
            };
            for i in range(x) {
                peak_top = peak_top.min(value_y(data[i].re));
                if let Some(sim) = self.simulation {
                    peak_top = peak_top.min(fit_y(sim[i]));
                }
                if let Some(part) = self.component {
                    peak_top = peak_top.min(fit_y(part[i]));
                }
                if let Some(preview) = self.preview {
                    peak_top = peak_top.min(value_y(preview[i]));
                }
            }
            for &(other, aligned, factor, _, _) in &overlays {
                for i in range(aligned) {
                    peak_top = peak_top.min(value_y(other.data[i].re * factor));
                }
            }
            peak_top
        };
        // Guarantee room for the chosen row count even over the tallest point.
        let room = Size::new(frame.width(), top - label_top);
        for placed in callouts::layout(&requests, room, false, trace_top) {
            let (tag, ref value, color) = values[placed.index];
            let rect = placed.rect;
            let baseline = rect.y + rect.height - 9.;
            callout(
                frame,
                &placed,
                if tag.is_empty() {
                    RULE
                } else {
                    color.scale_alpha(0.65)
                },
            );
            label(
                frame,
                rect.center_x(),
                baseline,
                value.clone(),
                if tag.is_empty() { INK } else { color },
            );
            if !tag.is_empty() {
                caption(frame, rect.center_x(), baseline - 15., tag.into(), color);
            }
        }
    }

    fn contours(&self, frame: &mut Frame, x: Scale<'_>, y: Scale<'_>) {
        let data = &self.data.data;
        let n = x.axis.points;
        let max = data.iter().map(|v| v.re.abs()).fold(0., f64::max);
        if max == 0. {
            return;
        }
        // Avoid tessellating every noise fluctuation when the display gain
        // increases. The noise estimate is shared by both signs of the map.
        let mut sample: Vec<_> = data
            .iter()
            .step_by(data.len().div_ceil(4096))
            .map(|v| v.re.abs())
            .collect();
        let middle = sample.len() / 2;
        let median = *sample.select_nth_unstable_by(middle, f64::total_cmp).1;
        let floor = (max * 0.018 / self.view.gain as f64).max((median * 5.).min(max * 0.8));
        let mut positive = canvas::path::Builder::new();
        let mut negative = canvas::path::Builder::new();
        let ix = x.indices();
        let iy = y.indices();
        // Project only the visible rectangle. Magnitudes include cross-peaks
        // of either sign; the contour colors carry the phase information.
        let mut direct = vec![0_f64; ix.clone().count()];
        let mut indirect = vec![0_f64; iy.clone().count()];
        for (j, row) in iy.clone().zip(&mut indirect) {
            for (i, col) in ix.clone().zip(&mut direct) {
                let v = data[j * n + i].re.abs();
                *col = col.max(v);
                *row = row.max(v);
            }
        }
        let amplitude = direct.iter().copied().fold(0., f64::max);
        if amplitude == 0. {
            return;
        }
        let top = y.origin + y.length;
        let right = x.origin + x.length;
        // Draw external 1D marginal trace when attached, falling back to internal max projection.
        let mut draw_external = |ext: &Dataset, scale: Scale<'_>, horizontal: bool| -> bool {
            let p_a = scale.ppm(scale.origin);
            let p_b = scale.ppm(scale.origin + scale.length);
            let Some((first, last, lo_v, hi_v)) = external_trace_bounds(ext, p_a, p_b) else {
                return false;
            };
            let ext_axis = &ext.axes[0];
            let span = hi_v - lo_v;
            let band = 34_f32;
            let zero_off = (band * (-lo_v / span) as f32).clamp(0., band);
            let val_off = |v: f64| (band * ((v - lo_v) / span) as f32).clamp(0., band);
            let span_px = scale.length.abs().max(1.) as usize;
            let step = ((last - first) / span_px).max(1);
            let map_pt = |i: usize| {
                let t = scale.at_ppm(ext_axis.ppm(i));
                let off = val_off(ext.data[i].re);
                if horizontal {
                    Point::new(t.clamp(x.origin, right), top - 7. - off)
                } else {
                    Point::new(right + 7. + off, t.clamp(top, y.origin))
                }
            };
            // Subtle baseline rule aligned to zero
            if horizontal {
                line(
                    frame,
                    x.origin,
                    top - 7. - zero_off,
                    right,
                    top - 7. - zero_off,
                    GUIDE,
                );
            } else {
                line(
                    frame,
                    right + 7. + zero_off,
                    top,
                    right + 7. + zero_off,
                    y.origin,
                    GUIDE,
                );
            }
            let path = Path::new(|path| {
                path.move_to(map_pt(first));
                for i in (first + 1..last).step_by(step) {
                    let (mut min_i, mut max_i) = (i, i);
                    let mut min_v = ext.data[i].re;
                    let mut max_v = min_v;
                    for j in i + 1..(i + step).min(last) {
                        let v = ext.data[j].re;
                        if v < min_v {
                            min_v = v;
                            min_i = j;
                        }
                        if v > max_v {
                            max_v = v;
                            max_i = j;
                        }
                    }
                    path.line_to(map_pt(min_i.min(max_i)));
                    if min_i != max_i {
                        path.line_to(map_pt(min_i.max(max_i)));
                    }
                }
                path.line_to(map_pt(last));
            });
            frame.stroke(
                &path,
                Stroke::default()
                    .with_color(INK)
                    .with_width(1.15)
                    .with_line_join(canvas::LineJoin::Round),
            );
            true
        };
        let drew_f2 = self.f2_trace.is_some_and(|ext| draw_external(ext, x, true));
        let drew_f1 = self
            .f1_trace
            .is_some_and(|ext| draw_external(ext, y, false));
        for (scale, projection, horizontal, skip) in
            [(x, direct, true, drew_f2), (y, indirect, false, drew_f1)]
        {
            if skip {
                continue;
            }
            let path = Path::new(|path| {
                for (index, v) in scale.indices().zip(projection) {
                    let t = scale.pixel(index as f64);
                    let h = 34. * (v / amplitude) as f32;
                    let point = if horizontal {
                        Point::new(t.clamp(x.origin, right), top - 7. - h)
                    } else {
                        Point::new(right + 7. + h, t.clamp(top, y.origin))
                    };
                    if index == *scale.indices().start() {
                        path.move_to(point);
                    } else {
                        path.line_to(point);
                    }
                }
            });
            frame.stroke(
                &path,
                Stroke::default()
                    .with_color(INK)
                    .with_width(1.1)
                    .with_line_join(canvas::LineJoin::Round),
            );
        }
        for j in *iy.start()..*iy.end() {
            for i in *ix.start()..*ix.end() {
                let k = j * n + i;
                let values = [
                    data[k].re,
                    data[k + 1].re,
                    data[k + n + 1].re,
                    data[k + n].re,
                ];
                let [a, b, c, d] = values;
                let high = a.max(b).max(c).max(d);
                let low = a.min(b).min(c).min(d);
                if high < floor && low > -floor {
                    continue;
                }
                let mut level = floor;
                while level <= high.max(-low) {
                    for (target, path) in [(level, &mut positive), (-level, &mut negative)] {
                        if target <= low || target > high {
                            continue;
                        }
                        // March around the cell, interpolating the exact position
                        // of each crossing. Resolve saddle points by the sign of
                        // the bilinear interpolant's determinant.
                        let mut crossings = [Point::ORIGIN; 4];
                        let mut count = 0;
                        for edge in 0..4 {
                            let u = values[edge];
                            let v = values[(edge + 1) % 4];
                            if (u >= target) == (v >= target) {
                                continue;
                            }
                            let t = (target - u) / (v - u);
                            let (dx, dy) = match edge {
                                0 => (t, 0.),
                                1 => (1., t),
                                2 => (1. - t, 1.),
                                _ => (0., 1. - t),
                            };
                            let px = x.pixel(i as f64 + dx).clamp(x.origin, x.origin + x.length);
                            let py = y.pixel(j as f64 + dy).clamp(y.origin + y.length, y.origin);
                            crossings[count] = Point::new(px, py);
                            count += 1;
                        }
                        if count == 4 && (a - target) * (c - target) < (b - target) * (d - target) {
                            crossings.rotate_left(1);
                        }
                        for segment in crossings[..count].as_chunks::<2>().0 {
                            path.move_to(segment[0]);
                            path.line_to(segment[1]);
                        }
                    }
                    level *= 1.75;
                }
            }
        }
        for (path, color) in [(positive, BLUE), (negative, CORAL)] {
            frame.stroke(
                &path.build(),
                Stroke::default()
                    .with_color(color)
                    .with_width(1.15)
                    .with_line_cap(canvas::LineCap::Round),
            );
        }
    }

    fn draw_volumes_2d(
        &self,
        frame: &mut Frame,
        x: Scale<'_>,
        y: Scale<'_>,
        area: Rectangle,
    ) -> Vec<Rectangle> {
        let mut occupied = Vec::new();
        if self.volumes_2d.is_empty() {
            return occupied;
        }
        let right = area.x + area.width;
        let bottom = area.y + area.height;
        for (idx, box2d) in self.volumes_2d.iter().enumerate() {
            let x0 = x.at_ppm(box2d.x_ppm[0].max(box2d.x_ppm[1]));
            let x1 = x.at_ppm(box2d.x_ppm[0].min(box2d.x_ppm[1]));
            let ya = y.at_ppm(box2d.y_ppm[0].max(box2d.y_ppm[1]));
            let yb = y.at_ppm(box2d.y_ppm[0].min(box2d.y_ppm[1]));
            let l = x0.min(x1).max(area.x);
            let r = x0.max(x1).min(right);
            let t = ya.min(yb).max(area.y);
            let b = ya.max(yb).min(bottom);
            if r <= l + 1. || b <= t + 1. {
                continue;
            }
            let active = self.selected_volume_2d == Some(idx);
            let caution = box2d.caution();
            let color = if caution {
                PREVIEW
            } else if box2d.volume < 0. {
                CORAL
            } else {
                INTEGRAL
            };
            let rect = Rectangle::new(Point::new(l, t), Size::new(r - l, b - t));
            frame.fill_rectangle(
                rect.position(),
                rect.size(),
                color.scale_alpha(if active { 0.16 } else { 0.07 }),
            );
            frame.stroke_rectangle(
                rect.position(),
                rect.size(),
                Stroke::default()
                    .with_color(color.scale_alpha(if active { 0.95 } else { 0.72 }))
                    .with_width(if active { 1.8 } else { 1.15 }),
            );
            let text = match self.volume_scale {
                Some(sc) => {
                    let s = crate::work::area_number(box2d.volume * sc, 2);
                    if caution { format!("≈{s}") } else { s }
                }
                None => {
                    if caution {
                        format!("≈{:.2e}", box2d.volume)
                    } else {
                        format!("{:.2e}", box2d.volume)
                    }
                }
            };
            let w = text.chars().count() as f32 * 6.8 + 8.;
            let h = 15.;
            let min_cx = area.x + w * 0.5 + 2.;
            let max_cx = (right - w * 0.5 - 2.).max(min_cx);
            let min_cy = area.y + h * 0.5 + 2.;
            let max_cy = (bottom - h * 0.5 - 2.).max(min_cy);
            let candidates = [
                (r + w * 0.5 + 3., t + h * 0.5),
                (l - w * 0.5 - 3., t + h * 0.5),
                ((l + r) * 0.5, t - h * 0.5 - 3.),
                ((l + r) * 0.5, b + h * 0.5 + 3.),
                (r + w * 0.5 + 3., b - h * 0.5),
                (l - w * 0.5 - 3., b - h * 0.5),
            ];
            let mut chosen = None;
            for (cand_x, cand_y) in candidates {
                let cx = cand_x.clamp(min_cx, max_cx);
                let cy = cand_y.clamp(min_cy, max_cy);
                let badge = Rectangle::new(Point::new(cx - w * 0.5, cy - h * 0.5), Size::new(w, h));
                if !occupied.iter().any(|o| o.intersects(&badge)) {
                    chosen = Some((cx, cy, badge));
                    break;
                }
            }
            let (cx, cy, badge) = chosen.unwrap_or_else(|| {
                let cx = (r + w * 0.5 + 3.).clamp(min_cx, max_cx);
                let cy = (t + h * 0.5).clamp(min_cy, max_cy);
                (
                    cx,
                    cy,
                    Rectangle::new(Point::new(cx - w * 0.5, cy - h * 0.5), Size::new(w, h)),
                )
            });
            frame.fill_rectangle(
                badge.position(),
                badge.size(),
                Color::WHITE.scale_alpha(0.92),
            );
            label(frame, cx, cy, text, color);
            occupied.push(badge);
        }
        occupied
    }
}

/// Resolve the sample window and signed vertical span of an external 1D trace overlapping `[p_a, p_b]`.
/// Returns `None` if the external 1D sweep has fewer than two overlapping samples or zero signal span.
pub(crate) fn external_trace_bounds(
    ext: &Dataset,
    p_a: f64,
    p_b: f64,
) -> Option<(usize, usize, f64, f64)> {
    let ext_axis = ext.axes.first()?;
    if ext.data.len() < ext_axis.points || ext_axis.points < 2 {
        return None;
    }
    let step = ext_axis.step_ppm();
    if !step.is_finite() || step <= 0. {
        return None;
    }
    let hi_ppm = p_a.max(p_b);
    let lo_ppm = p_a.min(p_b);
    let max_i = ext_axis.points - 1;
    let ext_hi = ext_axis.ppm(0);
    let ext_lo = ext_axis.ppm(max_i);
    if lo_ppm > ext_hi || hi_ppm < ext_lo {
        return None;
    }
    let s0 = ((ext_hi - hi_ppm) / step).floor().clamp(0., max_i as f64) as usize;
    let s1 = ((ext_hi - lo_ppm) / step).ceil().clamp(0., max_i as f64) as usize;
    let (first, last) = (s0.min(s1), s0.max(s1));
    if first >= last {
        return None;
    }
    let (mut lo_v, mut hi_v) = (0_f64, 0_f64);
    for sample in &ext.data[first..=last] {
        let v = sample.re;
        if v.is_finite() {
            lo_v = lo_v.min(v);
            hi_v = hi_v.max(v);
        }
    }
    (hi_v > lo_v).then_some((first, last, lo_v, hi_v))
}

/// Whether `ext` has drawable signal overlapping the visible normalized range `[a, b]` of `axis`.
pub(crate) fn external_trace_covers(ext: &Dataset, axis: &Axis, range: [f64; 2]) -> bool {
    if axis.points < 2 {
        return false;
    }
    let span = (axis.points - 1) as f64;
    let step = axis.step_ppm();
    let p_a = axis.ppm(0) - range[0] * span * step;
    let p_b = axis.ppm(0) - range[1] * span * step;
    external_trace_bounds(ext, p_a, p_b).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;
    use canvas::Program;

    #[test]
    fn snap_skips_small_fluctuations_on_a_nearby_peak_but_allows_local_recovery() {
        let mut spectrum = Dataset {
            axes: vec![axis()],
            data: vec![renmr::C::new(0., 0.); 1001],
            processed: true,
            ..Default::default()
        };
        spectrum.data[500].re = 1.;
        spectrum.data[503].re = 0.002;
        let snap = |s: &Dataset, radius: f64| {
            let axis = axis();
            let center = axis.ppm(503);
            nearest_peak(s, center - radius, center + radius, 0.001)
                .unwrap()
                .index
        };
        assert_eq!(snap(&spectrum, 0.04), 500);
        spectrum.data[503].re = 0.00055;
        assert_eq!(snap(&spectrum, 0.01), 503);
        spectrum.data[503].re = 0.4;
        assert_eq!(snap(&spectrum, 0.04), 503);
    }

    #[test]
    fn integral_strip_yields_to_short_views_and_preserves_fit_separation() {
        let data = Dataset {
            axes: vec![axis()],
            data: vec![renmr::C::new(1., 0.); 1001],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        plot.regions = &[(5.1, 4.9, 0.2)];
        plot.peaks = &[5.];
        plot.simulation = Some(&[1.; 1001]);
        plot.residual = Some(&[0.; 1001]);
        plot.fit_offset = 25;
        let x = Scale::new(&data.axes[0], plot.view.x, 20., 900.);
        for height in [160., 400.] {
            let area = Rectangle::new(Point::new(20., 24.), Size::new(900., height));
            let g = plot.geometry(x, area);
            assert_eq!(g.label_top > area.y, height == 400.);
            assert!((g.gap - 0.25 * g.scale as f32).abs() < 0.001);
            assert!(g.zero + g.gap < g.main_end && g.main_end < g.end);
        }
    }

    #[test]
    fn wheel_zoom_preserves_anchor_and_pan_stays_in_bounds() {
        let zoomed = window([0., 1.], 0.25, 0.5, 0., 1000);
        assert_eq!(zoomed, [0.125, 0.625]);
        assert_eq!(window(zoomed, 0., 1., 2., 1000), [0.5, 1.]);
        assert_eq!(window(zoomed, 0.25, 2., 0., 1000), [0., 1.]);
    }

    #[test]
    fn indirect_axis_descends_upward_and_ticks_round_trip() {
        let axis = axis();
        let y = Scale::new(&axis, [0.25, 0.75], 550., -500.);
        assert!(y.ppm(550.) > y.ppm(50.));
        let ticks: Vec<_> = y.ticks(42.).filter_map(|(p, v)| Some((p, v?))).collect();
        assert!(ticks.len() >= 5);
        for (pixel, label) in ticks {
            assert!((y.ppm(pixel) - label.parse::<f64>().unwrap()).abs() < 1e-5);
        }
    }

    fn axis() -> Axis {
        Axis {
            nucleus: "1H".into(),
            points: 1001,
            width_hz: 5005.,
            frequency_mhz: 500.,
            center_ppm: 5.,
            ..Default::default()
        }
    }

    fn plot<'a>(data: &'a Dataset, cache: &'a canvas::Cache) -> Plot<'a> {
        Plot {
            data,
            true_scale: false,
            active_label: String::new(),
            overlays: Vec::new(),
            stack: crate::work::StackSettings::default(),
            f2_trace: None,
            f1_trace: None,
            volumes_2d: &[],
            volume_scale: None,
            selected_volume_2d: None,
            groups: &[],
            signal_tags: vec![],
            assignments: vec![],
            manual_cross: vec![],
            simulation: None,
            component: None,
            fit_offset: 0,
            preview: None,
            residual: None,
            peaks: &[],
            auto_cutoff: 0.,
            peak_percent: 1.,
            secondary_start: usize::MAX,
            cross: &[],
            integral_scale: Some(1.),
            checks: &[],
            compare_integral: false,
            regions: &[],
            selected: None,
            pivot: None,
            phase_angles: None,
            indirect_selected: None,
            cache,
            view: View {
                x: [0.25, 0.75],
                ..Default::default()
            },
            tool: Tool::Zoom,
        }
    }

    #[test]
    fn vertical_phase_drag_locks_direction_and_uses_the_initial_angles() {
        use mouse::{Button::*, Event::*};
        let data = Dataset {
            axes: vec![axis()],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        plot.pivot = Some(7.5);
        plot.phase_angles = Some([12.25, -40.]);
        let bounds = Rectangle::new(Point::ORIGIN, Size::new(840., 468.));
        let mut state = State::default();
        let mouse = |plot: &Plot<'_>, state: &mut State, x, y, button: Option<mouse::Event>| {
            let position = Point::new(x, y);
            plot.update(
                state,
                &Event::Mouse(button.unwrap_or(CursorMoved { position })),
                bounds,
                mouse::Cursor::Available(position),
            )
            .and_then(|a| a.into_inner().0)
        };
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Left)));
        assert!(mouse(&plot, &mut state, 422., 197., None).is_none());
        assert!(matches!(
            mouse(&plot, &mut state, 422., 180., None),
            Some(Action::Phase(0, 22.25))
        ));
        plot.phase_angles = Some([22.25, -40.]);
        assert!(matches!(
            mouse(&plot, &mut state, 500., 210., None),
            Some(Action::Phase(0, 7.25))
        ));
        assert!(!matches!(
            mouse(&plot, &mut state, 500., 210., Some(ButtonReleased(Left))),
            Some(Action::View(_) | Action::Select(_))
        ));
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Left)));
        assert!(matches!(
            mouse(&plot, &mut state, 420., 140., Some(ButtonReleased(Left))),
            Some(Action::Phase(0, 52.25))
        ));
        state.alt = true;
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Right)));
        assert!(matches!(
            mouse(&plot, &mut state, 419., 240., None),
            Some(Action::Phase(1, -44.))
        ));
        mouse(&plot, &mut state, 419., 240., Some(ButtonReleased(Right)));
        assert!(state.drag.is_none());
        state.alt = false;
        state.shift = true;
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Left)));
        assert!(matches!(
            mouse(&plot, &mut state, 420., 160., None),
            Some(Action::Phase(1, 0.))
        ));
        mouse(&plot, &mut state, 420., 160., Some(ButtonReleased(Left)));
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Left)));
        assert!(matches!(
            mouse(&plot, &mut state, 420., 200., Some(ButtonReleased(Left))),
            Some(Action::Pivot(_))
        ));
        state.shift = false;
        // Horizontal intent stays zoom even if the pointer later moves vertically.
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Left)));
        mouse(&plot, &mut state, 450., 201., None);
        assert!(mouse(&plot, &mut state, 450., 90., None).is_none());
        assert!(matches!(
            mouse(&plot, &mut state, 450., 90., Some(ButtonReleased(Left))),
            Some(Action::View(_))
        ));
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Right)));
        assert!(matches!(
            mouse(&plot, &mut state, 480., 201., None),
            Some(Action::View(_))
        ));
        mouse(&plot, &mut state, 480., 201., Some(ButtonReleased(Right)));
        plot.pivot = None;
        mouse(&plot, &mut state, 420., 200., Some(ButtonPressed(Left)));
        assert!(mouse(&plot, &mut state, 420., 180., None).is_none());
        assert!(matches!(
            mouse(&plot, &mut state, 420., 180., Some(ButtonReleased(Left))),
            Some(Action::Select(_))
        ));
    }

    #[test]
    fn cross_peak_snap_uses_both_screen_coordinates_and_preserves_sign() {
        let carbon = Axis {
            nucleus: "13C".into(),
            frequency_mhz: 125.,
            width_hz: 25025.,
            center_ppm: 100.,
            ..axis()
        };
        let data = Dataset {
            axes: vec![axis(), carbon],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        let bounds = Rectangle::new(Point::new(80., 50.), Size::new(925., 504.));
        let area = plot.area(bounds.size());
        let x = Scale::new(&data.axes[0], plot.view.x, area.x, area.width);
        let y = Scale::new(
            &data.axes[1],
            plot.view.y,
            area.y + area.height,
            -area.height,
        );
        let peaks = [
            Peak2D {
                x_ppm: x.ppm(410.),
                y_ppm: y.ppm(230.),
                height: 9.,
            },
            Peak2D {
                x_ppm: x.ppm(415.),
                y_ppm: y.ppm(220.),
                height: -4.,
            },
        ];
        plot.cross = &peaks;
        let pixel = Point::new(411., 222.);
        let pick = plot.nearest_cross(x, y, pixel).unwrap();
        assert_eq!(pick.height, -4.);
        assert!(pick.y_ppm < peaks[0].y_ppm);
        let click = |p: Point| {
            let mut state = State::default();
            let cursor = mouse::Cursor::Available(Point::new(bounds.x + p.x, bounds.y + p.y));
            let mut gesture = |e| {
                plot.update(&mut state, &Event::Mouse(e), bounds, cursor)
                    .unwrap()
                    .into_inner()
                    .0
            };
            gesture(mouse::Event::ButtonPressed(mouse::Button::Left));
            let Some(Action::CrossPeak(f2, f1)) =
                gesture(mouse::Event::ButtonReleased(mouse::Button::Left))
            else {
                panic!("missing cross-peak")
            };
            (f2, f1)
        };
        assert_eq!(click(pixel), (peaks[1].x_ppm, peaks[1].y_ppm));
        assert_eq!(click(Point::new(411., 255.)), (x.ppm(411.), y.ppm(255.)));
    }

    #[test]
    fn overlay_matches_ppm_with_different_sampling_and_partial_overlap() {
        let primary = axis();
        let other = Axis {
            center_ppm: 7.,
            points: 801,
            width_hz: 2002.5,
            ..axis()
        };
        let x = Scale::new(&primary, [0.25, 0.75], 20., 900.);
        let aligned = x.aligned(&other).unwrap();
        assert!((aligned.origin - x.origin).abs() < 0.001);
        assert_eq!(*aligned.indices().end(), 800);
        for ppm in [5.1, 6., 7.5] {
            assert!((x.at_ppm(ppm) - aligned.at_ppm(ppm)).abs() < 0.001);
        }
        let disjoint = Axis {
            center_ppm: 15.,
            ..other
        };
        assert!(x.aligned(&disjoint).is_none());
    }

    #[test]
    fn hover_publishes_only_assignment_changes_and_clears_on_exit() {
        let data = Dataset {
            axes: vec![axis()],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        plot.assignments = vec![(data.axes[0].ppm(500), "C3".into(), false)];
        let mut state = State::default();
        let bounds = Rectangle::new(Point::ORIGIN, Size::new(840., 468.));
        let mut move_to = |x| {
            let position = Point::new(x, 200.);
            plot.update(
                &mut state,
                &Event::Mouse(mouse::Event::CursorMoved { position }),
                bounds,
                mouse::Cursor::Available(position),
            )
            .and_then(|action| action.into_inner().0)
        };
        assert!(matches!(move_to(422.), Some(Action::Hover(Some(_)))));
        assert!(move_to(425.).is_none());
        assert!(matches!(move_to(500.), Some(Action::Hover(None))));
        assert!(move_to(515.).is_none());
        assert!(matches!(move_to(420.), Some(Action::Hover(Some(_)))));
        assert!(matches!(move_to(-1.), Some(Action::Hover(None))));
    }

    #[test]
    fn overview_click_prioritizes_fits_then_groups_but_zoom_preserves_exact_ppm() {
        let data = Dataset {
            axes: vec![axis()],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        let center = data.axes[0].ppm(500);
        let groups = [Multiplet {
            ppm: center,
            interval_ppm: [center - 0.01, center + 0.01],
            label: "s".into(),
            additional_lines: 0,
            j_hz: None,
            area: 1.,
        }];
        plot.groups = &groups;
        let bounds = Rectangle::new(Point::ORIGIN, Size::new(840., 468.));
        let click = |plot: &Plot<'_>| {
            let mut state = State::default();
            let cursor = mouse::Cursor::Available(Point::new(425., 200.));
            let mut gesture = |e| {
                plot.update(&mut state, &Event::Mouse(e), bounds, cursor)
                    .unwrap()
                    .into_inner()
                    .0
            };
            gesture(mouse::Event::ButtonPressed(mouse::Button::Left));
            let Some(Action::Select(ppm)) =
                gesture(mouse::Event::ButtonReleased(mouse::Button::Left))
            else {
                panic!("missing selection")
            };
            ppm
        };
        assert_eq!(click(&plot), center);
        plot.assignments = vec![(center + 0.001, "C3".into(), false)];
        assert_eq!(click(&plot), center + 0.001);
        plot.view.x = [0.49, 0.51];
        assert!((click(&plot) - (center - 0.00125)).abs() < 1e-6);
    }

    #[test]
    fn alt_wheel_only_adjusts_gain_and_left_pan_keeps_span() {
        let data = Dataset {
            axes: vec![axis()],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        plot.tool = Tool::Pan;
        let mut state = State::default();
        let bounds = Rectangle::new(Point::ORIGIN, Size::new(840., 468.));
        let mut send = |event, x| {
            plot.update(
                &mut state,
                &event,
                bounds,
                mouse::Cursor::Available(Point::new(x, 200.)),
            )
            .and_then(|action| action.into_inner().0)
        };
        send(
            Event::Keyboard(iced::keyboard::Event::ModifiersChanged(
                iced::keyboard::Modifiers::ALT,
            )),
            420.,
        );
        let Some(Action::View(gain)) = send(
            Event::Mouse(mouse::Event::WheelScrolled {
                delta: mouse::ScrollDelta::Lines { x: 0., y: 1. },
            }),
            420.,
        ) else {
            panic!("gain unchanged")
        };
        assert_eq!(gain.gain, 1.25);
        assert_eq!(gain.x, plot.view.x);
        send(
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)),
            420.,
        );
        let Some(Action::View(panned)) = send(
            Event::Mouse(mouse::Event::CursorMoved {
                position: Point::new(620., 200.),
            }),
            620.,
        ) else {
            panic!("missing pan")
        };
        assert_eq!(panned.x, [0.125, 0.625]);
        assert!(
            send(
                Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)),
                620.
            )
            .is_none()
        );
    }

    #[test]
    fn reverse_drag_integrates_high_to_low_ppm_in_zoomed_view() {
        let data = Dataset {
            axes: vec![axis()],
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut plot = plot(&data, &cache);
        plot.tool = Tool::Integrate;
        let mut state = State::default();
        let bounds = Rectangle::new(Point::new(100., 50.), Size::new(840., 468.));
        let mut gesture = |e, x| {
            plot.update(
                &mut state,
                &Event::Mouse(e),
                bounds,
                mouse::Cursor::Available(Point::new(x, 200.)),
            )
            .unwrap()
            .into_inner()
            .0
        };
        gesture(mouse::Event::ButtonPressed(mouse::Button::Left), 720.);
        let Some(Action::Integrate(a, b)) =
            gesture(mouse::Event::ButtonReleased(mouse::Button::Left), 320.)
        else {
            panic!("missing integration")
        };
        assert!((a - data.axes[0].ppm(375)).abs() < 1e-6);
        assert!((b - data.axes[0].ppm(625)).abs() < 1e-6);
    }

    #[test]
    fn stacked_and_staggered_geometry_matches_threshold_picking_keeps_negative_lobes_and_handles_short_canvases()
     {
        let mut data = Dataset {
            axes: vec![axis()],
            data: vec![renmr::C::new(0., 0.); 1001],
            processed: true,
            ..Default::default()
        };
        // Equal positive and negative peaks (tests DEPT/APT negative headroom & B1 pick parity)
        data.data[400].re = 100.0;
        data.data[600].re = -100.0;
        let blank = Dataset {
            axes: vec![axis()],
            data: vec![renmr::C::new(0., 0.); 1001],
            processed: true,
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        for mode in [
            crate::work::StackMode::Overlay,
            crate::work::StackMode::Vertical,
            crate::work::StackMode::Staggered,
        ] {
            let mut p = plot(&data, &cache);
            p.stack.mode = mode;
            p.stack.stagger = 20;
            p.overlays = vec![
                OverlayTrace {
                    data: &data,
                    label: "T2".into(),
                    color: stack_color(0),
                },
                OverlayTrace {
                    data: &blank,
                    label: "Blank".into(),
                    color: stack_color(1),
                },
            ];
            let area = Rectangle::new(Point::new(20., 24.), Size::new(800., 500.));
            let x = Scale::new(&data.axes[0], p.view.x, area.x, p.x_width(area.width));
            let g = p.geometry(x, area);
            // Zero-amplitude blank overlay is kept so blank timepoints draw flat baselines
            assert_eq!(g.overlays.len(), 2);
            // Negative peak of -100 fits above main_end without clipping (I2)
            let neg_y = g.zero - (-100.0 * g.scale) as f32;
            assert!(
                neg_y <= g.main_end - 1.0,
                "negative peak clipped in {mode:?}: neg_y={neg_y}, main_end={}",
                g.main_end
            );
            // Threshold picking at 50% of active peak round-trips back to +50.0 (B1)
            let y_half = g.zero - (50.0 * g.scale) as f32;
            let picked_val = f64::from(g.zero - y_half) / g.scale;
            assert!(
                (picked_val - 50.0).abs() < 1e-3,
                "threshold pick mismatch in {mode:?}: got {picked_val}"
            );

            // Very short canvases must never panic (B2)
            for h in [1.0_f32, 10.0, 24.0, 50.0, 75.0] {
                let tiny = Rectangle::new(Point::new(20., 24.), Size::new(400., h));
                let xt = Scale::new(&data.axes[0], p.view.x, tiny.x, p.x_width(tiny.width));
                let gt = p.geometry(xt, tiny);
                assert!(gt.zero.is_finite());
            }
        }
    }

    #[test]
    fn staggered_wheel_zoom_stays_anchored_and_ignores_skewed_margin() {
        let data = Dataset {
            axes: vec![axis()],
            data: vec![renmr::C::new(1., 0.); 1001],
            processed: true,
            ..Default::default()
        };
        let cache = canvas::Cache::new();
        let mut p = plot(&data, &cache);
        p.stack.mode = crate::work::StackMode::Staggered;
        p.stack.stagger = 35;
        p.overlays = vec![OverlayTrace {
            data: &data,
            label: "T2".into(),
            color: stack_color(0),
        }];
        let bounds = Rectangle::new(Point::ORIGIN, Size::new(840., 468.));
        let area = p.area(bounds.size());
        let axis_right = area.x + p.x_width(area.width);
        let mut state = State::default();

        // Click/wheel in the empty skewed margin past axis_right must be ignored (I6)
        let margin_pt = Point::new(axis_right + 40., 200.);
        let res = p.update(
            &mut state,
            &Event::Mouse(mouse::Event::WheelScrolled {
                delta: mouse::ScrollDelta::Lines { x: 0., y: 1. },
            }),
            bounds,
            mouse::Cursor::Available(margin_pt),
        );
        assert!(res.is_none(), "wheel in skewed margin should be ignored");

        // Wheel zoom at midpoint of axis stays centered on midpoint ppm
        let mid_pt = Point::new(area.x + p.x_width(area.width) * 0.5, 200.);
        let Some(Action::View(zoomed)) = p
            .update(
                &mut state,
                &Event::Mouse(mouse::Event::WheelScrolled {
                    delta: mouse::ScrollDelta::Lines { x: 0., y: 1. },
                }),
                bounds,
                mouse::Cursor::Available(mid_pt),
            )
            .and_then(|a| a.into_inner().0)
        else {
            panic!("expected zoom action")
        };
        let mid_before = 0.5 * (p.view.x[0] + p.view.x[1]);
        let mid_after = 0.5 * (zoomed.x[0] + zoomed.x[1]);
        assert!((mid_before - mid_after).abs() < 1e-6);
    }
}
