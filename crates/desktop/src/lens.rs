//! Local, descending-ppm views of a measured signal and its optional fit.
use crate::{NUM_FONT, UI_FONT};
use iced::{
    Color, Point, Rectangle, Renderer, Theme, color, mouse,
    widget::canvas::{self, Frame, Geometry, LineJoin, Path, Stroke, Text},
};
use renmr::{Dataset, process};

pub const SITE: Color = color!(0x872ba3);
pub const SATELLITE: Color = color!(0x008477);
const BLUE: Color = color!(0x245eea);
const INK: Color = color!(0x202939);
const MUTED: Color = color!(0x536075);

pub struct Lens<'a> {
    pub data: &'a Dataset,
    pub center: f64,
    /// Equal endpoints mark an individual line. A span marks an integral.
    pub highlight: Option<[f64; 2]>,
    pub endpoint_line: Option<[f64; 2]>,
    pub line_model: Option<process::LocalLineArea>,
    pub simulation: Option<&'a [f64]>,
    /// A site without the total simulation is displayed on its own scale.
    pub site: Option<std::sync::Arc<[f64]>>,
    pub satellites: Option<&'a [f64]>,
    pub span_hz: f64,
    pub j: Option<f64>,
    pub mini: bool,
    pub residual: Option<&'a [f64]>,
}

impl Lens<'_> {
    // Each side reaches at most halfway to the next picked line, except
    // when that would leave too few samples to inspect the local shape.
    pub(crate) fn line_span_hz(axis: &renmr::Axis, peaks: &[f64], ppm: f64, usual: f64) -> f64 {
        if axis.nucleus != "1H" {
            return usual;
        }
        let nearest = peaks
            .iter()
            .filter(|&&p| p != ppm)
            .map(|&p| (p - ppm).abs() * axis.frequency_mhz)
            .fold(usual, f64::min);
        nearest
            .max(12. * axis.step_ppm() * axis.frequency_mhz)
            .min(usual)
    }

    fn trace_scale(&self, height: f32, min: f64, max: f64) -> f64 {
        if max <= min {
            return 0.;
        }
        // Keep the stroke inside the highlight, with one scale for all layers.
        let inset = if self.highlight.is_some() { 8. } else { 0. };
        f64::from((height - inset).max(1.)) / (max - min)
    }

    // Shift the window at a sweep boundary instead of padding it with zeros.
    fn window(&self) -> Option<(usize, usize)> {
        let [axis] = self.data.axes.as_slice() else {
            return None;
        };
        let last = axis.points.checked_sub(1)?;
        if last == 0 || !(axis.ppm(last)..=axis.ppm(0)).contains(&self.center) {
            return None;
        }
        let center = (axis.ppm(0) - self.center) / axis.step_ppm();
        let bin = axis.width_hz / axis.points as f64;
        let span = (self.span_hz / bin).round().clamp(1., last as f64);
        let first = (center - 0.5 * span).round().clamp(0., last as f64 - span) as usize;
        Some((first, first + span as usize))
    }

    // The multiplet report stores an average J. Recover its actual line
    // positions for the bracket, preserving uneven inter-line distances.
    fn bracket(&self, first: usize, last: usize) -> Option<(Vec<f64>, f64)> {
        let j = self.j?;
        let axis = &self.data.axes[0];
        let mut peaks = process::peaks(self.data, 0.02);
        peaks.retain(|p| (first..=last).contains(&p.index));
        let threshold = peaks.first()?.height * 0.18;
        let mut lines: Vec<_> = peaks
            .iter()
            .take_while(|p| p.height >= threshold)
            .map(|p| p.ppm)
            .collect();
        if !(2..=4).contains(&lines.len()) {
            return None;
        }
        lines.sort_unstable_by(|a, b| b.total_cmp(a));
        let bin = axis.width_hz / axis.points as f64;
        let tolerance = (0.06 * j).max(bin).max(0.2);
        if j < 2. * bin
            || lines
                .windows(2)
                .any(|pair| ((pair[0] - pair[1]) * axis.frequency_mhz - j).abs() > tolerance)
        {
            return None;
        }
        let observed = (lines[0] - lines.last()?) * axis.frequency_mhz / (lines.len() - 1) as f64;
        Some((lines, observed))
    }
}

impl canvas::Program<()> for Lens<'_> {
    type State = ();

    fn draw(
        &self,
        _: &(),
        renderer: &Renderer,
        _: &Theme,
        bounds: Rectangle,
        _: mouse::Cursor,
    ) -> Vec<Geometry> {
        let Some((first, last)) = self.window() else {
            return vec![];
        };
        let mut frame = Frame::new(renderer, bounds.size());
        let axis = &self.data.axes[0];
        let hi = axis.ppm(first);
        let lo = axis.ppm(last);
        let (side, bottom) = if self.mini { (1., 2.) } else { (5., 27.) };
        let width = (bounds.width - 2. * side).max(1.);
        let at = |ppm: f64| side + width * ((hi - ppm) / (hi - lo)) as f32;
        let caption = |content, x, y, font, color| Text {
            content,
            position: Point::new(x, y),
            font,
            size: 11.into(),
            color,
            align_x: iced::Center.into(),
            align_y: iced::Center.into(),
            ..Text::default()
        };
        let line = |frame: &mut Frame, x, y, x2, y2, color| {
            frame.stroke(
                &Path::line(Point::new(x, y), Point::new(x2, y2)),
                Stroke::default().with_color(color),
            );
        };
        let mut top = if self.mini { 2. } else { 8. };
        if self.mini
            && let Some([ppm, _]) = self.highlight
        {
            line(
                &mut frame,
                at(ppm),
                top,
                at(ppm),
                bounds.height - bottom,
                BLUE.scale_alpha(0.6),
            );
        }
        if !self.mini {
            frame.fill_rectangle(Point::ORIGIN, bounds.size(), Color::WHITE);
            if let Some([high, low]) = self.highlight {
                let left = at(high).clamp(side, side + width);
                let right = at(low).clamp(side, side + width);
                if high > low {
                    let green = color!(0x137669);
                    frame.fill_rectangle(
                        Point::new(left, top),
                        iced::Size::new(right - left, bounds.height - bottom - top),
                        green.scale_alpha(0.075),
                    );
                    for x in [left, right] {
                        line(
                            &mut frame,
                            x,
                            top,
                            x,
                            bounds.height - bottom,
                            green.scale_alpha(0.6),
                        );
                    }
                } else {
                    line(
                        &mut frame,
                        left,
                        top,
                        left,
                        bounds.height - bottom,
                        BLUE.scale_alpha(0.4),
                    );
                }
            }
            if let Some((lines, j)) = self.bracket(first, last) {
                let a = at(lines[0]);
                let b = at(lines[lines.len() - 1]);
                if b - a >= 10. && bounds.width > 80. {
                    line(&mut frame, a, 19., b, 19., BLUE);
                    for ppm in lines {
                        let x = at(ppm);
                        line(&mut frame, x, 16., x, 23., BLUE);
                    }
                    let mid = ((a + b) * 0.5).clamp(40., bounds.width - 40.);
                    frame.fill_text(caption(format!("J = {j:.2} Hz"), mid, 8., UI_FONT, BLUE));
                    top = 30.;
                }
            }
            let y = bounds.height - 23.;
            let rule = color!(0xbac3d1);
            line(&mut frame, side, y, side + width, y, rule);
            let target = (hi - lo) * 48. / f64::from(width);
            let power = 10_f64.powf(target.log10().floor());
            let step = [1., 2., 5., 10.]
                .into_iter()
                .map(|s| s * power)
                .find(|s| *s >= target)
                .unwrap_or(10. * power);
            let digits = (-step.log10().floor()).max(0.) as usize;
            for n in (lo / step).ceil() as i64..=(hi / step).floor() as i64 {
                let ppm = n as f64 * step;
                let x = at(ppm);
                line(&mut frame, x, y, x, y + 4., rule);
                let value = format!("{ppm:.digits$}");
                let half = value.len() as f32 * 3.5;
                if x >= half && x + half < bounds.width - 27. {
                    frame.fill_text(caption(value, x, y + 14., NUM_FONT, MUTED));
                }
            }
            frame.fill_text(caption(
                "ppm".into(),
                bounds.width - 13.,
                y + 14.,
                UI_FONT,
                MUTED,
            ));
        }
        let simulation = self.simulation.filter(|_| !self.mini);
        let value = |i: usize| self.residual.map_or_else(|| self.data.data[i].re, |r| r[i]);
        let site = self.site.as_deref();
        let solo = site.is_some() && simulation.is_none();
        let (min, max) = (first..=last)
            .flat_map(|i| {
                [
                    if solo { 0. } else { value(i) },
                    simulation.map_or(0., |s| s[i]),
                    site.map_or(0., |s| s[i]),
                    self.satellites.map_or(0., |s| s[i]),
                ]
            })
            .fold((0_f64, 0_f64), |(lo, hi), value| {
                (lo.min(value), hi.max(value))
            });
        let height = (bounds.height - bottom - top).max(1.);
        let scale = self.trace_scale(height, min, max);
        let zero = top + height + (min * scale) as f32;
        let sample = |i, v: f64| Point::new(at(axis.ppm(i)), zero - (v * scale) as f32);
        let measured = |i: usize| sample(i, value(i));
        let ink = if self.residual.is_some() {
            line(&mut frame, side, zero, side + width, zero, color!(0xc5cbd7));
            line(
                &mut frame,
                at(self.center),
                top,
                at(self.center),
                top + height,
                color!(0xf7bdc6),
            );
            color!(0xb43145)
        } else {
            let fill = Path::new(|p| {
                p.move_to(Point::new(side, zero));
                for i in first..=last {
                    let point = site.map_or_else(
                        || {
                            let mut point = measured(i);
                            point.y = point.y.min(zero);
                            point
                        },
                        |signal| sample(i, signal[i]),
                    );
                    p.line_to(point);
                }
                p.line_to(Point::new(side + width, zero));
                p.close();
            });
            if site.is_some() {
                frame.fill(&fill, SITE.scale_alpha(0.20));
                line(&mut frame, side, zero, side + width, zero, color!(0xc5cbd7));
            } else {
                frame.fill(&fill, BLUE.scale_alpha(0.12));
            }
            INK
        };
        let mut trace = |point: &dyn Fn(usize) -> Point, color, weight| {
            let path = Path::new(|p| {
                p.move_to(point(first));
                for i in first + 1..=last {
                    p.line_to(point(i));
                }
            });
            frame.stroke(
                &path,
                Stroke::default()
                    .with_color(color)
                    .with_width(weight)
                    .with_line_join(LineJoin::Round),
            );
        };
        if let Some(sat) = self.satellites {
            trace(&|i| sample(i, sat[i]), SATELLITE, 1.35);
        }
        if let Some(sim) = simulation {
            trace(
                &|i| sample(i, sim[i]),
                BLUE,
                if site.is_some() { 3.0 } else { 1.15 },
            );
        }
        if !solo {
            trace(&measured, ink, if self.mini { 1.1 } else { 1.55 });
        }
        if let Some(projection) = site {
            trace(&|i| sample(i, projection[i]), SITE, 1.55);
        }
        if let Some(m) = self.line_model {
            // Display the actual fit interval. Extrapolation to both box
            // edges contributes to the area but is not fitted there.
            let [high, low] = m.support_ppm;
            let point = |ppm: f64, profile: bool| {
                let delta = ppm - m.center_ppm;
                let mut v = m.background + m.slope * delta;
                if profile {
                    v += m.height / (1. + (2. * delta / m.fwhm_ppm).powi(2));
                }
                Point::new(
                    at(ppm),
                    (zero - (v * scale) as f32).clamp(top, top + height),
                )
            };
            let base = Path::line(point(high, false), point(low, false));
            frame.stroke(&base, Stroke::default().with_color(SITE).with_width(1.2));
            let shape = Path::new(|p| {
                p.move_to(point(high, true));
                for i in 1..=120 {
                    p.line_to(point(high + (low - high) * i as f64 / 120., true));
                }
            });
            frame.stroke(&shape, Stroke::default().with_color(SITE).with_width(1.4));
        }
        if let (Some([high, low]), Some([a, b])) = (self.highlight, self.endpoint_line) {
            let amber = color!(0x994400);
            let left = Point::new(at(high), zero - (a * scale) as f32);
            let right = Point::new(at(low), zero - (b * scale) as f32);
            line(&mut frame, left.x, left.y, right.x, right.y, amber);
            for point in [left, right] {
                frame.fill(&Path::circle(point, 2.4), amber);
            }
        }
        vec![frame.into_geometry()]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use renmr::{Axis, C};

    #[test]
    fn highlighted_quartet_leaves_room_above_both_apices() {
        let data = Dataset::default();
        let lens = Lens {
            data: &data,
            center: 4.123,
            line_model: None,
            endpoint_line: None,
            highlight: Some([4.2008, 4.0453]),
            simulation: None,
            site: None,
            satellites: None,
            span_hz: 72.15,
            j: None,
            mini: false,
            residual: None,
        };
        let (min, max) = (-4e-7, 0.7525964);
        let scale = lens.trace_scale(112., min, max);
        let zero = 112. + min * scale;
        for peak in [max, 0.7521] {
            assert!((7.99..8.1).contains(&(zero - peak * scale)));
        }
        assert_eq!(lens.trace_scale(112., 0., 0.), 0.);
    }

    #[test]
    fn weak_line_window_omits_the_stronger_neighbor_and_keeps_local_context() {
        let axis = Axis {
            points: 32001,
            width_hz: 4000.125,
            frequency_mhz: 500.,
            center_ppm: 4.,
            nucleus: "1H".into(),
            ..Axis::default()
        };
        let peaks = [3.64591, 3.62268];
        for usual in [40., 44.] {
            let span = Lens::line_span_hz(&axis, &peaks, peaks[0], usual);
            assert!((span - 11.615).abs() < 1e-8);
            assert_eq!(
                Lens::line_span_hz(&axis, &peaks[..1], peaks[0], usual),
                usual
            );
        }
        assert_eq!(Lens::line_span_hz(&axis, &[3., 3.0005], 3., 44.), 1.5);
    }

    #[test]
    fn zoom_uses_hertz_and_preserves_span_at_the_sweep_edges() {
        let data = Dataset {
            axes: vec![Axis {
                points: 1000,
                width_hz: 250.,
                frequency_mhz: 500.,
                center_ppm: 4.2,
                ..Axis::default()
            }],
            ..Dataset::default()
        };
        let mut lens = Lens {
            data: &data,
            center: 4.2,
            line_model: None,
            endpoint_line: None,
            highlight: None,
            simulation: None,
            site: None,
            satellites: None,
            span_hz: 40.,
            j: None,
            mini: false,
            residual: None,
        };
        assert_eq!(lens.window(), Some((420, 580)));
        lens.center = data.axes[0].ppm(0);
        assert_eq!(lens.window(), Some((0, 160)));
        lens.center = data.axes[0].ppm(999);
        assert_eq!(lens.window(), Some((839, 999)));
        lens.center = 9.;
        assert_eq!(lens.window(), None);
    }

    #[test]
    fn bracket_marks_observed_positions_and_omits_ambiguous_groups() {
        let mut data = Dataset {
            axes: vec![Axis {
                points: 1000,
                width_hz: 250.,
                frequency_mhz: 500.,
                ..Axis::default()
            }],
            processed: true,
            data: vec![C::default(); 1000],
            ..Dataset::default()
        };
        for (i, height) in [(471, 0.5), (500, 1.), (508, 0.1), (527, 0.5)] {
            data.data[i].re = height;
        }
        let bracket = |data: &Dataset, j| {
            Lens {
                data,
                j,
                center: 0.,
                line_model: None,
                endpoint_line: None,
                highlight: None,
                simulation: None,
                site: None,
                satellites: None,
                span_hz: 40.,
                mini: false,
                residual: None,
            }
            .bracket(420, 580)
        };
        let (ppm, hz) = bracket(&data, Some(7.)).unwrap();
        assert_eq!(ppm, [471, 500, 527].map(|i| data.axes[0].ppm(i)));
        assert!((hz - 7.).abs() < 1e-9);
        assert!(bracket(&data, None).is_none());
        assert!(bracket(&data, Some(5.)).is_none());
        data.data[508].re = 0.6;
        assert!(bracket(&data, Some(7.)).is_none());
    }
}
