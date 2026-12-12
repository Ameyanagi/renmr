//! Inspect the direct recording without applying any processing to its samples.
use super::*;
use iced::widget::column;
use iced::{
    Point, Rectangle, Renderer, mouse,
    widget::canvas::{Frame, Geometry, Path, Stroke, Text},
};
use renmr::Dataset;

struct Recording<'a>(&'a Dataset, bool);

impl canvas::Program<Msg> for Recording<'_> {
    type State = ();
    fn draw(
        &self,
        _: &(),
        renderer: &Renderer,
        _: &Theme,
        bounds: Rectangle,
        _: mouse::Cursor,
    ) -> Vec<Geometry> {
        let axis = &self.0.axes[0];
        let n = if self.1 {
            axis.points.min(512)
        } else {
            axis.points
        };
        let data = &self.0.data[..n];
        let mut f = Frame::new(renderer, bounds.size());
        let h = (bounds.height - 23.).max(1.);
        let width = (bounds.width - 72.).max(1.);
        let x = |i: usize| 36. + width * i as f32 / (n - 1).max(1) as f32;
        let max = data
            .iter()
            .map(|z| z.re.abs().max(z.im.abs()))
            .fold(f64::MIN_POSITIVE, f64::max);
        let y = |v: f64| h * (0.5 - 0.46 * (v / max) as f32);
        let line = |a, b| Path::line(a, b);
        let rule = Stroke::default().with_color(LINE);
        if axis.delay > 0. {
            f.fill_rectangle(
                Point::new(36., 0.),
                Size::new(
                    (x((axis.delay.round() as usize).min(n - 1)) - 36.).max(1.),
                    h,
                ),
                color!(0xfff0d9),
            );
        }
        for j in 0..=4 {
            let index = (n - 1) * j / 4;
            let t = index as f64 / axis.width_hz;
            let px = x(index);
            f.stroke(&line(Point::new(px, 0.), Point::new(px, h)), rule);
            f.fill_text(Text {
                content: if (n as f64 / axis.width_hz) > 1. {
                    format!("{t:.2} s")
                } else {
                    format!("{:.1} ms", t * 1000.)
                },
                position: Point::new(px, h + 7.),
                font: NUM_FONT,
                size: 11.into(),
                color: MUTED,
                align_x: Center.into(),
                ..Default::default()
            });
        }
        f.stroke(
            &line(Point::new(36., h / 2.), Point::new(width + 36., h / 2.)),
            rule,
        );
        // Keep extrema in acquisition order. The number of segments scales
        // with display width even when an FID contains millions of samples.
        let chunk = n.div_ceil(width as usize);
        for (real, color) in [(false, VIOLET), (true, BLUE)] {
            let path = Path::new(|b| {
                let component = |z: &renmr::C| if real { z.re } else { z.im };
                b.move_to(Point::new(x(0), y(component(&data[0]))));
                for (j, bin) in data.chunks(chunk).enumerate() {
                    let (mut lo, mut hi) = (0, 0);
                    for (i, z) in bin.iter().enumerate() {
                        if component(z) < component(&bin[lo]) {
                            lo = i;
                        }
                        if component(z) > component(&bin[hi]) {
                            hi = i;
                        }
                    }
                    for k in [lo.min(hi), lo.max(hi)] {
                        b.line_to(Point::new(x(j * chunk + k), y(component(&bin[k]))));
                        if lo == hi {
                            break;
                        }
                    }
                }
            });
            f.stroke(
                &path,
                Stroke::default()
                    .with_width(1.)
                    .with_color(color.scale_alpha(0.8)),
            );
        }
        vec![f.into_geometry()]
    }
}
impl Workspace {
    pub(super) fn recording<'a>(&self, d: &'a Document, width: f32, height: f32) -> El<'a> {
        let axis = &d.raw.axes[0];
        let two = d.raw.axes.len() == 2;
        let mut head = row![
            title(if d.difference.is_some() {
                "Difference FID"
            } else if two {
                "First FID"
            } else {
                "Input FID"
            }),
            txt("Real", 12., BLUE),
            txt("Imaginary", 12., VIOLET),
            gap()
        ]
        .spacing(10)
        .align_y(Center);
        if width > 660. {
            head = head.push(sub(format!(
                "{} complex points  ·  {:.2} Hz sweep",
                axis.points, axis.width_hz
            )));
        }
        if axis.points > 512 {
            head = head.push(ghost(
                if self.fid_start {
                    "Full FID"
                } else {
                    "First 512 points"
                },
                Msg::FidStart,
            ));
        }
        let mut chain = row![
            sub("Applied"),
            num(format!("Delay {:.2} pts", axis.delay)),
            sub("→"),
            num(format!(
                "{:.2} Hz window",
                d.settings.lb_hz.unwrap_or(if two {
                    0.
                } else if axis.nucleus == "13C" {
                    1.
                } else {
                    0.15
                })
            )),
            sub("→"),
            num(format!("FFT {} pts", d.spectrum.axes[0].points))
        ]
        .spacing(9)
        .align_y(Center);
        if width > 710. {
            let phase = if !two {
                format!(
                    "Phase {:.1}° / {:.1}°",
                    d.applied_phase()[0],
                    d.applied_phase()[1]
                )
            } else if !d.settings.signed_2d {
                "Magnitude".into()
            } else if d.settings.auto_phase_2d {
                "Auto F2 / F1".into()
            } else {
                "Manual phase".into()
            };
            chain = chain
                .push(sub("→"))
                .push(num(phase))
                .push(sub("→"))
                .push(num(if d.settings.baseline {
                    format!(
                        "{} · {}",
                        baseline_name(d.settings.baseline_method),
                        d.settings.baseline_anchors
                    )
                } else {
                    "Baseline off".into()
                }));
        }
        container(
            column![
                head,
                canvas(Recording(&d.raw, self.fid_start))
                    .width(Fill)
                    .height(Fill),
                hair(),
                chain
            ]
            .spacing(8),
        )
        .width(Fill)
        .height(height)
        .padding([10, 20])
        .into()
    }
}
