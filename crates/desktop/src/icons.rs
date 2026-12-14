//! Single-weight line symbols drawn on an 18-unit grid.
use iced::{
    Color, Point, Rectangle, Renderer, Theme, mouse,
    widget::canvas::{self, Frame, Geometry, LineCap, LineJoin, Path, Stroke},
};

#[derive(Clone, Copy)]
pub enum Icon {
    Wave,
    Folder,
    Down,
    Right,
    Upload,
    Zoom,
    Hand,
    Peak,
    Remove,
    Integral,
    Expand,
    Undo,
    Redo,
    Back,
    Auto,
    Adjust,
    Label,
    Side,
    Plus,
    Minus,
    More,
    Molecule,
    Focus,
    Lock,
    Unlock,
    Check,
    Help,
    Spectra,
    Paste,
    Edit,
    Target,
    Up,
    Warning,
}

impl<M> canvas::Program<M> for IconArt {
    type State = ();
    fn draw(
        &self,
        _: &(),
        renderer: &Renderer,
        _: &Theme,
        bounds: Rectangle,
        _: mouse::Cursor,
    ) -> Vec<Geometry> {
        use Icon::*;
        let mut frame = Frame::new(renderer, bounds.size());
        frame.scale(bounds.width / 18.);
        let stroke = Stroke::default()
            .with_color(self.1)
            .with_width(if matches!(self.0, Wave) { 1.8 } else { 1.45 })
            .with_line_cap(LineCap::Round)
            .with_line_join(LineJoin::Round);
        let mut lines = |p: &[(f32, f32)]| {
            frame.stroke(
                &Path::new(|b| {
                    for (i, &(x, y)) in p.iter().enumerate() {
                        let x = if matches!(self.0, Redo) { 18. - x } else { x };
                        if i == 0 {
                            b.move_to(Point::new(x, y))
                        } else {
                            b.line_to(Point::new(x, y))
                        }
                    }
                }),
                stroke,
            )
        };
        match self.0 {
            Wave => lines(&[
                (0., 11.),
                (3., 11.),
                (4.5, 6.),
                (6., 14.),
                (8.5, 1.),
                (10.3, 17.),
                (12.6, 5.),
                (14., 11.),
                (18., 11.),
            ]),
            Folder => {
                lines(&[
                    (2., 14.5),
                    (1.5, 3.5),
                    (7., 3.5),
                    (9., 5.6),
                    (15., 5.6),
                    (15., 8.),
                ]);
                lines(&[(2., 14.5), (4., 8.), (17., 8.), (15., 14.5), (2., 14.5)])
            }
            Down => lines(&[(4., 7.), (9., 12.), (14., 7.)]),
            Up => lines(&[(4., 11.), (9., 6.), (14., 11.)]),
            Right => lines(&[(7., 4.), (12., 9.), (7., 14.)]),
            Upload => {
                lines(&[(2., 10.), (2., 15.5), (16., 15.5), (16., 10.)]);
                lines(&[(9., 11.), (9., 1.5)]);
                lines(&[(5., 5.5), (9., 1.5), (13., 5.5)])
            }
            Zoom => {
                lines(&[(11.5, 11.5), (16., 16.)]);
                frame.stroke(&Path::circle(Point::new(7.5, 7.5), 5.4), stroke);
            }
            Hand => lines(&[
                (5., 10.),
                (5., 4.),
                (6.3, 3.),
                (7.5, 4.),
                (7.5, 8.),
                (7.5, 2.),
                (9., 1.),
                (10.2, 2.),
                (10.2, 8.),
                (10.2, 3.),
                (11.5, 2.3),
                (13., 3.5),
                (13., 9.),
                (13., 5.),
                (14.3, 4.6),
                (15.4, 6.),
                (15.4, 12.),
                (13., 16.5),
                (7., 16.5),
                (2., 10.5),
                (2.3, 9.),
                (3.5, 8.8),
                (5., 10.),
            ]),
            Peak => {
                lines(&[(1., 15.), (5., 15.), (9., 6.), (13., 15.), (17., 15.)]);
                lines(&[(5., 2.), (13., 2.)]);
                lines(&[(9., 2.), (9., 4.)]);
            }
            Remove => {
                lines(&[(4., 4.), (14., 14.)]);
                lines(&[(4., 14.), (14., 4.)]);
            }
            Integral => {
                lines(&[
                    (1., 13.),
                    (6., 13.),
                    (7., 11.5),
                    (9., 5.),
                    (10., 3.5),
                    (16., 3.5),
                ]);
                lines(&[(2., 10.), (2., 15.5)]);
                lines(&[(16., 1.), (16., 6.5)])
            }
            Expand => {
                lines(&[(1.5, 3.), (1.5, 15.)]);
                lines(&[(16.5, 3.), (16.5, 15.)]);
                lines(&[(4., 9.), (14., 9.)]);
                lines(&[(7., 6.), (4., 9.), (7., 12.)]);
                lines(&[(11., 6.), (14., 9.), (11., 12.)])
            }
            Auto => {
                // An A inside a return arrow, distinct from history Undo.
                lines(&[(6.1, 12.3), (9., 5.6), (11.9, 12.3)]);
                lines(&[(7.2, 10.), (10.8, 10.)]);
                lines(&[(1.4, 2.2), (1.4, 6.2), (5.2, 6.2)]);
                frame.stroke(
                    &Path::new(|b| {
                        b.arc(canvas::path::Arc {
                            center: Point::new(9., 9.),
                            radius: 7.55,
                            start_angle: iced::Radians(-2.70),
                            end_angle: iced::Radians(3.04),
                        });
                    }),
                    stroke,
                );
            }
            Undo | Redo => {
                lines(&[(6., 3.), (2., 7.), (6., 11.)]);
                lines(&[
                    (2., 7.),
                    (12., 7.),
                    (15., 9.),
                    (15., 12.),
                    (13., 14.5),
                    (9., 14.5),
                ])
            }
            Back => {
                lines(&[(7., 4.), (2., 9.), (7., 14.)]);
                lines(&[(2., 9.), (16., 9.)])
            }
            Adjust => {
                for (y, x) in [(4., 6.), (9., 12.), (14., 8.)] {
                    lines(&[(2., y), (x - 2., y)]);
                    lines(&[(x + 2., y), (16., y)]);
                    lines(&[
                        (x - 1.7, y - 1.5),
                        (x + 1.7, y - 1.5),
                        (x + 1.7, y + 1.5),
                        (x - 1.7, y + 1.5),
                        (x - 1.7, y - 1.5),
                    ])
                }
            }
            Label => {
                lines(&[(1., 14.), (6., 14.), (8., 5.), (10., 14.), (17., 14.)]);
                lines(&[(5., 2.), (11., 2.)]);
            }
            Side => {
                lines(&[(2., 3.), (16., 3.), (16., 15.), (2., 15.), (2., 3.)]);
                lines(&[(11., 3.), (11., 15.)]);
            }
            Plus => {
                lines(&[(3., 9.), (15., 9.)]);
                lines(&[(9., 3.), (9., 15.)])
            }
            Minus => lines(&[(3., 9.), (15., 9.)]),
            More => {
                for x in [3., 9., 15.] {
                    frame.fill(&Path::circle(Point::new(x, 9.), 1.35), self.1)
                }
            }
            Molecule => {
                lines(&[
                    (2., 5.),
                    (8., 1.5),
                    (14., 5.),
                    (14., 12.),
                    (8., 15.5),
                    (2., 12.),
                    (2., 5.),
                ]);
                lines(&[(11.5, 6.), (11.5, 11.)]);
                lines(&[(14., 5.), (17., 3.)])
            }
            Focus => {
                for i in [2., 16.] {
                    for j in [2., 16.] {
                        lines(&[(i, (j + 9.) / 2.), (i, j), ((i + 9.) / 2., j)])
                    }
                }
            }
            Lock | Unlock => {
                lines(&[(4., 8.), (14., 8.), (14., 16.), (4., 16.), (4., 8.)]);
                lines(&[
                    (6., 8.),
                    (6., 4.),
                    (7.5, 2.),
                    (10.5, 2.),
                    (12., 4.),
                    (12., if matches!(self.0, Lock) { 8. } else { 4.5 }),
                ]);
                lines(&[(9., 11.), (9., 13.)])
            }
            Check => lines(&[(2., 9.), (7., 14.), (16., 4.)]),
            Help => {
                lines(&[
                    (6.7, 6.),
                    (8., 4.9),
                    (10., 4.9),
                    (11.5, 6.),
                    (11.5, 7.3),
                    (9., 9.),
                    (9., 10.),
                ]);
                lines(&[(9., 13.), (9., 13.1)]);
                frame.stroke(&Path::circle(Point::new(9., 9.), 7.4), stroke);
            }
            Spectra => {
                for y in [4., 9., 14.] {
                    lines(&[
                        (1., y),
                        (4., y),
                        (6., y - 2.5),
                        (8., y),
                        (12., y),
                        (13., y - 1.5),
                        (15., y),
                        (17., y),
                    ])
                }
            }
            Paste => {
                lines(&[
                    (5., 4.),
                    (3., 4.),
                    (3., 16.),
                    (15., 16.),
                    (15., 4.),
                    (13., 4.),
                ]);
                lines(&[(6., 2.), (12., 2.), (12., 5.), (6., 5.), (6., 2.)]);
            }
            Edit => {
                lines(&[
                    (2., 16.),
                    (3., 12.),
                    (13., 2.),
                    (16., 5.),
                    (6., 15.),
                    (2., 16.),
                ]);
                lines(&[(11., 4.), (14., 7.)]);
            }
            Target => {
                lines(&[(9., 1.), (9., 5.)]);
                lines(&[(9., 13.), (9., 17.)]);
                lines(&[(1., 9.), (5., 9.)]);
                lines(&[(13., 9.), (17., 9.)]);
                frame.stroke(&Path::circle(Point::new(9., 9.), 5.8), stroke);
            }
            Warning => {
                lines(&[(9., 1.5), (17., 15.5), (1., 15.5), (9., 1.5)]);
                lines(&[(9., 6.), (9., 10.)]);
                lines(&[(9., 13.), (9., 13.1)]);
            }
        }
        vec![frame.into_geometry()]
    }
}
pub struct IconArt(pub Icon, pub Color);
