//! Render the demo or set RENMR_CAPTURE_DIR for interactive window captures.
//! Note: RENMR_CAPTURE_DIR starts on a blank workspace unless file paths are passed or
//! Control-Shift-D is pressed to load the public experiment set; Control-Shift-G saves a frame.
use iced::{Element, Task, window};
use renmr_desktop::{Msg, Workspace};

#[derive(Clone, Debug)]
enum Event {
    App(Msg),
    Capture,
    Image(window::Screenshot),
}
struct Review {
    workspace: Workspace,
    fitted: bool,
    directory: Option<std::path::PathBuf>,
    frame: usize,
}
fn main() -> iced::Result {
    iced::application(Review::boot, Review::update, Review::view)
        .default_font(renmr_desktop::UI_FONT)
        .window_size((1340., 820.))
        .antialiasing(true)
        .theme(|_: &Review| iced::Theme::Light)
        .subscription(|r: &Review| {
            iced::Subscription::batch([
                r.workspace.subscription().map(Event::App),
                iced::event::listen_with(|event, _, _| {
                    if let iced::Event::Keyboard(iced::keyboard::Event::KeyPressed {
                        key: iced::keyboard::Key::Character(c),
                        modifiers,
                        ..
                    }) = event
                        && modifiers.control()
                        && modifiers.shift()
                    {
                        match c.to_lowercase().as_str() {
                            "g" => return Some(Event::Capture),
                            "d" => {
                                return Some(Event::App(Msg::Picked(Ok(vec![(
                                    "fixtures/bmse000944/nmr/set01".into(),
                                    Vec::new(),
                                )]))));
                            }
                            _ => {}
                        }
                    }
                    None
                }),
            ])
        })
        .title("ReNMR • Example capture")
        .run()
}
impl Review {
    fn boot() -> (Self, Task<Event>) {
        let (mut workspace, task) = Workspace::boot();
        let directory = std::env::var_os("RENMR_CAPTURE_DIR").map(std::path::PathBuf::from);
        let task = if directory.is_some() {
            task.map(Event::App)
        } else {
            if workspace.docs.is_empty() {
                let _ = workspace.update(Msg::Demo);
            }
            Self::capture()
        };
        (
            Self {
                workspace,
                fitted: false,
                directory,
                frame: 0,
            },
            task,
        )
    }
    fn capture() -> Task<Event> {
        Task::perform(
            async { std::thread::sleep(std::time::Duration::from_millis(450)) },
            |_| Event::Capture,
        )
    }
    fn view(&self) -> Element<'_, Event> {
        self.workspace.view().map(Event::App)
    }
    fn update(&mut self, e: Event) -> Task<Event> {
        match e {
            Event::App(msg) => self.workspace.update(msg).map(Event::App),
            Event::Capture => window::oldest()
                .and_then(window::screenshot)
                .map(Event::Image),
            Event::Image(s) => {
                self.frame += 1;
                let file = if let Some(dir) = &self.directory {
                    std::fs::File::create(dir.join(format!("{:02}.png", self.frame)))
                } else {
                    let root =
                        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target");
                    std::fs::File::create(root.join(if self.fitted {
                        "assignment.png"
                    } else {
                        "workspace.png"
                    }))
                };
                let file = match file {
                    Ok(f) => f,
                    Err(e) => {
                        eprintln!("Cannot save the capture: {e}");
                        return iced::exit();
                    }
                };
                let mut png = png::Encoder::new(file, s.size.width, s.size.height);
                png.set_color(png::ColorType::Rgba);
                if let Err(e) = png
                    .write_header()
                    .and_then(|mut writer| writer.write_image_data(&s.rgba))
                {
                    eprintln!("Cannot encode the capture: {e}");
                    return iced::exit();
                }
                if self.directory.is_some() {
                    Task::none()
                } else if self.fitted {
                    iced::exit()
                } else {
                    self.fitted = true;
                    self.workspace
                        .update(Msg::Fit)
                        .map(Event::App)
                        .chain(Self::capture())
                }
            }
        }
    }
}
