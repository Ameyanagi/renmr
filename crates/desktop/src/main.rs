use renmr_desktop::Workspace;
fn main() -> iced::Result {
    iced::application(Workspace::boot, Workspace::update, Workspace::view)
        .title(|_: &Workspace| renmr_desktop::build_title())
        .theme(|_: &Workspace| iced::Theme::Light)
        .subscription(Workspace::subscription)
        .default_font(renmr_desktop::UI_FONT)
        .window_size((1340., 820.))
        .antialiasing(true)
        .run()
}
