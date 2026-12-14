use renmr_desktop::Workspace;
fn main() -> iced::Result {
    #[cfg(target_arch = "wasm32")]
    if let Some(document) = web_sys::window().and_then(|window| window.document()) {
        document.set_title(&renmr_desktop::build_title());
    }
    iced::application(Workspace::boot, Workspace::update, Workspace::view)
        .title(|_: &Workspace| renmr_desktop::build_title())
        .theme(|_: &Workspace| iced::Theme::Light)
        .subscription(Workspace::subscription)
        .default_font(renmr_desktop::UI_FONT)
        .window_size((1340., 820.))
        // Multisampling can leave every canvas path blank on software WebGL.
        .antialiasing(!cfg!(target_arch = "wasm32"))
        .run()
}
