#[cfg(not(target_arch = "wasm32"))]
mod clipboard;
mod depiction;
mod export;
pub(crate) mod figure;
mod molecule;
pub mod platform;
pub mod plot;
mod project;
pub(crate) mod si;
mod view;
mod work;
pub use work::{Msg, Workspace};

mod icons;
mod lens;
mod simulation;
pub use simulation::SimulationField;
pub use work::{Sheet, Tab};

/// Development packages carry the source revision from the packaging workflow.
fn dev_revision() -> Option<&'static str> {
    option_env!("RENMR_DEV_REVISION").filter(|sha| sha.get(..12).is_some())
}

pub fn build_title() -> String {
    match dev_revision() {
        Some(revision) => format!("ReNMR Dev · {}", &revision[..12]),
        None => "ReNMR".into(),
    }
}

#[cfg(target_os = "macos")]
pub const UI_FONT: iced::Font = iced::Font::with_name("Helvetica Neue");
#[cfg(target_os = "windows")]
pub const UI_FONT: iced::Font = iced::Font::with_name("Segoe UI");
#[cfg(not(any(target_os = "macos", target_os = "windows")))]
pub const UI_FONT: iced::Font = iced::Font::with_name("Fira Sans");
#[cfg(target_os = "macos")]
pub const NUM_FONT: iced::Font = iced::Font::with_name("Menlo");
// The browser cannot supply a system monospace font to Iced's text engine.
#[cfg(target_arch = "wasm32")]
pub const NUM_FONT: iced::Font = UI_FONT;
#[cfg(not(any(target_os = "macos", target_arch = "wasm32")))]
pub const NUM_FONT: iced::Font = iced::Font::MONOSPACE;
