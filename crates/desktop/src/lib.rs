#[cfg(not(target_arch = "wasm32"))]
mod clipboard;
mod depiction;
mod export;
mod molecule;
pub mod platform;
pub mod plot;
mod view;
mod work;
pub use work::{Msg, Workspace};

mod icons;
mod lens;
mod simulation;
pub use simulation::SimulationField;
pub use work::{Sheet, Tab};

#[cfg(target_os = "macos")]
pub const UI_FONT: iced::Font = iced::Font::with_name("Helvetica Neue");
#[cfg(target_os = "windows")]
pub const UI_FONT: iced::Font = iced::Font::with_name("Segoe UI");
#[cfg(not(any(target_os = "macos", target_os = "windows")))]
pub const UI_FONT: iced::Font = iced::Font::with_name("Fira Sans");
#[cfg(target_os = "macos")]
pub const NUM_FONT: iced::Font = iced::Font::with_name("Menlo");
#[cfg(not(target_os = "macos"))]
pub const NUM_FONT: iced::Font = iced::Font::MONOSPACE;
