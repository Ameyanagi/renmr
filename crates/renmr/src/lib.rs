//! Portable NMR import and analysis. All axes are direct dimension first.
pub use num_complex::Complex64 as C;
pub type Result<T> = std::result::Result<T, String>;

#[derive(Clone, Debug, Default)]
pub struct Axis {
    pub nucleus: String,
    pub points: usize,
    pub width_hz: f64,
    pub frequency_mhz: f64,
    pub center_ppm: f64,
    pub delay: f64,
    pub mode: Mode,
    /// Conjugate before forward FFT to get descending ppm.
    pub conjugate: bool,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Mode {
    #[default]
    Direct,
    Qf,
    States,
    StatesTppi,
    EchoAntiecho,
    Tppi,
}
#[derive(Clone, Debug, Default)]
pub struct Dataset {
    pub vendor: String,
    pub experiment: String,
    pub solvent: String,
    pub scans: Option<u32>,
    pub receiver_gain: Option<f64>,
    /// Numeric parameter varied in an individual VNMR 1D array, when present.
    pub array_step: Option<varian::ArrayStep>,
    pub axes: Vec<Axis>,
    /// Row major, direct axis fastest. Paired indirect modes alternate two rows per increment.
    pub data: Vec<C>,
    pub processed: bool,
    /// Position of the provisional ¹H reference after any manual offset.
    pub assumed_tms_ppm: Option<f64>,
    /// Explicit 1D polarity override. None uses pulse program metadata.
    pub mixed_sign: Option<bool>,
    pub warnings: Vec<String>,
}
pub mod bruker;
pub mod case;
pub mod extra;
pub mod jcamp;
pub mod jeol;
pub mod process;
pub mod reference;
pub mod shiftdb;
pub mod spin;
pub mod structure;
pub mod varian;
impl Axis {
    pub fn step_ppm(&self) -> f64 {
        self.width_hz / (self.frequency_mhz * self.points as f64)
    }
    pub fn ppm(&self, index: usize) -> f64 {
        self.center_ppm + (self.points as f64 * 0.5 - index as f64) * self.step_ppm()
    }
}
mod import;
pub use import::*;
