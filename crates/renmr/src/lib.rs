//! Portable NMR import and analysis. All axes are direct dimension first.
pub use num_complex::Complex64 as C;
pub type Result<T> = std::result::Result<T, String>;

/// Use the same isotope identifiers for imported axes and structure prediction.
/// Only match an entire label. A decoupling channel or pulse name is not the
/// observed nucleus, and an unknown label must stay unknown.
fn canonical_nucleus(label: &str) -> &str {
    let name = label.trim().trim_start_matches('^').trim_start();
    match name.to_ascii_uppercase().as_str() {
        "1H" | "¹H" | "H" | "H1" | "H-1" | "PROTON" | "HYDROGEN-1" => "1H",
        "13C" | "¹³C" | "C" | "C13" | "C-13" | "CARBON" | "CARBON13" | "CARBON-13" => "13C",
        "15N" | "¹⁵N" | "N" | "N15" => "15N",
        "19F" | "¹⁹F" | "F" | "F19" => "19F",
        "31P" | "³¹P" | "P" | "P31" => "31P",
        _ => name,
    }
}

#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Axis {
    /// Canonical isotope label such as `1H` or `13C`, or the unrecognized input.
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
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Mode {
    #[default]
    Direct,
    Qf,
    States,
    StatesTppi,
    EchoAntiecho,
    Tppi,
}
/// Selective ¹H irradiation explicitly enabled by the acquisition.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum ProtonIrradiation {
    /// The decoupler was active, but no in-band proton offset was identified.
    UnknownOffset,
    /// Hz from the transmitter, positive toward higher ppm.
    OffsetHz(f64),
}

#[derive(Clone, Debug, Default)]
pub struct Dataset {
    pub vendor: String,
    pub experiment: String,
    pub solvent: String,
    pub scans: Option<u32>,
    pub receiver_gain: Option<f64>,
    /// Relaxation delay D1 in seconds, when reported in acquisition metadata.
    pub relaxation_delay_s: Option<f64>,
    /// Homodecoupling metadata is independent of any chemical-shift correction.
    pub proton_irradiation: Option<ProtonIrradiation>,
    /// Numeric parameter varied in an individual VNMR 1D array, when present.
    pub array_step: Option<varian::ArrayStep>,
    pub axes: Vec<Axis>,
    /// Row major, direct axis fastest. Paired indirect modes alternate two rows per increment.
    pub data: Vec<C>,
    pub processed: bool,
    /// Position of the provisional ¹H reference after any manual offset.
    /// The historical field name is retained for project and worker compatibility.
    /// See [Dataset::assumed_proton_standard] for the standard.
    pub assumed_tms_ppm: Option<f64>,
    /// Explicit 1D polarity override. None uses pulse program metadata.
    pub mixed_sign: Option<bool>,
    pub warnings: Vec<String>,
}
impl Dataset {
    /// Name of the provisional standard selected by automatic ¹H processing.
    pub fn assumed_proton_standard(&self) -> Option<&'static str> {
        self.assumed_tms_ppm.map(|_| {
            if reference::solvent_key(&self.solvent) == "d2o" {
                "DSS"
            } else {
                "TMS"
            }
        })
    }
}

pub mod bruker;
pub mod case;
pub mod extra;
pub mod jcamp;
pub mod jeol;
pub mod nmredata;
pub mod nmrium;
pub mod process;
pub mod project;
pub mod qnmr;
pub mod reference;
pub mod shiftdb;
pub mod spin;
pub mod structure;
pub mod varian;
pub mod worker;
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
