//! ¹³C carbon multiplicity typing (`C`, `CH`, `CH₂`, `CH₃`) from DEPT-135,
//! DEPT-90, DEPT-45, DEPTQ-135, APT, and 2D ¹H–¹³C HSQC (standard or edited).
//!
//! Preserves explicit ambiguity (e.g. `CH/CH₃` from DEPT-135 alone, `C/CH₂`
//! from APT alone, `CHn` from unedited HSQC), checks overall sign polarity on
//! phase-sensitive edited spectra, guards against weak-peak noise-floor
//! dropouts, DEPT-90 breakthrough leakage, shared/crowded carbon windows,
//! and out-of-sweep peaks.

use crate::Dataset;
use serde::{Deserialize, Serialize};

/// Role of an auxiliary spectrum in ¹³C multiplicity typing.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CarbonEditKind {
    /// DEPT-135: `CH`/`CH₃` positive, `CH₂` negative, quaternary `C` absent.
    Dept135,
    /// DEPT-90: `CH` positive; `C`, `CH₂`, `CH₃` absent.
    Dept90,
    /// DEPT-45: `CH`/`CH₂`/`CH₃` positive; quaternary `C` absent.
    Dept45,
    /// DEPTQ-135: `CH`/`CH₃` positive; `C`/`CH₂` negative.
    #[serde(rename = "deptq135")]
    DeptQ135,
    /// APT / JMOD: `C`/`CH₂` positive; `CH`/`CH₃` negative (verify polarity).
    Apt,
    /// Multiplicity-edited 2D ¹H–¹³C HSQC: `CH`/`CH₃` positive, `CH₂` negative, `C` absent.
    EditedHsqc,
    /// Standard (non-edited) 2D ¹H–¹³C HSQC: protonated `CHn` present, `C` absent.
    Hsqc,
}

/// User-selectable experiment role override stored on a document.
/// `Auto` infers the role from pulse-program metadata (falling back to the leaf filename);
/// `Standard` explicitly disables editing inference (e.g. broadband ¹³C or non-HSQC 2D).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CarbonEditRole {
    #[default]
    Auto,
    /// Explicitly not a carbon-editing source (standard broadband ¹³C / non-HSQC).
    Standard,
    Dept135,
    Dept90,
    Dept45,
    #[serde(rename = "deptq135")]
    DeptQ135,
    Apt,
    EditedHsqc,
    Hsqc,
}

impl CarbonEditRole {
    pub const fn as_kind(self) -> Option<CarbonEditKind> {
        match self {
            Self::Auto | Self::Standard => None,
            Self::Dept135 => Some(CarbonEditKind::Dept135),
            Self::Dept90 => Some(CarbonEditKind::Dept90),
            Self::Dept45 => Some(CarbonEditKind::Dept45),
            Self::DeptQ135 => Some(CarbonEditKind::DeptQ135),
            Self::Apt => Some(CarbonEditKind::Apt),
            Self::EditedHsqc => Some(CarbonEditKind::EditedHsqc),
            Self::Hsqc => Some(CarbonEditKind::Hsqc),
        }
    }

    pub const fn from_kind(kind: CarbonEditKind) -> Self {
        match kind {
            CarbonEditKind::Dept135 => Self::Dept135,
            CarbonEditKind::Dept90 => Self::Dept90,
            CarbonEditKind::Dept45 => Self::Dept45,
            CarbonEditKind::DeptQ135 => Self::DeptQ135,
            CarbonEditKind::Apt => Self::Apt,
            CarbonEditKind::EditedHsqc => Self::EditedHsqc,
            CarbonEditKind::Hsqc => Self::Hsqc,
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            Self::Auto => "Auto",
            Self::Standard => "Standard",
            Self::Dept135 => "DEPT-135",
            Self::Dept90 => "DEPT-90",
            Self::Dept45 => "DEPT-45",
            Self::DeptQ135 => "DEPTQ-135",
            Self::Apt => "APT",
            Self::EditedHsqc => "Edited HSQC",
            Self::Hsqc => "HSQC",
        }
    }
}

/// Extract the leaf filename (ignoring parent directories, `.zip` names, and Bruker `/pdata/…`).
fn leaf_name(path: &str) -> &str {
    let trimmed = path
        .rsplit_once("/pdata/")
        .or_else(|| path.rsplit_once("\\pdata\\"))
        .map_or(path, |(a, _)| a);
    trimmed.rsplit(['/', '\\']).next().unwrap_or(trimmed)
}

fn has_token(text: &str, targets: &[&str]) -> bool {
    text.split(|c: char| !c.is_ascii_alphanumeric())
        .any(|tok| targets.contains(&tok))
}

fn match_1d_edit_tokens(text: &str, allow_bare_dept: bool) -> Option<CarbonEditKind> {
    if text.contains("deptq") {
        return Some(CarbonEditKind::DeptQ135);
    }
    if text.contains("dept135")
        || text.contains("dept-135")
        || text.contains("dept_135")
        || text.contains("dept 135")
        || text.contains("deptsp135")
    {
        return Some(CarbonEditKind::Dept135);
    }
    if text.contains("dept90")
        || text.contains("dept-90")
        || text.contains("dept_90")
        || text.contains("dept 90")
        || text.contains("deptsp90")
    {
        return Some(CarbonEditKind::Dept90);
    }
    if text.contains("dept45")
        || text.contains("dept-45")
        || text.contains("dept_45")
        || text.contains("dept 45")
        || text.contains("deptsp45")
    {
        return Some(CarbonEditKind::Dept45);
    }
    if text.contains("jmod") || has_token(text, &["apt", "aptjmod", "apt13c"]) {
        return Some(CarbonEditKind::Apt);
    }
    if allow_bare_dept && has_token(text, &["dept", "deptsp"]) {
        return Some(CarbonEditKind::Dept135);
    }
    None
}

fn is_explicit_broadband_13c(exp: &str) -> bool {
    exp.contains("zgpg")
        || exp.contains("zgdc")
        || exp.contains("zgig")
        || exp.contains("zgfh")
        || exp.contains("udeft")
        || has_token(exp, &["zg", "zg30", "zg0", "carbon", "c13zg", "13czg"])
}

fn is_explicit_non_hsqc_2d(exp: &str) -> bool {
    exp.contains("hmbc")
        || exp.contains("cosy")
        || exp.contains("tocsy")
        || exp.contains("noesy")
        || exp.contains("roesy")
        || exp.contains("inadequate")
        || exp.contains("adeq")
        || exp.contains("hmqc")
}

impl CarbonEditKind {
    pub const ALL_1D: [Self; 5] = [
        Self::Dept135,
        Self::Dept90,
        Self::Dept45,
        Self::DeptQ135,
        Self::Apt,
    ];

    pub const fn label(self) -> &'static str {
        match self {
            Self::Dept135 => "DEPT-135",
            Self::Dept90 => "DEPT-90",
            Self::Dept45 => "DEPT-45",
            Self::DeptQ135 => "DEPTQ-135",
            Self::Apt => "APT",
            Self::EditedHsqc => "Edited HSQC",
            Self::Hsqc => "HSQC",
        }
    }

    /// True when the experiment encodes multiplicity via signed peak polarity
    /// (positive vs. negative) and therefore needs an overall ±180° polarity check.
    pub const fn is_signed_edited(self) -> bool {
        matches!(
            self,
            Self::Dept135 | Self::DeptQ135 | Self::Apt | Self::EditedHsqc
        )
    }

    /// Infer a 1D ¹³C edited experiment kind from its pulse-program string first,
    /// falling back to the leaf filename only when the pulse program is unrecognized.
    /// Never inspects parent directory or `.zip` archive names.
    pub fn classify_1d(experiment: &str, name: &str) -> Option<Self> {
        let exp = experiment.to_ascii_lowercase();
        if !exp.is_empty() {
            if let Some(kind) = match_1d_edit_tokens(&exp, true) {
                return Some(kind);
            }
            if is_explicit_broadband_13c(&exp) {
                return None;
            }
        }
        let leaf = leaf_name(name).to_ascii_lowercase();
        match_1d_edit_tokens(&leaf, false)
    }

    /// Infer a 2D ¹H–¹³C HSQC role (edited vs. standard).
    /// `signed_2d` MUST reflect whether the displayed 2D plane actually preserves sign
    /// (`raw.processed || settings.signed_2d`), never `spectrum.processed` (which is always true).
    /// Note: Bruker `hsqcetgp` is echo-antiecho (NOT multiplicity-edited); only explicit
    /// edited sequences such as `hsqcedetgp` or `hsqced` classify as `EditedHsqc`.
    pub fn classify_2d(dataset: &Dataset, name: &str, signed_2d: bool) -> Option<Self> {
        if dataset.axes.len() != 2 {
            return None;
        }
        let f2 = dataset.axes[0].nucleus.trim_start_matches('^');
        let f1 = dataset.axes[1].nucleus.trim_start_matches('^');
        if !(f2.eq_ignore_ascii_case("1H") && f1.eq_ignore_ascii_case("13C")) {
            return None;
        }
        let exp = dataset.experiment.to_ascii_lowercase();
        let text = if !exp.is_empty() {
            if is_explicit_non_hsqc_2d(&exp) {
                return None;
            }
            if exp.contains("hsqc") {
                exp
            } else {
                // Unknown pulse string (e.g. generic or empty-like): check leaf only.
                let leaf = leaf_name(name).to_ascii_lowercase();
                if is_explicit_non_hsqc_2d(&leaf) {
                    return None;
                }
                leaf
            }
        } else {
            let leaf = leaf_name(name).to_ascii_lowercase();
            if is_explicit_non_hsqc_2d(&leaf) {
                return None;
            }
            leaf
        };
        if !text.contains("hsqc") {
            return None;
        }
        let explicitly_unedited = text.contains("unedited")
            || text.contains("non-edited")
            || text.contains("non_edited")
            || text.contains("nonedited");
        let is_edited = !explicitly_unedited
            && (text.contains("hsqced")
                || text.contains("edetgp")
                || text.contains("ed_hsqc")
                || text.contains("hsqc_ed")
                || text.contains("hsqc-ed")
                || text.contains("multiplicity")
                || has_token(&text, &["edited", "ed"]));
        if is_edited && signed_2d {
            Some(Self::EditedHsqc)
        } else {
            Some(Self::Hsqc)
        }
    }
}

/// Carbon multiplicity classification, preserving honest ambiguity when evidence
/// cannot distinguish `CH` from `CH₃` (DEPT-135 alone) or `C` from `CH₂` (APT alone).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CarbonType {
    /// Quaternary carbon (`C`, 0 attached H).
    #[serde(rename = "c")]
    C,
    /// Methine (`CH`, 1 attached H).
    #[serde(rename = "ch")]
    CH,
    /// Methylene (`CH₂`, 2 attached H).
    #[serde(rename = "ch2")]
    CH2,
    /// Methyl (`CH₃`, 3 attached H).
    #[serde(rename = "ch3")]
    CH3,
    /// Odd-proton carbon (`CH` or `CH₃`, e.g. positive in DEPT-135 without DEPT-90).
    #[serde(rename = "ch_or_ch3")]
    ChOrCh3,
    /// Even-proton carbon (`C` or `CH₂`, e.g. in APT/DEPTQ without DEPT-135 or HSQC).
    #[serde(rename = "c_or_ch2")]
    COrCh2,
    /// Protonated carbon (`CH`, `CH₂`, or `CH₃`, e.g. unedited HSQC or DEPT-45).
    #[serde(rename = "protonated")]
    Protonated,
    /// Conflicting or inconclusive evidence across spectra.
    #[serde(rename = "ambiguous")]
    Ambiguous,
}

impl CarbonType {
    pub const EXPLICIT: [Self; 4] = [Self::C, Self::CH, Self::CH2, Self::CH3];

    pub const fn is_unambiguous(self) -> bool {
        matches!(self, Self::C | Self::CH | Self::CH2 | Self::CH3)
    }

    pub const fn code(self) -> &'static str {
        match self {
            Self::C => "C",
            Self::CH => "CH",
            Self::CH2 => "CH₂",
            Self::CH3 => "CH₃",
            Self::ChOrCh3 => "CH/CH₃",
            Self::COrCh2 => "C/CH₂",
            Self::Protonated => "CHn",
            Self::Ambiguous => "?",
        }
    }

    pub const fn ascii_code(self) -> &'static str {
        match self {
            Self::C => "C",
            Self::CH => "CH",
            Self::CH2 => "CH2",
            Self::CH3 => "CH3",
            Self::ChOrCh3 => "CH/CH3",
            Self::COrCh2 => "C/CH2",
            Self::Protonated => "CHn",
            Self::Ambiguous => "?",
        }
    }

    pub const fn latex_code(self) -> &'static str {
        match self {
            Self::C => "C",
            Self::CH => "CH",
            Self::CH2 => "CH$_2$",
            Self::CH3 => "CH$_3$",
            Self::ChOrCh3 => "CH/CH$_3$",
            Self::COrCh2 => "C/CH$_2$",
            Self::Protonated => "CH$_n$",
            Self::Ambiguous => "?",
        }
    }
}

const BIT_C: u8 = 0b0001;
const BIT_CH: u8 = 0b0010;
const BIT_CH2: u8 = 0b0100;
const BIT_CH3: u8 = 0b1000;
const BIT_ALL: u8 = BIT_C | BIT_CH | BIT_CH2 | BIT_CH3;

fn mask_to_type(mask: u8) -> CarbonType {
    match mask {
        BIT_C => CarbonType::C,
        BIT_CH => CarbonType::CH,
        BIT_CH2 => CarbonType::CH2,
        BIT_CH3 => CarbonType::CH3,
        m if m == (BIT_CH | BIT_CH3) => CarbonType::ChOrCh3,
        m if m == (BIT_C | BIT_CH2) => CarbonType::COrCh2,
        m if m == (BIT_CH | BIT_CH2 | BIT_CH3) => CarbonType::Protonated,
        _ => CarbonType::Ambiguous,
    }
}

/// One picked line in an auxiliary 1D or 2D carbon-editing spectrum.
#[derive(Clone, Copy, Debug)]
pub struct EditedPeak {
    /// Carbon chemical shift in ppm (F1 for 2D HSQC, F2 for 1D DEPT/APT).
    pub carbon_ppm: f64,
    /// Signed peak height (after applying any user ±180° inversion).
    pub signed_height: f64,
    /// Optional proton coordinate in ppm (present for 2D HSQC cross-peaks).
    pub proton_ppm: Option<f64>,
}

/// Prepared auxiliary spectrum evidence for ¹³C multiplicity typing.
#[derive(Clone, Debug)]
pub struct CarbonEditSource {
    pub name: String,
    pub kind: CarbonEditKind,
    /// Carbon axis sweep bounds `[lo_ppm, hi_ppm]` (used to avoid calling out-of-sweep peaks absent).
    pub carbon_sweep: [f64; 2],
    /// Matching tolerance in ppm for this source.
    pub tol_ppm: f64,
    /// Whether the user explicitly inverted the sign convention (±180°) on this source.
    pub inverted: bool,
    /// True if peak picking was capped, had user omissions, or used an elevated threshold
    /// such that absence of a peak cannot reliably prove a quaternary carbon.
    pub absence_unreliable: bool,
    /// Maximum absolute peak intensity in this source (for relative leakage checks).
    pub max_abs: f64,
    /// Detection threshold (noise floor) of this source.
    pub noise_floor: f64,
    /// Primary picked lines in this source with signed heights (already flipped if `inverted`).
    pub peaks: Vec<EditedPeak>,
    /// Secondary/sidelobe 2D picks (never used to prove protonation, but prevent false `C` calls).
    pub secondary_peaks: Vec<EditedPeak>,
}

impl CarbonEditSource {
    /// Build a 1D DEPT/APT source from a processed 1D ¹³C spectrum and its picked peaks.
    pub fn from_1d(
        name: String,
        kind: CarbonEditKind,
        spectrum: &Dataset,
        peaks_ppm: &[f64],
        inverted: bool,
        noise_floor: f64,
        absence_unreliable: bool,
    ) -> Option<Self> {
        let axis = spectrum.axes.first()?;
        if spectrum.axes.len() != 1 || axis.points < 2 || spectrum.data.len() < axis.points {
            return None;
        }
        let lo = axis.ppm(axis.points - 1).min(axis.ppm(0));
        let hi = axis.ppm(axis.points - 1).max(axis.ppm(0));
        let tol_ppm = (axis.step_ppm() * 3.0).clamp(0.15, 0.50);
        let sign = if inverted { -1.0 } else { 1.0 };
        let step = axis.step_ppm().max(1e-12);
        let mut peaks = Vec::with_capacity(peaks_ppm.len());
        let mut max_abs = 0.0_f64;
        for &ppm in peaks_ppm {
            let idx = ((axis.ppm(0) - ppm) / step)
                .round()
                .clamp(0.0, (axis.points - 1) as f64) as usize;
            let raw_h = spectrum.data[idx].re;
            if raw_h.is_finite() && raw_h != 0.0 {
                max_abs = max_abs.max(raw_h.abs());
                peaks.push(EditedPeak {
                    carbon_ppm: ppm,
                    signed_height: raw_h * sign,
                    proton_ppm: None,
                });
            }
        }
        Some(Self {
            name,
            kind,
            carbon_sweep: [lo, hi],
            tol_ppm,
            inverted,
            absence_unreliable,
            max_abs,
            noise_floor: noise_floor.max(0.0),
            peaks,
            secondary_peaks: Vec::new(),
        })
    }

    /// Build a 2D HSQC / edited-HSQC source from a 2D dataset and its `(primary, secondary)` cross-peaks.
    pub fn from_2d(
        name: String,
        kind: CarbonEditKind,
        spectrum: &Dataset,
        peaks_2d: (&[crate::process::Peak2D], &[crate::process::Peak2D]),
        inverted: bool,
        pick_percent: u8,
        capped: bool,
    ) -> Option<Self> {
        let (primary_peaks, secondary_peaks) = peaks_2d;
        if spectrum.axes.len() != 2 || spectrum.axes[1].points < 2 {
            return None;
        }
        let f1 = &spectrum.axes[1];
        let lo = f1.ppm(f1.points - 1).min(f1.ppm(0));
        let hi = f1.ppm(f1.points - 1).max(f1.ppm(0));
        let tol_ppm = f1.step_ppm().clamp(0.15, 0.70);
        let sign = if inverted { -1.0 } else { 1.0 };
        let map_peaks = |list: &[crate::process::Peak2D]| -> Vec<EditedPeak> {
            list.iter()
                .filter(|p| p.height.is_finite() && p.height != 0.0)
                .map(|p| EditedPeak {
                    carbon_ppm: p.y_ppm,
                    signed_height: p.height * sign,
                    proton_ppm: Some(p.x_ppm),
                })
                .collect()
        };
        let peaks = map_peaks(primary_peaks);
        let secondary = map_peaks(secondary_peaks);
        let max_abs = peaks
            .iter()
            .map(|p| p.signed_height.abs())
            .fold(0.0_f64, f64::max);
        let noise_floor = max_abs * (f64::from(pick_percent) / 100.0);
        let absence_unreliable = capped || pick_percent > 5;
        Some(Self {
            name,
            kind,
            carbon_sweep: [lo, hi],
            tol_ppm,
            inverted,
            absence_unreliable,
            max_abs,
            noise_floor,
            peaks,
            secondary_peaks: secondary,
        })
    }

    /// Check overall sign polarity sanity for this edited source.
    /// Returns a human-readable warning if the phase may be inverted by 180°.
    pub fn polarity_warning(&self) -> Option<String> {
        if self.peaks.is_empty() {
            return None;
        }
        let pos = self.peaks.iter().filter(|p| p.signed_height > 0.0).count();
        let neg = self.peaks.iter().filter(|p| p.signed_height < 0.0).count();
        match self.kind {
            CarbonEditKind::Dept135 | CarbonEditKind::EditedHsqc => {
                if pos == 0 && neg > 0 {
                    return Some(format!(
                        "{}: all {} peaks are negative — spectrum may be inverted by 180° (use Invert signs if CH/CH₃ point down).",
                        self.kind.label(),
                        neg
                    ));
                }
                // Aromatic / alkene / imine CH peaks above 130 ppm cannot be CH₂.
                if let Some(p) = self
                    .peaks
                    .iter()
                    .find(|p| p.signed_height < 0.0 && p.carbon_ppm > 130.0)
                {
                    return Some(format!(
                        "{}: negative peak at {:.1} ppm (>130 ppm, where CH₂ is absent) — spectrum may be inverted by 180°.",
                        self.kind.label(),
                        p.carbon_ppm
                    ));
                }
                // Most-shielded peak in a typical alkyl chain is a terminal CH₃ (0–22 ppm).
                if let Some(min_p) = self
                    .peaks
                    .iter()
                    .filter(|p| p.carbon_ppm >= -5.0)
                    .min_by(|a, b| a.carbon_ppm.total_cmp(&b.carbon_ppm))
                    && min_p.signed_height < 0.0
                    && min_p.carbon_ppm <= 22.0
                {
                    return Some(format!(
                        "{}: most-shielded peak ({:.1} ppm) is negative — verify ±180° polarity (unless cyclopropyl or Si–CH₂).",
                        self.kind.label(),
                        min_p.carbon_ppm
                    ));
                }
            }
            CarbonEditKind::Dept90 => {
                if pos == 0 && neg > 0 {
                    return Some(format!(
                        "DEPT-90: all {neg} peaks are negative — verify phase (±180°)."
                    ));
                }
            }
            CarbonEditKind::DeptQ135 => {
                let pos_carbonyl = self
                    .peaks
                    .iter()
                    .any(|p| p.signed_height > 0.0 && p.carbon_ppm > 162.0);
                let neg_carbonyl = self
                    .peaks
                    .iter()
                    .any(|p| p.signed_height < 0.0 && p.carbon_ppm > 162.0);
                if pos_carbonyl && !neg_carbonyl {
                    return Some(
                        "DEPTQ-135: carbon peak above 162 ppm is positive — verify ±180° polarity (quaternary C=O should be negative unless it is an aldehyde CH)."
                            .into(),
                    );
                }
            }
            CarbonEditKind::Apt => {
                let neg_carbonyl = self
                    .peaks
                    .iter()
                    .any(|p| p.signed_height < 0.0 && p.carbon_ppm > 162.0);
                let pos_carbonyl = self
                    .peaks
                    .iter()
                    .any(|p| p.signed_height > 0.0 && p.carbon_ppm > 162.0);
                if neg_carbonyl && !pos_carbonyl {
                    return Some(
                        "APT: carbon peak above 162 ppm is negative — verify ±180° polarity (quaternary C=O should be positive unless it is an aldehyde CH)."
                            .into(),
                    );
                }
            }
            _ => {}
        }
        None
    }
}

/// Cross-source polarity warnings (e.g. a strong positive DEPT-90 CH line that is
/// negative in DEPT-135 or edited HSQC).
pub fn cross_source_polarity_warnings(sources: &[&CarbonEditSource]) -> Vec<(usize, String)> {
    let mut warnings = Vec::new();
    for (i, src) in sources.iter().enumerate() {
        if let Some(w) = src.polarity_warning() {
            warnings.push((i, w));
        }
    }
    // Compare positive DEPT-90 CH lines against DEPT-135 / EditedHsqc signs.
    for dept90 in sources.iter().filter(|s| s.kind == CarbonEditKind::Dept90) {
        let pos90: Vec<&EditedPeak> = dept90
            .peaks
            .iter()
            .filter(|p| p.signed_height > 0.0 && p.signed_height >= 0.25 * dept90.max_abs)
            .collect();
        if pos90.is_empty() {
            continue;
        }
        for (i, src) in sources.iter().enumerate() {
            if !matches!(
                src.kind,
                CarbonEditKind::Dept135 | CarbonEditKind::EditedHsqc
            ) {
                continue;
            }
            if warnings.iter().any(|(idx, _)| *idx == i) {
                continue;
            }
            let tol = src.tol_ppm.max(dept90.tol_ppm);
            if let Some(ch) = pos90.iter().find(|p90| {
                src.peaks
                    .iter()
                    .any(|p| (p.carbon_ppm - p90.carbon_ppm).abs() <= tol && p.signed_height < 0.0)
                    && !src.peaks.iter().any(|p| {
                        (p.carbon_ppm - p90.carbon_ppm).abs() <= tol && p.signed_height > 0.0
                    })
            }) {
                warnings.push((
                    i,
                    format!(
                        "{}: peak at {:.1} ppm is negative despite a strong positive DEPT-90 CH signal — {} may be inverted by 180°.",
                        src.kind.label(),
                        ch.carbon_ppm,
                        src.kind.label()
                    ),
                ));
            }
        }
    }
    warnings
}

/// Multiplicity typing result for one ¹³C{¹H} carbon peak.
#[derive(Clone, Debug, PartialEq)]
pub struct CarbonTyping {
    pub ppm: f64,
    pub kind: CarbonType,
    /// Per-source evidence descriptions (e.g. `"DEPT-135 (+)"`, `"HSQC (4.22, 3.81 ¹H)"`).
    pub evidence: Vec<String>,
    /// Caution or ambiguity explanation, if any.
    pub caution: Option<String>,
}

/// Find the strongest positive DEPT-90 / DEPT-135 (or EditedHsqc) height ratio
/// across matched peaks so low-level DEPT-90 CH₂/CH₃ breakthrough leakage can be
/// recognized and treated as inconclusive rather than forcing `CH`.
fn max_dept90_to_135_ratio(
    dept90: &CarbonEditSource,
    sources: &[&CarbonEditSource],
) -> Option<f64> {
    let mut best = 0.0_f64;
    for s135 in sources.iter().filter(|s| {
        matches!(
            s.kind,
            CarbonEditKind::Dept135 | CarbonEditKind::DeptQ135 | CarbonEditKind::EditedHsqc
        )
    }) {
        let tol = dept90.tol_ppm.max(s135.tol_ppm);
        for p90 in dept90.peaks.iter().filter(|p| p.signed_height > 0.0) {
            if let Some(p135) = s135
                .peaks
                .iter()
                .filter(|p| p.signed_height > 0.0 && (p.carbon_ppm - p90.carbon_ppm).abs() <= tol)
                .max_by(|a, b| a.signed_height.abs().total_cmp(&b.signed_height.abs()))
            {
                let ratio = p90.signed_height.abs() / p135.signed_height.abs().max(1e-12);
                if ratio.is_finite() {
                    best = best.max(ratio);
                }
            }
        }
    }
    (best > 0.0).then_some(best)
}

fn matched_dept135_height(carbon_ppm: f64, tol: f64, sources: &[&CarbonEditSource]) -> Option<f64> {
    sources
        .iter()
        .filter(|s| {
            matches!(
                s.kind,
                CarbonEditKind::Dept135 | CarbonEditKind::DeptQ135 | CarbonEditKind::EditedHsqc
            )
        })
        .flat_map(|s| s.peaks.iter())
        .filter(|p| (p.carbon_ppm - carbon_ppm).abs() <= tol)
        .map(|p| p.signed_height.abs())
        .max_by(|a, b| a.total_cmp(b))
}

fn format_proton_shifts(hits: &[&EditedPeak]) -> String {
    let mut hs: Vec<f64> = hits.iter().filter_map(|p| p.proton_ppm).collect();
    hs.sort_by(|a, b| b.total_cmp(a));
    let mut distinct: Vec<f64> = Vec::new();
    for h in hs {
        if distinct.last().is_none_or(|&prev| (prev - h).abs() > 0.015) {
            distinct.push(h);
        }
    }
    if distinct.is_empty() {
        return String::new();
    }
    let shown = distinct
        .iter()
        .take(2)
        .map(|h| format!("{h:.2}"))
        .collect::<Vec<_>>()
        .join(", ");
    if distinct.len() > 2 {
        format!("{shown}… ¹H")
    } else {
        format!("{shown} ¹H")
    }
}

/// Partition `raw_hits` into peaks owned by `carbon_ppm` vs peaks owned by a closer
/// neighbor carbon (or tied within 0.015 ppm) in `all_carbon_ppms`.
fn filter_owned_hits<'a>(
    carbon_ppm: f64,
    carbon_step_ppm: f64,
    tol: f64,
    raw_hits: &[&'a EditedPeak],
    all_carbon_ppms: &[f64],
) -> (Vec<&'a EditedPeak>, Option<f64>) {
    let self_eps = (carbon_step_ppm * 0.25).max(1e-4);
    let mut owned = Vec::new();
    let mut shared_neighbor: Option<f64> = None;
    for &hit in raw_hits.iter() {
        let d_self = (hit.carbon_ppm - carbon_ppm).abs();
        let closer = all_carbon_ppms
            .iter()
            .copied()
            .filter(|&other| (other - carbon_ppm).abs() > self_eps)
            .filter(|&other| (hit.carbon_ppm - other).abs() <= tol)
            .min_by(|a, b| {
                (hit.carbon_ppm - a)
                    .abs()
                    .total_cmp(&(hit.carbon_ppm - b).abs())
            });
        if let Some(other) = closer {
            let d_other = (hit.carbon_ppm - other).abs();
            // If another carbon is strictly closer or virtually equidistant (within 0.015 ppm),
            // do not let this carbon claim the neighbor's auxiliary peak.
            if d_other <= d_self + 0.015 {
                shared_neighbor.get_or_insert(other);
                continue;
            }
        }
        owned.push(hit);
    }
    (owned, shared_neighbor)
}

/// Classify a single ¹³C{¹H} peak at `carbon_ppm` using all linked auxiliary sources.
/// `all_carbon_ppms` is the full picked ¹³C peak list so shared windows are assigned only
/// to the nearest carbon and neighboring carbons are marked inconclusive rather than mis-typed.
/// Returns `None` if no source covers `carbon_ppm` (e.g., no linked DEPT/APT/HSQC or all out of sweep).
pub fn classify_carbon_peak(
    carbon_ppm: f64,
    carbon_step_ppm: f64,
    is_weak_peak: bool,
    all_carbon_ppms: &[f64],
    sources: &[&CarbonEditSource],
) -> Option<CarbonTyping> {
    if sources.is_empty() {
        return None;
    }
    let mut allowed: u8 = BIT_ALL;
    let mut evidence = Vec::new();
    let mut cautions = Vec::new();
    let mut used_any = false;
    let mut conflict = false;

    for &src in sources {
        let [lo, hi] = src.carbon_sweep;
        let tol = src.tol_ppm.max(carbon_step_ppm * 2.0);
        // Never infer absence outside the auxiliary spectrum's carbon sweep!
        if carbon_ppm < lo - tol || carbon_ppm > hi + tol {
            continue;
        }
        let near_edge = carbon_ppm < lo + tol || carbon_ppm > hi - tol;
        let raw_hits: Vec<&EditedPeak> = src
            .peaks
            .iter()
            .filter(|p| (p.carbon_ppm - carbon_ppm).abs() <= tol)
            .collect();
        let (hits, shared_neighbor) =
            filter_owned_hits(carbon_ppm, carbon_step_ppm, tol, &raw_hits, all_carbon_ppms);

        // If all matching hits in this source belong to a closer/tied neighboring ¹³C peak,
        // treat this source as inconclusive (neither falsely protonated nor falsely quaternary C).
        if hits.is_empty()
            && let Some(other) = shared_neighbor
        {
            used_any = true;
            evidence.push(format!(
                "{}: shared window with {other:.2} ppm",
                src.kind.label()
            ));
            cautions.push(format!(
                "Adjacent ¹³C line at {other:.2} ppm shares this {} window",
                src.kind.label()
            ));
            continue;
        }

        let has_pos = hits.iter().any(|p| p.signed_height > 0.0);
        let has_neg = hits.iter().any(|p| p.signed_height < 0.0);

        // Opposite-sign overlap in ONE source is inconclusive for that source only (I5);
        // do NOT wipe out clean evidence from other sources.
        if src.kind.is_signed_edited() && has_pos && has_neg {
            used_any = true;
            evidence.push(format!(
                "{}: mixed ± peaks within tolerance",
                src.kind.label()
            ));
            cautions.push(format!(
                "Opposite-sign {} peaks fall within ±{tol:.2} ppm",
                src.kind.label()
            ));
            continue;
        }

        let absence_guarded = is_weak_peak || src.absence_unreliable;

        let mask = match src.kind {
            CarbonEditKind::Dept135 => {
                if has_pos {
                    evidence.push("DEPT-135 (+)".into());
                    BIT_CH | BIT_CH3
                } else if has_neg {
                    evidence.push("DEPT-135 (−)".into());
                    BIT_CH2
                } else if near_edge {
                    continue;
                } else if absence_guarded {
                    evidence.push("absent in DEPT-135 (inconclusive)".into());
                    cautions.push(if is_weak_peak {
                        "Weak ¹³C peak absent in DEPT-135 — may be below noise floor".into()
                    } else {
                        "DEPT-135 peak list is capped or edited — absence is inconclusive".into()
                    });
                    BIT_ALL
                } else {
                    evidence.push("absent in DEPT-135".into());
                    BIT_C
                }
            }
            CarbonEditKind::Dept90 => {
                if !hits.is_empty() {
                    let all_neg_90 = src.peaks.iter().all(|p| p.signed_height < 0.0);
                    if has_neg && !has_pos {
                        if all_neg_90 {
                            evidence.push("DEPT-90 (−, inverted?)".into());
                            cautions.push("DEPT-90 peaks are all negative — verify phase".into());
                        } else {
                            evidence.push("DEPT-90 (−, possible CH₂ leak)".into());
                            cautions.push(
                                "Negative DEPT-90 line suggests CH₂ breakthrough leakage (θ > 90°)"
                                    .into(),
                            );
                        }
                        BIT_ALL
                    } else {
                        let strongest_90 = hits
                            .iter()
                            .map(|p| p.signed_height.abs())
                            .fold(0.0_f64, f64::max);
                        let is_leakage = if let Some(max_ratio) =
                            max_dept90_to_135_ratio(src, sources)
                            && let Some(h135) = matched_dept135_height(carbon_ppm, tol, sources)
                        {
                            let ratio = strongest_90 / h135.max(1e-12);
                            ratio < 0.20 * max_ratio
                        } else {
                            src.peaks.len() > 1 && strongest_90 < 0.12 * src.max_abs
                        };
                        if is_leakage {
                            evidence.push("DEPT-90 (weak, possible leak)".into());
                            cautions.push(
                                "Weak DEPT-90 line may be CH₂/CH₃ breakthrough leakage — verify pulse calibration"
                                    .into(),
                            );
                            BIT_ALL
                        } else {
                            evidence.push("DEPT-90 (+)".into());
                            BIT_CH
                        }
                    }
                } else if near_edge {
                    continue;
                } else if absence_guarded {
                    evidence.push("absent in DEPT-90 (inconclusive)".into());
                    cautions.push(if is_weak_peak {
                        "Weak ¹³C peak absent in DEPT-90 — cannot rule out CH".into()
                    } else {
                        "DEPT-90 peak list is capped or edited — absence cannot rule out CH".into()
                    });
                    BIT_ALL
                } else {
                    evidence.push("absent in DEPT-90".into());
                    BIT_C | BIT_CH2 | BIT_CH3
                }
            }
            CarbonEditKind::Dept45 => {
                if !hits.is_empty() {
                    evidence.push("DEPT-45 (+)".into());
                    BIT_CH | BIT_CH2 | BIT_CH3
                } else if near_edge {
                    continue;
                } else if absence_guarded {
                    evidence.push("absent in DEPT-45 (inconclusive)".into());
                    cautions.push(if is_weak_peak {
                        "Weak ¹³C peak absent in DEPT-45 — may be below noise floor".into()
                    } else {
                        "DEPT-45 peak list is capped or edited — absence is inconclusive".into()
                    });
                    BIT_ALL
                } else {
                    evidence.push("absent in DEPT-45".into());
                    BIT_C
                }
            }
            CarbonEditKind::DeptQ135 => {
                if has_pos {
                    evidence.push("DEPTQ-135 (+)".into());
                    BIT_CH | BIT_CH3
                } else if has_neg {
                    evidence.push("DEPTQ-135 (−)".into());
                    BIT_C | BIT_CH2
                } else {
                    continue;
                }
            }
            CarbonEditKind::Apt => {
                if has_pos {
                    evidence.push("APT (+)".into());
                    BIT_C | BIT_CH2
                } else if has_neg {
                    evidence.push("APT (−)".into());
                    BIT_CH | BIT_CH3
                } else {
                    continue;
                }
            }
            CarbonEditKind::EditedHsqc => {
                let h_txt = format_proton_shifts(&hits);
                let h_note = if h_txt.is_empty() {
                    String::new()
                } else {
                    format!(" · {h_txt}")
                };
                if has_pos {
                    evidence.push(format!("Edited HSQC (+{h_note})"));
                    BIT_CH | BIT_CH3
                } else if has_neg {
                    evidence.push(format!("Edited HSQC (−{h_note})"));
                    BIT_CH2
                } else if near_edge {
                    continue;
                } else if src
                    .secondary_peaks
                    .iter()
                    .any(|p| (p.carbon_ppm - carbon_ppm).abs() <= tol)
                {
                    evidence.push("secondary edited HSQC pick nearby".into());
                    cautions.push(
                        "Only a secondary/sidelobe edited HSQC peak falls near this shift — absence is inconclusive"
                            .into(),
                    );
                    BIT_ALL
                } else if absence_guarded {
                    evidence.push("absent in edited HSQC (inconclusive)".into());
                    cautions.push(if is_weak_peak {
                        "Weak ¹³C peak absent in edited HSQC — may be below detection limit".into()
                    } else {
                        "Edited HSQC pick threshold is elevated or capped — absence is inconclusive"
                            .into()
                    });
                    BIT_ALL
                } else {
                    evidence.push("absent in edited HSQC".into());
                    BIT_C
                }
            }
            CarbonEditKind::Hsqc => {
                if !hits.is_empty() {
                    let h_txt = format_proton_shifts(&hits);
                    let h_note = if h_txt.is_empty() {
                        String::new()
                    } else {
                        format!(" ({h_txt})")
                    };
                    evidence.push(format!("HSQC{h_note}"));
                    BIT_CH | BIT_CH2 | BIT_CH3
                } else if near_edge {
                    continue;
                } else if src
                    .secondary_peaks
                    .iter()
                    .any(|p| (p.carbon_ppm - carbon_ppm).abs() <= tol)
                {
                    evidence.push("secondary HSQC pick nearby".into());
                    cautions.push(
                        "Only a secondary/sidelobe HSQC peak falls near this shift — absence is inconclusive"
                            .into(),
                    );
                    BIT_ALL
                } else if absence_guarded {
                    evidence.push("absent in HSQC (inconclusive)".into());
                    cautions.push(if is_weak_peak {
                        "Weak ¹³C peak absent in HSQC — may be below detection limit".into()
                    } else {
                        "HSQC pick threshold is elevated or capped — absence is inconclusive".into()
                    });
                    BIT_ALL
                } else {
                    evidence.push("absent in HSQC".into());
                    BIT_C
                }
            }
        };

        used_any = true;
        allowed &= mask;
        if allowed == 0 {
            conflict = true;
        }
    }

    if !used_any {
        return None;
    }

    let kind = if conflict {
        CarbonType::Ambiguous
    } else {
        mask_to_type(allowed)
    };

    if conflict && cautions.is_empty() {
        cautions.push(
            "Conflicting multiplicity evidence across spectra — verify polarity and chemical shift alignment"
                .into(),
        );
    } else if kind == CarbonType::ChOrCh3 {
        cautions.push(
            "DEPT-135 / edited HSQC alone cannot distinguish CH from CH₃ (add DEPT-90 or confirm manually)"
                .into(),
        );
    } else if kind == CarbonType::COrCh2 {
        cautions.push(
            "APT / DEPTQ alone cannot distinguish quaternary C from CH₂ (add DEPT-135 or HSQC)"
                .into(),
        );
    } else if kind == CarbonType::Protonated {
        cautions.push(
            "Unedited HSQC / DEPT-45 confirms attached H (CH, CH₂, or CH₃) — add DEPT-135 or edited HSQC to separate"
                .into(),
        );
    } else if !conflict && kind == CarbonType::Ambiguous && cautions.is_empty() {
        cautions.push(
            "Multiplicity not uniquely narrowed by current spectra — add DEPT-135, DEPT-90, or HSQC"
                .into(),
        );
    }

    let caution = if cautions.is_empty() {
        None
    } else {
        Some(cautions.join(" · "))
    };

    Some(CarbonTyping {
        ppm: carbon_ppm,
        kind,
        evidence,
        caution,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Axis, C, process::Peak2D};

    fn synthetic_13c_dataset(
        experiment: &str,
        peaks: &[(f64, f64)],
        center_ppm: f64,
        width_ppm: f64,
    ) -> Dataset {
        let points = 4096usize;
        let freq_mhz = 125.77;
        let axis = Axis {
            nucleus: "13C".into(),
            points,
            width_hz: width_ppm * freq_mhz,
            frequency_mhz: freq_mhz,
            center_ppm,
            mode: crate::Mode::Direct,
            delay: 0.0,
            conjugate: false,
        };
        let mut data = vec![C::new(0.0, 0.0); points];
        let step = axis.step_ppm();
        for &(ppm, height) in peaks {
            let idx = ((axis.ppm(0) - ppm) / step)
                .round()
                .clamp(0.0, (points - 1) as f64) as usize;
            data[idx].re = height;
        }
        Dataset {
            experiment: experiment.into(),
            processed: true,
            axes: vec![axis],
            data,
            ..Default::default()
        }
    }

    fn synthetic_2d_hsqc(experiment: &str) -> Dataset {
        let f2 = Axis {
            nucleus: "1H".into(),
            points: 64,
            width_hz: 5000.0,
            frequency_mhz: 500.0,
            center_ppm: 5.0,
            mode: crate::Mode::Direct,
            delay: 0.0,
            conjugate: false,
        };
        let f1 = Axis {
            nucleus: "13C".into(),
            points: 128,
            width_hz: 150.0 * 125.77,
            frequency_mhz: 125.77,
            center_ppm: 75.0,
            mode: crate::Mode::States,
            delay: 0.0,
            conjugate: false,
        };
        Dataset {
            experiment: experiment.into(),
            processed: true,
            axes: vec![f2, f1],
            data: vec![C::new(0.0, 0.0); 64 * 128],
            ..Default::default()
        }
    }

    #[test]
    fn classifies_dept_apt_deptq_and_ignores_folder_names_and_magnitude_edited_hsqc() {
        // Explicit pulse sequences decide even inside misleading folders (I3)
        assert_eq!(
            CarbonEditKind::classify_1d("zgpg30", "chem_dept/synthetic_dept_study.zip/13C"),
            None
        );
        assert_eq!(
            CarbonEditKind::classify_1d("deptsp90", "DEPT135+90/exp2"),
            Some(CarbonEditKind::Dept90)
        );
        assert_eq!(
            CarbonEditKind::classify_1d("deptsp135", "13C_dept135"),
            Some(CarbonEditKind::Dept135)
        );
        assert_eq!(
            CarbonEditKind::classify_1d("deptqgpsp", "13"),
            Some(CarbonEditKind::DeptQ135)
        );
        assert_eq!(
            CarbonEditKind::classify_1d("jmod", "14"),
            Some(CarbonEditKind::Apt)
        );
        // Bare "dept" in filename without pulse sequence does not guess DEPT-135
        assert_eq!(CarbonEditKind::classify_1d("", "chem_dept.jdx"), None);
        // Specific leaf filename works when pulse sequence is empty
        assert_eq!(
            CarbonEditKind::classify_1d("", "Sample/02_DEPT135.jdx"),
            Some(CarbonEditKind::Dept135)
        );

        // 2D HSQC: raw magnitude edited HSQC MUST NOT classify as EditedHsqc (B1)
        let hsqc_ed = synthetic_2d_hsqc("hsqcedetgpsisp2.3");
        assert_eq!(
            CarbonEditKind::classify_2d(&hsqc_ed, "hsqc", false),
            Some(CarbonEditKind::Hsqc)
        );
        assert_eq!(
            CarbonEditKind::classify_2d(&hsqc_ed, "hsqc", true),
            Some(CarbonEditKind::EditedHsqc)
        );

        // Echo-antiecho hsqcetgp and unedited HSQC stay standard Hsqc
        let hsqc_ea = synthetic_2d_hsqc("hsqcetgp");
        assert_eq!(
            CarbonEditKind::classify_2d(&hsqc_ea, "unedited_hsqc", true),
            Some(CarbonEditKind::Hsqc)
        );

        // HMBC in a folder named "hsqc" MUST return None (I3)
        let hmbc = synthetic_2d_hsqc("hmbcgpndqf");
        assert_eq!(
            CarbonEditKind::classify_2d(&hmbc, "hsqc_folder/10/pdata/1", true),
            None
        );
    }

    #[test]
    fn dept135_alone_flags_ch_ch3_ambiguity_and_dept90_resolves_all_four_types() {
        let all_c = [172.0, 68.5, 42.0, 14.2];
        let dept135_ds = synthetic_13c_dataset(
            "deptsp135",
            &[(68.5, 80.0), (42.0, -90.0), (14.2, 100.0)],
            110.0,
            220.0,
        );
        let dept90_ds = synthetic_13c_dataset("deptsp90", &[(68.5, 75.0)], 110.0, 220.0);

        let src135 = CarbonEditSource::from_1d(
            "DEPT-135".into(),
            CarbonEditKind::Dept135,
            &dept135_ds,
            &[68.5, 42.0, 14.2],
            false,
            1.0,
            false,
        )
        .unwrap();
        let src90 = CarbonEditSource::from_1d(
            "DEPT-90".into(),
            CarbonEditKind::Dept90,
            &dept90_ds,
            &[68.5],
            false,
            1.0,
            false,
        )
        .unwrap();

        // DEPT-135 alone: C and CH2 unambiguous; CH and CH3 must stay ChOrCh3
        let c = classify_carbon_peak(172.0, 0.05, false, &all_c, &[&src135]).unwrap();
        let ch = classify_carbon_peak(68.5, 0.05, false, &all_c, &[&src135]).unwrap();
        let ch2 = classify_carbon_peak(42.0, 0.05, false, &all_c, &[&src135]).unwrap();
        let ch3 = classify_carbon_peak(14.2, 0.05, false, &all_c, &[&src135]).unwrap();
        assert_eq!(c.kind, CarbonType::C);
        assert_eq!(ch.kind, CarbonType::ChOrCh3);
        assert_eq!(ch2.kind, CarbonType::CH2);
        assert_eq!(ch3.kind, CarbonType::ChOrCh3);

        // Adding DEPT-90 resolves all 4 cleanly
        let ch_r = classify_carbon_peak(68.5, 0.05, false, &all_c, &[&src135, &src90]).unwrap();
        let ch3_r = classify_carbon_peak(14.2, 0.05, false, &all_c, &[&src135, &src90]).unwrap();
        assert_eq!(ch_r.kind, CarbonType::CH);
        assert_eq!(ch3_r.kind, CarbonType::CH3);
    }

    #[test]
    fn guards_weak_peaks_dept90_leakage_shared_windows_and_long_chain_inversion() {
        // 1. 5% CH3 leakage in DEPT-90 MUST NOT force CH (B4)
        let all_c = [68.5, 14.2];
        let d135 = synthetic_13c_dataset("deptsp135", &[(68.5, 80.0), (14.2, 100.0)], 110.0, 220.0);
        let d90_leak =
            synthetic_13c_dataset("deptsp90", &[(68.5, 75.0), (14.2, 5.0)], 110.0, 220.0);
        let s135 = CarbonEditSource::from_1d(
            "DEPT-135".into(),
            CarbonEditKind::Dept135,
            &d135,
            &[68.5, 14.2],
            false,
            1.0,
            false,
        )
        .unwrap();
        let s90 = CarbonEditSource::from_1d(
            "DEPT-90".into(),
            CarbonEditKind::Dept90,
            &d90_leak,
            &[68.5, 14.2],
            false,
            1.0,
            false,
        )
        .unwrap();
        let ch_ok = classify_carbon_peak(68.5, 0.05, false, &all_c, &[&s135, &s90]).unwrap();
        let leak_ch3 = classify_carbon_peak(14.2, 0.05, false, &all_c, &[&s135, &s90]).unwrap();
        assert_eq!(ch_ok.kind, CarbonType::CH);
        assert_eq!(leak_ch3.kind, CarbonType::ChOrCh3);
        assert!(
            leak_ch3
                .caution
                .as_deref()
                .unwrap_or("")
                .contains("leakage")
        );

        // 2. Weak CH missing from DEPT-90 stays ChOrCh3 instead of false CH3 (B3)
        let weak_ch = classify_carbon_peak(14.2, 0.05, true, &all_c, &[&s135, &s90]).unwrap();
        assert_eq!(weak_ch.kind, CarbonType::ChOrCh3);
        // Weak quaternary candidate missing from DEPT-135 stays inconclusive, NOT C (B3)
        let weak_missing =
            classify_carbon_peak(172.0, 0.05, true, &[172.0, 68.5, 14.2], &[&s135]).unwrap();
        assert_eq!(weak_missing.kind, CarbonType::Ambiguous);

        // 3. C/CH pair 0.1 ppm apart: 128.4 gets CH/CH3, 128.5 stays inconclusive (B5)
        let pair_c = [128.5, 128.4];
        let arom135 = synthetic_13c_dataset("deptsp135", &[(128.4, 90.0)], 110.0, 220.0);
        let s_arom = CarbonEditSource::from_1d(
            "DEPT-135".into(),
            CarbonEditKind::Dept135,
            &arom135,
            &[128.4],
            false,
            1.0,
            false,
        )
        .unwrap();
        let owned = classify_carbon_peak(128.4, 0.05, false, &pair_c, &[&s_arom]).unwrap();
        let neighbor = classify_carbon_peak(128.5, 0.05, false, &pair_c, &[&s_arom]).unwrap();
        assert_eq!(owned.kind, CarbonType::ChOrCh3);
        assert_eq!(neighbor.kind, CarbonType::Ambiguous);
        assert!(neighbor.caution.as_deref().unwrap_or("").contains("shares"));

        // 4. Inverted long-chain DEPT-135 (many + CH2, one - CH3 at 14.1 ppm) triggers polarity warning (I1)
        let long_chain = synthetic_13c_dataset(
            "deptsp135",
            &[
                (31.9, 80.0),
                (29.7, 90.0),
                (29.4, 85.0),
                (22.7, 80.0),
                (14.1, -95.0),
            ],
            110.0,
            220.0,
        );
        let s_long = CarbonEditSource::from_1d(
            "DEPT-135".into(),
            CarbonEditKind::Dept135,
            &long_chain,
            &[31.9, 29.7, 29.4, 22.7, 14.1],
            false,
            1.0,
            false,
        )
        .unwrap();
        assert!(
            s_long.polarity_warning().is_some(),
            "inverted long-chain DEPT-135 must warn"
        );

        // 5. Opposite-sign overlap in coarse Edited HSQC does NOT wipe out clean DEPT-135 (I5)
        let hsqc_ds = synthetic_2d_hsqc("hsqcedetgp");
        let hsqc_src = CarbonEditSource::from_2d(
            "Edited HSQC".into(),
            CarbonEditKind::EditedHsqc,
            &hsqc_ds,
            (
                &[
                    Peak2D {
                        x_ppm: 3.80,
                        y_ppm: 42.1,
                        height: -80.0,
                    },
                    Peak2D {
                        x_ppm: 3.55,
                        y_ppm: 42.4,
                        height: 60.0,
                    },
                ],
                &[],
            ),
            false,
            2,
            false,
        )
        .unwrap();
        let d135_clean = synthetic_13c_dataset("deptsp135", &[(42.0, -90.0)], 110.0, 220.0);
        let s135_clean = CarbonEditSource::from_1d(
            "DEPT-135".into(),
            CarbonEditKind::Dept135,
            &d135_clean,
            &[42.0],
            false,
            1.0,
            false,
        )
        .unwrap();
        let res =
            classify_carbon_peak(42.0, 0.05, false, &[42.0], &[&s135_clean, &hsqc_src]).unwrap();
        assert_eq!(res.kind, CarbonType::CH2);
        assert!(res.caution.is_some());
    }
}
