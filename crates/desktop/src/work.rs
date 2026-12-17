mod corrections;
mod coupled;
pub use coupled::{Coupled, Splitting};
#[cfg(all(test, not(target_arch = "wasm32")))]
mod drop_tests;
mod history;
use history::Snapshot;
mod measure;
pub(crate) use measure::{Picks, SavedMeasurements};
use plot::Tool;

use super::{platform, plot};
use iced::{Subscription, Task};
use renmr::{
    Dataset, Files, Result, case,
    process::{self, BaselineMethod, Options},
    spin, structure,
};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

/// User-assigned non-analyte classification for a 1D signal or peak.
/// Excluded from automatic H-count reference selection and marked in reports.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SignalTag {
    Solvent,
    Water,
    Grease,
    Impurity,
}

impl SignalTag {
    pub const ALL: [Self; 4] = [Self::Solvent, Self::Water, Self::Grease, Self::Impurity];

    pub const fn label(self) -> &'static str {
        match self {
            Self::Solvent => "Solvent",
            Self::Water => "Water",
            Self::Grease => "Grease",
            Self::Impurity => "Impurity",
        }
    }
}

/// Manual multiplicity label and/or J-coupling override anchored to a 1D signal center.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct MultipletOverride {
    pub ppm: f64,
    #[serde(default)]
    pub label: Option<String>,
    #[serde(default)]
    pub j_hz: Vec<f64>,
}

impl MultipletOverride {
    pub const LABELS: [&'static str; 9] = ["s", "d", "t", "q", "dd", "dt", "td", "m", "br s"];

    pub fn parse_j_list(input: &str) -> Result<Vec<f64>> {
        let trimmed = input.trim();
        if trimmed.is_empty() {
            return Ok(Vec::new());
        }
        let mut out = Vec::new();
        for part in trimmed
            .split([',', ';', '/'])
            .flat_map(|s| s.split_whitespace())
        {
            if part.is_empty() {
                continue;
            }
            let v: f64 = part.parse().map_err(|_| {
                format!("Invalid J value '{part}'. Enter Hz values separated by commas.")
            })?;
            if !v.is_finite() || !(0.1..=500.0).contains(&v) {
                return Err(format!(
                    "J value {v} Hz is out of range (expected 0.1–500 Hz)."
                ));
            }
            out.push(v);
        }
        if out.len() > 4 {
            return Err("Enter at most 4 J coupling values.".into());
        }
        out.sort_by(|a, b| b.total_cmp(a));
        Ok(out)
    }

    pub fn is_empty(&self) -> bool {
        self.label.is_none() && self.j_hz.is_empty()
    }
}

/// User-confirmed manual assignment pinning a 1D signal/peak or 2D cross-peak
/// to a structure atom ID.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ManualAssignment {
    pub ppm: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub indirect_ppm: Option<f64>,
    pub atom_id: u64,
}

pub(crate) struct ManualFitCheck {
    pub text: String,
    pub review: bool,
}

/// Source for a 2D spectrum's F2 (top) or F1 (right) marginal trace.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
pub enum TraceSource {
    /// Automatically attach the best matching linked/same-sample 1D spectrum by nucleus,
    /// falling back to the internal absolute max projection.
    #[default]
    Auto,
    /// Always display the internal absolute max projection of the visible 2D plane.
    Projection,
    /// Attach a specific open 1D document by name and zero-based occurrence index
    /// (disambiguating duplicate document names such as Bruker `"1"` or `"Difference"`).
    External {
        #[serde(alias = "doc")]
        name: String,
        #[serde(default)]
        occurrence: usize,
    },
}

pub const MAX_VOLUMES_2D: usize = 512;

/// Layout mode when comparing multiple 1D spectra of the same nucleus.
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum StackMode {
    /// Draw all compared 1D spectra on a single shared baseline.
    #[default]
    Overlay,
    /// Stack each spectrum on its own vertically separated baseline.
    Vertical,
    /// Oblique staggered array (vertical + horizontal offset per trace).
    Staggered,
}

impl StackMode {
    pub const fn label(self) -> &'static str {
        match self {
            Self::Overlay => "Overlay",
            Self::Vertical => "Stack",
            Self::Staggered => "Staggered",
        }
    }
}

/// Intensity scaling mode across overlaid or stacked 1D spectra.
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum StackScale {
    /// Normalize each spectrum independently to match the active spectrum's peak height.
    #[default]
    Normalized,
    /// Share one absolute intensity scale across all displayed spectra.
    TrueScale,
}

pub const DEFAULT_STACK_SPACING: u8 = 65;
pub const DEFAULT_STACK_STAGGER: u8 = 12;

const fn default_stack_spacing() -> u8 {
    DEFAULT_STACK_SPACING
}

const fn default_stack_stagger() -> u8 {
    DEFAULT_STACK_STAGGER
}

/// Display settings for multi-spectrum 1D overlay, vertical stack, and staggered views.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub struct StackSettings {
    #[serde(default)]
    pub mode: StackMode,
    #[serde(default)]
    pub scale: StackScale,
    /// Vertical separation between adjacent stacked baselines in percent (20..=120).
    #[serde(default = "default_stack_spacing")]
    pub spacing: u8,
    /// Total horizontal skew across a staggered array in percent of plot width (0..=35).
    #[serde(default = "default_stack_stagger")]
    pub stagger: u8,
}

impl Default for StackSettings {
    fn default() -> Self {
        Self {
            mode: StackMode::Overlay,
            scale: StackScale::Normalized,
            spacing: DEFAULT_STACK_SPACING,
            stagger: DEFAULT_STACK_STAGGER,
        }
    }
}

impl StackSettings {
    pub fn clamped(self) -> Self {
        Self {
            mode: self.mode,
            scale: self.scale,
            spacing: self.spacing.clamp(20, 120),
            stagger: self.stagger.clamp(0, 35),
        }
    }
}

/// User-defined rectangular 2D cross-peak volume integration box.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct VolumeBox2D {
    /// Direct-axis (F2) interval `[hi_ppm, lo_ppm]`.
    pub x_ppm: [f64; 2],
    /// Indirect-axis (F1) interval `[hi_ppm, lo_ppm]`.
    pub y_ppm: [f64; 2],
    /// Signed 2D bilinear volume in intensity × ppm².
    pub volume: f64,
    /// True when perimeter intensity indicates baseline offset or edge cut.
    #[serde(default)]
    pub border_sensitive: bool,
    /// True when positive and negative lobes inside the box cancel appreciably.
    #[serde(default)]
    pub mixed_sign: bool,
}

impl VolumeBox2D {
    pub fn contains(&self, x: f64, y: f64) -> bool {
        let (x_lo, x_hi) = (
            self.x_ppm[0].min(self.x_ppm[1]),
            self.x_ppm[0].max(self.x_ppm[1]),
        );
        let (y_lo, y_hi) = (
            self.y_ppm[0].min(self.y_ppm[1]),
            self.y_ppm[0].max(self.y_ppm[1]),
        );
        (x_lo..=x_hi).contains(&x) && (y_lo..=y_hi).contains(&y)
    }

    pub fn overlaps(&self, x: [f64; 2], y: [f64; 2]) -> bool {
        let (ax_lo, ax_hi) = (
            self.x_ppm[0].min(self.x_ppm[1]),
            self.x_ppm[0].max(self.x_ppm[1]),
        );
        let (ay_lo, ay_hi) = (
            self.y_ppm[0].min(self.y_ppm[1]),
            self.y_ppm[0].max(self.y_ppm[1]),
        );
        let (bx_lo, bx_hi) = (x[0].min(x[1]), x[0].max(x[1]));
        let (by_lo, by_hi) = (y[0].min(y[1]), y[0].max(y[1]));
        ax_lo < bx_hi && bx_lo < ax_hi && ay_lo < by_hi && by_lo < ay_hi
    }

    pub fn caution(&self) -> bool {
        self.border_sensitive || self.mixed_sign
    }

    pub fn center(&self) -> (f64, f64) {
        (
            0.5 * (self.x_ppm[0] + self.x_ppm[1]),
            0.5 * (self.y_ppm[0] + self.y_ppm[1]),
        )
    }
}

fn sample_folder(name: &str) -> &str {
    let path = name.rsplit_once("/pdata/").map_or(name, |(a, _)| a);
    path.rsplit_once('/').map_or("", |(a, _)| a)
}

/// Evidence on the original axis. Retain it when the user applies this
/// exact offset so the study can distinguish a choice from a live suggestion.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(crate) struct ReferenceMarker {
    pub standard: std::borrow::Cow<'static, str>,
    pub observed: f64,
    pub target: f64,
    pub evidence: String,
    pub reason: std::borrow::Cow<'static, str>,
}

impl ReferenceMarker {
    fn detect(spectrum: &Dataset) -> Option<Self> {
        let positions = |p: &[f64]| {
            p.iter()
                .map(|x| format!("{x:.4}"))
                .collect::<Vec<_>>()
                .join(", ")
        };
        if let Some(m) = process::proton_reference(spectrum) {
            let (expected, observed) = m.evidence_ppm.split_at(2);
            let pattern = if m.standard == "DSS candidate" {
                "Propyl groups"
            } else {
                "Si pair and solvent"
            };
            return Some(Self {
                standard: std::borrow::Cow::Borrowed(m.standard),
                observed: m.observed_ppm,
                target: m.target_ppm,
                evidence: format!(
                    "{pattern} at {} ppm. ¹³C satellite tests at {} ppm.",
                    positions(observed),
                    positions(expected)
                ),
                reason: std::borrow::Cow::Borrowed(m.reason),
            });
        }
        let m = process::carbon_reference(spectrum)?;
        let evidence = match m.solvent_target_ppm {
            Some(target) => {
                let center = m.solvent_pattern_ppm[m.solvent_pattern_ppm.len() / 2];
                format!(
                    "Solvent pattern at {} ppm. Center to {target:.2} ppm would shift by {:+.4} ppm.",
                    positions(&m.solvent_pattern_ppm),
                    target - center
                )
            }
            None => "One isolated line within 4 ppm of zero.".into(),
        };
        Some(Self {
            standard: std::borrow::Cow::Borrowed(m.standard),
            observed: m.observed_ppm,
            target: m.target_ppm,
            evidence,
            reason: std::borrow::Cow::Borrowed(m.reason),
        })
    }
}

/// One analyte signal selected for qNMR evaluation.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct QnmrAnalyteSignal {
    pub ppm: f64,
    pub n_text: String,
}

/// Editable text field in the qNMR purity & molar-ratio calculator.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QnmrField {
    StdName,
    StdN,
    StdMw,
    StdMass,
    StdPurity,
    StdPurityU,
    AnalyteName,
    AnalyteMw,
    SampleMass,
    TheoreticalMmol,
    BalanceU,
    IntegralRelU,
    D1,
    T1Std,
    T1Analyte,
}

fn format_qnmr_num(v: f64) -> String {
    let s = format!("{v:.3}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s.is_empty() || s == "-0" {
        "0".to_owned()
    } else {
        s.to_owned()
    }
}

/// Per-document quantitative NMR (qNMR) assay setup.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct QnmrSetup {
    pub std_name: String,
    pub std_ppm: Option<f64>,
    pub std_n: String,
    pub std_mw: String,
    pub std_mass_mg: String,
    pub std_purity_pct: String,
    pub std_purity_u_pct: String,
    pub analyte_name: String,
    pub analyte_signals: Vec<QnmrAnalyteSignal>,
    pub analyte_mw: String,
    pub sample_mass_mg: String,
    pub theoretical_mmol: String,
    pub balance_u_mg: String,
    pub integral_rel_u_pct: String,
    pub d1_s: String,
    pub t1_std_s: String,
    #[serde(default)]
    pub t1_std_from_preset: bool,
    pub t1_analyte_s: String,
    pub flip_angle_deg: f64,
}

impl Default for QnmrSetup {
    fn default() -> Self {
        Self {
            std_name: String::new(),
            std_ppm: None,
            std_n: "1".to_owned(),
            std_mw: String::new(),
            std_mass_mg: String::new(),
            std_purity_pct: "99.90".to_owned(),
            std_purity_u_pct: "0.05".to_owned(),
            analyte_name: String::new(),
            analyte_signals: Vec::new(),
            analyte_mw: String::new(),
            sample_mass_mg: String::new(),
            theoretical_mmol: String::new(),
            balance_u_mg: "0.02".to_owned(),
            integral_rel_u_pct: "0.5".to_owned(),
            d1_s: String::new(),
            t1_std_s: String::new(),
            t1_std_from_preset: false,
            t1_analyte_s: String::new(),
            flip_angle_deg: 90.0,
        }
    }
}

impl QnmrSetup {
    pub fn for_dataset(raw: &Dataset) -> Self {
        let mut s = Self::default();
        if let Some(d1) = raw.relaxation_delay_s
            && d1.is_finite()
            && d1 > 0.0
        {
            s.d1_s = format_qnmr_num(d1);
        }
        let exp = raw.experiment.to_ascii_lowercase();
        if exp.contains("zg30") || exp.contains("zgpg30") || exp.contains("zgig30") {
            s.flip_angle_deg = 30.0;
        }
        s
    }

    /// True if the user has configured any qNMR signal, standard, mass, or T1 parameter.
    pub fn is_configured(&self) -> bool {
        self.std_ppm.is_some()
            || !self.analyte_signals.is_empty()
            || !self.std_name.trim().is_empty()
            || !self.std_mw.trim().is_empty()
            || !self.std_mass_mg.trim().is_empty()
            || !self.analyte_name.trim().is_empty()
            || !self.analyte_mw.trim().is_empty()
            || !self.sample_mass_mg.trim().is_empty()
            || !self.theoretical_mmol.trim().is_empty()
            || !self.t1_std_s.trim().is_empty()
            || !self.t1_analyte_s.trim().is_empty()
    }
}

/// Resolved integral anchor for a qNMR standard or analyte signal.
#[derive(Clone, Debug)]
pub struct QnmrResolvedSignal {
    pub center_ppm: f64,
    pub lo_ppm: f64,
    pub hi_ppm: f64,
    pub area: f64,
    pub source_id: (bool, usize),
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct Document {
    pub name: String,
    pub mixture: Option<Arc<spin::LibraryFit>>,
    // No atom IDs or absolute counts. Never use these groups as an Analysis.
    pub provisional: Option<Arc<spin::ProvisionalFit>>,
    /// Optional display layer on top of the current simulation. Never supplies
    /// assignment evidence, coupling information, or an integral calibration.
    pub isolated: Option<Arc<spin::IsolatedReview>>,
    pub(crate) fit_on_select: bool,
    // The active draft is edited in Workspace. Park it here on a switch.
    pub(crate) parked: crate::simulation::Draft,
    pub raw: Arc<Dataset>,
    pub(crate) input_id: std::sync::OnceLock<String>,
    pub(crate) can_phase_1d: bool,
    pub(crate) quality: Option<process::Quality>,
    pub spectrum: Arc<Dataset>,
    pub settings: Options,
    pub(crate) marker: Option<ReferenceMarker>,
    pub difference: Option<String>,
    pub coupled: Coupled,
    pub estimated_phase: Option<[f64; 2]>,
    pub review_broadening_hz: Option<f64>,
    pub history: Vec<Options>,
    pub peaks: Vec<f64>,
    pub(crate) picks: Picks,
    pub groups: Vec<spin::Multiplet>,
    pub cross: Vec<process::Peak2D>,
    pub secondary_start: usize,
    pub pick_percent: u8,
    // A unit area ratio and a known 1 H reference have different meanings.
    pub area_units: usize,
    pub(crate) area_basis: AreaBasis,
    pub area_reference: Option<f64>,
    // Unedited ranges follow the signal list and its calibration. Once the user
    // changes a boundary the manual set stays independent of peak-list edits.
    pub custom_ranges: bool,
    pub(crate) adjusted_signals: bool,
    pub integral_units: Option<usize>,
    pub(crate) integral_basis: AreaBasis,
    pub region_reference: Option<usize>,
    pub regions: Vec<(f64, f64, f64)>,
    // One optional, display-only comparison for the current integral list.
    // A missing result means this range failed the profile checks.
    pub(crate) line_review: Option<(usize, Option<process::LocalLineArea>)>,
    pub(crate) region_checks: Vec<Option<process::IntegralDiagnostics>>,
    // Signal and custom integral boundaries can diverge. Keep their checks separate.
    pub(crate) signal_checks: Vec<Option<process::IntegralDiagnostics>>,
    pub view: plot::View,
    pub analysis: Option<Arc<Analysis>>,
    pub include: bool,
    pub(crate) linked: bool,
    pub(crate) signal_tags: Vec<(f64, SignalTag)>,
    pub(crate) multiplet_overrides: Vec<MultipletOverride>,
    pub(crate) manual_assignments: Vec<ManualAssignment>,
    pub(crate) f2_trace: TraceSource,
    pub(crate) f1_trace: TraceSource,
    pub volumes_2d: Vec<VolumeBox2D>,
    pub volume_reference: Option<usize>,
    pub volume_units: usize,
    pub(crate) carbon_types: Vec<(f64, process::CarbonType)>,
    pub(crate) invert_edit_sign: bool,
    pub(crate) edit_role: process::CarbonEditRole,
    pub qnmr: QnmrSetup,
}
impl Document {
    pub(crate) fn proton_absorption(&self) -> bool {
        matches!(self.spectrum.axes.as_slice(), [a] if a.nucleus == "1H")
            && self.spectrum.processed
            && self.difference.is_none()
            && self.quality.is_some()
            && !process::phase_sensitive(&self.spectrum)
    }

    /// The solvent limits which standard can be specified. Its presence
    /// must come from the user's sample record, never from the drawing.
    pub(crate) fn standard_option(&self) -> Option<process::ProtonStandard> {
        if !self.proton_absorption()
            || self.settings.shift_ppm != 0.
            || self.spectrum.assumed_tms_ppm.is_some()
            || self.marker.is_some()
        {
            return None;
        }
        match renmr::reference::solvent_key(&self.spectrum.solvent).as_str() {
            "d2o" => Some(process::ProtonStandard::Dss),
            "cdcl3" | "dmsod6" | "cd3od" | "acetoned6" => Some(process::ProtonStandard::Tms),
            _ => None,
        }
    }

    pub(crate) fn defaults(raw: &Dataset) -> Options {
        Options {
            auto_phase: !raw.processed,
            baseline: !raw.processed,
            ..Default::default()
        }
    }
    pub(crate) fn new(name: String, raw: Arc<Dataset>, settings: Options) -> Result<Self> {
        let (mut spectrum, estimated) = process::process_with_estimates(&raw, &settings)?;
        let picks = Picks::new(&raw, &spectrum);
        // Refine the tail warning before quality assessment. The inspector
        // and exported report then share the same evidence and wording.
        if let Some(note) = spectrum
            .warnings
            .iter_mut()
            .find(|s| s.starts_with("FID tail"))
        {
            use process::RingingStatus::*;
            match picks.ringing {
                CoherentWings { spacing_hz, center_ppm, .. } => {
                    *note = format!("FID tail · possible ripples near {center_ppm:.3} ppm ({spacing_hz:.2} Hz spacing). Cannot separate ripples from real peaks. Inspect before integrating.");
                }
                Inconclusive => *note = "FID tail contains signal. Ripple check inconclusive. Inspect weak lines before integrating.".into(),
                Localized => *note = "FID tail contains signal. Inspect possible sidelobes in Ripples and keep any overlapping peaks.".into(),
                NoTail | Unavailable => {}
            }
        }
        let spectrum = Arc::new(spectrum);
        let qnmr = QnmrSetup::for_dataset(&raw);
        let mut doc = Self {
            picks,
            marker: if settings.shift_ppm == 0. {
                ReferenceMarker::detect(&spectrum)
            } else {
                None
            },
            groups: Vec::new(),
            name,
            mixture: None,
            provisional: None,
            isolated: None,
            fit_on_select: false,
            parked: Default::default(),
            can_phase_1d: raw.axes.len() == 1
                && (!raw.processed || raw.data.iter().any(|z| z.im != 0.)),
            quality: process::quality(&spectrum),
            input_id: Default::default(),
            raw,
            spectrum,
            settings,
            difference: None,
            coupled: Coupled::default(),
            estimated_phase: estimated.direct,
            review_broadening_hz: estimated.review_broadening_hz,
            history: Vec::new(),
            peaks: Vec::new(),
            cross: vec![],
            secondary_start: 0,
            pick_percent: 2,
            area_units: 1,
            area_basis: AreaBasis::Ratio,
            area_reference: None,
            custom_ranges: false,
            adjusted_signals: false,
            integral_units: None,
            integral_basis: AreaBasis::Ratio,
            region_reference: None,
            regions: vec![],
            region_checks: vec![],
            line_review: None,
            signal_checks: vec![],
            view: Default::default(),
            analysis: None,
            include: false,
            linked: false,
            signal_tags: Vec::new(),
            multiplet_overrides: Vec::new(),
            manual_assignments: Vec::new(),
            f2_trace: TraceSource::Auto,
            f1_trace: TraceSource::Auto,
            volumes_2d: Vec::new(),
            volume_reference: None,
            volume_units: 1,
            carbon_types: Vec::new(),
            invert_edit_sign: false,
            edit_role: process::CarbonEditRole::Auto,
            qnmr,
        };
        doc.regroup();
        doc.repick();
        Ok(doc)
    }

    /// Acquisition time AQ (seconds) inferred from an unprocessed 1D complex FID.
    pub fn qnmr_aq_s(&self) -> Option<f64> {
        if self.raw.processed || self.raw.axes.len() != 1 {
            return None;
        }
        let ax = &self.raw.axes[0];
        (ax.points > 0 && ax.width_hz.is_finite() && ax.width_hz > 0.0)
            .then(|| ax.points as f64 / ax.width_hz)
    }

    /// Resolve a ppm coordinate to its live integrated signal/region and quality notes.
    pub fn qnmr_resolve_signal(&self, ppm: f64) -> Option<QnmrResolvedSignal> {
        if self.spectrum.axes.len() != 1 || !ppm.is_finite() {
            return None;
        }
        let tol = self.annotation_tol().max(0.01);
        let use_regions = self.custom_ranges || self.groups.is_empty();
        if use_regions {
            let idx = self
                .regions
                .iter()
                .enumerate()
                .find(|(_, (a, b, _))| {
                    let lo = a.min(*b);
                    let hi = a.max(*b);
                    (lo..=hi).contains(&ppm)
                })
                .or_else(|| {
                    self.regions
                        .iter()
                        .enumerate()
                        .filter(|(_, (a, b, _))| ((a + b) * 0.5 - ppm).abs() <= tol)
                        .min_by(|(_, (a1, b1, _)), (_, (a2, b2, _))| {
                            ((a1 + b1) * 0.5 - ppm)
                                .abs()
                                .total_cmp(&((a2 + b2) * 0.5 - ppm).abs())
                        })
                })
                .map(|(i, _)| i)?;
            let (a, b, area) = self.regions[idx];
            let lo = a.min(b);
            let hi = a.max(b);
            let mut warnings = Vec::new();
            if let Some(issue) = self.region_issue(idx) {
                warnings.push(format!("{issue} — check integral boundaries"));
            }
            return Some(QnmrResolvedSignal {
                center_ppm: 0.5 * (lo + hi),
                lo_ppm: lo,
                hi_ppm: hi,
                area,
                source_id: (true, idx),
                warnings,
            });
        }

        let idx = self
            .groups
            .iter()
            .enumerate()
            .find(|(_, g)| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&ppm))
            .or_else(|| {
                self.groups
                    .iter()
                    .enumerate()
                    .filter(|(_, g)| (g.ppm - ppm).abs() <= tol)
                    .min_by(|(_, a), (_, b)| (a.ppm - ppm).abs().total_cmp(&(b.ppm - ppm).abs()))
            })
            .map(|(i, _)| i)?;
        let g = &self.groups[idx];
        let mut warnings = Vec::new();
        if let Some(issue) = self.signal_issue(g) {
            warnings.push(format!("{issue} — check integral boundaries"));
        }
        if let Some(missing) = self.picks.omission(g.interval_ppm) {
            warnings.push(format!("Incomplete multiplet ({})", missing.note()));
        }
        if g.additional_lines > 0 {
            warnings.push(format!(
                "{} extra line(s) inside window — possible signal overlap",
                g.additional_lines
            ));
        }
        if self.picks.below_cutoff(g.interval_ppm) {
            warnings.push("Signal is below auto cutoff — noise/baseline may bias area".to_owned());
        }
        if self.satellite_for(g.ppm).is_some() {
            warnings.push("Signal flagged as possible ¹³C satellite".to_owned());
        }
        Some(QnmrResolvedSignal {
            center_ppm: g.ppm,
            lo_ppm: g.interval_ppm[0],
            hi_ppm: g.interval_ppm[1],
            area: g.area,
            source_id: (false, idx),
            warnings,
        })
    }

    /// Evaluate the active qNMR setup against live signal/region integrals.
    /// Returns `None` until both an internal standard signal and at least one analyte signal are chosen.
    pub fn qnmr_evaluate(
        &self,
    ) -> Option<Result<(renmr::qnmr::QnmrInput, renmr::qnmr::QnmrResult)>> {
        if self.spectrum.axes.len() != 1 {
            return None;
        }
        let std_ppm = self.qnmr.std_ppm?;
        if self.qnmr.analyte_signals.is_empty() {
            return None;
        }
        let parse_req_pos = |s: &str, label: &str| -> Result<f64> {
            let v: f64 = s
                .trim()
                .parse()
                .map_err(|_| format!("{label} must be a positive number."))?;
            if !v.is_finite() || v <= 0.0 {
                return Err(format!("{label} must be a positive number."));
            }
            Ok(v)
        };
        let parse_opt_pos = |s: &str, label: &str| -> Result<Option<f64>> {
            let t = s.trim();
            if t.is_empty() {
                return Ok(None);
            }
            parse_req_pos(t, label).map(Some)
        };
        let parse_opt_nonneg = |s: &str, default: f64, label: &str| -> Result<f64> {
            let t = s.trim();
            if t.is_empty() {
                return Ok(default);
            }
            let v: f64 = t
                .parse()
                .map_err(|_| format!("{label} must be zero or positive."))?;
            if !v.is_finite() || v < 0.0 {
                return Err(format!("{label} must be zero or positive."));
            }
            Ok(v)
        };

        let std_sig = match self.qnmr_resolve_signal(std_ppm) {
            Some(s) => s,
            None => {
                return Some(Err(format!(
                    "Internal standard at {std_ppm:.3} ppm no longer matches an integrated signal — re-select it."
                )));
            }
        };
        let mut integral_warnings = Vec::new();
        if !self.custom_ranges && !self.groups.is_empty() {
            integral_warnings.push(
                "Automatic Signals windows (~±8 linewidths) can truncate 2–4% of Lorentzian wings with multiplet-dependent bias — use wide, matched custom ranges in Integrals for traceable qNMR purity."
                    .to_owned(),
            );
        }
        for w in &std_sig.warnings {
            integral_warnings.push(format!("Standard ({:.3} ppm): {w}", std_sig.center_ppm));
        }

        let mut analyte_signals = Vec::with_capacity(self.qnmr.analyte_signals.len());
        let mut analyte_windows = Vec::with_capacity(self.qnmr.analyte_signals.len());
        let mut seen_sources = vec![std_sig.source_id];
        for (i, sig) in self.qnmr.analyte_signals.iter().enumerate() {
            let resolved = match self.qnmr_resolve_signal(sig.ppm) {
                Some(r) => r,
                None => {
                    return Some(Err(format!(
                        "Analyte signal #{} ({:.3} ppm) no longer matches an integrated signal — re-select or remove it.",
                        i + 1,
                        sig.ppm
                    )));
                }
            };
            if resolved.source_id == std_sig.source_id {
                return Some(Err(
                    "Internal standard and analyte point to the same integrated signal — choose separate signals."
                        .to_owned(),
                ));
            }
            if seen_sources.contains(&resolved.source_id) {
                return Some(Err(format!(
                    "Duplicate analyte signal at {:.3} ppm — remove the duplicate entry.",
                    resolved.center_ppm
                )));
            }
            seen_sources.push(resolved.source_id);
            let n = match parse_req_pos(&sig.n_text, &format!("Analyte #{} N", i + 1)) {
                Ok(v) => v,
                Err(e) => return Some(Err(e)),
            };
            for w in &resolved.warnings {
                integral_warnings.push(format!("Analyte ({:.3} ppm): {w}", resolved.center_ppm));
            }
            analyte_signals.push((resolved.area, n));
            analyte_windows.push((resolved.center_ppm, [resolved.lo_ppm, resolved.hi_ppm]));
        }

        let std_n = match parse_req_pos(&self.qnmr.std_n, "Standard N") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let std_purity_pct = match parse_req_pos(&self.qnmr.std_purity_pct, "Standard purity (%)") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let std_purity_u_pct = match parse_opt_nonneg(
            &self.qnmr.std_purity_u_pct,
            0.05,
            "Standard purity uncertainty",
        ) {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let std_mw = match parse_opt_pos(&self.qnmr.std_mw, "Standard MW") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let std_mass_mg = match parse_opt_pos(&self.qnmr.std_mass_mg, "Standard mass") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let analyte_mw = match parse_opt_pos(&self.qnmr.analyte_mw, "Analyte MW") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let sample_mass_mg = match parse_opt_pos(&self.qnmr.sample_mass_mg, "Sample mass") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let theoretical_mmol = match parse_opt_pos(&self.qnmr.theoretical_mmol, "Theoretical mmol")
        {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let balance_u_mg = match parse_opt_nonneg(&self.qnmr.balance_u_mg, 0.02, "Balance u") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let integral_rel_u_pct =
            match parse_opt_nonneg(&self.qnmr.integral_rel_u_pct, 0.5, "Integral relative u") {
                Ok(v) => v,
                Err(e) => return Some(Err(e)),
            };
        let d1_s = if self.qnmr.d1_s.trim().is_empty() {
            None
        } else {
            match parse_opt_nonneg(&self.qnmr.d1_s, 0.0, "Relaxation delay d₁") {
                Ok(v) => Some(v),
                Err(e) => return Some(Err(e)),
            }
        };
        let t1_std_s = match parse_opt_pos(&self.qnmr.t1_std_s, "Standard T₁") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };
        let t1_analyte_s = match parse_opt_pos(&self.qnmr.t1_analyte_s, "Analyte T₁") {
            Ok(v) => v,
            Err(e) => return Some(Err(e)),
        };

        let input = renmr::qnmr::QnmrInput {
            nucleus: self.spectrum.axes[0].nucleus.clone(),
            experiment: self.spectrum.experiment.clone(),
            standard_name: self.qnmr.std_name.clone(),
            standard_ppm: Some(std_sig.center_ppm),
            standard_window_ppm: Some([std_sig.lo_ppm, std_sig.hi_ppm]),
            standard_area: std_sig.area,
            standard_n: std_n,
            standard_mw: std_mw,
            standard_mass_mg: std_mass_mg,
            standard_purity_pct: std_purity_pct,
            standard_purity_u_pct: std_purity_u_pct,
            analyte_name: self.qnmr.analyte_name.clone(),
            analyte_signals,
            analyte_windows,
            analyte_mw,
            sample_mass_mg,
            balance_u_mg,
            integral_rel_u_pct,
            d1_s,
            aq_s: self.qnmr_aq_s(),
            t1_std_s,
            t1_analyte_s,
            flip_angle_deg: self.qnmr.flip_angle_deg,
            theoretical_mmol,
            integral_warnings,
        };
        Some(renmr::qnmr::evaluate(&input).map(|res| (input, res)))
    }
    // Keep all picks, including likely artifacts. Partition once per threshold
    // change so keyboard navigation, table rows and ring membership agree.
    pub(crate) fn repick(&mut self) {
        self.cross = process::peaks_2d(&self.spectrum, f64::from(self.pick_percent) / 100.)
            .into_iter()
            .take(500)
            .collect();
        self.secondary_start = self.cross.len();
        if !self.hsqc() {
            return;
        }
        let mut origin_seen = false;
        let mut secondary = Vec::new();
        let mut main = Vec::new();
        for &c in &self.cross {
            let origin = self.spectrum.solvent.eq_ignore_ascii_case("CDCl3")
                && c.x_ppm.abs() < 0.05
                && c.y_ppm.abs() < 0.5;
            if self.stronger_neighbor(c.x_ppm, c.y_ppm).is_some() || (origin && origin_seen) {
                secondary.push(c);
            } else {
                main.push(c);
            }
            origin_seen |= origin;
        }
        self.secondary_start = main.len();
        main.extend(secondary);
        self.cross = main;
    }
    pub fn label(&self) -> String {
        self.spectrum
            .axes
            .iter()
            .map(|a| {
                a.nucleus
                    .replace("13C", "¹³C")
                    .replace("1H", "¹H")
                    .replace("15N", "¹⁵N")
                    .replace("19F", "¹⁹F")
            })
            .collect::<Vec<_>>()
            .join(" / ")
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FragmentStatus {
    Tentative,
    Ambiguous,
}

/// Keep the measured area at calibration through later boundary edits.
/// A user can adjust an edge several times before applying it to Signals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum AreaBasis {
    Ratio,
    Manual(f64),
    Example(f64),
    Model(f64),
}

impl AreaBasis {
    fn anchor(self) -> Option<f64> {
        match self {
            Self::Ratio => None,
            Self::Manual(a) | Self::Example(a) | Self::Model(a) => Some(a),
        }
    }
}

/// Keep sub-percent impurities distinct from a measured zero in compact tables.
pub(crate) fn area_number(value: f64, places: usize) -> String {
    if value != 0. && value.abs() < 0.01 {
        format!("{value:.2e}")
    } else if value != 0. && value.abs() < 0.1 {
        // A 1.25% flank would otherwise read as 0.01 in the same panel.
        format!("{value:.4}")
    } else {
        format!("{value:.places$}")
    }
}

pub(crate) struct AreaReading {
    pub value: Option<f64>,
    pub model_h: Option<usize>,
    pub discrepancy: bool,
    pub expected_ratio: Option<f64>,
    pub combined: bool,
    pub origin: &'static str,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct CarbonTypingInfo {
    pub kind: process::CarbonType,
    pub manual: bool,
    pub evidence: Vec<String>,
    pub caution: Option<String>,
}

#[derive(Clone, Debug)]
pub struct Analysis {
    pub fragment: Option<FragmentStatus>,
    pub local_error: Option<f64>,
    pub prediction: structure::Prediction,
    pub fit: spin::Fit,
    pub initial: spin::System,
    pub lines: Vec<spin::Line>,
    pub checks: Result<case::Candidate>,
}
impl Analysis {
    pub fn coupling_locked(&self, i: usize) -> bool {
        // Local refinement also holds unedited zero starts at zero for that run.
        self.initial.couplings[i].sigma_hz == 0.
    }

    pub fn has_locks(&self) -> bool {
        self.fit.system.spins.iter().any(|s| s.pinned)
            || self.initial.couplings.iter().any(|j| j.sigma_hz == 0.)
    }

    pub fn can_replay(&self) -> bool {
        // Replaying the original starts must not restore a pin released in Assignments.
        !self.has_locks() && !self.initial.spins.iter().any(|s| s.pinned)
    }

    pub fn local_title(&self) -> &'static str {
        if self.fit.poor_match {
            "Poor local match"
        } else {
            match self.fragment {
                Some(FragmentStatus::Ambiguous) => "Ambiguous fragment",
                Some(FragmentStatus::Tentative) => "Tentative fragment",
                None => "Local fit only",
            }
        }
    }
    fn from_fragment(found: spin::FragmentFit, mhz: f64) -> Result<Self> {
        let mut prediction = found.start;
        let initial = prediction.system;
        prediction.system = spin::local_prior(&initial);
        let note = if let Some(alt) = &found.alternative {
            let labels = alt
                .shifts_ppm
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    format!(
                        "C{}{} {p:.3}",
                        prediction.atom_ids[i][0],
                        crate::simulation::spin_suffix(&prediction, i)
                    )
                })
                .collect::<Vec<_>>()
                .join(" · ");
            format!(
                "Another assignment fits similarly ({:.1}% in its windows before satellites). {labels} ppm. Check correlations. J signs assumed.",
                alt.window_error * 100.
            )
        } else {
            "Tentative fragment. Starts came from the trace. Coupling signs are assumed.".to_owned()
        };
        Ok(Self {
            fragment: Some(if found.alternative.is_some() {
                FragmentStatus::Ambiguous
            } else {
                FragmentStatus::Tentative
            }),
            local_error: Some(found.window_error),
            lines: spin::lines(&found.fit.system, mhz)?,
            fit: found.fit,
            initial,
            prediction,
            checks: Err(note),
        })
    }

    pub fn unresolved_protons(&self) -> bool {
        self.checks.as_ref().is_ok_and(|candidate| {
            candidate
                .evidence
                .iter()
                .any(|e| e.experiment == case::Experiment::Proton && !e.missing.is_empty())
        })
    }

    pub fn pooled_overlap(&self) -> bool {
        matches!(self.fit.methylene, Some(spin::MethyleneReview::Unresolved))
    }
    pub(crate) fn geometry_review(
        &self,
        molecule: &structure::Molecule,
        axis: &renmr::Axis,
    ) -> Vec<structure::KarplusCheck> {
        let mut checks = molecule.karplus_review(&self.prediction, &self.fit, axis);
        let bin = axis.width_hz / axis.points as f64;
        for (k, check) in checks.iter_mut().enumerate().filter(|(_, c)| c.review) {
            let [lo, hi] = self.fit.coupling_bounds_hz[k];
            let [i, j] = check.sites;
            let width = self.fit.width_hz(i).max(self.fit.width_hz(j));
            let value = check.fitted_hz;
            let reason = if hi - lo < 2. * width || value <= lo + bin || value >= hi - bin {
                "J is constrained. Try a wider fit before comparing geometry."
            } else if self.conflict() || self.local_error.is_some_and(|v| v > 0.35) {
                "Check the assignment and residuals before comparing geometry."
            } else if self.fit.system.couplings.len() > 1
                && matches!(self.fragment, Some(FragmentStatus::Ambiguous))
            {
                "Competing placements. Check which pair gives this coupling."
            } else {
                continue;
            };
            check.review = false;
            check.note = reason.into();
        }
        checks
    }

    pub fn conflict(&self) -> bool {
        self.fit.poor_match || self.checks.as_ref().is_ok_and(|c| c.poor_match)
    }
}
impl Document {
    pub(crate) fn annotation_tol(&self) -> f64 {
        self.spectrum
            .axes
            .first()
            .map_or(1e-4, |a| (a.step_ppm() * 2.0).max(1e-4))
    }
    pub(crate) fn indirect_annotation_tol(&self) -> f64 {
        self.spectrum
            .axes
            .get(1)
            .map_or(1e-3, |a| (a.step_ppm() * 2.0).max(1e-3))
    }
    /// Signals and manual assignments share the measured window, including
    /// lines far from the center of an unresolved multiplet.
    pub(crate) fn measured_group(&self, ppm: f64) -> Option<&spin::Multiplet> {
        self.groups
            .iter()
            .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&ppm))
    }
    pub(crate) fn manual_anchor_1d(&self, ppm: f64) -> f64 {
        self.measured_group(ppm).map_or(ppm, |g| g.ppm)
    }
    /// Resolves `ppm` (and `indirect_ppm` for 2D) to an actual observed signal
    /// group, picked peak, or 2D cross-peak. Returns `None` for unobserved
    /// predicted shifts or arbitrary integral midpoints.
    pub(crate) fn resolvable_manual_target(
        &self,
        ppm: f64,
        indirect_ppm: Option<f64>,
    ) -> Option<(f64, Option<f64>)> {
        let tol = self.annotation_tol();
        if self.spectrum.axes.len() == 2 {
            let y = indirect_ppm?;
            let y_tol = self.indirect_annotation_tol();
            let c = self
                .cross
                .iter()
                .filter(|c| (c.x_ppm - ppm).abs() <= tol && (c.y_ppm - y).abs() <= y_tol)
                .min_by(|a, b| {
                    (a.x_ppm - ppm)
                        .hypot((a.y_ppm - y) * 0.1)
                        .total_cmp(&(b.x_ppm - ppm).hypot((b.y_ppm - y) * 0.1))
                })?;
            Some((c.x_ppm, Some(c.y_ppm)))
        } else {
            if let Some(g) = self.measured_group(ppm) {
                return Some((g.ppm, None));
            }
            let p = self
                .peaks
                .iter()
                .copied()
                .filter(|&p| (p - ppm).abs() <= tol)
                .min_by(|a, b| (a - ppm).abs().total_cmp(&(b - ppm).abs()))?;
            Some((p, None))
        }
    }
    /// Validates whether `atom_id` is chemically compatible with this experiment's
    /// observed nucleus (or HSQC heteronucleus + attached proton).
    pub(crate) fn validate_manual_atom(
        &self,
        m: &structure::Molecule,
        atom_id: u64,
    ) -> std::result::Result<(), String> {
        let atom = m
            .atoms
            .iter()
            .find(|a| a.id == atom_id)
            .ok_or_else(|| format!("Atom #{atom_id} is not in the current structure."))?;
        let name = format!("{}{}", atom.element, atom.id);
        let total_h = m.total_hydrogens(atom_id);
        if self.spectrum.axes.len() == 1 {
            match self.spectrum.axes[0].nucleus.as_str() {
                "1H" if total_h == 0 && !(atom.element == "H" && atom.isotope <= 1) => {
                    return Err(format!(
                        "{name} has no attached ¹H · click a proton-bearing atom."
                    ));
                }
                "13C" if atom.element != "C" => {
                    return Err(format!("{name} is not a carbon · click a ¹³C atom."));
                }
                "31P" if atom.element != "P" => {
                    return Err(format!("{name} is not phosphorus · click a ³¹P atom."));
                }
                "19F" if atom.element != "F" => {
                    return Err(format!("{name} is not fluorine · click a ¹⁹F atom."));
                }
                "15N" if atom.element != "N" => {
                    return Err(format!("{name} is not nitrogen · click a ¹⁵N atom."));
                }
                _ => {}
            }
        } else if self.hsqc() {
            let f1 = self.spectrum.axes[1].nucleus.as_str();
            let expected = match f1 {
                "13C" => Some(("C", "proton-bearing carbon")),
                "15N" => Some(("N", "proton-bearing nitrogen")),
                _ => None,
            };
            if let Some((el, desc)) = expected
                && (atom.element != el || total_h == 0)
            {
                return Err(format!(
                    "{name} is not a {desc} · click an X–H atom for this HSQC cross-peak."
                ));
            }
        }
        Ok(())
    }
    pub fn manual_assignments_at(&self, ppm: f64, indirect_ppm: Option<f64>) -> Vec<u64> {
        let tol = self.annotation_tol();
        let mut ids = Vec::new();
        if let Some(y) = indirect_ppm {
            let y_tol = self.indirect_annotation_tol();
            for m in &self.manual_assignments {
                if let Some(my) = m.indirect_ppm
                    && (m.ppm - ppm).abs() <= tol
                    && (my - y).abs() <= y_tol
                    && !ids.contains(&m.atom_id)
                {
                    ids.push(m.atom_id);
                }
            }
        } else {
            let anchor = self.manual_anchor_1d(ppm);
            for m in &self.manual_assignments {
                if m.indirect_ppm.is_none()
                    && ((m.ppm - ppm).abs() <= tol || (m.ppm - anchor).abs() <= tol)
                    && !ids.contains(&m.atom_id)
                {
                    ids.push(m.atom_id);
                }
            }
        }
        ids
    }
    pub fn manual_assignments_for_atom(&self, atom_id: u64) -> Vec<&ManualAssignment> {
        let mut out: Vec<&ManualAssignment> = self
            .manual_assignments
            .iter()
            .filter(|m| m.atom_id == atom_id)
            .collect();
        out.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
        out
    }
    /// Compare the recorded label to the last completed fit. A pin guarantees
    /// a coordinate, but does not establish that the lines have signal there.
    pub(crate) fn manual_fit_check(&self, entry: &ManualAssignment) -> Option<ManualFitCheck> {
        let a = self.analysis.as_ref()?;
        if !self.proton_absorption() || entry.indirect_ppm.is_some() {
            return None;
        }
        let mut sites = a
            .prediction
            .atom_ids
            .iter()
            .enumerate()
            .filter_map(|(i, ids)| ids.contains(&entry.atom_id).then_some(i));
        let caution = |text: &str| {
            Some(ManualFitCheck {
                text: text.into(),
                review: true,
            })
        };
        let Some(first) = sites.next() else {
            return caution("Outside fitted model");
        };
        let site = if let Some(second) = sites.next() {
            // Two hydrogens can change order during refinement. Follow the
            // assigned start, never the closest final line or a guessed label.
            let started_here =
                |i: usize| (a.initial.spins[i].ppm - entry.ppm).abs() <= self.annotation_tol();
            match (started_here(first), started_here(second)) {
                (true, false) => first,
                (false, true) => second,
                _ => return caution("Check both split sites"),
            }
        } else {
            if self.manual_assignments.iter().any(|other| {
                other.atom_id == entry.atom_id
                    && (other.ppm - entry.ppm).abs() > self.annotation_tol()
            }) {
                return caution("Two labels, one fitted site");
            }
            first
        };
        let ppm = a.fit.system.spins[site].ppm;
        let delta_hz = (ppm - entry.ppm) * self.spectrum.axes[0].frequency_mhz;
        let moved = delta_hz.abs() > a.fit.width_hz(site).max(2.);
        let weak = a.fit.support[site] < 0.4;
        let mut text = format!("{ppm:.4}");
        if a.initial.spins[site].pinned {
            text.push_str(" fixed");
        }
        if moved || !a.initial.spins[site].pinned {
            text.push_str(&format!(" · {delta_hz:+.1} Hz"));
        }
        if weak {
            text.push_str(" · Low support");
        }
        Some(ManualFitCheck {
            text,
            review: moved || weak,
        })
    }
    /// Returns `Some("a")` or `Some("b")` when `atom_id` is a `CH₂` carbon with
    /// two distinct manually assigned 1D ¹H shifts (higher δ = `a`, lower δ = `b`).
    pub fn manual_diastereotopic_label(
        &self,
        atom_id: u64,
        ppm: f64,
        molecule: Option<&structure::Molecule>,
    ) -> Option<&'static str> {
        if self.spectrum.axes.len() != 1 || self.spectrum.axes[0].nucleus != "1H" {
            return None;
        }
        let m = molecule?;
        if !m.is_ch2(atom_id) {
            return None;
        }
        let entries = self.manual_assignments_for_atom(atom_id);
        let one_d: Vec<f64> = entries
            .into_iter()
            .filter(|e| e.indirect_ppm.is_none())
            .map(|e| e.ppm)
            .collect();
        if one_d.len() != 2 {
            return None;
        }
        let tol = self.annotation_tol();
        let anchor = self.manual_anchor_1d(ppm);
        if (one_d[0] - ppm).abs() <= tol || (one_d[0] - anchor).abs() <= tol {
            Some("a")
        } else if (one_d[1] - ppm).abs() <= tol || (one_d[1] - anchor).abs() <= tol {
            Some("b")
        } else {
            None
        }
    }
    pub fn format_manual_atoms(
        &self,
        ppm: f64,
        indirect_ppm: Option<f64>,
        molecule: Option<&structure::Molecule>,
    ) -> Option<String> {
        let ids = self.manual_assignments_at(ppm, indirect_ppm);
        if ids.is_empty() {
            return None;
        }
        let parts: Vec<String> = ids
            .into_iter()
            .map(|id| {
                let base = molecule
                    .and_then(|m| m.atoms.iter().find(|a| a.id == id))
                    .map_or_else(|| format!("#{id}"), |a| format!("{}{id}", a.element));
                match self.manual_diastereotopic_label(id, ppm, molecule) {
                    Some(ab) => format!("{base} ({ab})"),
                    None => base,
                }
            })
            .collect();
        Some(parts.join(", "))
    }
    pub fn signal_tag(&self, ppm: f64) -> Option<SignalTag> {
        let tol = self.annotation_tol();
        if let Some((_, tag)) = self
            .signal_tags
            .iter()
            .filter(|(p, _)| (*p - ppm).abs() <= tol)
            .min_by(|a, b| (a.0 - ppm).abs().total_cmp(&(b.0 - ppm).abs()))
        {
            return Some(*tag);
        }
        // Match any peak or shift inside a tagged multiplet group's full integration window.
        let g = self
            .groups
            .iter()
            .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&ppm))?;
        self.signal_tags
            .iter()
            .find(|(p, _)| (*p - g.ppm).abs() <= tol)
            .map(|(_, tag)| *tag)
    }
    pub fn multiplet_override(&self, ppm: f64) -> Option<&MultipletOverride> {
        let tol = self.annotation_tol();
        self.multiplet_overrides
            .iter()
            .filter(|o| (o.ppm - ppm).abs() <= tol)
            .min_by(|a, b| (a.ppm - ppm).abs().total_cmp(&(b.ppm - ppm).abs()))
    }
    /// Effective carbon-editing role of this experiment (manual role if compatible, else inferred).
    pub fn effective_edit_kind(&self) -> Option<process::CarbonEditKind> {
        let dim = self.spectrum.axes.len();
        if dim == 1 {
            let is_13c = self.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C");
            if !is_13c {
                return None;
            }
            return match self.edit_role {
                process::CarbonEditRole::Standard => None,
                process::CarbonEditRole::Auto => {
                    process::CarbonEditKind::classify_1d(&self.spectrum.experiment, &self.name)
                }
                role => role
                    .as_kind()
                    .filter(|k| process::CarbonEditKind::ALL_1D.contains(k)),
            };
        }
        if dim == 2 {
            let f2 = self.spectrum.axes[0].nucleus.trim_start_matches('^');
            let f1 = self.spectrum.axes[1].nucleus.trim_start_matches('^');
            if !(f2.eq_ignore_ascii_case("1H") && f1.eq_ignore_ascii_case("13C")) {
                return None;
            }
            // Use raw.processed || settings.signed_2d (never spectrum.processed, which is always true).
            let signed = self.raw.processed || self.settings.signed_2d;
            return match self.edit_role {
                process::CarbonEditRole::Standard => None,
                process::CarbonEditRole::Auto => {
                    process::CarbonEditKind::classify_2d(&self.spectrum, &self.name, signed)
                }
                process::CarbonEditRole::EditedHsqc if signed => {
                    Some(process::CarbonEditKind::EditedHsqc)
                }
                process::CarbonEditRole::EditedHsqc | process::CarbonEditRole::Hsqc => {
                    Some(process::CarbonEditKind::Hsqc)
                }
                _ => None,
            };
        }
        None
    }
    /// Build a `CarbonEditSource` from this document if it plays an editing role and has picks.
    pub fn carbon_edit_source(&self) -> Option<process::CarbonEditSource> {
        let kind = self.effective_edit_kind()?;
        if self.spectrum.axes.len() == 1 {
            // For signed 1D roles (DEPT-135, DEPTQ-135, APT), if standard picking only kept
            // positive lines (e.g. empty pulse-program metadata or manual role override),
            // run signed peak detection directly so negative CH2/C peaks are never missed.
            if kind.is_signed_edited() && !process::phase_sensitive(&self.spectrum) {
                let det = process::detect_signed_peaks(&self.spectrum);
                if det.peaks.is_empty() {
                    return None;
                }
                let ppms: Vec<f64> = det.peaks.iter().map(|p| p.ppm).collect();
                return process::CarbonEditSource::from_1d(
                    self.name.clone(),
                    kind,
                    &self.spectrum,
                    &ppms,
                    self.invert_edit_sign,
                    det.threshold,
                    false,
                );
            }
            if self.peaks.is_empty() {
                return None;
            }
            let absence_unreliable =
                self.picks.total > 500 || self.picks.missing_notice().is_some();
            process::CarbonEditSource::from_1d(
                self.name.clone(),
                kind,
                &self.spectrum,
                &self.peaks,
                self.invert_edit_sign,
                self.picks.threshold,
                absence_unreliable,
            )
        } else if self.spectrum.axes.len() == 2 {
            let split = self.secondary_start.min(self.cross.len());
            let primary = &self.cross[..split];
            let secondary = &self.cross[split..];
            if primary.is_empty() {
                return None;
            }
            let capped = self.cross.len() >= 500;
            process::CarbonEditSource::from_2d(
                self.name.clone(),
                kind,
                &self.spectrum,
                (primary, secondary),
                self.invert_edit_sign,
                self.pick_percent,
                capped,
            )
        } else {
            None
        }
    }
    /// User-confirmed carbon multiplicity override at `ppm`, if any.
    pub fn manual_carbon_type(&self, ppm: f64) -> Option<process::CarbonType> {
        let tol = self.annotation_tol();
        self.carbon_types
            .iter()
            .filter(|(p, _)| (*p - ppm).abs() <= tol)
            .min_by(|a, b| (a.0 - ppm).abs().total_cmp(&(b.0 - ppm).abs()))
            .map(|(_, ty)| *ty)
    }
    pub fn display_multiplet_code<'a>(&'a self, g: &'a spin::Multiplet) -> &'a str {
        self.multiplet_override(g.ppm)
            .and_then(|o| o.label.as_deref())
            .unwrap_or(&g.label)
    }
    pub fn display_j_values(&self, g: &spin::Multiplet) -> Vec<f64> {
        if let Some(o) = self.multiplet_override(g.ppm) {
            if !o.j_hz.is_empty() {
                return o.j_hz.clone();
            }
            // If the user overrode the multiplicity label without setting manual J,
            // do not contradict the new label with an automatic J from the old pattern.
            if o.label.is_some() {
                return Vec::new();
            }
        }
        g.j_hz.into_iter().collect()
    }
    pub fn display_j_text(&self, g: &spin::Multiplet, decimals: usize) -> Option<String> {
        let vals = self.display_j_values(g);
        (!vals.is_empty()).then(|| {
            vals.into_iter()
                .map(|j| format!("{j:.decimals$}"))
                .collect::<Vec<_>>()
                .join(", ")
        })
    }

    /// Reference scaling factor that converts raw 2D volumes to relative units.
    pub fn volume_scale(&self) -> Option<f64> {
        let idx = self
            .volume_reference
            .filter(|&i| i < self.volumes_2d.len() && self.volumes_2d[i].volume.abs() > 0.)
            .or_else(|| {
                self.volumes_2d
                    .iter()
                    .enumerate()
                    .filter(|(_, b)| b.volume.abs() > 0.)
                    .max_by(|a, b| a.1.volume.abs().total_cmp(&b.1.volume.abs()))
                    .map(|(i, _)| i)
            })?;
        let base = self.volumes_2d[idx].volume.abs();
        (base > 0.).then_some(self.volume_units.max(1) as f64 / base)
    }

    pub fn add_volume_2d(&mut self, x_ppm: [f64; 2], y_ppm: [f64; 2]) -> Option<usize> {
        if self.spectrum.axes.len() != 2 || self.volumes_2d.len() >= MAX_VOLUMES_2D {
            return None;
        }
        let x = [x_ppm[0].max(x_ppm[1]), x_ppm[0].min(x_ppm[1])];
        let y = [y_ppm[0].max(y_ppm[1]), y_ppm[0].min(y_ppm[1])];
        let res = process::integrate_2d(&self.spectrum, x, y)?;
        self.volumes_2d.push(VolumeBox2D {
            x_ppm: x,
            y_ppm: y,
            volume: res.volume,
            border_sensitive: res.border_sensitive,
            mixed_sign: res.mixed_sign,
        });
        let idx = self.volumes_2d.len() - 1;
        if self.volume_reference.is_none() && res.volume.abs() > 0. {
            self.volume_reference = Some(idx);
        }
        Some(idx)
    }

    pub fn remove_volume_2d(&mut self, index: usize) -> bool {
        if index >= self.volumes_2d.len() {
            return false;
        }
        self.volumes_2d.remove(index);
        self.volume_reference = match self.volume_reference {
            Some(r) if r == index => None,
            Some(r) if r > index => Some(r - 1),
            other => other,
        };
        true
    }

    /// Compute non-overlapping candidate volume boxes around primary picked 2D cross-peaks
    /// without mutating `self` (so callers can checkpoint only when boxes will be added).
    pub fn plan_auto_volumes_2d(&self) -> Vec<([f64; 2], [f64; 2])> {
        if self.spectrum.axes.len() != 2 || self.volumes_2d.len() >= MAX_VOLUMES_2D {
            return Vec::new();
        }
        let primary = &self.cross[..self.secondary_start.min(self.cross.len())];
        if primary.is_empty() {
            return Vec::new();
        }
        let default_hx = if self.spectrum.axes[0].nucleus == "1H" {
            (self.spectrum.axes[0].step_ppm() * 3.0).max(0.12)
        } else {
            (self.spectrum.axes[0].step_ppm() * 6.0).max(0.4)
        };
        let default_hy = if self.spectrum.axes[1].nucleus == "1H" {
            (self.spectrum.axes[1].step_ppm() * 3.0).max(0.12)
        } else {
            (self.spectrum.axes[1].step_ppm() * 6.0).max(1.5)
        };
        let min_hx = self.spectrum.axes[0].step_ppm();
        let min_hy = self.spectrum.axes[1].step_ppm();

        let active_peaks: Vec<_> = primary
            .iter()
            .filter(|p| !self.volumes_2d.iter().any(|b| b.contains(p.x_ppm, p.y_ppm)))
            .collect();
        if active_peaks.is_empty() {
            return Vec::new();
        }

        let mut half = vec![(default_hx, default_hy); active_peaks.len()];
        // Symmetrically split every potentially overlapping peak pair along one shared axis.
        for i in 0..active_peaks.len() {
            for j in (i + 1)..active_peaks.len() {
                let dx = (active_peaks[i].x_ppm - active_peaks[j].x_ppm).abs();
                let dy = (active_peaks[i].y_ppm - active_peaks[j].y_ppm).abs();
                let sum_x = half[i].0 + half[j].0;
                let sum_y = half[i].1 + half[j].1;
                if dx < sum_x && dy < sum_y {
                    if dx / default_hx.max(1e-9) >= dy / default_hy.max(1e-9) {
                        let limit = (dx * 0.48).max(0.0);
                        half[i].0 = half[i].0.min(limit);
                        half[j].0 = half[j].0.min(limit);
                    } else {
                        let limit = (dy * 0.48).max(0.0);
                        half[i].1 = half[i].1.min(limit);
                        half[j].1 = half[j].1.min(limit);
                    }
                }
            }
        }
        // Shrink against existing user boxes as well.
        for (i, peak) in active_peaks.iter().enumerate() {
            for existing in &self.volumes_2d {
                let (ex_lo, ex_hi) = (
                    existing.x_ppm[0].min(existing.x_ppm[1]),
                    existing.x_ppm[0].max(existing.x_ppm[1]),
                );
                let (ey_lo, ey_hi) = (
                    existing.y_ppm[0].min(existing.y_ppm[1]),
                    existing.y_ppm[0].max(existing.y_ppm[1]),
                );
                let gx = if peak.x_ppm < ex_lo {
                    ex_lo - peak.x_ppm
                } else if peak.x_ppm > ex_hi {
                    peak.x_ppm - ex_hi
                } else {
                    0.0
                };
                let gy = if peak.y_ppm < ey_lo {
                    ey_lo - peak.y_ppm
                } else if peak.y_ppm > ey_hi {
                    peak.y_ppm - ey_hi
                } else {
                    0.0
                };
                if gx < half[i].0 && gy < half[i].1 {
                    if gx / default_hx.max(1e-9) >= gy / default_hy.max(1e-9) {
                        half[i].0 = half[i].0.min(gx * 0.96);
                    } else {
                        half[i].1 = half[i].1.min(gy * 0.96);
                    }
                }
            }
        }

        let remaining_cap = MAX_VOLUMES_2D.saturating_sub(self.volumes_2d.len());
        let mut planned: Vec<([f64; 2], [f64; 2])> = Vec::new();
        for (peak, &(hx, hy)) in active_peaks.iter().zip(&half) {
            if planned.len() >= remaining_cap {
                break;
            }
            if hx < min_hx || hy < min_hy {
                continue;
            }
            let x = [peak.x_ppm + hx, peak.x_ppm - hx];
            let y = [peak.y_ppm + hy, peak.y_ppm - hy];
            if self.volumes_2d.iter().any(|b| b.overlaps(x, y))
                || planned
                    .iter()
                    .any(|&(px, py)| px[1] < x[0] && x[1] < px[0] && py[1] < y[0] && y[1] < py[0])
            {
                continue;
            }
            if process::integrate_2d(&self.spectrum, x, y).is_some() {
                planned.push((x, y));
            }
        }
        planned
    }

    pub fn auto_volumes_2d(&mut self) -> usize {
        let planned = self.plan_auto_volumes_2d();
        let mut added = 0;
        for (x, y) in planned {
            if self.add_volume_2d(x, y).is_some() {
                added += 1;
            }
        }
        added
    }

    /// Re-integrate all 2D volume boxes after reprocessing/referencing; returns how many
    /// boxes fell outside the updated plane and were dropped.
    pub fn recompute_volumes_2d(&mut self, x_offset: f64, y_offset: f64) -> usize {
        if self.spectrum.axes.len() != 2 {
            let dropped = self.volumes_2d.len();
            self.volumes_2d.clear();
            self.volume_reference = None;
            return dropped;
        }
        let prior = self.volumes_2d.len();
        let mut kept = Vec::with_capacity(prior);
        let mut next_ref = None;
        for (idx, mut box2d) in std::mem::take(&mut self.volumes_2d).into_iter().enumerate() {
            box2d.x_ppm = [box2d.x_ppm[0] + x_offset, box2d.x_ppm[1] + x_offset];
            box2d.y_ppm = [box2d.y_ppm[0] + y_offset, box2d.y_ppm[1] + y_offset];
            if let Some(res) = process::integrate_2d(&self.spectrum, box2d.x_ppm, box2d.y_ppm) {
                box2d.volume = res.volume;
                box2d.border_sensitive = res.border_sensitive;
                box2d.mixed_sign = res.mixed_sign;
                if self.volume_reference == Some(idx) {
                    next_ref = Some(kept.len());
                }
                kept.push(box2d);
            }
        }
        let dropped = prior.saturating_sub(kept.len());
        self.volumes_2d = kept;
        self.volume_reference = next_ref;
        dropped
    }
    pub fn tagged_intervals(&self) -> Vec<([f64; 2], &'static str)> {
        let tol = self.annotation_tol();
        self.signal_tags
            .iter()
            .map(|&(p, tag)| {
                let interval = self
                    .groups
                    .iter()
                    .find(|g| (g.ppm - p).abs() <= tol)
                    .map_or([p - tol, p + tol], |g| g.interval_ppm);
                (interval, tag.label())
            })
            .collect()
    }
    pub fn origin(&self, ppm: f64) -> &'static str {
        if let Some(tag) = self.signal_tag(ppm) {
            return tag.label();
        }
        if self
            .carbon_solvent()
            .is_some_and(|c| (ppm - c).abs() * self.spectrum.axes[0].frequency_mhz < 37.)
        {
            "Possible CDCl₃"
        } else {
            origin(&self.spectrum, ppm)
        }
    }
    /// L2 residual in a 40 Hz window. Overlap and other compounds contribute too.
    pub fn local_error(&self, ppm: f64) -> Option<f64> {
        let fit = &self.analysis.as_ref()?.fit;
        let a = &self.spectrum.axes[0];
        let index = |p: f64| (((a.ppm(0) - p) / a.step_ppm()).round() as usize).min(a.points);
        let radius = 20. / a.frequency_mhz;
        let range = index(ppm + radius)..index(ppm - radius);
        let power = self.spectrum.data[range.clone()]
            .iter()
            .map(|x| x.re * x.re)
            .sum::<f64>();
        (power > 0.)
            .then(|| (fit.residual[range].iter().map(|x| x * x).sum::<f64>() / power).sqrt())
    }
    /// A relative error against a noise-only window can be arbitrarily large.
    pub(crate) fn site_residual(&self, fit: &spin::Fit, site: usize) -> String {
        if fit.support[site] < 0.4 {
            return "Low support".into();
        }
        self.local_error(fit.system.spins[site].ppm)
            .map_or_else(|| "—".into(), |e| format!("{:.1}%", 100. * e))
    }

    /// Explain the evidence that limits this magnitude. The accepted fit
    /// stays unchanged, including signs chosen by its starting topology.
    pub(crate) fn coupling_caution(&self, index: usize) -> Option<&'static str> {
        use spin::{MethyleneReview::*, RelativeSigns};
        let a = self.analysis.as_ref()?;
        if a.fit.clustered {
            return Some("cluster approximation");
        }
        let edge = &a.fit.system.couplings[index];
        if a.fit
            .group_widths
            .as_ref()
            .is_some_and(|w| w.limited[edge.a] || w.limited[edge.b])
        {
            return Some("width limit");
        }
        let note = match a.fit.methylene {
            Some(Split {
                relative_signs: RelativeSigns::Sensitive,
                ..
            }) => {
                if a.fit.methylene_alternative.is_some_and(|trial| {
                    (edge.hz.abs() - trial.magnitude_hz[index]).abs()
                        < 0.25 * a.fit.system.linewidth_hz
                }) {
                    "sign trial"
                } else {
                    "sign-sensitive"
                }
            }
            Some(Split {
                sensitive_to_singlet: true,
                ..
            }) => "unstable split",
            Some(Split {
                local_residual: true,
                ..
            }) => "possible overlap",
            Some(Split {
                relative_signs: RelativeSigns::PoorProfiles,
                ..
            }) => "poor profiles",
            Some(Split {
                diagnostic_dispersion_deg: Some(_),
                ..
            }) => "check phase",
            Some(Split {
                relative_signs: RelativeSigns::Skipped,
                ..
            }) => "signs unchecked",
            Some(Unresolved) => "pooled CH₂",
            _ if a.conflict() => "poor fit",
            _ if [edge.a, edge.b].iter().any(|&i| {
                self.local_error(a.fit.system.spins[i].ppm)
                    .is_some_and(|e| e > 0.2)
            }) =>
            {
                "local residual >20%"
            }
            _ => return None,
        };
        Some(note)
    }

    pub fn applied_phase(&self) -> [f64; 2] {
        let [p0, p1] = self.estimated_phase.unwrap_or_default();
        [p0 + self.settings.phase0, p1 + self.settings.phase1]
    }
    pub fn acquisition_levels(&self) -> String {
        format!(
            "{} scans · gain {}",
            self.raw
                .scans
                .map_or_else(|| "Unknown".into(), |s| s.to_string()),
            self.raw
                .receiver_gain
                .map_or_else(|| "unknown".into(), |g| g.to_string())
        )
    }
    fn carbon_intensity(&self, ppm: f64) -> f64 {
        let axis = &self.spectrum.axes[0];
        let index = ((axis.ppm(0) - ppm) / axis.step_ppm()).round() as usize;
        self.spectrum.data[index.min(axis.points - 1)].re
    }
    pub fn carbon_height(&self, ppm: f64) -> f64 {
        let max = self
            .peaks
            .iter()
            .map(|&p| self.carbon_intensity(p).abs())
            .fold(f64::MIN_POSITIVE, f64::max);
        100. * self.carbon_intensity(ppm) / max
    }
    pub fn carbon_solvent(&self) -> Option<f64> {
        carbon_solvent(&self.spectrum, &self.peaks)
    }
    /// Compare like regions. A split pair can straddle the measured center
    /// without either fitted shift coinciding with a picked transition.
    pub fn model_h(&self, group: &spin::Multiplet) -> Option<usize> {
        self.window_counts(group).map(|(h, _)| h)
    }

    fn window_counts(&self, group: &spin::Multiplet) -> Option<(usize, usize)> {
        let fit = &self.analysis.as_ref()?.fit;
        let [lo, hi] = group.interval_ppm;
        let mut count = 0;
        let mut sites = 0;
        for (site, support) in fit.system.spins.iter().zip(&fit.support) {
            if (lo..=hi).contains(&site.ppm) {
                // A partial model count in an unresolved region is misleading.
                if *support < 0.4 {
                    return None;
                }
                count += site.nuclei();
                sites += 1;
            }
        }
        (count > 0).then_some((count, sites))
    }
    fn reset_area(&mut self) {
        self.area_units = 1;
        self.area_basis = AreaBasis::Ratio;
        self.area_reference = None;
    }
    pub fn area_calibrated(&self) -> bool {
        self.area_basis != AreaBasis::Ratio
    }

    /// Model counts belong to the fit that suggested them. Preserve the
    /// reference location, edited boundaries and independent manual counts.
    fn replace_analysis(&mut self, next: Option<Arc<Analysis>>) -> bool {
        self.isolated = None;
        if next.is_some() {
            self.provisional = None;
        }
        self.analysis = next;
        let signals = matches!(self.area_basis, AreaBasis::Model(_));
        let regions = matches!(self.integral_basis, AreaBasis::Model(_));
        if signals {
            self.area_units = 1;
            self.area_basis = AreaBasis::Ratio;
        }
        if regions {
            self.integral_units = None;
            self.integral_basis = AreaBasis::Ratio;
        }
        signals || regions && self.custom_ranges
    }

    // A model can suggest the count of one isolated, well reproduced signal.
    // Never infer a calibration from a partial fragment or pooled sites.
    pub(crate) fn suggested_count(&self) -> std::result::Result<usize, &'static str> {
        let a = self.analysis.as_ref().ok_or("Fit a structure first")?;
        if a.fit.clustered {
            return Err("Approximate fit · verify H counts independently");
        }
        if self.area_calibrated() {
            return Err("H count already set");
        }
        let g = self.area_group().ok_or("Choose a reference first")?;
        if self.signal_issue(g).is_some()
            || self.picks.omission(g.interval_ppm).is_some()
            || g.additional_lines > 0
            || self.picks.below_cutoff(g.interval_ppm)
            || g.label == "m"
            || self.origin(g.ppm) != "Unexplained"
        {
            return Err("Check reference purity and edges");
        }
        if let Some(w) = &a.fit.group_widths {
            let [lo, hi] = g.interval_ppm;
            if a.fit
                .system
                .spins
                .iter()
                .enumerate()
                .any(|(i, s)| w.limited[i] && (lo..=hi).contains(&s.ppm))
            {
                return Err("Reference width reached a limit");
            }
            // A closer local line shape cannot resolve an independent area discrepancy.
            if self
                .groups
                .iter()
                .any(|m| self.area_reading(m, Some(g)).discrepancy)
            {
                return Err("Review the area mismatch before using a model count");
            }
        }
        let error = self.local_error(g.ppm).ok_or("Check the reference fit")?;
        if error > 0.15 {
            return Err("Reference residual above 15%");
        }
        if a.local_error.is_some()
            || a.conflict()
            || a.checks.is_err()
            || a.unresolved_protons()
            || !matches!(
                a.fit.methylene,
                None | Some(spin::MethyleneReview::Split {
                    local_residual: false,
                    sensitive_to_singlet: false,
                    relative_signs: spin::RelativeSigns::NoPreference,
                    diagnostic_dispersion_deg: None,
                    ..
                })
            )
            || self.mixture.is_some()
        {
            return Err("Review the fit before using its counts");
        }
        let [lo, hi] = g.interval_ppm;
        let mut hits = a
            .fit
            .system
            .spins
            .iter()
            .zip(&a.fit.support)
            .filter(|(site, _)| (lo..=hi).contains(&site.ppm));
        let reason = "Use one well-supported reference site";
        let (site, support) = hits.next().ok_or(reason)?;
        (*support >= 0.8 && hits.next().is_none())
            .then_some(site.nuclei())
            .ok_or(reason)
    }

    pub(crate) fn matched_h(&self) -> Option<(f64, usize)> {
        if !self.area_calibrated() {
            return None;
        }
        let reference = self.area_group()?;
        let mut total = 0.;
        let mut count = 0;
        for g in &self.groups {
            // The anchor has its assigned count by construction.
            if g.ppm != reference.ppm
                && let Some(n) = self.model_h(g)
                && self.origin(g.ppm) == "Unexplained"
            {
                count += n;
                total += g.area;
            }
        }
        (count > 0).then_some((total * self.area_units as f64 / reference.area, count))
    }
    pub(crate) fn area_label(&self) -> &'static str {
        if self.area_calibrated() {
            "Relative H"
        } else {
            "Area ratio"
        }
    }
    pub(crate) fn area_reading(
        &self,
        group: &spin::Multiplet,
        reference: Option<&spin::Multiplet>,
    ) -> AreaReading {
        let value = reference.map(|g| group.area * self.area_units as f64 / g.area);
        let counts = self.window_counts(group);
        let model_h = counts.map(|(n, _)| n);
        let origin = self.origin(group.ppm);
        // Check the measured area ratio directly. Never present a model-
        // derived count as an independent proton calibration.
        let expected_ratio = if self.area_calibrated() {
            None
        } else {
            reference
                .filter(|r| {
                    self.origin(r.ppm) == "Unexplained"
                        && !self.picks.below_cutoff(r.interval_ppm)
                        && self.satellite_for(r.ppm).is_none()
                })
                .and_then(|r| self.model_h(r))
                .zip(model_h)
                .map(|(r, g)| g as f64 / r as f64)
        };
        let expected = if self.area_calibrated() {
            model_h.map(|n| n as f64)
        } else {
            expected_ratio
        };
        let discrepancy = origin == "Unexplained"
            && self.satellite_for(group.ppm).is_none()
            && value
                .zip(expected)
                .is_some_and(|(v, n)| (v - n).abs() > 0.15 * n);
        AreaReading {
            value,
            model_h,
            discrepancy,
            expected_ratio,
            combined: counts.is_some_and(|(_, sites)| sites > 1),
            origin,
        }
    }
    fn unstable_area(&self, i: usize) -> bool {
        self.signal_checks
            .get(i)
            .copied()
            .flatten()
            .is_some_and(|c| c.review.sign_changed())
    }
    pub fn area_group(&self) -> Option<&spin::Multiplet> {
        if let Some(p) = self.area_reference {
            return self.groups.iter().find(|g| g.ppm == p && g.area > 0.);
        }
        self.groups
            .iter()
            .enumerate()
            .filter(|(i, g)| {
                g.area > 0.
                    && !self.unstable_area(*i)
                    && self.origin(g.ppm) == "Unexplained"
                    && !self.picks.below_cutoff(g.interval_ppm)
            })
            .map(|(_, g)| g)
            .max_by(|a, b| {
                // Avoid normalizing a whole trace to a visible overlap. Keep
                // a clean but tiny impurity from outranking a major signal.
                let weight = |g: &spin::Multiplet| {
                    if g.additional_lines == 0 && g.label != "m" {
                        g.area
                    } else {
                        g.area * 0.5
                    }
                };
                weight(a).total_cmp(&weight(b))
            })
    }
    /// Conservative display heuristic for possible axial side lobes. Use
    /// acquisition coordinates, never the screen distance between markers.
    pub fn stronger_neighbor(&self, x: f64, y: f64) -> Option<(&process::Peak2D, f64)> {
        if !self.hsqc() {
            return None;
        }
        let apex = self.cross.iter().find(|p| p.x_ppm == x && p.y_ppm == y)?;
        let axes = &self.spectrum.axes;
        self.cross
            .iter()
            .find(|p| {
                let dx = (p.x_ppm - x).abs() / axes[0].step_ppm();
                let dy = (p.y_ppm - y).abs() / axes[1].step_ppm();
                p.height.abs() >= 10. * apex.height.abs()
                    && ((dx <= 1. && dy <= 6.)
                        || (dy <= 1. && dx <= 6. && p.height.signum() != apex.height.signum()))
            })
            .map(|p| (p, (p.height / apex.height).abs()))
    }
    // The sensitive picker can resolve weak pairs flanking an intense carbon.
    // Their origin (satellites, ringing, other compound) is uncertain. Only
    // discount them if the parent also falls inside this HSQC search window.
    pub fn weak_flank_parent(&self, ppm: f64) -> Option<f64> {
        let a = &self.spectrum.axes[0];
        if a.nucleus != "13C" || self.spectrum.axes.len() != 1 {
            return None;
        }
        let h = self.carbon_intensity(ppm);
        if h <= 0. {
            return None;
        }
        self.peaks.iter().copied().find(|&parent| {
            let delta = (parent - ppm).abs() * a.frequency_mhz;
            if !(3.0..=50.).contains(&delta) || self.carbon_intensity(parent) < 60. * h {
                return false;
            }
            self.peaks.iter().any(|&other| {
                let r = (other - parent) / (ppm - parent);
                (0.8..=1.25).contains(&-r)
                    && (0.5 * h..=2. * h).contains(&self.carbon_intensity(other))
            })
        })
    }

    fn carbon_candidate(&self, ppm: f64, y: f64, hsqc: &Document) -> bool {
        let tol = hsqc.spectrum.axes[1].step_ppm().clamp(0.15, 0.7);
        (ppm - y).abs() < tol
            && self
                .weak_flank_parent(ppm)
                .is_none_or(|p| (p - y).abs() >= tol)
    }

    pub fn shared_carbon_window(&self, y: f64, hsqc: &Document) -> bool {
        self.spectrum.axes[0].nucleus == "13C"
            && self
                .peaks
                .iter()
                .filter(|&&p| self.carbon_candidate(p, y, hsqc))
                .nth(1)
                .is_some()
    }
    pub fn hsqc(&self) -> bool {
        self.spectrum.axes.len() == 2
            && self
                .spectrum
                .experiment
                .to_ascii_lowercase()
                .contains("hsqc")
            && self.spectrum.axes[0].nucleus == "1H"
            && self.spectrum.axes[1].nucleus == "13C"
    }
    /// Proximity only. A positive remainder over a fitted multiplet may
    /// also be a separate, overlapping signal.
    pub fn near_fit(&self, p: f64) -> Option<u64> {
        let a = self.analysis.as_ref()?;
        let mhz = self.spectrum.axes[0].frequency_mhz;
        a.fit
            .system
            .spins
            .iter()
            .enumerate()
            .filter(|(i, s)| a.fit.support[*i] >= 0.4 && (s.ppm - p).abs() * mhz <= 22.)
            .min_by(|(_, a), (_, b)| (a.ppm - p).abs().total_cmp(&(b.ppm - p).abs()))
            .map(|(i, _)| a.prediction.atom_ids[i][0])
    }
    pub fn residual_peaks(&self) -> Vec<(f64, f64)> {
        let Some(a) = &self.analysis else {
            return vec![];
        };
        let axis = &self.spectrum.axes[0];
        let mut peaks: Vec<_> = a
            .fit
            .unexplained_ppm
            .iter()
            .map(|&p| {
                let i =
                    (((axis.ppm(0) - p) / axis.step_ppm()).round() as usize).min(axis.points - 1);
                (p, a.fit.residual[i])
            })
            .collect();
        peaks.sort_by(|a, b| {
            (self.origin(a.0) != "Unexplained")
                .cmp(&(self.origin(b.0) != "Unexplained"))
                .then_with(|| self.near_fit(a.0).cmp(&self.near_fit(b.0)))
                .then_with(|| b.1.total_cmp(&a.1))
        });
        peaks
    }
    pub fn site(&self, p: f64) -> Option<u64> {
        let i = self.spin_at(p)?;
        Some(self.analysis.as_ref()?.prediction.atom_ids[i][0])
    }
    /// Frame overlapping fitted proton patterns together, so a strong neighbor
    /// cannot appear as a clipped flank in the selected site's preview.
    pub(crate) fn fitted_window(&self, p: f64, span_hz: f64) -> Option<(f64, f64)> {
        let axis = &self.spectrum.axes[0];
        let a = self.analysis.as_ref()?;
        if axis.nucleus != "1H" {
            return None;
        }
        let mut bounds = [p, p];
        for (spin, &support) in a.fit.system.spins.iter().zip(&a.fit.support) {
            if support >= 0.4 && (spin.ppm - p).abs() * axis.frequency_mhz <= span_hz {
                bounds[0] = bounds[0].min(spin.ppm);
                bounds[1] = bounds[1].max(spin.ppm);
            }
        }
        let [lo, hi] = bounds;
        (lo < hi).then_some(((hi + lo) / 2., span_hz + (hi - lo) * axis.frequency_mhz))
    }

    pub fn spin_at(&self, p: f64) -> Option<usize> {
        let a = self.analysis.as_ref()?;
        let mhz = self.spectrum.axes[0].frequency_mhz;
        a.fit
            .system
            .spins
            .iter()
            .enumerate()
            .filter(|(i, spin)| a.fit.support[*i] >= 0.4 && (spin.ppm - p).abs() * mhz <= 2.)
            .min_by(|(_, a), (_, b)| (a.ppm - p).abs().total_cmp(&(b.ppm - p).abs()))
            .map(|(i, _)| i)
            .or_else(|| {
                a.lines
                    .iter()
                    .filter(|l| {
                        (l.ppm - p).abs() * mhz < a.fit.width_hz(l.spin).max(2.)
                            && a.fit.support[l.spin] >= 0.4
                    })
                    .min_by(|a, b| (a.ppm - p).abs().total_cmp(&(b.ppm - p).abs()))
                    .map(|l| l.spin)
            })
    }
    pub fn initial_signal(&self) -> Option<f64> {
        // Avoid opening on a tiny flank or satellite ahead of the
        // first substantial multiplet on the descending ppm axis.
        let max = self.groups.iter().map(|g| g.area).fold(0., f64::max);
        self.groups
            .iter()
            .find(|g| g.j_hz.is_some() && g.area >= max * 0.1)
            .or_else(|| {
                self.groups
                    .iter()
                    .filter(|g| self.origin(g.ppm) == "Unexplained")
                    .max_by(|a, b| a.area.total_cmp(&b.area))
            })
            .map(|g| g.ppm)
            .or_else(|| {
                self.peaks
                    .iter()
                    .copied()
                    .find(|&p| self.origin(p) == "Unexplained")
            })
            .or_else(|| self.peaks.first().copied())
    }
    pub fn group(&self, p: f64) -> Option<&spin::Multiplet> {
        let mhz = self.spectrum.axes[0].frequency_mhz;
        self.groups
            .iter()
            .filter(|g| (g.ppm - p).abs() * mhz <= g.j_hz.map_or(2., |j| 1.6 * j + 1.))
            .min_by(|a, b| (a.ppm - p).abs().total_cmp(&(b.ppm - p).abs()))
    }
}
pub(crate) fn carbon_solvent(s: &Dataset, peaks: &[f64]) -> Option<f64> {
    if s.axes[0].nucleus != "13C" || !s.solvent.eq_ignore_ascii_case("CDCl3") {
        return None;
    }
    let a = &s.axes[0];
    peaks
        .windows(3)
        .find(|p| {
            (p[1] - 77.16).abs() < 0.25
                && p.windows(2)
                    .all(|x| ((x[0] - x[1]) * a.frequency_mhz - 32.).abs() < 5.)
        })
        .map(|p| p[1])
}
pub(crate) fn origin(s: &Dataset, ppm: f64) -> &'static str {
    if s.axes[0].nucleus == "1H" {
        if s.assumed_tms_ppm
            .is_some_and(|reference| (ppm - reference).abs() <= s.axes[0].step_ppm())
        {
            return if s.assumed_proton_standard() == Some("DSS") {
                "Assumed DSS"
            } else {
                "Assumed TMS"
            };
        }
        if s.solvent.eq_ignore_ascii_case("CDCl3") && (ppm - 7.26).abs() < 0.04 {
            return "Possible CHCl₃";
        }
    }
    "Unexplained"
}
#[derive(Clone, Debug)]
pub struct Rankings {
    pub evidence: case::Search,
    pub fits: Vec<(String, Arc<Analysis>)>,
}

impl Rankings {
    fn from_comparison(
        mut evidence: case::Search,
        comparison: Option<spin::Comparison>,
    ) -> Result<Self> {
        let mut fits = Vec::new();
        if let Some(comparison) = comparison {
            evidence.warnings.extend(comparison.warnings);
            for candidate in comparison.candidates {
                let source = candidate.check.smiles;
                let checks = evidence
                    .candidates
                    .iter()
                    .find(|c| c.smiles == source)
                    .cloned()
                    .ok_or("Missing candidate evidence")?;
                let analysis = Analysis {
                    fragment: None,
                    local_error: None,
                    lines: candidate.fit.lines.clone(),
                    initial: candidate.fit.initial.clone(),
                    fit: candidate.fit,
                    prediction: candidate.prediction,
                    checks: Ok(checks),
                };
                fits.push((source, Arc::new(analysis)));
            }
        }
        Ok(Self { evidence, fits })
    }
}

#[derive(Clone, Debug)]
pub enum Work {
    Load(Vec<Document>, Vec<String>),
    RestoreStudy(Box<crate::project::RestoredStudy>),
    Process(Box<Document>, bool),
    BatchProcess(Vec<(usize, Document)>, usize, Vec<String>),
    Difference(Box<Document>),
    Coupled(Arc<Splitting>),
    Fit(Arc<Analysis>),
    Provisional(Arc<spin::ProvisionalFit>),
    Search(Rankings),
    Mixture(Arc<spin::LibraryFit>, Arc<Vec<u8>>),
    PeakTable(Arc<Vec<renmr::reference::Entry>>),
    Library(Arc<renmr::shiftdb::Search>),
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum CorrectionView {
    #[default]
    Pending,
    BeforeBaseline,
    RemovedBaseline,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProcessStep {
    Phase,
    Signs,
    Baseline,
    ZeroFill,
    Window,
    Reference,
    DirectOffset,
    IndirectReference,
}

#[derive(Clone, Debug)]
pub enum Msg {
    Auto(ProcessStep),
    Pick(bool),
    Picked(Result<Files>),
    Dropped(Result<Files>),
    Demo,
    NewWorkspace,
    PickLevel(u8),
    ZeroFill(usize),
    RipplePage(usize),
    KeepRipple(usize),
    AreaUnits(usize),
    AutoArea,
    UseModelCount,
    ReviewArea(f64),
    Normalize(f64),
    Follow(usize, f64, Option<f64>),
    Acquisition,
    Background,
    BlankScale(String),
    Phase(usize, f64),
    PhasePivot(Option<f64>),
    Estimate2D,
    BeforeBaseline,
    RemovedBaseline,
    SolventReference(f64, f64),
    DeclareStandard,
    Subtract(usize),
    FidStart,
    Compare,
    FocusPair(f64, f64),
    EditDrawing,
    Restore,
    Redo,
    Panel,
    Sheet(Sheet),
    Collapse,
    BackView,
    Pan,
    Zoom,
    Hover(Option<f64>, Option<u64>),
    OpenMenu(Option<Menu>),
    ApplyStructure,
    ClearStructure,
    Reference(String),
    SolventFilter(String),
    ClearMixture,
    SeeComponent(usize),
    SeeDifference(f64),
    RefitMixture,
    ToggleProfileDrift,
    ToggleIsolatedLines,
    PickReferenceFile,
    ReferenceFile(Result<Files>),
    SetReference,
    CompareMode(bool),
    Choice(usize, String),
    AddChoice,
    Overlay(usize),
    StackAllSameNucleus,
    ClearOverlays,
    StackMode(StackMode),
    StackScale(StackScale),
    StackSpacing(u8),
    StackStagger(u8),
    BatchApplyProcessing,
    Step(i32),
    Escape,
    Shortcut(iced::keyboard::Key, iced::keyboard::Modifiers),

    Switch(usize),
    Tab(Tab),
    Plot(plot::Action),
    Locate(plot::Action),
    Gain(f32),
    Integration,
    SplitIntegral,
    Clear,
    PeakPicking,
    ClearPeaks,
    AutoPeaks,
    DeletePeak(f64),
    RestoreOmitted(f64),
    AutoIntegrals,
    ApplySignalRanges,
    TagSignal(f64, Option<SignalTag>),
    ToggleMultipletEditor,
    SetMultipletLabel(f64, Option<String>),
    EditMultipletJ(f64, String),
    ApplyMultipletJ(f64),
    SplitSignal(f64),
    SplitSignalAt(f64),
    MergeNextSignal(f64),
    ResetSignalGrouping,
    RemoveRegion(usize),
    RegionReference(usize),
    Units(usize),
    UndoReference,
    Inspect(f64),
    ShowPeaks,
    ShowResidual,
    Simulation,
    IsolateSite(bool),
    FitOffset(u8),
    EditStart(crate::SimulationField, String),
    BeginAssignments,
    UseAssignments {
        lock: bool,
    },
    ToggleStartLock(crate::SimulationField),
    ResetStart,
    EditModel,
    SplitSite(usize),
    JoinSite(usize),
    RemoveCoupling(usize),
    ChoosePartner(Option<usize>),
    AddCoupling(usize, usize),
    ApplySatellites,
    TryWeakCoupling,
    AddSatellite(f64, i8),
    RemoveSatellite(usize),
    ResetModel,
    Parameter(usize, String),
    CompareIntegral,
    ReviewLine(usize),
    Toggle(usize),
    BaselineMethod(BaselineMethod),
    BaselineAnchors(usize),
    DiscardProcessing,
    Apply(bool),
    Undo,
    Input(String),
    Paste,
    #[cfg(target_arch = "wasm32")]
    BrowserPaste(Result<String>),
    Pasted(Result<String>),
    Atom(u64),
    ToggleAssignMode,
    ClearManualAssignment(f64, Option<f64>, u64),
    ExpandStructure,
    ShowPart(Option<u64>),
    Pin(usize),
    Formula(String),
    Search,
    Include(usize),
    Candidate(String),
    FindFragment,
    Partner(&'static str),
    FitCoupled,
    FittedWindow,
    Fit,
    FitNear,
    FitFull,
    FitShared,
    PickModel,
    ModelFile(Result<Files>),
    Cancel,
    Finished(u64, Result<Work>),
    Export(bool),
    ExportJcamp,
    ExportNmredata,
    SaveStudy,
    SaveTutorial,
    Saved(Result<String>),
    SiStyle(crate::si::SiStyle),
    ToggleSiExcludeTagged,
    ToggleSiHideTrace,
    ToggleSiAssignments,
    ToggleSiCarbonTypes,
    ToggleSiAllLinked,
    CopySiText,
    CopiedSiText(Result<()>),
    SaveSiText,
    EditSiCheck(String),
    PasteSiCheck,
    PastedSiCheck(Result<String>),
    RunSiCheck,
    ClearSiCheck,
    FigureFormat(crate::figure::FigureFormat),
    FigurePreset(crate::figure::SizePreset),
    FigureUnit(crate::figure::FigureUnit),
    FigureWidth(String),
    FigureHeight(String),
    FigureDpi(u32),
    ToggleFigureCurrentView,
    ToggleFigureTitle,
    ToggleFigureLabels,
    ToggleFigureIntegrals,
    ToggleFigureInsets,
    ToggleFigureFit,
    ToggleFigureStructure,
    ToggleFigureOverlays,
    ToggleFigureOutlineText,
    SaveFigure,
    CopyFigureSvg,
    CopiedFigureSvg(Result<()>),
    CycleTrace2D(usize),
    SelectVolume2D(usize),
    RemoveVolume2D(usize),
    VolumeReference2D(usize),
    VolumeUnits2D(usize),
    AutoVolumes2D,
    ClearVolumes2D,
    SetCarbonType(f64, Option<process::CarbonType>),
    ToggleEditPolarity(usize),
    SetEditRole(usize, process::CarbonEditRole),
    QnmrPreset(&'static str),
    QnmrSetStandard,
    QnmrClearStandard,
    QnmrAddAnalyte,
    QnmrRemoveAnalyte(usize),
    QnmrAnalyteN(usize, String),
    QnmrUseStructureMw,
    QnmrField(QnmrField, String),
    QnmrFlipAngle(u16),
    QnmrReset,
    CopyQnmrSummary,
    CopiedQnmrSummary(Result<()>),
}
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub enum Tab {
    #[default]
    Structure,
    Process,
    Search,
    Edit,
    Reference,
    Experiments,
    Help,
    Review,
    Mixture,
    Si,
    Figure,
    Qnmr,
}
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Menu {
    Open,
    Export,
    Switcher,
}
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub enum Sheet {
    #[default]
    Signals,
    Peaks,
    Ripples,
    Assignments,
    Residual,
    Simulation,
    Couplings,
    Integrals,
}

// A move over the inspector can redraw the lens many times. Retain only
// its last site and never keep an old fit alive for a cached projection.
struct SiteTrace {
    analysis: std::sync::Weak<Analysis>,
    site: usize,
    values: Arc<[f64]>,
}

struct FigurePreviewCache {
    fingerprint: u64,
    spectrum: std::sync::Weak<Dataset>,
    overlays: Vec<std::sync::Weak<Dataset>>,
    f2_trace: Option<std::sync::Weak<Dataset>>,
    f1_trace: Option<std::sync::Weak<Dataset>>,
    analysis: Option<std::sync::Weak<Analysis>>,
    handle: iced::widget::svg::Handle,
    summary: crate::figure::FigureSummary,
}

const ASSIGNING: &str = "Assigning and fitting proton multiplets";
const REFINING: &str = "Fitting quantum spin system";
const FRAGMENT_SEARCH: &str = "Finding proton fragment";

#[derive(Default)]
pub struct Workspace {
    pub docs: Vec<Document>,
    pub active: usize,
    pub demo: bool,
    pub acquisition: bool,
    pub background: bool,
    pub blank_scale: String,
    pub fid_start: bool,
    pub phase_preview: Option<Vec<f64>>,
    pub(crate) correction_view: CorrectionView,
    pub(crate) phase_pivot: Option<f64>,
    last_zoom: Option<iced::time::Instant>,
    pub embedded: bool,
    pub sheet: Sheet,
    pub sheet_hidden: bool,
    pub closed: bool,
    pub large_structure: bool,
    pub structure_part: Option<u64>,
    pub tool: Tool,
    pub hover: Option<(f64, Option<u64>)>,
    pub hover_atom: Option<u64>,
    pub menu: Option<Menu>,
    pub draft: String,
    pub reference: String,
    pub solvent_filter: String,
    pub peak_table: Arc<Vec<renmr::reference::Entry>>,
    pub component: Option<usize>,
    pub spin_library: Option<Arc<Vec<u8>>>,
    pub library_hits: Option<Arc<renmr::shiftdb::Search>>,
    pub compare: bool,
    pub choices: Vec<String>,
    pub overlays: Vec<usize>,
    pub stack_order: Vec<usize>,
    pub stack: StackSettings,
    snapshots: Vec<Snapshot>,
    redos: Vec<Snapshot>,
    zooms: Vec<plot::View>,
    pub tab: Tab,
    pub selected: Option<f64>,
    pub indirect_selected: Option<f64>,
    pub selected_volume_2d: Option<usize>,
    pub(crate) j_draft: Option<(f64, String)>,
    pub(crate) edit_multiplet: bool,
    pub assign_mode: bool,
    pub si_options: crate::si::SiOptions,
    pub si_check_input: String,
    pub si_checked: bool,
    pub figure_options: crate::figure::FigureOptions,
    pub figure_width_draft: String,
    pub figure_height_draft: String,
    pub figure_dim_error: Option<String>,
    figure_preset_chosen: bool,
    figure_preview_cache: std::cell::RefCell<Option<FigurePreviewCache>>,
    pub atom: Option<u64>,
    pub molecule: Option<structure::Molecule>,
    pub source: String,
    pub formula: String,
    pub results: Option<Rankings>,
    pub params: [String; 7],
    pub opts: Options,
    pub hide_labels: bool,
    pub compare_integral: bool,
    pub hide_residual: bool,
    site_trace: std::cell::RefCell<Option<SiteTrace>>,
    pub isolate_site: bool,
    pub hide_simulation: bool,
    /// Vertical separation of the fitted and measured baselines, in percent of trace height.
    pub fit_offset: u8,
    pub(crate) simulation: crate::simulation::Draft,
    pub busy: Option<&'static str>,
    pub status: String,
    pub errors: Vec<String>,
    pub cache: iced::widget::canvas::Cache,
    pub(crate) job: u64,
    // The native window can deliver one drop event per path. Keep manual
    // imports separate so a queued picker result never inherits auto-fit.
    pending: std::collections::VecDeque<(bool, Files)>,
    dropped_proton: Option<usize>,
    stop: Arc<AtomicBool>,
}
/// Map batch processing options from the active 1D document onto `target` without
/// damaging phase/baseline/window across raw vs. vendor-processed mismatches, without
/// sending phase angles to real-only processed spectra, and preserving each target's
/// individual `shift_ppm` unless the user explicitly edited the shift field.
pub(crate) fn options_for_target(
    base: &Options,
    active_applied: &Options,
    active_raw: bool,
    target: &Document,
) -> Options {
    let shift_edited = (base.shift_ppm - active_applied.shift_ppm).abs() > 1e-9;
    let baseline_edited = base.baseline != active_applied.baseline
        || base.baseline_method != active_applied.baseline_method
        || base.baseline_anchors != active_applied.baseline_anchors;
    let mut out = target.settings.clone();
    match (active_raw, !target.raw.processed) {
        // Both raw FIDs: propagate full 1D processing settings, preserving individual shift unless edited.
        (true, true) => {
            out.baseline = base.baseline;
            out.baseline_method = base.baseline_method;
            out.baseline_anchors = base.baseline_anchors;
            out.mixed_sign = base.mixed_sign;
            out.zero_fill = base.zero_fill;
            out.lb_hz = base.lb_hz;
            out.auto_reference = base.auto_reference;
            out.auto_phase = base.auto_phase;
            out.phase0 = base.phase0;
            out.phase1 = base.phase1;
            out.reprocess_1d = false;
            if shift_edited {
                out.shift_ppm = base.shift_ppm;
            }
        }
        // Both vendor-processed 1D: propagate baseline & signs; only copy phase if target supports 1D phasing.
        (false, false) => {
            out.baseline = base.baseline;
            out.baseline_method = base.baseline_method;
            out.baseline_anchors = base.baseline_anchors;
            out.mixed_sign = base.mixed_sign;
            if target.can_phase_1d {
                out.auto_phase = base.auto_phase;
                out.phase0 = base.phase0;
                out.phase1 = base.phase1;
            } else {
                out.auto_phase = false;
                out.phase0 = 0.0;
                out.phase1 = 0.0;
            }
            out.zero_fill = 1;
            out.lb_hz = None;
            out.auto_reference = false;
            out.reprocess_1d = out.baseline || out.auto_phase;
            if shift_edited {
                out.shift_ppm = base.shift_ppm;
            }
        }
        // Mixed raw active -> processed target: keep target phase/window/zero-fill; only apply edited baseline/shift.
        (true, false) => {
            if baseline_edited {
                out.baseline = base.baseline;
                out.baseline_method = base.baseline_method;
                out.baseline_anchors = base.baseline_anchors;
            }
            if !target.can_phase_1d {
                out.auto_phase = false;
                out.phase0 = 0.0;
                out.phase1 = 0.0;
            }
            out.zero_fill = 1;
            out.lb_hz = None;
            out.auto_reference = false;
            out.reprocess_1d = out.baseline || out.auto_phase;
            if shift_edited {
                out.shift_ppm = base.shift_ppm;
            }
        }
        // Mixed processed active -> raw target: keep target phase/window/zero-fill/auto_reference; only apply edited baseline/shift.
        (false, true) => {
            if baseline_edited {
                out.baseline = base.baseline;
                out.baseline_method = base.baseline_method;
                out.baseline_anchors = base.baseline_anchors;
            }
            out.reprocess_1d = false;
            if shift_edited {
                out.shift_ppm = base.shift_ppm;
            }
        }
    }
    out
}

struct ReprocessOutcome {
    offset: f64,
    phase_change: Option<String>,
    normalization: &'static str,
    annotation_notes: Vec<String>,
    shared: bool,
}

fn merge_reprocessed_doc(old: &mut Document, mut d: Document, undo: bool) -> ReprocessOutcome {
    if d.spectrum
        .axes
        .iter()
        .zip(&old.spectrum.axes)
        .all(|(a, b)| a.center_ppm == b.center_ppm && a.width_hz == b.width_hz)
    {
        d.view = old.view;
    }
    let offset = d.spectrum.axes[0].center_ppm - old.spectrum.axes[0].center_ppm;
    let phase_change = if old.estimated_phase.is_some() && d.estimated_phase.is_some() {
        let [a, b] = old.applied_phase();
        let [u, v] = d.applied_phase();
        ((u - a).abs() > 0.1 || (v - b).abs() > 0.1)
            .then(|| format!(" · phase change {:+.1}° / {:+.1}°", u - a, v - b))
    } else {
        None
    };
    if d.settings.shift_ppm != 0. && d.settings.shift_ppm == old.settings.shift_ppm {
        d.marker = old.marker.clone();
    }
    d.difference = old.difference.clone();
    d.history = std::mem::take(&mut old.history);
    if undo {
        d.history.pop();
    } else {
        d.history.push(old.settings.clone())
    }
    d.include = old.include;
    d.linked = old.linked;
    if old.pick_percent != d.pick_percent {
        d.pick_percent = old.pick_percent;
        d.repick();
    }
    d.signal_tags = old.signal_tags.clone();
    d.multiplet_overrides = old.multiplet_overrides.clone();
    d.manual_assignments = old.manual_assignments.clone();
    d.f2_trace = old.f2_trace.clone();
    d.f1_trace = old.f1_trace.clone();
    d.volumes_2d = old.volumes_2d.clone();
    d.volume_reference = old.volume_reference;
    d.volume_units = old.volume_units;
    d.carbon_types = old.carbon_types.clone();
    d.edit_role = old.edit_role;
    d.qnmr = old.qnmr.clone();
    let had_qnmr_bindings = d.qnmr.std_ppm.is_some() || !d.qnmr.analyte_signals.is_empty();
    let drop_custom_qnmr = had_qnmr_bindings && (old.custom_ranges || d.groups.is_empty());
    if drop_custom_qnmr {
        d.qnmr.std_ppm = None;
        d.qnmr.analyte_signals.clear();
    }
    // Clear ±180° polarity override if phase0 moved by ~180° or if the role is no longer signed.
    let phase_flipped_180 = old.estimated_phase.is_some() && d.estimated_phase.is_some() && {
        let [a, _] = old.applied_phase();
        let [u, _] = d.applied_phase();
        ((u - a).rem_euclid(360.0) - 180.0).abs() < 45.0
    };
    let still_signed = d
        .effective_edit_kind()
        .is_some_and(process::CarbonEditKind::is_signed_edited);
    let cleared_invert_on_phase = old.invert_edit_sign && phase_flipped_180;
    d.invert_edit_sign = old.invert_edit_sign && still_signed && !phase_flipped_180;
    let indirect_offset = if d.spectrum.axes.len() == 2 && old.spectrum.axes.len() == 2 {
        Some(d.spectrum.axes[1].center_ppm - old.spectrum.axes[1].center_ppm)
    } else {
        None
    };
    let dropped_volumes = indirect_offset.map_or(0, |y_off| d.recompute_volumes_2d(offset, y_off));
    let mut annotation_notes =
        d.reanchor_annotations(offset, indirect_offset, &old.groups, &old.peaks);
    if cleared_invert_on_phase {
        annotation_notes.push("edit sign inversion cleared after ~180° phase change".to_owned());
    }
    if dropped_volumes > 0 {
        annotation_notes.push(format!(
            "{dropped_volumes} 2D volume box{} outside sweep dropped",
            if dropped_volumes == 1 { "" } else { "es" }
        ));
    }
    if old.adjusted_signals {
        annotation_notes.push("manual grouping reset".to_owned());
    }
    if drop_custom_qnmr {
        annotation_notes.push(
            "qNMR signal bindings cleared (custom integrals reset on reprocessing)".to_owned(),
        );
    }
    d.reset_area();
    // Partner decoupling is specific to the acquisition, not to phase or baseline.
    d.coupled.excluded = std::mem::take(&mut old.coupled.excluded);
    let mut normalization = "";
    // The demo also has a known count on its initial automatic pick.
    if (old.area_reference.is_some() || old.area_calibrated())
        && let Some(prior) = old.area_group()
    {
        let axis = &d.spectrum.axes[0];
        let tolerance = (1. / axis.frequency_mhz)
            .max(1.5 * axis.step_ppm().max(old.spectrum.axes[0].step_ppm()));
        let mut near = d
            .groups
            .iter()
            .filter(|g| g.area > 0. && (g.ppm - prior.ppm - offset).abs() <= tolerance);
        if let Some(g) = near.next()
            && near.next().is_none()
        {
            d.area_reference = Some(g.ppm);
            d.area_basis = match old.area_basis {
                AreaBasis::Model(_) => {
                    normalization = " · model count cleared, confirm the reference again";
                    AreaBasis::Ratio
                }
                AreaBasis::Manual(anchor) | AreaBasis::Example(anchor) => {
                    // Keep the original calibrated area across consecutive
                    // edits. A surviving center can hide a lost limb.
                    let [a, b] = prior.interval_ppm;
                    let [x, y] = g.interval_ppm;
                    let before = old.peaks.iter().filter(|p| (a..=b).contains(*p));
                    let after = d.peaks.iter().filter(|p| (x..=y).contains(*p));
                    let unchanged = before.clone().count() == after.clone().count()
                        && before
                            .zip(after)
                            .all(|(p, q)| (q - p - offset).abs() <= tolerance);
                    if unchanged && (g.area - anchor).abs() <= 0.15 * anchor.abs() {
                        old.area_basis
                    } else {
                        normalization = " · reference lines or area changed, confirm the count";
                        AreaBasis::Ratio
                    }
                }
                AreaBasis::Ratio => AreaBasis::Ratio,
            };
            if d.area_calibrated() {
                d.area_units = old.area_units;
            }
        } else {
            normalization = " · integration reference lost, reset to area ratios";
        }
    }
    let shared = d.include;
    *old = d;
    ReprocessOutcome {
        offset,
        phase_change,
        normalization,
        annotation_notes,
        shared,
    }
}

fn example() -> Result<Document> {
    let raw = renmr::read(&[
        (
            "acqus",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/1H/acqus"),
        ),
        (
            "fid",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/1H/fid"),
        ),
    ])?;
    Document::new(
        "Ethyl acetoacetate".into(),
        Arc::new(raw),
        Options::default(),
    )
}
fn example_set() -> Result<Vec<Document>> {
    let mut h = example()?;
    // Explicit calibration for this teaching example only, never inferred from a proposed structure.
    // In the practice sample the ethyl triplet overlaps a second component.
    if let Some(g) = h
        .groups
        .iter()
        .find(|g| (g.ppm - 2.28).abs() < 0.01 && g.label == "s")
    {
        h.area_reference = Some(g.ppm);
        h.area_units = 3;
        h.area_basis = AreaBasis::Example(g.area);
    }
    h.name = "Ethyl acetoacetate/¹H".into();
    let carbon = renmr::read(&[
        (
            "acqus",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/13C/acqus"),
        ),
        (
            "fid",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/13C/fid"),
        ),
    ])?;
    let hsqc = renmr::read(&[
        (
            "acqus",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/1H_13C_HSQC/acqus"),
        ),
        (
            "acqu2s",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/1H_13C_HSQC/acqu2s"),
        ),
        (
            "ser",
            include_bytes!("../../../fixtures/bmse000944/nmr/set01/1H_13C_HSQC/ser"),
        ),
    ])?;
    Ok(vec![
        h,
        Document::new(
            "Ethyl acetoacetate/¹³C".into(),
            Arc::new(carbon),
            Options::default(),
        )?,
        Document::new(
            "Ethyl acetoacetate/HSQC".into(),
            Arc::new(hsqc),
            Options {
                signed_2d: true,
                phase0: -90.,
                ..Default::default()
            },
        )?,
    ])
}
#[cfg(not(target_arch = "wasm32"))]
fn is_desktop_study_file(path: &std::path::Path) -> bool {
    use std::io::{Read, Seek};
    let Ok(meta) = std::fs::metadata(path) else {
        return false;
    };
    if !meta.is_file() || meta.len() > renmr::LIMIT {
        return false;
    }
    let Ok(mut file) = std::fs::File::open(path) else {
        return false;
    };
    let mut magic = [0_u8; 4];
    if file.read_exact(&mut magic).is_err() || &magic != b"PK\x03\x04" {
        return false;
    }
    file.rewind().is_ok() && renmr::project::is_study_archive_reader(file)
}

#[cfg(not(target_arch = "wasm32"))]
fn is_desktop_nmrium_file(path: &std::path::Path) -> bool {
    let Ok(meta) = std::fs::metadata(path) else {
        return false;
    };
    if !meta.is_file() || meta.len() > renmr::LIMIT {
        return false;
    }
    let lc = path
        .file_name()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase())
        .unwrap_or_default();
    if lc.ends_with(".nmrium") || lc.ends_with(".nmrium.zip") {
        return true;
    }
    let Ok(file) = std::fs::File::open(path) else {
        return false;
    };
    renmr::nmrium::is_nmrium_reader(file)
}

fn prepare(files: Files) -> Result<Work> {
    if files.len() > 1
        && files.iter().any(|(path, data)| {
            let lc = path.to_ascii_lowercase();
            lc.ends_with(".renmr")
                || lc.ends_with(".nmrium")
                || lc.ends_with(".nmrium.zip")
                || (!data.is_empty()
                    && (renmr::project::is_study_archive(data) || renmr::nmrium::is_nmrium(data)))
        })
    {
        return Err("Open a .renmr or .nmrium study on its own.".into());
    }
    if let [(path, data)] = files.as_slice() {
        let lc = path.to_ascii_lowercase();
        let is_renmr_ext = lc.ends_with(".renmr");
        let is_nmrium_ext = lc.ends_with(".nmrium") || lc.ends_with(".nmrium.zip");
        if !data.is_empty() {
            if is_renmr_ext || renmr::project::is_study_archive(data) {
                return Ok(Work::RestoreStudy(Box::new(crate::project::load(data)?)));
            }
            if is_nmrium_ext || renmr::nmrium::is_nmrium(data) {
                return Ok(Work::RestoreStudy(Box::new(crate::project::load_nmrium(
                    data,
                )?)));
            }
        } else {
            #[cfg(not(target_arch = "wasm32"))]
            {
                let p = std::path::Path::new(path);
                if is_renmr_ext || is_desktop_study_file(p) {
                    let bytes =
                        std::fs::read(p).map_err(|e| format!("Could not read {path}: {e}"))?;
                    return Ok(Work::RestoreStudy(Box::new(crate::project::load(&bytes)?)));
                }
                if is_nmrium_ext || is_desktop_nmrium_file(p) {
                    let bytes =
                        std::fs::read(p).map_err(|e| format!("Could not read {path}: {e}"))?;
                    return Ok(Work::RestoreStudy(Box::new(crate::project::load_nmrium(
                        &bytes,
                    )?)));
                }
            }
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    let imported = if files.iter().all(|(_, b)| b.is_empty()) {
        files
            .into_iter()
            .flat_map(|(p, _)| {
                renmr::open_all(std::path::Path::new(&p)).unwrap_or_else(|e| vec![(p, Err(e))])
            })
            .collect()
    } else {
        renmr::import(&files)
    };
    #[cfg(target_arch = "wasm32")]
    let imported = renmr::import(&files);
    let mut docs = vec![];
    let mut errors = vec![];
    for (name, d) in imported {
        let name = if name.is_empty() {
            "Acquisition".to_owned()
        } else {
            name
        };
        match d.and_then(|raw| {
            let settings = Document::defaults(&raw);
            Document::new(name.clone(), Arc::new(raw), settings)
        }) {
            Ok(doc) => docs.push(doc),
            Err(e) => errors.push(format!("{name} · {e}")),
        }
    }
    if docs.is_empty() {
        return Err(if errors.is_empty() {
            "No supported NMR experiments found".into()
        } else {
            errors.join("\n")
        });
    }
    Ok(Work::Load(docs, errors))
}
pub(crate) fn reference_tolerance(nucleus: &str) -> f64 {
    if nucleus == "1H" { 0.04 } else { 0.5 }
}

pub(crate) fn unassigned_label(count: usize) -> String {
    let noun = if count == 1 { "line" } else { "lines" };
    format!("{count} unassigned {noun}")
}

pub(crate) fn snr_label(snr: f64) -> String {
    if snr.is_infinite() {
        "No measurable noise".into()
    } else if snr >= 100_000. {
        format!("{snr:.1e}")
    } else {
        format!("{snr:.1}")
    }
}

pub(crate) fn baseline_name(method: BaselineMethod) -> &'static str {
    match method {
        BaselineMethod::Robust => "Robust",
        BaselineMethod::Asls => "AsLS",
        BaselineMethod::Arpls => "arPLS",
    }
}

impl Workspace {
    pub fn boot() -> (Self, Task<Msg>) {
        #[cfg_attr(target_arch = "wasm32", allow(unused_mut))]
        let mut w = Self::default();
        #[cfg(not(target_arch = "wasm32"))]
        {
            let files: Files = std::env::args()
                .skip(1)
                .filter(|p| !p.starts_with('-'))
                .map(|s| (s, vec![]))
                .collect();
            if !files.is_empty() {
                let task = w.update(Msg::Picked(Ok(files)));
                return (w, task);
            }
        }
        (w, Task::none())
    }
    pub fn subscription(&self) -> Subscription<Msg> {
        let keys =
            iced::event::listen_with(|event, status, _| match event {
                iced::Event::Keyboard(iced::keyboard::Event::KeyPressed {
                    key, modifiers, ..
                }) if status == iced::event::Status::Ignored => Some(Msg::Shortcut(key, modifiers)),
                _ => None,
            });
        #[cfg(target_arch = "wasm32")]
        let drops = platform::drops().map(Msg::Dropped);
        #[cfg(not(target_arch = "wasm32"))]
        let drops = iced::event::listen_with(|event, _, _| match event {
            iced::Event::Window(iced::window::Event::FileDropped(path)) => Some(Msg::Dropped(Ok(
                vec![(path.to_string_lossy().to_string(), vec![])],
            ))),
            _ => None,
        });
        Subscription::batch([
            keys,
            drops,
            #[cfg(target_arch = "wasm32")]
            platform::pastes().map(Msg::BrowserPaste),
        ])
    }
    pub fn can_back(&self) -> bool {
        !self.zooms.is_empty()
    }
    pub(crate) fn is_linked(&self, d: &Document) -> bool {
        self.demo || d.include || d.linked
    }
    /// Indices of all other open 1D documents sharing the same canonical nucleus as `idx`.
    pub(crate) fn same_nucleus_1d_peers(&self, idx: usize) -> Vec<usize> {
        let Some(active) = self.docs.get(idx) else {
            return Vec::new();
        };
        if active.spectrum.axes.len() != 1 {
            return Vec::new();
        }
        let nuc = active.spectrum.axes[0].nucleus.trim_start_matches('^');
        self.docs
            .iter()
            .enumerate()
            .filter(|&(j, other)| {
                j != idx
                    && other.spectrum.axes.len() == 1
                    && other.spectrum.axes[0]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case(nuc)
            })
            .map(|(j, _)| j)
            .collect()
    }
    /// Group open documents by experiment / nucleus label in order of first appearance.
    pub(crate) fn nucleus_groups(&self) -> Vec<(String, Vec<usize>)> {
        let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
        for (i, d) in self.docs.iter().enumerate() {
            let key = d.label();
            if let Some((_, list)) = groups.iter_mut().find(|(k, _)| *k == key) {
                list.push(i);
            } else {
                groups.push((key, vec![i]));
            }
        }
        groups
    }
    /// Compact Bruker-aware display label for a single document (before duplicate disambiguation).
    fn short_doc_label(d: &Document) -> String {
        if let Some(step) = &d.raw.array_step {
            let unit = if step.unit.is_empty() {
                String::new()
            } else {
                format!(" {}", step.unit)
            };
            return format!("{} = {}{unit}", step.parameter, step.value);
        }
        let mut parts = d.name.rsplit('/');
        let leaf = parts.next().unwrap_or_default();
        if let Some("pdata") = parts.next() {
            format!("{} · processed {leaf}", parts.next().unwrap_or("Bruker"))
        } else if !leaf.is_empty() {
            leaf.to_owned()
        } else {
            d.name.clone()
        }
    }
    /// Disambiguated trace label for stacked/staggered views and figure legends,
    /// reusing Bruker `pdata` formatting and prepending the parent folder on duplicate names.
    pub(crate) fn trace_label_for(&self, idx: usize) -> String {
        let Some(d) = self.docs.get(idx) else {
            return String::new();
        };
        let base = Self::short_doc_label(d);
        if d.raw.array_step.is_some() {
            return base;
        }
        let duplicated = self
            .docs
            .iter()
            .enumerate()
            .any(|(j, other)| j != idx && Self::short_doc_label(other) == base);
        if !duplicated {
            return base;
        }
        let trimmed = d
            .name
            .rsplit_once("/pdata/")
            .map_or(d.name.as_str(), |(a, _)| a);
        let parent = trimmed.rsplit_once('/').and_then(|(dir, _)| {
            dir.rsplit('/')
                .find(|s| !s.is_empty() && !s.ends_with(".zip"))
        });
        match parent {
            Some(folder) => format!("{folder} · {base}"),
            None => base,
        }
    }
    /// All linked or same-sample carbon-editing sources (DEPT, APT, HSQC) for a 1D ¹³C document.
    /// Prefers explicit `include`/`linked` links; falls back to `sample_folder` only when no
    /// explicit links exist and the folder holds at most one broadband ¹³C sample. Deduplicates
    /// raw/vendor-processed pairs from the same Bruker experiment directory.
    pub(crate) fn carbon_edit_sources(
        &self,
        doc_idx: usize,
    ) -> Vec<(usize, process::CarbonEditSource)> {
        let Some(doc) = self.docs.get(doc_idx) else {
            return Vec::new();
        };
        if doc.spectrum.axes.len() != 1
            || !doc.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C")
        {
            return Vec::new();
        }
        let has_explicit_links = self.demo || self.docs.iter().any(|d| d.include || d.linked);
        let doc_in_explicit_set = self.is_linked(doc) || doc_idx == self.active;
        let doc_folder = sample_folder(&doc.name);
        let single_sample_folder = !has_explicit_links
            && !doc_folder.is_empty()
            && self
                .docs
                .iter()
                .filter(|other| {
                    sample_folder(&other.name) == doc_folder
                        && other.spectrum.axes.len() == 1
                        && other.spectrum.axes[0]
                            .nucleus
                            .trim_start_matches('^')
                            .eq_ignore_ascii_case("13C")
                        && other.effective_edit_kind().is_none()
                })
                .count()
                <= 1;
        let mut candidates: Vec<(usize, process::CarbonEditSource)> = Vec::new();
        for (j, other) in self.docs.iter().enumerate() {
            let same_study = if j == doc_idx {
                true
            } else if has_explicit_links {
                doc_in_explicit_set && self.is_linked(other)
            } else {
                single_sample_folder && sample_folder(&other.name) == doc_folder
            };
            if !same_study {
                continue;
            }
            if let Some(src) = other.carbon_edit_source() {
                candidates.push((j, src));
            }
        }
        // Deduplicate raw vs. vendor-processed pairs from the same experiment directory
        // (e.g. `Sample/12` raw + `Sample/12/pdata/1` processed): prefer explicitly included, else processed.
        fn exp_base(name: &str) -> &str {
            name.rsplit_once("/pdata/")
                .or_else(|| name.rsplit_once("\\pdata\\"))
                .map_or(name, |(a, _)| a)
        }
        let mut sources: Vec<(usize, process::CarbonEditSource)> = Vec::new();
        for (j, src) in candidates {
            let base_j = exp_base(&self.docs[j].name);
            if let Some(pos) = sources.iter().position(|(k, existing)| {
                existing.kind == src.kind && exp_base(&self.docs[*k].name) == base_j
            }) {
                let k = sources[pos].0;
                let prefer_j = (self.docs[j].include && !self.docs[k].include)
                    || (self.docs[j].include == self.docs[k].include
                        && self.docs[j].raw.processed
                        && !self.docs[k].raw.processed);
                if prefer_j {
                    sources[pos] = (j, src);
                }
            } else {
                sources.push((j, src));
            }
        }
        // Order 1D DEPT/APT sources ahead of 2D HSQC so evidence strings read cleanly.
        sources.sort_by_key(|(j, s)| {
            (
                usize::from(matches!(
                    s.kind,
                    process::CarbonEditKind::EditedHsqc | process::CarbonEditKind::Hsqc
                )),
                *j,
            )
        });
        sources
    }
    /// Polarity sanity warnings (both single-source and cross-source DEPT-90 vs DEPT-135)
    /// mapped back to workspace document indices.
    pub(crate) fn carbon_polarity_warnings_from_sources(
        sources: &[(usize, process::CarbonEditSource)],
    ) -> Vec<(usize, String)> {
        let refs: Vec<&process::CarbonEditSource> = sources.iter().map(|(_, s)| s).collect();
        process::cross_source_polarity_warnings(&refs)
            .into_iter()
            .filter_map(|(pos, msg)| sources.get(pos).map(|(doc_idx, _)| (*doc_idx, msg)))
            .collect()
    }
    /// True when a 1D ¹³C shift matches a known deuterated solvent carbon or TMS reference.
    pub(crate) fn is_carbon_solvent_or_tms(doc: &Document, ppm: f64) -> bool {
        if doc.origin(ppm) != "Unexplained" {
            return true;
        }
        let sol_key = renmr::reference::solvent_key(&doc.spectrum.solvent);
        if sol_key != "d2o" && ppm.abs() <= 0.15 {
            return true;
        }
        renmr::reference::solvent_targets(&doc.spectrum.solvent, "13C")
            .iter()
            .any(|&t| (ppm - t).abs() <= 1.1)
    }
    /// Classify a 1D ¹³C peak at `ppm` using pre-collected auxiliary sources plus any manual override.
    pub(crate) fn carbon_typing_from_sources(
        &self,
        doc_idx: usize,
        ppm: f64,
        sources: &[(usize, process::CarbonEditSource)],
    ) -> Option<CarbonTypingInfo> {
        let doc = self.docs.get(doc_idx)?;
        if doc.spectrum.axes.len() != 1
            || !doc.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C")
        {
            return None;
        }
        if doc.signal_tag(ppm).is_some() {
            return None;
        }
        let step_ppm = doc.spectrum.axes[0].step_ppm();
        let is_weak = doc.carbon_height(ppm).abs() < 10.0 || doc.picks.below_cutoff([ppm, ppm]);
        let src_refs: Vec<&process::CarbonEditSource> = sources.iter().map(|(_, s)| s).collect();
        let auto =
            if Self::is_carbon_solvent_or_tms(doc, ppm) || doc.weak_flank_parent(ppm).is_some() {
                None
            } else {
                process::classify_carbon_peak(ppm, step_ppm, is_weak, &doc.peaks, &src_refs)
            };
        if let Some(manual) = doc.manual_carbon_type(ppm) {
            let mut evidence = Vec::new();
            let mut caution = None;
            if let Some(a) = auto {
                evidence = a.evidence;
                if a.kind.is_unambiguous() && a.kind != manual {
                    caution = Some(format!(
                        "Manual {} differs from inferred {} — verify before reporting",
                        manual.code(),
                        a.kind.code()
                    ));
                }
            }
            evidence.push("Confirmed manually".into());
            return Some(CarbonTypingInfo {
                kind: manual,
                manual: true,
                evidence,
                caution,
            });
        }
        auto.map(|a| CarbonTypingInfo {
            kind: a.kind,
            manual: false,
            evidence: a.evidence,
            caution: a.caution,
        })
    }
    /// Convenience wrapper classifying a single ¹³C peak at `ppm`.
    #[cfg(test)]
    pub(crate) fn carbon_typing_for(&self, doc_idx: usize, ppm: f64) -> Option<CarbonTypingInfo> {
        let sources = self.carbon_edit_sources(doc_idx);
        self.carbon_typing_from_sources(doc_idx, ppm, &sources)
    }
    /// Stable palette slot for `doc_idx` derived from its fixed position in `self.stack_order`.
    pub(crate) fn overlay_color_slot(&self, doc_idx: usize) -> usize {
        self.stack_order
            .iter()
            .position(|&i| i == doc_idx)
            .unwrap_or(0)
    }
    /// Synchronize `self.overlays` from `self.stack_order`, pruning invalid, duplicate, or cross-nucleus entries.
    pub(crate) fn prune_overlays(&mut self) {
        let Some(active) = self.docs.get(self.active) else {
            self.stack_order.clear();
            self.overlays.clear();
            return;
        };
        if active.spectrum.axes.len() != 1 {
            self.stack_order.clear();
            self.overlays.clear();
            return;
        }
        let nuc = active.spectrum.axes[0]
            .nucleus
            .trim_start_matches('^')
            .to_owned();
        let mut clean_order = Vec::with_capacity(self.stack_order.len());
        for &idx in &self.stack_order {
            if !clean_order.contains(&idx)
                && let Some(other) = self.docs.get(idx)
                && other.spectrum.axes.len() == 1
                && other.spectrum.axes[0]
                    .nucleus
                    .trim_start_matches('^')
                    .eq_ignore_ascii_case(&nuc)
            {
                clean_order.push(idx);
            }
        }
        let others: Vec<usize> = clean_order
            .iter()
            .copied()
            .filter(|&idx| idx != self.active)
            .collect();
        if others.is_empty() {
            self.stack_order.clear();
            self.overlays.clear();
        } else {
            self.stack_order = clean_order;
            self.overlays = others;
        }
    }
    /// Target 1D document indices for batch processing: active + compared overlays when comparing,
    /// otherwise active + all non-difference same-nucleus 1D peers.
    pub(crate) fn batch_processing_targets(&self) -> Vec<usize> {
        let Some(active) = self.docs.get(self.active) else {
            return Vec::new();
        };
        if active.spectrum.axes.len() != 1 {
            return Vec::new();
        }
        let mut targets = vec![self.active];
        if !self.overlays.is_empty() {
            for &idx in &self.overlays {
                if idx != self.active && !targets.contains(&idx) && idx < self.docs.len() {
                    targets.push(idx);
                }
            }
        } else {
            for idx in self.same_nucleus_1d_peers(self.active) {
                if self.docs[idx].difference.is_none() {
                    targets.push(idx);
                }
            }
        }
        targets
    }
    /// Whether compared spectra in Same Scale mode have differing acquisition scan counts or receiver gains.
    pub(crate) fn stack_acquisition_mismatch(&self) -> bool {
        let Some(active) = self.docs.get(self.active) else {
            return false;
        };
        self.overlays.iter().any(|&i| {
            self.docs.get(i).is_some_and(|other| {
                active
                    .raw
                    .scans
                    .zip(other.raw.scans)
                    .is_some_and(|(a, b)| a != b)
                    || active
                        .raw
                        .receiver_gain
                        .zip(other.raw.receiver_gain)
                        .is_some_and(|(a, b)| (a - b).abs() > 1e-6)
            })
        })
    }
    pub(crate) fn apply_study(&mut self, study: crate::project::RestoredStudy) {
        let count = study.docs.len();
        self.cancel();
        if (!self.demo && !self.docs.is_empty()) || !self.snapshots.is_empty() {
            self.checkpoint("open study");
        } else {
            self.snapshots.clear();
            self.redos.clear();
        }
        self.simulation = Default::default();
        self.docs = study.docs;
        self.active = 0;
        self.demo = false;
        self.zooms.clear();
        self.errors.clear();
        self.results = None;
        self.closed = false;
        self.formula = study.formula;
        self.assign_mode = false;
        self.status.clear();
        let saved_manual: Vec<Vec<ManualAssignment>> = self
            .docs
            .iter_mut()
            .map(|d| std::mem::take(&mut d.manual_assignments))
            .collect();
        self.set_structure(study.source);
        let structure_note = std::mem::take(&mut self.status);
        let mut dropped_manual = 0usize;
        for (doc, entries) in self.docs.iter_mut().zip(saved_manual) {
            if let Some(m) = &self.molecule {
                let tol = doc.annotation_tol();
                let y_tol = doc.indirect_annotation_tol();
                let one = doc.spectrum.axes.len() == 1;
                let is_proton = one && doc.spectrum.axes[0].nucleus == "1H";
                for e in entries {
                    let Some(atom_id) = m.canonical_assignment_atom(e.atom_id) else {
                        dropped_manual += 1;
                        continue;
                    };
                    if doc.validate_manual_atom(m, atom_id).is_err() {
                        dropped_manual += 1;
                        continue;
                    }
                    let Some((anchor, indirect)) =
                        doc.resolvable_manual_target(e.ppm, e.indirect_ppm)
                    else {
                        dropped_manual += 1;
                        continue;
                    };
                    if one && doc.signal_tag(anchor).is_some() {
                        dropped_manual += 1;
                        continue;
                    }
                    let duplicate = doc.manual_assignments.iter().any(|existing| {
                        existing.atom_id == atom_id
                            && match (existing.indirect_ppm, indirect) {
                                (Some(ey), Some(y)) => {
                                    (existing.ppm - anchor).abs() <= tol && (ey - y).abs() <= y_tol
                                }
                                (None, None) => (existing.ppm - anchor).abs() <= tol,
                                _ => false,
                            }
                    });
                    if duplicate {
                        dropped_manual += 1;
                        continue;
                    }
                    if one {
                        let existing_count = doc
                            .manual_assignments
                            .iter()
                            .filter(|existing| {
                                existing.atom_id == atom_id && existing.indirect_ppm.is_none()
                            })
                            .count();
                        let max_allowed = if is_proton && m.is_ch2(atom_id) { 2 } else { 1 };
                        if existing_count >= max_allowed {
                            dropped_manual += 1;
                            continue;
                        }
                    }
                    doc.manual_assignments.push(ManualAssignment {
                        ppm: anchor,
                        indirect_ppm: indirect,
                        atom_id,
                    });
                }
            } else if !entries.is_empty() {
                dropped_manual += entries.len();
            }
        }
        self.select(study.active);
        if !study.overlays.is_empty() {
            self.stack_order = std::iter::once(study.active)
                .chain(study.overlays)
                .collect();
        } else {
            self.stack_order.clear();
        }
        self.stack = study.stack.clamped();
        self.prune_overlays();
        self.tab = if self.molecule.is_some() {
            Tab::Structure
        } else if count > 1 {
            Tab::Experiments
        } else {
            Tab::Structure
        };
        let noun = if count == 1 {
            "experiment"
        } else {
            "experiments"
        };
        let mut status = format!("Opened study · {count} {noun}");
        if !structure_note.is_empty() {
            status.push_str(" · ");
            status.push_str(&structure_note);
        }
        for note in study.notes {
            status.push_str(" · ");
            status.push_str(&note);
        }
        if dropped_manual == 1 {
            status.push_str(" · 1 invalid or duplicate manual assignment ignored");
        } else if dropped_manual > 1 {
            status.push_str(&format!(
                " · {dropped_manual} invalid or duplicate manual assignments ignored"
            ));
        }
        self.status = status;
    }

    fn toggle_manual_assignment(&mut self, clicked_id: u64) {
        let Some(m) = &self.molecule else {
            self.assign_mode = false;
            return;
        };
        let Some(atom_id) = m.canonical_assignment_atom(clicked_id) else {
            return;
        };
        let Some(atom) = m.atoms.iter().find(|a| a.id == atom_id) else {
            return;
        };
        let is_ch2 = m.is_ch2(atom_id);
        let name = format!("{}{atom_id}", atom.element);

        let Some(d) = self.docs.get(self.active) else {
            self.assign_mode = false;
            return;
        };
        let one = d.spectrum.axes.len() == 1;
        let Some(sel) = self.selected else {
            self.assign_mode = one;
            self.status = "Select an observed signal first.".into();
            return;
        };
        let Some((anchor, indirect)) =
            d.resolvable_manual_target(sel, if one { None } else { self.indirect_selected })
        else {
            self.assign_mode = one;
            self.status = if one {
                "Select an observed signal or picked peak before assigning.".into()
            } else {
                "Select a picked cross-peak before assigning.".into()
            };
            return;
        };
        let tol = d.annotation_tol();
        let y_tol = d.indirect_annotation_tol();
        let nucleus = d.spectrum.axes[0].nucleus.clone();

        if one && let Some(tag) = d.signal_tag(anchor) {
            self.assign_mode = false;
            self.status = format!(
                "Signal at {anchor:.3} ppm is tagged {}. Set it back to Analyte before assigning.",
                tag.label()
            );
            return;
        }
        if let Err(msg) = d.validate_manual_atom(m, atom_id) {
            self.status = msg;
            return;
        }

        let same_entry = |e: &ManualAssignment| {
            e.atom_id == atom_id
                && match (e.indirect_ppm, indirect) {
                    (Some(my), Some(y)) => (e.ppm - anchor).abs() <= tol && (my - y).abs() <= y_tol,
                    (None, None) => (e.ppm - anchor).abs() <= tol,
                    _ => false,
                }
        };
        if d.manual_assignments.iter().any(same_entry) {
            self.checkpoint("manual assignment");
            let d = &mut self.docs[self.active];
            d.manual_assignments.retain(|e| !same_entry(e));
            self.status = match indirect {
                Some(y) => format!("Unassigned {name} from {anchor:.3} / {y:.3} ppm"),
                None => format!("Unassigned {name} from {anchor:.3} ppm"),
            };
            self.atom = self
                .selected
                .and_then(|p| self.linked_site(&self.docs[self.active], p, self.indirect_selected));
            self.cache.clear();
            return;
        }

        let mut moved_from: Option<f64> = None;
        let mut pair_count = 1usize;
        if one {
            let existing: Vec<f64> = d
                .manual_assignments
                .iter()
                .filter(|e| e.atom_id == atom_id && e.indirect_ppm.is_none())
                .map(|e| e.ppm)
                .collect();
            if nucleus == "1H" && is_ch2 {
                if existing.len() >= 2 {
                    self.status = format!(
                        "{name} already has two diastereotopic ¹H shifts (a/b). Clear one before assigning another."
                    );
                    return;
                }
                pair_count = existing.len() + 1;
            } else if let Some(&prev) = existing.first() {
                moved_from = Some(prev);
            }
        }

        self.checkpoint("manual assignment");
        let d = &mut self.docs[self.active];
        if one && !(nucleus == "1H" && is_ch2) {
            d.manual_assignments
                .retain(|e| !(e.atom_id == atom_id && e.indirect_ppm.is_none()));
        }
        d.manual_assignments.push(ManualAssignment {
            ppm: anchor,
            indirect_ppm: indirect,
            atom_id,
        });
        self.atom = Some(atom_id);
        self.status = match indirect {
            Some(y) => format!(
                "Assigned {name} to {anchor:.3} / {y:.3} ppm · select another cross-peak or press Esc to finish"
            ),
            None if pair_count == 2 => format!(
                "Assigned diastereotopic {name} (a/b) at {anchor:.3} ppm · press Esc to finish"
            ),
            None if moved_from.is_some() => format!(
                "Reassigned {name} from {:.3} to {anchor:.3} ppm · press Esc to finish",
                moved_from.unwrap()
            ),
            None => format!(
                "Assigned {name} to {anchor:.3} ppm · select another signal or press Esc to finish"
            ),
        };
        self.cache.clear();
    }

    pub fn replace_structure(&mut self, source: String) {
        if source != self.source {
            self.checkpoint("structure change");
            self.set_structure(source);
            if matches!(self.tool, Tool::Integrate | Tool::Pick | Tool::Split) {
                self.tool = Tool::Zoom;
            }
            self.sheet = if self.molecule.is_some()
                && self
                    .docs
                    .get(self.active)
                    .is_some_and(Document::coupling_channel)
            {
                Sheet::Couplings
            } else {
                Sheet::Signals
            };
        }
        self.tab = Tab::Structure;
    }
    fn change_view(&mut self, v: plot::View) {
        let now = iced::time::Instant::now();
        let prev = self.docs[self.active].view;
        if v.x == prev.x && v.y == prev.y && v.gain == prev.gain {
            return;
        }
        let full = v.x == [0., 1.] && v.y == [0., 1.] && v.gain == 1.;
        if full
            || self
                .last_zoom
                .is_none_or(|t| now.duration_since(t).as_millis() > 250)
        {
            if self.zooms.len() >= 60 {
                self.zooms.remove(0);
            }
            self.zooms.push(prev);
        }
        self.last_zoom = (!full).then_some(now);
        self.docs[self.active].view = v;
        self.cache.clear();
    }
    pub(crate) fn site_trace(&self, d: &Document, site: usize) -> Option<Arc<[f64]>> {
        let analysis = d.analysis.as_ref()?;
        let mut trace = self.site_trace.borrow_mut();
        if let Some(last) = &*trace
            && last.site == site
            && std::ptr::eq(last.analysis.as_ptr(), Arc::as_ptr(analysis))
        {
            return Some(last.values.clone());
        }
        let axis = &d.spectrum.axes[0];
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let values: Arc<[f64]> = analysis
            .fit
            .site_projection(site, &ppm, axis.frequency_mhz)
            .ok()?
            .into();
        *trace = Some(SiteTrace {
            analysis: Arc::downgrade(analysis),
            site,
            values: values.clone(),
        });
        Some(values)
    }
    pub fn focus(&self) -> Option<f64> {
        self.hover.map(|(p, _)| p).or(self.selected)
    }
    pub fn focused_atom(&self) -> Option<u64> {
        self.hover_atom
            .or_else(|| self.hover.map_or(self.atom, |(_, id)| id))
    }
    /// One unambiguous picked coordinate on the matching axis, never inferred
    /// from a filename. Show both coordinates so the user can check the link.
    pub fn correlation(&self, d: &Document, x: f64) -> Option<(usize, &process::Peak2D)> {
        let nuc = d.spectrum.axes[0].nucleus.as_str();
        if d.spectrum.axes.len() != 1 || !matches!(nuc, "1H" | "13C") {
            return None;
        }
        let mut hits = self
            .docs
            .iter()
            .enumerate()
            .filter(|(_, doc)| self.is_linked(doc) && doc.hsqc())
            .flat_map(|(i, doc)| {
                doc.cross
                    .iter()
                    .filter(move |c| {
                        if nuc == "13C" {
                            d.carbon_candidate(x, c.y_ppm, doc)
                        } else {
                            (c.x_ppm - x).abs() < 0.015
                        }
                    })
                    .filter(move |c| doc.stronger_neighbor(c.x_ppm, c.y_ppm).is_none())
                    .map(move |p| (i, p))
            });
        let hit = hits.next()?;
        hits.next().is_none().then_some(hit)
    }
    pub fn component_hint(&self, d: &Document) -> Option<String> {
        if d.spectrum.axes[0].nucleus != "1H" || d.spectrum.axes.len() != 1 {
            return None;
        }
        let mut positions = Vec::new();
        for (ppm, _) in d.residual_peaks() {
            if d.origin(ppm) == "Unexplained"
                && d.near_fit(ppm).is_none()
                && let Some((i, c)) = self.correlation(d, ppm)
                && !positions.iter().any(|&(_, j, x)| i == j && x == c.x_ppm)
            {
                positions.push((ppm, i, c.x_ppm));
            }
        }
        (positions.len() >= 2).then(|| {
            format!(
                "Extra HSQC links at {:.3} and {:.3} ppm · check for another form or component.",
                positions[0].0, positions[1].0
            )
        })
    }
    pub fn nearby_residual(&self, d: &Document, x: f64) -> Option<f64> {
        if !d.hsqc() {
            return None;
        }
        self.docs
            .iter()
            .filter(|doc| self.is_linked(doc) && doc.spectrum.axes[0].nucleus == "1H")
            .filter_map(|doc| doc.analysis.as_ref())
            .flat_map(|a| a.fit.unexplained_ppm.iter().copied())
            .filter(|&p| (x - p).abs() < 0.015)
            .min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs()))
    }
    pub fn nearby_1d(&self, d: &Document, x: f64, y: f64) -> Vec<(usize, f64)> {
        if !d.hsqc() {
            return vec![];
        }
        self.docs
            .iter()
            .enumerate()
            .filter(|(_, s)| self.is_linked(s) && s.spectrum.axes.len() == 1)
            .flat_map(|(i, s)| {
                let axis = &s.spectrum.axes[0];
                if axis.nucleus == "13C" {
                    // A single indirect bin can cover several carbon peaks.
                    // Preserve weak alternatives unless they flank another candidate.
                    return s
                        .peaks
                        .iter()
                        .copied()
                        .filter(|p| s.carbon_candidate(*p, y, d))
                        .map(|p| (i, p))
                        .collect::<Vec<_>>();
                }
                if axis.nucleus != "1H" {
                    return vec![];
                }
                let ppm = s
                    .peaks
                    .iter()
                    .copied()
                    .filter(|p| (p - x).abs() < 0.015)
                    .min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs()))
                    .or_else(|| {
                        process::peaks(&s.spectrum, 0.005)
                            .into_iter()
                            .find(|p| (p.ppm - x).abs() < 0.015)
                            .map(|p| p.ppm)
                    });
                ppm.into_iter().map(|p| (i, p)).collect()
            })
            .collect()
    }
    // Only link explicitly included spectra or the bundled matched set. A
    // crowded proton coordinate cannot identify a unique carbon.
    pub fn linked_site(&self, d: &Document, x: f64, y: Option<f64>) -> Option<u64> {
        if self.sheet == Sheet::Assignments
            && d.analysis.is_some()
            && let Some(id) = d.site(x)
        {
            return Some(id);
        }
        if let Some(id) = d.manual_assignments_at(x, y).into_iter().next() {
            return Some(id);
        }
        if d.analysis.is_some() {
            return d.site(x);
        }
        let selected = |s: &&Document| self.is_linked(s);
        let h = if let Some(y) = y
            && d.hsqc()
        {
            if d.stronger_neighbor(x, y).is_some() {
                return None;
            }
            x
        } else if d.spectrum.axes.len() == 1 && d.spectrum.axes[0].nucleus == "13C" {
            let (i, c) = self.correlation(d, x)?;
            if d.shared_carbon_window(c.y_ppm, &self.docs[i]) {
                return None;
            }
            c.x_ppm
        } else {
            return None;
        };
        let mut hits = self
            .docs
            .iter()
            .filter(selected)
            .filter(|doc| doc.spectrum.axes[0].nucleus == "1H")
            .filter_map(|doc| doc.analysis.as_ref())
            .flat_map(|a| {
                a.fit
                    .system
                    .spins
                    .iter()
                    .enumerate()
                    .filter(move |(i, s)| a.fit.support[*i] >= 0.4 && (h - s.ppm).abs() < 0.015)
                    .map(|(i, _)| a.prediction.atom_ids[i][0])
            });
        let id = hits.next()?;
        hits.next().is_none().then_some(id)
    }
    fn linked_pair(&self, id: u64) -> Option<(f64, f64)> {
        let d = self.docs.get(self.active)?;
        let mut matching = d
            .cross
            .iter()
            .filter(|p| self.linked_site(d, p.x_ppm, Some(p.y_ppm)) == Some(id));
        let p = matching.next()?;
        if matching.next().is_none() {
            return Some((p.x_ppm, p.y_ppm));
        }
        // When several adjacent picks share F2, keep the atom linked only
        // if a unique pick is also supported by the measured carbon axis.
        let mut joint = d.cross.iter().filter(|c| {
            self.linked_site(d, c.x_ppm, Some(c.y_ppm)) == Some(id)
                && self
                    .nearby_1d(d, c.x_ppm, c.y_ppm)
                    .iter()
                    .any(|(i, _)| self.docs[*i].spectrum.axes[0].nucleus == "13C")
        });
        let c = joint.next()?;
        joint.next().is_none().then_some((c.x_ppm, c.y_ppm))
    }
    fn position(&self, id: u64) -> Option<f64> {
        let d = self.docs.get(self.active)?;
        let canonical = self
            .molecule
            .as_ref()
            .and_then(|m| m.canonical_assignment_atom(id))
            .unwrap_or(id);
        if d.spectrum.axes.len() == 1 {
            let manual = d.manual_assignments_for_atom(canonical);
            if let Some(first) = manual.iter().find(|e| e.indirect_ppm.is_none()) {
                return Some(first.ppm);
            }
        }
        if let Some(f) = &d.analysis {
            let mut sites = (0..f.prediction.atom_ids.len())
                .filter(|&i| f.prediction.copies(i).any(|c| c.first() == Some(&id)));
            let i = sites.next()?;
            if sites.next().is_some() {
                return self.selected.filter(|&p| d.site(p) == Some(id));
            }
            Some(f.fit.system.spins[i].ppm)
        } else if d.spectrum.axes.len() == 1 {
            if let Some(p) = d
                .peaks
                .iter()
                .find(|&&p| self.linked_site(d, p, None) == Some(id))
            {
                return Some(*p);
            }
            let p = self
                .molecule
                .as_ref()?
                .predict(&d.spectrum.axes[0].nucleus)
                .ok()?;
            Some(p.system.spins[p.spin_for_atom(id)?].ppm)
        } else {
            None
        }
    }
    pub fn set_structure(&mut self, source: String) {
        self.cancel();
        self.simulation = Default::default();
        self.source = source;
        self.structure_part = None;
        self.large_structure = false;
        self.hover = None;
        self.hover_atom = None;
        self.selected = self
            .docs
            .get(self.active)
            .and_then(Document::initial_signal);
        self.indirect_selected = None;
        self.status.clear();
        self.molecule = None;
        self.atom = None;
        self.assign_mode = false;
        let mut cleared_count = false;
        let mut cleared_manual = false;
        for d in &mut self.docs {
            cleared_count |= d.replace_analysis(None);
            d.provisional = None;
            d.coupled.result = None;
            d.parked = Default::default();
            if !d.manual_assignments.is_empty() {
                d.manual_assignments.clear();
                cleared_manual = true;
            }
        }
        self.cache.clear();
        if !self.source.trim().is_empty() {
            match structure::parse(&self.source) {
                Ok(mut m) => {
                    crate::molecule::prepare(&mut m);
                    self.molecule = Some(m);
                    self.status.clear()
                }
                Err(e) => self.status = e,
            }
        }
        if self.status.is_empty() {
            if cleared_count && cleared_manual {
                self.status =
                    "Structure changed · model counts and manual assignments cleared.".into();
            } else if cleared_count {
                self.status =
                    "Structure changed · model counts cleared. Confirm the reference again.".into();
            } else if cleared_manual {
                self.status = "Structure changed · manual assignments cleared.".into();
            }
        }
    }
    pub fn select(&mut self, i: usize) {
        self.isolate_site = false;
        self.cancel();
        if self.active != i {
            if let Some(old) = self.docs.get_mut(self.active) {
                old.parked = std::mem::take(&mut self.simulation);
            }
            self.results = None;
        }
        let prev_active = self.active;
        let same_1d_nucleus = self
            .docs
            .get(prev_active)
            .zip(self.docs.get(i))
            .is_some_and(|(a, b)| {
                a.spectrum.axes.len() == 1
                    && b.spectrum.axes.len() == 1
                    && a.spectrum.axes[0]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case(b.spectrum.axes[0].nucleus.trim_start_matches('^'))
            });
        self.simulation = std::mem::take(&mut self.docs[i].parked);
        self.active = i;
        self.background = false;
        self.blank_scale = "1".into();
        self.fid_start = false;
        self.phase_preview = None;
        self.phase_pivot = None;
        self.component = None;
        if self.tab == Tab::Mixture {
            self.tab = Tab::Structure;
        }
        self.reference.clear();
        self.solvent_filter = self.docs[i].spectrum.solvent.clone();
        self.library_hits = None;
        self.zooms.clear();
        self.last_zoom = None;
        if same_1d_nucleus {
            self.prune_overlays();
        } else {
            self.stack_order.clear();
            self.overlays.clear();
        }
        self.sheet = if self.docs[i].coupled.result.is_some()
            || (self.docs[i].coupling_channel() && self.molecule.is_some())
        {
            Sheet::Couplings
        } else if self.docs[i].mixture.is_some()
            || self.docs[i].provisional.is_some()
            || self.simulation.model.is_some()
            || !self.simulation.edits.is_empty()
        {
            Sheet::Simulation
        } else if self.docs[i].analysis.is_some() {
            Sheet::Assignments
        } else {
            Sheet::Signals
        };
        self.status.clear();
        let d = &self.docs[i];
        self.opts = d.settings.clone();
        self.params = self.processing_fields(d);
        self.atom = None;
        self.hover = None;
        self.selected_volume_2d = None;
        self.hover_atom = None;
        self.selected = self
            .docs
            .get(self.active)
            .and_then(Document::initial_signal);
        self.indirect_selected = None;
        if let Some(c) = d.cross.first() {
            self.selected = Some(c.x_ppm);
            self.indirect_selected = Some(c.y_ppm);
        }
        self.atom = self
            .selected
            .and_then(|p| self.linked_site(d, p, self.indirect_selected));
        self.tool = Tool::Zoom;
        self.j_draft = None;
        self.assign_mode = false;
        self.cache.clear();
    }
    fn cancel(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        platform::cancel_worker(self.job);
        self.job += 1;
        self.busy = None;
        self.pending.clear();
        self.dropped_proton = None;
    }
    fn run(
        &mut self,
        title: &'static str,
        job: impl FnOnce(Arc<AtomicBool>) -> Result<Work> + Send + 'static,
    ) -> Task<Msg> {
        self.cancel();
        self.status.clear();
        self.busy = Some(title);
        self.stop = Arc::new(AtomicBool::new(false));
        let stop = self.stop.clone();
        let id = self.job;
        #[cfg(not(target_arch = "wasm32"))]
        let future = async move {
            let (tx, rx) = iced::futures::channel::oneshot::channel();
            std::thread::spawn(move || {
                let _ = tx.send(job(stop));
            });
            rx.await
                .unwrap_or_else(|_| Err("Background job stopped unexpectedly.".into()))
        };
        #[cfg(target_arch = "wasm32")]
        let future = async move { job(stop) };
        Task::perform(future, move |r| Msg::Finished(id, r))
    }
    fn run_worker(
        &mut self,
        title: &'static str,
        job: renmr::worker::Job,
        finish: impl FnOnce(renmr::worker::JobResult) -> Result<Work> + Send + 'static,
    ) -> Task<Msg> {
        self.cancel();
        self.status.clear();
        self.busy = Some(title);
        self.stop = Arc::new(AtomicBool::new(false));
        let stop = self.stop.clone();
        let id = self.job;
        Task::perform(
            async move {
                let result = platform::run_worker(id, job, stop).await?;
                finish(result)
            },
            move |r| Msg::Finished(id, r),
        )
    }
    fn spectra(&self) -> Vec<Arc<Dataset>> {
        self.docs
            .iter()
            .enumerate()
            .filter(|(i, d)| *i == self.active || d.include)
            .map(|(_, d)| d.spectrum.clone())
            .collect()
    }
    fn reveal_row(&self) -> Task<Msg> {
        use iced::widget::operation::{AbsoluteOffset, scroll_to};
        let d = &self.docs[self.active];
        let row = if d.spectrum.axes.len() == 2 {
            if self.sheet == Sheet::Integrals {
                self.selected_volume_2d.filter(|&i| i < d.volumes_2d.len())
            } else {
                d.cross
                    .iter()
                    .position(|p| {
                        Some(p.x_ppm) == self.selected && Some(p.y_ppm) == self.indirect_selected
                    })
                    .map(|i| i + usize::from(i >= d.secondary_start))
            }
        } else {
            match self.sheet {
                Sheet::Signals if !d.groups.is_empty() => self
                    .selected
                    .and_then(|p| d.measured_group(p))
                    .and_then(|group| d.groups.iter().position(|g| g.ppm == group.ppm)),
                Sheet::Signals | Sheet::Peaks => d
                    .peaks
                    .iter()
                    .filter(|&&p| {
                        self.tool == Tool::Pick
                            || d.origin(p) != "Possible CDCl₃"
                            || Some(p) == d.carbon_solvent()
                    })
                    .position(|&p| Some(p) == self.selected),
                Sheet::Assignments => self.selected.and_then(|p| {
                    let site = d.spin_at(p)?;
                    crate::simulation::site_order(&d.analysis.as_ref()?.prediction)
                        .iter()
                        .position(|&i| i == site)
                }),
                Sheet::Ripples => d
                    .picks
                    .ripples
                    .iter()
                    .skip(d.picks.page * Picks::PAGE_SIZE)
                    .position(|r| Some(r.peak.ppm) == self.selected),
                Sheet::Residual => d
                    .residual_peaks()
                    .iter()
                    .position(|p| Some(p.0) == self.selected),
                Sheet::Integrals => d
                    .regions
                    .iter()
                    .position(|(a, b, _)| Some((a + b) * 0.5) == self.selected),
                Sheet::Simulation | Sheet::Couplings => None,
            }
        };
        let Some(row) = row else {
            return Task::none();
        };
        scroll_to(
            "results-list",
            AbsoluteOffset {
                x: 0.,
                y: (row.saturating_sub(2) * 31) as f32,
            },
        )
    }
    // A folder may contain several experiments. Only fit the active one,
    // once, when first shown. Cancelling must not re-arm it on a switch.
    fn take_dropped_fit(&mut self) -> bool {
        let d = &mut self.docs[self.active];
        std::mem::take(&mut d.fit_on_select)
            && !self.compare
            && d.analysis.is_none()
            && d.mixture.is_none()
            && d.provisional.is_none()
            && self.simulation.model.is_none()
            && self.simulation.edits.is_empty()
            && (self.molecule.is_some() || self.source.trim().is_empty())
    }

    pub fn update(&mut self, msg: Msg) -> Task<Msg> {
        let dropped = matches!(msg, Msg::Dropped(_));
        // A fit completing after a manual change would consume the new
        // draft as if it had been part of the previous worker input.
        if matches!(self.busy, Some(ASSIGNING | REFINING | FRAGMENT_SEARCH))
            && matches!(
                msg,
                Msg::EditStart(..)
                    | Msg::BeginAssignments
                    | Msg::ToggleAssignMode
                    | Msg::UseAssignments { .. }
                    | Msg::ToggleStartLock(_)
                    | Msg::Pin(_)
                    | Msg::ResetStart
                    | Msg::SplitSite(_)
                    | Msg::JoinSite(_)
                    | Msg::RemoveCoupling(_)
                    | Msg::AddSatellite(..)
                    | Msg::RemoveSatellite(_)
                    | Msg::AddCoupling(..)
                    | Msg::ResetModel
            )
        {
            self.cancel();
        }
        if !matches!(
            msg,
            Msg::OpenMenu(_)
                | Msg::Hover(..)
                | Msg::Plot(plot::Action::Hover(_))
                | Msg::Shortcut(..)
                | Msg::Escape
        ) {
            self.menu = None;
        }
        match msg {
            Msg::Shortcut(key, mods) => {
                use iced::keyboard::{Key, key::Named};
                if matches!(key, Key::Named(Named::Escape)) {
                    return self.update(Msg::Escape);
                }
                // A wasm build cannot use the target OS to detect a Mac keyboard.
                let command = mods.command() || (cfg!(target_arch = "wasm32") && mods.logo());
                if let Key::Character(ref k) = key {
                    if command && k.eq_ignore_ascii_case("o") {
                        return self.update(Msg::Pick(mods.shift()));
                    }
                    if command && k.eq_ignore_ascii_case("z") {
                        return self.update(if mods.shift() {
                            Msg::Redo
                        } else {
                            Msg::Restore
                        });
                    }
                    if mods.control() && k.eq_ignore_ascii_case("y") {
                        return self.update(Msg::Redo);
                    }
                }
                if self.docs.is_empty() {
                    return Task::none();
                }
                let action = match key.as_ref() {
                    Key::Character(k) if command => match k.to_ascii_lowercase().as_str() {
                        #[cfg(not(target_arch = "wasm32"))]
                        "v" => {
                            if self.tab == Tab::Si && !self.closed {
                                Msg::PasteSiCheck
                            } else {
                                Msg::Paste
                            }
                        }
                        "s" => Msg::Export(true),
                        "b" => Msg::Panel,
                        "enter" => Msg::Fit,
                        _ => return Task::none(),
                    },
                    Key::Named(Named::Enter) if command => Msg::Fit,
                    Key::Named(Named::Delete | Named::Backspace) if !command => {
                        let d = &self.docs[self.active];
                        if d.spectrum.axes.len() == 2 {
                            if (self.tool == Tool::Integrate || self.sheet == Sheet::Integrals)
                                && let Some(i) = self.selected_volume_2d
                                && i < d.volumes_2d.len()
                            {
                                Msg::RemoveVolume2D(i)
                            } else {
                                return Task::none();
                            }
                        } else {
                            let Some(ppm) = self.selected else {
                                return Task::none();
                            };
                            match self.tool {
                                Tool::Pick => Msg::DeletePeak(ppm),
                                Tool::Integrate | Tool::Split => {
                                    let Some(i) = d.region_at(ppm) else {
                                        return Task::none();
                                    };
                                    Msg::RemoveRegion(i)
                                }
                                _ => return Task::none(),
                            }
                        }
                    }
                    Key::Named(Named::ArrowDown) => Msg::Step(1),
                    Key::Named(Named::ArrowUp) => Msg::Step(-1),
                    Key::Character(k) if !mods.alt() => match k.to_ascii_lowercase().as_str() {
                        "z" => Msg::Zoom,
                        "h" => Msg::Pan,
                        "i" => Msg::Integration,
                        "f" => Msg::Plot(plot::Action::View(Default::default())),
                        "p" | "k" => Msg::PeakPicking,
                        "j" => Msg::Sheet(Sheet::Signals),
                        "a" => Msg::Tab(Tab::Structure),
                        "b" => Msg::Tab(Tab::Process),
                        "r" => Msg::Tab(Tab::Reference),
                        "?" => Msg::Tab(Tab::Help),
                        "/" if mods.shift() => Msg::Tab(Tab::Help),
                        "[" => Msg::Gain(1. / 1.4),
                        "]" => Msg::Gain(1.4),
                        "," => Msg::BackView,
                        _ => return Task::none(),
                    },
                    _ => return Task::none(),
                };
                return self.update(action);
            }
            Msg::Escape => {
                if self.menu.take().is_some() {
                    return Task::none();
                }
                if self.busy.is_some() {
                    return self.update(Msg::Cancel);
                }
                if self.assign_mode {
                    self.assign_mode = false;
                    self.status.clear();
                    self.cache.clear();
                    return Task::none();
                }
                if self.tool != Tool::Zoom {
                    return self.update(Msg::Zoom);
                }
                self.tab = Tab::Structure;
                self.phase_preview = None;
                self.cache.clear();
                self.status.clear();
            }
            Msg::EditDrawing => {}
            Msg::OpenMenu(m) => self.menu = if self.menu == m { None } else { m },
            Msg::Panel => self.closed = !self.closed,
            Msg::Collapse => self.sheet_hidden = !self.sheet_hidden,
            Msg::Sheet(sheet) => {
                if self.docs[self.active].spectrum.axes.len() == 2 {
                    match sheet {
                        Sheet::Signals => {
                            if self.tool == Tool::Integrate {
                                self.tool = Tool::Zoom;
                            }
                            self.selected_volume_2d = None;
                            self.sheet = Sheet::Signals;
                            self.sheet_hidden = false;
                            self.cache.clear();
                        }
                        Sheet::Integrals => {
                            if self.tool == Tool::Integrate {
                                self.sheet = Sheet::Integrals;
                                self.sheet_hidden = false;
                                return Task::none();
                            }
                            return self.update(Msg::Integration);
                        }
                        _ => {}
                    }
                    return Task::none();
                }
                let d = &self.docs[self.active];
                if sheet == Sheet::Integrals {
                    if self.tool == Tool::Integrate {
                        self.sheet_hidden = false;
                        return Task::none();
                    }
                    return self.update(Msg::Integration);
                }
                let sheet = if sheet == Sheet::Signals && d.spectrum.axes[0].nucleus != "1H" {
                    Sheet::Peaks
                } else {
                    sheet
                };
                if (self.tool == Tool::Pick && sheet != Sheet::Peaks)
                    || matches!(self.tool, Tool::Integrate | Tool::Split)
                {
                    self.tool = Tool::Zoom;
                }
                if sheet == Sheet::Simulation && self.docs[self.active].mixture.is_some() {
                    self.tab = Tab::Mixture;
                    self.phase_preview = None;
                } else if self.tab == Tab::Mixture {
                    self.tab = Tab::Structure;
                }
                if self.sheet == Sheet::Integrals {
                    self.selected = self.selected.and_then(|p| d.range_target(p, sheet));
                    self.atom = self.selected.and_then(|p| self.linked_site(d, p, None));
                } else if self.sheet == Sheet::Peaks && sheet == Sheet::Signals {
                    self.selected = self
                        .selected
                        .and_then(|p| d.measured_group(p))
                        .map(|g| g.ppm);
                    self.atom = self.selected.and_then(|p| self.linked_site(d, p, None));
                } else if sheet == Sheet::Peaks
                    && self.selected.is_some_and(|p| !d.peaks.contains(&p))
                {
                    self.selected = None;
                    self.atom = None;
                }
                self.sheet = sheet;
                if !matches!(sheet, Sheet::Signals | Sheet::Peaks) {
                    self.assign_mode = false;
                }
                if sheet == Sheet::Ripples {
                    let picks = &self.docs[self.active].picks;
                    self.selected = picks
                        .ripples
                        .get(picks.page * Picks::PAGE_SIZE)
                        .map(|r| r.peak.ppm);
                    self.atom = None;
                }
                self.sheet_hidden = false;
                self.hover = None;
                self.cache.clear();
            }
            Msg::Overlay(i) => {
                if i == self.active || i >= self.docs.len() {
                    return Task::none();
                }
                let active = &self.docs[self.active];
                let other = &self.docs[i];
                if active.spectrum.axes.len() != 1
                    || other.spectrum.axes.len() != 1
                    || !active.spectrum.axes[0]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case(
                            other.spectrum.axes[0].nucleus.trim_start_matches('^'),
                        )
                {
                    return Task::none();
                }
                if self.stack_order.is_empty() {
                    self.stack_order = vec![self.active, i];
                } else if let Some(pos) = self.stack_order.iter().position(|&idx| idx == i) {
                    self.stack_order.remove(pos);
                } else {
                    if !self.stack_order.contains(&self.active) {
                        self.stack_order.insert(0, self.active);
                    }
                    self.stack_order.push(i);
                }
                self.prune_overlays();
                self.cache.clear();
            }
            Msg::StackAllSameNucleus => {
                let peers = self.same_nucleus_1d_peers(self.active);
                if peers.is_empty() {
                    return Task::none();
                }
                let all_present = peers.iter().all(|p| self.overlays.contains(p));
                if all_present {
                    self.stack_order.clear();
                    self.overlays.clear();
                    self.status = "Cleared spectrum comparison".into();
                } else {
                    let mut ordered = Vec::with_capacity(1 + peers.len());
                    ordered.push(self.active);
                    ordered.extend(peers);
                    ordered.sort_unstable();
                    self.stack_order = ordered;
                    self.prune_overlays();
                    if self.stack.mode == StackMode::Overlay && self.overlays.len() >= 2 {
                        self.stack.mode = StackMode::Vertical;
                    }
                    self.status = format!(
                        "Comparing {} {} spectra ({})",
                        1 + self.overlays.len(),
                        self.docs[self.active].label(),
                        self.stack.mode.label().to_ascii_lowercase()
                    );
                }
                self.cache.clear();
            }
            Msg::ClearOverlays => {
                if !self.overlays.is_empty() || !self.stack_order.is_empty() {
                    self.stack_order.clear();
                    self.overlays.clear();
                    self.status.clear();
                    self.cache.clear();
                }
            }
            Msg::StackMode(mode) => {
                self.stack.mode = mode;
                self.cache.clear();
            }
            Msg::StackScale(scale) => {
                if self
                    .docs
                    .get(self.active)
                    .is_some_and(|d| d.difference.is_some())
                    && scale != StackScale::TrueScale
                {
                    return Task::none();
                }
                self.stack.scale = scale;
                self.cache.clear();
            }
            Msg::StackSpacing(spacing) => {
                self.stack.spacing = spacing.clamp(20, 120);
                self.cache.clear();
            }
            Msg::StackStagger(stagger) => {
                self.stack.stagger = stagger.clamp(0, 35);
                self.cache.clear();
            }
            Msg::BatchApplyProcessing => {
                let d = &self.docs[self.active];
                if d.spectrum.axes.len() != 1 {
                    return Task::none();
                }
                let targets = self.batch_processing_targets();
                if targets.len() <= 1 {
                    self.status = "No other matching 1D spectra to process.".into();
                    return Task::none();
                }
                let base_opts = match self.processing_options(d) {
                    Ok(options) => options,
                    Err(message) => {
                        self.status = message.into();
                        return Task::none();
                    }
                };
                let active_applied = d.settings.clone();
                let active_raw = !d.raw.processed;
                let mut jobs: Vec<(usize, String, String, Arc<Dataset>, Options)> = Vec::new();
                let mut unchanged = 0_usize;
                for idx in targets {
                    let target = &self.docs[idx];
                    let opts = if idx == self.active {
                        base_opts.clone()
                    } else {
                        options_for_target(&base_opts, &active_applied, active_raw, target)
                    };
                    if opts == target.settings {
                        unchanged += 1;
                    } else {
                        jobs.push((
                            idx,
                            target.name.clone(),
                            self.trace_label_for(idx),
                            target.raw.clone(),
                            opts,
                        ));
                    }
                }
                if jobs.is_empty() {
                    self.phase_preview = None;
                    self.cache.clear();
                    self.status = "Settings already applied to all target spectra".into();
                    return Task::none();
                }
                return self.run("Batch processing", move |stop| {
                    let mut updated = Vec::with_capacity(jobs.len());
                    let mut failed = Vec::new();
                    for (idx, name, label, raw, opts) in jobs {
                        if stop.load(Ordering::Relaxed) {
                            return Err("Batch processing cancelled.".into());
                        }
                        match Document::new(name, raw, opts) {
                            Ok(doc) => updated.push((idx, doc)),
                            Err(_) => failed.push(label),
                        }
                    }
                    Ok(Work::BatchProcess(updated, unchanged, failed))
                });
            }
            Msg::Zoom | Msg::Pan => {
                self.tool = if matches!(msg, Msg::Zoom) {
                    Tool::Zoom
                } else {
                    Tool::Pan
                };
                self.status.clear();
                self.cache.clear();
            }
            Msg::BackView => {
                self.last_zoom = None;
                if let Some(v) = self.zooms.pop() {
                    self.docs[self.active].view = v;
                    self.cache.clear();
                }
            }
            Msg::Restore => return self.restore_edit(false),
            Msg::Redo => return self.restore_edit(true),
            Msg::Hover(p, id) => {
                self.hover_atom = id;
                if self.assign_mode && p.is_none() {
                    if self.hover.take().is_some() {
                        self.cache.clear();
                    }
                    return Task::none();
                }
                self.hover = p.or_else(|| self.position(id?)).map(|ppm| {
                    (
                        ppm,
                        if matches!(self.sheet, Sheet::Integrals | Sheet::Ripples) {
                            None
                        } else {
                            id.or_else(|| self.linked_site(&self.docs[self.active], ppm, None))
                        },
                    )
                });
                self.cache.clear();
            }
            Msg::Step(delta) => {
                let d = &self.docs[self.active];
                if d.spectrum.axes.len() == 2 && self.sheet == Sheet::Integrals {
                    if !d.volumes_2d.is_empty() {
                        let i = self
                            .selected_volume_2d
                            .filter(|&k| k < d.volumes_2d.len())
                            .map_or(0, |k| {
                                (k as i32 + delta).rem_euclid(d.volumes_2d.len() as i32) as usize
                            });
                        let _ = self.update(Msg::SelectVolume2D(i));
                        return self.reveal_row();
                    }
                    return Task::none();
                }
                if !d.cross.is_empty() {
                    let i = d
                        .cross
                        .iter()
                        .position(|c| {
                            Some(c.x_ppm) == self.selected
                                && Some(c.y_ppm) == self.indirect_selected
                        })
                        .map_or(0, |i| {
                            (i as i32 + delta).rem_euclid(d.cross.len() as i32) as usize
                        });
                    let c = &d.cross[i];
                    let _ = self.update(Msg::Plot(plot::Action::CrossPeak(c.x_ppm, c.y_ppm)));
                    return self.reveal_row();
                }
                if self.sheet == Sheet::Assignments
                    && d.analysis.is_none()
                    && let Some(m) = &self.molecule
                    && let Ok(pred) = m.predict(&d.spectrum.axes[0].nucleus)
                    && !pred.atom_ids.is_empty()
                {
                    let mut unique_parents: Vec<u64> = Vec::new();
                    for ids in &pred.atom_ids {
                        if let Some(&p) = ids.first()
                            && !unique_parents.contains(&p)
                        {
                            unique_parents.push(p);
                        }
                    }
                    if !unique_parents.is_empty() {
                        let i = unique_parents
                            .iter()
                            .position(|&id| Some(id) == self.atom)
                            .map_or(0, |i| {
                                (i as i32 + delta).rem_euclid(unique_parents.len() as i32) as usize
                            });
                        return self.update(Msg::Atom(unique_parents[i]));
                    }
                }
                let locations: Vec<_> = match self.sheet {
                    Sheet::Signals if !d.groups.is_empty() => {
                        d.groups.iter().map(|g| g.ppm).collect()
                    }
                    Sheet::Assignments => d
                        .analysis
                        .iter()
                        .flat_map(|a| {
                            crate::simulation::site_order(&a.prediction)
                                .into_iter()
                                .map(|i| a.fit.system.spins[i].ppm)
                        })
                        .collect(),
                    Sheet::Ripples => d
                        .picks
                        .ripples
                        .iter()
                        .skip(d.picks.page * Picks::PAGE_SIZE)
                        .take(Picks::PAGE_SIZE)
                        .map(|r| r.peak.ppm)
                        .collect(),
                    Sheet::Residual => d.residual_peaks().into_iter().map(|p| p.0).collect(),
                    Sheet::Integrals => d.regions.iter().map(|(a, b, _)| (a + b) * 0.5).collect(),
                    _ => d
                        .peaks
                        .iter()
                        .copied()
                        .filter(|&p| {
                            self.tool == Tool::Pick
                                || d.origin(p) != "Possible CDCl₃"
                                || Some(p) == d.carbon_solvent()
                        })
                        .collect(),
                };
                if !locations.is_empty() {
                    let selected = if self.sheet == Sheet::Signals {
                        self.selected.map(|p| d.manual_anchor_1d(p))
                    } else {
                        self.selected
                    };
                    let i = locations
                        .iter()
                        .position(|&p| Some(p) == selected)
                        .map_or(0, |i| {
                            (i as i32 + delta).rem_euclid(locations.len() as i32) as usize
                        });
                    let _ = self.update(Msg::Plot(plot::Action::Select(locations[i])));
                    return self.reveal_row();
                }
            }
            Msg::Reference(s) => self.reference = s,
            Msg::SolventFilter(s) => self.solvent_filter = s,
            Msg::SeeComponent(i) => {
                if self.component == Some(i) {
                    self.component = None;
                    self.cache.clear();
                } else if let Some(peak) = self.docs[self.active]
                    .mixture
                    .as_ref()
                    .and_then(|m| m.fit.components.get(i))
                    .and_then(|c| c.trace.as_ref())
                    .and_then(|t| {
                        t.iter()
                            .enumerate()
                            .max_by(|a, b| a.1.total_cmp(b.1))
                            .map(|(j, _)| j)
                    })
                {
                    self.hide_simulation = false;
                    self.component = Some(i);
                    self.tab = Tab::Mixture;
                    self.phase_preview = None;
                    return self.update(Msg::Inspect(
                        self.docs[self.active].spectrum.axes[0].ppm(peak),
                    ));
                }
            }
            Msg::SeeDifference(ppm) => {
                self.component = None;
                self.hide_residual = false;
                self.hide_simulation = false;
                return self.update(Msg::Inspect(ppm));
            }
            Msg::ToggleIsolatedLines => {
                let d = &self.docs[self.active];
                if !d.proton_absorption() || self.busy.is_some() {
                    return Task::none();
                }
                if d.isolated.is_some() {
                    self.docs[self.active].isolated = None;
                    self.status = "Showing the original fit and residual.".into();
                } else {
                    let Some(base) = d
                        .mixture
                        .as_ref()
                        .map(|m| &m.fit.simulated)
                        .or_else(|| d.analysis.as_ref().map(|a| &a.fit.simulated))
                        .or_else(|| d.provisional.as_ref().map(|p| &p.simulated))
                    else {
                        return Task::none();
                    };
                    match spin::review_isolated_lines(&d.spectrum, base) {
                        Ok(r) if r.lines.is_empty() => {
                            self.status = "No isolated extra lines passed the shape check.".into();
                            return Task::none();
                        }
                        Ok(r) => {
                            self.status = format!(
                                "Unassigned lines added to the overlay · {:.2}% combined residual. Original fit unchanged.",
                                100. * r.relative_error
                            );
                            self.docs[self.active].isolated = Some(Arc::new(r));
                            self.sheet = Sheet::Simulation;
                            self.hide_simulation = false;
                            self.hide_residual = false;
                        }
                        Err(e) => {
                            self.status = e;
                            return Task::none();
                        }
                    }
                }
                self.cache.clear();
            }
            Msg::RefitMixture | Msg::ToggleProfileDrift => {
                let source = if matches!(msg, Msg::ToggleProfileDrift) {
                    let Some(m) = self.docs[self.active].mixture.as_ref() else {
                        return Task::none();
                    };
                    match m.reference_json(!m.refine_profiles) {
                        Ok(data) => Some(Arc::new(data)),
                        Err(e) => {
                            self.status = e.to_string();
                            return Task::none();
                        }
                    }
                } else {
                    self.spin_library.clone()
                };
                if let Some(bytes) = source {
                    let spectrum =
                        renmr::worker::DatasetWire::from_dataset(&self.docs[self.active].spectrum);
                    let library = bytes.as_ref().clone();
                    return self.run_worker(
                        "Refitting reference mixture",
                        renmr::worker::Job::FitMixture { library, spectrum },
                        move |res| match res {
                            renmr::worker::JobResult::FitMixture(fit) => {
                                Ok(Work::Mixture(Arc::new(*fit), bytes))
                            }
                            _ => Err("Unexpected background worker result.".into()),
                        },
                    );
                }
            }
            Msg::ClearMixture => {
                self.docs[self.active].isolated = None;
                self.docs[self.active].mixture = None;
                self.component = None;
                self.status.clear();
                if self.tab == Tab::Mixture {
                    self.tab = Tab::Structure
                }
                self.cache.clear();
            }
            Msg::PickReferenceFile => {
                return Task::perform(platform::pick(false), Msg::ReferenceFile);
            }
            Msg::ReferenceFile(Err(e)) => self.status = e,
            Msg::ReferenceFile(Ok(mut files)) => {
                if files.is_empty() || self.docs.is_empty() {
                    return Task::none();
                }
                if files.len() != 1 {
                    self.status =
                        "Select one local spin library (.json), peak table (.tsv) or nmrshiftdb2 export (.sd or .sdf)"
                            .into();
                    return Task::none();
                }
                let (path, bytes) = files.pop().unwrap();
                let ext = path
                    .rsplit('.')
                    .next()
                    .unwrap_or_default()
                    .to_ascii_lowercase();
                if !matches!(ext.as_str(), "sd" | "sdf" | "tsv" | "json") {
                    self.status =
                        "Use a .json spin library, .tsv peak table or nmrshiftdb2 .sd export with spectra".into();
                    return Task::none();
                }
                let d = &self.docs[self.active];
                let nucleus = d.spectrum.axes[0].nucleus.clone();
                let observed: Vec<_> = if nucleus == "1H" && !d.groups.is_empty() {
                    d.groups.iter().map(|g| g.ppm).collect()
                } else {
                    d.peaks.clone()
                };
                let table = ext == "tsv";
                let mixture = ext == "json";
                let spectrum = d.spectrum.clone();
                if !table && !mixture {
                    self.library_hits = None;
                }
                if mixture {
                    let source = if cfg!(target_arch = "wasm32") || !bytes.is_empty() {
                        bytes
                    } else {
                        match std::fs::read(&path) {
                            Ok(data) => data,
                            Err(e) => {
                                self.status = e.to_string();
                                return Task::none();
                            }
                        }
                    };
                    let saved = Arc::new(source.clone());
                    let wire = renmr::worker::DatasetWire::from_dataset(&spectrum);
                    return self.run_worker(
                        "Fitting reference mixture",
                        renmr::worker::Job::FitMixture {
                            library: source,
                            spectrum: wire,
                        },
                        move |res| match res {
                            renmr::worker::JobResult::FitMixture(fit) => {
                                Ok(Work::Mixture(Arc::new(*fit), saved))
                            }
                            _ => Err("Unexpected background worker result.".into()),
                        },
                    );
                }
                return self.run(
                    if table {
                        "Reading peak table"
                    } else {
                        "Searching nmrshiftdb2"
                    },
                    move |_| {
                        use std::io::{BufRead, Read};
                        let mut reader: Box<dyn BufRead> =
                            if cfg!(target_arch = "wasm32") || !bytes.is_empty() {
                                Box::new(std::io::Cursor::new(bytes))
                            } else {
                                Box::new(std::io::BufReader::new(
                                    std::fs::File::open(path).map_err(|e| e.to_string())?,
                                ))
                            };
                        if table {
                            let mut text = String::new();
                            reader
                                .read_to_string(&mut text)
                                .map_err(|e| e.to_string())?;
                            renmr::reference::read_table(&text)
                                .map(Arc::new)
                                .map(Work::PeakTable)
                        } else {
                            renmr::shiftdb::search(
                                reader,
                                &nucleus,
                                &observed,
                                reference_tolerance(&nucleus),
                                None,
                                5,
                            )
                            .map(Arc::new)
                            .map(Work::Library)
                        }
                    },
                );
            }
            Msg::DeclareStandard => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                let Some(standard) = d.standard_option() else {
                    return Task::none();
                };
                let Some(line) = process::declared_proton_reference(&d.spectrum, standard) else {
                    self.status =
                        "No clear standard line or offset below 0.005 ppm. Axis unchanged.".into();
                    return Task::none();
                };
                // Stage the measured coordinate using the normal reference
                // controls. Only Set reference can apply an offset.
                self.checkpoint("standard selection");
                self.docs[self.active].marker = Some(ReferenceMarker {
                    standard: line.standard.into(),
                    observed: line.observed_ppm,
                    target: line.target_ppm,
                    evidence: format!("You specified {} as the internal standard.", line.standard),
                    reason: "Use this line only if the sample record confirms the standard.".into(),
                });
                self.status = format!("{} selected for review · axis unchanged", line.standard);
                return self.update(Msg::SolventReference(line.observed_ppm, line.target_ppm));
            }
            Msg::SolventReference(ppm, target) => {
                self.selected = Some(ppm);
                self.reference = target.to_string();
                self.cache.clear();
            }
            Msg::SetReference => {
                if let (Some(ppm), Ok(target)) =
                    (self.selected, self.reference.trim().parse::<f64>())
                    && target.is_finite()
                {
                    let d = &self.docs[self.active];
                    let mut opts = d.settings.clone();
                    if (target - ppm).abs() < 1e-9 {
                        self.status = "Reference unchanged · analysis kept".into();
                        return Task::none();
                    }
                    let marker = d
                        .marker
                        .as_ref()
                        .filter(|m| opts.shift_ppm == 0. && m.observed == ppm && m.target == target)
                        .cloned();
                    opts.shift_ppm += target - ppm;
                    let (name, raw) = (d.name.clone(), d.raw.clone());
                    return self.run("Referencing", move |_| {
                        let mut next = Document::new(name, raw, opts)?;
                        if marker.is_some() {
                            next.marker = marker;
                        }
                        Ok(Work::Process(Box::new(next), false))
                    });
                }
                self.status = "Select a line and enter its reference in ppm".into()
            }
            Msg::ApplyStructure => {
                if let Err(e) = structure::parse(&self.draft) {
                    self.status = e;
                } else {
                    self.replace_structure(self.draft.clone());
                }
            }
            Msg::ClearStructure => self.replace_structure(String::new()),
            Msg::CompareMode(b) => {
                self.compare = b;
                self.results = None;
                if self.choices.is_empty() {
                    self.choices = vec![String::new(), String::new()];
                }
            }
            Msg::Choice(i, s) => {
                self.cancel();
                self.choices[i] = s;
                self.results = None;
            }
            Msg::AddChoice => self.choices.push(String::new()),
            Msg::Pick(folder) => return Task::perform(platform::pick(folder), Msg::Picked),
            Msg::Picked(Ok(files)) | Msg::Dropped(Ok(files)) => {
                if files.is_empty() {
                    return Task::none();
                }
                if self.busy == Some("Opening spectra") {
                    if let Some((source, batch)) = self.pending.back_mut()
                        && *source == dropped
                    {
                        batch.extend(files);
                    } else {
                        self.pending.push_back((dropped, files));
                    }
                } else {
                    return self.run("Opening spectra", move |_| {
                        let mut work = prepare(files)?;
                        if dropped
                            && let Work::Load(docs, errors) = &mut work
                            && errors.is_empty()
                        {
                            for d in docs {
                                d.fit_on_select = d.proton_absorption();
                            }
                        }
                        Ok(work)
                    });
                }
            }
            Msg::NewWorkspace => {
                if self.docs.is_empty() && (self.molecule.is_none() || self.embedded) {
                    return Task::none();
                }
                self.cancel();
                if !self.docs.is_empty() {
                    self.checkpoint("new blank workspace");
                }
                self.docs.clear();
                self.active = 0;
                self.demo = false;
                self.overlays.clear();
                self.stack_order.clear();
                self.stack = StackSettings::default();
                self.selected = None;
                self.indirect_selected = None;
                self.selected_volume_2d = None;
                self.hover = None;
                self.hover_atom = None;
                self.atom = None;
                self.assign_mode = false;
                self.j_draft = None;
                self.phase_preview = None;
                self.results = None;
                self.errors.clear();
                self.compare = false;
                self.choices.clear();
                self.formula.clear();
                self.component = None;
                self.background = false;
                self.si_check_input.clear();
                self.si_checked = false;
                self.tab = Tab::Structure;
                self.sheet = Sheet::Signals;
                self.set_structure(String::new());
                self.cache.clear();
                self.status.clear();
            }
            Msg::Demo if self.demo && !self.docs.is_empty() => {}
            Msg::Demo if self.embedded && self.molecule.is_some() => {}
            Msg::Demo => match example_set() {
                Ok(docs) => {
                    self.cancel();
                    self.checkpoint("open example");
                    self.docs = docs;
                    self.demo = true;
                    self.overlays.clear();
                    self.stack_order.clear();
                    self.stack = StackSettings::default();
                    self.phase_preview = None;
                    self.si_check_input.clear();
                    self.si_checked = false;
                    self.closed = false;
                    self.select(0);
                    self.tab = Tab::Structure;
                    self.set_structure(
                        include_str!("../../../fixtures/bmse000944/bmse000944.mol").into(),
                    );
                    self.status = "Example data  /  BMRB 000944".into();
                    self.results = None;
                    self.errors.clear();
                    self.cache.clear();
                }
                Err(e) => self.status = e,
            },
            Msg::Acquisition => self.acquisition = !self.acquisition,
            Msg::Compare => {
                if self.results.is_none() {
                    self.compare = true;
                    if self.choices.is_empty() {
                        self.choices = vec![
                            if self.source.lines().count() == 1 && !self.source.starts_with('{') {
                                self.source.clone()
                            } else {
                                String::new()
                            },
                            String::new(),
                        ];
                    }
                }
                return self.update(Msg::Tab(Tab::Search));
            }
            Msg::Follow(i, x, y) => {
                self.select(i);
                self.tab = Tab::Structure;
                self.hover = None;
                self.sheet_hidden = false;
                if let Some(y) = y {
                    let _ = self.update(Msg::Plot(plot::Action::CrossPeak(x, y)));
                } else {
                    if !self.docs[i].groups.is_empty() {
                        self.sheet = Sheet::Peaks;
                    }
                    let _ = self.update(Msg::Inspect(x));
                }
                return self.reveal_row();
            }
            Msg::ReviewArea(ppm) => {
                let _ = self.update(Msg::Sheet(Sheet::Signals));
                let _ = self.update(Msg::Plot(plot::Action::Select(ppm)));
                return self.reveal_row();
            }
            Msg::Normalize(p) => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                if d.area_reference == Some(p) {
                    return self.update(Msg::AutoArea);
                }
                if d.signal_tag(p).is_some() {
                    self.status =
                        "Clear the signal tag before using it as the H-count reference.".into();
                    return Task::none();
                }
                let Some(i) = d.groups.iter().position(|g| g.ppm == p && g.area > 0.) else {
                    return Task::none();
                };
                if d.unstable_area(i) {
                    self.status = "Reference area changes sign with the endpoint baseline. Check the limits or choose another signal.".into();
                    return Task::none();
                }
                self.checkpoint("signal reference");
                let d = &mut self.docs[self.active];
                d.reset_area();
                d.area_reference = Some(p);
            }
            Msg::AutoArea => {
                if self
                    .docs
                    .get(self.active)
                    .is_some_and(|d| d.area_reference.is_some() || d.area_calibrated())
                {
                    self.checkpoint("automatic reference");
                    self.docs[self.active].reset_area();
                }
            }
            msg @ (Msg::AreaUnits(_) | Msg::UseModelCount) => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                let n = if let Msg::AreaUnits(n) = msg {
                    n
                } else if let Ok(n) = d.suggested_count() {
                    n
                } else {
                    return Task::none();
                };
                if n == 0 || (d.area_calibrated() && d.area_units == n) {
                    return Task::none();
                }
                let Some((ppm, area)) = d.area_group().map(|g| (g.ppm, g.area)) else {
                    return Task::none();
                };
                self.checkpoint("signal calibration");
                let d = &mut self.docs[self.active];
                d.area_reference = Some(ppm);
                d.area_units = n;
                if matches!(msg, Msg::UseModelCount) {
                    d.area_basis = AreaBasis::Model(area);
                    self.status = format!(
                        "Using the proposed {n} H at {ppm:.3} ppm · verify this reference independently"
                    );
                    return self.update(Msg::Sheet(Sheet::Signals));
                }
                d.area_basis = AreaBasis::Manual(area);
            }
            Msg::ZeroFill(n) => {
                let d = &self.docs[self.active];
                if !d.raw.processed && d.raw.axes.len() == 1 && matches!(n, 1 | 2 | 4 | 8) {
                    self.opts.zero_fill = n;
                }
            }
            Msg::KeepRipple(i) => self.keep_ripple(i),
            Msg::RipplePage(page) => {
                let picks = &mut self.docs[self.active].picks;
                if page < picks.ripples.len().div_ceil(Picks::PAGE_SIZE) {
                    picks.page = page;
                    self.selected = Some(picks.ripples[page * Picks::PAGE_SIZE].peak.ppm);
                    self.hover = None;
                    self.atom = None;
                    self.cache.clear();
                    return self.reveal_row();
                }
            }
            Msg::PickLevel(level) => {
                let d = &mut self.docs[self.active];
                d.pick_percent = level;
                d.repick();
                self.cache.clear();
            }
            Msg::FocusPair(x, y) => {
                let d = &self.docs[self.active];
                let mut v = d.view;
                let window = |i: usize, p: f64| {
                    let a = &d.spectrum.axes[i];
                    let c = (a.ppm(0) - p) / (a.step_ppm() * (a.points - 1) as f64);
                    let span = 0.15;
                    let start = (c - span / 2.).clamp(0., 1. - span);
                    [start, start + span]
                };
                v.x = window(0, x);
                v.y = window(1, y);
                self.last_zoom = None;
                self.change_view(v);
                let _ = self.update(Msg::Plot(plot::Action::CrossPeak(x, y)));
                return self.reveal_row();
            }
            Msg::Switch(i) => {
                if i == self.active {
                    return Task::none();
                }
                let site = self.atom;
                self.select(i);
                if self.take_dropped_fit() {
                    return self.update(Msg::Fit);
                }
                if let Some(id) = site
                    && self.is_linked(&self.docs[i])
                {
                    let d = &self.docs[i];
                    if let Some((x, y)) = self.linked_pair(id) {
                        self.selected = Some(x);
                        self.indirect_selected = Some(y);
                        self.atom = site;
                    } else if d.spectrum.axes.len() == 1
                        && let Some(p) = self.position(id)
                        && self.linked_site(d, p, None) == site
                    {
                        self.atom = site;
                        self.selected = Some(p);
                    }
                }
                if !matches!(
                    self.tab,
                    Tab::Experiments | Tab::Si | Tab::Figure | Tab::Qnmr
                ) {
                    self.tab = if self.docs[i].mixture.is_some() {
                        Tab::Mixture
                    } else {
                        Tab::Structure
                    };
                }
                if self.tab == Tab::Figure && !self.figure_preset_chosen {
                    let preset = if self.docs[i].spectrum.axes.len() >= 2 {
                        crate::figure::SizePreset::Square2D
                    } else {
                        crate::figure::SizePreset::AcsDouble
                    };
                    self.figure_options.apply_preset(preset);
                    self.sync_figure_dim_drafts();
                }
                return self.reveal_row();
            }
            Msg::Tab(t) => {
                if t != Tab::Structure {
                    self.assign_mode = false;
                }
                if t == Tab::Process {
                    self.tool = Tool::Zoom;
                }
                if t == Tab::Edit {
                    self.draft =
                        if self.source.lines().count() == 1 && !self.source.starts_with('{') {
                            self.source.clone()
                        } else {
                            String::new()
                        }
                }
                if t == Tab::Reference {
                    self.reference = String::new()
                }
                if t == Tab::Figure {
                    if !self.figure_preset_chosen
                        && let Some(d) = self.docs.get(self.active)
                    {
                        let preset = if d.spectrum.axes.len() >= 2 {
                            crate::figure::SizePreset::Square2D
                        } else {
                            crate::figure::SizePreset::AcsDouble
                        };
                        self.figure_options.apply_preset(preset);
                        self.sync_figure_dim_drafts();
                    } else if self.figure_width_draft.is_empty()
                        || self.figure_height_draft.is_empty()
                    {
                        self.sync_figure_dim_drafts();
                    }
                }
                self.closed = false;
                self.background = false;
                self.tab = t;
                self.phase_preview = None;
                self.cache.clear();
                self.status.clear();
            }
            Msg::Locate(a) => {
                let _ = self.update(Msg::Plot(a));
                return self.reveal_row();
            }
            Msg::Plot(plot::Action::Pick(..))
            | Msg::ClearPeaks
            | Msg::AutoPeaks
            | Msg::RestoreOmitted(_)
            | Msg::DeletePeak(_) => return self.edit_peaks(msg),
            Msg::Plot(
                plot::Action::Integrate(..) | plot::Action::Resize(..) | plot::Action::Split(_),
            )
            | Msg::RemoveRegion(_)
            | Msg::RegionReference(_)
            | Msg::Units(_)
            | Msg::Clear
            | Msg::ApplySignalRanges
            | Msg::AutoIntegrals => return self.edit_regions(msg),
            Msg::TagSignal(..)
            | Msg::ToggleMultipletEditor
            | Msg::SetMultipletLabel(..)
            | Msg::EditMultipletJ(..)
            | Msg::ApplyMultipletJ(_)
            | Msg::SplitSignal(_)
            | Msg::SplitSignalAt(_)
            | Msg::MergeNextSignal(_)
            | Msg::ResetSignalGrouping => return self.edit_signals(msg),
            Msg::Plot(a) => {
                match a {
                    plot::Action::View(v) => self.change_view(v),
                    plot::Action::Hover(p) => return self.update(Msg::Hover(p, None)),
                    plot::Action::CrossPeak(x, y) => {
                        self.selected = Some(x);
                        self.indirect_selected = Some(y);
                        self.selected_volume_2d = None;
                        self.atom = self.linked_site(&self.docs[self.active], x, Some(y));
                    }
                    plot::Action::Phase(i, value) => {
                        let text = corrections::angle(value);
                        if self.params[i] != text {
                            return self.update(Msg::Parameter(i, text));
                        }
                        return Task::none();
                    }
                    plot::Action::Pivot(p) => return self.update(Msg::PhasePivot(Some(p))),
                    plot::Action::Select(p) => {
                        self.indirect_selected = None;
                        self.selected = Some(p);
                        self.atom = if matches!(self.sheet, Sheet::Integrals | Sheet::Ripples) {
                            None
                        } else {
                            self.linked_site(&self.docs[self.active], p, None)
                        };
                    }
                    plot::Action::Integrate2D(x_ppm, y_ppm) => {
                        let d = &self.docs[self.active];
                        if d.volumes_2d.len() >= MAX_VOLUMES_2D {
                            self.status =
                                format!("Volume box limit reached ({MAX_VOLUMES_2D} boxes).");
                            return Task::none();
                        }
                        if process::integrate_2d(&d.spectrum, x_ppm, y_ppm).is_none() {
                            self.status = "Drag a larger box inside the 2D plane.".into();
                            return Task::none();
                        }
                        self.checkpoint("2D volume integration");
                        if let Some(idx) = self.docs[self.active].add_volume_2d(x_ppm, y_ppm) {
                            let box2d = &self.docs[self.active].volumes_2d[idx];
                            let (cx, cy) = box2d.center();
                            self.selected = Some(cx);
                            self.indirect_selected = Some(cy);
                            self.selected_volume_2d = Some(idx);
                            self.sheet = Sheet::Integrals;
                            self.sheet_hidden = false;
                            self.status = if box2d.mixed_sign {
                                "Added 2D volume box · mixed positive/negative signals inside box"
                                    .into()
                            } else if box2d.border_sensitive {
                                "Added 2D volume box · perimeter offset detected (check bounds)"
                                    .into()
                            } else {
                                format!(
                                    "Added 2D volume box ({} total)",
                                    self.docs[self.active].volumes_2d.len()
                                )
                            };
                        }
                    }
                    plot::Action::SelectVolume2D(idx) => {
                        if let Some(box2d) = self.docs[self.active].volumes_2d.get(idx) {
                            let (cx, cy) = box2d.center();
                            self.selected = Some(cx);
                            self.indirect_selected = Some(cy);
                            self.selected_volume_2d = Some(idx);
                        }
                    }
                    plot::Action::Integrate(..)
                    | plot::Action::Resize(..)
                    | plot::Action::Split(_)
                    | plot::Action::Pick(..) => unreachable!(),
                }
                self.cache.clear()
            }
            Msg::Gain(f) => {
                let v = &mut self.docs[self.active].view;
                v.gain = (v.gain * f).clamp(0.05, 200.);
                self.cache.clear()
            }
            Msg::Integration => self.measuring(Tool::Integrate),
            Msg::SplitIntegral => {
                if self.sheet == Sheet::Integrals && !self.docs[self.active].regions.is_empty() {
                    self.tool = if self.tool == Tool::Split {
                        Tool::Integrate
                    } else {
                        Tool::Split
                    };
                    self.status.clear();
                    self.cache.clear();
                }
            }
            Msg::PeakPicking => self.measuring(Tool::Pick),
            Msg::ShowPeaks => {
                self.hide_labels = !self.hide_labels;
                self.cache.clear()
            }
            Msg::FitOffset(value) => {
                self.fit_offset = value.min(100);
                self.hide_simulation = false;
                self.cache.clear();
            }
            Msg::IsolateSite(only) => self.isolate_site = only,
            Msg::Simulation => {
                self.isolate_site = false;
                self.hide_simulation = !self.hide_simulation;
                self.cache.clear()
            }
            Msg::EditStart(field, value) => {
                self.redos.clear();
                self.simulation.edits.insert(field, value);
                self.simulation.error = None;
            }
            Msg::UseAssignments { .. } | Msg::ToggleStartLock(_) => {
                let (Some(d), Some(molecule)) = (self.docs.get(self.active), &self.molecule) else {
                    return Task::none();
                };
                if d.mixture.is_some() || d.spectrum.axes.len() != 1 {
                    self.status = "Select a single-component 1D spectrum first.".into();
                    return Task::none();
                }
                // Parse every pending value before changing the draft. A failed
                // assignment (including a partial CH₂ split) leaves it untouched.
                let staged = self
                    .simulation
                    .model(molecule, &d.spectrum.axes[0].nucleus, d.analysis.as_deref())
                    .and_then(|mut model| {
                        let message = match msg {
                            Msg::UseAssignments { lock } => {
                                let n = model.apply_assignments(molecule, d, lock)?.len();
                                let action = if lock { " and locked" } else { "" };
                                format!(
                                    "Copied{action} {n} assigned shift{} · review the starts and refine",
                                    if n == 1 { "" } else { "s" }
                                )
                            }
                            Msg::ToggleStartLock(field) => {
                                if model.toggle_lock(field)? {
                                    "Value fixed for the next fit".into()
                                } else {
                                    "Value free to refine".into()
                                }
                            }
                            _ => unreachable!(),
                        };
                        Ok((model, message))
                    });
                match staged {
                    Ok((model, message)) => {
                        self.checkpoint(if matches!(msg, Msg::UseAssignments { .. }) {
                            "assignment starts"
                        } else {
                            "parameter lock"
                        });
                        self.simulation = crate::simulation::Draft {
                            model: Some(model),
                            ..Default::default()
                        };
                        self.sheet = Sheet::Simulation;
                        self.sheet_hidden = false;
                        self.assign_mode = false;
                        self.tool = Tool::Zoom;
                        self.hover = None;
                        self.cache.clear();
                        self.status = message;
                    }
                    Err(e) => {
                        self.status.clone_from(&e);
                        self.simulation.error = Some(e);
                    }
                }
            }
            Msg::ApplySatellites | Msg::TryWeakCoupling => {
                let Some(a) = self.docs[self.active].analysis.as_ref() else {
                    return Task::none();
                };
                let Some(review) = &a.fit.local_review else {
                    return Task::none();
                };
                if !a.can_replay()
                    || self.simulation.model.is_some()
                    || !self.simulation.edits.is_empty()
                    || self.busy.is_some()
                {
                    return Task::none();
                }
                let satellites: Vec<_> = a
                    .fit
                    .satellites
                    .iter()
                    .map(|(pair, _)| pair.clone())
                    .collect();
                // Keep identical starts and windows for comparison to the original fit.
                let mut model = crate::simulation::Model {
                    prediction: a.prediction.clone(),
                    start: a.initial.clone(),
                    local: true,
                    satellites,
                };
                if matches!(msg, Msg::TryWeakCoupling) {
                    let Some(t) = &review.weak_trial else {
                        return Task::none();
                    };
                    if !t.apply(&mut model.start) {
                        return Task::none();
                    }
                    model
                        .prediction
                        .system
                        .couplings
                        .clone_from(&model.start.couplings);
                    model.prediction.warnings.push(format!("Trial coupling between sites {} and {} from a residual screen. Verify independently.",t.a+1,t.b+1));
                } else {
                    if review.suggestions.is_empty() {
                        return Task::none();
                    }
                    model.satellites.extend_from_slice(&review.suggestions);
                    model.prediction.warnings.push("Automatic ¹³C pairs assume a −0.002 ppm midpoint shift. Only the isolated partner calibrates J. Check the offset in Simulation.".into());
                }
                // FitNear captures its own draft. Keep the active draft clean so
                // cancellation and Undo also restore the original suggestions.
                self.simulation.model = Some(model);
                self.simulation.editing = false;
                let task = self.update(Msg::FitNear);
                self.simulation.model = None;
                return task;
            }
            Msg::EditModel => {
                self.simulation.editing = !self.simulation.editing;
                self.simulation.partner = None;
            }
            Msg::ChoosePartner(i) => self.simulation.partner = i,
            Msg::SplitSite(_)
            | Msg::JoinSite(_)
            | Msg::RemoveCoupling(_)
            | Msg::AddSatellite(_, _)
            | Msg::RemoveSatellite(_)
            | Msg::AddCoupling(_, _)
            | Msg::ResetModel => {
                let d = &self.docs[self.active];
                if let Some(molecule) = &self.molecule {
                    match self.simulation.change_model(
                        molecule,
                        &d.spectrum.axes[0].nucleus,
                        d.analysis.as_deref(),
                        msg,
                    ) {
                        Ok(()) => self.redos.clear(),
                        Err(e) => {
                            self.simulation.error = Some(e);
                            self.simulation.editing = false;
                        }
                    }
                }
            }
            Msg::ResetStart => {
                self.redos.clear();
                self.simulation = Default::default();
                self.cache.clear();
            }
            Msg::ShowResidual => {
                self.hide_residual = !self.hide_residual;
                self.cache.clear()
            }
            Msg::ReviewLine(i) => {
                let d = &mut self.docs[self.active];
                if d.line_review.is_some_and(|(r, _)| r == i) {
                    d.line_review = None;
                    self.status = "Line comparison cleared · measured areas unchanged".into();
                } else if let Some(&(hi, lo, _)) = d.regions.get(i) {
                    let result = d.quality.as_ref().and_then(|q| {
                        process::local_line_area(&d.spectrum, &d.picks.lines(), hi, lo, q.noise_sd)
                    });
                    d.line_review = Some((i, result));
                    self.status=if result.is_some() {
                        "One-line estimate · check for overlap. Measured areas and calibration unchanged."
                    }else {
                        "No reliable isolated-line estimate · check noise, resolution, overlap and edges."
                    }.into();
                }
            }
            Msg::CompareIntegral => {
                self.compare_integral = !self.compare_integral;
                self.cache.clear();
            }
            Msg::BeforeBaseline | Msg::RemovedBaseline => {
                let view = if matches!(msg, Msg::BeforeBaseline) {
                    CorrectionView::BeforeBaseline
                } else {
                    CorrectionView::RemovedBaseline
                };
                if self.correction_view == view && self.phase_preview.is_some() {
                    self.phase_preview = None;
                    self.cache.clear();
                } else if self.docs[self.active].settings.baseline {
                    self.preview_corrections(view);
                }
            }
            Msg::PhasePivot(pivot) => {
                let d = &self.docs[self.active];
                if !d.can_phase_1d {
                    return Task::none();
                }
                let Some(phase) = self.draft_phase(d) else {
                    self.status = "Enter both phase angles before moving the pivot".into();
                    return Task::none();
                };
                self.phase_pivot = pivot;
                self.cache.clear();
                [self.params[0], self.params[1]] = self.phase_fields(d, phase);
            }
            Msg::Phase(i, value) => {
                if self.docs[self.active].can_phase_1d {
                    return self.update(Msg::Parameter(i, format!("{value:.1}")));
                }
            }
            Msg::Parameter(i, s) => {
                self.params[i] = s;
                if i < 2 && self.docs[self.active].can_phase_1d {
                    self.preview_corrections(CorrectionView::Pending);
                } else {
                    self.phase_preview = None;
                    self.cache.clear();
                }
            }
            Msg::Auto(step) => {
                if self.tab == Tab::Reference {
                    let _ = self.update(Msg::Tab(Tab::Process));
                }
                self.restore_auto(step);
            }
            Msg::BaselineAnchors(n) => {
                self.opts.baseline_anchors = n;
                self.preview_corrections(CorrectionView::Pending);
            }
            Msg::BaselineMethod(method) => {
                self.opts.baseline_method = method;
                self.preview_corrections(CorrectionView::Pending);
            }
            Msg::Estimate2D => {
                if self.opts.signed_2d {
                    self.opts.auto_phase_2d = !self.opts.auto_phase_2d;
                    // A manual angle (e.g. −90° for the demo HSQC) is not an
                    // offset from an estimate. Start a new mode at zero.
                    let d = &self.docs[self.active];
                    let original = self.processing_fields(d);
                    for i in [0, 1, 5, 6] {
                        self.params[i] = if self.opts.auto_phase_2d == d.settings.auto_phase_2d {
                            original[i].clone()
                        } else {
                            "0".into()
                        };
                    }
                }
            }
            Msg::Toggle(i) => {
                self.phase_preview = None;
                self.cache.clear();
                let d = &self.docs[self.active];
                match i {
                    0 if d.can_phase_1d => {
                        self.opts.auto_phase = !self.opts.auto_phase;
                        let phase = if !self.opts.auto_phase {
                            d.applied_phase()
                        } else if d.settings.auto_phase {
                            [d.settings.phase0, d.settings.phase1]
                        } else {
                            [0., 0.]
                        };
                        [self.params[0], self.params[1]] = self.phase_fields(d, phase);
                    }
                    5 if d.spectrum.axes.len() == 1 => {
                        let inferred = process::phase_sensitive(&d.raw);
                        let selected = !self.opts.mixed_sign.unwrap_or(inferred);
                        self.opts.mixed_sign = (selected != inferred).then_some(selected);
                    }
                    1 => self.opts.baseline = !self.opts.baseline,
                    2 => self.opts.auto_reference = !self.opts.auto_reference,
                    3 => self.opts.zero_fill = if self.opts.zero_fill == 1 { 2 } else { 1 },
                    4 => {
                        self.opts.signed_2d = !self.opts.signed_2d;
                        if !self.opts.signed_2d {
                            self.opts.auto_phase_2d = false;
                        }
                    }
                    _ => return Task::none(),
                }
                if (i < 2 || i == 5) && d.raw.axes.len() == 1 {
                    if d.raw.processed {
                        self.opts.reprocess_1d = self.opts.baseline || self.opts.auto_phase;
                    }
                    self.preview_corrections(CorrectionView::Pending);
                }
            }
            Msg::Inspect(ppm) => {
                let d = &mut self.docs[self.active];
                let a = &d.spectrum.axes[0];
                let (ppm, hz) = if self.sheet == Sheet::Integrals
                    && let Some(i) = d.region_at(ppm)
                {
                    let (hi, lo, _) = d.regions[i];
                    (
                        (hi + lo) * 0.5,
                        ((hi - lo) * 1.16).max(4. * a.step_ppm()) * a.frequency_mhz,
                    )
                } else {
                    (ppm, 80.)
                };
                let center = (a.ppm(0) - ppm) / (a.step_ppm() * (a.points - 1) as f64);
                let span = (hz / a.width_hz).min(1.);
                let start = (center - span / 2.).clamp(0., 1. - span);
                let mut view = d.view;
                view.x = [start, start + span];
                self.last_zoom = None;
                self.change_view(view);
                self.hover = None;
                self.hover_atom = None;
                self.selected = Some(ppm);
                self.atom = if matches!(self.sheet, Sheet::Integrals | Sheet::Ripples) {
                    None
                } else {
                    self.linked_site(&self.docs[self.active], ppm, None)
                };
                self.cache.clear();
            }
            Msg::FidStart => self.fid_start = !self.fid_start,
            Msg::Background => {
                self.background = !self.background;
                self.status.clear();
            }
            Msg::BlankScale(value) => self.blank_scale = value,
            Msg::Subtract(i) => {
                let Some(blank) = self.docs.get(i) else {
                    return Task::none();
                };
                if self.active == i {
                    self.status = "Choose a separate blank acquisition".into();
                    return Task::none();
                }
                let Ok(scale) = self.blank_scale.trim().parse::<f64>() else {
                    self.status = "Enter the measured blank scale factor".into();
                    return Task::none();
                };
                let d = &self.docs[self.active];
                let (raw, background) = (d.raw.clone(), blank.raw.clone());
                let (source, reference) = (d.name.clone(), blank.name.clone());
                let mut options = d.settings.clone();
                [options.phase0, options.phase1] = d.applied_phase();
                options.auto_phase = false;
                options.auto_reference = false;
                options.shift_ppm = d.spectrum.axes[0].center_ppm - d.raw.axes[0].center_ppm;
                let provenance = format!(
                    "{} − {scale} × {}",
                    source.rsplit('/').next().unwrap_or(&source),
                    reference.rsplit('/').next().unwrap_or(&reference)
                );
                return self.run("Subtracting blank", move |_| {
                    let mut raw = process::subtract_background(&raw, &background, scale)?;
                    raw.warnings
                        .push(format!("Sample {source} − {scale} × blank {reference}"));
                    raw.warnings.push("Difference inherits the sample phase and reference offset. Verify the original reference.".into());
                    let name = source.rsplit_once('/').map_or_else(||"Difference".into(), |(group,_)|format!("{group}/Difference"));
                    let mut diff=Document::new(name,Arc::new(raw),options)?;
                    diff.difference=Some(provenance);
                    Ok(Work::Difference(Box::new(diff)))
                });
            }
            Msg::UndoReference => {
                let mut opts = self.docs[self.active].settings.clone();
                opts.auto_reference = false;
                let raw = self.docs[self.active].raw.clone();
                let name = self.docs[self.active].name.clone();
                return self.run("Removing reference", move |_| {
                    Ok(Work::Process(
                        Box::new(Document::new(name, raw, opts)?),
                        false,
                    ))
                });
            }
            Msg::DiscardProcessing | Msg::Undo | Msg::Apply(_) => {
                let d = &self.docs[self.active];
                let undo = matches!(msg, Msg::Undo);
                if undo && self.last_applied_processing() {
                    return self.update(Msg::Restore);
                }
                if matches!(msg, Msg::DiscardProcessing)
                    || (matches!(msg, Msg::Apply(false)) && !self.processing_changed(d))
                    || (matches!(msg, Msg::Apply(true)) && d.settings == Document::defaults(&d.raw))
                {
                    self.phase_pivot = None;
                    self.opts = d.settings.clone();
                    self.params = self.processing_fields(d);
                    self.phase_preview = None;
                    self.cache.clear();
                    self.status = if matches!(msg, Msg::DiscardProcessing) {
                        String::new()
                    } else {
                        "Settings already applied · analysis kept".into()
                    };
                    return Task::none();
                }
                let options = if undo {
                    let Some(last) = d.history.last() else {
                        return Task::none();
                    };
                    last.clone()
                } else if matches!(msg, Msg::Apply(true)) {
                    Document::defaults(&d.raw)
                } else {
                    match self.processing_options(d) {
                        Ok(options) => options,
                        Err(message) => {
                            self.status = message.into();
                            return Task::none();
                        }
                    }
                };
                if !undo && options == d.settings {
                    self.phase_preview = None;
                    self.cache.clear();
                    self.status = "Settings already applied · analysis kept".into();
                    return Task::none();
                }
                let raw = d.raw.clone();
                let name = d.name.clone();
                return self.run("Processing", move |_| {
                    Ok(Work::Process(
                        Box::new(Document::new(name, raw, options)?),
                        undo,
                    ))
                });
            }
            Msg::Input(s) => {
                self.draft = s;
                self.status.clear();
            }
            Msg::Paste => {
                #[cfg(not(target_arch = "wasm32"))]
                return Task::perform(super::clipboard::paste(), Msg::Pasted);
                #[cfg(target_arch = "wasm32")]
                return Task::perform(platform::paste(), Msg::Pasted);
            }
            #[cfg(target_arch = "wasm32")]
            Msg::BrowserPaste(text) => {
                use iced::advanced::widget::{operate, operation::focusable};
                if self.docs.is_empty() {
                    return Task::none();
                }
                // Browser paste targets the entire canvas. Never treat a paste
                // into an unrelated field as a replacement for the molecule.
                // Only query the widget id that is mounted on the active tab
                // (in iced 0.14 `is_focused` yields None for unmounted ids).
                let on_si = self.tab == Tab::Si && !self.closed;
                return operate(focusable::count()).then(move |count| {
                    if count.focused.is_none() {
                        return if on_si {
                            Task::done(Msg::PastedSiCheck(text.clone()))
                        } else {
                            Task::done(Msg::Pasted(text.clone()))
                        };
                    }
                    let text = text.clone();
                    if on_si {
                        return iced::widget::operation::is_focused("si-check-input").then(
                            move |si_focus| {
                                if si_focus {
                                    Task::done(Msg::PastedSiCheck(text.clone()))
                                } else {
                                    Task::none()
                                }
                            },
                        );
                    }
                    iced::widget::operation::is_focused("structure-input").then(move |focused| {
                        if !focused {
                            return Task::none();
                        }
                        if let Ok(s) = &text
                            && s.trim().lines().count() == 1
                            && !s.trim_start().starts_with('{')
                        {
                            return Task::done(Msg::Input(s.trim().into()));
                        }
                        Task::done(Msg::Pasted(text.clone()))
                    })
                });
            }
            Msg::Candidate(s) => {
                self.tab = Tab::Structure;
                self.replace_structure(s);
                let cleared_note = self.status.contains("manual assignments cleared");
                if let Some(results) = &self.results
                    && let Some((_, fit)) =
                        results.fits.iter().find(|(name, _)| name == &self.source)
                {
                    self.simulation = Default::default();
                    self.docs[self.active].replace_analysis(Some(fit.clone()));
                    self.atom = self.selected.and_then(|p| self.docs[self.active].site(p));
                    self.cache.clear();
                    self.sheet = Sheet::Assignments;
                    self.status = if cleared_note {
                        "Candidate selected · prior manual assignments cleared. Review the fit and alternative structures."
                    } else {
                        "Candidate selected. Review the fit and alternative structures."
                    }
                    .into();
                }
            }
            Msg::Pasted(Ok(s)) => {
                if let Err(e) = structure::parse(&s) {
                    self.status = e;
                } else {
                    self.closed = false;
                    self.replace_structure(s);
                }
            }
            Msg::ExpandStructure => {
                self.large_structure = !self.large_structure;
                self.structure_part = None;
                self.hover_atom = None;
                self.cache.clear();
            }
            Msg::ShowPart(id) => {
                self.structure_part = id;
                self.hover_atom = None;
                self.status = if id.is_some() {
                    "Showing one connected part · analysis uses the full drawing"
                } else {
                    "Full drawing restored"
                }
                .into();
            }
            Msg::BeginAssignments => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                if self.molecule.is_none() || !d.proton_absorption() || d.mixture.is_some() {
                    return Task::none();
                }
                self.sheet = Sheet::Signals;
                self.sheet_hidden = false;
                self.selected = self
                    .selected
                    .and_then(|p| d.resolvable_manual_target(p, None))
                    .map(|(p, _)| p)
                    .filter(|&p| d.signal_tag(p).is_none());
                self.indirect_selected = None;
                self.atom = None;
                self.assign_mode = true;
                self.tool = Tool::Zoom;
                self.tab = Tab::Structure;
                self.closed = false;
                self.hover = None;
                self.cache.clear();
                self.status = "Click a signal, then its atom. Repeat for other sites or choose Use as starts.".into();
            }
            Msg::ToggleAssignMode => {
                if self.assign_mode {
                    self.assign_mode = false;
                    self.status.clear();
                    self.cache.clear();
                    return Task::none();
                }
                if self.molecule.is_none() || self.docs.is_empty() {
                    self.status = "Load a structure before assigning signals.".into();
                    return Task::none();
                }
                let d = &self.docs[self.active];
                let one = d.spectrum.axes.len() == 1;
                let Some(sel) = self.selected else {
                    self.status = if one {
                        "Select an observed signal before assigning to an atom.".into()
                    } else {
                        "Select a cross-peak before assigning to an atom.".into()
                    };
                    return Task::none();
                };
                let Some((anchor, indirect)) = d
                    .resolvable_manual_target(sel, if one { None } else { self.indirect_selected })
                else {
                    self.status = if one {
                        "Select an observed signal or picked peak before assigning.".into()
                    } else {
                        "Select a picked cross-peak before assigning.".into()
                    };
                    return Task::none();
                };
                if one {
                    if let Some(tag) = d.signal_tag(anchor) {
                        self.status = format!(
                            "Signal at {anchor:.3} ppm is tagged {}. Set it back to Analyte before assigning.",
                            tag.label()
                        );
                        return Task::none();
                    }
                    self.status = format!(
                        "Assigning {anchor:.3} ppm · click an atom on the structure (Esc to finish)"
                    );
                } else if let Some(y) = indirect {
                    self.status = format!(
                        "Assigning {anchor:.3} / {y:.3} ppm · click an atom on the structure (Esc to finish)"
                    );
                }
                self.assign_mode = true;
                self.tool = Tool::Zoom;
                self.tab = Tab::Structure;
                self.closed = false;
                self.hover = None;
                self.cache.clear();
            }
            Msg::ClearManualAssignment(ppm, indirect_ppm, atom_id) => {
                if self.docs.is_empty() {
                    return Task::none();
                }
                let d = &self.docs[self.active];
                let tol = d.annotation_tol();
                let y_tol = d.indirect_annotation_tol();
                let anchor = if indirect_ppm.is_none() {
                    d.manual_anchor_1d(ppm)
                } else {
                    ppm
                };
                let exists = d.manual_assignments.iter().any(|m| {
                    m.atom_id == atom_id
                        && match (m.indirect_ppm, indirect_ppm) {
                            (Some(my), Some(y)) => {
                                (m.ppm - ppm).abs() <= tol && (my - y).abs() <= y_tol
                            }
                            (None, None) => {
                                (m.ppm - ppm).abs() <= tol || (m.ppm - anchor).abs() <= tol
                            }
                            _ => false,
                        }
                });
                if !exists {
                    return Task::none();
                }
                self.checkpoint("manual assignment");
                let name = self.site_name(atom_id);
                let d = &mut self.docs[self.active];
                d.manual_assignments.retain(|m| {
                    !(m.atom_id == atom_id
                        && match (m.indirect_ppm, indirect_ppm) {
                            (Some(my), Some(y)) => {
                                (m.ppm - ppm).abs() <= tol && (my - y).abs() <= y_tol
                            }
                            (None, None) => {
                                (m.ppm - ppm).abs() <= tol || (m.ppm - anchor).abs() <= tol
                            }
                            _ => false,
                        })
                });
                self.status = match indirect_ppm {
                    Some(y) => {
                        format!("Cleared manual assignment {name} from {ppm:.3} / {y:.3} ppm")
                    }
                    None => format!("Cleared manual assignment {name} from {anchor:.3} ppm"),
                };
                self.atom = self.selected.and_then(|p| {
                    self.linked_site(&self.docs[self.active], p, self.indirect_selected)
                });
                self.cache.clear();
            }
            Msg::Atom(id) => {
                if self.assign_mode {
                    self.toggle_manual_assignment(id);
                    return Task::none();
                }
                let canonical = self
                    .molecule
                    .as_ref()
                    .and_then(|m| m.canonical_assignment_atom(id))
                    .unwrap_or(id);
                self.atom = Some(canonical);
                if let Some(d) = self.docs.get(self.active) {
                    let manual = d.manual_assignments_for_atom(canonical);
                    if !manual.is_empty() {
                        if d.spectrum.axes.len() == 2 {
                            let pairs: Vec<(f64, f64)> = manual
                                .iter()
                                .filter_map(|e| e.indirect_ppm.map(|y| (e.ppm, y)))
                                .collect();
                            if !pairs.is_empty() {
                                let tol = d.annotation_tol();
                                let y_tol = d.indirect_annotation_tol();
                                let next = self
                                    .selected
                                    .zip(self.indirect_selected)
                                    .and_then(|(sx, sy)| {
                                        pairs.iter().position(|&(x, y)| {
                                            (x - sx).abs() <= tol && (y - sy).abs() <= y_tol
                                        })
                                    })
                                    .map_or(0, |i| (i + 1) % pairs.len());
                                self.selected = Some(pairs[next].0);
                                self.indirect_selected = Some(pairs[next].1);
                                self.cache.clear();
                                return self.reveal_row();
                            }
                        } else {
                            let shifts: Vec<f64> = manual
                                .iter()
                                .filter(|e| e.indirect_ppm.is_none())
                                .map(|e| e.ppm)
                                .collect();
                            if !shifts.is_empty() {
                                let tol = d.annotation_tol();
                                let next = self
                                    .selected
                                    .and_then(|sp| {
                                        let anchor = d.manual_anchor_1d(sp);
                                        shifts.iter().position(|&p| {
                                            (p - sp).abs() <= tol || (p - anchor).abs() <= tol
                                        })
                                    })
                                    .map_or(0, |i| (i + 1) % shifts.len());
                                self.selected = Some(shifts[next]);
                                self.indirect_selected = None;
                                self.cache.clear();
                                return self.reveal_row();
                            }
                        }
                    }
                }
                if let Some((x, y)) = self.linked_pair(canonical) {
                    self.selected = Some(x);
                    self.indirect_selected = Some(y);
                } else {
                    self.selected = self.position(canonical);
                    self.indirect_selected = None;
                }
                self.cache.clear();
                return self.reveal_row();
            }
            Msg::Pin(i) => {
                if self.simulation.model.is_some() {
                    self.status =
                        "Fit or reset the pending model in Simulation before changing locks."
                            .into();
                    return Task::none();
                }
                if self
                    .simulation
                    .edits
                    .contains_key(&crate::SimulationField::Shift(i))
                {
                    return self.update(Msg::ToggleStartLock(crate::SimulationField::Shift(i)));
                }
                self.checkpoint("shift lock");
                if let Some(f) = &mut self.docs[self.active].analysis {
                    let s = &mut Arc::make_mut(f).fit.system.spins[i];
                    s.pinned = !s.pinned;
                }
            }
            Msg::Formula(s) => {
                self.cancel();
                self.formula = s;
                self.results = None
            }
            Msg::Include(i) => {
                self.cancel();
                if self.active == i {
                    return Task::none();
                }
                self.checkpoint("experiment selection");
                self.docs[i].include = !self.docs[i].include;
                self.docs[i].linked = false;
                self.simulation = Default::default();
                self.sheet = Sheet::Signals;
                self.atom = None;
                for doc in &mut self.docs {
                    doc.replace_analysis(None);
                }
                self.cache.clear();
                self.results = None
            }
            Msg::Search => {
                let formula = if self.compare {
                    let choices: Vec<_> = self
                        .choices
                        .iter()
                        .map(|c| c.trim())
                        .filter(|s| !s.is_empty())
                        .collect();
                    if choices.len() < 2 {
                        self.status = "Enter at least two SMILES structures".into();
                        return Task::none();
                    }
                    choices.join("|")
                } else {
                    self.formula.clone()
                };
                let mut active_index = 0;
                let mut spectra = Vec::new();
                for (i, d) in self.docs.iter().enumerate() {
                    if i == self.active || d.include {
                        if i == self.active {
                            active_index = spectra.len();
                        }
                        spectra.push(renmr::worker::DatasetWire::from_dataset(&d.spectrum));
                    }
                }
                if formula.contains('|') {
                    let choices: Vec<String> =
                        formula.split('|').map(|s| s.trim().to_owned()).collect();
                    if choices.iter().any(String::is_empty) {
                        self.status = "Enter a SMILES structure on each side of |".into();
                        return Task::none();
                    }
                    return self.run_worker(
                        "Screening candidates",
                        renmr::worker::Job::CompareStructures {
                            choices,
                            active_index,
                            spectra,
                        },
                        move |res| match res {
                            renmr::worker::JobResult::CompareStructures {
                                evidence,
                                comparison,
                            } => Rankings::from_comparison(evidence, comparison).map(Work::Search),
                            _ => Err("Unexpected background worker result.".into()),
                        },
                    );
                }
                return self.run_worker(
                    "Screening candidates",
                    renmr::worker::Job::SearchFormula { formula, spectra },
                    move |res| match res {
                        renmr::worker::JobResult::SearchFormula(evidence) => {
                            Ok(Work::Search(Rankings {
                                evidence,
                                fits: Vec::new(),
                            }))
                        }
                        _ => Err("Unexpected background worker result.".into()),
                    },
                );
            }
            Msg::PickModel => return Task::perform(platform::pick(false), Msg::ModelFile),
            Msg::ModelFile(Err(e)) => self.status = e,
            Msg::ModelFile(Ok(mut files)) => {
                if files.is_empty() || self.docs.is_empty() {
                    return Task::none();
                }
                let d = &self.docs[self.active];
                if files.len() != 1
                    || d.spectrum.axes.len() != 1
                    || d.spectrum.axes[0].nucleus != "1H"
                {
                    self.status = "Select one model file for a 1D proton spectrum.".into();
                    return Task::none();
                }
                let (path, bytes) = files.pop().unwrap();
                let loaded = if !cfg!(target_arch = "wasm32") && bytes.is_empty() {
                    std::fs::read(path).map_err(|e| e.to_string())
                } else {
                    Ok(bytes)
                }
                .and_then(|b| crate::simulation::Model::from_file(&b));
                match loaded {
                    Err(e) => self.status = e,
                    Ok((source, model)) => {
                        self.cancel();
                        self.checkpoint("model import");
                        let mut cleared_manual = false;
                        if source != self.source {
                            self.set_structure(source);
                            cleared_manual = self.status.contains("manual assignments cleared");
                        } else {
                            self.assign_mode = false;
                        }
                        self.docs[self.active].mixture = None;
                        self.docs[self.active].isolated = None;
                        self.component = None;
                        self.simulation = crate::simulation::Draft {
                            model: Some(model),
                            ..Default::default()
                        };
                        self.tab = Tab::Structure;
                        self.tool = Tool::Zoom;
                        self.closed = false;
                        self.sheet_hidden = false;
                        self.sheet = Sheet::Simulation;
                        self.status = if cleared_manual {
                            "Structure and starting parameters loaded · prior manual assignments cleared. Check site labels, then choose Fit near starts."
                        } else {
                            "Structure and starting parameters loaded. Check site labels, then choose Fit near starts."
                        }
                        .into();
                    }
                }
            }
            Msg::FindFragment => {
                if self.molecule.is_none() {
                    return Task::none();
                }
                if self.docs[self.active]
                    .analysis
                    .as_deref()
                    .is_some_and(Analysis::has_locks)
                    || self.simulation.model.as_ref().is_some_and(|m| {
                        m.start.spins.iter().any(|s| s.pinned)
                            || m.start.couplings.iter().any(|j| j.sigma_hz == 0.)
                    })
                {
                    self.status =
                        "Unlock the parameters before starting a new fragment search.".into();
                    return Task::none();
                }
                let spectrum = self.docs[self.active].spectrum.clone();
                if self.busy.is_some()
                    || !matches!(spectrum.axes.as_slice(), [axis] if axis.nucleus == "1H")
                {
                    return Task::none();
                }
                // Keep the search independent of model files, manual edits and previous fits.
                let axis = &spectrum.axes[0];
                let freq_mhz = axis.frequency_mhz;
                let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
                let y: Vec<_> = spectrum.data.iter().map(|c| c.re).collect();
                let source = self.source.clone();
                return self.run_worker(
                    FRAGMENT_SEARCH,
                    renmr::worker::Job::FindFragment {
                        source,
                        ppm,
                        y,
                        freq_mhz,
                    },
                    move |res| match res {
                        renmr::worker::JobResult::FindFragment(found) => Ok(Work::Fit(Arc::new(
                            Analysis::from_fragment(*found, freq_mhz)?,
                        ))),
                        _ => Err("Unexpected background worker result.".into()),
                    },
                );
            }
            Msg::Partner(nucleus) => {
                self.cancel();
                self.checkpoint("coupling partner");
                let coupled = &mut self.docs[self.active].coupled;
                if let Some(i) = coupled.excluded.iter().position(|&n| n == nucleus) {
                    coupled.excluded.remove(i);
                } else {
                    coupled.excluded.push(nucleus);
                }
                coupled.result = None;
                self.status = "Coupling assumptions changed. Fit again or Undo.".into();
                self.cache.clear();
            }
            Msg::FittedWindow => {
                let d = &self.docs[self.active];
                if let Some(result) = &d.coupled.result {
                    let view = plot::View {
                        x: result.x,
                        ..Default::default()
                    };
                    self.change_view(view);
                }
            }
            Msg::FitCoupled => return self.fit_splitting(),
            Msg::Fit | Msg::FitNear | Msg::FitFull | Msg::FitShared => {
                let shared = matches!(msg, Msg::FitShared);
                if matches!(msg, Msg::Fit)
                    && (self.docs[self.active].coupling_channel() || self.sheet == Sheet::Couplings)
                {
                    return self.fit_splitting();
                }
                let automatic = matches!(msg, Msg::Fit)
                    && self.simulation.edits.is_empty()
                    && self.simulation.model.is_none();
                let local = matches!(msg, Msg::FitNear)
                    || (matches!(msg, Msg::Fit)
                        && self
                            .simulation
                            .prefers_local(self.docs[self.active].analysis.as_deref()));
                if self.docs[self.active].spectrum.axes.len() != 1 || self.busy.is_some() {
                    return Task::none();
                }
                let d = &self.docs[self.active];
                if shared
                    && (self.simulation.model.is_some()
                        || !self.simulation.edits.is_empty()
                        || d.analysis.as_deref().is_some_and(|a| !a.can_replay()))
                {
                    self.status =
                        "Refine the current model before replaying a fit without locks.".into();
                    return Task::none();
                }
                let Some(m) = self.molecule.clone() else {
                    if !automatic || !d.proton_absorption() || d.mixture.is_some() {
                        return Task::none();
                    }
                    return self.run_worker(
                        "Inferring provisional proton groups",
                        renmr::worker::Job::InferProtons {
                            spectrum: renmr::worker::DatasetWire::from_dataset(&d.spectrum),
                        },
                        |res| match res {
                            renmr::worker::JobResult::InferProtons(fit) => {
                                Ok(Work::Provisional(Arc::from(fit)))
                            }
                            _ => Err("Unexpected background worker result.".into()),
                        },
                    );
                };
                let s = d.spectrum.clone();
                let prior = d.analysis.clone();
                let all = self.spectra();
                let text = self.source.clone();
                let draft = self.simulation.clone();
                // All fresh, unedited proton fits use the same library path.
                // Refinement and imported starts keep their own constraints.
                if automatic && prior.is_none() && s.axes[0].nucleus == "1H" {
                    let a = &s.axes[0];
                    let freq_mhz = a.frequency_mhz;
                    let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
                    let y: Vec<_> = s.data.iter().map(|v| v.re).collect();
                    let spectra: Vec<_> = all
                        .iter()
                        .map(|ds| renmr::worker::DatasetWire::from_dataset(ds))
                        .collect();
                    return self.run_worker(
                        ASSIGNING,
                        renmr::worker::Job::AssignProtons {
                            source: text,
                            ppm,
                            y,
                            freq_mhz,
                            spectra,
                        },
                        move |res| match res {
                            renmr::worker::JobResult::AssignProtons { assignment, checks } => {
                                let analysis = match *assignment {
                                    spin::ProtonAssignment::Local(found) => {
                                        Analysis::from_fragment(found, freq_mhz)?
                                    }
                                    spin::ProtonAssignment::Whole { prediction, fit } => Analysis {
                                        fragment: None,
                                        local_error: None,
                                        initial: fit.initial.clone(),
                                        lines: fit.lines.clone(),
                                        checks: checks.unwrap_or_else(|| {
                                            Err("Missing post-fit structure check.".into())
                                        }),
                                        prediction,
                                        fit,
                                    },
                                };
                                Ok(Work::Fit(Arc::new(analysis)))
                            }
                            _ => Err("Unexpected background worker result.".into()),
                        },
                    );
                }
                let a = &s.axes[0];
                let freq_mhz = a.frequency_mhz;
                let model = match draft.model(&m, &a.nucleus, prior.as_deref()) {
                    Ok(model) => model,
                    Err(e) => return self.update(Msg::Finished(self.job, Err(e))),
                };
                let mut prediction = model.prediction;
                let replay = prior
                    .as_ref()
                    .filter(|a| shared && a.fit.group_widths.is_some());
                let initial = if let Some(a) = replay {
                    a.fit.initial.clone()
                } else {
                    model.start
                };
                let mut fit_prior = prediction.system.clone();
                if !local && prior.as_ref().is_some_and(|a| a.local_error.is_some()) && model.local
                {
                    // Carry split topology and locks over to the full fit,
                    // without using local ppm constraints as chemical priors.
                    let empirical = match m.predict(&a.nucleus) {
                        Ok(e) => e,
                        Err(e) => return self.update(Msg::Finished(self.job, Err(e))),
                    };
                    let pooled_emp = m.predict_pooled(&a.nucleus).ok();
                    let mut seen_parent: std::collections::HashMap<u64, usize> =
                        std::collections::HashMap::new();
                    for (spin, ids) in fit_prior.spins.iter_mut().zip(&prediction.atom_ids) {
                        let parent_id = ids[0];
                        let ordinal = seen_parent.entry(parent_id).or_insert(0);
                        let matched = (ids.len() >= 2)
                            .then(|| {
                                empirical.atom_ids.iter().position(|e| {
                                    e.first() == Some(&parent_id) && e[1..].contains(&ids[1])
                                })
                            })
                            .flatten()
                            .or_else(|| {
                                empirical
                                    .atom_ids
                                    .iter()
                                    .enumerate()
                                    .filter(|(_, e)| e.first() == Some(&parent_id))
                                    .nth(*ordinal)
                                    .map(|(idx, _)| idx)
                            })
                            .or_else(|| empirical.spin_for_atom(parent_id));
                        *ordinal += 1;
                        if let Some(parent) = matched {
                            if empirical.system.spins[parent].count == spin.count {
                                spin.ppm = empirical.system.spins[parent].ppm;
                                spin.sigma_ppm = empirical.system.spins[parent].sigma_ppm;
                            } else if let Some(pooled) = &pooled_emp
                                && let Some(p_idx) = pooled.spin_for_atom(parent_id)
                            {
                                spin.ppm = pooled.system.spins[p_idx].ppm;
                                spin.sigma_ppm = pooled.system.spins[p_idx].sigma_ppm;
                            } else {
                                spin.ppm = empirical.system.spins[parent].ppm;
                                spin.sigma_ppm = empirical.system.spins[parent].sigma_ppm;
                            }
                        }
                    }
                    prediction.system = fit_prior.clone();
                }
                for (s, start) in fit_prior.spins.iter_mut().zip(&initial.spins) {
                    s.pinned = start.pinned;
                    if start.pinned {
                        s.ppm = start.ppm;
                    }
                }
                for (j, start) in fit_prior.couplings.iter_mut().zip(&initial.couplings) {
                    if start.sigma_hz == 0. {
                        j.hz = start.hz;
                        j.sigma_hz = 0.;
                    }
                }
                let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
                let y: Vec<_> = s.data.iter().map(|c| c.re).collect();
                let job = if local {
                    // The worker applies constraints from the actual start. Keep
                    // the unlocked spreads separately so locks can be released
                    // even after a local fit at J = 0.
                    let mut local_prior = spin::local_prior(&initial);
                    for s in &mut local_prior.spins {
                        s.pinned = false;
                    }
                    for (j, original) in local_prior
                        .couplings
                        .iter_mut()
                        .zip(&prediction.system.couplings)
                    {
                        if j.sigma_hz == 0. {
                            j.sigma_hz = original.sigma_hz;
                        }
                    }
                    prediction.system = local_prior;
                    renmr::worker::Job::FitNear {
                        initial: initial.clone(),
                        ppm: ppm.clone(),
                        y: y.clone(),
                        freq_mhz,
                        satellites: model.satellites,
                    }
                } else {
                    if !model.satellites.is_empty() {
                        return self.update(Msg::Finished(
                            self.job,
                            Err("External satellite pairs require Fit near starts.".into()),
                        ));
                    }
                    let check = Some(renmr::worker::FitCheckRequest {
                        source: text,
                        prediction: prediction.clone(),
                        spectra: all
                            .iter()
                            .map(|ds| renmr::worker::DatasetWire::from_dataset(ds))
                            .collect(),
                    });
                    if let Some(previous) = replay {
                        renmr::worker::Job::RefitCommonWidth {
                            previous: Box::new(previous.fit.clone()),
                            prior: fit_prior,
                            ppm: ppm.clone(),
                            y: y.clone(),
                            freq_mhz,
                            check,
                        }
                    } else if a.nucleus == "1H" {
                        renmr::worker::Job::Refine1H {
                            prior: fit_prior,
                            initial: initial.clone(),
                            ppm: ppm.clone(),
                            y: y.clone(),
                            freq_mhz,
                            check,
                        }
                    } else {
                        renmr::worker::Job::FitFrom {
                            prior: fit_prior,
                            initial: initial.clone(),
                            ppm: ppm.clone(),
                            y: y.clone(),
                            freq_mhz,
                            check,
                        }
                    }
                };
                return self.run_worker(REFINING, job, move |res| {
                    let (fit, checks) = match res {
                        renmr::worker::JobResult::Fit { fit, checks } => (*fit, checks),
                        _ => return Err("Unexpected background worker result.".into()),
                    };
                    let local_error = if local {
                        Some(
                            spin::local_relative_error(&initial, &ppm, &y, &fit.residual, freq_mhz)
                                .ok_or("No signal within the starting windows.")?,
                        )
                    } else {
                        None
                    };
                    let checks = if local {
                        Err("Local refinement does not test whole-structure identity.".into())
                    } else {
                        checks.unwrap_or_else(|| Err("Missing post-fit structure check.".into()))
                    };
                    Ok(Work::Fit(Arc::new(Analysis {
                        fragment: if local {
                            prior.as_ref().and_then(|a| a.fragment)
                        } else {
                            None
                        },
                        local_error,
                        lines: fit.lines.clone(),
                        fit,
                        initial,
                        prediction,
                        checks,
                    })))
                });
            }
            Msg::Cancel => {
                self.cancel();
                self.status = "Cancelled".into()
            }
            Msg::Finished(id, r) => {
                if id != self.job {
                    return Task::none();
                }
                let mut pending = std::mem::take(&mut self.pending);
                let dropped_proton = self.dropped_proton.take();
                let mut loaded = false;
                self.busy = None;
                match r {
                    Err(e) => {
                        if self.sheet == Sheet::Simulation {
                            self.simulation.error = Some(e.clone());
                        }
                        self.status = e;
                    }
                    Ok(Work::Coupled(result)) => {
                        self.checkpoint("heteronuclear fit");
                        self.status = format!(
                            "{} · conditional on the selected partners. Check phase and decoupling.",
                            result.label()
                        );
                        self.docs[self.active].coupled.result = Some(result);
                        self.sheet = Sheet::Couplings;
                        self.sheet_hidden = false;
                        self.tab = Tab::Structure;
                        self.closed = false;
                        self.phase_preview = None;
                        self.hide_simulation = false;
                        self.hide_residual = false;
                        self.stack_order.clear();
                        self.overlays.clear();
                        self.cache.clear();
                    }
                    Ok(Work::Provisional(fit)) => {
                        self.checkpoint("provisional proton groups");
                        self.status = if fit.groups.is_empty() {
                            "No unique groups found. Review unresolved signals or add a structure."
                                .into()
                        } else {
                            format!(
                                "{} provisional groups · {} unresolved · {:.1}% full residual",
                                fit.groups.len(),
                                fit.unassigned_ppm.len(),
                                fit.relative_error * 100.
                            )
                        };
                        self.docs[self.active].isolated = None;
                        self.docs[self.active].provisional = Some(fit);
                        self.sheet = Sheet::Simulation;
                        self.sheet_hidden = false;
                        self.tab = Tab::Structure;
                        self.closed = false;
                        self.assign_mode = false;
                        self.tool = Tool::Zoom;
                        self.phase_preview = None;
                        self.hide_simulation = false;
                        self.hide_residual = false;
                        self.stack_order.clear();
                        self.overlays.clear();
                        self.cache.clear();
                    }
                    Ok(Work::Mixture(result, library)) => {
                        self.checkpoint("mixture fit");
                        self.spin_library = Some(library);
                        self.component = None;
                        self.closed = false;
                        self.docs[self.active].provisional = None;
                        self.docs[self.active].isolated = None;
                        self.docs[self.active].mixture = Some(result);
                        self.hide_simulation = false;
                        self.hide_residual = false;
                        self.sheet_hidden = false;
                        self.sheet = Sheet::Simulation;
                        self.assign_mode = false;
                        self.phase_preview = None;
                        self.tab = Tab::Mixture;
                        self.status =
                            "Mixture comparison · switch sheets to leave the overlay".into();
                        self.cache.clear();
                    }
                    Ok(Work::PeakTable(rows)) => {
                        self.status = format!(
                            "{} local peaks loaded · select a line to compare",
                            rows.len()
                        );
                        self.peak_table = rows;
                    }
                    Ok(Work::Library(search)) => {
                        self.status = format!(
                            "{} reference spectra compared · similarity only",
                            search.spectra_compared
                        );
                        self.library_hits = Some(search);
                    }
                    Ok(Work::RestoreStudy(study)) => {
                        self.apply_study(*study);
                    }
                    Ok(Work::Load(docs, errors)) => {
                        let keep_history =
                            (self.demo || self.docs.is_empty()) && !self.snapshots.is_empty();
                        if keep_history {
                            self.checkpoint("open spectra");
                        } else {
                            self.snapshots.clear();
                            self.redos.clear();
                        }
                        if self.demo {
                            self.docs.clear();
                            self.demo = false;
                            if self.source
                                == include_str!("../../../fixtures/bmse000944/bmse000944.mol")
                            {
                                self.set_structure(String::new())
                            }
                        }
                        let index = self.docs.len();
                        let first =
                            dropped_proton
                                .filter(|_| errors.is_empty())
                                .unwrap_or_else(|| {
                                    index + docs.iter().position(|d| d.fit_on_select).unwrap_or(0)
                                });
                        self.docs.extend(docs);
                        self.stack_order.clear();
                        self.overlays.clear();
                        self.stack = StackSettings::default();
                        self.select(first);
                        loaded = true;
                        self.tab = if self.docs.len() > 1 {
                            Tab::Experiments
                        } else {
                            Tab::Structure
                        };
                        self.closed = false;
                        self.errors = errors;
                        self.results = None;
                        let count = self.docs.len() - index;
                        let noun = if count == 1 {
                            "experiment"
                        } else {
                            "experiments"
                        };
                        self.status = format!("Opened {count} {noun}");
                    }
                    Ok(Work::Difference(d)) => {
                        self.checkpoint("blank subtraction");
                        let original = self.active;
                        let blank_scale = self.blank_scale.clone();
                        self.docs.push(*d);
                        self.select(self.docs.len() - 1);
                        self.blank_scale = blank_scale;
                        self.stack_order = vec![self.active, original];
                        self.overlays = vec![original];
                        self.stack.mode = StackMode::Overlay;
                        self.stack.scale = StackScale::TrueScale;
                        self.tab = Tab::Process;
                        self.status =
                            "Spectrum updated · difference in black, original overlaid".into();
                    }
                    Ok(Work::Process(d, undo)) => {
                        self.checkpoint("processing change");
                        let old_selected = self.selected;
                        let outcome = merge_reprocessed_doc(&mut self.docs[self.active], *d, undo);
                        let selection = old_selected.map(|p| p + outcome.offset);
                        if outcome.shared {
                            for doc in &mut self.docs {
                                doc.replace_analysis(None);
                            }
                        }
                        self.select(self.active);
                        self.results = None;
                        if self.docs[self.active].spectrum.axes.len() == 1 {
                            self.selected = selection;
                        }
                        let extra_notes = if outcome.annotation_notes.is_empty() {
                            String::new()
                        } else {
                            format!(" · {}", outcome.annotation_notes.join(" · "))
                        };
                        self.status = format!(
                            "Spectrum updated{}{}{extra_notes}",
                            outcome.phase_change.unwrap_or_default(),
                            outcome.normalization
                        );
                        // Return keyboard shortcuts to the spectrum after Enter.
                        return iced::widget::operation::focus("results-list");
                    }
                    Ok(Work::BatchProcess(updated, unchanged, failed)) => {
                        let valid: Vec<(usize, Document)> = updated
                            .into_iter()
                            .filter(|(idx, new_doc)| {
                                self.docs
                                    .get(*idx)
                                    .is_some_and(|old| Arc::ptr_eq(&old.raw, &new_doc.raw))
                            })
                            .collect();
                        if valid.is_empty() {
                            self.status = if !failed.is_empty() {
                                format!("Batch processing failed for {}", failed.join(", "))
                            } else {
                                "No spectra were updated.".into()
                            };
                            return Task::none();
                        }
                        let updated_count = valid.len();
                        self.checkpoint_batch("batch processing", updated_count);
                        let old_selected = self.selected;
                        let mut active_offset = 0.0_f64;
                        let mut any_shared = false;
                        for (idx, new_doc) in valid {
                            let outcome =
                                merge_reprocessed_doc(&mut self.docs[idx], new_doc, false);
                            if idx == self.active {
                                active_offset = outcome.offset;
                            }
                            if outcome.shared {
                                any_shared = true;
                            }
                        }
                        if any_shared {
                            for doc in &mut self.docs {
                                doc.replace_analysis(None);
                            }
                        }
                        self.select(self.active);
                        self.results = None;
                        if self.docs[self.active].spectrum.axes.len() == 1 {
                            self.selected = old_selected.map(|p| p + active_offset);
                        }
                        let mut parts = vec![format!(
                            "Applied processing to {updated_count} {}",
                            if updated_count == 1 {
                                "spectrum"
                            } else {
                                "spectra"
                            }
                        )];
                        if unchanged > 0 {
                            parts.push(format!("{unchanged} unchanged"));
                        }
                        if !failed.is_empty() {
                            parts.push(format!("failed: {}", failed.join(", ")));
                        }
                        self.status = parts.join(" · ");
                        return iced::widget::operation::focus("results-list");
                    }
                    Ok(Work::Fit(mut a)) => {
                        let d = &self.docs[self.active];
                        let reference_warning =
                            a.fit.reference_warning(&d.spectrum).or_else(|| {
                                let marker =
                                    d.marker.as_ref().filter(|_| d.settings.shift_ppm != 0.)?;
                                a.fit.reference_warning_at(
                                    &d.spectrum.axes[0],
                                    marker.target,
                                    &marker.standard,
                                )
                            });
                        if let Some(w) = &reference_warning {
                            Arc::make_mut(&mut a).fit.warnings.push(w.clone());
                        }
                        self.checkpoint("spin fit");
                        self.hide_simulation = false;
                        self.hide_residual = false;
                        self.simulation = Default::default();
                        self.sheet = if a.local_error.is_some() {
                            // The mixture overlay would otherwise hide the new local fit.
                            self.docs[self.active].mixture = None;
                            self.component = None;
                            if a.fragment.is_some() {
                                Sheet::Assignments
                            } else {
                                Sheet::Simulation
                            }
                        } else {
                            Sheet::Assignments
                        };
                        self.sheet_hidden = false;
                        self.tab = Tab::Structure;
                        self.tool = Tool::Zoom;
                        self.assign_mode = false;
                        self.closed = false;
                        self.status = if a.fragment==Some(FragmentStatus::Ambiguous){
                            "Ambiguous fragment. Another assignment fits similarly. Check independent correlations."
                        }else if a.fragment.is_some(){
                            "Tentative local assignment. Select a site to inspect its multiplet. Unmodeled signals remain."
                        }else if a.local_error.is_some() {
                            "Local fit only. Inspect the residual and check signals outside the fitted windows."
                        } else if a.fit.poor_match {
                            "Poor spectral fit. Review unexplained signals."
                        } else if a.conflict() {
                            "Check structure. The independent shift and signal count screen found a conflict."
                        } else if a.fit.clustered {
                            "Approximate fit. Review the couplings between clusters."
                        } else {
                            "Fit complete. Review residual and assignments."
                        }
                        .into();
                        if reference_warning.is_some() {
                            self.status
                                .push_str(" Check the singlet at the reference position.");
                        }
                        if self.docs[self.active].replace_analysis(Some(a)) {
                            self.status
                                .push_str(" Confirm the reference again for this fit.");
                        }
                        self.atom = self.selected.and_then(|p| self.docs[self.active].site(p));
                        self.cache.clear();
                    }
                    Ok(Work::Search(s)) => {
                        self.status = format!("Screened {} structures", s.evidence.examined);
                        self.results = Some(s)
                    }
                }
                if let Some((dropped, files)) = pending.pop_front() {
                    let keep = loaded && dropped && self.docs[self.active].fit_on_select;
                    let task = self.update(if dropped {
                        Msg::Dropped(Ok(files))
                    } else {
                        Msg::Picked(Ok(files))
                    });
                    self.pending = pending;
                    self.dropped_proton = keep.then_some(self.active);
                    return task;
                }
                if loaded && self.take_dropped_fit() {
                    return self.update(Msg::Fit);
                }
            }
            Msg::SaveStudy => match crate::project::prepare_save(self) {
                Ok(pending) => {
                    let unsaved_fits = pending.has_unsaved_fits;
                    return Task::perform(
                        async move {
                            let (name, bytes) = pending.encode()?;
                            let saved = platform::save(name, bytes).await?;
                            Ok(if unsaved_fits {
                                format!(
                                    "{saved} · spin fits and search results are not saved (export report to archive them)"
                                )
                            } else {
                                saved
                            })
                        },
                        Msg::Saved,
                    );
                }
                Err(e) => self.status = e,
            },
            Msg::SaveTutorial => {
                let tutorial = include_bytes!("../../../docs/ReNMR-DE.html");
                return Task::perform(
                    platform::save("ReNMR-DE.html".into(), tutorial.to_vec()),
                    Msg::Saved,
                );
            }
            Msg::Export(report) => {
                let d = &self.docs[self.active];
                let (name, bytes) = if report {
                    super::export::workspace_report(self)
                } else if self.sheet == Sheet::Simulation
                    && let Some(m) = &self.docs[self.active].mixture
                {
                    super::export::mixture_csv(d, &m.fit)
                } else {
                    super::export::encode(d, false, &self.source, self.results.as_ref())
                };
                return Task::perform(platform::save(name, bytes), Msg::Saved);
            }
            Msg::ExportJcamp => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                match super::export::jcamp(d) {
                    Ok((name, bytes)) => {
                        return Task::perform(platform::save(name, bytes), Msg::Saved);
                    }
                    Err(e) => self.status = e,
                }
            }
            Msg::ExportNmredata => match super::export::nmredata(self) {
                Ok((name, bytes)) => {
                    return Task::perform(platform::save(name, bytes), Msg::Saved);
                }
                Err(e) => self.status = e,
            },
            Msg::Saved(Ok(name)) => self.status = format!("Saved {name}"),
            Msg::Picked(Err(e))
            | Msg::Dropped(Err(e))
            | Msg::Pasted(Err(e))
            | Msg::Saved(Err(e)) => self.status = e,
            Msg::SiStyle(style) => {
                self.si_options.style = style;
                self.status.clear();
            }
            Msg::ToggleSiExcludeTagged => {
                self.si_options.exclude_tagged = !self.si_options.exclude_tagged;
            }
            Msg::ToggleSiHideTrace => {
                self.si_options.hide_trace = !self.si_options.hide_trace;
            }
            Msg::ToggleSiAssignments => {
                self.si_options.include_assignments = !self.si_options.include_assignments;
            }
            Msg::ToggleSiCarbonTypes => {
                self.si_options.include_carbon_types = !self.si_options.include_carbon_types;
            }
            Msg::ToggleSiAllLinked => {
                self.si_options.all_linked_1d = !self.si_options.all_linked_1d;
            }
            Msg::CopySiText => {
                let out = crate::si::generate(self, self.si_options);
                if out.text.is_empty() {
                    self.status = "No SI text to copy for the active selection.".into();
                    return Task::none();
                }
                return Task::perform(platform::copy_text(out.text), Msg::CopiedSiText);
            }
            Msg::CopiedSiText(Ok(())) => {
                self.status = format!(
                    "Copied {} SI text to clipboard",
                    self.si_options.style.label()
                );
            }
            Msg::CopiedSiText(Err(e)) => self.status = e,
            Msg::SaveSiText => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                let out = crate::si::generate(self, self.si_options);
                if out.text.is_empty() {
                    self.status = "No SI text to save for the active selection.".into();
                    return Task::none();
                }
                let name = crate::export::filename(d, self.si_options.style.extension());
                let bytes = format!("{}\n", out.text).into_bytes();
                return Task::perform(platform::save(name, bytes), Msg::Saved);
            }
            Msg::EditSiCheck(s) => {
                self.si_check_input = s;
                self.si_checked = false;
            }
            Msg::PasteSiCheck => {
                return Task::perform(platform::paste_plain_text(), Msg::PastedSiCheck);
            }
            Msg::PastedSiCheck(Ok(s)) => {
                self.si_check_input = s.trim().to_owned();
                self.si_checked = true;
                if let Some(d) = self.docs.get(self.active) {
                    let report =
                        crate::si::check_si_text(&self.si_check_input, d, self.molecule.as_ref());
                    self.status = format!(
                        "SI check · {} matched · {} warnings · {} mismatches",
                        report.matched, report.warnings, report.mismatches
                    );
                }
            }
            Msg::PastedSiCheck(Err(e)) => self.status = e,
            Msg::RunSiCheck => {
                self.si_checked = true;
                if let Some(d) = self.docs.get(self.active) {
                    let report =
                        crate::si::check_si_text(&self.si_check_input, d, self.molecule.as_ref());
                    self.status = format!(
                        "SI check · {} matched · {} warnings · {} mismatches",
                        report.matched, report.warnings, report.mismatches
                    );
                }
            }
            Msg::ClearSiCheck => {
                self.si_check_input.clear();
                self.si_checked = false;
                self.status.clear();
            }
            Msg::FigureFormat(fmt) => {
                self.figure_options.format = fmt;
                self.status.clear();
            }
            Msg::FigurePreset(preset) => {
                self.figure_preset_chosen = true;
                self.figure_options.apply_preset(preset);
                self.sync_figure_dim_drafts();
                self.status.clear();
            }
            Msg::FigureUnit(unit) => {
                self.figure_options.unit = unit;
                self.sync_figure_dim_drafts();
            }
            Msg::FigureWidth(s) => {
                self.figure_width_draft = s;
                self.figure_preset_chosen = true;
                self.figure_options.preset = crate::figure::SizePreset::Custom;
                self.apply_figure_dim_field(true);
            }
            Msg::FigureHeight(s) => {
                self.figure_height_draft = s;
                self.figure_preset_chosen = true;
                self.figure_options.preset = crate::figure::SizePreset::Custom;
                self.apply_figure_dim_field(false);
            }
            Msg::FigureDpi(dpi) => {
                self.figure_options.dpi = dpi;
                self.status.clear();
            }
            Msg::ToggleFigureCurrentView => {
                self.figure_options.use_current_view = !self.figure_options.use_current_view;
            }
            Msg::ToggleFigureTitle => {
                self.figure_options.show_title = !self.figure_options.show_title;
            }
            Msg::ToggleFigureLabels => {
                self.figure_options.show_labels = !self.figure_options.show_labels;
            }
            Msg::ToggleFigureIntegrals => {
                self.figure_options.show_integrals = !self.figure_options.show_integrals;
            }
            Msg::ToggleFigureInsets => {
                self.figure_options.show_insets = !self.figure_options.show_insets;
            }
            Msg::ToggleFigureFit => {
                self.figure_options.show_fit = !self.figure_options.show_fit;
            }
            Msg::ToggleFigureStructure => {
                self.figure_options.show_structure = !self.figure_options.show_structure;
            }
            Msg::ToggleFigureOverlays => {
                self.figure_options.show_overlays = !self.figure_options.show_overlays;
            }
            Msg::ToggleFigureOutlineText => {
                self.figure_options.outline_text_svg = !self.figure_options.outline_text_svg;
            }
            Msg::CopyFigureSvg => {
                if let Some(err) = &self.figure_dim_error {
                    self.status = err.clone();
                    return Task::none();
                }
                let Some(input) = crate::figure::FigureInput::from_workspace(self) else {
                    self.status = "Open a spectrum before copying a figure.".into();
                    return Task::none();
                };
                let scene = crate::figure::build_scene(&input, &self.figure_options);
                let svg = crate::figure::render_svg(&scene, self.figure_options.outline_text_svg);
                return Task::perform(platform::copy_text(svg), Msg::CopiedFigureSvg);
            }
            Msg::CopiedFigureSvg(Ok(())) => {
                self.status = "Copied figure SVG to clipboard".into();
            }
            Msg::CopiedFigureSvg(Err(e)) => self.status = e,
            Msg::SaveFigure => {
                if let Some(err) = &self.figure_dim_error {
                    self.status = err.clone();
                    return Task::none();
                }
                let Some(input) = crate::figure::FigureInput::from_workspace(self) else {
                    self.status = "Open a spectrum before exporting a figure.".into();
                    return Task::none();
                };
                let opts = self.figure_options;
                let name = crate::export::filename(input.doc, opts.format.extension());
                let scene = crate::figure::build_scene(&input, &opts);
                #[cfg(not(target_arch = "wasm32"))]
                {
                    return Task::perform(
                        async move {
                            let (tx, rx) = iced::futures::channel::oneshot::channel();
                            std::thread::spawn(move || {
                                let _ = tx.send(crate::figure::export_bytes(&scene, &opts));
                            });
                            let bytes = rx.await.map_err(|_| {
                                "Figure export thread stopped unexpectedly.".to_owned()
                            })??;
                            platform::save(name, bytes).await
                        },
                        Msg::Saved,
                    );
                }
                #[cfg(target_arch = "wasm32")]
                {
                    let bytes = match crate::figure::export_bytes(&scene, &opts) {
                        Ok(bytes) => bytes,
                        Err(e) => {
                            self.status = e;
                            return Task::none();
                        }
                    };
                    return Task::perform(platform::save(name, bytes), Msg::Saved);
                }
            }
            Msg::CycleTrace2D(dim) => {
                if self
                    .docs
                    .get(self.active)
                    .is_none_or(|d| d.spectrum.axes.len() != 2 || dim > 1)
                {
                    return Task::none();
                }
                let next_source = self.next_2d_trace_source(self.active, dim);
                let d = &mut self.docs[self.active];
                if dim == 0 {
                    d.f2_trace = next_source;
                } else {
                    d.f1_trace = next_source;
                }
                let axis_label = ["F2", "F1"][dim];
                let resolved_name = self
                    .resolved_2d_trace(&self.docs[self.active], dim)
                    .map(|(idx, _)| self.docs[idx].name.clone());
                self.status = match resolved_name {
                    Some(name) => format!("{axis_label} marginal trace set to 1D {name}"),
                    None => format!("{axis_label} marginal trace set to internal max projection"),
                };
                self.cache.clear();
            }
            Msg::SelectVolume2D(idx) => {
                if let Some(box2d) = self.docs[self.active].volumes_2d.get(idx) {
                    let (cx, cy) = box2d.center();
                    self.selected = Some(cx);
                    self.indirect_selected = Some(cy);
                    self.selected_volume_2d = Some(idx);
                    self.cache.clear();
                }
            }
            Msg::RemoveVolume2D(idx) => {
                if idx < self.docs[self.active].volumes_2d.len() {
                    self.checkpoint("remove 2D volume");
                    self.docs[self.active].remove_volume_2d(idx);
                    self.selected_volume_2d = match self.selected_volume_2d {
                        Some(s) if s == idx => None,
                        Some(s) if s > idx => Some(s - 1),
                        other => other,
                    };
                    self.status = "Removed 2D volume box.".into();
                    self.cache.clear();
                }
            }
            Msg::VolumeReference2D(idx) => {
                let d = &mut self.docs[self.active];
                if idx < d.volumes_2d.len() && d.volumes_2d[idx].volume.abs() > 0. {
                    self.checkpoint("2D volume reference");
                    let d = &mut self.docs[self.active];
                    d.volume_reference = if d.volume_reference == Some(idx) {
                        None
                    } else {
                        Some(idx)
                    };
                    self.cache.clear();
                }
            }
            Msg::VolumeUnits2D(units) => {
                let units = units.clamp(1, 99);
                if self.docs[self.active].volume_units != units {
                    self.checkpoint("2D volume units");
                    self.docs[self.active].volume_units = units;
                    self.cache.clear();
                }
            }
            Msg::AutoVolumes2D => {
                if self.docs[self.active].spectrum.axes.len() == 2 {
                    if self.docs[self.active].cross.is_empty() {
                        self.status = "No picked cross-peaks to box.".into();
                        return Task::none();
                    }
                    let planned = self.docs[self.active].plan_auto_volumes_2d();
                    if planned.is_empty() {
                        self.status =
                            "All primary cross-peaks already have non-overlapping volume boxes."
                                .into();
                        return Task::none();
                    }
                    self.checkpoint("auto-box 2D volumes");
                    let added = self.docs[self.active].auto_volumes_2d();
                    self.sheet = Sheet::Integrals;
                    self.sheet_hidden = false;
                    self.status = format!(
                        "Added {added} 2D volume box{}",
                        if added == 1 { "" } else { "es" }
                    );
                    self.cache.clear();
                }
            }
            Msg::ClearVolumes2D => {
                if !self.docs[self.active].volumes_2d.is_empty() {
                    self.checkpoint("clear 2D volumes");
                    let d = &mut self.docs[self.active];
                    d.volumes_2d.clear();
                    d.volume_reference = None;
                    self.selected_volume_2d = None;
                    self.status = "Cleared 2D volume boxes.".into();
                    self.cache.clear();
                }
            }
            Msg::SetCarbonType(ppm, ty) => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                if !ppm.is_finite()
                    || d.spectrum.axes.len() != 1
                    || !d.spectrum.axes[0]
                        .nucleus
                        .trim_start_matches('^')
                        .eq_ignore_ascii_case("13C")
                {
                    return Task::none();
                }
                if let Some(t) = ty
                    && !t.is_unambiguous()
                {
                    return Task::none();
                }
                let tol = d.annotation_tol();
                let anchor = d
                    .peaks
                    .iter()
                    .copied()
                    .filter(|&p| (p - ppm).abs() <= tol * 2.0)
                    .min_by(|a, b| (a - ppm).abs().total_cmp(&(b - ppm).abs()))
                    .unwrap_or(ppm);
                if d.manual_carbon_type(anchor) == ty {
                    return Task::none();
                }
                self.checkpoint("carbon multiplicity");
                let d = &mut self.docs[self.active];
                d.carbon_types.retain(|(p, _)| (*p - anchor).abs() > tol);
                if let Some(t) = ty {
                    d.carbon_types.push((anchor, t));
                    self.status = format!("Set {anchor:.2} ppm to {}", t.code());
                } else {
                    self.status = format!("Restored automatic carbon type at {anchor:.2} ppm");
                }
                self.cache.clear();
            }
            Msg::ToggleEditPolarity(idx) => {
                let Some(d) = self.docs.get(idx) else {
                    return Task::none();
                };
                if !d
                    .effective_edit_kind()
                    .is_some_and(process::CarbonEditKind::is_signed_edited)
                {
                    return Task::none();
                }
                self.checkpoint("edit polarity");
                let d = &mut self.docs[idx];
                d.invert_edit_sign = !d.invert_edit_sign;
                let state = if d.invert_edit_sign {
                    "inverted (±180°)"
                } else {
                    "standard"
                };
                self.status = format!("{} sign convention set to {state}", d.name);
                self.cache.clear();
            }
            Msg::SetEditRole(idx, role) => {
                let Some(d) = self.docs.get(idx) else {
                    return Task::none();
                };
                if d.edit_role == role {
                    return Task::none();
                }
                self.checkpoint("experiment role");
                let d = &mut self.docs[idx];
                d.edit_role = role;
                if !d
                    .effective_edit_kind()
                    .is_some_and(process::CarbonEditKind::is_signed_edited)
                {
                    d.invert_edit_sign = false;
                }
                self.status = format!("{} role set to {}", d.name, role.label());
                self.cache.clear();
            }
            Msg::QnmrPreset(id) => {
                let Some(preset) = renmr::qnmr::STANDARDS.iter().find(|s| s.id == id) else {
                    return Task::none();
                };
                if self
                    .docs
                    .get(self.active)
                    .is_none_or(|d| d.spectrum.axes.len() != 1)
                {
                    return Task::none();
                }
                self.checkpoint("qNMR standard preset");
                let q = &mut self.docs[self.active].qnmr;
                q.std_name = preset.name.to_owned();
                q.std_mw = format!("{:.2}", preset.molar_mass);
                q.std_n = format_qnmr_num(preset.nuclei_count);
                q.std_purity_pct = format!("{:.2}", preset.default_purity_pct);
                if q.t1_std_s.trim().is_empty() || q.t1_std_from_preset {
                    q.t1_std_s = format_qnmr_num(preset.typical_t1_s);
                    q.t1_std_from_preset = true;
                }
                self.status = format!(
                    "Loaded {} preset (MW {:.2}, N = {}, typical {} — verify CoA)",
                    preset.short_name,
                    preset.molar_mass,
                    format_qnmr_num(preset.nuclei_count),
                    preset.typical_ppm
                );
            }
            Msg::QnmrSetStandard => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                if d.spectrum.axes.len() != 1 {
                    return Task::none();
                }
                let Some(sel) = self.selected else {
                    self.status = "Select a signal or integral row first.".into();
                    return Task::none();
                };
                let Some(resolved) = d.qnmr_resolve_signal(sel) else {
                    self.status =
                        "Selected position has no integral. Integrate a region first (Integrals tab or drag with I)."
                            .into();
                    return Task::none();
                };
                if d.qnmr
                    .analyte_signals
                    .iter()
                    .filter_map(|s| d.qnmr_resolve_signal(s.ppm))
                    .any(|r| r.source_id == resolved.source_id)
                {
                    self.status =
                        "That signal is already selected as an analyte signal. Choose a different peak for the standard."
                            .into();
                    return Task::none();
                }
                self.checkpoint("qNMR standard signal");
                self.docs[self.active].qnmr.std_ppm = Some(resolved.center_ppm);
                self.status = format!(
                    "Set internal standard signal to {:.3} ppm",
                    resolved.center_ppm
                );
            }
            Msg::QnmrClearStandard => {
                if self
                    .docs
                    .get(self.active)
                    .is_some_and(|d| d.qnmr.std_ppm.is_some())
                {
                    self.checkpoint("clear qNMR standard");
                    self.docs[self.active].qnmr.std_ppm = None;
                    self.status = "Cleared internal standard signal.".into();
                }
            }
            Msg::QnmrAddAnalyte => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                if d.spectrum.axes.len() != 1 {
                    return Task::none();
                }
                let Some(sel) = self.selected else {
                    self.status = "Select an analyte signal or integral row first.".into();
                    return Task::none();
                };
                let Some(resolved) = d.qnmr_resolve_signal(sel) else {
                    self.status =
                        "Selected position has no integral. Integrate a region first (Integrals tab or drag with I)."
                            .into();
                    return Task::none();
                };
                if d.qnmr
                    .std_ppm
                    .and_then(|p| d.qnmr_resolve_signal(p))
                    .is_some_and(|r| r.source_id == resolved.source_id)
                {
                    self.status =
                        "Select a different signal from the internal standard for the analyte."
                            .into();
                    return Task::none();
                }
                if d.qnmr
                    .analyte_signals
                    .iter()
                    .filter_map(|s| d.qnmr_resolve_signal(s.ppm))
                    .any(|r| r.source_id == resolved.source_id)
                {
                    self.status = "That signal is already in the analyte list.".into();
                    return Task::none();
                }
                if d.qnmr.analyte_signals.len() >= 32 {
                    self.status = "Maximum of 32 analyte signals reached.".into();
                    return Task::none();
                }
                self.checkpoint("add qNMR analyte signal");
                self.docs[self.active]
                    .qnmr
                    .analyte_signals
                    .push(QnmrAnalyteSignal {
                        ppm: resolved.center_ppm,
                        n_text: "1".to_owned(),
                    });
                self.status = format!("Added analyte signal at {:.3} ppm", resolved.center_ppm);
            }
            Msg::QnmrRemoveAnalyte(idx) => {
                if self
                    .docs
                    .get(self.active)
                    .is_some_and(|d| idx < d.qnmr.analyte_signals.len())
                {
                    self.checkpoint("remove qNMR analyte signal");
                    self.docs[self.active].qnmr.analyte_signals.remove(idx);
                    self.status = "Removed analyte signal.".into();
                }
            }
            Msg::QnmrAnalyteN(idx, val) => {
                if self.docs.get(self.active).is_none_or(|d| {
                    d.spectrum.axes.len() != 1 || idx >= d.qnmr.analyte_signals.len()
                }) {
                    return Task::none();
                }
                if self.docs[self.active].qnmr.analyte_signals[idx].n_text != val {
                    if self.undo_name() != Some("qNMR edit") {
                        self.checkpoint("qNMR edit");
                    }
                    self.docs[self.active].qnmr.analyte_signals[idx].n_text = val;
                }
            }
            Msg::QnmrUseStructureMw => {
                if self
                    .docs
                    .get(self.active)
                    .is_none_or(|d| d.spectrum.axes.len() != 1)
                {
                    return Task::none();
                }
                let Some(m) = self.molecule.as_ref() else {
                    self.status = "Load a structure first to compute its molar mass.".into();
                    return Task::none();
                };
                let Some(mw) = renmr::qnmr::molar_mass(m) else {
                    self.status =
                        "Could not compute molar mass (unknown element in structure).".into();
                    return Task::none();
                };
                self.checkpoint("qNMR structure MW");
                let q = &mut self.docs[self.active].qnmr;
                q.analyte_mw = format!("{mw:.2}");
                if q.analyte_name.trim().is_empty() && !self.formula.trim().is_empty() {
                    q.analyte_name = self.formula.clone();
                }
                self.status = format!("Set analyte MW to {mw:.2} g/mol from structure");
            }
            Msg::QnmrField(field, val) => {
                if self
                    .docs
                    .get(self.active)
                    .is_none_or(|d| d.spectrum.axes.len() != 1)
                {
                    return Task::none();
                }
                if self.undo_name() != Some("qNMR edit") {
                    self.checkpoint("qNMR edit");
                }
                let q = &mut self.docs[self.active].qnmr;
                match field {
                    QnmrField::StdName => q.std_name = val,
                    QnmrField::StdN => q.std_n = val,
                    QnmrField::StdMw => q.std_mw = val,
                    QnmrField::StdMass => q.std_mass_mg = val,
                    QnmrField::StdPurity => q.std_purity_pct = val,
                    QnmrField::StdPurityU => q.std_purity_u_pct = val,
                    QnmrField::AnalyteName => q.analyte_name = val,
                    QnmrField::AnalyteMw => q.analyte_mw = val,
                    QnmrField::SampleMass => q.sample_mass_mg = val,
                    QnmrField::TheoreticalMmol => q.theoretical_mmol = val,
                    QnmrField::BalanceU => q.balance_u_mg = val,
                    QnmrField::IntegralRelU => q.integral_rel_u_pct = val,
                    QnmrField::D1 => q.d1_s = val,
                    QnmrField::T1Std => {
                        q.t1_std_s = val;
                        q.t1_std_from_preset = false;
                    }
                    QnmrField::T1Analyte => q.t1_analyte_s = val,
                }
            }
            Msg::QnmrFlipAngle(deg) => {
                let deg = f64::from(deg.clamp(1, 180));
                if self.docs.get(self.active).is_some_and(|d| {
                    d.spectrum.axes.len() == 1 && (d.qnmr.flip_angle_deg - deg).abs() > 1e-6
                }) {
                    self.checkpoint("qNMR flip angle");
                    self.docs[self.active].qnmr.flip_angle_deg = deg;
                }
            }
            Msg::QnmrReset => {
                if let Some(d) = self.docs.get(self.active) {
                    let fresh = QnmrSetup::for_dataset(&d.raw);
                    if d.qnmr != fresh {
                        self.checkpoint("reset qNMR setup");
                        self.docs[self.active].qnmr = fresh;
                        self.status = "Reset qNMR setup.".into();
                    }
                }
            }
            Msg::CopyQnmrSummary => {
                let Some(d) = self.docs.get(self.active) else {
                    return Task::none();
                };
                match d.qnmr_evaluate() {
                    Some(Ok((input, res))) => {
                        let summary = renmr::qnmr::format_summary(&input, &res);
                        return Task::perform(platform::copy_text(summary), Msg::CopiedQnmrSummary);
                    }
                    Some(Err(e)) => self.status = e,
                    None => {
                        self.status =
                            "Select an internal standard and at least one analyte signal first."
                                .into();
                    }
                }
            }
            Msg::CopiedQnmrSummary(Ok(())) => {
                self.status = "Copied qNMR assay summary to clipboard".into();
            }
            Msg::CopiedQnmrSummary(Err(e)) => self.status = e,
        }
        Task::none()
    }

    /// Open 1D spectra matching the requested nucleus (`1H`, `13C`, etc.),
    /// ordered with linked spectra first and standard 1D before DEPT/difference.
    pub(crate) fn external_trace_candidates(&self, nucleus: &str) -> Vec<(usize, &Document)> {
        let mut out: Vec<(usize, &Document)> = self
            .docs
            .iter()
            .enumerate()
            .filter(|(_, doc)| {
                doc.spectrum.axes.len() == 1
                    && doc.spectrum.axes[0].nucleus.eq_ignore_ascii_case(nucleus)
            })
            .collect();
        out.sort_by_key(|&(i, doc)| {
            let linked = self.is_linked(doc);
            let regular =
                doc.difference.is_none() && !renmr::process::phase_sensitive(&doc.spectrum);
            (
                !linked,
                !regular,
                std::cmp::Reverse(doc.spectrum.axes[0].points),
                i,
            )
        });
        out
    }

    /// Unique `(name, occurrence)` key for an open 1D document among same-nucleus 1D docs.
    fn external_trace_key(&self, doc_idx: usize, nucleus: &str) -> (String, usize) {
        let name = self.docs[doc_idx].name.clone();
        let occ = self.docs[..doc_idx]
            .iter()
            .filter(|d| {
                d.spectrum.axes.len() == 1
                    && d.spectrum.axes[0].nucleus.eq_ignore_ascii_case(nucleus)
                    && d.name == name
            })
            .count();
        (name, occ)
    }

    /// Resolve the active external 1D spectrum for dimension `dim` (`0` = F2, `1` = F1) of `doc`.
    pub(crate) fn resolved_2d_trace<'a>(
        &'a self,
        doc: &Document,
        dim: usize,
    ) -> Option<(usize, &'a Arc<Dataset>)> {
        let axis = doc.spectrum.axes.get(dim)?;
        let source = if dim == 0 {
            &doc.f2_trace
        } else {
            &doc.f1_trace
        };
        match source {
            TraceSource::Projection => None,
            TraceSource::External { name, occurrence } => self
                .docs
                .iter()
                .enumerate()
                .filter(|(_, d)| {
                    d.spectrum.axes.len() == 1
                        && d.spectrum.axes[0]
                            .nucleus
                            .eq_ignore_ascii_case(&axis.nucleus)
                        && d.name == *name
                })
                .nth(*occurrence)
                .map(|(i, d)| (i, &d.spectrum)),
            TraceSource::Auto => {
                let doc_linked = self.is_linked(doc);
                let doc_folder = sample_folder(&doc.name);
                self.external_trace_candidates(&axis.nucleus)
                    .into_iter()
                    .find(|(_, d)| {
                        (doc_linked && self.is_linked(d))
                            || (!doc_folder.is_empty() && sample_folder(&d.name) == doc_folder)
                    })
                    .map(|(i, d)| (i, &d.spectrum))
            }
        }
    }

    fn next_2d_trace_source(&self, doc_idx: usize, dim: usize) -> TraceSource {
        let doc = &self.docs[doc_idx];
        let Some(axis) = doc.spectrum.axes.get(dim) else {
            return TraceSource::Projection;
        };
        let candidates = self.external_trace_candidates(&axis.nucleus);
        if candidates.is_empty() {
            return TraceSource::Projection;
        }
        let make_ext = |idx: usize| {
            let (name, occurrence) = self.external_trace_key(idx, &axis.nucleus);
            TraceSource::External { name, occurrence }
        };
        let current = if dim == 0 {
            &doc.f2_trace
        } else {
            &doc.f1_trace
        };
        match current {
            TraceSource::Projection => make_ext(candidates[0].0),
            TraceSource::Auto | TraceSource::External { .. } => {
                if let Some((shown_idx, _)) = self.resolved_2d_trace(doc, dim) {
                    if let Some(pos) = candidates.iter().position(|&(i, _)| i == shown_idx)
                        && pos + 1 < candidates.len()
                    {
                        return make_ext(candidates[pos + 1].0);
                    }
                    TraceSource::Projection
                } else {
                    make_ext(candidates[0].0)
                }
            }
        }
    }

    fn sync_figure_dim_drafts(&mut self) {
        let u = self.figure_options.unit;
        self.figure_width_draft = u.format_mm(self.figure_options.width_mm);
        self.figure_height_draft = u.format_mm(self.figure_options.height_mm);
        self.figure_dim_error = None;
    }

    fn apply_figure_dim_field(&mut self, is_width: bool) {
        let unit = self.figure_options.unit;
        let text = if is_width {
            &self.figure_width_draft
        } else {
            &self.figure_height_draft
        };
        let label = if is_width { "width" } else { "height" };
        let parsed = match text.trim().parse::<f64>() {
            Ok(v) => v,
            Err(_) => {
                self.figure_dim_error = Some(format!("Enter a valid positive {label}."));
                return;
            }
        };
        match crate::figure::FigureOptions::validate_single_dimension(parsed, unit, is_width) {
            Ok(mm) => {
                if is_width {
                    self.figure_options.width_mm = mm;
                } else {
                    self.figure_options.height_mm = mm;
                }
                // Re-check the other field only if it is currently unparseable/invalid.
                let other_text = if is_width {
                    &self.figure_height_draft
                } else {
                    &self.figure_width_draft
                };
                let other_ok = other_text
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .and_then(|v| {
                        crate::figure::FigureOptions::validate_single_dimension(v, unit, !is_width)
                            .ok()
                    })
                    .is_some();
                if other_ok {
                    self.figure_dim_error = None;
                }
            }
            Err(e) => {
                self.figure_dim_error = Some(e);
            }
        }
    }

    fn figure_fingerprint(&self) -> Option<u64> {
        use std::hash::{Hash, Hasher};
        let d = self.docs.get(self.active)?;
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.active.hash(&mut h);
        d.name.hash(&mut h);
        d.difference.hash(&mut h);
        (self.docs.len() == 1 || self.is_linked(d)).hash(&mut h);
        d.spectrum.axes.len().hash(&mut h);
        d.spectrum.solvent.hash(&mut h);
        d.spectrum.experiment.hash(&mut h);
        for v in d.view.x {
            v.to_bits().hash(&mut h);
        }
        for v in d.view.y {
            v.to_bits().hash(&mut h);
        }
        d.view.gain.to_bits().hash(&mut h);
        d.peaks.len().hash(&mut h);
        for &p in &d.peaks {
            p.to_bits().hash(&mut h);
        }
        d.groups.len().hash(&mut h);
        for g in &d.groups {
            g.ppm.to_bits().hash(&mut h);
            g.interval_ppm[0].to_bits().hash(&mut h);
            g.interval_ppm[1].to_bits().hash(&mut h);
            g.area.to_bits().hash(&mut h);
            g.label.hash(&mut h);
            g.j_hz.map(f64::to_bits).hash(&mut h);
            g.additional_lines.hash(&mut h);
        }
        d.regions.len().hash(&mut h);
        for &(a, b, area) in &d.regions {
            a.to_bits().hash(&mut h);
            b.to_bits().hash(&mut h);
            area.to_bits().hash(&mut h);
        }
        for c in &d.region_checks {
            c.map(|diag| (diag.high_edges, diag.baseline_sensitive))
                .hash(&mut h);
        }
        d.integral_scale().map(f64::to_bits).hash(&mut h);
        d.cross.len().hash(&mut h);
        for cp in &d.cross {
            cp.x_ppm.to_bits().hash(&mut h);
            cp.y_ppm.to_bits().hash(&mut h);
            cp.height.to_bits().hash(&mut h);
        }
        d.f2_trace.hash(&mut h);
        d.f1_trace.hash(&mut h);
        for b in &d.volumes_2d {
            b.x_ppm[0].to_bits().hash(&mut h);
            b.x_ppm[1].to_bits().hash(&mut h);
            b.y_ppm[0].to_bits().hash(&mut h);
            b.y_ppm[1].to_bits().hash(&mut h);
            b.volume.to_bits().hash(&mut h);
            b.border_sensitive.hash(&mut h);
            b.mixed_sign.hash(&mut h);
        }
        d.volume_reference.hash(&mut h);
        d.volume_units.hash(&mut h);
        self.overlays.hash(&mut h);
        self.stack.hash(&mut h);
        for &oi in &self.overlays {
            if let Some(od) = self.docs.get(oi) {
                od.name.hash(&mut h);
            }
        }
        for (ppm, tag) in &d.signal_tags {
            ppm.to_bits().hash(&mut h);
            tag.label().hash(&mut h);
        }
        for o in &d.multiplet_overrides {
            o.ppm.to_bits().hash(&mut h);
            o.label.hash(&mut h);
            for j in &o.j_hz {
                j.to_bits().hash(&mut h);
            }
        }
        for m in &d.manual_assignments {
            m.ppm.to_bits().hash(&mut h);
            m.indirect_ppm.map(f64::to_bits).hash(&mut h);
            m.atom_id.hash(&mut h);
        }
        self.molecule.as_ref().map(|m| &m.revision).hash(&mut h);
        let o = &self.figure_options;
        o.width_mm.to_bits().hash(&mut h);
        o.height_mm.to_bits().hash(&mut h);
        o.use_current_view.hash(&mut h);
        o.show_title.hash(&mut h);
        o.show_labels.hash(&mut h);
        o.show_integrals.hash(&mut h);
        o.show_insets.hash(&mut h);
        o.show_fit.hash(&mut h);
        o.show_structure.hash(&mut h);
        o.show_overlays.hash(&mut h);
        Some(h.finish())
    }

    pub(crate) fn figure_preview(
        &self,
    ) -> Option<(iced::widget::svg::Handle, crate::figure::FigureSummary)> {
        let d = self.docs.get(self.active)?;
        let fp = self.figure_fingerprint()?;
        let cur_f2 = (d.spectrum.axes.len() == 2)
            .then(|| self.resolved_2d_trace(d, 0).map(|(_, ds)| ds))
            .flatten();
        let cur_f1 = (d.spectrum.axes.len() == 2)
            .then(|| self.resolved_2d_trace(d, 1).map(|(_, ds)| ds))
            .flatten();
        let cur_overlays: Vec<&Arc<Dataset>> = self
            .overlays
            .iter()
            .filter_map(|&i| self.docs.get(i).map(|doc| &doc.spectrum))
            .collect();
        let same_weak =
            |w: &Option<std::sync::Weak<Dataset>>, cur: Option<&Arc<Dataset>>| match (w, cur) {
                (None, None) => true,
                (Some(weak), Some(arc)) => weak.upgrade().is_some_and(|u| Arc::ptr_eq(&u, arc)),
                _ => false,
            };
        let mut cache = self.figure_preview_cache.borrow_mut();
        if let Some(hit) = cache.as_ref()
            && hit.fingerprint == fp
            && hit
                .spectrum
                .upgrade()
                .is_some_and(|s| Arc::ptr_eq(&s, &d.spectrum))
            && hit.overlays.len() == cur_overlays.len()
            && hit
                .overlays
                .iter()
                .zip(&cur_overlays)
                .all(|(w, arc)| w.upgrade().is_some_and(|u| Arc::ptr_eq(&u, arc)))
            && same_weak(&hit.f2_trace, cur_f2)
            && same_weak(&hit.f1_trace, cur_f1)
            && match (&hit.analysis, &d.analysis) {
                (None, None) => true,
                (Some(w), Some(a)) => w.upgrade().is_some_and(|u| Arc::ptr_eq(&u, a)),
                _ => false,
            }
        {
            return Some((hit.handle.clone(), hit.summary.clone()));
        }
        let input = crate::figure::FigureInput::from_workspace(self)?;
        let scene = crate::figure::build_scene_with_budget(
            &input,
            &self.figure_options,
            crate::figure::PREVIEW_MAX_CONTOUR_SEGMENTS,
        );
        // Always outline glyphs in the live Iced SVG preview so browser WASM renders identically.
        let svg = crate::figure::render_svg(&scene, true);
        let handle = iced::widget::svg::Handle::from_memory(svg.into_bytes());
        let summary = scene.summary;
        *cache = Some(FigurePreviewCache {
            fingerprint: fp,
            spectrum: Arc::downgrade(&d.spectrum),
            overlays: cur_overlays.into_iter().map(Arc::downgrade).collect(),
            f2_trace: cur_f2.map(Arc::downgrade),
            f1_trace: cur_f1.map(Arc::downgrade),
            analysis: d.analysis.as_ref().map(Arc::downgrade),
            handle: handle.clone(),
            summary: summary.clone(),
        });
        Some((handle, summary))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn imported(im: f64) -> Workspace {
        let mut raw = Dataset {
            processed: true,
            axes: vec![renmr::Axis {
                nucleus: "1H".into(),
                points: 256,
                width_hz: 4000.,
                frequency_mhz: 400.,
                center_ppm: 5.,
                ..Default::default()
            }],
            data: vec![renmr::C::new(2., 0.); 256],
            ..Default::default()
        };
        if im == 0. {
            raw.data[64].re = 12.;
            raw.data[192].re = 8.;
        } else {
            for (i, z) in raw.data.iter_mut().enumerate() {
                for center in [64., 192.] {
                    *z += renmr::C::new(10., im) / renmr::C::new(1., i as f64 - center);
                }
            }
        }
        let settings = Document::defaults(&raw);
        let mut w = Workspace::default();
        w.docs
            .push(Document::new("Imported".into(), Arc::new(raw), settings).unwrap());
        w.select(0);
        w
    }

    #[test]
    fn fragment_search_preserves_pending_starts_on_cancel_and_undo() {
        use crate::SimulationField::Linewidth;
        let mut w = imported(0.);
        w.set_structure("ClCC(Br)I".into());
        let _ = w.update(Msg::EditStart(Linewidth, "8.5".into()));
        let _ = w.update(Msg::FindFragment);
        let first = w.job;
        let stop = w.stop.clone();
        assert!(w.busy.is_some());
        let _ = w.update(Msg::Cancel);
        assert!(stop.load(Ordering::Relaxed));
        assert_eq!(w.simulation.edits[&Linewidth], "8.5");

        // Stand in for the background search with a split CH₂ and an ambiguous match.
        let molecule = w.molecule.as_ref().unwrap();
        let mut model = crate::simulation::Model::predicted(molecule, "1H").unwrap();
        model.split(0).unwrap();
        let mut start = model.prediction;
        start.system = model.start;
        let ppm: Vec<_> = (0..4096).map(|i| i as f64 / 512.).collect();
        let y = spin::simulate(&start.system, &ppm, 400.).unwrap();
        let found = spin::FragmentFit {
            fit: spin::fit_near_with_cancel(&start.system, &ppm, &y, 400., || false).unwrap(),
            start,
            window_error: 0.01,
            alternative: Some(spin::FragmentAlternative {
                window_error: 0.02,
                shifts_ppm: vec![3.52, 5.1, 3.88],
            }),
        };
        let result = Arc::new(Analysis::from_fragment(found, 400.).unwrap());
        assert_eq!(result.prediction.revision, molecule.revision);
        assert_eq!(
            crate::simulation::site_label(&w, &result.prediction, 2),
            "C2b"
        );
        assert!(result.checks.as_ref().unwrap_err().contains("C2b 3.880"));
        let _ = w.update(Msg::FindFragment);
        let _ = w.update(Msg::Finished(first, Ok(Work::Fit(result.clone()))));
        assert!(w.docs[0].analysis.is_none());
        let _ = w.update(Msg::Finished(w.job, Ok(Work::Fit(result))));
        assert_eq!(w.sheet, Sheet::Assignments);
        assert!(w.status.contains("Ambiguous"));
        assert!(w.simulation.edits.is_empty());
        assert_eq!(w.docs[0].analysis.as_ref().unwrap().local_error, Some(0.01));
        let _ = w.update(Msg::Restore);
        assert!(w.docs[0].analysis.is_none());
        assert_eq!(w.simulation.edits[&Linewidth], "8.5");
        let _ = w.update(Msg::Redo);
        assert_eq!(w.docs[0].analysis.as_ref().unwrap().local_error, Some(0.01));
        assert!(w.simulation.edits.is_empty());
        let _ = w.update(Msg::Restore);
        let _ = w.update(Msg::EditStart(Linewidth, "1.3".into()));
        let _ = w.update(Msg::Redo);
        assert_eq!(w.simulation.edits[&Linewidth], "1.3");
        assert!(w.docs[0].analysis.is_none());
    }

    #[test]
    fn real_imports_can_preview_baseline_without_changing_applied_quality_or_enabling_phase() {
        let mut w = imported(0.);
        let _ = w.update(Msg::Toggle(0));
        let _ = w.update(Msg::Phase(0, 15.));
        assert!(!w.docs[0].can_phase_1d);
        assert!(!w.processing_changed(&w.docs[0]));
        assert!(!w.opts.reprocess_1d && !w.opts.baseline && !w.opts.auto_phase);
        let _ = w.update(Msg::Toggle(1));
        assert!(w.opts.reprocess_1d && w.opts.baseline && !w.opts.auto_phase);
        assert!((w.phase_preview.as_ref().unwrap()[64] - 10.).abs() < 1e-8);
        assert_eq!(w.docs[0].spectrum.data[64].re, 12.);
        let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(report.contains("Review signal"));
        assert!(report.contains("No measurable noise"));
        assert!(report.contains("Baseline false"));
        assert!(!report.contains("Manual phase"));
        let doc = Document::new("Corrected".into(), w.docs[0].raw.clone(), w.opts.clone()).unwrap();
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(doc), false)),
        ));
        let _ = w.update(Msg::BeforeBaseline);
        assert_eq!(w.phase_preview.as_ref().unwrap()[64], 12.);
        assert!(w.docs[0].quality.as_ref().unwrap().baseline_percent < 1e-8);
        assert!(!w.processing_changed(&w.docs[0]));
        let _ = w.update(Msg::Undo);
        assert!(!w.opts.reprocess_1d && !w.opts.baseline);
        assert!(w.phase_preview.is_none());
    }

    #[test]
    fn pivot_holds_the_selected_peak_when_editing_first_order_on_a_complex_import() {
        let mut w = imported(6.);
        let _ = w.update(Msg::PhasePivot(Some(7.5)));
        assert!(!w.processing_changed(&w.docs[0]));
        let _ = w.update(Msg::Parameter(1, "80".into()));
        assert_eq!(w.draft_phase(&w.docs[0]), Some([20., 80.]));
        let preview = w.phase_preview.as_ref().unwrap();
        assert!((preview[64] - w.docs[0].raw.data[64].re).abs() < 1e-8);
        assert!((preview[192] - w.docs[0].raw.data[192].re).abs() > 1.);
        let _ = w.update(Msg::PhasePivot(None));
        assert_eq!(w.draft_phase(&w.docs[0]), Some([20., 80.]));
        let _ = w.update(Msg::Toggle(0));
        assert!(w.opts.reprocess_1d && w.opts.auto_phase && !w.opts.baseline);
        assert_eq!(w.draft_phase(&w.docs[0]), Some([0., 0.]));
        let doc = Document::new("Auto".into(), w.docs[0].raw.clone(), w.opts.clone()).unwrap();
        assert!(doc.estimated_phase.is_some());
        assert_eq!(
            w.phase_preview.as_ref().unwrap()[64],
            doc.spectrum.data[64].re
        );
    }

    #[test]
    fn phase_gestures_share_the_manual_draft_and_discard_leaves_data_intact() {
        let mut w = imported(6.);
        let original = w.docs[0].spectrum.clone();
        let _ = w.update(Msg::Pan);
        let _ = w.update(Msg::Tab(Tab::Process));
        assert_ne!(w.tool, Tool::Pan);
        let _ = w.update(Msg::Plot(plot::Action::Pivot(7.5)));
        let _ = w.update(Msg::Parameter(0, "12.25".into()));
        let pivot = w.phase_preview.as_ref().unwrap()[64];
        let _ = w.update(Msg::Plot(plot::Action::Phase(1, 80.)));
        assert_eq!(w.phase_angles(), Some([12.25, 80.]));
        assert_eq!(w.draft_phase(&w.docs[0]), Some([32.25, 80.]));
        assert!((w.phase_preview.as_ref().unwrap()[64] - pivot).abs() < 1e-8);
        let _ = w.update(Msg::DiscardProcessing);
        assert!(w.phase_preview.is_none());
        assert!(!w.processing_changed(&w.docs[0]));
        assert!(Arc::ptr_eq(&w.docs[0].spectrum, &original));
    }

    #[test]
    fn auto_steps_only_restore_the_requested_draft() {
        let mut w = Workspace::default();
        w.docs.push(example().unwrap());
        w.select(0);
        let _ = w.update(Msg::PhasePivot(Some(4.208)));
        let _ = w.update(Msg::Toggle(0));
        let _ = w.update(Msg::Parameter(0, "-".into()));
        let _ = w.update(Msg::BaselineMethod(BaselineMethod::Asls));
        let _ = w.update(Msg::BaselineAnchors(24));
        let _ = w.update(Msg::Toggle(1));
        let _ = w.update(Msg::Toggle(2));
        let _ = w.update(Msg::Toggle(3));
        let _ = w.update(Msg::Parameter(2, "0.13".into()));
        let _ = w.update(Msg::Parameter(3, "1.7".into()));
        let _ = w.update(Msg::Auto(ProcessStep::Phase));
        assert!(w.opts.auto_phase && w.phase_preview.is_some());
        assert_eq!(w.phase_angles(), Some([0., 0.]));
        assert_eq!(w.phase_pivot, Some(4.208));
        assert!(!w.opts.baseline);
        assert_eq!(w.opts.baseline_anchors, 24);
        assert_eq!(w.opts.baseline_method, BaselineMethod::Asls);
        let _ = w.update(Msg::Auto(ProcessStep::Baseline));
        assert!(w.opts.baseline);
        assert_eq!(w.opts.baseline_anchors, 48);
        assert_eq!(w.opts.baseline_method, BaselineMethod::Robust);
        assert_eq!(w.params[2], "0.13");
        assert_eq!(w.params[3], "1.7");
        assert!(!w.opts.auto_reference);
        let _ = w.update(Msg::Auto(ProcessStep::DirectOffset));
        assert!(!w.opts.auto_reference);
        assert_eq!(w.params[2], "0");
        let _ = w.update(Msg::Parameter(2, "0.09".into()));
        let _ = w.update(Msg::Tab(Tab::Reference));
        let _ = w.update(Msg::Auto(ProcessStep::Reference));
        assert_eq!(w.tab, Tab::Process);
        assert!(w.opts.auto_reference);
        assert_eq!(w.params[2], "0");
        assert_eq!(w.params[3], "1.7");
        let _ = w.update(Msg::Auto(ProcessStep::Window));
        assert_eq!(w.params[3], "0.15");
        assert_eq!(w.opts.zero_fill, 1);
        let _ = w.update(Msg::Auto(ProcessStep::ZeroFill));
        assert!(!w.processing_changed(&w.docs[0]));
        assert!(w.phase_preview.is_none() && w.docs[0].history.is_empty());
    }

    #[test]
    fn auto_window_removes_an_applied_override_and_preserves_manual_phase() {
        let mut w = Workspace::default();
        let original = example().unwrap();
        let settings = Options {
            lb_hz: Some(1.7),
            auto_phase: false,
            phase0: 15.,
            ..original.settings
        };
        w.docs
            .push(Document::new(original.name, original.raw, settings).unwrap());
        w.select(0);
        let _ = w.update(Msg::Auto(ProcessStep::Window));
        assert!(w.processing_changed(&w.docs[0]));
        let draft = w.processing_options(&w.docs[0]).unwrap();
        assert_eq!(draft.lb_hz, None);
        assert_eq!(draft.phase0, 15.);
        assert!(!draft.auto_phase);
        let _ = w.update(Msg::Parameter(3, "0.45".into()));
        assert_eq!(w.processing_options(&w.docs[0]).unwrap().lb_hz, Some(0.45));
        let _ = w.update(Msg::DiscardProcessing);
        assert_eq!(w.params[3], "1.7");
    }

    #[test]
    fn auto_on_imports_enables_only_available_corrections() {
        let mut w = imported(0.);
        let _ = w.update(Msg::Auto(ProcessStep::Phase));
        assert!(!w.opts.auto_phase);
        let _ = w.update(Msg::Auto(ProcessStep::Baseline));
        assert!(w.opts.baseline && w.opts.reprocess_1d && !w.opts.auto_phase);
        let mut w = imported(6.);
        let _ = w.update(Msg::Toggle(5));
        let _ = w.update(Msg::Auto(ProcessStep::Phase));
        assert!(w.opts.auto_phase && w.opts.reprocess_1d && !w.opts.baseline);
        assert_eq!(w.opts.mixed_sign, Some(true));
        let _ = w.update(Msg::Auto(ProcessStep::Signs));
        assert_eq!(w.opts.mixed_sign, None);
        assert_eq!(w.processing_options(&w.docs[0]).unwrap().phase0, 0.);
    }

    #[test]
    fn before_baseline_uses_applied_grid_and_phase_despite_pending_edits() {
        let mut w = Workspace::default();
        w.docs.push(example().unwrap());
        w.select(0);
        let _ = w.update(Msg::Toggle(3));
        let _ = w.update(Msg::Phase(0, 30.));
        let _ = w.update(Msg::BeforeBaseline);
        let d = &w.docs[0];
        let before = process::process(
            &d.raw,
            &Options {
                baseline: false,
                ..d.settings.clone()
            },
        )
        .unwrap();
        let preview = w.phase_preview.as_ref().unwrap();
        assert_eq!(preview.len(), d.spectrum.data.len());
        assert!(preview.iter().zip(&before.data).all(|(actual, expected)| {
            (actual - expected.re).abs() < 1e-7 * expected.re.abs().max(1.)
        }));
        let _ = w.update(Msg::RemovedBaseline);
        let curve = w.phase_preview.as_ref().unwrap();
        let after = &w.docs[0].spectrum.data;
        assert_eq!(curve.len(), before.data.len());
        assert!(
            curve
                .iter()
                .zip(after)
                .zip(&before.data)
                .all(|((&v, a), b)| { (v + a.re - b.re).abs() < 1e-7 * b.re.abs().max(1.) })
        );
        let _ = w.update(Msg::RemovedBaseline);
        assert!(w.phase_preview.is_none());
        let _ = w.update(Msg::BeforeBaseline);
        let _ = w.update(Msg::BeforeBaseline);
        assert!(w.phase_preview.is_none());
    }

    #[test]
    fn asymmetric_baseline_previews_match_processing_and_discard_restores_the_original() {
        let mut w = Workspace::default();
        w.docs.push(example().unwrap());
        w.select(0);
        for method in [BaselineMethod::Asls, BaselineMethod::Arpls] {
            let _ = w.update(Msg::BaselineMethod(method));
            let _ = w.update(Msg::BaselineAnchors(24));
            let expected = process::process(&w.docs[0].raw, &w.opts).unwrap();
            let preview = w.phase_preview.as_ref().unwrap();
            let scale = expected.data.iter().map(|z| z.re.abs()).fold(0., f64::max);
            assert!(
                preview
                    .iter()
                    .zip(&expected.data)
                    .all(|(x, y)| (x - y.re).abs() < 1e-8 * scale)
            );
        }
        let _ = w.update(Msg::DiscardProcessing);
        assert_eq!(w.opts, w.docs[0].settings);
        assert!(w.phase_preview.is_none());
    }

    #[test]
    fn estimating_both_axes_starts_without_the_manual_hsqc_angle() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        w.select(2);
        assert_eq!(w.params[0], "-90");
        let _ = w.update(Msg::Estimate2D);
        assert!(w.opts.auto_phase_2d);
        assert!([0, 1, 5, 6].iter().all(|&i| w.params[i] == "0"));
        let _ = w.update(Msg::Estimate2D);
        assert_eq!(w.params[0], "-90");
        let _ = w.update(Msg::Estimate2D);
        let _ = w.update(Msg::Toggle(4));
        assert!(!w.opts.signed_2d && !w.opts.auto_phase_2d);
        let _ = w.update(Msg::Parameter(2, "0.03".into()));
        let _ = w.update(Msg::Parameter(4, "-0.08".into()));
        let _ = w.update(Msg::Parameter(6, "81".into()));
        let _ = w.update(Msg::Auto(ProcessStep::Phase));
        assert!(w.opts.signed_2d && w.opts.auto_phase_2d);
        assert!([0, 1, 5, 6].iter().all(|&i| w.params[i] == "0"));
        let _ = w.update(Msg::Auto(ProcessStep::IndirectReference));
        assert_eq!(w.params[2], "0.03");
        assert_eq!(w.params[4], "0");
    }

    #[test]
    fn stage_carbon_marker_without_moving_the_axis_or_overwriting_the_selected_offset() {
        let mut w = Workspace {
            docs: example_set().unwrap(),
            ..Workspace::default()
        };
        w.select(1);
        assert!(w.docs[0].marker.is_none());
        assert!(w.docs[2].marker.is_none());
        let d = &w.docs[1];
        let m = d.marker.clone().unwrap();
        assert_eq!(m.standard, "TMS candidate");
        assert!((m.observed - 0.010).abs() < 0.002);
        assert!(m.evidence.contains("77.16"));
        let before = d.spectrum.clone();
        let _ = w.update(Msg::Tab(Tab::Reference));
        let _ = w.update(Msg::SolventReference(m.observed, m.target));
        assert_eq!(w.selected, Some(m.observed));
        assert_eq!(w.reference, "0");
        assert!(Arc::ptr_eq(&before, &w.docs[1].spectrum));
        let d = &w.docs[1];
        let mut settings = d.settings.clone();
        settings.shift_ppm = 0.22;
        let changed = Document::new(d.name.clone(), d.raw.clone(), settings).unwrap();
        assert!(changed.marker.is_none());
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(changed), false)),
        ));
        assert!(
            (w.docs[1].spectrum.axes[0].center_ppm - before.axes[0].center_ppm - 0.22).abs() < 1e-9
        );
        let _ = w.update(Msg::Restore);
        assert!(w.docs[1].marker.is_some());
        assert_eq!(w.docs[1].settings.shift_ppm, 0.);
    }

    #[test]
    fn reprocessing_preserves_the_original_reference_and_checks_every_member() {
        let mut w = imported(0.);
        let ppm = w.docs[0].area_group().unwrap().ppm;
        let initial = w.docs[0].area_group().unwrap().area;
        let _ = w.update(Msg::AreaUnits(3));
        for factor in [1.10, 1.17] {
            let mut changed = w.docs[0].clone();
            changed
                .groups
                .iter_mut()
                .find(|g| g.ppm == ppm)
                .unwrap()
                .area = initial * factor;
            let _ = w.update(Msg::Finished(
                w.job,
                Ok(Work::Process(Box::new(changed), false)),
            ));
            assert_eq!(w.docs[0].area_calibrated(), factor < 1.15);
        }
        assert_eq!(w.docs[0].area_reference, Some(ppm));
        assert!(w.status.contains("confirm the count"));
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].area_units, 3);
        let mut changed = w.docs[0].clone();
        // Same center, same area, different membership.
        changed.peaks.push(ppm + 0.002);
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(changed), false)),
        ));
        assert!(!w.docs[0].area_calibrated());
        assert!(w.status.contains("confirm the count"));
    }

    #[test]
    fn lone_subthreshold_pick_has_no_implicit_unit_area() {
        let mut w = imported(0.);
        let mut spectrum = (*w.docs[0].raw).clone();
        spectrum.data[107].re += 0.003;
        let ppm = spectrum.axes[0].ppm(107);
        let opts = Document::defaults(&spectrum);
        w.docs[0] = Document::new("weak".into(), Arc::new(spectrum), opts).unwrap();
        let _ = w.update(Msg::ClearPeaks);
        let _ = w.update(Msg::Plot(plot::Action::Pick(ppm - 0.05, ppm + 0.05, None)));
        assert_eq!(w.docs[0].groups.len(), 1);
        assert!(w.docs[0].area_group().is_none());
        let _ = w.update(Msg::Integration);
        let d = &w.docs[0];
        assert_eq!(d.regions.len(), 1);
        assert_eq!(d.region_reference, None);
        assert_eq!(d.relative_integral(0), None);
        let _ = w.update(Msg::Units(3));
        assert!(!w.docs[0].area_calibrated());
        let _ = w.update(Msg::RegionReference(0));
        assert_eq!(w.docs[0].relative_integral(0), Some(1.));
        let _ = w.update(Msg::Units(3));
        assert_eq!(w.docs[0].area_units, 3);
        let _ = w.update(Msg::Restore);
        let _ = w.update(Msg::Restore);
        assert!(w.docs[0].area_group().is_none());
        assert_eq!(w.docs[0].integral_scale(), None);
    }

    #[test]
    fn imported_areas_need_explicit_calibration_and_a_valid_reference() {
        let mut w = imported(0.);
        assert!(!w.docs[0].area_calibrated());
        let p = w.docs[0].area_group().unwrap().ppm;
        let _ = w.update(Msg::AreaUnits(6));
        assert_eq!(w.docs[0].area_reference, Some(p));
        let mut changed = w.docs[0].clone();
        changed.groups.retain(|g| g.ppm != p);
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(changed), false)),
        ));
        let d = &w.docs[0];
        assert_ne!(d.area_group().unwrap().ppm, p);
        assert!(d.area_reference.is_none());
        assert!(!d.area_calibrated());
        assert_eq!(d.area_units, 1);
        assert!(w.status.contains("reference lost"));
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].area_reference, Some(p));
        assert_eq!(w.docs[0].area_units, 6);
        assert!(w.docs[0].area_calibrated());
        let _ = w.update(Msg::AutoArea);
        for group in &mut w.docs[0].groups {
            group.area = 0.;
        }
        let _ = w.update(Msg::Normalize(p));
        let _ = w.update(Msg::AreaUnits(2));
        assert!(w.docs[0].area_reference.is_none());
        assert!(!w.docs[0].area_calibrated());
    }

    #[test]
    fn correcting_a_trace_keeps_the_normalization_target_and_undo_restores_the_fit() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let p = w.docs[0].group(3.457).unwrap().ppm;
        let _ = w.update(Msg::Normalize(p));
        let _ = w.update(Msg::AreaUnits(2));
        let lib=br#"{"max_shift_ppm":0.1,"library":[{"name":"test","sites":[[2.28,3]],"J":[],"width":1.0}]}"#.to_vec();
        let m = spin::fit_library(lib.as_slice(), &w.docs[0].spectrum).unwrap();
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Mixture(Arc::new(m), Arc::new(lib))),
        ));
        assert_eq!(w.tab, Tab::Mixture);
        let _ = w.update(Msg::SeeComponent(0));
        assert_eq!(w.component, Some(0));
        assert!((w.selected.unwrap() - 2.28).abs() < 0.01);
        let _ = w.update(Msg::SeeDifference(p));
        assert_eq!(w.component, None);
        assert_eq!(w.selected, Some(p));
        let _ = w.update(Msg::Switch(2));
        assert!(w.docs[2].mixture.is_none());
        let _ = w.update(Msg::Switch(0));
        assert_eq!(w.sheet, Sheet::Simulation);
        assert_eq!(w.tab, Tab::Mixture);
        let _ = w.update(Msg::Apply(false));
        assert!(w.busy.is_none() && w.docs[0].mixture.is_some());
        let settings = Options {
            shift_ppm: 0.05,
            ..Default::default()
        };
        let new = Document::new("shifted".into(), w.docs[0].raw.clone(), settings).unwrap();
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(new), false)),
        ));
        assert!(w.docs[0].mixture.is_none());
        assert_eq!(w.docs[0].area_units, 2);
        assert!(w.docs[0].area_calibrated());
        assert!((w.docs[0].area_reference.unwrap() - p - 0.05).abs() < 0.001);
        let _ = w.update(Msg::Restore);
        assert!(w.docs[0].mixture.is_some());
        assert_eq!(w.docs[0].area_reference, Some(p));
        let _ = w.update(Msg::Redo);
        assert!(w.docs[0].mixture.is_none());
        assert!((w.docs[0].area_reference.unwrap() - p - 0.05).abs() < 0.001);
        let _ = w.update(Msg::Restore);
        assert!(w.docs[0].mixture.is_some());
        let mut new = w.docs[0].clone();
        new.groups.clear();
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(Work::Process(Box::new(new), false)),
        ));
        assert_eq!(w.docs[0].area_units, 1);
        assert!(w.docs[0].area_reference.is_none());
        assert!(!w.docs[0].area_calibrated());
        assert!(w.status.contains("reference lost"));
    }

    #[test]
    fn pending_shift_belongs_to_its_experiment() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let field = crate::SimulationField::Shift(0);
        let _ = w.update(Msg::EditStart(field, "1.275".into()));
        let _ = w.update(Msg::Switch(1));
        assert!(w.simulation.edits.is_empty());
        let _ = w.update(Msg::Switch(0));
        assert_eq!(w.simulation.edits[&field], "1.275");
        assert_eq!(w.sheet, Sheet::Simulation);
    }

    #[test]
    fn select_comparison_keeps_measured_trace_and_switches_fit() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let measured = w.docs[0].spectrum.clone();
        let job = renmr::worker::Job::CompareStructures {
            choices: vec!["COC".into(), "CCOC(=O)CC(C)=O".into()],
            active_index: 0,
            spectra: vec![renmr::worker::DatasetWire::from_dataset(&measured)],
        };
        let result = match renmr::worker::run(job, || false).unwrap() {
            renmr::worker::JobResult::CompareStructures {
                evidence,
                comparison,
            } => Rankings::from_comparison(evidence, comparison).unwrap(),
            other => panic!("unexpected worker result: {other:?}"),
        };
        assert_eq!(result.fits.len(), 2);
        let first = result.fits[0].1.clone();
        let name = result.fits[0].0.clone();
        w.results = Some(result);
        let _ = w.update(Msg::Candidate(name));
        assert!(Arc::ptr_eq(&first, w.docs[0].analysis.as_ref().unwrap()));
        let _ = w.update(Msg::Candidate("COC".into()));
        assert!(Arc::ptr_eq(&measured, &w.docs[0].spectrum));
        assert!(w.docs[0].analysis.as_ref().unwrap().conflict());
        let _ = w.update(Msg::Formula("C3H6O".into()));
        assert!(w.results.is_none());
    }

    #[test]
    fn karplus_review_gates_constrained_or_conflicted_fits_and_exports_details() {
        let mut mol = structure::parse("ClC(Br)C(Cl)Br").unwrap();
        let mut c = structure::Conformer {
            weight: 1.,
            xyz: std::collections::BTreeMap::new(),
            hydrogens: std::collections::BTreeMap::new(),
        };
        for (side, [parent, cl, br]) in [[2, 1, 3], [4, 5, 6]].into_iter().enumerate() {
            let x = side as f64 * 1.54;
            c.xyz.insert(parent, [x, 0., 0.]);
            for (i, (id, length)) in [(0, 1.09), (cl, 1.77), (br, 1.94)].into_iter().enumerate() {
                let a = i as f64 * std::f64::consts::TAU / 3. + side as f64 * std::f64::consts::PI;
                let r = length * (8f64).sqrt() / 3.;
                let point = [
                    x + (2. * side as f64 - 1.) * length / 3.,
                    r * a.cos(),
                    r * a.sin(),
                ];
                if id == 0 {
                    c.hydrogens.insert(parent, vec![point]);
                } else {
                    c.xyz.insert(id, point);
                }
            }
        }
        mol.conformers.push(c);
        let axis = renmr::Axis {
            nucleus: "1H".into(),
            frequency_mhz: 400.,
            width_hz: 2000.,
            center_ppm: 2.,
            points: 8192,
            ..Default::default()
        };
        let mut prediction = mol.predict("1H").unwrap();
        for (s, ppm) in prediction.system.spins.iter_mut().zip([1., 3.]) {
            s.ppm = ppm;
            s.pinned = true;
        }
        prediction.system.couplings[0].hz = 4.;
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let measured = spin::simulate(&prediction.system, &ppm, axis.frequency_mhz).unwrap();
        let fit = spin::fit(&prediction.system, &ppm, &measured, axis.frequency_mhz).unwrap();
        let raw = Arc::new(renmr::Dataset {
            processed: true,
            axes: vec![axis.clone()],
            data: measured.iter().map(|&re| renmr::C::new(re, 0.)).collect(),
            ..Default::default()
        });
        let mut doc = Document::new("karplus.dx".into(), raw, Options::default()).unwrap();
        let base = Analysis {
            initial: prediction.system.clone(),
            lines: spin::lines(&fit.system, axis.frequency_mhz).unwrap(),
            prediction,
            fit,
            checks: Err("none".into()),
            fragment: None,
            local_error: None,
        };
        let flagged = base.geometry_review(&mol, &axis);
        assert!(flagged[0].review);
        doc.analysis = Some(Arc::new(base.clone()));
        let mut w = Workspace::default();
        w.docs.push(doc);
        w.molecule = Some(mol.clone());
        let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(report.contains("Karplus review · vicinal ³JHH (Hz)"));
        assert!(report.contains("Check geometry · Review |J| over 4 Hz"));

        // Constrained J near a search limit or narrow window withholds the UI flag.
        let mut clipped = base.clone();
        clipped.fit.coupling_bounds_hz[0] = [3.95, 8.0];
        let checks = clipped.geometry_review(&mol, &axis);
        assert!(!checks[0].review && checks[0].note.contains("constrained"));

        // Poor match or high local residual withholds the UI flag.
        let mut poor = base.clone();
        poor.local_error = Some(0.4);
        let checks = poor.geometry_review(&mol, &axis);
        assert!(!checks[0].review && checks[0].note.contains("residuals"));

        // Flat drawing (no 3D conformers) prints the unavailable note instead.
        let mut flat = mol.clone();
        flat.conformers.clear();
        w.molecule = Some(flat);
        let flat_report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(flat_report.contains("Karplus review unavailable"));

        // Stale structure revision produces no Karplus rows and marks review unavailable.
        let mut edited = mol;
        edited.revision = "edited".into();
        w.molecule = Some(edited);
        let stale_report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(!stale_report.contains("Karplus review · vicinal"));
        assert!(stale_report.contains("Karplus review unavailable"));
    }

    #[test]
    fn external_2d_traces_and_volumes_round_trip_and_export() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        // Switch to HSQC (index 2)
        let _ = w.update(Msg::Switch(2));
        assert_eq!(w.docs[2].spectrum.axes.len(), 2);

        // Auto resolves linked 1H on F2 and 13C on F1
        assert_eq!(w.resolved_2d_trace(&w.docs[2], 0).map(|(i, _)| i), Some(0));
        assert_eq!(w.resolved_2d_trace(&w.docs[2], 1).map(|(i, _)| i), Some(1));

        // Cycle F2 -> Projection -> External(1H)
        let _ = w.update(Msg::CycleTrace2D(0));
        assert_eq!(w.docs[2].f2_trace, TraceSource::Projection);
        assert!(w.resolved_2d_trace(&w.docs[2], 0).is_none());
        let _ = w.update(Msg::CycleTrace2D(0));
        assert!(matches!(w.docs[2].f2_trace, TraceSource::External { .. }));
        assert_eq!(w.resolved_2d_trace(&w.docs[2], 0).map(|(i, _)| i), Some(0));

        // Auto-box primary 2D cross-peaks (strictly non-overlapping)
        let _ = w.update(Msg::AutoVolumes2D);
        let count = w.docs[2].volumes_2d.len();
        assert!(
            count >= 4,
            "expected at least 4 HSQC volume boxes, got {count}"
        );
        for i in 0..count {
            for j in i + 1..count {
                let other = &w.docs[2].volumes_2d[j];
                assert!(
                    !w.docs[2].volumes_2d[i].overlaps(other.x_ppm, other.y_ppm),
                    "auto volume boxes {i} and {j} must not overlap"
                );
            }
        }
        assert!(w.docs[2].volume_scale().is_some());

        // Keyboard stepping works on 2D Volumes sheet and clears on CrossPeak
        let _ = w.update(Msg::Sheet(Sheet::Integrals));
        let _ = w.update(Msg::SelectVolume2D(0));
        assert_eq!(w.selected_volume_2d, Some(0));
        let _ = w.update(Msg::Step(1));
        assert_eq!(w.selected_volume_2d, Some(1));
        let _ = w.update(Msg::Plot(plot::Action::CrossPeak(2.0, 30.0)));
        assert_eq!(w.selected_volume_2d, None);

        // Set volume reference & units, test undo/redo
        let _ = w.update(Msg::VolumeReference2D(1));
        assert_eq!(w.docs[2].volume_reference, Some(1));
        let _ = w.update(Msg::VolumeUnits2D(3));
        assert_eq!(w.docs[2].volume_units, 3);
        let _ = w.update(Msg::RemoveVolume2D(0));
        assert_eq!(w.docs[2].volumes_2d.len(), count - 1);
        assert_eq!(w.docs[2].volume_reference, Some(0));
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[2].volumes_2d.len(), count);
        assert_eq!(w.docs[2].volume_reference, Some(1));

        // Failed 2D drag outside sweep does not pollute undo history
        let undo_before = w.snapshots.len();
        let _ = w.update(Msg::Plot(plot::Action::Integrate2D(
            [999.0, 998.0],
            [999.0, 998.0],
        )));
        assert_eq!(w.snapshots.len(), undo_before);
        assert_eq!(w.docs[2].volumes_2d.len(), count);

        // Analysis report and 2D publication figure include external traces and volumes
        let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(report.contains("Cross-peak volumes"));
        assert!(report.contains("Volume (intensity × ppm²)"));
        let fig_input = crate::figure::FigureInput::from_workspace(&w).unwrap();
        assert!(fig_input.f2_trace.is_some());
        assert!(fig_input.f1_trace.is_some());
        let fig_scene =
            crate::figure::build_scene(&fig_input, &crate::figure::FigureOptions::default());
        let fig_svg = crate::figure::render_svg(&fig_scene, false);
        assert!(fig_svg.contains("id=\"volumes-2d\""));

        // .renmr study archive round-trip preserves 2D trace modes & volume boxes
        let (_, archive) = crate::project::save(&w).expect("save study");
        let restored = crate::project::load(&archive).expect("load study");
        let r_hsqc = &restored.docs[2];
        assert_eq!(r_hsqc.f2_trace, w.docs[2].f2_trace);
        assert_eq!(r_hsqc.f1_trace, w.docs[2].f1_trace);
        assert_eq!(r_hsqc.volumes_2d.len(), w.docs[2].volumes_2d.len());
        assert_eq!(r_hsqc.volume_reference, Some(1));
        assert_eq!(r_hsqc.volume_units, 3);
    }

    #[test]
    fn external_2d_trace_duplicate_names_unlinked_auto_and_sweep_bounds() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        // Duplicate the 1H document with the exact same name (like Bruker "1" or "Difference")
        let mut dup = w.docs[0].clone();
        dup.name = w.docs[0].name.clone();
        w.docs.push(dup);
        let dup_idx = w.docs.len() - 1;
        let _ = w.update(Msg::Switch(2));

        // Auto starts on first 1H (0). Cycling F2 must visit duplicate 1H (dup_idx) -> Projection -> first 1H (0).
        assert_eq!(w.resolved_2d_trace(&w.docs[2], 0).map(|(i, _)| i), Some(0));
        let _ = w.update(Msg::CycleTrace2D(0));
        assert_eq!(
            w.resolved_2d_trace(&w.docs[2], 0).map(|(i, _)| i),
            Some(dup_idx)
        );
        let _ = w.update(Msg::CycleTrace2D(0));
        assert_eq!(w.docs[2].f2_trace, TraceSource::Projection);
        assert!(w.resolved_2d_trace(&w.docs[2], 0).is_none());
        let _ = w.update(Msg::CycleTrace2D(0));
        assert_eq!(w.resolved_2d_trace(&w.docs[2], 0).map(|(i, _)| i), Some(0));

        // Unlinked 2D in a different sample folder must NOT auto-attach another sample's 1D
        w.demo = false;
        let mut foreign_2d = w.docs[2].clone();
        foreign_2d.name = "other-sample/hsqc".into();
        foreign_2d.include = false;
        foreign_2d.linked = false;
        foreign_2d.f2_trace = TraceSource::Auto;
        foreign_2d.f1_trace = TraceSource::Auto;
        w.docs.push(foreign_2d);
        let f_idx = w.docs.len() - 1;
        let _ = w.update(Msg::Switch(f_idx));
        assert!(
            w.resolved_2d_trace(&w.docs[f_idx], 0).is_none(),
            "foreign unlinked 2D must not auto-attach another sample's 1D"
        );
        // Explicit cycling still lets the user attach it manually if desired
        let _ = w.update(Msg::CycleTrace2D(0));
        assert!(w.resolved_2d_trace(&w.docs[f_idx], 0).is_some());

        // External 1D whose sweep does not overlap the 2D axis range returns false
        let off_range_1d = renmr::Dataset {
            axes: vec![renmr::Axis {
                nucleus: "1H".into(),
                points: 128,
                frequency_mhz: 500.0,
                width_hz: 500.0,
                center_ppm: 50.0,
                ..Default::default()
            }],
            data: vec![renmr::C::new(1.0, 0.0); 128],
            processed: true,
            ..Default::default()
        };
        assert!(!crate::plot::external_trace_covers(
            &off_range_1d,
            &w.docs[2].spectrum.axes[0],
            [0.0, 1.0],
        ));
    }

    #[test]
    fn mixed_sign_and_crowded_2d_volumes_and_recompute_drop_outside_sweep() {
        let nx = 64;
        let ny = 48;
        let f2 = renmr::Axis {
            nucleus: "1H".into(),
            points: nx,
            frequency_mhz: 500.0,
            width_hz: 5000.0,
            center_ppm: 5.0,
            ..Default::default()
        };
        let f1 = renmr::Axis {
            nucleus: "13C".into(),
            points: ny,
            frequency_mhz: 125.7,
            width_hz: 15000.0,
            center_ppm: 60.0,
            ..Default::default()
        };
        let mut data = vec![renmr::C::new(0.0, 0.0); nx * ny];
        // Two closely spaced peaks of opposite sign (tests mixed-sign caution & crowded auto-box)
        for j in 0..ny {
            for i in 0..nx {
                let d1 = ((i as f64 - 28.0) / 1.5).powi(2) + ((j as f64 - 20.0) / 1.5).powi(2);
                let d2 = ((i as f64 - 33.0) / 1.5).powi(2) + ((j as f64 - 22.0) / 1.5).powi(2);
                data[j * nx + i].re = 120.0 * (-d1).exp() - 100.0 * (-d2).exp();
            }
        }
        let ds = Arc::new(renmr::Dataset {
            axes: vec![f2.clone(), f1.clone()],
            data,
            processed: true,
            experiment: "hsqc".into(),
            ..Default::default()
        });
        let mut doc = Document::new("mixed-2d".into(), ds, Options::default()).unwrap();
        // Auto-box closely spaced peaks -> strictly non-overlapping
        let added = doc.auto_volumes_2d();
        assert!(added >= 2);
        for i in 0..doc.volumes_2d.len() {
            for j in i + 1..doc.volumes_2d.len() {
                let other = &doc.volumes_2d[j];
                assert!(!doc.volumes_2d[i].overlaps(other.x_ppm, other.y_ppm));
            }
        }
        // Single box spanning both opposite-sign peaks -> mixed_sign caution
        doc.volumes_2d.clear();
        let x_hi = f2.ppm(24);
        let x_lo = f2.ppm(38);
        let y_hi = f1.ppm(16);
        let y_lo = f1.ppm(26);
        let idx = doc.add_volume_2d([x_hi, x_lo], [y_hi, y_lo]).unwrap();
        assert!(doc.volumes_2d[idx].mixed_sign);
        assert!(doc.volumes_2d[idx].caution());

        let mut w = Workspace::default();
        w.docs.push(doc);
        let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(report.contains("Mixed sign"));
        assert!(report.contains("≈"));

        // Shifting the plane far away drops the out-of-sweep box and reports count
        let dropped = w.docs[0].recompute_volumes_2d(200.0, 0.0);
        assert_eq!(dropped, 1);
        assert!(w.docs[0].volumes_2d.is_empty());
    }

    #[test]
    fn multi_spectrum_stack_modes_nucleus_grouping_batch_processing_and_round_trip() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        // Add two more 1H experiments (simulating a kinetic / VT series)
        for k in 2..=3 {
            let mut copy = w.docs[0].clone();
            copy.name = format!("Ethyl acetoacetate/Run {k}");
            w.docs.push(copy);
        }
        let run2 = w.docs.len() - 2;
        let run3 = w.docs.len() - 1;

        // Nucleus grouping puts all 3 1H together, 13C separate, HSQC separate
        let groups = w.nucleus_groups();
        assert_eq!(groups.len(), 3);
        assert_eq!(groups[0].1.len(), 3);

        // Cross-nucleus overlay (13C on 1H) must be ignored
        let _ = w.update(Msg::Overlay(1));
        assert!(w.overlays.is_empty());

        // StackAllSameNucleus adds both 1H peers and switches to Vertical stack
        let _ = w.update(Msg::StackAllSameNucleus);
        assert_eq!(w.overlays, vec![run2, run3]);
        assert_eq!(w.stack.mode, StackMode::Vertical);

        // Switching to a trace inside the stack preserves fixed series order & colors (I3)
        let slot_run2 = w.overlay_color_slot(run2);
        let slot_run3 = w.overlay_color_slot(run3);
        let _ = w.update(Msg::Switch(run2));
        assert_eq!(w.active, run2);
        assert_eq!(w.overlays, vec![0, run3]);
        assert_eq!(w.overlay_color_slot(run3), slot_run3);
        let _ = w.update(Msg::Switch(run3));
        assert_eq!(w.overlays, vec![0, run2]);
        let _ = w.update(Msg::Switch(0));
        assert_eq!(w.overlays, vec![run2, run3]);
        assert_eq!(w.overlay_color_slot(run2), slot_run2);
        let _ = w.update(Msg::Switch(run2));

        // Switching to Staggered & SameScale updates settings and clamps bounds
        let _ = w.update(Msg::StackMode(StackMode::Staggered));
        let _ = w.update(Msg::StackScale(StackScale::TrueScale));
        let _ = w.update(Msg::StackSpacing(200));
        let _ = w.update(Msg::StackStagger(99));
        assert_eq!(w.stack.spacing, 120);
        assert_eq!(w.stack.stagger, 35);

        // Difference spectrum ignores Normalized scale toggle (I8)
        w.docs[run2].difference = Some("sample - blank".into());
        let _ = w.update(Msg::StackScale(StackScale::Normalized));
        assert_eq!(w.stack.scale, StackScale::TrueScale);
        w.docs[run2].difference = None;

        // .renmr save/load round-trips overlays and stack settings
        let (_, archive) = crate::project::save(&w).expect("save study");
        let restored = crate::project::load(&archive).expect("load study");
        assert_eq!(restored.overlays, vec![0, run3]);
        assert_eq!(restored.stack.mode, StackMode::Staggered);
        assert_eq!(restored.stack.scale, StackScale::TrueScale);
        assert_eq!(restored.stack.spacing, 120);
        assert_eq!(restored.stack.stagger, 35);

        // Batch processing applies updated shift_ppm across all 3 compared 1H spectra in one undoable edit
        let before_centers: Vec<f64> = [0, run2, run3]
            .iter()
            .map(|&i| w.docs[i].spectrum.axes[0].center_ppm)
            .collect();
        let _ = w.update(Msg::Parameter(2, "0.25".into()));
        let base_opts = w.processing_options(&w.docs[w.active]).unwrap();
        let active_applied = w.docs[w.active].settings.clone();
        let active_raw = !w.docs[w.active].raw.processed;
        let mut updated = Vec::new();
        for idx in w.batch_processing_targets() {
            let opts = if idx == w.active {
                base_opts.clone()
            } else {
                options_for_target(&base_opts, &active_applied, active_raw, &w.docs[idx])
            };
            let doc =
                Document::new(w.docs[idx].name.clone(), w.docs[idx].raw.clone(), opts).unwrap();
            updated.push((idx, doc));
        }
        let job = w.job;
        let _ = w.update(Msg::Finished(
            job,
            Ok(Work::BatchProcess(updated, 0, Vec::new())),
        ));
        assert!(w.status.contains("Applied processing to 3 spectra"));
        assert!(
            w.history_tip(false)
                .is_some_and(|t| t.contains("3 spectra"))
        );
        assert!(!w.last_applied_processing());
        // Stack stays intact after batch processing
        assert_eq!(w.overlays, vec![0, run3]);
        for (&idx, &old_c) in [0, run2, run3].iter().zip(&before_centers) {
            assert!(
                ((w.docs[idx].spectrum.axes[0].center_ppm - old_c) - 0.25).abs() < 1e-4,
                "doc {idx} should shift by +0.25 ppm"
            );
        }
        // Single Cmd/Ctrl+Z reverts all 3 spectra at once
        let _ = w.update(Msg::Restore);
        for (&idx, &old_c) in [0, run2, run3].iter().zip(&before_centers) {
            assert!((w.docs[idx].spectrum.axes[0].center_ppm - old_c).abs() < 1e-6);
        }

        // Switching to 2D HSQC clears 1D overlays
        let _ = w.update(Msg::Switch(2));
        assert!(w.overlays.is_empty());
    }

    #[test]
    fn batch_options_for_target_protects_mixed_domains_real_only_and_individual_shifts() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let raw_doc = w.docs[0].clone();

        // Build a real-only vendor-processed 1H document (can_phase_1d == false)
        let mut proc_real_ds = (*raw_doc.spectrum).clone();
        proc_real_ds.processed = true;
        for c in &mut proc_real_ds.data {
            c.im = 0.0;
        }
        let mut proc_real = Document::new(
            "SampleA/10/pdata/1".into(),
            Arc::new(proc_real_ds),
            Options::default(),
        )
        .unwrap();
        assert!(!proc_real.can_phase_1d);
        proc_real.settings.shift_ppm = 0.12;

        // Build a complex vendor-processed 1H document (can_phase_1d == true)
        let mut proc_cplx_ds = (*raw_doc.spectrum).clone();
        proc_cplx_ds.processed = true;
        proc_cplx_ds.data[10].im = 1.0;
        let mut proc_cplx = Document::new(
            "SampleB/10/pdata/1".into(),
            Arc::new(proc_cplx_ds),
            Options::default(),
        )
        .unwrap();
        assert!(proc_cplx.can_phase_1d);
        proc_cplx.settings.shift_ppm = -0.05;

        // 1. Raw active -> raw target with edited LB but unedited shift keeps target's own shift (I1)
        let mut raw_target = raw_doc.clone();
        raw_target.settings.shift_ppm = 0.33;
        let mut raw_base = raw_doc.settings.clone();
        raw_base.lb_hz = Some(1.5);
        let mapped = options_for_target(&raw_base, &raw_doc.settings, true, &raw_target);
        assert_eq!(mapped.lb_hz, Some(1.5));
        assert_eq!(mapped.shift_ppm, 0.33);

        // 2. Raw active -> processed targets never send FID phase/LB/ZF to processed data (B3)
        let mut raw_phased = raw_doc.settings.clone();
        raw_phased.phase0 = 45.0;
        raw_phased.lb_hz = Some(2.0);
        raw_phased.zero_fill = 4;
        let mapped_real = options_for_target(&raw_phased, &raw_doc.settings, true, &proc_real);
        assert_eq!(mapped_real.phase0, 0.0);
        assert!(!mapped_real.auto_phase);
        assert_eq!(mapped_real.lb_hz, None);
        assert_eq!(mapped_real.zero_fill, 1);
        assert_eq!(mapped_real.shift_ppm, 0.12);
        let mapped_cplx = options_for_target(&raw_phased, &raw_doc.settings, true, &proc_cplx);
        assert_eq!(mapped_cplx.phase0, 0.0);
        assert_eq!(mapped_cplx.shift_ppm, -0.05);

        // 3. Processed active -> raw target never disables raw auto_phase/baseline/zero_fill (B3)
        let mut proc_base = proc_cplx.settings.clone();
        proc_base.shift_ppm = 0.20;
        let mapped_raw = options_for_target(&proc_base, &proc_cplx.settings, false, &raw_target);
        assert!(mapped_raw.auto_phase);
        assert!(mapped_raw.baseline);
        assert_eq!(mapped_raw.zero_fill, raw_target.settings.zero_fill);
        assert_eq!(mapped_raw.shift_ppm, 0.20);

        // 4. Processed complex active with manual phase -> real-only processed target clears phase so Document::new succeeds (B3)
        let mut proc_phase_base = proc_cplx.settings.clone();
        proc_phase_base.phase0 = 30.0;
        proc_phase_base.baseline = true;
        let mapped_real_from_proc =
            options_for_target(&proc_phase_base, &proc_cplx.settings, false, &proc_real);
        assert_eq!(mapped_real_from_proc.phase0, 0.0);
        assert!(mapped_real_from_proc.baseline);
        assert!(
            Document::new(
                proc_real.name.clone(),
                proc_real.raw.clone(),
                mapped_real_from_proc
            )
            .is_ok()
        );

        // 5. Bruker pdata duplicate labels disambiguate by parent folder (I4) and difference docs are excluded from implicit "all" (I1)
        let mut diff_doc = raw_doc.clone();
        diff_doc.name = "SampleA/Difference".into();
        diff_doc.difference = Some("sample - blank".into());
        w.docs = vec![raw_doc, proc_real, proc_cplx, diff_doc];
        w.active = 0;
        assert_eq!(w.trace_label_for(1), "SampleA · 10 · processed 1");
        assert_eq!(w.trace_label_for(2), "SampleB · 10 · processed 1");
        let implicit_targets = w.batch_processing_targets();
        assert!(!implicit_targets.contains(&3));
    }

    fn make_synthetic_13c_doc(
        name: &str,
        experiment: &str,
        peaks: &[(f64, f64)],
        mixed_sign: bool,
    ) -> Document {
        let points = 4096usize;
        let freq_mhz = 125.77;
        let center_ppm = 110.0;
        let width_ppm = 220.0;
        let width_hz = width_ppm * freq_mhz;
        let axis = renmr::Axis {
            nucleus: "13C".into(),
            points,
            width_hz,
            frequency_mhz: freq_mhz,
            center_ppm,
            mode: renmr::Mode::Direct,
            delay: 0.0,
            conjugate: false,
        };
        let mut data = vec![renmr::C::new(0.0, 0.0); points];
        let step = axis.step_ppm();
        let gamma = 0.08;
        for (i, slot) in data.iter_mut().enumerate() {
            let ppm = axis.ppm(i);
            let mut val = 0.0;
            for &(pos, amp) in peaks {
                let d = (ppm - pos) / gamma;
                val += amp / (1.0 + d * d);
            }
            slot.re = val;
        }
        assert!(step > 0.0);
        let ds = Dataset {
            vendor: "Synthetic".into(),
            experiment: experiment.into(),
            solvent: "CDCl3".into(),
            processed: true,
            mixed_sign: Some(mixed_sign),
            axes: vec![axis],
            data,
            ..Default::default()
        };
        let opts = Options {
            auto_phase: false,
            baseline: false,
            mixed_sign: Some(mixed_sign),
            ..Default::default()
        };
        Document::new(name.into(), Arc::new(ds), opts).expect("synthetic 13C doc")
    }

    #[test]
    fn dept_carbon_typing_si_report_polarity_override_and_persistence() {
        let c13 = make_synthetic_13c_doc(
            "SampleA/13C",
            "zgpg30",
            &[
                (172.0, 40.0), // C (carbonyl)
                (68.5, 80.0),  // CH
                (42.0, 85.0),  // CH2
                (14.2, 100.0), // CH3
            ],
            false,
        );
        // Intentionally inverted DEPT-135 (CH/CH3 negative, CH2 positive -> triggers polarity warning!)
        let dept135_inv = make_synthetic_13c_doc(
            "SampleA/DEPT135",
            "deptsp135",
            &[(68.5, -80.0), (42.0, 85.0), (14.2, -100.0)],
            true,
        );
        let dept90 = make_synthetic_13c_doc("SampleA/DEPT90", "deptsp90", &[(68.5, 75.0)], false);
        // Unrelated foreign-sample DEPT-135 must NOT leak into SampleA
        let foreign = make_synthetic_13c_doc(
            "OtherSample/DEPT135",
            "deptsp135",
            &[(172.0, 90.0), (42.0, 90.0)],
            true,
        );

        let mut w = Workspace {
            docs: vec![c13, dept135_inv, dept90, foreign],
            active: 0,
            ..Default::default()
        };

        // 1. Only SampleA's DEPT-135 & DEPT-90 are associated (foreign sample excluded!)
        let sources = w.carbon_edit_sources(0);
        assert_eq!(sources.len(), 2);
        assert_eq!(sources[0].0, 1);
        assert_eq!(sources[1].0, 2);

        // 2. Inverted DEPT-135 triggers a polarity warning
        let warns = Workspace::carbon_polarity_warnings_from_sources(&sources);
        assert_eq!(warns.len(), 1);
        assert_eq!(warns[0].0, 1);

        // 3. Flip polarity via undoable Msg::ToggleEditPolarity(1)
        let _ = w.update(Msg::ToggleEditPolarity(1));
        assert!(w.docs[1].invert_edit_sign);
        assert!(
            Workspace::carbon_polarity_warnings_from_sources(&w.carbon_edit_sources(0)).is_empty()
        );

        // 4. All four carbon types resolve cleanly!
        let t_c = w.carbon_typing_for(0, 172.0).unwrap();
        let t_ch = w.carbon_typing_for(0, 68.5).unwrap();
        let t_ch2 = w.carbon_typing_for(0, 42.0).unwrap();
        let t_ch3 = w.carbon_typing_for(0, 14.2).unwrap();
        assert_eq!(t_c.kind, process::CarbonType::C);
        assert_eq!(t_ch.kind, process::CarbonType::CH);
        assert_eq!(t_ch2.kind, process::CarbonType::CH2);
        assert_eq!(t_ch3.kind, process::CarbonType::CH3);

        // 5. Journal SI text includes unambiguous multiplicities in ACS and LaTeX
        let acs = crate::si::generate(&w, crate::si::SiOptions::default());
        assert!(acs.text.contains("172.0 (C)"), "ACS text: {}", acs.text);
        assert!(acs.text.contains("68.5 (CH)"), "ACS text: {}", acs.text);
        assert!(acs.text.contains("42.0 (CH₂)"), "ACS text: {}", acs.text);
        assert!(acs.text.contains("14.2 (CH₃)"), "ACS text: {}", acs.text);

        let latex = crate::si::generate(
            &w,
            crate::si::SiOptions {
                style: crate::si::SiStyle::Latex,
                ..Default::default()
            },
        );
        assert!(
            latex.text.contains("42.0 (CH$_2$)"),
            "LaTeX: {}",
            latex.text
        );
        assert!(
            latex.text.contains("14.2 (CH$_3$)"),
            "LaTeX: {}",
            latex.text
        );

        // All linked 1D skips redundant DEPT-135/DEPT-90 paragraphs when broadband 13C is present
        w.docs[1].include = true;
        w.docs[2].include = true;
        let all_si = crate::si::generate(
            &w,
            crate::si::SiOptions {
                all_linked_1d: true,
                ..Default::default()
            },
        );
        assert_eq!(all_si.text.matches("NMR (").count(), 1);

        // 6. Without DEPT-90, CH & CH3 stay ambiguous (CH/CH₃) and SI omits them with explicit warning
        let saved_dept90 = w.docs.remove(2);
        let ambig_ch = w.carbon_typing_for(0, 68.5).unwrap();
        assert_eq!(ambig_ch.kind, process::CarbonType::ChOrCh3);
        let acs_ambig = crate::si::generate(&w, crate::si::SiOptions::default());
        assert!(!acs_ambig.text.contains("68.5 (CH)"));
        assert!(!acs_ambig.text.contains("14.2 (CH₃)"));
        assert!(acs_ambig.text.contains("42.0 (CH₂)"));
        assert!(
            acs_ambig
                .warnings
                .iter()
                .any(|m| m.contains("CH/CH₃ ambiguity")),
            "warnings: {:?}",
            acs_ambig.warnings
        );

        // 7. Manual override resolves 68.5 ppm to CH, supports undo/redo, and survives .renmr round-trip
        let _ = w.update(Msg::SetCarbonType(68.5, Some(process::CarbonType::CH)));
        let ov = w.carbon_typing_for(0, 68.5).unwrap();
        assert_eq!(ov.kind, process::CarbonType::CH);
        assert!(ov.manual);

        // Analysis report includes Carbon multiplicity TSV table
        let (_, report_bytes) = crate::export::workspace_report(&w);
        let report = String::from_utf8(report_bytes).unwrap();
        assert!(report.contains("Carbon multiplicity (DEPT / APT / HSQC)"));
        assert!(report.contains("68.50\tCH\tManual"));
        assert!(report.contains("42.00\tCH₂\tInferred"));

        // .renmr save/load preserves manual carbon_types, invert_edit_sign, and edit_role
        let _ = w.update(Msg::SetEditRole(1, process::CarbonEditRole::Dept135));
        let (_, archive) = crate::project::save(&w).expect("save study");
        let restored = crate::project::load(&archive).expect("load study");
        assert_eq!(
            restored.docs[0].manual_carbon_type(68.5),
            Some(process::CarbonType::CH)
        );
        assert!(restored.docs[1].invert_edit_sign);
        assert_eq!(restored.docs[1].edit_role, process::CarbonEditRole::Dept135);

        // Re-anchoring shifts manual carbon_types when referencing changes by +0.5 ppm
        let mut shifted_doc = w.docs[0].clone();
        let mut opts = shifted_doc.settings.clone();
        opts.shift_ppm = 0.5;
        let reprocessed =
            Document::new(shifted_doc.name.clone(), shifted_doc.raw.clone(), opts).unwrap();
        let _ = merge_reprocessed_doc(&mut shifted_doc, reprocessed, false);
        assert_eq!(
            shifted_doc.manual_carbon_type(69.0),
            Some(process::CarbonType::CH)
        );

        // Undo reverts edit_role, then reverts manual carbon type
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[1].edit_role, process::CarbonEditRole::Auto);
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].manual_carbon_type(68.5), None);
        let _ = saved_dept90;
    }

    #[test]
    fn dept_edge_cases_magnitude_hsqc_manual_role_negative_peaks_flat_folder_and_dmso() {
        // B1: Raw 2D hsqcedetgp loaded via Document::new in default magnitude mode MUST NOT classify as EditedHsqc
        let mut demo = Workspace::default();
        let _ = demo.update(Msg::Demo);
        let mut raw_hsqc = (*demo.docs[2].raw).clone();
        raw_hsqc.experiment = "hsqcedetgpsisp2.3".into();
        let mag_doc = Document::new(
            "Sample/hsqc".into(),
            Arc::new(raw_hsqc.clone()),
            Options {
                auto_phase: false,
                baseline: false,
                signed_2d: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            mag_doc.effective_edit_kind(),
            Some(process::CarbonEditKind::Hsqc),
            "Raw magnitude edited HSQC must stay standard Hsqc"
        );
        let signed_doc = Document::new(
            "Sample/hsqc".into(),
            Arc::new(raw_hsqc),
            Options {
                auto_phase: false,
                baseline: false,
                signed_2d: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            signed_doc.effective_edit_kind(),
            Some(process::CarbonEditKind::EditedHsqc),
            "Signed 2D edited HSQC classifies as EditedHsqc"
        );

        // B2: Manual DEPT-135 role on a spectrum with empty experiment string & positive-only picking
        // MUST still detect negative CH2 peaks rather than misclassifying CH2 as quaternary C!
        let c13 = make_synthetic_13c_doc(
            "Sample/13C",
            "zgpg30",
            &[(172.0, 50.0), (42.0, 85.0), (14.2, 100.0)],
            false,
        );
        let dept_no_meta = make_synthetic_13c_doc(
            "Sample/exp2",
            "",
            &[(42.0, -85.0), (14.2, 100.0)],
            false, // positive-only picking!
        );
        let mut w = Workspace {
            docs: vec![c13, dept_no_meta],
            active: 0,
            ..Default::default()
        };
        let _ = w.update(Msg::SetEditRole(1, process::CarbonEditRole::Dept135));
        let ch2 = w.carbon_typing_for(0, 42.0).unwrap();
        let c_q = w.carbon_typing_for(0, 172.0).unwrap();
        assert_eq!(ch2.kind, process::CarbonType::CH2);
        assert_eq!(c_q.kind, process::CarbonType::C);

        // M3: Manual override disagreeing with unambiguous inferred CH2 keeps override AND warns
        let _ = w.update(Msg::SetCarbonType(42.0, Some(process::CarbonType::CH3)));
        let disagreed = w.carbon_typing_for(0, 42.0).unwrap();
        assert_eq!(disagreed.kind, process::CarbonType::CH3);
        assert!(disagreed.manual);
        assert!(
            disagreed
                .caution
                .as_deref()
                .unwrap_or("")
                .contains("differs from inferred CH₂")
        );

        // I4: Two samples sharing one flat folder (`data/`) must NOT auto-mix when nothing is linked
        let sample_a = make_synthetic_13c_doc("data/A_13C", "zgpg30", &[(172.0, 50.0)], false);
        let sample_b = make_synthetic_13c_doc("data/B_13C", "zgpg30", &[(14.2, 100.0)], false);
        let sample_b_dept =
            make_synthetic_13c_doc("data/B_DEPT135", "deptsp135", &[(14.2, 100.0)], true);
        let w_flat = Workspace {
            docs: vec![sample_a, sample_b, sample_b_dept],
            active: 0,
            ..Default::default()
        };
        assert!(
            w_flat.carbon_edit_sources(0).is_empty(),
            "Flat folder with two 13C samples must not auto-mix"
        );

        // I7: DMSO-d6 solvent carbon (~39.52 ppm) must NOT be typed as quaternary C when absent in DEPT
        let mut dmso_c13 =
            make_synthetic_13c_doc("DMSO/13C", "zgpg30", &[(39.52, 100.0), (14.2, 90.0)], false);
        let mut dmso_ds = (*dmso_c13.spectrum).clone();
        dmso_ds.solvent = "DMSO-d6".into();
        dmso_c13.spectrum = Arc::new(dmso_ds);
        let dmso_dept = make_synthetic_13c_doc("DMSO/DEPT135", "deptsp135", &[(14.2, 90.0)], true);
        let w_dmso = Workspace {
            docs: vec![dmso_c13, dmso_dept],
            active: 0,
            ..Default::default()
        };
        assert!(
            w_dmso.carbon_typing_for(0, 39.52).is_none(),
            "DMSO-d6 solvent peak must not be falsely typed as quaternary C"
        );
        assert_eq!(
            w_dmso.carbon_typing_for(0, 14.2).unwrap().kind,
            process::CarbonType::ChOrCh3
        );
    }

    #[test]
    fn qnmr_purity_ratio_relaxation_report_persistence_and_reanchor() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        assert!(w.docs[0].groups.len() >= 3);
        // Demo bmse000944 1H is a raw Bruker FID: AQ and Bruker D[1] should both populate!
        assert!(
            w.docs[0].qnmr_aq_s().is_some_and(|a| a > 0.5),
            "Raw 1D FID should expose AQ"
        );
        assert!(
            w.docs[0].raw.relaxation_delay_s.is_some(),
            "Bruker acqus D[1] should populate relaxation_delay_s"
        );
        assert!(!w.docs[0].qnmr.d1_s.is_empty());

        let _ = w.update(Msg::Tab(Tab::Qnmr));
        let _ = w.update(Msg::QnmrPreset("dmso2"));
        assert_eq!(w.docs[0].qnmr.std_name, "Dimethyl sulfone (DMSO₂)");
        assert_eq!(w.docs[0].qnmr.std_mw, "94.13");
        assert_eq!(w.docs[0].qnmr.std_n, "6");

        // Auto-fill analyte MW from the loaded ethyl acetoacetate structure (C6H10O3 ≈ 130.14)
        let _ = w.update(Msg::QnmrUseStructureMw);
        let mw_parsed: f64 = w.docs[0].qnmr.analyte_mw.parse().unwrap();
        assert!((mw_parsed - 130.14).abs() < 0.05, "got {mw_parsed}");

        // Bind first group as standard and second + third groups as analytes
        let p0 = w.docs[0].groups[0].ppm;
        let p1 = w.docs[0].groups[1].ppm;
        let p2 = w.docs[0].groups[2].ppm;
        w.selected = Some(p0);
        let _ = w.update(Msg::QnmrSetStandard);
        assert_eq!(w.docs[0].qnmr.std_ppm, Some(p0));

        // Selecting the same signal as analyte must be rejected
        let _ = w.update(Msg::QnmrAddAnalyte);
        assert!(w.docs[0].qnmr.analyte_signals.is_empty());

        w.selected = Some(p1);
        let _ = w.update(Msg::QnmrAddAnalyte);
        // Duplicate analyte must be rejected
        let _ = w.update(Msg::QnmrAddAnalyte);
        assert_eq!(w.docs[0].qnmr.analyte_signals.len(), 1);

        w.selected = Some(p2);
        let _ = w.update(Msg::QnmrAddAnalyte);
        assert_eq!(w.docs[0].qnmr.analyte_signals.len(), 2);
        let _ = w.update(Msg::QnmrAnalyteN(0, "2".into()));
        let _ = w.update(Msg::QnmrAnalyteN(1, "3".into()));

        // Enter masses, theoretical mmol, and T1/d1 for quantitative check
        let _ = w.update(Msg::QnmrField(QnmrField::StdMass, "5.00".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::SampleMass, "12.00".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::TheoreticalMmol, "0.100".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::D1, "30".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::T1Std, "4.0".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::T1Analyte, "3.5".into()));
        let _ = w.update(Msg::QnmrFlipAngle(90));

        let (input, res) = w.docs[0]
            .qnmr_evaluate()
            .expect("evaluated")
            .expect("valid qNMR");
        assert!(res.purity_pct.is_some());
        assert!(res.purity_expanded_u_pct.is_some());
        assert!(res.yield_pct.is_some());
        assert_eq!(res.per_signal_ratios.len(), 2);
        assert_eq!(
            res.relaxation.status,
            renmr::qnmr::RelaxationStatus::Quantitative
        );
        assert!(!res.contributors.is_empty());

        // Short d1 triggers Incomplete relaxation guard
        let _ = w.update(Msg::QnmrField(QnmrField::D1, "0.5".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::T1Analyte, "10.0".into()));
        let (_, short_res) = w.docs[0]
            .qnmr_evaluate()
            .expect("evaluated")
            .expect("valid qNMR");
        assert_eq!(
            short_res.relaxation.status,
            renmr::qnmr::RelaxationStatus::Incomplete
        );
        assert!(
            short_res
                .warnings
                .iter()
                .any(|m| m.contains("Incomplete relaxation"))
        );

        // Restore quantitative d1 and check report export + .renmr round-trip
        let _ = w.update(Msg::QnmrField(QnmrField::D1, "30".into()));
        let _ = w.update(Msg::QnmrField(QnmrField::T1Analyte, "3.5".into()));
        let (_, report_bytes) = crate::export::workspace_report(&w);
        let report_txt = String::from_utf8(report_bytes).unwrap();
        assert!(report_txt.contains("Quantitative NMR (qNMR) assay"));
        assert!(report_txt.contains("qNMR purity"));
        assert!(report_txt.contains("Signal #2"));
        assert!(report_txt.contains("MW = 130.14"));
        assert!(report_txt.contains("Automatic Signals windows"));
        assert!(renmr::qnmr::format_summary(&input, &res).contains("Uncertainty budget"));

        // B1: Missing analyte T1 must NOT be marked Quantitative
        let _ = w.update(Msg::QnmrField(QnmrField::T1Analyte, String::new()));
        let (_, partial_res) = w.docs[0].qnmr_evaluate().unwrap().unwrap();
        assert_eq!(
            partial_res.relaxation.status,
            renmr::qnmr::RelaxationStatus::Unchecked
        );
        let _ = w.update(Msg::QnmrField(QnmrField::T1Analyte, "3.5".into()));

        // I4: Switching preset updates preset-derived T1, while manual T1 is preserved
        let _ = w.update(Msg::QnmrField(QnmrField::T1Std, String::new()));
        let _ = w.update(Msg::QnmrPreset("tmb"));
        assert_eq!(w.docs[0].qnmr.t1_std_s, "4");
        let _ = w.update(Msg::QnmrPreset("tcnb"));
        assert_eq!(w.docs[0].qnmr.t1_std_s, "6");
        let _ = w.update(Msg::QnmrField(QnmrField::T1Std, "7.5".into()));
        let _ = w.update(Msg::QnmrPreset("dmso2"));
        assert_eq!(w.docs[0].qnmr.t1_std_s, "7.5");
        let _ = w.update(Msg::QnmrField(QnmrField::T1Std, "4.0".into()));

        // I5: Invalid configured setup prints Evaluation error in the report
        let _ = w.update(Msg::QnmrField(QnmrField::SampleMass, "not-a-num".into()));
        let (_, err_report_bytes) = crate::export::workspace_report(&w);
        let err_report = String::from_utf8(err_report_bytes).unwrap();
        assert!(err_report.contains("Evaluation error:"));
        let _ = w.update(Msg::QnmrField(QnmrField::SampleMass, "12.00".into()));

        let pending = crate::project::prepare_save(&w).expect("prepare save");
        let (_, archive) = pending.encode().expect("encode archive");
        let restored = crate::project::load(&archive).expect("load archive");
        assert_eq!(restored.docs[0].qnmr, w.docs[0].qnmr);
        let (_, restored_res) = restored.docs[0]
            .qnmr_evaluate()
            .expect("restored eval")
            .expect("restored valid");
        assert!((restored_res.purity_pct.unwrap() - res.purity_pct.unwrap()).abs() < 1e-6);

        // Shift reprocessing must re-anchor qNMR ppms cleanly in Signals mode
        let mut shifted_opts = w.docs[0].settings.clone();
        shifted_opts.shift_ppm += 0.25;
        let reprocessed = Document::new(
            w.docs[0].name.clone(),
            Arc::clone(&w.docs[0].raw),
            shifted_opts,
        )
        .unwrap();
        let mut shifted_doc = w.docs[0].clone();
        let _ = merge_reprocessed_doc(&mut shifted_doc, reprocessed, false);
        assert!(
            (shifted_doc.qnmr.std_ppm.unwrap() - (p0 + 0.25)).abs() < 0.02,
            "Standard ppm should shift by +0.25"
        );
        assert!(
            shifted_doc
                .qnmr_evaluate()
                .expect("eval after shift")
                .is_ok(),
            "qNMR evaluation should stay valid after chemical shift referencing"
        );

        // I6: Tab::Qnmr stays sticky across Switch AND Undo (Msg::Restore)
        let _ = w.update(Msg::Switch(1));
        assert_eq!(w.tab, Tab::Qnmr);
        let _ = w.update(Msg::Switch(0));
        let before_reset = w.docs[0].qnmr.clone();
        let _ = w.update(Msg::QnmrReset);
        assert!(w.docs[0].qnmr.std_ppm.is_none());
        let _ = w.update(Msg::Restore);
        assert_eq!(w.tab, Tab::Qnmr, "Undo from qNMR must stay on Tab::Qnmr");
        assert_eq!(w.docs[0].qnmr, before_reset);
    }

    #[test]
    fn qnmr_custom_integrals_split_clear_reprocess_and_19f_region_mode() {
        // 1. Custom ranges: Split & Clear invalidate bindings; Clear never falls back to Signals;
        //    reprocessing with custom_ranges clears qNMR bindings with a note (B2 & B3).
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let _ = w.update(Msg::Integration);
        assert!(w.docs[0].regions.len() >= 3);
        let (hi0, lo0, _) = w.docs[0].regions[0];
        let _ = w.update(Msg::Plot(plot::Action::Resize(0, hi0 + 0.03, lo0)));
        assert!(w.docs[0].custom_ranges);

        let mid0 = 0.5 * (w.docs[0].regions[0].0 + w.docs[0].regions[0].1);
        let mid1 = 0.5 * (w.docs[0].regions[1].0 + w.docs[0].regions[1].1);
        w.selected = Some(mid0);
        let _ = w.update(Msg::QnmrSetStandard);
        w.selected = Some(mid1);
        let _ = w.update(Msg::QnmrAddAnalyte);
        let (_, custom_res) = w.docs[0].qnmr_evaluate().unwrap().unwrap();
        // Custom ranges must NOT emit the automatic-Signals-window warning (I1)
        assert!(
            !custom_res
                .warnings
                .iter()
                .any(|m| m.contains("Automatic Signals windows"))
        );

        // B3: Reprocessing while custom_ranges is active clears bindings & adds a note
        let reprocessed = Document::new(
            w.docs[0].name.clone(),
            Arc::clone(&w.docs[0].raw),
            w.docs[0].settings.clone(),
        )
        .unwrap();
        let mut custom_doc = w.docs[0].clone();
        let outcome = merge_reprocessed_doc(&mut custom_doc, reprocessed, false);
        assert!(custom_doc.qnmr.std_ppm.is_none());
        assert!(custom_doc.qnmr.analyte_signals.is_empty());
        assert!(
            outcome
                .annotation_notes
                .iter()
                .any(|n| n.contains("qNMR signal bindings cleared"))
        );

        // B2: Splitting the bound standard integral clears its qNMR binding
        let _ = w.update(Msg::Plot(plot::Action::Split(mid0)));
        assert!(w.docs[0].qnmr.std_ppm.is_none());
        assert!(w.status.contains("qNMR binding cleared"));

        // B2: Clearing integrals clears all bindings and does NOT fall back to Signals
        let _ = w.update(Msg::Clear);
        assert!(w.docs[0].custom_ranges && w.docs[0].regions.is_empty());
        assert!(w.docs[0].qnmr.analyte_signals.is_empty());
        assert!(w.docs[0].qnmr_resolve_signal(mid1).is_none());

        // 2. 19F region-only spectrum (groups.is_empty()): custom Integrals drive qNMR cleanly
        let n = 4096usize;
        let axis = renmr::Axis {
            nucleus: "19F".into(),
            points: n,
            width_hz: 100.0 * 470.5,
            frequency_mhz: 470.5,
            center_ppm: -80.0,
            ..renmr::Axis::default()
        };
        let mut data = vec![renmr::C::new(0.0, 0.0); n];
        for (i, slot) in data.iter_mut().enumerate() {
            let p = axis.ppm(i);
            // PhCF3 standard at -63.72 (3F, area 3.0) and analyte CF3 at -110.0 (3F, area 1.5)
            slot.re = 3.0 / (1.0 + ((p + 63.72) / 0.05).powi(2))
                + 1.5 / (1.0 + ((p + 110.0) / 0.05).powi(2));
        }
        let raw_19f = Arc::new(renmr::Dataset {
            vendor: "Synthetic".into(),
            experiment: "zgfhigqn".into(),
            solvent: "CDCl3".into(),
            axes: vec![axis],
            data,
            processed: true,
            relaxation_delay_s: Some(25.0),
            ..Default::default()
        });
        let doc_19f = Document::new("19F_qnmr".into(), raw_19f, Options::default()).unwrap();
        assert!(doc_19f.groups.is_empty());
        let mut w19 = Workspace {
            docs: vec![doc_19f],
            active: 0,
            ..Default::default()
        };
        let _ = w19.update(Msg::Plot(plot::Action::Integrate(-62.5, -65.0)));
        let _ = w19.update(Msg::Plot(plot::Action::Integrate(-108.5, -111.5)));
        let _ = w19.update(Msg::QnmrPreset("phcf3"));
        w19.selected = Some(-63.72);
        let _ = w19.update(Msg::QnmrSetStandard);
        w19.selected = Some(-110.0);
        let _ = w19.update(Msg::QnmrAddAnalyte);
        let _ = w19.update(Msg::QnmrAnalyteN(0, "3".into()));
        let (_, res_19f) = w19.docs[0].qnmr_evaluate().unwrap().unwrap();
        assert!(
            (res_19f.molar_ratio - 0.5).abs() < 0.02,
            "19F molar ratio expected ~0.5, got {}",
            res_19f.molar_ratio
        );
    }

    #[test]
    fn v3000_paste_and_nmrium_workspace_import_restore_spectra_structure_integrals_and_undo() {
        let cp_v3000 = "\n  ReNMR\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 9 8 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 1 C -0.8 1.0 0.0 0\n\
M  V30 2 C 0.8 1.0 0.0 0\n\
M  V30 3 C 1.2 2.2 0.0 0\n\
M  V30 4 C 0.0 3.0 0.0 0\n\
M  V30 5 C -1.2 2.2 0.0 0\n\
M  V30 6 * 0.0 1.8 0.0 0\n\
M  V30 7 Ru 0.0 0.0 0.0 0 CHG=1\n\
M  V30 8 P 1.5 -1.0 0.0 0\n\
M  V30 9 Cl -1.5 -1.0 0.0 0\n\
M  V30 END ATOM\n\
M  V30 BEGIN BOND\n\
M  V30 1 4 1 2\n\
M  V30 2 4 2 3\n\
M  V30 3 4 3 4\n\
M  V30 4 4 4 5\n\
M  V30 5 4 5 1\n\
M  V30 6 1 6 7 ENDPTS=(5 1 2 3 4 5) ATTACH=ALL\n\
M  V30 7 9 8 7\n\
M  V30 8 1 7 9\n\
M  V30 END BOND\n\
M  V30 END CTAB\n\
M  END\n";

        // Build a synthetic 1D 1H spectrum (ascending ppm, as NMRium stores it) with a Cp singlet at 5.20 ppm
        let n = 4096usize;
        let x: Vec<f64> = (0..n)
            .map(|i| 0.0 + 10.0 * (i as f64) / ((n - 1) as f64))
            .collect();
        let re: Vec<f64> = x
            .iter()
            .map(|&p| 100.0 / (1.0 + ((p - 5.20) / 0.005).powi(2)))
            .collect();
        let nmrium_json = serde_json::json!({
            "version": 4,
            "data": {
                "molecules": [{ "molfile": cp_v3000 }],
                "spectra": [
                    {
                        "display": { "name": "CpRu 1H" },
                        "info": {
                            "dimension": 1,
                            "nucleus": "1H",
                            "originFrequency": 500.0,
                            "isFid": false,
                            "isFt": true,
                            "solvent": "CDCl3",
                            "pulseSequence": "zg30",
                            "relaxationDelay": 10.0
                        },
                        "data": { "x": x, "re": re },
                        "integrals": {
                            "values": [{ "from": 5.05, "to": 5.35, "integral": 5.0 }]
                        },
                        "ranges": {
                            "values": [{
                                "from": 5.05,
                                "to": 5.35,
                                "signals": [{ "delta": 5.20, "multiplicity": "s", "js": [] }]
                            }]
                        }
                    },
                    {
                        "display": { "name": "CpRu HSQC" },
                        "info": {
                            "dimension": 2,
                            "nucleus": ["1H", "13C"],
                            "originFrequency": [500.0, 125.77],
                            "isFt": true,
                            "solvent": "CDCl3",
                            "pulseSequence": "hsqcedetgp"
                        },
                        "data": {
                            "rr": {
                                "minX": 0.0, "maxX": 10.0,
                                "minY": 0.0, "maxY": 160.0,
                                "z": [
                                    [0.0, 0.0, 0.0, 0.0],
                                    [0.0, 25.0, 0.0, 0.0],
                                    [0.0, 0.0, 0.0, 0.0],
                                    [0.0, 0.0, 0.0, 0.0]
                                ]
                            }
                        }
                    }
                ]
            }
        });
        let bytes = serde_json::to_vec(&nmrium_json).unwrap();

        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        w.demo = false;
        let prior_count = w.docs.len();

        let work = prepare(vec![("complex.nmrium".into(), bytes)]).expect("prepare .nmrium");
        let Work::RestoreStudy(study) = work else {
            panic!("expected RestoreStudy for .nmrium import");
        };
        w.apply_study(*study);
        assert_eq!(w.docs.len(), 2);
        assert_eq!(w.active, 0);
        assert_eq!(w.docs[0].name, "CpRu 1H");
        assert_eq!(w.docs[0].raw.relaxation_delay_s, Some(10.0));
        assert!(w.docs[0].custom_ranges);
        assert_eq!(w.docs[0].regions.len(), 1);
        assert_eq!(w.docs[0].multiplet_overrides.len(), 1);
        assert_eq!(w.docs[1].spectrum.axes.len(), 2);

        // Embedded V3000 organometallic structure loaded with haptic Cp and P->Ru dative bond!
        let mol = w.molecule.as_ref().expect("V3000 molecule loaded");
        assert_eq!(mol.attachments.len(), 1);
        assert_eq!(mol.attachments[0].members.len(), 5);
        assert!(mol.bonds.iter().any(|b| b.order == 5));

        // Undo restores the previous demo study cleanly
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs.len(), prior_count);
    }

    #[test]
    fn nmrium_zip_multi_2d_multiplet_sanitization_renmr_roundtrip_and_rdkit_v3000_mass() {
        fn crc32(data: &[u8]) -> u32 {
            let mut crc = 0xFFFF_FFFFu32;
            for &b in data {
                crc ^= b as u32;
                for _ in 0..8 {
                    crc = if crc & 1 != 0 {
                        (crc >> 1) ^ 0xEDB8_8320
                    } else {
                        crc >> 1
                    };
                }
            }
            !crc
        }
        fn make_stored_zip(entries: &[(&str, &[u8])]) -> Vec<u8> {
            let mut out = Vec::new();
            let mut central = Vec::new();
            for &(name, data) in entries {
                let offset = out.len() as u32;
                let crc = crc32(data);
                let len = data.len() as u32;
                let nb = name.as_bytes();
                let nlen = nb.len() as u16;
                out.extend_from_slice(&0x0403_4B50u32.to_le_bytes());
                out.extend_from_slice(&20u16.to_le_bytes());
                out.extend_from_slice(&0u16.to_le_bytes());
                out.extend_from_slice(&0u16.to_le_bytes());
                out.extend_from_slice(&0u16.to_le_bytes());
                out.extend_from_slice(&0u16.to_le_bytes());
                out.extend_from_slice(&crc.to_le_bytes());
                out.extend_from_slice(&len.to_le_bytes());
                out.extend_from_slice(&len.to_le_bytes());
                out.extend_from_slice(&nlen.to_le_bytes());
                out.extend_from_slice(&0u16.to_le_bytes());
                out.extend_from_slice(nb);
                out.extend_from_slice(data);

                central.extend_from_slice(&0x0201_4B50u32.to_le_bytes());
                central.extend_from_slice(&20u16.to_le_bytes());
                central.extend_from_slice(&20u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&crc.to_le_bytes());
                central.extend_from_slice(&len.to_le_bytes());
                central.extend_from_slice(&len.to_le_bytes());
                central.extend_from_slice(&nlen.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u16.to_le_bytes());
                central.extend_from_slice(&0u32.to_le_bytes());
                central.extend_from_slice(&offset.to_le_bytes());
                central.extend_from_slice(nb);
            }
            let cd_off = out.len() as u32;
            let cd_len = central.len() as u32;
            let count = entries.len() as u16;
            out.extend_from_slice(&central);
            out.extend_from_slice(&0x0605_4B50u32.to_le_bytes());
            out.extend_from_slice(&0u16.to_le_bytes());
            out.extend_from_slice(&0u16.to_le_bytes());
            out.extend_from_slice(&count.to_le_bytes());
            out.extend_from_slice(&count.to_le_bytes());
            out.extend_from_slice(&cd_len.to_le_bytes());
            out.extend_from_slice(&cd_off.to_le_bytes());
            out.extend_from_slice(&0u16.to_le_bytes());
            out
        }
        // RDKit-style V3000 with VAL=2 on Ru (P->Ru-Cl): must NOT add phantom hydrides to Ru.
        let rdkit_metal_v3000 = "\n  RDKit\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 3 2 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 1 P -1.5 0.0 0.0 0\n\
M  V30 2 Ru 0.0 0.0 0.0 0 VAL=2\n\
M  V30 3 Cl 1.5 0.0 0.0 0\n\
M  V30 END ATOM\n\
M  V30 BEGIN BOND\n\
M  V30 1 9 1 2\n\
M  V30 2 1 2 3\n\
M  V30 END BOND\n\
M  V30 END CTAB\n\
M  END\n";

        let n = 2048usize;
        let x: Vec<f64> = (0..n)
            .map(|i| 10.0 * (i as f64) / ((n - 1) as f64))
            .collect();
        let re: Vec<f64> = x
            .iter()
            .map(|&p| 100.0 / (1.0 + ((p - 5.20) / 0.008).powi(2)))
            .collect();

        let state = serde_json::json!({
            "version": 4,
            "data": {
                "molecules": [{ "molfile": rdkit_metal_v3000 }],
                "spectra": [
                    {
                        "display": { "name": "Complex 1H A" },
                        "info": {
                            "dimension": 1,
                            "nucleus": "1H",
                            "originFrequency": 500.0,
                            "isFt": true,
                            "solvent": "CDCl3",
                            "relaxationTime": 12.0
                        },
                        "data": { "x": x, "re": re },
                        "integrals": {
                            "values": [
                                { "from": 5.05, "to": 5.35, "integral": 5.0 },
                                { "from": 5.10, "to": 5.30, "integral": 2.0 }
                            ]
                        },
                        "ranges": {
                            "values": [{
                                "from": 5.05,
                                "to": 5.35,
                                "signals": [{
                                    "delta": 5.20,
                                    "multiplicity": "very_long_multiplet_label_over_16_bytes",
                                    "js": [
                                        { "coupling": 0.01 },
                                        { "coupling": 7.2 },
                                        { "coupling": 6.8 },
                                        { "coupling": 4.5 },
                                        { "coupling": 2.1 },
                                        { "coupling": 1.5 },
                                        { "coupling": 999.0 }
                                    ]
                                }]
                            }]
                        }
                    },
                    {
                        "display": { "name": "Complex 1H B" },
                        "info": {
                            "dimension": 1,
                            "nucleus": "1H",
                            "originFrequency": 500.0,
                            "isFt": true,
                            "solvent": "CDCl3"
                        },
                        "data": { "x": x, "re": re }
                    },
                    {
                        "display": { "name": "Complex COSY" },
                        "info": {
                            "dimension": 2,
                            "nucleus": ["1H", "1H"],
                            "originFrequency": [500.0, 500.0],
                            "isFt": true,
                            "pulseSequence": "cosygpqf"
                        },
                        "data": {
                            "rr": {
                                "minX": 0.0, "maxX": 10.0, "minY": 0.0, "maxY": 10.0,
                                "z": [[0.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 0.0]]
                            }
                        }
                    },
                    {
                        "display": { "name": "Complex HSQC" },
                        "info": {
                            "dimension": 2,
                            "nucleus": ["1H", "13C"],
                            "originFrequency": [500.0, 125.77],
                            "isFt": true,
                            "pulseSequence": "hsqcedetgp"
                        },
                        "data": {
                            "rr": {
                                "minX": 0.0, "maxX": 10.0, "minY": 0.0, "maxY": 160.0,
                                "z": [[0.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 0.0]]
                            }
                        }
                    },
                    {
                        "display": { "name": "Complex HMBC" },
                        "info": {
                            "dimension": 2,
                            "nucleus": ["1H", "13C"],
                            "originFrequency": [500.0, 125.77],
                            "isFt": true,
                            "pulseSequence": "hmbcgplpndqf"
                        },
                        "data": {
                            "rr": {
                                "minX": 0.0, "maxX": 10.0, "minY": 0.0, "maxY": 160.0,
                                "z": [[0.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 0.0]]
                            }
                        }
                    }
                ]
            }
        });

        let state_bytes = serde_json::to_vec(&state).unwrap();
        let zip_buf = make_stored_zip(&[
            ("META-INF/NMRIUM_ARCHIVE", b"1"),
            ("state.json", &state_bytes),
        ]);

        let work = prepare(vec![("study.nmrium.zip".into(), zip_buf)])
            .expect("prepare .nmrium.zip archive");
        let Work::RestoreStudy(study) = work else {
            panic!("expected RestoreStudy for .nmrium.zip");
        };
        let notes = study.notes.clone();
        assert!(notes.iter().any(|n| n.contains("overlapping")), "{notes:?}");
        assert!(notes.iter().any(|n| n.contains("area ratios")), "{notes:?}");
        assert!(notes.iter().any(|n| n.contains("multiplet")), "{notes:?}");
        assert!(notes.iter().any(|n| n.contains("Experiments")), "{notes:?}");

        let mut w = Workspace::default();
        w.apply_study(*study);
        assert_eq!(w.docs.len(), 5);
        // First 1H included, second duplicate 1H not included and NOT silently linked!
        assert!(w.docs[0].include && !w.docs[0].linked);
        assert!(!w.docs[1].include && !w.docs[1].linked);
        assert!(!w.is_linked(&w.docs[1]));
        // COSY, HSQC, and HMBC are all distinct 2D families and all included!
        assert!(w.docs[2].include && !w.docs[2].linked);
        assert!(w.docs[3].include && !w.docs[3].linked);
        assert!(w.docs[4].include && !w.docs[4].linked);
        // Multiplet override was sanitized to <= 16 bytes and <= 4 in-range J values
        let ov = &w.docs[0].multiplet_overrides[0];
        assert!(ov.label.as_ref().unwrap().len() <= 16);
        assert_eq!(ov.j_hz, vec![7.2, 6.8, 4.5, 2.1]);

        // Saving as .renmr and reloading must succeed without error!
        let (_, renmr_bytes) = crate::project::save(&w).expect("save .renmr after nmrium import");
        let reopened =
            crate::project::load(&renmr_bytes).expect("reload .renmr after nmrium import");
        assert_eq!(reopened.docs.len(), 5);
        assert_eq!(
            reopened.docs[0].multiplet_overrides[0].j_hz,
            vec![7.2, 6.8, 4.5, 2.1]
        );

        // RDKit V3000 metal complex with VAL=2 on Ru has 0 hydrides on Ru and exact molar mass (PH3 + Ru + Cl)
        let mol = w.molecule.as_ref().expect("molecule loaded");
        let ru = mol.atoms.iter().find(|a| a.element == "Ru").unwrap();
        assert_eq!(ru.hydrogens, 0);
        let mass = renmr::qnmr::molar_mass(mol).expect("molar mass");
        let expected = 101.07 + 30.973761998 + 3.0 * 1.00794 + 35.453;
        assert!(
            (mass - expected).abs() < 0.05,
            "mass={mass} expected={expected}"
        );
    }

    #[test]
    fn boot_starts_blank_and_new_workspace_supports_undo_redo_and_demo() {
        let w = Workspace::default();
        assert!(w.docs.is_empty());
        assert!(w.molecule.is_none());
        assert!(!w.demo);

        // Explore example loads the bundled ethyl acetoacetate dataset cleanly from blank.
        let mut w = w;
        let _ = w.update(Msg::Demo);
        assert!(w.demo);
        assert!(w.docs.len() >= 3);
        assert!(w.molecule.is_some());

        // Switching to a blank workspace clears spectra & structure and checkpoints Undo.
        let _ = w.update(Msg::NewWorkspace);
        assert!(w.docs.is_empty());
        assert!(w.molecule.is_none());
        assert!(!w.demo);
        assert!(w.can_restore());
        assert!(w.history_tip(false).is_some());

        // Undo from the blank workspace restores the previous study & structure cleanly.
        let _ = w.update(Msg::Restore);
        assert!(w.demo);
        assert!(w.docs.len() >= 3);
        assert!(w.molecule.is_some());
        assert!(w.history_tip(true).is_some());

        // Redo returns cleanly to the blank workspace without panicking on empty docs.
        let _ = w.update(Msg::Redo);
        assert!(w.docs.is_empty());
        assert!(w.molecule.is_none());
        assert!(!w.demo);
        assert!(w.history_tip(false).is_some());

        // Opening the example over non-demo work checkpoints Undo too.
        let _ = w.update(Msg::Restore);
        w.demo = false;
        w.si_check_input = "stale SI text".into();
        w.si_checked = true;
        w.stack.mode = StackMode::Staggered;
        w.closed = true;
        w.replace_structure("CCO".into());
        let _ = w.update(Msg::Demo);
        assert!(w.demo);
        assert!(!w.closed);
        assert!(w.si_check_input.is_empty() && !w.si_checked);
        assert_eq!(w.stack, StackSettings::default());
        assert_ne!(w.source, "CCO");
        let _ = w.update(Msg::Restore);
        assert!(!w.demo);
        assert_eq!(w.source, "CCO");

        // Blocker 1 & Important 3: analysis -> New blank -> Explore example preserves the blank step
        // and the prior analysis across two Undos.
        let _ = w.update(Msg::NewWorkspace);
        assert!(w.docs.is_empty() && w.status.is_empty());
        let _ = w.update(Msg::Demo);
        assert_eq!(w.undo_name(), Some("open example"));
        let _ = w.update(Msg::Restore);
        assert!(
            w.docs.is_empty(),
            "first Undo must land on the blank workspace"
        );
        assert_eq!(w.undo_name(), Some("new blank workspace"));
        let _ = w.update(Msg::Restore);
        assert_eq!(
            w.source, "CCO",
            "second Undo must recover the prior analysis"
        );

        // Blocker 1 flow A: analysis -> New blank -> Work::Load preserves Undo back to prior analysis.
        let loaded_doc = w.docs[0].clone();
        let _ = w.update(Msg::NewWorkspace);
        let job = w.job;
        let _ = w.update(Msg::Finished(job, Ok(Work::Load(vec![loaded_doc], vec![]))));
        assert_eq!(w.docs.len(), 1);
        assert_eq!(w.undo_name(), Some("open spectra"));
        let _ = w.update(Msg::Restore);
        assert!(w.docs.is_empty());
        let _ = w.update(Msg::Restore);
        assert_eq!(w.source, "CCO");

        // Blocker 1 flow B: analysis -> Explore example -> apply_study preserves Undo back to analysis.
        let (_, study_bytes) = crate::project::save(&w).expect("save study");
        let study = crate::project::load(&study_bytes).expect("load study");
        let _ = w.update(Msg::Demo);
        w.apply_study(study);
        assert_eq!(w.undo_name(), Some("open study"));
        let _ = w.update(Msg::Restore);
        assert!(w.demo);
        let _ = w.update(Msg::Restore);
        assert_eq!(w.source, "CCO");
    }
}
