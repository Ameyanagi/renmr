//! Isotropic, liquid-state spin-½ spectra and whole-trace or local refinement.
//! Frequencies are positive offsets in Hz from 0 ppm. A common width and
//! optional shared pseudo-Voigt Gaussian fraction are fitted first. Full proton
//! assignment can also resolve distinct effective widths across separated
//! groups with one shared area scale.

use crate::Result;
use std::ops::Range;

mod detect;
mod fragment;
pub mod heteronuclear;
mod linewidth;
mod placement;
pub use linewidth::GroupWidths;
mod regions;
mod splittings;
pub use detect::{LocalReview, WeakTrial};
pub use fragment::{
    FragmentAlternative, FragmentFit, ProtonAssignment, assign_protons, find_fragment,
};
mod satellite_review;
mod satellites;
pub use satellite_review::{SatelliteHint, check_satellites};
pub use satellites::{SatellitePair, satellite_trace};
mod mixture;
mod quantum;
pub use mixture::{Contribution, Evidence, LibraryFit, MixtureFit, fit_library, fit_mixture};
use quantum::Hamiltonian;
mod compare;
pub use compare::{CandidateFit, Comparison, compare, compare_with_cancel};
mod report;
pub use report::{Multiplet, multiplets, multiplets_from_peaks};

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Spin {
    pub ppm: f64,
    /// Standard deviation of the prior, unchanged by refinement.
    pub sigma_ppm: f64,
    /// Number of magnetically equivalent nuclei at this site.
    pub count: usize,
    /// Hold the chemical shift fixed, including during assignment.
    pub pinned: bool,
    /// Symmetry-equivalent copies of this site's whole coupled component in
    /// separate, mutually uncoupled spin systems. Every site of a coupled
    /// component carries the same value. The copies share all parameters.
    #[serde(default = "one")]
    pub copies: usize,
}

fn one() -> usize {
    1
}

impl Spin {
    /// Nuclei represented by this site across all symmetry-equivalent copies.
    pub fn nuclei(&self) -> usize {
        self.count * self.copies
    }
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Coupling {
    /// Indices into System::spins. Each unordered pair occurs at most once.
    pub a: usize,
    pub b: usize,
    /// Signed coupling between each pair of nuclei across these sites.
    pub hz: f64,
    pub sigma_hz: f64,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct System {
    pub spins: Vec<Spin>,
    pub couplings: Vec<Coupling>,
    pub linewidth_hz: f64,
}

#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
pub struct Line {
    pub ppm: f64,
    /// Integrated weight, summed to one per nucleus.
    pub intensity: f64,
    /// Site with the largest transition amplitude. Strongly mixed transitions
    /// can belong to multiple sites, so this is only a display association.
    pub spin: usize,
}

/// Diagnostic on locally refitted relative signs of a CH₃–CH–CH₂ pattern.
/// The accepted model and its assumptions are left intact.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum RelativeSigns {
    /// The initial split or one of the comparison regions was insufficient.
    Skipped,
    /// No tested alternative passed both the improvement and residual checks.
    NoPreference,
    /// Every sign pattern had excess residual in at least one region.
    PoorProfiles,
    /// An alternative fitted the data substantially better.
    Sensitive,
}

/// Evidence from testing a saturated CH₃–CH–CH₂ pattern against its pooled fit.
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
pub enum MethyleneReview {
    /// A pooled fit left weak support or appreciable unexplained signal here.
    Unresolved,
    /// Both proton environments are retained. The signs are assumptions.
    Split {
        pooled_error: f64,
        sensitive_to_singlet: bool,
        local_residual: bool,
        relative_signs: RelativeSigns,
        /// Optional dispersion angle used only on a copy for the sign check.
        /// Positive dispersion here is on the high-ppm side of a line.
        diagnostic_dispersion_deg: Option<f64>,
    },
}

/// Separate local refit for review only. The reported system is unchanged.
/// Agreement of the four sign patterns cannot determine absolute signs.
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
pub struct MethyleneAlternative {
    /// Residual RMS in noise units after refitting the assumed signs and
    /// the best alternative, equally weighting the CH₂ and CH regions.
    pub profile_rms: [f64; 2],
    /// Magnitudes of the best competing profile in Fit::system.couplings order.
    pub magnitude_hz: [f64; 4],
    /// Largest within-edge magnitude range across those four profiles.
    pub max_spread_hz: f64,
    /// Common fitted FWHM in that profile.
    pub linewidth_hz: f64,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Fit {
    /// The starting system passed to the optimizer, before any internal restarts.
    /// A structure-driven search may have estimated this from the trace.
    pub initial: System,
    /// Final transitions from the actual fit engine, excluding external satellites.
    pub lines: Vec<Line>,
    /// Static boundary splittings were required for an oversized component.
    pub clustered: bool,
    /// Present only if distinct effective widths improved the common-width fit.
    pub group_widths: Option<GroupWidths>,
    /// Shared pseudo-Voigt Gaussian fraction in [0, 1] (0 = pure Lorentzian,
    /// 1 = pure Gaussian). Both components share the same FWHM and exact unit area.
    #[serde(default)]
    pub gaussian_fraction: f64,
    pub system: System,
    /// Combined spin-system trace and any external satellite contributions.
    pub simulated: Vec<f64>,
    /// Parent inputs and final |JCH| in Hz, in input order.
    pub satellites: Vec<(SatellitePair, f64)>,
    /// External satellite contribution in measured units, empty when disabled.
    pub satellite_signal: Vec<f64>,
    pub local_review: Option<LocalReview>,
    pub methylene: Option<MethyleneReview>,
    /// A sign-sensitive split can admit concordant alternative magnitudes.
    pub methylene_alternative: Option<MethyleneAlternative>,
    /// Measured minus simulated, including unassigned peaks.
    pub residual: Vec<f64>,
    pub scale: f64,
    /// Ratio of residual and experimental L2 norms.
    pub relative_error: f64,
    /// Relative L2 error within ±20 Hz of supported spin centers. Each
    /// measured point counts once, including any unresolved overlapping lines.
    pub site_error: Option<f64>,
    /// Per-site ±20 Hz sample ranges on the grid actually fitted. These
    /// can overlap and preserve the input order on cropped or reversed grids.
    pub site_windows: Vec<Range<usize>>,
    /// Signed search limits in coupling order. Equal limits denote fixed J.
    /// The optimizer's prior can differ from both the start and the drawing.
    pub coupling_bounds_hz: Vec<[f64; 2]>,
    /// Robust residual loss relative to a blank model plus prior penalties.
    /// Smaller is better. This is neither a probability nor an identity test.
    pub score: f64,
    /// Fraction of predicted intensity supported by data at each site.
    pub support: Vec<f64>,
    /// Positive observed maxima remaining after the fit, strongest first.
    pub unexplained_ppm: Vec<f64>,
    pub poor_match: bool,
    pub warnings: Vec<String>,
    pub evaluations: usize,
}

impl Fit {
    /// Measure a single resolved doublet from the input samples. The grid
    /// origin and direction cancel in the absolute separation.
    pub(crate) fn observed_doublet_hz(&self, i: usize, axis: &crate::Axis) -> Option<f64> {
        let r = self.site_windows[i].clone();
        let ppm: Vec<_> = r.clone().map(|k| axis.ppm(k)).collect();
        let y: Vec<_> = r.map(|k| self.simulated[k] + self.residual[k]).collect();
        let groups = regions::discover(&ppm, &y, axis.frequency_mhz);
        let [group] = groups.as_slice() else {
            return None;
        };
        let &[(a, u), (b, v)] = group.peaks.as_slice() else {
            return None;
        };
        (u.max(v) <= 2. * u.min(v)).then_some((a - b).abs() * axis.frequency_mhz)
    }
}

// Descriptive warnings shared by comparisons of fit starts and structures.
const CLOSE_SCORE: f64 = 0.02;

fn limited_resolution(width_hz: f64, bin_hz: f64) -> bool {
    width_hz > 3.0 || bin_hz > width_hz
}

fn validate(system: &System, mhz: f64) -> Result<()> {
    if !(mhz.is_finite()
        && mhz > 0.0
        && system.linewidth_hz.is_finite()
        && system.linewidth_hz > 0.0)
    {
        return Err("Field frequency and linewidth must be positive and finite".into());
    }
    if system.spins.is_empty()
        || system.spins.iter().any(|s| {
            !s.ppm.is_finite()
                || !(1..=64).contains(&s.count)
                || !(1..=64).contains(&s.copies)
                || !s.sigma_ppm.is_finite()
                || s.sigma_ppm < 0.0
        })
    {
        return Err(
            "Expected finite shifts and uncertainties, with 1–64 nuclei and copies per site".into(),
        );
    }
    let mut pairs = std::collections::BTreeSet::new();
    for j in &system.couplings {
        if j.a == j.b
            || j.a.max(j.b) >= system.spins.len()
            || !j.hz.is_finite()
            || !j.sigma_hz.is_finite()
            || j.sigma_hz < 0.0
            || !pairs.insert((j.a.min(j.b), j.a.max(j.b)))
        {
            return Err("Invalid coupling, site index or duplicate coupling pair".into());
        }
        if system.spins[j.a].copies != system.spins[j.b].copies {
            return Err("Coupled sites must have the same number of symmetry copies".into());
        }
    }
    Ok(())
}

// First-order templates provide initial shift guesses only. They are
// never used to evaluate a starting point, a trial step or a fitted trace.
fn seed_template(system: &System, i: usize, mhz: f64) -> Vec<Line> {
    let s = &system.spins[i];
    let mut local = vec![Line {
        spin: i,
        ppm: s.ppm,
        intensity: s.nuclei() as f64,
    }];
    for j in &system.couplings {
        let other = if j.a == i {
            j.b
        } else if j.b == i {
            j.a
        } else {
            continue;
        };
        split(&mut local, j.hz / mhz, system.spins[other].count);
    }
    local
}

// Binomial weights for n equivalent spin-½ neighbours. Limit the number of
// satellites retained per split site in large networks.
fn split(lines: &mut Vec<Line>, j_ppm: f64, n: usize) {
    if j_ppm == 0.0 {
        return;
    }
    let old = std::mem::take(lines);
    let mut weight = 0.5_f64.powi(n as i32);
    for k in 0..=n {
        let offset = (k as f64 - n as f64 * 0.5) * j_ppm;
        lines.extend(old.iter().map(|l| Line {
            ppm: l.ppm + offset,
            intensity: l.intensity * weight,
            spin: l.spin,
        }));
        weight *= (n - k) as f64 / (k + 1) as f64;
    }
    const MAX: usize = 512;
    if lines.len() > MAX {
        lines.sort_unstable_by(|a, b| a.ppm.total_cmp(&b.ppm));
        lines.dedup_by(|a, b| {
            if (a.ppm - b.ppm).abs() > 1e-9 {
                return false;
            }
            b.intensity += a.intensity;
            true
        });
        if lines.len() > MAX {
            // Replace contiguous bins by their intensity-weighted centroids.
            let sorted = std::mem::take(lines);
            for bin in sorted.chunks(sorted.len().div_ceil(MAX)) {
                let intensity = bin.iter().map(|l| l.intensity).sum::<f64>();
                lines.push(Line {
                    spin: bin[0].spin,
                    intensity,
                    ppm: bin.iter().map(|l| l.ppm * l.intensity).sum::<f64>() / intensity,
                });
            }
        }
    }
}

/// Compute transition positions and integrated intensities before broadening.
/// Every connected component retains all isotropic couplings. A component
/// exceeding 4096 basis states across equivalent-spin sectors or 128 states
/// per magnetization block returns an error.
pub fn lines(system: &System, mhz: f64) -> Result<Vec<Line>> {
    validate(system, mhz)?;
    Hamiltonian::new(system, false)?.lines(system, mhz)
}

/// Generate a complex direct FID for a nonselective pulse from the full
/// spin-½ Hamiltonian. The direct FFT convention here is descending ppm
/// without conjugation. The supplied angles are the phase corrections in
/// degrees at the carrier and across the sweep. Each transition decays with
/// the system's common Lorentzian linewidth. No first-point weighting, noise,
/// receiver transient or digital filter is included.
pub fn simulate_fid(
    system: &System,
    axis: &crate::Axis,
    phase_deg: [f64; 2],
) -> Result<Vec<crate::C>> {
    use crate::C;
    use std::f64::consts::{PI, TAU};
    if axis.mode != crate::Mode::Direct
        || axis.points == 0
        || axis.delay != 0.
        || axis.conjugate
        || !axis.width_hz.is_finite()
        || axis.width_hz <= 0.
        || !axis.center_ppm.is_finite()
        || phase_deg.iter().any(|x| !x.is_finite())
    {
        return Err("Expected a calibrated direct axis without delay or conjugation and finite phase angles".into());
    }
    let transitions = lines(system, axis.frequency_mhz)?;
    let mut fid = Vec::new();
    fid.try_reserve_exact(axis.points)
        .map_err(|_| "FID too large")?;
    fid.resize(axis.points, C::ZERO);
    let decay = (-PI * system.linewidth_hz / axis.width_hz).exp();
    for line in transitions {
        let offset = (axis.center_ppm - line.ppm) * axis.frequency_mhz / axis.width_hz;
        if offset.abs() >= 0.5 {
            return Err(
                "Transition outside the acquisition window. Increase the sweep width.".into(),
            );
        }
        let step = C::from_polar(decay, TAU * offset);
        let mut z = C::from_polar(
            line.intensity,
            -(phase_deg[0] + phase_deg[1] * offset).to_radians(),
        );
        for v in &mut fid {
            *v += z;
            z *= step;
        }
    }
    Ok(fid)
}

struct Grid {
    start: f64,
    step: f64,
    hz: f64,
}

impl Grid {
    fn new(ppm: &[f64], mhz: f64) -> Result<Self> {
        if ppm.len() < 2 {
            return Err("Need at least two spectral samples".into());
        }
        let step = (ppm[ppm.len() - 1] - ppm[0]) / (ppm.len() - 1) as f64;
        if step == 0.0
            || !step.is_finite()
            || ppm.iter().enumerate().any(|(i, x)| {
                !x.is_finite() || (x - (ppm[0] + i as f64 * step)).abs() > step.abs() * 1e-4
            })
        {
            return Err("Expected a uniform, finite ppm axis".into());
        }
        Ok(Self {
            start: ppm[0],
            step,
            hz: step.abs() * mhz,
        })
    }

    fn index(&self, ppm: f64) -> f64 {
        (ppm - self.start) / self.step
    }

    fn render(&self, lines: &[Line], linewidth: f64, y: &mut [f64]) {
        self.render_voigt(lines, linewidth, &[], 0.0, y);
    }

    fn render_voigt(
        &self,
        lines: &[Line],
        base: f64,
        factors: &[f64],
        gaussian_fraction: f64,
        y: &mut [f64],
    ) {
        y.fill(0.0);
        let eta = if gaussian_fraction.is_finite() {
            gaussian_fraction.clamp(0.0, 1.0)
        } else {
            0.0
        };
        if eta == 0.0 {
            for line in lines {
                let linewidth = base * factors.get(line.spin).copied().unwrap_or(1.);
                let half = 0.5 * linewidth / self.hz;
                // Truncate distant Lorentzian tails below 0.025% of line height.
                let radius = (64.0 * half).ceil() as usize;
                let x = self.index(line.ppm);
                // Include exactly the samples within the symmetric tail cutoff,
                // regardless of whether shifts run high-to-low or low-to-high.
                let start = (x - radius as f64).ceil() as usize;
                let end = (((x + radius as f64).floor() + 1.) as usize).min(y.len());
                if end <= start {
                    continue;
                }
                let amplitude = line.intensity * 2.0 / (std::f64::consts::PI * linewidth);
                for (i, point) in y[start..end].iter_mut().enumerate() {
                    let t = ((start + i) as f64 - x) / half;
                    *point += amplitude / (1.0 + t * t);
                }
            }
            return;
        }
        // Area-preserving, FWHM-preserving pseudo-Voigt:
        //   V(t) = (1 - η) * [2 / (π Γ)] / (1 + t²)
        //        + η * [2 √(ln 2 / π) / Γ] * exp(-ln 2 · t²)
        // Both terms integrate to 1 over frequency and equal half-maximum at t = ±1.
        let lorentz_norm = 2.0 / std::f64::consts::PI;
        let gauss_norm = 2.0 * (std::f64::consts::LN_2 / std::f64::consts::PI).sqrt();
        let cutoff = if eta >= 1.0 { 8.0 } else { 64.0 };
        for line in lines {
            let linewidth = base * factors.get(line.spin).copied().unwrap_or(1.);
            let half = 0.5 * linewidth / self.hz;
            let radius = (cutoff * half).ceil() as usize;
            let x = self.index(line.ppm);
            let start = (x - radius as f64).ceil() as usize;
            let end = (((x + radius as f64).floor() + 1.) as usize).min(y.len());
            if end <= start {
                continue;
            }
            let l_amp = (1.0 - eta) * line.intensity * lorentz_norm / linewidth;
            let g_amp = eta * line.intensity * gauss_norm / linewidth;
            for (i, point) in y[start..end].iter_mut().enumerate() {
                let t = ((start + i) as f64 - x) / half;
                let t2 = t * t;
                let mut val = if l_amp != 0.0 {
                    l_amp / (1.0 + t2)
                } else {
                    0.0
                };
                // exp(-ln(2) * 40) < 1e-12; skip exp in distant Lorentzian wings.
                if t2 < 40.0 {
                    val += g_amp * (-std::f64::consts::LN_2 * t2).exp();
                }
                *point += val;
            }
        }
    }
}

/// Sample an area-normalized absorption spectrum on a uniform ppm grid,
/// ascending or descending. Intensities are per Hz.
pub fn simulate(system: &System, ppm: &[f64], mhz: f64) -> Result<Vec<f64>> {
    simulate_voigt(system, ppm, mhz, 0.0)
}

/// Sample an area-normalized pseudo-Voigt absorption spectrum on a uniform
/// ppm grid with Gaussian fraction `gaussian_fraction` in `[0, 1]`. Both
/// Lorentzian and Gaussian components share `system.linewidth_hz` as FWHM
/// and integrate to unit area per transition.
pub fn simulate_voigt(
    system: &System,
    ppm: &[f64],
    mhz: f64,
    gaussian_fraction: f64,
) -> Result<Vec<f64>> {
    if !gaussian_fraction.is_finite() || !(0.0..=1.0).contains(&gaussian_fraction) {
        return Err("Gaussian fraction must be finite and within [0, 1]".into());
    }
    let sticks = lines(system, mhz)?;
    let grid = Grid::new(ppm, mhz)?;
    let mut y = vec![0.0; ppm.len()];
    grid.render_voigt(&sticks, system.linewidth_hz, &[], gaussian_fraction, &mut y);
    Ok(y)
}

fn free(s: &Spin) -> bool {
    !s.pinned && s.sigma_ppm > 0.0
}

// A robust Huber loss in units of the largest measured absorption.
// Outliers such as a residual solvent peak still contribute to the score.
const HUBER: f64 = 0.065;
fn loss(x: f64) -> f64 {
    let a = x.abs();
    if a <= HUBER {
        a * a
    } else {
        HUBER * (2.0 * a - HUBER)
    }
}

// Coordinates are in ppm, Hz and log linewidth. A parameter's prior
// supplies both its search interval and its quadratic penalty.
#[derive(Clone, Copy)]
enum Parameter {
    Shift(usize),
    Coupling(usize),
    Width,
}

impl Parameter {
    fn value(self, system: &System) -> f64 {
        match self {
            Self::Shift(i) => system.spins[i].ppm,
            Self::Coupling(i) => system.couplings[i].hz,
            Self::Width => system.linewidth_hz.ln(),
        }
    }

    fn assign(self, system: &mut System, x: f64) {
        match self {
            Self::Shift(i) => system.spins[i].ppm = x,
            Self::Coupling(i) => system.couplings[i].hz = x,
            Self::Width => system.linewidth_hz = x.exp(),
        }
    }
}

#[derive(Clone, Copy)]
struct Coordinate {
    parameter: Parameter,
    center: f64,
    radius: f64,
    lo: f64,
    hi: f64,
    penalty: f64,
}

impl Coordinate {
    fn new(parameter: Parameter, center: f64, radius: f64, penalty: f64) -> Self {
        Self {
            parameter,
            center,
            radius,
            lo: center - radius,
            hi: center + radius,
            penalty,
        }
    }

    fn step(self, width: f64, mhz: f64) -> f64 {
        match self.parameter {
            Parameter::Shift(_) => width / mhz,
            Parameter::Coupling(_) => width.min(self.radius / 3.5),
            Parameter::Width => 0.6,
        }
    }

    fn move_by(self, system: &mut System, delta: f64) {
        let x = self.parameter.value(system) + delta;
        self.parameter.assign(system, x.clamp(self.lo, self.hi));
    }
}

// Gaussian elimination for the positive definite, damped normal equations.
fn solve_damped(matrix: &mut [Vec<f64>], step: &mut [f64]) {
    let n = step.len();
    for i in 0..n {
        for j in i + 1..n {
            let (above, below) = matrix.split_at_mut(j);
            let (pivot, row) = (&above[i], &mut below[0]);
            let factor = row[i] / pivot[i];
            for (entry, &x) in row.iter_mut().zip(pivot).skip(i + 1) {
                *entry -= factor * x;
            }
            step[j] -= factor * step[i];
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            step[i] -= matrix[i][j] * step[j];
        }
        step[i] /= matrix[i][i];
    }
}
struct Trace<'a> {
    prior: &'a System,
    quantum: Hamiltonian,
    coordinates: Vec<Coordinate>,
    mhz: f64,
    grid: Grid,
    windows: Vec<Range<usize>>,
    data: Vec<f64>,
    /// Per-sample residual scaling from the local ±15 Hz measured envelope so
    /// small 1H multiplets carry area-comparable weight beside tall methyl,
    /// tert-butyl, or Cp* singlets without distorting line shapes inside each
    /// multiplet.
    sample_scale: Vec<f64>,
    blank: f64,
    unweighted_blank: f64,
    peaks: Vec<usize>,
    model: Vec<f64>,
    width_factors: Vec<f64>,
    gaussian_fraction: f64,
    evaluations: usize,
}

impl Trace<'_> {
    // The full grid is retained for rendering, seeding and diagnostics.
    // Project the scale, loss and joint derivatives on exactly the same samples.
    fn samples(&self) -> impl Iterator<Item = (&f64, &f64)> {
        self.windows
            .iter()
            .flat_map(|r| self.model[r.clone()].iter().zip(&self.data[r.clone()]))
    }

    fn weighted_samples(&self) -> impl Iterator<Item = (f64, f64, f64)> + '_ {
        self.windows.iter().flat_map(|r| {
            self.model[r.clone()]
                .iter()
                .zip(&self.data[r.clone()])
                .zip(&self.sample_scale[r.clone()])
                .map(|((&x, &y), &s)| (x, y, s))
        })
    }

    // Match translated first-order templates against the remaining signal.
    // Each resolved line may anchor the template; no experimental multiplet
    // boundaries, pattern labels or pre-assigned peaks are needed.
    fn seed(&self, reverse: bool, width: f64, cancelled: &impl Fn() -> bool) -> Result<System> {
        let mut system = self.prior.clone();
        system.linewidth_hz = width;
        let mut templates = Vec::new();
        for (i, s) in system.spins.iter().enumerate() {
            let mut local = seed_template(&system, i, self.mhz);
            local.sort_unstable_by(|a, b| b.intensity.total_cmp(&a.intensity));
            let mut anchors: Vec<f64> = Vec::new();
            for l in &local {
                if anchors
                    .iter()
                    .all(|&p| (p - l.ppm).abs() * self.mhz > width * 0.5)
                {
                    anchors.push(l.ppm);
                    if anchors.len() == 8 {
                        break;
                    }
                }
            }
            let profile = |p: f64| {
                local
                    .iter()
                    .map(|l| l.intensity / (1.0 + (2.0 * self.mhz * (p - l.ppm) / width).powi(2)))
                    .sum::<f64>()
            };
            let height = anchors.iter().copied().map(profile).fold(0.0_f64, f64::max);
            let mut candidates = vec![s.ppm];
            if free(s) {
                for &peak in &self.peaks {
                    let x = self.grid.start + peak as f64 * self.grid.step;
                    for &anchor in &anchors {
                        if (x - anchor).abs() <= 3.5 * s.sigma_ppm {
                            candidates.push(s.ppm + (x - anchor));
                        }
                    }
                }
            }
            templates.push((i, local, height, candidates));
        }
        let max_height = templates.iter().map(|t| t.2).fold(0.0_f64, f64::max);
        templates.sort_by(|a, b| {
            let first = free(&system.spins[a.0]).cmp(&free(&system.spins[b.0]));
            first.then_with(|| {
                if reverse {
                    a.2.total_cmp(&b.2)
                } else {
                    b.2.total_cmp(&a.2)
                }
            })
        });
        let mut remaining = self.data.clone();
        let mut model = vec![0.0; remaining.len()];
        for (i, mut local, _, candidates) in templates {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let s = &mut system.spins[i];
            let mut best = f64::NEG_INFINITY;
            let mut offset = 0.0;
            for center in candidates {
                let delta = center - s.ppm;
                let mut reward = 0.0;
                for l in &local {
                    let x = self.grid.index(l.ppm + delta).round();
                    let radius = (width / self.grid.hz * 0.6).ceil().min(12.0);
                    let a = ((x - radius) as usize).min(remaining.len());
                    let b = ((x + radius + 1.0) as usize).min(remaining.len());
                    let y = remaining[a..b].iter().copied().fold(0.0_f64, f64::max);
                    // Saturation limits the leverage of isolated strong peaks.
                    reward += l.intensity * (y * max_height / l.intensity).min(1.0);
                }
                reward /= s.nuclei() as f64;
                if free(s) {
                    reward -= 0.035 * (delta / s.sigma_ppm).powi(2);
                }
                if reward > best {
                    best = reward;
                    offset = delta;
                }
            }
            s.ppm += offset;
            for l in &mut local {
                l.ppm += offset;
            }
            self.grid.render(&local, width, &mut model);
            let scale = std::f64::consts::PI * width / (2.0 * max_height);
            for (y, x) in remaining.iter_mut().zip(&model) {
                *y -= scale * x;
            }
        }
        Ok(system)
    }

    fn evaluate(&mut self, system: &System) -> Result<(f64, f64)> {
        let sticks = self.quantum.lines(system, self.mhz)?;
        Ok(self.evaluate_lines(system, &sticks))
    }

    fn line_support(
        &self,
        lines: &[Line],
        scale: f64,
        observed: impl Fn(usize) -> f64,
    ) -> (Vec<f64>, Vec<f64>) {
        let mut support = vec![0.0; self.prior.spins.len()];
        let mut totals = vec![0.0; support.len()];
        for l in lines {
            totals[l.spin] += l.intensity;
            let x = self.grid.index(l.ppm).round();
            if x >= 0.0 && x < self.model.len() as f64 {
                let i = x as usize;
                let signal = scale * self.model[i];
                if signal > 0. {
                    support[l.spin] += l.intensity * (observed(i) / signal).clamp(0.0, 1.0);
                }
            }
        }
        for (value, &total) in support.iter_mut().zip(&totals) {
            if total > 0. {
                *value /= total;
            }
        }
        (support, totals)
    }

    fn evaluate_lines(&mut self, system: &System, sticks: &[Line]) -> (f64, f64) {
        self.evaluations += 1;
        self.grid.render_voigt(
            sticks,
            system.linewidth_hz,
            &self.width_factors,
            self.gaussian_fraction,
            &mut self.model,
        );
        // Eliminate a single common nonnegative amplitude by iteratively
        // reweighted projection. Relative site integrals remain constrained.
        let mut scale = 0.0;
        for iter in 0..3 {
            let (mut xy, mut xx) = (0.0, 0.0);
            for (x, y, s) in self.weighted_samples() {
                if x == 0.0 {
                    continue;
                }
                let r: f64 = s * (y - x * scale);
                let w = s
                    * s
                    * if iter == 0 || r.abs() <= HUBER {
                        1.0
                    } else {
                        HUBER / r.abs()
                    };
                xy += w * x * y;
                xx += w * x * x;
            }
            if xx > 0.0 {
                scale = (xy / xx).max(0.0);
            }
        }
        let error = self
            .weighted_samples()
            .map(|(x, y, s)| loss(s * (y - x * scale)))
            .sum::<f64>()
            / self.blank;
        (
            error + self.penalty(system) + self.unequal_widths(system),
            scale,
        )
    }

    /// Cost of widths that differ from the common one.
    fn unequal_widths(&self, system: &System) -> f64 {
        let broadening = self
            .width_factors
            .iter()
            .map(|w| w.ln().powi(2))
            .sum::<f64>();
        0.012 * broadening / system.spins.len() as f64
    }

    fn penalty(&self, system: &System) -> f64 {
        self.coordinates
            .iter()
            .map(|c| c.penalty * (c.parameter.value(system) - c.center).powi(2))
            .sum()
    }

    fn refine(
        &mut self,
        system: System,
        best: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<(System, f64)> {
        let all: Vec<_> = (0..self.coordinates.len()).collect();
        self.refine_subset(system, best, &all, cancelled)
    }

    fn refine_subset(
        &mut self,
        mut system: System,
        mut best: f64,
        subset: &[usize],
        cancelled: &impl Fn() -> bool,
    ) -> Result<(System, f64)> {
        // Coordinate pattern search at successively finer physical scales.
        // Couplings are shared edges, so both sides move together.
        for factor in [1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125] {
            // In dense systems repeat a sweep when
            // moving one coordinate changes the optimum of its neighbors.
            let passes = if self.coordinates.len() > 12 { 3 } else { 1 };
            for _ in 0..passes {
                let prev = best;
                let width = system.linewidth_hz.max(self.grid.hz);
                for &i in subset {
                    if cancelled() {
                        return Err("Fit cancelled".into());
                    }
                    let c = self.coordinates[i];
                    let value = c.parameter.value(&system);
                    let mut chosen = value;
                    for sign in [-1.0, 1.0] {
                        c.parameter.assign(&mut system, value);
                        c.move_by(&mut system, sign * factor * c.step(width, self.mhz));
                        let score = self.evaluate(&system)?.0;
                        if score < best {
                            chosen = c.parameter.value(&system);
                            best = score;
                        }
                    }
                    c.parameter.assign(&mut system, chosen);
                }
                if prev - best < 1e-6 {
                    break;
                }
            }
        }
        Ok((system, best))
    }

    // Joint damped Gauss-Newton steps resolve correlated shifts and J that
    // stall coordinate search. Compress Jacobian storage to active samples
    // where the model is non-zero (render_voigt truncates at 64 half-widths
    // for η < 1 and 8 half-widths for η = 1, so zero rows drop out).
    fn polish(
        &mut self,
        system: &mut System,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<f64>> {
        let n = self.coordinates.len();
        if n == 0 || n > 64 || self.grid.hz > system.linewidth_hz {
            return Ok(None);
        }
        let mut improved = None;
        for _ in 0..4 {
            let (best, scale) = self.evaluate(system)?;
            let mut active_idx = Vec::new();
            let len = self.model.len();
            for range in &self.windows {
                for k in range.clone() {
                    if self.model[k] != 0.
                        || (k > 0 && self.model[k - 1] != 0.)
                        || (k + 1 < len && self.model[k + 1] != 0.)
                    {
                        active_idx.push(k);
                    }
                }
            }
            if active_idx.is_empty() || (n > 12 && n.saturating_mul(active_idx.len()) > 4_000_000) {
                break;
            }
            let predicted: Vec<_> = active_idx.iter().map(|&k| self.model[k] * scale).collect();
            let residual: Vec<_> = active_idx
                .iter()
                .zip(&predicted)
                .map(|(&k, &x)| self.data[k] - x)
                .collect();
            let weights: Vec<_> = active_idx
                .iter()
                .zip(&residual)
                .map(|(&k, &r)| {
                    let s = self.sample_scale[k];
                    s * s * (HUBER / (s * r).abs()).min(1.) / self.blank
                })
                .collect();
            let mut columns = Vec::with_capacity(n);
            for i in 0..n {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let c = self.coordinates[i];
                let mut trial = system.clone();
                let delta = 0.001 * c.step(system.linewidth_hz, self.mhz);
                c.parameter
                    .assign(&mut trial, c.parameter.value(system) + delta);
                let (_, trial_scale) = self.evaluate(&trial)?;
                let column: Vec<_> = active_idx
                    .iter()
                    .zip(&predicted)
                    .map(|(&k, &base)| (self.model[k] * trial_scale - base) / delta)
                    .collect();
                columns.push(column);
            }
            // Normal equations include the same Huber weights and priors
            // as the score. Retry with stronger Levenberg-Marquardt damping
            // on the same Jacobian if a full step overshoots.
            let dot = |a: &[f64], b: &[f64]| {
                a.iter()
                    .zip(b)
                    .zip(&weights)
                    .map(|((x, y), w)| x * y * w)
                    .sum::<f64>()
            };
            let mut base_matrix = vec![vec![0.; n]; n];
            let mut base_rhs = vec![0.; n];
            for (i, c) in self.coordinates.iter().enumerate() {
                base_rhs[i] = dot(&columns[i], &residual)
                    + c.penalty * (c.center - c.parameter.value(system));
                for j in 0..=i {
                    let value = dot(&columns[i], &columns[j]);
                    base_matrix[i][j] = value;
                    base_matrix[j][i] = value;
                }
                base_matrix[i][i] += c.penalty;
            }
            let mut accepted = None;
            for damp in [1.001, 1.02, 1.2] {
                let mut matrix = base_matrix.clone();
                let mut step = base_rhs.clone();
                for (i, row) in matrix.iter_mut().enumerate() {
                    row[i] = (row[i] * damp).max(1e-12);
                }
                solve_damped(&mut matrix, &mut step);
                if step.iter().any(|x| !x.is_finite()) {
                    continue;
                }
                let mut trial = system.clone();
                for (&c, delta) in self.coordinates.iter().zip(step) {
                    c.move_by(&mut trial, delta);
                }
                let score = self.evaluate(&trial)?.0;
                if score < best {
                    accepted = Some((trial, score));
                    break;
                }
            }
            let Some((trial, score)) = accepted else {
                break;
            };
            *system = trial;
            improved = Some(score);
            if best - score < 1e-9 {
                break;
            }
        }
        Ok(improved)
    }
}

/// Fit shifts, signed couplings, a shared linewidth and a shared amplitude.
/// Set a parameter's prior uncertainty to zero to hold it fixed.
pub fn fit(system: &System, ppm: &[f64], measured: &[f64], mhz: f64) -> Result<Fit> {
    fit_with_cancel(system, ppm, measured, mhz, || false)
}

/// Interruptible variant. No partial fit is returned after cancellation.
pub fn fit_with_cancel(
    system: &System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: impl Fn() -> bool,
) -> Result<Fit> {
    fit_from_with_cancel(system, system, ppm, measured, mhz, cancelled)
}

/// Half-width of each fixed window around a supplied starting shift.
pub const LOCAL_WINDOW_HZ: f64 = 22.;

/// Priors used by [`fit_near_with_cancel`]. Pinned shifts and zero-uncertainty
/// parameters stay locked. At 3.5 standard deviations a J can move by at most
/// 98% of its starting magnitude, preserving its sign. A zero J stays zero.
pub fn local_prior(initial: &System) -> System {
    let mut prior = initial.clone();
    for s in prior.spins.iter_mut().filter(|s| free(s)) {
        s.sigma_ppm = 0.004;
    }
    for j in prior.couplings.iter_mut().filter(|j| j.sigma_hz > 0.) {
        j.sigma_hz = 0.6_f64.min(0.28 * j.hz.abs());
    }
    prior
}

fn local_windows(initial: &System, ppm: &[f64], mhz: f64) -> Result<Vec<Range<usize>>> {
    let (&first, &last) = ppm.first().zip(ppm.last()).ok_or("Empty ppm grid")?;
    let mut windows: Vec<Range<usize>> = Vec::new();
    for (i, s) in initial.spins.iter().enumerate() {
        if !(first.min(last)..=first.max(last)).contains(&s.ppm) {
            return Err(format!(
                "Starting shift for site {} is outside the ppm grid",
                i + 1
            ));
        }
        let direction = if first < last { 1. } else { -1. };
        let offset = |x: f64| (x - s.ppm) * direction * mhz;
        let start = ppm.partition_point(|&x| offset(x) < -LOCAL_WINDOW_HZ);
        let end = ppm.partition_point(|&x| offset(x) <= LOCAL_WINDOW_HZ);
        if start == end {
            return Err(format!("No samples near starting shift for site {}", i + 1));
        }
        windows.push(start..end);
    }
    windows.sort_unstable_by_key(|r| r.start);
    windows.dedup_by(|next, prev| {
        if next.start > prev.end {
            return false;
        }
        prev.end = prev.end.max(next.end);
        true
    });
    Ok(windows)
}

/// Relative L2 residual over the union of the fixed windows used by
/// [`fit_near_with_cancel`]. Pass the starting system, before refinement.
/// Returns None for incompatible data, uncovered starts or zero local power.
pub fn local_relative_error(
    initial: &System,
    ppm: &[f64],
    measured: &[f64],
    residual: &[f64],
    mhz: f64,
) -> Option<f64> {
    if measured.len() != ppm.len() || residual.len() != ppm.len() || !(mhz.is_finite() && mhz > 0.)
    {
        return None;
    }
    Grid::new(ppm, mhz).ok()?;
    let (mut error, mut power) = (0., 0.);
    for i in local_windows(initial, ppm, mhz).ok()?.into_iter().flatten() {
        error += residual[i].powi(2);
        power += measured[i].powi(2);
    }
    (power > 0. && power.is_finite() && error.is_finite()).then(|| (error / power).sqrt())
}

/// Refine an assigned system with [`local_prior`] in the union of ±22 Hz
/// windows fixed at the supplied shifts. The score and amplitude use these
/// windows. Simulation, residual, relative error and unexplained peaks still
/// cover the whole trace. Starting signs are inputs to this fit.
pub fn fit_near_with_cancel(
    initial: &System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: impl Fn() -> bool,
) -> Result<Fit> {
    fit_near_with_satellites(initial, ppm, measured, mhz, &[], cancelled)
}

/// Local spin refinement with known external singlets. Estimate the satellite
/// contribution independently of the spin system, before refining it. The fit
/// and residual are returned on the original, unmodified measurement scale.
pub fn fit_near_with_satellites(
    initial: &System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    pairs: &[SatellitePair],
    cancelled: impl Fn() -> bool,
) -> Result<Fit> {
    validate(initial, mhz)?;
    let prior = local_prior(initial);
    let mut fit = fit_trace(
        &prior,
        &prior,
        ppm,
        measured,
        mhz,
        FitModel::Local(pairs),
        &cancelled,
    )?;
    let trial = detect::check_edges(initial, ppm, measured, mhz, pairs, &fit, cancelled)?;
    if let Some(review) = &mut fit.local_review {
        review.weak_trial = trial;
    }
    Ok(fit)
}

/// Fit from an explicit starting point. The prior system supplies the spin
/// topology, fixed parameters, uncertainties and centers for the penalties.
/// Initial values change only the first start, which is always refined when edited.
pub fn fit_from_with_cancel(
    system: &System,
    initial: &System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: impl Fn() -> bool,
) -> Result<Fit> {
    validate(system, mhz)?;
    fit_trace(
        system,
        initial,
        ppm,
        measured,
        mhz,
        FitModel::Exact,
        cancelled,
    )
}

/// Full-trace structure assignment and subsequent refits. Components above
/// the exact basis cap are partitioned into quantum clusters. Inspect
/// Fit::clustered and the pair-specific warnings before interpreting J values.
/// Use fit_from_with_cancel to require exact diagonalization throughout.
pub fn refine_assignment_with_cancel(
    system: &System,
    initial: &System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: impl Fn() -> bool,
) -> Result<Fit> {
    validate(system, mhz)?;
    fit_trace(
        system,
        initial,
        ppm,
        measured,
        mhz,
        FitModel::Assignment { common_only: false },
        cancelled,
    )
}

enum FitModel<'a> {
    Split([usize; 2]),
    Exact,
    Assignment { common_only: bool },
    Local(&'a [SatellitePair]),
}

fn fit_start(system: &System, initial: &System, mhz: f64) -> Result<(System, bool)> {
    if !system
        .spins
        .iter()
        .map(|s| (s.count, s.copies))
        .eq(initial.spins.iter().map(|s| (s.count, s.copies)))
        || !system
            .couplings
            .iter()
            .map(|j| (j.a, j.b))
            .eq(initial.couplings.iter().map(|j| (j.a, j.b)))
    {
        return Err("Initial values must match the prior sites and coupling pairs in order".into());
    }
    let mut start = system.clone();
    start.linewidth_hz = initial.linewidth_hz;
    let mut edited = start.linewidth_hz != system.linewidth_hz;
    for (s, guess) in start.spins.iter_mut().zip(&initial.spins) {
        if free(s) {
            edited |= s.ppm != guess.ppm;
            s.ppm = guess.ppm;
        }
    }
    for (j, guess) in start.couplings.iter_mut().zip(&initial.couplings) {
        if j.sigma_hz > 0. {
            edited |= j.hz != guess.hz;
            j.hz = guess.hz;
        }
    }
    if edited {
        validate(&start, mhz)?;
    }
    Ok((start, edited))
}

// Weight of each site's coupling priors: an even split between sites, or
// less for a multiplet dwarfed by taller signals. Reshaping a multiplet can
// repay only its own share of the signal energy, so a J prior worth more
// than a few times that share would freeze the prediction. Shift priors keep
// the even weight: a site moved onto a foreign signal gains more than its own.
const DWARFED: f64 = 6.;
fn coupling_weights(system: &System, mhz: f64) -> Vec<f64> {
    let width = system.linewidth_hz;
    let mut energy: Vec<_> = (0..system.spins.len())
        .map(|i| {
            let lines = seed_template(system, i, mhz);
            let mut sum = 0.;
            for a in &lines {
                for b in &lines {
                    sum +=
                        a.intensity * b.intensity / (1. + ((a.ppm - b.ppm) * mhz / width).powi(2));
                }
            }
            sum
        })
        .collect();
    let total: f64 = energy.iter().sum();
    let even = 1. / energy.len() as f64;
    for e in &mut energy {
        *e = (DWARFED * *e / total).min(even);
    }
    energy
}

/// Fixed per-sample residual scaling derived from the local ±15 Hz peak envelope.
/// Inside each multiplet the envelope equals its tallest apex so Lorentzian line
/// shapes and intensity ratios stay undistorted, while across multiplets squared
/// residuals scale proportionally to area instead of `height²`, with Huber
/// capping preserved on unassigned solvent and impurity peaks.
fn envelope_scale(data: &[f64], hz_per_point: f64) -> Vec<f64> {
    let n = data.len();
    if n == 0 || hz_per_point <= 0. {
        return vec![1.0; n];
    }
    let stride = (n / 4096).max(1);
    let mut sub: Vec<f64> = data.iter().step_by(stride).copied().collect();
    sub.sort_by(f64::total_cmp);
    let med = sub[sub.len() / 2];
    let mut devs: Vec<f64> = sub.iter().map(|&v| (v - med).abs()).collect();
    devs.sort_by(f64::total_cmp);
    let noise = 1.4826 * devs[devs.len() / 2];
    let floor = (8.0 * noise).max(0.03);

    let half = (15.0 / hz_per_point).round().max(1.0) as usize;
    let mut env = vec![0.0_f64; n];
    let mut deque: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    let push = |deque: &mut std::collections::VecDeque<usize>, idx: usize| {
        let v = data[idx].max(0.0);
        while let Some(&back) = deque.back() {
            if data[back].max(0.0) <= v {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back(idx);
    };
    for idx in 0..half.min(n) {
        push(&mut deque, idx);
    }
    for (i, slot) in env.iter_mut().enumerate() {
        let add = i + half;
        if add < n {
            push(&mut deque, add);
        }
        let lo = i.saturating_sub(half);
        while let Some(&front) = deque.front() {
            if front < lo {
                deque.pop_front();
            } else {
                break;
            }
        }
        *slot = deque.front().map_or(0.0, |&j| data[j].max(0.0));
    }
    env.into_iter()
        .map(|e| ((1.0 + floor) / (e + floor)).sqrt())
        .collect()
}

fn fit_trace(
    system: &System,
    initial: &System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    mode: FitModel<'_>,
    cancelled: impl Fn() -> bool,
) -> Result<Fit> {
    let local = matches!(mode, FitModel::Local(_));
    let (mut start, edited) = fit_start(system, initial, mhz)?;
    let grid = Grid::new(ppm, mhz)?;
    let full_max = measured.iter().copied().fold(0.0_f64, f64::max);
    if measured.len() != ppm.len()
        || (!local && full_max <= 0.0)
        || measured.iter().any(|y| !y.is_finite())
    {
        return Err("Expected a finite absorptive trace matching the ppm grid".into());
    }
    if cancelled() {
        return Err("Fit cancelled".into());
    }
    let windows = if local {
        local_windows(initial, ppm, mhz)?
    } else {
        std::iter::once(0..ppm.len()).collect()
    };
    let pairs = if let FitModel::Local(pairs) = mode {
        pairs
    } else {
        &[]
    };
    let (satellite_signal, calibrated) = if pairs.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        // Keep both calibration regions independent of the target spectrum.
        for pair in pairs {
            for site in &initial.spins {
                let distance = (site.ppm - pair.parent_ppm) * mhz;
                let margin = LOCAL_WINDOW_HZ + satellites::RADIUS_HZ;
                if distance.abs() <= margin {
                    return Err("Choose a satellite parent outside the spin fit windows.".into());
                }
                let outer = pair.isotope_shift_hz + f64::from(pair.isolated_side) * pair.j_hz / 2.;
                if pair.refine_hz > 0. && (distance - outer).abs() <= margin + pair.refine_hz / 2. {
                    return Err("Calibration satellite overlaps a fit window. Choose the other side or set range to 0 Hz.".into());
                }
            }
        }
        satellites::calibrated_trace(pairs, &grid, measured)?
    };
    let clean = |i: usize| measured[i] - satellite_signal.get(i).copied().unwrap_or(0.);
    let max = if local {
        windows
            .iter()
            .flat_map(|r| r.clone().map(clean))
            .fold(0.0_f64, f64::max)
    } else {
        full_max
    };
    if max <= 0. {
        return Err("No positive signal in the local fit windows".into());
    }
    let mut data = vec![0.; ppm.len()];
    for i in windows.iter().cloned().flatten() {
        data[i] = clean(i) / max;
    }
    let find_peaks = |data: &[f64], threshold: f64| {
        let mut peaks: Vec<_> = (1..data.len() - 1)
            .filter(|&i| data[i] > threshold && data[i] > data[i - 1] && data[i] >= data[i + 1])
            .collect();
        peaks.sort_unstable_by(|&a, &b| data[b].total_cmp(&data[a]));
        peaks.truncate(256);
        peaks
    };
    let peaks = find_peaks(&data, 0.005);
    let sample_scale = if matches!(mode, FitModel::Assignment { .. }) {
        envelope_scale(&data, grid.hz)
    } else {
        vec![1.0; data.len()]
    };
    let unweighted_blank: f64 = data.iter().copied().map(loss).sum();
    let blank: f64 = data
        .iter()
        .zip(&sample_scale)
        .map(|(&y, &s)| loss(s * y))
        .sum();
    let mut coordinates = vec![];
    let weight = coupling_weights(system, mhz);
    for (i, s) in system.spins.iter().enumerate().filter(|(_, s)| free(s)) {
        coordinates.push(Coordinate::new(
            Parameter::Shift(i),
            s.ppm,
            3.5 * s.sigma_ppm,
            0.025 / system.spins.len() as f64 / s.sigma_ppm.powi(2),
        ));
    }
    for (i, j) in system
        .couplings
        .iter()
        .enumerate()
        .filter(|(_, j)| j.sigma_hz > 0.)
    {
        coordinates.push(Coordinate::new(
            Parameter::Coupling(i),
            j.hz,
            3.5 * j.sigma_hz,
            // The pooled vicinal estimate is not two independent J measurements.
            // Leave the split experiment bounded, without pulling J values to the priors.
            if matches!(mode, FitModel::Split(pair) if pair.contains(&j.a) || pair.contains(&j.b)) {
                0.
            } else {
                0.0125 * (weight[j.a] + weight[j.b]) / j.sigma_hz.powi(2)
            },
        ));
    }
    coordinates.push(Coordinate::new(
        Parameter::Width,
        system.linewidth_hz.ln(),
        2.3,
        0.008,
    ));
    let mut trace = Trace {
        prior: system,
        coordinates,
        quantum: if matches!(mode, FitModel::Assignment { .. }) {
            Hamiltonian::for_assignment(&start, mhz)?
        } else {
            Hamiltonian::new(system, true)?
        },
        mhz,
        grid,
        windows,
        data,
        sample_scale,
        peaks,
        blank,
        unweighted_blank,
        model: vec![0.0; ppm.len()],
        width_factors: Vec::new(),
        gaussian_fraction: 0.0,
        evaluations: 0,
    };
    let mut starts = vec![start.clone()];
    if system.spins.iter().any(free) {
        starts.push(trace.seed(false, system.linewidth_hz, &cancelled)?);
        starts.push(trace.seed(true, system.linewidth_hz * 1.7, &cancelled)?);
    }
    // Nearly coincident priors can all choose the same lines. Also propose
    // starts at twice the linewidth so a small phase or baseline change
    // cannot so easily hide a neighboring resonance. Rank every proposal
    // using the complete Hamiltonian, retaining the user start when edited.
    if system.spins.iter().enumerate().any(|(i, s)| {
        free(s)
            && system.spins[..i]
                .iter()
                .any(|t| (s.ppm - t.ppm).abs() * mhz <= 2. * system.linewidth_hz)
    }) {
        for reverse in [false, true] {
            starts.push(trace.seed(reverse, 2. * system.linewidth_hz, &cancelled)?);
        }
    }
    let volume_search = matches!(mode, FitModel::Assignment { .. })
        && !edited
        && system.spins.len() >= 3
        && !trace.peaks.is_empty();
    let mut broad_starts = Vec::new();
    if volume_search {
        starts.push(trace.area_start(2.5, 1., &cancelled)?);
        starts.push(trace.area_start(1., 0.85, &cancelled)?);
        starts.push(trace.area_start(5.0, 0.80, &cancelled)?);
        starts.push(trace.area_start(4.0, 0.65, &cancelled)?);
        broad_starts = trace.broad_basin_starts(&cancelled)?;
    }
    let mut ranked = Vec::new();
    for (i, candidate) in starts.into_iter().enumerate() {
        let score = trace.evaluate(&candidate)?.0;
        ranked.push((candidate, score, edited && i == 0));
    }
    ranked.sort_by(|a, b| b.2.cmp(&a.2).then_with(|| a.1.total_cmp(&b.1)));
    let limit: usize = if edited || volume_search { 3 } else { 2 };
    let mut selected: Vec<(System, f64)> = ranked
        .iter()
        .take(limit.saturating_sub(usize::from(!broad_starts.is_empty())))
        .map(|(c, s, _)| (c.clone(), *s))
        .collect();
    // Admit the best distinct broadened basin-hopping start into quantum
    // refinement (keeping total finalist count bounded at 3) so a few-Hz line
    // offset on the sharp trace cannot discard an area-balanced arrangement.
    for mut candidate in broad_starts {
        let distinct = selected.iter().all(|(existing, _)| {
            candidate
                .spins
                .iter()
                .zip(&existing.spins)
                .any(|(a, b)| (a.ppm - b.ppm).abs() * mhz > 12.)
        });
        if !distinct {
            continue;
        }
        // Coarse-to-fine handoff: settle shifts at moderate width first so
        // sites glide smoothly from the broadened envelope into multiplet centers.
        let saved_width = candidate.linewidth_hz;
        let shift_coords: Vec<usize> = (0..trace.coordinates.len())
            .filter(|&i| matches!(trace.coordinates[i].parameter, Parameter::Shift(_)))
            .collect();
        if !shift_coords.is_empty() {
            candidate.linewidth_hz = saved_width.max(3.5);
            let coarse_score = trace.evaluate(&candidate)?.0;
            candidate = trace
                .refine_subset(candidate, coarse_score, &shift_coords, &cancelled)?
                .0;
            candidate.linewidth_hz = saved_width;
        }
        let score = trace.evaluate(&candidate)?.0;
        selected.push((candidate, score));
        break;
    }
    if selected.len() < limit {
        for (c, s, _) in ranked.into_iter().skip(selected.len()) {
            selected.push((c, s));
            if selected.len() >= limit {
                break;
            }
        }
    }
    let mut finalists = Vec::new();
    for (candidate, score) in selected {
        finalists.push(trace.refine(candidate, score, &cancelled)?);
    }
    let (best, score) = finalists
        .iter_mut()
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap();
    if let Some(improved) = trace.polish(best, &cancelled)? {
        *score = improved;
    }
    // A coarse step on one shift can break a nearly symmetric multiplet or
    // send a correlated J away from the solution. Also try a joint refinement
    // directly from the supplied parameters, with the same loss and priors.
    if let Some(score) = trace.polish(&mut start, &cancelled)? {
        finalists.push((start, score));
    }
    finalists.sort_by(|a, b| b.1.total_cmp(&a.1));
    let (mut system, mut shared_score) = finalists.pop().unwrap();
    // Resolve misplaced sites and competing assignments before adding width
    // parameters. Relocate trapped sites onto unexplained residual envelopes
    // first, then run up to three improving pairwise exchanges so coupling
    // networks align with the right multiplets (e.g. ring CH vs α-CH₂).
    if volume_search
        && let Some((relocated, cost)) =
            trace.relocate_to_residual(&system, shared_score, &cancelled)?
    {
        let (mut trial, mut trial_score) = trace.refine(relocated, cost, &cancelled)?;
        if let Some(polished) = trace.polish(&mut trial, &cancelled)? {
            trial_score = polished;
        }
        if trial_score < shared_score {
            finalists.push((system, shared_score));
            system = trial;
            shared_score = trial_score;
        }
    }
    if volume_search {
        for _ in 0..3 {
            let Some((swapped, cost)) = trace.exchange(&system, shared_score, &cancelled)? else {
                break;
            };
            let (mut trial, mut trial_score) = trace.refine(swapped, cost, &cancelled)?;
            if let Some(polished) = trace.polish(&mut trial, &cancelled)? {
                trial_score = polished;
            }
            if trial_score < shared_score - 1e-5 {
                finalists.push((system, shared_score));
                system = trial;
                shared_score = trial_score;
            } else {
                break;
            }
        }
    }
    // Linked multiplet matching may temporarily tighten priors around clean
    // measured multiplets while whole-trace refinement settles overlapped
    // partners. Keep the original search coordinates so the final score and
    // reported coupling_bounds_hz stay comparable across candidates and review.
    let original_coordinates = trace.coordinates.clone();
    if volume_search {
        let regions = regions::discover(ppm, measured, mhz);
        if let Some((found, cost)) =
            trace.match_multiplets(&system, shared_score, &regions, &cancelled)?
        {
            let (mut trial, mut trial_score) = trace.refine(found, cost, &cancelled)?;
            if let Some(polished) = trace.polish(&mut trial, &cancelled)? {
                trial_score = polished;
            }
            if trial_score < shared_score {
                system = trial;
                shared_score = trial_score;
            }
        }
        // The shapes of the linked multiplets decided. Their measured widths
        // and tightened priors now define the score of the result.
        let widths = matches!(mode, FitModel::Assignment { common_only: false });
        if let Some(found) = trace.match_linked(&system, &regions, widths, &cancelled)? {
            let cost = trace.evaluate(&found)?.0;
            (system, shared_score) = trace.refine(found, cost, &cancelled)?;
            if let Some(polished) = trace.polish(&mut system, &cancelled)? {
                shared_score = polished;
            }
        }
    }
    if volume_search
        && let Some((mut trial, mut trial_score)) =
            trace.exchange_couplings(&system, shared_score, &cancelled)?
    {
        if let Some(polished) = trace.polish(&mut trial, &cancelled)? {
            trial_score = polished;
        }
        if trial_score < shared_score {
            system = trial;
        }
    }
    // Restore the unweighted Huber scale before group-width testing so
    // shared_error matches the common-width fit exactly and Fit.score,
    // poor_match, close-alternative checks, and compare.rs rankings remain
    // calibrated on the exact unweighted scale even on noisy spectra.
    trace.sample_scale.fill(1.0);
    trace.blank = trace.unweighted_blank;
    let group_widths = if matches!(mode, FitModel::Assignment { common_only: false }) {
        trace.test_widths(&mut system, &cancelled)?
    } else {
        trace.refine_lineshape(&mut system, &cancelled)?;
        None
    };
    trace.coordinates = original_coordinates;
    let saved_wf = std::mem::take(&mut trace.width_factors);
    for (alternative, other_score) in &mut finalists {
        *other_score = trace.score_at_current_lineshape(alternative)?;
    }
    trace.width_factors = saved_wf;
    let (score, unit_scale) = trace.evaluate(&system)?;
    let scale = unit_scale * max;
    let mut simulated: Vec<_> = trace.model.iter().map(|&x| scale * x).collect();
    for (total, extra) in simulated.iter_mut().zip(&satellite_signal) {
        *total += extra;
    }
    let residual: Vec<_> = measured
        .iter()
        .zip(&simulated)
        .map(|(y, m)| y - m)
        .collect();
    let relative_error = (residual.iter().map(|x| x * x).sum::<f64>()
        / measured.iter().map(|x| x * x).sum::<f64>())
    .sqrt();
    let lines = trace.quantum.lines(&system, mhz)?;
    let (support, totals) = trace.line_support(&lines, scale, clean);
    let approximation = trace.quantum.warning(&system, mhz, group_widths.as_ref());
    let clustered = approximation.is_some();
    let mut warnings: Vec<_> = approximation.into_iter().collect();
    if let Some(widths) = &group_widths {
        warnings.push(format!(
            "Effective widths by group. One area scale. With a common {:.2} Hz width the full residual was {:.1}%. Check overlap and unresolved couplings before interpreting linewidths.",
            widths.shared_hz, 100. * widths.shared_error
        ));
        if widths.limited.contains(&true) {
            warnings.push("A group reached the width search limit. Check for missing splittings or unresolved lines before interpreting its FWHM.".into());
        }
    }
    if trace.gaussian_fraction > 0.0 {
        warnings.push(format!(
            "Pseudo-Voigt lineshape ({:.0}% Gaussian, shared FWHM and unit area).",
            100.0 * trace.gaussian_fraction
        ));
    }
    if local {
        warnings.push(format!(
            "Local fit within ±{LOCAL_WINDOW_HZ} Hz of starting shifts. Signed J priors preserve the supplied signs."
        ));
    }
    if finalists.iter().any(|(alternative, other_score)| {
        if other_score - score >= CLOSE_SCORE {
            return false;
        }
        let differs = |i: usize, k: usize| {
            (alternative.spins[i].ppm - system.spins[k].ppm).abs() * mhz > system.linewidth_hz
        };
        // Exchanging the two protons of one parent is the same site assignment.
        let swapped = matches!(mode, FitModel::Split([a,b]) if !differs(a,b) && !differs(b,a));
        system.spins.iter().enumerate().any(|(i, _)| {
            differs(i, i) && !matches!(mode,FitModel::Split(pair) if swapped && pair.contains(&i))
        })
    }) {
        warnings.push("Another fit with different site assignments has a similar score".into());
    }
    let mut missing = 0;
    for (i, (value, total)) in support.iter().zip(totals).enumerate() {
        if total == 0.0 {
            warnings.push(format!(
                "Site {} has no separately resolved transitions",
                i + 1
            ));
            continue;
        }
        if *value < 0.4 {
            warnings.push(format!(
                "Weak or missing signal for site {} near {:.3} ppm",
                i + 1,
                system.spins[i].ppm
            ));
            missing += 1;
        }
        let p = &trace.prior.spins[i];
        if (system.spins[i].ppm - p.ppm).abs() > 2.0 * p.sigma_ppm {
            warnings.push(format!(
                "Site {} moved over two prior standard deviations",
                i + 1
            ));
        }
    }
    for (j, p) in system.couplings.iter().zip(&trace.prior.couplings) {
        if (j.hz - p.hz).abs() > 2.0 * p.sigma_hz {
            warnings.push(format!(
                "Coupling {}–{} differs from the prior by over two standard deviations",
                j.a + 1,
                j.b + 1
            ));
        }
    }
    // Leave solvent and reference signals in the residual. The caller can
    // annotate likely origins using acquisition metadata unavailable here.
    let mut unexplained_ppm: Vec<f64> = Vec::new();
    let observed = if local {
        find_peaks(measured, 0.005 * full_max)
    } else {
        trace.peaks
    };
    for i in observed {
        if residual[i] > 0.008 * full_max
            && residual[i] > measured[i] * 0.5
            && unexplained_ppm
                .iter()
                .all(|&p| (p - ppm[i]).abs() * mhz > system.linewidth_hz * 2.)
        {
            unexplained_ppm.push(if ppm[i].abs() < 0.0005 { 0. } else { ppm[i] });
        }
    }
    // Heuristic review flags, not thresholds for assigning identity.
    let poor_match = score > 0.45 || missing * 3 >= system.spins.len();
    if poor_match {
        warnings.push("Poor match. Check the candidate, referencing and additional species".into());
    }
    if limited_resolution(system.linewidth_hz, trace.grid.hz) {
        warnings.push("Linewidth or sampling may obscure diagnostic splittings".into());
    }
    // Union of the same windows used in the assignment table, in sample
    // order so the result is independent of axis direction and site order.
    let radius = 20. / trace.grid.hz;
    let window = |s: &Spin| {
        let center = trace.grid.index(s.ppm);
        let bound = |v: f64| (v.round() as usize).min(measured.len());
        bound(center - radius)..bound(center + radius)
    };
    let site_windows: Vec<_> = system.spins.iter().map(window).collect();
    let mut supported: Vec<_> = site_windows
        .iter()
        .zip(&support)
        .filter(|(_, fraction)| **fraction >= 0.4)
        .map(|(range, _)| range)
        .collect();
    supported.sort_unstable_by_key(|r| r.start);
    let (mut end, mut error, mut power) = (0, 0., 0.);
    for range in supported {
        for i in end.max(range.start)..range.end {
            error += residual[i].powi(2);
            power += measured[i].powi(2);
        }
        end = end.max(range.end);
    }
    let site_error = (power > 0.).then(|| (error / power).sqrt());
    let mut coupling_bounds_hz: Vec<_> = system.couplings.iter().map(|j| [j.hz; 2]).collect();
    for c in &trace.coordinates {
        if let Parameter::Coupling(i) = c.parameter {
            coupling_bounds_hz[i] = [c.center - c.radius, c.center + c.radius];
        }
    }
    let satellites: Vec<_> = pairs.iter().cloned().zip(calibrated).collect();
    let local_review = local.then(|| {
        detect::review(
            &trace.grid,
            &trace.windows,
            &system.spins,
            measured,
            &satellite_signal,
            &residual,
            &satellites,
        )
    });
    Ok(Fit {
        group_widths,
        gaussian_fraction: trace.gaussian_fraction,
        initial: initial.clone(),
        lines,
        clustered,
        local_review,
        methylene: None,
        methylene_alternative: None,
        satellites,
        satellite_signal,
        system,
        simulated,
        residual,
        scale,
        relative_error,
        site_error,
        site_windows,
        coupling_bounds_hz,
        score,
        support,
        unexplained_ppm,
        poor_match,
        warnings,
        evaluations: trace.evaluations,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn pair(a: (f64, usize), b: (f64, usize), hz: f64) -> System {
        System {
            spins: [a, b]
                .into_iter()
                .map(|(ppm, count)| Spin {
                    ppm,
                    count,
                    sigma_ppm: 0.3,
                    pinned: false,
                    copies: 1,
                })
                .collect(),
            couplings: vec![Coupling {
                a: 0,
                b: 1,
                hz,
                sigma_hz: 1.5,
            }],
            linewidth_hz: 1.0,
        }
    }

    #[test]
    fn symmetry_copies_scale_one_solution_and_default_to_one() {
        // Two identical uncoupled AB systems equal one system with 2 copies.
        let one = pair((0.994, 1), (1.006, 3), 8.0);
        let mut pooled = one.clone();
        for s in &mut pooled.spins {
            s.copies = 2;
        }
        assert_eq!(pooled.spins[1].nuclei(), 6);
        let mut doubled = one.clone();
        doubled.spins.extend(one.spins.iter().cloned());
        doubled.couplings.push(Coupling {
            a: 2,
            b: 3,
            ..one.couplings[0].clone()
        });
        let ppm: Vec<_> = (0..=800).map(|i| 0.95 + i as f64 * 1e-4).collect();
        let a = simulate(&pooled, &ppm, 500.).unwrap();
        let b = simulate(&doubled, &ppm, 500.).unwrap();
        let top = b.iter().copied().fold(0., f64::max);
        assert!(top > 0.);
        assert!(a.iter().zip(&b).all(|(x, y)| (x - y).abs() < 1e-9 * top));
        // An isolated site scales the same way.
        pooled.couplings.clear();
        doubled.couplings.clear();
        let a = simulate(&pooled, &ppm, 500.).unwrap();
        let b = simulate(&doubled, &ppm, 500.).unwrap();
        assert!(a.iter().zip(&b).all(|(x, y)| (x - y).abs() < 1e-9 * top));

        // Coupled sites belong to the same copies. Zero copies is no site.
        let mut mixed = one.clone();
        mixed.spins[0].copies = 2;
        assert!(simulate(&mixed, &ppm, 500.).is_err());
        mixed.spins[1].copies = 0;
        mixed.couplings.clear();
        assert!(simulate(&mixed, &ppm, 500.).is_err());

        // Systems saved before copies existed load unchanged.
        let old: Spin =
            serde_json::from_str(r#"{"ppm":1.0,"count":3,"sigma_ppm":0.3,"pinned":false}"#)
                .unwrap();
        assert_eq!((old.copies, old.nuclei()), (1, 3));
    }

    #[test]
    fn dwarfed_multiplets_can_pay_for_leaving_their_priors() {
        // An AX pair beside an 18-proton singlet holds about 0.3% of the signal energy.
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.3,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![site(1.3, 18), site(3.0, 1), site(4.0, 1)],
            couplings: vec![Coupling {
                a: 1,
                b: 2,
                hz: 7.,
                sigma_hz: 2.,
            }],
            linewidth_hz: 1.,
        };
        let weight = coupling_weights(&prior, 400.);
        assert_eq!(weight[0], 1. / 3.);
        assert!(weight[1] < 0.01 && (weight[1] - weight[2]).abs() < 1e-12);
        // Comparable multiplets keep one even weight per site.
        let mut even = prior.clone();
        even.spins[0].count = 1;
        assert!(coupling_weights(&even, 400.).iter().all(|&x| x == 1. / 3.));

        // The weak doublets must still be able to pay for moving J off its prior.
        let mut truth = prior.clone();
        truth.spins[0].ppm = 1.32;
        truth.spins[1].ppm = 3.02;
        truth.spins[2].ppm = 3.97;
        truth.couplings[0].hz = 2.5;
        let ppm: Vec<_> = (0..=16_000).map(|i| 0.5 + i as f64 * 2.5e-4).collect();
        let measured = simulate(&truth, &ppm, 400.).unwrap();
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        assert!(
            (result.system.couplings[0].hz - 2.5).abs() < 0.1,
            "{:?}",
            result.system
        );
        assert!((result.system.spins[1].ppm - 3.02).abs() < 5e-4);
        assert!((result.system.spins[2].ppm - 3.97).abs() < 5e-4);
    }

    #[test]
    fn measured_splittings_find_which_neighbor_causes_which_coupling() {
        // H1 is a ddd whose large and small splittings are attributed to the
        // wrong neighbors by the priors, beside a dominant singlet.
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.2,
            pinned: false,
            copies: 1,
        };
        let edge = |a, b, hz| Coupling {
            a,
            b,
            hz,
            sigma_hz: 3.,
        };
        let prior = System {
            spins: vec![
                site(1.2, 9),
                site(3.4, 1),
                site(2.6, 1),
                site(2.0, 1),
                site(4.3, 1),
            ],
            couplings: vec![
                edge(1, 2, 5.5),
                edge(1, 3, 9.5),
                edge(1, 4, 5.5),
                edge(2, 3, -12.5),
            ],
            linewidth_hz: 1.,
        };
        let mut truth = prior.clone();
        for (s, ppm) in truth.spins.iter_mut().zip([1.21, 3.43, 2.57, 2.04, 4.28]) {
            s.ppm = ppm;
        }
        for (j, hz) in truth.couplings.iter_mut().zip([11.2, 2.4, 7.1, -13.8]) {
            j.hz = hz;
        }
        let ppm: Vec<_> = (0..=18_000).map(|i| 0.5 + i as f64 * 2.5e-4).collect();
        let measured = simulate(&truth, &ppm, 400.).unwrap();
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        for (j, t) in result.system.couplings.iter().zip(&truth.couplings) {
            assert!((j.hz - t.hz).abs() < 0.15, "{:?}", result.system.couplings);
        }
        for (s, t) in result.system.spins.iter().zip(&truth.spins) {
            assert!((s.ppm - t.ppm).abs() < 5e-4, "{:?}", result.system.spins);
        }
    }

    #[test]
    fn linked_multiplets_settle_shared_couplings_at_their_own_width() {
        // Ring multiplets of one proton each beside a sharp 15-proton singlet
        // and an unassigned line that holds much of the residual. The priors
        // give the large and small vicinal splittings to the wrong neighbors
        // in multiplets that share those couplings, and one multiplet has
        // four neighbors. The multiplets are broader than the singlet.
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.2,
            pinned: false,
            copies: 1,
        };
        let edge = |a, b, hz, sigma_hz| Coupling { a, b, hz, sigma_hz };
        let prior = System {
            spins: vec![
                site(1.3, 15),
                site(5.1, 1),
                site(4.7, 1),
                site(2.9, 1),
                site(3.6, 1),
                site(2.3, 1),
            ],
            couplings: vec![
                edge(1, 2, -10., 3.5),
                edge(1, 3, 5.5, 3.),
                edge(2, 3, 9.5, 3.),
                edge(1, 4, 9.5, 3.),
                edge(2, 4, 5.5, 3.),
                edge(3, 4, -13., 3.5),
                edge(3, 5, 7., 2.),
            ],
            linewidth_hz: 1.,
        };
        let mut truth = prior.clone();
        for (s, ppm) in truth
            .spins
            .iter_mut()
            .zip([1.32, 5.13, 4.66, 2.87, 3.64, 2.26])
        {
            s.ppm = ppm;
        }
        let hz = [-11.6, 8.4, 3.2, 7.4, 11.5, -14.1, 5.3];
        for (j, hz) in truth.couplings.iter_mut().zip(hz) {
            j.hz = hz;
        }
        let ppm: Vec<_> = (0..=22_000).map(|i| 0.5 + i as f64 * 2.5e-4).collect();
        let sharp = System {
            spins: vec![truth.spins[0].clone(), site(5.8, 8)],
            couplings: vec![],
            linewidth_hz: 0.7,
        };
        let mut ring = truth.clone();
        ring.spins.remove(0);
        for j in &mut ring.couplings {
            (j.a, j.b) = (j.a - 1, j.b - 1);
        }
        ring.linewidth_hz = 1.2;
        let mut measured = simulate(&sharp, &ppm, 400.).unwrap();
        for (y, x) in measured
            .iter_mut()
            .zip(simulate(&ring, &ppm, 400.).unwrap())
        {
            *y += x;
        }
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        for (j, t) in result.system.couplings.iter().zip(&truth.couplings) {
            assert!((j.hz - t.hz).abs() < 0.2, "{:?}", result.system.couplings);
        }
        for (s, t) in result.system.spins.iter().zip(&truth.spins) {
            assert!((s.ppm - t.ppm).abs() < 5e-4, "{:?}", result.system.spins);
        }
        // The unassigned line keeps the whole-trace residual high, so the
        // multiplets earn their width within their own windows.
        assert!(result.relative_error > 0.3);
        assert!(
            (result.width_hz(0) - 0.7).abs() < 0.05,
            "{:?}",
            result.group_widths
        );
        for i in 1..5 {
            assert!(
                (result.width_hz(i) - 1.2).abs() < 0.1,
                "{:?}",
                result.group_widths
            );
        }
    }

    #[test]
    fn a_broad_isolated_line_keeps_its_area_and_takes_its_own_width() {
        // A bridging hydride three times broader than the sharp ligand
        // singlets reaches a third of the height that a common width
        // predicts at its center. Its area is all there.
        let site = |ppm, count, sigma_ppm| Spin {
            ppm,
            count,
            sigma_ppm,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![site(1.5, 15, 0.3), site(3.9, 2, 0.3), site(-9., 1, 3.2)],
            couplings: vec![],
            linewidth_hz: 1.,
        };
        let ppm: Vec<_> = (0..=48_000).map(|i| -18. + i as f64 * 5e-4).collect();
        let line = |ppm_at, count, linewidth_hz| System {
            spins: vec![site(ppm_at, count, 0.3)],
            couplings: vec![],
            linewidth_hz,
        };
        let mut measured = vec![0.; ppm.len()];
        for part in [line(1.52, 15, 0.7), line(3.91, 2, 0.7), line(-10.4, 1, 2.1)] {
            for (y, x) in measured
                .iter_mut()
                .zip(simulate(&part, &ppm, 400.).unwrap())
            {
                *y += x;
            }
        }
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        assert!((result.system.spins[2].ppm + 10.4).abs() < 1e-3);
        assert!(
            (result.width_hz(0) - 0.7).abs() < 0.05,
            "{:?}",
            result.group_widths
        );
        assert!(
            (result.width_hz(2) - 2.1).abs() < 0.2,
            "{:?}",
            result.group_widths
        );
    }

    #[test]
    fn coarse_grid_does_not_panic_in_measure_widths() {
        // Reproduces coarse sampling (1.0 Hz/pt) with true width 0.3 Hz
        // (< 0.43 samples), which previously panicked in measure_widths().
        let site = |ppm| Spin {
            ppm,
            count: 1,
            sigma_ppm: 0.2,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![site(1.0), site(2.0), site(3.0), site(4.0)],
            couplings: vec![
                Coupling {
                    a: 0,
                    b: 1,
                    hz: 7.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 1,
                    b: 2,
                    hz: 5.0,
                    sigma_hz: 2.0,
                },
            ],
            linewidth_hz: 1.0,
        };
        let mut truth = prior.clone();
        truth.linewidth_hz = 0.3;
        // 400 MHz, 1.0 Hz/pt = 0.0025 ppm/pt over 0..5 ppm (2001 pts).
        let ppm: Vec<_> = (0..=2_000).map(|i| i as f64 * 0.0025).collect();
        let measured = simulate(&truth, &ppm, 400.).unwrap();
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        assert!(result.system.linewidth_hz > 0.);
    }

    #[test]
    fn flat_baseline_offset_does_not_fabricate_width_for_missing_hydride() {
        // A 0.2% constant DC baseline offset over ±10 Hz must not satisfy
        // the isolated-line area check for an absent bridging hydride.
        let site = |ppm, count, sigma_ppm| Spin {
            ppm,
            count,
            sigma_ppm,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![site(1.5, 15, 0.3), site(3.9, 2, 0.3), site(-9., 1, 3.2)],
            couplings: vec![],
            linewidth_hz: 1.,
        };
        let ppm: Vec<_> = (0..=48_000).map(|i| -18. + i as f64 * 5e-4).collect();
        let present = System {
            spins: vec![site(1.52, 15, 0.3), site(3.91, 2, 0.3)],
            couplings: vec![],
            linewidth_hz: 0.7,
        };
        let mut measured = simulate(&present, &ppm, 400.).unwrap();
        let peak_max = measured.iter().copied().fold(0_f64, f64::max);
        for y in &mut measured {
            *y += 0.002 * peak_max;
        }
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        assert!(
            result.group_widths.is_none(),
            "missing hydride should not enable group widths from flat baseline: {:?}",
            result.group_widths
        );
    }

    #[test]
    fn noisy_linked_multiplets_recover_couplings_and_preserve_original_bounds() {
        // Realistic noisy spectrum with a tall 15H singlet, an unassigned
        // solvent peak, and a coupled 5-spin multiplet system containing a
        // degree-4 site whose prior couplings are swapped relative to truth.
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.2,
            pinned: false,
            copies: 1,
        };
        let edge = |a, b, hz, sigma_hz| Coupling { a, b, hz, sigma_hz };
        let prior = System {
            spins: vec![
                site(1.3, 15),
                site(5.1, 1),
                site(4.7, 1),
                site(2.9, 1),
                site(3.6, 1),
                site(2.3, 1),
            ],
            couplings: vec![
                edge(1, 2, -10., 3.5),
                edge(1, 3, 5.5, 3.),
                edge(2, 3, 9.5, 3.),
                edge(1, 4, 9.5, 3.),
                edge(2, 4, 5.5, 3.),
                edge(3, 4, -13., 3.5),
                edge(3, 5, 7., 2.),
            ],
            linewidth_hz: 1.,
        };
        let mut truth = prior.clone();
        for (s, ppm) in truth
            .spins
            .iter_mut()
            .zip([1.32, 5.13, 4.66, 2.87, 3.64, 2.26])
        {
            s.ppm = ppm;
        }
        for (j, hz) in truth
            .couplings
            .iter_mut()
            .zip([-11.6, 8.4, 3.2, 7.4, 11.5, -14.1, 5.3])
        {
            j.hz = hz;
        }
        let ppm: Vec<_> = (0..=22_000).map(|i| 0.5 + i as f64 * 2.5e-4).collect();
        let sharp = System {
            spins: vec![truth.spins[0].clone(), site(5.8, 8)],
            couplings: vec![],
            linewidth_hz: 0.7,
        };
        let mut ring = truth.clone();
        ring.spins.remove(0);
        for j in &mut ring.couplings {
            (j.a, j.b) = (j.a - 1, j.b - 1);
        }
        ring.linewidth_hz = 1.25;
        let mut measured = simulate(&sharp, &ppm, 400.).unwrap();
        let ring_trace = simulate(&ring, &ppm, 400.).unwrap();
        let multiplet_max = ring_trace.iter().copied().fold(0_f64, f64::max);
        // Deterministic pseudo-Gaussian noise (~1.5% of multiplet apex).
        let mut state: u64 = 0x51a3_c0de_1234_5678;
        let mut next_u = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 11) as f64) / ((1_u64 << 53) as f64)
        };
        for (y, x) in measured.iter_mut().zip(ring_trace) {
            let n = (next_u() + next_u() + next_u() - 1.5) * 0.015 * multiplet_max;
            *y += x + n;
        }
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        for (j, t) in result.system.couplings.iter().zip(&truth.couplings) {
            assert!(
                (j.hz - t.hz).abs() < 0.35,
                "expected ~{}, got {:?}",
                t.hz,
                result.system.couplings
            );
        }
        // Original coupling_bounds_hz must not shrink to ±1.05 Hz after linked matching.
        for (bounds, p) in result.coupling_bounds_hz.iter().zip(&prior.couplings) {
            let span = bounds[1] - bounds[0];
            assert!(
                span >= 6.0 * p.sigma_hz,
                "coupling bounds shrank unexpectedly: {bounds:?} for sigma {}",
                p.sigma_hz
            );
        }
    }

    #[test]
    fn envelope_scale_boosts_small_multiplets_without_distorting_their_window() {
        // 400 MHz grid, 0.25 Hz/pt (1600 pts = 400 Hz = 1 ppm).
        // Tall singlet (1.0) at 100 Hz; small multiplet (0.05) around 300 Hz.
        let hz_per_pt = 0.25;
        let mut data = vec![0.0; 1600];
        data[400] = 1.0; // 100 Hz
        data[1188] = 0.05; // 297 Hz
        data[1200] = 0.05; // 300 Hz
        data[1212] = 0.05; // 303 Hz
        let scale = envelope_scale(&data, hz_per_pt);
        // Tall singlet has scale ~1.0.
        assert!((scale[400] - 1.0).abs() < 1e-6);
        // Small multiplet lines and inter-line valleys (within ±15 Hz) share
        // the exact same boosted scale so line shapes stay undistorted.
        assert!(
            scale[1200] > 3.0,
            "expected strong boost, got {}",
            scale[1200]
        );
        assert!((scale[1188] - scale[1200]).abs() < 1e-9);
        assert!((scale[1194] - scale[1200]).abs() < 1e-9);
        assert!((scale[1212] - scale[1200]).abs() < 1e-9);
    }

    #[test]
    fn broad_basin_starts_separate_small_multiplet_from_tall_singlet() {
        // Two 3H singlets + one 1H doublet whose prior starts midway between
        // a tall 3H singlet (1.0 ppm) and its true 1H doublet (1.6 ppm).
        let site = |ppm, count, sigma_ppm| Spin {
            ppm,
            count,
            sigma_ppm,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![
                site(1.0, 3, 0.3),
                site(2.5, 3, 0.3),
                site(1.25, 1, 0.4),
                site(3.2, 1, 0.3),
            ],
            couplings: vec![Coupling {
                a: 2,
                b: 3,
                hz: 7.5,
                sigma_hz: 2.0,
            }],
            linewidth_hz: 1.0,
        };
        let mut truth = prior.clone();
        truth.spins[0].ppm = 1.02;
        truth.spins[1].ppm = 2.48;
        truth.spins[2].ppm = 1.62;
        truth.spins[3].ppm = 3.18;
        let ppm: Vec<_> = (0..=8_000).map(|i| 0.5 + i as f64 * 4e-4).collect();
        let measured = simulate(&truth, &ppm, 400.).unwrap();
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        assert!(
            (result.system.spins[2].ppm - 1.62).abs() < 0.01,
            "1H doublet should settle on 1.62 ppm rather than 1.02 singlet: {:?}",
            result.system.spins
        );
    }

    #[test]
    fn noisy_spectrum_keeps_calibrated_unweighted_score_and_no_false_poor_match() {
        // Reproduces Opus's 6-site 400 MHz 16k-point probe with 0.2% noise:
        // envelope weighting during search must not inflate the reported
        // Fit.score or flip poor_match on an accurate noisy fit.
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.25,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![
                site(1.0, 3),
                site(2.0, 2),
                site(3.0, 1),
                site(4.0, 1),
                site(5.0, 1),
                site(6.0, 1),
            ],
            couplings: vec![
                Coupling {
                    a: 0,
                    b: 1,
                    hz: 7.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 2,
                    b: 3,
                    hz: 8.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 4,
                    b: 5,
                    hz: 6.5,
                    sigma_hz: 2.0,
                },
            ],
            linewidth_hz: 1.0,
        };
        let mut truth = prior.clone();
        for (s, ppm) in truth
            .spins
            .iter_mut()
            .zip([1.05, 2.04, 2.96, 4.03, 5.06, 5.95])
        {
            s.ppm = ppm;
        }
        let ppm: Vec<_> = (0..16_000).map(|i| 0.0 + i as f64 * 5e-4).collect();
        let mut measured = simulate(&truth, &ppm, 400.).unwrap();
        let peak = measured.iter().copied().fold(0_f64, f64::max);
        let mut state: u64 = 0x1234_5678_9abc_def0;
        let mut next_n = || {
            let mut sum = 0.0;
            for _ in 0..12 {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                sum += ((state >> 11) as f64) / ((1_u64 << 53) as f64);
            }
            sum - 6.0
        };
        for y in &mut measured {
            *y += 0.005 * peak * next_n();
        }
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        assert!(
            !result.poor_match && result.score < 0.15,
            "0.5% noise inflated score={} poor_match={}",
            result.score,
            result.poor_match
        );
        for (fit_s, true_s) in result.system.spins.iter().zip(&truth.spins) {
            assert!((fit_s.ppm - true_s.ppm).abs() < 0.002);
        }
    }

    #[test]
    fn strongly_coupled_ab_roof_matches_analytic_solution() {
        // Delta nu = 6 Hz, J = 8 Hz. The hypotenuse is 10 Hz.
        let mut sticks = lines(&pair((0.994, 1), (1.006, 1), 8.0), 500.0).unwrap();
        sticks.sort_by(|a, b| a.ppm.total_cmp(&b.ppm));
        assert_eq!(sticks.len(), 4);
        for (l, (hz, intensity)) in
            sticks
                .iter()
                .zip([(491., 0.1), (499., 0.9), (501., 0.9), (509., 0.1)])
        {
            assert!((l.ppm * 500. - hz).abs() < 1e-8);
            assert!((l.intensity - intensity).abs() < 1e-8);
        }
    }

    #[test]
    fn refines_strongly_coupled_ab_against_analytic_lineshape() {
        // Independent Lorentzian sum for the AB quartet above, FWHM = 1 Hz.
        let ppm: Vec<_> = (0..=1000)
            .map(|i| (480. + i as f64 * 0.04) / 500.)
            .collect();
        let measured: Vec<_> = ppm
            .iter()
            .map(|&p| {
                [(491., 0.1), (499., 0.9), (501., 0.9), (509., 0.1)]
                    .into_iter()
                    .map(|(hz, area)| area / (1. + (2. * (500. * p - hz)).powi(2)))
                    .sum::<f64>()
            })
            .collect();
        let prior = pair((0.9945, 1), (1.0065, 1), 7.5);
        let result = fit(&prior, &ppm, &measured, 500.).unwrap();
        assert!(result.relative_error < 0.02, "{:?}", result.system);
        assert!((result.system.spins[0].ppm - 0.994).abs() * 500. < 0.04);
        assert!((result.system.spins[1].ppm - 1.006).abs() * 500. < 0.04);
        assert!((result.system.couplings[0].hz - 8.).abs() < 0.1);
    }

    #[test]
    fn equivalent_sectors_match_eight_individual_nuclei_in_simulation_and_fit() {
        let mut grouped = pair((0.998, 3), (1.011, 2), 7.4);
        grouped.spins.push(Spin {
            ppm: 1.022,
            count: 3,
            ..grouped.spins[0].clone()
        });
        grouped.couplings.push(Coupling {
            a: 1,
            b: 2,
            hz: -6.1,
            sigma_hz: 1.5,
        });
        let mut expanded = System {
            spins: vec![],
            couplings: vec![],
            linewidth_hz: 1.,
        };
        for site in &grouped.spins {
            expanded.spins.extend(std::iter::repeat_n(
                Spin {
                    count: 1,
                    ..site.clone()
                },
                site.count,
            ));
        }
        for b in 3..5 {
            for (a, hz) in (0..3).map(|i| (i, 7.4)).chain((5..8).map(|i| (i, -6.1))) {
                expanded.couplings.push(Coupling {
                    a,
                    b,
                    hz,
                    sigma_hz: 1.5,
                });
            }
        }
        let ppm: Vec<_> = (0..1000).map(|i| 0.96001 + i as f64 * 0.0001).collect();
        let expected = simulate(&expanded, &ppm, 500.).unwrap();
        let actual = simulate(&grouped, &ppm, 500.).unwrap();
        for (a, b) in actual.iter().zip(&expected) {
            assert!((a - b).abs() < 1e-8, "{a} versus {b}");
        }
        let total: f64 = lines(&grouped, 500.)
            .unwrap()
            .iter()
            .map(|l| l.intensity)
            .sum();
        assert!((total - 8.).abs() < 1e-9);
        grouped.couplings[1].hz -= 0.25;
        let result = fit(&grouped, &ppm, &expected, 500.).unwrap();
        assert!(result.relative_error < 0.02, "{:?}", result.system);
        assert!((result.system.couplings[1].hz + 6.1).abs() < 0.1);
    }

    #[test]
    fn oversize_components_fail_instead_of_splitting_couplings() {
        let mut system = pair((1., 1), (2., 1), 7.);
        for i in 2..10 {
            system.spins.push(system.spins[0].clone());
            system.couplings.push(Coupling {
                a: i - 1,
                b: i,
                hz: 0.01,
                sigma_hz: 1.,
            });
        }
        assert!(
            lines(&system, 500.)
                .unwrap_err()
                .contains("magnetization block")
        );
        assert!(
            fit(&system, &[0., 1.], &[0., 1.], 500.)
                .unwrap_err()
                .contains("magnetization block")
        );
        // A zero fixed link factors exactly. A zero starting J is still adjustable.
        system.couplings[4].hz = 0.;
        assert!(lines(&system, 500.).is_ok());
        assert!(fit(&system, &[0., 1.], &[0., 1.], 500.).is_err());
        system.couplings[4].sigma_hz = 0.;
        assert!(fit(&system, &[0., 1.], &[0., 1.], 500.).is_ok());
        assert!(
            lines(&pair((1., 64), (2., 64), 1.), 500.)
                .unwrap_err()
                .contains("basis states")
        );
    }

    #[test]
    fn edited_start_preserves_prior_constraints_and_penalty() {
        let mut prior = pair((1., 1), (1.10, 1), 4.);
        prior.couplings[0].sigma_hz = 3.;
        prior.spins[0].pinned = true;
        let mut initial = pair((1., 1), (1.012, 1), 8.);
        initial.linewidth_hz = 1.4;
        let ppm: Vec<_> = (0..1000).map(|i| 0.95 + i as f64 / 5000.).collect();
        let measured = simulate(&initial, &ppm, 500.).unwrap();
        initial.spins[0].ppm = 2.;
        initial.couplings[0].sigma_hz = 0.;
        let result =
            fit_from_with_cancel(&prior, &initial, &ppm, &measured, 500., || false).unwrap();
        assert_eq!(result.system.spins[0].ppm, 1.);
        assert!(result.system.spins[0].pinned);
        assert_eq!(result.system.couplings[0].sigma_hz, 3.);
        assert!(
            (result.system.couplings[0].hz - 8.).abs() < 0.15,
            "{:?}",
            result.system
        );
        assert!((result.system.linewidth_hz - 1.4).abs() < 0.1);
        assert!(result.score > 0.02);
        initial.spins[0].count = 2;
        assert!(fit_from_with_cancel(&prior, &initial, &ppm, &measured, 500., || false).is_err());
    }

    #[test]
    fn first_order_weak_limit_matches_exact_ethyl_profile() {
        let ethyl = pair((1.25, 3), (4.1, 2), 7.0);
        let ppm: Vec<_> = (0..15000).map(|i| 5.0 - i as f64 / 3000.0).collect();
        let grid = Grid::new(&ppm, 600.0).unwrap();
        let full = simulate(&ethyl, &ppm, 600.0).unwrap();
        let mut approximate = vec![0.0; ppm.len()];
        let sticks: Vec<_> = (0..2)
            .flat_map(|i| seed_template(&ethyl, i, 600.))
            .collect();
        assert_eq!(sticks.len(), 7);
        grid.render(&sticks, 1.0, &mut approximate);
        let sse: f64 = full
            .iter()
            .zip(approximate)
            .map(|(y, x)| (y - x).powi(2))
            .sum();
        let norm: f64 = full.iter().map(|x| x * x).sum();
        assert!((sse / norm).sqrt() < 0.05);
        let larger = pair((1.0, 6), (3.0, 3), 6.9);
        let total: f64 = lines(&larger, 600.)
            .unwrap()
            .iter()
            .map(|l| l.intensity)
            .sum();
        assert!((total - 9.0).abs() < 1e-8);
    }

    #[test]
    fn fits_shared_j_and_width_without_moving_pinned_site() {
        let ppm: Vec<_> = (0..10000).map(|i| i as f64 / 2000.0).collect();
        let mut truth = pair((1.29, 3), (4.21, 2), 7.2);
        truth.linewidth_hz = 1.3;
        let mut data = simulate(&truth, &ppm, 500.0).unwrap();
        for y in &mut data {
            *y *= 16.;
        }
        data[5500] += 1.5;
        let mut prior = pair((1.29, 3), (4.12, 2), 7.0);
        prior.spins[0].pinned = true;
        let f = fit(&prior, &ppm, &data, 500.0).unwrap();
        assert_eq!(prior.spins[0].ppm, f.system.spins[0].ppm);
        assert!((f.system.spins[1].ppm - 4.21).abs() < 0.0002);
        assert!((f.system.couplings[0].hz - 7.2).abs() < 0.1);
        assert!((f.system.linewidth_hz - 1.3).abs() < 0.1);
        assert!(f.residual[5500] > 1.4);
        assert!(f.site_error.unwrap() < f.relative_error);
        let selected = (0..data.len()).filter(|&i| {
            f.system
                .spins
                .iter()
                .any(|s| (ppm[i] - s.ppm).abs() * 500. < 20.)
        });
        let (err, power) = selected.fold((0., 0.), |(r, p), i| {
            (r + f.residual[i].powi(2), p + data[i].powi(2))
        });
        assert!((f.site_error.unwrap() - (err / power).sqrt()).abs() < 0.0001);
        assert!(!f.poor_match);
        let bad = pair((0.4, 3), (2.0, 2), 7.0);
        assert!(fit(&bad, &ppm, &data, 500.0).unwrap().poor_match);
    }

    #[test]
    fn local_fit_refines_signed_abx_and_retains_the_full_residual() {
        let mut truth = pair((1., 1), (1.018, 1), -12.);
        truth.spins.push(Spin {
            ppm: 1.24,
            ..truth.spins[0].clone()
        });
        for (a, hz) in [(0, 6.4), (1, -0.35)] {
            truth.couplings.push(Coupling {
                a,
                b: 2,
                hz,
                sigma_hz: 4.,
            });
        }
        truth.linewidth_hz = 1.3;
        let ppm: Vec<_> = (0..=1800).map(|i| 1.35 - i as f64 / 4000.).collect();
        let mut y = simulate(&truth, &ppm, 500.).unwrap();
        let mut start = truth.clone();
        start.spins[0].pinned = true;
        start.spins[1].ppm -= 0.0005;
        start.spins[2].ppm += 0.0007;
        start.couplings[0].hz = -11.8;
        start.couplings[1].hz = 6.6;
        start.linewidth_hz = 1.;
        let clean = fit_near_with_cancel(&start, &ppm, &y, 500., || false).unwrap();
        // Dominant unrelated peak between the two disjoint regions.
        y[900] += 100.;
        let f = fit_near_with_cancel(&start, &ppm, &y, 500., || false).unwrap();
        assert_eq!(f.score, clean.score);
        assert_eq!(f.simulated, clean.simulated);
        assert_eq!(f.unexplained_ppm[0], ppm[900]);
        assert_eq!(f.residual[900], y[900] - f.simulated[900]);
        assert!(f.relative_error > 0.99);
        let local = local_relative_error(&start, &ppm, &y, &f.residual, 500.).unwrap();
        assert!(local < 0.02, "{local} {:?}", f.system);
        assert_eq!(f.system.spins[0].ppm, 1.);
        assert_eq!(f.system.spins[1].sigma_ppm, 0.004);
        assert_eq!(f.system.couplings[0].sigma_hz, 0.6);
        assert_eq!(f.system.couplings[2].sigma_hz, 0.28 * 0.35);
        for (actual, expected) in f.system.couplings.iter().zip(&truth.couplings) {
            assert!((actual.hz - expected.hz).abs() < 0.1, "{actual:?}");
        }
        assert!((f.system.linewidth_hz - truth.linewidth_hz).abs() < 0.03);
        assert!(f.warnings.iter().any(|w| w.contains("Signed J")));
    }

    #[test]
    fn local_fit_excludes_simulated_wings_from_loss_and_scale() {
        // Large splitting puts some strong lines beyond the fitting windows.
        let mut start = pair((1., 1), (1.25, 1), -42.);
        start.couplings[0].sigma_hz = 0.;
        start.spins[1].sigma_ppm = 0.;
        let ppm: Vec<_> = (0..=2048).map(|i| 0.875 + i as f64 / 4096.).collect();
        let y: Vec<_> = simulate(&start, &ppm, 512.)
            .unwrap()
            .iter()
            .map(|x| 3. * x)
            .collect();
        let f = fit_near_with_cancel(&start, &ppm, &y, 512., || false).unwrap();
        assert!(f.score < 1e-20);
        assert!((f.scale - 3.).abs() < 1e-10);
        assert!(f.relative_error < 1e-10);
        assert_eq!(f.system.couplings[0].sigma_hz, 0.);
        assert_eq!(f.system.spins[1].sigma_ppm, 0.);
    }

    #[test]
    fn local_fit_counts_the_satellite_once_and_keeps_calibration_outside() {
        let ppm: Vec<_> = (0..4096).map(|i| 2.5 - i as f64 / 4096.).collect();
        let system = pair((2.125, 1), (2.36, 1), 6.);
        let ring = simulate(&system, &ppm, 512.).unwrap();
        let mut data = ring.clone();
        for (v, x) in data.iter_mut().zip(&ppm) {
            let shape = |p: f64| (-((x - p) * 512.).powi(2)).exp();
            *v += 50. * shape(2.) + 0.25 * (shape(1.875) + shape(2.125));
        }
        let mut parent = SatellitePair {
            parent_ppm: 2.,
            j_hz: 127.,
            isotope_shift_hz: 0.,
            abundance: 1. / 101.,
            refine_hz: 2.,
            isolated_side: -1,
        };
        let run = |p: &SatellitePair| {
            fit_near_with_satellites(&system, &ppm, &data, 512., std::slice::from_ref(p), || {
                false
            })
        };
        let f = run(&parent).unwrap();
        assert!((f.satellites[0].1 - 128.).abs() < 0.03);
        assert!(f.site_error.unwrap() < 0.01);
        assert!((f.satellite_signal[1536] - 0.25).abs() < 0.001);
        for (i, &y) in data.iter().enumerate() {
            assert!((f.residual[i] + f.simulated[i] - y).abs() < 1e-10);
        }
        parent.isolated_side = 1;
        assert!(run(&parent).unwrap_err().contains("overlaps"));
        parent.refine_hz = 0.;
        assert_eq!(run(&parent).unwrap().satellites[0].1, 127.);
    }

    #[test]
    fn local_windows_count_overlaps_once_and_require_covered_starts_and_signal() {
        let start = pair((1., 1), (1.125, 1), 7.);
        let ppm: Vec<_> = (-32..=64).map(|i| 1. + i as f64 / 256.).collect();
        let mut y = vec![0.; ppm.len()];
        y[0] = 10.;
        assert!(
            fit_near_with_cancel(&start, &ppm, &y, 256., || false)
                .unwrap_err()
                .contains("No positive signal")
        );
        assert_eq!(local_relative_error(&start, &ppm, &y, &y, 256.), None);
        // ±22 Hz around centers 32 samples apart. Only one overlapping point
        // has a residual and both outer boundary samples have signal.
        y[10] = 3.;
        y[48] = 4.;
        y[86] = 12.;
        let mut residual = vec![0.; ppm.len()];
        residual[48] = 4.;
        assert_eq!(
            local_relative_error(&start, &ppm, &y, &residual, 256.),
            Some(4. / 13.)
        );
        assert!(
            fit_near_with_cancel(&start, &ppm[..60], &y[..60], 256., || false)
                .unwrap_err()
                .contains("site 2")
        );
        assert!(
            fit_near_with_cancel(&start, &ppm, &y, 256., || true)
                .unwrap_err()
                .contains("cancelled")
        );
    }

    #[test]
    fn malformed_inputs_and_cancellation() {
        let mut s = pair((1.0, 1), (2.0, 1), 7.);
        assert!(
            fit_with_cancel(&s, &[0., 1.], &[0., 1.], 500., || true)
                .unwrap_err()
                .contains("cancelled")
        );
        assert!(fit(&s, &[0., 1.], &[0., 0.], 500.).is_err());
        assert!(simulate(&s, &[0., 1., 1.], 500.).is_err());
        s.couplings.push(Coupling {
            a: 1,
            b: 0,
            hz: -7.,
            sigma_hz: 0.,
        });
        assert!(lines(&s, 500.).is_err());
    }

    #[test]
    fn pseudo_voigt_preserves_area_fwhm_and_lorentzian_limit() {
        let single = System {
            spins: vec![Spin {
                ppm: 2.0,
                count: 1,
                sigma_ppm: 0.2,
                pinned: false,
                copies: 1,
            }],
            couplings: vec![],
            linewidth_hz: 1.6,
        };
        let mhz = 500.0;
        let step_hz = 0.05;
        let step_ppm = step_hz / mhz;
        let ppm: Vec<_> = (-1200..=1200).map(|k| 2.0 + k as f64 * step_ppm).collect();
        let center = 1200usize;
        let half_offset = (0.8 / step_hz).round() as usize; // exactly FWHM / 2 = 0.8 Hz

        let lorentz = simulate(&single, &ppm, mhz).unwrap();
        let voigt0 = simulate_voigt(&single, &ppm, mhz, 0.0).unwrap();
        assert_eq!(lorentz, voigt0);

        for eta in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let y = simulate_voigt(&single, &ppm, mhz, eta).unwrap();
            let area: f64 = y.iter().sum::<f64>() * step_hz;
            // Lorentzian truncated at ±32 linewidths omits ~1% of far-wing area; Gaussian is exact.
            assert!(
                (area - 1.0).abs() < 0.015,
                "eta={eta}: expected unit area, got {area}"
            );
            let apex = y[center];
            let left_half = y[center - half_offset];
            let right_half = y[center + half_offset];
            assert!(
                (left_half / apex - 0.5).abs() < 1e-12 && (right_half / apex - 0.5).abs() < 1e-12,
                "eta={eta}: FWHM shifted (half/apex = {}, {})",
                left_half / apex,
                right_half / apex
            );
        }
        let gauss = simulate_voigt(&single, &ppm, mhz, 1.0).unwrap();
        let expected_ratio = (std::f64::consts::PI * std::f64::consts::LN_2).sqrt();
        assert!((gauss[center] / lorentz[center] - expected_ratio).abs() < 1e-12);

        for bad in [f64::NAN, f64::INFINITY, -0.01, 1.01] {
            assert!(simulate_voigt(&single, &ppm, mhz, bad).is_err());
        }
    }

    #[test]
    fn pseudo_voigt_recovers_gaussian_fraction_and_stays_zero_on_lorentzian() {
        let mut truth = pair((1.2, 3), (3.6, 1), 7.2);
        truth.linewidth_hz = 1.4;
        let mut prior = truth.clone();
        prior.spins[0].ppm = 1.25;
        prior.spins[1].ppm = 3.55;
        prior.couplings[0].hz = 6.5;
        prior.linewidth_hz = 1.0;

        let ppm: Vec<_> = (0..=16_000).map(|i| 4.5 - i as f64 * 0.00025).collect();

        // Pure Lorentzian trace must remain at gaussian_fraction == 0.0.
        let y_lor = simulate(&truth, &ppm, 400.).unwrap();
        let fit_lor = fit(&prior, &ppm, &y_lor, 400.).unwrap();
        assert_eq!(fit_lor.gaussian_fraction, 0.0);
        assert!(
            !fit_lor.warnings.iter().any(|w| w.contains("Pseudo-Voigt")),
            "{:?}",
            fit_lor.warnings
        );
        assert!(
            fit_lor.relative_error < 0.01,
            "expected <1% error, got {}",
            fit_lor.relative_error
        );

        // Pseudo-Voigt trace with η = 0.65 recovers η, FWHM, and peak top accurately.
        let y_voigt = simulate_voigt(&truth, &ppm, 400., 0.65).unwrap();
        let fit_voigt = fit(&prior, &ppm, &y_voigt, 400.).unwrap();
        assert!(
            (fit_voigt.gaussian_fraction - 0.65).abs() < 0.03,
            "expected eta ~0.65, got {}",
            fit_voigt.gaussian_fraction
        );
        assert!(
            fit_voigt
                .warnings
                .iter()
                .any(|w| w.contains("Pseudo-Voigt")),
            "expected Pseudo-Voigt warning: {:?}",
            fit_voigt.warnings
        );
        assert!(
            (fit_voigt.system.linewidth_hz - 1.4).abs() < 0.04,
            "expected FWHM ~1.4, got {}",
            fit_voigt.system.linewidth_hz
        );
        assert!(
            fit_voigt.relative_error < 0.01,
            "expected <1% error, got {}",
            fit_voigt.relative_error
        );
        let apex = y_voigt
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0;
        let top_ratio = fit_voigt.simulated[apex] / y_voigt[apex];
        assert!(
            (top_ratio - 1.0).abs() < 0.02,
            "expected peak-top ratio ~1.0, got {top_ratio}"
        );
        // Round-trip preserves gaussian_fraction; legacy JSON without the field defaults to 0.
        let mut value = serde_json::to_value(&fit_voigt).unwrap();
        let restored: Fit = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(restored.gaussian_fraction, fit_voigt.gaussian_fraction);
        value.as_object_mut().unwrap().remove("gaussian_fraction");
        let legacy: Fit = serde_json::from_value(value).unwrap();
        assert_eq!(legacy.gaussian_fraction, 0.0);
    }

    #[test]
    fn broad_isolated_singlet_exceeds_three_times_cap_and_reproduces_peak_top() {
        // A 5x broader bridging hydride (3.5 Hz vs 0.7 Hz ligand singlets)
        // must not clamp at 3x (2.1 Hz) and must reproduce its apex height.
        let site = |ppm, count, sigma_ppm| Spin {
            ppm,
            count,
            sigma_ppm,
            pinned: false,
            copies: 1,
        };
        let prior = System {
            spins: vec![site(1.5, 15, 0.3), site(3.9, 2, 0.3), site(-11.0, 1, 3.2)],
            couplings: vec![],
            linewidth_hz: 1.,
        };
        let ppm: Vec<_> = (0..=48_000).map(|i| -18. + i as f64 * 5e-4).collect();
        let line = |ppm_at, count, linewidth_hz| System {
            spins: vec![site(ppm_at, count, 0.3)],
            couplings: vec![],
            linewidth_hz,
        };
        let mut measured = vec![0.; ppm.len()];
        for part in [line(1.52, 15, 0.7), line(3.91, 2, 0.7), line(-12.4, 1, 3.5)] {
            for (y, x) in measured
                .iter_mut()
                .zip(simulate(&part, &ppm, 400.).unwrap())
            {
                *y += x;
            }
        }
        let result =
            refine_assignment_with_cancel(&prior, &prior, &ppm, &measured, 400., || false).unwrap();
        let widths = result.group_widths.as_ref().unwrap();
        assert!((result.system.spins[2].ppm + 12.4).abs() < 2e-3);
        assert!(
            (result.width_hz(2) - 3.5).abs() < 0.3,
            "expected hydride FWHM ~3.5 Hz, got {:?}",
            widths
        );
        assert!(
            !widths.limited[2],
            "5x broad isolated singlet should not hit width cap: {:?}",
            widths
        );
        let r = result.site_windows[2].clone();
        let apex = r
            .max_by(|&a, &b| measured[a].total_cmp(&measured[b]))
            .unwrap();
        let top_ratio = result.simulated[apex] / measured[apex];
        assert!(
            (top_ratio - 1.0).abs() < 0.08,
            "expected hydride peak-top ratio ~1.0, got {top_ratio}"
        );
    }

    #[test]
    fn similar_score_ambiguity_warning_persists_under_pseudo_voigt() {
        // Two degenerate 3H singlets with identical priors and a swapped user
        // start must still trigger the similar-score warning at η >= 0.4.
        let site = |ppm| Spin {
            ppm,
            count: 3,
            sigma_ppm: 0.3,
            pinned: false,
            copies: 1,
        };
        let truth = System {
            spins: vec![site(2.2), site(2.4)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        let prior = System {
            spins: vec![site(2.3), site(2.3)],
            couplings: vec![],
            linewidth_hz: 1.0,
        };
        let swapped = System {
            spins: vec![site(2.4), site(2.2)],
            couplings: vec![],
            linewidth_hz: 1.0,
        };
        let ppm: Vec<_> = (0..=8_000).map(|i| 1.5 + i as f64 * 0.0002).collect();
        for eta in [0.4, 0.65, 1.0] {
            let y = simulate_voigt(&truth, &ppm, 400., eta).unwrap();
            let res = fit_from_with_cancel(&prior, &swapped, &ppm, &y, 400., || false).unwrap();
            assert!(
                (res.gaussian_fraction - eta).abs() < 0.06,
                "eta={eta}: got {}",
                res.gaussian_fraction
            );
            assert!(
                res.warnings.iter().any(|w| w.contains("similar score")),
                "eta={eta}: missing similar-score warning: {:?}",
                res.warnings
            );
        }
    }

    #[test]
    fn pseudo_voigt_gates_reject_tiny_mix_small_gain_and_single_half_artifacts() {
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.1,
            pinned: true,
            copies: 1,
        };
        let truth = System {
            spins: vec![site(2.0, 1)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        let ppm: Vec<_> = (0..=4_000).map(|i| 1.5 + i as f64 * 0.00025).collect();

        // 1. Below the 0.05 η floor: tiny 3% Gaussian mix stays pure Lorentzian.
        let y_tiny = simulate_voigt(&truth, &ppm, 400., 0.03).unwrap();
        let fit_tiny = fit(&truth, &ppm, &y_tiny, 400.).unwrap();
        assert_eq!(fit_tiny.gaussian_fraction, 0.0);

        // 2. Above the 0.05 η floor (η = 0.25) but dwarfed by an unassigned
        //    background peak so the robust score improvement is < 5e-4: must stay 0.
        let mut y_small_gain = simulate_voigt(&truth, &ppm, 400., 0.25).unwrap();
        let bg = System {
            spins: vec![site(2.35, 12)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        for (y, b) in y_small_gain
            .iter_mut()
            .zip(simulate(&bg, &ppm, 400.).unwrap())
        {
            *y += b;
        }
        let fit_small = fit(&truth, &ppm, &y_small_gain, 400.).unwrap();
        assert_eq!(
            fit_small.gaussian_fraction, 0.0,
            "sub-threshold score gain should stay Lorentzian"
        );

        // 3. Interleaved-halves gate: a 5H pure-Lorentzian anchor locks width
        //    and scale, while a second peak has Gaussian-like even samples and
        //    pure-Lorentzian odd samples. Even samples pull toward η > 0 (total
        //    score drops > 5e-4), while odd samples worsen -> must stay 0.
        let half_sys = System {
            spins: vec![site(1.8, 3), site(2.2, 5)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        let anchor_only = System {
            spins: vec![site(2.2, 5)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        let probe_only = System {
            spins: vec![site(1.8, 3)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        let y_anchor = simulate(&anchor_only, &ppm, 400.).unwrap();
        let y_probe_lor = simulate(&probe_only, &ppm, 400.).unwrap();
        let y_probe_gau = simulate_voigt(&probe_only, &ppm, 400., 1.0).unwrap();
        for parity in [0usize, 1] {
            let y_mixed_halves: Vec<_> = (0..ppm.len())
                .map(|i| {
                    y_anchor[i]
                        + if i % 2 == parity {
                            y_probe_gau[i]
                        } else {
                            y_probe_lor[i]
                        }
                })
                .collect();
            let fit_half = fit(&half_sys, &ppm, &y_mixed_halves, 400.).unwrap();
            assert_eq!(
                fit_half.gaussian_fraction, 0.0,
                "single-half Voigt artifact (parity {parity}) must be rejected by interleaved-halves check"
            );
        }
    }

    #[test]
    fn isolated_width_cap_guards_area_deficit_coupling_crowding_and_upper_limit() {
        let site = |ppm, count, sigma_ppm| Spin {
            ppm,
            count,
            sigma_ppm,
            pinned: true,
            copies: 1,
        };
        let line = |ppm_at, count, linewidth_hz| System {
            spins: vec![site(ppm_at, count, 0.3)],
            couplings: vec![],
            linewidth_hz,
        };
        let ppm: Vec<_> = (0..=48_000).map(|i| -16. + i as f64 * 5e-4).collect();

        // 1. Area-deficit isolated singlet (60% of expected area, 4.0 Hz true
        //    width > 2.7x base): passes the empirical FWHM gate, so only the
        //    >= 80% area gate keeps it capped at 3x with limited[2] == true.
        let mut y_def = vec![0.; ppm.len()];
        for (part, mult) in [
            (line(1.5, 15, 1.0), 1.0),
            (line(3.9, 2, 1.0), 1.0),
            (line(-10.0, 1, 4.0), 0.60),
        ] {
            for (y, x) in y_def.iter_mut().zip(simulate(&part, &ppm, 400.).unwrap()) {
                *y += mult * x;
            }
        }
        let sys_def = System {
            spins: vec![site(1.5, 15, 0.3), site(3.9, 2, 0.3), site(-10.0, 1, 0.3)],
            couplings: vec![],
            linewidth_hz: 1.0,
        };
        let fit_def =
            refine_assignment_with_cancel(&sys_def, &sys_def, &ppm, &y_def, 400., || false)
                .unwrap();
        let gw_def = fit_def.group_widths.as_ref().unwrap();
        assert!(
            fit_def.width_hz(2) <= 3.1 * fit_def.system.linewidth_hz,
            "deficit singlet exceeded 3x cap: {gw_def:?}"
        );
        assert!(
            gw_def.limited[2],
            "deficit singlet must be flagged limited: {gw_def:?}"
        );

        // 2. Coupled isolated doublet (5x broad = 3.5 Hz vs 0.7 Hz singlet):
        //    coupled sites must keep the 3x ceiling and flag limited.
        let mut y_cpl = vec![0.; ppm.len()];
        let dbl = System {
            spins: vec![site(3.5, 1, 0.3), site(5.5, 1, 0.3)],
            couplings: vec![Coupling {
                a: 0,
                b: 1,
                hz: 7.0,
                sigma_hz: 0.0,
            }],
            linewidth_hz: 3.5,
        };
        for part in [line(1.5, 15, 0.7), dbl] {
            for (y, x) in y_cpl.iter_mut().zip(simulate(&part, &ppm, 400.).unwrap()) {
                *y += x;
            }
        }
        let sys_cpl = System {
            spins: vec![site(1.5, 15, 0.3), site(3.5, 1, 0.3), site(5.5, 1, 0.3)],
            couplings: vec![Coupling {
                a: 1,
                b: 2,
                hz: 7.0,
                sigma_hz: 0.0,
            }],
            linewidth_hz: 1.0,
        };
        let fit_cpl =
            refine_assignment_with_cancel(&sys_cpl, &sys_cpl, &ppm, &y_cpl, 400., || false)
                .unwrap();
        let gw_cpl = fit_cpl.group_widths.as_ref().unwrap();
        assert!(
            fit_cpl.width_hz(1) <= 3.05 * fit_cpl.system.linewidth_hz,
            "coupled site exceeded 3x cap: {gw_cpl:?}"
        );
        assert!(gw_cpl.limited[1] && gw_cpl.limited[2], "{gw_cpl:?}");

        // 3. Crowded uncoupled site (32 Hz from a sharp singlet, < 60 Hz apart):
        //    identical broad profile to an isolated site that expands past 3x,
        //    yet !isolated keeps the crowded site capped at 3x with limited == true.
        let mut y_crowd = vec![0.; ppm.len()];
        for (p, mult, lw) in [(1.5, 15.0, 0.7), (3.9, 2.0, 0.7), (3.98, 45.0, 16.0)] {
            for (y, x) in y_crowd
                .iter_mut()
                .zip(simulate(&line(p, 1, lw), &ppm, 400.).unwrap())
            {
                *y += mult * x;
            }
        }
        let sys_crowd = System {
            spins: vec![site(1.5, 15, 0.3), site(3.9, 2, 0.3), site(3.98, 5, 0.3)],
            couplings: vec![],
            linewidth_hz: 1.0,
        };
        let fit_crowd =
            refine_assignment_with_cancel(&sys_crowd, &sys_crowd, &ppm, &y_crowd, 400., || false)
                .unwrap();
        let gw_crowd = fit_crowd.group_widths.as_ref().unwrap();
        assert!(
            fit_crowd.width_hz(2) <= 3.05 * fit_crowd.system.linewidth_hz,
            "crowded site exceeded 3x cap: {gw_crowd:?}"
        );
        assert!(gw_crowd.limited[2], "{gw_crowd:?}");

        // 4. Genuine 10x broad full-area isolated singlet (7.0 Hz vs 0.7 Hz):
        //    exceeds 3x but stops at the 8x upper ceiling and sets limited[2] == true.
        let mut y_10x = vec![0.; ppm.len()];
        for part in [line(1.5, 15, 0.7), line(3.9, 2, 0.7), line(-10.0, 1, 7.0)] {
            for (y, x) in y_10x.iter_mut().zip(simulate(&part, &ppm, 400.).unwrap()) {
                *y += x;
            }
        }
        let fit_10x =
            refine_assignment_with_cancel(&sys_def, &sys_def, &ppm, &y_10x, 400., || false)
                .unwrap();
        let gw_10x = fit_10x.group_widths.as_ref().unwrap();
        assert!(
            fit_10x.width_hz(2) > 4.5 && fit_10x.width_hz(2) <= 8.05 * fit_10x.system.linewidth_hz,
            "expected 8x ceiling near 5.6 Hz, got {gw_10x:?}"
        );
        assert!(
            gw_10x.limited[2],
            "10x broad isolated singlet must flag limited at the 8x cap: {gw_10x:?}"
        );
    }

    #[test]
    fn rejected_group_widths_restores_common_gaussian_fraction() {
        // Two close-width singlets where one is pure Voigt and one has a slight
        // width difference (< 12% ratio -> group_widths searches, re-checks η,
        // and then rejects on wide <= 1.12 * narrow). Common η must be restored
        // to match refit_common_width exactly.
        let site = |ppm, count| Spin {
            ppm,
            count,
            sigma_ppm: 0.2,
            pinned: true,
            copies: 1,
        };
        let sys = System {
            spins: vec![site(1.5, 3), site(3.5, 3)],
            couplings: vec![],
            linewidth_hz: 1.0,
        };
        let ppm: Vec<_> = (0..=12_000).map(|i| 0.8 + i as f64 * 0.0003).collect();
        let s0 = System {
            spins: vec![site(1.5, 3)],
            couplings: vec![],
            linewidth_hz: 1.18,
        };
        let s1 = System {
            spins: vec![site(3.5, 3)],
            couplings: vec![],
            linewidth_hz: 1.24,
        };
        let mut y = simulate_voigt(&s0, &ppm, 400., 0.65).unwrap();
        for (v, x) in y
            .iter_mut()
            .zip(simulate_voigt(&s1, &ppm, 400., 0.65).unwrap())
        {
            *v += x;
        }
        // Add a modest unassigned peak so shared_error >= 0.025 (entering group_widths).
        let extra = System {
            spins: vec![site(2.6, 1)],
            couplings: vec![],
            linewidth_hz: 1.2,
        };
        for (v, x) in y.iter_mut().zip(simulate(&extra, &ppm, 400.).unwrap()) {
            *v += 0.25 * x;
        }
        let fit_res = refine_assignment_with_cancel(&sys, &sys, &ppm, &y, 400., || false).unwrap();
        let common = fit_res
            .refit_common_width(&sys, &ppm, &y, 400., || false)
            .unwrap();
        assert!(fit_res.group_widths.is_none(), "{:?}", fit_res.group_widths);
        assert!(
            fit_res.gaussian_fraction > 0.45,
            "expected preserved Voigt fraction, got {}",
            fit_res.gaussian_fraction
        );
        assert!((fit_res.gaussian_fraction - common.gaussian_fraction).abs() < 1e-9);
        assert!((fit_res.relative_error - common.relative_error).abs() < 1e-9);
    }
}
