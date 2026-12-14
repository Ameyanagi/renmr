//! Full-trace fit of a single small coupled system, with nested comparisons
//! against the same system missing one or all passive splittings.
use super::{Grid, Line, PassiveGroup, System, lines};
use crate::{Result, spin::solve_damped};
mod seeds;

/// Evidence for at least one passive splitting in the observed channel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Evidence {
    /// Measured splitting and informative local curvature under this model.
    Resolved,
    /// No supported splitting, inadequate resolution, competing fits or mismatch.
    Unresolved,
    /// No credible positive signal beyond an affine baseline.
    NoSignal,
}

#[derive(Debug, Clone)]
pub struct Fit {
    pub evidence: Evidence,
    /// The window excludes significant modeled intensity or the signal does
    /// not explain enough measured power. Only the residual is diagnostic.
    pub poor_window: bool,
    pub system: System,
    /// Input group and link order. Omitted groups have zero couplings.
    /// Relative signs are assumptions supplied by the caller.
    pub passive: Vec<PassiveGroup>,
    /// Approximate local standard errors of |J| in Hz, indexed by group and link.
    /// None for omitted or unresolved links. Conditional on the model, assumed
    /// relative signs and processing. Excludes assignment and calibration errors.
    pub passive_sd_hz: Vec<Vec<Option<f64>>>,
    pub lines: Vec<Line>,
    pub scale: f64,
    pub baseline: Vec<f64>,
    /// Scaled absorption spectrum plus the fitted affine baseline.
    pub simulated: Vec<f64>,
    pub residual: Vec<f64>,
    /// Residual L2 norm relative to the measured trace after affine detrending.
    pub relative_error: f64,
    /// First-difference MAD estimate under independent Gaussian noise.
    pub noise_sd: f64,
    pub warnings: Vec<String>,
}

#[derive(Clone)]
struct Model {
    active: System,
    passive: Vec<PassiveGroup>,
}

impl Model {
    fn shared_abx(&self) -> bool {
        self.active.spins.len() == 2
            && self.active.spins.iter().all(|s| s.count == 1)
            && self.active.couplings.len() == 1
            && self.passive.len() == 1
            && self.passive[0].count == 1
            && self.passive[0].couplings.len() == 2
    }

    // The two conditional AB spectra are invariant under independent swaps
    // of their active labels. Even a perfect fit with full local rank can
    // have a second, exactly equivalent pair of |J| values within bounds.
    fn abx_aliases(&self, vars: &[Parameter], mhz: f64) -> Vec<[f64; 2]> {
        if !self.shared_abx() {
            return vec![];
        }
        let edges = &self.passive[0].couplings;
        let conditional = |i: usize, m: f64| {
            let (site, j) = edges[i];
            self.active.spins[site].ppm * mhz + m * j
        };
        let mut aliases = vec![];
        for (a, b) in [(0, 1), (1, 0), (1, 1)] {
            let mut js = [0.; 2];
            let mut allowed = true;
            for (i, &(site, _)) in edges.iter().enumerate() {
                let plus = conditional(a ^ i, 0.5);
                let minus = conditional(b ^ i, -0.5);
                let center = plus.midpoint(minus);
                js[i] = plus - minus;
                allowed &= match vars
                    .iter()
                    .find(|p| matches!(p.key, Key::Shift(s) if s == site))
                {
                    Some(p) => (p.low..=p.high).contains(&center),
                    None => (center - self.active.spins[site].ppm * mhz).abs() < 1e-8,
                };
            }
            allowed &= vars.iter().all(|p| match p.key {
                Key::Passive(_, i) => (p.low..=p.high).contains(&js[i].abs()),
                _ => true,
            });
            // Inverting both passive signs is always immaterial.
            if allowed && js[0] * js[1] * edges[0].1 * edges[1].1 >= 0. {
                aliases.push(js.map(f64::abs));
            }
        }
        aliases
    }
}

#[derive(Clone, Copy)]
enum Key {
    Shift(usize),
    J(usize),
    Passive(usize, usize),
    Width,
}

#[derive(Clone, Copy)]
struct Parameter {
    key: Key,
    low: f64,
    high: f64,
}

impl Parameter {
    // All optimization coordinates, including chemical shifts, are in Hz.
    fn get(self, m: &Model, mhz: f64) -> f64 {
        match self.key {
            Key::Shift(i) => m.active.spins[i].ppm * mhz,
            Key::J(i) => m.active.couplings[i].hz,
            Key::Passive(g, j) => m.passive[g].couplings[j].1.abs(),
            Key::Width => m.active.linewidth_hz,
        }
    }
    fn set(self, m: &mut Model, mhz: f64, v: f64) {
        let v = v.clamp(self.low, self.high);
        match self.key {
            Key::Shift(i) => m.active.spins[i].ppm = v / mhz,
            Key::J(i) => m.active.couplings[i].hz = v,
            Key::Passive(g, j) => {
                let j = &mut m.passive[g].couplings[j].1;
                *j = v.copysign(*j);
            }
            Key::Width => m.active.linewidth_hz = v,
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

struct Trace {
    grid: Grid,
    mhz: f64,
    axis: Vec<f64>,
    variance: f64,
    y: Vec<f64>,
    power: f64,
    noise: f64,
    peaks: Vec<(f64, f64)>,
    width: f64,
}

struct Trial {
    model: Model,
    residual: Vec<f64>,
    scale: f64,
    error: f64,
}

impl Trace {
    fn new(ppm: &[f64], data: &[f64], mhz: f64) -> Result<Self> {
        let grid = Grid::new(ppm, mhz)?;
        let n = ppm.len();
        if n < 32 || data.len() != n || data.iter().any(|v| !v.is_finite()) {
            return Err("Expected at least 32 matching, finite spectral samples".into());
        }
        let axis: Vec<_> = (0..n).map(|i| i as f64 / (n - 1) as f64 - 0.5).collect();
        let variance = dot(&axis, &axis);
        let mean = data.iter().sum::<f64>() / n as f64;
        let slope = dot(&axis, data) / variance;
        let y: Vec<_> = data
            .iter()
            .zip(&axis)
            .map(|(v, t)| v - mean - slope * t)
            .collect();
        let power = dot(&y, &y);
        let mut d: Vec<_> = y.windows(2).map(|p| (p[1] - p[0]).abs()).collect();
        let noise =
            *d.select_nth_unstable_by((n - 1) / 2, f64::total_cmp).1 / (0.67448975 * 2_f64.sqrt());
        let floor = (5. * noise)
            .max(0.005 * y.iter().copied().fold(0., f64::max))
            .max(1e-12 * data.iter().map(|v| v.abs()).fold(0., f64::max));
        let mut peaks: Vec<_> = (1..n - 1)
            .filter(|&i| y[i] > floor && y[i] > y[i - 1] && y[i] >= y[i + 1])
            .collect();
        peaks.sort_unstable_by(|&a, &b| y[b].total_cmp(&y[a]));
        peaks.truncate(24);
        let mut widths = vec![];
        for &i in peaks.iter().take(5) {
            let left = y[..i].iter().rev().take_while(|&&v| v > 0.5 * y[i]).count();
            let right = y[i + 1..].iter().take_while(|&&v| v > 0.5 * y[i]).count();
            widths.push((left + right + 1) as f64 * grid.hz);
        }
        widths.sort_unstable_by(f64::total_cmp);
        let width = widths.get(widths.len() / 2).copied().unwrap_or(grid.hz);
        let peaks = peaks
            .into_iter()
            .map(|i| {
                let offset = 0.5 * (y[i - 1] - y[i + 1]) / (y[i - 1] - 2. * y[i] + y[i + 1]);
                ((ppm[i] + grid.step * offset) * mhz, y[i])
            })
            .collect();
        Ok(Self {
            grid,
            mhz,
            axis,
            variance,
            y,
            power,
            noise,
            peaks,
            width,
        })
    }

    fn evaluate(&self, model: Model) -> Result<Trial> {
        let transitions = lines(&model.active, &model.passive, self.mhz)?;
        let mut shape = vec![0.; self.y.len()];
        self.grid
            .render(&transitions, model.active.linewidth_hz, &mut shape);
        // Variable projection of an affine baseline and nonnegative area.
        let mean = shape.iter().sum::<f64>() / shape.len() as f64;
        let slope = dot(&self.axis, &shape) / self.variance;
        for (v, x) in shape.iter_mut().zip(&self.axis) {
            *v -= mean + slope * x;
        }
        let norm = dot(&shape, &shape);
        let scale = if norm > 0. {
            (dot(&shape, &self.y) / norm).max(0.)
        } else {
            0.
        };
        for (v, y) in shape.iter_mut().zip(&self.y) {
            *v = y - scale * *v;
        }
        let error = dot(&shape, &shape);
        Ok(Trial {
            model,
            residual: shape,
            scale,
            error,
        })
    }

    // Derivatives of the profiled residual include the induced change of
    // scale and background. Use one-sided differences at the search edges.
    fn derivatives(&self, trial: &Trial, coords: &[Parameter]) -> Result<Vec<Vec<f64>>> {
        let mut columns = Vec::with_capacity(coords.len());
        for &p in coords {
            let x = p.get(&trial.model, self.mhz);
            let step = (0.002 * trial.model.active.linewidth_hz).min(0.5 * (p.high - p.low));
            let step = if x + step > p.high { -step } else { step };
            let mut m = trial.model.clone();
            p.set(&mut m, self.mhz, x + step);
            let mut col = self.evaluate(m)?.residual;
            for (v, r) in col.iter_mut().zip(&trial.residual) {
                *v = (r - *v) / step;
            }
            columns.push(col);
        }
        Ok(columns)
    }

    fn polish(&self, mut trial: Trial, coords: &[Parameter]) -> Result<Trial> {
        let n = coords.len();
        let mut damping = 0.005;
        for _ in 0..20 {
            if trial.error <= 1e-18 * self.power || trial.scale == 0. {
                break;
            }
            let columns = self.derivatives(&trial, coords)?;
            let mut a = vec![vec![0.; n]; n];
            let mut b = vec![0.; n];
            for i in 0..n {
                b[i] = dot(&columns[i], &trial.residual);
                for j in 0..=i {
                    let v = dot(&columns[i], &columns[j]);
                    a[i][j] = v;
                    a[j][i] = v;
                }
                a[i][i] = if a[i][i] > 0. {
                    a[i][i] * (1. + damping)
                } else {
                    1.
                };
            }
            solve_damped(&mut a, &mut b);
            let mut accepted = false;
            for factor in [1., 0.5, 0.25, 0.125] {
                let mut m = trial.model.clone();
                for (p, dx) in coords.iter().zip(&b) {
                    let x = p.get(&m, self.mhz);
                    p.set(&mut m, self.mhz, x + factor * dx);
                }
                let next = self.evaluate(m)?;
                if next.error < trial.error * (1. - 1e-9) {
                    trial = next;
                    damping = (damping * 0.5).max(1e-5);
                    accepted = true;
                    break;
                }
            }
            if !accepted {
                if damping > 0.1 {
                    break;
                }
                damping *= 10.;
            }
        }
        Ok(trial)
    }
}

struct Solution {
    mask: usize,
    coordinates: Vec<Parameter>,
    best: Trial,
    alternatives: Vec<Trial>,
}

/// Fit one uniformly sampled, positive absorption spectrum in a window
/// containing the complete pattern. Supply MHz for the observed isotope.
/// Up to three active sites (six nuclei when coupled), two passive groups,
/// four passive links and 32 joint projections bound repeated diagonalizations.
/// These fitting limits do not restrict the standalone forward calculation.
///
/// An unpinned active shift or signed active J can vary within four supplied
/// standard deviations. Zero fixes that coordinate. Passive magnitudes can
/// vary within four times the common positive `passive_sigma_hz`. The input
/// relative signs are held fixed, using the sign bit for zero starts.
/// These are search bounds. No prior precision enters the error estimates.
///
/// Fit the complete trace with the high-field model in [super], one common
/// Lorentzian FWHM, positive scale and affine baseline. Isolated binomial
/// patterns and pairs of interleaved AB quartets provide data-driven starts.
/// The search is finite. It works best for resolved multiplets and may miss
/// a solution when lines overlap, phases are poor or the model is incomplete.
///
/// The following evidence gates are practical heuristics, not significance
/// tests. At least one maximum above 5 noise SD is required. Each retained
/// group must earn a decrease in residual sum of squares of (8σ)² over its
/// omission to discourage chance matches across many starts. Here σ is the
/// larger of estimated noise and the best residual RMS. A competing solution
/// within (4σ)² differing by over a linewidth makes the assignment uncertain.
/// A resolved |J| must span one FWHM, two samples and three local errors.
/// Each local error uses the residual derivative orthogonal to other fitted
/// directions, with an allowance for correlated residuals within half a
/// linewidth. These estimates cannot establish coupling signs.
pub fn fit(
    active: &System,
    passive: &[PassiveGroup],
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    passive_sigma_hz: f64,
) -> Result<Fit> {
    if passive.is_empty()
        || passive.len() > 2
        || passive.iter().any(|g| g.couplings.is_empty())
        || passive.iter().map(|g| g.couplings.len()).sum::<usize>() > 4
        || !(passive_sigma_hz > 0. && passive_sigma_hz.is_finite())
    {
        return Err("Expected one or two passive groups, at most four links and a positive finite passive J uncertainty".into());
    }
    super::validate(active, mhz)?;
    if active.spins.len() > 3
        || !active.couplings.is_empty() && active.spins.iter().map(|s| s.count).sum::<usize>() > 6
        || passive.iter().any(|g| !(1..=31).contains(&g.count))
        || passive.iter().map(|g| g.count + 1).product::<usize>() > 32
    {
        return Err(
            "Fit supports three active sites, up to six coupled nuclei and 32 passive projections"
                .into(),
        );
    }
    lines(active, passive, mhz)?;
    let trace = Trace::new(ppm, measured, mhz)?;
    let initial = Model {
        active: active.clone(),
        passive: passive.to_vec(),
    };
    let mut errors: Vec<_> = passive
        .iter()
        .map(|g| vec![None; g.couplings.len()])
        .collect();
    let mut coordinates = vec![];
    for (i, s) in active.spins.iter().enumerate() {
        if !s.pinned && s.sigma_ppm > 0. {
            coordinates.push(Parameter {
                key: Key::Shift(i),
                low: (s.ppm - 4. * s.sigma_ppm) * mhz,
                high: (s.ppm + 4. * s.sigma_ppm) * mhz,
            });
        }
    }
    for (i, j) in active.couplings.iter().enumerate() {
        if j.sigma_hz > 0. {
            coordinates.push(Parameter {
                key: Key::J(i),
                low: j.hz - 4. * j.sigma_hz,
                high: j.hz + 4. * j.sigma_hz,
            });
        }
    }
    coordinates.push(Parameter {
        key: Key::Width,
        low: (0.1 * active.linewidth_hz).max(0.5 * trace.grid.hz),
        high: (10. * active.linewidth_hz).max(3. * trace.grid.hz),
    });
    let mut solutions = Vec::new();
    if !trace.peaks.is_empty() {
        for mask in 0..1 << passive.len() {
            let mut m = initial.clone();
            let mut vars = coordinates.clone();
            for (g, group) in m.passive.iter_mut().enumerate() {
                for (j, (_, hz)) in group.couplings.iter_mut().enumerate() {
                    if mask & (1 << g) == 0 {
                        *hz = 0.;
                        continue;
                    }
                    vars.push(Parameter {
                        key: Key::Passive(g, j),
                        low: (hz.abs() - 4. * passive_sigma_hz).max(0.),
                        high: hz.abs() + 4. * passive_sigma_hz,
                    });
                }
            }
            let starts = seeds::propose(&trace, &m, &vars)?;
            let mut trials = vec![];
            for start in starts {
                trials.push(trace.evaluate(start)?);
                // Limit retained full-length residuals even for large sweeps.
                trials.sort_by(|a, b| a.error.total_cmp(&b.error));
                trials.truncate(6);
            }
            let mut polished = vec![];
            for trial in trials {
                polished.push(trace.polish(trial, &vars)?);
            }
            polished.sort_by(|a, b| a.error.total_cmp(&b.error));
            solutions.push(Solution {
                mask,
                coordinates: vars,
                best: polished.remove(0),
                alternatives: polished,
            });
        }
    }
    let n = measured.len();
    let min_error = solutions
        .iter()
        .map(|s| s.best.error)
        .fold(trace.power, f64::min);
    // Noise and unexplained model error both limit claims of resolution.
    let sigma = trace.noise.max((min_error / n as f64).sqrt());
    let penalty = (8. * sigma).powi(2).max(1e-12 * trace.power);
    if trace.power - min_error <= penalty {
        let mut passive = initial.passive;
        for g in &mut passive {
            for edge in &mut g.couplings {
                edge.1 = 0.;
            }
        }
        let baseline: Vec<_> = measured.iter().zip(&trace.y).map(|(v, y)| v - y).collect();
        return Ok(Fit {
            evidence: Evidence::NoSignal,
            poor_window: false,
            system: initial.active,
            passive,
            passive_sd_hz: errors,
            lines: vec![],
            scale: 0.,
            simulated: baseline.clone(),
            baseline,
            residual: trace.y,
            relative_error: if trace.power > 0. { 1. } else { 0. },
            noise_sd: trace.noise,
            warnings: vec!["No supported positive pattern. Check the spectrum, reference and parameter bounds.".into()],
        });
    }
    let score = |s: &Solution| s.best.error + penalty * s.mask.count_ones() as f64;
    solutions.sort_by(|a, b| score(a).total_cmp(&score(b)));
    let winner = solutions.remove(0);
    let best = winner.best;
    let mut warnings = vec![];
    let mut resolved = winner.mask != 0;
    // Two equally populated groups acting on the same single site
    // can exchange |J| without changing any transition. A finite search
    // or a linewidth cutoff on nearby minima can miss this exact alias.
    let interchangeable = passive.len() == 2
        && passive
            .iter()
            .zip(best.model.passive.iter().rev())
            .all(|(a, b)| {
                let ([(i, start)], [(j, value)]) = (a.couplings.as_slice(), b.couplings.as_slice())
                else {
                    return false;
                };
                a.count == b.count
                    && i == j
                    && (*value == 0. || (value.abs() - start.abs()).abs() <= 4. * passive_sigma_hz)
            });
    if !resolved {
        warnings.push("No passive splitting supported over the decoupled model.".into());
    } else if interchangeable {
        resolved = false;
        warnings.push("The two passive groups can exchange splitting magnitudes without changing the spectrum. Group assignments are unresolved.".into());
    } else {
        warnings.push(
            "Passive J signs are assumed. Interpret supported splitting magnitudes only.".into(),
        );
        for g in 0..passive.len() {
            if winner.mask & (1 << g) == 0 {
                warnings.push(format!(
                    "No independent support for group {}. Its couplings are shown as zero.",
                    g + 1
                ));
            }
        }
        let jac = trace.derivatives(&best, &winner.coordinates)?;
        let aliases = best.model.abx_aliases(&winner.coordinates, mhz);
        for (i, p) in winner.coordinates.iter().enumerate() {
            let Key::Passive(g, j) = p.key else { continue };
            let value = p.get(&best.model, mhz);
            // Remove all other fitted directions by orthogonal projection.
            // The norm left is the information for this magnitude alone.
            let mut basis: Vec<Vec<f64>> = vec![];
            for (k, col) in jac.iter().enumerate() {
                if k == i {
                    continue;
                }
                let mut v = col.clone();
                for u in &basis {
                    let a = dot(&v, u);
                    for (r, w) in v.iter_mut().zip(u) {
                        *r -= a * w;
                    }
                }
                let length = dot(&v, &v).sqrt();
                if length > 1e-7 * dot(col, col).sqrt() {
                    for r in &mut v {
                        *r /= length;
                    }
                    basis.push(v);
                }
            }
            let mut v = jac[i].clone();
            for u in basis {
                let a = dot(&v, &u);
                for (r, w) in v.iter_mut().zip(u) {
                    *r -= a * w;
                }
            }
            let info = dot(&v, &v);
            // Overlapping block sums implement a Bartlett covariance estimate
            // on the local score v_i r_i. Retain the white-noise floor. This
            // prevents extensive blank baseline from hiding line-shape error.
            let block = (0.5 * best.model.active.linewidth_hz / trace.grid.hz)
                .ceil()
                .clamp(1., n as f64) as usize;
            let mut sum = 0.;
            let mut energy = 0.;
            for k in 0..n + block - 1 {
                if k < n {
                    sum += v[k] * best.residual[k];
                }
                if k >= block {
                    sum -= v[k - block] * best.residual[k - block];
                }
                energy += sum * sum;
            }
            let sd = (sigma / info.sqrt()).max((energy / block as f64).sqrt() / info);
            let ambiguous = aliases.iter().any(|a| (a[j] - value).abs() > 3. * sd)
                || winner.alternatives.iter().any(|t| {
                    t.error <= best.error + 0.25 * penalty
                        && (p.get(&t.model, mhz) - value).abs() > best.model.active.linewidth_hz
                })
                || solutions.iter().any(|s| {
                    s.mask != winner.mask
                        && s.mask.count_ones() == winner.mask.count_ones()
                        && s.best.error <= best.error + 0.25 * penalty
                });
            if ambiguous
                || !sd.is_finite()
                || value <= 3. * sd
                || value < best.model.active.linewidth_hz.max(2. * trace.grid.hz)
                || value <= p.low + sd
                || value >= p.high - sd
            {
                warnings.push(format!(
                    "Group {}, link {} has unresolved, competing or bound-limited splittings.",
                    g + 1,
                    j + 1
                ));
                resolved = false;
            } else {
                errors[g][j] = Some(sd);
            }
        }
    }
    let model = best.model;
    let sticks = lines(&model.active, &model.passive, mhz)?;
    if model.active.linewidth_hz < 1.5 * trace.grid.hz {
        warnings.push("Too few samples across a line for a reliable splitting error. Check digital resolution and FID truncation.".into());
        resolved = false;
        errors.iter_mut().for_each(|v| v.fill(None));
    }
    let outside = sticks
        .iter()
        .filter(|l| !(0.0..=(n - 1) as f64).contains(&trace.grid.index(l.ppm)))
        .map(|l| l.intensity)
        .sum::<f64>();
    // On a wide, mostly empty sweep the noise allowance can exceed the
    // measured power. Require the fit to explain at least half the detrended
    // power in the chosen window before reporting a resolved splitting.
    let poor_window = outside > 0.01 * sticks.iter().map(|l| l.intensity).sum::<f64>()
        || best.error > n as f64 * 1.5 * trace.noise.powi(2) + 0.04 * trace.power
        || best.error > 0.5 * trace.power;
    if poor_window {
        warnings.push("Incomplete or poorly matched pattern. Check phase and other components. Zoom to the entire isolated pattern with a little baseline.".into());
        resolved = false;
        errors.iter_mut().for_each(|v| v.fill(None));
    }
    let simulated: Vec<_> = measured
        .iter()
        .zip(&best.residual)
        .map(|(a, r)| a - r)
        .collect();
    let mut baseline = vec![0.; n];
    trace
        .grid
        .render(&sticks, model.active.linewidth_hz, &mut baseline);
    for (b, y) in baseline.iter_mut().zip(&simulated) {
        *b = y - best.scale * *b;
    }
    Ok(Fit {
        system: model.active,
        passive: model.passive,
        passive_sd_hz: errors,
        lines: sticks,
        poor_window,
        evidence: if resolved {
            Evidence::Resolved
        } else {
            Evidence::Unresolved
        },
        scale: best.scale,
        simulated,
        baseline,
        residual: best.residual,
        relative_error: (best.error / trace.power).sqrt(),
        noise_sd: trace.noise,
        warnings,
    })
}
