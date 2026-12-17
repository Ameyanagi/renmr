//! Targeted fitting of a mixture of reference spin systems on one 1D trace.
//! Each reference retains its full quantum multiplet pattern. A common shift
//! of all its sites translates every single-quantum transition equally.
use super::{Grid, Line, System, lines};
use crate::Result;

mod drift;

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Evidence {
    /// A positive contribution passed the noise screen. Identity is provisional.
    Detected,
    BelowThreshold,
    /// The individual scales cannot be distinguished reliably.
    Ambiguous,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Contribution {
    pub evidence: Evidence,
    /// Scaled single-component contribution on the measured grid. Withheld
    /// with the scale when the individual signal cannot be attributed.
    pub trace: Option<Vec<f64>>,
    /// A signal multiplier per reference system, not a calibrated concentration.
    /// Withheld for collinear spectra and signals below the detection threshold.
    pub scale: Option<f64>,
    /// Rigid translation, or mean site displacement after drift refinement.
    /// Fitted parameters are meaningful only for detected components.
    pub shift_ppm: f64,
    pub linewidth_hz: f64,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MixtureRefinement {
    /// Common phase in degrees in the forward model, with dispersion
    /// positive on the high-ppm side. The measured samples are unchanged.
    pub phase_deg: f64,
    /// Whole-trace relative L2 error from the rigid, absorptive model.
    pub rigid_relative_error: f64,
    /// Accepted models in library order. Site positions include translation.
    /// No individual parameters are attributed to an undetected component.
    pub systems: Vec<Option<System>>,
    /// True only if the internal shifts and couplings were allowed to move.
    pub adjusted: bool,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MixtureFit {
    /// Present only when the optional phase and drift test supports an update.
    #[serde(default)]
    pub refinement: Option<MixtureRefinement>,
    /// Ordered like the input library.
    pub components: Vec<Contribution>,
    /// Total fitted signal including the affine background.
    pub simulated: Vec<f64>,
    pub baseline: Vec<f64>,
    pub residual: Vec<f64>,
    pub noise_sd: f64,
    /// Largest positive residual above the noise and numerical floors.
    pub unexplained_ppm: Option<f64>,
    pub relative_error: f64,
    /// Reasons to inspect the fit rather than use scales uncritically.
    pub warnings: Vec<String>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

#[derive(Clone)]
struct Profile {
    lines: Vec<Line>,
    limit: f64,
    shift: f64,
    width: f64,
    initial_width: f64,
    scale: f64,
    shape: Vec<f64>,
    ambiguous: bool,
    duplicate: bool,
}

impl Profile {
    // For a given offset and width, the nonnegative scalar minimizing
    // ||target - scale * shape||² is available in closed form.
    fn update(
        &mut self,
        grid: &Grid,
        target: &[f64],
        scratch: &mut Vec<f64>,
        search: f64,
        threshold: f64,
    ) {
        let mut best = 0.;
        let mut best_scale = 0.;
        let mut best_shift = self.shift;
        let mut best_width = self.width;
        let mut translated = self.lines.clone();
        let mut trial = |shift: f64, width: f64, shape: &mut Vec<f64>, scratch: &mut Vec<f64>| {
            for (line, original) in translated.iter_mut().zip(&self.lines) {
                line.ppm = original.ppm + shift;
            }
            grid.render(&translated, width, scratch);
            let power = dot(scratch, scratch);
            if power > 0. {
                let integral = dot(target, scratch).max(0.);
                let gain = integral * integral / power;
                if gain > best {
                    best = gain;
                    best_scale = integral / power;
                    best_shift = shift;
                    best_width = width;
                    std::mem::swap(shape, scratch);
                }
            }
            (best_shift, best_width, best)
        };
        let (mut x, mut w, _) = trial(self.shift, self.width, &mut self.shape, scratch);
        if search > 0. && self.limit > 0. {
            // Correlate a sampled quantum profile without wrapping the axis.
            // Keep the previous solution too, as its shift may be between bins.
            grid.render(&self.lines, w, scratch);
            let n = target.len();
            let radius = ((search * self.limit / grid.step.abs()).ceil() as usize).min(n - 1);
            let mut max = 0.;
            let mut lag = 0.;
            for k in 0..=radius {
                let a = dot(&scratch[..n - k], &target[k..]);
                let b = dot(&scratch[k..], &target[..n - k]);
                if a.max(b) > max {
                    max = a.max(b);
                    lag = grid.step * k as f64 * if a > b { 1. } else { -1. };
                }
            }
            (x, w, _) = trial(
                lag.clamp(-self.limit, self.limit),
                w,
                &mut self.shape,
                scratch,
            );
        }
        let mut dx = grid.step.abs().max(w * grid.step.abs() / grid.hz * 0.5);
        let mut dw = 0.48_f64;
        for _ in 0..8 {
            let center = x;
            if self.limit > 0. {
                for sign in [-1., 1.] {
                    (x, w, _) = trial(
                        (center + sign * dx).clamp(-self.limit, self.limit),
                        w,
                        &mut self.shape,
                        scratch,
                    );
                }
            }
            let width = w;
            for sign in [-1., 1.] {
                let candidate = (width * (sign * dw).exp())
                    .clamp(self.initial_width * 0.5, self.initial_width * 4.);
                (x, w, _) = trial(x, candidate, &mut self.shape, scratch);
            }
            dx *= 0.5;
            dw *= 0.5;
        }
        self.shift = x;
        self.width = w;
        self.scale = if best.sqrt() > threshold {
            best_scale
        } else {
            0.
        };
    }
}

/// Simultaneously estimate nonnegative scales, per-compound shifts (bounded
/// by ±max_shift_ppm), linewidths and a sloping background. Internal chemical
/// shift differences and signed J values come from the reference library.
/// A pinned site prevents translation of that entire reference. All listed
/// references must be inside the spectral window. No sample metadata, presence
/// list or initial amounts are needed. Detection assumes white Gaussian noise.
pub fn fit_mixture(
    library: &[System],
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    max_shift_ppm: f64,
) -> Result<MixtureFit> {
    let grid = Grid::new(ppm, mhz)?;
    let n = ppm.len();
    if library.is_empty()
        || n < 8
        || measured.len() != n
        || measured.iter().any(|v| !v.is_finite())
        || !max_shift_ppm.is_finite()
        || max_shift_ppm < 0.
    {
        return Err(
            "Supply reference systems, matching finite 1D samples and a nonnegative shift limit"
                .into(),
        );
    }
    let mut profiles: Vec<Profile> = Vec::new();
    for system in library {
        let sticks = lines(system, mhz)?;
        let limit = if system.spins.iter().any(|s| s.pinned) {
            0.
        } else {
            max_shift_ppm
        };
        let low = ppm[0].min(ppm[n - 1]);
        let high = ppm[0].max(ppm[n - 1]);
        if system
            .spins
            .iter()
            .any(|s| s.ppm - limit < low || s.ppm + limit > high)
        {
            return Err(
                "Reference sites and allowed shifts must lie inside the spectral window".into(),
            );
        }
        let mut shape = vec![0.; n];
        grid.render(&sticks, system.linewidth_hz, &mut shape);
        let norm = dot(&shape, &shape).sqrt();
        if norm == 0. {
            return Err("No sampled transitions for a reference".into());
        }
        let mut duplicate = false;
        for other in &mut profiles {
            if dot(&shape, &other.shape) >= 0.9999 * norm * dot(&other.shape, &other.shape).sqrt() {
                other.ambiguous = true;
                duplicate = true;
            }
        }
        profiles.push(Profile {
            lines: sticks,
            limit,
            shift: 0.,
            width: system.linewidth_hz,
            initial_width: system.linewidth_hz,
            scale: 0.,
            shape,
            ambiguous: duplicate,
            duplicate,
        });
    }
    // Difference MAD is insensitive to linear baseline level and isolated peaks.
    let mut differences: Vec<_> = measured.windows(2).map(|x| x[1] - x[0]).collect();
    let median = *differences
        .select_nth_unstable_by((n - 1) / 2, f64::total_cmp)
        .1;
    differences
        .iter_mut()
        .for_each(|x| *x = (*x - median).abs());
    let noise_sd = *differences
        .select_nth_unstable_by((n - 1) / 2, f64::total_cmp)
        .1
        / (0.67448975 * 2_f64.sqrt());
    let peak = measured.iter().map(|x| x.abs()).fold(0., f64::max);

    let mut scratch = vec![0.; n];
    let axis: Vec<_> = (0..n).map(|i| i as f64 / (n - 1) as f64 - 0.5).collect();
    let variance = dot(&axis, &axis);
    // A finite renderer has small systematic tails even for a noiseless input.
    // Screen improvements against both the white noise and a relative floor.
    let signal_norm = dot(measured, measured).sqrt();
    let threshold = (7. * noise_sd).max(0.003 * signal_norm);
    let mut fit = |mut profiles: Vec<Profile>, search: f64| {
        let mut baseline = vec![0.; n];
        let mut residual = measured.to_vec();
        let mut order: Vec<_> = (0..profiles.len())
            .filter(|&i| !profiles[i].duplicate)
            .collect();
        // Seed the largest projection first. A weak impostor fitted first can
        // otherwise absorb the entire envelope of a stronger, broader multiplet.
        let mut gains = vec![0.; profiles.len()];
        let mut prev = f64::INFINITY;
        for sweep in 0..7 {
            // Exclude large residual lines from later baseline estimates.
            let cap = if sweep < 2 {
                peak
            } else {
                (4. * noise_sd).max(0.01 * peak)
            };
            for (v, r) in scratch.iter_mut().zip(&residual) {
                *v = r.clamp(-cap, cap);
            }
            let mean = scratch.iter().sum::<f64>() / n as f64;
            let slope = dot(&scratch, &axis) / variance;
            for ((r, b), x) in residual.iter_mut().zip(&mut baseline).zip(&axis) {
                let change = mean + slope * x;
                *r -= change;
                *b += change;
            }
            if sweep == 0 {
                for &i in &order {
                    let p = &mut profiles[i];
                    p.update(&grid, &residual, &mut scratch, search, threshold);
                    gains[i] = p.scale * dot(&p.shape, &p.shape).sqrt();
                    p.scale = 0.;
                    p.width = p.initial_width;
                    p.shift = 0.;
                }
                order.sort_by(|&a, &b| gains[b].total_cmp(&gains[a]));
            }
            for &i in &order {
                let p = &mut profiles[i];
                for (r, y) in residual.iter_mut().zip(&p.shape) {
                    *r += p.scale * y
                }
                p.update(
                    &grid,
                    &residual,
                    &mut scratch,
                    if sweep < 2 {
                        search
                    } else if sweep == 2 {
                        1.
                    } else {
                        0.
                    },
                    threshold,
                );
                for (r, y) in residual.iter_mut().zip(&p.shape) {
                    *r -= p.scale * y
                }
            }
            if sweep == 1 || sweep == 4 {
                joint(&grid, &mut profiles, &mut residual);
            }
            let error = dot(&residual, &residual);
            if sweep >= 3 && (prev - error).abs() <= 1e-8 * prev {
                break;
            }
            prev = error;
        }
        // A lone coincident transition is insufficient evidence for a pattern.
        for p in &mut profiles {
            if p.scale == 0. {
                continue;
            }
            let matched: f64 = residual
                .iter()
                .zip(&p.shape)
                .map(|(r, x)| x * (x + r / p.scale).clamp(0., *x))
                .sum();
            if matched < 0.6 * dot(&p.shape, &p.shape) {
                for (r, y) in residual.iter_mut().zip(&p.shape) {
                    *r += p.scale * y
                }
                p.scale = 0.;
            }
        }

        // When a weak template overlaps a stronger one, its apparent
        // intensity may be borrowed from a small width or alignment error.
        // Keep it only if removing it and refitting the others costs signal.
        for &i in order.iter().rev() {
            let p = &profiles[i];
            if p.scale == 0. || p.scale * dot(&p.shape, &p.shape).sqrt() > 0.10 * signal_norm {
                continue;
            }
            let mut reduced = profiles.clone();
            reduced[i].scale = 0.;
            let mut remainder: Vec<_> = residual
                .iter()
                .zip(&p.shape)
                .map(|(r, y)| r + p.scale * y)
                .collect();
            joint(&grid, &mut reduced, &mut remainder);
            let gain = dot(&remainder, &remainder) - dot(&residual, &residual);
            // A weak template can absorb a stronger neighbor's misaligned
            // shoulders. Where the neighbor dominates, estimate the residual
            // power above white noise. If that outweighs the gain, require
            // separate support elsewhere, capped at the predicted intensity.
            let noise_power = noise_sd * noise_sd;
            let mut independent = 0.;
            let mut excess = 0.;
            for (k, &x) in p.shape.iter().enumerate() {
                let signal = p.scale * x;
                if signal <= noise_sd {
                    continue;
                }
                let neighbor = measured[k] - baseline[k] - residual[k] - signal;
                if neighbor > signal {
                    excess += residual[k] * residual[k] - noise_power;
                } else {
                    independent += signal * (signal + residual[k]).clamp(0., signal);
                }
            }
            if gain < threshold.powi(2) || (independent < threshold.powi(2) && gain < excess) {
                profiles = reduced;
                residual = remainder;
            }
        }
        (profiles, baseline, residual)
    };
    // On crowded spectra a strong line belonging to a neighbor can attract
    // several references. Try a narrower initial alignment as well. Both
    // runs use the same final bounds and compare the entire measured trace.
    let mut winner = fit(profiles.clone(), 1.);
    if max_shift_ppm > 0.
        && winner.0.iter().filter(|p| p.scale > 0.).count() > 1
        && dot(&winner.2, &winner.2) > 1.2 * n as f64 * noise_sd.powi(2)
    {
        let alt = fit(profiles, 0.2);
        if dot(&alt.2, &alt.2) < dot(&winner.2, &winner.2) {
            winner = alt;
        }
    }
    let (mut profiles, baseline, residual) = winner;
    for i in 0..profiles.len() {
        let (earlier, rest) = profiles.split_at_mut(i);
        let p = &mut rest[0];
        for q in earlier {
            if dot(&p.shape, &q.shape)
                > 0.995 * (dot(&p.shape, &p.shape) * dot(&q.shape, &q.shape)).sqrt()
            {
                p.ambiguous = true;
                q.ambiguous = true;
            }
        }
    }
    let components: Vec<_> = profiles
        .into_iter()
        .map(|p| {
            let evidence = if p.ambiguous {
                Evidence::Ambiguous
            } else if p.scale > 0. {
                Evidence::Detected
            } else {
                Evidence::BelowThreshold
            };
            Contribution {
                trace: (evidence == Evidence::Detected).then(|| {
                    let mut trace = p.shape;
                    for v in &mut trace {
                        *v *= p.scale;
                    }
                    trace
                }),
                evidence,
                scale: (evidence == Evidence::Detected).then_some(p.scale),
                shift_ppm: p.shift,
                linewidth_hz: p.width,
            }
        })
        .collect();
    Ok(summarize(
        components, ppm, measured, baseline, residual, noise_sd,
    ))
}

/// Compare rigid references with an optional common dispersion phase and
/// bounded internal shift and J adjustments. Requires independent evidence
/// from at least two components. Inconclusive comparisons retain the rigid
/// fit. The original trace, reference systems and declared shift limit stay
/// unchanged. Inspect [MixtureFit::refinement] before interpreting shifts.
pub fn fit_mixture_with_drift(
    library: &[System],
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    max_shift_ppm: f64,
) -> Result<MixtureFit> {
    let rigid = fit_mixture(library, ppm, measured, mhz, max_shift_ppm)?;
    drift::refine(library, ppm, measured, mhz, max_shift_ppm, rigid)
}

fn summarize(
    components: Vec<Contribution>,
    ppm: &[f64],
    measured: &[f64],
    baseline: Vec<f64>,
    residual: Vec<f64>,
    noise_sd: f64,
) -> MixtureFit {
    let n = measured.len();
    let peak = measured.iter().map(|x| x.abs()).fold(0., f64::max);
    let simulated: Vec<_> = measured.iter().zip(&residual).map(|(a, b)| a - b).collect();
    let power = dot(measured, measured);
    let relative_error = if power == 0. {
        0.
    } else {
        (dot(&residual, &residual) / power).sqrt()
    };
    let unexplained_ppm = residual
        .iter()
        .enumerate()
        .filter(|(i, x)| {
            **x > (6. * noise_sd).max(0.008 * peak) && **x > 0.5 * (measured[*i] - baseline[*i])
        })
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(i, _)| ppm[i]);
    let mut warnings = Vec::new();
    if components.iter().any(|p| p.evidence == Evidence::Ambiguous) {
        warnings.push("Nearly identical profiles. Individual amounts withheld.".into());
    }
    if components.iter().all(|p| p.evidence != Evidence::Detected) {
        warnings
            .push("No separately supported reference. Check the sample and shift range.".into());
    }
    if relative_error > 0.5 {
        warnings.push("High residual. Check noise, referencing and missing components before interpreting amounts.".into());
    }
    if dot(&residual, &residual) > 1.5 * n as f64 * noise_sd.powi(2) + 0.01 * power {
        warnings.push("Residual exceeds estimated noise. Check phase, line shapes, couplings and unlisted compounds.".into());
    }
    MixtureFit {
        refinement: None,
        warnings,
        components,
        simulated,
        baseline,
        residual,
        noise_sd,
        unexplained_ppm,
        relative_error,
    }
}

// Resolve interference between overlapping profiles by updating all their
// shifts, linewidths and nonnegative scales together. Keep the coordinate
// result whenever the linearized step increases the actual residual.
fn joint(grid: &Grid, profiles: &mut [Profile], residual: &mut Vec<f64>) {
    let n = residual.len();
    let active: Vec<_> = profiles
        .iter()
        .enumerate()
        .filter_map(|(i, p)| (p.scale > 0.).then_some(i))
        .collect();
    if active.is_empty() || active.len() > 12 {
        return;
    }
    let mut trial = vec![0.; n];
    for _ in 0..8 {
        let mut columns = Vec::new();
        for &i in &active {
            let p = &profiles[i];
            columns.push(p.shape.clone());
            for width in [false, true] {
                let mut changed = p.lines.clone();
                let step = if width {
                    p.width * 0.002
                } else {
                    p.width * 0.002 * grid.step.abs() / grid.hz
                };
                for l in &mut changed {
                    l.ppm += p.shift + if width { 0. } else { step }
                }
                let mut col = vec![0.; n];
                grid.render(&changed, p.width + if width { step } else { 0. }, &mut col);
                for (v, x) in col.iter_mut().zip(&p.shape) {
                    *v = if !width && p.limit == 0. {
                        0.
                    } else {
                        (*v - x) * p.scale / step
                    };
                }
                columns.push(col);
            }
        }
        let m = columns.len();
        let mut matrix = vec![vec![0.; m]; m];
        let mut delta = vec![0.; m];
        for i in 0..m {
            delta[i] = dot(&columns[i], residual);
            for j in 0..=i {
                let v = dot(&columns[i], &columns[j]);
                matrix[i][j] = v;
                matrix[j][i] = v;
            }
            matrix[i][i] = if matrix[i][i] > 0. {
                matrix[i][i] * 1.002
            } else {
                1.
            };
        }
        super::solve_damped(&mut matrix, &mut delta);
        let old = dot(residual, residual);
        let mut changes = vec![];
        let mut accepted = false;
        for ratio in [1., 0.5, 0.25, 0.125] {
            changes.clear();
            trial.copy_from_slice(residual);
            for (&i, d) in active.iter().zip(delta.as_chunks::<3>().0) {
                let p = &profiles[i];
                let scale = (p.scale + ratio * d[0]).max(0.);
                let shift = (p.shift + ratio * d[1]).clamp(-p.limit, p.limit);
                let width =
                    (p.width + ratio * d[2]).clamp(p.initial_width * 0.5, p.initial_width * 4.);
                let mut shape = vec![0.; n];
                let mut changed = p.lines.clone();
                for l in &mut changed {
                    l.ppm += shift
                }
                grid.render(&changed, width, &mut shape);
                for ((r, y), z) in trial.iter_mut().zip(&p.shape).zip(&shape) {
                    *r += p.scale * y - scale * z
                }
                changes.push((scale, shift, width, shape));
            }
            if dot(&trial, &trial) < old * (1. - 1e-9) {
                for (&i, (scale, shift, width, shape)) in active.iter().zip(changes.drain(..)) {
                    let p = &mut profiles[i];
                    p.scale = scale;
                    p.shift = shift;
                    p.width = width;
                    p.shape = shape;
                }
                std::mem::swap(residual, &mut trial);
                accepted = true;
                break;
            }
        }
        if !accepted {
            break;
        }
    }
}

/// A named reference fit for review, separate from single-structure assignments.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct LibraryFit {
    pub names: Vec<String>,
    /// Untranslated library systems, including the original signed couplings.
    pub systems: Vec<System>,
    /// Labels within each reference. Defaults to one-based site numbers.
    pub site_labels: Vec<Vec<String>>,
    /// Up to five separated residual extrema (ppm, signed % of measured maximum).
    pub differences: Vec<(f64, f64)>,
    pub max_shift_ppm: f64,
    /// Requested setting even if the rigid model was retained.
    #[serde(default)]
    pub refine_profiles: bool,
    pub fit: MixtureFit,
}

#[derive(serde::Deserialize, serde::Serialize)]
struct Reference {
    name: String,
    labels: Option<Vec<String>>,
    sites: Vec<(f64, usize)>,
    #[serde(rename = "J")]
    couplings: Vec<(usize, usize, f64)>,
    width: f64,
}
#[derive(serde::Deserialize, serde::Serialize)]
struct Library {
    library: Vec<Reference>,
    max_shift_ppm: f64,
    #[serde(default)]
    refine_profiles: bool,
}

impl LibraryFit {
    /// Reuse this recording's original references and labels, even after
    /// another recording was fitted with a different library.
    pub fn reference_json(&self, refine_profiles: bool) -> Result<Vec<u8>> {
        let library = self
            .systems
            .iter()
            .zip(&self.names)
            .zip(&self.site_labels)
            .map(|((s, name), labels)| Reference {
                name: name.clone(),
                labels: Some(labels.clone()),
                sites: s.spins.iter().map(|v| (v.ppm, v.count)).collect(),
                couplings: s.couplings.iter().map(|j| (j.a, j.b, j.hz)).collect(),
                width: s.linewidth_hz,
            })
            .collect();
        serde_json::to_vec(&Library {
            library,
            max_shift_ppm: self.max_shift_ppm,
            refine_profiles,
        })
        .map_err(|e| format!("Could not prepare reference library. {e}"))
    }
}

/// Read the spin library format described in docs/validation.md and fit all
/// references to the same processed proton trace. No answer key is accepted.
pub fn fit_library(input: impl std::io::Read, spectrum: &crate::Dataset) -> Result<LibraryFit> {
    if !spectrum.processed || spectrum.axes.len() != 1 || spectrum.axes[0].nucleus != "1H" {
        return Err("Mixture fitting requires a processed 1D proton trace".into());
    }
    let axis = &spectrum.axes[0];
    let data: Library = serde_json::from_reader(input)
        .map_err(|e| format!("Expected a JSON spin library with sites and J values. {e}"))?;
    let mut names = Vec::new();
    let mut site_labels = Vec::new();
    let mut systems = Vec::new();
    for r in data.library {
        let name = r.name.trim().to_owned();
        if name.is_empty() || names.contains(&name) {
            return Err("Give every reference a distinct, nonempty name".into());
        }
        let labels = r
            .labels
            .unwrap_or_else(|| (1..=r.sites.len()).map(|i| i.to_string()).collect());
        let mut seen = std::collections::HashSet::new();
        if labels.len() != r.sites.len()
            || labels
                .iter()
                .any(|label| label.trim().is_empty() || !seen.insert(label.trim()))
        {
            return Err(format!(
                "{name} needs one distinct, nonempty label per spin site."
            ));
        }
        site_labels.push(labels);
        names.push(name);
        systems.push(System {
            spins: r
                .sites
                .into_iter()
                .map(|(ppm, count)| super::Spin {
                    ppm,
                    count,
                    sigma_ppm: if data.refine_profiles { 0.05 } else { 0. },
                    pinned: false,
                    copies: 1,
                })
                .collect(),
            couplings: r
                .couplings
                .into_iter()
                .map(|(a, b, hz)| super::Coupling {
                    a,
                    b,
                    hz,
                    sigma_hz: if data.refine_profiles { 1. } else { 0. },
                })
                .collect(),
            linewidth_hz: r.width,
        });
    }
    let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let y: Vec<_> = spectrum.data.iter().map(|v| v.re).collect();
    let run = if data.refine_profiles {
        fit_mixture_with_drift
    } else {
        fit_mixture
    };
    let fit = run(&systems, &ppm, &y, axis.frequency_mhz, data.max_shift_ppm)?;
    // Triage both signs. A negative deviation is as useful as a positive
    // one when checking a misaligned line or excess simulated intensity.
    let height = y.iter().map(|v| v.abs()).fold(0., f64::max);
    let floor = (5. * fit.noise_sd).max(0.005 * height);
    let mut differences: Vec<(f64, f64)> = Vec::new();
    if height > 0. {
        for _ in 0..5 {
            let next = fit
                .residual
                .iter()
                .enumerate()
                .filter(|(i, v)| {
                    v.abs() > floor
                        && (*i == 0 || fit.residual[*i - 1].abs() <= v.abs())
                        && (*i + 1 == ppm.len() || fit.residual[*i + 1].abs() < v.abs())
                        && differences
                            .iter()
                            .all(|(p, _)| (ppm[*i] - p).abs() * axis.frequency_mhz >= 8.)
                })
                .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
            let Some((i, &value)) = next else { break };
            differences.push((ppm[i], 100. * value / height));
        }
    }
    Ok(LibraryFit {
        names,
        systems,
        site_labels,
        differences,
        max_shift_ppm: data.max_shift_ppm,
        refine_profiles: data.refine_profiles,
        fit,
    })
}
