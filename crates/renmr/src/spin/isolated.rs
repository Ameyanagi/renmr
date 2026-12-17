//! A second, explicitly unassigned layer for isolated peaks left by a fit.
//! A good local shape cannot identify an impurity, solvent, or proton count.
use super::{LOCAL_WINDOW_HZ, solve_damped};
use crate::{Dataset, Result, process};
use std::f64::consts::{LN_2, PI};

#[derive(Clone, Debug)]
pub struct IsolatedReview {
    pub lines: Vec<IsolatedLine>,
    /// Original model plus the unassigned line profiles, on the measured grid.
    pub simulated: Vec<f64>,
    /// Measured minus the combined model. No points are masked.
    pub residual: Vec<f64>,
    pub relative_error: f64,
}

#[derive(Clone, Debug)]
pub struct IsolatedLine {
    /// Center of the main lobe. No assignment or spin multiplicity is implied.
    pub ppm: f64,
    /// Integrated intensity in signal units × Hz.
    pub area: f64,
    pub linewidth_hz: f64,
    pub gaussian_fraction: f64,
    pub shoulder: Option<LineShoulder>,
    /// Remaining error relative to the input residual in the fixed window.
    pub relative_error: f64,
}

/// An empirical response shared by two other lines in the same spectrum.
/// Its signed displacement describes asymmetry, not a scalar coupling.
#[derive(Clone, Copy, Debug)]
pub struct LineShoulder {
    pub anchors_ppm: [f64; 2],
    pub displacement_hz: f64,
    pub height_ratio: f64,
}

#[derive(Clone, Copy)]
enum Shape {
    Symmetric,
    Learn,
    Transfer(LineShoulder),
}

// Peak height, center displacement, FWHM, Gaussian height fraction or
// relative shoulder height, shoulder displacement. Position units are Hz.
type Parameters = [f64; 5];

fn profile(x: f64, a: Parameters, shape: Shape) -> (f64, Parameters) {
    let [height, center, width, mix, delta] = a;
    let z = 2. * (x - center) / width;
    let l = 1. / (1. + z * z);
    let dc = 4. * z * l * l / width;
    let dw = dc * z * 0.5;
    let (v, center_grad, width_grad, mix_grad, delta_grad) = match shape {
        Shape::Symmetric => {
            let g = (-LN_2 * z * z).exp();
            let slope = (1. - mix) * dc + mix * 4. * LN_2 * z * g / width;
            (l + mix * (g - l), slope, slope * z * 0.5, g - l, 0.)
        }
        Shape::Learn | Shape::Transfer(_) => {
            let t = 2. * (x - center - delta) / width;
            let r = 1. / (1. + t * t);
            let dd = mix * 4. * t * r * r / width;
            (l + mix * r, dc + dd, dw + dd * t * 0.5, r, dd)
        }
    };
    (
        height * v,
        [
            v,
            height * center_grad,
            height * width_grad,
            height * mix_grad,
            height * delta_grad,
        ],
    )
}

struct Window {
    index: usize,
    height: f64,
    // Frequency relative to the observed maximum, normalized intensity.
    samples: Vec<(f64, f64)>,
    bin: f64,
}

impl Window {
    fn fit(&self, shape: Shape, width: f64, direction: f64) -> (f64, Parameters) {
        let (n, mix, delta) = match shape {
            Shape::Symmetric => (4, 0.2, 0.),
            Shape::Learn => (5, 0.45, direction * 0.55 * width),
            Shape::Transfer(s) => (3, s.height_ratio, s.displacement_hz),
        };
        let mut a = [1., 0., width, mix, delta];
        let error = |a| {
            self.samples
                .iter()
                .map(|&(x, y)| (y - profile(x, a, shape).0).powi(2))
                .sum::<f64>()
        };
        let mut loss = error(a);
        let mut damping = 0.01;
        let mut matrix = vec![vec![0.; n]; n];
        for _ in 0..24 {
            let mut step = [0.; 5];
            for row in &mut matrix {
                row.fill(0.);
            }
            for &(x, y) in &self.samples {
                let (v, jac) = profile(x, a, shape);
                for (i, row) in matrix.iter_mut().enumerate() {
                    step[i] += jac[i] * (y - v);
                    for (entry, j) in row.iter_mut().zip(jac) {
                        *entry += jac[i] * j;
                    }
                }
            }
            for (i, row) in matrix.iter_mut().enumerate() {
                row[i] += damping * row[i].max(1e-8);
            }
            solve_damped(&mut matrix, &mut step[..n]);
            let mut next = std::array::from_fn(|i| a[i] + step[i]);
            next[0] = next[0].clamp(0.2, 2.);
            next[1] = next[1].clamp(-1.5, 1.5);
            next[2] = next[2].clamp(self.bin.max(0.1), 6.);
            next[3] = next[3].clamp(0., 1.);
            next[4] = next[4].clamp(-1.5, 1.5);
            let trial = error(next);
            if trial < loss {
                let gain = loss - trial;
                loss = trial;
                a = next;
                damping = (damping * 0.3).max(1e-7);
                if gain < 1e-10 {
                    break;
                }
            } else {
                damping *= 8.;
                if damping > 1e5 {
                    break;
                }
            }
        }
        let power = self.samples.iter().map(|(_, y)| y * y).sum::<f64>();
        ((loss / power).sqrt(), a)
    }
}

/// Compare two fixed molecular fits when one has spent a multiplet on
/// the tallest line. Fit that isolated line once to the measurement, then
/// project a nonnegative amplitude onto each residual. Neither reported
/// model acquires the extra profile or loses any samples.
pub(super) fn dominant_line(
    measured: &[f64],
    bin: f64,
    pooled: &super::Fit,
    trial: &super::Fit,
) -> Option<usize> {
    let (i, &height) = measured
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))?;
    let radius = (LOCAL_WINDOW_HZ / bin).floor() as usize;
    if i < radius || i + radius >= measured.len() || pooled.simulated[i] < 0.2 * height {
        return None;
    }
    let range = i - radius..=i + radius;
    let local = &measured[range.clone()];
    if local.iter().sum::<f64>() * bin < 4. * trial.scale
        || trial.simulated[range.clone()]
            .iter()
            .any(|v| v.abs() > 0.05 * height)
        || local
            .iter()
            .enumerate()
            .any(|(j, &v)| j.abs_diff(radius) as f64 * bin > 5. && v.abs() > 0.25 * height)
    {
        return None;
    }
    let window = Window {
        index: i,
        height,
        bin,
        samples: range
            .clone()
            .map(|k| ((i as f64 - k as f64) * bin, measured[k] / height))
            .collect(),
    };
    let (error, parameters) = window.fit(Shape::Symmetric, 1., 0.);
    if error > 0.12 || parameters[2] < 2. * bin || parameters[2] > LOCAL_WINDOW_HZ / 4. {
        return None;
    }
    let shape: Vec<_> = window
        .samples
        .iter()
        .map(|&(x, _)| profile(x, parameters, Shape::Symmetric).0)
        .collect();
    let norm = shape.iter().map(|s| s * s).sum::<f64>();
    let errors = |f: &super::Fit| {
        let dot = f.residual[range.clone()]
            .iter()
            .zip(&shape)
            .map(|(r, s)| r * s)
            .sum::<f64>();
        let outside = f.residual[..i - radius]
            .iter()
            .chain(&f.residual[i + radius + 1..])
            .map(|r| r * r)
            .sum::<f64>();
        let local = f.residual[range.clone()].iter().map(|r| r * r).sum::<f64>();
        (outside, outside + local - dot.max(0.).powi(2) / norm)
    };
    // Improvement inside the nuisance window alone could simply reflect
    // a change in the fitted line shape. Require independent evidence.
    let (before, pooled_cost) = errors(pooled);
    let (after, trial_cost) = errors(trial);
    (after < before && trial_cost < 0.9 * pooled_cost).then_some(i)
}

/// Fit positive isolated residual peaks independently of the supplied model.
/// The model may come from a structure, provisional groups, or a library.
/// It must be on this spectrum's grid. This diagnostic never changes the
/// input fit, its atom assignments, its warnings or its original residual.
pub fn review_isolated_lines(data: &Dataset, simulated: &[f64]) -> Result<IsolatedReview> {
    let [axis] = data.axes.as_slice() else {
        return Err("Expected a processed 1D proton spectrum".into());
    };
    if !data.processed
        || crate::canonical_nucleus(&axis.nucleus) != "1H"
        || process::phase_sensitive(data)
        || !axis.center_ppm.is_finite()
        || !axis.width_hz.is_finite()
        || axis.width_hz <= 0.
        || !axis.frequency_mhz.is_finite()
        || axis.frequency_mhz <= 0.
        || axis.points != data.data.len()
        || simulated.len() != axis.points
        || data.data.iter().any(|z| !z.re.is_finite())
        || simulated.iter().any(|s| !s.is_finite())
    {
        return Err("Expected a positive 1D proton spectrum and matching finite simulation".into());
    }
    let quality = process::quality(data).ok_or("Too few points for isolated line review")?;
    let bin = axis.width_hz / axis.points as f64;
    let radius = (LOCAL_WINDOW_HZ / bin).floor() as usize;
    let measured: Vec<_> = data.data.iter().map(|z| z.re).collect();
    let mut total = simulated.to_vec();
    let mut lines = Vec::new();
    let max = measured.iter().copied().fold(0., f64::max);
    let floor = (0.006 * max).max(15. * quality.noise_sd);
    let mut peaks = Vec::new();
    if (8..axis.points / 2).contains(&radius) && quality.snr >= 20. {
        peaks = (radius..axis.points - radius)
            .filter(|&i| {
                measured[i] > floor
                    && measured[i] > measured[i - 1]
                    && measured[i] >= measured[i + 1]
            })
            .collect();
        peaks.sort_unstable_by(|&a, &b| measured[b].total_cmp(&measured[a]));
    }
    let mut candidates = Vec::new();
    let mut anchors = Vec::new();
    let mut taken = Vec::new();
    for i in peaks.into_iter().take(64) {
        if taken.iter().any(|&k| i.abs_diff(k) <= 2 * radius) {
            continue;
        }
        let window = i - radius..=i + radius;
        let height = measured[i];
        let local = &measured[window.clone()];
        let mut broad = false;
        // Exclude neighboring peaks, negative ringing and incomplete wings.
        if local[0].abs().max(local[2 * radius].abs()) > 0.06 * height
            || local.iter().enumerate().any(|(j, &v)| {
                let distance = j.abs_diff(radius) as f64 * bin;
                broad |= distance > 2. && v > 0.5 * height;
                v > height
                    || v < -(0.04 * height).max(6. * quality.noise_sd)
                    || (distance > 5. && v > 0.25 * height)
            })
        {
            continue;
        }
        let extra = simulated[window.clone()]
            .iter()
            .all(|v| v.abs() < 0.05 * height);
        if !extra && height < 0.03 * max {
            continue;
        }
        taken.push(i);
        let samples = window
            .clone()
            .step_by((radius / 256).max(1))
            .map(|j| {
                let signal = if extra {
                    measured[j] - simulated[j]
                } else {
                    measured[j]
                };
                ((i as f64 - j as f64) * bin, signal / height)
            })
            .collect();
        let w = Window {
            index: i,
            height,
            samples,
            bin,
        };
        let (err, a) = w.fit(Shape::Symmetric, if broad { 4. } else { 1. }, 0.);
        if err <= 0.25 {
            // Learn asymmetry only from well sampled, strong, narrow lines.
            if height >= 0.03 * max && a[2] < 2. && err > 0.025 {
                let (e, b) = [-1., 1.]
                    .map(|d| w.fit(Shape::Learn, 0.75 * a[2], d))
                    .into_iter()
                    .min_by(|a, b| a.0.total_cmp(&b.0))
                    .unwrap();
                if e < 0.095
                    && e < 0.8 * err
                    && b[2] >= 2. * bin
                    && b[3] >= 0.1
                    && b[4].abs() < 1.25
                    && b[4].abs() <= 1.2 * b[2]
                {
                    anchors.push((i, b));
                }
            }
            if extra {
                candidates.push((w, err, a));
            }
        }
        if taken.len() == 16 {
            break;
        }
    }
    for (w, mut err, mut a) in candidates {
        let i = w.index;
        // Freeze the response before testing this line. The target cannot
        // supply either anchor or select the best pair by its own residual.
        let mut shape = Shape::Symmetric;
        let pair = anchors
            .iter()
            .enumerate()
            .filter(|(_, (k, _))| *k != i)
            .find_map(|(j, (k, b))| {
                let (l, c) = anchors[j + 1..].iter().find(|(l, c)| {
                    *l != i && (b[4] - c[4]).abs() < 0.12 && (b[3] - c[3]).abs() < 0.35
                })?;
                Some(LineShoulder {
                    anchors_ppm: [axis.ppm(*k), axis.ppm(*l)],
                    displacement_hz: (b[4] + c[4]) * 0.5,
                    height_ratio: (b[3] + c[3]) * 0.5,
                })
            });
        if let Some(pair) = pair
            && a[2] < 2.
        {
            let trial = Shape::Transfer(pair);
            let (e, b) = w.fit(trial, 0.75 * a[2], 0.);
            if e < 0.8 * err && b[2] >= 2. * bin && pair.displacement_hz.abs() <= 1.2 * b[2] {
                err = e;
                a = b;
                shape = trial;
            }
        }
        if err > 0.12 || a[2] < 2. * bin || a[2] > LOCAL_WINDOW_HZ / 4. {
            continue;
        }
        let (shoulder, lorentz, gaussian) = match shape {
            Shape::Transfer(s) => (Some(s), 1. + s.height_ratio, 0.),
            _ => (None, 1. - a[3], a[3]),
        };
        let l = PI * lorentz;
        let g = (PI / LN_2).sqrt() * gaussian;
        let span = ((32. * a[2] + a[1].abs() + a[4].abs()) / bin).ceil() as usize;
        let range = i.saturating_sub(span.max(radius))..(i + span.max(radius) + 1).min(axis.points);
        let mut gain = 0.;
        let mut local = [0.; 2];
        let mut signal = Vec::with_capacity(range.len());
        for j in range.clone() {
            let v = if j.abs_diff(i) <= span {
                w.height * profile((i as f64 - j as f64) * bin, a, shape).0
            } else {
                0.
            };
            let before = measured[j] - total[j];
            let after = before - v;
            gain += before * before - after * after;
            if j.abs_diff(i) <= radius {
                local[0] += before * before;
                local[1] += after * after;
            }
            signal.push(v);
        }
        if gain <= 0. || local[1] > 0.12_f64.powi(2) * local[0] {
            continue;
        }
        for (v, extra) in total[range].iter_mut().zip(signal) {
            *v += extra;
        }
        lines.push(IsolatedLine {
            ppm: axis.ppm(i) + a[1] / axis.frequency_mhz,
            area: a[0] * w.height * a[2] * 0.5 * (l + g),
            linewidth_hz: a[2],
            gaussian_fraction: g / (l + g),
            shoulder,
            relative_error: (local[1] / local[0]).sqrt(),
        });
    }
    let residual: Vec<_> = measured.iter().zip(&total).map(|(y, s)| y - s).collect();
    let power = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>();
    let relative_error = if max > 0. {
        (power(&residual) / power(&measured)).sqrt()
    } else {
        1.
    };
    Ok(IsolatedReview {
        lines,
        simulated: total,
        residual,
        relative_error,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spin::{Spin, System, fit, simulate};

    #[test]
    fn projecting_a_dominant_peak_requires_improvement_elsewhere() {
        let bin = 0.1;
        let mhz = 400.;
        let ppm: Vec<_> = (0..2001).map(|k| (1000. - k as f64) * bin / mhz).collect();
        let model = System {
            spins: vec![Spin {
                ppm: 0.15,
                count: 1,
                copies: 1,
                sigma_ppm: 0.,
                pinned: true,
            }],
            linewidth_hz: 1.,
            couplings: vec![],
        };
        let mut measured = simulate(&model, &ppm, mhz).unwrap();
        for (y, &p) in measured.iter_mut().zip(&ppm) {
            *y += 6. / (1. + (2. * p * mhz).powi(2));
        }
        let trial = fit(&model, &ppm, &measured, mhz).unwrap();
        assert!(trial.relative_error > 0.9);
        let mut pooled = trial.clone();
        for (k, &p) in ppm.iter().enumerate() {
            pooled.simulated[k] = 3. / (1. + (2. * (p * mhz - 0.4)).powi(2));
            pooled.residual[k] = measured[k] - pooled.simulated[k];
        }
        assert_eq!(dominant_line(&measured, bin, &pooled, &trial), Some(1000));
        // Give the pooled fit perfect evidence outside the dominant peak.
        // Projecting away the local distortion alone must no longer win.
        for (k, &p) in ppm.iter().enumerate() {
            if (p * mhz).abs() > LOCAL_WINDOW_HZ {
                pooled.simulated[k] = measured[k];
                pooled.residual[k] = 0.;
            }
        }
        assert_eq!(dominant_line(&measured, bin, &pooled, &trial), None);
    }
}
