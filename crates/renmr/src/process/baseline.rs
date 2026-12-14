use super::BaselineMethod;
use crate::{C, Result};
use baselines::{
    linalg::pentadiagonal::{PentadiagonalWorkspace, solve_second_order},
    whittaker::{ArPlsParams, AslsParams, WhittakerParams, arpls, asls},
};

fn median(values: &mut [f64]) -> f64 {
    let mid = values.len() / 2;
    let even = values.len().is_multiple_of(2);
    let (lower, &mut upper, _) = values.select_nth_unstable_by(mid, f64::total_cmp);
    if even {
        upper.midpoint(lower.iter().copied().fold(f64::NEG_INFINITY, f64::max))
    } else {
        upper
    }
}

/// Remove smooth F2 drift first, then stationary ridges along F1. The
/// indirect axis is often short, so use one robust offset per column to
/// avoid fitting the lobes of individual cross-peaks.
pub(super) fn plane_baseline(
    data: &mut [C],
    width: usize,
    anchors: usize,
    signed: bool,
) -> Result<()> {
    for row in data.chunks_exact_mut(width) {
        baseline(row, anchors, BaselineMethod::Robust)?;
    }
    let height = data.len() / width;
    let mut offsets = vec![0.; width];
    // With fewer than three rows there is no majority to identify a ridge.
    if height >= 3 {
        let mut column = Vec::with_capacity(height);
        for (x, offset) in offsets.iter_mut().enumerate() {
            column.clear();
            column.extend(data[x..].iter().step_by(width).map(|z| z.re));
            // A phased peak can have a long tail and a nonzero median.
            // Remove only ridges whose integrated offset exceeds the
            // remaining signal in that column.
            let center = median(&mut column);
            let residual = column.iter().map(|v| (v - center).abs()).sum::<f64>();
            if center.abs() * height as f64 > residual {
                *offset = center;
            }
        }
    }
    for row in data.chunks_exact_mut(width) {
        for (z, &offset) in row.iter_mut().zip(&offsets) {
            z.re -= offset;
            if !signed {
                z.re = z.re.max(0.);
            }
        }
    }
    Ok(())
}

/// Protect resolved absorption profiles during the final 1D fit. The
/// preliminary phase score and 2D rows use the ordinary coarse estimator.
pub(super) fn spectrum(data: &mut [C], anchors: usize, method: BaselineMethod) -> Result<()> {
    if method != BaselineMethod::Robust
        || anchors < 3
        || data.len() < 1536
        || data.iter().all(|z| z.im == 0.)
    {
        return baseline(data, anchors, method);
    }
    let n = data.len();
    let mut model = vec![0.; n];
    let mut grid = Grid::Narrow;
    // Assess the displayed profile itself. A truncated line with sizeable
    // ringing should not qualify merely because its FID duration is known.
    let mut covered: Vec<(f64, f64)> = vec![];
    for line in super::phase::lines(data, None) {
        let x = (line.x + 0.5) * n as f64;
        let width = line.width * n as f64;
        let center = x.round() as usize;
        if covered.iter().any(|&(other, w)| (x - other).abs() < w) {
            continue;
        }
        if (0.0007..=0.008).contains(&line.width)
            && let Some(profiles) = pair(data, center, width)
            && profiles
                .iter()
                .all(|&(p, _, _)| covered.iter().all(|&(other, w)| (p - other).abs() >= w))
        {
            for (x, w, height) in profiles {
                covered.push((x, w));
                for (i, v) in model.iter_mut().enumerate() {
                    *v += height * w * w / (w * w + (i as f64 - x).powi(2));
                }
            }
            continue;
        }
        // Require independent complex-line evidence before excluding long
        // stretches of curved background. A very short receiver transient
        // may itself produce a pole much wider than a typical resonance.
        let previous = grid;
        if (0.0007..=0.012).contains(&line.width) && line.weight >= 6. {
            grid = Grid::Broad;
        }
        if line.width > 0.008 || line.weight < 10. || line.angle.sin().abs() > 0.2 {
            continue;
        }
        let r = (5. * width).ceil() as usize;
        if r < 3 || center < r || center + r >= n {
            continue;
        }
        // Fit signed height above a local background. Reject overlaps and
        // non-Lorentzian lines if the RMS residual, after removing a local
        // slope, exceeds 2% of the fitted height.
        let shape = |i: usize| width.powi(2) / (width.powi(2) + (i as f64 - x).powi(2));
        let block = &data[center - r..=center + r];
        let count = block.len() as f64;
        let (mut sx, mut sy, mut sxx, mut sxy) = (0., 0., 0., 0.);
        for (j, z) in block.iter().enumerate() {
            let h = shape(center - r + j);
            sx += h;
            sy += z.re;
            sxx += h * h;
            sxy += h * z.re;
        }
        let height = (sxy - sx * sy / count) / (sxx - sx * sx / count);
        let offset = (sy - height * sx) / count;
        let (mut power, mut slope, mut norm) = (0., 0., 0.);
        for (j, z) in block.iter().enumerate() {
            let residual = z.re - height * shape(center - r + j) - offset;
            let t = j as f64 - r as f64;
            power += residual * residual;
            slope += residual * t;
            norm += t * t;
        }
        if power - slope * slope / norm <= count * (0.02 * height).powi(2) {
            // This line has already been taken out of the baseline fit.
            // Reserve the wide exclusion radius for unresolved profiles.
            grid = previous;
            covered.push((x, width));
            for (i, v) in model.iter_mut().enumerate() {
                *v += height * shape(i);
            }
        }
    }
    for (z, v) in data.iter_mut().zip(&model) {
        z.re -= v;
    }
    let result = smooth(data, anchors, method, grid);
    for (z, v) in data.iter_mut().zip(model) {
        z.re += v;
    }
    result
}

pub(super) fn baseline(data: &mut [C], anchors: usize, method: BaselineMethod) -> Result<()> {
    smooth(data, anchors, method, Grid::Coarse)
}

#[derive(Clone, Copy, PartialEq)]
enum Grid {
    Coarse,
    Narrow,
    Broad,
}

/// Estimate drift on the real channel. The anchor spacing sets the length
/// scale of the smoothness penalty, independent of acquisition resolution.
fn smooth(data: &mut [C], anchors: usize, method: BaselineMethod, grid: Grid) -> Result<()> {
    let n = data.len();
    if n == 0 {
        return Ok(());
    }
    let anchors = anchors.min(n / 32).max(1);
    let detailed = grid != Grid::Coarse;
    // Asymmetric methods need samples between peaks. A finer median grid
    // preserves these valleys while bounding the size of the iterative fit.
    let count = if detailed {
        // Sample within each requested interval so a narrow region of
        // curved receiver drift does not bias a whole anchor.
        (4 * anchors).min(n / 32)
    } else if method == BaselineMethod::Robust || anchors == 1 {
        anchors
    } else {
        (64 * anchors).min(n)
    };
    let width = n as f64 / count as f64;
    let mut scratch = Vec::with_capacity(n.div_ceil(count));
    let mut levels = Vec::with_capacity(count);
    // Distribute spare samples evenly to avoid a short, noisy last window.
    for i in 0..count {
        let start = (i as f64 * width).round() as usize;
        let end = ((i + 1) as f64 * width).round() as usize;
        let block = &data[start..end];
        scratch.clear();
        scratch.extend(block.iter().map(|z| z.re));
        levels.push(median(&mut scratch));
    }

    let fit =
        if count < 3 {
            levels
        } else if method == BaselineMethod::Robust {
            let mut fit = levels.clone();
            let mut spread = Vec::with_capacity(count);
            for i in 0..count {
                let start = (i as f64 * width).round() as usize;
                let end = ((i + 1) as f64 * width).round() as usize;
                // Steep drift alone should not cause rejection of a window.
                let slope = if detailed {
                    (levels[(i + 1).min(count - 1)] - levels[i.saturating_sub(1)]) * 0.5
                } else {
                    0.
                };
                scratch.clear();
                scratch.extend(data[start..end].iter().enumerate().map(|(j, z)| {
                    (z.re - levels[i] - slope * ((j as f64 + 0.5) / width - 0.5)).abs()
                }));
                spread.push(median(&mut scratch));
            }
            // Downweight active windows, even when an entire group of adjacent
            // medians sits on a crowded multiplet. Then use symmetric residuals
            // to reject broad resonances of either polarity.
            let mut floor = levels.iter().map(|x| x.abs()).fold(0., f64::max) * f64::EPSILON;
            if grid == Grid::Narrow {
                // In a quiet acquisition, curvature in the drift itself can
                // dominate the within-window variation. Allow 0.2% of the
                // remaining background scale, ignoring isolated high windows.
                scratch.clear();
                scratch.extend(levels.iter().map(|x| x.abs()));
                let (_, high, _) = scratch.select_nth_unstable_by(count * 19 / 20, f64::total_cmp);
                floor = floor.max(0.002 * *high);
            }
            scratch.clone_from(&spread);
            let activity = median(&mut scratch).max(floor).max(f64::MIN_POSITIVE);
            for s in &mut spread {
                *s = 1. / (1. + (*s / (3. * activity)).powi(4));
            }
            // An intense line can extend well into a quieter adjacent window.
            // Soften that window's weight, protecting the wings of broad peaks.
            scratch.clone_from(&spread);
            for (i, w) in spread.iter_mut().enumerate() {
                if grid == Grid::Broad {
                    // Consecutive active windows can indicate broad unresolved
                    // groups whose wings extend beyond one anchor.
                    let nearby = |r: usize| &scratch[i.saturating_sub(r)..=(i + r).min(count - 1)];
                    let broad = nearby(10).windows(3).any(|v| v.iter().all(|&x| x < 0.1));
                    let least = nearby(if broad { 10 } else { 2 })
                        .iter()
                        .copied()
                        .fold(1., f64::min);
                    *w = w.min(least.sqrt());
                } else if i > 0 && i + 1 < count {
                    *w = w.min(scratch[i - 1].min(scratch[i + 1]).sqrt());
                }
            }
            // Keep a small positive weight where a flat, noise-free trace
            // would otherwise leave the second-difference system singular.
            let mut workspace = PentadiagonalWorkspace::new(count);
            let lambda = if detailed {
                (count as f64 / (4. * anchors as f64)).powi(4)
            } else {
                1. / 16.
            };
            // A median already rejects a narrow line. In a quiet spectrum
            // repeated residual rejection can mask a real receiver transient
            // once its curvature becomes large compared with the noise.
            let iterations = if grid == Grid::Narrow { 1 } else { 6 };
            for _ in 0..iterations {
                scratch.clear();
                scratch.extend(levels.iter().zip(&fit).map(|(a, b)| (a - b).abs()));
                let cutoff = (4. * median(&mut scratch)).max(2. * activity);
                for i in 0..count {
                    let residual = (levels[i] - fit[i]) / cutoff;
                    scratch[i] = (spread[i] / (1. + residual.powi(4))).max(1e-11);
                }
                solve_second_order(&levels, &scratch, lambda, &mut fit, &mut workspace)
                    .map_err(|e| e.to_string())?;
            }
            fit
        } else {
            // Squared second differences scale as the fourth power of grid
            // spacing. Keep the same smoothing length when limited by n.
            let samples = count as f64 / anchors as f64;
            let scale = if method == BaselineMethod::Arpls {
                128.
            } else {
                64.
            };
            let whittaker = WhittakerParams {
                lambda: samples.powi(4) / scale,
                ..Default::default()
            };
            if method == BaselineMethod::Arpls {
                arpls(&levels, ArPlsParams { whittaker })
            } else {
                asls(&levels, AslsParams { whittaker, p: 0.01 })
            }
            .map_err(|e| e.to_string())?
            .baseline
        };

    // Cubic Hermite interpolation with centered slopes, using one-sided
    // differences at the ends. Extrapolate the outer half-windows.
    for (i, z) in data.iter_mut().enumerate() {
        let pos = (i as f64 + 0.5) / width - 0.5;
        let j = (pos as usize).min(count.saturating_sub(2));
        let k = (j + 1).min(count - 1);

        let t = pos - j as f64;
        let d = fit[k] - fit[j];
        let a = if j > 0 {
            0.5 * (fit[j] - fit[j - 1] - d)
        } else {
            0.
        };
        let b = if k + 1 < count {
            0.5 * (fit[k + 1] - fit[k] - d)
        } else {
            0.
        };
        z.re -= fit[j] + t * d + t * (1. - t) * ((1. - t) * a - t * b);
    }
    Ok(())
}

// Recover two nearby complex poles when a single absorption profile
// cannot describe a broad envelope. Multiplying z by the quadratic
// denominator leaves a cubic in the presence of linear background.
fn pair(data: &[C], center: usize, width: f64) -> Option<[(f64, f64, f64); 2]> {
    const R: usize = 20;
    const N: usize = 2 * R + 1;
    let d = (width / 4.).round().max(1.) as usize;
    if center < R * d || center + R * d >= data.len() {
        return None;
    }
    let t = std::array::from_fn::<_, N, _>(|i| (i as f64 - R as f64) / R as f64);
    let z = std::array::from_fn::<_, N, _>(|i| data[center - R * d + i * d]);
    let inner = |a: &[C; N], b: &[C; N]| a.iter().zip(b).map(|(v, w)| v.conj() * w).sum::<C>();
    let m2 = (R + 1) as f64 / (3. * R as f64);
    let m4 = t.iter().map(|x| x.powi(4)).sum::<f64>() / N as f64;
    let polynomials = [
        [1.; N],
        t,
        t.map(|x| x * x - m2),
        t.map(|x| x * (x * x - m4 / m2)),
    ];
    let orth = |mut v: [C; N], degree: usize| {
        for basis in polynomials.iter().take(degree + 1) {
            let a = v.iter().zip(basis).map(|(v, t)| v * t).sum::<C>()
                / basis.iter().map(|t| t * t).sum::<f64>();
            for (v, t) in v.iter_mut().zip(basis) {
                *v -= a * t
            }
        }
        v
    };
    let ls = |x: [C; N], y: [C; N], target: [C; N]| {
        let xx = inner(&x, &x).re;
        let yy = inner(&y, &y).re;
        let xy = inner(&x, &y);
        let a = inner(&x, &target);
        let b = inner(&y, &target);
        let det = xx * yy - xy.norm_sqr();
        if det <= f64::EPSILON * xx * yy {
            return None;
        }
        Some(((a * yy - b * xy) / det, (b * xx - a * xy.conj()) / det))
    };
    // z(t) (t² + b t + a) has no component beyond the cubic.
    let (a, b) = ls(
        orth(z, 3),
        orth(std::array::from_fn(|i| z[i] * t[i]), 3),
        orth(std::array::from_fn(|i| -z[i] * t[i] * t[i]), 3),
    )?;
    let delta = (b * b * 0.25 - a).sqrt();
    let mut poles = [-b * 0.5 + delta, -b * 0.5 - delta];
    if poles[0].re.abs() > poles[1].re.abs() {
        poles.swap(0, 1);
    }
    let [p, q] = poles;
    if !(0.08..=0.40).contains(&p.im)
        || !(0.08..=0.40).contains(&q.im)
        || p.re.abs() > 0.09
        || q.re.abs() > 0.72
        || (p.re - q.re).abs() < 1.35 * p.im.max(q.im)
    {
        return None;
    }
    // Refit amplitudes after projecting out the local offset and slope.
    // Only set aside near-absorption pairs whose RMS error is small
    // relative to the weaker line, including the imaginary channel.
    let profile = |p: C| orth(t.map(|x| C::new(0., -p.im) / (C::from(x) - p)), 1);
    let [ha, hb] = poles.map(profile);
    let f = orth(z, 1);
    let (u, v) = ls(ha, hb, f)?;
    if u.im.abs() > 0.09 * u.re.abs() || v.im.abs() > 0.09 * v.re.abs() {
        return None;
    }
    let e = (0..N)
        .map(|i| (f[i] - u.re * ha[i] - v.re * hb[i]).norm_sqr())
        .sum::<f64>();
    if e > N as f64 * (0.05 * u.re.abs().min(v.re.abs())).powi(2) {
        return None;
    }
    let convert = |p: C, a: C| {
        (
            center as f64 + (R * d) as f64 * p.re,
            (R * d) as f64 * p.im,
            a.re,
        )
    };
    Some([convert(p, u), convert(q, v)])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plane_removes_stationary_ridges_and_keeps_signed_cross_peaks() {
        const WIDTH: usize = 256;
        let mut plane = Vec::new();
        for y in 0..64 {
            let offset = y as f64 / 16.;
            for x in 0..WIDTH {
                let ridge = if x == 50 { 4. } else { 0. };
                plane.push(C::from(offset + ridge));
            }
        }
        let positive = 7 * WIDTH + 50;
        let negative = 45 * WIDTH + 220;
        plane[positive].re += 12.;
        plane[negative].re -= 2.;
        for signed in [true, false] {
            let mut corrected = plane.clone();
            plane_baseline(&mut corrected, WIDTH, 48, signed).unwrap();
            for (i, z) in corrected.iter().enumerate() {
                let expected = if i == positive {
                    12.
                } else if signed && i == negative {
                    -2.
                } else {
                    0.
                };
                assert!((z.re - expected).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn signed_and_crowded_lines_on_curved_drift() {
        const N: usize = 8192;
        let mut expected = Vec::new();
        let mut trace = Vec::new();
        let mut seed = 542_u32;
        for i in 0..N {
            let x = i as f64 / N as f64;
            let line =
                |center: f64, half_width: f64| 1. / (1. + ((x - center) / half_width).powi(2));
            let group = (0..16)
                .map(|j| 0.6 * line(0.44 + 0.004 * j as f64, 0.0015))
                .sum::<f64>();
            let signal = line(0.21, 0.007) + group - 0.75 * line(0.74, 0.009);
            let drift = 0.11 * (9. * x).sin() + 0.12 * (2. * x - 1.).powi(2);
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            let noise = 0.008 * (seed as f64 / u32::MAX as f64 - 0.5);
            trace.push(C::new(signal + drift + noise, x));
            expected.push(signal);
        }
        baseline(&mut trace, 48, BaselineMethod::Robust).unwrap();
        for (i, z) in trace.iter().enumerate() {
            assert_eq!(z.im, i as f64 / N as f64);
        }
        for (center, radius) in [(0.21, 0.025), (0.47, 0.04), (0.74, 0.03)] {
            let range =
                ((center - radius) * N as f64) as usize..((center + radius) * N as f64) as usize;
            let area = trace[range.clone()].iter().map(|z| z.re).sum::<f64>();
            let ratio = area / expected[range].iter().sum::<f64>();
            assert!((ratio - 1.).abs() < 0.1, "at {center}, recovered {ratio}");
        }
    }

    #[test]
    fn positive_lines_survive_asymmetric_smoothing_at_both_resolutions() {
        for method in [BaselineMethod::Asls, BaselineMethod::Arpls] {
            for n in [2048, 32768] {
                let mut trace: Vec<_> = (0..n)
                    .map(|i| {
                        let x = i as f64 / n as f64;
                        let drift = 0.2 + 0.1 * (9. * x).sin();
                        let peak = (-((x - 0.5) / 0.003).powi(2)).exp();
                        C::new(drift + peak, x)
                    })
                    .collect();
                baseline(&mut trace, 48, method).unwrap();
                assert!(
                    (trace[n / 2].re - 1.).abs() < 0.05,
                    "{method:?} {n} {:?}",
                    trace[n / 2]
                );
                assert_eq!(trace[n / 2].im, 0.5);
                let empty = &trace[..n * 2 / 5];
                let rms =
                    (empty.iter().map(|z| z.re.powi(2)).sum::<f64>() / empty.len() as f64).sqrt();
                assert!(rms < 0.003, "{method:?} {n} RMS {rms}");
            }
        }
    }

    #[test]
    fn short_and_sparse_traces() {
        for method in [
            BaselineMethod::Robust,
            BaselineMethod::Asls,
            BaselineMethod::Arpls,
        ] {
            for n in [0, 1, 31, 33, 64, 97, 4096] {
                let mut trace = vec![C::new(3., 1.); n];
                baseline(&mut trace, usize::MAX, method).unwrap();
                assert!(
                    trace.iter().all(|z| z.re.abs() < 1e-7 && z.im == 1.),
                    "{method:?} {n}"
                );
            }
        }
        let mut trace = vec![C::default(); 4096];
        trace[1950..2190].fill(C::from(1.));
        let expected = trace.clone();
        baseline(&mut trace, 48, BaselineMethod::Robust).unwrap();
        for (z, target) in trace.iter().zip(expected) {
            assert!((z.re - target.re).abs() < 1e-6);
        }
    }
}
