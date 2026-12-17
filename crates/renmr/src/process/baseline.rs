use super::BaselineMethod;
use crate::{C, Result};
use baselines::{
    linalg::pentadiagonal::{PentadiagonalWorkspace, solve_second_order},
    whittaker::{ArPlsParams, AslsParams, WhittakerParams, arpls, asls},
};

pub(super) fn median(values: &mut [f64]) -> f64 {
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
    let mut unresolved = vec![];
    // Assess the displayed profile itself. A truncated line with sizeable
    // ringing should not qualify merely because its FID duration is known.
    let mut covered: Vec<(f64, f64)> = vec![];
    let mut lines = super::phase::lines(data, None);
    let native_count = lines.len();
    let has_narrow = lines.iter().any(|l| l.width < 0.0007 && l.weight >= 6.);
    // Noise can hide weak broad lines in the curvature search. On long
    // traces retry with block averages, keeping at least ~3 samples per
    // half width. Map block centers back to the original bin coordinates.
    // Both profile checks below still use the unaveraged measurements.
    let block = n / 4096;
    if block > 1 {
        let averaged: Vec<_> = data
            .chunks_exact(block)
            .map(|chunk| chunk.iter().sum::<C>() / block as f64)
            .collect();
        let span = (averaged.len() * block) as f64 / n as f64;
        for mut line in super::phase::lines(&averaged, None) {
            line.width *= span;
            if line.width >= 0.0007 {
                line.x = (line.x + 0.5) * span + (block - 1) as f64 / (2. * n as f64) - 0.5;
                lines.push(line);
            }
        }
    }
    for (index, line) in lines.into_iter().enumerate() {
        let x = (line.x + 0.5) * n as f64;
        let width = line.width * n as f64;
        let center = x.round() as usize;
        if covered.iter().any(|&(other, w)| (x - other).abs() < w) {
            continue;
        }
        if (0.0007..=0.008).contains(&line.width)
            && let Some(profiles) = two_poles(data, center, width)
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
        if index < native_count && (0.0007..=0.012).contains(&line.width) && line.weight >= 6. {
            unresolved.push((x, width));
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
            covered.push((x, width));
            for (i, v) in model.iter_mut().enumerate() {
                *v += height * shape(i);
            }
        }
    }
    for (z, v) in data.iter_mut().zip(&model) {
        z.re -= v;
    }
    // A later candidate from the averaged search may have resolved an
    // earlier one. Reserve the wide mask for lines still in the trace.
    unresolved.retain(|&(x, _)| covered.iter().all(|&(other, w)| (x - other).abs() >= w));
    // Without narrow-line evidence, keep the wider protection throughout.
    // A broad non-Lorentzian group may lack its own reliable pole.
    let grid = if unresolved.is_empty() {
        Grid::Narrow
    } else if has_narrow {
        Grid::Mixed(&unresolved)
    } else {
        Grid::Broad
    };
    let result = smooth(data, anchors, method, grid);
    for (z, v) in data.iter_mut().zip(model) {
        z.re += v;
    }
    result
}

pub(super) fn baseline(data: &mut [C], anchors: usize, method: BaselineMethod) -> Result<()> {
    smooth(data, anchors, method, Grid::Coarse)
}

enum Grid<'a> {
    Coarse,
    Narrow,
    Broad,
    Mixed(&'a [(f64, f64)]),
}

/// Estimate drift on the real channel. The anchor spacing sets the length
/// scale of the smoothness penalty, independent of acquisition resolution.
fn smooth(data: &mut [C], anchors: usize, method: BaselineMethod, grid: Grid<'_>) -> Result<()> {
    let n = data.len();
    if n == 0 {
        return Ok(());
    }
    let anchors = anchors.min(n / 32).max(1);
    let detailed = !matches!(grid, Grid::Coarse);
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
            if matches!(grid, Grid::Narrow) {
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
                // Keep the wider mask local. At 16 half widths a Lorentzian
                // is below 0.4% of its height. Unrelated narrow lines should
                // not exclude whole stretches of baseline elsewhere.
                let center = (i as f64 + 0.5) * width;
                let wide = match grid {
                    Grid::Broad => true,
                    Grid::Mixed(lines) => lines.iter().any(|&(x, w)| (center - x).abs() < 16. * w),
                    _ => false,
                };
                if wide {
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
            let iterations = if matches!(grid, Grid::Narrow) { 1 } else { 6 };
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
fn two_poles(data: &[C], center: usize, width: f64) -> Option<Vec<(f64, f64, f64)>> {
    const R: usize = 20;
    const N: usize = 2 * R + 1;
    let d = (width / 4.).round().max(1.) as usize;
    // Average within each stride to stabilize the pole estimates, then
    // refit amplitudes and test the residual on the original samples.
    let radius = (d - 1) / 2;
    if center < R * d + radius || center + R * d + radius >= data.len() {
        return None;
    }
    let t = std::array::from_fn::<_, N, _>(|i| (i as f64 - R as f64) / R as f64);
    let index = |i: usize| center - R * d + i * d;
    let z = std::array::from_fn::<_, N, _>(|i| {
        let j = index(i);
        data[j - radius..=j + radius].iter().sum::<C>() / (2 * radius + 1) as f64
    });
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
    if !(0.08..=0.40).contains(&p.im) || p.re.abs() > 0.09 {
        return None;
    }
    // A short receiver transient can give the background appreciable
    // curvature even across one line. Allow a complex second pole if it
    // is wider than the fitting radius and the resonance search range.
    // Leave this component in the background fit, regardless of phase.
    let scale = (R * d) as f64;
    let background = q.im > 1. && q.im > 4. * p.im && q.im * scale > 0.012 * data.len() as f64;
    if !background
        && (!(0.08..=0.40).contains(&q.im)
            || q.re.abs() > 0.72
            || (p.re - q.re).abs() < 1.35 * p.im.max(q.im))
    {
        return None;
    }
    let profile = |p: C| orth(t.map(|x| C::new(0., -p.im) / (C::from(x) - p)), 1);
    let [ha, hb] = poles.map(profile);
    let f = orth(std::array::from_fn(|i| data[index(i)]), 1);
    let (u, v) = ls(ha, hb, f)?;
    if u.im.abs() > 0.09 * u.re.abs() || (!background && v.im.abs() > 0.09 * v.re.abs()) {
        return None;
    }
    // For two resonances require 5% complex RMS relative to the weaker
    // one. A single protected line must still meet the tighter 2% test.
    let (second, tolerance) = if background {
        (v, 0.02 * u.re.abs())
    } else {
        (C::from(v.re), 0.05 * u.re.abs().min(v.re.abs()))
    };
    let e = (0..N)
        .map(|i| (f[i] - u.re * ha[i] - second * hb[i]).norm_sqr())
        .sum::<f64>();
    if e > N as f64 * tolerance.powi(2) {
        return None;
    }
    let convert = |p: C, a: C| (center as f64 + scale * p.re, scale * p.im, a.re);
    let mut profiles = vec![convert(p, u)];
    if !background {
        profiles.push(convert(q, v));
    }
    Some(profiles)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weak_broad_line_survives_noise_and_stronger_neighbors() {
        // The last block in the averaged search is incomplete.
        let n = 32771;
        let mut seed = 8029_u32;
        let mut noise = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            0.003 * (seed as f64 / u32::MAX as f64 - 0.5)
        };
        let peaks = [
            (0.12, 0.4, 0.0025),
            (0.28, 0.5, 0.004),
            (0.42, 0.3, 0.003),
            (0.57, 0.15, 0.004),
            (0.74, 0.7, 0.003),
            (0.88, 0.4, 0.003),
        ];
        let truth: Vec<C> = (0..n)
            .map(|j| {
                let x = j as f64 / n as f64;
                peaks
                    .iter()
                    .map(|&(c, a, w)| a / C::new(1., (x - c) / w))
                    .sum()
            })
            .collect();
        let mut trace: Vec<_> = truth.iter().map(|z| z + C::new(noise(), noise())).collect();
        spectrum(&mut trace, 48, BaselineMethod::Robust).unwrap();
        let area = |s: &[C]| {
            s[(0.538 * n as f64) as usize..(0.602 * n as f64) as usize]
                .iter()
                .map(|z| z.re)
                .sum::<f64>()
        };
        let ratio = area(&trace) / area(&truth);
        assert!((ratio - 1.).abs() < 0.02, "weak line area ratio {ratio}");
    }

    #[test]
    fn signed_line_on_receiver_transient_survives_a_dominant_singlet() {
        let n = 32768;
        for sign in [-1., 1.] {
            let mut trace = Vec::with_capacity(n);
            let mut truth = Vec::with_capacity(n);
            for j in 0..n {
                let x = j as f64 / n as f64;
                let singlet = 40. / C::new(1., (x - 0.24) / 0.00013);
                let line = sign * 0.25 / C::new(1., (x - 0.691) / 0.0025);
                let receiver = C::new(0.085, 0.210) / C::new(1., (x - 0.695) / 0.023);
                truth.push(singlet + line);
                trace.push(singlet + line + receiver);
            }
            spectrum(&mut trace, 48, BaselineMethod::Robust).unwrap();
            for (x, radius) in [(0.24, 0.004), (0.691, 0.02)] {
                let lo = ((x - radius) * n as f64) as usize;
                let hi = ((x + radius) * n as f64) as usize;
                let area = |s: &[C]| s[lo..hi].iter().map(|z| z.re).sum::<f64>();
                let ratio = area(&trace) / area(&truth);
                assert!(
                    (ratio - 1.).abs() < 0.05,
                    "at {x} sign {sign} area ratio {ratio}"
                );
            }
        }
    }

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
