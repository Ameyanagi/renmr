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

/// Estimate drift on the real channel. The anchor spacing sets the length
/// scale of the smoothness penalty, independent of acquisition resolution.
pub(super) fn baseline(data: &mut [C], anchors: usize, method: BaselineMethod) -> Result<()> {
    let n = data.len();
    if n == 0 {
        return Ok(());
    }
    let anchors = anchors.min(n / 32).max(1);
    // Asymmetric methods need samples between peaks. A finer median grid
    // preserves these valleys while bounding the size of the iterative fit.
    let count = if method == BaselineMethod::Robust || anchors == 1 {
        anchors
    } else {
        (64 * anchors).min(n)
    };
    let width = n as f64 / count as f64;
    let mut scratch = Vec::with_capacity(n.div_ceil(count));
    let mut levels = Vec::with_capacity(count);
    let mut spread = Vec::with_capacity(anchors);
    // Distribute spare samples evenly to avoid a short, noisy last window.
    for i in 0..count {
        let start = (i as f64 * width).round() as usize;
        let end = ((i + 1) as f64 * width).round() as usize;
        let block = &data[start..end];
        scratch.clear();
        scratch.extend(block.iter().map(|z| z.re));
        let level = median(&mut scratch);
        levels.push(level);
        if method == BaselineMethod::Robust {
            for x in &mut scratch {
                *x = (*x - level).abs();
            }
            spread.push(median(&mut scratch));
        }
    }

    let fit = if count < 3 {
        levels
    } else if method == BaselineMethod::Robust {
        let mut fit = levels.clone();
        // Downweight active windows, even when an entire group of adjacent
        // medians sits on a crowded multiplet. Then use symmetric residuals
        // to reject broad resonances of either polarity.
        scratch.clone_from(&spread);
        let floor = levels.iter().map(|x| x.abs()).fold(0., f64::max) * f64::EPSILON;
        let activity = median(&mut scratch).max(floor).max(f64::MIN_POSITIVE);
        for s in &mut spread {
            *s = 1. / (1. + (*s / (3. * activity)).powi(4));
        }
        // An intense line can extend well into a quieter adjacent window.
        // Soften that window's weight, protecting the wings of broad peaks.
        scratch.clone_from(&spread);
        for (w, neighborhood) in spread[1..].iter_mut().zip(scratch.windows(3)) {
            *w = w.min(neighborhood[0].min(neighborhood[2]).sqrt());
        }
        // Keep a small positive weight where a flat, noise-free trace
        // would otherwise leave the second-difference system singular.
        let mut workspace = PentadiagonalWorkspace::new(count);
        for _ in 0..6 {
            scratch.clear();
            scratch.extend(levels.iter().zip(&fit).map(|(a, b)| (a - b).abs()));
            let cutoff = (4. * median(&mut scratch)).max(2. * activity);
            for i in 0..count {
                let residual = (levels[i] - fit[i]) / cutoff;
                scratch[i] = (spread[i] / (1. + residual.powi(4))).max(1e-11);
            }
            solve_second_order(&levels, &scratch, 1. / 16., &mut fit, &mut workspace)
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
