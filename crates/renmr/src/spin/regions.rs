//! Candidate envelopes for resolved, absorptive ¹H spectra. The same
//! envelope can contain several sites. No assignment is implied here.

#[derive(Clone, Debug)]
pub(super) struct Region {
    pub(super) center: f64,
    pub(super) area: f64,
    pub(super) width: f64,
    pub(super) peaks: Vec<(f64, f64)>,
    pub(super) quality: f64,
}

struct Peak {
    ppm: f64,
    height: f64,
    width: f64,
}

pub(super) fn discover(ppm: &[f64], y: &[f64], mhz: f64) -> Vec<Region> {
    if y.len() < 3 {
        return Vec::new();
    }
    let step = (ppm[ppm.len() - 1] - ppm[0]) / (ppm.len() - 1) as f64;
    let hz = step.abs() * mhz;
    // An imported frequency axis can put an exact span of 32 bins just
    // above 32. Allow 1e-9 of a bin for rounding the axis before taking the ceiling.
    let bins = |width: f64| ((width / hz - 1e-9).ceil() as usize).clamp(1, y.len());
    // Differences a hertz apart are less sensitive to zero filling and drift.
    let lag = bins(1.).min(y.len() / 2);
    let mut diffs: Vec<_> = y
        .iter()
        .zip(&y[lag..])
        .map(|(a, b)| (a - b).abs())
        .collect();
    let mid = diffs.len() / 2;
    let noise = *diffs.select_nth_unstable_by(mid, f64::total_cmp).1 / 0.954;
    let radius = bins(4.);
    // A small low-pass filter suppresses bin-to-bin ringing on sharp peaks.
    let mut smoothed = y.to_vec();
    if hz <= 0.25 {
        for (i, w) in y.windows(3).enumerate() {
            smoothed[i + 1] = (w[0] + 2. * w[1] + w[2]) * 0.25;
        }
    }
    let y = &smoothed;
    let mut peaks = Vec::new();
    for i in 1..y.len() - 1 {
        let top = y[i];
        if top <= 7. * noise || top <= y[i - 1] || top < y[i + 1] {
            continue;
        }
        let lo = i.saturating_sub(radius);
        let hi = i.saturating_add(radius).min(y.len() - 1);
        let low = |v: &[f64]| v.iter().copied().fold(f64::INFINITY, f64::min);
        let left = low(&y[lo..i]);
        let right = low(&y[i + 1..=hi]);
        // Follow each flank only until a taller maximum. Otherwise
        // multiple ripples on one line all inherit its full prominence.
        let a = (lo..i)
            .rev()
            .take_while(|&j| y[j] <= top)
            .map(|j| y[j])
            .fold(top, f64::min);
        let b = (i + 1..=hi)
            .take_while(|&j| y[j] <= top)
            .map(|j| y[j])
            .fold(top, f64::min);
        let prominence = top - a.max(b);
        if prominence < (6.5 * noise).max(0.06 * top) {
            continue;
        }
        // Use the cleaner flank to estimate half height for merged lines.
        // Stop at the first crossing, interpolating within the bin.
        let height = top - left.min(right).max(0.);
        let half = top - (top - a.min(b).max(0.)) * 0.5;
        let crossing = |j: usize, k: usize| i.abs_diff(k) as f64 + (y[k] - half) / (y[k] - y[j]);
        let a = (lo..i)
            .rev()
            .find(|&j| y[j] <= half)
            .map(|j| crossing(j, j + 1));
        let b = (i + 1..=hi)
            .find(|&j| y[j] <= half)
            .map(|j| crossing(j, j - 1));
        let width = match (a, b) {
            (Some(a), Some(b)) => (a + b).min(2.25 * a.min(b)),
            (Some(w), None) | (None, Some(w)) => 2. * w,
            _ => continue,
        } * hz;
        if !(0.25..=6.).contains(&width) {
            continue;
        }
        let offset = 0.5 * (y[i - 1] - y[i + 1]) / (y[i - 1] + y[i + 1] - 2. * top);
        peaks.push(Peak {
            ppm: ppm[i] + step * offset,
            height,
            width,
        });
    }

    // A strong isolated line can have many small maxima in its skirt.
    // Also reject plausible ¹³C satellites only with a matching partner.
    let distance = |a: &Peak, b: &Peak| (a.ppm - b.ppm).abs() * mhz;
    let mut excluded = vec![false; peaks.len()];
    for (i, p) in peaks.iter().enumerate() {
        if peaks
            .iter()
            .any(|q| distance(p, q) > 0. && distance(p, q) <= 22. && q.height > 0.08 * p.height)
        {
            continue;
        }
        excluded[i] = true;
        for (j, q) in peaks.iter().enumerate() {
            let ratio = q.height / p.height;
            let d = distance(p, q);
            if (d <= 24. && ratio < 0.025)
                || (52. ..=92.).contains(&d)
                    && (0.0025..=0.008).contains(&ratio)
                    && peaks.iter().any(|r| {
                        (0.0025..=0.018).contains(&(r.height / p.height))
                            && ((r.ppm + q.ppm) - 2. * (p.ppm - 0.002)).abs() * mhz < 1.5
                    })
            {
                excluded[j] = true;
            }
        }
    }
    let kept: Vec<_> = peaks
        .iter()
        .zip(excluded)
        .filter_map(|(p, x)| (!x).then_some(p))
        .collect();
    let mut regions = vec![];
    // Permit a wider split for isolated doublets (e.g. trans vinyl)
    // without bridging neighbouring envelopes in a crowded spectrum.
    let groups = kept
        .chunk_by(|a, b| distance(a, b) <= 20.)
        .flat_map(|cluster| {
            // A large common splitting can leave a gap wider than 12 Hz.
            // Keep symmetric multiplets (doublets, triplets, dd, ddd, etc.) intact.
            let symmetric = match cluster {
                [_, _] => true,
                [a, b, c] => (distance(a, b) - distance(b, c)).abs() < b.width,
                [a, b, c, d] => (distance(a, b) - distance(c, d)).abs() < (a.width + d.width) * 0.5,
                list if list.len() >= 5 && list.len().is_multiple_of(2) => {
                    let m = list.len();
                    let half = m / 2;
                    let j_big = distance(list[0], list[half]);
                    let h_lo = list[0].height.min(list[m - 1].height);
                    let h_hi = list[0].height.max(list[m - 1].height);
                    // A genuine wide doublet-of-submultiplets (e.g. ddd / dt
                    // with J_big <= 20 Hz) has two translated halves whose
                    // internal adjacent gaps stay <= 12 Hz, rather than two
                    // unrelated neighbouring multiplets separated by 13–19 Hz.
                    j_big <= 20.0
                        && h_hi <= 3.5 * h_lo
                        && (0..half - 1).all(|k| {
                            distance(list[k], list[k + 1]) <= 12.0
                                && distance(list[half + k], list[half + k + 1]) <= 12.0
                        })
                        && (0..half).all(|k| {
                            let tol = ((list[k].width + list[half + k].width) * 0.6).min(2.0);
                            (distance(list[k], list[half + k]) - j_big).abs() < tol
                        })
                        && (0..half - 1).all(|k| {
                            let left = distance(list[k], list[k + 1]);
                            let right = distance(list[m - 2 - k], list[m - 1 - k]);
                            let tol = ((list[k].width + list[m - 1 - k].width) * 0.6).min(2.0);
                            (left - right).abs() < tol
                        })
                }
                _ => false,
            };
            cluster.chunk_by(move |a, b| symmetric || distance(a, b) <= 12.)
        });
    for group in groups {
        if group.len() < 2 {
            continue;
        }
        let mut widths: Vec<_> = group.iter().map(|p| p.width).collect();
        widths.sort_by(f64::total_cmp);
        let width = (widths[(widths.len() - 1) / 2] + widths[widths.len() / 2]) * 0.5;
        let sum = group.iter().map(|p| p.height).sum::<f64>();
        let largest = group.iter().map(|p| p.height).fold(0., f64::max);
        let center = group.iter().map(|p| p.ppm * p.height).sum::<f64>() / sum;
        // Lorentzian area estimate with a common linewidth to avoid
        // double counting the width of unresolved adjacent maxima.
        let area = sum * width * std::f64::consts::FRAC_PI_2;
        regions.push(Region {
            center,
            area,
            width,
            peaks: group.iter().map(|p| (p.ppm, p.height)).collect(),
            quality: sum - largest,
        });
    }
    regions.sort_by(|a, b| b.quality.total_cmp(&a.quality));
    regions
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_triplet_beside_strong_singlet_and_satellites_in_either_direction() {
        let mhz = 500.;
        let mut ppm: Vec<_> = (-1500..=2500).map(|i| 3. + i as f64 * 0.1 / mhz).collect();
        // A small unrelated line lies close to one satellite. Without
        // satellite rejection it and the satellite would form a false pair.
        let lines = [
            (0., 200.),
            (-66., 1.08),
            (64., 1.08),
            (72., 0.8),
            (153., 1.),
            (160., 2.),
            (167., 1.),
        ];
        let mut y: Vec<f64> = ppm
            .iter()
            .map(|x| {
                let freq = (x - 3.) * mhz;
                lines
                    .iter()
                    .map(|(p, h)| h / (1. + (2. * (freq - p) / 1.2).powi(2)))
                    .sum()
            })
            .collect();
        for _ in 0..2 {
            let groups = discover(&ppm, &y, mhz);
            assert_eq!(groups.len(), 1);
            let r = &groups[0];
            assert_eq!(r.peaks.len(), 3);
            assert!((r.center - 3.32).abs() * mhz < 0.1);
            assert!((r.width - 1.2).abs() < 0.1);
            assert!((r.area - 4. * 1.2 * std::f64::consts::FRAC_PI_2).abs() < 0.8);
            ppm.reverse();
            y.reverse();
        }
    }

    #[test]
    fn includes_isolated_wide_doublet_and_keeps_overlapping_lines_together() {
        let ppm: Vec<_> = (0..2000).map(|i| i as f64 * 0.1 / 400.).collect();
        let y: Vec<f64> = ppm
            .iter()
            .map(|x| {
                [32., 48., 110., 113., 117., 120.]
                    .iter()
                    .map(|p| 1. / (1. + (2. * (x * 400. - p)).powi(2)))
                    .sum()
            })
            .collect();
        let groups = discover(&ppm, &y, 400.);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].peaks.len(), 4);
        assert_eq!(groups[1].peaks.len(), 2);
    }

    #[test]
    fn flat_trace_has_no_regions() {
        assert!(discover(&[3., 3.001, 3.002], &[0.; 3], 500.).is_empty());
    }

    #[test]
    fn keeps_symmetric_wide_multiplet_with_five_or_more_lines_intact() {
        let mhz = 400.;
        let ppm: Vec<_> = (0..3000).map(|i| 2.0 + i as f64 * 0.1 / mhz).collect();
        // 8-line ddd with J = [17.5, 3.0, 1.5] has an inner gap of 13.0 Hz (> 12 Hz)
        // between its two symmetric 4-line halves and must remain a single region.
        let js = [17.5, 3.0, 1.5];
        let centers: Vec<f64> = (0..8)
            .map(|m| {
                120.0
                    + (0..3)
                        .filter(|k| (m >> k) & 1 == 1)
                        .map(|k| js[k])
                        .sum::<f64>()
            })
            .collect();
        let y: Vec<f64> = ppm
            .iter()
            .map(|&p| {
                let f = (p - 2.0) * mhz;
                centers
                    .iter()
                    .map(|&c| 1.0 / (1.0 + (2.0 * (f - c) / 0.8).powi(2)))
                    .sum()
            })
            .collect();
        let groups = discover(&ppm, &y, mhz);
        assert_eq!(
            groups.len(),
            1,
            "expected 1 merged region, got {}",
            groups.len()
        );
        assert_eq!(groups[0].peaks.len(), 8);
    }

    #[test]
    fn keeps_neighbouring_equal_triplets_separate() {
        let mhz = 400.;
        let ppm: Vec<_> = (0..3000).map(|i| 2.0 + i as f64 * 0.1 / mhz).collect();
        for gap in [13.0, 16.0, 19.0] {
            let start2 = 114.0 + gap;
            let lines = [
                (100.0, 1.0),
                (107.0, 2.0),
                (114.0, 1.0),
                (start2, 1.0),
                (start2 + 7.0, 2.0),
                (start2 + 14.0, 1.0),
            ];
            let y: Vec<f64> = ppm
                .iter()
                .map(|&p| {
                    let f = (p - 2.0) * mhz;
                    lines
                        .iter()
                        .map(|&(c, h)| h / (1.0 + (2.0 * (f - c) / 1.0).powi(2)))
                        .sum()
                })
                .collect();
            let groups = discover(&ppm, &y, mhz);
            let counts: Vec<usize> = groups.iter().map(|g| g.peaks.len()).collect();
            assert_eq!(
                counts,
                vec![3, 3],
                "two 7 Hz triplets with {gap} Hz inner gap must stay separate, got {counts:?}"
            );
        }
    }
}
