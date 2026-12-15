//! Review aids for the residual of an assigned proton fragment.
//! Detections never change the fit until the caller accepts a pair.
use super::{
    Grid, SatellitePair,
    satellites::{RADIUS_HZ, carbon_13_abundance},
};
use std::ops::Range;

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct LocalReview {
    pub weak_trial: Option<WeakTrial>,
    /// Tentative ¹³C pairs. The midpoint is assumed, J comes from the isolated side.
    pub suggestions: Vec<SatellitePair>,
    /// Prominent positive residuals with little modeled signal, strongest first.
    pub extra_ppm: Vec<f64>,
    /// Positive residuals coinciding with a substantial predicted peak.
    pub overlap_ppm: Vec<f64>,
}

pub(super) fn review(
    grid: &Grid,
    windows: &[Range<usize>],
    spins: &[super::Spin],
    y: &[f64],
    satellite_signal: &[f64],
    residual: &[f64],
    used: &[(SatellitePair, f64)],
) -> LocalReview {
    let mut result = LocalReview {
        weak_trial: None,
        suggestions: vec![],
        extra_ppm: vec![],
        overlap_ppm: vec![],
    };
    // Adjacent bins can be strongly correlated after zero filling.
    let lag = ((1. / grid.hz).ceil() as usize).min(y.len() / 2);
    let mut diffs: Vec<_> = y
        .iter()
        .zip(&y[lag..])
        .map(|(a, b)| (b - a).abs())
        .collect();
    let median = diffs.len() / 2;
    let noise = *diffs.select_nth_unstable_by(median, f64::total_cmp).1 / 0.954;
    let ppm = |i: f64| grid.start + i * grid.step;
    let peak =
        |v: &[f64], i: usize| i > 0 && i + 1 < v.len() && v[i] > v[i - 1] && v[i] >= v[i + 1];
    let mut prominent = Vec::new();
    let shoulder = (2.5 / grid.hz).ceil() as usize;
    let clean = |i| y[i] - satellite_signal.get(i).copied().unwrap_or(0.);
    // Partition merged fit windows at the midpoints of the fitted sites.
    // This affects only the scale used for flags, never the spin fit.
    let mut centers: Vec<_> = spins.iter().map(|s| grid.index(s.ppm)).collect();
    centers.sort_by(f64::total_cmp);
    let cuts: Vec<_> = centers
        .windows(2)
        .map(|c| ((c[0] + c[1]) / 2.).round() as usize)
        .collect();
    for w in windows {
        let mut start = w.start;
        for end in cuts
            .iter()
            .copied()
            .filter(|&i| w.contains(&i))
            .chain([w.end])
        {
            let region = start..end;
            start = end;
            let largest = region.clone().map(clean).fold(0., f64::max);
            for i in region {
                if !peak(residual, i) || residual[i] < (0.15 * largest).max(6. * noise) {
                    continue;
                }
                let low = |v: &[f64]| v.iter().copied().fold(f64::INFINITY, f64::min);
                let floor = low(&residual[i.saturating_sub(shoulder)..=i])
                    .max(low(&residual[i..=(i + shoulder).min(y.len() - 1)]));
                if residual[i] - floor > 0.12 * largest {
                    prominent.push(i);
                }
            }
        }
    }
    prominent.sort_by(|&i, &j| residual[j].total_cmp(&residual[i]));
    for i in prominent {
        let list = if residual[i] > 0.65 * clean(i) {
            &mut result.extra_ppm
        } else {
            &mut result.overlap_ppm
        };
        list.push(ppm(i as f64));
    }

    // Require resolved singlets and a clean parent template. Search only
    // strong external peaks whose predicted satellite could be detectable.
    if grid.hz > 0.5 {
        return result;
    }
    let ratio = carbon_13_abundance() / (2. * (1. - carbon_13_abundance()));
    let threshold = 6. * noise / ratio;
    // One isolated partner cannot determine both separation and isotope
    // shift. Assume an upfield 2 ppb shift, independent of field strength
    // in ppm. A target-window residual can veto but never move the pair.
    let offset_bins = -0.002 / grid.step;
    let shift = offset_bins * grid.hz * grid.step.signum();
    let centroid = |v: &[f64], i: usize| {
        i as f64 + 0.5 * (v[i - 1] - v[i + 1]) / (v[i - 1] + v[i + 1] - 2. * v[i])
    };
    let outside = |i: usize| {
        windows.iter().all(|w| {
            let distance = w.start.saturating_sub(i).max(i.saturating_sub(w.end - 1));
            distance as f64 * grid.hz > RADIUS_HZ + 1.
        })
    };
    // Compare local shapes at the expected absolute intensity after
    // removing a straight line between the shoulders of each peak.
    let shape = |v: &[f64], i: usize, n: usize| {
        let first = centroid(v, i) - n as f64;
        let base = first.floor() as usize;
        let t = first.fract();
        let z: Vec<_> = v[base..=base + 2 * n + 1]
            .windows(2)
            .map(|a| a[0] + t * (a[1] - a[0]))
            .collect();
        let k = (0.6 / grid.hz).round() as usize;
        let left = z[..k].iter().sum::<f64>() / k as f64;
        let right = z[z.len() - k..].iter().sum::<f64>() / k as f64;
        z.iter()
            .enumerate()
            .map(|(t, &a)| a - left - (right - left) * t as f64 / (2 * n) as f64)
            .collect::<Vec<_>>()
    };
    let n = (RADIUS_HZ / grid.hz).floor() as usize;
    let inner = (2.25 / grid.hz).floor() as usize;
    let radius = ((91. + shift.abs()) / grid.hz).ceil() as usize;
    let margin = ((RADIUS_HZ + 0.5) / grid.hz).ceil() as usize + 1;
    if y.len() <= 2 * margin {
        return result;
    }
    for i in n + 1..y.len() - n - 1 {
        if y[i] <= threshold || !peak(y, i) || !outside(i) {
            continue;
        }
        let p = centroid(y, i);
        if used
            .iter()
            .any(|(a, _)| (grid.index(a.parent_ppm) - p).abs() * grid.hz <= 2.)
        {
            continue;
        }
        let near = i.saturating_sub(radius).max(margin)..(i + radius + 1).min(y.len() - margin);
        if !windows
            .iter()
            .any(|w| w.start < near.end && w.end > near.start)
        {
            continue;
        }
        let template = shape(y, i, n);
        let width = template
            .iter()
            .filter(|&&value| value > template[n] * 0.5)
            .count() as f64
            * grid.hz;
        if !((0.5 - 0.5 * grid.hz)..=2.5).contains(&width)
            || template[n] < threshold * 0.8
            || template.iter().enumerate().any(|(k, &a)| {
                k.abs_diff(n) as f64 * grid.hz > 1.5 * width && a > 0.22 * template[n]
            })
        {
            continue;
        }
        let gain = |x: &[f64], z: &[f64]| {
            // Require the error to be small relative to BOTH signals.
            let power = z
                .iter()
                .map(|v| v * v)
                .sum::<f64>()
                .min(x.iter().map(|v| (ratio * v).powi(2)).sum::<f64>());
            if power <= 0. {
                return 0.;
            }
            1. - x
                .iter()
                .zip(z)
                .map(|(&a, &b)| (ratio * a - b).powi(2))
                .sum::<f64>()
                / power
        };
        let narrow = shape(y, i, inner);
        let mut matches = Vec::new();
        for j in near {
            if !peak(y, j) || !outside(j) {
                continue;
            }
            let outer = centroid(y, j);
            let j_hz = 2. * (outer - p - offset_bins).abs() * grid.hz;
            if !(100.0..=180.).contains(&j_hz) || gain(&template, &shape(y, j, n)) < 0.90 {
                continue;
            }
            let mirror = 2. * (p + offset_bins) - outer;
            if mirror < margin as f64 || mirror > (y.len() - 1 - margin) as f64 {
                continue;
            }
            let reach = 0.6 / grid.hz;
            let lo = (mirror - reach).floor() as usize;
            let hi = (mirror + reach).ceil() as usize;
            if (lo..=hi).any(|k| {
                windows.iter().any(|w| w.contains(&k))
                    && peak(residual, k)
                    && (centroid(residual, k) - mirror).abs() * grid.hz <= 0.6
                    && gain(&narrow, &shape(residual, k, inner)) >= 0.65
            }) {
                matches.push(SatellitePair {
                    parent_ppm: ppm(p),
                    j_hz,
                    isotope_shift_hz: shift,
                    abundance: carbon_13_abundance(),
                    refine_hz: 1.,
                    isolated_side: if ppm(outer) > ppm(p) { 1 } else { -1 },
                });
            }
        }
        // Ambiguous isolated partners require a manual hypothesis.
        if matches.len() == 1 && super::satellites::calibrated_trace(&matches, grid, y).is_ok() {
            result.suggestions.push(matches.pop().unwrap());
        }
    }
    result
}

/// A single extra edge to try. The trial is a comparison on the same data,
/// not a measured J or a probability of a bond.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct WeakTrial {
    pub a: usize,
    pub b: usize,
    pub start_hz: f64,
    pub fitted_hz: f64,
    pub window_error: f64,
}

impl WeakTrial {
    /// Apply the proposed start to the original input, preserving pair order.
    /// Returns false if the pair already has a nonzero or locked value.
    pub fn apply(&self, initial: &mut super::System) -> bool {
        Self::set_start(initial, self.a, self.b, self.start_hz).is_some()
    }

    fn set_start(initial: &mut super::System, a: usize, b: usize, hz: f64) -> Option<usize> {
        let sigma_hz = 0.28 * hz.abs();
        if let Some((i, j)) = initial
            .couplings
            .iter_mut()
            .enumerate()
            .find(|(_, j)| (j.a == a && j.b == b) || (j.a == b && j.b == a))
        {
            if j.hz != 0. || j.sigma_hz == 0. {
                return None;
            }
            j.hz = hz;
            j.sigma_hz = sigma_hz;
            return Some(i);
        }
        initial
            .couplings
            .push(super::Coupling { a, b, hz, sigma_hz });
        Some(initial.couplings.len() - 1)
    }
}

pub(super) fn check_edges(
    initial: &super::System,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    pairs: &[SatellitePair],
    base: &super::Fit,
    cancelled: impl Fn() -> bool,
) -> crate::Result<Option<WeakTrial>> {
    use super::{LOCAL_WINDOW_HZ, local_relative_error};
    // Automatic trials are intentionally bounded. Large or grouped spin
    // systems need an explicit hypothesis from the user.
    if initial.spins.len() > 5
        || initial.spins.iter().any(|s| s.count != 1)
        || base
            .local_review
            .as_ref()
            .is_some_and(|r| !r.suggestions.is_empty())
    {
        return Ok(None);
    }
    let Some(original) = local_relative_error(initial, ppm, measured, &base.residual, mhz) else {
        return Ok(None);
    };
    if original < 0.02 {
        return Ok(None);
    }
    let grid = Grid::new(ppm, mhz)?;
    let power = |site: usize, r: &[f64]| {
        let i = grid.index(initial.spins[site].ppm);
        let n = LOCAL_WINDOW_HZ / grid.hz;
        r[(i - n).ceil() as usize..((i + n).floor() as usize + 1).min(r.len())]
            .iter()
            .map(|y| y * y)
            .sum::<f64>()
    };
    let mut best = None;
    let mut limit = original - 0.002_f64.max(original * 0.02);
    for a in 0..initial.spins.len() {
        for b in a + 1..initial.spins.len() {
            if (initial.spins[a].ppm - initial.spins[b].ppm).abs() * mhz <= 2. * LOCAL_WINDOW_HZ
                || base.support[a] < 0.4
                || base.support[b] < 0.4
            {
                continue;
            }
            for start_hz in [-0.5, 0.5, -1., 1.] {
                // Inspect the input first. The local prior fixes all zero J
                // values during refinement, including editable starting zeros.
                let mut start = initial.clone();
                let Some(index) = WeakTrial::set_start(&mut start, a, b, start_hz) else {
                    break;
                };
                let trial = super::local_prior(&start);
                let fit = super::fit_trace(
                    &trial,
                    &trial,
                    ppm,
                    measured,
                    mhz,
                    super::FitModel::Local(pairs),
                    &cancelled,
                )?;
                let Some(error) = local_relative_error(initial, ppm, measured, &fit.residual, mhz)
                else {
                    continue;
                };
                if error < limit
                    && fit.score < base.score
                    && [a, b].iter().all(|&site| {
                        power(site, &fit.residual) < 0.99 * power(site, &base.residual)
                    })
                {
                    best = Some(WeakTrial {
                        a,
                        b,
                        start_hz,
                        fitted_hz: fit.system.couplings[index].hz,
                        window_error: error,
                    });
                    limit = error;
                }
            }
        }
    }
    Ok(best)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weak_trial_reuses_an_editable_zero_and_respects_a_fixed_zero() {
        use crate::spin::{Coupling, Spin, System, fit_near_with_cancel, simulate};
        let ppm: Vec<_> = (0..=2048).map(|i| 1. + i as f64 / 4096.).collect();
        let mut start = System {
            spins: [1.125, 1.25, 1.375]
                .into_iter()
                .map(|ppm| Spin {
                    ppm,
                    count: 1,
                    sigma_ppm: 0.,
                    pinned: true,
                    copies: 1,
                })
                .collect(),
            // Deliberately reversed and not last in the coupling list.
            couplings: [(2, 0, 0.5), (0, 1, 7.), (1, 2, 3.)]
                .into_iter()
                .map(|(a, b, hz)| Coupling {
                    a,
                    b,
                    hz,
                    sigma_hz: 0.,
                })
                .collect(),
            linewidth_hz: 1.,
        };
        let measured = simulate(&start, &ppm, 512.).unwrap();
        let fit = |s: &System| fit_near_with_cancel(s, &ppm, &measured, 512., || false).unwrap();
        start.couplings[0].hz = 0.;
        assert!(fit(&start).local_review.unwrap().weak_trial.is_none());

        start.couplings[0].sigma_hz = 4.;
        let base = fit(&start);
        assert_eq!(base.system.couplings[0].hz, 0.);
        let trial = base.local_review.unwrap().weak_trial.unwrap();
        assert_eq!((trial.a, trial.b), (0, 2));
        assert!((trial.fitted_hz.abs() - 0.5).abs() < 0.01);
        let mut locked = start.clone();
        locked.couplings[0].sigma_hz = 0.;
        assert!(!trial.apply(&mut locked));
        assert!(trial.apply(&mut start));
        assert!(!trial.apply(&mut start));
        assert_eq!(start.couplings.len(), 3);
        let j = &start.couplings[0];
        assert_eq!((j.a, j.b, j.hz), (2, 0, trial.start_hz));
        assert_eq!(fit(&start).system.couplings[0].hz, trial.fitted_hz);

        start.couplings.remove(0);
        let missing = fit(&start).local_review.unwrap().weak_trial.unwrap();
        assert!(missing.apply(&mut start));
        assert_eq!(start.couplings.len(), 3);
        assert!((missing.window_error - trial.window_error).abs() < 1e-8);
    }

    #[test]
    fn an_unrelated_inner_peak_cannot_steer_the_satellite_calibration() {
        for mhz in [400., 800.] {
            let x: Vec<_> = (-1200..=1200)
                .map(|i| 2. + i as f64 / (10. * mhz))
                .collect();
            let grid = Grid::new(&x, mhz).unwrap();
            let windows = std::iter::once(1700..2000).collect::<Vec<_>>();
            let detect = |inside: f64, impurity: f64| {
                let y: Vec<_> = x
                    .iter()
                    .map(|&p| {
                        let line = |hz: f64| (-3. * ((p - 2.) * mhz - hz).powi(2)).exp();
                        let offset = -0.002 * mhz;
                        185. * line(0.)
                            + line(offset - 63.)
                            + inside * line(offset + 63.)
                            + impurity * line(offset + 64.)
                            + 3700. * line(-105.)
                    })
                    .collect();
                review(&grid, &windows, &[], &y, &[], &y, &[]).suggestions
            };
            let base = detect(1., 0.);
            let dirty = detect(1., 0.35);
            assert_eq!((base.len(), dirty.len()), (1, 1));
            assert_eq!(base[0].j_hz, dirty[0].j_hz);
            assert!((dirty[0].j_hz - 126.).abs() < 1e-6);
            assert!((dirty[0].isotope_shift_hz + 0.002 * mhz).abs() < 1e-6);
            assert!(detect(0., 1.).is_empty());
        }
    }

    #[test]
    fn merged_sites_use_separate_heights_after_satellite_removal() {
        let axis: Vec<_> = (0..=800).map(|i| i as f64 / 4000.).collect();
        let grid = Grid::new(&axis, 400.).unwrap();
        let sites = [300, 400].map(|i| super::super::Spin {
            ppm: axis[i],
            count: 1,
            sigma_ppm: 0.,
            pinned: true,
            copies: 1,
        });
        let mut y = vec![0.; axis.len()];
        let mut residual = y.clone();
        let mut sat = y.clone();
        y[300] = 4.4;
        y[400] = 1.;
        y[405] = 5.3;
        sat[405] = 5.;
        residual[405] = 0.3;
        residual[400] = 0.17;
        let hints = review(
            &grid,
            std::slice::from_ref(&(80..621)),
            &sites,
            &y,
            &sat,
            &residual,
            &[],
        );
        assert_eq!(hints.extra_ppm, vec![axis[405]]);
        assert_eq!(hints.overlap_ppm, vec![axis[400]]);
    }

    #[test]
    fn satellites_need_two_consistent_sides_and_a_clean_external_parent() {
        for direction in [-1., 1.] {
            let x: Vec<_> = (0..4097)
                .map(|i| 3. + direction * (i as f64 - 2048.) / 4096.)
                .collect();
            let grid = Grid::new(&x, 512.).unwrap();
            let center = grid.index(3.125) as usize;
            let windows = std::iter::once(center - 176..center + 177).collect::<Vec<_>>();
            let peak = |ppm: f64, site: f64| (-((ppm - site) * 512.).powi(2)).exp();
            for (outer, inner, count) in [
                (1., 1., 1),
                (0., 1., 0),
                (1., 0., 0),
                (3., 1., 0),
                (1.45, 1., 0),
                (1., 2.3, 0),
            ] {
                let r: Vec<_> = x
                    .iter()
                    .map(|&p| 185. * peak(p, 3.) + outer * peak(p, 2.873) + inner * peak(p, 3.123))
                    .collect();
                let y: Vec<_> = x
                    .iter()
                    .zip(&r)
                    .map(|(&p, v)| v + 2. * peak(p, 3.125))
                    .collect();
                let hints = review(&grid, &windows, &[], &y, &[], &r, &[]);
                assert_eq!(hints.suggestions.len(), count);
                if count == 1 {
                    let a = &hints.suggestions[0];
                    assert_eq!(a.isolated_side, -1);
                    assert!((a.j_hz - 128.).abs() < 0.01);
                }
            }
        }
    }
}
