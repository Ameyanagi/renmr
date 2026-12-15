//! Natural-abundance satellites of measured, isolated singlets.

use super::Grid;
use crate::Result;

pub(super) const RADIUS_HZ: f64 = 5.;

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SatellitePair {
    pub parent_ppm: f64,
    /// Positive separation of the two satellites, in Hz.
    pub j_hz: f64,
    /// Displacement of the satellite midpoint toward higher ppm, in Hz.
    #[serde(default)]
    pub isotope_shift_hz: f64,
    /// Fraction of molecules containing the coupled isotope.
    #[serde(default = "carbon_13_abundance")]
    pub abundance: f64,
    /// Maximum change of J in either direction. Zero holds it fixed.
    #[serde(default)]
    pub refine_hz: f64,
    /// Isolated reference satellite, +1 for higher ppm or −1 for lower ppm.
    pub isolated_side: i8,
}

pub(super) const fn carbon_13_abundance() -> f64 {
    0.0107
}

/// Return the two satellite contributions per singlet as one additive trace
/// and the final J values in input order. The parent itself is not included.
/// Only the designated isolated partner can influence the fitted separation.
pub fn satellite_trace(
    pairs: &[SatellitePair],
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let grid = Grid::new(ppm, mhz)?;
    if !(mhz.is_finite() && mhz > 0.)
        || measured.len() != ppm.len()
        || measured.iter().any(|x| !x.is_finite())
    {
        return Err("Expected a positive field and finite trace matching the ppm axis".into());
    }
    calibrated_trace(pairs, &grid, measured)
}

pub(super) fn calibrated_trace(
    pairs: &[SatellitePair],
    grid: &Grid,
    measured: &[f64],
) -> Result<(Vec<f64>, Vec<f64>)> {
    let mhz = grid.hz / grid.step.abs();
    // Remove a straight baseline through the mean of the outer 1 Hz on
    // each side. Keep the measured line shape, including its asymmetry.
    let window = |center: f64, radius_hz: f64| {
        let radius = radius_hz / grid.hz;
        let lo = (center - radius).ceil();
        let hi = (center + radius).floor();
        if !(lo >= 0. && hi < measured.len() as f64 && hi - lo >= 8.) {
            return None;
        }
        let y = &measured[lo as usize..=hi as usize];
        let n = (1. / grid.hz).round().max(1.) as usize;
        let left = y[..n].iter().sum::<f64>() / n as f64;
        let right = y[y.len() - n..].iter().sum::<f64>() / n as f64;
        let slope = (right - left) / (y.len() - n) as f64;
        let corrected: Vec<_> = y
            .iter()
            .enumerate()
            .map(|(i, &v)| v - left - slope * (i as f64 - (n - 1) as f64 / 2.))
            .collect();
        Some((lo, corrected))
    };
    let mut trace = vec![0.; measured.len()];
    let mut couplings = Vec::with_capacity(pairs.len());
    for (i, pair) in pairs.iter().enumerate() {
        let center = grid.index(pair.parent_ppm);
        if !center.is_finite()
            || !pair.j_hz.is_finite()
            || !pair.isotope_shift_hz.is_finite()
            || !(0. < pair.abundance && pair.abundance < 1.)
            || !(0. <= pair.refine_hz && pair.refine_hz < pair.j_hz)
            || !matches!(pair.isolated_side, -1 | 1)
        {
            return Err(format!("Invalid satellite pair {}", i + 1));
        }
        if pairs[..i]
            .iter()
            .any(|p| (p.parent_ppm - pair.parent_ppm).abs() * mhz <= 2.)
        {
            return Err(format!(
                "Duplicate satellite parent at {} ppm",
                pair.parent_ppm
            ));
        }
        let (start, mut template) = window(center, RADIUS_HZ)
            .ok_or("Satellite parent needs a sampled ±5 Hz window on the ppm axis")?;
        let height = template.iter().copied().fold(0., f64::max);
        if height <= 0. || template[center.round() as usize - start as usize] < height * 0.5 {
            return Err(format!(
                "Expected a positive isolated singlet at {} ppm",
                pair.parent_ppm
            ));
        }
        let ratio = pair.abundance / (2. * (1. - pair.abundance));
        for y in &mut template {
            *y = y.max(0.) * ratio;
        }
        // Linear interpolation between adjacent bins preserves the area of
        // each copy, even when the splitting is not a multiple of the spacing.
        let origin = |side: i8, j: f64| {
            start + (pair.isotope_shift_hz + 0.5 * side as f64 * j) / (grid.step * mhz)
        };
        let sample = |x: f64| {
            let i = x.floor();
            let t = x - i;
            let value = |k: isize| template.get(k as usize).copied().unwrap_or(0.);
            value(i as isize) * (1. - t) + value(i as isize + 1) * t
        };
        let mut j = pair.j_hz;
        if pair.refine_hz > 0. {
            let side = pair.isolated_side;
            let outer = center + (origin(side, j) - start);
            let (lo, observed) = window(outer, RADIUS_HZ + pair.refine_hz / 2.).ok_or(
                "Isolated satellite window outside the trace. Set refine_hz to 0 to fix J",
            )?;
            let power = observed.iter().map(|y| y * y).sum::<f64>();
            // Reduction in squared error over a blank. The amplitude is
            // fixed by the parent and cannot shrink to fit a noise spike.
            let gain = |trial| {
                let offset = lo - origin(side, trial);
                observed
                    .iter()
                    .enumerate()
                    .map(|(k, &y)| {
                        let x = sample(k as f64 + offset);
                        x * (2. * y - x)
                    })
                    .sum::<f64>()
            };
            let mut best = gain(j);
            // Test half-bin shifts of the reference peak, then refine
            // within one coarse step at a tenth of that spacing.
            let steps = (pair.refine_hz / grid.hz).ceil() as isize;
            let spacing = pair.refine_hz / steps as f64;
            for (n, step) in [(steps, spacing), (10, spacing / 10.)] {
                let mid = j;
                for k in -n..=n {
                    let trial = (mid + k as f64 * step)
                        .clamp(pair.j_hz - pair.refine_hz, pair.j_hz + pair.refine_hz);
                    let score = gain(trial);
                    if score > best {
                        best = score;
                        j = trial;
                    }
                }
            }
            // Require the fixed-amplitude copy to explain 90% of the local
            // power. A narrow interfering peak can hide in that total, so
            // also reject residuals above half the expected peak height.
            let offset = lo - origin(side, j);
            if best <= 0.90 * power
                || observed
                    .iter()
                    .enumerate()
                    .any(|(k, &y)| (y - sample(k as f64 + offset)).abs() > 0.5 * height * ratio)
            {
                return Err(format!(
                    "No usable isolated satellite for {} ppm. Set refine_hz to 0 to fix J",
                    pair.parent_ppm
                ));
            }
        }
        for side in [-1, 1] {
            let offset = origin(side, j);
            if offset < 0. || offset + template.len() as f64 > trace.len() as f64 {
                return Err("Satellite template extends outside the ppm axis".into());
            }
            let first = offset.floor() as usize;
            let last = (offset.ceil() as usize) + template.len();
            for (k, y) in trace[first..last].iter_mut().enumerate() {
                *y += sample((first + k) as f64 - offset);
            }
        }
        couplings.push(j);
    }
    Ok((trace, couplings))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calibration_uses_only_the_isolated_side_and_preserves_area() {
        let mut pair: SatellitePair =
            serde_json::from_str(r#"{"parent_ppm":2.0,"j_hz":100.0,"isolated_side":1}"#).unwrap();
        assert_eq!(pair.abundance, 0.0107);
        assert_eq!(pair.isotope_shift_hz, 0.);
        assert_eq!(pair.refine_hz, 0.);
        pair.refine_hz = 3.;
        pair.isotope_shift_hz = -0.6;
        let target = 101.37;
        let ratio = pair.abundance / (2. * (1. - pair.abundance));
        let hz: Vec<_> = (-700..=700).map(|i| i as f64 / 10.).collect();
        let mut ppm: Vec<_> = hz.iter().map(|&t| 2. + t / 500.).collect();
        let peak = |x: f64| (-2. * x * x).exp();
        let expected: Vec<_> = hz
            .iter()
            .map(|&x| {
                let t = x - pair.isotope_shift_hz;
                ratio * (peak(t - target / 2.) + peak(t + target / 2.))
            })
            .collect();
        for side in [1, -1] {
            pair.isolated_side = side;
            let mut y: Vec<_> = hz
                .iter()
                .zip(&expected)
                .map(|(&x, s)| {
                    // A much stronger interfering line on the other side.
                    0.04 + x * 0.0003 + peak(x) + s + 0.7 * peak(x + side as f64 * 50.)
                })
                .collect();
            let (z, fitted) = satellite_trace(&[pair.clone()], &ppm, &y, 500.).unwrap();
            assert!((fitted[0] - target).abs() < 0.02, "{fitted:?}");
            assert!((z.iter().sum::<f64>() - expected.iter().sum::<f64>()).abs() < 1e-10);
            assert!(z.iter().zip(&expected).all(|(a, b)| (a - b).abs() < 0.0001));
            ppm.reverse();
            y.reverse();
            let (reversed, j) = satellite_trace(&[pair.clone()], &ppm, &y, 500.).unwrap();
            assert_eq!(j, fitted);
            assert!(
                reversed
                    .iter()
                    .rev()
                    .zip(z)
                    .all(|(a, b)| (a - b).abs() < 1e-10)
            );
            ppm.reverse();
        }
    }

    #[test]
    fn calibration_tolerates_linewidth_variation_but_rejects_contamination() {
        let mut pair = SatellitePair {
            parent_ppm: 0.,
            j_hz: 99.,
            isotope_shift_hz: 0.,
            abundance: 1. / 101.,
            refine_hz: 3.,
            isolated_side: 1,
        };
        let ppm: Vec<_> = (-1400..=1400).map(|i| i as f64 / 8000.).collect();
        let peak = |x: f64| (-2. * x * x).exp();
        let clean: Vec<_> = ppm
            .iter()
            .map(|p| {
                let x = p * 400.;
                // A 15% broader satellite with unchanged area.
                200. * peak(x) + peak((x - 50.) / 1.15) / 1.15
            })
            .collect();
        let run =
            |p: &SatellitePair, y: &[f64]| satellite_trace(std::slice::from_ref(p), &ppm, y, 400.);
        let (_, j) = run(&pair, &clean).unwrap();
        assert!((j[0] - 100.).abs() < 0.03);
        for (offset, height, width) in [(0., 6., 1.), (1.1, 1.5, 1.), (0.9, 1.1, 0.06)] {
            let mixed: Vec<_> = ppm
                .iter()
                .zip(&clean)
                .map(|(p, y)| y + height * peak((p * 400. - 50. - offset) / width))
                .collect();
            assert!(run(&pair, &mixed).unwrap_err().contains("refine_hz"));
            pair.refine_hz = 0.;
            assert_eq!(run(&pair, &mixed).unwrap().1, vec![99.]);
            pair.refine_hz = 3.;
        }
    }

    #[test]
    fn absent_reference_requires_fixed_j_and_duplicate_parents_are_rejected() {
        let mut p = SatellitePair {
            parent_ppm: 0.,
            j_hz: 80.,
            isotope_shift_hz: 0.,
            abundance: 0.01,
            refine_hz: 2.,
            isolated_side: -1,
        };
        let ppm: Vec<_> = (-300..=300).map(|i| i as f64 / 2000.).collect();
        let y: Vec<_> = ppm
            .iter()
            .map(|x| (-2. * (x * 400.).powi(2)).exp() + 0.0001 * (x * 9000.).cos())
            .collect();
        let run = |pairs: &[SatellitePair]| satellite_trace(pairs, &ppm, &y, 400.);
        assert!(run(&[p.clone()]).unwrap_err().contains("refine_hz"));
        p.refine_hz = 0.;
        assert_eq!(run(&[p.clone()]).unwrap().1, vec![80.]);
        for offset_hz in [0., 0.4, -2.] {
            let mut duplicate = p.clone();
            duplicate.parent_ppm += offset_hz / 400.;
            assert!(
                run(&[p.clone(), duplicate])
                    .unwrap_err()
                    .contains("Duplicate")
            );
        }
        p.isolated_side = 0;
        assert!(run(&[p]).is_err());
    }
}
