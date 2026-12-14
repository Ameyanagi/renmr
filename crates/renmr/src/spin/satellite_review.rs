//! Optional pre-fit review of three observed 1H singlets. No trace subtraction.
use super::{
    Multiplet,
    satellites::{RADIUS_HZ, carbon_13_abundance},
};
use crate::{Dataset, canonical_nucleus, process};

#[derive(Clone, Copy, Debug)]
pub struct SatelliteHint {
    /// Index of the observed strong singlet in the supplied groups.
    pub parent: usize,
    /// Index of the higher-ppm partner in the supplied groups.
    pub high: usize,
    /// Index of the lower-ppm partner in the supplied groups.
    pub low: usize,
    /// Measured separation, not a confirmed J.
    pub separation_hz: f64,
    /// Midpoint minus parent in Hz, positive toward higher ppm.
    pub midpoint_offset_hz: f64,
    /// Smaller of the two fixed-amplitude profile agreement fractions.
    /// A shape diagnostic, not a probability or an area.
    pub agreement: f64,
}

struct Profile {
    i: usize,
    y: Vec<f64>,
    power: f64,
    symmetric: bool,
    flat: bool,
}

/// Look for resolved, mutually consistent flank pairs. No inference about the
/// identity, purity or atom count of any of the three peaks is warranted.
pub fn check_satellites(data: &Dataset, groups: &[Multiplet]) -> Vec<SatelliteHint> {
    // As in detect::review, each flank is half the isotope population
    // relative to the remaining parent, not half the total concentration.
    const RATIO: f64 = carbon_13_abundance() / (2. * (1. - carbon_13_abundance()));
    let [axis] = data.axes.as_slice() else {
        return vec![];
    };
    let mhz = axis.frequency_mhz;
    let bin = axis.width_hz / axis.points as f64;
    if axis.width_hz < 100.
        || groups.len() < 3
        || canonical_nucleus(&axis.nucleus) != "1H"
        || axis.points != data.data.len()
        || process::phase_sensitive(data)
        || !(mhz > 0. && mhz.is_finite() && bin > 0. && bin <= 0.5)
    {
        return vec![];
    }
    let Some(q) = process::quality(data) else {
        return vec![];
    };
    let noise = data.data.iter().map(|z| z.re.abs()).fold(0., f64::max) / q.snr;
    let n = (RADIUS_HZ / bin).floor() as usize;
    let k = (0.6 / bin).round() as usize;
    // Difference of two uncorrelated, noise-only profiles has expected
    // power 2 N sigma². Use twice that as an allowance, not a probability.
    let allowance = 4. * noise * noise * (2 * n + 1) as f64;
    let profiles: Vec<_> = groups
        .iter()
        .enumerate()
        .filter_map(|(i, g)| {
            if g.label != "s"
                || g.additional_lines != 0
                || g.j_hz.is_some()
                || (g.ppm - g.interval_ppm[0]).min(g.interval_ppm[1] - g.ppm) * mhz < 2.5
                || groups
                    .iter()
                    .enumerate()
                    .any(|(j, a)| i != j && (a.ppm - g.ppm).abs() * mhz < RADIUS_HZ)
            {
                return None;
            }
            // Sample the actual profile at matched fractional-bin coordinates.
            let first = (axis.ppm(0) - g.ppm) / axis.step_ppm() - n as f64;
            if !(first >= 0. && first + 2. * n as f64 + 1. < axis.points as f64) {
                return None;
            }
            let a = first.floor() as usize;
            let mut y: Vec<_> = data.data[a..=a + 2 * n + 1]
                .windows(2)
                .map(|x| x[0].re + first.fract() * (x[1].re - x[0].re))
                .collect();
            // Fit the straight line through the two shoulder means, leaving
            // the actual group areas and their integration limits untouched.
            let left = y[..k].iter().sum::<f64>() / k as f64;
            let right = y[y.len() - k..].iter().sum::<f64>() / k as f64;
            let slope = (right - left) / (y.len() - k) as f64;
            for (j, v) in y.iter_mut().enumerate() {
                *v -= left + slope * (j as f64 - 0.5 * (k - 1) as f64);
            }
            let h = y[n];
            let width = y.iter().filter(|&&v| v > 0.5 * h).count();
            let power = y.iter().map(|x| x * x).sum::<f64>();
            let skew = y
                .iter()
                .zip(y.iter().rev())
                .map(|(x, b)| (x - b).powi(2))
                .sum::<f64>();
            if !(h > 10. * noise
                && width >= 3
                && (0.5 - 0.5 * bin..=2.5).contains(&(width as f64 * bin)))
                || y.iter().enumerate().any(|(j, &v)| {
                    v > 1.05 * h || j.abs_diff(n) as f64 > 1.5 * width as f64 && v > 0.22 * h
                })
            {
                return None;
            }
            // At one quarter of the FWHM a Gaussian or Lorentzian has
            // already dropped noticeably. Avoid flat-topped parent templates.
            let top = width as f64 * 0.25;
            let j = top as usize;
            let core = |r: usize| 0.5 * (y[n - r] + y[n + r]);
            let flat = core(j) + top.fract() * (core(j + 1) - core(j)) > 0.92 * h;
            Some(Profile {
                i,
                y,
                power,
                symmetric: skew <= 0.01 * power + allowance,
                flat,
            })
        })
        .collect();
    let mut hints = vec![];
    for p in profiles
        .iter()
        .filter(|p| p.y[n] * RATIO > 10. * noise && p.symmetric && !p.flat)
    {
        let mut matches = vec![];
        for x in &profiles {
            let offset = (groups[x.i].ppm - groups[p.i].ppm) * mhz;
            if !(46.0..=94.).contains(&offset.abs()) {
                continue;
            }
            // Same fixed natural-abundance template test as detect::review,
            // applied independently to both sides of the observed singlet.
            let mut err = 0.;
            let mut peak = 0_f64;
            for (&a, &b) in p.y.iter().zip(&x.y) {
                let residual = RATIO * a - b;
                err += residual * residual;
                peak = peak.max(residual.abs());
            }
            let agreement = 1. - err / (p.power * RATIO * RATIO).min(x.power);
            if agreement >= 0.80 {
                matches.push((x, offset, agreement, peak));
            }
        }
        // Decline competing partners before testing pair symmetry.
        matches.sort_by(|a, b| b.1.total_cmp(&a.1));
        let &[(high, u, a, ea), (low, v, b, eb)] = matches.as_slice() else {
            continue;
        };
        if !high.symmetric
            || !low.symmetric
            || a.min(b) < 0.90
            || ea.max(eb) > 0.22 * p.y[n] * RATIO
        {
            continue;
        }
        let separation_hz = u - v;
        let midpoint_offset_hz = 0.5 * (u + v);
        // Bracket zero and the post-fit detector's -0.002 ppm
        // assumption. Measure the actual midpoint from both picks.
        if (100.0..=180.).contains(&separation_hz)
            && (-0.003 * mhz - bin..=bin).contains(&midpoint_offset_hz)
        {
            // A contaminant can still hide under either matched flank.
            // Compare the two measured profiles, allowing independent noise.
            let difference = high
                .y
                .iter()
                .zip(&low.y)
                .map(|(v, w)| (v - w).powi(2))
                .sum::<f64>();
            if difference > (0.10 * RATIO).powi(2) * p.power + allowance {
                continue;
            }
            hints.push(SatelliteHint {
                parent: p.i,
                high: high.i,
                low: low.i,
                separation_hz,
                midpoint_offset_hz,
                agreement: a.min(b),
            });
        }
    }
    // A group cannot be attributed to two overlapping hypotheses.
    let mut uses = vec![0; groups.len()];
    for h in &hints {
        for i in [h.parent, h.high, h.low] {
            uses[i] += 1;
        }
    }
    hints.retain(|h| [h.parent, h.high, h.low].iter().all(|&i| uses[i] == 1));
    hints
}
