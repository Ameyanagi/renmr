//! Optional pre-fit review of three observed 1H groups. No trace subtraction.
use super::{
    Multiplet,
    satellites::{RADIUS_HZ, carbon_13_abundance},
};
use crate::{Dataset, canonical_nucleus, process};

#[derive(Clone, Copy, Debug)]
pub struct SatelliteHint {
    /// Index of the observed strong group in the supplied groups.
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
/// identity, purity or atom count of any of the three groups is warranted.
/// For a triplet or quartet, both outer lines on a flank can be absent
/// from the picks. The trace must still support the complete pattern.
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
    let sample = |ppm: f64, n: usize| {
        // Sample the actual profile at matched fractional-bin coordinates.
        let first = (axis.ppm(0) - ppm) / axis.step_ppm() - n as f64;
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
        Some(y)
    };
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
            let y = sample(g.ppm, n)?;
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
    // First-order flanks can have unpicked outer lines. The center is
    // preserved only for a missing symmetric pair (t -> s or q -> d).
    // Compare the entire profile, including the putative missing wings.
    for (i, g) in groups.iter().enumerate() {
        let (count, partial) = match g.label.as_str() {
            "d" => (2, ""),
            "t" => (3, "s"),
            "q" => (4, "d"),
            _ => continue,
        };
        let Some(j) = g.j_hz.filter(|j| (5.0..=20.).contains(j)) else {
            continue;
        };
        let span = 0.5 * (count - 1) as f64 * j;
        let n = ((span + RADIUS_HZ) / bin).floor() as usize;
        let clean = |index: usize, margin: f64| {
            let a = &groups[index];
            a.additional_lines == 0
                && (a.ppm - a.interval_ppm[0]).min(a.interval_ppm[1] - a.ppm) * mhz >= margin + 2.5
                && groups.iter().enumerate().all(|(other, b)| {
                    index == other || (a.ppm - b.ppm).abs() * mhz > span + RADIUS_HZ
                })
        };
        if !clean(i, span) {
            continue;
        }
        let Some(mut p) = sample(g.ppm, n) else {
            continue;
        };
        p.iter_mut().for_each(|v| *v *= RATIO);
        let energy = |y: &[f64]| y.iter().map(|a| a * a).sum::<f64>();
        let power = energy(&p);
        let height = p.iter().copied().fold(0., f64::max);
        let skew = p
            .iter()
            .zip(p.iter().rev())
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>();
        let lines: Vec<_> = (0..count)
            .map(|r| (n as f64 + (r as f64 * j - span) / bin).round() as usize)
            .collect();
        let leg = (1.5 / bin).round() as usize;
        // Narrow, resolved maxima at the expected offsets, including the
        // outermost components even when absent from the pick list.
        let complete = |y: &[f64]| {
            lines.iter().all(|&t| {
                let h = y[t];
                h > 10. * noise
                    && y[t - leg].max(y[t + leg]) < 0.55 * h
                    && y[t - 1] + y[t + 1] > h
                    && y[t - 1].max(y[t + 1]) < 1.2 * h
                    && y[t - 2].max(y[t + 2]) < h
            })
        };
        if !complete(&p) || skew > 0.025 * power {
            continue;
        }
        let mut matches = Vec::new();
        for (k, x) in groups.iter().enumerate() {
            let offset = (x.ppm - g.ppm) * mhz;
            if !(46.0..=94.).contains(&offset.abs())
                || offset.abs() <= 2. * (span + RADIUS_HZ)
                || !(x.label == g.label || x.label == partial)
                || !clean(k, if x.label == g.label { span } else { span - j })
                || x.j_hz.is_some_and(|v| (v - j).abs() > bin.max(0.15))
            {
                continue;
            }
            let Some(y) = sample(x.ppm, n) else {
                continue;
            };
            let mut peak = 0_f64;
            let mut error = 0.;
            for (a, b) in p.iter().zip(&y) {
                let e = (a - b).abs();
                peak = peak.max(e);
                error += e * e;
            }
            let agreement = 1. - error / power.min(energy(&y));
            if agreement >= 0.8 {
                matches.push((k, offset, y, agreement, peak));
            }
        }
        matches.sort_by(|a, b| b.1.total_cmp(&a.1));
        let [(high, u, a, ha, ea), (low, v, b, hb, eb)] = matches.as_slice() else {
            continue;
        };
        let separation_hz = u - v;
        let midpoint_offset_hz = 0.5 * (u + v);
        // Check the local prominence of residual peaks off the
        // expected cores. A small extra line can be hidden in the total
        // squared error of an otherwise convincing multiplet.
        let extra = |y: &[f64]| {
            let residual = |t: usize| y[t] - p[t];
            (leg..y.len() - leg).any(|t| {
                lines.iter().all(|&c| t.abs_diff(c) * 2 > leg)
                    && residual(t) - residual(t - leg).max(residual(t + leg)) > 0.10 * height
            })
        };
        if !(100.0..=180.).contains(&separation_hz)
            || !(-0.003 * mhz - bin..=bin).contains(&midpoint_offset_hz)
            || ha.min(*hb) < 0.9
            || ea.max(*eb) > 0.22 * height
            || !complete(a)
            || !complete(b)
            || extra(a)
            || extra(b)
            || lines.iter().any(|&t| {
                (a[t] - b[t]).abs() > 0.15 * p[t]
                    || (a[t] - p[t]).abs().max((b[t] - p[t]).abs()) > 0.25 * p[t]
            })
        {
            continue;
        }
        // Retain component-by-component height checks above even where
        // the two resolved flanks show different dispersive tails.
        let difference = a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>();
        if difference <= 0.10 * power {
            hints.push(SatelliteHint {
                parent: i,
                high: *high,
                low: *low,
                separation_hz,
                midpoint_offset_hz,
                agreement: ha.min(*hb),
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
