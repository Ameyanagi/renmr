//! Optional evidence for a proton reference on a processed 1D spectrum.

use super::Peak;
use crate::{C, Dataset};

#[derive(Clone, Debug)]
pub struct ProtonReference {
    pub standard: &'static str,
    /// Candidate singlet on the displayed axis.
    pub observed_ppm: f64,
    pub target_ppm: f64,
    /// Add this value to the displayed shifts if the standard is confirmed.
    pub offset_ppm: f64,
    /// Both carbon satellite test centers, then the three propyl group
    /// centers (DSS) or two silicon satellites and solvent center (TMS).
    /// All positions use the displayed axis.
    pub evidence_ppm: Vec<f64>,
    pub reason: &'static str,
}

/// Suggest a zero reference only when supported by independent features.
/// Confirm the sample contains the standard before applying a shift. A
/// silane or another analyte can mimic a standard. No water peak is used.
///
/// A previous automatic TMS correction suppresses suggestions. A manual
/// shift alone has no marker in [Dataset], so callers should also skip
/// this check when the user has already set a reference.
pub fn proton_reference(trace: &Dataset) -> Option<ProtonReference> {
    let [axis] = trace.axes.as_slice() else {
        return None;
    };
    let mhz = axis.frequency_mhz;
    let bin = axis.step_ppm() * mhz;
    if !trace.processed
        || trace.assumed_tms_ppm.is_some()
        || trace.data.len() != axis.points
        || crate::canonical_nucleus(&axis.nucleus) != "1H"
        || super::phase_sensitive(trace)
        || !(mhz > 0. && bin > 0. && bin <= 0.45)
    {
        return None;
    }
    let solvent = crate::reference::solvent_key(&trace.solvent);
    let solvent_ppm = match solvent.as_str() {
        "d2o" => None,
        "cdcl3" => Some(7.26),
        "dmsod6" => Some(2.50),
        "cd3od" => Some(3.31),
        "acetoned6" => Some(2.05),
        _ => return None,
    };
    let snr = super::quality(trace)?.snr;
    if snr == 0. {
        return None;
    }
    let noise = trace.data.iter().map(|z| z.re).fold(0., f64::max) / snr;
    let peaks = super::peaks(trace, 5. / snr);
    let limit = if solvent_ppm.is_none() { 0.25 } else { 0.10 };
    let mut near = peaks.iter().filter(|p| p.ppm.abs() <= limit);
    let parent = near.next()?;
    let (p, h) = (parent.ppm, parent.height);
    if p.abs() < 0.005
        || h < 400. * noise
        || near.any(|q| q.height > 0.15 * h && (q.ppm - p).abs() * mhz >= 1.5)
        || axis.ppm(0) < p + 65. / mhz
        || axis.ppm(axis.points - 1) > p - 65. / mhz
    {
        return None;
    }
    let y = &trace.data;
    if !(0.3_f64.max(2. * bin)..=3.5).contains(&width_hz(y, parent, bin)?) {
        return None;
    }

    // Empirical silyl methyl fingerprint on the development spectra.
    // Test a fixed 118.4 Hz pair with a small isotope shift. No search
    // for a convenient J, and no requirement that weak wings be picked.
    let dot = |a: &[f64; 33], b: &[f64; 33]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let main = template(trace, p)?;
    let norm = dot(&main, &main);
    let mut evidence_ppm = vec![p - 0.0017 - 59.2 / mhz, p - 0.0017 + 59.2 / mhz];
    let mut scales = [0.; 2];
    for (&center, scale) in evidence_ppm.iter().zip(&mut scales) {
        let wing = template(trace, center)?;
        let matched = dot(&main, &wing);
        *scale = matched / norm;
        if !(*scale > 0.0025 && *scale < 0.008 && matched > 0.6 * (norm * dot(&wing, &wing)).sqrt())
        {
            return None;
        }
    }
    if scales[0].min(scales[1]) <= 0.55 * scales[0].max(scales[1]) {
        return None;
    }

    let prominent = |q: &Peak| {
        let r = (2.5 / bin).round() as usize;
        let i = q.index;
        let bottom = |v: &[C]| v.iter().map(|a| a.re).fold(f64::INFINITY, f64::min);
        i >= r
            && i + r < y.len()
            && q.height - bottom(&y[i - r..i]).max(bottom(&y[i + 1..=i + r]))
                > (0.004 * h).max(3. * noise).max(0.15 * q.height)
    };
    let (standard, reason) = if let Some(target) = solvent_ppm {
        // Require resolved silicon satellites and a second check from
        // the declared nonaqueous solvent on the proposed scale.
        let side = |offset: f64| {
            peaks.iter().find(|q| {
                q.ppm.abs() <= limit
                    && ((q.ppm - p) * mhz - offset).abs() < 0.45
                    && q.height > 0.01 * h
                    && q.height < 0.08 * h
                    && prominent(q)
            })
        };
        let (a, b) = (side(-3.25)?, side(3.25)?);
        if (a.ppm + b.ppm - 2. * p).abs() * mhz > 0.45
            || a.height.min(b.height) < 0.4 * a.height.max(b.height)
        {
            return None;
        }
        let candidates: Vec<_> = peaks
            .iter()
            .filter(|q| (q.ppm - p - target).abs() < 0.04 && q.height >= 50. * noise)
            .take(20)
            .collect();
        let center = *candidates.first()?;
        if (center.ppm - p - target).abs() > 0.02 {
            return None;
        }
        let mut lines: Vec<_> = candidates
            .into_iter()
            .filter(|q| (q.ppm - center.ppm).abs() < 0.02 && q.height > 0.2 * center.height)
            .collect();
        if solvent == "cdcl3" {
            let w = width_hz(y, center, bin)?;
            if lines.len() != 1 || w <= 0.35 || w >= 3.5 {
                return None;
            }
        } else {
            let n = lines.len();
            if !matches!(n, 3 | 5) {
                return None;
            }
            lines.sort_by(|a, b| a.ppm.total_cmp(&b.ppm));
            let gap = (lines[n - 1].ppm - lines[0].ppm) * mhz / (n - 1) as f64;
            if lines[n / 2].index != center.index
                || gap <= 1.
                || gap >= 3.
                || lines
                    .windows(2)
                    .any(|v| ((v[1].ppm - v[0].ppm) * mhz - gap).abs() >= 0.18 * gap)
                || lines
                    .iter()
                    .zip(lines.iter().rev())
                    .any(|(a, b)| a.height <= 0.5 * b.height)
            {
                return None;
            }
        }
        evidence_ppm.extend([a.ppm, b.ppm, center.ppm]);
        (
            "TMS candidate",
            "Carbon and silicon satellites with a compatible solvent line. Confirm TMS was added. Other silanes may mimic it.",
        )
    } else {
        // The DSS propyl chain offers two terminal groups with comparable
        // integrated areas and a third group sharing their splittings.
        let first = terminals(trace, &peaks, parent, 0.48, 0.75);
        let second = terminals(trace, &peaks, parent, 2.75, 3.05);
        let pairs = first
            .iter()
            .flat_map(|a| second.iter().map(move |b| [a, b]))
            .filter(|[a, b]| {
                a.fraction.min(b.fraction) >= 0.6 * a.fraction.max(b.fraction)
                    && (a.j - b.j).abs() <= 1.2
            });
        // Extra picked lines can support several versions of a triple.
        // Refuse distinct alternative centers, even if one scores better.
        let [a, b] = pairs.clone().max_by(|a, b| {
            a[0].height
                .total_cmp(&b[0].height)
                .then(a[1].height.total_cmp(&b[1].height))
        })?;
        for i in 0..2 {
            let centers = pairs.clone().map(|v| v[i].ppm);
            if (centers.clone().fold(f64::NEG_INFINITY, f64::max)
                - centers.fold(f64::INFINITY, f64::min))
                * mhz
                > 2.
            {
                return None;
            }
        }
        let j = (a.j + b.j) * 0.5;
        let inner: Vec<_> = peaks
            .iter()
            .filter(|q| {
                q.ppm - p > 1.60
                    && q.ppm - p < 1.90
                    && q.height > 0.006 * h
                    && q.height < 0.14 * h
                    && prominent(q)
            })
            .collect();
        let middle = inner.iter().find(|m| {
            m.ppm - p > 1.65
                && m.ppm - p < 1.85
                && [-2., -1., 1., 2.]
                    .into_iter()
                    .filter(|k| {
                        inner
                            .iter()
                            .any(|q| ((q.ppm - m.ppm) * mhz - k * j).abs() < 1.4)
                    })
                    .count()
                    >= 3
        })?;
        evidence_ppm.extend([a.ppm, middle.ppm, b.ppm]);
        (
            "DSS candidate",
            "Carbon satellites and three compatible propyl groups. Confirm DSS was added. Similar signals can mimic the pattern.",
        )
    };
    Some(ProtonReference {
        standard,
        observed_ppm: p,
        target_ppm: 0.,
        offset_ppm: -p,
        evidence_ppm,
        reason,
    })
}

fn width_hz(y: &[C], peak: &Peak, bin: f64) -> Option<f64> {
    let i = peak.index;
    let half = y[i].re * 0.5;
    let a = (0..i).rev().find(|&k| y[k].re <= half)?;
    let b = (i + 1..y.len()).find(|&k| y[k].re <= half)?;
    let edge = |k: usize, j: usize| (half - y[k].re) / (y[j].re - y[k].re);
    Some(((b - a) as f64 - edge(a, a + 1) - edge(b, b - 1)) * bin)
}

fn template(trace: &Dataset, center: f64) -> Option<[f64; 33]> {
    let axis = &trace.axes[0];
    let bin = axis.step_ppm() * axis.frequency_mhz;
    let origin = (axis.ppm(0) - center) / axis.step_ppm();
    let mut v = [0.; 33];
    let mut sum = 0.;
    let mut moment = 0.;
    for (i, z) in v.iter_mut().enumerate() {
        let t = i as f64 - 16.;
        let x = origin + 0.25 * t / bin;
        if x < 0. {
            return None;
        }
        let j = x.floor() as usize;
        let pair = trace.data.get(j..=j + 1)?;
        *z = pair[0].re + x.fract() * (pair[1].re - pair[0].re);
        sum += *z;
        moment += t * *z;
    }
    // Subtract the least-squares line on -16..=16 (sum t² = 2992).
    for (i, z) in v.iter_mut().enumerate() {
        *z -= sum / 33. + (i as f64 - 16.) * moment / 2992.;
    }
    Some(v)
}

#[derive(Clone, Copy)]
struct Terminal {
    ppm: f64,
    j: f64,
    fraction: f64,
    height: f64,
}

// A 2H terminal group should carry about two ninths of the parent
// area. Allow relaxation and limited resolution to alter the ratio.
fn terminals(trace: &Dataset, peaks: &[Peak], parent: &Peak, lo: f64, hi: f64) -> Vec<Terminal> {
    let y = &trace.data;
    let axis = &trace.axes[0];
    let (p, h) = (parent.ppm, parent.height);
    let mhz = axis.frequency_mhz;
    let bin = axis.step_ppm() * mhz;
    let window = |ppm: f64, hz: f64| {
        let at = (axis.ppm(0) - ppm) / axis.step_ppm();
        let start = (at - hz / bin).ceil() as usize;
        let end = (at + hz / bin).floor() as usize;
        &y[start.min(y.len())..(end + 1).min(y.len())]
    };
    let sum = |z: &[C]| z.iter().map(|v| v.re).sum::<f64>();
    let area = sum(window(p, 10.));

    let lines: Vec<_> = peaks
        .iter()
        .filter(|q| {
            q.ppm - p > lo - 0.04
                && q.ppm - p < hi + 0.04
                && (0.015 * h..=0.18 * h).contains(&q.height)
        })
        .take(24)
        .collect();
    let mut groups = vec![];
    for &m in &lines {
        if !(lo..=hi).contains(&(m.ppm - p)) {
            continue;
        }
        let outer = |sign: f64| {
            lines
                .iter()
                .copied()
                .filter(move |q| (7.0..=10.).contains(&((q.ppm - m.ppm) * mhz * sign)))
        };
        for a in outer(-1.) {
            for b in outer(1.) {
                let j = (b.ppm - a.ppm) * mhz * 0.5;
                let ratio = 2. * m.height / (a.height + b.height);
                if (a.ppm + b.ppm - 2. * m.ppm).abs() * mhz > 1.
                    || a.height.min(b.height) < 0.6 * a.height.max(b.height)
                    || !(0.55..=2.5).contains(&ratio)
                {
                    continue;
                }
                let part = window(m.ppm, j + 5.);
                let fraction = sum(part) / area;
                if !(0.13..=0.4).contains(&fraction)
                    || part
                        .iter()
                        .any(|z| z.re > 1.4 * a.height.max(m.height).max(b.height))
                {
                    continue;
                }
                if [a, b].iter().any(|q| {
                    y[m.index.min(q.index) + 1..m.index.max(q.index)]
                        .iter()
                        .all(|z| z.re > 0.8 * q.height.min(m.height))
                }) {
                    continue;
                }
                groups.push(Terminal {
                    ppm: m.ppm,
                    j,
                    fraction,
                    height: a.height.min(m.height).min(b.height),
                });
            }
        }
    }
    groups
}
