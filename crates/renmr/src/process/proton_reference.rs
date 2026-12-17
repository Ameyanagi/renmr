//! Optional evidence for a proton reference on a processed 1D spectrum.

use super::Peak;
use crate::{C, Dataset};

/// Internal zero standard explicitly identified by the sample preparation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProtonStandard {
    Dss,
    Tms,
}

enum Evidence {
    Automatic,
    Review,
    Declared(ProtonStandard),
}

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
    /// All positions use the displayed axis. Empty if an explicit declaration
    /// supplied the standard identity instead of satellite evidence.
    pub evidence_ppm: Vec<f64>,
    pub reason: &'static str,
}

/// Suggest a zero reference only when supported by independent features.
/// Check the sample preparation before relying on a proposed or automatic
/// shift. Another silane or analyte can mimic a standard. No water peak is used.
///
/// A previous automatic correction suppresses suggestions. A manual
/// shift alone has no marker in [Dataset], so callers should also skip
/// this check when the user has already set a reference.
pub fn proton_reference(trace: &Dataset) -> Option<ProtonReference> {
    detect(trace, Evidence::Review)
}

/// Locate a documented internal standard in a processed 1D proton spectrum.
/// Use only when the experiment specifies the standard. A narrow isolated
/// line alone cannot establish its identity. Does not change the axis.
/// Accepts DSS in D₂O and TMS in CDCl₃, DMSO-d₆, CD₃OD or acetone-d₆.
/// Skips offsets below 0.005 ppm and traces already marked as referenced.
/// Callers must skip manually referenced data, as with [proton_reference].
pub fn declared_proton_reference(
    trace: &Dataset,
    standard: ProtonStandard,
) -> Option<ProtonReference> {
    detect(trace, Evidence::Declared(standard))
}

fn detect(trace: &Dataset, evidence: Evidence) -> Option<ProtonReference> {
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
    if let Evidence::Declared(standard) = evidence {
        let name = match (standard, solvent_ppm) {
            (ProtonStandard::Dss, None) => "DSS",
            (ProtonStandard::Tms, Some(_)) => "TMS",
            _ => return None,
        };
        // The sample declaration replaces the isotope fingerprint, never
        // the requirement for a distinct, well-resolved peak on this trace.
        if h < 25. * noise {
            return None;
        }
        return Some(ProtonReference {
            standard: name,
            observed_ppm: p,
            target_ppm: 0.,
            offset_ppm: -p,
            evidence_ppm: Vec::new(),
            reason: "Isolated line near zero. Standard identity supplied by the sample preparation.",
        });
    }
    if h < 400. * noise && (!matches!(evidence, Evidence::Review) || solvent_ppm.is_some()) {
        return None;
    }

    // Empirical silyl methyl fingerprint on the development spectra.
    // Test a fixed 118.4 Hz pair with a small isotope shift. No search
    // for a convenient J, and no requirement that weak wings be picked.
    let dot = |a: &[f64; 33], b: &[f64; 33]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let main = template(trace, p)?;
    let norm = dot(&main, &main);
    let mut evidence_ppm = vec![p - 0.0017 - 59.2 / mhz, p - 0.0017 + 59.2 / mhz];
    if h < 400. * noise {
        // Below this SNR a 0.5% carbon satellite is under two noise SDs
        // high. Only for DSS, ask for all eleven propyl features instead.
        // Do not accept clipped or artificially quiet satellite windows.
        if 0.005 * norm.sqrt() >= 3. * noise {
            return None;
        }
        let mut plausible_wings = true;
        for &center in &evidence_ppm {
            let wing = template(trace, center)?;
            if dot(&wing, &wing) < 33. * (0.5 * noise).powi(2) {
                return None;
            }
            plausible_wings &= (0.0025..0.008).contains(&(dot(&main, &wing) / norm));
        }
        // At 300:1 SNR, a 1% propyl line is only three noise SDs high.
        // Allow one SD above the profile ceiling only when both fixed
        // isotope positions corroborate it. This branch is review only.
        let slack = if plausible_wings { noise / h } else { 0. };
        // Empirical line heights relative to the parent, projected on its
        // detrended shape. Use one profile across all three groups,
        // either resolved DSS or the ideal binomial limit. The middle
        // spacing is the mean of the two ends.
        'profile: for patterns in [
            [
                &[0.05, 0.03, 0.05][..],
                &[0.013, 0.010, 0.035, 0.010, 0.013][..],
                &[0.06, 0.05, 0.06][..],
            ],
            [
                &[1. / 18., 1. / 9., 1. / 18.][..],
                &[1. / 72., 1. / 18., 1. / 12., 1. / 18., 1. / 72.][..],
                &[1. / 18., 1. / 9., 1. / 18.][..],
            ],
        ] {
            evidence_ppm.truncate(2);
            let mut min_scale = f64::INFINITY;
            let mut max_scale: f64 = 0.;
            for ((shift, j), pattern) in [(0.625, 8.5), (1.755, 8.25), (2.910, 8.)]
                .into_iter()
                .zip(patterns)
            {
                let mut found: Option<f64> = None;
                'candidate: for q in peaks
                    .iter()
                    .filter(|q| (q.ppm - p - shift).abs() < 0.03 && q.height < 0.15 * h)
                {
                    let middle = pattern.len() / 2;
                    let mut lo = f64::INFINITY;
                    let mut hi = 0.0_f64;
                    for (i, a) in pattern.iter().enumerate() {
                        let ppm = q.ppm + (i as f64 - middle as f64) * j / mhz;
                        let height = dot(&main, &template(trace, ppm)?) / norm;
                        if height * h < 2.5 * noise || height > 1.5 * a + slack {
                            continue 'candidate;
                        }
                        lo = lo.min(height / a);
                        hi = hi.max(height / a);
                    }
                    if lo < 0.5 || lo < 0.4 * hi {
                        continue;
                    }
                    if let Some(prev) = found {
                        if (q.ppm - prev).abs() * mhz > 2. {
                            return None;
                        }
                        continue;
                    }
                    min_scale = min_scale.min(lo);
                    max_scale = max_scale.max(hi);
                    found = Some(q.ppm);
                }
                let Some(center) = found else {
                    continue 'profile;
                };
                evidence_ppm.push(center);
            }
            if min_scale < 0.4 * max_scale {
                continue;
            }
            return Some(ProtonReference {
                standard: "DSS candidate",
                observed_ppm: p,
                target_ppm: 0.,
                offset_ppm: -p,
                evidence_ppm,
                reason: "Three split propyl groups at compatible strengths. Carbon satellites are below reliable detection. Confirm DSS was added.",
            });
        }
        return None;
    }
    let mut clear_wings = true;
    let mut scales = [0.; 2];
    for (&center, scale) in evidence_ppm.iter().zip(&mut scales) {
        let wing = template(trace, center)?;
        let matched = dot(&main, &wing);
        *scale = matched / norm;
        let projection = (norm * dot(&wing, &wing)).sqrt();
        clear_wings &= (0.004..0.0065).contains(scale) && matched > 0.9 * projection;
        if !(*scale > 0.0025 && *scale < 0.008 && matched > 0.6 * projection) {
            return None;
        }
    }
    if scales[0].min(scales[1]) <= 0.55 * scales[0].max(scales[1]) {
        return None;
    }

    // Residual protons on deuterated propyl groups can leave very weak
    // bands instead of the ordinary triplet, quintet, triplet pattern.
    // Require high-SNR carbon satellites and independent evidence in all
    // three fixed bands. Do not slide a template onto unrelated maxima.
    if solvent_ppm.is_none() && clear_wings && h >= 5000. * noise {
        let radius = (5. / bin).ceil() as usize;
        let flank = (7. / bin).ceil() as usize;
        let methyl = y[parent.index - radius..=parent.index + radius]
            .iter()
            .map(|v| v.re)
            .sum::<f64>();
        let positions = [p + 0.58, p + 1.715, p + 2.88];
        let bands = positions.map(|ppm| {
            let i = ((axis.ppm(0) - ppm) / axis.step_ppm()).round() as usize;
            if i < 3 * flank || i + 3 * flank >= y.len() {
                return (0., 0.);
            }
            let mut edges: Vec<_> = y[i - 3 * flank..i - flank]
                .iter()
                .chain(&y[i + flank + 1..=i + 3 * flank])
                .map(|z| z.re)
                .collect();
            let mid = edges.len() / 2;
            let base = *edges.select_nth_unstable_by(mid, f64::total_cmp).1;
            let signal = y[i - radius..=i + radius].iter().map(|z| z.re - base);
            (
                signal.clone().sum::<f64>() / methyl,
                signal.fold(0., f64::max),
            )
        });
        let [(a, ha), (b, hb), (c, hc)] = bands;
        if (0.0005..0.003).contains(&a)
            && (0.001..0.005).contains(&b)
            && (0.0001..0.001).contains(&c)
            && (1.1..3.).contains(&(b / a))
            && ha.min(hb).min(hc) >= 3. * noise
            && a.min(b).min(c) * methyl > (2 * radius + 1) as f64 * noise
            && ha.max(hb).max(hc) < 0.002 * h
        {
            evidence_ppm.extend(positions);
            return Some(ProtonReference {
                standard: "DSS candidate",
                observed_ppm: p,
                target_ppm: 0.,
                offset_ppm: -p,
                evidence_ppm,
                reason: "Carbon satellites and three weak bands compatible with a deuterated DSS standard. Confirm the sample preparation.",
            });
        }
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
        // Require paired silicon features and a second check from
        // the declared nonaqueous solvent on the proposed scale.
        let side = |offset: f64| {
            peaks.iter().find(|q| {
                q.ppm.abs() <= limit
                    && ((q.ppm - p) * mhz - offset).abs() < 0.45
                    && q.height > 0.01 * h
                    && q.height < 0.08 * h
                    // The flanks of an intense singlet can leave two
                    // matched silicon maxima with very little prominence.
                    // In CDCl₃ the independent single solvent line below
                    // also has to pass its narrow-line and isolation tests.
                    && (solvent == "cdcl3" || prominent(q))
            })
        };
        let silicon = if let (Some(a), Some(b)) = (side(-3.25), side(3.25)) {
            if (a.ppm + b.ppm - 2. * p).abs() * mhz > 0.45
                || a.height.min(b.height) < 0.4 * a.height.max(b.height)
            {
                return None;
            }
            [a.ppm, b.ppm]
        } else if solvent == "cdcl3" && clear_wings {
            // A broadened methyl line can leave two shoulders with only
            // one resolved maximum. The fixed 0.25 Hz template samples
            // ±3.25 Hz at 3 and 29. A linear baseline cancels in the
            // contrast to the flanks 0.75 Hz away on each side.
            let [a, b] = [3, 29].map(|i| main[i] - 0.5 * (main[i - 3] + main[i + 3]));
            let positions = [p - 3.25 / mhz, p + 3.25 / mhz];
            let [l, r] =
                positions.map(|ppm| y[((axis.ppm(0) - ppm) / axis.step_ppm()).round() as usize].re);
            if a.min(b) < (5. * noise).max(0.004 * h).max(0.45 * a.max(b))
                || a.max(b) > 0.03 * h
                || l.min(r) < (0.012 * h).max(0.5 * l.max(r))
                || l.max(r) > 0.10 * h
            {
                return None;
            }
            positions
        } else {
            return None;
        };
        let candidates: Vec<_> = peaks
            .iter()
            .filter(|q| (q.ppm - p - target).abs() < 0.04 && q.height >= 50. * noise)
            .take(20)
            .collect();
        let center = *candidates.first()?;
        if solvent != "cdcl3" && (center.ppm - p - target).abs() > 0.02 {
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
        evidence_ppm.extend(silicon);
        evidence_ppm.push(center.ppm);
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

/// Use the existing near-zero CDCl₃ check for small offsets. For larger
/// offsets and aqueous samples, require the independent standard fingerprint.
/// Leave other solvents for explicit review.
pub(super) fn automatic(trace: &Dataset) -> Option<(&'static str, f64)> {
    if trace.axes[0].nucleus != "1H" || super::phase_sensitive(trace) {
        return None;
    }
    let solvent = crate::reference::solvent_key(&trace.solvent);
    if solvent == "cdcl3" {
        let peaks = super::peaks(trace, 0.01);
        let mut nearby = peaks.iter().filter(|p| p.ppm.abs() < 0.05);
        if let Some(p) = nearby.next()
            && p.ppm.abs() < 0.02
            && nearby.next().is_none()
            && peaks.iter().any(|q| (q.ppm - p.ppm - 7.26).abs() < 0.04)
        {
            return Some(("TMS", p.ppm));
        }
    } else if solvent != "d2o" {
        return None;
    }
    // The propyl-only fallback is for manual review. Automatic shifts
    // still require carbon satellites on the recorded trace.
    let candidate = detect(trace, Evidence::Automatic)?;
    Some((
        if solvent == "d2o" { "DSS" } else { "TMS" },
        candidate.observed_ppm,
    ))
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
