//! Independent checks on uncertain proton phase estimates. Examine complex
//! line centers and the absorption channel before baseline correction.
use super::{baseline::median, phase::wrap, refine};
use crate::C;
use std::f64::consts::TAU;

struct Absorption {
    trough: usize,
    depth: f64,
    negative_power: f64,
    real_power: f64,
}

fn absorption(data: &[C], [a, b]: [f64; 2], excluded: std::ops::Range<usize>) -> Absorption {
    let mut trial = data.to_vec();
    super::rotate(&mut trial, a, b);
    let mut sample: Vec<_> = trial
        .iter()
        .step_by(data.len().div_ceil(8192))
        .map(|z| z.re)
        .collect();
    let background = median(&mut sample);
    let mut result = Absorption {
        trough: 0,
        depth: 0.,
        negative_power: 0.,
        real_power: 0.,
    };
    let mut max = 0f64;
    for (i, z) in trial.iter().enumerate() {
        if excluded.contains(&i) {
            continue;
        }
        let y = z.re - background;
        if -y > result.depth {
            result.depth = -y;
            result.trough = i;
        }
        max = max.max(y.abs());
        result.negative_power += y.min(0.).powi(2);
        result.real_power += y * y;
    }
    if max > 0. {
        result.depth /= max;
    }
    result
}

/// Center the magnitude maximum after removing a local linear background
/// from both channels. Return a fractional bin and the corrective angle.
fn anchor(window: &[C], step_hz: f64) -> Option<(f64, f64)> {
    let r = window.len() / 2;
    let edge = (8. / step_hz).ceil() as usize;
    let mut sum = C::ZERO;
    let mut trend = C::ZERO;
    let mut norm = 0.;
    for k in edge..=r {
        sum += window[r + k] + window[r - k];
        trend += (window[r + k] - window[r - k]) * k as f64;
        norm += 2. * (k as f64).powi(2);
    }
    let mean = sum / (2 * (r + 1 - edge)) as f64;
    let slope = trend / norm;
    let clean = |i: usize| window[i] - mean - slope * (i as f64 - r as f64);
    let amp = |i| clean(i).norm();
    let i = (r - 2..=r + 2).max_by(|&i, &j| amp(i).total_cmp(&amp(j)))?;
    let height = amp(i);
    if height < 0.5 * window[r].norm() {
        return None;
    }
    let mut tails: Vec<_> = (edge..=r).flat_map(|k| [amp(r - k), amp(r + k)]).collect();
    if median(&mut tails) > 0.1 * height {
        return None;
    }
    let delta = refine(amp(i - 1), height, amp(i + 1));
    if delta.abs() > 0.6 {
        return None;
    }
    // Average a fixed 1.6 Hz interval symmetrically about the sub-bin peak.
    let center = i as f64 + delta;
    let central: C = (-8..=8)
        .map(|k| {
            let x = center + k as f64 * 0.1 / step_hz;
            let j = x.floor() as usize;
            clean(j) * (1. - x.fract()) + clean(j + 1) * x.fract()
        })
        .sum();
    Some((center - r as f64, -central.arg()))
}

/// A weakly supported wing estimate can be useful when the strongest
/// negative lobe is dispersive. A carrier spike or inverted peak alone must
/// never trigger a correction.
pub(super) fn supports_wings(
    data: &[C],
    width_hz: f64,
    original: [f64; 2],
    wings: [f64; 2],
) -> bool {
    let n = data.len();
    let before = absorption(data, original, 0..0);
    if before.depth <= 0.1 || before.trough.abs_diff(n / 2) <= 4 {
        return false;
    }
    let after = absorption(data, wings, 0..0);
    if after.depth >= 0.5 * before.depth
        || after.negative_power >= 0.5 * before.negative_power
        || after.real_power < 0.7 * before.real_power
    {
        return false;
    }
    // Check the peak responsible, independently of the far-wing fit.
    let step_hz = width_hz / n as f64;
    let radius = (10. / step_hz) as usize;
    let t = before.trough;
    if radius < 10 || radius >= t.min(n - 1 - t) {
        return false;
    }
    let i = (t - radius..=t + radius)
        .max_by(|&i, &j| data[i].norm_sqr().total_cmp(&data[j].norm_sqr()))
        .unwrap();
    if i.abs_diff(t) < 2 || radius >= i.min(n - 1 - i) {
        return false;
    }
    let Some((shift, angle)) = anchor(&data[i - radius..=i + radius], step_hz) else {
        return false;
    };
    let x = (i as f64 + shift) / n as f64 - 0.5;
    let error = |[a, b]: [f64; 2]| wrap(angle - a - x * b, TAU).abs();
    error(wings) < 30f64.to_radians() && error(original) - error(wings) > 10f64.to_radians()
}

/// Selective irradiation can produce a large inverted or dispersive
/// response. Use only distant peaks to challenge the ordinary phase.
pub(super) fn consensus(
    data: &[C],
    width_hz: f64,
    irradiation_hz: f64,
    original: [f64; 2],
) -> Option<([f64; 2], usize)> {
    let n = data.len();
    let step_hz = width_hz / n as f64;
    let radius = (10. / step_hz) as usize;
    if radius < 10 || radius >= n / 2 {
        return None;
    }
    let magnitude: Vec<_> = data.iter().map(|z| z.norm()).collect();
    let max = magnitude.iter().copied().fold(0., f64::max);
    let mut sample: Vec<_> = magnitude
        .iter()
        .step_by(n.div_ceil(8192))
        .copied()
        .collect();
    let floor = (10. * median(&mut sample)).max(0.0015 * max);
    let mut peaks: Vec<_> = magnitude
        .windows(3)
        .enumerate()
        .filter_map(|(i, w)| (w[1] > floor && w[1] > w[0] && w[1] >= w[2]).then_some(i + 1))
        .collect();
    peaks.sort_unstable_by(|&i, &j| magnitude[j].total_cmp(&magnitude[i]));
    let mut chosen = Vec::new();
    let mut anchors = Vec::new();
    for i in peaks {
        if chosen
            .iter()
            .any(|&j| i.abs_diff(j) < (24. / step_hz) as usize)
        {
            continue;
        }
        chosen.push(i);
        if chosen.len() > 50 {
            break;
        }
        let x = i as f64 / n as f64 - 0.5;
        if i <= radius || i + radius >= n || (x * width_hz + irradiation_hz).abs() <= 32. {
            continue;
        }
        if let Some((shift, angle)) = anchor(&data[i - radius..=i + radius], step_hz) {
            anchors.push((x + shift / n as f64, angle));
        }
    }
    if anchors.len() < 4 {
        return None;
    }
    let errors = |[a, b]: [f64; 2]| -> Vec<_> {
        anchors
            .iter()
            .map(|&(x, y)| wrap(y - a - x * b, TAU).abs())
            .collect()
    };
    let before = errors(original);
    let typical = median(&mut before.clone());
    if typical <= 16f64.to_radians() {
        return None;
    }
    // Initialize at the circular medoid. Limit leverage from distorted peaks
    // with Cauchy weights and shrink poorly determined slopes toward zero.
    let distance = |a: f64| {
        anchors
            .iter()
            .map(|&(_, y)| wrap(y - a, TAU).abs())
            .sum::<f64>()
    };
    let mut a = anchors
        .iter()
        .map(|&(_, y)| y)
        .min_by(|&p, &q| distance(p).total_cmp(&distance(q)))?;
    let mut b = 0.;
    let prior = (12f64 / 50.).powi(2);
    for _ in 0..6 {
        let (mut s, mut sx, mut sxx, mut sy, mut sxy) = (0., 0., prior, -prior * b, 0.);
        for &(x, y) in &anchors {
            let d = wrap(y - a - x * b, TAU);
            let w = 1. / (1. + (d / 12f64.to_radians()).powi(2));
            s += w;
            sx += w * x;
            sxx += w * x * x;
            sy += w * d;
            sxy += w * x * d;
        }
        let det = s * sxx - sx * sx;
        a += (sxx * sy - sx * sxy) / det;
        b += (s * sxy - sx * sy) / det;
    }
    let trial = [wrap(a, TAU), b];
    let mut after = errors(trial);
    let improved = after
        .iter()
        .zip(&before)
        .filter(|(new, old)| new < old)
        .count();
    if 3 * improved < 2 * anchors.len() || 3. * median(&mut after) >= 2. * typical {
        return None;
    }
    // Reject a new negative lobe outside the irradiated band. A modest
    // change in weak tails alone need not veto the phase estimate.
    let band_center = n as f64 / 2. - irradiation_hz / step_hz;
    let band = (band_center - 32. / step_hz).floor() as usize
        ..(band_center + 32. / step_hz).ceil() as usize;
    let old = absorption(data, original, band.clone());
    let new = absorption(data, trial, band);
    (new.depth <= old.depth + 0.02).then_some((trial, anchors.len()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_peak_center_must_support_the_wing_correction() {
        let signal = |center: f64| {
            (0..4096)
                .map(|i| {
                    let hz = (i as f64 - center) * 0.25;
                    C::new(1., hz / 1.5).inv()
                })
                .collect::<Vec<_>>()
        };
        let data = signal(1100.25);
        let bad = [1.15, 0.];
        let corrected = [0., 0.];
        assert!(supports_wings(&data, 1024., bad, corrected));
        assert!(!supports_wings(&data, 1024., corrected, bad));
        assert!(consensus(&data, 1024., -230., bad).is_none());
        let inverted: Vec<_> = data.iter().map(|v| -*v).collect();
        assert!(!supports_wings(
            &inverted,
            1024.,
            corrected,
            [std::f64::consts::PI, 0.]
        ));
        assert!(!supports_wings(&signal(2048.), 1024., [2.5, 0.], corrected));
    }
}
