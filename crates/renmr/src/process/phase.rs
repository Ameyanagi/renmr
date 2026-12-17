//! Local complex line fitting and robust circular regression. A line has an
//! absorption and a dispersion channel. Fitting them together distinguishes
//! a phase error from an off-grid line center or a slowly varying background.
use crate::C;
use std::f64::consts::{PI, TAU};

#[derive(Clone, Copy, Debug)]
pub(super) struct Line {
    pub(super) x: f64,
    pub(super) width: f64,
    pub(super) angle: f64,
    pub(super) weight: f64,
}

const R: usize = 6;
const N: usize = 2 * R + 1;

// Seed with z(t) = b0 + b1*t + a/(t-p). Multiplying by t-p leaves a quadratic.
// Projecting off 1, t and t² gives the complex pole p in one least-squares
// step. The imaginary coordinate is the half width in sample units.
pub(super) fn fit(z: [C; N], noise: f64, duration: Option<f64>) -> Option<Line> {
    let t = std::array::from_fn::<_, N, _>(|i| i as f64 - R as f64);
    let linear = |values: &mut [C; N]| {
        let mean = values.iter().sum::<C>() / N as f64;
        let slope = values.iter().zip(t).map(|(v, x)| v * x).sum::<C>() / 182.;
        for (v, x) in values.iter_mut().zip(t) {
            *v -= mean + slope * x
        }
    };
    let inner = |a: &[C; N], b: &[C; N]| a.iter().zip(b).map(|(x, y)| x.conj() * y).sum::<C>();
    let energy = |a: &[C; N]| a.iter().map(|x| x.norm_sqr()).sum::<f64>();
    let quad = |mut values: [C; N]| {
        linear(&mut values);
        let basis = t.map(|x| x * x - 14.);
        let coefficient = values.iter().zip(basis).map(|(v, x)| v * x).sum::<C>() / 2002.;
        for (v, x) in values.iter_mut().zip(basis) {
            *v -= coefficient * x
        }
        values
    };
    let a = quad(z);
    let b = quad(std::array::from_fn(|i| t[i] * z[i]));
    let mut p = inner(&a, &b) / energy(&a);
    let mut y = z;
    linear(&mut y);
    let power = energy(&y);
    if power <= 100. * noise * noise {
        return None;
    }
    // Refine the pole using variable projection. At each iteration project
    // the derivative off the nuisance background and complex amplitude.
    // A truncated FID can identify a pole narrower than a bin through
    // its ringing. Keep the usual width floor for imports and on scales
    // where the spacing would undersample even one ringing cycle.
    let min_width = if duration.is_some_and(|k| k <= TAU) {
        0.02
    } else {
        0.28
    };
    for iteration in 0..=4 {
        if !(min_width..=5.).contains(&p.im) || p.re.abs() > 2. {
            return None;
        }
        let mut h = t.map(|x| (C::from(x) - p).inv());
        let mut dh = h.map(|v| v * v);
        // A finite FID multiplies the pole by 1 - exp(-i k (x-p)), where
        // k is its duration in radians per sampled bin. Include the same
        // factor's derivative in the pole update, especially for ¹³C.
        if let Some(k) = duration.filter(|k| k * p.im < 16.) {
            let magnitude = (-k * p.im).exp();
            for i in 0..N {
                let tail = C::from_polar(magnitude, k * (p.re - t[i]));
                dh[i] = dh[i] * (1. - tail) - C::i() * k * tail * h[i];
                h[i] *= 1. - tail;
            }
        }
        linear(&mut h);
        let hh = energy(&h);
        let amp = inner(&h, &y) / hh;
        let residual = std::array::from_fn(|i| y[i] - h[i] * amp);
        if iteration == 4 {
            let error = (energy(&residual) / power).sqrt();
            if error > 0.24 || p.re.abs() > 1.5 || p.im > 3.8 {
                return None;
            }
            let snr = (power / N as f64).sqrt() / noise;
            let precision = (error + 0.4 / snr + 0.009).recip();
            return Some(Line {
                x: p.re,
                width: p.im,
                angle: -(C::i() * amp).arg(),
                weight: precision * (p.im / 1.8).min(1.),
            });
        }
        linear(&mut dh);
        let proj = inner(&h, &dh) / hh;
        for i in 0..N {
            dh[i] = (dh[i] - proj * h[i]) * amp
        }
        p += inner(&dh, &residual) / energy(&dh);
    }
    None
}

// Multiscale curvature suppresses slow baseline drift and does not require a
// phase estimate. Use a robust noise floor for each spacing independently.
pub(super) fn lines(data: &[C], retained_fraction: Option<f64>) -> Vec<Line> {
    let n = data.len();
    let mut found = Vec::new();
    let mut power = Vec::with_capacity(n);
    let mut sample = Vec::with_capacity(n.min(8192));
    let mut step = 1;
    while step <= (n / 96).max(1) && 2 * step * R < n {
        let duration = retained_fraction.map(|f| TAU * f * step as f64);
        // At high zero fill a 13-point window may not yet span a lobe.
        if duration.is_some_and(|k| k * (R as f64) < TAU) {
            step *= 2;
            continue;
        }
        let d = step * 2;
        power.clear();
        for i in d..n - d {
            power.push(((data[i] - data[i - d]) + (data[i] - data[i + d])).norm_sqr());
        }
        sample.clear();
        sample.extend(power.iter().step_by(n.div_ceil(8192)));
        let mid = sample.len() / 2;
        let median = *sample.select_nth_unstable_by(mid, f64::total_cmp).1;
        let max = power.iter().copied().fold(0., f64::max);
        let threshold = (median * 48.).max(max * 1e-10);
        let noise = (median / 8.32).sqrt().max(max.sqrt() * 1e-8);
        let mut candidates = Vec::new();
        for (j, w) in power.windows(3).enumerate() {
            let i = j + 1 + d;
            if w[1] > threshold && w[1] >= w[0] && w[1] > w[2] && i >= step * R && i + step * R < n
            {
                candidates.push((w[1], i));
            }
        }
        candidates.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        for &(_, i) in candidates.iter().take(256) {
            let z = std::array::from_fn(|j| data[i - step * R + j * step]);
            if let Some(mut line) = fit(z, noise, duration) {
                line.x = (i as f64 + line.x * step as f64) / n as f64 - 0.5;
                line.width *= step as f64 / n as f64;
                found.push(line);
            }
        }
        step *= 2;
    }
    separated(found, 1.5)
}

// Multiple sampling scales can describe the same line. Count it once.
fn separated(mut found: Vec<Line>, spacing: f64) -> Vec<Line> {
    found.sort_unstable_by(|a, b| b.weight.total_cmp(&a.weight));
    let mut chosen = Vec::<Line>::new();
    for line in found {
        if chosen
            .iter()
            .all(|other| (line.x - other.x).abs() > spacing * line.width.max(other.width))
        {
            chosen.push(line);
            if chosen.len() == 128 {
                break;
            }
        }
    }
    chosen
}

pub(super) fn wrap(x: f64, period: f64) -> f64 {
    (x + period / 2.).rem_euclid(period) - period / 2.
}

// A crowded multiplet or a non-Lorentzian line can bias a local pole fit.
// Compute a second candidate on the full sweep, accumulating the coherent
// moment in narrow bins and searching only the first-order term. The optimal
// zero-order phase for each slope is the negative angle of that moment.
fn coherent(data: &[C]) -> [f64; 2] {
    let bins = data.len().min(1024);
    let mut moments = vec![C::ZERO; bins];
    for (i, z) in data.iter().enumerate() {
        let magnitude = z.norm();
        moments[i * bins / data.len()] += z * magnitude * magnitude.sqrt();
    }
    let mut best = (0., [0.; 2]);
    for deg in (-360..=360).step_by(2) {
        let b = (deg as f64).to_radians();
        let step = C::from_polar(1., b / bins as f64);
        let mut phase = C::from_polar(1., b * (0.5 / bins as f64 - 0.5));
        let mut total = C::ZERO;
        for z in &moments {
            total += z * phase;
            phase *= step
        }
        let score = total.norm() * (1. - 0.001 * (b / TAU).powi(2));
        if score > best.0 {
            best = (score, [-total.arg(), b])
        }
    }
    best.1
}

// Crowded multiplets can have individually biased pole phases. Outside
// the cluster their dispersion tails add as i*A/d to leading order. A
// symmetric difference removes a constant offset. Subtracting half the
// difference at 2d also removes a linear background. Trust this estimate
// only where the scaled difference is nearly constant across an octave.
fn wings(data: &[C], found: &[Line]) -> Option<([f64; 2], f64)> {
    let n = data.len();
    let mut choices = Vec::new();
    for l in found.iter().take(48) {
        let center = ((l.x + 0.5) * n as f64).round() as usize;
        let mut d = 6;
        while 4 * d <= center.min(n - 1 - center).min(n / 12) {
            let mut sum = C::ZERO;
            let mut power = 0.;
            for i in d..2 * d {
                let odd = |j: usize| data[center - j] - data[center + j];
                let value = (odd(i) - odd(2 * i) * 0.5) * i as f64;
                sum += value;
                power += value.norm_sqr();
            }
            let variance = power * d as f64 / sum.norm_sqr() - 1.;
            if variance < 0.25_f64.powi(2) {
                let spread = variance.max(0.).sqrt();
                let weight = (d as f64).sqrt() / (spread + 0.01);
                choices.push(Line {
                    x: l.x,
                    angle: PI / 2. - sum.arg(),
                    width: d as f64 / n as f64,
                    weight,
                });
            }
            d *= 2;
        }
    }
    let lines = separated(choices, 2.);
    let phase = regress(&lines, false)?;
    Some((phase, agreement(&lines, phase)))
}

// Fraction of line weight supporting the ramp. Require matching phases in
// several separate groups over a substantial span even for a trial phase.
fn agreement(lines: &[Line], [a, b]: [f64; 2]) -> f64 {
    let (mut good, mut total) = (0., 0.);
    let mut count = 0;
    let (mut lo, mut hi) = (1f64, -1f64);
    for l in lines {
        if wrap(l.angle - a - l.x * b, TAU).abs() <= 2_f64.to_radians()
            && l.weight > lines[0].weight * 0.05
        {
            lo = lo.min(l.x);
            hi = hi.max(l.x);
            count += 1;
            good += l.weight;
        }
        total += l.weight;
    }
    if count >= 4 && hi - lo > 0.15 {
        good / total
    } else {
        0.
    }
}

/// Estimate in radians at the carrier and across the entire sweep. Signed
/// spectra skip the absorption-only score to avoid flipping inverted lines.
/// `retained_fraction` is the number of post-filter complex samples divided
/// by the FFT size. Imports with unknown sampling history omit this factor.
pub(super) fn estimate(
    data: &[C],
    signed: bool,
    retained_fraction: Option<f64>,
    ordinary_proton_width_hz: Option<f64>,
    warnings: &mut Vec<String>,
) -> crate::Result<Option<[f64; 2]>> {
    let found = lines(data, retained_fraction);
    let proposal = if signed {
        signed_fit(&found, true)
    } else {
        regress(&found, false)
    };
    let Some(local) = proposal else {
        return Ok(None);
    };
    let first = found[0];
    let span = found
        .iter()
        .filter(|l| l.weight > first.weight * 0.05)
        .map(|l| (l.x - first.x).abs())
        .fold(0., f64::max);
    if span < 0.015 {
        warnings.push(
            "Automatic phase limited to a constant. Peaks span too little of the sweep.".into(),
        );
        return Ok(Some(local));
    }
    if signed {
        return Ok(Some(local));
    }
    // A phase can reduce the negative residual just by hiding broad wings
    // in the baseline. Prefer an independently supported phase over that
    // score. When both methods agree internally, compare their residuals.
    let reliable = agreement(&found, local) > 0.8;
    let wing_fit = wings(data, &found);
    let (global, alternative) = match wing_fit {
        Some((tails, support)) if support > 0.8 => {
            if !reliable {
                return Ok(Some(tails));
            }
            (tails, None)
        }
        _ if reliable => return Ok(Some(local)),
        // A dominant singlet can determine the coherent moment almost
        // alone. Keep a wing fit with at least half the usual support as
        // a third trial when neither regression is conclusive.
        tails => (coherent(data), tails.filter(|(_, support)| *support >= 0.4)),
    };
    let discrepancy = found
        .iter()
        .map(|l| wrap(local[0] - global[0] + l.x * (local[1] - global[1]), TAU).abs())
        .fold(0., f64::max);
    let similar = discrepancy < 0.02;
    if similar && alternative.is_none() {
        return Ok(Some(local));
    }
    // Use the same robust real-channel background for every trial,
    // regardless of the final display settings.
    let cost = |[a, b]: [f64; 2]| -> crate::Result<f64> {
        let mut trial = data.to_vec();
        super::rotate(&mut trial, a, b);
        super::baseline(&mut trial, 48, super::BaselineMethod::Robust)?;
        Ok(trial.iter().map(|z| z.re.min(0.).powi(2)).sum())
    };
    let (l, g) = (cost(local)?, cost(global)?);
    // The weaker consensus must halve negative power against both fits.
    if let Some((tails, _)) = alternative
        && cost(tails)? < 0.5 * l.min(g)
    {
        return Ok(Some(tails));
    }
    let choice = if !similar && g < 0.90 * l {
        global
    } else {
        local
    };
    if let Some(width) = ordinary_proton_width_hz
        && let Some((tails, support)) = wing_fit
        && support < 0.4
        && super::proton_phase::supports_wings(data, width, choice, tails)
    {
        warnings.push(
            "Automatic phase uncertain. Revised using ¹H line wings and the nearby peak center. Check polarity and phase away from that peak.".into()
        );
        return Ok(Some(tails));
    }
    if discrepancy > 0.35 && g.min(l) > 0.7 * g.max(l) {
        warnings.push(
            "Automatic phase estimates disagree. Check strong lines at both ends of the spectrum."
                .into(),
        );
    }
    Ok(Some(choice))
}

pub(super) fn signed_regression(lines: &[Line]) -> Option<[f64; 2]> {
    signed_fit(lines, false)
}

fn signed_fit(lines: &[Line], fitted_poles: bool) -> Option<[f64; 2]> {
    let [a, b] = regress(lines, true)?;

    // Demand coherent support for a ramp. A narrow cluster only determines
    // its local phase, and a small improvement may simply fit scatter.
    let total: f64 = lines.iter().map(|l| l.weight).sum();
    let coherence = |slope: f64| {
        lines
            .iter()
            .map(|l| C::from_polar(l.weight, 2. * (l.angle - slope * l.x)))
            .sum::<C>()
            / total
    };
    let flat = coherence(0.);
    let score = (coherence(b) * C::from_polar(1., -2. * a)).re;
    let (lo, hi) = lines
        .iter()
        .filter(|l| l.weight > 0.1 * lines[0].weight)
        .fold((lines[0].x, lines[0].x), |(lo, hi), l| {
            (lo.min(l.x), hi.max(l.x))
        });
    let span = hi - lo;
    // For several well resolved 1D poles, compare the gain with the
    // measured scatter. A fixed 0.01 otherwise discards clean small ramps.
    let min_gain = if fitted_poles && lines.len() >= 4 {
        (1. - score).clamp(1e-5, 0.01)
    } else {
        0.01
    };
    if span < 0.05 || score < flat.norm() + min_gain {
        return (flat.norm() > 0.8).then_some([flat.arg() / 2., 0.]);
    }
    // With sparse coverage a half-turn between the outer peaks can give
    // an equally good fit but reverse their relative signs. Decline if
    // another ordinary (±180° per sweep) ramp does that.
    for other in [b - PI / span, b + PI / span] {
        if other.abs() <= PI && coherence(other).norm() >= score - 0.01 {
            return None;
        }
    }
    (score > 0.8).then_some([a, b])
}

fn regress(found: &[Line], signed: bool) -> Option<[f64; 2]> {
    let first = found.first()?;
    let mult = if signed { 2. } else { 1. };
    let period = TAU / mult;
    let mut weights = [0.; 64];
    for l in found {
        weights[((l.x + 0.5) * 64.) as usize] += l.weight;
    }
    let weight = |l: &Line| l.weight / weights[((l.x + 0.5) * 64.) as usize].max(first.weight);
    // A single cluster gives no independent evidence for a phase ramp.
    let span = found
        .iter()
        .filter(|l| l.weight > first.weight * 0.05)
        .map(|l| (l.x - first.x).abs())
        .fold(0., f64::max);
    let slope_limit = if span < 0.015 { 0 } else { 360 };
    let mut best = (f64::NEG_INFINITY, 0., 0.);
    for deg in (-slope_limit..=slope_limit).step_by(2) {
        let slope = (deg as f64).to_radians();
        let sum = found
            .iter()
            .map(|l| C::from_polar(weight(l), mult * (l.angle - l.x * slope)))
            .sum::<C>();
        let score = sum.norm() * (1. - 0.00025 * (slope / TAU).powi(2));
        if score > best.0 {
            best = (score, sum.arg() / mult, slope)
        }
    }
    let (_, mut a, mut b) = best;
    for tol in [30., 12., 6., 3., 2., 2., 2.] {
        let (mut sw, mut sx, mut sy, mut sxx, mut sxy) = (0., 0., 0., 0., 0.);
        for l in found {
            let error = wrap(l.angle - a - b * l.x, period);
            let w = weight(l) / (1. + (error.to_degrees() / tol).powi(2));
            sw += w;
            sx += w * l.x;
            sy += w * error;
            sxx += w * l.x * l.x;
            sxy += w * l.x * error;
        }
        let variance = sxx - sx * sx / sw;
        let db = if slope_limit > 0 && variance > sw * 1e-6 {
            ((sxy - sx * sy / sw) / variance).clamp(-TAU - b, TAU - b)
        } else {
            0.
        };
        a += (sy - sx * db) / sw;
        b += db;
    }
    Some([wrap(a, if signed { PI } else { TAU }), b])
}

// When no pole is credible at display resolution, look for broad signals
// using only the early FID. An exponential window matches a decaying line.
// Four bins of broadening leave exp(-4 pi) at the end of a full probe.
// The result can support a constant rotation, never an extrapolated ramp.
pub(super) fn broad_phase(
    raw: &[C],
    axis: &crate::Axis,
    delay: usize,
    planner: &mut rustfft::FftPlanner<f64>,
) -> Option<(f64, f64, usize)> {
    if !matches!(axis.nucleus.as_str(), "31P" | "19F") {
        return None;
    }
    let samples = &raw[delay..];
    let mut n = samples.len().next_power_of_two().min(65536);
    // Keep terminal weight below exp(-3 pi) even when zero-filled.
    if samples.len() * 4 < 3 * n {
        n /= 2;
    }
    while n >= 4096 {
        let mut probe = vec![C::ZERO; n];
        for (i, (z, &x)) in probe.iter_mut().zip(samples).enumerate() {
            let w = if i == 0 {
                0.5
            } else {
                (-4. * PI * i as f64 / n as f64).exp()
            };
            *z = if axis.conjugate { x.conj() } else { x } * w;
        }
        planner.plan_fft_forward(n).process(&mut probe);
        probe.rotate_right(n / 2);
        super::rotate(&mut probe, 0., TAU * (axis.delay - delay as f64));
        // The median complex power equals 2 ln(2) times the noise
        // variance in one channel. Check local power as well, since
        // colored noise can occupy a small fraction of the full sweep.
        let noise = |z: &[C]| {
            let mut v: Vec<_> = z.iter().map(|x| x.norm_sqr()).collect();
            (*v.select_nth_unstable_by(z.len() / 2, f64::total_cmp).1
                / (2. * std::f64::consts::LN_2))
                .sqrt()
        };
        let floor = noise(&probe);
        let peak = probe.iter().map(|z| z.norm_sqr()).fold(0., f64::max);
        if peak <= (8. * floor).powi(2) {
            n /= 2;
            continue;
        }
        // Only consider lines wider than the probe's response and
        // narrower than six times its width. Reject noise both globally
        // and in a local window of at least 1024 samples.
        let mut good = Vec::new();
        for l in lines(&probe, None) {
            let bins = 2. * l.width * n as f64;
            if !(6.0..=24.).contains(&bins) {
                continue;
            }
            let i = ((l.x + 0.5) * n as f64).round() as usize;
            let d = (2. * bins).ceil() as usize;
            if i < d || i + d >= n {
                continue;
            }
            let height = (probe[i] - (probe[i - d] + probe[i + d]) * 0.5).norm();
            if height > 10. * floor
                && height > 10. * noise(&probe[i.saturating_sub(1024)..(i + 1025).min(n)])
            {
                good.push(l);
            }
        }
        // Two distinct lines at least three FWHM apart must agree
        // with a common phase within 12 degrees. Do not extrapolate
        // from one cluster to distant strong signals.
        if good.len() >= 2 {
            let mean = good
                .iter()
                .map(|l| C::from_polar(l.weight, l.angle))
                .sum::<C>()
                .arg();
            let first = good[0];
            // An additional strong line can have a conflicting sign
            // or phase even if a pole fit failed there. At isolated
            // magnitude apices (± half the maximum width), require
            // the five central bins to be absorptive within 30°.
            let conflict = probe.windows(25).any(|w| {
                let power = w[12].norm_sqr();
                power > (7. * floor).powi(2).max(peak / 9.)
                    && w.iter().all(|z| z.norm_sqr() <= power)
                    && wrap(w[10..=14].iter().sum::<C>().arg() + mean, TAU).abs() > PI / 6.
            });
            // Also veto a clear negative excursion, even when its
            // magnitude apex is obscured by a nearby stronger peak.
            let rotation = C::from_polar(1., mean);
            if !conflict
                && good
                    .iter()
                    .all(|l| (l.x - first.x).abs() < 0.03 && wrap(l.angle - mean, TAU).abs() < 0.21)
                && !probe.iter().enumerate().any(|(i, z)| {
                    (rotation * z).re < -6. * floor
                        || (z.norm_sqr() > 0.25 * peak
                            && (i as f64 / n as f64 - 0.5 - first.x).abs() > 0.03)
                })
                && good
                    .iter()
                    .any(|l| (l.x - first.x).abs() > 6. * l.width.max(first.width))
            {
                // A half-strength trial trades sensitivity against
                // resolution. Never change the displayed window here.
                return Some((mean, 2. * axis.width_hz / n as f64, good.len()));
            }
        }
        n /= 2;
    }
    None
}

// A single fitted pole in a crowded multiplet can give a seriously
// biased local angle. For wide 19F sweeps, compare well-separated
// groups using the even and odd parts of each entire complex pattern.
// Absorption contributes a central area. Its far dispersion wings
// contribute an antisymmetric difference in quadrature.
pub(super) fn cluster_phase(data: &[C], retained: f64, current: [f64; 2]) -> Option<[f64; 2]> {
    let n = data.len();
    let r = n / 800;
    if r as f64 * retained < 12. {
        return None;
    }
    let mut power: Vec<_> = data.iter().map(|z| z.norm_sqr()).collect();
    let peak = power.iter().copied().fold(0., f64::max);
    let floor = (*power.select_nth_unstable_by(n / 2, f64::total_cmp).1
        / (2. * std::f64::consts::LN_2))
        .sqrt();
    let cutoff = (8. * floor).powi(2).max(0.15_f64.powi(2) * peak);
    // Group significant samples across gaps up to 1/800 sweep.
    // The same half-width defines the signal and flanking windows.
    let mut groups: Vec<(usize, usize)> = Vec::new();
    for (i, z) in data.iter().enumerate() {
        if z.norm_sqr() <= cutoff {
            continue;
        }
        if let Some((_, last)) = groups.last_mut()
            && i - *last <= r
        {
            *last = i;
        } else {
            groups.push((i, i));
        }
    }
    if !(3..=12).contains(&groups.len()) {
        return None;
    }
    let mut angles: Vec<(usize, f64)> = Vec::new();
    for &(lo, hi) in &groups {
        let mut w = 0.;
        let mut sum = 0.;
        for (i, z) in data[lo..=hi].iter().enumerate() {
            if z.norm_sqr() > cutoff {
                w += z.norm_sqr();
                sum += z.norm_sqr() * (lo + i) as f64;
            }
        }
        let i = (sum / w).round() as usize;
        if i < 2 * r
            || i + 2 * r >= n
            || lo <= i - r
            || hi >= i + r
            || angles.last().is_some_and(|&(j, _)| i - j < 4 * r)
        {
            return None;
        }
        // Equal areas on both sides remove an affine background
        // from the central integral. Require independent support
        // from the antisymmetric wings over at least 12 raw bins.
        let center = data[i - r..i + r].iter().sum::<C>();
        let left = data[i - 2 * r..i - r].iter().sum::<C>();
        let right = data[i + r..i + 2 * r].iter().sum::<C>();
        let even = center - left - right;
        let odd = (right - left) * C::i();
        let scale = floor * (r as f64 / retained).sqrt();
        if even.norm() < 10. * scale
            || odd.norm() < 4. * scale
            || wrap(even.arg() - odd.arg(), TAU).abs() > 0.30
        {
            return None;
        }
        angles.push((i, -(even / even.norm() + odd / odd.norm()).arg()));
    }
    // Allow up to five phase turns over a wide sweep. A narrow
    // cluster cannot constrain a ramp, and above 10% the angle
    // between endpoints can wrap by more than a half-turn.
    let span = (angles.last()?.0 - angles[0].0) as f64 / n as f64;
    if !(0.05..=0.10).contains(&span) {
        return None;
    }
    let first = angles[0].1;
    let (mut sx, mut sy, mut sxx, mut sxy) = (0., 0., 0., 0.);
    for &(i, a) in &angles {
        let x = i as f64 / n as f64 - 0.5;
        let y = first + wrap(a - first, TAU);
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
    }
    let k = angles.len() as f64;
    let b = (k * sxy - sx * sy) / (k * sxx - sx * sx);
    let a = wrap((sy - b * sx) / k, TAU);
    if b.abs() > 5. * TAU || b.abs() * span > 2.65 {
        return None;
    }
    let error = |[u, v]: [f64; 2]| {
        angles
            .iter()
            .map(|&(i, t)| wrap(t - u - v * (i as f64 / n as f64 - 0.5), TAU).abs())
            .fold(0., f64::max)
    };
    if error([a, b]) > 0.12 || error(current) < 0.70 {
        return None;
    }
    // The primary phase must also have substantial negative signal,
    // relieved by the proposed rotation on the same complex samples.
    let negative = |[u, v]: [f64; 2]| {
        data.iter()
            .enumerate()
            .filter(|(_, z)| z.norm_sqr() > cutoff)
            .map(|(i, z)| -(z * C::from_polar(1., u + v * (i as f64 / n as f64 - 0.5))).re)
            .fold(0., f64::max)
    };
    let old = negative(current);
    (old > 0.2 * peak.sqrt() && negative([a, b]) < 0.5 * old).then_some([a, b])
}
