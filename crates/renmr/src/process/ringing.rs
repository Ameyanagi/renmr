//! Diagnose finite-acquisition sidelobes on complex 1D spectra.
use super::{Peak, filter_delay, phase, quality};
use crate::{C, Dataset};
use std::f64::consts::TAU;

/// Result of reviewing truncation on a whole complex 1D spectrum.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum RingingStatus {
    /// Missing or incompatible inputs, insufficient samples or no quadrature.
    #[default]
    Unavailable,
    /// No coherent signal was detected at the end of acquisition.
    NoTail,
    /// The FID tail contains signal, but the spectrum lacks clear evidence.
    Inconclusive,
    /// One or more extrema have individually supported parent assignments.
    Localized,
    /// A common endpoint oscillation is visible on both sides of a strong
    /// signal. Component count and individual lobe identities are unknown.
    CoherentWings {
        /// Expected oscillation spacing from the retained acquisition time.
        spacing_hz: f64,
        /// Strongest supplied extremum on the displayed axis.
        center_ppm: f64,
        /// Supporting windows at lower and higher sample indices, respectively.
        supporting_windows: [usize; 2],
    },
}

/// Evidence that an extremum is a sidelobe of a stronger, truncated line.
#[derive(Clone, Copy, Debug)]
pub struct RingingCheck {
    /// Index into the supplied list of peaks.
    pub peak_idx: usize,
    /// Index of the proposed parent into that same list.
    pub parent_idx: usize,
    /// Predicted lobe spacing in hertz from the retained acquisition time.
    pub spacing_hz: f64,
    /// Unexplained local complex RMS divided by the modeled oscillation RMS.
    /// Smaller values indicate a closer fit. This is not a probability.
    pub residual_fraction: f64,
}

// Measure frequency in units of 1/T, where T is the retained FID duration.
// An exponentially damped component has a local complex transform
// A (1 - exp(-2π(γ+i d))) / (γ+i d), with HWHM γ and offset d. Multiplying
// by the denominator separates the coherent endpoint oscillation. A smooth
// linear background becomes quadratic, so project out 1, x and x² before
// testing the complex oscillation over three periods.
struct Window {
    step: f64,
    radius: usize,
    terms: Vec<(f64, f64, C)>,
    norm: [f64; 3],
}

impl Window {
    fn new(step: f64) -> Self {
        let radius = (1.5 / step).round() as usize;
        let mut norm = [0.; 3];
        let terms = (0..=2 * radius)
            .map(|i| {
                let t = i as f64 - radius as f64;
                let x = t * step;
                let y = x * x - (radius * (radius + 1)) as f64 * step * step / 3.;
                let wave = C::from_polar(1., -TAU * x);
                norm[0] += x * x;
                norm[1] += y * y;
                (x, y, wave)
            })
            .collect::<Vec<_>>();
        let mut w = Self {
            step,
            radius,
            terms,
            norm,
        };
        let projection = w.project(w.terms.iter().map(|v| v.2));
        for (x, y, e) in &mut w.terms {
            *e -= projection[0] + projection[1] * *x + projection[2] * *y;
            w.norm[2] += e.norm_sqr();
        }
        w
    }

    fn project(&self, values: impl Iterator<Item = C>) -> [C; 3] {
        let mut b = [C::ZERO; 3];
        for (z, &(x, y, _)) in values.zip(&self.terms) {
            b[0] += z;
            b[1] += z * x;
            b[2] += z * y;
        }
        [
            b[0] / self.terms.len() as f64,
            b[1] / self.norm[0],
            b[2] / self.norm[1],
        ]
    }

    fn measure(&self, s: &Dataset, center: usize, pole: C) -> Option<(C, f64)> {
        let data = s
            .data
            .get(center.checked_sub(self.radius)?..=center + self.radius)?;
        let values = data
            .iter()
            .zip(&self.terms)
            .map(|(z, (x, _, _))| *z * (pole + C::new(0., *x)));
        let [a, b, c] = self.project(values.clone());
        let mut sum = C::ZERO;
        let mut power = 0.;
        for (z, &(x, y, e)) in values.zip(&self.terms) {
            let r = z - a - b * x - c * y;
            sum += r * e.conj();
            power += r.norm_sqr();
        }
        let amp = sum / self.norm[2];
        let explained = amp.norm_sqr() * self.norm[2];
        (explained > 0.).then(|| (amp, (power / explained - 1.).max(0.).sqrt()))
    }
}

/// Return only individually suspected sidelobes in supplied peak order.
/// An empty list can mean the check was inconclusive. Use [`review_ringing`]
/// to distinguish spectrum-wide evidence from a lack of tail signal.
pub fn check_ringing(raw: &Dataset, spectrum: &Dataset, peaks: &[Peak]) -> Vec<RingingCheck> {
    review_ringing(raw, spectrum, peaks).1
}

/// Review truncation without changing the spectrum or its picks. Supply the
/// whole complex FFT of `raw` at 2× zero fill or more and peaks measured on
/// that axis. Only [`RingingStatus::Localized`] yields individual flags.
/// A real weak component may coincide with a lobe even outside the first
/// acquisition-resolution interval. Keep every pick available for inspection.
pub fn review_ringing(
    raw: &Dataset,
    spectrum: &Dataset,
    peaks: &[Peak],
) -> (RingingStatus, Vec<RingingCheck>) {
    let ([a], [b]) = (raw.axes.as_slice(), spectrum.axes.as_slice()) else {
        return (RingingStatus::Unavailable, vec![]);
    };
    let Ok(delay) = filter_delay(a) else {
        return (RingingStatus::Unavailable, vec![]);
    };
    if raw.processed
        || !spectrum.processed
        || a.points != raw.data.len()
        || b.points != spectrum.data.len()
        || a.width_hz != b.width_hz
        || a.nucleus != b.nucleus
        || a.frequency_mhz != b.frequency_mhz
        || a.points - delay < quality::MIN_TAIL_POINTS
        || b.points < 2 * a.points
        || !b.points.is_multiple_of(a.points)
        || spectrum.data.iter().all(|z| z.im == 0.)
    {
        return (RingingStatus::Unavailable, vec![]);
    }
    if !quality::truncated(&raw.data[delay..]) {
        return (RingingStatus::NoTail, vec![]);
    }
    let Some(strongest) = peaks
        .iter()
        .filter(|p| p.index < b.points)
        .max_by(|p, q| p.height.abs().total_cmp(&q.height.abs()))
    else {
        return (RingingStatus::Inconclusive, vec![]);
    };
    let n = (a.points - delay) as f64;
    let spacing_hz = a.width_hz / n;
    let w = Window::new(n / b.points as f64);
    // This diagnostic evaluates the unfiltered samples. Its noise
    // scale must also come from the unfiltered trace.
    let (sd, level, _) = quality::background(&spectrum.data, |z| z.re);
    let excursion = spectrum
        .data
        .iter()
        .map(|z| (z.re - level).abs())
        .fold(0., f64::max);
    let threshold = (6. * sd).max(0.001 * excursion);
    let noise = threshold / 6.;
    // Validate local finite poles on the displayed spectrum. Their widths
    // include any applied exponential broadening. Even a weak, poorly phased
    // pole protects its own apex from an adjacent line's ringing check.
    let mut parents = vec![];
    let mut protected = vec![false; peaks.len()];
    // Aim for four samples per oscillation in the 13-point pole fit.
    let stride = (0.25 / w.step).round().max(1.) as usize;
    let dt = w.step * stride as f64;
    for (idx, p) in peaks.iter().enumerate() {
        if p.index < 6 * stride || p.index >= b.points - 6 * stride {
            continue;
        }
        let block = std::array::from_fn(|j| spectrum.data[p.index - 6 * stride + j * stride]);
        let Some(l) = phase::fit(block, noise, Some(TAU * dt)) else {
            continue;
        };
        if (l.x * dt).abs() > 0.36 {
            continue;
        }
        protected[idx] = true;
        let gamma = l.width * dt;
        if gamma > 0.55
            || l.angle.cos().abs() < 0.85
            || l.weight < 1.
            || p.height * l.angle.cos() <= 0.
        {
            continue;
        }
        let center = p.index as f64 * w.step + l.x * dt;
        let Some((amp, error)) = w.measure(spectrum, p.index, C::new(gamma, -l.x * dt)) else {
            continue;
        };
        if error < 0.3 && p.height.abs() > 3. * threshold {
            parents.push((idx, center, gamma, amp));
        }
    }
    // A truncated spectrum somewhere in the band is insufficient. Check
    // the raw tail at each proposed parent's frequency independently. The
    // endpoint coefficient in these units is n A(T)/(2π). A positive line
    // broadening only makes this lower bound on the raw signal smaller.
    let tail = &raw.data[a.points - (raw.data.len() - delay).div_ceil(8).min(1024)..];
    let tail_supports = |center: f64, amp: C| {
        let sign = if a.conjugate { 1. } else { -1. };
        let step = C::from_polar(1., sign * TAU * (center / n - 0.5));
        let mut rot = C::ONE;
        let mut sum = C::ZERO;
        for z in tail {
            sum += z * rot;
            rot *= step;
        }
        sum.norm() / tail.len() as f64 > 0.25 * TAU * amp.norm() / n
    };
    parents.retain(|&(_, center, _, amp)| tail_supports(center, amp));
    let mut flags = vec![];
    for (peak_idx, p) in peaks.iter().enumerate() {
        let here = p.index as f64 * w.step;
        if protected[peak_idx] || p.index >= b.points {
            continue;
        }
        let mut best = None;
        for &(parent_idx, center, gamma, parent_amp) in &parents {
            let d = here - center;
            if d.abs() < 0.55 || p.height.abs() > 0.32 * peaks[parent_idx].height.abs() {
                continue;
            }
            let pole = C::new(gamma, d);
            if threshold * pole.norm() > 3. * parent_amp.norm() {
                continue;
            }
            let Some((amp, error)) = w.measure(spectrum, p.index, pole) else {
                continue;
            };
            let expected = parent_amp
                * C::from_polar(
                    1.,
                    -TAU * (p.index as f64 - peaks[parent_idx].index as f64) * w.step,
                );
            // Test the outward half-cycle drop. Absolute height alone can
            // include a large dispersive shoulder or a baseline offset.
            let offset = (0.5 / w.step).round() as isize * if d > 0. { 1 } else { -1 };
            let delta = offset as f64 * w.step;
            let other = (p.index as isize + offset) as usize;
            let observed = spectrum.data[p.index].re - spectrum.data[other].re;
            let predicted = (amp / pole
                - amp * C::from_polar(1., -TAU * delta) / (pole + C::new(0., delta)))
            .re;
            let ratio = predicted / observed;
            // A small fractional error on a large lobe can still hide a
            // real peak. The residual is spread over three periods, so
            // require it to be below the noise scale even when it explains
            // very little of the dominant oscillation's power.
            let residual = error * amp.norm() / pole.norm();
            if residual < noise
                && error < 0.20
                && observed * p.height > 0.
                && (amp - expected).norm() < 0.55 * expected.norm()
                && (0.6..=1.65).contains(&ratio)
                && best.is_none_or(|old: RingingCheck| error < old.residual_fraction)
            {
                best = Some(RingingCheck {
                    peak_idx,
                    parent_idx,
                    spacing_hz,
                    residual_fraction: error,
                });
            }
        }
        // A close weak line can share the first sidelobe. Protect the
        // entire 1/T interval around the best parent without reassigning
        // the same extremum to a more distant, less plausible parent.
        if let Some(r) = best
            && (p.ppm - peaks[r.parent_idx].ppm).abs() * a.frequency_mhz >= spacing_hz
        {
            flags.push(r);
        }
    }
    if !flags.is_empty() {
        return (RingingStatus::Localized, flags);
    }

    // A cluster can defeat the single-pole fit. Far from its center,
    // multiplying by i·distance leaves a common complex endpoint coefficient
    // to first order. Probe disjoint three-period windows directly, even
    // when picker smoothing at 2× leaves just the strongest extremum.
    let mut wings = Vec::with_capacity(24);
    for side in [-1, 1] {
        for j in 0..12 {
            let offset = 3 * w.radius + j * w.terms.len();
            let Some(index) = strongest.index.checked_add_signed(side * offset as isize) else {
                break;
            };
            if index >= b.points {
                break;
            }
            let d = (index as f64 - strongest.index as f64) * w.step;
            let Some((amp, error)) = w.measure(spectrum, index, C::new(0., d)) else {
                continue;
            };
            if error < 0.20
                && error * amp.norm() / d.abs() < noise
                && threshold * d.abs() <= 3. * amp.norm()
            {
                wings.push((side, amp * C::from_polar(1., TAU * d)));
            }
        }
    }
    if wings.len() < 6 {
        return (RingingStatus::Inconclusive, flags);
    }
    // Reject an isolated train or a pair of unrelated oscillations. Align
    // phase at the same center before comparing the two complex amplitudes.
    let median = |component: fn(C) -> f64| {
        let mut values = wings
            .iter()
            .map(|&(_, amp)| component(amp))
            .collect::<Vec<_>>();
        *values
            .select_nth_unstable_by(wings.len() / 2, f64::total_cmp)
            .1
    };
    let common = C::new(median(|z| z.re), median(|z| z.im));
    wings.retain(|&(_, amp)| (amp - common).norm() < 0.55 * common.norm());
    let supporting_windows = [-1, 1].map(|side| wings.iter().filter(|w| w.0 == side).count());
    let status = if supporting_windows.iter().all(|&count| count >= 3)
        && tail_supports(strongest.index as f64 * w.step, common)
    {
        RingingStatus::CoherentWings {
            spacing_hz,
            center_ppm: strongest.ppm,
            supporting_windows,
        }
    } else {
        RingingStatus::Inconclusive
    };
    (status, flags)
}
