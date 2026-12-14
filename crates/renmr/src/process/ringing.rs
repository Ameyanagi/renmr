//! Diagnose finite-acquisition sidelobes on complex 1D spectra.
use super::{Peak, filter_delay, phase, quality};
use crate::{C, Dataset};
use std::f64::consts::TAU;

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

/// Screen for truncation sidelobes without changing the data or picks.
/// Return only suspected lobes, ordered by index in `peaks`. The spectrum
/// must be the complex FFT of `raw`, retaining the whole frequency grid,
/// with at least two samples per oscillation (2× zero filling or more).
/// Inconclusive checks return no flags. A genuine weak component can overlap
/// a lobe, so keep the original trace and picks available for inspection.
pub fn check_ringing(raw: &Dataset, spectrum: &Dataset, peaks: &[Peak]) -> Vec<RingingCheck> {
    let ([a], [b]) = (raw.axes.as_slice(), spectrum.axes.as_slice()) else {
        return vec![];
    };
    let Ok(delay) = filter_delay(a) else {
        return vec![];
    };
    if raw.processed
        || !spectrum.processed
        || a.points != raw.data.len()
        || b.points != spectrum.data.len()
        || a.width_hz != b.width_hz
        || a.nucleus != b.nucleus
        || a.frequency_mhz != b.frequency_mhz
        || peaks.len() < 2
        || b.points < 2 * a.points
        || !b.points.is_multiple_of(a.points)
        || !quality::truncated(&raw.data[delay..])
        || spectrum.data.iter().all(|z| z.im == 0.)
    {
        return vec![];
    }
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
    parents.retain(|&(_, center, _, amp)| {
        let sign = if a.conjugate { 1. } else { -1. };
        let step = C::from_polar(1., sign * TAU * (center / n - 0.5));
        let mut rot = C::ONE;
        let mut sum = C::ZERO;
        for z in tail {
            sum += z * rot;
            rot *= step;
        }
        sum.norm() / tail.len() as f64 > 0.25 * TAU * amp.norm() / n
    });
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
        if let Some(r) = best {
            flags.push(r);
        }
    }
    flags
}
