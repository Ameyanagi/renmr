//! Optional local review of a single picked line. Never a calibration input.
use super::{Dataset, Peak, local_peak};

#[derive(Clone, Copy, Debug)]
pub struct LocalLineArea {
    /// Signed apparent area of the feature in the box, in intensity × ppm.
    pub area: f64,
    /// Repeat using a narrower fit support. Sensitivity check, not an error bound.
    pub inner_area: f64,
    /// Repeat using a quadratic background on the outer support.
    pub curved_area: f64,
    pub center_ppm: f64,
    pub fwhm_ppm: f64,
    /// Fitted local background intensity at the line center.
    pub background: f64,
    /// Signed amplitude above the fitted local background.
    pub height: f64,
    /// Background change per ppm, positive toward higher ppm.
    pub slope: f64,
    /// Samples used for the outer fit, high ppm first.
    pub support_ppm: [f64; 2],
}

#[derive(Clone, Copy)]
struct Profile {
    center: f64,
    half: f64,
    height: f64,
    floor: f64,
    slope: f64,
    rms: f64,
    worst: f64,
}

enum Model {
    Lorentz,
    Gaussian,
    Curved,
}

fn fit(y: &[f64], width: f64, model: Model) -> Profile {
    // Symmetric samples make intercept and slope orthogonal. Project them
    // out and solve for amplitude at each candidate center and half width.
    let n = y.len() as f64;
    let samples = || {
        y.iter()
            .enumerate()
            .map(|(i, &v)| (i as f64 - (n - 1.) / 2., v))
    };
    let xx = n * (n * n - 1.) / 12.;
    let mean = y.iter().sum::<f64>() / n;
    let xy = samples().map(|(x, v)| x * v).sum::<f64>();
    // The additional quadratic term is orthogonal to both x and 1.
    let q = |x: f64| x * x - xx / n;
    let qq = samples().map(|(x, _)| q(x).powi(2)).sum::<f64>();
    let qy = samples().map(|(x, v)| q(x) * v).sum::<f64>();
    let trial = |center: f64, half: f64| {
        let line = |x: f64| {
            let t = ((x - center) / half).powi(2);
            match model {
                Model::Gaussian => (-std::f64::consts::LN_2 * t).exp(),
                _ => 1. / (1. + t),
            }
        };
        let mut qk = 0.;
        let (mut k, mut xk, mut kk, mut yk) = (0., 0., 0., 0.);
        for (x, v) in samples() {
            let t = line(x);
            k += t;
            qk += q(x) * t;
            xk += x * t;
            kk += t * t;
            yk += v * t;
        }
        let weight = if matches!(model, Model::Curved) {
            1. / qq
        } else {
            0.
        };
        let height = (yk - k * mean - xy * xk / xx - weight * qy * qk)
            / (kk - k * k / n - xk * xk / xx - weight * qk * qk);
        let curve = weight * (qy - height * qk);
        let intercept = mean - height * k / n;
        let slope = (xy - height * xk) / xx;
        let (mut sum, mut worst) = (0., 0_f64);
        for (x, v) in samples() {
            let e = v - (intercept + slope * x + curve * q(x) + height * line(x));
            sum += e * e;
            worst = worst.max(e.abs());
        }
        Profile {
            center,
            half,
            height,
            slope,
            floor: intercept + slope * center + curve * q(center),
            rms: (sum / n).sqrt(),
            worst,
        }
    };
    // Halve the grid spacing around the best center and half width.
    // Subsample precision matters when the peak dwarfs the noise.
    let mut best = trial(0., width / 2.);
    let mut step = width / 4.;
    for _ in 0..21 {
        let current = best;
        for dx in [-step, 0., step] {
            for dw in [-step, 0., step] {
                if dx != 0. || dw != 0. {
                    let p = trial(current.center + dx, current.half + dw);
                    if p.rms < best.rms {
                        best = p;
                    }
                }
            }
        }
        step *= 0.5;
    }
    best
}

fn supported(best: Profile, width: f64, sd: f64) -> bool {
    // Require a well sampled, locally prominent line. Reject fits pinned
    // to a search limit or whose residuals exceed the quiet-region noise.
    best.height >= 12. * sd
        && best.half >= 2.
        && best.center.abs() <= (0.2 * width).max(1.)
        && (0.28..0.9).contains(&(best.half / width))
        && best.rms <= 1.5 * sd
        && best.worst <= 4.5 * sd
}

/// Review a single Lorentzian feature against an affine local background. Supply all
/// measured picks and the quiet-region SD of the real channel. Requires a
/// single picked extremum in the box, at least four samples per fitted
/// FWHM, a fitted height of at least 12 SD above local background, space
/// on both sides and stable area across windows and backgrounds.
///
/// The model extends beyond its support to the requested boundaries. This
/// is neither the integral of the data nor evidence of a pure component.
/// Coincident peaks, baseline curvature and other line shapes can bias both
/// fits together. Keep the measured integral and its warnings unchanged.
pub fn local_line_area(
    s: &Dataset,
    peaks: &[Peak],
    a_ppm: f64,
    b_ppm: f64,
    noise_sd: f64,
) -> Option<LocalLineArea> {
    let [axis] = s.axes.as_slice() else {
        return None;
    };
    let n = s.data.len();
    let step = axis.step_ppm();
    if !s.processed
        || n < 3
        || axis.points != n
        || !a_ppm.is_finite()
        || !b_ppm.is_finite()
        || !noise_sd.is_finite()
        || noise_sd <= 0.
        || !step.is_finite()
        || step <= 0.
    {
        return None;
    }
    let (high, low) = (a_ppm.max(b_ppm), a_ppm.min(b_ppm));
    let mut inside = peaks.iter().filter(|p| (low..=high).contains(&p.ppm));
    let pick = inside.next()?;
    let i = pick.index;
    if inside.next().is_some()
        || i == 0
        || i >= n - 1
        || high > axis.ppm(0)
        || low < axis.ppm(n - 1)
    {
        return None;
    }
    let sign = pick.height.signum();
    let center = axis.ppm(i);
    let left = (high - center) / step;
    let right = (center - low) / step;
    let radius = (left.min(right) as usize).min(i).min(n - 1 - i);
    let measured = local_peak(s, i, sign, true)?;
    if radius < 8 || (measured.ppm - pick.ppm).abs() > 0.5 * step {
        return None;
    }
    // Seed width from half the prominence on each side, not from the
    // absolute height, which can be dominated by a distant parent tail.
    let y: Vec<_> = s.data[i - radius..=i + radius]
        .iter()
        .map(|z| sign * z.re)
        .collect();
    let half_span = |side: isize| {
        let at = |d: usize| y[(radius as isize + side * d as isize) as usize];
        let minimum = (1..=radius).map(at).fold(y[radius], f64::min);
        let half = minimum.midpoint(y[radius]);
        let d = (1..=radius).find(|&d| at(d) <= half)?;
        Some(d as f64 - (half - at(d)) / (at(d - 1) - at(d)))
    };
    let width = half_span(-1)? + half_span(1)?;
    // Fit only within the box, over roughly ±3 and ±2 observed FWHM.
    let outer = radius.min((3. * width).round() as usize);
    let inner = (2. * width).round() as usize;
    if inner < 6 || outer < inner + 3 {
        return None;
    }
    let model = |r, m| fit(&y[radius - r..=radius + r], width, m);
    let p = model(outer, Model::Lorentz);
    if !supported(p, width, noise_sd) {
        return None;
    }
    let narrow = model(inner, Model::Lorentz);
    if !supported(narrow, width, noise_sd) {
        return None;
    }
    // Integrate only the modeled Lorentzian between the exact limits.
    let integral = |p: Profile| {
        sign * step
            * p.height
            * p.half
            * (((left + p.center) / p.half).atan() + ((right - p.center) / p.half).atan())
    };
    let inner_area = integral(narrow);
    let area = integral(p);
    if (left + p.center).min(right - p.center) < 5. * p.half
        || (inner_area / area - 1.).abs() > 0.08
    {
        return None;
    }
    // Veto a background-sensitive result or a competitive Gaussian.
    // The SSE margin is a heuristic: samples may be correlated.
    let curved_area = integral(model(outer, Model::Curved));
    let gaussian = model(outer, Model::Gaussian);
    let advantage =
        (2 * outer + 1) as f64 * (gaussian.rms.powi(2) - p.rms.powi(2)) / noise_sd.powi(2);
    if advantage < 9. || (curved_area / area - 1.).abs() > 0.12 {
        return None;
    }
    Some(LocalLineArea {
        area,
        inner_area,
        curved_area,
        center_ppm: center - p.center * step,
        fwhm_ppm: 2. * p.half * step,
        background: sign * p.floor,
        height: sign * p.height,
        slope: -sign * p.slope / step,
        support_ppm: [axis.ppm(i - outer), axis.ppm(i + outer)],
    })
}
