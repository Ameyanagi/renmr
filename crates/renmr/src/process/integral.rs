//! Signed integration of linearly interpolated samples and endpoint diagnostics.
use crate::Dataset;

/// The endpoint line is an optional sensitivity check. Its areas are not
/// additive across a split, since each side gets a different straight line.
#[derive(Clone, Copy, Debug)]
pub struct IntegralReview {
    /// Signed area relative to zero, in intensity × ppm.
    pub area: f64,
    /// Signed area relative to the straight line through the two endpoints.
    pub above_line: f64,
    /// Interpolated intensity at the high-ppm and low-ppm boundaries, in that order.
    pub heights: [f64; 2],
}

impl IntegralReview {
    /// A different sign with a straight baseline makes even the direction uncertain.
    pub fn sign_changed(self) -> bool {
        (self.area > 0. && self.above_line < 0.) || (self.area < 0. && self.above_line > 0.)
    }
}

struct Interval<'a> {
    s: &'a Dataset,
    a: f64,
    b: f64,
}

impl<'a> Interval<'a> {
    fn new(s: &'a Dataset, x: f64, y: f64) -> Option<Self> {
        let [axis] = s.axes.as_slice() else {
            return None;
        };
        if !s.processed || s.data.len() < 2 || !x.is_finite() || !y.is_finite() {
            return None;
        }
        let index =
            |ppm: f64| ((axis.ppm(0) - ppm) / axis.step_ppm()).clamp(0., (s.data.len() - 1) as f64);
        let (a, b) = (index(x.max(y)), index(x.min(y)));
        (a < b).then_some(Self { s, a, b })
    }

    fn height(&self, at: f64) -> f64 {
        let i = (at as usize).min(self.s.data.len() - 2);
        let left = self.s.data[i].re;
        left + (at - i as f64) * (self.s.data[i + 1].re - left)
    }
}

/// Trapezoidal integral in intensity × ppm, clipped to the acquired band.
/// An empty intersection contributes zero.
pub fn integrate(s: &Dataset, a_ppm: f64, b_ppm: f64) -> f64 {
    integral_review(s, a_ppm, b_ppm).map_or(0., |v| v.area)
}

/// Compare the measured area to an endpoint-line estimate over identical
/// bounds. Tails, noise or overlapping signals can bias either endpoint.
pub fn integral_review(s: &Dataset, a_ppm: f64, b_ppm: f64) -> Option<IntegralReview> {
    let range = Interval::new(s, a_ppm, b_ppm)?;
    Some(measure(&range))
}

fn measure(range: &Interval<'_>) -> IntegralReview {
    let s = range.s;
    let (a, b) = (range.a, range.b);
    let mut area = 0.;
    for i in a.floor() as usize..b.ceil() as usize {
        let l = (a - i as f64).max(0.);
        let r = (b - i as f64).min(1.);
        area += (r - l) * (s.data[i].re + 0.5 * (l + r) * (s.data[i + 1].re - s.data[i].re));
    }
    let step = s.axes[0].step_ppm();
    area *= step;
    let heights = [range.height(a), range.height(b)];
    let above_line = area - (b - a) * step * heights[0].midpoint(heights[1]);
    IntegralReview {
        area,
        above_line,
        heights,
    }
}

/// Sensitivity checks on the original bounds. They never change an area or
/// identify a component. Pass the quiet-region SD of the real trace.
#[derive(Clone, Copy, Debug)]
pub struct IntegralDiagnostics {
    pub review: IntegralReview,
    /// Endpoints high relative to zero, high ppm first. An offset or a
    /// neighboring line can also raise an endpoint.
    pub high_edges: [bool; 2],
    /// The endpoint line reverses the area sign, or changes it by more
    /// than 15% with an endpoint mean above three noise SDs in magnitude.
    pub baseline_sensitive: bool,
}

const EDGE_FRACTION: f64 = 0.10;

/// Flag either sign above six noise SDs and at least a tenth of the largest
/// absolute intensity inside this interval. Use signal_at_cut to compare a
/// shared edge with the baseline across both ranges.
pub fn integral_diagnostics(
    s: &Dataset,
    a_ppm: f64,
    b_ppm: f64,
    noise_sd: f64,
) -> Option<IntegralDiagnostics> {
    let range = Interval::new(s, a_ppm, b_ppm)?;
    let review = measure(&range);
    let [high, low] = review.heights;
    let peak = (range.a.ceil() as usize..=range.b.floor() as usize)
        .map(|i| s.data[i].re.abs())
        .fold(high.abs().max(low.abs()), f64::max);
    let floor = 6. * noise_sd;
    let high_edges = review
        .heights
        .map(|y| y.abs() > floor && y.abs() >= EDGE_FRACTION * peak);
    // A long interval magnifies even random endpoint errors. Require a
    // large excursion, and gate ordinary shifts on the endpoint mean.
    let baseline_sensitive = peak > floor
        && (review.sign_changed()
            || (high.midpoint(low).abs() > 3. * noise_sd
                && (review.area - review.above_line).abs() > 0.15 * review.area.abs()));
    Some(IntegralDiagnostics {
        review,
        high_edges,
        baseline_sensitive,
    })
}

/// Warn about a shared boundary with appreciable signal above or below
/// the outer endpoints' line. Pass the quiet-region SD on the real trace.
/// Opposite signs can cancel. This cannot prove separation or overlap.
pub fn signal_at_cut(s: &Dataset, a_ppm: f64, cut_ppm: f64, b_ppm: f64, noise_sd: f64) -> bool {
    let Some(range) = Interval::new(s, a_ppm, b_ppm) else {
        return false;
    };
    let axis = &s.axes[0];
    let cut = (axis.ppm(0) - cut_ppm) / axis.step_ppm();
    let (a, b) = (range.a, range.b);
    if !(a < cut && cut < b) {
        return false;
    }
    let left = range.height(a);
    let slope = (range.height(b) - left) / (b - a);
    let deviation = |i: f64, y: f64| (y - left - (i - a) * slope).abs();
    let signal = deviation(cut, range.height(cut));
    if signal <= 6. * noise_sd {
        return false;
    }
    // Either side can be much smaller. A large neighbor on just one side
    // must not hide a cut through a weak peak.
    let mut maxima = [signal; 2];
    for i in a.ceil() as usize..=b.floor() as usize {
        let side = usize::from(i as f64 > cut);
        maxima[side] = maxima[side].max(deviation(i as f64, s.data[i].re));
    }
    signal >= EDGE_FRACTION * maxima[0].min(maxima[1])
}

/// Signed 2D rectangular cross-peak volume integral and perimeter baseline check.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Volume2D {
    /// Signed 2D bilinear integral relative to zero, in intensity × ppm².
    pub volume: f64,
    /// Positive contribution inside the integration box (>= 0).
    pub positive_volume: f64,
    /// Negative contribution inside the integration box (<= 0).
    pub negative_volume: f64,
    /// Mean intensity around the perimeter of the integration box.
    pub border_mean: f64,
    /// Mean absolute intensity around the perimeter of the integration box.
    pub border_abs_mean: f64,
    /// Volume after subtracting a flat offset equal to `border_mean`.
    pub above_border: f64,
    /// True when perimeter intensity flips the volume sign, shifts it by > 15%,
    /// or shows appreciable opposite-sign edge cuts.
    pub border_sensitive: bool,
    /// True when opposing positive and negative lobes inside the box cancel
    /// appreciably (`min(pos, |neg|) >= 0.20 * max(pos, |neg|)`).
    pub mixed_sign: bool,
}

/// Exact bilinear 2D volume integral over `[x_ppm[0]..x_ppm[1]] × [y_ppm[0]..y_ppm[1]]`,
/// clipped to the acquired 2D plane. Returns `None` for non-2D, unprocessed,
/// non-finite, or empty-intersection inputs.
pub fn integrate_2d(s: &Dataset, x_ppm: [f64; 2], y_ppm: [f64; 2]) -> Option<Volume2D> {
    let [ax, ay] = s.axes.as_slice() else {
        return None;
    };
    if !s.processed
        || ax.points < 2
        || ay.points < 2
        || s.data.len() < ax.points * ay.points
        || !x_ppm.iter().all(|v| v.is_finite())
        || !y_ppm.iter().all(|v| v.is_finite())
    {
        return None;
    }
    let step_x = ax.step_ppm();
    let step_y = ay.step_ppm();
    if step_x <= 0. || step_y <= 0. {
        return None;
    }
    let idx = |axis: &crate::Axis, ppm: f64| {
        ((axis.ppm(0) - ppm) / axis.step_ppm()).clamp(0., (axis.points - 1) as f64)
    };
    let (xa, xb) = (
        idx(ax, x_ppm[0].max(x_ppm[1])),
        idx(ax, x_ppm[0].min(x_ppm[1])),
    );
    let (ya, yb) = (
        idx(ay, y_ppm[0].max(y_ppm[1])),
        idx(ay, y_ppm[0].min(y_ppm[1])),
    );
    if !(xa < xb && ya < yb) {
        return None;
    }

    let nx = ax.points;
    let ny = ay.points;
    let sample_at = |fx: f64, fy: f64| -> f64 {
        let ix = (fx.floor() as usize).min(nx - 2);
        let iy = (fy.floor() as usize).min(ny - 2);
        let u = (fx - ix as f64).clamp(0., 1.);
        let v = (fy - iy as f64).clamp(0., 1.);
        let k = iy * nx + ix;
        let f00 = s.data[k].re;
        let f10 = s.data[k + 1].re;
        let f01 = s.data[k + nx].re;
        let f11 = s.data[k + nx + 1].re;
        (1. - u) * (1. - v) * f00 + u * (1. - v) * f10 + (1. - u) * v * f01 + u * v * f11
    };

    let mut vol_cells = 0.0_f64;
    let mut pos_cells = 0.0_f64;
    let mut neg_cells = 0.0_f64;
    let mut peak_abs = 0.0_f64;

    let j_start = ya.floor() as usize;
    let j_end = (yb.ceil() as usize).min(ny - 1);
    let i_start = xa.floor() as usize;
    let i_end = (xb.ceil() as usize).min(nx - 1);

    for j in j_start..j_end {
        let yl = (ya - j as f64).max(0.);
        let yr = (yb - j as f64).min(1.);
        let dy = yr - yl;
        if dy <= 0. {
            continue;
        }
        let vm = 0.5 * (yl + yr);
        let row0 = j * nx;
        let row1 = (j + 1) * nx;
        for i in i_start..i_end {
            let xl = (xa - i as f64).max(0.);
            let xr = (xb - i as f64).min(1.);
            let dx = xr - xl;
            if dx <= 0. {
                continue;
            }
            let um = 0.5 * (xl + xr);
            let f00 = s.data[row0 + i].re;
            let f10 = s.data[row0 + i + 1].re;
            let f01 = s.data[row1 + i].re;
            let f11 = s.data[row1 + i + 1].re;
            let val = (1. - um) * (1. - vm) * f00
                + um * (1. - vm) * f10
                + (1. - um) * vm * f01
                + um * vm * f11;
            let contrib = dx * dy * val;
            vol_cells += contrib;
            if contrib >= 0. {
                pos_cells += contrib;
            } else {
                neg_cells += contrib;
            }
            peak_abs = peak_abs.max(val.abs());
        }
    }

    // Perimeter signed and absolute averages along the 4 edges in sample steps.
    let mut border_sum = 0.0_f64;
    let mut border_abs_sum = 0.0_f64;
    let mut border_weight = 0.0_f64;
    let x_steps = ((xb - xa).ceil() as usize).max(1);
    let dx_step = (xb - xa) / x_steps as f64;
    for k in 0..x_steps {
        let fx = xa + (k as f64 + 0.5) * dx_step;
        let a = sample_at(fx, ya);
        let b = sample_at(fx, yb);
        border_sum += (a + b) * dx_step;
        border_abs_sum += (a.abs() + b.abs()) * dx_step;
        border_weight += 2.0 * dx_step;
    }
    let y_steps = ((yb - ya).ceil() as usize).max(1);
    let dy_step = (yb - ya) / y_steps as f64;
    for k in 0..y_steps {
        let fy = ya + (k as f64 + 0.5) * dy_step;
        let a = sample_at(xa, fy);
        let b = sample_at(xb, fy);
        border_sum += (a + b) * dy_step;
        border_abs_sum += (a.abs() + b.abs()) * dy_step;
        border_weight += 2.0 * dy_step;
    }
    let border_mean = if border_weight > 0. {
        border_sum / border_weight
    } else {
        0.0
    };
    let border_abs_mean = if border_weight > 0. {
        border_abs_sum / border_weight
    } else {
        0.0
    };

    let cell_area = step_x * step_y;
    let volume = vol_cells * cell_area;
    let positive_volume = pos_cells * cell_area;
    let negative_volume = neg_cells * cell_area;
    let box_area_ppm2 = (xb - xa) * (yb - ya) * cell_area;
    let above_border = volume - border_mean * box_area_ppm2;
    let sign_flipped = (volume > 0. && above_border < 0.) || (volume < 0. && above_border > 0.);
    let border_sensitive = peak_abs > 0.
        && (sign_flipped
            || (border_mean.abs() > 0.03 * peak_abs
                && (volume - above_border).abs() > 0.15 * volume.abs())
            || border_abs_mean > 0.08 * peak_abs);
    let pos_mag = positive_volume.abs();
    let neg_mag = negative_volume.abs();
    let dom = pos_mag.max(neg_mag);
    let mixed_sign = dom > 0. && pos_mag.min(neg_mag) >= 0.20 * dom;

    Some(Volume2D {
        volume,
        positive_volume,
        negative_volume,
        border_mean,
        border_abs_mean,
        above_border,
        border_sensitive,
        mixed_sign,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Axis, C};

    fn plane(nx: usize, ny: usize, fill: impl Fn(usize, usize) -> f64) -> Dataset {
        let mut data = Vec::with_capacity(nx * ny);
        for j in 0..ny {
            for i in 0..nx {
                data.push(C::new(fill(i, j), 0.));
            }
        }
        Dataset {
            axes: vec![
                Axis {
                    nucleus: "1H".into(),
                    points: nx,
                    frequency_mhz: 500.,
                    width_hz: 5000.,
                    center_ppm: 5.,
                    ..Default::default()
                },
                Axis {
                    nucleus: "13C".into(),
                    points: ny,
                    frequency_mhz: 125.,
                    width_hz: 12500.,
                    center_ppm: 50.,
                    ..Default::default()
                },
            ],
            data,
            processed: true,
            ..Default::default()
        }
    }

    #[test]
    fn integrate_2d_exact_constant_plane_and_border_sensitivity() {
        let s = plane(51, 51, |_, _| 3.0);
        let v = integrate_2d(&s, [6.5, 4.5], [65.0, 45.0]).expect("constant volume");
        let expected = 3.0 * 2.0 * 20.0;
        assert!((v.volume - expected).abs() < 1e-9, "got {}", v.volume);
        assert!((v.border_mean - 3.0).abs() < 1e-9);
        assert!(v.above_border.abs() < 1e-9);
        assert!(v.border_sensitive);
    }

    #[test]
    fn integrate_2d_distinguishes_positive_and_negative_peaks_with_clean_border() {
        let s = plane(65, 65, |i, j| {
            let d1 = ((i as f64 - 20.).powi(2) + (j as f64 - 20.).powi(2)) / 3.0;
            let d2 = ((i as f64 - 45.).powi(2) + (j as f64 - 45.).powi(2)) / 3.0;
            100. * (-d1).exp() - 50. * (-d2).exp()
        });
        let p1x = s.axes[0].ppm(20);
        let p1y = s.axes[1].ppm(20);
        let v1 = integrate_2d(&s, [p1x + 1.0, p1x - 1.0], [p1y + 10.0, p1y - 10.0]).unwrap();
        assert!(v1.volume > 0.);
        assert!(!v1.border_sensitive);

        let p2x = s.axes[0].ppm(45);
        let p2y = s.axes[1].ppm(45);
        let v2 = integrate_2d(&s, [p2x + 1.0, p2x - 1.0], [p2y + 10.0, p2y - 10.0]).unwrap();
        assert!(v2.volume < 0.);
        assert!(!v2.border_sensitive);
        // Volume ratio should closely match the 2:1 amplitude ratio
        assert!(((v1.volume / -v2.volume) - 2.0).abs() < 0.05);
    }

    #[test]
    fn integrate_2d_rejects_empty_and_out_of_range_boxes() {
        let s = plane(21, 21, |_, _| 1.0);
        assert!(integrate_2d(&s, [5.0, 5.0], [50.0, 40.0]).is_none());
        assert!(integrate_2d(&s, [99.0, 80.0], [50.0, 40.0]).is_none());
        assert!(integrate_2d(&s, [f64::NAN, 4.0], [50.0, 40.0]).is_none());
    }

    #[test]
    fn integrate_2d_flags_mixed_sign_cancellation_and_opposite_edge_cuts() {
        // Antiphase pair inside the same box cancels net volume and must set mixed_sign.
        let s = plane(65, 65, |i, j| {
            let d1 = ((i as f64 - 28.).powi(2) + (j as f64 - 32.).powi(2)) / 3.0;
            let d2 = ((i as f64 - 36.).powi(2) + (j as f64 - 32.).powi(2)) / 3.0;
            100. * (-d1).exp() - 100. * (-d2).exp()
        });
        let cx = s.axes[0].ppm(32);
        let cy = s.axes[1].ppm(32);
        let v = integrate_2d(&s, [cx + 2.0, cx - 2.0], [cy + 15.0, cy - 15.0]).unwrap();
        assert!(v.mixed_sign, "expected antiphase box to flag mixed_sign");
        assert!(v.volume.abs() < 0.05 * v.positive_volume);

        // Opposite-sign cuts on opposing edges cancel border_mean but trigger border_abs_mean.
        let s_edge = plane(41, 41, |i, _| i as f64 - 20.0);
        let cx2 = s_edge.axes[0].ppm(20);
        let cy2 = s_edge.axes[1].ppm(20);
        let ve = integrate_2d(&s_edge, [cx2 + 2.0, cx2 - 2.0], [cy2 + 10.0, cy2 - 10.0]).unwrap();
        assert!(ve.border_mean.abs() < 1e-6);
        assert!(ve.border_sensitive);
    }
}
