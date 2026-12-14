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
