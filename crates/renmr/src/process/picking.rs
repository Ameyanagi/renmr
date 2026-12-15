use super::{Dataset, Peak, local_peak, phase_sensitive, quality};

/// Pick strict extrema with refined apices inside the inclusive ppm interval.
/// A positive or negative cutoff selects that polarity in absolute data units.
/// Zero follows the experiment's polarity. Return strongest absolute height first.
pub fn peaks_in_range(s: &Dataset, a_ppm: f64, b_ppm: f64, min_height: f64) -> Vec<Peak> {
    let [axis] = s.axes.as_slice() else {
        return vec![];
    };
    if !s.processed || s.data.len() < 3 {
        return vec![];
    }
    // Include the sample on either side of each boundary. The sub-bin apex
    // can be inside the interval even when its sample lies just outside.
    let step = axis.step_ppm();
    let index = |ppm: f64| (axis.ppm(0) - ppm) / step;
    let (a, b) = (index(a_ppm), index(b_ppm));
    let start = (a.min(b).floor() as usize).max(1);
    let end = (a.max(b).ceil() as usize).min(s.data.len() - 2);
    let range = a_ppm.min(b_ppm)..=a_ppm.max(b_ppm);
    let both = min_height == 0. && phase_sensitive(s);
    let mut peaks = Vec::new();
    for i in start..=end {
        let sign = if min_height < 0. || (both && s.data[i].re < 0.) {
            -1.
        } else {
            1.
        };
        if let Some(p) = local_peak(s, i, sign, true)
            && p.height.abs() >= min_height.abs()
            && range.contains(&p.ppm)
        {
            peaks.push(p);
        }
    }
    peaks.sort_unstable_by(|a, b| b.height.abs().total_cmp(&a.height.abs()));
    peaks
}

/// Automatic extrema on a 1D spectrum and the threshold used to find them.
#[derive(Clone, Debug, Default)]
pub struct PeakDetection {
    /// Strongest absolute height first. Edited spectra can contain both signs.
    pub peaks: Vec<Peak>,
    /// Minimum excursion from the quiet background after a triangular filter.
    pub threshold: f64,
}

/// Use the same noise estimator and smoothing for both the threshold and
/// the prominence test. The original real samples determine peak heights.
pub fn detect_peaks(s: &Dataset) -> PeakDetection {
    detect(s, phase_sensitive(s))
}

/// Detect both positive and negative 1D extrema regardless of pulse-program metadata.
/// Used for signed carbon-editing roles (DEPT-135, DEPTQ-135, APT) when `experiment`
/// metadata did not trigger automatic mixed-sign picking.
pub fn detect_signed_peaks(s: &Dataset) -> PeakDetection {
    detect(s, true)
}

impl PeakDetection {
    /// Return the usual automatic list and sorted sample indices passing the
    /// same filtered height and prominence checks in either polarity. A user
    /// may drag below zero even on an experiment normally picked positive.
    pub fn with_manual_review(s: &Dataset) -> (Self, Vec<usize>) {
        let mut detection = detect(s, true);
        let mut resolved: Vec<_> = detection.peaks.iter().map(|p| p.index).collect();
        resolved.sort_unstable();
        if !phase_sensitive(s) {
            detection.peaks.retain(|p| p.height > 0.);
        }
        (detection, resolved)
    }
}

fn detect(s: &Dataset, signed: bool) -> PeakDetection {
    if !s.processed || s.axes.len() != 1 || s.data.len() < 3 {
        return PeakDetection::default();
    }
    let mut smooth: Vec<_> = s.data.iter().map(|z| z.re).collect();
    for (i, w) in s.data.windows(3).enumerate() {
        smooth[i + 1] = (w[0].re + 2. * w[1].re + w[2].re) * 0.25;
    }
    let (noise, level, _) = quality::background(&smooth, |&y| y);
    let excursion = s
        .data
        .iter()
        .map(|z| (z.re - level).abs())
        .fold(0., f64::max);
    let threshold = (6. * noise).max(0.001 * excursion);
    for v in &mut smooth {
        *v -= level;
    }
    // Restrict the search to one noise window on each side so that slow
    // baseline wander cannot provide the missing valley of a shoulder.
    let radius = smooth.len().div_ceil(quality::window_count(smooth.len()));
    let mut peaks = Vec::new();
    for i in 1..smooth.len() - 1 {
        let sign = if signed && smooth[i] < 0. { -1. } else { 1. };
        let height = sign * smooth[i];
        if height < threshold || height <= sign * smooth[i - 1] || height < sign * smooth[i + 1] {
            continue;
        }
        // A resolved line must fall on both sides before encountering a
        // taller maximum. A shallow saddle on a strong line is a shoulder.
        let valley = height - threshold.max(0.03 * height);
        let below = |&v: &f64| sign * v <= valley;
        let no_higher = |&&v: &&f64| sign * v <= height;
        if !smooth[..i]
            .iter()
            .rev()
            .take(radius)
            .take_while(no_higher)
            .any(below)
            || !smooth[i + 1..]
                .iter()
                .take(radius)
                .take_while(no_higher)
                .any(below)
        {
            continue;
        }
        if let Some(mut p) = ((i - 1).max(1)..=(i + 1).min(s.data.len() - 2))
            .filter_map(|j| local_peak(s, j, sign, false))
            .max_by(|a, b| a.height.abs().total_cmp(&b.height.abs()))
        {
            // A noisy single sample can pull the apparent apex away from
            // a weak line's center. Keep its acquisition index for editing.
            if height < 30. * noise {
                let axis = &s.axes[0];
                let delta = super::refine(sign * smooth[i - 1], height, sign * smooth[i + 1]);
                let ppm = axis.ppm(i) - delta * axis.step_ppm();
                if (ppm - axis.ppm(p.index)).abs() <= axis.step_ppm() {
                    p.ppm = ppm;
                }
            }
            peaks.push(p);
        }
    }
    peaks.sort_unstable_by(|a, b| b.height.abs().total_cmp(&a.height.abs()));
    PeakDetection { peaks, threshold }
}

/// Pick resolved lines above six filtered quiet-window SDs and 0.1% of
/// the full excursion. Returns an empty list for raw FIDs or 2D spectra.
pub fn auto_peaks(s: &Dataset) -> Vec<Peak> {
    detect_peaks(s).peaks
}

#[cfg(test)]
mod tests;
