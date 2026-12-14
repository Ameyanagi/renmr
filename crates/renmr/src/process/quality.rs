//! Screening checks for 1D absorption spectra. No structural assumptions.
use crate::{C, Dataset};

#[derive(Debug, Clone)]
pub struct Quality {
    /// Largest absolute excursion from background / quiet-region noise SD.
    pub snr: f64,
    /// Robust quiet-window estimate on the unfiltered real spectrum.
    pub noise_sd: f64,
    /// Largest downward excursion as a percentage of the absolute maximum.
    pub negative_percent: f64,
    /// 80th percentile absolute quiet-window level relative to the absolute maximum.
    pub baseline_percent: f64,
    /// Review prompts, not identification or purity scores.
    pub issues: Vec<String>,
}

pub(super) const MIN_TAIL_POINTS: usize = 512;

/// Restrict the check to the unfiltered part of the FID. A coherent oscillation
/// near the end of acquisition can be weak compared with the initial signal
/// and still produce visible termination ripples. Compare the strongest tail
/// Fourier bin against the median power and the early time-domain RMS.
pub(super) fn truncated(fid: &[C]) -> bool {
    if fid.len() < MIN_TAIL_POINTS {
        return false;
    }
    let n = (fid.len() / 8).min(1024);
    let early = fid[..n].iter().map(|z| z.norm_sqr()).sum::<f64>();
    let mut tail = fid[fid.len() - n..].to_vec();
    if tail.iter().map(|z| z.norm_sqr()).sum::<f64>() < early * 0.0001 {
        return false;
    }
    rustfft::FftPlanner::new()
        .plan_fft_forward(n)
        .process(&mut tail);
    let mut power = tail.iter().map(|z| z.norm_sqr()).collect::<Vec<_>>();
    let max = power.iter().copied().fold(0., f64::max);
    let median = *power.select_nth_unstable_by(n / 2, f64::total_cmp).1;
    max > median * 40. && max > early * n as f64 * 0.00005
}

pub(super) fn window_count(points: usize) -> usize {
    (points / 32).clamp(1, 64)
}

/// Quiet-window noise SD, background level and baseline drift, in signal units.
pub(super) fn background<T>(data: &[T], signal: impl Fn(&T) -> f64) -> (f64, f64, f64) {
    let n = window_count(data.len());
    let mut scratch = Vec::with_capacity(data.len().div_ceil(n));
    let mut windows = Vec::with_capacity(n);
    for i in 0..n {
        let block = &data[i * data.len() / n..(i + 1) * data.len() / n];
        scratch.clear();
        scratch.extend(block.iter().map(&signal));
        let mid = block.len() / 2;
        let level = *scratch.select_nth_unstable_by(mid, f64::total_cmp).1;
        for v in &mut scratch {
            *v = (*v - level).abs()
        }
        let sd = 1.4826 * *scratch.select_nth_unstable_by(mid, f64::total_cmp).1;
        windows.push((sd, level));
    }
    windows.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let noise = windows[n / 3].0;
    let quiet = &mut windows[..n.div_ceil(2)];
    quiet.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let level = quiet[quiet.len() / 2].1;
    quiet.sort_unstable_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
    let drift = quiet[quiet.len() * 4 / 5].1.abs();
    (noise, level, drift)
}

/// Measure the displayed real channel, including any manual corrections.
/// The quiet-window estimate avoids scoring a spectrum against a proposed molecule.
pub fn quality(trace: &Dataset) -> Option<Quality> {
    let mixed_sign = super::phase_sensitive(trace);
    let data = &trace.data;
    if !trace.processed || trace.axes.len() != 1 || data.len() < 64 {
        return None;
    }
    let (noise, level, drift) = background(data, |z| z.re);
    let min = data.iter().map(|z| z.re).fold(f64::INFINITY, f64::min);
    let max = data.iter().map(|z| z.re).fold(f64::NEG_INFINITY, f64::max);
    let height = (max - level).max(level - min);
    let scale = max.abs().max(min.abs()).max(f64::MIN_POSITIVE);
    let snr = if noise > 0. {
        height / noise
    } else if height > 0. {
        f64::INFINITY
    } else {
        0.
    };
    let negative_percent = 100. * (-min).max(0.) / scale;
    let baseline_percent = 100. * drift / scale;
    let mut issues: Vec<String> = trace
        .warnings
        .iter()
        .filter(|s| {
            s.starts_with("Automatic phase")
                || s.starts_with("FID tail")
                || s.contains("delay is unknown")
                || s.contains("delay unavailable")
        })
        .cloned()
        .collect();
    if height == 0. {
        issues.push("No resolved signal. Check the input and acquisition.".into());
    } else if snr < 10. {
        issues.push("Low peak S/N. Verify weak lines before assignment.".into());
    }
    if drift > (3. * noise).max(scale * 0.003) {
        issues.push("Baseline offset or drift. Compare with correction off.".into());
    }
    if !mixed_sign && level - min > (6. * noise).max(height * 0.02) {
        issues.push("Negative signal. Check phase unless negative peaks are expected.".into());
    }
    if mixed_sign && !issues.iter().any(|s| s.contains("polarity")) {
        issues.push("Mixed signs. Verify polarity against a known peak.".into());
    }
    Some(Quality {
        snr,
        noise_sd: noise,
        negative_percent,
        baseline_percent,
        issues,
    })
}
