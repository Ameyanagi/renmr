//! Compare default 1D processing with Bruker 1r on the public CC0 panel.
//! Run python3 scripts/fetch-multinuclear.py, then
//! cargo run --locked --release -p renmr --example multinuclear > comparison.tsv
//!
//! Process all raw data and freeze automatic picks before reading any references.
//! No estimated shift, phase, gain or sign alignment is applied during scoring.
//! Vendor spectra reuse the same acquisitions and do not establish assignments.
//! Exclude rows marked "spacings only" or "no 1r" from calibrated comparisons.
//! A major peak is at least 20% of the highest positive reference sample.
//! Weak apices are 6 to <15 full-band robust SDs and can also be major.
//! Hits use one coarser digital bin or 1 Hz, whichever is larger.
//! top_error_hz compares the strongest vendor peak with a matching automatic
//! pick. strongest_error_hz compares the two highest peaks regardless of rank
//! changes. axis_offset_ppm is the display minus vendor axis at the vendor top.
use renmr::{
    Axis, Dataset, open,
    process::{self, Options, Peak, Quality},
};
use std::{collections::BTreeMap, error::Error, fs, path::Path};

struct Prediction {
    raw: Axis,
    display: Axis,
    pulse: String,
    solvent: String,
    real: Vec<f64>,
    magnitude: Vec<f64>,
    peaks: Vec<Peak>,
    quality: Quality,
    phase: Option<[f64; 2]>,
}

// Median-center each channel and use a full-band MAD independent of
// the quiet-window noise estimate used by the library's automatic picker.
fn centered(mut y: Vec<f64>) -> (Vec<f64>, f64) {
    let n = y.len() / 2;
    let mut work = y.clone();
    let median = *work.select_nth_unstable_by(n, f64::total_cmp).1;
    for (sample, tmp) in y.iter_mut().zip(&mut work) {
        *sample -= median;
        *tmp = sample.abs();
    }
    let noise = 1.4826 * *work.select_nth_unstable_by(n, f64::total_cmp).1;
    (y, noise)
}

fn gated(mut y: Vec<f64>, noise: f64) -> Vec<f64> {
    for v in &mut y {
        *v = v.signum() * (v.abs() - 3. * noise).max(0.);
    }
    y
}

fn predict(path: &Path, trial: bool) -> renmr::Result<Prediction> {
    let raw = open(path)?;
    if raw.processed || raw.axes.len() != 1 {
        return Err("expected one raw acquisition".into());
    }
    let (mut s, estimates) = process::process_with_estimates(&raw, &Options::default())?;
    let phase = estimates.direct;
    if trial && let Some(lb) = estimates.review_broadening_hz {
        s = process::process(
            &raw,
            &Options {
                // Match the field staged by the two-decimal trial button.
                lb_hz: Some((lb * 100.).round() / 100.),
                ..Default::default()
            },
        )?;
    }
    let peaks = process::auto_peaks(&s);
    let quality = process::quality(&s).ok_or("no 1D quality metrics")?;
    let (real, noise) = centered(s.data.iter().map(|z| z.re).collect());
    let (magnitude, spread) = centered(s.data.iter().map(|z| z.norm()).collect());
    Ok(Prediction {
        raw: raw.axes[0].clone(),
        display: s.axes[0].clone(),
        pulse: raw.experiment,
        solvent: raw.solvent,
        real: gated(real, noise),
        magnitude: gated(magnitude, spread),
        peaks,
        quality,
        phase,
    })
}

struct Calibration<'a> {
    raw: &'a Axis,
    display: &'a Axis,
    vendor: &'a Axis,
}
impl Calibration<'_> {
    // Physical Hz relative to the transmitter. The two ppm axes can have
    // different zero frequencies (BF1 vs SF), even with the same width.
    fn hz(&self, vendor_ppm: f64) -> f64 {
        (self.vendor.frequency_mhz - self.raw.frequency_mhz) * 1e6
            + self.vendor.frequency_mhz * vendor_ppm
            - self.raw.frequency_mhz * self.raw.center_ppm
    }
    fn display_ppm(&self, hz: f64) -> f64 {
        self.display.center_ppm + hz / self.display.frequency_mhz
    }
    fn shape(&self, real: &[f64], reference: &[f64]) -> [f64; 3] {
        let sample = |hz: f64| {
            let i = (0.5 - hz / self.raw.width_hz) * real.len() as f64;
            if i < 0. || i > (real.len() - 1) as f64 {
                return 0.;
            }
            let k = i.floor() as usize;
            real[k] + (real[(k + 1).min(real.len() - 1)] - real[k]) * i.fract()
        };
        let mut sums = [[0.; 3]; 3];
        for (i, &v) in reference.iter().enumerate() {
            let hz = self.hz(self.vendor.ppm(i));
            let y = sample(hz);
            for (s, (a, b)) in sums.iter_mut().zip([
                (y, v),
                (y.max(0.), v.max(0.)),
                (sample(-hz).max(0.), v.max(0.)),
            ]) {
                s[0] += a * b;
                s[1] += a * a;
                s[2] += b * b;
            }
        }
        sums.map(|[xy, xx, yy]| {
            if xx * yy > 0. {
                xy / (xx * yy).sqrt()
            } else {
                0.
            }
        })
    }
}

// Independent positive vendor apices above 6 SD, with a fall of 4 SD
// on both sides before encountering a taller line. Refine within one bin.
fn maxima(axis: &Axis, y: &[f64], noise: f64) -> Vec<(f64, f64)> {
    let mut peaks = Vec::new();
    for i in 1..y.len() - 1 {
        let h = y[i];
        if h <= 0. || h < 6. * noise || h <= y[i - 1] || h < y[i + 1] {
            continue;
        }
        let low = |&v: &f64| v <= h - 4. * noise;
        let shorter = |&&v: &&f64| v <= h;
        if !y[..i].iter().rev().take_while(shorter).any(low)
            || !y[i + 1..].iter().take_while(shorter).any(low)
        {
            continue;
        }
        let delta = (y[i + 1] - y[i - 1]) * 0.5 / (2. * h - y[i - 1] - y[i + 1]);
        peaks.push((axis.ppm(i) - delta * axis.step_ppm(), h));
    }
    peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
    peaks
}

// Higher vendor apices have priority. One automatic pick gets one match.
fn pair(targets: &[f64], observed: &[f64], tolerance: f64) -> Vec<Option<f64>> {
    let mut used = vec![false; observed.len()];
    targets
        .iter()
        .map(|&target| {
            let (i, &hit) = observed
                .iter()
                .enumerate()
                .filter(|(i, p)| !used[*i] && (**p - target).abs() <= tolerance)
                .min_by(|(_, a), (_, b)| (**a - target).abs().total_cmp(&(**b - target).abs()))?;
            used[i] = true;
            Some(hit - target)
        })
        .collect()
}

const METRICS: [&str; 23] = [
    "sf_mhz",
    "reference_snr",
    "reference_negative_pct",
    "signed_cos",
    "positive_cos",
    "mirror_cos",
    "magnitude_cos",
    "mirror_magnitude_cos",
    "reference_top_ppm",
    "axis_offset_ppm",
    "top_error_hz",
    "strongest_error_hz",
    "tolerance_hz",
    "major_total",
    "major_hit",
    "major_display_hit",
    "major_mae_hz",
    "weak_total",
    "weak_hit",
    "vendor_total",
    "vendor_hit",
    "display_hit",
    "top_display_error_ppm",
];

fn evaluate(p: &Prediction, vendor: &Dataset) -> [f64; METRICS.len()] {
    let axis = &vendor.axes[0];
    let c = Calibration {
        raw: &p.raw,
        display: &p.display,
        vendor: axis,
    };
    let (y, noise) = centered(vendor.data.iter().map(|z| z.re).collect());
    let reference = maxima(axis, &y, noise);
    let min = y.iter().copied().fold(0., f64::min);
    let max = y.iter().copied().fold(0., f64::max);
    let mut reference_shape = gated(y, noise);
    let [signed, pos, mirror] = c.shape(&p.real, &reference_shape);
    // Phase-insensitive orientation check. This channel never supplies picks.
    for v in &mut reference_shape {
        *v = v.abs();
    }
    let [_, mag, mag_mirror] = c.shape(&p.magnitude, &reference_shape);
    let tolerance = 1.0_f64
        .max(axis.width_hz / axis.points as f64)
        .max(p.display.width_hz / p.display.points as f64);
    let targets: Vec<_> = reference.iter().map(|&(ppm, _)| c.hz(ppm)).collect();
    let observed: Vec<_> = p
        .peaks
        .iter()
        .filter(|peak| peak.height > 0.)
        .map(|peak| (peak.ppm - p.display.center_ppm) * p.display.frequency_mhz)
        .collect();
    let errors = pair(&targets, &observed, tolerance);
    // The same locations compared as displayed, without converting SF to BF1.
    let displayed: Vec<_> = reference
        .iter()
        .map(|&(ppm, _)| (ppm - p.display.center_ppm) * p.display.frequency_mhz)
        .collect();
    let unadjusted = pair(&displayed, &observed, tolerance);
    let major = reference
        .iter()
        .take_while(|(_, h)| *h >= 0.2 * max)
        .count();
    let count = |x: &[Option<f64>]| x.iter().flatten().count() as f64;
    let hits = count(&errors[..major]);
    let mae = errors[..major]
        .iter()
        .flatten()
        .map(|e| e.abs())
        .sum::<f64>()
        / hits;
    let weak_start = reference.partition_point(|&(_, h)| h >= 15. * noise);
    let top = reference.first().map_or(f64::NAN, |p| p.0);
    let offset = c.display_ppm(c.hz(top)) - top;
    let error = errors.first().copied().flatten().unwrap_or(f64::NAN);
    let strongest = observed
        .first()
        .zip(targets.first())
        .map_or(f64::NAN, |(a, b)| a - b);
    [
        axis.frequency_mhz,
        max / noise,
        -100. * min / max.max(-min),
        signed,
        pos,
        mirror,
        mag,
        mag_mirror,
        top,
        offset,
        error,
        strongest,
        tolerance,
        major as f64,
        hits,
        count(&unadjusted[..major]),
        mae,
        (reference.len() - weak_start) as f64,
        count(&errors[weak_start..]),
        reference.len() as f64,
        count(&errors),
        count(&unadjusted),
        offset + error / p.display.frequency_mhz,
    ]
}

fn main() -> Result<(), Box<dyn Error>> {
    let trial = match std::env::args().nth(1).as_deref() {
        None => false,
        Some("--review-broadening") => true,
        _ => return Err("Usage: multinuclear [--review-broadening]".into()),
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/multinuclear");
    let mut frozen = BTreeMap::new();
    for case in fs::read_dir(root.join("input"))? {
        let case = case?;
        if !case.file_type()?.is_dir() {
            continue;
        }
        for exp in fs::read_dir(case.path())? {
            let exp = exp?;
            if !exp.file_type()?.is_dir() {
                continue;
            }
            let key = Path::new(&case.file_name()).join(exp.file_name());
            let prediction =
                predict(&exp.path(), trial).map_err(|e| format!("{}: {e}", key.display()))?;
            frozen.insert(key, prediction);
        }
    }
    if frozen.len() != 52 {
        return Err("Expected all 52 raw experiments. Run scripts/fetch-multinuclear.py.".into());
    }
    let index = fs::read_to_string(root.join("index.tsv"))?;
    println!(
        "case\texperiment\tnucleus\tcomparison\tpulse\tsolvent\tbf_mhz\tsnr\tnegative_pct\tbaseline_pct\tissues\tphase0\tphase1\tdefault_shift_ppm\tpositive_picks\ttop_ppm\t{}",
        METRICS.join("\t")
    );
    for line in index.lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let [case, _, experiment, _, nucleus, .., comparison] = fields.as_slice() else {
            return Err("Missing index columns".into());
        };
        let key = Path::new(case).join(experiment);
        let p = frozen
            .remove(&key)
            .ok_or_else(|| format!("No unique input {}", key.display()))?;
        if p.raw.nucleus != *nucleus {
            return Err(format!("{}: wrong nucleus", key.display()).into());
        }
        let folder = root.join("reference").join(&key);
        let metrics = if *comparison == "no 1r" {
            [f64::NAN; METRICS.len()]
        } else {
            let v = open(&folder).map_err(|e| format!("{}: {e}", key.display()))?;
            if !v.processed || v.axes.len() != 1 || v.axes[0].nucleus != *nucleus {
                return Err(format!("{}: unexpected vendor reference", key.display()).into());
            }
            evaluate(&p, &v)
        };
        let q = &p.quality;
        let [phase0, phase1] = p.phase.unwrap_or([f64::NAN; 2]);
        let positive: Vec<_> = p.peaks.iter().filter(|peak| peak.height > 0.).collect();
        let top = positive.first().map_or(f64::NAN, |peak| peak.ppm);
        print!(
            "{case}\t{experiment}\t{nucleus}\t{comparison}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.4}\t{}\t{phase0:.3}\t{phase1:.3}\t{:.7}\t{}\t{top:.7}",
            p.pulse,
            p.solvent,
            p.raw.frequency_mhz,
            q.snr,
            q.negative_percent,
            q.baseline_percent,
            q.issues.join(" | "),
            p.display.center_ppm - p.raw.center_ppm,
            positive.len()
        );
        for value in metrics {
            if value.is_finite() {
                print!("\t{value:.7}");
            } else {
                print!("\tNA");
            }
        }
        println!();
    }
    if !frozen.is_empty() {
        return Err("Raw inputs absent from index".into());
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_positive_and_reflected_controls_distinguish_phase_and_orientation() {
        let a = Axis {
            points: 10,
            width_hz: 10.,
            frequency_mhz: 100.,
            ..Default::default()
        };
        let y = [0., 0., 1., 3., 1., 0., 0., 0., 0., 0.];
        let reverse = [0., 0., 0., 0., 0., 0., 1., 3., 1., 0.];
        let calibration = Calibration {
            raw: &a,
            display: &a,
            vendor: &a,
        };
        let [signed, pos, mirror] = calibration.shape(&y, &y);
        assert!(signed > 0.999 && pos > 0.999 && mirror < 1e-10);
        let [signed, pos, mirror] = calibration.shape(&reverse, &y);
        assert!(signed < 1e-10 && pos < 1e-10 && mirror > 0.999);
        let [signed, pos, _] = calibration.shape(&y.map(|v| -v), &y);
        assert!(signed < -0.999 && pos == 0.);
    }

    #[test]
    fn shared_frequency_accounts_for_reference_and_display_shifts() {
        let raw = Axis {
            frequency_mhz: 100.,
            center_ppm: -60.,
            ..Default::default()
        };
        let display = Axis {
            center_ppm: -59.8,
            ..raw.clone()
        };
        let vendor = Axis {
            frequency_mhz: 100.0001,
            ..raw.clone()
        };
        let calibration = Calibration {
            raw: &raw,
            display: &display,
            vendor: &vendor,
        };
        let hz = calibration.hz(-6100. / vendor.frequency_mhz);
        assert!(hz.abs() < 1e-7);
        assert!((calibration.display_ppm(hz) + 59.8).abs() < 1e-8);
    }

    #[test]
    fn one_pick_cannot_explain_two_vendor_lines() {
        let errors = pair(&[10., 10.5, -40.], &[10.1, -38.], 1.);
        assert!(errors[0].is_some_and(|e| (e - 0.1).abs() < 1e-10));
        assert_eq!(&errors[1..], &[None, None]);
    }

    #[test]
    fn vendor_targets_exclude_noise_shallow_shoulders_and_negative_lobes() {
        let y = [0., 5., 0., 10., 7., 9., 0., -12., 0., 6., 0.];
        let axis = Axis {
            points: y.len(),
            width_hz: 11.,
            frequency_mhz: 100.,
            ..Default::default()
        };
        let peaks = maxima(&axis, &y, 1.);
        assert_eq!(peaks.len(), 2);
        assert_eq!(peaks[0].1, 10.);
        assert_eq!(peaks[1].1, 6.);
    }
}
