//! FID and spectrum processing. The original acquisition is never modified.
use crate::{Axis, C, Dataset, Mode, Result};
use rustfft::FftPlanner;
use std::f64::consts::{PI, TAU};

/// Smoothing model for one-dimensional real channels.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum BaselineMethod {
    #[default]
    Robust,
    Asls,
    Arpls,
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Options {
    /// Allow automatic phase and baseline correction on an imported 1D spectrum.
    /// Default off so opening a previously processed file preserves the data.
    pub reprocess_1d: bool,
    /// Estimate zero and first order phase on complex 1D spectra.
    pub auto_phase: bool,
    /// Explicit sign handling when pulse program metadata is missing or misleading.
    pub mixed_sign: Option<bool>,
    pub baseline: bool,
    pub baseline_method: BaselineMethod,
    /// Smoothing intervals on the direct axis. The robust complex 1D fit
    /// can sample up to four medians per interval, with at least 32 points each.
    pub baseline_anchors: usize,
    /// Try a provisional proton reference in CDCl₃ (TMS) or D₂O (DSS).
    pub auto_reference: bool,
    /// Direct exponential broadening. None chooses a nucleus-dependent default.
    pub lb_hz: Option<f64>,
    /// Additional direct phase in degrees at the carrier and across the full width.
    pub phase0: f64,
    pub phase1: f64,
    /// Reconstruct a signed real plane from raw paired quadrature.
    /// Magnitude mode remains the default for all 2D spectra.
    pub signed_2d: bool,
    /// Estimate both axes on paired, signed 2D acquisitions.
    pub auto_phase_2d: bool,
    /// Indirect phase in degrees at the carrier and across the full width.
    pub indirect_phase0: f64,
    pub indirect_phase1: f64,
    pub shift_ppm: f64,
    pub indirect_shift_ppm: f64,
    /// Multiply the number of acquired increments per dimension by this factor.
    pub zero_fill: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reprocess_1d: false,
            auto_phase: true,
            mixed_sign: None,
            baseline: true,
            baseline_method: BaselineMethod::default(),
            baseline_anchors: 48,
            auto_reference: true,
            lb_hz: None,
            phase0: 0.,
            phase1: 0.,
            signed_2d: false,
            auto_phase_2d: false,
            indirect_phase0: 0.,
            indirect_phase1: 0.,
            shift_ppm: 0.,
            indirect_shift_ppm: 0.,
            zero_fill: 2,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Peak {
    pub ppm: f64,
    pub height: f64,
    pub index: usize,
}

#[derive(Clone, Copy, Debug)]
pub struct Peak2D {
    pub x_ppm: f64,
    pub y_ppm: f64,
    pub height: f64,
}

/// Rotate from high to low ppm, pivoting at the transmitter frequency.
fn rotate(data: &mut [C], offset: f64, slope: f64) {
    let mut phase = C::from_polar(1., offset - slope / 2.);
    let step = C::from_polar(1., slope / data.len() as f64);
    for z in data {
        *z *= phase;
        phase *= step;
    }
}

mod carbon_reference;
mod carbon_type;
mod integral;
mod phase;
mod proton_phase;
mod ringing;
pub use carbon_reference::{CarbonReference, CarbonReferenceTier, carbon_reference};
pub use carbon_type::{
    CarbonEditKind, CarbonEditRole, CarbonEditSource, CarbonType, CarbonTyping, EditedPeak,
    classify_carbon_peak, cross_source_polarity_warnings,
};
mod proton_reference;
pub use integral::{
    IntegralDiagnostics, IntegralReview, Volume2D, integral_diagnostics, integral_review,
    integrate, integrate_2d, signal_at_cut,
};
pub use proton_reference::{
    ProtonReference, ProtonStandard, declared_proton_reference, proton_reference,
};
pub use ringing::{RingingCheck, RingingStatus, check_ringing, review_ringing};
mod local_line;
pub use local_line::{LocalLineArea, local_line_area};
mod picking;
pub use picking::{PeakDetection, auto_peaks, detect_peaks, detect_signed_peaks, peaks_in_range};
mod plane;

/// Common polarization-transfer and edited sequences may contain negative peaks.
pub fn phase_sensitive(trace: &Dataset) -> bool {
    if let Some(mixed) = trace.mixed_sign {
        return mixed;
    }
    let experiment = trace.experiment.to_ascii_lowercase();
    experiment.contains("dept")
        || experiment.contains("jmod")
        || experiment.contains("inept")
        || experiment.contains("edit")
        || experiment
            .split(|c: char| !c.is_ascii_alphanumeric())
            .any(|part| part.starts_with("apt"))
}

mod quality;
pub use quality::{Quality, quality};
mod baseline;
use baseline::baseline;

fn window_2d(index: usize, n: usize, signed: bool) -> f64 {
    let t = index as f64 / n as f64;
    if !signed {
        (PI * (0.1 + 0.9 * t)).sin().powi(2)
    } else if index == 0 {
        // The real spectrum corresponds to an even extension of the FID.
        // Its origin is shared by both halves.
        0.5
    } else {
        (PI * 0.5 * t).cos().powi(2)
    }
}

// States stores cosine and sine separately. In the echo pair the two signs
// of F1 evolution multiply the same F2 signal. Reflect the second and
// average to remove F2 dispersion.
fn signed_pair(a: C, b: C, axis: &Axis) -> C {
    let z = if axis.mode == Mode::EchoAntiecho {
        (a + b.conj()) * 0.5
    } else {
        C::new(a.re, b.re)
    };
    if axis.conjugate { z.conj() } else { z }
}

/// Signed reconstruction uses one F1 transform of the absorptive F2 channels.
/// Magnitude mode keeps both echo directions until after the transform.
fn indirect(
    data: &mut [C],
    width: usize,
    axis: &Axis,
    options: &Options,
    height: usize,
    planner: &mut FftPlanner<f64>,
) {
    let echo = axis.mode == Mode::EchoAntiecho;
    let states = matches!(axis.mode, Mode::States | Mode::StatesTppi);
    let tppi = axis.mode == Mode::Tppi;
    let n = if tppi { height * 2 } else { height };
    let fft = planner.plan_fft_forward(n);
    let mut scratch = vec![C::default(); fft.get_inplace_scratch_len()];
    let mut col = vec![C::default(); n * if echo && !options.signed_2d { 2 } else { 1 }];
    let window: Vec<_> = (0..axis.points)
        .map(|j| {
            let w = window_2d(j, axis.points, options.signed_2d);
            if axis.mode == Mode::StatesTppi && j % 2 == 1 {
                -w
            } else {
                w
            }
        })
        .collect();
    for x in 0..width {
        col.fill(C::default());
        for (j, &w) in window.iter().enumerate() {
            let pos = x + j * width * if echo || states { 2 } else { 1 };
            let mut z = data[pos];
            if options.signed_2d {
                z = signed_pair(z, data[pos + width], axis);
            } else if states {
                z += C::i() * data[pos + width];
            } else if echo {
                col[n + j] = data[pos + width] * w;
            }
            col[j] = z * w;
        }
        fft.process_with_scratch(&mut col, &mut scratch);
        if options.signed_2d {
            col.rotate_right(n / 2);
            rotate(
                &mut col,
                options.indirect_phase0.to_radians(),
                options.indirect_phase1.to_radians(),
            );
            for (y, z) in col.iter().enumerate() {
                data[y * width + x] = C::new(z.re, 0.);
            }
            continue;
        }
        for y in 0..height {
            let mut k = if tppi { y } else { (y + n.div_ceil(2)) % n };
            if axis.conjugate {
                k = (n - k) % n;
            }
            let magnitude = if echo {
                ((col[k].norm_sqr() + col[n + (n - k) % n].norm_sqr()) * 0.5).sqrt()
            } else {
                col[k].norm()
            };
            data[y * width + x] = C::new(magnitude, 0.);
        }
    }
}

fn filter_delay(axis: &Axis) -> Result<usize> {
    let delay = axis.delay.round() as usize;
    if delay >= axis.points || !axis.delay.is_finite() || axis.delay < 0. {
        return Err("Invalid digital filter delay".into());
    }
    Ok(delay)
}

/// Return a raw 1D FID with `scale * blank` subtracted from each complex sample.
///
/// Recorded acquisition axes must agree exactly. No resampling, alignment or
/// normalization is performed. Verify the actual carrier, pulse sequence and
/// receiver phase, and account for gain and scan count in the manual scale.
/// Matching metadata alone cannot establish that a measured blank is suitable.
pub fn subtract_background(input: &Dataset, blank: &Dataset, scale: f64) -> Result<Dataset> {
    if !scale.is_finite() || scale < 0. {
        return Err("Background scale must be finite and non-negative".into());
    }
    let ([x], [b]) = (input.axes.as_slice(), blank.axes.as_slice()) else {
        return Err("Background subtraction requires two 1D FIDs".into());
    };
    if input.processed || blank.processed || x.mode != Mode::Direct || b.mode != Mode::Direct {
        return Err("Background subtraction requires two raw complex 1D FIDs".into());
    }
    if x.points == 0
        || x.points != b.points
        || input.data.len() != x.points
        || blank.data.len() != b.points
    {
        return Err("Sample and background must have the same nonzero FID length".into());
    }
    if x.nucleus.trim().is_empty() || x.nucleus != b.nucleus {
        return Err("Sample and background must specify the same nucleus".into());
    }
    if !x.width_hz.is_finite() || x.width_hz <= 0. || x.width_hz != b.width_hz {
        return Err("Sample and background must have the same positive sweep width".into());
    }
    if !x.frequency_mhz.is_finite() || x.frequency_mhz <= 0. || x.frequency_mhz != b.frequency_mhz {
        return Err("Sample and background must have the same positive observe frequency".into());
    }
    if !x.center_ppm.is_finite() || x.center_ppm != b.center_ppm {
        return Err("Sample and background must have the same carrier offset".into());
    }
    filter_delay(x)?;
    if x.delay != b.delay {
        return Err("Sample and background digital filter delays differ".into());
    }
    if x.conjugate != b.conjugate {
        return Err("Sample and background use different conjugation conventions".into());
    }

    let mut out = input.clone();
    for (sample, &background) in out.data.iter_mut().zip(&blank.data) {
        *sample -= background * scale;
        if !sample.is_finite() {
            return Err("Background subtraction produced a non-finite sample".into());
        }
    }
    for warning in &blank.warnings {
        out.warnings.push(format!("Background: {warning}"));
    }
    let source = format!("{} {}", blank.vendor, blank.experiment);
    out.warnings.push(format!(
        "Subtracted measured background {} × {scale} before FFT. Verify phase, gain and scan count. No alignment or normalization applied.",
        source.trim()
    ));
    Ok(out)
}

fn correct_1d(
    out: &mut Dataset,
    options: &Options,
    automatic: bool,
    phase_source: Option<&[C]>,
    retained_fraction: Option<f64>,
    broad_phase: impl FnOnce() -> Option<(f64, f64, usize)>,
) -> Result<Option<[f64; 2]>> {
    let manual = options.phase0 != 0. || options.phase1 != 0.;
    let mut estimated = None;
    if manual || (automatic && options.auto_phase) {
        if out.data.iter().all(|z| z.im == 0.) {
            if manual {
                return Err("Phasing requires complex data. Open the original acquisition.".into());
            }
            if automatic && options.auto_phase {
                out.warnings
                    .push("Automatic phase unavailable for a real-only spectrum.".into());
            }
        } else {
            let (p0, p1) = if automatic && options.auto_phase {
                let signed = options.mixed_sign.unwrap_or_else(|| phase_sensitive(out));
                let source = phase_source.unwrap_or(&out.data);
                let previous = out.warnings.len();
                let raw_protons =
                    !signed && out.axes[0].nucleus == "1H" && retained_fraction.is_some();
                let ordinary_width = (raw_protons && out.proton_irradiation.is_none())
                    .then_some(out.axes[0].width_hz);
                if let Some(mut phase) = phase::estimate(
                    source,
                    signed,
                    retained_fraction,
                    ordinary_width,
                    &mut out.warnings,
                )? {
                    if raw_protons
                        && let Some(crate::ProtonIrradiation::OffsetHz(offset)) =
                            out.proton_irradiation
                        && let Some((revised, count)) =
                            proton_phase::consensus(source, out.axes[0].width_hz, offset, phase)
                    {
                        phase = revised;
                        out.warnings.truncate(previous);
                        out.warnings.push(format!(
                            "Automatic phase revised from {count} separated ¹H peaks away from irradiation. Check the affected band separately. Its signal is retained."
                        ));
                    }
                    if !signed
                        && out.axes[0].nucleus == "19F"
                        && let Some(fraction) = retained_fraction
                        && let Some(revised) = phase::cluster_phase(source, fraction, phase)
                    {
                        phase = revised;
                        // Replace the superseded estimate's phase warning only.
                        out.warnings.truncate(previous);
                        out.warnings.push("Automatic phase revised using separated ¹⁹F multiplets. Check polarity across the sweep, especially outside the strong signals.".into());
                    }
                    let [p0, p1] = phase;
                    estimated = Some([p0.to_degrees(), p1.to_degrees()]);
                    if signed {
                        out.warnings.push("Automatic phase retains mixed signs. Verify the absolute polarity against a known line.".into());
                    }
                    (p0, p1)
                } else if !signed && let Some((angle, lb, lines)) = broad_phase() {
                    estimated = Some([angle.to_degrees(), 0.]);
                    out.warnings.push(format!(
                        "Automatic phase uncertain. Constant estimate from {lines} broad lines. Check polarity and restore full resolution after a {lb:.2} Hz trial."
                    ));
                    (angle, 0.)
                } else {
                    out.warnings.push(
                        "Automatic phase found no reliable lines. Check phase manually.".into(),
                    );
                    (0., 0.)
                }
            } else {
                (0., 0.)
            };
            rotate(
                &mut out.data,
                p0 + options.phase0.to_radians(),
                p1 + options.phase1.to_radians(),
            );
        }
    }
    if automatic && options.baseline {
        baseline::spectrum(
            &mut out.data,
            options.baseline_anchors,
            options.baseline_method,
        )?;
    }
    Ok(estimated)
}

/// Transform raw 1D data to complex spectra and raw 2D data to magnitude or
/// signed real spectra. Imported spectra retain their data unless opted in or manually edited.
pub fn process(input: &Dataset, options: &Options) -> Result<Dataset> {
    Ok(process_with_phase(input, options)?.0)
}

/// Return the automatic direct-axis phase in degrees before any manual offsets.
pub fn process_with_phase(
    input: &Dataset,
    options: &Options,
) -> Result<(Dataset, Option<[f64; 2]>)> {
    let (s, phase) = process_with_estimates(input, options)?;
    Ok((s, phase.direct))
}

#[derive(Debug, Clone, Copy, Default)]
pub struct PhaseEstimates {
    /// 1D phase at carrier and ramp across sweep, before manual adjustments.
    pub direct: Option<[f64; 2]>,
    /// Optional ³¹P / ¹⁹F display trial in Hz. The phase probes leave the
    /// requested window unchanged, even if only a short probe found lines.
    pub review_broadening_hz: Option<f64>,
    /// Signed 2D automatic terms in degrees, F2 zero, F2 first, F1 zero, F1 first.
    pub plane: Option<[f64; 4]>,
}

/// Direct exponential window in Hz used when no broadening is specified.
pub fn default_broadening(input: &Dataset) -> f64 {
    match input.axes.as_slice() {
        [axis] if axis.nucleus == "13C" => 1.,
        [_] => 0.15,
        _ => 0.,
    }
}

/// Return the spectrum and the automatic estimates, in degrees.
pub fn process_with_estimates(
    input: &Dataset,
    options: &Options,
) -> Result<(Dataset, PhaseEstimates)> {
    let mut estimated = PhaseEstimates::default();
    let axes = &input.axes;
    if !(1..=2).contains(&axes.len())
        || axes.iter().any(|a| {
            a.points == 0
                || !a.width_hz.is_finite()
                || a.width_hz <= 0.
                || !a.frequency_mhz.is_finite()
                || a.frequency_mhz <= 0.
        })
    {
        return Err("Expected one or two calibrated axes".into());
    }
    let direct = &axes[0];
    let two = axes.len() == 2;
    let paired = !input.processed
        && two
        && matches!(
            axes[1].mode,
            Mode::States | Mode::StatesTppi | Mode::EchoAntiecho
        );
    if options.auto_phase_2d && !options.signed_2d {
        return Err("2D auto phase requires a signed quadrature reconstruction.".into());
    }
    if options.signed_2d && !paired {
        return Err(
            "Signed 2D processing requires raw States, States-TPPI or echo/antiecho pairs".into(),
        );
    }
    let increments = axes.get(1).map_or(1, |a| a.points);
    let rows = increments
        .checked_mul(if paired { 2 } else { 1 })
        .ok_or("Too many rows")?;
    if direct.points.checked_mul(rows) != Some(input.data.len()) {
        return Err("Data length does not match acquisition dimensions".into());
    }
    if options.zero_fill == 0
        || options.lb_hz.is_some_and(|v| !v.is_finite() || v < 0.)
        || ![
            options.phase0,
            options.phase1,
            options.indirect_phase0,
            options.indirect_phase1,
            options.shift_ppm,
            options.indirect_shift_ppm,
        ]
        .iter()
        .all(|v| v.is_finite())
    {
        return Err("Invalid processing parameters".into());
    }
    if input.processed {
        let mut out = input.clone();
        out.mixed_sign = options.mixed_sign.or(input.mixed_sign);
        out.assumed_tms_ppm = input.assumed_tms_ppm.map(|p| p + options.shift_ppm);
        out.axes[0].center_ppm += options.shift_ppm;
        if two {
            out.axes[1].center_ppm += options.indirect_shift_ppm;
        }
        if !two {
            estimated.direct =
                correct_1d(&mut out, options, options.reprocess_1d, None, None, || None)?;
        }
        return Ok((out, estimated));
    }
    let delay = filter_delay(direct)?;
    let width = direct
        .points
        .checked_mul(options.zero_fill)
        .ok_or("Spectrum too large")?;
    let mut height = if two {
        increments
            .checked_mul(options.zero_fill)
            .ok_or("Spectrum too large")?
    } else {
        1
    };
    if two && axes[1].mode == Mode::Tppi {
        if rows % 2 != 0 {
            return Err("Expected an even number of TPPI increments".into());
        }
        height /= 2;
    }
    if height == 0 {
        return Err("Missing indirect increments".into());
    }
    let size = width
        .checked_mul(height.max(rows))
        .ok_or("Spectrum too large")?;
    let mut data = Vec::new();
    data.try_reserve_exact(size)
        .map_err(|_| "Spectrum too large for available memory")?;
    data.resize(size, C::default());
    let mut planner = FftPlanner::new();
    let fft = planner.plan_fft_forward(width);
    let mut scratch = vec![C::default(); fft.get_inplace_scratch_len()];
    let default_lb = default_broadening(input);
    let lb = options.lb_hz.unwrap_or(default_lb);
    let count = direct.points - delay;
    let window: Vec<_> = (0..count)
        .map(|i| {
            let w = (-PI * lb * i as f64 / direct.width_hz).exp();
            if two {
                w * window_2d(i, count, options.signed_2d)
            } else if i == 0 {
                w * 0.5
            } else {
                w
            }
        })
        .collect();
    for (raw, trace) in input
        .data
        .chunks_exact(direct.points)
        .zip(data.chunks_exact_mut(width))
    {
        for ((z, &sample), &w) in trace.iter_mut().zip(&raw[delay..]).zip(&window) {
            *z = if direct.conjugate {
                sample.conj()
            } else {
                sample
            } * w;
        }
        fft.process_with_scratch(trace, &mut scratch);
        trace.rotate_right(width / 2);
        if options.signed_2d {
            // Fractional group delay and manual phase are rotations on the
            // same frequency grid. Apply both before projecting onto F2 real.
            let manual = if options.auto_phase_2d {
                [0., 0.]
            } else {
                [options.phase0, options.phase1]
            };
            rotate(
                trace,
                manual[0].to_radians(),
                TAU * (direct.delay - delay as f64) + manual[1].to_radians(),
            );
        }
    }
    let mut out = Dataset {
        vendor: input.vendor.clone(),
        experiment: input.experiment.clone(),
        solvent: input.solvent.clone(),
        scans: input.scans,
        receiver_gain: input.receiver_gain,
        relaxation_delay_s: input.relaxation_delay_s,
        proton_irradiation: input.proton_irradiation,
        array_step: input.array_step.clone(),
        warnings: input.warnings.clone(),
        axes: axes.clone(),
        processed: true,
        assumed_tms_ppm: None,
        mixed_sign: options.mixed_sign.or(input.mixed_sign),
        data,
    };
    out.axes[0].points = width;
    out.axes[0].delay = 0.;
    if two {
        let mut applied = options.clone();
        if options.auto_phase_2d {
            estimated.plane = plane::estimate(&out.data, width, &axes[1], height, &mut planner);
            if let Some([p0, p1, q0, q1]) = estimated.plane {
                applied.phase0 += p0;
                applied.phase1 += p1;
                applied.indirect_phase0 += q0;
                applied.indirect_phase1 += q1;
                out.warnings.push(format!("2D phase estimate F2 {p0:.2}° / {p1:.2}°, F1 {q0:.2}° / {q1:.2}°. Verify polarity on known peaks."));
            } else {
                out.warnings
                    .push("2D phase uncertain. Only manual phase offsets applied.".into());
            }
            for row in out.data.chunks_exact_mut(width).take(rows) {
                rotate(
                    row,
                    applied.phase0.to_radians(),
                    applied.phase1.to_radians(),
                );
            }
        }
        indirect(
            &mut out.data,
            width,
            &axes[1],
            &applied,
            height,
            &mut planner,
        );
        out.data.truncate(width * height);
        out.axes[1].points = height;
        out.axes[1].center_ppm += options.indirect_shift_ppm;
        out.axes[1].mode = Mode::Direct;
        if options.baseline {
            baseline::plane_baseline(
                &mut out.data,
                width,
                options.baseline_anchors,
                options.signed_2d,
            )?;
        }
    } else {
        if quality::truncated(&input.data[delay..]) {
            out.warnings.push(
                "FID tail contains signal before windowing. Inspect the peaks for ringing.".into(),
            );
        }
        // Removing whole samples before zero-filling avoids wrapping the
        // digital filter transient into the end of the signal.
        rotate(&mut out.data, 0., TAU * (direct.delay - delay as f64));
        // An edit to the display window must not silently change the phase
        // estimate. Only a non-default broadening needs a separate FFT.
        let reference = if options.auto_phase && lb != default_lb {
            let mut v = vec![C::ZERO; width];
            for (i, (z, &raw)) in v.iter_mut().zip(&input.data[delay..]).enumerate() {
                let w = if i == 0 {
                    0.5
                } else {
                    (-PI * default_lb * i as f64 / direct.width_hz).exp()
                };
                *z = if direct.conjugate { raw.conj() } else { raw } * w;
            }
            fft.process_with_scratch(&mut v, &mut scratch);
            v.rotate_right(width / 2);
            rotate(&mut v, 0., TAU * (direct.delay - delay as f64));
            Some(v)
        } else {
            None
        };
        estimated.direct = correct_1d(
            &mut out,
            options,
            true,
            reference.as_deref(),
            Some(count as f64 / width as f64),
            || {
                let probe = phase::broad_phase(&input.data, direct, delay, &mut planner)?;
                estimated.review_broadening_hz = Some(probe.1);
                Some(probe)
            },
        )?;
        if options.auto_reference
            && let Some((standard, observed)) = proton_reference::automatic(&out)
        {
            out.axes[0].center_ppm -= observed;
            out.assumed_tms_ppm = Some(options.shift_ppm);
            out.warnings.push(format!(
                "Assumed {standard} at {observed:.5} ppm. Referenced to 0 ppm before manual offsets. Confirm the standard or remove the automatic reference."
            ));
        }
    }
    out.axes[0].center_ppm += options.shift_ppm;
    Ok((out, estimated))
}

fn refine(left: f64, center: f64, right: f64) -> f64 {
    let curvature = (center - left) + (center - right);
    if curvature > 0. {
        0.5 * (right - left) / curvature
    } else {
        0.
    }
}

/// Positive local maxima above a fraction of the largest line, strongest first.
pub fn peaks(s: &Dataset, relative_threshold: f64) -> Vec<Peak> {
    pick_1d(s, relative_threshold, false)
}

/// Pick peaks of either sign in edited 1D experiments, strongest absolute
/// amplitude first. Heights retain their sign.
pub fn signed_peaks(s: &Dataset, relative_threshold: f64) -> Vec<Peak> {
    pick_1d(s, relative_threshold, true)
}

fn pick_1d(s: &Dataset, relative_threshold: f64, signed: bool) -> Vec<Peak> {
    if s.axes.len() != 1 || !s.processed {
        return vec![];
    }
    let threshold = relative_threshold.max(0.)
        * s.data
            .iter()
            .map(|z| if signed { z.re.abs() } else { z.re })
            .fold(0., f64::max);
    let mut found = Vec::new();
    for (i, w) in s.data.windows(3).enumerate() {
        let sign = if signed && w[1].re < 0. { -1. } else { 1. };
        if w[1].re * sign >= threshold
            && let Some(peak) = local_peak(s, i + 1, sign, false)
        {
            found.push(peak);
        }
    }
    found.sort_unstable_by(|a, b| b.height.abs().total_cmp(&a.height.abs()));
    found
}

fn local_peak(s: &Dataset, i: usize, sign: f64, strict: bool) -> Option<Peak> {
    let [l, m, r] = [i - 1, i, i + 1].map(|j| sign * s.data[j].re);
    if !(m > 0. && m > l && m >= r) || (strict && m == r) {
        return None;
    }
    let axis = &s.axes[0];
    let delta = refine(l, m, r);
    Some(Peak {
        index: i,
        ppm: axis.ppm(i) - delta * axis.step_ppm(),
        height: sign * (m + 0.25 * (r - l) * delta),
    })
}

/// Find signed extrema in a 3x3 neighbourhood and refine both positions.
pub fn peaks_2d(s: &Dataset, relative_threshold: f64) -> Vec<Peak2D> {
    if s.axes.len() != 2 || !s.processed {
        return vec![];
    }
    let (x, y) = (&s.axes[0], &s.axes[1]);
    let n = x.points;
    let threshold =
        relative_threshold.max(0.) * s.data.iter().map(|z| z.re.abs()).fold(0., f64::max);
    let mut found = Vec::new();
    for j in 1..y.points.saturating_sub(1) {
        for i in 1..n.saturating_sub(1) {
            let k = j * n + i;
            let at = |index: usize| s.data[index].re.abs();
            let m = at(k);
            if m >= threshold
                && m > at(k - 1)
                && m >= at(k + 1)
                && m > at(k - n)
                && m >= at(k + n)
                && m > at(k - n - 1)
                && m > at(k - n + 1)
                && m >= at(k + n - 1)
                && m >= at(k + n + 1)
            {
                found.push(Peak2D {
                    x_ppm: x.ppm(i) - refine(at(k - 1), m, at(k + 1)) * x.step_ppm(),
                    y_ppm: y.ppm(j) - refine(at(k - n), m, at(k + n)) * y.step_ppm(),
                    height: s.data[k].re,
                });
            }
        }
    }
    found.sort_unstable_by(|a, b| b.height.abs().total_cmp(&a.height.abs()));
    found
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use std::path::Path;

    fn fixture(exp: &str) -> Dataset {
        crate::open(
            &Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../fixtures/bmse000944/nmr/set01")
                .join(exp),
        )
        .unwrap()
    }

    #[test]
    fn measured_background_is_subtracted_before_processing() {
        let mut sample = fixture("1H");
        let mut blank = sample.clone();
        let original = sample.data.clone();
        sample.warnings.push("Sample warning".into());
        blank.experiment = "blank run".into();
        blank.warnings.push("Blank warning".into());
        for (i, z) in blank.data.iter_mut().enumerate() {
            *z = C::new(17., -9.) * C::i().powu((i % 4) as u32);
            sample.data[i] += *z * 0.25;
        }
        let background = blank.data.clone();
        let mixed = sample.data.clone();
        let out = subtract_background(&sample, &blank, 0.25).unwrap();
        assert_eq!(sample.data, mixed);
        assert_eq!(blank.data, background);
        assert_eq!(out.data, original);
        assert!(!out.processed);
        assert_eq!(out.experiment, sample.experiment);
        assert_eq!(out.solvent, sample.solvent);
        assert_eq!(out.axes[0].delay, sample.axes[0].delay);
        assert_eq!(out.axes[0].conjugate, sample.axes[0].conjugate);
        let spectrum = process(&out, &Options::default()).unwrap();
        assert!(spectrum.warnings.iter().any(|s| s == "Sample warning"));
        assert!(
            spectrum
                .warnings
                .iter()
                .any(|s| s == "Background: Blank warning")
        );
        assert!(
            spectrum
                .warnings
                .iter()
                .any(|s| s.contains("blank run") && s.contains("0.25"))
        );
        assert_eq!(
            subtract_background(&sample, &blank, 0.).unwrap().data,
            mixed
        );
    }

    #[test]
    fn measured_background_requires_matched_raw_fids() {
        let sample = Dataset {
            axes: vec![Axis {
                points: 2,
                nucleus: "1H".into(),
                width_hz: 4000.,
                frequency_mhz: 500.,
                ..Default::default()
            }],
            data: vec![C::new(1., 2.), C::new(-3., 4.)],
            ..Default::default()
        };
        let check = |change: fn(&mut Dataset)| {
            let mut blank = sample.clone();
            change(&mut blank);
            assert!(subtract_background(&sample, &blank, 1.).is_err());
            assert!(subtract_background(&blank, &sample, 1.).is_err());
        };
        check(|d| d.processed = true);
        check(|d| d.axes.push(d.axes[0].clone()));
        check(|d| d.axes[0].mode = Mode::Qf);
        check(|d| d.data.truncate(1));
        check(|d| d.axes[0].points = 1);
        check(|d| d.axes[0].nucleus = "13C".into());
        check(|d| d.axes[0].width_hz += 1.);
        check(|d| d.axes[0].frequency_mhz += 0.001);
        check(|d| d.axes[0].center_ppm += 0.001);
        check(|d| d.axes[0].delay = 0.125);
        check(|d| d.axes[0].conjugate = true);
        check(|d| d.data[1].im = f64::NAN);
        for scale in [-1., f64::INFINITY, f64::NAN, f64::MAX] {
            assert!(subtract_background(&sample, &sample, scale).is_err());
        }
    }

    #[test]
    fn blind_proton_processing_and_deposited_trace() {
        let raw = fixture("1H");
        assert!(!raw.processed);
        let spectrum = process(&raw, &Options::default()).unwrap();
        assert_eq!(spectrum.assumed_tms_ppm, Some(0.));
        let major = peaks(&spectrum, 0.09);
        assert_eq!(major.len(), 9, "{major:?}");
        for ppm in [1.290, 2.280, 3.457, 4.209] {
            assert!(
                major.iter().any(|p| (p.ppm - ppm).abs() < 0.009),
                "{major:?}"
            );
        }
        for ppm in [1.96, 4.98, 12.12] {
            assert!(
                peaks(&spectrum, 0.006)
                    .iter()
                    .any(|p| (p.ppm - ppm).abs() < 0.012)
            );
        }
        for (center, count) in [(1.29, 3), (4.209, 4)] {
            let mut group: Vec<_> = major
                .iter()
                .filter(|p| (p.ppm - center).abs() < 0.03)
                .map(|p| p.ppm)
                .collect();
            group.sort_by(f64::total_cmp);
            assert_eq!(group.len(), count);
            for pair in group.windows(2) {
                let spacing = (pair[1] - pair[0]) * spectrum.axes[0].frequency_mhz;
                assert!((spacing - 7.1).abs() < 0.1, "spacing {spacing} Hz");
            }
        }
        let reference = fixture("1H/pdata/1");
        // The observed triplet includes overlapping weaker signals.
        let ratio = |s: &Dataset| integrate(s, 1.25, 1.33) / integrate(s, 2.32, 2.24);
        assert!((ratio(&spectrum) - ratio(&reference)).abs() < 0.03);
        assert_eq!(reference.data.len(), spectrum.data.len());
        assert_eq!(
            process(&reference, &Options::default()).unwrap().data,
            reference.data
        );
        let dot = |a: &Dataset, b: &Dataset| {
            a.data
                .iter()
                .zip(&b.data)
                .map(|(x, y)| x.re * y.re)
                .sum::<f64>()
        };
        let similarity = dot(&spectrum, &reference)
            / (dot(&spectrum, &spectrum) * dot(&reference, &reference)).sqrt();
        assert!(similarity > 0.99, "cosine similarity {similarity}");
    }

    #[test]
    fn carbon_and_correlation_coordinates() {
        let s = process(&fixture("13C"), &Options::default()).unwrap();
        let lines = peaks(&s, 0.06);
        for ppm in [14.1, 30.2, 50.17, 61.43, 167.16, 200.76] {
            assert!(
                lines.iter().any(|p| (p.ppm - ppm).abs() < 0.05),
                "{lines:?}"
            );
        }
        for (exp, expected) in [
            ("HH_COSY", &[(2.28, 2.28), (4.21, 1.29), (1.29, 4.21)][..]),
            (
                "1H_13C_HSQC",
                &[(2.28, 30.2), (3.46, 50.17), (1.29, 14.1), (4.21, 61.43)],
            ),
            (
                "1H_13C_HMBC",
                &[(2.28, 200.76), (3.46, 167.16), (1.29, 61.43)],
            ),
        ] {
            let s = process(&fixture(exp), &Options::default()).unwrap();
            let hits = peaks_2d(&s, 0.12);
            for &(x, y) in expected {
                assert!(
                    hits.iter().any(|p| (p.x_ppm - x).abs() < 0.03
                        && (p.y_ppm - y).abs() < s.axes[1].step_ppm() * 1.2),
                    "{exp} {x} {y} {hits:?}"
                );
            }
        }
    }

    #[test]
    fn indirect_quadrature_modes_place_a_single_cross_peak() {
        for mode in [Mode::States, Mode::StatesTppi, Mode::Tppi] {
            let x = Axis {
                points: 64,
                width_hz: 640.,
                frequency_mhz: 100.,
                ..Default::default()
            };
            let y = Axis {
                mode,
                points: if mode == Mode::Tppi { 128 } else { 64 },
                ..x.clone()
            };
            let mut data = Vec::new();
            for j in 0..y.points {
                let phase = j as f64
                    * match mode {
                        Mode::Tppi => PI / 2. + PI / 8.,
                        Mode::StatesTppi => PI + TAU / 8.,
                        _ => TAU / 8.,
                    };
                let pair = [phase.cos(), phase.sin()];
                for &amplitude in &pair[..if mode == Mode::Tppi { 1 } else { 2 }] {
                    data.extend(
                        (0..x.points).map(|i| C::from_polar(amplitude, -TAU * i as f64 / 8.)),
                    );
                }
            }
            let input = Dataset {
                axes: vec![x, y],
                data,
                ..Default::default()
            };
            let s = process(&input, &Options::default()).unwrap();
            let hits = peaks_2d(&s, 0.5);
            assert_eq!(hits.len(), 1, "{mode:?} {hits:?}");
            assert!((hits[0].x_ppm - 0.8).abs() < 0.005);
            assert!((hits[0].y_ppm + 0.8).abs() < 0.005, "{mode:?} {hits:?}");
        }
    }

    #[test]
    fn signed_pairs_recover_both_polarities_after_two_axis_phasing() {
        let options = Options {
            signed_2d: true,
            phase0: 77.,
            phase1: -112.,
            indirect_phase0: -68.,
            indirect_phase1: 160.,
            ..Default::default()
        };
        for mode in [Mode::States, Mode::StatesTppi, Mode::EchoAntiecho] {
            for conjugate in [false, true] {
                let x = Axis {
                    points: 64,
                    width_hz: 640.,
                    frequency_mhz: 100.,
                    delay: 0.375,
                    conjugate,
                    ..Default::default()
                };
                let y = Axis {
                    points: 32,
                    delay: 0.,
                    mode,
                    ..x.clone()
                };
                let mut data = vec![C::default(); x.points * y.points * 2];
                for (fx, fy, amplitude) in [(0.25, -0.125, 1.), (-0.25, 0.125, -0.75)] {
                    let rx = (options.phase0 + fx * options.phase1).to_radians();
                    let ry = (options.indirect_phase0 + fy * options.indirect_phase1).to_radians();
                    for j in 0..y.points {
                        let mut angle = TAU * fy * j as f64 - ry;
                        if conjugate {
                            angle = -angle;
                        }
                        if mode == Mode::StatesTppi {
                            angle += PI * j as f64;
                        }
                        let pair = if mode == Mode::EchoAntiecho {
                            [C::from_polar(1., angle), C::from_polar(1., -angle)]
                        } else {
                            [C::from(angle.cos()), C::from(angle.sin())]
                        };
                        for (channel, factor) in pair.into_iter().enumerate() {
                            for i in 0..x.points {
                                let phase = TAU * fx * (i as f64 - x.delay) - rx;
                                let z = C::from_polar(amplitude, phase) * factor;
                                data[(2 * j + channel) * x.points + i] +=
                                    if conjugate { z.conj() } else { z };
                            }
                        }
                    }
                }
                let input = Dataset {
                    axes: vec![x, y],
                    data,
                    ..Default::default()
                };
                let s = process(&input, &options).unwrap();
                let hits = peaks_2d(&s, 0.6);
                assert_eq!(hits.len(), 2, "{mode:?} {conjugate} {hits:?}");
                // Each cosine-squared window sums to N/2 before baseline correction.
                let gain = (64. / 2.) * (32. / 2.);
                for (peak, x, y, amplitude) in
                    [(hits[0], -1.6, 0.8, 1.), (hits[1], 1.6, -0.8, -0.75)]
                {
                    assert!((peak.x_ppm - x).abs() < 0.002, "{mode:?} {peak:?}");
                    assert!((peak.y_ppm - y).abs() < 0.002, "{mode:?} {peak:?}");
                    assert!(
                        (peak.height / gain - amplitude).abs() < 0.005,
                        "{mode:?} {peak:?}"
                    );
                }
                let magnitude = process(&input, &Options::default()).unwrap();
                assert!(magnitude.data.iter().all(|z| z.re >= 0.));
                let unsigned = peaks_2d(&magnitude, 0.6);
                assert_eq!(unsigned.len(), hits.len());
                for (a, b) in hits.iter().zip(unsigned) {
                    assert!((a.x_ppm - b.x_ppm).abs() < 0.002);
                    assert!((a.y_ppm - b.y_ppm).abs() < 0.002);
                }
            }
        }
    }

    #[test]
    fn signed_requires_raw_pairs() {
        let options = Options {
            signed_2d: true,
            ..Default::default()
        };
        let raw = fixture("HH_COSY");
        assert!(process(&raw, &options).is_err());
        let processed = process(&fixture("1H_13C_HSQC"), &Options::default()).unwrap();
        assert!(process(&processed, &options).is_err());
    }

    #[test]
    fn manually_phased_bruker_hsqc_keeps_the_four_main_correlations() {
        let raw = fixture("1H_13C_HSQC");
        // This acquisition's direct channel is approximately in quadrature.
        let opts = Options {
            signed_2d: true,
            phase0: -90.,
            ..Default::default()
        };
        let spectrum = process(&raw, &opts).unwrap();
        let hits = peaks_2d(&spectrum, 0.2);
        for (x, y) in [(2.28, 30.2), (3.46, 50.17), (1.29, 14.1), (4.21, 61.43)] {
            assert!(
                hits.iter().any(|p| p.height > 0.
                    && (p.x_ppm - x).abs() < 0.03
                    && (p.y_ppm - y).abs() < spectrum.axes[1].step_ppm()),
                "{hits:?}"
            );
        }
    }

    #[test]
    fn manual_phase_reference_and_integral() {
        let mut trace = Dataset {
            processed: true,
            data: (0..4).map(|i| C::new(0., -(i as f64))).collect(),
            axes: vec![Axis {
                points: 4,
                width_hz: 400.,
                frequency_mhz: 100.,
                ..Default::default()
            }],
            ..Default::default()
        };
        let options = Options {
            phase0: 90.,
            shift_ppm: -1.,
            ..Default::default()
        };
        let s = process(&trace, &options).unwrap();
        assert_eq!(s.axes[0].ppm(0), 1.);
        assert!((integrate(&s, -1.5, 0.5) - 3.).abs() < 1e-10);
        assert!((integrate(&s, 8., -8.) - 4.5).abs() < 1e-10);
        trace.data.pop();
        assert!(process(&trace, &options).is_err());
    }
}
