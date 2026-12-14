//! cargo run --locked --release -p renmr --example phase_challenge -- 4271 24
//! Append raw 1D FID paths to check recovery of imposed phase changes on
//! complex imports. These recovery errors measure consistency only.
//! Pivot is in sweep fractions, increasing in FFT order from the carrier.
//! RMS is across group centers and missing corrections use zero. Shape and
//! area compare against a noise-free, solvent-free, zero-phase analyte with
//! identical acquisition time and apodization. Each window has equal weight.
//! known_* applies the imposed angles to the noisy acquisition as a control.
//! Synthetic spectra use no peak list, phase, or shape from a processed file.
//! A DEPT trace may reverse overall polarity, never individual peak signs.
use renmr::{
    Axis, C, Dataset, Result, open,
    process::{Options, phase_sensitive, process, process_with_phase, quality},
};
use std::{
    env,
    f64::consts::{PI, TAU},
    path::Path,
    time::Instant,
};

struct Random(u32);
impl Random {
    fn draw(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(1664525).wrapping_add(1013904223);
        (self.0 as f64 + 0.5) / 4294967296.
    }
}

fn wrap(deg: f64) -> f64 {
    (deg + 180.).rem_euclid(360.) - 180.
}

// Center and radius in fractions of the full sweep, increasing in FFT order.
type Window = (f64, f64);

fn trial(kind: &str, rng: &mut Random, index: usize) -> Result<()> {
    let signed = kind.starts_with("dept");
    let carbon = signed || kind.starts_with("carbon");
    let points = if kind.ends_with("short") { 4096 } else { 16384 };
    let sw = if carbon { 26000. } else { 6100. };
    let delay = 22. + rng.draw();
    let axis = Axis {
        points,
        width_hz: sw,
        delay,
        conjugate: index % 2 == 1,
        frequency_mhz: if carbon { 125. } else { 500. },
        center_ppm: if carbon { 100. } else { 5. },
        nucleus: if carbon { "13C" } else { "1H" }.into(),
        ..Default::default()
    };
    let mut raw = Dataset {
        data: vec![C::ZERO; points],
        axes: vec![axis],
        experiment: if signed { "dept135" } else { "zg" }.into(),
        ..Default::default()
    };
    let mut clean = raw.clone();
    let pivot = 0.8 * (rng.draw() - 0.5);
    let slope = if kind == "dept-small" { 18. } else { 270. } * (2. * rng.draw() - 1.);
    let offset = wrap(360. * rng.draw() - pivot * slope);
    let mut windows = Vec::<Window>::new();
    let groups = if carbon { 12 } else { 6 };
    let solvent = kind.ends_with("solvent") || kind == "carbon";
    for j in 0..groups + usize::from(solvent) {
        let reference = j == groups;
        let center = if reference {
            0.012
        } else {
            0.84 * ((j as f64 + 0.25 + 0.5 * rng.draw()) / groups as f64 - 0.5)
        };
        let sign = if signed && j % 3 == 1 { -1. } else { 1. };
        let width = if carbon {
            0.3 + rng.draw()
        } else if kind == "broad" {
            12. + 48. * rng.draw()
        } else {
            0.75 + rng.draw()
        };
        let crowded = !reference && kind.starts_with("crowded");
        let count = if reference && carbon {
            3
        } else if crowded {
            7
        } else if !carbon && !reference && kind != "broad" {
            3
        } else {
            1
        };
        if !reference {
            windows.push((center, (4. * width).max(24.) / sw));
        }
        for i in 0..count {
            let offset_hz = if crowded {
                8. * (rng.draw() - 0.5)
            } else {
                (i as f64 - (count - 1) as f64 / 2.) * if carbon { 32. } else { 7.2 }
            };
            let x = center + offset_hz / sw;
            let height = if reference {
                80.
            } else {
                sign * (0.12 + 0.88 * rng.draw())
            };
            let decay = PI * width / sw;
            let step = C::from_polar((-decay).exp(), TAU * x);
            let dt = delay.round() - delay;
            let mut z = C::from_polar(height * decay * (-decay * dt).exp(), TAU * x * dt);
            let phase = C::from_polar(1., -(offset + slope * x).to_radians());
            for k in delay.round() as usize..points {
                raw.data[k] += z * phase;
                // Keep solvent truncation ripples out of the reference
                // integrals. They remain in both measured spectra.
                if !reference {
                    clean.data[k] += z;
                }
                z *= step;
            }
        }
    }
    if kind == "voigt" {
        for (i, (z, v)) in raw.data.iter_mut().zip(&mut clean.data).enumerate() {
            let t = (i as f64 - delay) / sw;
            let window = (-(PI * 2.5 * t).powi(2) / (4. * 2_f64.ln())).exp();
            *z *= window;
            *v *= window;
        }
    }
    for (i, sample) in raw.data.iter_mut().enumerate() {
        let t = i as f64 - delay.round();
        if t < 0. {
            *sample = C::new(23., -43.);
        } else {
            if kind == "broad" {
                *sample += C::from_polar(0.023 * (-t / 4.).exp(), 0.55 * t);
            }
            let noise = if kind == "dept-noisy" {
                0.00009
            } else if carbon {
                0.000014
            } else {
                0.000024
            };
            *sample += C::from_polar(noise * (-2. * rng.draw().ln()).sqrt(), TAU * rng.draw());
        }
    }
    if raw.axes[0].conjugate {
        for z in raw.data.iter_mut().chain(&mut clean.data) {
            *z = z.conj();
        }
    }
    let options = Options {
        auto_reference: false,
        ..Default::default()
    };
    let start = Instant::now();
    let (spectrum, estimate) = process_with_phase(&raw, &options)?;
    let ms = 1000. * start.elapsed().as_secs_f64();
    let known = process(
        &raw,
        &Options {
            auto_phase: false,
            phase0: offset,
            phase1: slope,
            ..options.clone()
        },
    )?;
    let target = process(
        &clean,
        &Options {
            auto_phase: false,
            baseline: false,
            ..options
        },
    )?;
    let [a, b] = estimate.unwrap_or_default();
    let phase_power = |flip: f64| {
        windows
            .iter()
            .map(|&(x, _)| wrap(a - offset + flip + (b - slope) * x).powi(2))
            .sum::<f64>()
    };
    let flip = if signed && phase_power(180.) < phase_power(0.) {
        180.
    } else {
        0.
    };
    let gain = if flip == 0. { 1. } else { -1. };
    let n = windows.len() as f64;
    let errors = |actual: &Dataset, gain: f64| {
        let (mut shape, mut area) = (0., 0.);
        for &(center, radius) in &windows {
            let bin = |x: f64| ((x + 0.5) * spectrum.data.len() as f64).ceil() as usize;
            let (mut power, mut residual, mut sum, mut diff) = (0., 0., 0., 0.);
            for i in bin(center - radius)..bin(center + radius) {
                let value = target.data[i].re;
                let error = gain * actual.data[i].re - value;
                power += value * value;
                residual += error * error;
                sum += value;
                diff += error;
            }
            shape += (residual / power).sqrt();
            area += (diff / sum).abs();
        }
        (shape * 100. / n, area * 100. / n)
    };
    let (shape, area) = errors(&spectrum, gain);
    let (known_shape, known_area) = errors(&known, 1.);
    let q = quality(&spectrum).unwrap();
    println!(
        "{kind}\t{index}\t{offset:.4}\t{slope:.4}\t{pivot:.4}\t{a:.4}\t{b:.4}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{ms:.2}\t{known_shape:.4}\t{known_area:.4}",
        estimate.is_none(),
        wrap(a - offset + flip),
        b - slope,
        wrap(a - offset + flip + (b - slope) * pivot),
        (phase_power(flip) / n).sqrt(),
        shape,
        area,
        q.negative_percent,
        q.baseline_percent
    );
    Ok(())
}

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let mut rng = Random(
        args.next()
            .map_or(Ok(4271), |a| a.parse())
            .map_err(|_| "Expected seed")?,
    );
    let count = args
        .next()
        .map_or(Ok(24), |a| a.parse())
        .map_err(|_| "Expected trial count")?;
    println!(
        "kind\ttrial\tp0\tp1\tpivot\test0\test1\tmissing\terror0\terror1\tpivot_error\trms_deg\tshape_pct\tarea_pct\tnegative_pct\tbaseline_pct\tms\tknown_shape_pct\tknown_area_pct"
    );
    for kind in [
        "multiplets",
        "solvent",
        "crowded",
        "broad",
        "carbon",
        "carbon-short",
        "dept",
        "dept-short",
        "dept-small",
        "crowded-solvent",
        "voigt",
        "dept-noisy",
    ] {
        for i in 0..count {
            trial(kind, &mut rng, i)?;
        }
    }
    for path in args {
        let raw = open(Path::new(&path))?;
        if raw.processed || raw.axes.len() != 1 {
            return Err("Expected a raw 1D FID".into());
        }
        let (out, estimate) = process_with_phase(&raw, &Options::default())?;
        let q = quality(&out).ok_or("Insufficient data")?;
        let mut recovery = Vec::new();
        // An imported complex spectrum has no known acquisition duration.
        // Test relative changes against that same processing path at zero.
        let fft = process(
            &raw,
            &Options {
                auto_phase: false,
                baseline: false,
                auto_reference: false,
                ..Default::default()
            },
        )?;
        let imported = Options {
            reprocess_1d: true,
            ..Default::default()
        };
        let (_, initial) = process_with_phase(&fft, &imported)?;
        if let Some([a, b]) = initial {
            for (p0, p1) in [(82., -90.), (-145., 67.), (37., 19.)] {
                let perturbed = process(
                    &fft,
                    &Options {
                        phase0: -p0,
                        phase1: -p1,
                        ..Default::default()
                    },
                )?;
                let (_, estimate) = process_with_phase(&perturbed, &imported)?;
                recovery.push(estimate.map(|[u, v]| {
                    let m = if phase_sensitive(&raw) { 2. } else { 1. };
                    [wrap(m * (u - a - p0)) / m, v - b - p1]
                }));
            }
        }
        eprintln!(
            "{path} phase {estimate:.3?} negative {:.3}% baseline {:.3}% imported {initial:.3?} recovery Δ[p0,p1] {recovery:.3?}",
            q.negative_percent, q.baseline_percent
        );
    }
    Ok(())
}
