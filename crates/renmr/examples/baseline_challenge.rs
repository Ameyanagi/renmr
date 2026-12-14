//! cargo run --locked --release -p renmr --example baseline_challenge -- 1427 20
//! Fit baselines on identical complex FFTs. The unperturbed, solvent-free
//! trace supplies the truth at the same sweep, sampling, decay and truncation.
//! Each analyte window has equal weight, independent of intensity or width.
//! The signed bias and absolute area errors are relative to each window's
//! own signed integral. Shape is a relative L2 error. Quiet RMS measures
//! absolute deviation from truth outside the windows and omitted solvent.
//! Optional raw 1D paths report to stderr the RMS difference (% peak)
//! between two corrected spectra, with and without added smooth drift.
//! This tests stability on real acquisitions without claiming a true baseline.
use renmr::{
    Axis, C, Dataset, Result, open,
    process::{BaselineMethod, Options, process},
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

const MODES: [(&str, BaselineMethod, usize); 6] = [
    ("off", BaselineMethod::Robust, 0),
    ("robust", BaselineMethod::Robust, 48),
    ("coarse", BaselineMethod::Robust, 24),
    ("fine", BaselineMethod::Robust, 96),
    ("asls", BaselineMethod::Asls, 48),
    ("arpls", BaselineMethod::Arpls, 48),
];

fn correct(data: &Dataset, method: BaselineMethod, anchors: usize) -> Result<Dataset> {
    process(
        data,
        &Options {
            auto_phase: false,
            reprocess_1d: true,
            baseline: anchors > 0,
            baseline_method: method,
            baseline_anchors: anchors,
            ..Default::default()
        },
    )
}

fn trial(kind: &str, run: usize, rng: &mut Random) -> Result<()> {
    let signed = kind.starts_with("dept");
    let short = kind.starts_with("short");
    let carbon = signed || short;
    let n = if short { 4096 } else { 16384 };
    let sw = if carbon { 26000. } else { 6000. };
    let axis = Axis {
        width_hz: sw,
        frequency_mhz: if carbon { 125. } else { 500. },
        center_ppm: if carbon { 100. } else { 5. },
        points: n,
        nucleus: if carbon { "13C" } else { "1H" }.into(),
        ..Default::default()
    };
    let mut raw = Dataset {
        axes: vec![axis],
        data: vec![C::ZERO; n],
        mixed_sign: Some(signed),
        ..Default::default()
    };
    let mut pure = raw.clone();
    let mut windows = vec![];
    let groups = if kind == "crowded" { 24 } else { 6 };
    let solvent = kind == "solvent";
    let imperfect = kind == "phase";
    for i in 0..groups + usize::from(solvent) {
        let extra = i == groups;
        let center = if extra {
            0.
        } else {
            0.86 * ((i as f64 + 0.25 + rng.draw() * 0.5) / groups as f64 - 0.5)
        };
        let sign = if signed && i % 2 == 0 { -1. } else { 1. };
        let broad = kind.contains("broad") || (kind == "mixed" && i % 2 == 1);
        let width = if broad {
            sw * (0.002 + 0.007 * rng.draw())
        } else {
            0.7 + 1.2 * rng.draw()
        };
        let count = if kind.ends_with("broad-pair") {
            2
        } else if kind == "crowded" {
            6
        } else if carbon || broad || extra {
            1
        } else {
            3
        };
        if !extra {
            windows.push((center, (width * 4.).max(24.) / sw));
        }
        for j in 0..count {
            let hz = if kind == "crowded" {
                24. * (rng.draw() - 0.5)
            } else if kind.ends_with("broad-pair") {
                (j as f64 - 0.5) * width * 1.2
            } else {
                (j as f64 - (count - 1) as f64 / 2.) * 7.1
            };
            let x = center + hz / sw;
            let height = if extra {
                80.
            } else {
                sign * (0.14 + 0.86 * rng.draw())
            };
            let decay = PI * width / sw;
            let gaussian = kind == "gaussian-broad";
            let step = C::from_polar(
                (if gaussian { -0.15 * decay } else { -decay }).exp(),
                TAU * x,
            );
            let mut z = C::from(height * decay);
            for (k, (a, b)) in raw.data.iter_mut().zip(&mut pure.data).enumerate() {
                let signal = if gaussian {
                    z * (-(decay * k as f64).powi(2) / (4. * 2_f64.ln())).exp()
                } else {
                    z
                };
                *a += signal;
                if !extra {
                    *b += signal;
                }
                z *= step;
            }
        }
    }
    let transient = kind.starts_with("receiver-");
    if transient {
        let lifetime = 1.5 + rng.draw() * 6.;
        let amp = 0.008 + 0.026 * rng.draw();
        let phase = TAU * rng.draw();
        let freq = TAU * (rng.draw() - 0.5);
        for (i, z) in raw.data.iter_mut().enumerate() {
            let t = i as f64;
            *z += C::from_polar(amp * (-t / lifetime).exp(), phase + freq * t);
        }
    }
    let angle = TAU * rng.draw();
    let ring = TAU * (rng.draw() - 0.5);
    let noise = if matches!(kind, "short-quiet" | "receiver-quiet-broad") {
        1e-7
    } else {
        1.2e-5
    };
    for (i, z) in raw.data.iter_mut().enumerate() {
        if kind == "broad" || short || kind == "transient" {
            let t = i as f64;
            *z += C::from_polar(0.02 * (-t / 4.).exp(), angle + ring * t);
        }
        *z += C::from_polar(noise * (-2. * rng.draw().ln()).sqrt(), TAU * rng.draw());
    }
    let options = Options {
        auto_phase: false,
        baseline: false,
        auto_reference: false,
        ..Default::default()
    };
    let truth = process(&pure, &options)?;
    let mut input = process(
        &raw,
        &Options {
            phase0: if imperfect { 5. } else { 0. },
            phase1: if imperfect { -12. } else { 0. },
            ..options
        },
    )?;
    let m = input.data.len();
    if !short && !transient && !matches!(kind, "narrow" | "clean-broad" | "transient" | "broad") {
        for (i, z) in input.data.iter_mut().enumerate() {
            let x = i as f64 / m as f64;
            z.re += 0.044 * (angle + 10. * x).sin() + 0.12 * (x - 0.63).powi(2) - 0.017;
        }
    }
    let index = |x: f64| ((x + 0.5) * m as f64).ceil() as usize;
    let mut quiet = vec![true; m];
    for &(x, r) in &windows {
        quiet[index(x - r)..index(x + r)].fill(false);
    }
    if solvent {
        quiet[index(-0.025)..index(0.025)].fill(false);
    }
    for (name, method, anchors) in MODES {
        let start = Instant::now();
        let actual = correct(&input, method, anchors)?;
        let ms = start.elapsed().as_secs_f64() * 1000.;
        let (mut area, mut bias, mut shape) = (0., 0., 0.);
        for &(x, r) in &windows {
            let (mut power, mut residual, mut integral, mut diff) = (0., 0., 0., 0.);
            for i in index(x - r)..index(x + r) {
                let target = truth.data[i].re;
                let e = actual.data[i].re - target;
                power += target * target;
                residual += e * e;
                integral += target;
                diff += e;
            }
            area += (diff / integral).abs();
            bias += diff / integral;
            shape += (residual / power).sqrt();
        }
        let mut empty = 0.;
        let mut count = 0;
        for (i, &clear) in quiet.iter().enumerate() {
            if clear {
                empty += (actual.data[i].re - truth.data[i].re).powi(2);
                count += 1;
            }
        }
        let pct = 100. / groups as f64;
        println!(
            "{kind}\t{run}\t{name}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{ms:.4}",
            area * pct,
            bias * pct,
            shape * pct,
            1000. * (empty / count as f64).sqrt()
        );
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let mut rng = Random(
        args.next()
            .map_or(Ok(1427), |s| s.parse())
            .map_err(|_| "Expected seed")?,
    );
    let runs = args
        .next()
        .map_or(Ok(20), |s| s.parse())
        .map_err(|_| "Expected runs")?;
    println!("kind\ttrial\tmethod\tarea_pct\tbias_pct\tshape_pct\tquiet_rms_x1000\tms");
    for kind in [
        "narrow",
        "transient",
        "crowded",
        "clean-broad",
        "broad",
        "mixed",
        "solvent",
        "phase",
        "short",
        "dept",
        "dept-broad",
        "gaussian-broad",
        "broad-pair",
        "short-quiet",
        "receiver-broad",
        "receiver-quiet-broad",
        "receiver-broad-pair",
    ] {
        for i in 0..runs {
            trial(kind, i, &mut rng)?;
        }
    }
    for arg in args {
        let raw = open(Path::new(&arg))?;
        if raw.processed || raw.axes.len() != 1 {
            return Err("Expected a raw 1D acquisition".into());
        }
        let mut fft = process(
            &raw,
            &Options {
                baseline: false,
                ..Default::default()
            },
        )?;
        let height = fft.data.iter().map(|z| z.re.abs()).fold(0., f64::max);
        let n = fft.data.len();
        let before = correct(&fft, BaselineMethod::Robust, 48)?;
        for (i, z) in fft.data.iter_mut().enumerate() {
            let x = i as f64 / n as f64;
            z.re += height * (0.002 * (11. * x).sin() + 0.01 * (x - 0.6).powi(2));
        }
        let after = correct(&fft, BaselineMethod::Robust, 48)?;
        let power = after
            .data
            .iter()
            .zip(&before.data)
            .map(|(x, y)| (x.re - y.re).powi(2))
            .sum::<f64>();
        eprintln!("{arg}\t{:.7}", 100. * (power / n as f64).sqrt() / height);
    }
    Ok(())
}
