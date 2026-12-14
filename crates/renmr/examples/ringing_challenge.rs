//! cargo run --release --locked -p renmr --example ringing_challenge -- 52871 32
//! Supply optional raw 1D FID paths after the seed, trial count and any
//! `--paired-comb` flag. The flag runs each comb at 2×, 4× and 8×, then
//! repeats each fill with only the central line and the same noise.
//! In both cases `neighbor_windows` counts positive maxima near the six
//! nominal neighbors. A single truncated line can fill all six windows.
//! A proximity match protects a pick but cannot establish recovery.
//!
//! Only a localized review attributes individual extrema. Coherent wings
//! warrant inspecting the spectrum without assigning specific lobes. Measured
//! spectra have no component truth. Only the synthetic cases score errors.
//! Known phase isolates truncation detection from phase estimation. Count a
//! candidate within 0.28/T of a component of matching sign as protected,
//! including a possible real line superposed on a lobe. Missing extrema
//! are reported separately. Extras can include noise and unresolved shoulders.
use renmr::{
    Axis, C, Dataset, Result, open,
    process::{Options, Peak, RingingStatus, auto_peaks, process, review_ringing},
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

fn evaluate(
    name: &str,
    trial: usize,
    raw: &Dataset,
    settings: &Options,
    truth: Option<&[(f64, f64, f64)]>,
) -> Result<()> {
    let s = process(raw, settings)?;
    let picked = auto_peaks(&s);
    let start = Instant::now();
    let (status, flags) = review_ringing(raw, &s, &picked);
    let ms = start.elapsed().as_secs_f64() * 1000.;
    let review = match status {
        RingingStatus::Unavailable => "unavailable",
        RingingStatus::NoTail => "no_tail",
        RingingStatus::Inconclusive => "inconclusive",
        RingingStatus::Localized => "localized",
        RingingStatus::CoherentWings { .. } => "coherent_wings",
    };
    let a = &raw.axes[0];
    let n = (a.points - a.delay.round() as usize) as f64;
    let z = settings.zero_fill;
    print!(
        "{name}\t{trial}\t{}\t{z}\t{}\t{}\t{ms:.4}",
        a.nucleus,
        picked.len(),
        flags.len()
    );
    if let Some(lines) = truth {
        let mut assigned = vec![false; picked.len()];
        let mut missed = 0;
        let freq = |p: &Peak| (s.axes[0].center_ppm - p.ppm) * a.frequency_mhz / a.width_hz;
        for &(x, h, _) in lines {
            let idx = picked
                .iter()
                .enumerate()
                .filter(|(i, p)| {
                    !assigned[*i] && p.height * h > 0. && (freq(p) - x).abs() * n < 0.28
                })
                .min_by(|(_, p), (_, q)| (freq(p) - x).abs().total_cmp(&(freq(q) - x).abs()));
            if let Some((i, _)) = idx {
                assigned[i] = true;
            } else {
                missed += 1;
            }
        }
        let bad = flags.iter().filter(|r| assigned[r.peak_idx]).count();
        let wrong_parent = flags.iter().filter(|r| !assigned[r.parent_idx]).count();
        let extras = picked.len() + missed - lines.len();
        let neighbors = if matches!(name, "comb" | "central-only") {
            let center = lines[lines.len() / 2].0;
            (-3..=3)
                .filter(|&k| {
                    k != 0
                        && picked.iter().any(|p| {
                            p.height > 0. && ((freq(p) - center) * n - k as f64).abs() < 0.28
                        })
                })
                .count()
                .to_string()
        } else {
            "-".into()
        };
        println!(
            "\t{}\t{missed}\t{bad}\t{extras}\t{}\t{wrong_parent}\t{review}\t{neighbors}",
            lines.len(),
            flags.len() - bad
        );
    } else {
        println!("\t-\t-\t-\t-\t-\t-\t{review}\t-");
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let mut rng = Random(
        args.next()
            .map_or(Ok(52871), |v| v.parse())
            .map_err(|_| "Expected seed")?,
    );
    let runs = args
        .next()
        .map_or(Ok(32), |v| v.parse())
        .map_err(|_| "Expected count")?;
    let mut args = args.peekable();
    let paired_comb = args.next_if(|s| s == "--paired-comb").is_some();
    println!(
        "case\ttrial\tnucleus\tzf\tpicks\tflags\tms\ttrue\tmissing\tfalse_flags\textras\textras_flagged\tparent_unmatched\treview\tneighbor_windows"
    );
    for case in [
        "short", "signed", "near", "on-lobe", "comb", "noise", "long",
    ] {
        for trial in 0..runs {
            let signed = matches!(case, "signed" | "noise")
                || (matches!(case, "near" | "on-lobe" | "long") && trial % 2 == 1);
            let nucleus = match case {
                "short" | "signed" => "13C",
                _ if trial % 4 < 2 => "19F",
                _ => "31P",
            };
            let points = if case == "long" { 16384 } else { 4096 };
            let width_hz = if case == "long" {
                7500.
            } else {
                21000. + 17000. * rng.draw()
            };
            let delay = 21. + rng.draw();
            let start = delay.round() as usize;
            let n = (points - start) as f64;
            let x = 0.45 * (rng.draw() - 0.5);
            let mut lines = vec![];
            match case {
                "noise" => {}
                "on-lobe" | "near" => {
                    lines.push((x, 1., 0.3 + 1.2 * rng.draw()));
                    let k = (16. * rng.draw()).floor();
                    let sign = if signed { -1. } else { 1. };
                    let d = if case == "near" {
                        0.72 + 3. * rng.draw()
                    } else if signed {
                        k + 0.75
                    } else {
                        k + 1.25
                    };
                    let amp = 0.003 * 30_f64.powf(rng.draw());
                    lines.push((x + d / n, sign * amp, 0.3 + 1.4 * rng.draw()));
                }
                "comb" => {
                    for (k, h) in [0.02, 0.1, 0.5, 1., 0.5, 0.1, 0.02].into_iter().enumerate() {
                        lines.push((x + k as f64 / n, h, 0.3 + 1.2 * rng.draw()));
                    }
                }
                _ => {
                    for k in 0..6 {
                        let x = (k as f64 + 0.3 + 0.4 * rng.draw()) * 0.14 - 0.42;
                        let sign = if signed && k % 3 == 1 { -1. } else { 1. };
                        let w = if case == "long" {
                            2. + 2. * rng.draw()
                        } else {
                            0.3 + 1.2 * rng.draw()
                        };
                        lines.push((x, sign * (0.2 + 0.8 * rng.draw()), w));
                    }
                }
            }
            let zero_fill = if case == "long" {
                2
            } else {
                [2, 4, 8][trial % 3]
            };
            let options = Options {
                auto_phase: false,
                auto_reference: false,
                zero_fill,
                phase0: 260. * (rng.draw() - 0.5),
                phase1: 360. * (rng.draw() - 0.5),
                ..Default::default()
            };
            let conjugate = trial % 4 == 0;
            let acquire = |lines: &[(f64, f64, f64)], rng: &mut Random| {
                let mut data = vec![C::ZERO; points];
                for &(freq, h, w) in lines {
                    let decay = PI * w / width_hz;
                    let dt = start as f64 - delay;
                    let step = C::from_polar((-decay).exp(), TAU * freq);
                    let mut z = C::from_polar(
                        h * (-decay * dt).exp(),
                        TAU * freq * dt - (options.phase0 + options.phase1 * freq).to_radians(),
                    );
                    for v in &mut data[start..] {
                        *v += z;
                        z *= step;
                    }
                }
                let sigma = 0.002 * 30_f64.powf(rng.draw());
                for z in &mut data[start..] {
                    *z += C::from_polar(sigma * (-2. * rng.draw().ln()).sqrt(), TAU * rng.draw());
                    if conjugate {
                        *z = z.conj();
                    }
                }
                data
            };
            let mut same_noise = Random(rng.0);
            let data = acquire(&lines, &mut rng);
            let raw = Dataset {
                data,
                axes: vec![Axis {
                    nucleus: nucleus.into(),
                    points,
                    width_hz,
                    frequency_mhz: 125.,
                    delay,
                    conjugate,
                    ..Default::default()
                }],
                mixed_sign: Some(signed),
                ..Default::default()
            };
            if paired_comb && case == "comb" {
                let center = &lines[3..4];
                let control = Dataset {
                    data: acquire(center, &mut same_noise),
                    axes: raw.axes.clone(),
                    mixed_sign: raw.mixed_sign,
                    ..Default::default()
                };
                for zero_fill in [2, 4, 8] {
                    let settings = Options {
                        zero_fill,
                        ..options.clone()
                    };
                    evaluate(case, trial, &raw, &settings, Some(&lines))?;
                    evaluate("central-only", trial, &control, &settings, Some(center))?;
                }
            } else {
                evaluate(case, trial, &raw, &options, Some(&lines))?;
            }
        }
    }
    for path in args {
        let raw = open(Path::new(&path))?;
        if raw.processed || raw.axes.len() != 1 {
            return Err("Expected raw 1D FID".into());
        }
        for zero_fill in [2, 4, 8] {
            evaluate(
                &path,
                0,
                &raw,
                &Options {
                    zero_fill,
                    ..Default::default()
                },
                None,
            )?;
        }
    }
    Ok(())
}
