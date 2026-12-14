//! Stress-test wideband 19F phase correction with independent complex FIDs.
//! cargo run -p renmr --release --example fluorine_phase -- [FIRST_SEED] [COUNT] [FAMILIES]
//! FAMILIES is a comma-separated subset of the defaults. All seeds occur in every family.
//! max_err is the largest wrapped phase error (degrees) over all injected transitions,
//! including weak distant lines. NaN marks no phase estimate. The "changed" column
//! records use of the 19F cluster check. It says nothing about the ground truth.
use renmr::{
    Axis, C, Dataset,
    process::{self, Options},
};
use std::f64::consts::{PI, TAU};
struct Rng(u64);
impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.
    }
    fn value(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.unit()
    }
    fn noise(&mut self) -> C {
        C::from_polar((-2. * self.unit().ln()).sqrt(), TAU * self.unit())
    }
}
struct Truth {
    a: f64,
    b: f64,
    lines: Vec<(f64, f64)>,
}
fn sample(k: &str, seed: u64) -> (Dataset, Truth) {
    let mut rng = Rng(seed);
    let n = [16384, 32768, 49152][(3. * rng.unit()) as usize];
    let width_hz = rng.value(78000., 122000.);
    let mhz = if rng.unit() < 0.5 { 282.4 } else { 376.5 };
    let delay = rng.value(0., 70.);
    let start = delay.round() as usize;
    let conjugate = rng.unit() < 0.5;
    let a = rng.value(-180., 180.);
    let b = match k {
        "extreme" => rng.value(2400., 3550.) * if rng.unit() < 0.5 { 1. } else { -1. },
        "normal" | "moderate_mix" | "singlets" | "twosite" | "reverse" => rng.value(-350., 350.),
        _ => rng.value(720., 1700.) * if rng.unit() < 0.5 { 1. } else { -1. },
    };
    let mut data = vec![C::ZERO; n];
    let mut lines = Vec::new();
    let offset = rng.value(-0.29, 0.29);
    let span = if k == "far" {
        0.183
    } else {
        rng.value(0.054, 0.093)
    };
    let sites = [offset, offset + span * rng.value(0.63, 0.78), offset + span];
    let width = if k == "ring" {
        rng.value(0.12, 0.6)
    } else {
        rng.value(1.55, 6.5)
    };
    let snr = match k {
        "noisy" => rng.value(2., 17.),
        _ => rng.value(62., 1150.),
    };
    let j = rng.value(17., 23.);
    let p = rng.value(16., 21.);
    let m = rng.value(4.5, 9.);
    let patterns = [[j, m, 2.5], [p, p, 0.], [p, j, m]];
    let gauss = if k == "voigt" {
        rng.value(0.7, 2.5)
    } else {
        0.
    };
    let mut centers = sites.to_vec();
    match k {
        "mixture" | "moderate_mix" => {
            centers.extend(sites.iter().map(|&c| c - 0.006));
        }
        "twosite" => {
            centers.pop();
        }
        "noise" => centers.clear(),
        "remote" => centers.push(if offset < 0. { 0.26 } else { -0.27 }),
        _ => (),
    }
    for (i, &center) in centers.iter().enumerate() {
        let mut sticks = vec![0.];
        if k != "singlets" {
            for &gap in &patterns[i % 3] {
                if gap > 0. {
                    sticks = sticks
                        .iter()
                        .flat_map(|&x| [x - gap * 0.5, x + gap * 0.5])
                        .collect();
                }
            }
        }
        let this_w = width * rng.value(0.8, 1.2);
        let decay = PI * this_w / width_hz;
        let scale =
            snr * (n as f64).sqrt() * (-decay).exp_m1() / (-decay * (n - start) as f64).exp_m1();
        let factor = if k == "remote" && i == 3 {
            0.09
        } else if i >= 3 {
            0.65
        } else {
            1.
        };
        let area = if i % 3 == 1 { 1. } else { 2. } * factor;
        for q in &sticks {
            let x = center + q / width_hz;
            let phase = a + b * x + if k == "nonlinear" && i == 1 { 80. } else { 0. };
            let sign = if matches!(k, "reverse" | "signed" | "reverse_wide") && i == 0 {
                -1.
            } else {
                1.
            };
            let amp = sign * area * scale / sticks.len() as f64;
            let mut z = C::from_polar(amp, TAU * x * (start as f64 - delay) - phase.to_radians());
            let step = C::from_polar((-decay).exp(), TAU * x);
            for u in &mut data[start..] {
                *u += z;
                z *= step;
            }
            lines.push((x, phase));
        }
    }
    if k == "moderate_mix" {
        let t = rng.noise() * data[start].norm() * 2.;
        for i in 0..5 {
            data[start + i] += t / (i as f64 + 1.).powi(2);
        }
    }
    for (i, v) in data.iter_mut().enumerate() {
        *v *= (-(PI * gauss * i as f64 / width_hz).powi(2) / (4. * 2_f64.ln())).exp();
        *v += rng.noise();
        if conjugate {
            *v = v.conj();
        }
    }
    let raw = Dataset {
        data,
        axes: vec![Axis {
            nucleus: if k == "other" { "1H" } else { "19F" }.into(),
            points: n,
            width_hz,
            frequency_mhz: mhz,
            center_ppm: -100.,
            delay,
            conjugate,
            ..Default::default()
        }],
        mixed_sign: (k == "signed").then_some(true),
        ..Default::default()
    };
    (raw, Truth { a, b, lines })
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let start: u64 = args.next().as_deref().unwrap_or("1130677").parse()?;
    let n: u64 = args.next().as_deref().unwrap_or("112").parse()?;
    let kinds=args.next().unwrap_or_else(||"normal,moderate_mix,extreme,wide,mixture,ring,voigt,noisy,singlets,twosite,noise,signed,reverse,reverse_wide,nonlinear,far,manual,other,remote".into());
    println!("kind seed n hz_per_raw_bin phase0 phase1 est0 est1 changed max_err neg snr picks");
    for k in kinds.split(',') {
        for seed in start..start.checked_add(n).ok_or("Seed range overflow")? {
            let (raw, truth) = sample(k, seed);
            let o = Options {
                auto_phase: k != "manual",
                ..Default::default()
            };
            let (s, p) = process::process_with_phase(&raw, &o).unwrap();
            let [p0, p1] = p.unwrap_or([f64::NAN; 2]);
            let err = if p.is_none() {
                f64::NAN
            } else {
                truth
                    .lines
                    .iter()
                    .map(|&(x, phi)| ((p0 + p1 * x - phi + 180.).rem_euclid(360.) - 180.).abs())
                    .fold(0., f64::max)
            };
            let changed = s
                .warnings
                .iter()
                .any(|w| w.contains("separated ¹⁹F multiplets"));
            let q = process::quality(&s).unwrap();
            println!(
                "{k} {seed} {} {:.4} {:.3} {:.3} {p0:.3} {p1:.3} {} {err:.3} {:.2} {:.1} {}",
                raw.data.len(),
                raw.axes[0].width_hz / raw.data.len() as f64,
                truth.a,
                truth.b,
                changed as usize,
                q.negative_percent,
                q.snr,
                process::auto_peaks(&s).len()
            );
        }
    }
    Ok(())
}
