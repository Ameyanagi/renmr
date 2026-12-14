//! A detector receives only the processed trace and measured groups. All
//! target coordinates are used in signal generation and scoring only.
//! cargo run --locked --release -p renmr --example satellite_challenge -- 773891 240
use renmr::{Axis, C, Dataset, process, spin};
use std::f64::consts::{LN_2, TAU};
struct Random(u64);
impl Random {
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut v = self.0;
        v = (v ^ (v >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        v = (v ^ (v >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((v ^ (v >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn draw(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.unit()
    }
    fn normal(&mut self) -> f64 {
        (TAU * self.unit()).cos() * (-2. * (1. - self.unit()).ln()).sqrt()
    }
}
fn peak(u: f64, mix: f64) -> f64 {
    let t = 4. * u * u;
    (1. - mix) / (1. + t) + mix * (-LN_2 * t).exp()
}
// A baseline comparison at the same peak positions. This intentionally
// ignores peak shape and accepts intensity within 30% of the ideal.
fn naive(data: &Dataset, groups: &[spin::Multiplet]) -> usize {
    let a = &data.axes[0];
    let b = a.width_hz / a.points as f64;
    let mhz = a.frequency_mhz;
    if process::phase_sensitive(data) || a.nucleus != "1H" {
        return 0;
    }
    let mut total = 0;
    let singlets = groups
        .iter()
        .filter(|g| g.label == "s" && g.additional_lines == 0)
        .map(|g| {
            let at = ((a.ppm(0) - g.ppm) / a.step_ppm()).round() as usize;
            (g.ppm * mhz, data.data[at].re)
        })
        .collect::<Vec<_>>();
    for &(p, h) in &singlets {
        let candidates: Vec<_> = singlets
            .iter()
            .filter(|(_, v)| (0.7..=1.3).contains(&(v / h / (0.0107 / (2. * 0.9893)))))
            .map(|(x, _)| x - p)
            .collect();
        for &u in &candidates {
            for &v in &candidates {
                if (100.0..=180.).contains(&(u - v))
                    && (-0.003 * mhz - b..=b).contains(&(0.5 * (u + v)))
                {
                    total += 1;
                }
            }
        }
    }
    total
}
fn main() {
    let mut args = std::env::args().skip(1);
    let first = args
        .next()
        .map_or(Ok(773891u64), |s| s.parse())
        .expect("seed must be an unsigned integer");
    let count = args
        .next()
        .map_or(Ok(240u64), |s| s.parse())
        .expect("count must be an unsigned integer");
    let cases = [
        "zero",
        "shifted",
        "variable",
        "broader",
        "nearby",
        "weak",
        "coarse",
        "positive_shift",
        "large_shift",
        "wrong_j",
        "half",
        "double",
        "unbalanced",
        "width_mismatch",
        "missing",
        "ambiguous",
        "impure",
        "minor_impurity",
        "coincident",
        "impure_parent",
        "clipped",
        "signed",
        "wrong_axis",
        "ringing",
        "random",
        "mimic",
        "phase",
        "multiplet",
        "near_symmetric",
        "symmetric_narrow",
    ];
    println!(
        "case\tseed\tmhz\twidth\tsnr\tpicks\tgroups\tvisible\thit\thints\tother\tsep_err\tmid_err\tagree\ttime_us\tnaive"
    );
    for (id, &kind) in cases.iter().enumerate() {
        for seed in first..first + count {
            let mut rng = Random(seed ^ ((id as u64 + 1) * 0x971348945de));
            let mhz = [300., 400., 500., 600., 800.][(seed % 5) as usize];
            let bin = rng.draw(0.065, 0.19);
            let n = 4096;
            let axis = Axis {
                nucleus: if kind == "wrong_axis" { "13C" } else { "1H" }.into(),
                frequency_mhz: mhz,
                points: n,
                width_hz: n as f64 * bin,
                center_ppm: 3.,
                ..Default::default()
            };
            let width = match kind {
                "coarse" => bin * rng.draw(1.8, 3.4),
                _ => rng.draw(0.68, 1.9),
            };
            let mix = match seed % 4 {
                0 => 0.,
                1 => 1.,
                _ => rng.unit(),
            };
            let p = rng.draw(-4., 4.);
            let j = match kind {
                "wrong_j" => {
                    if seed % 2 == 0 {
                        rng.draw(65., 96.)
                    } else {
                        rng.draw(184., 204.)
                    }
                }
                "ambiguous" => 112.,
                _ => rng.draw(104., 176.),
            };
            let offset = mhz
                * match kind {
                    "zero" | "mimic" => 0.,
                    "shifted" => -0.002,
                    "positive_shift" => rng.draw(0.001, 0.005),
                    "large_shift" => rng.draw(-0.009, -0.0045),
                    _ => rng.draw(-0.0028, 0.),
                };
            let a = if kind == "variable" {
                rng.draw(0.0100, 0.0115)
            } else {
                0.0107
            };
            let r = a / (2. * (1. - a));
            let mut lo = r;
            let mut hi = r;
            let broad = if kind == "broader" {
                rng.draw(1.04, 1.18)
            } else {
                1.
            };
            let mut wh = width * broad;
            let wl = width * broad;
            match kind {
                "half" => {
                    lo *= 0.5;
                    hi *= 0.5;
                }
                "double" => {
                    lo *= 2.;
                    hi *= 2.;
                }
                "unbalanced" => {
                    hi *= 1.17;
                    lo *= 0.83;
                }
                "width_mismatch" => {
                    wh *= 1.65;
                }
                "missing" => {
                    lo = 0.;
                }
                "coincident" => {
                    hi *= 1.25;
                }
                "random" | "ringing" => {
                    lo = 0.;
                    hi = 0.;
                }
                "near_symmetric" => {
                    lo *= 0.94;
                    hi *= 1.06;
                }
                "symmetric_narrow" => {
                    wh *= 0.70;
                }
                _ => {}
            }
            let high = p + offset + 0.5 * j;
            let low = p + offset - 0.5 * j;
            let snr = if kind == "weak" {
                rng.draw(6., 18.)
            } else {
                rng.draw(25., 180.)
            };
            let mut lines = vec![(low, lo * width / wl, wl), (high, hi * width / wh, wh)];
            match kind {
                "nearby" => {
                    lines.push((high + rng.draw(9.5, 17.), r * rng.draw(0.07, 0.28), width))
                }
                "ambiguous" => {
                    lines.push((p + offset - 83., r, width));
                    lines.push((p + offset + 83., r, width));
                }
                "impure" => lines.push((
                    high + rng.draw(0.8, 3.) * width,
                    r * rng.draw(0.35, 0.95),
                    width,
                )),
                "minor_impurity" => lines.push((
                    high + rng.draw(0.8, 2.5) * width,
                    r * rng.draw(0.08, 0.22),
                    width,
                )),
                "impure_parent" => {
                    lines.push((p + rng.draw(0.8, 2.4) * width, rng.draw(0.2, 0.40), width))
                }
                "random" => {
                    for _ in 0..8 {
                        lines.push((
                            p + rng.draw(48., 92.) * if rng.unit() > 0.5 { 1. } else { -1. },
                            r * rng.draw(0.4, 1.8),
                            width * rng.draw(0.6, 1.5),
                        ));
                    }
                }
                "multiplet" => lines.push((p - 7., 0.98, width)),
                _ => {}
            };
            let rho = rng.draw(0., 0.83);
            let gain = (1. - rho * rho).sqrt();
            let mut noise = rng.normal();
            let drift = rng.draw(-0.0017, 0.0017);
            let baseline = rng.draw(-0.0005, 0.0005);
            let beta = rng.draw(0.5, 5.);
            let zf = [2., 4., 8., 16.][(seed % 4) as usize];
            let phase = if kind == "phase" {
                rng.draw(0.10, 0.25)
            } else {
                0.
            };
            let data = (0..n)
                .map(|i| {
                    let x = (axis.ppm(i) - 3.) * mhz;
                    let u = (x - p) / width;
                    let mut y = peak(u, mix) + phase * 2. * u / (1. + 4. * u * u);
                    if kind == "clipped" {
                        y = y.min(0.78);
                    }
                    if kind == "ringing" {
                        let alpha = (-beta).exp();
                        let t = TAU * (x - p) / (bin * zf * beta);
                        y = (1. - alpha * (beta * t).cos() + alpha * t * (beta * t).sin())
                            / ((1. + t * t) * (1. - alpha));
                    }
                    for &(center, height, w) in &lines {
                        y += height * peak((x - center) / w, mix);
                    }
                    noise = rho * noise + gain * rng.normal();
                    C::from(y + r / snr * noise + drift * x / (n as f64 * bin) + baseline)
                })
                .collect();
            let data = Dataset {
                processed: true,
                mixed_sign: Some(kind == "signed"),
                axes: vec![axis.clone()],
                data,
                ..Default::default()
            };
            let picks = process::auto_peaks(&data);
            let mut groups = spin::multiplets_from_peaks(&data, &picks);
            if seed % 2 == 0 {
                groups.reverse();
            }
            let start = std::time::Instant::now();
            let found = spin::check_satellites(&data, &groups);
            let us = start.elapsed().as_micros();
            let simple = naive(&data, &groups);
            let close = |i: usize, hz: f64| {
                ((groups[i].ppm - 3.) * mhz - hz).abs() <= bin.max(width * 0.25)
            };
            let visible = [p, high, low].iter().all(|&x| {
                groups
                    .iter()
                    .enumerate()
                    .any(|(i, g)| g.label == "s" && g.additional_lines == 0 && close(i, x))
            });
            let hit = found
                .iter()
                .find(|h| close(h.parent, p) && close(h.high, high) && close(h.low, low));
            let (ej, eo, ag) = hit.map_or((0., 0., 0.), |h| {
                (
                    h.separation_hz - j,
                    h.midpoint_offset_hz - offset,
                    h.agreement,
                )
            });
            println!(
                "{kind}\t{seed}\t{mhz:.1}\t{width:.4}\t{snr:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{ej:.5}\t{eo:.5}\t{ag:.5}\t{us}\t{simple}",
                picks.len(),
                groups.len(),
                visible as u8,
                hit.is_some() as u8,
                found.len(),
                found.len() - hit.is_some() as usize
            );
        }
    }
}
