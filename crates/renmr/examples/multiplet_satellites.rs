//! A detector receives only the processed trace and measured groups. All
//! target coordinates are used in signal generation and scoring only.
//!
//! cargo run --locked --release -p renmr --example multiplet_satellites -- 19369439 240
//!
//! The first five families contain clean d/t/q pairs with picked center
//! groups. The rest probe distorted, missing and unrelated signals. "hits"
//! counts proximity to the injected coordinates, even for lookalikes where
//! a nearby hint is a false positive. "hints" counts every returned pair.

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
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let seed: u64 = args
        .get(1)
        .map_or("19369439", String::as_str)
        .parse()
        .expect("unsigned seed");
    let n: u64 = args
        .get(2)
        .map_or("240", String::as_str)
        .parse()
        .expect("cases per family");
    println!("family id n picks groups visible hits hints error midpoint agreement us labels");
    for (family, kind) in [
        "d",
        "t",
        "q",
        "partial_t",
        "partial_q",
        "broader",
        "nearslope",
        "noise",
        "signed",
        "halved",
        "double",
        "unbalanced",
        "different_width",
        "displaced",
        "bad_J",
        "wrong_hh",
        "missing_side",
        "one_wing",
        "no_wings",
        "extra_wing",
        "extra_center",
        "extra_edge",
        "far_extra",
        "minor_edge",
        "broad_tail",
        "extra_parent",
        "competing",
        "crowded",
        "random",
        "mimic",
        "hot_spike",
        "coarse",
        "shift_positive",
        "weak",
        "clipped",
        "ringing",
        "ring_matched",
        "near_mimic",
        "similar_shape",
        "center_only",
        "near_coincident",
        "one_E",
        "tilted",
        "quartet_AB",
    ]
    .iter()
    .enumerate()
    {
        for id in 0..n {
            let mut rng = Random((seed + id) ^ ((family as u64 + 1) * 0xc12af40f65e));
            let k = match *kind {
                "d" => 2,
                "t" | "partial_t" | "center_only" => 3,
                "q" | "partial_q" | "one_wing" | "no_wings" | "quartet_AB" => 4,
                _ => 2 + id as usize % 3,
            };
            let count = 4096;
            let mhz = [300., 400., 500., 600., 800.][id as usize % 5];
            let bin = if *kind == "coarse" {
                rng.draw(0.3, 0.65)
            } else {
                rng.draw(0.085, 0.24)
            };
            let width = rng.draw(0.78, 1.65);
            let mix = [0., 1., rng.unit()][id as usize % 3];
            let amp = 0.0107 / (2. * 0.9893);
            let offset = match *kind {
                "shift_positive" => rng.draw(0.001, 0.005) * mhz,
                "displaced" => rng.draw(-0.007, -0.0045) * mhz,
                _ => rng.draw(-0.0028, 0.) * mhz,
            };
            let sep = match *kind {
                "bad_J" => rng.draw(68., 98.),
                "competing" => 105.,
                _ => rng.draw(105., 176.),
            };
            let j = rng.draw(5.5, 10.4);
            let pos = rng.draw(-3., 3.);
            let span = 0.5 * (k - 1) as f64 * j;
            let hi = pos + offset + sep * 0.5;
            let lo = pos + offset - sep * 0.5;
            let snr = if *kind == "weak" {
                rng.draw(4., 15.)
            } else {
                rng.draw(48., 280.)
            };
            let axis = Axis {
                nucleus: "1H".into(),
                points: count,
                width_hz: count as f64 * bin,
                frequency_mhz: mhz,
                center_ppm: 3.,
                ..Default::default()
            };
            let mut lines = vec![];
            let mut delta = [(1., 1., 1.); 2];
            match *kind {
                "near_mimic" => {
                    for d in &mut delta {
                        *d = (
                            rng.draw(0.8, 1.2),
                            rng.draw(0.8, 1.2),
                            1. + rng.draw(-0.4, 0.4) / j,
                        );
                    }
                }
                "similar_shape" => {
                    for d in &mut delta {
                        *d = (
                            rng.draw(0.6, 1.4),
                            rng.draw(0.65, 1.5),
                            1. + rng.draw(-1.2, 1.2) / j,
                        );
                    }
                }
                _ => (),
            }
            let tmax = if matches!(*kind, "ringing" | "ring_matched") {
                rng.draw(0.18, 1.2)
            } else {
                0.
            };
            let weights: &[f64] = match k {
                2 => &[1., 1.],
                3 => &[0.5, 1., 0.5],
                _ => &[1. / 3., 1., 1., 1. / 3.],
            };
            for (a, w) in weights.iter().enumerate() {
                let f = a as f64 * j - span;
                if *kind != "noise" {
                    lines.push((pos + f, *w, width));
                }
                if matches!(
                    *kind,
                    "noise" | "ringing" | "random" | "hot_spike" | "crowded"
                ) {
                    continue;
                }
                for (u, center) in [hi, lo].into_iter().enumerate() {
                    if *kind == "missing_side" && u == 0
                        || *kind == "one_wing" && a == 0 && u == 0
                        || matches!(*kind, "no_wings" | "center_only") && (a == 0 || a == k - 1)
                    {
                        continue;
                    }
                    let v = match *kind {
                        "halved" => 0.5,
                        "double" => 2.,
                        "unbalanced" => {
                            if u == 0 {
                                0.83
                            } else {
                                1.17
                            }
                        }
                        _ => 1.,
                    };
                    let scale = match *kind {
                        "different_width" if u == 0 => 1.60,
                        "broader" => 1.12,
                        _ => 1.,
                    };
                    let df = if *kind == "wrong_hh" { f * 1.12 } else { f };
                    let (dh, dw, dj) = delta[u];
                    let f = if *kind == "quartet_AB" && a == 0 && u == 0 {
                        df + 0.5
                    } else {
                        df * dj
                    };
                    lines.push((center + f, *w * amp * v * dh / scale, width * scale * dw));
                }
                if *kind == "competing" {
                    for s in [-81., 81.] {
                        lines.push((pos + offset + s + f, *w * amp, width));
                    }
                }
            }
            match *kind {
                "partial_t" | "partial_q" | "one_wing" | "no_wings" => {
                    lines.push((135., 3.65, width))
                }
                "extra_wing" => lines.push((hi + span + 1.2 * width, amp * 0.45, width)),
                "minor_edge" => lines.push((
                    hi + span + rng.draw(0.8, 2.5) * width,
                    amp * rng.draw(0.10, 0.22),
                    width,
                )),
                "extra_center" => {
                    lines.push((hi + if k == 3 { 0. } else { j * 0.5 }, amp * 0.3, width))
                }
                "near_coincident" => lines.push((
                    hi + if k == 3 { 0. } else { j * 0.5 } + 0.15 * width,
                    amp * 0.12,
                    width,
                )),
                "one_E" => lines.push((hi + span + 1.75, amp * 0.33, width)),
                "extra_edge" => lines.push((hi + span + 4.6, amp * 0.50, width)),
                "far_extra" => lines.push((hi + span + 11., amp * 0.35, width)),
                "broad_tail" => lines.push((hi + span + 4.5, amp * 1.5, width * 9.)),
                "extra_parent" => lines.push((pos + span + 2.8, 0.15, width)),
                "nearslope" => lines.push((pos + 154., 0.25, 18.)),
                "random" | "crowded" => {
                    for _ in 0..if *kind == "crowded" { 45 } else { 12 } {
                        lines.push((
                            rng.draw(-105., 105.),
                            amp * rng.draw(0.3, 1.6),
                            rng.draw(0.7, 1.7),
                        ));
                    }
                }
                "hot_spike" => {
                    for f in [hi, lo] {
                        lines.push((f, amp, 0.55 * bin));
                    }
                }
                _ => (),
            }
            let mut noise = 0.;
            let rho = rng.draw(0.1, 0.85);
            let gain = (1. - rho * rho).sqrt();
            let slope = rng.draw(-0.005, 0.005);
            let base = rng.draw(-0.00025, 0.00025);
            let data = (0..count)
                .map(|i| {
                    let x = (axis.ppm(i) - 3.) * mhz;
                    let y = lines
                        .iter()
                        .map(|&(c, h, w)| {
                            let u = 2. * (x - c) / w;
                            if tmax > 0. {
                                let theta = TAU * (x - c) * tmax;
                                let r = (-0.5 * TAU * w * tmax).exp();
                                h * (1. - r * theta.cos() + u * r * theta.sin()) / (1. + u * u)
                            } else if *kind == "tilted" {
                                h * (1. + 0.15 * u) / (1. + u * u)
                            } else {
                                h * peak((x - c) / w, mix)
                            }
                        })
                        .sum::<f64>();
                    let y = if *kind == "clipped" { y.min(0.75) } else { y };
                    noise = rho * noise + gain * rng.normal();
                    C::from(y + noise * amp / snr + slope * x / axis.width_hz + base)
                })
                .collect();
            let trace = Dataset {
                axes: vec![axis],
                processed: true,
                data,
                mixed_sign: Some(*kind == "signed"),
                ..Default::default()
            };
            let picks = process::auto_peaks(&trace);
            let mut groups = spin::multiplets_from_peaks(&trace, &picks);
            if id % 2 == 0 {
                groups.reverse();
            }
            let start = std::time::Instant::now();
            let found = spin::check_satellites(&trace, &groups);
            let us = start.elapsed().as_micros();
            let close = |t: usize, hz: f64| {
                ((groups[t].ppm - 3.) * mhz - hz).abs() <= bin.max(width * 0.25)
            };
            let visible = [pos, hi, lo]
                .iter()
                .all(|&x| (0..groups.len()).any(|t| close(t, x)));
            let hit = found
                .iter()
                .find(|h| close(h.parent, pos) && close(h.high, hi) && close(h.low, lo));
            let (err, mid, agr) = hit.map_or((0., 0., 0.), |h| {
                (
                    h.separation_hz - sep,
                    h.midpoint_offset_hz - offset,
                    h.agreement,
                )
            });
            println!(
                "{kind} {id} {k} {} {} {} {} {} {err:.4} {mid:.4} {agr:.4} {us} {}",
                picks.len(),
                groups.len(),
                visible as u8,
                hit.is_some() as u8,
                found.len(),
                hit.map_or("-".to_string(), |h| format!(
                    "{}{}{}",
                    groups[h.parent].label, groups[h.high].label, groups[h.low].label
                ))
            );
        }
    }
}
