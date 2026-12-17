//! Known-topology stress test for small proton systems. Run with
//! `cargo run --release --locked -p renmr --example spin_challenge -- [standard|signs|five] [seeds] [first]`.
//!
//! The forward model is shared with the fitter. These are recovery tests
//! under noise and wrong starting values, not independent experimental data.
//! Report the full residual including an omitted 9H singlet, and separately
//! the error against the noiseless target in fixed ±22 Hz windows.
//! A single graph permutation must explain both shifts and |J|. Report
//! direct label errors too. Relative signs ignore a global sign reversal.
//! The four backgrounds share target and noise. A measured 9H line is
//! supplied to the model in one case and withheld in another. Repeated
//! seeds across modes also reuse the signal with different starting priors.
//! The primary check requires every coupled shift and |J| within 0.5 Hz
//! and every target window within 10%. Count sign and label recovery,
//! singlet placement, and the full residual independently.
use renmr::spin::{Coupling, Spin, System, refine_assignment_with_cancel, simulate_voigt};
use std::{env, time::Instant};

type Network = (Vec<f64>, Vec<usize>, Vec<(usize, usize, f64)>);
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 32) as f64 + 0.5) / 4294967296.
    }
    fn s(&mut self) -> f64 {
        2. * self.u() - 1.
    }
}
fn permutations_of(p: &mut [usize], i: usize, out: &mut Vec<Vec<usize>>) {
    if i == p.len() {
        out.push(p.to_vec());
        return;
    }
    for j in i..p.len() {
        p.swap(i, j);
        permutations_of(p, i + 1, out);
        p.swap(i, j);
    }
}
fn fmt(v: impl Iterator<Item = f64>) -> String {
    v.map(|x| format!("{x:.3}")).collect::<Vec<_>>().join(",")
}
fn rel(a: &[f64], b: &[f64], ks: &[usize]) -> f64 {
    (ks.iter().map(|&k| (a[k] - b[k]).powi(2)).sum::<f64>()
        / ks.iter().map(|&k| a[k].powi(2)).sum::<f64>())
    .sqrt()
}
fn main() {
    let mut args = env::args().skip(1);
    let mode = args.next().unwrap_or_else(|| "standard".into());
    let (stress, default_seeds) = match mode.as_str() {
        "standard" | "five" => (mode == "five", 6),
        "signs" => (true, 24),
        _ => panic!("choose standard, signs or five"),
    };
    let seeds = args.next().map_or(default_seeds, |s| {
        s.parse::<usize>().expect("number of seeds")
    });
    let from = args
        .next()
        .map_or(0, |s| s.parse::<usize>().expect("first seed"));
    let (mut total, mut passed, mut signs, mut labels) = (0, 0, 0, 0);
    let models = &["AX", "AB", "ethyl", "iso", "ABX", "ABC", "four", "five"];
    println!(
        "id\tcase\tseed\tbg\tsigns\tmhz\twidth\teta\tprior_span_Hz\tms\teval\twin\tsite_max\tfull\tsitefit\tscore\tscale\tfitwidth\tfiteta\tdx\tdj\tlabel_dx\tlabel_dj\tperm\twrong_sign\tsign_effect\tsign_min\tpoor\tprior_x\ttruth_x\tfit_x\tprior_j\ttruth_j\tfit_j\thash\tpass\tpass_relative_sign\tpass_labeled\tsinglet_error_hz"
    );
    for k in from..from + seeds {
        for (mi, &model) in models.iter().enumerate() {
            if stress && (mi < 4 || (model == "five") != (mode == "five")) {
                continue;
            }
            let mut rng = Rng(3_857_429 + 37_207 * k as u64 + 70_202 * mi as u64);
            let (offsets, counts, edges): Network = match model {
                "AX" => (vec![0., 165.], vec![1, 1], vec![(0, 1, 7.3)]),
                "AB" => (vec![0., 13.], vec![1, 1], vec![(0, 1, -12.2)]),
                "ethyl" => (vec![0., 220.], vec![3, 2], vec![(0, 1, 7.2)]),
                "iso" => (vec![0., 180.], vec![6, 1], vec![(0, 1, 6.7)]),
                "ABX" => (
                    vec![0., 14., 158.],
                    vec![1, 1, 1],
                    vec![(0, 1, -12.4), (0, 2, 4.6), (1, 2, 9.3)],
                ),
                "ABC" => (
                    vec![0., 11., 28.],
                    vec![1; 3],
                    vec![(0, 1, 8.8), (0, 2, 2.9), (1, 2, 6.6)],
                ),
                "four" => (
                    vec![0., 14., 122., 192.],
                    vec![1; 4],
                    vec![(0, 1, -12.2), (0, 2, 4.6), (1, 2, 9.8), (2, 3, 6.7)],
                ),
                _ => (
                    vec![0., 13., 86., 121., 197.],
                    vec![1; 5],
                    vec![
                        (0, 1, -12.3),
                        (0, 2, 4.7),
                        (1, 2, 9.3),
                        (2, 3, 7.2),
                        (3, 4, 6.1),
                    ],
                ),
            };
            let n = counts.len();
            let m = [400., 500., 600.][k % 3];
            let w = 0.85 + 0.6 * rng.u();
            let eta = if k % 2 == 0 { 0. } else { 0.24 };
            let span = [5., 12., 22.][(k / 2) % 3];
            let base = 2.0 + rng.s() * 0.012;
            let dh = 0.2;
            let ppm = (0..4096)
                .map(|i| 2. + (390. - i as f64 * dh) / m)
                .collect::<Vec<_>>();
            let target = System {
                linewidth_hz: w,
                spins: offsets
                    .iter()
                    .zip(&counts)
                    .map(|(x, &count)| Spin {
                        ppm: base + (x + 1.9 * rng.s()) / m,
                        sigma_ppm: 0.08,
                        count,
                        pinned: false,
                        copies: 1,
                    })
                    .collect(),
                couplings: edges
                    .iter()
                    .map(|&(a, b, hz)| Coupling {
                        a,
                        b,
                        hz: hz + 0.65 * rng.s(),
                        sigma_hz: if stress { 3.8 } else { 2.5 },
                    })
                    .collect(),
            };
            let mut prior = target.clone();
            prior.linewidth_hz = 1.1;
            for s in &mut prior.spins {
                s.ppm += span * rng.s() / m;
            }
            for (i, j) in prior.couplings.iter_mut().enumerate() {
                j.hz += 1.6 * rng.s();
                if stress && i == 1 {
                    j.hz = -j.hz;
                }
            }
            // Keep the noise and the target identical across backgrounds.
            let y = simulate_voigt(&target, &ppm, m, eta).unwrap();
            let sigma = y.iter().copied().fold(0., f64::max) * 0.0015;
            let noise = (0..ppm.len())
                .map(|_| sigma * (rng.s() + rng.s() + rng.s()))
                .collect::<Vec<_>>();
            let windows = target
                .spins
                .iter()
                .map(|s| {
                    (0..ppm.len())
                        .filter(|&i| (ppm[i] - s.ppm).abs() * m <= 22.)
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let mut ks = windows.concat();
            ks.sort_unstable();
            ks.dedup();
            // The sign-only perturbation shows whether a wrong sign would
            // materially affect the spectrum with all other values fixed.
            let mut sig_effect = vec![];
            let ne = edges.len();
            for bits in 0..(1 << ne) {
                if bits & (1 << (ne - 1)) != 0 {
                    sig_effect.push(sig_effect[(1 << ne) - 1 - bits]);
                    continue;
                }
                let mut alt = target.clone();
                for (l, j) in alt.couplings.iter_mut().enumerate() {
                    if bits & (1 << l) != 0 {
                        j.hz = -j.hz;
                    }
                }
                sig_effect.push(rel(&y, &simulate_voigt(&alt, &ppm, m, eta).unwrap(), &ks));
            }
            let sign_min = sig_effect[1..sig_effect.len() - 1]
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min);
            let mut permutations = vec![];
            permutations_of(&mut (0..n).collect::<Vec<_>>(), 0, &mut permutations);
            // These small permutations preserve counts and every edge.
            let mappings = permutations
                .into_iter()
                .filter(|p| (0..n).all(|i| counts[i] == counts[p[i]]))
                .filter_map(|p| {
                    let map = edges
                        .iter()
                        .map(|&(i, j, _)| {
                            edges.iter().position(|&(u, v, _)| {
                                (p[i] == u && p[j] == v) || (p[i] == v && p[j] == u)
                            })
                        })
                        .collect::<Option<Vec<_>>>()?;
                    Some((p, map))
                })
                .collect::<Vec<_>>();
            let sx = |sys: &System| fmt(sys.spins.iter().map(|s| (s.ppm - base) * m));
            let sj = |sys: &System| fmt(sys.couplings.iter().map(|j| j.hz));
            let singlet_shift = span * rng.s() / m;
            for (bg, number, known) in [
                ("clean", 0, false),
                ("9H", 9, true),
                ("15H", 15, true),
                ("foreign", 9, false),
            ] {
                let id = format!("{model}-{k}-{bg}");
                let mut sys = prior.clone();
                let mut truth = target.clone();
                let mut data = y.iter().zip(&noise).map(|(a, b)| a + b).collect::<Vec<_>>();
                if number > 0 {
                    let mut s = Spin {
                        ppm: base - 235. / m,
                        sigma_ppm: 0.08,
                        count: number,
                        pinned: false,
                        copies: 1,
                    };
                    let sing = System {
                        linewidth_hz: w,
                        spins: vec![s.clone()],
                        couplings: vec![],
                    };
                    for (a, b) in data
                        .iter_mut()
                        .zip(simulate_voigt(&sing, &ppm, m, eta).unwrap())
                    {
                        *a += b;
                    }
                    if known {
                        truth.spins.push(s.clone());
                        s.ppm += singlet_shift;
                        sys.spins.push(s);
                    }
                }
                let hash = data
                    .iter()
                    .fold(0u64, |a, x| a.rotate_left(5) ^ x.to_bits());
                let now = Instant::now();
                let f =
                    refine_assignment_with_cancel(&sys, &sys, &ppm, &data, m, || false).unwrap();
                let ms = now.elapsed().as_secs_f64() * 1000.;
                let win = rel(&y, &f.simulated, &ks);
                let worst = windows
                    .iter()
                    .map(|r| rel(&y, &f.simulated, r))
                    .fold(0., f64::max);
                let e = mappings
                    .iter()
                    .map(|(p, map)| {
                        let dx = (0..n)
                            .map(|i| (target.spins[i].ppm - f.system.spins[p[i]].ppm).abs() * m)
                            .fold(0., f64::max);
                        let dj = (0..ne)
                            .map(|i| {
                                (target.couplings[i].hz.abs() - f.system.couplings[map[i]].hz.abs())
                                    .abs()
                            })
                            .fold(0., f64::max);
                        let bits = (0..ne)
                            .map(|i| {
                                if target.couplings[i].hz * f.system.couplings[map[i]].hz < 0. {
                                    1 << i
                                } else {
                                    0
                                }
                            })
                            .sum::<usize>();
                        (dx, dj, bits)
                    })
                    .collect::<Vec<_>>();
                let best = (0..e.len())
                    .min_by(|&i, &j| (e[i].0.hypot(e[i].1)).total_cmp(&e[j].0.hypot(e[j].1)))
                    .unwrap();
                let (dx, dj, bits) = e[best];
                let perm = mappings[best]
                    .0
                    .iter()
                    .map(|i| i.to_string())
                    .collect::<String>();
                let wrong = usize::from(bits != 0 && bits != (1 << ne) - 1);
                let ok = dx <= 0.5 && dj <= 0.5 && worst <= 0.10 && win <= 0.10;
                let sign_ok = ok && wrong == 0;
                let labeled = sign_ok && e[0].0 <= 0.5 && e[0].1 <= 0.5;
                let singlet = if known {
                    format!(
                        "{:.6}",
                        (truth.spins[n].ppm - f.system.spins[n].ppm).abs() * m
                    )
                } else {
                    String::new()
                };
                total += 1;
                passed += i32::from(ok);
                signs += i32::from(sign_ok);
                labels += i32::from(labeled);
                println!(
                    "{id}\t{model}\t{k}\t{bg}\t{}\t{m}\t{w:.4}\t{eta}\t{span}\t{ms:.3}\t{}\t{win:.6}\t{worst:.6}\t{:.6}\t{:.6}\t{:.7}\t{:.5}\t{:.4}\t{:.3}\t{dx:.4}\t{dj:.4}\t{:.4}\t{:.4}\t{perm}\t{wrong}\t{:.5}\t{sign_min:.5}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{hash:016x}\t{ok}\t{sign_ok}\t{labeled}\t{singlet}",
                    stress as usize,
                    f.evaluations,
                    f.relative_error,
                    f.site_error.unwrap_or(-1.),
                    f.score,
                    f.scale,
                    f.system.linewidth_hz,
                    f.gaussian_fraction,
                    e[0].0,
                    e[0].1,
                    sig_effect[bits],
                    f.poor_match as usize,
                    sx(&sys),
                    sx(&truth),
                    sx(&f.system),
                    sj(&sys),
                    sj(&truth),
                    sj(&f.system)
                );
            }
        }
    }
    eprintln!(
        "{mode} · {total} paired scenarios · {passed} within tolerance · {signs} including relative signs · {labels} including original labels"
    );
}
