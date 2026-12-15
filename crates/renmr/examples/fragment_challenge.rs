//! Blind synthetic CH–CH₂ benchmark. Run with
//! `cargo run --release -p renmr --example fragment_challenge -- [seed]`.
//!
//! Recovery requires every shift and every signed J within 0.5 Hz, allowing
//! only a consistent exchange of the CH₂ protons. Any Ok on a negative is a
//! false accept. Ambiguous fits count in these metrics and are flagged separately.
//! The positives use the same spin simulator as the fitter, so this measures
//! search and assignment under clutter, not accuracy on experimental spectra.
use renmr::{
    Result,
    spin::{Coupling, ProtonAssignment, Spin, System, assign_protons, simulate},
    structure,
};

const CASES: usize = 20; // per class
const TOLERANCE_HZ: f64 = 0.5;

struct Random(u64);

impl Random {
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        // SplitMix64, with a separate stream start for each case.
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        x ^= x >> 31;
        lo + (hi - lo) * (x >> 11) as f64 / (1u64 << 53) as f64
    }
}

struct Outcome {
    report: String,
    accepted: bool,
    recovered: bool,
    ambiguous: bool,
}

fn run(seed: u64, index: usize) -> Result<Outcome> {
    let mut rng = Random(seed.wrapping_add(index as u64));
    let positive = index < CASES;
    let mhz = [400., 500., 600.][index % 3];
    let ppm: Vec<_> = (0..=24000).map(|i| 8. - i as f64 / 3000.).collect();
    let width = rng.range(0.8, 1.6);
    let shifts = [rng.range(4.8, 6.), rng.range(2.8, 3.5), rng.range(3.7, 4.4)];
    let mut j = [rng.range(2., 6.), rng.range(7., 12.), rng.range(-16., -10.)];
    if rng.range(0., 1.) < 0.5 {
        j.swap(0, 1);
    }
    let edges = [(0, 1), (0, 2), (1, 2)];
    let mut y = if positive {
        simulate(
            &System {
                spins: shifts
                    .map(|ppm| Spin {
                        ppm,
                        count: 1,
                        sigma_ppm: 0.,
                        pinned: false,
                        copies: 1,
                    })
                    .to_vec(),
                couplings: std::array::from_fn::<_, 3, _>(|k| {
                    let (a, b) = edges[k];
                    Coupling {
                        a,
                        b,
                        hz: j[k],
                        sigma_hz: 0.,
                    }
                })
                .to_vec(),
                linewidth_hz: width,
            },
            &ppm,
            mhz,
        )?
    } else {
        vec![0.; ppm.len()]
    };

    let peak = y.iter().copied().fold(0., f64::max);
    let mut line = |center: f64, offset: f64, height: f64| {
        for (&x, v) in ppm.iter().zip(&mut y) {
            *v += height / (1. + (2. * ((x - center) * mhz - offset) / width).powi(2));
        }
    };
    let clutter = if positive {
        // Five crowded cases. Keep each unrelated multiplet separated from
        // the others and from the target so the challenge is placement.
        let n = [2, 3, 4, 10][index % 4];
        for k in 0..n {
            let base = if k % 2 == 0 { 0.5 } else { 6.3 };
            let center = base + 0.35 * (k / 2) as f64 + rng.range(-0.05, 0.05);
            let height = peak * rng.range(1.3, 3.);
            let split = rng.range(4., 10.);
            if rng.range(0., 1.) < 0.5 {
                line(center, -split, height / 2.);
                line(center, 0., height);
                line(center, split, height / 2.);
            } else {
                line(center, -split / 2., height);
                line(center, split / 2., height);
            }
        }
        n
    } else {
        // Three equal-area, independent first-order doublets of doublets.
        // The six apparent splittings differ pairwise by at least 1.7 Hz.
        for (k, center) in shifts.into_iter().enumerate() {
            let a = 2.7 + 2.3 * k as f64 + rng.range(-0.3, 0.3);
            let b = 9.6 + 2.3 * k as f64 + rng.range(-0.3, 0.3);
            for offset in [a + b, a - b, b - a, -a - b] {
                line(center, offset / 2., 0.5 / (std::f64::consts::PI * width));
            }
        }
        0
    };
    let noise_sd = rng.range(0.0008, 0.003);
    for v in &mut y {
        *v += noise_sd * (0..12).map(|_| rng.range(-0.5, 0.5)).sum::<f64>();
    }

    let kind = if positive { "positive" } else { "negative" };
    let id = format!(
        "{kind} {:02} {mhz} MHz clutter={clutter:2}",
        index % CASES + 1
    );
    let molecule = structure::parse("ClC(Br)CCl")?;
    let found = match assign_protons(&molecule, &ppm, &y, mhz, || false) {
        Ok(ProtonAssignment::Local(f)) => f,
        Ok(ProtonAssignment::Whole { .. }) => {
            return Ok(Outcome {
                report: format!("{id} pooled fit did not resolve three sites"),
                accepted: true,
                recovered: false,
                ambiguous: false,
            });
        }
        Err(e) => {
            return Ok(Outcome {
                report: format!("{id} rejected ({e})"),
                accepted: false,
                recovered: false,
                ambiguous: false,
            });
        }
    };
    let mut report = format!(
        "{id} error={:.3} ambiguous={}",
        found.window_error,
        found.alternative.is_some()
    );
    let recovered = if positive {
        let fit = &found.fit.system;
        let (shift_error, j_error) = [[0, 1, 2], [0, 2, 1]]
            .map(|order| {
                let shift_error = (0..3)
                    .map(|i| (fit.spins[order[i]].ppm - shifts[i]).abs() * mhz)
                    .fold(0., f64::max);
                let j_error = edges
                    .iter()
                    .zip(j)
                    .map(|(&(a, b), expected)| {
                        let (x, y) = (order[a], order[b]);
                        let edge = fit
                            .couplings
                            .iter()
                            .find(|c| c.a == x.min(y) && c.b == x.max(y))
                            .unwrap();
                        (edge.hz - expected).abs()
                    })
                    .fold(0., f64::max);
                (shift_error, j_error)
            })
            .into_iter()
            .min_by(|(a, b), (c, d)| a.max(*b).total_cmp(&c.max(*d)))
            .unwrap();
        let ok = shift_error.max(j_error) <= TOLERANCE_HZ;
        report += &format!(" max_shift={shift_error:.3} Hz max_J={j_error:.3} Hz recovered={ok}");
        ok
    } else {
        report += " false accept";
        false
    };
    Ok(Outcome {
        report,
        accepted: true,
        recovered,
        ambiguous: found.alternative.is_some(),
    })
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let seed = std::env::args()
        .nth(1)
        .map(|s| s.parse::<u64>())
        .transpose()?
        .unwrap_or(20261214);
    println!(
        "seed={seed} tolerance={TOLERANCE_HZ} Hz for shifts and signed J, any negative Ok is a false accept, ambiguity included"
    );
    let mut results = Vec::new();
    for start in (0..2 * CASES).step_by(4) {
        std::thread::scope(|scope| -> Result<()> {
            let jobs: Vec<_> = (start..(start + 4).min(2 * CASES))
                .map(|i| scope.spawn(move || run(seed, i)))
                .collect();
            for job in jobs {
                let outcome = job.join().unwrap()?;
                println!("{}", outcome.report);
                results.push(outcome);
            }
            Ok(())
        })?;
    }
    let (positive, negative) = results.split_at(CASES);
    let recovered = positive.iter().filter(|r| r.recovered).count();
    let wrong = positive
        .iter()
        .filter(|r| r.accepted && !r.recovered)
        .count();
    let false_accepts = negative.iter().filter(|r| r.accepted).count();
    let ambiguous = |group: &[Outcome]| group.iter().filter(|r| r.ambiguous).count();
    println!(
        "Positive: {recovered}/{CASES} recovered, {wrong} incorrect fits, {} rejected, {} ambiguous",
        CASES - recovered - wrong,
        ambiguous(positive)
    );
    println!(
        "Negative: {false_accepts}/{CASES} false accepts, {} rejected, {} ambiguous",
        CASES - false_accepts,
        ambiguous(negative)
    );
    Ok(())
}
