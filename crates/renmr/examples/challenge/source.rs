//! Synthetic ¹H spin systems, not assigned experimental compounds.
use renmr::spin::{self, Coupling, Spin, System};
use serde::Serialize;
use std::f64::consts::{PI, TAU};

pub const NAMES: [&str; 5] = ["AA′BB′", "ABCD", "Five-spin ring", "Ethyl", "ABX"];
pub const CASES: [&str; 18] = [
    "Clean AA′BB′",
    "Crowded ABCD",
    "Five aromatic protons",
    "Noisy binary",
    "Opposite shifts",
    "Overlapping rings",
    "Trace impurity",
    "Sloping background",
    "Broad signals",
    "Five components",
    "Unknown impurity",
    "No matching compound",
    "Noise only",
    "Severe noise",
    "Shift beyond search",
    "Distorted profiles",
    "Random composition",
    "Site and J drift",
];

fn system(spins: &[(f64, usize)], edges: &[(usize, usize, f64)]) -> System {
    System {
        spins: spins
            .iter()
            .map(|&(ppm, count)| Spin {
                ppm,
                count,
                sigma_ppm: 0.05,
                pinned: false,
                copies: 1,
            })
            .collect(),
        couplings: edges
            .iter()
            .map(|&(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 1.0,
            })
            .collect(),
        linewidth_hz: 1.4,
    }
}

pub fn references() -> Vec<System> {
    // Each ring site is a separate nucleus, even at coincident shifts.
    // Entries follow the order of protons around a six-membered ring.
    vec![
        system(
            &[(7.12, 1), (7.28, 1), (7.28, 1), (7.12, 1)],
            &[
                (0, 1, 8.5),
                (2, 3, 8.5),
                (0, 3, 2.4),
                (1, 2, 2.1),
                (0, 2, 0.6),
                (1, 3, 0.6),
            ],
        ),
        system(
            &[(7.115, 1), (7.143, 1), (7.182, 1), (7.253, 1)],
            &[
                (0, 1, 8.1),
                (1, 2, 7.5),
                (2, 3, 8.3),
                (0, 2, 1.7),
                (1, 3, 2.0),
                (0, 3, 0.45),
            ],
        ),
        system(
            &[(7.305, 1), (7.215, 1), (7.185, 1), (7.215, 1), (7.305, 1)],
            &[
                (0, 1, 7.9),
                (1, 2, 7.6),
                (2, 3, 7.6),
                (3, 4, 7.9),
                (0, 2, 1.6),
                (1, 3, 1.9),
                (2, 4, 1.6),
                (0, 4, 2.1),
                (0, 3, 0.5),
                (1, 4, 0.5),
            ],
        ),
        system(&[(1.28, 3), (4.18, 2)], &[(0, 1, 7.14)]),
        system(
            &[(2.916, 1), (2.930, 1), (3.094, 1)],
            &[(0, 1, -12.4), (0, 2, 8.3), (1, 2, 3.1)],
        ),
    ]
}

// SplitMix64, with one stream per example. Reproducible regardless of worker order.
struct Rng(u64);
impl Rng {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.
    }
    fn normal(&mut self) -> f64 {
        (-2. * (1. - self.uniform()).ln()).sqrt() * (TAU * self.uniform()).cos()
    }
}

#[derive(Serialize)]
pub struct Truth {
    pub seed: u64,
    pub scenario: &'static str,
    pub field: f64,
    pub scales: [f64; 5],
    pub offsets: [f64; 5],
    pub widths: [f64; 5],
    pub unknown: Option<(f64, f64, f64)>,
    pub baseline: [f64; 2],
    pub noise_sd: f64,
    pub phase_deg: f64,
    pub site_drift_hz: Vec<Vec<f64>>,
    pub j_drift_hz: Vec<Vec<f64>>,
}

pub fn generate(seed: u64, index: usize) -> renmr::Result<(Truth, Vec<f64>)> {
    let mode = index % CASES.len();
    let field = [60., 200., 400., 600.][index / CASES.len() % 4];
    let seed = seed.wrapping_add((index as u64).wrapping_mul(0xd1342543de82ef95));
    let mut rng = Rng(seed);
    let mut scales = [0.; 5];
    let active: &[usize] = match mode {
        0 => &[0],
        1 => &[1],
        2 => &[2],
        3 => &[0, 3],
        4 => &[4, 3],
        5 => &[0, 1, 2],
        6 => &[3, 4],
        7 => &[2, 3, 4],
        8 => &[1, 4],
        9 => &[0, 1, 2, 3, 4],
        10 => &[0, 4],
        11 | 12 => &[],
        13 => &[2, 3],
        14 => &[3],
        15 | 17 => &[0, 1, 3, 4],
        16 => &[],
        _ => unreachable!(),
    };
    for &i in active {
        scales[i] = 0.3 + 0.9 * rng.uniform()
    }
    if mode == 16 {
        let mask = 1 + (rng.uniform() * 31.) as u32;
        for (i, scale) in scales.iter_mut().enumerate() {
            if mask & (1 << i) != 0 {
                *scale = 0.05 + 1.45 * rng.uniform()
            }
        }
    }
    if mode == 6 {
        scales[4] = scales[3] * (0.008 + 0.022 * rng.uniform())
    }
    let mut offsets = std::array::from_fn(|_| 0.024 * (rng.uniform() - 0.5));
    if mode == 4 {
        offsets[3] = 0.07 + 0.026 * rng.uniform();
        offsets[4] = -0.07 - 0.026 * rng.uniform()
    }
    if mode == 16 {
        offsets = std::array::from_fn(|_| 0.16 * (rng.uniform() - 0.5));
    }
    if mode == 14 {
        offsets[3] = 0.28 + 0.25 * rng.uniform()
    }
    let widths = std::array::from_fn(|_| {
        if mode == 8 {
            3.6 + 1.5 * rng.uniform()
        } else {
            1.05 + 0.95 * rng.uniform()
        }
    });
    let phase_deg = if mode == 15 {
        10. + 12. * rng.uniform()
    } else {
        0.
    };
    let phase = phase_deg * PI / 180.;
    let unknown = matches!(mode, 10 | 11)
        .then(|| (5.6 + 0.5 * rng.uniform(), 0.15 + 0.25 * rng.uniform(), 1.3));
    let n = 8192;
    let mut y = vec![0.; n];
    // Sample continuous, untruncated Lorentzians directly. Include dispersion
    // in phase-damaged cases. The fitter uses a separate finite-tail renderer.
    let mut add = |center: f64, intensity: f64, width: f64| {
        let amp = intensity * 2. / (PI * width);
        let (sin, cos) = phase.sin_cos();
        for (k, v) in y.iter_mut().enumerate() {
            let t = (8.5 - k as f64 * 8. / n as f64 - center) * field * 2. / width;
            *v += amp * (cos + t * sin) / (1. + t * t);
        }
    };
    let mut site_drift_hz = vec![];
    let mut j_drift_hz = vec![];
    for (i, mut sys) in references().into_iter().enumerate() {
        let shifts: Vec<_> = sys
            .spins
            .iter_mut()
            .map(|s| {
                let jitter = match mode {
                    15 => 0.45 * rng.normal(),
                    17 => 0.08 * rng.normal(),
                    _ => 0.,
                };
                s.ppm += offsets[i] + jitter / field;
                jitter
            })
            .collect();
        let couplings: Vec<_> = sys
            .couplings
            .iter_mut()
            .map(|j| {
                let jitter = match mode {
                    15 => 0.35 * rng.normal(),
                    17 => 0.08 * rng.normal(),
                    _ => 0.,
                };
                j.hz += jitter;
                jitter
            })
            .collect();
        site_drift_hz.push(shifts);
        j_drift_hz.push(couplings);
        if scales[i] > 0. {
            for line in spin::lines(&sys, field)? {
                add(line.ppm, line.intensity * scales[i], widths[i])
            }
        }
    }
    if let Some((ppm, scale, width)) = unknown {
        add(ppm, scale, width)
    }
    let max = y.iter().copied().fold(0., f64::max);
    let noise_sd = match mode {
        0 => 0.,
        3 => max / (20. + 50. * rng.uniform()),
        6 => max / 2000.,
        12 => 0.03,
        13 => max / (2. + 4. * rng.uniform()),
        _ => max / (150. + 350. * rng.uniform()),
    };
    let baseline = if mode == 7 {
        [0.085 * max, -0.18 * max]
    } else {
        [0., 0.]
    };
    for (k, v) in y.iter_mut().enumerate() {
        *v +=
            baseline[0] + baseline[1] * (k as f64 / (n - 1) as f64 - 0.5) + noise_sd * rng.normal();
    }
    Ok((
        Truth {
            seed,
            scenario: CASES[mode],
            field,
            scales,
            offsets,
            widths,
            unknown,
            baseline,
            noise_sd,
            phase_deg,
            site_drift_hz,
            j_drift_hz,
        },
        y,
    ))
}
