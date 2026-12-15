//! Synthetic controls independent of the production eigensolver and renderer.
use renmr::{
    C,
    spin::{self, Coupling, Spin, System},
};
use rustfft::FftPlanner;
use std::f64::consts::{PI, TAU};

const SW: f64 = 512.;
const POINTS: usize = 4096;

type Matrix<const N: usize> = [[C; N]; N];

fn product<const N: usize>(a: &Matrix<N>, b: &Matrix<N>) -> Matrix<N> {
    let mut out = [[C::ZERO; N]; N];
    for (row, left) in out.iter_mut().zip(a) {
        for (&x, right) in left.iter().zip(b) {
            for (y, &z) in row.iter_mut().zip(right) {
                *y += x * z;
            }
        }
    }
    out
}

// Propagate transverse magnetization in the full product basis, including
// a separate bit for every equivalent nucleus. N = 2^(number of nuclei).
fn reference_fid<const N: usize>(system: &System, mhz: f64, carrier: f64) -> Vec<C> {
    let sites: Vec<_> = system
        .spins
        .iter()
        .enumerate()
        .flat_map(|(s, spin)| std::iter::repeat_n(s, spin.count))
        .collect();
    assert_eq!(N, 1 << sites.len());
    let mut h = [[C::ZERO; N]; N];
    let mut raising = [[C::ZERO; N]; N];
    for state in 0..N {
        for (i, &s) in sites.iter().enumerate() {
            let up = state & (1 << i) != 0;
            let hz = (system.spins[s].ppm - carrier) * mhz;
            h[state][state].re += if up { hz / 2. } else { -hz / 2. };
            if !up {
                raising[state | (1 << i)][state] = C::ONE;
            }
            // For spin-½, I_i · I_j = swap(i,j)/2 - identity/4.
            for (j, &t) in sites.iter().enumerate().take(i) {
                if let Some(edge) = system
                    .couplings
                    .iter()
                    .find(|e| (e.a, e.b) == (s, t) || (e.a, e.b) == (t, s))
                {
                    let swapped = if up == (state & (1 << j) != 0) {
                        state
                    } else {
                        state ^ (1 << i) ^ (1 << j)
                    };
                    h[state][swapped].re += edge.hz / 2.;
                    h[state][state].re -= edge.hz / 4.;
                }
            }
        }
    }
    // One dwell of evolution, U = exp(2πi H / SW), by a Taylor polynomial.
    let mut u = [[C::ZERO; N]; N];
    for (i, row) in u.iter_mut().enumerate() {
        row[i] = C::ONE;
    }
    for k in (1..=24).rev() {
        u = product(&h, &u);
        for (i, row) in u.iter_mut().enumerate() {
            for x in row.iter_mut() {
                *x *= C::new(0., TAU / (SW * k as f64));
            }
            row[i] += 1.;
        }
    }
    let adjoint = std::array::from_fn(|i| std::array::from_fn(|j| u[j][i].conj()));
    let mut rho = raising;
    let mut fid = Vec::with_capacity(POINTS);
    for _ in 0..POINTS {
        let signal: C = rho
            .iter()
            .flatten()
            .zip(raising.iter().flatten())
            .map(|(&x, &r)| x * r.conj())
            .sum();
        // Each nucleus contributes N/2 unit matrix elements at t = 0.
        fid.push(signal * (2. / N as f64));
        rho = product(&product(&u, &rho), &adjoint);
    }
    fid
}

fn system(shifts: &[(f64, usize)], edges: &[(usize, usize, f64)]) -> System {
    System {
        spins: shifts
            .iter()
            .map(|&(ppm, count)| Spin {
                ppm,
                count,
                sigma_ppm: 0.04,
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
                sigma_hz: 2.,
            })
            .collect(),
        linewidth_hz: 0.9,
    }
}

fn check<const N: usize>(
    truth: &System,
    mhz: f64,
    carrier: f64,
    shifts_hz: &[f64],
    offsets_hz: &[f64],
) -> spin::Fit {
    let mut fid = reference_fid::<N>(truth, mhz, carrier);
    // Compare undamped complex signals through two seconds, before the
    // renderer truncates the Lorentzian tails.
    let lines = spin::lines(truth, mhz).unwrap();
    for (t, &expected) in fid.iter().take(2 * SW as usize + 1).enumerate() {
        let signal: C = lines
            .iter()
            .map(|l| {
                let hz = (l.ppm - carrier) * mhz;
                C::from_polar(l.intensity, TAU * hz * t as f64 / SW)
            })
            .sum();
        assert!(
            (signal - expected).norm() < 1e-8,
            "sample {t}: {signal} vs {expected}"
        );
    }

    // Exponential decay gives the desired FWHM. Integrate the one-sided
    // signal with half weight at t = 0 and retain ±80 Hz in descending ppm.
    for (t, point) in fid.iter_mut().enumerate() {
        *point *= 2. / SW * (-PI * truth.linewidth_hz * t as f64 / SW).exp();
    }
    fid[0] *= 0.5;
    FftPlanner::new().plan_fft_forward(POINTS).process(&mut fid);
    fid.rotate_left(POINTS / 2);
    let bin_hz = SW / POINTS as f64;
    let radius = (80. / bin_hz) as usize;
    let (ppm, observed): (Vec<_>, Vec<_>) = (POINTS / 2 - radius..=POINTS / 2 + radius)
        .rev()
        .map(|i| {
            let hz = (i as f64 - POINTS as f64 / 2.) * bin_hz;
            (carrier + hz / mhz, fid[i].re)
        })
        .unzip();
    let calculated = spin::simulate(truth, &ppm, mhz).unwrap();
    let max_diff = calculated
        .iter()
        .zip(&observed)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max);
    let power = observed.iter().map(|x| x * x).sum::<f64>();
    let error = |trace: &[f64]| {
        assert_eq!(trace.len(), observed.len());
        (trace
            .iter()
            .zip(&observed)
            .map(|(x, y)| (x - y).powi(2))
            .sum::<f64>()
            / power)
            .sqrt()
    };
    let forward_error = error(&calculated);
    eprintln!("simulation max = {max_diff:.6}, relative L2 = {forward_error:.6}");
    // The simulator truncates Lorentzian tails after 32 linewidths.
    // The FFT includes these tails plus small periodic replicas.
    assert!(max_diff < 0.0008 && forward_error < 0.003);

    let mut prior = truth.clone();
    prior.linewidth_hz = 1.2;
    assert_eq!(prior.spins.len(), shifts_hz.len());
    assert_eq!(prior.couplings.len(), offsets_hz.len());
    for (site, delta) in prior.spins.iter_mut().zip(shifts_hz) {
        site.ppm += delta / mhz;
    }
    for (edge, delta) in prior.couplings.iter_mut().zip(offsets_hz) {
        edge.hz += delta;
    }
    let fit = spin::fit(&prior, &ppm, &observed, mhz).unwrap();
    let fit_error = error(&fit.simulated);
    eprintln!(
        "fit relative L2 = {fit_error:.6}, width = {:.6} Hz",
        fit.system.linewidth_hz
    );
    assert!(fit_error < 0.02, "{:?}", fit.system);
    assert!((fit.system.linewidth_hz - truth.linewidth_hz).abs() < 0.02);
    fit
}

// Check recovery with the supplied site order and coupling-sign priors.
// Reversing all J signs together cannot be resolved by this spectrum.
fn check_parameters(fit: &spin::Fit, truth: &System, mhz: f64) {
    for (s, t) in fit.system.spins.iter().zip(&truth.spins) {
        assert!((s.ppm - t.ppm).abs() * mhz < 0.05, "{s:?} vs {t:?}");
    }
    for (j, t) in fit.system.couplings.iter().zip(&truth.couplings) {
        assert!((j.hz - t.hz).abs() < 0.1, "{j:?} vs {t:?}");
    }
}

#[test]
fn abx_with_negative_geminal_coupling() {
    let truth = system(
        &[(2.916, 1), (2.930, 1), (3.094, 1)],
        &[(0, 1, -12.4), (0, 2, 8.3), (1, 2, 3.1)],
    );
    let fit = check::<8>(&truth, 500., 3., &[0.6, -0.4, 0.7], &[0.6, -0.5, 0.4]);
    check_parameters(&fit, &truth, 500.);
}

#[test]
fn resolve_relative_signs_without_claiming_an_absolute_sign() {
    let truth = system(
        &[(2.90, 1), (2.96, 1), (3.015, 1)],
        &[(0, 1, 8.2), (1, 2, -11.4), (0, 2, 5.3)],
    );
    let mhz = 400.;
    let ppm: Vec<_> = (0..=1600).map(|i| 3.2 - i as f64 * 0.00025).collect();
    let observed = spin::simulate(&truth, &ppm, mhz).unwrap();
    let mut reversed = truth.clone();
    for j in &mut reversed.couplings {
        j.hz = -j.hz;
    }
    let mirror = spin::simulate(&reversed, &ppm, mhz).unwrap();
    assert!(
        observed
            .iter()
            .zip(mirror)
            .all(|(a, b)| (a - b).abs() < 1e-9)
    );

    // Fix the first sign as a convention. Use identical magnitude priors
    // in every branch, narrow enough that the bounds exclude zero.
    for (second, third) in [(1., 1.), (1., -1.), (-1., 1.), (-1., -1.)] {
        let mut prior = truth.clone();
        prior.linewidth_hz = 1.1;
        for (j, guess) in prior
            .couplings
            .iter_mut()
            .zip([8., second * 11.6, third * 5.1])
        {
            j.hz = guess;
            j.sigma_hz = 1.;
        }
        let fit = spin::fit(&prior, &ppm, &observed, mhz).unwrap();
        if second < 0. && third > 0. {
            check_parameters(&fit, &truth, mhz);
            assert!(fit.relative_error < 0.02);
        } else {
            assert!(
                fit.relative_error > 0.05,
                "{second}, {third}: {}",
                fit.relative_error
            );
        }
    }
}

#[test]
fn low_field_para_disubstituted_aromatic_aa_prime_bb_prime() {
    // H2,H6,H3,H5. Each pair shares a shift but has distinct ortho and
    // para couplings to the other pair. The two within-pair J are meta.
    let truth = system(
        &[(7.12, 1), (7.12, 1), (7.28, 1), (7.28, 1)],
        &[
            (0, 1, 2.4),
            (2, 3, 2.1),
            (0, 2, 8.5),
            (1, 3, 8.5),
            (0, 3, 0.6),
            (1, 2, 0.6),
        ],
    );
    // Δν = 9.6 Hz at 60 MHz. Symmetry makes individual labels ambiguous.
    check::<16>(
        &truth,
        60.,
        7.2,
        &[0.5, 0.5, -0.4, -0.4],
        &[0.3, -0.2, -0.4, -0.4, 0.25, 0.25],
    );
}

#[test]
fn grouped_a2bc_in_the_strong_coupling_regime() {
    let truth = system(
        &[(2.97, 2), (3., 1), (3.022, 1)],
        &[(0, 1, 7.5), (0, 2, 2.1), (1, 2, 6.2)],
    );
    let fit = check::<16>(&truth, 200., 3., &[-0.45, 0.5, 0.35], &[0.5, -0.3, 0.4]);
    check_parameters(&fit, &truth, 200.);
}

#[test]
fn exact_aromatic_fid_through_blind_processing() {
    use renmr::{Axis, Dataset, process};
    let arom = system(
        &[(7.12, 1), (7.12, 1), (7.28, 1), (7.28, 1)],
        &[
            (0, 1, 2.4),
            (2, 3, 2.1),
            (0, 2, 8.5),
            (1, 3, 8.5),
            (0, 3, 0.6),
            (1, 2, 0.6),
        ],
    );
    let axis = Axis {
        points: POINTS,
        width_hz: SW,
        center_ppm: 7.2,
        frequency_mhz: 60.,
        nucleus: "1H".into(),
        ..Default::default()
    };
    let generated = spin::simulate_fid(&arom, &axis, [0., 0.]).unwrap();
    let reference = reference_fid::<16>(&arom, 60., 7.2);
    for (i, (&a, b)) in generated.iter().zip(reference).enumerate() {
        let decay = (-PI * arom.linewidth_hz * i as f64 / SW).exp();
        assert!((a - b.conj() * decay).norm() < 1e-8);
    }
    let mut mixture = arom.clone();
    mixture
        .spins
        .extend(system(&[(4.7, 1), (9.9, 1)], &[]).spins);
    let make = |angles| Dataset {
        data: spin::simulate_fid(&mixture, &axis, angles).unwrap(),
        axes: vec![axis.clone()],
        ..Default::default()
    };
    let ideal = process::process(
        &make([0., 0.]),
        &process::Options {
            auto_phase: false,
            baseline: false,
            ..Default::default()
        },
    )
    .unwrap();
    for phase in [[132., -170.], [-87., 145.]] {
        let mut raw = make(phase);
        let mut state = 4677u32;
        for (i, z) in raw.data.iter_mut().enumerate() {
            let t = i as f64;
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            *z += C::from_polar(0.01, TAU * state as f64 / 4294967296.)
                + C::from_polar(0.2 * (-t / 4.).exp(), t);
        }
        let (s, estimate) = process::process_with_phase(&raw, &Default::default()).unwrap();
        let [a, b] = estimate.unwrap();
        let mut error = 0.;
        let mut power = 0.;
        for (i, (x, y)) in s.data.iter().zip(&ideal.data).enumerate() {
            if (s.axes[0].ppm(i) - 7.2).abs() < 0.35 {
                error += (x.re - y.re).powi(2);
                power += y.re.powi(2);
            }
        }
        let shape = (error / power).sqrt();
        let area = process::integrate(&s, 6.85, 7.55) / process::integrate(&ideal, 6.85, 7.55);
        eprintln!("AA'BB' {phase:?} vs {estimate:?} shape {shape:.5}, area ratio {area:.5}");
        assert!((a - phase[0]).abs() < 2. && (b - phase[1]).abs() < 5.);
        assert!(shape < 0.04 && (area - 1.).abs() < 0.04);
    }
}
