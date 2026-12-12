//! Independent controls synthesized in acquisition time, before quantization.
//! Generation uses no ReNMR simulator, peak picker or FFT grid.
use renmr::{
    C, Dataset,
    process::{
        Options, integrate, peaks, peaks_2d, process, process_with_phase, subtract_background,
    },
    read,
};
use std::f64::consts::{PI, TAU};

const SW: f64 = 6000.;
const MHZ: f64 = 500.;
const CARRIER: f64 = 5.;

fn acqus(points: usize, delay: f64) -> String {
    format!(
        "##$BYTORDA= 0\n##$DTYPA= 0\n##$TD= {}\n##$NUC1= <1H>\n##$BF1= {MHZ}\n\
         ##$O1= {}\n##$SW_h= {SW}\n##$GRPDLY= {delay}\n",
        2 * points,
        CARRIER * MHZ,
    )
}

// Two independent Gaussian receiver channels from a reproducible Box-Muller pair.
struct Receiver {
    seed: u32,
    noise: f64,
    bytes: Vec<u8>,
}

impl Receiver {
    fn record(&mut self, signal: C) {
        let mut uniform = || {
            self.seed = self.seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (self.seed as f64 + 0.5) / 4294967296.
        };
        let z = signal + C::from_polar(self.noise * (-2. * uniform().ln()).sqrt(), TAU * uniform());
        for v in [z.re, z.im] {
            let counts = (v * 100_000.).round() as i32;
            self.bytes.extend_from_slice(&counts.to_le_bytes());
        }
    }
}

// Each line is (ppm, initial amplitude, Lorentzian FWHM in Hz).
fn fid(lines: &[(f64, f64, f64)], delay: f64, phase: [f64; 2], noise: f64, seed: u32) -> Dataset {
    const N: usize = 16384;
    let mut receiver = Receiver {
        seed,
        noise,
        bytes: Vec::new(),
    };
    for i in 0..N {
        if i < delay.round() as usize {
            // A large filter transient should never reach the spectrum.
            receiver.record(C::new(35., -20.));
            continue;
        }
        let t = (i as f64 - delay) / SW;
        let mut z = C::default();
        for &(ppm, amplitude, width) in lines {
            let hz = (ppm - CARRIER) * MHZ;
            let phi = (phase[0] - phase[1] * hz / SW).to_radians();
            z += C::from_polar(amplitude * (-PI * width * t).exp(), TAU * hz * t + phi);
        }
        receiver.record(z);
    }
    read(&[
        ("acqus", acqus(N, delay).as_bytes()),
        ("fid", &receiver.bytes),
    ])
    .unwrap()
}

#[test]
fn off_grid_multiplets_survive_noise_filter_delay_and_blind_phasing() {
    // Triplet and quartet with the same 7.35 Hz splitting and a 3:2 area ratio.
    // Two nearby doublets interleave, and a broad minor line tests dynamic range.
    let j = 7.35 / MHZ;
    let lines = [
        (1.173 - j, 0.75, 1.1),
        (1.173, 1.5, 1.1),
        (1.173 + j, 0.75, 1.1),
        (3.212, 0.6, 1.4),
        (3.219, 0.45, 1.2),
        (3.228, 0.6, 1.4),
        (3.235, 0.45, 1.2),
        (4.091 - 1.5 * j, 0.25, 1.1),
        (4.091 - 0.5 * j, 0.75, 1.1),
        (4.091 + 0.5 * j, 0.75, 1.1),
        (4.091 + 1.5 * j, 0.25, 1.1),
        (6.542, 0.15, 2.3),
        (7.824, 1.15, 0.95),
        (9.716, 0.8, 1.2),
    ];
    for (delay, phase, noise, seed) in [
        (0., [0., 0.], 0., 1),
        (13.25, [119., -137.], 0.008, 19),
        (67.625, [-83., 218.], 0.025, 121),
        (41., [166., 68.], 0.045, 371),
    ] {
        let raw = fid(&lines, delay, phase, noise, seed);
        let (s, estimate) = process_with_phase(&raw, &Options::default()).unwrap();
        let estimated = estimate.unwrap();
        // At 3% we expect the broad minor resonance, but shoulders can also
        // produce local maxima. At 8% require exactly the 13 main lines.
        let hits = peaks(&s, 0.03);
        let strong = peaks(&s, 0.08);
        let ratio = integrate(&s, 1.12, 1.226) / integrate(&s, 4.038, 4.144);
        let mut max_error = 0_f64;
        for &(ppm, amplitude, _) in &lines {
            let error = hits
                .iter()
                .map(|p| (p.ppm - ppm).abs() * MHZ)
                .fold(f64::INFINITY, f64::min);
            max_error = max_error.max(error);
            assert!(error < 0.1, "delay {delay}, {ppm} ppm, error {error} Hz");
            if amplitude > 0.15 {
                assert!(
                    strong.iter().any(|p| (p.ppm - ppm).abs() * MHZ < 0.1),
                    "delay {delay}, {ppm}"
                );
            }
        }
        eprintln!(
            "delay={delay} noise={noise} phase={estimated:?} ratio={ratio:.5} worst={max_error:.5} Hz peaks at 3%/8%={}/{}",
            hits.len(),
            strong.len()
        );
        assert!(hits.len() <= lines.len() + 5, "delay {delay}, {hits:?}");
        assert_eq!(strong.len(), 13, "delay {delay}, {strong:?}");
        assert!((ratio - 1.5).abs() < 0.04, "delay {delay}, {ratio}");
        assert!(
            (estimated[0] - phase[0]).abs() < 5.,
            "{phase:?} vs {estimated:?}"
        );
        assert!(
            (estimated[1] - phase[1]).abs() < 10.,
            "{phase:?} vs {estimated:?}"
        );
    }
}

#[test]
fn robust_baseline_suppresses_a_fast_decaying_receiver_artifact() {
    let raw = fid(
        &[(1.85, 1., 1.1), (6., 25., 2500.), (8.25, 0.5, 1.1)],
        0.,
        [0., 0.],
        0.01,
        125,
    );
    let mut rms = [0.; 2];
    for (i, baseline) in [false, true].into_iter().enumerate() {
        let s = process(
            &raw,
            &Options {
                baseline,
                ..Options::default()
            },
        )
        .unwrap();
        // Measure the same empty central 2 ppm band before and after correction.
        let middle = &s.data[5 * s.data.len() / 12..7 * s.data.len() / 12];
        rms[i] = (middle.iter().map(|z| z.re.powi(2)).sum::<f64>() / middle.len() as f64).sqrt();
        let ratio = integrate(&s, 1.80, 1.90) / integrate(&s, 8.20, 8.30);
        eprintln!(
            "baseline={baseline} central RMS={:.2} ratio={ratio:.5}",
            rms[i]
        );
        if baseline {
            assert!((ratio - 2.).abs() < 0.06, "{ratio}");
        }
    }
    assert!(rms[1] < 0.1 * rms[0], "{rms:?}");
}

#[test]
fn scaled_blank_reveals_a_weak_neighbor_with_independent_receiver_noise() {
    let sample = fid(
        &[
            (2.782, 1., 1.),
            (4.715, 0.09, 1.2),
            (4.72, 4., 2.),
            (8.123, 0.85, 1.3),
        ],
        21.75,
        [62., -48.],
        0.015,
        121,
    );
    let blank = fid(&[(4.72, 8., 2.)], 21.75, [62., -48.], 0.015, 341);
    let corrected = subtract_background(&sample, &blank, 0.5).unwrap();
    for (raw, expected) in [(&sample, 4.72), (&corrected, 4.715)] {
        let s = process(raw, &Options::default()).unwrap();
        let mut hits = peaks(&s, 0.04);
        hits.sort_by(|a, b| a.ppm.total_cmp(&b.ppm));
        assert_eq!(hits.len(), 3, "{hits:?}");
        for (hit, ppm) in hits.iter().zip([2.782, expected, 8.123]) {
            assert!((hit.ppm - ppm).abs() * MHZ < 0.1, "{hit:?}");
        }
        if expected == 4.715 {
            let area = integrate(&s, 4.68, 4.75) / integrate(&s, 2.747, 2.817);
            eprintln!(
                "blank-corrected line at {:.6} ppm, relative area={area:.5}",
                hits[1].ppm
            );
            assert!((area - 0.09).abs() < 0.01, "{area}");
        }
    }
}

#[test]
fn padded_ser_resolves_shared_coordinates_and_opposite_signs() {
    const NX: usize = 480;
    const NY: usize = 96;
    const DELAY: f64 = 8.25;
    let lines = [
        (1.21, 18.7, 1.),
        (1.21, 23.4, -0.75),
        (1.305, 23.4, -0.66),
        (2.86, 42.5, -0.37),
        (3.716, 69.2, 0.8),
        (3.729, 75.3, -0.67),
        (3.865, 75.3, -0.52),
        (5.323, 104.6, 0.48),
        (7.228, 128.2, 0.74),
        (7.351, 128.2, 0.42),
        (8.014, 147.5, 0.28),
    ];
    // Bruker FnMODE 5 uses States-TPPI, 6 uses echo/antiecho.
    for mode in [5, 6] {
        let indirect = format!(
            "##$TD= {}\n##$NUC1= <13C>\n##$BF1= 125\n##$O1= 10000\n##$SW_h= 20000\n##$FnMODE= {mode}",
            2 * NY
        );
        let mut receiver = Receiver {
            seed: 724,
            noise: 0.035,
            bytes: Vec::new(),
        };
        for j in 0..NY {
            let t1 = j as f64 / 20000.;
            for channel in 0..2 {
                for i in 0..NX {
                    let t2 = (i as f64 - DELAY) / SW;
                    let mut z = C::default();
                    for &(x, y, amp) in &lines {
                        let f1 = TAU * (y - 80.) * 125. * t1;
                        let f2 = TAU * (x - CARRIER) * MHZ * t2;
                        let pair = if mode == 5 {
                            let phase = f1 + PI * j as f64;
                            C::from([phase.cos(), phase.sin()][channel])
                        } else {
                            C::from_polar(1., [-f1, f1][channel])
                        };
                        z += pair * C::from_polar(amp * (-PI * (5. * t2 + 55. * t1)).exp(), f2);
                    }
                    receiver.record(z);
                }
                // Nonzero padding makes an incorrect 1024-byte row stride visible.
                receiver
                    .bytes
                    .resize(receiver.bytes.len().next_multiple_of(1024), 0x55);
            }
        }
        let raw = read(&[
            ("acqus", acqus(NX, DELAY).as_bytes()),
            ("acqu2s", indirect.as_bytes()),
            ("ser", &receiver.bytes),
        ])
        .unwrap();
        for signed_2d in [false, true] {
            let s = process(
                &raw,
                &Options {
                    signed_2d,
                    ..Options::default()
                },
            )
            .unwrap();
            let hits = peaks_2d(&s, 0.19);
            assert_eq!(hits.len(), lines.len(), "{mode} {signed_2d} {hits:?}");
            let (mut dx, mut dy, mut dh) = (0_f64, 0_f64, 0_f64);
            for &(x, y, amp) in &lines {
                let Some(hit) = hits
                    .iter()
                    .find(|p| (p.x_ppm - x).abs() < 0.002 && (p.y_ppm - y).abs() < 0.15)
                else {
                    panic!("mode={mode} signed={signed_2d} missing ({x}, {y}) {hits:?}");
                };
                dx = dx.max((hit.x_ppm - x).abs());
                dy = dy.max((hit.y_ppm - y).abs());
                let expected = if signed_2d { amp } else { amp.abs() };
                let actual = hit.height / hits[0].height.abs();
                dh = dh.max((actual - expected).abs());
                assert!(
                    (actual - expected).abs() < 0.12,
                    "({x}, {y}) {expected} vs {actual}"
                );
            }
            eprintln!(
                "FnMODE={mode} signed={signed_2d} worst errors {dx:.6} ppm 1H, {dy:.6} ppm 13C, {dh:.5} relative height"
            );
        }
    }
}

#[test]
fn dept_keeps_negative_methylenes_and_flags_absolute_polarity() {
    let lines = [
        (0.9, 1., 1.1),
        (2.25, -0.75, 1.4),
        (4.1, 0.66, 1.3),
        (5.5, -1.2, 1.5),
        (9.34, 0.45, 1.8),
    ];
    let mut raw = fid(&lines, 17.375, [69., -115.], 0.008, 159);
    raw.experiment = "dept135".into();
    raw.axes[0].nucleus = "13C".into();
    let (s, phase) = process_with_phase(&raw, &Options::default()).unwrap();
    let [p0, p1] = phase.unwrap();
    assert!((p0 - 69.).abs() < 1. && (p1 + 115.).abs() < 2., "{phase:?}");
    let hits = renmr::process::signed_peaks(&s, 0.1);
    assert_eq!(hits.len(), 5, "{hits:?}");
    for (ppm, a, _) in lines {
        assert!(
            hits.iter()
                .any(|p| (p.ppm - ppm).abs() * MHZ < 0.1 && p.height * a > 0.)
        );
    }
    let q = renmr::process::quality(&s).unwrap();
    assert!(q.issues.iter().any(|s| s.contains("polarity")));
    assert!(!q.issues.iter().any(|s| s.contains("Negative signal")));
}

#[test]
fn a_single_truncated_line_cannot_identify_a_phase_ramp() {
    let raw = fid(&[(7.344, 1., 0.15)], 0., [-32., 140.], 0.001, 66);
    let (s, phase) = process_with_phase(&raw, &Options::default()).unwrap();
    assert_eq!(phase.unwrap()[1], 0.);
    let q = renmr::process::quality(&s).unwrap();
    assert!(q.issues.iter().any(|s| s.contains("constant")), "{q:?}");
    assert!(q.issues.iter().any(|s| s.contains("FID tail")));
}

#[test]
fn no_phase_fit_for_noise_and_separate_drift_and_sign_checks() {
    let raw = fid(&[], 0., [0.; 2], 0.1, 894);
    let (s, p) = process_with_phase(&raw, &Options::default()).unwrap();
    assert!(p.is_none());
    let q = renmr::process::quality(&s).unwrap();
    assert!(q.snr < 10. && q.issues.iter().any(|m| m.contains("Low peak")));
    let mut s = process(
        &fid(
            &[(2., 1., 1.2), (5., 1., 1.2), (8., 1., 1.4)],
            0.,
            [0., 0.],
            0.005,
            932,
        ),
        &Options::default(),
    )
    .unwrap();
    assert!(renmr::process::quality(&s).unwrap().issues.is_empty());
    let amplitude = s.data.iter().map(|z| z.re).fold(0., f64::max);
    for z in &mut s.data {
        z.re = 0.05 * amplitude - z.re;
    }
    let q = renmr::process::quality(&s).unwrap();
    assert!(q.issues.iter().any(|m| m.contains("Negative signal")));
    assert!(q.issues.iter().any(|m| m.contains("Baseline")));
}

#[test]
fn changing_line_broadening_keeps_automatic_phase_fixed() {
    let raw = renmr::open(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/bmse000944/nmr/set01/1H/fid"),
    )
    .unwrap();
    let (s, p) = process_with_phase(&raw, &Options::default()).unwrap();
    for lb in [0., 1., 2.5] {
        let (edited, ph) = process_with_phase(
            &raw,
            &Options {
                lb_hz: Some(lb),
                ..Options::default()
            },
        )
        .unwrap();
        assert_eq!(p, ph);
        assert_ne!(s.data, edited.data);
    }
}

#[test]
fn dept_screening_allows_an_absent_quaternary_carbon() {
    let mut raw = fid(&[(2., 1., 1.4)], 0., [0., 0.], 0.001, 159);
    raw.axes[0].nucleus = "13C".into();
    raw.axes[0].center_ppm = 23.;
    raw.experiment = "dept135".into();
    let s = process(&raw, &Options::default()).unwrap();
    let candidate = renmr::case::check("CC(=O)O", &[&s]).unwrap();
    assert!(candidate.evidence[0].missing.is_empty());
    assert!(
        candidate
            .warnings
            .iter()
            .any(|w| w.contains("Edited carbon"))
    );
}
