//! Every component is an independent complex exponential with known frequency.
use renmr::{
    Axis, C, Dataset,
    process::{
        Options, Peak, RingingStatus, auto_peaks, check_ringing, process, review_ringing,
        signed_peaks,
    },
};
use std::f64::consts::{PI, TAU};

const SW: f64 = 26000.;
const DELAY: f64 = 19.625;
const N: usize = 4096;
const RETAINED: f64 = (N - 20) as f64;

// FFT sweep fraction, integrated amplitude and FWHM in hertz.
fn acquisition(
    nucleus: &str,
    lines: &[(f64, f64, f64)],
    points: usize,
    signed: bool,
    noise: f64,
) -> Dataset {
    let mut data = vec![C::new(4., -7.); points];
    let mut state = 671355_u32;
    let mut noise_sample = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        noise * ((state as f64 + 0.5) / 4294967296. - 0.5)
    };
    for (k, z) in data.iter_mut().enumerate().skip(DELAY.round() as usize) {
        let t = k as f64 - DELAY;
        *z = C::new(noise_sample(), noise_sample());
        for &(x, h, w) in lines {
            *z += C::from_polar(h * (-PI * w * t / SW).exp(), TAU * x * t);
        }
    }
    Dataset {
        axes: vec![Axis {
            nucleus: nucleus.into(),
            width_hz: SW,
            frequency_mhz: 125.,
            delay: DELAY,
            points,
            ..Default::default()
        }],
        data,
        mixed_sign: Some(signed),
        ..Default::default()
    }
}

fn display(raw: &Dataset, zero_fill: usize) -> Dataset {
    process(
        raw,
        &Options {
            zero_fill,
            auto_phase: false,
            ..Default::default()
        },
    )
    .unwrap()
}

fn position(p: &Peak, s: &Dataset) -> f64 {
    let a = &s.axes[0];
    (a.center_ppm - p.ppm) * a.frequency_mhz / a.width_hz
}

#[test]
fn short_signed_and_unsigned_traces_reject_sidelobes_only() {
    for signed in [false, true] {
        let sign = if signed { -1. } else { 1. };
        let lines = [
            (-0.3316, 1., 0.77),
            (-0.2085, 0.43 * sign, 0.4),
            (-0.0557, 0.51, 1.),
            (0.1054, 0.88, 1.1),
            (0.2171, 0.35 * sign, 0.43),
            (0.3178, 0.71, 0.66),
        ];
        let raw = acquisition("13C", &lines, N, signed, 0.005);
        for zero_fill in [2, 4, 8] {
            let s = display(&raw, zero_fill);
            let mut picks = auto_peaks(&s);
            let ordered = check_ringing(&raw, &s, &picks);
            // Neither index field should rely on a height-ordered input.
            picks.reverse();
            let before = s.data.clone();
            let (status, flagged) = review_ringing(&raw, &s, &picks);
            assert_eq!(status == RingingStatus::Localized, !flagged.is_empty());
            assert_eq!(before, s.data);
            assert_eq!(ordered.len(), flagged.len());
            for (forward, reverse) in ordered.iter().zip(flagged.iter().rev()) {
                assert_eq!(forward.peak_idx + reverse.peak_idx, picks.len() - 1);
                assert_eq!(forward.parent_idx + reverse.parent_idx, picks.len() - 1);
            }
            assert!(
                flagged
                    .windows(2)
                    .all(|pair| pair[0].peak_idx < pair[1].peak_idx)
            );
            let real = |p: &Peak| {
                lines.iter().any(|&(x, h, _)| {
                    p.height * h > 0. && (position(p, &s) - x).abs() * RETAINED < 0.3
                })
            };
            assert_eq!(picks.iter().filter(|p| real(p)).count(), 6);
            for r in &flagged {
                assert!(!real(&picks[r.peak_idx]));
                assert!(real(&picks[r.parent_idx]));
                assert!(
                    (picks[r.peak_idx].ppm - picks[r.parent_idx].ppm).abs()
                        * s.axes[0].frequency_mhz
                        >= r.spacing_hz
                );
                assert!((r.spacing_hz - SW / RETAINED).abs() < 1e-10);
                assert!((0.0..1.).contains(&r.residual_fraction));
            }
            let extra = picks.len() - 6;
            assert!(zero_fill == 2 || extra > 40);
            assert!(
                flagged.len() * 10 >= extra * 9,
                "{signed} {zero_fill}: {} of {extra}",
                flagged.len()
            );
        }
    }
}

#[test]
fn weak_coincident_opposite_and_close_real_lines_survive() {
    for nucleus in ["19F", "31P"] {
        let x = -0.09113;
        let lines = [
            (x, 1., 0.65),
            (x + 1.23 / RETAINED, 0.035, 0.62),
            (x - 3.74 / RETAINED, -0.025, 0.8),
            (x + 7.25 / RETAINED, 0.009, 0.65),
            (x - 12.4 / RETAINED, 0.024, 0.65),
        ];
        let raw = acquisition(nucleus, &lines, N, true, 0.009);
        let s = display(&raw, 8);
        let picks = auto_peaks(&s);
        let results = check_ringing(&raw, &s, &picks);
        for &(f, h, _) in &lines {
            let i = picks
                .iter()
                .position(|p| p.height * h > 0. && (position(p, &s) - f).abs() * RETAINED < 0.26)
                .expect("control line was not picked");
            assert!(
                !results.iter().any(|r| r.peak_idx == i),
                "{nucleus} {f} {}",
                picks[i].ppm
            );
        }
        assert!(
            results.len() > 15,
            "{nucleus}: {} flags in {} peaks",
            results.len(),
            picks.len()
        );
    }
}

#[test]
fn equal_spacing_alone_is_not_evidence() {
    let lines: Vec<_> = [0.2, 0.7, 1., 0.7, 0.2]
        .into_iter()
        .enumerate()
        .map(|(i, h)| (0.17 + i as f64 / RETAINED, h, 0.6))
        .collect();
    let raw = acquisition("31P", &lines, N, false, 0.01);
    let s = display(&raw, 8);
    let peaks = auto_peaks(&s);
    let flags = check_ringing(&raw, &s, &peaks);
    for &(x, _, _) in &lines {
        let i = peaks
            .iter()
            .position(|p| (position(p, &s) - x).abs() * RETAINED < 0.35)
            .unwrap();
        assert!(!flags.iter().any(|r| r.peak_idx == i));
    }
}

#[test]
fn decayed_or_unrelated_data_have_no_evidence() {
    let lines = [(-0.115, 1., 4.), (0.22, 0.025, 3.1), (0.221, 0.06, 3.1)];
    let raw = acquisition("19F", &lines, 32768, true, 0.015);
    let s = display(&raw, 4);
    let p = signed_peaks(&s, 0.01);
    assert!(p.len() >= 3);
    assert_eq!(review_ringing(&raw, &s, &p).0, RingingStatus::NoTail);
    assert!(check_ringing(&raw, &s, &p).is_empty());
    assert_eq!(review_ringing(&s, &s, &p).0, RingingStatus::Unavailable);
    let wrong = acquisition("13C", &lines, N, false, 0.);
    assert_eq!(review_ringing(&wrong, &s, &p).0, RingingStatus::Unavailable);
}

#[test]
fn require_parent_support_in_the_raw_tail() {
    let raw = acquisition("31P", &[(0.1763, 1., 0.9)], N, true, 0.01);
    let unrelated = acquisition("31P", &[(-0.316, 1., 0.9)], N, true, 0.01);
    let s = display(&raw, 4);
    let peaks = auto_peaks(&s);
    assert!(check_ringing(&raw, &s, &peaks).len() > 20);
    assert_eq!(
        review_ringing(&unrelated, &s, &peaks).0,
        RingingStatus::Inconclusive
    );
    assert_eq!(review_ringing(&raw, &s, &[]).0, RingingStatus::Inconclusive);
    let noise = acquisition("31P", &[], N, true, 1.);
    let quiet = display(&noise, 4);
    let candidates = signed_peaks(&quiet, 0.5);
    assert!(candidates.len() > 20);
    assert_eq!(
        review_ringing(&noise, &quiet, &candidates).0,
        RingingStatus::NoTail
    );
}

#[test]
fn retain_a_negative_dept_coincidence_in_the_first_interval() {
    // The isolated weak apex would exceed six noise SDs, but it coincides
    // with the first negative lobe and passes a single-pole residual check.
    let axis = Axis {
        nucleus: "13C".into(),
        frequency_mhz: 125.,
        points: 3072,
        width_hz: 28877.34977377113,
        delay: 11.216515585663728,
        ..Default::default()
    };
    let n = 3061.;
    let x = 0.1705505571444519;
    let weak = x + 0.5840679671498947 / n;
    let mut rng = 3576694855_u32;
    let mut uniform = || {
        rng = rng.wrapping_mul(1664525).wrapping_add(1013904223);
        (rng as f64 + 0.5) / 4294967296.
    };
    let mut data = vec![C::ZERO; axis.points];
    let options = Options {
        auto_phase: false,
        phase0: 12.242647630628198,
        phase1: -35.481236460618675,
        ..Default::default()
    };
    for (i, z) in data.iter_mut().enumerate().skip(11) {
        let t = i as f64 - axis.delay;
        for (f, h, width) in [
            (x, 1., 0.3815966930473223),
            (weak, -0.004577590082277806, 0.7657184696523472),
        ] {
            *z += C::from_polar(
                h * (-PI * width * t / axis.width_hz).exp(),
                TAU * f * t - (options.phase0 + options.phase1 * f).to_radians(),
            );
        }
        *z += C::from_polar(
            0.03397219783329584 * (-2. * uniform().ln()).sqrt(),
            TAU * uniform(),
        );
    }
    let raw = Dataset {
        data,
        axes: vec![axis],
        experiment: "dept135".into(),
        ..Default::default()
    };
    for z in [4, 8] {
        let s = process(
            &raw,
            &Options {
                zero_fill: z,
                ..options.clone()
            },
        )
        .unwrap();
        let peaks = auto_peaks(&s);
        let a = &s.axes[0];
        let idx = peaks
            .iter()
            .position(|p| {
                p.height < 0.
                    && ((a.center_ppm - p.ppm) * a.frequency_mhz / a.width_hz - weak).abs() * n
                        < 0.28
            })
            .unwrap();
        let flags = check_ringing(&raw, &s, &peaks);
        assert!(!flags.iter().any(|r| r.peak_idx == idx));
        assert!(flags.len() > 20);
    }
}

#[test]
fn coherent_wings_do_not_assign_or_remove_individual_picks() {
    for sign in [1., -1.] {
        let lines: Vec<_> = [0.02, 0.1, 0.5, 1., 0.5, 0.1, 0.02]
            .into_iter()
            .enumerate()
            .map(|(k, h)| (0.071 + (k as f64 - 3.) / RETAINED, sign * h, 0.7))
            .collect();
        let raw = acquisition("13C", &lines, N, sign < 0., 0.005);
        for zero_fill in [2, 4, 8] {
            let s = display(&raw, zero_fill);
            let mut picks = auto_peaks(&s);
            let strongest = picks[0].ppm;
            if zero_fill == 2 {
                // Smoothing can leave no other candidates.
                picks.truncate(1);
            } else {
                picks.reverse();
            }
            let (status, flags) = review_ringing(&raw, &s, &picks);
            let RingingStatus::CoherentWings {
                center_ppm,
                spacing_hz,
                supporting_windows,
            } = status
            else {
                panic!("Expected coherent wings at {zero_fill}×, got {status:?}");
            };
            assert_eq!(center_ppm, strongest);
            assert_eq!(spacing_hz, SW / RETAINED);
            assert!(supporting_windows.iter().all(|&n| n >= 3));
            assert!(flags.is_empty());
            assert!(check_ringing(&raw, &s, &picks).is_empty());
        }
    }
}

#[test]
fn incompatible_or_insufficient_data_are_unavailable() {
    let raw = acquisition("13C", &[(0.1, 1., 0.7)], N, false, 0.);
    let mut s = display(&raw, 2);
    let picks = auto_peaks(&s);
    for v in &mut s.data {
        v.im = 0.;
    }
    assert_eq!(
        review_ringing(&raw, &s, &picks).0,
        RingingStatus::Unavailable
    );
    let s = display(&raw, 1);
    assert_eq!(
        review_ringing(&raw, &s, &auto_peaks(&s)).0,
        RingingStatus::Unavailable
    );
    let short = acquisition("13C", &[(0.1, 1., 0.7)], 512, false, 0.);
    let s = display(&short, 2);
    assert_eq!(
        review_ringing(&short, &s, &auto_peaks(&s)).0,
        RingingStatus::Unavailable
    );
}
