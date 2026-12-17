//! Independent decays with known phase at the transmitter and over the sweep.
use renmr::{
    Axis, C, Dataset,
    process::{Options, process_with_phase},
};
use std::f64::consts::{PI, TAU};

// Frequency fraction in FFT order, signed height and intrinsic width in Hz.
fn fid(lines: &[(f64, f64, f64)], [a, b]: [f64; 2], carbon: bool) -> Dataset {
    let sw = if carbon { 26000. } else { 6100. };
    let points = if carbon { 4096 } else { 16384 };
    let delay = 19.625_f64;
    let mut data = vec![C::new(5., -15.); points];
    for (k, z) in data.iter_mut().enumerate().skip(delay.round() as usize) {
        let t = k as f64 - delay;
        *z = lines
            .iter()
            .map(|&(x, h, w)| {
                let decay = PI * w / sw;
                C::from_polar(
                    h * decay * (-decay * t).exp(),
                    TAU * x * t - (a + b * x).to_radians(),
                )
            })
            .sum();
    }
    Dataset {
        data,
        axes: vec![Axis {
            points,
            width_hz: sw,
            delay,
            nucleus: if carbon { "13C" } else { "1H" }.into(),
            frequency_mhz: if carbon { 125. } else { 500. },
            ..Default::default()
        }],
        ..Default::default()
    }
}

#[test]
fn selective_proton_phase_keeps_the_inverted_response_at_irradiation() {
    let mut lines = vec![
        (-0.395, 1., 0.12),
        (-0.295, 0.9, 0.12),
        (-0.185, 0.7, 0.12),
        (-0.170, 1.2, 0.12),
        (-0.236, 0.85, 0.12),
        (-0.334, 0.65, 0.12),
    ];
    let rf = -0.15;
    lines.push((rf, -3., 1.1));
    let mut raw = fid(&lines, [-147., -25.], false);
    let offset = -rf * raw.axes[0].width_hz;
    raw.proton_irradiation = Some(renmr::ProtonIrradiation::OffsetHz(offset));
    let (out, phase) = process_with_phase(&raw, &Options::default()).unwrap();
    let [a, b] = phase.unwrap();
    assert!(
        out.warnings
            .iter()
            .any(|w| w.contains("away from irradiation"))
    );
    for &(x, h, _) in &lines {
        let i = ((0.5 + x) * out.data.len() as f64).round() as usize;
        if x == rf {
            assert!(out.data[i].re < -2.);
        } else {
            assert!((a + 147. + x * (b + 25.)).abs() < 2., "{phase:?}");
            assert!(out.data[i].re > h * 0.2);
        }
    }
    assert_eq!(out.proton_irradiation, raw.proton_irradiation);
    let signed = Options {
        mixed_sign: Some(true),
        ..Default::default()
    };
    let (edited, p) = process_with_phase(&raw, &signed).unwrap();
    raw.proton_irradiation = None;
    let (control, q) = process_with_phase(&raw, &signed).unwrap();
    assert_eq!(p, q);
    assert_eq!(edited.data, control.data);
}

#[test]
fn short_carbon_acquisition_resolves_off_grid_phase_and_dept_signs() {
    let mut lines = [
        (-0.3316, 1., 0.77),
        (-0.2085, 0.83, 0.4),
        (-0.0557, 0.5, 1.),
        (0.1054, 0.76, 1.1),
        (0.2171, 0.7, 0.43),
        (0.3178, 0.9, 0.66),
    ];
    for (signed, a, b) in [(false, 124., -177.), (true, 54., 136.), (true, 54., -12.)] {
        if signed {
            lines[1].1 = -0.83;
            lines[4].1 = -0.7;
        }
        let mut raw = fid(&lines, [a, b], true);
        if signed {
            raw.experiment = "dept135".into();
        }
        for zero_fill in [1, 2, 4, 8] {
            let (s, estimate) = process_with_phase(
                &raw,
                &Options {
                    zero_fill,
                    ..Default::default()
                },
            )
            .unwrap();
            let [u, v] = estimate.unwrap();
            assert!(
                (u - a).abs() < 1. && (v - b).abs() < 2.,
                "{estimate:?}, {a} {b}, {zero_fill}"
            );
            for (x, h, _) in lines {
                let i = ((0.5 + x) * s.data.len() as f64).round() as usize;
                assert!(h * s.data[i].re > 0.);
            }
        }
    }
}

#[test]
fn ambiguous_relative_dept_signs_do_not_get_a_ramp() {
    // Two slopes differing by 180 degrees between the peaks would both
    // fit exactly and would imply opposite assignments of their signs.
    let mut raw = fid(&[(-0.38, 1., 0.8), (0.38, -0.75, 1.2)], [43., 125.], true);
    raw.experiment = "dept135".into();
    let (_, estimate) = process_with_phase(&raw, &Options::default()).unwrap();
    assert_eq!(estimate, None);
}

#[test]
fn broad_lines_with_transient_and_crowded_multiplets_preserve_the_pivot() {
    for broad in [true, false] {
        let (a, b) = (129., -174.);
        let mut lines = vec![];
        for (i, x) in [-0.36, -0.22, -0.08, 0.061, 0.21, 0.37]
            .into_iter()
            .enumerate()
        {
            if broad {
                lines.push((x, 0.3 + i as f64 * 0.1, 23. + 5. * i as f64));
            } else {
                for (j, d) in [-3.3, -2.2, -0.85, -0.21, 0.45, 1.01, 2.17]
                    .into_iter()
                    .enumerate()
                {
                    let height = ((i + 2 * j) % 7 + 1) as f64 * 0.1;
                    lines.push((x + d / 6100., height, 1. + 0.1 * j as f64));
                }
            }
        }
        let mut raw = fid(&lines, [a, b], false);
        if broad {
            for (i, z) in raw.data[20..].iter_mut().enumerate() {
                let t = i as f64;
                *z += C::from_polar(0.024 * (-t / 4.).exp(), 0.55 * t);
            }
        }
        let (_, estimate) = process_with_phase(&raw, &Options::default()).unwrap();
        let [u, v] = estimate.unwrap();
        for pivot in [-0.35, 0., 0.36] {
            assert!(
                (u - a + (v - b) * pivot).abs() < 1.5,
                "{estimate:?}, broad={broad}"
            );
        }
    }
}

#[test]
fn a_dominant_singlet_does_not_set_the_ramp_for_weak_distant_peaks() {
    let mut lines = vec![(-0.18, 25., 1.2), (0.38, 0.4, 1.3)];
    for (i, x) in [
        -0.38, -0.29, -0.288, -0.282, -0.276, -0.26, -0.236, 0.04, 0.14,
    ]
    .into_iter()
    .enumerate()
    {
        let height = if i == 0 || i >= 7 { 0.1 } else { 1. };
        for gap in [-3., -1., 0., 1., 3.] {
            lines.push((x + gap / 6100., height, 2. + 0.25 * (i % 4) as f64));
        }
    }
    for slope in [-130., 130.] {
        let mut raw = fid(&lines, [135., slope], false);
        let mut seed = 13_u32;
        let mut noise = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (seed as f64 / 4294967296. - 0.5) * 0.0001
        };
        // A one-sided exponential spread of frequencies skews every line,
        // biasing individual pole fits while preserving the imposed phase.
        let axis = &raw.axes[0];
        for (j, z) in raw
            .data
            .iter_mut()
            .enumerate()
            .skip(axis.delay.round() as usize)
        {
            let t = (j as f64 - axis.delay) / axis.width_hz;
            *z /= C::new(1., TAU * 5. * t);
            *z += C::new(noise(), noise());
        }
        let (_, estimate) = process_with_phase(&raw, &Options::default()).unwrap();
        let [a, b] = estimate.unwrap();
        for x in [-0.38, -0.18, 0.38] {
            let error = a - 135. + (b - slope) * x;
            assert!(error.abs() < 7., "{estimate:?}, slope {slope}, x {x}");
        }
    }
}
