//! cargo run --locked --release -p renmr --example correction_quality
//! Fixed synthetic controls and a comparison with the deposited BMSE000944 1r.
use renmr::{
    Axis, C, Dataset, Result, open,
    process::{Options, peaks, process, process_with_phase},
};
use std::{
    f64::consts::{PI, TAU},
    path::Path,
};

const SW: f64 = 6000.;
const N: usize = 16384;

// Frequency in FFT order relative to the carrier, peak height and FWHM in Hz.
type Line = (f64, f64, f64);
fn fid(lines: &[Line], [p0, p1]: [f64; 2]) -> Dataset {
    let mut data = vec![C::default(); N];
    for &(hz, height, width) in lines {
        let decay = PI * width / SW;
        let step = C::from_polar((-decay).exp(), TAU * hz / SW);
        let mut z = C::from_polar(height * decay, -(p0 + p1 * hz / SW).to_radians());
        for sample in &mut data {
            *sample += z;
            z *= step;
        }
    }
    Dataset {
        axes: vec![Axis {
            points: N,
            width_hz: SW,
            nucleus: "1H".into(),
            center_ppm: 5.,
            frequency_mhz: 500.,
            ..Default::default()
        }],
        data,
        ..Default::default()
    }
}

// Average relative L2 and absolute fractional integral errors across windows.
// Every analyte group has equal weight. Solvent is outside the scoring windows.
fn errors(actual: &Dataset, target: &Dataset, gain: f64, windows: &[(f64, f64)]) -> (f64, f64) {
    let mut shape = 0.;
    let mut area = 0.;
    for &(center, radius) in windows {
        let mut power = 0.;
        let mut residual = 0.;
        let mut integral = 0.;
        let mut difference = 0.;
        for (i, (a, b)) in actual.data.iter().zip(&target.data).enumerate() {
            let hz = (i as f64 / target.data.len() as f64 - 0.5) * target.axes[0].width_hz;
            if (hz - center).abs() <= radius {
                let error = a.re * gain - b.re;
                residual += error * error;
                power += b.re * b.re;
                difference += error;
                integral += b.re;
            }
        }
        shape += (residual / power).sqrt();
        area += (difference / integral).abs();
    }
    let percent = 100. / windows.len() as f64;
    (shape * percent, area * percent)
}

fn main() -> Result<()> {
    let options = Options {
        auto_reference: false,
        lb_hz: Some(0.),
        ..Default::default()
    };
    let multiplets = [
        (-2179.63, 0.35, 1.1),
        (-2172.42, 0.7, 1.1),
        (-2165.21, 0.35, 1.1),
        (-642.25, 0.45, 1.7),
        (-641.04, 0.38, 1.2),
        (-635.1, 0.45, 1.7),
        (-633.89, 0.38, 1.2),
        (863.31, 1., 0.95),
        (1961.64, 0.22, 2.6),
    ];
    let narrow = [(-2172., 20.), (-638., 20.), (863., 12.), (1962., 20.)];
    let broad = [
        (-1720.26, 0.35, 14.),
        (-638.51, 0.52, 36.),
        (863.31, 1., 1.4),
        (1811.73, 0.28, 65.),
    ];
    let wide = [(-1720., 50.), (-638., 110.), (863., 12.), (1812., 195.)];
    let mut solvent = multiplets.to_vec();
    solvent.push((121.37, 120., 1.3));

    println!("Synthetic errors averaged over four phase ramps and noise seeds");
    println!(
        "case                phase RMS (deg)   shape %   area %   empty RMS before/after (x1000)"
    );
    for (case, lines, windows, transient, auto_phase) in [
        ("multiplets", &multiplets[..], &narrow, false, true),
        ("solvent", &solvent[..], &narrow, false, true),
        ("receiver transient", &multiplets, &narrow, true, true),
        ("broad", &broad, &wide, true, true),
        ("broad, known phase", &broad, &wide, true, false),
    ] {
        // Clean, absorptive reference with identical truncation and FFT sampling.
        let target = process(
            &fid(lines, [0., 0.]),
            &Options {
                auto_phase: false,
                baseline: false,
                ..options.clone()
            },
        )?;
        let mut phase = 0.;
        let mut shape = 0.;
        let mut area = 0.;
        let mut squared_error = [0.; 2];
        let mut empty = 0;
        let ramps = [[0., 0.], [127., -141.], [-76., 222.], [164., 79.]];
        for (run, [p0, p1]) in ramps.into_iter().enumerate() {
            let mut raw = fid(lines, [p0, p1]);
            let mut seed = 4919 + run as u32;
            let mut uniform = || {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                (seed as f64 + 0.5) / 4294967296.
            };
            for (i, z) in raw.data.iter_mut().enumerate() {
                // A fast decaying quadrature transient and delayed receiver ringing.
                if transient {
                    let t = i as f64;
                    *z += C::from_polar(0.025 * (-t / 3.).exp(), 0.6 * t - p0.to_radians());
                    if i == 5 {
                        *z += C::new(0.006, -0.004);
                    }
                }
                *z += C::from_polar(0.000012 * (-2. * uniform().ln()).sqrt(), TAU * uniform());
            }
            let settings = Options {
                auto_phase,
                phase0: if auto_phase { 0. } else { p0 },
                phase1: if auto_phase { 0. } else { p1 },
                ..options.clone()
            };
            let (corrected, estimate) = process_with_phase(&raw, &settings)?;
            let [a, b] = if auto_phase {
                estimate.unwrap()
            } else {
                [p0, p1]
            };
            for &(hz, _) in windows {
                let delta = a - p0 + (b - p1) * hz / SW;
                phase += ((delta + 180.).rem_euclid(360.) - 180.).powi(2) / windows.len() as f64;
            }
            let (s, m) = errors(&corrected, &target, 1., windows);
            shape += s;
            area += m;
            let before = process(
                &raw,
                &Options {
                    auto_phase: false,
                    phase0: a,
                    phase1: b,
                    baseline: false,
                    ..options.clone()
                },
            )?;
            for (i, target_bin) in target.data.iter().enumerate() {
                let hz = (i as f64 / target.data.len() as f64 - 0.5) * SW;
                if lines
                    .iter()
                    .all(|&(f, _, w)| (hz - f).abs() > (6. * w).max(60.))
                {
                    squared_error[0] += (before.data[i].re - target_bin.re).powi(2);
                    squared_error[1] += (corrected.data[i].re - target_bin.re).powi(2);
                    empty += 1;
                }
            }
        }
        let n = ramps.len() as f64;
        let [pre, post] = squared_error.map(|v| 1000. * (v / empty as f64).sqrt());
        println!(
            "{case:<20} {:>14.2} {:>10.2} {:>8.2} {:>14.2} / {post:.2}",
            (phase / n).sqrt(),
            shape / n,
            area / n,
            pre
        );
    }

    // procs specifies no apodization, FCOR=0.5 and SI=32768. Compare common
    // FFT bins, since the deposited ppm axis includes a reference adjustment.
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/bmse000944/nmr/set01/1H");
    let raw = open(&root.join("fid"))?;
    let target = open(&root.join("pdata/1/1r"))?;
    let (actual, phase) = process_with_phase(&raw, &options)?;
    let axis = &target.axes[0];
    assert_eq!(actual.data.len(), target.data.len());
    assert!((axis.width_hz - raw.axes[0].width_hz).abs() < 1e-6);
    let windows =
        [1.290, 2.281, 3.457, 4.209].map(|ppm| ((axis.center_ppm - ppm) * axis.frequency_mhz, 22.));
    // One global scale for the 1r integer encoding, no per-peak adjustments.
    let gain = actual
        .data
        .iter()
        .zip(&target.data)
        .map(|(x, y)| x.re * y.re)
        .sum::<f64>()
        / actual.data.iter().map(|x| x.re * x.re).sum::<f64>();
    let (shape, area) = errors(&actual, &target, gain, &windows);
    let shift = axis.center_ppm - actual.axes[0].center_ppm;
    let major = peaks(&actual, 0.1);
    let reference = peaks(&target, 0.1);
    let offsets = [0, 1, 2].map(|i| major[i].index as isize - reference[i].index as isize);
    let [p0, p1] = phase.unwrap();
    println!(
        "BMSE000944 vs 1r, reference offset {shift:+.6} ppm, top 3 peak offsets {offsets:?} bins\n\
        phase [{p0:.2}, {p1:.2}] deg, shape {shape:.2}%, area {area:.2}%"
    );
    Ok(())
}
