//! Phase paired 2D acquisitions before the real-channel projection.
//! Doubled angles retain a common phase when edited peaks have opposite signs.
//! The overall polarity still needs a known correlation.
use super::{
    phase::{Line, signed_regression},
    signed_pair, window_2d,
};
use crate::{Axis, C, Mode};
use rustfft::FftPlanner;
use std::f64::consts::{PI, TAU};

#[derive(Default, Clone, Copy)]
struct Bin {
    power: f64,
    doubled: C,
}

// Fit local maxima of summed power. Taking the phase at the nearest bin
// alone produces substantial first-order error for short, off-grid F1 FIDs.
fn fit(profile: &[Bin]) -> Option<([f64; 2], Vec<Line>)> {
    let mut sample: Vec<_> = profile
        .iter()
        .step_by(profile.len().div_ceil(4096))
        .map(|p| p.power)
        .collect();
    let mid = sample.len() / 2;
    let floor = *sample.select_nth_unstable_by(mid, f64::total_cmp).1;
    let max = profile.iter().map(|p| p.power).fold(0., f64::max);
    let threshold = (16. * floor).max(0.0025 * max);
    let mut lines = Vec::new();
    for (j, w) in profile.windows(3).enumerate() {
        let p = w[1];
        if p.power <= threshold
            || p.power <= w[0].power
            || p.power < w[2].power
            || p.doubled.norm() < 0.6 * p.power
        {
            continue;
        }
        // Interpolate log power, then phase towards the peak. The forward
        // FFT of a causal line has decreasing phase across its center. With
        // no zero filling the step can exceed 90° before angle doubling.
        let l = (w[0].power / p.power).max(f64::EPSILON).ln();
        let r = (w[2].power / p.power).max(f64::EPSILON).ln();
        let delta = 0.5 * (l - r) / (l + r);
        let near = if delta < 0. { w[0] } else { w[2] };
        let mut step = (near.doubled * p.doubled.conj()).arg();
        if step * delta.signum() > PI / 2. {
            step -= TAU * delta.signum();
        }
        lines.push(Line {
            x: (j as f64 + 1. + delta) / profile.len() as f64 - 0.5,
            width: 0.,
            angle: -0.5 * (p.doubled.arg() + delta.abs() * step),
            weight: (p.power / max).sqrt(),
        });
    }
    lines.sort_unstable_by(|a, b| b.weight.total_cmp(&a.weight));
    lines.truncate(32);
    Some((signed_regression(&lines)?, lines))
}

/// Direct and indirect carrier phases and ramps in degrees, or no
/// correction when either axis lacks a coherent signal.
pub(super) fn estimate(
    data: &[C],
    width: usize,
    axis: &Axis,
    height: usize,
    planner: &mut FftPlanner<f64>,
) -> Option<[f64; 4]> {
    let mut direct = vec![Bin::default(); width];
    for pair in data.chunks_exact(2 * width).take(axis.points) {
        let (a, b) = pair.split_at(width);
        for ((p, &a), &b) in direct.iter_mut().zip(a).zip(b) {
            p.power += a.norm_sqr() + b.norm_sqr();
            // For one direct line z the pair is z(cos θ, sin θ) or
            // z(exp(iθ), exp(-iθ)). Cancel indirect evolution in both cases.
            p.doubled += if axis.mode == Mode::EchoAntiecho {
                2. * a * b
            } else {
                a * a + b * b
            };
        }
    }
    let ([p0, p1], lines) = fit(&direct)?;

    // Only transform columns at informative F2 positions. Use exactly
    // the same quadrature convention and window as the final projection.
    let mut indirect = vec![Bin::default(); height];
    let fft = planner.plan_fft_forward(height);
    let mut scratch = vec![C::default(); fft.get_inplace_scratch_len()];
    let mut col = vec![C::default(); height];
    for line in lines {
        let x = ((line.x + 0.5) * width as f64).round() as usize;
        let phase = C::from_polar(1., p0 + p1 * (x as f64 / width as f64 - 0.5));
        col.fill(C::default());
        for (j, z) in col.iter_mut().take(axis.points).enumerate() {
            let i = x + 2 * j * width;
            let mut w = window_2d(j, axis.points, true);
            if axis.mode == Mode::StatesTppi && j % 2 == 1 {
                w = -w;
            }
            *z = signed_pair(data[i] * phase, data[i + width] * phase, axis) * w;
        }
        fft.process_with_scratch(&mut col, &mut scratch);
        col.rotate_right(height / 2);
        for (p, &z) in indirect.iter_mut().zip(&col) {
            p.power += z.norm_sqr();
            p.doubled += z * z;
        }
    }
    let ([q0, q1], _) = fit(&indirect)?;
    Some([p0, p1, q0, q1].map(f64::to_degrees))
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{
        Dataset,
        process::{Options, peaks_2d, process_with_estimates},
    };
    use std::path::Path;

    #[test]
    fn signed_auto_recovers_off_grid_edited_crosspeaks() {
        let lines = [
            (0.251, -0.127, 1.),
            (-0.214, 0.177, -0.75),
            (-0.083, -0.32, 0.6),
            (0.012, 0.362, -0.55),
            (0.32, 0.017, 0.35),
        ];
        let expected = [70_f64, -127., -65., 146.];
        let [p0, p1, q0, q1] = expected;
        for mode in [Mode::States, Mode::StatesTppi, Mode::EchoAntiecho] {
            let x = Axis {
                points: 128,
                width_hz: 100.,
                frequency_mhz: 100.,
                delay: 0.375,
                ..Default::default()
            };
            let y = Axis {
                points: 64,
                mode,
                conjugate: mode != Mode::States,
                delay: 0.,
                ..x.clone()
            };
            let mut data = vec![C::default(); x.points * y.points * 2];
            for (fx, fy, amplitude) in lines {
                let rx = (p0 + p1 * fx).to_radians();
                let ry = (q0 + q1 * fy).to_radians();
                for j in 0..y.points {
                    let mut angle = TAU * fy * j as f64 - ry;
                    if y.conjugate {
                        angle = -angle;
                    }
                    if mode == Mode::StatesTppi {
                        angle += PI * j as f64;
                    }
                    let pair = if mode == Mode::EchoAntiecho {
                        [C::from_polar(1., angle), C::from_polar(1., -angle)]
                    } else {
                        [C::from(angle.cos()), C::from(angle.sin())]
                    };
                    for (channel, factor) in pair.into_iter().enumerate() {
                        for i in 0..x.points {
                            let phase = TAU * fx * (i as f64 - x.delay) - rx;
                            let decay =
                                (-(i as f64) / x.points as f64 - j as f64 / y.points as f64).exp();
                            data[(2 * j + channel) * x.points + i] +=
                                factor * C::from_polar(amplitude * decay, phase);
                        }
                    }
                }
            }
            let mut seed = 17u32;
            let mut noise = || {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                0.08 * (seed as f64 / u32::MAX as f64 - 0.5)
            };
            for z in &mut data {
                *z += C::new(noise(), noise());
            }
            let raw = Dataset {
                axes: vec![x, y],
                data,
                ..Default::default()
            };
            for zero_fill in [1, 2, 4] {
                let (s, est) = process_with_estimates(
                    &raw,
                    &Options {
                        signed_2d: true,
                        auto_phase_2d: true,
                        baseline: false,
                        zero_fill,
                        ..Default::default()
                    },
                )
                .unwrap();
                let phase = est.plane.unwrap();
                let tolerance = if zero_fill == 1 { 12. } else { 2. };
                for (actual, target) in phase.into_iter().zip(expected) {
                    assert!(
                        (actual - target).abs() < tolerance,
                        "{mode:?} {zero_fill} {phase:?}"
                    );
                }
                if zero_fill == 1 {
                    continue;
                }
                let peaks = peaks_2d(&s, 0.25);
                assert_eq!(peaks.len(), lines.len(), "{mode:?} {peaks:?}");
                for (fx, fy, amplitude) in lines {
                    assert!(
                        peaks.iter().any(|p| (p.x_ppm + fx).abs() < 0.001
                            && (p.y_ppm + fy).abs() < 0.002
                            && p.height * amplitude > 0.),
                        "{mode:?} {peaks:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn signed_auto_recovers_bruker_hsqc_correlations() {
        let raw = crate::open(
            &Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../fixtures/bmse000944/nmr/set01/1H_13C_HSQC"),
        )
        .unwrap();
        let (s, est) = process_with_estimates(
            &raw,
            &Options {
                signed_2d: true,
                auto_phase_2d: true,
                ..Default::default()
            },
        )
        .unwrap();
        let phase = est.plane.unwrap();
        // A manual -90° direct rotation puts this recording in phase.
        assert!((phase[0].abs() - 90.).abs() < 5., "{phase:?}");
        assert!(phase[1..].iter().all(|d| d.abs() < 5.), "{phase:?}");
        let hits = peaks_2d(&s, 0.2);
        for (x, y) in [(2.28, 30.2), (3.46, 50.17), (1.29, 14.1), (4.21, 61.43)] {
            assert!(
                hits.iter().any(|p| p.height * hits[0].height > 0.
                    && (p.x_ppm - x).abs() < 0.03
                    && (p.y_ppm - y).abs() < s.axes[1].step_ppm()),
                "{phase:?} {hits:?}"
            );
        }
    }

    #[test]
    fn one_cluster_only_supports_constant_phase() {
        let mut profile = [Bin::default(); 128];
        assert!(fit(&profile).is_none());
        for i in [32, 35] {
            profile[i] = Bin {
                power: 1.,
                doubled: C::from_polar(1., -1.),
            };
        }
        let ([a, b], _) = fit(&profile).unwrap();
        assert!((a - 0.5).abs() < 1e-9);
        assert_eq!(b, 0.);
        profile[35].doubled = -profile[35].doubled;
        assert!(fit(&profile).is_none());
    }

    #[test]
    fn declines_ramps_that_disagree_on_relative_polarity() {
        let mut profile = [Bin::default(); 128];
        // At +/- 3/8 of the sweep both a +120° and a -120° ramp fit.
        profile[16] = Bin {
            power: 1.,
            doubled: C::i(),
        };
        profile[112] = Bin {
            power: 1.,
            doubled: -C::i(),
        };
        assert!(fit(&profile).is_none());
        profile[64] = Bin {
            power: 1.,
            doubled: C::from(1.),
        };
        let ([a, b], _) = fit(&profile).unwrap();
        assert!(a.abs() < 1e-9);
        assert!((b.to_degrees() - 120.).abs() < 1e-9);
    }
}
