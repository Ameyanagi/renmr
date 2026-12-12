//! Optional first-order descriptions of measured 1D proton data.

use crate::{Dataset, process};

#[derive(Clone, Debug)]
pub struct Multiplet {
    pub ppm: f64,
    /// s, d, t, q, or m when the dominant lines do not fit a simple pattern.
    pub label: String,
    /// Estimated separately for each group. Agreement between groups is
    /// evidence of a possible shared coupling, not an assignment.
    pub j_hz: Option<f64>,
    /// Observed integral in intensity × ppm, including overlapping lines.
    pub area: f64,
    /// Inclusive low and high shifts used for this area, in ppm.
    pub interval_ppm: [f64; 2],
    /// Picked lines integrated but too small to define the main pattern.
    pub additional_lines: usize,
}

/// Summarize major positive lines above 2% of the trace maximum. Nearby
/// maxima below 18% of a group's strongest line contribute to its area but
/// not its pattern. Crowded regions are reported together. The spin fit
/// neither requires nor consumes these labels.
pub fn multiplets(data: &Dataset) -> Vec<Multiplet> {
    let [axis] = data.axes.as_slice() else {
        return vec![];
    };
    let mhz = axis.frequency_mhz;
    let bin = axis.width_hz / axis.points as f64;
    if !data.processed
        || axis.points != data.data.len()
        || !matches!(axis.nucleus.trim_start_matches('^'), "1H" | "H" | "¹H")
        || !(mhz.is_finite() && mhz > 0.0 && bin.is_finite() && bin > 0.0)
    {
        return vec![];
    }
    let mut peaks = process::peaks(data, 0.02);
    peaks.sort_unstable_by_key(|p| p.index);
    peaks
        .chunk_by(|a, b| (a.ppm - b.ppm) * mhz <= 16.0)
        .map(|region| {
            let max = region.iter().map(|p| p.height).fold(0.0_f64, f64::max);
            let dominant: Vec<_> = region.iter().filter(|p| p.height >= max * 0.18).collect();
            let high = dominant[0].ppm;
            let low = dominant.last().unwrap().ppm;
            let n = dominant.len();
            let (mut label, pattern): (&str, &[f64]) = match n {
                1 => ("s", &[1.]),
                2 => ("d", &[1., 1.]),
                3 => ("t", &[0.5, 1., 0.5]),
                4 => ("q", &[1. / 3., 1., 1., 1. / 3.]),
                _ => ("m", &[]),
            };
            let mut j_hz = None;
            if (2..=4).contains(&n) {
                let spacing = mhz * (high - low) / (n - 1) as f64;
                let tolerance = (0.06 * spacing).max(bin).max(0.2);
                let regular = spacing >= bin * 2.0
                    && dominant
                        .windows(2)
                        .all(|w| ((w[0].ppm - w[1].ppm) * mhz - spacing).abs() <= tolerance);
                let ratios = dominant
                    .iter()
                    .zip(pattern)
                    .all(|(p, ratio)| (p.height / max / ratio - 1.0).abs() <= 0.28);
                if regular && ratios {
                    j_hz = Some(spacing);
                } else {
                    label = "m";
                }
            }
            let padding = 5.0 / mhz;
            let interval_ppm = [
                region.last().unwrap().ppm - padding,
                region[0].ppm + padding,
            ];
            let area = process::integrate(data, interval_ppm[1], interval_ppm[0]);
            Multiplet {
                interval_ppm,
                ppm: (low + high) * 0.5,
                label: label.into(),
                j_hz,
                area,
                additional_lines: region.len() - dominant.len(),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Axis, C};
    #[test]
    fn resolves_common_patterns_and_flags_irregular_cluster() {
        let mut data = Dataset {
            processed: true,
            axes: vec![Axis {
                nucleus: "1H".into(),
                frequency_mhz: 500.,
                width_hz: 500.,
                points: 2000,
                ..Default::default()
            }],
            data: vec![C::default(); 2000],
            ..Default::default()
        };
        for (index, height) in [
            (100, 1.),
            (300, 1.),
            (328, 1.),
            (500, 0.5),
            (528, 1.),
            (556, 0.5),
            (800, 0.333),
            (828, 1.),
            (840, 0.1),
            (856, 1.),
            (884, 0.333),
            (1100, 0.5),
            (1128, 1.),
            (1144, 0.5),
        ] {
            data.data[index].re = height;
        }
        let report = multiplets(&data);
        assert_eq!(
            report.iter().map(|m| m.label.as_str()).collect::<Vec<_>>(),
            ["s", "d", "t", "q", "m"]
        );
        assert!(report[0].j_hz.is_none() && report[4].j_hz.is_none());
        for m in &report[1..4] {
            assert!((m.j_hz.unwrap() - 7.0).abs() < 1e-8);
            assert!(m.area > 0.);
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn interleaved_minor_lines_do_not_change_ethyl_spacing() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/bmse000944/nmr/set01/1H");
        let raw = crate::open(&path).unwrap();
        let data = process::process(&raw, &Default::default()).unwrap();
        let report = multiplets(&data);
        for (ppm, label) in [(1.290, "t"), (2.280, "s"), (3.457, "s"), (4.209, "q")] {
            let m = report.iter().find(|m| (m.ppm - ppm).abs() < 0.003).unwrap();
            assert_eq!(m.label, label);
            if label != "s" {
                assert!((m.j_hz.unwrap() - 7.1).abs() < 0.15);
            }
        }
    }
}
