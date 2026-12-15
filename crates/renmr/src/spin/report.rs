//! Optional first-order descriptions of measured 1D proton data.

use crate::{Dataset, process};

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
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

/// Describe positive lines picked automatically on a processed ¹H trace.
pub fn multiplets(data: &Dataset) -> Vec<Multiplet> {
    multiplets_from_peaks(data, &process::auto_peaks(data))
}

/// Rebuild integration windows from positive picks on this trace. Picks can
/// be in any order. Areas are measured on the original spectrum, including
/// any unpicked lines inside the windows. No spin model is used.
///
/// Use eight measured linewidths beyond each outer line by default,
/// extending to twenty only if all groups have clear, quiet margins.
/// Every window is limited by neighboring valleys and the sampled band.
/// Similar lines up to 20 Hz apart may be components of one multiplet.
/// Even unrelated singlets can resemble a doublet. Review the boundaries
/// for crowded regions and any signals close to the acquisition limits.
pub fn multiplets_from_peaks(data: &Dataset, peaks: &[process::Peak]) -> Vec<Multiplet> {
    const MAX_J_HZ: f64 = 20.;
    let [axis] = data.axes.as_slice() else {
        return vec![];
    };
    let mhz = axis.frequency_mhz;
    let bin = axis.width_hz / axis.points as f64;
    if !data.processed
        || axis.points != data.data.len()
        || crate::canonical_nucleus(&axis.nucleus) != "1H"
        || !(mhz.is_finite() && mhz > 0.0 && bin.is_finite() && bin > 0.0)
    {
        return vec![];
    }
    let mut peaks: Vec<_> = peaks
        .iter()
        .filter(|p| {
            p.index < data.data.len()
                && p.height.is_finite()
                && p.height > 0.
                && (p.ppm - axis.ppm(p.index)).abs() <= axis.step_ppm()
        })
        .collect();
    peaks.sort_unstable_by_key(|p| p.index);
    peaks.dedup_by_key(|p| p.index);
    if peaks.is_empty() {
        return vec![];
    }
    // Measure half-height crossings only as far as the next picked line.
    // A shoulder can obscure one flank but need not widen the other.
    let last = data.data.len() - 1;
    let mut widths: Vec<_> = peaks
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let a = if i == 0 { 0 } else { peaks[i - 1].index };
            let b = peaks.get(i + 1).map_or(last, |next| next.index);
            let half = data.data[p.index].re / 2.;
            let crossing = |j: usize, k: usize| {
                let y = data.data[k].re;
                p.index.abs_diff(k) as f64 + (y - half) / (y - data.data[j].re)
            };
            let left = (a..p.index)
                .rev()
                .find(|&j| data.data[j].re <= half)
                .map(|j| crossing(j, j + 1));
            let right = (p.index + 1..=b)
                .find(|&j| data.data[j].re <= half)
                .map(|j| crossing(j, j - 1));
            let width = match (left, right) {
                (Some(l), Some(r)) => (l + r).min(2.25 * l.min(r)),
                (Some(w), None) | (None, Some(w)) => 2. * w,
                _ => 1.,
            };
            width.max(1.) * bin
        })
        .collect();

    // Symmetric weak outer transitions can belong to a strongly coupled
    // AB pair. Keep both wings and avoid reporting the inner gap as J.
    let roofed = |lines: &[&process::Peak]| {
        let [a, b, c, d] = lines else {
            return false;
        };
        a.height.max(d.height) < 0.7 * b.height.min(c.height)
            && a.height.min(d.height) >= 0.7 * a.height.max(d.height)
            && b.height.min(c.height) >= 0.7 * b.height.max(c.height)
            && ((a.ppm - b.ppm) - (c.ppm - d.ppm)).abs() * mhz < bin.max(0.3)
    };

    // Only use an entire resolved pattern as evidence for a new boundary.
    // In particular, equal neighboring pairs can also be one doublet of
    // doublets. A spectrum alone does not resolve that ambiguity.
    let simple = |lines: &[&process::Peak]| {
        let (label, pattern): (&str, &[f64]) = match lines.len() {
            2 => ("d", &[1., 1.]),
            3 => ("t", &[0.5, 1., 0.5]),
            4 => ("q", &[1. / 3., 1., 1., 1. / 3.]),
            _ => return None,
        };
        let spacing = mhz * (lines[0].ppm - lines.last()?.ppm) / (lines.len() - 1) as f64;
        let tolerance = (0.06 * spacing).max(bin).max(0.2);
        let regular = spacing >= bin * 2.0
            && spacing <= MAX_J_HZ
            && lines
                .windows(2)
                .all(|w| ((w[0].ppm - w[1].ppm) * mhz - spacing).abs() <= tolerance);
        let max = lines.iter().map(|p| p.height).fold(0., f64::max);
        let ratios = lines
            .iter()
            .zip(pattern)
            .all(|(p, ratio)| (p.height / max / ratio - 1.).abs() <= 0.28);
        (regular && ratios).then_some((label, spacing))
    };
    let gap = |i: usize| (peaks[i].ppm - peaks[i + 1].ppm) * mhz;
    let mut distinct = vec![false; peaks.len()];
    let mut first = 0;
    for cluster in peaks.chunk_by(|a, b| (a.ppm - b.ppm) * mhz <= MAX_J_HZ) {
        // Two complete, differently sized patterns can have similar
        // facing peaks. Keep the depth and spacing requirements below.
        if (5..=7).contains(&cluster.len()) {
            for k in 2..cluster.len() - 1 {
                let (left, right) = cluster.split_at(k);
                if left.len() != right.len() && simple(left).is_some() && simple(right).is_some() {
                    distinct[first + k - 1] = true;
                }
            }
        }
        first += cluster.len();
    }

    // A resolved pair with similar heights and widths may be a doublet.
    // In a cluster, also require a clear break in spacing. Conserve the
    // entire envelope when the valley is too shallow to separate areas.
    let mut edges = vec![(0, axis.ppm(0))];
    for (i, pair) in peaks.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        let span = b.index - a.index;
        let valley = (a.index + span / 4..=b.index - span / 4)
            .min_by(|&u, &v| data.data[u].re.total_cmp(&data.data[v].re))
            .unwrap();
        let depth = data.data[valley].re / a.height.min(b.height);
        let distance = gap(i);
        let split = if distance > MAX_J_HZ {
            depth < 0.5
        } else {
            let left = if i > 0 && gap(i - 1) <= MAX_J_HZ {
                gap(i - 1)
            } else {
                0.
            };
            let right = if i + 2 < peaks.len() && gap(i + 1) <= MAX_J_HZ {
                gap(i + 1)
            } else {
                0.
            };
            let ratio = a.height.min(b.height) / a.height.max(b.height);
            let mismatch =
                ratio < 0.72 || widths[i].min(widths[i + 1]) < 0.55 * widths[i].max(widths[i + 1]);
            // For two isolated, clearly different peaks, a deep valley
            // may still carry appreciable tail intensity from the larger
            // one. Exclude the very weak shoulders most affected by this.
            let isolated = left.max(right) == 0. && (0.1..0.5).contains(&ratio) && depth < 0.22;
            (depth < 0.12 || isolated)
                && (mismatch || distinct[i])
                && distance > 1.5 * left.max(right)
                && (left.max(right) == 0. || distance >= 9.)
                && !peaks.get(i..i + 4).is_some_and(roofed)
                && !(i >= 2 && roofed(&peaks[i - 2..i + 2]))
        };
        if split {
            edges.push((i + 1, axis.ppm(valley)));
        }
    }
    edges.push((peaks.len(), axis.ppm(last)));
    let mut widen = true;
    let groups: Vec<_> = edges
        .windows(2)
        .map(|bounds| {
            let (start, upper) = bounds[0];
            let (end, lower) = bounds[1];
            let region = &peaks[start..end];
            let max = region.iter().map(|p| p.height).fold(0.0_f64, f64::max);
            let keep_wings = roofed(region);
            let cutoff = 0.18 * max;
            let dominant: Vec<_> = region
                .iter()
                .copied()
                .filter(|p| keep_wings || p.height >= cutoff)
                .collect();
            let high = dominant[0].ppm;
            let low = dominant.last().unwrap().ppm;
            // Several individually weak lines can still contribute a
            // substantial signal beside one dominant transition.
            let (label, j_hz) = if dominant.len() == 1
                && region.iter().map(|p| p.height).sum::<f64>() < max + cutoff
            {
                ("s", None)
            } else if let Some((label, spacing)) = simple(&dominant) {
                (label, Some(spacing))
            } else {
                ("m", None)
            };
            // Eight measured linewidths per side cover ~96% of an isolated
            // Lorentzian. Clip to measured valleys and the acquisition band.
            let local = &mut widths[start..end];
            let mid = local.len() / 2;
            let width = *local.select_nth_unstable_by(mid, f64::total_cmp).1 / mhz;
            let mut padding = 8. * width;
            // Limit both flanks of a weak singleton to its distance from
            // a much stronger neighbor's valley. Integrating the full far
            // flank can otherwise collect more of the strong line's tail.
            if region.len() == 1 {
                if start > 0 && peaks[start - 1].height > 2. * max {
                    padding = padding.min(upper - high);
                }
                if end < peaks.len() && peaks[end].height > 2. * max {
                    padding = padding.min(low - lower);
                }
            }
            let interval_ppm = [
                (region.last().unwrap().ppm - padding).max(lower),
                (region[0].ppm + padding).min(upper),
            ];
            let area = process::integrate(data, interval_ppm[1], interval_ppm[0]);
            // Consider extending to twenty widths only when both wings
            // are clear. A Lorentzian contributes about 1.2% of its area
            // between eight and twenty widths per side, at most 0.24% in
            // the first extra linewidth. Test measured samples only.
            let extended = [
                (region.last().unwrap().ppm - 20. * width).max(lower),
                (region[0].ppm + 20. * width).min(upper),
            ];
            widen = widen
                && interval_ppm.iter().zip(extended).all(|(&x, y)| {
                    // Allow at most two linewidths of clipping at a valley.
                    if (x - y).abs() < 10. * width {
                        return false;
                    }
                    let step = (y - x) / 12.;
                    let mut sum = 0.;
                    for i in 0..12 {
                        let a = x + step * i as f64;
                        let piece = process::integrate(data, a, a + step);
                        if piece.abs() > 0.003 * area {
                            return false;
                        }
                        sum += piece;
                    }
                    sum > 0. && sum < 0.016 * area
                });
            (
                Multiplet {
                    interval_ppm,
                    ppm: (low + high) * 0.5,
                    label: label.into(),
                    j_hz,
                    area,
                    additional_lines: region.len() - dominant.len(),
                },
                extended,
            )
        })
        .collect();
    // Retain a common padding policy so a single noisy wing cannot
    // change the relative fraction of area captured in a ratio.
    groups
        .into_iter()
        .map(|(mut g, interval)| {
            if widen {
                g.interval_ppm = interval;
                g.area = process::integrate(data, interval[0], interval[1]);
            }
            g
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Axis, C};

    // Each line has a known analytic integral in Hz, independent of linewidth.
    fn trace(lines: &[(f64, f64, f64)], noise: f64) -> Dataset {
        let axis = Axis {
            nucleus: "1H".into(),
            frequency_mhz: 500.,
            width_hz: 512.,
            points: 4096,
            ..Default::default()
        };
        let mut seed = 131u32;
        let data = (0..axis.points)
            .map(|i| {
                let x = axis.ppm(i) * axis.frequency_mhz;
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                let mut y = noise * (seed as f64 / u32::MAX as f64 - 0.5);
                for &(center, area, width) in lines {
                    let half = width * 0.5;
                    y +=
                        area * half / (std::f64::consts::PI * ((x - center).powi(2) + half * half));
                }
                C::new(y, 0.)
            })
            .collect();
        Dataset {
            processed: true,
            axes: vec![axis],
            data,
            ..Default::default()
        }
    }

    #[test]
    fn widen_clean_wings_together_but_reject_an_unpicked_impurity() {
        for impurity in [0., 0.04] {
            let data = trace(&[(100., 1., 1.), (113., impurity, 1.), (-90., 3., 1.5)], 0.);
            // Simulate leaving the small peak out of a manual pick list.
            let picks = process::peaks(&data, 0.1);
            assert_eq!(picks.len(), 2);
            let groups = multiplets_from_peaks(&data, &picks);
            assert_eq!(groups.len(), 2);
            for (g, (width, area)) in groups.iter().zip([(1., 1.), (1.5, 3.)]) {
                let [lo, hi] = g.interval_ppm;
                assert_eq!(g.area, process::integrate(&data, lo, hi));
                let pad = (hi - lo) * 0.5 * 500. / width;
                if impurity == 0. {
                    assert!((pad - 20.).abs() < 0.1, "{g:?}");
                    assert!((g.area * 500. / area - 1.).abs() < 0.02);
                } else {
                    assert!((pad - 8.).abs() < 0.1, "{g:?}");
                }
            }
        }
    }

    #[test]
    fn isolate_unequal_lines_only_if_the_valley_is_deep_enough() {
        for sign in [-1., 1.] {
            let data = trace(&[(0., 1., 1.), (sign * 5., 0.2, 1.)], 0.);
            let mut groups = multiplets(&data);
            groups.sort_by(|x, y| y.area.total_cmp(&x.area));
            assert_eq!(groups.len(), 2, "{groups:?}");
            for (g, expected) in groups.iter().zip([1., 0.2]) {
                assert!((g.area * 500. / expected - 1.).abs() < 0.1, "{g:?}");
            }
            let shoulder = trace(&[(0., 1., 1.), (sign * 3., 0.2, 1.)], 0.);
            assert_eq!(multiplets(&shoulder).len(), 1);
        }
    }

    #[test]
    fn distinct_complete_patterns_can_share_facing_line_heights() {
        let data = trace(
            &[
                (100., 1., 1.),
                (94., 1., 1.),
                (82., 1., 1.),
                (75., 2., 1.),
                (68., 1., 1.),
                // Equal patterns may also be a doublet of doublets.
                (-100., 1., 1.),
                (-106., 1., 1.),
                (-118., 1., 1.),
                (-124., 1., 1.),
            ],
            0.001,
        );
        let groups = multiplets(&data);
        assert_eq!(
            groups.iter().map(|g| g.label.as_str()).collect::<Vec<_>>(),
            ["d", "t", "m"],
            "{groups:?}"
        );
        for (g, expected) in groups.iter().zip([2., 4., 4.]) {
            assert!((g.area * 500. / expected - 1.).abs() < 0.05);
        }
    }

    #[test]
    fn width_scaled_integrals_recover_ratios_and_keep_resolved_neighbors_separate() {
        let data = trace(
            &[
                (172., 1., 0.6),
                (77., 3., 4.5),
                (-30., 2., 1.),
                (-40., 1., 1.),
                (-140., 1.5, 1.2),
                (-157., 1.5, 1.2),
            ],
            0.,
        );
        let groups = multiplets(&data);
        assert_eq!(
            groups.iter().map(|m| m.label.as_str()).collect::<Vec<_>>(),
            ["s", "s", "s", "s", "d"],
            "{groups:?}"
        );
        assert!(
            groups
                .windows(2)
                .all(|w| w[0].interval_ppm[0] >= w[1].interval_ppm[1])
        );
        for (g, expected) in groups.iter().zip([1., 3., 2., 1., 3.]) {
            let ratio = g.area / groups[0].area;
            assert!(
                (ratio / expected - 1.).abs() < 0.05,
                "{ratio} vs {expected}"
            );
        }
    }

    #[test]
    fn noisy_adjacent_doublets_and_triplet_keep_their_individual_areas() {
        let data = trace(
            &[
                (103., 1., 1.),
                (97., 1., 1.),
                (85., 0.5, 1.),
                (79., 0.5, 1.),
                (7., 0.75, 1.5),
                (0., 1.5, 1.5),
                (-7., 0.75, 1.5),
            ],
            0.003,
        );
        let groups = multiplets(&data);
        assert_eq!(
            groups.iter().map(|m| m.label.as_str()).collect::<Vec<_>>(),
            ["d", "d", "t"],
            "{groups:?}"
        );
        for ((g, expected), j) in groups.iter().zip([2., 1., 3.]).zip([6., 6., 7.]) {
            assert!((g.j_hz.unwrap() - j).abs() < 0.1);
            let ratio = g.area / groups[1].area;
            assert!(
                (ratio / expected - 1.).abs() < 0.05,
                "{ratio} vs {expected}"
            );
        }
    }

    #[test]
    fn a_dominant_peak_with_several_weaker_neighbors_is_not_a_clean_singlet() {
        let data = trace(
            &[
                (12., 0.12, 1.),
                (8., 0.12, 1.),
                (4., 0.12, 1.),
                (0., 1., 1.),
            ],
            0.,
        );
        let groups = multiplets(&data);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].label, "m");
        assert_eq!(groups[0].additional_lines, 3);
        let area_hz = groups[0].area * data.axes[0].frequency_mhz;
        assert!((area_hz / 1.36 - 1.).abs() < 0.05);
    }

    #[test]
    fn manual_picks_control_grouping_but_do_not_erase_measured_intensity() {
        let mut data = trace(&[(60., 1., 1.), (54., 1., 1.), (-120., 2., 1.)], 0.);
        data.axes[0].nucleus = "proton".into();
        let mut picks = process::peaks(&data, 0.1);
        picks.sort_by_key(|p| p.index);
        assert_eq!(picks.len(), 3);
        let [a, b, c] = [picks[0], picks[1], picks[2]];
        let groups = multiplets_from_peaks(&data, &[c, b, a, a]);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].label, "d");
        let removed = multiplets_from_peaks(
            &data,
            &[
                a,
                process::Peak { height: -1., ..b },
                process::Peak {
                    index: data.data.len(),
                    ..c
                },
            ],
        );
        assert_eq!(removed.len(), 1);
        assert_eq!(removed[0].label, "s");
        assert_eq!(removed[0].ppm, a.ppm);
        let [lo, hi] = removed[0].interval_ppm;
        assert!(lo < b.ppm);
        assert_eq!(removed[0].area, process::integrate(&data, lo, hi));
        assert!(multiplets_from_peaks(&data, &[]).is_empty());
        data.axes[0].nucleus = "13C".into();
        assert!(multiplets_from_peaks(&data, &picks).is_empty());
    }

    #[test]
    fn symmetric_outer_lines_survive_wide_ab_splittings() {
        // Scale the same AB system to larger J and separation.
        let data = trace(
            &[
                (14., 0.1, 1.),
                (1.55, 0.9, 1.),
                (-1.55, 0.9, 1.),
                (-14., 0.1, 1.),
            ],
            0.,
        );
        let groups = multiplets(&data);
        assert_eq!(groups.len(), 1, "{groups:?}");
        assert_eq!(groups[0].label, "m");
        assert!(groups[0].j_hz.is_none());
    }

    #[test]
    fn roofed_ab_and_unresolved_lines_stay_in_single_windows() {
        // AB spectrum, J=8 Hz, separation=6 Hz. The outer transitions have
        // one ninth the intensity of the inner pair.
        let data = trace(
            &[
                (109., 0.1, 1.),
                (101., 0.9, 1.),
                (99., 0.9, 1.),
                (91., 0.1, 1.),
                (0., 1., 3.),
                (-3.5, 0.5, 3.),
            ],
            0.,
        );
        let groups = multiplets(&data);
        assert_eq!(groups.len(), 2, "{groups:?}");
        assert!(
            groups.iter().all(|g| g.label == "m" && g.j_hz.is_none()),
            "{groups:?}"
        );
        assert!((groups[0].area / groups[1].area - 2. / 1.5).abs() < 0.06);
    }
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
