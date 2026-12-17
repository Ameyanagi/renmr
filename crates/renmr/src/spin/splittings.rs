//! First-order starting magnitudes for couplings to individual spin-½ nuclei.
//! The exact fit determines the assignment and evaluates the spectrum.

/// A first-order multiplet contains every subset sum of |J| above its
/// lowest line. Adding one neighbour at a time traces a path through just
/// degree + 1 peaks. Enumerate these paths, including ones that skip
/// unrelated peaks, then check the full pattern against the picked lines.
#[derive(Clone, Default)]
pub(super) struct Pattern {
    pub guesses: Vec<Vec<f64>>,
    /// Midpoint in ppm of the lines matched by each guess. A roofed or
    /// partly merged multiplet shifts the intensity-weighted mean.
    pub centers: Vec<f64>,
    pub similarity: f64,
}

/// Largest number of single-proton neighbours read from one multiplet.
pub(super) const MAX_DEGREE: usize = 4;

pub(super) fn proposals(peaks: &[(f64, f64)], mhz: f64, degree: usize, width: f64) -> Pattern {
    if !(1..=MAX_DEGREE).contains(&degree) || peaks.len() < 2 {
        return Pattern::default();
    }
    let eff_max = degree.min(peaks.len() - 1);
    let n_max = 1 << eff_max;
    let mut peaks = peaks.to_vec();
    peaks.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
    // At most 2^degree expected lines. Keep room for contaminants, but
    // bound the path search and cap the leverage of a single tall peak.
    peaks.truncate(if degree == MAX_DEGREE { 20 } else { 16 });
    let cap = 2. * peaks[(n_max / 2 - 1).clamp(1, peaks.len() - 1)].1;
    for (ppm, height) in &mut peaks {
        *ppm *= mhz;
        *height = height.min(cap);
    }
    peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

    let pattern = |start: f64, js: &[f64]| {
        let mut lines = [0.; 1 << MAX_DEGREE];
        lines[0] = start;
        for (k, &j) in js.iter().enumerate() {
            let bit = 1 << k;
            for i in 0..bit {
                lines[i + bit] = lines[i] + j;
            }
        }

        lines
    };

    // The same overlap kernel on the observed peaks normalizes the
    // score across regions with different absolute intensity and across
    // effective splitting counts (when one or more couplings vanish near 0 Hz).
    let data_norm: f64 = peaks
        .iter()
        .map(|&(x, a)| {
            peaks
                .iter()
                .map(|&(y, b)| a * b / (1. + ((x - y) / width).powi(2)))
                .sum::<f64>()
        })
        .sum();
    let data_norm_sqrt = data_norm.sqrt();
    if data_norm_sqrt <= 0. {
        return Pattern::default();
    }

    let mut ranked = Vec::new();
    for eff in 1..=eff_max {
        let n = 1 << eff;
        let mut consider = |start: f64, mut gaps: [f64; MAX_DEGREE]| {
            let js = &mut gaps[..eff];
            let lines = &mut pattern(start, js)[..n];
            // Average over all copies of each splitting. Several lines can
            // share a maximum when similar couplings merge. The +/- columns
            // for the different neighbours are orthogonal, so the least
            // squares estimates are simply differences of group means.
            for x in lines.iter_mut() {
                let mut distance = width;
                let mut nearest = *x;
                for &(p, _) in &peaks {
                    let d = (p - *x).abs();
                    if d < distance {
                        distance = d;
                        nearest = p;
                    }
                }
                *x = nearest;
            }
            let center = lines.iter().sum::<f64>() / n as f64;
            for (k, j) in js.iter_mut().enumerate() {
                let half = 1 << k;
                *j = lines
                    .chunks_exact(2 * half)
                    .flat_map(|pair| pair[half..].iter().zip(&pair[..half]))
                    .map(|(b, a)| b - a)
                    .sum::<f64>()
                    / (n / 2) as f64;
            }
            js.sort_unstable_by(f64::total_cmp);
            if js[0] <= 0. {
                return;
            }
            let lines = &pattern(center - js.iter().sum::<f64>() / 2., js)[..n];

            // The overlap of two equal-width Lorentzians is a Lorentzian
            // with twice the width. Normalize by the template norm so that
            // a pile of coincident lines doesn't dominate.
            let overlap = |d: f64| 1. / (1. + (d / width).powi(2));
            let mut dot = 0.;
            let mut norm = n as f64;
            for (i, &x) in lines.iter().enumerate() {
                for &(p, height) in &peaks {
                    dot += height * overlap(p - x);
                }
                for y in &lines[..i] {
                    norm += 2. * overlap(x - y);
                }
            }
            let sim = dot / (norm.sqrt() * data_norm_sqrt);
            let mut padded = [0.; MAX_DEGREE];
            padded[degree - eff..degree].copy_from_slice(js);
            ranked.push((sim, eff, padded, center / mhz));
        };

        for (i, &(a, _)) in peaks.iter().enumerate() {
            for (j, &(b, _)) in peaks.iter().enumerate().skip(i + 1) {
                if eff == 1 {
                    consider(a, [b - a, 0., 0., 0.]);
                    continue;
                }
                for (k, &(c, _)) in peaks.iter().enumerate().skip(j + 1) {
                    if eff == 2 {
                        consider(a, [b - a, c - b, 0., 0.]);
                        continue;
                    }
                    for (l, &(d, _)) in peaks.iter().enumerate().skip(k + 1) {
                        if eff == 3 {
                            consider(a, [b - a, c - b, d - c, 0.]);
                            continue;
                        }
                        for &(e, _) in &peaks[l + 1..] {
                            consider(a, [b - a, c - b, d - c, e - d]);
                        }
                    }
                }
            }
        }
    }
    ranked.sort_unstable_by(|a, b| (b.0 + 1e-4 * b.1 as f64).total_cmp(&(a.0 + 1e-4 * a.1 as f64)));
    let similarity = ranked.first().map_or(0., |entry| entry.0);
    let mut result: Vec<Vec<f64>> = Vec::new();
    let mut centers = Vec::new();
    for (_, _, gaps, center) in ranked {
        let js = &gaps[..degree];
        if result.iter().any(|old| {
            old.iter()
                .zip(js)
                .all(|(a, b)| (a - b).abs() < 0.25 * width)
        }) {
            continue;
        }
        result.push(js.to_vec());
        centers.push(center);
        if result.len() == 5 {
            break;
        }
    }
    Pattern {
        guesses: result,
        centers,
        similarity,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(lines: &[(f64, f64)], expected: &[f64]) {
        let peaks: Vec<_> = lines
            .iter()
            .rev()
            .map(|&(hz, h)| (3. + hz / 400., h))
            .collect();
        let pattern = proposals(&peaks, 400., expected.len(), 0.8);
        let guesses = pattern.guesses;
        assert!((1..=5).contains(&guesses.len()));
        assert_eq!(pattern.centers.len(), guesses.len());
        let middle = 3. + expected.iter().sum::<f64>() / 800.;
        assert!((pattern.centers[0] - middle).abs() < 0.2 / 400., "{middle}");
        assert_eq!(guesses[0].len(), expected.len());
        assert!(
            guesses[0]
                .iter()
                .zip(expected)
                .all(|(a, b)| (a - b).abs() < 0.1),
            "{guesses:?}"
        );
    }

    #[test]
    fn doublet_with_roofing() {
        check(&[(0., 1.3), (4.3, 0.7), (9., 0.1)], &[4.3]);
    }

    #[test]
    fn nearly_equal_splittings_and_uneven_heights() {
        check(
            &[(0., 0.7), (5.5, 1.), (6.4, 1.1), (11.9, 1.3), (14.3, 0.3)],
            &[5.5, 6.4],
        );
    }

    #[test]
    fn merged_lines() {
        check(&[(0., 1.), (6., 2.), (12., 1.)], &[6., 6.]);
        check(&[(0., 1.), (6., 3.), (12., 3.), (18., 1.)], &[6., 6., 6.]);
        check(
            &[(0., 1.), (2., 1.), (6., 2.), (8., 2.), (12., 1.), (14., 1.)],
            &[2., 6., 6.],
        );
    }

    #[test]
    fn four_neighbours_with_merged_lines_and_a_contaminant() {
        // dddd with 3.0, 5.2, 9.5 and 14.0 Hz: sixteen lines, the closest
        // pairs 0.7 Hz apart, and one foreign peak in the middle.
        let js = [3.0, 5.2, 9.5, 14.0];
        let mut lines: Vec<(f64, f64)> = (0..16)
            .map(|m| {
                let hz = (0..4).filter(|k| m >> k & 1 == 1).map(|k| js[k]).sum();
                (hz, 1.)
            })
            .collect();
        lines.push((16.2, 0.5));
        lines.sort_by(|a, b| a.0.total_cmp(&b.0));
        check(&lines, &js);
    }

    #[test]
    fn interleaved_and_perturbed_lines_with_contaminants() {
        check(
            &[
                (-3., 0.4),
                (0., 0.72),
                (2.1, 1.2),
                (4.9, 0.9),
                (6., 0.95),
                (7., 1.1),
                (7.95, 1.25),
                (11.1, 0.96),
                (13., 1.05),
                (17., 0.2),
            ],
            &[2., 5., 6.],
        );
    }

    #[test]
    fn zero_coupling_proposals_recover_lower_effective_degree() {
        // Degree 2 on a pure doublet (one coupling near 0 Hz) should propose [0.0, 7.4].
        let doublet: Vec<(f64, f64)> = [0.0, 7.4].iter().map(|&hz| (hz / 400., 1.0)).collect();
        let pat2 = proposals(&doublet, 400., 2, 1.0);
        assert!(
            pat2.guesses
                .iter()
                .any(|g| g.len() == 2 && g[0] == 0.0 && (g[1] - 7.4).abs() < 0.2),
            "expected [0.0, 7.4] among {:?}",
            pat2.guesses
        );

        // Degree 4 on an 8-line ddd (one of 4 couplings near 0 Hz) should propose [0.0, 4.2, 8.8, 12.6].
        let js = [4.2, 8.8, 12.6];
        let mut lines: Vec<(f64, f64)> = (0..8)
            .map(|m| {
                let hz: f64 = (0..3).filter(|k| (m >> k) & 1 == 1).map(|k| js[k]).sum();
                (hz / 400., 1.0)
            })
            .collect();
        lines.sort_by(|a, b| a.0.total_cmp(&b.0));
        let pat4 = proposals(&lines, 400., 4, 1.0);
        assert!(
            pat4.guesses.iter().any(|g| {
                g.len() == 4
                    && g[0] == 0.0
                    && g[1..].iter().zip(js).all(|(a, b)| (a - b).abs() < 0.3)
            }),
            "expected [0.0, 4.2, 8.8, 12.6] among {:?}",
            pat4.guesses
        );
    }
}
