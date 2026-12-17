//! Seed an isolated, strongly coupled three-spin system when individual
//! transitions merge. The moment identities apply to the complete stick
//! spectrum of three equally weighted like nuclei under uniform excitation.
//! Use the estimates only to propose fits on the original samples.
use super::{System, Trace};

impl Trace<'_> {
    pub(super) fn merged_triangle(
        &self,
        fitted: &System,
        sites: [usize; 3],
    ) -> Option<([f64; 3], Vec<[f64; 3]>)> {
        let width = fitted.linewidth_hz;
        let bin = self.grid.hz;
        let centers = sites.map(|i| self.grid.index(fitted.spins[i].ppm));
        let left = centers.into_iter().fold(f64::INFINITY, f64::min);
        let right = centers.into_iter().fold(f64::NEG_INFINITY, f64::max);
        if (right - left) * bin > 60. || width < 2. * bin {
            return None;
        }
        let start = (left - 24. / bin).floor() as usize;
        let end = (right + 24. / bin).ceil() as usize;
        if start == 0
            || end >= self.data.len() - 1
            || fitted.spins.iter().enumerate().any(|(k, s)| {
                !sites.contains(&k) && (start..=end).contains(&(self.grid.index(s.ppm) as usize))
            })
        {
            return None;
        }
        // Trim the interval at observed lines, independent of the current
        // labeling. Clip neither wing and keep the signed baseline noise.
        let threshold = 0.05 * self.data[start..=end].iter().copied().fold(0., f64::max);
        let mut peaks = (start..=end).filter(|&k| {
            self.data[k] > threshold
                && self.data[k] > self.data[k - 1]
                && self.data[k] >= self.data[k + 1]
        });
        let margin = (2. * width / bin).ceil() as usize;
        let first = peaks.next()?.checked_sub(margin)?;
        let last = peaks.next_back()? + margin;
        if first < start || last > end {
            return None;
        }
        let stride = (0.2 * width / bin).floor().max(1.) as usize;
        let step = stride as f64 * self.grid.step * self.mhz;
        let y: Vec<_> = self.data[first..=last]
            .iter()
            .step_by(stride)
            .copied()
            .collect();
        let (mut shifts, couplings) = estimates(&y, step, width)?;
        let origin = (self.grid.start + first as f64 * self.grid.step) * self.mhz;
        for s in &mut shifts {
            *s += origin;
        }
        Some((shifts, couplings))
    }
}

fn estimates(y: &[f64], step: f64, width: f64) -> Option<([f64; 3], Vec<[f64; 3]>)> {
    // Raw Lorentzian moments do not converge. On this finite window two
    // residual corrections approximate deconvolution without chasing noise.
    let n = y.len();
    if !(12..=512).contains(&n) {
        return None;
    }
    let dx = 2. * step.abs() / width;
    let kernel: Vec<_> = (0..n)
        .map(|k| dx / (std::f64::consts::PI * (1. + (k as f64 * dx).powi(2))))
        .collect();
    let mut r = y.to_vec();
    for _ in 0..2 {
        r = (0..n)
            .map(|i| {
                let blurred: f64 = r
                    .iter()
                    .enumerate()
                    .map(|(j, v)| v * kernel[j.abs_diff(i)])
                    .sum();
                r[i] + y[i] - blurred
            })
            .collect();
    }
    let area: f64 = r.iter().sum();
    if area <= 0. {
        return None;
    }
    let mean = r.iter().enumerate().map(|(i, v)| i as f64 * v).sum::<f64>() * step / area;
    let moment = |k: i32| {
        r.iter()
            .enumerate()
            .map(|(i, v)| v * (i as f64 * step - mean).powi(k))
            .sum::<f64>()
            / area
    };

    // The isotropic coupling commutes with total transverse magnetization.
    // For the first three moments the coupling terms therefore vanish. The
    // centered shifts are the roots of x³ − 3 M₂ x/2 − M₃ = 0.
    let radius = (2. * moment(2)).sqrt();
    let angle = (4. * moment(3) / radius.powi(3)).acos() / 3.;
    if !angle.is_finite() {
        return None;
    }
    let mut x = [0., 1., 2.].map(|k| radius * (angle + k * std::f64::consts::TAU / 3.).cos());
    x.sort_by(f64::total_cmp);
    let gaps = [x[1] - x[0], x[2] - x[0], x[2] - x[1]];
    if gaps[0].min(gaps[2]) < width {
        return None;
    }
    // With pairs ij = 01, 02, 12 and q = J_ij² (xi−xj)²,
    // D4 = sum(q)/2 and D5 = 5 sum(q (xi+xj))/4. The three nonnegative
    // weights q/sum(q) lie on a line segment. Scan it in |J02|, then
    // test the four relative signs using the exact Hamiltonian.
    let excess = |k| 3. * moment(k) - x.iter().map(|s| s.powi(k)).sum::<f64>();
    let d4 = excess(4);
    let h = excess(5) / (2.5 * d4);
    let [a, b, c] = [-x[2], -x[1], -x[0]];
    if d4 <= 0. || !(a..c).contains(&h) {
        return None;
    }
    let limit = ((c - h) / (c - b)).min((h - a) / (b - a));
    let mut trials = Vec::with_capacity(44);
    for i in 0..=10 {
        let v = limit * (i as f64 / 10.).powi(2);
        let w = (h - a - v * (b - a)) / (c - a);
        let [u, v, w] =
            std::array::from_fn(|k| (2. * d4 * [1. - v - w, v, w][k].max(0.)).sqrt() / gaps[k]);
        trials.extend([[u, v, w], [u, -v, w], [u, v, -w], [u, -v, -w]]);
    }
    Some((x.map(|s| s + mean), trials))
}

#[cfg(test)]
mod tests {
    use super::estimates;
    use crate::spin::{Coupling, Spin, System, simulate_voigt};

    #[test]
    fn finite_window_moments_seed_a_merged_abc_on_either_axis() {
        let frequencies = [0., 10., 27.];
        let magnitudes = [9.1, 2.27, 6.07];
        let model = System {
            spins: frequencies
                .map(|f| Spin {
                    ppm: 2. + f / 500.,
                    count: 1,
                    copies: 1,
                    sigma_ppm: 0.08,
                    pinned: false,
                })
                .to_vec(),
            couplings: [(0, 1), (0, 2), (1, 2)]
                .into_iter()
                .zip(magnitudes)
                .map(|((a, b), hz)| Coupling {
                    a,
                    b,
                    hz,
                    sigma_hz: 2.5,
                })
                .collect(),
            linewidth_hz: 0.9,
        };
        for (start, step) in [(-10., 0.2), (37., -0.2)] {
            let ppm: Vec<_> = (0..=235)
                .map(|i| 2. + (start + i as f64 * step) / 500.)
                .collect();
            let y = simulate_voigt(&model, &ppm, 500., 0.24).unwrap();
            let (shifts, trials) = estimates(&y, step, model.linewidth_hz).unwrap();
            for (x, expected) in shifts.into_iter().zip(frequencies) {
                assert!((x + start - expected).abs() < 0.25, "{shifts:?}");
            }
            assert!(
                trials
                    .iter()
                    .any(|js| js.iter().zip(magnitudes).all(|(j, t)| (j - t).abs() < 1.)),
                "{trials:?}"
            );
        }
        assert!(estimates(&[0.; 125], 0.2, 1.).is_none());
        assert!(estimates(&[1.; 8], 0.2, 1.).is_none());
    }
}
