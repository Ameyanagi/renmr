//! Starting values from resolved AB quartets and ABX patterns.
use super::{System, Trace, free};

mod moments;

/// Return high and low ppm and |J| in Hz. The two line pairs are concentric,
/// with spans D ± |J| where D² = Δν² + J². Their intensities are proportional
/// to 1 ∓ |J|/D, so the product of height and pair span should be constant.
pub(super) fn quartet(lines: &[(f64, f64)], mhz: f64, bin_hz: f64) -> Option<(f64, f64, f64)> {
    let mut lines: [(f64, f64); 4] = lines.try_into().ok()?;
    lines.sort_by(|a, b| a.0.total_cmp(&b.0));
    let [(a, ha), (b, hb), (c, hc), (d, hd)] = lines;
    let outer = (d - a) * mhz;
    let inner = (c - b) * mhz;
    let j = (outer - inner) * 0.5;
    if inner <= 2. * bin_hz
        || j <= 2. * bin_hz
        || (a + d - b - c).abs() * mhz > 2. * bin_hz.max(0.25)
    {
        return None;
    }
    let areas = [ha * outer, hb * inner, hc * inner, hd * outer];
    if areas.into_iter().fold(f64::INFINITY, f64::min) <= 0.6 * areas.into_iter().fold(0., f64::max)
    {
        return None;
    }
    let center = (a + b + c + d) * 0.25;
    let half = (outer * inner).sqrt() / (2. * mhz);
    Some((center + half, center - half, j))
}

/// In the limit of a well-separated X, the two X orientations give AB
/// quartets at νA ± JAX/2, νB ± JBX/2. Their center and span differences
/// also predict both splittings of the four strong X transitions. Require
/// one consistent partition of all twelve lines. Return shifts and J in Hz.
fn abx(mut lines: [(f64, f64); 12], bin: f64) -> Option<([f64; 3], [f64; 3])> {
    lines.sort_by(|a, b| a.0.total_cmp(&b.0));
    let tol = 2. * bin.max(0.25);
    let mut result = None;
    for (ab, x) in [(&lines[..8], &lines[8..]), (&lines[4..], &lines[..4])] {
        let [(l, _), (m, _), (n, _), (r, _)] = x else {
            unreachable!()
        };
        let heights = x.iter().map(|p| p.1);
        let ratio = ab.iter().map(|p| p.1).sum::<f64>() / heights.clone().sum::<f64>();
        if (l + r - m - n).abs() > tol
            || heights.clone().fold(f64::INFINITY, f64::min) < 0.3 * heights.fold(0., f64::max)
            || (ratio - 2.).abs() > 0.7
            || (ab[0].0 - r).max(l - ab[7].0) < 2. * tol
        {
            continue;
        }
        let xc = (l + m + n + r) / 4.;
        // All 35 unordered splits into groups of four. Put the first
        // line in the first quartet to avoid counting each split twice.
        for mask in (1u8..=255).step_by(2).filter(|m| m.count_ones() == 4) {
            let mut groups = [[(0., 0.); 4]; 2];
            let mut count = [0; 2];
            for (k, &p) in ab.iter().enumerate() {
                let g = ((mask >> k) & 1) as usize;
                groups[g][count[g]] = p;
                count[g] += 1;
            }
            let [Some((a, b, j)), Some((c, d, k))] = groups.map(|g| quartet(&g, 1., bin)) else {
                continue;
            };
            let (ax, bx) = (c - a, d - b);
            let sum = (ax + bx).abs();
            let diff = ((a - b).hypot(j) - (c - d).hypot(k)).abs();
            if (j - k).abs() > tol
                || (sum.max(diff) - (r - l)).abs() > tol
                || (sum.min(diff) - (n - m)).abs() > tol
            {
                continue;
            }
            let (a, b) = ((a + c) / 2., (b + d) / 2.);
            if (xc - a).abs().min((xc - b).abs()) < 1.5 * ax.abs().max(bx.abs()) {
                continue;
            }
            // Undo the leading second-order displacement of each pair
            // from X. Full Hamiltonian refinement handles the remainder.
            let da = ax * ax / (4. * (xc - a));
            let db = bx * bx / (4. * (xc - b));
            if result.is_some() {
                return None;
            }
            result = Some(([a + da, b + db, xc - da - db], [(j + k) / 2., ax, bx]));
        }
    }
    result
}

impl Trace<'_> {
    fn strongest_lines<const N: usize>(&self) -> Option<[(f64, f64); N]> {
        // Peaks are already ordered by height. Skip at most one dominant
        // singlet, then require the entire multiplet to match.
        let mut peaks = &self.peaks;
        let skip = usize::from(self.data[*peaks.first()?] > 2. * self.data[*peaks.get(1)?]);
        // A tall solvent or multi-proton line can push the weakest
        // outer transitions below the whole-trace picking threshold.
        let mut local;
        if N == 12 && skip == 1 && peaks.len() < N + skip {
            let y = &self.data;
            let threshold = 0.05 * y[peaks[1]];
            local = (1..y.len() - 1)
                .filter(|&i| y[i] > threshold && y[i] > y[i - 1] && y[i] >= y[i + 1])
                .collect::<Vec<_>>();
            local.sort_unstable_by(|&a, &b| y[b].total_cmp(&y[a]));
            peaks = &local;
        }
        let indices: [usize; N] = peaks.get(skip..skip + N)?.try_into().ok()?;
        Some(indices.map(|i| {
            let [l, h, r] = [self.data[i - 1], self.data[i], self.data[i + 1]];
            let delta = 0.5 * (r - l) / ((h - l) + (h - r));
            let ppm = self.grid.start + (i as f64 + delta) * self.grid.step;
            (ppm, h + 0.25 * (r - l) * delta)
        }))
    }

    pub(super) fn ab_start(
        &mut self,
        fitted: &System,
        cancelled: &impl Fn() -> bool,
    ) -> crate::Result<Option<System>> {
        if self.prior.couplings.len() != 3 {
            return Ok(self.ab_pair(fitted));
        }
        let mut sites: Vec<_> = self
            .prior
            .couplings
            .iter()
            .flat_map(|j| [j.a, j.b])
            .collect();
        sites.sort_unstable();
        sites.dedup();
        let &[i, j, k] = sites.as_slice() else {
            return Ok(None);
        };
        if sites.iter().any(|&i| {
            let s = &self.prior.spins[i];
            !free(s) || s.count != 1 || self.shift_members(i).len() != 1
        }) || self
            .prior
            .couplings
            .iter()
            .enumerate()
            .any(|(i, j)| j.sigma_hz == 0. || self.coupling_members(i).len() != 1)
        {
            return Ok(None);
        }
        let resolved = self
            .strongest_lines()
            .and_then(|p| abx(p.map(|(f, h)| (f * self.mhz, h)), self.grid.hz))
            .map(|(x, [j, u, v])| (x, vec![[-j, u, v], [j, u, v]]));
        let Some(([a, b, x], possibilities)) =
            resolved.or_else(|| self.merged_triangle(fitted, [i, j, k]))
        else {
            return Ok(None);
        };
        // Site permutations and reversing every J together preserve the
        // spectrum. Choose the legal labeling with the lowest prior cost
        // before scoring each physically distinct hypothesis.
        let mut starts = vec![];
        for [jab, ax, bx] in possibilities {
            let mut candidate = None;
            let mut penalty = f64::INFINITY;
            let mut trial = fitted.clone();
            for [u, v, w] in [
                [i, j, k],
                [j, i, k],
                [i, k, j],
                [k, i, j],
                [k, j, i],
                [j, k, i],
            ] {
                for (i, hz) in [(u, a), (v, b), (w, x)] {
                    trial.spins[i].ppm = hz / self.mhz;
                }
                for sign in [-1., 1.] {
                    for edge in &mut trial.couplings {
                        let pair = [edge.a, edge.b];
                        edge.hz = sign
                            * if !pair.contains(&w) {
                                jab
                            } else if pair.contains(&u) {
                                ax
                            } else {
                                bx
                            };
                    }
                    if self
                        .coordinates
                        .iter()
                        .any(|c| !(c.lo..=c.hi).contains(&c.parameter.value(&trial)))
                    {
                        continue;
                    }
                    let p = self.penalty(&trial);
                    if p < penalty {
                        penalty = p;
                        candidate = Some(trial.clone());
                    }
                }
            }
            if let Some(trial) = candidate {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let cost = self.evaluate(&trial)?.0 - penalty;
                starts.push((cost, trial));
            }
        }
        starts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = None;
        let mut score = f64::INFINITY;
        for (_, mut trial) in starts.into_iter().take(3) {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let cost = match self.polish(&mut trial, cancelled)? {
                Some(c) => c,
                None => self.evaluate(&trial)?.0,
            };
            // Use the measured line shape to propose a relative sign.
            // Labeling, polishing and final acceptance all retain the
            // full prior, which can favor a small sign-reversed J.
            let residual = cost - self.penalty(&trial);
            if residual < score {
                score = residual;
                best = Some(trial);
            }
        }
        Ok(best)
    }

    fn ab_pair(&self, fitted: &System) -> Option<System> {
        let [j] = self.prior.couplings.as_slice() else {
            return None;
        };
        if j.sigma_hz == 0.
            || [j.a, j.b].iter().any(|&i| {
                let s = &self.prior.spins[i];
                s.count != 1 || !free(s) || self.shift_members(i).len() != 1
            })
        {
            return None;
        }

        let lines = self.strongest_lines::<4>()?;
        let (high, low, magnitude) = quartet(&lines, self.mhz, self.grid.hz)?;
        // Exchanging both labels gives the same spectrum. Respect the
        // signed prior and keep the allowed ordering with lower penalty.
        let mut trial = fitted.clone();
        trial.couplings[0].hz = magnitude.copysign(j.hz);
        [(high, low), (low, high)]
            .into_iter()
            .filter_map(|(a, b)| {
                trial.spins[j.a].ppm = a;
                trial.spins[j.b].ppm = b;
                self.coordinates
                    .iter()
                    .all(|c| (c.lo..=c.hi).contains(&c.parameter.value(&trial)))
                    .then(|| trial.clone())
            })
            .min_by(|a, b| self.penalty(a).total_cmp(&self.penalty(b)))
    }
}

#[test]
fn rejects_distorted_or_incomplete_quartets() {
    // Inner and outer spans of 4 and 16 Hz give a shift separation of 8 Hz.
    let mut peaks = [(0.98, 1.), (1.005, 4.), (0.995, 4.), (1.02, 1.)];
    let (high, low, j) = quartet(&peaks, 400., 0.2).unwrap();
    assert!(((high - low) * 400. - 8.).abs() < 1e-9);
    assert!((j - 6.).abs() < 1e-9);
    assert!(quartet(&peaks[..3], 400., 0.2).is_none());
    peaks[1].1 = 15.;
    assert!(quartet(&peaks, 400., 0.2).is_none());
    peaks[1] = (1.008, 4.);
    assert!(quartet(&peaks, 400., 0.2).is_none());
}

#[test]
fn requires_both_quartets_and_consistent_x_lines() {
    // J=10, D=14 and 19, conditional centers 0 and 8. X must have
    // spans 2*8 and 19-14. All three groups account for the same area.
    let mut lines = [
        (-12., 2. / 7.),
        (-2., 12. / 7.),
        (2., 12. / 7.),
        (12., 2. / 7.),
        (-6.5, 9. / 19.),
        (3.5, 29. / 19.),
        (12.5, 29. / 19.),
        (22.5, 9. / 19.),
        (92., 1.),
        (97.5, 1.),
        (102.5, 1.),
        (108., 1.),
    ];
    let (shifts, js) = abx(lines, 0.2).unwrap();
    assert!((shifts.iter().sum::<f64>() - 108.).abs() < 1e-8);
    assert!((js[0] - 10.).abs() < 1e-8);
    assert!(((js[1] + js[2]).abs() - 16.).abs() < 1e-8);
    lines[9].0 -= 1.;
    lines[10].0 += 1.;
    assert!(abx(lines, 0.2).is_none());
}
