//! Test separate Lorentzian FWHM values without releasing relative integrals.
//! Resolved features may have different effective widths owing to relaxation,
//! exchange, inhomogeneity, unresolved splittings or other model limitations.
use super::{Fit, Result, System, Trace};

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct GroupWidths {
    /// Effective Lorentzian FWHM for each site, indexed like System::spins.
    pub hz: Vec<f64>,
    /// Width and full relative residual in the preceding common-width fit.
    pub shared_hz: f64,
    pub shared_error: f64,
    /// The group reached a relative width constraint or sampling limit.
    pub limited: Vec<bool>,
}

impl Fit {
    /// Replay the same whole-structure starts under a single fitted width.
    /// Supply the original priors, grid and data, including any shift locks.
    pub fn refit_common_width(
        &self,
        prior: &System,
        ppm: &[f64],
        measured: &[f64],
        mhz: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Fit> {
        super::validate(prior, mhz)?;
        super::fit_trace(
            prior,
            &self.initial,
            ppm,
            measured,
            mhz,
            super::FitModel::Assignment { common_only: true },
            cancelled,
        )
    }

    /// Width used to draw a transition whose dominant spin is `site`.
    pub fn width_hz(&self, site: usize) -> f64 {
        self.group_widths
            .as_ref()
            .map_or(self.system.linewidth_hz, |w| w.hz[site])
    }
}

impl Trace<'_> {
    // Keep overlapping and strongly coupled sites together. Assigning distinct
    // widths by dominant spin there would turn a change in the eigenvector
    // labels into a discontinuous jump in the predicted intensities.
    pub(super) fn width_groups(&self, system: &System) -> Vec<Vec<usize>> {
        let mut groups: Vec<_> = (0..system.spins.len()).collect();
        let distance =
            |a: usize, b: usize| (system.spins[a].ppm - system.spins[b].ppm).abs() * self.mhz;
        let mut merge = |a: usize, b: usize| {
            let (x, y) = (groups[a], groups[b]);
            if x != y {
                for group in &mut groups {
                    if *group == y {
                        *group = x;
                    }
                }
            }
        };
        for i in 0..system.spins.len() {
            for j in 0..i {
                if distance(i, j) < 24.0_f64.max(8. * system.linewidth_hz) {
                    merge(i, j);
                }
            }
        }
        for j in &system.couplings {
            if distance(j.a, j.b) < 10. * j.hz.abs() {
                merge(j.a, j.b);
            }
        }
        let mut indices = vec![vec![]; groups.len()];
        for (i, g) in groups.into_iter().enumerate() {
            indices[g].push(i);
        }
        indices.retain(|x| !x.is_empty());
        indices
    }

    // Relative L2 residual of the current model within ±20 Hz of the sites.
    fn local_error(&self, system: &System, sites: &[usize], scale: f64) -> f64 {
        let half = 20. / self.grid.hz;
        let bound = |x: f64| (x.round().max(0.) as usize).min(self.data.len());
        let mut inside = vec![false; self.data.len()];
        for &i in sites {
            let center = self.grid.index(system.spins[i].ppm);
            inside[bound(center - half)..bound(center + half)].fill(true);
        }
        let (mut error, mut power) = (0., 0.);
        for (k, _) in inside.iter().enumerate().filter(|(_, x)| **x) {
            error += (self.data[k] - scale * self.model[k]).powi(2);
            power += self.data[k].powi(2);
        }
        if power > 0. {
            (error / power).sqrt()
        } else {
            0.
        }
    }

    /// Test separate widths by group. Any starting factors measured from
    /// resolved multiplets are refined, and dropped again if the test fails:
    /// the system then returns to its best fit under the common width.
    pub(super) fn test_widths(
        &mut self,
        system: &mut System,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<GroupWidths>> {
        let seed = std::mem::take(&mut self.width_factors);
        let mut common = system.clone();
        if !seed.is_empty() {
            self.polish(&mut common, cancelled)?;
        }
        let mut trial = system.clone();
        let widths = self.group_widths(&common, &mut trial, seed, cancelled)?;
        if widths.is_none() {
            self.width_factors.clear();
            *system = common;
        } else {
            *system = trial;
        }
        Ok(widths)
    }

    // `common` is the fit under one width. `trial` starts the search and
    // holds its result.
    fn group_widths(
        &mut self,
        common: &System,
        trial: &mut System,
        seed: Vec<f64>,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<GroupWidths>> {
        let shared_hz = common.linewidth_hz;
        if shared_hz < 1.4 * self.grid.hz || self.peaks.len() < 2 {
            return Ok(None);
        }
        let groups = self.width_groups(common);
        if !(2..=32).contains(&groups.len()) {
            return Ok(None);
        }
        let energy = |trace: &Self, scale: f64| {
            let mut e = [0.; 2];
            for (i, (&x, &y)) in trace.samples().enumerate() {
                e[i % 2] += (x * scale - y).powi(2);
            }
            e
        };
        let sticks = self.quantum.lines(common, self.mhz)?;
        let (initial, scale) = self.evaluate_lines(common, &sticks);
        let (support, _) = self.line_support(&sticks, scale, |i| self.data[i]);
        // A free width can hide a missing signal by flattening it. Only
        // optimize groups supported in the common-width fit: by the height
        // at their lines, or for a group far from every other site by the
        // baseline-subtracted area and peak prominence around it. A line much
        // broader than the common width is low at its center but keeps its
        // area above the local flanks. A missing one or a flat offset has none.
        let half = (10. / self.grid.hz).round() as usize;
        let median = |vals: &mut [f64]| -> f64 {
            vals.sort_by(f64::total_cmp);
            let m = vals.len() / 2;
            if vals.len().is_multiple_of(2) {
                0.5 * (vals[m - 1] + vals[m])
            } else {
                vals[m]
            }
        };
        let area = |group: &[usize]| {
            let (mut observed, mut expected) = (0., 0.);
            let mut has_peak = false;
            for &i in group {
                let center = self.grid.index(common.spins[i].ppm).round().max(0.) as usize;
                let lo = center.saturating_sub(half);
                let hi = (center + half + 1).min(self.data.len());
                if lo >= hi {
                    continue;
                }
                let mut left: Vec<f64> = self.data[lo.saturating_sub(half)..lo].to_vec();
                let mut right: Vec<f64> = self.data[hi..(hi + half).min(self.data.len())].to_vec();
                let mut flanks = Vec::with_capacity(left.len() + right.len());
                flanks.extend_from_slice(&left);
                flanks.extend_from_slice(&right);
                let baseline = match (left.is_empty(), right.is_empty()) {
                    (false, false) => 0.5 * (median(&mut left) + median(&mut right)),
                    (false, true) => median(&mut left),
                    (true, false) => median(&mut right),
                    (true, true) => 0.,
                };
                let noise = if flanks.len() >= 3 {
                    let med = median(&mut flanks);
                    let mut devs: Vec<f64> = flanks.iter().map(|&v| (v - med).abs()).collect();
                    1.4826 * median(&mut devs)
                } else {
                    0.
                };
                let obs_area: f64 = self.data[lo..hi].iter().map(|&v| v - baseline).sum();
                let obs_peak = self.data[lo..hi]
                    .iter()
                    .fold(f64::NEG_INFINITY, |acc, &v| acc.max(v - baseline));
                let exp_peak = self.model[lo..hi]
                    .iter()
                    .fold(0_f64, |acc, &v| acc.max(scale * v));
                if obs_peak > 4. * noise && obs_peak >= 0.08 * exp_peak {
                    has_peak = true;
                }
                observed += obs_area.max(0.);
                expected += scale * self.model[lo..hi].iter().sum::<f64>();
            }
            has_peak && expected > 0. && observed >= 0.4 * expected
        };
        let apart = 60. / self.mhz;
        let isolated = |group: &[usize]| {
            group.iter().all(|&i| {
                (0..common.spins.len()).all(|k| {
                    group.contains(&k) || (common.spins[i].ppm - common.spins[k].ppm).abs() > apart
                })
            })
        };
        let resolved: Vec<_> = groups
            .iter()
            .filter(|group| {
                group.iter().all(|&i| support[i] >= 0.4) || (isolated(group) && area(group))
            })
            .collect();
        if resolved.len() < 2 {
            return Ok(None);
        }
        let before = energy(self, scale);
        let local_before: Vec<_> = resolved
            .iter()
            .map(|group| self.local_error(common, group, scale))
            .collect();
        let norm = self.data.iter().map(|&v| v * v).sum::<f64>();
        let shared_error = ((before[0] + before[1]) / norm).sqrt();
        if shared_error < 0.025 {
            return Ok(None);
        }
        let min = (1.3 * self.grid.hz / shared_hz).max(1. / 3.);
        self.width_factors = vec![1.; common.spins.len()];
        let mut sticks = sticks;
        let mut best = initial;
        if seed.len() == common.spins.len() {
            // Start from the measured widths where they already fit better.
            for &members in &resolved {
                for &i in members {
                    self.width_factors[i] = seed[members[0]].clamp(min, 3.);
                }
            }
            let seeded = self.quantum.lines(trial, self.mhz)?;
            let value = self.evaluate_lines(trial, &seeded).0;
            if value < initial {
                best = value;
                sticks = seeded;
            } else {
                self.width_factors.fill(1.);
                trial.clone_from(common);
            }
        } else {
            trial.clone_from(common);
        }
        // Reuse the diagonalization while searching log-widths. Reproject
        // the single nonnegative area scale over the entire trace at each step.
        for step in [0.45_f64, 0.3, 0.2, 0.12, 0.07, 0.035, 0.02, 0.01] {
            for &members in &resolved {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let current = self.width_factors[members[0]];
                let mut choice = current;
                for factor in [(-step).exp(), step.exp()] {
                    let w = (current * factor).clamp(min, 3.);
                    for &i in members {
                        self.width_factors[i] = w;
                    }
                    let (value, _) = self.evaluate_lines(trial, &sticks);
                    if value < best {
                        best = value;
                        choice = w;
                    }
                }
                for &i in members {
                    self.width_factors[i] = choice;
                }
            }
        }
        if best >= initial {
            return Ok(None);
        }
        // The score of the trace barely feels the width of a weak multiplet
        // beside a strong signal, so its penalty on unequal widths decides.
        // A group far from every other site has the samples around its
        // lines to itself: settle its width there, unless the residual of
        // the trace would pay for it through the shared area scale.
        for &members in resolved.iter().filter(|group| isolated(group)) {
            let searched = self.width_factors[members[0]];
            let mut current = searched;
            let scale = self.evaluate_lines(trial, &sticks).1;
            let whole = energy(self, scale);
            let mut least = self.local_error(trial, members, scale);
            for step in [0.2_f64, 0.12, 0.07, 0.035, 0.02, 0.01] {
                for factor in [(-step).exp(), step.exp()] {
                    let w = (current * factor).clamp(min, 3.);
                    for &i in members {
                        self.width_factors[i] = w;
                    }
                    let scale = self.evaluate_lines(trial, &sticks).1;
                    let error = self.local_error(trial, members, scale);
                    if error < least {
                        (least, current) = (error, w);
                    }
                }
                for &i in members {
                    self.width_factors[i] = current;
                }
            }
            let scale = self.evaluate_lines(trial, &sticks).1;
            let settled = energy(self, scale);
            if settled[0] + settled[1] > whole[0] + whole[1] {
                for &i in members {
                    self.width_factors[i] = searched;
                }
            }
        }
        self.polish(trial, cancelled)?;
        let (score, scale) = self.evaluate(trial)?;
        let after = energy(self, scale);
        let error = ((after[0] + after[1]) / norm).sqrt();
        let (narrow, wide) = self
            .width_factors
            .iter()
            .fold((f64::INFINITY, 0_f64), |(lo, hi), &v| {
                (lo.min(v), hi.max(v))
            });
        // The whole trace must improve markedly, or some group within its
        // own windows: a one-proton multiplet beside a tall singlet or an
        // unassigned solvent line cannot move the residual of the trace.
        let whole =
            score < initial - 0.001 && shared_error - error > 0.005 && error < 0.90 * shared_error;
        let own = resolved.iter().zip(&local_before).any(|(group, &was)| {
            let now = self.local_error(trial, group, scale);
            was - now > 0.02 && now < 0.85 * was
        });
        // Both interleaved halves must improve. This is a consistency
        // test against sampling artifacts, not independent validation.
        // Widths settled on a group's own samples owe the trace nothing
        // for being unequal.
        if wide > 1.12 * narrow
            && score - self.unequal_widths(trial) < initial
            && (whole || own)
            && (0..2).all(|i| after[i] < before[i])
            && self.width_groups(trial) == groups
        {
            let hz = self
                .width_factors
                .iter()
                .map(|x| x * trial.linewidth_hz)
                .collect();
            return Ok(Some(GroupWidths {
                hz,
                shared_hz,
                shared_error,
                limited: self
                    .width_factors
                    .iter()
                    .map(|&f| f <= min || f >= 3.)
                    .collect(),
            }));
        }
        Ok(None)
    }
}
