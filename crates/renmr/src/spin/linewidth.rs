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
    fn width_groups(&self, system: &System) -> Vec<Vec<usize>> {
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

    pub(super) fn test_widths(
        &mut self,
        system: &mut System,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<GroupWidths>> {
        let shared_hz = system.linewidth_hz;
        if shared_hz < 1.4 * self.grid.hz || self.peaks.len() < 2 {
            return Ok(None);
        }
        let groups = self.width_groups(system);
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
        let sticks = self.quantum.lines(system, self.mhz)?;
        let (initial, scale) = self.evaluate_lines(system, &sticks);
        let (support, _) = self.line_support(&sticks, scale, |i| self.data[i]);
        // A free width can hide a missing signal by flattening it.
        // Only optimize groups supported in the common-width fit.
        let resolved: Vec<_> = groups
            .iter()
            .filter(|group| group.iter().all(|&i| support[i] >= 0.4))
            .collect();
        if resolved.len() < 2 {
            return Ok(None);
        }
        let before = energy(self, scale);
        let norm = self.data.iter().map(|&v| v * v).sum::<f64>();
        let shared_error = ((before[0] + before[1]) / norm).sqrt();
        if shared_error < 0.025 {
            return Ok(None);
        }
        self.width_factors = vec![1.; system.spins.len()];
        let mut trial = system.clone();
        let mut best = initial;
        // Reuse the diagonalization while searching log-widths. Reproject
        // the single nonnegative area scale over the entire trace at each step.
        let min = (1.3 * self.grid.hz / shared_hz).max(1. / 3.);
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
                    let (value, _) = self.evaluate_lines(&trial, &sticks);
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
        if best < initial - 0.001 {
            self.polish(&mut trial, cancelled)?;
            let (score, scale) = self.evaluate(&trial)?;
            let after = energy(self, scale);
            let error = ((after[0] + after[1]) / norm).sqrt();
            let (narrow, wide) = self
                .width_factors
                .iter()
                .fold((f64::INFINITY, 0_f64), |(lo, hi), &v| {
                    (lo.min(v), hi.max(v))
                });
            // Both interleaved halves must improve. This is a consistency
            // test against sampling artifacts, not independent validation.
            if wide > 1.12 * narrow
                && score < initial - 0.001
                && shared_error - error > 0.005
                && error < 0.90 * shared_error
                && (0..2).all(|i| after[i] < before[i])
                && self.width_groups(&trial) == groups
            {
                let hz = self
                    .width_factors
                    .iter()
                    .map(|x| x * trial.linewidth_hz)
                    .collect();
                *system = trial;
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
        }
        self.width_factors.clear();
        Ok(None)
    }
}
