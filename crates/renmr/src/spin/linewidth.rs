//! Test shared pseudo-Voigt lineshape and separate effective FWHM values
//! without releasing relative integrals. Resolved features may have different
//! effective widths owing to relaxation, exchange, inhomogeneity, unresolved
//! splittings or other model limitations.
use super::{Fit, Line, Parameter, Result, System, Trace};

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct GroupWidths {
    /// Effective FWHM for each site, indexed like System::spins.
    pub hz: Vec<f64>,
    /// Width, Gaussian fraction and full relative residual in the preceding
    /// common-width fit.
    pub shared_hz: f64,
    #[serde(default)]
    pub shared_gaussian_fraction: f64,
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
            super::FitModel::Assignment {
                common_only: true,
                allow_partial: self.partial_start,
                ties: &self.ties,
                excess_peak_ppm: self.excess_peak_ppm,
            },
            &cancelled,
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

    pub(super) fn energy(&self, scale: f64) -> [f64; 2] {
        let mut e = [0.; 2];
        for (i, (&x, &y)) in self.samples().enumerate() {
            e[i % 2] += (x * scale - y).powi(2);
        }
        e
    }

    fn best_width_for_lines(
        &mut self,
        trial: &mut System,
        sticks: &[Line],
        eta: f64,
        w_lo: f64,
        w_hi: f64,
    ) -> (f64, f64) {
        self.gaussian_fraction = eta;
        let mut log_w = trial.linewidth_hz.ln().clamp(w_lo, w_hi);
        trial.linewidth_hz = log_w.exp();
        let (mut best, mut best_scale) = self.evaluate_lines(trial, sticks);
        for step in [0.25_f64, 0.12, 0.06, 0.03, 0.015] {
            let mut chosen = log_w;
            for sign in [-1.0, 1.0] {
                let cand = (log_w + sign * step).clamp(w_lo, w_hi);
                if (cand - log_w).abs() < 1e-12 {
                    continue;
                }
                trial.linewidth_hz = cand.exp();
                let (score, scale) = self.evaluate_lines(trial, sticks);
                if score < best {
                    best = score;
                    best_scale = scale;
                    chosen = cand;
                }
            }
            log_w = chosen;
            trial.linewidth_hz = log_w.exp();
        }
        (best, best_scale)
    }

    pub(super) fn score_finalists(&mut self, finalists: &mut [(System, f64)]) -> Result<()> {
        let saved = std::mem::take(&mut self.width_factors);
        for (alternative, score) in finalists {
            *score = self.score_at_current_lineshape(alternative)?;
        }
        self.width_factors = saved;
        Ok(())
    }

    /// Score a competing assignment under the winner's current pseudo-Voigt
    /// fraction, refitting its common width so a stale Lorentzian FWHM cannot
    /// hide an equally good alternative.
    pub(super) fn score_at_current_lineshape(&mut self, alternative: &System) -> Result<f64> {
        if self.gaussian_fraction == 0.0 {
            return Ok(self.evaluate(alternative)?.0);
        }
        let Some(w_coord) = self
            .coordinates
            .iter()
            .find(|c| matches!(c.parameter, Parameter::Width))
            .copied()
        else {
            return Ok(self.evaluate(alternative)?.0);
        };
        let w_lo = w_coord.lo.max((1.3 * self.grid.hz).ln());
        if !w_lo.is_finite() || w_lo >= w_coord.hi {
            return Ok(self.evaluate(alternative)?.0);
        }
        let sticks = self.quantum.lines(alternative, self.mhz)?;
        let mut trial = alternative.clone();
        let (score, _) = self.best_width_for_lines(
            &mut trial,
            &sticks,
            self.gaussian_fraction,
            w_lo,
            w_coord.hi,
        );
        Ok(score)
    }

    /// Test a shared area-preserving, FWHM-preserving pseudo-Voigt Gaussian
    /// fraction η ∈ [0, 1]. Accepts a nonzero η only when it meaningfully
    /// lowers the robust score and improves both interleaved halves over the
    /// pure Lorentzian fit. When called with an existing nonzero η (after
    /// resolving distinct group widths), allows η to return to 0 if pure
    /// Lorentzian lines now fit as well.
    fn refine_lineshape(
        &mut self,
        system: &mut System,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        if system.linewidth_hz < 1.4 * self.grid.hz || self.peaks.is_empty() {
            return Ok(());
        }
        let Some(w_coord) = self
            .coordinates
            .iter()
            .find(|c| matches!(c.parameter, Parameter::Width))
            .copied()
        else {
            return Ok(());
        };
        let min_factor = self
            .width_factors
            .iter()
            .copied()
            .fold(1.0_f64, f64::min)
            .max(1e-6);
        let w_lo = w_coord.lo.max((1.3 * self.grid.hz / min_factor).ln());
        let w_hi = w_coord.hi;
        if !w_lo.is_finite() || w_lo >= w_hi {
            return Ok(());
        }
        let saved_eta = self.gaussian_fraction;
        let saved_sys = system.clone();
        let (saved_score, saved_e) = if saved_eta > 0.0 {
            let (score, scale) = self.evaluate(&saved_sys)?;
            (score, self.energy(scale))
        } else {
            (f64::INFINITY, [f64::INFINITY; 2])
        };
        let mut lorentz_sys = saved_sys.clone();
        let sticks = self.quantum.lines(&lorentz_sys, self.mhz)?;
        let (lorentz_score, lorentz_scale) = if saved_eta == 0.0 {
            self.gaussian_fraction = 0.0;
            self.evaluate_lines(&lorentz_sys, &sticks)
        } else {
            self.best_width_for_lines(&mut lorentz_sys, &sticks, 0.0, w_lo, w_hi);
            self.polish(&mut lorentz_sys, cancelled)?;
            self.evaluate(&lorentz_sys)?
        };
        let lorentz_e = self.energy(lorentz_scale);
        let sticks = if saved_eta > 0.0 {
            self.quantum.lines(&lorentz_sys, self.mhz)?
        } else {
            sticks
        };

        let mut best_eta = 0.0;
        let mut best_w = lorentz_sys.linewidth_hz;
        let mut best_score = lorentz_score;
        for eta in [0.15_f64, 0.30, 0.45, 0.60, 0.75, 0.90, 1.0] {
            if cancelled() {
                self.gaussian_fraction = saved_eta;
                return Err("Fit cancelled".into());
            }
            let mut cand = lorentz_sys.clone();
            let (score, _) = self.best_width_for_lines(&mut cand, &sticks, eta, w_lo, w_hi);
            if score < best_score {
                best_score = score;
                best_eta = eta;
                best_w = cand.linewidth_hz;
            }
        }
        if best_eta > 0.0 {
            let mut cand = lorentz_sys.clone();
            let mut log_w = best_w.ln().clamp(w_lo, w_hi);
            cand.linewidth_hz = log_w.exp();
            for (d_eta, d_w) in [
                (0.08_f64, 0.04_f64),
                (0.04, 0.02),
                (0.02, 0.01),
                (0.01, 0.005),
            ] {
                if cancelled() {
                    self.gaussian_fraction = saved_eta;
                    return Err("Fit cancelled".into());
                }
                let base_eta = best_eta;
                for sign in [-1.0, 1.0] {
                    let eta = (base_eta + sign * d_eta).clamp(0.0, 1.0);
                    if (eta - best_eta).abs() < 1e-12 {
                        continue;
                    }
                    self.gaussian_fraction = eta;
                    let (score, _) = self.evaluate_lines(&cand, &sticks);
                    if score < best_score {
                        best_score = score;
                        best_eta = eta;
                    }
                }
                self.gaussian_fraction = best_eta;
                let base_w = log_w;
                for sign in [-1.0, 1.0] {
                    let w = (base_w + sign * d_w).clamp(w_lo, w_hi);
                    if (w - log_w).abs() < 1e-12 {
                        continue;
                    }
                    cand.linewidth_hz = w.exp();
                    let (score, _) = self.evaluate_lines(&cand, &sticks);
                    if score < best_score {
                        best_score = score;
                        log_w = w;
                    }
                }
                cand.linewidth_hz = log_w.exp();
            }
            best_w = log_w.exp();
        }
        let saved_ok = saved_eta >= 0.05
            && saved_score < lorentz_score - 5e-4
            && saved_e[0] < lorentz_e[0]
            && saved_e[1] < lorentz_e[1];
        if best_eta < 0.05 {
            if saved_ok {
                self.gaussian_fraction = saved_eta;
                *system = saved_sys;
                return Ok(());
            }
            self.gaussian_fraction = 0.0;
            *system = if saved_eta > 0.0 {
                lorentz_sys
            } else {
                saved_sys
            };
            return Ok(());
        }
        let mut trial = lorentz_sys.clone();
        trial.linewidth_hz = best_w;
        self.gaussian_fraction = best_eta;
        self.polish(&mut trial, cancelled)?;
        let (after_score, after_scale) = self.evaluate(&trial)?;
        let after_e = self.energy(after_scale);
        let accepted = after_score < lorentz_score - 5e-4
            && after_e[0] < lorentz_e[0]
            && after_e[1] < lorentz_e[1];
        if accepted {
            if saved_ok && after_score >= saved_score {
                self.gaussian_fraction = saved_eta;
                *system = saved_sys;
            } else {
                *system = trial;
                self.gaussian_fraction = best_eta;
            }
        } else if saved_ok {
            self.gaussian_fraction = saved_eta;
            *system = saved_sys;
        } else {
            self.gaussian_fraction = 0.0;
            *system = if saved_eta > 0.0 {
                lorentz_sys
            } else {
                saved_sys
            };
        }
        Ok(())
    }

    /// Test separate widths by group. Any starting factors measured from
    /// resolved multiplets are refined, and dropped again if the test fails:
    /// the system then returns to its best fit under the common width.
    pub(super) fn test_widths(
        &mut self,
        system: &mut System,
        variable: bool,
        observations: Option<Vec<f64>>,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<GroupWidths>> {
        let seed = std::mem::take(&mut self.width_factors);
        let mut common = system.clone();
        if !seed.is_empty() {
            self.polish(&mut common, cancelled)?;
        }
        self.refine_lineshape(&mut common, cancelled)?;
        // A remote, unmodeled peak can swamp the lineshape evidence. Only
        // restore it once the common width and Gaussian fraction have been
        // chosen. GroupWidths.shared_error and all fit diagnostics use every
        // sample, including the remote peak.
        if let Some(data) = observations {
            self.data = data;
            self.unweighted_blank = self.data.iter().copied().map(super::loss).sum();
            self.blank = self.unweighted_blank;
        }
        if !variable {
            *system = common;
            return Ok(None);
        }
        let common_gaussian = self.gaussian_fraction;
        let mut trial = system.clone();
        let widths = self.group_widths(&common, &mut trial, seed, cancelled)?;
        if widths.is_none() {
            self.width_factors.clear();
            self.gaussian_fraction = common_gaussian;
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
        let common_gaussian = self.gaussian_fraction;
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
        // Isolated uncoupled singlets (e.g. bridging hydrides, broad OH/NH)
        // may exceed the 3x width ceiling up to 8x ONLY when both:
        //   (1) their baseline-subtracted area in ±25 Hz accounts for at least
        //       80% of expected stoichiometric intensity (preventing an
        //       attenuated/missing line from smearing out to hide missing area),
        //   (2) their empirical half-height width genuinely exceeds 2.7x base
        //       width, bounding the ceiling near 1.25x the measured FWHM.
        // Coupled or crowded groups always keep the 3x ceiling.
        let uncoupled = |i: usize| !common.couplings.iter().any(|j| j.a == i || j.b == i);
        let wide_half = (25. / self.grid.hz).round() as usize;
        let flank_len = (15. / self.grid.hz).round() as usize;
        let isolated_singlet_cap = |site: usize| -> f64 {
            let center = self.grid.index(common.spins[site].ppm).round().max(0.) as usize;
            let lo = center.saturating_sub(wide_half);
            let hi = (center + wide_half + 1).min(self.data.len());
            if hi <= lo + 4 {
                return 3.0;
            }
            let mut left: Vec<f64> = self.data[lo.saturating_sub(flank_len)..lo].to_vec();
            let mut right: Vec<f64> = self.data[hi..(hi + flank_len).min(self.data.len())].to_vec();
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
            let core_lo = center.saturating_sub(half).max(lo);
            let core_hi = (center + half + 1).min(hi);
            if core_hi <= core_lo {
                return 3.0;
            }
            let (mut apex, mut obs_peak) = (core_lo, f64::NEG_INFINITY);
            for k in core_lo..core_hi {
                let v = self.data[k] - baseline;
                if v > obs_peak {
                    obs_peak = v;
                    apex = k;
                }
            }
            if obs_peak <= 4. * noise || obs_peak <= 0. {
                return 3.0;
            }
            let half_max = 0.5 * obs_peak;
            let mut l = apex;
            while l > lo && self.data[l] - baseline > half_max {
                l -= 1;
            }
            let mut r = apex;
            while r + 1 < hi && self.data[r] - baseline > half_max {
                r += 1;
            }
            if l == lo || r + 1 >= hi || l == apex || r == apex {
                return 3.0;
            }
            let vl0 = self.data[l] - baseline;
            let vl1 = self.data[l + 1] - baseline;
            let xl = if (vl1 - vl0).abs() > 1e-12 {
                l as f64 + ((half_max - vl0) / (vl1 - vl0)).clamp(0.0, 1.0)
            } else {
                l as f64
            };
            let vr0 = self.data[r] - baseline;
            let vr1 = self.data[r - 1] - baseline;
            let xr = if (vr1 - vr0).abs() > 1e-12 {
                r as f64 - ((half_max - vr0) / (vr1 - vr0)).clamp(0.0, 1.0)
            } else {
                r as f64
            };
            let measured_fwhm = (xr - xl).max(0.0) * self.grid.hz;
            let obs_area: f64 = self.data[lo..hi].iter().map(|&v| v - baseline).sum();
            let exp_area = scale * self.model[lo..hi].iter().sum::<f64>();
            if exp_area > 0. && obs_area >= 0.80 * exp_area && measured_fwhm > 2.7 * shared_hz {
                (1.25 * measured_fwhm / shared_hz).clamp(3.0, 8.0)
            } else {
                3.0
            }
        };
        let group_caps: Vec<f64> = groups
            .iter()
            .map(|group| {
                if isolated(group) && group.len() == 1 && uncoupled(group[0]) {
                    isolated_singlet_cap(group[0])
                } else {
                    3.0
                }
            })
            .collect();
        let cap_for = |group: &[usize]| -> f64 {
            groups
                .iter()
                .zip(&group_caps)
                .find(|(g, _)| g.as_slice() == group)
                .map_or(3.0, |(_, &c)| c)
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
        let before = self.energy(scale);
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
                let hi = cap_for(members);
                for &i in members {
                    self.width_factors[i] = seed[members[0]].clamp(min, hi);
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
        let sweep_widths = |trace: &mut Self,
                            trial: &System,
                            sticks: &[Line],
                            best: &mut f64,
                            floor: f64,
                            steps: &[f64]|
         -> Result<()> {
            // Reuse the diagonalization while searching log-widths. Reproject
            // the single nonnegative area scale over the entire trace at each step.
            for &step in steps {
                for &members in &resolved {
                    if cancelled() {
                        return Err("Fit cancelled".into());
                    }
                    let hi = cap_for(members);
                    let lo = floor.min(hi);
                    let current = trace.width_factors[members[0]];
                    let mut choice = current;
                    for factor in [(-step).exp(), step.exp()] {
                        let w = (current * factor).clamp(lo, hi);
                        for &i in members {
                            trace.width_factors[i] = w;
                        }
                        let (value, _) = trace.evaluate_lines(trial, sticks);
                        if value < *best {
                            *best = value;
                            choice = w;
                        }
                    }
                    for &i in members {
                        trace.width_factors[i] = choice;
                    }
                }
            }
            Ok(())
        };
        let settle_isolated =
            |trace: &mut Self, trial: &System, sticks: &[Line], floor: f64| -> Result<()> {
                // The score of the trace barely feels the width of a weak multiplet
                // beside a strong signal, so its penalty on unequal widths decides.
                // A group far from every other site has the samples around its
                // lines to itself: settle its width there, unless the residual of
                // the trace would pay for it through the shared area scale.
                for &members in resolved.iter().filter(|group| isolated(group)) {
                    let hi = cap_for(members);
                    let lo = floor.min(hi);
                    let searched = trace.width_factors[members[0]];
                    let mut current = searched;
                    let scale = trace.evaluate_lines(trial, sticks).1;
                    let whole = trace.energy(scale);
                    let mut least = trace.local_error(trial, members, scale);
                    for step in [0.9_f64, 0.5, 0.3, 0.2, 0.12, 0.07, 0.035, 0.02, 0.01] {
                        if cancelled() {
                            return Err("Fit cancelled".into());
                        }
                        for factor in [(-step).exp(), step.exp()] {
                            let w = (current * factor).clamp(lo, hi);
                            for &i in members {
                                trace.width_factors[i] = w;
                            }
                            let scale = trace.evaluate_lines(trial, sticks).1;
                            let error = trace.local_error(trial, members, scale);
                            if error < least {
                                (least, current) = (error, w);
                            }
                        }
                        for &i in members {
                            trace.width_factors[i] = current;
                        }
                    }
                    let scale = trace.evaluate_lines(trial, sticks).1;
                    let settled = trace.energy(scale);
                    if settled[0] + settled[1] > whole[0] + whole[1] {
                        for &i in members {
                            trace.width_factors[i] = searched;
                        }
                    }
                }
                Ok(())
            };
        let mut active_min = (1.3 * self.grid.hz / trial.linewidth_hz).max(1. / 3.);
        sweep_widths(
            self,
            trial,
            &sticks,
            &mut best,
            active_min,
            &[0.6_f64, 0.4, 0.25, 0.15, 0.08, 0.04, 0.02, 0.01],
        )?;
        settle_isolated(self, trial, &sticks, active_min)?;
        if best >= initial && self.width_factors.iter().all(|&f| (f - 1.).abs() < 1e-12) {
            return Ok(None);
        }
        self.polish(trial, cancelled)?;
        // Re-check shared pseudo-Voigt mixing once distinct widths are settled
        // so width heterogeneity does not bias η (and η can drop back to 0 on
        // pure Lorentzian traces).
        self.refine_lineshape(trial, cancelled)?;
        if (self.gaussian_fraction - common_gaussian).abs() > 0.04 {
            active_min = (1.3 * self.grid.hz / trial.linewidth_hz).max(1. / 3.);
            let updated_sticks = self.quantum.lines(trial, self.mhz)?;
            let mut refined_best = self.evaluate_lines(trial, &updated_sticks).0;
            sweep_widths(
                self,
                trial,
                &updated_sticks,
                &mut refined_best,
                active_min,
                &[0.25_f64, 0.12, 0.06, 0.03, 0.015],
            )?;
            settle_isolated(self, trial, &updated_sticks, active_min)?;
            self.polish(trial, cancelled)?;
        }
        let (score, scale) = self.evaluate(trial)?;
        let after = self.energy(scale);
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
            let mut site_cap = vec![3.; common.spins.len()];
            for &members in &resolved {
                let hi = cap_for(members);
                for &i in members {
                    site_cap[i] = hi;
                }
            }
            let hz = self
                .width_factors
                .iter()
                .map(|x| x * trial.linewidth_hz)
                .collect();
            return Ok(Some(GroupWidths {
                hz,
                shared_hz,
                shared_gaussian_fraction: common_gaussian,
                shared_error,
                limited: self
                    .width_factors
                    .iter()
                    .zip(&site_cap)
                    .map(|(&f, &hi)| f <= active_min.min(hi) || f >= hi)
                    .collect(),
            }));
        }
        Ok(None)
    }
}
