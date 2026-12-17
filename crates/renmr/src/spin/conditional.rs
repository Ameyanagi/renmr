//! Conditional refinement of the coupled spectrum at the fitted linewidths.
//! An isolated 15H singlet can otherwise outweigh an entire 1H network in
//! both the amplitude estimate and the normal equations.
use super::{CLOSE_SCORE, Grid, Line, Parameter, Result, System, Trace, envelope_scale, loss};

impl Trace<'_> {
    pub(super) fn refine_coupled_signal(
        &mut self,
        initial: &System,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<System>> {
        if initial.couplings.is_empty()
            || (initial.spins.len() == 2 && initial.spins.iter().all(|s| s.count == 1))
            || self.coordinates.len() > 64
            || self.grid.hz > initial.linewidth_hz
        {
            return Ok(None);
        }
        let lines = self.quantum.lines(initial, self.mhz)?;
        let (score, scale) = self.evaluate_lines(initial, &lines);
        let before = self.energy(scale);
        let loss_before = score - self.penalty(initial);
        let (support, _) = self.line_support(&lines, scale, |k| self.data[k]);
        let groups = self.width_groups(initial);
        let isolated: Vec<_> = self
            .quantum
            .isolated
            .iter()
            .copied()
            .filter(|&i| support[i] >= 0.7 && groups.iter().any(|g| g.as_slice() == [i]))
            .collect();

        // Fit each separated singlet to its own samples with the other sites
        // held fixed. The FWHM comes from the preceding width fit. Its area is
        // constrained by the common scale, even for a 15H or 9H singlet.
        let mut seed = initial.clone();
        for &i in &isolated {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let Some(&coord) = self
                .coordinates
                .iter()
                .find(|c| matches!(c.parameter, Parameter::Shift(k) if k == i))
            else {
                continue;
            };
            let center = self.grid.index(initial.spins[i].ppm);
            let width = initial.linewidth_hz * self.width_factors.get(i).copied().unwrap_or(1.);
            let radius = (4. * width / self.grid.hz).ceil();
            let span =
                (center - radius) as usize..((center + radius + 1.) as usize).min(self.data.len());
            let grid = Grid {
                start: self.grid.start + self.grid.step * span.start as f64,
                ..self.grid
            };
            let mut profile = vec![0.; span.len()];
            let render = |ppm: f64, out: &mut [f64]| {
                let line = Line {
                    spin: i,
                    ppm,
                    intensity: initial.spins[i].nuclei() as f64,
                };
                grid.render_voigt(&[line], width, &[], self.gaussian_fraction, out);
            };
            let mut x = initial.spins[i].ppm;
            render(x, &mut profile);
            let clean: Vec<_> = span
                .zip(&profile)
                .map(|(k, &v)| self.data[k] - scale * (self.model[k] - v))
                .collect();
            let mut cost = |ppm| {
                render(ppm, &mut profile);
                clean
                    .iter()
                    .zip(&profile)
                    .map(|(y, v)| loss(y - scale * v))
                    .sum::<f64>()
            };
            let mut best = cost(x);
            for fraction in [0.25, 0.10, 0.04, 0.015, 0.005] {
                let step = fraction * width / self.mhz;
                for trial in [x - step, x + step] {
                    if trial < coord.lo || trial > coord.hi {
                        continue;
                    }
                    let value = cost(trial);
                    if value < best {
                        best = value;
                        x = trial;
                    }
                }
            }
            self.assign_param(coord.parameter, &mut seed, x);
        }

        // An overlapping multiplet or the weak septet of an isopropyl
        // group can lock onto the adjacent lobe. Test a move by one
        // splitting before jointly polishing centers and shared J values.
        let mut jumps = Vec::new();
        let mut profile = vec![0.; self.model.len()];
        let labels = initial.component_labels();
        for &coord in &self.coordinates {
            let Parameter::Shift(i) = coord.parameter else {
                continue;
            };
            let site = &initial.spins[i];
            if site.count != 1
                || self.quantum.isolated.contains(&i)
                || self.shift_members(i).len() != 1
                || !(initial.spins.iter().enumerate().any(|(k, other)| {
                    labels[k] != labels[i] && (other.ppm - site.ppm).abs() * self.mhz < 24.
                }) || initial.couplings.iter().any(|j| {
                    j.a == i && initial.spins[j.b].count >= 2
                        || j.b == i && initial.spins[j.a].count >= 2
                }))
            {
                continue;
            }
            let width = initial.linewidth_hz * self.width_factors.get(i).copied().unwrap_or(1.);
            let mut js: Vec<_> = initial
                .couplings
                .iter()
                .filter(|j| j.a == i || j.b == i)
                .map(|j| j.hz.abs())
                .filter(|&v| v > 2. * width)
                .collect();
            if js.is_empty() {
                continue;
            }
            js.sort_by(|a, b| b.total_cmp(a));
            let local: Vec<_> = lines.iter().copied().filter(|l| l.spin == i).collect();
            self.grid.render_voigt(
                &local,
                initial.linewidth_hz,
                &self.width_factors,
                self.gaussian_fraction,
                &mut profile,
            );
            let center = self.grid.index(site.ppm);
            let bound = |v: f64| (v.round() as usize).min(profile.len());
            let span = bound(center - 20. / self.grid.hz)..bound(center + 20. / self.grid.hz);
            let norm = profile[span.clone()]
                .iter()
                .map(|x| (x * scale).powi(2))
                .sum::<f64>();
            let error = span
                .clone()
                .map(|k| (self.data[k] - scale * self.model[k]).powi(2))
                .sum::<f64>();
            if norm <= 0. || error < 0.04 * norm {
                continue;
            }
            let apex = profile[span.clone()].iter().copied().fold(0., f64::max) * scale;
            let correlation = |lag: isize| {
                span.clone()
                    .filter_map(|k| {
                        let t = k.checked_add_signed(lag)?;
                        let y = self.data.get(t)? + scale * (profile[t] - self.model[t]);
                        Some(profile[k] * scale * y.clamp(-1.5 * apex, 1.5 * apex))
                    })
                    .sum::<f64>()
                    / norm
            };
            let base = correlation(0);
            let gap =
                (js[0].midpoint(*js.get(1).unwrap_or(&js[0])) / self.grid.hz).round() as isize;
            let tolerance = (width / self.grid.hz).round() as isize;
            for sign in [-1, 1] {
                let (lag, similarity) = (sign * gap - tolerance..=sign * gap + tolerance)
                    .map(|lag| (lag, correlation(lag)))
                    .max_by(|a, b| a.1.total_cmp(&b.1))
                    .unwrap();
                let x = site.ppm + lag as f64 * self.grid.step;
                if similarity >= 0.5
                    && similarity >= base - 0.3
                    && (coord.lo..=coord.hi).contains(&x)
                {
                    jumps.push((similarity - base, i, x));
                }
            }
        }
        jumps.sort_by(|a, b| b.0.total_cmp(&a.0));
        let original = self.coordinates.clone();
        let singlets = self.quantum.isolated.clone();
        let data = self.data.clone();
        let mut candidates = Vec::new();
        if isolated
            .iter()
            .any(|&i| seed.spins[i].ppm != initial.spins[i].ppm)
        {
            candidates.push(seed.clone());
        }
        if !isolated.is_empty() {
            let fixed: Vec<_> = isolated
                .iter()
                .map(|&i| Line {
                    spin: i,
                    ppm: seed.spins[i].ppm,
                    intensity: seed.spins[i].nuclei() as f64,
                })
                .collect();
            self.grid.render_voigt(
                &fixed,
                seed.linewidth_hz,
                &self.width_factors,
                self.gaussian_fraction,
                &mut profile,
            );
            for (y, x) in self.data.iter_mut().zip(profile) {
                *y -= scale * x;
            }
            self.quantum.isolated.retain(|i| !isolated.contains(i));
        }
        self.sample_scale = envelope_scale(&self.data, self.grid.hz);
        self.blank = self
            .data
            .iter()
            .zip(&self.sample_scale)
            .map(|(y, s)| loss(y * s))
            .sum();
        self.coordinates.retain(|c| match c.parameter {
            Parameter::Shift(i) => !isolated.contains(&i),
            Parameter::Coupling(_) => true,
            Parameter::Width => false,
        });
        // The prior should steer assignment, but can pin a weak multiplet
        // even when both of its splittings are resolved. Relax only J during
        // proposal generation. The original bounds and all ties still apply.
        for c in &mut self.coordinates {
            if matches!(c.parameter, Parameter::Coupling(_)) {
                c.penalty *= 0.1;
            }
        }
        let free = self.coordinates.clone();
        if self.blank > 0. {
            let baseline = self.evaluate(&seed)?.0;
            // A large apparent J can pin both centers to the wrong lobes.
            // If its prior also allows a weak coupling, shrink it to one
            // linewidth. Keep one lobe at each end in place, then let the
            // other couplings in that component settle together.
            let mut folds = Vec::new();
            if !self.quantum.is_clustered() {
                for coord in &free {
                    let Parameter::Coupling(k) = coord.parameter else {
                        continue;
                    };
                    let j = &seed.couplings[k];
                    let label = labels[j.a];
                    if self.ties.coupling_groups[k].len() != 1
                        || j.hz.abs() < 3. * seed.linewidth_hz
                        || !(coord.lo..=coord.hi).contains(&0.)
                        || labels.iter().filter(|&&l| l == label).count() > 6
                        || [j.a, j.b].iter().any(|&i| {
                            seed.spins[i].nuclei() != 1
                                || !super::free(&self.prior.spins[i])
                                || self.shift_members(i).len() != 1
                        })
                    {
                        continue;
                    }
                    if cancelled() {
                        return Err("Fit cancelled".into());
                    }
                    let weak = j.hz.signum() * seed.linewidth_hz;
                    let delta = (j.hz - weak) * 0.5 / self.mhz;
                    for (u, v) in [(-1., 1.), (1., -1.), (1., 1.), (-1., -1.)] {
                        let mut trial = seed.clone();
                        trial.couplings[k].hz = weak;
                        for (i, dx) in [(j.a, u * delta), (j.b, v * delta)] {
                            let prior = &self.prior.spins[i];
                            let shift = &mut trial.spins[i].ppm;
                            *shift = (*shift + dx).clamp(
                                prior.ppm - 3.5 * prior.sigma_ppm,
                                prior.ppm + 3.5 * prior.sigma_ppm,
                            );
                        }
                        let misfit = self.evaluate(&trial)?.0 - self.penalty(&trial);
                        folds.push((misfit, label, trial));
                    }
                }
            }
            folds.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (_, label, mut trial) in folds.into_iter().take(2) {
                self.coordinates.retain(|c| match c.parameter {
                    Parameter::Shift(i) => labels[i] == label,
                    Parameter::Coupling(k) => labels[seed.couplings[k].a] == label,
                    Parameter::Width => false,
                });
                self.polish(&mut trial, cancelled)?;
                self.coordinates.clone_from(&free);
                candidates.push(trial);
            }
            for jump in std::iter::once(None).chain(jumps.into_iter().take(2).map(Some)) {
                let mut trial = seed.clone();
                if let Some((_, i, ppm)) = jump {
                    trial.spins[i].ppm = ppm;
                    let near = |k: usize| {
                        (initial.spins[k].ppm - initial.spins[i].ppm).abs() * self.mhz < 24.
                    };
                    self.coordinates.retain(|c| match c.parameter {
                        Parameter::Shift(k) => near(k),
                        Parameter::Coupling(k) => {
                            let j = &initial.couplings[k];
                            near(j.a) || near(j.b)
                        }
                        Parameter::Width => false,
                    });
                    self.polish(&mut trial, cancelled)?;
                    self.coordinates.clone_from(&free);
                }
                self.polish(&mut trial, cancelled)?;
                if self.evaluate(&trial)?.0 < baseline {
                    candidates.push(trial);
                }
            }
        }
        self.data = data;
        self.quantum.isolated = singlets;
        self.coordinates = original;
        self.sample_scale.fill(1.);
        self.blank = self.unweighted_blank;

        // Recombine every site on the original samples with one amplitude.
        // Require better Huber loss and lower squared residual on both sample
        // parities. Keep the original model when the prior cost drifts far.
        let mut best = None;
        let mut energy = before;
        for trial in candidates {
            if !self.width_factors.is_empty() && self.width_groups(&trial) != groups {
                continue;
            }
            let sticks = self.quantum.lines(&trial, self.mhz)?;
            let (cost, amplitude) = self.evaluate_lines(&trial, &sticks);
            let after = self.energy(amplitude);
            if cost >= score + 0.5 * CLOSE_SCORE
                || cost - self.penalty(&trial) >= loss_before
                || after[0] >= energy[0]
                || after[1] >= energy[1]
            {
                continue;
            }
            let (new_support, _) = self.line_support(&sticks, amplitude, |k| self.data[k]);
            if new_support
                .iter()
                .zip(&support)
                .any(|(&a, &b)| a < 0.4 && b >= 0.4)
            {
                continue;
            }
            energy = after;
            best = Some(trial);
        }
        Ok(best)
    }
}
