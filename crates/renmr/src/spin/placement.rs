//! Additional whole-structure starts using the available integrated signal.
//! Peak heights alone can place several unrelated groups on one sharp methyl.
//! During placement each proposed site spends part of the observed area.
//! The experiments may be nonquantitative. These guesses compete with the
//! height-based starts under exactly the same quantum objective.
use super::{Parameter, Result, System, Trace, free, regions::Region, seed_template, splittings};

struct Profile {
    weight: Vec<f64>,
    radius: isize,
}

impl Profile {
    fn at(&self, center: isize, len: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let left = center - self.radius;
        self.weight.iter().enumerate().filter_map(move |(j, &w)| {
            let k = (left + j as isize) as usize;
            (k < len).then_some((k, w))
        })
    }
}

impl Trace<'_> {
    pub(super) fn area_start(
        &self,
        resolution: f64,
        fraction: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<System> {
        // Use a coarse Hz grid, independent of acquisition zero filling.
        let stride = (0.5 / self.grid.hz).round().max(1.) as usize;
        let bin = stride as f64 * self.grid.hz;
        let sigma = resolution / bin;
        let blur = (3. * sigma).ceil() as isize;
        let kernel = |d: f64| (-0.5 * (d / sigma).powi(2)).exp();
        let weights: Vec<_> = (-blur..=blur).map(|d| kernel(d as f64)).collect();
        let mut remaining = vec![0.; self.data.len().div_ceil(stride)];
        let len = remaining.len();
        // Limit accumulated baseline noise to neighborhoods of measured
        // peaks, including all wings and interleaved lines in these bands.
        let mut valid = vec![false; len];
        let margin = (15. / bin).ceil() as usize;
        for &point in &self.peaks {
            let c = point / stride;
            valid[c.saturating_sub(margin)..(c + margin + 1).min(len)].fill(true);
        }
        for (i, chunk) in self
            .data
            .chunks(stride)
            .enumerate()
            .filter(|(i, _)| valid[*i])
        {
            let area = chunk.iter().sum::<f64>().max(0.);
            for (j, &w) in weights.iter().enumerate() {
                let k = (i as isize + j as isize - blur) as usize;
                if k < len {
                    remaining[k] += w * area;
                }
            }
        }
        let mut model = self.prior.clone();
        let hydrogens = model.spins.iter().map(|s| s.nuclei()).sum::<usize>() as f64;
        let midpoint = 0.5 * (stride - 1) as f64;
        let at = |p: f64| (self.grid.index(p) - midpoint) / stride as f64;
        let bin_ppm =
            |k: usize| self.grid.start + (k as f64 * stride as f64 + midpoint) * self.grid.step;
        // Calibrate area-per-1H only from bins inside the union of all spins' prior
        // windows so distant solvent peaks (e.g. CHCl3 at 7.26 ppm in an aliphatic
        // molecule) never inflate the 1H area unit. Exclude the TMS reference window
        // (|ppm| < 0.08) unless a spin's prior center sits near 0 ppm (−0.5..=0.35),
        // so distant hydrides (e.g. −12 ppm) never expose TMS to alkyl sites.
        let has_upfield_site = self
            .prior
            .spins
            .iter()
            .any(|s| (-0.5..=0.35).contains(&s.ppm));
        let mut in_band = vec![false; len];
        for s in &self.prior.spins {
            let prior = at(s.ppm);
            let half = if free(s) {
                3.5 * s.sigma_ppm * self.mhz / bin
            } else {
                20. / bin
            };
            let lo = (prior - half).ceil().max(0.) as usize;
            let hi = ((prior + half).floor().max(-1.) as isize + 1).clamp(0, len as isize) as usize;
            if lo < hi {
                in_band[lo..hi].fill(true);
            }
        }
        let band_area: f64 = remaining
            .iter()
            .enumerate()
            .filter(|&(k, _)| in_band[k] && (has_upfield_site || bin_ppm(k).abs() >= 0.08))
            .map(|(_, &v)| v)
            .sum();
        let total_area = if band_area > 0. {
            band_area
        } else {
            remaining.iter().sum::<f64>()
        };
        let unit = total_area * fraction / hydrogens;
        if unit == 0. {
            return Ok(model);
        }
        for x in &mut remaining {
            *x /= unit;
        }
        let mut templates = Vec::new();
        for (i, s) in model.spins.iter().enumerate() {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let sticks = seed_template(&model, i, self.mhz);
            let distance = |p: f64| (p - s.ppm) / (self.grid.step * stride as f64);
            let range = sticks
                .iter()
                .map(|l| distance(l.ppm).abs())
                .fold(0., f64::max);
            let radius = (range.ceil() as isize + blur).min(len as isize);
            let mut weight = vec![0.; (2 * radius + 1) as usize];
            for l in sticks {
                let x = distance(l.ppm);
                for t in -blur..=blur {
                    let j = x.round() as isize + t;
                    if j.abs() <= radius {
                        weight[(j + radius) as usize] += l.intensity * kernel(j as f64 - x);
                    }
                }
            }
            let sum = weight.iter().sum::<f64>();
            if sum <= 0. {
                return Ok(model);
            }
            for value in &mut weight {
                *value *= s.nuclei() as f64 / sum;
            }
            let peak = weight.iter().copied().fold(0., f64::max);
            templates.push((i, Profile { weight, radius }, peak));
        }
        // Place the most constrained and/or intense groups first. Revisit
        // them once after the weaker groups have had their own opportunity.
        templates.sort_by(|a, b| {
            let sa = &model.spins[a.0];
            let sb = &model.spins[b.0];
            free(sa)
                .cmp(&free(sb))
                .then_with(|| (b.2 / sb.sigma_ppm).total_cmp(&(a.2 / sa.sigma_ppm)))
        });
        let mut assigned = vec![None; model.spins.len()];
        for _ in 0..2 {
            for (i, profile, _) in &templates {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let s = &self.prior.spins[*i];
                if let Some(last) = assigned[*i] {
                    if !free(s) {
                        continue;
                    }
                    for (k, w) in profile.at(last, len) {
                        remaining[k] += w;
                    }
                }
                let prior = at(s.ppm);
                let mut center = prior.round() as isize;
                if free(s) {
                    let sd = s.sigma_ppm * self.mhz / bin;
                    let lo = (prior - 3.5 * sd).ceil() as usize;
                    let hi = ((prior + 3.5 * sd).floor() as usize + 1).min(len);
                    let mut best = f64::NEG_INFINITY;
                    for c in lo..hi {
                        if remaining[c] <= 0. && !valid[c] {
                            continue;
                        }
                        // Overlap of positive mass is bounded by nH. A very
                        // tall contaminant can never pay for missing lines.
                        let overlap = profile
                            .at(c as isize, len)
                            .map(|(k, w)| remaining[k].max(0.).min(w))
                            .sum::<f64>();
                        let score =
                            overlap / s.nuclei() as f64 - 0.06 * ((c as f64 - prior) / sd).powi(2);
                        if score > best {
                            center = c as isize;
                            best = score;
                        }
                    }
                    if best > 0. {
                        model.spins[*i].ppm = self.grid.start
                            + (center as f64 * stride as f64 + midpoint) * self.grid.step;
                    } else {
                        center = prior.round() as isize;
                        model.spins[*i].ppm = s.ppm;
                    }
                }
                assigned[*i] = Some(center);
                for (k, w) in profile.at(center, len) {
                    remaining[k] -= w;
                }
            }
        }
        Ok(model)
    }

    // A single shift step cannot cross the loss barrier when the destination
    // peak is already occupied. Exchange two free, equal-count shifts while
    // keeping their coupling networks, atom identities and prior bounds fixed.
    // Up to three improving rounds on at most 16 sites each test at most 120 pairs.
    pub(super) fn exchange(
        &mut self,
        system: &System,
        score: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64)>> {
        if system.spins.len() > 16 || system.couplings.is_empty() {
            return Ok(None);
        }
        let mut best = score;
        let mut proposal = None;
        for (i, a) in self.prior.spins.iter().enumerate() {
            for (j, b) in self.prior.spins[..i].iter().enumerate() {
                let x = system.spins[i].ppm;
                let y = system.spins[j].ppm;
                if !free(a)
                    || !free(b)
                    || a.count != b.count
                    || a.copies != b.copies
                    || (y - a.ppm).abs() > 3.5 * a.sigma_ppm
                    || (x - b.ppm).abs() > 3.5 * b.sigma_ppm
                {
                    continue;
                }
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let mut trial = system.clone();
                trial.spins[i].ppm = y;
                trial.spins[j].ppm = x;
                let value = self.evaluate(&trial)?.0;
                if value < best && score - value > 1e-6 {
                    best = value;
                    proposal = Some((trial, value));
                }
            }
        }
        Ok(proposal)
    }

    // Matching the lines of a multiplet has many local minima in the shift and
    // J that small steps cannot leave. Read each resolved one-proton multiplet
    // with up to three single-proton partners as a first-order pattern, then
    // try its center and every attribution of its splittings to the site's
    // couplings. The exact objective decides, and later refines, each trial.
    pub(super) fn match_multiplets(
        &mut self,
        system: &System,
        score: f64,
        regions: &[Region],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64)>> {
        // Measured splittings are observations. Compare patterns on the
        // misfit alone, so that sites sharing a neighbor can leave their
        // priors one after another. The caller keeps the result only if the
        // exact objective improves.
        let mut current = system.clone();
        let mut found = None;
        let mut best = score - self.penalty(system);
        // A second pass revisits sites whose neighbors changed after them.
        for _ in 0..2 {
            let before = best;
            for (s, prior) in self.prior.spins.iter().enumerate() {
                let edges: Vec<_> = self
                    .coordinates
                    .iter()
                    .filter_map(|c| match c.parameter {
                        Parameter::Coupling(k) => {
                            let j = &system.couplings[k];
                            (j.a == s || j.b == s).then(|| (*c, k, j.a + j.b - s))
                        }
                        _ => None,
                    })
                    .collect();
                let degree = system.couplings.iter().filter(|j| j.a == s || j.b == s);
                if !free(prior)
                    || prior.count != 1
                    || !(1..=3).contains(&edges.len())
                    || degree.count() != edges.len()
                    || edges.iter().any(|e| system.spins[e.2].count != 1)
                {
                    continue;
                }
                let span = |r: &Region| {
                    let ppm = r.peaks.iter().map(|p| p.0);
                    let margin = 3. / self.mhz;
                    ppm.clone().fold(f64::INFINITY, f64::min) - margin
                        ..=ppm.fold(f64::NEG_INFINITY, f64::max) + margin
                };
                // Other sites in the same envelope make its line pattern ambiguous.
                let Some(region) = regions.iter().find(|r| {
                    let span = span(r);
                    (0..current.spins.len())
                        .all(|i| span.contains(&current.spins[i].ppm) == (i == s))
                }) else {
                    continue;
                };
                let center = region.center.clamp(
                    prior.ppm - 3.5 * prior.sigma_ppm,
                    prior.ppm + 3.5 * prior.sigma_ppm,
                );
                let pattern =
                    splittings::proposals(&region.peaks, self.mhz, edges.len(), region.width);
                let mut trials = Vec::new();
                for guess in &pattern.guesses {
                    if cancelled() {
                        return Err("Fit cancelled".into());
                    }
                    // Rotations and one exchange give every order of up to three.
                    for turn in 0..2 * edges.len() {
                        let mut trial = current.clone();
                        trial.spins[s].ppm = center;
                        let mut inside = true;
                        for (i, (c, k, _)) in edges.iter().enumerate() {
                            let n = edges.len();
                            let pick = if turn < n {
                                (i + turn) % n
                            } else {
                                (n - 1 - i + turn) % n
                            };
                            let hz = guess[pick].copysign(c.center);
                            inside &= (hz - c.center).abs() <= c.radius;
                            trial.couplings[*k].hz = hz;
                        }
                        if !inside || (edges.len() < 3 && turn >= edges.len()) {
                            continue;
                        }
                        trials.push((self.evaluate(&trial)?.0, trial));
                    }
                }
                // Picked maxima of merged lines are a few tenths of a hertz off.
                // Settle the two most promising patterns before comparing them.
                trials.sort_by(|a, b| a.0.total_cmp(&b.0));
                let local: Vec<_> = (0..self.coordinates.len())
                    .filter(|&i| match self.coordinates[i].parameter {
                        Parameter::Shift(site) => site == s,
                        Parameter::Coupling(k) => edges.iter().any(|e| e.1 == k),
                        Parameter::Width => false,
                    })
                    .collect();
                for (value, trial) in trials.into_iter().take(2) {
                    let (trial, value) = self.refine_subset(trial, value, &local, cancelled)?;
                    let misfit = value - self.penalty(&trial);
                    if misfit < best {
                        best = misfit;
                        found = Some(value);
                        current = trial;
                    }
                }
            }
            if best == before {
                break;
            }
        }
        Ok(found.map(|value| (current, value)))
    }

    // Exchange two couplings that meet at one site. A multiplet fixes its own
    // splittings before it tells which neighbor causes which. Keep only
    // strict improvements of the exact objective.
    pub(super) fn exchange_couplings(
        &mut self,
        system: &System,
        score: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64)>> {
        let edges: Vec<_> = self
            .coordinates
            .iter()
            .filter_map(|c| match c.parameter {
                Parameter::Coupling(k) => Some((*c, k)),
                _ => None,
            })
            .collect();
        if edges.len() > 40 {
            return Ok(None);
        }
        let mut current = system.clone();
        let mut best = score;
        for _ in 0..2 {
            let before = best;
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            for (n, &(c, k)) in edges.iter().enumerate() {
                for &(d, l) in &edges[..n] {
                    let (p, q) = (&system.couplings[k], &system.couplings[l]);
                    let (x, y) = (current.couplings[k].hz, current.couplings[l].hz);
                    if ![p.a, p.b].iter().any(|site| [q.a, q.b].contains(site))
                        || (x - d.center).abs() > d.radius
                        || (y - c.center).abs() > c.radius
                    {
                        continue;
                    }
                    current.couplings[k].hz = y;
                    current.couplings[l].hz = x;
                    let value = self.evaluate(&current)?.0;
                    if value < best {
                        best = value;
                    } else {
                        current.couplings[k].hz = x;
                        current.couplings[l].hz = y;
                    }
                }
            }
            if before - best < 1e-7 {
                break;
            }
        }
        Ok((best < score).then_some((current, best)))
    }

    // A site trapped on top of a stronger multiplet (such as a methyl doublet)
    // cannot cross empty baseline by local gradient steps. Probe moving each
    // free site onto the strongest smoothed positive residual envelopes within
    // its prior band, keeping a jump only when the exact quantum objective
    // strictly improves.
    pub(super) fn relocate_to_residual(
        &mut self,
        system: &System,
        score: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64)>> {
        if system.spins.len() > 24 || self.data.is_empty() {
            return Ok(None);
        }
        let mut current = system.clone();
        let mut current_score = score;
        let mut moved = false;

        let half = (8.0 / self.grid.hz).round().max(1.0) as usize;
        let min_sep = (18.0 / self.grid.hz).round().max(1.0) as usize;
        let n = self.data.len();

        // Restrict candidate residual targets to bins within at least one free
        // spin's prior window, excluding the TMS reference unless a spin starts near 0 ppm.
        let has_upfield_site = self
            .prior
            .spins
            .iter()
            .any(|s| (-0.5..=0.35).contains(&s.ppm));
        let mut in_band = vec![false; n];
        for s in &self.prior.spins {
            if !free(s) {
                continue;
            }
            let center = self.grid.index(s.ppm);
            let rad = 3.5 * s.sigma_ppm * self.mhz / self.grid.hz;
            let lo = (center - rad).ceil().max(0.0) as usize;
            let hi = ((center + rad).floor().max(-1.0) as isize + 1).clamp(0, n as isize) as usize;
            if lo < hi {
                in_band[lo..hi].fill(true);
            }
        }

        for _round in 0..4 {
            let (eval_score, scale) = self.evaluate(&current)?;
            current_score = eval_score;
            if scale <= 0.0 {
                break;
            }
            // Prefix-sum box filter of positive residual (measured - scale * model)
            // so broad unfitted multiplets outrank narrow line-shape flanks.
            let mut prefix = vec![0.0_f64; n + 1];
            for k in 0..n {
                let pos = (self.data[k] - scale * self.model[k]).max(0.0);
                prefix[k + 1] = prefix[k] + pos;
            }
            let smoothed = |k: usize| -> f64 {
                let lo = k.saturating_sub(half);
                let hi = (k + half + 1).min(n);
                (prefix[hi] - prefix[lo]) / ((hi - lo) as f64)
            };
            // Greedily collect well-separated strongest smoothed positive residual bins
            // inside the analyte's prior bands.
            let stride = (2.0 / self.grid.hz).round().max(1.0) as usize;
            let mut ranked_bins: Vec<(usize, f64)> = (0..n)
                .step_by(stride)
                .filter(|&k| {
                    in_band[k]
                        && (has_upfield_site
                            || (self.grid.start + k as f64 * self.grid.step).abs() >= 0.08)
                })
                .map(|k| (k, smoothed(k)))
                .filter(|&(_, v)| v > 1e-4)
                .collect();
            ranked_bins.sort_by(|a, b| b.1.total_cmp(&a.1));

            let mut targets: Vec<(usize, f64, f64)> = Vec::new();
            for (k, mass) in ranked_bins {
                if targets
                    .iter()
                    .all(|&(prev, _, _)| prev.abs_diff(k) >= min_sep)
                {
                    let ppm = self.grid.start + k as f64 * self.grid.step;
                    targets.push((k, ppm, mass));
                    if targets.len() >= 14 {
                        break;
                    }
                }
            }
            if targets.is_empty() {
                break;
            }
            let max_mass = targets[0].2.max(1e-12);

            let probe_step = 6.0 / self.mhz;
            let mut best_score = current_score;
            let mut best_trial = None;
            for (i, prior) in self.prior.spins.iter().enumerate() {
                if !free(prior) {
                    continue;
                }
                let cur_ppm = current.spins[i].ppm;
                // Rank candidate targets per site by residual mass minus prior penalty
                // and probe only the top 4 targets (bounds worst-case evaluations).
                let mut site_targets: Vec<(f64, f64)> = targets
                    .iter()
                    .filter_map(|&(_, center_ppm, mass)| {
                        let d = (center_ppm - prior.ppm).abs();
                        if d > 3.5 * prior.sigma_ppm
                            || (center_ppm - cur_ppm).abs() * self.mhz < 15.0
                        {
                            return None;
                        }
                        let rank = mass / max_mass - 0.06 * (d / prior.sigma_ppm).powi(2);
                        Some((center_ppm, rank))
                    })
                    .collect();
                site_targets.sort_by(|a, b| b.1.total_cmp(&a.1));
                for &(center_ppm, _) in site_targets.iter().take(4) {
                    for offset in [0.0, -probe_step, probe_step] {
                        let target_ppm = (center_ppm + offset).clamp(
                            prior.ppm - 3.5 * prior.sigma_ppm,
                            prior.ppm + 3.5 * prior.sigma_ppm,
                        );
                        if cancelled() {
                            return Err("Fit cancelled".into());
                        }
                        let mut trial = current.clone();
                        trial.spins[i].ppm = target_ppm;
                        let value = self.evaluate(&trial)?.0;
                        if value < best_score && current_score - value > 1e-4 {
                            best_score = value;
                            best_trial = Some(trial);
                        }
                    }
                }
            }
            let Some(next) = best_trial else {
                break;
            };
            current = next;
            current_score = best_score;
            moved = true;
        }
        Ok(moved.then_some((current, current_score)))
    }
}
