//! Additional whole-structure starts using the available integrated signal.
//! Peak heights alone can place several unrelated groups on one sharp methyl.
//! During placement each proposed site spends part of the observed area.
//! The experiments may be nonquantitative. These guesses compete with the
//! height-based starts under exactly the same quantum objective.
use super::{Result, System, Trace, free, seed_template};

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
        let hydrogens = model.spins.iter().map(|s| s.count).sum::<usize>() as f64;
        let unit = remaining.iter().sum::<f64>() * fraction / hydrogens;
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
                *value *= s.count as f64 / sum;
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
        let midpoint = 0.5 * (stride - 1) as f64;
        let at = |p: f64| (self.grid.index(p) - midpoint) / stride as f64;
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
                            overlap / s.count as f64 - 0.06 * ((c as f64 - prior) / sd).powi(2);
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
    // One round on at most 16 sites costs at most 120 extra evaluations.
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
}
