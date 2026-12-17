//! Additional whole-structure starts using the available integrated signal.
//! Peak heights alone can place several unrelated groups on one sharp methyl.
//! During placement each proposed site spends part of the observed area.
//! The experiments may be nonquantitative. These guesses compete with the
//! height-based starts under exactly the same quantum objective.
use super::{
    Coupling, HUBER, Parameter, Result, System, Trace, free, loss, regions::Region, seed_template,
    splittings,
};
use std::ops::Range;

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

/// A resolved multiplet read as first-order splittings of one site.
struct Reading {
    site: usize,
    /// Samples spanned by the picked lines.
    window: Range<usize>,
    /// Median FWHM in Hz of the picked lines.
    width: f64,
    /// Overlap of the best first-order pattern with the picked lines, at most one.
    similarity: f64,
    /// Search coordinate and index of each coupling of the site.
    edges: Vec<(super::Coordinate, usize)>,
    /// Pattern midpoint in ppm and signed J per edge, for every attribution
    /// of a guess within the bounds.
    options: Vec<(f64, Vec<f64>)>,
}

/// Apparent splittings of one coupling in two multiplets differ by
/// second-order shifts of roughly J²/2Δν and by errors in the picked maxima.
const SHARED_HZ: f64 = 0.75;
/// Exact evaluations spent on the attributions of one group of multiplets.
const JOINT_TRIALS: usize = 48;
/// Least overlap of a first-order pattern with its lines to count as read.
const MATCHED: f64 = 0.9;
/// Relative misfit difference below which two attributions fit alike.
const TIE: f64 = 0.1;
/// Standard deviation of a coupling measured from a matched multiplet.
const MEASURED_HZ: f64 = 0.3;

/// Groups of two or more readings connected through shared couplings.
fn linked(readings: &[Reading]) -> Vec<Vec<&Reading>> {
    let mut group: Vec<_> = (0..readings.len()).collect();
    for (i, a) in readings.iter().enumerate() {
        for (j, b) in readings[..i].iter().enumerate() {
            if a.edges.iter().any(|e| b.edges.iter().any(|f| e.1 == f.1)) {
                let (from, to) = (group[i], group[j]);
                for g in &mut group {
                    if *g == from {
                        *g = to;
                    }
                }
            }
        }
    }
    (0..readings.len())
        .map(|g| {
            readings
                .iter()
                .zip(&group)
                .filter_map(|(r, &k)| (k == g).then_some(r))
                .collect::<Vec<_>>()
        })
        .filter(|members| members.len() > 1)
        .collect()
}

/// One option per reading such that every coupling shared by two readings
/// agrees within SHARED_HZ, best agreement first. A bounded depth-first
/// search: a reading contradicting an earlier choice prunes its subtree.
fn consistent(group: &[&Reading]) -> Vec<Vec<usize>> {
    fn extend(
        group: &[&Reading],
        choice: &mut Vec<usize>,
        cost: f64,
        budget: &mut usize,
        found: &mut Vec<(f64, Vec<usize>)>,
    ) {
        let Some(reading) = group.get(choice.len()) else {
            found.push((cost, choice.clone()));
            return;
        };
        for (pick, option) in reading.options.iter().enumerate() {
            if *budget == 0 {
                return;
            }
            *budget -= 1;
            let mut total = cost;
            for (earlier, &chosen) in group.iter().zip(choice.iter()) {
                for (e, hz) in reading.edges.iter().zip(&option.1) {
                    for (f, other) in earlier.edges.iter().zip(&earlier.options[chosen].1) {
                        if e.1 == f.1 {
                            let gap = (hz - other).abs();
                            total += if gap <= SHARED_HZ {
                                gap * gap
                            } else {
                                f64::INFINITY
                            };
                        }
                    }
                }
            }
            if total.is_finite() {
                choice.push(pick);
                extend(group, choice, total, budget, found);
                choice.pop();
            }
        }
    }
    let mut found = Vec::new();
    extend(group, &mut Vec::new(), 0., &mut 100_000, &mut found);
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found.truncate(JOINT_TRIALS);
    found.into_iter().map(|(_, choice)| choice).collect()
}

impl System {
    /// Permuting the centers within one of these groups preserves both the
    /// common-width spectrum and the sum of the chemical shift penalties.
    pub(super) fn equal_prior_singlets(&self) -> Vec<Vec<usize>> {
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for (i, site) in self.spins.iter().enumerate() {
            if self.couplings.iter().any(|j| j.a == i || j.b == i) {
                continue;
            }
            if let Some(group) = groups.iter_mut().find(|group| {
                let other = &self.spins[group[0]];
                site.ppm == other.ppm
                    && site.sigma_ppm == other.sigma_ppm
                    && site.nuclei() == other.nuclei()
            }) {
                group.push(i);
            } else {
                groups.push(vec![i]);
            }
        }
        groups.retain(|group| group.len() > 1);
        groups
    }
}

impl Trace<'_> {
    /// Use a supplied start to break a true label tie, without moving any line.
    /// Fit widths only after resolving the order so the site metadata follows it.
    pub(super) fn align_singlets(&self, initial: &System, model: &mut System) -> bool {
        let mut ambiguous = false;
        for mut group in self.prior.equal_prior_singlets() {
            group.retain(|&i| free(&self.prior.spins[i]) && self.shift_members(i).len() == 1);
            let mut edited: Vec<_> = group
                .iter()
                .copied()
                .filter(|&i| initial.spins[i].ppm != self.prior.spins[i].ppm)
                .collect();
            if group.len() < 2 || edited.is_empty() {
                continue;
            }
            ambiguous = true;
            group.sort_by(|&i, &j| model.spins[i].ppm.total_cmp(&model.spins[j].ppm));
            edited.sort_by(|&i, &j| initial.spins[i].ppm.total_cmp(&initial.spins[j].ppm));
            // The least-squares matching on a line never needs crossing pairs.
            // Match each edited site once, skipping any unclaimed fitted centers.
            let mut cost = vec![vec![0.; group.len() + 1]; edited.len() + 1];
            for (i, &site) in edited.iter().enumerate() {
                cost[i + 1][0] = f64::INFINITY;
                for (j, &center) in group.iter().enumerate() {
                    let delta = initial.spins[site].ppm - model.spins[center].ppm;
                    cost[i + 1][j + 1] = cost[i + 1][j].min(cost[i][j] + delta * delta);
                }
            }
            let mut end = group.len();
            for (i, &site) in edited.iter().enumerate().rev() {
                while end > i + 1 && cost[i + 1][end] == cost[i + 1][end - 1] {
                    end -= 1;
                }
                end -= 1;
                let from = group[end];
                // Only the ppm values are interchangeable. Keep count, copies,
                // locks and site indices attached to the original atoms.
                let old = model.spins[site].ppm;
                model.spins[site].ppm = model.spins[from].ppm;
                model.spins[from].ppm = old;
                if let Some(slot) = group[..end].iter_mut().find(|k| **k == site) {
                    *slot = from;
                }
            }
        }
        ambiguous
    }

    pub(super) fn area_start(
        &self,
        base: &System,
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
        let mut model = base.clone();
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
        let has_upfield_site = base.spins.iter().any(|s| (-0.5..=0.35).contains(&s.ppm));
        let mut in_band = vec![false; len];
        for (i, s) in base.spins.iter().enumerate() {
            let prior = at(s.ppm);
            let half = if self.needs_placement(base, i) {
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
            if self.ties.shift_rep[i] != i {
                continue;
            }
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let members = self.shift_members(i);
            let group_nuclei: usize = members.iter().map(|&m| model.spins[m].nuclei()).sum();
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
                *value *= group_nuclei as f64 / sum;
            }
            let peak = weight.iter().copied().fold(0., f64::max);
            templates.push((i, group_nuclei, Profile { weight, radius }, peak));
        }
        // Place the most constrained and/or intense groups first. Revisit
        // them once after the weaker groups have had their own opportunity.
        templates.sort_by(|a, b| {
            let sa = &model.spins[a.0];
            let sb = &model.spins[b.0];
            self.needs_placement(base, a.0)
                .cmp(&self.needs_placement(base, b.0))
                .then_with(|| (b.3 / sb.sigma_ppm).total_cmp(&(a.3 / sa.sigma_ppm)))
        });
        let mut assigned = vec![None; model.spins.len()];
        for _ in 0..2 {
            for (i, group_nuclei, profile, _) in &templates {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let s = &base.spins[*i];
                let place = self.needs_placement(base, *i);
                if let Some(last) = assigned[*i] {
                    if !place {
                        continue;
                    }
                    for (k, w) in profile.at(last, len) {
                        remaining[k] += w;
                    }
                }
                let prior = at(s.ppm);
                let mut center = prior.round() as isize;
                if place {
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
                        let score = overlap / *group_nuclei as f64
                            - 0.06 * ((c as f64 - prior) / sd).powi(2);
                        if score > best {
                            center = c as isize;
                            best = score;
                        }
                    }
                    let ppm = if best > 0. {
                        self.grid.start
                            + (center as f64 * stride as f64 + midpoint) * self.grid.step
                    } else {
                        center = prior.round() as isize;
                        s.ppm
                    };
                    for &m in self.shift_members(*i) {
                        model.spins[m].ppm = ppm;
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

    // Fast broadened area-balanced basin-hopping on a ~1 Hz/bin Gaussian-
    // smoothed trace (σ = 5.5 Hz, FWHM ≈ 13 Hz). At this resolution every
    // multiplet is a smooth area-preserving hump and exact J values do not
    // matter, so placing an extra 1H site on a 3H methyl creates a large area
    // overshoot while leaving an unfitted multiplet hollow. Multi-start global
    // coordinate scans plus all-pairs 2-opt swaps escape empty-baseline and
    // swapped-multiplet local minima in a few milliseconds.
    pub(super) fn broad_basin_starts(&self, cancelled: &impl Fn() -> bool) -> Result<Vec<System>> {
        let n_sites = self.prior.spins.len();
        if !(3..=32).contains(&n_sites) || self.data.is_empty() || self.peaks.is_empty() {
            return Ok(vec![]);
        }
        let stride = (1.0 / self.grid.hz).round().max(1.) as usize;
        let bin = stride as f64 * self.grid.hz;
        let sigma_hz = 5.5;
        let sigma = sigma_hz / bin;
        let blur = (3. * sigma).ceil() as isize;
        let kernel = |d: f64, s: f64| (-0.5 * (d / s).powi(2)).exp();
        let weights: Vec<_> = (-blur..=blur).map(|d| kernel(d as f64, sigma)).collect();
        let len = self.data.len().div_ceil(stride);
        if len < 4 {
            return Ok(vec![]);
        }
        let mut valid = vec![false; len];
        let margin = (20. / bin).ceil() as usize;
        for &point in &self.peaks {
            let c = point / stride;
            valid[c.saturating_sub(margin)..(c + margin + 1).min(len)].fill(true);
        }
        let mut target = vec![0.0_f64; len];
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
                    target[k] += w * area;
                }
            }
        }
        let target_max = target.iter().copied().fold(0.0_f64, f64::max);
        if target_max <= 0. {
            return Ok(vec![]);
        }
        for v in &mut target {
            *v /= target_max;
        }
        // Envelope scaling on the broadened trace so 1H multiplets carry
        // area-comparable weight beside tall methyl/tBu/Cp* singlets.
        let half_env = (15.0 / bin).round().max(1.0) as usize;
        let mut b_scale = vec![1.0_f64; len];
        let mut deque: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
        let push = |deque: &mut std::collections::VecDeque<usize>, idx: usize| {
            let v = target[idx];
            while let Some(&back) = deque.back() {
                if target[back] <= v {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back(idx);
        };
        for idx in 0..half_env.min(len) {
            push(&mut deque, idx);
        }
        let env_floor = 0.04;
        for (i, slot) in b_scale.iter_mut().enumerate() {
            let add = i + half_env;
            if add < len {
                push(&mut deque, add);
            }
            let lo = i.saturating_sub(half_env);
            while let Some(&front) = deque.front() {
                if front < lo {
                    deque.pop_front();
                } else {
                    break;
                }
            }
            let env = deque.front().map_or(0.0, |&j| target[j]);
            *slot = ((1.0 + env_floor) / (env + env_floor)).sqrt();
        }
        let blank: f64 = target
            .iter()
            .zip(&b_scale)
            .map(|(&y, &s)| loss(s * y))
            .sum();
        if blank <= 0. {
            return Ok(vec![]);
        }

        let midpoint = 0.5 * (stride - 1) as f64;
        let at = |p: f64| (self.grid.index(p) - midpoint) / stride as f64;
        let bin_ppm =
            |k: usize| self.grid.start + (k as f64 * stride as f64 + midpoint) * self.grid.step;
        let has_upfield_site = self
            .prior
            .spins
            .iter()
            .any(|s| (-0.5..=0.35).contains(&s.ppm));

        // Calibrate a reference area-per-1H scale within the prior bands.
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
        let band_area: f64 = target
            .iter()
            .enumerate()
            .filter(|&(k, _)| in_band[k] && (has_upfield_site || bin_ppm(k).abs() >= 0.08))
            .map(|(_, &v)| v)
            .sum();
        let total_nuclei: f64 = self.prior.spins.iter().map(|s| s.nuclei() as f64).sum();
        let band_scale = if band_area > 0. && total_nuclei > 0. {
            band_area / total_nuclei
        } else {
            return Ok(vec![]);
        };

        // Group symmetry-tied shifts so tied sites (e.g. AA'BB' pairs) move
        // atomically with their combined proton area and prior penalty.
        let group_reps: Vec<usize> = (0..n_sites)
            .filter(|&i| self.ties.shift_rep[i] == i)
            .collect();
        let n_groups = group_reps.len();

        // Precompute each shift group's broadened Gaussian hump (unit area * nuclei).
        let mut profiles: Vec<Profile> = Vec::with_capacity(n_groups);
        for &rep in &group_reps {
            let members = self.shift_members(rep);
            let group_nuclei: usize = members.iter().map(|&m| self.prior.spins[m].nuclei()).sum();
            let span_hz: f64 = self
                .prior
                .couplings
                .iter()
                .filter(|j| j.a == rep || j.b == rep)
                .map(|j| j.hz.abs() * self.prior.spins[j.a + j.b - rep].count as f64)
                .sum();
            let site_sigma = (sigma_hz.hypot(0.25 * span_hz)).min(10.0) / bin;
            let radius = (3.0 * site_sigma).ceil().max(1.0) as isize;
            let mut weight: Vec<f64> = (-radius..=radius)
                .map(|d| kernel(d as f64, site_sigma))
                .collect();
            let sum: f64 = weight.iter().sum();
            let mult = group_nuclei as f64 / sum.max(1e-12);
            for w in &mut weight {
                *w *= mult;
            }
            profiles.push(Profile { weight, radius });
        }

        let prior_bins: Vec<Option<usize>> = group_reps
            .iter()
            .map(|&rep| {
                let p = at(self.prior.spins[rep].ppm).round();
                (p >= 0. && p < len as f64).then_some(p as usize)
            })
            .collect();
        let cand_stride = (2.0 / bin).round().max(1.) as usize;
        let mut candidates: Vec<Vec<usize>> = Vec::with_capacity(n_groups);
        for (g, &rep) in group_reps.iter().enumerate() {
            let s = &self.prior.spins[rep];
            if !free(s) {
                candidates.push(prior_bins[g].into_iter().collect());
                continue;
            }
            let p = at(s.ppm);
            let sd = s.sigma_ppm * self.mhz / bin;
            let lo = (p - 3.5 * sd).ceil().max(0.) as usize;
            let hi = ((p + 3.5 * sd).floor().max(-1.) as isize + 1).clamp(0, len as isize) as usize;
            let mut list: Vec<usize> = (lo..hi)
                .step_by(cand_stride)
                .filter(|&c| target[c] >= 0.004 && (has_upfield_site || bin_ppm(c).abs() >= 0.08))
                .collect();
            if let Some(pb) = prior_bins[g]
                && (list.is_empty() || (pb >= lo && pb < hi && !list.contains(&pb)))
            {
                list.push(pb);
            }
            candidates.push(list);
        }

        let shift_penalty = |g: usize, c: usize| -> f64 {
            let rep = group_reps[g];
            let s = &self.prior.spins[rep];
            if !free(s) {
                return 0.0;
            }
            let mult = self.shift_members(rep).len() as f64;
            let d = bin_ppm(c) - s.ppm;
            mult * 0.025 / n_sites as f64 * (d / s.sigma_ppm).powi(2)
        };
        let inside_prior = |g: usize, c: usize| -> bool {
            let s = &self.prior.spins[group_reps[g]];
            free(s) && (bin_ppm(c) - s.ppm).abs() <= 3.5 * s.sigma_ppm
        };

        let project_scale = |model: &[f64]| -> f64 {
            let mut scale = band_scale;
            for iter in 0..2 {
                let (mut xy, mut xx) = (0.0, 0.0);
                for k in 0..len {
                    let x = model[k];
                    if x == 0.0 {
                        continue;
                    }
                    let s = b_scale[k];
                    let r = s * (target[k] - x * scale);
                    let w = s
                        * s
                        * if iter == 0 || r.abs() <= HUBER {
                            1.0
                        } else {
                            HUBER / r.abs()
                        };
                    xy += w * x * target[k];
                    xx += w * x * x;
                }
                if xx > 0.0 {
                    scale = (xy / xx).clamp(0.25 * band_scale, 4.0 * band_scale);
                }
            }
            scale
        };

        let full_objective = |pos: &[Option<usize>], model: &[f64], scale: f64| -> f64 {
            let err: f64 = (0..len)
                .map(|k| loss(b_scale[k] * (target[k] - scale * model[k])))
                .sum::<f64>()
                / blank;
            let pen: f64 = (0..n_groups)
                .filter_map(|g| pos[g].map(|c| shift_penalty(g, c)))
                .sum();
            err + pen
        };

        let add_profile = |model: &mut [f64], g: usize, c: usize, sign: f64| {
            for (k, w) in profiles[g].at(c as isize, len) {
                model[k] += sign * w;
            }
        };

        let settle_broad = |pos: &mut [Option<usize>], order: &[usize]| -> (f64, Vec<f64>, f64) {
            let mut model = vec![0.0_f64; len];
            for (g, &slot) in pos.iter().enumerate() {
                if let Some(c) = slot {
                    add_profile(&mut model, g, c, 1.0);
                }
            }
            let mut scale = band_scale;
            for sweep in 0..6 {
                if sweep > 0 {
                    scale = project_scale(&model);
                }
                let mut moved = false;
                // 1. Exact incremental global 1D scan for every free group.
                for &g in order {
                    if !free(&self.prior.spins[group_reps[g]]) || candidates[g].is_empty() {
                        continue;
                    }
                    let old_c = pos[g];
                    if let Some(c) = old_c {
                        add_profile(&mut model, g, c, -1.0);
                    }
                    let mut best_c = old_c;
                    let mut best_delta = f64::INFINITY;
                    for &c in &candidates[g] {
                        let mut delta = 0.0;
                        for (k, w) in profiles[g].at(c as isize, len) {
                            let s = b_scale[k];
                            let r0 = target[k] - scale * model[k];
                            let r1 = r0 - scale * w;
                            delta += loss(s * r1) - loss(s * r0);
                        }
                        let total = delta / blank + shift_penalty(g, c);
                        if total < best_delta {
                            best_delta = total;
                            best_c = Some(c);
                        }
                    }
                    pos[g] = best_c;
                    if let Some(c) = best_c {
                        add_profile(&mut model, g, c, 1.0);
                    }
                    if best_c != old_c {
                        moved = true;
                    }
                }
                scale = project_scale(&model);
                // 2. All-pairs 2-opt swaps on the broadened trace.
                for i in 0..n_groups {
                    if !free(&self.prior.spins[group_reps[i]]) {
                        continue;
                    }
                    for j in 0..i {
                        if !free(&self.prior.spins[group_reps[j]]) {
                            continue;
                        }
                        let (Some(ci), Some(cj)) = (pos[i], pos[j]) else {
                            continue;
                        };
                        if ci == cj || !inside_prior(i, cj) || !inside_prior(j, ci) {
                            continue;
                        }
                        let before_pen = shift_penalty(i, ci) + shift_penalty(j, cj);
                        let after_pen = shift_penalty(i, cj) + shift_penalty(j, ci);
                        // Evaluate exact loss change over the affected bins.
                        let mut before_err = 0.0;
                        let mut after_err = 0.0;
                        let mut touched = [
                            (ci.saturating_sub(profiles[i].radius as usize))
                                ..(ci + profiles[i].radius as usize + 1).min(len),
                            (cj.saturating_sub(profiles[j].radius as usize))
                                ..(cj + profiles[j].radius as usize + 1).min(len),
                            (cj.saturating_sub(profiles[i].radius as usize))
                                ..(cj + profiles[i].radius as usize + 1).min(len),
                            (ci.saturating_sub(profiles[j].radius as usize))
                                ..(ci + profiles[j].radius as usize + 1).min(len),
                        ];
                        touched.sort_unstable_by_key(|r| r.start);
                        let mut merged: Vec<Range<usize>> = Vec::with_capacity(4);
                        for r in touched {
                            if let Some(last) = merged.last_mut()
                                && r.start <= last.end
                            {
                                last.end = last.end.max(r.end);
                                continue;
                            }
                            merged.push(r);
                        }
                        for r in &merged {
                            for k in r.clone() {
                                before_err += loss(b_scale[k] * (target[k] - scale * model[k]));
                            }
                        }
                        add_profile(&mut model, i, ci, -1.0);
                        add_profile(&mut model, j, cj, -1.0);
                        add_profile(&mut model, i, cj, 1.0);
                        add_profile(&mut model, j, ci, 1.0);
                        for r in &merged {
                            for k in r.clone() {
                                after_err += loss(b_scale[k] * (target[k] - scale * model[k]));
                            }
                        }
                        if (after_err - before_err) / blank + (after_pen - before_pen) < -1e-6 {
                            pos[i] = Some(cj);
                            pos[j] = Some(ci);
                            moved = true;
                        } else {
                            add_profile(&mut model, i, cj, -1.0);
                            add_profile(&mut model, j, ci, -1.0);
                            add_profile(&mut model, i, ci, 1.0);
                            add_profile(&mut model, j, cj, 1.0);
                        }
                    }
                }
                if !moved {
                    break;
                }
            }
            scale = project_scale(&model);
            let score = full_objective(pos, &model, scale);
            (score, model, scale)
        };

        // Orderings: largest/tightest first, and reverse (weakest first).
        let mut forward: Vec<usize> = (0..n_groups).collect();
        forward.sort_by(|&a, &b| {
            let ra = group_reps[a];
            let rb = group_reps[b];
            let na: usize = self
                .shift_members(ra)
                .iter()
                .map(|&m| self.prior.spins[m].nuclei())
                .sum();
            let nb: usize = self
                .shift_members(rb)
                .iter()
                .map(|&m| self.prior.spins[m].nuclei())
                .sum();
            let sa = &self.prior.spins[ra];
            let sb = &self.prior.spins[rb];
            (nb as f64 / sb.sigma_ppm).total_cmp(&(na as f64 / sa.sigma_ppm))
        });
        let reverse: Vec<usize> = forward.iter().rev().copied().collect();

        let mut best_results: Vec<(f64, Vec<Option<usize>>)> = Vec::new();
        let mut rng: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next_usize = |bound: usize| -> usize {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((rng >> 33) as usize) % bound.max(1)
        };

        let mut base_pos = prior_bins.clone();
        let mut base_model = vec![0.0_f64; len];
        let mut base_scale = band_scale;

        for start_idx in 0..6 {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let (mut pos, order) = match start_idx {
                0 => (prior_bins.clone(), &forward),
                1 => (prior_bins.clone(), &reverse),
                _ => {
                    // Basin-hopping kick from the best broadened solution so far:
                    // relocate 1-2 free groups onto highest positive-residual
                    // candidate bins (weighted by b_scale) and re-converge.
                    let mut kicked = base_pos.clone();
                    let free_sites: Vec<usize> = (0..n_groups)
                        .filter(|&g| {
                            free(&self.prior.spins[group_reps[g]]) && candidates[g].len() > 1
                        })
                        .collect();
                    if free_sites.is_empty() {
                        break;
                    }
                    let kicks = if start_idx % 2 == 0 {
                        1
                    } else {
                        2.min(free_sites.len())
                    };
                    for _ in 0..kicks {
                        let site = free_sites[next_usize(free_sites.len())];
                        let mut ranked_c: Vec<(usize, f64)> = candidates[site]
                            .iter()
                            .filter(|&&c| {
                                kicked[site]
                                    .is_none_or(|old| (c.abs_diff(old) as f64) * bin >= 10.0)
                            })
                            .map(|&c| {
                                let res = (target[c] - base_scale * base_model[c]).max(0.0);
                                (c, b_scale[c] * res)
                            })
                            .collect();
                        ranked_c.sort_by(|a, b| b.1.total_cmp(&a.1));
                        let top = ranked_c.len().min(3);
                        if top > 0 {
                            kicked[site] = Some(ranked_c[next_usize(top)].0);
                        }
                    }
                    let ord = if start_idx % 2 == 0 {
                        &forward
                    } else {
                        &reverse
                    };
                    (kicked, ord)
                }
            };
            let (score, model, scale) = settle_broad(&mut pos, order);
            if best_results.is_empty() || score < best_results[0].0 {
                base_pos = pos.clone();
                base_model = model;
                base_scale = scale;
            }
            best_results.push((score, pos));
            best_results.sort_by(|a, b| a.0.total_cmp(&b.0));
        }

        // Convert top two distinct broadened solutions into Systems.
        let mut out: Vec<System> = Vec::new();
        for (_, pos) in best_results {
            let mut sys = self.prior.clone();
            for (g, &slot) in pos.iter().enumerate() {
                let rep = group_reps[g];
                if let Some(c) = slot
                    && free(&self.prior.spins[rep])
                {
                    let ppm = bin_ppm(c).clamp(
                        self.prior.spins[rep].ppm - 3.5 * self.prior.spins[rep].sigma_ppm,
                        self.prior.spins[rep].ppm + 3.5 * self.prior.spins[rep].sigma_ppm,
                    );
                    for &m in self.shift_members(rep) {
                        sys.spins[m].ppm = ppm;
                    }
                }
            }
            let distinct = out.iter().all(|prev| {
                prev.spins
                    .iter()
                    .zip(&sys.spins)
                    .any(|(a, b)| (a.ppm - b.ppm).abs() * self.mhz > 12.)
            });
            if distinct {
                out.push(sys);
                if out.len() >= 2 {
                    break;
                }
            }
        }
        Ok(out)
    }

    // A single shift step cannot cross the loss barrier when the destination
    // peak is already occupied. Exchange two free, equal-count shifts while
    // keeping their coupling networks, atom identities and prior bounds fixed.
    // Up to five improving rounds on at most 16 sites each test at most 120 pairs
    // (plus up to two more after coupled-component refinement).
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
        let mut near_misses: Vec<(bool, f64, usize, usize, System)> = Vec::new();
        let clustered = self.quantum.is_clustered();
        let support = if !clustered && system.spins.len() <= 16 {
            let (_, scale) = self.evaluate(system)?;
            let lines = self.quantum.lines(system, self.mhz)?;
            self.line_support(&lines, scale, |k| self.data[k]).0
        } else {
            vec![1.0; system.spins.len()]
        };
        let near_margin = if clustered { 0.008 } else { 0.06 };
        let near_limit = if clustered { 4 } else { 14 };
        let n_spins = self.prior.spins.len();
        for i in 0..n_spins {
            if self.ties.shift_rep[i] != i {
                continue;
            }
            let a = self.prior.spins[i].clone();
            let mi = self.shift_members(i).to_vec();
            for j in 0..i {
                if self.ties.shift_rep[j] != j {
                    continue;
                }
                let b = &self.prior.spins[j];
                let mj = self.shift_members(j).to_vec();
                let x = system.spins[i].ppm;
                let y = system.spins[j].ppm;
                if !free(&a)
                    || !free(b)
                    || mi.len() != mj.len()
                    || a.count != b.count
                    || a.copies != b.copies
                    || (x - y).abs() * self.mhz < 2.0 * system.linewidth_hz
                    || (y - a.ppm).abs() > 3.5 * a.sigma_ppm
                    || (x - b.ppm).abs() > 3.5 * b.sigma_ppm
                {
                    continue;
                }
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let mut trial = system.clone();
                for &m in &mi {
                    trial.spins[m].ppm = y;
                }
                for &m in &mj {
                    trial.spins[m].ppm = x;
                }
                let value = self.evaluate(&trial)?.0;
                // A wide multiplet sitting erroneously on a narrow singlet is
                // offset from the singlet's apex by ~J/2, so blindly swapping
                // centers causes a large raw spike until local settling aligns
                // the singlet on the apex. Always admit swaps touching a
                // weakly-supported site on small exact systems.
                let weak_pair = !clustered
                    && system.spins.len() <= 16
                    && (support[i] < 0.78 || support[j] < 0.78);
                if value < best && score - value > 1e-6 {
                    best = value;
                    proposal = Some((trial, value));
                } else if weak_pair || value < score + near_margin {
                    near_misses.push((weak_pair, value, i, j, trial));
                }
            }
        }
        // A swapped multiplet pair whose sharp lines, overlapped neighbors, or
        // incident couplings miss by a few Hz can look slightly worse before
        // local settling. Briefly polish the swapped shifts (plus nearby
        // overlapped shifts and incident couplings on exact systems).
        if !near_misses.is_empty() {
            near_misses.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.total_cmp(&b.1)));
            for (_, value, i, j, trial) in near_misses.into_iter().take(near_limit) {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let (xi, xj) = (trial.spins[i].ppm, trial.spins[j].ppm);
                let pair_coords: Vec<usize> = (0..self.coordinates.len())
                    .filter(|&k| match self.coordinates[k].parameter {
                        Parameter::Shift(s) => {
                            s == i
                                || s == j
                                || (!clustered
                                    && ((trial.spins[s].ppm - xi).abs() * self.mhz <= 25.0
                                        || (trial.spins[s].ppm - xj).abs() * self.mhz <= 25.0))
                        }
                        Parameter::Coupling(c_idx) if !clustered => {
                            let c = &system.couplings[c_idx];
                            self.ties.shift_rep[c.a] == i
                                || self.ties.shift_rep[c.b] == i
                                || self.ties.shift_rep[c.a] == j
                                || self.ties.shift_rep[c.b] == j
                        }
                        _ => false,
                    })
                    .collect();
                if pair_coords.is_empty() {
                    continue;
                }
                let (settled, settled_val) =
                    self.refine_subset(trial, value, &pair_coords, cancelled)?;
                if settled_val < best && score - settled_val > 1e-6 {
                    best = settled_val;
                    proposal = Some((settled, settled_val));
                }
            }
        }
        Ok(proposal)
    }

    /// A pair swap can be uphill in both directions when three multiplets
    /// occupy one another's positions. Try the two cycles together, leaving
    /// proton counts, locks and coupling edges on their original parents.
    pub(super) fn exchange_three(
        &mut self,
        system: &System,
        score: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64)>> {
        let spins = &system.spins;
        if spins.len() > 6 || system.couplings.is_empty() || self.quantum.is_clustered() {
            return Ok(None);
        }
        let labels = system.component_labels();
        // A fitted center can lie on a single strong transition. Recenter
        // from positive signal only when the whole window is isolated.
        let mut sites = Vec::new();
        for (i, s) in spins.iter().enumerate() {
            if !free(&self.prior.spins[i]) || self.shift_members(i).len() != 1 {
                continue;
            }
            // Collect the tails of broad envelopes up to the midpoint with
            // the nearest neighbor. Skip unresolved or truncated envelopes.
            let half_hz = spins
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .map(|(_, t)| 0.5 * (s.ppm - t.ppm).abs() * self.mhz)
                .fold(50.0, f64::min);
            let radius = half_hz / self.grid.hz;
            let center = self.grid.index(s.ppm);
            if half_hz < 20.0 || center < radius || center + radius >= self.data.len() as f64 {
                continue;
            }
            let mut mass = 0.;
            let mut moment = 0.;
            for k in (center - radius).ceil() as usize..=(center + radius).floor() as usize {
                let weight = self.data[k].max(0.);
                mass += weight;
                moment += weight * (k as f64 - center);
            }
            if mass > 0. {
                sites.push((i, s.ppm + self.grid.step * moment / mass));
            }
        }
        let mut starts = Vec::new();
        for (a, &(i, x)) in sites.iter().enumerate() {
            for (b, &(j, y)) in sites[..a].iter().enumerate() {
                for &(k, z) in &sites[..b] {
                    if [j, k].iter().any(|&m| {
                        labels[m] != labels[i]
                            || spins[i].count != spins[m].count
                            || spins[i].copies != spins[m].copies
                    }) {
                        continue;
                    }
                    for values in [[y, z, x], [z, x, y]] {
                        if cancelled() {
                            return Err("Fit cancelled".into());
                        }
                        let mut trial = system.clone();
                        for (m, v) in [i, j, k].into_iter().zip(values) {
                            trial.spins[m].ppm = v;
                        }
                        if [i, j, k].iter().any(|&m| {
                            let prior = &self.prior.spins[m];
                            (trial.spins[m].ppm - prior.ppm).abs() > 3.5 * prior.sigma_ppm
                        }) {
                            continue;
                        }
                        let value = self.evaluate(&trial)?.0;
                        starts.push((trial, value));
                    }
                }
            }
        }
        // A new placement may lose before its incident J values settle.
        // Bound the extra search independently of the number of cycles.
        starts.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut best = score;
        let mut proposal = None;
        for (trial, value) in starts.into_iter().take(2) {
            let (mut settled, mut cost) = self.refine(trial, value, cancelled)?;
            if let Some(polished) = self.polish(&mut settled, cancelled)? {
                cost = polished;
            }
            if cost < best - 1e-5 {
                best = cost;
                proposal = Some((settled, cost));
            }
        }
        Ok(proposal)
    }

    // Read one resolved one-proton multiplet with up to four single-proton
    // partners as a first-order pattern: its center and every attribution of
    // its splittings to the site's couplings that stays within their bounds.
    fn read_multiplet(&self, current: &System, s: usize, regions: &[Region]) -> Option<Reading> {
        let prior = &self.prior.spins[s];
        if self.shift_members(s).len() > 1 {
            return None;
        }
        let touches = |j: &&super::Coupling| j.a == s || j.b == s;
        let edges: Vec<_> = self
            .coordinates
            .iter()
            .filter_map(|c| match c.parameter {
                Parameter::Coupling(k) if self.coupling_members(k).len() == 1 => {
                    touches(&&current.couplings[k]).then_some((*c, k))
                }
                _ => None,
            })
            .collect();
        if !free(prior)
            || prior.count != 1
            || !(1..=splittings::MAX_DEGREE).contains(&edges.len())
            || current.couplings.iter().filter(touches).count() != edges.len()
            || current
                .couplings
                .iter()
                .filter(touches)
                .any(|j| current.spins[j.a + j.b - s].count != 1)
        {
            return None;
        }
        let span = |r: &Region| {
            let ppm = r.peaks.iter().map(|p| p.0);
            let margin = 3. / self.mhz;
            ppm.clone().fold(f64::INFINITY, f64::min) - margin
                ..=ppm.fold(f64::NEG_INFINITY, f64::max) + margin
        };
        // Other sites in the same envelope make its line pattern ambiguous.
        let region = regions.iter().find(|r| {
            let span = span(r);
            (0..current.spins.len()).all(|i| span.contains(&current.spins[i].ppm) == (i == s))
        })?;
        let pattern = splittings::proposals(&region.peaks, self.mhz, edges.len(), region.width);
        let mut orders = vec![vec![]];
        for _ in 0..edges.len() {
            let mut longer = Vec::new();
            for order in &orders {
                for pick in (0..edges.len()).filter(|pick| !order.contains(pick)) {
                    longer.push([order.as_slice(), &[pick]].concat());
                }
            }
            orders = longer;
        }
        let mut options: Vec<(f64, Vec<f64>)> = Vec::new();
        for (guess, &center) in pattern.guesses.iter().zip(&pattern.centers) {
            let center = center.clamp(
                prior.ppm - 3.5 * prior.sigma_ppm,
                prior.ppm + 3.5 * prior.sigma_ppm,
            );
            for order in &orders {
                let option: Vec<_> = edges
                    .iter()
                    .zip(order)
                    .map(|((c, _), &pick)| {
                        if guess[pick] == 0.0 {
                            0.0
                        } else {
                            guess[pick].copysign(c.center)
                        }
                    })
                    .collect();
                let inside = option
                    .iter()
                    .zip(&edges)
                    .all(|(hz, (c, _))| (hz - c.center).abs() <= c.radius);
                if inside && options.iter().all(|old| old.1 != option) {
                    options.push((center, option));
                }
            }
        }
        if options.is_empty() {
            return None;
        }
        let bound = |ppm: f64| (self.grid.index(ppm).round().max(0.) as usize).min(self.data.len());
        let (a, b) = (bound(*span(region).start()), bound(*span(region).end()));
        Some(Reading {
            site: s,
            window: a.min(b)..a.max(b),
            width: region.width,
            similarity: pattern.similarity,
            edges,
            options,
        })
    }

    // A sharp tall singlet fixes the shared linewidth. Multiplets broadened
    // by unresolved couplings or exchange then look alike under every
    // attribution of their splittings: no narrow model line fits a broad
    // measured one. Start each width group holding a resolved multiplet at
    // the measured width of its lines. test_widths refines these factors and
    // decides whether they are kept.
    fn measure_widths(&mut self, system: &System, readings: &[Reading]) {
        if system.linewidth_hz < 1.4 * self.grid.hz {
            return;
        }
        let mut factors = vec![1.; system.spins.len()];
        let floor = (1.3 * self.grid.hz / system.linewidth_hz).max(1. / 3.);
        for group in self.width_groups(system) {
            let read: Vec<_> = readings
                .iter()
                .filter(|r| group.contains(&r.site))
                .map(|r| r.width)
                .collect();
            if read.is_empty() {
                continue;
            }
            let mean = read.iter().sum::<f64>() / read.len() as f64;
            let factor = (mean / system.linewidth_hz).clamp(floor, 3.);
            for i in group {
                factors[i] = factor;
            }
        }
        if factors.iter().any(|f| f.ln().abs() > 0.12) {
            self.width_factors = factors;
        }
    }

    // How well the model reproduces the shape of each window, whatever its
    // height: the sum over windows of 1 - cos² between model and data.
    fn shape_misfit(&self, windows: &[Range<usize>]) -> f64 {
        let term = |w: &Range<usize>| {
            let (mut xy, mut xx, mut yy) = (0., 0., 0.);
            for i in w.clone() {
                xy += self.model[i] * self.data[i];
                xx += self.model[i].powi(2);
                yy += self.data[i].powi(2);
            }
            if xx > 0. && yy > 0. {
                1. - xy.max(0.).powi(2) / (xx * yy)
            } else {
                1.
            }
        };
        windows.iter().map(term).sum()
    }

    // Settle and compare trial attributions for a group of linked multiplets.
    // Under the whole-trace score a one-proton multiplet beside a tall
    // singlet weighs next to nothing, and an overlapped partner can gain more
    // from an unrelated peak than the resolved lines lose. So refine the
    // group on its own samples, and judge each trial by the shape of every
    // multiplet it touches, each counting alike: the group's own and those of
    // its coupling partners, which tell which neighbor causes which splitting.
    fn settle(
        &mut self,
        current: &mut System,
        group: &[&Reading],
        cancelled: &impl Fn() -> bool,
    ) -> Result<bool> {
        let read = |site: usize| group.iter().any(|r| r.site == site);
        let edge = |k: usize| group.iter().any(|r| r.edges.iter().any(|e| e.1 == k));
        let partner = |site: usize| {
            !read(site)
                && current
                    .couplings
                    .iter()
                    .enumerate()
                    .any(|(k, j)| edge(k) && (j.a == site || j.b == site))
        };
        let merge = |windows: &mut Vec<Range<usize>>| {
            windows.sort_unstable_by_key(|w| w.start);
            windows.dedup_by(|next, last| {
                let overlap = next.start <= last.end;
                if overlap {
                    last.end = last.end.max(next.end);
                }
                overlap
            });
        };
        let mut own: Vec<_> = group.iter().map(|r| r.window.clone()).collect();
        let half = 20. / self.grid.hz;
        let bound = |x: f64| (x.round().max(0.) as usize).min(self.data.len());
        let mut partners: Vec<_> = (0..current.spins.len())
            .filter(|&site| partner(site))
            .map(|site| {
                let center = self.grid.index(current.spins[site].ppm);
                bound(center - half)..bound(center + half)
            })
            .collect();
        merge(&mut partners);
        let judged = [own.as_slice(), &partners].concat();
        merge(&mut own);
        let mut all = judged.clone();
        merge(&mut all);
        let subset = |trace: &Self, keep: &dyn Fn(Parameter) -> bool| -> Vec<usize> {
            (0..trace.coordinates.len())
                .filter(|&i| keep(trace.coordinates[i].parameter))
                .collect()
        };
        let measured = subset(self, &|p| match p {
            Parameter::Shift(site) => read(site),
            Parameter::Coupling(k) => edge(k),
            Parameter::Width => false,
        });
        // An unresolved partner still shapes these lines through strong
        // coupling to another partner. Let its shift and that coupling
        // follow, on its own samples too so that it stays on its signal.
        let nuisance = subset(self, &|p| match p {
            Parameter::Shift(site) => partner(site),
            Parameter::Coupling(k) => {
                let j = &current.couplings[k];
                partner(j.a) && partner(j.b)
            }
            Parameter::Width => false,
        });
        let whole = std::mem::take(&mut self.windows);
        let whole_scale = std::mem::replace(&mut self.sample_scale, vec![1.0; self.data.len()]);
        let whole_blank = std::mem::replace(&mut self.blank, self.unweighted_blank);
        let refine = |trace: &mut Self,
                      trial: System,
                      windows: &Vec<Range<usize>>,
                      coordinates: &[usize]|
         -> Result<(f64, System)> {
            trace.windows.clone_from(windows);
            let value = trace.evaluate(&trial)?.0;
            let trial = trace.refine_subset(trial, value, coordinates, cancelled)?.0;
            trace.evaluate(&trial)?;
            Ok((trace.shape_misfit(&judged), trial))
        };
        let settle = |trace: &mut Self, trial: System| -> Result<(f64, System)> {
            let trial = refine(trace, trial, &own, &measured)?.1;
            // Two strongly coupled partners split the lines of this group
            // further. Clean first-order multiplets rule that out, and no
            // small step leaves it, so also try their coupling near zero.
            let mut weak = trial.clone();
            for &i in &nuisance {
                let c = trace.coordinates[i];
                if matches!(c.parameter, Parameter::Coupling(_)) {
                    let value = c.parameter.value(&weak);
                    trace.move_coord(c, &mut weak, -value);
                }
            }
            let mut best = refine(trace, trial, &all, &nuisance)?;
            if !nuisance.is_empty() {
                let other = refine(trace, weak, &all, &nuisance)?;
                if other.0 < best.0 {
                    best = other;
                }
            }
            refine(trace, best.1, &own, &measured)
        };
        let result = (|| -> Result<(f64, Vec<(f64, System)>)> {
            let mut ranked = Vec::new();
            for choice in consistent(group) {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let mut trial = current.clone();
                let mut seen = vec![0.; trial.couplings.len()];
                for (reading, &pick) in group.iter().zip(&choice) {
                    let (center, option) = &reading.options[pick];
                    trial.spins[reading.site].ppm = *center;
                    for (&(_, k), &hz) in reading.edges.iter().zip(option) {
                        // Average the two readings of a shared coupling.
                        let j = &mut trial.couplings[k].hz;
                        *j = (*j * seen[k] + hz) / (seen[k] + 1.);
                        seen[k] += 1.;
                    }
                }
                self.evaluate(&trial)?;
                ranked.push((self.shape_misfit(&judged), trial));
            }
            ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
            // A trial that reads every coupling as the incumbent has it
            // would only settle the incumbent again.
            ranked.retain(|(_, trial)| {
                let moved = |(j, k): (&Coupling, &Coupling)| (j.hz - k.hz).abs() > SHARED_HZ;
                trial.couplings.iter().zip(&current.couplings).any(moved)
            });
            if ranked.is_empty() {
                return Ok((0., vec![]));
            }
            // The incumbent competes on equal terms, settled in the same way.
            let incumbent = settle(self, current.clone())?.0;
            let mut settled = Vec::new();
            for (_, trial) in ranked.into_iter().take(2) {
                settled.push(settle(self, trial)?);
            }
            Ok((incumbent, settled))
        })();
        self.windows = whole;
        self.sample_scale = whole_scale;
        self.blank = whole_blank;
        let (incumbent, settled) = result?;
        // Distance of the group's couplings from their priors.
        let strain = |system: &System| {
            self.coordinates
                .iter()
                .filter(|c| matches!(c.parameter, Parameter::Coupling(k) if edge(k)))
                .map(|c| ((c.parameter.value(system) - c.center) / c.radius).powi(2))
                .sum::<f64>()
        };
        let least = settled.iter().map(|t| t.0).fold(f64::INFINITY, f64::min);
        if least >= (1. - TIE) * incumbent {
            return Ok(false);
        }
        // Lines cannot always tell which neighbor causes which splitting.
        // Among attributions that fit alike, prefer the one nearest the priors.
        let Some((_, chosen)) = settled
            .into_iter()
            .filter(|t| t.0 <= (1. + TIE) * least)
            .min_by(|a, b| strain(&a.1).total_cmp(&strain(&b.1)))
        else {
            return Ok(false);
        };
        *current = chosen;
        // A coupling read alike in two clean multiplets is a measurement.
        // Hold these multiplets near the measured values, so that the
        // whole-trace refinement cannot trade them for an overlapped region.
        if group.iter().all(|r| r.similarity >= MATCHED) {
            let width = current.linewidth_hz;
            for i in measured {
                let c = &mut self.coordinates[i];
                let sigma = match c.parameter {
                    Parameter::Shift(_) => width.max(1.) / self.mhz / 3.5,
                    _ => MEASURED_HZ,
                };
                // Never widen a narrower prior or extend past the original bounds,
                // while keeping the penalty centered on the measured value.
                let new_radius = 3.5 * sigma;
                if new_radius < c.radius {
                    let val = c.parameter.value(current);
                    c.penalty *= (c.radius / new_radius).powi(2);
                    c.radius = new_radius;
                    c.center = val;
                    c.lo = c.lo.max(val - new_radius);
                    c.hi = c.hi.min(val + new_radius);
                }
            }
        }
        Ok(true)
    }

    // A coupling seen in two resolved multiplets must read the same in both.
    // Changing one multiplet alone would spoil its partner, so the multiplets
    // linked by shared couplings are attributed together, including those
    // with four neighbors. Each multiplet is simulated at the measured width
    // of its own lines: a tall sharp singlet fixes the common width, and no
    // narrow model line can tell attributions of a broader multiplet apart.
    // Returns None, leaving the widths untouched, if no group improves.
    pub(super) fn match_linked(
        &mut self,
        system: &System,
        regions: &[Region],
        measured_widths: bool,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<System>> {
        let mut current = system.clone();
        let mut found = false;
        let seeded = measured_widths && self.width_factors.is_empty();
        // A second pass revisits groups whose neighbors changed after them.
        for pass in 0..2 {
            let readings: Vec<_> = (0..current.spins.len())
                .filter_map(|s| self.read_multiplet(&current, s, regions))
                .collect();
            if pass == 0 && seeded {
                self.measure_widths(&current, &readings);
            }
            let mut changed = false;
            for group in linked(&readings) {
                changed |= self.settle(&mut current, &group, cancelled)?;
            }
            found |= changed;
            if !changed {
                break;
            }
        }
        if seeded && !found {
            self.width_factors.clear();
        }
        Ok(found.then_some(current))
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
                if self.shift_members(s).len() > 1 {
                    continue;
                }
                let edges: Vec<_> = self
                    .coordinates
                    .iter()
                    .filter_map(|c| match c.parameter {
                        Parameter::Coupling(k) if self.coupling_members(k).len() == 1 => {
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
                            let hz = if guess[pick] == 0.0 {
                                0.0
                            } else {
                                guess[pick].copysign(c.center)
                            };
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
                Parameter::Coupling(k) if self.coupling_members(k).len() == 1 => Some((*c, k)),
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
                let pos = self.sample_scale[k] * (self.data[k] - scale * self.model[k]).max(0.0);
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
            for i in 0..self.prior.spins.len() {
                let prior = self.prior.spins[i].clone();
                if !free(&prior) || self.ties.shift_rep[i] != i {
                    continue;
                }
                let members = self.shift_members(i).to_vec();
                let cur_ppm = current.spins[i].ppm;
                // Rank candidate targets per site by residual mass minus prior penalty
                // and probe only the top 6 targets (bounds worst-case evaluations).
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
                for &(center_ppm, _) in site_targets.iter().take(6) {
                    for offset in [0.0, -probe_step, probe_step] {
                        let target_ppm = (center_ppm + offset).clamp(
                            prior.ppm - 3.5 * prior.sigma_ppm,
                            prior.ppm + 3.5 * prior.sigma_ppm,
                        );
                        if cancelled() {
                            return Err("Fit cancelled".into());
                        }
                        let mut trial = current.clone();
                        for &m in &members {
                            trial.spins[m].ppm = target_ppm;
                        }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spin::Coordinate;

    fn reading(site: usize, edges: &[usize], options: &[&[f64]]) -> Reading {
        let coordinate = |k: usize| Coordinate::new(Parameter::Coupling(k), 0., 15., 0.);
        Reading {
            site,
            window: 0..1,
            width: 1.,
            similarity: 1.,
            edges: edges.iter().map(|&k| (coordinate(k), k)).collect(),
            options: options.iter().map(|hz| (0., hz.to_vec())).collect(),
        }
    }

    #[test]
    fn multiplets_sharing_a_coupling_are_attributed_together() {
        // Sites 0 and 1 share coupling 7. Site 2 shares none with them.
        let readings = [
            reading(0, &[7, 3], &[&[11.2, 3.8], &[3.8, 11.2]]),
            reading(1, &[5, 7], &[&[8.0, 3.6], &[3.6, 8.0]]),
            reading(2, &[9], &[&[6.]]),
        ];
        let groups = linked(&readings);
        assert_eq!(groups.len(), 1);
        let sites: Vec<_> = groups[0].iter().map(|r| r.site).collect();
        assert_eq!(sites, [0, 1]);
        // Only 3.8 and 3.6 Hz read the shared coupling alike.
        assert_eq!(consistent(&groups[0]), [[1, 0]]);
    }

    #[test]
    fn consistent_attributions_rank_by_agreement_of_shared_couplings() {
        let group = [
            reading(0, &[1, 2], &[&[8.0, 7.5], &[7.5, 8.0]]),
            reading(1, &[1], &[&[7.6], &[2.0]]),
        ];
        let group: Vec<_> = group.iter().collect();
        // 7.5 against 7.6 Hz agrees better than 8.0 against 7.6 Hz. A 2 Hz
        // reading of the shared coupling fits neither.
        assert_eq!(consistent(&group), [[1, 0], [0, 0]]);
    }

    #[test]
    fn empty_option_reading_from_read_multiplet_is_dropped() {
        // Build a real Trace where sites 0 and 1 share a 7 Hz doublet (in-bounds)
        // and site 2 shares an 8 Hz coupling with site 0 whose prior bound is
        // far away (center 20 Hz, radius 1 Hz). read_multiplet must return None
        // for site 2 so it cannot poison the linked (0, 1) reading group.
        let site = |ppm| super::super::Spin {
            ppm,
            count: 1,
            sigma_ppm: 0.2,
            pinned: false,
            copies: 1,
        };
        let system = System {
            spins: vec![site(1.5), site(2.5), site(3.5)],
            couplings: vec![
                Coupling {
                    a: 0,
                    b: 1,
                    hz: 7.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 0,
                    b: 2,
                    hz: 8.0,
                    sigma_hz: 2.0,
                },
            ],
            linewidth_hz: 0.8,
        };
        let ppm: Vec<f64> = (0..=8_000).map(|i| 0.5 + i as f64 * 5e-4).collect();
        let mhz = 400.0;
        let measured = super::super::simulate(&system, &ppm, mhz).unwrap();
        let regions = super::super::regions::discover(&ppm, &measured, mhz);
        let mut trace = test_trace(&system, &ppm, &measured, mhz);
        trace.coordinates = vec![
            Coordinate::new(Parameter::Coupling(0), 7.0, 7.0, 0.),
            // Tight bound on coupling 1 so site 2 has zero valid options.
            Coordinate::new(Parameter::Coupling(1), 25.0, 1.0, 0.),
        ];
        assert!(trace.read_multiplet(&system, 2, &regions).is_none());
    }

    fn test_trace<'a>(system: &'a System, ppm: &[f64], measured: &[f64], mhz: f64) -> Trace<'a> {
        let max = measured.iter().copied().fold(0.0_f64, f64::max);
        let data: Vec<f64> = measured.iter().map(|&y| y / max).collect();
        let grid = super::super::Grid::new(ppm, mhz).unwrap();
        let blank: f64 = data.iter().copied().map(loss).sum();
        Trace {
            prior: system,
            ties: crate::structure::SymmetryTies::trivial(
                system.spins.len(),
                system.couplings.len(),
            ),
            quantum: super::super::quantum::Hamiltonian::new(system, true).unwrap(),
            coordinates: vec![],
            mhz,
            grid,
            windows: std::iter::once(0..data.len()).collect(),
            sample_scale: vec![1.0; data.len()],
            data,
            blank,
            unweighted_blank: blank,
            peaks: vec![],
            model: vec![0.0; ppm.len()],
            karplus_pairs: vec![],
            width_factors: vec![],
            gaussian_fraction: 0.0,
            evaluations: 0,
        }
    }

    #[test]
    fn partial_placement_reserves_edited_sites_and_matches_singlets_without_moving_lines() {
        let prior = System {
            spins: (0..5)
                .map(|i| super::super::Spin {
                    ppm: if i == 4 { 1.22 } else { 1.3 },
                    count: 3,
                    copies: 1,
                    pinned: i == 4,
                    sigma_ppm: 0.4,
                })
                .collect(),
            couplings: vec![],
            linewidth_hz: 1.,
        };
        let mut model = prior.clone();
        for (site, center) in model.spins.iter_mut().zip([1.55, 1.10, 1.45, 1.05, 1.22]) {
            site.ppm = center;
        }
        let ppm: Vec<_> = (0..=2000).map(|i| 0.8 + i as f64 * 0.0005).collect();
        let measured = super::super::simulate(&model, &ppm, 400.).unwrap();
        let mut trace = test_trace(&prior, &ppm, &measured, 400.);
        trace.peaks = vec![500, 600, 840, 1300, 1500];
        let mut initial = prior.clone();
        initial.spins[0].ppm = 1.101;
        initial.spins[1].ppm = 1.049;
        for seed in [
            trace.seed(&initial, false, 1., &|| false).unwrap(),
            trace.area_start(&initial, 1., 1., &|| false).unwrap(),
        ] {
            for i in [0, 1, 4] {
                assert_eq!(seed.spins[i].ppm, initial.spins[i].ppm);
                assert_eq!(seed.spins[i].pinned, initial.spins[i].pinned);
            }
            assert!(seed.spins[2..4].iter().all(|s| s.ppm > 1.4));
        }
        assert!(trace.align_singlets(&initial, &mut model));
        assert_eq!(model.spins[0].ppm, 1.10);
        assert_eq!(model.spins[1].ppm, 1.05);
        assert_eq!(model.spins[4].ppm, 1.22);
        let matched = super::super::simulate(&model, &ppm, 400.).unwrap();
        assert!(
            matched
                .iter()
                .zip(&measured)
                .all(|(x, y)| (x - y).abs() < 1e-10)
        );
    }

    #[test]
    fn three_way_exchange_recenters_resolved_envelopes_and_respects_locks() {
        let mhz = 500.;
        let mut chain = System {
            spins: [1.2, 1.5, 1.8]
                .map(|ppm| super::super::Spin {
                    ppm,
                    count: 2,
                    sigma_ppm: 0.4,
                    pinned: false,
                    copies: 1,
                })
                .to_vec(),
            couplings: [5., 9.]
                .into_iter()
                .enumerate()
                .map(|(a, hz)| Coupling {
                    a,
                    b: a + 1,
                    hz,
                    sigma_hz: 0.,
                })
                .collect(),
            linewidth_hz: 1.2,
        };
        let mut ppm: Vec<_> = (0..=2200).map(|i| 0.95 + i as f64 * 0.0005).collect();
        for order in [[1, 2, 0], [2, 0, 1]] {
            let y = super::super::simulate(&chain, &ppm, mhz).unwrap();
            let mut trapped = chain.clone();
            for (s, i) in trapped.spins.iter_mut().zip(order) {
                s.ppm = chain.spins[i].ppm + 3. / mhz;
            }
            let mut trace = test_trace(&chain, &ppm, &y, mhz);
            trace.coordinates = chain
                .spins
                .iter()
                .enumerate()
                .map(|(i, s)| Coordinate::new(Parameter::Shift(i), s.ppm, 3.5 * s.sigma_ppm, 0.))
                .collect();
            let cost = trace.evaluate(&trapped).unwrap().0;
            assert!(trace.exchange_three(&trapped, cost, &|| true).is_err());
            let (rescued, score) = trace
                .exchange_three(&trapped, cost, &|| false)
                .unwrap()
                .unwrap();
            assert!(score < 0.01 * cost);
            for (a, b) in rescued.spins.iter().zip(&chain.spins) {
                assert!((a.ppm - b.ppm).abs() * mhz < 0.05);
            }
            trapped.spins[0].pinned = true;
            let mut locked = test_trace(&trapped, &ppm, &y, mhz);
            assert!(
                locked
                    .exchange_three(&trapped, cost, &|| false)
                    .unwrap()
                    .is_none()
            );
            ppm.reverse();
        }
        chain.spins[0].sigma_ppm = 0.001;
        let y = super::super::simulate(&chain, &ppm, mhz).unwrap();
        let mut bounded = test_trace(&chain, &ppm, &y, mhz);
        assert!(
            bounded
                .exchange_three(&chain, 1., &|| false)
                .unwrap()
                .is_none()
        );
    }
}
