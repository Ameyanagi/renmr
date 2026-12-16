//! Additional whole-structure starts using the available integrated signal.
//! Peak heights alone can place several unrelated groups on one sharp methyl.
//! During placement each proposed site spends part of the observed area.
//! The experiments may be nonquantitative. These guesses compete with the
//! height-based starts under exactly the same quantum objective.
use super::{
    Coupling, Parameter, Result, System, Trace, free, regions::Region, seed_template, splittings,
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

    // Read one resolved one-proton multiplet with up to four single-proton
    // partners as a first-order pattern: its center and every attribution of
    // its splittings to the site's couplings that stays within their bounds.
    fn read_multiplet(&self, current: &System, s: usize, regions: &[Region]) -> Option<Reading> {
        let prior = &self.prior.spins[s];
        let touches = |j: &&super::Coupling| j.a == s || j.b == s;
        let edges: Vec<_> = self
            .coordinates
            .iter()
            .filter_map(|c| match c.parameter {
                Parameter::Coupling(k) => touches(&&current.couplings[k]).then_some((*c, k)),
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
                    .map(|((c, _), &pick)| guess[pick].copysign(c.center))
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
                    c.move_by(&mut weak, -value);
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
                // Never widen a narrower prior.
                if 3.5 * sigma < c.radius {
                    c.penalty *= (c.radius / (3.5 * sigma)).powi(2);
                    c.radius = 3.5 * sigma;
                    c.center = c.parameter.value(current);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spin::Coordinate;

    fn reading(site: usize, edges: &[usize], options: &[&[f64]]) -> Reading {
        let coordinate = |k: usize| Coordinate {
            parameter: Parameter::Coupling(k),
            center: 0.,
            radius: 15.,
            penalty: 0.,
        };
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
}
