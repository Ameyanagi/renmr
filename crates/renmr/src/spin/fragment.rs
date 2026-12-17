//! Search small coupled fragments without supplying peak assignments.
use super::{
    Coupling, Fit, Grid, Hamiltonian, System,
    regions::{self, Region},
    splittings,
};
use crate::{
    Result,
    structure::{Molecule, Prediction},
};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FragmentFit {
    /// Signal-derived starting point for local refinement, in parent atom order.
    pub start: Prediction,
    pub fit: Fit,
    /// Relative L2 error over the union of fixed local windows.
    pub window_error: f64,
    /// Alternative placement before any satellite trial, in the same
    /// site order as the winning fit. None means no close finalist.
    pub alternative: Option<FragmentAlternative>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FragmentAlternative {
    pub shifts_ppm: Vec<f64>,
    pub window_error: f64,
}

fn expand(molecule: &Molecule) -> Result<(Prediction, Vec<usize>)> {
    let mut model = molecule.predict_pooled("1H")?;
    // Ignore isolated parents only in an explicitly local search. A second
    // coupled group is never silently discarded.
    let coupled: Vec<_> = (0..model.atom_ids.len())
        .map(|i| model.system.couplings.iter().any(|j| j.a == i || j.b == i))
        .collect();
    let include = |i: usize| coupled[i] || model.atom_ids.len() == 1;
    let n: usize = model
        .system
        .spins
        .iter()
        .enumerate()
        .filter(|(i, _)| include(*i))
        .map(|(_, s)| s.count)
        .sum();
    if !(2..=5).contains(&n)
        || model
            .system
            .spins
            .iter()
            .enumerate()
            .any(|(i, s)| include(i) && s.count > 2)
        || model.atom_ids.iter().enumerate().any(|(i, ids)| {
            include(i)
                && !molecule
                    .atoms
                    .iter()
                    .any(|a| a.id == ids[0] && a.element == "C")
        })
    {
        return Err("Select a connected fragment of 2–5 protons on CH or CH₂ groups".into());
    }
    let omitted = coupled.iter().filter(|&&c| !c).count();
    let mut parents = vec![];
    let ids = std::mem::take(&mut model.atom_ids);
    for (p, spin) in std::mem::take(&mut model.system.spins)
        .into_iter()
        .enumerate()
    {
        if ids.len() > 1 && !coupled[p] {
            continue;
        }
        for k in 0..spin.count {
            parents.push(p);
            let mut site = spin.clone();
            site.count = 1;
            model.system.spins.push(site);
            let mut atoms = vec![ids[p][0]];
            atoms.extend(ids[p].get(k + 1));
            model.atom_ids.push(atoms);
        }
    }
    let original = std::mem::take(&mut model.system.couplings);
    for (b, &pb) in parents.iter().enumerate() {
        for (a, &pa) in parents[..b].iter().enumerate() {
            let (hz, sigma_hz) = if pa == pb {
                (-12., 3.)
            } else if let Some(j) = original.iter().find(|j| j.a == pa && j.b == pb) {
                (j.hz, j.sigma_hz)
            } else {
                continue;
            };
            model.system.couplings.push(Coupling { a, b, hz, sigma_hz });
        }
    }
    let mut connected = vec![false; n];
    connected[0] = true;
    for _ in 1..n {
        for j in &model.system.couplings {
            if connected[j.a] || connected[j.b] {
                connected[j.a] = true;
                connected[j.b] = true;
            }
        }
    }
    if !connected.iter().all(|&c| c) {
        return Err("Choose one coupled spin fragment".into());
    }
    model.warnings = molecule.warnings.clone();
    if omitted > 0 && ids.len() > 1 {
        model.warnings.push(format!(
            "Local search excludes {omitted} uncoupled parent sites from the drawing."
        ));
    }
    model.warnings.push("Signal-derived fragment search. Separate CH₂ shifts are hypotheses. Geminal J assumed negative and other J positive. Site labels do not establish stereochemistry.".into());
    Ok((model, parents))
}

// In a resolved three-spin triangle each apparent splitting occurs at
// both ends of one edge. The three outer spans give the sum of the two
// magnitudes at each site, so half their total minus the opposite span
// gives each |J|. Check the inner lines too before trusting the match.
fn triangle_guess(
    layout: &[usize],
    patterns: &[Vec<splittings::Pattern>],
) -> Option<([f64; 3], f64)> {
    let &[a, b, c] = layout else { return None };
    if a == b || b == c || c == a {
        return None;
    }
    let mut spans = [0.; 3];
    for (i, &k) in layout.iter().enumerate() {
        let &[x, y] = patterns[i][k].guesses.first()?.as_slice() else {
            return None;
        };
        // A zero pads an unresolved splitting. Matching two such zeros
        // would mistake unrelated doublets for a fully connected triangle.
        if x == 0. {
            return None;
        }
        spans[i] = x + y;
    }
    let total = spans.iter().sum::<f64>() * 0.5;
    let [ab, ac, bc] = [spans[2], spans[1], spans[0]].map(|span| total - span);
    let mut mismatch = 0.0_f64;
    for (i, small) in [ab.min(ac), ab.min(bc), ac.min(bc)].into_iter().enumerate() {
        if small <= 0. {
            return None;
        }
        mismatch = mismatch.max((patterns[i][layout[i]].guesses[0][0] - small).abs());
    }
    Some(([ab, ac, bc], mismatch))
}

// A single crowded envelope may contain two protons. Rank assignments by
// measured multiplet evidence, approximate equal areas per proton and soft
// chemical distances. Penalize disagreement gently for unusual environments.
fn layouts(
    r: &[Region],
    system: &System,
    parents: &[usize],
    patterns: &[Vec<splittings::Pattern>],
) -> Vec<(f64, Vec<usize>)> {
    let n = parents.len();
    let mut out = vec![];
    let mut candidates = vec![];
    let mut costs = vec![];
    for (spin, proposals) in system.spins.iter().zip(patterns) {
        let cost: Vec<_> = r
            .iter()
            .zip(proposals)
            .map(|(region, pattern)| {
                let shift = (spin.ppm - region.center) / spin.sigma_ppm.max(0.3);
                // Heavy-tailed shift cost. A metal or an unusual local environment
                // can invalidate a drawing-derived prior by several ppm.
                let shape = if pattern.guesses.is_empty() {
                    0.65
                } else {
                    pattern.similarity
                };
                0.25 * (shift * shift / 3.).ln_1p() + 3. * (1. - shape)
            })
            .collect();
        let mut ids: Vec<_> = (0..r.len()).collect();
        ids.sort_by(|&a, &b| cost[a].total_cmp(&cost[b]));
        // All region triples are affordable, and dropping a weak member
        // before checking its partners can lose the only consistent network.
        if n != 3 || system.couplings.len() != 3 {
            ids.truncate(5);
        }
        for j in 0..4.min(r.len()) {
            if !ids.contains(&j) {
                ids.push(j);
            }
        }
        costs.push(cost);
        candidates.push(ids);
    }
    let mut assignment = vec![0; n];
    let mut counts = vec![0; r.len()];
    for mut code in 0..candidates.iter().map(Vec::len).product::<usize>() {
        counts.fill(0);
        for (index, list) in assignment.iter_mut().zip(&candidates) {
            *index = list[code % list.len()];
            counts[*index] += 1;
            code /= list.len();
        }
        if counts.iter().filter(|&&x| x != 0).count() < n - 1
            || assignment
                .windows(2)
                .zip(parents.windows(2))
                .any(|(ij, p)| p[0] == p[1] && ij[0] > ij[1])
            || r.iter()
                .enumerate()
                .any(|(i, x)| counts[i] == 2 && x.peaks.len() < 3)
        {
            continue;
        }
        let mut penalty = 0.;
        let mut area = vec![];
        for (i, region) in r.iter().enumerate() {
            if counts[i] == 0 {
                continue;
            }
            area.push((region.area / counts[i] as f64).ln());
            penalty += 0.12 * (r[0].quality / region.quality).ln();
        }
        let mean = area.iter().sum::<f64>() / area.len() as f64;
        penalty += area.iter().map(|a| (a - mean).powi(2)).sum::<f64>();
        for (i, &j) in assignment.iter().enumerate() {
            let x = r[j].center;
            penalty += costs[i][j];
            if i > 0 && parents[i - 1] == parents[i] {
                // Two shifts from the same parent share its environment.
                // Scale their soft separation cost by its shift uncertainty.
                let spread = system.spins[i].sigma_ppm.max(0.3);
                penalty += ((x - r[assignment[i - 1]].center) / spread).powi(2).ln_1p();
            }
        }
        if let Some((_, mismatch)) = triangle_guess(&assignment, patterns) {
            // Give joint consistency the weight of one region's shape.
            let width = assignment.iter().map(|&k| r[k].width).sum::<f64>() / 3.;
            penalty -= 3. / (1. + (mismatch / width).powi(2));
        }
        out.push((penalty, assignment.clone()));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    // A triangle's spans identify the three signals, but not which two
    // share a parent. Keep the other labels for the leading triangle in
    // the search so a close alternative can survive crowded spectra.
    if let Some((_, best)) = out.first()
        && triangle_guess(best, patterns).is_some()
    {
        let signals = best.clone();
        out.sort_by_key(|(_, layout)| !signals.iter().all(|k| layout.contains(k)));
    }
    out.truncate(20);
    out
}

struct Patch {
    grid: Grid,
    data: Vec<f64>,
    power: f64,
    trace: Vec<f64>,
}

// Deterministic differential evolution. Shifts are optimized in Hz relative
// to the detected envelope so a single step scale works at different fields.
struct Random(u64);
impl Random {
    fn draw(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn pick(&mut self, n: usize) -> usize {
        (self.draw() * n as f64) as usize
    }
}

struct Search {
    placement: Vec<usize>,
    bounds: Vec<(f64, f64)>,
    population: Vec<(f64, Vec<f64>)>,
    penalty: f64,
}

impl Search {
    fn new(
        placement: Vec<usize>,
        penalty: f64,
        patterns: &[Vec<splittings::Pattern>],
        system: &System,
        rng: &mut Random,
    ) -> Self {
        let n = placement.len();
        let mut bounds = vec![];
        let mut suggestions = vec![];
        for (i, &k) in placement.iter().enumerate() {
            let shared = placement.iter().filter(|&&j| j == k).count() > 1;

            let range = if shared { 14. } else { 4. };
            bounds.push((-range, range));
            let indices: Vec<_> = system
                .couplings
                .iter()
                .enumerate()
                .filter_map(|(l, j)| (j.a == i || j.b == i).then_some(l))
                .collect();
            if !shared {
                let guesses = &patterns[i][k].guesses;
                if !guesses.is_empty() {
                    suggestions.push((indices, guesses));
                }
            }
        }
        for j in &system.couplings {
            bounds.push(if j.hz < 0. { (-19., -4.) } else { (0., 16.) });
        }
        let mut population = vec![];
        for trial in 0..48 {
            let mut x: Vec<_> = bounds
                .iter()
                .map(|&(lo, hi)| lo + (hi - lo) * rng.draw())
                .collect();
            for i in 0..n {
                if let Some(j) = placement[..i].iter().position(|&k| k == placement[i]) {
                    x[i] = -x[j] + (rng.draw() - 0.5) * 3.;
                } else if bounds[i].1 <= 4. && trial % 2 == 0 {
                    x[i] *= 0.25;
                }
            }
            if trial % 3 == 0 {
                for (v, j) in x[n..].iter_mut().zip(&system.couplings) {
                    *v = j.hz + 2. * j.sigma_hz * (rng.draw() - 0.5);
                }
            }
            if trial % 4 != 0 {
                for (idx, guesses) in &suggestions {
                    let mut values = guesses[rng.pick(guesses.len().min(3))].clone();
                    for &l in idx {
                        let j = rng.pick(values.len());
                        x[n + l] = system.couplings[l].hz.signum() * values.swap_remove(j);
                    }
                }
            }
            if trial == 0
                && let Some((js, _)) = triangle_guess(&placement, patterns)
            {
                x[..n].fill(0.);
                for ((value, edge), j) in x[n..].iter_mut().zip(&system.couplings).zip(js) {
                    *value = j * edge.hz.signum();
                }
            }
            for (v, &(lo, hi)) in x.iter_mut().zip(&bounds) {
                *v = v.clamp(lo, hi);
            }
            population.push((f64::INFINITY, x));
        }
        Self {
            placement,
            bounds,
            population,
            penalty,
        }
    }

    // Similar splittings can be attributed to the wrong edge. Exchange the
    // magnitude on a shared edge with a splitting at either or both ends.
    // Preserve the assumed signs and reoptimize the entire network.
    fn exchange(
        &mut self,
        system: &System,
        mut evaluate: impl FnMut(&[f64]) -> Result<f64>,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        let n = self.placement.len();
        let edges = &system.couplings;
        let base = &self.population[0].1;
        let mut seeds = vec![self.population[0].clone()];
        for (k, edge) in edges.iter().enumerate() {
            let incident = |site| {
                edges
                    .iter()
                    .enumerate()
                    .filter_map(move |(i, e)| (e.a == site || e.b == site).then_some(n + i))
            };
            for a in incident(edge.a) {
                for b in incident(edge.b) {
                    let shared = n + k;
                    if a == shared && b == shared {
                        continue;
                    }
                    let mut candidate = base.clone();
                    let mut sum = 0.;
                    let mut count = 0.;
                    for j in [a, b] {
                        if j != shared {
                            sum += base[j].abs();
                            count += 1.;
                            candidate[j] = base[shared].abs() * edges[j - n].hz.signum();
                        }
                    }
                    candidate[shared] = sum / count * edge.hz.signum();
                    if candidate
                        .iter()
                        .zip(&self.bounds)
                        .any(|(v, (lo, hi))| v < lo || v > hi)
                    {
                        continue;
                    }
                    seeds.push((evaluate(&candidate)?, candidate));
                }
            }
        }
        seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
        seeds.dedup_by(|a, b| a.1 == b.1);
        for (mut score, mut x) in seeds.into_iter().take(10) {
            for step in [0.6, 0.3, 0.15, 0.08, 0.04, 0.02] {
                if cancelled() {
                    return Err("Fragment search cancelled".into());
                }
                for (i, &(lo, hi)) in self.bounds.iter().enumerate() {
                    let v = x[i];
                    let mut best = v;
                    for sign in [-1., 1.] {
                        x[i] = (v + sign * step).clamp(lo, hi);
                        let cost = evaluate(&x)?;
                        if cost < score {
                            score = cost;
                            best = x[i];
                        }
                    }
                    x[i] = best;
                }
            }
            if score < self.population[0].0 {
                self.population[0] = (score, x);
            }
        }
        Ok(())
    }
}

mod methylene;

fn evolve(
    pop: &mut [(f64, Vec<f64>)],
    bounds: &[(f64, f64)],
    steps: usize,
    rng: &mut Random,
    mut evaluate: impl FnMut(&[f64]) -> Result<f64>,
    cancelled: &impl Fn() -> bool,
) -> Result<()> {
    for (score, x) in pop.iter_mut() {
        *score = evaluate(x)?;
    }
    let dim = bounds.len();
    let mut trial = vec![0.; dim];
    for _ in 0..steps {
        if cancelled() {
            return Err("Fragment search cancelled".into());
        }
        pop.sort_by(|a, b| a.0.total_cmp(&b.0));
        for i in 0..pop.len() {
            let best = rng.pick(pop.len() / 6);
            let a = rng.pick(pop.len());
            let b = rng.pick(pop.len());
            let forced = rng.pick(dim);
            let f = 0.4 + 0.45 * rng.draw();
            for (j, t) in trial.iter_mut().enumerate() {
                let v = pop[i].1[j];
                let (lo, hi) = bounds[j];
                *t = if j == forced || rng.draw() < 0.7 {
                    (v + f * (pop[best].1[j] - v + pop[a].1[j] - pop[b].1[j])).clamp(lo, hi)
                } else {
                    v
                };
            }
            let score = evaluate(&trial)?;
            if score < pop[i].0 {
                std::mem::swap(&mut pop[i].1, &mut trial);
                pop[i].0 = score;
            }
        }
    }
    pop.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(())
}
/// Find a small coupled CH/CH₂ fragment in a positive, absorptive proton
/// spectrum. No shift list, parameter file or preselected region is used.
/// The result is a local hypothesis, even if the residual is small.
pub fn find_fragment(
    molecule: &Molecule,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: impl Fn() -> bool,
) -> Result<FragmentFit> {
    if cancelled() {
        return Err("Fragment search cancelled".into());
    }
    let (mut start, parents) = expand(molecule)?;
    super::validate(&start.system, mhz)?;
    let grid = Grid::new(ppm, mhz)?;
    if measured.len() != ppm.len() || measured.iter().any(|x| !x.is_finite()) {
        return Err("Expected a finite trace matching the ppm axis".into());
    }
    let mut regions = regions::discover(ppm, measured, mhz);
    regions.truncate(24);
    let patterns: Vec<Vec<_>> = (0..parents.len())
        .map(|i| {
            let degree = start
                .system
                .couplings
                .iter()
                .filter(|j| j.a == i || j.b == i)
                .count();
            // This random search reads at most three neighbours. A fourth
            // costs a far larger path search in each of the regions.
            let max_degree = if degree > 3 { 0 } else { degree };
            regions
                .iter()
                .map(|r| splittings::proposals(&r.peaks, mhz, max_degree, r.width))
                .collect()
        })
        .collect();
    let mut rng = Random(0x9e3779b97f4a7c15);
    let mut jobs: Vec<_> = layouts(&regions, &start.system, &parents, &patterns)
        .into_iter()
        .map(|(p, v)| Search::new(v, p, &patterns, &start.system, &mut rng))
        .collect();
    if jobs.is_empty() {
        return Err("Too few resolved multiplet groups for this fragment. Check overlap, phase and baseline.".into());
    }
    let ham = Hamiltonian::new(&start.system, true)?;
    let stride = (0.45 / grid.hz).round().max(1.) as usize;
    let mut patches = vec![];
    for r in &regions {
        let center = grid.index(r.center);
        let radius = 24. / grid.hz;
        let lo = (center - radius).ceil() as usize;
        let hi = ((center + radius).floor() as usize + 1).min(ppm.len());
        let data: Vec<_> = measured[lo..hi].iter().step_by(stride).copied().collect();
        patches.push(Patch {
            grid: Grid {
                start: ppm[lo],
                step: grid.step * stride as f64,
                hz: grid.hz * stride as f64,
            },
            power: data.iter().map(|v| v * v).sum(),
            trace: vec![0.; data.len()],
            data,
        });
    }
    let mut sys = start.system.clone();
    let set = |s: &mut System, layout: &[usize], x: &[f64]| {
        for ((spin, &k), offset) in s.spins.iter_mut().zip(layout).zip(x) {
            spin.ppm = regions[k].center + offset / mhz;
        }
        for (j, &value) in s.couplings.iter_mut().zip(&x[layout.len()..]) {
            j.hz = value;
        }
    };
    // Rank broad patterns before spending the refinement budget resolving
    // individual lines. Include both shape and relative intensity information.
    let rank = |j: &Search| j.population[0].0 + 0.006 * j.penalty;
    let mut optimize = |job: &mut Search, steps, inflate: f64, rng: &mut Random| -> Result<()> {
        let layout = job.placement.clone();
        let indices: Vec<_> = (0..regions.len()).filter(|i| layout.contains(i)).collect();
        let width = indices.iter().map(|&i| regions[i].width).sum::<f64>() / indices.len() as f64;
        sys.linewidth_hz = (width * inflate).clamp(0.5, 5.);
        let mut loss = |x: &[f64]| {
            set(&mut sys, &layout, x);
            let mut lines = ham.lines(&sys, mhz)?;
            lines.retain(|l| l.intensity > 1e-5);
            let (mut shape, mut xy, mut xx, mut yy) = (0., 0., 0., 0.);
            for &i in &indices {
                let p = &mut patches[i];
                p.grid.render(&lines, sys.linewidth_hz, &mut p.trace);
                let (mut dot, mut power) = (0., 0.);
                for (m, v) in p.trace.iter().zip(&p.data) {
                    dot += m * v;
                    power += m * m;
                }
                shape += dot / (power * p.power).sqrt().max(f64::MIN_POSITIVE);
                xy += dot;
                xx += power;
                yy += p.power;
            }
            Ok(1.
                - 0.5
                    * (shape / indices.len() as f64 + xy / (xx * yy).sqrt().max(f64::MIN_POSITIVE)))
        };
        evolve(
            &mut job.population,
            &job.bounds,
            steps,
            rng,
            &mut loss,
            &cancelled,
        )?;
        if inflate < 1. {
            job.exchange(&start.system, &mut loss, &cancelled)?;
        }
        Ok(())
    };
    for (steps, remaining, inflate) in [(18, 7, 1.8), (40, 4, 1.15), (100, 4, 0.85)] {
        for job in &mut jobs {
            optimize(job, steps, inflate, &mut rng)?;
        }
        jobs.sort_by(|a, b| rank(a).total_cmp(&rank(b)));
        jobs.truncate(remaining);
    }
    // Resolving two shifts in one envelope can trade their separation
    // against J. Restart each finalist independently to escape those basins.
    let restarts = 3;
    for job in &mut jobs {
        for _ in 0..restarts {
            let mut fresh = Search::new(
                job.placement.clone(),
                job.penalty,
                &patterns,
                &start.system,
                &mut rng,
            );
            if job.population[0].0 < 0.004 {
                break;
            }
            optimize(&mut fresh, 35, 1.5, &mut rng)?;
            optimize(&mut fresh, 95, 0.85, &mut rng)?;
            if fresh.population[0].0 < job.population[0].0 {
                *job = fresh;
            }
        }
    }
    // The shape search is a screening step. Compare finalists only after
    // fitting linewidth and amplitude on the full sampled windows. Do not
    // run weak-edge trials on losing assignments.
    let mut finalists = Vec::new();
    for job in jobs {
        let mut system = start.system.clone();
        set(&mut system, &job.placement, &job.population[0].1);
        system.linewidth_hz =
            job.placement.iter().map(|&i| regions[i].width).sum::<f64>() / parents.len() as f64;
        if system
            .spins
            .iter()
            .any(|s| !(0.0..=(ppm.len() - 1) as f64).contains(&grid.index(s.ppm)))
        {
            continue;
        }
        let prior = super::local_prior(&system);
        let fit = super::fit_trace(
            &prior,
            &prior,
            ppm,
            measured,
            mhz,
            super::FitModel::Local(&[]),
            &cancelled,
        )?;
        let Some(error) = super::local_relative_error(&system, ppm, measured, &fit.residual, mhz)
        else {
            continue;
        };
        // In the weak-coupling limit, permuting which edge is geminal
        // can leave nearly identical traces. Use broad structural J priors
        // as a tie-breaker and retain close alternatives as ambiguous.
        let coupling_cost: f64 = fit
            .system
            .couplings
            .iter()
            .zip(&start.system.couplings)
            .map(|(j, p)| ((j.hz - p.hz) / p.sigma_hz.max(3.)).powi(2).ln_1p())
            .sum();
        let score = error + 0.003 * job.penalty + 0.008 * coupling_cost;
        finalists.push((score, error, system, fit));
    }
    finalists.sort_by(|a, b| a.0.total_cmp(&b.0));
    if finalists.is_empty() {
        return Err("No complete set of fragment signals in range".into());
    }
    let (score, window_error, system, mut fit) = finalists.remove(0);
    let support = fit.support.iter().copied().fold(1., f64::min);
    if window_error > 0.35 || support < 0.4 || fit.poor_match {
        return Err(format!(
            "No convincing fragment match ({:.1}% local residual, weakest site support {:.0}%). Check the structure, phase and overlap.",
            100. * window_error,
            100. * support
        ));
    }
    let alternative =
        finalists
            .first()
            .filter(|f| f.0 - score <= 0.02)
            .map(|f| FragmentAlternative {
                window_error: f.1,
                shifts_ppm: f.3.system.spins.iter().map(|s| s.ppm).collect(),
            });
    start.system = system;
    let trial =
        super::detect::check_edges(&start.system, ppm, measured, mhz, &[], &fit, cancelled)?;
    if let Some(review) = &mut fit.local_review {
        review.weak_trial = trial;
    }
    Ok(FragmentFit {
        start,
        fit,
        window_error,
        alternative,
    })
}

/// Outcome of automatic ¹H assignment. A local result must never be
/// interpreted as validation of the remainder of the drawing.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum ProtonAssignment {
    Whole { prediction: Prediction, fit: Fit },
    Local(FragmentFit),
}

/// Fit from the drawing and spectrum alone. Prefer a satisfactory pooled
/// fit over introducing independent methylene parameters. For a single
/// small coupled network, recover from poor shift priors by searching the
/// observed multiplets. The parent atom IDs always refer to the input.
pub fn assign_protons(
    molecule: &Molecule,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: impl Fn() -> bool,
) -> Result<ProtonAssignment> {
    let prediction = molecule.predict("1H")?;
    let eligible = expand(molecule).is_ok();
    let complete = prediction.atom_ids.len() > 1
        && (0..prediction.atom_ids.len()).all(|i| {
            prediction
                .system
                .couplings
                .iter()
                .any(|j| j.a == i || j.b == i)
        });
    let metal = molecule
        .atoms
        .iter()
        .any(|a| crate::structure::is_metal(&a.element));
    let (prediction, mut fit) =
        super::hypothesis::fit_molecule(molecule, prediction, ppm, measured, mhz, &cancelled)?;
    if !eligible
        || !complete
        || (!fit.poor_match && fit.relative_error <= 0.25 && fit.support.iter().all(|&s| s >= 0.7))
    {
        if !eligible
            && !metal
            && !fit.clustered
            && let Some(trial) =
                methylene::try_split(&prediction, &mut fit, ppm, measured, mhz, &cancelled)?
        {
            return Ok(trial);
        }
        return Ok(ProtonAssignment::Whole { prediction, fit });
    }
    let mut found = find_fragment(molecule, ppm, measured, mhz, &cancelled)?;
    let pairs = found
        .fit
        .local_review
        .as_ref()
        .map_or(&[][..], |r| r.suggestions.as_slice());
    if !pairs.is_empty() {
        match super::fit_near_with_satellites(
            &found.start.system,
            ppm,
            measured,
            mhz,
            pairs,
            &cancelled,
        ) {
            Ok(trial) => {
                if let Some(error) = super::local_relative_error(
                    &found.start.system,
                    ppm,
                    measured,
                    &trial.residual,
                    mhz,
                ) && error + 0.01 < found.window_error
                    && !trial.poor_match
                    && trial.support.iter().all(|&s| s >= 0.4)
                {
                    found.start.warnings.push(format!("Automatic ¹³C pairs calibrated on the isolated sides (assumed −0.002 ppm offset). Window residual {:.1}% without satellites, {:.1}% with them.",100.*found.window_error,100.*error));
                    found.fit = trial;
                    found.window_error = error;
                }
            }
            Err(e) if cancelled() => return Err(e),
            Err(e) => found
                .start
                .warnings
                .push(format!("Satellite trial skipped. {e}")),
        }
    }
    Ok(ProtonAssignment::Local(found))
}
