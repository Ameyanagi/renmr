//! A common phase is identifiable in a real trace only relative to the
//! assumed reference shapes. Keep the rigid fit unless independent patterns
//! support the same rotation, then optionally relax their internal geometry.
use super::{
    Contribution, Evidence, MixtureFit, MixtureRefinement, System, dot, fit_mixture, lines,
    summarize,
};
use crate::{
    C, Result,
    spin::{free, simulate, solve_damped},
};
use rustfft::FftPlanner;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

fn power(v: &[f64]) -> f64 {
    dot(v, v)
}

// Zero padding separates the ends of the sweep. The quadrature sign must
// follow the ppm direction, independent of the file's storage order.
fn quadrature(signal: &[f64], ppm: &[f64]) -> Vec<f64> {
    let n = (2 * signal.len()).next_power_of_two();
    let mut fft = FftPlanner::new();
    let mut z = vec![C::default(); n];
    for (q, &x) in z.iter_mut().zip(signal) {
        q.re = x;
    }
    fft.plan_fft_forward(n).process(&mut z);
    z[0] = C::default();
    z[n / 2] = C::default();
    let sign = (ppm[1] - ppm[0]).signum() / n as f64;
    for (k, q) in z.iter_mut().enumerate() {
        *q *= C::new(0., if k < n / 2 { -sign } else { sign });
    }
    fft.plan_fft_inverse(n).process(&mut z);
    z[..signal.len()].iter().map(|q| q.re).collect()
}

fn project(v: &mut [f64], basis: &[Vec<f64>]) {
    for u in basis {
        let a = dot(u, v);
        for (x, y) in v.iter_mut().zip(u) {
            *x -= a * y;
        }
    }
}

fn unit(mut v: Vec<f64>, basis: &[Vec<f64>]) -> Option<Vec<f64>> {
    let before = power(&v);
    project(&mut v, basis);
    let after = power(&v);
    if !after.is_finite() || after <= 1e-12 * before {
        return None;
    }
    let length = after.sqrt();
    for x in &mut v {
        *x /= length;
    }
    Some(v)
}

struct Candidate {
    fit: MixtureFit,
    systems: Vec<Option<System>>,
    phase: f64,
}

struct Sweep<'a> {
    ppm: &'a [f64],
    measured: &'a [f64],
    mhz: f64,
    max_shift_ppm: f64,
    background: [Vec<f64>; 2],
    noise_sd: f64,
    threshold: f64,
}

impl Sweep<'_> {
    // Dispersion has a 1/f tail, so it cannot use the absorption cutoff.
    fn render(&self, model: &System, phase: f64) -> Result<Vec<f64>> {
        let (sin, cos) = phase.sin_cos();
        let width = model.linewidth_hz;
        let mut y = vec![0.; self.ppm.len()];
        for line in lines(model, self.mhz)? {
            let amp = 2. * line.intensity / (PI * width);
            let (a, b) = (amp * cos, amp * sin);
            let scale = 2. * self.mhz / width;
            for (v, x) in y.iter_mut().zip(self.ppm) {
                let t = (x - line.ppm) * scale;
                *v += (a + b * t) / (1. + t * t);
            }
        }
        Ok(y)
    }

    // Remove the directions already accounted for by amplitude, translation,
    // linewidth and baseline. An earlier fit can contain impostors, so veto
    // contradictory components only when checking a final proposed angle.
    fn phase(
        &self,
        systems: &[Option<System>],
        fit: &MixtureFit,
        proposed: Option<f64>,
    ) -> Result<Option<f64>> {
        let mut basis = self.background.to_vec();
        let mut directions = Vec::new();
        for (model, c) in systems.iter().zip(&fit.components) {
            let (Some(model), Some(scale)) = (model, c.scale) else {
                continue;
            };
            let mut d = self.render(model, FRAC_PI_2)?;
            for x in &mut d {
                *x *= scale;
            }
            directions.push(d);
            let shape = simulate(model, self.ppm, self.mhz)?;
            let Some(u) = unit(shape.clone(), &basis) else {
                return Ok(None);
            };
            basis.push(u);
            for width in [false, true] {
                let mut shifted = model.clone();
                if width {
                    shifted.linewidth_hz *= 1.002;
                } else {
                    for s in &mut shifted.spins {
                        s.ppm += 0.002 * model.linewidth_hz / self.mhz;
                    }
                }
                let mut v = simulate(&shifted, self.ppm, self.mhz)?;
                for (x, y) in v.iter_mut().zip(&shape) {
                    *x -= y;
                }
                if let Some(u) = unit(v, &basis) {
                    basis.push(u);
                }
            }
        }
        let mut combined = vec![0.; self.ppm.len()];
        for d in &mut directions {
            project(d, &basis);
            for (x, y) in combined.iter_mut().zip(d) {
                *x += *y;
            }
        }
        let target = if proposed.is_some() {
            self.measured
        } else {
            &fit.residual
        };
        let length = power(&combined).sqrt();
        let score = dot(&combined, target) / length;
        if !score.is_finite()
            || score.abs() < self.threshold
            || proposed.is_some_and(|p| p * score <= 0.)
        {
            return Ok(None);
        }
        let mut coherent = 0;
        for (i, d) in directions.iter().enumerate() {
            let mut others = vec![];
            for (j, q) in directions.iter().enumerate() {
                if i != j
                    && let Some(u) = unit(q.clone(), &others)
                {
                    others.push(u);
                }
            }
            if let Some(u) = unit(d.clone(), &others) {
                let evidence = dot(&u, target) * score.signum();
                // A proposed signal p gains p(2e-p) in squared error along
                // this unique direction. A decisive loss rules it out.
                let signal = proposed.map_or(0., |p| p.sin().abs() * dot(&u, d));
                let gain = 2. * evidence - signal;
                if proposed.is_some() && gain < -7. * self.noise_sd {
                    return Ok(None);
                }
                if evidence > 7. * self.noise_sd && gain > 0. {
                    coherent += 1;
                }
            }
        }
        Ok((coherent >= 2).then(|| (score / length).atan()))
    }

    // Compute diagnostics in the original measured frame, including any
    // unmodelled peaks. Never score the inverse-rotated proposal itself.
    fn finish(&self, components: Vec<Contribution>) -> MixtureFit {
        let mut remainder = self.measured.to_vec();
        for trace in components.iter().filter_map(|c| c.trace.as_ref()) {
            for (x, v) in remainder.iter_mut().zip(trace) {
                *x -= v;
            }
        }
        let mut residual = remainder.clone();
        project(&mut residual, &self.background);
        for (x, y) in remainder.iter_mut().zip(&residual) {
            *x -= y;
        }
        summarize(
            components,
            self.ppm,
            self.measured,
            remainder,
            residual,
            self.noise_sd,
        )
    }
}

fn translated(library: &[System], fit: &MixtureFit) -> Option<Vec<Option<System>>> {
    if fit
        .components
        .iter()
        .any(|c| c.evidence == Evidence::Ambiguous)
        || fit.components.iter().filter(|c| c.scale.is_some()).count() < 2
    {
        return None;
    }
    let mut systems = Vec::with_capacity(library.len());
    for (model, c) in library.iter().zip(&fit.components) {
        if c.scale.is_none() {
            systems.push(None);
            continue;
        }
        let mut m = model.clone();
        for s in &mut m.spins {
            if !free(s) && c.shift_ppm != 0. {
                return None;
            }
            s.ppm += c.shift_ppm;
        }
        m.linewidth_hz = c.linewidth_hz;
        systems.push(Some(m));
    }
    Some(systems)
}

pub(super) fn refine(
    library: &[System],
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    max_shift_ppm: f64,
    initial: MixtureFit,
) -> Result<MixtureFit> {
    // Extra full-library searches, sampled dispersion tails and dense
    // Jacobians are intended for short 1D sweeps and small references.
    let n = ppm.len();
    if n > 32_768
        || library.len() > 12
        || library
            .iter()
            .any(|m| m.spins.iter().map(|s| s.count).sum::<usize>() > 6)
    {
        return Ok(initial);
    }
    let Some(models) = translated(library, &initial) else {
        return Ok(initial);
    };
    let norm = power(measured).sqrt();
    let mut loss = power(&initial.residual);
    let axis: Vec<_> = (0..n).map(|k| k as f64 - (n - 1) as f64 * 0.5).collect();
    let sweep = Sweep {
        ppm,
        measured,
        mhz,
        max_shift_ppm,
        noise_sd: initial.noise_sd,
        threshold: (7. * initial.noise_sd).max(0.003 * norm),
        background: [vec![1. / (n as f64).sqrt(); n], unit(axis, &[]).unwrap()],
    };
    if norm == 0. || !norm.is_finite() || loss <= sweep.threshold.powi(2) {
        return Ok(initial);
    }
    let Some(mut phase) = sweep.phase(&models, &initial, None)? else {
        return Ok(initial);
    };
    let trace: Vec<_> = measured
        .iter()
        .zip(&initial.baseline)
        .map(|(y, b)| y - b)
        .collect();
    let dispersion = quadrature(&trace, ppm);
    let mut best = None;
    for _ in 0..3 {
        if phase.abs() > FRAC_PI_4 {
            break;
        }
        let (sin, cos) = phase.sin_cos();
        let corrected: Vec<_> = trace
            .iter()
            .zip(&dispersion)
            .map(|(x, d)| x * cos - d * sin)
            .collect();
        let fit = fit_mixture(library, ppm, &corrected, mhz, max_shift_ppm)?;
        let Some(systems) = translated(library, &fit) else {
            break;
        };
        let next = sweep.phase(&systems, &fit, None)?;
        let mut components = fit.components;
        for (model, c) in systems.iter().zip(&mut components) {
            if let (Some(model), Some(scale), Some(t)) = (model, c.scale, &mut c.trace) {
                let d = sweep.render(model, FRAC_PI_2)?;
                for (x, y) in t.iter_mut().zip(d) {
                    *x = *x * cos + scale * y * sin;
                }
            }
        }
        let candidate = sweep.finish(components);
        let cost = power(&candidate.residual);
        if !cost.is_finite() || loss - cost < sweep.threshold.powi(2) {
            break;
        }
        best = Some(Candidate {
            fit: candidate,
            systems,
            phase,
        });
        loss = cost;
        if let Some(step) = next {
            phase += step;
        } else {
            break;
        }
    }
    let Some(mut best) = best else {
        return Ok(initial);
    };
    if sweep
        .phase(&best.systems, &best.fit, Some(best.phase))?
        .is_none()
    {
        return Ok(initial);
    }
    let mut adjusted = false;
    if let Some(local) = sweep.relax(library, &best.fit, best.phase)?
        && sweep
            .phase(&local.systems, &local.fit, Some(local.phase))?
            .is_some()
    {
        best = local;
        adjusted = true;
    }
    best.fit.refinement = Some(MixtureRefinement {
        phase_deg: best.phase.to_degrees(),
        rigid_relative_error: initial.relative_error,
        systems: best.systems,
        adjusted,
    });
    let warning = if adjusted {
        "Tentative phase, shifts and couplings. Overlap and symmetry can leave individual values uncertain."
    } else {
        "Tentative phase inferred from reference line shapes. Check for other sources of distortion."
    };
    best.fit.warnings.push(warning.into());
    Ok(best.fit)
}

// Parameter 0 is the common phase in radians. Each active reference adds
// [scale, FWHM, site offsets in Hz, J changes in Hz]. A translation plus
// unconstrained offsets would have a null direction. The mean offset is the
// reported translation and only departures from that mean have a prior.
#[derive(Clone)]
struct Block<'a> {
    model: &'a System,
    index: usize,
    start: usize,
    site_sd: f64,
}
impl Block<'_> {
    fn site_start(&self) -> usize {
        self.start + 2
    }
    fn coupling_start(&self) -> usize {
        self.site_start() + self.model.spins.len()
    }
    fn end(&self) -> usize {
        self.coupling_start() + self.model.couplings.len()
    }
    fn mean(&self, x: &[f64]) -> f64 {
        x[self.site_start()..self.coupling_start()]
            .iter()
            .sum::<f64>()
            / self.model.spins.len() as f64
    }
    fn system(&self, x: &[f64], mhz: f64) -> System {
        let mut model = self.model.clone();
        model.linewidth_hz = x[self.start + 1];
        for (site, d) in model.spins.iter_mut().zip(&x[self.site_start()..]) {
            site.ppm += d / mhz;
        }
        for (coupling, d) in model.couplings.iter_mut().zip(&x[self.coupling_start()..]) {
            coupling.hz += d;
        }
        model
    }
    fn sigma(&self, k: usize) -> f64 {
        if k < self.coupling_start() {
            self.site_sd
        } else {
            self.model.couplings[k - self.coupling_start()]
                .sigma_hz
                .min(0.5 * self.model.linewidth_hz)
        }
    }
    fn bound(&self, x: &mut [f64], limit: f64) {
        x[self.start] = x[self.start].max(0.);
        let width = self.model.linewidth_hz;
        x[self.start + 1] = x[self.start + 1].clamp(0.5 * width, 4. * width);
        let m = self.mean(x);
        let center = m.clamp(-limit, limit);
        // Preserve the zero-mean decomposition while respecting the search
        // envelope for every site, even when the center reaches the edge.
        let mut factor = 1f64;
        for &v in &x[self.site_start()..self.coupling_start()] {
            let delta = v - m;
            if delta != 0. {
                let room = limit - delta.signum() * center;
                factor = factor.min(room.min(3. * self.site_sd) / delta.abs());
            }
        }
        for v in &mut x[self.site_start()..self.coupling_start()] {
            *v = center + factor * (*v - m);
        }
        for (offset, v) in x[self.coupling_start()..self.end()].iter_mut().enumerate() {
            let radius = 3. * self.sigma(self.coupling_start() + offset);
            *v = v.clamp(-radius, radius);
        }
    }
    fn prior<'a>(
        &'a self,
        x: &'a [f64],
        noise: f64,
    ) -> impl Iterator<Item = (usize, f64, f64)> + 'a {
        let m = self.mean(x);
        (self.site_start()..self.end()).map(move |k| {
            let delta = if k < self.coupling_start() {
                x[k] - m
            } else {
                x[k]
            };
            (k, delta, (noise / self.sigma(k)).powi(2))
        })
    }
}

struct State {
    shapes: Vec<Vec<f64>>,
    residual: Vec<f64>,
    cost: f64,
}

impl Sweep<'_> {
    fn state(&self, blocks: &[Block], x: &[f64]) -> Result<State> {
        let mut residual = self.measured.to_vec();
        let mut shapes = Vec::with_capacity(blocks.len());
        let mut cost = 0.;
        for b in blocks {
            let shape = self.render(&b.system(x, self.mhz), x[0])?;
            for (r, h) in residual.iter_mut().zip(&shape) {
                *r -= h * x[b.start];
            }
            shapes.push(shape);
            for (_, delta, weight) in b.prior(x, self.noise_sd) {
                cost += delta * delta * weight;
            }
        }
        project(&mut residual, &self.background);
        cost += power(&residual);
        Ok(State {
            shapes,
            residual,
            cost,
        })
    }

    fn optimize(&self, blocks: &[Block], x: &mut Vec<f64>, steps: usize) -> Result<State> {
        let mut state = self.state(blocks, x)?;
        let n = x.len();
        let mut damping = 0.02;
        for _ in 0..steps {
            // Only a change to the common angle affects every component.
            // Differences of rendered spectra include intensity redistribution
            // under strong coupling, which moving sticks alone would miss.
            let mut columns = vec![vec![0.; self.ppm.len()]; n];
            for (b, shape) in blocks.iter().zip(&state.shapes) {
                columns[b.start].clone_from(shape);
                if x[b.start] == 0. {
                    continue;
                }
                for k in std::iter::once(0).chain(b.start + 1..b.end()) {
                    let h = if k == 0 { 0.0001 } else { 0.001 };
                    let mut trial = x.clone();
                    trial[k] += h;
                    let perturbed = self.render(&b.system(&trial, self.mhz), trial[0])?;
                    for ((d, p), q) in columns[k].iter_mut().zip(perturbed).zip(shape) {
                        *d += (p - q) * x[b.start] / h;
                    }
                }
            }
            for column in &mut columns {
                project(column, &self.background);
            }
            let mut matrix = vec![vec![0.; n]; n];
            let mut rhs = vec![0.; n];
            for i in 0..n {
                rhs[i] = dot(&columns[i], &state.residual);
                for j in 0..=i {
                    let z = dot(&columns[i], &columns[j]);
                    matrix[i][j] = z;
                    matrix[j][i] = z;
                }
            }
            for b in blocks {
                for (k, delta, weight) in b.prior(x, self.noise_sd) {
                    matrix[k][k] += weight;
                    rhs[k] -= delta * weight;
                    if k < b.coupling_start() {
                        // Hessian of the centered penalty is I - 11ᵀ/n.
                        for v in &mut matrix[k][b.site_start()..b.coupling_start()] {
                            *v -= weight / b.model.spins.len() as f64;
                        }
                    }
                }
            }
            let mut accepted = false;
            for _ in 0..7 {
                let mut a = matrix.clone();
                let mut step = rhs.clone();
                for (k, row) in a.iter_mut().enumerate() {
                    row[k] += damping * (row[k] + self.noise_sd.powi(2));
                }
                solve_damped(&mut a, &mut step);
                if step.iter().any(|s| !s.is_finite()) {
                    return Ok(state);
                }
                let mut trial: Vec<_> = x.iter().zip(step).map(|(p, h)| p + h).collect();
                trial[0] = trial[0].clamp(-FRAC_PI_4, FRAC_PI_4);
                for b in blocks {
                    b.bound(&mut trial, self.max_shift_ppm * self.mhz);
                }
                let next = self.state(blocks, &trial)?;
                if next.cost < state.cost {
                    let change = state.cost - next.cost;
                    *x = trial;
                    state = next;
                    if change < 1e-6 * state.cost {
                        return Ok(state);
                    }
                    damping = (damping * 0.3).max(1e-6);
                    accepted = true;
                    break;
                }
                damping *= 8.;
            }
            if !accepted {
                break;
            }
        }
        Ok(state)
    }

    fn relax(&self, library: &[System], fit: &MixtureFit, phase: f64) -> Result<Option<Candidate>> {
        if self.max_shift_ppm == 0. || self.noise_sd <= 0. {
            return Ok(None);
        }
        let mut x = vec![phase];
        let mut blocks = vec![];
        let mut evaluations = 0;
        for (index, (model, c)) in library.iter().zip(&fit.components).enumerate() {
            let Some(scale) = c.scale else { continue };
            // A single constrained site makes the free-centroid prior
            // inappropriate. Retain the guarded phase-only model instead.
            if model.spins.iter().any(|s| !free(s))
                || model.couplings.iter().any(|j| j.sigma_hz == 0.)
            {
                return Ok(None);
            }
            let site_sd = model
                .spins
                .iter()
                .map(|s| s.sigma_ppm * self.mhz)
                .fold(0.5 * model.linewidth_hz, f64::min);
            let b = Block {
                model,
                index,
                start: x.len(),
                site_sd,
            };
            x.extend([scale, c.linewidth_hz]);
            for (k, s) in model.spins.iter().enumerate() {
                // Split coincident sites slightly so the antisymmetric
                // direction has a nonzero first derivative.
                let rank = model.spins[..k].iter().filter(|q| q.ppm == s.ppm).count();
                let count = model.spins.iter().filter(|q| q.ppm == s.ppm).count();
                x.push(
                    c.shift_ppm * self.mhz
                        + 0.15 * model.linewidth_hz * (rank as f64 - 0.5 * (count - 1) as f64),
                );
            }
            x.resize(b.end(), 0.);
            b.bound(&mut x, self.max_shift_ppm * self.mhz);
            evaluations +=
                lines(&b.system(&x, self.mhz), self.mhz)?.len() * (b.end() - b.start + 1);
            blocks.push(b);
        }
        let n = self.ppm.len();
        // Limit the dense normal equations and the estimated number of
        // sampled line evaluations per Jacobian, including on the web.
        if x.len() > 64 || evaluations > 64_000_000 / n {
            return Ok(None);
        }
        let mut best = self.optimize(&blocks, &mut x, 20)?;
        let mut weak = vec![];
        let signal = power(self.measured);
        for (b, shape) in blocks.iter().zip(&best.shapes) {
            let strength = x[b.start].powi(2) * power(shape);
            if strength < 0.01 * signal {
                weak.push((strength, b.index));
            }
        }
        weak.sort_by(|a, b| a.0.total_cmp(&b.0));
        let penalty = |parameters: usize| {
            (parameters as f64 * (n as f64).ln() * self.noise_sd.powi(2))
                .max(self.threshold.powi(2))
        };
        // A broadened or misaligned neighbor can masquerade as a weak
        // pattern. Compare against a local refit of the reduced model.
        for (_, index) in weak {
            let mut reduced = blocks.clone();
            let position = reduced.iter().position(|b| b.index == index).unwrap();
            let omitted = reduced.remove(position);
            let mut trial = x.clone();
            trial[omitted.start] = 0.;
            let less = self.optimize(&reduced, &mut trial, 8)?;
            if less.cost - best.cost < penalty(omitted.end() - omitted.start) {
                best = less;
                x = trial;
                blocks = reduced;
            }
        }
        let extra = blocks.iter().map(|b| b.end() - b.site_start() - 1).sum();
        if blocks.len() < 2
            || x[0] * phase <= 0.
            || !best.cost.is_finite()
            || power(&fit.residual) - best.cost < penalty(extra)
        {
            return Ok(None);
        }
        let mut components = vec![
            Contribution {
                trace: None,
                scale: None,
                evidence: Evidence::BelowThreshold,
                shift_ppm: 0.,
                linewidth_hz: 0.
            };
            library.len()
        ];
        let mut systems = vec![None; library.len()];
        for (b, mut shape) in blocks.iter().zip(best.shapes) {
            let scale = x[b.start];
            if scale <= 0. || scale.powi(2) * power(&shape) < self.threshold.powi(2) {
                return Ok(None);
            }
            for earlier in components.iter().filter_map(|c| c.trace.as_ref()) {
                if dot(&shape, earlier) > 0.995 * (power(&shape) * power(earlier)).sqrt() {
                    return Ok(None);
                }
            }
            for y in &mut shape {
                *y *= scale;
            }
            let system = b.system(&x, self.mhz);
            components[b.index] = Contribution {
                trace: Some(shape),
                scale: Some(scale),
                evidence: Evidence::Detected,
                shift_ppm: b.mean(&x) / self.mhz,
                linewidth_hz: system.linewidth_hz,
            };
            systems[b.index] = Some(system);
        }
        Ok(Some(Candidate {
            fit: self.finish(components),
            systems,
            phase: x[0],
        }))
    }
}
