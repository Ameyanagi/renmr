//! Work-budgeted local quantum approximation for oversized components in
//! automatic fits. Strongly coupled groups are solved with the exact
//! Hilbert-space equivalent-spin Hamiltonian (`component()`), keeping larger
//! strongly mixed blocks intact whenever their cubic block work stays within
//! budget. A crossing J contributes J Iz_i m_j to each endpoint's cluster,
//! averaged over the high-temperature distribution of the external site's
//! total m_j. A shared external site has *one* m_j even if several edges lead
//! to it. This retains conditional splittings and exact internal strong
//! coupling while neglecting the transverse part of crossing couplings and
//! the evolution of external spins during detection.
use super::{Hamiltonian, Line, MAX_BLOCK, MAX_STATES, Result, Sector, System, component};
use std::cell::RefCell;

// Bound external secular configurations, total cubic Jacobi work
// (`conditions * sum(block_size^3)`), and rendered transition count
// (`conditions * sum(poly[m] * poly[m+1])`) per cluster so exact Hilbert
// groups stay fast on large split rings (e.g. cyclooctanol, steroids) while
// keeping strongly coupled 5-8 spin blocks intact.
const MAX_CONDITIONS: usize = 256;
const WORK_BUDGET: u64 = 800_000;
const VIRTUAL_WORK_BUDGET: u64 = 250_000;
const ABSORB_WORK_BUDGET: u64 = 60_000;
const TRANSITION_BUDGET: usize = 24_000;
const LINE_MERGE_HZ: f64 = 0.02;
const STRONG_MERGE_RATIO: f64 = 0.04;
const VIRTUAL_STRONG_RATIO: f64 = 0.10;

#[derive(Clone)]
struct CacheEntry {
    mhz: f64,
    params: Vec<f64>,
    lines: Vec<Line>,
}

impl Default for CacheEntry {
    fn default() -> Self {
        Self {
            mhz: f64::NAN,
            params: Vec::new(),
            lines: Vec::new(),
        }
    }
}

pub(super) struct Cluster {
    sites: Vec<usize>,
    sectors: Vec<Sector>,
    neighbors: Vec<Neighbor>,
    conditions: usize,
    /// Sorted unique parameter indices affecting this cluster (internal shifts,
    /// internal couplings, and crossing couplings).
    dep_params: Vec<usize>,
    /// Three-slot LRU cache for total (`selected == None`) lines: keeps the
    /// base point hot across ±δ coordinate steps and Gauss-Newton columns.
    cache: RefCell<[CacheEntry; 3]>,
}

struct Neighbor {
    site: usize,
    // (inside site, index of J in the parameter vector)
    edges: Vec<(usize, usize)>,
    probabilities: Vec<f64>,
}

#[derive(Clone, Copy)]
struct HilbertCost {
    work_cubed: u64,
    transitions: usize,
}

/// Exact sector-state count, maximum magnetization block size, summed cubic
/// block work, and adjacent-block transition upper bound for `component(system, group)`.
fn hilbert_cost(system: &System, group: &[usize]) -> Option<HilbertCost> {
    if group.len() <= 1 {
        return Some(HilbertCost {
            work_cubed: 1,
            transitions: 1,
        });
    }
    // For each site of count `n`, equivalent-spin sectors have 2I + 1 = n + 1 - 2k
    // for k = 0..=n/2. Enumerate sector combinations exactly as `component()` does.
    let mut sector_dims: Vec<Vec<usize>> = vec![vec![]];
    for &s in group {
        let n = system.spins[s].count;
        let mut next = Vec::new();
        for k in 0..=n / 2 {
            let dim = n + 1 - 2 * k;
            for prev in &sector_dims {
                let mut cur = prev.clone();
                cur.push(dim);
                next.push(cur);
            }
        }
        if next.len() > MAX_STATES {
            return None;
        }
        sector_dims = next;
    }

    let mut total_states = 0usize;
    let mut work_cubed = 0u64;
    let mut transitions = 0usize;
    for dims in &sector_dims {
        let mut poly = vec![1usize];
        let mut sec_states = 1usize;
        for &d in dims {
            sec_states = sec_states.checked_mul(d)?;
            let mut next = vec![0usize; poly.len() + d - 1];
            for (i, &c) in poly.iter().enumerate() {
                for j in 0..d {
                    next[i + j] = next[i + j].checked_add(c)?;
                }
            }
            poly = next;
        }
        total_states = total_states.checked_add(sec_states)?;
        if total_states > MAX_STATES {
            return None;
        }
        for (idx, &b) in poly.iter().enumerate() {
            if b > MAX_BLOCK {
                return None;
            }
            let b64 = b as u64;
            work_cubed = work_cubed.saturating_add(b64 * b64 * b64);
            if idx + 1 < poly.len() {
                transitions = transitions.saturating_add(b.saturating_mul(poly[idx + 1]));
            }
        }
    }
    Some(HilbertCost {
        work_cubed,
        transitions: transitions.max(1),
    })
}

fn external_conditions(
    system: &System,
    group: &[usize],
    active_edges: &[(usize, usize, f64)],
) -> Option<usize> {
    let mut ext = Vec::new();
    for &(a, b, _) in active_edges {
        let other = match (group.contains(&a), group.contains(&b)) {
            (true, false) => b,
            (false, true) => a,
            _ => continue,
        };
        if !ext.contains(&other) {
            ext.push(other);
        }
    }
    let mut cond = 1usize;
    for s in ext {
        cond = cond.checked_mul(system.spins[s].count + 1)?;
    }
    Some(cond)
}

fn group_work(
    system: &System,
    group: &[usize],
    active_edges: &[(usize, usize, f64)],
) -> Option<(HilbertCost, usize, u64)> {
    let cost = hilbert_cost(system, group)?;
    let cond = external_conditions(system, group, active_edges)?;
    if cost.transitions.saturating_mul(cond) > TRANSITION_BUDGET {
        return None;
    }
    let total_work = cost.work_cubed.saturating_mul(cond as u64);
    Some((cost, cond, total_work))
}

pub(super) fn partition(system: &System, sites: &[usize], mhz: f64) -> Result<Vec<Cluster>> {
    // Merge the most strongly mixing pairs first. Use the linewidth as a
    // floor for unresolved shifts, so near-degenerate ties favor larger J.
    let mut edges = vec![];
    for j in &system.couplings {
        if (j.hz != 0. || j.sigma_hz > 0.) && sites.contains(&j.a) && sites.contains(&j.b) {
            let gap = (system.spins[j.a].ppm - system.spins[j.b].ppm) * mhz;
            edges.push((j.a, j.b, j.hz.abs() / gap.hypot(system.linewidth_hz)));
        }
    }
    edges.sort_by(|a, b| b.2.total_cmp(&a.2));
    let mut groups: Vec<_> = sites.iter().map(|&s| vec![s]).collect();

    // Pass 1: merge strongly coupled pairs (|J|/hypot(Δν, Γ) >= STRONG_MERGE_RATIO)
    // whenever the exact Hilbert group fits inside MAX_BLOCK, MAX_STATES, and WORK_BUDGET.
    for &(a, b, strength) in &edges {
        if strength < STRONG_MERGE_RATIO {
            continue;
        }
        let i = groups.iter().position(|g| g.contains(&a)).unwrap();
        let k = groups.iter().position(|g| g.contains(&b)).unwrap();
        if i == k {
            continue;
        }
        let mut combined = groups[i].clone();
        combined.extend_from_slice(&groups[k]);
        if let Some((_, cond, work)) = group_work(system, &combined, &edges)
            && cond <= MAX_CONDITIONS
            && work <= WORK_BUDGET
        {
            let (lo, hi) = if i < k { (i, k) } else { (k, i) };
            let moved = groups.remove(hi);
            groups[lo].extend(moved);
        }
    }

    // Pass 1b: absorb immediate neighbors coupled unequally to an internal strongly
    // mixed pair (|J|/hypot(Δν, Γ) >= VIRTUAL_STRONG_RATIO) to suppress virtual-coupling
    // distortion on adjacent multiplets (e.g. an aliphatic CH₃ next to a tightly coupled
    // CH₂–CH₂ pair) while staying within VIRTUAL_WORK_BUDGET.
    let j_between = |u: usize, v: usize| -> f64 {
        system
            .couplings
            .iter()
            .find(|j| (j.a == u && j.b == v) || (j.a == v && j.b == u))
            .map_or(0.0, |j| j.hz)
    };
    let mut virtual_edges: Vec<(usize, usize, f64)> = Vec::new();
    for &(u, v, uv_strength) in &edges {
        if uv_strength < VIRTUAL_STRONG_RATIO {
            continue;
        }
        let gi = groups.iter().position(|g| g.contains(&u)).unwrap();
        if !groups[gi].contains(&v) {
            continue;
        }
        for &(a, b, s) in &edges {
            let ext = if a == u || a == v {
                b
            } else if b == u || b == v {
                a
            } else {
                continue;
            };
            if groups[gi].contains(&ext) {
                continue;
            }
            if (j_between(ext, u) - j_between(ext, v)).abs() > 0.5 {
                virtual_edges.push((u, ext, uv_strength * s));
            }
        }
    }
    virtual_edges.sort_by(|a, b| b.2.total_cmp(&a.2));
    for (u, ext, _) in virtual_edges {
        let i = groups.iter().position(|g| g.contains(&u)).unwrap();
        let k = groups.iter().position(|g| g.contains(&ext)).unwrap();
        if i == k {
            continue;
        }
        let mut combined = groups[i].clone();
        combined.extend_from_slice(&groups[k]);
        if let Some((_, cond, work)) = group_work(system, &combined, &edges)
            && cond <= MAX_CONDITIONS
            && work <= VIRTUAL_WORK_BUDGET
        {
            let (lo, hi) = if i < k { (i, k) } else { (k, i) };
            let moved = groups.remove(hi);
            groups[lo].extend(moved);
        }
    }

    // Pass 2: if any group still exceeds MAX_CONDITIONS, merge neighbors that strictly
    // reduce external conditions while staying within exact Hilbert limits and WORK_BUDGET.
    while let Some(over) = groups
        .iter()
        .position(|g| external_conditions(system, g, &edges).is_none_or(|c| c > MAX_CONDITIONS))
    {
        let old_cond = external_conditions(system, &groups[over], &edges).unwrap_or(usize::MAX);
        let mut best: Option<(usize, usize, f64)> = None;
        for &(a, b, strength) in &edges {
            let i = groups.iter().position(|g| g.contains(&a)).unwrap();
            let k = groups.iter().position(|g| g.contains(&b)).unwrap();
            if i == k || (i != over && k != over) {
                continue;
            }
            let other = if i == over { k } else { i };
            let mut combined = groups[over].clone();
            combined.extend_from_slice(&groups[other]);
            let Some((_, new_cond, work)) = group_work(system, &combined, &edges) else {
                continue;
            };
            if new_cond < old_cond
                && work <= WORK_BUDGET
                && best.is_none_or(|(_, bc, bs)| new_cond < bc || (new_cond == bc && strength > bs))
            {
                best = Some((other, new_cond, strength));
            }
        }
        let Some((other, _, _)) = best else {
            break;
        };
        let (lo, hi) = if over < other {
            (over, other)
        } else {
            (other, over)
        };
        let moved = groups.remove(hi);
        groups[lo].extend(moved);
    }

    // Pass 3: opportunistically absorb small weakly-coupled groups when doing so
    // keeps cubic work tiny (`<= ABSORB_WORK_BUDGET`) and does not increase external
    // conditions, eliminating unnecessary boundary cuts on medium rings/chains.
    for &(a, b, _) in &edges {
        let i = groups.iter().position(|g| g.contains(&a)).unwrap();
        let k = groups.iter().position(|g| g.contains(&b)).unwrap();
        if i == k {
            continue;
        }
        let cond_before = external_conditions(system, &groups[i], &edges)
            .unwrap_or(usize::MAX)
            .max(external_conditions(system, &groups[k], &edges).unwrap_or(usize::MAX));
        let mut combined = groups[i].clone();
        combined.extend_from_slice(&groups[k]);
        if let Some((_, cond, work)) = group_work(system, &combined, &edges)
            && cond <= cond_before
            && cond <= MAX_CONDITIONS
            && work <= ABSORB_WORK_BUDGET
        {
            let (lo, hi) = if i < k { (i, k) } else { (k, i) };
            let moved = groups.remove(hi);
            groups[lo].extend(moved);
        }
    }

    if groups.iter().all(|group| group.len() <= 1)
        && groups
            .iter()
            .all(|g| external_conditions(system, g, &edges).is_some_and(|c| c <= MAX_CONDITIONS))
    {
        return Err("Coupled sites are too large for a local quantum cluster".into());
    }
    build_clusters(system, groups)
}

fn build_clusters(system: &System, groups: Vec<Vec<usize>>) -> Result<Vec<Cluster>> {
    let mut clusters = vec![];
    for mut group in groups.into_iter().filter(|g| !g.is_empty()) {
        group.sort_unstable();
        let mut neighbors: Vec<Neighbor> = vec![];
        let mut conditions = 1usize;
        let mut dep_params: Vec<usize> = group.clone();
        for (k, j) in system.couplings.iter().enumerate() {
            if j.hz == 0. && j.sigma_hz == 0. {
                continue;
            }
            let j_param = system.spins.len() + k;
            let (inside, outside) = match (group.contains(&j.a), group.contains(&j.b)) {
                (true, true) => {
                    dep_params.push(j_param);
                    continue;
                }
                (true, false) => (j.a, j.b),
                (false, true) => (j.b, j.a),
                _ => continue,
            };
            dep_params.push(j_param);
            let edge = (inside, j_param);
            if let Some(n) = neighbors.iter_mut().find(|n| n.site == outside) {
                n.edges.push(edge);
                continue;
            }
            let count = system.spins[outside].count;
            conditions = conditions.checked_mul(count + 1).ok_or_else(|| {
                format!(
                    "Local quantum cluster at site {} exceeds {MAX_CONDITIONS} external spin configurations",
                    group[0] + 1
                )
            })?;
            if conditions > MAX_CONDITIONS {
                return Err(format!(
                    "Local quantum cluster at site {} exceeds {MAX_CONDITIONS} external spin configurations",
                    group[0] + 1
                ));
            }
            let mut probabilities = vec![0.5_f64.powi(count as i32)];
            for i in 0..count {
                probabilities.push(probabilities[i] * (count - i) as f64 / (i + 1) as f64);
            }
            neighbors.push(Neighbor {
                site: outside,
                edges: vec![edge],
                probabilities,
            });
        }
        dep_params.sort_unstable();
        dep_params.dedup();
        let sectors = if group.len() > 1 {
            component(system, &group)?
        } else {
            vec![]
        };
        clusters.push(Cluster {
            sites: group,
            sectors,
            neighbors,
            conditions,
            dep_params,
            cache: RefCell::new([
                CacheEntry::default(),
                CacheEntry::default(),
                CacheEntry::default(),
            ]),
        });
    }
    Ok(clusters)
}

/// Distribute each transition linearly between its two adjacent fixed
/// `bin_ppm` frequency buckets (`LINE_MERGE_HZ / mhz`) and sum coincident
/// buckets per spin. Because the split weights depend only on `ppm`, total
/// intensity, first moment, `sum_s site_projection(s) == simulated`, and
/// smooth finite-difference derivatives for Gauss-Newton polish are preserved.
fn merge_cluster_lines(lines: &mut Vec<Line>, start: usize, bin_ppm: f64) {
    if lines.len().saturating_sub(start) <= 1 || bin_ppm <= 0.0 {
        return;
    }
    let inv = 1.0 / bin_ppm;
    let orig_len = lines.len();
    let mut split = Vec::with_capacity((orig_len - start) * 2);
    for l in &lines[start..orig_len] {
        let pos = l.ppm * inv;
        let lo = pos.floor();
        let frac = pos - lo;
        let w0 = 1.0 - frac;
        if w0 > 0.0 {
            split.push(Line {
                spin: l.spin,
                ppm: lo * bin_ppm,
                intensity: l.intensity * w0,
            });
        }
        if frac > 0.0 {
            split.push(Line {
                spin: l.spin,
                ppm: (lo + 1.0) * bin_ppm,
                intensity: l.intensity * frac,
            });
        }
    }
    split.sort_unstable_by(|a, b| a.spin.cmp(&b.spin).then_with(|| a.ppm.total_cmp(&b.ppm)));
    lines.truncate(start);
    if split.is_empty() {
        return;
    }
    let mut cur = split[0];
    for next in split.into_iter().skip(1) {
        if next.spin == cur.spin && next.ppm == cur.ppm {
            cur.intensity += next.intensity;
        } else {
            lines.push(cur);
            cur = next;
        }
    }
    lines.push(cur);
}

impl Cluster {
    pub(super) fn lines(
        &self,
        system: &System,
        local: &mut [f64],
        mhz: f64,
        selected: Option<usize>,
        lines: &mut Vec<Line>,
    ) -> Result<()> {
        if selected.is_some_and(|i| !self.sites.contains(&i)) {
            return Ok(());
        }
        if selected.is_none() {
            let mut cache = self.cache.borrow_mut();
            let matches = |entry: &CacheEntry| {
                entry.mhz == mhz
                    && entry.params.len() == self.dep_params.len()
                    && self
                        .dep_params
                        .iter()
                        .zip(&entry.params)
                        .all(|(&p, &v)| local[p] == v)
            };
            if let Some(hit) = cache.iter().position(matches) {
                if hit > 0 {
                    cache[..=hit].rotate_right(1);
                }
                lines.extend_from_slice(&cache[0].lines);
                return Ok(());
            }
        }
        let start_len = lines.len();
        // Snapshot the unmodified shift values of this cluster's sites so we
        // restore `local` cleanly before storing parameter snapshots.
        let base_shifts: Vec<f64> = self.sites.iter().map(|&i| local[i]).collect();
        for mut state in 0..self.conditions {
            for (&i, &base) in self.sites.iter().zip(&base_shifts) {
                local[i] = base;
            }
            let mut weight = 1.;
            for n in &self.neighbors {
                let size = n.probabilities.len();
                let digit = state % size;
                state /= size;
                weight *= n.probabilities[digit];
                let m = digit as f64 - 0.5 * (size - 1) as f64;
                for &(i, k) in &n.edges {
                    local[i] += local[k] * m;
                }
            }
            for sector in &self.sectors {
                sector.lines(local, mhz, weight, selected, lines)?;
            }
            if self.sites.len() == 1 {
                let spin = self.sites[0];
                lines.push(Line {
                    spin,
                    ppm: local[spin] / mhz,
                    intensity: weight * system.spins[spin].nuclei() as f64,
                });
            }
        }
        for (&i, &base) in self.sites.iter().zip(&base_shifts) {
            local[i] = base;
        }
        merge_cluster_lines(lines, start_len, LINE_MERGE_HZ / mhz);
        if selected.is_none() {
            let mut cache = self.cache.borrow_mut();
            cache.rotate_right(1);
            cache[0].mhz = mhz;
            cache[0].params.clear();
            cache[0]
                .params
                .extend(self.dep_params.iter().map(|&p| local[p]));
            cache[0].lines.clear();
            cache[0].lines.extend_from_slice(&lines[start_len..]);
        }
        Ok(())
    }
}

impl Hamiltonian {
    pub(in super::super) fn warning(
        &self,
        system: &System,
        mhz: f64,
        widths: Option<&super::super::GroupWidths>,
    ) -> Option<String> {
        if self.clusters.is_empty() {
            return None;
        }
        let mut pairs = vec![];
        let mut strong = vec![];
        // Final-parameter screens only. Keep the same partition throughout
        // refinement, including when a fitted coupling goes through zero.
        let count = system.spins.len();
        let width = |i: usize| widths.map_or(system.linewidth_hz, |w| w.hz[i]);
        let mut shifts = vec![0.; count];
        let mut dynamic = vec![false; count];
        for cluster in &self.clusters {
            for n in &cluster.neighbors {
                // Even across a wide gap, an external site can distinguish
                // two projections exchanged by a strongly mixed internal pair.
                // Equal couplings see the conserved sum and need no alert.
                let coupling = |i| {
                    n.edges
                        .iter()
                        .find(|&&(site, _)| i == site)
                        .map_or(0., |&(_, k)| system.couplings[k - count].hz)
                };
                dynamic[n.site] |= system.couplings.iter().any(|j| {
                    cluster.sites.contains(&j.a)
                        && cluster.sites.contains(&j.b)
                        && j.hz.abs() >= width(j.a).min(width(j.b))
                        && (system.spins[j.a].ppm - system.spins[j.b].ppm).abs() * mhz
                            < 2. * j.hz.abs()
                        && (coupling(j.a) - coupling(j.b)).abs() >= width(n.site)
                });
                for &(a, k) in &n.edges {
                    let b = n.site;
                    if a < b {
                        let pair = format!("{}–{}", a + 1, b + 1);
                        let j = &system.couplings[k - system.spins.len()];
                        let gap = (system.spins[a].ppm - system.spins[b].ppm).abs() * mhz;
                        if gap < 10. * j.hz.abs() {
                            strong.push(pair.clone());
                        }
                        // Isolated AB displacement, summed in absolute value per
                        // partner nucleus as a warning scale, never a correction.
                        let delta = 0.5 * (gap.hypot(j.hz) - gap);
                        shifts[a] += delta * system.spins[b].count as f64;
                        shifts[b] += delta * system.spins[a].count as f64;
                        pairs.push(pair);
                    }
                }
            }
        }
        let mut risk = String::new();
        if !strong.is_empty() {
            risk.push_str(&format!(
                " Δν < 10|J| for {}. Strong mixing may bias the assignment.",
                strong.join(", ")
            ));
        }
        let sites = |flags: &[bool]| {
            flags
                .iter()
                .enumerate()
                .filter(|&(_, &on)| on)
                .map(|(i, _)| (i + 1).to_string())
                .collect::<Vec<_>>()
                .join(", ")
        };
        let affected = sites(&dynamic);
        if !affected.is_empty() {
            risk.push_str(&format!(
                " Strongly mixed partners with unequal couplings can also perturb distant site(s) {affected}."
            ));
        }
        let narrow = sites(
            &(0..count)
                .map(|i| shifts[i] >= 0.15 * width(i))
                .collect::<Vec<_>>(),
        );
        if !narrow.is_empty() {
            risk.push_str(&format!(
                " Crossing shifts may exceed 15% of linewidth at site(s) {narrow}."
            ));
        }
        Some(format!(
            "Local quantum approximation for oversized networks. Clusters solve strongly coupled blocks exactly within a work budget. Site pairs {} retain static J splittings on both sides but omit cross-cluster mixing and dynamics.{risk}",
            pairs.join(", ")
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spin::{Coupling, Grid, Spin, lines as exact_lines};

    fn network(counts: &[usize]) -> System {
        System {
            spins: counts
                .iter()
                .enumerate()
                .map(|(i, &count)| Spin {
                    ppm: 1. + i as f64 * 0.01,
                    sigma_ppm: 0.3,
                    count,
                    pinned: false,
                    copies: 1,
                })
                .collect(),
            couplings: (1..counts.len())
                .map(|b| Coupling {
                    a: b - 1,
                    b,
                    hz: 8.,
                    sigma_hz: 1.,
                })
                .collect(),
            linewidth_hz: 1.,
        }
    }

    /// Legacy greedy 5-nuclei cluster baseline for head-to-head regression checks.
    fn legacy_5_nuclei_partition(
        system: &System,
        sites: &[usize],
        mhz: f64,
    ) -> Result<Vec<Cluster>> {
        let mut edges = vec![];
        for j in &system.couplings {
            if (j.hz != 0. || j.sigma_hz > 0.) && sites.contains(&j.a) && sites.contains(&j.b) {
                let gap = (system.spins[j.a].ppm - system.spins[j.b].ppm) * mhz;
                edges.push((j.a, j.b, j.hz.abs() / gap.hypot(system.linewidth_hz)));
            }
        }
        edges.sort_by(|a, b| b.2.total_cmp(&a.2));
        let mut groups: Vec<_> = sites.iter().map(|&s| vec![s]).collect();
        for (a, b, _) in edges {
            let i = groups.iter().position(|g| g.contains(&a)).unwrap();
            let k = groups.iter().position(|g| g.contains(&b)).unwrap();
            if i != k
                && groups[i]
                    .iter()
                    .chain(&groups[k])
                    .map(|&s| system.spins[s].count)
                    .sum::<usize>()
                    <= 5
            {
                let moved = std::mem::take(&mut groups[k]);
                groups[i].extend(moved);
            }
        }
        build_clusters(system, groups)
    }

    fn trace_l2_diff(a: &[Line], b: &[Line], lo: f64, hi: f64, mhz: f64, width_hz: f64) -> f64 {
        let n = 4096;
        let ppm: Vec<f64> = (0..n)
            .map(|i| hi - (hi - lo) * (i as f64) / ((n - 1) as f64))
            .collect();
        let grid = Grid::new(&ppm, mhz).unwrap();
        let mut ya = vec![0.0; n];
        let mut yb = vec![0.0; n];
        grid.render(a, width_hz, &mut ya);
        grid.render(b, width_hz, &mut yb);
        let diff: f64 = ya.iter().zip(&yb).map(|(x, y)| (x - y).powi(2)).sum();
        let norm: f64 = ya.iter().map(|x| x * x).sum();
        (diff / norm.max(1e-30)).sqrt()
    }

    fn eval_clusters(sys: &System, clusters: &[Cluster], mhz: f64) -> Vec<Line> {
        let mut params: Vec<f64> = sys
            .spins
            .iter()
            .map(|s| s.ppm * mhz)
            .chain(sys.couplings.iter().map(|j| j.hz))
            .collect();
        let mut out = Vec::new();
        for c in clusters {
            c.lines(sys, &mut params, mhz, None, &mut out).unwrap();
        }
        out
    }

    #[test]
    fn assignment_only_partitions_oversized_components() {
        let mut s = network(&[1; 10]);
        assert!(
            Hamiltonian::new(&s, true)
                .err()
                .unwrap()
                .contains("magnetization block")
        );
        let q = Hamiltonian::for_assignment(&s, 500.).unwrap();
        let w = q.warning(&s, 500., None).unwrap();
        assert!(w.contains("Local quantum approximation") && w.contains("Δν"));
        let lines = q.lines(&s, 500.).unwrap();
        assert!((lines.iter().map(|l| l.intensity).sum::<f64>() - 10.).abs() < 1e-9);

        // Two disconnected five-spin components stay exact.
        s.couplings[4].hz = 0.;
        s.couplings[4].sigma_hz = 0.;
        let q = Hamiltonian::for_assignment(&s, 500.).unwrap();
        assert!(q.warning(&s, 500., None).is_none());
        let actual = q.lines(&s, 500.).unwrap();
        let expected = Hamiltonian::new(&s, true).unwrap().lines(&s, 500.).unwrap();
        assert_eq!(actual.len(), expected.len());
        for (x, y) in actual.iter().zip(&expected) {
            assert_eq!((x.spin, x.ppm, x.intensity), (y.spin, y.ppm, y.intensity));
        }
    }

    #[test]
    fn shared_boundary_keeps_the_ab_roof_and_splits_both_sides() {
        let mut s = network(&[1, 1, 4, 4, 4, 4]);
        s.spins[0].ppm = 0.994;
        s.spins[1].ppm = 1.006;
        for (i, x) in s.spins.iter_mut().enumerate().skip(2) {
            x.ppm = 2. + i as f64;
        }
        s.couplings.push(Coupling {
            a: 2,
            b: 0,
            hz: 0.,
            sigma_hz: 1.,
        });
        for j in &mut s.couplings[1..] {
            j.hz = 0.;
        }
        assert!(Hamiltonian::new(&s, true).err().unwrap().contains("4096"));
        let q = Hamiltonian::for_assignment(&s, 500.).unwrap();
        s.couplings[1].hz = 4.;
        s.couplings.last_mut().unwrap().hz = 4.;
        let w = q.warning(&s, 500., None).unwrap();
        assert!(w.contains("Local quantum approximation") && !w.contains("Δν"));
        let lines = q.lines(&s, 500.).unwrap();
        assert!((lines.iter().map(|l| l.intensity).sum::<f64>() - 18.).abs() < 1e-9);

        let exact = Hamiltonian::new(&s, false)
            .unwrap()
            .lines(&s, 500.)
            .unwrap();
        let height = |sticks: &[Line], hz: f64| {
            sticks
                .iter()
                .map(|l| l.intensity / (1. + (2. * (l.ppm * 500. - hz)).powi(2)))
                .sum::<f64>()
        };
        let (mut error, mut power) = (0., 0.);
        for center in [500., 2000.] {
            for i in -600..=600 {
                let hz = center + i as f64 * 0.05;
                let y = height(&exact, hz);
                error += (height(&lines, hz) - y).powi(2);
                power += y * y;
            }
        }
        let relative_error = (error / power).sqrt();
        assert!(relative_error < 0.02, "{relative_error}");
    }

    #[test]
    fn distant_static_neighbor_can_still_see_internal_motion() {
        let mut s = network(&[1, 1, 4]);
        s.linewidth_hz = 1.5;
        s.spins[0].ppm = 0.999;
        s.spins[1].ppm = 1.001;
        s.spins[2].ppm = 2.;
        s.couplings[0].hz = -12.;
        s.couplings.push(Coupling {
            a: 0,
            b: 2,
            hz: 0.,
            sigma_hz: 3.,
        });
        // Force a 2+1 split on a six-nucleus network so the ordinary
        // exact solver serves as a reference under identical parameters.
        let q = Hamiltonian {
            isolated: vec![],
            sectors: vec![],
            clusters: legacy_5_nuclei_partition(&s, &[0, 1, 2], 500.).unwrap(),
        };
        let x: Vec<_> = (0..3201)
            .map(|i| (960. + i as f64 * 0.025) / 500.)
            .collect();
        let mismatch = |s: &System| {
            let exact = crate::spin::simulate(s, &x, 500.).unwrap();
            let mut local = vec![0.; x.len()];
            crate::spin::Grid::new(&x, 500.).unwrap().render(
                &q.lines(s, 500.).unwrap(),
                s.linewidth_hz,
                &mut local,
            );
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
            (1. - dot(&exact, &local).powi(2) / (dot(&exact, &exact) * dot(&local, &local))).sqrt()
        };
        let unequal = q.warning(&s, 500., None).unwrap();
        assert!(unequal.contains("unequal") && !unequal.contains("Δν"));
        let error = mismatch(&s);
        assert!(error > 0.3, "{error}");
        s.couplings.last_mut().unwrap().hz = 8.;
        let error = mismatch(&s);
        assert!(error < 0.1, "{error}");
        let equal = q.warning(&s, 500., None).unwrap();
        assert!(!equal.contains("unequal") && !equal.contains("15%"));
        s.spins[2].ppm = 1.25;
        let narrow = q.warning(&s, 500., None).unwrap();
        assert!(narrow.contains("15%") && !narrow.contains("Δν"));
        let mut widths = crate::spin::GroupWidths {
            hz: vec![4.; s.spins.len()],
            shared_hz: 1.5,
            shared_gaussian_fraction: 0.,
            shared_error: 0.3,
            limited: vec![false; s.spins.len()],
        };
        assert!(!q.warning(&s, 500., Some(&widths)).unwrap().contains("15%"));
        widths.hz[0] = 1.;
        widths.hz[1] = 1.;
        assert!(q.warning(&s, 500., Some(&widths)).unwrap().contains("15%"));
    }

    #[test]
    fn unmanageable_clusters_fail_instead_of_losing_edges() {
        let mut s = network(&[1; 15]);
        for b in 2..s.spins.len() {
            for a in 0..b - 1 {
                s.couplings.push(Coupling {
                    a,
                    b,
                    hz: 1.,
                    sigma_hz: 0.,
                });
            }
        }
        assert!(
            Hamiltonian::for_assignment(&s, 500.)
                .err()
                .unwrap()
                .contains("external spin configurations")
        );
        let big = network(&[64, 64]);
        assert!(
            Hamiltonian::for_assignment(&big, 500.)
                .err()
                .unwrap()
                .contains("too large")
        );
    }

    #[test]
    fn work_budgeted_hilbert_clusters_beat_legacy_five_nuclei_partition() {
        // 1. Pooled CH3(CH2)4 (11H, 5 sites)
        let pentyl = System {
            spins: vec![
                Spin {
                    ppm: 0.90,
                    sigma_ppm: 0.3,
                    count: 3,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.32,
                    sigma_ppm: 0.3,
                    count: 2,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.35,
                    sigma_ppm: 0.3,
                    count: 2,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.62,
                    sigma_ppm: 0.3,
                    count: 2,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 2.30,
                    sigma_ppm: 0.3,
                    count: 2,
                    pinned: false,
                    copies: 1,
                },
            ],
            couplings: vec![
                Coupling {
                    a: 0,
                    b: 1,
                    hz: 7.2,
                    sigma_hz: 1.0,
                },
                Coupling {
                    a: 1,
                    b: 2,
                    hz: 7.2,
                    sigma_hz: 1.0,
                },
                Coupling {
                    a: 2,
                    b: 3,
                    hz: 7.2,
                    sigma_hz: 1.0,
                },
                Coupling {
                    a: 3,
                    b: 4,
                    hz: 7.4,
                    sigma_hz: 1.0,
                },
            ],
            linewidth_hz: 1.0,
        };
        let sites: Vec<usize> = (0..5).collect();
        let exact_p = exact_lines(&pentyl, 500.0).unwrap();
        let new_p = eval_clusters(&pentyl, &partition(&pentyl, &sites, 500.0).unwrap(), 500.0);
        let old_p = eval_clusters(
            &pentyl,
            &legacy_5_nuclei_partition(&pentyl, &sites, 500.0).unwrap(),
            500.0,
        );
        let err_new = trace_l2_diff(&exact_p, &new_p, 0.5, 2.7, 500.0, 1.0);
        let err_old = trace_l2_diff(&exact_p, &old_p, 0.5, 2.7, 500.0, 1.0);
        assert!(
            err_new < 0.08 && err_new < err_old,
            "Pentyl new={err_new} vs old={err_old}"
        );

        // 2. Strongly coupled 8-spin chain stays exact (0.0000 error!) under WORK_BUDGET.
        for &(delta_hz, j_hz) in &[(6.0, 8.0), (40.0, 7.0), (150.0, 7.0)] {
            let chain = System {
                spins: (0..8)
                    .map(|i| Spin {
                        ppm: 1.0 + (i as f64) * delta_hz / 500.0,
                        sigma_ppm: 0.3,
                        count: 1,
                        pinned: false,
                        copies: 1,
                    })
                    .collect(),
                couplings: (0..7)
                    .map(|i| Coupling {
                        a: i,
                        b: i + 1,
                        hz: j_hz,
                        sigma_hz: 1.0,
                    })
                    .collect(),
                linewidth_hz: 1.0,
            };
            let s8: Vec<usize> = (0..8).collect();
            let exact_c = exact_lines(&chain, 500.0).unwrap();
            let new_c = eval_clusters(&chain, &partition(&chain, &s8, 500.0).unwrap(), 500.0);
            let old_c = eval_clusters(
                &chain,
                &legacy_5_nuclei_partition(&chain, &s8, 500.0).unwrap(),
                500.0,
            );
            let hi = 1.3 + 8.0 * delta_hz / 500.0;
            let err_new = trace_l2_diff(&exact_c, &new_c, 0.7, hi, 500.0, 1.0);
            let err_old = trace_l2_diff(&exact_c, &old_c, 0.7, hi, 500.0, 1.0);
            assert!(
                err_new < err_old && new_c.iter().all(|l| l.intensity >= 0.0),
                "8-spin Δν={delta_hz}: new={err_new} vs old={err_old}"
            );
        }

        // 3. Menthone 10H ring core + Me at 400/500/600 MHz
        let menthone_core = System {
            spins: vec![
                Spin {
                    ppm: 2.38,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 2.02,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.88,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.98,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.36,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 2.08,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.38,
                    sigma_ppm: 0.4,
                    count: 1,
                    pinned: false,
                    copies: 1,
                },
                Spin {
                    ppm: 1.01,
                    sigma_ppm: 0.4,
                    count: 3,
                    pinned: false,
                    copies: 1,
                },
            ],
            couplings: vec![
                Coupling {
                    a: 0,
                    b: 1,
                    hz: -13.0,
                    sigma_hz: 3.0,
                },
                Coupling {
                    a: 0,
                    b: 2,
                    hz: 4.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 1,
                    b: 2,
                    hz: 12.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 2,
                    b: 7,
                    hz: 6.4,
                    sigma_hz: 1.5,
                },
                Coupling {
                    a: 2,
                    b: 3,
                    hz: 3.5,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 2,
                    b: 4,
                    hz: 11.5,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 3,
                    b: 4,
                    hz: -13.0,
                    sigma_hz: 3.0,
                },
                Coupling {
                    a: 3,
                    b: 5,
                    hz: 3.5,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 3,
                    b: 6,
                    hz: 12.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 4,
                    b: 5,
                    hz: 12.0,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 4,
                    b: 6,
                    hz: 3.5,
                    sigma_hz: 2.0,
                },
                Coupling {
                    a: 5,
                    b: 6,
                    hz: -13.0,
                    sigma_hz: 3.0,
                },
            ],
            linewidth_hz: 1.0,
        };
        let sm: Vec<usize> = (0..8).collect();
        for mhz in [400.0, 500.0, 600.0] {
            let exact_m = exact_lines(&menthone_core, mhz).unwrap();
            let new_m = eval_clusters(
                &menthone_core,
                &partition(&menthone_core, &sm, mhz).unwrap(),
                mhz,
            );
            let old_m = eval_clusters(
                &menthone_core,
                &legacy_5_nuclei_partition(&menthone_core, &sm, mhz).unwrap(),
                mhz,
            );
            let err_new = trace_l2_diff(&exact_m, &new_m, 0.7, 2.7, mhz, 1.0);
            let err_old = trace_l2_diff(&exact_m, &old_m, 0.7, 2.7, mhz, 1.0);
            assert!(
                err_new <= err_old,
                "Menthone 10H {mhz} MHz: new={err_new} vs old={err_old}"
            );
        }
    }
}
