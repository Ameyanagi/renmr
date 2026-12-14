//! High-field observation of one isotope coupled to passive spin-½ nuclei.
//!
//! Active sites retain their full isotropic spin Hamiltonian. Between unlike
//! nuclei the secular approximation keeps J Iz Sz and omits flip-flops. It
//! requires the laboratory Larmor-frequency separation to be much larger
//! than the coupling. The caller chooses the observed isotope and supplies
//! its MHz frequency. The passive frequencies are not required or checked.
//!
//! Each passive group must conserve its total z projection during detection.
//! This excludes polarization transfer, partial decoupling and mixing between
//! passive groups with different couplings to the active sites. Omit a group
//! for ideal decoupling. Natural-abundance mixtures require separate weighted
//! spectra. Coupling signs are inputs, not generally identifiable from a 1D
//! spectrum. Reversing all signs for one group leaves this average unchanged.
use super::{Grid, Hamiltonian, Line, System, validate};
use crate::Result;

/// Maximum product of (count + 1) across groups touching one connected
/// active component. The usual exact active-state and block limits also apply.
pub const MAX_PROJECTIONS: usize = 256;

/// One passive spin or equivalent set sharing a coupling vector.
///
/// For one phosphorus coupled to two observed sites, supply one group with
/// two entries. Two separate groups describe independent passive projections.
#[derive(Clone, Debug, PartialEq)]
pub struct PassiveGroup {
    /// Number of equivalent spin-½ nuclei, from 1 through 64.
    pub count: usize,
    /// Pairs of zero-based active site index and signed J in Hz per nucleus.
    /// All nuclei within one active site must have the same coupling.
    pub couplings: Vec<(usize, f64)>,
}

/// Conditional transition positions in ppm on the active isotope's axis.
/// Integrated intensities sum to the number of active nuclei. Coincident
/// transitions may appear separately. No projection is sampled or discarded.
pub fn lines(active: &System, passive: &[PassiveGroup], mhz: f64) -> Result<Vec<Line>> {
    validate(active, mhz)?;
    let n = active.spins.len();
    let mut coupled = false;
    for group in passive {
        if !(1..=64).contains(&group.count) {
            return Err("Expected 1–64 spin-½ nuclei per passive group".into());
        }
        let mut used = std::collections::BTreeSet::new();
        for &(site, j) in &group.couplings {
            if site >= n || !j.is_finite() || !used.insert(site) {
                return Err(
                    "Expected one finite J per distinct active site in a passive group".into(),
                );
            }
            coupled |= j != 0.;
        }
    }
    if !coupled {
        return Hamiltonian::new(active, false)?.lines(active, mhz);
    }

    // The detected magnetization is additive across disconnected active
    // components. Even a shared passive group can be marginalized separately
    // there, avoiding an exponential product of unrelated projections.
    let mut adjacent = vec![vec![]; n];
    for edge in &active.couplings {
        if edge.hz != 0. {
            adjacent[edge.a].push(edge.b);
            adjacent[edge.b].push(edge.a);
        }
    }
    let mut visited = vec![false; n];
    let mut result = Vec::new();
    for root in 0..n {
        if visited[root] {
            continue;
        }
        visited[root] = true;
        let mut sites = vec![root];
        let mut next = 0;
        while next < sites.len() {
            for &neighbor in &adjacent[sites[next]] {
                if !visited[neighbor] {
                    visited[neighbor] = true;
                    sites.push(neighbor);
                }
            }
            next += 1;
        }
        sites.sort_unstable();
        let local = |i| sites.binary_search(&i).ok();
        let mut component = System {
            spins: sites.iter().map(|&i| active.spins[i].clone()).collect(),
            couplings: active
                .couplings
                .iter()
                .filter_map(|j| {
                    Some(super::Coupling {
                        a: local(j.a)?,
                        b: local(j.b)?,
                        ..*j
                    })
                })
                .collect(),
            linewidth_hz: active.linewidth_hz,
        };
        let hamiltonian = Hamiltonian::new(&component, false)?;
        let mut projections = Vec::new();
        let mut combinations = 1;
        for group in passive {
            let edges: Vec<_> = group
                .couplings
                .iter()
                .filter(|(_, j)| *j != 0.)
                .filter_map(|&(i, j)| Some((local(i)?, j)))
                .collect();
            if edges.is_empty() {
                continue;
            }
            combinations *= group.count + 1;
            if combinations > MAX_PROJECTIONS {
                return Err(format!(
                    "More than {MAX_PROJECTIONS} passive projections for the active component at site {}",
                    root + 1
                ));
            }
            // k up spins have m = k - count/2 and probability C(count,k)/2^count.
            let mut weights = vec![0.5_f64.powi(group.count as i32)];
            for k in 0..group.count {
                weights.push(weights[k] * (group.count - k) as f64 / (k + 1) as f64);
            }
            projections.push((edges, weights));
        }
        let mut shifts = vec![0.; sites.len()];
        for mut index in 0..combinations {
            shifts.fill(0.);
            let mut weight = 1.;
            for (edges, weights) in &projections {
                let k = index % weights.len();
                index /= weights.len();
                let m = k as f64 - 0.5 * (weights.len() - 1) as f64;
                weight *= weights[k];
                for &(i, j) in edges {
                    shifts[i] += m * j;
                }
            }
            // Change the active frequencies before diagonalization. Shifting
            // finished multiplets would miss projection-dependent mixing.
            for (i, s) in component.spins.iter_mut().enumerate() {
                s.ppm = active.spins[sites[i]].ppm + shifts[i] / mhz;
            }
            for mut line in hamiltonian.lines(&component, mhz)? {
                line.spin = sites[line.spin];
                line.intensity *= weight;
                result.push(line);
            }
        }
    }
    Ok(result)
}

/// Render cached transitions (or one component's lines) using the same
/// Lorentzian grid renderer as [super::simulate]. One FWHM in Hz applies
/// to every transition. The MHz value must match the transition calculation.
pub fn render(lines: &[Line], ppm: &[f64], mhz: f64, linewidth_hz: f64) -> Result<Vec<f64>> {
    if !mhz.is_finite() || mhz <= 0. || !linewidth_hz.is_finite() || linewidth_hz <= 0. {
        return Err("Field frequency and linewidth must be positive and finite".into());
    }
    if lines
        .iter()
        .any(|l| !l.ppm.is_finite() || !l.intensity.is_finite() || l.intensity < 0.)
    {
        return Err("Expected finite transition shifts and nonnegative finite intensities".into());
    }
    let grid = Grid::new(ppm, mhz)?;
    let mut trace = vec![0.; ppm.len()];
    grid.render(lines, linewidth_hz, &mut trace);
    Ok(trace)
}

/// Simulate one observed channel on an ascending or descending uniform ppm grid.
pub fn simulate(
    active: &System,
    passive: &[PassiveGroup],
    ppm: &[f64],
    mhz: f64,
) -> Result<Vec<f64>> {
    render(&lines(active, passive, mhz)?, ppm, mhz, active.linewidth_hz)
}

mod fit;
pub use fit::{Evidence, Fit, fit};
