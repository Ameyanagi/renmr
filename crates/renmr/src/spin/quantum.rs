//! Isotropic Hamiltonian for magnetically equivalent groups of spin-½ nuclei.
//! Exact unless an assignment explicitly enables local quantum clusters.
//! Prepare the operators once. A fit changes their coefficients, never the basis.
use super::{Line, Result, System};

mod cluster;
use cluster::Cluster;

const MAX_STATES: usize = 4096;
const MAX_BLOCK: usize = 128;

pub(super) struct Hamiltonian {
    isolated: Vec<usize>,
    sectors: Vec<Sector>,
    clusters: Vec<Cluster>,
}

struct Sector {
    weight: f64,
    blocks: Vec<Block>,
}

struct Raising {
    site: usize,
    // Nonzero matrix elements (lower row, upper row, coefficient) of I+.
    entries: Vec<(usize, usize, f64)>,
}

struct Block {
    size: usize,
    // (row-major matrix element, shift or coupling index, coefficient)
    terms: Vec<(usize, usize, f64)>,
    raising: Vec<Raising>,
}

impl super::Fit {
    /// Signed contribution of one zero-based spin site, in measured units.
    /// Use the fit's ppm grid and MHz. Summing over sites reproduces the
    /// fitted trace excluding external satellites. Mixed transitions can have
    /// negative contributions. Interpret degenerate transitions in aggregate.
    /// Clustered fits use their original local quantum approximation.
    /// Each projected transition retains the width used by the total fit.
    pub fn site_projection(&self, site: usize, ppm: &[f64], mhz: f64) -> Result<Vec<f64>> {
        super::validate(&self.system, mhz)?;
        if !self.gaussian_fraction.is_finite() || !(0.0..=1.0).contains(&self.gaussian_fraction) {
            return Err("Invalid pseudo-Voigt Gaussian fraction".into());
        }
        if site >= self.system.spins.len() {
            return Err("Unknown spin site".into());
        }
        let grid = super::Grid::new(ppm, mhz)?;
        let h = if self.clustered {
            // Partitioning uses the starting parameters, including pinned shifts.
            let (start, _) = super::fit_start(&self.system, &self.initial, mhz)?;
            Hamiltonian::for_assignment(&start, mhz)?
        } else {
            Hamiltonian::new(&self.system, true)?
        };
        let sticks = h.collect_lines(&self.system, mhz, Some(site))?;
        let mut y = vec![0.; ppm.len()];
        if let Some(w) = &self.group_widths {
            // The kernel looks up each transition's dominant spin, even when
            // a different site's detection operator is being projected.
            grid.render_voigt(&sticks, 1., &w.hz, self.gaussian_fraction, &mut y);
        } else {
            grid.render_voigt(
                &sticks,
                self.system.linewidth_hz,
                &[],
                self.gaussian_fraction,
                &mut y,
            );
        }
        for point in &mut y {
            *point *= self.scale;
        }
        Ok(y)
    }
}

impl Hamiltonian {
    pub fn new(system: &System, fitting: bool) -> Result<Self> {
        Self::prepare(system, fitting, None)
    }

    /// Allow local quantum clusters for oversized components during assignment.
    /// Keep the partition fixed during optimization, including when a J crosses
    /// zero. The caller must include warning() in the reported result.
    pub(super) fn for_assignment(system: &System, mhz: f64) -> Result<Self> {
        Self::prepare(system, true, Some(mhz))
    }

    fn prepare(system: &System, fitting: bool, assignment_mhz: Option<f64>) -> Result<Self> {
        // Only disconnected components factor. A variable J may cross zero
        // during a fit and must connect the sites even if initialized at zero.
        let mut groups: Vec<_> = (0..system.spins.len()).map(|i| vec![i]).collect();
        let mut labels: Vec<_> = (0..groups.len()).collect();
        for j in &system.couplings {
            if j.hz == 0. && !(fitting && j.sigma_hz > 0.) {
                continue;
            }
            let (a, b) = (labels[j.a], labels[j.b]);
            if a != b {
                for i in std::mem::take(&mut groups[b]) {
                    labels[i] = a;
                    groups[a].push(i);
                }
            }
        }
        let mut isolated = vec![];
        let mut clusters = vec![];
        let mut sectors = vec![];
        for sites in groups.iter().filter(|g| !g.is_empty()) {
            if sites.len() == 1 {
                isolated.push(sites[0]);
                continue;
            }
            // Constructing a component can fail only at the two exact size
            // limits. Never substitute an approximation for a failed diagonalization.
            match component(system, sites) {
                Ok(exact) => sectors.extend(exact),
                Err(e) => {
                    let Some(mhz) = assignment_mhz else {
                        return Err(e);
                    };
                    clusters.extend(cluster::partition(system, sites, mhz)?);
                }
            }
        }
        Ok(Self {
            isolated,
            sectors,
            clusters,
        })
    }

    pub fn lines(&self, system: &System, mhz: f64) -> Result<Vec<Line>> {
        self.collect_lines(system, mhz, None)
    }

    fn collect_lines(
        &self,
        system: &System,
        mhz: f64,
        selected: Option<usize>,
    ) -> Result<Vec<Line>> {
        let mut lines = vec![];
        for &spin in &self.isolated {
            if selected.is_some_and(|i| i != spin) {
                continue;
            }
            let s = &system.spins[spin];
            lines.push(Line {
                spin,
                ppm: s.ppm,
                intensity: s.nuclei() as f64,
            });
        }
        let mut parameters: Vec<_> = system
            .spins
            .iter()
            .map(|s| s.ppm * mhz)
            .chain(system.couplings.iter().map(|j| j.hz))
            .collect();
        for sector in &self.sectors {
            if selected.is_some_and(|i| !sector.blocks[0].raising.iter().any(|r| r.site == i)) {
                continue;
            }
            sector.lines(&parameters, mhz, 1., selected, &mut lines)?;
        }
        for cluster in &self.clusters {
            cluster.lines(system, &mut parameters, mhz, selected, &mut lines)?;
        }
        Ok(lines)
    }
}

impl Sector {
    fn lines(
        &self,
        parameters: &[f64],
        mhz: f64,
        weight: f64,
        selected: Option<usize>,
        lines: &mut Vec<Line>,
    ) -> Result<()> {
        let mut lower = self.blocks[0].diagonalize(parameters)?;
        for pair in self.blocks.windows(2) {
            let upper = pair[1].diagonalize(parameters)?;
            pair[0].transitions(&lower, &upper, self.weight * weight, mhz, selected, lines);
            lower = upper;
        }
        Ok(())
    }
}

fn component(system: &System, sites: &[usize]) -> Result<Vec<Sector>> {
    let mut sectors = vec![];
    // For n equivalent nuclei, the I=n/2-k multiplet occurs
    // C(n,k)-C(n,k-1) times. Both H and the detection operator
    // preserve I. Diagonalize each distinct sector only once.
    let mut states = 1;
    // Symmetry copies are separate identical spin systems. Scale one solution.
    let mut choices = vec![(Vec::new(), 2. * system.spins[sites[0]].copies as f64)];
    for &site in sites {
        let n = system.spins[site].count;
        states *= (0..=n / 2).map(|k| n - 2 * k + 1).sum::<usize>();
        if states > MAX_STATES {
            return Err(format!(
                "Exact quantum simulation exceeds {MAX_STATES} total basis states across spin sectors in the coupled component containing site {}",
                sites[0] + 1
            ));
        }
        let mut next = vec![];
        let (mut previous, mut binomial) = (0., 1.);
        for k in 0..=n / 2 {
            // Normalize by 2^(N-1) for unit integrated area per nucleus.
            let factor = (binomial - previous) / 2_f64.powi(n as i32);
            for (spins, weight) in &choices {
                let mut spins = spins.clone();
                spins.push(n - 2 * k);
                next.push((spins, weight * factor));
            }
            previous = binomial;
            binomial *= (n - k) as f64 / (k + 1) as f64;
        }
        choices = next;
    }
    let mut edges = vec![];
    for (k, j) in system.couplings.iter().enumerate() {
        let local = |site| sites.iter().position(|&s| s == site);
        if let (Some(a), Some(b)) = (local(j.a), local(j.b)) {
            edges.push((a, b, system.spins.len() + k));
        }
    }
    for (twice_i, weight) in choices {
        let blocks = blocks(sites, &twice_i, &edges)?;
        sectors.push(Sector { weight, blocks });
    }
    Ok(sectors)
}

// In a mixed-radix product state, digit d_i = m_i + I_i ranges from
// 0 to 2I_i. Raising site i increments the state number by stride[i].
fn blocks(
    sites: &[usize],
    twice_i: &[usize],
    edges: &[(usize, usize, usize)],
) -> Result<Vec<Block>> {
    let mut count = 1;
    let mut stride = vec![];
    for i in twice_i {
        stride.push(count);
        count *= i + 1;
    }
    let digit = |state: usize, i: usize| state / stride[i] % (twice_i[i] + 1);
    let mut levels = vec![vec![]; 1 + twice_i.iter().sum::<usize>()];
    let mut row = vec![0; count];
    for (state, index) in row.iter_mut().enumerate() {
        let m: usize = (0..sites.len()).map(|i| digit(state, i)).sum();
        *index = levels[m].len();
        levels[m].push(state);
    }
    let mut blocks = vec![];
    for states in levels {
        let size = states.len();
        if size > MAX_BLOCK {
            return Err(format!(
                "Exact quantum simulation requires a {size}×{size} magnetization block in the coupled component containing site {} (limit {MAX_BLOCK}×{MAX_BLOCK})",
                sites[0] + 1
            ));
        }
        let mut terms = vec![];
        let mut raising: Vec<_> = sites
            .iter()
            .map(|&site| Raising {
                site,
                entries: vec![],
            })
            .collect();
        for (r, state) in states.into_iter().enumerate() {
            let z = |i: usize| digit(state, i) as f64 - 0.5 * twice_i[i] as f64;
            let raise = |i: usize, d: usize| (((twice_i[i] - d) * (d + 1)) as f64).sqrt();
            let diagonal = r * size + r;
            for (i, &site) in sites.iter().enumerate() {
                terms.push((diagonal, site, z(i)));
                let d = digit(state, i);
                if d < twice_i[i] {
                    raising[i]
                        .entries
                        .push((r, row[state + stride[i]], raise(i, d)));
                }
            }
            // J I_a·I_b = J [Iz_a Iz_b + (I+_a I-_b + I-_a I+_b)/2].
            for &(a, b, k) in edges {
                terms.push((diagonal, k, z(a) * z(b)));
                let (da, db) = (digit(state, a), digit(state, b));
                if da < twice_i[a] && db > 0 {
                    let col = row[state + stride[a] - stride[b]];
                    let x = 0.5 * raise(a, da) * raise(b, db - 1);
                    terms.push((r * size + col, k, x));
                    terms.push((col * size + r, k, x));
                }
            }
        }
        blocks.push(Block {
            size,
            terms,
            raising,
        });
    }
    Ok(blocks)
}

struct Eigen {
    energy: Vec<f64>,
    vectors: Vec<f64>,
}

impl Block {
    // Real symmetric cyclic Jacobi. Eigenvectors are columns, stored row major.
    fn diagonalize(&self, parameters: &[f64]) -> Result<Eigen> {
        let n = self.size;
        let mut h = vec![0.; n * n];
        for &(offset, k, factor) in &self.terms {
            h[offset] += parameters[k] * factor;
        }
        let mut v = vec![0.0; n * n];
        for i in 0..n {
            v[i * n + i] = 1.0;
        }
        for _ in 0..32 {
            let mut done = true;
            for p in 0..n {
                for q in p + 1..n {
                    let x = h[p * n + q];
                    if x.abs() < 1e-11 {
                        continue;
                    }
                    done = false;
                    let tau = (h[q * n + q] - h[p * n + p]) / (2.0 * x);
                    let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = c * t;
                    h[p * n + p] -= t * x;
                    h[q * n + q] += t * x;
                    h[p * n + q] = 0.0;
                    h[q * n + p] = 0.0;
                    for k in 0..n {
                        if k != p && k != q {
                            let (a, b) = (h[k * n + p], h[k * n + q]);
                            h[k * n + p] = c * a - s * b;
                            h[p * n + k] = h[k * n + p];
                            h[k * n + q] = s * a + c * b;
                            h[q * n + k] = h[k * n + q];
                        }
                        let (a, b) = (v[k * n + p], v[k * n + q]);
                        v[k * n + p] = c * a - s * b;
                        v[k * n + q] = s * a + c * b;
                    }
                }
            }
            if done {
                return Ok(Eigen {
                    energy: (0..n).map(|i| h[i * n + i]).collect(),
                    vectors: v,
                });
            }
        }
        Err("Spin Hamiltonian diagonalization did not converge".into())
    }

    // Accumulate <upper|I+_site|lower> for display ownership. Sum the signed
    // amplitudes across sites *before* squaring for the absorption intensity.
    fn transitions(
        &self,
        lower: &Eigen,
        upper: &Eigen,
        weight: f64,
        mhz: f64,
        selected: Option<usize>,
        lines: &mut Vec<Line>,
    ) {
        let (n, m) = (self.size, upper.energy.len());
        let mut total = vec![0.; n * m];
        let mut projection = None;
        let mut owners = vec![(0, 0.); n * m];
        let mut amplitudes = vec![0.; n * m];
        for Raising { site, entries } in &self.raising {
            amplitudes.fill(0.);
            for &(i, j, coeff) in entries {
                let right = &upper.vectors[j * m..(j + 1) * m];
                for (l, row) in amplitudes.chunks_exact_mut(m).enumerate() {
                    let left = coeff * lower.vectors[i * n + l];
                    for (amp, &v) in row.iter_mut().zip(right) {
                        *amp += left * v;
                    }
                }
            }
            if selected == Some(*site) {
                projection = Some(amplitudes.clone());
            }
            for (k, &amp) in amplitudes.iter().enumerate() {
                total[k] += amp;
                if amp.abs() > owners[k].1 {
                    owners[k] = (*site, amp.abs());
                }
            }
        }
        for (k, amp) in total.into_iter().enumerate() {
            let intensity = weight * amp * amp;
            // Keep the same transitions as the total spectrum. With uniform
            // excitation and site-selective detection the signed weight is
            // w A_total A_site. Its sum over sites is w A_total².
            if intensity > 1e-14 {
                let intensity = projection
                    .as_ref()
                    .map_or(intensity, |p| weight * amp * p[k]);
                lines.push(Line {
                    spin: owners[k].0,
                    ppm: (upper.energy[k % m] - lower.energy[k / m]) / mhz,
                    intensity,
                });
            }
        }
    }
}

#[cfg(test)]
mod projection_tests;
