//! Local quantum approximation for oversized components in automatic fits.
//! A crossing J contributes J Iz_i m_j to each endpoint's cluster. Average
//! over the high-temperature distribution of the external site's total m_j.
//! A shared external site has *one* m_j even if several edges lead to it.
//! This retains conditional splittings but neglects the transverse part of
//! crossing couplings and the evolution of external spins during detection.
use super::{Hamiltonian, Line, Result, Sector, System, component};

// A five-spin cluster has at most 10 states per magnetization block.
// Bound the number of conditional solves too, e.g. for high-degree graphs.
const MAX_NUCLEI: usize = 5;
const MAX_CONDITIONS: usize = 256;

pub(super) struct Cluster {
    sites: Vec<usize>,
    sectors: Vec<Sector>,
    neighbors: Vec<Neighbor>,
    conditions: usize,
}

struct Neighbor {
    site: usize,
    // (inside site, index of J in the parameter vector)
    edges: Vec<(usize, usize)>,
    probabilities: Vec<f64>,
}

pub(super) fn partition(system: &System, sites: &[usize], mhz: f64) -> Result<Vec<Cluster>> {
    // Merge the most strongly mixing pairs first. Use the linewidth as a
    // floor for unresolved shifts, so near-degenerate ties favor larger J.
    let mut edges = vec![];
    for j in &system.couplings {
        if (j.hz != 0. || j.sigma_hz > 0.) && sites.contains(&j.a) {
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
                <= MAX_NUCLEI
        {
            let moved = std::mem::take(&mut groups[k]);
            groups[i].extend(moved);
        }
    }
    if groups.iter().all(|group| group.len() <= 1) {
        return Err("Coupled sites are too large for a local quantum cluster".into());
    }
    let mut clusters = vec![];
    for group in groups.into_iter().filter(|g| !g.is_empty()) {
        let mut neighbors: Vec<Neighbor> = vec![];
        let mut conditions = 1;
        for (k, j) in system.couplings.iter().enumerate() {
            if j.hz == 0. && j.sigma_hz == 0. {
                continue;
            }
            let (inside, outside) = match (group.contains(&j.a), group.contains(&j.b)) {
                (true, false) => (j.a, j.b),
                (false, true) => (j.b, j.a),
                _ => continue,
            };
            let edge = (inside, system.spins.len() + k);
            if let Some(n) = neighbors.iter_mut().find(|n| n.site == outside) {
                n.edges.push(edge);
                continue;
            }
            let count = system.spins[outside].count;
            conditions *= count + 1;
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
        });
    }
    Ok(clusters)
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
        for mut state in 0..self.conditions {
            for &i in &self.sites {
                local[i] = system.spins[i].ppm * mhz;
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
                    intensity: weight * system.spins[spin].count as f64,
                });
            }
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
                .filter(|(_, v)| **v)
                .map(|(i, _)| (i + 1).to_string())
                .collect::<Vec<_>>()
                .join(", ")
        };
        if dynamic.contains(&true) {
            risk.push_str(&format!(" Check site(s) {} for unequal couplings to a strongly mixed pair in another cluster. Even widely separated signals can be distorted.", sites(&dynamic)));
        }
        // A Lorentzian shifted by 0.15 FWHM has a 21% relative L2
        // mismatch after scaling. Cancellation and overlap can reduce it.
        let narrow: Vec<_> = shifts
            .iter()
            .enumerate()
            .map(|(i, &v)| v >= 0.15 * width(i))
            .collect();
        if narrow.contains(&true) {
            risk.push_str(&format!(" Estimated pair displacements reach ≥15% of the linewidth at site(s) {}. Check with a smaller exact model.", sites(&narrow)));
        }
        Some(format!(
            "Local quantum approximation for oversized networks. Clusters mix up to {MAX_NUCLEI} nuclei exactly. Site pairs {} retain static J splittings on both sides but omit cross-cluster mixing and dynamics.{risk}",
            pairs.join(", ")
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spin::{Coupling, Spin};

    fn network(counts: &[usize]) -> System {
        System {
            spins: counts
                .iter()
                .enumerate()
                .map(|(i, &count)| Spin {
                    count,
                    ppm: 1. + i as f64 * 0.012,
                    sigma_ppm: 0.1,
                    pinned: false,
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
        // A strongly coupled AB pair next to four equivalent distant X.
        // Zero-initialized variable edges must remain in the fit topology.
        // At fixed J=0 the exact simulator can factor out the tail, giving
        // an independent reference for the whole spectrum.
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
        assert!(w.contains("1–3") && w.contains("2–3") && !w.contains("Δν"));
        let lines = q.lines(&s, 500.).unwrap();
        let area = |hz: f64| {
            lines
                .iter()
                .filter(|l| (l.ppm * 500. - hz).abs() < 1e-7)
                .map(|l| l.intensity)
                .sum::<f64>()
        };
        // Both AB frequencies see the same X projection. The outermost
        // line weighs 1/16 of the AB outer line. X sees a 1:2:1 triplet.
        assert!((area(491. - 8.) - 0.1 / 16.).abs() < 1e-10);
        assert!((area(2000. - 4.) - 1.).abs() < 1e-10);
        assert!((area(2000.) - 2.).abs() < 1e-10);
        assert!((area(2000. + 4.) - 1.).abs() < 1e-10);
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
        // Force a partition on a six-nucleus network so the ordinary
        // exact solver can serve as a reference under the same parameters.
        let q = Hamiltonian {
            isolated: vec![],
            sectors: vec![],
            clusters: partition(&s, &[0, 1, 2], 500.).unwrap(),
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
}
