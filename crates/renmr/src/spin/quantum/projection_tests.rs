use super::*;
use crate::spin::{Coupling, Spin, fit, simulate};

fn system(sites: &[(f64, usize)], edges: &[(usize, usize, f64)]) -> System {
    System {
        spins: sites
            .iter()
            .map(|&(ppm, count)| Spin {
                ppm,
                count,
                sigma_ppm: 0.,
                pinned: true,
                copies: 1,
            })
            .collect(),
        couplings: edges
            .iter()
            .map(|&(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .collect(),
        linewidth_hz: 1.,
    }
}

#[test]
fn strong_ab_shares_transitions_with_opposite_signed_contributions() {
    let s = system(&[(0.994, 1), (1.006, 1)], &[(0, 1, 8.)]);
    let q = Hamiltonian::new(&s, true).unwrap();
    // Δν = 6, J = 8 Hz. In the m=0 subspace cos θ = 2/√5, sin θ = 1/√5.
    // The low-frequency site's integrated weights are 1/5, 3/5, 3/10, -1/10.
    for (site, areas) in [(0, [0.2, 0.6, 0.3, -0.1]), (1, [-0.1, 0.3, 0.6, 0.2])] {
        let mut sticks = q.collect_lines(&s, 500., Some(site)).unwrap();
        sticks.sort_by(|a, b| a.ppm.total_cmp(&b.ppm));
        assert_eq!(sticks.len(), 4);
        for ((l, hz), area) in sticks.iter().zip([491., 499., 501., 509.]).zip(areas) {
            assert!((l.ppm * 500. - hz).abs() < 1e-9);
            assert!((l.intensity - area).abs() < 1e-10);
        }
    }
}

#[test]
fn methyl_projection_agrees_with_three_equivalent_nuclei() {
    let grouped = system(&[(1., 3), (1.015, 1)], &[(0, 1, 7.)]);
    let separate = system(
        &[(1., 1), (1., 1), (1., 1), (1.015, 1)],
        &[(0, 3, 7.), (1, 3, 7.), (2, 3, 7.)],
    );
    let ppm: Vec<_> = (0..2048).map(|i| 0.9 + i as f64 * 0.0001).collect();
    let data = simulate(&grouped, &ppm, 500.).unwrap();
    let g = fit(&grouped, &ppm, &data, 500.).unwrap();
    let e = fit(&separate, &ppm, &data, 500.).unwrap();
    let ch3 = g.site_projection(0, &ppm, 500.).unwrap();
    let parts: Vec<_> = (0..3)
        .map(|i| e.site_projection(i, &ppm, 500.).unwrap())
        .collect();
    for (k, y) in ch3.iter().enumerate() {
        assert!((y - parts.iter().map(|p| p[k]).sum::<f64>()).abs() < 1e-8);
    }
}

#[test]
fn overlapping_pgmea_projections_preserve_area_first_moment_and_fit_scale() {
    let mut s = system(
        &[
            (1.22540, 3),
            (5.03869, 1),
            (3.45675, 1),
            (3.46010, 3),
            (2.03220, 3),
            (3.51380, 1),
        ],
        &[(0, 1, 6.31), (1, 2, 3.771), (1, 5, 6.8), (2, 5, -11.104)],
    );
    s.linewidth_hz = 2.28;
    let ppm: Vec<_> = (0..=32000).map(|i| 8. - i as f64 * 0.00025).collect();
    let data: Vec<_> = simulate(&s, &ppm, 400.)
        .unwrap()
        .into_iter()
        .map(|y| 2.4 * y)
        .collect();
    let f = fit(&s, &ppm, &data, 400.).unwrap();
    assert!((f.scale - 2.4).abs() < 1e-8);
    let q = Hamiltonian::new(&f.system, true).unwrap();
    let mut sum = vec![0.; ppm.len()];
    for (i, spin) in f.system.spins.iter().enumerate() {
        let lines = q.collect_lines(&f.system, 400., Some(i)).unwrap();
        let area = lines.iter().map(|l| l.intensity).sum::<f64>();
        let center = lines.iter().map(|l| l.ppm * l.intensity).sum::<f64>() / area;
        assert!((area - spin.count as f64).abs() < 1e-7);
        assert!((center - spin.ppm).abs() < 1e-7);
        for (v, y) in sum
            .iter_mut()
            .zip(f.site_projection(i, &ppm, 400.).unwrap())
        {
            *v += y;
        }
    }
    assert!(
        sum.iter()
            .zip(&f.simulated)
            .all(|(x, y)| (x - y).abs() < 1e-10)
    );
    assert!(f.site_projection(6, &ppm, 400.).is_err());
    assert!(f.site_projection(0, &[1., 2., 4.], 400.).is_err());
}

#[test]
fn projection_replays_cluster_partition_and_transition_widths() {
    use crate::spin::{Grid, refine_assignment_with_cancel};
    let ab = system(&[(0.9, 1), (1.1, 1)], &[(0, 1, 6.)]);
    let network = system(
        &[
            (0.994, 1),
            (1.006, 1),
            (1.15, 4),
            (1.31, 4),
            (1.46, 4),
            (1.59, 4),
        ],
        &[(0, 1, 8.), (1, 2, 6.), (2, 3, 7.), (3, 4, 6.), (4, 5, 7.)],
    );
    let ppm: Vec<_> = (0..=4096).map(|k| 0.8 + k as f64 / 4096.).collect();
    let grid = Grid::new(&ppm, 500.).unwrap();
    for (s, widths) in [(ab, vec![0.8, 1.9]), (network, vec![])] {
        let h = Hamiltonian::for_assignment(&s, 500.).unwrap();
        let mut y = vec![0.; ppm.len()];
        grid.render_voigt(&h.lines(&s, 500.).unwrap(), 1., &widths, 0.0, &mut y);
        let mut initial = s.clone();
        // A free-form starting guess never overrides a pinned shift when
        // constructing the fixed partition, even if this changes the clusters.
        initial.spins[0].ppm = 1.57;
        let f = refine_assignment_with_cancel(&s, &initial, &ppm, &y, 500., || false).unwrap();
        assert_eq!(f.clustered, widths.is_empty());
        assert_eq!(f.group_widths.is_some(), !widths.is_empty());
        let mut sum = vec![0.; ppm.len()];
        for i in 0..s.spins.len() {
            for (v, x) in sum
                .iter_mut()
                .zip(f.site_projection(i, &ppm, 500.).unwrap())
            {
                *v += x;
            }
        }
        assert!(
            sum.iter()
                .zip(&f.simulated)
                .all(|(x, y)| (x - y).abs() < 1e-10)
        );
    }
}

#[test]
fn site_projection_replays_pseudo_voigt_and_rejects_invalid_fraction() {
    use crate::spin::{Grid, refine_assignment_with_cancel};
    let s = system(&[(0.95, 1), (1.15, 1), (2.40, 3)], &[(0, 1, 6.5)]);
    let ppm: Vec<_> = (0..=8192).map(|k| 0.7 + k as f64 * 0.00025).collect();
    let grid = Grid::new(&ppm, 500.).unwrap();
    let h = Hamiltonian::new(&s, true).unwrap();
    let mut y = vec![0.; ppm.len()];
    grid.render_voigt(
        &h.lines(&s, 500.).unwrap(),
        1.,
        &[1.6, 1.6, 0.9],
        0.60,
        &mut y,
    );
    let mut f = refine_assignment_with_cancel(&s, &s, &ppm, &y, 500., || false).unwrap();
    assert!(
        (f.gaussian_fraction - 0.60).abs() < 0.08,
        "expected eta ~0.60, got {}",
        f.gaussian_fraction
    );
    assert!(f.group_widths.is_some());
    let mut sum = vec![0.; ppm.len()];
    for i in 0..s.spins.len() {
        for (v, x) in sum
            .iter_mut()
            .zip(f.site_projection(i, &ppm, 500.).unwrap())
        {
            *v += x;
        }
    }
    assert!(
        sum.iter()
            .zip(&f.simulated)
            .all(|(x, y)| (x - y).abs() < 1e-10)
    );
    for bad in [f64::NAN, -0.1, 1.2] {
        f.gaussian_fraction = bad;
        assert!(f.site_projection(0, &ppm, 500.).is_err());
    }
}
