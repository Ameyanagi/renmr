//! Data-driven starts. Every retained start is evaluated on the complete
//! projected Hamiltonian and the original sampled trace.
use super::{Key, Model, Parameter, Trace};
use crate::{
    Result,
    spin::{
        System,
        heteronuclear::{PassiveGroup, lines},
    },
};

pub(super) fn propose(trace: &Trace, initial: &Model, vars: &[Parameter]) -> Result<Vec<Model>> {
    let mut start = initial.clone();
    let width = vars.iter().find(|p| matches!(p.key, Key::Width)).unwrap();
    width.set(&mut start, trace.mhz, trace.width);
    let w = start.active.linewidth_hz.max(trace.grid.hz);
    let mut beam = vec![(0., start.clone())];
    for (site, s) in initial.active.spins.iter().enumerate() {
        let center = s.ppm * trace.mhz;
        // Prefer peaks near this site's starting region if sites are well
        // separated. No site ownership is assumed in the final trial.
        let mut peaks: Vec<_> = trace
            .peaks
            .iter()
            .copied()
            .filter(|(f, _)| {
                initial.active.spins.iter().all(|t| {
                    (center - t.ppm * trace.mhz).abs() < 10. * w
                        || (f - center).abs() <= (f - t.ppm * trace.mhz).abs()
                })
            })
            .collect();
        if peaks.is_empty() {
            peaks = trace.peaks.clone();
        }
        let shift = vars
            .iter()
            .find(|p| matches!(p.key,Key::Shift(i) if i==site));
        let mut centers = vec![center];
        if let Some(p) = shift {
            centers.push(
                peaks.iter().map(|(f, h)| f * h).sum::<f64>()
                    / peaks.iter().map(|(_, h)| h).sum::<f64>(),
            );
            for (i, &(x, _)) in peaks.iter().take(8).enumerate() {
                centers.push(x);
                for &(y, _) in peaks.iter().take(i) {
                    centers.push(x.midpoint(y));
                }
            }
            for x in &mut centers {
                *x = x.clamp(p.low, p.high);
            }
            centers.sort_by(f64::total_cmp);
            centers.dedup_by(|x, y| (*x - *y).abs() < 0.1 * w);
        }
        // A repeated spacing is more useful than the largest single gap.
        // Use the strongest peak pairs and merge near coincidences.
        let mut gaps: Vec<(f64, f64)> = vec![];
        for (i, &(a, h)) in peaks.iter().take(12).enumerate() {
            for &(b, k) in peaks.iter().take(i) {
                let d = (a - b).abs();
                if let Some((_, v)) = gaps.iter_mut().find(|(x, _)| (*x - d).abs() < 0.5 * w) {
                    *v += h * k;
                } else {
                    gaps.push((d, h * k));
                }
            }
        }
        gaps.sort_by(|a, b| b.1.total_cmp(&a.1));
        let mut options = vec![Vec::new()];
        for &p in vars {
            let Key::Passive(g, j) = p.key else { continue };
            if start.passive[g].couplings[j].0 != site {
                continue;
            }
            let mut values = vec![p.get(&start, trace.mhz)];
            for &(d, _) in &gaps {
                if (p.low..=p.high).contains(&d) && values.iter().all(|v| (v - d).abs() > 0.2 * w) {
                    values.push(d);
                }
                if values.len() == 12 {
                    break;
                }
            }
            let mut expanded = vec![];
            for prev in options {
                for &j in &values {
                    let mut next = prev.clone();
                    next.push((p, j));
                    expanded.push(next);
                }
            }
            options = expanded;
        }
        // Match this isolated site's binomial projections to observed peaks
        // with a smooth kernel. Normalize by template energy to avoid favoring
        // candidates that stack several lines on one strong peak.
        let mut single = System {
            spins: vec![s.clone()],
            couplings: vec![],
            linewidth_hz: w,
        };
        single.spins[0].ppm = 0.;
        let mut proposals = vec![];
        let kernel = |x: f64| (-0.5 * (x / w).powi(2)).exp();
        for parameters in options {
            let groups: Vec<_> = parameters
                .iter()
                .filter_map(|(p, d)| match p.key {
                    Key::Passive(g, _) => Some(PassiveGroup {
                        count: start.passive[g].count,
                        couplings: vec![(0, *d)],
                    }),
                    _ => None,
                })
                .collect();
            let shape = lines(&single, &groups, trace.mhz)?;
            let norm = shape
                .iter()
                .map(|l| {
                    l.intensity
                        * shape
                            .iter()
                            .map(|q| q.intensity * kernel((l.ppm - q.ppm) * trace.mhz))
                            .sum::<f64>()
                })
                .sum::<f64>()
                .sqrt();
            for &c in &centers {
                let response = shape
                    .iter()
                    .map(|l| {
                        l.intensity
                            * peaks
                                .iter()
                                .map(|(f, h)| h * kernel(f - c - l.ppm * trace.mhz))
                                .sum::<f64>()
                    })
                    .sum::<f64>()
                    / norm;
                let mut v = parameters.clone();
                if let Some(&p) = shift {
                    v.push((p, c));
                }
                proposals.push((response, v));
            }
        }
        proposals.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut expanded = vec![];
        for (cost, model) in beam {
            for (value, v) in proposals.iter().take(12) {
                let mut candidate = model.clone();
                for &(p, x) in v {
                    p.set(&mut candidate, trace.mhz, x);
                }
                expanded.push((cost + value, candidate));
            }
        }
        expanded.sort_by(|a, b| b.0.total_cmp(&a.0));
        expanded.truncate(16);
        beam = expanded;
    }
    let mut starts: Vec<_> = beam.into_iter().map(|(_, s)| s).collect();
    starts.push(initial.clone());
    starts.push(start.clone());
    // A single shared spin gives two AB quartets. For a sorted quartet
    // the outer two gaps are |J_AB| and R = sqrt(Δν²+J_AB²) is the gap
    // from line 1 to 3. Enumerate all partitions of the eight strongest
    // maxima, since the two quartets can interleave.
    if start.shared_abx()
        && vars.iter().any(|p| matches!(p.key, Key::Passive(..)))
        && trace.peaks.len() >= 8
    {
        let mut f: Vec<_> = trace.peaks[..8].iter().map(|&(x, _)| x).collect();
        f.sort_by(f64::total_cmp);
        for mask in 0_u8..128 {
            if mask.count_ones() != 4 {
                continue;
            }
            let mut ab = [[0.; 2]; 2];
            let mut j = 0.;
            for (part, pair) in ab.iter_mut().enumerate() {
                let q: Vec<_> = f
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| usize::from((mask >> i) & 1) == part)
                    .map(|(_, x)| *x)
                    .collect();
                let coupling = 0.5 * (q[1] - q[0] + q[3] - q[2]);
                let r = 0.5 * (q[2] - q[0] + q[3] - q[1]);
                let center = q.iter().sum::<f64>() / 4.;
                let half = 0.5 * (r * r - coupling * coupling).max(0.).sqrt();
                *pair = [center - half, center + half];
                j += 0.5 * coupling;
            }
            for a in 0..2 {
                for b in 0..2 {
                    let mut m = start.clone();
                    for &p in vars {
                        let x = match p.key {
                            Key::Shift(i) => ab[0][a ^ i].midpoint(ab[1][b ^ i]),
                            Key::J(i) => j.copysign(start.active.couplings[i].hz),
                            Key::Passive(g, k) => {
                                let site = start.passive[g].couplings[k].0;
                                (ab[0][a ^ site] - ab[1][b ^ site]).abs()
                            }
                            Key::Width => continue,
                        };
                        p.set(&mut m, trace.mhz, x);
                    }
                    starts.push(m);
                }
            }
        }
    }
    Ok(starts)
}
