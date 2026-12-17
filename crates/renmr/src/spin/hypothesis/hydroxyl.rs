//! A slowly exchanging OH can split a neighboring CH₂. Place that pair
//! only when the drawing and two independently resolved patterns agree.
use super::{CLOSE_SCORE, Fit, Molecule, Prediction, Result, refine_assignment_with_ties};
use crate::spin::{Coupling, LOCAL_WINDOW_HZ, provisional, regions};

struct Pattern {
    center: f64,
    j: f64,
    per_h: f64,
    span: std::ops::RangeInclusive<usize>,
}

pub(super) fn try_pair(
    molecule: &Molecule,
    prior: &Prediction,
    uncoupled: &mut Fit,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<Option<(Prediction, Fit)>> {
    let step = (ppm[ppm.len() - 1] - ppm[0]) / (ppm.len() - 1) as f64;
    let bin = step.abs() * mhz;
    if uncoupled.clustered || uncoupled.scale <= 0. || bin > 0.5 || !molecule.attachments.is_empty()
    {
        return Ok(None);
    }
    let sys = &prior.system;
    let mut pairs = molecule.bonds.iter().filter_map(|bond| {
        let (left, right) = (&molecule.atoms[bond.a], &molecule.atoms[bond.b]);
        let (c, o) = match (left.element.as_str(), right.element.as_str()) {
            ("C", "O") => (left, right),
            ("O", "C") => (right, left),
            _ => return None,
        };
        if bond.order != 1 || c.charge != 0 || o.charge != 0 {
            return None;
        }
        let a = prior.spin_for_atom(c.id)?;
        let b = prior.spin_for_atom(o.id)?;
        (sys.spins[a].count == 2
            && sys.spins[a].copies == 1
            && sys.spins[b].nuclei() == 1
            && !sys
                .couplings
                .iter()
                .any(|j| [j.a, j.b].iter().any(|&i| i == a || i == b)))
        .then_some((a, b))
    });
    let Some((a, b)) = pairs.next() else {
        return Ok(None);
    };
    if pairs.next().is_some() {
        return Ok(None);
    }
    let mut doublets = Vec::new();
    let mut triplets = Vec::new();
    let radius = (LOCAL_WINDOW_HZ / bin).floor() as usize;
    for r in regions::discover(ppm, measured, mhz) {
        let (i, n, list) = match r.peaks.len() {
            2 => (a, 1, &mut doublets),
            3 => (b, 2, &mut triplets),
            _ => continue,
        };
        let center = r.peaks[0].0.midpoint(r.peaks[n].0);
        let j = (r.peaks[0].0 - r.peaks[n].0).abs() * mhz / n as f64;
        let site = &sys.spins[i];
        let index = ((center - ppm[0]) / step).round() as usize;
        if (center - site.ppm).abs() > 3.5 * site.sigma_ppm
            || index < radius
            || index + radius >= ppm.len()
            || j < 2. * r.width
            || j > 12.
        {
            continue;
        }
        let mut lines: Vec<_> = r
            .peaks
            .iter()
            .map(|(p, h)| ((p - center) * mhz, *h))
            .collect();
        lines.sort_by(|x, y| x.0.total_cmp(&y.0));
        if !provisional::matches(&lines, provisional::pascal(n, j), bin) {
            continue;
        }
        // Use integrated area, since exchange can broaden one partner.
        let span = index - radius..=index + radius;
        let per_h = measured[span.clone()].iter().sum::<f64>() * bin / site.count as f64;
        if (0.5..=2.).contains(&(per_h / uncoupled.scale)) {
            list.push(Pattern {
                center,
                j,
                per_h,
                span,
            });
        }
    }
    let mut candidate = None;
    for d in &doublets {
        for t in &triplets {
            if (d.center - t.center).abs() * mhz <= 2. * LOCAL_WINDOW_HZ
                || (d.j - t.j).abs() > bin.clamp(0.2, 0.4)
                || d.per_h.min(t.per_h) < 0.7 * d.per_h.max(t.per_h)
            {
                continue;
            }
            if candidate.is_some() {
                return Ok(None);
            }
            candidate = Some((d, t));
        }
    }
    let Some((d, t)) = candidate else {
        return Ok(None);
    };
    let mut extended = prior.clone();
    let hz = d.j.midpoint(t.j);
    extended.system.couplings.push(Coupling {
        a,
        b,
        hz,
        sigma_hz: 0.6,
    });
    let mut trial = refine_assignment_with_ties(
        &extended.system,
        super::Hypothesis(&extended.system),
        &molecule.internal_symmetry(&extended),
        ppm,
        measured,
        mhz,
        cancelled,
    )?;
    uncoupled.evaluations += trial.evaluations;
    if trial.score + CLOSE_SCORE >= uncoupled.score
        || trial.relative_error >= uncoupled.relative_error
        || (trial.system.couplings[sys.couplings.len()].hz - hz).abs() > 0.6
        || trial
            .support
            .iter()
            .zip(&uncoupled.support)
            .any(|(&x, &y)| x < 0.4 && y >= 0.4)
    {
        return Ok(None);
    }
    // Separate singlets can explain one partner very well by stacking
    // several sites on its lines. Give both partners equal weight and
    // require a good absolute fit in each window.
    let (mut before, mut after) = (0., 0.);
    for (i, line) in [(a, d), (b, t)] {
        let energy = |v: &[f64]| v[line.span.clone()].iter().map(|x| x * x).sum::<f64>();
        let power = energy(measured);
        let cost = energy(&trial.residual) / power;
        if trial.support[i] < 0.7
            || (trial.system.spins[i].ppm - line.center).abs() * mhz > 1.
            || cost > 0.35_f64.powi(2)
        {
            return Ok(None);
        }
        before += energy(&uncoupled.residual) / power;
        after += cost;
    }
    if after >= 0.75 * before {
        return Ok(None);
    }
    trial.evaluations = uncoupled.evaluations;
    trial.warnings.push(format!(
        "A doublet and triplet support a possible CH₂–OH coupling between sites {} and {}. Check exchange and the sample conditions. The positive sign is assumed.",
        a+1,b+1
    ));
    Ok(Some((extended, trial)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{spin, structure};

    #[test]
    fn isolated_alcohol_needs_both_resolved_partners() {
        let molecule = structure::parse("OCC#N").unwrap();
        let prior = molecule.predict("1H").unwrap();
        let mut model = prior.system.clone();
        let a = prior.spin_for_atom(2).unwrap();
        let b = prior.spin_for_atom(1).unwrap();
        assert!(model.couplings.is_empty());
        model.spins[a].ppm = 3.9;
        model.spins[b].ppm = 5.4;
        model.linewidth_hz = 1.2;
        model.couplings.push(Coupling {
            a,
            b,
            hz: 5.8,
            sigma_hz: 0.6,
        });
        let ppm: Vec<_> = (0..8192).map(|k| 6. - k as f64 / 2000.).collect();
        let measured = spin::simulate(&model, &ppm, 400.).unwrap();
        let solve = |y: &[f64]| {
            super::super::fit_molecule(&molecule, prior.clone(), &ppm, y, 400., &|| false)
                .unwrap()
                .1
        };
        let matched = solve(&measured);
        assert_eq!(matched.system.couplings.len(), 1, "{:?}", matched.warnings);
        assert!((matched.system.couplings[0].hz - 5.8).abs() < 0.1);
        assert!(matched.relative_error < 0.05);
        let mut missing = measured.clone();
        for (v, &p) in missing.iter_mut().zip(&ppm) {
            if p > 5. {
                *v = 0.;
            }
        }
        assert!(solve(&missing).system.couplings.is_empty());
        // A second matching triplet makes the OH assignment ambiguous.
        model.spins[b].ppm = 4.7;
        let other = spin::simulate(&model, &ppm, 400.).unwrap();
        let mut ambiguous = measured;
        for ((v, &q), &p) in ambiguous.iter_mut().zip(&other).zip(&ppm) {
            if (p - 4.7).abs() < 0.15 {
                *v += q;
            }
        }
        assert!(solve(&ambiguous).system.couplings.is_empty());
    }
}
