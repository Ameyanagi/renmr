//! Resolved terminal R–CH=CH₂. The two CH₂ protons can have different
//! couplings to the CH. Require a unique match on all three envelopes
//! before testing the extra shifts and edges on the complete spectrum.
use super::{Fit, Molecule, Prediction, Result, refine_assignment_with_ties};
use crate::spin::{Grid, Spin, System, regions};

struct Pattern {
    x: f64,
    partner: [f64; 2],
    j: [f64; 2],
    area: f64,
}

fn read_pattern(
    ppm: &[f64],
    y: &[f64],
    mhz: f64,
    x: &Spin,
    pair: &Spin,
    scale: f64,
) -> Result<Option<Pattern>> {
    let grid = Grid::new(ppm, mhz)?;
    if grid.hz > 0.6 {
        return Ok(None);
    }
    let mut found = None;
    for r in regions::discover(ppm, y, mhz) {
        // Weak satellites can repeat all four spacings of the parent.
        if (r.center - x.ppm).abs() > 3. * x.sigma_ppm || r.area < 0.2 * scale {
            continue;
        }
        let top = r.peaks.iter().map(|p| p.1).fold(0., f64::max);
        let strong: Vec<_> = r.peaks.iter().filter(|p| p.1 > 0.2 * top).collect();
        let [a, b, c, d] = strong.as_slice() else {
            continue;
        };
        if strong.iter().any(|p| p.1 < 0.6 * top) {
            continue;
        }
        let left = (a.0 - b.0).abs() * mhz;
        let right = (c.0 - d.0).abs() * mhz;
        let small = left.midpoint(right);
        let large = small + (b.0 - c.0).abs() * mhz;
        // Broad discovery intervals. The observed spacings seed both
        // sides of each coupling.
        if (left - right).abs() > 0.8
            || !(7.0..=13.).contains(&small)
            || !(14.0..=21.).contains(&large)
        {
            continue;
        }
        if found.is_some() {
            return Ok(None);
        }
        found = Some((a.0.midpoint(d.0), [small, large], top));
    }
    let Some((center, j, height)) = found else {
        return Ok(None);
    };
    let moments = |p: f64, radius: f64| {
        let idx = grid.index(p);
        let half = radius / grid.hz;
        let lo = (idx - half).ceil() as usize;
        let hi = ((idx + half).floor() as usize).min(y.len() - 1);
        let mut mass = 0.;
        let mut moment = 0.;
        for i in lo..=hi {
            let weight = y[i].max(0.);
            moment += weight * (ppm[i] - p);
            mass += weight;
        }
        (mass, p + moment / mass.max(f64::MIN_POSITIVE))
    };
    let (area, _) = moments(center, 20.);
    let mut partner = [0.; 2];
    for (out, &split) in partner.iter_mut().zip(&j) {
        let mut candidate: Option<f64> = None;
        // Integrate both lobes, including small extra geminal splittings.
        // Their centers must reproduce the independent CH measurement.
        for (k, w) in y.windows(3).enumerate() {
            if w[1] <= w[0] || w[1] < w[2] || w[1] < 0.6 * height {
                continue;
            }
            let p = ppm[k + 1];
            if (p - pair.ppm).abs() > 3. * pair.sigma_ppm || (p - center).abs() * mhz < 35. {
                continue;
            }
            let (a, lo) = moments(p, 3.5);
            let (b, hi) = moments(lo + split / mhz, 3.5);
            if a.min(b) < 0.6 * a.max(b)
                || !(0.6..=1.45).contains(&((a + b) / area))
                || ((hi - lo) * mhz - split).abs() > 0.8
            {
                continue;
            }
            let pos = lo.midpoint(hi);
            if candidate.is_some_and(|q| (pos - q).abs() * mhz > 2.) {
                return Ok(None);
            }
            candidate = Some(pos);
        }
        let Some(pos) = candidate else {
            return Ok(None);
        };
        *out = pos;
    }
    if (partner[0] - partner[1]).abs() * mhz < 30. {
        return Ok(None);
    }
    Ok(Some(Pattern {
        x: center,
        partner,
        j,
        area: area * grid.hz,
    }))
}

fn split_pair(
    prediction: &mut Prediction,
    start: &mut System,
    i: usize,
    positions: [f64; 2],
) -> Result<usize> {
    let next = start.spins.len();
    prediction.split_proton_pair(i, start)?;
    start.spins[i].ppm = positions[0];
    start.spins[next].ppm = positions[1];
    // The generic split appends a saturated methylene geminal prior.
    // Use a small, sign-flexible prior for the double bond.
    for s in [&mut prediction.system, start] {
        let gem = s.couplings.last_mut().unwrap();
        gem.hz = 1.;
        gem.sigma_hz = 1.5;
    }
    Ok(next)
}

pub(super) fn try_split(
    molecule: &Molecule,
    prior: &Prediction,
    pooled: &mut Fit,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<Option<(Prediction, Fit)>> {
    if pooled.clustered
        || pooled.relative_error < 0.02
        || pooled.scale <= 0.
        || !molecule.attachments.is_empty()
    {
        return Ok(None);
    }
    let sys = &prior.system;
    let mut motifs = sys.couplings.iter().enumerate().filter_map(|(edge, c)| {
        let (a, x) = if sys.spins[c.a].count == 2 {
            (c.a, c.b)
        } else {
            (c.b, c.a)
        };
        if sys.spins[a].count != 2
            || sys.spins[a].copies != 1
            || sys.spins[x].nuclei() != 1
            || sys
                .couplings
                .iter()
                .enumerate()
                .any(|(i, t)| i != edge && [t.a, t.b].iter().any(|&v| v == a || v == x))
        {
            return None;
        }
        let terminal = prior.atom_ids[a][0];
        let ch = prior.atom_ids[x][0];
        molecule
            .bonds
            .iter()
            .any(|bond| {
                let left = &molecule.atoms[bond.a];
                let right = &molecule.atoms[bond.b];
                bond.order == 2
                    && left.element == "C"
                    && right.element == "C"
                    && ((left.id == terminal && right.id == ch)
                        || (right.id == terminal && left.id == ch))
            })
            .then_some((edge, a, x))
    });
    let Some((edge, a, x)) = motifs.next() else {
        return Ok(None);
    };
    if motifs.next().is_some() {
        return Ok(None);
    }
    let Some(pattern) = read_pattern(
        ppm,
        measured,
        mhz,
        &sys.spins[x],
        &sys.spins[a],
        pooled.scale,
    )?
    else {
        return Ok(None);
    };
    let mut prediction = prior.clone();
    let mut start = pooled.system.clone();
    let second = start.couplings.len();
    let b = split_pair(&mut prediction, &mut start, a, pattern.partner)?;
    start.spins[x].ppm = pattern.x;
    start.couplings[edge].hz = pattern.j[0];
    start.couplings[second].hz = pattern.j[1];
    // In a conjugated CH₂=CH–C(R)=CH₂, the second methylene can borrow
    // one partner of the first one. Only free it if two distinct, otherwise
    // unclaimed 1H envelopes remain. Both must survive the common-scale fit.
    let bin = (ppm[1] - ppm[0]).abs() * mhz;
    let mut check = vec![a, b, x];
    let neighbors = |id, order| {
        molecule.bonds.iter().filter_map(move |bond| {
            let left = &molecule.atoms[bond.a];
            let right = &molecule.atoms[bond.b];
            if bond.order != order || left.element != "C" || right.element != "C" {
                return None;
            }
            if left.id == id {
                Some(right.id)
            } else if right.id == id {
                Some(left.id)
            } else {
                None
            }
        })
    };
    let other = neighbors(prior.atom_ids[x][0], 1)
        .flat_map(|carbon| neighbors(carbon, 2))
        .find_map(|id| prior.spin_for_atom(id));
    if let Some(i) = other
        && sys.spins[i].count == 2
        && sys.spins[i].copies == 1
        && !sys.couplings.iter().any(|c| c.a == i || c.b == i)
    {
        let mut peaks: Vec<(f64, f64)> = Vec::new();
        let half = (3.5 / bin).floor() as usize;
        for (k, w) in measured.windows(3).enumerate() {
            if w[1] <= w[0] || w[1] < w[2] || w[1] < pattern.area * 0.075 {
                continue;
            }
            let p = ppm[k + 1];
            if (p - sys.spins[i].ppm).abs() > 3. * sys.spins[i].sigma_ppm
                || start
                    .spins
                    .iter()
                    .enumerate()
                    .any(|(n, s)| n != i && (p - s.ppm).abs() * mhz < 18.)
            {
                continue;
            }
            let range = (k + 1).saturating_sub(half)..(k + half + 2).min(measured.len());
            let area = measured[range].iter().map(|v| v.max(0.)).sum::<f64>() * bin;
            if !(0.6..=1.5).contains(&(area / pattern.area)) {
                continue;
            }
            if let Some(prev) = peaks.last_mut()
                && (prev.0 - p).abs() * mhz < 3.5
            {
                if w[1] > prev.1 {
                    *prev = (p, w[1]);
                }
            } else {
                peaks.push((p, w[1]));
            }
        }
        if let &[(p, _), (q, _)] = peaks.as_slice()
            && (p - q).abs() * mhz > 7.
        {
            let next = split_pair(&mut prediction, &mut start, i, [p, q])?;
            check.extend([i, next]);
        }
    }
    let mut trial = refine_assignment_with_ties(
        &prediction.system,
        super::Hypothesis(&start),
        &molecule.internal_symmetry(&prediction),
        ppm,
        measured,
        mhz,
        cancelled,
    )?;
    pooled.evaluations += trial.evaluations;
    trial.evaluations = pooled.evaluations;
    if [edge, second]
        .into_iter()
        .zip(pattern.j)
        .any(|(k, hz)| (trial.system.couplings[k].hz - hz).abs() > 1.)
        || trial
            .support
            .iter()
            .zip(&pooled.support)
            .any(|(&new, &old)| new < 0.4 && old >= 0.4)
    {
        return Ok(None);
    }
    for i in check {
        let p = start.spins[i].ppm;
        if trial.support[i] < 0.65 || (trial.system.spins[i].ppm - p).abs() * mhz > 2. {
            return Ok(None);
        }
        let mut before = 0.;
        let mut after = 0.;
        let mut power = 0.;
        let radius = if i == x { 20. } else { 13. };
        for (k, &v) in ppm.iter().enumerate() {
            if (v - p).abs() * mhz <= radius {
                before += pooled.residual[k].powi(2);
                after += trial.residual[k].powi(2);
                power += measured[k].powi(2);
            }
        }
        // The three shared-J envelopes must each improve. The other end
        // of a diene may already be covered by a misplaced pooled site.
        // Require a close fit there even if both models explain the peaks.
        if [a, b, x].contains(&i) {
            if after > 0.16 * power || after > 0.6 * before {
                return Ok(None);
            }
        } else if after > 0.25_f64.powi(2) * power {
            return Ok(None);
        }
    }
    if trial.score >= pooled.score || trial.relative_error >= pooled.relative_error {
        let Some(k) = crate::spin::isolated::dominant_line(measured, bin, pooled, &trial) else {
            return Ok(None);
        };
        trial.warnings.push(format!(
            "The split model fits the measured multiplets better after separately testing an isolated line at {:.4} ppm. That line is unassigned and remains in the full residual ({:.1}% pooled, {:.1}% split). Check the candidate and sample.",
            ppm[k], 100.*pooled.relative_error, 100.*trial.relative_error
        ));
    }
    trial.warnings.push(format!(
        "Separate terminal CH₂ shifts on C{} share two measured splittings with C{}. The fit does not assign stereochemistry or establish J signs.",
        prediction.atom_ids[a][0], prediction.atom_ids[x][0]
    ));
    Ok(Some((prediction, trial)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{spin, structure};

    #[test]
    fn require_both_shared_splittings_and_a_unique_ch_in_either_axis_direction() {
        let mol = structure::parse("C=CC(=C)C").unwrap();
        let mut prior = mol.predict("1H").unwrap();
        let [a, x, other, me] = [0, 1, 3, 4].map(|i| prior.spin_for_atom(mol.atoms[i].id).unwrap());
        let ch = prior.system.spins[x].clone();
        let pair = prior.system.spins[a].clone();
        let mut observed = prior.system.clone();
        split_pair(&mut prior, &mut observed, a, [5.08, 5.31]).unwrap();
        split_pair(&mut prior, &mut observed, other, [4.92, 4.95]).unwrap();
        observed.spins[x].ppm = 6.22;
        observed.spins[me].ppm = 1.77;
        observed.couplings[0].hz = 9.8;
        observed.couplings[1].hz = 17.4;
        observed.linewidth_hz = 1.4;
        let mhz = 500.;
        let mut ppm: Vec<_> = (0..12_500).map(|k| 1. + k as f64 * 0.0005).collect();
        for _ in 0..2 {
            let y = spin::simulate(&observed, &ppm, mhz).unwrap();
            let read = |signal: &[f64]| read_pattern(&ppm, signal, mhz, &ch, &pair, 1.).unwrap();
            let hit = read(&y).unwrap();
            assert!((hit.x - 6.22).abs() * mhz < 0.5);
            for (i, (p, j)) in [(5.08, 9.8), (5.31, 17.4)].into_iter().enumerate() {
                assert!((hit.partner[i] - p).abs() * mhz < 0.5);
                assert!((hit.j[i] - j).abs() < 0.5);
                let mut missing = y.clone();
                for (value, &v) in missing.iter_mut().zip(&ppm) {
                    if (v - p).abs() * mhz < 14. {
                        *value = 0.;
                    }
                }
                assert!(read(&missing).is_none());
            }
            let mut duplicate = y.clone();
            for (k, v) in ppm.iter().enumerate() {
                if (v - 6.22).abs() * mhz < 22. {
                    duplicate[k + 600] = y[k];
                }
            }
            assert!(read(&duplicate).is_none());
            ppm.reverse();
        }
    }
}
