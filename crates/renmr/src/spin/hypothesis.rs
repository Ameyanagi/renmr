//! Compare spin systems only after the ordinary whole-structure search.
//! The drawing and the acquired samples remain unchanged. Explicitly edited
//! systems and local fits never enter this search.
use super::{CLOSE_SCORE, Fit, Result, refine_assignment_with_ties};
use crate::structure::{Molecule, Prediction};

mod hydroxyl;
mod vinyl;

pub(super) const EXCESS_HALF_HZ: f64 = 8.;

pub(super) fn fit_molecule(
    molecule: &Molecule,
    mut prediction: Prediction,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<(Prediction, Fit)> {
    let ties = molecule.internal_symmetry(&prediction);
    let mut fit = refine_assignment_with_ties(
        &prediction.system,
        &prediction.system,
        &ties,
        ppm,
        measured,
        mhz,
        cancelled,
    )?;

    // A 1H multiplet placed on a sharp, much larger singlet can never
    // reproduce its integral. Use the other well-supported sites to check
    // the common scale. Give that basin a competing start, with only the
    // excess line set aside, then fit the original samples again.
    let bin = (ppm[1] - ppm[0]).abs() * mhz;
    let max = measured.iter().copied().fold(0., f64::max);
    if !fit.clustered
        && fit.scale > 0.
        && fit.site_error.is_some_and(|v| v > 0.2)
        && fit.support.iter().filter(|&&v| v > 0.8).count() >= 2
    {
        let mut strongest: Option<(usize, std::ops::Range<usize>)> = None;
        for (i, site) in fit.system.spins.iter().enumerate() {
            if site.nuclei() != 1 || !fit.system.couplings.iter().any(|j| j.a == i || j.b == i) {
                continue;
            }
            let Some(k) = fit.site_windows[i]
                .clone()
                .max_by(|&a, &b| measured[a].total_cmp(&measured[b]))
            else {
                continue;
            };
            if measured[k] < 0.15 * max
                || fit.residual[k] < 0.85 * measured[k]
                || (site.ppm - ppm[k]).abs() * mhz > 2. * fit.width_hz(i)
            {
                continue;
            }
            let radius = (EXCESS_HALF_HZ / bin).round() as usize;
            let span = k.saturating_sub(radius)..(k + radius + 1).min(ppm.len());
            let expected = fit
                .system
                .spins
                .iter()
                .filter(|s| (s.ppm - ppm[k]).abs() * mhz < 16.)
                .map(|s| s.nuclei())
                .sum::<usize>() as f64
                * fit.scale;
            let integral = measured[span.clone()].iter().sum::<f64>() * bin;
            if integral > 4. * expected
                && strongest
                    .as_ref()
                    .is_none_or(|&(peak, _)| measured[peak] < measured[k])
            {
                strongest = Some((k, span));
            }
        }
        if let Some((k, span)) = strongest {
            let mut trial = super::fit_trace(
                &prediction.system,
                &prediction.system,
                ppm,
                measured,
                mhz,
                super::FitModel::Assignment {
                    common_only: false,
                    ties: &ties,
                    excess_peak_ppm: Some(ppm[k]),
                },
                cancelled,
            )?;
            let energy = |f: &Fit| {
                let mut e = [0.; 2];
                for (k, &v) in f.residual.iter().enumerate() {
                    if !span.contains(&k) {
                        e[k % 2] += v * v;
                    }
                }
                e
            };
            let before = energy(&fit);
            let after = energy(&trial);
            fit.evaluations += trial.evaluations;
            if trial.score < fit.score + CLOSE_SCORE
                && matches!((trial.site_error,fit.site_error),(Some(a),Some(b)) if a < 0.75*b)
                && after[0] < before[0]
                && after[1] < before[1]
                && trial
                    .support
                    .iter()
                    .zip(&fit.support)
                    .all(|(&a, &b)| a >= 0.4 || b < 0.4)
            {
                trial.evaluations = fit.evaluations;
                fit = trial;
            }
        }
    }

    // Exchange can remove labile protons from the observed spectrum.
    // Start with missing isolated OH/NH/SH signals in measured, blank
    // windows. Then, if the assignment is still poor, test whether the
    // apparent exchangeable lines were borrowing intensity from other sites.
    let mut blank = Vec::new();
    let mut exchangeable = Vec::new();
    let lo = ppm[0].min(ppm[ppm.len() - 1]);
    let hi = ppm[0].max(ppm[ppm.len() - 1]);
    for (i, ids) in prediction.atom_ids.iter().enumerate() {
        if prediction
            .system
            .couplings
            .iter()
            .any(|j| j.a == i || j.b == i)
            || !molecule
                .atoms
                .iter()
                .any(|a| a.id == ids[0] && matches!(a.element.as_str(), "O" | "N" | "S"))
        {
            continue;
        }
        exchangeable.push(i);
        let width = fit.width_hz(i);
        let site = &fit.system.spins[i];
        if fit.support[i] >= 0.2 || (site.ppm - lo).min(hi - site.ppm) * mhz < 2. * width {
            continue;
        }
        let area = fit.site_windows[i]
            .clone()
            .filter(|&k| (ppm[k] - site.ppm).abs() * mhz <= 2. * width)
            .map(|k| measured[k].max(0.))
            .sum::<f64>()
            * bin;
        if area < 0.2 * fit.scale * site.nuclei() as f64 {
            blank.push(i);
        }
    }
    let mut retained = None;
    for (cold, absent) in [(false, &blank), (true, &exchangeable)] {
        if absent.is_empty()
            || absent.len() == prediction.atom_ids.len()
            || cold && (fit.score < 0.08 || fit.relative_error < 0.15)
        {
            continue;
        }
        let mut reduced = prediction.clone();
        let mut start = fit.system.clone();
        let mut supported = fit.support.clone();
        let mut parents = Vec::new();
        for &i in absent.iter().rev() {
            parents.push(reduced.atom_ids.remove(i)[0]);
            supported.remove(i);
            for sys in [&mut start, &mut reduced.system] {
                sys.spins.remove(i);
                for j in &mut sys.couplings {
                    j.a -= usize::from(j.a > i);
                    j.b -= usize::from(j.b > i);
                }
            }
        }
        let mut trial = refine_assignment_with_ties(
            &reduced.system,
            if cold { &reduced.system } else { &start },
            &molecule.internal_symmetry(&reduced),
            ppm,
            measured,
            mhz,
            cancelled,
        )?;
        fit.evaluations += trial.evaluations;
        // Stronger evidence for dropping a whole class than for an empty
        // line. Every retained, previously supported site must still be seen.
        let score_margin = if cold { CLOSE_SCORE } else { 0. };
        let residual_margin = if cold { 0.01 } else { 0. };
        if trial.score + score_margin < fit.score
            && trial.relative_error + residual_margin < fit.relative_error
            && trial
                .support
                .iter()
                .zip(&supported)
                .all(|(&a, &b)| a >= 0.4 || b < 0.4)
            && retained
                .as_ref()
                .is_none_or(|(_, other): &(Prediction, Fit)| {
                    trial.score < other.score && trial.relative_error < other.relative_error
                })
        {
            parents.reverse();
            reduced.warnings.push(format!(
                "Omitted exchangeable protons on parent atom(s) {parents:?} from this fit. The reduced model fits better. Check exchange, overlap and the candidate structure."
            ));
            trial.warnings.push(
                "The fitted spin system omits exchangeable protons. The drawing is unchanged."
                    .into(),
            );
            retained = Some((reduced, trial));
        }
    }
    if let Some((reduced, mut trial)) = retained {
        trial.evaluations = fit.evaluations;
        prediction = reduced;
        fit = trial;
    }

    // A weak para splitting is easy to confuse with broadening. Starting with
    // every possible edge also changes which multiplets seed the initial fit.
    // Give this larger model a single trial from the fitted assignments.
    let extra = molecule.aromatic_para_couplings(&prediction);
    if !extra.is_empty() && fit.score > CLOSE_SCORE && !fit.clustered {
        let mut extended = prediction.clone();
        let mut start = fit.system.clone();
        start.couplings.extend_from_slice(&extra);
        extended.system.couplings.extend_from_slice(&extra);
        let attempt = refine_assignment_with_ties(
            &extended.system,
            &start,
            &molecule.internal_symmetry(&extended),
            ppm,
            measured,
            mhz,
            cancelled,
        );
        // A proposed edge can join two otherwise affordable components.
        // If it exceeds the simulation budget, retain the ordinary fit.
        if let Err(e) = &attempt
            && (cancelled() || e == "Fit cancelled")
        {
            return Err(e.clone());
        }
        if let Ok(mut trial) = attempt {
            fit.evaluations += trial.evaluations;
            if !trial.poor_match
                && trial.score + CLOSE_SCORE < fit.score
                && trial.relative_error < fit.relative_error
                && matches!((trial.site_error, fit.site_error), (Some(a), Some(b)) if a < b)
                && trial
                    .support
                    .iter()
                    .zip(&fit.support)
                    .all(|(&a, &b)| a >= 0.4 || b < 0.4)
                && extra
                    .iter()
                    .all(|j| trial.support[j.a] >= 0.7 && trial.support[j.b] >= 0.7)
            {
                extended.warnings.push(format!(
                "Retained {} trial aromatic para ⁵J coupling(s). Check the small splittings against linewidth and overlap.",
                extra.len()
            ));
                trial.evaluations = fit.evaluations;
                prediction = extended;
                fit = trial;
            }
        }
    }
    if let Some((split, trial)) = vinyl::try_split(
        molecule,
        &prediction,
        &mut fit,
        ppm,
        measured,
        mhz,
        cancelled,
    )? {
        prediction = split;
        fit = trial;
    }
    if let Some((extended, trial)) = hydroxyl::try_pair(
        molecule,
        &prediction,
        &mut fit,
        ppm,
        measured,
        mhz,
        cancelled,
    )? {
        prediction = extended;
        fit = trial;
    }
    // Equal-prior, uncoupled singlets can be exchanged without changing
    // any predicted sample or prior cost, even for a single optimum.
    let mut ambiguous = Vec::new();
    for (i, site) in prediction.system.spins.iter().enumerate() {
        if prediction
            .system
            .couplings
            .iter()
            .any(|j| j.a == i || j.b == i)
        {
            continue;
        }
        if prediction
            .system
            .spins
            .iter()
            .enumerate()
            .any(|(k, other)| {
                i != k
                    && site.ppm == other.ppm
                    && site.sigma_ppm == other.sigma_ppm
                    && site.nuclei() == other.nuclei()
                    && (fit.system.spins[i].ppm - fit.system.spins[k].ppm).abs() * mhz
                        > fit.system.linewidth_hz
                    && !prediction
                        .system
                        .couplings
                        .iter()
                        .any(|j| j.a == k || j.b == k)
            })
        {
            ambiguous.push(i + 1);
        }
    }
    if !ambiguous.is_empty() {
        fit.warnings.push(format!(
            "Singlet sites {ambiguous:?} include interchangeable assignments with equal shift priors and integrals. Check the labels with independent evidence."
        ));
    }
    Ok((prediction, fit))
}
