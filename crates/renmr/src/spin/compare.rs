//! Compare supplied structures without changing the spectrum's calibration.
use super::{Fit, hypothesis};
use crate::{Dataset, Result, case, structure};

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct CandidateFit {
    /// Original position in the caller's list, before sorting.
    pub index: usize,
    /// Starting parameters and stable atom IDs in fitted spin order.
    pub prediction: structure::Prediction,
    pub fit: Fit,
    /// Source structure, peak evidence and warnings, evaluated before fitting.
    pub check: case::Candidate,
    /// A conflict with either the observations or the whole-trace fit.
    pub poor_match: bool,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Comparison {
    /// All candidates, lowest penalized fit score first. Ties preserve input order.
    pub candidates: Vec<CandidateFit>,
    /// The leader has conflicts, insufficient resolution or a close alternative.
    pub ambiguous: bool,
    pub warnings: Vec<String>,
}

/// Rank a short list of supplied structures on one processed proton trace.
/// The 1D CASE check uses the same observations, so its score is reported
/// separately and never added as if it were independent evidence. Even a
/// clear lead is not a probability of identity.
pub fn compare(structures: &[&str], data: &Dataset) -> Result<Comparison> {
    compare_with_cancel(structures, data, || false)
}

/// Interruptible comparison. Cancellation discards the incomplete ranking.
pub fn compare_with_cancel(
    structures: &[&str],
    data: &Dataset,
    cancelled: impl Fn() -> bool,
) -> Result<Comparison> {
    if structures.is_empty() {
        return Err("Supply at least one candidate structure".into());
    }
    let axis = match data.axes.as_slice() {
        [axis]
            if data.processed
                && axis.nucleus.trim_start_matches('^') == "1H"
                && axis.points == data.data.len() =>
        {
            axis
        }
        _ => return Err("Comparison requires one processed 1D proton trace".into()),
    };
    let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let measured: Vec<_> = data.data.iter().map(|z| z.re).collect();
    let mut candidates = Vec::with_capacity(structures.len());
    for (index, &text) in structures.iter().enumerate() {
        if cancelled() {
            return Err("Comparison cancelled".into());
        }
        let molecule =
            structure::parse_unlaid(text).map_err(|e| format!("Candidate {}: {e}", index + 1))?;
        let prediction = molecule
            .predict("1H")
            .map_err(|e| format!("Candidate {}: {e}", index + 1))?;
        let check = case::check(text, &[data])?;
        let (prediction, mut fit) = hypothesis::fit_molecule(
            &molecule,
            prediction,
            &ppm,
            &measured,
            axis.frequency_mhz,
            &cancelled,
        )?;
        fit.warnings.extend(fit.reference_warning(data));
        let poor_match = fit.poor_match || check.poor_match;
        candidates.push(CandidateFit {
            index,
            prediction,
            fit,
            check,
            poor_match,
        });
    }
    candidates.sort_by(|a, b| a.fit.score.total_cmp(&b.fit.score));
    let leader = &candidates[0];
    let mut warnings = Vec::new();
    warnings.extend(leader.fit.reference_warning(data));
    if candidates.iter().any(|c| c.fit.clustered) {
        warnings.push("At least one candidate required approximate coupling between clusters. Inspect the affected sites before comparing rankings.".into());
    }
    if leader.poor_match {
        warnings.push(
            "Poor match for the leading structure. Consider candidates outside this list".into(),
        );
    }
    if candidates
        .get(1)
        .is_some_and(|other| other.fit.score - leader.fit.score < super::CLOSE_SCORE)
    {
        warnings.push("The leading structures have similar whole-trace fit scores".into());
    }
    let width = leader.fit.system.linewidth_hz;
    if super::limited_resolution(width, axis.width_hz / axis.points as f64) {
        warnings.push("Limited resolution may conceal differences between structures".into());
    }
    Ok(Comparison {
        candidates,
        ambiguous: !warnings.is_empty(),
        warnings,
    })
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{jcamp, process};
    use std::{cell::Cell, path::Path};

    const STRUCTURES: [&str; 2] = ["Cc1cccc(-c2ccccn2)c1", "Cc1ccc(-c2ccccn2)cc1"];
    const FILES: [&str; 2] = [
        "4373-61-9__2-(M-tolyl)pyridine__PROTON__CDCl3__10__0.dx",
        "4467-06-5__2-(4-Methylphenyl)pyridine__PROTON__CDCl3__10__0.dx",
    ];

    fn spectrum(file: &str, lb_hz: Option<f64>) -> Dataset {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/zenodo-24366286");
        let raw = jcamp::read(&std::fs::read_to_string(root.join(file)).unwrap()).unwrap();
        let mut data = process::process(
            &raw,
            &process::Options {
                lb_hz,
                ..Default::default()
            },
        )
        .unwrap();
        data.experiment.clear();
        data.vendor.clear();
        data.warnings.clear();
        data
    }

    #[test]
    fn full_trace_ranks_both_isomers_and_checks_wrong_candidate_alone() {
        for (i, file) in FILES.iter().enumerate() {
            let data = spectrum(file, None);
            let result = compare(&STRUCTURES, &data).unwrap();
            let best = &result.candidates[0];
            let other = &result.candidates[1];
            assert!(!result.ambiguous, "{:?}", result.warnings);
            assert_eq!(best.index, i);
            assert!(best.fit.score < other.fit.score);
            assert!(!best.poor_match);
            assert_eq!(best.prediction.atom_ids.len(), best.fit.system.spins.len());
            assert_eq!(best.fit.residual.len(), data.data.len());
            let single = compare(&[STRUCTURES[1 - i]], &data).unwrap();
            let wrong = &single.candidates[0];
            assert!(wrong.poor_match && wrong.check.poor_match);
            assert_eq!(wrong.fit.score, other.fit.score);
            assert!(single.ambiguous && single.warnings.iter().any(|w| w.contains("Poor match")));
        }
    }

    #[test]
    fn broadening_loses_discrimination_and_cancellation_discards_results() {
        for file in FILES {
            let data = spectrum(file, Some(20.0));
            let result = compare(&STRUCTURES, &data).unwrap();
            assert!(result.ambiguous);
        }
        let data = spectrum(FILES[1], None);
        let polls = Cell::new(0);
        let error = compare_with_cancel(&STRUCTURES, &data, || {
            polls.set(polls.get() + 1);
            polls.get() > 5
        })
        .unwrap_err();
        assert!(error.contains("cancelled"));
    }
}
