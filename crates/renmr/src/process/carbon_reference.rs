//! Opt-in reference checks for positive 1D carbon spectra.
use super::{Dataset, auto_peaks, phase_sensitive};
use crate::{canonical_nucleus, reference::solvent_key};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CarbonReferenceTier {
    /// An isolated possible zero marker agrees with the solvent pattern.
    Corroborated,
    /// High risk. Only the solvent pattern supports the proposed shift.
    SolventOnly,
    /// High risk. D₂O has no carbon line to corroborate a possible DSS marker.
    AqueousCandidate,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CarbonReference {
    /// Suggested identity. Confirm against the sample preparation.
    pub standard: &'static str,
    pub observed_ppm: f64,
    pub target_ppm: f64,
    /// Add to the current manual offset when the user confirms the proposal.
    pub offset_ppm: f64,
    pub tier: CarbonReferenceTier,
    /// Observed triplet or septet in increasing ppm order, empty for D₂O.
    pub solvent_pattern_ppm: Vec<f64>,
    /// Nominal center of the solvent pattern, independent of the zero marker.
    pub solvent_target_ppm: Option<f64>,
    pub reason: &'static str,
}

/// Suggest a reference using only measured peaks and solvent metadata on the
/// displayed axis. No shift, masking or other processing is performed.
/// Even corroborated candidates may be analyte signals near zero. Always
/// verify the standard before applying a correction.
pub fn carbon_reference(s: &Dataset) -> Option<CarbonReference> {
    let [axis] = s.axes.as_slice() else {
        return None;
    };
    let mhz = axis.frequency_mhz;
    if !s.processed
        || canonical_nucleus(&axis.nucleus) != "13C"
        || phase_sensitive(s)
        || axis.points != s.data.len()
        || !mhz.is_finite()
        || mhz <= 0.
        || !axis.step_ppm().is_finite()
        || axis.step_ppm() <= 0.
    {
        return None;
    }

    // Conventional carbon shifts (Gottlieb et al., doi:10.1021/jo971176v)
    // and approximate C-D splittings in Hz (nmr.chem.ucsb.edu/docs/solvents.html).
    // One or three equivalent spin-1 deuterons give a triplet or septet.
    let septet = &[1., 3., 6., 7., 6., 3., 1.][..];
    let patterns = [
        ("cdcl3", "CDCl₃", 77.16, 32., &[1., 1., 1.][..]),
        ("cd3od", "CD₃OD", 49.00, 21.4, septet),
        ("acetoned6", "acetone-d₆", 29.84, 19.4, septet),
        ("dmsod6", "DMSO-d₆", 39.52, 21., septet),
    ];
    let key = solvent_key(&s.solvent);
    if key != "d2o" && !patterns.iter().any(|p| p.0 == key) {
        return None;
    }
    let mut peaks = auto_peaks(s);
    if peaks.len() < 2 {
        return None;
    }
    let strongest: Vec<_> = peaks.iter().take(5).map(|p| p.index).collect();
    peaks.sort_unstable_by(|a, b| a.ppm.total_cmp(&b.ppm));
    let mut near_zero = peaks.iter().filter(|p| p.ppm.abs() <= 4.);
    let marker = near_zero.next().filter(|p| {
        near_zero.next().is_none()
            && peaks
                .iter()
                .all(|q| q.index == p.index || (q.ppm - p.ppm).abs() * mhz > 8.)
    });

    let mut solvent = None;
    for (label, name, target, j, weights) in patterns {
        let mid = weights.len() / 2;
        // Also check weaker patterns and mismatched solvents as mixture vetoes.
        'center: for center in peaks.iter().filter(|c| (c.ppm - target).abs() <= 4.) {
            let mut members = Vec::with_capacity(weights.len());
            for (k, weight) in weights.iter().enumerate() {
                let expected = center.ppm + (k as f64 - mid as f64) * j / mhz;
                let tolerance = 2.5 / mhz;
                let start = peaks.partition_point(|p| p.ppm < expected - tolerance);
                let end = peaks.partition_point(|p| p.ppm <= expected + tolerance);
                let [line] = &peaks[start..end] else {
                    continue 'center;
                };
                let ratio = line.height / center.height * weights[mid] / weight;
                if !(0.35 < ratio && ratio < 2.5) {
                    continue 'center;
                }
                members.push(line.ppm);
            }
            if label != key || solvent.is_some() || !strongest.contains(&center.index) {
                return None;
            }
            solvent = Some((name, target, center.ppm, members));
        }
    }

    let Some((name, target, observed, members)) = solvent else {
        if key != "d2o" {
            return None;
        }
        let observed_ppm = marker?.ppm;
        return Some(CarbonReference {
            standard: "DSS candidate",
            observed_ppm,
            target_ppm: 0.,
            offset_ppm: -observed_ppm,
            tier: CarbonReferenceTier::AqueousCandidate,
            solvent_pattern_ppm: vec![],
            solvent_target_ppm: None,
            reason: "High risk. D₂O has no carbon signal. Verify that DSS was added and identify its zero line.",
        });
    };
    let delta = target - observed;
    if let Some(p) = marker.filter(|p| (p.ppm + delta).abs() <= 0.5) {
        Some(CarbonReference {
            standard: "TMS candidate",
            observed_ppm: p.ppm,
            target_ppm: 0.,
            offset_ppm: -p.ppm,
            tier: CarbonReferenceTier::Corroborated,
            solvent_pattern_ppm: members,
            solvent_target_ppm: Some(target),
            reason: "A line near zero and a solvent pattern are present. Confirm TMS was added. The two offsets may differ.",
        })
    } else {
        Some(CarbonReference {
            standard: name,
            observed_ppm: observed,
            target_ppm: target,
            offset_ppm: delta,
            tier: CarbonReferenceTier::SolventOnly,
            solvent_pattern_ppm: members,
            solvent_target_ppm: Some(target),
            reason: "High risk. No unique zero marker confirms the solvent estimate. Solvent shifts vary with sample conditions.",
        })
    }
}
