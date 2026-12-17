//! Editable measurements live on the applied spectrum. Editing a line list
//! regroups Signals but never changes the trace, spin fit or custom integrals.
use super::{
    AreaBasis, Document, ManualAssignment, Msg, MultipletOverride, Sheet, SignalTag, Tab, Task,
    Workspace, plot, process, spin,
};
use plot::{Action, Tool};
use process::Peak;
use std::{collections::BTreeMap, sync::Arc};

mod windows;

const MAX_LINES: usize = 500;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Ripple {
    pub peak: Peak,
    pub parent: f64,
    pub spacing_hz: f64,
    pub residual_fraction: f64,
}

/// A missing marker is evidence about the pick list, not proof of a resonance.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Omission {
    pub peak: Peak,
    pub count: usize,
    pub capped: usize,
}

impl Omission {
    pub fn note(self) -> String {
        let mut text = if self.count == 1 {
            format!("1 auto line omitted at {:.6} ppm", self.peak.ppm)
        } else {
            format!(
                "{} auto lines omitted · strongest at {:.6} ppm",
                self.count, self.peak.ppm
            )
        };
        if self.capped > 0 {
            text.push_str(&format!(
                " · {} beyond the {MAX_LINES}-line limit",
                self.capped
            ));
        }
        text.push_str(" · measured intensity remains in the area");
        text
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Picks {
    automatic: Arc<[Peak]>,
    // Positive detections after ripple exclusion, sorted by ppm for range
    // queries. The flag distinguishes overflow from an explicit deletion.
    candidates: Arc<[(Peak, bool)]>,
    // Include both signs, possible ripples and detections beyond the UI limit.
    resolved: Arc<[usize]>,
    pub ripples: Arc<[Ripple]>,
    pub ringing: process::RingingStatus,
    pub page: usize,
    pub satellite_hints: Vec<spin::SatelliteHint>,
    // Key by acquired point, so re-clicking the same sub-bin apex is idempotent.
    edits: BTreeMap<usize, Option<Peak>>,
    pub total: usize,
    pub threshold: f64,
    /// Conversion from raw height to percent of the maximum absolute sample.
    pub percent: f64,
}

impl Picks {
    pub const PAGE_SIZE: usize = 100;
    pub(super) fn new(raw: &renmr::Dataset, s: &renmr::Dataset) -> Self {
        let (detection, resolved) = process::PeakDetection::with_manual_review(s);
        let mut detected = detection.peaks;
        // Run on all detections before applying the display limit. A short
        // acquisition can generate hundreds of lobes around one intense line.
        let mut matched = vec![false; detected.len()];
        let (ringing, candidates) = process::review_ringing(raw, s, &detected);
        let ripples: Vec<_> = candidates
            .into_iter()
            .map(|r| {
                matched[r.peak_idx] = true;
                Ripple {
                    peak: detected[r.peak_idx],
                    parent: detected[r.parent_idx].ppm,
                    spacing_hz: r.spacing_hz,
                    residual_fraction: r.residual_fraction,
                }
            })
            .collect();
        let mut flags = matched.into_iter();
        detected.retain(|_| !flags.next().unwrap());
        let total = detected.len();
        let mut candidates: Vec<_> = detected
            .iter()
            .enumerate()
            .filter(|(_, p)| p.height > 0.)
            .map(|(i, &p)| (p, i >= MAX_LINES))
            .collect();
        candidates.sort_unstable_by(|a, b| b.0.ppm.total_cmp(&a.0.ppm));
        detected.truncate(MAX_LINES);
        let max = s.data.iter().map(|z| z.re.abs()).fold(0., f64::max);
        Self {
            percent: if max > 0. { 100. / max } else { 0. },
            automatic: detected.into(),
            candidates: candidates.into(),
            resolved: resolved.into(),
            ripples: ripples.into(),
            ringing,
            page: 0,
            satellite_hints: vec![],
            total,
            threshold: detection.threshold,
            edits: BTreeMap::new(),
        }
    }
    pub fn kept(&self, p: Peak) -> bool {
        self.edits.get(&p.index).is_some_and(Option::is_some)
    }
    pub(crate) fn raw_edits(&self) -> &BTreeMap<usize, Option<Peak>> {
        &self.edits
    }
    pub fn edited(&self) -> bool {
        !self.edits.is_empty()
    }
    pub fn manual(&self, ppm: f64) -> bool {
        self.edits.values().flatten().any(|p| p.ppm == ppm)
    }
    fn weak(&self, peak: &Peak) -> bool {
        self.resolved.binary_search(&peak.index).is_err()
    }
    pub fn below_cutoff(&self, [lo, hi]: [f64; 2]) -> bool {
        self.edits
            .values()
            .flatten()
            .any(|p| (lo..=hi).contains(&p.ppm) && self.weak(p))
    }
    /// Use the current inclusive signal window, including any applied edits.
    /// Raw and smoothed sub-bin apices may differ. The acquisition index
    /// identifies a replacement without merging nearby distinct maxima.
    pub fn omission(&self, [lo, hi]: [f64; 2]) -> Option<Omission> {
        if self.edits.is_empty() && self.total <= MAX_LINES {
            return None;
        }
        let i = self.candidates.partition_point(|(p, _)| p.ppm > hi);
        let mut strongest: Option<Peak> = None;
        let (mut count, mut capped) = (0, 0);
        for &(p, overflow) in &self.candidates[i..] {
            if p.ppm < lo {
                break;
            }
            let absent = match self.edits.get(&p.index) {
                Some(edit) => edit.is_none(),
                None => overflow,
            };
            if absent {
                count += 1;
                capped += usize::from(overflow);
                if strongest.is_none_or(|best| p.height > best.height) {
                    strongest = Some(p);
                }
            }
        }
        Some(Omission {
            peak: strongest?,
            count,
            capped,
        })
    }

    pub fn missing_notice(&self) -> Option<String> {
        let count = self.edits.values().filter(|p| p.is_none()).count();
        if count == 0 {
            return None;
        }
        let mut note = format!(
            "{count} auto {} omitted",
            if count == 1 { "line" } else { "lines" }
        );
        if let Some(first) = self.automatic.first()
            && self.edits.get(&first.index).is_some_and(Option::is_none)
        {
            note.push_str(&format!(" · strongest at {:.3} ppm", first.ppm));
        }
        Some(note)
    }
    pub fn lines(&self) -> Vec<Peak> {
        let mut lines: Vec<_> = self
            .automatic
            .iter()
            .filter(|p| !self.edits.contains_key(&p.index))
            .chain(self.edits.values().flatten())
            .copied()
            .collect();
        lines.sort_unstable_by_key(|p| p.index);
        lines
    }
}

impl Document {
    // Show one digit past the sample spacing for the interpolated apex.
    // Keep the underlying floating-point coordinates for fits and exports.
    pub(crate) fn line_shift(&self, ppm: f64) -> String {
        let step = self.spectrum.axes[0].step_ppm();
        let digits = (1. - step.log10().floor()).clamp(2., 5.) as usize;
        let cutoff = 0.5 * 10_f64.powi(-(digits as i32));
        format!("{:.digits$}", if ppm.abs() < cutoff { 0. } else { ppm })
    }
    pub(super) fn regroup(&mut self) {
        let _ = self.rebuild_groups(false);
    }

    pub(crate) fn reanchor_annotations(
        &mut self,
        offset: f64,
        indirect_offset: Option<f64>,
        old_groups: &[spin::Multiplet],
        old_peaks: &[f64],
    ) -> Vec<String> {
        let tol = self.annotation_tol();
        let mut notes = Vec::new();

        let mut next_tags: Vec<(f64, SignalTag)> = Vec::new();
        for &(old_ppm, tag) in &self.signal_tags {
            let shifted = old_ppm + offset;
            let anchor = self
                .groups
                .iter()
                .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&shifted))
                .map(|g| g.ppm)
                .or_else(|| {
                    self.peaks
                        .iter()
                        .copied()
                        .filter(|&p| (p - shifted).abs() <= tol)
                        .min_by(|a, b| (a - shifted).abs().total_cmp(&(b - shifted).abs()))
                });
            if let Some(a) = anchor
                && !next_tags.iter().any(|&(p, _)| (p - a).abs() <= tol)
            {
                next_tags.push((a, tag));
            }
        }
        self.signal_tags = next_tags;

        let mut next_overrides: Vec<MultipletOverride> = Vec::new();
        let mut dropped_override = false;
        for ov in &self.multiplet_overrides {
            let shifted = ov.ppm + offset;
            let old_group = old_groups
                .iter()
                .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&ov.ppm));
            let new_group = self
                .groups
                .iter()
                .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&shifted));
            let same_lines = match (old_group, new_group) {
                (Some(og), Some(ng)) => {
                    let old_m = windows::members(old_peaks, og.interval_ppm);
                    let new_m = windows::members(&self.peaks, ng.interval_ppm);
                    old_m.len() == new_m.len()
                        && old_m
                            .iter()
                            .zip(new_m)
                            .all(|(&a, &b)| ((a + offset) - b).abs() <= tol)
                }
                _ => false,
            };
            if same_lines && let Some(ng) = new_group {
                if !next_overrides.iter().any(|o| (o.ppm - ng.ppm).abs() <= tol) {
                    next_overrides.push(MultipletOverride {
                        ppm: ng.ppm,
                        label: ov.label.clone(),
                        j_hz: ov.j_hz.clone(),
                    });
                }
            } else {
                dropped_override = true;
            }
        }
        self.multiplet_overrides = next_overrides;
        if dropped_override {
            notes.push("manual multiplet overrides cleared".to_owned());
        }

        let y_tol = self.indirect_annotation_tol();
        let y_off = indirect_offset.unwrap_or(0.0);
        let mut next_manual: Vec<ManualAssignment> = Vec::new();
        let mut dropped_manual = 0usize;
        for entry in &self.manual_assignments {
            if let Some(old_y) = entry.indirect_ppm {
                let sx = entry.ppm + offset;
                let sy = old_y + y_off;
                if let Some(c) = self
                    .cross
                    .iter()
                    .filter(|c| {
                        (c.x_ppm - sx).abs() <= tol * 4.0 && (c.y_ppm - sy).abs() <= y_tol * 4.0
                    })
                    .min_by(|a, b| {
                        let da = (a.x_ppm - sx).hypot((a.y_ppm - sy) * 0.1);
                        let db = (b.x_ppm - sx).hypot((b.y_ppm - sy) * 0.1);
                        da.total_cmp(&db)
                    })
                {
                    if !next_manual.iter().any(|m| {
                        m.atom_id == entry.atom_id
                            && m.indirect_ppm.is_some_and(|my| {
                                (m.ppm - c.x_ppm).abs() <= tol && (my - c.y_ppm).abs() <= y_tol
                            })
                    }) {
                        next_manual.push(ManualAssignment {
                            ppm: c.x_ppm,
                            indirect_ppm: Some(c.y_ppm),
                            atom_id: entry.atom_id,
                        });
                    }
                } else {
                    dropped_manual += 1;
                }
            } else {
                let shifted = entry.ppm + offset;
                let anchor = self
                    .groups
                    .iter()
                    .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&shifted))
                    .map(|g| g.ppm)
                    .or_else(|| {
                        self.peaks
                            .iter()
                            .copied()
                            .filter(|&p| (p - shifted).abs() <= tol * 2.0)
                            .min_by(|a, b| (a - shifted).abs().total_cmp(&(b - shifted).abs()))
                    });
                if let Some(a) = anchor
                    && self.signal_tag(a).is_none()
                {
                    if !next_manual.iter().any(|m| {
                        m.atom_id == entry.atom_id
                            && m.indirect_ppm.is_none()
                            && (m.ppm - a).abs() <= tol
                    }) {
                        next_manual.push(ManualAssignment {
                            ppm: a,
                            indirect_ppm: None,
                            atom_id: entry.atom_id,
                        });
                    }
                } else {
                    dropped_manual += 1;
                }
            }
        }
        self.manual_assignments = next_manual;
        if dropped_manual == 1 {
            notes.push("1 manual assignment cleared".to_owned());
        } else if dropped_manual > 1 {
            notes.push(format!("{dropped_manual} manual assignments cleared"));
        }

        let mut next_carbon_types: Vec<(f64, process::CarbonType)> = Vec::new();
        let mut dropped_carbon_types = 0usize;
        for &(ppm, ty) in &self.carbon_types {
            let shifted = ppm + offset;
            let anchor = self
                .peaks
                .iter()
                .copied()
                .filter(|&p| (p - shifted).abs() <= tol * 2.0)
                .min_by(|a, b| (a - shifted).abs().total_cmp(&(b - shifted).abs()));
            if let Some(a) = anchor {
                if !next_carbon_types.iter().any(|&(p, _)| (p - a).abs() <= tol) {
                    next_carbon_types.push((a, ty));
                }
            } else {
                dropped_carbon_types += 1;
            }
        }
        self.carbon_types = next_carbon_types;
        if dropped_carbon_types == 1 {
            notes.push("1 carbon multiplicity override cleared".to_owned());
        } else if dropped_carbon_types > 1 {
            notes.push(format!(
                "{dropped_carbon_types} carbon multiplicity overrides cleared"
            ));
        }

        if self.spectrum.axes.len() == 1 {
            let mut dropped_qnmr = 0usize;
            let check_anchor = |old_ppm: f64| -> Option<f64> {
                let shifted = old_ppm + offset;
                if self.custom_ranges {
                    return Some(shifted);
                }
                if self.groups.is_empty() {
                    return None;
                }
                let old_group = old_groups
                    .iter()
                    .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&old_ppm));
                let new_group = self
                    .groups
                    .iter()
                    .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&shifted))?;
                if let Some(og) = old_group {
                    let old_m = windows::members(old_peaks, og.interval_ppm);
                    let new_m = windows::members(&self.peaks, new_group.interval_ppm);
                    let same_lines = old_m.len() == new_m.len()
                        && old_m
                            .iter()
                            .zip(new_m)
                            .all(|(&a, &b)| ((a + offset) - b).abs() <= tol);
                    if !same_lines {
                        return None;
                    }
                }
                Some(new_group.ppm)
            };
            if let Some(p) = self.qnmr.std_ppm {
                match check_anchor(p) {
                    Some(new_p) => self.qnmr.std_ppm = Some(new_p),
                    None => {
                        self.qnmr.std_ppm = None;
                        dropped_qnmr += 1;
                    }
                }
            }
            let mut next_analytes = Vec::with_capacity(self.qnmr.analyte_signals.len());
            for sig in &self.qnmr.analyte_signals {
                match check_anchor(sig.ppm) {
                    Some(new_p) => next_analytes.push(super::QnmrAnalyteSignal {
                        ppm: new_p,
                        n_text: sig.n_text.clone(),
                    }),
                    None => dropped_qnmr += 1,
                }
            }
            self.qnmr.analyte_signals = next_analytes;
            if dropped_qnmr == 1 {
                notes.push("1 qNMR signal binding cleared after signal change".to_owned());
            } else if dropped_qnmr > 1 {
                notes.push(format!(
                    "{dropped_qnmr} qNMR signal bindings cleared after signal change"
                ));
            }
        }
        notes
    }

    pub(crate) fn clear_qnmr_bindings_in(&mut self, a: f64, b: f64) -> bool {
        let tol = self.annotation_tol().max(0.01);
        let lo = a.min(b) - tol;
        let hi = a.max(b) + tol;
        let mut cleared = false;
        if let Some(p) = self.qnmr.std_ppm
            && (lo..=hi).contains(&p)
        {
            self.qnmr.std_ppm = None;
            cleared = true;
        }
        let before = self.qnmr.analyte_signals.len();
        self.qnmr
            .analyte_signals
            .retain(|s| !(lo..=hi).contains(&s.ppm));
        if self.qnmr.analyte_signals.len() != before {
            cleared = true;
        }
        cleared
    }

    fn rebuild_groups(&mut self, local_edit: bool) -> Vec<String> {
        self.line_review = None;
        let old_groups = std::mem::take(&mut self.groups);
        let old_peaks = std::mem::take(&mut self.peaks);
        let was_adjusted = self.adjusted_signals;
        let lines = self.picks.lines();
        let peaks: Vec<_> = lines.iter().map(|p| p.ppm).collect();
        let mut notes = Vec::new();

        let groups = if local_edit && was_adjusted && !old_groups.is_empty() {
            // Keep untouched manual/split/merged groups intact when a local peak edit
            // only affects another part of the spectrum.
            let mut kept = Vec::new();
            let mut kept_any_custom = false;
            let mut reset_any_custom = false;
            let mut remaining_lines = Vec::new();
            for g in &old_groups {
                let before = windows::members(&old_peaks, g.interval_ppm);
                let after = windows::members(&peaks, g.interval_ppm);
                if !before.is_empty() && before == after {
                    kept.push(g.clone());
                    kept_any_custom = true;
                } else {
                    reset_any_custom = true;
                }
            }
            for line in &lines {
                let inside_kept = kept
                    .iter()
                    .any(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&line.ppm));
                if !inside_kept {
                    remaining_lines.push(*line);
                }
            }
            let mut rebuilt = spin::multiplets_from_peaks(&self.spectrum, &remaining_lines);
            rebuilt.extend(kept);
            rebuilt.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
            self.adjusted_signals = kept_any_custom;
            if reset_any_custom {
                notes.push("edited grouping recalculated in changed region".to_owned());
            }
            rebuilt
        } else {
            let mut groups = spin::multiplets_from_peaks(&self.spectrum, &lines);
            self.adjusted_signals =
                local_edit && windows::preserve(&old_groups, &old_peaks, &mut groups, &peaks);
            if was_adjusted && !self.adjusted_signals {
                notes.push("manual grouping reset".to_owned());
            }
            groups
        };

        self.peaks = peaks;
        self.groups = groups;
        self.refresh_signal_checks();
        notes.extend(self.reanchor_annotations(0.0, None, &old_groups, &old_peaks));
        notes
    }

    fn replace_picks(&mut self, picks: Picks, local_edit: bool, status: &mut String) {
        let pinned = self.area_reference.is_some() || self.area_calibrated();
        let reference = self.area_group().cloned();
        let previous = self.peaks.clone();
        let adjusted = self.adjusted_signals;
        self.picks = picks;
        let notes = self.rebuild_groups(local_edit);
        if self.adjusted_signals {
            status.push_str(" · some prior bounds kept, check area ratios");
        } else if adjusted {
            status.push_str(" · signal bounds recalculated");
        }
        for note in notes {
            status.push_str(" · ");
            status.push_str(&note);
        }
        if let Some(old) = reference {
            let current = self.area_group();
            if pinned {
                if current.is_none_or(|g| {
                    g.ppm != old.ppm
                        || g.interval_ppm != old.interval_ppm
                        || windows::members(&previous, old.interval_ppm)
                            != windows::members(&self.peaks, g.interval_ppm)
                }) {
                    self.reset_area();
                    status.push_str(" · signal reference changed, back to area ratios");
                }
            } else if current.is_none_or(|g| g.ppm != old.ppm) {
                status.push_str(" · automatic area reference changed");
            }
        }
        // Custom integrals are independent. Linked rows must reflect the
        // final group order, signal checks and reference after this edit.
        if !self.custom_ranges && !self.regions.is_empty() {
            self.load_signal_ranges();
        }
    }

    /// Exact picked group identity only. Proximity to a candidate cannot
    /// transfer the satellite annotation to a different signal.
    pub(crate) fn satellite_for(&self, ppm: f64) -> Option<&spin::SatelliteHint> {
        self.picks
            .satellite_hints
            .iter()
            .find(|h| self.groups[h.high].ppm == ppm || self.groups[h.low].ppm == ppm)
    }

    pub(crate) fn satellite_detail(&self, sheet: Sheet, p: f64) -> Option<&spin::SatelliteHint> {
        match sheet {
            Sheet::Assignments => {
                let a = self.analysis.as_ref()?;
                if a.fit.system.spins.iter().any(|s| s.ppm == p) {
                    // Link only the measured parent, with one supported
                    // fitted site in its window and centers within one bin.
                    return self.picks.satellite_hints.iter().find(|h| {
                        let g = &self.groups[h.parent];
                        let [lo, hi] = g.interval_ppm;
                        (lo..=hi).contains(&p)
                            && (g.ppm - p).abs() <= self.spectrum.axes[0].step_ppm()
                            && matches!(self.window_counts(g), Some((_, 1)))
                    });
                }
            }
            Sheet::Signals | Sheet::Peaks => {}
            _ => return None,
        }
        // Links between the three measured centers use exact identity,
        // including after following a flank link from Assignments.
        self.picks.satellite_hints.iter().find(|h| {
            [h.high, h.low, h.parent]
                .iter()
                .any(|&i| self.groups[i].ppm == p)
        })
    }

    /// Current window areas in high/low ppm order. The twofold warning
    /// is a display cue only. It never gates a profile match or a fit.
    pub(crate) fn satellite_windows(&self, h: &spin::SatelliteHint) -> (String, Option<String>) {
        let [parent, high, low] = [h.parent, h.high, h.low].map(|i| self.groups[i].area);
        if parent <= 0. {
            return (
                "—".into(),
                Some("No positive parent area. Check baseline and limits.".into()),
            );
        }
        let percent = |area| super::area_number(100. * area / parent, 2);
        let values = format!("{}% / {}%", percent(high), percent(low));
        let warning = if high.min(low) <= 0. {
            Some("A flank area is zero or negative. Avoid quantifying these windows.".into())
        } else if high.max(low) >= 2. * high.min(low) {
            Some(format!(
                "{:.1}× area imbalance. Check baseline and overlap before using these weak areas.",
                high.max(low) / high.min(low)
            ))
        } else if [h.high, h.low]
            .iter()
            .any(|&i| self.signal_issue(&self.groups[i]).is_some())
        {
            Some("Weak areas are uncertain. Check the baseline and window limits.".into())
        } else {
            None
        };
        (values, warning)
    }

    /// One range per signal, with the same picked lines on the same sides
    /// of its boundaries. Refuse empty ranges, cropped limbs and merged groups.
    pub(crate) fn matching_ranges(&self) -> Result<Vec<usize>, &'static str> {
        if !self.custom_ranges || self.groups.is_empty() {
            return Err("Start from the signal ranges and edit their boundaries.");
        }
        if self.regions.len() != self.groups.len() {
            return Err(
                "Apply needs one range per signal. Keep split areas separate or undo the split.",
            );
        }
        let mut used = vec![false; self.groups.len()];
        self.groups.iter().map(|g| {
            let i=self.region_at(g.ppm).ok_or("Each signal center must stay inside its range.")?;
            let (hi,lo,area)=self.regions[i];
            if used[i] {
                return Err("One range covers several signal centers. Separate the ranges first.");
            }
            if area<=0. {
                return Err("Each range needs a positive area. Check phase, baseline and limits.");
            }
            let [a,b]=g.interval_ppm;
            if self.peaks.iter().any(|p| (lo..=hi).contains(p)!=(a..=b).contains(p)){
                return Err("A boundary changed the picked lines in a signal. Keep its original lines together.");
            }
            used[i]=true;
            Ok(i)
        }).collect()
    }

    /// A range midpoint is not a measured shift. Carry a selection into
    /// another view only if the target is unique and actually inside the range.
    pub(super) fn range_target(&self, at: f64, target: Sheet) -> Option<f64> {
        let (hi, lo, _) = self.regions[self.region_at(at)?];
        let mut values = self
            .groups
            .iter()
            .filter(|_| target == Sheet::Signals)
            .map(|g| g.ppm)
            .chain(
                self.peaks
                    .iter()
                    .copied()
                    .filter(|_| target == Sheet::Peaks),
            )
            .filter(|ppm| (lo..=hi).contains(ppm));
        let first = values.next()?;
        values.next().is_none().then_some(first)
    }
}

pub(crate) struct SavedMeasurements {
    pub edits: BTreeMap<usize, Option<Peak>>,
    pub custom_ranges: bool,
    pub adjusted_signals: bool,
    pub adjusted_groups: Vec<(f64, f64, f64, f64)>,
    pub custom_groups: Vec<spin::Multiplet>,
    pub signal_tags: Vec<(f64, SignalTag)>,
    pub multiplet_overrides: Vec<MultipletOverride>,
    pub manual_assignments: Vec<ManualAssignment>,
    pub regions: Vec<(f64, f64, f64)>,
    pub area_units: usize,
    pub area_basis: AreaBasis,
    pub area_reference: Option<f64>,
    pub integral_units: Option<usize>,
    pub integral_basis: AreaBasis,
    pub region_reference: Option<usize>,
}

impl Document {
    pub(crate) fn refresh_region_checks(&mut self) {
        self.region_checks = self
            .regions
            .iter()
            .map(|&(hi, lo, _)| self.assess_range(hi, lo))
            .collect();
        // A sloping background and unequal neighboring peaks can hide a cut
        // from the per-window check. Mark the same edge in both ranges.
        for i in 0..self.regions.len() {
            let (hi, _, _) = self.regions[i];
            let cuts: Vec<_> = self.cuts_with_signal(i).collect();
            for cut in cuts {
                if let Some(check) = &mut self.region_checks[i] {
                    check.high_edges[usize::from(cut != hi)] = true;
                }
            }
        }
    }

    pub(crate) fn restore_measurements(&mut self, saved: SavedMeasurements) -> Option<String> {
        let mut notes = Vec::new();
        if !saved.edits.is_empty() {
            self.picks.edits = saved.edits;
            self.regroup();
        }
        if saved.adjusted_signals {
            if !saved.custom_groups.is_empty() {
                let mut valid = Vec::with_capacity(saved.custom_groups.len());
                let mut ok = true;
                for mut g in saved.custom_groups {
                    let [lo, hi] = g.interval_ppm;
                    if windows::members(&self.peaks, [lo, hi]).is_empty() {
                        ok = false;
                        break;
                    }
                    g.area = process::integrate(&self.spectrum, hi, lo);
                    valid.push(g);
                }
                if ok {
                    self.groups = valid;
                    self.refresh_signal_checks();
                    self.adjusted_signals = true;
                } else {
                    self.adjusted_signals = false;
                    notes.push("edited signal bounds reverted to automatic windows");
                }
            } else {
                let tol = self
                    .spectrum
                    .axes
                    .first()
                    .map_or(1e-5, |a| a.step_ppm().max(1e-5));
                let mut matched = Vec::with_capacity(self.groups.len());
                let mut used = vec![false; saved.adjusted_groups.len()];
                let ok = saved.adjusted_groups.len() == self.groups.len()
                    && self.groups.iter().all(|g| {
                        let mut best: Option<(usize, f64)> = None;
                        for (j, &(ppm, _, _, _)) in saved.adjusted_groups.iter().enumerate() {
                            if used[j] {
                                continue;
                            }
                            let dist = (ppm - g.ppm).abs();
                            if dist <= tol && best.is_none_or(|(_, d)| dist < d) {
                                best = Some((j, dist));
                            }
                        }
                        if let Some((j, _)) = best {
                            used[j] = true;
                            matched.push(saved.adjusted_groups[j]);
                            true
                        } else {
                            false
                        }
                    });
                if ok {
                    for (g, (_, lo, hi, area)) in self.groups.iter_mut().zip(matched) {
                        g.interval_ppm = [lo, hi];
                        g.area = area;
                    }
                    self.refresh_signal_checks();
                    self.adjusted_signals = true;
                } else {
                    self.adjusted_signals = false;
                    notes.push("edited signal bounds reverted to automatic windows");
                }
            }
        } else {
            self.adjusted_signals = false;
        }
        self.signal_tags = saved.signal_tags;
        self.multiplet_overrides = saved.multiplet_overrides;
        self.manual_assignments = saved.manual_assignments;
        self.area_units = saved.area_units;
        self.area_basis = saved.area_basis;
        if let Some(target_ppm) = saved.area_reference {
            if self
                .groups
                .iter()
                .any(|g| g.ppm == target_ppm && g.area > 0.)
            {
                self.area_reference = Some(target_ppm);
            } else {
                let tol = self
                    .spectrum
                    .axes
                    .first()
                    .map_or(1e-4, |a| a.step_ppm().max(1e-4));
                let near: Vec<_> = self
                    .groups
                    .iter()
                    .filter(|g| g.area > 0. && (g.ppm - target_ppm).abs() <= tol)
                    .collect();
                if near.len() == 1 {
                    self.area_reference = Some(near[0].ppm);
                } else {
                    self.reset_area();
                    notes.push("area reference could not be re-anchored");
                }
            }
        } else {
            self.area_reference = None;
        }
        if saved.custom_ranges {
            self.custom_ranges = true;
            self.regions = saved.regions;
            self.refresh_region_checks();
            self.integral_units = saved.integral_units;
            self.integral_basis = saved.integral_basis;
            self.region_reference = saved.region_reference.filter(|&i| i < self.regions.len());
        } else {
            self.load_signal_ranges();
        }
        (!notes.is_empty()).then(|| notes.join("; "))
    }

    fn load_signal_ranges(&mut self) {
        self.line_review = None;
        self.custom_ranges = false;
        self.region_checks.clone_from(&self.signal_checks);
        self.regions = self
            .groups
            .iter()
            .map(|g| (g.interval_ppm[1], g.interval_ppm[0], g.area))
            .collect();
        self.region_reference = self
            .area_group()
            .and_then(|g| self.groups.iter().position(|other| g.ppm == other.ppm));
        self.integral_units = self.area_calibrated().then_some(self.area_units);
        self.integral_basis = self.area_basis;
    }

    fn assess_range(&self, hi: f64, lo: f64) -> Option<process::IntegralDiagnostics> {
        process::integral_diagnostics(&self.spectrum, hi, lo, self.quality.as_ref()?.noise_sd)
    }

    fn refresh_signal_checks(&mut self) {
        let mut hints = spin::check_satellites(&self.spectrum, &self.groups);
        hints.retain(|h| {
            [h.high, h.low, h.parent]
                .iter()
                .all(|&i| self.picks.omission(self.groups[i].interval_ppm).is_none())
        });
        self.picks.satellite_hints = hints;
        self.signal_checks = self
            .groups
            .iter()
            .map(|g| {
                let [lo, hi] = g.interval_ppm;
                self.assess_range(hi, lo)
            })
            .collect();
    }

    pub(crate) fn signal_issue(&self, g: &spin::Multiplet) -> Option<&'static str> {
        let i = self.groups.iter().position(|other| other.ppm == g.ppm)?;
        area_issue(*self.signal_checks.get(i)?)
    }

    pub(crate) fn region_issue(&self, i: usize) -> Option<&'static str> {
        area_issue(*self.region_checks.get(i)?)
    }

    fn custom_reference_check(&self) -> Option<process::IntegralDiagnostics> {
        if !self.custom_ranges {
            return None;
        }
        self.region_checks
            .get(self.region_reference?)
            .copied()
            .flatten()
    }

    pub(crate) fn integral_reference_warning(&self) -> Option<&'static str> {
        let check = self.custom_reference_check()?;
        if check.review.sign_changed() {
            Some(
                "Reference area changes sign with the endpoint baseline. Relative areas withheld. Check the reference limits.",
            )
        } else {
            check.baseline_sensitive.then_some(
                "Reference sensitive to the endpoint baseline. Relative areas are approximate.",
            )
        }
    }

    pub fn integral_scale(&self) -> Option<f64> {
        // Preserve the measured areas and the user's count. Suppress every
        // dependent number while the denominator's sign is in doubt.
        if self
            .custom_reference_check()
            .is_some_and(|c| c.review.sign_changed())
        {
            return None;
        }
        let reference = self.regions.get(self.region_reference?)?.2.abs();
        (reference > 0.).then(|| self.integral_units.unwrap_or(1) as f64 / reference)
    }

    pub fn relative_integral(&self, i: usize) -> Option<f64> {
        Some(self.regions.get(i)?.2 * self.integral_scale()?)
    }

    fn shared_edges(&self, i: usize) -> impl Iterator<Item = (f64, f64, f64)> {
        let (a, b, _) = self.regions[i];
        self.regions.iter().filter_map(move |&(x, y, _)| {
            let cut = if x == b {
                b
            } else if y == a {
                a
            } else {
                return None;
            };
            Some((a.max(x), cut, b.min(y)))
        })
    }

    // A quiet valley can divide a single picked pattern. Only shared cuts
    // between observed lines count, never the padding around a group.
    pub(crate) fn split_multiplet(&self, i: usize) -> bool {
        self.custom_ranges
            && self.shared_edges(i).any(|(_, cut, _)| {
                self.groups.iter().any(|g| {
                    let [lo, hi] = g.interval_ppm;
                    if g.label == "s" || cut <= lo || cut >= hi {
                        return false;
                    }
                    matches!(
                        windows::members(&self.peaks, g.interval_ppm),
                        [high, .., low] if *high > cut && cut > *low
                    )
                })
            })
    }

    pub(crate) fn cuts_with_signal(&self, i: usize) -> impl Iterator<Item = f64> {
        self.shared_edges(i).filter_map(move |(a, cut, b)| {
            let sd = self.quality.as_ref()?.noise_sd;
            process::signal_at_cut(&self.spectrum, a, cut, b, sd).then_some(cut)
        })
    }

    pub(crate) fn region_at(&self, ppm: f64) -> Option<usize> {
        self.regions
            .iter()
            .position(|&(hi, lo, _)| (lo..=hi).contains(&ppm))
    }

    pub(crate) fn can_split_signal(&self, ppm: f64) -> bool {
        let Some(g) = self.group(ppm) else {
            return false;
        };
        windows::members(&self.peaks, g.interval_ppm).len() >= 2
    }

    /// The click selects a gap in one measured signal. Use the same valley
    /// for the button preview and the edit, keeping both picked lines intact.
    pub(crate) fn signal_cut_at(&self, ppm: f64) -> Option<f64> {
        let bounds = self.measured_group(ppm)?.interval_ppm;
        let pair = windows::members(&self.peaks, bounds)
            .windows(2)
            .find(|p| p[0] > ppm && ppm > p[1])?;
        Some(self.split_valley_cut(pair, pair[1], pair[0]))
    }

    pub(crate) fn merge_next_target(&self, ppm: f64) -> Option<f64> {
        let i = self.groups.iter().position(|g| g.ppm == ppm)?;
        let next = self.groups.get(i + 1)?;
        ((ppm - next.ppm).abs() <= 2.0).then_some(next.ppm)
    }

    fn split_valley_cut(&self, members: &[f64], lo: f64, hi: f64) -> f64 {
        let mid_window = 0.5 * (lo + hi);
        let Some(axis) = self.spectrum.axes.first() else {
            return mid_window;
        };
        let to_idx = |p: f64| {
            ((axis.ppm(0) - p) / axis.step_ppm())
                .round()
                .clamp(0.0, (self.spectrum.data.len().saturating_sub(1)) as f64)
                as usize
        };
        let mut best: Option<(f64, f64, f64)> = None;
        for pair in members.windows(2) {
            let (p_hi, p_lo) = (pair[0].max(pair[1]), pair[0].min(pair[1]));
            let i0 = to_idx(p_hi);
            let i1 = to_idx(p_lo);
            let (start, end) = (i0.min(i1), i0.max(i1));
            let (min_idx, min_val) = if start + 1 < end {
                (start + 1..end)
                    .map(|idx| (idx, self.spectrum.data[idx].re))
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                    .unwrap_or((start, self.spectrum.data[start].re))
            } else {
                (start, self.spectrum.data[start].re)
            };
            let cut = if start + 1 < end {
                axis.ppm(min_idx).clamp(p_lo, p_hi)
            } else {
                0.5 * (p_hi + p_lo)
            };
            let dist = (cut - mid_window).abs();
            let better = match best {
                None => true,
                Some((bh, bd, _)) => {
                    let scale = bh.abs().max(min_val.abs()).max(1e-9);
                    if (min_val - bh).abs() <= 0.05 * scale {
                        dist < bd
                    } else {
                        min_val < bh
                    }
                }
            };
            if better {
                best = Some((min_val, dist, cut));
            }
        }
        best.map_or(mid_window, |(_, _, cut)| cut)
    }

    fn build_subset_multiplet(&self, lo: f64, hi: f64) -> spin::Multiplet {
        let area = process::integrate(&self.spectrum, hi, lo);
        let lines: Vec<Peak> = self
            .picks
            .lines()
            .into_iter()
            .filter(|p| (lo..=hi).contains(&p.ppm))
            .collect();
        let sub = spin::multiplets_from_peaks(&self.spectrum, &lines);
        if sub.len() == 1 {
            let mut m = sub.into_iter().next().unwrap();
            m.interval_ppm = [lo, hi];
            m.area = area;
            return m;
        }
        let center = if let (Some(first), Some(last)) = (lines.first(), lines.last()) {
            0.5 * (first.ppm + last.ppm)
        } else {
            0.5 * (lo + hi)
        };
        spin::Multiplet {
            ppm: center,
            label: if lines.len() == 1 { "s" } else { "m" }.into(),
            j_hz: None,
            area,
            interval_ppm: [lo, hi],
            additional_lines: 0,
        }
    }
}

fn area_issue(check: Option<process::IntegralDiagnostics>) -> Option<&'static str> {
    let check = check?;
    if check.baseline_sensitive && check.review.sign_changed() {
        Some("Area changes sign with endpoint baseline")
    } else if check.baseline_sensitive {
        Some("Baseline-sensitive area")
    } else if check.high_edges.contains(&true) {
        Some("Signal at range edge")
    } else {
        None
    }
}

impl Workspace {
    pub(super) fn keep_ripple(&mut self, index: usize) {
        let d = &self.docs[self.active];
        let Some(r) = d.picks.ripples.get(index).copied() else {
            return;
        };
        let keep = !d.picks.kept(r.peak);
        if keep && d.peaks.len() >= MAX_LINES {
            self.status = format!("Peak list full · {MAX_LINES} lines");
            return;
        }
        self.checkpoint("ripple selection");
        let d = &mut self.docs[self.active];
        let mut picks = d.picks.clone();
        if keep {
            picks.edits.insert(r.peak.index, Some(r.peak));
        } else {
            picks.edits.remove(&r.peak.index);
        }
        self.status = if keep {
            "Peak restored · possible overlap with a ripple"
        } else {
            "Line returned to ripple review"
        }
        .into();
        d.replace_picks(picks, true, &mut self.status);
        self.selected = Some(r.peak.ppm);
        self.atom = None;
        self.hover = None;
        self.cache.clear();
    }

    pub(super) fn measuring(&mut self, tool: Tool) {
        let dims = self.docs[self.active].spectrum.axes.len();
        if dims != 1 && !(dims == 2 && tool == Tool::Integrate) {
            return;
        }
        let enabled = self.tool != tool;
        self.tool = if enabled { tool } else { Tool::Zoom };
        if enabled {
            self.assign_mode = false;
            if self.tab == Tab::Process && self.phase_preview.is_some() {
                self.status = "Apply or discard the phase preview before measuring.".into();
                self.tool = Tool::Zoom;
                return;
            }
            if matches!(self.tab, Tab::Process | Tab::Mixture) {
                self.tab = Tab::Structure;
            }
            self.sheet = if dims == 2 {
                self.atom = None;
                Sheet::Integrals
            } else if tool == Tool::Pick {
                self.hide_labels = false;
                self.selected = self
                    .selected
                    .filter(|p| self.docs[self.active].peaks.contains(p));
                self.atom = self
                    .selected
                    .and_then(|p| self.linked_site(&self.docs[self.active], p, None));
                Sheet::Peaks
            } else {
                let d = &mut self.docs[self.active];
                if !d.custom_ranges {
                    d.load_signal_ranges();
                }
                self.selected = self
                    .selected
                    .and_then(|p| d.region_at(p))
                    .or(d.region_reference)
                    .map(|i| (d.regions[i].0 + d.regions[i].1) * 0.5);
                self.atom = None;
                Sheet::Integrals
            };
            self.sheet_hidden = false;
            self.hover = None;
        }
        self.status.clear();
        self.cache.clear();
    }

    pub(super) fn edit_peaks(&mut self, msg: Msg) -> Task<Msg> {
        let d = &self.docs[self.active];
        if d.spectrum.axes.len() != 1 {
            return Task::none();
        }
        let mut picks = d.picks.clone();
        let mut selected = None;
        self.status = match msg {
            Msg::Plot(Action::Pick(a, b, cutoff)) => {
                let mut lines = match cutoff {
                    Some(height) => process::peaks_in_range(&d.spectrum, a, b, height),
                    None => plot::nearest_peak(&d.spectrum, a, b, picks.threshold)
                        .into_iter()
                        .collect(),
                };
                let Some(apex) = lines.first() else {
                    self.status = if cutoff.is_some() {
                        "No peaks reached that height. Drag closer to the baseline.".into()
                    } else {
                        "No local maximum nearby. Zoom in or drag across the signal.".into()
                    };
                    return Task::none();
                };
                // The weak-line estimator may place the apex a fraction
                // of a bin from a raw click. The sample index identifies it.
                let current = picks.lines();
                let existing = current
                    .iter()
                    .find(|p| p.index == apex.index)
                    .map(|p| p.ppm);
                lines.retain(|p| current.binary_search_by_key(&p.index, |q| q.index).is_err());
                if lines.is_empty() {
                    self.status =
                        "Already picked · select a row and press Delete to remove it".into();
                    self.hover = None;
                    self.selected = existing;
                    self.atom = existing.and_then(|p| self.linked_site(d, p, None));
                    self.cache.clear();
                    return self.reveal_row();
                }
                if lines.len() + d.peaks.len() > MAX_LINES {
                    self.status = format!(
                        "More than {MAX_LINES} peaks. Raise the threshold or narrow the range."
                    );
                    return Task::none();
                }
                selected = Some(lines[0].ppm);
                let mut message = if lines.len() == 1 {
                    format!("Picked {} ppm", d.line_shift(lines[0].ppm))
                } else {
                    format!("Added {} peaks", lines.len())
                };
                if lines.iter().any(|p| picks.weak(p)) {
                    message.push_str(" · check weak or unresolved lines");
                }
                if let Some(level) = cutoff {
                    message.push_str(&format!(
                        " · {:.3}–{:.3} ppm · threshold {:+.3}% of max",
                        a.max(b),
                        a.min(b),
                        level * picks.percent
                    ));
                }
                picks
                    .edits
                    .extend(lines.into_iter().map(|p| (p.index, Some(p))));
                message
            }
            Msg::RestoreOmitted(ppm) => {
                let Some(p) = d
                    .groups
                    .iter()
                    .filter_map(|g| picks.omission(g.interval_ppm))
                    .map(|missing| missing.peak)
                    .find(|p| p.ppm == ppm)
                else {
                    return Task::none();
                };
                if d.peaks.len() >= MAX_LINES {
                    self.status =
                        format!("Peak list full · remove a line first ({MAX_LINES} maximum)");
                    return Task::none();
                }
                // Remove just this deletion marker. An overflow detection has no
                // slot in the default list and becomes an explicit pick.
                if picks.edits.remove(&p.index).is_none() {
                    picks.edits.insert(p.index, Some(p));
                }
                selected = Some(p.ppm);
                format!(
                    "Added {} ppm to Peaks · Undo restores the previous list",
                    d.line_shift(ppm)
                )
            }
            Msg::DeletePeak(ppm) => {
                let Some(p) = picks.lines().into_iter().find(|p| p.ppm == ppm) else {
                    return Task::none();
                };
                if picks.automatic.iter().any(|x| x.index == p.index) {
                    picks.edits.insert(p.index, None);
                } else {
                    picks.edits.remove(&p.index);
                }
                format!("Removed {} ppm · Undo restores it", d.line_shift(ppm))
            }
            Msg::AutoPeaks => {
                if !picks.edited() {
                    return Task::none();
                }
                picks.edits.clear();
                "Automatic peaks and signals restored · Undo recovers edits".into()
            }
            Msg::ClearPeaks => {
                if d.peaks.is_empty() {
                    return Task::none();
                }
                picks.edits = picks.automatic.iter().map(|p| (p.index, None)).collect();
                "Peak list cleared · click an apex or drag at a threshold".into()
            }
            _ => unreachable!(),
        };
        self.checkpoint(match msg {
            Msg::DeletePeak(_) => "peak deletion",
            Msg::RestoreOmitted(_) => "omitted peak restoration",
            Msg::AutoPeaks => "automatic peak reset",
            Msg::ClearPeaks => "clear peaks",
            _ => "peak picking",
        });
        let d = &mut self.docs[self.active];
        let local_edit = matches!(
            msg,
            Msg::RestoreOmitted(_) | Msg::DeletePeak(_) | Msg::Plot(Action::Pick(..))
        );
        d.replace_picks(picks, local_edit, &mut self.status);
        if matches!(msg, Msg::RestoreOmitted(_)) && self.sheet == Sheet::Signals {
            selected = selected
                .and_then(|p| {
                    d.groups
                        .iter()
                        .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&p))
                })
                .map(|g| g.ppm);
        } else {
            self.sheet = Sheet::Peaks;
        }
        self.sheet_hidden = false;
        self.selected = selected;
        self.hover = None;
        self.atom = selected.and_then(|p| self.linked_site(&self.docs[self.active], p, None));
        self.cache.clear();
        self.reveal_row()
    }

    pub(super) fn edit_regions(&mut self, msg: Msg) -> Task<Msg> {
        let d = &self.docs[self.active];
        if d.spectrum.axes.len() != 1 {
            return Task::none();
        }
        if matches!(msg, Msg::ApplySignalRanges) {
            let indices = match d.matching_ranges() {
                Ok(indices) => indices,
                Err(reason) => {
                    self.status = reason.into();
                    return Task::none();
                }
            };
            let suspended = d.region_reference.is_some() && d.integral_scale().is_none();
            self.checkpoint("link to Signals");
            let d = &mut self.docs[self.active];
            d.reset_area();
            for (g, i) in d.groups.iter_mut().zip(indices) {
                let (hi, lo, area) = d.regions[i];
                g.interval_ppm = [lo, hi];
                g.area = area;
                if Some(i) == d.region_reference && !suspended {
                    d.area_basis = d.integral_basis;
                    d.area_reference = Some(g.ppm);
                    d.area_units = d.integral_units.unwrap_or(1);
                }
            }
            d.refresh_signal_checks();
            d.adjusted_signals = true;
            d.load_signal_ranges();
            self.sheet = Sheet::Signals;
            self.tool = Tool::Zoom;
            self.selected = self
                .selected
                .and_then(|v| d.range_target(v, Sheet::Signals));
            self.atom = self
                .selected
                .and_then(|v| self.linked_site(&self.docs[self.active], v, None));
            self.hover = None;
            self.status = if suspended {
                "Updated areas · unstable reference dropped, check ratios · Undo restores both"
            } else {
                "Updated Signals with edited ranges and calibration · Undo restores both"
            }
            .into();
            self.cache.clear();
            return self.reveal_row();
        }
        if matches!(msg, Msg::AutoIntegrals) {
            if d.groups.is_empty()
                || !d.custom_ranges && !d.adjusted_signals && self.sheet == Sheet::Integrals
            {
                return Task::none();
            }
            self.checkpoint("automatic integral reset");
            let d = &mut self.docs[self.active];
            let recompute = d.adjusted_signals && !d.custom_ranges;
            let notes = if recompute {
                let n = d.rebuild_groups(false);
                d.reset_area();
                n
            } else {
                Vec::new()
            };
            d.load_signal_ranges();
            self.selected = d.region_reference.map(|i| {
                let (hi, lo, _) = d.regions[i];
                (hi + lo) * 0.5
            });
            self.atom = None;
            self.hover = None;
            self.assign_mode = false;
            self.sheet = Sheet::Integrals;
            self.tool = Tool::Integrate;
            self.sheet_hidden = false;
            let mut status = if recompute {
                "Automatic ranges and area ratios restored".to_owned()
            } else {
                "Linked to Signals · Undo restores custom ranges".to_owned()
            };
            for note in notes {
                if note != "manual grouping reset" {
                    status.push_str(" · ");
                    status.push_str(&note);
                }
            }
            self.status = status;
            self.cache.clear();
            return self.reveal_row();
        }
        let custom = d.custom_ranges || !matches!(msg, Msg::Units(_) | Msg::RegionReference(_));
        let mut regions = d.regions.clone();
        let mut reference = d.region_reference;
        let mut units = d.integral_units;
        let mut basis = d.integral_basis;
        let mut focus = None;
        let axis = &d.spectrum.axes[0];
        let interval = |hi, lo| (hi, lo, process::integrate(&d.spectrum, hi, lo));
        let edit = match &msg {
            Msg::Plot(Action::Resize(..)) => "integral boundary change",
            Msg::Plot(Action::Split(..)) => "integral split",
            Msg::RemoveRegion(_) => "integral deletion",
            Msg::RegionReference(_) => "integral reference",
            Msg::Units(_) => "integral calibration",
            Msg::Clear => "clear integrals",
            _ => "new integral",
        };
        let mut qnmr_clear_span: Option<(f64, f64)> = None;
        let mut qnmr_clear_all = false;
        self.status = match msg {
            Msg::Plot(action @ (Action::Integrate(a, b) | Action::Resize(_, a, b))) => {
                let (hi, lo) = (
                    a.max(b).min(axis.ppm(0)),
                    a.min(b).max(axis.ppm(axis.points - 1)),
                );
                if hi - lo < axis.step_ppm() {
                    self.status = "Drag over at least one digital interval.".into();
                    return Task::none();
                }
                let index = match action {
                    Action::Resize(i, ..) if i < regions.len() => i,
                    Action::Integrate(..) => regions.len(),
                    _ => return Task::none(),
                };
                // Splitting creates an exactly shared boundary. Move that
                // boundary on both sides so no area vanishes or counts twice.
                if let Some(&(old_hi, old_lo, _)) = regions.get(index) {
                    for (i, neighbor) in regions.iter_mut().enumerate() {
                        if i == index {
                            continue;
                        }
                        if neighbor.1 == old_hi && hi != old_hi {
                            *neighbor = interval(neighbor.0, hi);
                        } else if neighbor.0 == old_lo && lo != old_lo {
                            *neighbor = interval(lo, neighbor.1);
                        }
                    }
                }
                if regions.iter().enumerate().any(|(i, &(a, b, _))| {
                    i != index && (a - b < axis.step_ppm() || hi > b && lo < a)
                }) {
                    self.status =
                        "Ranges would overlap. Drag an edge or Shift-click inside to split.".into();
                    return Task::none();
                }
                let r = interval(hi, lo);
                if index == regions.len() {
                    if regions.is_empty() && r.2 != 0. {
                        reference = Some(0);
                    }
                    regions.push(r);
                } else if regions[index] == r {
                    return Task::none();
                } else {
                    regions[index] = r;
                }
                focus = Some(index);
                if let Some(r) = reference
                    && regions[r].2 == 0.
                {
                    reference = None;
                    units = None;
                    "Zero reference area. Choose a different reference.".into()
                } else if let Some(anchor) = d.integral_basis.anchor()
                    && let Some(r) = reference
                    && let (new_hi, new_lo, new_area) = regions[r]
                    && let Some(&(old_hi, old_lo, _)) = d.regions.get(r)
                    && (d
                        .peaks
                        .iter()
                        .any(|p| (old_lo..=old_hi).contains(p) != (new_lo..=new_hi).contains(p))
                        || (anchor - new_area).abs() > 0.15 * anchor.abs())
                {
                    units = None;
                    "Reference changed · confirm its count again. Showing area ratios.".into()
                } else {
                    format!(
                        "Region {} · {hi:.4}–{lo:.4} ppm · {:.2} Hz",
                        index + 1,
                        (hi - lo) * axis.frequency_mhz
                    )
                }
            }
            Msg::Plot(Action::Split(ppm)) => {
                let Some(i) = d.region_at(ppm) else {
                    self.status = "Click inside an integral to split it.".into();
                    return Task::none();
                };
                let (a, b, _) = regions[i];
                if (a - ppm).min(ppm - b) < axis.step_ppm() {
                    self.status = "Split inside a region, away from its edges.".into();
                    return Task::none();
                }
                qnmr_clear_span = Some((a, b));
                regions[i] = interval(a, ppm);
                regions.insert(i + 1, interval(ppm, b));
                focus = Some(i);
                if Some(i) == reference {
                    units = None;
                    "Reference split · set a new count if known".into()
                } else {
                    reference = reference.map(|r| r + usize::from(i < r));
                    format!("Split at {ppm:.4} ppm")
                }
            }
            Msg::RemoveRegion(i) if i < regions.len() => {
                let (a, b, _) = regions.remove(i);
                qnmr_clear_span = Some((a, b));
                if Some(i) == reference {
                    reference = None;
                    units = None;
                    "Reference removed · select a new reference for ratios".into()
                } else {
                    reference = reference.map(|r| r - usize::from(i < r));
                    "Region removed · Undo restores it".into()
                }
            }
            Msg::RegionReference(i)
                if i < regions.len()
                    && Some(i) != reference
                    && regions[i].2 != 0.
                    && (custom || regions[i].2 > 0.) =>
            {
                reference = Some(i);
                units = None;
                focus = Some(i);
                format!(
                    "Region {} is the new reference · set its count if known",
                    i + 1
                )
            }
            Msg::Units(n) => {
                let Some(reference) = reference else {
                    return Task::none();
                };
                let choice = (n > 0).then_some(n);
                if choice == units {
                    return Task::none();
                }
                units = choice;
                basis = AreaBasis::Manual(regions[reference].2);
                focus = Some(reference);
                String::new()
            }
            Msg::Clear if !regions.is_empty() => {
                qnmr_clear_all = true;
                regions.clear();
                reference = None;
                units = None;
                "Draw custom ranges · Undo restores the previous set".into()
            }
            _ => return Task::none(),
        };
        self.checkpoint(edit);
        let d = &mut self.docs[self.active];
        let mut qnmr_cleared = false;
        if qnmr_clear_all {
            if d.qnmr.std_ppm.is_some() || !d.qnmr.analyte_signals.is_empty() {
                d.qnmr.std_ppm = None;
                d.qnmr.analyte_signals.clear();
                qnmr_cleared = true;
            }
        } else if let Some((a, b)) = qnmr_clear_span {
            qnmr_cleared = d.clear_qnmr_bindings_in(a, b);
        }
        if qnmr_cleared {
            if !self.status.is_empty() {
                self.status.push_str(" · ");
            }
            self.status.push_str("qNMR binding cleared");
        }
        d.custom_ranges = custom;
        d.integral_basis = if units.is_some() {
            basis
        } else {
            AreaBasis::Ratio
        };
        if !custom && let Some(reference) = reference {
            d.area_reference = Some(d.groups[reference].ppm);
            d.area_units = units.unwrap_or(1);
            d.area_basis = d.integral_basis;
        }
        if self.tool == Tool::Split || regions.is_empty() {
            self.tool = Tool::Integrate;
        }
        if d.regions != regions {
            d.line_review = None;
        }
        d.regions = regions;
        d.refresh_region_checks();
        d.region_reference = reference;
        d.integral_units = units;
        if let Some(i) = focus
            && d.cuts_with_signal(i).next().is_some()
        {
            self.status
                .push_str(" · Signal at shared edge. Review overlap.");
        } else if focus.is_some_and(|i| d.split_multiplet(i)) {
            self.status
                .push_str(" · Shared cut divides one observed multiplet.");
        } else if let Some(note) = focus.and_then(|i| d.region_issue(i)) {
            self.status.push_str(&format!(" · {note}"));
        }
        self.selected = focus.map(|i| (d.regions[i].0 + d.regions[i].1) * 0.5);
        self.atom = None;
        self.hover = None;
        self.sheet = Sheet::Integrals;
        self.sheet_hidden = false;
        self.cache.clear();
        self.reveal_row()
    }

    pub(super) fn edit_signals(&mut self, msg: Msg) -> Task<Msg> {
        let Some(d) = self.docs.get(self.active) else {
            return Task::none();
        };
        if d.spectrum.axes.len() != 1 {
            return Task::none();
        }
        let tol = d.annotation_tol();
        match msg {
            Msg::ToggleMultipletEditor => {
                self.edit_multiplet = !self.edit_multiplet;
                Task::none()
            }
            Msg::EditMultipletJ(ppm, text) => {
                self.j_draft = Some((ppm, text));
                Task::none()
            }
            Msg::TagSignal(ppm, tag) => {
                let anchor = d
                    .groups
                    .iter()
                    .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&ppm))
                    .map_or(ppm, |g| g.ppm);
                let current = d.signal_tag(anchor);
                if current == tag {
                    return Task::none();
                }
                self.checkpoint("signal tag");
                let d = &mut self.docs[self.active];
                d.signal_tags.retain(|&(p, _)| (p - anchor).abs() > tol);
                if let Some(t) = tag {
                    d.signal_tags.push((anchor, t));
                    let before_manual = d.manual_assignments.len();
                    d.manual_assignments.retain(|m| {
                        !(m.indirect_ppm.is_none()
                            && ((m.ppm - anchor).abs() <= tol
                                || d.groups.iter().any(|g| {
                                    (g.ppm - anchor).abs() <= tol
                                        && (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&m.ppm)
                                })))
                    });
                    let cleared_manual = d.manual_assignments.len() < before_manual;
                    let mut notes = Vec::new();
                    if d.area_reference.is_some_and(|r| (r - anchor).abs() <= tol) {
                        d.reset_area();
                        notes.push("removed from area reference");
                    }
                    if cleared_manual {
                        notes.push("manual assignment cleared");
                    }
                    if notes.is_empty() {
                        self.status = format!("Tagged {:.3} ppm as {}", anchor, t.label());
                    } else {
                        self.status = format!(
                            "Tagged {:.3} ppm as {} · {}",
                            anchor,
                            t.label(),
                            notes.join(" · ")
                        );
                    }
                    if self.assign_mode
                        && self
                            .selected
                            .is_some_and(|s| (d.manual_anchor_1d(s) - anchor).abs() <= tol)
                    {
                        self.assign_mode = false;
                    }
                } else {
                    self.status = format!("Cleared tag at {:.3} ppm", anchor);
                }
                if !d.custom_ranges && !d.regions.is_empty() {
                    d.load_signal_ranges();
                }
                self.cache.clear();
                Task::none()
            }
            Msg::SetMultipletLabel(ppm, label) => {
                let Some(anchor) = d.group(ppm).map(|g| g.ppm) else {
                    return Task::none();
                };
                let existing = d.multiplet_override(anchor).and_then(|o| o.label.clone());
                let next = if existing == label { None } else { label };
                if existing == next {
                    return Task::none();
                }
                self.checkpoint("multiplet label");
                let d = &mut self.docs[self.active];
                if let Some(ov) = d
                    .multiplet_overrides
                    .iter_mut()
                    .find(|o| (o.ppm - anchor).abs() <= tol)
                {
                    ov.ppm = anchor;
                    ov.label = next.clone();
                } else if let Some(lbl) = next.clone() {
                    d.multiplet_overrides.push(MultipletOverride {
                        ppm: anchor,
                        label: Some(lbl),
                        j_hz: Vec::new(),
                    });
                }
                d.multiplet_overrides.retain(|o| !o.is_empty());
                self.status = match next {
                    Some(lbl) => format!("Set multiplet at {:.3} ppm to {lbl}", anchor),
                    None => format!("Restored automatic multiplet label at {:.3} ppm", anchor),
                };
                self.cache.clear();
                Task::none()
            }
            Msg::ApplyMultipletJ(ppm) => {
                let Some(anchor) = d.group(ppm).map(|g| g.ppm) else {
                    return Task::none();
                };
                let Some(raw) = self
                    .j_draft
                    .as_ref()
                    .filter(|(p, _)| (*p - anchor).abs() <= tol)
                    .map(|(_, text)| text.clone())
                else {
                    return Task::none();
                };
                let parsed = match MultipletOverride::parse_j_list(&raw) {
                    Ok(v) => v,
                    Err(e) => {
                        self.status = e;
                        return Task::none();
                    }
                };
                let existing_j = d
                    .multiplet_override(anchor)
                    .map(|o| o.j_hz.as_slice())
                    .unwrap_or(&[]);
                if existing_j == parsed.as_slice() {
                    self.j_draft = None;
                    return Task::none();
                }
                self.checkpoint("multiplet J");
                let d = &mut self.docs[self.active];
                if let Some(ov) = d
                    .multiplet_overrides
                    .iter_mut()
                    .find(|o| (o.ppm - anchor).abs() <= tol)
                {
                    ov.ppm = anchor;
                    ov.j_hz = parsed.clone();
                } else if !parsed.is_empty() {
                    d.multiplet_overrides.push(MultipletOverride {
                        ppm: anchor,
                        label: None,
                        j_hz: parsed.clone(),
                    });
                }
                d.multiplet_overrides.retain(|o| !o.is_empty());
                self.j_draft = None;
                self.status = if parsed.is_empty() {
                    format!("Restored automatic J at {:.3} ppm", anchor)
                } else {
                    let list = parsed
                        .iter()
                        .map(|j| format!("{j:.2}"))
                        .collect::<Vec<_>>()
                        .join(", ");
                    format!("Set J at {:.3} ppm to {list} Hz", anchor)
                };
                self.cache.clear();
                Task::none()
            }
            Msg::SplitSignal(p) | Msg::SplitSignalAt(p) => {
                let (ppm, chosen) = if matches!(msg, Msg::SplitSignalAt(_)) {
                    let Some(cut) = d.signal_cut_at(p) else {
                        self.status = "Click between two picked lines in the same signal.".into();
                        return Task::none();
                    };
                    (d.manual_anchor_1d(p), Some(cut))
                } else {
                    (p, None)
                };
                let Some(i) = d.groups.iter().position(|g| g.ppm == ppm) else {
                    return Task::none();
                };
                let [lo, hi] = d.groups[i].interval_ppm;
                let members = windows::members(&d.peaks, [lo, hi]);
                if members.len() < 2 {
                    self.status = "Need at least two picked lines to split this signal.".into();
                    return Task::none();
                }
                let cut = chosen.unwrap_or_else(|| d.split_valley_cut(members, lo, hi));
                let high = d.build_subset_multiplet(cut, hi);
                let low = d.build_subset_multiplet(lo, cut);
                let inherited_tag = d.signal_tag(ppm);
                self.checkpoint("split multiplet");
                let d = &mut self.docs[self.active];
                let old_ppm = d.groups[i].ppm;
                d.groups.splice(i..=i, [high.clone(), low.clone()]);
                d.adjusted_signals = true;
                d.signal_tags.retain(|&(p, _)| (p - old_ppm).abs() > tol);
                if let Some(tag) = inherited_tag {
                    d.signal_tags.push((high.ppm, tag));
                    d.signal_tags.push((low.ppm, tag));
                }
                d.multiplet_overrides
                    .retain(|o| (o.ppm - old_ppm).abs() > tol);
                let mut dropped_manual = false;
                d.manual_assignments.retain(|m| {
                    if m.indirect_ppm.is_none() && (m.ppm - old_ppm).abs() <= tol {
                        dropped_manual = true;
                        false
                    } else {
                        true
                    }
                });
                let mut ref_cleared = false;
                if d.area_reference.is_some_and(|r| (r - old_ppm).abs() <= tol) {
                    d.reset_area();
                    ref_cleared = true;
                }
                let qnmr_cleared = !d.custom_ranges && d.clear_qnmr_bindings_in(lo, hi);
                d.refresh_signal_checks();
                if !d.custom_ranges && !d.regions.is_empty() {
                    d.load_signal_ranges();
                }
                self.selected = Some(high.ppm);
                self.atom = None;
                self.hover = None;
                self.j_draft = None;
                let mut status = match (ref_cleared, dropped_manual) {
                    (true, true) => {
                        format!(
                            "Split signal at {cut:.4} ppm · area reference and manual assignment cleared"
                        )
                    }
                    (true, false) => {
                        format!("Split signal at {cut:.4} ppm · area reference cleared")
                    }
                    (false, true) => {
                        format!(
                            "Split signal at {cut:.4} ppm · manual assignment cleared, re-assign split halves"
                        )
                    }
                    (false, false) => {
                        format!("Split signal at {cut:.4} ppm · Undo restores the original")
                    }
                };
                if qnmr_cleared {
                    status.push_str(" · qNMR binding cleared");
                }
                self.status = status;
                self.cache.clear();
                self.reveal_row()
            }
            Msg::MergeNextSignal(ppm) => {
                if d.merge_next_target(ppm).is_none() {
                    return Task::none();
                }
                let Some(i) = d.groups.iter().position(|g| g.ppm == ppm) else {
                    return Task::none();
                };
                let lo = d.groups[i].interval_ppm[0].min(d.groups[i + 1].interval_ppm[0]);
                let hi = d.groups[i].interval_ppm[1].max(d.groups[i + 1].interval_ppm[1]);
                let merged = d.build_subset_multiplet(lo, hi);
                let tag0 = d.signal_tag(d.groups[i].ppm);
                let tag1 = d.signal_tag(d.groups[i + 1].ppm);
                let shared_tag = tag0.filter(|&t| Some(t) == tag1);
                self.checkpoint("merge multiplets");
                let d = &mut self.docs[self.active];
                let p0 = d.groups[i].ppm;
                let p1 = d.groups[i + 1].ppm;
                d.groups.splice(i..=i + 1, [merged.clone()]);
                d.adjusted_signals = true;
                d.signal_tags
                    .retain(|&(p, _)| (p - p0).abs() > tol && (p - p1).abs() > tol);
                if let Some(tag) = shared_tag {
                    d.signal_tags.push((merged.ppm, tag));
                }
                d.multiplet_overrides
                    .retain(|o| (o.ppm - p0).abs() > tol && (o.ppm - p1).abs() > tol);
                let mut merged_manual: Vec<ManualAssignment> = Vec::new();
                let mut collapsed_pair = false;
                for m in &d.manual_assignments {
                    let mut next = m.clone();
                    if next.indirect_ppm.is_none()
                        && ((next.ppm - p0).abs() <= tol || (next.ppm - p1).abs() <= tol)
                    {
                        next.ppm = merged.ppm;
                    }
                    if !merged_manual.iter().any(|existing| {
                        existing.atom_id == next.atom_id
                            && existing.indirect_ppm == next.indirect_ppm
                            && (existing.ppm - next.ppm).abs() <= tol
                    }) {
                        merged_manual.push(next);
                    } else if next.indirect_ppm.is_none() {
                        collapsed_pair = true;
                    }
                }
                d.manual_assignments = merged_manual;
                let mut ref_cleared = false;
                if d.area_reference
                    .is_some_and(|r| (r - p0).abs() <= tol || (r - p1).abs() <= tol)
                {
                    d.reset_area();
                    ref_cleared = true;
                }
                let qnmr_cleared = !d.custom_ranges && d.clear_qnmr_bindings_in(lo, hi);
                d.refresh_signal_checks();
                if !d.custom_ranges && !d.regions.is_empty() {
                    d.load_signal_ranges();
                }
                self.selected = Some(merged.ppm);
                self.atom = None;
                self.hover = None;
                self.j_draft = None;
                let mut status = if ref_cleared {
                    format!(
                        "Merged signals into {:.3} ppm ({:.2}–{:.2} ppm) · area reference cleared{}",
                        merged.ppm,
                        hi,
                        lo,
                        if collapsed_pair {
                            " · diastereotopic pair collapsed"
                        } else {
                            ""
                        }
                    )
                } else if collapsed_pair {
                    format!(
                        "Merged signals into {:.3} ppm ({:.2}–{:.2} ppm) · diastereotopic pair collapsed",
                        merged.ppm, hi, lo
                    )
                } else {
                    format!(
                        "Merged signals into {:.3} ppm ({:.2}–{:.2} ppm)",
                        merged.ppm, hi, lo
                    )
                };
                if qnmr_cleared {
                    status.push_str(" · qNMR binding cleared");
                }
                self.status = status;
                self.cache.clear();
                self.reveal_row()
            }
            Msg::ResetSignalGrouping => {
                if !d.adjusted_signals {
                    return Task::none();
                }
                let old_ref = d
                    .area_reference
                    .and_then(|r| d.groups.iter().find(|g| g.ppm == r && g.area > 0.).cloned());
                let pinned = d.area_reference.is_some() || d.area_calibrated();
                self.checkpoint("reset signal grouping");
                let d = &mut self.docs[self.active];
                d.adjusted_signals = false;
                let notes = d.rebuild_groups(false);
                let mut ref_reset = false;
                if pinned
                    && let Some(old) = old_ref
                    && !d.groups.iter().any(|g| {
                        g.ppm == old.ppm && g.interval_ppm == old.interval_ppm && g.area > 0.
                    })
                {
                    d.reset_area();
                    ref_reset = true;
                }
                if !d.custom_ranges && !d.regions.is_empty() {
                    d.load_signal_ranges();
                }
                self.selected = d.initial_signal();
                self.atom = None;
                self.hover = None;
                self.j_draft = None;
                let mut status = "Automatic signal grouping restored".to_owned();
                if ref_reset {
                    status.push_str(" · signal reference changed, back to area ratios");
                }
                for note in notes {
                    if note != "manual grouping reset" {
                        status.push_str(" · ");
                        status.push_str(&note);
                    }
                }
                self.status = status;
                self.cache.clear();
                self.reveal_row()
            }
            _ => Task::none(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::work::{Msg, Sheet, Workspace};
    use renmr::{Axis, C, Dataset};
    use std::f64::consts::{PI, TAU};

    fn separated_groups() -> Workspace {
        let axis = Axis {
            points: 4096,
            nucleus: "1H".into(),
            frequency_mhz: 500.,
            width_hz: 512.,
            ..Default::default()
        };
        let trace = Dataset {
            data: (0..axis.points)
                .map(|i| {
                    let x = axis.ppm(i) * axis.frequency_mhz;
                    let line = |hz: f64| 1. / (1. + (2. * (x - hz)).powi(2));
                    C::from(line(120.) + 0.5 * line(-80.) + 0.5 * line(-86.))
                })
                .collect(),
            axes: vec![axis],
            processed: true,
            ..Default::default()
        };
        let mut w = Workspace::default();
        w.docs.push(
            Document::new("Tail".into(), Arc::new(trace), process::Options::default()).unwrap(),
        );
        w.select(0);
        let _ = w.update(Msg::ClearPeaks);
        let _ = w.update(Msg::Plot(Action::Pick(0.3, -0.3, Some(0.2))));
        assert_eq!(w.docs[0].peaks.len(), 3);
        assert_eq!(w.docs[0].groups[1].label, "d");
        w
    }

    #[test]
    fn quiet_valley_marks_both_parts_but_not_a_cut_between_signals() {
        let mut w = separated_groups();
        let _ = w.update(Msg::Integration);
        let _ = w.update(Msg::RegionReference(0));
        let _ = w.update(Msg::Units(3));
        let group = w.docs[0].groups[1].clone();
        let _ = w.update(Msg::Plot(Action::Split(group.ppm)));
        let d = &w.docs[0];
        assert!(d.cuts_with_signal(1).next().is_none());
        assert!(!d.split_multiplet(0));
        assert!(d.split_multiplet(1) && d.split_multiplet(2));
        assert!((d.regions[1].2 + d.regions[2].2 - group.area).abs() < 1e-12);
        assert_eq!(d.integral_units, Some(3));
        let report =
            |w: &Workspace| String::from_utf8(crate::export::workspace_report(w).1).unwrap();
        let text = report(&w);
        assert_eq!(text.matches("Partial multiplet").count(), 2);
        let _ = w.update(Msg::CompareIntegral);
        assert_eq!(report(&w), text);
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].regions.len(), 2);
        let _ = w.update(Msg::Redo);
        assert_eq!(report(&w), text);

        // Crossing a lobe still triggers the separate measured-edge check.
        let (hi, _, _) = w.docs[0].regions[1];
        let cut = w.docs[0].peaks[1] - 0.0003;
        let _ = w.update(Msg::Plot(Action::Resize(1, hi, cut)));
        let d = &w.docs[0];
        assert!(d.cuts_with_signal(1).any(|x| x == cut));
        assert!(d.split_multiplet(1) && d.split_multiplet(2));
        let _ = w.update(Msg::Clear);
        let _ = w.update(Msg::Plot(Action::Integrate(0.3, -0.3)));
        let _ = w.update(Msg::Plot(Action::Split(0.)));
        assert!(!w.docs[0].split_multiplet(0));
        assert!(!w.docs[0].split_multiplet(1));
    }

    #[test]
    fn sign_reversing_reference_withholds_the_scale_but_keeps_negative_dept_areas() {
        let axis = Axis {
            nucleus: "13C".into(),
            points: 512,
            frequency_mhz: 100.,
            width_hz: 512.,
            ..Default::default()
        };
        let ppm = |i| axis.ppm(i);
        let (hi, lo, a, b) = (ppm(64), ppm(128), ppm(240), ppm(272));
        let mut data = vec![C::default(); 512];
        for y in &mut data[64..=128] {
            *y = C::from(1.);
        }
        data[96] = C::from(0.5);
        data[256] = C::from(-2.);
        let trace = Dataset {
            data,
            axes: vec![axis],
            processed: true,
            experiment: "DEPT135".into(),
            ..Default::default()
        };
        let mut w = Workspace::default();
        w.docs.push(
            Document::new("DEPT".into(), Arc::new(trace), process::Options::default()).unwrap(),
        );
        w.select(0);
        let _ = w.update(Msg::Plot(Action::Integrate(hi, lo)));
        let area = w.docs[0].regions[0].2;
        assert!(area > 0.);
        assert!(w.docs[0].region_checks[0].unwrap().review.sign_changed());
        assert_eq!(w.docs[0].relative_integral(0), None);
        let _ = w.update(Msg::Units(3));
        let _ = w.update(Msg::Plot(Action::Integrate(a, b)));
        let d = &w.docs[0];
        assert_eq!(d.region_reference, Some(0));
        assert_eq!(d.integral_units, Some(3));
        assert_eq!(d.regions[0].2, area);
        assert_eq!(d.relative_integral(1), None);
        let text = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(text.contains("Relative areas withheld"));
        let _ = w.update(Msg::RegionReference(1));
        assert_eq!(w.docs[0].relative_integral(1), Some(-1.));
        let _ = w.update(Msg::Units(2));
        assert_eq!(w.docs[0].relative_integral(1), Some(-2.));
        let _ = w.update(Msg::Restore);
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].integral_scale(), None);
        assert_eq!(w.docs[0].integral_units, Some(3));
    }

    #[test]
    fn deleting_a_doublet_line_only_remeasures_its_own_signal() {
        let mut w = separated_groups();
        let before = w.docs[0].groups.clone();
        let ppms = w.docs[0].peaks.clone();
        let _ = w.update(Msg::DeletePeak(ppms[1]));
        let d = &w.docs[0];
        let full = spin::multiplets_from_peaks(&d.spectrum, &d.picks.lines());
        assert_ne!(full[0].interval_ppm, before[0].interval_ppm);
        assert_eq!(d.groups[0].interval_ppm, before[0].interval_ppm);
        assert_eq!(d.groups[0].area, before[0].area);
        assert_eq!(d.groups[1].label, "s");
        assert_eq!(d.groups[1].interval_ppm, full[1].interval_ppm);
        assert_eq!(d.groups[1].area, full[1].area);
        assert!(d.adjusted_signals);
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].peaks, ppms);
        assert_eq!(w.docs[0].groups[1].area, before[1].area);
        let _ = w.update(Msg::Redo);
        assert_eq!(w.docs[0].groups[0].area, before[0].area);
        assert_eq!(w.docs[0].groups[1].area, full[1].area);
        let _ = w.update(Msg::Integration);
        let _ = w.update(Msg::AutoIntegrals);
        assert_eq!(w.docs[0].groups[0].area, full[0].area);
        assert!(!w.docs[0].adjusted_signals);
    }

    #[test]
    fn suspended_reference_cannot_transfer_to_signals() {
        let mut w = separated_groups();
        let _ = w.update(Msg::Integration);
        let _ = w.update(Msg::RegionReference(0));
        let (hi, lo, _) = w.docs[0].regions[0];
        let _ = w.update(Msg::Plot(Action::Resize(0, hi + 0.003, lo)));
        assert!(w.docs[0].matching_ranges().is_ok());
        let reference = &mut w.docs[0].region_checks[0].as_mut().unwrap().review;
        reference.above_line = -reference.area;
        let _ = w.update(Msg::ApplySignalRanges);
        assert!(!w.docs[0].custom_ranges);
        assert!(w.docs[0].adjusted_signals);
        assert!(w.docs[0].area_reference.is_none());
        assert!(!w.docs[0].area_calibrated());
        assert!(w.status.contains("unstable reference"));
    }

    #[test]
    fn unrelated_applied_ranges_keep_their_calibration() {
        let mut w = separated_groups();
        let ppm = w.docs[0].peaks[1];
        let _ = w.update(Msg::Integration);
        let (hi, lo, _) = w.docs[0].regions[0];
        let _ = w.update(Msg::RegionReference(0));
        let _ = w.update(Msg::Units(3));
        let _ = w.update(Msg::Plot(Action::Resize(0, hi + 0.003, lo)));
        let draft = w.docs[0].regions.clone();
        let _ = w.update(Msg::DeletePeak(ppm));
        assert_eq!(w.docs[0].regions, draft);
        let _ = w.update(Msg::Restore);
        let _ = w.update(Msg::ApplySignalRanges);
        let _ = w.update(Msg::DeletePeak(ppm));
        let d = &w.docs[0];
        assert_eq!(d.groups[0].area, draft[0].2);
        assert_eq!(d.area_reference, Some(d.groups[0].ppm));
        assert_eq!(d.integral_units, Some(3));
        assert_eq!(d.regions[1].2, d.groups[1].area);
        let _ = w.update(Msg::AutoPeaks);
        assert!(!w.docs[0].adjusted_signals);
        assert!(!w.docs[0].area_calibrated());
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].groups[0].area, draft[0].2);
        assert_eq!(w.docs[0].integral_units, Some(3));
    }

    #[test]
    fn removal_from_the_reference_does_not_transfer_a_confirmed_count() {
        let mut w = separated_groups();
        let ppm = w.docs[0].peaks[1];
        let _ = w.update(Msg::Integration);
        let _ = w.update(Msg::RegionReference(1));
        let _ = w.update(Msg::Units(3));
        assert!(w.docs[0].area_calibrated());
        let _ = w.update(Msg::DeletePeak(ppm));
        let d = &w.docs[0];
        assert_eq!(d.area_reference, None);
        assert_eq!(d.integral_units, None);
        assert!(!d.area_calibrated());
        assert!(w.status.contains("signal reference changed"));
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].integral_units, Some(3));
    }

    #[test]
    fn missing_auto_line_inside_a_signal_is_restorable_and_undoable() {
        let mut w = separated_groups();
        let data = w.docs[0].spectrum.clone();
        let before = w.docs[0].groups.clone();
        let missing = w.docs[0].peaks[1];
        let _ = w.update(Msg::DeletePeak(missing));
        let d = &w.docs[0];
        let interval = d.groups[1].interval_ppm;
        let area = d.groups[1].area;
        let omitted = d.picks.omission(interval).unwrap();
        assert_eq!(omitted.peak.ppm, missing);
        assert_eq!(omitted.count, 1);
        assert_eq!(area, process::integrate(&data, interval[0], interval[1]));
        assert!(d.picks.omission(d.groups[0].interval_ppm).is_none());
        assert_eq!(d.groups[0].area, before[0].area);
        let _ = w.update(Msg::RestoreOmitted(omitted.peak.ppm));
        let d = &w.docs[0];
        assert!(d.picks.omission(d.groups[1].interval_ppm).is_none());
        assert_eq!(d.groups[1].label, "d");
        assert_eq!(d.groups[1].area, before[1].area);
        assert!(Arc::ptr_eq(&data, &d.spectrum));
        let _ = w.update(Msg::RestoreOmitted(missing));
        let _ = w.update(Msg::Restore);
        let d = &w.docs[0];
        assert_eq!(d.groups[1].area, area);
        assert!(d.picks.omission(interval).is_some());
        let _ = w.update(Msg::Redo);
        assert_eq!(w.docs[0].groups[1].label, "d");
    }

    #[test]
    fn omissions_follow_applied_bounds_and_same_sample_replacements() {
        let mut w = separated_groups();
        let ppm = w.docs[0].peaks[1];
        let _ = w.update(Msg::DeletePeak(ppm));
        let _ = w.update(Msg::Integration);
        let d = &w.docs[0];
        let (hi, lo, _) = d.regions[1];
        let removed = d.picks.omission([lo, hi]).unwrap().peak;
        let step = d.spectrum.axes[0].step_ppm();
        let mut picks = d.picks.clone();
        picks.edits.insert(
            removed.index,
            Some(Peak {
                ppm: ppm + 0.4 * step,
                ..removed
            }),
        );
        assert!(picks.omission([lo, hi]).is_none());
        assert!(d.picks.omission([lo, ppm]).is_some());
        let _ = w.update(Msg::Plot(Action::Resize(1, ppm - step, lo)));
        let _ = w.update(Msg::ApplySignalRanges);
        let d = &w.docs[0];
        assert!(d.picks.omission(d.groups[1].interval_ppm).is_none());
        let _ = w.update(Msg::RestoreOmitted(ppm));
        assert_eq!(w.docs[0].peaks.len(), 2);
        let _ = w.update(Msg::Restore);
        assert!(w.docs[0].picks.omission([lo, hi]).is_some());
    }

    #[test]
    fn overflow_is_distinct_from_a_deletion_and_cannot_exceed_the_peak_limit() {
        let mut trace = Dataset {
            axes: vec![Axis {
                nucleus: "1H".into(),
                points: 8192,
                width_hz: 8192.,
                frequency_mhz: 500.,
                ..Default::default()
            }],
            data: vec![C::default(); 8192],
            processed: true,
            ..Default::default()
        };
        for i in 0..MAX_LINES {
            trace.data[100 + i * 8] = C::from(if i == 250 { 0.4 } else { 1. });
        }
        trace.data[6750] = C::from(1.);
        let mut w = Workspace::default();
        w.docs.push(
            Document::new(
                "Capped".into(),
                Arc::new(trace),
                process::Options::default(),
            )
            .unwrap(),
        );
        w.select(0);
        let d = &w.docs[0];
        assert_eq!(d.picks.total, MAX_LINES + 1);
        assert!(!d.picks.edited());
        assert!(d.picks.missing_notice().is_none());
        let missing = d.picks.omission(d.groups[0].interval_ppm).unwrap();
        assert_eq!((missing.capped, missing.count), (1, 1));
        let remove = *d.peaks.last().unwrap();
        let _ = w.update(Msg::RestoreOmitted(missing.peak.ppm));
        assert!(w.status.contains("full"));
        assert_eq!(w.docs[0].peaks.len(), MAX_LINES);
        let _ = w.update(Msg::DeletePeak(remove));
        let _ = w.update(Msg::RestoreOmitted(missing.peak.ppm));
        let d = &w.docs[0];
        assert_eq!(d.peaks.len(), MAX_LINES);
        assert!(d.peaks.contains(&missing.peak.ppm));
        assert!(d.picks.omission(d.groups[0].interval_ppm).is_none());
    }

    #[test]
    fn the_report_does_not_promote_two_remaining_lines_to_a_complete_doublet() {
        let mut trace = Dataset {
            axes: vec![Axis {
                nucleus: "1H".into(),
                points: 4096,
                width_hz: 512.,
                frequency_mhz: 500.,
                ..Default::default()
            }],
            data: vec![C::default(); 4096],
            processed: true,
            ..Default::default()
        };
        for i in [1498, 1530, 1562] {
            trace.data[i] = C::from(1.);
        }
        let mut w = Workspace::default();
        w.docs.push(
            Document::new("Trio".into(), Arc::new(trace), process::Options::default()).unwrap(),
        );
        w.select(0);
        let middle = w.docs[0].peaks[1];
        let _ = w.update(Msg::DeletePeak(middle));
        let d = &w.docs[0];
        assert!((d.groups[0].j_hz.unwrap() - 8.).abs() < 1e-8);
        let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(report.contains("\tIncomplete\t—\t"));
        assert!(report.contains("1 auto line omitted at"));
        assert!(!report.contains("\td\t8.000\t"));
    }

    #[test]
    fn one_line_estimate_is_optional_and_bound_to_the_reviewed_data() {
        let axis = Axis {
            points: 4096,
            nucleus: "1H".into(),
            frequency_mhz: 500.,
            width_hz: 512.,
            center_ppm: 3.,
            ..Default::default()
        };
        let raw = Dataset {
            data: (0..axis.points)
                .map(|i| {
                    let hz = (axis.ppm(i) - 3.) * axis.frequency_mhz;
                    C::from(1. / (1. + 4. * hz * hz) + 0.01 + 0.0005 * (i as f64 * 1.3).sin())
                })
                .collect(),
            axes: vec![axis],
            processed: true,
            ..Default::default()
        };
        let mut w = Workspace::default();
        w.docs.push(
            Document::new(
                "weak".into(),
                Arc::new(raw),
                process::Options {
                    baseline: false,
                    auto_phase: false,
                    ..Default::default()
                },
            )
            .unwrap(),
        );
        w.select(0);
        let report =
            |w: &Workspace| String::from_utf8(crate::export::workspace_report(w).1).unwrap();
        let _ = w.update(Msg::Integration);
        assert_eq!(w.docs[0].regions.len(), 1);
        let regions = w.docs[0].regions.clone();
        let lines = w.docs[0].peaks.clone();
        let before = report(&w);
        let _ = w.update(Msg::ReviewLine(0));
        let after = report(&w);
        assert!(after.contains("One Lorentzian above a local straight baseline"));
        assert_eq!(regions, w.docs[0].regions);
        assert_eq!(lines, w.docs[0].peaks);
        let _ = w.update(Msg::ReviewLine(0));
        assert_eq!(before, report(&w));
        let _ = w.update(Msg::ReviewLine(0));
        let _ = w.update(Msg::Plot(Action::Resize(0, 3.0004, regions[0].1)));
        assert!(w.docs[0].line_review.is_none());
        let _ = w.update(Msg::ReviewLine(0));
        assert!(report(&w).contains("No reliable isolated-line estimate"));
        let _ = w.update(Msg::Restore);
        assert_eq!(after, report(&w));
        let _ = w.update(Msg::PeakPicking);
        let _ = w.update(Msg::DeletePeak(lines[0]));
        assert!(w.docs[0].line_review.is_none());
    }

    #[test]
    fn edge_review_follows_an_edited_signal_without_replacing_its_area() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let _ = w.update(Msg::Integration);
        let d = &w.docs[0];
        let i = d
            .groups
            .iter()
            .position(|g| (g.ppm - 2.28).abs() < 0.003)
            .unwrap();
        let (_, lo, _) = d.regions[i];
        let ppm = d.groups[i].ppm;
        let hi = ppm + 0.7 / d.spectrum.axes[0].frequency_mhz;
        let _ = w.update(Msg::Plot(Action::Resize(i, hi, lo)));
        let d = &w.docs[0];
        let area = d.regions[i].2;
        assert!(!w.compare_integral);
        let check = d.region_checks[i].unwrap();
        assert!(check.high_edges[0] && check.baseline_sensitive);
        assert!(d.region_issue(i).is_some());
        let report =
            |w: &Workspace| String::from_utf8(crate::export::workspace_report(w).1).unwrap();
        let flagged = report(&w);
        assert!(flagged.contains("signal at range edge"));
        let _ = w.update(Msg::CompareIntegral);
        assert_eq!(flagged, report(&w));
        let _ = w.update(Msg::ApplySignalRanges);
        assert_eq!(w.sheet, Sheet::Signals);
        let d = &w.docs[0];
        assert_eq!(d.groups[i].area, area);
        assert!(d.area_group().is_none_or(|g| g.ppm != ppm));
        assert!(!d.area_calibrated());
        let note = d.signal_issue(&d.groups[i]).unwrap();
        assert!(report(&w).contains(note));
        let _ = w.update(Msg::Restore);
        assert_eq!(report(&w), flagged);
    }

    #[test]
    fn manual_review_checks_prominence_on_an_elevated_background_in_both_signs() {
        for sign in [1., -1.] {
            let mut d = Dataset {
                axes: vec![Axis {
                    points: 8192,
                    nucleus: "13C".into(),
                    frequency_mhz: 125.,
                    width_hz: 8192.,
                    ..Default::default()
                }],
                experiment: "DEPT135".into(),
                processed: true,
                data: vec![C::from(sign * 0.05); 8192],
                ..Default::default()
            };
            d.data[500].re += sign; // 0.001 excursion cutoff
            d.data[1500].re += sign * 0.0006; // below background-adjusted cutoff
            for z in &mut d.data[2800..3200] {
                z.re += sign * 0.2;
            }
            d.data[3000].re += sign * 0.003; // high but insufficient prominence
            d.data[4500].re += sign * 0.035;
            let mut picks = Picks::new(&d, &d);
            for (i, weak) in [(500, false), (1500, true), (3000, true), (4500, false)] {
                let ppm = d.axes[0].ppm(i);
                let p = process::peaks_in_range(&d, ppm, ppm, 0.)[0];
                assert!(p.height.abs() > picks.threshold);
                picks.edits.insert(p.index, Some(p));
                assert_eq!(picks.below_cutoff([ppm, ppm]), weak, "{sign} at {i}");
            }
        }
    }

    #[test]
    fn a_satellite_note_requires_both_current_lines_and_stays_out_of_the_fit() {
        let axis = Axis {
            points: 4096,
            nucleus: "1H".into(),
            frequency_mhz: 500.,
            width_hz: 512.,
            center_ppm: 3.,
            ..Default::default()
        };
        let raw = Dataset {
            data: (0..axis.points)
                .map(|i| {
                    let hz = (axis.ppm(i) - 3.) * axis.frequency_mhz;
                    let line = |x: f64| 1. / (1. + 4. * (hz - x).powi(2));
                    C::from(line(0.) + 0.0054 * (line(63.) + line(-64.5)))
                })
                .collect(),
            processed: true,
            axes: vec![axis],
            ..Default::default()
        };
        let mut w = Workspace::default();
        w.docs.push(
            Document::new(
                "Trio".into(),
                Arc::new(raw),
                process::Options {
                    baseline: false,
                    auto_phase: false,
                    ..Default::default()
                },
            )
            .unwrap(),
        );
        w.select(0);
        let original = &w.docs[0];
        assert_eq!(original.peaks.len(), 3);
        let flank = original.peaks[0];
        assert!(original.satellite_for(flank).is_some());
        assert!(original.satellite_for(original.peaks[1]).is_none());
        let report =
            |w: &Workspace| String::from_utf8(crate::export::workspace_report(w).1).unwrap();
        let before = report(&w);
        assert_eq!(before.matches("Possible ¹³C satellite of").count(), 2);
        let _ = w.update(Msg::PeakPicking);
        let _ = w.update(Msg::DeletePeak(flank));
        assert!(w.docs[0].picks.satellite_hints.is_empty());
        assert!(!report(&w).contains("Possible ¹³C satellite"));
        let _ = w.update(Msg::Restore);
        assert_eq!(report(&w), before);
        assert!(w.docs[0].analysis.is_none());
    }

    #[test]
    fn raw_triplet_ratios_keep_significant_digits_below_one_tenth() {
        // Import the raw acquisition without the teaching example's 3 H calibration.
        let mut w = Workspace::default();
        w.docs.push(crate::work::example().unwrap());
        w.select(0);
        let before = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(before.contains("\t0.0125\t"));
        assert!(before.contains("\t2.30e-3\t"));
    }

    #[test]
    fn editing_the_recorded_triplet_rebuilds_the_satellite_links() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let report =
            |w: &Workspace| String::from_utf8(crate::export::workspace_report(w).1).unwrap();
        let before = report(&w);
        let tag = "Possible ¹³C satellite of 1.28961 ppm";
        assert_eq!(before.matches(tag).count(), 2);
        assert_eq!(before.matches("0.23% / 1.25% of parent").count(), 1);
        assert_eq!(before.matches("5.4× area imbalance").count(), 1);
        let flank = w.docs[0]
            .groups
            .iter()
            .find(|g| (g.ppm - 1.415).abs() < 0.001)
            .unwrap()
            .ppm;
        let p = w.docs[0]
            .peaks
            .iter()
            .copied()
            .min_by(|a, b| (a - flank).abs().total_cmp(&(b - flank).abs()))
            .unwrap();
        let _ = w.update(Msg::PeakPicking);
        let _ = w.update(Msg::DeletePeak(p));
        assert!(!report(&w).contains(tag));
        assert!(!report(&w).contains("area imbalance"));
        let _ = w.update(Msg::Restore);
        assert_eq!(report(&w), before);
    }

    #[test]
    fn assignment_links_only_one_supported_site_at_the_observed_parent() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let d = &mut w.docs[0];
        let h = d.picks.satellite_hints[0];
        let center = d.groups[h.parent].ppm;
        let axis = &d.spectrum.axes[0];
        let bin = axis.step_ppm();
        assert!(d.satellite_detail(Sheet::Assignments, center).is_none());
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let y: Vec<_> = d.spectrum.data.iter().map(|v| v.re).collect();
        let spin::ProtonAssignment::Whole { prediction, fit } = spin::assign_protons(
            w.molecule.as_ref().unwrap(),
            &ppm,
            &y,
            axis.frequency_mhz,
            || false,
        )
        .unwrap() else {
            panic!("expected whole ¹H fit")
        };
        let i = fit
            .system
            .spins
            .iter()
            .position(|s| (s.ppm - center).abs() <= bin)
            .unwrap();
        let p = fit.system.spins[i].ppm;
        d.analysis = Some(Arc::new(crate::work::Analysis {
            fragment: None,
            local_error: None,
            initial: fit.initial.clone(),
            lines: fit.lines.clone(),
            prediction,
            fit,
            checks: Err("test".into()),
        }));
        let found = |d: &Document, p| d.satellite_detail(Sheet::Assignments, p).map(|h| h.parent);
        assert_eq!(found(d, p), Some(h.parent));
        assert_eq!(found(d, d.groups[h.high].ppm), Some(h.parent));
        assert!(d.satellite_detail(Sheet::Residual, center).is_none());
        Arc::make_mut(d.analysis.as_mut().unwrap()).fit.support[i] = 0.1;
        assert_eq!(found(d, p), None);
        let fit = &mut Arc::make_mut(d.analysis.as_mut().unwrap()).fit;
        fit.support[i] = 1.;
        fit.system.spins[i].ppm = center + 2. * bin;
        assert_eq!(found(d, center + 2. * bin), None);
        let fit = &mut Arc::make_mut(d.analysis.as_mut().unwrap()).fit;
        fit.system.spins[i].ppm = p;
        fit.system.spins[(i + 1) % 2].ppm = center;
        assert_eq!(found(d, p), None);
    }

    #[test]
    fn satellite_areas_use_current_signed_windows() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let d = &mut w.docs[0];
        let h = d.picks.satellite_hints[0];
        d.groups[h.parent].area = 100.;
        d.groups[h.high].area = 1.;
        d.groups[h.low].area = 0.5;
        assert!(
            d.satellite_windows(&h)
                .1
                .unwrap()
                .contains("2.0× area imbalance")
        );
        d.groups[h.low].area = 1.;
        assert!(
            !d.satellite_windows(&h)
                .1
                .unwrap_or_default()
                .contains("imbalance")
        );
        for area in [0., -0.5] {
            d.groups[h.high].area = area;
            let (values, warning) = d.satellite_windows(&h);
            assert_eq!(values, format!("{area:.2}% / 1.00%"));
            assert!(warning.unwrap().contains("zero or negative"));
        }
        d.groups[h.parent].area = 0.;
        assert_eq!(d.satellite_windows(&h).0, "—");
    }

    #[test]
    fn trace_picks_and_incomplete_lists_survive_export_and_undo() {
        let axis = Axis {
            points: 8192,
            nucleus: "1H".into(),
            frequency_mhz: 500.,
            width_hz: 2048.,
            center_ppm: 4.,
            ..Default::default()
        };
        let raw = Dataset {
            data: (0..axis.points)
                .map(|i| {
                    let line = |x: f64| 1. / (1. + ((axis.ppm(i) - x) * 1000.).powi(2));
                    C::from(line(4.) + 0.0006 * line(3.2) + 0.05 * line(5.))
                })
                .collect(),
            processed: true,
            axes: vec![axis],
            ..Default::default()
        };
        let mut w = Workspace::default();
        w.docs.push(
            Document::new(
                "Trace".into(),
                Arc::new(raw),
                process::Options {
                    baseline: false,
                    auto_phase: false,
                    ..Default::default()
                },
            )
            .unwrap(),
        );
        w.select(0);
        let report =
            |w: &Workspace| String::from_utf8(crate::export::workspace_report(w).1).unwrap();
        assert_eq!(w.docs[0].peaks.len(), 2);
        let _ = w.update(Msg::PeakPicking);
        let _ = w.update(Msg::Plot(Action::Pick(3.205, 3.195, None)));
        assert_eq!(w.docs[0].peaks.len(), 3);
        let r = report(&w);
        let row = r
            .lines()
            .find(|l| l.starts_with("3.200") && l.contains("\ts\t"))
            .unwrap();
        assert!(row.contains("Below auto cutoff"), "{row}");
        assert!(!row.contains("\t0.00\t"));
        let _ = w.update(Msg::ClearPeaks);
        let _ = w.update(Msg::Plot(Action::Pick(5.1, 4.9, Some(0.02))));
        assert!(w.status.contains("ppm"));
        assert!(report(&w).contains("1 auto line omitted · strongest at 4.000 ppm"));
        let _ = w.update(Msg::AutoPeaks);
        assert!(!report(&w).contains("omitted"));
        let _ = w.update(Msg::Restore);
        let _ = w.update(Msg::Restore);
        let _ = w.update(Msg::Restore);
        assert_eq!(report(&w), r);
    }

    #[test]
    fn inspect_and_keep_a_ripple_without_changing_the_underlying_data() {
        let n = 4096;
        let raw = Dataset {
            axes: vec![Axis {
                nucleus: "13C".into(),
                frequency_mhz: 125.,
                width_hz: 26_000.,
                points: n,
                ..Default::default()
            }],
            data: (0..n)
                .map(|k| {
                    let t = k as f64;
                    C::from_polar((-PI * 0.77 * t / 26_000.).exp(), TAU * 0.1054 * t)
                })
                .collect(),
            ..Default::default()
        };
        let doc = Document::new(
            "Single carbon".into(),
            Arc::new(raw),
            process::Options {
                zero_fill: 4,
                auto_phase: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(doc.picks.ripples.len() > 10);
        assert_eq!(doc.peaks.len(), 1);
        let center = doc.peaks[0];
        let trace = doc.spectrum.clone();
        let flagged = doc.picks.ripples[0];
        assert_eq!(flagged.parent, center);
        let mut w = Workspace::default();
        w.docs.push(doc);
        w.select(0);
        let _ = w.update(Msg::Sheet(Sheet::Ripples));
        let _ = w.update(Msg::KeepRipple(0));
        assert_eq!(w.docs[0].peaks.len(), 2);
        assert!(w.docs[0].peaks.contains(&flagged.peak.ppm));
        assert!(Arc::ptr_eq(&trace, &w.docs[0].spectrum));
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].peaks, [center]);
        assert_eq!(w.sheet, Sheet::Ripples);
        let _ = w.update(Msg::ZeroFill(8));
        assert_eq!(w.opts.zero_fill, 8);
        let _ = w.update(Msg::Auto(crate::work::ProcessStep::ZeroFill));
        assert_eq!(w.opts.zero_fill, 2);
    }

    #[test]
    fn tag_signal_override_multiplet_split_merge_and_study_round_trip() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let initial_groups = w.docs[0].groups.len();
        assert!(initial_groups >= 4);

        // 1. Tagging the pinned reference removes it from area_reference and excludes it from area_group.
        let ref_ppm = w.docs[0].area_reference.expect("demo has 3H reference");
        let _ = w.update(Msg::TagSignal(ref_ppm, Some(SignalTag::Solvent)));
        assert_eq!(w.docs[0].signal_tag(ref_ppm), Some(SignalTag::Solvent));
        assert_eq!(w.docs[0].area_reference, None);
        assert_ne!(w.docs[0].area_group().map(|g| g.ppm), Some(ref_ppm));
        assert!(w.status.contains("removed from area reference"));

        // Undo restores the pinned reference and clears the tag.
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].signal_tag(ref_ppm), None);
        assert_eq!(w.docs[0].area_reference, Some(ref_ppm));

        // 2. Tag another signal as Grease and override quartet multiplicity + multi-J.
        let grease_ppm = w.docs[0].groups[0].ppm;
        let quartet_ppm = w.docs[0]
            .groups
            .iter()
            .find(|g| g.label == "q")
            .expect("demo has quartet")
            .ppm;
        let _ = w.update(Msg::TagSignal(grease_ppm, Some(SignalTag::Grease)));
        let _ = w.update(Msg::SetMultipletLabel(quartet_ppm, Some("dd".into())));
        // Overriding label without J does not contradict the new label with auto J.
        let q_no_j = w.docs[0].group(quartet_ppm).unwrap();
        assert!(w.docs[0].display_j_values(q_no_j).is_empty());

        let _ = w.update(Msg::EditMultipletJ(quartet_ppm, "7.1, 14.2".into()));
        let _ = w.update(Msg::ApplyMultipletJ(quartet_ppm));

        let q_group = w.docs[0].group(quartet_ppm).unwrap();
        assert_eq!(w.docs[0].display_multiplet_code(q_group), "dd");
        assert_eq!(w.docs[0].display_j_values(q_group), vec![14.2, 7.1]);
        assert_eq!(
            w.docs[0].display_j_text(q_group, 2).as_deref(),
            Some("14.20, 7.10")
        );

        // Inspecting another signal must NOT apply the previous signal's J draft.
        let other_ppm = w.docs[0].groups[0].ppm;
        let _ = w.update(Msg::EditMultipletJ(quartet_ppm, "9.5".into()));
        let _ = w.update(Msg::Inspect(other_ppm));
        let _ = w.update(Msg::ApplyMultipletJ(other_ppm));
        assert!(w.docs[0].multiplet_override(other_ppm).is_none());

        let report = String::from_utf8(crate::export::workspace_report(&w).1).unwrap();
        assert!(report.contains("Grease (tagged)"), "{report}");
        assert!(report.contains("14.200, 7.100"), "{report}");
        assert!(report.contains("Manual multiplet override"), "{report}");

        // 3. Split the quartet, verify count increases, delete an unrelated peak and confirm split survives!
        assert!(w.docs[0].can_split_signal(quartet_ppm));
        let _ = w.update(Msg::SplitSignal(quartet_ppm));
        assert_eq!(w.docs[0].groups.len(), initial_groups + 1);
        assert!(w.docs[0].adjusted_signals);

        let (_, archive) = crate::project::save(&w).expect("save study");
        let mut reopened = Workspace::default();
        reopened.apply_study(crate::project::load(&archive).expect("load study"));
        assert_eq!(reopened.docs[0].groups.len(), initial_groups + 1);
        assert!(reopened.docs[0].adjusted_signals);
        assert_eq!(
            reopened.docs[0].signal_tag(grease_ppm),
            Some(SignalTag::Grease)
        );

        // Delete an unrelated peak far from the split quartet: the split stays intact.
        let unrelated_peak = w.docs[0].groups[0].ppm;
        let _ = w.update(Msg::DeletePeak(unrelated_peak));
        assert!(w.docs[0].adjusted_signals);
        assert_eq!(w.docs[0].groups.len(), initial_groups);
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].groups.len(), initial_groups + 1);

        // 4. Undo split -> merge two nearby signals -> reset automatic grouping.
        let _ = w.update(Msg::Restore);
        assert_eq!(w.docs[0].groups.len(), initial_groups);
        let merge_ppm = w.docs[0]
            .groups
            .iter()
            .find(|g| w.docs[0].merge_next_target(g.ppm).is_some())
            .expect("demo has nearby signals to merge")
            .ppm;
        let _ = w.update(Msg::MergeNextSignal(merge_ppm));
        assert_eq!(w.docs[0].groups.len(), initial_groups - 1);
        let _ = w.update(Msg::ResetSignalGrouping);
        assert_eq!(w.docs[0].groups.len(), initial_groups);
        assert!(!w.docs[0].adjusted_signals);
    }

    #[test]
    fn split_tagged_signal_keeps_tags_and_reset_clears_stale_calibration() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let quartet_ppm = w.docs[0]
            .groups
            .iter()
            .find(|g| g.label == "q")
            .unwrap()
            .ppm;

        // Tag quartet as Impurity and split: both halves must inherit Impurity and stay out of area_group.
        let _ = w.update(Msg::TagSignal(quartet_ppm, Some(SignalTag::Impurity)));
        let _ = w.update(Msg::SplitSignal(quartet_ppm));
        let high_ppm = w.selected.unwrap();
        let high_idx = w.docs[0]
            .groups
            .iter()
            .position(|g| g.ppm == high_ppm)
            .unwrap();
        let low_ppm = w.docs[0].groups[high_idx + 1].ppm;
        assert_eq!(w.docs[0].signal_tag(high_ppm), Some(SignalTag::Impurity));
        assert_eq!(w.docs[0].signal_tag(low_ppm), Some(SignalTag::Impurity));
        assert_ne!(w.docs[0].area_group().map(|g| g.ppm), Some(high_ppm));
        assert_ne!(w.docs[0].area_group().map(|g| g.ppm), Some(low_ppm));

        // Reset grouping after resizing & applying the 3H reference must clear stale calibration.
        let mut w2 = Workspace::default();
        let _ = w2.update(Msg::Demo);
        let _ = w2.update(Msg::Integration);
        let ref_idx = w2.docs[0]
            .region_reference
            .expect("demo has region reference");
        let (hi, lo, _) = w2.docs[0].regions[ref_idx];
        let _ = w2.update(Msg::Plot(Action::Resize(ref_idx, hi + 0.04, lo)));
        let _ = w2.update(Msg::Units(3));
        let _ = w2.update(Msg::ApplySignalRanges);
        assert!(w2.docs[0].area_calibrated());
        let _ = w2.update(Msg::ResetSignalGrouping);
        assert!(!w2.docs[0].area_calibrated());
        assert!(w2.status.contains("back to area ratios"));
    }

    #[test]
    fn study_archive_rejects_overlapping_custom_groups() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let (_, bytes) = crate::project::save(&w).unwrap();
        let manifest_bytes = renmr::project::read_manifest(&bytes).unwrap();
        let mut val: serde_json::Value = serde_json::from_slice(&manifest_bytes).unwrap();
        val["docs"][0]["adjusted_signals"] = serde_json::json!(true);
        val["docs"][0]["custom_groups"] = serde_json::json!([
            {"ppm": 4.2, "label": "q", "j_hz": 7.1, "area": 100.0, "interval_ppm": [4.0, 4.4], "additional_lines": 0},
            {"ppm": 4.1, "label": "s", "j_hz": null, "area": 50.0, "interval_ppm": [3.9, 4.2], "additional_lines": 0}
        ]);
        let bad_manifest = serde_json::to_vec(&val).unwrap();
        let refs: Vec<_> = w.docs.iter().map(|d| d.raw.as_ref()).collect();
        let bad_archive = renmr::project::write_archive(&bad_manifest, &refs).unwrap();
        let err = crate::project::load(&bad_archive).unwrap_err();
        assert!(err.contains("non-overlapping"), "{err}");
    }
}
