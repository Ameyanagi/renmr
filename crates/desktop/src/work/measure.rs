//! Editable measurements live on the applied spectrum. Editing a line list
//! regroups Signals but never changes the trace, spin fit or custom integrals.
use super::{Document, Msg, Sheet, Tab, Task, Workspace, plot, process, spin};
use plot::{Action, Tool};
use process::Peak;
use std::{collections::BTreeMap, sync::Arc};

const MAX_LINES: usize = 500;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Ripple {
    pub peak: Peak,
    pub parent: f64,
    pub spacing_hz: f64,
    pub residual_fraction: f64,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Picks {
    automatic: Arc<[Peak]>,
    pub ripples: Arc<[Ripple]>,
    pub page: usize,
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
        let process::PeakDetection {
            peaks: mut detected,
            threshold,
        } = process::detect_peaks(s);
        // Run on all detections before applying the display limit. A short
        // acquisition can generate hundreds of lobes around one intense line.
        let mut matched = vec![false; detected.len()];
        let ripples: Vec<_> = process::check_ringing(raw, s, &detected)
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
        detected.truncate(MAX_LINES);
        let max = s.data.iter().map(|z| z.re.abs()).fold(0., f64::max);
        Self {
            percent: if max > 0. { 100. / max } else { 0. },
            automatic: detected.into(),
            ripples: ripples.into(),
            page: 0,
            total,
            threshold,
            edits: BTreeMap::new(),
        }
    }
    pub fn kept(&self, p: Peak) -> bool {
        self.edits.get(&p.index).is_some_and(Option::is_some)
    }
    pub fn edited(&self) -> bool {
        !self.edits.is_empty()
    }
    pub fn manual(&self, ppm: f64) -> bool {
        self.edits.values().flatten().any(|p| p.ppm == ppm)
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
    pub(super) fn regroup(&mut self) {
        let lines = self.picks.lines();
        self.peaks = lines.iter().map(|p| p.ppm).collect();
        self.groups = spin::multiplets_from_peaks(&self.spectrum, &lines);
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
        self.checkpoint();
        let d = &mut self.docs[self.active];
        if keep {
            d.picks.edits.insert(r.peak.index, Some(r.peak));
        } else {
            d.picks.edits.remove(&r.peak.index);
        }
        let reference = d.area_group().cloned();
        d.regroup();
        self.status = if keep {
            "Peak restored · possible overlap with a ripple"
        } else {
            "Line returned to ripple review"
        }
        .into();
        if d.area_reference.is_some()
            && let Some(g) = reference
            && d.area_group()
                .is_none_or(|x| x.interval_ppm != g.interval_ppm)
        {
            d.reset_area();
            self.status.push_str(" · check the changed area reference");
        }
        self.selected = Some(r.peak.ppm);
        self.atom = None;
        self.hover = None;
        self.cache.clear();
    }

    pub(super) fn measuring(&mut self, tool: Tool) {
        if self.docs[self.active].spectrum.axes.len() != 1 {
            return;
        }
        let enabled = self.tool != tool;
        self.tool = if enabled { tool } else { Tool::Zoom };
        if enabled {
            if self.tab == Tab::Process && self.phase_preview.is_some() {
                self.status = "Apply or discard the phase preview before measuring.".into();
                self.tool = Tool::Zoom;
                return;
            }
            if matches!(self.tab, Tab::Process | Tab::Mixture) {
                self.tab = Tab::Structure;
            }
            self.sheet = if tool == Tool::Pick {
                self.hide_labels = false;
                Sheet::Peaks
            } else {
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
        let reference = (d.area_calibrated() || d.area_reference.is_some())
            .then(|| d.area_group().cloned())
            .flatten();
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
                    let p = lines[0];
                    format!(
                        "Picked {:.5} ppm{}",
                        p.ppm,
                        if p.height.abs() < picks.threshold {
                            " · below auto threshold, check noise"
                        } else {
                            ""
                        }
                    )
                } else {
                    format!("Added {} peaks", lines.len())
                };
                if let Some(level) = cutoff {
                    message.push_str(&format!(
                        " · threshold {:+.3}% of max",
                        level * picks.percent
                    ));
                }
                picks
                    .edits
                    .extend(lines.into_iter().map(|p| (p.index, Some(p))));
                message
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
                format!("Removed {:.5} ppm · Undo restores it", ppm)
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
        self.checkpoint();
        let d = &mut self.docs[self.active];
        d.picks = picks;
        d.regroup();
        if let Some(g) = reference {
            if d.groups
                .iter()
                .any(|x| x.ppm == g.ppm && x.interval_ppm == g.interval_ppm && x.area > 0.)
            {
                d.area_reference = Some(g.ppm);
            } else {
                d.reset_area();
                self.status
                    .push_str(" · signal reference changed, back to area ratios");
            }
        }
        self.sheet = Sheet::Peaks;
        self.sheet_hidden = false;
        self.selected = selected;
        self.hover = None;
        self.atom = selected.and_then(|p| self.linked_site(&self.docs[self.active], p, None));
        self.cache.clear();
        self.reveal_row()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::work::{Msg, Sheet, Workspace};
    use renmr::{Axis, C, Dataset};
    use std::f64::consts::{PI, TAU};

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
}
