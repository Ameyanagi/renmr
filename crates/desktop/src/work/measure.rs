//! Keep probable truncation lobes available for inspection and manual restoration.
use super::{Document, Workspace, process, spin};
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
    pub ringing: process::RingingStatus,
    pub page: usize,
    edits: BTreeMap<usize, Peak>,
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
        detected.truncate(MAX_LINES);
        let max = s.data.iter().map(|z| z.re.abs()).fold(0., f64::max);
        Self {
            percent: if max > 0. { 100. / max } else { 0. },
            automatic: detected.into(),
            ripples: ripples.into(),
            ringing,
            page: 0,
            total,
            threshold,
            edits: BTreeMap::new(),
        }
    }
    pub fn kept(&self, p: Peak) -> bool {
        self.edits.contains_key(&p.index)
    }
    pub fn lines(&self) -> Vec<Peak> {
        let mut lines: Vec<_> = self
            .automatic
            .iter()
            .chain(self.edits.values())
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
            d.picks.edits.insert(r.peak.index, r.peak);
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
            d.area_reference = None;
            d.area_units = 1;
            self.status.push_str(" · check the changed area reference");
        }
        self.selected = Some(r.peak.ppm);
        self.atom = None;
        self.hover = None;
        self.cache.clear();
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
