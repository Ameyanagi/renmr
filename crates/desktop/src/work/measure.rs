//! One set of automatic line positions drives both Signals and Peaks.
use super::{Document, process, spin};
use process::Peak;
use std::sync::Arc;

const MAX_LINES: usize = 500;

#[derive(Clone, Debug, Default)]
pub(crate) struct Picks {
    automatic: Arc<[Peak]>,
    pub total: usize,
    pub threshold: f64,
}

impl Picks {
    pub(super) fn new(s: &renmr::Dataset) -> Self {
        let process::PeakDetection {
            peaks: mut detected,
            threshold,
        } = process::detect_peaks(s);
        let total = detected.len();
        detected.truncate(MAX_LINES);
        Self {
            automatic: detected.into(),
            total,
            threshold,
        }
    }
    pub fn lines(&self) -> Vec<Peak> {
        let mut lines = self.automatic.to_vec();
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
