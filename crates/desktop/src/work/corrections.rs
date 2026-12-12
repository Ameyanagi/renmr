//! Processing controls and previews on the applied spectrum grid.
use super::{Document, Workspace};
use renmr::process;

impl Workspace {
    // Phase increases from high to low ppm. Keep the library and saved settings
    // carrier-relative, converting only the editable zero order at the pivot.
    fn pivot_fraction(&self, d: &Document) -> f64 {
        let axis = &d.spectrum.axes[0];
        self.phase_pivot.map_or(0., |ppm| {
            (axis.center_ppm - ppm) * axis.frequency_mhz / axis.width_hz
        })
    }
    pub(super) fn phase_fields(&self, d: &Document, [p0, p1]: [f64; 2]) -> [String; 2] {
        [p0 + p1 * self.pivot_fraction(d), p1].map(|v| {
            format!("{v:.6}")
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_owned()
        })
    }
    pub(super) fn draft_phase(&self, d: &Document) -> Option<[f64; 2]> {
        let applied = [d.settings.phase0, d.settings.phase1];
        if self.params[..2] == self.phase_fields(d, applied) {
            return Some(applied);
        }
        let p0 = self.params[0].trim().parse::<f64>().ok()?;
        let p1 = self.params[1].trim().parse::<f64>().ok()?;
        Some([p0 - p1 * self.pivot_fraction(d), p1])
    }
    pub(super) fn processing_fields(&self, d: &Document) -> [String; 7] {
        let [p0, p1] = self.phase_fields(d, [d.settings.phase0, d.settings.phase1]);
        [
            p0,
            p1,
            d.settings.shift_ppm.to_string(),
            d.settings
                .lb_hz
                .unwrap_or(if d.raw.axes.len() == 2 {
                    0.
                } else if d.raw.axes[0].nucleus == "13C" {
                    1.
                } else {
                    0.15
                })
                .to_string(),
            d.settings.indirect_shift_ppm.to_string(),
            d.settings.indirect_phase0.to_string(),
            d.settings.indirect_phase1.to_string(),
        ]
    }
    pub(crate) fn processing_changed(&self, d: &Document) -> bool {
        self.opts != d.settings
            || self
                .params
                .iter()
                .zip(self.processing_fields(d))
                .any(|(a, b)| a.trim().parse::<f64>().ok() != b.parse::<f64>().ok())
    }
    pub(super) fn preview_corrections(&mut self, before_baseline: bool) {
        self.cache.clear();
        self.phase_preview = None;
        self.preview_before_baseline = before_baseline;
        let d = &self.docs[self.active];
        if d.raw.axes.len() != 1 {
            return;
        }
        // Evaluate on the applied grid, so pending FFT, window and reference
        // changes cannot displace the preview relative to the measured trace.
        let mut opt = d.settings.clone();
        opt.auto_reference = false;
        opt.shift_ppm = d.spectrum.axes[0].center_ppm - d.raw.axes[0].center_ppm;
        if before_baseline {
            opt.baseline = false;
        } else {
            let Some([p0, p1]) = self.draft_phase(d) else {
                return;
            };
            opt.phase0 = p0;
            opt.phase1 = p1;
            opt.auto_phase = self.opts.auto_phase;
            opt.mixed_sign = self.opts.mixed_sign;
            opt.reprocess_1d = self.opts.reprocess_1d;
            opt.baseline = self.opts.baseline;
            opt.baseline_method = self.opts.baseline_method;
            opt.baseline_anchors = self.opts.baseline_anchors;
        }
        if opt.auto_phase
            && opt.mixed_sign == d.settings.mixed_sign
            && let Some([p0, p1]) = d.estimated_phase
        {
            opt.auto_phase = false;
            opt.phase0 += p0;
            opt.phase1 += p1;
        }
        match process::process(&d.raw, &opt) {
            Ok(s) => self.phase_preview = Some(s.data.iter().map(|v| v.re).collect()),
            Err(e) => self.status = e,
        }
    }
}
