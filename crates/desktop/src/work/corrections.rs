//! Processing controls and previews on the applied spectrum grid.
use super::{CorrectionView, Document, ProcessStep, Workspace};
use renmr::process;

pub(super) fn angle(value: f64) -> String {
    format!("{value:.6}")
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_owned()
}

impl Workspace {
    pub(crate) fn phase_angles(&self) -> Option<[f64; 2]> {
        let p0 = self.params[0].trim().parse::<f64>().ok()?;
        let p1 = self.params[1].trim().parse::<f64>().ok()?;
        (p0.is_finite() && p1.is_finite()).then_some([p0, p1])
    }

    // Phase increases from high to low ppm. Keep the library and saved settings
    // carrier-relative, converting only the editable zero order at the pivot.
    fn pivot_fraction(&self, d: &Document) -> f64 {
        let axis = &d.spectrum.axes[0];
        self.phase_pivot.map_or(0., |ppm| {
            (axis.center_ppm - ppm) * axis.frequency_mhz / axis.width_hz
        })
    }
    pub(super) fn phase_fields(&self, d: &Document, [p0, p1]: [f64; 2]) -> [String; 2] {
        [p0 + p1 * self.pivot_fraction(d), p1].map(angle)
    }
    pub(super) fn draft_phase(&self, d: &Document) -> Option<[f64; 2]> {
        let applied = [d.settings.phase0, d.settings.phase1];
        if self.params[..2] == self.phase_fields(d, applied) {
            return Some(applied);
        }
        let [p0, p1] = self.phase_angles()?;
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
                .unwrap_or_else(|| process::default_broadening(&d.raw))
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
    pub(super) fn processing_options(
        &self,
        d: &Document,
    ) -> Result<process::Options, &'static str> {
        let mut opts = self.opts.clone();
        let mut v = [0.; 7];
        for (i, s) in self.params.iter().enumerate().skip(2) {
            if (i == 3 && s.trim().is_empty()) || (!opts.signed_2d && i > 4) {
                continue;
            }
            let Ok(n) = s.trim().parse::<f64>() else {
                return Err("Enter numeric processing values");
            };
            v[i] = n;
        }

        if d.can_phase_1d || opts.signed_2d {
            let Some(phase) = self.draft_phase(d) else {
                return Err("Enter numeric phase angles");
            };
            [opts.phase0, opts.phase1] = phase;
        }
        opts.shift_ppm = v[2];
        opts.indirect_shift_ppm = v[4];
        opts.indirect_phase0 = v[5];
        opts.indirect_phase1 = v[6];

        // The displayed default is a number. Preserve the automatic choice
        // when applying unrelated edits, including after resetting a window.
        if !d.raw.processed {
            let window = self.params[3].trim();
            if window.is_empty() {
                opts.lb_hz = None;
            } else if v[3]
                != opts
                    .lb_hz
                    .unwrap_or_else(|| process::default_broadening(&d.raw))
            {
                opts.lb_hz = Some(v[3]);
            }
        }
        Ok(opts)
    }

    pub(super) fn restore_auto(&mut self, step: ProcessStep) {
        let d = &self.docs[self.active];
        let defaults = process::Options::default();
        let two = d.raw.axes.len() == 2;
        match step {
            ProcessStep::Phase if d.can_phase_1d => {
                self.opts.auto_phase = true;
                self.params[0] = "0".into();
                self.params[1] = "0".into();
            }
            ProcessStep::Phase
                if !d.raw.processed
                    && two
                    && matches!(
                        d.raw.axes[1].mode,
                        renmr::Mode::States | renmr::Mode::StatesTppi | renmr::Mode::EchoAntiecho
                    ) =>
            {
                self.opts.signed_2d = true;
                self.opts.auto_phase_2d = true;
                for i in [0, 1, 5, 6] {
                    self.params[i] = "0".into();
                }
            }
            ProcessStep::Signs if !two => self.opts.mixed_sign = None,
            ProcessStep::Baseline if !two || !d.raw.processed => {
                self.opts.baseline = true;
                self.opts.baseline_method = defaults.baseline_method;
                self.opts.baseline_anchors = defaults.baseline_anchors;
            }
            ProcessStep::ZeroFill => self.opts.zero_fill = defaults.zero_fill,
            ProcessStep::Window => {
                self.opts.lb_hz = None;
                self.params[3] = process::default_broadening(&d.raw).to_string();
            }
            ProcessStep::Reference => {
                self.opts.auto_reference = defaults.auto_reference;
                self.params[2] = "0".into();
            }
            ProcessStep::DirectOffset => self.params[2] = "0".into(),
            ProcessStep::IndirectReference => self.params[4] = "0".into(),
            _ => return,
        }
        if d.raw.processed && !two {
            self.opts.reprocess_1d = self.opts.auto_phase || self.opts.baseline;
        }
        if !self.processing_changed(d) {
            self.phase_preview = None;
            self.correction_view = CorrectionView::Pending;
            self.cache.clear();
        } else if matches!(
            step,
            ProcessStep::Phase | ProcessStep::Signs | ProcessStep::Baseline
        ) {
            self.preview_corrections(CorrectionView::Pending);
        }
    }

    pub(super) fn preview_corrections(&mut self, view: CorrectionView) {
        self.cache.clear();
        self.phase_preview = None;
        self.correction_view = view;
        let d = &self.docs[self.active];
        if d.raw.axes.len() != 1 {
            return;
        }
        // Evaluate on the applied grid, so pending FFT, window and reference
        // changes cannot displace the preview relative to the measured trace.
        let mut opt = d.settings.clone();
        opt.auto_reference = false;
        opt.shift_ppm = d.spectrum.axes[0].center_ppm - d.raw.axes[0].center_ppm;
        if view != CorrectionView::Pending {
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
            Ok(s) => {
                let mut trace: Vec<_> = s.data.iter().map(|v| v.re).collect();
                if view == CorrectionView::RemovedBaseline {
                    for (y, corrected) in trace.iter_mut().zip(&d.spectrum.data) {
                        *y -= corrected.re;
                    }
                }
                self.phase_preview = Some(trace);
            }
            Err(e) => self.status = e,
        }
    }
}
