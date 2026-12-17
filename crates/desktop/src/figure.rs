//! Publication-grade vector (SVG, PDF) and high-DPI raster (PNG) figure export
//! for 1D and 2D NMR spectra, with multiplet expansion insets and embedded
//! ReShiki chemical structures.

use crate::{
    depiction, molecule,
    plot::{
        View,
        callouts::{self, Caption},
    },
    work::{Document, Workspace},
};
use iced::{Point, Rectangle, Size};
use renmr::{Axis, Dataset, process, spin::Multiplet, structure::Molecule};
use reshiki_model::{
    document::Point as World,
    graphics::PathCommand as ReShikiCmd,
    scene::Primitive,
    style::{self as rstyle, DEFAULT as RSTYLE},
};
use std::fmt::Write as _;

pub const PT_PER_MM: f64 = 72.0 / 25.4;
pub const MM_PER_IN: f64 = 25.4;
pub const MIN_WIDTH_MM: f64 = 40.0;
pub const MAX_WIDTH_MM: f64 = 320.0;
pub const MIN_HEIGHT_MM: f64 = 30.0;
pub const MAX_HEIGHT_MM: f64 = 260.0;
#[cfg(target_arch = "wasm32")]
pub const MAX_PNG_EDGE: u32 = 3600;
#[cfg(not(target_arch = "wasm32"))]
pub const MAX_PNG_EDGE: u32 = 4800;
#[cfg(target_arch = "wasm32")]
pub const MAX_PNG_PIXELS: u64 = 8_000_000;
#[cfg(not(target_arch = "wasm32"))]
pub const MAX_PNG_PIXELS: u64 = 18_000_000;
pub const EXPORT_MAX_CONTOUR_SEGMENTS: usize = 60_000;
pub const PREVIEW_MAX_CONTOUR_SEGMENTS: usize = 15_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FigureFormat {
    Svg,
    Pdf,
    Png,
}

impl FigureFormat {
    pub const ALL: [Self; 3] = [Self::Svg, Self::Pdf, Self::Png];

    pub const fn label(self) -> &'static str {
        match self {
            Self::Svg => "SVG",
            Self::Pdf => "PDF",
            Self::Png => "PNG",
        }
    }

    pub const fn extension(self) -> &'static str {
        match self {
            Self::Svg => "figure.svg",
            Self::Pdf => "figure.pdf",
            Self::Png => "figure.png",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SizePreset {
    AcsSingle,
    AcsDouble,
    Thesis,
    Square2D,
    Custom,
}

impl SizePreset {
    pub const ALL: [Self; 5] = [
        Self::AcsSingle,
        Self::AcsDouble,
        Self::Thesis,
        Self::Square2D,
        Self::Custom,
    ];

    pub const fn label(self) -> &'static str {
        match self {
            Self::AcsSingle => "ACS 1-col",
            Self::AcsDouble => "ACS 2-col",
            Self::Thesis => "Thesis",
            Self::Square2D => "2D square",
            Self::Custom => "Custom",
        }
    }

    pub const fn dimensions_mm(self) -> Option<(f64, f64)> {
        match self {
            Self::AcsSingle => Some((84.0, 56.0)),
            // ACS double-column maximum is 7.00 in (504 pt = 177.8 mm).
            Self::AcsDouble => Some((177.8, 100.0)),
            Self::Thesis => Some((160.0, 96.0)),
            Self::Square2D => Some((120.0, 104.0)),
            Self::Custom => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FigureUnit {
    Mm,
    In,
}

impl FigureUnit {
    pub const ALL: [Self; 2] = [Self::Mm, Self::In];

    pub const fn label(self) -> &'static str {
        match self {
            Self::Mm => "mm",
            Self::In => "in",
        }
    }

    pub fn to_mm(self, value: f64) -> f64 {
        match self {
            Self::Mm => value,
            Self::In => value * MM_PER_IN,
        }
    }

    pub fn format_mm(self, mm: f64) -> String {
        match self {
            Self::Mm => {
                let r = (mm * 10.0).round() / 10.0;
                if (r - r.round()).abs() < 1e-6 {
                    format!("{:.0}", r)
                } else {
                    format!("{r:.1}")
                }
            }
            Self::In => format!("{:.2}", mm / MM_PER_IN),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FigureOptions {
    pub format: FigureFormat,
    pub preset: SizePreset,
    pub unit: FigureUnit,
    pub width_mm: f64,
    pub height_mm: f64,
    pub dpi: u32,
    pub use_current_view: bool,
    pub show_title: bool,
    pub show_labels: bool,
    pub show_integrals: bool,
    pub show_insets: bool,
    pub show_fit: bool,
    pub show_structure: bool,
    pub show_overlays: bool,
    pub outline_text_svg: bool,
}

impl Default for FigureOptions {
    fn default() -> Self {
        Self {
            format: FigureFormat::Svg,
            preset: SizePreset::AcsDouble,
            unit: FigureUnit::Mm,
            width_mm: 177.8,
            height_mm: 100.0,
            dpi: 300,
            use_current_view: true,
            show_title: true,
            show_labels: true,
            show_integrals: true,
            show_insets: true,
            show_fit: true,
            show_structure: true,
            show_overlays: true,
            outline_text_svg: true,
        }
    }
}

impl FigureOptions {
    pub const DPI_CHOICES: [u32; 3] = [150, 300, 600];

    pub fn apply_preset(&mut self, preset: SizePreset) {
        self.preset = preset;
        if let Some((w, h)) = preset.dimensions_mm() {
            self.width_mm = w;
            self.height_mm = h;
        }
    }

    pub fn width_pt(&self) -> f64 {
        self.width_mm.clamp(MIN_WIDTH_MM, MAX_WIDTH_MM) * PT_PER_MM
    }

    pub fn height_pt(&self) -> f64 {
        self.height_mm.clamp(MIN_HEIGHT_MM, MAX_HEIGHT_MM) * PT_PER_MM
    }

    /// Compute safe raster dimensions and effective DPI within pixel caps.
    pub fn effective_png_size(&self) -> (u32, u32, u32, bool) {
        let w_mm = self.width_mm.clamp(MIN_WIDTH_MM, MAX_WIDTH_MM);
        let h_mm = self.height_mm.clamp(MIN_HEIGHT_MM, MAX_HEIGHT_MM);
        let dpi = self.dpi.clamp(72, 1200);
        let raw_w = (w_mm / MM_PER_IN * f64::from(dpi)).round().max(1.0);
        let raw_h = (h_mm / MM_PER_IN * f64::from(dpi)).round().max(1.0);
        let edge_scale = (f64::from(MAX_PNG_EDGE) / raw_w)
            .min(f64::from(MAX_PNG_EDGE) / raw_h)
            .min(1.0);
        let area_scale = (MAX_PNG_PIXELS as f64 / (raw_w * raw_h)).sqrt().min(1.0);
        let scale = edge_scale.min(area_scale);
        let clamped = scale < 0.999_999;
        let w = (raw_w * scale).round().clamp(1.0, f64::from(MAX_PNG_EDGE)) as u32;
        let h = (raw_h * scale).round().clamp(1.0, f64::from(MAX_PNG_EDGE)) as u32;
        let eff_dpi = (f64::from(dpi) * scale).round().max(72.0) as u32;
        (w, h, eff_dpi, clamped)
    }

    pub fn validate_single_dimension(
        value: f64,
        unit: FigureUnit,
        is_width: bool,
    ) -> Result<f64, String> {
        let name = if is_width { "Width" } else { "Height" };
        if !value.is_finite() || value <= 0.0 {
            return Err(format!("{name} must be a positive finite number."));
        }
        let (min_mm, max_mm) = if is_width {
            (MIN_WIDTH_MM, MAX_WIDTH_MM)
        } else {
            (MIN_HEIGHT_MM, MAX_HEIGHT_MM)
        };
        let mm = unit.to_mm(value);
        // Allow half a displayed rounding step (0.005 in ≈ 0.13 mm) at the boundary
        // so round-tripping formatted min/max values in inch mode succeeds cleanly.
        let tol = match unit {
            FigureUnit::Mm => 0.05,
            FigureUnit::In => 0.15,
        };
        if mm < min_mm - tol || mm > max_mm + tol {
            return Err(format!(
                "{name} must be between {} and {} {}.",
                unit.format_mm(min_mm),
                unit.format_mm(max_mm),
                unit.label()
            ));
        }
        Ok(mm.clamp(min_mm, max_mm))
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct FigureSummary {
    pub width_mm: f64,
    pub height_mm: f64,
    pub width_pt: f64,
    pub height_pt: f64,
    pub insets_drawn: usize,
    pub structure_drawn: bool,
    pub contour_segments: usize,
    pub contours_floor_raised: bool,
    pub omitted_labels: usize,
    pub is_2d: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rgb(u8, u8, u8);

impl Rgb {
    const WHITE: Self = Self(255, 255, 255);
    const INK: Self = Self(32, 41, 57);
    const BLUE: Self = Self(36, 94, 234);
    const CORAL: Self = Self(190, 72, 84);
    const TEAL: Self = Self(0, 124, 105);
    const INTEGRAL: Self = Self(19, 118, 105);
    const WARN: Self = Self(134, 70, 7);
    const RULE: Self = Self(100, 116, 139);
    const LIGHT_RULE: Self = Self(180, 190, 204);
    const GUIDE: Self = Self(235, 239, 244);
    const CARD_BORDER: Self = Self(208, 215, 226);
    const CARD_BG: Self = Self(252, 253, 255);
    const MUTED: Self = Self(83, 96, 117);

    const STACK_PALETTE: [Self; 8] = [
        Self(124, 58, 237), // Violet
        Self(29, 78, 216),  // Royal Blue
        Self(15, 118, 110), // Teal
        Self(220, 38, 38),  // Crimson
        Self(180, 83, 9),   // Ochre
        Self(67, 56, 202),  // Indigo
        Self(190, 24, 93),  // Magenta
        Self(71, 85, 105),  // Slate
    ];

    const fn stack(slot: usize) -> Self {
        Self::STACK_PALETTE[slot % Self::STACK_PALETTE.len()]
    }

    fn blend_white(self, alpha: f32) -> Self {
        let a = alpha.clamp(0.0, 1.0);
        let mix = |c: u8| (f32::from(c) * a + 255.0 * (1.0 - a)).round() as u8;
        Self(mix(self.0), mix(self.1), mix(self.2))
    }

    fn hex(self) -> String {
        format!("#{:02x}{:02x}{:02x}", self.0, self.1, self.2)
    }

    fn pdf_rgb(self) -> (f32, f32, f32) {
        (
            f32::from(self.0) / 255.0,
            f32::from(self.1) / 255.0,
            f32::from(self.2) / 255.0,
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Align {
    Start,
    Middle,
    End,
}

#[derive(Clone, Debug)]
enum PathCmd {
    Move(f32, f32),
    Line(f32, f32),
    Cubic(f32, f32, f32, f32, f32, f32),
    Close,
}

#[derive(Clone, Debug)]
enum Item {
    Rect {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
        rx: f32,
        fill: Option<Rgb>,
        stroke: Option<Rgb>,
        stroke_width: f32,
    },
    Line {
        x1: f32,
        y1: f32,
        x2: f32,
        y2: f32,
        stroke: Rgb,
        stroke_width: f32,
        dash: Option<[f32; 2]>,
    },
    Polyline {
        points: Vec<(f32, f32)>,
        closed: bool,
        fill: Option<Rgb>,
        stroke: Option<Rgb>,
        stroke_width: f32,
        dash: Option<[f32; 2]>,
    },
    Circle {
        cx: f32,
        cy: f32,
        r: f32,
        fill: Option<Rgb>,
        stroke: Option<Rgb>,
        stroke_width: f32,
    },
    Path {
        commands: Vec<PathCmd>,
        fill: Option<Rgb>,
        stroke: Option<Rgb>,
        stroke_width: f32,
        dash: Option<[f32; 2]>,
        round_cap: bool,
    },
    Text {
        x: f32,
        y: f32,
        text: String,
        size: f32,
        color: Rgb,
        align: Align,
        bold: bool,
    },
    ClipRect {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
        items: Vec<Item>,
    },
    Group {
        id: &'static str,
        items: Vec<Item>,
    },
}

pub struct FigureScene {
    pub width_mm: f64,
    pub height_mm: f64,
    pub width_pt: f32,
    pub height_pt: f32,
    pub summary: FigureSummary,
    items: Vec<Item>,
}

/// An additional 1D spectrum overlaid or stacked alongside the active spectrum.
pub struct FigureOverlay<'a> {
    pub data: &'a Dataset,
    pub label: String,
    pub slot: usize,
}

/// Snapshot of workspace data needed to build a figure for the active document.
pub struct FigureInput<'a> {
    pub doc: &'a Document,
    pub molecule: Option<&'a Molecule>,
    pub active_label: String,
    pub overlays_1d: Vec<FigureOverlay<'a>>,
    pub stack: crate::work::StackSettings,
    pub f2_trace: Option<&'a Dataset>,
    pub f1_trace: Option<&'a Dataset>,
    pub assignments_1d: Vec<(f64, String, bool)>,
    pub manual_cross_2d: Vec<(f64, f64, String)>,
}

impl<'a> FigureInput<'a> {
    pub fn from_workspace(ws: &'a Workspace) -> Option<Self> {
        let doc = ws.docs.get(ws.active)?;
        let s = &doc.spectrum;
        let mut assignments_1d = Vec::new();
        let mut manual_cross_2d = Vec::new();
        let mut overlays_1d = Vec::new();
        if s.axes.len() == 1 {
            for &idx in &ws.overlays {
                if let Some(other) = ws.docs.get(idx)
                    && other.spectrum.axes.len() == 1
                {
                    overlays_1d.push(FigureOverlay {
                        data: other.spectrum.as_ref(),
                        label: ws.trace_label_for(idx),
                        slot: ws.overlay_color_slot(idx),
                    });
                }
            }
            let tol = doc.annotation_tol();
            let mut seen_manual = Vec::new();
            for m in &doc.manual_assignments {
                if m.indirect_ppm.is_some() {
                    continue;
                }
                if seen_manual.iter().any(|&p: &f64| (p - m.ppm).abs() <= tol) {
                    continue;
                }
                seen_manual.push(m.ppm);
                if let Some(label) = doc.format_manual_atoms(m.ppm, None, ws.molecule.as_ref()) {
                    assignments_1d.push((m.ppm, label, true));
                }
            }
            if let Some(a) = &doc.analysis {
                for (i, spin) in a.fit.system.spins.iter().enumerate() {
                    if a.fit.support[i] < 0.4 {
                        continue;
                    }
                    let site_atom = a.prediction.atom_ids[i][0];
                    if doc
                        .manual_assignments_at(spin.ppm, None)
                        .contains(&site_atom)
                    {
                        continue;
                    }
                    let mut label = crate::simulation::site_label(ws, &a.prediction, i);
                    if a.conflict() {
                        label.push('?');
                    }
                    assignments_1d.push((spin.ppm, label, false));
                }
            }
        } else if s.axes.len() == 2 {
            let tol = doc.annotation_tol();
            let y_tol = doc.indirect_annotation_tol();
            let mut seen: Vec<(f64, f64)> = Vec::new();
            for m in &doc.manual_assignments {
                let Some(y) = m.indirect_ppm else {
                    continue;
                };
                if seen
                    .iter()
                    .any(|&(sx, sy)| (sx - m.ppm).abs() <= tol && (sy - y).abs() <= y_tol)
                {
                    continue;
                }
                seen.push((m.ppm, y));
                if let Some(label) = doc.format_manual_atoms(m.ppm, Some(y), ws.molecule.as_ref()) {
                    manual_cross_2d.push((m.ppm, y, label));
                }
            }
        }
        let linked_molecule = ws.molecule.as_ref().filter(|_| {
            ws.docs.len() == 1
                || ws.is_linked(doc)
                || doc.analysis.is_some()
                || !doc.manual_assignments.is_empty()
        });
        let (f2_trace, f1_trace) = if s.axes.len() == 2 {
            (
                ws.resolved_2d_trace(doc, 0).map(|(_, ds)| ds.as_ref()),
                ws.resolved_2d_trace(doc, 1).map(|(_, ds)| ds.as_ref()),
            )
        } else {
            (None, None)
        };
        Some(Self {
            doc,
            molecule: linked_molecule,
            active_label: ws.trace_label_for(ws.active),
            overlays_1d,
            stack: ws.stack.clamped(),
            f2_trace,
            f1_trace,
            assignments_1d,
            manual_cross_2d,
        })
    }
}

#[derive(Clone, Copy)]
struct AxisScale<'a> {
    axis: &'a Axis,
    samples: [f64; 2],
    origin: f32,
    length: f32,
}

impl<'a> AxisScale<'a> {
    fn from_view(axis: &'a Axis, range: [f64; 2], origin: f32, length: f32) -> Self {
        let max_i = axis.points.saturating_sub(1) as f64;
        Self {
            axis,
            samples: [
                range[0].clamp(0.0, 1.0) * max_i,
                range[1].clamp(0.0, 1.0) * max_i,
            ],
            origin,
            length,
        }
    }

    fn from_ppm_window(axis: &'a Axis, hi_ppm: f64, lo_ppm: f64, origin: f32, length: f32) -> Self {
        let max_i = axis.points.saturating_sub(1) as f64;
        let step = axis.step_ppm().max(1e-12);
        let s0 = ((axis.ppm(0) - hi_ppm) / step).clamp(0.0, max_i);
        let s1 = ((axis.ppm(0) - lo_ppm) / step).clamp(0.0, max_i);
        let (a, b) = if s1 > s0 + 1.0 {
            (s0, s1)
        } else {
            (s0, (s0 + 2.0).min(max_i))
        };
        Self {
            axis,
            samples: [a, b],
            origin,
            length,
        }
    }

    fn indices(self) -> std::ops::RangeInclusive<usize> {
        let max_i = self.axis.points.saturating_sub(1);
        let a = (self.samples[0].floor().max(0.0) as usize).min(max_i);
        let b = (self.samples[1].ceil().max(0.0) as usize).min(max_i);
        a..=b.max(a)
    }

    fn pixel(self, sample: f64) -> f32 {
        let [a, b] = self.samples;
        let span = (b - a).max(1e-9);
        self.origin + self.length * ((sample - a) / span) as f32
    }

    fn sample(self, pos: f32) -> f64 {
        let [a, b] = self.samples;
        let frac = if self.length.abs() > 1e-9 {
            ((pos - self.origin) / self.length).clamp(0.0, 1.0) as f64
        } else {
            0.0
        };
        a + frac * (b - a)
    }

    fn ppm(self, pos: f32) -> f64 {
        self.axis.ppm(0) - self.sample(pos) * self.axis.step_ppm()
    }

    fn at_ppm(self, ppm: f64) -> f32 {
        let step = self.axis.step_ppm().max(1e-12);
        self.pixel((self.axis.ppm(0) - ppm) / step)
    }

    fn ppm_span(self) -> f64 {
        (self.samples[1] - self.samples[0]).abs() * self.axis.step_ppm()
    }

    fn aligned(self, axis: &'a Axis) -> Option<Self> {
        if axis.points < 2 {
            return None;
        }
        let step = axis.step_ppm();
        if !step.is_finite() || step <= 0.0 {
            return None;
        }
        let left = self.at_ppm(axis.ppm(0)).max(self.origin);
        let right = self
            .at_ppm(axis.ppm(axis.points - 1))
            .min(self.origin + self.length);
        (right > left).then(|| Self {
            axis,
            samples: [left, right]
                .map(|p| ((axis.ppm(0) - self.ppm(p)) / step).clamp(0.0, (axis.points - 1) as f64)),
            origin: left,
            length: right - left,
        })
    }

    fn ticks(self, spacing_pt: f32) -> Vec<(f32, Option<String>)> {
        let hi = self.ppm(self.origin);
        let lo = self.ppm(self.origin + self.length);
        let (lo, hi) = if lo <= hi { (lo, hi) } else { (hi, lo) };
        let span = (hi - lo).max(1e-9);
        let target = span * f64::from(spacing_pt / self.length.abs().max(1.0));
        let magnitude = 10_f64.powf(target.log10().floor());
        let step = [1.0, 2.0, 5.0, 10.0]
            .into_iter()
            .map(|v| v * magnitude)
            .find(|&v| v >= target)
            .unwrap_or(magnitude * 10.0);
        let digits = (-step.log10().floor()).max(0.0) as usize;
        let minor = step / 5.0;
        let n_lo = (lo / minor).ceil() as i64;
        let n_hi = (hi / minor).floor() as i64;
        if n_hi - n_lo > 400 {
            return Vec::new();
        }
        (n_lo..=n_hi)
            .map(|n| {
                let mut value = n as f64 * minor;
                if value.abs() < minor * 1e-6 {
                    value = 0.0;
                }
                let text = (n.rem_euclid(5) == 0).then(|| format!("{value:.digits$}"));
                (self.at_ppm(value), text)
            })
            .collect()
    }
}

fn measure_text(text: &str, size: f32) -> f32 {
    let style = RSTYLE.text_style();
    text.chars()
        .map(|c| rstyle::glyph_metrics(c, &style).1 * size)
        .sum()
}

fn pretty_nucleus(nucleus: &str) -> String {
    match nucleus {
        "1H" => "¹H".into(),
        "13C" => "¹³C".into(),
        "19F" => "¹⁹F".into(),
        "31P" => "³¹P".into(),
        "15N" => "¹⁵N".into(),
        "29Si" => "²⁹Si".into(),
        "11B" => "¹¹B".into(),
        other => other.to_owned(),
    }
}

fn pretty_solvent(v: &str) -> String {
    v.replace("CDCl3", "CDCl₃")
        .replace("DMSO-d6", "DMSO-d₆")
        .replace("D2O", "D₂O")
        .replace("CD3", "CD₃")
        .replace("C6D6", "C₆D₆")
        .replace("CD2Cl2", "CD₂Cl₂")
}

fn axis_title(axis: &Axis) -> String {
    if axis.nucleus.is_empty() {
        "δ (ppm)".into()
    } else {
        format!("{} δ (ppm)", pretty_nucleus(&axis.nucleus))
    }
}

fn subscript_digits(n: usize) -> String {
    n.to_string()
        .chars()
        .map(|c| match c {
            '0' => '₀',
            '1' => '₁',
            '2' => '₂',
            '3' => '₃',
            '4' => '₄',
            '5' => '₅',
            '6' => '₆',
            '7' => '₇',
            '8' => '₈',
            '9' => '₉',
            _ => c,
        })
        .collect()
}

fn superscript_charge(charge: i32) -> String {
    if charge == 0 {
        return String::new();
    }
    let sign = if charge > 0 { '⁺' } else { '⁻' };
    let mag = charge.unsigned_abs();
    if mag == 1 {
        return sign.to_string();
    }
    let digits: String = mag
        .to_string()
        .chars()
        .map(|c| match c {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => c,
        })
        .collect();
    format!("{digits}{sign}")
}

fn molecule_formula(m: &Molecule) -> String {
    let mut counts = std::collections::BTreeMap::<&str, usize>::new();
    let mut charge = 0_i32;
    for atom in &m.atoms {
        *counts.entry(atom.element.as_str()).or_insert(0) += 1;
        *counts.entry("H").or_insert(0) += atom.hydrogens;
        charge += i32::from(atom.charge);
    }
    let mut elements: Vec<(&str, usize)> = counts.into_iter().collect();
    if elements.iter().any(|&(s, _)| s == "C") {
        elements.sort_by_key(|&(s, _)| match s {
            "C" => 0,
            "H" => 1,
            _ => 2,
        });
    }
    let mut out = String::new();
    for (el, n) in elements {
        if n > 0 {
            out.push_str(el);
            if n > 1 {
                out.push_str(&subscript_digits(n));
            }
        }
    }
    let unentered_metal = !m.attachments.is_empty()
        && m.atoms
            .iter()
            .any(|a| renmr::structure::is_metal(&a.element) && a.charge == 0);
    if charge != 0 && !unentered_metal && !out.is_empty() {
        out = format!("[{out}]{}", superscript_charge(charge));
    }
    out
}

fn fit_text_width(text: &str, size: f32, max_width: f32) -> String {
    if measure_text(text, size) <= max_width {
        return text.to_owned();
    }
    let mut out = String::new();
    for c in text.chars() {
        let mut candidate = out.clone();
        candidate.push(c);
        candidate.push('…');
        if measure_text(&candidate, size) > max_width {
            break;
        }
        out.push(c);
    }
    if out.is_empty() {
        "…".into()
    } else {
        out.push('…');
        out
    }
}

fn header_title(doc: &Document, molecule: Option<&Molecule>) -> String {
    let s = &doc.spectrum;
    let mut parts = Vec::new();
    if s.axes.len() == 1 {
        let nuc = pretty_nucleus(&s.axes[0].nucleus);
        let freq = if s.axes[0].frequency_mhz > 0.0 {
            format!("{:.0} MHz", s.axes[0].frequency_mhz)
        } else {
            String::new()
        };
        let solv = pretty_solvent(s.solvent.trim());
        let meta = match (freq.is_empty(), solv.is_empty()) {
            (false, false) => format!(" ({freq}, {solv})"),
            (false, true) => format!(" ({freq})"),
            (true, false) => format!(" ({solv})"),
            (true, true) => String::new(),
        };
        let prefix = if doc.difference.is_some() {
            "Difference "
        } else {
            ""
        };
        parts.push(format!("{prefix}{nuc} NMR{meta}"));
    } else {
        let f2 = pretty_nucleus(&s.axes[0].nucleus);
        let f1 = pretty_nucleus(&s.axes[1].nucleus);
        let exp = if s.experiment.trim().is_empty() {
            "2D NMR".to_owned()
        } else {
            s.experiment.to_uppercase()
        };
        let freq = if s.axes[0].frequency_mhz > 0.0 {
            format!("{:.0} MHz", s.axes[0].frequency_mhz)
        } else {
            String::new()
        };
        let solv = pretty_solvent(s.solvent.trim());
        let meta = match (freq.is_empty(), solv.is_empty()) {
            (false, false) => format!(" ({freq}, {solv})"),
            (false, true) => format!(" ({freq})"),
            (true, false) => format!(" ({solv})"),
            (true, true) => String::new(),
        };
        parts.push(format!("{f2}–{f1} {exp}{meta}"));
    }
    if let Some(m) = molecule {
        let formula = molecule_formula(m);
        if !formula.is_empty() {
            parts.push(formula);
        }
    }
    parts.join("  ·  ")
}

/// Build the complete publication-ready vector scene for the given document.
pub fn build_scene(input: &FigureInput<'_>, opts: &FigureOptions) -> FigureScene {
    build_scene_with_budget(input, opts, EXPORT_MAX_CONTOUR_SEGMENTS)
}

/// Build a vector scene with an explicit 2D contour segment cap (lower for live previews).
pub fn build_scene_with_budget(
    input: &FigureInput<'_>,
    opts: &FigureOptions,
    max_contour_segments: usize,
) -> FigureScene {
    let width_mm = opts.width_mm.clamp(MIN_WIDTH_MM, MAX_WIDTH_MM);
    let height_mm = opts.height_mm.clamp(MIN_HEIGHT_MM, MAX_HEIGHT_MM);
    let width_pt = (width_mm * PT_PER_MM) as f32;
    let height_pt = (height_mm * PT_PER_MM) as f32;
    let is_2d = input.doc.spectrum.axes.len() >= 2;
    let mut summary = FigureSummary {
        width_mm,
        height_mm,
        width_pt: f64::from(width_pt),
        height_pt: f64::from(height_pt),
        is_2d,
        ..Default::default()
    };

    let mut items = vec![Item::Rect {
        x: 0.0,
        y: 0.0,
        w: width_pt,
        h: height_pt,
        rx: 0.0,
        fill: Some(Rgb::WHITE),
        stroke: None,
        stroke_width: 0.0,
    }];

    let pad = (width_pt.min(height_pt) * 0.032).clamp(6.0, 12.0);
    let mut top_y = pad;

    if opts.show_title {
        let max_title_w = (width_pt - 2.0 * pad).max(40.0);
        let mut title_size = (height_pt * 0.034).clamp(6.4, 9.2);
        let raw_title = header_title(
            input.doc,
            opts.show_structure.then_some(input.molecule).flatten(),
        );
        let measured = measure_text(&raw_title, title_size);
        if measured > max_title_w && measured > 0.0 {
            title_size = (title_size * (max_title_w / measured)).max(5.5);
        }
        let fitted = fit_text_width(&raw_title, title_size, max_title_w);
        items.push(Item::Group {
            id: "header",
            items: vec![Item::Text {
                x: pad,
                y: top_y + title_size * 0.85,
                text: fitted,
                size: title_size,
                color: Rgb::INK,
                align: Align::Start,
                bold: true,
            }],
        });
        top_y += title_size + 5.0;
    }

    let body = Rectangle::new(
        Point::new(pad, top_y),
        Size::new(
            (width_pt - 2.0 * pad).max(40.0),
            (height_pt - top_y - pad).max(30.0),
        ),
    );

    if is_2d {
        build_2d(
            input,
            opts,
            body,
            max_contour_segments,
            &mut items,
            &mut summary,
        );
    } else {
        build_1d(input, opts, body, &mut items, &mut summary);
    }

    FigureScene {
        width_mm,
        height_mm,
        width_pt,
        height_pt,
        summary,
        items,
    }
}

fn multiplet_complexity(doc: &Document, g: &Multiplet) -> usize {
    let code = doc.display_multiplet_code(g);
    let j_count = doc.display_j_values(g).len();
    let by_code = match code {
        "s" | "br s" => 1,
        "d" | "br d" => 2,
        "t" => 3,
        "q" | "dd" => 4,
        "dt" | "td" => 6,
        "ddd" | "m" | "br m" => 5,
        _ => 2,
    };
    by_code.max(if j_count > 0 { 2 } else { 1 }) + g.additional_lines.min(4)
}

fn select_insets<'a>(
    input: &'a FigureInput<'a>,
    x: AxisScale<'_>,
    max_insets: usize,
) -> Vec<&'a Multiplet> {
    if max_insets == 0 || x.ppm_span() < 1.8 {
        return Vec::new();
    }
    let hi_ppm = x.ppm(x.origin);
    let lo_ppm = x.ppm(x.origin + x.length);
    let tagged = input.doc.tagged_intervals();
    let max_area = input
        .doc
        .groups
        .iter()
        .filter(|g| g.ppm >= lo_ppm && g.ppm <= hi_ppm)
        .map(|g| g.area.abs())
        .fold(0.0_f64, f64::max);
    let mut candidates: Vec<(&Multiplet, bool, usize, f64)> = input
        .doc
        .groups
        .iter()
        .filter(|g| {
            let [a, b] = g.interval_ppm;
            let assigned = input
                .assignments_1d
                .iter()
                .any(|(ppm, _, _)| *ppm >= a.min(b) && *ppm <= a.max(b));
            let significant = assigned || max_area <= 0.0 || g.area.abs() >= max_area * 0.08;
            multiplet_complexity(input.doc, g) >= 2
                && significant
                && g.ppm >= lo_ppm
                && g.ppm <= hi_ppm
                && !tagged
                    .iter()
                    .any(|([ta, tb], _)| g.ppm >= ta.min(*tb) && g.ppm <= ta.max(*tb))
        })
        .map(|g| {
            let [a, b] = g.interval_ppm;
            let assigned = input
                .assignments_1d
                .iter()
                .any(|(ppm, _, _)| *ppm >= a.min(b) && *ppm <= a.max(b));
            (
                g,
                assigned,
                multiplet_complexity(input.doc, g),
                g.area.abs(),
            )
        })
        .collect();
    candidates.sort_by(|a, b| {
        b.1.cmp(&a.1)
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| b.3.total_cmp(&a.3))
    });
    let mut chosen: Vec<&Multiplet> = candidates
        .into_iter()
        .take(max_insets)
        .map(|(g, _, _, _)| g)
        .collect();
    chosen.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
    chosen
}

fn build_1d(
    input: &FigureInput<'_>,
    opts: &FigureOptions,
    body: Rectangle,
    out: &mut Vec<Item>,
    summary: &mut FigureSummary,
) {
    let doc = input.doc;
    let data = &doc.spectrum;
    if data.axes.is_empty() || data.data.is_empty() {
        return;
    }
    let view = if opts.use_current_view {
        doc.view
    } else {
        View::default()
    };

    let full_x = AxisScale::from_view(&data.axes[0], view.x, body.x, body.width);
    let max_insets = if !opts.show_insets || body.height < 110.0 {
        0
    } else if body.width >= 340.0 {
        3
    } else if body.width >= 200.0 {
        2
    } else {
        1
    };
    let insets = select_insets(input, full_x, max_insets);
    let has_structure = opts.show_structure && input.molecule.is_some();

    let show_integrals_pre = opts.show_integrals && !doc.regions.is_empty();
    let has_fit_pre = opts.show_fit && doc.analysis.is_some();
    let min_main_body =
        76.0 + if show_integrals_pre { 18.0 } else { 0.0 } + if has_fit_pre { 20.0 } else { 0.0 };

    let mut plot_top = body.y;
    if has_structure || !insets.is_empty() {
        let max_band = (body.height - min_main_body - 6.0).min(82.0);
        let band_h = (body.height * 0.30).min(max_band);
        if band_h >= 34.0 {
            let gutter = 6.0_f32;
            let mut cursor_x = body.x;
            let mut remaining_w = body.width;
            if has_structure && let Some(mol) = input.molecule {
                let struct_w = if insets.is_empty() {
                    (body.width * 0.42).clamp(64.0, 170.0)
                } else {
                    (body.width * 0.30).clamp(62.0, 145.0)
                };
                let rect =
                    Rectangle::new(Point::new(cursor_x, plot_top), Size::new(struct_w, band_h));
                let mut group = Vec::new();
                if draw_structure_card(mol, rect, &mut group) {
                    summary.structure_drawn = true;
                    out.push(Item::Group {
                        id: "structure",
                        items: group,
                    });
                    cursor_x += struct_w + gutter;
                    remaining_w = (remaining_w - struct_w - gutter).max(0.0);
                }
            }
            if !insets.is_empty() && remaining_w >= 48.0 {
                let n = insets.len();
                let inset_w = (remaining_w - gutter * (n.saturating_sub(1) as f32)) / n as f32;
                let sim_slice = opts
                    .show_fit
                    .then(|| doc.analysis.as_ref().map(|a| a.fit.simulated.as_slice()))
                    .flatten();
                let mut inset_items = Vec::new();
                for (idx, m) in insets.iter().enumerate() {
                    let ix = cursor_x + idx as f32 * (inset_w + gutter);
                    let rect = Rectangle::new(Point::new(ix, plot_top), Size::new(inset_w, band_h));
                    draw_multiplet_inset(input, m, sim_slice, rect, &mut inset_items);
                }
                summary.insets_drawn = insets.len();
                out.push(Item::Group {
                    id: "multiplet-insets",
                    items: inset_items,
                });
            }
            plot_top += band_h + 6.0;
        }
    }

    let tick_font = (body.height * 0.028).clamp(5.8, 7.5);
    let label_font = (body.height * 0.026).clamp(5.6, 7.2);

    // Filter overlays that actually overlap the visible sweep (keep zero-amplitude blank traces!).
    let active_overlays: &[FigureOverlay<'_>] = if opts.show_overlays {
        &input.overlays_1d
    } else {
        &[]
    };
    let probe_x = AxisScale::from_view(
        &data.axes[0],
        view.x,
        body.x + 2.0,
        (body.width - 4.0).max(30.0),
    );
    let same_scale =
        doc.difference.is_some() || input.stack.scale == crate::work::StackScale::TrueScale;
    let active_max = data.data.iter().map(|v| v.re.abs()).fold(0.0_f64, f64::max);
    let mut drawable_overlays: Vec<(&Dataset, f64, Rgb, &str)> = Vec::new();
    for ov in active_overlays {
        if probe_x.aligned(&ov.data.axes[0]).is_none() {
            continue;
        }
        let reference = ov
            .data
            .data
            .iter()
            .map(|v| v.re.abs())
            .fold(0.0_f64, f64::max);
        let factor = if same_scale || active_max <= 0.0 || reference <= 0.0 {
            1.0
        } else {
            active_max / reference
        };
        drawable_overlays.push((ov.data, factor, Rgb::stack(ov.slot), ov.label.as_str()));
    }
    let is_stacked =
        !drawable_overlays.is_empty() && input.stack.mode != crate::work::StackMode::Overlay;
    let show_overlay_legend =
        !drawable_overlays.is_empty() && input.stack.mode == crate::work::StackMode::Overlay;

    // Compact legend strip for Overlay figures so every colored trace is identified (I7).
    if show_overlay_legend {
        let leg_font = (tick_font * 0.88).clamp(4.8, 6.4);
        let mut leg_items = Vec::new();
        let mut cx = body.x + 2.0;
        let max_x = body.x + body.width - 2.0;
        let ly = plot_top + leg_font + 1.0;
        let mut entries: Vec<(Rgb, &str)> = Vec::with_capacity(1 + drawable_overlays.len());
        let active_name = if input.active_label.is_empty() {
            "Active"
        } else {
            input.active_label.as_str()
        };
        entries.push((Rgb::INK, active_name));
        for &(_, _, col, lbl) in &drawable_overlays {
            entries.push((col, if lbl.is_empty() { "Overlay" } else { lbl }));
        }
        let mut shown = 0_usize;
        for (idx, (col, raw_lbl)) in entries.iter().enumerate() {
            let remaining = entries.len() - idx;
            let budget = (max_x - cx - 14.0).min(88.0);
            if budget < 24.0 {
                if remaining > 0 && cx + 28.0 <= max_x {
                    let more = format!("+{remaining} more");
                    leg_items.push(Item::Text {
                        x: cx,
                        y: ly,
                        text: fit_text_width(&more, leg_font, (max_x - cx).max(16.0)),
                        size: leg_font,
                        color: Rgb::MUTED,
                        align: Align::Start,
                        bold: false,
                    });
                }
                break;
            }
            let text = fit_text_width(raw_lbl, leg_font, budget);
            let tw = measure_text(&text, leg_font);
            leg_items.push(Item::Line {
                x1: cx,
                y1: ly - leg_font * 0.34,
                x2: cx + 8.0,
                y2: ly - leg_font * 0.34,
                stroke: *col,
                stroke_width: 1.2,
                dash: None,
            });
            leg_items.push(Item::Text {
                x: cx + 10.5,
                y: ly,
                text,
                size: leg_font,
                color: *col,
                align: Align::Start,
                bold: idx == 0,
            });
            cx += 10.5 + tw + 8.0;
            shown += 1;
        }
        if shown > 0 {
            out.push(Item::Group {
                id: "overlay-legend",
                items: leg_items,
            });
            plot_top += leg_font + 5.5;
        }
    }

    let axis_band_h = 20.0_f32;
    let plot_area = Rectangle::new(
        Point::new(body.x + 2.0, plot_top),
        Size::new(
            (body.width - 4.0).max(30.0),
            (body.y + body.height - plot_top - axis_band_h).max(28.0),
        ),
    );
    let right = plot_area.x + plot_area.width;
    let bottom = plot_area.y + plot_area.height;
    let total_dx =
        if !drawable_overlays.is_empty() && input.stack.mode == crate::work::StackMode::Staggered {
            (plot_area.width * (f32::from(input.stack.stagger.min(35)) / 100.0))
                .min(plot_area.width * 0.35)
        } else {
            0.0
        };
    let axis_w = (plot_area.width - total_dx).max(30.0);
    let axis_right = plot_area.x + axis_w;
    let x = AxisScale::from_view(&data.axes[0], view.x, plot_area.x, axis_w);

    // Axis ticks & subtle vertical grid
    let mut axis_items = Vec::new();
    let ticks = x.ticks((axis_w / 7.5).clamp(28.0, 52.0));
    let mut last_label_x = axis_right + 100.0;
    for (px, maybe_val) in &ticks {
        if *px < plot_area.x - 0.5 || *px > axis_right + 0.5 {
            continue;
        }
        let tick_len = if maybe_val.is_some() { 3.5 } else { 1.8 };
        axis_items.push(Item::Line {
            x1: *px,
            y1: bottom,
            x2: *px,
            y2: bottom + tick_len,
            stroke: Rgb::RULE,
            stroke_width: 0.55,
            dash: None,
        });
        if let Some(val) = maybe_val {
            axis_items.push(Item::Line {
                x1: *px,
                y1: plot_area.y,
                x2: *px,
                y2: bottom,
                stroke: Rgb::GUIDE,
                stroke_width: 0.5,
                dash: None,
            });
            let half = measure_text(val, tick_font) * 0.5 + 3.0;
            if *px >= plot_area.x + half - 2.0
                && *px + half < axis_right - 34.0
                && (last_label_x - *px).abs() >= half * 2.0
            {
                axis_items.push(Item::Text {
                    x: *px,
                    y: bottom + tick_len + tick_font + 1.5,
                    text: val.clone(),
                    size: tick_font,
                    color: Rgb::MUTED,
                    align: Align::Middle,
                    bold: false,
                });
                last_label_x = *px;
            }
        }
    }
    axis_items.push(Item::Line {
        x1: plot_area.x,
        y1: bottom,
        x2: axis_right,
        y2: bottom,
        stroke: Rgb::RULE,
        stroke_width: 0.65,
        dash: None,
    });
    axis_items.push(Item::Text {
        x: axis_right,
        y: bottom + 3.5 + tick_font + 1.5,
        text: axis_title(&data.axes[0]),
        size: tick_font,
        color: Rgb::INK,
        align: Align::End,
        bold: false,
    });
    out.push(Item::Group {
        id: "axes",
        items: axis_items,
    });

    // Vertical geometry inside plot_area
    let int_font = (tick_font * 0.92).clamp(5.2, 6.8);
    let show_integrals = opts.show_integrals && !doc.regions.is_empty() && !is_stacked;
    let integral_footer = if show_integrals {
        (int_font + 10.0).max(16.0).min(plot_area.height * 0.30)
    } else {
        0.0
    };
    let end = bottom - integral_footer;

    let sim_and_res = (opts.show_fit && !is_stacked)
        .then(|| {
            doc.analysis
                .as_ref()
                .map(|a| (a.fit.simulated.as_slice(), a.fit.residual.as_slice()))
        })
        .flatten();
    let desired_res_h = (end - plot_area.y) * 0.22;
    let draw_residual = sim_and_res.is_some() && desired_res_h >= 16.0;
    let main_end = if draw_residual {
        end - desired_res_h
    } else {
        end
    };

    let integral_strip_h = if show_integrals && main_end - plot_area.y >= 88.0 {
        16.0
    } else {
        0.0
    };
    let label_top = plot_area.y + integral_strip_h;
    let one_line_need = label_font + 2.5 + 6.5;
    let two_line_need = label_font * 2.0 + 3.0 + 6.5;
    let label_pad = if !opts.show_labels || doc.peaks.is_empty() || is_stacked {
        4.0
    } else if !input.assignments_1d.is_empty() || doc.groups.len() >= 4 {
        two_line_need
            .max(24.0)
            .min(((main_end - label_top) * 0.42).max(one_line_need))
    } else {
        one_line_need
            .max(18.0)
            .min(((main_end - label_top) * 0.36).max(one_line_need))
    };
    let trace_top = (label_top + label_pad).min((main_end - 8.0).max(label_top));

    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for i in x.indices() {
        let v = data.data[i].re;
        lo = lo.min(v);
        hi = hi.max(v);
        if let Some((sim, _)) = sim_and_res
            && let Some(&sv) = sim.get(i)
        {
            lo = lo.min(sv);
            hi = hi.max(sv);
        }
    }
    let mut overlay_specs: Vec<(&Dataset, f64, Rgb, &str)> = Vec::new();
    for &(other, factor, color, lbl) in &drawable_overlays {
        let Some(aligned) = x.aligned(&other.axes[0]) else {
            continue;
        };
        for i in aligned.indices() {
            let v = other.data[i].re * factor;
            lo = lo.min(v);
            hi = hi.max(v);
        }
        overlay_specs.push((other, factor, color, lbl));
    }
    let extent = if hi > lo { hi - lo } else { 1.0 };
    let trace_h = (main_end - trace_top - 4.0).max(8.0);
    let zero = trace_top + trace_h * (hi / extent) as f32;
    let y_scale = f64::from(trace_h * view.gain) / extent;
    let value_y = |v: f64| (zero - (v * y_scale) as f32).clamp(trace_top, main_end);

    // Integrals (curves + bottom brackets + normalized H values)
    if show_integrals {
        let mut int_items = Vec::new();
        let mut curves = Vec::new();
        let mut labels = Vec::new();
        let (mut min_a, mut max_a) = (0.0_f64, 0.0_f64);
        let scale_factor = doc.integral_scale();
        for (index, &(a, b, area_val)) in doc.regions.iter().enumerate() {
            let check = doc.region_checks.get(index).copied().flatten();
            let caution =
                check.is_some_and(|c| c.high_edges.contains(&true) || c.baseline_sensitive);
            let hi_r = a.max(b);
            let lo_r = a.min(b);
            min_a = min_a.min(area_val);
            max_a = max_a.max(area_val);
            let l = x.at_ppm(hi_r).max(plot_area.x);
            let r = x.at_ppm(lo_r).min(right);
            if l >= r {
                continue;
            }
            labels.push(((l + r) * 0.5, area_val, caution));
            int_items.push(Item::Rect {
                x: l,
                y: plot_area.y,
                w: r - l,
                h: main_end - plot_area.y,
                rx: 0.0,
                fill: Some(Rgb::INTEGRAL.blend_white(0.05)),
                stroke: None,
                stroke_width: 0.0,
            });
            if integral_strip_h > 0.0 {
                let mut prev = hi_r;
                let mut sum = 0.0;
                let steps = ((r - l) * 1.5).ceil().clamp(4.0, 240.0) as usize;
                let mut pts = Vec::with_capacity(steps + 1);
                for k in 0..=steps {
                    let px = l + (r - l) * (k as f32 / steps as f32);
                    let ppm = x.ppm(px).clamp(lo_r, hi_r);
                    sum += process::integrate(data, prev, ppm);
                    prev = ppm;
                    min_a = min_a.min(sum);
                    max_a = max_a.max(sum);
                    pts.push((px, sum));
                }
                curves.push(pts);
            }
            int_items.push(Item::Line {
                x1: l,
                y1: end + 3.0,
                x2: r,
                y2: end + 3.0,
                stroke: Rgb::INTEGRAL,
                stroke_width: 0.65,
                dash: None,
            });
            for px in [x.at_ppm(hi_r), x.at_ppm(lo_r)] {
                if px >= plot_area.x && px <= right {
                    int_items.push(Item::Line {
                        x1: px,
                        y1: end,
                        x2: px,
                        y2: end + 3.0,
                        stroke: Rgb::INTEGRAL,
                        stroke_width: 0.65,
                        dash: None,
                    });
                }
            }
        }
        if max_a > min_a {
            for pts in curves {
                let poly: Vec<(f32, f32)> = pts
                    .into_iter()
                    .map(|(px, sum)| {
                        let frac = ((max_a - sum) / (max_a - min_a)) as f32;
                        (px, plot_area.y + 1.5 + (integral_strip_h - 4.0) * frac)
                    })
                    .collect();
                int_items.push(Item::Polyline {
                    points: poly,
                    closed: false,
                    fill: None,
                    stroke: Some(Rgb::INTEGRAL),
                    stroke_width: 0.7,
                    dash: None,
                });
            }
        }
        let mut reqs = Vec::new();
        let mut texts = Vec::new();
        labels.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
        for (px, area_val, caution) in labels {
            let mut txt = scale_factor.map_or_else(
                || "—".into(),
                |sc| crate::work::area_number(area_val * sc, 2),
            );
            if caution && scale_factor.is_some() {
                txt = format!("≈{txt}");
            }
            let half = measure_text(&txt, int_font) * 0.5 + 1.5;
            reqs.push(Caption {
                anchor: Point::new(px - plot_area.x, end + 3.0),
                half,
                height: int_font + 2.5,
            });
            texts.push((txt, if caution { Rgb::WARN } else { Rgb::INTEGRAL }));
        }
        let room = Size::new(plot_area.width, (bottom - end - 3.0).max(int_font + 5.0));
        let placed_ints = callouts::layout_with_clearance(&reqs, room, true, 2.0, |_, _| end);
        summary.omitted_labels += reqs.len().saturating_sub(placed_ints.len());
        for placed in placed_ints {
            let (text, color) = &texts[placed.index];
            for pair in placed.leader.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                if a != b {
                    int_items.push(Item::Line {
                        x1: plot_area.x + a.x,
                        y1: a.y,
                        x2: plot_area.x + b.x,
                        y2: b.y,
                        stroke: color.blend_white(0.65),
                        stroke_width: 0.5,
                        dash: None,
                    });
                }
            }
            int_items.push(Item::Text {
                x: plot_area.x + placed.rect.center_x(),
                y: placed.rect.center_y() + int_font * 0.34,
                text: text.clone(),
                size: int_font,
                color: *color,
                align: Align::Middle,
                bold: false,
            });
        }
        out.push(Item::Group {
            id: "integrals",
            items: int_items,
        });
    }

    if is_stacked && !overlay_specs.is_empty() {
        let count = 1 + overlay_specs.len();
        let avail = (main_end - trace_top - 6.0).max(16.0);
        let max_rise = avail * 0.84;
        let lane_step = (max_rise / (count - 1) as f32)
            * (f32::from(input.stack.spacing.clamp(20, 120)) / 120.0);
        let total_rise = lane_step * (count - 1) as f32;
        let headroom = (avail - total_rise).max(18.0).min(avail);
        let peak_height = headroom.min((lane_step * 1.65).max(28.0).min(avail));
        let stack_scale = f64::from(peak_height * view.gain) / extent;
        let neg_pad = peak_height * (-lo / extent).clamp(0.0, 1.0) as f32;
        let lo_z = (trace_top + total_rise + 4.0).min(main_end);
        let hi_z = (main_end - 3.0).max(lo_z);
        let bottom_zero = (main_end - 4.0 - neg_pad).clamp(lo_z, hi_z);
        let trace_font = (tick_font * 0.86).clamp(4.8, 6.2);
        let mut last_label_y: Option<f32> = None;
        let mut stack_items = Vec::new();
        if total_dx > 0.5 {
            stack_items.push(Item::Line {
                x1: plot_area.x + axis_w,
                y1: bottom_zero,
                x2: plot_area.x + total_dx + axis_w,
                y2: bottom_zero - total_rise,
                stroke: Rgb::LIGHT_RULE,
                stroke_width: 0.45,
                dash: None,
            });
        }
        let y_lo = (plot_area.y + 1.0).min(main_end);
        let y_hi = (main_end - 1.0).max(y_lo);
        let lbl_lo = (plot_area.y + trace_font + 1.0).min(main_end);
        let lbl_hi = (main_end - 1.0).max(lbl_lo);
        for k in (0..count).rev() {
            let frac = k as f32 / (count - 1) as f32;
            let ox = plot_area.x + total_dx * frac;
            let zero_k = bottom_zero - lane_step * k as f32;
            stack_items.push(Item::Line {
                x1: ox,
                y1: zero_k,
                x2: ox + axis_w,
                y2: zero_k,
                stroke: if k == 0 { Rgb::LIGHT_RULE } else { Rgb::GUIDE },
                stroke_width: 0.45,
                dash: None,
            });
            let y_k = |v: f64| (zero_k - (v * stack_scale) as f32).clamp(y_lo, y_hi);
            let (col, lbl_text) = if k == 0 {
                let pts = decimate_trace(x, |i| y_k(data.data[i].re), 2.0);
                stack_items.push(Item::Polyline {
                    points: pts,
                    closed: false,
                    fill: None,
                    stroke: Some(Rgb::INK),
                    stroke_width: 0.65,
                    dash: None,
                });
                (Rgb::INK, input.active_label.as_str())
            } else {
                let (other, factor, color, lbl) = overlay_specs[k - 1];
                let shifted = AxisScale::from_view(&data.axes[0], view.x, ox, axis_w);
                if let Some(aligned) = shifted.aligned(&other.axes[0]) {
                    let pts = decimate_trace(aligned, |i| y_k(other.data[i].re * factor), 2.0);
                    stack_items.push(Item::Polyline {
                        points: pts,
                        closed: false,
                        fill: None,
                        stroke: Some(color),
                        stroke_width: 0.6,
                        dash: None,
                    });
                }
                (color, lbl)
            };
            let ly = (zero_k - 2.5).clamp(lbl_lo, lbl_hi);
            if !lbl_text.is_empty()
                && last_label_y.is_none_or(|prev| (ly - prev).abs() >= trace_font + 3.0)
            {
                last_label_y = Some(ly);
                let fitted = fit_text_width(lbl_text, trace_font, (axis_w * 0.45).max(24.0));
                stack_items.push(Item::Text {
                    x: (ox + axis_w - 2.0).min(right - 1.0),
                    y: ly,
                    text: fitted,
                    size: trace_font,
                    color: col,
                    align: Align::End,
                    bold: false,
                });
            }
        }
        out.push(Item::Group {
            id: "stack-traces",
            items: vec![Item::ClipRect {
                x: plot_area.x,
                y: plot_area.y,
                w: plot_area.width,
                h: plot_area.height,
                items: stack_items,
            }],
        });
        return;
    }

    // Baseline + Traces (clipped to plot_area)
    let mut trace_items = vec![Item::Line {
        x1: plot_area.x,
        y1: zero,
        x2: axis_right,
        y2: zero,
        stroke: Rgb::LIGHT_RULE,
        stroke_width: 0.5,
        dash: None,
    }];
    for &(other, factor, color, _) in &overlay_specs {
        if let Some(aligned) = x.aligned(&other.axes[0]) {
            let ov_pts = decimate_trace(aligned, |i| value_y(other.data[i].re * factor), 2.0);
            trace_items.push(Item::Polyline {
                points: ov_pts,
                closed: false,
                fill: None,
                stroke: Some(color),
                stroke_width: 0.6,
                dash: None,
            });
        }
    }
    let exp_pts = decimate_trace(x, |i| value_y(data.data[i].re), 2.0);
    trace_items.push(Item::Polyline {
        points: exp_pts,
        closed: false,
        fill: None,
        stroke: Some(Rgb::INK),
        stroke_width: 0.7,
        dash: None,
    });
    if let Some((sim, res)) = sim_and_res {
        let sim_pts = decimate_trace(x, |i| value_y(sim[i]), 2.0);
        trace_items.push(Item::Polyline {
            points: sim_pts,
            closed: false,
            fill: None,
            stroke: Some(Rgb::BLUE),
            stroke_width: 0.65,
            dash: Some([2.5, 2.0]),
        });
        if draw_residual {
            let res_start = (main_end + 8.0).min(end - 4.0);
            let res_h = (end - res_start).max(2.0);
            let (res_lo, res_hi) = x.indices().fold((0.0_f64, 0.0_f64), |(lo, hi), i| {
                (lo.min(res[i]), hi.max(res[i]))
            });
            let res_max = res_hi.abs().max(res_lo.abs());
            let shared = res_max > 0.0
                && (res_hi - res_lo) * y_scale <= f64::from((res_h - 2.0).max(1.0))
                && res_max * y_scale > f64::from(res_h) * 0.28;
            let res_mid = if shared {
                let lo_m = (res_start + 1.0 + (res_hi * y_scale) as f32).min(end - 1.0);
                let hi_m = (end - 1.0 + (res_lo * y_scale) as f32).max(res_start + 1.0);
                if lo_m <= hi_m {
                    (res_start + res_h * 0.5).clamp(lo_m, hi_m)
                } else {
                    res_start + res_h * 0.5
                }
            } else {
                res_start + res_h * 0.5
            };
            let res_scale = if shared {
                y_scale
            } else if res_max > 0.0 {
                f64::from(res_h * 0.44 * view.gain) / res_max
            } else {
                0.0
            };
            let res_label = if res_max <= 0.0 || shared || y_scale <= 0.0 {
                "Residual · same scale as trace".into()
            } else {
                format!("Residual · ×{:.2} vs trace", res_scale / y_scale)
            };
            trace_items.push(Item::Line {
                x1: plot_area.x,
                y1: main_end,
                x2: right,
                y2: main_end,
                stroke: Rgb::GUIDE,
                stroke_width: 0.5,
                dash: None,
            });
            trace_items.push(Item::Line {
                x1: plot_area.x,
                y1: res_mid,
                x2: right,
                y2: res_mid,
                stroke: Rgb::LIGHT_RULE,
                stroke_width: 0.5,
                dash: None,
            });
            trace_items.push(Item::Text {
                x: plot_area.x + 2.0,
                y: main_end + 6.5,
                text: res_label,
                size: (tick_font * 0.85).clamp(5.0, 6.2),
                color: Rgb::CORAL,
                align: Align::Start,
                bold: false,
            });
            let res_pts = decimate_trace(
                x,
                |i| (res_mid - (res[i] * res_scale) as f32).clamp(res_start, end),
                2.0,
            );
            trace_items.push(Item::Polyline {
                points: res_pts,
                closed: false,
                fill: None,
                stroke: Some(Rgb::CORAL),
                stroke_width: 0.55,
                dash: None,
            });
        }
    }
    out.push(Item::Group {
        id: "spectrum-1d",
        items: vec![Item::ClipRect {
            x: plot_area.x,
            y: plot_area.y,
            w: plot_area.width,
            h: plot_area.height,
            items: trace_items,
        }],
    });

    // Peak & assignment callouts
    if opts.show_labels && !doc.peaks.is_empty() && trace_top > label_top + 4.0 {
        let mut callout_items = Vec::new();
        let tagged = doc.tagged_intervals();
        let carbon_solvent = crate::work::carbon_solvent(data, &doc.peaks);
        let overview =
            x.ppm_span() * data.axes[0].frequency_mhz / f64::from(plot_area.width) > 0.35;

        struct PeakCandidate {
            rank: (bool, u8),
            intensity: f64,
            ppm: f64,
            px: f32,
            site: Option<String>,
            manual: bool,
        }
        let mut peaks: Vec<PeakCandidate> = Vec::new();
        let mut add = |ppm: f64, site: Option<&str>, manual: bool, prio: u8| {
            let px = x.at_ppm(ppm);
            if px < plot_area.x || px > right {
                return;
            }
            let hi_i = x.sample(px - 2.0).floor().max(0.0) as usize;
            let lo_i = (x.sample(px + 2.0).ceil().max(0.0) as usize).min(data.data.len() - 1);
            let intensity = (hi_i..=lo_i.max(hi_i))
                .map(|i| {
                    data.data[i]
                        .re
                        .max(sim_and_res.map_or(0.0, |(s, _)| s.get(i).copied().unwrap_or(0.0)))
                })
                .fold(0.0_f64, f64::max);
            peaks.push(PeakCandidate {
                rank: (site.is_some(), prio),
                intensity,
                ppm,
                px,
                site: site.map(str::to_owned),
                manual,
            });
        };
        for (ppm, site, manual) in &input.assignments_1d {
            add(*ppm, Some(site), *manual, if *manual { 3 } else { 2 });
        }
        if let Some(center) = carbon_solvent {
            add(center, None, false, 1);
        }
        if overview {
            for g in &doc.groups {
                add(g.ppm, None, false, 1);
            }
        }
        for &ppm in &doc.peaks {
            if !overview
                || !doc
                    .groups
                    .iter()
                    .any(|g| (g.ppm - ppm).abs() * data.axes[0].frequency_mhz <= 16.0)
            {
                add(ppm, None, false, 0);
            }
        }
        peaks.sort_by(|a, b| {
            b.rank
                .cmp(&a.rank)
                .then_with(|| b.intensity.total_cmp(&a.intensity))
        });
        let mut kept: Vec<PeakCandidate> = Vec::new();
        for p in peaks {
            if !kept.iter().any(|q| (p.px - q.px).abs() < 4.5) {
                kept.push(p);
            }
        }

        let mut reqs = Vec::new();
        let mut vals = Vec::new();
        for PeakCandidate {
            intensity,
            ppm,
            px,
            site,
            manual,
            ..
        } in &kept
        {
            let sig_tag = tagged
                .iter()
                .find(|([a, b], _)| *ppm >= a.min(*b) && *ppm <= a.max(*b))
                .map(|(_, l)| *l);
            let (tag, color) = if let Some(st) = sig_tag {
                (st.to_owned(), Rgb::WARN)
            } else if let Some(s) = site {
                (
                    s.clone(),
                    if *manual {
                        Rgb::TEAL
                    } else if s.ends_with('?') {
                        Rgb::MUTED
                    } else {
                        Rgb::BLUE
                    },
                )
            } else if carbon_solvent.is_some_and(|c| (ppm - c).abs() < 0.02) {
                ("CDCl₃?".into(), Rgb::MUTED)
            } else {
                match crate::work::origin(data, *ppm) {
                    "Assumed TMS" => ("TMS?".into(), Rgb::MUTED),
                    "Assumed DSS" => ("DSS?".into(), Rgb::MUTED),
                    "Possible CHCl₃" => ("CHCl₃?".into(), Rgb::MUTED),
                    _ => (String::new(), Rgb::INK),
                }
            };
            let clean_ppm = if ppm.abs() < 0.0005 { 0.0 } else { *ppm };
            let val_str = format!("{clean_ppm:.2}");
            let w_val = measure_text(&val_str, label_font);
            let w_tag = if tag.is_empty() {
                0.0
            } else {
                measure_text(&tag, label_font)
            };
            let half = w_val.max(w_tag) * 0.5 + 1.8;
            let h = if tag.is_empty() {
                label_font + 2.5
            } else {
                label_font * 2.0 + 3.0
            };
            reqs.push(Caption {
                anchor: Point::new(*px - plot_area.x, value_y(*intensity) - 2.0),
                half,
                height: h,
            });
            vals.push((tag, val_str, color));
        }
        let trace_top_fn = |left_rel: f32, right_rel: f32| {
            let mut peak_top = main_end;
            let hi_i = x.sample(plot_area.x + left_rel).floor().max(0.0) as usize;
            let lo_i = (x.sample(plot_area.x + right_rel).ceil().max(0.0) as usize)
                .min(data.data.len() - 1);
            for i in hi_i..=lo_i.max(hi_i) {
                peak_top = peak_top.min(value_y(data.data[i].re));
            }
            peak_top
        };
        let room = Size::new(
            plot_area.width,
            (trace_top - label_top).max(label_font + 8.0),
        );
        let placed_peaks = callouts::layout_with_clearance(&reqs, room, false, 5.0, trace_top_fn);
        summary.omitted_labels += reqs.len().saturating_sub(placed_peaks.len());
        for placed in placed_peaks {
            let (tag, val_str, color) = &vals[placed.index];
            let leader_color = if tag.is_empty() {
                Rgb::LIGHT_RULE
            } else {
                color.blend_white(0.6)
            };
            for pair in placed.leader.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                if a != b {
                    let dash = (a.y - b.y > 10.0).then_some([2.0, 2.0]);
                    callout_items.push(Item::Line {
                        x1: plot_area.x + a.x,
                        y1: a.y,
                        x2: plot_area.x + b.x,
                        y2: b.y,
                        stroke: leader_color,
                        stroke_width: 0.5,
                        dash,
                    });
                }
            }
            let rect = placed.rect;
            callout_items.push(Item::Rect {
                x: plot_area.x + rect.x,
                y: rect.y,
                w: rect.width,
                h: rect.height,
                rx: 0.0,
                fill: Some(Rgb::WHITE),
                stroke: None,
                stroke_width: 0.0,
            });
            let baseline = rect.y + rect.height - 2.0;
            callout_items.push(Item::Text {
                x: plot_area.x + rect.center_x(),
                y: baseline,
                text: val_str.clone(),
                size: label_font,
                color: if tag.is_empty() { Rgb::INK } else { *color },
                align: Align::Middle,
                bold: false,
            });
            if !tag.is_empty() {
                callout_items.push(Item::Text {
                    x: plot_area.x + rect.center_x(),
                    y: baseline - label_font - 1.5,
                    text: tag.clone(),
                    size: label_font,
                    color: *color,
                    align: Align::Middle,
                    bold: true,
                });
            }
        }
        out.push(Item::Group {
            id: "annotations",
            items: callout_items,
        });
    }
}

fn draw_multiplet_inset(
    input: &FigureInput<'_>,
    m: &Multiplet,
    sim: Option<&[f64]>,
    rect: Rectangle,
    out: &mut Vec<Item>,
) {
    let data = &input.doc.spectrum;
    let axis = &data.axes[0];
    let [ia, ib] = m.interval_ppm;
    let span = (ia - ib).abs();
    let pad_ppm = (span * 0.55).max(0.055);
    let hi_ppm = ia.max(ib) + pad_ppm;
    let lo_ppm = ia.min(ib) - pad_ppm;

    out.push(Item::Rect {
        x: rect.x,
        y: rect.y,
        w: rect.width,
        h: rect.height,
        rx: 2.5,
        fill: Some(Rgb::CARD_BG),
        stroke: Some(Rgb::CARD_BORDER),
        stroke_width: 0.55,
    });

    let font = 5.6_f32;
    let assigned = input
        .assignments_1d
        .iter()
        .find(|(ppm, _, _)| *ppm >= ia.min(ib) && *ppm <= ia.max(ib))
        .map(|(_, lbl, _)| lbl.as_str());
    let label = input.doc.display_multiplet_code(m);
    let j_text = input.doc.display_j_text(m, 1);
    let max_hdr_w = (rect.width - 8.0).max(16.0);
    let base = if let Some(site) = assigned {
        format!("{site} · {:.2}", m.ppm)
    } else {
        format!("{:.2} ppm", m.ppm)
    };
    let short_base = if let Some(site) = assigned {
        format!("{site} {:.2}", m.ppm)
    } else {
        format!("{:.2}", m.ppm)
    };
    let candidates = [
        if !label.is_empty() {
            if let Some(ref jt) = j_text {
                format!("{base} ({label}, J = {jt} Hz)")
            } else {
                format!("{base} ({label})")
            }
        } else {
            base.clone()
        },
        if !label.is_empty() {
            if let Some(ref jt) = j_text {
                format!("{short_base} ({label}, {jt} Hz)")
            } else {
                format!("{short_base} ({label})")
            }
        } else {
            short_base.clone()
        },
        if !label.is_empty() {
            format!("{short_base} ({label})")
        } else {
            short_base.clone()
        },
        short_base,
    ];
    let header = candidates
        .iter()
        .find(|c| measure_text(c, font) <= max_hdr_w)
        .cloned()
        .unwrap_or_else(|| fit_text_width(&candidates[2], font, max_hdr_w));
    out.push(Item::ClipRect {
        x: rect.x + 2.0,
        y: rect.y + 1.0,
        w: (rect.width - 4.0).max(8.0),
        h: font + 5.0,
        items: vec![Item::Text {
            x: rect.x + 4.0,
            y: rect.y + font + 2.5,
            text: header,
            size: font,
            color: if assigned.is_some() {
                Rgb::TEAL
            } else {
                Rgb::INK
            },
            align: Align::Start,
            bold: true,
        }],
    });

    let inner = Rectangle::new(
        Point::new(rect.x + 4.0, rect.y + font + 5.5),
        Size::new(
            (rect.width - 8.0).max(16.0),
            (rect.height - font - 16.5).max(12.0),
        ),
    );
    let ix = AxisScale::from_ppm_window(axis, hi_ppm, lo_ppm, inner.x, inner.width);
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for i in ix.indices() {
        let v = data.data[i].re;
        lo = lo.min(v);
        hi = hi.max(v);
        if let Some(s) = sim
            && let Some(&sv) = s.get(i)
        {
            lo = lo.min(sv);
            hi = hi.max(sv);
        }
    }
    let extent = if hi > lo { hi - lo } else { 1.0 };
    let zero = inner.y + 2.0 + (inner.height - 4.0) * (hi / extent) as f32;
    let y_scale = f64::from(inner.height - 4.0) / extent;
    let val_y = |v: f64| (zero - (v * y_scale) as f32).clamp(inner.y, inner.y + inner.height);

    let mut clipped = vec![Item::Line {
        x1: inner.x,
        y1: zero,
        x2: inner.x + inner.width,
        y2: zero,
        stroke: Rgb::GUIDE,
        stroke_width: 0.5,
        dash: None,
    }];
    clipped.push(Item::Polyline {
        points: decimate_trace(ix, |i| val_y(data.data[i].re), 2.5),
        closed: false,
        fill: None,
        stroke: Some(Rgb::INK),
        stroke_width: 0.65,
        dash: None,
    });
    if let Some(s) = sim {
        clipped.push(Item::Polyline {
            points: decimate_trace(ix, |i| val_y(s[i]), 2.5),
            closed: false,
            fill: None,
            stroke: Some(Rgb::BLUE),
            stroke_width: 0.55,
            dash: Some([2.0, 1.8]),
        });
    }
    out.push(Item::ClipRect {
        x: inner.x,
        y: inner.y,
        w: inner.width,
        h: inner.height,
        items: clipped,
    });

    let axis_y = inner.y + inner.height;
    out.push(Item::Line {
        x1: inner.x,
        y1: axis_y,
        x2: inner.x + inner.width,
        y2: axis_y,
        stroke: Rgb::LIGHT_RULE,
        stroke_width: 0.5,
        dash: None,
    });
    let tick_font = 5.0_f32;
    let mut last_x = inner.x + inner.width + 50.0;
    for (px, maybe) in ix.ticks((inner.width / 2.6).clamp(18.0, 34.0)) {
        if px < inner.x || px > inner.x + inner.width {
            continue;
        }
        if let Some(val) = maybe {
            out.push(Item::Line {
                x1: px,
                y1: axis_y,
                x2: px,
                y2: axis_y + 2.0,
                stroke: Rgb::RULE,
                stroke_width: 0.5,
                dash: None,
            });
            let half = measure_text(&val, tick_font) * 0.5 + 2.0;
            if px >= inner.x + half
                && px <= inner.x + inner.width - half
                && last_x - px >= half * 2.0
            {
                out.push(Item::Text {
                    x: px,
                    y: axis_y + tick_font + 2.5,
                    text: val,
                    size: tick_font,
                    color: Rgb::MUTED,
                    align: Align::Middle,
                    bold: false,
                });
                last_x = px;
            }
        }
    }
}

fn decimate_trace(
    x: AxisScale<'_>,
    y: impl Fn(usize) -> f32,
    buckets_per_pt: f32,
) -> Vec<(f32, f32)> {
    let indices = x.indices();
    let first = *indices.start();
    let last = *indices.end();
    if first >= last {
        return vec![(x.pixel(first as f64), y(first))];
    }
    let bins = (x.length.abs() * buckets_per_pt).max(16.0) as usize;
    let step = ((last - first) / bins).max(1);
    let point = |i: usize| {
        let px = x.pixel(i as f64).clamp(
            x.origin.min(x.origin + x.length),
            x.origin.max(x.origin + x.length),
        );
        (px, y(i))
    };
    let mut pts = Vec::with_capacity(((last - first) / step) * 2 + 4);
    pts.push(point(first));
    for i in (first + 1..last).step_by(step) {
        let (mut min_i, mut max_i) = (i, i);
        let mut min_y = y(i);
        let mut max_y = min_y;
        for j in i + 1..(i + step).min(last) {
            let v = y(j);
            if v < min_y {
                min_y = v;
                min_i = j;
            }
            if v > max_y {
                max_y = v;
                max_i = j;
            }
        }
        pts.push(point(min_i.min(max_i)));
        if min_i != max_i {
            pts.push(point(min_i.max(max_i)));
        }
    }
    pts.push(point(last));
    pts
}

fn build_2d(
    input: &FigureInput<'_>,
    opts: &FigureOptions,
    body: Rectangle,
    max_contour_segments: usize,
    out: &mut Vec<Item>,
    summary: &mut FigureSummary,
) {
    let doc = input.doc;
    let data = &doc.spectrum;
    if data.axes.len() < 2 || data.data.is_empty() {
        return;
    }
    let view = if opts.use_current_view {
        doc.view
    } else {
        View::default()
    };

    let has_structure = opts.show_structure && input.molecule.is_some() && body.width >= 180.0;
    let side_w = if has_structure {
        (body.width * 0.28).clamp(62.0, 128.0)
    } else {
        0.0
    };
    let gutter = if has_structure { 8.0 } else { 0.0 };
    let map_total_w = (body.width - side_w - gutter).max(80.0);

    let left_margin = 34.0_f32;
    let top_proj_h = 25.0_f32;
    let right_proj_w = 22.0_f32;
    let bottom_margin = 20.0_f32;

    let area = Rectangle::new(
        Point::new(body.x + left_margin, body.y + top_proj_h),
        Size::new(
            (map_total_w - left_margin - right_proj_w).max(40.0),
            (body.height - top_proj_h - bottom_margin).max(40.0),
        ),
    );
    let right = area.x + area.width;
    let bottom = area.y + area.height;
    let x = AxisScale::from_view(&data.axes[0], view.x, area.x, area.width);
    let y = AxisScale::from_view(&data.axes[1], view.y, bottom, -area.height);

    let tick_font = (body.height * 0.027).clamp(5.6, 7.2);

    // Axes & grid
    let mut axis_items = Vec::new();
    let mut last_x = right + 100.0;
    for (px, maybe) in x.ticks((area.width / 6.0).clamp(24.0, 46.0)) {
        if px < area.x - 0.5 || px > right + 0.5 {
            continue;
        }
        let len = if maybe.is_some() { 3.2 } else { 1.6 };
        axis_items.push(Item::Line {
            x1: px,
            y1: bottom,
            x2: px,
            y2: bottom + len,
            stroke: Rgb::RULE,
            stroke_width: 0.5,
            dash: None,
        });
        if let Some(val) = maybe {
            axis_items.push(Item::Line {
                x1: px,
                y1: area.y,
                x2: px,
                y2: bottom,
                stroke: Rgb::GUIDE,
                stroke_width: 0.5,
                dash: None,
            });
            let half = measure_text(&val, tick_font) * 0.5 + 2.5;
            if px >= area.x + half - 2.0 && px + half < right - 32.0 && last_x - px >= half * 2.0 {
                axis_items.push(Item::Text {
                    x: px,
                    y: bottom + len + tick_font + 1.5,
                    text: val,
                    size: tick_font,
                    color: Rgb::MUTED,
                    align: Align::Middle,
                    bold: false,
                });
                last_x = px;
            }
        }
    }
    let mut last_y = area.y - 100.0;
    for (py, maybe) in y.ticks((area.height / 6.0).clamp(22.0, 42.0)) {
        if py < area.y - 0.5 || py > bottom + 0.5 {
            continue;
        }
        let len = if maybe.is_some() { 3.2 } else { 1.6 };
        axis_items.push(Item::Line {
            x1: area.x - len,
            y1: py,
            x2: area.x,
            y2: py,
            stroke: Rgb::RULE,
            stroke_width: 0.5,
            dash: None,
        });
        if let Some(val) = maybe {
            axis_items.push(Item::Line {
                x1: area.x,
                y1: py,
                x2: right,
                y2: py,
                stroke: Rgb::GUIDE,
                stroke_width: 0.5,
                dash: None,
            });
            if (py - last_y).abs() >= tick_font + 3.0 {
                axis_items.push(Item::Text {
                    x: area.x - len - 2.5,
                    y: py + tick_font * 0.34,
                    text: val,
                    size: tick_font,
                    color: Rgb::MUTED,
                    align: Align::End,
                    bold: false,
                });
                last_y = py;
            }
        }
    }
    axis_items.push(Item::Rect {
        x: area.x,
        y: area.y,
        w: area.width,
        h: area.height,
        rx: 0.0,
        fill: None,
        stroke: Some(Rgb::RULE),
        stroke_width: 0.65,
    });
    axis_items.push(Item::Text {
        x: right,
        y: bottom + 3.2 + tick_font + 1.5,
        text: axis_title(&data.axes[0]),
        size: tick_font,
        color: Rgb::INK,
        align: Align::End,
        bold: false,
    });
    axis_items.push(Item::Text {
        x: area.x - 4.0,
        y: area.y - 6.0,
        text: axis_title(&data.axes[1]),
        size: tick_font,
        color: Rgb::INK,
        align: Align::End,
        bold: false,
    });
    out.push(Item::Group {
        id: "axes",
        items: axis_items,
    });

    // Projections & Contours
    let n = data.axes[0].points;
    let max_val = data.data.iter().map(|v| v.re.abs()).fold(0.0_f64, f64::max);
    if max_val > 0.0 {
        let mut sample: Vec<f64> = data
            .data
            .iter()
            .step_by(data.data.len().div_ceil(4096))
            .map(|v| v.re.abs())
            .collect();
        let mid = sample.len() / 2;
        let median = *sample.select_nth_unstable_by(mid, f64::total_cmp).1;
        let mut floor =
            (max_val * 0.018 / f64::from(view.gain)).max((median * 5.0).min(max_val * 0.8));

        let ix = x.indices();
        let iy = y.indices();
        let mut direct = vec![0.0_f64; ix.clone().count()];
        let mut indirect = vec![0.0_f64; iy.clone().count()];
        for (j, row) in iy.clone().zip(&mut indirect) {
            for (i, col) in ix.clone().zip(&mut direct) {
                let v = data.data[j * n + i].re.abs();
                *col = col.max(v);
                *row = row.max(v);
            }
        }
        let amp = direct.iter().copied().fold(0.0_f64, f64::max);
        let mut proj_items = Vec::new();
        let build_ext_pts =
            |ext: &Dataset, scale: AxisScale<'_>, horizontal: bool| -> Option<Vec<(f32, f32)>> {
                let p_a = scale.ppm(scale.origin);
                let p_b = scale.ppm(scale.origin + scale.length);
                let (first, last, lo_v, hi_v) = crate::plot::external_trace_bounds(ext, p_a, p_b)?;
                let ext_axis = &ext.axes[0];
                let span = hi_v - lo_v;
                let band = if horizontal {
                    top_proj_h - 6.0
                } else {
                    right_proj_w - 6.0
                };
                let bins = (scale.length.abs() * 2.0).max(24.0) as usize;
                let step = ((last - first) / bins).max(1);
                let map_pt = |i: usize| {
                    let t = scale.at_ppm(ext_axis.ppm(i));
                    let off = (band * ((ext.data[i].re - lo_v) / span) as f32).clamp(0.0, band);
                    if horizontal {
                        (t.clamp(area.x, right), area.y - 3.0 - off)
                    } else {
                        (right + 3.0 + off, t.clamp(area.y, bottom))
                    }
                };
                let mut pts = Vec::with_capacity(((last - first) / step) * 2 + 4);
                pts.push(map_pt(first));
                for i in (first + 1..last).step_by(step) {
                    let (mut min_i, mut max_i) = (i, i);
                    let mut min_v = ext.data[i].re;
                    let mut max_v = min_v;
                    for j in i + 1..(i + step).min(last) {
                        let v = ext.data[j].re;
                        if v < min_v {
                            min_v = v;
                            min_i = j;
                        }
                        if v > max_v {
                            max_v = v;
                            max_i = j;
                        }
                    }
                    pts.push(map_pt(min_i.min(max_i)));
                    if min_i != max_i {
                        pts.push(map_pt(min_i.max(max_i)));
                    }
                }
                pts.push(map_pt(last));
                Some(pts)
            };
        let f2_pts = input
            .f2_trace
            .and_then(|ext| build_ext_pts(ext, x, true))
            .or_else(|| {
                (amp > 0.0).then(|| {
                    ix.clone()
                        .zip(&direct)
                        .map(|(i, &v)| {
                            (
                                x.pixel(i as f64).clamp(area.x, right),
                                area.y - 3.0 - (top_proj_h - 6.0) * (v / amp) as f32,
                            )
                        })
                        .collect()
                })
            });
        if let Some(pts) = f2_pts {
            proj_items.push(Item::Polyline {
                points: pts,
                closed: false,
                fill: None,
                stroke: Some(Rgb::INK),
                stroke_width: 0.6,
                dash: None,
            });
        }
        let f1_pts = input
            .f1_trace
            .and_then(|ext| build_ext_pts(ext, y, false))
            .or_else(|| {
                (amp > 0.0).then(|| {
                    iy.clone()
                        .zip(&indirect)
                        .map(|(j, &v)| {
                            (
                                right + 3.0 + (right_proj_w - 6.0) * (v / amp) as f32,
                                y.pixel(j as f64).clamp(area.y, bottom),
                            )
                        })
                        .collect()
                })
            });
        if let Some(pts) = f1_pts {
            proj_items.push(Item::Polyline {
                points: pts,
                closed: false,
                fill: None,
                stroke: Some(Rgb::INK),
                stroke_width: 0.6,
                dash: None,
            });
        }
        if !proj_items.is_empty() {
            out.push(Item::Group {
                id: "projections",
                items: proj_items,
            });
        }

        let (mut pos_cmds, mut neg_cmds) = (Vec::new(), Vec::new());
        let mut seg_count = 0_usize;
        let mut floor_raised = false;
        let mut completed = false;
        for attempt in 0..16 {
            pos_cmds.clear();
            neg_cmds.clear();
            seg_count = 0;
            let mut hit_cap = false;
            for j in *iy.start()..*iy.end() {
                for i in *ix.start()..*ix.end() {
                    let k = j * n + i;
                    let values = [
                        data.data[k].re,
                        data.data[k + 1].re,
                        data.data[k + n + 1].re,
                        data.data[k + n].re,
                    ];
                    let [a, b, c, d] = values;
                    let high = a.max(b).max(c).max(d);
                    let low = a.min(b).min(c).min(d);
                    if high < floor && low > -floor {
                        continue;
                    }
                    let mut level = floor;
                    while level <= high.max(-low) {
                        for (target, cmds) in [(level, &mut pos_cmds), (-level, &mut neg_cmds)] {
                            if target <= low || target > high {
                                continue;
                            }
                            let mut crossings = [(0.0_f32, 0.0_f32); 4];
                            let mut count = 0;
                            for edge in 0..4 {
                                let u = values[edge];
                                let v = values[(edge + 1) % 4];
                                if (u >= target) == (v >= target) {
                                    continue;
                                }
                                let t = (target - u) / (v - u);
                                let (dx, dy) = match edge {
                                    0 => (t, 0.0),
                                    1 => (1.0, t),
                                    2 => (1.0 - t, 1.0),
                                    _ => (0.0, 1.0 - t),
                                };
                                let px = x.pixel(i as f64 + dx).clamp(area.x, right);
                                let py = y.pixel(j as f64 + dy).clamp(area.y, bottom);
                                crossings[count] = (px, py);
                                count += 1;
                            }
                            if count == 4
                                && (a - target) * (c - target) < (b - target) * (d - target)
                            {
                                crossings.rotate_left(1);
                            }
                            for seg in crossings[..count].as_chunks::<2>().0 {
                                if seg_count >= max_contour_segments {
                                    hit_cap = true;
                                    break;
                                }
                                cmds.push(PathCmd::Move(seg[0].0, seg[0].1));
                                cmds.push(PathCmd::Line(seg[1].0, seg[1].1));
                                seg_count += 1;
                            }
                        }
                        if hit_cap {
                            break;
                        }
                        level *= 1.75;
                    }
                    if hit_cap {
                        break;
                    }
                }
                if hit_cap {
                    break;
                }
            }
            if !hit_cap {
                completed = true;
                floor_raised = attempt > 0;
                break;
            }
            floor_raised = true;
            floor = (floor * 1.55).min(max_val * 0.99);
            if floor >= max_val * 0.99 {
                break;
            }
        }
        // Never draw a half-truncated plane; if even the highest floor exceeded the cap,
        // clear the incomplete segments rather than showing half a spectrum.
        if !completed {
            pos_cmds.clear();
            neg_cmds.clear();
            seg_count = 0;
        }
        summary.contour_segments = seg_count;
        summary.contours_floor_raised = floor_raised;
        let mut contour_items = Vec::new();
        if !pos_cmds.is_empty() {
            contour_items.push(Item::Path {
                commands: pos_cmds,
                fill: None,
                stroke: Some(Rgb::BLUE),
                stroke_width: 0.6,
                dash: None,
                round_cap: true,
            });
        }
        if !neg_cmds.is_empty() {
            contour_items.push(Item::Path {
                commands: neg_cmds,
                fill: None,
                stroke: Some(Rgb::CORAL),
                stroke_width: 0.6,
                dash: None,
                round_cap: true,
            });
        }
        out.push(Item::Group {
            id: "contours-2d",
            items: vec![Item::ClipRect {
                x: area.x,
                y: area.y,
                w: area.width,
                h: area.height,
                items: contour_items,
            }],
        });
    }

    // 2D volume integration boxes (when present and integrals enabled).
    // Boxes stay unfilled so underlying contours remain fully visible in SVG/PDF/PNG.
    let mut vol_label_boxes: Vec<Rectangle> = Vec::new();
    if opts.show_integrals && !doc.volumes_2d.is_empty() {
        let mut vol_items = Vec::new();
        let vol_scale = doc.volume_scale();
        let vol_font = (tick_font * 0.85).clamp(4.8, 6.0);
        for box2d in &doc.volumes_2d {
            let x0 = x.at_ppm(box2d.x_ppm[0].max(box2d.x_ppm[1]));
            let x1 = x.at_ppm(box2d.x_ppm[0].min(box2d.x_ppm[1]));
            let ya = y.at_ppm(box2d.y_ppm[0].max(box2d.y_ppm[1]));
            let yb = y.at_ppm(box2d.y_ppm[0].min(box2d.y_ppm[1]));
            let l = x0.min(x1).max(area.x);
            let r = x0.max(x1).min(right);
            let t = ya.min(yb).max(area.y);
            let b = ya.max(yb).min(bottom);
            if r <= l + 0.5 || b <= t + 0.5 {
                continue;
            }
            let caution = box2d.caution();
            let color = if caution {
                Rgb::WARN
            } else if box2d.volume < 0.0 {
                Rgb::CORAL
            } else {
                Rgb::INTEGRAL
            };
            vol_items.push(Item::Rect {
                x: l,
                y: t,
                w: r - l,
                h: b - t,
                rx: 0.5,
                fill: None,
                stroke: Some(color),
                stroke_width: 0.65,
            });
            let txt = match vol_scale {
                Some(sc) => {
                    let s = crate::work::area_number(box2d.volume * sc, 2);
                    if caution { format!("≈{s}") } else { s }
                }
                None => {
                    if caution {
                        format!("≈{:.2e}", box2d.volume)
                    } else {
                        format!("{:.2e}", box2d.volume)
                    }
                }
            };
            let tw = measure_text(&txt, vol_font) + 2.5;
            let th = vol_font + 2.0;
            if tw + 2.0 <= area.width && th + 2.0 <= area.height {
                let min_cx = area.x + tw * 0.5 + 1.0;
                let max_cx = (right - tw * 0.5 - 1.0).max(min_cx);
                let min_cy = area.y + th * 0.5 + 1.0;
                let max_cy = (bottom - th * 0.5 - 1.0).max(min_cy);
                let candidates = [
                    (r + tw * 0.5 + 1.5, t + th * 0.5),
                    (l - tw * 0.5 - 1.5, t + th * 0.5),
                    ((l + r) * 0.5, t - th * 0.5 - 1.5),
                    ((l + r) * 0.5, b + th * 0.5 + 1.5),
                    (r + tw * 0.5 + 1.5, b - th * 0.5),
                    (l - tw * 0.5 - 1.5, b - th * 0.5),
                ];
                let mut placed = None;
                for (cand_x, cand_y) in candidates {
                    let cx = cand_x.clamp(min_cx, max_cx);
                    let cy = cand_y.clamp(min_cy, max_cy);
                    let rect =
                        Rectangle::new(Point::new(cx - tw * 0.5, cy - th * 0.5), Size::new(tw, th));
                    if !vol_label_boxes.iter().any(|o| o.intersects(&rect)) {
                        placed = Some((cx, cy, rect));
                        break;
                    }
                }
                if let Some((cx, cy, rect)) = placed {
                    vol_label_boxes.push(rect);
                    vol_items.push(Item::Text {
                        x: cx,
                        y: cy + vol_font * 0.34,
                        text: txt,
                        size: vol_font,
                        color,
                        align: Align::Middle,
                        bold: false,
                    });
                }
            }
        }
        if !vol_items.is_empty() {
            out.push(Item::Group {
                id: "volumes-2d",
                items: vec![Item::ClipRect {
                    x: area.x,
                    y: area.y,
                    w: area.width,
                    h: area.height,
                    items: vol_items,
                }],
            });
        }
    }

    // Cross-peak labels (manual assignments + top picks, collision-free)
    if opts.show_labels && (!doc.cross.is_empty() || !input.manual_cross_2d.is_empty()) {
        let mut ann = Vec::new();
        let x_tol = (data.axes[0].step_ppm() * 2.0).max(1e-4);
        let y_tol = (data.axes[1].step_ppm() * 2.0).max(1e-3);
        let lbl_font = (tick_font * 0.9).clamp(5.2, 6.6);
        let mut placed_boxes: Vec<Rectangle> = vol_label_boxes;

        // Build prioritized cross-peak list: manual first (including standalone pins),
        // then strongest picked cross-peaks (up to 10).
        let mut matched_manual = vec![false; input.manual_cross_2d.len()];
        let mut picks: Vec<(bool, f64, f64, f64, Option<&str>)> = doc
            .cross
            .iter()
            .filter_map(|p| {
                let px = x.at_ppm(p.x_ppm);
                let py = y.at_ppm(p.y_ppm);
                if px < area.x || px > right || py < area.y || py > bottom {
                    return None;
                }
                let tag = input
                    .manual_cross_2d
                    .iter()
                    .enumerate()
                    .find(|(_, (mx, my, _))| {
                        (mx - p.x_ppm).abs() <= x_tol && (my - p.y_ppm).abs() <= y_tol
                    })
                    .map(|(idx, (_, _, l))| {
                        matched_manual[idx] = true;
                        l.as_str()
                    });
                Some((tag.is_some(), p.height, p.x_ppm, p.y_ppm, tag))
            })
            .collect();
        for (idx, (mx, my, lbl)) in input.manual_cross_2d.iter().enumerate() {
            if matched_manual[idx] {
                continue;
            }
            let px = x.at_ppm(*mx);
            let py = y.at_ppm(*my);
            if px >= area.x && px <= right && py >= area.y && py <= bottom {
                picks.push((true, 1.0, *mx, *my, Some(lbl.as_str())));
            }
        }
        picks.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.abs().total_cmp(&a.1.abs())));
        struct CrossLabel<'a> {
            pt: Point,
            is_manual: bool,
            height: f64,
            xp: f64,
            yp: f64,
            tag: Option<&'a str>,
        }
        let mut centers: Vec<CrossLabel<'_>> = Vec::new();
        for (is_manual, height, xp, yp, tag) in picks {
            let p = Point::new(x.at_ppm(xp), y.at_ppm(yp));
            if !is_manual && centers.iter().any(|c| c.pt.distance(p) < 8.0) {
                continue;
            }
            if !is_manual && centers.len() >= 10 {
                continue;
            }
            centers.push(CrossLabel {
                pt: p,
                is_manual,
                height,
                xp,
                yp,
                tag,
            });
        }
        let all_pts: Vec<Point> = centers.iter().map(|c| c.pt).collect();
        for CrossLabel {
            pt: p,
            is_manual,
            height,
            xp,
            yp,
            tag,
        } in centers
        {
            let ink = if is_manual {
                Rgb::TEAL
            } else if height < 0.0 {
                Rgb::CORAL
            } else {
                Rgb::BLUE
            };
            ann.push(Item::Circle {
                cx: p.x,
                cy: p.y,
                r: 3.5,
                fill: None,
                stroke: Some(ink),
                stroke_width: 0.7,
            });
            let mut text = if let Some(m) = tag {
                format!("{m} ({xp:.2}/{yp:.1})")
            } else {
                format!("{xp:.2}/{yp:.1}")
            };
            let mut w = measure_text(&text, lbl_font) + 4.0;
            if w + 2.0 > area.width {
                if let Some(m) = tag {
                    text = fit_text_width(m, lbl_font, (area.width - 6.0).max(8.0));
                    w = measure_text(&text, lbl_font) + 4.0;
                }
                if w + 2.0 > area.width {
                    summary.omitted_labels += 1;
                    continue;
                }
            }
            let min_cx = area.x + w * 0.5 + 1.0;
            let max_cx = right - w * 0.5 - 1.0;
            if min_cx > max_cx {
                summary.omitted_labels += 1;
                continue;
            }
            let h = lbl_font + 3.0;
            let mut placed_this = false;
            for (dx, dy) in [
                (w * 0.5 + 6.0, 0.0),
                (-(w * 0.5 + 6.0), 0.0),
                (0.0, -(h * 0.5 + 6.0)),
                (0.0, h * 0.5 + 6.0),
                (w * 0.5 + 6.0, -h),
                (-(w * 0.5 + 6.0), -h),
                (w * 0.5 + 6.0, h),
                (-(w * 0.5 + 6.0), h),
            ] {
                let cx = (p.x + dx).clamp(min_cx, max_cx);
                let cy = p.y + dy;
                let r = Rectangle::new(Point::new(cx - w * 0.5, cy - h * 0.5), Size::new(w, h));
                let covers_any_peak = all_pts.iter().any(|q| {
                    q.x >= r.x - 4.5
                        && q.x <= r.x + r.width + 4.5
                        && q.y >= r.y - 4.5
                        && q.y <= r.y + r.height + 4.5
                });
                if r.x < area.x
                    || r.x + r.width > right
                    || r.y < area.y
                    || r.y + r.height > bottom
                    || covers_any_peak
                    || placed_boxes.iter().any(|b| b.intersects(&r))
                {
                    continue;
                }
                placed_boxes.push(r);
                ann.push(Item::Rect {
                    x: r.x,
                    y: r.y,
                    w: r.width,
                    h: r.height,
                    rx: 1.0,
                    fill: Some(Rgb::WHITE),
                    stroke: None,
                    stroke_width: 0.0,
                });
                ann.push(Item::Text {
                    x: cx,
                    y: cy + lbl_font * 0.34,
                    text,
                    size: lbl_font,
                    color: ink,
                    align: Align::Middle,
                    bold: is_manual,
                });
                placed_this = true;
                break;
            }
            if !placed_this {
                summary.omitted_labels += 1;
            }
        }
        out.push(Item::Group {
            id: "annotations",
            items: ann,
        });
    }

    // Embedded ReShiki structure in unobstructed right column, plus polarity legend
    let mut legend_drawn = false;
    if has_structure && let Some(mol) = input.molecule {
        let card_h = (area.height * 0.66).clamp(52.0, area.height);
        let card_rect = Rectangle::new(
            Point::new(body.x + map_total_w + gutter, area.y),
            Size::new(side_w, card_h),
        );
        let mut group = Vec::new();
        if draw_structure_card(mol, card_rect, &mut group) {
            summary.structure_drawn = true;
            // Add concise polarity legend below structure card if room permits
            let leg_y = card_rect.y + card_rect.height + 10.0;
            if leg_y + 12.0 <= bottom {
                legend_drawn = true;
                let lf = 5.8_f32;
                group.push(Item::Circle {
                    cx: card_rect.x + 4.0,
                    cy: leg_y,
                    r: 2.2,
                    fill: Some(Rgb::BLUE),
                    stroke: None,
                    stroke_width: 0.0,
                });
                group.push(Item::Text {
                    x: card_rect.x + 9.0,
                    y: leg_y + lf * 0.34,
                    text: "Positive".into(),
                    size: lf,
                    color: Rgb::MUTED,
                    align: Align::Start,
                    bold: false,
                });
                group.push(Item::Circle {
                    cx: card_rect.x + 4.0,
                    cy: leg_y + 10.0,
                    r: 2.2,
                    fill: Some(Rgb::CORAL),
                    stroke: None,
                    stroke_width: 0.0,
                });
                group.push(Item::Text {
                    x: card_rect.x + 9.0,
                    y: leg_y + 10.0 + lf * 0.34,
                    text: "Negative".into(),
                    size: lf,
                    color: Rgb::MUTED,
                    align: Align::Start,
                    bold: false,
                });
            }
            out.push(Item::Group {
                id: "structure",
                items: group,
            });
        }
    }
    if !legend_drawn && area.width >= 85.0 {
        let lf = 5.4_f32;
        let ly = body.y + 7.0;
        let neg_w = measure_text("Negative", lf);
        let pos_w = measure_text("Positive", lf);
        let neg_x = right - neg_w;
        let pos_x = neg_x - 12.0 - pos_w;
        if pos_x > area.x + 28.0 {
            out.push(Item::Group {
                id: "legend",
                items: vec![
                    Item::Circle {
                        cx: pos_x - 4.0,
                        cy: ly - lf * 0.3,
                        r: 1.8,
                        fill: Some(Rgb::BLUE),
                        stroke: None,
                        stroke_width: 0.0,
                    },
                    Item::Text {
                        x: pos_x,
                        y: ly,
                        text: "Positive".into(),
                        size: lf,
                        color: Rgb::MUTED,
                        align: Align::Start,
                        bold: false,
                    },
                    Item::Circle {
                        cx: neg_x - 4.0,
                        cy: ly - lf * 0.3,
                        r: 1.8,
                        fill: Some(Rgb::CORAL),
                        stroke: None,
                        stroke_width: 0.0,
                    },
                    Item::Text {
                        x: neg_x,
                        y: ly,
                        text: "Negative".into(),
                        size: lf,
                        color: Rgb::MUTED,
                        align: Align::Start,
                        bold: false,
                    },
                ],
            });
        }
    }
}

fn draw_structure_card(mol: &Molecule, rect: Rectangle, out: &mut Vec<Item>) -> bool {
    let positions = molecule::depiction_positions(mol);
    let Some((primitives, lo, hi)) = depiction::scene_primitives(mol, &positions) else {
        return false;
    };
    let w_world = (hi.x - lo.x).max(1.0);
    let h_world = (hi.y - lo.y).max(1.0);
    let pad = 5.0_f32;
    let avail_w = (rect.width - 2.0 * pad).max(8.0);
    let avail_h = (rect.height - 2.0 * pad).max(8.0);
    // Cap scale so small molecules stay at natural ACS scale rather than blowing up.
    let max_scale = RSTYLE.points_per_world() * 0.85;
    let scale = (avail_w / w_world).min(avail_h / h_world).min(max_scale);
    let ox = rect.x + (rect.width - w_world * scale) * 0.5 - lo.x * scale;
    let oy = rect.y + (rect.height - h_world * scale) * 0.5 - lo.y * scale;

    out.push(Item::Rect {
        x: rect.x,
        y: rect.y,
        w: rect.width,
        h: rect.height,
        rx: 2.5,
        fill: Some(Rgb::WHITE),
        stroke: Some(Rgb::CARD_BORDER),
        stroke_width: 0.55,
    });

    let mut mol_items = Vec::new();
    emit_reshiki_primitives(&primitives, scale, ox, oy, 1.0, &mut mol_items);
    out.push(Item::ClipRect {
        x: rect.x + 1.0,
        y: rect.y + 1.0,
        w: (rect.width - 2.0).max(1.0),
        h: (rect.height - 2.0).max(1.0),
        items: mol_items,
    });
    true
}

fn emit_reshiki_primitives(
    primitives: &[Primitive],
    scale: f32,
    ox: f32,
    oy: f32,
    alpha: f32,
    out: &mut Vec<Item>,
) {
    let map = |p: World| (ox + p.x * scale, oy + p.y * scale);
    for p in primitives {
        match p {
            Primitive::Line(a, b, w) => {
                let (x1, y1) = map(*a);
                let (x2, y2) = map(*b);
                out.push(Item::Line {
                    x1,
                    y1,
                    x2,
                    y2,
                    stroke: Rgb::INK.blend_white(alpha),
                    stroke_width: (*w * scale).max(0.35),
                    dash: None,
                });
            }
            Primitive::Polyline {
                points,
                closed,
                width,
                color,
            } => {
                let [r, g, b] = color.rgb();
                let rgb = Rgb(r, g, b).blend_white(alpha);
                out.push(Item::Polyline {
                    points: points.iter().copied().map(map).collect(),
                    closed: *closed,
                    fill: None,
                    stroke: Some(rgb),
                    stroke_width: (*width * scale).max(0.35),
                    dash: None,
                });
            }
            Primitive::Polygon(points) => {
                out.push(Item::Polyline {
                    points: points.iter().copied().map(map).collect(),
                    closed: true,
                    fill: Some(Rgb::INK.blend_white(alpha)),
                    stroke: None,
                    stroke_width: 0.0,
                    dash: None,
                });
            }
            Primitive::Path {
                commands,
                style,
                filled,
            } => {
                let cmds: Vec<PathCmd> = commands
                    .iter()
                    .map(|c| match c {
                        ReShikiCmd::Move(p) => {
                            let (x, y) = map(*p);
                            PathCmd::Move(x, y)
                        }
                        ReShikiCmd::Line(p) => {
                            let (x, y) = map(*p);
                            PathCmd::Line(x, y)
                        }
                        ReShikiCmd::Cubic(a, b, c) => {
                            let (x1, y1) = map(*a);
                            let (x2, y2) = map(*b);
                            let (x3, y3) = map(*c);
                            PathCmd::Cubic(x1, y1, x2, y2, x3, y3)
                        }
                        ReShikiCmd::Close => PathCmd::Close,
                    })
                    .collect();
                let fill = if *filled {
                    style.fill.map(|c| {
                        let [r, g, b] = c.rgb();
                        Rgb(r, g, b).blend_white(alpha)
                    })
                } else {
                    None
                };
                let sw = style.width() * scale;
                let stroke = if sw > 0.01 {
                    let [r, g, b] = style.stroke.rgb();
                    Some(Rgb(r, g, b).blend_white(alpha))
                } else {
                    None
                };
                let dashes = style.dashes();
                let dash = if dashes.len() >= 2 {
                    Some([dashes[0] * scale, dashes[1] * scale])
                } else {
                    None
                };
                out.push(Item::Path {
                    commands: cmds,
                    fill,
                    stroke,
                    stroke_width: sw,
                    dash,
                    round_cap: style.round_caps(),
                });
            }
            Primitive::Halo { radius, primitives } => {
                emit_reshiki_halo(primitives, *radius, scale, ox, oy, out);
            }
            Primitive::Opacity {
                alpha: a,
                primitive,
            } => {
                emit_reshiki_primitives(
                    std::slice::from_ref(primitive.as_ref()),
                    scale,
                    ox,
                    oy,
                    alpha * *a,
                    out,
                );
            }
            // Documents built by `depiction::document` contain only 2D atoms,
            // bonds and abbreviations (no tables or rotated text annotations).
            Primitive::Clip { primitives, .. } | Primitive::Rotated { primitives, .. } => {
                emit_reshiki_primitives(primitives, scale, ox, oy, alpha, out);
            }
            Primitive::Text {
                position,
                text,
                size,
                color,
                style: font,
            } => {
                let baseline =
                    position.offset(0.0, rstyle::text_ascent(font) * *size / font.size());
                let cmds: Vec<PathCmd> = rstyle::outline_text(text, *size, baseline)
                    .into_iter()
                    .map(|c| match c {
                        ReShikiCmd::Move(p) => {
                            let (x, y) = map(p);
                            PathCmd::Move(x, y)
                        }
                        ReShikiCmd::Line(p) => {
                            let (x, y) = map(p);
                            PathCmd::Line(x, y)
                        }
                        ReShikiCmd::Cubic(a, b, c) => {
                            let (x1, y1) = map(a);
                            let (x2, y2) = map(b);
                            let (x3, y3) = map(c);
                            PathCmd::Cubic(x1, y1, x2, y2, x3, y3)
                        }
                        ReShikiCmd::Close => PathCmd::Close,
                    })
                    .collect();
                let [r, g, b] = *color;
                out.push(Item::Path {
                    commands: cmds,
                    fill: Some(Rgb(r, g, b).blend_white(alpha)),
                    stroke: None,
                    stroke_width: 0.0,
                    dash: None,
                    round_cap: false,
                });
            }
            _ => {}
        }
    }
}

fn emit_reshiki_halo(
    primitives: &[Primitive],
    radius: f32,
    scale: f32,
    ox: f32,
    oy: f32,
    out: &mut Vec<Item>,
) {
    let map = |p: World| (ox + p.x * scale, oy + p.y * scale);
    let spread = (2.0 * radius * scale).max(0.5);
    for p in primitives {
        match p {
            Primitive::Path { commands, .. } => {
                let cmds: Vec<PathCmd> = commands
                    .iter()
                    .map(|c| match c {
                        ReShikiCmd::Move(p) => {
                            let (x, y) = map(*p);
                            PathCmd::Move(x, y)
                        }
                        ReShikiCmd::Line(p) => {
                            let (x, y) = map(*p);
                            PathCmd::Line(x, y)
                        }
                        ReShikiCmd::Cubic(a, b, c) => {
                            let (x1, y1) = map(*a);
                            let (x2, y2) = map(*b);
                            let (x3, y3) = map(*c);
                            PathCmd::Cubic(x1, y1, x2, y2, x3, y3)
                        }
                        ReShikiCmd::Close => PathCmd::Close,
                    })
                    .collect();
                out.push(Item::Path {
                    commands: cmds,
                    fill: Some(Rgb::WHITE),
                    stroke: Some(Rgb::WHITE),
                    stroke_width: spread,
                    dash: None,
                    round_cap: true,
                });
            }
            Primitive::Halo { primitives, .. } => {
                emit_reshiki_halo(primitives, radius, scale, ox, oy, out);
            }
            _ => {}
        }
    }
}

fn outline_text_commands(text: &str, size: f32, x: f32, y: f32, align: Align) -> Vec<PathCmd> {
    let start_x = match align {
        Align::Start => x,
        Align::Middle => x - measure_text(text, size) * 0.5,
        Align::End => x - measure_text(text, size),
    };
    rstyle::outline_text(text, size, World::new(start_x, y))
        .into_iter()
        .map(|c| match c {
            ReShikiCmd::Move(p) => PathCmd::Move(p.x, p.y),
            ReShikiCmd::Line(p) => PathCmd::Line(p.x, p.y),
            ReShikiCmd::Cubic(a, b, c) => PathCmd::Cubic(a.x, a.y, b.x, b.y, c.x, c.y),
            ReShikiCmd::Close => PathCmd::Close,
        })
        .collect()
}

fn fmt_num(v: f32) -> String {
    let rounded = (f64::from(v) * 100.0).round() / 100.0;
    let rounded = if rounded.abs() < 1e-6 { 0.0 } else { rounded };
    let mut s = format!("{rounded:.2}");
    while s.ends_with('0') {
        s.pop();
    }
    if s.ends_with('.') {
        s.pop();
    }
    s
}

fn escape_xml(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
    out
}

/// Render the figure scene as a standalone publication SVG with physical mm dimensions.
pub fn render_svg(scene: &FigureScene, outline_text: bool) -> String {
    let mut out = String::with_capacity(16_384);
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.2}mm\" height=\"{:.2}mm\" viewBox=\"0 0 {} {}\">",
        scene.width_mm,
        scene.height_mm,
        fmt_num(scene.width_pt),
        fmt_num(scene.height_pt),
    );
    let mut clip_id = 0_usize;
    emit_svg_items(&scene.items, outline_text, &mut clip_id, &mut out);
    out.push_str("</svg>\n");
    out
}

fn emit_svg_path_data(commands: &[PathCmd], out: &mut String) {
    for c in commands {
        match c {
            PathCmd::Move(x, y) => {
                let _ = write!(out, "M{} {} ", fmt_num(*x), fmt_num(*y));
            }
            PathCmd::Line(x, y) => {
                let _ = write!(out, "L{} {} ", fmt_num(*x), fmt_num(*y));
            }
            PathCmd::Cubic(x1, y1, x2, y2, x3, y3) => {
                let _ = write!(
                    out,
                    "C{} {} {} {} {} {} ",
                    fmt_num(*x1),
                    fmt_num(*y1),
                    fmt_num(*x2),
                    fmt_num(*y2),
                    fmt_num(*x3),
                    fmt_num(*y3)
                );
            }
            PathCmd::Close => out.push_str("Z "),
        }
    }
}

fn emit_svg_items(items: &[Item], outline_text: bool, clip_id: &mut usize, out: &mut String) {
    for item in items {
        match item {
            Item::Rect {
                x,
                y,
                w,
                h,
                rx,
                fill,
                stroke,
                stroke_width,
            } => {
                let fill_s = fill.map_or_else(|| "none".into(), Rgb::hex);
                let _ = write!(
                    out,
                    "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"{fill_s}\"",
                    fmt_num(*x),
                    fmt_num(*y),
                    fmt_num(*w),
                    fmt_num(*h)
                );
                if *rx > 0.01 {
                    let _ = write!(out, " rx=\"{}\"", fmt_num(*rx));
                }
                if let Some(st) = stroke {
                    let _ = write!(
                        out,
                        " stroke=\"{}\" stroke-width=\"{}\"",
                        st.hex(),
                        fmt_num(*stroke_width)
                    );
                }
                out.push_str("/>\n");
            }
            Item::Line {
                x1,
                y1,
                x2,
                y2,
                stroke,
                stroke_width,
                dash,
            } => {
                let _ = write!(
                    out,
                    "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"{}\" stroke-linecap=\"round\"",
                    fmt_num(*x1),
                    fmt_num(*y1),
                    fmt_num(*x2),
                    fmt_num(*y2),
                    stroke.hex(),
                    fmt_num(*stroke_width)
                );
                if let Some([a, b]) = dash {
                    let _ = write!(out, " stroke-dasharray=\"{} {}\"", fmt_num(*a), fmt_num(*b));
                }
                out.push_str("/>\n");
            }
            Item::Polyline {
                points,
                closed,
                fill,
                stroke,
                stroke_width,
                dash,
            } => {
                if points.is_empty() {
                    continue;
                }
                let fill_s = fill.map_or_else(|| "none".into(), Rgb::hex);
                out.push_str("<path d=\"");
                for (i, (px, py)) in points.iter().enumerate() {
                    let cmd = if i == 0 { 'M' } else { 'L' };
                    let _ = write!(out, "{cmd}{} {} ", fmt_num(*px), fmt_num(*py));
                }
                if *closed {
                    out.push('Z');
                }
                let _ = write!(out, "\" fill=\"{fill_s}\"");
                if let Some(st) = stroke {
                    let _ = write!(
                        out,
                        " stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"",
                        st.hex(),
                        fmt_num(*stroke_width)
                    );
                    if let Some([a, b]) = dash {
                        let _ =
                            write!(out, " stroke-dasharray=\"{} {}\"", fmt_num(*a), fmt_num(*b));
                    }
                }
                out.push_str("/>\n");
            }
            Item::Circle {
                cx,
                cy,
                r,
                fill,
                stroke,
                stroke_width,
            } => {
                let fill_s = fill.map_or_else(|| "none".into(), Rgb::hex);
                let _ = write!(
                    out,
                    "<circle cx=\"{}\" cy=\"{}\" r=\"{}\" fill=\"{fill_s}\"",
                    fmt_num(*cx),
                    fmt_num(*cy),
                    fmt_num(*r)
                );
                if let Some(st) = stroke {
                    let _ = write!(
                        out,
                        " stroke=\"{}\" stroke-width=\"{}\"",
                        st.hex(),
                        fmt_num(*stroke_width)
                    );
                }
                out.push_str("/>\n");
            }
            Item::Path {
                commands,
                fill,
                stroke,
                stroke_width,
                dash,
                round_cap,
            } => {
                if commands.is_empty() {
                    continue;
                }
                let fill_s = fill.map_or_else(|| "none".into(), Rgb::hex);
                out.push_str("<path d=\"");
                emit_svg_path_data(commands, out);
                let _ = write!(out, "\" fill=\"{fill_s}\"");
                if let Some(st) = stroke {
                    let cap = if *round_cap { "round" } else { "butt" };
                    let _ = write!(
                        out,
                        " stroke=\"{}\" stroke-width=\"{}\" stroke-linecap=\"{cap}\" stroke-linejoin=\"round\"",
                        st.hex(),
                        fmt_num(*stroke_width)
                    );
                    if let Some([a, b]) = dash {
                        let _ =
                            write!(out, " stroke-dasharray=\"{} {}\"", fmt_num(*a), fmt_num(*b));
                    }
                }
                out.push_str("/>\n");
            }
            Item::Text {
                x,
                y,
                text,
                size,
                color,
                align,
                bold,
            } => {
                if text.is_empty() {
                    continue;
                }
                if outline_text {
                    let cmds = outline_text_commands(text, *size, *x, *y, *align);
                    if !cmds.is_empty() {
                        out.push_str("<path d=\"");
                        emit_svg_path_data(&cmds, out);
                        let _ = write!(out, "\" fill=\"{}\"", color.hex());
                        if *bold {
                            let _ = write!(
                                out,
                                " stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\"",
                                color.hex(),
                                fmt_num((*size * 0.028).max(0.12))
                            );
                        }
                        out.push_str("/>\n");
                    }
                } else {
                    let anchor = match align {
                        Align::Start => "start",
                        Align::Middle => "middle",
                        Align::End => "end",
                    };
                    let weight = if *bold { " font-weight=\"600\"" } else { "" };
                    let _ = writeln!(
                        out,
                        "<text x=\"{}\" y=\"{}\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"{}\" text-anchor=\"{anchor}\"{weight} fill=\"{}\">{}</text>",
                        fmt_num(*x),
                        fmt_num(*y),
                        fmt_num(*size),
                        color.hex(),
                        escape_xml(text)
                    );
                }
            }
            Item::ClipRect { x, y, w, h, items } => {
                *clip_id += 1;
                let id = format!("renmr-clip-{clip_id}");
                let _ = writeln!(
                    out,
                    "<defs><clipPath id=\"{id}\"><rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"/></clipPath></defs>",
                    fmt_num(*x),
                    fmt_num(*y),
                    fmt_num(*w),
                    fmt_num(*h)
                );
                let _ = writeln!(out, "<g clip-path=\"url(#{id})\">");
                emit_svg_items(items, outline_text, clip_id, out);
                out.push_str("</g>\n");
            }
            Item::Group { id, items } => {
                let _ = writeln!(out, "<g id=\"{id}\">");
                emit_svg_items(items, outline_text, clip_id, out);
                out.push_str("</g>\n");
            }
        }
    }
}

/// Render the figure scene as a standalone vector PDF 1.4 document with exact physical MediaBox.
pub fn render_pdf(scene: &FigureScene) -> Vec<u8> {
    let h = scene.height_pt;
    let mut stream = String::with_capacity(16_384);
    stream.push_str("1 J 1 j\n");
    emit_pdf_items(&scene.items, h, &mut stream);
    let stream_bytes = stream.as_bytes();

    let mut pdf = Vec::with_capacity(stream_bytes.len() + 1024);
    pdf.extend_from_slice(b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");

    let mut offsets = vec![0_usize];
    let mut push_obj = |body: &[u8]| {
        offsets.push(pdf.len());
        let id = offsets.len() - 1;
        pdf.extend_from_slice(format!("{id} 0 obj\n").as_bytes());
        pdf.extend_from_slice(body);
        pdf.extend_from_slice(b"\nendobj\n");
    };

    push_obj(b"<< /Type /Catalog /Pages 2 0 R >>");
    push_obj(b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>");
    let page_obj = format!(
        "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {} {}] /Resources << >> /Contents 4 0 R >>",
        fmt_num(scene.width_pt),
        fmt_num(scene.height_pt)
    );
    push_obj(page_obj.as_bytes());

    let mut content_obj = Vec::with_capacity(stream_bytes.len() + 64);
    content_obj
        .extend_from_slice(format!("<< /Length {} >>\nstream\n", stream_bytes.len()).as_bytes());
    content_obj.extend_from_slice(stream_bytes);
    content_obj.extend_from_slice(b"\nendstream");
    push_obj(&content_obj);

    let xref_pos = pdf.len();
    pdf.extend_from_slice(format!("xref\n0 {}\n", offsets.len()).as_bytes());
    pdf.extend_from_slice(b"0000000000 65535 f \n");
    for &off in &offsets[1..] {
        pdf.extend_from_slice(format!("{off:010} 00000 n \n").as_bytes());
    }
    pdf.extend_from_slice(
        format!(
            "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n",
            offsets.len()
        )
        .as_bytes(),
    );
    pdf
}

fn emit_pdf_items(items: &[Item], page_h: f32, out: &mut String) {
    let py = |y: f32| page_h - y;
    for item in items {
        match item {
            Item::Rect {
                x,
                y,
                w,
                h,
                rx,
                fill,
                stroke,
                stroke_width,
            } => {
                if fill.is_none() && stroke.is_none() {
                    continue;
                }
                out.push_str("q ");
                if let Some(f) = fill {
                    let (r, g, b) = f.pdf_rgb();
                    let _ = write!(out, "{r:.4} {g:.4} {b:.4} rg ");
                }
                if let Some(s) = stroke {
                    let (r, g, b) = s.pdf_rgb();
                    let _ = write!(out, "{r:.4} {g:.4} {b:.4} RG {} w ", fmt_num(*stroke_width));
                }
                if *rx > 0.05 {
                    let r = rx.min(w * 0.5).min(h * 0.5);
                    let k = r * 0.552_284_8;
                    let (x0, x1) = (*x, *x + *w);
                    let (yt, yb) = (py(*y), py(*y + *h));
                    let _ = write!(
                        out,
                        "{} {} m {} {} l {} {} {} {} {} {} c {} {} l {} {} {} {} {} {} c {} {} l {} {} {} {} {} {} c {} {} l {} {} {} {} {} {} c h ",
                        fmt_num(x0 + r),
                        fmt_num(yt),
                        fmt_num(x1 - r),
                        fmt_num(yt),
                        fmt_num(x1 - r + k),
                        fmt_num(yt),
                        fmt_num(x1),
                        fmt_num(yt - r + k),
                        fmt_num(x1),
                        fmt_num(yt - r),
                        fmt_num(x1),
                        fmt_num(yb + r),
                        fmt_num(x1),
                        fmt_num(yb + r - k),
                        fmt_num(x1 - r + k),
                        fmt_num(yb),
                        fmt_num(x1 - r),
                        fmt_num(yb),
                        fmt_num(x0 + r),
                        fmt_num(yb),
                        fmt_num(x0 + r - k),
                        fmt_num(yb),
                        fmt_num(x0),
                        fmt_num(yb + r - k),
                        fmt_num(x0),
                        fmt_num(yb + r),
                        fmt_num(x0),
                        fmt_num(yt - r),
                        fmt_num(x0),
                        fmt_num(yt - r + k),
                        fmt_num(x0 + r - k),
                        fmt_num(yt),
                        fmt_num(x0 + r),
                        fmt_num(yt),
                    );
                } else {
                    let _ = write!(
                        out,
                        "{} {} {} {} re ",
                        fmt_num(*x),
                        fmt_num(py(*y + *h)),
                        fmt_num(*w),
                        fmt_num(*h)
                    );
                }
                let op = match (fill.is_some(), stroke.is_some()) {
                    (true, true) => "B",
                    (true, false) => "f",
                    (false, true) => "S",
                    (false, false) => "n",
                };
                let _ = writeln!(out, "{op} Q");
            }
            Item::Line {
                x1,
                y1,
                x2,
                y2,
                stroke,
                stroke_width,
                dash,
            } => {
                let (r, g, b) = stroke.pdf_rgb();
                let _ = write!(
                    out,
                    "q {r:.4} {g:.4} {b:.4} RG {} w ",
                    fmt_num(*stroke_width)
                );
                if let Some([a, d]) = dash {
                    let _ = write!(out, "[{} {}] 0 d ", fmt_num(*a), fmt_num(*d));
                }
                let _ = writeln!(
                    out,
                    "{} {} m {} {} l S Q",
                    fmt_num(*x1),
                    fmt_num(py(*y1)),
                    fmt_num(*x2),
                    fmt_num(py(*y2))
                );
            }
            Item::Polyline {
                points,
                closed,
                fill,
                stroke,
                stroke_width,
                dash,
            } => {
                if points.is_empty() || (fill.is_none() && stroke.is_none()) {
                    continue;
                }
                out.push_str("q ");
                if let Some(f) = fill {
                    let (r, g, b) = f.pdf_rgb();
                    let _ = write!(out, "{r:.4} {g:.4} {b:.4} rg ");
                }
                if let Some(s) = stroke {
                    let (r, g, b) = s.pdf_rgb();
                    let _ = write!(out, "{r:.4} {g:.4} {b:.4} RG {} w ", fmt_num(*stroke_width));
                    if let Some([a, d]) = dash {
                        let _ = write!(out, "[{} {}] 0 d ", fmt_num(*a), fmt_num(*d));
                    }
                }
                for (i, (x, y)) in points.iter().enumerate() {
                    let op = if i == 0 { 'm' } else { 'l' };
                    let _ = write!(out, "{} {} {op} ", fmt_num(*x), fmt_num(py(*y)));
                }
                if *closed {
                    out.push_str("h ");
                }
                let op = match (fill.is_some(), stroke.is_some()) {
                    (true, true) => "B",
                    (true, false) => "f",
                    (false, true) => "S",
                    (false, false) => "n",
                };
                let _ = writeln!(out, "{op} Q");
            }
            Item::Circle {
                cx,
                cy,
                r,
                fill,
                stroke,
                stroke_width,
            } => {
                if fill.is_none() && stroke.is_none() {
                    continue;
                }
                let k = *r * 0.552_284_8;
                let y = py(*cy);
                out.push_str("q ");
                if let Some(f) = fill {
                    let (cr, cg, cb) = f.pdf_rgb();
                    let _ = write!(out, "{cr:.4} {cg:.4} {cb:.4} rg ");
                }
                if let Some(s) = stroke {
                    let (cr, cg, cb) = s.pdf_rgb();
                    let _ = write!(
                        out,
                        "{cr:.4} {cg:.4} {cb:.4} RG {} w ",
                        fmt_num(*stroke_width)
                    );
                }
                let _ = write!(
                    out,
                    "{} {} m {} {} {} {} {} {} c {} {} {} {} {} {} c {} {} {} {} {} {} c {} {} {} {} {} {} c h ",
                    fmt_num(cx + r),
                    fmt_num(y),
                    fmt_num(cx + r),
                    fmt_num(y + k),
                    fmt_num(cx + k),
                    fmt_num(y + r),
                    fmt_num(*cx),
                    fmt_num(y + r),
                    fmt_num(cx - k),
                    fmt_num(y + r),
                    fmt_num(cx - r),
                    fmt_num(y + k),
                    fmt_num(cx - r),
                    fmt_num(y),
                    fmt_num(cx - r),
                    fmt_num(y - k),
                    fmt_num(cx - k),
                    fmt_num(y - r),
                    fmt_num(*cx),
                    fmt_num(y - r),
                    fmt_num(cx + k),
                    fmt_num(y - r),
                    fmt_num(cx + r),
                    fmt_num(y - k),
                    fmt_num(cx + r),
                    fmt_num(y),
                );
                let op = match (fill.is_some(), stroke.is_some()) {
                    (true, true) => "B",
                    (true, false) => "f",
                    (false, true) => "S",
                    (false, false) => "n",
                };
                let _ = writeln!(out, "{op} Q");
            }
            Item::Path {
                commands,
                fill,
                stroke,
                stroke_width,
                dash,
                round_cap,
            } => {
                if commands.is_empty() || (fill.is_none() && stroke.is_none()) {
                    continue;
                }
                out.push_str("q ");
                if !*round_cap {
                    out.push_str("0 J ");
                }
                if let Some(f) = fill {
                    let (r, g, b) = f.pdf_rgb();
                    let _ = write!(out, "{r:.4} {g:.4} {b:.4} rg ");
                }
                if let Some(s) = stroke {
                    let (r, g, b) = s.pdf_rgb();
                    let _ = write!(out, "{r:.4} {g:.4} {b:.4} RG {} w ", fmt_num(*stroke_width));
                    if let Some([a, d]) = dash {
                        let _ = write!(out, "[{} {}] 0 d ", fmt_num(*a), fmt_num(*d));
                    }
                }
                emit_pdf_path(commands, page_h, out);
                let op = match (fill.is_some(), stroke.is_some()) {
                    (true, true) => "B",
                    (true, false) => "f",
                    (false, true) => "S",
                    (false, false) => "n",
                };
                let _ = writeln!(out, "{op} Q");
            }
            Item::Text {
                x,
                y,
                text,
                size,
                color,
                align,
                bold,
            } => {
                if text.is_empty() {
                    continue;
                }
                let cmds = outline_text_commands(text, *size, *x, *y, *align);
                if cmds.is_empty() {
                    continue;
                }
                let (r, g, b) = color.pdf_rgb();
                out.push_str("q ");
                let _ = write!(out, "{r:.4} {g:.4} {b:.4} rg ");
                if *bold {
                    let _ = write!(
                        out,
                        "{r:.4} {g:.4} {b:.4} RG {} w ",
                        fmt_num((*size * 0.028).max(0.12))
                    );
                }
                emit_pdf_path(&cmds, page_h, out);
                let _ = writeln!(out, "{} Q", if *bold { "B" } else { "f" });
            }
            Item::ClipRect { x, y, w, h, items } => {
                let _ = writeln!(
                    out,
                    "q {} {} {} {} re W n",
                    fmt_num(*x),
                    fmt_num(py(*y + *h)),
                    fmt_num(*w),
                    fmt_num(*h)
                );
                emit_pdf_items(items, page_h, out);
                out.push_str("Q\n");
            }
            Item::Group { items, .. } => {
                emit_pdf_items(items, page_h, out);
            }
        }
    }
}

fn emit_pdf_path(commands: &[PathCmd], page_h: f32, out: &mut String) {
    let py = |y: f32| page_h - y;
    for c in commands {
        match c {
            PathCmd::Move(x, y) => {
                let _ = write!(out, "{} {} m ", fmt_num(*x), fmt_num(py(*y)));
            }
            PathCmd::Line(x, y) => {
                let _ = write!(out, "{} {} l ", fmt_num(*x), fmt_num(py(*y)));
            }
            PathCmd::Cubic(x1, y1, x2, y2, x3, y3) => {
                let _ = write!(
                    out,
                    "{} {} {} {} {} {} c ",
                    fmt_num(*x1),
                    fmt_num(py(*y1)),
                    fmt_num(*x2),
                    fmt_num(py(*y2)),
                    fmt_num(*x3),
                    fmt_num(py(*y3))
                );
            }
            PathCmd::Close => out.push_str("h "),
        }
    }
}

/// Rasterize the figure scene to an RGBA PNG with embedded `pHYs` DPI metadata.
pub fn render_png(scene: &FigureScene, opts: &FigureOptions) -> Result<Vec<u8>, String> {
    let svg = render_svg(scene, true);
    let (w, h, eff_dpi, _) = opts.effective_png_size();
    let tree = resvg::usvg::Tree::from_str(&svg, &resvg::usvg::Options::default())
        .map_err(|e| format!("Failed to parse figure SVG for rasterization: {e}"))?;
    let mut pixmap = tiny_skia::Pixmap::new(w, h)
        .ok_or_else(|| format!("Cannot allocate {w} × {h} raster buffer."))?;
    pixmap.fill(tiny_skia::Color::WHITE);
    let sx = w as f32 / tree.size().width().max(1.0);
    let sy = h as f32 / tree.size().height().max(1.0);
    resvg::render(
        &tree,
        tiny_skia::Transform::from_scale(sx, sy),
        &mut pixmap.as_mut(),
    );

    // Un-premultiply tiny-skia RGBA into straight RGBA for PNG encoding.
    let mut rgba = pixmap.take();
    for px in rgba.as_chunks_mut::<4>().0 {
        let a = px[3];
        if a > 0 && a < 255 {
            let af = f32::from(a) / 255.0;
            px[0] = (f32::from(px[0]) / af).round().clamp(0.0, 255.0) as u8;
            px[1] = (f32::from(px[1]) / af).round().clamp(0.0, 255.0) as u8;
            px[2] = (f32::from(px[2]) / af).round().clamp(0.0, 255.0) as u8;
        }
    }

    let mut out = Vec::new();
    {
        let mut encoder = png::Encoder::new(&mut out, w, h);
        encoder.set_color(png::ColorType::Rgba);
        encoder.set_depth(png::BitDepth::Eight);
        let ppm_meter = (f64::from(eff_dpi) / 0.0254).round() as u32;
        encoder.set_pixel_dims(Some(png::PixelDimensions {
            xppu: ppm_meter,
            yppu: ppm_meter,
            unit: png::Unit::Meter,
        }));
        let mut writer = encoder
            .write_header()
            .map_err(|e| format!("PNG header error: {e}"))?;
        writer
            .write_image_data(&rgba)
            .map_err(|e| format!("PNG encode error: {e}"))?;
    }
    Ok(out)
}

/// Export the figure in the chosen format (SVG, PDF, or PNG).
pub fn export_bytes(scene: &FigureScene, opts: &FigureOptions) -> Result<Vec<u8>, String> {
    match opts.format {
        FigureFormat::Svg => Ok(render_svg(scene, opts.outline_text_svg).into_bytes()),
        FigureFormat::Pdf => Ok(render_pdf(scene)),
        FigureFormat::Png => render_png(scene, opts),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::work::Workspace;
    use renmr::C;

    fn demo_workspace() -> Workspace {
        let mut ws = Workspace::default();
        let _ = ws.update(crate::work::Msg::Demo);
        ws
    }

    fn synthetic_2d_doc() -> Document {
        let nx = 64;
        let ny = 48;
        let f2 = Axis {
            nucleus: "1H".into(),
            points: nx,
            frequency_mhz: 500.0,
            width_hz: 5000.0,
            center_ppm: 5.0,
            ..Default::default()
        };
        let f1 = Axis {
            nucleus: "13C".into(),
            points: ny,
            frequency_mhz: 125.7,
            width_hz: 20000.0,
            center_ppm: 80.0,
            ..Default::default()
        };
        let mut data = vec![C::new(0.0, 0.0); nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let d1 = ((i as f64 - 20.0).powi(2) + (j as f64 - 16.0).powi(2)) / 5.0;
                let d2 = ((i as f64 - 44.0).powi(2) + (j as f64 - 30.0).powi(2)) / 6.0;
                data[j * nx + i].re = 100.0 * (-d1).exp() - 80.0 * (-d2).exp();
            }
        }
        let ds = Dataset {
            axes: vec![f2, f1],
            data,
            processed: true,
            solvent: "CDCl3".into(),
            experiment: "hsqc".into(),
            ..Default::default()
        };
        Document::new(
            "synthetic-hsqc".into(),
            std::sync::Arc::new(ds),
            renmr::process::Options::default(),
        )
        .expect("2d document")
    }

    #[test]
    fn renders_1d_svg_with_physical_mm_insets_and_structure() {
        let ws = demo_workspace();
        let input = FigureInput::from_workspace(&ws).expect("demo document");
        let opts = FigureOptions::default();
        let scene = build_scene(&input, &opts);
        assert!(!scene.summary.is_2d);
        assert!(
            scene.summary.structure_drawn,
            "ReShiki structure should embed"
        );
        assert!(
            scene.summary.insets_drawn >= 1,
            "ethyl acetoacetate should produce multiplet insets"
        );
        let svg = render_svg(&scene, true);
        assert!(svg.starts_with(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"177.80mm\" height=\"100.00mm\""
        ));
        assert!(svg.contains("id=\"structure\""));
        assert!(svg.contains("id=\"multiplet-insets\""));
        assert!(svg.contains("id=\"spectrum-1d\""));
        assert!(svg.contains("</svg>"));

        let editable_svg = render_svg(&scene, false);
        assert!(editable_svg.contains("<text "));
        assert!(editable_svg.contains("NMR"));
    }

    #[test]
    fn renders_valid_vector_pdf_1_4() {
        let ws = demo_workspace();
        let input = FigureInput::from_workspace(&ws).expect("demo document");
        let opts = FigureOptions {
            format: FigureFormat::Pdf,
            ..Default::default()
        };
        let scene = build_scene(&input, &opts);
        let bytes = export_bytes(&scene, &opts).expect("pdf bytes");
        assert!(bytes.starts_with(b"%PDF-1.4\n"));
        let text = String::from_utf8_lossy(&bytes);
        assert!(text.contains("/Type /Catalog"));
        assert!(text.contains("/MediaBox [0 0 "));
        assert!(text.contains("xref\n0 5\n"));
        assert!(text.contains("%%EOF"));
    }

    #[test]
    fn renders_high_dpi_png_with_phys_chunk_and_ink() {
        let ws = demo_workspace();
        let input = FigureInput::from_workspace(&ws).expect("demo document");
        let mut opts = FigureOptions::default();
        opts.apply_preset(SizePreset::AcsSingle);
        opts.format = FigureFormat::Png;
        opts.dpi = 150;
        let scene = build_scene(&input, &opts);
        let bytes = export_bytes(&scene, &opts).expect("png bytes");
        assert_eq!(&bytes[..8], b"\x89PNG\r\n\x1a\n");

        let decoder = png::Decoder::new(std::io::Cursor::new(&bytes));
        let mut reader = decoder.read_info().expect("png info");
        let info = reader.info();
        let (exp_w, exp_h, eff_dpi, clamped) = opts.effective_png_size();
        assert!(!clamped);
        assert_eq!(info.width, exp_w);
        assert_eq!(info.height, exp_h);
        let phys = info.pixel_dims.expect("pHYs chunk");
        assert_eq!(phys.unit, png::Unit::Meter);
        let expected_ppm = (f64::from(eff_dpi) / 0.0254).round() as u32;
        assert_eq!(phys.xppu, expected_ppm);

        let mut buf = vec![0; reader.output_buffer_size().unwrap()];
        let frame = reader.next_frame(&mut buf).expect("decode png");
        let non_white = buf[..frame.buffer_size()]
            .as_chunks::<4>()
            .0
            .iter()
            .filter(|px| px[0] < 245 || px[1] < 245 || px[2] < 245)
            .count();
        assert!(
            non_white > 1000,
            "expected substantial rendered ink in PNG, got {non_white} pixels"
        );
    }

    #[test]
    fn png_pixel_cap_clamps_huge_dimensions_safely() {
        let opts = FigureOptions {
            format: FigureFormat::Png,
            preset: SizePreset::Custom,
            width_mm: 320.0,
            height_mm: 260.0,
            dpi: 600,
            ..Default::default()
        };
        let (w, h, eff_dpi, clamped) = opts.effective_png_size();
        assert!(clamped);
        assert!(w <= MAX_PNG_EDGE && h <= MAX_PNG_EDGE);
        assert!(u64::from(w) * u64::from(h) <= MAX_PNG_PIXELS);
        assert!(eff_dpi < 600);
    }

    #[test]
    fn renders_2d_contours_svg_pdf_and_png() {
        let ws = demo_workspace();
        let doc = synthetic_2d_doc();
        let input = FigureInput {
            doc: &doc,
            molecule: ws.molecule.as_ref(),
            active_label: String::new(),
            overlays_1d: Vec::new(),
            stack: Default::default(),
            f2_trace: None,
            f1_trace: None,
            assignments_1d: Vec::new(),
            manual_cross_2d: vec![(
                doc.spectrum.axes[0].ppm(20),
                doc.spectrum.axes[1].ppm(16),
                "C1/H1".into(),
            )],
        };
        let mut opts = FigureOptions::default();
        opts.apply_preset(SizePreset::Square2D);
        opts.dpi = 150;
        let scene = build_scene(&input, &opts);
        assert!(scene.summary.is_2d);
        assert!(scene.summary.contour_segments > 20);
        assert!(scene.summary.structure_drawn);

        let svg = render_svg(&scene, true);
        assert!(svg.contains("id=\"contours-2d\""));
        assert!(svg.contains("id=\"projections\""));
        assert!(svg.contains("#245eea"));
        assert!(svg.contains("#be4854"));

        let pdf = render_pdf(&scene);
        assert!(pdf.starts_with(b"%PDF-1.4\n"));

        let png_bytes = render_png(&scene, &opts).expect("2d png");
        assert_eq!(&png_bytes[..8], b"\x89PNG\r\n\x1a\n");
    }

    #[test]
    fn minimum_dimensions_with_fit_and_integrals_never_panic() {
        let mut ws = demo_workspace();
        let d = &mut ws.docs[0];
        d.regions = vec![(4.30, 4.10, 2.0), (2.35, 2.20, 3.0), (1.35, 1.20, 3.0)];
        // Test every preset plus minimum dimensions (40 x 30 mm) and 31 mm height
        for (w, h) in [
            (MIN_WIDTH_MM, MIN_HEIGHT_MM),
            (40.0, 31.0),
            (84.0, 46.6),
            (84.0, 56.0),
            (177.8, 100.0),
            (160.0, 96.0),
        ] {
            let input = FigureInput::from_workspace(&ws).expect("demo doc");
            let opts = FigureOptions {
                preset: SizePreset::Custom,
                width_mm: w,
                height_mm: h,
                show_title: true,
                show_labels: true,
                show_integrals: true,
                show_insets: true,
                show_fit: true,
                show_structure: true,
                ..Default::default()
            };
            let scene = build_scene(&input, &opts);
            let svg = render_svg(&scene, false);
            assert!(svg.contains("id=\"spectrum-1d\""));
            if w >= 84.0 && h >= 56.0 {
                // ACS 1-col must keep integral values visible!
                assert!(
                    svg.contains("id=\"integrals\"") && svg.contains("<text "),
                    "expected integral values to survive at {w}x{h} mm"
                );
            }
            let pdf = render_pdf(&scene);
            assert!(pdf.starts_with(b"%PDF-1.4\n"));
        }
    }

    #[test]
    fn narrow_2d_with_long_manual_labels_never_panics() {
        let ws = demo_workspace();
        let doc = synthetic_2d_doc();
        let input = FigureInput {
            doc: &doc,
            molecule: ws.molecule.as_ref(),
            active_label: String::new(),
            overlays_1d: Vec::new(),
            stack: Default::default(),
            f2_trace: None,
            f1_trace: None,
            assignments_1d: Vec::new(),
            manual_cross_2d: vec![
                (
                    doc.spectrum.axes[0].ppm(20),
                    doc.spectrum.axes[1].ppm(16),
                    "C7, C9, C11, C13".into(),
                ),
                // Standalone manual assignment far from any picked peak
                (
                    doc.spectrum.axes[0].ppm(10),
                    doc.spectrum.axes[1].ppm(40),
                    "H1/C1".into(),
                ),
            ],
        };
        for (w, h) in [(40.0, 56.0), (70.0, 104.0), (120.0, 104.0)] {
            let opts = FigureOptions {
                preset: SizePreset::Custom,
                width_mm: w,
                height_mm: h,
                show_structure: true,
                show_labels: true,
                ..Default::default()
            };
            let scene = build_scene(&input, &opts);
            let svg = render_svg(&scene, false);
            assert!(svg.contains("id=\"contours-2d\""));
            assert!(render_pdf(&scene).starts_with(b"%PDF-1.4\n"));
        }
    }

    #[test]
    fn dense_2d_contour_cap_raises_floor_without_partial_truncation() {
        let nx = 64;
        let ny = 48;
        let f2 = Axis {
            nucleus: "1H".into(),
            points: nx,
            frequency_mhz: 500.0,
            width_hz: 5000.0,
            center_ppm: 5.0,
            ..Default::default()
        };
        let f1 = Axis {
            nucleus: "13C".into(),
            points: ny,
            frequency_mhz: 125.7,
            width_hz: 20000.0,
            center_ppm: 80.0,
            ..Default::default()
        };
        // High-frequency grid with many contour crossings
        let mut data = vec![C::new(0.0, 0.0); nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let s = ((i as f64) * 0.9).sin() * ((j as f64) * 0.9).cos();
                data[j * nx + i].re = s * 100.0;
            }
        }
        let ds = Dataset {
            axes: vec![f2, f1],
            data,
            processed: true,
            solvent: "CDCl3".into(),
            experiment: "hsqc".into(),
            ..Default::default()
        };
        let doc = Document::new(
            "dense-2d".into(),
            std::sync::Arc::new(ds),
            renmr::process::Options::default(),
        )
        .unwrap();
        let input = FigureInput {
            doc: &doc,
            molecule: None,
            active_label: String::new(),
            overlays_1d: Vec::new(),
            stack: Default::default(),
            f2_trace: None,
            f1_trace: None,
            assignments_1d: Vec::new(),
            manual_cross_2d: Vec::new(),
        };
        let opts = FigureOptions::default();
        // Tight segment budget forces floor raising and must set contours_floor_raised = true
        let scene = build_scene_with_budget(&input, &opts, 250);
        assert!(scene.summary.contours_floor_raised);
        assert!(scene.summary.contour_segments <= 250);
    }

    #[test]
    fn embeds_single_atom_and_organometallic_cp_star_structures() {
        let ws = demo_workspace();
        let input_base = FigureInput::from_workspace(&ws).unwrap();
        let opts = FigureOptions::default();

        // Single-atom charged molecule ([Na]+)
        let mut na = renmr::structure::parse("[Na+]").expect("Na+");
        crate::molecule::prepare(&mut na);
        let input_na = FigureInput {
            doc: input_base.doc,
            molecule: Some(&na),
            active_label: String::new(),
            overlays_1d: Vec::new(),
            stack: Default::default(),
            f2_trace: None,
            f1_trace: None,
            assignments_1d: Vec::new(),
            manual_cross_2d: Vec::new(),
        };
        let scene_na = build_scene(&input_na, &opts);
        assert!(scene_na.summary.structure_drawn);
        let svg_na = render_svg(&scene_na, false);
        assert!(svg_na.contains("[Na]⁺"));

        // Organometallic Cp* Ru complex with net charge
        let mut cp = renmr::structure::parse("[Ru+].CC1=C(C)C(C)=C(C)[C-]1C").expect("Ru Cp*");
        crate::molecule::prepare(&mut cp);
        let input_cp = FigureInput {
            doc: input_base.doc,
            molecule: Some(&cp),
            active_label: String::new(),
            overlays_1d: Vec::new(),
            stack: Default::default(),
            f2_trace: None,
            f1_trace: None,
            assignments_1d: Vec::new(),
            manual_cross_2d: Vec::new(),
        };
        let scene_cp = build_scene(&input_cp, &opts);
        assert!(scene_cp.summary.structure_drawn);
        assert!(render_pdf(&scene_cp).starts_with(b"%PDF-1.4\n"));
    }

    #[test]
    fn inch_mode_round_trips_min_and_max_boundaries() {
        for (mm, is_w) in [
            (MIN_WIDTH_MM, true),
            (MAX_WIDTH_MM, true),
            (MIN_HEIGHT_MM, false),
            (MAX_HEIGHT_MM, false),
            (177.8, true),
        ] {
            let formatted = FigureUnit::In.format_mm(mm);
            let parsed: f64 = formatted.parse().expect("inch float");
            let validated = FigureOptions::validate_single_dimension(parsed, FigureUnit::In, is_w)
                .unwrap_or_else(|e| panic!("failed for {mm} mm ({formatted} in): {e}"));
            assert!(
                (validated - mm).abs() <= 0.15,
                "expected {validated} near {mm}"
            );
        }
    }

    #[test]
    fn volume_boxes_2d_leave_contours_unfilled_and_keep_labels_disjoint() {
        let mut ws = demo_workspace();
        let _ = ws.update(crate::work::Msg::Switch(2));
        let _ = ws.update(crate::work::Msg::AutoVolumes2D);
        assert!(!ws.docs[2].volumes_2d.is_empty());
        let input = FigureInput::from_workspace(&ws).unwrap();
        let scene = build_scene(&input, &FigureOptions::default());
        let svg = render_svg(&scene, false);
        let contours_pos = svg.find("id=\"contours-2d\"").expect("contours-2d group");
        let vol_start = svg.find("id=\"volumes-2d\"").expect("volumes-2d group");
        assert!(vol_start > contours_pos);
        let vol_end = svg[vol_start..].find("</g>").expect("end of volumes-2d") + vol_start;
        let vol_block = &svg[vol_start..vol_end];
        // Strip <clipPath>...</clipPath> definitions and check every drawn volume box <rect> has fill="none".
        let mut drawn_rects = 0_usize;
        let mut cursor = vol_block;
        while let Some(pos) = cursor.find("<rect ") {
            let before = &cursor[..pos];
            let inside_clip = before
                .rfind("<clipPath")
                .is_some_and(|c| before.rfind("</clipPath>").is_none_or(|e| e < c));
            let rest = &cursor[pos + 6..];
            let tag = rest.split('>').next().unwrap_or("");
            if !inside_clip {
                drawn_rects += 1;
                assert!(
                    tag.contains("fill=\"none\""),
                    "2D volume rect must stay unfilled to avoid occluding contours: <rect {tag}>"
                );
            }
            cursor = rest;
        }
        assert!(drawn_rects >= 4, "expected drawn 2D volume box rects");
        assert!(render_pdf(&scene).starts_with(b"%PDF-1.4\n"));
    }

    #[test]
    fn renders_multi_spectrum_overlay_vertical_stack_and_staggered_arrays() {
        let mut ws = demo_workspace();
        // Append 5 synthetic array steps of the same 1H nucleus to test multi-trace layouts.
        for step in 1..=5 {
            let mut copy = ws.docs[0].clone();
            copy.name = format!("VT series/T{step}");
            ws.docs.push(copy);
        }
        let _ = ws.update(crate::work::Msg::StackAllSameNucleus);
        assert_eq!(ws.overlays.len(), 5);
        for mode in [
            crate::work::StackMode::Overlay,
            crate::work::StackMode::Vertical,
            crate::work::StackMode::Staggered,
        ] {
            let _ = ws.update(crate::work::Msg::StackMode(mode));
            let input = FigureInput::from_workspace(&ws).expect("figure input");
            assert_eq!(input.overlays_1d.len(), 5);
            let scene = build_scene(&input, &FigureOptions::default());
            let svg = render_svg(&scene, false);
            if mode == crate::work::StackMode::Overlay {
                assert!(svg.contains("id=\"spectrum-1d\""));
                assert!(
                    svg.contains("id=\"overlay-legend\""),
                    "Overlay figure must include trace legend (I7)"
                );
            } else {
                assert!(svg.contains("id=\"stack-traces\""));
            }
            assert!(render_pdf(&scene).starts_with(b"%PDF-1.4\n"));
        }
        // Disabling show_overlays produces a clean single-spectrum figure without legend or stack
        let opts_single = FigureOptions {
            show_overlays: false,
            ..Default::default()
        };
        let input = FigureInput::from_workspace(&ws).expect("figure input");
        let svg_single = render_svg(&build_scene(&input, &opts_single), false);
        assert!(svg_single.contains("id=\"spectrum-1d\""));
        assert!(!svg_single.contains("id=\"overlay-legend\""));
        assert!(!svg_single.contains("id=\"stack-traces\""));
    }
}
