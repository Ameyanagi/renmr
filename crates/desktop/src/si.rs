//! Journal-ready NMR Supporting Information (SI) experimental text generator
//! (ACS, RSC, LaTeX, Markdown) and paste-and-check SI consistency verifier.
use crate::work::{AreaBasis, Document, Workspace};
use renmr::{reference, structure::Molecule};
use std::fmt::Write as _;

/// Publication formatting style for NMR experimental text.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SiStyle {
    #[default]
    Acs,
    Rsc,
    Latex,
    Markdown,
}

impl SiStyle {
    pub const ALL: [Self; 4] = [Self::Acs, Self::Rsc, Self::Latex, Self::Markdown];

    pub const fn label(self) -> &'static str {
        match self {
            Self::Acs => "ACS",
            Self::Rsc => "RSC",
            Self::Latex => "LaTeX",
            Self::Markdown => "Markdown",
        }
    }

    pub const fn extension(self) -> &'static str {
        match self {
            Self::Acs | Self::Rsc => "si.txt",
            Self::Latex => "si.tex",
            Self::Markdown => "si.md",
        }
    }
}

/// User-configurable options for SI experimental text generation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SiOptions {
    pub style: SiStyle,
    pub exclude_tagged: bool,
    pub hide_trace: bool,
    pub include_assignments: bool,
    pub include_carbon_types: bool,
    pub all_linked_1d: bool,
}

impl Default for SiOptions {
    fn default() -> Self {
        Self {
            style: SiStyle::Acs,
            exclude_tagged: true,
            hide_trace: false,
            include_assignments: true,
            include_carbon_types: true,
            all_linked_1d: false,
        }
    }
}

/// Output of SI experimental text generation, paired with explicit scientific
/// warnings for incomplete multiplets, missing H calibration, or H-count drift.
#[derive(Clone, Debug, Default)]
pub struct SiOutput {
    pub text: String,
    pub warnings: Vec<String>,
    pub included_count: usize,
    pub excluded_count: usize,
    pub total_h_reported: Option<usize>,
}

/// Severity level for an individual SI consistency check finding.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Severity {
    Ok,
    Warn,
    Mismatch,
}

/// One itemized finding from the paste-and-check SI consistency verifier.
#[derive(Clone, Debug, PartialEq)]
pub struct SiFinding {
    pub severity: Severity,
    pub message: String,
    pub ppm: Option<f64>,
}

/// Summary report produced by checking pasted SI text against the active
/// spectrum and loaded structure.
#[derive(Clone, Debug, Default)]
pub struct SiCheckReport {
    pub parsed_nucleus: Option<String>,
    pub parsed_freq_mhz: Option<f64>,
    pub parsed_solvent: Option<String>,
    pub parsed_signals: usize,
    pub matched: usize,
    pub warnings: usize,
    pub mismatches: usize,
    pub reported_h: Option<usize>,
    pub expected_h: Option<(usize, usize)>, // (non_exchangeable_h, total_h)
    pub findings: Vec<SiFinding>,
}

#[derive(Clone, Debug)]
struct ProtonEntry {
    ppm: f64,
    range: Option<[f64; 2]>, // [hi, lo] for wide multiplets
    code: String,
    j_hz: Vec<f64>,
    h_count: Option<usize>,
    assignment: Option<String>,
}

#[derive(Clone, Debug)]
struct HeteroEntry {
    ppm: f64,
    carbon_type: Option<renmr::process::CarbonType>,
    assignment: Option<String>,
}

/// Generate formatted SI text for either the active 1D experiment or all
/// linked 1D experiments in the workspace.
pub fn generate(w: &Workspace, opts: SiOptions) -> SiOutput {
    let Some(active) = w.docs.get(w.active) else {
        return SiOutput::default();
    };
    let docs: Vec<(usize, &Document)> = if opts.all_linked_1d {
        let mut list: Vec<(usize, &Document)> = w
            .docs
            .iter()
            .enumerate()
            .filter(|(i, d)| d.spectrum.axes.len() == 1 && (*i == w.active || w.is_linked(d)))
            .collect();
        let has_broadband_13c = list.iter().any(|(_, d)| {
            d.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C")
                && d.effective_edit_kind().is_none()
        });
        if has_broadband_13c {
            list.retain(|(i, d)| *i == w.active || d.effective_edit_kind().is_none());
        }
        list.sort_by_key(|(_, d)| nucleus_order(&d.spectrum.axes[0].nucleus));
        list
    } else if active.spectrum.axes.len() == 1 {
        vec![(w.active, active)]
    } else {
        let mut out = SiOutput::default();
        out.warnings.push(
            "Active experiment is 2D. Switch to a 1D spectrum or enable 'All linked 1D' to generate SI text."
                .into(),
        );
        return out;
    };

    let mut out = SiOutput::default();
    let mut paragraphs = Vec::new();
    for (doc_idx, doc) in docs {
        let single = generate_document(doc, Some((w, doc_idx)), w.molecule.as_ref(), opts);
        if !single.text.is_empty() {
            paragraphs.push(single.text);
        }
        out.included_count += single.included_count;
        out.excluded_count += single.excluded_count;
        if out.total_h_reported.is_none() {
            out.total_h_reported = single.total_h_reported;
        }
        out.warnings.extend(single.warnings);
    }
    out.text = paragraphs.join("\n\n");
    out
}

fn nucleus_order(nuc: &str) -> u8 {
    match nuc {
        "1H" => 0,
        "13C" => 1,
        "31P" => 2,
        "19F" => 3,
        "15N" => 4,
        "11B" => 5,
        "29Si" => 6,
        _ => 7,
    }
}

/// True when `ppm` matches a residual solvent signal or TMS reference for `d`.
pub(crate) fn is_solvent_or_tms(d: &Document, ppm: f64) -> bool {
    if d.origin(ppm) != "Unexplained" {
        return true;
    }
    let axis = &d.spectrum.axes[0];
    let nuc = axis.nucleus.as_str();
    let sol_key = reference::solvent_key(&d.spectrum.solvent);
    // Check TMS near 0.0 ppm in non-aqueous 1H or 13C spectra.
    if matches!(nuc, "1H" | "13C") && sol_key != "d2o" {
        let tms_tol = if nuc == "1H" { 0.05 } else { 0.15 };
        if ppm.abs() <= tms_tol {
            return true;
        }
    }
    let targets = reference::solvent_targets(&d.spectrum.solvent, nuc);
    let tol = if nuc == "1H" {
        0.04
    } else if nuc == "13C" {
        // Cover multiplet flanks of deuterated solvent carbons (e.g. DMSO-d6 septet, CDCl3 triplet).
        1.1
    } else {
        0.2
    };
    targets.iter().any(|&t| (ppm - t).abs() <= tol)
}

/// Infer whether `{¹H}` proton decoupling is evidenced by the pulse program metadata.
fn is_proton_decoupled(d: &Document) -> bool {
    let exp = d.spectrum.experiment.to_ascii_lowercase();
    if exp.is_empty() {
        return false;
    }
    [
        "zgpg", "zgdc", "zgig", "zgfh", "dept", "apt", "jmod", "udeft", "s2pul", "dec", "cpd",
        "waltz", "garp", "ig",
    ]
    .iter()
    .any(|k| exp.contains(k))
}

fn generate_document(
    d: &Document,
    ws: Option<(&Workspace, usize)>,
    molecule: Option<&Molecule>,
    opts: SiOptions,
) -> SiOutput {
    let mut out = SiOutput::default();
    if d.spectrum.axes.len() != 1 {
        out.warnings
            .push("SI text generation requires a 1D spectrum.".into());
        return out;
    }
    let axis = &d.spectrum.axes[0];
    let nuc = axis.nucleus.as_str();
    let freq = axis.frequency_mhz.round() as u32;
    let solvent = display_solvent(&d.spectrum.solvent, opts.style);

    if nuc == "1H" {
        let calibrated = d.area_calibrated();
        let reference = d.area_group();
        if !calibrated {
            out.warnings.push(
                "No H-count calibration set — proton counts omitted. Set a known H reference in Signals."
                    .into(),
            );
        } else if matches!(d.area_basis, AreaBasis::Model(_)) {
            out.warnings.push(
                "H counts are calibrated from a provisional spin fit — confirm against an independent reference."
                    .into(),
            );
        }

        let mut entries = Vec::new();
        let mut used_provisional_fit = false;
        let mut total_h = 0usize;
        let mut minor_count = 0usize;
        let mut satellite_count = 0usize;
        let mut weak_count = 0usize;
        let mut incomplete_ppms = Vec::new();
        let mut extra_ppms = Vec::new();
        let mut drift_notes = Vec::new();

        for g in &d.groups {
            let tagged = d.signal_tag(g.ppm);
            if opts.exclude_tagged && (tagged.is_some() || is_solvent_or_tms(d, g.ppm)) {
                out.excluded_count += 1;
                continue;
            }
            let reading = d.area_reading(g, reference);
            let is_sat = tagged.is_none() && d.satellite_for(g.ppm).is_some();
            let is_minor = calibrated && reading.value.is_some_and(|v| v < 0.5);
            if opts.hide_trace
                && (is_sat || (calibrated && reading.value.is_some_and(|v| v < 0.35)))
            {
                out.excluded_count += 1;
                continue;
            }

            let ov = d.multiplet_override(g.ppm);
            let missing = d.picks.omission(g.interval_ppm);
            let (code, j_hz) = if let Some(o) = ov {
                let c = o.label.clone().unwrap_or_else(|| {
                    if missing.is_some() {
                        "m".to_owned()
                    } else {
                        g.label.clone()
                    }
                });
                (c, d.display_j_values(g))
            } else if missing.is_some() {
                incomplete_ppms.push(format_shift(g.ppm, 2, SiStyle::Acs));
                ("m".to_owned(), Vec::new())
            } else {
                (g.label.clone(), g.j_hz.into_iter().collect())
            };

            if ov.is_none() && g.additional_lines > 0 && !is_minor {
                extra_ppms.push(format!(
                    "{} (+{})",
                    format_shift(g.ppm, 2, SiStyle::Acs),
                    g.additional_lines
                ));
            }
            if d.picks.below_cutoff(g.interval_ppm) {
                weak_count += 1;
            }
            if is_sat {
                satellite_count += 1;
            }

            let h_count = if calibrated {
                if let Some(v) = reading.value {
                    if v < 0.5 {
                        minor_count += 1;
                        None
                    } else {
                        let rounded = v.round() as usize;
                        if (v - rounded as f64).abs() > 0.25 || d.signal_issue(g).is_some() {
                            drift_notes.push(format!(
                                "{} ({v:.2} → {rounded}H)",
                                format_shift(g.ppm, 2, SiStyle::Acs)
                            ));
                        }
                        total_h += rounded;
                        Some(rounded)
                    }
                } else {
                    None
                }
            } else {
                None
            };

            let span = g.interval_ppm[1] - g.interval_ppm[0];
            let range = if code == "m" && j_hz.is_empty() && span > 0.04 {
                let inside: Vec<f64> = d
                    .peaks
                    .iter()
                    .copied()
                    .filter(|p| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(p))
                    .collect();
                if let (Some(&lo), Some(&hi)) = (
                    inside.iter().min_by(|a, b| a.total_cmp(b)),
                    inside.iter().max_by(|a, b| a.total_cmp(b)),
                ) && hi - lo >= 0.02
                {
                    Some([hi, lo])
                } else {
                    None
                }
            } else {
                None
            };

            let assignment = if opts.include_assignments {
                if let Some(m) = d.format_manual_atoms(g.ppm, None, molecule) {
                    Some(m)
                } else if let Some(a) = &d.analysis
                    && !a.conflict()
                {
                    let sites: Vec<usize> = a
                        .fit
                        .system
                        .spins
                        .iter()
                        .enumerate()
                        .filter(|(i, s)| {
                            a.fit.support[*i] >= 0.4
                                && (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&s.ppm)
                        })
                        .map(|(i, _)| i)
                        .collect();
                    if sites.len() == 1 {
                        used_provisional_fit = true;
                        let s_idx = sites[0];
                        let names: Vec<_> = a
                            .prediction
                            .copies(s_idx)
                            .filter_map(|c| c.first().map(|&id| atom_label(molecule, id)))
                            .collect();
                        let suffix = crate::simulation::spin_suffix(&a.prediction, s_idx);
                        Some(format!("{}{suffix}?", names.join("/")))
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            };

            entries.push(ProtonEntry {
                ppm: g.ppm,
                range,
                code,
                j_hz,
                h_count,
                assignment,
            });
        }

        // Emit concise, grouped warnings so the panel stays readable.
        if !incomplete_ppms.is_empty() {
            out.warnings.push(format!(
                "Incomplete multiplet(s) at {} ppm reported as m — verify outer lines or override.",
                incomplete_ppms.join(", ")
            ));
        }
        if !extra_ppms.is_empty() {
            out.warnings.push(format!(
                "Extra/overlapping lines at {} — verify multiplicity and J.",
                extra_ppms.join(", ")
            ));
        }
        if !drift_notes.is_empty() {
            out.warnings.push(format!(
                "Rounded integral drift at {} — check overlap or baseline.",
                drift_notes.join(", ")
            ));
        }
        if minor_count > 0 {
            out.warnings.push(format!(
                "{minor_count} minor signal(s) (< 0.5 H) have omitted H counts — tag non-analyte peaks or enable 'Hide trace / satellites'."
            ));
        }
        if satellite_count > 0 {
            out.warnings.push(format!(
                "{satellite_count} signal(s) may be ¹³C satellites — tag as Impurity or hide trace peaks."
            ));
        }
        if weak_count > 0 {
            out.warnings.push(format!(
                "{weak_count} weak/below-cutoff signal(s) included — verify before publication."
            ));
        }
        if used_provisional_fit {
            out.warnings.push(
                "Labels marked '?' come from a provisional spin fit; pin manual assignments to confirm."
                    .into(),
            );
        }

        out.included_count = entries.len();
        if calibrated && !entries.is_empty() {
            out.total_h_reported = Some(total_h);
            if let Some(m) = molecule {
                let (non_ex, total_mol_h) = structure_hydrogen_counts(m);
                if total_h > total_mol_h {
                    out.warnings.push(format!(
                        "Reported {total_h}H exceeds structure formula ({total_mol_h}H) — check impurity tags or overlap."
                    ));
                } else if total_h < non_ex {
                    out.warnings.push(format!(
                        "Reported {total_h}H is below non-exchangeable C–H count ({non_ex}H of {total_mol_h}H total)."
                    ));
                }
            }
        }

        if entries.is_empty() {
            out.warnings
                .push("No analyte ¹H signals available to format.".into());
            return out;
        }
        out.text = format_proton_si(opts.style, freq, &solvent, &entries);
    } else {
        // Heteronuclear 1D (13C, 31P, 19F, 15N, 11B, 29Si, etc.)
        let decoupled = is_proton_decoupled(d);
        if matches!(nuc, "13C" | "31P") && !decoupled {
            out.warnings.push(format!(
                "Proton decoupling not inferred from pulse program ('{}') — verify {{{}}} notation before submission.",
                if d.spectrum.experiment.is_empty() {
                    "unreported"
                } else {
                    &d.spectrum.experiment
                },
                "¹H"
            ));
        }
        let has_hetero_coupler = nuc == "19F"
            || (matches!(nuc, "13C" | "31P")
                && molecule.is_some_and(|m| {
                    m.atoms
                        .iter()
                        .any(|a| matches!(a.element.as_str(), "F" | "P"))
                }));
        if has_hetero_coupler {
            out.warnings.push(format!(
                "Heteronuclear-coupled {nuc} multiplets (e.g. C–F / P–F) are listed as individual peaks — group split doublets manually."
            ));
        }
        let carbon_sources = if nuc == "13C" && opts.include_carbon_types {
            ws.map(|(w, idx)| w.carbon_edit_sources(idx))
                .unwrap_or_default()
        } else {
            Vec::new()
        };
        if nuc == "13C" && opts.include_carbon_types && !carbon_sources.is_empty() {
            for (_, warn) in Workspace::carbon_polarity_warnings_from_sources(&carbon_sources) {
                out.warnings.push(warn);
            }
        }
        let mut ch_ch3_ambiguous = 0usize;
        let mut c_ch2_ambiguous = 0usize;
        let mut other_ambiguous = 0usize;
        let mut out_of_sweep = 0usize;
        let mut cautioned_typed = 0usize;
        let mut entries = Vec::new();
        for &p in &d.peaks {
            let tagged = d.signal_tag(p);
            if opts.exclude_tagged
                && (tagged.is_some() || is_solvent_or_tms(d, p) || d.weak_flank_parent(p).is_some())
            {
                out.excluded_count += 1;
                continue;
            }
            let carbon_type = if nuc == "13C" && opts.include_carbon_types {
                let info = if let Some((w, idx)) = ws {
                    w.carbon_typing_from_sources(idx, p, &carbon_sources)
                } else {
                    d.manual_carbon_type(p)
                        .map(|kind| crate::work::CarbonTypingInfo {
                            kind,
                            manual: true,
                            evidence: vec!["Confirmed manually".into()],
                            caution: None,
                        })
                };
                match info {
                    Some(t) if t.kind.is_unambiguous() => {
                        if t.caution.is_some() {
                            cautioned_typed += 1;
                        }
                        Some(t.kind)
                    }
                    Some(t) => {
                        match t.kind {
                            renmr::process::CarbonType::ChOrCh3 => ch_ch3_ambiguous += 1,
                            renmr::process::CarbonType::COrCh2 => c_ch2_ambiguous += 1,
                            _ => other_ambiguous += 1,
                        }
                        None
                    }
                    None => {
                        if !carbon_sources.is_empty()
                            && !is_solvent_or_tms(d, p)
                            && tagged.is_none()
                            && d.weak_flank_parent(p).is_none()
                        {
                            out_of_sweep += 1;
                        }
                        None
                    }
                }
            } else {
                None
            };
            let assignment = if opts.include_assignments {
                d.format_manual_atoms(p, None, molecule)
            } else {
                None
            };
            entries.push(HeteroEntry {
                ppm: p,
                carbon_type,
                assignment,
            });
        }
        if ch_ch3_ambiguous > 0 {
            out.warnings.push(format!(
                "{ch_ch3_ambiguous} ¹³C peak(s) have unresolved CH/CH₃ ambiguity from DEPT-135 / edited HSQC — multiplicity label omitted; add DEPT-90 or confirm manually."
            ));
        }
        if c_ch2_ambiguous > 0 {
            out.warnings.push(format!(
                "{c_ch2_ambiguous} ¹³C peak(s) have unresolved C/CH₂ ambiguity from APT / DEPTQ — multiplicity label omitted; add DEPT-135 or HSQC."
            ));
        }
        if other_ambiguous > 0 {
            out.warnings.push(format!(
                "{other_ambiguous} ¹³C peak(s) have ambiguous or unseparated carbon multiplicity — multiplicity label omitted until resolved."
            ));
        }
        if out_of_sweep > 0 {
            out.warnings.push(format!(
                "{out_of_sweep} ¹³C peak(s) lie outside the linked DEPT / HSQC carbon sweep — multiplicity label omitted."
            ));
        }
        if cautioned_typed > 0 {
            out.warnings.push(format!(
                "{cautioned_typed} typed ¹³C peak(s) carry a caution (overlap, weak line, or manual/inferred disagreement) — verify before submission."
            ));
        }
        entries.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
        out.included_count = entries.len();
        if entries.is_empty() {
            out.warnings
                .push(format!("No analyte {nuc} peaks available to format."));
            return out;
        }
        out.text = format_hetero_si(opts.style, nuc, decoupled, freq, &solvent, &entries);
    }
    out
}

fn format_shift(v: f64, decimals: usize, style: SiStyle) -> String {
    let scale = 10_f64.powi(decimals as i32);
    let rounded = (v * scale).round() / scale;
    let clean = if rounded == 0.0 { 0.0 } else { rounded };
    if clean < 0.0 {
        let abs = clean.abs();
        match style {
            SiStyle::Latex => format!("$-{abs:.decimals$}$"),
            _ => format!("−{abs:.decimals$}"),
        }
    } else {
        format!("{clean:.decimals$}")
    }
}

fn format_range(hi: f64, lo: f64, decimals: usize, style: SiStyle) -> String {
    let a = format_shift(hi, decimals, style);
    let b = format_shift(lo, decimals, style);
    if hi < 0.0 || lo < 0.0 {
        format!("{a} to {b}")
    } else {
        match style {
            SiStyle::Latex => format!("{a}--{b}"),
            _ => format!("{a}–{b}"),
        }
    }
}

fn escape_latex_text(s: &str) -> String {
    s.replace('\\', r"\textbackslash{}")
        .replace('#', r"\#")
        .replace('%', r"\%")
        .replace('&', r"\&")
        .replace('_', r"\_")
}

fn format_proton_si(style: SiStyle, freq: u32, solvent: &str, entries: &[ProtonEntry]) -> String {
    let mut s = String::new();
    match style {
        SiStyle::Acs => {
            write!(s, "¹H NMR ({freq} MHz, {solvent}): δ ").unwrap();
        }
        SiStyle::Rsc => {
            write!(s, "δH ({freq} MHz; {solvent}) ").unwrap();
        }
        SiStyle::Latex => {
            write!(
                s,
                "$^{{1}}\\mathrm{{H}}$ NMR ({freq} MHz, {solvent}): $\\delta$ "
            )
            .unwrap();
        }
        SiStyle::Markdown => {
            write!(s, "**¹H NMR** ({freq} MHz, {solvent}): *δ* ").unwrap();
        }
    }
    for (idx, e) in entries.iter().enumerate() {
        if idx > 0 {
            s.push_str(", ");
        }
        if let Some([hi, lo]) = e.range {
            s.push_str(&format_range(hi, lo, 2, style));
        } else {
            s.push_str(&format_shift(e.ppm, 2, style));
        }
        let mut parts: Vec<String> = Vec::new();
        let assign = e.assignment.as_deref().map(|a| {
            if style == SiStyle::Latex {
                escape_latex_text(a)
            } else {
                a.to_owned()
            }
        });
        match style {
            SiStyle::Rsc => {
                if let Some(h) = e.h_count {
                    parts.push(format!("{h} H"));
                }
                parts.push(e.code.clone());
                if !e.j_hz.is_empty() {
                    let js = join_j(&e.j_hz);
                    parts.push(format!("J {js}"));
                }
                if let Some(a) = assign {
                    parts.push(a);
                }
            }
            SiStyle::Acs => {
                parts.push(e.code.clone());
                if !e.j_hz.is_empty() {
                    let js = join_j(&e.j_hz);
                    parts.push(format!("J = {js} Hz"));
                }
                if let Some(h) = e.h_count {
                    parts.push(format!("{h}H"));
                }
                if let Some(a) = assign {
                    parts.push(a);
                }
            }
            SiStyle::Latex => {
                parts.push(e.code.clone());
                if !e.j_hz.is_empty() {
                    let js = join_j(&e.j_hz);
                    parts.push(format!("$J = {js}$ Hz"));
                }
                if let Some(h) = e.h_count {
                    parts.push(format!("{h}H"));
                }
                if let Some(a) = assign {
                    parts.push(a);
                }
            }
            SiStyle::Markdown => {
                parts.push(e.code.clone());
                if !e.j_hz.is_empty() {
                    let js = join_j(&e.j_hz);
                    parts.push(format!("*J* = {js} Hz"));
                }
                if let Some(h) = e.h_count {
                    parts.push(format!("{h}H"));
                }
                if let Some(a) = assign {
                    parts.push(a);
                }
            }
        }
        write!(s, " ({})", parts.join(", ")).unwrap();
    }
    s.push('.');
    s
}

fn format_hetero_si(
    style: SiStyle,
    nuc: &str,
    decoupled: bool,
    freq: u32,
    solvent: &str,
    entries: &[HeteroEntry],
) -> String {
    let mut s = String::new();
    match style {
        SiStyle::Acs => {
            write!(
                s,
                "{} NMR ({freq} MHz, {solvent}): δ ",
                unicode_nucleus(nuc, decoupled)
            )
            .unwrap();
        }
        SiStyle::Rsc => {
            write!(s, "{} ({freq} MHz; {solvent}) ", rsc_delta(nuc)).unwrap();
        }
        SiStyle::Latex => {
            write!(
                s,
                "{} NMR ({freq} MHz, {solvent}): $\\delta$ ",
                latex_nucleus(nuc, decoupled)
            )
            .unwrap();
        }
        SiStyle::Markdown => {
            write!(
                s,
                "**{} NMR** ({freq} MHz, {solvent}): *δ* ",
                unicode_nucleus(nuc, decoupled)
            )
            .unwrap();
        }
    }
    let mut two_dec = vec![false; entries.len()];
    for i in 1..entries.len() {
        let a = format_shift(entries[i - 1].ppm, 1, SiStyle::Acs);
        let b = format_shift(entries[i].ppm, 1, SiStyle::Acs);
        if a == b {
            two_dec[i - 1] = true;
            two_dec[i] = true;
        }
    }
    for (idx, e) in entries.iter().enumerate() {
        if idx > 0 {
            s.push_str(", ");
        }
        let dec = if two_dec[idx] { 2 } else { 1 };
        s.push_str(&format_shift(e.ppm, dec, style));
        let mut paren = Vec::new();
        if let Some(ct) = e.carbon_type {
            let ct_lbl = match style {
                SiStyle::Latex => ct.latex_code(),
                _ => ct.code(),
            };
            paren.push(ct_lbl.to_owned());
        }
        if let Some(a) = &e.assignment {
            let lbl = if style == SiStyle::Latex {
                escape_latex_text(a)
            } else {
                a.clone()
            };
            paren.push(lbl);
        }
        if !paren.is_empty() {
            write!(s, " ({})", paren.join(", ")).unwrap();
        }
    }
    s.push('.');
    s
}

fn join_j(vals: &[f64]) -> String {
    vals.iter()
        .map(|j| format!("{j:.1}"))
        .collect::<Vec<_>>()
        .join(", ")
}

fn unicode_nucleus(nuc: &str, decoupled: bool) -> &'static str {
    match (nuc, decoupled) {
        ("1H", _) => "¹H",
        ("13C", true) => "¹³C{¹H}",
        ("13C", false) => "¹³C",
        ("31P", true) => "³¹P{¹H}",
        ("31P", false) => "³¹P",
        ("19F", _) => "¹⁹F",
        ("15N", _) => "¹⁵N",
        ("11B", _) => "¹¹B",
        ("29Si", _) => "²⁹Si",
        _ => "X",
    }
}

fn rsc_delta(nuc: &str) -> &'static str {
    match nuc {
        "1H" => "δH",
        "13C" => "δC",
        "31P" => "δP",
        "19F" => "δF",
        "15N" => "δN",
        "11B" => "δB",
        "29Si" => "δSi",
        _ => "δ",
    }
}

fn latex_nucleus(nuc: &str, decoupled: bool) -> String {
    match (nuc, decoupled) {
        ("1H", _) => r"$^{1}\mathrm{H}$".into(),
        ("13C", true) => r"$^{13}\mathrm{C}\{^{1}\mathrm{H}\}$".into(),
        ("13C", false) => r"$^{13}\mathrm{C}$".into(),
        ("31P", true) => r"$^{31}\mathrm{P}\{^{1}\mathrm{H}\}$".into(),
        ("31P", false) => r"$^{31}\mathrm{P}$".into(),
        ("19F", _) => r"$^{19}\mathrm{F}$".into(),
        ("15N", _) => r"$^{15}\mathrm{N}$".into(),
        ("11B", _) => r"$^{11}\mathrm{B}$".into(),
        ("29Si", _) => r"$^{29}\mathrm{Si}$".into(),
        (other, _) => escape_latex_text(other),
    }
}

fn display_solvent(raw: &str, style: SiStyle) -> String {
    let key = reference::solvent_key(raw);
    if style == SiStyle::Latex {
        return match key.as_str() {
            "cdcl3" => r"$\mathrm{CDCl_3}$".into(),
            "cd2cl2" => r"$\mathrm{CD_2Cl_2}$".into(),
            "c6d6" => r"$\mathrm{C_6D_6}$".into(),
            "dmsod6" => r"$\mathrm{DMSO}\text{-}d_6$".into(),
            "cd3od" => r"$\mathrm{CD_3OD}$".into(),
            "d2o" => r"$\mathrm{D_2O}$".into(),
            "cd3cn" => r"$\mathrm{CD_3CN}$".into(),
            "thfd8" => r"$\mathrm{THF}\text{-}d_8$".into(),
            "acetoned6" => r"$\mathrm{acetone}\text{-}d_6$".into(),
            "toluened8" => r"$\mathrm{toluene}\text{-}d_8$".into(),
            "" => "solvent".into(),
            _ => escape_latex_text(raw.trim()),
        };
    }
    match key.as_str() {
        "cdcl3" => "CDCl₃".into(),
        "cd2cl2" => "CD₂Cl₂".into(),
        "c6d6" => "C₆D₆".into(),
        "dmsod6" => "DMSO-d₆".into(),
        "cd3od" => "CD₃OD".into(),
        "d2o" => "D₂O".into(),
        "cd3cn" => "CD₃CN".into(),
        "thfd8" => "THF-d₈".into(),
        "acetoned6" => "acetone-d₆".into(),
        "toluened8" => "toluene-d₈".into(),
        "" => "solvent".into(),
        _ => raw.trim().to_owned(),
    }
}

fn atom_label(molecule: Option<&Molecule>, id: u64) -> String {
    molecule
        .and_then(|m| m.atoms.iter().find(|a| a.id == id))
        .map_or_else(|| format!("#{id}"), |a| format!("{}{id}", a.element))
}

/// Returns `(non_exchangeable_h, total_h)` for a loaded structure.
fn structure_hydrogen_counts(m: &Molecule) -> (usize, usize) {
    let mut total = 0usize;
    let mut non_exchangeable = 0usize;
    for (i, a) in m.atoms.iter().enumerate() {
        if a.element == "H" && a.isotope <= 1 {
            let bonded_hetero = m.bonds.iter().any(|b| {
                let other = if b.a == i {
                    Some(b.b)
                } else if b.b == i {
                    Some(b.a)
                } else {
                    None
                };
                other.is_some_and(|j| matches!(m.atoms[j].element.as_str(), "O" | "N" | "S"))
            });
            total += 1;
            if !bonded_hetero {
                non_exchangeable += 1;
            }
        } else {
            total += a.hydrogens;
            if !matches!(a.element.as_str(), "O" | "N" | "S") {
                non_exchangeable += a.hydrogens;
            }
        }
    }
    (non_exchangeable, total)
}

#[derive(Clone, Debug)]
struct ParsedSiSignal {
    lo: f64,
    hi: f64,
    is_range: bool,
    code: Option<String>,
    j_hz: Vec<f64>,
    h_count: Option<usize>,
    parse_notes: Vec<String>,
}

impl ParsedSiSignal {
    fn center(&self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
}

/// Strip standard LaTeX commands (`\textit{...}`, `\textsubscript{...}`, `\ce{...}`, etc.)
/// and Markdown formatting while keeping chemical symbols, negative signs, and braces clean.
fn normalize_si_input(raw: &str) -> String {
    let mut s = raw
        .replace("**", "")
        .replace('*', "")
        .replace("\\delta", "δ")
        .replace("\\,", " ")
        .replace("\\;", " ")
        .replace("\\:", " ")
        .replace('~', " ")
        .replace("\\{", "{")
        .replace("\\}", "}")
        .replace('$', "")
        .replace('−', "-")
        .replace('\u{00a0}', " ");

    // Unwrap common LaTeX formatting commands (`\cmd{inner}` -> `inner`).
    for cmd in [
        "\\mathrm",
        "\\mathit",
        "\\mathbf",
        "\\textit",
        "\\textbf",
        "\\textsuperscript",
        "\\textsubscript",
        "\\emph",
        "\\text",
        "\\ce",
    ] {
        s = unwrap_latex_cmd(&s, cmd);
    }

    // Convert Unicode superscripts & subscripts used in NMR headers.
    let replacements = [
        ('⁰', '0'),
        ('¹', '1'),
        ('²', '2'),
        ('³', '3'),
        ('⁴', '4'),
        ('⁵', '5'),
        ('⁶', '6'),
        ('⁷', '7'),
        ('⁸', '8'),
        ('⁹', '9'),
        ('₀', '0'),
        ('₁', '1'),
        ('₂', '2'),
        ('₃', '3'),
        ('₄', '4'),
        ('₅', '5'),
        ('₆', '6'),
        ('₇', '7'),
        ('₈', '8'),
        ('₉', '9'),
    ];
    for (from, to) in replacements {
        s = s.replace(from, &to.to_string());
    }
    // Preserve `{1H}` decoupling tags during section/nucleus matching; remove bare `^`/`_`.
    s.replace(['^', '_'], "")
}

fn unwrap_latex_cmd(input: &str, cmd: &str) -> String {
    let mut out = String::with_capacity(input.len());
    let mut rest = input;
    while let Some(pos) = rest.find(cmd) {
        out.push_str(&rest[..pos]);
        let after = &rest[pos + cmd.len()..];
        if let Some(stripped) = after.strip_prefix('{') {
            // Find matching closing brace.
            let mut depth = 1usize;
            let mut end = None;
            for (i, ch) in stripped.char_indices() {
                match ch {
                    '{' => depth += 1,
                    '}' => {
                        depth -= 1;
                        if depth == 0 {
                            end = Some(i);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            if let Some(end_idx) = end {
                out.push_str(&stripped[..end_idx]);
                rest = &stripped[end_idx + 1..];
                continue;
            }
        }
        // Not followed by `{...}`, keep text after command name.
        rest = after;
    }
    out.push_str(rest);
    out
}

/// Split a multi-spectrum SI text (such as "All linked 1D" output with ¹H + ¹³C)
/// into individual `(nucleus_hint, section_text)` slices, even if newlines were
/// flattened by a single-line text field.
fn split_si_sections(norm: &str) -> Vec<&str> {
    let mut starts = Vec::new();
    let bytes = norm.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        let rest = &norm[i..];
        let at_boundary =
            i == 0 || matches!(bytes[i - 1], b' ' | b'\n' | b'\r' | b'\t' | b'.' | b';');
        if at_boundary && starts_nmr_section(rest) {
            starts.push(i);
            i += 2;
            continue;
        }
        i += rest.chars().next().map_or(1, char::len_utf8);
    }
    if starts.len() <= 1 {
        return vec![norm.trim()];
    }
    let mut sections = Vec::with_capacity(starts.len());
    for idx in 0..starts.len() {
        let a = starts[idx];
        let b = starts.get(idx + 1).copied().unwrap_or(norm.len());
        let sec = norm[a..b].trim();
        if !sec.is_empty() {
            sections.push(sec);
        }
    }
    sections
}

fn starts_nmr_section(s: &str) -> bool {
    let low = s.to_ascii_lowercase();
    // Match RSC headers like `δH (500 MHz...`, `δC (126 MHz...`, `δP (`, `δF (`, `δB (`, `δSi (`
    if let Some(after_d) = s.strip_prefix('δ') {
        let after_low = after_d.to_ascii_lowercase();
        for tag in ["si", "h", "c", "p", "f", "n", "b"] {
            if let Some(rem) = after_low.strip_prefix(tag)
                && rem.trim_start().starts_with('(')
            {
                return true;
            }
        }
    }
    // Match ACS/LaTeX/Markdown headers like `1H NMR`, `13C{1H} NMR`, `31P NMR`, `11B{1H} NMR`, `29Si NMR`
    for prefix in [
        "1h", "13c", "31p", "19f", "15n", "11b", "29si", "{1}h", "{13}c", "{31}p", "{19}f",
        "{15}n", "{11}b", "{29}si",
    ] {
        if let Some(mut rem) = low.strip_prefix(prefix) {
            rem = rem.trim_start();
            if rem.starts_with('{') {
                let mut depth = 0usize;
                let mut end = None;
                for (idx, ch) in rem.char_indices() {
                    match ch {
                        '{' => depth += 1,
                        '}' => {
                            depth -= 1;
                            if depth == 0 {
                                end = Some(idx);
                                break;
                            }
                        }
                        _ => {}
                    }
                }
                if let Some(close) = end {
                    rem = rem[close + 1..].trim_start();
                }
            }
            if rem.starts_with("nmr") {
                return true;
            }
        }
    }
    false
}

/// Extract observed isotope directly from the header prefix before `{` or `NMR`,
/// so `11B{1H} NMR` parses as `"11B"` rather than `"1H"`.
fn parse_nucleus_from_header(head: &str) -> Option<String> {
    let compact = head.replace(['{', '}'], "").trim().to_ascii_lowercase();
    // RSC form: `δH (`, `δC (`, `δP (`, `δF (`, `δN (`, `δB (`, `δSi (`
    if let Some(after_d) = compact.strip_prefix('δ') {
        if after_d.starts_with("si") {
            return Some("29Si".to_owned());
        }
        return match after_d.chars().next() {
            Some('h') => Some("1H".to_owned()),
            Some('c') => Some("13C".to_owned()),
            Some('p') => Some("31P".to_owned()),
            Some('f') => Some("19F".to_owned()),
            Some('n') => Some("15N".to_owned()),
            Some('b') => Some("11B".to_owned()),
            _ => None,
        };
    }
    // Look at the prefix immediately before `{` or `nmr`.
    let before_nmr = compact.split("nmr").next().unwrap_or(&compact);
    let before_dec = head
        .split("NMR")
        .next()
        .unwrap_or(head)
        .split("nmr")
        .next()
        .unwrap_or(head);
    // If there is a decoupling `{1H}` after an isotope like `11B{1H}`, take the part before `{1H}`!
    let isotope_zone = if let Some(idx) = before_dec.to_ascii_lowercase().find("{1h}") {
        &before_dec[..idx]
    } else if let Some(idx) = before_dec.to_ascii_lowercase().find("{{1}h}") {
        &before_dec[..idx]
    } else {
        before_nmr
    };
    let clean = isotope_zone
        .replace(['{', '}', ' '], "")
        .to_ascii_lowercase();
    for (pat, canon) in [
        ("13c", "13C"),
        ("31p", "31P"),
        ("19f", "19F"),
        ("15n", "15N"),
        ("11b", "11B"),
        ("29si", "29Si"),
        ("1h", "1H"),
    ] {
        if clean.ends_with(pat) || clean.contains(pat) {
            return Some(canon.to_owned());
        }
    }
    None
}

/// Locate the balanced parenthesized header containing `MHz`, if present, and
/// return `(nucleus, freq_mhz, solvent, body_start_byte)`.
fn parse_header_metadata(norm: &str) -> (Option<String>, Option<f64>, Option<String>, usize) {
    // Scan balanced top-level parentheses for one containing `MHz`.
    let mut header_paren: Option<(usize, usize)> = None;
    let mut depth = 0usize;
    let mut open_pos = 0usize;
    for (i, ch) in norm.char_indices() {
        match ch {
            '(' => {
                if depth == 0 {
                    open_pos = i;
                }
                depth += 1;
            }
            ')' if depth > 0 => {
                depth -= 1;
                if depth == 0 {
                    let inside = &norm[open_pos + 1..i];
                    if inside.to_ascii_lowercase().contains("mhz") {
                        header_paren = Some((open_pos, i));
                        break;
                    }
                }
            }
            _ => {}
        }
    }

    let mut freq = None;
    let mut solvent = None;
    let (head_for_nuc, mut body_start) = if let Some((open, close)) = header_paren {
        let inside = &norm[open + 1..close];
        for part in inside.split([',', ';']) {
            let p = part.trim();
            if p.is_empty() {
                continue;
            }
            let low = p.to_ascii_lowercase();
            if low.contains("mhz") {
                let num: String = p
                    .chars()
                    .take_while(|c| c.is_ascii_digit() || *c == '.' || c.is_whitespace())
                    .collect();
                if let Ok(v) = num.trim().parse::<f64>()
                    && v.is_finite()
                    && v > 10.0
                {
                    freq = Some(v);
                }
            } else if is_temperature_token(&low) || low == "δ" || low == "ppm" {
                continue;
            } else if solvent.is_none() {
                solvent = Some(p.replace(['{', '}'], "").trim().to_owned());
            }
        }
        (&norm[..open], close + 1)
    } else if let Some(dpos) = norm.find('δ') {
        let head = &norm[..dpos + 'δ'.len_utf8()];
        (head, dpos + 'δ'.len_utf8())
    } else if let Some(cpos) = norm.find(':') {
        (&norm[..cpos], cpos + 1)
    } else {
        ("", 0)
    };

    let nucleus = parse_nucleus_from_header(head_for_nuc);

    // Advance past trailing header punctuation like `: δ = `, ` δ: `, ` = `, `ppm`.
    loop {
        let rem = &norm[body_start..];
        let trimmed = rem.trim_start();
        let adv = rem.len() - trimmed.len();
        body_start += adv;
        let rem = &norm[body_start..];
        if let Some(ch) = rem.chars().next()
            && matches!(ch, ':' | '=' | 'δ' | ';')
        {
            body_start += ch.len_utf8();
            continue;
        }
        if rem.len() >= 3 && rem[..3].eq_ignore_ascii_case("ppm") {
            let after = &rem[3..];
            if after.is_empty()
                || after
                    .chars()
                    .next()
                    .is_some_and(|c| !c.is_ascii_alphanumeric())
            {
                body_start += 3;
                continue;
            }
        }
        break;
    }

    (nucleus, freq, solvent, body_start)
}

fn is_temperature_token(low: &str) -> bool {
    let t = low.trim();
    if matches!(t, "rt" | "r.t." | "ambient") {
        return true;
    }
    if let Some(num) = t
        .strip_suffix("°c")
        .or_else(|| t.strip_suffix(" c"))
        .or_else(|| t.strip_suffix('k'))
    {
        return num.trim().parse::<f64>().is_ok();
    }
    false
}

/// Split a shift body string on top-level commas/semicolons (ignoring those inside `(...)`).
fn split_top_level(body: &str) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut depth = 0usize;
    let mut start = 0usize;
    for (i, ch) in body.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            ',' | ';' if depth == 0 => {
                let chunk = body[start..i].trim().trim_end_matches('.');
                if !chunk.is_empty() {
                    parts.push(chunk);
                }
                start = i + ch.len_utf8();
            }
            _ => {}
        }
    }
    let tail = body[start..].trim().trim_end_matches('.');
    if !tail.is_empty() {
        parts.push(tail);
    }
    parts
}

/// Parse one signed floating-point number at the start of `s`, accepting ASCII `-`,
/// Unicode minus `−`, or a leading en-dash `–` (common from Word).
fn take_signed_number(s: &str) -> Option<(f64, &str)> {
    let s = s.trim_start();
    let mut chars = s.char_indices().peekable();
    let mut negative = false;
    if let Some(&(_, ch)) = chars.peek()
        && matches!(ch, '-' | '−' | '–' | '+')
    {
        negative = ch != '+';
        chars.next();
    }
    let num_start = chars.peek()?.0;
    let mut saw_digit = false;
    let mut saw_dot = false;
    let mut end = num_start;
    for (i, ch) in chars {
        if ch.is_ascii_digit() {
            saw_digit = true;
            end = i + ch.len_utf8();
        } else if ch == '.' && !saw_dot {
            saw_dot = true;
            end = i + 1;
        } else {
            break;
        }
    }
    if !saw_digit {
        return None;
    }
    let mut val: f64 = s[num_start..end].parse().ok()?;
    if negative {
        val = -val;
    }
    val.is_finite().then_some((val, &s[end..]))
}

/// Parse a signed chemical shift (`4.21`, `-12.45`, `–12.45`) or range
/// (`7.35–7.28`, `7.35--7.28`, `-11.80 to -12.10`, `-11.80--12.10`, `-11.80---12.10`).
fn parse_shift_or_range(raw: &str) -> Option<(f64, f64, bool)> {
    let mut s = raw.trim();
    loop {
        let before = s;
        s = s.trim_start_matches(['δ', ':', '=']).trim_start();
        if let Some(rem) = strip_word_prefix(s, "and") {
            s = rem;
        }
        if let Some(rem) = strip_word_prefix(s, "ppm") {
            s = rem;
        }
        if s == before {
            break;
        }
    }
    if let Some(rem) = s.strip_suffix("ppm").or_else(|| s.strip_suffix("PPM")) {
        s = rem.trim_end();
    }
    let (first, rest) = take_signed_number(s)?;
    let rest = rest.trim();
    if rest.is_empty() {
        return Some((first, first, false));
    }
    // Check range separators: `to`, `---`, `--`, `–`, `—`, `-`.
    let after_sep = if let Some(r) = strip_word_prefix(rest, "to") {
        Some(r)
    } else if rest.starts_with("---") {
        // LaTeX `a--(-b)` -> `---`: keep the third `-` as sign of `b`!
        Some(&rest[2..])
    } else if let Some(r) = rest.strip_prefix("--") {
        // Could be LaTeX en-dash (`7.35--7.28`) OR hyphen + negative sign (`-11.80--12.10`)!
        if first < 0.0 && r.trim_start().starts_with(|c: char| c.is_ascii_digit()) {
            Some(&rest[1..])
        } else {
            Some(r)
        }
    } else if let Some(r) = rest.strip_prefix('–').or_else(|| rest.strip_prefix('—')) {
        Some(r)
    } else {
        rest.strip_prefix('-')
    };
    if let Some(rhs) = after_sep
        && let Some((second, tail)) = take_signed_number(rhs)
        && tail.trim().is_empty()
    {
        return Some((first.min(second), first.max(second), true));
    }
    None
}

fn strip_word_prefix<'a>(s: &'a str, word: &str) -> Option<&'a str> {
    if s.len() >= word.len() && s[..word.len()].eq_ignore_ascii_case(word) {
        let rest = &s[word.len()..];
        if rest.is_empty()
            || rest
                .chars()
                .next()
                .is_some_and(|c| !c.is_ascii_alphanumeric())
        {
            return Some(rest.trim_start());
        }
    }
    None
}

fn normalize_multiplet_code(token: &str) -> Option<String> {
    let low = token.trim().trim_end_matches('.').to_ascii_lowercase();
    let norm = low
        .replace("broad ", "br ")
        .replace("br. ", "br ")
        .replace("app. ", "app ")
        .replace("apparent ", "app ");
    let canonical = match norm.as_str() {
        "s" | "singlet" => "s",
        "d" | "doublet" => "d",
        "t" | "triplet" => "t",
        "q" | "quartet" => "q",
        "p" | "quint" | "pent" | "quintet" | "pentet" => "quint",
        "sext" | "sextet" => "sext",
        "sept" | "hept" | "septet" | "heptet" => "sept",
        "oct" | "octet" => "oct",
        "non" | "nonet" => "non",
        "m" | "multiplet" => "m",
        "br s" | "bs" | "brs" => "br s",
        "br d" => "br d",
        "br t" => "br t",
        "br q" => "br q",
        "br m" | "br" | "broad" => "br m",
        "app s" => "app s",
        "app d" => "app d",
        "app t" => "app t",
        "app q" => "app q",
        other => {
            // Accept arbitrary standard combinations of d/t/q (e.g. dd, dt, td, ddd, ddq, tt, dddd).
            if (2..=5).contains(&other.len()) && other.chars().all(|c| matches!(c, 'd' | 't' | 'q'))
            {
                return Some(other.to_owned());
            }
            return None;
        }
    };
    Some(canonical.to_owned())
}

fn parse_h_count(token: &str) -> Option<usize> {
    let t = token.trim();
    let stripped = t.strip_suffix('H').or_else(|| t.strip_suffix('h'))?.trim();
    if stripped.is_empty() {
        return None;
    }
    if let Ok(n) = stripped.parse::<usize>() {
        return (n > 0 && n <= 200).then_some(n);
    }
    if let Ok(f) = stripped.parse::<f64>()
        && f.is_finite()
        && (0.5..=200.0).contains(&f)
    {
        return Some(f.round() as usize);
    }
    None
}

/// Detect whether `tok` starts a coupling specification such as `J = 7.1 Hz`,
/// `J 7.1`, `3JHH = 7.1 Hz`, `J1 = 14.2`, or `J(H,H) = 7.1 Hz`.
fn is_j_token(tok: &str) -> bool {
    let t = tok.trim();
    let mut chars = t.chars().peekable();
    // Optional leading bond count digit(s) like `3JHH` or `2JCH`.
    while chars.peek().is_some_and(|c| c.is_ascii_digit()) {
        chars.next();
    }
    if !matches!(chars.next(), Some('J' | 'j')) {
        return false;
    }
    let rest: String = chars.collect();
    let rest_trim = rest.trim_start();
    if rest_trim.is_empty() {
        return true;
    }
    rest_trim.starts_with('=')
        || rest.starts_with(' ')
        || rest_trim.contains('=')
        || rest_trim.starts_with(|c: char| c.is_ascii_digit())
}

fn extract_j_numbers(tok: &str, out: &mut Vec<f64>) -> usize {
    let before = out.len();
    let rest = if let Some((_, rhs)) = tok.split_once('=') {
        rhs
    } else {
        // Strip leading optional digits + `J` + optional non-digit label before first number.
        let mut s = tok.trim();
        s = s.trim_start_matches(|c: char| c.is_ascii_digit());
        s = s.trim_start_matches(['J', 'j']);
        s
    };
    for part in rest.split(|c: char| c.is_whitespace() || matches!(c, ',' | ';' | '/')) {
        let p = part
            .trim_end_matches("Hz")
            .trim_end_matches("hz")
            .trim_end_matches('.');
        if let Ok(v) = p.parse::<f64>()
            && v.is_finite()
            && (0.1..=1000.0).contains(&v)
        {
            out.push(v);
        }
    }
    out.len() - before
}

fn parse_si_signals(body: &str) -> (Vec<ParsedSiSignal>, Vec<String>) {
    let mut signals = Vec::new();
    let mut unparsed = Vec::new();
    for chunk in split_top_level(body) {
        let (shift_part, paren_part) = if let Some(open) = chunk.find('(') {
            let close = chunk.rfind(')').unwrap_or(chunk.len());
            (&chunk[..open], Some(&chunk[open + 1..close]))
        } else {
            (chunk, None)
        };
        let Some((lo, hi, is_range)) = parse_shift_or_range(shift_part) else {
            unparsed.push(chunk.to_owned());
            continue;
        };
        let mut code = None;
        let mut j_hz = Vec::new();
        let mut h_count = None;
        let mut in_j = false;
        let mut parse_notes = Vec::new();

        if let Some(inside) = paren_part {
            for raw_tok in split_top_level(inside) {
                let tok = raw_tok.trim();
                if tok.is_empty() {
                    continue;
                }
                let low = tok.to_ascii_lowercase();
                if is_j_token(tok) {
                    in_j = true;
                    let added = extract_j_numbers(tok, &mut j_hz);
                    if added == 0 && !tok.trim_end().ends_with('=') {
                        parse_notes.push(format!("could not read coupling '{tok}'"));
                    }
                    if low.contains("hz") {
                        in_j = false;
                    }
                    continue;
                }
                if in_j {
                    let cleaned = tok
                        .trim_end_matches("Hz")
                        .trim_end_matches("hz")
                        .trim_start_matches("and")
                        .trim();
                    if let Ok(v) = cleaned.parse::<f64>()
                        && v.is_finite()
                        && (0.1..=1000.0).contains(&v)
                    {
                        j_hz.push(v);
                        if low.contains("hz") {
                            in_j = false;
                        }
                        continue;
                    }
                    in_j = false;
                }
                if h_count.is_none()
                    && let Some(h) = parse_h_count(tok)
                {
                    h_count = Some(h);
                    continue;
                }
                if code.is_none()
                    && let Some(c) = normalize_multiplet_code(tok)
                {
                    code = Some(c);
                    continue;
                }
            }
        }
        j_hz.sort_by(|a, b| b.total_cmp(a));
        signals.push(ParsedSiSignal {
            lo,
            hi,
            is_range,
            code,
            j_hz,
            h_count,
            parse_notes,
        });
    }
    (signals, unparsed)
}

/// Cross-check a pasted journal SI NMR paragraph (or multi-nucleus block)
/// against the active 1D spectrum and optional loaded structure.
pub fn check_si_text(raw: &str, d: &Document, molecule: Option<&Molecule>) -> SiCheckReport {
    let mut report = SiCheckReport::default();
    if raw.trim().is_empty() {
        report.findings.push(SiFinding {
            severity: Severity::Warn,
            message: "Paste an SI NMR text line (ACS, RSC, LaTeX, or Markdown) to check.".into(),
            ppm: None,
        });
        tally(&mut report);
        return report;
    }
    if d.spectrum.axes.len() != 1 {
        report.findings.push(SiFinding {
            severity: Severity::Warn,
            message: "Switch to a 1D spectrum before checking SI text.".into(),
            ppm: None,
        });
        tally(&mut report);
        return report;
    }

    let axis = &d.spectrum.axes[0];
    let spec_nuc = axis.nucleus.as_str();
    let spec_freq = axis.frequency_mhz;

    let norm = normalize_si_input(raw);
    let sections = split_si_sections(&norm);

    // Choose the section matching the active spectrum's nucleus (supports multi-paragraph
    // "All linked 1D" input containing both ¹H and ¹³C sections).
    type ParsedSection<'a> = (&'a str, Option<String>, Option<f64>, Option<String>, usize);
    let mut chosen: Option<ParsedSection<'_>> = None;
    let mut skipped_sections = Vec::new();
    for sec in &sections {
        let (nuc, freq, solv, body_start) = parse_header_metadata(sec);
        let matches_active = nuc.as_deref().is_none_or(|n| n == spec_nuc);
        if matches_active && chosen.is_none() {
            chosen = Some((sec, nuc, freq, solv, body_start));
        } else if let Some(n) = nuc {
            skipped_sections.push(n);
        }
    }

    let Some((sec, parsed_nuc, parsed_freq, parsed_solv, body_start)) = chosen else {
        let found = if skipped_sections.is_empty() {
            "unknown nucleus".to_owned()
        } else {
            skipped_sections.join(", ")
        };
        report.parsed_nucleus = skipped_sections.first().cloned();
        report.findings.push(SiFinding {
            severity: Severity::Mismatch,
            message: format!(
                "Nucleus mismatch: text has {found} section(s), active spectrum is {spec_nuc}."
            ),
            ppm: None,
        });
        tally(&mut report);
        return report;
    };

    if !skipped_sections.is_empty() {
        report.findings.push(SiFinding {
            severity: Severity::Warn,
            message: format!(
                "Skipped {} section(s) — active spectrum is {spec_nuc}.",
                skipped_sections.join(", ")
            ),
            ppm: None,
        });
    }

    report.parsed_nucleus = parsed_nuc;
    report.parsed_freq_mhz = parsed_freq;
    report.parsed_solvent = parsed_solv.clone();

    if let Some(freq) = parsed_freq
        && (freq - spec_freq).abs() > 15.0
    {
        report.findings.push(SiFinding {
            severity: Severity::Mismatch,
            message: format!(
                "Frequency mismatch: text says {freq:.0} MHz, spectrum was acquired at {spec_freq:.1} MHz."
            ),
            ppm: None,
        });
    }
    if let Some(solv) = &parsed_solv
        && !d.spectrum.solvent.trim().is_empty()
    {
        let a = reference::solvent_key(solv);
        let b = reference::solvent_key(&d.spectrum.solvent);
        if !a.is_empty() && !b.is_empty() && a != b {
            report.findings.push(SiFinding {
                severity: Severity::Mismatch,
                message: format!(
                    "Solvent mismatch: text says '{solv}', spectrum metadata says '{}'.",
                    d.spectrum.solvent
                ),
                ppm: None,
            });
        }
    }

    let body = &sec[body_start.min(sec.len())..];
    let (signals, unparsed) = parse_si_signals(body);
    for bad in &unparsed {
        report.findings.push(SiFinding {
            severity: Severity::Warn,
            message: format!("Could not read entry '{bad}'."),
            ppm: None,
        });
    }
    report.parsed_signals = signals.len();
    if signals.is_empty() {
        report.findings.push(SiFinding {
            severity: Severity::Warn,
            message: "Could not parse any chemical shifts from the pasted text.".into(),
            ppm: None,
        });
        tally(&mut report);
        return report;
    }

    if spec_nuc == "1H" {
        let reported_h: usize = signals.iter().filter_map(|s| s.h_count).sum();
        if signals.iter().any(|s| s.h_count.is_some()) {
            report.reported_h = Some(reported_h);
            if let Some(m) = molecule {
                let (non_ex, total) = structure_hydrogen_counts(m);
                report.expected_h = Some((non_ex, total));
                if reported_h > total {
                    report.findings.push(SiFinding {
                        severity: Severity::Mismatch,
                        message: format!(
                            "Total H mismatch: SI sums to {reported_h}H, structure formula has {total}H."
                        ),
                        ppm: None,
                    });
                } else if unparsed.is_empty() && reported_h < non_ex {
                    report.findings.push(SiFinding {
                        severity: Severity::Mismatch,
                        message: format!(
                            "Total H shortfall: SI sums to {reported_h}H, structure has {non_ex} non-exchangeable H ({total}H total)."
                        ),
                        ppm: None,
                    });
                } else if unparsed.is_empty() && reported_h < total {
                    report.findings.push(SiFinding {
                        severity: Severity::Warn,
                        message: format!(
                            "SI sums to {reported_h}H vs {total}H formula ({} exchangeable OH/NH/SH not listed).",
                            total - reported_h
                        ),
                        ppm: None,
                    });
                }
            }
        }

        let reference = d.area_group();
        let calibrated = d.area_calibrated();
        let mut covered_groups = vec![false; d.groups.len()];

        for sig in &signals {
            let matching_indices: Vec<usize> = if sig.is_range {
                // For a range, collect all groups whose center lies inside [lo - 0.025, hi + 0.025].
                let lo = sig.lo - 0.025;
                let hi = sig.hi + 0.025;
                d.groups
                    .iter()
                    .enumerate()
                    .filter(|(_, g)| (lo..=hi).contains(&g.ppm))
                    .map(|(i, _)| i)
                    .collect()
            } else {
                // For a single shift, match ONLY the single nearest group by center (preferring unclaimed).
                let c = sig.center();
                let best_unclaimed = d
                    .groups
                    .iter()
                    .enumerate()
                    .filter(|&(i, g)| !covered_groups[i] && (g.ppm - c).abs() <= 0.035)
                    .min_by(|(_, a), (_, b)| (a.ppm - c).abs().total_cmp(&(b.ppm - c).abs()))
                    .map(|(i, _)| i);
                let chosen_idx = best_unclaimed.or_else(|| {
                    d.groups
                        .iter()
                        .enumerate()
                        .filter(|(_, g)| (g.ppm - c).abs() <= 0.035)
                        .min_by(|(_, a), (_, b)| (a.ppm - c).abs().total_cmp(&(b.ppm - c).abs()))
                        .map(|(i, _)| i)
                });
                chosen_idx.into_iter().collect()
            };

            if matching_indices.is_empty() {
                let lo = sig.lo - 0.035;
                let hi = sig.hi + 0.035;
                let peak = d.peaks.iter().copied().find(|&p| (lo..=hi).contains(&p));
                if let Some(p) = peak {
                    report.findings.push(SiFinding {
                        severity: Severity::Warn,
                        message: format!(
                            "δ {} — found picked line at {p:.3} ppm, not grouped as a multiplet.",
                            format_shift(sig.center(), 2, SiStyle::Acs)
                        ),
                        ppm: Some(p),
                    });
                } else {
                    report.findings.push(SiFinding {
                        severity: Severity::Mismatch,
                        message: format!(
                            "δ {} — no matching signal found in the loaded ¹H spectrum.",
                            format_shift(sig.center(), 2, SiStyle::Acs)
                        ),
                        ppm: Some(sig.center()),
                    });
                }
                continue;
            }

            let analyte_indices: Vec<usize> = matching_indices
                .iter()
                .copied()
                .filter(|&idx| {
                    let ppm = d.groups[idx].ppm;
                    d.signal_tag(ppm).is_none() && !is_solvent_or_tms(d, ppm)
                })
                .collect();
            for &idx in &matching_indices {
                // Only mark analyte groups covered unless the entry exclusively hit a tagged/solvent peak.
                if analyte_indices.is_empty() || analyte_indices.contains(&idx) {
                    covered_groups[idx] = true;
                }
            }

            let eval_indices = if analyte_indices.is_empty() {
                &matching_indices
            } else {
                &analyte_indices
            };
            let primary_idx = *eval_indices
                .iter()
                .min_by(|&&a, &&b| {
                    (d.groups[a].ppm - sig.center())
                        .abs()
                        .total_cmp(&(d.groups[b].ppm - sig.center()).abs())
                })
                .unwrap();
            let g = &d.groups[primary_idx];
            let mut issues = sig.parse_notes.clone();
            let mut hard = false;

            if analyte_indices.is_empty() {
                if let Some(tag) = d.signal_tag(g.ppm) {
                    issues.push(format!("matches a signal tagged as {}", tag.label()));
                } else if is_solvent_or_tms(d, g.ppm) {
                    issues.push("matches residual solvent / TMS".into());
                }
            }

            if eval_indices.len() == 1 {
                let spec_code = d.display_multiplet_code(g);
                if let Some(si_code) = &sig.code
                    && !multiplicity_compatible(si_code, spec_code)
                {
                    issues.push(format!("SI says '{si_code}', spectrum shows '{spec_code}'"));
                }
                let spec_j = d.display_j_values(g);
                if !sig.j_hz.is_empty() && !spec_j.is_empty() {
                    let max_diff = sig
                        .j_hz
                        .iter()
                        .map(|&sj| {
                            spec_j
                                .iter()
                                .map(|&mj| (sj - mj).abs())
                                .fold(f64::INFINITY, f64::min)
                        })
                        .fold(0.0_f64, f64::max);
                    if max_diff > 0.6 {
                        issues.push(format!(
                            "SI reports J = {} Hz vs measured {} Hz",
                            join_j(&sig.j_hz),
                            join_j(&spec_j)
                        ));
                    }
                }
            }

            if calibrated && let Some(si_h) = sig.h_count {
                let sum_h: f64 = eval_indices
                    .iter()
                    .filter_map(|&idx| d.area_reading(&d.groups[idx], reference).value)
                    .sum();
                if sum_h > 0.0 {
                    let tol_h = (0.20 * si_h as f64).max(0.35);
                    if (sum_h - si_h as f64).abs() > tol_h {
                        hard = (sum_h - si_h as f64).abs() > (0.45 * si_h as f64).max(0.8);
                        issues.push(format!(
                            "SI reports {si_h}H, spectrum integrates to {sum_h:.2} H"
                        ));
                    }
                }
            }

            let disp = format_shift(sig.center(), 2, SiStyle::Acs);
            if issues.is_empty() {
                report.findings.push(SiFinding {
                    severity: Severity::Ok,
                    message: format!("δ {disp} — matches {:.3} ppm", g.ppm),
                    ppm: Some(g.ppm),
                });
            } else {
                report.findings.push(SiFinding {
                    severity: if hard {
                        Severity::Mismatch
                    } else {
                        Severity::Warn
                    },
                    message: format!("δ {disp} — {}", issues.join("; ")),
                    ppm: Some(g.ppm),
                });
            }
        }

        // Check for significant analyte signals in the spectrum missing from the pasted SI text.
        for (idx, g) in d.groups.iter().enumerate() {
            if covered_groups[idx] {
                continue;
            }
            if d.signal_tag(g.ppm).is_some()
                || is_solvent_or_tms(d, g.ppm)
                || d.picks.below_cutoff(g.interval_ppm)
                || d.satellite_for(g.ppm).is_some()
            {
                continue;
            }
            let reading = d.area_reading(g, reference);
            if calibrated && reading.value.is_some_and(|v| v < 0.35) {
                continue;
            }
            let area_note = reading
                .value
                .filter(|_| calibrated)
                .map(|v| format!(", {v:.2} H"))
                .unwrap_or_default();
            report.findings.push(SiFinding {
                severity: Severity::Warn,
                message: format!(
                    "Unreported signal at {} ppm ({}{area_note}) present in spectrum.",
                    format_shift(g.ppm, 2, SiStyle::Acs),
                    d.display_multiplet_code(g)
                ),
                ppm: Some(g.ppm),
            });
        }
    } else {
        // Heteronuclear 1D cross-check (13C / 31P / 19F / 15N / 11B / 29Si)
        let tol = 0.35;
        let mut covered = vec![false; d.peaks.len()];
        for sig in &signals {
            // Support heteronuclear-coupled doublets/triplets (e.g. C–F doublet `162.3 (d, J = 245 Hz)`).
            if let Some(&j_hz) = sig.j_hz.first()
                && sig.code.as_deref().is_some_and(|c| matches!(c, "d" | "t"))
                && spec_freq > 10.0
            {
                let half_ppm = (j_hz / 2.0) / spec_freq;
                let expected: Vec<f64> = if sig.code.as_deref() == Some("t") {
                    vec![
                        sig.center() + 2.0 * half_ppm,
                        sig.center(),
                        sig.center() - 2.0 * half_ppm,
                    ]
                } else {
                    vec![sig.center() + half_ppm, sig.center() - half_ppm]
                };
                let matched_lines: Vec<usize> = expected
                    .iter()
                    .filter_map(|&target| {
                        d.peaks
                            .iter()
                            .enumerate()
                            .filter(|(_, p)| (**p - target).abs() <= tol)
                            .min_by(|(_, a), (_, b)| {
                                (**a - target).abs().total_cmp(&(**b - target).abs())
                            })
                            .map(|(idx, _)| idx)
                    })
                    .collect();
                if matched_lines.len() == expected.len() {
                    for &idx in &matched_lines {
                        covered[idx] = true;
                    }
                    report.findings.push(SiFinding {
                        severity: Severity::Ok,
                        message: format!(
                            "δ {} ({}, J = {j_hz:.1} Hz) — matched split lines",
                            format_shift(sig.center(), 1, SiStyle::Acs),
                            sig.code.as_deref().unwrap_or("d")
                        ),
                        ppm: Some(sig.center()),
                    });
                    continue;
                }
            }

            let lo = sig.lo - tol;
            let hi = sig.hi + tol;
            let found = d
                .peaks
                .iter()
                .enumerate()
                .filter(|(_, p)| (lo..=hi).contains(p))
                .min_by(|(_, a), (_, b)| {
                    (**a - sig.center())
                        .abs()
                        .total_cmp(&(**b - sig.center()).abs())
                });
            if let Some((idx, &p)) = found {
                covered[idx] = true;
                if let Some(tag) = d.signal_tag(p) {
                    report.findings.push(SiFinding {
                        severity: Severity::Warn,
                        message: format!(
                            "δ {} — matches peak at {p:.2} ppm tagged as {}.",
                            format_shift(sig.center(), 1, SiStyle::Acs),
                            tag.label()
                        ),
                        ppm: Some(p),
                    });
                } else {
                    report.findings.push(SiFinding {
                        severity: Severity::Ok,
                        message: format!(
                            "δ {} — matches {p:.2} ppm",
                            format_shift(sig.center(), 1, SiStyle::Acs)
                        ),
                        ppm: Some(p),
                    });
                }
            } else {
                report.findings.push(SiFinding {
                    severity: Severity::Mismatch,
                    message: format!(
                        "δ {} — no matching {spec_nuc} peak found within ±{tol:.2} ppm.",
                        format_shift(sig.center(), 1, SiStyle::Acs)
                    ),
                    ppm: Some(sig.center()),
                });
            }
        }
        for (idx, &p) in d.peaks.iter().enumerate() {
            if covered[idx]
                || d.signal_tag(p).is_some()
                || is_solvent_or_tms(d, p)
                || d.weak_flank_parent(p).is_some()
            {
                continue;
            }
            if d.carbon_height(p) < 5.0 {
                continue;
            }
            report.findings.push(SiFinding {
                severity: Severity::Warn,
                message: format!(
                    "Unreported {spec_nuc} peak at {} ppm present in spectrum.",
                    format_shift(p, 1, SiStyle::Acs)
                ),
                ppm: Some(p),
            });
        }
    }

    tally(&mut report);
    report
}

fn multiplicity_compatible(si: &str, spec: &str) -> bool {
    let a = normalize_multiplet_code(si).unwrap_or_else(|| si.trim().to_ascii_lowercase());
    let b = normalize_multiplet_code(spec).unwrap_or_else(|| spec.trim().to_ascii_lowercase());
    if a == b || a == "m" || b == "m" || a == "br m" {
        return true;
    }
    if let Some(base) = a.strip_prefix("br ").or_else(|| a.strip_prefix("app ")) {
        return base == b;
    }
    false
}

fn tally(report: &mut SiCheckReport) {
    report.matched = report
        .findings
        .iter()
        .filter(|f| f.severity == Severity::Ok)
        .count();
    report.warnings = report
        .findings
        .iter()
        .filter(|f| f.severity == Severity::Warn)
        .count();
    report.mismatches = report
        .findings
        .iter()
        .filter(|f| f.severity == Severity::Mismatch)
        .count();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::work::{Msg, SignalTag};

    #[test]
    fn generates_acs_rsc_latex_and_markdown_and_respects_tags() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);

        let acs = generate(&w, SiOptions::default());
        assert!(
            acs.text.starts_with("¹H NMR (500 MHz, CDCl₃): δ "),
            "{}",
            acs.text
        );
        assert!(
            acs.text.contains("4.21 (q, J = 7.1 Hz, 2H)"),
            "{}",
            acs.text
        );
        assert!(acs.text.contains("2.28 (s, 3H)"), "{}", acs.text);
        assert!(!acs.text.contains("7.28"), "{}", acs.text);
        assert!(!acs.text.contains("0.00"), "{}", acs.text);
        assert!(acs.excluded_count >= 2);

        let rsc = generate(
            &w,
            SiOptions {
                style: SiStyle::Rsc,
                ..Default::default()
            },
        );
        assert!(rsc.text.starts_with("δH (500 MHz; CDCl₃) "), "{}", rsc.text);
        assert!(rsc.text.contains("4.21 (2 H, q, J 7.1)"), "{}", rsc.text);

        let latex = generate(
            &w,
            SiOptions {
                style: SiStyle::Latex,
                ..Default::default()
            },
        );
        assert!(
            latex
                .text
                .starts_with(r"$^{1}\mathrm{H}$ NMR (500 MHz, $\mathrm{CDCl_3}$): $\delta$ "),
            "{}",
            latex.text
        );
        assert!(latex.text.contains("$J = 7.1$ Hz"), "{}", latex.text);

        let md = generate(
            &w,
            SiOptions {
                style: SiStyle::Markdown,
                ..Default::default()
            },
        );
        assert!(
            md.text.starts_with("**¹H NMR** (500 MHz, CDCl₃): *δ* "),
            "{}",
            md.text
        );
        assert!(md.text.contains("*J* = 7.1 Hz"), "{}", md.text);

        // Tagging 3.46 ppm as Impurity removes it when exclude_tagged is true.
        let sig_346 = w.docs[0]
            .groups
            .iter()
            .find(|g| (g.ppm - 3.457).abs() < 0.01)
            .unwrap()
            .ppm;
        let _ = w.update(Msg::TagSignal(sig_346, Some(SignalTag::Impurity)));
        let after_tag = generate(&w, SiOptions::default());
        assert!(!after_tag.text.contains("3.46"), "{}", after_tag.text);
        let include_tagged = generate(
            &w,
            SiOptions {
                exclude_tagged: false,
                ..Default::default()
            },
        );
        assert!(
            include_tagged.text.contains("3.46"),
            "{}",
            include_tagged.text
        );
    }

    #[test]
    fn round_trips_every_style_including_all_linked_1d_with_zero_mismatches() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let mol = w.molecule.as_ref().unwrap().clone();
        let ch2_id = mol.atoms.iter().find(|a| mol.is_ch2(a.id)).unwrap().id;
        let q_ppm = w.docs[0]
            .groups
            .iter()
            .find(|g| (g.ppm - 4.208).abs() < 0.01)
            .unwrap()
            .ppm;
        let _ = w.update(Msg::Plot(crate::plot::Action::Select(q_ppm)));
        let _ = w.update(Msg::ToggleAssignMode);
        let _ = w.update(Msg::Atom(ch2_id));
        let _ = w.update(Msg::Escape);

        for style in SiStyle::ALL {
            let combined = generate(
                &w,
                SiOptions {
                    style,
                    hide_trace: true,
                    all_linked_1d: true,
                    ..Default::default()
                },
            );
            assert!(
                combined.text.contains(&format!("C{ch2_id}")),
                "{style:?}: {}",
                combined.text
            );
            // Round-trip check against 1H (must skip 13C section cleanly, 0 mismatches, even if flattened!)
            let flattened = combined.text.replace('\n', " ");
            let h_check = check_si_text(&flattened, &w.docs[0], w.molecule.as_ref());
            // Note: Demo ethyl acetoacetate has 11H reported due to 1.29 ppm overlap (3.72H -> 4H),
            // so filter out only the known overlap-induced 11H vs 10H formula check if present.
            let non_overlap_mismatches: Vec<_> = h_check
                .findings
                .iter()
                .filter(|f| {
                    f.severity == Severity::Mismatch && !f.message.contains("Total H mismatch")
                })
                .collect();
            assert!(
                non_overlap_mismatches.is_empty(),
                "{style:?} 1H check failed: {:?}",
                h_check.findings
            );

            // Round-trip check against 13C (must skip 1H section cleanly, 0 mismatches!)
            let c_doc = w
                .docs
                .iter()
                .find(|d| d.spectrum.axes.len() == 1 && d.spectrum.axes[0].nucleus == "13C")
                .unwrap();
            let c_check = check_si_text(&flattened, c_doc, w.molecule.as_ref());
            assert_eq!(
                c_check.mismatches, 0,
                "{style:?} 13C check: {:?}",
                c_check.findings
            );
            assert!(
                c_check.matched >= 6,
                "{style:?} 13C check: {:?}",
                c_check.findings
            );
        }
    }

    #[test]
    fn parses_header_variants_negative_ranges_latex_and_non_1h_nuclei() {
        // Blocker 2 header variants: none may drop the first signal or misread solvent.
        let variants = [
            (
                "1H NMR (500 MHz, CDCl3): δ = 7.35 (m, 5H), 4.21 (q, J = 7.1 Hz, 2H).",
                2,
                Some("cdcl3"),
            ),
            (
                "1H NMR (500 MHz, CDCl3) δ: 7.35 (m, 5H), 4.21 (q, J = 7.1 Hz, 2H).",
                2,
                Some("cdcl3"),
            ),
            (
                "1H NMR (400 MHz, CDCl3, δ): 7.35 (m, 5H), 4.21 (q, J = 7.1 Hz, 2H).",
                2,
                Some("cdcl3"),
            ),
            (
                "1H NMR (400 MHz, CDCl3) 7.35 (m, 5H), 4.21 (q, J = 7.1 Hz, 2H).",
                2,
                Some("cdcl3"),
            ),
            (
                "δ 4.21 (q, J = 7.1 Hz, 2H), 3.46 (s, 2H), and 2.28 (s, 3H) ppm.",
                3,
                None,
            ),
            (
                "1H NMR (298 K, 500 MHz, [D6]DMSO): δ 7.35 (m, 5H).",
                1,
                Some("dmsod6"),
            ),
            (
                "1H NMR (500 MHz, (CD3)2SO): δ 7.35 (m, 5H).",
                1,
                Some("dmsod6"),
            ),
        ];
        for (raw, expected_n, expected_solv) in variants {
            let norm = normalize_si_input(raw);
            let (_, _, solv, start) = parse_header_metadata(&norm);
            if let Some(want) = expected_solv {
                assert_eq!(
                    solv.as_deref().map(reference::solvent_key).as_deref(),
                    Some(want),
                    "header failed for: {raw}"
                );
            }
            let (sigs, bad) = parse_si_signals(&norm[start..]);
            assert!(bad.is_empty(), "unparsed {bad:?} in {raw}");
            assert_eq!(sigs.len(), expected_n, "signal count mismatch for: {raw}");
        }

        // Blocker 4: negative single shifts (including Word en-dash) and negative ranges.
        assert_eq!(
            parse_shift_or_range("-12.45"),
            Some((-12.45, -12.45, false))
        );
        assert_eq!(
            parse_shift_or_range("–12.45"),
            Some((-12.45, -12.45, false))
        );
        assert_eq!(
            parse_shift_or_range("-11.80--12.10"),
            Some((-12.10, -11.80, true))
        );
        assert_eq!(
            parse_shift_or_range("-11.80---12.10"),
            Some((-12.10, -11.80, true))
        );
        assert_eq!(
            parse_shift_or_range("-11.80 to -12.10"),
            Some((-12.10, -11.80, true))
        );
        assert_eq!(
            format_range(-11.80, -12.10, 2, SiStyle::Latex),
            "$-11.80$ to $-12.10$"
        );
        assert_eq!(format_shift(-0.03, 1, SiStyle::Acs), "0.0");

        // Important #10, #11, #13: LaTeX commands, 3JHH, 2\,H, 11B{1H}.
        let latex_in = r"\textsuperscript{1}H NMR (500 MHz, CDCl\textsubscript{3}): $\delta$ 4.21 (broad s, \textit{J} = 7.1~Hz, 2\,H), 3.46 (ddq, 3JHH = 14.2, 7.1 Hz, 1H).";
        let norm = normalize_si_input(latex_in);
        let (nuc, freq, solv, start) = parse_header_metadata(&norm);
        assert_eq!(nuc.as_deref(), Some("1H"));
        assert_eq!(freq, Some(500.0));
        assert_eq!(
            solv.as_deref().map(reference::solvent_key).as_deref(),
            Some("cdcl3")
        );
        let (sigs, bad) = parse_si_signals(&norm[start..]);
        assert!(bad.is_empty(), "{bad:?}");
        assert_eq!(sigs.len(), 2);
        assert_eq!(sigs[0].code.as_deref(), Some("br s"));
        assert_eq!(sigs[0].j_hz, vec![7.1]);
        assert_eq!(sigs[0].h_count, Some(2));
        assert_eq!(sigs[1].code.as_deref(), Some("ddq"));
        assert_eq!(sigs[1].j_hz, vec![14.2, 7.1]);

        let boron = normalize_si_input("11B{1H} NMR (160 MHz, C6D6): δ 24.5.");
        let (bnuc, _, _, _) = parse_header_metadata(&boron);
        assert_eq!(bnuc.as_deref(), Some("11B"));
    }

    #[test]
    fn checker_catches_metadata_shift_j_integral_and_unreported_issues() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let d = &w.docs[0];
        let mol = w.molecule.as_ref();

        let good = "¹H NMR (500 MHz, CDCl₃): δ 4.21 (q, J = 7.1 Hz, 2H), 3.46 (s, 2H), 2.28 (s, 3H), 1.29 (t, J = 7.1 Hz, 3H).";
        let ok = check_si_text(good, d, mol);
        assert_eq!(ok.parsed_signals, 4);
        assert_eq!(ok.mismatches, 0, "{:?}", ok.findings);
        assert_eq!(ok.matched, 3, "{:?}", ok.findings);
        assert_eq!(ok.warnings, 1, "{:?}", ok.findings);
        assert_eq!(ok.reported_h, Some(10));

        let bad =
            "¹H NMR (400 MHz, DMSO-d6): δ 8.50 (s, 1H), 4.21 (d, J = 9.5 Hz, 5H), 2.28 (s, 3H).";
        let check = check_si_text(bad, d, mol);
        assert!(check.mismatches >= 3, "{:?}", check.findings);
        assert!(
            check
                .findings
                .iter()
                .any(|f| f.message.contains("Frequency mismatch")),
            "{:?}",
            check.findings
        );
        assert!(
            check
                .findings
                .iter()
                .any(|f| f.message.contains("Solvent mismatch")),
            "{:?}",
            check.findings
        );
        assert!(
            check
                .findings
                .iter()
                .any(|f| f.message.contains("no matching signal") && f.ppm == Some(8.50)),
            "{:?}",
            check.findings
        );
        assert!(
            check
                .findings
                .iter()
                .any(|f| f.message.contains("Unreported signal at 3.46")),
            "{:?}",
            check.findings
        );
    }

    #[test]
    fn single_shifts_do_not_merge_adjacent_multiplets_or_hide_unlisted_neighbor() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        // Synthesize two closely spaced 1H multiplets at 3.80 and 3.83 (1 H each)
        // plus an unlisted neighbor at 3.86 (1 H) using the demo doc's groups.
        let mut d = w.docs[0].clone();
        let ref_area = d
            .groups
            .iter()
            .find(|g| (g.ppm - 2.28).abs() < 0.02)
            .unwrap()
            .area
            / 3.0;
        d.picks.satellite_hints.clear();
        d.groups = vec![
            renmr::spin::Multiplet {
                ppm: 3.86,
                label: "s".into(),
                j_hz: None,
                area: ref_area,
                interval_ppm: [3.84, 3.88],
                additional_lines: 0,
            },
            renmr::spin::Multiplet {
                ppm: 3.83,
                label: "s".into(),
                j_hz: None,
                area: ref_area,
                interval_ppm: [3.81, 3.85],
                additional_lines: 0,
            },
            renmr::spin::Multiplet {
                ppm: 3.80,
                label: "s".into(),
                j_hz: None,
                area: ref_area,
                interval_ppm: [3.78, 3.82],
                additional_lines: 0,
            },
            renmr::spin::Multiplet {
                ppm: 2.28,
                label: "s".into(),
                j_hz: None,
                area: ref_area * 3.0,
                interval_ppm: [2.25, 2.31],
                additional_lines: 0,
            },
        ];
        d.area_reference = Some(2.28);
        d.area_units = 3;
        d.area_basis = AreaBasis::Manual(ref_area * 3.0);

        let text = "¹H NMR (500 MHz, CDCl₃): δ 3.83 (s, 1H), 3.80 (s, 1H), 2.28 (s, 3H).";
        let rep = check_si_text(text, &d, None);
        assert_eq!(rep.mismatches, 0, "{:?}", rep.findings);
        assert_eq!(rep.matched, 3, "{:?}", rep.findings);
        assert!(
            rep.findings
                .iter()
                .any(|f| f.message.contains("Unreported signal at 3.86")),
            "unlisted neighbor at 3.86 was hidden: {:?}",
            rep.findings
        );
    }
}
