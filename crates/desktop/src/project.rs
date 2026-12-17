//! Save and reopen multi-experiment `.renmr` study archives.
use crate::{
    export, plot,
    work::{
        AreaBasis, Document, ManualAssignment, MultipletOverride, QnmrSetup, ReferenceMarker,
        SavedMeasurements, SignalTag, StackSettings, TraceSource, VolumeBox2D, Workspace,
    },
};
use renmr::{
    Dataset, Result,
    process::{Options, Peak},
    project::{FORMAT, VERSION, read_datasets, read_manifest, write_archive},
};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, sync::Arc};

const MAX_HISTORY_ENTRIES: usize = 4096;

#[derive(Clone, Debug)]
pub struct RestoredStudy {
    pub docs: Vec<Document>,
    pub active: usize,
    pub overlays: Vec<usize>,
    pub stack: StackSettings,
    pub source: String,
    pub formula: String,
    pub notes: Vec<String>,
}

/// Lightweight snapshot created synchronously in `update()` so DEFLATE
/// compression runs off the UI event handler.
pub(crate) struct PendingSave {
    filename: String,
    manifest: Manifest,
    datasets: Vec<Arc<Dataset>>,
    pub has_unsaved_fits: bool,
}

impl PendingSave {
    pub(crate) fn encode(self) -> Result<(String, Vec<u8>)> {
        let manifest_bytes = serde_json::to_vec_pretty(&self.manifest)
            .map_err(|e| format!("Could not encode study manifest: {e}"))?;
        let refs: Vec<&Dataset> = self.datasets.iter().map(Arc::as_ref).collect();
        let archive = write_archive(&manifest_bytes, &refs)?;
        Ok((self.filename, archive))
    }
}

#[derive(Serialize, Deserialize)]
#[serde(tag = "kind", content = "anchor", rename_all = "snake_case")]
enum SavedAreaBasis {
    Ratio,
    Manual(f64),
    Example(f64),
    Model(f64),
}

impl From<AreaBasis> for SavedAreaBasis {
    fn from(basis: AreaBasis) -> Self {
        match basis {
            AreaBasis::Ratio => Self::Ratio,
            AreaBasis::Manual(a) => Self::Manual(a),
            AreaBasis::Example(a) => Self::Example(a),
            AreaBasis::Model(a) => Self::Model(a),
        }
    }
}

impl From<SavedAreaBasis> for AreaBasis {
    fn from(basis: SavedAreaBasis) -> Self {
        match basis {
            SavedAreaBasis::Ratio => Self::Ratio,
            SavedAreaBasis::Manual(a) => Self::Manual(a),
            SavedAreaBasis::Example(a) => Self::Example(a),
            SavedAreaBasis::Model(a) => Self::Model(a),
        }
    }
}

#[derive(Serialize, Deserialize)]
struct SavedView {
    x: [f64; 2],
    y: [f64; 2],
    gain: f32,
}

#[derive(Serialize, Deserialize)]
struct SavedDoc {
    name: String,
    include: bool,
    #[serde(default)]
    linked: bool,
    settings: Options,
    #[serde(default)]
    history: Vec<Options>,
    #[serde(default)]
    marker: Option<ReferenceMarker>,
    #[serde(default)]
    coupled_excluded: Vec<String>,
    pick_percent: u8,
    #[serde(default)]
    pick_edits: BTreeMap<usize, Option<Peak>>,
    area_units: usize,
    area_basis: SavedAreaBasis,
    area_reference: Option<f64>,
    custom_ranges: bool,
    adjusted_signals: bool,
    #[serde(default)]
    adjusted_groups: Vec<(f64, f64, f64, f64)>,
    #[serde(default)]
    custom_groups: Vec<renmr::spin::Multiplet>,
    #[serde(default)]
    signal_tags: Vec<(f64, SignalTag)>,
    #[serde(default)]
    multiplet_overrides: Vec<MultipletOverride>,
    #[serde(default)]
    manual_assignments: Vec<ManualAssignment>,
    #[serde(default)]
    f2_trace: TraceSource,
    #[serde(default)]
    f1_trace: TraceSource,
    #[serde(default)]
    volumes_2d: Vec<VolumeBox2D>,
    #[serde(default)]
    volume_reference: Option<usize>,
    #[serde(default = "default_volume_units")]
    volume_units: usize,
    #[serde(default)]
    carbon_types: Vec<(f64, renmr::process::CarbonType)>,
    #[serde(default)]
    invert_edit_sign: bool,
    #[serde(default)]
    edit_role: renmr::process::CarbonEditRole,
    #[serde(default)]
    qnmr: Option<QnmrSetup>,
    integral_units: Option<usize>,
    integral_basis: SavedAreaBasis,
    region_reference: Option<usize>,
    regions: Vec<(f64, f64, f64)>,
    view: SavedView,
    difference: Option<String>,
}

fn default_volume_units() -> usize {
    1
}

#[derive(Deserialize)]
struct ManifestHeader {
    format: String,
    version: u32,
}

#[derive(Serialize, Deserialize)]
struct Manifest {
    format: String,
    version: u32,
    active: usize,
    #[serde(default)]
    overlay: Option<usize>,
    #[serde(default)]
    overlays: Vec<usize>,
    #[serde(default)]
    stack: StackSettings,
    source: String,
    #[serde(default)]
    formula: String,
    docs: Vec<SavedDoc>,
}

fn canonical_passive_nucleus(label: &str) -> Result<&'static str> {
    match label {
        "1H" => Ok("1H"),
        "13C" => Ok("13C"),
        "15N" => Ok("15N"),
        "19F" => Ok("19F"),
        "31P" => Ok("31P"),
        "11B" => Ok("11B"),
        "29Si" => Ok("29Si"),
        other => Err(format!("Unsupported excluded coupling nucleus '{other}'.")),
    }
}

fn validate_options(opts: &Options, label: usize) -> Result<()> {
    if !matches!(opts.zero_fill, 1 | 2 | 4 | 8) {
        return Err(format!(
            "Unsupported zero-fill factor {} in experiment {label}.",
            opts.zero_fill
        ));
    }
    if !(4..=2048).contains(&opts.baseline_anchors) {
        return Err(format!(
            "Invalid baseline anchor count in experiment {label}."
        ));
    }
    if opts.lb_hz.is_some_and(|v| !v.is_finite() || v < 0.0) {
        return Err(format!("Invalid line broadening in experiment {label}."));
    }
    if ![
        opts.phase0,
        opts.phase1,
        opts.indirect_phase0,
        opts.indirect_phase1,
        opts.shift_ppm,
        opts.indirect_shift_ppm,
    ]
    .into_iter()
    .all(f64::is_finite)
    {
        return Err(format!(
            "Non-finite processing parameter in experiment {label}."
        ));
    }
    Ok(())
}

fn validate_marker(marker: &ReferenceMarker, label: usize) -> Result<()> {
    if !marker.observed.is_finite() || !marker.target.is_finite() {
        return Err(format!(
            "Invalid reference marker coordinates in experiment {label}."
        ));
    }
    Ok(())
}

fn validate_basis(basis: &SavedAreaBasis, label: usize) -> Result<()> {
    let ok = match *basis {
        SavedAreaBasis::Ratio => true,
        SavedAreaBasis::Manual(a) | SavedAreaBasis::Example(a) | SavedAreaBasis::Model(a) => {
            a.is_finite()
        }
    };
    if !ok {
        return Err(format!("Invalid integral basis in experiment {label}."));
    }
    Ok(())
}

pub(crate) fn prepare_save(w: &Workspace) -> Result<PendingSave> {
    if w.docs.is_empty() {
        return Err("Open at least one spectrum before saving a study.".into());
    }
    let has_unsaved_fits = w.results.is_some()
        || !w.simulation.edits.is_empty()
        || w.simulation.model.is_some()
        || w.docs.iter().any(|d| {
            d.analysis.is_some()
                || d.mixture.is_some()
                || d.provisional.is_some()
                || d.coupled.result.is_some()
                || !d.parked.edits.is_empty()
                || d.parked.model.is_some()
        });
    let docs: Vec<SavedDoc> = w
        .docs
        .iter()
        .map(|d| SavedDoc {
            name: d.name.clone(),
            include: d.include,
            linked: d.linked || w.demo,
            settings: d.settings.clone(),
            history: d.history.clone(),
            marker: d.marker.clone(),
            coupled_excluded: d.coupled.excluded.iter().map(|&n| n.to_owned()).collect(),
            pick_percent: d.pick_percent,
            pick_edits: d.picks.raw_edits().clone(),
            area_units: d.area_units,
            area_basis: d.area_basis.into(),
            area_reference: d.area_reference,
            custom_ranges: d.custom_ranges,
            adjusted_signals: d.adjusted_signals,
            adjusted_groups: if d.adjusted_signals {
                d.groups
                    .iter()
                    .map(|g| (g.ppm, g.interval_ppm[0], g.interval_ppm[1], g.area))
                    .collect()
            } else {
                Vec::new()
            },
            custom_groups: if d.adjusted_signals {
                d.groups.clone()
            } else {
                Vec::new()
            },
            signal_tags: d.signal_tags.clone(),
            multiplet_overrides: d.multiplet_overrides.clone(),
            manual_assignments: d.manual_assignments.clone(),
            f2_trace: d.f2_trace.clone(),
            f1_trace: d.f1_trace.clone(),
            volumes_2d: d.volumes_2d.clone(),
            volume_reference: d.volume_reference,
            volume_units: d.volume_units,
            carbon_types: d.carbon_types.clone(),
            invert_edit_sign: d.invert_edit_sign,
            edit_role: d.edit_role,
            qnmr: Some(d.qnmr.clone()),
            integral_units: d.integral_units,
            integral_basis: d.integral_basis.into(),
            region_reference: d.region_reference,
            regions: d.regions.clone(),
            view: SavedView {
                x: d.view.x,
                y: d.view.y,
                gain: d.view.gain,
            },
            difference: d.difference.clone(),
        })
        .collect();
    let active = w.active.min(docs.len() - 1);
    let overlays: Vec<usize> = w
        .overlays
        .iter()
        .copied()
        .filter(|&i| i < docs.len() && i != active)
        .collect();
    let manifest = Manifest {
        format: FORMAT.to_owned(),
        version: VERSION,
        active,
        overlay: overlays.first().copied(),
        overlays,
        stack: w.stack.clamped(),
        source: w.source.clone(),
        formula: w.formula.clone(),
        docs,
    };
    let datasets = w.docs.iter().map(|d| d.raw.clone()).collect();
    let filename = export::filename(&w.docs[active], "study.renmr");
    Ok(PendingSave {
        filename,
        manifest,
        datasets,
        has_unsaved_fits,
    })
}

#[cfg(test)]
pub(crate) fn save(w: &Workspace) -> Result<(String, Vec<u8>)> {
    prepare_save(w)?.encode()
}

pub(crate) fn load(bytes: &[u8]) -> Result<RestoredStudy> {
    let manifest_bytes = read_manifest(bytes)?;
    let header: ManifestHeader = serde_json::from_slice(&manifest_bytes)
        .map_err(|e| format!("Invalid study manifest header: {e}"))?;
    if header.format != FORMAT {
        return Err("Not a ReNMR study archive.".into());
    }
    if header.version != VERSION {
        return Err(format!(
            "Unsupported .renmr study version {} (this build reads version {VERSION}).",
            header.version
        ));
    }
    let manifest: Manifest = serde_json::from_slice(&manifest_bytes)
        .map_err(|e| format!("Invalid study manifest: {e}"))?;
    if manifest.docs.is_empty() {
        return Err("Study archive has no experiments.".into());
    }
    for (i, saved) in manifest.docs.iter().enumerate() {
        let label = i + 1;
        validate_options(&saved.settings, label)?;
        if saved.history.len() > MAX_HISTORY_ENTRIES {
            return Err(format!(
                "Processing history in experiment {label} exceeds limit."
            ));
        }
        for prev in &saved.history {
            validate_options(prev, label)?;
        }
        if let Some(m) = &saved.marker {
            validate_marker(m, label)?;
        }
        validate_basis(&saved.area_basis, label)?;
        validate_basis(&saved.integral_basis, label)?;
        if saved.area_reference.is_some_and(|v| !v.is_finite()) {
            return Err(format!("Invalid area reference in experiment {label}."));
        }
        for &(hi, lo, area) in &saved.regions {
            if !hi.is_finite() || !lo.is_finite() || !area.is_finite() || hi <= lo {
                return Err(format!("Invalid integral region in experiment {label}."));
            }
        }
        for &(ppm, lo, hi, area) in &saved.adjusted_groups {
            if !ppm.is_finite()
                || !lo.is_finite()
                || !hi.is_finite()
                || !area.is_finite()
                || hi <= lo
            {
                return Err(format!(
                    "Invalid edited signal window in experiment {label}."
                ));
            }
        }
        for (idx, g) in saved.custom_groups.iter().enumerate() {
            if g.label.is_empty()
                || g.label.len() > 16
                || !g.ppm.is_finite()
                || !g.area.is_finite()
                || !g.interval_ppm[0].is_finite()
                || !g.interval_ppm[1].is_finite()
                || g.interval_ppm[1] <= g.interval_ppm[0]
                || !(g.interval_ppm[0]..=g.interval_ppm[1]).contains(&g.ppm)
                || g.j_hz.is_some_and(|j| !j.is_finite() || j <= 0.0)
            {
                return Err(format!(
                    "Invalid custom multiplet entry in experiment {label}."
                ));
            }
            if idx > 0 {
                let prev = &saved.custom_groups[idx - 1];
                if g.ppm >= prev.ppm || g.interval_ppm[1] > prev.interval_ppm[0] {
                    return Err(format!(
                        "Custom multiplets must be strictly descending and non-overlapping in experiment {label}."
                    ));
                }
            }
        }
        for &(ppm, _) in &saved.signal_tags {
            if !ppm.is_finite() {
                return Err(format!(
                    "Invalid signal tag position in experiment {label}."
                ));
            }
        }
        for ov in &saved.multiplet_overrides {
            if !ov.ppm.is_finite()
                || ov
                    .label
                    .as_ref()
                    .is_some_and(|l| l.is_empty() || l.len() > 16)
                || ov.j_hz.len() > 4
                || ov
                    .j_hz
                    .iter()
                    .any(|&j| !j.is_finite() || !(0.1..=500.0).contains(&j))
            {
                return Err(format!("Invalid multiplet override in experiment {label}."));
            }
        }
        if saved.manual_assignments.len() > 2048 {
            return Err(format!(
                "Too many manual assignments in experiment {label}."
            ));
        }
        for ma in &saved.manual_assignments {
            if !ma.ppm.is_finite() || ma.indirect_ppm.is_some_and(|y| !y.is_finite()) {
                return Err(format!(
                    "Invalid manual assignment coordinate in experiment {label}."
                ));
            }
        }
        if saved.volumes_2d.len() > 512 {
            return Err(format!("Too many 2D volume boxes in experiment {label}."));
        }
        for vb in &saved.volumes_2d {
            if !vb.x_ppm.iter().all(|v| v.is_finite())
                || !vb.y_ppm.iter().all(|v| v.is_finite())
                || !vb.volume.is_finite()
                || vb.x_ppm[0] <= vb.x_ppm[1]
                || vb.y_ppm[0] <= vb.y_ppm[1]
            {
                return Err(format!("Invalid 2D volume box in experiment {label}."));
            }
        }
        if saved
            .volume_reference
            .is_some_and(|r| r >= saved.volumes_2d.len())
        {
            return Err(format!(
                "Invalid 2D volume reference in experiment {label}."
            ));
        }
        if saved.volume_units == 0 || saved.volume_units > 999 {
            return Err(format!("Invalid 2D volume units in experiment {label}."));
        }
        if saved.carbon_types.len() > 2048 {
            return Err(format!(
                "Too many carbon multiplicity overrides in experiment {label}."
            ));
        }
        for &(ppm, ty) in &saved.carbon_types {
            if !ppm.is_finite() || !ty.is_unambiguous() {
                return Err(format!(
                    "Invalid carbon multiplicity override in experiment {label}."
                ));
            }
        }
    }

    let datasets = read_datasets(bytes, manifest.docs.len())?;
    let mut docs = Vec::with_capacity(manifest.docs.len());
    let mut notes = Vec::new();
    for (i, (saved, raw)) in manifest.docs.into_iter().zip(datasets).enumerate() {
        let label = i + 1;
        let mut doc = Document::new(saved.name, Arc::new(raw), saved.settings)?;
        doc.include = saved.include;
        doc.linked = saved.linked;
        if !saved.history.is_empty() {
            doc.history = saved.history;
        }
        if saved.marker.is_some() {
            doc.marker = saved.marker;
        }
        for nuc in &saved.coupled_excluded {
            let canonical = canonical_passive_nucleus(nuc)?;
            if !doc.coupled.excluded.contains(&canonical) {
                doc.coupled.excluded.push(canonical);
            }
        }
        let pick_percent = saved.pick_percent.clamp(1, 100);
        if doc.pick_percent != pick_percent {
            doc.pick_percent = pick_percent;
            doc.repick();
        }
        doc.difference = saved.difference;

        let max_index = doc.spectrum.data.len();
        let axis = &doc.spectrum.axes[0];
        let step = axis.step_ppm().max(1e-6);
        for (&key, peak) in &saved.pick_edits {
            if key >= max_index {
                return Err(format!(
                    "Peak edit index out of bounds in experiment {label}."
                ));
            }
            if let Some(p) = peak {
                if p.index != key || !p.ppm.is_finite() || !p.height.is_finite() {
                    return Err(format!("Malformed manual peak edit in experiment {label}."));
                }
                let expected_ppm = axis.ppm(p.index);
                if (p.ppm - expected_ppm).abs() > step * 1.5 {
                    return Err(format!(
                        "Manual peak shift does not match its index in experiment {label}."
                    ));
                }
            }
        }

        let is_2d = doc.spectrum.axes.len() == 2;
        if !is_2d && !saved.volumes_2d.is_empty() {
            return Err(format!(
                "2D volume boxes cannot belong to 1D experiment {label}."
            ));
        }
        for ma in &saved.manual_assignments {
            if ma.indirect_ppm.is_some() != is_2d {
                return Err(format!(
                    "Manual assignment dimensionality mismatch in experiment {label}."
                ));
            }
        }

        if let Some(note) = doc.restore_measurements(SavedMeasurements {
            edits: saved.pick_edits,
            custom_ranges: saved.custom_ranges,
            adjusted_signals: saved.adjusted_signals,
            adjusted_groups: saved.adjusted_groups,
            custom_groups: saved.custom_groups,
            signal_tags: saved.signal_tags,
            multiplet_overrides: saved.multiplet_overrides,
            manual_assignments: saved.manual_assignments,
            regions: saved.regions,
            area_units: saved.area_units,
            area_basis: saved.area_basis.into(),
            area_reference: saved.area_reference,
            integral_units: saved.integral_units,
            integral_basis: saved.integral_basis.into(),
            region_reference: saved.region_reference,
        }) {
            notes.push(format!("{}: {note}", doc.name));
        }
        let is_1d_13c = !is_2d
            && doc.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C");
        let is_2d_hc = is_2d
            && doc.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("1H")
            && doc.spectrum.axes[1]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C");
        if !saved.carbon_types.is_empty() && !is_1d_13c {
            return Err(format!(
                "Carbon multiplicity overrides can only belong to a 1D ¹³C experiment (experiment {label})."
            ));
        }
        let role_valid = match saved.edit_role {
            renmr::process::CarbonEditRole::Auto | renmr::process::CarbonEditRole::Standard => true,
            renmr::process::CarbonEditRole::Dept135
            | renmr::process::CarbonEditRole::Dept90
            | renmr::process::CarbonEditRole::Dept45
            | renmr::process::CarbonEditRole::DeptQ135
            | renmr::process::CarbonEditRole::Apt => is_1d_13c,
            renmr::process::CarbonEditRole::EditedHsqc | renmr::process::CarbonEditRole::Hsqc => {
                is_2d_hc
            }
        };
        if !role_valid {
            return Err(format!(
                "Incompatible carbon editing role '{}' for experiment {label}.",
                saved.edit_role.label()
            ));
        }
        if is_2d {
            doc.f2_trace = saved.f2_trace;
            doc.f1_trace = saved.f1_trace;
            doc.volume_units = saved.volume_units;
            doc.volumes_2d = saved.volumes_2d;
            doc.volume_reference = saved.volume_reference;
            doc.recompute_volumes_2d(0.0, 0.0);
        } else if is_1d_13c {
            doc.carbon_types = saved.carbon_types;
        }
        doc.edit_role = saved.edit_role;
        doc.invert_edit_sign = saved.invert_edit_sign
            && doc
                .effective_edit_kind()
                .is_some_and(renmr::process::CarbonEditKind::is_signed_edited);
        if let Some(mut qnmr) = saved.qnmr {
            if is_2d {
                if qnmr.is_configured() {
                    notes.push(format!(
                        "Skipped incompatible qNMR setup on 2D experiment {label}."
                    ));
                }
            } else {
                if let Some(p) = qnmr.std_ppm
                    && !p.is_finite()
                {
                    return Err(format!(
                        "Invalid qNMR standard shift in experiment {label}."
                    ));
                }
                if qnmr.analyte_signals.len() > 64
                    || qnmr.analyte_signals.iter().any(|s| !s.ppm.is_finite())
                {
                    return Err(format!(
                        "Invalid qNMR analyte signal list in experiment {label}."
                    ));
                }
                if qnmr.flip_angle_deg == 0.0 {
                    qnmr.flip_angle_deg = 90.0;
                } else if !qnmr.flip_angle_deg.is_finite()
                    || !(1.0..=180.0).contains(&qnmr.flip_angle_deg)
                {
                    return Err(format!("Invalid qNMR flip angle in experiment {label}."));
                }
                doc.qnmr = qnmr;
            }
        }

        if saved.view.x[0].is_finite()
            && saved.view.x[1].is_finite()
            && (0.0..=1.0).contains(&saved.view.x[0])
            && (0.0..=1.0).contains(&saved.view.x[1])
            && saved.view.x[0] < saved.view.x[1]
            && saved.view.y[0].is_finite()
            && saved.view.y[1].is_finite()
            && (0.0..=1.0).contains(&saved.view.y[0])
            && (0.0..=1.0).contains(&saved.view.y[1])
            && saved.view.y[0] < saved.view.y[1]
            && saved.view.gain.is_finite()
            && (0.05..=200.0).contains(&saved.view.gain)
        {
            doc.view = plot::View {
                x: saved.view.x,
                y: saved.view.y,
                gain: saved.view.gain,
            };
        }
        docs.push(doc);
    }
    let active = manifest.active.min(docs.len() - 1);
    let raw_overlays: Vec<usize> = if !manifest.overlays.is_empty() {
        manifest.overlays
    } else {
        manifest.overlay.into_iter().collect()
    };
    let mut overlays = Vec::new();
    if docs[active].spectrum.axes.len() == 1 {
        let active_nuc = docs[active].spectrum.axes[0]
            .nucleus
            .trim_start_matches('^')
            .to_owned();
        for i in raw_overlays {
            if i < docs.len()
                && i != active
                && !overlays.contains(&i)
                && docs[i].spectrum.axes.len() == 1
                && docs[i].spectrum.axes[0]
                    .nucleus
                    .trim_start_matches('^')
                    .eq_ignore_ascii_case(&active_nuc)
            {
                overlays.push(i);
            }
        }
    }
    Ok(RestoredStudy {
        docs,
        active,
        overlays,
        stack: manifest.stack.clamped(),
        source: manifest.source,
        formula: manifest.formula,
        notes,
    })
}

fn nmrium_channel_key(doc: &Document) -> (usize, Vec<String>, &'static str) {
    let dim = doc.spectrum.axes.len();
    let nuclei: Vec<String> = doc
        .spectrum
        .axes
        .iter()
        .map(|a| {
            a.nucleus
                .trim_start_matches('^')
                .trim()
                .to_ascii_uppercase()
        })
        .collect();
    let tag = format!(
        "{} {}",
        doc.raw.experiment.to_ascii_lowercase(),
        doc.name.to_ascii_lowercase()
    );
    let family = if dim == 1 {
        if tag.contains("dept") {
            "dept"
        } else if tag.contains("apt") {
            "apt"
        } else {
            "1d"
        }
    } else if tag.contains("hsqc") || tag.contains("hmqc") {
        "hsqc"
    } else if tag.contains("hmbc") {
        "hmbc"
    } else if tag.contains("cosy") || tag.contains("dqf") {
        "cosy"
    } else if tag.contains("tocsy") || tag.contains("mlev") || tag.contains("dipsi") {
        "tocsy"
    } else if tag.contains("noesy") {
        "noesy"
    } else if tag.contains("roesy") {
        "roesy"
    } else if tag.contains("jres") {
        "jres"
    } else if tag.contains("dosy") {
        "dosy"
    } else {
        "2d"
    };
    (dim, nuclei, family)
}

fn sanitize_nmrium_multiplet(
    ppm: f64,
    label: Option<String>,
    j_hz: Vec<f64>,
) -> (Option<MultipletOverride>, bool) {
    let mut adjusted = false;
    let clean_label = label.and_then(|raw| {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            adjusted = true;
            return None;
        }
        if trimmed.len() <= 16 {
            Some(trimmed.to_owned())
        } else {
            adjusted = true;
            let mut end = 16;
            while end > 0 && !trimmed.is_char_boundary(end) {
                end -= 1;
            }
            let cut = trimmed[..end].trim();
            (!cut.is_empty()).then(|| cut.to_owned())
        }
    });
    let mut clean_j: Vec<f64> = Vec::new();
    for j in j_hz {
        if j.is_finite() && (0.1..=500.0).contains(&j) {
            if clean_j.len() < 4 {
                clean_j.push(j);
            } else {
                adjusted = true;
            }
        } else {
            adjusted = true;
        }
    }
    if !ppm.is_finite() || (clean_label.is_none() && clean_j.is_empty()) {
        return (None, true);
    }
    (
        Some(MultipletOverride {
            ppm,
            label: clean_label,
            j_hz: clean_j,
        }),
        adjusted,
    )
}

/// Import an NMRium `.nmrium` workspace (plain JSON or zipped archive) as a ReNMR study.
pub fn load_nmrium(bytes: &[u8]) -> Result<RestoredStudy> {
    let ws = renmr::nmrium::read(bytes)?;
    let mut docs = Vec::with_capacity(ws.spectra.len());
    let mut notes = ws.notes;
    let mut seen_channel: std::collections::HashSet<(usize, Vec<String>, &'static str)> =
        std::collections::HashSet::new();
    let mut same_1d_counts: std::collections::HashMap<String, usize> =
        std::collections::HashMap::new();

    for spec in ws.spectra {
        let settings = Document::defaults(&spec.dataset);
        let mut doc = match Document::new(spec.name.clone(), Arc::new(spec.dataset), settings) {
            Ok(d) => d,
            Err(e) => {
                notes.push(format!("Skipped {} ({e})", spec.name));
                continue;
            }
        };
        let dim = doc.spectrum.axes.len();
        doc.linked = false;
        let key = nmrium_channel_key(&doc);
        if dim == 1 && key.2 == "1d" {
            let nuc = key.1.first().cloned().unwrap_or_default();
            *same_1d_counts.entry(nuc).or_insert(0) += 1;
        }
        doc.include = seen_channel.insert(key);

        if dim == 1 && !spec.integrals.is_empty() {
            let axis = &doc.spectrum.axes[0];
            let max_ppm = axis.ppm(0);
            let min_ppm = axis.ppm(axis.points - 1);
            let mut regions: Vec<(f64, f64, f64)> = Vec::new();
            let had_calibration = spec.integrals.iter().any(|r| r.has_calibration);
            let mut dropped_overlaps = 0usize;
            let mut sorted = spec.integrals;
            sorted.sort_by(|a, b| b.hi_ppm.total_cmp(&a.hi_ppm));
            for r in sorted {
                let hi = r.hi_ppm.min(max_ppm);
                let lo = r.lo_ppm.max(min_ppm);
                if hi - lo < axis.step_ppm() {
                    continue;
                }
                if regions.iter().any(|&(eh, el, _)| hi > el && lo < eh) {
                    dropped_overlaps += 1;
                    continue;
                }
                let area = renmr::process::integrate(&doc.spectrum, hi, lo);
                regions.push((hi, lo, area));
            }
            if dropped_overlaps > 0 {
                notes.push(format!(
                    "{}: skipped {dropped_overlaps} overlapping NMRium integral range(s).",
                    spec.name
                ));
            }
            if !regions.is_empty() {
                doc.regions = regions;
                doc.custom_ranges = true;
                doc.integral_basis = AreaBasis::Ratio;
                doc.integral_units = None;
                doc.region_reference = doc
                    .regions
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.2 > 0.0)
                    .max_by(|a, b| a.1.2.total_cmp(&b.1.2))
                    .map(|(i, _)| i);
                doc.refresh_region_checks();
                if had_calibration {
                    notes.push(format!(
                        "{}: NMRium integral scaling reset to area ratios; set a known H count if needed.",
                        spec.name
                    ));
                }
            }
        }

        if dim == 1 && !spec.multiplets.is_empty() && !doc.groups.is_empty() {
            let tol = doc.annotation_tol().max(0.02);
            let mut sanitized_multiplets = 0usize;
            for mp in spec.multiplets {
                if let Some(g) = doc
                    .groups
                    .iter()
                    .find(|g| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&mp.ppm))
                    .or_else(|| {
                        doc.groups
                            .iter()
                            .filter(|g| (g.ppm - mp.ppm).abs() <= tol)
                            .min_by(|a, b| {
                                (a.ppm - mp.ppm).abs().total_cmp(&(b.ppm - mp.ppm).abs())
                            })
                    })
                    && !doc
                        .multiplet_overrides
                        .iter()
                        .any(|o| (o.ppm - g.ppm).abs() <= tol)
                {
                    let (maybe_ov, adjusted) = sanitize_nmrium_multiplet(g.ppm, mp.label, mp.j_hz);
                    if adjusted {
                        sanitized_multiplets += 1;
                    }
                    if let Some(ov) = maybe_ov {
                        doc.multiplet_overrides.push(ov);
                    }
                }
            }
            if sanitized_multiplets > 0 {
                notes.push(format!(
                    "{}: trimmed or dropped {sanitized_multiplets} NMRium multiplet annotation(s) exceeding ReNMR limits.",
                    spec.name
                ));
            }
        }
        docs.push(doc);
    }

    if same_1d_counts.values().any(|&c| c > 1) {
        notes.push(
            "Multiple 1D spectra for the same nucleus were imported; verify sample linkage in Experiments."
                .into(),
        );
    }

    if docs.is_empty() {
        return Err("No valid spectra could be opened from this .nmrium file.".into());
    }
    let active = docs
        .iter()
        .position(|d| d.spectrum.axes.len() == 1 && d.spectrum.axes[0].nucleus == "1H")
        .unwrap_or(0);
    docs[active].include = true;

    Ok(RestoredStudy {
        docs,
        active,
        overlays: Vec::new(),
        stack: StackSettings::default(),
        source: ws.molfile.unwrap_or_default(),
        formula: String::new(),
        notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Msg, plot::Action};

    #[test]
    fn study_archive_round_trips_applied_signal_bounds_and_report() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        assert!(w.docs.len() >= 3);
        let had_hsqc = w.correlation(&w.docs[0], w.docs[0].groups[0].ppm).is_some();

        // Drive real user edits through Msg: enter Integrate, resize the first
        // signal range, calibrate it to 3 H, and apply back to Signals.
        let _ = w.update(Msg::Integration);
        assert!(!w.docs[0].regions.is_empty());
        let (hi, lo, _) = w.docs[0].regions[0];
        let _ = w.update(Msg::Plot(Action::Resize(0, hi + 0.03, lo)));
        assert!(w.docs[0].custom_ranges);
        assert!((w.docs[0].regions[0].0 - (hi + 0.03)).abs() < 1e-6);
        assert!(lo < hi);
        let _ = w.update(Msg::Units(3));
        let _ = w.update(Msg::ApplySignalRanges);
        assert!(w.docs[0].adjusted_signals);
        assert!(!w.docs[0].custom_ranges);
        let expected_interval = w.docs[0].groups[0].interval_ppm;
        let expected_area = w.docs[0].groups[0].area;
        let expected_rel = w.docs[0].relative_integral(0);

        // Also record an excluded heteronuclear coupling partner.
        w.docs[0].coupled.excluded.push("31P");

        let (filename, bytes) = save(&w).expect("save study");
        assert!(filename.ends_with(".renmr"));
        assert!(renmr::project::is_study_archive(&bytes));

        let mut fresh = Workspace::default();
        let study = load(&bytes).expect("reopen study");
        assert!(study.notes.is_empty(), "{:?}", study.notes);
        fresh.apply_study(study);

        assert_eq!(fresh.docs.len(), w.docs.len());
        assert!(fresh.docs[0].adjusted_signals);
        assert_eq!(fresh.docs[0].groups[0].interval_ppm, expected_interval);
        assert!((fresh.docs[0].groups[0].area - expected_area).abs() < 1e-12);
        assert_eq!(fresh.docs[0].relative_integral(0), expected_rel);
        assert_eq!(fresh.docs[0].coupled.excluded, vec!["31P"]);

        // Demo proximity links survive reopen without silently adding spectra to fit evidence.
        assert_eq!(
            fresh
                .correlation(&fresh.docs[0], fresh.docs[0].groups[0].ppm)
                .is_some(),
            had_hsqc
        );
        assert!(!fresh.docs[1].include);
        assert!(!fresh.docs[2].include);
    }

    #[test]
    fn study_archive_preserves_cleared_integrals_and_is_undoable() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let _ = w.update(Msg::Integration);
        let _ = w.update(Msg::Clear);
        assert!(w.docs[0].custom_ranges && w.docs[0].regions.is_empty());

        let (_, bytes) = save(&w).expect("save cleared study");

        // Open over a non-demo workspace with a different structure so Undo is tested.
        let mut existing = Workspace::default();
        let _ = existing.update(Msg::Demo);
        existing.demo = false;
        existing.replace_structure("CCO".into());
        existing.apply_study(load(&bytes).expect("reopen"));
        assert!(existing.docs[0].custom_ranges && existing.docs[0].regions.is_empty());
        assert_ne!(existing.source, "CCO");
        assert!(existing.can_restore());
        assert_eq!(existing.undo_name(), Some("open study"));

        let _ = existing.update(Msg::Restore);
        assert_eq!(existing.source, "CCO");
    }

    #[test]
    fn study_archive_rejects_future_version_without_v1_fields() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let future_manifest = br#"{"format":"renmr-study","version":99,"future_only":true}"#;
        let bytes = write_archive(future_manifest, &[w.docs[0].raw.as_ref()]).unwrap();
        let err = load(&bytes).unwrap_err();
        assert!(err.contains("Unsupported .renmr study version 99"), "{err}");
    }

    #[test]
    fn study_archive_restores_2d_pick_threshold_and_clears_prior_simulation() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let two_d = w
            .docs
            .iter()
            .position(|d| d.spectrum.axes.len() == 2)
            .expect("demo includes 2D HSQC");
        w.docs[two_d].pick_percent = 75;
        w.docs[two_d].repick();
        let expected_cross = w.docs[two_d].cross.len();

        let (_, bytes) = save(&w).expect("save study");
        let mut target = Workspace::default();
        let _ = target.update(Msg::Demo);
        target
            .simulation
            .edits
            .insert(crate::SimulationField::Shift(0), "1.23".into());
        let mut study = load(&bytes).expect("reopen study");
        study.active = two_d;
        target.apply_study(study);

        assert_eq!(target.active, two_d);
        assert_eq!(target.docs[two_d].pick_percent, 75);
        assert_eq!(target.docs[two_d].cross.len(), expected_cross);
        assert!(target.docs[0].parked.edits.is_empty());
        assert!(target.simulation.edits.is_empty());
    }

    #[test]
    fn manual_click_assignments_diastereotopic_and_study_roundtrip() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let mol = w.molecule.as_ref().expect("demo structure").clone();
        // Find a CH2 carbon, a CH3 carbon, and a carbonyl oxygen on ethyl acetoacetate.
        let ch2_id = mol
            .atoms
            .iter()
            .find(|a| mol.is_ch2(a.id))
            .expect("CH2 carbon")
            .id;
        let ch3_id = mol
            .atoms
            .iter()
            .find(|a| a.element == "C" && mol.total_hydrogens(a.id) == 3)
            .expect("CH3 carbon")
            .id;
        let o_id = mol
            .atoms
            .iter()
            .find(|a| a.element == "O" && mol.total_hydrogens(a.id) == 0)
            .expect("carbonyl oxygen")
            .id;

        // Pick three distinct 1H signals from ethyl acetoacetate.
        assert!(w.docs[0].groups.len() >= 3);
        let sig_a = w.docs[0].groups[0].ppm;
        let sig_b = w.docs[0].groups[1].ppm;
        let sig_c = w.docs[0].groups[2].ppm;

        // Select sig_a and enter assign mode.
        let _ = w.update(Msg::Plot(plot::Action::Select(sig_a)));
        let _ = w.update(Msg::ToggleAssignMode);
        assert!(w.assign_mode);

        // Clicking carbonyl O (0 H) in 1H is refused.
        let _ = w.update(Msg::Atom(o_id));
        assert!(w.docs[0].manual_assignments.is_empty());
        assert!(w.status.contains("has no attached ¹H"), "{}", w.status);

        // Assign sig_a and sig_b to the same CH2 carbon (diastereotopic a/b pair).
        let _ = w.update(Msg::Atom(ch2_id));
        let _ = w.update(Msg::Plot(plot::Action::Select(sig_b)));
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.docs[0].manual_assignments.len(), 2);
        assert_eq!(
            w.docs[0].manual_diastereotopic_label(ch2_id, sig_a, w.molecule.as_ref()),
            Some("a")
        );
        assert_eq!(
            w.docs[0].manual_diastereotopic_label(ch2_id, sig_b, w.molecule.as_ref()),
            Some("b")
        );

        // Third distinct 1H shift on the same CH2 is refused.
        let _ = w.update(Msg::Plot(plot::Action::Select(sig_c)));
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.docs[0].manual_assignments.len(), 2);
        assert!(
            w.status.contains("already has two diastereotopic"),
            "{}",
            w.status
        );

        // Assign sig_c to CH3, then exit assign mode with Esc.
        let _ = w.update(Msg::Atom(ch3_id));
        assert_eq!(w.docs[0].manual_assignments.len(), 3);
        let _ = w.update(Msg::Escape);
        assert!(!w.assign_mode);

        // Outside assign mode, clicking the diastereotopic CH2 atom cycles between a and b.
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.selected, Some(sig_a));
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.selected, Some(sig_b));
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.selected, Some(sig_a));

        // Report includes dedicated user-confirmed manual assignments section with (a) and (b).
        let (_, report_bytes) = export::workspace_report(&w);
        let report = String::from_utf8(report_bytes).expect("utf-8 report");
        assert!(report.contains("Manual assignments (user-confirmed)"));
        assert!(report.contains(&format!("C{ch2_id} (a)")));
        assert!(report.contains(&format!("C{ch2_id} (b)")));

        // Also assign a 2D HSQC cross-peak.
        let two_d = w
            .docs
            .iter()
            .position(|d| d.spectrum.axes.len() == 2)
            .expect("2D HSQC");
        w.select(two_d);
        let c0 = w.docs[two_d].cross[0];
        let _ = w.update(Msg::Plot(plot::Action::CrossPeak(c0.x_ppm, c0.y_ppm)));
        let _ = w.update(Msg::ToggleAssignMode);
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.docs[two_d].manual_assignments.len(), 1);
        let _ = w.update(Msg::Escape);

        // Save and reopen .renmr study: both 1D diastereotopic and 2D manual assignments persist.
        let (_, bytes) = save(&w).expect("save study with manual assignments");
        let mut reopened = Workspace::default();
        reopened.apply_study(load(&bytes).expect("load study with manual assignments"));
        assert_eq!(reopened.docs[0].manual_assignments.len(), 3);
        assert_eq!(
            reopened.docs[0].manual_diastereotopic_label(ch2_id, sig_a, reopened.molecule.as_ref()),
            Some("a")
        );
        assert_eq!(
            reopened.docs[0].manual_diastereotopic_label(ch2_id, sig_b, reopened.molecule.as_ref()),
            Some("b")
        );
        assert_eq!(reopened.docs[two_d].manual_assignments.len(), 1);
        assert_eq!(reopened.docs[two_d].manual_assignments[0].atom_id, ch2_id);

        // Tagging a manually assigned signal as Solvent clears its manual assignment; Undo restores it.
        reopened.select(0);
        let _ = reopened.update(Msg::TagSignal(sig_c, Some(SignalTag::Solvent)));
        assert!(
            reopened.docs[0]
                .manual_assignments_at(sig_c, None)
                .is_empty()
        );
        let _ = reopened.update(Msg::Restore);
        assert_eq!(
            reopened.docs[0].manual_assignments_at(sig_c, None),
            vec![ch3_id]
        );

        // Changing structure clears manual assignments; Undo restores them.
        reopened.replace_structure("CCO".into());
        assert!(reopened.docs[0].manual_assignments.is_empty());
        let _ = reopened.update(Msg::Restore);
        assert_eq!(reopened.docs[0].manual_assignments.len(), 3);
    }

    #[test]
    fn manual_assignment_guards_predicted_shifts_hsqc_reprocess_and_corrupt_load() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let mol = w.molecule.as_ref().expect("demo structure").clone();
        let ch2_id = mol.atoms.iter().find(|a| mol.is_ch2(a.id)).unwrap().id;
        let o_id = mol
            .atoms
            .iter()
            .find(|a| a.element == "O" && mol.total_hydrogens(a.id) == 0)
            .unwrap()
            .id;

        // B2: an unobserved predicted shift (not in groups or peaks) cannot enter assign mode.
        w.selected = Some(8.7654);
        let _ = w.update(Msg::ToggleAssignMode);
        assert!(!w.assign_mode);
        assert!(w.status.contains("observed signal"), "{}", w.status);

        // B4: hovering an atom while in assign mode clears prior plot hover.
        let sig_a = w.docs[0].groups[0].ppm;
        let sig_b = w.docs[0].groups[1].ppm;
        let _ = w.update(Msg::Plot(plot::Action::Select(sig_a)));
        let _ = w.update(Msg::ToggleAssignMode);
        assert!(w.assign_mode);
        let _ = w.update(Msg::Hover(Some(sig_b), None));
        assert_eq!(w.hover, Some((sig_b, None)));
        let _ = w.update(Msg::Hover(None, Some(ch2_id)));
        assert_eq!(w.hover, None);
        assert_eq!(w.hover_atom, Some(ch2_id));
        let _ = w.update(Msg::Escape);

        // Important #7 & #5: HSQC refuses carbonyl O, accepts CH2, and report labels it Manual.
        let two_d = w
            .docs
            .iter()
            .position(|d| d.spectrum.axes.len() == 2)
            .expect("2D HSQC");
        w.select(two_d);
        // B3: lower pick_percent to 1%, pick the weakest cross-peak, assign CH2, and reprocess.
        w.docs[two_d].pick_percent = 1;
        w.docs[two_d].repick();
        let weak_cross = *w.docs[two_d].cross.last().expect("weak 1% cross-peak");
        let _ = w.update(Msg::Plot(plot::Action::CrossPeak(
            weak_cross.x_ppm,
            weak_cross.y_ppm,
        )));
        let _ = w.update(Msg::ToggleAssignMode);
        let _ = w.update(Msg::Atom(o_id));
        assert!(w.docs[two_d].manual_assignments.is_empty());
        assert!(w.status.contains("proton-bearing carbon"), "{}", w.status);
        let _ = w.update(Msg::Atom(ch2_id));
        assert_eq!(w.docs[two_d].manual_assignments.len(), 1);
        let _ = w.update(Msg::Escape);

        let (_, report_bytes) = export::workspace_report(&w);
        let report = String::from_utf8(report_bytes).unwrap();
        assert!(report.contains(&format!("Manual: C{ch2_id}")), "{report}");
        assert!(!report.contains(&format!("Near ¹H fit for C{ch2_id}")));

        // Simulate 2D reprocessing (default pick_percent=2 in new doc) and verify 1% cross-peak survives.
        let reprocessed = Document::new(
            w.docs[two_d].name.clone(),
            w.docs[two_d].raw.clone(),
            w.docs[two_d].settings.clone(),
        )
        .unwrap();
        let _ = w.update(Msg::Finished(
            w.job,
            Ok(crate::work::Work::Process(Box::new(reprocessed), false)),
        ));
        assert_eq!(w.docs[two_d].pick_percent, 1);
        assert_eq!(w.docs[two_d].manual_assignments.len(), 1);

        // Important #4: loading duplicate/over-limit/wrong-element entries prunes them cleanly.
        let sig_c = w.docs[0].groups[2].ppm;
        w.docs[0].manual_assignments = vec![
            ManualAssignment {
                ppm: sig_a,
                indirect_ppm: None,
                atom_id: ch2_id,
            },
            // Duplicate of sig_a on same CH2
            ManualAssignment {
                ppm: sig_a,
                indirect_ppm: None,
                atom_id: ch2_id,
            },
            ManualAssignment {
                ppm: sig_b,
                indirect_ppm: None,
                atom_id: ch2_id,
            },
            // 3rd shift on CH2 (over limit)
            ManualAssignment {
                ppm: sig_c,
                indirect_ppm: None,
                atom_id: ch2_id,
            },
            // Invalid atom (carbonyl O in 1H)
            ManualAssignment {
                ppm: sig_c,
                indirect_ppm: None,
                atom_id: o_id,
            },
        ];
        let (_, bytes) = save(&w).expect("save study with dirty manual entries");
        let mut clean = Workspace::default();
        clean.apply_study(load(&bytes).expect("load study"));
        assert_eq!(clean.docs[0].manual_assignments.len(), 2);
        assert!(
            clean
                .status
                .contains("3 invalid or duplicate manual assignments ignored"),
            "{}",
            clean.status
        );
    }

    #[test]
    fn legacy_v1_single_overlay_manifest_restores_into_overlays() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let mut second = w.docs[0].clone();
        second.name = "Ethyl acetoacetate/Run 2".into();
        w.docs.push(second);
        let run2 = w.docs.len() - 1;
        let _ = w.update(Msg::Overlay(run2));
        let pending = prepare_save(&w).expect("prepare save");
        // Strip the newer `overlays` and `stack` fields from manifest JSON to simulate an older v1 archive.
        let mut json: serde_json::Value =
            serde_json::to_value(&pending.manifest).expect("manifest json");
        let obj = json.as_object_mut().unwrap();
        obj.remove("overlays");
        obj.remove("stack");
        assert_eq!(
            obj.get("overlay").and_then(|v| v.as_u64()),
            Some(run2 as u64)
        );
        let manifest_bytes = serde_json::to_vec(&json).unwrap();
        let refs: Vec<&Dataset> = pending.datasets.iter().map(Arc::as_ref).collect();
        let legacy_archive = write_archive(&manifest_bytes, &refs).expect("write legacy archive");
        let restored = load(&legacy_archive).expect("load legacy archive");
        assert_eq!(restored.overlays, vec![run2]);
        assert_eq!(restored.stack, StackSettings::default());
    }
}
