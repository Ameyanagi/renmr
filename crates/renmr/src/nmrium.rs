//! Reader for NMRium `.nmrium` and `.nmrium.zip` workspace files.
//!
//! Supports both plain JSON `.nmrium` files and current `@zakodium/nmrium-core`
//! `.nmrium.zip` archives (`META-INF/NMRIUM_ARCHIVE` + `state.json` + bundled
//! `data/<uuid>/…` vendor folders) as well as legacy zipped `.nmrium` archives.
//!
//! Imports 1D processed spectra, 1D complex FIDs (with Bruker/NMRium conjugation
//! convention), 2D processed `rr` planes, embedded V2000/V3000 structures,
//! 1D integral/range bounds, multiplet annotations, and enabled chemical-shift
//! calibration filters (`shiftX` / `shift2DX` / `shift2DY`), while warning
//! explicitly about any other enabled NMRium processing filters that were not
//! re-applied.

use crate::{Axis, C, Dataset, Mode, Result, canonical_nucleus, structure};
use serde::Deserialize;
use serde_json::Value;
use std::collections::HashSet;
use std::io::{Cursor, Read, Seek};
use zip::ZipArchive;

const MAX_ARCHIVE_BYTES: usize = 256 * 1024 * 1024;
const MAX_JSON_BYTES: usize = 128 * 1024 * 1024;
const MAX_1D_POINTS: usize = 4 * 1024 * 1024;
const MAX_2D_POINTS: usize = 32 * 1024 * 1024;

/// Imported 1D integral range from a `.nmrium` spectrum.
#[derive(Clone, Debug, PartialEq)]
pub struct NmriumIntegral {
    pub hi_ppm: f64,
    pub lo_ppm: f64,
    pub has_calibration: bool,
}

/// Imported 1D multiplet annotation from a `.nmrium` `ranges.values[*].signals` entry.
#[derive(Clone, Debug, PartialEq)]
pub struct NmriumMultiplet {
    pub ppm: f64,
    pub label: Option<String>,
    pub j_hz: Vec<f64>,
}

/// One decoded spectrum and its 1D annotations from a `.nmrium` file.
#[derive(Clone, Debug)]
pub struct NmriumSpectrum {
    pub name: String,
    pub dataset: Dataset,
    pub integrals: Vec<NmriumIntegral>,
    pub multiplets: Vec<NmriumMultiplet>,
}

/// Complete imported `.nmrium` workspace.
#[derive(Clone, Debug)]
pub struct NmriumWorkspace {
    pub spectra: Vec<NmriumSpectrum>,
    /// First valid V2000/V3000 molfile from `molecules`, if any.
    pub molfile: Option<String>,
    pub notes: Vec<String>,
}

fn is_vendor_entry(lc_name: &str) -> bool {
    let base = lc_name.rsplit('/').next().unwrap_or(lc_name);
    matches!(
        base,
        "acqus" | "acqu2s" | "fid" | "ser" | "procpar" | "1r" | "2rr" | "procs" | "acqu.par"
    ) || base.ends_with(".jdx")
        || base.ends_with(".dx")
        || base.ends_with(".jdf")
        || base.ends_with(".ft1")
        || base.ends_with(".ft2")
        || base.ends_with(".ucsf")
}

/// Streaming check whether a seekable ZIP or JSON stream is a `.nmrium` / `.nmrium.zip` workspace.
pub fn is_nmrium_reader<R: Read + Seek>(mut reader: R) -> bool {
    let mut head = [0_u8; 4];
    if reader.read_exact(&mut head).is_err() {
        return false;
    }
    if reader.rewind().is_err() {
        return false;
    }
    if &head == b"PK\x03\x04" {
        if crate::project::is_study_archive_reader(&mut reader) {
            return false;
        }
        if reader.rewind().is_err() {
            return false;
        }
        let Ok(mut zip) = ZipArchive::new(reader) else {
            return false;
        };
        let mut has_root_nmrium = false;
        let mut has_nested_nmrium = false;
        let mut has_vendor = false;
        let mut state_json_idx: Option<usize> = None;

        for i in 0..zip.len() {
            let Ok(entry) = zip.by_index(i) else {
                continue;
            };
            if entry.is_dir() {
                continue;
            }
            let name = entry.name().replace('\\', "/");
            let lc = name.to_ascii_lowercase();
            if lc == "meta-inf/nmrium_archive" {
                return true;
            }
            if lc == "state.json" {
                state_json_idx = Some(i);
            } else if lc.ends_with(".nmrium") {
                if !name.contains('/') {
                    has_root_nmrium = true;
                } else {
                    has_nested_nmrium = true;
                }
            } else if is_vendor_entry(&lc) {
                has_vendor = true;
            }
        }
        if has_root_nmrium {
            return true;
        }
        if let Some(idx) = state_json_idx
            && let Ok(entry) = zip.by_index(idx)
        {
            let mut peek = Vec::new();
            let _ = entry.take(4096).read_to_end(&mut peek);
            let txt = String::from_utf8_lossy(&peek);
            if txt.contains("\"spectra\"") || txt.contains("\"molecules\"") {
                return true;
            }
        }
        // Only divert a generic ZIP with a nested `.nmrium` when no raw vendor files sit alongside it.
        return has_nested_nmrium && !has_vendor;
    }

    let mut peek = Vec::new();
    let _ = reader.take(2048).read_to_end(&mut peek);
    is_nmrium_json_head(&peek)
}

fn is_nmrium_json_head(bytes: &[u8]) -> bool {
    let raw = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes);
    let trimmed: Vec<u8> = raw
        .iter()
        .skip_while(|b| b.is_ascii_whitespace())
        .copied()
        .take(2048)
        .collect();
    if trimmed.first() != Some(&b'{') {
        return false;
    }
    let head = String::from_utf8_lossy(&trimmed);
    head.contains("\"spectra\"")
}

/// Fast check whether a byte slice looks like a plain JSON or zipped `.nmrium` workspace.
pub fn is_nmrium(bytes: &[u8]) -> bool {
    is_nmrium_reader(Cursor::new(bytes))
}

/// Parse a `.nmrium` or `.nmrium.zip` workspace from bytes.
pub fn read(bytes: &[u8]) -> Result<NmriumWorkspace> {
    if bytes.is_empty() {
        return Err("Empty .nmrium file.".into());
    }
    if bytes.len() > MAX_ARCHIVE_BYTES {
        return Err("The .nmrium file exceeds the 256 MiB import limit.".into());
    }
    if bytes.len() >= 4 && &bytes[..4] == b"PK\x03\x04" {
        read_zip(bytes)
    } else {
        if bytes.len() > MAX_JSON_BYTES {
            return Err(".nmrium JSON file exceeds the 128 MiB import limit.".into());
        }
        let text = std::str::from_utf8(bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes))
            .map_err(|_| "Invalid UTF-8 in .nmrium JSON file.")?;
        parse_json(text, &[], Vec::new())
    }
}

fn read_zip(bytes: &[u8]) -> Result<NmriumWorkspace> {
    let mut zip = ZipArchive::new(Cursor::new(bytes))
        .map_err(|e| format!("Could not open zipped .nmrium archive: {e}"))?;
    let mut total_bytes = 0usize;
    let mut state_json: Option<String> = None;
    let mut root_nmrium: Option<String> = None;
    let mut nested_nmrium: Option<String> = None;
    let mut extra_manifests = 0usize;
    let mut bundled: Vec<(String, Vec<u8>)> = Vec::new();

    for i in 0..zip.len() {
        let mut entry = zip
            .by_index(i)
            .map_err(|e| format!("Corrupt .nmrium archive entry: {e}"))?;
        if entry.is_dir() {
            continue;
        }
        let name = entry.name().replace('\\', "/");
        if name.starts_with('/') || name.split('/').any(|s| s == "..") {
            return Err(format!("Unsafe path in .nmrium archive: {name}"));
        }
        let lc = name.to_ascii_lowercase();
        if lc == "meta-inf/nmrium_archive" {
            continue;
        }
        let mut buf = Vec::new();
        let limit = (MAX_ARCHIVE_BYTES.saturating_sub(total_bytes) + 1) as u64;
        entry
            .by_ref()
            .take(limit)
            .read_to_end(&mut buf)
            .map_err(|e| format!("Could not read {name} from .nmrium archive: {e}"))?;
        total_bytes = total_bytes.saturating_add(buf.len());
        if total_bytes > MAX_ARCHIVE_BYTES {
            return Err("Unpacked .nmrium archive exceeds the 256 MiB import limit.".into());
        }

        let is_state = lc == "state.json";
        let is_root_nm = lc.ends_with(".nmrium") && !name.contains('/');
        let is_nested_nm = lc.ends_with(".nmrium") && name.contains('/');
        if is_state || is_root_nm || is_nested_nm {
            if buf.len() > MAX_JSON_BYTES {
                return Err(".nmrium JSON manifest exceeds the 128 MiB limit.".into());
            }
            let s = String::from_utf8(buf)
                .map_err(|_| format!("Invalid UTF-8 in .nmrium entry {name}"))?;
            if is_state {
                if state_json.is_some() {
                    extra_manifests += 1;
                } else {
                    state_json = Some(s);
                }
            } else if is_root_nm {
                if root_nmrium.is_some() {
                    extra_manifests += 1;
                } else {
                    root_nmrium = Some(s);
                }
            } else if nested_nmrium.is_some() {
                extra_manifests += 1;
            } else {
                nested_nmrium = Some(s);
            }
        } else {
            bundled.push((name, buf));
        }
    }

    let mut pre_notes = Vec::new();
    let json_text = state_json
        .or(root_nmrium)
        .or(nested_nmrium)
        .ok_or("Zipped .nmrium archive does not contain state.json or a .nmrium manifest.")?;
    if extra_manifests > 0 {
        pre_notes.push(format!(
            "Ignored {extra_manifests} additional .nmrium manifest entr{} in archive",
            if extra_manifests == 1 { "y" } else { "ies" }
        ));
    }
    parse_json(&json_text, &bundled, pre_notes)
}

// --- Typed serde schema (skips unused 2D `ri`/`ir`/`ii` planes without allocating Value trees) ---

#[derive(Deserialize)]
struct NmriumRoot {
    #[serde(default)]
    data: Option<NmriumData>,
    #[serde(default)]
    spectra: Vec<NmriumSpecEntry>,
    #[serde(default)]
    molecules: Vec<NmriumMolEntry>,
}

#[derive(Deserialize, Default)]
struct NmriumData {
    #[serde(default)]
    spectra: Vec<NmriumSpecEntry>,
    #[serde(default)]
    molecules: Vec<NmriumMolEntry>,
}

#[derive(Deserialize)]
struct NmriumMolEntry {
    #[serde(default)]
    molfile: Option<String>,
}

#[derive(Deserialize)]
struct NmriumSpecEntry {
    #[serde(default)]
    id: Option<String>,
    #[serde(default)]
    name: Option<String>,
    #[serde(default)]
    display: Option<NmriumDisplay>,
    #[serde(default)]
    info: NmriumInfo,
    #[serde(default)]
    meta: Option<Value>,
    #[serde(default)]
    source: Option<NmriumSource>,
    #[serde(default)]
    data: Option<NmriumSpecData>,
    #[serde(default)]
    filters: Vec<NmriumFilter>,
    #[serde(default)]
    integrals: Option<NmriumValues<NmriumIntegralEntry>>,
    #[serde(default)]
    ranges: Option<NmriumValues<NmriumRangeEntry>>,
    #[serde(default)]
    peaks: Option<NmriumValues<Value>>,
    #[serde(default)]
    zones: Option<NmriumValues<Value>>,
}

#[derive(Deserialize, Default)]
struct NmriumDisplay {
    #[serde(default)]
    name: Option<String>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase")]
struct NmriumInfo {
    #[serde(default)]
    name: Option<String>,
    #[serde(default)]
    dimension: Option<usize>,
    #[serde(default)]
    nucleus: Option<Value>,
    #[serde(default)]
    origin_frequency: Option<Value>,
    #[serde(default)]
    base_frequency: Option<Value>,
    #[serde(default)]
    frequency_offset: Option<f64>,
    #[serde(default)]
    is_fid: Option<bool>,
    #[serde(default)]
    is_ft: Option<bool>,
    #[serde(default)]
    reverse: Option<bool>,
    #[serde(default)]
    solvent: Option<String>,
    #[serde(default)]
    pulse_sequence: Option<String>,
    #[serde(default)]
    experiment: Option<String>,
    #[serde(default)]
    number_of_scans: Option<Value>,
    #[serde(default)]
    receiver_gain: Option<Value>,
    #[serde(default)]
    digital_filter: Option<f64>,
    #[serde(default)]
    group_delay: Option<f64>,
    #[serde(default)]
    relaxation_time: Option<Value>,
    #[serde(default)]
    relaxation_delay: Option<Value>,
    #[serde(default)]
    d1: Option<Value>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase")]
struct NmriumSource {
    #[serde(default)]
    selector: Option<NmriumSelector>,
    #[serde(default)]
    files: Vec<String>,
    #[serde(default)]
    original_name: Option<String>,
    #[serde(default, alias = "jcampURL")]
    jcamp_url: Option<String>,
}

#[derive(Deserialize, Default)]
struct NmriumSelector {
    #[serde(default)]
    root: Option<String>,
    #[serde(default)]
    files: Vec<String>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum ReOrPlane {
    Vec1D(Vec<f64>),
    Plane2D(NmriumPlane),
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase")]
struct NmriumSpecData {
    #[serde(default)]
    x: Option<Vec<f64>>,
    #[serde(default)]
    re: Option<ReOrPlane>,
    #[serde(default)]
    im: Option<Vec<f64>>,
    #[serde(default)]
    rr: Option<NmriumPlane>,
    #[serde(default)]
    z: Option<Vec<Vec<f64>>>,
    #[serde(default)]
    min_x: Option<f64>,
    #[serde(default)]
    max_x: Option<f64>,
    #[serde(default)]
    min_y: Option<f64>,
    #[serde(default)]
    max_y: Option<f64>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NmriumPlane {
    z: Vec<Vec<f64>>,
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
}

#[derive(Deserialize)]
struct NmriumFilter {
    name: String,
    #[serde(default)]
    flag: Option<bool>,
    #[serde(default)]
    value: Option<Value>,
}

#[derive(Deserialize)]
struct NmriumValues<T> {
    #[serde(default = "Vec::new")]
    values: Vec<T>,
}

#[derive(Deserialize)]
struct NmriumIntegralEntry {
    from: Option<f64>,
    to: Option<f64>,
    #[serde(default)]
    integral: Option<f64>,
}

#[derive(Deserialize)]
struct NmriumRangeEntry {
    from: Option<f64>,
    to: Option<f64>,
    #[serde(default)]
    kind: Option<String>,
    #[serde(default)]
    integration: Option<f64>,
    #[serde(default)]
    signals: Vec<NmriumRangeSignal>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NmriumRangeSignal {
    delta: Option<f64>,
    #[serde(default)]
    multiplicity: Option<String>,
    #[serde(default)]
    kind: Option<String>,
    #[serde(default)]
    js: Vec<NmriumJ>,
    #[serde(default, alias = "diaIDs")]
    dia_ids: Vec<String>,
}

#[derive(Deserialize)]
struct NmriumJ {
    coupling: Option<f64>,
}

fn axis_from_range(
    nucleus: String,
    points: usize,
    hi_ppm: f64,
    lo_ppm: f64,
    frequency_mhz: f64,
) -> Result<Axis> {
    if points < 2 {
        return Err("NMRium axis must have at least 2 points.".into());
    }
    if !hi_ppm.is_finite() || !lo_ppm.is_finite() || hi_ppm <= lo_ppm {
        return Err("Invalid NMRium chemical shift range.".into());
    }
    if !frequency_mhz.is_finite() || frequency_mhz <= 0.0 {
        return Err("Invalid NMRium spectrometer frequency.".into());
    }
    let step_ppm = (hi_ppm - lo_ppm) / (points - 1) as f64;
    let width_hz = step_ppm * frequency_mhz * points as f64;
    let center_ppm = hi_ppm - (points as f64 * 0.5) * step_ppm;
    Ok(Axis {
        nucleus,
        points,
        width_hz,
        frequency_mhz,
        center_ppm,
        delay: 0.0,
        mode: Mode::Direct,
        conjugate: false,
    })
}

fn val_f64(v: &Value) -> Option<f64> {
    v.as_f64().filter(|x| x.is_finite()).or_else(|| {
        v.as_str()?
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
    })
}

fn meta_str<'a>(meta: Option<&'a Value>, keys: &[&str]) -> Option<&'a str> {
    let m = meta?;
    for k in keys {
        if let Some(s) = m.get(*k).and_then(Value::as_str) {
            let t = s.trim();
            if !t.is_empty() {
                return Some(t);
            }
        }
    }
    None
}

fn meta_num(meta: Option<&Value>, keys: &[&str]) -> Option<f64> {
    let m = meta?;
    for k in keys {
        if let Some(v) = m.get(*k).and_then(val_f64) {
            return Some(v);
        }
    }
    None
}

fn extract_nuclei(info: &NmriumInfo, dim: usize) -> Vec<String> {
    let mut out = Vec::new();
    if let Some(v) = &info.nucleus {
        if let Some(s) = v.as_str() {
            for part in s.split(',') {
                let p = part.trim();
                if !p.is_empty() {
                    out.push(canonical_nucleus(p).to_owned());
                }
            }
        } else if let Some(arr) = v.as_array() {
            for item in arr {
                if let Some(s) = item.as_str() {
                    out.push(canonical_nucleus(s).to_owned());
                }
            }
        }
    }
    while out.len() < dim {
        out.push(if out.is_empty() {
            "1H".to_owned()
        } else {
            "13C".to_owned()
        });
    }
    out.truncate(dim);
    out
}

fn extract_freqs(info: &NmriumInfo, dim: usize) -> Vec<f64> {
    let mut out = Vec::new();
    for opt in [&info.origin_frequency, &info.base_frequency] {
        let Some(v) = opt else { continue };
        if let Some(n) = val_f64(v).filter(|&x| x > 0.0) {
            out.push(n);
        } else if let Some(arr) = v.as_array() {
            for item in arr {
                if let Some(n) = val_f64(item).filter(|&x| x > 0.0) {
                    out.push(n);
                }
            }
        }
        if out.len() >= dim {
            break;
        }
    }
    out.truncate(dim);
    out
}

fn extract_d1(info: &NmriumInfo, meta: Option<&Value>) -> Option<f64> {
    for opt in [&info.relaxation_time, &info.relaxation_delay, &info.d1] {
        if let Some(v) = opt.as_ref().and_then(val_f64).filter(|&x| x > 0.0) {
            return Some(v);
        }
    }
    if let Some(d1) =
        meta_num(meta, &["D1", "d1", "relaxationTime", "relaxationDelay"]).filter(|&v| v > 0.0)
    {
        return Some(d1);
    }
    if let Some(d_val) = meta.and_then(|m| m.get("D")) {
        if let Some(arr) = d_val.as_array()
            && let Some(v) = arr.get(1).and_then(val_f64).filter(|&x| x > 0.0)
        {
            return Some(v);
        }
        if let Some(s) = d_val.as_str() {
            // Bruker JCAMP/TopSpin `meta.D` is often a multi-line string like "(0..63)\n0 1 0 ..."
            // or a flat whitespace-separated list "0 1 0 ...".
            let body = if let Some((_, rest)) = s.split_once(')') {
                rest
            } else {
                s
            };
            let nums: Vec<f64> = body
                .split_whitespace()
                .filter_map(|t| t.parse::<f64>().ok().filter(|x| x.is_finite()))
                .collect();
            if let Some(&v) = nums.get(1)
                && v > 0.0
            {
                return Some(v);
            }
        }
    }
    None
}

fn is_non_analyte_kind(kind: Option<&str>) -> bool {
    kind.is_some_and(|k| {
        matches!(
            k.trim().to_ascii_lowercase().as_str(),
            "solvent" | "impurity" | "reference" | "standard" | "undefined"
        )
    })
}

fn parse_1d_annotations(
    spec: &NmriumSpecEntry,
    saw_dia_ids: &mut bool,
) -> (Vec<NmriumIntegral>, Vec<NmriumMultiplet>) {
    let mut integrals = Vec::new();
    if let Some(ints) = &spec.integrals {
        for item in &ints.values {
            if let (Some(a), Some(b)) = (item.from, item.to)
                && a.is_finite()
                && b.is_finite()
                && (a - b).abs() > 1e-6
            {
                integrals.push(NmriumIntegral {
                    hi_ppm: a.max(b),
                    lo_ppm: a.min(b),
                    has_calibration: item.integral.is_some_and(|v| v.is_finite() && v > 0.0),
                });
            }
        }
    }
    let had_explicit_integrals = !integrals.is_empty();

    let mut multiplets = Vec::new();
    if let Some(ranges) = &spec.ranges {
        for item in &ranges.values {
            if is_non_analyte_kind(item.kind.as_deref()) {
                continue;
            }
            if !had_explicit_integrals
                && let (Some(a), Some(b)) = (item.from, item.to)
                && a.is_finite()
                && b.is_finite()
                && (a - b).abs() > 1e-6
            {
                integrals.push(NmriumIntegral {
                    hi_ppm: a.max(b),
                    lo_ppm: a.min(b),
                    has_calibration: item.integration.is_some_and(|v| v.is_finite() && v > 0.0),
                });
            }
            for sig in &item.signals {
                if !sig.dia_ids.is_empty() {
                    *saw_dia_ids = true;
                }
                if is_non_analyte_kind(sig.kind.as_deref()) {
                    continue;
                }
                let Some(delta) = sig.delta.filter(|v| v.is_finite()) else {
                    continue;
                };
                let label = sig
                    .multiplicity
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(str::to_owned);
                let j_hz: Vec<f64> = sig
                    .js
                    .iter()
                    .filter_map(|j| j.coupling.filter(|v| v.is_finite() && *v > 0.0))
                    .collect();
                if label.is_some() || !j_hz.is_empty() {
                    multiplets.push(NmriumMultiplet {
                        ppm: delta,
                        label,
                        j_hz,
                    });
                }
            }
        }
    }
    (integrals, multiplets)
}

fn filter_shift_value(val: Option<&Value>) -> Option<f64> {
    let v = val?;
    val_f64(v).or_else(|| v.get("shift").and_then(val_f64))
}

fn apply_nmrium_filters(
    name: &str,
    filters: &[NmriumFilter],
    dataset: &mut Dataset,
    notes: &mut Vec<String>,
) {
    let mut unapplied: Vec<String> = Vec::new();
    for f in filters {
        if !f.flag.unwrap_or(true) {
            continue;
        }
        match f.name.as_str() {
            "shiftX" | "shift2DX" => {
                if let Some(shift) = filter_shift_value(f.value.as_ref())
                    && let Some(ax) = dataset.axes.get_mut(0)
                {
                    ax.center_ppm += shift;
                }
            }
            "shift2DY" => {
                if let Some(shift) = filter_shift_value(f.value.as_ref())
                    && let Some(ax) = dataset.axes.get_mut(1)
                {
                    ax.center_ppm += shift;
                }
            }
            other => {
                if !unapplied.iter().any(|s| s == other) {
                    unapplied.push(other.to_owned());
                }
            }
        }
    }
    if !unapplied.is_empty() {
        let msg = format!(
            "NMRium filter(s) not re-applied on {name}: {} (verify phase/baseline/processing)",
            unapplied.join(", ")
        );
        dataset.warnings.push(msg.clone());
        notes.push(msg);
    }
}

fn parse_1d_spectrum(
    name: String,
    spec: &NmriumSpecEntry,
    data_obj: &NmriumSpecData,
    saw_dia_ids: &mut bool,
    notes: &mut Vec<String>,
) -> Result<NmriumSpectrum> {
    let info = &spec.info;
    let meta = spec.meta.as_ref();
    let x = data_obj.x.as_ref().ok_or("Missing 1D data.x in .nmrium")?;
    let re = match data_obj.re.as_ref() {
        Some(ReOrPlane::Vec1D(v)) => v,
        _ => return Err("Missing 1D data.re in .nmrium".into()),
    };
    if x.len() < 2 || x.len() > MAX_1D_POINTS || x.len() != re.len() {
        return Err("Mismatched or invalid 1D data.x and data.re in .nmrium.".into());
    }
    if x.iter().any(|v| !v.is_finite()) || re.iter().any(|v| !v.is_finite()) {
        return Err("Non-finite sample in 1D .nmrium spectrum.".into());
    }
    let im = if let Some(v) = data_obj.im.as_ref() {
        if v.len() == re.len() && v.iter().all(|s| s.is_finite()) {
            Some(v.as_slice())
        } else {
            None
        }
    } else {
        None
    };

    let nuclei = extract_nuclei(info, 1);
    let freqs = extract_freqs(info, 1);
    let freq_mhz = *freqs
        .first()
        .ok_or("Missing originFrequency / baseFrequency for 1D NMRium spectrum.")?;

    let is_fid = info.is_fid.unwrap_or(false) && !info.is_ft.unwrap_or(false);
    let mut warnings = Vec::new();
    let n = x.len();

    let (axis, samples, processed) = if is_fid {
        let Some(im_slice) = im else {
            return Err(
                "1D FID in .nmrium is missing its imaginary channel (real-only FIDs produce mirrored spectra)."
                    .into(),
            );
        };
        let span = x[n - 1] - x[0];
        if !span.is_finite() || span <= 0.0 {
            return Err("Invalid 1D FID time axis in .nmrium.".into());
        }
        let dt = span / (n - 1) as f64;
        let width_hz = 1.0 / dt;
        let offset_hz = info
            .frequency_offset
            .filter(|v| v.is_finite())
            .or_else(|| meta_num(meta, &["O1"]))
            .unwrap_or(0.0);
        let center_ppm = offset_hz / freq_mhz;
        let delay = info
            .digital_filter
            .or(info.group_delay)
            .filter(|d| d.is_finite() && *d >= 0.0)
            .unwrap_or(0.0);
        let samples: Vec<C> = (0..n).map(|i| C::new(re[i], im_slice[i])).collect();
        // NMRium keeps Bruker complex FIDs unmodified (forward FFT -> ascending ppm).
        // ReNMR labels FFT bins descending, so `conjugate: !info.reverse` aligns both conventions.
        let conjugate = !info.reverse.unwrap_or(false);
        (
            Axis {
                nucleus: nuclei[0].clone(),
                points: n,
                width_hz,
                frequency_mhz: freq_mhz,
                center_ppm,
                delay,
                mode: Mode::Direct,
                conjugate,
            },
            samples,
            false,
        )
    } else {
        let ascending = x[0] < x[n - 1];
        let hi_ppm = x[0].max(x[n - 1]);
        let lo_ppm = x[0].min(x[n - 1]);
        let expected_step = (x[n - 1] - x[0]) / (n - 1) as f64;
        if expected_step.abs() <= 1e-12 {
            return Err("Degenerate 1D ppm axis in .nmrium.".into());
        }
        let stride = (n / 128).max(1);
        let mut prev = x[0];
        let mut non_uniform = false;
        for idx in (stride..n).step_by(stride) {
            let cur = x[idx];
            if (ascending && cur < prev) || (!ascending && cur > prev) {
                return Err("Non-monotonic 1D ppm axis in .nmrium.".into());
            }
            let local_step = (cur - prev) / stride as f64;
            if ((local_step - expected_step) / expected_step).abs() > 0.05 {
                non_uniform = true;
            }
            prev = cur;
        }
        if non_uniform {
            warnings.push(
                "NMRium 1D x-axis spacing varies slightly; imported onto an even ppm grid."
                    .to_owned(),
            );
        }
        let axis = axis_from_range(nuclei[0].clone(), n, hi_ppm, lo_ppm, freq_mhz)?;
        let mut samples = Vec::with_capacity(n);
        if ascending {
            for i in (0..n).rev() {
                samples.push(C::new(re[i], im.map_or(0.0, |v| v[i])));
            }
        } else {
            for i in 0..n {
                samples.push(C::new(re[i], im.map_or(0.0, |v| v[i])));
            }
        }
        (axis, samples, true)
    };

    let experiment = info
        .pulse_sequence
        .as_deref()
        .or(info.experiment.as_deref())
        .or_else(|| meta_str(meta, &["PULPROG", "pulseSequence"]))
        .unwrap_or("")
        .trim()
        .to_owned();
    let solvent = info
        .solvent
        .as_deref()
        .or_else(|| meta_str(meta, &["SOLVENT", "solvent"]))
        .unwrap_or("")
        .trim()
        .to_owned();
    let scans = info
        .number_of_scans
        .as_ref()
        .and_then(val_f64)
        .or_else(|| meta_num(meta, &["NS"]))
        .and_then(|v| (v >= 1.0 && v <= u32::MAX as f64).then_some(v.round() as u32));
    let receiver_gain = info
        .receiver_gain
        .as_ref()
        .and_then(val_f64)
        .or_else(|| meta_num(meta, &["RG"]))
        .filter(|&v| v > 0.0);
    let relaxation_delay_s = extract_d1(info, meta);
    let (integrals, multiplets) = parse_1d_annotations(spec, saw_dia_ids);

    let mut dataset = Dataset {
        vendor: "NMRium".into(),
        experiment,
        solvent,
        scans,
        receiver_gain,
        relaxation_delay_s,
        proton_irradiation: None,
        array_step: None,
        axes: vec![axis],
        data: samples,
        processed,
        assumed_tms_ppm: None,
        mixed_sign: None,
        warnings,
    };
    apply_nmrium_filters(&name, &spec.filters, &mut dataset, notes);

    Ok(NmriumSpectrum {
        name,
        dataset,
        integrals,
        multiplets,
    })
}

fn parse_2d_spectrum(
    name: String,
    spec: &NmriumSpecEntry,
    data_obj: &NmriumSpecData,
    notes: &mut Vec<String>,
) -> Result<NmriumSpectrum> {
    let info = &spec.info;
    let meta = spec.meta.as_ref();
    let is_fid = info.is_fid.unwrap_or(false) && !info.is_ft.unwrap_or(false);
    if is_fid {
        return Err(
            "2D raw FID inside .nmrium JSON is not supported (export processed 2D or bundle raw vendor files)."
                .into(),
        );
    }

    let (z_rows, min_x, max_x, min_y, max_y) = if let Some(rr) = &data_obj.rr {
        (&rr.z, rr.min_x, rr.max_x, rr.min_y, rr.max_y)
    } else if let Some(ReOrPlane::Plane2D(re)) = &data_obj.re {
        (&re.z, re.min_x, re.max_x, re.min_y, re.max_y)
    } else if let Some(z) = &data_obj.z {
        (
            z,
            data_obj.min_x.ok_or("Missing 2D minX in .nmrium")?,
            data_obj.max_x.ok_or("Missing 2D maxX in .nmrium")?,
            data_obj.min_y.ok_or("Missing 2D minY in .nmrium")?,
            data_obj.max_y.ok_or("Missing 2D maxY in .nmrium")?,
        )
    } else {
        return Err("Missing 2D processed plane (data.rr) in .nmrium.".into());
    };

    let ny = z_rows.len();
    if ny < 2 {
        return Err("2D NMRium matrix must have at least 2 rows.".into());
    }
    let nx = z_rows[0].len();
    if nx < 2 || nx.saturating_mul(ny) > MAX_2D_POINTS {
        return Err("Invalid or oversized 2D NMRium matrix.".into());
    }
    for row in z_rows {
        if row.len() != nx || row.iter().any(|v| !v.is_finite()) {
            return Err("Jagged or non-finite 2D matrix rows in .nmrium.".into());
        }
    }

    let nuclei = extract_nuclei(info, 2);
    let freqs = extract_freqs(info, 2);
    if freqs.len() < 2 {
        return Err("Missing 2D originFrequency / baseFrequency pair in .nmrium.".into());
    }
    let axis_x = axis_from_range(
        nuclei[0].clone(),
        nx,
        max_x.max(min_x),
        max_x.min(min_x),
        freqs[0],
    )?;
    let axis_y = axis_from_range(
        nuclei[1].clone(),
        ny,
        max_y.max(min_y),
        max_y.min(min_y),
        freqs[1],
    )?;

    let flip_x = min_x < max_x;
    let flip_y = min_y < max_y;
    let mut samples = Vec::with_capacity(nx * ny);
    for r_out in 0..ny {
        let r_src = if flip_y { ny - 1 - r_out } else { r_out };
        let row = &z_rows[r_src];
        if flip_x {
            for &val in row.iter().rev() {
                samples.push(C::new(val, 0.0));
            }
        } else {
            for &val in row {
                samples.push(C::new(val, 0.0));
            }
        }
    }

    let experiment = info
        .pulse_sequence
        .as_deref()
        .or(info.experiment.as_deref())
        .or_else(|| meta_str(meta, &["PULPROG", "pulseSequence"]))
        .unwrap_or("")
        .trim()
        .to_owned();
    let solvent = info
        .solvent
        .as_deref()
        .or_else(|| meta_str(meta, &["SOLVENT", "solvent"]))
        .unwrap_or("")
        .trim()
        .to_owned();
    let scans = info
        .number_of_scans
        .as_ref()
        .and_then(val_f64)
        .or_else(|| meta_num(meta, &["NS"]))
        .and_then(|v| (v >= 1.0 && v <= u32::MAX as f64).then_some(v.round() as u32));
    let receiver_gain = info
        .receiver_gain
        .as_ref()
        .and_then(val_f64)
        .or_else(|| meta_num(meta, &["RG"]))
        .filter(|&v| v > 0.0);

    let mut dataset = Dataset {
        vendor: "NMRium".into(),
        experiment,
        solvent,
        scans,
        receiver_gain,
        relaxation_delay_s: extract_d1(info, meta),
        proton_irradiation: None,
        array_step: None,
        axes: vec![axis_x, axis_y],
        data: samples,
        processed: true,
        assumed_tms_ppm: None,
        mixed_sign: None,
        warnings: Vec::new(),
    };
    apply_nmrium_filters(&name, &spec.filters, &mut dataset, notes);

    Ok(NmriumSpectrum {
        name,
        dataset,
        integrals: Vec::new(),
        multiplets: Vec::new(),
    })
}

fn match_bundled_for_spec(
    spec: &NmriumSpecEntry,
    bundled: &[(String, Vec<u8>)],
    used: &mut HashSet<usize>,
) -> Vec<(String, Vec<u8>)> {
    let Some(src) = &spec.source else {
        return Vec::new();
    };
    let mut prefixes: Vec<String> = Vec::new();
    if let Some(sel) = &src.selector {
        if let Some(root) = &sel.root {
            let clean = root.trim().trim_matches('/').replace('\\', "/");
            if !clean.is_empty() {
                prefixes.push(clean);
            }
        }
        for f in &sel.files {
            let clean = f.trim().trim_matches('/').replace('\\', "/");
            if !clean.is_empty() {
                prefixes.push(clean);
            }
        }
    }
    for f in &src.files {
        let clean = f.trim().trim_matches('/').replace('\\', "/");
        if !clean.is_empty() {
            prefixes.push(clean);
        }
    }
    for s in [&src.jcamp_url, &src.original_name].into_iter().flatten() {
        let clean = s
            .trim()
            .trim_start_matches("./")
            .trim_matches('/')
            .replace('\\', "/");
        if !clean.is_empty() {
            prefixes.push(clean);
        }
    }
    if prefixes.is_empty() {
        return Vec::new();
    }

    let mut matched = Vec::new();
    for (idx, (path, bytes)) in bundled.iter().enumerate() {
        if used.contains(&idx) {
            continue;
        }
        let norm = path.trim_matches('/');
        let hit = prefixes.iter().any(|p| {
            norm == p
                || norm.starts_with(&format!("{p}/"))
                || norm.ends_with(&format!("/{p}"))
                || norm.contains(&format!("/{p}/"))
        });
        if hit {
            used.insert(idx);
            matched.push((path.clone(), bytes.clone()));
        }
    }
    matched
}

fn parse_json(
    text: &str,
    bundled: &[(String, Vec<u8>)],
    mut notes: Vec<String>,
) -> Result<NmriumWorkspace> {
    let root: NmriumRoot =
        serde_json::from_str(text).map_err(|e| format!("Invalid .nmrium JSON: {e}"))?;
    let (raw_spectra, raw_molecules) = match root.data {
        Some(d) if !d.spectra.is_empty() || !d.molecules.is_empty() => (d.spectra, d.molecules),
        _ => (root.spectra, root.molecules),
    };

    let mut molfile: Option<String> = None;
    let mut total_mols = 0usize;
    for m in &raw_molecules {
        let Some(mf) = m
            .molfile
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        else {
            continue;
        };
        total_mols += 1;
        if molfile.is_none() {
            match structure::parse_unlaid(mf) {
                Ok(_) => molfile = Some(mf.to_owned()),
                Err(e) => notes.push(format!("Skipped .nmrium molecule #{total_mols}: {e}")),
            }
        }
    }
    if total_mols > 1 && molfile.is_some() {
        notes.push(format!("Loaded structure 1 of {total_mols} from .nmrium"));
    }

    let mut spectra = Vec::new();
    let mut used_bundled: HashSet<usize> = HashSet::new();
    let mut skipped_no_data = 0usize;
    let mut saw_peaks = false;
    let mut saw_zones = false;
    let mut saw_dia_ids = false;

    for (idx, spec) in raw_spectra.iter().enumerate() {
        if spec.peaks.as_ref().is_some_and(|p| !p.values.is_empty()) {
            saw_peaks = true;
        }
        if spec.zones.as_ref().is_some_and(|z| !z.values.is_empty()) {
            saw_zones = true;
        }
        let name = spec
            .display
            .as_ref()
            .and_then(|d| d.name.as_deref())
            .or(spec.name.as_deref())
            .or(spec.id.as_deref())
            .or(spec.info.name.as_deref())
            .or(spec.info.experiment.as_deref())
            .or(spec.info.pulse_sequence.as_deref())
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map_or_else(|| format!("Spectrum {}", idx + 1), str::to_owned);

        // 1. Try inline spectral data if present
        if let Some(data_obj) = &spec.data {
            let dim = spec.info.dimension.unwrap_or_else(|| {
                if data_obj.rr.is_some()
                    || data_obj.z.is_some()
                    || matches!(data_obj.re, Some(ReOrPlane::Plane2D(_)))
                {
                    2
                } else {
                    1
                }
            });
            let has_1d = dim == 1
                && data_obj.x.is_some()
                && matches!(data_obj.re, Some(ReOrPlane::Vec1D(_)));
            let has_2d = dim == 2
                && (data_obj.rr.is_some()
                    || data_obj.z.is_some()
                    || matches!(data_obj.re, Some(ReOrPlane::Plane2D(_))));
            if has_1d {
                match parse_1d_spectrum(name.clone(), spec, data_obj, &mut saw_dia_ids, &mut notes)
                {
                    Ok(s) => {
                        spectra.push(s);
                        continue;
                    }
                    Err(e) => {
                        notes.push(format!("Skipped {name}: {e}"));
                        continue;
                    }
                }
            } else if has_2d {
                match parse_2d_spectrum(name.clone(), spec, data_obj, &mut notes) {
                    Ok(s) => {
                        spectra.push(s);
                        continue;
                    }
                    Err(e) => {
                        notes.push(format!("Skipped {name}: {e}"));
                        continue;
                    }
                }
            }
        }

        // 2. Otherwise match bundled raw vendor files inside `.nmrium.zip` via `source.selector.root`
        if !bundled.is_empty() {
            let matched = match_bundled_for_spec(spec, bundled, &mut used_bundled);
            if !matched.is_empty() {
                let (integrals, multiplets) = parse_1d_annotations(spec, &mut saw_dia_ids);
                let mut attached = false;
                for (raw_name, res) in crate::import(&matched) {
                    match res {
                        Ok(mut ds) => {
                            let label = if name.starts_with("Spectrum ") && !raw_name.is_empty() {
                                raw_name
                            } else {
                                name.clone()
                            };
                            apply_nmrium_filters(&label, &spec.filters, &mut ds, &mut notes);
                            let (ints, mults) = if !attached && ds.axes.len() == 1 {
                                attached = true;
                                (integrals.clone(), multiplets.clone())
                            } else {
                                (Vec::new(), Vec::new())
                            };
                            spectra.push(NmriumSpectrum {
                                name: label,
                                dataset: ds,
                                integrals: ints,
                                multiplets: mults,
                            });
                        }
                        Err(e) => notes.push(format!("Skipped bundled {raw_name}: {e}")),
                    }
                }
                continue;
            }
        }

        skipped_no_data += 1;
    }

    // 3. Any remaining unconsumed bundled vendor files (e.g. legacy ZIP without `selector.root`)
    if !bundled.is_empty() && used_bundled.len() < bundled.len() {
        let remaining: Vec<(String, Vec<u8>)> = bundled
            .iter()
            .enumerate()
            .filter(|(i, _)| !used_bundled.contains(i))
            .map(|(_, pair)| pair.clone())
            .collect();
        if !remaining.is_empty() && spectra.is_empty() {
            for (raw_name, res) in crate::import(&remaining) {
                match res {
                    Ok(ds) => spectra.push(NmriumSpectrum {
                        name: if raw_name.is_empty() {
                            "NMRium spectrum".to_owned()
                        } else {
                            raw_name
                        },
                        dataset: ds,
                        integrals: Vec::new(),
                        multiplets: Vec::new(),
                    }),
                    Err(e) => notes.push(format!("Skipped bundled {raw_name}: {e}")),
                }
            }
            if !spectra.is_empty() && skipped_no_data > 0 {
                notes.push(
                    "Imported bundled raw files from .nmrium archive (unmatched spectrum annotations omitted)"
                        .to_owned(),
                );
                skipped_no_data = 0;
            }
        }
    }

    if skipped_no_data > 0 {
        notes.push(format!(
            "{skipped_no_data} external/unexpanded spectrum entr{} without inline or bundled data skipped",
            if skipped_no_data == 1 { "y" } else { "ies" }
        ));
    }
    let mut omitted = Vec::new();
    if saw_peaks {
        omitted.push("peaks");
    }
    if saw_zones {
        omitted.push("2D zones");
    }
    if saw_dia_ids {
        omitted.push("diaID assignments");
    }
    if !omitted.is_empty() {
        notes.push(format!("NMRium {} are not imported", omitted.join(", ")));
    }

    if spectra.is_empty() {
        return Err(if notes.is_empty() {
            "No supported spectra found in .nmrium file.".into()
        } else {
            format!(
                "No supported spectra found in .nmrium file: {}",
                notes.join(" · ")
            )
        });
    }

    Ok(NmriumWorkspace {
        spectra,
        molfile,
        notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;
    use std::io::Write;

    #[test]
    fn parses_plain_json_nmrium_with_filters_relaxation_time_2d_fid_rejection_and_v3000() {
        let v3000 = "\n  ReNMR\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 3 2 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.0 0.0 0.0 0\nM  V30 2 C 1.5 0.0 0.0 0\nM  V30 3 O 2.25 1.2 0.0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 1 2 3\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
        let payload = serde_json::json!({
            "version": 4,
            "data": {
                "molecules": [{ "molfile": v3000 }],
                "spectra": [
                    {
                        "display": { "name": "Ethanol 1H" },
                        "info": {
                            "dimension": 1,
                            "nucleus": "1H",
                            "originFrequency": 500.0,
                            "isFid": false,
                            "isFt": true,
                            "solvent": "CDCl3",
                            "pulseSequence": "zg30",
                            "numberOfScans": 16,
                            "relaxationTime": 5.0
                        },
                        "meta": {
                            "D": "(0..63)\n0 15.0 0 0"
                        },
                        "filters": [
                            { "name": "shiftX", "flag": true, "value": { "shift": 0.25 } },
                            { "name": "phaseCorrection", "flag": true, "value": { "ph0": 12.0 } },
                            { "name": "baselineCorrection", "flag": false }
                        ],
                        "data": {
                            "x": [0.0, 2.0, 4.0, 6.0, 8.0],
                            "re": [1.0, 2.0, 10.0, 3.0, 0.5]
                        },
                        "integrals": {
                            "values": [{ "from": 3.75, "to": 4.75, "integral": 2.0 }]
                        },
                        "ranges": {
                            "values": [
                                {
                                    "from": 3.75, "to": 4.75,
                                    "kind": "signal",
                                    "signals": [{
                                        "delta": 4.25,
                                        "multiplicity": "q",
                                        "kind": "signal",
                                        "js": [{ "coupling": 7.1 }],
                                        "diaIDs": ["eF@Hp@"]
                                    }]
                                },
                                {
                                    "from": 7.20, "to": 7.32,
                                    "kind": "solvent",
                                    "signals": [{ "delta": 7.26, "multiplicity": "s", "kind": "solvent" }]
                                }
                            ]
                        }
                    },
                    {
                        "display": { "name": "HSQC 2D processed" },
                        "info": {
                            "dimension": 2,
                            "nucleus": ["1H", "13C"],
                            "originFrequency": [500.0, 125.77],
                            "isFid": false,
                            "isFt": true,
                            "solvent": "CDCl3",
                            "pulseSequence": "hsqcedetgp"
                        },
                        "filters": [
                            { "name": "shift2DX", "flag": true, "value": { "shift": 0.1 } },
                            { "name": "shift2DY", "flag": true, "value": { "shift": -1.0 } }
                        ],
                        "data": {
                            "rr": {
                                "minX": 0.0, "maxX": 10.0,
                                "minY": 0.0, "maxY": 100.0,
                                "z": [
                                    [1.0, 2.0, 3.0],
                                    [4.0, 5.0, 6.0]
                                ]
                            }
                        }
                    },
                    {
                        "display": { "name": "Raw 2D FID" },
                        "info": {
                            "dimension": 2,
                            "nucleus": ["1H", "13C"],
                            "originFrequency": [500.0, 125.77],
                            "isFid": true,
                            "isFt": false
                        },
                        "data": {
                            "re": {
                                "minX": 0.0, "maxX": 1.0,
                                "minY": 0.0, "maxY": 0.1,
                                "z": [[1.0, 2.0], [3.0, 4.0]]
                            }
                        }
                    }
                ]
            }
        });
        let bytes = serde_json::to_vec(&payload).unwrap();
        assert!(is_nmrium(&bytes));
        let ws = read(&bytes).expect("parse .nmrium JSON");
        assert!(ws.molfile.is_some());
        // 2D FID must be skipped cleanly (B2) -> only 2 processed spectra kept
        assert_eq!(ws.spectra.len(), 2);
        assert!(ws.notes.iter().any(|n| n.contains("2D raw FID")));

        // Verify shiftX (+0.25 ppm) was applied, relaxationTime = 5.0 read (I5),
        // solvent range skipped, and unapplied enabled phaseCorrection warned (B3)
        let s1 = &ws.spectra[0];
        assert_eq!(s1.dataset.relaxation_delay_s, Some(5.0));
        assert!((s1.dataset.axes[0].ppm(0) - 8.25).abs() < 1e-9);
        assert!((s1.dataset.axes[0].ppm(4) - 0.25).abs() < 1e-9);
        assert_eq!(s1.multiplets.len(), 1);
        assert!(
            s1.dataset
                .warnings
                .iter()
                .any(|w| w.contains("phaseCorrection") && !w.contains("baselineCorrection"))
        );
        assert!(ws.notes.iter().any(|n| n.contains("diaID assignments")));

        // Verify 2D shift2DX (+0.1) & shift2DY (-1.0) applied and orientation flipped
        let s2 = &ws.spectra[1];
        assert!((s2.dataset.axes[0].ppm(0) - 10.1).abs() < 1e-9);
        assert!((s2.dataset.axes[1].ppm(0) - 99.0).abs() < 1e-9);
        assert_eq!(s2.dataset.data[0].re, 6.0);
        assert_eq!(s2.dataset.data[5].re, 1.0);
    }

    #[test]
    fn inline_1d_fid_conjugation_places_off_center_line_at_correct_ppm() {
        // Generate a complex 1D FID with a single peak at +2.0 ppm above carrier (carrier = 5.0 ppm -> 7.0 ppm).
        // Bruker/NMRium positive frequency offset in ascending FFT uses exp(+i * 2*pi * f * t).
        let n = 1024usize;
        let sf = 500.0;
        let sw_hz = 5000.0; // 10 ppm sweep (0..10 ppm around carrier 5.0 ppm)
        let dt = 1.0 / sw_hz;
        let offset_hz = 2.0 * sf; // +1000 Hz -> +2.0 ppm -> 7.0 ppm
        let x: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
        let mut re = Vec::with_capacity(n);
        let mut im = Vec::with_capacity(n);
        for &t in &x {
            let env = (-15.0 * t).exp();
            let ph = TAU * offset_hz * t;
            re.push(env * ph.cos());
            im.push(env * ph.sin());
        }
        let payload = serde_json::json!({
            "version": 4,
            "data": {
                "spectra": [{
                    "display": { "name": "Off-center FID" },
                    "info": {
                        "dimension": 1,
                        "nucleus": "1H",
                        "originFrequency": sf,
                        "frequencyOffset": 5.0 * sf,
                        "isFid": true,
                        "isFt": false,
                        "reverse": false
                    },
                    "meta": { "D": "(0..63)\n0 12.5 0 0" },
                    "data": { "x": x, "re": re, "im": im }
                }]
            }
        });
        let bytes = serde_json::to_vec(&payload).unwrap();
        let ws = read(&bytes).expect("read 1D FID .nmrium");
        let ds = &ws.spectra[0].dataset;
        assert!(!ds.processed);
        assert!(ds.axes[0].conjugate);
        assert_eq!(ds.relaxation_delay_s, Some(12.5));

        let proc_ds = crate::process::process(
            ds,
            &crate::process::Options {
                auto_reference: false,
                baseline: false,
                ..Default::default()
            },
        )
        .expect("process 1D FID");
        let (max_i, _) = proc_ds
            .data
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.re.total_cmp(&b.1.re))
            .unwrap();
        let peak_ppm = proc_ds.axes[0].ppm(max_i);
        assert!(
            (peak_ppm - 7.0).abs() < 0.05,
            "Expected off-center FID peak near +7.0 ppm (not mirrored 3.0 ppm), got {peak_ppm:.3}"
        );
    }

    #[test]
    fn current_nmrium_zip_archive_with_state_json_and_bundled_vendor_data_imports_cleanly() {
        // Real `@zakodium/nmrium-core` `.nmrium.zip` layout:
        // META-INF/NMRIUM_ARCHIVE + state.json + data/<uuid>/spectrum.jdx
        let jdx = "##TITLE=Bundled\n##JCAMP-DX=5.00\n##DATA TYPE=NMR SPECTRUM\n##DATA CLASS=XYDATA\n\
##.OBSERVE NUCLEUS=^1H\n##.OBSERVE FREQUENCY=500.0\n##.SHIFT REFERENCE=INTERNAL, TMS, 1, 10.0\n\
##XUNITS=HZ\n##YUNITS=ARBITRARY UNITS\n##FIRSTX=5000.0\n##LASTX=0.0\n##NPOINTS=4\n\
##XFACTOR=1.0\n##YFACTOR=1.0\n##XYDATA=(X++(Y..Y))\n5000.0 10 100 50 10\n##END=\n";
        let state = serde_json::json!({
            "version": 5,
            "data": {
                "molecules": [],
                "spectra": [{
                    "display": { "name": "Bundled 1H" },
                    "source": {
                        "selector": { "root": "data/spec-001", "files": ["spectrum.jdx"] }
                    },
                    "filters": [{ "name": "shiftX", "flag": true, "value": { "shift": 0.5 } }],
                    "integrals": {
                        "values": [{ "from": 6.0, "to": 8.0, "integral": 1.0 }]
                    }
                }]
            }
        });
        let mut zip_buf = Vec::new();
        {
            let mut zw = zip::ZipWriter::new(Cursor::new(&mut zip_buf));
            let opt = zip::write::SimpleFileOptions::default();
            zw.start_file("META-INF/NMRIUM_ARCHIVE", opt).unwrap();
            zw.write_all(b"1").unwrap();
            zw.start_file("state.json", opt).unwrap();
            zw.write_all(&serde_json::to_vec(&state).unwrap()).unwrap();
            zw.start_file("data/spec-001/spectrum.jdx", opt).unwrap();
            zw.write_all(jdx.as_bytes()).unwrap();
            zw.finish().unwrap();
        }
        assert!(is_nmrium(&zip_buf));
        let ws = read(&zip_buf).expect("parse .nmrium.zip");
        assert_eq!(ws.spectra.len(), 1);
        assert_eq!(ws.spectra[0].name, "Bundled 1H");
        assert_eq!(ws.spectra[0].integrals.len(), 1);
        // shiftX (+0.5) applied to bundled JCAMP spectrum (10.0 -> 10.5 ppm)
        assert!((ws.spectra[0].dataset.axes[0].ppm(0) - 10.5).abs() < 1e-6);

        // A generic vendor ZIP containing a nested `.nmrium` alongside raw `acqus`/`fid`
        // must NOT be hijacked by `is_nmrium` (I3).
        let mut vendor_zip = Vec::new();
        {
            let mut zw = zip::ZipWriter::new(Cursor::new(&mut vendor_zip));
            let opt = zip::write::SimpleFileOptions::default();
            zw.start_file("sample/1/acqus", opt).unwrap();
            zw.write_all(b"##TITLE=test").unwrap();
            zw.start_file("sample/notes/old.nmrium", opt).unwrap();
            zw.write_all(b"{\"spectra\":[]}").unwrap();
            zw.finish().unwrap();
        }
        assert!(!is_nmrium(&vendor_zip));
    }
}
