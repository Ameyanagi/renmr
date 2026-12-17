//! Versioned `.renmr` study archive container (DEFLATE ZIP).
//!
//! Stores a JSON manifest alongside compact binary IEEE-754 complex sample
//! streams so multi-experiment studies round-trip without precision loss or
//! excessive memory copies.
use crate::{Axis, C, Dataset, LIMIT, Mode, Result, varian::ArrayStep};
use serde::{Deserialize, Serialize};
use std::io::{Cursor, Read, Seek, Write};
use zip::{CompressionMethod, ZipArchive, ZipWriter, write::SimpleFileOptions};

pub const FORMAT: &str = "renmr-study";
pub const VERSION: u32 = 1;

const MAX_DATASETS: usize = 1024;
const MAX_MANIFEST_BYTES: u64 = 16 * 1024 * 1024;
const MAX_META_BYTES: u64 = 1024 * 1024;
/// Raw complex sample budget across the entire study (16 bytes per sample).
const MAX_TOTAL_SAMPLE_BYTES: u64 = LIMIT;
const CHUNK_SAMPLES: usize = 4096;

#[derive(Serialize, Deserialize)]
struct SavedArrayStep {
    number: usize,
    total: usize,
    parameter: String,
    value: f64,
    unit: String,
}

#[derive(Serialize, Deserialize)]
struct DatasetMeta {
    vendor: String,
    experiment: String,
    solvent: String,
    scans: Option<u32>,
    receiver_gain: Option<f64>,
    #[serde(default)]
    relaxation_delay_s: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    proton_irradiation: Option<crate::ProtonIrradiation>,
    array_step: Option<SavedArrayStep>,
    axes: Vec<Axis>,
    samples: usize,
    processed: bool,
    assumed_tms_ppm: Option<f64>,
    mixed_sign: Option<bool>,
    warnings: Vec<String>,
}

fn static_unit(unit: &str) -> Result<&'static str> {
    match unit {
        "" => Ok(""),
        "s" => Ok("s"),
        "ms" => Ok("ms"),
        "us" => Ok("us"),
        "Hz" => Ok("Hz"),
        "ppm" => Ok("ppm"),
        "°C" => Ok("°C"),
        "K" => Ok("K"),
        "dB" => Ok("dB"),
        other => Err(format!("Unsupported array parameter unit '{other}'.")),
    }
}

fn validate_axes_and_samples(
    axes: &[Axis],
    processed: bool,
    samples: usize,
    label: usize,
) -> Result<()> {
    if !(1..=2).contains(&axes.len()) {
        return Err(format!("Unsupported dimensions in experiment {label}."));
    }
    for axis in axes {
        if axis.points < 2
            || !axis.width_hz.is_finite()
            || axis.width_hz <= 0.0
            || !axis.frequency_mhz.is_finite()
            || axis.frequency_mhz <= 0.0
            || !axis.center_ppm.is_finite()
            || !axis.delay.is_finite()
            || !axis.step_ppm().is_finite()
            || axis.step_ppm() <= 0.0
        {
            return Err(format!("Invalid axis parameters in experiment {label}."));
        }
    }
    let paired = !processed
        && axes.len() == 2
        && matches!(
            axes[1].mode,
            Mode::States | Mode::StatesTppi | Mode::EchoAntiecho
        );
    let increments = axes.get(1).map_or(1, |a| a.points);
    let rows = increments
        .checked_mul(if paired { 2 } else { 1 })
        .ok_or_else(|| format!("Sample dimensions overflow in experiment {label}."))?;
    if axes[0].points.checked_mul(rows) != Some(samples) {
        return Err(format!(
            "Sample count does not match axis dimensions in experiment {label}."
        ));
    }
    Ok(())
}

/// Write a `.renmr` ZIP archive containing `manifest.json` and one metadata +
/// binary complex stream pair per raw `Dataset`.
pub fn write_archive(manifest_json: &[u8], datasets: &[&Dataset]) -> Result<Vec<u8>> {
    if datasets.is_empty() {
        return Err("Study has no experiments to save.".into());
    }
    if datasets.len() > MAX_DATASETS {
        return Err(format!(
            "Study exceeds maximum of {MAX_DATASETS} experiments."
        ));
    }
    if manifest_json.len() as u64 > MAX_MANIFEST_BYTES {
        return Err("Study manifest exceeds safety size limit.".into());
    }
    let mut total_sample_bytes = 0_u64;
    for (i, ds) in datasets.iter().enumerate() {
        let bytes = (ds.data.len() as u64)
            .checked_mul(16)
            .ok_or_else(|| format!("Experiment {} exceeds sample size limit.", i + 1))?;
        total_sample_bytes = total_sample_bytes
            .checked_add(bytes)
            .filter(|&sum| sum <= MAX_TOTAL_SAMPLE_BYTES)
            .ok_or("Study exceeds 512 MiB raw sample limit.")?;
    }

    let mut cursor = Cursor::new(Vec::new());
    {
        let mut zip = ZipWriter::new(&mut cursor);
        let opts = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
        zip.start_file("manifest.json", opts)
            .map_err(|e| format!("Could not write study manifest: {e}"))?;
        zip.write_all(manifest_json)
            .map_err(|e| format!("Could not write study manifest: {e}"))?;

        let mut buf = Vec::with_capacity(CHUNK_SAMPLES * 16);
        for (i, ds) in datasets.iter().enumerate() {
            let meta = DatasetMeta {
                vendor: ds.vendor.clone(),
                experiment: ds.experiment.clone(),
                solvent: ds.solvent.clone(),
                scans: ds.scans,
                receiver_gain: ds.receiver_gain,
                relaxation_delay_s: ds.relaxation_delay_s,
                proton_irradiation: ds.proton_irradiation,
                array_step: ds.array_step.as_ref().map(|s| SavedArrayStep {
                    number: s.number,
                    total: s.total,
                    parameter: s.parameter.clone(),
                    value: s.value,
                    unit: s.unit.to_owned(),
                }),
                axes: ds.axes.clone(),
                samples: ds.data.len(),
                processed: ds.processed,
                assumed_tms_ppm: ds.assumed_tms_ppm,
                mixed_sign: ds.mixed_sign,
                warnings: ds.warnings.clone(),
            };
            let meta_bytes = serde_json::to_vec(&meta)
                .map_err(|e| format!("Could not encode spectrum metadata: {e}"))?;
            zip.start_file(format!("spectra/{i}.meta.json"), opts)
                .map_err(|e| format!("Could not write spectrum metadata: {e}"))?;
            zip.write_all(&meta_bytes)
                .map_err(|e| format!("Could not write spectrum metadata: {e}"))?;

            zip.start_file(format!("spectra/{i}.f64le"), opts)
                .map_err(|e| format!("Could not write spectrum samples: {e}"))?;
            for chunk in ds.data.chunks(CHUNK_SAMPLES) {
                buf.clear();
                for z in chunk {
                    buf.extend_from_slice(&z.re.to_le_bytes());
                    buf.extend_from_slice(&z.im.to_le_bytes());
                }
                zip.write_all(&buf)
                    .map_err(|e| format!("Could not write spectrum samples: {e}"))?;
            }
        }
        zip.finish()
            .map_err(|e| format!("Could not finalize study archive: {e}"))?;
    }
    Ok(cursor.into_inner())
}

fn read_bounded<R: Read>(mut reader: R, limit: u64, label: &str) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    let mut handle = (&mut reader).take(limit + 1);
    handle
        .read_to_end(&mut out)
        .map_err(|e| format!("Could not read {label}: {e}"))?;
    if out.len() as u64 > limit {
        return Err(format!("{label} exceeds safety size limit."));
    }
    Ok(out)
}

/// Read only `manifest.json` from a `.renmr` archive so callers can validate
/// `format` and `version` before decoding any binary sample streams.
pub fn read_manifest(bytes: &[u8]) -> Result<Vec<u8>> {
    let mut archive =
        ZipArchive::new(Cursor::new(bytes)).map_err(|e| format!("Invalid .renmr archive: {e}"))?;
    let entry = archive
        .by_name("manifest.json")
        .map_err(|_| "Not a ReNMR study archive (missing manifest.json).".to_owned())?;
    read_bounded(entry, MAX_MANIFEST_BYTES, "study manifest")
}

/// Read `count` raw `Dataset` entries from a `.renmr` archive under a shared
/// total sample-byte budget and strict CRC / dimension checks.
pub fn read_datasets(bytes: &[u8], count: usize) -> Result<Vec<Dataset>> {
    if count == 0 || count > MAX_DATASETS {
        return Err("Study archive has no valid experiments.".into());
    }
    let mut archive =
        ZipArchive::new(Cursor::new(bytes)).map_err(|e| format!("Invalid .renmr archive: {e}"))?;
    let mut budget = MAX_TOTAL_SAMPLE_BYTES;
    let mut datasets = Vec::with_capacity(count);
    for i in 0..count {
        let label = i + 1;
        let meta_bytes = {
            let entry = archive
                .by_name(&format!("spectra/{i}.meta.json"))
                .map_err(|_| format!("Missing spectrum metadata for experiment {label}"))?;
            read_bounded(entry, MAX_META_BYTES, "spectrum metadata")?
        };
        let meta: DatasetMeta = serde_json::from_slice(&meta_bytes)
            .map_err(|e| format!("Corrupt spectrum metadata for experiment {label}: {e}"))?;
        validate_axes_and_samples(&meta.axes, meta.processed, meta.samples, label)?;
        if meta.receiver_gain.is_some_and(|v| !v.is_finite())
            || meta
                .relaxation_delay_s
                .is_some_and(|v| !v.is_finite() || v <= 0.0)
            || meta.assumed_tms_ppm.is_some_and(|v| !v.is_finite())
        {
            return Err(format!("Non-finite metadata value in experiment {label}."));
        }
        let array_step = match meta.array_step {
            Some(s) => {
                if !s.value.is_finite() {
                    return Err(format!("Non-finite array parameter in experiment {label}."));
                }
                Some(ArrayStep {
                    number: s.number,
                    total: s.total,
                    parameter: s.parameter,
                    value: s.value,
                    unit: static_unit(&s.unit)?,
                })
            }
            None => None,
        };
        let expected_bytes = meta
            .samples
            .checked_mul(16)
            .ok_or("Spectrum sample size overflow.")?;
        budget = budget
            .checked_sub(expected_bytes as u64)
            .ok_or("Study archive exceeds 512 MiB raw sample limit.")?;

        let mut entry = archive
            .by_name(&format!("spectra/{i}.f64le"))
            .map_err(|_| format!("Missing sample data for experiment {label}"))?;
        let mut data = Vec::new();
        data.try_reserve_exact(meta.samples)
            .map_err(|_| format!("Not enough memory to load experiment {label}."))?;
        let mut raw_buf = vec![0_u8; CHUNK_SAMPLES * 16];
        let mut remaining = expected_bytes;
        while remaining > 0 {
            let take = remaining.min(raw_buf.len());
            entry.read_exact(&mut raw_buf[..take]).map_err(|e| {
                format!("Corrupt or truncated sample data in experiment {label}: {e}")
            })?;
            for pair in raw_buf[..take].as_chunks::<16>().0 {
                let re = f64::from_le_bytes(pair[0..8].try_into().unwrap());
                let im = f64::from_le_bytes(pair[8..16].try_into().unwrap());
                if !re.is_finite() || !im.is_finite() {
                    return Err(format!("Non-finite sample value in experiment {label}."));
                }
                data.push(C::new(re, im));
            }
            remaining -= take;
        }
        // Reading past the final sample triggers zip's CRC32 EOF verification
        // and rejects unexpected trailing bytes.
        let mut extra = [0_u8; 1];
        match entry.read(&mut extra) {
            Ok(0) => {}
            Ok(_) => {
                return Err(format!(
                    "Unexpected trailing sample bytes in experiment {label}."
                ));
            }
            Err(e) => {
                return Err(format!("Corrupt sample data in experiment {label}: {e}"));
            }
        }
        datasets.push(Dataset {
            vendor: meta.vendor,
            experiment: meta.experiment,
            solvent: meta.solvent,
            scans: meta.scans,
            receiver_gain: meta.receiver_gain,
            relaxation_delay_s: meta.relaxation_delay_s,
            proton_irradiation: meta.proton_irradiation,
            array_step,
            axes: meta.axes,
            data,
            processed: meta.processed,
            assumed_tms_ppm: meta.assumed_tms_ppm,
            mixed_sign: meta.mixed_sign,
            warnings: meta.warnings,
        });
    }
    Ok(datasets)
}

/// Read `manifest.json` and `count` raw `Dataset` entries from a `.renmr` ZIP archive.
pub fn read_archive(bytes: &[u8], count: Option<usize>) -> Result<(Vec<u8>, Vec<Dataset>)> {
    let manifest = read_manifest(bytes)?;
    let n = match count {
        Some(n) => n,
        None => {
            let mut archive = ZipArchive::new(Cursor::new(bytes))
                .map_err(|e| format!("Invalid .renmr archive: {e}"))?;
            (0..MAX_DATASETS)
                .take_while(|i| archive.by_name(&format!("spectra/{i}.meta.json")).is_ok())
                .count()
        }
    };
    let datasets = read_datasets(bytes, n)?;
    Ok((manifest, datasets))
}

#[derive(Deserialize)]
struct ManifestHeader {
    format: String,
}

/// Quick header check on any seekable stream so `.renmr` archives are recognized
/// even when renamed to `.zip` or without an extension.
pub fn is_study_archive_reader<R: Read + Seek>(reader: R) -> bool {
    let Ok(mut archive) = ZipArchive::new(reader) else {
        return false;
    };
    let Ok(entry) = archive.by_name("manifest.json") else {
        return false;
    };
    let Ok(raw) = read_bounded(entry, MAX_MANIFEST_BYTES, "manifest header") else {
        return false;
    };
    serde_json::from_slice::<ManifestHeader>(&raw).is_ok_and(|h| h.format == FORMAT)
}

/// Quick header check on in-memory bytes.
pub fn is_study_archive(bytes: &[u8]) -> bool {
    is_study_archive_reader(Cursor::new(bytes))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Mode;

    fn sample_dataset() -> Dataset {
        Dataset {
            vendor: "Varian".into(),
            experiment: "s2pul".into(),
            solvent: "c6d6".into(),
            scans: Some(16),
            receiver_gain: Some(46.0),
            relaxation_delay_s: Some(5.0),
            proton_irradiation: Some(crate::ProtonIrradiation::OffsetHz(-212.5)),
            array_step: Some(ArrayStep {
                number: 1,
                total: 4,
                parameter: "d2".into(),
                value: 0.25,
                unit: "s",
            }),
            axes: vec![Axis {
                nucleus: "1H".into(),
                points: 4,
                width_hz: 4000.0,
                frequency_mhz: 400.0,
                center_ppm: 5.0,
                delay: 0.0,
                mode: Mode::Direct,
                conjugate: false,
            }],
            data: vec![
                C::new(1.5, -0.25),
                C::new(0.0, 2.0),
                C::new(-3.25, 0.5),
                C::new(4.125, -1.75),
            ],
            processed: false,
            assumed_tms_ppm: Some(0.002),
            mixed_sign: Some(false),
            warnings: vec!["Check reference".into()],
        }
    }

    #[test]
    fn round_trip_archive_preserves_exact_samples_and_metadata() {
        let ds = sample_dataset();
        let manifest = br#"{"format":"renmr-study","version":1}"#;
        let bytes = write_archive(manifest, &[&ds]).unwrap();
        assert!(is_study_archive(&bytes));
        let (got_manifest, got_sets) = read_archive(&bytes, Some(1)).unwrap();
        assert_eq!(got_manifest, manifest);
        assert_eq!(got_sets.len(), 1);
        let got = &got_sets[0];
        assert_eq!(got.vendor, ds.vendor);
        assert_eq!(got.scans, ds.scans);
        assert_eq!(got.proton_irradiation, ds.proton_irradiation);
        assert_eq!(got.data, ds.data);
        assert_eq!(got.array_step.as_ref().unwrap().unit, "s");
        assert_eq!(got.axes[0].points, 4);
    }

    #[test]
    fn rejects_invalid_or_missing_manifest_archive() {
        assert!(!is_study_archive(b"not a zip"));
        assert!(read_archive(b"not a zip", None).is_err());
    }

    #[test]
    fn recognizes_study_archive_with_large_manifest() {
        let ds = sample_dataset();
        let padding = "x".repeat(20_000);
        let manifest = format!(r#"{{"source":"{padding}","format":"renmr-study","version":1}}"#);
        let bytes = write_archive(manifest.as_bytes(), &[&ds]).unwrap();
        assert!(is_study_archive(&bytes));
    }

    #[test]
    fn rejects_corrupt_crc_in_stored_sample_entry() {
        let ds = sample_dataset();
        let mut cursor = Cursor::new(Vec::new());
        {
            let mut zip = ZipWriter::new(&mut cursor);
            let stored = SimpleFileOptions::default().compression_method(CompressionMethod::Stored);
            zip.start_file("manifest.json", stored).unwrap();
            zip.write_all(br#"{"format":"renmr-study","version":1}"#)
                .unwrap();
            let meta = DatasetMeta {
                vendor: ds.vendor.clone(),
                experiment: ds.experiment.clone(),
                solvent: ds.solvent.clone(),
                scans: ds.scans,
                receiver_gain: ds.receiver_gain,
                relaxation_delay_s: ds.relaxation_delay_s,
                proton_irradiation: None,
                array_step: None,
                axes: ds.axes.clone(),
                samples: ds.data.len(),
                processed: ds.processed,
                assumed_tms_ppm: ds.assumed_tms_ppm,
                mixed_sign: ds.mixed_sign,
                warnings: vec![],
            };
            zip.start_file("spectra/0.meta.json", stored).unwrap();
            zip.write_all(&serde_json::to_vec(&meta).unwrap()).unwrap();
            zip.start_file("spectra/0.f64le", stored).unwrap();
            for z in &ds.data {
                zip.write_all(&z.re.to_le_bytes()).unwrap();
                zip.write_all(&z.im.to_le_bytes()).unwrap();
            }
            zip.finish().unwrap();
        }
        let mut bytes = cursor.into_inner();
        let sentinel = 1.5_f64.to_le_bytes();
        let pos = bytes
            .windows(sentinel.len())
            .position(|w| w == sentinel)
            .expect("locate stored sample payload");
        bytes[pos] ^= 0x01;
        let err = read_datasets(&bytes, 1).unwrap_err();
        assert!(err.contains("Corrupt sample data"), "{err}");
    }

    #[test]
    fn rejects_single_point_axis_and_unknown_array_unit() {
        let mut ds = sample_dataset();
        ds.axes[0].points = 1;
        ds.data.truncate(1);
        let bytes = write_archive(br#"{"format":"renmr-study","version":1}"#, &[&ds]).unwrap();
        let err = read_datasets(&bytes, 1).unwrap_err();
        assert!(err.contains("Invalid axis parameters"), "{err}");

        assert!(static_unit("weird").is_err());
    }
}
