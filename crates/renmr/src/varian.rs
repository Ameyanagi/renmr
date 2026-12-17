//! Raw big-endian VNMR acquisition files. Format and validation sources are
//! listed in fixtures/varian/README.md.
use crate::{Axis, C, Dataset, Mode, Result};
use std::collections::HashMap;

/// One acquisition in a one-parameter VNMR series. A delay is the parameter
/// setting for this FID. It cannot by itself provide the elapsed reaction time.
#[derive(Clone, Debug, PartialEq)]
pub struct ArrayStep {
    pub number: usize,
    pub total: usize,
    pub parameter: String,
    pub value: f64,
    pub unit: &'static str,
}

impl std::fmt::Display for ArrayStep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{:02} · {} {} {}",
            self.number, self.parameter, self.value, self.unit
        )
    }
}

// procpar strings can span lines. Read both counted lists (current values and
// allowed values) so a string containing a parameter name cannot become a key.
fn token<'a>(input: &mut &'a str) -> Result<&'a str> {
    let s = input.trim_start();
    if let Some(body) = s.strip_prefix('"') {
        let mut escaped = false;
        for (i, c) in body.char_indices() {
            if c == '"' && !escaped {
                *input = &body[i + 1..];
                return Ok(&body[..i]);
            }
            escaped = c == '\\' && !escaped;
        }
        return Err("Unterminated VNMR string".into());
    }
    let end = s.find(char::is_whitespace).unwrap_or(s.len());
    if end == 0 {
        return Err("Incomplete VNMR procpar".into());
    }
    *input = &s[end..];
    Ok(&s[..end])
}

struct Params<'a>(HashMap<&'a str, Vec<&'a str>>);

impl<'a> Params<'a> {
    fn parse(mut input: &'a str) -> Result<Self> {
        let mut params = HashMap::new();
        while !input.trim_start().is_empty() {
            let key = token(&mut input)?;
            // subtype, basic type, bounds, step, groups, protection, active, intptr
            for _ in 0..10 {
                token(&mut input)?
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid VNMR header for {key}"))?;
            }
            let mut values = Vec::new();
            for current in [true, false] {
                let count = token(&mut input)?
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid VNMR count for {key}"))?;
                for _ in 0..count {
                    let v = token(&mut input)?;
                    if current {
                        values.push(v);
                    }
                }
            }
            if params.insert(key, values).is_some() {
                return Err(format!("Duplicate VNMR parameter {key}"));
            }
        }
        Ok(Self(params))
    }

    fn text(&self, key: &str) -> &str {
        self.0
            .get(key)
            .and_then(|v| v.first())
            .map_or("", |v| v.trim())
    }

    fn number(&self, key: &str) -> Result<f64> {
        self.text(key)
            .parse::<f64>()
            .ok()
            .filter(|n| n.is_finite())
            .ok_or_else(|| format!("Missing or invalid VNMR {key}"))
    }

    fn count(&self, key: &str) -> Result<usize> {
        if !self.0.contains_key(key) {
            return Ok(0);
        }
        let n = self.number(key)?;
        if n < 0.0 || n.fract() != 0.0 || n > i32::MAX as f64 {
            return Err(format!("Invalid VNMR {key}"));
        }
        Ok(n as usize)
    }
}

/// Read a single acquisition. Use [read_all] for a 1D array.
pub fn read(fid: &[u8], procpar: &str) -> Result<Dataset> {
    let mut datasets = read_all(fid, procpar)?;
    if datasets.len() != 1 {
        return Err("VNMR series has multiple FIDs. Use varian::read_all or open_all.".into());
    }
    Ok(datasets.pop().unwrap())
}

/// Read a .fid directory in acquisition order. Only explicitly identified
/// scalar 1D arrays can become separate spectra. Never split a phase cycle.
pub fn read_all(fid: &[u8], procpar: &str) -> Result<Vec<Dataset>> {
    const DATA: u16 = 1;
    const SPECTRUM: u16 = 2;
    const INT32: u16 = 4;
    const FLOAT: u16 = 8;
    const HYPERCOMPLEX: u16 = 32;
    const SECOND_FT: u16 = 0x100;
    const TRANSPOSED: u16 = 0x200;
    let header = fid.get(..32).ok_or("Truncated VNMR header")?;
    let field = |i: usize| {
        let n = i32::from_be_bytes(header[i..i + 4].try_into().unwrap());
        if n <= 0 {
            Err("Invalid VNMR header size")
        } else {
            Ok(n as usize)
        }
    };
    let (blocks, traces, np) = (field(0)?, field(4)?, field(8)?);
    let (element, trace_bytes, block_bytes) = (field(12)?, field(16)?, field(20)?);
    let status = u16::from_be_bytes([header[26], header[27]]);
    // Raw Varian data often omit the complex bit (e.g. 0x45 and 0xc9).
    if status & (DATA | SPECTRUM | HYPERCOMPLEX | SECOND_FT | TRANSPOSED) != DATA || field(28)? != 1
    {
        return Err("Expected VNMR raw data with one header per block".into());
    }
    let width = if status & (INT32 | FLOAT) != 0 { 4 } else { 2 };
    if !np.is_multiple_of(2)
        || element != width
        || np.checked_mul(element) != Some(trace_bytes)
        || traces
            .checked_mul(trace_bytes)
            .and_then(|n| n.checked_add(28))
            != Some(block_bytes)
        || blocks.checked_mul(block_bytes) != Some(fid.len() - 32)
    {
        return Err("Inconsistent VNMR fid dimensions or file size".into());
    }

    let p = Params::parse(procpar)?;
    if p.count("np")? != np {
        return Err("VNMR np disagrees with fid header".into());
    }
    if p.count("ni2")? > 1 || p.count("ni3")? > 1 {
        return Err("VNMR acquisitions above 2D are unsupported".into());
    }
    let ni = p.count("ni")?;
    let array = p.text("array");
    let series = !matches!(array, "" | "phase");
    let mut steps = Vec::new();
    if series {
        let unit = match array {
            "d1" | "d2" | "d3" | "d4" | "pad" => "s",
            "dof" | "dof2" => "Hz",
            _ => return Err(format!("Unsupported VNMR array parameter {array}")),
        };
        if ni > 1
            || traces != 1
            || p.count("arraydim")? != blocks
            || p.0.get("phase").is_some_and(|v| v.len() > 1)
        {
            return Err("Expected a 1D VNMR array with one FID per block".into());
        }
        let values =
            p.0.get(array)
                .filter(|v| v.len() == blocks)
                .ok_or("VNMR array values disagree with the FID block count")?;
        for (i, s) in values.iter().enumerate() {
            let value = s
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && (unit != "s" || *v >= 0.))
                .ok_or_else(|| format!("Invalid VNMR {array} at step {}", i + 1))?;
            steps.push(ArrayStep {
                number: i + 1,
                total: blocks,
                parameter: array.into(),
                value,
                unit,
            });
        }
    }
    let phases = p.0.get("phase").map(Vec::as_slice).unwrap_or_default();
    let (mode, rows) = if ni <= 1 {
        (Mode::Direct, 1)
    } else {
        match phases {
            ["1", "2"] => (Mode::States, ni * 2),
            ["3"] => (Mode::Tppi, ni),
            ["0"] | ["1"] | [] => (Mode::Qf, ni),
            _ => return Err("Unsupported VNMR phase cycle".into()),
        }
    };
    if !series
        && (rows != blocks * traces
            || (p.0.contains_key("arraydim") && p.count("arraydim")? != blocks))
    {
        return Err("VNMR trace count disagrees with ni, phase or arraydim".into());
    }
    let mut dataset = Dataset {
        vendor: "Varian".into(),
        experiment: p.text("seqfil").into(),
        solvent: p.text("solvent").into(),
        ..Dataset::default()
    };
    for indirect in [false, true] {
        if indirect && ni <= 1 {
            break;
        }
        let (sw, rfl, rfp, reference) = if indirect {
            ("sw1", "rfl1", "rfp1", "reffrq1")
        } else {
            ("sw", "rfl", "rfp", "reffrq")
        };
        let (freq, label) = if indirect {
            match p.text("refsource1") {
                "sfrq" => ("sfrq", "tn"),
                "dfrq2" => ("dfrq2", "dn2"),
                "dfrq" => ("dfrq", "dn"),
                "" if p.text("dn").is_empty()
                    || dataset.experiment.to_ascii_lowercase().contains("cosy") =>
                {
                    ("sfrq", "tn")
                }
                "" => ("dfrq", "dn"),
                other => return Err(format!("Unsupported VNMR refsource1 {other}")),
            }
        } else {
            ("sfrq", "tn")
        };
        let width_hz = p.number(sw)?;
        let frequency_mhz = p.number(freq)?;
        let name = crate::canonical_nucleus(p.text(label));
        if width_hz <= 0.0 || frequency_mhz <= 0.0 || name.is_empty() {
            return Err(format!(
                "Invalid VNMR axis parameters {sw}, {freq}, {label}"
            ));
        }
        let nucleus = match name.find(|c: char| c.is_ascii_digit()) {
            Some(i) if i > 0 => format!("{}{}", &name[i..], &name[..i]),
            _ => name.to_owned(),
        };
        // rfl is measured from the right edge; rfp is its offset from 0 ppm.
        let center_ppm = if p.0.contains_key(rfl) {
            let offset = if p.0.contains_key(rfp) {
                p.number(rfp)?
            } else {
                0.0
            };
            let center = (width_hz * 0.5 - p.number(rfl)? + offset) / frequency_mhz;
            // reffrq may itself be stale. Keep the user-set reference, but
            // surface a large disagreement before interpreting proton shifts.
            if !indirect
                && nucleus == "1H"
                && let Ok(reference_mhz) = p.number(reference)
                && reference_mhz > 0.
            {
                let other = (frequency_mhz / reference_mhz - 1.) * 1e6;
                if (center - other).abs() > 0.2 {
                    dataset.warnings.push(format!(
                        "VNMR ¹H reference conflict. Kept the rfl/rfp center at {center:.4} ppm. \
                         reffrq implies {other:.4} ppm. Check a known peak before assigning shifts."
                    ));
                }
            }
            center
        } else if p.0.contains_key(reference) && p.number(reference)? > 0.0 {
            (frequency_mhz / p.number(reference)? - 1.0) * 1e6
        } else {
            dataset.warnings.push(format!(
                "No VNMR {rfl} or {reference}. Assuming a center of 0 ppm."
            ));
            0.0
        };
        // Gradient selection in the single-phase VNMR gCOSY acquisition
        // encodes F1 with the opposite frequency direction to F2. Do not
        // apply this to generic QF, States pairs or other COSY sequences.
        let conjugate = indirect
            && dataset.experiment.eq_ignore_ascii_case("gCOSY")
            && phases == ["1"]
            && p.text("refsource1") == "sfrq"
            && nucleus == "1H";
        if conjugate {
            let center = dataset.axes[0].center_ppm;
            if (center_ppm - center).abs() * frequency_mhz > width_hz / ni as f64 {
                dataset.warnings.push(format!(
                    "VNMR gCOSY reference mismatch. F2 is centered at {center:.4} ppm and F1 at {center_ppm:.4} ppm. Kept both saved axes. Check the diagonal before using cross-peaks."
                ));
            } else {
                dataset.warnings.push(
                    "VNMR gCOSY phase 1. Reversed the F1 direction for gradient selection. Check the diagonal before using cross-peaks.".into(),
                );
            }
        } else if indirect {
            dataset.warnings.push(
                "Verify VNMR indirect referencing and phase cycling against the pulse sequence."
                    .into(),
            );
        }
        dataset.axes.push(Axis {
            nucleus,
            // VNMR phase=3 samples at twice the effective F1 bandwidth.
            width_hz: if indirect && mode == Mode::Tppi {
                width_hz / 2.0
            } else {
                width_hz
            },
            frequency_mhz,
            center_ppm,
            mode: if indirect { mode } else { Mode::Direct },
            points: if indirect { ni } else { np / 2 },
            conjugate,
            ..Axis::default()
        });
    }

    // A single scale leaves all within-experiment intensity ratios intact.
    // Keep the stored units. Scaling each increment differently would change
    // the indirect spectrum and needs an explicit correction.
    let scale = i16::from_be_bytes([fid[32], fid[33]]);
    if scale != 0 {
        dataset.warnings.push(format!(
            "VNMR block scale {scale} is constant. Intensities are in stored units. Check scaling before comparing amplitudes across experiments."
        ));
    }
    if !series {
        dataset.data.reserve(rows * (np / 2));
    }
    let mut results = Vec::new();
    let mut steps = steps.into_iter();
    for (i, block) in fid[32..].chunks_exact(block_bytes).enumerate() {
        let flags = u16::from_be_bytes([block[2], block[3]]);
        if flags & (DATA | SPECTRUM | HYPERCOMPLEX | INT32 | FLOAT)
            != status & (DATA | INT32 | FLOAT)
        {
            return Err("Invalid or inconsistent VNMR block status".into());
        }
        if i16::from_be_bytes([block[0], block[1]]) != scale {
            return Err("VNMR blocks with different scales are unsupported".into());
        }
        let row = if let Some(step) = steps.next() {
            let number = u16::from_be_bytes([block[4], block[5]]) as usize;
            if number != i + 1 {
                return Err("VNMR array blocks are out of acquisition order".into());
            }
            results.push(Dataset {
                data: Vec::with_capacity(np / 2),
                array_step: Some(step),
                ..dataset.clone()
            });
            results.last_mut().unwrap()
        } else {
            &mut dataset
        };
        if ni <= 1 {
            if row.axes[0].nucleus == "1H" && p.text("homo").eq_ignore_ascii_case("y") {
                use crate::ProtonIrradiation::{OffsetHz, UnknownOffset};
                // Older instruments use the decoupler offset. An array can
                // deliberately irradiate a different frequency on every step.
                let frequency = if p.0.contains_key("hdof") {
                    p.number("hdof").ok()
                } else if crate::canonical_nucleus(p.text("dn")) == "1H" {
                    row.array_step
                        .as_ref()
                        .filter(|step| step.parameter == "dof")
                        .map(|step| step.value)
                        .or_else(|| p.number("dof").ok())
                } else {
                    None
                };
                let offset = frequency
                    .zip(p.number("tof").ok())
                    .map(|(irradiation, transmitter)| irradiation - transmitter)
                    .filter(|hz| hz.abs() < 0.5 * row.axes[0].width_hz);
                row.proton_irradiation = Some(offset.map_or(UnknownOffset, OffsetHz));
                let band = offset.map_or_else(String::new, |hz| {
                    format!(" at {hz:+.2} Hz from the carrier")
                });
                row.warnings.push(format!(
                    "VNMR proton homodecoupling enabled{band}. Irradiation can change line shapes and suppress splittings. Compare with an ordinary spectrum before assigning J."
                ));
            }
            let scans = i32::from_be_bytes(block[8..12].try_into().unwrap());
            row.scans = (scans > 0).then_some(scans as u32);
            row.receiver_gain = p.number("gain").ok().filter(|g| g.is_finite() && *g >= 0.);
            row.relaxation_delay_s = p.number("d1").ok().filter(|d| d.is_finite() && *d > 0.);
        }
        let sample = |s: &[u8]| -> f64 {
            if status & FLOAT != 0 {
                f32::from_be_bytes(s.try_into().unwrap()) as f64
            } else if status & INT32 != 0 {
                i32::from_be_bytes(s.try_into().unwrap()) as f64
            } else {
                i16::from_be_bytes(s.try_into().unwrap()) as f64
            }
        };
        for pair in block[28..].chunks_exact(element * 2) {
            let (re, im) = pair.split_at(element);
            let z = C::new(sample(re), sample(im));
            if !z.is_finite() {
                return Err("Non-finite VNMR sample".into());
            }
            row.data.push(z);
        }
    }
    if !series {
        results.push(dataset);
    }
    Ok(results)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bmrb_hsqc_preserves_alternating_states_rows() {
        let dataset = read(
            include_bytes!("../../../fixtures/varian/bmr27037/fid"),
            include_str!("../../../fixtures/varian/bmr27037/procpar"),
        )
        .unwrap();
        assert_eq!(dataset.experiment, "gChsqc");
        assert_eq!(dataset.solvent, "D2O");
        let (x, y) = (&dataset.axes[0], &dataset.axes[1]);
        assert_eq!(
            (x.nucleus.as_str(), x.points, x.mode),
            ("1H", 512, Mode::Direct)
        );
        assert_eq!(
            (y.nucleus.as_str(), y.points, y.mode),
            ("13C", 256, Mode::States)
        );
        assert_eq!((x.width_hz, y.width_hz), (10813.7334415, 12066.86844));
        assert!((x.center_ppm - 4.623438).abs() < 1e-6);
        assert!((y.center_ppm - 40.100826).abs() < 1e-6);
        assert_eq!(dataset.data.len(), 512 * 512);
        assert_eq!(dataset.data[0], C::new(3162., -1285.));
        assert_eq!(dataset.data[512], C::new(-85., -442.));
        assert_eq!(dataset.data[1024], C::new(1287., -331.));
        assert_eq!(dataset.data.last(), Some(&C::new(90., 936.)));
    }

    const PARAMS: &str = r#"np 7 1 1024 0 2 2 1 11 1 64
1 4
0
tn 2 2 4 0 0 2 1 8 1 64
1 "H1"
2 "H1" "C13"
comment 2 2 128 0 0 2 1 0 1 64
1 "test
sw \"quoted\""
0
sw 1 1 1e6 0 0 2 1 0 1 64
1 5000
0
sfrq 1 1 1e6 0 0 2 1 0 1 64
1 500
0
rfl 1 1 1e6 0 0 4 1 0 1 64
1 250
0"#;

    fn single_block(flags: u8, bytes: &[u8]) -> Vec<u8> {
        let len = bytes.len() as u32;
        let mut fid: Vec<u8> = [1, 1, 4, len / 4, len, 28 + len, flags.into(), 1]
            .into_iter()
            .flat_map(u32::to_be_bytes)
            .collect();
        fid.resize(60, 0);
        fid[35] = flags;
        fid.extend_from_slice(bytes);
        fid
    }

    #[test]
    fn proton_metadata_warnings_preserve_the_saved_axis() {
        let fid = single_block(0x45, &[0; 16]);
        let params = format!(
            "{PARAMS}\nreffrq 1 1 1e6 0 0 4 1 0 1 64\n1 499.99775\n0\nhomo 2 2 4 0 0 2 1 8 1 64\n1 \"n\"\n0"
        );
        let normal = read(&fid, &params).unwrap();
        assert_eq!(normal.axes[0].center_ppm, 4.5);
        assert!(normal.warnings.is_empty());
        let edited = params
            .replace("1 250\n", "1 -17000\n")
            .replace("\"n\"", "\"y\"");
        let flagged = read(&fid, &edited).unwrap();
        assert_eq!(flagged.axes[0].center_ppm, 39.);
        assert!(
            flagged
                .warnings
                .iter()
                .any(|w| w.contains("reference conflict"))
        );
        assert!(
            flagged
                .warnings
                .iter()
                .any(|w| w.contains("homodecoupling"))
        );
        let fallback = read(&fid, &params.replace("499.99775", "0")).unwrap();
        assert!(fallback.warnings.is_empty());
    }

    #[test]
    fn proton_irradiation_requires_an_identified_in_band_channel() {
        let fid = single_block(0x45, &[0; 16]);
        let params = format!(
            "{PARAMS}\nhomo 2 2 4 0 0 2 1 8 1 64\n1 \"y\"\n0\ntof 1 1 1e6 0 0 2 1 0 1 64\n1 -200\n0\ndof 1 1 1e6 0 0 2 1 0 1 64\n1 -825\n0\ndn 2 2 4 0 0 2 1 8 1 64\n1 \"1H\"\n0"
        );
        use crate::ProtonIrradiation::{OffsetHz, UnknownOffset};
        let offset = |p: &str| read(&fid, p).unwrap().proton_irradiation;
        assert_eq!(offset(&params), Some(OffsetHz(-625.)));
        assert_eq!(
            offset(&params.replace("\"1H\"", "\"13C\"")),
            Some(UnknownOffset)
        );
        assert_eq!(offset(&params.replace("\"y\"", "\"n\"")), None);
        let modern = format!("{params}\nhdof 1 1 1e6 0 0 2 1 0 1 64\n1 475\n0");
        assert_eq!(offset(&modern), Some(OffsetHz(675.)));
        assert_eq!(
            offset(&modern.replace("1 475", "1 3000")),
            Some(UnknownOffset)
        );
        assert_eq!(
            offset(&modern.replace("tof ", "missing ")),
            Some(UnknownOffset)
        );
        let mut series = fid.clone();
        series[3] = 2;
        series[37] = 1;
        series.extend_from_within(32..);
        series[fid.len() + 5] = 2;
        let array = params.replace("1 -825\n", "2 -825 475\n");
        let array = format!(
            "{array}\narray 2 2 4 0 0 2 1 8 1 64\n1 \"dof\"\n0\narraydim 7 1 32 0 1 2 1 0 1 64\n1 2\n0"
        );
        let steps = read_all(&series, &array).unwrap();
        assert_eq!(steps[0].proton_irradiation, Some(OffsetHz(-625.)));
        assert_eq!(steps[1].proton_irradiation, Some(OffsetHz(675.)));
    }

    #[test]
    fn gradient_cosy_reverses_only_the_single_phase_indirect_axis() {
        let mut fid = single_block(0x11, &[0; 8]);
        fid[7] = 2;
        fid[23] += 8;
        fid.extend_from_slice(&[0; 8]);
        let p = format!(
            "{PARAMS}\nni 7 1 32 0 1 2 1 0 1 64\n1 2\n0\nsw1 1 1 1e6 0 0 2 1 0 1 64\n1 5000\n0\nphase 1 1 4 0 1 2 1 0 1 64\n1 1\n0\nseqfil 2 2 16 0 0 2 1 8 1 64\n1 \"gCOSY\"\n0\nrefsource1 2 2 16 0 0 2 1 8 1 64\n1 \"sfrq\"\n0\nrfl1 1 1 1e6 0 0 4 1 0 1 64\n1 250\n0"
        );
        let mut raw = read(&fid, &p).unwrap();
        assert!(!raw.axes[0].conjugate && raw.axes[1].conjugate);
        assert!(!read(&fid, &p.replace("gCOSY", "COSY")).unwrap().axes[1].conjugate);
        assert!(!read(&fid, &p.replace("\n1 1\n0", "\n1 0\n0")).unwrap().axes[1].conjugate);
        let swapped = p.replace("1 250\n0\nni", "1 4250\n0\nni");
        let mismatch = read(&fid, &swapped).unwrap();
        assert!(
            mismatch
                .warnings
                .iter()
                .any(|s| s.contains("reference mismatch"))
        );
        assert_ne!(mismatch.axes[0].center_ppm, mismatch.axes[1].center_ppm);

        // A known diagonal resonance evolves with opposite signs in t2 and t1.
        let n = 32;
        raw.axes[0].points = n;
        raw.axes[1].points = n;
        raw.data = (0..n * n)
            .map(|k| {
                let steps = (k % n) as f64 - (k / n) as f64;
                C::from_polar(1., std::f64::consts::TAU * steps / 8.)
            })
            .collect();
        let plane = crate::process::process(&raw, &Default::default()).unwrap();
        let main = crate::process::peaks_2d(&plane, 0.5)[0];
        assert!((main.x_ppm - main.y_ppm).abs() < 0.01);
        assert!((main.x_ppm - 3.25).abs() < 0.01);
    }

    #[test]
    fn constant_block_scale_keeps_stored_values_and_warns() {
        let mut fid = single_block(
            0x45,
            &[0, 0, 0, 5, 255, 255, 255, 254, 0, 0, 0, 6, 0, 0, 0, 9],
        );
        fid[32..34].copy_from_slice(&(-4i16).to_be_bytes());
        let dataset = read(&fid, PARAMS).unwrap();
        assert_eq!(dataset.data, [C::new(5., -2.), C::new(6., 9.)]);
        assert!(dataset.warnings.iter().any(|w| w.contains("scale -4")));

        fid[3] = 2;
        fid.extend_from_within(32..);
        let params = format!(
            "{PARAMS}\nni 7 1 32 0 1 2 1 0 1 64\n1 2\n0\nsw1 1 1 1e6 0 0 2 1 0 1 64\n1 5000\n0"
        );
        assert_eq!(read(&fid, &params).unwrap().data.len(), 4);
        fid[76..78].copy_from_slice(&0i16.to_be_bytes());
        assert!(
            read(&fid, &params)
                .unwrap_err()
                .contains("different scales")
        );
    }

    #[test]
    fn signed_short_and_float_fids() {
        let shorts = single_block(0x11, &[0, 1, 255, 254, 128, 0, 127, 255]);
        let proton = read(&shorts, &PARAMS.replace("H1", "PROTON")).unwrap();
        assert_eq!(proton.axes[0].nucleus, "1H");
        let d = read(&shorts, PARAMS).unwrap();
        assert_eq!(d.axes[0].nucleus, "1H");
        assert_eq!(d.data, [C::new(1., -2.), C::new(-32768., 32767.)]);
        assert_eq!(d.axes.len(), 1);
        assert_eq!(d.axes[0].center_ppm, 4.5);
        let floats: Vec<u8> = [1.25, -0.125, 0., -5.]
            .into_iter()
            .flat_map(f32::to_be_bytes)
            .collect();
        let d = read(&single_block(0xc9, &floats), PARAMS).unwrap();
        assert_eq!(d.data, [C::new(1.25, -0.125), C::new(0., -5.)]);
    }

    #[test]
    fn two_traces_in_one_block_are_distinct_increments() {
        let mut fid = single_block(0x11, &[0; 8]);
        fid[7] = 2;
        fid[23] += 8;
        fid.extend_from_slice(&[0, 10, 0, 11, 0, 12, 0, 13]);
        let p = format!(
            "{PARAMS}\nni 7 1 32 0 1 2 1 0 1 64\n1 2\n0\nsw1 1 1 1e6 0 0 2 1 0 1 64\n1 5000\n0\nphase 1 1 4 0 1 2 1 0 1 64\n1 3\n0"
        );
        let d = read(&fid, &p).unwrap();
        assert_eq!((d.axes[1].points, d.axes[1].mode), (2, Mode::Tppi));
        assert_eq!(d.axes[1].width_hz, 2500.0);
        assert_eq!(d.axes[0].width_hz, 5000.0);
        assert_eq!(d.data[2], C::new(10., 11.));
        assert_eq!(
            read(&fid, &p.replace("1 3\n", "1 0\n")).unwrap().axes[1].mode,
            Mode::Qf
        );
        assert!(read(&fid, &p.replace("1 3\n", "2 1 2\n")).is_err());
    }

    #[test]
    fn rejects_corrupt_and_unsupported_inputs() {
        let mut fid = single_block(0x11, &[0; 8]);
        for n in 0..fid.len() {
            assert!(read(&fid[..n], PARAMS).is_err());
        }
        assert!(read(&fid, &PARAMS.replace("1 5000", "1 NaN")).is_err());
        assert!(read(&fid, &PARAMS.replace("1 4\n", "1 6\n")).is_err());
        assert!(
            read(
                &fid,
                &format!("{PARAMS}\narray 2 2 4 0 0 2 1 8 1 64\n1 \"nt\"\n0")
            )
            .is_err()
        );
        assert!(read(&single_block(0x13, &[0; 8]), PARAMS).is_err());
        fid[35] = 0;
        assert!(read(&fid, PARAMS).is_err());
    }
}
