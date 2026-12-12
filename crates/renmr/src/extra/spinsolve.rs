//! Prospa data layout and acquisition units
//! https://openreadout.github.io/openreadout/formats/magritek-spinsolve.html
//! https://nmrglue.readthedocs.io/en/latest/reference/spinsolve.html
use super::{Axis, C, Dataset, Result, label};

pub(super) const FILES: [&str; 6] = [
    "data.1d",
    "fid.1d",
    "spectrum_processed.1d",
    "spectrum_processed.csv",
    "spectrum.1d",
    "spectrum.csv",
];

pub(super) fn decode(files: &[(&str, &[u8])]) -> Result<Dataset> {
    let file = |key: &str| {
        files
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(key))
            .map(|f| f.1)
    };
    let (name, bytes) = FILES
        .iter()
        .find_map(|name| file(name).map(|bytes| (*name, bytes)))
        .ok_or("Expected a Spinsolve FID or spectrum")?;
    let processed = name.starts_with("spectrum");
    let params = String::from_utf8_lossy(
        file("acqu.par").ok_or("Include Spinsolve acqu.par for calibration")?,
    );
    let get = |key: &str| {
        params
            .trim_start_matches('\u{feff}')
            .lines()
            .find_map(|line| {
                let (name, value) = line.split_once('=')?;
                name.trim()
                    .eq_ignore_ascii_case(key)
                    .then(|| value.trim().trim_matches('"'))
            })
    };
    let number = |key: &str| {
        get(key)
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite())
            .ok_or_else(|| format!("Missing or invalid Spinsolve {key}"))
    };
    let frequency_mhz = number("b1Freq")?;
    let nucleus = get("nucleus")
        .or_else(|| get("rxChannel"))
        .unwrap_or_default();
    let mut data = Vec::new();
    let mut coords = Vec::new();
    if name.ends_with(".csv") {
        let text = std::str::from_utf8(bytes).map_err(|_| "Invalid Spinsolve CSV")?;
        for (i, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
            if line.trim().is_empty() || (i == 0 && line.to_ascii_lowercase().contains("ppm")) {
                continue;
            }
            let parse = |s: &str| {
                s.trim()
                    .replace(',', ".")
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid Spinsolve CSV line {}", i + 1))
            };
            let (x, y) = line
                .split_once(';')
                .ok_or("Expected semicolon-separated ppm and intensity")?;
            coords.push(parse(x)?);
            data.push(C::from(parse(y)?));
        }
    } else {
        let (header, payload) = bytes
            .split_at_checked(32)
            .ok_or("Truncated Prospa header")?;
        let word =
            |offset| u32::from_le_bytes(header[offset..offset + 4].try_into().unwrap()) as usize;
        if !header.starts_with(b"SORPATAD") || word(20) > 1 || word(24) > 1 || word(28) > 1 {
            return Err("Expected a single 1D Prospa trace".into());
        }
        let (has_axis, stride) = match word(12) {
            501 if !processed => (false, 8),
            503 if processed => (true, 4),
            504 => (true, 8),
            kind => return Err(format!("Unsupported Spinsolve type {kind} in {name}")),
        };
        let n = word(16);
        if n.checked_mul(stride + if has_axis { 4 } else { 0 }) != Some(payload.len()) {
            return Err("Spinsolve data length does not match header".into());
        }
        let float = |b: &[u8]| f32::from_le_bytes(b[..4].try_into().unwrap()) as f64;
        let (x, y) = payload.split_at(if has_axis { n * 4 } else { 0 });
        coords.extend(x.as_chunks::<4>().0.iter().map(|b| float(b)));
        data.extend(
            y.chunks_exact(stride)
                .map(|b| C::new(float(b), if stride == 8 { float(&b[4..]) } else { 0.0 })),
        );
    }
    let points = data.len();
    if points < 2 {
        return Err("Empty or incomplete Spinsolve trace".into());
    }
    let n = points as f64;
    let mut axis = Axis {
        nucleus: label(nucleus.as_bytes()),
        frequency_mhz,
        points,
        ..Axis::default()
    };
    if !processed {
        if get("nrPnts").is_some() && number("nrPnts")? != n {
            return Err("Spinsolve nrPnts does not match the FID".into());
        }
        axis.width_hz = number("bandwidth")? * 1000.0;
        axis.center_ppm = (number("lowestFrequency")? + axis.width_hz / 2.0) / frequency_mhz;
        // Spinsolve's FID rotates clockwise at positive offsets. A negative
        // exponential Fourier transform already gives descending ppm.
    }
    if !coords.is_empty() {
        let first = coords[0];
        let last = coords[points - 1];
        let step = (last - first) / (n - 1.0);
        if !step.is_finite()
            || step == 0.0
            || coords.iter().enumerate().any(|(i, &x)| {
                !x.is_finite() || (x - first - step * i as f64).abs() > 0.1 * step.abs()
            })
        {
            return Err("Expected uniformly spaced Spinsolve coordinates".into());
        }
        if processed {
            if step > 0.0 {
                data.reverse();
            }
            axis.width_hz = step.abs() * n * frequency_mhz;
            axis.center_ppm = first.max(last) - step.abs() * n / 2.0;
        } else if (step * axis.width_hz / 1000.0 - 1.0).abs() > 0.01 {
            return Err("Spinsolve time axis (ms) disagrees with acquisition bandwidth".into());
        }
    }
    Ok(Dataset {
        vendor: "Magritek Spinsolve".into(),
        experiment: get("experiment")
            .or_else(|| get("expName"))
            .unwrap_or_default()
            .into(),
        solvent: get("solvent").unwrap_or_default().into(),
        axes: vec![axis],
        data,
        processed,
        ..Dataset::default()
    })
}
