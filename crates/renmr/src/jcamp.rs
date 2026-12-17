//! Single-block 1D NMR following [JCAMP-DX 4.24] §5 (ASDF and checkpoints)
//! and [JCAMP-DX for NMR] §§5–7.
//!
//! [JCAMP-DX 4.24]: https://iupac.org/wp-content/uploads/2021/08/JCAMP-DX_IR_1988.pdf
//! [JCAMP-DX for NMR]: https://iupac.org/wp-content/uploads/2021/08/JCAMP-DX_NMR_1993.pdf
use crate::{Axis, C, Dataset, Result};
use std::collections::HashMap;

fn number(text: &str) -> Result<f64> {
    text.trim()
        .parse::<f64>()
        .ok()
        .filter(|n| n.is_finite())
        .ok_or_else(|| format!("Invalid JCAMP number {text:?}"))
}

// AFFN and packed numbers. A bare E immediately after the X coordinate
// can be the first squeezed ordinate, e.g. 0E772 encodes X=0, Y=5772.
fn plain(input: &mut &str, is_x: bool) -> Result<f64> {
    let bytes = input.as_bytes();
    let mut end = usize::from(input.starts_with(['+', '-']));
    while matches!(bytes.get(end), Some(b'0'..=b'9' | b'.')) {
        end += 1;
    }
    if matches!(bytes.get(end), Some(b'e' | b'E'))
        && (!is_x || matches!(bytes.get(end + 1), Some(b'+' | b'-')))
    {
        end += 1;
        end += usize::from(matches!(bytes.get(end), Some(b'+' | b'-')));
        while bytes.get(end).is_some_and(u8::is_ascii_digit) {
            end += 1;
        }
    }
    let value = number(&input[..end])?;
    *input = &input[end..];
    Ok(value)
}

fn decode(lines: &[&str], points: usize, first: f64, step: f64, x_factor: f64) -> Result<Vec<f64>> {
    let mut out = Vec::new();
    let mut checkpoint = false;
    for &line in lines {
        let mut input = line;
        let x = plain(&mut input, true)? * x_factor;
        let index = out.len() - usize::from(checkpoint);
        if (x - first - index as f64 * step).abs() > step.abs() * 0.5 {
            return Err(format!("JCAMP X sequence error at point {index}"));
        }
        let mut previous = None;
        let mut difference = false;
        while !input.is_empty() {
            input = input.trim_start_matches([' ', '\t', ',']);
            if input.is_empty() {
                break;
            }
            let c = input.as_bytes()[0];
            let mut count = 1;
            let value = if matches!(c, b'+' | b'-' | b'.' | b'0'..=b'9') {
                difference = false;
                plain(&mut input, false)?
            } else {
                let digit = match c {
                    b'@' | b'%' => 0,
                    b'A'..=b'I' => c - b'A' + 1,
                    b'a'..=b'i' => c - b'a' + 1,
                    b'J'..=b'R' => c - b'J' + 1,
                    b'j'..=b'r' => c - b'j' + 1,
                    b'S'..=b'Z' => c - b'S' + 1,
                    b's' => 9,
                    _ => return Err(format!("Invalid JCAMP data code {:?}", c as char)),
                };
                input = &input[1..];
                // Encoded intensities can exceed 32 bits even on wasm32.
                let mut n = u64::from(digit);
                while let Some(d @ b'0'..=b'9') = input.as_bytes().first() {
                    n = n
                        .checked_mul(10)
                        .and_then(|n| n.checked_add(u64::from(d - b'0')))
                        .ok_or("JCAMP integer overflow")?;
                    input = &input[1..];
                }
                if matches!(c, b'S'..=b'Z' | b's') {
                    // DUP includes the preceding value (or difference).
                    count = usize::try_from(n - 1).map_err(|_| "JCAMP DUP count overflow")?;
                    previous.ok_or("JCAMP DUP without preceding value")?
                } else {
                    difference = matches!(c, b'%' | b'J'..=b'R' | b'j'..=b'r');
                    if c.is_ascii_lowercase() {
                        -(n as f64)
                    } else {
                        n as f64
                    }
                }
            };
            if previous.is_none() && difference {
                return Err("JCAMP line starts with a difference".into());
            }
            previous = Some(value);
            if checkpoint {
                if out.last() != Some(&value) {
                    return Err(format!("JCAMP Y checkpoint error at point {index}"));
                }
                checkpoint = false;
                continue;
            }
            if count > points - out.len() {
                return Err("JCAMP page exceeds its declared length".into());
            }
            for _ in 0..count {
                out.push(if difference {
                    out[out.len() - 1] + value
                } else {
                    value
                });
            }
        }
        if previous.is_none() {
            return Err("Missing JCAMP ordinates".into());
        }
        // Only a trailing DIF (possibly repeated) causes a one-point overlap.
        checkpoint = difference;
    }
    if out.len() != points {
        return Err(format!(
            "Expected {points} JCAMP points, found {}",
            out.len()
        ));
    }
    Ok(out)
}

/// Read a complex NTUPLES FID or an evenly spaced XYDATA/NTUPLES spectrum.
pub fn read(text: &str) -> Result<Dataset> {
    let mut headers = HashMap::new();
    let mut tables = Vec::new();
    let mut d_array_1: Option<f64> = None;
    let mut lines = text
        .trim_start_matches('\u{feff}')
        .split(['\n', '\r'])
        .map(|l| l.split("$$").next().unwrap().trim())
        .filter(|l| !l.is_empty())
        .peekable();
    while let Some(line) = lines.next() {
        let Some((key, value)) = line.strip_prefix("##").and_then(|s| s.split_once('=')) else {
            continue;
        };
        let key = key.to_ascii_uppercase().replace([' ', '_', '-'], "");
        let mut value = value.trim();
        if value.is_empty()
            && let Some(next) = lines.next_if(|s| !s.starts_with("##"))
        {
            value = next;
        }
        if matches!(key.as_str(), "DATATABLE" | "XYDATA") {
            let mut rows = Vec::new();
            while let Some(row) = lines.next_if(|s| !s.starts_with("##")) {
                rows.push(row);
            }
            tables.push((value.to_ascii_uppercase().replace(' ', ""), rows));
        } else if key == "$D" && value.starts_with('(') {
            let mut nums = Vec::new();
            while let Some(row) = lines.next_if(|s| !s.starts_with("##")) {
                for tok in row.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        nums.push(v);
                    }
                }
            }
            if let Some(&v) = nums.get(1)
                && v.is_finite()
                && v > 0.0
            {
                d_array_1 = Some(v);
            }
            headers.insert(key, value);
        } else {
            if key == "DATATYPE" && headers.contains_key("DATATYPE") {
                return Err("Multiple JCAMP blocks are unsupported".into());
            }
            headers.insert(key, value);
        }
    }
    let get = |key: &str| {
        headers
            .get(key)
            .copied()
            .unwrap_or("")
            .trim_matches(['<', '>'])
    };
    let processed = match get("DATATYPE").to_ascii_uppercase().as_str() {
        "NMR FID" => false,
        "NMR SPECTRUM" => true,
        _ => return Err("Expected a JCAMP NMR FID or spectrum".into()),
    };
    let tuples = !get("NTUPLES").is_empty();
    let field = |key: &str, i: usize| get(key).split(',').nth(i).unwrap_or("").trim();
    let x = |tuple_key: &str, xy_key: &str| {
        if tuples {
            field(tuple_key, 0)
        } else {
            get(xy_key)
        }
    };
    let points = x("VARDIM", "NPOINTS")
        .parse::<usize>()
        .map_err(|_| "Invalid JCAMP point count")?;
    // DUP can expand a tiny input into an arbitrarily long trace.
    if !(2..=16_777_216).contains(&points) {
        return Err(format!("Unsupported JCAMP trace length {points}"));
    }
    let first = number(x("FIRST", "FIRSTX"))?;
    let step = (number(x("LAST", "LASTX"))? - first) / (points - 1) as f64;
    let factor = |s: &str| if s.is_empty() { Ok(1.0) } else { number(s) };
    let x_factor = factor(x("FACTOR", "XFACTOR"))?;
    if !step.is_finite() || step == 0.0 || x_factor == 0.0 {
        return Err("Invalid JCAMP X spacing".into());
    }
    let mut real = None;
    let mut imaginary = None;
    for (descriptor, rows) in tables {
        let (symbol, target) = match descriptor.split(',').next().unwrap() {
            "(X++(R..R))" => ("R", &mut real),
            "(X++(Y..Y))" => ("Y", &mut real),
            "(X++(I..I))" => ("I", &mut imaginary),
            _ => return Err(format!("Unsupported JCAMP table {descriptor}")),
        };
        if target.is_some() {
            return Err(format!("Repeated JCAMP {symbol} page"));
        }
        let scale = if tuples {
            let index = get("SYMBOL")
                .split(',')
                .position(|s| s.trim().eq_ignore_ascii_case(symbol))
                .ok_or("Missing JCAMP variable symbol")?;
            factor(field("FACTOR", index))?
        } else {
            factor(get("YFACTOR"))?
        };
        let mut values = decode(&rows, points, first, step, x_factor)?;
        for v in &mut values {
            *v *= scale;
            if !v.is_finite() {
                return Err("JCAMP ordinate overflow".into());
            }
        }
        *target = Some(values);
    }
    let mut data: Vec<_> = real
        .ok_or("Missing JCAMP real page")?
        .into_iter()
        .map(C::from)
        .collect();
    if let Some(values) = imaginary {
        for (sample, value) in data.iter_mut().zip(values) {
            sample.im = value;
        }
    } else if !processed {
        return Err("Missing JCAMP imaginary FID page".into());
    }
    let frequency_mhz = number(get(".OBSERVEFREQUENCY"))?;
    if frequency_mhz <= 0.0 {
        return Err("Invalid JCAMP observe frequency".into());
    }
    let mut warnings = Vec::new();
    let mut axis = Axis {
        points,
        frequency_mhz,
        nucleus: crate::canonical_nucleus(get(".OBSERVENUCLEUS")).to_owned(),
        ..Axis::default()
    };
    let units = x("UNITS", "XUNITS").to_ascii_uppercase();
    if processed {
        let divisor = match units.as_str() {
            "HZ" => frequency_mhz,
            "PPM" => 1.0,
            _ => return Err(format!("Unsupported JCAMP spectrum units {units}")),
        };
        let delta = step / divisor;
        let mut left = first / divisor;
        if !get(".SHIFTREFERENCE").is_empty() {
            let index = number(field(".SHIFTREFERENCE", 2))?;
            left = number(field(".SHIFTREFERENCE", 3))? - (index - 1.0) * delta;
        }
        if step > 0.0 {
            data.reverse();
            left += delta * (points - 1) as f64;
        }
        axis.width_hz = delta.abs() * points as f64 * frequency_mhz;
        axis.center_ppm = left - delta.abs() * points as f64 / 2.0;
    } else {
        if !matches!(units.as_str(), "SECONDS" | "S" | "SEC") || step <= 0.0 {
            return Err("Expected increasing JCAMP FID times in seconds".into());
        }
        axis.width_hz = step.recip();
        axis.conjugate = true;
        if !get("$GRPDLY").is_empty() {
            axis.delay = number(get("$GRPDLY"))?.max(0.0);
        }
        if !get("$O1").is_empty() {
            let base = if get("$BF1").is_empty() {
                frequency_mhz
            } else {
                number(get("$BF1"))?
            };
            axis.center_ppm = number(get("$O1"))? / base;
        } else {
            warnings.push(
                "JCAMP FID has no carrier offset. Displayed shifts are relative to the carrier."
                    .into(),
            );
        }
    }
    if !axis.center_ppm.is_finite() || !axis.width_hz.is_finite() || axis.width_hz <= 0.0 {
        return Err("Invalid JCAMP axis calibration".into());
    }
    Ok(Dataset {
        vendor: "JCAMP-DX".into(),
        experiment: get(".PULSESEQUENCE").to_owned(),
        solvent: get(".SOLVENTNAME").to_owned(),
        axes: vec![axis],
        data,
        processed,
        assumed_tms_ppm: None,
        mixed_sign: None,
        array_step: None,
        proton_irradiation: None,
        scans: get("$NS").parse::<u32>().ok().filter(|&v| v > 0),
        receiver_gain: get("$RG")
            .parse::<f64>()
            .ok()
            .filter(|&v| v.is_finite() && v > 0.),
        relaxation_delay_s: get("$D1")
            .parse::<f64>()
            .ok()
            .filter(|&v| v.is_finite() && v > 0.)
            .or(d_array_1),
        warnings,
    })
}

/// Sanitize a single-line JCAMP-DX header value so embedded newlines, `##` label
/// prefixes, or `$$` comment markers (even `$$$`) cannot corrupt the exported file.
fn sanitize_header(text: &str, max_chars: usize) -> String {
    let mut s = text.replace(['\r', '\n'], " ");
    while s.contains("##") {
        s = s.replace("##", "# #");
    }
    while s.contains("$$") {
        s = s.replace("$$", "$ $");
    }
    let trimmed = s.trim();
    if trimmed.chars().count() <= max_chars {
        trimmed.to_owned()
    } else {
        trimmed.chars().take(max_chars).collect()
    }
}

fn fmt_affn_exp(v: f64, decimals: usize) -> String {
    format!("{v:.decimals$e}").replace('e', "E")
}

fn channel_scale(values: &[f64]) -> (f64, f64, f64) {
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    let mut max_abs = 0.0_f64;
    for &v in values {
        min_v = min_v.min(v);
        max_v = max_v.max(v);
        max_abs = max_abs.max(v.abs());
    }
    // Map peak amplitude near 1e8 so scaled samples fit comfortably within signed 32-bit
    // integers (for full TopSpin / Mnova / NMRium compatibility) with ~8 significant digits.
    let y_factor = if max_abs > 0.0 {
        max_abs / 100_000_000.0
    } else {
        1.0
    };
    (y_factor, min_v, max_v)
}

fn write_affn_table(out: &mut String, first_hz: f64, step_hz: f64, values: &[f64], y_factor: f64) {
    use std::fmt::Write as _;
    let x_decimals = if step_hz.abs() < 1e-2 { 6 } else { 4 };
    let inv = 1.0 / y_factor;
    // 5 values per row keeps every AFFN data line within the IUPAC JCAMP-DX 80-character limit.
    const PER_ROW: usize = 5;
    for (row_idx, chunk) in values.chunks(PER_ROW).enumerate() {
        let start = row_idx * PER_ROW;
        let x = first_hz - start as f64 * step_hz;
        let _ = write!(out, "{x:.x_decimals$}");
        for &v in chunk {
            let q = (v * inv).round() as i64;
            let _ = write!(out, " {q}");
        }
        out.push('\n');
    }
}

/// Export a processed 1D NMR spectrum in IUPAC JCAMP-DX 5.00 format (HZ abscissa +
/// `.SHIFT REFERENCE` per JCAMP-DX for NMR §5.3.1, <= 80-character AFFN lines).
///
/// Writes standard `##XYDATA=(X++(Y..Y))` for real-only spectra and
/// `##NTUPLES=NMR SPECTRUM` with declared page variable `N` and `(X++(R..R))` /
/// `(X++(I..I))` tables when non-zero imaginary data are present.
pub fn write(dataset: &Dataset, title: &str) -> Result<String> {
    use std::fmt::Write as _;
    if dataset.axes.len() != 1 {
        return Err("JCAMP-DX export supports 1D spectra only.".into());
    }
    if !dataset.processed {
        return Err("JCAMP-DX export requires a processed 1D spectrum.".into());
    }
    let axis = &dataset.axes[0];
    let n = axis.points;
    if n < 2 || dataset.data.len() < n {
        return Err("Insufficient points for JCAMP-DX export.".into());
    }
    if !axis.frequency_mhz.is_finite()
        || axis.frequency_mhz <= 0.0
        || !axis.width_hz.is_finite()
        || axis.width_hz <= 0.0
        || !axis.center_ppm.is_finite()
    {
        return Err("Invalid axis calibration for JCAMP-DX export.".into());
    }
    let nuc_raw = sanitize_header(axis.nucleus.trim_start_matches('^'), 16);
    if nuc_raw.is_empty() {
        return Err("Cannot export JCAMP-DX: observe nucleus is unknown.".into());
    }
    let nuc = format!("^{nuc_raw}");

    let slice = &dataset.data[..n];
    if slice.iter().any(|z| !z.re.is_finite() || !z.im.is_finite()) {
        return Err("Non-finite sample values cannot be exported to JCAMP-DX.".into());
    }

    let first_ppm = axis.ppm(0);
    let last_ppm = axis.ppm(n - 1);
    let first_hz = first_ppm * axis.frequency_mhz;
    let last_hz = last_ppm * axis.frequency_mhz;
    let step_hz = axis.step_ppm() * axis.frequency_mhz;
    let x_decimals = if step_hz.abs() < 1e-2 { 6 } else { 4 };

    let clean_title = sanitize_header(
        if title.trim().is_empty() {
            "ReNMR 1D NMR Spectrum"
        } else {
            title
        },
        68,
    );

    let real_vals: Vec<f64> = slice.iter().map(|z| z.re).collect();
    let has_imag = slice.iter().any(|z| z.im != 0.0);

    let mut out = String::with_capacity(n * 14 + 1024);
    writeln!(out, "##TITLE={clean_title}").unwrap();
    writeln!(out, "##JCAMP-DX=5.00").unwrap();
    writeln!(out, "##DATA TYPE=NMR SPECTRUM").unwrap();
    writeln!(
        out,
        "##DATA CLASS={}",
        if has_imag { "NTUPLES" } else { "XYDATA" }
    )
    .unwrap();
    writeln!(out, "##ORIGIN=ReNMR {}", env!("CARGO_PKG_VERSION")).unwrap();
    writeln!(out, "##OWNER=Exported by ReNMR").unwrap();
    writeln!(out, "##.OBSERVE NUCLEUS={nuc}").unwrap();
    writeln!(out, "##.OBSERVE FREQUENCY={:.8}", axis.frequency_mhz).unwrap();
    let exp = sanitize_header(&dataset.experiment, 56);
    if !exp.is_empty() {
        writeln!(out, "##.PULSE SEQUENCE={exp}").unwrap();
    }
    let sol = sanitize_header(&dataset.solvent, 56);
    if !sol.is_empty() {
        writeln!(out, "##.SOLVENT NAME={sol}").unwrap();
    }
    if let Some(d1) = dataset.relaxation_delay_s
        && d1.is_finite()
        && d1 > 0.0
    {
        writeln!(out, "##$D1={d1:.6}").unwrap();
    }
    let ref_name = if sol.is_empty() {
        "TMS".to_owned()
    } else {
        sol.clone()
    };
    writeln!(
        out,
        "##.SHIFT REFERENCE=INTERNAL, {ref_name}, 1, {first_ppm:.6}"
    )
    .unwrap();
    if let Some(ns) = dataset.scans {
        writeln!(out, "##.AVERAGES={ns}").unwrap();
        writeln!(out, "##$NS={ns}").unwrap();
    }
    if let Some(rg) = dataset.receiver_gain
        && rg.is_finite()
        && rg > 0.0
    {
        writeln!(out, "##$RG={rg:.6}").unwrap();
    }

    if has_imag {
        let imag_vals: Vec<f64> = slice.iter().map(|z| z.im).collect();
        let (r_fac, r_min, r_max) = channel_scale(&real_vals);
        let (i_fac, i_min, i_max) = channel_scale(&imag_vals);
        writeln!(out, "##NTUPLES=NMR SPECTRUM").unwrap();
        writeln!(
            out,
            "##VAR_NAME=FREQUENCY, SPECTRUM/REAL, SPECTRUM/IMAG, PAGE NUMBER"
        )
        .unwrap();
        writeln!(out, "##SYMBOL=X, R, I, N").unwrap();
        writeln!(out, "##VAR_TYPE=INDEPENDENT, DEPENDENT, DEPENDENT, PAGE").unwrap();
        writeln!(out, "##VAR_FORM=AFFN, AFFN, AFFN, AFFN").unwrap();
        writeln!(out, "##VAR_DIM={n}, {n}, {n}, 2").unwrap();
        writeln!(out, "##UNITS=HZ, ARBITRARY UNITS, ARBITRARY UNITS,").unwrap();
        writeln!(
            out,
            "##FIRST={first_hz:.x_decimals$}, {}, {}, 1",
            fmt_affn_exp(real_vals[0], 8),
            fmt_affn_exp(imag_vals[0], 8)
        )
        .unwrap();
        writeln!(
            out,
            "##LAST={last_hz:.x_decimals$}, {}, {}, 2",
            fmt_affn_exp(real_vals[n - 1], 8),
            fmt_affn_exp(imag_vals[n - 1], 8)
        )
        .unwrap();
        writeln!(
            out,
            "##MIN={last_hz:.x_decimals$}, {}, {}, 1",
            fmt_affn_exp(r_min, 8),
            fmt_affn_exp(i_min, 8)
        )
        .unwrap();
        writeln!(
            out,
            "##MAX={first_hz:.x_decimals$}, {}, {}, 2",
            fmt_affn_exp(r_max, 8),
            fmt_affn_exp(i_max, 8)
        )
        .unwrap();
        writeln!(
            out,
            "##FACTOR=1.0, {}, {}, 1",
            fmt_affn_exp(r_fac, 10),
            fmt_affn_exp(i_fac, 10)
        )
        .unwrap();
        writeln!(out, "##PAGE=N=1").unwrap();
        writeln!(out, "##DATA TABLE=(X++(R..R)), XYDATA").unwrap();
        write_affn_table(&mut out, first_hz, step_hz, &real_vals, r_fac);
        writeln!(out, "##PAGE=N=2").unwrap();
        writeln!(out, "##DATA TABLE=(X++(I..I)), XYDATA").unwrap();
        write_affn_table(&mut out, first_hz, step_hz, &imag_vals, i_fac);
        writeln!(out, "##END NTUPLES=NMR SPECTRUM").unwrap();
    } else {
        let (y_fac, y_min, y_max) = channel_scale(&real_vals);
        writeln!(out, "##XUNITS=HZ").unwrap();
        writeln!(out, "##YUNITS=ARBITRARY UNITS").unwrap();
        writeln!(out, "##FIRSTX={first_hz:.x_decimals$}").unwrap();
        writeln!(out, "##LASTX={last_hz:.x_decimals$}").unwrap();
        writeln!(out, "##NPOINTS={n}").unwrap();
        writeln!(out, "##XFACTOR=1.0").unwrap();
        writeln!(out, "##YFACTOR={}", fmt_affn_exp(y_fac, 10)).unwrap();
        writeln!(out, "##FIRSTY={}", fmt_affn_exp(real_vals[0], 8)).unwrap();
        writeln!(out, "##MAXY={}", fmt_affn_exp(y_max, 8)).unwrap();
        writeln!(out, "##MINY={}", fmt_affn_exp(y_min, 8)).unwrap();
        writeln!(out, "##XYDATA=(X++(Y..Y))").unwrap();
        write_affn_table(&mut out, first_hz, step_hz, &real_vals, y_fac);
    }
    writeln!(out, "##END=").unwrap();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zenodo_fids() {
        let meta = include_str!(
            "../../../fixtures/zenodo-24366286/4373-61-9__2-(M-tolyl)pyridine__PROTON__CDCl3__10__0.dx"
        );
        let para = include_str!(
            "../../../fixtures/zenodo-24366286/4467-06-5__2-(4-Methylphenyl)pyridine__PROTON__CDCl3__10__0.dx"
        );
        for (text, first, after_delay, last) in [
            (
                meta,
                C::new(33.2578125, 31.0546875),
                C::new(105825116.625, 89898759.515625),
                C::new(226468.9921875, 70293.5),
            ),
            (
                para,
                C::new(54.921875, 45.09375),
                C::new(170000945.9921875, 134617774.8359375),
                C::new(280328.015625, 60345.6171875),
            ),
        ] {
            let d = read(text).unwrap();
            assert!(!d.processed);
            assert_eq!(d.solvent, "CDCl3");
            assert_eq!(d.experiment, "zg30");
            assert_eq!(d.relaxation_delay_s, Some(1.0));
            let axis = &d.axes[0];
            assert_eq!(axis.nucleus, "1H");
            assert_eq!(axis.frequency_mhz, 400.272471667);
            assert_eq!(axis.center_ppm, 2471.667 / 400.27);
            assert!((axis.width_hz - 8196.72131147541).abs() < 1e-8);
            assert_eq!(axis.delay, 76.0);
            assert_eq!(axis.points, 32768);
            assert_eq!(d.data.len(), axis.points);
            assert_eq!(d.data[0], first);
            assert_eq!(d.data[76], after_delay);
            assert_eq!(d.data[32767], last);
        }
    }

    #[test]
    fn compressed_checkpoints_and_repetitions() {
        let rows = ["0AJU", "3DjTBV", "10@%", "11@"];
        let y = decode(&rows, 12, 0., 1., 1.).unwrap();
        assert_eq!(y, [1., 2., 3., 4., 3., 2., 2., 2., 2., 2., 0., 0.]);
    }

    const SPECTRUM: &str = "##DATA TYPE=NMR SPECTRUM
##.OBSERVE FREQUENCY=400
##.OBSERVE NUCLEUS=^1H
##NPOINTS=4
##FIRSTX=0
##LASTX=1200
##XUNITS=HZ
##.SHIFT REFERENCE=INTERNAL, CDCl3, 2, 7.26
##XFACTOR=400
##YFACTOR=0.5
##XYDATA=(X++(Y..Y))
0 1.0e+1 -0.2E1 $$ comment
2+3-4
##END=";

    #[test]
    fn nucleus_aliases_are_shared_by_import_and_prediction() {
        let mol = crate::structure::parse("CO").unwrap();
        for (label, canonical) in [
            ("proton", "1H"),
            ("PROTON", "1H"),
            ("Proton", "1H"),
            ("^1H", "1H"),
            ("H1", "1H"),
            ("¹H", "1H"),
            ("H", "1H"),
            ("Carbon13", "13C"),
            ("^13C", "13C"),
            ("C13", "13C"),
            ("¹³C", "13C"),
            ("C", "13C"),
        ] {
            let d = read(&SPECTRUM.replace("^1H", label)).unwrap();
            assert_eq!(d.axes[0].nucleus, canonical, "{label}");
            assert_eq!(
                mol.predict(label).unwrap().system.spins[0].count,
                if canonical == "1H" { 3 } else { 1 }
            );
        }
        for label in ["2H", "H2", "12C", "19F", "31P", "proton-decoupled", ""] {
            let d = read(&SPECTRUM.replace("^1H", label)).unwrap();
            assert_eq!(d.axes[0].nucleus, label);
            assert!(mol.predict(label).is_err());
        }
    }

    #[test]
    fn pgmea_smiles_selects_the_five_parent_proton_model() {
        let record = read(&SPECTRUM.replace("^1H", "proton")).unwrap();
        let pgmea = crate::structure::parse("CC(COC)OC(=O)C").unwrap();
        let model = pgmea.predict(&record.axes[0].nucleus).unwrap();
        assert_eq!(
            model.atom_ids,
            [vec![1], vec![2], vec![3], vec![5], vec![9]]
        );
        let counts: Vec<_> = model.system.spins.iter().map(|s| s.count).collect();
        assert_eq!(counts, [3, 1, 2, 3, 3]);
        assert!(pgmea.predict("").unwrap_err().contains("Missing nucleus"));
    }

    #[test]
    fn ascending_hz_spectrum() {
        let d = read(SPECTRUM).unwrap();
        assert!(d.processed);
        assert_eq!(d.axes[0].width_hz, 1600.);
        assert_eq!(d.axes[0].center_ppm, 7.26);
        assert_eq!(
            d.data.iter().map(|v| v.re).collect::<Vec<_>>(),
            [-2., 1.5, -1., 5.]
        );
    }

    #[test]
    fn complex_spectrum_uses_symbol_order_and_per_channel_factors() {
        let d = read(
            "##DATA TYPE=NMR SPECTRUM
##.OBSERVE FREQUENCY=100
##NTUPLES=NMR SPECTRUM
##SYMBOL=X,I,R
##VAR_DIM=3,3,3
##UNITS=PPM,A,U
##FACTOR=1,2,3
##FIRST=12,0,0
##LAST=10,0,0
##DATA TABLE=(X++(I..I)), XYDATA
12ABC
##DATA TABLE=(X++(R..R)), XYDATA
12def
##END=",
        )
        .unwrap();
        assert_eq!(d.axes[0].center_ppm, 10.5);
        assert_eq!(d.axes[0].width_hz, 300.);
        assert_eq!(
            d.data,
            [C::new(-12., 2.), C::new(-15., 4.), C::new(-18., 6.)]
        );
    }

    #[test]
    fn rejects_invalid_pages() {
        for rows in [
            &["0AJ", "1CD"][..],
            &["0A", "2BC"],
            &["0AU9"],
            &["0AJ"],
            &["0JAJ"],
            &["0?"],
            &["0A99999999999999999999999"],
        ] {
            assert!(decode(rows, 3, 0., 1., 1.).is_err(), "{rows:?}");
        }
        assert!(read(&SPECTRUM.replace("NMR SPECTRUM", "NMR FID")).is_err());
    }

    #[test]
    fn write_real_and_complex_1d_round_trips_losslessly() {
        let n = 1024usize;
        let axis = Axis {
            nucleus: "13C".into(),
            points: n,
            width_hz: 220.0 * 125.77,
            frequency_mhz: 125.77,
            center_ppm: 110.0,
            ..Axis::default()
        };
        let mut real_data = vec![C::new(0.0, 0.0); n];
        for (i, slot) in real_data.iter_mut().enumerate() {
            let p = axis.ppm(i);
            slot.re = 500.0 / (1.0 + ((p - 172.0) / 0.2).powi(2))
                - 320.0 / (1.0 + ((p - 42.0) / 0.2).powi(2));
        }
        let ds_real = Dataset {
            vendor: "Bruker".into(),
            experiment: "deptsp135\n##END=".into(),
            solvent: "CDCl3".into(),
            scans: Some(256),
            receiver_gain: Some(128.5),
            axes: vec![axis.clone()],
            data: real_data.clone(),
            processed: true,
            ..Default::default()
        };
        let text = write(&ds_real, "My\n##FAKE=1 $$$ title").expect("write real jcamp");
        assert!(text.contains("##DATA CLASS=XYDATA"));
        assert!(text.contains("##XUNITS=HZ"));
        assert!(text.contains("##.SHIFT REFERENCE=INTERNAL, CDCl3, 1,"));
        assert!(text.contains("##.AVERAGES=256"));
        assert!(!text.contains("\n##FAKE="));
        assert!(!text.contains("$$"));
        assert!(
            text.lines().all(|l| l.len() <= 80),
            "every JCAMP line must be <= 80 chars"
        );
        let back = read(&text).expect("read back real jcamp");
        assert!(back.processed);
        assert_eq!(back.axes[0].nucleus, "13C");
        assert_eq!(back.axes[0].points, n);
        assert!((back.axes[0].center_ppm - axis.center_ppm).abs() < 1e-5);
        assert!((back.axes[0].width_hz - axis.width_hz).abs() < 1e-2);
        assert_eq!(back.scans, Some(256));
        assert_eq!(back.solvent, "CDCl3");
        for (a, b) in ds_real.data.iter().zip(&back.data) {
            assert!(
                (a.re - b.re).abs() < 1e-4,
                "re mismatch: {} vs {}",
                a.re,
                b.re
            );
        }

        // Complex 1D spectrum round-trips BOTH real and imaginary channels via NTUPLES with declared N
        let mut cplx_data = real_data;
        for (i, slot) in cplx_data.iter_mut().enumerate() {
            let p = axis.ppm(i);
            slot.im = 200.0 * ((p - 172.0) / 0.2) / (1.0 + ((p - 172.0) / 0.2).powi(2));
        }
        let ds_cplx = Dataset {
            data: cplx_data,
            ..ds_real.clone()
        };
        let cplx_text = write(&ds_cplx, "Complex 13C").expect("write complex jcamp");
        assert!(cplx_text.contains("##DATA CLASS=NTUPLES"));
        assert!(cplx_text.contains("##SYMBOL=X, R, I, N"));
        assert!(cplx_text.contains("##DATA TABLE=(X++(R..R)), XYDATA"));
        assert!(
            cplx_text.lines().all(|l| l.len() <= 80),
            "every NTUPLES line must be <= 80 chars"
        );
        let back_cplx = read(&cplx_text).expect("read back complex jcamp");
        for (a, b) in ds_cplx.data.iter().zip(&back_cplx.data) {
            assert!((a.re - b.re).abs() < 1e-4);
            assert!((a.im - b.im).abs() < 1e-4);
        }

        // Reject raw FID, 2D, unknown nucleus, and NaN
        let mut raw = ds_real.clone();
        raw.processed = false;
        assert!(write(&raw, "raw").is_err());
        let mut no_nuc = ds_real.clone();
        no_nuc.axes[0].nucleus.clear();
        assert!(write(&no_nuc, "nonuc").is_err());
        let mut two_d = ds_real.clone();
        two_d.axes.push(axis);
        assert!(write(&two_d, "2d").is_err());
        let mut bad = ds_real;
        bad.data[10].re = f64::NAN;
        assert!(write(&bad, "nan").is_err());
    }
}
