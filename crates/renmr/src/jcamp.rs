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
        scans: get("$NS").parse::<u32>().ok().filter(|&v| v > 0),
        receiver_gain: get("$RG")
            .parse::<f64>()
            .ok()
            .filter(|&v| v.is_finite() && v > 0.),
        warnings,
    })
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
}
