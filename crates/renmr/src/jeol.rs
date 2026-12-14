//! JEOL Delta JDF time-domain data. Layout reference:
//! <https://openreadout.github.io/openreadout/formats/jeol-jdf.html>.
use crate::{Axis, C, Dataset, Mode, Result};

/// Each symmetric FIR stage delays its input by half the tap span before
/// downsampling. Carry that delay forward in the next stage's sample units.
/// The interpretation of "orders" as tap counts is inferred, see
/// <https://openreadout.github.io/openreadout/guides/nmr.html>.
fn group_delay(orders: &str, factors: &str) -> Option<f64> {
    let mut taps = orders.split_whitespace();
    let stages = taps.next()?.parse::<usize>().ok()?;
    let mut rates = factors.split_whitespace();
    let mut delay = 0.;
    for _ in 0..stages {
        let length = taps.next()?.parse::<u32>().ok()?;
        let decimation = rates.next()?.parse::<u32>().ok()?;
        if length == 0 || decimation == 0 {
            return None;
        }
        delay = (delay + f64::from(length - 1) * 0.5) / f64::from(decimation);
    }
    (stages > 0 && taps.next().is_none() && rates.next().is_none()).then_some(delay)
}

/// Read a linear 1D or uniformly sampled, 32 × 32 tiled 2D acquisition.
/// Preserve the two stored quadratures, including the sign of the imaginary plane.
pub fn read(bytes: &[u8]) -> Result<Dataset> {
    // Header numbers are always big-endian. The flag applies to records and samples.
    let h = bytes.get(..1360).ok_or("Truncated JDF header")?;
    if &h[..8] != b"JEOL.NMR" || h[9] != 1 || h[8] > 1 {
        return Err("Invalid or unsupported JDF header".into());
    }
    let little = h[8] == 1;
    let header = |i: usize| u32::from_be_bytes(h[i..i + 4].try_into().unwrap()) as usize;
    let dims = h[12] as usize;
    if !matches!(dims, 1 | 2) || h[14] & 63 != h[12] {
        return Err("Unsupported JDF dimensions or submatrix layout".into());
    }
    let size = match h[14] >> 6 {
        0 => 8,
        1 => 4,
        _ => return Err("Unsupported JDF sample type".into()),
    };
    if header(172) != 0 {
        return Err("Listed or nonuniform JDF axes are unsupported".into());
    }

    let word = |b: &[u8]| {
        let a = b[..4].try_into().unwrap();
        if little {
            u32::from_le_bytes(a)
        } else {
            u32::from_be_bytes(a)
        }
    };
    let double = |b: &[u8]| {
        let a = b[..8].try_into().unwrap();
        if little {
            f64::from_le_bytes(a)
        } else {
            f64::from_be_bytes(a)
        }
    };
    let data_start = header(1284);
    let param_start = header(1212);
    let params = bytes
        .get(param_start..data_start)
        .and_then(|s| s.get(..header(1216)))
        .filter(|p| param_start >= h.len() && p.len() >= 16)
        .ok_or("Invalid JDF parameter bounds")?;
    let (records, remainder) = params[16..].as_chunks::<64>();
    let count = word(&params[8..]).checked_sub(word(&params[4..]));
    if word(params) != 64
        || word(&params[12..]) as usize != records.len() * 64
        || count.and_then(|n| n.checked_add(1)) != Some(records.len() as u32)
        || !remainder.is_empty()
    {
        return Err("Invalid JDF parameter table".into());
    }
    let record = |name: &str| {
        records.iter().find(|r| {
            r[36..]
                .split(|&c| c == 0 || c == b' ')
                .next()
                .unwrap()
                .eq_ignore_ascii_case(name.as_bytes())
        })
    };
    let text = |name: &str| {
        record(name)
            .filter(|r| word(&r[32..]) == 0)
            .map(|r| {
                String::from_utf8_lossy(&r[16..32])
                    .trim_matches([' ', '\0'])
                    .to_owned()
            })
            .unwrap_or_default()
    };
    let number = |name: &str, unit: u8| -> Result<f64> {
        let r = record(name).ok_or_else(|| format!("Missing JDF {name}"))?;
        if r[7] != unit || r[6] & 15 != 1 {
            return Err(format!("Unexpected units for JDF {name}"));
        }
        let value = match word(&r[32..]) {
            1 => word(&r[16..]) as i32 as f64,
            2 => double(&r[16..]),
            _ => return Err(format!("Invalid JDF numeric parameter {name}")),
        };
        let scale = [r[4], r[5]];
        let scale = if little {
            i16::from_le_bytes(scale)
        } else {
            i16::from_be_bytes(scale)
        };
        // A signed prefix of +1 denotes milli and −1 denotes kilo.
        let exponent = i32::from(scale) - 3 * i32::from((r[6] as i8) >> 4);
        Ok(value * 10f64.powi(exponent))
    };

    let experiment = text("experiment");
    let indirect = match &h[24..24 + dims] {
        [3] => Mode::Direct,
        [3, 1] | [4, 4] => Mode::Qf,
        // Four planes alone cannot distinguish States from echo/antiecho.
        [3, 3] if experiment.eq_ignore_ascii_case("hsqc_dec_en.jxp") => Mode::EchoAntiecho,
        _ => return Err("Unsupported or ambiguous JDF quadrature".into()),
    };
    let pairs = if indirect == Mode::EchoAntiecho { 2 } else { 1 };
    let mut axes = Vec::new();
    let mut stored = [1, 1];
    let mut start = [0, 0];
    for (i, label) in ["X", "Y"].into_iter().take(dims).enumerate() {
        if h[33 + 2 * i] != 28 {
            return Err("Expected time-domain JDF axes in seconds".into());
        }
        stored[i] = header(176 + 4 * i);
        start[i] = header(208 + 4 * i);
        let last = header(240 + 4 * i);
        if start[i] > last || last >= stored[i] || (dims == 2 && !stored[i].is_multiple_of(32)) {
            return Err(format!("Invalid JDF {label} point range or tile size"));
        }
        let nucleus = text(&format!("{label}_DOMAIN"));
        let nucleus = crate::canonical_nucleus(&nucleus);
        let width_hz = number(&format!("{label}_SWEEP"), 13)?;
        let frequency_mhz = number(&format!("{label}_FREQ"), 13)? / 1e6;
        let center_ppm = number(&format!("{label}_OFFSET"), 26)?;
        if nucleus.is_empty()
            || !width_hz.is_finite()
            || width_hz <= 0.0
            || !frequency_mhz.is_finite()
            || frequency_mhz <= 0.0
            || !center_ppm.is_finite()
        {
            return Err(format!("Invalid JDF {label} acquisition parameters"));
        }
        axes.push(Axis {
            nucleus: nucleus.to_owned(),
            points: last - start[i] + 1,
            width_hz,
            frequency_mhz,
            center_ppm,
            mode: if i == 0 { Mode::Direct } else { indirect },
            ..Axis::default()
        });
    }

    let plane = stored[0]
        .checked_mul(stored[1])
        .ok_or("JDF point count overflow")?;
    let length = plane
        .checked_mul(size * 2 * pairs)
        .ok_or("JDF data length overflow")?;
    if u64::from_be_bytes(h[1288..1296].try_into().unwrap()) != length as u64 {
        return Err("JDF data length disagrees with dimensions".into());
    }
    let samples = bytes[data_start..]
        .get(..length)
        .ok_or("Truncated JDF sample data")?;
    let sample = |j: usize| {
        let s = &samples[j * size..];
        if size == 4 {
            f32::from_bits(word(s)) as f64
        } else {
            double(s)
        }
    };
    let rows = axes.get(1).map_or(1, |a| a.points);
    let mut data = Vec::with_capacity(rows * axes[0].points * pairs);
    for y in start[1]..start[1] + rows {
        for pair in 0..pairs {
            for x in start[0]..start[0] + axes[0].points {
                let index = if dims == 1 {
                    x
                } else {
                    let tile = (y / 32) * (stored[0] / 32) + x / 32;
                    tile * 1024 + (y % 32) * 32 + x % 32
                } + 2 * pair * plane;
                let point = C::new(sample(index), sample(index + plane));
                if !point.is_finite() {
                    return Err("Non-finite JDF sample".into());
                }
                data.push(point);
            }
        }
    }
    let mut warnings = Vec::new();
    if text("digital_filter").eq_ignore_ascii_case("true") {
        if start[0] == 0
            && let Some(delay) = group_delay(&text("orders"), &text("factors"))
            && delay.round() < axes[0].points as f64
        {
            axes[0].delay = delay;
            warnings.push(format!(
                "JEOL filter delay estimated at {delay:.4} points from filter stages. Verify phase."
            ));
        } else {
            warnings.push(
                "JEOL digital filter detected. Group delay is unknown and uncorrected.".into(),
            );
        }
    }
    Ok(Dataset {
        vendor: "JEOL".into(),
        experiment,
        solvent: text("solvent"),
        axes,
        data,
        warnings,
        ..Dataset::default()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const PROTON: &[u8] = include_bytes!("../../../fixtures/jeol/1H.jdf");

    #[test]
    fn gallic_acid_raw_planes_and_calibration() {
        let d = read(PROTON).unwrap();
        assert!(!d.processed);
        assert_eq!(d.experiment, "proton.jxp");
        assert_eq!(d.solvent, "DMSO-D6");
        assert_eq!(d.axes.len(), 1);
        let x = &d.axes[0];
        assert_eq!(x.nucleus, "1H");
        assert_eq!(x.points, 32768);
        assert!((x.frequency_mhz - 399.78219837825).abs() < 1e-10);
        assert_eq!(x.width_hz, 10016.02564102564);
        assert_eq!(x.center_ppm, 7.0);
        assert!(!x.conjugate);
        assert_eq!(x.delay, 19.65625);
        assert_eq!(d.data.len(), x.points);
        assert_eq!(
            d.data[0],
            C::new(8.124009552102997e-6, 2.0803489709401233e-6)
        );
        assert_eq!(d.data[35], C::new(-18.097102015944156, 6.837710974692284));
        assert!(d.warnings[0].contains("delay"));
    }

    #[test]
    fn incomplete_filter_metadata_does_not_imply_a_correction() {
        for (orders, rates) in [
            ("2 54 73", "8"),
            ("0", ""),
            ("2 54", "8 2"),
            ("1 0", "8"),
            ("1 54", "0"),
            ("1 54 73", "8"),
            ("2 54 73", "8 2 2"),
        ] {
            assert!(group_delay(orders, rates).is_none());
        }
    }

    #[test]
    fn tiled_big_endian_f32_and_valid_window() {
        // Four 32×32 tiles per plane. Keep only the four points at their junction.
        let mut b = vec![0; 2048];
        b[..8].copy_from_slice(b"JEOL.NMR");
        b[9] = 1;
        b[12] = 2;
        b[14] = 0x42;
        b[24..26].copy_from_slice(&[3, 3]);
        b[32..36].copy_from_slice(&[1, 28, 1, 28]);
        for (offset, value) in [
            (176, 64u32),
            (180, 64),
            (208, 31),
            (212, 31),
            (240, 32),
            (244, 32),
            (1212, 1360),
            (1216, 16 + 9 * 64),
            (1284, 2048),
            (1292, 4096 * 4 * 4),
            (1360, 64),
            (1368, 8),
            (1372, 9 * 64),
        ] {
            b[offset..offset + 4].copy_from_slice(&value.to_be_bytes());
        }
        for (record, name) in b[1376..].as_chunks_mut::<64>().0.iter_mut().zip([
            "experiment",
            "X_DOMAIN",
            "Y_DOMAIN",
            "X_FREQ",
            "Y_FREQ",
            "X_SWEEP",
            "Y_SWEEP",
            "X_OFFSET",
            "Y_OFFSET",
        ]) {
            record[36..36 + name.len()].copy_from_slice(name.as_bytes());
            let text = match name {
                "experiment" => "hsqc_dec_en.jxp",
                "X_DOMAIN" => "proton",
                "Y_DOMAIN" => "Carbon13",
                _ => {
                    record[6] = 1;
                    record[7] = if name.ends_with("OFFSET") { 26 } else { 13 };
                    record[16..24].copy_from_slice(&100.0f64.to_be_bytes());
                    record[35] = 2;
                    continue;
                }
            };
            record[16..16 + text.len()].copy_from_slice(text.as_bytes());
        }
        for j in 0..4096 * 4 {
            b.extend_from_slice(&(j as f32).to_be_bytes());
        }
        let d = read(&b).unwrap();
        assert_eq!(d.axes[0].nucleus, "1H");
        assert_eq!(d.axes[1].mode, Mode::EchoAntiecho);
        assert_eq!(d.axes[1].points, 2);
        assert_eq!(d.axes[1].nucleus, "13C");
        let expected = [1023, 2016, 9215, 10208, 2079, 3072, 10271, 11264];
        assert_eq!(
            d.data,
            expected.map(|v| C::new(v as f64, (v + 4096) as f64))
        );

        b[1376 + 16] = b'?';
        assert!(read(&b).is_err());
        b[24..26].copy_from_slice(&[4, 4]);
        b[1292..1296].copy_from_slice(&(4096u32 * 4 * 2).to_be_bytes());
        b.truncate(2048 + 4096 * 4 * 2);
        let d = read(&b).unwrap();
        assert_eq!(d.axes[1].mode, Mode::Qf);
        assert_eq!(d.data.len(), 4);
        assert_eq!(d.data[2], C::new(2079.0, 6175.0));
    }

    #[test]
    fn rejects_truncated_processed_and_unsupported_data() {
        for end in [8, 1359, 2048, 540671] {
            assert!(read(&PROTON[..end]).is_err());
        }
        for (i, value) in [
            (0, 0),
            (8, 2),
            (14, 12),
            (24, 2),
            (33, 26),
            (172, 1),
            (208, 1),
            (1212, 255),
            (1295, 1),
        ] {
            let mut b = PROTON.to_owned();
            b[i] = value;
            assert!(read(&b).is_err(), "header byte {i}");
        }
        let mut b = PROTON.to_owned();
        b[16384..16392].copy_from_slice(&f64::NAN.to_le_bytes());
        assert!(read(&b).is_err());
    }
}
