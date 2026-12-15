//! TopSpin/XWinNMR acquisition directories and tiled processed data.
//! https://nmr.chem.ucsb.edu/docs/Bruker_NMR_Manuals/processing-reference_v007.pdf
use crate::{Axis, C, Dataset, Mode, Result};
use std::collections::HashMap;

struct Params(HashMap<String, String>);
impl Params {
    fn parse(b: &[u8]) -> Self {
        Self(
            String::from_utf8_lossy(b)
                .lines()
                .filter_map(|line| {
                    let (k, v) = line.strip_prefix("##$")?.split_once('=')?;
                    Some((
                        k.to_string(),
                        v.split("$$")
                            .next()?
                            .trim()
                            .trim_matches(['<', '>'])
                            .to_owned(),
                    ))
                })
                .collect(),
        )
    }
    fn parse_d1(b: &[u8]) -> Option<f64> {
        let text = String::from_utf8_lossy(b);
        let mut lines = text.lines();
        while let Some(line) = lines.next() {
            if let Some(rest) = line.strip_prefix("##$D=")
                && rest.contains('(')
            {
                let mut vals = Vec::new();
                for next in lines.by_ref() {
                    if next.starts_with("##") {
                        break;
                    }
                    for tok in next.split_whitespace() {
                        if let Ok(v) = tok.parse::<f64>() {
                            vals.push(v);
                            if vals.len() >= 2 {
                                return vals.get(1).copied().filter(|v| v.is_finite() && *v > 0.0);
                            }
                        }
                    }
                }
            }
        }
        None
    }
    fn text(&self, k: &str) -> String {
        self.0.get(k).cloned().unwrap_or_default()
    }
    fn num<T: std::str::FromStr>(&self, k: &str) -> Result<T> {
        self.0
            .get(k)
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| format!("Bruker: missing or invalid {k}"))
    }
    fn size(&self, k: &str) -> Result<usize> {
        let n = self.num(k)?;
        if !(1..=134217728).contains(&n) {
            return Err(format!("Invalid {k} ({n})"));
        }
        Ok(n)
    }
    fn axis(&self, processed: bool) -> Result<Axis> {
        let (nucleus, points, width_hz, frequency_mhz, center_ppm) = if processed {
            let sf: f64 = self.num("SF")?;
            let w: f64 = self.num("SW_p")?;
            (
                self.text("AXNUC"),
                self.size("SI")?,
                w,
                sf,
                self.num::<f64>("OFFSET")? - w / (2. * sf),
            )
        } else {
            let sf: f64 = self.num("BF1").or_else(|_| self.num("SFO1"))?;
            let width = self
                .num("SW_h")
                .or_else(|_| self.num::<f64>("SW").map(|x| x * sf))?;
            (
                self.text("NUC1"),
                self.size("TD")?,
                width,
                sf,
                self.num::<f64>("O1")? / sf,
            )
        };
        Ok(Axis {
            nucleus: crate::canonical_nucleus(&nucleus).to_owned(),
            points,
            width_hz,
            frequency_mhz,
            center_ppm,
            conjugate: !processed,
            ..Axis::default()
        })
    }
}
pub fn read(files: &[(&str, &[u8])]) -> Result<Dataset> {
    let get = |k: &str| {
        files
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(k))
            .map(|x| x.1)
    };
    let required =
        |k: &str| get(k).ok_or_else(|| format!("Bruker: missing {k} in selected folder"));
    let processed = get("procs").is_some() && get("acqus").is_none();
    let (p, q, one, two, order, dtype) = if processed {
        ("procs", "proc2s", "1r", "2rr", "BYTORDP", "DTYPP")
    } else {
        ("acqus", "acqu2s", "fid", "ser", "BYTORDA", "DTYPA")
    };
    if get(if processed { "proc3s" } else { "acqu3s" }).is_some() {
        return Err("Bruker: acquisitions above 2D are unsupported".into());
    }
    let par = Params::parse(required(p)?);
    let is2 = get(two).is_some();
    let raw = required(if is2 { two } else { one })?;
    let big = match par.num::<u8>(order)? {
        0 => false,
        1 => true,
        _ => return Err("Invalid Bruker byte order".into()),
    };
    let kind = if par.0.contains_key(dtype) {
        par.num::<u8>(dtype)?
    } else {
        0
    };
    let size = match kind {
        0 | 1 => 4,
        2 => 8,
        _ => return Err("Unknown Bruker numeric type".into()),
    };
    let factor = if processed {
        2f64.powi(par.num("NC_proc").unwrap_or(0))
    } else {
        1.
    };
    let value = |pos: usize| {
        let b = &raw[pos * size..(pos + 1) * size];
        let v = if size == 8 {
            let a = b.try_into().unwrap();
            if big {
                f64::from_be_bytes(a)
            } else {
                f64::from_le_bytes(a)
            }
        } else {
            let a = b.try_into().unwrap();
            let x = if big {
                u32::from_be_bytes(a)
            } else {
                u32::from_le_bytes(a)
            };
            if kind == 1 {
                f32::from_bits(x) as f64
            } else {
                x as i32 as f64
            }
        };
        factor * v
    };
    let mut out = Dataset {
        vendor: "Bruker".into(),
        experiment: par.text("PULPROG"),
        solvent: par.text("SOLVENT"),
        scans: par.num::<u32>("NS").ok().filter(|&v| v > 0),
        receiver_gain: par
            .num::<f64>("RG")
            .ok()
            .filter(|&v| v.is_finite() && v > 0.),
        relaxation_delay_s: if !processed {
            Params::parse_d1(required(p)?)
        } else {
            None
        },
        processed,
        ..Default::default()
    };
    let mut x = par.axis(processed)?;
    let cols = x.points;
    let mut rows = 1;
    let mut tile_y = 1;
    if is2 {
        let other = Params::parse(required(q)?);
        let mut y = other.axis(processed)?;
        rows = y.points;
        if processed {
            tile_y = other.size("XDIM").unwrap_or(rows)
        } else {
            y.mode = match other.num::<u8>("FnMODE")? {
                1 => Mode::Qf,
                3 => Mode::Tppi,
                4 => Mode::States,
                5 => Mode::StatesTppi,
                6 => Mode::EchoAntiecho,
                n => return Err(format!("Unsupported or unspecified Bruker FnMODE {n}")),
            };
            if matches!(y.mode, Mode::States | Mode::StatesTppi | Mode::EchoAntiecho) {
                if rows % 2 != 0 {
                    return Err("Incomplete indirect quadrature pair".into());
                }
                y.points /= 2;
            }
            if y.mode == Mode::Tppi {
                y.width_hz /= 2.;
            }
            if y.nucleus == x.nucleus {
                y.center_ppm = x.center_ppm
            } else if let Ok(carrier) = other.num::<f64>("SFO1") {
                y.center_ppm = (carrier - y.frequency_mhz) * 1e6 / y.frequency_mhz;
            }
        }
        out.axes.push(y);
    }
    let words = raw.len() / size;
    if cols.checked_mul(rows).is_none_or(|n| n > words) || raw.len() % size != 0 {
        return Err(format!(
            "Truncated Bruker data, expected {rows} × {cols} values"
        ));
    }
    if processed {
        let tx = par.size("XDIM").unwrap_or(cols).min(cols);
        let ty = tile_y.min(rows);
        let tiles = cols.div_ceil(tx);
        let stride = tiles * tx;
        if rows.div_ceil(ty) * ty > words / stride {
            return Err("Truncated Bruker submatrix".into());
        }
        for j in 0..rows {
            for i in 0..cols {
                let idx = ((j / ty) * tiles + i / tx) * tx * ty + (j % ty) * tx + i % tx;
                out.data.push(C::new(value(idx), 0.));
            }
        }
    } else {
        if cols % 2 != 0 || par.num::<u8>("AQ_mod") == Ok(0) {
            return Err("Expected complex Bruker FID pairs".into());
        }
        if par.num::<usize>("FnTYPE").unwrap_or(0) != 0 {
            return Err("Nonuniform Bruker sampling requires reconstruction".into());
        }
        let stride = if words == rows * cols {
            cols
        } else {
            cols.next_multiple_of(1024 / size)
        };
        if (rows - 1) * stride + cols > words {
            return Err("Bruker data length disagrees with acquisition parameters".into());
        }
        if words > rows * stride {
            // Some ser files reserve more indirect increments than were acquired.
            // Only the all-zero, complete records after TD can be ignored.
            let suffix = &raw[rows * stride * size..];
            if !is2 || !words.is_multiple_of(stride) || suffix.iter().any(|&v| v != 0) {
                return Err("Bruker data length disagrees with acquisition parameters".into());
            }
            out.warnings.push(format!(
                "Used {rows} acquired rows. Ignored {} zero-filled records after acqu2s TD.",
                words / stride - rows
            ));
        }
        x.points /= 2;
        x.delay = par.num::<f64>("GRPDLY").unwrap_or(-1.);
        if x.delay < 0. {
            x.delay = 0.;
            let decim = par.num::<u32>("DECIM").unwrap_or(0);
            let dsp = par.num::<u32>("DSPFVS").unwrap_or(0);
            let d = decim as f64;
            // Legacy delays in complex samples. Cambridge CS, Appendix A,
            // gives the filter length in units of 1 / (2 * DECIM).
            // https://nietlispach.bioc.cam.ac.uk/sites/default/files/cambridge_cs_embo2019.pdf#page=22
            let known_decimation = decim.is_power_of_two()
                || (decim.is_multiple_of(3) && (decim / 3).is_power_of_two());
            if par.num::<i32>("DIGMOD").unwrap_or(1) == 0 {
                x.delay = 0.;
            } else if dsp == 20 && decim == 2080 {
                x.delay = 282814. / (2. * d);
            } else if dsp == 13 && (2..=96).contains(&decim) && known_decimation {
                x.delay = 3. - 0.5 / d;
            } else if (10..=12).contains(&dsp) && (2..=2048).contains(&decim) && known_decimation {
                x.delay = match (dsp, decim) {
                    (10, 2) => 44.75,
                    (10, 3) => 33.5,
                    (10, _) if decim.is_power_of_two() => 70.5 - 15.5 / d,
                    (10, _) => 61. + 2. / 3. - 15.5 / d,
                    // Firmware 11 and 12 differ only at 16, 32 and 64.
                    (11, 16 | 32 | 64) => 73.25 - 16. / d,
                    (12, 16 | 32 | 64) => 72.625 - 16. / d,
                    (_, 2) => 46.,
                    (_, 3) => 36.5,
                    (_, 4) => 48.,
                    (_, 6) => 301. / 6.,
                    (_, 8) => 53.25,
                    (_, 12) => 69.5,
                    (_, 24) => 1684. / 24.,
                    (_, 48) => 70.5,
                    (_, 96) => 6784. / 96.,
                    _ if decim.is_power_of_two() => 72. + 64. / d,
                    _ => 72. - 128. / d,
                };
            } else if decim != 1 {
                out.warnings.push(
                    "Digital filter delay unavailable. Verify phase before interpreting.".into(),
                );
            }
        }
        out.data.reserve(rows * x.points);
        for j in 0..rows {
            let start = j * stride;
            out.data.extend(
                (start..start + cols)
                    .step_by(2)
                    .map(|i| C::new(value(i), value(i + 1))),
            );
        }
    }
    out.axes.insert(0, x);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preallocated_ser_accepts_only_whole_zero_rows_beyond_acqu2s_td() {
        let acqus = b"##$BYTORDA= 0\n##$TD= 256\n##$BF1= 500\n##$O1= 2350\n##$NUC1= <1H>\n##$SW_h= 7000\n##$GRPDLY= 0";
        let acqu2s =
            b"##$TD= 3\n##$BF1= 125\n##$O1= 10000\n##$NUC1= <13C>\n##$SW_h= 22000\n##$FnMODE= 1";
        let load = |ser: &[u8]| read(&[("acqus", acqus), ("acqu2s", acqu2s), ("ser", ser)]);
        let mut ser = vec![0; 4 * 1024];
        ser[2 * 1024] = 71;
        let data = load(&ser).unwrap();
        assert_eq!(data.axes[1].points, 3);
        assert_eq!(data.data.len(), 3 * 128);
        assert_eq!(data.data[2 * 128].re, 71.);
        assert!(data.warnings[0].contains("zero"));
        assert!(load(&ser[..3 * 1024]).unwrap().warnings.is_empty());
        assert!(load(&ser[..3 * 1024 + 4]).is_err());
        assert!(read(&[("acqus", acqus), ("fid", &ser[..2048])]).is_err());
        ser[4 * 1024 - 1] = 1;
        assert!(load(&ser).is_err());
    }

    #[test]
    fn legacy_filter_delays_depend_on_firmware_and_decimation() {
        let load = |dsp, decim, extra| {
            let acqus = format!(
                "##$BYTORDA= 1\n##$TD= 256\n##$BF1= 500\n##$O1= 2350\n##$NUC1= <1H>\n\
                 ##$SW_h= 7000\n##$DECIM= {decim}\n##$DSPFVS= {dsp}\n{extra}"
            );
            read(&[("acqus", acqus.as_bytes()), ("fid", &[0; 1024])]).unwrap()
        };
        for (dsp, decim, delay) in [
            (11, 16, 72.25),
            (12, 16, 71.625),
            (12, 24, 70.16666666666667),
            (11, 32, 72.75),
            (12, 32, 72.125),
            (12, 192, 71.33333333333333),
            (11, 512, 72.125),
            (13, 96, 575. / 192.),
            (20, 2080, 282814. / 4160.),
        ] {
            let data = load(dsp, decim, "");
            assert_eq!(data.axes[0].delay, delay, "DSPFVS={dsp} DECIM={decim}");
            assert!(data.warnings.is_empty());
        }
        assert_eq!(load(12, 24, "##$GRPDLY= 67.5").axes[0].delay, 67.5);
        assert_eq!(load(12, 24, "##$GRPDLY= 0").axes[0].delay, 0.);
        assert_eq!(load(12, 24, "##$DIGMOD= 0").axes[0].delay, 0.);
        assert!(!load(12, 25, "").warnings.is_empty());
        assert!(!load(13, 25, "").warnings.is_empty());
        assert!(!load(20, 24, "").warnings.is_empty());
    }
}
