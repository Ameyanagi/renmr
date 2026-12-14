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
        if (rows - 1) * stride + cols > words || words > rows * stride {
            return Err("Bruker data length disagrees with acquisition parameters".into());
        }
        x.points /= 2;
        x.delay = par.num::<f64>("GRPDLY").unwrap_or(-1.);
        if x.delay < 0. {
            x.delay = 0.;
            let decim = par.num::<u32>("DECIM").unwrap_or(0);
            let dsp = par.num::<u32>("DSPFVS").unwrap_or(0);
            let d = decim as f64;
            // Legacy DRX group delays in complex samples. The two DSPFVS
            // 10 filter families differ in the final stage of decimation.
            if par.num::<i32>("DIGMOD").unwrap_or(1) == 0 {
                x.delay = 0.;
            } else if dsp == 13 && (2..=64).contains(&decim) {
                x.delay = 3. - 0.5 / d;
            } else if dsp == 10
                && (2..=2048).contains(&decim)
                && (decim.is_power_of_two()
                    || (decim.is_multiple_of(3) && (decim / 3).is_power_of_two()))
            {
                x.delay = match decim {
                    2 => 44.75,
                    3 => 33.5,
                    _ if decim.is_power_of_two() => 70.5 - 15.5 / d,
                    _ => 61. + 2. / 3. - 15.5 / d,
                };
            } else if par.num::<i32>("DIGMOD").unwrap_or(1) != 0 && decim != 1 {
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
