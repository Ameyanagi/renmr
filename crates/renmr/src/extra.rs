//! NMRPipe, UCSF (Sparky) and Magritek Spinsolve import.
use crate::{Axis, C, Dataset, Mode, Result};

mod pipe;
mod spinsolve;

#[cfg(test)]
mod tests;

pub fn recognizes(name: &str, bytes: &[u8]) -> bool {
    bytes.starts_with(b"UCSF NMR")
        || pipe::byte_order(bytes).is_some()
        || spinsolve::FILES
            .iter()
            .any(|file| name.eq_ignore_ascii_case(file))
}

/// For standalone formats pass a single file. For Spinsolve include acqu.par.
pub fn read(files: &[(&str, &[u8])]) -> Result<Dataset> {
    let mut standalone = files
        .iter()
        .filter(|(_, bytes)| bytes.starts_with(b"UCSF NMR") || pipe::byte_order(bytes).is_some());
    if let Some(&(_, bytes)) = standalone.next() {
        if standalone.next().is_some() {
            return Err("Select one NMRPipe or UCSF file at a time".into());
        }
        if let Some(order) = pipe::byte_order(bytes) {
            pipe::decode(bytes, order)
        } else {
            ucsf(bytes)
        }
    } else {
        spinsolve::decode(files)
    }
}

fn label(bytes: &[u8]) -> String {
    let text = String::from_utf8_lossy(bytes.split(|&b| b == 0).next().unwrap_or_default());
    let name = text.trim().trim_start_matches('^');
    match name {
        "H" | "H1" => "1H",
        "C" | "C13" => "13C",
        "N" | "N15" => "15N",
        "F" | "F19" => "19F",
        "P" | "P31" => "31P",
        _ => name,
    }
    .into()
}

// https://www.cgl.ucsf.edu/home/sparky/manual/files.html#UCSFFormat
fn ucsf(bytes: &[u8]) -> Result<Dataset> {
    let header = bytes.get(..180).ok_or("Truncated UCSF header")?;
    let dims = header[10] as usize;
    if !(1..=2).contains(&dims) || header[11] != 1 || header[13] != 2 {
        return Err("Expected a real 1D or 2D UCSF version 2 spectrum".into());
    }
    let start = 180 + 128 * dims;
    let payload = bytes.get(start..).ok_or("Truncated UCSF axis header")?;
    let mut axes = Vec::new();
    let mut shape = [1; 2];
    let mut block = [1; 2];
    // Axis headers run from slowest to fastest. All numeric fields are big endian.
    for (i, h) in bytes[180..start].rchunks_exact(128).enumerate() {
        let word = |at: usize| h[at..at + 4].try_into().unwrap();
        shape[i] = u32::from_be_bytes(word(8)) as usize;
        block[i] = u32::from_be_bytes(word(16)) as usize;
        if shape[i] == 0 || block[i] == 0 {
            return Err("Empty UCSF dimension or tile".into());
        }
        axes.push(Axis {
            nucleus: label(&h[..6]),
            points: shape[i],
            frequency_mhz: f32::from_be_bytes(word(20)) as f64,
            width_hz: f32::from_be_bytes(word(24)) as f64,
            center_ppm: f32::from_be_bytes(word(28)) as f64,
            ..Axis::default()
        });
    }
    let [nx, ny] = shape;
    let [bx, by] = block;
    let tiles_x = nx.div_ceil(bx);
    let size = [tiles_x, ny.div_ceil(by), bx, by, 4]
        .into_iter()
        .try_fold(1usize, usize::checked_mul);
    if size != Some(payload.len()) {
        return Err("UCSF tile count does not match file size".into());
    }
    // Both the grid of tiles and each full (possibly padded) tile are row major.
    let mut data = Vec::with_capacity(nx * ny);
    for y in 0..ny {
        for tx in 0..tiles_x {
            let tile = y / by * tiles_x + tx;
            let start = (tile * by + y % by) * bx * 4;
            let count = bx.min(nx - tx * bx);
            for b in payload[start..start + count * 4].as_chunks::<4>().0 {
                data.push(C::from(f32::from_be_bytes(*b) as f64));
            }
        }
    }
    Ok(Dataset {
        vendor: "UCSF".into(),
        axes,
        data,
        processed: true,
        ..Dataset::default()
    })
}
