//! Header field indices from https://github.com/CONNJUR/CONNJUR_widgets/wiki/NMRPipe-File-Format
//! FT convention and acquisition signs: https://spin.niddk.nih.gov/NMRPipe/ref/nmrpipe/ft.html
use super::{Axis, C, Dataset, Mode, Result, label};

type FloatReader = fn([u8; 4]) -> f32;

pub(super) fn byte_order(bytes: &[u8]) -> Option<FloatReader> {
    if !bytes.starts_with(&[0; 4]) {
        return None;
    }
    let marker = bytes.get(8..12)?;
    if marker == 2.345f32.to_le_bytes() {
        Some(f32::from_le_bytes)
    } else if marker == 2.345f32.to_be_bytes() {
        Some(f32::from_be_bytes)
    } else {
        None
    }
}

pub(super) fn decode(bytes: &[u8], float: FloatReader) -> Result<Dataset> {
    let (header, payload) = bytes
        .split_at_checked(2048)
        .ok_or("Truncated NMRPipe header")?;
    let read =
        |b: &[u8], index: usize| float(b[index * 4..index * 4 + 4].try_into().unwrap()) as f64;
    let h = |index| read(header, index);
    let count = |index| {
        let value = h(index);
        if value.fract() != 0.0 || value < 1.0 || value > (payload.len() / 4) as f64 {
            return Err(format!("Invalid NMRPipe size at word {index}"));
        }
        Ok(value as usize)
    };
    let flag = |index| match h(index) {
        0.0 => Ok(false),
        1.0 => Ok(true),
        value => Err(format!("Unsupported NMRPipe flag {value} at word {index}")),
    };
    let two = match h(9) {
        1.0 => false,
        2.0 => true,
        _ => return Err("Expected 1D or 2D NMRPipe data".into()),
    };
    if h(45) != 0.0 {
        return Err("Expand nonuniform NMRPipe sampling before importing".into());
    }
    let processed = flag(220)?;
    if two && processed != flag(222)? {
        return Err("Partially transformed NMRPipe data are unsupported".into());
    }
    let transposed = two && (flag(221)? || h(24) == 1.0);
    let complex = !flag(56)?;
    let paired = two && !flag(55)?;
    if processed && paired {
        return Err("NMRPipe spectra with complex indirect data require phase selection".into());
    }
    if !processed && !complex {
        return Err("Expected quadrature detection in the NMRPipe direct dimension".into());
    }
    let columns = count(99)?;
    let rows = if two { count(219)? } else { 1 };
    let components = if complex { 2 } else { 1 };
    let channels = if paired { 2 } else { 1 };
    // FDSPECNUM already counts both rows of each States pair. With a
    // real horizontal and complex vertical axis it counts pairs instead.
    let (nx, ny) = if transposed {
        (if paired { rows / components } else { rows }, columns)
    } else {
        (columns, rows / channels)
    };
    if nx == 0
        || ny == 0
        || (paired && !rows.is_multiple_of(2))
        || [nx, ny, components, channels, 4]
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            != Some(payload.len())
    {
        return Err("NMRPipe dimensions do not match the data length".into());
    }
    let mut axes = Vec::new();
    for i in 0..=usize::from(two) {
        let points = [nx, ny][i];
        let width_hz = h([100, 229][i]);
        let frequency_mhz = h([119, 218][i]);
        let origin = h([101, 249][i]);
        let carrier = h(66 + i);
        // ORIG is the final sampled frequency in Hz. After extracting a
        // subregion the carrier need no longer be in the middle of the axis.
        let center_ppm = if processed && (origin != 0.0 || h(79 + i) != 0.0) {
            (origin + width_hz * (0.5 - 1.0 / points as f64)) / frequency_mhz
        } else {
            carrier
        };
        let sign = if processed { 0.0 } else { h([64, 475][i]) };
        let mode = match (i, paired, sign) {
            (0, _, 0.0 | 16.0) => Mode::Direct,
            (1, true, 0.0 | 16.0) => Mode::States,
            (1, true, 1.0 | 2.0 | 17.0 | 18.0) => Mode::StatesTppi,
            (1, false, 0.0) if !processed && h(256) == 1.0 => Mode::Tppi,
            (1, false, 0.0) => Mode::Qf,
            _ => return Err(format!("Unsupported NMRPipe acquisition sign {sign}")),
        };
        let mut name: [u8; 8] = header[64 + i * 8..72 + i * 8].try_into().unwrap();
        // Some exporters swap the character fields along with numeric words.
        if name[0] == 0 && name[3] != 0 {
            for word in name.as_chunks_mut::<4>().0 {
                word.reverse();
            }
        }
        axes.push(Axis {
            nucleus: label(&name),
            points,
            width_hz,
            frequency_mhz,
            center_ppm,
            mode,
            conjugate: !processed && sign < 16.0,
            ..Axis::default()
        });
    }
    // A horizontal trace stores all R values then all I values. The
    // vertical dimension interleaves R/I rows. Undo TP in both dimensions.
    let mut data = Vec::with_capacity(nx * ny * channels);
    for y in 0..ny * channels {
        for x in 0..nx {
            let (real, stride) = if transposed {
                let row = x * components * ny * channels;
                (row + (y % channels) * ny + y / channels, ny * channels)
            } else {
                (y * nx * components + x, nx)
            };
            let im = if complex {
                read(payload, real + stride)
            } else {
                0.0
            };
            data.push(C::new(read(payload, real), im));
        }
    }
    Ok(Dataset {
        vendor: "NMRPipe".into(),
        experiment: String::from_utf8_lossy(&header[1188..1248])
            .trim_matches(['\0', ' '])
            .into(),
        axes,
        data,
        processed,
        ..Dataset::default()
    })
}
