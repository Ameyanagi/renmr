//! Every kinetic step is an individual direct FID with its own label.
//! The two identical pad values deliberately have distinct spectra.
use renmr::{C, import, read};

fn sample() -> Vec<(String, Vec<u8>)> {
    let procpar = r#"np 7 1 1024 0 2 2 1 11 1 64
1 4
0
tn 2 2 4 0 0 2 1 8 1 64
1 "H1"
0
sw 1 1 1e6 0 0 2 1 0 1 64
1 5000
0
sfrq 1 1 1e6 0 0 2 1 0 1 64
1 500
0
rfl 1 1 1e6 0 0 4 1 0 1 64
1 250
0
array 2 2 256 0 0 2 1 8 1 64
1 "pad"
0
arraydim 1 1 1e6 0 0 2 1 0 1 64
1 3
0
pad 1 1 1e6 0 0 2 1 0 1 64
3 0 12.5 12.5
0"#;

    let mut fid: Vec<u8> = [3, 1, 4, 4, 16, 44, 0x45, 1]
        .into_iter()
        .flat_map(u32::to_be_bytes)
        .collect();
    for step in 1i32..=3 {
        let mut header = [0; 28];
        header[3] = 0x45;
        header[5] = step as u8;
        header[8..12].copy_from_slice(&(step * 4).to_be_bytes());
        fid.extend(header);
        fid.extend(
            [step, -step, step + 5, 0]
                .into_iter()
                .flat_map(i32::to_be_bytes),
        );
    }
    vec![
        ("series.fid/fid".into(), fid),
        ("series.fid/procpar".into(), procpar.as_bytes().to_vec()),
    ]
}

#[test]
fn repeated_delays_retain_every_trace_in_acquisition_order() {
    let files = sample();
    let experiments = import(&files);
    assert_eq!(experiments.len(), 3);
    for (i, (name, data)) in experiments.into_iter().enumerate() {
        let d = data.unwrap();
        let step = (i + 1) as f64;
        assert!(
            name.contains(&format!("{:02}", i + 1)) && name.contains("pad"),
            "{name}"
        );
        assert_eq!(name.contains("12.5 s"), i > 0);
        assert_eq!(d.axes.len(), 1);
        assert_eq!(d.axes[0].points, 2);
        assert_eq!(d.scans, Some(4 * (i as u32 + 1)));
        assert_eq!(d.data, [C::new(step, -step), C::new(step + 5., 0.)]);
    }
    // Callers requesting one dataset must never silently take the first block.
    assert!(read(&[("fid", &files[0].1), ("procpar", &files[1].1)]).is_err());
}

#[test]
fn never_invent_missing_array_parameters_or_split_corrupt_experiments() {
    for (old, new) in [
        ("3 0 12.5 12.5", "2 0 12.5"),
        ("3 0 12.5 12.5", "3 0 NaN 1"),
        ("3 0 12.5 12.5", "3 0 -1 1"),
        ("pad", "(z1,z2),d3"),
        ("pad", "tof"),
        ("pad", "phase"),
        ("1 3\n0", "1 2\n0"),
    ] {
        let mut f = sample();
        f[1].1 = String::from_utf8_lossy(&f[1].1)
            .replace(old, new)
            .into_bytes();
        let experiments = import(&f);
        assert_eq!(experiments.len(), 1);
        assert!(experiments[0].1.is_err(), "{new}");
    }
    let mut f = sample();
    f[0].1.pop();
    assert!(import(&f)[0].1.is_err());
}

#[test]
fn decoupler_offsets_keep_their_units_and_sign() {
    let mut f = sample();
    f[1].1 = String::from_utf8_lossy(&f[1].1)
        .replace("pad", "dof")
        .replace("3 0 12.5 12.5", "3 -120 0 120")
        .into_bytes();
    let steps = import(&f);
    assert_eq!(steps.len(), 3);
    for ((name, result), expected) in steps.into_iter().zip([-120., 0., 120.]) {
        let d = result.unwrap();
        let setting = d.array_step.unwrap();
        assert_eq!(setting.value, expected);
        assert_eq!(setting.unit, "Hz");
        assert!(name.contains(&format!("dof {expected} Hz")));
        assert_eq!(d.axes[0].center_ppm, 4.5);
    }
}

#[test]
fn refuse_reordered_blocks_mixed_phase_cycles_and_different_scales() {
    let mut f = sample();
    f[0].1[32 + 44 + 5] = 3;
    assert!(import(&f)[0].1.as_ref().unwrap_err().contains("order"));
    let mut f = sample();
    f[0].1[32 + 44 + 1] = 1;
    assert!(import(&f)[0].1.as_ref().unwrap_err().contains("scales"));
    let mut f = sample();
    f[1].1
        .extend_from_slice(b"\nphase 1 1 4 0 1 2 1 8 1 64\n2 1 2\n0");
    assert!(import(&f)[0].1.is_err());
}
