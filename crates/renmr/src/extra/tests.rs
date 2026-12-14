use super::*;

fn pipe(fields: &[(usize, f32)], samples: &[f32], big: bool) -> Vec<u8> {
    let mut words = vec![0f32; 512];
    words[2] = 2.345;
    words[9] = 1.;
    words[100] = 4000.;
    words[119] = 500.;
    words[218] = 125.;
    words[229] = 20000.;
    for &(idx, val) in fields {
        words[idx] = val;
    }
    words.extend_from_slice(samples);
    let mut bytes: Vec<u8> = words
        .into_iter()
        .flat_map(|v| {
            if big {
                v.to_be_bytes()
            } else {
                v.to_le_bytes()
            }
        })
        .collect();
    bytes[64..66].copy_from_slice(b"H1");
    bytes[72..75].copy_from_slice(b"C13");
    bytes
}

#[test]
fn big_endian_nmrpipe_extraction_uses_last_sample_not_carrier() {
    let mut bytes = pipe(
        &[(99, 4.), (56, 1.), (66, 10.), (101, 500.), (220, 1.)],
        &[1., 2., 3., 4.],
        true,
    );
    bytes[64..70].copy_from_slice(b"PROTON");
    let s = read(&[("sample.ft1", &bytes)]).unwrap();
    assert_eq!(s.axes[0].nucleus, "1H");
    assert!(s.processed);
    assert_eq!(s.axes[0].ppm(3), 1.);
    assert_eq!(s.axes[0].ppm(0), 7.);
    assert_eq!(s.data[2], C::from(3.));
    bytes.pop();
    assert!(read(&[("sample.ft1", &bytes)]).is_err());
}

#[test]
fn nmrpipe_transpose_restores_both_quadrature_channels() {
    let normal = pipe(
        &[(9, 2.), (99, 2.), (219, 4.), (475, 2.)],
        &[
            1., 2., 3., 4., 5., 6., 7., 8., 9., 10., 11., 12., 13., 14., 15., 16.,
        ],
        false,
    );
    let tp = pipe(
        &[(9, 2.), (99, 2.), (219, 4.), (221, 1.), (475, 2.)],
        &[
            1., 9., 5., 13., 3., 11., 7., 15., 2., 10., 6., 14., 4., 12., 8., 16.,
        ],
        false,
    );
    let s = read(&[("normal.fid", &normal)]).unwrap();
    let t = read(&[("transposed.fid", &tp)]).unwrap();
    assert!(!t.processed);
    assert_eq!(t.axes[0].nucleus, "1H");
    assert_eq!(t.axes[1].nucleus, "13C");
    assert_eq!(t.axes[1].mode, Mode::StatesTppi);
    assert_eq!(t.axes[1].points, 2);
    assert_eq!(t.data[3], C::new(6., 8.));
    assert_eq!(t.data, s.data);
}

#[test]
fn nmrpipe_rejects_mixed_domains_and_oversized_shapes() {
    for fields in [[(220, 1.), (99, 2.)], [(99, 1e20), (220, 0.)]] {
        let bytes = pipe(&[(9, 2.), (219, 2.), fields[0], fields[1]], &[0.; 8], false);
        assert!(read(&[("partial", &bytes)]).is_err());
    }
}

#[test]
fn padded_ucsf_tiles_with_both_edge_tiles_partial() {
    let mut b = vec![0; 436];
    b[..8].copy_from_slice(b"UCSF NMR");
    b[10..14].copy_from_slice(&[2, 1, 0, 2]);
    for pos in [180, 308] {
        b[pos + 8..pos + 12].copy_from_slice(&3u32.to_be_bytes());
        b[pos + 16..pos + 20].copy_from_slice(&2u32.to_be_bytes());
        b[pos + 20..pos + 24].copy_from_slice(&500f32.to_be_bytes());
        b[pos + 24..pos + 28].copy_from_slice(&5000f32.to_be_bytes());
        b[pos + 28..pos + 32].copy_from_slice(&5f32.to_be_bytes());
    }
    b[180..183].copy_from_slice(b"13C");
    b[308..310].copy_from_slice(b"1H");
    b.extend(
        [
            1., 2., 4., 5., 3., 0., 6., 0., 7., 8., 0., 0., 9., 0., 0., 0.,
        ]
        .into_iter()
        .flat_map(f32::to_be_bytes),
    );
    let s = read(&[("test.ucsf", &b)]).unwrap();
    assert!(s.processed);
    assert_eq!(s.axes[0].nucleus, "1H");
    assert_eq!(s.axes[1].nucleus, "13C");
    assert_eq!(
        s.data,
        (1..=9).map(|i| C::from(i as f64)).collect::<Vec<_>>()
    );
    b.pop();
    assert!(read(&[("test.ucsf", &b)]).is_err());
}

const PAR: &[u8] = b"b1Freq = 60\r\nbandwidth=5\r\nlowestFrequency=-2200\r\nrxChannel=\"1H\"\r\nSolvent=\"CDCl3\"\r\nnrPnts=2";

fn prospa(kind: u32, values: &[f32]) -> Vec<u8> {
    let mut b = b"SORPATAD1.1V".to_vec();
    let n = values.len() as u32 / if kind == 504 { 3 } else { 2 };
    b.extend([kind, n, 1, 0, 0].into_iter().flat_map(u32::to_le_bytes));
    b.extend(values.iter().copied().flat_map(f32::to_le_bytes));
    b
}

#[test]
fn spinsolve_legacy_and_new_fids() {
    for bytes in [
        prospa(501, &[2., 3., 5., 7.]),
        prospa(504, &[0., 0.2, 2., 3., 5., 7.]),
    ] {
        let s = read(&[("ACQU.PAR", PAR), ("data.1D", &bytes)]).unwrap();
        assert!(!s.processed);
        assert_eq!(s.axes[0].center_ppm, 5.);
        assert_eq!(s.axes[0].width_hz, 5000.);
        assert_eq!(s.solvent, "CDCl3");
        assert_eq!(s.data, [C::new(2., 3.), C::new(5., 7.)]);
    }
}

#[test]
fn spinsolve_processed_axis_and_intensities_remain_aligned() {
    let b = prospa(504, &[-1., 0., 1., 2., 3., 4., 5., 6., 7.]);
    let s = read(&[("acqu.par", PAR), ("spectrum_processed.1d", &b)]).unwrap();
    assert!(s.processed);
    assert_eq!(s.axes[0].ppm(0), 1.);
    assert_eq!(s.axes[0].ppm(2), -1.);
    assert_eq!(s.data[0], C::new(6., 7.));
    let csv = b"ppm;intensity\n1;6\n0;4\n-1;2";
    let t = read(&[("acqu.par", PAR), ("spectrum.csv", csv)]).unwrap();
    assert_eq!(t.axes[0].center_ppm, s.axes[0].center_ppm);
    assert_eq!(t.data[0].re, s.data[0].re);
}
