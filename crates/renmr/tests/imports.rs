#![cfg(not(target_arch = "wasm32"))]
use renmr::{C, import, open, open_all, process};
use std::{
    io::{Cursor, Write},
    path::Path,
};
const ROOT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures");
#[test]
fn all_bundled_acquisitions_and_reference_open() {
    // Local recordings under fixtures/private are separate, opt-in tests.
    let input: Vec<_> = [
        "bmse000375",
        "bmse000503",
        "bmse000525",
        "bmse000597",
        "bmse000778",
        "bmse000944",
        "jeol",
        "subtraction",
        "varian",
        "zenodo-24366286",
    ]
    .into_iter()
    .flat_map(|dir| open_all(&Path::new(ROOT).join(dir)).unwrap())
    .collect();
    assert_eq!(input.len(), 19);
    for (path, data) in input {
        let d = data.unwrap_or_else(|err| panic!("{path}: {err}"));
        let s = process::process(&d, &Default::default()).unwrap();
        assert!(s.processed && s.data.iter().all(|v| v.is_finite()));
        assert!(s.data.iter().any(|v| v.re > 0.), "{path}");
        if path.ends_with("/pdata/1") {
            assert!(d.processed);
            assert_eq!(d.data, s.data);
            assert!((d.axes[0].ppm(21418) - 2.28063).abs() < 0.00001);
        }
    }
}

#[test]
fn natural_product_acquisitions_use_the_recorded_filter_version() {
    for (entry, delay) in [
        ("bmse000375", 3368. / 48.),
        ("bmse000503", 4616. / 64.),
        ("bmse000525", 3368. / 48.),
        ("bmse000597", 3368. / 48.),
    ] {
        let raw = open(&Path::new(ROOT).join(entry).join("nmr/set01/1H")).unwrap();
        assert_eq!(raw.axes[0].delay, delay, "{entry}");
        assert_eq!(raw.axes[0].points, 16384);
        assert!(raw.warnings.is_empty());
    }
}

#[test]
fn raw_and_processed_file_selection_are_independent() {
    let p = Path::new(ROOT).join("bmse000944/nmr/set01/1H");
    assert_eq!(open_all(&p.join("fid")).unwrap().len(), 1);
    assert_eq!(open(&p.join("fid")).unwrap().axes[0].points, 16384);
    assert!(open(&p.join("pdata/1/1r")).unwrap().processed);
}
#[test]
fn packed_experiments_keep_file_boundaries_and_report_truncation() {
    let mut writer = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let p = Path::new(ROOT).join("bmse000944/nmr/set01/1H");
    for file in ["a/fid", "a/acqus", "b/acqus", "b/fid"] {
        writer
            .start_file(file, zip::write::SimpleFileOptions::default())
            .unwrap();
        if file != "b/fid" {
            writer
                .write_all(&std::fs::read(p.join(file.split('/').nth(1).unwrap())).unwrap())
                .unwrap();
        }
    }
    let out = import(&[("sample.zip".into(), writer.finish().unwrap().into_inner())]);
    assert_eq!(out.len(), 2);
    assert_eq!(out[0].0, "sample.zip/a");
    assert!(out[0].1.is_ok());
    assert!(out[1].1.as_ref().unwrap_err().contains("Truncated"));
}
#[test]
fn bruker_legacy_and_tiled_processed() {
    let bytes: Vec<_> = [1i32, -4, 8, -9]
        .iter()
        .flat_map(|x| x.to_be_bytes())
        .collect();
    let a=b"##$BYTORDA= 1\n##$TD= 4\n##$BF1= 400\n##$O1= 800\n##$NUC1= <PROTON>\n##$SW_h= 4000\n##$DECIM= 32\n##$DSPFVS= 10";
    let raw = renmr::read(&[("ACQUS", a), ("FID", &bytes)]).unwrap();
    assert_eq!(raw.axes[0].nucleus, "1H");
    assert_eq!(raw.data, vec![C::new(1., -4.), C::new(8., -9.)]);
    assert_eq!(raw.axes[0].delay, 70.015625);
    let par = b"##$BYTORDP= 0\n##$SI= 4\n##$XDIM= 2\n##$SW_p= 1000\n##$SF= 100\n##$OFFSET= 12";
    let plane: Vec<_> = (0i32..16).flat_map(i32::to_le_bytes).collect();
    let d = renmr::read(&[("procs", par), ("proc2s", par), ("2rr", &plane)]).unwrap();
    assert_eq!(
        d.data.iter().map(|v| v.re as i32).collect::<Vec<_>>(),
        [0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15]
    );
}

#[test]
fn raw_fit_preserves_deposited_atom_mapping_and_minor_signals() {
    let dir = Path::new(ROOT).join("bmse000944");
    let molecule = std::fs::read_to_string(dir.join("bmse000944.mol")).unwrap();
    let raw = open(&dir.join("nmr/set01/1H/fid")).unwrap();
    let s = process::process(&raw, &Default::default()).unwrap();
    let ranked = renmr::spin::compare(&[&molecule], &s).unwrap();
    let best = &ranked.candidates[0];
    assert!(!best.poor_match, "{:?}", best.check.warnings);
    let fit = &best.fit;
    for (parent, center) in [(1, 1.290), (2, 2.280), (3, 4.209), (4, 3.457)] {
        let site = best.prediction.spin_for_atom(parent).unwrap();
        assert!((fit.system.spins[site].ppm - center).abs() < 0.004);
    }
    let j = &fit.system.couplings[0];
    assert!((j.hz - 7.1).abs() < 0.15);
    for minor in [1.96, 4.98, 12.12] {
        assert!(
            fit.unexplained_ppm.iter().any(|p| (p - minor).abs() < 0.02),
            "{:?}",
            fit.unexplained_ppm
        );
    }
}

#[test]
fn matched_blank_removes_only_the_known_background_after_the_fft() {
    let root = Path::new(ROOT).join("subtraction");
    let sample = open(&root.join("01 Sample")).unwrap();
    let blank = open(&root.join("02 Blank")).unwrap();
    let corrected = process::subtract_background(&sample, &blank, 1.).unwrap();
    for (raw, expected) in [
        (&corrected, vec![1.5, 3.25]),
        (&sample, vec![1.5, 3.25, 6.5]),
        (&blank, vec![6.5]),
    ] {
        let (spectrum, phase) = process::process_with_phase(raw, &Default::default()).unwrap();
        assert!(phase.is_some());
        assert_eq!(spectrum.axes[0].points, 8192);
        let peaks = process::peaks(&spectrum, 0.01);
        assert_eq!(peaks.len(), expected.len(), "{peaks:?}");
        for p in expected {
            assert!(
                peaks.iter().any(|c| (c.ppm - p).abs() < 0.002),
                "{p} {peaks:?}"
            );
        }
    }
}
