//! Opt-in regression against locally held spectra with signed reference fits.
//! The manifest and raw data stay outside the public test distribution.
use renmr::{
    process,
    spin::{self, Coupling, Spin, System},
};
use serde::Deserialize;
use std::path::{Path, PathBuf};

#[derive(Deserialize)]
struct Recording {
    name: String,
    source: PathBuf,
    // Aligned centers in ppm and [lower, upper] windows in the same frame.
    shifts: Vec<f64>,
    windows: Vec<[f64; 2]>,
    // Zero-based site indices and the signed reference value in Hz.
    pairs: Vec<(usize, usize, f64)>,
    start_width_hz: f64,
    max_error: f64,
    max_j_delta_hz: f64,
    // Indices in pairs. Require same/opposite/same only for resolved examples.
    relative_sign_trio: Option<[usize; 3]>,
}

#[test]
#[ignore = "requires fixtures/private/signed-j/cases.json and the referenced raw recordings"]
fn recorded_signed_couplings() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/private/signed-j");
    let cases: Vec<Recording> =
        serde_json::from_slice(&std::fs::read(root.join("cases.json")).unwrap()).unwrap();
    assert!(!cases.is_empty());
    for case in cases {
        let raw = renmr::open(&root.join(&case.source)).unwrap();
        assert!(!raw.processed && raw.axes.len() == 1 && raw.axes[0].nucleus == "1H");
        let spectrum = process::process(&raw, &Default::default()).unwrap();
        let axis = &spectrum.axes[0];
        let mhz = axis.frequency_mhz;
        let low = case.windows.iter().map(|r| r[0]).reduce(f64::min).unwrap();
        let high = case.windows.iter().map(|r| r[1]).reduce(f64::max).unwrap();
        // Preserve a uniform grid across separated windows. The reference
        // system must have no modeled transitions in the intervening gaps.
        let (ppm, observed): (Vec<_>, Vec<_>) = (0..axis.points)
            .rev()
            .filter_map(|i| {
                let x = axis.ppm(i);
                let used = case.windows.iter().any(|&[a, b]| a < x && x < b);
                (low < x && x < high).then(|| (x, if used { spectrum.data[i].re } else { 0. }))
            })
            .unzip();
        // Perturb magnitudes and centers independently of the observed data.
        let mut prior = System {
            spins: case
                .shifts
                .iter()
                .enumerate()
                .map(|(i, &ppm)| Spin {
                    ppm: ppm + (0.30 * i as f64 / (case.shifts.len() - 1) as f64 - 0.15) / mhz,
                    sigma_ppm: 0.004,
                    pinned: false,
                    copies: 1,
                    count: 1,
                })
                .collect(),
            couplings: case
                .pairs
                .iter()
                .map(|&(a, b, reference)| {
                    let hz = reference
                        + reference.signum() * if reference.abs() > 1. { 0.18 } else { 0.002 };
                    Coupling {
                        a,
                        b,
                        hz,
                        sigma_hz: 0.6_f64.min(0.28 * hz.abs()),
                    }
                })
                .collect(),
            linewidth_hz: case.start_width_hz,
        };
        let fit = spin::fit(&prior, &ppm, &observed, mhz).unwrap();
        let name = case.name;
        eprintln!("{name}: residual {:.3}%", 100. * fit.relative_error);
        assert!(fit.relative_error < case.max_error, "{name}");
        for (j, (_, _, reference)) in fit.system.couplings.iter().zip(case.pairs) {
            assert!(
                (j.hz - reference).abs() < case.max_j_delta_hz,
                "{name} {j:?} vs {reference}"
            );
        }
        if let Some([first, second, third]) = case.relative_sign_trio {
            // Enumerate the relative signs without seeding from the answers.
            // For this connected component fix the first edge positive.
            let count = prior.couplings.len();
            assert!((3..=8).contains(&count));
            let mut best = [f64::INFINITY; 4];
            for mask in 0..(1usize << (count - 1)) {
                for (i, j) in prior.couplings.iter_mut().enumerate() {
                    let negative = (mask << 1) & (1 << i) != 0;
                    j.hz = if negative { -j.hz.abs() } else { j.hz.abs() };
                }
                let trial = spin::fit(&prior, &ppm, &observed, mhz).unwrap();
                let j = &trial.system.couplings;
                let differs = |i: usize| usize::from(j[first].hz * j[i].hz < 0.);
                let group = differs(second) + 2 * differs(third);
                best[group] = best[group].min(trial.relative_error);
            }
            eprintln!("{name} (+++, +-+, ++-, +--): {best:.5?}");
            assert!(best.iter().all(|v| v.is_finite()));
            assert!(best[1] + 0.01 < best[0].min(best[2]).min(best[3]), "{name}");
        }
    }
}
