//! Fit independent analytic AB quartets for the offline walkthrough.
//! Becker, High Resolution NMR, ch. 6, Table 6.1. No vendored spectra.
use renmr::spin::{Coupling, Spin, System, fit};
use serde_json::json;

fn main() {
    let mut results = vec![];
    for mhz in [200_f64, 400., 800.] {
        let j = 8.;
        let width = 0.7;
        let d = (0.02 * mhz).hypot(j);
        let outer = (d + j) / 2.;
        let inner = (d - j) / 2.;
        let hz: Vec<_> = (0..=1600).map(|i| 16. - i as f64 * 0.02).collect();
        let ppm: Vec<_> = hz.iter().map(|x| 3. + x / mhz).collect();
        let y: Vec<_> = hz
            .iter()
            .map(|x| {
                let lorentz = |center: f64| 1. / (1. + (2. * (x - center) / width).powi(2));
                (1. - j / d) * (lorentz(-outer) + lorentz(outer))
                    + (1. + j / d) * (lorentz(-inner) + lorentz(inner))
            })
            .collect();
        let start = System {
            spins: [3.0102, 2.9898]
                .map(|ppm| Spin {
                    ppm,
                    count: 1,
                    pinned: false,
                    copies: 1,
                    sigma_ppm: 0.03,
                })
                .to_vec(),
            couplings: vec![Coupling {
                a: 0,
                b: 1,
                hz: 7.8,
                sigma_hz: 2.,
            }],
            linewidth_hz: 0.8,
        };
        let result = fit(&start, &ppm, &y, mhz).unwrap();
        let slice = |v: &[f64]| {
            v.iter()
                .step_by(2)
                .map(|n| (n * 1e6).round() / 1e6)
                .collect::<Vec<_>>()
        };
        results.push(
            json!({"mhz":mhz, "data":slice(&y), "fit":slice(&result.simulated),
            "shifts":result.system.spins.iter().map(|s|s.ppm).collect::<Vec<_>>(),
            "j":result.system.couplings[0].hz, "width":result.system.linewidth_hz,
            "residual":result.relative_error, "evaluations": result.evaluations}),
        );
    }
    println!("{}", json!(results));
}
