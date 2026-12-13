//! Supply the line-shape experiment with the actual ReNMR quantum fit.
use renmr::{process, spin};
use serde_json::json;

fn main() -> renmr::Result<()> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures/bmse000944/nmr/set01");
    let raw = renmr::open(&root.join("1H"))?;
    let mol = include_str!("../../../fixtures/bmse000944/bmse000944.mol");
    let spectrum = process::process(&raw, &process::Options::default())?;
    let result = spin::compare(&[mol], &spectrum)?;
    let fit = &result.candidates[0].fit;
    let axis = &spectrum.axes[0];
    let lines = spin::lines(&fit.system, axis.frequency_mhz)?;
    let groups: Vec<_> = fit
        .system
        .spins
        .iter()
        .enumerate()
        .map(|(i, spin)| {
            // Display associations are safe here only because the four windows
            // are separated. Check the reconstruction in the consuming script.
            let sticks: Vec<_> = lines
                .iter()
                .filter(|l| l.spin == i)
                .map(|l| [(l.ppm - spin.ppm) * axis.frequency_mhz, l.intensity])
                .collect();
            let samples: Vec<_> = spectrum
                .data
                .iter()
                .enumerate()
                .filter_map(|(k, z)| {
                    let hz = (axis.ppm(k) - spin.ppm) * axis.frequency_mhz;
                    (hz.abs() <= 25.).then(|| [hz, z.re / fit.scale, fit.simulated[k] / fit.scale])
                })
                .collect();
            json!({"ppm":spin.ppm,"sticks":sticks,"samples":samples})
        })
        .collect();
    let mut evidence = serde_json::Map::new();
    for experiment in ["1H_13C_HSQC", "1H_13C_HMBC"] {
        let input = renmr::open(&root.join(experiment))?;
        let plane = process::process(&input, &process::Options::default())?;
        let peaks = process::peaks_2d(&plane, 0.01);
        let top = peaks[0].height;
        let coords: Vec<_> = peaks
            .iter()
            .map(|p| [p.x_ppm, p.y_ppm, p.height / top])
            .collect();
        evidence.insert(experiment.to_owned(), json!(coords));
    }
    let peaks: Vec<_> = process::peaks(&spectrum, 0.005)
        .iter()
        .map(|p| p.ppm)
        .collect();
    let data = json!({
        "frequency": axis.frequency_mhz,
        "width": fit.system.linewidth_hz,
        "j": fit.system.couplings[0].hz,
        "groups": groups,
        "peaks": peaks,
        "correlations": evidence,
    });
    println!("{data}");
    Ok(())
}
