//! Paired blind fits of PF₆⁻ in a salt with one dominant phosphorus and
//! fluorine environment. Supply a folder containing 31P/ and 19F/ Bruker
//! acquisitions (acqus + fid). The P–F interaction must be present in both.
//!
//! cargo run -p renmr --release --example heteronuclear_fit -- DIR [LB_HZ] [ZERO_FILL]
//!
//! The two fits share only the assumed topology. Vary line broadening to
//! check processing sensitivity separately from local fit uncertainties.
//! No experimental data, assigned shifts or reference couplings are bundled.
use renmr::{
    bruker,
    process::{self, Options},
    spin::{
        Spin, System,
        heteronuclear::{self, PassiveGroup},
    },
};
use std::{env, error::Error, fs, path::Path, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let folder = args
        .next()
        .ok_or("Supply a folder containing 31P and 19F acquisitions")?;
    let options = Options {
        lb_hz: Some(args.next().unwrap_or_else(|| "2".into()).parse()?),
        zero_fill: args.next().unwrap_or_else(|| "4".into()).parse()?,
        ..Default::default()
    };
    let mut resolved = vec![];
    for (isotope, observed, count) in [("31P", 1, 6), ("19F", 6, 1)] {
        let dir = Path::new(&folder).join(isotope);
        let parameters = fs::read(dir.join("acqus"))?;
        let fid = fs::read(dir.join("fid"))?;
        let raw = bruker::read(&[("acqus", &parameters), ("fid", &fid)])?;
        let processed = process::process(&raw, &options)?;
        let axis = &processed.axes[0];
        if axis.nucleus != isotope {
            return Err(format!("Expected {isotope}, got {}", axis.nucleus).into());
        }
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let trace: Vec<_> = processed.data.iter().map(|z| z.re).collect();
        let active = System {
            spins: vec![Spin {
                ppm: axis.center_ppm,
                sigma_ppm: axis.width_hz / axis.frequency_mhz / 2.,
                count: observed,
                pinned: false,
                copies: 1,
            }],
            couplings: vec![],
            linewidth_hz: 3.,
        };
        let groups = [PassiveGroup {
            count,
            couplings: vec![(0, 0.)],
        }];
        let start = Instant::now();
        let fit = heteronuclear::fit(&active, &groups, &ppm, &trace, axis.frequency_mhz, 500.)?;
        let j = fit.passive[0].couplings[0].1.abs();
        if fit.poor_window || fit.evidence == heteronuclear::Evidence::NoSignal {
            println!(
                "{isotope}  {:.6} MHz  {:?}  parameters withheld  relative error {:.4}",
                axis.frequency_mhz, fit.evidence, fit.relative_error
            );
        } else {
            println!(
                "{isotope}  {:.6} MHz  {:?}  center {:.5} ppm  |J| {:.4} Hz  local SD {}  FWHM {:.3} Hz  relative error {:.4}  {} ms",
                axis.frequency_mhz,
                fit.evidence,
                fit.system.spins[0].ppm,
                j,
                fit.passive_sd_hz[0][0]
                    .map_or_else(|| "unavailable".into(), |sd| format!("{sd:.4} Hz")),
                fit.system.linewidth_hz,
                fit.relative_error,
                start.elapsed().as_millis()
            );
        }
        for warning in processed.warnings.iter().chain(&fit.warnings) {
            println!("  {warning}");
        }
        if fit.evidence == heteronuclear::Evidence::Resolved {
            resolved.push(j);
        }
    }
    if let [p, f] = &resolved[..] {
        println!("Absolute difference {:.4} Hz", (p - f).abs());
    }
    Ok(())
}
