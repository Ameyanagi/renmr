//! Run the same fresh ¹H assignment as the desktop. Only the acquisition
//! and the drawing are supplied. No peak list or model file is loaded.
use renmr::{Result, open, process, spin, structure};
use serde_json::json;

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 2 {
        return Err("Expected ACQUISITION SMILES".into());
    }
    let raw = open(std::path::Path::new(&args[0]))?;
    let molecule = structure::parse(&args[1])?;
    if !matches!(raw.axes.as_slice(), [a] if a.nucleus == "1H") {
        return Err("Expected a 1D proton spectrum".into());
    }
    let spectrum = process::process(&raw, &Default::default())?;
    let axis = &spectrum.axes[0];
    let mhz = axis.frequency_mhz;
    let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let measured: Vec<_> = spectrum.data.iter().map(|z| z.re).collect();
    let result = spin::assign_protons(&molecule, &ppm, &measured, mhz, || false)?;
    let (mode, initial, mut fit, alternative, window) = match result {
        spin::ProtonAssignment::Whole { prediction, fit } => ("whole", prediction, fit, None, None),
        spin::ProtonAssignment::Local(f) => (
            "fragment",
            f.start,
            f.fit,
            f.alternative,
            Some(f.window_error),
        ),
    };
    fit.warnings.extend(fit.reference_warning(&spectrum));
    let sites: Vec<_> = fit
        .system
        .spins
        .iter()
        .enumerate()
        .map(|(i, s)| {
            json!({
                "site": i+1, "parent":initial.atom_ids[i][0],
                "count":s.count, "copies":s.copies, "prior_ppm":initial.system.spins[i].ppm,
                "initial_ppm": fit.initial.spins[i].ppm, "fit_ppm": s.ppm
            })
        })
        .collect();
    let edges: Vec<_> = fit
        .system
        .couplings
        .iter()
        .enumerate()
        .map(|(i, j)| {
            json!({
                "sites":[j.a+1,j.b+1], "prior_hz":initial.system.couplings[i].hz,
                "initial_hz":fit.initial.couplings[i].hz, "j_hz":j.hz
            })
        })
        .collect();
    let magnitude_comparison = fit.methylene_alternative.map(|alt| {
        let pairs: Vec<_> = fit
            .system
            .couplings
            .iter()
            .zip(alt.magnitude_hz)
            .map(|(edge, value)| json!({"sites":[edge.a+1,edge.b+1], "alternative_abs_hz":value}))
            .collect();
        json!({"pairs":pairs,"max_spread_hz":alt.max_spread_hz,
            "linewidth_hz":alt.linewidth_hz})
    });
    let methylene = fit.methylene.map(|review| match review {
        spin::MethyleneReview::Unresolved => json!({"decision":"review_pooled"}),
        spin::MethyleneReview::Split {
            pooled_error, sensitive_to_singlet, local_residual, relative_signs, diagnostic_dispersion_deg
        } => json!({
            "decision":"split", "magnitude_comparison":magnitude_comparison, "diagnostic_dispersion_deg":diagnostic_dispersion_deg, "relative_sign_check":format!("{relative_signs:?}"), "assumed_j_signs":{"geminal":"negative","vicinal":"nonnegative"},
            "pooled_error":pooled_error, "sensitive_to_singlet":sensitive_to_singlet, "local_residual":local_residual
        }),
    });
    let report = json!({
        "methylene":methylene,
        "structure":args[1], "frequency_mhz":mhz, "mode":mode, "ambiguous":alternative.is_some(),
        "alternative":alternative.map(|a|json!({"shifts_ppm":a.shifts_ppm,"window_error_before_satellites":a.window_error})), "poor_match":fit.poor_match,
        "sites":sites, "couplings":edges, "fwhm_hz":fit.system.linewidth_hz,
        "gaussian_fraction":fit.gaussian_fraction,
        "satellites":fit.satellites.iter().map(|(pair,j)| json!({"parent_ppm":pair.parent_ppm,"j_hz":j})).collect::<Vec<_>>(),
        "window_error":window, "full_error":fit.relative_error,
        "warnings":spectrum.warnings.iter().chain(&initial.warnings).chain(&fit.warnings).collect::<Vec<_>>()
    });
    println!("{report:#}");
    Ok(())
}
