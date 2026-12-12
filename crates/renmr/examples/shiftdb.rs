//! Search a local nmrshiftdb2 SDF with signal lists. See docs/shiftdb.md.
use renmr::{Result, shiftdb};
use std::{env, fs::File, io::BufReader};

fn main() -> Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [path, nucleus, tolerance, solvent, first, rest @ ..] = args.as_slice() else {
        return Err("Usage: shiftdb FILE 1H|13C TOLERANCE_PPM SOLVENT|- PPM [PPM ...]".into());
    };
    let tolerance = tolerance.parse().map_err(|_| "Invalid tolerance")?;
    let ppm = std::iter::once(first)
        .chain(rest)
        .map(|v| v.parse().map_err(|_| format!("Invalid shift {v}")))
        .collect::<Result<Vec<_>>>()?;
    let data = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let results = shiftdb::search(
        BufReader::new(data),
        nucleus,
        &ppm,
        tolerance,
        (solvent != "-").then_some(solvent),
        10,
    )?;
    println!("{}", shiftdb::NOTICE);
    println!(
        "{} records, {} {nucleus} spectra compared with {} distinct shifts at ±{tolerance} ppm",
        results.records, results.spectra_compared, results.observed_count
    );
    println!(
        "Reference similarities only. Verify assignments and acquisition conditions independently."
    );
    println!("molecule\tspectrum\tmatched\treference\tMAE (ppm)\tsolvent\tInChIKey");
    for h in results.hits {
        println!(
            "{}\t{}\t{}\t{}\t{:.5}\t{}\t{}",
            h.molecule_id,
            h.spectrum,
            h.matched,
            h.reference_count,
            h.mean_error_ppm,
            h.solvent.as_deref().unwrap_or("—"),
            h.inchi_key
        );
    }
    Ok(())
}
