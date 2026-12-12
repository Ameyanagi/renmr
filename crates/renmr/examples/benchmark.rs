//! Reproducible local latency check with bundled data, excluding GUI rendering.
use renmr::{Result, case, open, process, spin};
use std::{hint::black_box, path::Path, time::Instant};

fn timed<T>(label: &str, mut run: impl FnMut() -> Result<T>) -> Result<T> {
    let warm = run()?;
    let mut times = Vec::new();
    for _ in 0..5 {
        let start = Instant::now();
        black_box(run()?);
        times.push(start.elapsed());
    }
    times.sort();
    println!("{label:<38} {:>9.2} ms", times[2].as_secs_f64() * 1000.);
    Ok(warm)
}

fn main() -> Result<()> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/bmse000944");
    let structure =
        std::fs::read_to_string(root.join("bmse000944.mol")).map_err(|e| e.to_string())?;
    let acquire = |name: &str| {
        let raw = open(&root.join("nmr/set01").join(name))?;
        process::process(&raw, &Default::default())
    };
    println!("BMSE000944 · median of five warm runs · library only");
    let proton = timed("¹H read + process", || acquire("1H/fid"))?;
    let hsqc = timed("HSQC read + process", || acquire("1H_13C_HSQC"))?;
    let fits = timed("¹H predict + fit + structure check", || {
        spin::compare(&[&structure], &proton)
    })?;
    let candidate = &fits.candidates[0];
    println!(
        "{} fit evaluations, {:.1}% relative residual, J = {:.2} Hz",
        candidate.fit.evaluations,
        candidate.fit.relative_error * 100.,
        candidate.fit.system.couplings[0].hz
    );
    let carbon = acquire("13C")?;
    let cosy = acquire("HH_COSY")?;
    let hmbc = acquire("1H_13C_HMBC")?;
    let results = timed("C6H10O3 screen on five experiments", || {
        case::search("C6H10O3", &[&proton, &carbon, &cosy, &hsqc, &hmbc])
    })?;
    println!("{} structures examined", results.examined);
    Ok(())
}
