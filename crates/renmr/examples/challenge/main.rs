//! Generate anonymized, reloadable JCAMP spectra. Evaluate from bytes alone.
mod source;
use renmr::{
    Result,
    spin::{self, Evidence},
};
use serde_json::{Value, json};
use source::{CASES, NAMES, Truth};
use std::{
    fmt::Write,
    fs,
    path::Path,
    sync::atomic::{AtomicUsize, Ordering},
};

fn jcamp(y: &[f64], mhz: f64) -> String {
    let n = y.len();
    let mut text = format!(
        "##TITLE=ReNMR synthetic spectrum\n##JCAMP-DX=5.00\n##DATA TYPE=NMR SPECTRUM\n##ORIGIN=ReNMR\n##OWNER=ReNMR\n##.OBSERVE FREQUENCY={mhz}\n##.OBSERVE NUCLEUS=^1H\n##XUNITS=PPM\n##YUNITS=ARBITRARY UNITS\n##XFACTOR=1\n##YFACTOR=1\n##NPOINTS={n}\n##FIRSTX=8.5\n##LASTX={}\n##XYDATA=(X++(Y..Y))\n",
        0.5 + 8. / n as f64
    );
    for (i, row) in y.chunks(4).enumerate() {
        write!(text, "{:.10}", 8.5 - (4 * i) as f64 * 8. / n as f64).unwrap();
        for v in row {
            write!(text, " {v:.8e}").unwrap()
        }
        text.push('\n');
    }
    text.push_str("##END=\n");
    text
}

fn analyze(data: &[u8], refine_profiles: bool) -> Result<spin::MixtureFit> {
    let d = renmr::read(&[("unknown.dx", data)])?;
    let a = &d.axes[0];
    if !d.processed || d.axes.len() != 1 || a.nucleus != "1H" {
        return Err("Expected an absorptive 1D proton spectrum".into());
    }
    let ppm: Vec<_> = (0..a.points).map(|i| a.ppm(i)).collect();
    let y: Vec<_> = d.data.iter().map(|v| v.re).collect();
    let fit = if refine_profiles {
        spin::fit_mixture_with_drift
    } else {
        spin::fit_mixture
    };
    fit(&source::references(), &ppm, &y, a.frequency_mhz, 0.10)
}

fn score(t: &Truth, fit: &spin::MixtureFit) -> Value {
    let mut errors = vec![];
    let mut missing = 0;
    let mut extra = 0;
    if t.scenario == CASES[14] {
        // All target transitions lie beyond the declared translation range.
        // This is a rejection test, not a quantitative recovery challenge.
        let extra = fit
            .components
            .iter()
            .filter(|c| c.evidence == Evidence::Detected)
            .count();
        if extra > 0 || fit.unexplained_ppm.is_none() {
            errors.push("out-of-range shift not rejected".to_string());
        }
        return json!({"pass":errors.is_empty(),"errors":errors,"missed":0,"extra":extra});
    }
    for (i, c) in fit.components.iter().enumerate() {
        match (t.scales[i] > 0., c.evidence) {
            (true, Evidence::Detected) => {
                let rel = (c.scale.unwrap() / t.scales[i] - 1.).abs();
                let shift = (c.shift_ppm - t.offsets[i]).abs() * t.field;
                let width = (c.linewidth_hz / t.widths[i] - 1.).abs();
                if rel > 0.10 {
                    errors.push(format!("{} scale", NAMES[i]))
                }
                if shift > 0.30 {
                    errors.push(format!("{} shift", NAMES[i]))
                }
                if width > 0.15 {
                    errors.push(format!("{} width", NAMES[i]))
                }
            }
            (true, _) => {
                missing += 1;
                errors.push(format!("{} missed", NAMES[i]))
            }
            (false, Evidence::Detected) => {
                extra += 1;
                errors.push(format!("{} false positive", NAMES[i]))
            }
            _ => {}
        }
    }
    if let Some((x, _, _)) = t.unknown
        && !fit
            .unexplained_ppm
            .is_some_and(|p| (p - x).abs() * t.field < 1.)
    {
        errors.push("unlisted line missed".to_string())
    }
    json!({"pass":errors.is_empty(),"errors":errors,"missed":missing,"extra":extra})
}

fn summarize(name: &str, fit: &spin::MixtureFit) -> Value {
    let components: Vec<_> = fit
        .components
        .iter()
        .map(|c| {
            json!({
                "status":format!("{:?}",c.evidence),
                "scale":c.scale,
                "shift":c.scale.map(|_|c.shift_ppm),
                "width":c.scale.map(|_|c.linewidth_hz)
            })
        })
        .collect();
    json!({"file":name,"components":components,"residual":fit.relative_error,
        "refinement":fit.refinement,
        "warnings":fit.warnings,"noise":fit.noise_sd,"unknown":fit.unexplained_ppm})
}

fn run(dir: &Path, seed: u64, i: usize, refine_profiles: bool) -> Result<(Value, Value, Value)> {
    let (truth, y) = source::generate(seed, i)?;
    let dx = jcamp(&y, truth.field);
    let name = format!("s{i:06}.dx");
    fs::write(dir.join("spectra").join(&name), &dx).map_err(|e| e.to_string())?;
    let fit = analyze(dx.as_bytes(), refine_profiles)?;
    let result = summarize(&name, &fit);
    let score = score(&truth, &fit);
    if i < CASES.len() * 4 {
        let path = dir.join("examples").join(format!("s{i:06}.json"));
        fs::write(
            path,
            json!({
                "y":y,
                "fit":fit.simulated,
                "residual":fit.residual,
                "parts":fit.components.iter().map(|c|&c.trace).collect::<Vec<_>>(),
            })
            .to_string(),
        )
        .map_err(|e| e.to_string())?;
    }
    Ok((json!({"file":name,"truth":truth}), result, score))
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1).peekable();
    let refine_profiles = args.next_if(|v| v == "--refine-profiles").is_some();
    let out = args.next().unwrap_or_else(|| "target/challenge".into());
    if out == "--replay" {
        let path = args.next().ok_or("Supply a .dx file")?;
        let fit = analyze(&fs::read(&path)?, refine_profiles)?;
        println!("{}", serde_json::to_string_pretty(&summarize(&path, &fit))?);
        return Ok(());
    }
    let dir = Path::new(&out);
    let count: usize = args.next().unwrap_or_else(|| "64".into()).parse()?;
    let seed: u64 = args.next().unwrap_or_else(|| "12345".into()).parse()?;
    if count == 0 || args.next().is_some() {
        return Err("Use challenge [--refine-profiles] [directory] [positive count] [seed]".into());
    }
    if dir.join("spectra").exists() {
        return Err("Choose a new output folder to avoid mixing runs.".into());
    }
    fs::create_dir_all(dir.join("spectra"))?;
    fs::create_dir_all(dir.join("examples"))?;
    let next = AtomicUsize::new(0);
    let mut rows = std::thread::scope(|scope| {
        let mut workers = vec![];
        for _ in 0..std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .min(6)
            .min(count)
        {
            workers.push(scope.spawn(|| {
                let mut part = vec![];
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= count {
                        break;
                    }
                    part.push((i, run(dir, seed, i, refine_profiles)));
                }
                part
            }));
        }
        workers
            .into_iter()
            .flat_map(|w| w.join().unwrap())
            .collect::<Vec<_>>()
    });
    rows.sort_by_key(|r| r.0);
    let mut summaries = [[0; 2]; CASES.len()];
    let mut reports = [String::new(), String::new(), String::new()];
    for (i, row) in rows {
        let (truth, fit, mut score) = row.map_err(|e| format!("case {i}: {e}"))?;
        let pair = &mut summaries[i % CASES.len()];
        pair[0] += usize::from(score["pass"] == true);
        pair[1] += 1;
        score["file"] = truth["file"].clone();
        for (output, value) in reports.iter_mut().zip([truth, fit, score]) {
            writeln!(output, "{value}")?;
        }
    }
    for (name, data) in ["truth", "results", "scores"].iter().zip(reports) {
        fs::write(dir.join(format!("{name}.jsonl")), data)?;
    }
    let library: Vec<_> = source::references()
        .iter()
        .zip(NAMES)
        .map(|(s, name)| {
            let sites: Vec<_> = s.spins.iter().map(|v| (v.ppm, v.count)).collect();
            let couplings: Vec<_> = s.couplings.iter().map(|c| (c.a, c.b, c.hz)).collect();
            json!({"name":name,"sites":sites,"J":couplings,"width":s.linewidth_hz})
        })
        .collect();
    fs::write(
        dir.join("library.json"),
        serde_json::to_string_pretty(
            &json!({"library":library,"seed":seed,"n":count,"max_shift_ppm":0.1,"refine_profiles":refine_profiles}),
        )?,
    )?;
    for (case, [good, total]) in CASES.iter().zip(summaries) {
        println!("{case:<28} {good:4} / {total}")
    }
    println!(
        "{} / {count} passed",
        summaries.iter().map(|p| p[0]).sum::<usize>()
    );
    Ok(())
}
