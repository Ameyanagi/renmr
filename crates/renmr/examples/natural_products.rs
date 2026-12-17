//! Structure-first ¹H assignment against BMRB metabolomics deposits.
//!
//! cargo run --locked --release -p renmr --example natural_products -- --sites sites.tsv fixtures/bmse*
//!
//! Add `--fits DIR` before the entry paths to write per-spectrum JSON
//! containing the measured trace, all fitted shifts and couplings, simulated
//! trace, residual and review warnings. Successful fits are exported before
//! scoring even when no usable reference assignments exist.
//! For a separate run with a documented internal standard, pass
//! `--standard DSS` or `--standard TMS` for a batch sharing that preparation.
//! The declaration can resolve a weak zero line when automatic referencing
//! abstains. This example never infers the declaration from the answers.
//!
//! Pass individual entry directories or a panel containing bmse* directories.
//! Accept fixtures (entry.mol, nmr/set01/1H, entry.str), split entries
//! (input/entry.mol, input/1H, answers/entry.str), or a split panel with
//! input/entry/{entry.mol,nmr/set01/1H} and answers/entry/entry.str.
//! Keep explicit H and deposited 3D coordinates for the structure predictor.
//! All fits finish before reading any STAR file. No alignment or carbon
//! permutation is allowed. An unsupported input or reference is reported
//! with a reason and zero denominator. An unsupported reference keeps the
//! fit diagnostics. Failed fits keep their references.
//! Use scripts/summarize-structure-fits.py with stdout, --sites and --fits
//! from the same run to check the scores and summarize the complete panel.
//!
//! Primary accuracy = sum(accurate) / sum(sites), also reported under the
//! legacy code1_accurate / code1 headers. Each distinct uncontested code-1
//! (carbon, ppm) is required once. Match within a carbon, never by pro-R/S.
//! A hit needs support >= 0.4 and absolute error <= 0.05 ppm. Coverage and
//! MAE count supported primary matches. Shown includes weak estimates.
//! Ambiguous and contradictory records offer alternatives, never additional
//! required shifts. For a carbon with alternatives, `compatibility_sites`
//! counts displayed sites left after primary pairing, including weak ones.
//! `compatible` counts those that meet both hit thresholds against distinct
//! candidate values. This diagnostic cannot establish a global assignment.
//! Times cover assign_protons alone. Local residuals apply to their window.
//! `clustered` marks an approximate simulation in both output tables.

use renmr::{Result, case, process, spin, structure};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    io::Write,
    path::{Path, PathBuf},
    time::Instant,
};

const TOLERANCE: f64 = 0.05;
const SUPPORT: f64 = 0.4;

struct Run {
    entry: String,
    answers: PathBuf,
    molecule: structure::Molecule,
    assignment: Result<spin::ProtonAssignment>,
    screen: String,
    assumed_tms: bool,
    ms: f64,
}

#[derive(serde::Serialize)]
struct FitExport<'a> {
    entry: &'a str,
    mode: &'a str,
    fit_ms: f64,
    frequency_mhz: f64,
    solvent: &'a str,
    reference: Option<&'a str>,
    correction_ppm: f64,
    phase_deg: Option<[f64; 2]>,
    processing_warnings: &'a [String],
    ppm: &'a [f64],
    measured: &'a [f64],
    prediction: &'a structure::Prediction,
    fit: &'a spin::Fit,
}

fn run(
    dir: &Path,
    export: Option<&Path>,
    standard: Option<process::ProtonStandard>,
) -> Result<Run> {
    let entry = dir
        .file_name()
        .and_then(|s| s.to_str())
        .ok_or("Expected an entry directory")?;
    let (input, answers, acquisition) = if let Some(panel) = dir.parent()
        && panel.ends_with("input")
        && let Some(root) = panel.parent()
    {
        (
            dir.to_owned(),
            root.join("answers").join(entry),
            "nmr/set01/1H",
        )
    } else if dir.join("input").is_dir() {
        (dir.join("input"), dir.join("answers"), "1H")
    } else {
        (dir.to_owned(), dir.to_owned(), "nmr/set01/1H")
    };
    let read = |p: PathBuf| fs::read(&p).map_err(|e| format!("{}: {e}", p.display()));
    let mol =
        String::from_utf8(read(input.join(format!("{entry}.mol")))?).map_err(|e| e.to_string())?;
    // Keep the V2000 drawing and its coordinates, dropping titles and SD fields.
    let (drawing, _) = mol.split_once("M  END").ok_or("Incomplete MOL drawing")?;
    let mol = drawing
        .lines()
        .skip_while(|l| !l.trim_end().ends_with("V2000"))
        .chain(["M  END"])
        .collect::<Vec<_>>()
        .join("\n");
    let molecule = structure::parse(&mol)?;
    let raw_dir = input.join(acquisition);
    let raw = renmr::read(&[
        ("acqus", &read(raw_dir.join("acqus"))?),
        ("fid", &read(raw_dir.join("fid"))?),
    ])?;
    if raw.processed || !matches!(raw.axes.as_slice(), [a] if a.nucleus == "1H") {
        return Err("Expected a raw 1D proton acquisition".into());
    }
    let (mut data, phase_deg) = process::process_with_phase(&raw, &Default::default())?;
    if let Some(standard) = standard
        && let Some(r) = process::declared_proton_reference(&data, standard)
    {
        data.axes[0].center_ppm += r.offset_ppm;
        data.assumed_tms_ppm = Some(r.target_ppm);
        data.warnings.push(format!(
            "Declared {} at {:.5} ppm. Referenced to 0 ppm using the sample declaration.",
            r.standard, r.observed_ppm
        ));
    }
    let axis = &data.axes[0];
    let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let y: Vec<_> = data.data.iter().map(|s| s.re).collect();
    let start = Instant::now();
    let mut assignment = spin::assign_protons(&molecule, &ppm, &y, axis.frequency_mhz, || false);
    let ms = start.elapsed().as_secs_f64() * 1000.;
    if let (Some(folder), Ok(model)) = (export, &mut assignment) {
        let (mode, prediction, fit) = match model {
            spin::ProtonAssignment::Whole { prediction, fit } => ("whole", prediction, fit),
            spin::ProtonAssignment::Local(f) => ("local", &mut f.start, &mut f.fit),
        };
        fit.warnings.extend(fit.reference_warning(&data));
        let path = folder.join(format!("{entry}.json"));
        let file = fs::File::create_new(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut output = std::io::BufWriter::new(file);
        serde_json::to_writer(
            &mut output,
            &FitExport {
                entry,
                mode,
                fit_ms: ms,
                frequency_mhz: axis.frequency_mhz,
                solvent: &data.solvent,
                reference: data.assumed_proton_standard(),
                correction_ppm: axis.center_ppm - raw.axes[0].center_ppm,
                phase_deg,
                processing_warnings: &data.warnings,
                ppm: &ppm,
                measured: &y,
                prediction,
                fit,
            },
        )
        .map_err(|e| format!("{}: {e}", path.display()))?;
        output
            .flush()
            .map_err(|e| format!("{}: {e}", path.display()))?;
    }
    // This independent check runs after a whole fit in the UI.
    let screen = if matches!(&assignment, Ok(spin::ProtonAssignment::Whole { .. })) {
        case::check(&mol, &[&data]).map_or_else(|_| "error".into(), |c| c.poor_match.to_string())
    } else {
        "-".into()
    };
    Ok(Run {
        entry: entry.into(),
        answers: answers.join(format!("{entry}.str")),
        molecule,
        assignment,
        screen,
        assumed_tms: data.assumed_proton_standard() == Some("TMS"),
        ms,
    })
}

// These BMRB tables have one row per line. A quoted Details field may
// contain spaces. Reject other layouts or missing fields instead of guessing.
fn rows<'a, const N: usize>(star: &'a str, fields: [&str; N]) -> Result<Vec<[&'a str; N]>> {
    let mut lines = star.lines().map(str::trim).filter(|l| !l.is_empty());
    let first = fields[0];
    let mut table = lines.by_ref().skip_while(|l| *l != first).peekable();
    let mut columns = vec![];
    while let Some(c) = table.next_if(|l| l.starts_with('_')) {
        columns.push(c);
    }
    let mut indices = [0; N];
    for (idx, name) in indices.iter_mut().zip(fields) {
        *idx = columns
            .iter()
            .position(|&c| c == name)
            .ok_or_else(|| format!("Missing {name}"))?;
    }
    let mut out = vec![];
    for line in table {
        if line == "stop_" {
            if lines.any(|l| l == first) {
                return Err(format!("Multiple {first} tables"));
            }
            return Ok(out);
        }
        let mut row = Vec::with_capacity(columns.len());
        let mut rest = line;
        while !rest.is_empty() {
            let (value, tail) = if let Some(quote @ ('\'' | '"')) = rest.chars().next() {
                // A STAR closing quote must end the token, so an embedded
                // apostrophe in a word does not terminate the field.
                let text = &rest[1..];
                let (end, _) = text
                    .match_indices(quote)
                    .find(|(i, _)| {
                        let tail = &text[i + 1..];
                        tail.is_empty() || tail.starts_with(char::is_whitespace)
                    })
                    .ok_or_else(|| format!("Unterminated quote in {first}"))?;
                (&text[..end], &text[end + 1..])
            } else {
                rest.split_once(char::is_whitespace).unwrap_or((rest, ""))
            };
            row.push(value);
            rest = tail.trim_start();
        }
        if row.len() != columns.len() {
            return Err(format!("Unsupported row in {first}"));
        }
        out.push(indices.map(|i| row[i]));
    }
    Err(format!("Unterminated {first}"))
}

struct Reference {
    ppm: f64,
    atoms: Vec<String>,
    unique: bool,
    conflict: bool,
}

#[derive(Default)]
struct Carbon {
    refs: Vec<Reference>,
    unassigned: Vec<String>,
}

fn references(m: &structure::Molecule, star: &str) -> Result<BTreeMap<u64, Carbon>> {
    // The heavy labels anchor the comparison. STAR hydrogen numbers can
    // differ from MOL, so derive their parents from the STAR bonds alone.
    let mut heavy = BTreeMap::new();
    let mut counts = Vec::new();
    for (i, atom) in m.atoms.iter().enumerate() {
        if atom.element != "H" {
            heavy.insert(
                format!("{}{}", atom.element.to_ascii_uppercase(), atom.id),
                i,
            );
        }
        counts.push(atom.hydrogens);
    }
    let mut bonds = BTreeMap::new();
    for b in &m.bonds {
        if m.atoms[b.a].element == "H" {
            counts[b.b] += 1;
        } else if m.atoms[b.b].element == "H" {
            counts[b.a] += 1;
        } else {
            bonds.insert((b.a.min(b.b), b.a.max(b.b)), b.order);
        }
    }
    let mut labels = BTreeMap::new();
    for [atom, element] in rows(
        star,
        ["_Chem_comp_atom.Atom_ID", "_Chem_comp_atom.Type_symbol"],
    )? {
        let index = if element == "H" {
            None
        } else {
            let i = *heavy
                .get(&atom.to_ascii_uppercase())
                .ok_or_else(|| format!("Unknown heavy atom {atom}"))?;
            if !m.atoms[i].element.eq_ignore_ascii_case(element) {
                return Err(format!("Element mismatch at {atom}"));
            }
            Some(i)
        };
        if labels.insert(atom, index).is_some() {
            return Err(format!("Repeated atom label {atom}"));
        }
    }
    if labels
        .values()
        .flatten()
        .copied()
        .collect::<BTreeSet<_>>()
        .len()
        != heavy.len()
    {
        return Err("MOL and STAR heavy atom sets differ".into());
    }
    let mut parents = BTreeMap::new();
    let mut attached = vec![0; m.atoms.len()];
    for [_, a, b, order] in rows(
        star,
        [
            "_Chem_comp_bond.ID",
            "_Chem_comp_bond.Atom_ID_1",
            "_Chem_comp_bond.Atom_ID_2",
            "_Chem_comp_bond.Value_order",
        ],
    )? {
        let order = match order {
            "SING" => 1,
            "DOUB" => 2,
            "TRIP" => 3,
            "AROM" => 4,
            _ => return Err(format!("Unknown bond order {order} at {a}-{b}")),
        };
        let index = |atom: &str| {
            labels
                .get(atom)
                .copied()
                .ok_or_else(|| format!("Unknown bond endpoint {atom}"))
        };
        match (index(a)?, index(b)?) {
            (Some(i), Some(j)) => {
                // STAR uses AROM for the same labelled ring edges that
                // V2000 often encodes using Kekulé single/double bonds.
                let mol = bonds.remove(&(i.min(j), i.max(j)));
                if mol != Some(order) && !matches!((order, mol), (4, Some(1 | 2))) {
                    return Err(format!("MOL and STAR bond mismatch at {a}-{b}"));
                }
            }
            (None, None) => return Err("Unexpected H-H bond".into()),
            (Some(i), None) | (None, Some(i)) => {
                let h = if labels[a].is_none() { a } else { b };
                if order != 1 || parents.insert(h, i).is_some() {
                    return Err(format!("Invalid STAR hydrogen bond at {h}"));
                }
                attached[i] += 1;
            }
        }
    }
    if !bonds.is_empty() || parents.len() + heavy.len() != labels.len() {
        return Err("Incomplete STAR bond graph".into());
    }
    if let Some(i) = counts.iter().zip(attached).position(|(n, k)| *n != k) {
        return Err(format!(
            "Hydrogen count mismatch at {}{}",
            m.atoms[i].element, m.atoms[i].id
        ));
    }

    let mut claims: BTreeMap<&str, Vec<(f64, &str)>> = BTreeMap::new();
    for [_, atom, isotope, value, code] in rows(
        star,
        [
            "_Atom_chem_shift.ID",
            "_Atom_chem_shift.Atom_ID",
            "_Atom_chem_shift.Atom_isotope_number",
            "_Atom_chem_shift.Val",
            "_Atom_chem_shift.Ambiguity_code",
        ],
    )? {
        if isotope != "1" || matches!(value, "." | "?") {
            continue;
        }
        let parent = *parents
            .get(atom)
            .ok_or_else(|| format!("Unmapped proton {atom}"))?;
        if m.atoms[parent].element != "C" {
            continue;
        }
        let ppm = value
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or("Invalid shift")?;
        let alternatives = claims.entry(atom).or_default();
        if !alternatives.contains(&(ppm, code)) {
            alternatives.push((ppm, code));
        }
    }
    if claims.is_empty() {
        return Err("No assigned C-bound protons".into());
    }
    let mut sites: BTreeMap<u64, Carbon> = BTreeMap::new();
    for (h, i) in parents {
        let parent = &m.atoms[i];
        if parent.element != "C" {
            continue;
        }
        let carbon = sites.entry(parent.id).or_default();
        let Some(values) = claims.get(h) else {
            carbon.unassigned.push(h.into());
            continue;
        };
        // A code-1 claim with competing values is ambiguous even if the
        // competing record comes first or has a different ambiguity code.
        let conflict = values.iter().any(|(_, code)| *code == "1")
            && values.iter().any(|(ppm, _)| *ppm != values[0].0);
        for &(ppm, code) in values {
            let unique = !conflict && code == "1";
            let label = format!("{h}({code})");
            if let Some(r) = carbon.refs.iter_mut().find(|r| r.ppm == ppm) {
                r.atoms.push(label);
                r.unique &= unique;
                r.conflict |= conflict;
            } else {
                carbon.refs.push(Reference {
                    ppm,
                    atoms: vec![label],
                    unique,
                    conflict,
                });
            }
        }
    }
    Ok(sites)
}

struct Site {
    ppm: f64,
    support: f64,
    count: usize,
}

impl Site {
    fn matches(&self, reference: &Reference) -> bool {
        (reference.ppm - TOLERANCE..=reference.ppm + TOLERANCE).contains(&self.ppm)
    }
}

// A parent yields a pooled site or two split sites. Maximize one-to-one
// supported hits first, then minimize absolute error. Sorting by ppm alone
// can miss a valid match when the other prediction is far away.
fn pair<'a>(
    refs: &'a mut [Reference],
    sites: &'a mut [Site],
) -> impl Iterator<Item = (&'a Reference, Option<&'a Site>)> {
    if let [r] = refs {
        sites.sort_by(|a, b| {
            (a.support < SUPPORT)
                .cmp(&(b.support < SUPPORT))
                .then_with(|| (a.ppm - r.ppm).abs().total_cmp(&(b.ppm - r.ppm).abs()))
        });
    } else if let [s] = sites {
        refs.sort_by(|a, b| (a.ppm - s.ppm).abs().total_cmp(&(b.ppm - s.ppm).abs()));
    } else if let [a, b] = sites
        && refs.len() >= 2
    {
        if a.ppm > b.ppm {
            std::mem::swap(a, b);
        }
        let mut best = (usize::MAX, f64::INFINITY);
        let mut choice = (0, 1);
        for (i, r) in refs.iter().enumerate() {
            for (j, t) in refs.iter().enumerate() {
                if i == j {
                    continue;
                }
                let misses = usize::from(a.support >= SUPPORT && !a.matches(r))
                    + usize::from(b.support >= SUPPORT && !b.matches(t));
                let cost = (misses, (a.ppm - r.ppm).abs() + (b.ppm - t.ppm).abs());
                if cost < best {
                    best = cost;
                    choice = (i, j);
                }
            }
        }
        let (i, j) = choice;
        refs.swap(0, i);
        refs.swap(1, if j == 0 { i } else { j });
    }
    let mut fits = sites.iter();
    refs.iter().map(move |r| (r, fits.next()))
}

fn score(run: Run, details: &mut impl Write) -> Result<()> {
    let (truth, reference_error) = match fs::read_to_string(&run.answers)
        .map_err(|e| format!("{}: {e}", run.answers.display()))
        .and_then(|text| references(&run.molecule, &text))
    {
        Ok(sites) => (sites, None),
        Err(error) => (BTreeMap::new(), Some(error)),
    };
    let mut fitted: BTreeMap<u64, Vec<Site>> = BTreeMap::new();
    let mut residual = "-".to_string();
    let mut poor = "-".to_string();
    let mut clustered = "-".to_string();
    let mode = match &run.assignment {
        Ok(result) => {
            let (mode, p, fit, relative_error) = match result {
                spin::ProtonAssignment::Whole { prediction, fit } => {
                    ("whole", prediction, fit, fit.relative_error)
                }
                spin::ProtonAssignment::Local(f) => (
                    if f.alternative.is_some() {
                        "ambiguous"
                    } else {
                        "local"
                    },
                    &f.start,
                    &f.fit,
                    f.window_error,
                ),
            };
            residual = format!("{:.3}", 100. * relative_error);
            poor = fit.poor_match.to_string();
            clustered = fit.clustered.to_string();
            for (i, (s, &support)) in fit.system.spins.iter().zip(&fit.support).enumerate() {
                // Every symmetry copy reports the shared site on its own parent.
                for ids in p.copies(i) {
                    if run
                        .molecule
                        .atoms
                        .iter()
                        .any(|a| a.id == ids[0] && a.element == "C")
                    {
                        fitted.entry(ids[0]).or_default().push(Site {
                            ppm: s.ppm,
                            support,
                            count: s.count,
                        });
                    }
                }
            }
            mode
        }
        Err(_) => "failed",
    };
    let entry = run.entry;
    let (mut n, mut correct, mut wrong, mut shown, mut shown_ok) = (0, 0, 0, 0, 0);
    let (mut ambiguous_parents, mut ambiguous_values, mut conflict_parents) = (0, 0, 0);
    let (mut compatibility_sites, mut compatible) = (0, 0);
    let mut error = 0.;
    let mut extra = 0;
    for (parent, mut carbon) in truth {
        let mut sites = fitted.remove(&parent).unwrap_or_default();
        if sites.len() > 2 {
            return Err(format!("More than two fits on C{parent}"));
        }
        carbon.refs.sort_by_key(|r| !r.unique);
        let required = carbon.refs.partition_point(|r| r.unique);
        n += required;
        if required < carbon.refs.len() {
            ambiguous_parents += 1;
            ambiguous_values += carbon.refs.len() - required;
            conflict_parents += usize::from(carbon.refs.iter().any(|r| r.conflict));
            compatibility_sites += sites.len().saturating_sub(required);
        }
        // Reserve fits for primary references before considering alternatives.
        let mut available = sites.as_mut_slice();
        let (primary, alternatives) = carbon.refs.split_at_mut(required);
        for refs in [primary, alternatives] {
            let used = refs.len().min(available.len());
            for (r, site) in pair(refs, available) {
                let class = if r.unique {
                    "primary"
                } else if r.conflict {
                    "conflict"
                } else {
                    "ambiguous"
                };
                let mut values = "-\t-\t-\t-".into();
                let outcome = if let Some(s) = site {
                    let d = (r.ppm - s.ppm).abs();
                    let ok = s.matches(r);
                    values = format!("{}\t{}\t{}\t{d}", s.count, s.ppm, s.support);
                    if !r.unique {
                        if s.support < SUPPORT {
                            "weak_alternative"
                        } else if ok {
                            compatible += 1;
                            "compatible"
                        } else {
                            "incompatible"
                        }
                    } else {
                        shown += 1;
                        shown_ok += usize::from(ok);
                        if s.support < SUPPORT {
                            "weak"
                        } else {
                            error += d;
                            if ok {
                                correct += 1;
                                "accurate"
                            } else {
                                wrong += 1;
                                "wrong"
                            }
                        }
                    }
                } else if r.unique {
                    "missing"
                } else {
                    "alternative"
                };
                writeln!(
                    details,
                    "{entry}\tC{parent}\t{}\t{}\t{values}\t{outcome}\t{clustered}\t{class}",
                    r.atoms.join(","),
                    r.ppm
                )
                .map_err(|e| e.to_string())?;
            }
            available = &mut available[used..];
        }
        if !carbon.unassigned.is_empty() {
            writeln!(
                details,
                "{entry}\tC{parent}\t{}\t-\t-\t-\t-\t-\tno_reference\t{clustered}\t-",
                carbon.unassigned.join(",")
            )
            .map_err(|e| e.to_string())?;
        }
        for s in available {
            extra += 1;
            writeln!(
                details,
                "{entry}\tC{parent}\t-\t-\t{}\t{}\t{}\t-\textra_fit\t{clustered}\t-",
                s.count, s.ppm, s.support
            )
            .map_err(|e| e.to_string())?;
        }
    }
    if reference_error.is_none() && !fitted.is_empty() {
        return Err("Fitted carbon without attached STAR hydrogen".into());
    }
    let covered = correct + wrong;
    let mae = if covered == 0 {
        "-".into()
    } else {
        format!("{:.6}", error / covered as f64)
    };
    let (coverage, status) = if reference_error.is_some() {
        ("-".into(), "unsupported")
    } else if n == 0 {
        ("-".into(), "ambiguous_only")
    } else {
        (format!("{:.1}", 100. * covered as f64 / n as f64), "scored")
    };
    let reason = run
        .assignment
        .err()
        .into_iter()
        .chain(reference_error)
        .collect::<Vec<_>>()
        .join(" / ")
        .replace(['\r', '\n', '\t'], " ");
    println!(
        "{entry}\t{mode}\t{n}\t{correct}\t{wrong}\t{}\t{coverage}\t{mae}\t{shown}\t{shown_ok}\t{extra}\t{n}\t{correct}\t{residual}\t{poor}\t{}\t{:.2}\t{reason}\t{clustered}\t{}\t{status}\t{ambiguous_parents}\t{ambiguous_values}\t{conflict_parents}\t{compatibility_sites}\t{compatible}",
        n - covered,
        run.screen,
        run.ms,
        run.assumed_tms
    );
    Ok(())
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1).peekable();
    let mut output = None;
    let mut export = None;
    let mut standard = None;
    while let Some(flag) = args.next_if(|s| s == "--sites" || s == "--fits" || s == "--standard") {
        if flag == "--standard" {
            standard = Some(match args.next().as_deref().and_then(|s| s.to_str()) {
                Some("DSS") => process::ProtonStandard::Dss,
                Some("TMS") => process::ProtonStandard::Tms,
                _ => return Err("Expected DSS or TMS after --standard".into()),
            });
        } else if flag == "--sites" {
            output = Some(args.next().ok_or("Expected a TSV file after --sites")?);
        } else {
            export = Some(PathBuf::from(
                args.next().ok_or("Expected a directory after --fits")?,
            ));
        }
    }
    if let Some(path) = &export {
        fs::create_dir_all(path)?;
    }
    let mut dirs = BTreeSet::new();
    for mut dir in args.map(PathBuf::from) {
        if dir
            .file_name()
            .is_some_and(|s| s.to_string_lossy().starts_with("bmse"))
            || dir.join("input/1H").is_dir()
            || dir.join("nmr").is_dir()
        {
            dirs.insert(dir);
        } else {
            if dir.join("input").is_dir() {
                dir = dir.join("input");
            }
            for child in fs::read_dir(&dir)? {
                let child = child?;
                if child.file_type()?.is_dir()
                    && child.file_name().to_string_lossy().starts_with("bmse")
                {
                    dirs.insert(child.path());
                }
            }
        }
    }
    if dirs.is_empty() {
        return Err("Pass BMRB entry or panel directories".into());
    }
    // Collect eagerly: scoring reads no answer until the final fit returns.
    let runs: Vec<_> = dirs
        .iter()
        .map(|dir| run(dir, export.as_deref(), standard))
        .collect();
    let mut sites = Vec::new();
    writeln!(
        sites,
        "entry\tparent\tH(ambiguity)\treference_ppm\tfit_nH\tfit_ppm\tsupport\tabs_error_ppm\tstatus\tclustered\treference_class"
    )?;
    println!(
        "entry\tmode\tsites\taccurate\twrong\tmissing\tcoverage_pct\tmae_ppm\tshown\tshown_accurate\textra\tcode1\tcode1_accurate\tresidual_pct\tfit_poor\tscreen_poor\tfit_ms\terror\tclustered\tassumed_tms\treference_status\tambiguous_parents\tambiguous_values\tconflict_parents\tcompatibility_sites\tcompatible"
    );
    for (dir, result) in dirs.iter().zip(runs) {
        let offset = sites.len();
        if let Err(error) = result.and_then(|run| score(run, &mut sites)) {
            sites.truncate(offset);
            let label = dir.file_name().unwrap_or_default().to_string_lossy();
            let reason = error.replace(['\r', '\n', '\t'], " ");
            println!(
                "{label}\tunsupported\t0\t0\t0\t0\t-\t-\t0\t0\t0\t0\t0\t-\t-\t-\t-\t{reason}\t-\t-\tunsupported\t0\t0\t0\t0\t0"
            );
        }
    }
    if let Some(path) = output {
        fs::write(path, sites)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quoted_star_details_are_one_field() {
        let star = "_id\n_details\n_code\n\
                    1 'Theoretical calculations used for assignment' 1\n\
                    2 \"another assignment\" 4\n\
                    3 'author's estimate' 2\nstop_";
        let fields = ["_id", "_code", "_details"];
        assert_eq!(
            rows(star, fields).unwrap(),
            [
                ["1", "1", "Theoretical calculations used for assignment"],
                ["2", "4", "another assignment"],
                ["3", "2", "author's estimate"],
            ]
        );
        assert!(rows(&star.replace("estimate'", "estimate"), fields).is_err());
        assert!(rows(&star.replace("estimate' 2", "estimate'"), fields).is_err());
    }

    #[test]
    fn missing_ambiguity_column_is_unscorable() {
        let mol =
            structure::parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol")).unwrap();
        let star = include_str!("../../../fixtures/bmse000944/bmse000944.str").replace(
            "_Atom_chem_shift.Ambiguity_code",
            "_Atom_chem_shift.Details",
        );
        assert_eq!(
            references(&mol, &star).err().as_deref(),
            Some("Missing _Atom_chem_shift.Ambiguity_code")
        );
    }

    #[test]
    fn pooled_and_split_shifts_are_paired_only_once() {
        let mut refs = [3.02, 3.06].map(|ppm| Reference {
            ppm,
            atoms: vec![],
            conflict: false,
            unique: true,
        });
        let mut pooled = [Site {
            ppm: 3.05,
            support: 1.,
            count: 2,
        }];
        let scores = pair(&mut refs, &mut pooled)
            .map(|(r, s)| (r.ppm, s.map(|s| s.ppm)))
            .collect::<Vec<_>>();
        assert_eq!(scores, [(3.06, Some(3.05)), (3.02, None)]);
        let mut split = [3.061, 3.021].map(|ppm| Site {
            ppm,
            support: 1.,
            count: 1,
        });
        assert!(pair(&mut refs, &mut split).all(|(r, s)| (r.ppm - s.unwrap().ppm).abs() < 0.002));
        assert_eq!(
            pair(&mut refs[1..], &mut split)
                .next()
                .unwrap()
                .1
                .unwrap()
                .ppm,
            3.061
        );
    }

    #[test]
    fn deposit_uses_atom_id_and_groups_equivalent_h_only_on_their_parent() {
        let mol =
            structure::parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol")).unwrap();
        let star = include_str!("../../../fixtures/bmse000944/bmse000944.str");
        let sites = references(&mol, star).unwrap();
        assert_eq!(sites.len(), 4);
        let methyl = &sites[&1].refs;
        assert_eq!(methyl.len(), 1);
        assert_eq!(methyl[0].atoms.len(), 3);
        assert!(methyl[0].atoms.contains(&"H10(1)".into()));
        assert_eq!(methyl[0].ppm, 1.29);
        assert_eq!(sites[&3].refs[0].ppm, 4.209);
        assert!(references(&mol, &star.replace("C1   H10", "C2   H10")).is_err());
    }

    #[test]
    fn star_hydrogens_follow_deposited_bonds_without_permuting_carbons() {
        let mol =
            structure::parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol")).unwrap();
        let star = include_str!("../../../fixtures/bmse000944/bmse000944.str");
        let renamed = star.replace("H10", "H99");
        let sites = references(&mol, &renamed).unwrap();
        assert_eq!(sites[&1].refs[0].ppm, 1.29);
        assert!(sites[&1].refs[0].atoms.contains(&"H99(1)".into()));
        assert!(references(&mol, &star.replace("C3   C1", "C3   C2")).is_err());
    }

    #[test]
    fn star_aromatic_edges_can_match_kekule_bonds() {
        let mol =
            structure::parse(include_str!("../../../fixtures/bmse000597/bmse000597.mol")).unwrap();
        let star = include_str!("../../../fixtures/bmse000597/bmse000597.str");
        let aromatic = star
            .replace("SING   C8    C4", "AROM   C8    C4")
            .replace("DOUB   C8    C7", "AROM   C8    C7");
        assert_eq!(aromatic.matches("AROM   C8").count(), 2);
        assert!(references(&mol, &aromatic).is_ok());
        assert!(references(&mol, &aromatic.replace("DOUB   O9", "SING   O9")).is_err());
    }

    #[test]
    fn contradictory_code_one_shifts_do_not_create_primary_sites() {
        let mol =
            structure::parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol")).unwrap();
        let star = include_str!("../../../fixtures/bmse000944/bmse000944.str");
        let row = star
            .lines()
            .find(|l| l.contains("H10") && l.contains("1.290"))
            .unwrap();
        let star = star.replace(
            row,
            &format!("{row}\n{row}\n{}", row.replace("1.290", "1.490")),
        );
        let sites = references(&mol, &star).unwrap();
        assert_eq!(sites[&1].refs.len(), 2);
        assert!(sites[&1].refs.iter().all(|r| !r.unique && r.conflict));
        assert_eq!(
            sites[&1].refs.iter().map(|r| r.atoms.len()).sum::<usize>(),
            4
        );
    }

    #[test]
    fn competing_alternatives_only_get_one_match_per_fit() {
        let mut refs = [1., 1.1, 1.2, 1.3].map(|ppm| Reference {
            ppm,
            atoms: vec![],
            conflict: false,
            unique: false,
        });
        let mut split = [1.101, 1.301].map(|ppm| Site {
            ppm,
            support: SUPPORT,
            count: 1,
        });
        let matched: Vec<_> = pair(&mut refs, &mut split)
            .filter_map(|(r, site)| site.filter(|s| s.matches(r)).map(|_| r.ppm))
            .collect();
        assert_eq!(matched, [1.1, 1.3]);

        // Sorting both sides would map 1.1 to 1.0 and miss the only hit.
        split[0].ppm = 1.1;
        refs[0].ppm = 1.;
        refs[1].ppm = 1.1;
        assert_eq!(
            pair(&mut refs[..2], &mut split)
                .filter(|(r, s)| s.is_some_and(|s| s.matches(r)))
                .count(),
            1
        );
    }

    #[test]
    fn a_weak_site_cannot_displace_a_supported_match() {
        let mut refs = [Reference {
            ppm: 3.0,
            atoms: vec![],
            conflict: false,
            unique: true,
        }];
        let mut split = [
            Site {
                ppm: 3.,
                support: 0.39,
                count: 1,
            },
            Site {
                ppm: 3.04,
                support: 0.4,
                count: 1,
            },
        ];
        let (_, fit) = pair(&mut refs, &mut split).next().unwrap();
        assert_eq!(fit.unwrap().ppm, 3.04);
    }
}
