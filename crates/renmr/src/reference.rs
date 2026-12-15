//! Reference suggestions only. Neither solvent metadata nor ppm proximity
//! establishes identity. Keep the measured axis unchanged until confirmation.
use crate::Result;

#[derive(Debug, Clone)]
pub struct Entry {
    pub solvent: String,
    pub nucleus: String,
    pub compound: String,
    pub site: String,
    pub ppm: f64,
    pub multiplicity: String,
}

/// Parse a local UTF-8 peak list. No table contents are embedded in builds.
pub fn read_table(text: &str) -> Result<Vec<Entry>> {
    let mut rows = text
        .trim_start_matches('\u{feff}')
        .lines()
        .enumerate()
        .filter(|(_, s)| !s.starts_with('#') && !s.trim().is_empty());
    if rows.next().map(|(_, s)| s) != Some("solvent\tnucleus\tcompound\tsite\tppm\tmultiplicity") {
        return Err(
            "Expected solvent, nucleus, compound, site, ppm and multiplicity TSV columns".into(),
        );
    }
    let mut entries = vec![];
    for (i, line) in rows {
        let fields: Vec<_> = line.split('\t').map(str::trim).collect();
        let bad = || format!("Invalid reference on TSV line {}", i + 1);
        let &[solvent, nucleus, compound, site, ppm, multiplicity] = fields.as_slice() else {
            return Err(bad());
        };
        let ppm = ppm.parse::<f64>().map_err(|_| bad())?;
        if solvent.is_empty()
            || compound.is_empty()
            || !matches!(nucleus, "1H" | "13C")
            || !ppm.is_finite()
        {
            return Err(bad());
        }
        entries.push(Entry {
            solvent: solvent.into(),
            nucleus: nucleus.into(),
            compound: compound.into(),
            site: site.into(),
            ppm,
            multiplicity: multiplicity.into(),
        });
    }
    if entries.is_empty() {
        return Err("No reference peaks in this table".into());
    }
    Ok(entries)
}

pub fn solvent_key(s: &str) -> String {
    let normalized: String = s
        .to_lowercase()
        .chars()
        .filter_map(|c| match c {
            '₀'..='₉' => char::from_digit(c as u32 - '₀' as u32, 10),
            ' ' | '-' | '–' | '—' | '−' | '_' | '(' | ')' | '[' | ']' => None,
            _ => Some(c),
        })
        .collect();
    match normalized.as_str() {
        "chloroformd" | "chloroform" | "cdcl3" => "cdcl3",
        "dimethylsulfoxided6" | "dmsod6" | "d6dmso" | "dmso" | "cd32so" | "cd3socd3" => "dmsod6",
        "methanold4" | "methanol" | "meodd4" | "meod" | "cd3od" => "cd3od",
        "benzene" | "benzened6" | "d6benzene" | "c6d6" => "c6d6",
        "acetonitriled3" | "acetonitrile" | "mecnd3" | "d3mecn" | "cd3cn" => "cd3cn",
        "acetone" | "acetoned6" | "d6acetone" | "cd32co" => "acetoned6",
        "dichloromethaned2" | "dichloromethane" | "dcmd2" | "dcm" | "cd2cl2" => "cd2cl2",
        "tetrahydrofurand8" | "tetrahydrofuran" | "thfd8" | "d8thf" | "thf" => "thfd8",
        "toluened8" | "d8toluene" | "toluene" | "c7d8" => "toluened8",
        "d2o" | "deuteriumoxide" | "waterd2" => "d2o",
        _ => return normalized,
    }
    .into()
}

#[derive(Debug, Clone)]
pub struct Anchor {
    pub solvent: String,
    pub observed: f64,
    pub target: f64,
    pub from_metadata: bool,
}

/// Typical calibration values. See docs/references.md for conventions.
/// Water and exchangeable OH are deliberately excluded from alignment.
const STANDARDS: &[(&str, &[f64], &[f64])] = &[
    ("CDCl3", &[7.26], &[77.16]),
    ("DMSO-d6", &[2.50], &[39.52]),
    ("CD3OD", &[3.31], &[49.00]),
    ("CD3CN", &[1.94], &[1.32, 118.26]),
    ("acetone-d6", &[2.05], &[29.84, 206.26]),
    ("C6D6", &[7.16], &[128.06]),
    ("CD2Cl2", &[5.32], &[53.84]),
    ("THF-d8", &[1.72, 3.58], &[25.31, 67.21]),
];

/// Typical residual solvent peak positions (ppm) for exclusion/annotation.
pub fn solvent_targets(solvent: &str, nucleus: &str) -> &'static [f64] {
    let key = solvent_key(solvent);
    match (key.as_str(), nucleus) {
        ("cdcl3", "1H") => &[7.26],
        ("cdcl3", "13C") => &[77.16],
        ("dmsod6", "1H") => &[2.50],
        ("dmsod6", "13C") => &[39.52],
        ("cd3od", "1H") => &[3.31],
        ("cd3od", "13C") => &[49.00],
        ("cd3cn", "1H") => &[1.94],
        ("cd3cn", "13C") => &[1.32, 118.26],
        ("acetoned6", "1H") => &[2.05],
        ("acetoned6", "13C") => &[29.84, 206.26],
        ("c6d6", "1H") => &[7.16],
        ("c6d6", "13C") => &[128.06],
        ("cd2cl2", "1H") => &[5.32],
        ("cd2cl2", "13C") => &[53.84],
        ("thfd8", "1H") => &[1.72, 3.58],
        ("thfd8", "13C") => &[25.31, 67.21],
        ("toluened8", "1H") => &[2.08, 6.97, 7.01, 7.09],
        ("toluened8", "13C") => &[20.43, 125.13, 127.96, 128.87, 137.48],
        ("d2o", "1H") => &[4.79],
        _ => &[],
    }
}

/// Use clustered centers from resolved peaks. If metadata are missing,
/// require multiple independent positions agreeing in offset or a recognizable
/// CDCl3 carbon triplet. Never infer the solvent from a lone proton singlet.
pub fn anchors(solvent: &str, nucleus: &str, mhz: f64, peaks: &[f64]) -> Vec<Anchor> {
    let carbon = match nucleus {
        "1H" => false,
        "13C" => true,
        _ => return vec![],
    };
    let key = solvent_key(solvent);
    let supplied = !matches!(key.as_str(), "" | "unknown" | "none" | "unreported");
    let mut result = vec![];
    for &(name, h, c) in STANDARDS {
        if supplied && key != solvent_key(name) {
            continue;
        }
        let mut candidates = vec![];
        let mut triplet = false;
        for &target in if carbon { c } else { h } {
            let mut near: Vec<_> = peaks
                .iter()
                .copied()
                .filter(|p| (p - target).abs() < if carbon { 0.25 + 60. / mhz } else { 0.04 })
                .collect();
            near.sort_by(f64::total_cmp);
            let center = if carbon && name == "CDCl3" {
                let mut triples = near.windows(3).filter(|w| {
                    (w[1] - target).abs() < 0.25
                        && w.windows(2).all(|p| ((p[1] - p[0]) * mhz - 32.).abs() < 5.)
                });
                let Some(w) = triples.next() else { continue };
                if triples.next().is_some() {
                    continue;
                }
                triplet = true;
                w[1]
            } else if near.len() == 1 {
                near[0]
            } else if matches!(near.len(), 3 | 5 | 7) {
                let step = (near[near.len() - 1] - near[0]) * mhz / (near.len() - 1) as f64;
                let range = if carbon { 15.0..=40.0 } else { 0.8..=3.5 };
                if !range.contains(&step)
                    || near
                        .windows(2)
                        .any(|p| ((p[1] - p[0]) * mhz - step).abs() > step * 0.15)
                {
                    continue;
                }
                near[near.len() / 2]
            } else {
                continue;
            };
            if (center - target).abs() <= if carbon { 0.25 } else { 0.04 } {
                candidates.push(Anchor {
                    solvent: name.into(),
                    observed: center,
                    target,
                    from_metadata: supplied,
                })
            }
        }
        if supplied
            || triplet
            || (candidates.len() >= 2
                && candidates.windows(2).all(|w| {
                    ((w[1].observed - w[1].target) - (w[0].observed - w[0].target)).abs()
                        < if carbon { 0.08 } else { 0.015 }
                }))
        {
            result.extend(candidates)
        }
    }
    result
}

/// Return all compatible hits within the tolerance. Never silently choose a
/// compound on the basis of one chemical shift.
pub fn nearby<'a>(
    rows: &'a [Entry],
    solvent: &str,
    nucleus: &str,
    ppm: f64,
    tolerance: f64,
) -> Vec<&'a Entry> {
    let key = solvent_key(solvent);
    let mut hits: Vec<_> = rows
        .iter()
        .filter(|e| {
            e.nucleus == nucleus
                && (e.ppm - ppm).abs() <= tolerance
                && solvent_key(&e.solvent) == key
        })
        .collect();
    hits.sort_by(|a, b| (a.ppm - ppm).abs().total_cmp(&(b.ppm - ppm).abs()));
    hits
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn solvent_hints_require_matching_context() {
        assert!(anchors("", "1H", 400., &[7.26]).is_empty());
        assert!(anchors("D2O", "1H", 400., &[4.79]).is_empty());
        assert!(anchors("CDCl3", "1H", 400., &[7.25, 7.27]).is_empty());
        assert!(anchors("", "13C", 125., &[77.16]).is_empty());
        let triplet = anchors("unknown", "13C", 125., &[77.32, 77.064, 76.808]);
        assert_eq!(triplet.len(), 1);
        assert!(!triplet[0].from_metadata);
        assert!((triplet[0].target - triplet[0].observed - 0.096).abs() < 1e-9);
        assert_eq!(
            anchors("DMSO_d6", "1H", 400., &[2.49, 2.495, 2.5, 2.505, 2.51])[0].target,
            2.5
        );
        assert_eq!(anchors("", "1H", 500., &[1.73, 3.59]).len(), 2);
        assert!(anchors("", "1H", 500., &[1.69, 3.61]).is_empty());
    }
    #[test]
    fn local_table_keeps_competing_matches_and_excludes_other_solvents() {
        let header = "# local\nsolvent\tnucleus\tcompound\tsite\tppm\tmultiplicity\n";
        let rows = read_table(&format!(
            "{header}CDCl3\t1H\tX\tA\t3.21\ts\nCDCl3\t1H\tY\t\t3.22\t\nC6D6\t1H\tZ\tB\t3.22\tm"
        ))
        .unwrap();
        let hits = nearby(&rows, "CDCl₃", "1H", 3.219, 0.03);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[0].compound, "Y");
        assert!(read_table(&format!("{header}X\t13C\tZ\t\tNaN\t")).is_err());
    }
}
