//! Local reference search in the nmrshiftdb2 SDF with signals.
//! See docs/shiftdb.md for data provenance, interpretation and licensing.
use crate::Result;
use std::io::BufRead;

/// Include this notice when showing results from the official database.
pub const NOTICE: &str = "Contains information from nmrshiftdb2 (https://www.nmrshiftdb.org), made available under the nmrshiftdb2 Database License (https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt).";

#[derive(Debug)]
pub struct Hit {
    pub molecule_id: u64,
    pub inchi_key: String,
    /// Index within this SDF record, not a global spectrum identifier.
    pub spectrum: usize,
    pub solvent: Option<String>,
    pub reference_count: usize,
    pub matched: usize,
    pub mean_error_ppm: f64,
}

#[derive(Debug, Default)]
pub struct Search {
    pub records: usize,
    pub spectra_compared: usize,
    pub observed_count: usize,
    pub hits: Vec<Hit>,
}

// The export stores metadata as "0:first value 1:second value ...", sometimes
// out of order and with gaps. Only an integer at a word boundary starts a field.
fn indexed(text: &str, index: usize) -> Option<&str> {
    let mut start = None;
    for (pos, _) in text.match_indices(':') {
        let key = text[..pos].rsplit(' ').next()?;
        if let Ok(n) = key.parse::<usize>() {
            if let Some(from) = start {
                return Some(text[from..pos - key.len()].trim());
            }
            if n == index {
                start = Some(pos + 1);
            }
        }
    }
    start.map(|from| text[from..].trim())
}

// Sorted points admit a non-crossing optimum. At each pair, drop either
// point or use both once. Maximize cardinality, then minimize total error.
fn align(observed: &[f64], reference: &[f64], tolerance: f64) -> (usize, f64) {
    let better = |a: (usize, f64), b: (usize, f64)| {
        if a.0 > b.0 || (a.0 == b.0 && a.1 < b.1) {
            a
        } else {
            b
        }
    };
    let mut row = vec![(0, 0.); observed.len() + 1];
    for &r in reference {
        let mut diag = (0, 0.);
        for (i, &o) in observed.iter().enumerate() {
            let above = row[i + 1];
            let mut best = better(row[i], above);
            let delta = (r - o).abs();
            if delta <= tolerance {
                best = better(best, (diag.0 + 1, diag.1 + delta));
            }
            row[i + 1] = best;
            diag = above;
        }
    }
    row[observed.len()]
}

/// Compare distinct 1H or 13C shift centers against individual spectra.
/// Skip spectra with Program or NMRProgram metadata. An optional solvent
/// filter matches a complete name or a parenthesized abbreviation.
/// Rank nonzero matches by Sørensen–Dice overlap, then mean absolute error.
pub fn search(
    mut source: impl BufRead,
    nucleus: &str,
    observed_ppm: &[f64],
    tolerance_ppm: f64,
    solvent: Option<&str>,
    limit: usize,
) -> Result<Search> {
    if !matches!(nucleus, "1H" | "13C") {
        return Err("Choose 1H or 13C".into());
    }
    if observed_ppm.is_empty() || !observed_ppm.iter().all(|p| p.is_finite()) {
        return Err("Supply finite observed shifts in ppm".into());
    }
    if !tolerance_ppm.is_finite() || tolerance_ppm <= 0. || limit == 0 {
        return Err("Tolerance and result limit must be positive".into());
    }
    let mut observed = observed_ppm.to_vec();
    observed.sort_unstable_by(f64::total_cmp);
    observed.dedup();
    let mut out = Search {
        observed_count: observed.len(),
        ..Default::default()
    };
    let prefix = format!("Spectrum {nucleus} ");
    let mut record = String::new();
    let mut has_spectra = false;
    loop {
        let from = record.len();
        if source.read_line(&mut record).map_err(|e| e.to_string())? == 0 {
            if !record.trim().is_empty() {
                return Err(format!("Unterminated SDF record {}", out.records + 1));
            }
            break;
        }
        if record[from..].trim() != "$$$$" {
            continue;
        }
        out.records += 1;
        let mut fields = record.lines();
        let mut id = None;
        let mut key = "";
        let mut solvents = "";
        let mut programs = ["", ""];
        let mut spectra = Vec::new();
        while let Some(line) = fields.next() {
            let Some(name) = line
                .strip_prefix('>')
                .and_then(|s| s.trim().strip_prefix('<')?.strip_suffix('>'))
            else {
                continue;
            };
            let value = fields.next().unwrap_or_default().trim();
            has_spectra |= name.starts_with("Spectrum ");
            match name {
                "nmrshiftdb2 ID" => id = value.parse::<u64>().ok(),
                "INChI key" => key = value,
                "Solvent" => solvents = value,
                "Program" => programs[0] = value,
                "NMRProgram" => programs[1] = value,
                _ => {
                    if let Some(index) = name.strip_prefix(&prefix) {
                        spectra.push((
                            index
                                .parse::<usize>()
                                .map_err(|_| format!("Invalid {name}"))?,
                            value,
                        ));
                    }
                }
            }
        }
        let molecule_id =
            id.ok_or_else(|| format!("Missing nmrshiftdb2 ID in record {}", out.records))?;
        for (spectrum, signals) in spectra {
            if signals.is_empty() || programs.iter().any(|p| indexed(p, spectrum).is_some()) {
                continue;
            }
            let label = indexed(solvents, spectrum).filter(|v| !v.is_empty());
            if let Some(wanted) = solvent {
                let Some(name) = label else { continue };
                let alias = name
                    .split_once(" (")
                    .and_then(|(_, suffix)| suffix.strip_suffix(')'));
                if !name.eq_ignore_ascii_case(wanted)
                    && !alias.is_some_and(|a| {
                        !name.contains(" + ")
                            && a.split(", ").any(|v| v.eq_ignore_ascii_case(wanted))
                    })
                {
                    continue;
                }
            }
            let mut reference = Vec::new();
            for signal in signals.split_terminator('|') {
                let ppm = signal
                    .split_once(';')
                    .and_then(|(p, _)| p.parse::<f64>().ok())
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| {
                        format!("Invalid shift in molecule {molecule_id}, spectrum {spectrum}")
                    })?;
                reference.push(ppm);
            }
            reference.sort_unstable_by(f64::total_cmp);
            reference.dedup();
            out.spectra_compared += 1;
            let (matched, error) = align(&observed, &reference, tolerance_ppm);
            if matched == 0 {
                continue;
            }
            let hit = Hit {
                molecule_id,
                inchi_key: key.to_owned(),
                spectrum,
                solvent: label.map(String::from),
                reference_count: reference.len(),
                matched,
                mean_error_ppm: error / matched as f64,
            };
            let overlap = |h: &Hit| h.matched as f64 / (observed.len() + h.reference_count) as f64;
            let pos = out.hits.partition_point(|h| {
                overlap(h) > overlap(&hit)
                    || (overlap(h) == overlap(&hit) && h.mean_error_ppm <= hit.mean_error_ppm)
            });
            if pos < limit {
                out.hits.insert(pos, hit);
                out.hits.truncate(limit);
            }
        }
        record.clear();
    }
    if out.records == 0 {
        return Err("No nmrshiftdb2 records".into());
    }
    if !has_spectra {
        return Err("No spectrum fields. Choose nmrshiftdb2withsignals.sd".into());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Original synthetic property blocks, with metadata in a different order
    // from the spectra. Molecular coordinates are outside the search input.
    const EXAMPLE: &str = "M  END
> <nmrshiftdb2 ID>
101

> <Spectrum 13C 0>
1;0Q;0|2;0D;1|

> <Spectrum 1H 1>
1;0;0|2;0;1|

> <Spectrum 1H 2>
1;0;0|2;0;1|

> <Spectrum 1H 3>
2;0;1|1.04;0;0|2;0;2|

> <Spectrum 1H 10>
1;0;0|2;0;1|3;0;2|

> <Program>
1:predictor

> <NMRProgram>
2:calculation

> <Solvent>
10:Unknown 3:Solvent B (BB, B2) 0:Solvent A (AA)

$$$$
M  END
> <nmrshiftdb2 ID>
102

> <INChI key>
synthetic

> <Spectrum 1H 0>
1;0;1|2;0;0|

$$$$
";

    #[test]
    fn matches_spectra_individually_with_indexed_metadata() {
        let data = EXAMPLE.replace('\n', "\r\n");
        let result = search(data.as_bytes(), "1H", &[2., 1., 2.], 0.05, None, 2).unwrap();
        assert_eq!(
            (
                result.records,
                result.spectra_compared,
                result.observed_count
            ),
            (2, 3, 2)
        );
        assert_eq!(result.hits.len(), 2);
        let best = &result.hits[0];
        assert_eq!((best.molecule_id, best.spectrum, best.matched), (102, 0, 2));
        assert_eq!(best.inchi_key, "synthetic");
        assert_eq!(best.solvent, None);
        let second = &result.hits[1];
        assert_eq!(
            (second.molecule_id, second.spectrum, second.reference_count),
            (101, 3, 2)
        );
        assert!((second.mean_error_ppm - 0.02).abs() < 1e-8);
        assert_eq!(second.solvent.as_deref(), Some("Solvent B (BB, B2)"));
        let filtered = search(data.as_bytes(), "1H", &[1.], 0.1, Some("b2"), 5).unwrap();
        assert_eq!(filtered.spectra_compared, 1);
        assert_eq!(filtered.hits[0].spectrum, 3);
        let carbon = search(data.as_bytes(), "13C", &[8.], 0.5, Some("AA"), 1).unwrap();
        assert_eq!(carbon.spectra_compared, 1);
        assert!(carbon.hits.is_empty());
    }

    #[test]
    fn a_position_is_used_once_and_the_closest_pair_can_be_suboptimal() {
        assert_eq!(align(&[0., 1.], &[0.75], 1.), (1, 0.25));
        assert_eq!(align(&[0.75], &[0., 1.], 1.), (1, 0.25));
        assert_eq!(align(&[0., 1.], &[0.75, 1.75], 1.), (2, 1.5));
    }

    #[test]
    fn invalid_query_and_damaged_download_fail_clearly() {
        for (nucleus, ppm, tol) in [("1H", f64::NAN, 1.), ("13C", 3., 0.), ("COSY", 2., 1.)] {
            assert!(search(EXAMPLE.as_bytes(), nucleus, &[ppm], tol, None, 5).is_err());
        }
        for data in [
            EXAMPLE.replace("1.04", "NaN"),
            EXAMPLE.trim_end_matches("$$$$\n").to_string(),
            "<html>Download</html>".to_string(),
            "M  END\n> <nmrshiftdb2 ID>\n103\n\n$$$$\n".to_string(),
        ] {
            assert!(search(data.as_bytes(), "1H", &[1.], 0.1, None, 1).is_err());
        }
    }
}
