//! Bounded computer-assisted structure elucidation (CASE).
//!
//! Screen neutral C/H/N/O constitutions using processed spectra on a common
//! reference. This ranks hypotheses using shift priors and bond distances.
//! It does not infer stereochemistry, enforce chemical stability, or fit
//! line shapes. Use [crate::spin::fit] separately to refine a finalist.
use crate::{Dataset, Result, process, spin, structure};
mod generate;

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Search {
    /// Highest score first. Formula searches retain the best 100.
    pub candidates: Vec<Candidate>,
    pub examined: usize,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Candidate {
    /// Generated SMILES or the supplied source (including MOL or drawing JSON).
    pub smiles: String,
    /// Mean support across informative spectra, 0 to 1. Not a probability.
    pub score: f64,
    /// At least one experiment conflicts with the hypothesis.
    pub poor_match: bool,
    pub evidence: Vec<Evidence>,
    pub warnings: Vec<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Experiment {
    Proton,
    Carbon,
    Cosy,
    Hsqc,
    Hmbc,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Evidence {
    pub experiment: Experiment,
    pub score: f64,
    pub matched: usize,
    /// Unexplained picked centers in ppm (proton first in heteronuclear 2D).
    pub unexplained: Vec<(f64, Option<f64>)>,
    /// Unsupported predictions for 1D and HSQC. Long-range correlations
    /// can be absent even when the proposed bond path is correct.
    pub missing: Vec<(f64, Option<f64>)>,
}

struct Observations {
    edited_carbon: bool,
    split_explains_lines: bool,
    // Indices of a broad envelope and isolated singlet with areas near 2:3.
    overlap_pairs: Vec<(usize, usize)>,
    kind: Experiment,
    peaks: Vec<[f64; 2]>,
    line_weights: Vec<f64>,
    warnings: Vec<String>,
}

const LINE_FRACTION: f64 = 0.04;
const PROTON_WINDOW_HZ: f64 = 18.;
const CLOSE_GAP: f64 = 0.05;

fn observe(s: &Dataset, split: Option<&spin::Fit>) -> Result<Observations> {
    if !s.processed {
        return Err("Process the spectrum before testing structures".into());
    }
    if !(1..=2).contains(&s.axes.len())
        || s.axes.iter().any(|a| {
            a.points == 0
                || !(a.step_ppm().is_finite() && a.step_ppm() > 0. && a.center_ppm.is_finite())
        })
        || s.axes
            .iter()
            .try_fold(1usize, |n, a| n.checked_mul(a.points))
            != Some(s.data.len())
    {
        return Err("Expected a processed 1D or 2D spectrum with calibrated axes".into());
    }
    let name = s.experiment.to_ascii_lowercase();
    let nuclei: Vec<_> = s
        .axes
        .iter()
        .map(|a| a.nucleus.trim_start_matches('^'))
        .collect();
    use Experiment::*;
    let kind = match nuclei.as_slice() {
        ["1H"] => Proton,
        ["13C"] => Carbon,
        ["1H", "1H"] if name.contains("cosy") => Cosy,
        ["1H", "13C"] | ["13C", "1H"] if name.contains("hsqc") => Hsqc,
        ["1H", "13C"] | ["13C", "1H"] if name.contains("hmbc") => Hmbc,
        _ => {
            return Err(format!(
                "Unsupported CASE experiment {:?} {nuclei:?}",
                s.experiment
            ));
        }
    };
    let mut warnings = vec![];
    let mut peaks = vec![];
    let mut line_weights = vec![];
    let mut split_explains_lines = false;
    let mut overlap_pairs = vec![];
    let edited_carbon = kind == Carbon && (process::phase_sensitive(s) || name.contains("dept"));
    if s.axes.len() == 1 {
        if edited_carbon {
            warnings.push(
                "Edited carbon spectrum. Absent resonances do not count as missing sites.".into(),
            );
        }
        let mut lines = if process::phase_sensitive(s) {
            process::signed_peaks(s, LINE_FRACTION)
        } else {
            process::peaks(s, LINE_FRACTION)
        };
        // A reference applied by processing is not evidence for a structure.
        // Keep possible solvent coincidences, which can hide analyte lines.
        if let Some(reference) = s.assumed_tms_ppm {
            lines.retain(|line| (line.ppm - reference).abs() > s.axes[0].step_ppm());
        }
        let truncated = lines.len() > 256;
        if truncated {
            lines.truncate(256);
            warnings.push(format!("{kind:?}: limited to 256 strongest lines"));
        }
        // A resolved triplet or quartet can be wider than the grouping
        // window. Count it once in the independent signal-count check.
        // The fitter still uses every measured point, including minor peaks.
        let mut envelopes = vec![];
        if kind == Proton {
            let picks = process::auto_peaks(s);
            if !truncated
                && !process::phase_sensitive(s)
                && let Some(fit) = split
            {
                // Keep the independent count intact. Only require transition
                // positions for resolved maxima. A small ripple on a blended
                // shoulder can be above the height cutoff without a real valley.
                // Check every residual sample and the fraction modeled at every
                // raw maximum, including the ones suppressed by the picker.
                let limit = LINE_FRACTION * s.data.iter().map(|z| z.re).fold(0., f64::max);
                split_explains_lines = fit.simulated.len() == s.data.len()
                    && fit.residual.len() == s.data.len()
                    && s.data.iter().zip(&fit.simulated).zip(&fit.residual).all(
                        |((y, &model), &residual)| {
                            y.re - model == residual && residual.abs() < limit
                        },
                    )
                    && lines
                        .iter()
                        .all(|p| fit.residual[p.index].abs() < 0.25 * p.height)
                    && picks.iter().any(|p| p.height >= limit)
                    && picks.iter().filter(|p| p.height >= limit).all(|p| {
                        fit.lines.iter().any(|line| {
                            (line.ppm - p.ppm).abs() * s.axes[0].frequency_mhz
                                <= fit.system.linewidth_hz
                        })
                    });
            }
            for group in spin::multiplets_from_peaks(s, &picks) {
                // A complex envelope can extend beyond one count window
                // even when its outer lines are below the screen cutoff.
                // Their positions bound the envelope but never score a hit.
                if group.label == "m" && !process::phase_sensitive(s) {
                    let [lo, hi] = group.interval_ppm;
                    let upper = picks
                        .iter()
                        .filter(|p| (lo..=hi).contains(&p.ppm))
                        .map(|p| p.ppm)
                        .fold(lo, f64::max);
                    let mut sides = [0, 0];
                    for p in lines.iter().filter(|p| (lo..=hi).contains(&p.ppm)) {
                        sides[usize::from(
                            (upper - p.ppm) * s.axes[0].frequency_mhz > PROTON_WINDOW_HZ,
                        )] += 1;
                    }
                    if sides.iter().all(|&n| n >= 2) {
                        envelopes.push(group);
                    }
                    continue;
                }
                if group.label == "s" {
                    envelopes.push(group);
                    continue;
                }
                let intervals = match group.label.as_str() {
                    "t" => 2.,
                    "q" => 3.,
                    _ => continue,
                };
                if let Some(j) = group.j_hz
                    && intervals * j > PROTON_WINDOW_HZ
                {
                    let half_span =
                        0.5 * intervals * j / s.axes[0].frequency_mhz + s.axes[0].step_ppm();
                    for line in &mut lines {
                        if (line.ppm - group.ppm).abs() <= half_span {
                            line.ppm = group.ppm;
                        }
                    }
                }
            }
        }
        lines.sort_by(|a, b| a.ppm.total_cmp(&b.ppm));
        let width = if kind == Proton {
            PROTON_WINDOW_HZ / s.axes[0].frequency_mhz
        } else {
            0.18
        };
        while let Some(line) = lines.pop() {
            let mut mass = line.height.abs();
            let mut weighted = line.ppm * mass;
            while lines.last().is_some_and(|p| line.ppm - p.ppm <= width) {
                let p = lines.pop().unwrap();
                mass += p.height.abs();
                weighted += p.ppm * p.height.abs();
            }
            if mass > 0. {
                peaks.push([weighted / mass, 0.]);
                line_weights.push(mass);
            }
        }
        let mut singlets = vec![];
        let mut broad = vec![];
        for g in envelopes {
            let [lo, hi] = g.interval_ppm;
            let mut inside = peaks
                .iter()
                .enumerate()
                .filter(|(_, [x, _])| (lo..=hi).contains(x));
            if let Some((i, _)) = inside.next()
                && inside.next().is_none()
                && g.area > 0.
            {
                if g.label == "s" {
                    singlets.push((i, g.area));
                } else {
                    broad.push((i, g.area));
                }
            }
        }
        // Each area must give the same nearest integer proton count when
        // the other serves as reference. No weak line becomes a new site.
        for (i, pair) in broad {
            for &(j, me) in &singlets {
                if (3. * pair / me).round() == 2. && (2. * me / pair).round() == 3. {
                    overlap_pairs.push((i, j));
                }
            }
        }
    } else {
        let picked = process::peaks_2d(s, 0.08);
        for p in &picked {
            let (mut x, mut y) = (p.x_ppm, p.y_ppm);
            if nuclei[0] == "13C" || (kind == Cosy && x > y) {
                std::mem::swap(&mut x, &mut y);
            }
            if kind == Cosy && y - x < 0.08 {
                continue;
            }
            let wy = if kind == Cosy { 0.07 } else { 1.2 };
            if peaks
                .iter()
                .all(|[a, b]| (x - a).abs() > 0.07 || (y - b).abs() > wy)
            {
                peaks.push([x, y]);
                if peaks.len() == 128 {
                    warnings.push(format!("{kind:?}: limited to 128 distinct cross-peaks"));
                    break;
                }
            }
        }
        // A full COSY has peaks mirrored around the diagonal. Prefer
        // reciprocal observations over one-sided ridges and QF images.
        if kind == Cosy && !peaks.is_empty() {
            let mut reciprocal = vec![];
            for &[x, y] in &peaks {
                let mut sides = [false; 2];
                for p in &picked {
                    let (a, b) = (p.x_ppm.min(p.y_ppm), p.x_ppm.max(p.y_ppm));
                    if (a - x).abs() <= 0.07 && (b - y).abs() <= 0.07 {
                        sides[(p.x_ppm > p.y_ppm) as usize] = true;
                    }
                }
                if sides == [true, true] {
                    reciprocal.push([x, y]);
                }
            }
            if reciprocal.is_empty() {
                warnings.push(
                    "No reciprocal COSY peaks. One-sided evidence may include artifacts".into(),
                );
            } else if reciprocal.len() < peaks.len() {
                warnings.push(format!(
                    "Excluded {} one-sided COSY features from scoring",
                    peaks.len() - reciprocal.len()
                ));
                peaks = reciprocal;
            }
        }
    }
    if peaks.is_empty() {
        warnings.push(format!(
            "{kind:?}: no informative peaks, omitted from scoring"
        ));
    }
    Ok(Observations {
        edited_carbon,
        split_explains_lines,
        overlap_pairs,
        kind,
        peaks,
        line_weights,
        warnings,
    })
}

#[derive(Clone, Copy)]
struct Site {
    index: usize,
    count: usize,
    ppm: f64,
    sigma: f64,
}

fn evaluate(text: &str, spectra: &[Observations]) -> Result<Candidate> {
    use Experiment::*;
    let m = structure::parse_unlaid(text)?;
    let mut warnings = m.warnings.clone();
    let mut sites = |nucleus: &str| -> Result<Vec<Site>> {
        let pred = m.predict_pooled(nucleus)?;
        warnings.extend(pred.warnings);
        Ok(pred
            .system
            .spins
            .iter()
            .zip(pred.atom_ids)
            .map(|(s, ids)| Site {
                index: m.atoms.iter().position(|a| a.id == ids[0]).unwrap(),
                count: s.count,
                ppm: s.ppm,
                sigma: s.sigma_ppm.max(if nucleus == "1H" { 0.15 } else { 2. }),
            })
            .collect())
    };
    let h = if spectra.iter().any(|s| s.kind != Carbon)
        && m.atoms.iter().any(|a| a.hydrogens > 0 || a.element == "H")
    {
        sites("1H")?
    } else {
        vec![]
    };
    let c = if spectra
        .iter()
        .any(|s| matches!(s.kind, Carbon | Hmbc | Hsqc))
        && m.atoms.iter().any(|a| a.element == "C")
    {
        sites("13C")?
    } else {
        vec![]
    };
    let mut neighbors = vec![vec![]; m.atoms.len()];
    for b in &m.bonds {
        neighbors[b.a].push(b.b);
        neighbors[b.b].push(b.a);
    }
    let mut evidence = vec![];
    let mut poor_match = false;
    let dummy = Site {
        index: 0,
        count: 0,
        ppm: 0.,
        sigma: 1.,
    };
    for spectrum in spectra {
        let kind = spectrum.kind;
        if spectrum.peaks.is_empty() {
            continue;
        }
        let mut expected = vec![];
        match kind {
            Proton | Carbon => {
                for &a in if kind == Proton { &h } else { &c } {
                    expected.push([a, dummy]);
                }
            }
            Cosy | Hsqc | Hmbc => {
                for &a in &h {
                    for &b in if kind == Cosy { &h } else { &c } {
                        let adjacent = neighbors[a.index].contains(&b.index);
                        // The proton-parent bond adds one step to the heavy-atom path.
                        let compatible = match kind {
                            Hsqc => a.index == b.index,
                            Cosy => adjacent && a.ppm < b.ppm,
                            Hmbc => {
                                a.index != b.index
                                    && (adjacent
                                        || neighbors[a.index]
                                            .iter()
                                            .any(|&j| neighbors[j].contains(&b.index)))
                            }
                            _ => unreachable!(),
                        };
                        if compatible {
                            expected.push([a, b]);
                        }
                    }
                }
            }
        }
        expected.sort_by(|[a, b], [x, y]| a.ppm.total_cmp(&x.ppm).then(b.ppm.total_cmp(&y.ppm)));
        expected.dedup_by(|[a, b], [x, y]| {
            (a.ppm - x.ppm).abs() < 0.005 && (b.ppm - y.ppm).abs() < 0.005
        });
        // Greedy one-to-one matching, so one diagnostic peak cannot support
        // arbitrarily many different predictions. Distances are in prior SDs.
        let mut edges = vec![];
        for (i, [x, y]) in spectrum.peaks.iter().enumerate() {
            for (j, [a, b]) in expected.iter().enumerate() {
                let d = ((x - a.ppm) / a.sigma).powi(2) + ((y - b.ppm) / b.sigma).powi(2);
                if d <= 4. {
                    edges.push((d, i, j));
                }
            }
        }
        edges.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
        let mut seen = vec![None; spectrum.peaks.len()];
        let mut used = vec![false; expected.len()];
        let mut support = 0.;
        for (d, i, j) in edges {
            if seen[i].is_none() && !used[j] {
                seen[i] = Some(expected[j][0]);
                used[j] = true;
                support += (-0.5 * d).exp();
            }
        }
        let one_d = matches!(kind, Proton | Carbon);
        let required = (one_d && !spectrum.edited_carbon) || kind == Hsqc;
        let matched = seen.iter().flatten().count();
        let score = if required {
            2. * support / (seen.len() + used.len()) as f64
        } else {
            support / seen.len() as f64
        };
        // Flag local count conflicts even when the global score is high.
        // A surplus center within a single prior SD of a site could also
        // indicate overlap, splitting, or a second component in the sample.
        if one_d && !spectrum.edited_carbon {
            if let Some(([site, _], _)) = expected.iter().zip(&used).find(|(_, ok)| !**ok) {
                // Keep the missing prediction in the evidence and the score.
                // A single unresolved CH–CH pair may instead merit review if
                // an isolated methyl singlet independently supports 2H area.
                let unique_carbon = |s: &Site| {
                    m.atoms[s.index].element == "C"
                        && h.iter().filter(|p| (p.ppm - s.ppm).abs() < 0.005).count() == 1
                };
                let overlap = kind == Proton
                    && matched + 1 == expected.len()
                    && site.count == 1
                    && unique_carbon(site)
                    && !spectrum.peaks.iter().zip(&seen).any(|([x, _], ok)| {
                        ok.is_none() && h.iter().any(|a| (x - a.ppm).abs() <= a.sigma)
                    })
                    && spectrum.overlap_pairs.iter().any(|&(i, j)| {
                        let (Some(other), Some(methyl)) = (seen[i], seen[j]) else {
                            return false;
                        };
                        let x = spectrum.peaks[i][0];
                        other.count == 1
                            && unique_carbon(&other)
                            && methyl.count == 3
                            && unique_carbon(&methyl)
                            && neighbors[site.index].contains(&other.index)
                            && (x - site.ppm).abs() <= site.sigma
                            && (x - other.ppm).abs() <= other.sigma
                            && (spectrum.peaks[j][0] - methyl.ppm).abs() <= methyl.sigma
                    });
                if overlap {
                    warnings.push(format!("Possible ¹H overlap near the {:.3} ppm prediction. A broad envelope integrates to about 2H relative to a methyl singlet. Verify by correlation.",site.ppm));
                } else {
                    poor_match = true;
                    warnings.push(format!("Poor match to {kind:?} signal count. No independent peak for the prediction at {:.3} ppm. Check for overlap",site.ppm));
                }
            } else {
                // For ¹H, an extra weak group may belong to a minor component.
                // Summed line heights approximate relative strength for similar
                // widths only. Keep every peak in the score and evidence.
                let weak_limit = if kind == Proton {
                    0.5 * spectrum
                        .line_weights
                        .iter()
                        .zip(&seen)
                        .filter_map(|(&weight, &matched)| matched.map(|_| weight))
                        .reduce(f64::min)
                        .unwrap_or(0.)
                } else {
                    0.
                };
                for (([x, _], &matched), &weight) in
                    spectrum.peaks.iter().zip(&seen).zip(&spectrum.line_weights)
                {
                    if matched.is_none()
                        && expected
                            .iter()
                            .any(|[site, _]| (x - site.ppm).abs() <= site.sigma)
                    {
                        if weight < weak_limit {
                            warnings.push(format!(
                                "Weak extra signal at {x:.3} ppm. Check for a minor component"
                            ));
                        } else if spectrum.split_explains_lines {
                            warnings.push("Extra ¹H centers in the independent count are consistent with split multiplets in the whole-trace fit. Review overlap and assignments.".into());
                        } else {
                            poor_match = true;
                            warnings.push(format!("Poor match to {kind:?} signal count. Extra peak near {x:.3} ppm in a predicted region. Check for splitting or impurities"));
                        }
                    }
                }
            }
        }
        let unexplained = spectrum
            .peaks
            .iter()
            .zip(seen)
            .filter_map(|(&[x, y], ok)| ok.is_none().then_some((x, (!one_d).then_some(y))))
            .collect();
        let missing = expected
            .iter()
            .zip(used)
            .filter_map(|([x, y], ok)| {
                (required && !ok).then_some((x.ppm, (!one_d).then_some(y.ppm)))
            })
            .collect();
        evidence.push(Evidence {
            experiment: kind,
            score,
            matched,
            unexplained,
            missing,
        });
        if score < 0.5 {
            poor_match = true;
            warnings.push(format!("Poor match to {kind:?} evidence"));
        }
    }
    let score = evidence.iter().map(|e| e.score).sum::<f64>() / evidence.len().max(1) as f64;
    warnings.sort();
    warnings.dedup();
    Ok(Candidate {
        smiles: text.into(),
        score,
        poor_match,
        evidence,
        warnings,
    })
}

fn screen<'a>(
    structures: impl IntoIterator<Item = &'a str>,
    spectra: &[&Dataset],
    limit: usize,
    split: Option<&spin::Fit>,
) -> Result<Search> {
    let obs = spectra
        .iter()
        .map(|s| observe(s, split))
        .collect::<Result<Vec<_>>>()?;
    let mut warnings: Vec<_> = obs.iter().flat_map(|o| o.warnings.clone()).collect();
    if obs.iter().all(|o| o.peaks.is_empty()) {
        warnings.push("No informative spectra. Candidates are unranked".into());
    }
    let mut candidates = vec![];
    // One pair of leaders for each leave-one-spectrum-out comparison.
    // Keep them across the entire search, including structures outside
    // the display limit. Candidate order and the full scores never change.
    let n = obs.iter().filter(|o| !o.peaks.is_empty()).count();
    let mut alternatives = vec![[(f64::NEG_INFINITY, ""); 2]; n];
    let mut examined = 0;
    for structure in structures {
        let candidate = evaluate(structure, &obs)?;
        examined += 1;
        if n > 1 {
            for (leaders, e) in alternatives.iter_mut().zip(&candidate.evidence) {
                let reduced = candidate.score * n as f64 - e.score;
                if reduced > leaders[0].0 {
                    leaders[1] = leaders[0];
                    leaders[0] = (reduced, structure);
                } else if reduced > leaders[1].0 {
                    leaders[1] = (reduced, structure);
                }
            }
        }
        let pos = candidates.partition_point(|c: &Candidate| c.score >= candidate.score);
        if pos < limit {
            candidates.insert(pos, candidate);
            candidates.truncate(limit);
        }
    }
    let first = candidates.first().ok_or("Supply at least one structure")?;
    if !first.evidence.is_empty() {
        if first.poor_match {
            warnings.push("Poor match even for the leading candidate".into());
        }
        if candidates
            .get(1)
            .is_some_and(|second| first.score - second.score < CLOSE_GAP)
        {
            warnings.push("Ambiguous ranking. Leading structures have similar support".into());
        } else if first.poor_match && n > 1 {
            // Flag a fragile lead even when the full gap clears the cutoff.
            for (e, leaders) in first.evidence.iter().zip(alternatives) {
                let runner = if leaders[0].1 == first.smiles {
                    leaders[1].0
                } else {
                    leaders[0].0
                };
                let gap = (first.score * n as f64 - e.score - runner) / (n - 1) as f64;
                if gap < CLOSE_GAP {
                    let name = match e.experiment {
                        Experiment::Proton => "¹H",
                        Experiment::Carbon => "¹³C",
                        Experiment::Hsqc => "HSQC",
                        Experiment::Cosy => "COSY",
                        Experiment::Hmbc => "HMBC",
                    };
                    let effect = if gap < 0. {
                        format!("another structure leads by {:.3}", -gap)
                    } else {
                        format!("the lead falls to {gap:.3} (below {CLOSE_GAP})")
                    };
                    warnings.push(format!(
                        "Ambiguous without {name}. When this spectrum is omitted, {effect}."
                    ));
                }
            }
        }
    }
    if examined > limit {
        warnings.push(format!("Showing the best {limit} of {examined} candidates"));
    }
    Ok(Search {
        candidates,
        examined,
        warnings,
    })
}

/// Check one supplied SMILES, MOL or drawing against processed spectra.
pub fn check(text: &str, spectra: &[&Dataset]) -> Result<Candidate> {
    check_one(text, spectra, None)
}

/// Revisit surplus ¹H centers after a whole-spectrum [spin::assign_protons]
/// result. Pass the prediction and fit from the same assignment. Keeps the
/// independent score, unexplained centers, missing sites and other spectra
/// unchanged. A supported parent split can explain extra signal-count bins.
/// It cannot establish the identity of a structure or its stereochemistry.
pub fn check_after_fit(
    text: &str,
    spectra: &[&Dataset],
    prediction: &structure::Prediction,
    fit: &spin::Fit,
) -> Result<Candidate> {
    // Local fragments and edited topologies cannot explain a global count.
    // A split must preserve the number of nuclei on every original parent.
    let sites = &fit.system.spins;
    if fit.poor_match
        || fit.clustered
        || fit.local_review.is_some()
        || fit.relative_error > LINE_FRACTION
        || !fit.unexplained_ppm.is_empty()
        || fit.support.len() != sites.len()
        || fit.support.iter().any(|&s| s < 0.7)
        || prediction.atom_ids.len() != sites.len()
        || prediction.system.spins.len() != sites.len()
        || !fit
            .system
            .couplings
            .iter()
            .map(|j| (j.a, j.b))
            .eq(prediction.system.couplings.iter().map(|j| (j.a, j.b)))
    {
        return check(text, spectra);
    }
    let mut counts = std::collections::BTreeMap::new();
    for (i, (prior, site)) in prediction.system.spins.iter().zip(sites).enumerate() {
        if prediction.atom_ids[i].is_empty()
            || (site.count, site.copies) != (prior.count, prior.copies)
            || (site.ppm - prior.ppm).abs() > 2. * prior.sigma_ppm.max(0.15)
        {
            return check(text, spectra);
        }
        // Every symmetry copy has its own parent.
        for ids in prediction.copies(i) {
            *counts.entry(ids[0]).or_insert(0) += site.count;
        }
    }
    if counts.len() == sites.iter().map(|s| s.copies).sum::<usize>() {
        return check(text, spectra);
    }
    let mol = structure::parse_unlaid(text)?;
    if mol.revision != prediction.revision {
        return check(text, spectra);
    }
    let pooled = mol.predict_pooled("1H")?;
    let complete = counts.len() == pooled.atom_ids.len()
        && pooled
            .atom_ids
            .iter()
            .zip(&pooled.system.spins)
            .all(|(ids, site)| counts.get(&ids[0]) == Some(&site.count));
    check_one(text, spectra, complete.then_some(fit))
}

fn check_one(text: &str, spectra: &[&Dataset], split: Option<&spin::Fit>) -> Result<Candidate> {
    let mut result = screen([text], spectra, 1, split)?;
    let mut candidate = result.candidates.pop().unwrap();
    candidate.warnings.extend(result.warnings);
    Ok(candidate)
}

/// Compare supplied hypotheses on exactly the same picked observations.
pub fn rank(structures: &[&str], spectra: &[&Dataset]) -> Result<Search> {
    screen(structures.iter().copied(), spectra, structures.len(), None)
}

/// Generate valence-valid candidates. Empty spectra request enumeration only.
pub fn search(formula: &str, spectra: &[&Dataset]) -> Result<Search> {
    let (graphs, truncated) = generate::generate(formula)?;
    let mut result = screen(graphs.iter().map(String::as_str), spectra, 100, None)?;
    result.warnings.push("Neutral C/H/N/O only, up to 9 heavy atoms and one ring. No stability or stereochemical screening".into());
    if truncated {
        result
            .warnings
            .push("Search truncated at 20,000 graphs. Other candidates may exist".into());
    }
    Ok(result)
}

#[cfg(test)]
mod tests;
