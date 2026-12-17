//! Local proton models from isolated singlets, reciprocal patterns and AB quartets.
//! A 1D trace alone cannot establish connectivity or absolute proton counts.
use super::{
    Coupling, LOCAL_WINDOW_HZ, Spin, System, check_satellites, fit_near_with_cancel,
    limited_resolution, multiplets_from_peaks,
};
use crate::{Dataset, Result, process, reference};

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct ProvisionalFit {
    pub groups: Vec<ProvisionalGroup>,
    /// Centers of detected multiplets left outside the model.
    pub unassigned_ppm: Vec<f64>,
    pub simulated: Vec<f64>,
    pub residual: Vec<f64>,
    /// Relative L2 error on every measured sample, including any reference.
    pub relative_error: f64,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct ProvisionalGroup {
    /// Relative site counts, a unit count for singlets and positive |J|.
    pub system: System,
    /// Independently fitted area per unit count in intensity × Hz.
    pub scale: f64,
    pub gaussian_fraction: f64,
    /// Relative L2 error in the fixed local fit windows.
    pub relative_error: f64,
}

// One unresolved spin or several equivalent spins give no absolute scale.
fn site(ppm: f64, count: usize) -> Spin {
    Spin {
        ppm,
        count,
        sigma_ppm: 0.004,
        pinned: false,
        copies: 1,
    }
}

// All candidates are stars with one or two edges. J signs are conventional.
fn link(b: usize, hz: f64) -> Coupling {
    Coupling {
        a: 0,
        b,
        hz,
        sigma_hz: 0.6,
    }
}

struct Trial {
    observed: Vec<usize>,
    model: System,
}

// Pascal intensities at evenly spaced offsets in Hz. Used for both a
// single group of equivalent neighbours and two distinct groups.
pub(super) fn pascal(n: usize, j: f64) -> Vec<(f64, f64)> {
    let mut weight = 1.;
    (0..=n)
        .map(|k| {
            let line = ((k as f64 - 0.5 * n as f64) * j, weight);
            weight *= (n - k) as f64 / (k + 1) as f64;
            line
        })
        .collect()
}

pub(super) fn matches(lines: &[(f64, f64)], mut expected: Vec<(f64, f64)>, bin: f64) -> bool {
    if lines.len() != expected.len() {
        return false;
    }
    expected.sort_by(|a, b| a.0.total_cmp(&b.0));
    let max = |v: &[(f64, f64)]| v.iter().map(|p| p.1).fold(0., f64::max);
    let gain = max(lines) / max(&expected);
    lines
        .iter()
        .zip(expected)
        .all(|(&(x, y), (offset, height))| {
            (x - offset).abs() <= bin.max(0.3) && (y / (height * gain) - 1.).abs() <= 0.28
        })
}

fn comparable(a: f64, b: f64) -> bool {
    a.min(b) >= 0.85 * a.max(b)
}

/// Propose isolated singlets, two-site systems and three-site stars without
/// a drawing. Unresolved, overlapping and multiply matched groups remain
/// unassigned. Cancellation discards all partial results.
pub fn infer_protons(data: &Dataset, cancelled: impl Fn() -> bool) -> Result<ProvisionalFit> {
    const MAX_TRIALS: usize = 8;
    if cancelled() {
        return Err("Fit cancelled".into());
    }
    let [axis] = data.axes.as_slice() else {
        return Err("Expected a processed 1D proton spectrum".into());
    };
    let mhz = axis.frequency_mhz;
    if !data.processed
        || crate::canonical_nucleus(&axis.nucleus) != "1H"
        || axis.points != data.data.len()
        || !axis.center_ppm.is_finite()
        || !(axis.width_hz.is_finite() && axis.width_hz > 0. && mhz.is_finite() && mhz > 0.)
        || data.data.iter().any(|z| !z.re.is_finite())
    {
        return Err("Expected a finite, calibrated 1D proton spectrum".into());
    }
    if process::phase_sensitive(data) {
        return Err("Provisional proton models require positive absorption spectra".into());
    }
    let quality = process::quality(data).ok_or("Too few samples for proton inference")?;
    let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
    let measured: Vec<_> = data.data.iter().map(|z| z.re).collect();
    let bin = axis.width_hz / axis.points as f64;
    let peaks = process::auto_peaks(data);
    let patterns = multiplets_from_peaks(data, &peaks);
    let mut warnings = vec![];
    let mut assigned = vec![false; patterns.len()];

    // A localized artifact (for example, imperfect water suppression)
    // need not spoil distant peaks. Also screen every local window below.
    let power = measured.iter().map(|v| v * v).sum::<f64>();
    let negative = quality.negative_percent > 2_f64.max(600. / quality.snr);
    let clean = quality.snr >= 20.
        && quality.baseline_percent <= 1_f64.max(300. / quality.snr)
        && (!negative
            || measured
                .iter()
                .filter(|&&v| v < 0.)
                .map(|v| v * v)
                .sum::<f64>()
                < 0.01 * power);
    if !clean {
        warnings.push("Check signal strength, phase and baseline before modeling.".into());
    } else if negative {
        warnings.push(
            "Negative excursions detected. Check phase and suppression outside the fitted regions."
                .into(),
        );
    }
    // Do not truncate the partner search. A third matching pattern makes
    // a pair ambiguous even if it lies outside the refinement budget.
    let crowded = patterns.len() > 128;
    if crowded {
        warnings.push("Too many detected multiplets for a unique pairing search.".into());
    }
    let mut satellite = vec![false; patterns.len()];
    if clean && !crowded {
        for pair in check_satellites(data, &patterns) {
            satellite[pair.high] = true;
            satellite[pair.low] = true;
        }
    }
    let margin = |center: f64| (ppm[0] - center).min(center - ppm[axis.points - 1]) * mhz;
    let mut outside = vec![Vec::new(); patterns.len()];
    let mut simple = vec![];
    let mut centers = vec![];
    let mut trials = vec![];
    let mut contrast = vec![0.; patterns.len()];
    let mut gaps = vec![f64::INFINITY; patterns.len()];
    for (i, g) in patterns.iter().enumerate() {
        let [lo, hi] = g.interval_ppm;
        if data
            .assumed_tms_ppm
            .is_some_and(|ppm| (lo..=hi).contains(&ppm))
        {
            assigned[i] = g.label == "s";
            warnings.push("The provisional reference remains in the residual.".into());
            continue;
        }
        if !clean || crowded || satellite[i] || g.area <= 0. {
            continue;
        }
        // A single visible isotope satellite may copy its parent's
        // splitting and accidentally pair with another satellite. Abstain
        // on tiny replicas near the expected one-bond half-splitting.
        if g.label != "m"
            && patterns.iter().any(|parent| {
                g.label == parent.label
                    && g.area < 0.02 * parent.area
                    && (45.0..=130.0).contains(&((g.ppm - parent.ppm).abs() * mhz))
                    && (g.j_hz.unwrap_or(0.) - parent.j_hz.unwrap_or(0.)).abs() <= 0.5
            })
        {
            continue;
        }
        let mut lines: Vec<_> = peaks
            .iter()
            .filter(|p| (lo..=hi).contains(&p.ppm))
            .map(|p| (p.ppm, p.height))
            .collect();
        // Small extra picks may lie inside the measured integration
        // interval. Keep even the 5% wings of a septet. All samples still
        // contribute to the integral, the fit and both residual checks.
        let floor = 0.04 * lines.iter().map(|p| p.1).fold(0., f64::max);
        lines.retain(|p| p.1 >= floor);
        if lines.is_empty() || lines.len() > 8 || lines.iter().any(|p| p.1 < 12. * quality.noise_sd)
        {
            continue;
        }
        let neighbors = |center: f64, radius: f64| {
            peaks.iter().filter(move |p| {
                p.height >= floor
                    && (p.ppm - center).abs() * mhz <= radius
                    && !(lo..=hi).contains(&p.ppm)
            })
        };
        lines.sort_by(|a, b| a.0.total_cmp(&b.0));
        if let [low, high] = &lines[..] {
            contrast[i] = (low.1 - high.1) / (low.1 + high.1);
        }
        gaps[i] = lines
            .windows(2)
            .map(|w| (w[1].0 - w[0].0) * mhz)
            .fold(f64::INFINITY, f64::min);
        if g.label == "m"
            && let Some((high, low, j)) = super::ab::quartet(&lines, mhz, bin)
        {
            let separation = (high - low) * mhz;
            let span = separation.hypot(j) + j;
            let inner = span - 2. * j;
            let center = (high + low) / 2.;
            let radius = LOCAL_WINDOW_HZ + separation / 2.;
            // A regular 1:3:3:1 quartet is exactly degenerate with an AB
            // pattern when the inner gap equals J. Demand clear roofing.
            if (inner - j).abs() >= 0.2 * j
                && inner / span <= 0.7
                && lines[0].1.max(lines[3].1) < 0.7 * lines[1].1.min(lines[2].1)
                && span <= 2. * radius
                && margin(center) >= radius
                && neighbors(center, radius).next().is_none()
            {
                trials.push(Trial {
                    observed: vec![i],
                    model: System {
                        spins: vec![site(high, 1), site(low, 1)],
                        couplings: vec![link(1, j)],
                        linewidth_hz: 1.,
                    },
                });
            }
        }
        let n = lines.len() - 1;
        let center = (lines[0].0 + lines[n].0) * 0.5;
        let span = (lines[n].0 - lines[0].0) * mhz;
        if span > 2. * LOCAL_WINDOW_HZ || margin(center) < LOCAL_WINDOW_HZ {
            continue;
        }
        outside[i] = neighbors(center, LOCAL_WINDOW_HZ).map(|p| p.ppm).collect();
        for (ppm, _) in &mut lines {
            *ppm = (*ppm - center) * mhz;
        }
        match (n, g.label.as_str()) {
            (0, "s") if outside[i].is_empty() => trials.push(Trial {
                observed: vec![i],
                model: System {
                    spins: vec![site(center, 1)],
                    couplings: vec![],
                    linewidth_hz: 1.,
                },
            }),
            (1, "d") | (2, "t") | (3, "q") => {
                if let Some(j) = g.j_hz {
                    simple.push((i, n, center, j));
                }
            }
            // The report suppresses weak outer peaks for labeling. A
            // septet needs all seven picks, including its 5% outer lines.
            (4..=6, _) if matches(&lines, pascal(n, span / n as f64), bin) => {
                simple.push((i, n, center, span / n as f64));
            }
            (3 | 5 | 7, "m") => centers.push((i, center, lines)),
            _ => {}
        }
    }
    // Compare every partner before imposing the trial budget. A third
    // matching pattern makes the first match ambiguous.
    let tolerance_j = (0.25 * bin).clamp(0.05, 0.1);
    let mut uses = vec![0; patterns.len()];
    for (k, &(i, n, x, jx)) in simple.iter().enumerate() {
        if cancelled() {
            return Err("Fit cancelled".into());
        }
        for &(j, m, y, jy) in &simple[k + 1..] {
            let distance = (2. * LOCAL_WINDOW_HZ).max(10. * jx.max(jy));
            if (x - y).abs() * mhz <= distance {
                continue;
            }
            let (a, b) = (patterns[i].area, patterns[j].area);
            if (jx - jy).abs() <= bin.clamp(0.2, 0.4) {
                // The number of equivalent spins is read from the other
                // partner. The two independently measured areas must agree.
                if outside[i].is_empty()
                    && outside[j].is_empty()
                    && n + m <= 7
                    && comparable(a * n as f64, b * m as f64)
                {
                    // Keep every near-match in the ambiguity check. For a pair
                    // of doublets we can check J on each fitted profile below.
                    if (n != 1 || m != 1) && (jx - jy).abs() > tolerance_j {
                        uses[i] += 1;
                        uses[j] += 1;
                        continue;
                    }
                    trials.push(Trial {
                        observed: vec![i, j],
                        model: System {
                            spins: vec![site(x, m), site(y, n)],
                            couplings: vec![link(1, (jx + jy) * 0.5)],
                            linewidth_hz: 1.,
                        },
                    });
                }
                continue;
            }
            if n != 1 || m != 1 {
                continue;
            }
            // Two distinct doublets can each see one central spin. Their
            // areas relative to that spin predict its complete dd, dt or
            // dq pattern. Reject coincident lines and extra transitions.
            for &(c, z, ref lines) in &centers {
                // At eight times J, first-order roofing remains within
                // the height tolerance. Still refine the full Hamiltonian.
                if (z - x).abs() * mhz <= 8. * jx || (z - y).abs() * mhz <= 8. * jy {
                    continue;
                }
                let area = patterns[c].area;
                let [u, v] = [a, b].map(|h| (h / area).round() as usize);
                if !(1..=3).contains(&u)
                    || !(1..=3).contains(&v)
                    || (u + 1) * (v + 1) != lines.len()
                    || !comparable(a, area * u as f64)
                    || !comparable(b, area * v as f64)
                {
                    continue;
                }
                let right = pascal(v, jy);
                let expected = pascal(u, jx)
                    .into_iter()
                    .flat_map(|(p, h)| right.iter().map(move |&(q, w)| (p + q, h * w)))
                    .collect();
                // A weakly coupled partner can fall inside a fit window.
                // Every neighboring pick must belong to the same proposal.
                let parts = [c, i, j];
                let mut nearby = parts.iter().flat_map(|&a| &outside[a]);
                if matches(lines, expected, bin)
                    && nearby.all(|p| {
                        parts.iter().any(|&b| {
                            let [lo, hi] = patterns[b].interval_ppm;
                            (lo..=hi).contains(p)
                        })
                    })
                {
                    trials.push(Trial {
                        observed: vec![c, i, j],
                        model: System {
                            spins: vec![site(z, 1), site(x, u), site(y, v)],
                            couplings: vec![link(1, jx), link(2, jy)],
                            linewidth_hz: 1.,
                        },
                    });
                }
            }
        }
    }
    for trial in &trials {
        for &i in &trial.observed {
            uses[i] += 1;
        }
    }
    if uses.iter().any(|&n| n > 1) {
        warnings.push(
            "Several partners share a splitting and area ratio. Those links were left open.".into(),
        );
    }
    trials.retain(|trial| trial.observed.iter().all(|&i| uses[i] == 1));
    let area = |t: &Trial| t.observed.iter().map(|&i| patterns[i].area).sum::<f64>();
    trials.sort_by(|a, b| {
        b.model
            .spins
            .len()
            .cmp(&a.model.spins.len())
            .then_with(|| area(b).total_cmp(&area(a)))
    });
    let doublets = |t: &Trial| t.observed.len() == 2 && t.model.spins.iter().all(|s| s.count == 1);
    let recheck =
        |t: &Trial| doublets(t) && (gaps[t.observed[0]] - gaps[t.observed[1]]).abs() > tolerance_j;
    // Use remaining trial capacity. A marginal pair must not displace
    // an isolated candidate that already passed the peak-position test.
    trials.sort_by_key(&recheck);
    if trials.len() > MAX_TRIALS {
        warnings.push(format!(
            "Refinement limited to {MAX_TRIALS} isolated groups."
        ));
    }

    let mut groups = vec![];
    let mut simulated = vec![0.; axis.points];
    for trial in trials.into_iter().take(MAX_TRIALS) {
        let paired = doublets(&trial);
        let marginal = recheck(&trial);
        let Trial { observed, model } = trial;
        let fit = fit_near_with_cancel(&model, &ppm, &measured, mhz, &cancelled)?;
        let width = fit.system.linewidth_hz;
        // Equal-intensity doublets can be resolved a linewidth apart.
        // Require more separation for unequal heights or a lone AB group.
        let separation = if observed.len() > 1 && model.spins.iter().all(|s| s.count == 1) {
            width
        } else {
            1.75 * width
        };
        // An isolated line has no proposed splitting to resolve. Demand
        // at least four linewidths of data on each side plus quiet edges.
        let broad = limited_resolution(width, bin);
        let confirm = marginal || (paired && broad);
        if fit.poor_match
            || (broad && ((!paired && model.spins.len() > 1) || width > LOCAL_WINDOW_HZ / 4.))
            || width < 2. * bin
            || fit.support.iter().any(|&support| support < 0.85)
            || observed.iter().any(|&i| gaps[i] < separation)
        {
            continue;
        }
        // Split shared windows at the midpoint of resolved groups so a
        // strong site cannot hide a poor fit of a weak partner. A single
        // AB pattern still gets one joint region.
        let mut windows = super::local_windows(&model, &ppm, mhz)?;
        if windows.len() < observed.len() {
            let mut centers: Vec<_> = model.spins.iter().map(|s| s.ppm).collect();
            centers.sort_by(f64::total_cmp);
            for pair in centers.windows(2) {
                let cut = ppm.partition_point(|&x| x > (pair[0] + pair[1]) / 2.);
                if let Some(w) = windows.iter_mut().find(|w| w.start < cut && cut < w.end) {
                    let end = w.end;
                    w.end = cut;
                    windows.push(cut..end);
                }
            }
        }
        let mut error = 0.;
        let mut power = 0.;
        let mut good = true;
        // Overlapping lines can bias individual peak positions. Require
        // the two complete profiles to support the same splitting.
        let tolerance: f64 = if confirm && broad {
            0.08
        } else if !confirm && observed.len() > 1 {
            0.15
        } else {
            0.12
        };
        if confirm {
            // A coupled pair has stronger inner lines on both sides.
            // Their normalized intensity contrast should be J / hypot(Δν, J).
            let separation = (fit.system.spins[0].ppm - fit.system.spins[1].ppm) * mhz;
            let j = fit.system.couplings[0].hz.abs();
            let expected = j / separation.hypot(j);
            let a = contrast[observed[0]] * separation.signum();
            let b = -contrast[observed[1]] * separation.signum();
            if a <= 0. || b <= 0. || !(expected..=3. * expected).contains(&(a + b)) {
                continue;
            }
            let delta = 0.05_f64.min(0.1 * width);
            let perturb = |dj| {
                let mut trial = fit.system.clone();
                trial.couplings[0].hz += dj;
                super::simulate_voigt(&trial, &ppm, mhz, fit.gaussian_fraction)
            };
            let left = perturb(-delta)?;
            let right = perturb(delta)?;
            let mut previous: Option<f64> = None;
            for w in &windows {
                // Eliminate amplitude separately on each fixed window.
                let cost = |y: &[f64]| {
                    let line = &y[w.clone()];
                    let dot = line
                        .iter()
                        .zip(&measured[w.clone()])
                        .map(|(x, y)| x * y)
                        .sum::<f64>();
                    -dot * dot / line.iter().map(|x| x * x).sum::<f64>()
                };
                let [a, b, c] = [cost(&left), cost(&fit.simulated), cost(&right)];
                let curvature = a + c - 2. * b;
                let shift = 0.5 * delta * (a - c) / curvature;
                good &= curvature > 0.
                    && shift.abs() <= 0.1
                    && previous.is_none_or(|x| (x - shift).abs() <= tolerance_j);
                previous = Some(shift);
            }
        }
        for window in windows {
            let e = fit.residual[window.clone()]
                .iter()
                .map(|v| v * v)
                .sum::<f64>();
            let local = &measured[window];
            let max = local.iter().copied().fold(0., f64::max);
            let p = local.iter().map(|v| v * v).sum::<f64>();
            good &= p > 0.
                && e <= tolerance.powi(2) * p
                && (!confirm || max >= 30. * quality.noise_sd)
                && (!(broad || confirm)
                    || local[0].abs().max(local[local.len() - 1].abs()) <= 0.05 * max)
                && local
                    .iter()
                    .all(|&v| v >= -(0.02 * max).max(6. * quality.noise_sd));
            error += e;
            power += p;
        }
        if !good {
            continue;
        }
        for (total, signal) in simulated.iter_mut().zip(fit.simulated) {
            *total += signal;
        }
        groups.push(ProvisionalGroup {
            system: fit.system,
            scale: fit.scale,
            gaussian_fraction: fit.gaussian_fraction,
            relative_error: (error / power).sqrt(),
        });
        for i in observed {
            assigned[i] = true;
        }
    }
    if cancelled() {
        return Err("Fit cancelled".into());
    }
    if groups.is_empty() {
        warnings.push("No isolated pattern passed the local fits.".into());
    } else {
        warnings.push("Local models may include solvent or impurities. Singlets use a count of one. Matching splittings can occur by chance. Connectivity, absolute counts and J signs are unknown.".into());
        let water = reference::solvent_key(&data.solvent) == "d2o";
        let targets = reference::solvent_targets(&data.solvent, "1H");
        for group in &groups {
            let [spin] = group.system.spins.as_slice() else {
                continue;
            };
            let shift = spin.ppm;
            if limited_resolution(group.system.linewidth_hz, bin) {
                warnings.push(format!(
                    "Broad signal at {shift:.3} ppm modeled as one line. Check for water or unresolved splitting."
                ));
            }
            if shift.abs() <= if water { 0.25 } else { 0.1 } {
                warnings.push(format!(
                    "The singlet at {shift:.3} ppm may be a reference standard."
                ));
            } else if targets
                .iter()
                .any(|&target| (target - shift).abs() <= if water { 0.2 } else { 0.05 })
            {
                warnings.push(format!(
                    "The singlet at {shift:.3} ppm may be residual solvent."
                ));
            }
        }
    }
    let unassigned_ppm = patterns
        .iter()
        .zip(assigned)
        .filter_map(|(g, used)| (!used).then_some(g.ppm))
        .collect();
    let residual: Vec<_> = measured
        .iter()
        .zip(&simulated)
        .map(|(y, s)| y - s)
        .collect();
    let relative_error = if power > 0. {
        (residual.iter().map(|v| v * v).sum::<f64>() / power).sqrt()
    } else {
        0.
    };
    Ok(ProvisionalFit {
        groups,
        unassigned_ppm,
        simulated,
        residual,
        relative_error,
        warnings,
    })
}
