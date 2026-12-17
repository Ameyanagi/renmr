//! Test inequivalence in a CH₃–CH–CH₂ system against its pooled fit.
//! Singlets may overlap either window. They stay in both whole-trace fits.
use super::{
    Fit, Grid, Hamiltonian, Patch, Prediction, ProtonAssignment, Random, Result, System, evolve,
    regions,
};
use crate::spin::{
    FitModel, Line, MethyleneAlternative, MethyleneReview, RelativeSigns, fit_trace,
    limited_resolution, validate,
};

struct Candidate {
    prediction: Prediction,
    fit: Fit,
    // Lower- and higher-shift protons, their respective vicinal J, then geminal J.
    signature_hz: [f64; 5],
    local_residual: bool,
}

pub(super) fn try_split(
    prior: &Prediction,
    pooled: &mut Fit,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<Option<ProtonAssignment>> {
    // A superimposed transition inflates the observed singlet height. Try the
    // nominal proton count as an independent subtraction. Both candidates
    // must pass the same checks against the original, unsubtracted data.
    let first = candidate(prior, pooled, ppm, measured, mhz, true, cancelled)?;
    let has_singlet = pooled.system.spins.len() > 3;
    let second = if has_singlet {
        candidate(prior, pooled, ppm, measured, mhz, false, cancelled)?
    } else {
        None
    };
    let (mut best, sensitive) = match (first, second) {
        (None, None) => return Ok(None),
        (Some(one), None) | (None, Some(one)) => (one, has_singlet),
        (Some(one), Some(two)) => {
            let sensitive = one
                .signature_hz
                .into_iter()
                .zip(two.signature_hz)
                .any(|(x, y)| (x - y).abs() > 0.5 * pooled.system.linewidth_hz);
            let best = if one.fit.relative_error <= two.fit.relative_error {
                one
            } else {
                two
            };
            (best, sensitive)
        }
    };
    // If a different singlet estimate changes the result and appreciable
    // unexplained intensity remains, extra lines can mimic a split site.
    if sensitive && best.local_residual {
        pooled.methylene = Some(MethyleneReview::Unresolved);
        pooled.warnings.push(format!(
            "Retained the pooled CH₂. The trial split ({:.1}% residual) depends on singlet intensity and leaves unexplained local peaks. Check for another component.",
            best.fit.relative_error * 100.
        ));
        return Ok(None);
    }
    let (relative_signs, diagnostic_dispersion_deg, alternative) =
        if sensitive || best.local_residual {
            (RelativeSigns::Skipped, None, None)
        } else {
            check_signs(&best.fit, ppm, measured, mhz, cancelled)?
        };
    best.fit.methylene_alternative = alternative;
    best.fit.methylene = Some(MethyleneReview::Split {
        pooled_error: pooled.relative_error,
        sensitive_to_singlet: sensitive,
        local_residual: best.local_residual,
        relative_signs,
        diagnostic_dispersion_deg,
    });
    if let Some(degrees) = diagnostic_dispersion_deg {
        best.fit.warnings.push(format!("Relative J sign review used a common dispersion estimate ({degrees:+.2}°) in the diagnostic only. The fit is unchanged. Check phase before reporting J."));
    }
    match relative_signs {
        RelativeSigns::Sensitive => best.fit.warnings.push("A different relative J sign pattern reduces the combined CH₂ and CH residual. Review J magnitudes. Absolute signs remain ambiguous.".into()),
        RelativeSigns::PoorProfiles => best.fit.warnings.push("All eight relative J sign trials leave excess residual. Check phase, overlap and line shape before using these couplings.".into()),
        _ => {}
    }
    if sensitive {
        best.fit.warnings.push("CH₂ evidence depends on the singlet subtraction. Check individual shifts and J values against independent data.".into());
    }
    Ok(Some(ProtonAssignment::Whole {
        prediction: best.prediction,
        fit: best.fit,
    }))
}

fn candidate(
    prior: &Prediction,
    pooled: &mut Fit,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    use_height: bool,
    cancelled: &impl Fn() -> bool,
) -> Result<Option<Candidate>> {
    let sys = &pooled.system;
    let width = sys.linewidth_hz;
    let bin = (ppm[1] - ppm[0]).abs() * mhz;
    if pooled.relative_error < 0.02
        || pooled.scale <= 0.
        || limited_resolution(width, bin)
        || sys.couplings.len() != 2
    {
        return Ok(None);
    }
    // Only a single saturated chain with a methyl doublet and a central
    // methine. Additional isolated sites do not enter the coupled block.
    let mut chain = [usize::MAX; 3];
    let mut isolated = vec![];
    for (i, site) in sys.spins.iter().enumerate() {
        let degree = sys
            .couplings
            .iter()
            .filter(|j| j.a == i || j.b == i)
            .count();
        match (site.count, degree) {
            (_, 0) => isolated.push(Line {
                ppm: site.ppm,
                intensity: site.nuclei() as f64,
                spin: i,
            }),
            (1, 2) | (2, 1) | (3, 1) if site.copies == 1 => chain[site.count - 1] = i,
            _ => return Ok(None),
        }
    }
    let [x, a, methyl] = chain;
    if chain.contains(&usize::MAX)
        || pooled.support[methyl] < 0.75
        || prior.system.couplings.iter().any(|j| j.hz >= 12.)
    {
        return Ok(None);
    }
    let x0 = sys.spins[x].ppm;
    let a0 = sys.spins[a].ppm;
    let me = sys.spins[methyl].ppm;
    if (x0 - a0).abs() * mhz < 70. || (me - a0).abs() * mhz < 40. {
        return Ok(None);
    }
    let grid = Grid::new(ppm, mhz)?;
    // In the pooled fit a nearby misplaced methylene doublet can pull
    // the singlet off center. For discovery, estimate each singlet's
    // center and height from the quadratic reciprocal of its Lorentzian.
    let flank = (0.5 * width / bin).round().max(1.) as usize;
    let mut background = isolated.clone();
    for line in &mut background {
        let apex = grid.index(line.ppm).round() as usize;
        if apex < flank || apex >= measured.len().saturating_sub(flank) {
            continue;
        }
        let [l, y, r] = [apex - flank, apex, apex + flank].map(|i| 1. / measured[i]);
        let curvature = l + r - 2. * y;
        let offset = 0.5 * (l - r) / curvature;
        let height = (y - 0.5 * curvature * offset * offset).recip();
        let ratio = height * std::f64::consts::FRAC_PI_2 * width / (pooled.scale * line.intensity);
        if curvature > 0. && offset.abs() <= 0.75 && (0.7..=1.4).contains(&ratio) {
            line.ppm = ppm[apex] + offset * flank as f64 * grid.step;
            if use_height {
                line.intensity *= ratio;
            }
        }
    }
    let mut cleaned = vec![0.; ppm.len()];
    grid.render(&background, width, &mut cleaned);
    for (v, &y) in cleaned.iter_mut().zip(measured) {
        *v = y / pooled.scale - *v;
    }
    let window = |center: f64, radius: f64| {
        let i = grid.index(center);
        let r = radius / bin;
        ((i - r).ceil() as usize).min(ppm.len())..((i + r).floor() as usize + 1).min(ppm.len())
    };
    // Locate the CH₂ envelope by its measured first moment. Its second
    // moment gives a scale for the separation even with strong roofing.
    let nearby = window(a0, 120.);
    // A misplaced pooled doublet can anchor a line on an isolated
    // singlet. Check for this even if the split search will stop early.
    let vicinal = usize::from(sys.couplings[0].a != a && sys.couplings[0].b != a);
    let obscured = isolated.iter().any(|l| {
        ((l.ppm - a0).abs() * mhz - 0.5 * sys.couplings[vicinal].hz.abs()).abs() < 2. * width
    });
    // Half the height of an isolated 1H line is significant even next to
    // a tall singlet that dominates the whole-trace error.
    if use_height
        && (pooled.support[a].min(pooled.support[x]) < 0.7
            || pooled.residual[nearby.clone()]
                .iter()
                .chain(&pooled.residual[window(x0, 26.)])
                .any(|y| y.abs() * std::f64::consts::PI * width > pooled.scale))
    {
        pooled.methylene = Some(MethyleneReview::Unresolved);
        pooled.warnings.push("Pooled CH₂ or CH has weak support or a large local residual. Check overlap and additional peaks before using its shifts or J values.".into());
    }
    if use_height && obscured && pooled.methylene.is_none() {
        pooled.methylene = Some(MethyleneReview::Unresolved);
        pooled.warnings.push("A singlet overlaps the pooled CH₂ doublet. The data may not distinguish separate proton shifts. Check J against the methine.".into());
    }
    let mut peaks = regions::discover(&ppm[nearby.clone()], &cleaned[nearby], mhz)
        .into_iter()
        // A small width error can leave two lobes on one singlet.
        .filter(|group| {
            !isolated.iter().any(|line| {
                group
                    .peaks
                    .iter()
                    .all(|(p, _)| (p - line.ppm).abs() * mhz < 2. * width)
            })
        })
        .flat_map(|group| group.peaks)
        .filter(|&(p, h)| {
            (p - x0).abs() * mhz > 26. && (p - me).abs() * mhz > 14. && h * width > 0.009
        })
        .collect::<Vec<_>>();
    peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
    peaks.truncate(8);
    if peaks.len() < 5 {
        return Ok(None);
    }
    let sum = peaks.iter().map(|p| p.1).sum::<f64>();
    let mut mid = peaks.iter().map(|&(p, h)| p * h).sum::<f64>() / sum;
    // Two resolved lobes each integrate to one proton. Balance their
    // centers so a hidden transition cannot drag the seed toward the other lobe.
    if peaks.iter().all(|&(p, _)| (p - mid).abs() * mhz > 5.) {
        let mut mass = [0.; 2];
        let mut moment = [0.; 2];
        for &(p, h) in &peaks {
            let side = usize::from(p < mid);
            mass[side] += h;
            moment[side] += p * h;
        }
        mid = 0.5 * (moment[0] / mass[0] + moment[1] / mass[1]);
    }
    let gap = 2.
        * (peaks
            .iter()
            .map(|&(p, h)| ((p - mid) * mhz).powi(2) * h)
            .sum::<f64>()
            / sum)
            .sqrt();
    let site = &prior.system.spins[a];
    let nearby = (mid - a0).abs() * mhz <= gap / 2. + 12.;
    if gap > 130. || !(nearby || obscured && (mid - site.ppm).abs() < 2. * site.sigma_ppm) {
        return Ok(None);
    }
    let x_range = window(x0, 26.);
    let pair_range = window(mid, 0.5 * gap + 20.);
    if x_range.start < pair_range.end && pair_range.start < x_range.end {
        return Ok(None);
    }
    let mut mass = 0.;
    let mut weighted = 0.;
    for i in x_range.clone() {
        let h = cleaned[i].max(0.);
        mass += h;
        weighted += ppm[i] * h;
    }
    if mass <= 0. {
        return Ok(None);
    }
    let center_x = weighted / mass;
    let mut prediction = prior.clone();
    let mut seed = sys.clone();
    let b = seed.spins.len();
    prediction.split_proton_pair(a, &mut seed)?;
    let set = |s: &mut System, v: &[f64]| {
        // For an AB quartet the inner splitting is sqrt(Δν² + J²) − |J|.
        // Search that distance so changing J can recover weak outer lines
        // without simultaneously moving the strong inner ones. The actual
        // objective includes the full six-spin Hamiltonian, including X.
        let separation = (v[1] * (v[1] + 2. * v[5].abs())).sqrt();
        s.spins[a].ppm = mid + (v[0] - separation * 0.5) / mhz;
        s.spins[b].ppm = mid + (v[0] + separation * 0.5) / mhz;
        s.spins[x].ppm = center_x + v[2] / mhz;
        s.couplings[vicinal].hz = v[3];
        s.couplings[2].hz = v[4];
        s.couplings[3].hz = v[5];
    };
    // Evaluate both coupled regions with one Hamiltonian. Keep the methyl
    // constraints from the pooled fit until the final full-resolution refit.
    let stride = (0.4 / bin).round().max(1.) as usize;
    let mut patches = [pair_range.clone(), x_range.clone()].map(|range| {
        let data: Vec<_> = cleaned[range.clone()]
            .iter()
            .step_by(stride)
            .copied()
            .collect();
        Patch {
            grid: Grid {
                start: ppm[range.start],
                step: grid.step * stride as f64,
                hz: bin * stride as f64,
            },
            power: data.iter().map(|v| v * v).sum(),
            trace: vec![0.; data.len()],
            data,
        }
    });
    if patches.iter().any(|p| p.power <= 0.) {
        return Ok(None);
    }
    let bounds = [
        (-4., 4.),
        (
            (gap - 16.).max(width).hypot(18.) - 18.,
            (gap + 12.).hypot(5.) - 5.,
        ),
        (-3., 3.),
        (0., 14.),
        (0., 14.),
        (-18., -5.),
    ];
    let mut rng = Random(0x4174_bc69_41da_41a3);
    let mut pop: Vec<_> = (0..36)
        .map(|i| {
            let mut v: Vec<_> = bounds
                .iter()
                .map(|&(l, h)| l + (h - l) * rng.draw())
                .collect();
            if i % 3 != 0 {
                v[0] *= 0.15;
                v[2] *= 0.15;
                // Use the observed second moment as a starting separation,
                // removing the two vicinal doublets' contribution.
                v[3] = 0.6 * v[3] + 0.4 * seed.couplings[vicinal].hz;
                v[4] = 0.6 * v[4] + 0.4 * seed.couplings[vicinal].hz;
                if i % 3 == 1 {
                    v[5] = 0.5 * (v[5] + seed.couplings[3].hz);
                }
                let d2 = gap * gap - 0.5 * (v[3] * v[3] + v[4] * v[4]);
                v[1] = ((d2.max(0.) + v[5] * v[5]).sqrt() - v[5].abs())
                    .clamp(bounds[1].0, bounds[1].1);
            }
            (f64::INFINITY, v)
        })
        .collect();
    let ham = Hamiltonian::new(&seed, true)?;
    let mut objective = |v: &[f64], inflate: f64| -> Result<f64> {
        set(&mut seed, v);
        let mut lines = ham.lines(&seed, mhz)?;
        lines.retain(|l| l.intensity > 1e-5 && [x, a, b].contains(&l.spin));
        let mut cost = 0.;
        for p in &mut patches {
            p.grid.render(&lines, width * inflate, &mut p.trace);
            cost += p
                .trace
                .iter()
                .zip(&p.data)
                .map(|(m, y)| (m - y).powi(2))
                .sum::<f64>()
                / p.power;
        }
        Ok(cost)
    };
    for (steps, inflate) in [(24, 1.7), (36, 1.0)] {
        evolve(
            &mut pop,
            &bounds,
            steps,
            &mut rng,
            |v| objective(v, inflate),
            cancelled,
        )?;
    }
    let (mut score, mut start) = pop.swap_remove(0);
    // When Δν and |²J| are comparable, a different geminal J can fit both
    // bright inner lines while entirely missing the weak outer transitions.
    // Profile ²J at fixed inner splitting, testing both vicinal assignments,
    // before the common full-resolution shift/J refinement.
    if start[1] < 2. * start[5].abs() {
        // For an X projection of ±1/2, use the corresponding effective
        // AB gap Δν ± (J_AX − J_BX)/2. Preserve both inner splittings
        // by inverting them independently for each candidate geminal J.
        let inner = |gap: f64, j: f64| gap.hypot(j) - j.abs();
        let outer = |d: f64, j: f64| (d * (d + 2. * j.abs())).sqrt();
        let half_sum = 0.5 * (start[3] + start[4]);
        let half_diff = 0.5 * (start[3] - start[4]);
        let gap = outer(start[1], start[5]);
        let d1 = inner(gap + half_diff, start[5]);
        let d2 = inner(gap - half_diff, start[5]);
        let mut probe = start.clone();
        for i in 0..=26 {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let gem = bounds[5].0 + 0.5 * i as f64;
            let g1 = outer(d1, gem);
            let g2 = outer(d2, gem);
            probe[1] = inner(g1.midpoint(g2), gem);
            probe[3] = half_sum + 0.5 * (g1 - g2);
            probe[4] = half_sum - 0.5 * (g1 - g2);
            probe[5] = gem;
            if probe
                .iter()
                .zip(&bounds)
                .any(|(&value, &(lo, hi))| value < lo || value > hi)
            {
                continue;
            }
            let value = objective(&probe, 1.)?;
            if value < score {
                score = value;
                start.clone_from(&probe);
            }
        }
    }
    set(&mut seed, &start);
    let vicinals = [vicinal, 2];
    // A pooled estimate may be far from either individual vicinal J.
    // Allow the physical discovery interval even for a geometric prior.
    for i in vicinals {
        let j = &mut prediction.system.couplings[i];
        if j.sigma_hz > 0. {
            j.sigma_hz = j.sigma_hz.max(4.);
        }
    }
    validate(&prediction.system, mhz)?;
    let mut fit = fit_trace(
        &prediction.system,
        &seed,
        ppm,
        measured,
        mhz,
        FitModel::Split([a, b]),
        cancelled,
    )?;
    let split = &fit.system;
    // Require resolved inner AB lines even when the shifts differ by more than one linewidth.
    let delta = (split.spins[a].ppm - split.spins[b].ppm).abs() * mhz;
    let gem = split.couplings[3].hz;
    if fit.poor_match
        || fit.support.iter().any(|&s| s < 0.7)
        || pooled.relative_error - fit.relative_error < 0.02
        || fit.relative_error > pooled.relative_error * 0.75
        || delta.hypot(gem) - gem.abs() < split.linewidth_hz.max(2. * bin)
        || !(-18.0..=-5.0).contains(&gem)
        || vicinals
            .iter()
            .any(|&i| !(0.0..=14.0).contains(&split.couplings[i].hz))
    {
        return Ok(None);
    }
    // Measure both alternatives on identical points of the original data.
    // A better fit to an overlapping singlet alone cannot justify a split.
    let eta = fit.gaussian_fraction.clamp(0.0, 1.0);
    let apex_norm = (1.0 - eta) * (2.0 / std::f64::consts::PI)
        + eta * 2.0 * (std::f64::consts::LN_2 / std::f64::consts::PI).sqrt();
    let mut leftover = false;
    for range in [pair_range, x_range] {
        let mut before = 0.;
        let mut after = 0.;
        let mut signal = 0.;
        for i in range {
            // Flag local residuals above a quarter of a nominal 1:1:1:1
            // component, including directly beneath an overlapping singlet.
            leftover |= fit.residual[i].abs() * split.linewidth_hz / apex_norm > fit.scale / 16.;
            if isolated
                .iter()
                .any(|l| (ppm[i] - l.ppm).abs() * mhz < 2. * width)
            {
                continue;
            }
            before += pooled.residual[i].powi(2);
            after += fit.residual[i].powi(2);
            signal += (cleaned[i] * pooled.scale).powi(2);
        }
        if signal <= 0. || after > signal * 0.16 || after > before * 0.6 && after > signal * 0.02 {
            return Ok(None);
        }
    }
    if leftover {
        fit.warnings.push("Local CH₂ or CH residuals may bias the separate shifts and J values. Check overlap and additional components.".into());
    }
    fit.warnings.push(format!("Tested separate CH₂ shifts on C{}. Full-trace residual {:.1}% pooled, {:.1}% split. The CH₂ trial assumes negative geminal and nonnegative vicinal J. Its fit cannot establish the signs. Check overlap and correlations.",prediction.atom_ids[a][0],100.*pooled.relative_error,100.*fit.relative_error));
    let mut pair = [
        (split.spins[a].ppm * mhz, split.couplings[vicinal].hz),
        (split.spins[b].ppm * mhz, split.couplings[2].hz),
    ];
    pair.sort_by(|p, q| p.0.total_cmp(&q.0));
    let [(lo, jlo), (hi, jhi)] = pair;
    Ok(Some(Candidate {
        prediction,
        fit,
        signature_hz: [lo, hi, jlo, jhi, gem],
        local_residual: leftover,
    }))
}

/// A relative sign trial is a diagnostic. It cannot establish any absolute sign.
/// Use only the four edges of the already accepted CH₃–CH–CH₂ network.
fn check_signs(
    fit: &Fit,
    ppm: &[f64],
    measured: &[f64],
    mhz: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<(RelativeSigns, Option<f64>, Option<MethyleneAlternative>)> {
    use crate::spin::{LOCAL_WINDOW_HZ, Trace, local_windows, loss};
    let sys = &fit.system;
    let width = sys.linewidth_hz;
    let gem = &sys.couplings[3];
    let (a, b) = (gem.a, gem.b);
    let ax = usize::from(sys.couplings[0].a != a && sys.couplings[0].b != a);
    let edge = &sys.couplings[ax];
    let x = if edge.a == a { edge.b } else { edge.a };
    let methyl = 1 - ax;
    // Keep the joint refinement within twelve free coordinates.
    if sys.couplings[methyl].hz <= 0. || sys.couplings[methyl].hz > 14. || sys.spins.len() > 7 {
        return Ok((RelativeSigns::Skipped, None, None));
    }
    let Ok(windows) = local_windows(sys, ppm, mhz) else {
        return Ok((RelativeSigns::Skipped, None, None));
    };
    let peak = measured.iter().copied().fold(0.0, f64::max);
    // Residual MAD about zero on the original trace. Bound the noise
    // estimate away from zero for rounded or noiseless synthetic data.
    let mut errors: Vec<_> = fit.residual.iter().map(|y| y.abs() / peak).collect();
    let mid = errors.len() / 2;
    let noise = (1.4826 * *errors.select_nth_unstable_by(mid, f64::total_cmp).1).max(1e-5);
    let mut bands = [vec![], vec![], vec![]];
    for i in windows.iter().cloned().flatten() {
        let near = |k: usize| (ppm[i] - sys.spins[k].ppm).abs() * mhz;
        let band = if near(x) <= LOCAL_WINDOW_HZ {
            1
        } else if near(a).min(near(b)) <= LOCAL_WINDOW_HZ
            && !sys
                .spins
                .iter()
                .enumerate()
                .any(|(k, _)| k != a && k != b && k != x && near(k) < 2. * width)
        {
            0
        } else {
            2
        };
        bands[band].push(i);
    }
    if bands.iter().any(|band| band.len() < 8) {
        return Ok((RelativeSigns::Skipped, None, None));
    }
    let data: Vec<_> = measured.iter().map(|y| y / peak).collect();
    let blank = windows
        .iter()
        .cloned()
        .flatten()
        .map(|i| loss(data[i]))
        .sum();
    let mut trace = Trace {
        prior: sys,
        ties: crate::structure::SymmetryTies::trivial(sys.spins.len(), sys.couplings.len()),
        coordinates: vec![],
        quantum: Hamiltonian::new(sys, true)?,
        mhz,
        grid: Grid::new(ppm, mhz)?,
        windows,
        sample_scale: vec![1.0; data.len()],
        data,
        blank,
        unweighted_blank: blank,
        peaks: vec![],
        model: vec![0.; ppm.len()],
        karplus_pairs: vec![],
        width_factors: vec![],
        gaussian_fraction: fit.gaussian_fraction,
        evaluations: 0,
    };
    let (original, _, alternative) = profiles(&mut trace, &bands, ax, noise, cancelled)?;
    if original != RelativeSigns::PoorProfiles {
        return Ok((original, None, alternative));
    }

    // Rescue only all-poor profiles. Fit one small dispersion coefficient to
    // the methyl and isolated controls, excluding the two coupling regions.
    // A center shift is also odd about a line. Project out the translation
    // derivative before estimating phase so a misplaced line cannot set it.
    let half = 0.5 * width;
    let components = |i: usize, delta: f64| {
        let mut dispersion = 0.;
        let mut translation = 0.;
        for line in &fit.lines {
            let x = (ppm[i] - line.ppm) * mhz + delta;
            let inverse = 1. / (x * x + half * half);
            let d = line.intensity * x * inverse * fit.scale / (peak * std::f64::consts::PI);
            dispersion += d;
            translation += 2. * half * half * d * inverse;
        }
        (dispersion, translation)
    };
    let (mut dd, mut dg, mut gg, mut dr, mut gr, mut rr, mut count) = (0., 0., 0., 0., 0., 0., 0.);
    for &i in &bands[2] {
        if [a, b, x]
            .iter()
            .any(|&k| (ppm[i] - sys.spins[k].ppm).abs() * mhz <= LOCAL_WINDOW_HZ)
        {
            continue;
        }
        let (d, g) = components(i, 0.);
        let r = fit.residual[i] / peak;
        dd += d * d;
        dg += d * g;
        gg += g * g;
        dr += d * r;
        gr += g * r;
        rr += r * r;
        count += 1.;
    }
    if gg <= 0. || rr <= count * (1.5 * noise).powi(2) {
        return Ok((original, None, alternative));
    }
    let power = dd - dg * dg / gg;
    let projection = dr - dg * gr / gg;
    if power <= 0. || projection.abs() <= 5. * noise * power.sqrt() {
        return Ok((original, None, alternative));
    }
    let tangent = projection / power;
    let degrees = tangent.atan().to_degrees();
    if degrees.abs() > 5. {
        return Ok((original, None, alternative));
    }
    // A small phase term shifts an absorption-only Lorentzian center by
    // approximately halfwidth × tan(phase). Evaluate the nuisance shape
    // about the unshifted centers. Change only the local diagnostic copy.
    for i in trace.windows.iter().cloned().flatten() {
        trace.data[i] -= tangent * components(i, half * tangent).0;
    }
    let (adjusted, stable, alternative) = profiles(&mut trace, &bands, ax, noise, cancelled)?;
    if adjusted == RelativeSigns::Sensitive || adjusted == RelativeSigns::NoPreference && stable {
        return Ok((adjusted, Some(degrees), alternative));
    }
    Ok((original, None, alternative))
}

fn profiles(
    trace: &mut crate::spin::Trace<'_>,
    bands: &[Vec<usize>; 3],
    ax: usize,
    noise: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<(RelativeSigns, bool, Option<MethyleneAlternative>)> {
    use crate::spin::{Coordinate, Parameter};
    let sys = trace.prior;
    let width = sys.linewidth_hz;
    let mhz = trace.mhz;
    let methyl = 1 - ax;
    let mut stable = false;
    // Fix the methyl edge positive. Reversing all four signs gives the same
    // absorption spectrum. Every relative pattern, including the original,
    // gets the same free parameters, bounds, samples, and local starting point.
    let mut profile = [[0.; 3]; 8];
    let mut trials = Vec::with_capacity(8);
    for (mask, errors) in profile.iter_mut().enumerate() {
        let mut trial = sys.clone();
        let mut coord = |parameter, center, radius| {
            trace
                .coordinates
                .push(Coordinate::new(parameter, center, radius, 0.))
        };
        for (i, s) in sys.spins.iter().enumerate() {
            coord(Parameter::Shift(i), s.ppm, 2. * width / mhz);
        }
        for (bit, k) in [ax, 2, 3, methyl].into_iter().enumerate() {
            let factor = if mask & (1 << bit) == 0 { 1. } else { -1. };
            trial.couplings[k].hz *= factor;
            let (center, radius) = if k == 3 { (-11.5, 6.5) } else { (7., 7.) };
            coord(Parameter::Coupling(k), factor * center, radius);
        }
        coord(Parameter::Width, width.ln(), 2_f64.ln());
        for _ in 0..2 {
            if trace.polish(&mut trial, cancelled)?.is_none() {
                break;
            }
        }
        if mask == 0 {
            // A phase-only explanation must preserve reported J magnitudes.
            stable = trial
                .couplings
                .iter()
                .zip(&sys.couplings)
                .all(|(j, k)| (j.hz - k.hz).abs() <= 0.25 * width);
        }
        let (_, scale) = trace.evaluate(&trial)?;
        trials.push(trial);
        trace.coordinates.clear();
        *errors = bands.each_ref().map(|band| {
            band.iter()
                .map(|&i| ((trace.data[i] - scale * trace.model[i]) / noise).powi(2))
                .sum::<f64>()
                / band.len() as f64
        });
    }
    // Relative signs may change the AB pattern far more than the X pattern.
    // Give the two regions equal weight. Require at least one third less
    // combined squared error, a drop greater than the noise variance, and
    // residual RMS within 1.5 noise SD in each region, including controls.
    // These are review cutoffs, not a significance test.
    let base = profile[0][0] + profile[0][1];
    if profile[1..].iter().any(|alt| {
        let combined = alt[0] + alt[1];
        plausible(alt) && 1.5 * combined < base && base - combined > 1.
    }) {
        Ok((
            RelativeSigns::Sensitive,
            false,
            alternative(sys, &trials, &profile, mhz, trace.grid.hz),
        ))
    } else if profile.iter().any(plausible) {
        Ok((
            RelativeSigns::NoPreference,
            stable && plausible(&profile[0]),
            None,
        ))
    } else {
        Ok((RelativeSigns::PoorProfiles, false, None))
    }
}

/// Require agreement of both assignments of the opposing vicinal signs
/// and both geminal signs. A low error on one profile can be a local minimum.
fn alternative(
    sys: &System,
    trials: &[System],
    profile: &[[f64; 3]; 8],
    mhz: f64,
    bin: f64,
) -> Option<MethyleneAlternative> {
    let opposing = [1, 2, 5, 6];
    for (mask, errors) in profile.iter().enumerate() {
        if plausible(errors) != opposing.contains(&mask) {
            return None;
        }
    }
    let score = |k: usize| profile[k][0] + profile[k][1];
    let winner = opposing
        .into_iter()
        .min_by(|&i, &j| score(i).total_cmp(&score(j)))?;
    let best = &trials[winner];
    let width = sys.linewidth_hz;
    let tolerance = 0.25 * width;
    let pair = &sys.couplings[3];
    let gap = |s: &System| (s.spins[pair.a].ppm - s.spins[pair.b].ppm) * mhz;
    let mut spread: f64 = 0.;
    for i in opposing {
        let s = &trials[i];
        let w = s.linewidth_hz;
        let gem = s.couplings[3].hz.abs();
        // Require sampled, resolved alternatives with the original label order.
        if w < 4. * bin
            || (w - width).abs() > tolerance
            || gap(s) * gap(sys) <= 0.
            || gap(s).hypot(gem) - gem < w
            || s.couplings.iter().enumerate().any(|(i, j)| {
                let (lo, hi) = if i == 3 { (5., 18.) } else { (0., 14.) };
                j.hz.abs() < (lo + bin).max(w * 0.5) || j.hz.abs() > hi - bin
            })
        {
            return None;
        }
        for j in opposing {
            if j >= i {
                continue;
            }
            let t = &trials[j];
            if s.spins
                .iter()
                .zip(&t.spins)
                .any(|(x, y)| (x.ppm - y.ppm).abs() * mhz > tolerance)
            {
                return None;
            }
            for (u, v) in s.couplings.iter().zip(&t.couplings) {
                spread = spread.max((u.hz.abs() - v.hz.abs()).abs());
            }
        }
    }
    // Suppress small differences. A spread is a sensitivity measure, not a confidence interval.
    let magnitude_hz = std::array::from_fn(|i| best.couplings[i].hz.abs());
    if spread > tolerance
        || sys
            .couplings
            .iter()
            .zip(magnitude_hz)
            .all(|(j, m)| (j.hz.abs() - m).abs() < tolerance)
    {
        return None;
    }
    Some(MethyleneAlternative {
        profile_rms: [0, winner].map(|i| (score(i) * 0.5).sqrt()),
        magnitude_hz,
        max_spread_hz: spread,
        linewidth_hz: best.linewidth_hz,
    })
}

fn plausible(errors: &[f64; 3]) -> bool {
    errors.iter().all(|&v| v <= 1.5_f64.powi(2))
}
