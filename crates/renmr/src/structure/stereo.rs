//! Compare a fitted vicinal |³JHH| with a supplied structural hypothesis.
//! The angular dependence is approximate (Karplus, JACS 1963,
//! doi:10.1021/ja00901a059). Substituent effects, for example those treated
//! by Haasnoot et al. (Tetrahedron 1980, doi:10.1016/0040-4020(80)80155-4),
//! are outside this generic model. Never invert J to assign a torsion.

use super::{Conformer, Molecule, Neighbors, Point3, Prediction, chair, predict::karplus};
use crate::{Axis, spin::Fit};

#[derive(Clone, Debug)]
pub struct KarplusCheck {
    /// Zero-based indices in the fitted system, in coupling order.
    pub sites: [usize; 2],
    /// Corresponding parent drawing IDs.
    pub parents: [u64; 2],
    /// Original signed coupling, with no change to the fitted model.
    pub fitted_hz: f64,
    /// Equal pair average within each conformer, then population average.
    pub expected_hz: Option<f64>,
    /// |fitted J| minus expected J. No sign inference.
    pub delta_hz: Option<f64>,
    /// A resolved discrepancy worth reviewing. False can also mean unavailable.
    pub review: bool,
    /// Reason for withholding a comparison or limitations of the estimate.
    pub note: String,
    /// Number of populated conformers and proton pairs per conformer used.
    pub conformers: usize,
    pub pairs: usize,
}

// A post-fit review scale, rounded above twice the generic geometry prior
// width (1.8 Hz). This is a screening heuristic.
const REVIEW_HZ: f64 = 4.;

impl Molecule {
    /// Return one check per fitted coupling. A stale or unmapped prediction,
    /// or a different observed nucleus, cannot be joined to the drawing.
    /// Only the supplied 3D coordinates enter the expected J. Geometry may
    /// also have initialized or constrained the fit, so agreement cannot
    /// independently establish a configuration.
    pub fn karplus_review(
        &self,
        prediction: &Prediction,
        fit: &Fit,
        axis: &Axis,
    ) -> Vec<KarplusCheck> {
        let spins = &fit.system.spins;
        if axis.nucleus != "1H"
            || self.revision != prediction.revision
            || prediction.atom_ids.len() != spins.len()
            || prediction.system.spins.len() != spins.len()
        {
            return vec![];
        }
        // Symmetry copies share one geometry. Review the first copy.
        let ids: Vec<_> = (0..spins.len())
            .map(|i| prediction.copies(i).next().unwrap_or_default())
            .collect();
        let Some(indices) = ids
            .iter()
            .map(|v| {
                let id = *v.first()?;
                self.atoms.iter().position(|a| a.id == id)
            })
            .collect::<Option<Vec<_>>>()
        else {
            return vec![];
        };
        let graph = self.ligand_neighbors();
        let chairs = self.chairs(&graph);
        // A conservative first-order envelope, including the effective
        // linewidth at each site. Blended sites lose the discrepancy flag.
        let mut radii: Vec<_> = (0..spins.len()).map(|i| fit.width_hz(i)).collect();
        for j in &fit.system.couplings {
            radii[j.a] += 0.5 * j.hz.abs() * spins[j.b].count as f64;
            radii[j.b] += 0.5 * j.hz.abs() * spins[j.a].count as f64;
        }
        // A strong unrelated site can dominate site_error even if both
        // members of a weak pair are assigned to contaminating peaks.
        let observed = |k: usize| fit.simulated[k] + fit.residual[k];
        let poor_site = |i: usize| {
            let range = fit.site_windows[i].clone();
            let power = range.clone().map(|k| observed(k).powi(2)).sum::<f64>();
            let error = range.map(|k| fit.residual[k].powi(2)).sum::<f64>();
            power <= 0. || error > 0.35_f64.powi(2) * power
        };
        let mut checks = Vec::new();
        for (edge, j) in fit.system.couplings.iter().enumerate() {
            let sites = [j.a, j.b];
            let parents = sites.map(|i| ids[i][0]);
            let mut check = KarplusCheck {
                sites,
                parents,
                fitted_hz: j.hz,
                expected_hz: None,
                delta_hz: None,
                review: false,
                note: String::new(),
                conformers: 0,
                pairs: 0,
            };
            let counts = sites.map(|i| spins[i].count);
            let atoms = sites.map(|i| indices[i]);
            let split_without_h_ids = sites.iter().enumerate().any(|(k, &site_idx)| {
                indices.iter().filter(|&&idx| idx == atoms[k]).count() > 1
                    && ids[site_idx].len() < 1 + counts[k]
            });
            let result = if parents[0] == parents[1] {
                Err("Geminal coupling on one parent. Karplus requires two adjacent carbons.")
            } else if split_without_h_ids {
                Err("Split site labels do not specify which 3D hydrogen is a or b.")
            } else if !self.conformers.is_empty() && chair::covers_bond(&chairs, atoms[0], atoms[1])
            {
                Err("Flattened 3D ring. Supplied coordinates lack chair pucker for Karplus review.")
            } else {
                self.vicinal_geometry(&graph, atoms, sites.map(|i| ids[i]), counts)
            };
            let (mean, lo, hi) = match result {
                Ok(v) => v,
                Err(reason) => {
                    check.note = reason.into();
                    checks.push(check);
                    continue;
                }
            };
            check.expected_hz = Some(mean);
            check.delta_hz = Some(j.hz.abs() - mean);
            check.conformers = self.conformers.iter().filter(|c| c.weight > 0.).count();
            check.pairs = counts[0] * counts[1];
            let bin = axis.width_hz / axis.points as f64;
            let mhz = axis.frequency_mhz;
            let overlap = |i: usize| {
                spins.iter().enumerate().any(|(k, s)| {
                    i != k && (spins[i].ppm - s.ppm).abs() * mhz <= radii[i] + radii[k]
                })
            };
            let gap = (spins[j.a].ppm - spins[j.b].ppm).abs() * mhz;
            let mag = j.hz.abs();
            // Clipping can manufacture a marginal discrepancy when the
            // search cannot move |J| toward the predicted interval. In the
            // opposite direction the mismatch may be larger than reported.
            let [lower, upper] = fit.coupling_bounds_hz[edge];
            let width = fit.width_hz(j.a).max(fit.width_hz(j.b));
            // A supplied start can survive unchanged outside the optimizer's
            // interval. It was never a freely explored value for this fit.
            let beyond = j.hz < lower || j.hz > upper;
            let clipped = j.hz == lower || j.hz == upper;
            let narrow = upper - lower < 2. * width;
            let toward = if mag < lo {
                j.hz.signum()
            } else {
                -j.hz.signum()
            };
            let blocked = if toward > 0. {
                j.hz >= upper
            } else {
                j.hz <= lower
            };
            let outside = (lo - mag).max(mag - hi);
            // A narrow or clipped prior can bias a marginal discrepancy.
            // For isolated pairs only, allow the two observed doublets to
            // corroborate the discrepancy independently of the fitted J.
            let corroborated = || {
                if fit
                    .system
                    .couplings
                    .iter()
                    .enumerate()
                    .any(|(k, t)| edge != k && (sites.contains(&t.a) || sites.contains(&t.b)))
                {
                    return false;
                }
                let [Some(u), Some(v)] = sites.map(|i| fit.observed_doublet_hz(i, axis)) else {
                    return false;
                };
                (u - v).abs() <= bin
                    && (if mag < lo {
                        lo - u.max(v)
                    } else {
                        u.min(v) - hi
                    }) > REVIEW_HZ + bin
            };
            let reason = if counts.contains(&3) {
                "Methyl H pairs averaged assuming fast rotation. No stereospecific comparison."
            } else if check.pairs > 1 {
                "Equivalent H pairs averaged. Pooled CH₂ can hide different couplings."
            } else if j.sigma_hz == 0. || lower == upper {
                "J was fixed during fitting."
            } else if beyond {
                "J outside the search interval. Refit with wider bounds."
            } else if fit.clustered || fit.poor_match || fit.site_error.is_some_and(|e| e > 0.35) {
                "Approximate or poorly supported fit. Check residuals first."
            } else if sites.iter().any(|&i| fit.support[i] < 0.7) {
                "Weak signal at one or both sites."
            } else if sites.into_iter().any(poor_site) {
                "Poor fit in a site window. Check overlap and unassigned signals."
            } else if !(mhz > 0. && mhz.is_finite() && bin > 0.)
                || sites.iter().any(|&i| {
                    let width = fit.width_hz(i);
                    width > 3. || bin > width || mag < 2. * width
                })
            {
                "Linewidth or digital resolution limits the splitting."
            } else if gap < 5. * mag || sites.into_iter().any(overlap) {
                "Overlapping multiplets or strong coupling. Check transitions."
            } else if outside > REVIEW_HZ
                && outside <= REVIEW_HZ + width
                && (blocked || narrow)
                && !corroborated()
            {
                "Marginal discrepancy without clear doublet evidence."
            } else if outside > REVIEW_HZ {
                // Even changing the supplied conformer weights cannot
                // reconcile the discrepancy on the chosen review scale.
                check.review = true;
                "Review |J| over 4 Hz outside the conformer range. Check assignments and geometry."
            } else if (mag - mean).abs() > REVIEW_HZ {
                "Population-sensitive |J|. Check supplied conformer weights."
            } else {
                "Within the 4 Hz review scale."
            };
            let model = if check.conformers > 1 {
                "Weighted J assumes fast exchange."
            } else {
                "A single 3D model may miss conformational averaging."
            };
            check.note = format!(
                "{reason} {model} Check substituent effects. Geometry may inform the prior."
            );
            if j.sigma_hz > 0. && clipped {
                check
                    .note
                    .push_str(" J at search limit. Check a wider fit.");
            } else if j.sigma_hz > 0. && narrow && !beyond {
                check.note.push_str(" Tight J prior. Check a wider fit.");
            }
            checks.push(check);
        }
        checks
    }

    fn vicinal_geometry(
        &self,
        graph: &Neighbors,
        atoms: [usize; 2],
        ids: [&[u64]; 2],
        counts: [usize; 2],
    ) -> Result<(f64, f64, f64), &'static str> {
        let [a, b] = atoms;
        if !graph[a].contains(&(b, 1))
            || atoms.iter().any(|&i| {
                let atom = &self.atoms[i];
                atom.element != "C"
                    || atom.aromatic
                    || atom.charge != 0
                    || atom.hydrogens + graph[i].len() != 4
                    || graph[i]
                        .iter()
                        .any(|&(k, order)| order != 1 || super::is_metal(&self.atoms[k].element))
            })
        {
            return Err("Requires adjacent neutral sp³ carbons with single bonds.");
        }
        if self.conformers.is_empty() {
            return Err("No supplied 3D conformer. Drawing coordinates cannot specify a torsion.");
        }
        let (mut sum, mut total, mut lo, mut hi) = (0., 0., f64::INFINITY, f64::NEG_INFINITY);
        for c in &self.conformers {
            if !c.weight.is_finite() || c.weight < 0. {
                return Err("Invalid conformer weight.");
            }
            if c.weight == 0. {
                continue;
            }
            let (x, ha) = self.proton_vectors(graph, c, a, ids[0], counts[0])?;
            let (y, hb) = self.proton_vectors(graph, c, b, ids[1], counts[1])?;
            if !(1.35..=1.75).contains(&length(vector(x, y))) {
                return Err("Check 3D C–C distance and coordinate units.");
            }
            let mut value = 0.;
            for &h in &ha {
                for &k in &hb {
                    value += karplus(h, x, y, k).ok_or("Degenerate 3D torsion.")?;
                }
            }
            value /= (ha.len() * hb.len()) as f64;
            sum += value * c.weight;
            total += c.weight;
            lo = lo.min(value);
            hi = hi.max(value);
        }
        if total <= 0. || !sum.is_finite() {
            return Err("No usable conformer weights.");
        }
        Ok((sum / total, lo, hi))
    }

    // Require a plausible local tetrahedron at each carbon. These broad
    // geometry checks catch flat sketches, coincident vertices and wrong
    // units. They do not validate an ensemble or optimize its geometry.
    fn proton_vectors(
        &self,
        graph: &Neighbors,
        c: &Conformer,
        i: usize,
        ids: &[u64],
        count: usize,
    ) -> Result<(Point3, Vec<Point3>), &'static str> {
        let point = |id| {
            c.xyz
                .get(&id)
                .copied()
                .ok_or("Incomplete 3D coordinates in a populated conformer.")
        };
        let x = point(ids[0])?;
        let mut hs = c.hydrogens.get(&ids[0]).cloned().unwrap_or_default();
        if hs.len() != self.atoms[i].hydrogens {
            return Err("Missing 3D hydrogen positions in a populated conformer.");
        }
        let mut neighbors = hs.clone();
        let mut matched_explicit = 0usize;
        for &(k, _) in &graph[i] {
            let atom = &self.atoms[k];
            let p = point(atom.id)?;
            neighbors.push(p);
            if atom.element == "H" && atom.isotope <= 1 && ids[1..].contains(&atom.id) {
                matched_explicit += 1;
                hs.push(p);
            }
        }
        if matched_explicit != ids.len() - 1 {
            return Err("Explicit H identifiers do not match the fitted site.");
        }
        if count != hs.len() || count != self.atoms[i].hydrogens + ids.len() - 1 {
            return Err("The fitted H count does not match the 3D site.");
        }
        if hs
            .iter()
            .any(|&p| !(0.8..=1.25).contains(&length(vector(p, x))))
        {
            return Err("Check 3D C–H distances and coordinate units.");
        }
        for (j, &p) in neighbors.iter().enumerate() {
            let v = vector(p, x);
            for &q in &neighbors[..j] {
                let w = vector(q, x);
                let cos = dot(v, w) / (length(v) * length(w));
                if !(-0.85..=0.15).contains(&cos) {
                    return Err("Missing or implausible tetrahedral 3D geometry.");
                }
            }
        }
        Ok((x, hs))
    }
}

fn vector(p: Point3, q: Point3) -> Point3 {
    std::array::from_fn(|i| p[i] - q[i])
}
fn dot(p: Point3, q: Point3) -> f64 {
    p.into_iter().zip(q).map(|(x, y)| x * y).sum()
}
fn length(v: Point3) -> f64 {
    dot(v, v).sqrt()
}
