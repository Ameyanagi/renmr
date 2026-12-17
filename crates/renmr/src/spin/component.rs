//! Coupled-component global refinement on background-subtracted local patches.
//!
//! Coordinate search and first-order multiplet reading (`match_linked`) stall
//! when coupled 1H sites overlap in one envelope, sit beside a dominant
//! singlet, have a near-zero coupling, or trade multiplets with another spin
//! system. For any small untied 1H component (`2..=6` sites) that still shows
//! appreciable local residual or weak support, subtract well-fitted sites
//! outside the component and run a fast coarse-to-fine Differential Evolution
//! search directly under the component's exact quantum Hamiltonian on compact
//! downsampled local patches. Changes are accepted when the exact full-trace
//! objective improves, or via a bounded multiplet-shape escape (capped against
//! the initial score, keeping any displaced fit as a competing finalist) when a
//! severely broken component moves onto a cleanly supported multiplet network.
use super::{
    Coordinate, Coupling, Grid, Parameter, Result, System, Trace, free, quantum::Hamiltonian,
    regions, splittings,
};
use std::ops::Range;

const MIN_SITES: usize = 2;
const MAX_SITES: usize = 6;
const POP_SIZE: usize = 44;
const COARSE_GENS: usize = 45;
const FINE_GENS: usize = 55;
const SHARED_READ_HZ: f64 = 2.2;

struct PatchEval {
    quantum: Hamiltonian,
    base: System,
    /// Active coupling coordinates: `(sub_edge_idx, center, lo, hi, penalty)`.
    edge_coords: Vec<(usize, f64, f64, f64, f64)>,
    /// Shift bounds for each site in `base.spins`: `(center, lo, hi, penalty)`.
    shift_coords: Vec<(f64, f64, f64, f64)>,
    grid: Grid,
    /// Sorted, strictly ascending original grid sample indices in the patches.
    idx: Vec<usize>,
    /// Background-subtracted data sampled at `idx`.
    clean: Vec<f64>,
    /// Global trace scale from the full-trace fit.
    global_scale: f64,
    mhz: f64,
    gaussian_fraction: f64,
    /// Scratch buffer for rendered model at `idx`.
    buf: Vec<f64>,
    /// Pairs of `edge_coords` indices forming a tetrahedral CH–CH₂ vicinal
    /// triangle whose nonnegative sum must stay above the Karplus floor.
    karplus_pairs: Vec<(usize, usize)>,
    /// Huber cap scaled to patch signal height (high enough to preserve sharp
    /// multiplet peaks while still capping any foreign overlapping singlet).
    huber: f64,
}

impl PatchEval {
    fn eval(&mut self, shifts: &[f64], couplings: &[f64], width_hz: f64) -> Option<f64> {
        for (i, &p) in shifts.iter().enumerate() {
            self.base.spins[i].ppm = p;
        }
        for (&(k, _, _, _, _), &hz) in self.edge_coords.iter().zip(couplings) {
            self.base.couplings[k].hz = hz;
        }
        self.base.linewidth_hz = width_hz;
        let lines = self.quantum.lines(&self.base, self.mhz).ok()?;
        self.buf.fill(0.0);
        let eta = self.gaussian_fraction.clamp(0.0, 1.0);
        let lorentz_norm = 2.0 / std::f64::consts::PI;
        let gauss_norm = 2.0 * (std::f64::consts::LN_2 / std::f64::consts::PI).sqrt();
        let half = 0.5 * width_hz / self.grid.hz;
        let cutoff = if eta >= 1.0 { 8.0 } else { 40.0 };
        let radius = (cutoff * half).ceil();
        for line in &lines {
            let x = self.grid.index(line.ppm);
            let lo = (x - radius).floor().max(0.0) as usize;
            let hi = (x + radius).ceil().max(0.0) as usize;
            let a = self.idx.partition_point(|&k| k < lo);
            let b = self.idx.partition_point(|&k| k <= hi);
            if a >= b {
                continue;
            }
            if eta == 0.0 {
                let amp = line.intensity * lorentz_norm / width_hz;
                for p in a..b {
                    let t = (self.idx[p] as f64 - x) / half;
                    self.buf[p] += amp / (1.0 + t * t);
                }
            } else {
                let l_amp = (1.0 - eta) * line.intensity * lorentz_norm / width_hz;
                let g_amp = eta * line.intensity * gauss_norm / width_hz;
                for p in a..b {
                    let t = (self.idx[p] as f64 - x) / half;
                    let t2 = t * t;
                    let mut val = if l_amp != 0.0 {
                        l_amp / (1.0 + t2)
                    } else {
                        0.0
                    };
                    if t2 < 40.0 {
                        val += g_amp * (-std::f64::consts::LN_2 * t2).exp();
                    }
                    self.buf[p] += val;
                }
            }
        }
        // Bounded local amplitude around the global stoichiometric scale keeps
        // exact 1H integral conservation while tolerating small global scale drift.
        let (mut xy, mut xx) = (0.0, 0.0);
        for (&m, &y) in self.buf.iter().zip(&self.clean) {
            if m != 0.0 {
                xy += m * y;
                xx += m * m;
            }
        }
        let scale = if xx > 0.0 {
            (xy / xx).clamp(0.78 * self.global_scale, 1.25 * self.global_scale)
        } else {
            self.global_scale
        };
        let mut err = 0.0;
        let mut power = 0.0;
        for (&m, &y) in self.buf.iter().zip(&self.clean) {
            let r = y - scale * m;
            err += loss_with(r, self.huber);
            power += y * y;
        }
        let mut pen = 0.0;
        for (i, &(center, _, _, p_w)) in self.shift_coords.iter().enumerate() {
            pen += p_w * (shifts[i] - center).powi(2);
        }
        for (&(_, center, _, _, p_w), &hz) in self.edge_coords.iter().zip(couplings) {
            pen += p_w * (hz - center).powi(2);
        }
        let mut karplus_pen = 0.0;
        for &(a, b) in &self.karplus_pairs {
            let sum = couplings[a].max(0.0) + couplings[b].max(0.0);
            if sum < 3.5 {
                let deficit = 3.5 - sum;
                karplus_pen += 0.08 * (deficit / 1.5).powi(2);
            }
        }
        let norm = power.max(1e-12);
        Some(err / norm + 0.04 * pen + karplus_pen)
    }
}

fn loss_with(x: f64, huber: f64) -> f64 {
    let a = x.abs();
    if a <= huber {
        a * a
    } else {
        huber * (2.0 * a - huber)
    }
}

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0
    }
    fn f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
    fn usize(&mut self, bound: usize) -> usize {
        ((self.next_u64() >> 33) as usize) % bound.max(1)
    }
}

fn merge_ranges(ranges: &mut Vec<Range<usize>>) {
    ranges.sort_unstable_by_key(|r| r.start);
    ranges.dedup_by(|next, prev| {
        if next.start <= prev.end {
            prev.end = prev.end.max(next.end);
            true
        } else {
            false
        }
    });
}

impl System {
    pub(super) fn component_labels(&self) -> Vec<usize> {
        let mut comp_label: Vec<usize> = (0..self.spins.len()).collect();
        for j in &self.couplings {
            let (a, b) = (comp_label[j.a], comp_label[j.b]);
            if a != b {
                for l in &mut comp_label {
                    if *l == b {
                        *l = a;
                    }
                }
            }
        }
        comp_label
    }
}

impl Trace<'_> {
    /// Globally refine any small untied 1H coupled component (`2..=6` sites)
    /// that still has substantial local residual or weak support after initial
    /// whole-trace placement. Runs up to three passes so settling one component
    /// cleans the subtracted trace for any neighboring overlapped component.
    /// Returns the updated system, its score, and any displaced fits overridden
    /// by a bounded multiplet-shape escape so they remain in finalist review.
    #[allow(clippy::type_complexity)]
    pub(super) fn refine_coupled_components(
        &mut self,
        system: &System,
        score: f64,
        ppm: &[f64],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64, Vec<(System, f64)>)>> {
        if self.quantum.is_clustered() || system.couplings.is_empty() || self.data.is_empty() {
            return Ok(None);
        }
        let n_spins = system.spins.len();
        let comp_label = system.component_labels();
        let mut components: Vec<Vec<usize>> = Vec::new();
        for first in 0..n_spins {
            if comp_label[first] != first {
                continue;
            }
            let members: Vec<usize> = (0..n_spins).filter(|&i| comp_label[i] == first).collect();
            if !(MIN_SITES..=MAX_SITES).contains(&members.len()) {
                continue;
            }
            let eligible = members.iter().all(|&s| {
                let sp = &self.prior.spins[s];
                sp.count == 1 && free(sp) && self.shift_members(s).len() == 1
            });
            if eligible {
                components.push(members);
            }
        }
        if components.is_empty() {
            return Ok(None);
        }
        // Refine larger components first (e.g. a 5-spin ligand before a 4-spin
        // co-ligand) so the more constrained network anchors first.
        components.sort_by_key(|a| std::cmp::Reverse(a.len()));
        components.truncate(4);

        let mut current = system.clone();
        let mut current_score = score;
        let score_ceiling = score + 0.035;
        let mut any_improved = false;
        // Record `(component_sites, displaced_system, displaced_score)` so each
        // displaced alternative can be projected onto the final settled
        // background if another component improves in a later pass.
        let mut raw_displaced: Vec<(Vec<usize>, System, f64)> = Vec::new();

        for pass in 0..3 {
            let mut pass_improved = false;
            let mut big_shift_move = false;
            for comp in &components {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                if let Some((next, next_score, displaced)) = self.refine_one_component(
                    &current,
                    current_score,
                    score_ceiling,
                    comp,
                    ppm,
                    cancelled,
                )? {
                    if current
                        .spins
                        .iter()
                        .zip(&next.spins)
                        .any(|(a, b)| (a.ppm - b.ppm).abs() * self.mhz > 10.0)
                    {
                        big_shift_move = true;
                    }
                    let mut moved_sites = comp.clone();
                    for (i, (a, b)) in current.spins.iter().zip(&next.spins).enumerate() {
                        if (a.ppm - b.ppm).abs() > 1e-6 && !moved_sites.contains(&i) {
                            moved_sites.push(i);
                        }
                    }
                    for (sys, sc) in displaced {
                        raw_displaced.push((moved_sites.clone(), sys, sc));
                    }
                    current = next;
                    current_score = next_score;
                    pass_improved = true;
                    any_improved = true;
                }
            }
            if !pass_improved || (pass == 1 && !big_shift_move) {
                break;
            }
        }
        let mut all_displaced: Vec<(System, f64)> = Vec::with_capacity(raw_displaced.len());
        for (comp_sites, old_sys, old_sc) in raw_displaced {
            let mut synced = current.clone();
            for &s in &comp_sites {
                synced.spins[s].ppm = old_sys.spins[s].ppm;
            }
            for (dst, src) in synced.couplings.iter_mut().zip(&old_sys.couplings) {
                if comp_sites.contains(&dst.a) && comp_sites.contains(&dst.b) {
                    dst.hz = src.hz;
                }
            }
            all_displaced.push((synced, old_sc));
        }
        Ok(any_improved.then_some((current, current_score, all_displaced)))
    }

    #[allow(clippy::type_complexity)]
    fn refine_one_component(
        &mut self,
        current: &System,
        current_score: f64,
        score_ceiling: f64,
        comp: &[usize],
        ppm: &[f64],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Option<(System, f64, Vec<(System, f64)>)>> {
        let (_, global_scale) = self.evaluate(current)?;
        if global_scale <= 0.0 {
            return Ok(None);
        }
        let before_energy = self.energy(global_scale);
        let all_lines = self.quantum.lines(current, self.mhz)?;
        let (support, _) = self.line_support(&all_lines, global_scale, |i| self.data[i]);

        // Per-site local relative residual on the current full trace.
        let win_half = (22.0 / self.grid.hz).round().max(1.0) as usize;
        let n_pts = self.data.len();
        let (grid_start, grid_step) = (self.grid.start, self.grid.step);
        let site_window = |p: f64| -> Range<usize> {
            let c = ((p - grid_start) / grid_step)
                .round()
                .clamp(0.0, (n_pts - 1) as f64) as usize;
            c.saturating_sub(win_half)..(c + win_half + 1).min(n_pts)
        };
        let mut site_err = vec![0.0_f64; current.spins.len()];
        for (i, s) in current.spins.iter().enumerate() {
            let r = site_window(s.ppm);
            let (mut num, mut den) = (0.0, 0.0);
            for k in r {
                let res = self.data[k] - global_scale * self.model[k];
                num += res * res;
                den += self.data[k] * self.data[k];
            }
            site_err[i] = if den > 0.0 { (num / den).sqrt() } else { 1.0 };
        }

        // Compute component residual over union of its windows; skip already-good components.
        let mut comp_wins: Vec<Range<usize>> = comp
            .iter()
            .map(|&s| site_window(current.spins[s].ppm))
            .collect();
        merge_ranges(&mut comp_wins);
        let (mut c_num, mut c_den) = (0.0, 0.0);
        for r in &comp_wins {
            for k in r.clone() {
                let res = self.data[k] - global_scale * self.model[k];
                c_num += res * res;
                c_den += self.data[k] * self.data[k];
            }
        }
        let comp_err = if c_den > 0.0 {
            (c_num / c_den).sqrt()
        } else {
            1.0
        };
        let min_sup = comp.iter().map(|&s| support[s]).fold(1.0_f64, f64::min);
        let max_site_err = comp.iter().map(|&s| site_err[s]).fold(0.0_f64, f64::max);
        if comp_err < 0.085 && min_sup >= 0.85 && max_site_err < 0.22 {
            return Ok(None);
        }

        // Connected component labels across `current` so we can both subtract
        // cleanly-solved neighboring spin systems (even if one member sits next
        // to `comp`) and rank cross-component colliders by component support.
        let spin_comp = current.component_labels();
        let comp_mean_sup = |idx: usize| -> f64 {
            let lbl = spin_comp[idx];
            let (mut sum, mut cnt) = (0.0, 0usize);
            for (k, &l) in spin_comp.iter().enumerate() {
                if l == lbl {
                    sum += support[k];
                    cnt += 1;
                }
            }
            if cnt > 0 {
                sum / cnt as f64
            } else {
                support[idx]
            }
        };
        let comp_mean_err = |idx: usize| -> f64 {
            let lbl = spin_comp[idx];
            let (mut sum, mut cnt) = (0.0, 0usize);
            for (k, &l) in spin_comp.iter().enumerate() {
                if l == lbl {
                    sum += site_err[k];
                    cnt += 1;
                }
            }
            if cnt > 0 {
                sum / cnt as f64
            } else {
                site_err[idx]
            }
        };

        // Subtract ONLY well-fitted sites outside `comp` so dominant singlets
        // (Cp*, tBu, μ-H) and already-solved ligands vanish while misplaced
        // sites from other poorly-fitted components never carve fake holes.
        // Also subtract a member of an otherwise-clean neighboring component
        // whose site support is only mildly perturbed by overlap with `comp`.
        let bg_well_fitted = |s: usize| -> bool {
            if comp.contains(&s) {
                return false;
            }
            if support[s] >= 0.72 && site_err[s] < 0.35 {
                return true;
            }
            comp_mean_sup(s) >= 0.78
                && comp_mean_err(s) < 0.34
                && support[s] >= 0.65
                && site_err[s] < 0.42
        };
        let bg_lines: Vec<_> = all_lines
            .iter()
            .copied()
            .filter(|l| bg_well_fitted(l.spin))
            .collect();
        let mut bg_model = vec![0.0_f64; n_pts];
        self.grid.render_voigt(
            &bg_lines,
            current.linewidth_hz,
            &self.width_factors,
            self.gaussian_fraction,
            &mut bg_model,
        );
        let clean: Vec<f64> = self
            .data
            .iter()
            .zip(&bg_model)
            .map(|(&y, &b)| y - global_scale * b)
            .collect();

        // Recompute per-site support and local residual for `comp` on the
        // background-subtracted `clean` trace so a proton hiding on the skirt
        // of a tall singlet (e.g. Cp* or tBu) is immediately recognized as
        // unsupported/unsettled instead of masked by the singlet's energy.
        let comp_lines: Vec<_> = all_lines
            .iter()
            .copied()
            .filter(|l| comp.contains(&l.spin))
            .collect();
        let mut comp_model = vec![0.0_f64; n_pts];
        self.grid.render_voigt(
            &comp_lines,
            current.linewidth_hz,
            &self.width_factors,
            self.gaussian_fraction,
            &mut comp_model,
        );
        let mut clean_sup = vec![0.0_f64; comp.len()];
        let mut clean_tot = vec![0.0_f64; comp.len()];
        for l in &comp_lines {
            if let Some(li) = comp.iter().position(|&s| s == l.spin) {
                clean_tot[li] += l.intensity;
                let x = ((l.ppm - grid_start) / grid_step).round();
                if x >= 0.0 && x < n_pts as f64 {
                    let k = x as usize;
                    let sig = global_scale * comp_model[k];
                    if sig > 0.0 {
                        clean_sup[li] += l.intensity * (clean[k] / sig).clamp(0.0, 1.0);
                    }
                }
            }
        }
        for (v, &t) in clean_sup.iter_mut().zip(&clean_tot) {
            if t > 0.0 {
                *v /= t;
            }
        }
        let mut clean_site_err = vec![0.0_f64; comp.len()];
        for (li, &s) in comp.iter().enumerate() {
            let r = site_window(current.spins[s].ppm);
            let (mut num, mut den) = (0.0, 0.0);
            for k in r {
                let res = clean[k] - global_scale * comp_model[k];
                num += res * res;
                den += clean[k] * clean[k] + (global_scale * comp_model[k]).powi(2);
            }
            clean_site_err[li] = if den > 0.0 {
                (2.0 * num / den).sqrt()
            } else {
                1.0
            };
        }

        // Discover clean multiplet regions (now unmasked beside tall singlets!).
        let clean_regions = regions::discover(ppm, &clean, self.mhz);
        let comp_width = {
            let mut ws: Vec<f64> = clean_regions
                .iter()
                .filter(|r| {
                    comp.iter()
                        .any(|&s| (r.center - current.spins[s].ppm).abs() * self.mhz <= 16.0)
                })
                .map(|r| r.width)
                .collect();
            if ws.is_empty() {
                current.linewidth_hz
            } else {
                ws.sort_by(f64::total_cmp);
                let med = ws[ws.len() / 2];
                let lo = (0.55 * current.linewidth_hz).max(1.2 * self.grid.hz);
                let hi = (2.5 * current.linewidth_hz)
                    .min(4.5_f64.max(current.linewidth_hz))
                    .max(lo);
                med.clamp(lo, hi)
            }
        };

        // Build component sub-system and locate its coordinate bounds.
        let mut local_idx = vec![usize::MAX; current.spins.len()];
        let mut sub_spins = Vec::with_capacity(comp.len());
        let mut shift_coords = Vec::with_capacity(comp.len());
        for (li, &s) in comp.iter().enumerate() {
            local_idx[s] = li;
            sub_spins.push(current.spins[s].clone());
            let coord = self
                .coordinates
                .iter()
                .find(|c| matches!(c.parameter, Parameter::Shift(i) if i == s))
                .copied()
                .unwrap_or_else(|| {
                    Coordinate::new(
                        Parameter::Shift(s),
                        self.prior.spins[s].ppm,
                        3.5 * self.prior.spins[s].sigma_ppm,
                        0.0,
                    )
                });
            shift_coords.push((coord.center, coord.lo, coord.hi, coord.penalty));
        }
        let mut sub_couplings = Vec::new();
        let mut global_edges = Vec::new();
        let mut edge_coords = Vec::new();
        for (k, j) in current.couplings.iter().enumerate() {
            let (la, lb) = (local_idx[j.a], local_idx[j.b]);
            if la != usize::MAX && lb != usize::MAX {
                let sub_k = sub_couplings.len();
                sub_couplings.push(Coupling {
                    a: la,
                    b: lb,
                    hz: j.hz,
                    sigma_hz: j.sigma_hz,
                });
                global_edges.push(k);
                if let Some(c) = self
                    .coordinates
                    .iter()
                    .find(|c| matches!(c.parameter, Parameter::Coupling(idx) if idx == k))
                {
                    edge_coords.push((sub_k, c.center, c.lo, c.hi, c.penalty));
                }
            }
        }
        if edge_coords.is_empty() {
            return Ok(None);
        }
        let mut sub_karplus: Vec<(usize, usize)> = Vec::new();
        for &(ga, gb) in &self.karplus_pairs {
            let ea = edge_coords
                .iter()
                .position(|&(sk, _, _, _, _)| global_edges[sk] == ga);
            let eb = edge_coords
                .iter()
                .position(|&(sk, _, _, _, _)| global_edges[sk] == gb);
            if let (Some(a), Some(b)) = (ea, eb) {
                sub_karplus.push((a, b));
            }
        }
        let sub_sys = System {
            spins: sub_spins,
            couplings: sub_couplings,
            linewidth_hz: comp_width,
        };
        if Hamiltonian::new(&sub_sys, true).is_err() {
            return Ok(None);
        }

        let one_h_area = (global_scale / self.grid.hz).max(1e-12);

        // Collect candidate shift targets inside the union of `comp`'s prior bands:
        // (ppm, is_multiplet_region, area_h)
        let has_upfield = comp
            .iter()
            .any(|&s| (-0.5..=0.35).contains(&self.prior.spins[s].ppm));
        let in_comp_band = |p: f64| -> bool {
            (has_upfield || p.abs() >= 0.08)
                && comp.iter().any(|&s| {
                    let sp = &self.prior.spins[s];
                    (p - sp.ppm).abs() <= 3.5 * sp.sigma_ppm
                })
        };
        // Identify tall well-fitted background singlets (e.g. CH3/tBu/Cp*) so
        // tiny bipolar subtraction artifacts directly on top of them are never
        // mistaken for real multiplet targets.
        let tall_bg: Vec<(f64, f64)> = (0..current.spins.len())
            .filter(|&s| bg_well_fitted(s) && current.spins[s].nuclei() >= 3)
            .map(|s| {
                let p = current.spins[s].ppm;
                let w = site_window(p);
                let apex = self.data[w].iter().copied().fold(0.0_f64, f64::max);
                (p, apex)
            })
            .collect();
        let is_bg_ghost = |p: f64| -> bool {
            let k = self.grid.index(p).round().clamp(0.0, (n_pts - 1) as f64) as usize;
            let lo = k.saturating_sub((4.0 / self.grid.hz).round().max(1.0) as usize);
            let hi = (k + (4.0 / self.grid.hz).round().max(1.0) as usize + 1).min(n_pts);
            let local_clean = clean[lo..hi].iter().copied().fold(0.0_f64, f64::max);
            let radius_hz = (5.0 * current.linewidth_hz).max(12.0);
            tall_bg.iter().any(|&(bp, apex)| {
                (bp - p).abs() * self.mhz <= radius_hz && local_clean < 0.18 * apex
            })
        };

        let mut targets: Vec<(f64, bool, f64, f64, f64)> = Vec::new();
        for r in &clean_regions {
            if !in_comp_band(r.center) || is_bg_ghost(r.center) {
                continue;
            }
            let win = site_window(r.center);
            let area_h = clean[win].iter().map(|&v| v.max(0.0)).sum::<f64>() / one_h_area;
            if area_h >= 0.35 {
                let max_h = r.peaks.iter().map(|p| p.1).fold(0.0_f64, f64::max);
                let major_peaks = r.peaks.iter().filter(|p| p.1 >= 0.15 * max_h).count();
                let p_lo = r.peaks.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
                let p_hi = r
                    .peaks
                    .iter()
                    .map(|p| p.0)
                    .fold(f64::NEG_INFINITY, f64::max);
                targets.push((r.center, major_peaks >= 2, area_h, p_lo, p_hi));
            }
        }
        // Also scan smoothed positive residual of `clean - scale * comp_model`
        // to find unexplained peaks or overlapped envelopes (e.g. H2 hiding on H4e).
        let box_half = (8.0 / self.grid.hz).round().max(1.0) as usize;
        let min_sep = (14.0 / self.grid.hz).round().max(1.0) as usize;
        let mut prefix = vec![0.0_f64; n_pts + 1];
        for k in 0..n_pts {
            let pos = (clean[k] - global_scale * comp_model[k]).max(0.0);
            prefix[k + 1] = prefix[k] + pos;
        }
        let scan_stride = (2.0 / self.grid.hz).round().max(1.0) as usize;
        let mut res_peaks: Vec<(usize, f64)> = (0..n_pts)
            .step_by(scan_stride)
            .filter_map(|k| {
                let p = ppm[k];
                if !in_comp_band(p) || is_bg_ghost(p) {
                    return None;
                }
                let lo = k.saturating_sub(box_half);
                let hi = (k + box_half + 1).min(n_pts);
                let area_h = (prefix[hi] - prefix[lo]) / one_h_area;
                (area_h >= 0.35).then_some((k, area_h))
            })
            .collect();
        res_peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
        let mut chosen_res: Vec<usize> = Vec::new();
        for (k, area_h) in res_peaks {
            if chosen_res.iter().all(|&prev| prev.abs_diff(k) >= min_sep) {
                chosen_res.push(k);
                let p = ppm[k];
                if targets
                    .iter()
                    .all(|&(tp, _, _, _, _)| (tp - p).abs() * self.mhz >= 8.0)
                {
                    let lo = k.saturating_sub(box_half);
                    let hi = (k + box_half + 1).min(n_pts);
                    let local_max = clean[lo..hi].iter().copied().fold(0.0_f64, f64::max);
                    let mut n_max = 0usize;
                    for j in (lo + 1)..hi.saturating_sub(1) {
                        if clean[j] > 0.25 * local_max
                            && clean[j] > clean[j - 1]
                            && clean[j] >= clean[j + 1]
                        {
                            n_max += 1;
                        }
                    }
                    let half_ppm = 10.0 / self.mhz;
                    targets.push((p, n_max >= 2, area_h, p - half_ppm, p + half_ppm));
                }
                if chosen_res.len() >= 12 {
                    break;
                }
            }
        }

        // Build candidate shift arrangements:
        // 0. Current shifts
        // 1. Pairwise shift swaps inside `comp`
        // 2. Single-site relocation of ANY unsettled site onto unexplained/overlapped targets
        // 3. Multiplet-first joint placement when >= 2 sites are unsettled
        let base_shifts: Vec<f64> = comp.iter().map(|&s| current.spins[s].ppm).collect();
        let unsettled: Vec<usize> = (0..comp.len())
            .filter(|&li| {
                let s = comp[li];
                site_err[s] >= 0.25
                    || support[s] < 0.80
                    || clean_site_err[li] >= 0.30
                    || clean_sup[li] < 0.78
            })
            .collect();

        let mut shift_starts: Vec<Vec<f64>> = vec![base_shifts.clone()];

        if !unsettled.is_empty() {
            let mut swaps: Vec<(f64, Vec<f64>)> = Vec::new();
            for a in 0..comp.len() {
                for b in 0..a {
                    let (pa, pb) = (base_shifts[a], base_shifts[b]);
                    let close_overlap = (pa - pb).abs() * self.mhz <= 24.0;
                    if !close_overlap && !unsettled.contains(&a) && !unsettled.contains(&b) {
                        continue;
                    }
                    if (pa - pb).abs() * self.mhz < 2.0 {
                        continue;
                    }
                    if pb < shift_coords[a].1
                        || pb > shift_coords[a].2
                        || pa < shift_coords[b].1
                        || pa > shift_coords[b].2
                    {
                        continue;
                    }
                    let mut cand = base_shifts.clone();
                    cand[a] = pb;
                    cand[b] = pa;
                    let pen = shift_coords[a].3 * (pb - shift_coords[a].0).powi(2)
                        + shift_coords[b].3 * (pa - shift_coords[b].0).powi(2);
                    swaps.push((if close_overlap { pen - 1.0 } else { pen }, cand));
                }
            }
            swaps.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (_, cand) in swaps.into_iter().take(2) {
                push_distinct_shifts(&mut shift_starts, cand, self.mhz);
            }
        }

        let on_true_multiplet = |p: f64| -> bool {
            targets.iter().any(|&(tp, is_mult, _, p_lo, p_hi)| {
                is_mult
                    && ((tp - p).abs() * self.mhz <= 14.0
                        || (p >= p_lo - 6.0 / self.mhz && p <= p_hi + 6.0 / self.mhz))
            })
        };

        // Joint multiplet placement BEFORE single-site relocations so it is
        // never crowded out by truncation when >= 2 sites are misplaced.
        let mut misplaced_starts: Vec<usize> = Vec::new();
        if unsettled.len() >= 2 {
            let mult_targets: Vec<(f64, f64, f64, f64)> = targets
                .iter()
                .filter(|&&(_, is_mult, _, _, _)| is_mult)
                .map(|&(p, _, area_h, p_lo, p_hi)| (p, area_h, p_lo, p_hi))
                .collect();
            if !mult_targets.is_empty() {
                // First try placing only genuinely misplaced sites (off any true
                // multiplet, weak clean support, or collapsed couplings) while
                // keeping already-anchored multiplet sites fixed.
                let misplaced: Vec<usize> = unsettled
                    .iter()
                    .copied()
                    .filter(|&li| {
                        let collapsed = edge_coords.iter().any(|&(ek, ec, _, _, _)| {
                            let c = &sub_sys.couplings[ek];
                            (c.a == li || c.b == li) && ec.abs() >= 3.0
                        }) && edge_coords.iter().all(|&(ek, _, _, _, _)| {
                            let c = &sub_sys.couplings[ek];
                            (c.a != li && c.b != li) || c.hz.abs() < 1.0
                        });
                        clean_sup[li] < 0.72 || !on_true_multiplet(base_shifts[li]) || collapsed
                    })
                    .collect();
                if misplaced.len() >= 2
                    && misplaced.len() < unsettled.len()
                    && let Some(placed) = place_unsettled_on_multiplets(
                        &base_shifts,
                        &misplaced,
                        &mult_targets,
                        &shift_coords,
                        comp,
                        self.prior,
                        self.mhz,
                    )
                {
                    let before_len = shift_starts.len();
                    push_distinct_shifts(&mut shift_starts, placed.clone(), self.mhz);
                    if shift_starts.len() > before_len {
                        misplaced_starts.push(before_len);
                    }
                    // Also test swapping any close-overlapped pair placed in
                    // the same multi-proton envelope.
                    'mis_swap: for a in 0..comp.len() {
                        for b in 0..a {
                            let d = (placed[a] - placed[b]).abs() * self.mhz;
                            if (3.5..=25.0).contains(&d)
                                && (misplaced.contains(&a) || misplaced.contains(&b))
                                && placed[b] >= shift_coords[a].1
                                && placed[b] <= shift_coords[a].2
                                && placed[a] >= shift_coords[b].1
                                && placed[a] <= shift_coords[b].2
                            {
                                let mut sw = placed.clone();
                                sw.swap(a, b);
                                let bl = shift_starts.len();
                                push_distinct_shifts(&mut shift_starts, sw, self.mhz);
                                if shift_starts.len() > bl {
                                    misplaced_starts.push(bl);
                                }
                                break 'mis_swap;
                            }
                        }
                    }
                }
                if mult_targets.len() >= 2
                    && let Some(placed) = place_unsettled_on_multiplets(
                        &base_shifts,
                        &unsettled,
                        &mult_targets,
                        &shift_coords,
                        comp,
                        self.prior,
                        self.mhz,
                    )
                {
                    push_distinct_shifts(&mut shift_starts, placed.clone(), self.mhz);
                    // When two sites land in the same wide envelope (e.g. a 2H
                    // overlapped multiplet), also seed their swapped order so
                    // topology asymmetry (different coupling degrees) picks the
                    // true assignment.
                    'un_swap: for a in 0..comp.len() {
                        for b in 0..a {
                            let d = (placed[a] - placed[b]).abs() * self.mhz;
                            if (3.5..=25.0).contains(&d)
                                && (unsettled.contains(&a) || unsettled.contains(&b))
                                && placed[b] >= shift_coords[a].1
                                && placed[b] <= shift_coords[a].2
                                && placed[a] >= shift_coords[b].1
                                && placed[a] <= shift_coords[b].2
                            {
                                let mut sw = placed.clone();
                                sw.swap(a, b);
                                push_distinct_shifts(&mut shift_starts, sw, self.mhz);
                                break 'un_swap;
                            }
                        }
                    }
                    // For a 4-spin component (e.g. static η²-alkene with two
                    // geminal pairs), also seed the two alternative geminal
                    // pairings on the same four multiplet centers.
                    if comp.len() == 4 {
                        let mut p1 = placed.clone();
                        p1.swap(1, 2);
                        if p1
                            .iter()
                            .enumerate()
                            .all(|(i, &v)| v >= shift_coords[i].1 && v <= shift_coords[i].2)
                        {
                            push_distinct_shifts(&mut shift_starts, p1, self.mhz);
                        }
                        let mut p2 = placed;
                        p2.swap(1, 3);
                        if p2
                            .iter()
                            .enumerate()
                            .all(|(i, &v)| v >= shift_coords[i].1 && v <= shift_coords[i].2)
                        {
                            push_distinct_shifts(&mut shift_starts, p2, self.mhz);
                        }
                    }
                }
            }
        }

        // Consider relocating ANY unsettled site onto any unexplained/overlapped
        // target so a poorly-placed proton can join an overlapped partner (e.g.
        // a 2H envelope where one proton was already placed and the other got
        // trapped on an impurity peak). Keep the top relocation per unsettled
        // site so one site cannot crowd out another.
        if !unsettled.is_empty() {
            let mut per_site: Vec<Vec<(f64, Vec<f64>)>> = Vec::new();
            let mut all_relocs: Vec<(f64, Vec<f64>)> = Vec::new();
            for &u in &unsettled {
                let u_win = site_window(base_shifts[u]);
                let u_area_h = clean[u_win].iter().map(|&v| v.max(0.0)).sum::<f64>() / one_h_area;
                let source_bonus = if !on_true_multiplet(base_shifts[u]) || u_area_h < 1.35 {
                    0.6
                } else {
                    -0.8
                };
                let mut site_relocs: Vec<(f64, Vec<f64>)> = Vec::new();
                for &(tp, is_mult, area_h, _, _) in &targets {
                    if tp < shift_coords[u].1
                        || tp > shift_coords[u].2
                        || (tp - base_shifts[u]).abs() * self.mhz < 10.0
                    {
                        continue;
                    }
                    let k = self.grid.index(tp).round().clamp(0.0, (n_pts - 1) as f64) as usize;
                    let lo = k.saturating_sub(box_half);
                    let hi = (k + box_half + 1).min(n_pts);
                    let free_h = (prefix[hi] - prefix[lo]) / one_h_area;
                    if free_h < 0.35 && area_h < 1.4 {
                        continue;
                    }
                    let mut cand = base_shifts.clone();
                    // Avoid starting dead-degenerate on top of an already-present
                    // partner in `comp` (e.g. joining a 2H overlapped multiplet).
                    let mut placed_p = tp;
                    if (0..comp.len())
                        .any(|k| k != u && (base_shifts[k] - tp).abs() * self.mhz < 5.0)
                    {
                        let dir = if shift_coords[u].0 >= tp { 1.0 } else { -1.0 };
                        placed_p =
                            (tp + dir * 7.0 / self.mhz).clamp(shift_coords[u].1, shift_coords[u].2);
                    }
                    cand[u] = placed_p;
                    let prior_d =
                        ((tp - shift_coords[u].0) / self.prior.spins[comp[u]].sigma_ppm).powi(2);
                    let bonus = if is_mult { 0.8 } else { 0.0 };
                    let rank = source_bonus + free_h.min(1.2) + bonus - 0.10 * prior_d;
                    site_relocs.push((rank, cand.clone()));
                    all_relocs.push((rank, cand));
                }
                site_relocs.sort_by(|a, b| b.0.total_cmp(&a.0));
                if !site_relocs.is_empty() {
                    per_site.push(site_relocs);
                }
            }
            per_site.sort_by(|a, b| b[0].0.total_cmp(&a[0].0));
            for list in per_site.into_iter().take(4) {
                push_distinct_shifts(&mut shift_starts, list[0].1.clone(), self.mhz);
            }
            all_relocs.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, cand) in all_relocs.into_iter().take(3) {
                push_distinct_shifts(&mut shift_starts, cand, self.mhz);
            }
        }

        shift_starts.truncate(10);

        // Run deterministic multi-attribution polish AND coarse-to-fine exact-
        // Hamiltonian Differential Evolution for each shift start on its
        // compact downsampled local patches. Collect finalists per shift start
        // (never comparing PatchEval costs across different patch windows!).
        let stride = (0.25 / self.grid.hz).round().max(1.0) as usize;
        // (start_idx, is_small_unread, shifts, couplings)
        let mut finalists: Vec<(usize, bool, Vec<f64>, Vec<f64>)> = Vec::new();
        let cur_js = current_couplings(&sub_sys, &edge_coords);
        // For a single coupled system, probe every resolvable reversal
        // allowed by the bounds, including a reflection clipped at a bound.
        // With competing networks, require a comparable magnitude and keep
        // paired vicinal couplings on the Karplus branch.
        let isolated = global_edges.len() == current.couplings.len();
        let center_js: Vec<_> = edge_coords.iter().map(|c| c.1).collect();
        let mut reversals = Vec::new();
        if (3..=5).contains(&comp.len()) {
            for (i, &(_, center, lo, hi, _)) in edge_coords.iter().enumerate() {
                let opposite = (-center).clamp(lo, hi);
                let threshold = if isolated {
                    0.5 * current.linewidth_hz
                } else {
                    if sub_karplus.iter().any(|&(a, b)| a == i || b == i) {
                        continue;
                    }
                    current.linewidth_hz.max(0.5 * center.abs())
                };
                if opposite * center.signum() <= -threshold {
                    let mut trial = center_js.clone();
                    trial[i] = opposite;
                    reversals.push((i, trial));
                }
            }
        }
        let sign_uncertain = !reversals.is_empty();
        for (start_idx, start_shifts) in shift_starts.iter().enumerate() {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let mut patch_ranges: Vec<Range<usize>> = start_shifts
                .iter()
                .map(|&p| {
                    let c = self.grid.index(p).round().clamp(0.0, (n_pts - 1) as f64) as usize;
                    let half = (28.0 / self.grid.hz).round().max(1.0) as usize;
                    c.saturating_sub(half)..(c + half + 1).min(n_pts)
                })
                .collect();
            merge_ranges(&mut patch_ranges);
            let mut idx: Vec<usize> = Vec::new();
            for r in &patch_ranges {
                for k in r.clone().step_by(stride) {
                    idx.push(k);
                }
            }
            if idx.len() < 8 {
                continue;
            }
            let patch_clean: Vec<f64> = idx.iter().map(|&k| clean[k]).collect();
            let patch_max = patch_clean
                .iter()
                .copied()
                .fold(0.0_f64, f64::max)
                .max(1e-6);
            let mut eval = PatchEval {
                quantum: Hamiltonian::new(&sub_sys, true)?,
                base: sub_sys.clone(),
                edge_coords: edge_coords.clone(),
                shift_coords: shift_coords.clone(),
                grid: Grid {
                    start: self.grid.start,
                    step: self.grid.step,
                    hz: self.grid.hz,
                },
                idx,
                clean: patch_clean,
                global_scale,
                mhz: self.mhz,
                gaussian_fraction: self.gaussian_fraction,
                buf: Vec::new(),
                karplus_pairs: sub_karplus.clone(),
                huber: (0.45 * patch_max).max(1e-4),
            };
            eval.buf.resize(eval.idx.len(), 0.0);

            let mut read_seeds = read_component_attributions(
                comp,
                start_shifts,
                &sub_sys,
                &edge_coords,
                &clean_regions,
                self.mhz,
            );
            // Also seed geminal-vicinal triangle magnitude exchanges: when a
            // negative geminal edge (u-v) and two positive vicinal edges (u-w,
            // v-w) form a triangle, swapping |J_uv| with avg(|J_uw|, |J_vw|)
            // escapes the classic first-order CH2-CH attribution tie.
            for (ei, &(ek, ec, elo, ehi, _)) in edge_coords.iter().enumerate() {
                if ec >= 0.0 {
                    continue;
                }
                let (u, v) = (sub_sys.couplings[ek].a, sub_sys.couplings[ek].b);
                for w in 0..comp.len() {
                    if w == u || w == v {
                        continue;
                    }
                    let e_uw = edge_coords.iter().position(|&(k, c, _, _, _)| {
                        c > 0.0
                            && ((sub_sys.couplings[k].a == u && sub_sys.couplings[k].b == w)
                                || (sub_sys.couplings[k].a == w && sub_sys.couplings[k].b == u))
                    });
                    let e_vw = edge_coords.iter().position(|&(k, c, _, _, _)| {
                        c > 0.0
                            && ((sub_sys.couplings[k].a == v && sub_sys.couplings[k].b == w)
                                || (sub_sys.couplings[k].a == w && sub_sys.couplings[k].b == v))
                    });
                    if let (Some(a), Some(b)) = (e_uw, e_vw) {
                        let mut swapped = cur_js.clone();
                        let g_mag = cur_js[ei].abs();
                        let v_mag = 0.5 * (cur_js[a].abs() + cur_js[b].abs());
                        let new_g = (-v_mag).clamp(elo, ehi);
                        let new_a = g_mag.clamp(edge_coords[a].2, edge_coords[a].3);
                        let new_b = g_mag.clamp(edge_coords[b].2, edge_coords[b].3);
                        swapped[ei] = new_g;
                        swapped[a] = new_a;
                        swapped[b] = new_b;
                        read_seeds.push(swapped);
                    }
                }
            }
            // Also seed 4-cycle vicinal cross-swaps (e.g. CH₂–CH₂ where two
            // protons on one carbon couple to two protons on an adjacent carbon)
            // so swapped vicinal attributions escape first-order local minima.
            let find_pos_edge = |u: usize, v: usize| -> Option<usize> {
                edge_coords.iter().position(|&(k, c, _, _, _)| {
                    c > 0.0
                        && ((sub_sys.couplings[k].a == u && sub_sys.couplings[k].b == v)
                            || (sub_sys.couplings[k].a == v && sub_sys.couplings[k].b == u))
                })
            };
            let push_seed = |seeds: &mut Vec<Vec<f64>>, cand: Vec<f64>| {
                if seeds.len() < 24
                    && seeds
                        .iter()
                        .all(|old| old.iter().zip(&cand).any(|(a, b)| (a - b).abs() > 0.6))
                {
                    seeds.push(cand);
                }
            };
            let neg_pairs: Vec<(usize, usize)> = edge_coords
                .iter()
                .filter(|&&(_, c, _, _, _)| c < 0.0)
                .map(|&(k, _, _, _, _)| (sub_sys.couplings[k].a, sub_sys.couplings[k].b))
                .collect();
            for p_a in 0..neg_pairs.len() {
                for p_b in (p_a + 1)..neg_pairs.len() {
                    let (u0, u1) = neg_pairs[p_a];
                    let (v0, v1) = neg_pairs[p_b];
                    if u0 == v0 || u0 == v1 || u1 == v0 || u1 == v1 {
                        continue;
                    }
                    let (Some(e00), Some(e01), Some(e10), Some(e11)) = (
                        find_pos_edge(u0, v0),
                        find_pos_edge(u0, v1),
                        find_pos_edge(u1, v0),
                        find_pos_edge(u1, v1),
                    ) else {
                        continue;
                    };
                    let clamp_edge =
                        |ei: usize, val: f64| val.clamp(edge_coords[ei].2, edge_coords[ei].3);
                    // 1. Exchange both ends (v0 <-> v1)
                    let mut s1 = cur_js.clone();
                    s1[e00] = clamp_edge(e00, cur_js[e01]);
                    s1[e01] = clamp_edge(e01, cur_js[e00]);
                    s1[e10] = clamp_edge(e10, cur_js[e11]);
                    s1[e11] = clamp_edge(e11, cur_js[e10]);
                    push_seed(&mut read_seeds, s1);
                    // 2. Flip one end's vicinal pair and lift the opposite small edge to match
                    for (a, b, c, d) in [
                        (e00, e01, e10, e11),
                        (e10, e11, e00, e01),
                        (e00, e10, e01, e11),
                        (e01, e11, e00, e10),
                    ] {
                        let mut s2 = cur_js.clone();
                        s2[a] = clamp_edge(a, cur_js[b]);
                        s2[b] = clamp_edge(b, cur_js[a]);
                        push_seed(&mut read_seeds, s2.clone());
                        let large = cur_js[a].max(cur_js[b]).max(cur_js[c]).max(cur_js[d]);
                        if cur_js[d] < large - 2.5 {
                            s2[d] = clamp_edge(d, large);
                            push_seed(&mut read_seeds, s2);
                        }
                    }
                }
            }
            if start_idx < 4 {
                for (i, trial) in &reversals {
                    push_seed(&mut read_seeds, trial.clone());
                    let mut flipped = cur_js.clone();
                    flipped[*i] = trial[*i];
                    push_seed(&mut read_seeds, flipped);
                }
            }
            if start_idx == 0 && sign_uncertain {
                let sharp = eval.clean.clone();
                let cap = eval.huber;
                let mut smooth = Vec::new();
                // Estimate a center and a separation for each single or
                // two-site band. Subtract moments of the rendered model in
                // the very same finite interval to remove the current
                // broadening and the tails of the neighboring splittings.
                let mut estimated = start_shifts.clone();
                // Use the whole rendered patch for the moments. The tighter
                // scoring window can clip outer lines of a collapsed pair.
                for span in &patch_ranges {
                    let mut band: Vec<_> = (0..comp.len())
                        .filter(|&i| {
                            span.contains(&(self.grid.index(start_shifts[i]).round() as usize))
                        })
                        .collect();
                    if !(1..=2).contains(&band.len()) {
                        continue;
                    }
                    band.sort_by(|&i, &j| start_shifts[i].total_cmp(&start_shifts[j]));
                    let center =
                        band.iter().map(|&i| start_shifts[i]).sum::<f64>() / band.len() as f64;
                    let stats = |y: &[f64]| {
                        let (mut area, mut m, mut v) = (0., 0., 0.);
                        for k in span.clone() {
                            let x = (grid_start - center + k as f64 * grid_step) * self.mhz;
                            area += y[k];
                            m += y[k] * x;
                            v += y[k] * x * x;
                        }
                        if area <= 0. {
                            return None;
                        }
                        m /= area;
                        Some((area, m, v / area - m * m))
                    };
                    let Some((a, u, v)) = stats(&clean) else {
                        continue;
                    };
                    let Some((b, x, y)) = stats(&comp_model) else {
                        continue;
                    };
                    if !(0.65..1.35).contains(&(a / (b * global_scale))) {
                        continue;
                    }
                    let old_half = (center - start_shifts[band[0]]) * self.mhz;
                    let half = if band.len() == 1 {
                        0.
                    } else {
                        let vv = old_half * old_half + v - y;
                        if vv <= 0. {
                            continue;
                        }
                        vv.sqrt()
                    };
                    // For a pair the centroid and half-separation are independent
                    // moment corrections. Apply them together, or neither.
                    let delta = u - x;
                    if delta.abs().max((half - old_half).abs()) >= 10. {
                        continue;
                    }
                    let proposed = [delta - half, delta + half].map(|d| center + d / self.mhz);
                    if band
                        .iter()
                        .zip(proposed)
                        .all(|(&i, p)| (shift_coords[i].1..=shift_coords[i].2).contains(&p))
                    {
                        for (&i, p) in band.iter().zip(proposed) {
                            estimated[i] = p;
                        }
                    }
                }
                let mut orders = vec![estimated];
                for a in 0..comp.len() {
                    for b in 0..a {
                        if (start_shifts[a] - start_shifts[b]).abs() * self.mhz > 36. {
                            continue;
                        }
                        let n = if comp.len() == 3 { orders.len() } else { 1 };
                        for k in 0..n {
                            let mut swapped = orders[k].clone();
                            swapped.swap(a, b);
                            if [a, b].into_iter().all(|i| {
                                (shift_coords[i].1..=shift_coords[i].2).contains(&swapped[i])
                            }) && !orders.contains(&swapped)
                            {
                                orders.push(swapped);
                            }
                        }
                    }
                }
                for sh in &orders {
                    smooth.push((sh.clone(), center_js.clone()));
                    for (_, js) in &reversals {
                        smooth.push((sh.clone(), js.clone()));
                    }
                }
                // Blur both the measured patch and model, then approach
                // the original resolution. Lorentzian FWHMs add.
                for extra in [4.5, 1.6, 0.] {
                    if extra == 0. {
                        eval.clean.clone_from(&sharp);
                        eval.huber = cap;
                    } else {
                        let half = extra / (2. * self.grid.hz);
                        let radius = (16. * half).ceil() as usize;
                        let amp = stride as f64 / (std::f64::consts::PI * half);
                        for (p, &idx) in eval.idx.iter().enumerate() {
                            let left = eval
                                .idx
                                .partition_point(|&q| q < idx.saturating_sub(radius));
                            let right = eval.idx.partition_point(|&q| q <= idx + radius);
                            eval.clean[p] = (left..right)
                                .map(|q| {
                                    let u = (idx as f64 - eval.idx[q] as f64) / half;
                                    amp * sharp[q] / (1. + u * u)
                                })
                                .sum();
                        }
                        eval.huber =
                            (0.45 * eval.clean.iter().copied().fold(0., f64::max)).max(1e-4);
                    }
                    for (sh, js) in &mut smooth {
                        if cancelled() {
                            return Err("Fit cancelled".into());
                        }
                        polish_on_patch(
                            &mut eval,
                            sh,
                            js,
                            current.linewidth_hz + extra,
                            12. / self.mhz,
                            false,
                        );
                    }
                }
                for (sh, js) in smooth {
                    finalists.push((start_idx, false, sh, js));
                }
            }
            // Deterministically polish every consistent multiplet attribution
            // on the compact exact patch. Use wide J steps at `comp_width` so
            // unread overlapped couplings can move freely, and on the incumbent
            // shifts also keep a gentle polish at `current.linewidth_hz` for the
            // top attribution seeds so already-accurate splittings stay locked.
            let mut attr_results: Vec<(f64, Vec<f64>, Vec<f64>)> = Vec::new();
            let mut best_small_unread: Option<(f64, Vec<f64>, Vec<f64>)> = None;
            let is_misplaced_start = misplaced_starts.contains(&start_idx);
            for (ri, rjs) in read_seeds.iter().enumerate() {
                if cancelled() {
                    return Err("Fit cancelled".into());
                }
                let mut sh = start_shifts.clone();
                let mut js = rjs.clone();
                let c = polish_on_patch(
                    &mut eval,
                    &mut sh,
                    &mut js,
                    comp_width,
                    28.0 / self.mhz,
                    false,
                );
                attr_results.push((c, sh, js));
                if (start_idx == 0 || is_misplaced_start) && ri < 4 {
                    let sh_half = if is_misplaced_start {
                        36.0 / self.mhz
                    } else {
                        28.0 / self.mhz
                    };
                    let mut sh_g = start_shifts.clone();
                    let mut js_g = rjs.clone();
                    let c_g = polish_on_patch(
                        &mut eval,
                        &mut sh_g,
                        &mut js_g,
                        current.linewidth_hz,
                        sh_half,
                        true,
                    );
                    attr_results.push((c_g, sh_g, js_g));
                    // Also test a small-J variant for any unread edge (still at
                    // its prior center) and track it separately so an
                    // unsubtracted neighbor on `PatchEval` cannot rank wide-J
                    // stretching ahead of a true narrow Karplus ~90° coupling.
                    if is_misplaced_start {
                        let mut js_sm = rjs.clone();
                        let mut changed = false;
                        for (ei, &(_, center, jlo, jhi, _)) in edge_coords.iter().enumerate() {
                            if (js_sm[ei] - center).abs() < 1e-6
                                && center.abs() > 3.0
                                && jlo <= 1.0
                                && jhi >= 1.0
                            {
                                js_sm[ei] = 1.0;
                                changed = true;
                            }
                        }
                        if changed {
                            let mut sh_sm = start_shifts.clone();
                            let c_sm = polish_on_patch(
                                &mut eval,
                                &mut sh_sm,
                                &mut js_sm,
                                current.linewidth_hz,
                                sh_half,
                                true,
                            );
                            if best_small_unread
                                .as_ref()
                                .is_none_or(|(bc, _, _)| c_sm < *bc)
                            {
                                best_small_unread = Some((c_sm, sh_sm, js_sm));
                            }
                        }
                    }
                }
            }
            if let Some((_, sh_sm, js_sm)) = best_small_unread {
                finalists.push((start_idx, true, sh_sm, js_sm));
            }
            attr_results.sort_by(|a, b| a.0.total_cmp(&b.0));
            let attr_keep = if start_idx == 0 {
                6
            } else if is_misplaced_start {
                4
            } else {
                1
            };
            let mut kept_attr: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
            for (_, sh, js) in attr_results {
                let distinct = kept_attr.iter().all(|(osh, ojs)| {
                    osh.iter()
                        .zip(&sh)
                        .any(|(a, b)| (a - b).abs() * self.mhz > 4.0)
                        || ojs.iter().zip(&js).any(|(a, b)| (a - b).abs() > 1.2)
                });
                if distinct {
                    kept_attr.push((sh.clone(), js.clone()));
                    finalists.push((start_idx, false, sh, js));
                    if kept_attr.len() >= attr_keep {
                        break;
                    }
                }
            }
            let (_best_cost, best_sh, best_j) = run_component_de(
                &mut eval,
                start_shifts,
                &cur_js,
                &read_seeds,
                comp_width,
                start_idx as u64,
                cancelled,
            )?;
            finalists.push((start_idx, false, best_sh, best_j));
        }

        if finalists.is_empty() {
            return Ok(None);
        }

        // Screen ALL distinct finalists directly on the exact full-trace
        // objective (eliminating cross-patch denominator bias!), then refine
        // the top finalists plus the best moved-shift candidate.
        let mut seen: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
        // (eval_score, start_idx, is_small_unread, trial_sys, moved_others)
        let mut screened: Vec<(f64, usize, bool, System, Vec<usize>)> = Vec::new();
        for (start_idx, is_sm, cand_sh, cand_j) in finalists {
            let distinct = seen.iter().all(|(sh, js)| {
                sh.iter()
                    .zip(&cand_sh)
                    .any(|(a, b)| (a - b).abs() * self.mhz > 4.0)
                    || js.iter().zip(&cand_j).any(|(a, b)| (a - b).abs() > 1.2)
            });
            if !distinct {
                continue;
            }
            seen.push((cand_sh.clone(), cand_j.clone()));
            let mut trial = current.clone();
            for (&s, &p) in comp.iter().zip(&cand_sh) {
                trial.spins[s].ppm = p;
            }
            for (&(sub_k, _, _, _, _), &hz) in edge_coords.iter().zip(&cand_j) {
                trial.couplings[global_edges[sub_k]].hz = hz;
            }

            // Order vacated sites by measured `clean` signal area (highest
            // first) so an evicted collider refills a real vacated peak instead
            // of an empty baseline skirt.
            let mut vacated: Vec<(f64, f64)> = comp
                .iter()
                .enumerate()
                .filter_map(|(li, &s)| {
                    let old = current.spins[s].ppm;
                    let moved = (cand_sh[li] - old).abs() * self.mhz > 12.0;
                    let still_used = cand_sh
                        .iter()
                        .any(|&np| (np - old).abs() * self.mhz <= 12.0);
                    if moved && !still_used {
                        let w = site_window(old);
                        let area = clean[w].iter().map(|&v| v.max(0.0)).sum::<f64>() / one_h_area;
                        (area >= 0.45).then_some((old, area))
                    } else {
                        None
                    }
                })
                .collect();
            vacated.sort_by(|a, b| b.1.total_cmp(&a.1));
            let mut colliders: Vec<usize> = (0..current.spins.len())
                .filter(|&other| {
                    if comp.contains(&other)
                        || bg_well_fitted(other)
                        || !free(&self.prior.spins[other])
                        || self.prior.spins[other].count != 1
                        || self.shift_members(other).len() != 1
                    {
                        return false;
                    }
                    let op = current.spins[other].ppm;
                    let hits_new = cand_sh.iter().any(|&np| (np - op).abs() * self.mhz <= 24.0);
                    let hit_old = base_shifts
                        .iter()
                        .any(|&bp| (bp - op).abs() * self.mhz <= 14.0);
                    hits_new && !hit_old
                })
                .collect();
            colliders.sort_by(|&a, &b| {
                comp_mean_sup(a)
                    .total_cmp(&comp_mean_sup(b))
                    .then_with(|| (site_err[b] - support[b]).total_cmp(&(site_err[a] - support[a])))
            });

            let pick_vacated = |vacs: &mut Vec<(f64, f64)>, other: usize| -> Option<f64> {
                let prior = &self.prior.spins[other];
                let vi = vacs
                    .iter()
                    .enumerate()
                    .filter(|&(_, &(v, _))| (v - prior.ppm).abs() <= 3.5 * prior.sigma_ppm)
                    .max_by(|(_, (pa, aa)), (_, (pb, ab))| {
                        let sa = aa.min(1.5) - 0.12 * (*pa - prior.ppm).abs();
                        let sb = ab.min(1.5) - 0.12 * (*pb - prior.ppm).abs();
                        sa.total_cmp(&sb)
                    })
                    .map(|(vi, _)| vi)?;
                Some(vacs.remove(vi).0)
            };

            // Connected-cluster stoichiometric check: gather all nearby
            // non-`bg_well_fitted` spins chained within 30 Hz of a collider so
            // wide multi-proton envelopes (e.g. three 1H multiplets spanning
            // 50 Hz) count all occupants together and always evict the lowest-
            // support collider first.
            let cluster_overcrowded = |sys: &System, seed_ppm: f64| -> bool {
                let mut in_cluster = vec![false; sys.spins.len()];
                for (k, sp) in sys.spins.iter().enumerate() {
                    if !bg_well_fitted(k) && (sp.ppm - seed_ppm).abs() * self.mhz <= 30.0 {
                        in_cluster[k] = true;
                    }
                }
                for _ in 0..3 {
                    let mut grew = false;
                    for k in 0..sys.spins.len() {
                        if in_cluster[k] || bg_well_fitted(k) {
                            continue;
                        }
                        let pk = sys.spins[k].ppm;
                        if (0..sys.spins.len()).any(|j| {
                            in_cluster[j] && (sys.spins[j].ppm - pk).abs() * self.mhz <= 30.0
                        }) {
                            in_cluster[k] = true;
                            grew = true;
                        }
                    }
                    if !grew {
                        break;
                    }
                }
                let (mut lo_p, mut hi_p) = (seed_ppm, seed_ppm);
                let mut occupants = 0usize;
                for (k, sp) in sys.spins.iter().enumerate() {
                    if in_cluster[k] {
                        lo_p = lo_p.min(sp.ppm);
                        hi_p = hi_p.max(sp.ppm);
                        occupants += sp.nuclei();
                    }
                }
                let pad = 18.0 / self.mhz;
                let a = ((lo_p - pad - grid_start) / grid_step)
                    .round()
                    .clamp(0.0, (n_pts - 1) as f64) as usize;
                let b = ((hi_p + pad - grid_start) / grid_step)
                    .round()
                    .clamp(0.0, (n_pts - 1) as f64) as usize;
                let (i0, i1) = if a <= b { (a, b) } else { (b, a) };
                let win_area_h =
                    clean[i0..=i1].iter().map(|&v| v.max(0.0)).sum::<f64>() / one_h_area;
                (occupants as f64) > win_area_h + 0.45
            };

            let mut trial_cap = trial.clone();
            let mut vac_cap = vacated.clone();
            let mut moved_cap: Vec<usize> = Vec::new();
            for &other in &colliders {
                let op = trial_cap.spins[other].ppm;
                if !cluster_overcrowded(&trial_cap, op) {
                    continue;
                }
                if let Some(vac) = pick_vacated(&mut vac_cap, other) {
                    trial_cap.spins[other].ppm = vac;
                    moved_cap.push(other);
                }
            }

            // If an un-evicted overlapping neighbor sits inside the same multi-
            // proton envelope as `comp`'s new shifts, re-center it onto the
            // unexplained residual (`clean - comp_model`) within ±36 Hz so it
            // moves cleanly onto its complementary sub-multiplet instead of
            // sitting frozen on top of `comp`. Also test swapping it with the
            // closest `comp` proton in the envelope so exact multiplet widths
            // choose the right sub-multiplet assignment.
            let overlap_nbs: Vec<usize> = colliders
                .iter()
                .copied()
                .filter(|other| !moved_cap.contains(other))
                .collect();
            let mut recentered: Option<(System, Vec<(usize, f64)>)> = None;
            if !overlap_nbs.is_empty() {
                let comp_lines: Vec<_> = self
                    .quantum
                    .lines(&trial_cap, self.mhz)?
                    .into_iter()
                    .filter(|l| comp.contains(&l.spin))
                    .collect();
                let mut comp_buf = vec![0.0_f64; n_pts];
                self.grid.render_voigt(
                    &comp_lines,
                    trial_cap.linewidth_hz,
                    &self.width_factors,
                    self.gaussian_fraction,
                    &mut comp_buf,
                );
                let mut trial_rec = trial_cap.clone();
                let mut moved_nbs: Vec<(usize, f64)> = Vec::new();
                let smooth_half = (8.0 / self.grid.hz).round().max(1.0) as usize;
                let search_half = (36.0 / self.grid.hz).round().max(1.0) as usize;
                for &nb in &overlap_nbs {
                    let old_p = trial_rec.spins[nb].ppm;
                    let prior = &self.prior.spins[nb];
                    let slo = prior.ppm - 3.5 * prior.sigma_ppm;
                    let shi = prior.ppm + 3.5 * prior.sigma_ppm;
                    let c = ((old_p - grid_start) / grid_step)
                        .round()
                        .clamp(0.0, (n_pts - 1) as f64) as usize;
                    let lo = c.saturating_sub(search_half);
                    let hi = (c + search_half + 1).min(n_pts);
                    let mut best_k = c;
                    let mut best_box = 0.0_f64;
                    for k in lo..hi {
                        let pk = grid_start + k as f64 * grid_step;
                        if pk < slo || pk > shi {
                            continue;
                        }
                        let a = k.saturating_sub(smooth_half).max(lo);
                        let b = (k + smooth_half + 1).min(hi);
                        let mut s = 0.0;
                        for j in a..b {
                            s += (clean[j] - global_scale * comp_buf[j]).max(0.0);
                        }
                        if s > best_box {
                            best_box = s;
                            best_k = k;
                        }
                    }
                    if best_box >= 0.25 * one_h_area {
                        let new_p = grid_start + best_k as f64 * grid_step;
                        if (new_p - old_p).abs() * self.mhz >= 3.0 {
                            trial_rec.spins[nb].ppm = new_p;
                            moved_nbs.push((nb, new_p));
                        }
                    }
                }
                if !moved_nbs.is_empty() {
                    recentered = Some((trial_rec, moved_nbs));
                }
            }

            let sc_cap = self.evaluate(&trial_cap)?.0;
            screened.push((
                sc_cap,
                start_idx,
                is_sm,
                trial_cap.clone(),
                moved_cap.clone(),
            ));

            // Base state for testing a sub-multiplet swap between an un-evicted
            // overlapping neighbor and the nearest `comp` proton in the same
            // envelope: use the re-centered state if `nb` moved, otherwise
            // `trial_cap` itself (e.g. `nb` already sits on `comp`'s sub-multiplet
            // while `comp` landed on `nb`'s sub-multiplet!).
            let (swap_base, swap_nb, swap_mv) = if let Some((trial_rec, moved_nbs)) = recentered {
                let mut mv_all = moved_cap.clone();
                for &(nb, _) in &moved_nbs {
                    mv_all.push(nb);
                }
                let sc_rec = self.evaluate(&trial_rec)?.0;
                screened.push((sc_rec, start_idx, is_sm, trial_rec.clone(), mv_all.clone()));
                (
                    Some(trial_rec),
                    moved_nbs.first().map(|&(nb, _)| nb),
                    mv_all,
                )
            } else if let Some(&nb) = overlap_nbs.first() {
                let mut mv_all = moved_cap.clone();
                mv_all.push(nb);
                (Some(trial_cap), Some(nb), mv_all)
            } else {
                (None, None, moved_cap.clone())
            };
            if let (Some(base_ex), Some(nb)) = (swap_base, swap_nb) {
                let nb_p = base_ex.spins[nb].ppm;
                let nb_prior = &self.prior.spins[nb];
                let nb_lo = nb_prior.ppm - 3.5 * nb_prior.sigma_ppm;
                let nb_hi = nb_prior.ppm + 3.5 * nb_prior.sigma_ppm;
                if let Some((_, &s)) = comp
                    .iter()
                    .enumerate()
                    .filter(|&(li, _)| {
                        let sp = base_ex.spins[comp[li]].ppm;
                        let d = (sp - nb_p).abs() * self.mhz;
                        (3.0..=32.0).contains(&d)
                            && nb_p >= shift_coords[li].1
                            && nb_p <= shift_coords[li].2
                            && sp >= nb_lo
                            && sp <= nb_hi
                    })
                    .min_by(|&(a, _), &(b, _)| {
                        (base_ex.spins[comp[a]].ppm - nb_p)
                            .abs()
                            .total_cmp(&(base_ex.spins[comp[b]].ppm - nb_p).abs())
                    })
                {
                    let mut trial_ex = base_ex;
                    let sp = trial_ex.spins[s].ppm;
                    trial_ex.spins[s].ppm = nb_p;
                    trial_ex.spins[nb].ppm = sp;
                    let sc_ex = self.evaluate(&trial_ex)?.0;
                    screened.push((sc_ex, start_idx, is_sm, trial_ex, swap_mv));
                }
            }

            if moved_cap.is_empty() && !colliders.is_empty() && !vacated.is_empty() {
                let mut trial_swap = trial;
                let mut vac_swap = vacated;
                let mut moved_swap: Vec<usize> = Vec::new();
                if let Some(&other) = colliders.first()
                    && let Some(vac) = pick_vacated(&mut vac_swap, other)
                {
                    trial_swap.spins[other].ppm = vac;
                    moved_swap.push(other);
                }
                if !moved_swap.is_empty() {
                    let sc_swap = self.evaluate(&trial_swap)?.0;
                    screened.push((sc_swap, start_idx, is_sm, trial_swap, moved_swap));
                }
            }
        }
        screened.sort_by(|a, b| a.0.total_cmp(&b.0));

        let mut to_refine: Vec<usize> = (0..screened.len().min(5)).collect();
        // A reversed sign can be several standard deviations from its
        // prior. Keep the best line shape in contention until it has also
        // had a chance to settle at the common width.
        if sign_uncertain
            && let Some((i, _)) = screened.iter().enumerate().min_by(|(_, a), (_, b)| {
                (a.0 - self.penalty(&a.3)).total_cmp(&(b.0 - self.penalty(&b.3)))
            })
            && !to_refine.contains(&i)
        {
            to_refine.push(i);
        }
        if let Some(best_moved) = screened
            .iter()
            .enumerate()
            .find(|&(idx, item)| item.1 > 0 && !to_refine.contains(&idx))
            .map(|(idx, _)| idx)
        {
            to_refine.push(best_moved);
        }
        if let Some(best_swap) = screened
            .iter()
            .enumerate()
            .find(|&(idx, item)| !item.4.is_empty() && !to_refine.contains(&idx))
            .map(|(idx, _)| idx)
        {
            to_refine.push(best_swap);
        }
        for &ms_idx in &misplaced_starts {
            if let Some(best_ms) = screened
                .iter()
                .enumerate()
                .find(|&(idx, item)| item.1 == ms_idx && !to_refine.contains(&idx))
                .map(|(idx, _)| idx)
            {
                to_refine.push(best_ms);
            }
            for (idx, item) in screened.iter().enumerate() {
                if item.1 == ms_idx
                    && !item.4.is_empty()
                    && !to_refine.contains(&idx)
                    && to_refine
                        .iter()
                        .filter(|&&k| screened[k].1 == ms_idx && !screened[k].4.is_empty())
                        .count()
                        < 3
                {
                    to_refine.push(idx);
                }
            }
            for (idx, item) in screened.iter().enumerate() {
                if item.1 == ms_idx
                    && item.2
                    && !to_refine.contains(&idx)
                    && to_refine
                        .iter()
                        .filter(|&&k| screened[k].1 == ms_idx && screened[k].2)
                        .count()
                        < 3
                {
                    to_refine.push(idx);
                }
            }
        }

        // Measure current component multiplet quality on `clean` so a severely
        // broken component trapped on a foreign unassigned singlet can escape
        // onto a clean, well-supported multiplet network (mirroring
        // `match_linked`'s window-shape criterion) when it does not disturb
        // already-well-fitted background sites.
        let old_min_clean_sup = clean_sup.iter().copied().fold(1.0_f64, f64::min);
        let old_mean_clean_err =
            clean_site_err.iter().sum::<f64>() / clean_site_err.len().max(1) as f64;
        let comp_broken = old_min_clean_sup < 0.70 || old_mean_clean_err > 0.45;
        // A broad, unrelated line can win every slot in the global
        // shortlist. Give each distinct placement one chance to settle
        // before using the local multiplet shape to judge an escape.
        if comp_broken {
            for start in 1..shift_starts.len() {
                if let Some(i) = screened.iter().position(|item| item.1 == start)
                    && !to_refine.contains(&i)
                {
                    to_refine.push(i);
                }
            }
        }
        let bg_sites: Vec<usize> = (0..current.spins.len())
            .filter(|&s| bg_well_fitted(s))
            .collect();

        let mut best_full = current_score;
        let mut best_sys: Option<System> = None;
        let mut best_sys_min_sup = old_min_clean_sup;
        let mut best_escape: Option<(f64, System, f64, bool)> = None;
        let mut best_error = old_mean_clean_err;
        for idx in to_refine {
            let (eval_score, _, _, ref trial_var, ref moved_others) = screened[idx];
            // Also unlock any un-well-fitted free 1H neighbor sharing an
            // overlapped multiplet envelope with `comp` so it can settle
            // alongside `comp` rather than sitting frozen in the middle.
            let co_nbs: Vec<usize> = (0..trial_var.spins.len())
                .filter(|&s| {
                    !comp.contains(&s)
                        && !moved_others.contains(&s)
                        && !bg_well_fitted(s)
                        && free(&self.prior.spins[s])
                        && self.prior.spins[s].count == 1
                        && self.shift_members(s).len() == 1
                        && comp.iter().any(|&c| {
                            (trial_var.spins[s].ppm - trial_var.spins[c].ppm).abs() * self.mhz
                                <= 36.0
                        })
                })
                .collect();
            let comp_coords: Vec<usize> = (0..self.coordinates.len())
                .filter(|&i| match self.coordinates[i].parameter {
                    Parameter::Shift(s) => {
                        comp.contains(&s) || moved_others.contains(&s) || co_nbs.contains(&s)
                    }
                    Parameter::Coupling(k) => global_edges.contains(&k),
                    Parameter::Width => false,
                })
                .collect();
            let (mut settled, mut settled_score) =
                self.refine_subset(trial_var.clone(), eval_score, &comp_coords, cancelled)?;
            if let Some(polished) = self.polish(&mut settled, cancelled)? {
                settled_score = polished;
            }
            let (_, new_scale) = self.evaluate(&settled)?;
            let mut new_min_sup = 0.0;
            let mut new_mean_err = 1.0;
            let mut bg_ok = false;
            if new_scale > 0.0 {
                let new_lines = self.quantum.lines(&settled, self.mhz)?;
                let mut new_bg = vec![0.0_f64; n_pts];
                let new_bg_lines: Vec<_> = new_lines
                    .iter()
                    .copied()
                    .filter(|l| bg_well_fitted(l.spin))
                    .collect();
                self.grid.render_voigt(
                    &new_bg_lines,
                    settled.linewidth_hz,
                    &self.width_factors,
                    self.gaussian_fraction,
                    &mut new_bg,
                );
                let mut sup_num = vec![0.0_f64; comp.len()];
                let mut sup_den = vec![0.0_f64; comp.len()];
                for l in &new_lines {
                    if let Some(li) = comp.iter().position(|&s| s == l.spin) {
                        sup_den[li] += l.intensity;
                        let x = ((l.ppm - grid_start) / grid_step).round();
                        if x >= 0.0 && x < n_pts as f64 {
                            let k = x as usize;
                            let non_bg_y = self.data[k] - new_scale * new_bg[k];
                            let non_bg_m = new_scale * (self.model[k] - new_bg[k]);
                            if non_bg_m > 0.0 {
                                sup_num[li] += l.intensity * (non_bg_y / non_bg_m).clamp(0.0, 1.0);
                            }
                        }
                    }
                }
                new_min_sup = sup_num
                    .iter()
                    .zip(&sup_den)
                    .map(|(&n, &d)| if d > 0.0 { n / d } else { 0.0 })
                    .fold(1.0_f64, f64::min);
                let mut new_err_sum = 0.0;
                for &s in comp {
                    let r = site_window(settled.spins[s].ppm);
                    let (mut num, mut den) = (0.0, 0.0);
                    for k in r {
                        let non_bg_y = self.data[k] - new_scale * new_bg[k];
                        let non_bg_m = new_scale * (self.model[k] - new_bg[k]);
                        let res = non_bg_y - non_bg_m;
                        num += res * res;
                        den += non_bg_y * non_bg_y + non_bg_m * non_bg_m;
                    }
                    new_err_sum += if den > 0.0 {
                        (2.0 * num / den).sqrt()
                    } else {
                        1.0
                    };
                }
                new_mean_err = new_err_sum / comp.len() as f64;
                bg_ok = bg_sites.iter().all(|&bs| {
                    let r = site_window(settled.spins[bs].ppm);
                    let (mut num, mut den) = (0.0, 0.0);
                    for k in r {
                        let res = self.data[k] - new_scale * self.model[k];
                        num += res * res;
                        den += self.data[k] * self.data[k];
                    }
                    let err = if den > 0.0 { (num / den).sqrt() } else { 1.0 };
                    err <= (site_err[bs] + 0.04).max(0.20)
                });
            }
            let escape_cap = score_ceiling.min(current_score + 0.035);
            if settled_score < best_full - 1e-5 {
                best_full = settled_score;
                best_sys = Some(settled.clone());
                best_sys_min_sup = new_min_sup;
                best_error = new_mean_err;
            }
            // In a well-supported small network, two sign hypotheses can
            // have close regularized scores but very different line shapes.
            // Only prefer the other sign for a large local improvement
            // confirmed by both halves of the unchanged observations.
            let solves_sign = sign_uncertain
                && new_mean_err < 0.08 && new_mean_err < 0.5 * old_mean_clean_err
                && new_min_sup >= 0.90
                && settled_score <= current_score + 0.5 * super::CLOSE_SCORE
                // Reversing every sign leaves the homonuclear trace unchanged.
                && global_edges.iter().any(|&k| current.couplings[k].hz * settled.couplings[k].hz < 0.)
                && global_edges.iter().any(|&k| current.couplings[k].hz * settled.couplings[k].hz > 0.)
                && self.energy(new_scale).iter().zip(before_energy).all(|(&a,b)| a < b);
            if ((comp_broken && new_min_sup >= old_min_clean_sup + 0.10) || solves_sign)
                && settled_score <= escape_cap
                && bg_ok
                && new_min_sup >= 0.70
                && new_mean_err < 0.34
                && new_mean_err <= 0.65 * old_mean_clean_err
                && best_escape.as_ref().is_none_or(|(e, ..)| new_mean_err < *e)
            {
                best_escape = Some((new_mean_err, settled, settled_score, solves_sign));
            }
        }
        if let Some((error, s, sc, solves_sign)) = best_escape
            && (best_sys.is_none()
                || best_sys_min_sup < 0.72
                || (solves_sign
                    && error < 0.5 * best_error
                    && sc <= best_full + 0.5 * super::CLOSE_SCORE))
        {
            let mut displaced = Vec::new();
            if sc > current_score - 1e-5 {
                displaced.push((current.clone(), current_score));
            }
            if let Some(bs) = best_sys
                && best_full < sc - 1e-5
            {
                displaced.push((bs, best_full));
            }
            Ok(Some((s, sc, displaced)))
        } else if let Some(s) = best_sys {
            Ok(Some((s, best_full, Vec::new())))
        } else {
            Ok(None)
        }
    }
}

fn current_couplings(sub_sys: &System, edge_coords: &[(usize, f64, f64, f64, f64)]) -> Vec<f64> {
    edge_coords
        .iter()
        .map(|&(k, _, _, _, _)| sub_sys.couplings[k].hz)
        .collect()
}

fn push_distinct_shifts(list: &mut Vec<Vec<f64>>, cand: Vec<f64>, mhz: f64) {
    if list.iter().all(|old| {
        old.iter()
            .zip(&cand)
            .any(|(a, b)| (a - b).abs() * mhz > 3.0)
    }) {
        list.push(cand);
    }
}

/// Place unsettled 1H sites of `comp` onto discovered multiplet targets inside
/// their prior windows, minimizing prior distance while respecting each
/// target's available proton capacity. When a wide overlapped region (`> 25 Hz`)
/// hosts multiple protons, spread their starting positions across its peak span.
fn place_unsettled_on_multiplets(
    base_shifts: &[f64],
    unsettled: &[usize],
    mult_targets: &[(f64, f64, f64, f64)],
    shift_coords: &[(f64, f64, f64, f64)],
    comp: &[usize],
    prior: &System,
    mhz: f64,
) -> Option<Vec<f64>> {
    // Expand wide multi-proton envelopes into distinct sub-slots spread across
    // their peak span so sites do not collapse onto one midpoint.
    let mut slots: Vec<(f64, usize)> = Vec::new();
    for &(tp, area_h, p_lo, p_hi) in mult_targets {
        let used = (0..base_shifts.len())
            .filter(|li| !unsettled.contains(li) && (base_shifts[*li] - tp).abs() * mhz <= 18.0)
            .count();
        let total = (area_h + 0.35).floor().max(1.0) as usize;
        let rem = total.saturating_sub(used);
        if rem == 0 {
            continue;
        }
        let span_hz = (p_hi - p_lo) * mhz;
        if rem >= 2 {
            let (lo, hi) = if span_hz > 25.0 {
                (p_lo, p_hi)
            } else {
                let half = (0.5 * span_hz).max(7.0 * rem as f64) / mhz;
                (tp - half, tp + half)
            };
            for k in 0..rem {
                let frac = (k as f64 + 0.5) / rem as f64;
                slots.push((lo + frac * (hi - lo), 1));
            }
        } else {
            slots.push((tp, rem));
        }
    }
    let mut out = base_shifts.to_vec();
    let mut order = unsettled.to_vec();
    order.sort_by(|&a, &b| {
        prior.spins[comp[a]]
            .sigma_ppm
            .total_cmp(&prior.spins[comp[b]].sigma_ppm)
    });
    let mut changed = false;
    for li in order {
        let sp = &prior.spins[comp[li]];
        let best_t = slots
            .iter()
            .enumerate()
            .filter(|&(_, &(tp, cap))| {
                cap > 0 && tp >= shift_coords[li].1 && tp <= shift_coords[li].2
            })
            .min_by(|(_, (pa, _)), (_, (pb, _))| {
                (pa - sp.ppm).abs().total_cmp(&(pb - sp.ppm).abs())
            })
            .map(|(ti, _)| ti);
        if let Some(ti) = best_t {
            slots[ti].1 -= 1;
            if (out[li] - slots[ti].0).abs() * mhz > 6.0 {
                changed = true;
            }
            out[li] = slots[ti].0;
        }
    }
    changed.then_some(out)
}

/// Generate up to 12 mutually consistent multiplet splitting attributions from
/// resolved `clean_regions` (including zero-J options and all valid edge
/// permutations). Seeding DE with every consistent attribution lets the exact
/// quantum Hamiltonian immediately break first-order attribution ties (such as
/// swapping a geminal `²J` with two similar vicinal `³J`s across an overlapped
/// partner).
fn read_component_attributions(
    comp: &[usize],
    shifts: &[f64],
    sub_sys: &System,
    edge_coords: &[(usize, f64, f64, f64, f64)],
    clean_regions: &[regions::Region],
    mhz: f64,
) -> Vec<Vec<f64>> {
    struct SiteRead {
        edges: Vec<usize>,
        /// `(rank_penalty, signed_couplings)` ordered best-guess first.
        options: Vec<(f64, Vec<f64>)>,
    }
    let mut reads: Vec<SiteRead> = Vec::new();
    for li in 0..comp.len() {
        let incident: Vec<usize> = edge_coords
            .iter()
            .enumerate()
            .filter(|&(_, &(sub_k, _, _, _, _))| {
                let c = &sub_sys.couplings[sub_k];
                c.a == li || c.b == li
            })
            .map(|(ei, _)| ei)
            .collect();
        if !(1..=splittings::MAX_DEGREE).contains(&incident.len()) {
            continue;
        }
        let Some(region) = clean_regions.iter().find(|r| {
            let margin = 3.0 / mhz;
            let lo = r.peaks.iter().map(|p| p.0).fold(f64::INFINITY, f64::min) - margin;
            let hi = r
                .peaks
                .iter()
                .map(|p| p.0)
                .fold(f64::NEG_INFINITY, f64::max)
                + margin;
            (0..comp.len()).all(|k| (lo..=hi).contains(&shifts[k]) == (k == li))
        }) else {
            continue;
        };
        let pat = splittings::proposals(&region.peaks, mhz, incident.len(), region.width);
        let mut perms = vec![vec![]];
        for _ in 0..incident.len() {
            let mut next = Vec::new();
            for p in &perms {
                for pick in 0..incident.len() {
                    if !p.contains(&pick) {
                        let mut q = p.clone();
                        q.push(pick);
                        next.push(q);
                    }
                }
            }
            perms = next;
        }
        let mut options: Vec<(f64, Vec<f64>)> = Vec::new();
        for (gi, guess) in pat.guesses.iter().enumerate() {
            let rank_pen = 0.35 * gi as f64;
            for perm in &perms {
                let mut vals = Vec::with_capacity(incident.len());
                let mut ok = true;
                for (&ei, &pick) in incident.iter().zip(perm) {
                    let (_, center, lo, hi, _) = edge_coords[ei];
                    let hz = if guess[pick] == 0.0 {
                        0.0
                    } else {
                        guess[pick].copysign(center)
                    };
                    if hz < lo || hz > hi {
                        ok = false;
                        break;
                    }
                    vals.push(hz);
                }
                if ok && options.iter().all(|(_, old)| old != &vals) {
                    options.push((rank_pen, vals));
                }
            }
        }
        if !options.is_empty() {
            reads.push(SiteRead {
                edges: incident,
                options,
            });
        }
    }
    if reads.is_empty() {
        return Vec::new();
    }

    // Backtrack over mutually consistent options across all resolved sites.
    let mut found: Vec<(f64, Vec<usize>)> = Vec::new();
    let mut choice = Vec::new();
    let mut budget = 20_000usize;
    fn dfs(
        reads: &[SiteRead],
        choice: &mut Vec<usize>,
        cost: f64,
        budget: &mut usize,
        found: &mut Vec<(f64, Vec<usize>)>,
    ) {
        let Some(r) = reads.get(choice.len()) else {
            found.push((cost, choice.clone()));
            return;
        };
        for (oi, (rank_pen, opt)) in r.options.iter().enumerate() {
            if *budget == 0 {
                return;
            }
            *budget -= 1;
            let mut next_cost =
                cost + rank_pen + 0.15 * opt.iter().filter(|&&hz| hz == 0.0).count() as f64;
            let mut ok = true;
            'check: for (prev_r, &prev_oi) in reads.iter().zip(choice.iter()) {
                let prev_opt = &prev_r.options[prev_oi].1;
                for (&e, &hz) in r.edges.iter().zip(opt) {
                    for (&pe, &phz) in prev_r.edges.iter().zip(prev_opt) {
                        if e == pe {
                            let gap = (hz - phz).abs();
                            if gap > SHARED_READ_HZ {
                                ok = false;
                                break 'check;
                            }
                            if hz == 0.0 && phz == 0.0 {
                                // Discourage two resolved multiplets from
                                // matching a spurious 0 Hz gap over real J.
                                next_cost += 0.9;
                            }
                            next_cost += gap * gap;
                        }
                    }
                }
            }
            if ok {
                choice.push(oi);
                dfs(reads, choice, next_cost, budget, found);
                choice.pop();
            }
        }
    }
    dfs(&reads, &mut choice, 0.0, &mut budget, &mut found);
    found.sort_by(|a, b| a.0.total_cmp(&b.0));

    let base_prior: Vec<f64> = edge_coords.iter().map(|e| e.1).collect();
    let mut out: Vec<Vec<f64>> = Vec::new();
    for (_, picks) in found {
        let mut js = base_prior.clone();
        let mut seen = vec![0.0_f64; edge_coords.len()];
        for (r, &oi) in reads.iter().zip(&picks) {
            for (&ei, &hz) in r.edges.iter().zip(&r.options[oi].1) {
                js[ei] = if seen[ei] == 0.0 {
                    hz
                } else {
                    (js[ei] * seen[ei] + hz) / (seen[ei] + 1.0)
                };
                seen[ei] += 1.0;
            }
        }
        if out
            .iter()
            .all(|old| old.iter().zip(&js).any(|(a, b)| (a - b).abs() > 0.8))
        {
            out.push(js);
            if out.len() >= 16 {
                break;
            }
        }
    }
    out
}

/// Fast coordinate polish directly on `PatchEval` at `width_hz`.
fn polish_on_patch(
    eval: &mut PatchEval,
    shifts: &mut [f64],
    js: &mut [f64],
    width_hz: f64,
    shift_half_ppm: f64,
    gentle: bool,
) -> f64 {
    let base_sh = shifts.to_vec();
    let mut best = eval.eval(shifts, js, width_hz).unwrap_or(f64::INFINITY);
    if gentle {
        // Align shifts first while holding the consistent read couplings fixed
        // so relocated sites can glide up to `shift_half_ppm` onto their true
        // multiplet centers without stretching already-resolved splittings.
        for &step_hz in &[8.0, 4.0, 2.0, 1.0] {
            let step = step_hz / eval.mhz;
            for _ in 0..2 {
                let prev = best;
                for i in 0..shifts.len() {
                    let (_, slo, shi, _) = eval.shift_coords[i];
                    let lo = (base_sh[i] - shift_half_ppm).clamp(slo, shi);
                    let hi = (base_sh[i] + shift_half_ppm).clamp(lo, shi);
                    let orig = shifts[i];
                    for sign in [-1.0, 1.0] {
                        shifts[i] = (orig + sign * step).clamp(lo, hi);
                        let c = eval.eval(shifts, js, width_hz).unwrap_or(f64::INFINITY);
                        if c < best {
                            best = c;
                            break;
                        } else {
                            shifts[i] = orig;
                        }
                    }
                }
                if prev - best < 1e-5 {
                    break;
                }
            }
        }
    }
    let schedule: &[(f64, f64)] = if gentle {
        &[
            (1.0, 1.2),
            (0.5, 0.6),
            (0.25, 0.25),
            (0.1, 0.1),
            (0.04, 0.04),
        ]
    } else {
        &[
            (2.0, 4.0),
            (1.0, 2.0),
            (0.5, 1.0),
            (0.25, 0.4),
            (0.1, 0.15),
            (0.04, 0.05),
        ]
    };
    for &(s_factor, j_step) in schedule {
        for pass in 0..2 {
            let prev = best;
            for i in 0..shifts.len() {
                let (_, slo, shi, _) = eval.shift_coords[i];
                let lo = (base_sh[i] - shift_half_ppm).clamp(slo, shi);
                let hi = (base_sh[i] + shift_half_ppm).clamp(lo, shi);
                let orig = shifts[i];
                let step = s_factor * width_hz / eval.mhz;
                for sign in [-1.0, 1.0] {
                    shifts[i] = (orig + sign * step).clamp(lo, hi);
                    let c = eval.eval(shifts, js, width_hz).unwrap_or(f64::INFINITY);
                    if c < best {
                        best = c;
                        break;
                    } else {
                        shifts[i] = orig;
                    }
                }
            }
            for k in 0..js.len() {
                let (_, _, jlo, jhi, _) = eval.edge_coords[k];
                let orig = js[k];
                for sign in [-1.0, 1.0] {
                    js[k] = (orig + sign * j_step).clamp(jlo, jhi);
                    let c = eval.eval(shifts, js, width_hz).unwrap_or(f64::INFINITY);
                    if c < best {
                        best = c;
                        break;
                    } else {
                        js[k] = orig;
                    }
                }
            }
            if pass > 0 && prev - best < 1e-5 {
                break;
            }
        }
    }
    best
}

/// Coarse-to-fine Differential Evolution (`DE/current-to-best/1/bin`) directly
/// on the component's exact quantum Hamiltonian over compact downsampled patches.
fn run_component_de(
    eval: &mut PatchEval,
    start_shifts: &[f64],
    cur_js: &[f64],
    read_seeds: &[Vec<f64>],
    fine_width: f64,
    seed_salt: u64,
    cancelled: &impl Fn() -> bool,
) -> Result<(f64, Vec<f64>, Vec<f64>)> {
    let n_s = start_shifts.len();
    let n_j = eval.edge_coords.len();
    let dim = n_s + n_j;
    let shift_half = 24.0 / eval.mhz;
    let mut lo = Vec::with_capacity(dim);
    let mut hi = Vec::with_capacity(dim);
    for (i, &p) in start_shifts.iter().enumerate() {
        let (_, slo, shi, _) = eval.shift_coords[i];
        let l = (p - shift_half).clamp(slo, shi);
        let h = (p + shift_half).clamp(l, shi);
        lo.push(l);
        hi.push(h);
    }
    for &(_, _, jlo, jhi, _) in &eval.edge_coords {
        lo.push(jlo);
        hi.push(jhi);
    }

    let mut rng = Rng(0x517c_c1b7_2722_0a95 ^ seed_salt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let mut pop: Vec<Vec<f64>> = Vec::with_capacity(POP_SIZE);

    // Seed 0: current J values.
    let mut v0 = start_shifts.to_vec();
    v0.extend_from_slice(cur_js);
    pop.push(v0);

    // Seed 1: prior center J values.
    let mut v1 = start_shifts.to_vec();
    v1.extend(eval.edge_coords.iter().map(|e| e.1));
    pop.push(v1);

    // Seeds from ALL mutually consistent multiplet attributions!
    for rjs in read_seeds {
        if pop.len() >= POP_SIZE / 2 {
            break;
        }
        let mut vr = start_shifts.to_vec();
        vr.extend_from_slice(rjs);
        pop.push(vr);
    }

    // Zero-J seeds: for each edge whose prior bounds include 0.0 (e.g. Karplus
    // ~90° vicinal or η²-ethylene geminal ²J), seed a trial with that J = 0.0.
    for (ei, &(_, _, jlo, jhi, _)) in eval.edge_coords.iter().enumerate() {
        if jlo <= 0.0 && jhi >= 0.0 && pop.len() < POP_SIZE - 14 {
            let mut vz = pop[0].clone();
            vz[n_s + ei] = 0.0;
            pop.push(vz);
        }
    }
    // Also seed an all-zero-eligible small-prior combination (e.g. both geminal ²J = 0).
    if pop.len() < POP_SIZE - 14 {
        let mut vza = pop[1].clone();
        let mut any_zero = false;
        for (ei, &(_, center, jlo, jhi, _)) in eval.edge_coords.iter().enumerate() {
            if jlo <= 0.0 && jhi >= 0.0 && center.abs() <= 6.0 {
                vza[n_s + ei] = 0.0;
                any_zero = true;
            }
        }
        if any_zero {
            pop.push(vza);
        }
    }

    // Sign-preserving incident-coupling magnitude swaps (handles both vicinal-vicinal
    // swaps AND geminal-vicinal magnitude swaps such as -10/+8 <-> -8/+10!).
    for a in 0..n_j {
        for b in 0..a {
            if pop.len() >= POP_SIZE - 10 {
                break;
            }
            let ea = &eval.base.couplings[eval.edge_coords[a].0];
            let eb = &eval.base.couplings[eval.edge_coords[b].0];
            let shares = ea.a == eb.a || ea.a == eb.b || ea.b == eb.a || ea.b == eb.b;
            if !shares {
                continue;
            }
            let new_a = cur_js[b].abs().copysign(eval.edge_coords[a].1);
            let new_b = cur_js[a].abs().copysign(eval.edge_coords[b].1);
            if new_a >= lo[n_s + a]
                && new_a <= hi[n_s + a]
                && new_b >= lo[n_s + b]
                && new_b <= hi[n_s + b]
            {
                let mut vs = pop[0].clone();
                vs[n_s + a] = new_a;
                vs[n_s + b] = new_b;
                pop.push(vs);
            }
        }
    }

    // Fill remainder with randomized exploration across shift windows & J bounds.
    while pop.len() < POP_SIZE {
        let mut v = Vec::with_capacity(dim);
        for d in 0..dim {
            if d >= n_s && lo[d] <= 0.0 && hi[d] >= 0.0 && rng.f64() < 0.25 {
                v.push(0.0);
            } else {
                v.push(lo[d] + rng.f64() * (hi[d] - lo[d]));
            }
        }
        pop.push(v);
    }

    let coarse_width = fine_width.max(2.2);
    let mut fitness = vec![f64::INFINITY; POP_SIZE];

    for (width, gens) in [(coarse_width, COARSE_GENS), (fine_width, FINE_GENS)] {
        for i in 0..POP_SIZE {
            fitness[i] = eval
                .eval(&pop[i][..n_s], &pop[i][n_s..], width)
                .unwrap_or(f64::INFINITY);
        }
        for _gen in 0..gens {
            if cancelled() {
                return Err("Fit cancelled".into());
            }
            let best_idx = (0..POP_SIZE)
                .min_by(|&a, &b| fitness[a].total_cmp(&fitness[b]))
                .unwrap_or(0);
            let mut trial = vec![0.0; dim];
            for i in 0..POP_SIZE {
                let mut r1 = rng.usize(POP_SIZE);
                while r1 == i {
                    r1 = rng.usize(POP_SIZE);
                }
                let mut r2 = rng.usize(POP_SIZE);
                while r2 == i || r2 == r1 {
                    r2 = rng.usize(POP_SIZE);
                }
                let f = 0.45 + 0.4 * rng.f64();
                let cr = 0.85;
                let j_rand = rng.usize(dim);
                for d in 0..dim {
                    if d == j_rand || rng.f64() < cr {
                        let mut val = pop[i][d]
                            + f * (pop[best_idx][d] - pop[i][d])
                            + f * (pop[r1][d] - pop[r2][d]);
                        if val < lo[d] {
                            val = lo[d] + 0.5 * (pop[i][d] - lo[d]);
                        } else if val > hi[d] {
                            val = hi[d] - 0.5 * (hi[d] - pop[i][d]);
                        }
                        trial[d] = val.clamp(lo[d], hi[d]);
                    } else {
                        trial[d] = pop[i][d];
                    }
                }
                let cost = eval
                    .eval(&trial[..n_s], &trial[n_s..], width)
                    .unwrap_or(f64::INFINITY);
                if cost < fitness[i] {
                    fitness[i] = cost;
                    pop[i].clone_from(&trial);
                }
            }
        }
    }

    // Brief coordinate polish of the winning DE individual at `fine_width`.
    let best_idx = (0..POP_SIZE)
        .min_by(|&a, &b| fitness[a].total_cmp(&fitness[b]))
        .unwrap_or(0);
    let mut best_vec = pop[best_idx].clone();
    let mut best_cost = fitness[best_idx];
    for factor in [0.5, 0.2, 0.08, 0.03] {
        for d in 0..dim {
            let step = if d < n_s {
                factor * fine_width / eval.mhz
            } else {
                factor * fine_width.min(2.0)
            };
            let orig = best_vec[d];
            for sign in [-1.0, 1.0] {
                let cand = (orig + sign * step).clamp(lo[d], hi[d]);
                best_vec[d] = cand;
                let cost = eval
                    .eval(&best_vec[..n_s], &best_vec[n_s..], fine_width)
                    .unwrap_or(f64::INFINITY);
                if cost < best_cost {
                    best_cost = cost;
                    break;
                } else {
                    best_vec[d] = orig;
                }
            }
        }
    }

    Ok((
        best_cost,
        best_vec[..n_s].to_vec(),
        best_vec[n_s..].to_vec(),
    ))
}
