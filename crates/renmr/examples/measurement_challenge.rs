//! cargo run --release -p renmr --example measurement_challenge -- [first_seed] [count] [--detail]
//!
//! Independent processed traces isolate picking and integration from phasing,
//! referencing and baseline correction. Each seed uses one of four fields,
//! fractional-bin shifts, random widths and Gaussian/Lorentzian mixtures.
//! The field cycles through 300/400/600/800 MHz (seed modulo four).
//! Each method receives the same trace. --detail emits one row per seed.
//! Weak means an isolated height of at most 15 noise SDs. Carbon and DEPT
//! use seven weak lines (5–15 SDs) plus seven stronger lines (50–1500 SDs,
//! or 50–400 in the Low cases). Noise is white or first-order correlated.
//!
//! Positions are scored against both physical lines and observable
//! signed extrema of the noiseless sampled sum. A line is resolved when it
//! alone ascends to its extremum. Tolerances are one bin or 1/4 linewidth,
//! whichever is larger, clipped to disjoint windows. Counts are hits/total.
//! Precision uses all picks, including duplicates. Perfect traces recover
//! every target with no extras. For noise this means returning no peaks.
//!
//! Area errors compare measured intensity × Hz with infinite-domain area.
//! Ratios use a predeclared isolated 3H standard and exclude self-comparison.
//! Median and p90 are conditional. Within-10% scores include every failure.
//! Impurities are real lines for picking and contaminants for integration.
use renmr::{
    Axis, C, Dataset,
    process::{self, Peak},
    spin,
};
use std::{
    f64::consts::{LN_2, PI, TAU},
    ops::Range,
};

struct Random(u64);
impl Random {
    fn draw(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.draw()
    }
    fn normal(&mut self) -> f64 {
        (-2. * (1. - self.draw()).ln()).sqrt() * (TAU * self.draw()).cos()
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Case {
    Clear,
    Broad,
    Trace,
    Close,
    Overlap,
    Carbon,
    Dept,
    Noise,
    DeptNoise,
    Nearby,
    CarbonLow,
    DeptLow,
}
impl Case {
    fn edited(self) -> bool {
        matches!(self, Self::Dept | Self::DeptLow | Self::DeptNoise)
    }
}

#[derive(Clone, Copy)]
struct Line {
    hz: f64,
    width: f64,
    area: f64,
    impurity: bool,
}
impl Line {
    fn profile(self, offset: f64, gaussian: f64) -> f64 {
        let x2 = (2. * offset / self.width).powi(2);
        self.area * 2. / self.width
            * ((1. - gaussian) / (PI * (1. + x2))
                + gaussian * (LN_2 / PI).sqrt() * (-LN_2 * x2).exp())
    }
}

struct Group {
    lines: Range<usize>,
    label: &'static str,
    h: f64,
}

struct Sample {
    data: Dataset,
    lines: Vec<Line>,
    groups: Vec<Group>,
    gaussian: f64,
    sigma: f64,
    correlation: f64,
    rng: Random,
}

fn generate(case: Case, seed: u64) -> Sample {
    use Case::*;
    let mut rng = Random(seed ^ (case as u64).wrapping_mul(0x94d049bb133111eb));
    let edited = case.edited();
    let carbon = edited || matches!(case, Carbon | CarbonLow);
    let field = [300., 400., 600., 800.][seed as usize % 4];
    let mhz = if carbon { field * 0.25145 } else { field };
    let points = if rng.draw() < 0.5 { 32768 } else { 65536 };
    let axis = Axis {
        points,
        frequency_mhz: mhz,
        nucleus: if carbon { "13C" } else { "1H" }.into(),
        width_hz: mhz * if carbon { 220. } else { 12. },
        center_ppm: if carbon { 100. } else { 5. },
        ..Default::default()
    };
    let mut sample = Sample {
        data: Dataset {
            axes: vec![axis],
            processed: true,
            experiment: if edited { "dept135" } else { "zg" }.into(),
            ..Default::default()
        },
        gaussian: rng.between(0., 0.65),
        sigma: rng.between(0.0006, 0.0025),
        correlation: if case == Noise {
            0.
        } else {
            rng.between(0., 0.85)
        },
        groups: Vec::new(),
        lines: Vec::new(),
        rng: Random(0),
    };
    if carbon && !matches!(case, DeptNoise) {
        // Seven weak and seven strong resonances. Cross the same amplitude
        // classes with both signs to isolate polarity and sensitivity.
        for i in 0..14 {
            let width = rng.between(1.2, 5.5);
            let hz = mhz * (6. + 14. * i as f64 + rng.between(-4., 4.));
            let snr = if i % 2 == 0 {
                rng.between(5., 15.)
            } else if matches!(case, CarbonLow | DeptLow) {
                rng.between(50., 400.)
            } else {
                rng.between(50., 1500.)
            };
            let sign = if edited && (i / 2 + (seed % 2) as usize).is_multiple_of(2) {
                -1.
            } else {
                1.
            };
            let mut line = Line {
                hz,
                width,
                area: 1.,
                impurity: false,
            };
            line.area = sign * snr * sample.sigma / line.profile(0., sample.gaussian);
            sample.lines.push(line);
        }
    } else if !matches!(case, Noise | DeptNoise) {
        let width = if case == Broad {
            rng.between(2.4, 5.2)
        } else {
            rng.between(0.65, 1.25)
        };
        let mut group = |ppm: f64, w: f64, h: f64, label: &'static str, pattern: &[(f64, f64)]| {
            let first = sample.lines.len();
            let total = pattern.iter().map(|p| p.1).sum::<f64>();
            for &(offset, weight) in pattern {
                sample.lines.push(Line {
                    hz: ppm * mhz + offset,
                    width: w,
                    area: h * weight / total,
                    impurity: label.is_empty(),
                });
            }
            if !label.is_empty() {
                sample.groups.push(Group {
                    lines: first..sample.lines.len(),
                    label,
                    h,
                });
            }
        };
        let singlet = &[(0., 1.)];
        let anchor = rng.between(2., 2.2);
        group(anchor, width, 3., "s", singlet);
        let j = rng.between(6.1, 8.7);
        let doublet = [(-0.5 * j, 1.), (0.5 * j, 1.)];
        let triplet = [(-j, 1.), (0., 2.), (j, 1.)];
        if case == Close {
            // Equal adjacent singlets can be indistinguishable from a doublet.
            for (lo, h) in [(3.1, 1.), (6.6, 3.)] {
                let p = lo + rng.draw() * 0.1;
                group(p, width, 1., "s", singlet);
                group(p + rng.between(5., 17.) / mhz, width, h, "s", singlet);
            }
        } else if case == Overlap {
            let p = rng.between(3.3, 3.6);
            group(p, width, 1., "s", singlet);
            group(
                p + width * rng.between(0.15, 0.45) / mhz,
                width,
                1.,
                "s",
                singlet,
            );
            let q = rng.between(4.4, 4.6);
            group(q, width, 2., "t", &triplet);
            group(
                q + (0.5 * j + rng.between(0.1, 0.8) * width) / mhz,
                width,
                1.,
                "d",
                &doublet,
            );
            // Strongly coupled AB quartet with weak outer transitions.
            let splitting = j.hypot(rng.between(0.25, 1.4) * j);
            let r = j / splitting;
            let (a, b) = (0.5 * (splitting + j), 0.5 * (splitting - j));
            group(
                rng.between(6.8, 7.),
                width,
                2.,
                "m",
                &[(-a, 1. - r), (-b, 1. + r), (b, 1. + r), (a, 1. - r)],
            );
        } else {
            group(rng.between(1., 1.4), width, 3., "t", &triplet);
            group(
                rng.between(4., 4.4),
                width * rng.between(0.7, 1.3),
                2.,
                "q",
                &[(-1.5 * j, 1.), (-0.5 * j, 3.), (0.5 * j, 3.), (1.5 * j, 1.)],
            );
            group(
                rng.between(6.4, 6.8),
                width * rng.between(0.7, 1.3),
                1.,
                "d",
                &doublet,
            );
            let isolated = rng.between(7.6, 8.);
            group(isolated, width * rng.between(0.7, 1.3), 1., "s", singlet);
            if case == Nearby {
                // Contaminate either an analyte or the predeclared standard.
                let target = if rng.draw() < 0.5 { anchor } else { isolated };
                let position = target + width * rng.between(0.3, 16.) / mhz;
                group(position, width, rng.between(0.02, 0.25), "", singlet);
            }
            if case == Trace {
                group(7.26, width, rng.between(10., 45.), "", singlet);
                group(
                    rng.between(2.7, 3.),
                    width * 3.,
                    rng.between(0.04, 0.16),
                    "",
                    singlet,
                );
                group(
                    rng.between(5.3, 5.9),
                    width,
                    rng.between(0.008, 0.04),
                    "",
                    &doublet,
                );
            }
        }
    }
    sample.rng = rng;
    sample
}

struct Apices {
    maxima: Vec<Line>,
    resolved: Vec<bool>,
}

impl Sample {
    fn render(&mut self) -> Apices {
        let axis = &self.data.axes[0];
        let step = axis.width_hz / axis.points as f64;
        let start = axis.ppm(0) * axis.frequency_mhz;
        let clean: Vec<_> = (0..axis.points)
            .map(|i| {
                let hz = start - i as f64 * step;
                self.lines
                    .iter()
                    .map(|line| line.profile(hz - line.hz, self.gaussian))
                    .sum::<f64>()
            })
            .collect();

        // Walk from each center to its noiseless extremum. This does not
        // use a candidate picker, its threshold, or the noisy observations.
        let mut indices = Vec::new();
        let mut maxima = Vec::new();
        for &line in &self.lines {
            let mut i = ((start - line.hz) / step).round() as usize;
            let y = |index: usize| line.area.signum() * clean[index];
            while y(i - 1) > y(i) || y(i + 1) > y(i) {
                if y(i - 1) > y(i + 1) {
                    i -= 1;
                } else {
                    i += 1;
                }
            }
            if !indices.contains(&i) {
                let curvature = 2. * y(i) - y(i - 1) - y(i + 1);
                let delta = 0.5 * (y(i + 1) - y(i - 1)) / curvature;
                maxima.push(Line {
                    hz: start - (i as f64 + delta) * step,
                    ..line
                });
            }
            indices.push(i);
        }
        let resolved = indices
            .iter()
            .map(|i| indices.iter().filter(|j| *j == i).count() == 1)
            .collect();
        let mut noise = self.rng.normal();
        let scale = (1. - self.correlation.powi(2)).sqrt();
        self.data.data = clean
            .into_iter()
            .map(|y| {
                noise = self.correlation * noise + scale * self.rng.normal();
                C::from(y + self.sigma * noise)
            })
            .collect();
        Apices { maxima, resolved }
    }
}

fn matches(truth: &[Line], picks: &[Peak], axis: &Axis) -> Vec<bool> {
    let bin = axis.width_hz / axis.points as f64;
    truth
        .iter()
        .enumerate()
        .map(|(i, line)| {
            let mut tolerance = bin.max(line.width / 4.);
            for (j, other) in truth.iter().enumerate() {
                if i != j && other.area.signum() == line.area.signum() {
                    tolerance = tolerance.min((line.hz - other.hz).abs() / 2.);
                }
            }
            picks.iter().any(|p| {
                p.height.signum() == line.area.signum()
                    && (p.ppm * axis.frequency_mhz - line.hz).abs() < tolerance
            })
        })
        .collect()
}

#[derive(Default)]
struct Count {
    hit: usize,
    total: usize,
}
impl Count {
    fn add(&mut self, hit: bool) {
        self.total += 1;
        self.hit += usize::from(hit);
    }
}

#[derive(Default)]
struct Areas {
    total: usize,
    errors: Vec<f64>,
}

#[derive(Default)]
struct Score {
    picks: usize,
    points: usize,
    perfect_lines: usize,
    perfect_apices: usize,
    locations: Count,
    resolved: Count,
    unresolved: Count,
    maxima: Count,
    weak: Count,
    negative: Count,
    weak_negative: Count,
    impurities: Count,
    area: Areas,
    ratio: Areas,
    correct_label: usize,
    lost: usize,
    partial: usize,
    split: usize,
    merged: usize,
    empty: usize,
}
impl Sample {
    fn score(&self, apices: &Apices, picks: &[Peak], s: &mut Score) {
        let axis = &self.data.axes[0];
        s.picks += picks.len();
        s.points += axis.points;
        let perfect =
            |hits: &[bool]| usize::from(hits.len() == picks.len() && hits.iter().all(|&h| h));
        let apex_hits = matches(&apices.maxima, picks, axis);
        s.perfect_apices += perfect(&apex_hits);
        for hit in apex_hits {
            s.maxima.add(hit);
        }
        let hits = matches(&self.lines, picks, axis);
        s.perfect_lines += perfect(&hits);
        for (i, line) in self.lines.iter().enumerate() {
            let hit = hits[i];
            s.locations.add(hit);
            if apices.resolved[i] {
                s.resolved.add(hit);
            } else {
                s.unresolved.add(hit);
            }
            let weak = line.profile(0., self.gaussian).abs() <= 15. * self.sigma;
            if weak {
                s.weak.add(hit);
            }
            if line.area < 0. {
                s.negative.add(hit);
                if weak {
                    s.weak_negative.add(hit);
                }
            }
            if line.impurity {
                s.impurities.add(hit);
            }
        }
        if self.groups.is_empty() {
            return;
        }
        let measured = spin::multiplets_from_peaks(&self.data, picks);
        let members: Vec<Vec<usize>> = measured
            .iter()
            .map(|m| {
                let [lo, hi] = m.interval_ppm;
                self.lines
                    .iter()
                    .enumerate()
                    .filter_map(|(i, l)| {
                        (lo..=hi)
                            .contains(&(l.hz / axis.frequency_mhz))
                            .then_some(i)
                    })
                    .collect()
            })
            .collect();
        s.empty += members.iter().filter(|ids| ids.is_empty()).count();
        let mut standard = None;
        for (i, g) in self.groups.iter().enumerate() {
            s.area.total += 1;
            if i > 0 {
                s.ratio.total += 1;
            }
            let mut touched = members
                .iter()
                .enumerate()
                .filter(|(_, ids)| ids.iter().any(|k| g.lines.contains(k)));
            let Some((index, ids)) = touched.next() else {
                s.lost += 1;
                continue;
            };
            if touched.next().is_some() {
                s.split += 1;
                continue;
            }
            if ids.iter().any(|k| !g.lines.contains(k)) {
                s.merged += 1;
                continue;
            }
            if ids.len() != g.lines.len() {
                s.partial += 1;
                continue;
            }
            let m = &measured[index];
            let per_h = m.area * axis.frequency_mhz / g.h;
            s.correct_label += usize::from(m.label == g.label);
            s.area.errors.push((per_h - 1.).abs());
            if i == 0 {
                standard = Some(per_h);
            } else if let Some(scale) = standard {
                s.ratio.errors.push((per_h / scale - 1.).abs());
            }
        }
    }
}

fn percent(hit: usize, total: usize) -> String {
    if total == 0 {
        "NA".into()
    } else {
        format!("{:.2}", 100. * hit as f64 / total as f64)
    }
}
impl Score {
    fn print(mut self, case: Case, method: &str, seed: u64, n: u64) {
        print!(
            "{seed}\t{n}\t{case:?}\t{method}\t{}\t{}",
            self.points, self.picks
        );
        for c in [&self.locations, &self.maxima] {
            print!(
                "\t{}\t{}",
                percent(c.hit, self.picks),
                percent(c.hit, c.total)
            );
        }
        print!("\t{}\t{}", self.perfect_lines, self.perfect_apices);
        for c in [
            self.locations,
            self.maxima,
            self.resolved,
            self.unresolved,
            self.weak,
            self.negative,
            self.weak_negative,
            self.impurities,
        ] {
            print!("\t{}\t{}", c.hit, c.total);
        }
        print!(
            "\t{}\t{}\t{}\t{}\t{}\t{}",
            self.lost, self.partial, self.split, self.merged, self.empty, self.correct_label
        );
        for a in [&mut self.area, &mut self.ratio] {
            let e = &mut a.errors;
            e.sort_unstable_by(f64::total_cmp);
            let q = |p: usize| {
                if e.is_empty() {
                    "NA".into()
                } else {
                    format!("{:.2}", 100. * e[((e.len() - 1) * p + 50) / 100])
                }
            };
            let within = e.iter().filter(|&&v| v <= 0.1).count();
            print!(
                "\t{}\t{}\t{}\t{}\t{}",
                a.total,
                e.len(),
                q(50),
                q(90),
                within
            );
        }
        println!();
    }
}

fn main() -> Result<(), String> {
    use Case::*;
    let mut args = std::env::args().skip(1).peekable();
    let mut number = |default| match args.next_if(|s| s != "--detail") {
        Some(x) => x.parse::<u64>().map_err(|e| e.to_string()),
        None => Ok(default),
    };
    let first = number(8051)?;
    let count = number(24)?;
    let detail = args.next_if(|s| s == "--detail").is_some();
    if count == 0 || args.next().is_some() {
        return Err("usage: measurement_challenge [first_seed] [count>0] [--detail]".into());
    }
    print!(
        "first_seed\ttraces\tcase\tmethod\tpoints\tpicks\tprecision_pct\trecall_pct\tapex_precision_pct\tapex_recall_pct"
    );
    print!("\tperfect_lines\tperfect_apices");
    for name in [
        "line",
        "apex",
        "resolved",
        "unresolved",
        "weak",
        "negative",
        "weak_negative",
        "impurity",
    ] {
        print!("\t{name}_hit\t{name}_total");
    }
    print!("\tlost\tpartial\tsplit\tmerged\tempty_windows\tlabel_hit");
    for name in ["area", "ratio"] {
        print!(
            "\t{name}_total\t{name}_measured\t{name}_median_pct\t{name}_p90_pct\t{name}_within10"
        );
    }
    println!();
    let batch = if detail { 1 } else { count };
    for offset in 0..count / batch {
        let seed = first.wrapping_add(offset);
        for case in [
            Clear, Broad, Trace, Nearby, Close, Overlap, Carbon, CarbonLow, Dept, DeptLow, Noise,
            DeptNoise,
        ] {
            let mut auto = Score::default();
            let mut fixed = Score::default();
            for i in 0..batch {
                let mut sample = generate(case, seed.wrapping_add(i));
                let apices = sample.render();
                sample.score(&apices, &process::auto_peaks(&sample.data), &mut auto);
                let picker = if case.edited() {
                    process::signed_peaks
                } else {
                    process::peaks
                };
                sample.score(&apices, &picker(&sample.data, 0.02), &mut fixed);
            }
            auto.print(case, "auto", seed, batch);
            fixed.print(case, "2pct", seed, batch);
        }
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn duplicates_and_wrong_signs_do_not_inflate_recall() {
        let sample = generate(Case::Dept, 9321);
        let line = sample.lines.iter().find(|l| l.area < 0.).unwrap();
        let axis = &sample.data.axes[0];
        let mut guess = Peak {
            ppm: line.hz / axis.frequency_mhz,
            index: 0,
            height: 1.,
        };
        let lines = &sample.lines;
        assert_eq!(
            matches(lines, &[guess], axis)
                .iter()
                .filter(|&&x| x)
                .count(),
            0
        );
        guess.height = -1.;
        assert_eq!(
            matches(lines, &[guess, guess], axis)
                .iter()
                .filter(|&&x| x)
                .count(),
            1
        );
    }

    #[test]
    fn a_blend_is_one_apex_but_not_two_resolved_lines() {
        let mut sample = generate(Case::Overlap, 7421);
        let peaks = sample.render();
        assert!(peaks.maxima.len() < sample.lines.len());
        assert!(peaks.resolved.iter().filter(|&&x| !x).count() >= 2);
        let mut s = Score::default();
        sample.score(&peaks, &[], &mut s);
        assert_eq!(s.locations.hit, 0);
        assert_eq!(s.lost, s.area.total);
        assert_eq!(s.ratio.total + 1, s.area.total);
        assert!(s.ratio.errors.is_empty());
    }

    #[test]
    fn a_missing_standard_preserves_absolute_results_and_all_ratio_denominators() {
        let mut sample = generate(Case::Clear, 3291);
        let peaks = sample.render();
        let hits: Vec<Peak> = peaks
            .maxima
            .iter()
            .map(|l| {
                let axis = &sample.data.axes[0];
                let ppm = l.hz / axis.frequency_mhz;
                let index = ((axis.ppm(0) - ppm) / axis.step_ppm()).round() as usize;
                Peak {
                    ppm,
                    index,
                    height: sample.data.data[index].re,
                }
            })
            .collect();
        let mut s = Score::default();
        sample.score(&peaks, &hits, &mut s);
        assert_eq!(s.area.total, s.area.errors.len());
        assert_eq!(s.ratio.errors.len() + 1, s.area.total);
        assert!(s.ratio.errors.iter().all(|&e| e < 0.15));
        let anchor = sample.lines[0].hz;
        let rest: Vec<_> = hits
            .into_iter()
            .filter(|p| (p.ppm * sample.data.axes[0].frequency_mhz - anchor).abs() > 1.)
            .collect();
        let mut no_anchor = Score::default();
        sample.score(&peaks, &rest, &mut no_anchor);
        assert_eq!(no_anchor.area.errors.len() + 1, s.area.total);
        assert_eq!(no_anchor.ratio.total, s.ratio.total);
        assert!(no_anchor.ratio.errors.is_empty());
    }
}
