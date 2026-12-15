//! Quantitative NMR (qNMR) internal-standard purity, molar-ratio, and reaction-yield
//! calculator with GUM first-order uncertainty propagation (JCGM 100:2008) and
//! steady-state Ernst relaxation-delay ($d_1 + \text{AQ}$ vs. $T_1$) guards.
//!
//! Reference methodology: Pauli et al., *J. Med. Chem.* 2014, 57(22), 9220–9231;
//! USP General Chapter `<761>`.

use crate::{Result, structure::Molecule};
use std::fmt::Write as _;

/// Curated internal-standard reference preset.
/// Always verify certified purity and lot molar mass against the supplier CoA.
#[derive(Clone, Copy, Debug)]
pub struct QnmrStandard {
    pub id: &'static str,
    pub name: &'static str,
    pub short_name: &'static str,
    pub nucleus: &'static str,
    pub molar_mass: f64,
    pub nuclei_count: f64,
    pub default_purity_pct: f64,
    pub typical_ppm: &'static str,
    pub typical_t1_s: f64,
}

pub const STANDARDS: [QnmrStandard; 8] = [
    QnmrStandard {
        id: "tmb",
        name: "1,3,5-Trimethoxybenzene",
        short_name: "TMB (3H)",
        nucleus: "1H",
        molar_mass: 168.19,
        nuclei_count: 3.0,
        default_purity_pct: 99.90,
        typical_ppm: "6.08 (3H Ar) / 3.77 (9H OMe) in CDCl₃",
        typical_t1_s: 4.0,
    },
    QnmrStandard {
        id: "dmso2",
        name: "Dimethyl sulfone (DMSO₂)",
        short_name: "DMSO₂",
        nucleus: "1H",
        molar_mass: 94.13,
        nuclei_count: 6.0,
        default_purity_pct: 99.94,
        typical_ppm: "3.00 (6H) in CDCl₃ / 3.14 in D₂O",
        typical_t1_s: 4.0,
    },
    QnmrStandard {
        id: "maleic",
        name: "Maleic acid",
        short_name: "Maleic acid",
        nucleus: "1H",
        molar_mass: 116.07,
        nuclei_count: 2.0,
        default_purity_pct: 99.94,
        typical_ppm: "6.28 (2H) in DMSO-d₆ / 6.37 in D₂O",
        typical_t1_s: 5.0,
    },
    QnmrStandard {
        id: "dnb",
        name: "1,4-Dinitrobenzene",
        short_name: "1,4-DNB",
        nucleus: "1H",
        molar_mass: 168.11,
        nuclei_count: 4.0,
        default_purity_pct: 99.90,
        typical_ppm: "8.40 (4H) in CDCl₃",
        typical_t1_s: 5.5,
    },
    QnmrStandard {
        id: "bbz",
        name: "Benzyl benzoate",
        short_name: "Benzyl benz.",
        nucleus: "1H",
        molar_mass: 212.24,
        nuclei_count: 2.0,
        default_purity_pct: 99.90,
        typical_ppm: "5.36 (2H CH₂) in CDCl₃",
        typical_t1_s: 2.5,
    },
    QnmrStandard {
        id: "tcnb",
        name: "1,2,4,5-Tetrachloro-3-nitrobenzene",
        short_name: "TCNB",
        nucleus: "1H",
        molar_mass: 260.89,
        nuclei_count: 1.0,
        default_purity_pct: 99.85,
        typical_ppm: "7.74 (1H) in CDCl₃",
        typical_t1_s: 6.0,
    },
    QnmrStandard {
        id: "phcf3",
        name: "α,α,α-Trifluorotoluene",
        short_name: "PhCF₃ (¹⁹F)",
        nucleus: "19F",
        molar_mass: 146.11,
        nuclei_count: 3.0,
        default_purity_pct: 99.80,
        typical_ppm: "−63.72 (3F) in CDCl₃",
        typical_t1_s: 3.0,
    },
    QnmrStandard {
        id: "ph3po",
        name: "Triphenylphosphine oxide",
        short_name: "Ph₃PO (³¹P)",
        nucleus: "31P",
        molar_mass: 278.28,
        nuclei_count: 1.0,
        default_purity_pct: 99.50,
        typical_ppm: "29.1 (1P) in CDCl₃",
        typical_t1_s: 6.0,
    },
];

/// Standard IUPAC atomic weights (g/mol) for common organic and organometallic elements.
pub fn atomic_weight(element: &str) -> Option<f64> {
    let w = match element {
        "H" => 1.00794,
        "D" => 2.01410,
        "Li" => 6.941,
        "Be" => 9.01218,
        "B" => 10.811,
        "C" => 12.0107,
        "N" => 14.0067,
        "O" => 15.9994,
        "F" => 18.99840,
        "Na" => 22.98977,
        "Mg" => 24.3050,
        "Al" => 26.98154,
        "Si" => 28.0855,
        "P" => 30.97376,
        "S" => 32.065,
        "Cl" => 35.453,
        "K" => 39.0983,
        "Ca" => 40.078,
        "Sc" => 44.95591,
        "Ti" => 47.867,
        "V" => 50.9415,
        "Cr" => 51.9961,
        "Mn" => 54.93805,
        "Fe" => 55.845,
        "Co" => 58.93319,
        "Ni" => 58.6934,
        "Cu" => 63.546,
        "Zn" => 65.38,
        "Ga" => 69.723,
        "Ge" => 72.630,
        "As" => 74.9216,
        "Se" => 78.971,
        "Br" => 79.904,
        "Rb" => 85.4678,
        "Sr" => 87.62,
        "Y" => 88.90585,
        "Zr" => 91.224,
        "Nb" => 92.90638,
        "Mo" => 95.95,
        "Tc" => 98.0,
        "Ru" => 101.07,
        "Rh" => 102.9055,
        "Pd" => 106.42,
        "Ag" => 107.8682,
        "Cd" => 112.411,
        "In" => 114.818,
        "Sn" => 118.710,
        "Sb" => 121.760,
        "Te" => 127.60,
        "I" => 126.90447,
        "Cs" => 132.90545,
        "Ba" => 137.327,
        "La" => 138.90547,
        "Ce" => 140.116,
        "Pr" => 140.90766,
        "Nd" => 144.242,
        "Pm" => 145.0,
        "Sm" => 150.36,
        "Eu" => 151.964,
        "Gd" => 157.25,
        "Tb" => 158.92535,
        "Dy" => 162.500,
        "Ho" => 164.93033,
        "Er" => 167.259,
        "Tm" => 168.93422,
        "Yb" => 173.045,
        "Lu" => 174.9668,
        "Hf" => 178.49,
        "Ta" => 180.94788,
        "W" => 183.84,
        "Re" => 186.207,
        "Os" => 190.23,
        "Ir" => 192.217,
        "Pt" => 195.084,
        "Au" => 196.96657,
        "Hg" => 200.59,
        "Tl" => 204.3833,
        "Pb" => 207.2,
        "Bi" => 208.9804,
        "Ac" => 227.0,
        "Th" => 232.0377,
        "U" => 238.02891,
        _ => return None,
    };
    Some(w)
}

/// Exact atomic mass (Da) for common NMR-relevant isotopes, falling back to nominal mass number.
fn isotope_mass(element: &str, mass_number: u32) -> f64 {
    match (element, mass_number) {
        ("H", 1) => 1.007825,
        ("H", 2) => 2.014102,
        ("H", 3) => 3.016049,
        ("B", 10) => 10.012937,
        ("B", 11) => 11.009305,
        ("C", 12) => 12.0,
        ("C", 13) => 13.003355,
        ("C", 14) => 14.003242,
        ("N", 14) => 14.003074,
        ("N", 15) => 15.000109,
        ("O", 16) => 15.994915,
        ("O", 17) => 16.999132,
        ("O", 18) => 17.999160,
        ("F", 19) => 18.998403,
        ("Si", 28) => 27.976927,
        ("Si", 29) => 28.976495,
        ("Si", 30) => 29.973770,
        ("P", 31) => 30.973762,
        ("S", 32) => 31.972071,
        ("S", 33) => 32.971459,
        ("S", 34) => 33.967867,
        ("Cl", 35) => 34.968853,
        ("Cl", 37) => 36.965903,
        ("Br", 79) => 78.918338,
        ("Br", 81) => 80.916290,
        ("Sn", 117) => 116.902952,
        ("Sn", 119) => 118.903311,
        ("Pt", 195) => 194.964791,
        _ => f64::from(mass_number),
    }
}

/// Compute molecular weight (g/mol) for a parsed `Molecule` using IUPAC standard atomic weights
/// (honoring exact isotope masses when explicit `isotope` mass numbers are set).
pub fn molar_mass(m: &Molecule) -> Option<f64> {
    if m.atoms.is_empty() {
        return None;
    }
    let h_weight = atomic_weight("H")?;
    let mut total = 0.0_f64;
    for atom in &m.atoms {
        let w = if atom.isotope > 0 {
            isotope_mass(&atom.element, atom.isotope)
        } else {
            atomic_weight(&atom.element)?
        };
        total += w + atom.hydrogens as f64 * h_weight;
    }
    (total > 0.0 && total.is_finite()).then_some(total)
}

/// Two-sided 95% Student's t quantile $t_{0.975}(\nu)$ for GUM Welch–Satterthwaite coverage factors.
fn student_t_95(dof: f64) -> f64 {
    const TABLE: [f64; 30] = [
        12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160,
        2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056,
        2.052, 2.048, 2.045, 2.042,
    ];
    if !dof.is_finite() || dof <= 0.0 {
        return 2.0;
    }
    let n = dof.floor() as usize;
    if n < 1 {
        TABLE[0]
    } else if n <= TABLE.len() {
        TABLE[n - 1]
    } else {
        2.0
    }
}

/// Compute GUM coverage factor $k$ and effective degrees of freedom via Welch–Satterthwaite
/// when empirical Type A variance (`var_emp`, with `dof_emp` degrees of freedom) contributes
/// to `total_var`. Returns `(2.0, None)` when Type B terms (infinite dof) dominate.
fn coverage_factor(total_var: f64, var_emp: f64, dof_emp: Option<f64>) -> (f64, Option<f64>) {
    let Some(v_emp) = dof_emp.filter(|&d| d >= 1.0) else {
        return (2.0, None);
    };
    if total_var <= 0.0 || var_emp <= 0.0 {
        return (2.0, None);
    }
    let share = (var_emp / total_var).clamp(0.0, 1.0);
    if share < 1e-6 {
        return (2.0, None);
    }
    let nu_eff = v_emp / (share * share);
    if nu_eff > 30.0 {
        (2.0, Some(nu_eff))
    } else {
        (student_t_95(nu_eff), Some(nu_eff))
    }
}

/// Relaxation-delay quantitative compliance tier.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RelaxationStatus {
    /// Both standard and analyte $T_1$ entered and steady-state recovery ≥ 99.9%
    /// (≥ 7 × $T_1$ at 90°, ≥ 5 × $T_1$ at 30°) with differential saturation bias < 0.1%.
    Quantitative,
    /// Both $T_1$ values entered and recovery ≥ 99.3% (≥ 5 × $T_1$ at 90°) with bias < 1.0%.
    Caution,
    /// Known $T_1$ fails ≥ 99.3% recovery (e.g. < 5 × $T_1$ at 90°) or bias ≥ 1.0%.
    Incomplete,
    /// Delay $d_1$ or at least one $T_1$ (standard or analyte) was not provided.
    Unchecked,
}

/// Steady-state Ernst relaxation evaluation for $T_R = d_1 + \text{AQ}$.
#[derive(Clone, Debug)]
pub struct RelaxationCheck {
    pub status: RelaxationStatus,
    pub recycle_time_s: Option<f64>,
    pub t1_max_s: Option<f64>,
    pub tr_over_t1: Option<f64>,
    pub recovery_std_pct: Option<f64>,
    pub recovery_analyte_pct: Option<f64>,
    pub max_bias_pct: Option<f64>,
    pub message: String,
}

/// Steady-state fractional longitudinal magnetization recovery prior to pulse
/// for recycle time `tr_s`, longitudinal relaxation `t1_s`, and flip angle `flip_deg`.
pub fn steady_state_recovery(tr_s: f64, t1_s: f64, flip_deg: f64) -> f64 {
    let e = (-tr_s / t1_s).exp();
    let cos_a = flip_deg.to_radians().cos();
    let denom = (1.0 - cos_a * e).max(1e-12);
    ((1.0 - e) / denom).clamp(0.0, 1.0)
}

/// Evaluate relaxation-delay adequacy for quantitative NMR.
pub fn check_relaxation(
    d1_s: Option<f64>,
    aq_s: Option<f64>,
    t1_std_s: Option<f64>,
    t1_analyte_s: Option<f64>,
    flip_angle_deg: f64,
) -> RelaxationCheck {
    let d1 = d1_s.filter(|v| v.is_finite() && *v >= 0.0);
    let aq = aq_s.filter(|v| v.is_finite() && *v > 0.0);
    let t1_std = t1_std_s.filter(|v| v.is_finite() && *v > 0.0);
    let t1_an = t1_analyte_s.filter(|v| v.is_finite() && *v > 0.0);
    let flip = if flip_angle_deg.is_finite() && (1.0..=180.0).contains(&flip_angle_deg) {
        flip_angle_deg
    } else {
        90.0
    };

    let (tr, time_label) = match (d1, aq) {
        (Some(d), Some(a)) if d + a > 0.0 => (Some(d + a), "TR"),
        (Some(d), None) if d > 0.0 => (Some(d), "d₁ (AQ unknown)"),
        _ => (None, "TR"),
    };
    let t1_max = match (t1_std, t1_an) {
        (Some(a), Some(b)) => Some(a.max(b)),
        (Some(a), None) | (None, Some(a)) => Some(a),
        (None, None) => None,
    };

    let (Some(tr_s), Some(t1_m)) = (tr, t1_max) else {
        let msg = match (tr, t1_max) {
            (Some(tr_v), None) => format!(
                "{time_label} = {tr_v:.2} s recorded, but standard and analyte T₁ are not entered — enter both T₁ values to verify ≥ 5–7 × T₁."
            ),
            (None, Some(t1_v)) => format!(
                "T₁ = {t1_v:.2} s entered, but d₁ is unknown — verify d₁ + AQ ≥ {:.1} s (5–7 × T₁).",
                5.0 * t1_v
            ),
            (None, None) => {
                "Relaxation delay (d₁) and T₁ values not verified — confirm d₁ + AQ ≥ 5–7 × longest T₁ before claiming quantitative purity."
                    .into()
            }
            _ => unreachable!(),
        };
        return RelaxationCheck {
            status: RelaxationStatus::Unchecked,
            recycle_time_s: tr,
            t1_max_s: t1_max,
            tr_over_t1: None,
            recovery_std_pct: None,
            recovery_analyte_pct: None,
            max_bias_pct: None,
            message: msg,
        };
    };

    let ratio = tr_s / t1_m;
    let rec_std = t1_std.map(|t| steady_state_recovery(tr_s, t, flip) * 100.0);
    let rec_an = t1_an.map(|t| steady_state_recovery(tr_s, t, flip) * 100.0);
    let max_bias_pct = match (rec_an, rec_std) {
        (Some(ra), Some(rs)) => ((ra / rs.max(1e-9)) - 1.0).abs() * 100.0,
        (Some(r), None) | (None, Some(r)) => (100.0 - r).abs(),
        (None, None) => 0.0,
    };
    let min_rec = match (rec_an, rec_std) {
        (Some(a), Some(b)) => a.min(b),
        (Some(a), None) | (None, Some(a)) => a,
        (None, None) => 100.0,
    };
    let both_t1 = t1_std.is_some() && t1_an.is_some();

    let (status, message) = if min_rec < 99.3 || max_bias_pct >= 1.0 {
        (
            RelaxationStatus::Incomplete,
            format!(
                "Incomplete relaxation: {time_label} = {tr_s:.2} s ({ratio:.1} × T₁; min recovery {min_rec:.1}%, systematic bias up to {max_bias_pct:.2}% at {flip:.0}° pulse) — increase d₁ or verify T₁ (≥ {:.1} s for 5 × T₁ at 90°).",
                5.0 * t1_m
            ),
        )
    } else if !both_t1 {
        let missing = if t1_an.is_none() {
            "analyte T₁"
        } else {
            "standard T₁"
        };
        (
            RelaxationStatus::Unchecked,
            format!(
                "Partial check only ({time_label} = {tr_s:.2} s, {ratio:.1} × entered T₁, recovery {min_rec:.2}% at {flip:.0}°) — enter {missing} before claiming quantitative relaxation."
            ),
        )
    } else if min_rec >= 99.9 && max_bias_pct < 0.1 {
        (
            RelaxationStatus::Quantitative,
            format!(
                "Quantitative relaxation: {time_label} = {tr_s:.2} s ({ratio:.1} × T₁, min recovery {min_rec:.2}%, est. bias ≤ {max_bias_pct:.2}% at {flip:.0}° pulse)."
            ),
        )
    } else {
        (
            RelaxationStatus::Caution,
            format!(
                "Borderline relaxation: {time_label} = {tr_s:.2} s ({ratio:.1} × T₁, min recovery {min_rec:.2}%, est. bias {max_bias_pct:.2}% at {flip:.0}° pulse) — ≥ 7 × T₁ ({:.1} s at 90°) recommended for <0.1% bias.",
                7.0 * t1_m
            ),
        )
    };

    RelaxationCheck {
        status,
        recycle_time_s: Some(tr_s),
        t1_max_s: Some(t1_m),
        tr_over_t1: Some(ratio),
        recovery_std_pct: rec_std,
        recovery_analyte_pct: rec_an,
        max_bias_pct: Some(max_bias_pct),
        message,
    }
}

/// Complete qNMR assay inputs.
#[derive(Clone, Debug)]
pub struct QnmrInput {
    pub nucleus: String,
    pub experiment: String,
    pub standard_name: String,
    pub standard_ppm: Option<f64>,
    pub standard_window_ppm: Option<[f64; 2]>,
    pub standard_area: f64,
    pub standard_n: f64,
    pub standard_mw: Option<f64>,
    pub standard_mass_mg: Option<f64>,
    pub standard_purity_pct: f64,
    pub standard_purity_u_pct: f64,
    pub analyte_name: String,
    /// One or more `(area, n_nuclei)` analyte signals (averaged when multiple are provided).
    pub analyte_signals: Vec<(f64, f64)>,
    /// Optional audit metadata `(center_ppm, [lo_ppm, hi_ppm])` matching `analyte_signals`.
    pub analyte_windows: Vec<(f64, [f64; 2])>,
    pub analyte_mw: Option<f64>,
    pub sample_mass_mg: Option<f64>,
    /// Balance standard uncertainty ($k = 1$, mg) applied to each weighing.
    pub balance_u_mg: f64,
    /// Relative standard uncertainty ($k = 1$, %) assigned to each integral area.
    pub integral_rel_u_pct: f64,
    pub d1_s: Option<f64>,
    pub aq_s: Option<f64>,
    pub t1_std_s: Option<f64>,
    pub t1_analyte_s: Option<f64>,
    pub flip_angle_deg: f64,
    /// Optional theoretical analyte amount (mmol) for NMR reaction yield %.
    pub theoretical_mmol: Option<f64>,
    /// Integral boundary / baseline / overlap warnings forwarded from the spectrum.
    pub integral_warnings: Vec<String>,
}

/// Share of total combined squared relative uncertainty contributed by one input term.
#[derive(Clone, Debug, PartialEq)]
pub struct UncertaintyContributor {
    pub label: &'static str,
    pub share_pct: f64,
}

/// Evaluated qNMR assay output with GUM propagated uncertainties and guards.
#[derive(Clone, Debug)]
pub struct QnmrResult {
    /// Molar ratio $n_x / n_{\text{std}}$.
    pub molar_ratio: f64,
    pub molar_ratio_u: f64,
    pub molar_ratio_expanded_u: f64,
    /// Analyte molar fraction vs. standard: $100 \cdot R / (1 + R)$.
    pub mol_percent: f64,
    /// Individual molar ratios per analyte signal (length == `analyte_signals.len()`).
    pub per_signal_ratios: Vec<f64>,
    /// Analyte amount in mmol (when $m_{\text{std}}$ and $M_{\text{std}}$ are provided).
    pub analyte_mmol: Option<f64>,
    pub analyte_mmol_u: Option<f64>,
    /// Analyte mass in mg (when $m_{\text{std}}$, $M_{\text{std}}$, and $M_x$ are provided).
    pub analyte_mass_mg: Option<f64>,
    pub analyte_mass_u_mg: Option<f64>,
    /// Reaction yield % (when `theoretical_mmol` and `analyte_mmol` are available).
    pub yield_pct: Option<f64>,
    pub yield_expanded_u_pct: Option<f64>,
    /// Internal-standard purity % w/w (when $m_x, m_{\text{std}}, M_x, M_{\text{std}}$ are all provided).
    pub purity_pct: Option<f64>,
    pub purity_u_pct: Option<f64>,
    pub purity_expanded_u_pct: Option<f64>,
    /// GUM coverage factor $k$ for the primary output (~95% confidence via Welch–Satterthwaite
    /// Student's $t$ when small-sample empirical scatter dominates, else $k = 2.0$).
    pub coverage_k: f64,
    /// Effective degrees of freedom when Type A scatter across analyte signals dominates.
    pub effective_dof: Option<f64>,
    /// Dominant variance shares (summing to 100%).
    pub contributors: Vec<UncertaintyContributor>,
    pub relaxation: RelaxationCheck,
    pub warnings: Vec<String>,
}

/// Evaluate qNMR molar ratio, reaction yield, and/or internal-standard purity (% w/w)
/// with first-order GUM uncertainty propagation and relaxation/acquisition guards.
pub fn evaluate(input: &QnmrInput) -> Result<QnmrResult> {
    if !input.standard_area.is_finite() || input.standard_area <= 0.0 {
        return Err("Internal standard integral area must be positive.".into());
    }
    if !input.standard_n.is_finite() || input.standard_n <= 0.0 {
        return Err("Internal standard nuclei count (N_std) must be positive.".into());
    }
    if input.analyte_signals.is_empty() {
        return Err("Select at least one analyte signal for qNMR.".into());
    }
    if !input.standard_purity_pct.is_finite()
        || !(0.01..=100.0).contains(&input.standard_purity_pct)
    {
        return Err("Standard purity must be between 0.01% and 100%.".into());
    }
    if !input.standard_purity_u_pct.is_finite() || input.standard_purity_u_pct < 0.0 {
        return Err("Standard purity uncertainty must be non-negative.".into());
    }
    if !input.balance_u_mg.is_finite() || input.balance_u_mg < 0.0 {
        return Err("Balance uncertainty must be non-negative.".into());
    }
    if !input.integral_rel_u_pct.is_finite() || input.integral_rel_u_pct < 0.0 {
        return Err("Integral relative uncertainty must be non-negative.".into());
    }

    let std_per_h = input.standard_area / input.standard_n;
    let mut per_signal_ratios = Vec::with_capacity(input.analyte_signals.len());
    for &(area, n) in &input.analyte_signals {
        if !area.is_finite() || area <= 0.0 {
            return Err("All analyte integral areas must be positive.".into());
        }
        if !n.is_finite() || n <= 0.0 {
            return Err("All analyte nuclei counts (N_x) must be positive.".into());
        }
        per_signal_ratios.push((area / n) / std_per_h);
    }

    let k_sig = per_signal_ratios.len() as f64;
    let molar_ratio = per_signal_ratios.iter().sum::<f64>() / k_sig;
    let mol_percent = 100.0 * molar_ratio / (1.0 + molar_ratio);

    // Relative standard uncertainty of the integral ratio:
    // Use max(nominal averaged integral variance, empirical SE^2) so repeatability is never
    // double-counted when scatter dominates, while retaining the nominal floor if signals agree tightly.
    let rel_u_int = input.integral_rel_u_pct / 100.0;
    let var_ix_nom = (rel_u_int * rel_u_int) / k_sig;
    let var_istd = rel_u_int * rel_u_int;
    let var_empirical = if per_signal_ratios.len() >= 2 {
        let s2 = per_signal_ratios
            .iter()
            .map(|&r| (r - molar_ratio).powi(2))
            .sum::<f64>()
            / (k_sig - 1.0);
        // Standard error of the mean squared, normalized by molar_ratio^2
        (s2 / k_sig) / (molar_ratio * molar_ratio)
    } else {
        0.0
    };
    let use_emp = per_signal_ratios.len() >= 2 && var_empirical > var_ix_nom;
    let var_ix = if use_emp { var_empirical } else { var_ix_nom };
    let dof_emp = use_emp.then_some(k_sig - 1.0);
    let var_ratio = var_ix + var_istd;
    let rel_u_ratio = var_ratio.sqrt();
    let (k_ratio, dof_ratio) = coverage_factor(
        var_ratio,
        if use_emp { var_empirical } else { 0.0 },
        dof_emp,
    );
    let molar_ratio_u = molar_ratio * rel_u_ratio;
    let molar_ratio_expanded_u = k_ratio * molar_ratio_u;

    let mut warnings = Vec::new();
    // Non-quantitative 13C / 31P decoupling guard
    let nuc = input.nucleus.trim_start_matches('^');
    let exp_lc = input.experiment.to_ascii_lowercase();
    let is_invgate = exp_lc.contains("zgig")
        || exp_lc.contains("invgate")
        || exp_lc.contains("ig13c")
        || exp_lc.contains("inverse-gated");
    if nuc.eq_ignore_ascii_case("13C") && !is_invgate {
        warnings.push(
            "¹³C spectrum does not show inverse-gated decoupling (zgig) — NOE and long ¹³C T₁ values typically invalidate routine ¹³C qNMR."
                .into(),
        );
    } else if nuc.eq_ignore_ascii_case("31P") && !is_invgate && exp_lc != "zg" && exp_lc != "zg30" {
        warnings.push(
            "³¹P spectrum does not show inverse-gated decoupling (zgig) — power-gated ¹H decoupling (zgpg) introduces ¹H→³¹P NOE distortion."
                .into(),
        );
    }
    if per_signal_ratios.len() >= 2 {
        let rsd_pct = (var_empirical * k_sig).sqrt() * 100.0;
        if rsd_pct > 2.5 {
            warnings.push(format!(
                "Analyte signals disagree by {rsd_pct:.1}% RSD — check overlap, impurities, or differential T₁ relaxation."
            ));
        }
    }

    let relaxation = check_relaxation(
        input.d1_s,
        input.aq_s,
        input.t1_std_s,
        input.t1_analyte_s,
        input.flip_angle_deg,
    );
    if !matches!(relaxation.status, RelaxationStatus::Quantitative) {
        warnings.push(relaxation.message.clone());
    }
    for w in &input.integral_warnings {
        if !w.trim().is_empty() {
            warnings.push(w.clone());
        }
    }

    // Optional molar amount (mmol) from weighed standard
    let m_std = input.standard_mass_mg.filter(|v| v.is_finite() && *v > 0.0);
    let mw_std = input.standard_mw.filter(|v| v.is_finite() && *v > 0.0);
    let mw_x = input.analyte_mw.filter(|v| v.is_finite() && *v > 0.0);
    let m_x = input.sample_mass_mg.filter(|v| v.is_finite() && *v > 0.0);

    let var_m_std = m_std.map_or(0.0, |m| (input.balance_u_mg / m).powi(2));
    let var_m_x = m_x.map_or(0.0, |m| (input.balance_u_mg / m).powi(2));
    let var_p_std = (input.standard_purity_u_pct / input.standard_purity_pct).powi(2);
    // Negligible atomic-weight relative uncertainty (~0.01% conservative IUPAC interval)
    let var_mw = 1e-8;

    let emp_var_term = if use_emp { var_empirical } else { 0.0 };
    let var_mmol = var_ix + var_istd + var_m_std + var_p_std + var_mw;
    let (k_mmol, dof_mmol) = coverage_factor(var_mmol, emp_var_term, dof_emp);

    let (analyte_mmol, analyte_mmol_u) = if let (Some(ms), Some(mws)) = (m_std, mw_std) {
        // mg / (g/mol) = mmol!
        let n_std_mmol = (ms / mws) * (input.standard_purity_pct / 100.0);
        let n_x = n_std_mmol * molar_ratio;
        (Some(n_x), Some(n_x * var_mmol.sqrt()))
    } else {
        (None, None)
    };

    let (analyte_mass_mg, analyte_mass_u_mg) = if let (Some(nx), Some(mwx)) = (analyte_mmol, mw_x) {
        let mass = nx * mwx;
        let rel_u = (var_mmol + var_mw).sqrt();
        (Some(mass), Some(mass * rel_u))
    } else {
        (None, None)
    };

    let (yield_pct, yield_expanded_u_pct) = if let (Some(nx), Some(n_theo)) = (
        analyte_mmol,
        input.theoretical_mmol.filter(|v| v.is_finite() && *v > 0.0),
    ) {
        let y = 100.0 * nx / n_theo;
        (Some(y), Some(k_mmol * y * var_mmol.sqrt()))
    } else {
        (None, None)
    };

    let var_purity = var_ix + var_istd + var_m_std + var_m_x + var_p_std + 2.0 * var_mw;
    let (k_purity, dof_purity) = coverage_factor(var_purity, emp_var_term, dof_emp);
    let (purity_pct, purity_u_pct, purity_expanded_u_pct) = if let (Some(mass_x), Some(sample_mg)) =
        (analyte_mass_mg, m_x)
    {
        let p = 100.0 * mass_x / sample_mg;
        let u = p * var_purity.sqrt();
        let big_u = k_purity * u;
        if p > 100.0 + big_u {
            warnings.push(format!(
                "Calculated purity ({p:.2}%) exceeds 100% — check molar masses, N counts, overlapping impurities, or differential T₁ saturation."
            ));
        }
        (Some(p), Some(u), Some(big_u))
    } else {
        (None, None, None)
    };

    let (coverage_k, effective_dof) = if purity_pct.is_some() {
        (k_purity, dof_purity)
    } else if analyte_mmol.is_some() {
        (k_mmol, dof_mmol)
    } else {
        (k_ratio, dof_ratio)
    };

    // Build sorted variance-share breakdown for whichever quantity is primary (purity > mmol > ratio)
    let ix_label = if use_emp {
        "Analyte signal scatter (I_x)"
    } else {
        "Analyte integral (I_x)"
    };
    let raw_terms: Vec<(&'static str, f64)> = if purity_pct.is_some() {
        vec![
            (ix_label, var_ix),
            ("Standard integral (I_std)", var_istd),
            ("Standard mass (m_std)", var_m_std),
            ("Sample mass (m_x)", var_m_x),
            ("Standard purity (P_std)", var_p_std),
        ]
    } else if analyte_mmol.is_some() {
        vec![
            (ix_label, var_ix),
            ("Standard integral (I_std)", var_istd),
            ("Standard mass (m_std)", var_m_std),
            ("Standard purity (P_std)", var_p_std),
        ]
    } else {
        vec![(ix_label, var_ix), ("Standard integral (I_std)", var_istd)]
    };
    let total_var: f64 = raw_terms.iter().map(|(_, v)| *v).sum();
    let mut contributors: Vec<UncertaintyContributor> = if total_var > 0.0 {
        raw_terms
            .into_iter()
            .filter(|(_, v)| *v > 0.0)
            .map(|(label, v)| UncertaintyContributor {
                label,
                share_pct: 100.0 * v / total_var,
            })
            .collect()
    } else {
        Vec::new()
    };
    contributors.sort_by(|a, b| b.share_pct.total_cmp(&a.share_pct));

    Ok(QnmrResult {
        molar_ratio,
        molar_ratio_u,
        molar_ratio_expanded_u,
        mol_percent,
        per_signal_ratios,
        analyte_mmol,
        analyte_mmol_u,
        analyte_mass_mg,
        analyte_mass_u_mg,
        yield_pct,
        yield_expanded_u_pct,
        purity_pct,
        purity_u_pct,
        purity_expanded_u_pct,
        coverage_k,
        effective_dof,
        contributors,
        relaxation,
        warnings,
    })
}

/// Format an auditable, copy-ready qNMR assay summary for lab notebooks, SI text, or reports.
pub fn format_summary(input: &QnmrInput, res: &QnmrResult) -> String {
    let mut out = String::new();
    let std_name = if input.standard_name.trim().is_empty() {
        "internal standard"
    } else {
        input.standard_name.trim()
    };
    let an_name = if input.analyte_name.trim().is_empty() {
        "analyte"
    } else {
        input.analyte_name.trim()
    };
    let k_note = match res.effective_dof {
        Some(dof) if dof <= 30.0 => {
            format!("k = {:.2}, ν_eff = {:.1}, ~95% CI", res.coverage_k, dof)
        }
        _ => format!("k = {:.2}, ~95% CI", res.coverage_k),
    };
    if let (Some(p), Some(u2)) = (res.purity_pct, res.purity_expanded_u_pct) {
        let _ = writeln!(
            out,
            "qNMR purity ({an_name} vs. {std_name}): {p:.2} ± {u2:.2}% w/w ({k_note}; u = {:.2}%)",
            res.purity_u_pct.unwrap_or(0.0)
        );
    } else {
        let _ = writeln!(
            out,
            "qNMR molar ratio ({an_name} / {std_name}): {:.4} ± {:.4} ({k_note}; {:.2} mol%)",
            res.molar_ratio, res.molar_ratio_expanded_u, res.mol_percent
        );
    }
    if let (Some(mmol), Some(u_mmol)) = (res.analyte_mmol, res.analyte_mmol_u) {
        let _ = write!(
            out,
            "Analyte amount: {mmol:.4} ± {:.4} mmol (k = {:.2})",
            res.coverage_k * u_mmol,
            res.coverage_k
        );
        if let (Some(mg), Some(u_mg)) = (res.analyte_mass_mg, res.analyte_mass_u_mg) {
            let _ = write!(out, " ({mg:.2} ± {:.2} mg)", res.coverage_k * u_mg);
        }
        if let (Some(y), Some(uy)) = (res.yield_pct, res.yield_expanded_u_pct) {
            let _ = write!(out, " · Yield: {y:.1} ± {uy:.1}%");
        }
        out.push('\n');
    }

    let _ = write!(out, "Standard: {std_name}");
    if let Some(p) = input.standard_ppm {
        let _ = write!(out, " at {p:.3} ppm");
    }
    if let Some([lo, hi]) = input.standard_window_ppm {
        let _ = write!(out, " [{hi:.3}..{lo:.3} ppm]");
    }
    let _ = write!(
        out,
        " · area {:.6e} · N = {} · P = {:.2} ± {:.2}%",
        input.standard_area,
        input.standard_n,
        input.standard_purity_pct,
        input.standard_purity_u_pct
    );
    if let Some(mw) = input.standard_mw {
        let _ = write!(out, " · MW = {mw:.2} g/mol");
    }
    if let Some(m) = input.standard_mass_mg {
        let _ = write!(out, " · m = {m:.3} mg");
    }
    out.push('\n');

    let _ = write!(out, "Analyte: {an_name}");
    if let Some(mw) = input.analyte_mw {
        let _ = write!(out, " · MW = {mw:.2} g/mol");
    }
    if let Some(m) = input.sample_mass_mg {
        let _ = write!(out, " · sample mass = {m:.3} mg");
    }
    if let Some(th) = input.theoretical_mmol {
        let _ = write!(out, " · theoretical = {th:.4} mmol");
    }
    out.push('\n');

    for (i, (&(area, n), &ratio)) in input
        .analyte_signals
        .iter()
        .zip(&res.per_signal_ratios)
        .enumerate()
    {
        let _ = write!(out, "  Signal #{}", i + 1);
        if let Some(&(ppm, [lo, hi])) = input.analyte_windows.get(i) {
            let _ = write!(out, " ({ppm:.3} ppm [{hi:.3}..{lo:.3}])");
        }
        let _ = writeln!(
            out,
            ": area {:.6e} · N = {} · n_x/n_std = {ratio:.4}",
            area, n
        );
    }

    let _ = writeln!(
        out,
        "Uncertainty inputs: balance u = {:.3} mg, integral rel. u = {:.2}%",
        input.balance_u_mg, input.integral_rel_u_pct
    );
    if !res.contributors.is_empty() {
        let top = res
            .contributors
            .iter()
            .take(4)
            .map(|c| format!("{} ({:.0}%)", c.label, c.share_pct))
            .collect::<Vec<_>>()
            .join(", ");
        let _ = writeln!(out, "Uncertainty budget: {top}");
    }
    let _ = writeln!(
        out,
        "Relaxation check (d₁ = {}, AQ = {}, T₁ std = {}, T₁ analyte = {}, flip = {:.0}°): {}",
        input
            .d1_s
            .map_or_else(|| "—".to_owned(), |v| format!("{v:.2} s")),
        input
            .aq_s
            .map_or_else(|| "—".to_owned(), |v| format!("{v:.2} s")),
        input
            .t1_std_s
            .map_or_else(|| "—".to_owned(), |v| format!("{v:.2} s")),
        input
            .t1_analyte_s
            .map_or_else(|| "—".to_owned(), |v| format!("{v:.2} s")),
        input.flip_angle_deg,
        res.relaxation.message
    );
    for w in &res.warnings {
        if w != &res.relaxation.message {
            let _ = writeln!(out, "Warning: {w}");
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure;

    #[test]
    fn purity_and_gum_uncertainty_match_analytical_reference() {
        // Textbook qNMR purity calculation (Pauli et al. equation):
        // Analyte MW = 200.0 g/mol, N_x = 2, I_x = 1.90, m_x = 10.00 mg
        // Standard (DMSO2) MW = 94.13 g/mol, N_std = 6, I_std = 6.00, m_std = 5.00 mg, P_std = 99.94%
        // Expected P_x = (1.90/6.00) * (6/2) * (200.0/94.13) * (5.00/10.00) * 99.94
        //              = 0.95 * 1.062360565 * 99.94 = 100.8637% -> wait let's pick m_x = 11.0 mg -> 91.6943%
        let input = QnmrInput {
            nucleus: "1H".into(),
            experiment: "zg30".into(),
            standard_name: "Dimethyl sulfone".into(),
            standard_ppm: Some(3.00),
            standard_window_ppm: Some([2.95, 3.05]),
            standard_area: 6.00,
            standard_n: 6.0,
            standard_mw: Some(94.13),
            standard_mass_mg: Some(5.00),
            standard_purity_pct: 99.94,
            standard_purity_u_pct: 0.05,
            analyte_name: "Sample".into(),
            analyte_signals: vec![(1.90, 2.0)],
            analyte_windows: vec![(4.12, [4.05, 4.19])],
            analyte_mw: Some(200.0),
            sample_mass_mg: Some(11.00),
            balance_u_mg: 0.02,
            integral_rel_u_pct: 0.5,
            d1_s: Some(30.0),
            aq_s: Some(4.0),
            t1_std_s: Some(4.0),
            t1_analyte_s: Some(3.5),
            flip_angle_deg: 90.0,
            theoretical_mmol: Some(0.06),
            integral_warnings: vec![],
        };
        let res = evaluate(&input).expect("valid qNMR");
        let expected_p = (1.90 / 6.00) * (6.0 / 2.0) * (200.0 / 94.13) * (5.0 / 11.0) * 99.94;
        assert!((res.purity_pct.unwrap() - expected_p).abs() < 1e-6);

        // Verify GUM combined relative standard uncertainty analytically:
        let rel_u = (0.005_f64.powi(2)
            + 0.005_f64.powi(2)
            + (0.02 / 5.0_f64).powi(2)
            + (0.02 / 11.0_f64).powi(2)
            + (0.05 / 99.94_f64).powi(2)
            + 2e-8)
            .sqrt();
        assert!((res.purity_u_pct.unwrap() - expected_p * rel_u).abs() < 1e-6);
        assert!((res.coverage_k - 2.0).abs() < 1e-9);
        assert!(
            (res.purity_expanded_u_pct.unwrap() - 2.0 * res.purity_u_pct.unwrap()).abs() < 1e-9
        );
        assert_eq!(res.relaxation.status, RelaxationStatus::Quantitative);
        assert!(res.yield_pct.is_some());
        let share_sum: f64 = res.contributors.iter().map(|c| c.share_pct).sum();
        assert!((share_sum - 100.0).abs() < 1e-6);
        let summary = format_summary(&input, &res);
        assert!(summary.contains("3.000 ppm"));
        assert!(summary.contains("4.120 ppm"));
        assert!(summary.contains("MW = 200.00"));
        assert!(summary.contains("sample mass = 11.000 mg"));
    }

    #[test]
    fn relaxation_guard_flags_short_d1_missing_analyte_t1_and_13c_31p_without_zgig() {
        let short_d1 = QnmrInput {
            nucleus: "13C".into(),
            experiment: "zgpg30".into(),
            standard_name: "TMB".into(),
            standard_ppm: Some(100.0),
            standard_window_ppm: None,
            standard_area: 3.0,
            standard_n: 3.0,
            standard_mw: Some(168.19),
            standard_mass_mg: Some(10.0),
            standard_purity_pct: 99.9,
            standard_purity_u_pct: 0.05,
            analyte_name: "Sample".into(),
            analyte_signals: vec![(5.0, 2.0)],
            analyte_windows: vec![],
            analyte_mw: Some(150.0),
            sample_mass_mg: Some(10.0),
            balance_u_mg: 0.02,
            integral_rel_u_pct: 0.5,
            d1_s: Some(2.0),
            aq_s: Some(1.0),
            t1_std_s: Some(4.0),
            t1_analyte_s: Some(12.0),
            flip_angle_deg: 90.0,
            theoretical_mmol: None,
            integral_warnings: vec![],
        };
        let res = evaluate(&short_d1).unwrap();
        assert_eq!(res.relaxation.status, RelaxationStatus::Incomplete);
        assert!(res.warnings.iter().any(|w| w.contains("inverse-gated")));
        assert!(
            res.warnings
                .iter()
                .any(|w| w.contains("Incomplete relaxation"))
        );
        assert!(res.warnings.iter().any(|w| w.contains("exceeds 100%")));

        // B1: Missing analyte T1 MUST NOT pass as Quantitative even if d1 = 30 s and std T1 = 4 s
        let partial = check_relaxation(Some(30.0), None, Some(4.0), None, 90.0);
        assert_eq!(partial.status, RelaxationStatus::Unchecked);
        assert!(partial.message.contains("analyte T₁"));
        assert!(partial.message.contains("d₁ (AQ unknown)"));

        // I3: 31P power-gated (zgpg30) warns about NOE distortion
        let mut p31 = short_d1.clone();
        p31.nucleus = "31P".into();
        p31.experiment = "zgpg30".into();
        let res_p31 = evaluate(&p31).unwrap();
        assert!(
            res_p31
                .warnings
                .iter()
                .any(|w| w.contains("³¹P") && w.contains("NOE"))
        );
    }

    #[test]
    fn two_signal_scatter_widens_welch_satterthwaite_k_without_double_counting() {
        let input = QnmrInput {
            nucleus: "1H".into(),
            experiment: "zg".into(),
            standard_name: "DMSO2".into(),
            standard_ppm: Some(3.0),
            standard_window_ppm: None,
            standard_area: 6.0,
            standard_n: 6.0,
            standard_mw: None,
            standard_mass_mg: None,
            standard_purity_pct: 99.9,
            standard_purity_u_pct: 0.05,
            analyte_name: "Sample".into(),
            analyte_signals: vec![(2.00, 2.0), (3.18, 3.0)],
            analyte_windows: vec![],
            analyte_mw: None,
            sample_mass_mg: None,
            balance_u_mg: 0.02,
            integral_rel_u_pct: 0.5,
            d1_s: Some(30.0),
            aq_s: Some(4.0),
            t1_std_s: Some(4.0),
            t1_analyte_s: Some(4.0),
            flip_angle_deg: 90.0,
            theoretical_mmol: None,
            integral_warnings: vec![],
        };
        let res = evaluate(&input).unwrap();
        assert!(
            res.coverage_k > 10.0,
            "expected widened k, got {}",
            res.coverage_k
        );
        assert!(res.effective_dof.is_some_and(|d| d < 2.0));
        let expected_rel_u = ((0.03 / 1.03_f64).powi(2) + 0.005_f64.powi(2)).sqrt();
        assert!((res.molar_ratio_u - 1.03 * expected_rel_u).abs() < 1e-6);
    }

    #[test]
    fn molar_mass_honors_exact_isotopes_and_lanthanides() {
        let m = structure::parse("CC(=O)CC(=O)OCC").unwrap();
        let mw = molar_mass(&m).unwrap();
        assert!((mw - 130.1418).abs() < 0.01, "got {mw}");

        let dmso_d6 = structure::parse("[2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]").unwrap();
        let mw_d6 = molar_mass(&dmso_d6).unwrap();
        assert!((mw_d6 - 84.170).abs() < 0.02, "DMSO-d6 MW got {mw_d6}");

        assert!(atomic_weight("Tc").is_some());
        assert!(atomic_weight("Gd").is_some());
        assert!(atomic_weight("Yb").is_some());
        assert!(atomic_weight("Lu").is_some());
    }
}
