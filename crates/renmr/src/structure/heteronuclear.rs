//! Conservative one-site hypotheses for the high-field heteronuclear fitter.
//! Connectivity supplies counts and links. Neither chemical shifts nor
//! coupling magnitudes are inferred from a compound name or drawing.
use super::{Molecule, is_metal};
use crate::{
    Result,
    spin::{Spin, System, heteronuclear::PassiveGroup},
};

#[derive(Clone, Debug)]
pub struct Model {
    /// One observed site. Its multiplicity is the number of equivalent nuclei.
    pub active: System,
    /// Drawing IDs for the observed site. A hydrogen without its own vertex
    /// uses its parent's ID. Use spin counts, not ID counts, for multiplicity.
    pub active_ids: Vec<u64>,
    pub passive: Vec<PassiveGroup>,
    /// Drawing IDs in passive group order, with the same hydrogen convention.
    pub passive_ids: Vec<Vec<u64>>,
    pub passive_nuclei: Vec<&'static str>,
    /// Common bound scale for the passive magnitudes in Hz.
    pub passive_sigma_hz: f64,
    /// For a hydride with other proton environments, pass only the isolated
    /// hydride multiplet to the fit. A whole-trace match could select a ligand.
    pub requires_window: bool,
    /// Invalidate assignments and highlights when the drawing changes.
    pub revision: String,
    pub warnings: Vec<String>,
}

/// Build a hypothesis for [crate::spin::heteronuclear::fit] on the intended
/// spectral window. Supply its ppm samples and the observed frequency in MHz.
/// The site starts at the window midpoint with half the span as its search
/// scale. All J values start at zero. The loose 500 Hz scale lets both small
/// and large splittings compete with the decoupled hypothesis.
///
/// Supports a single phosphorus center, terminal P–F and P–H, and one
/// directly coordinated metal with a single terminal fluoride or hydride.
/// For ¹H only the metal hydride is targeted. For ¹⁹F only the link to ³¹P
/// is fitted. Check [Model::requires_window] and [Model::warnings] before use.
/// The drawing alone cannot establish equivalence, exchange, decoupling,
/// metal isotope effects or whether the sample is diamagnetic.
pub fn model(molecule: &Molecule, nucleus: &str, ppm: &[f64], mhz: f64) -> Result<Model> {
    let (Some(first), Some(last)) = (ppm.first(), ppm.last()) else {
        return Err("Select a nonempty ppm window.".into());
    };
    model_window(molecule, nucleus, [*first, *last], ppm.len(), mhz)
}

/// Build the same model directly from the endpoints of a uniform spectrum.
/// Both endpoints must refer to included samples.
pub fn model_window(
    molecule: &Molecule,
    nucleus: &str,
    [first, last]: [f64; 2],
    points: usize,
    mhz: f64,
) -> Result<Model> {
    let nucleus = crate::canonical_nucleus(nucleus);
    if !matches!(nucleus, "31P" | "19F" | "1H") {
        return Err("Select ³¹P, ¹⁹F or a ¹H metal hydride.".into());
    }
    if points < 32 || !mhz.is_finite() || mhz <= 0. {
        return Err("Supply at least 32 samples and a positive observed frequency in MHz.".into());
    }
    let span = (last - first).abs();
    if !span.is_finite() || span == 0. {
        return Err("Select a nonempty ppm window.".into());
    }
    let atoms = &molecule.atoms;
    let mut graph = vec![vec![]; atoms.len()];
    for b in &molecule.bonds {
        if b.a >= atoms.len() || b.b >= atoms.len() {
            return Err("Missing bond endpoint in the drawing.".into());
        }
        graph[b.a].push((b.b, b.order));
        graph[b.b].push((b.a, b.order));
    }

    // Select the fragment by observed nuclei before looking for a P center.
    // For example a phosphonium counterion competes on ³¹P but not on ¹⁹F.
    let observed: Vec<_> = atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| {
            let selected = match nucleus {
                "31P" => a.element == "P",
                "19F" => a.element == "F",
                _ => {
                    is_metal(&a.element)
                        && (a.hydrogens > 0
                            || graph[i].iter().any(|&(j, _)| atoms[j].element == "H"))
                }
            };
            selected.then_some(i)
        })
        .collect();
    let &root = observed.first().ok_or(match nucleus {
        "31P" => "Draw a phosphorus center to fit ³¹P.",
        "19F" => "Draw the terminal fluorine atoms to fit ¹⁹F.",
        _ => "Draw a terminal metal–H bond or specify a bracket hydride such as [RuH].",
    })?;
    let mut member = vec![false; atoms.len()];
    member[root] = true;
    let mut fragment = vec![root];
    let mut next = 0;
    while next < fragment.len() {
        let cur = fragment[next];
        for &(i, _) in &graph[cur] {
            if !member[i] {
                fragment.push(i);
                member[i] = true;
            }
        }
        for att in &molecule.attachments {
            if att.endpoint == Some(cur) {
                for &m in &att.members {
                    if !member[m] {
                        fragment.push(m);
                        member[m] = true;
                    }
                }
            } else if att.members.contains(&cur)
                && let Some(ep) = att.endpoint
                && !member[ep]
            {
                fragment.push(ep);
                member[ep] = true;
            }
        }
        next += 1;
    }
    if observed.iter().any(|&i| !member[i]) {
        return Err("Several fragments contain candidate observed sites. Select one fragment and its isolated pattern.".into());
    }
    let mut phosphorus = None;
    let mut metal = None;
    let mut fluorines = vec![];
    for &i in &fragment {
        let a = &atoms[i];
        if !matches!(
            (a.element.as_str(), a.isotope),
            (_, 0) | ("H", 1) | ("P", 31) | ("F", 19) | ("C", 12) | ("O", 16)
        ) {
            return Err(format!(
                "Check the isotope label at {}{}. Additional labeled nuclei require an explicit spin model.",
                a.element, a.id
            ));
        }
        if a.element == "P" && phosphorus.replace(i).is_some() {
            return Err("Several phosphorus centers may give distinct or shared couplings. Supply their spin model explicitly.".into());
        }
        if is_metal(&a.element) && metal.replace(i).is_some() {
            return Err("Multiple metal centers require an explicit coordination model.".into());
        }
        if a.element == "F" {
            fluorines.push(i);
        }
    }
    let p = phosphorus.ok_or(
        "A phosphorus center in the same fragment is required. Check the P–F or P–metal bond.",
    )?;
    let bound = metal.filter(|&m| graph[p].iter().any(|&(j, o)| j == m && matches!(o, 1 | 5)));
    if metal != bound {
        return Err("Only a single directly coordinated P–metal bond is supported.".into());
    }
    // Exclude e.g. PF₅, where axial and equatorial positions need not be
    // equivalent. A P–metal donor bond is separate from the three ligands.
    let ligands: Vec<_> = graph[p]
        .iter()
        .copied()
        .filter(|&(i, _)| Some(i) != bound)
        .collect();
    let coordination = ligands.len() + atoms[p].hydrogens;
    let single = ligands.iter().all(|&(_, order)| order == 1);
    let pf6 = bound.is_none()
        && atoms[p].charge == -1
        && ligands.len() == 6
        && single
        && ligands.iter().all(|&(i, _)| atoms[i].element == "F");
    let phosphine = atoms[p].charge == 0 && coordination == 3 && single;
    let tetrahedral = bound.is_none()
        && coordination == 4
        && (atoms[p].charge == 1 && single
            || atoms[p].charge == 0
                && ligands.iter().filter(|&&(_, o)| o != 1).count() == 1
                && ligands
                    .iter()
                    .any(|&(i, o)| o == 2 && atoms[i].element == "O"));
    if !(pf6 || phosphine || tetrahedral) {
        return Err(
            "Phosphorus coordination is ambiguous. Check bond orders, charge and ligand counts."
                .into(),
        );
    }

    let mut metal_f = 0;
    for &i in &fluorines {
        match *graph[i].as_slice() {
            [(j, 1)] if j == p => (),
            [(j, 1)] if Some(j) == bound => metal_f += 1,
            _ => {
                return Err(
                    "Only terminal fluorines attached to P or its metal can be grouped.".into(),
                );
            }
        }
    }
    if metal_f > 0 && fluorines.len() > 1 {
        return Err(
            "Metal fluoride positions and direct P–F sites cannot be assumed equivalent.".into(),
        );
    }
    let attached_h = |site: usize| {
        let mut ids = vec![atoms[site].id; atoms[site].hydrogens];
        for &(i, order) in &graph[site] {
            if atoms[i].element == "H" {
                if order != 1 || graph[i].len() != 1 {
                    return Err("Bridging hydrogens require an explicit spin model.");
                }
                ids.push(atoms[i].id);
            }
        }
        Ok(ids)
    };
    let ph = attached_h(p)?;
    let hydride = bound.map(attached_h).transpose()?.unwrap_or_default();
    if hydride.len() > 1 || (!hydride.is_empty() && !ph.is_empty()) {
        return Err("Multiple hydrides or concurrent P–H and metal–H environments require explicit assignments.".into());
    }
    let mut h_ids = if hydride.is_empty() { ph } else { hydride };
    let h_count = h_ids.len();
    h_ids.dedup();
    let f_ids: Vec<_> = fluorines.iter().map(|&i| atoms[i].id).collect();
    // ReShiki and V2000 can encode tetrahedral stereo solely on a
    // wedge, hash or wavy bond. Ignore marks on disconnected ions.
    if (f_ids.len() == 2 || h_count == 2)
        && (fragment.iter().any(|&i| !atoms[i].stereo.is_empty())
            || molecule.bonds.iter().any(|b| {
                member[b.a]
                    && matches!(b.order, 1 | 5)
                    && (matches!(
                        b.display.as_str(),
                        "wedge" | "hash" | "wavy" | "wedge_end" | "hash_end"
                    ) || matches!(b.stereo.as_str(), "1" | "6" | "4"))
            }))
    {
        return Err(
            "Paired substituents may be diastereotopic. Verify their equivalence before grouping."
                .into(),
        );
    }
    let other_h = atoms
        .iter()
        .map(|a| a.hydrogens + usize::from(a.element == "H"))
        .sum::<usize>()
        > h_count;
    let requires_window = nucleus == "1H" && other_h;
    let mut warnings = molecule.warnings.clone();
    if fragment.len() != atoms.len() {
        warnings.push("Disconnected fragments are excluded from the coupling model. Check that the selected signal belongs to the modeled fragment.".into());
    }
    if let Some(i) = bound {
        warnings.push(format!(
            "Check {} coordination, exchange and diamagnetism. Metal isotope couplings, satellites and relaxation effects are omitted. Coupling to the metal itself can give an indistinguishable doublet.",
            atoms[i].element
        ));
    }
    if requires_window {
        warnings.push(
            "Select the entire isolated hydride multiplet. Other ¹H sites are excluded.".into(),
        );
    } else if other_h {
        warnings.push("Ligand proton splittings are omitted. Check proton decoupling and unresolved broadening.".into());
    }
    if (nucleus == "19F" && h_count > 0) || (nucleus == "1H" && !f_ids.is_empty()) {
        warnings.push("Only coupling to phosphorus is modeled on this channel. A ¹H–¹⁹F splitting could mimic phosphorus coupling. Verify the decoupled nuclei.".into());
    }
    if nucleus == "31P" && h_count > 0 && h_count == f_ids.len() {
        warnings.push("If both groups are coupled, interchanging the P–F and P–H splitting magnitudes gives the same pattern. Check selective decoupling before assigning either.".into());
    }
    if f_ids.len() > 1 || h_count > 1 {
        warnings.push("Equivalent terminal nuclei are assumed to share shifts and couplings. Verify solution symmetry.".into());
    }
    warnings.push("Decoupling cannot be inferred from the drawing. Check the acquisition. Other isotopes and long-range couplings are omitted.".into());
    let p_ids = vec![atoms[p].id];
    let mut passive = vec![];
    let mut passive_ids = vec![];
    let mut passive_nuclei = vec![];
    let mut add = |label, count, ids| {
        if count > 0 {
            passive.push(PassiveGroup {
                count,
                couplings: vec![(0, 0.)],
            });
            passive_ids.push(ids);
            passive_nuclei.push(label);
        }
    };
    let (active_ids, count) = if nucleus == "31P" {
        add("19F", f_ids.len(), f_ids);
        add("1H", h_count, h_ids);
        if passive.is_empty() {
            return Err("No terminal P–F, P–H, P–metal–F or P–metal–H path. A phosphorus singlet alone does not establish coupling.".into());
        }
        (p_ids, 1)
    } else {
        add("31P", 1, p_ids);
        if nucleus == "19F" {
            let n = f_ids.len();
            (f_ids, n)
        } else {
            (h_ids, h_count)
        }
    };
    Ok(Model {
        active: System {
            spins: vec![Spin {
                ppm: first.midpoint(last),
                count,
                sigma_ppm: 0.5 * span,
                pinned: false,
                copies: 1,
            }],
            couplings: vec![],
            linewidth_hz: (if nucleus == "1H" { 1.0_f64 } else { 3.0 })
                .max(span * mhz / (points - 1) as f64),
        },
        active_ids,
        passive,
        passive_ids,
        passive_nuclei,
        passive_sigma_hz: 500.,
        requires_window,
        revision: molecule.revision.clone(),
        warnings,
    })
}
