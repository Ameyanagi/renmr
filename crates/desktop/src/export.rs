//! Portable UTF-8 reports and calibrated, full-resolution CSV exports.
use crate::work::{Document, Rankings, Workspace, unassigned_label};
#[cfg(test)]
use renmr::spin;
use renmr::{case::Experiment, structure};
use std::fmt::Write;

impl Document {
    /// Identity of the decoded acquisition. Only compute it on first
    /// inspection or export, never on the hot path for opening planes.
    pub(crate) fn input_id(&self) -> &str {
        self.input_id.get_or_init(|| {
            use renmr::Mode;
            use sha2::{Digest, Sha256};
            let raw = &self.raw;
            let mut hash = Sha256::new();
            hash.update(b"ReNMR input v1\0");
            hash.update([u8::from(raw.processed)]);
            hash.update((raw.axes.len() as u64).to_le_bytes());
            for a in &raw.axes {
                hash.update((a.nucleus.len() as u64).to_le_bytes());
                hash.update(a.nucleus.as_bytes());
                hash.update((a.points as u64).to_le_bytes());
                for v in [a.width_hz, a.frequency_mhz, a.center_ppm, a.delay] {
                    hash.update(v.to_le_bytes());
                }
                let mode = match a.mode {
                    Mode::Direct => 0,
                    Mode::Qf => 1,
                    Mode::States => 2,
                    Mode::StatesTppi => 3,
                    Mode::EchoAntiecho => 4,
                    Mode::Tppi => 5,
                };
                hash.update([mode, u8::from(a.conjugate)]);
            }
            for v in &raw.data {
                hash.update(v.re.to_le_bytes());
                hash.update(v.im.to_le_bytes());
            }
            format!("{:x}", hash.finalize())
        })
    }
}

pub fn encode(
    d: &Document,
    report: bool,
    source: &str,
    results: Option<&Rankings>,
) -> (String, Vec<u8>) {
    if report {
        (
            filename(d, "report.txt"),
            text_report(d, source, results, None).into_bytes(),
        )
    } else {
        (filename(d, "spectrum.csv"), csv(d, None).into_bytes())
    }
}

pub fn workspace_report(w: &Workspace) -> (String, Vec<u8>) {
    let d = &w.docs[w.active];
    let mut report = text_report(d, &w.source, w.results.as_ref(), Some(w));
    if let Some(m) = &d.mixture {
        let fit = &m.fit;
        let model = if fit.refinement.as_ref().is_some_and(|r| r.adjusted) {
            "Refined internal shifts and J. Shift is the mean displacement of the sites."
        } else {
            "Fixed internal shift differences and J."
        };
        writeln!(report, "\nIndependent reference mixture · provisional\n{model} Shift bound ±{} ppm. Relative residual {:.4}%.\nSignal scales depend on acquisition and are not calibrated concentrations.",
            m.max_shift_ppm,100.*fit.relative_error).unwrap();
        if let Some(r) = &fit.refinement {
            writeln!(report, "Common forward phase {:+.4}°. Fixed reference residual {:.4}%. Measured samples unchanged.",
                r.phase_deg, 100. * r.rigid_relative_error).unwrap();
        } else if m.refine_profiles {
            report.push_str("Tested phase and drift. Retained fixed references.\n");
        }
        report.push_str("Reference\tEvidence\tScale\tShift (ppm)\tFWHM (Hz)\n");
        for (name, c) in m.names.iter().zip(&fit.components) {
            write!(report, "{name}\t{:?}", c.evidence).unwrap();
            if let Some(scale) = c.scale {
                write!(report, "\t{scale}\t{}\t{}", c.shift_ppm, c.linewidth_hz).unwrap();
            }
            report.push('\n');
        }
        if let Some(r) = &fit.refinement
            && r.adjusted
        {
            report.push_str("Reference\tParameter\tOriginal\tFit\n");
            for (i, model) in r.systems.iter().enumerate() {
                let Some(system) = model else { continue };
                let name = &m.names[i];
                let labels = &m.site_labels[i];
                for ((a, b), label) in m.systems[i].spins.iter().zip(&system.spins).zip(labels) {
                    writeln!(report, "{name}\t{label} (ppm)\t{}\t{}", a.ppm, b.ppm).unwrap();
                }
                for (a, b) in m.systems[i].couplings.iter().zip(&system.couplings) {
                    writeln!(
                        report,
                        "{name}\tJ {}–{} (Hz)\t{}\t{}",
                        labels[b.a], labels[b.b], a.hz, b.hz
                    )
                    .unwrap();
                }
            }
        }
        if let Some(ppm) = fit.unexplained_ppm {
            writeln!(
                report,
                "Largest unexplained positive residual at {ppm:.5} ppm"
            )
            .unwrap();
        }
        for warning in &fit.warnings {
            writeln!(report, "{warning}").unwrap();
        }
    }
    (filename(d, "report.txt"), report.into_bytes())
}

pub(crate) fn filename(d: &Document, suffix: &str) -> String {
    let stem: String = d
        .name
        .trim_end_matches(['/', '\\'])
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or_default()
        .chars()
        .take(100)
        .map(|c| {
            if c.is_alphanumeric() || " -_.".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect();
    let stem = stem.trim_matches([' ', '.']);
    let stem = if stem.is_empty() { "ReNMR" } else { stem };
    format!("{stem}-{suffix}")
}

pub fn mixture_csv(d: &Document, m: &renmr::spin::MixtureFit) -> (String, Vec<u8>) {
    (filename(d, "mixture.csv"), csv(d, Some(m)).into_bytes())
}

/// Export a processed 1D spectrum in IUPAC JCAMP-DX 5.00 format (`.jdx`).
pub fn jcamp(d: &Document) -> renmr::Result<(String, Vec<u8>)> {
    let text = renmr::jcamp::write(&d.spectrum, &d.name)?;
    Ok((filename(d, "spectrum.jdx"), text.into_bytes()))
}

fn infer_2d_cor_type(d: &Document) -> String {
    let exp = d.spectrum.experiment.to_ascii_lowercase();
    let name = d.name.to_ascii_lowercase();
    let text = format!("{exp} {name}");
    if text.contains("hsqc-tocsy") || text.contains("hsqctocsy") || text.contains("hsqc_tocsy") {
        "HSQC-TOCSY".into()
    } else if text.contains("hsqc") {
        "HSQC".into()
    } else if text.contains("hmbc") {
        "HMBC".into()
    } else if text.contains("hmqc") {
        "HMQC".into()
    } else if text.contains("tocsy") {
        "TOCSY".into()
    } else if text.contains("cosy") {
        "COSY".into()
    } else if text.contains("noesy") {
        "NOESY".into()
    } else if text.contains("roesy") {
        "ROESY".into()
    } else {
        "2D".into()
    }
}

/// Export the active study (loaded structure + linked 1D/2D spectra, assignments,
/// ¹³C multiplicities, and verified couplings) as an NMReDATA v2.0 `.nmredata.sdf` record.
pub fn nmredata(w: &Workspace) -> renmr::Result<(String, Vec<u8>)> {
    use renmr::nmredata::{
        Nmredata1d, Nmredata2d, NmredataAssignment, NmredataAtomRef, NmredataCoupling,
        NmredataDocument, NmredataPeak2d, NmredataSignal1d,
    };
    use std::collections::{BTreeMap, HashSet};

    let Some(active) = w.docs.get(w.active) else {
        return Err("No active experiment to export.".into());
    };
    let Some(mol) = w.molecule.as_ref() else {
        return Err(
            "Load or paste a molecular structure before exporting NMReDATA (.nmredata.sdf).".into(),
        );
    };

    let mut id_to_idx: BTreeMap<u64, usize> = BTreeMap::new();
    let mut id_to_elem: BTreeMap<u64, &str> = BTreeMap::new();
    for (i, atom) in mol.atoms.iter().enumerate() {
        id_to_idx.insert(atom.id, i + 1);
        id_to_elem.insert(atom.id, atom.element.as_str());
    }
    // Map each heavy atom (1-based MOL index) to any explicitly drawn bonded H atoms (1-based).
    let mut explicit_h_for_heavy: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for bond in &mol.bonds {
        let ea = mol.atoms[bond.a].element.as_str();
        let eb = mol.atoms[bond.b].element.as_str();
        if ea == "H" && eb != "H" {
            explicit_h_for_heavy
                .entry(bond.b + 1)
                .or_default()
                .push(bond.a + 1);
        } else if eb == "H" && ea != "H" {
            explicit_h_for_heavy
                .entry(bond.a + 1)
                .or_default()
                .push(bond.b + 1);
        }
    }
    for hs in explicit_h_for_heavy.values_mut() {
        hs.sort_unstable();
        hs.dedup();
    }

    let mut included: Vec<(usize, &Document)> = w
        .docs
        .iter()
        .enumerate()
        .filter(|(i, d)| *i == w.active || w.is_linked(d))
        .collect();
    let has_broadband_13c = included.iter().any(|(_, d)| {
        d.spectrum.axes.len() == 1
            && d.spectrum.axes[0]
                .nucleus
                .trim_start_matches('^')
                .eq_ignore_ascii_case("13C")
            && d.effective_edit_kind().is_none()
    });
    if has_broadband_13c {
        included.retain(|(i, d)| {
            *i == w.active || d.spectrum.axes.len() != 1 || d.effective_edit_kind().is_none()
        });
    }
    included.sort_by_key(|(_, d)| {
        let dim = d.spectrum.axes.len();
        let nuc_rank = match d.spectrum.axes[0].nucleus.as_str() {
            "1H" => 0_u8,
            "13C" => 1,
            "31P" => 2,
            "19F" => 3,
            "15N" => 4,
            _ => 5,
        };
        (dim, nuc_rank)
    });

    let solvent = Some(active.spectrum.solvent.trim())
        .filter(|s| !s.is_empty())
        .or_else(|| {
            included
                .iter()
                .map(|(_, d)| d.spectrum.solvent.trim())
                .find(|s| !s.is_empty())
        })
        .map(str::to_owned);

    let mut used_labels: HashSet<String> = HashSet::new();
    fn alloc_label(used: &mut HashSet<String>, base: String) -> String {
        if used.insert(base.clone()) {
            return base;
        }
        let mut n = 2usize;
        loop {
            let cand = format!("{base}_{n}");
            if used.insert(cand.clone()) {
                return cand;
            }
            n += 1;
        }
    }
    // Reuse labels across linked spectra by `(nucleus_tag, canonical_atom_refs, optional_diastereo_tag)`.
    let mut label_by_key: BTreeMap<(String, String), String> = BTreeMap::new();
    // Track per-nucleus declared labels `(nucleus, ppm) -> label` for 2D axis label lookup.
    let mut labels_by_nucleus: BTreeMap<String, Vec<(f64, String, Vec<u64>)>> = BTreeMap::new();
    // Track multiple implicit-H labels sharing one heavy atom (for Interchangeable= / Level 1).
    let mut implicit_h_labels_by_heavy: BTreeMap<usize, Vec<String>> = BTreeMap::new();

    let mut assignments: Vec<NmredataAssignment> = Vec::new();
    let mut spectra_1d: Vec<Nmredata1d> = Vec::new();
    let mut spectra_2d: Vec<Nmredata2d> = Vec::new();
    let mut couplings: Vec<NmredataCoupling> = Vec::new();
    let mut comments: Vec<String> = vec![format!(
        "Exported by ReNMR {} (Input ID: {})",
        env!("CARGO_PKG_VERSION"),
        active.input_id()
    )];
    let mut noted_uncalibrated = false;
    let mut noted_model_calibrated = false;
    let mut noted_provisional_fit = false;
    let mut excluded_signals = 0usize;
    let mut skipped_2d_sidelobes = 0usize;

    let proton_refs_for = |atom_id: u64,
                           diastereo: Option<&str>|
     -> Option<(Vec<NmredataAtomRef>, String, Option<usize>)> {
        let &mol_idx = id_to_idx.get(&atom_id)?;
        if id_to_elem.get(&atom_id) == Some(&"H") {
            return Some((
                vec![NmredataAtomRef::AtomIndex(mol_idx)],
                format!("H{mol_idx}"),
                None,
            ));
        }
        if let Some(hs) = explicit_h_for_heavy.get(&mol_idx)
            && !hs.is_empty()
        {
            if let Some(ab) = diastereo
                && hs.len() == 2
            {
                let chosen = if ab == "b" { hs[1] } else { hs[0] };
                return Some((
                    vec![NmredataAtomRef::AtomIndex(chosen)],
                    format!("H{chosen}"),
                    None,
                ));
            }
            let refs = hs.iter().map(|&h| NmredataAtomRef::AtomIndex(h)).collect();
            let base = if hs.len() == 1 {
                format!("H{}", hs[0])
            } else {
                format!("H{mol_idx}")
            };
            return Some((refs, base, None));
        }
        let suffix = diastereo.unwrap_or("");
        Some((
            vec![NmredataAtomRef::AttachedH(mol_idx)],
            format!("H{mol_idx}{suffix}"),
            Some(mol_idx),
        ))
    };

    for &(doc_idx, d) in &included {
        if d.spectrum.axes.len() == 1 {
            let axis = &d.spectrum.axes[0];
            let nuc = axis.nucleus.as_str();
            if nuc == "1H" {
                let calibrated = d.area_calibrated();
                let reference = d.area_group();
                if !calibrated && !noted_uncalibrated {
                    comments.push(
                        "1H signal integrals were not calibrated to a known H count; N= and E= omitted."
                            .into(),
                    );
                    noted_uncalibrated = true;
                } else if matches!(d.area_basis, crate::work::AreaBasis::Model(_))
                    && !noted_model_calibrated
                {
                    comments.push(
                        "1H N=/E= counts are calibrated from a provisional spin fit; verify independently."
                            .into(),
                    );
                    noted_model_calibrated = true;
                }
                let mut manual_h_atoms: HashSet<u64> = HashSet::new();
                for ma in &d.manual_assignments {
                    if ma.indirect_ppm.is_none() {
                        manual_h_atoms.insert(ma.atom_id);
                    }
                }
                let mut site_labels: BTreeMap<usize, String> = BTreeMap::new();
                let mut signals = Vec::new();
                for g in &d.groups {
                    let manual_ids = d.manual_assignments_at(g.ppm, None);
                    // Manual assignments always win over solvent/TMS exclusion heuristics (I6).
                    if manual_ids.is_empty()
                        && (d.signal_tag(g.ppm).is_some() || crate::si::is_solvent_or_tms(d, g.ppm))
                    {
                        excluded_signals += 1;
                        continue;
                    }
                    let ov = d.multiplet_override(g.ppm);
                    let missing = d.picks.omission(g.interval_ppm);
                    let (code, j_hz) = if let Some(o) = ov {
                        let c = o.label.clone().unwrap_or_else(|| {
                            if missing.is_some() {
                                "m".to_owned()
                            } else {
                                g.label.clone()
                            }
                        });
                        (c, d.display_j_values(g))
                    } else if missing.is_some() {
                        ("m".to_owned(), Vec::new())
                    } else {
                        (g.label.clone(), g.j_hz.into_iter().collect())
                    };
                    let reading = d.area_reading(g, reference);
                    let (count_n, integral_e) = if calibrated {
                        match reading.value.filter(|&v| v >= 0.5) {
                            Some(v) => (Some(v.round() as usize), Some(v)),
                            None => (None, None),
                        }
                    } else {
                        (None, None)
                    };
                    let span = g.interval_ppm[1] - g.interval_ppm[0];
                    let range = if code == "m" && j_hz.is_empty() && span > 0.04 {
                        let inside: Vec<f64> = d
                            .peaks
                            .iter()
                            .copied()
                            .filter(|p| (g.interval_ppm[0]..=g.interval_ppm[1]).contains(p))
                            .collect();
                        match (
                            inside.iter().min_by(|a, b| a.total_cmp(b)),
                            inside.iter().max_by(|a, b| a.total_cmp(b)),
                        ) {
                            (Some(&lo), Some(&hi)) if hi - lo >= 0.02 => Some([hi, lo]),
                            _ => None,
                        }
                    } else {
                        None
                    };

                    // Resolve assignment labels: manual first (separate entry per overlapped atom),
                    // then isolated supported provisional fit (all pooled parent atoms).
                    let mut sig_labels: Vec<String> = Vec::new();
                    let mut sig_note: Option<String> = None;
                    if !manual_ids.is_empty() {
                        for atom_id in manual_ids {
                            let ab = d.manual_diastereotopic_label(atom_id, g.ppm, Some(mol));
                            if let Some((refs, base, implicit_heavy)) = proton_refs_for(atom_id, ab)
                            {
                                let key =
                                    ("1H".to_owned(), format!("{refs:?}:{}", ab.unwrap_or("")));
                                let lbl = if let Some(existing) = label_by_key.get(&key) {
                                    existing.clone()
                                } else {
                                    let fresh = alloc_label(&mut used_labels, base);
                                    label_by_key.insert(key, fresh.clone());
                                    if let Some(heavy) = implicit_heavy {
                                        implicit_h_labels_by_heavy
                                            .entry(heavy)
                                            .or_default()
                                            .push(fresh.clone());
                                    }
                                    assignments.push(NmredataAssignment {
                                        label: fresh.clone(),
                                        shift_ppm: g.ppm,
                                        atoms: refs,
                                        note: None,
                                    });
                                    labels_by_nucleus.entry("1H".into()).or_default().push((
                                        g.ppm,
                                        fresh.clone(),
                                        vec![atom_id],
                                    ));
                                    fresh
                                };
                                if !sig_labels.contains(&lbl) {
                                    sig_labels.push(lbl);
                                }
                            }
                        }
                    } else if let Some(a) = &d.analysis
                        && !a.conflict()
                    {
                        let sites: Vec<usize> = a
                            .fit
                            .system
                            .spins
                            .iter()
                            .enumerate()
                            .filter(|(i, s)| {
                                a.fit.support[*i] >= 0.4
                                    && (g.interval_ppm[0]..=g.interval_ppm[1]).contains(&s.ppm)
                            })
                            .map(|(i, _)| i)
                            .collect();
                        if sites.len() == 1 {
                            let s_idx = sites[0];
                            let ids = &a.prediction.atom_ids[s_idx];
                            if ids.iter().all(|id| !manual_h_atoms.contains(id)) {
                                // Compare parent atom IDs (first element of atom_ids) so
                                // explicit-H auto-split CH2 sites ([C, Ha] vs [C, Hb]) are
                                // recognized as a split pair and export only their own H.
                                let is_split_pair =
                                    a.prediction.atom_ids.iter().enumerate().any(|(j, other)| {
                                        j != s_idx && other.first() == ids.first()
                                    });
                                let suffix = crate::simulation::spin_suffix(&a.prediction, s_idx);
                                let mut all_refs = Vec::new();
                                let mut first_heavy_idx: Option<usize> = None;
                                let mut single_implicit_heavy: Option<usize> = None;
                                if is_split_pair {
                                    for copy in a.prediction.copies(s_idx) {
                                        let Some(&parent_id) = copy.first() else {
                                            continue;
                                        };
                                        if first_heavy_idx.is_none() {
                                            first_heavy_idx = id_to_idx.get(&parent_id).copied();
                                        }
                                        if copy.len() > 1 {
                                            for &h_id in &copy[1..] {
                                                if let Some((refs, _, _)) =
                                                    proton_refs_for(h_id, None)
                                                {
                                                    for r in refs {
                                                        if !all_refs.contains(&r) {
                                                            all_refs.push(r);
                                                        }
                                                    }
                                                }
                                            }
                                        } else if let Some((refs, _, imp_heavy)) = proton_refs_for(
                                            parent_id,
                                            (!suffix.is_empty()).then_some(suffix),
                                        ) {
                                            if a.prediction.system.spins[s_idx].copies == 1 {
                                                single_implicit_heavy = imp_heavy;
                                            }
                                            for r in refs {
                                                if !all_refs.contains(&r) {
                                                    all_refs.push(r);
                                                }
                                            }
                                        }
                                    }
                                } else {
                                    // Export ALL parent atoms for pooled sites (e.g. tBu, Cp*, Me; I1).
                                    for &parent_id in ids {
                                        if let Some((refs, _, imp_heavy)) =
                                            proton_refs_for(parent_id, None)
                                        {
                                            if first_heavy_idx.is_none() {
                                                first_heavy_idx =
                                                    id_to_idx.get(&parent_id).copied();
                                            }
                                            if ids.len() == 1 {
                                                single_implicit_heavy = imp_heavy;
                                            }
                                            for r in refs {
                                                if !all_refs.contains(&r) {
                                                    all_refs.push(r);
                                                }
                                            }
                                        }
                                    }
                                }
                                if !all_refs.is_empty()
                                    && let Some(first_idx) = first_heavy_idx
                                {
                                    let key = (
                                        "1H".to_owned(),
                                        if is_split_pair {
                                            format!("{all_refs:?}:fit_site_{s_idx}")
                                        } else {
                                            format!("{all_refs:?}:")
                                        },
                                    );
                                    let lbl = if let Some(existing) = label_by_key.get(&key) {
                                        existing.clone()
                                    } else {
                                        let base = if is_split_pair && !suffix.is_empty() {
                                            format!("H{first_idx}{suffix}")
                                        } else {
                                            format!("H{first_idx}")
                                        };
                                        let fresh = alloc_label(&mut used_labels, base);
                                        label_by_key.insert(key, fresh.clone());
                                        if let Some(heavy) = single_implicit_heavy {
                                            implicit_h_labels_by_heavy
                                                .entry(heavy)
                                                .or_default()
                                                .push(fresh.clone());
                                        }
                                        assignments.push(NmredataAssignment {
                                            label: fresh.clone(),
                                            shift_ppm: g.ppm,
                                            atoms: all_refs,
                                            note: Some("provisional spin fit".into()),
                                        });
                                        labels_by_nucleus.entry("1H".into()).or_default().push((
                                            g.ppm,
                                            fresh.clone(),
                                            ids.clone(),
                                        ));
                                        fresh
                                    };
                                    site_labels.insert(s_idx, lbl.clone());
                                    sig_labels.push(lbl);
                                    sig_note = Some("provisional spin fit".into());
                                    noted_provisional_fit = true;
                                }
                            }
                        }
                    }

                    signals.push(NmredataSignal1d {
                        ppm: g.ppm,
                        range,
                        multiplicity: Some(code),
                        j_hz,
                        count_n,
                        integral_e,
                        carbon_type: None,
                        labels: sig_labels,
                        note: sig_note,
                    });
                }

                if let Some(a) = &d.analysis
                    && !a.conflict()
                {
                    for (k, c) in a.fit.system.couplings.iter().enumerate() {
                        if d.coupling_caution(k).is_none()
                            && let (Some(la), Some(lb)) =
                                (site_labels.get(&c.a), site_labels.get(&c.b))
                        {
                            couplings.push(NmredataCoupling {
                                label_a: la.clone(),
                                label_b: lb.clone(),
                                j_hz: c.hz.abs(),
                                note: Some("provisional spin fit, |J| magnitude".into()),
                            });
                        }
                    }
                }

                spectra_1d.push(Nmredata1d {
                    nucleus: nuc.to_owned(),
                    larmor_mhz: axis.frequency_mhz,
                    pulse_program: (!d.spectrum.experiment.is_empty())
                        .then(|| d.spectrum.experiment.clone()),
                    sequence: None,
                    signals,
                });
            } else {
                // 13C and other heteronuclei
                let is_13c = nuc.trim_start_matches('^').eq_ignore_ascii_case("13C");
                let edit_sources = if is_13c {
                    w.carbon_edit_sources(doc_idx)
                } else {
                    Vec::new()
                };
                if is_13c && !edit_sources.is_empty() {
                    for (_, warn) in Workspace::carbon_polarity_warnings_from_sources(&edit_sources)
                    {
                        comments.push(warn);
                    }
                }
                let mut signals = Vec::new();
                for &p in &d.peaks {
                    let manual_ids = d.manual_assignments_at(p, None);
                    if manual_ids.is_empty()
                        && (d.signal_tag(p).is_some()
                            || crate::si::is_solvent_or_tms(d, p)
                            || d.weak_flank_parent(p).is_some())
                    {
                        excluded_signals += 1;
                        continue;
                    }
                    let carbon_type = if is_13c {
                        w.carbon_typing_from_sources(doc_idx, p, &edit_sources)
                            .map(|t| t.kind)
                            .filter(|k| k.is_unambiguous())
                    } else {
                        None
                    };
                    let mut sig_labels = Vec::new();
                    for atom_id in manual_ids {
                        if let Some(&mol_idx) = id_to_idx.get(&atom_id) {
                            let elem = id_to_elem.get(&atom_id).copied().unwrap_or("X");
                            let refs = vec![NmredataAtomRef::AtomIndex(mol_idx)];
                            let key = (nuc.to_owned(), format!("{refs:?}"));
                            let lbl = if let Some(existing) = label_by_key.get(&key) {
                                existing.clone()
                            } else {
                                let fresh =
                                    alloc_label(&mut used_labels, format!("{elem}{mol_idx}"));
                                label_by_key.insert(key, fresh.clone());
                                assignments.push(NmredataAssignment {
                                    label: fresh.clone(),
                                    shift_ppm: p,
                                    atoms: refs,
                                    note: None,
                                });
                                labels_by_nucleus.entry(nuc.to_owned()).or_default().push((
                                    p,
                                    fresh.clone(),
                                    vec![atom_id],
                                ));
                                fresh
                            };
                            if !sig_labels.contains(&lbl) {
                                sig_labels.push(lbl);
                            }
                        }
                    }
                    signals.push(NmredataSignal1d {
                        ppm: p,
                        range: None,
                        multiplicity: None,
                        j_hz: Vec::new(),
                        count_n: None,
                        integral_e: None,
                        carbon_type,
                        labels: sig_labels,
                        note: None,
                    });
                }
                signals.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
                spectra_1d.push(Nmredata1d {
                    nucleus: nuc.to_owned(),
                    larmor_mhz: axis.frequency_mhz,
                    pulse_program: (!d.spectrum.experiment.is_empty())
                        .then(|| d.spectrum.experiment.clone()),
                    sequence: d.effective_edit_kind().map(|k| k.label().to_owned()),
                    signals,
                });
            }
        } else if d.spectrum.axes.len() == 2 {
            let split = d.secondary_start.min(d.cross.len());
            let primary = &d.cross[..split];
            let max_abs = primary
                .iter()
                .map(|p| p.height.abs())
                .fold(0.0_f64, f64::max);
            let f2_nuc = d.spectrum.axes[0].nucleus.as_str();
            let f1_nuc = d.spectrum.axes[1].nucleus.as_str();
            let f2_tol = if f2_nuc == "1H" { 0.025 } else { 0.35 };
            let f1_tol = if f1_nuc == "1H" { 0.025 } else { 0.55 };
            let mut peaks = Vec::new();
            for c in primary {
                if d.stronger_neighbor(c.x_ppm, c.y_ppm).is_some() {
                    skipped_2d_sidelobes += 1;
                    continue;
                }
                let note = cross_note(d, c.x_ppm, c.y_ppm);
                if note == "Possible CHCl₃" || note == "Possible TMS" {
                    continue;
                }
                let manual_ids = d.manual_assignments_at(c.x_ppm, Some(c.y_ppm));
                let lookup_axis_label = |nuc: &str, ppm: f64, tol: f64| -> Option<String> {
                    let entries = labels_by_nucleus.get(nuc)?;
                    // Prefer a label whose atom matches the 2D peak's manual assignment if present.
                    if !manual_ids.is_empty()
                        && let Some((_, lbl, _)) = entries
                            .iter()
                            .filter(|(lp, _, ids)| {
                                (lp - ppm).abs() <= tol
                                    && ids.iter().any(|id| manual_ids.contains(id))
                            })
                            .min_by(|a, b| (a.0 - ppm).abs().total_cmp(&(b.0 - ppm).abs()))
                    {
                        return Some(lbl.clone());
                    }
                    // Otherwise match unique declared label within tolerance.
                    let mut near = entries.iter().filter(|(lp, _, _)| (lp - ppm).abs() <= tol);
                    let first = near.next()?;
                    if near.next().is_none() {
                        Some(first.1.clone())
                    } else {
                        None
                    }
                };
                let f1_label = lookup_axis_label(f1_nuc, c.y_ppm, f1_tol);
                let f2_label = lookup_axis_label(f2_nuc, c.x_ppm, f2_tol);
                peaks.push(NmredataPeak2d {
                    f1_ppm: c.y_ppm,
                    f2_ppm: c.x_ppm,
                    f1_label,
                    f2_label,
                    rel_intensity: (max_abs > 0.0).then_some(100.0 * c.height / max_abs),
                    note: None,
                });
            }
            spectra_2d.push(Nmredata2d {
                cor_type: infer_2d_cor_type(d),
                f2_nucleus: f2_nuc.to_owned(),
                f1_nucleus: f1_nuc.to_owned(),
                larmor_mhz: d.spectrum.axes[0].frequency_mhz,
                peaks,
            });
        }
    }

    let interchangeable: Vec<Vec<String>> = implicit_h_labels_by_heavy
        .into_values()
        .filter(|grp| grp.len() >= 2)
        .collect();

    if excluded_signals > 0 {
        comments.push(format!(
            "{excluded_signals} tagged/solvent/TMS signal(s) excluded from peak lists."
        ));
    }
    if skipped_2d_sidelobes > 0 {
        comments.push(format!(
            "{skipped_2d_sidelobes} suspected 2D sidelobe pick(s) omitted."
        ));
    }
    if noted_provisional_fit {
        comments.push(
            "Provisional fitted 1H assignments included where no manual assignment was pinned; verify independently."
                .into(),
        );
    }

    let doc = NmredataDocument {
        title: active.name.clone(),
        id: format!("ReNMR-{}", &active.input_id()[..16]),
        solvent,
        molecule: mol,
        assignments,
        interchangeable,
        spectra_1d,
        spectra_2d,
        couplings,
        comments,
    };
    let sdf = renmr::nmredata::write_sdf(&doc)?;
    let base = filename(active, "study");
    let stem = base.strip_suffix("-study").unwrap_or(&base);
    Ok((format!("{stem}.nmredata.sdf"), sdf.into_bytes()))
}

fn csv(d: &Document, mixture: Option<&renmr::spin::MixtureFit>) -> String {
    let s = &d.spectrum;
    let x = &s.axes[0];
    let mut out = String::new();
    if let Some(y) = s.axes.get(1) {
        // A matrix keeps both axes while storing each coordinate just once.
        out.push_str("indirect_ppm/direct_ppm");
        for i in 0..x.points {
            write!(out, ",{}", x.ppm(i)).unwrap();
        }
        out.push('\n');
        for (j, row) in s.data.chunks_exact(x.points).enumerate() {
            write!(out, "{}", y.ppm(j)).unwrap();
            for z in row {
                write!(out, ",{}", z.re).unwrap();
            }
            out.push('\n');
        }
    } else {
        out.push_str(if mixture.is_some() {
            "ppm,measured,mixture_fit,residual,baseline\n"
        } else if d.analysis.is_some() {
            "ppm,measured,simulated,residual\n"
        } else if d.provisional.is_some() {
            "ppm,measured,provisional_fit,residual\n"
        } else {
            "ppm,measured\n"
        });
        if d.coupled.result.is_some() && mixture.is_none() {
            out.pop();
            out.push_str(",window_fit,window_residual,window_baseline\n");
        }
        let isolated = d
            .isolated
            .as_ref()
            .filter(|_| mixture.is_some() == d.mixture.is_some());
        if isolated.is_some() {
            out.pop();
            out.push_str(",with_unassigned_lines,combined_residual\n");
        }
        for (i, z) in s.data.iter().enumerate() {
            write!(out, "{},{}", x.ppm(i), z.re).unwrap();
            if let Some(m) = mixture {
                write!(
                    out,
                    ",{},{},{}",
                    m.simulated[i], m.residual[i], m.baseline[i]
                )
                .unwrap();
            } else if let Some(a) = &d.analysis {
                write!(out, ",{},{}", a.fit.simulated[i], a.fit.residual[i]).unwrap();
            } else if let Some(p) = &d.provisional {
                write!(out, ",{},{}", p.simulated[i], p.residual[i]).unwrap();
            }
            if let Some(r) = d.coupled.result.as_ref().filter(|_| mixture.is_none()) {
                if r.window.contains(&i)
                    && r.fit.evidence != renmr::spin::heteronuclear::Evidence::NoSignal
                {
                    let k = i - r.window.start;
                    write!(
                        out,
                        ",{},{},{}",
                        r.fit.simulated[k], r.fit.residual[k], r.fit.baseline[k]
                    )
                    .unwrap();
                } else {
                    out.push_str(",,,");
                }
            }
            if let Some(r) = isolated {
                write!(out, ",{},{}", r.simulated[i], r.residual[i]).unwrap();
            }
            out.push('\n');
        }
    }
    out
}

fn site_name(molecule: Option<&structure::Molecule>, id: u64) -> String {
    molecule
        .and_then(|m| m.atoms.iter().find(|a| a.id == id))
        .map_or_else(|| format!("#{id}"), |a| format!("{}{id}", a.element))
}

fn observation(d: &Document, ppm: f64, molecule: Option<&structure::Molecule>) -> String {
    match d.origin(ppm) {
        "Unexplained" => d.near_fit(ppm).map_or_else(
            || "Unassigned line".to_owned(),
            |id| format!("Near {} fit", site_name(molecule, id)),
        ),
        source => source.to_owned(),
    }
}

fn describe_structure(out: &mut String, m: &structure::Molecule) {
    let mut counts = std::collections::BTreeMap::new();
    let mut charge = 0_i32;
    for atom in &m.atoms {
        *counts.entry(atom.element.as_str()).or_insert(0) += 1;
        *counts.entry("H").or_insert(0) += atom.hydrogens;
        charge += i32::from(atom.charge);
    }
    out.push_str("Formula   ");
    let mut elements = counts.into_iter().collect::<Vec<_>>();
    if elements.iter().any(|&(symbol, _)| symbol == "C") {
        elements.sort_by_key(|&(symbol, _)| match symbol {
            "C" => 0,
            "H" => 1,
            _ => 2,
        });
    }
    for (element, n) in elements {
        if n > 0 {
            out.push_str(element);
            if n > 1 {
                write!(out, "{n}").unwrap();
            }
        }
    }
    let unentered_metal = !m.attachments.is_empty()
        && m.atoms
            .iter()
            .any(|a| structure::is_metal(&a.element) && a.charge == 0);
    if unentered_metal && charge != 0 {
        writeln!(
            out,
            "   Atom-charge sum {charge} (metal oxidation states unentered)"
        )
        .unwrap();
    } else {
        writeln!(out, "   Net charge {charge}").unwrap();
    }
    out.push_str(
        "Bonds by drawing ID (– single, = double, ≡ triple, ~ aromatic/partial, → dative)\n",
    );
    for row in m.bonds.chunks(8) {
        for b in row {
            let bond = match b.order {
                1 => "–",
                2 => "=",
                3 => "≡",
                4 | 7 => "~",
                5 => "→",
                _ => "?",
            };
            let a = &m.atoms[b.a];
            let z = &m.atoms[b.b];
            write!(out, "  {}{}{bond}{}{}", a.element, a.id, z.element, z.id).unwrap();
        }
        out.push('\n');
    }
    let haptic: Vec<_> = m
        .attachments
        .iter()
        .filter_map(|att| Some((att.endpoint?, att)))
        .collect();
    if !haptic.is_empty() {
        out.push_str("Haptic / multi-center attachments\n");
        for (ep, att) in haptic {
            let a = &m.atoms[ep];
            let list = att
                .members
                .iter()
                .map(|&i| format!("{}{}", m.atoms[i].element, m.atoms[i].id))
                .collect::<Vec<_>>()
                .join(",");
            writeln!(
                out,
                "  {}{}⋯η{}({list})",
                a.element,
                a.id,
                att.members.len()
            )
            .unwrap();
        }
    }
}

fn cross_note(d: &Document, x: f64, y: f64) -> String {
    if let Some((p, ratio)) = d.stronger_neighbor(x, y) {
        let axis = if (p.x_ppm - x).abs() <= d.spectrum.axes[0].step_ppm() {
            "F1"
        } else {
            "F2"
        };
        format!(
            "Possible {axis} sidelobe · {:.3} / {:.3} is {ratio:.0}× stronger",
            p.x_ppm, p.y_ppm
        )
    } else if d.origin(x) == "Possible CHCl₃"
        && d.spectrum.axes[1].nucleus == "13C"
        && (y - 77.16).abs() < 0.9
    {
        "Possible CHCl₃".into()
    } else if d.hsqc()
        && d.spectrum.solvent.eq_ignore_ascii_case("CDCl3")
        && x.abs() < 0.05
        && y.abs() < 0.5
    {
        if d.cross
            .iter()
            .find(|p| p.x_ppm.abs() < 0.05 && p.y_ppm.abs() < 0.5)
            .is_some_and(|p| p.x_ppm == x && p.y_ppm == y)
        {
            "Possible TMS".into()
        } else {
            "Near origin".into()
        }
    } else {
        String::new()
    }
}

fn linked_experiments(out: &mut String, w: &Workspace) {
    let docs = w
        .docs
        .iter()
        .enumerate()
        .filter(|(i, d)| w.is_linked(d) || *i == w.active)
        .collect::<Vec<_>>();
    if docs.len() < 2 || !docs.iter().any(|(_, d)| d.hsqc()) {
        return;
    }
    // The active 1D spectrum participates even when its own Include box is
    // unavailable. Resolve links from the HSQC side with that same selection.
    // Document clones share the acquisition, spectrum and fit through Arc.
    let mut selection;
    let links = if !w.is_linked(&w.docs[w.active]) && w.docs[w.active].spectrum.axes.len() == 1 {
        selection = Workspace::default();
        selection.docs.clone_from(&w.docs);
        selection.docs[w.active].include = true;
        &selection
    } else {
        w
    };
    out.push_str("\nLinked experiments · proximity only\n");
    if w.demo {
        out.push_str("The example links the bundled experiments for inspection. Only experiments listed under Structure checks contributed to the screen.\n");
    }
    out.push_str("Carbon links via HSQC are tentative. A shared window cannot distinguish candidates. Height alone cannot identify a site.\n");
    for (i, doc) in &docs {
        writeln!(
            out,
            "  [{}] {}   Input ID {}",
            i + 1,
            doc.name,
            doc.input_id()
        )
        .unwrap();
        if let Some(note) = links.component_hint(doc) {
            writeln!(out, "  {note}").unwrap();
        }
    }
    for (i, d) in docs {
        if !d.hsqc() || d.cross.is_empty() {
            continue;
        }
        let signed = d.raw.processed || d.settings.signed_2d;
        let max = d.cross[0].height.abs();
        writeln!(
            out,
            "HSQC [{}]   {}% picking threshold   ¹H ±0.015 ppm   ¹³C ±{:.3} ppm",
            i + 1,
            d.pick_percent,
            d.spectrum.axes[1].step_ppm().clamp(0.15, 0.7)
        )
        .unwrap();
        if signed {
            out.push_str("Apex and opposite sign (% of strongest pick) use the picked point and opposite extremum in a 7 × 7 window. No multiplicity inferred.\n");
        }
        writeln!(
            out,
            "¹H / ¹³C (ppm)\t{}\tObservation and nearby 1D lines (ppm)",
            if signed {
                "Apex / opposite (%)"
            } else {
                "Magnitude (%)"
            }
        )
        .unwrap();
        for p in &d.cross {
            let (x, y) = (p.x_ppm, p.y_ppm);
            write!(out, "{x:.3} / {y:.3}\t").unwrap();
            if signed {
                let (low, high) = crate::plot::extrema(&d.spectrum, x, y);
                let opposite = if p.height < 0. { high } else { low };
                write!(
                    out,
                    "{:+.1} / {:+.1}\t",
                    p.height * 100. / max,
                    opposite * 100. / max
                )
                .unwrap();
            } else {
                write!(out, "{:.1}\t", p.height.abs() * 100. / max).unwrap();
            }
            let note = cross_note(d, x, y);
            let manual = d.format_manual_atoms(x, Some(y), w.molecule.as_ref());
            if !note.is_empty() {
                if let Some(m) = manual {
                    writeln!(out, "Manual: {m} · {note}").unwrap();
                } else {
                    writeln!(out, "{note}").unwrap();
                }
                continue;
            }
            let mut notes = Vec::new();
            if let Some(m) = manual {
                notes.push(format!("Manual: {m}"));
            } else if let Some(id) = links.linked_site(d, x, Some(y)) {
                notes.push(format!(
                    "Near ¹H fit for {}",
                    site_name(w.molecule.as_ref(), id)
                ));
            } else if let Some(ppm) = links.nearby_residual(d, x) {
                notes.push(format!("¹H residual {ppm:.3}"));
            }
            let nearby = links.nearby_1d(d, x, y);
            if nearby
                .iter()
                .filter(|(j, _)| w.docs[*j].spectrum.axes[0].nucleus == "13C")
                .count()
                > 1
            {
                notes.push("Shared window · competing ¹³C candidates".into());
            }
            for (j, ppm) in nearby {
                let doc = &w.docs[j];
                if doc.spectrum.axes[0].nucleus == "13C" {
                    notes.push(format!(
                        "[{}] ¹³C {ppm:.3} ({:.1}% of max, HSQC − 1D {:+.3} ppm)",
                        j + 1,
                        doc.carbon_height(ppm),
                        y - ppm
                    ));
                } else {
                    let kind = if doc.peaks.contains(&ppm) {
                        ""
                    } else if doc
                        .residual_peaks()
                        .iter()
                        .any(|&(p, _)| (p - ppm).abs() < 0.001)
                    {
                        "residual "
                    } else {
                        "weak line "
                    };
                    let item = format!("¹H {kind}{ppm:.3}");
                    notes.retain(|note| note != &item);
                    notes.push(format!("[{}] {item}", j + 1));
                }
            }
            writeln!(
                out,
                "{}",
                if notes.is_empty() {
                    "—".into()
                } else {
                    notes.join(" · ")
                }
            )
            .unwrap();
        }
    }
}

fn text_report(
    d: &Document,
    source: &str,
    results: Option<&Rankings>,
    workspace: Option<&Workspace>,
) -> String {
    let s = &d.spectrum;
    let parsed = if workspace.is_none() && !source.trim().is_empty() {
        structure::parse_unlaid(source).ok()
    } else {
        None
    };
    let molecule = workspace
        .and_then(|w| w.molecule.as_ref())
        .or(parsed.as_ref())
        .filter(|m| {
            d.analysis
                .as_ref()
                .is_none_or(|a| m.revision == a.prediction.revision)
        });
    let version = env!("CARGO_PKG_VERSION");
    let mut out = match crate::dev_revision() {
        Some(sha) => format!(
            "{}   |   {}   |   {}\nPackage version   {version}   Source commit   {sha}\n",
            crate::build_title(),
            d.name,
            d.label()
        ),
        None => format!("ReNMR {version}   |   {}   |   {}\n", d.name, d.label()),
    };
    writeln!(
        out,
        "Input ID   {}   SHA-256 of decoded axes and samples v1",
        d.input_id()
    )
    .unwrap();
    let mut warnings: Vec<_> = s.warnings.iter().collect();
    if let Some(difference) = &d.difference {
        writeln!(
            out,
            "Derived spectrum   {difference}   Subtracted before FFT"
        )
        .unwrap();
    }
    for (label, value) in [
        ("Instrument format", &s.vendor),
        ("Experiment", &s.experiment),
        ("Solvent", &s.solvent),
    ] {
        if !value.is_empty() {
            writeln!(out, "{label}   {value}").unwrap();
        }
    }
    for (i, (raw, axis)) in d.raw.axes.iter().zip(&s.axes).enumerate() {
        let dimension = if i == 0 { "Direct" } else { "Indirect" };
        writeln!(
            out,
            "{dimension}   {}   {:.6} MHz   {:.3} Hz width   {} → {} points",
            axis.nucleus, axis.frequency_mhz, axis.width_hz, raw.points, axis.points
        )
        .unwrap();
        writeln!(
            out,
            "  Carrier {:.6} → {:.6} ppm   Step {:.8} ppm",
            raw.center_ppm,
            axis.center_ppm,
            axis.step_ppm()
        )
        .unwrap();
        if !d.raw.processed {
            writeln!(
                out,
                "  {:?}   Filter delay {:.5} samples",
                raw.mode, raw.delay
            )
            .unwrap();
        }
        if d.can_phase_1d || d.settings.signed_2d {
            writeln!(
                out,
                "  Phase pivot at carrier {:.6} ppm for saved values on the current axis",
                axis.center_ppm
            )
            .unwrap();
        }
    }
    if let Some(step) = &d.raw.array_step {
        writeln!(
            out,
            "VNMR series   {} of {}   {} = {} {}",
            step.number, step.total, step.parameter, step.value, step.unit
        )
        .unwrap();
    }
    if let Some(scans) = d.raw.scans {
        writeln!(out, "Scans   {scans}").unwrap();
    }
    if let Some(gain) = d.raw.receiver_gain {
        let unit = if d.raw.vendor == "Varian" { " dB" } else { "" };
        writeln!(out, "Receiver gain   {gain}{unit}").unwrap();
    }
    if s.axes.len() == 1
        && d.quality.is_none()
        && d.settings
            .mixed_sign
            .unwrap_or_else(|| renmr::process::phase_sensitive(s))
    {
        out.push_str("Mixed signs · verify polarity against a known peak.\n");
    }
    if let Some(q) = &d.quality {
        writeln!(
            out,
            "\nSignal checks   {}",
            if q.issues.is_empty() {
                "No trace-wide flags. Review weak signals and areas separately."
            } else {
                "Review signal"
            }
        )
        .unwrap();
        writeln!(out, "Peak S/N   {}", crate::work::snr_label(q.snr)).unwrap();
        writeln!(out, "Negative peak   {:.3}%   Quiet baseline level (80th percentile)   {:.3}% of maximum absolute intensity",
            q.negative_percent, q.baseline_percent).unwrap();
        for issue in &q.issues {
            writeln!(out, "- {issue}").unwrap();
        }
        use renmr::process::RingingStatus;
        match d.picks.ringing {
            RingingStatus::CoherentWings { supporting_windows: [left, right], .. } => {
                writeln!(out, "Ripple review   Coherent oscillation in {left} and {right} windows on opposite sides. No individual detections classified.").unwrap();
            }
            RingingStatus::Unavailable => out.push_str("Ripple review   Unavailable. Check FID length, quadrature and zero fill (2× or greater).\n"),
            RingingStatus::NoTail => out.push_str("Ripple review   No substantial coherent FID tail detected.\n"),
            RingingStatus::Localized | RingingStatus::Inconclusive => {}
        }
        warnings.retain(|w| !q.issues.contains(w));
    }
    out.push_str("\nProcessing history, oldest first (active settings and their predecessors only, undone steps excluded)\n");
    if d.raw.processed {
        out.push_str("Imported frequency-domain data. Corrections start from the original file.\n");
    } else if d.settings.signed_2d {
        out.push_str(
            "Signed 2D with squared cosine windows. Verify peak signs against a known reference.\n",
        );
    } else if s.axes.len() == 2 {
        out.push_str(
            "2D magnitude spectrum with squared sine windows. Phase signs are unavailable.\n",
        );
    }
    for (i, p) in d.history.iter().chain([&d.settings]).enumerate() {
        let current = if i == d.history.len() {
            " (current)"
        } else {
            ""
        };
        write!(
            out,
            "{}{current}   Direct offset {:+.6} ppm",
            i + 1,
            p.shift_ppm
        )
        .unwrap();
        if s.axes.len() == 2 {
            write!(out, "   Indirect offset {:+.6} ppm", p.indirect_shift_ppm).unwrap();
            if p.signed_2d {
                if p.auto_phase_2d {
                    out.push_str("   Automatic F2 / F1 estimates plus manual offsets");
                }
                write!(
                    out,
                    "   Signed 2D phase F2 {:.3}° / {:.3}°   F1 {:.3}° / {:.3}°",
                    p.phase0, p.phase1, p.indirect_phase0, p.indirect_phase1
                )
                .unwrap();
            } else if !d.raw.processed {
                out.push_str("   Magnitude");
            }
        }
        if s.axes.len() == 1
            && p.mixed_sign
                .unwrap_or_else(|| renmr::process::phase_sensitive(s))
        {
            out.push_str("   Mixed signs (verify polarity)");
        }
        if d.can_phase_1d {
            write!(out, "   Manual phase {:.3}° / {:.3}°", p.phase0, p.phase1).unwrap();
            write!(out, "   Auto phase {}", p.auto_phase).unwrap();
            if !d.raw.processed
                && s.axes[0].nucleus == "1H"
                && matches!(
                    renmr::reference::solvent_key(&s.solvent).as_str(),
                    "cdcl3" | "d2o"
                )
            {
                write!(out, "   Auto ¹H reference {}", p.auto_reference).unwrap();
            }
        }
        if !d.raw.processed {
            let lb = p
                .lb_hz
                .unwrap_or_else(|| renmr::process::default_broadening(&d.raw));
            write!(
                out,
                "   LB {lb} Hz{}   Zero fill {}×",
                if p.lb_hz.is_none() { " (default)" } else { "" },
                p.zero_fill
            )
            .unwrap();
        }
        if !d.raw.processed || s.axes.len() == 1 {
            write!(out, "   Baseline {}", p.baseline).unwrap();
            if p.baseline {
                if s.axes.len() == 1 {
                    write!(out, " ({})", crate::work::baseline_name(p.baseline_method)).unwrap();
                }
                write!(out, "   Smoothing intervals {}", p.baseline_anchors).unwrap();
            }
        }
        out.push('\n');
    }
    if let Some([p0, p1]) = d.estimated_phase {
        writeln!(
            out,
            "Automatic phase before manual offsets   {p0:.3}° / {p1:.3}°"
        )
        .unwrap();
        writeln!(
            out,
            "Applied phase (zero / first order)   {:.3}° / {:.3}°",
            p0 + d.settings.phase0,
            p1 + d.settings.phase1
        )
        .unwrap();
    }
    if let Some(m) = &d.marker {
        let state = if d.settings.shift_ppm == 0. {
            "proposal only, unapplied"
        } else {
            "selected, identity unverified"
        };
        writeln!(out, "Reference evidence · {} ({state})   Original {:.6} ppm to {:.6} ppm   Offset {:+.6} ppm", m.standard, m.observed, m.target, m.target - m.observed).unwrap();
        writeln!(out, "  {} {}", m.evidence, m.reason).unwrap();
    }
    if d.adjusted_signals {
        out.push_str(
            "Signals include edited or retained bounds. Check area ratios against the stated ranges.\n",
        );
    }
    if d.custom_ranges && !d.regions.is_empty() {
        let calibration = match d.integral_units {
            Some(n) if matches!(d.integral_basis, crate::work::AreaBasis::Model(_)) => {
                format!("{n} H (count adopted from proposed model)")
            }
            Some(n) if d.spectrum.axes[0].nucleus == "1H" => format!("{n} H"),
            Some(n) => format!("{n} units"),
            None => "1 (area ratios)".into(),
        };
        out.push_str("\nCustom integrals · measured independently of Signals\n");
        if let Some(i) = d.region_reference {
            if d.integral_scale().is_none() {
                writeln!(out, "Reference region {} · normalization suspended", i + 1).unwrap();
            } else {
                writeln!(
                    out,
                    "Reference region {} · absolute area = {calibration}",
                    i + 1
                )
                .unwrap();
            }
        } else {
            out.push_str("No reference selected · relative areas unavailable\n");
        }
        if let Some(warning) = d.integral_reference_warning() {
            writeln!(out, "{warning}").unwrap();
        }
        let partial: Vec<_> = (0..d.regions.len()).map(|i| d.split_multiplet(i)).collect();
        let notes = partial.contains(&true);
        out.push_str("Region\tFrom (ppm)\tTo (ppm)\tArea (intensity × ppm)\tRelative");
        if notes {
            out.push_str("\tNote");
        }
        out.push('\n');
        for (i, (a, b, v)) in d.regions.iter().enumerate() {
            let value = d
                .relative_integral(i)
                .map_or_else(|| "—".into(), |val| format!("{val:.5}"));
            write!(out, "{}\t{a:.6}\t{b:.6}\t{v:.8e}\t{value}", i + 1).unwrap();
            if notes {
                out.push_str(if partial[i] {
                    "\tPartial multiplet · shared cut within one picked group"
                } else {
                    "\t—"
                });
            }
            out.push('\n');
        }
        out.push_str("\nEndpoint comparison · signed area above a line joining the two endpoints. Sensitive to peaks and noise at the edges. Used for review only. Calibration uses the original area.\n");
        for (i, &(hi, lo, _)) in d.regions.iter().enumerate() {
            if let Some(check) = d.region_checks[i] {
                let v = check.review;
                for (high, ppm) in check.high_edges.into_iter().zip([hi, lo]) {
                    if high {
                        writeln!(out,"Region {} · signal at range edge {ppm:.6} ppm. Check for a clipped line or sloping baseline.",i+1).unwrap();
                    }
                }
                writeln!(
                    out,
                    "Region {} above endpoint line   {:.8e} intensity × ppm",
                    i + 1,
                    v.above_line
                )
                .unwrap();
                if check.baseline_sensitive {
                    out.push_str(
                        "Baseline-sensitive area. Report the range and verify its edges.\n",
                    );
                }
                if check.baseline_sensitive && v.sign_changed() {
                    out.push_str(
                        "The area changes sign. Check both edges before using this range.\n",
                    );
                }
            }
            if d.cuts_with_signal(i).any(|cut| cut == lo) {
                writeln!(
                    out,
                    "Signal at shared edge {lo:.6} ppm. Check whether the cut divides a line."
                )
                .unwrap();
            }
            if d.picks.below_cutoff([lo, hi]) {
                writeln!(out,"Region {} includes a weak or unresolved manual line. Check baseline and neighboring tails.", i+1).unwrap();
            }
        }
    }
    if let Some((i, estimate)) = d.line_review {
        let (hi, lo, raw) = d.regions[i];
        writeln!(out,"\nSingle-line review · region {}   {hi:.6}–{lo:.6} ppm   measured {raw:.3e} intensity × ppm",i+1).unwrap();
        if let Some(x) = estimate {
            writeln!(out,"One Lorentzian above a local straight baseline · estimated area in this range {:.2e} intensity × ppm   center {:.5} ppm   width {:.3} Hz",x.area,x.center_ppm,d.spectrum.axes[0].frequency_mhz*x.fwhm_ppm).unwrap();
            writeln!(out,"Fit interval {:.6}–{:.6} ppm   background at center {:.3e}   area on narrower fit {:.2e}   with quadratic background {:.2e}",x.support_ppm[0],x.support_ppm[1],x.background,x.inner_area,x.curved_area).unwrap();
            out.push_str("Estimates include unresolved overlap. Tails, baseline curvature or ringing can bias all three. Review only. No calibration or assignment change.\n");
        } else {
            out.push_str("No reliable isolated-line estimate. Check resolution, noise, overlap and boundaries.\n");
        }
    }
    if d.spectrum.axes.len() == 1 {
        writeln!(out,"\nPicked lines in ppm, descending shift\n{} automatic detection{} (limit 500), {} current peak{} · minimum auto excursion {:.4e}\nShift (ppm)\tSample (a.u.)\tHeight (% of largest absolute sample)\tSource",d.picks.total,if d.picks.total == 1 { "" } else { "s" },d.peaks.len(),if d.peaks.len()==1 { "" } else { "s" },d.picks.threshold).unwrap();
        for line in d.picks.lines() {
            writeln!(
                out,
                "{:.6}\t{:.7e}\t{:.4}\t{}",
                line.ppm,
                d.spectrum.data[line.index].re,
                d.spectrum.data[line.index].re * d.picks.percent,
                if d.picks.manual(line.ppm) {
                    "Manual"
                } else {
                    "Auto"
                }
            )
            .unwrap();
        }
        if let Some(note) = d.picks.missing_notice() {
            writeln!(out, "{note}. Signal groups and areas may be incomplete.").unwrap();
        }
        if d.picks.edited() {
            out.push_str("Signals use edited picks. The spin fit and structure screen use the underlying spectrum independently.\n");
        }
    }
    if let Some(first) = d.picks.ripples.first() {
        writeln!(out,"\nPossible truncation ripples · {} detections reviewed separately, 1/T = {:.5} Hz\nA real line can overlap a ripple. Kept lines return to Peaks. The trace is unchanged.\nMismatch is residual complex RMS / modeled ripple RMS.\nPosition (ppm)\tSample (a.u.)\tParent (ppm)\tMismatch (%)\tPeak list",d.picks.ripples.len(),first.spacing_hz).unwrap();
        for r in d.picks.ripples.iter() {
            writeln!(
                out,
                "{:.6}\t{:.7e}\t{:.6}\t{:.3}\t{}",
                r.peak.ppm,
                d.spectrum.data[r.peak.index].re,
                r.parent,
                100. * r.residual_fraction,
                if d.picks.kept(r.peak) {
                    "Kept"
                } else {
                    "Review"
                }
            )
            .unwrap();
        }
    }
    if d.spectrum.axes[0].nucleus == "13C" && d.spectrum.axes.len() == 1 {
        for &p in &d.peaks {
            if let Some(parent) = d.weak_flank_parent(p) {
                writeln!(out, "Weak flank pair   {p:.5} ppm near {parent:.5} ppm · excluded from HSQC proximity when both are in the same window").unwrap();
            }
        }
    }
    if !d.cross.is_empty() {
        writeln!(out,"\nCross-peaks ≥ {}% of maximum magnitude, at most 500\nDirect (ppm)\tIndirect (ppm)\tHeight\tObservation",d.pick_percent).unwrap();
        for p in &d.cross {
            writeln!(
                out,
                "{:.6}\t{:.6}\t{:.8e}\t{}",
                p.x_ppm,
                p.y_ppm,
                p.height,
                cross_note(d, p.x_ppm, p.y_ppm)
            )
            .unwrap();
        }
    }
    if !d.volumes_2d.is_empty() {
        let scale = d.volume_scale();
        let ref_note = match d.volume_reference {
            Some(i) => format!("reference = box #{} ({}×)", i + 1, d.volume_units),
            None => format!("reference = automatic largest box ({}×)", d.volume_units),
        };
        writeln!(
            out,
            "\nCross-peak volumes ({} boxes, {ref_note})",
            d.volumes_2d.len()
        )
        .unwrap();
        if !d.raw.processed && !d.settings.signed_2d {
            out.push_str("Magnitude mode · volumes ignore phase sign and are not quantitative.\n");
        }
        out.push_str(
            "F2 hi (ppm)\tF2 lo (ppm)\tF1 hi (ppm)\tF1 lo (ppm)\tVolume (intensity × ppm²)\tRelative\tStatus\n",
        );
        for (idx, b) in d.volumes_2d.iter().enumerate() {
            let rel = scale.map_or_else(
                || "—".into(),
                |s| {
                    if b.caution() {
                        format!("≈{:.3}", b.volume * s)
                    } else {
                        format!("{:.3}", b.volume * s)
                    }
                },
            );
            let mut flags = Vec::new();
            if d.volume_reference == Some(idx) {
                flags.push("Reference");
            }
            if b.mixed_sign {
                flags.push("Mixed sign");
            }
            if b.border_sensitive {
                flags.push("Perimeter offset");
            }
            let status = if flags.is_empty() {
                "OK".to_owned()
            } else {
                flags.join(" · ")
            };
            writeln!(
                out,
                "{:.4}\t{:.4}\t{:.3}\t{:.3}\t{:.6e}\t{rel}\t{status}",
                b.x_ppm[0], b.x_ppm[1], b.y_ppm[0], b.y_ppm[1], b.volume
            )
            .unwrap();
        }
    }
    let groups = &d.groups;
    let reference = d.area_group();
    if let Some(g) = reference {
        write!(
            out,
            "\nRelative integration reference ({})   {:.5} ppm",
            if matches!(d.area_basis, crate::work::AreaBasis::Model(_)) {
                "count adopted from proposed model"
            } else if matches!(d.area_basis, crate::work::AreaBasis::Example(_)) {
                "example preset"
            } else if d.area_reference.is_some() {
                "selected"
            } else {
                "automatic · favors large isolated groups"
            },
            g.ppm
        )
        .unwrap();
        if d.area_calibrated() {
            writeln!(out, " = {} H", d.area_units).unwrap();
        } else {
            out.push_str(" = 1.00 area ratio · H count not set\n");
        }
    } else if !groups.is_empty() {
        out.push_str("No signal reference selected · area ratios unavailable\n");
    }
    if let Some((measured, model)) = d.matched_h() {
        writeln!(out,"Matched windows excluding the reference   {measured:.2} relative H / {model} model H. Check overlap and relaxation.").unwrap();
    }
    if d.analysis.is_some()
        && !d.area_calibrated()
        && let Err(why) = d.suggested_count()
    {
        writeln!(out, "Model calibration withheld · {why}").unwrap();
    }
    if let Some(g) = reference
        && groups
            .iter()
            .any(|m| d.area_reading(m, reference).discrepancy && m.ppm != g.ppm)
    {
        writeln!(out,"Review both sides of each area mismatch, including the reference at {:.5} ppm. The area ratio alone cannot identify the affected window.", g.ppm).unwrap();
    }
    if let Some(g) = reference.filter(|g| g.additional_lines > 0) {
        writeln!(out,"Reference includes {} additional picked line(s) outside the main pattern. Check for overlap before interpreting areas.",g.additional_lines).unwrap();
    }
    if !groups.is_empty() {
        if !d.picks.satellite_hints.is_empty() {
            out.push_str("\nPossible satellite pairs are profile matches only. Other signals can mimic them. Tails and unpicked outer lines can bias the areas. Areas unchanged.\n");
            for h in &d.picks.satellite_hints {
                let (areas, warning) = d.satellite_windows(h);
                write!(
                    out,
                    "Flank windows for {:.5} ppm · high / low {areas} of parent.",
                    d.groups[h.parent].ppm
                )
                .unwrap();
                if let Some(warning) = warning {
                    write!(out, " {warning}").unwrap();
                }
                out.push('\n');
            }
        }
        out.push_str("\nObserved multiplets, first-order estimates\nModel H sums fitted site counts within each integration window, including split pairs. A dash means no reliable comparison.\n");
        writeln!(
            out,
            "Center (ppm)\tPattern\tJ (Hz)\tArea (intensity × ppm)\t{}\tModel H\tNote\tFrom (ppm)\tTo (ppm)",
            d.area_label()
        )
        .unwrap();
        for m in groups {
            let missing = d.picks.omission(m.interval_ppm);
            let ov = d.multiplet_override(m.ppm);
            let pattern = if let Some(lbl) = ov.and_then(|o| o.label.as_deref()) {
                lbl
            } else if missing.is_some() {
                "Incomplete"
            } else {
                &m.label
            };
            let j = if ov.is_some_and(|o| !o.j_hz.is_empty() || o.label.is_some()) {
                d.display_j_text(m, 3).unwrap_or_else(|| "—".into())
            } else {
                m.j_hz
                    .filter(|_| missing.is_none())
                    .map_or_else(|| "—".into(), |v| format!("{v:.3}"))
            };
            let reading = d.area_reading(m, reference);
            let value = reading
                .value
                .map_or_else(|| "—".into(), |v| crate::work::area_number(v, 2));
            let mut notes = Vec::new();
            if let Some(missing) = missing {
                notes.push(missing.note());
            }
            if let Some(manual) = d.format_manual_atoms(m.ppm, None, molecule) {
                notes.push(format!("Manual: {manual}"));
            }
            if let Some(tag) = d.signal_tag(m.ppm) {
                notes.push(format!("{} (tagged)", tag.label()));
            } else if reading.origin != "Unexplained" {
                notes.push(reading.origin.to_owned());
            } else if reading.discrepancy {
                notes.push(match reading.expected_ratio {
                Some(ratio) => format!("Area ratio differs by >15% from model ratio {ratio:.2} · check reference, overlap or relaxation"),
                None => "Differs by >15% from model H · check normalization, overlap or relaxation".into()
            });
            }
            if ov.is_some() {
                notes.push("Manual multiplet override".into());
            }
            if m.additional_lines > 0 {
                notes.push(format!(
                    "{} extra outside main pattern · check overlap before using J or area",
                    m.additional_lines
                ));
            }
            if reading.combined {
                notes.push("Combined window · model H sums several fitted sites".into());
            }
            if d.picks.below_cutoff(m.interval_ppm) {
                notes.push("Below auto cutoff for height or prominence · noise and nearby tails can bias the area".into());
            }
            if let Some(h) = d.satellite_for(m.ppm) {
                notes.push(format!(
                "Possible ¹³C satellite of {:.5} ppm · pair separation {:.3} Hz · midpoint minus parent {:+.3} Hz",
                d.groups[h.parent].ppm, h.separation_hz, h.midpoint_offset_hz
            ));
            }
            if let Some(issue) = d.signal_issue(m) {
                notes.push(format!("{issue} · check integral boundaries"));
            }
            let note = if notes.is_empty() {
                "—".into()
            } else {
                notes.join(" · ")
            };
            let count = reading
                .model_h
                .map_or_else(|| "—".into(), |n| n.to_string());
            writeln!(
                out,
                "{:.5}\t{}\t{j}\t{:.8e}\t{value}\t{count}\t{note}\t{:.6}\t{:.6}",
                m.ppm, pattern, m.area, m.interval_ppm[1], m.interval_ppm[0]
            )
            .unwrap();
        }
    }
    match d.qnmr_evaluate() {
        Some(Ok((input, res))) => {
            out.push_str("\nQuantitative NMR (qNMR) assay\n");
            out.push_str(&renmr::qnmr::format_summary(&input, &res));
        }
        Some(Err(err)) => {
            out.push_str("\nQuantitative NMR (qNMR) assay\n");
            writeln!(out, "Evaluation error: {err}").unwrap();
        }
        None => {}
    }
    if let Some(r) = &d.coupled.result {
        r.write_report(&mut out, d);
    }
    if let Some(m) = molecule {
        let status = if d
            .coupled
            .result
            .as_ref()
            .is_some_and(|r| r.model.revision == m.revision)
        {
            "Coupled window · see fit status above"
        } else if d.analysis.is_some() {
            "Provisional fit"
        } else {
            "No active spin fit for this spectrum"
        };
        writeln!(
            out,
            "\nStructure hypothesis   Revision {}   {status}",
            m.revision
        )
        .unwrap();
        describe_structure(&mut out, m);
        let source = source.trim();
        if !source.starts_with('{') && !source.contains("DRAWING_V1") && source.lines().count() == 1
        {
            writeln!(out, "Input   {source}").unwrap();
        }
    } else if let Some(a) = &d.analysis {
        writeln!(
            out,
            "\nStructure hypothesis   Revision {}   Fitted drawing unavailable",
            a.prediction.revision
        )
        .unwrap();
    }
    if !d.manual_assignments.is_empty() {
        out.push_str("\nManual assignments (user-confirmed)\n");
        let mut entries: Vec<&crate::work::ManualAssignment> =
            d.manual_assignments.iter().collect();
        entries.sort_by(|a, b| {
            b.ppm
                .total_cmp(&a.ppm)
                .then_with(|| a.atom_id.cmp(&b.atom_id))
        });
        if d.spectrum.axes.len() == 2 {
            out.push_str("Atom\tF2 (ppm)\tF1 (ppm)\n");
            for e in entries {
                let name = site_name(molecule, e.atom_id);
                let y = e
                    .indirect_ppm
                    .map_or_else(|| "—".into(), |v| format!("{v:.4}"));
                writeln!(out, "{name}\t{:.4}\t{y}", e.ppm).unwrap();
            }
        } else {
            let compare = d.analysis.is_some() && d.proton_absorption();
            out.push_str("Atom\tShift (ppm)\tPattern\tJ (Hz)");
            if compare {
                out.push_str("\tLast fit (ppm) and offset from manual shift");
            }
            out.push('\n');
            for e in entries {
                let mut name = site_name(molecule, e.atom_id);
                if let Some(ab) = d.manual_diastereotopic_label(e.atom_id, e.ppm, molecule) {
                    name.push_str(&format!(" ({ab})"));
                }
                let (pat, j) = d.group(e.ppm).map_or_else(
                    || ("—".to_owned(), "—".to_owned()),
                    |g| {
                        let p = d.display_multiplet_code(g).to_owned();
                        let j = d.display_j_text(g, 2).unwrap_or_else(|| "—".into());
                        (p, j)
                    },
                );
                write!(out, "{name}\t{:.4}\t{pat}\t{j}", e.ppm).unwrap();
                if let Some(check) = d.manual_fit_check(e) {
                    write!(
                        out,
                        "\t{}{}",
                        if check.review { "Review · " } else { "" },
                        check.text
                    )
                    .unwrap();
                }
                out.push('\n');
            }
            if compare {
                out.push_str("Review offsets exceeding the larger of 2 Hz and one fitted linewidth, low line support (<40%), and ambiguous or missing sites. Fixed shifts constrain the fit and cannot confirm the assignment.\n");
            }
        }
    }
    if d.spectrum.axes.len() == 1
        && d.spectrum.axes[0]
            .nucleus
            .trim_start_matches('^')
            .eq_ignore_ascii_case("13C")
    {
        let doc_idx = workspace.and_then(|w| w.docs.iter().position(|doc| std::ptr::eq(doc, d)));
        let sources = workspace
            .zip(doc_idx)
            .map(|(w, idx)| w.carbon_edit_sources(idx))
            .unwrap_or_default();
        if !sources.is_empty() || !d.carbon_types.is_empty() {
            out.push_str("\nCarbon multiplicity (DEPT / APT / HSQC)\n");
            if !sources.is_empty() {
                let list = sources
                    .iter()
                    .map(|(_, src)| {
                        if src.inverted {
                            format!("{} ({}, inverted ±180°)", src.name, src.kind.label())
                        } else {
                            format!("{} ({})", src.name, src.kind.label())
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(" · ");
                writeln!(out, "Sources   {list}").unwrap();
                for (_, warn) in Workspace::carbon_polarity_warnings_from_sources(&sources) {
                    writeln!(out, "Warning   {warn}").unwrap();
                }
            }
            out.push_str("Shift (ppm)\tType\tStatus\tEvidence\tNote\n");
            for &p in &d.peaks {
                let info = if let Some((w, idx)) = workspace.zip(doc_idx) {
                    w.carbon_typing_from_sources(idx, p, &sources)
                } else {
                    d.manual_carbon_type(p)
                        .map(|kind| crate::work::CarbonTypingInfo {
                            kind,
                            manual: true,
                            evidence: vec!["Confirmed manually".into()],
                            caution: None,
                        })
                };
                if let Some(t) = info {
                    let status = if t.manual {
                        "Manual"
                    } else if t.kind.is_unambiguous() {
                        "Inferred"
                    } else {
                        "Ambiguous"
                    };
                    let ev = if t.evidence.is_empty() {
                        "—".to_owned()
                    } else {
                        t.evidence.join(" · ")
                    };
                    let note = t.caution.as_deref().unwrap_or("—");
                    writeln!(out, "{p:.2}\t{}\t{status}\t{ev}\t{note}", t.kind.code()).unwrap();
                }
            }
        }
    }
    if let Some(r) = &d.isolated {
        writeln!(out, "\nIsolated extra lines · {:.3}% combined residual\nUnassigned. Original simulation, assignments and coupling evidence unchanged.", 100. * r.relative_error).unwrap();
        out.push_str("Main peak (ppm)\tFWHM (Hz)\tArea (intensity × Hz)\tGaussian fraction\tLocal residual (%)\tShared shoulder (Hz, ratio, anchor ppm)\n");
        for line in &r.lines {
            write!(
                out,
                "{:.6}\t{:.4}\t{:.8e}\t{:.4}\t{:.3}\t",
                line.ppm,
                line.linewidth_hz,
                line.area,
                line.gaussian_fraction,
                100. * line.relative_error
            )
            .unwrap();
            if let Some(s) = line.shoulder {
                write!(
                    out,
                    "{:+.4}, {:.4}, {:.6}, {:.6}",
                    s.displacement_hz, s.height_ratio, s.anchors_ppm[0], s.anchors_ppm[1]
                )
                .unwrap();
            }
            out.push('\n');
        }
    }
    if let Some(p) = &d.provisional {
        writeln!(out, "\nProvisional proton groups · {:.3}% full residual\nRelative counts only. Singlets have unit weight. No atom assignments or coupling signs.", 100. * p.relative_error).unwrap();
        out.push_str("Group\tSite\tShift (ppm)\tRelative count\tFWHM (Hz)\tGaussian fraction\tArea per unit (intensity × Hz)\tLocal residual (%)\n");
        for (i, group) in p.groups.iter().enumerate() {
            let n = i + 1;
            let system = &group.system;
            for (k, s) in system.spins.iter().enumerate() {
                writeln!(
                    out,
                    "{n}\t{}\t{:.6}\t{}\t{:.3}\t{:.4}\t{:.8e}\t{:.3}",
                    k + 1,
                    s.ppm,
                    s.count,
                    system.linewidth_hz,
                    group.gaussian_fraction,
                    group.scale,
                    100. * group.relative_error
                )
                .unwrap();
            }
            for j in &system.couplings {
                writeln!(
                    out,
                    "Group {n} · sites {}–{} · |J| {:.4} Hz",
                    j.a + 1,
                    j.b + 1,
                    j.hz.abs()
                )
                .unwrap();
            }
        }
        for ppm in &p.unassigned_ppm {
            writeln!(out, "Unresolved signal\t{ppm:.6} ppm").unwrap();
        }
        warnings.extend(&p.warnings);
    }
    if let Some(a) = &d.analysis {
        let fit = &a.fit;
        let pred = &a.prediction;
        warnings.extend(&pred.warnings);
        warnings.extend(&fit.warnings);
        out.push_str("Model   Isotropic spin-½ Hamiltonian with full scalar coupling, including second-order effects.\n");
        let format_shape = |g: f64| {
            if g > 0. {
                format!("pseudo-Voigt ({:.0}% Gaussian)", 100. * g)
            } else {
                "Lorentzian".into()
            }
        };
        let lineshape = format_shape(fit.gaussian_fraction);
        if let Some(error) = a.local_error {
            writeln!(out,"Fit   Local refinement with a shared {lineshape} linewidth. Residual within ±22 Hz of initial shifts {:.2}% (overlaps counted once). Whole-trace residual includes unmodeled signals. No identity test.",100.*error).unwrap();
        } else if let Some(widths) = &fit.group_widths {
            let common_shape =
                if (widths.shared_gaussian_fraction - fit.gaussian_fraction).abs() >= 0.005 {
                    format!(" ({})", format_shape(widths.shared_gaussian_fraction))
                } else {
                    String::new()
                };
            writeln!(
                out,
                "Fit   Effective {lineshape} width by group, one area scale. Common-width fit {:.3} Hz{common_shape}, residual {:.2}%.",
                widths.shared_hz,
                widths.shared_error * 100.
            )
            .unwrap();
        } else {
            writeln!(
                out,
                "Fit   Multistart whole-trace optimization with a shared {lineshape} linewidth."
            )
            .unwrap();
        }
        if fit.clustered {
            out.push_str("Local quantum cluster approximation. Review J before use. Any boundary pairs in the review notes refer to the numbered sites below.\n");
        }
        writeln!(out, "Initial linewidth {:.4} Hz", a.initial.linewidth_hz).unwrap();
        out.push_str("Loss is dimensionless robust error relative to a blank model plus prior penalties. Lower values favor a fit on the same data.\n");
        let voigt_summary = if fit.gaussian_fraction > 0. {
            format!("   Voigt {:.0}% G", 100. * fit.gaussian_fraction)
        } else {
            String::new()
        };
        writeln!(out,"Fit loss {:.5}   Full-trace residual {:.2}%   {} {:.3} Hz{voigt_summary}   Scale {:.6e}   {} evaluations",
            fit.score,fit.relative_error*100.,if fit.group_widths.is_some() {"Base width"} else {"Linewidth"},fit.system.linewidth_hz,fit.scale,fit.evaluations).unwrap();
        if let Some(e) = fit.site_error {
            writeln!(out, "Residual in fitted windows (±20 Hz from supported sites, overlaps counted once) {:.2}%",e*100.).unwrap();
        }
        out.push_str(
            "Assignments are provisional. Other structures may explain the observations.\n",
        );
        out.push_str("Observed intensity is the fraction of predicted intensity supported by the measured trace. σ is the prior width. Start gives the input to the final refinement.\n");
        if let Some(r) = &fit.local_review {
            if let Some(t) = &r.weak_trial {
                writeln!(out,"Unapplied trial · sites {}–{} · start {:+.2} Hz · fitted {:+.3} Hz · starting-window residual {:.2}% on the same data. Sign relative to the starting model. Verify independently.",t.a+1,t.b+1,t.start_hz,t.fitted_hz,100.*t.window_error).unwrap();
            }
            for p in &r.suggestions {
                writeln!(out,"Possible ¹³C satellite pair from {:.5} ppm, |¹JCH| {:.2} Hz, assumed midpoint offset {:+.2} Hz (−0.002 ppm, not applied).",p.parent_ppm,p.j_hz,p.isotope_shift_hz).unwrap();
            }
            for (kind, list) in [
                ("Extra intensity", &r.extra_ppm),
                ("Overlap or height mismatch", &r.overlap_ppm),
            ] {
                for v in list {
                    writeln!(
                        out,
                        "{kind} near {v:.5} ppm (local residual, identity unknown)."
                    )
                    .unwrap();
                }
            }
        }
        for (pair, j) in &fit.satellites {
            writeln!(out,"External ¹³C satellites · parent {:.6} ppm · abundance {:.3}% · midpoint offset {:+.3} Hz · |¹JCH| {:.3} ± {:.3} Hz search → {:.3} Hz · calibration side {}. Simulation includes both satellites, excludes the external parent.",
                pair.parent_ppm,100.*pair.abundance, pair.isotope_shift_hz,pair.j_hz,pair.refine_hz,j,
                if pair.refine_hz == 0. { "none (fixed)" } else if pair.isolated_side > 0 { "higher ppm" } else { "lower ppm" }).unwrap();
        }
        out.push_str("Local residual compares the total fit to the measured trace within ±20 Hz of a site. Overlap can contribute.\n");
        let width_header = if fit.group_widths.is_some() {
            "\tModel FWHM (Hz)"
        } else {
            ""
        };
        writeln!(out,"\nSite\tAtom IDs (parent first)\tCount\tPrior (ppm)\tStart (ppm)\tσ (ppm)\tFit (ppm)\tObserved intensity\tLocal residual\tPinned{width_header}").unwrap();
        let site = |i: usize| {
            let names: Vec<_> = pred
                .copies(i)
                .filter_map(|c| c.first().map(|&id| site_name(molecule, id)))
                .collect();
            format!(
                "{}{}",
                names.join("/"),
                crate::simulation::spin_suffix(pred, i)
            )
        };
        for (i, spin) in fit.system.spins.iter().enumerate() {
            let ids = pred.atom_ids[i]
                .iter()
                .map(u64::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let prior = &pred.system.spins[i];
            write!(
                out,
                "{}\t{ids}\t{}\t{:.5}\t{:.5}\t{:.4}\t{:.5}\t{:.1}%\t{}\t{}",
                if s.axes[0].nucleus == "1H" {
                    if fit.clustered {
                        format!("{} · H on {}", i + 1, site(i))
                    } else {
                        format!("H on {}", site(i))
                    }
                } else {
                    site(i)
                },
                spin.nuclei(),
                prior.ppm,
                a.initial.spins[i].ppm,
                prior.sigma_ppm,
                spin.ppm,
                fit.support[i] * 100.,
                d.site_residual(fit, i),
                spin.pinned
            )
            .unwrap();
            if let Some(w) = &fit.group_widths {
                write!(
                    out,
                    "\t{:.3}{}",
                    w.hz[i],
                    if w.limited[i] { " (limit)" } else { "" }
                )
                .unwrap();
            }
            out.push('\n');
        }
        if let Some(renmr::spin::MethyleneReview::Split {
            pooled_error,
            sensitive_to_singlet,
            local_residual,
            relative_signs,
            diagnostic_dispersion_deg,
        }) = fit.methylene
        {
            writeln!(
                out,
                "\nCH₂ test · pooled residual {:.2}% · split residual {:.2}%",
                pooled_error * 100.,
                fit.relative_error * 100.
            )
            .unwrap();
            out.push_str("Assumed ²JHH < 0 and ³JHH ≥ 0 for this pair. Magnitudes depend on these assumptions. The fit does not determine the signs.\n");
            out.push_str("For edges touching the split pair, σ sets search bounds without a quadratic penalty. Other priors are unchanged.\n");
            use renmr::spin::RelativeSigns;
            out.push_str(match relative_signs {
                RelativeSigns::Sensitive => "Relative signs · a different pattern improves the local refit. Review J magnitudes.\n",
                RelativeSigns::NoPreference => "Relative signs · no clear improvement across eight local trials. The signs remain assumptions.\n",
                RelativeSigns::PoorProfiles => "Relative signs · excess residual in all eight trials. Check phase, overlap and line shape.\n",
                RelativeSigns::Skipped => "Relative signs · skipped because the split or the comparison regions were insufficient.\n",
            });
            if let Some(angle) = diagnostic_dispersion_deg {
                writeln!(out,"Diagnostic only · {angle:+.2}° common dispersion estimated outside CH and CH₂. The spectrum and accepted fit are unchanged. Verify phase before interpreting J.").unwrap();
            }
            if sensitive_to_singlet
                || diagnostic_dispersion_deg.is_some()
                || local_residual
                || matches!(
                    relative_signs,
                    RelativeSigns::PoorProfiles | RelativeSigns::Sensitive
                )
            {
                out.push_str("Candidate J values only. Digits preserve the optimizer output and do not represent measurement precision.\n");
            }
            if sensitive_to_singlet {
                out.push_str("The two initial estimates of singlet intensity did not give consistent accepted solutions.\n");
            }
            if local_residual {
                out.push_str("Check the CH and CH₂ residuals before interpreting J.\n");
            }
        }
        if !fit.system.couplings.is_empty() {
            out.push_str("\nCouplings\nSites\tPrior (Hz)\tStart (Hz)\tσ (Hz)\tFit (Hz)\tReview\n");
            for (k, ((j, p), init)) in fit
                .system
                .couplings
                .iter()
                .zip(&pred.system.couplings)
                .zip(&a.initial.couplings)
                .enumerate()
            {
                let review = match (d.coupling_caution(k), fit.methylene_alternative) {
                    (Some(reason), Some(alt)) => format!(
                        "Candidate · {reason} · competing |J| {:.3} Hz",
                        alt.magnitude_hz[k]
                    ),
                    (Some(reason), None) => format!("Candidate · {reason}"),
                    _ => "—".into(),
                };
                let review = if a.coupling_locked(k) {
                    if review == "—" {
                        "Fixed".into()
                    } else {
                        format!("Fixed · {review}")
                    }
                } else {
                    review
                };
                writeln!(
                    out,
                    "{}–{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{review}",
                    site(j.a),
                    site(j.b),
                    p.hz,
                    init.hz,
                    if a.coupling_locked(k) { 0. } else { p.sigma_hz },
                    j.hz
                )
                .unwrap();
            }
        }
        if let Some(m) = molecule.filter(|m| !m.conformers.is_empty()) {
            let checks = a.geometry_review(m, &s.axes[0]);
            if !checks.is_empty() {
                out.push_str("\nKarplus review · vicinal ³JHH (Hz)\nGeometry may have influenced the fit. Compare magnitudes only. A warning requires a supported discrepancy over 4 Hz beyond the supplied conformer range. A missing warning leaves stereochemistry open.\nPair\tFitted |J|\t3D estimate\tDifference\tConformers\tH pairs\tReview\n");
                for check in checks {
                    let [i, j] = check.sites;
                    let value =
                        |hz: Option<f64>| hz.map_or_else(|| "—".to_string(), |v| format!("{v:.2}"));
                    writeln!(
                        out,
                        "{}–{}\t{:.2}\t{}\t{}\t{}\t{}\t{}{}",
                        site(i),
                        site(j),
                        check.fitted_hz.abs(),
                        value(check.expected_hz),
                        value(check.delta_hz),
                        check.conformers,
                        check.pairs,
                        if check.review {
                            "Check geometry · "
                        } else {
                            ""
                        },
                        check.note
                    )
                    .unwrap();
                }
            }
        } else if s.axes[0].nucleus == "1H" && !fit.system.couplings.is_empty() {
            out.push_str(
                "\nKarplus review unavailable · load a matching 3D structure with hydrogen positions.\n",
            );
        }
        if let Some(alt) = fit.methylene_alternative {
            out.push_str("\nAlternative coupling magnitudes · review only\nFour opposite-vicinal-sign profiles agree. Values come from the best local profile. Current fit unchanged. Absolute signs unresolved.\nSites\tCurrent |J| (Hz)\tTrial |J| (Hz)\n");
            for (edge, value) in fit.system.couplings.iter().zip(alt.magnitude_hz) {
                writeln!(
                    out,
                    "{}–{}\t{:.3}\t{value:.3}",
                    site(edge.a),
                    site(edge.b),
                    edge.hz.abs()
                )
                .unwrap();
            }
            writeln!(out, "Local RMS in estimated noise units · assumed signs refit {:.3} · best opposite-sign trial {:.3}. Equal weight for the CH₂ and CH windows. This comparison is separate from the whole-spectrum fit.",alt.profile_rms[0],alt.profile_rms[1]).unwrap();
            writeln!(out, "Trial FWHM {:.3} Hz · largest within-pair magnitude range {:.3} Hz across four trials. This range measures sensitivity to the tested signs. Shared bias can remain.", alt.linewidth_hz,alt.max_spread_hz).unwrap();
        }
        let residuals = d.residual_peaks();
        if !residuals.is_empty() {
            let max = s
                .data
                .iter()
                .map(|z| z.re.abs())
                .fold(f64::MIN_POSITIVE, f64::max);
            let mut unassigned = 0;
            let mut near = 0;
            for &(p, _) in &residuals {
                if d.origin(p) == "Unexplained" {
                    if d.near_fit(p).is_some() {
                        near += 1;
                    } else {
                        unassigned += 1;
                    }
                }
            }
            writeln!(
                out,
                "\nResidual maxima   {}   {near} near fitted sites (±22 Hz)",
                unassigned_label(unassigned)
            )
            .unwrap();
            out.push_str("Check overlap, phase and line shape near fitted sites. Heights are relative to the measured maximum.\nPosition (ppm)\tHeight (%)\tObservation\n");
            for (p, height) in residuals {
                writeln!(
                    out,
                    "{p:.5}\t{:.2}\t{}",
                    height * 100. / max,
                    observation(d, p, molecule)
                )
                .unwrap();
            }
        }
        match &a.checks {
            Ok(candidate) => {
                warnings.extend(&candidate.warnings);
                writeln!(
                    out,
                    "\nStructure checks   Mean structural screening score {:.3} (0–1)",
                    candidate.score
                )
                .unwrap();
                out.push_str("Heuristic agreement of picked observations with structure predictions. This score is independent of fitted site intensities and is not a probability.\n");
                for e in &candidate.evidence {
                    let matches = |doc: &Document| match e.experiment {
                        Experiment::Proton => doc.label() == "¹H",
                        Experiment::Carbon => doc.label() == "¹³C",
                        Experiment::Hsqc => doc.hsqc(),
                        _ => false,
                    };
                    // Evidence has an experiment type, but no acquisition ID.
                    // Only attribute a line when its source is unambiguous.
                    let experiment = if let Some(w) = workspace {
                        let mut sources = w
                            .docs
                            .iter()
                            .enumerate()
                            .filter(|(i, doc)| (*i == w.active || doc.include) && matches(doc));
                        let first = sources.next().map(|(_, doc)| doc);
                        first.filter(|_| sources.next().is_none())
                    } else {
                        matches(d).then_some(d)
                    };
                    writeln!(
                        out,
                        "{:?}   {} matched   Screen score {:.3}",
                        e.experiment, e.matched, e.score
                    )
                    .unwrap();
                    for &(x, y) in &e.unexplained {
                        let note = experiment.map_or_else(
                            || "—".to_owned(),
                            |doc| {
                                if let Some(y) = y {
                                    cross_note(doc, x, y)
                                } else {
                                    observation(doc, x, molecule)
                                }
                            },
                        );
                        let position =
                            y.map_or_else(|| format!("{x:.4}"), |y| format!("{x:.4} / {y:.4}"));
                        writeln!(out, "  Unmatched in screen   {position} ppm   {note}").unwrap();
                    }
                    if !e.missing.is_empty() {
                        out.push_str("  Missing predictions (ppm)");
                        for (x, y) in &e.missing {
                            if let Some(y) = y {
                                write!(out, "   ({x:.4}, {y:.4})").unwrap();
                            } else {
                                write!(out, "   {x:.4}").unwrap();
                            }
                        }
                        out.push('\n');
                    }
                }
            }
            Err(e) => warnings.push(e),
        }
    }
    if let Some(w) = workspace {
        linked_experiments(&mut out, w);
    }
    if let Some(rankings) = results {
        if !rankings.fits.is_empty() {
            out.push_str("\nWhole-trace comparison, lowest loss first\nStructure\tLoss\tRelative residual\tConflicting evidence\n");
            for (name, a) in &rankings.fits {
                writeln!(
                    out,
                    "{name}\t{:.6}\t{:.3}%\t{}",
                    a.fit.score,
                    a.fit.relative_error * 100.,
                    a.conflict()
                )
                .unwrap();
            }
        }
        let r = &rankings.evidence;
        warnings.extend(&r.warnings);
        writeln!(out, "\nCandidate comparison   {} examined", r.examined).unwrap();
        out.push_str("Screen score\tStructure\tConflicting evidence\n");
        for candidate in &r.candidates {
            writeln!(
                out,
                "{:.5}\t{}\t{}",
                candidate.score,
                candidate.smiles,
                if candidate.poor_match { "yes" } else { "no" }
            )
            .unwrap();
        }
    }
    if !warnings.is_empty() {
        out.push_str("\nReview notes\n");
        let mut seen = std::collections::BTreeSet::new();
        for w in warnings {
            if seen.insert(w) {
                writeln!(out, "- {w}").unwrap();
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::work::{Analysis, Msg, Workspace};
    use renmr::{Axis, C, Dataset, case, structure};
    use std::sync::Arc;

    #[test]
    fn input_id_is_portable_and_independent_of_the_proposed_structure() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let original = w.docs[0].input_id().to_owned();
        w.set_structure("COC".into());
        let report = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(report.contains(&original));
        assert!(report.contains("No active spin fit for this spectrum"));
        assert!(report.contains("Input   COC"));
        assert!(report.contains("Formula   C2H6O "));
        let d = &mut w.docs[0];
        let mut raw = renmr::Dataset {
            axes: vec![renmr::Axis {
                nucleus: "1H".into(),
                points: 2,
                width_hz: 3200.,
                frequency_mhz: 400.,
                center_ppm: 4.5,
                delay: 0.25,
                conjugate: true,
                ..Default::default()
            }],
            data: vec![renmr::C::new(1., -2.), renmr::C::new(3., 4.)],
            ..Default::default()
        };
        // Independent reference vector serialized with Python struct.pack.
        d.raw = Arc::new(raw.clone());
        d.input_id = Default::default();
        let expected = "fb5380a0a5598e4e38539b8e4c4855e369f9d93cc062fe55906cf3293cb85f7c";
        assert_eq!(d.input_id(), expected);
        raw.data[0].im = 2.;
        d.raw = Arc::new(raw);
        d.input_id = Default::default();
        assert_ne!(d.input_id(), expected);
    }

    #[test]
    fn report_identifies_the_packaged_build() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let report = String::from_utf8(workspace_report(&w).1).unwrap();
        let version = env!("CARGO_PKG_VERSION");
        match option_env!("RENMR_DEV_REVISION") {
            Some(sha) if !sha.is_empty() => {
                assert!(report.starts_with(&format!("ReNMR Dev · {}   |", &sha[..12])));
                assert!(report.contains(&format!(
                    "Package version   {version}   Source commit   {sha}\n"
                )));
            }
            _ => {
                assert!(report.starts_with(&format!("ReNMR {version}   |")));
                assert!(!report.contains("Source commit"));
            }
        }
    }

    #[test]
    fn mixture_comparison_exports_and_clears_on_switch() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let json = br#"{"max_shift_ppm":0.1,"library":[{"name":"trial","sites":[[2.28,3]],"J":[],"width":1.0}]}"#;
        let m = spin::fit_library(&json[..], &w.docs[0].spectrum).unwrap();
        let csv = String::from_utf8(mixture_csv(&w.docs[0], &m.fit).1).unwrap();
        assert!(csv.starts_with("ppm,measured,mixture_fit,residual,baseline"));
        assert_eq!(csv.lines().count(), m.fit.simulated.len() + 1);
        w.docs[0].mixture = Some(Arc::new(m));
        let report = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(report.contains("trial\tDetected"));
        w.select(1);
        assert!(w.docs[1].mixture.is_none());
        assert!(w.docs[0].mixture.is_some());
        assert!(
            !String::from_utf8(workspace_report(&w).1)
                .unwrap()
                .contains("trial\tDetected")
        );
    }

    #[test]
    fn integrated_quartet_counts_both_split_sites() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let d = &mut w.docs[0];
        let s = &d.spectrum;
        let axis = &s.axes[0];
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let measured: Vec<_> = s.data.iter().map(|z| z.re).collect();
        let mut model =
            crate::simulation::Model::predicted(&structure::parse(&w.source).unwrap(), "1H")
                .unwrap();
        model.split(2).unwrap();
        let mut fit = spin::fit(&model.start, &ppm, &measured, axis.frequency_mhz).unwrap();
        let b = fit.system.spins.len() - 1;
        fit.system.spins[2].ppm = 4.187;
        fit.system.spins[b].ppm = 4.230;
        fit.support[2] = 0.8;
        fit.support[b] = 0.8;
        d.analysis = Some(Arc::new(Analysis {
            fragment: None,
            local_error: None,
            initial: model.start,
            prediction: model.prediction,
            lines: spin::lines(&fit.system, axis.frequency_mhz).unwrap(),
            fit,
            checks: case::check(&w.source, &[s]),
        }));
        let quartet = d.groups.iter().find(|g| g.label == "q").unwrap();
        assert_eq!(d.model_h(quartet), Some(2));
        // Exercise the discrepancy column with an explicitly wrong
        // normalization, independent of integration-boundary improvements.
        d.area_units = 4;
        let report = String::from_utf8(encode(d, true, &w.source, None).1).unwrap();
        let relative = quartet.area * d.area_units as f64 / d.area_group().unwrap().area;
        assert!(report.contains(&format!("{relative:.2}\t2\tDiffers by >15%")));
        assert!(report.contains("Combined window · model H sums several fitted sites"));
        let mut combined = quartet.clone();
        assert!(report.contains("Review both sides of each area mismatch"));
        d.area_units = 1;
        d.area_basis = crate::work::AreaBasis::Ratio;
        let reference = d.area_group().unwrap();
        let expected = 2. / d.model_h(reference).unwrap() as f64;
        combined.area = 1.19 * expected * reference.area;
        let r = d.area_reading(&combined, Some(reference));
        assert!(r.combined && r.discrepancy);
        assert_eq!(r.expected_ratio, Some(expected));
        assert!((r.value.unwrap() - 1.19 * expected).abs() < 1e-9);
        assert!(!d.area_calibrated());
        combined.area = 1.11 * expected * reference.area;
        assert!(!d.area_reading(&combined, Some(reference)).discrepancy);
        assert!(!d.area_reading(&combined, None).discrepancy);
        Arc::get_mut(d.analysis.as_mut().unwrap())
            .unwrap()
            .fit
            .support[b] = 0.1;
        assert_eq!(d.model_h(quartet), None);

        // Isolate a 3H anchor and the other 3H singlet with a deliberately
        // different measured area. Include only the latter in the audit.
        let mut anchor = d.group(1.29).unwrap().clone();
        let mut other = d.group(2.28).unwrap().clone();
        anchor.area = 10.;
        other.area = 8.;
        d.area_reference = Some(anchor.ppm);
        d.area_units = 3;
        d.area_basis = crate::work::AreaBasis::Manual(anchor.area);
        other.additional_lines = 2;
        d.groups = vec![other, anchor];
        d.picks.satellite_hints.clear();
        assert_eq!(d.matched_h(), Some((2.4, 3)));
        let report = String::from_utf8(encode(d, true, &w.source, None).1).unwrap();
        assert!(report.contains("2 extra outside main pattern"));
        assert!(report.contains("excluding the reference   2.40 relative H / 3 model H"));
        d.groups.remove(0);
        assert_eq!(d.matched_h(), None);
    }

    #[test]
    fn fitted_example_includes_assignments_and_signed_residual() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        let d = &mut w.docs[0];
        let s = &d.spectrum;
        let axis = &s.axes[0];
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let measured: Vec<_> = s.data.iter().map(|z| z.re).collect();
        let prediction = structure::parse(&w.source)
            .unwrap()
            .predict(&axis.nucleus)
            .unwrap();
        let fit = spin::fit(&prediction.system, &ppm, &measured, axis.frequency_mhz).unwrap();
        d.analysis = Some(Arc::new(Analysis {
            fragment: None,
            local_error: None,
            initial: prediction.system.clone(),
            lines: spin::lines(&fit.system, axis.frequency_mhz).unwrap(),
            prediction,
            fit,
            checks: case::check(&w.source, &[s]),
        }));
        let results = case::rank(&["CCOC(=O)CC(C)=O", "COC"], &[s]).unwrap();
        let rankings = Rankings {
            evidence: results,
            fits: vec![],
        };
        let (name, bytes) = encode(d, true, &w.source, Some(&rankings));
        let report = String::from_utf8(bytes).unwrap();
        assert!(name.ends_with(".txt"));
        let center = d.area_group().unwrap().ppm;
        assert!((center - 2.280).abs() < 0.001);
        assert!(report.contains(&format!("(example preset)   {center:.5} ppm = 3 H")));
        for label in [
            "Candidate comparison   2 examined",
            "Processing history",
            "TMS",
            "Observed multiplets",
            "Atom IDs",
            "Couplings",
            "Structure checks",
            "LB 0.15 Hz (default)",
            "Phase pivot at carrier 4.742",
            "Formula   C6H10O3",
            "C1–C3",
            "H on C1\t1,10,11,12",
            "Relative H\tModel H",
            "Peak S/N",
            "Baseline true (Robust)",
            "3.00\t3",
            "Differs by >15% from model H",
            "Observed intensity\tLocal residual",
            "pseudo-Voigt",
            "4 unassigned lines   4 near fitted sites",
            "Near C3 fit",
        ] {
            assert!(report.contains(label), "{label}");
        }
        let solvent = report
            .lines()
            .find(|line| line.contains("Unmatched in screen") && line.ends_with("Possible CHCl₃"))
            .unwrap();
        let shift = solvent
            .split_whitespace()
            .nth(3)
            .unwrap()
            .parse::<f64>()
            .unwrap();
        assert!((shift - 7.2784).abs() < 0.001, "{solvent}");
        let csv = String::from_utf8(encode(d, false, "", None).1).unwrap();
        let mut rows = csv.lines();
        assert_eq!(rows.next(), Some("ppm,measured,simulated,residual"));
        for (i, line) in rows.enumerate() {
            let fields: Vec<f64> = line.split(',').map(|v| v.parse().unwrap()).collect();
            assert_eq!(fields[0], ppm[i]);
            assert_eq!(fields[1], measured[i]);
            assert_eq!(fields[3], fields[1] - fields[2]);
        }
        let linked = String::from_utf8(workspace_report(&w).1).unwrap();
        let carbon = [21.226, 30.192, 14.286, 14.105].map(|ppm| {
            let peak = w.docs[1]
                .peaks
                .iter()
                .find(|&&x| (x - ppm).abs() < 0.005)
                .unwrap();
            format!("¹³C {peak:.3}")
        });
        for text in [
            "¹H residual 1.959",
            "¹H residual 4.982",
            &carbon[0],
            "Near ¹H fit for C2",
            &carbon[1],
            "Shared window · competing ¹³C candidates",
            &carbon[2],
            &carbon[3],
            "Possible F1 sidelobe",
            "Possible F2 sidelobe",
            "Carbon links via HSQC are tentative",
        ] {
            assert!(linked.contains(text), "{text}");
        }
        assert!(!linked.contains("Hsqc   "));
        w.demo = false;
        assert!(
            !String::from_utf8(workspace_report(&w).1)
                .unwrap()
                .contains("Linked experiments")
        );
        w.docs[2].include = true;
        let linked = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(linked.contains("Linked experiments"));
        assert!(linked.contains("¹H residual 4.982"));
        assert!(!linked.contains(&carbon[3]));

        // An automatic reference has unit area even when the fit predicts 3 H.
        let _ = w.update(Msg::AutoArea);
        let ratios = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(ratios.contains("Area ratio\tModel H"));
        assert!(ratios.contains("1.00\t3\t—"));
        assert!(!ratios.contains("ppm = 1 H"));
        assert!(!ratios.contains("Differs by >15%"));
        // A count applied from a proposed fit has a traceable origin.
        let g = w.docs[0].group(2.28).unwrap().ppm;
        let _ = w.update(Msg::Normalize(g));
        assert_eq!(w.docs[0].suggested_count(), Ok(3));
        use crate::{
            Sheet,
            plot::{Action, Tool},
        };
        let _ = w.update(Msg::Sheet(Sheet::Integrals));
        let _ = w.update(Msg::UseModelCount);
        assert_eq!(w.sheet, Sheet::Signals);
        assert_eq!(w.tool, Tool::Zoom);
        let _ = w.update(Msg::Sheet(Sheet::Integrals));
        assert_eq!(w.sheet, Sheet::Integrals);
        assert_eq!(w.docs[0].integral_units, Some(3));
        let _ = w.update(Msg::Sheet(Sheet::Signals));
        let model = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(model.contains("count adopted from proposed model"));
        assert!(model.contains("Matched windows excluding the reference"));
        assert!(model.contains("ppm = 3 H"));
        assert!(w.docs[0].suggested_count().is_err());
        let _ = w.update(Msg::Restore);
        assert!(!w.docs[0].area_calibrated());
        let _ = w.update(Msg::Restore);
        assert_eq!(String::from_utf8(workspace_report(&w).1).unwrap(), ratios);
        let _ = w.update(Msg::AreaUnits(1));
        let calibrated = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(calibrated.contains("Relative H\tModel H"));
        assert!(calibrated.contains("ppm = 1 H"));
        assert!(calibrated.contains("1.00\t3\tDiffers by >15%"));
        let _ = w.update(Msg::AreaUnits(3));
        let corrected = String::from_utf8(workspace_report(&w).1).unwrap();
        assert!(corrected.contains("3.00\t3\t—"));
        let selected = w.docs[0].area_group().unwrap().ppm;
        let _ = w.update(Msg::Normalize(selected));
        let reset = String::from_utf8(workspace_report(&w).1).unwrap();
        assert_eq!(reset, ratios);

        // Exercise the model-derived custom copy separately. Linked 2D
        // studies retain only the last three edits in the undo buffer.
        let _ = w.update(Msg::Normalize(g));
        let _ = w.update(Msg::UseModelCount);
        let _ = w.update(Msg::Integration);
        let i = w.docs[0].region_reference.unwrap();
        let (hi, lo, _) = w.docs[0].regions[i];
        let _ = w.update(Msg::Plot(Action::Resize(i, hi + 0.002, lo)));
        assert!(w.docs[0].custom_ranges);
        assert_eq!(w.docs[0].integral_units, Some(3));
        let custom = String::from_utf8(workspace_report(&w).1).unwrap();
        let _ = w.update(Msg::Candidate("COC".into()));
        assert!(!w.docs[0].area_calibrated());
        assert!(w.docs[0].integral_units.is_none());
        assert!(
            !String::from_utf8(workspace_report(&w).1)
                .unwrap()
                .contains("count adopted from proposed model")
        );
        let _ = w.update(Msg::Restore);
        assert_eq!(String::from_utf8(workspace_report(&w).1).unwrap(), custom);
        let _ = w.update(Msg::Restore);
        assert_eq!(String::from_utf8(workspace_report(&w).1).unwrap(), model);
    }

    #[test]
    fn defaults_and_difference_provenance_survive_export() {
        let mut w = Workspace::default();
        let _ = w.update(Msg::Demo);
        assert!(text_report(&w.docs[1], "", None, None).contains("LB 1 Hz (default)"));
        assert!(text_report(&w.docs[2], "", None, None).contains("LB 0 Hz (default)"));
        let d = &mut w.docs[0];
        let provenance = "Sample A − 0.75 × blank B";
        d.difference = Some(provenance.into());
        Arc::make_mut(&mut d.spectrum)
            .warnings
            .push(provenance.into());
        let report = text_report(d, "", None, None);
        assert!(report.contains("Derived spectrum   Sample A − 0.75 × blank B"));
        assert!(report.contains("- Sample A − 0.75 × blank B"));
    }

    #[test]
    fn two_dimensional_matrix_uses_direct_axis_for_columns() {
        let x = Axis {
            points: 3,
            width_hz: 300.,
            frequency_mhz: 100.,
            center_ppm: 0.5,
            ..Default::default()
        };
        let y = Axis {
            points: 2,
            width_hz: 400.,
            center_ppm: 10.,
            ..x.clone()
        };
        let s = Arc::new(Dataset {
            processed: true,
            axes: vec![x, y],
            data: (0..6).map(|i| C::new(i as f64, 0.)).collect(),
            ..Default::default()
        });
        let d = Document {
            mixture: None,
            provisional: None,
            isolated: None,
            fit_on_select: false,
            can_phase_1d: false,
            quality: None,
            parked: Default::default(),
            name: "folder/HSQC".into(),
            difference: None,
            raw: s.clone(),
            input_id: Default::default(),
            spectrum: s,
            settings: Default::default(),
            coupled: Default::default(),
            estimated_phase: None,
            review_broadening_hz: None,
            marker: None,
            history: vec![],
            picks: Default::default(),
            peaks: vec![],
            groups: vec![],
            cross: vec![],
            secondary_start: 0,
            pick_percent: 2,
            area_units: 1,
            area_basis: crate::work::AreaBasis::Ratio,
            area_reference: None,
            custom_ranges: false,
            adjusted_signals: false,
            integral_units: None,
            integral_basis: crate::work::AreaBasis::Ratio,
            region_reference: None,
            regions: vec![],
            region_checks: vec![],
            line_review: None,
            signal_checks: vec![],
            view: Default::default(),
            analysis: None,
            include: false,
            linked: false,
            signal_tags: vec![],
            multiplet_overrides: vec![],
            manual_assignments: vec![],
            f2_trace: Default::default(),
            f1_trace: Default::default(),
            volumes_2d: vec![],
            volume_reference: None,
            volume_units: 1,
            carbon_types: vec![],
            invert_edit_sign: false,
            edit_role: renmr::process::CarbonEditRole::Auto,
            qnmr: Default::default(),
        };
        let (name, bytes) = encode(&d, false, "", None);
        assert_eq!(name, "HSQC-spectrum.csv");
        assert_eq!(
            bytes,
            b"indirect_ppm/direct_ppm,2,1,0\n12,0,1,2\n10,3,4,5\n"
        );
    }

    #[test]
    fn jcamp_and_nmredata_export_from_demo_workspace() {
        let mut w = Workspace::default();
        let _ = w.update(crate::work::Msg::Demo);

        // 1. 1D 1H JCAMP-DX export round-trips cleanly back through renmr::jcamp::read
        let (jdx_name, jdx_bytes) = jcamp(&w.docs[0]).expect("export 1H JCAMP-DX");
        assert!(jdx_name.ends_with(".jdx"), "name: {jdx_name}");
        let jdx_text = String::from_utf8(jdx_bytes).unwrap();
        let reloaded = renmr::jcamp::read(&jdx_text).expect("reload exported JCAMP-DX");
        assert!(reloaded.processed);
        assert_eq!(reloaded.axes[0].nucleus, "1H");
        assert_eq!(reloaded.axes[0].points, w.docs[0].spectrum.axes[0].points);
        assert!((reloaded.axes[0].center_ppm - w.docs[0].spectrum.axes[0].center_ppm).abs() < 1e-5);

        // 2. 2D HSQC rejects JCAMP-DX export cleanly
        assert!(jcamp(&w.docs[2]).is_err());

        // 3. No assignments yet -> clean error required by NMReDATA v2.0 (B5)
        assert!(nmredata(&w).is_err());

        // 4. Pin manual 1H and 13C assignments and export NMReDATA v2.0 .nmredata.sdf
        let h_ppm = w.docs[0].groups[0].ppm;
        let c_atom = w.molecule.as_ref().unwrap().atoms[0].id;
        w.docs[0]
            .manual_assignments
            .push(crate::work::ManualAssignment {
                ppm: h_ppm,
                indirect_ppm: None,
                atom_id: c_atom,
            });
        let c_ppm = w.docs[1].peaks[0];
        w.docs[1]
            .manual_assignments
            .push(crate::work::ManualAssignment {
                ppm: c_ppm,
                indirect_ppm: None,
                atom_id: c_atom,
            });

        let (sdf_name, sdf_bytes) = nmredata(&w).expect("export NMReDATA SDF");
        assert!(sdf_name.ends_with(".nmredata.sdf"), "name: {sdf_name}");
        let sdf = String::from_utf8(sdf_bytes).unwrap();
        assert!(sdf.contains("V2000"));
        assert!(sdf.contains(">  <NMREDATA_VERSION>\n2.0\\"));
        assert!(sdf.contains(">  <NMREDATA_LEVEL>\n0\\"));
        assert!(sdf.contains(">  <NMREDATA_ID>\nTitle="));
        assert!(sdf.contains("DB_ID=ReNMR-"));
        assert!(sdf.contains(">  <NMREDATA_SOLVENT>\nCDCl3\\"));
        assert!(sdf.contains(">  <NMREDATA_ASSIGNMENT>"));
        assert!(sdf.contains(">  <NMREDATA_1D_1H>"));
        assert!(sdf.contains(">  <NMREDATA_1D_13C>"));
        assert!(sdf.contains(">  <NMREDATA_2D_13C_1J_1H>\nCorType=HSQC\\"));
        assert!(sdf.contains("Spectrum_Location=none\\"));
        assert!(sdf.trim_end().ends_with("$$$$"));

        // 5. Missing structure gives a clean error
        w.molecule = None;
        assert!(nmredata(&w).is_err());
    }

    #[test]
    fn nmredata_export_keeps_explicit_h_auto_split_ch2_distinct() {
        let mut w = Workspace::default();
        let _ = w.update(crate::work::Msg::Demo);
        let mol = renmr::structure::parse("CC1C([H])([H])OCO1").unwrap();
        let pred = mol.predict("1H").unwrap();
        // Auto-split C3 has explicit hydrogens: [3, 4] and [3, 5].
        let split_sites: Vec<usize> = pred
            .atom_ids
            .iter()
            .enumerate()
            .filter(|(_, ids)| ids.first() == Some(&3))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(split_sites.len(), 2);
        let mut sys = pred.system.clone();
        let [sa, sb] = [split_sites[0], split_sites[1]];
        sys.spins[sa].ppm = 3.30;
        sys.spins[sb].ppm = 3.90;
        let axis = &w.docs[0].spectrum.axes[0];
        let ppm: Vec<_> = (0..axis.points).map(|i| axis.ppm(i)).collect();
        let mhz = axis.frequency_mhz;
        let y = renmr::spin::simulate(&sys, &ppm, mhz).unwrap();
        let fit =
            renmr::spin::fit_from_with_cancel(&pred.system, &sys, &ppm, &y, mhz, || false).unwrap();
        let template = w.docs[0].groups[0].clone();
        let mk_group = |center: f64| {
            let mut g = template.clone();
            g.ppm = center;
            g.interval_ppm = [center - 0.08, center + 0.08];
            g.area = 1.0;
            g.label = "dd".into();
            g.j_hz = Some(10.0);
            g
        };
        w.molecule = Some(mol);
        w.docs[0].manual_assignments.clear();
        w.docs[0].area_reference = None;
        w.docs[0].picks = Default::default();
        w.docs[0].groups = vec![
            mk_group(fit.system.spins[sa].ppm),
            mk_group(fit.system.spins[sb].ppm),
        ];
        w.docs[0].analysis = Some(std::sync::Arc::new(crate::work::Analysis {
            fragment: None,
            local_error: None,
            lines: renmr::spin::lines(&fit.system, mhz).unwrap(),
            fit,
            prediction: pred,
            initial: sys,
            checks: Err(String::new()),
        }));
        let (_, sdf_bytes) = nmredata(&w).expect("export NMReDATA SDF with explicit-H split CH2");
        let sdf = String::from_utf8(sdf_bytes).unwrap();
        let assign_block = sdf
            .split(">  <NMREDATA_ASSIGNMENT>")
            .nth(1)
            .unwrap()
            .split("\n\n")
            .next()
            .unwrap();
        assert!(
            assign_block.contains("H3a, 3.3") && assign_block.contains("H3b, 3.9"),
            "split explicit-H CH2 should export distinct H3a and H3b labels:\n{assign_block}"
        );
        assert!(
            !sdf.contains("H3, H3,"),
            "must never emit a self-coupling row for a split CH2:\n{sdf}"
        );
    }
}
