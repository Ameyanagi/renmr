//! Constitutional symmetry of the drawing. Equivalent proton groups in
//! separate, mutually uncoupled spin systems give one signal. They are pooled
//! into one system with a copy count when a graph automorphism exchanges them
//! and can act as a symmetry of the time-averaged structure. Without stereo
//! labels the exchanged halves are assumed to have matching configurations.
use super::*;
use crate::spin::System;

/// Within-component constitutional symmetry ties between equivalent sites and
/// equivalent couplings inside the same coupled spin system. Each equivalence
/// class is represented by its smallest member index.
#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize)]
pub(crate) struct SymmetryTies {
    pub(crate) shift_rep: Vec<usize>,
    pub(crate) shift_groups: Vec<Vec<usize>>,
    pub(crate) coupling_rep: Vec<usize>,
    pub(crate) coupling_groups: Vec<Vec<usize>>,
}

impl SymmetryTies {
    pub(crate) fn trivial(n_spins: usize, n_couplings: usize) -> Self {
        Self {
            shift_rep: (0..n_spins).collect(),
            shift_groups: (0..n_spins).map(|i| vec![i]).collect(),
            coupling_rep: (0..n_couplings).collect(),
            coupling_groups: (0..n_couplings).map(|k| vec![k]).collect(),
        }
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.shift_rep.is_empty() && self.coupling_rep.is_empty()
    }

    pub(crate) fn has_ties(&self) -> bool {
        self.shift_groups.iter().any(|g| g.len() > 1)
            || self.coupling_groups.iter().any(|g| g.len() > 1)
    }

    /// Retain only those symmetry tie groups that remain compatible with both
    /// `prior` and `initial` (matching counts, copies, unpinned status, and
    /// starting values), automatically releasing any group broken by manual edits.
    pub(crate) fn compatible_with(&self, prior: &System, initial: &System) -> Self {
        let n = prior.spins.len();
        let m = prior.couplings.len();
        if self.is_empty()
            || self.shift_rep.len() != n
            || self.shift_groups.len() != n
            || self.coupling_rep.len() != m
            || self.coupling_groups.len() != m
            || initial.spins.len() != n
            || initial.couplings.len() != m
        {
            return Self::trivial(n, m);
        }
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-9;
        let mut out = Self::trivial(n, m);
        for (rep, g) in self.shift_groups.iter().enumerate() {
            if g.len() <= 1 || g.iter().any(|&s| s >= n) {
                continue;
            }
            let p0 = &prior.spins[g[0]];
            let i0 = &initial.spins[g[0]];
            let valid = g.iter().all(|&s| {
                let p = &prior.spins[s];
                let i = &initial.spins[s];
                !p.pinned
                    && !i.pinned
                    && p.sigma_ppm > 0.0
                    && (p.count, p.copies) == (p0.count, p0.copies)
                    && same(p.ppm, p0.ppm)
                    && same(p.sigma_ppm, p0.sigma_ppm)
                    && same(i.ppm, i0.ppm)
            });
            if valid {
                let r = *g.iter().min().unwrap_or(&rep);
                for &s in g {
                    out.shift_rep[s] = r;
                    out.shift_groups[s].clear();
                }
                out.shift_groups[r] = g.clone();
            }
        }
        for (rep, g) in self.coupling_groups.iter().enumerate() {
            if g.len() <= 1 || g.iter().any(|&k| k >= m) {
                continue;
            }
            let p0 = &prior.couplings[g[0]];
            let i0 = &initial.couplings[g[0]];
            let pair_of = |a: usize, b: usize| {
                let ra = out.shift_rep[a];
                let rb = out.shift_rep[b];
                (ra.min(rb), ra.max(rb))
            };
            let ep0 = pair_of(p0.a, p0.b);
            let valid = g.iter().all(|&k| {
                let p = &prior.couplings[k];
                let i = &initial.couplings[k];
                p.sigma_hz > 0.0
                    && same(p.hz, p0.hz)
                    && same(p.sigma_hz, p0.sigma_hz)
                    && same(i.hz, i0.hz)
                    && pair_of(p.a, p.b) == ep0
            });
            if valid {
                let r = *g.iter().min().unwrap_or(&rep);
                for &k in g {
                    out.coupling_rep[k] = r;
                    out.coupling_groups[k].clear();
                }
                out.coupling_groups[r] = g.clone();
            }
        }
        out
    }
}

/// Heavy-atom drawing graph with Kekulé- and haptic-normalized bond orders.
pub(super) struct Skeleton {
    adj: Vec<Vec<(usize, u8)>>,
    /// Bonds plus one labelled link from each haptic member to its endpoint.
    links: Vec<Vec<(usize, u8)>>,
    /// Refined 1-WL class, or 0 for terminal ¹H and atoms outside the request.
    pub(super) colors: Vec<usize>,
    haptic: Vec<bool>,
}

impl Molecule {
    /// Refine classes over the connected component of `only`, or over every atom.
    pub(super) fn skeleton(&self, only: Option<usize>) -> Skeleton {
        let n = self.atoms.len();
        let mut degree = vec![0usize; n];
        for b in &self.bonds {
            degree[b.a] += 1;
            degree[b.b] += 1;
        }
        let is_terminal_h = |i: usize| {
            let a = &self.atoms[i];
            a.element == "H" && a.isotope <= 1 && a.charge == 0 && degree[i] == 1
        };
        let mut haptic = vec![false; n];
        for att in &self.attachments {
            for &m in &att.members {
                if m < n {
                    haptic[m] = true;
                }
            }
        }
        let same_attachment = |a: usize, b: usize| {
            self.attachments
                .iter()
                .any(|att| att.members.contains(&a) && att.members.contains(&b))
        };
        let mut adj: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n];
        for b in &self.bonds {
            if is_terminal_h(b.a) || is_terminal_h(b.b) {
                continue;
            }
            let order = if same_attachment(b.a, b.b)
                || (self.atoms[b.a].aromatic
                    && self.atoms[b.b].aromatic
                    && matches!(b.order, 1 | 2 | 4))
            {
                4
            } else {
                b.order
            };
            adj[b.a].push((b.b, order));
            adj[b.b].push((b.a, order));
        }
        // Include haptic attachment membership as synthetic neighbor edges
        // linking each member to the attachment endpoint (if any) and peer count.
        let mut att_links: Vec<Vec<(Option<usize>, usize)>> = vec![Vec::new(); n];
        let mut links = adj.clone();
        for att in &self.attachments {
            let count = att.members.len();
            for &m in &att.members {
                att_links[m].push((att.endpoint, count));
            }
            if let Some(ep) = att.endpoint {
                for &m in &att.members {
                    att_links[ep].push((Some(m), count));
                    links[m].push((ep, 0x80 | att.order));
                    links[ep].push((m, 0x80 | att.order));
                }
            }
        }
        // Restrict a single request to its connected component (including haptic
        // links) so co-drawn fragments like cyclohexane and cyclopentane never merge.
        let mut wanted = vec![only.is_none(); n];
        if let Some(target) = only {
            let mut stack = vec![target];
            wanted[target] = true;
            while let Some(u) = stack.pop() {
                for &(v, _) in &adj[u] {
                    if !wanted[v] {
                        wanted[v] = true;
                        stack.push(v);
                    }
                }
                for att in &self.attachments {
                    if att.endpoint == Some(u) || att.members.contains(&u) {
                        for v in att.endpoint.into_iter().chain(att.members.iter().copied()) {
                            if !wanted[v] {
                                wanted[v] = true;
                                stack.push(v);
                            }
                        }
                    }
                }
            }
        }
        let active: Vec<_> = (0..n).map(|i| wanted[i] && !is_terminal_h(i)).collect();
        let mut initial_map: BTreeMap<(&str, i8, u32, bool, usize), usize> = BTreeMap::new();
        let mut colors = vec![0usize; n];
        for (i, a) in self.atoms.iter().enumerate() {
            if !active[i] {
                continue;
            }
            // Multi-center haptic rings (e.g. Cp/Cp*) carry localized Kekule charges
            // on one ring carbon; ignore formal charge and aromaticity on members.
            let (charge, aromatic) = if haptic[i] {
                (0, true)
            } else {
                (a.charge, a.aromatic)
            };
            let key = (
                a.element.as_str(),
                charge,
                a.isotope,
                aromatic,
                self.total_hydrogens(a.id),
            );
            let next_id = initial_map.len() + 1;
            colors[i] = *initial_map.entry(key).or_insert(next_id);
        }
        type Signature = (usize, Vec<(u8, usize)>, Vec<(usize, usize)>);
        let mut prev_classes = 0usize;
        for _ in 0..n {
            let mut sig_map: BTreeMap<Signature, usize> = BTreeMap::new();
            let mut next_colors = vec![0usize; n];
            for i in (0..n).filter(|&i| active[i]) {
                let mut nbrs: Vec<(u8, usize)> =
                    adj[i].iter().map(|&(j, o)| (o, colors[j])).collect();
                nbrs.sort_unstable();
                let mut haptics: Vec<(usize, usize)> = att_links[i]
                    .iter()
                    .map(|&(ep, cnt)| (ep.map_or(0, |e| colors[e]), cnt))
                    .collect();
                haptics.sort_unstable();
                let next_id = sig_map.len() + 1;
                next_colors[i] = *sig_map.entry((colors[i], nbrs, haptics)).or_insert(next_id);
            }
            let classes = sig_map.len();
            colors = next_colors;
            if classes == prev_classes {
                break;
            }
            prev_classes = classes;
        }
        Skeleton {
            adj,
            links,
            colors,
            haptic,
        }
    }

    // Count terminal ¹H atoms attached to `atom` that are excluded from `sk.adj`.
    fn terminal_h_count(&self, sk: &Skeleton, atom: usize) -> usize {
        let explicit = self
            .bonds
            .iter()
            .filter(|b| {
                let other = if b.a == atom {
                    b.b
                } else if b.b == atom {
                    b.a
                } else {
                    return false;
                };
                let h = &self.atoms[other];
                h.element == "H"
                    && h.isotope <= 1
                    && h.charge == 0
                    && !sk.adj[atom].iter().any(|&(w, _)| w == other)
            })
            .count();
        self.atoms[atom].hydrogens + explicit
    }

    // Order the members of a haptic ring (simple cycle) or open haptic chain
    // (length >= 3) along `sk.adj`. Returns `(ordered, is_cycle)`.
    fn ordered_haptic_path(&self, sk: &Skeleton, members: &[usize]) -> Option<(Vec<usize>, bool)> {
        if members.len() < 3 {
            return None;
        }
        let nbrs = |u: usize| -> Vec<usize> {
            sk.adj[u]
                .iter()
                .map(|&(v, _)| v)
                .filter(|v| members.contains(v))
                .collect()
        };
        let degrees: Vec<usize> = members.iter().map(|&u| nbrs(u).len()).collect();
        let (start, is_cycle) = if degrees.iter().all(|&d| d == 2) {
            (members[0], true)
        } else if degrees.iter().filter(|&&d| d == 1).count() == 2
            && degrees.iter().all(|&d| d == 1 || d == 2)
        {
            let pos = degrees.iter().position(|&d| d == 1)?;
            (members[pos], false)
        } else {
            return None;
        };
        let mut path = Vec::with_capacity(members.len());
        path.push(start);
        let mut prev = usize::MAX;
        let mut cur = start;
        while path.len() < members.len() {
            let next = nbrs(cur).into_iter().find(|&v| v != prev)?;
            if path.contains(&next) {
                return None;
            }
            path.push(next);
            prev = cur;
            cur = next;
        }
        if is_cycle && !nbrs(cur).contains(&start) {
            return None;
        }
        Some((path, is_cycle))
    }

    // True when `x` is a non-metal tetrahedral or pyramidal stereocenter
    // (<= 1 H and pairwise distinct topological classes across all heavy
    // neighbors, e.g. -CH(OH)Me, -CH(NMe2)Me, -P(Ph)Me, -S(=O)Me).
    fn is_stereocenter(&self, sk: &Skeleton, x: usize) -> bool {
        if sk.haptic[x] || sk.colors[x] == 0 || is_metal(&self.atoms[x].element) {
            return false;
        }
        let heavy = &sk.adj[x];
        let h = self.total_hydrogens(self.atoms[x].id);
        let lone = matches!(self.atoms[x].element.as_str(), "P" | "As" | "S" | "Se")
            && heavy.len() + h == 3;
        if heavy.len() + h + usize::from(lone) < 4 || h >= 2 {
            return false;
        }
        let mut cols: Vec<usize> = heavy.iter().map(|&(w, _)| sk.colors[w]).collect();
        cols.sort_unstable();
        cols.windows(2).all(|w| w[0] != w[1])
    }

    // True when `m2` is a stereogenic metal center with >= 4 pairwise distinct
    // coordination sites (excluding 4-coordinate planar d⁸ metals with no
    // polyhaptic ring, e.g. square-planar Pt(Cl)(Br)(I)(L)).
    fn metal_is_chiral_center(&self, sk: &Skeleton, m2: usize) -> bool {
        if !is_metal(&self.atoms[m2].element) {
            return false;
        }
        let terminal_h = self.terminal_h_count(sk, m2);
        if terminal_h >= 2 {
            return false;
        }
        let mut metal_atts = Vec::new();
        for (idx, att) in self.attachments.iter().enumerate() {
            if att.endpoint == Some(m2) {
                metal_atts.push(idx);
            }
        }
        let mut sigs: Vec<(u8, Vec<usize>)> = Vec::new();
        let mut has_polyhaptic = false;
        for &o_idx in &metal_atts {
            if self.attachments[o_idx].members.len() >= 3 {
                has_polyhaptic = true;
            }
            let mut cols: Vec<usize> = self.attachments[o_idx]
                .members
                .iter()
                .map(|&w| sk.colors[w])
                .collect();
            cols.sort_unstable();
            sigs.push((1, cols));
        }
        for &(w, order) in &sk.adj[m2] {
            if metal_atts
                .iter()
                .any(|&idx| self.attachments[idx].members.contains(&w))
            {
                continue;
            }
            sigs.push((2, vec![order as usize, sk.colors[w]]));
        }
        if terminal_h == 1 {
            sigs.push((3, vec![1]));
        }
        if sigs.len() < 4 {
            return false;
        }
        if !has_polyhaptic
            && sigs.len() == 4
            && matches!(
                self.atoms[m2].element.as_str(),
                "Pt" | "Pd" | "Ni" | "Au" | "Rh" | "Ir"
            )
        {
            return false;
        }
        sigs.sort_unstable();
        sigs.windows(2).all(|w| w[0] != w[1])
    }

    // Split a haptic attachment's members into connected components within
    // `sk.adj` (e.g. an η⁴-COD anchor `[1, 2, 5, 6]` yields two η² alkene
    // units `[1, 2]` and `[5, 6]`, whereas η⁵-Cp or η⁴-butadiene yields one).
    fn haptic_units(&self, sk: &Skeleton, members: &[usize]) -> Vec<Vec<usize>> {
        let mut units = Vec::new();
        let mut seen = vec![false; members.len()];
        for start in 0..members.len() {
            if seen[start] {
                continue;
            }
            seen[start] = true;
            let mut stack = vec![members[start]];
            let mut unit = vec![members[start]];
            while let Some(u) = stack.pop() {
                for &(v, _) in &sk.adj[u] {
                    if let Some(pos) = members.iter().position(|&m| m == v)
                        && !seen[pos]
                    {
                        seen[pos] = true;
                        stack.push(v);
                        unit.push(v);
                    }
                }
            }
            unit.sort_unstable();
            units.push(unit);
        }
        units
    }

    // True only when positive structural or coordinate evidence shows an
    // equal-class disubstituted/tetrasubstituted alkene `a=b` is *cis* (Z),
    // giving it an internal mirror plane bisecting `a–b`. Returns false for
    // *trans* (E) alkenes (which are chiral upon η²-coordination) and whenever
    // the geometry is unknown.
    fn alkene_is_known_cis(&self, sk: &Skeleton, a: usize, b: usize) -> bool {
        // Explicit "either"/"crossed" stereo marks the geometry as unknown.
        if self.bonds.iter().any(|e| {
            ((e.a == a && e.b == b) || (e.a == b && e.b == a))
                && matches!(
                    e.stereo.to_ascii_lowercase().as_str(),
                    "either" | "crossed" | "3"
                )
        }) {
            return false;
        }
        let ext = |u: usize, other: usize| -> Vec<usize> {
            sk.adj[u]
                .iter()
                .filter(|&&(w, _)| w != other && !is_metal(&self.atoms[w].element))
                .map(|&(w, _)| w)
                .collect()
        };
        let ext_a = ext(a, b);
        let ext_b = ext(b, a);
        let (ra, rb) = if ext_a.len() == 1 && ext_b.len() == 1 {
            (ext_a[0], ext_b[0])
        } else if ext_a.len() == 2 && ext_b.len() == 2 {
            // Match a substituent on `a` to the equal-class substituent on `b`.
            let Some(&rb) = ext_b.iter().find(|&&w| sk.colors[w] == sk.colors[ext_a[0]]) else {
                return false;
            };
            (ext_a[0], rb)
        } else {
            return false;
        };
        // A small ring (<= 7 atoms, i.e. <= 4 non-metal bonds between `ra` and
        // `rb` avoiding `a` and `b`) forces a cis double bond. Larger rings
        // (such as 8-membered cyclooctene) can be trans, so rely on coordinates.
        if ext_a.len() == 1 && ext_b.len() == 1 {
            let mut dist = vec![usize::MAX; sk.adj.len()];
            let mut queue = std::collections::VecDeque::new();
            dist[ra] = 0;
            queue.push_back(ra);
            while let Some(cur) = queue.pop_front() {
                if dist[cur] >= 4 {
                    continue;
                }
                for &(nxt, _) in &sk.adj[cur] {
                    if nxt == a || nxt == b || is_metal(&self.atoms[nxt].element) {
                        continue;
                    }
                    if nxt == rb {
                        return true;
                    }
                    if dist[nxt] == usize::MAX {
                        dist[nxt] = dist[cur] + 1;
                        queue.push_back(nxt);
                    }
                }
            }
        }
        // Check 3D conformer dihedral if supplied.
        let id_a = self.atoms[a].id;
        let id_b = self.atoms[b].id;
        let id_ra = self.atoms[ra].id;
        let id_rb = self.atoms[rb].id;
        for conf in &self.conformers {
            if let (Some(&pa), Some(&pb), Some(&pra), Some(&prb)) = (
                conf.xyz.get(&id_a),
                conf.xyz.get(&id_b),
                conf.xyz.get(&id_ra),
                conf.xyz.get(&id_rb),
            ) {
                let sub = |p: Point3, q: Point3| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
                let dot = |p: Point3, q: Point3| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
                let axis = sub(pb, pa);
                let aa = dot(axis, axis);
                if aa > 1e-12 {
                    let proj = |v: Point3| sub(v, axis.map(|x| x * dot(v, axis) / aa));
                    let x = proj(sub(pra, pa));
                    let y = proj(sub(prb, pb));
                    let denom = (dot(x, x) * dot(y, y)).sqrt();
                    if denom > 1e-12 {
                        let cos = dot(x, y) / denom;
                        if cos > 0.3 {
                            return true;
                        }
                        if cos < -0.3 {
                            return false;
                        }
                    }
                }
            }
        }
        // Check supplied 2D drawing coordinates (same side of line a->b = cis).
        if !self.auto_layout {
            let pa = self.atoms[a].xy;
            let pb = self.atoms[b].xy;
            let pra = self.atoms[ra].xy;
            let prb = self.atoms[rb].xy;
            let dx = pb[0] - pa[0];
            let dy = pb[1] - pa[1];
            let len2 = dx * dx + dy * dy;
            if len2 > 1e-8 {
                let ca = dx * (pra[1] - pa[1]) - dy * (pra[0] - pa[0]);
                let cb = dx * (prb[1] - pb[1]) - dy * (prb[0] - pb[0]);
                if ca.abs() > 1e-4 * len2 && cb.abs() > 1e-4 * len2 {
                    return ca * cb > 0.0;
                }
            }
        }
        // Check SMILES `/` and `\` directional single bonds if present on both ends.
        let bond_dir = |c: usize, r: usize| -> Option<i8> {
            self.bonds.iter().find_map(|e| {
                if e.a == c && e.b == r {
                    match e.stereo.as_str() {
                        "/" => Some(1),
                        "\\" => Some(-1),
                        _ => None,
                    }
                } else if e.a == r && e.b == c {
                    match e.stereo.as_str() {
                        "/" => Some(-1),
                        "\\" => Some(1),
                        _ => None,
                    }
                } else {
                    None
                }
            })
        };
        if let (Some(sa), Some(sb)) = (bond_dir(a, ra), bond_dir(b, rb)) {
            return sa == sb;
        }
        false
    }

    // True when a connected haptic unit (`len >= 2`) has no internal mirror plane:
    // - `len >= 3`: planar-chiral ring or open chain with no reversing symmetry
    //   (e.g. 1-Me-2-Et-Cp, 1-Me-allyl).
    // - `len == 2`: prochiral η²-alkene whose two faces differ (e.g. η²-propene,
    //   η²-2,3-dihydrofuran), or an equal-class η²-alkene that is *trans* or has
    //   unknown cis/trans geometry (e.g. η²-trans-2-butene, stilbene, fumarate).
    fn haptic_unit_is_chiral(&self, sk: &Skeleton, members: &[usize]) -> bool {
        if members.len() == 2 {
            let (a, b) = (members[0], members[1]);
            // Linear η²-alkynes lie in a mirror plane with their substituents.
            let is_triple = self
                .bonds
                .iter()
                .any(|e| ((e.a == a && e.b == b) || (e.a == b && e.b == a)) && e.order == 3);
            if is_triple {
                return false;
            }
            let sym_in_plane = |u: usize, other: usize| -> bool {
                let h = self.total_hydrogens(self.atoms[u].id);
                let ext: Vec<usize> = sk.adj[u]
                    .iter()
                    .filter(|&&(w, _)| w != other && !is_metal(&self.atoms[w].element))
                    .map(|&(w, _)| sk.colors[w])
                    .collect();
                (h + ext.len() <= 1)
                    || (h == 2 && ext.is_empty())
                    || (h == 0 && ext.len() == 2 && ext[0] == ext[1])
            };
            // Plane containing M, a, b (e.g. ethylene, isobutylene, Me2C=CMe2).
            if sym_in_plane(a, b) && sym_in_plane(b, a) {
                return false;
            }
            // Plane bisecting a–b exists only for equal-class *cis* alkenes.
            if sk.colors[a] == sk.colors[b] && self.alkene_is_known_cis(sk, a, b) {
                return false;
            }
            return true;
        }
        if members.len() >= 3 {
            let Some((path, is_cycle)) = self.ordered_haptic_path(sk, members) else {
                return false;
            };
            let len = path.len();
            return if is_cycle {
                !(0..len).any(|s| {
                    (0..len).all(|i| sk.colors[path[i]] == sk.colors[path[(s + len - i) % len]])
                })
            } else {
                !(0..len).all(|i| sk.colors[path[i]] == sk.colors[path[len - 1 - i]])
            };
        }
        false
    }

    // True when `u` and `v` are connected by a non-metal path of length <= `max_len`
    // that does not use the direct edge `(u, v)`.
    pub(super) fn has_other_ring_path(
        &self,
        graph: &Neighbors,
        u: usize,
        v: usize,
        skip: usize,
        aromatic_only: bool,
        max_len: usize,
    ) -> bool {
        let mut dist = vec![usize::MAX; graph.len()];
        let mut queue = std::collections::VecDeque::new();
        dist[u] = 0;
        queue.push_back(u);
        while let Some(cur) = queue.pop_front() {
            if dist[cur] >= max_len {
                continue;
            }
            for &(nxt, _) in &graph[cur] {
                if (cur == u && nxt == v)
                    || (cur == v && nxt == u)
                    || nxt == skip
                    || is_metal(&self.atoms[nxt].element)
                {
                    continue;
                }
                if aromatic_only && !self.atoms[nxt].aromatic {
                    continue;
                }
                if nxt == v {
                    return true;
                }
                if dist[nxt] == usize::MAX {
                    dist[nxt] = dist[cur] + 1;
                    queue.push_back(nxt);
                }
            }
        }
        false
    }

    // True when the component contains an inter-ring aromatic–aromatic bond
    // whose rings are both ortho-substituted (non-metal degree >= 3 on an ortho
    // ring atom, excluding flat 2,2'-bipyridine metal chelates and flat fused
    // biaryls like fluorene/carbazole whose carbons share a <= 6-membered ring)
    // and unsymmetrical across the bond axis (e.g. BINAP, BIPHEP, 2,2'-biaryls).
    fn has_axially_chiral_biaryl(&self, sk: &Skeleton, in_comp: &[bool]) -> bool {
        let n = self.atoms.len();
        let ortho_unsym_and_sub = |root: usize, other: usize| -> bool {
            let ortho: Vec<usize> = sk.adj[root]
                .iter()
                .filter(|&&(w, _)| {
                    w != other
                        && self.atoms[w].aromatic
                        && self.has_other_ring_path(&sk.adj, root, w, other, true, 6)
                })
                .map(|&(w, _)| w)
                .collect();
            if ortho.len() != 2 || sk.colors[ortho[0]] == sk.colors[ortho[1]] {
                return false;
            }
            ortho.iter().any(|&w| {
                sk.adj[w]
                    .iter()
                    .filter(|&&(z, _)| !is_metal(&self.atoms[z].element))
                    .count()
                    >= 3
            })
        };
        for u in 0..n {
            if !in_comp[u] || !self.atoms[u].aromatic {
                continue;
            }
            for &(v, _) in &sk.adj[u] {
                if v <= u || !in_comp[v] || !self.atoms[v].aromatic {
                    continue;
                }
                // Exclude intra-ring aromatic bonds and flat fused biaryls
                // (e.g. fluorene, carbazole, phenanthrene) sharing a <= 6-membered
                // non-metal ring (path length <= 5 around edge `(u, v)`).
                if self.has_other_ring_path(&sk.adj, u, v, usize::MAX, false, 5) {
                    continue;
                }
                if ortho_unsym_and_sub(u, v) && ortho_unsym_and_sub(v, u) {
                    return true;
                }
            }
        }
        false
    }

    // True when the connected component of `m` in `sk.links` contains any
    // stereogenic element that blocks a mirror reflection of the complex:
    // a tetrahedral/pyramidal stereocenter, another chiral metal center, any
    // other planar-chiral haptic ring/chain or prochiral/trans η²-alkene on any
    // metal, or an axially chiral biaryl bond. When `only_fixed` is `Some(map)`,
    // elements exchanged with a partner by `map` (`map[u] != u` or a unit mapped
    // onto a different unit) are skipped because a mirror plane can relate two
    // enantiomorphic halves (e.g. a C_s-symmetric complex with two identical
    // μ-η¹:η² bridging ligands).
    fn component_has_chiral_element(
        &self,
        sk: &Skeleton,
        m: usize,
        skip_unit: &[usize],
        only_fixed: Option<&[usize]>,
    ) -> bool {
        let mut in_comp = vec![false; sk.links.len()];
        let mut stack = vec![m];
        in_comp[m] = true;
        while let Some(u) = stack.pop() {
            let fixed = only_fixed.is_none_or(|map| map[u] == u);
            if fixed
                && (self.is_stereocenter(sk, u) || (u != m && self.metal_is_chiral_center(sk, u)))
            {
                return true;
            }
            for &(v, _) in &sk.links[u] {
                if !in_comp[v] {
                    in_comp[v] = true;
                    stack.push(v);
                }
            }
        }
        for att in &self.attachments {
            if !att.members.iter().any(|&v| v < in_comp.len() && in_comp[v]) {
                continue;
            }
            for unit in self.haptic_units(sk, &att.members) {
                if !skip_unit.is_empty() && unit == skip_unit {
                    continue;
                }
                if let Some(map) = only_fixed
                    && !unit.iter().all(|&v| unit.contains(&map[v]))
                {
                    continue;
                }
                if self.haptic_unit_is_chiral(sk, &unit) {
                    return true;
                }
            }
        }
        self.has_axially_chiral_biaryl(sk, &in_comp)
    }

    // A haptic ring, chain, or η²-alkene sits on one face of its metal `m`.
    // - Reversing a haptic ring/chain (`len >= 3`) or swapping the two ends of
    //   an η²-alkene (`len == 2`) while keeping `m` fixed is a mirror reflection
    //   of the complex. Reject it when the unit itself is chiral (e.g. trans or
    //   unknown-stereo η²-alkene), when any stereogenic element exists in the
    //   connected component, or when `m` has >= 3 other fixed coordination sites
    //   without exchangeable hydrides (preserving the 4-coordinate planar d⁸
    //   mirror-plane exception for η²-alkenes without a polyhaptic ring).
    // - Exchanging the two η² units of a chelating diene can be a reflection
    //   or a half-turn. Test the orientation before combining shift ties.
    fn haptic_reflection_ok(&self, sk: &Skeleton, map: &[usize], m: usize) -> Option<bool> {
        const UNSET: usize = usize::MAX;
        if map[m] != m || !is_metal(&self.atoms[m].element) {
            return Some(true);
        }
        let mut metal_atts = Vec::new();
        for (idx, att) in self.attachments.iter().enumerate() {
            if att.endpoint == Some(m) {
                metal_atts.push(idx);
            }
        }
        if metal_atts.is_empty() {
            return Some(true);
        }
        let mut units: Vec<Vec<usize>> = Vec::new();
        for &att_idx in &metal_atts {
            for unit in self.haptic_units(sk, &self.attachments[att_idx].members) {
                if unit.len() >= 2 {
                    units.push(unit);
                }
            }
        }
        let has_polyhaptic = units.iter().any(|u| u.len() >= 3);
        let planar_d8 = !has_polyhaptic
            && matches!(
                self.atoms[m].element.as_str(),
                "Pt" | "Pd" | "Ni" | "Au" | "Rh" | "Ir"
            );
        let terminal_h = self.terminal_h_count(sk, m);

        for (u_idx, unit) in units.iter().enumerate() {
            if unit.iter().any(|&v| map[v] == UNSET) {
                return None;
            }
            let maps_to_self = unit.iter().all(|&v| unit.contains(&map[v]));
            if !maps_to_self {
                // Whole-alkene swap on fixed metal `m` (e.g. swapping the two
                // C=C units of COD in Rh(cod)Cl(PMe3) or Rh(cod)Cl(sBuNH2)).
                if unit.len() == 2 {
                    let mut fixed_sigs: Vec<(u8, Vec<usize>)> = Vec::new();
                    for (o_idx, other) in units.iter().enumerate() {
                        if o_idx == u_idx {
                            continue;
                        }
                        if other.iter().any(|&w| map[w] == UNSET) {
                            return None;
                        }
                        if other.iter().all(|&w| other.contains(&map[w])) {
                            let mut cols: Vec<usize> =
                                other.iter().map(|&w| sk.colors[w]).collect();
                            cols.sort_unstable();
                            fixed_sigs.push((1, cols));
                        }
                    }
                    for &(w, order) in &sk.adj[m] {
                        if metal_atts
                            .iter()
                            .any(|&idx| self.attachments[idx].members.contains(&w))
                        {
                            continue;
                        }
                        if map[w] == UNSET {
                            return None;
                        }
                        if map[w] == w {
                            fixed_sigs.push((2, vec![order as usize, sk.colors[w]]));
                        }
                    }
                    if terminal_h == 1 {
                        fixed_sigs.push((3, vec![1]));
                    }
                    fixed_sigs.sort_unstable();
                    fixed_sigs.dedup();
                    // A square-planar swap exchanges the two trans ligands.
                    // On a piano stool, two other fixed sites (e.g. Cp and Cl)
                    // define a mirror plane but cannot both lie on a C₂ axis.
                    let max_fixed = if has_polyhaptic { 2 } else { 1 };
                    if fixed_sigs.len() > max_fixed {
                        return Some(false);
                    }
                    // Only equivalent ends admit both orientations. For unlike
                    // ends (e.g. two linked C=N groups), the graph already
                    // dictates the exchange of the enantiomorphic halves.
                    let mut only_fixed = Some(map);
                    if sk.colors[unit[0]] == sk.colors[unit[1]] {
                        // Follow the diene backbone, ignoring paths through metals.
                        // A mirror preserves each side of the ring (near end maps
                        // to near end), whereas a half-turn exchanges the sides.
                        // Separate ligands have no such orientation constraint.
                        let mut dist = vec![usize::MAX; sk.adj.len()];
                        let mut queue = std::collections::VecDeque::from([unit[0]]);
                        dist[unit[0]] = 0;
                        while let Some(u) = queue.pop_front() {
                            for &(v, _) in &sk.adj[u] {
                                if dist[v] == usize::MAX && !is_metal(&self.atoms[v].element) {
                                    dist[v] = dist[u] + 1;
                                    queue.push_back(v);
                                }
                            }
                        }
                        let mapped_end = dist[map[unit[0]]];
                        let other_end = dist[map[unit[1]]];
                        if mapped_end > other_end && fixed_sigs.len() > 1 {
                            return Some(false);
                        }
                        // A mirror also has to preserve any remote stereochemistry,
                        // even when the map exchanges the stereocenters themselves.
                        if mapped_end < other_end {
                            only_fixed = None;
                        }
                    }
                    if self.component_has_chiral_element(sk, m, &[], only_fixed) {
                        return Some(false);
                    }
                }
                continue;
            }

            let reversed = if unit.len() == 2 {
                map[unit[0]] == unit[1] && map[unit[1]] == unit[0]
            } else {
                let Some((path, is_cycle)) = self.ordered_haptic_path(sk, unit) else {
                    continue;
                };
                if is_cycle {
                    let p = path.iter().position(|&x| x == map[path[0]])?;
                    map[path[1]] == path[(p + path.len() - 1) % path.len()]
                } else {
                    map[path[0]] == *path.last().unwrap()
                }
            };
            if !reversed {
                continue;
            }
            if unit.len() == 2 && self.haptic_unit_is_chiral(sk, unit) {
                return Some(false);
            }
            if self.component_has_chiral_element(sk, m, unit, None) {
                return Some(false);
            }
            // Check every other coordination site attached to `m`.
            let mut other_count = 0usize;
            let mut all_other_fixed = true;
            for (o_idx, other) in units.iter().enumerate() {
                if o_idx == u_idx {
                    continue;
                }
                if other.iter().any(|&w| map[w] == UNSET) {
                    return None;
                }
                other_count += 1;
                if !other.iter().all(|&w| other.contains(&map[w])) {
                    all_other_fixed = false;
                }
            }
            for &(w, _) in &sk.adj[m] {
                if metal_atts
                    .iter()
                    .any(|&idx| self.attachments[idx].members.contains(&w))
                {
                    continue;
                }
                if map[w] == UNSET {
                    return None;
                }
                other_count += 1;
                if map[w] != w {
                    all_other_fixed = false;
                }
            }
            // A 4-coordinate square-planar d⁸ metal with no polyhaptic ring
            // keeps a mirror plane bisecting a cis η²-alkene (e.g. Rh(cod)Cl(PMe3)
            // within each C=C, or Zeise-type Pt complexes without a stereocenter).
            if unit.len() == 2 && planar_d8 && other_count == 3 && terminal_h == 0 {
                continue;
            }
            if other_count + terminal_h >= 3 && terminal_h < 2 && all_other_fixed {
                return Some(false);
            }
        }
        Some(true)
    }

    /// True when `metal` carries at least three distinct other coordination
    /// sites (excluding `exclude_att`) with no pair sharing topological class,
    /// making the metal center chiral / asymmetric for a coordinated alkene.
    /// Excludes 4-coordinate planar d⁸ metals (Pt, Pd, Ni, Au, Rh, Ir) with no
    /// polyhaptic ring, where three monodentate ligands plus ethylene lie in a
    /// mirror plane.
    pub(super) fn metal_is_asymmetric(
        &self,
        sk: &Skeleton,
        metal: usize,
        exclude_att: usize,
    ) -> bool {
        if !is_metal(&self.atoms[metal].element) {
            return false;
        }
        let terminal_h = self.terminal_h_count(sk, metal);
        if terminal_h >= 2 {
            return false;
        }
        let mut metal_atts = Vec::new();
        for (idx, att) in self.attachments.iter().enumerate() {
            if att.endpoint == Some(metal) {
                metal_atts.push(idx);
            }
        }
        let mut sigs: Vec<(u8, Vec<usize>)> = Vec::new();
        let mut has_polyhaptic = false;
        for &o_idx in &metal_atts {
            if o_idx == exclude_att {
                continue;
            }
            if self.attachments[o_idx].members.len() >= 3 {
                has_polyhaptic = true;
            }
            let mut cols: Vec<usize> = self.attachments[o_idx]
                .members
                .iter()
                .map(|&w| sk.colors[w])
                .collect();
            cols.sort_unstable();
            sigs.push((1, cols));
        }
        for &(w, order) in &sk.adj[metal] {
            if metal_atts
                .iter()
                .any(|&idx| self.attachments[idx].members.contains(&w))
            {
                continue;
            }
            sigs.push((2, vec![order as usize, sk.colors[w]]));
        }
        if terminal_h == 1 {
            sigs.push((3, vec![1]));
        }
        if sigs.len() < 3 {
            return false;
        }
        if !has_polyhaptic
            && sigs.len() == 3
            && matches!(
                self.atoms[metal].element.as_str(),
                "Pt" | "Pd" | "Ni" | "Au" | "Rh" | "Ir"
            )
        {
            return false;
        }
        sigs.sort_unstable();
        sigs.windows(2).all(|w| w[0] != w[1])
    }

    // True when removing edge (u, v) disconnects u from v in `sk.adj`, i.e.
    // the bond is acyclic (not part of any ring) and therefore free to rotate.
    fn is_acyclic_bond(sk: &Skeleton, u: usize, v: usize) -> bool {
        let mut seen = vec![false; sk.adj.len()];
        let mut stack = vec![u];
        seen[u] = true;
        while let Some(cur) = stack.pop() {
            for &(nxt, _) in &sk.adj[cur] {
                if (cur == u && nxt == v) || (cur == v && nxt == u) {
                    continue;
                }
                if nxt == v {
                    return false;
                }
                if !seen[nxt] {
                    seen[nxt] = true;
                    stack.push(nxt);
                }
            }
        }
        true
    }

    // Can this atom stay in place while the mapping permutes its neighbors?
    // None while a neighbor needed for the decision is still unmapped.
    fn pivot(&self, sk: &Skeleton, map: &[usize], c: usize) -> Option<bool> {
        const UNSET: usize = usize::MAX;
        if map[c] != c {
            return Some(true);
        }
        if is_metal(&self.atoms[c].element) {
            return self.haptic_reflection_ok(sk, map, c);
        }
        let heavy = &sk.adj[c];
        if heavy.iter().any(|&(w, _)| map[w] == UNSET) {
            return None;
        }
        if heavy.iter().all(|&(w, _)| map[w] == w) {
            return Some(true);
        }
        let h = self.total_hydrogens(self.atoms[c].id);
        // Phosphines, sulfonium and their congeners keep a pyramid with a lone pair.
        let lone = matches!(self.atoms[c].element.as_str(), "P" | "As" | "S" | "Se")
            && heavy.len() + h == 3;
        if !sk.haptic[c] && heavy.len() + h + usize::from(lone) >= 4 {
            // A tetrahedral center needs a proper rotation. An odd exchange
            // is a local reflection and leaves the groups diastereotopic
            // whenever anything else in the molecule is chiral. Two
            // hydrogens can always complete the rotation.
            let mut seen = vec![false; heavy.len()];
            let mut cycles = 0;
            for start in 0..heavy.len() {
                let mut k = start;
                if !seen[k] {
                    cycles += 1;
                }
                while !seen[k] {
                    seen[k] = true;
                    k = heavy.iter().position(|&(w, _)| w == map[heavy[k].0])?;
                }
            }
            if h >= 2 || (heavy.len() - cycles).is_multiple_of(2) {
                return Some(true);
            }
            // A diene bridgehead (e.g. norbornadiene) can sit in the
            // mirror plane exchanging the two coordinated alkene arms.
            // The common metal checks that reflection, including chirality.
            if let Some(&(a, _)) = heavy.iter().find(|&&(w, _)| map[w] != w) {
                let b = map[a];
                if map[b] == a && sk.haptic[a] && sk.haptic[b] {
                    return Some(self.attachments.iter().any(|att| {
                        att.endpoint
                            .is_some_and(|m| is_metal(&self.atoms[m].element))
                            && att.members.contains(&a)
                            && self.haptic_units(sk, &att.members).iter().any(|unit| {
                                unit.len() == 2 && unit.contains(&a) && !unit.contains(&b)
                            })
                            && self.attachments.iter().any(|other| {
                                other.endpoint == att.endpoint && other.members.contains(&b)
                            })
                    }));
                }
            }
            return Some(false);
        }
        // A planar, bent or inverting center exchanges two neighbors by turning
        // about the bond to the fixed one. That needs a freely rotating single
        // bond to a saturated atom, a terminal atom, an acyclic single/biaryl
        // bond from an aromatic ring (e.g. biaryl, aryl-carbonyl, nitroaryl,
        // tosylate, azo-arene), or a far end turning too.
        for &(x, order) in heavy.iter().filter(|&&(x, _)| map[x] == x) {
            let far = &sk.adj[x];
            if is_metal(&self.atoms[x].element)
                || far.len() == 1
                || (!sk.haptic[x]
                    && ((order == 1 && far.iter().all(|&(_, o)| matches!(o, 1 | 5)))
                        || (matches!(order, 1 | 4)
                            && self.atoms[c].aromatic
                            && Self::is_acyclic_bond(sk, c, x))))
            {
                continue;
            }
            if far.iter().any(|&(y, _)| map[y] == UNSET) {
                return None;
            }
            if far.iter().any(|&(y, _)| y != c && map[y] == y) {
                return Some(false);
            }
        }
        Some(true)
    }

    /// A graph automorphism sending atom `from` to `to`, by atom index, that
    /// every fixed atom can accommodate. Bounded search. None if not found.
    fn symmetry_map(&self, sk: &Skeleton, from: usize, to: usize) -> Option<Vec<usize>> {
        const UNSET: usize = usize::MAX;
        let n = self.atoms.len();
        if sk.colors[from] == 0 || sk.colors[from] != sk.colors[to] {
            return None;
        }
        // Breadth-first from the seed, so each atom is constrained by mapped neighbors.
        let mut order = vec![from];
        let mut queued = vec![false; n];
        queued[from] = true;
        let mut head = 0;
        loop {
            while let Some(&u) = order.get(head) {
                head += 1;
                for &(v, _) in &sk.links[u] {
                    if !queued[v] {
                        queued[v] = true;
                        order.push(v);
                    }
                }
            }
            let Some(next) = (0..n).find(|&i| !queued[i] && sk.colors[i] != 0) else {
                break;
            };
            queued[next] = true;
            order.push(next);
        }
        let mut map = vec![UNSET; n];
        let mut used = vec![false; n];
        let mut budget = 20_000usize;
        self.extend_map(sk, &order, 0, to, &mut map, &mut used, &mut budget)
            .then_some(map)
    }

    #[allow(clippy::too_many_arguments)]
    fn extend_map(
        &self,
        sk: &Skeleton,
        order: &[usize],
        k: usize,
        seed: usize,
        map: &mut [usize],
        used: &mut [bool],
        budget: &mut usize,
    ) -> bool {
        const UNSET: usize = usize::MAX;
        let Some(&u) = order.get(k) else {
            // Haptic groups must map onto haptic groups of the image endpoint,
            // and fixed metals must accommodate any reflected haptic rings.
            return self.attachments.iter().all(|att| {
                let mut image: Vec<_> = att.members.iter().map(|&m| map[m]).collect();
                image.sort_unstable();
                self.attachments.iter().any(|other| {
                    let mut members = other.members.clone();
                    members.sort_unstable();
                    members == image
                        && other.order == att.order
                        && other.endpoint == att.endpoint.map(|e| map[e])
                })
            }) && (0..self.atoms.len()).all(|c| {
                !is_metal(&self.atoms[c].element)
                    || map[c] != c
                    || self.haptic_reflection_ok(sk, map, c) != Some(false)
            });
        };
        // Prefer leaving an atom in place. The seed is forced.
        let candidates = if k == 0 { seed..seed + 1 } else { 0..map.len() };
        for v in std::iter::once(u)
            .filter(|_| k != 0)
            .chain(candidates.filter(|&v| v != u || k == 0))
        {
            if used[v]
                || sk.colors[v] != sk.colors[u]
                || sk.links[u]
                    .iter()
                    .any(|&(w, label)| map[w] != UNSET && !sk.links[v].contains(&(map[w], label)))
            {
                continue;
            }
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            map[u] = v;
            used[v] = true;
            // Reject as soon as a completed neighborhood cannot stay fixed.
            let near = std::iter::once(u)
                .chain(sk.links[u].iter().map(|&(w, _)| w))
                .chain(
                    sk.adj[u]
                        .iter()
                        .flat_map(|&(w, _)| sk.adj[w].iter().map(|&(x, _)| x)),
                );
            let mut ok = true;
            for c in near {
                ok &= self.pivot(sk, map, c) != Some(false);
            }
            if ok && self.extend_map(sk, order, k + 1, seed, map, used, budget) {
                return true;
            }
            map[u] = UNSET;
            used[v] = false;
        }
        false
    }

    /// Merge symmetry-equivalent, mutually uncoupled spin systems with
    /// identical priors into one system with a copy count. Each merged site
    /// lists the atom IDs of every copy in equal consecutive runs. Returns
    /// the number of sites removed.
    pub(super) fn pool_copies(&self, system: &mut System, atom_ids: &mut Vec<Vec<u64>>) -> usize {
        let n = system.spins.len();
        let sk = self.skeleton(None);
        // Atoms of the drawing graph represented by each site.
        let atoms: Vec<Vec<usize>> = atom_ids
            .iter()
            .map(|ids| {
                let mut v: Vec<_> = ids
                    .iter()
                    .filter_map(|id| self.atoms.iter().position(|a| a.id == *id))
                    .filter(|&i| sk.colors[i] != 0)
                    .collect();
                v.sort_unstable();
                v
            })
            .collect();
        let mut label: Vec<_> = (0..n).collect();
        for j in &system.couplings {
            let (a, b) = (label[j.a], label[j.b]);
            for l in &mut label {
                if *l == b {
                    *l = a;
                }
            }
        }
        let label = &label;
        let component = |c: usize| (0..n).filter(move |&i| label[i] == c);
        let edge = |a: usize, b: usize| {
            system
                .couplings
                .iter()
                .find(|j| (j.a, j.b) == (a.min(b), a.max(b)) || (j.a, j.b) == (a.max(b), a.min(b)))
        };
        let same = |x: f64, y: f64| (x - y).abs() <= 1e-9;
        let match_component = |src: &[usize], dst: &[usize]| -> Option<Vec<usize>> {
            dst.iter().flat_map(|&t| &atoms[t]).find_map(|&to| {
                let map = self.symmetry_map(&sk, atoms[src[0]][0], to)?;
                let mut pairs: Vec<usize> = Vec::new();
                let fits = |pairs: &[usize], t: usize| {
                    let s = src[pairs.len()];
                    let (p, q) = (&system.spins[s], &system.spins[t]);
                    let mut image: Vec<_> = atoms[s].iter().map(|&i| map[i]).collect();
                    image.sort_unstable();
                    !pairs.contains(&t)
                        && image == atoms[t]
                        && atom_ids[s].len() == atom_ids[t].len()
                        && (p.count, p.copies, p.pinned) == (q.count, q.copies, q.pinned)
                        && same(p.ppm, q.ppm)
                        && same(p.sigma_ppm, q.sigma_ppm)
                        && pairs
                            .iter()
                            .zip(src)
                            .all(|(&v, &u)| match (edge(u, s), edge(v, t)) {
                                (None, None) => true,
                                (Some(a), Some(b)) => {
                                    same(a.hz, b.hz) && same(a.sigma_hz, b.sigma_hz)
                                }
                                _ => false,
                            })
                };
                // Split a/b sites share a parent. Backtrack over their order.
                let mut choice = vec![0usize; src.len()];
                loop {
                    let depth = pairs.len();
                    if depth == src.len() {
                        return Some(pairs);
                    }
                    match (choice[depth]..dst.len()).find(|&k| fits(&pairs, dst[k])) {
                        Some(k) => {
                            choice[depth] = k + 1;
                            pairs.push(dst[k]);
                        }
                        None if depth == 0 => return None,
                        None => {
                            choice[depth] = 0;
                            pairs.pop();
                        }
                    }
                }
            })
        };
        let mut partner: Vec<Option<usize>> = vec![None; n];
        for first in 0..n {
            if label[first] != first || partner[first].is_some() || atoms[first].is_empty() {
                continue;
            }
            let ours: Vec<_> = component(first).collect();
            let mut accepted: Vec<Vec<usize>> = vec![ours.clone()];
            for other in first + 1..n {
                if accepted.len() >= 64 {
                    break;
                }
                if label[other] != other || partner[other].is_some() {
                    continue;
                }
                let theirs: Vec<_> = component(other).collect();
                if theirs.len() != ours.len() {
                    continue;
                }
                // Accept a new copy only when every already-accepted copy also
                // maps onto it, preventing non-equivalent swapped-half pairs
                // (e.g. HBpin, B2pin2, acetone azine) from merging into 3+1.
                let Some(pairs) = match_component(&ours, &theirs) else {
                    continue;
                };
                if !accepted[1..]
                    .iter()
                    .all(|prev| match_component(prev, &theirs).is_some())
                {
                    continue;
                }
                accepted.push(pairs.clone());
                for (&s, t) in ours.iter().zip(pairs) {
                    partner[t] = Some(s);
                }
            }
        }
        let removed = partner.iter().flatten().count();
        if removed == 0 {
            return 0;
        }
        for t in 0..n {
            if let Some(s) = partner[t] {
                system.spins[s].copies += 1;
                let ids = std::mem::take(&mut atom_ids[t]);
                atom_ids[s].extend(ids);
            }
        }
        let mut index = vec![0; n];
        let mut next = 0;
        for i in 0..n {
            index[i] = next;
            next += usize::from(partner[i].is_none());
        }
        let mut keep = partner.iter().map(Option::is_none);
        system.spins.retain(|_| keep.next().unwrap());
        let mut keep = partner.iter().map(Option::is_none);
        atom_ids.retain(|_| keep.next().unwrap());
        system
            .couplings
            .retain(|j| partner[j.a].is_none() && partner[j.b].is_none());
        for j in &mut system.couplings {
            j.a = index[j.a];
            j.b = index[j.b];
        }
        removed
    }

    /// Detect constitutionally symmetry-equivalent shifts and couplings *within*
    /// each coupled spin component (such as AA'BB' para-disubstituted aryl rings
    /// or achiral substituted Cp rings). Never ties split diastereotopic a/b
    /// protons sharing a parent atom.
    pub(crate) fn internal_symmetry(&self, pred: &Prediction) -> SymmetryTies {
        let system = &pred.system;
        let n = system.spins.len();
        let m = system.couplings.len();
        let mut ties = SymmetryTies::trivial(n, m);
        if n < 2 || m == 0 || pred.atom_ids.len() != n {
            return ties;
        }
        let sk = self.skeleton(None);
        let first_parent: Vec<Option<usize>> = pred
            .atom_ids
            .iter()
            .map(|ids| {
                ids.first()
                    .and_then(|&id| self.atoms.iter().position(|a| a.id == id))
                    .filter(|&i| sk.colors[i] != 0)
            })
            .collect();
        let mut parent_sites = vec![0usize; self.atoms.len()];
        for p in first_parent.iter().flatten() {
            parent_sites[*p] += 1;
        }
        let mut comp_label: Vec<usize> = (0..n).collect();
        for j in &system.couplings {
            let (a, b) = (comp_label[j.a], comp_label[j.b]);
            if a != b {
                for l in &mut comp_label {
                    if *l == b {
                        *l = a;
                    }
                }
            }
        }
        let edge_idx = |a: usize, b: usize| -> Option<usize> {
            let (lo, hi) = (a.min(b), a.max(b));
            system
                .couplings
                .iter()
                .position(|j| (j.a.min(j.b), j.a.max(j.b)) == (lo, hi))
        };
        let same = |x: f64, y: f64| (x - y).abs() <= 1e-9;

        let mut s_parent: Vec<usize> = (0..n).collect();
        let mut c_parent: Vec<usize> = (0..m).collect();
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        fn unite(p: &mut [usize], a: usize, b: usize) {
            let ra = find(p, a);
            let rb = find(p, b);
            if ra != rb {
                if ra < rb {
                    p[rb] = ra;
                } else {
                    p[ra] = rb;
                }
            }
        }

        for first in 0..n {
            if comp_label[first] != first {
                continue;
            }
            let comp: Vec<usize> = (0..n).filter(|&i| comp_label[i] == first).collect();
            if comp.len() < 2 {
                continue;
            }
            // Only apply within-component ties when every site in the component
            // corresponds to a unique heavy-atom parent (never split a/b CH2).
            if comp
                .iter()
                .any(|&s| first_parent[s].is_none_or(|p| parent_sites[p] != 1))
            {
                continue;
            }
            let comp_edges: Vec<usize> = (0..m)
                .filter(|&k| comp_label[system.couplings[k].a] == first)
                .collect();
            for (idx_a, &u) in comp.iter().enumerate() {
                let pu = first_parent[u].unwrap();
                let su = &system.spins[u];
                if su.pinned || su.sigma_ppm <= 0.0 {
                    continue;
                }
                for &v in &comp[idx_a + 1..] {
                    if find(&mut s_parent, u) == find(&mut s_parent, v) {
                        continue;
                    }
                    let pv = first_parent[v].unwrap();
                    let sv = &system.spins[v];
                    if pu == pv
                        || sk.colors[pu] != sk.colors[pv]
                        || sv.pinned
                        || sv.sigma_ppm <= 0.0
                        || (su.count, su.copies) != (sv.count, sv.copies)
                        || !same(su.ppm, sv.ppm)
                        || !same(su.sigma_ppm, sv.sigma_ppm)
                    {
                        continue;
                    }
                    let Some(map) = self.symmetry_map(&sk, pu, pv) else {
                        continue;
                    };
                    // Verify `map` induces an exact spin-system automorphism on `comp`.
                    let mut perm = vec![usize::MAX; n];
                    let mut valid = true;
                    for &s in &comp {
                        let ps = first_parent[s].unwrap();
                        let img = map[ps];
                        let Some(&t) = comp.iter().find(|&&t| first_parent[t] == Some(img)) else {
                            valid = false;
                            break;
                        };
                        let (a, b) = (&system.spins[s], &system.spins[t]);
                        if (a.count, a.copies, a.pinned) != (b.count, b.copies, b.pinned)
                            || !same(a.ppm, b.ppm)
                            || !same(a.sigma_ppm, b.sigma_ppm)
                        {
                            valid = false;
                            break;
                        }
                        perm[s] = t;
                    }
                    if !valid {
                        continue;
                    }
                    let mut edge_perm = Vec::with_capacity(comp_edges.len());
                    for &k in &comp_edges {
                        let j = &system.couplings[k];
                        let Some(k2) = edge_idx(perm[j.a], perm[j.b]) else {
                            valid = false;
                            break;
                        };
                        let j2 = &system.couplings[k2];
                        if !same(j.hz, j2.hz) || !same(j.sigma_hz, j2.sigma_hz) {
                            valid = false;
                            break;
                        }
                        edge_perm.push((k, k2));
                    }
                    if !valid {
                        continue;
                    }
                    // Two individually plausible exchanges can imply a forbidden
                    // local reflection when composed. Check only the new pairs
                    // implied indirectly, before accepting shifts or couplings.
                    let mut trial = s_parent.clone();
                    for &s in &comp {
                        if !system.spins[s].pinned && system.spins[s].sigma_ppm > 0.0 {
                            unite(&mut trial, s, perm[s]);
                        }
                    }
                    let compatible = comp.iter().enumerate().all(|(i, &a)| {
                        comp[i + 1..].iter().all(|&b| {
                            perm[a] == b
                                || perm[b] == a
                                || find(&mut trial, a) != find(&mut trial, b)
                                || find(&mut s_parent, a) == find(&mut s_parent, b)
                                || self
                                    .symmetry_map(
                                        &sk,
                                        first_parent[a].unwrap(),
                                        first_parent[b].unwrap(),
                                    )
                                    .is_some()
                        })
                    });
                    if !compatible {
                        continue;
                    }
                    s_parent = trial;
                    for (k, k2) in edge_perm {
                        if system.couplings[k].sigma_hz > 0.0 {
                            unite(&mut c_parent, k, k2);
                        }
                    }
                }
            }
        }

        ties.shift_groups = vec![Vec::new(); n];
        for i in 0..n {
            let r = find(&mut s_parent, i);
            ties.shift_rep[i] = r;
            ties.shift_groups[r].push(i);
        }
        ties.coupling_groups = vec![Vec::new(); m];
        for k in 0..m {
            let r = find(&mut c_parent, k);
            ties.coupling_rep[k] = r;
            ties.coupling_groups[r].push(k);
        }
        ties
    }
}

#[cfg(test)]
mod tests {
    use crate::structure::parse;

    #[test]
    fn internal_symmetry_ties_biaryl_aabb_and_rejects_chiral_haptic_mirror() {
        // Rotating biaryl (4-tolylpyridine) ties the two ortho pairs and two meta pairs.
        let tolylpy = parse("Cc1ccc(c2ccccn2)cc1").unwrap();
        let pred = tolylpy.predict("1H").unwrap();
        let ties = tolylpy.internal_symmetry(&pred);
        let tied_shift_pairs = ties.shift_groups.iter().filter(|g| g.len() == 2).count();
        assert_eq!(
            tied_shift_pairs, 2,
            "para-substituted biaryl ring should tie both ortho and meta pairs: {:?}",
            ties.shift_groups
        );

        // Substituted η⁵-Cp ring on an achiral Ru(Cl)₂(Br) 3-legged piano stool
        // ties mirror-equivalent CH protons (12 & 14), whereas on a chiral
        // Ru(Cl)(Br)(I) center improper haptic reflection is rejected.
        let cp_template = r#"{
            "version": 10,
            "atoms": [
                {"id": 1, "element": "Ru", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                {"id": 2, "element": "Cl", "position": {"x": 1.2, "y": 0.8}, "no_implicit": true},
                {"id": 3, "element": "LIG2", "position": {"x": 1.2, "y": -0.8}, "no_implicit": true},
                {"id": 4, "element": "LIG3", "position": {"x": 0.4, "y": -1.3}, "no_implicit": true},
                {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 0, "no_implicit": true},
                {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                {"id": 17, "element": "C", "position": {"x": -0.9, "y": 0.5}, "explicit_h": 3, "no_implicit": true},
                {"id": 18, "element": "C", "position": {"x": -1.2, "y": -1.6}, "explicit_h": 3, "no_implicit": true}
            ],
            "bonds": [
                {"a": 1, "b": 2, "order": 1},
                {"a": 1, "b": 3, "order": 1},
                {"a": 1, "b": 4, "order": 1},
                {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                {"a": 11, "b": 12, "order": 2},
                {"a": 12, "b": 13, "order": 1},
                {"a": 13, "b": 14, "order": 1},
                {"a": 14, "b": 15, "order": 2},
                {"a": 15, "b": 11, "order": 1},
                {"a": 11, "b": 17, "order": 1},
                {"a": 15, "b": 18, "order": 1}
            ]
        }"#;
        let m_achiral = parse(&cp_template.replace("LIG2", "Cl").replace("LIG3", "Br")).unwrap();
        let p_achiral = m_achiral.predict("1H").unwrap();
        let t_achiral = m_achiral.internal_symmetry(&p_achiral);
        let m_chiral = parse(&cp_template.replace("LIG2", "Br").replace("LIG3", "I")).unwrap();
        let p_chiral = m_chiral.predict("1H").unwrap();
        let t_chiral = m_chiral.internal_symmetry(&p_chiral);
        assert!(
            t_achiral.shift_groups.iter().any(|g| g.len() == 2),
            "achiral (1,2-Me2Cp)RuCl2(Br) should tie mirror-equivalent Cp CH protons"
        );
        assert!(
            t_chiral.shift_groups.iter().all(|g| g.len() <= 1),
            "chiral (1,2-Me2Cp)Ru(Cl)(Br)(I) must reject improper haptic mirror reflection: {:?}",
            t_chiral.shift_groups
        );
    }

    #[test]
    fn ferrocene_with_exocyclic_stereocenter_unties_cp_protons_while_achiral_ties() {
        // Ferrocene monosubstituted at C11 with -CH(X)(Y):
        // - 1-ferrocenylethanol (X=O, Y=Me) and Ugi-type amine (X=NMe2, Y=Me)
        //   have a stereocenter outside the metal, making Cp H2/H5 and H3/H4
        //   diastereotopic (must NOT be tied).
        // - Ethylferrocene (-CH2-Me) and isopropylferrocene (-CH(Me)2) are
        //   achiral and retain mirror-equivalent Cp pairs (2 tied pairs).
        let base_atoms = r#"
                {"id": 1, "element": "Fe", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                {"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 23, "element": "C", "position": {"x": 2.7, "y": 0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 24, "element": "C", "position": {"x": 2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 25, "element": "C", "position": {"x": 1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 26, "element": "*", "position": {"x": 2.1, "y": 0.0}, "centroid": [21, 22, 23, 24, 25], "attachment": "multi_center", "no_implicit": true}
        "#;
        let base_bonds = r#"
                {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                {"a": 1, "b": 26, "order": 5, "display": "dashed"},
                {"a": 11, "b": 12, "order": 2},
                {"a": 12, "b": 13, "order": 1},
                {"a": 13, "b": 14, "order": 1},
                {"a": 14, "b": 15, "order": 2},
                {"a": 15, "b": 11, "order": 1},
                {"a": 21, "b": 22, "order": 1},
                {"a": 22, "b": 23, "order": 2},
                {"a": 23, "b": 24, "order": 1},
                {"a": 24, "b": 25, "order": 2},
                {"a": 25, "b": 21, "order": 1}
        "#;
        let build = |extra_atoms: &str, extra_bonds: &str| {
            format!(
                r#"{{"version": 10, "atoms": [{base_atoms}, {extra_atoms}], "bonds": [{base_bonds}, {extra_bonds}]}}"#
            )
        };
        // 1-Ferrocenylethanol: Fc-CH(OH)Me
        let fc_ethanol = parse(&build(
            r#"
                {"id": 31, "element": "C", "position": {"x": -0.6, "y": 1.2}, "explicit_h": 1, "no_implicit": true},
                {"id": 32, "element": "O", "position": {"x": -0.6, "y": 2.2}, "explicit_h": 1, "no_implicit": true},
                {"id": 33, "element": "C", "position": {"x": 0.4, "y": 1.4}, "explicit_h": 3, "no_implicit": true}
            "#,
            r#"
                {"a": 11, "b": 31, "order": 1},
                {"a": 31, "b": 32, "order": 1},
                {"a": 31, "b": 33, "order": 1}
            "#,
        ))
        .unwrap();
        let t_eth_ol = fc_ethanol.internal_symmetry(&fc_ethanol.predict("1H").unwrap());
        let sub_cp_tied = |mol: &crate::structure::Molecule,
                           pred: &crate::structure::Prediction,
                           ties: &super::SymmetryTies| {
            let _ = mol;
            pred.atom_ids
                .iter()
                .enumerate()
                .filter(|(_, ids)| ids.iter().any(|id| (12..=15).contains(id)))
                .any(|(i, _)| ties.shift_groups[ties.shift_rep[i]].len() > 1)
        };
        assert!(
            !sub_cp_tied(&fc_ethanol, &fc_ethanol.predict("1H").unwrap(), &t_eth_ol),
            "1-ferrocenylethanol Cp ring CH protons are diastereotopic and must not be tied: {:?}",
            t_eth_ol.shift_groups
        );

        // Ugi's amine: Fc-CH(NMe2)Me
        let ugi = parse(&build(
            r#"
                {"id": 31, "element": "C", "position": {"x": -0.6, "y": 1.2}, "explicit_h": 1, "no_implicit": true},
                {"id": 32, "element": "N", "position": {"x": -0.6, "y": 2.2}, "explicit_h": 0, "no_implicit": true},
                {"id": 33, "element": "C", "position": {"x": 0.4, "y": 1.4}, "explicit_h": 3, "no_implicit": true},
                {"id": 34, "element": "C", "position": {"x": -1.5, "y": 2.8}, "explicit_h": 3, "no_implicit": true},
                {"id": 35, "element": "C", "position": {"x": 0.3, "y": 2.8}, "explicit_h": 3, "no_implicit": true}
            "#,
            r#"
                {"a": 11, "b": 31, "order": 1},
                {"a": 31, "b": 32, "order": 1},
                {"a": 31, "b": 33, "order": 1},
                {"a": 32, "b": 34, "order": 1},
                {"a": 32, "b": 35, "order": 1}
            "#,
        ))
        .unwrap();
        let p_ugi = ugi.predict("1H").unwrap();
        let t_ugi = ugi.internal_symmetry(&p_ugi);
        assert!(
            !sub_cp_tied(&ugi, &p_ugi, &t_ugi),
            "Ugi-type ferrocenyl amine Cp ring CH protons must not be tied: {:?}",
            t_ugi.shift_groups
        );

        // Achiral ethylferrocene: Fc-CH2-Me (C12/C15 and C13/C14 stay tied).
        let fc_et = parse(&build(
            r#"
                {"id": 31, "element": "C", "position": {"x": -0.6, "y": 1.2}, "explicit_h": 2, "no_implicit": true},
                {"id": 32, "element": "C", "position": {"x": 0.4, "y": 1.4}, "explicit_h": 3, "no_implicit": true}
            "#,
            r#"
                {"a": 11, "b": 31, "order": 1},
                {"a": 31, "b": 32, "order": 1}
            "#,
        ))
        .unwrap();
        let p_et = fc_et.predict("1H").unwrap();
        let t_et = fc_et.internal_symmetry(&p_et);
        assert!(
            sub_cp_tied(&fc_et, &p_et, &t_et),
            "achiral ethylferrocene should tie mirror-equivalent Cp CH pairs: {:?}",
            t_et.shift_groups
        );

        // Achiral isopropylferrocene: Fc-CH(Me)2 (C12/C15 and C13/C14 stay tied).
        let fc_ipr = parse(&build(
            r#"
                {"id": 31, "element": "C", "position": {"x": -0.6, "y": 1.2}, "explicit_h": 1, "no_implicit": true},
                {"id": 32, "element": "C", "position": {"x": -0.6, "y": 2.2}, "explicit_h": 3, "no_implicit": true},
                {"id": 33, "element": "C", "position": {"x": 0.4, "y": 1.4}, "explicit_h": 3, "no_implicit": true}
            "#,
            r#"
                {"a": 11, "b": 31, "order": 1},
                {"a": 31, "b": 32, "order": 1},
                {"a": 31, "b": 33, "order": 1}
            "#,
        ))
        .unwrap();
        let p_ipr = fc_ipr.predict("1H").unwrap();
        let t_ipr = fc_ipr.internal_symmetry(&p_ipr);
        assert!(
            sub_cp_tied(&fc_ipr, &p_ipr, &t_ipr),
            "achiral isopropylferrocene should tie mirror-equivalent Cp CH pairs: {:?}",
            t_ipr.shift_groups
        );

        // Planar-chiral 1-Me-2-Et-Cp on the other ring breaks mirror symmetry of 1-Me-Cp.
        let planar_chiral = parse(&build(
            r#"
                {"id": 31, "element": "C", "position": {"x": -0.6, "y": 1.2}, "explicit_h": 3, "no_implicit": true},
                {"id": 32, "element": "C", "position": {"x": 1.0, "y": -1.0}, "explicit_h": 3, "no_implicit": true},
                {"id": 33, "element": "C", "position": {"x": 2.0, "y": 1.9}, "explicit_h": 2, "no_implicit": true},
                {"id": 34, "element": "C", "position": {"x": 3.0, "y": 2.2}, "explicit_h": 3, "no_implicit": true}
            "#,
            r#"
                {"a": 11, "b": 31, "order": 1},
                {"a": 21, "b": 32, "order": 1},
                {"a": 22, "b": 33, "order": 1},
                {"a": 33, "b": 34, "order": 1}
            "#,
        )
        .replace(
            r#"{"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true}"#,
            r#"{"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 0, "no_implicit": true}"#,
        )
        .replace(
            r#"{"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true}"#,
            r#"{"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 0, "no_implicit": true}"#,
        ))
        .unwrap();
        let p_pc = planar_chiral.predict("1H").unwrap();
        let t_pc = planar_chiral.internal_symmetry(&p_pc);
        assert!(
            !sub_cp_tied(&planar_chiral, &p_pc, &t_pc),
            "planar-chiral second Cp ring must untie the first Cp ring: {:?}",
            t_pc.shift_groups
        );
    }

    #[test]
    fn internal_symmetry_ties_heteroatom_substituted_aryls() {
        for (name, smiles, expected_pairs) in [
            ("4-nitrotoluene", "Cc1ccc([N+](=O)[O-])cc1", 2),
            ("methyl tosylate", "Cc1ccc(S(=O)(=O)OC)cc1", 2),
            ("azobenzene", "c1ccc(N=Nc2ccccc2)cc1", 2),
        ] {
            let mol = parse(smiles).unwrap();
            let pred = mol.predict("1H").unwrap();
            let ties = mol.internal_symmetry(&pred);
            let pairs = ties.shift_groups.iter().filter(|g| g.len() == 2).count();
            assert_eq!(
                pairs, expected_pairs,
                "{name} should tie {expected_pairs} aromatic shift pairs: {:?}",
                ties.shift_groups
            );
        }
    }

    #[test]
    fn haptic_reflection_rejects_axial_biaryl_prochiral_alkene_second_chiral_metal_and_remote_planar_chiral_ring()
     {
        let ring_tied = |pred: &crate::structure::Prediction,
                         ties: &super::SymmetryTies,
                         ids: std::ops::RangeInclusive<u64>| {
            pred.atom_ids
                .iter()
                .enumerate()
                .filter(|(_, a)| a.iter().any(|id| ids.contains(id)))
                .any(|(i, _)| ties.shift_groups[ties.shift_rep[i]].len() > 1)
        };

        // 1. Axially chiral biaryl chelate: [(p-cymene)RuCl(2,2'-bis(PF2)-biphenyl)]+
        //    has four inequivalent p-cymene ring CH protons (atoms 12,13,15,16).
        let biaryl_ru = parse(
            r#"{
                "version": 10,
                "atoms": [
                    {"id": 1, "element": "Ru", "charge": 1, "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                    {"id": 2, "element": "Cl", "position": {"x": 0.0, "y": -1.5}, "no_implicit": true},
                    {"id": 11, "element": "C", "position": {"x": -1.5, "y": 1.0}, "explicit_h": 0, "no_implicit": true},
                    {"id": 12, "element": "C", "position": {"x": -2.2, "y": 1.7}, "explicit_h": 1, "no_implicit": true},
                    {"id": 13, "element": "C", "position": {"x": -1.5, "y": 2.4}, "explicit_h": 1, "no_implicit": true},
                    {"id": 14, "element": "C", "position": {"x": -0.5, "y": 2.4}, "explicit_h": 0, "no_implicit": true},
                    {"id": 15, "element": "C", "position": {"x": 0.2, "y": 1.7}, "explicit_h": 1, "no_implicit": true},
                    {"id": 16, "element": "C", "position": {"x": -0.5, "y": 1.0}, "explicit_h": 1, "no_implicit": true},
                    {"id": 17, "element": "*", "position": {"x": -1.0, "y": 1.7}, "centroid": [11, 12, 13, 14, 15, 16], "attachment": "multi_center", "no_implicit": true},
                    {"id": 18, "element": "C", "position": {"x": -2.5, "y": 0.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 19, "element": "C", "position": {"x": 0.3, "y": 3.2}, "explicit_h": 1, "no_implicit": true},
                    {"id": 20, "element": "C", "position": {"x": -0.2, "y": 4.0}, "explicit_h": 3, "no_implicit": true},
                    {"id": 21, "element": "C", "position": {"x": 1.3, "y": 3.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 31, "element": "P", "position": {"x": 1.5, "y": -0.5}, "no_implicit": true},
                    {"id": 32, "element": "P", "position": {"x": 1.5, "y": 0.5}, "no_implicit": true},
                    {"id": 33, "element": "F", "position": {"x": 1.4, "y": -1.5}, "no_implicit": true},
                    {"id": 34, "element": "F", "position": {"x": 2.3, "y": -1.3}, "no_implicit": true},
                    {"id": 35, "element": "F", "position": {"x": 1.4, "y": 1.5}, "no_implicit": true},
                    {"id": 36, "element": "F", "position": {"x": 2.3, "y": 1.3}, "no_implicit": true},
                    {"id": 41, "element": "C", "position": {"x": 3.0, "y": -0.3}, "explicit_h": 0, "no_implicit": true},
                    {"id": 42, "element": "C", "position": {"x": 2.5, "y": -0.9}, "explicit_h": 0, "no_implicit": true},
                    {"id": 43, "element": "C", "position": {"x": 3.1, "y": -1.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 44, "element": "C", "position": {"x": 4.2, "y": -2.0}, "explicit_h": 1, "no_implicit": true},
                    {"id": 45, "element": "C", "position": {"x": 4.7, "y": -1.3}, "explicit_h": 1, "no_implicit": true},
                    {"id": 46, "element": "C", "position": {"x": 4.1, "y": -0.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 51, "element": "C", "position": {"x": 3.0, "y": 0.3}, "explicit_h": 0, "no_implicit": true},
                    {"id": 52, "element": "C", "position": {"x": 2.5, "y": 0.9}, "explicit_h": 0, "no_implicit": true},
                    {"id": 53, "element": "C", "position": {"x": 3.1, "y": 1.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 54, "element": "C", "position": {"x": 4.2, "y": 2.0}, "explicit_h": 1, "no_implicit": true},
                    {"id": 55, "element": "C", "position": {"x": 4.7, "y": 1.3}, "explicit_h": 1, "no_implicit": true},
                    {"id": 56, "element": "C", "position": {"x": 4.1, "y": 0.5}, "explicit_h": 1, "no_implicit": true}
                ],
                "bonds": [
                    {"a": 1, "b": 2, "order": 1},
                    {"a": 1, "b": 17, "order": 5, "display": "dashed"},
                    {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 2},
                    {"a": 14, "b": 15, "order": 1}, {"a": 15, "b": 16, "order": 2}, {"a": 16, "b": 11, "order": 1},
                    {"a": 11, "b": 18, "order": 1}, {"a": 14, "b": 19, "order": 1},
                    {"a": 19, "b": 20, "order": 1}, {"a": 19, "b": 21, "order": 1},
                    {"a": 31, "b": 1, "order": 5}, {"a": 32, "b": 1, "order": 5},
                    {"a": 31, "b": 33, "order": 1}, {"a": 31, "b": 34, "order": 1},
                    {"a": 32, "b": 35, "order": 1}, {"a": 32, "b": 36, "order": 1},
                    {"a": 31, "b": 42, "order": 1}, {"a": 32, "b": 52, "order": 1},
                    {"a": 41, "b": 51, "order": 1},
                    {"a": 41, "b": 42, "order": 2}, {"a": 42, "b": 43, "order": 1}, {"a": 43, "b": 44, "order": 2},
                    {"a": 44, "b": 45, "order": 1}, {"a": 45, "b": 46, "order": 2}, {"a": 46, "b": 41, "order": 1},
                    {"a": 51, "b": 52, "order": 2}, {"a": 52, "b": 53, "order": 1}, {"a": 53, "b": 54, "order": 2},
                    {"a": 54, "b": 55, "order": 1}, {"a": 55, "b": 56, "order": 2}, {"a": 56, "b": 51, "order": 1}
                ]
            }"#,
        )
        .unwrap();
        let p_biaryl = biaryl_ru.predict("1H").unwrap();
        let t_biaryl = biaryl_ru.internal_symmetry(&p_biaryl);
        assert!(
            !ring_tied(&p_biaryl, &t_biaryl, 12..=16),
            "axially chiral biaryl chelate must untie p-cymene ring CH protons: {:?}",
            t_biaryl.shift_groups
        );

        // Contrast: flat 2,2'-bipyridine chelate [(p-cymene)RuCl(bpy)]+ retains mirror plane.
        let bpy_ru = parse(
            r#"{
                "version": 10,
                "atoms": [
                    {"id": 1, "element": "Ru", "charge": 1, "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                    {"id": 2, "element": "Cl", "position": {"x": 0.0, "y": -1.5}, "no_implicit": true},
                    {"id": 11, "element": "C", "position": {"x": -1.5, "y": 1.0}, "explicit_h": 0, "no_implicit": true},
                    {"id": 12, "element": "C", "position": {"x": -2.2, "y": 1.7}, "explicit_h": 1, "no_implicit": true},
                    {"id": 13, "element": "C", "position": {"x": -1.5, "y": 2.4}, "explicit_h": 1, "no_implicit": true},
                    {"id": 14, "element": "C", "position": {"x": -0.5, "y": 2.4}, "explicit_h": 0, "no_implicit": true},
                    {"id": 15, "element": "C", "position": {"x": 0.2, "y": 1.7}, "explicit_h": 1, "no_implicit": true},
                    {"id": 16, "element": "C", "position": {"x": -0.5, "y": 1.0}, "explicit_h": 1, "no_implicit": true},
                    {"id": 17, "element": "*", "position": {"x": -1.0, "y": 1.7}, "centroid": [11, 12, 13, 14, 15, 16], "attachment": "multi_center", "no_implicit": true},
                    {"id": 18, "element": "C", "position": {"x": -2.5, "y": 0.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 19, "element": "C", "position": {"x": 0.3, "y": 3.2}, "explicit_h": 1, "no_implicit": true},
                    {"id": 20, "element": "C", "position": {"x": -0.2, "y": 4.0}, "explicit_h": 3, "no_implicit": true},
                    {"id": 21, "element": "C", "position": {"x": 1.3, "y": 3.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 41, "element": "C", "position": {"x": 2.5, "y": -0.4}, "explicit_h": 0, "no_implicit": true},
                    {"id": 42, "element": "N", "position": {"x": 1.5, "y": -0.8}, "no_implicit": true},
                    {"id": 43, "element": "C", "position": {"x": 1.8, "y": -1.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 44, "element": "C", "position": {"x": 2.9, "y": -2.2}, "explicit_h": 1, "no_implicit": true},
                    {"id": 45, "element": "C", "position": {"x": 3.8, "y": -1.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 46, "element": "C", "position": {"x": 3.6, "y": -0.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 51, "element": "C", "position": {"x": 2.5, "y": 0.4}, "explicit_h": 0, "no_implicit": true},
                    {"id": 52, "element": "N", "position": {"x": 1.5, "y": 0.8}, "no_implicit": true},
                    {"id": 53, "element": "C", "position": {"x": 1.8, "y": 1.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 54, "element": "C", "position": {"x": 2.9, "y": 2.2}, "explicit_h": 1, "no_implicit": true},
                    {"id": 55, "element": "C", "position": {"x": 3.8, "y": 1.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 56, "element": "C", "position": {"x": 3.6, "y": 0.5}, "explicit_h": 1, "no_implicit": true}
                ],
                "bonds": [
                    {"a": 1, "b": 2, "order": 1},
                    {"a": 1, "b": 17, "order": 5, "display": "dashed"},
                    {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 2},
                    {"a": 14, "b": 15, "order": 1}, {"a": 15, "b": 16, "order": 2}, {"a": 16, "b": 11, "order": 1},
                    {"a": 11, "b": 18, "order": 1}, {"a": 14, "b": 19, "order": 1},
                    {"a": 19, "b": 20, "order": 1}, {"a": 19, "b": 21, "order": 1},
                    {"a": 42, "b": 1, "order": 5}, {"a": 52, "b": 1, "order": 5},
                    {"a": 41, "b": 51, "order": 1},
                    {"a": 41, "b": 42, "order": 2}, {"a": 42, "b": 43, "order": 1}, {"a": 43, "b": 44, "order": 2},
                    {"a": 44, "b": 45, "order": 1}, {"a": 45, "b": 46, "order": 2}, {"a": 46, "b": 41, "order": 1},
                    {"a": 51, "b": 52, "order": 2}, {"a": 52, "b": 53, "order": 1}, {"a": 53, "b": 54, "order": 2},
                    {"a": 54, "b": 55, "order": 1}, {"a": 55, "b": 56, "order": 2}, {"a": 56, "b": 51, "order": 1}
                ]
            }"#,
        )
        .unwrap();
        let p_bpy = bpy_ru.predict("1H").unwrap();
        let t_bpy = bpy_ru.internal_symmetry(&p_bpy);
        assert!(
            ring_tied(&p_bpy, &t_bpy, 12..=16),
            "flat achiral 2,2'-bipyridine chelate should keep p-cymene mirror ties: {:?}",
            t_bpy.shift_groups
        );

        // 2. Prochiral η²-alkene on the same metal: (MeCp)Mn(CO)2(η²-propene)
        //    must untie the MeCp protons (12..=15), whereas η²-ethylene stays tied.
        let mn_alkene_template = r#"{
            "version": 10,
            "atoms": [
                {"id": 1, "element": "Mn", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                {"id": 2, "element": "C", "charge": -1, "position": {"x": 1.0, "y": 0.8}, "explicit_h": 0, "no_implicit": true},
                {"id": 3, "element": "O", "charge": 1, "position": {"x": 1.8, "y": 1.4}, "no_implicit": true},
                {"id": 4, "element": "C", "charge": -1, "position": {"x": 1.0, "y": -0.8}, "explicit_h": 0, "no_implicit": true},
                {"id": 5, "element": "O", "charge": 1, "position": {"x": 1.8, "y": -1.4}, "no_implicit": true},
                {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                {"id": 17, "element": "C", "position": {"x": -0.8, "y": 0.7}, "explicit_h": 3, "no_implicit": true},
                {"id": 21, "element": "C", "position": {"x": 0.2, "y": -1.5}, "explicit_h": 2, "no_implicit": true},
                {"id": 22, "element": "C", "position": {"x": 1.2, "y": -1.9}, "explicit_h": C22_H, "no_implicit": true},
                {"id": 23, "element": "*", "position": {"x": 0.7, "y": -1.7}, "centroid": [21, 22], "attachment": "multi_center", "no_implicit": true}EXTRA_ATOM
            ],
            "bonds": [
                {"a": 2, "b": 1, "order": 5}, {"a": 2, "b": 3, "order": 3},
                {"a": 4, "b": 1, "order": 5}, {"a": 4, "b": 5, "order": 3},
                {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 1},
                {"a": 14, "b": 15, "order": 2}, {"a": 15, "b": 11, "order": 1},
                {"a": 11, "b": 17, "order": 1},
                {"a": 21, "b": 22, "order": 2},
                {"a": 1, "b": 23, "order": 5, "display": "dashed"}EXTRA_BOND
            ]
        }"#;
        let mn_propene = parse(
            &mn_alkene_template
                .replace("C22_H", "1")
                .replace(
                    "EXTRA_ATOM",
                    r#", {"id": 24, "element": "C", "position": {"x": 2.2, "y": -2.2}, "explicit_h": 3, "no_implicit": true}"#,
                )
                .replace("EXTRA_BOND", r#", {"a": 22, "b": 24, "order": 1}"#),
        )
        .unwrap();
        let p_prop = mn_propene.predict("1H").unwrap();
        let t_prop = mn_propene.internal_symmetry(&p_prop);
        assert!(
            !ring_tied(&p_prop, &t_prop, 12..=15),
            "prochiral η²-propene must untie MeCp ring CH protons: {:?}",
            t_prop.shift_groups
        );
        let mn_eth = parse(
            &mn_alkene_template
                .replace("C22_H", "2")
                .replace("EXTRA_ATOM", "")
                .replace("EXTRA_BOND", ""),
        )
        .unwrap();
        let p_eth = mn_eth.predict("1H").unwrap();
        let t_eth = mn_eth.internal_symmetry(&p_eth);
        assert!(
            ring_tied(&p_eth, &t_eth, 12..=15),
            "symmetric η²-ethylene should keep MeCp mirror ties: {:?}",
            t_eth.shift_groups
        );

        // 3. Another chiral metal center in the same complex: FcPF2–Ru(Cp)(CO)I
        //    must untie the ferrocenyl Cp CH protons (12..=15), whereas achiral
        //    FcPF2–Ru(Cp)(CO)2 keeps them tied.
        let bimetallic_template = r#"{
            "version": 10,
            "atoms": [
                {"id": 1, "element": "Fe", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                {"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 23, "element": "C", "position": {"x": 2.7, "y": 0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 24, "element": "C", "position": {"x": 2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 25, "element": "C", "position": {"x": 1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 26, "element": "*", "position": {"x": 2.1, "y": 0.0}, "centroid": [21, 22, 23, 24, 25], "attachment": "multi_center", "no_implicit": true},
                {"id": 31, "element": "P", "position": {"x": -0.6, "y": 1.5}, "no_implicit": true},
                {"id": 32, "element": "F", "position": {"x": -1.4, "y": 2.1}, "no_implicit": true},
                {"id": 33, "element": "F", "position": {"x": 0.2, "y": 2.1}, "no_implicit": true},
                {"id": 40, "element": "Ru", "position": {"x": -0.6, "y": 3.2}, "no_implicit": true},
                {"id": 41, "element": "C", "position": {"x": -2.0, "y": 3.8}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 42, "element": "C", "position": {"x": -2.4, "y": 4.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 43, "element": "C", "position": {"x": -1.7, "y": 5.3}, "explicit_h": 1, "no_implicit": true},
                {"id": 44, "element": "C", "position": {"x": -0.8, "y": 4.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 45, "element": "C", "position": {"x": -1.0, "y": 4.0}, "explicit_h": 1, "no_implicit": true},
                {"id": 46, "element": "*", "position": {"x": -1.6, "y": 4.5}, "centroid": [41, 42, 43, 44, 45], "attachment": "multi_center", "no_implicit": true},
                {"id": 47, "element": "C", "charge": -1, "position": {"x": 0.6, "y": 3.2}, "explicit_h": 0, "no_implicit": true},
                {"id": 48, "element": "O", "charge": 1, "position": {"x": 1.6, "y": 3.2}, "no_implicit": true},
                SECOND_LIG_ATOMS
            ],
            "bonds": [
                {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                {"a": 1, "b": 26, "order": 5, "display": "dashed"},
                {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 1},
                {"a": 14, "b": 15, "order": 2}, {"a": 15, "b": 11, "order": 1},
                {"a": 21, "b": 22, "order": 1}, {"a": 22, "b": 23, "order": 2}, {"a": 23, "b": 24, "order": 1},
                {"a": 24, "b": 25, "order": 2}, {"a": 25, "b": 21, "order": 1},
                {"a": 11, "b": 31, "order": 1}, {"a": 31, "b": 32, "order": 1}, {"a": 31, "b": 33, "order": 1},
                {"a": 31, "b": 40, "order": 5},
                {"a": 40, "b": 46, "order": 5, "display": "dashed"},
                {"a": 41, "b": 42, "order": 1}, {"a": 42, "b": 43, "order": 2}, {"a": 43, "b": 44, "order": 1},
                {"a": 44, "b": 45, "order": 2}, {"a": 45, "b": 41, "order": 1},
                {"a": 47, "b": 40, "order": 5}, {"a": 47, "b": 48, "order": 3},
                SECOND_LIG_BONDS
            ]
        }"#;
        let chiral_ru2 = parse(
            &bimetallic_template
                .replace(
                    "SECOND_LIG_ATOMS",
                    r#"{"id": 49, "element": "I", "position": {"x": 0.2, "y": 4.2}, "no_implicit": true}"#,
                )
                .replace("SECOND_LIG_BONDS", r#"{"a": 40, "b": 49, "order": 1}"#),
        )
        .unwrap();
        let p_ru2 = chiral_ru2.predict("1H").unwrap();
        let t_ru2 = chiral_ru2.internal_symmetry(&p_ru2);
        assert!(
            !ring_tied(&p_ru2, &t_ru2, 12..=15),
            "chiral second metal center Ru(Cp)(CO)I must untie ferrocenyl Cp CH protons: {:?}",
            t_ru2.shift_groups
        );
        let achiral_ru2 = parse(
            &bimetallic_template
                .replace(
                    "SECOND_LIG_ATOMS",
                    r#"{"id": 49, "element": "C", "charge": -1, "position": {"x": 0.2, "y": 4.2}, "explicit_h": 0, "no_implicit": true}, {"id": 50, "element": "O", "charge": 1, "position": {"x": 0.8, "y": 5.0}, "no_implicit": true}"#,
                )
                .replace(
                    "SECOND_LIG_BONDS",
                    r#"{"a": 49, "b": 40, "order": 5}, {"a": 49, "b": 50, "order": 3}"#,
                ),
        )
        .unwrap();
        let p_aru2 = achiral_ru2.predict("1H").unwrap();
        let t_aru2 = achiral_ru2.internal_symmetry(&p_aru2);
        assert!(
            ring_tied(&p_aru2, &t_aru2, 12..=15),
            "achiral Ru(Cp)(CO)2 should keep ferrocenyl Cp mirror ties: {:?}",
            t_aru2.shift_groups
        );

        // 4. Planar-chiral ring on another metal: Fc–CH2–(2-MeFc) must untie
        //    the monosubstituted Fc ring (12..=15).
        let remote_planar = parse(
            r#"{
                "version": 10,
                "atoms": [
                    {"id": 1, "element": "Fe", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                    {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                    {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                    {"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 23, "element": "C", "position": {"x": 2.7, "y": 0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 24, "element": "C", "position": {"x": 2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 25, "element": "C", "position": {"x": 1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 26, "element": "*", "position": {"x": 2.1, "y": 0.0}, "centroid": [21, 22, 23, 24, 25], "attachment": "multi_center", "no_implicit": true},
                    {"id": 31, "element": "C", "position": {"x": -0.5, "y": 1.8}, "explicit_h": 2, "no_implicit": true},
                    {"id": 40, "element": "Fe", "position": {"x": 0.0, "y": 4.5}, "no_implicit": true},
                    {"id": 41, "element": "C", "position": {"x": -1.5, "y": 3.5}, "explicit_h": 0, "no_implicit": true},
                    {"id": 42, "element": "C", "position": {"x": -2.4, "y": 3.9}, "explicit_h": 0, "no_implicit": true},
                    {"id": 43, "element": "C", "position": {"x": -2.5, "y": 4.9}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 44, "element": "C", "position": {"x": -1.6, "y": 5.3}, "explicit_h": 1, "no_implicit": true},
                    {"id": 45, "element": "C", "position": {"x": -1.0, "y": 4.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 46, "element": "*", "position": {"x": -1.8, "y": 4.4}, "centroid": [41, 42, 43, 44, 45], "attachment": "multi_center", "no_implicit": true},
                    {"id": 47, "element": "C", "position": {"x": -3.4, "y": 3.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 51, "element": "C", "position": {"x": 1.5, "y": 3.8}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 52, "element": "C", "position": {"x": 2.4, "y": 4.1}, "explicit_h": 1, "no_implicit": true},
                    {"id": 53, "element": "C", "position": {"x": 2.5, "y": 5.1}, "explicit_h": 1, "no_implicit": true},
                    {"id": 54, "element": "C", "position": {"x": 1.6, "y": 5.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 55, "element": "C", "position": {"x": 1.0, "y": 4.7}, "explicit_h": 1, "no_implicit": true},
                    {"id": 56, "element": "*", "position": {"x": 1.8, "y": 4.6}, "centroid": [51, 52, 53, 54, 55], "attachment": "multi_center", "no_implicit": true}
                ],
                "bonds": [
                    {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                    {"a": 1, "b": 26, "order": 5, "display": "dashed"},
                    {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 1},
                    {"a": 14, "b": 15, "order": 2}, {"a": 15, "b": 11, "order": 1},
                    {"a": 21, "b": 22, "order": 1}, {"a": 22, "b": 23, "order": 2}, {"a": 23, "b": 24, "order": 1},
                    {"a": 24, "b": 25, "order": 2}, {"a": 25, "b": 21, "order": 1},
                    {"a": 11, "b": 31, "order": 1}, {"a": 31, "b": 41, "order": 1},
                    {"a": 40, "b": 46, "order": 5, "display": "dashed"},
                    {"a": 40, "b": 56, "order": 5, "display": "dashed"},
                    {"a": 41, "b": 42, "order": 2}, {"a": 42, "b": 43, "order": 1}, {"a": 43, "b": 44, "order": 1},
                    {"a": 44, "b": 45, "order": 2}, {"a": 45, "b": 41, "order": 1},
                    {"a": 42, "b": 47, "order": 1},
                    {"a": 51, "b": 52, "order": 1}, {"a": 52, "b": 53, "order": 2}, {"a": 53, "b": 54, "order": 1},
                    {"a": 54, "b": 55, "order": 2}, {"a": 55, "b": 51, "order": 1}
                ]
            }"#,
        )
        .unwrap();
        let p_rem = remote_planar.predict("1H").unwrap();
        let t_rem = remote_planar.internal_symmetry(&p_rem);
        assert!(
            !ring_tied(&p_rem, &t_rem, 12..=15),
            "planar-chiral 2-MeFc on another metal must untie Fc ring CH protons: {:?}",
            t_rem.shift_groups
        );
    }

    #[test]
    fn exchanging_chiral_halves_does_not_tie_diastereotopic_methyls() {
        let m = parse("CC(C)C(F)C(F)C(C)C").unwrap();
        let p = m.predict("1H").unwrap();
        let ties = m.internal_symmetry(&p);
        // Either methyl can be matched across the molecule without stereo
        // labels, but combining both matches would also exchange the two
        // methyls on the same side of a stereocenter.
        let rep = |id| ties.shift_rep[p.spin_for_atom(id).unwrap()];
        assert_ne!(rep(1), rep(3));
        assert_ne!(rep(9), rep(10));
        assert_eq!(ties.shift_groups[rep(1)].len(), 2);
        assert_eq!(ties.shift_groups[rep(3)].len(), 2);
    }

    #[test]
    fn chelating_diene_shifts_follow_the_allowed_mirror_or_rotation() {
        use crate::structure::{Attachment, parse_unlaid};

        // Number around the ring from C1=C2. In a mirror that exchanges
        // the alkenes C1 maps to the nearer end, in a half-turn to the far end.
        for (ring, second, metal, cp, expected) in [
            ("C1=CCCC=CCC1", 5, "[Ru]Cl", true, [1, 2, 2, 1]),
            ("C1=CC=CC=CC=C1", 5, "[Ru]Cl", true, [1, 2, 2, 1]),
            ("C1=CC2C=CC1C2", 4, "[Ru]Cl", true, [1, 2, 2, 1]),
            ("C1=CC(=O)C=CC1=O", 5, "[Ru]Cl", true, [1, 2, 2, 1]),
            ("C1=CCCC=CCC1", 5, "[Rh]", true, [1, 1, 1, 1]),
            ("C1=CCCC=CCC1", 5, "[Rh-](Cl)Cl", false, [1, 1, 1, 1]),
            (
                "C1=CCCC=CCC1",
                5,
                "[Rh+]1P(C)(C)C(C)C(C)P1(C)C",
                false,
                [1, 2, 1, 2],
            ),
        ] {
            let end = parse_unlaid(ring).unwrap().atoms.len();
            let tail = if cp { ".[CH-]1C=CC=C1" } else { "" };
            for combined in [false, true] {
                let mut m = parse_unlaid(&format!("{ring}.{metal}{tail}")).unwrap();
                // Supply a cis drawing of both alkenes in the eight-membered rings.
                for (i, atom) in m.atoms[..end].iter_mut().enumerate() {
                    let angle = std::f64::consts::TAU * i as f64 / end as f64;
                    atom.xy = [angle.cos(), angle.sin()];
                }
                m.auto_layout = false;
                let mut attach = |members| {
                    m.attachments.push(Attachment {
                        endpoint: Some(end),
                        members,
                        order: 5,
                        ..Attachment::default()
                    })
                };
                if combined {
                    attach(vec![0, 1, second - 1, second]);
                } else {
                    attach(vec![0, 1]);
                    attach(vec![second - 1, second]);
                }
                if cp {
                    attach((m.atoms.len() - 5..m.atoms.len()).collect());
                }
                let p = m.predict("1H").unwrap();
                let ties = m.internal_symmetry(&p);
                let rep = |id| ties.shift_rep[p.spin_for_atom(id).unwrap()];
                let actual = [1, 2, second as u64, second as u64 + 1].map(rep);
                assert_eq!(
                    actual,
                    expected.map(rep),
                    "{ring} {metal} combined={combined}: {:?}",
                    p.atom_ids
                );
                if expected[1] == 2 {
                    assert_ne!(rep(1), rep(2), "{ring} {metal} combined={combined}");
                }
                if second == 4 {
                    assert_ne!(
                        rep(3),
                        rep(6),
                        "norbornadiene bridgeheads must stay distinct"
                    );
                }
            }
        }
    }

    #[test]
    fn eta2_alkene_symmetry_blocks_chiral_end_swaps_cod_swaps_and_trans_alkenes() {
        let group_sizes_for = |pred: &crate::structure::Prediction,
                               ties: &super::SymmetryTies,
                               ids: &[u64]|
         -> Vec<usize> {
            let mut reps: Vec<usize> = pred
                .atom_ids
                .iter()
                .enumerate()
                .filter(|(_, a)| a.iter().any(|id| ids.contains(id)))
                .map(|(i, _)| ties.shift_rep[i])
                .collect();
            reps.sort_unstable();
            reps.dedup();
            let mut sizes: Vec<usize> = reps
                .into_iter()
                .map(|r| ties.shift_groups[r].len())
                .collect();
            sizes.sort_unstable();
            sizes
        };

        // 1. CpRe(Cl)(Br)(cis-2-butene): chiral piano stool must untie alkene CHs (21, 22),
        //    whereas achiral CpRe(Cl)2(cis-2-butene) ties them.
        let cp_re_template = r#"{
            "version": 10,
            "atoms": [
                {"id": 1, "element": "Re", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                {"id": 2, "element": "Cl", "position": {"x": 1.2, "y": 0.8}, "no_implicit": true},
                {"id": 3, "element": "LIG", "position": {"x": 1.2, "y": -0.8}, "no_implicit": true},
                {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                {"id": 21, "element": "C", "position": {"x": -0.5, "y": -1.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 22, "element": "C", "position": {"x": 0.5, "y": -1.6}, "explicit_h": 1, "no_implicit": true},
                {"id": 23, "element": "C", "position": {"x": -1.1, "y": -2.4}, "explicit_h": 3, "no_implicit": true},
                {"id": 24, "element": "C", "position": {"x": 1.1, "y": -2.4}, "explicit_h": 3, "no_implicit": true},
                {"id": 25, "element": "*", "position": {"x": 0.0, "y": -1.6}, "centroid": [21, 22], "attachment": "multi_center", "no_implicit": true}
            ],
            "bonds": [
                {"a": 1, "b": 2, "order": 1}, {"a": 1, "b": 3, "order": 1},
                {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                {"a": 11, "b": 12, "order": 1}, {"a": 12, "b": 13, "order": 2}, {"a": 13, "b": 14, "order": 1},
                {"a": 14, "b": 15, "order": 2}, {"a": 15, "b": 11, "order": 1},
                {"a": 21, "b": 22, "order": 2}, {"a": 21, "b": 23, "order": 1}, {"a": 22, "b": 24, "order": 1},
                {"a": 1, "b": 25, "order": 5, "display": "dashed"}
            ]
        }"#;
        let re_chiral = parse(&cp_re_template.replace("LIG", "Br")).unwrap();
        let p_re_chiral = re_chiral.predict("1H").unwrap();
        let t_re_chiral = re_chiral.internal_symmetry(&p_re_chiral);
        assert_eq!(
            group_sizes_for(&p_re_chiral, &t_re_chiral, &[21, 22]),
            vec![1, 1],
            "CpRe(Cl)(Br)(cis-2-butene) must untie alkene CHs: {:?}",
            t_re_chiral.shift_groups
        );
        let re_achiral = parse(&cp_re_template.replace("LIG", "Cl")).unwrap();
        let p_re_achiral = re_achiral.predict("1H").unwrap();
        let t_re_achiral = re_achiral.internal_symmetry(&p_re_achiral);
        assert_eq!(
            group_sizes_for(&p_re_achiral, &t_re_achiral, &[21, 22]),
            vec![2],
            "achiral CpRe(Cl)2(cis-2-butene) should tie alkene CHs: {:?}",
            t_re_achiral.shift_groups
        );

        // 2. Rh(cod)Cl(PMe3) (both 2x eta2 and 1x eta4 forms): the alkene trans
        //    to Cl (1,2) and alkene trans to PMe3 (5,6) must NEVER tie together
        //    into a 4-member group, while Rh(cod)Cl(sBuNH2) unties all four CHs.
        let cod_base_atoms = r#"
                {"id": 1, "element": "C", "position": {"x": 0.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
                {"id": 2, "element": "C", "position": {"x": 1.0, "y": 0.0}, "explicit_h": 1, "no_implicit": true},
                {"id": 3, "element": "C", "position": {"x": 2.0, "y": 0.5}, "explicit_h": 2, "no_implicit": true},
                {"id": 4, "element": "C", "position": {"x": 2.0, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
                {"id": 5, "element": "C", "position": {"x": 1.0, "y": 2.0}, "explicit_h": 1, "no_implicit": true},
                {"id": 6, "element": "C", "position": {"x": 0.0, "y": 2.0}, "explicit_h": 1, "no_implicit": true},
                {"id": 7, "element": "C", "position": {"x": -1.0, "y": 1.5}, "explicit_h": 2, "no_implicit": true},
                {"id": 8, "element": "C", "position": {"x": -1.0, "y": 0.5}, "explicit_h": 2, "no_implicit": true},
                {"id": 10, "element": "Rh", "position": {"x": 0.5, "y": 1.0}, "no_implicit": true},
                {"id": 11, "element": "Cl", "position": {"x": 0.5, "y": -1.2}, "no_implicit": true}
        "#;
        let cod_base_bonds = r#"
                {"a": 1, "b": 2, "order": 2}, {"a": 2, "b": 3, "order": 1}, {"a": 3, "b": 4, "order": 1},
                {"a": 4, "b": 5, "order": 1}, {"a": 5, "b": 6, "order": 2}, {"a": 6, "b": 7, "order": 1},
                {"a": 7, "b": 8, "order": 1}, {"a": 8, "b": 1, "order": 1},
                {"a": 10, "b": 11, "order": 1}
        "#;
        let pme3_atoms = r#"
                {"id": 12, "element": "P", "position": {"x": 0.5, "y": 3.2}, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": -0.4, "y": 4.0}, "explicit_h": 3, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": 0.5, "y": 4.3}, "explicit_h": 3, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": 1.4, "y": 4.0}, "explicit_h": 3, "no_implicit": true}
        "#;
        let pme3_bonds = r#"
                {"a": 12, "b": 10, "order": 5},
                {"a": 12, "b": 13, "order": 1}, {"a": 12, "b": 14, "order": 1}, {"a": 12, "b": 15, "order": 1}
        "#;
        let eta2_anchors_atoms = r#"
                {"id": 9, "element": "*", "position": {"x": 0.5, "y": 0.0}, "centroid": [1, 2], "attachment": "multi_center", "no_implicit": true},
                {"id": 19, "element": "*", "position": {"x": 0.5, "y": 2.0}, "centroid": [5, 6], "attachment": "multi_center", "no_implicit": true}
        "#;
        let eta2_anchors_bonds = r#"
                {"a": 9, "b": 10, "order": 5, "display": "dashed"},
                {"a": 19, "b": 10, "order": 5, "display": "dashed"}
        "#;
        let eta4_anchor_atoms = r#"
                {"id": 9, "element": "*", "position": {"x": 0.5, "y": 1.0}, "centroid": [1, 2, 5, 6], "attachment": "multi_center", "no_implicit": true}
        "#;
        let eta4_anchor_bonds = r#"
                {"a": 9, "b": 10, "order": 5, "display": "dashed"}
        "#;
        for (label, a_atoms, a_bonds) in [
            ("2x-eta2", eta2_anchors_atoms, eta2_anchors_bonds),
            ("1x-eta4", eta4_anchor_atoms, eta4_anchor_bonds),
        ] {
            let rh_cod = parse(&format!(
                r#"{{"version": 10, "atoms": [{cod_base_atoms}, {a_atoms}, {pme3_atoms}], "bonds": [{cod_base_bonds}, {a_bonds}, {pme3_bonds}]}}"#
            ))
            .unwrap();
            let p_cod = rh_cod.predict("1H").unwrap();
            let t_cod = rh_cod.internal_symmetry(&p_cod);
            assert_eq!(
                group_sizes_for(&p_cod, &t_cod, &[1, 2, 5, 6]),
                vec![2, 2],
                "Rh(cod)Cl(PMe3) ({label}) must keep the two alkenes distinct (2+2, not 4): {:?}",
                t_cod.shift_groups
            );
        }
        // Remote stereocenter: Rh(cod)Cl(sBuNH2) unties all four COD alkene CHs.
        let sbu_atoms = r#"
                {"id": 12, "element": "N", "position": {"x": 0.5, "y": 3.2}, "explicit_h": 2, "no_implicit": true},
                {"id": 13, "element": "C", "position": {"x": 0.5, "y": 4.2}, "explicit_h": 1, "no_implicit": true},
                {"id": 14, "element": "C", "position": {"x": -0.5, "y": 4.8}, "explicit_h": 3, "no_implicit": true},
                {"id": 15, "element": "C", "position": {"x": 1.5, "y": 4.8}, "explicit_h": 2, "no_implicit": true},
                {"id": 16, "element": "C", "position": {"x": 2.4, "y": 4.2}, "explicit_h": 3, "no_implicit": true}
        "#;
        let sbu_bonds = r#"
                {"a": 12, "b": 10, "order": 5},
                {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 1},
                {"a": 13, "b": 15, "order": 1}, {"a": 15, "b": 16, "order": 1}
        "#;
        let rh_sbu = parse(&format!(
            r#"{{"version": 10, "atoms": [{cod_base_atoms}, {eta2_anchors_atoms}, {sbu_atoms}], "bonds": [{cod_base_bonds}, {eta2_anchors_bonds}, {sbu_bonds}]}}"#
        ))
        .unwrap();
        let p_rh_sbu = rh_sbu.predict("1H").unwrap();
        let t_rh_sbu = rh_sbu.internal_symmetry(&p_rh_sbu);
        assert_eq!(
            group_sizes_for(&p_rh_sbu, &t_rh_sbu, &[1, 2, 5, 6]),
            vec![1, 1, 1, 1],
            "Rh(cod)Cl(sBuNH2) must untie all four COD alkene CHs: {:?}",
            t_rh_sbu.shift_groups
        );

        // 3. Remote stereocenter on planar d8 Pt: PtCl2(sBuNH2)(cis-2-butene) unties alkene CHs.
        let pt_sbu = parse(
            r#"{
                "version": 10,
                "atoms": [
                    {"id": 1, "element": "Pt", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                    {"id": 2, "element": "Cl", "position": {"x": -1.2, "y": 0.0}, "no_implicit": true},
                    {"id": 3, "element": "Cl", "position": {"x": 1.2, "y": 0.0}, "no_implicit": true},
                    {"id": 12, "element": "N", "position": {"x": 0.0, "y": 1.4}, "explicit_h": 2, "no_implicit": true},
                    {"id": 13, "element": "C", "position": {"x": 0.0, "y": 2.4}, "explicit_h": 1, "no_implicit": true},
                    {"id": 14, "element": "C", "position": {"x": -1.0, "y": 3.0}, "explicit_h": 3, "no_implicit": true},
                    {"id": 15, "element": "C", "position": {"x": 1.0, "y": 3.0}, "explicit_h": 2, "no_implicit": true},
                    {"id": 16, "element": "C", "position": {"x": 2.0, "y": 2.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 21, "element": "C", "position": {"x": -0.5, "y": -1.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 22, "element": "C", "position": {"x": 0.5, "y": -1.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 23, "element": "C", "position": {"x": -1.1, "y": -2.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 24, "element": "C", "position": {"x": 1.1, "y": -2.4}, "explicit_h": 3, "no_implicit": true},
                    {"id": 25, "element": "*", "position": {"x": 0.0, "y": -1.6}, "centroid": [21, 22], "attachment": "multi_center", "no_implicit": true}
                ],
                "bonds": [
                    {"a": 1, "b": 2, "order": 1}, {"a": 1, "b": 3, "order": 1},
                    {"a": 12, "b": 1, "order": 5}, {"a": 12, "b": 13, "order": 1},
                    {"a": 13, "b": 14, "order": 1}, {"a": 13, "b": 15, "order": 1}, {"a": 15, "b": 16, "order": 1},
                    {"a": 21, "b": 22, "order": 2}, {"a": 21, "b": 23, "order": 1}, {"a": 22, "b": 24, "order": 1},
                    {"a": 1, "b": 25, "order": 5, "display": "dashed"}
                ]
            }"#,
        )
        .unwrap();
        let p_pt_sbu = pt_sbu.predict("1H").unwrap();
        let t_pt_sbu = pt_sbu.internal_symmetry(&p_pt_sbu);
        assert_eq!(
            group_sizes_for(&p_pt_sbu, &t_pt_sbu, &[21, 22]),
            vec![1, 1],
            "PtCl2(sBuNH2)(cis-2-butene) must untie alkene CHs: {:?}",
            t_pt_sbu.shift_groups
        );

        // 4. (MeCp)Mn(CO)2(2-butene): trans-2-butene and unknown-geometry 2-butene
        //    must untie MeCp ring CHs (12..=15), whereas cis-2-butene keeps them tied.
        let mn_butene = |y24: f64| {
            format!(
                r#"{{
                "version": 10,
                "atoms": [
                    {{"id": 1, "element": "Mn", "position": {{"x": 0.0, "y": 0.0}}, "no_implicit": true}},
                    {{"id": 2, "element": "C", "charge": -1, "position": {{"x": 1.0, "y": 0.8}}, "explicit_h": 0, "no_implicit": true}},
                    {{"id": 3, "element": "O", "charge": 1, "position": {{"x": 1.8, "y": 1.4}}, "no_implicit": true}},
                    {{"id": 4, "element": "C", "charge": -1, "position": {{"x": 1.0, "y": -0.8}}, "explicit_h": 0, "no_implicit": true}},
                    {{"id": 5, "element": "O", "charge": 1, "position": {{"x": 1.8, "y": -1.4}}, "no_implicit": true}},
                    {{"id": 11, "element": "C", "position": {{"x": -1.5, "y": 0.0}}, "explicit_h": 0, "no_implicit": true}},
                    {{"id": 12, "element": "C", "position": {{"x": -1.8, "y": 0.9}}, "explicit_h": 1, "no_implicit": true}},
                    {{"id": 13, "element": "C", "position": {{"x": -2.7, "y": 0.6}}, "charge": -1, "explicit_h": 1, "no_implicit": true}},
                    {{"id": 14, "element": "C", "position": {{"x": -2.7, "y": -0.6}}, "explicit_h": 1, "no_implicit": true}},
                    {{"id": 15, "element": "C", "position": {{"x": -1.8, "y": -0.9}}, "explicit_h": 1, "no_implicit": true}},
                    {{"id": 16, "element": "*", "position": {{"x": -2.1, "y": 0.0}}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true}},
                    {{"id": 17, "element": "C", "position": {{"x": -0.8, "y": 0.7}}, "explicit_h": 3, "no_implicit": true}},
                    {{"id": 21, "element": "C", "position": {{"x": -0.5, "y": -1.8}}, "explicit_h": 1, "no_implicit": true}},
                    {{"id": 22, "element": "C", "position": {{"x": 0.5, "y": -1.8}}, "explicit_h": 1, "no_implicit": true}},
                    {{"id": 23, "element": "C", "position": {{"x": -1.1, "y": -2.6}}, "explicit_h": 3, "no_implicit": true}},
                    {{"id": 24, "element": "C", "position": {{"x": 1.1, "y": {y24}}}, "explicit_h": 3, "no_implicit": true}},
                    {{"id": 25, "element": "*", "position": {{"x": 0.0, "y": -1.8}}, "centroid": [21, 22], "attachment": "multi_center", "no_implicit": true}}
                ],
                "bonds": [
                    {{"a": 2, "b": 1, "order": 5}}, {{"a": 2, "b": 3, "order": 3}},
                    {{"a": 4, "b": 1, "order": 5}}, {{"a": 4, "b": 5, "order": 3}},
                    {{"a": 1, "b": 16, "order": 5, "display": "dashed"}},
                    {{"a": 11, "b": 12, "order": 2}}, {{"a": 12, "b": 13, "order": 1}}, {{"a": 13, "b": 14, "order": 1}},
                    {{"a": 14, "b": 15, "order": 2}}, {{"a": 15, "b": 11, "order": 1}},
                    {{"a": 11, "b": 17, "order": 1}},
                    {{"a": 21, "b": 22, "order": 2}}, {{"a": 21, "b": 23, "order": 1}}, {{"a": 22, "b": 24, "order": 1}},
                    {{"a": 1, "b": 25, "order": 5, "display": "dashed"}}
                ]
            }}"#
            )
        };
        let mn_trans = parse(&mn_butene(-1.0)).unwrap();
        let p_mn_trans = mn_trans.predict("1H").unwrap();
        let t_mn_trans = mn_trans.internal_symmetry(&p_mn_trans);
        assert_eq!(
            group_sizes_for(&p_mn_trans, &t_mn_trans, &[12, 13, 14, 15]),
            vec![1, 1, 1, 1],
            "(MeCp)Mn(CO)2(trans-2-butene) must untie MeCp CHs: {:?}",
            t_mn_trans.shift_groups
        );
        let mn_cis = parse(&mn_butene(-2.6)).unwrap();
        let p_mn_cis = mn_cis.predict("1H").unwrap();
        let t_mn_cis = mn_cis.internal_symmetry(&p_mn_cis);
        assert_eq!(
            group_sizes_for(&p_mn_cis, &t_mn_cis, &[12, 13, 14, 15]),
            vec![2, 2],
            "(MeCp)Mn(CO)2(cis-2-butene) should keep MeCp mirror ties: {:?}",
            t_mn_cis.shift_groups
        );
        let mut mn_unknown = mn_cis.clone();
        mn_unknown.auto_layout = true;
        let p_mn_unk = mn_unknown.predict("1H").unwrap();
        let t_mn_unk = mn_unknown.internal_symmetry(&p_mn_unk);
        assert_eq!(
            group_sizes_for(&p_mn_unk, &t_mn_unk, &[12, 13, 14, 15]),
            vec![1, 1, 1, 1],
            "unknown-stereo 2-butene must not assume cis: {:?}",
            t_mn_unk.shift_groups
        );

        // 5. Planar d8 exclusion in metal_is_chiral_center: FcPF2–Pt(Cl)(Br)(I)
        //    has a square-planar 4-coord Pt center and keeps ferrocenyl Cp ties.
        let fc_pt = parse(
            r#"{
                "version": 10,
                "atoms": [
                    {"id": 1, "element": "Fe", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                    {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                    {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                    {"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 23, "element": "C", "position": {"x": 2.7, "y": 0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 24, "element": "C", "position": {"x": 2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 25, "element": "C", "position": {"x": 1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 26, "element": "*", "position": {"x": 2.1, "y": 0.0}, "centroid": [21, 22, 23, 24, 25], "attachment": "multi_center", "no_implicit": true},
                    {"id": 31, "element": "P", "position": {"x": -0.6, "y": 1.5}, "no_implicit": true},
                    {"id": 32, "element": "F", "position": {"x": -1.4, "y": 2.1}, "no_implicit": true},
                    {"id": 33, "element": "F", "position": {"x": 0.2, "y": 2.1}, "no_implicit": true},
                    {"id": 40, "element": "Pt", "position": {"x": -0.6, "y": 3.2}, "no_implicit": true},
                    {"id": 41, "element": "Cl", "position": {"x": -1.8, "y": 3.2}, "no_implicit": true},
                    {"id": 42, "element": "Br", "position": {"x": 0.6, "y": 3.2}, "no_implicit": true},
                    {"id": 43, "element": "I", "position": {"x": -0.6, "y": 4.4}, "no_implicit": true}
                ],
                "bonds": [
                    {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                    {"a": 1, "b": 26, "order": 5, "display": "dashed"},
                    {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 1},
                    {"a": 14, "b": 15, "order": 2}, {"a": 15, "b": 11, "order": 1},
                    {"a": 21, "b": 22, "order": 1}, {"a": 22, "b": 23, "order": 2}, {"a": 23, "b": 24, "order": 1},
                    {"a": 24, "b": 25, "order": 2}, {"a": 25, "b": 21, "order": 1},
                    {"a": 11, "b": 31, "order": 1}, {"a": 31, "b": 32, "order": 1}, {"a": 31, "b": 33, "order": 1},
                    {"a": 31, "b": 40, "order": 5},
                    {"a": 40, "b": 41, "order": 1}, {"a": 40, "b": 42, "order": 1}, {"a": 40, "b": 43, "order": 1}
                ]
            }"#,
        )
        .unwrap();
        let p_fc_pt = fc_pt.predict("1H").unwrap();
        let t_fc_pt = fc_pt.internal_symmetry(&p_fc_pt);
        assert_eq!(
            group_sizes_for(&p_fc_pt, &t_fc_pt, &[12, 13, 14, 15]),
            vec![2, 2],
            "square-planar Pt(Cl)(Br)(I) is achiral and should keep ferrocenyl Cp ties: {:?}",
            t_fc_pt.shift_groups
        );

        // 6. Flat fused biaryl (9-fluorenylferrocene) is NOT axially chiral and keeps Cp ties.
        let fc_flu = parse(
            r#"{
                "version": 10,
                "atoms": [
                    {"id": 1, "element": "Fe", "position": {"x": 0.0, "y": 0.0}, "no_implicit": true},
                    {"id": 11, "element": "C", "position": {"x": -1.5, "y": 0.0}, "explicit_h": 0, "no_implicit": true},
                    {"id": 12, "element": "C", "position": {"x": -1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 13, "element": "C", "position": {"x": -2.7, "y": 0.6}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 14, "element": "C", "position": {"x": -2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 15, "element": "C", "position": {"x": -1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 16, "element": "*", "position": {"x": -2.1, "y": 0.0}, "centroid": [11, 12, 13, 14, 15], "attachment": "multi_center", "no_implicit": true},
                    {"id": 21, "element": "C", "position": {"x": 1.5, "y": 0.0}, "charge": -1, "explicit_h": 1, "no_implicit": true},
                    {"id": 22, "element": "C", "position": {"x": 1.8, "y": 0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 23, "element": "C", "position": {"x": 2.7, "y": 0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 24, "element": "C", "position": {"x": 2.7, "y": -0.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 25, "element": "C", "position": {"x": 1.8, "y": -0.9}, "explicit_h": 1, "no_implicit": true},
                    {"id": 26, "element": "*", "position": {"x": 2.1, "y": 0.0}, "centroid": [21, 22, 23, 24, 25], "attachment": "multi_center", "no_implicit": true},
                    {"id": 30, "element": "C", "position": {"x": -0.5, "y": 1.5}, "explicit_h": 1, "no_implicit": true},
                    {"id": 31, "element": "C", "position": {"x": -1.4, "y": 2.2}, "explicit_h": 0, "no_implicit": true},
                    {"id": 32, "element": "C", "position": {"x": -1.0, "y": 3.4}, "explicit_h": 0, "no_implicit": true},
                    {"id": 33, "element": "C", "position": {"x": -1.8, "y": 4.2}, "explicit_h": 1, "no_implicit": true},
                    {"id": 34, "element": "C", "position": {"x": -3.0, "y": 3.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 35, "element": "C", "position": {"x": -3.4, "y": 2.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 36, "element": "C", "position": {"x": -2.6, "y": 1.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 41, "element": "C", "position": {"x": 0.4, "y": 2.2}, "explicit_h": 0, "no_implicit": true},
                    {"id": 42, "element": "C", "position": {"x": 0.0, "y": 3.4}, "explicit_h": 0, "no_implicit": true},
                    {"id": 43, "element": "C", "position": {"x": 0.8, "y": 4.2}, "explicit_h": 1, "no_implicit": true},
                    {"id": 44, "element": "C", "position": {"x": 2.0, "y": 3.8}, "explicit_h": 1, "no_implicit": true},
                    {"id": 45, "element": "C", "position": {"x": 2.4, "y": 2.6}, "explicit_h": 1, "no_implicit": true},
                    {"id": 46, "element": "C", "position": {"x": 1.6, "y": 1.8}, "explicit_h": 1, "no_implicit": true}
                ],
                "bonds": [
                    {"a": 1, "b": 16, "order": 5, "display": "dashed"},
                    {"a": 1, "b": 26, "order": 5, "display": "dashed"},
                    {"a": 11, "b": 12, "order": 2}, {"a": 12, "b": 13, "order": 1}, {"a": 13, "b": 14, "order": 1},
                    {"a": 14, "b": 15, "order": 2}, {"a": 15, "b": 11, "order": 1},
                    {"a": 21, "b": 22, "order": 1}, {"a": 22, "b": 23, "order": 2}, {"a": 23, "b": 24, "order": 1},
                    {"a": 24, "b": 25, "order": 2}, {"a": 25, "b": 21, "order": 1},
                    {"a": 11, "b": 30, "order": 1}, {"a": 30, "b": 31, "order": 1}, {"a": 30, "b": 41, "order": 1},
                    {"a": 32, "b": 42, "order": 1},
                    {"a": 31, "b": 32, "order": 2}, {"a": 32, "b": 33, "order": 1}, {"a": 33, "b": 34, "order": 2},
                    {"a": 34, "b": 35, "order": 1}, {"a": 35, "b": 36, "order": 2}, {"a": 36, "b": 31, "order": 1},
                    {"a": 41, "b": 42, "order": 2}, {"a": 42, "b": 43, "order": 1}, {"a": 43, "b": 44, "order": 2},
                    {"a": 44, "b": 45, "order": 1}, {"a": 45, "b": 46, "order": 2}, {"a": 46, "b": 41, "order": 1}
                ]
            }"#,
        )
        .unwrap();
        let p_fc_flu = fc_flu.predict("1H").unwrap();
        let t_fc_flu = fc_flu.internal_symmetry(&p_fc_flu);
        assert_eq!(
            group_sizes_for(&p_fc_flu, &t_fc_flu, &[12, 13, 14, 15]),
            vec![2, 2],
            "flat fused 9-fluorenylferrocene should keep Cp mirror ties: {:?}",
            t_fc_flu.shift_groups
        );
    }
}
