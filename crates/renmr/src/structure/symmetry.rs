//! Constitutional symmetry of the drawing. Equivalent proton groups in
//! separate, mutually uncoupled spin systems give one signal. They are pooled
//! into one system with a copy count when a graph automorphism exchanges them
//! and can act as a symmetry of the time-averaged structure. Without stereo
//! labels the exchanged halves are assumed to have matching configurations.
use super::*;
use crate::spin::System;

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

    // Can this atom stay in place while the mapping permutes its neighbors?
    // None while a neighbor needed for the decision is still unmapped.
    fn pivot(&self, sk: &Skeleton, map: &[usize], c: usize) -> Option<bool> {
        const UNSET: usize = usize::MAX;
        if map[c] != c || is_metal(&self.atoms[c].element) {
            return Some(true);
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
            return Some(h >= 2 || (heavy.len() - cycles).is_multiple_of(2));
        }
        // A planar, bent or inverting center exchanges two neighbors by turning
        // about the bond to the fixed one. That needs a freely rotating single
        // bond to a saturated atom, a terminal atom, or a far end turning too.
        for &(x, order) in heavy.iter().filter(|&&(x, _)| map[x] == x) {
            let far = &sk.adj[x];
            if is_metal(&self.atoms[x].element)
                || far.len() == 1
                || (order == 1 && !sk.haptic[x] && far.iter().all(|&(_, o)| o == 1))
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
            // Haptic groups must map onto haptic groups of the image endpoint.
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
                .chain(sk.adj[u].iter().map(|&(w, _)| w))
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
}
