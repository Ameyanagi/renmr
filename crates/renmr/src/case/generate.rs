//! Connected valence graphs. Build a spanning tree one leaf at a time,
//! then optionally spend the remaining unsaturation on one ring closure.
use super::Result;
use std::collections::{BTreeMap, BTreeSet};

const N: usize = 9;
const SYMBOL: [char; 3] = ['C', 'N', 'O'];
const VALENCE: [u8; 3] = [4, 3, 2];
const BOND: [&str; 4] = ["", "", "=", "#"];
const LIMIT: usize = 20_000;

#[derive(Clone, Copy, Default)]
struct Tree {
    element: [usize; N],
    free: [u8; N],
    bond: [[u8; N]; N],
    left: [u8; 3],
    unsaturation: u8,
}

impl Tree {
    // Parentheses and sorted subtrees form an unambiguous rooted tree key.
    // When cutting a cycle, annotate the two endpoints with a ring number.
    fn branch(&self, i: usize, parent: usize, end: usize, closure: u8) -> String {
        let mut children = vec![];
        for (j, &order) in self.bond[i].iter().enumerate() {
            if j != parent && order != 0 {
                let mut child = BOND[order as usize].to_owned();
                child.push_str(&self.branch(j, i, end, closure));
                children.push(child);
            }
        }
        children.sort_unstable();
        let mut key = SYMBOL[self.element[i]].to_string();
        if end != N {
            if parent == N {
                key.push_str(BOND[closure as usize]);
                key.push('1');
            } else if i == end {
                key.push('1');
            }
        }
        let last = children.pop();
        for child in children {
            key.push('(');
            key.push_str(&child);
            key.push(')');
        }
        if let Some(child) = last {
            key.push_str(&child);
        }
        key
    }

    fn path(
        &self,
        i: usize,
        parent: usize,
        target: usize,
        edges: &mut Vec<(usize, usize)>,
    ) -> bool {
        if i == target {
            return true;
        }
        for (j, &order) in self.bond[i].iter().enumerate() {
            if j != parent && order > 0 && self.path(j, i, target, edges) {
                edges.push((i, j));
                return true;
            }
        }
        false
    }

    fn ring(mut self, a: usize, b: usize) -> String {
        // Try every cut in both directions so the key is invariant to
        // which spanning tree and atom insertion order produced the cycle.
        let mut edges = vec![(a, b)];
        self.path(a, N, b, &mut edges);
        self.bond[a][b] = self.unsaturation;
        self.bond[b][a] = self.unsaturation;
        let mut best = String::new();
        for (i, j) in edges {
            let order = self.bond[i][j];
            self.bond[i][j] = 0;
            self.bond[j][i] = 0;
            for (u, v) in [(i, j), (j, i)] {
                let key = self.branch(u, N, v, order);
                if best.is_empty() || key < best {
                    best = key;
                }
            }
            self.bond[i][j] = order;
            self.bond[j][i] = order;
        }
        best
    }
}

pub(super) fn generate(formula: &str) -> Result<(BTreeSet<String>, bool)> {
    let mut counts = [0u8; 4];
    let mut input = formula.trim().chars().peekable();
    while let Some(c) = input.next() {
        let k = match c {
            'C' => 0,
            'N' => 1,
            'O' => 2,
            'H' => 3,
            _ => return Err("Use a neutral C/H/N/O formula such as C3H6O".into()),
        };
        let digits: String = std::iter::from_fn(|| input.next_if(char::is_ascii_digit)).collect();
        counts[k] = if digits.is_empty() {
            1u8
        } else {
            digits.parse().map_err(|_| "Invalid atom count")?
        }
        .checked_add(counts[k])
        .ok_or("Excessive atom count")?;
        if digits.starts_with('0') {
            return Err("Atom counts must start with 1–9".into());
        }
    }
    let size: usize = counts[..3].iter().map(|&n| n as usize).sum();
    if counts[0] == 0 || size > N {
        return Err(format!(
            "Generation requires carbon and at most {N} heavy atoms"
        ));
    }
    let deficit = 2 + 2 * counts[0] as i16 + counts[1] as i16 - counts[3] as i16;
    if deficit < 0 || deficit % 2 != 0 {
        return Err("Impossible hydrogen count for a neutral closed-shell molecule".into());
    }
    let mut seed = Tree {
        left: [counts[0], counts[1], counts[2]],
        unsaturation: (deficit / 2) as u8,
        ..Tree::default()
    };
    let root = (0..3)
        .filter(|&i| counts[i] > 0)
        .min_by_key(|&i| counts[i])
        .unwrap();
    seed.element[0] = root;
    seed.free[0] = VALENCE[root];
    seed.left[root] -= 1;
    let mut layer = BTreeMap::from([(SYMBOL[root].to_string(), seed)]);
    let mut truncated = false;
    for j in 1..size {
        let mut next = BTreeMap::new();
        'grow: for tree in layer.into_values() {
            for (k, &valence) in VALENCE.iter().enumerate() {
                if tree.left[k] == 0 {
                    continue;
                }
                for i in 0..j {
                    let max = tree.free[i].min(valence).min(3).min(1 + tree.unsaturation);
                    for order in 1..=max {
                        let mut t = tree;
                        t.left[k] -= 1;
                        t.element[j] = k;
                        t.free[j] = valence - order;
                        t.free[i] -= order;
                        t.bond[i][j] = order;
                        t.bond[j][i] = order;
                        t.unsaturation -= order - 1;
                        if t.unsaturation as usize > 2 * (size - j - 1) + 3 {
                            continue;
                        }
                        let key = (0..=j)
                            .filter(|&v| t.element[v] == root)
                            .map(|v| t.branch(v, N, N, 0))
                            .min()
                            .unwrap();
                        next.insert(key, t);
                        if next.len() == LIMIT {
                            truncated = true;
                            break 'grow;
                        }
                    }
                }
            }
        }
        layer = next;
    }
    let mut output = BTreeSet::new();
    for (key, t) in layer {
        if t.unsaturation == 0 {
            output.insert(key);
        } else {
            for i in 0..size {
                for j in 0..i {
                    if t.bond[i][j] == 0 && t.free[i].min(t.free[j]) >= t.unsaturation {
                        output.insert(t.ring(i, j));
                        if output.len() == LIMIT {
                            return Ok((output, true));
                        }
                    }
                }
            }
        }
        if output.len() == LIMIT {
            return Ok((output, true));
        }
    }
    if output.is_empty() {
        return Err(
            "No connected graph found within the bounded acyclic and single-ring search".into(),
        );
    }
    Ok((output, truncated))
}
