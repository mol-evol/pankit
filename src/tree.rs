//! Phylogenies.
use crate::Result;
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Node {
    /// A genome at the tips; often a support value inside the tree.
    pub name: String,
    pub length: Option<f64>,
    pub parent: Option<usize>,
    pub children: Vec<usize>,
}

/// Node 0 is the root and every parent comes before its children, so a loop over the
/// nodes runs from root to tips, and a loop backwards runs from tips to root.
#[derive(Clone, Debug, PartialEq)]
pub struct Tree {
    pub nodes: Vec<Node>,
}

impl Tree {
    /// Puts nodes that are linked in any order into the order described above.
    pub fn from_nodes(nodes: Vec<Node>, root: usize) -> Self {
        let mut out: Vec<Node> = Vec::with_capacity(nodes.len());
        let mut stack = vec![(root, None)];
        while let Some((old, parent)) = stack.pop() {
            let new = out.len();
            let node = &nodes[old];
            out.push(Node { name: node.name.clone(), length: node.length, parent, children: vec![] });
            if let Some(p) = parent {
                out[p].children.push(new)
            }
            stack.extend(node.children.iter().rev().map(|&c| (c, Some(new))));
        }
        out[0].length = None;
        Self { nodes: out }
    }

    pub fn is_tip(&self, node: usize) -> bool {
        self.nodes[node].children.is_empty()
    }
    pub fn tips(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.nodes.len()).filter(|&n| self.is_tip(n))
    }
    pub fn tip_names(&self) -> Vec<&str> {
        self.tips().map(|t| self.nodes[t].name.as_str()).collect()
    }
    pub fn has_lengths(&self) -> bool {
        self.nodes.iter().any(|n| n.length.is_some_and(|l| l > 0.0))
    }

    /// How many tips sit below each node.
    pub fn tips_below(&self) -> Vec<usize> {
        let mut below: Vec<usize> = (0..self.nodes.len()).map(|n| self.is_tip(n) as usize).collect();
        for n in (1..self.nodes.len()).rev() {
            below[self.nodes[n].parent.unwrap()] += below[n]
        }
        below
    }

    /// The same tree with the smaller branches of each split first, which is easier to read.
    pub fn ladderized(&self) -> Self {
        let below = self.tips_below();
        let mut nodes = self.nodes.clone();
        for n in &mut nodes {
            n.children.sort_by_key(|&c| below[c])
        }
        Self::from_nodes(nodes, 0)
    }

    /// Drops tips, and joins the branches either side of any node left with one child.
    pub fn keep_tips(&self, keep: impl Fn(&str) -> bool) -> Result<Tree> {
        let mut nodes = self.nodes.clone();
        let mut kept: Vec<bool> = (0..nodes.len()).map(|n| self.is_tip(n) && keep(&nodes[n].name)).collect();
        for n in (0..nodes.len()).rev().filter(|&n| !self.is_tip(n)) {
            nodes[n].children.retain(|&c| kept[c]);
            kept[n] = !nodes[n].children.is_empty();
            if let [only] = nodes[n].children[..] {
                let length = [nodes[n].length, nodes[only].length].into_iter().flatten().reduce(|a, b| a + b);
                nodes[n] = Node { length, ..nodes[only].clone() };
            }
        }
        let tree = Self::from_nodes(nodes, 0);
        if tree.nodes.len() < 3 {
            return Err("Fewer than two genomes are left in the tree.".into());
        }
        Ok(tree)
    }

    pub fn parse(newick: &str) -> Result<Tree> {
        let bad = |what: &str| Err(format!("This isn't a tree in Newick format: {what}."));
        let mut nodes: Vec<Node> = vec![];
        let (mut open, mut last): (Option<usize>, Option<usize>) = (None, None);
        let mut text = newick.trim().chars().peekable();
        let (mut ended, mut labelled) = (false, false);
        while let Some(c) = text.next() {
            match c {
                _ if ended => break,
                c if c.is_whitespace() => {}
                '[' => while text.next_if(|&c| c != ']').is_some() {},
                ']' => {}
                '(' if last.is_none() => {
                    nodes.push(Node { parent: open, ..Node::default() });
                    open = Some(nodes.len() - 1)
                }
                ',' | ')' if open.is_some() => {
                    if last.is_none() {
                        return bad("a tip has no name");
                    }
                    last = None;
                    labelled = false;
                    if c == ')' {
                        last = open;
                        open = nodes[open.unwrap()].parent
                    }
                }
                ':' if last.is_some() => {
                    let number: String =
                        std::iter::from_fn(|| text.next_if(|c| !"(),;[".contains(*c))).collect();
                    let length = number.trim().parse().map_err(|_| {
                        format!(
                            "This isn't a tree in Newick format: {} isn't a branch length.",
                            number.trim()
                        )
                    })?;
                    nodes[last.unwrap()].length = Some(length);
                }
                ';' if open.is_none() && last.is_some() => ended = true,
                c if !"(),:;".contains(c) && !labelled => {
                    let name = if c == '\'' {
                        quoted(&mut text)
                    } else {
                        std::iter::once(c)
                            .chain(std::iter::from_fn(|| {
                                text.next_if(|c| !"(),:;[".contains(*c) && !c.is_whitespace())
                            }))
                            .collect()
                    };
                    if last.is_none() {
                        nodes.push(Node { parent: open, ..Node::default() });
                        last = Some(nodes.len() - 1)
                    }
                    nodes[last.unwrap()].name = name;
                    labelled = true;
                }
                c => return bad(&format!("there is a {c} out of place")),
            }
        }
        if !ended {
            return bad("it stops before the closing semicolon");
        }
        for n in 1..nodes.len() {
            if let Some(p) = nodes[n].parent {
                nodes[p].children.push(n)
            } else {
                return bad("it has two roots");
            }
        }
        if nodes.len() < 3 {
            return bad("it has no branches");
        }
        Ok(Self::from_nodes(nodes, 0))
    }

    pub fn newick(&self) -> String {
        fn write(tree: &Tree, n: usize, out: &mut String) {
            let node = &tree.nodes[n];
            for (i, &c) in node.children.iter().enumerate() {
                out.push(if i == 0 { '(' } else { ',' });
                write(tree, c, out);
            }
            if !node.children.is_empty() {
                out.push(')')
            }
            if node.name.chars().any(|c| "()[]:;,' \t".contains(c)) {
                *out += &format!("'{}'", node.name.replace('\'', "''"))
            } else {
                *out += &node.name
            }
            if let Some(l) = node.length {
                *out += &format!(":{l}")
            }
        }
        let mut out = String::new();
        write(self, 0, &mut out);
        out + ";"
    }

    /// The grouping of tips that each branch makes, written the same way whichever side the root is on.
    /// Groupings that every tree has, of one tip or all but one, are left out.
    pub fn groupings(&self, place: &HashMap<&str, usize>) -> HashMap<usize, Vec<u64>> {
        let n = place.len();
        let mut below = vec![vec![0u64; n.div_ceil(64)]; self.nodes.len()];
        for t in self.tips() {
            let i = place[self.nodes[t].name.as_str()];
            below[t][i / 64] |= 1 << (i % 64);
        }
        for c in (1..self.nodes.len()).rev() {
            let (parents, children) = below.split_at_mut(c);
            for (p, w) in parents[self.nodes[c].parent.unwrap()].iter_mut().zip(&children[0]) {
                *p |= w
            }
        }
        let everyone = below[0].clone();
        let sides = below.into_iter().enumerate().filter_map(|(node, mut side)| {
            let size: usize = side.iter().map(|w| w.count_ones() as usize).sum();
            if size < 2 || size + 2 > n {
                return None;
            }
            if side[0] & 1 == 1 {
                for (w, all) in side.iter_mut().zip(&everyone) {
                    *w ^= all
                }
            }
            Some((node, side))
        });
        sides.collect()
    }

    /// Moves the root to halfway along the longest path between two tips.
    pub fn rooted_at_midpoint(&self) -> Self {
        let length = |n: usize| self.nodes[n].length.unwrap_or(0.0).max(0.0);
        // The furthest tip from any tip is one end of the longest path; the furthest from that is the other.
        let away = |from: usize| {
            let mut distance = vec![f64::NAN; self.nodes.len()];
            distance[from] = 0.0;
            let mut stack = vec![from];
            while let Some(n) = stack.pop() {
                let up = self.nodes[n].parent.map(|p| (p, length(n)));
                for (m, l) in self.nodes[n].children.iter().map(|&c| (c, length(c))).chain(up) {
                    if distance[m].is_nan() {
                        distance[m] = distance[n] + l;
                        stack.push(m);
                    }
                }
            }
            distance
        };
        let furthest =
            |d: &[f64]| self.tips().max_by(|&a, &b| d[a].total_cmp(&d[b])).expect("trees have tips");
        let one = furthest(&away(self.tips().next().expect("trees have tips")));
        let from_one = away(one);
        let other = furthest(&from_one);
        let half = from_one[other] / 2.0;
        // Of the two ends, walk up from the one that is further from the root.
        let from_root = away(0);
        let mut below = if from_root[one] >= from_root[other] { one } else { other };
        let mut left = half;
        while self.nodes[below].parent.is_some_and(|p| p != 0) && length(below) < left {
            left -= length(below);
            below = self.nodes[below].parent.unwrap();
        }
        if below == 0 || half <= 0.0 {
            return self.clone();
        }
        self.rooted_above(below, left.min(length(below)))
    }

    /// Puts a new root on the branch above a node, this far up it.
    fn rooted_above(&self, below: usize, up: f64) -> Self {
        let mut nodes = self.nodes.clone();
        let root = nodes.len();
        let mut length = nodes[below].length.map(|l| l - up);
        let mut support = String::new();
        nodes[below].length = Some(up);
        nodes.push(Node { children: vec![below], ..Node::default() });
        // Turn round every branch between here and the old root. Lengths and supports belong to
        // branches, so they move to whichever node is now below each one.
        let (mut child, mut above) = (below, self.nodes[below].parent);
        let mut under = root;
        while let Some(n) = above {
            above = self.nodes[n].parent;
            nodes[n].children.retain(|&c| c != child);
            nodes[under].children.push(n);
            length = std::mem::replace(&mut nodes[n].length, length);
            support = std::mem::replace(&mut nodes[n].name, support);
            (child, under) = (n, n);
        }
        // The old root may be left as a bend in a branch.
        if let [only] = nodes[0].children[..] {
            let joined = [nodes[0].length, nodes[only].length].into_iter().flatten().reduce(|a, b| a + b);
            nodes[0] = Node { length: joined, ..nodes[only].clone() };
        }
        Self::from_nodes(nodes, root)
    }

    /// Turns branches round so the tips run as nearly as possible in this order.
    pub fn in_order_of(&self, names: &[&str]) -> Self {
        let place: HashMap<&str, f64> = names.iter().enumerate().map(|(i, n)| (*n, i as f64)).collect();
        let (mut sum, mut count) = (vec![0.0; self.nodes.len()], vec![0.0; self.nodes.len()]);
        for n in (0..self.nodes.len()).rev() {
            if let Some(p) = place.get(self.nodes[n].name.as_str()).filter(|_| self.is_tip(n)) {
                (sum[n], count[n]) = (*p, 1.0);
            }
            if let Some(p) = self.nodes[n].parent {
                sum[p] += sum[n];
                count[p] += count[n];
            }
        }
        let mut nodes = self.nodes.clone();
        for n in &mut nodes {
            n.children.sort_by(|&a, &b| (sum[a] / count[a]).total_cmp(&(sum[b] / count[b])))
        }
        Self::from_nodes(nodes, 0)
    }
}

/// The rest of a quoted Newick name; two quotes together stand for one.
fn quoted(text: &mut std::iter::Peekable<std::str::Chars>) -> String {
    let mut name = String::new();
    while let Some(c) = text.next() {
        if c == '\'' && text.next_if_eq(&'\'').is_none() {
            break;
        }
        name.push(c);
    }
    name
}

/// Robinson-Foulds comparison of two trees: groupings found in only one of them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rf {
    pub differing: usize,
    pub total: usize,
}

pub fn robinson_foulds(a: &Tree, b: &Tree) -> Result<Rf> {
    let place: HashMap<&str, usize> = a.tip_names().into_iter().enumerate().map(|(i, n)| (n, i)).collect();
    let others: HashSet<&str> = b.tip_names().into_iter().collect();
    if others.len() != place.len() || !others.iter().all(|n| place.contains_key(n)) {
        return Err("The two trees don't have the same genomes.".into());
    }
    let of = |t: &Tree| t.groupings(&place).into_values().collect::<HashSet<_>>();
    let (a, b) = (of(a), of(b));
    Ok(Rf { differing: a.symmetric_difference(&b).count(), total: a.len() + b.len() })
}
