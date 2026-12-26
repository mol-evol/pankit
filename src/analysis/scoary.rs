//! Scoary's pairwise comparisons test (Brynildsrud et al. 2016), written from its description.
//!
//! The test asks how many pairs of genomes can be picked on the tree, no two pairs sharing a branch on
//! the paths between their members, such that the two genomes of a pair differ in both the family and
//! the trait (Maddison 2000; Read & Nee 1995). A pair supports the association when the genome with the
//! family is the one with the trait, and opposes it otherwise. Among the ways of picking the greatest
//! number of pairs, the one with most supporting pairs gives the best p-value and the one with most
//! opposing pairs the worst, each from a two-sided binomial test against an even split.
use crate::tree::Tree;

/// What the pairs of one family say.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pairs {
    pub most: usize,
    pub supporting: usize,
    pub opposing: usize,
    pub best_p: f64,
    pub worst_p: f64,
}

/// The greatest number of pairs with a path free to the node, and of one kind among them.
type Count = Option<(u32, u32)>;

fn add(a: Count, b: Count) -> Count {
    a.zip(b).map(|(a, b)| (a.0 + b.0, a.1 + b.1))
}

/// A genome's kind: bit 0 the family, bit 1 the trait. Kind 4 below stands for no free path.
const KINDS: usize = 4;

fn most_pairs(tree: &Tree, kind: &[usize], counted: [bool; 2]) -> (u32, u32) {
    let any = |v: &[Count; 5]| v.iter().copied().flatten().max();
    let mut at: Vec<[Count; 5]> = vec![[None; 5]; tree.nodes.len()];
    let mut tip = tree.tips().count();
    for node in (0..tree.nodes.len()).rev() {
        if tree.is_tip(node) {
            tip -= 1;
            at[node][kind[tip]] = Some((0, 0));
            at[node][KINDS] = Some((0, 0));
            continue;
        }
        let children = &tree.nodes[node].children;
        let mut so_far = at[children[0]];
        for &child in &children[1..] {
            let (left, right) = (so_far, at[child]);
            let mut next = [None; 5];
            // A free path of one kind comes up from one side; the other side keeps what it has.
            for k in 0..KINDS {
                next[k] = add(left[k], any(&right)).max(add(right[k], any(&left)));
            }
            // Or a genome from each side makes a pair here: both the family and the trait differ.
            let pair = |a: usize, b: usize, supports: bool| {
                add(add(left[a], right[b]), Some((1, counted[supports as usize] as u32)))
            };
            next[KINDS] = [
                add(any(&left), any(&right)),
                pair(3, 0, true),
                pair(0, 3, true),
                pair(1, 2, false),
                pair(2, 1, false),
            ]
            .into_iter()
            .max()
            .flatten();
            so_far = next;
        }
        at[node] = so_far;
    }
    // At the root, Scoary reports the most pairs and, separately, the most of the kind counted over every
    // way of ending there, which need not be a way with the most pairs. Its numbers are followed here.
    let most = at[0].iter().flatten().map(|c| c.0).max().unwrap_or(0);
    (most, at[0].iter().flatten().map(|c| c.1).max().unwrap_or(0))
}

/// The chance of a split at least as uneven as `k` of `n`, when either side is as likely.
pub fn even_split(k: usize, n: usize) -> f64 {
    let mut chance = vec![0.5f64.powi(n as i32); n + 1];
    for i in 1..=n {
        chance[i] = chance[i - 1] * (n - i + 1) as f64 / i as f64;
    }
    let seen = chance[k] * (1.0 + 1e-7);
    chance.iter().filter(|c| **c <= seen).sum::<f64>().min(1.0)
}

/// The genomes are in the order of the tree's tips.
pub fn pairwise(tree: &Tree, family: impl Fn(usize) -> bool, has_trait: impl Fn(usize) -> bool) -> Pairs {
    let kind: Vec<usize> =
        (0..tree.tips().count()).map(|g| family(g) as usize | (has_trait(g) as usize) << 1).collect();
    let (most, supporting) = most_pairs(tree, &kind, [false, true]);
    let (_, opposing) = most_pairs(tree, &kind, [true, false]);
    let (most, supporting, opposing) = (most as usize, supporting as usize, opposing as usize);
    Pairs {
        most,
        supporting,
        opposing,
        // Whichever way the association runs, the pairs for it give the best p and those against the worst.
        best_p: even_split(supporting.max(opposing), most),
        worst_p: even_split(if supporting >= opposing { most - opposing } else { most - supporting }, most),
    }
}
