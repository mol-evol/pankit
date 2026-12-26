//! The three association scores of treeWAS (Collins & Didelot 2018), written from the paper.
//!
//! Family and trait are reconstructed at every node of the backbone by parsimony. Score 1 (terminal)
//! compares them at the tips, score 2 (simultaneous) counts branches on which both change, and score 3
//! (subsequent) sums over branches how far the two agree along each. What a score is worth is judged
//! against families simulated on the same tree with as many changes as the real ones have, the changes
//! placed on branches in proportion to their lengths.
use super::random::Random;
use super::*;
use crate::{data::BitMatrix, tree::Tree};
use rayon::prelude::*;

/// Simulated families for each real one.
const TIMES: usize = 10;
/// treeWAS's base level, before correction for the number of families and the three scores.
pub const LEVEL: f64 = 0.01;

/// The state at every node by Fitch parsimony, from the states at the tips, and the number of changes.
/// Where either state will do, a node takes its parent's, and the root is taken as absent.
pub fn states(tree: &Tree, at_tip: impl Fn(usize) -> bool) -> (Vec<bool>, usize) {
    let n = tree.nodes.len();
    let (mut best, mut votes) = (vec![0u8; n], vec![[0u32; 2]; n]);
    for (i, t) in tree.tips().enumerate() {
        best[t] = 1 + at_tip(i) as u8
    }
    for node in (0..n).rev() {
        if !tree.is_tip(node) {
            let [absent, present] = votes[node];
            best[node] = (absent >= present) as u8 | ((present >= absent) as u8) << 1;
        }
        if let Some(p) = tree.nodes[node].parent {
            votes[p][0] += (best[node] & 1) as u32;
            votes[p][1] += (best[node] >> 1) as u32;
        }
    }
    let (mut state, mut changes) = (vec![false; n], 0);
    state[0] = best[0] == 2;
    for node in 1..n {
        let before = state[tree.nodes[node].parent.expect("only the root has no parent")];
        state[node] = if best[node] == 3 { before } else { best[node] == 2 };
        changes += (state[node] != before) as usize;
    }
    (state, changes)
}

/// Terminal, simultaneous and subsequent scores of a trait and a family, from their states at every node.
pub fn scores(tree: &Tree, trait_at: &[bool], family_at: &[bool]) -> [f64; 3] {
    let v = |b: bool| b as u8 as f64;
    let (mut terminal, mut tips, mut simultaneous, mut subsequent) = (0.0, 0.0, 0.0, 0.0);
    for node in 0..tree.nodes.len() {
        let (p, g) = (v(trait_at[node]), v(family_at[node]));
        if tree.is_tip(node) {
            terminal += p * g + (1.0 - p) * (1.0 - g) - (1.0 - p) * g - p * (1.0 - g);
            tips += 1.0;
        }
        if let Some(above) = tree.nodes[node].parent {
            let (pa, ga) = (v(trait_at[above]), v(family_at[above]));
            simultaneous += (pa - p) * (ga - g);
            subsequent += 4.0 / 3.0 * pa * ga + 2.0 / 3.0 * pa * g + 2.0 / 3.0 * p * ga + 4.0 / 3.0 * p * g
                - pa
                - p
                - ga
                - g
                + 1.0;
        }
    }
    [(terminal / tips).abs(), simultaneous.abs(), subsequent.abs()]
}

pub struct TreeWas {
    /// For each family: its three scores, and the share of simulated families that score as high.
    pub scores: Vec<[f64; 3]>,
    pub p: Vec<[f64; 3]>,
    /// The score a family has to beat, for each of the three.
    pub thresholds: [f64; 3],
    /// Whether any of its scores does.
    pub found: Vec<bool>,
}

/// Scores each unit's first family against the trait. The genomes are in the order of the tree's tips.
pub fn treewas(
    tree: &Tree,
    presence: &BitMatrix,
    units: &[Vec<usize>],
    has: &[bool],
    seed: u64,
    job: &Job,
) -> Result<TreeWas> {
    job.step(0, 1)?;
    let (trait_at, _) = states(tree, |g| has[g]);
    let real: Vec<([f64; 3], usize)> = units
        .par_iter()
        .map(|u| {
            let (at, changes) = states(tree, |g| presence.get(u[0], g));
            (scores(tree, &trait_at, &at), changes)
        })
        .collect();
    // Branches in proportion to their lengths; all alike if the tree has none.
    let lengths: Vec<f64> =
        (1..tree.nodes.len()).map(|n| tree.nodes[n].length.unwrap_or(0.0).max(0.0)).collect();
    let lengths = if lengths.iter().sum::<f64>() > 0.0 { lengths } else { vec![1.0; lengths.len()] };
    let mut running = 0.0;
    let upto: Vec<f64> = lengths
        .iter()
        .map(|l| {
            running += l;
            running
        })
        .collect();
    let tips: Vec<usize> = tree.tips().collect();
    let simulated = (TIMES * units.len()).max(1000);
    let null: Vec<[f64; 3]> = (0..simulated)
        .into_par_iter()
        .map(|i| {
            let mut rng = Random::stream(seed, i);
            let changes = real[rng.below(real.len())].1;
            let mut flips = vec![false; tree.nodes.len()];
            for _ in 0..changes {
                let at = (rng.bits() >> 11) as f64 / (1u64 << 53) as f64 * running;
                flips[1 + upto.partition_point(|u| *u < at).min(upto.len() - 1)] ^= true;
            }
            let mut state = vec![rng.below(2) == 1; tree.nodes.len()];
            for n in 1..tree.nodes.len() {
                state[n] = state[tree.nodes[n].parent.expect("only the root has no parent")] ^ flips[n];
            }
            // Reconstructed from its tips, as the real families are.
            let (at, _) = states(tree, |g| state[tips[g]]);
            scores(tree, &trait_at, &at)
        })
        .collect();
    job.step(1, 2)?;
    let mut sorted: [Vec<f64>; 3] = [0, 1, 2].map(|s| {
        let mut v: Vec<f64> = null.iter().map(|n| n[s]).collect();
        v.sort_by(f64::total_cmp);
        v
    });
    // The upper tail at the base level, corrected for the families and the three scores (Bonferroni).
    let tail = LEVEL / (units.len() as f64 * 3.0);
    let thresholds = [0, 1, 2].map(|s| {
        let at = ((1.0 - tail) * simulated as f64).ceil() as usize;
        sorted[s][at.min(simulated - 1)]
    });
    let p: Vec<[f64; 3]> = real
        .iter()
        .map(|(score, _)| {
            [0, 1, 2].map(|s| {
                let as_high = simulated - sorted[s].partition_point(|x| *x < score[s] - 1e-12);
                (as_high + 1) as f64 / (simulated + 1) as f64
            })
        })
        .collect();
    sorted.iter_mut().for_each(Vec::clear);
    let found = real.iter().map(|(score, _)| (0..3).any(|s| score[s] > thresholds[s] + 1e-12)).collect();
    Ok(TreeWas { scores: real.into_iter().map(|r| r.0).collect(), p, thresholds, found })
}
