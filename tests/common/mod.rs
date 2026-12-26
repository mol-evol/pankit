#![allow(dead_code)]
use pankit::analysis::{coupling::Rates, random::Random};
use pankit::{
    data::Pangenome,
    figure::{Anchor, Figure, Shape, text_width},
    read,
    tree::Tree,
};
use std::{fs, path::Path};

/// The simulated example with its genome information and backbone.
pub fn example() -> Pangenome {
    let mut p = read::pangenome(Path::new("example")).unwrap();
    let (names, info) = read::genome_info(fs::File::open("example/genomes.tsv").unwrap()).unwrap();
    p.add_genome_info(&names, info).unwrap();
    p.add_tree(Tree::parse(&fs::read_to_string("example/backbone.nwk").unwrap()).unwrap()).unwrap();
    p
}

/// Answers from vegan, ape, phangorn and micropan; see make_reference.R.
pub fn reference() -> serde_json::Value {
    serde_json::from_str(include_str!("../reference.json")).unwrap()
}

pub fn numbers(v: &serde_json::Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

#[track_caller]
pub fn close(ours: f64, theirs: f64, within: f64) {
    assert!((ours - theirs).abs() <= within, "ours {ours}, theirs {theirs}");
}

/// Everything has to land inside the figure, and the SVG has to be one that other programs can open.
#[track_caller]
pub fn check(what: &str, f: &Figure) {
    let (w, h) = (f.width, f.height);
    let inside = |[x, y]: [f32; 2]| {
        x.is_finite() && y.is_finite() && x >= -1.0 && y >= -1.0 && x <= w + 1.0 && y <= h + 1.0
    };
    for shape in &f.shapes {
        match shape {
            Shape::Line { points, .. } | Shape::Polygon { points, .. } => {
                assert!(points.iter().all(|p| inside(*p)), "{what} at {w}x{h}: {shape:?}")
            }
            Shape::Band { top, bottom, .. } => {
                assert!(top.iter().chain(bottom).all(|p| inside(*p)), "{what}: band")
            }
            Shape::Dot { at, .. } => assert!(inside(*at), "{what}: {shape:?}"),
            Shape::Image { at, size, .. } => {
                assert!(inside(*at) && inside([at[0] + size[0], at[1] + size[1]]), "{what}: image")
            }
            Shape::Text { at, text, size, anchor, upright, .. } => {
                let long = text_width(text, *size);
                let (before, after) = match anchor {
                    Anchor::Start => (0.0, long),
                    Anchor::Middle => (long / 2.0, long / 2.0),
                    Anchor::End => (long, 0.0),
                };
                let ends = if *upright {
                    [[at[0], at[1] + before], [at[0], at[1] - after]]
                } else {
                    [[at[0] - before, at[1]], [at[0] + after, at[1]]]
                };
                assert!(ends.iter().all(|p| inside(*p)), "{what} at {w}x{h}: “{text}” runs off the edge");
            }
        }
    }
    roxmltree::Document::parse(&f.svg()).unwrap_or_else(|e| panic!("{what}: {e}"));
}

/// A number from 0 up to, but not including, 1.
pub fn unit(rng: &mut Random) -> f64 {
    (rng.bits() >> 11) as f64 / (1u64 << 53) as f64
}

/// A random tree of `tips` genomes, all the same distance from the root.
pub fn random_tree(tips: usize, rng: &mut Random) -> Tree {
    let mut lineages: Vec<(String, f64)> = (0..tips).map(|i| (format!("g{i}"), 0.0)).collect();
    let mut now = 0.0;
    while lineages.len() > 1 {
        let k = lineages.len() as f64;
        now += -(1.0 - unit(rng)).ln() / (k * (k - 1.0) / 2.0);
        let (a, at_a) = lineages.swap_remove(rng.below(lineages.len()));
        let (b, at_b) = lineages.swap_remove(rng.below(lineages.len()));
        lineages.push((format!("({a}:{},{b}:{})", now - at_a, now - at_b), now));
    }
    Tree::parse(&format!("{};", lineages[0].0)).unwrap()
}

/// Two families evolved down the tree with a coupling; with none, they are independent.
pub fn evolve(tree: &Tree, a: Rates, b: Rates, coupling: f64, rng: &mut Random) -> Vec<usize> {
    let sign = |present: bool| if present { 1.0 } else { -1.0 };
    let leave = |s: usize| {
        let (first, second) = (s & 1 == 1, s >> 1 == 1);
        [
            if first {
                a.loss * (-coupling * sign(second)).exp()
            } else {
                a.gain * (coupling * sign(second)).exp()
            },
            if second {
                b.loss * (-coupling * sign(first)).exp()
            } else {
                b.gain * (coupling * sign(first)).exp()
            },
        ]
    };
    let mut state = vec![0usize; tree.nodes.len()];
    // Long enough before the root for the start not to matter.
    let burn = 50.0 / (a.gain + a.loss).min(b.gain + b.loss);
    for n in 0..tree.nodes.len() {
        let (mut s, mut left) = match tree.nodes[n].parent {
            Some(p) => (state[p], tree.nodes[n].length.unwrap()),
            None => (0, burn),
        };
        loop {
            let [first, second] = leave(s);
            left -= -(1.0 - unit(rng)).ln() / (first + second);
            if left < 0.0 {
                break;
            }
            s ^= if unit(rng) * (first + second) < first { 1 } else { 2 };
        }
        state[n] = s;
    }
    tree.tips().map(|t| state[t]).collect()
}

pub fn length(tree: &Tree) -> f64 {
    tree.nodes.iter().filter_map(|n| n.length).sum()
}
