//! A tree of genomes from the genes they carry, set against the backbone.
use super::distance::{Distances, Index, SOKAL_MICHENER};
use super::ordination::distance_param;
use super::random::Random;
use super::*;
use crate::{
    data::BitMatrix,
    plot::Trees,
    tree::{Node, Tree, robinson_foulds},
};
use rayon::prelude::*;
use std::collections::HashMap;

pub struct ContentTree;

const NJ: &str = "Neighbour joining";
const UPGMA: &str = "Average linkage (UPGMA)";

impl Analysis for ContentTree {
    fn about(&self) -> About {
        let (authors, year, title, source, doi) = SOKAL_MICHENER;
        About {
            name: "Gene content tree".into(),
            menu: "Trees".into(),
            summary: "Builds a tree from gene content and compares it with the backbone.".into(),
            credits: vec![
                Credit::new(
                    "Saitou N, Nei M",
                    1987,
                    "The neighbor-joining method: a new method for reconstructing phylogenetic trees",
                    "Molecular Biology and Evolution 4:406–425",
                    "10.1093/oxfordjournals.molbev.a040454",
                ),
                Credit::new(
                    "Studier JA, Keppler KJ",
                    1988,
                    "A note on the neighbor-joining algorithm of Saitou and Nei",
                    "Molecular Biology and Evolution 5:729–731",
                    "10.1093/oxfordjournals.molbev.a040527",
                ),
                Credit::new(authors, year, title, source, doi),
                Credit::new(
                    "Snel B, Bork P, Huynen MA",
                    1999,
                    "Genome phylogeny based on gene content",
                    "Nature Genetics 21:108–110",
                    "10.1038/5052",
                ),
                Credit::new(
                    "Felsenstein J",
                    1985,
                    "Confidence limits on phylogenies: an approach using the bootstrap",
                    "Evolution 39:783–791",
                    "10.1111/j.1558-5646.1985.tb00420.x",
                ),
                Credit::new(
                    "Robinson DF, Foulds LR",
                    1981,
                    "Comparison of phylogenetic trees",
                    "Mathematical Biosciences 53:131–147",
                    "10.1016/0025-5564(81)90043-2",
                ),
            ],
        }
    }

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        let mut params = vec![
            distance_param(),
            Param::choice(
                "method",
                "Method",
                vec![NJ.into(), UPGMA.into()],
                "Average linkage assumes gene content changes at a steady rate, so read it as a dendrogram and not a phylogeny.",
            ),
            Param::whole(
                "bootstraps",
                "Bootstraps",
                100,
                (0, 1000),
                "Resamples gene families to see how firmly each grouping is supported.",
            ),
            Param::seed(),
        ];
        params.extend(colour_by(data));
        params
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let index = Index::named(options.text("distance"));
        let build = if options.text("method") == UPGMA { average_linkage } else { neighbour_joining };
        if data.genomes.len() < 4 {
            return Err("This needs at least four genomes.".into());
        }
        let mut tree = build(&Distances::between(&data.presence, index), &data.genomes).rooted_at_midpoint();
        let bootstraps = options.whole("bootstraps");
        let mut notes = vec![];
        if bootstraps > 0 {
            let place: HashMap<&str, usize> =
                data.genomes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
            let done = AtomicU32::new(0);
            let samples = (0..bootstraps)
                .into_par_iter()
                .map(|b| {
                    job.step(done.fetch_add(1, Relaxed) as usize, bootstraps)?;
                    let resampled =
                        resample(&data.presence, &mut Random::stream(options.whole("seed") as u64, b));
                    Ok(build(&Distances::between_rows(&resampled, index), &data.genomes)
                        .groupings(&place)
                        .into_values()
                        .collect())
                })
                .collect::<Result<Vec<std::collections::HashSet<Vec<u64>>>>>()?;
            let groupings = tree.groupings(&place);
            // Both branches at the root make the same grouping, so count groupings and not branches.
            let mut support: HashMap<&Vec<u64>, usize> = HashMap::new();
            for (&node, grouping) in &groupings {
                let share = 100 * samples.iter().filter(|s| s.contains(grouping)).count() / bootstraps;
                tree.nodes[node].name = share.to_string();
                support.insert(grouping, share);
            }
            let firm = support.values().filter(|&&s| s >= 70).count();
            notes.push(format!("{firm} of {} groupings have at least 70% bootstrap support.", support.len()));
        }
        let mut comparison = vec![];
        let mut backbone = None;
        if let Some(b) = &data.tree {
            let shared: std::collections::HashSet<&str> = b.tip_names().into_iter().collect();
            let here = tree.keep_tips(|t| shared.contains(t))?;
            let rf = robinson_foulds(&here, b)?;
            let share = rf.differing as f64 / rf.total.max(1) as f64;
            notes.insert(0, format!("{:.0}% of groupings are in only one of the two trees (normalised Robinson–Foulds distance {share:.2}). 0 means the same tree and 1 means nothing in common.", 100.0 * share));
            comparison = vec![
                vec!["Groupings in only one tree".into(), rf.differing.to_string()],
                vec!["Groupings in both trees together".into(), rf.total.to_string()],
                vec!["Normalised Robinson–Foulds distance".into(), format!("{share:.4}")],
            ];
            backbone = Some(b.ladderized());
        } else {
            notes.push("Add a backbone tree to see how far gene content follows it.".into());
        }
        notes.push("Large genomes can group together just because they share more genes, and small ones because they lost the same genes.".into());
        let sheet = if comparison.is_empty() {
            Sheet::new(
                "Tree",
                &["Measure", "Value"],
                vec![vec!["Genomes".into(), data.genomes.len().to_string()]],
            )
        } else {
            Sheet::new("Against the backbone", &["Measure", "Value"], comparison)
        };
        let newick = tree.newick();
        let content = match &backbone {
            Some(b) => tree.in_order_of(&b.tip_names()),
            None => tree.ladderized(),
        };
        let groups = data.groups(options.text("group")).ok();
        let colour_of = groups.map(|g| (g.names, data.genomes.iter().cloned().zip(g.of).collect()));
        let content = (format!("Gene content ({})", index.name), content);
        let plot = match backbone {
            Some(b) => Trees { left: ("Backbone".into(), b), right: Some(content), groups: colour_of },
            None => Trees { left: content, right: None, groups: colour_of },
        };
        Ok(Report {
            title: format!("Gene content tree, {}", index.name),
            notes,
            plots: vec![("Trees".into(), Box::new(plot))],
            tables: vec![sheet],
            credits: vec![index.credit()],
            files: vec![("gene_content_tree.nwk".into(), newick.into_bytes())],
        })
    }
}

/// Families drawn at random with replacement: one row per genome, one column per family drawn.
fn resample(presence: &BitMatrix, rng: &mut Random) -> BitMatrix {
    let mut out = BitMatrix::new(presence.cols(), presence.rows());
    for column in 0..presence.rows() {
        for genome in presence.ones(rng.below(presence.rows())) {
            out.set(genome, column)
        }
    }
    out
}

/// Clusters being joined up, with the distances between those not yet joined.
struct Joining {
    nodes: Vec<Node>,
    open: Vec<usize>,
    d: Vec<Vec<f64>>,
}

impl Joining {
    fn new(d: &Distances, names: &[String]) -> Self {
        Self {
            nodes: names.iter().map(|n| Node { name: n.clone(), ..Node::default() }).collect(),
            open: (0..d.n).collect(),
            d: (0..d.n).map(|i| (0..d.n).map(|j| d.get(i, j)).collect()).collect(),
        }
    }
    /// The pair with the lowest score. `open[i]` is the node that row i of the distances stands for.
    fn best(&self, score: impl Fn(usize, usize) -> f64) -> (usize, usize) {
        let mut best = (f64::INFINITY, 0, 1);
        for j in 1..self.open.len() {
            for i in 0..j {
                let s = score(i, j);
                if s < best.0 {
                    best = (s, i, j)
                }
            }
        }
        (best.1, best.2)
    }
    /// Joins two rows under a new node that takes over the first. `to_new` gives its distance to each other row.
    fn join(&mut self, (i, j): (usize, usize), lengths: [f64; 2], to_new: impl Fn(&Self, usize) -> f64) {
        let row: Vec<f64> =
            (0..self.open.len()).map(|k| if k == i || k == j { 0.0 } else { to_new(self, k) }).collect();
        let children = vec![self.open[i], self.open[j]];
        for (&c, length) in children.iter().zip(lengths) {
            self.nodes[c].length = Some(length)
        }
        self.nodes.push(Node { children, ..Node::default() });
        self.open[i] = self.nodes.len() - 1;
        for (k, &x) in row.iter().enumerate() {
            self.d[i][k] = x;
            self.d[k][i] = x
        }
        self.open.swap_remove(j);
        self.d.swap_remove(j);
        for r in &mut self.d {
            r.swap_remove(j);
        }
    }
}

pub fn neighbour_joining(d: &Distances, names: &[String]) -> Tree {
    let mut c = Joining::new(d, names);
    while c.open.len() > 3 {
        let m = c.open.len() as f64;
        let sums: Vec<f64> = c.d.iter().map(|r| r.iter().sum()).collect();
        let (i, j) = c.best(|i, j| (m - 2.0) * c.d[i][j] - sums[i] - sums[j]);
        let (dij, lean) = (c.d[i][j], (sums[i] - sums[j]) / (m - 2.0));
        c.join((i, j), [(dij + lean) / 2.0, (dij - lean) / 2.0], |c, k| (c.d[i][k] + c.d[j][k] - dij) / 2.0);
    }
    let [a, b, e] = [c.d[0][1], c.d[0][2], c.d[1][2]];
    for (&n, length) in c.open.iter().zip([(a + b - e) / 2.0, (a + e - b) / 2.0, (b + e - a) / 2.0]) {
        c.nodes[n].length = Some(length)
    }
    c.nodes.push(Node { children: c.open, ..Node::default() });
    let root = c.nodes.len() - 1;
    Tree::from_nodes(c.nodes, root)
}

pub fn average_linkage(d: &Distances, names: &[String]) -> Tree {
    let mut c = Joining::new(d, names);
    let (mut sizes, mut heights) = (vec![1.0; d.n], vec![0.0; d.n]);
    while c.open.len() > 1 {
        let (i, j) = c.best(|i, j| c.d[i][j]);
        let height = c.d[i][j] / 2.0;
        let (a, b) = (sizes[i], sizes[j]);
        c.join((i, j), [height - heights[i], height - heights[j]], |c, k| {
            (a * c.d[i][k] + b * c.d[j][k]) / (a + b)
        });
        (sizes[i], heights[i]) = (a + b, height);
        sizes.swap_remove(j);
        heights.swap_remove(j);
    }
    let root = c.nodes.len() - 1;
    Tree::from_nodes(c.nodes, root)
}
