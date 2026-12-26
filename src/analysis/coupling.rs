//! Attraction and avoidance between gene families, judged on the backbone.
//!
//! This is a different method from Coinfinder's. Coinfinder counts genomes, and genomes that share an
//! ancestor are not separate observations. Here each family is a trait that is gained and lost along the
//! tree, as in Pagel's (1994) test of correlated evolution, and the evidence is the gains and losses.
//!
//! The independent model is Pagel's: each family has its own rate of gain and of loss. The dependent model
//! adds a single term, the coupling, in place of Pagel's four extra rates. With a positive coupling each
//! family is gained faster and lost more slowly where the other is present, and the reverse where it is
//! absent; with a negative coupling the two avoid each other. One term costs less in power than four, and
//! its sign puts attraction and avoidance on one scale.
//!
//! A likelihood ratio for the coupling is too large when rates differ between parts of the tree (Maddison &
//! FitzJohn 2015). Most pairs of families are unrelated, so the bulk of the ratios shows how much too large
//! they are, and they are divided by that much (Devlin & Roeder 1999).
use super::coincidence::{Pair, linked};
use super::gain_loss::reconstruct;
use super::random::Random;
use super::*;
use crate::{
    data::BitMatrix,
    plot::{Across, Heat, NetNode, Network, Scatter, count},
    tree::Tree,
};
use nalgebra::{Matrix4, Vector4};
use rayon::prelude::*;
use std::collections::HashMap;

pub struct Coupling;

pub const FDR: &str = "False discovery rate (Benjamini–Hochberg)";
/// Pairs are only fitted past this number if the exact test, which ignores the tree, gives them a p this small.
const SCREEN: f64 = 0.01;
/// How many pairs, taken at random, show how inflated the statistics are when not every pair is fitted.
const SAMPLE: usize = 20_000;
const PAIRS_SHOWN: usize = 100_000;
const POINTS_SHOWN: usize = 6000;
const PAIRS_DRAWN: usize = 20;
/// The most lines a network is drawn with: the strongest pairs.
pub const EDGES_DRAWN: usize = 3000;

impl Analysis for Coupling {
    fn about(&self) -> About {
        About {
            name: "Attraction and avoidance (on the backbone)".into(),
            menu: "Genes".into(),
            summary: "Finds pairs of gene families that are gained and lost together, or that keep apart, by following both along the backbone. Unlike Coinfinder it does not count related genomes as separate observations.".into(),
            credits: vec![
                Credit::new(
                    "Pagel M",
                    1994,
                    "Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters",
                    "Proceedings of the Royal Society B 255:37–45",
                    "10.1098/rspb.1994.0006",
                ),
                Credit::new(
                    "Maddison WP, FitzJohn RG",
                    2015,
                    "The unsolved challenge to phylogenetic correlation tests for categorical characters",
                    "Systematic Biology 64:127–136",
                    "10.1093/sysbio/syu070",
                ),
                Credit::new(
                    "Devlin B, Roeder K",
                    1999,
                    "Genomic control for association studies",
                    "Biometrics 55:997–1004",
                    "10.1111/j.0006-341X.1999.00997.x",
                ),
                Credit::new(
                    "Benjamini Y, Hochberg Y",
                    1995,
                    "Controlling the false discovery rate: a practical and powerful approach to multiple testing",
                    "Journal of the Royal Statistical Society B 57:289–300",
                    "10.1111/j.2517-6161.1995.tb02031.x",
                ),
            ],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        vec![
            Param::choice(
                "correction",
                "Multiple tests",
                vec![FDR.into(), "Bonferroni correction".into()],
                "The false discovery rate is the share of the pairs reported that are expected to be chance.",
            ),
            Param::number(
                "level",
                "Level",
                0.05,
                (0.0, 1.0),
                "The false discovery rate, or the significance level before Bonferroni correction.",
            ),
            Param::number(
                "rare",
                "Leave out below (% of genomes)",
                5.0,
                (0.0, 50.0),
                "Families present in fewer genomes than this, or absent from fewer, are not tested.",
            ),
            Param::whole(
                "most",
                "Most pairs to fit",
                200_000,
                (1000, 20_000_000),
                "Fitting is the slow part. With more pairs than this, only those the exact test ranks highest are fitted.",
            ),
            Param::seed(),
        ]
    }

    fn needs(&self, data: &Pangenome) -> Option<String> {
        data.tree
            .is_none()
            .then(|| "This follows families along the backbone tree. Add one from the File menu.".into())
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let (data, tree) = data.on_tree()?;
        let shape = Shape::of(&tree)?;
        let bonferroni = options.text("correction") != FDR;
        let (level, rare) = (options.number("level"), options.number("rare") / 100.0);
        let found = couplings(
            &shape,
            &data.presence,
            rare,
            options.whole("most"),
            options.whole("seed") as u64,
            job,
        )?;
        if found.pairs.is_empty() {
            return Err("Fewer than two families are left to test. Lower the share of genomes below which families are left out.".into());
        }
        let adjusted = adjust(&found.pairs.iter().map(|p| p.p).collect::<Vec<_>>(), found.tests, bonferroni);
        let passes = |i: usize| adjusted[i] <= level;
        let name = |unit: usize| data.families[found.units[unit][0]].clone();
        let twins = |unit: usize| found.units[unit].len() - 1;
        let history = reconstruct(&tree, &data.presence).families;
        let changes = |unit: usize| history[found.units[unit][0]].changes();
        let counts = data.family_counts();
        let n = data.genomes.len();

        let order: Vec<usize> = {
            let mut o: Vec<usize> = (0..found.pairs.len()).collect();
            o.sort_by(|&x, &y| found.pairs[x].p.total_cmp(&found.pairs[y].p).then(x.cmp(&y)));
            o
        };
        let (pairs, order_ref) = (&found.pairs, &order);
        let of_kind = move |attract: bool| {
            order_ref.iter().copied().filter(move |&i| (pairs[i].theta > 0.0) == attract)
        };
        let (attracting, avoiding) =
            (of_kind(true).filter(|&i| passes(i)).count(), of_kind(false).filter(|&i| passes(i)).count());
        let how = if bonferroni {
            format!("at a level of {level} after Bonferroni correction")
        } else {
            format!("at a false discovery rate of {:.0}%", 100.0 * level)
        };
        let mut notes = vec![format!(
            "{} pairs of families attract each other and {} avoid each other along the backbone, {how}. {} pairs were tested.",
            count(attracting),
            count(avoiding),
            count(found.tests)
        )];
        let mut typical: Vec<usize> = (0..found.units.len()).map(changes).collect();
        typical.sort_unstable();
        notes.push(format!(
            "The evidence is in the gains and losses, not in the number of genomes. Half of these families changed {} times or fewer on the backbone, by parsimony; a pair of families that each changed only a few times cannot pass, however striking its pattern.",
            typical[typical.len() / 2]
        ));
        if found.inflation > 1.05 {
            notes.push(format!(
                "The statistics of pairs taken at random ran {:.2} times higher than chance allows, as happens when families change faster in some parts of the tree than in others. Every statistic was divided by that much.",
                found.inflation
            ));
        }
        if found.fitted < found.tests {
            notes.push(format!(
                "There were more pairs than the {} to fit, so the coupling was fitted to those that the exact test ranked highest, and to {} taken at random to judge the inflation. The others count as tested and not found.",
                count(options.whole("most")),
                count(SAMPLE)
            ));
        }
        notes.push("This is not Coinfinder's test, and the two will disagree: Coinfinder counts each genome as a separate observation.".into());

        // One picture of every fitted pair: how strong the coupling, how sure.
        let keep: Vec<usize> = {
            let quiet: Vec<usize> = order.iter().copied().filter(|&i| !passes(i)).collect();
            let step = quiet.len().div_ceil(POINTS_SHOWN).max(1);
            order.iter().copied().filter(|&i| passes(i)).chain(quiet.into_iter().step_by(step)).collect()
        };
        let label = |i: usize| {
            let p = &found.pairs[i];
            format!("{} and {}", name(p.a), name(p.b))
        };
        let volcano = Scatter {
            x_label: "Coupling (avoid < 0 < attract)".into(),
            y_label: "Evidence (−log10 of p)".into(),
            points: keep
                .iter()
                .map(|&i| [found.pairs[i].theta, -found.pairs[i].p.max(1e-300).log10()])
                .collect(),
            names: keep.iter().map(|&i| label(i)).collect(),
            groups: Some(crate::data::Groups {
                names: vec!["Attract".into(), "Avoid".into()],
                of: keep
                    .iter()
                    .map(|&i| passes(i).then_some(if found.pairs[i].theta > 0.0 { 0 } else { 1 }))
                    .collect(),
            }),
            across: Across::Numbers,
            counts: vec![],
        };
        let mut plots: Vec<(String, Box<dyn Plot>)> =
            vec![("Coupling and evidence".into(), Box::new(volcano))];

        // The same picture for both kinds: each pair as two columns side by side, against the backbone.
        for (attract, title) in [(true, "attracting"), (false, "avoiding")] {
            let passing: Vec<usize> = of_kind(attract).filter(|&i| passes(i)).take(PAIRS_DRAWN).collect();
            let (drawn, what) = if passing.is_empty() {
                (
                    of_kind(attract).take(PAIRS_DRAWN).collect::<Vec<_>>(),
                    format!("Strongest {title} pairs (none passes)"),
                )
            } else {
                (passing, format!("Strongest {title} pairs"))
            };
            if drawn.is_empty() {
                continue;
            }
            let columns: Vec<usize> = drawn
                .iter()
                .flat_map(|&i| [found.units[found.pairs[i].a][0], found.units[found.pairs[i].b][0]])
                .collect();
            plots.push((
                what,
                Box::new(Heat {
                    tree: Some(tree.clone()),
                    genomes: data.genomes.clone(),
                    groups: drawn.iter().map(|&i| (label(i), 2)).collect(),
                    cells: data.presence.pick(&columns).transpose(),
                    pairs: true,
                    marks: None,
                }),
            ));
        }

        // Families joined by attraction make groups; avoidance does not make a group of anything.
        let attracted: Vec<Pair> = of_kind(true)
            .filter(|&i| passes(i))
            .flat_map(|i| {
                let p = &found.pairs[i];
                let (first, second) = (&found.units[p.a], &found.units[p.b]);
                // Families with one pattern are joined to each other, and to those of the other pattern.
                let within = first.windows(2).chain(second.windows(2)).map(|w| (w[0], w[1]));
                within.chain([(first[0], second[0])]).filter(|(a, b)| a != b).collect::<Vec<_>>()
            })
            .map(|(a, b)| Pair { a, b, p: 0.0, seen: 0, expected: 0.0 })
            .collect();
        let groups = linked(&attracted);
        let group_of: HashMap<usize, usize> =
            groups.iter().enumerate().flat_map(|(g, f)| f.iter().map(move |&f| (f, g))).collect();
        if !groups.is_empty() {
            let columns: Vec<usize> = groups
                .iter()
                .flat_map(|g| {
                    let mut g = g.clone();
                    g.sort_by(|&a, &b| {
                        counts[b].cmp(&counts[a]).then(data.presence.row(a).cmp(data.presence.row(b)))
                    });
                    g
                })
                .collect();
            plots.push((
                "Who has the attracting groups".into(),
                Box::new(Heat {
                    tree: Some(tree.clone()),
                    genomes: data.genomes.clone(),
                    groups: groups
                        .iter()
                        .enumerate()
                        .map(|(g, f)| (format!("Group {}", g + 1), f.len()))
                        .collect(),
                    cells: data.presence.pick(&columns).transpose(),
                    pairs: false,
                    marks: None,
                }),
            ));
        }

        // The network: every pair that passes as a line, attraction pulling families into clusters.
        let about = |f: usize| {
            let said: Vec<&str> = data
                .family_info
                .columns
                .iter()
                .map(|(_, v)| v[f].as_str())
                .filter(|v| !v.is_empty())
                .collect();
            format!(
                "{}\nIn {} of {n} genomes; {} changes on the backbone",
                said.join(", "),
                counts[f],
                history[f].changes()
            )
        };
        let (mut node_of, mut nodes, mut edges) = (HashMap::new(), vec![], vec![]);
        let mut between: HashMap<(String, String), usize> = HashMap::new();
        for i in order.iter().copied().filter(|&i| passes(i)).take(EDGES_DRAWN) {
            let p = &found.pairs[i];
            let ends = [p.a, p.b].map(|u| {
                *node_of.entry(u).or_insert_with(|| {
                    let f = found.units[u][0];
                    let others = if twins(u) > 0 {
                        format!(" (+{} with the same pattern)", twins(u))
                    } else {
                        String::new()
                    };
                    nodes.push(NetNode {
                        name: format!("{}{others}", name(u)),
                        detail: about(f).trim().to_string(),
                        cluster: group_of.get(&f).copied(),
                    });
                    nodes.len() - 1
                })
            });
            edges.push((ends[0], ends[1], p.theta > 0.0));
            if p.theta <= 0.0 {
                let side = |u: usize| {
                    group_of.get(&found.units[u][0]).map_or(name(u), |g| format!("Group {}", g + 1))
                };
                let (one, other) = (side(p.a), side(p.b));
                *between.entry(if one <= other { (one, other) } else { (other, one) }).or_default() += 1;
            }
        }
        let mut files = vec![];
        if !nodes.is_empty() {
            let clusters =
                (0..groups.len()).map(|g| format!("Group {} ({})", g + 1, groups[g].len())).collect();
            let network = Network::new(nodes, edges, clusters, options.whole("seed") as u64);
            files.push((
                "attraction_and_avoidance_network.graphml".to_string(),
                network.graphml().into_bytes(),
            ));
            plots.insert(1, ("Network".into(), Box::new(network)));
            if attracting + avoiding > EDGES_DRAWN {
                notes.push(format!("The network shows the {} strongest pairs.", count(EDGES_DRAWN)));
            }
        }

        let adjusted_name = if bonferroni { "p after Bonferroni" } else { "q (false discovery rate)" };
        let pair_rows = order.iter().take(PAIRS_SHOWN).map(|&i| {
            let p = &found.pairs[i];
            vec![
                name(p.a),
                twins(p.a).to_string(),
                name(p.b),
                twins(p.b).to_string(),
                if p.theta > 0.0 { "Attract" } else { "Avoid" }.into(),
                format!("{:.2}", p.theta),
                format!("{:.3e}", p.p),
                format!("{:.3e}", adjusted[i]),
                if passes(i) { "Yes" } else { "No" }.into(),
                p.both.to_string(),
                format!(
                    "{:.1}",
                    (counts[found.units[p.a][0]] * counts[found.units[p.b][0]]) as f64 / n as f64
                ),
                format!("{:.3e}", p.exact),
                changes(p.a).to_string(),
                changes(p.b).to_string(),
            ]
        });
        let mut passing_pairs = vec![[0usize; 2]; found.units.len()];
        for (_, p) in found.pairs.iter().enumerate().filter(|(i, _)| passes(*i)) {
            let kind = (p.theta <= 0.0) as usize;
            passing_pairs[p.a][kind] += 1;
            if p.b != p.a {
                passing_pairs[p.b][kind] += 1
            }
        }
        let mut family_header: Vec<String> = [
            "Family",
            "Others with the same pattern",
            "Genomes",
            "Gains",
            "Losses",
            "Gain rate",
            "Loss rate",
            "Attracts",
            "Avoids",
            "Attracting group",
        ]
        .map(String::from)
        .into();
        family_header.extend(data.family_info.columns.iter().map(|(name, _)| name.clone()));
        let family_rows = (0..found.units.len()).map(|u| {
            let f = found.units[u][0];
            let mut row = vec![
                name(u),
                twins(u).to_string(),
                counts[f].to_string(),
                history[f].gains.to_string(),
                history[f].losses.to_string(),
                format!("{:.4}", found.rates[u].gain),
                format!("{:.4}", found.rates[u].loss),
                passing_pairs[u][0].to_string(),
                passing_pairs[u][1].to_string(),
                group_of.get(&f).map_or(String::new(), |g| (g + 1).to_string()),
            ];
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f].clone()));
            row
        });
        let group_rows = groups.iter().enumerate().map(|(g, families)| {
            let names: Vec<&str> = families.iter().map(|&f| data.families[f].as_str()).collect();
            vec![(g + 1).to_string(), families.len().to_string(), names.join(", ")]
        });
        let mut tables = vec![
            Sheet::new(
                "Pairs",
                &[
                    "Family",
                    "Others with its pattern",
                    "Family",
                    "Others with its pattern",
                    "Direction",
                    "Coupling",
                    "p",
                    adjusted_name,
                    "Passes",
                    "Genomes with both",
                    "Expected by chance",
                    "p of the exact test (ignores the tree)",
                    "Changes of the first",
                    "Changes of the second",
                ],
                pair_rows.collect(),
            ),
            Sheet { name: "Families".into(), header: family_header, rows: family_rows.collect() },
        ];
        if !groups.is_empty() {
            tables.push(Sheet::new(
                "Attracting groups",
                &["Group", "Families", "Which"],
                group_rows.collect(),
            ));
        }
        if !between.is_empty() {
            let mut rows: Vec<_> = between.into_iter().collect();
            rows.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            let rows =
                rows.into_iter().map(|((one, other), pairs)| vec![one, other, pairs.to_string()]).collect();
            tables.push(Sheet::new(
                "Avoidance between groups",
                &["Group or family", "Group or family", "Avoiding pairs"],
                rows,
            ));
        }
        Ok(Report {
            title: "Attraction and avoidance on the backbone".into(),
            notes,
            plots,
            tables,
            files,
            ..Report::default()
        })
    }
}

/// A tree laid out for likelihoods: every parent before its children.
pub struct Shape {
    parent: Vec<usize>,
    length: Vec<f64>,
    /// Which genome a node is, at the tips.
    genome: Vec<Option<usize>>,
    /// All the branch lengths together.
    pub total: f64,
}

impl Shape {
    pub fn of(tree: &Tree) -> Result<Self> {
        let known: Vec<f64> =
            tree.nodes.iter().skip(1).filter_map(|n| n.length).filter(|l| *l > 0.0).collect();
        if known.is_empty() {
            return Err("The backbone has no branch lengths, so there is no telling how much change to expect on each branch.".into());
        }
        // A branch of no length allows no change at all; give it a sliver.
        let sliver = known.iter().sum::<f64>() / known.len() as f64 * 1e-6;
        let length: Vec<f64> = tree.nodes.iter().map(|n| n.length.unwrap_or(0.0).max(sliver)).collect();
        let mut genome = vec![None; tree.nodes.len()];
        tree.tips().enumerate().for_each(|(i, t)| genome[t] = Some(i));
        Ok(Self {
            parent: tree.nodes.iter().map(|n| n.parent.unwrap_or(0)).collect(),
            total: length[1..].iter().sum(),
            length,
            genome,
        })
    }
}

/// How fast one family is gained and lost, for each unit of branch length.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rates {
    pub gain: f64,
    pub loss: f64,
}

/// The log-likelihood of one family's distribution, given its rates (Felsenstein's pruning).
pub fn family_loglik(shape: &Shape, has: impl Fn(usize) -> bool, rates: Rates) -> f64 {
    let (all, share) = (rates.gain + rates.loss, rates.gain / (rates.gain + rates.loss));
    let n = shape.parent.len();
    let (mut part, mut log) = (vec![[1.0f64; 2]; n], 0.0);
    for node in (0..n).rev() {
        if let Some(g) = shape.genome[node] {
            part[node] = if has(g) { [0.0, 1.0] } else { [1.0, 0.0] }
        }
        let [absent, present] = part[node];
        if node == 0 {
            return log + ((1.0 - share) * absent + share * present).ln();
        }
        let largest = absent.max(present);
        log += largest.ln();
        let (absent, present) = (absent / largest, present / largest);
        let stay = (-all * shape.length[node]).exp();
        let up = &mut part[shape.parent[node]];
        up[0] *= (1.0 - share * (1.0 - stay)) * absent + share * (1.0 - stay) * present;
        up[1] *= (1.0 - share) * (1.0 - stay) * absent + (share + (1.0 - share) * stay) * present;
    }
    unreachable!("the root is node 0")
}

/// The rates under which one family's distribution is most likely, and that log-likelihood.
pub fn fit_family(shape: &Shape, has: impl Fn(usize) -> bool + Copy) -> (Rates, f64) {
    let at = |all: f64, share: f64| Rates { gain: all * share, loss: all * (1.0 - share) };
    let mut best = (0.0, 0.5, f64::NEG_INFINITY);
    let attempt = |all: f64, share: f64, best: &mut (f64, f64, f64)| {
        let log = family_loglik(shape, has, at(all, share));
        if log > best.2 {
            *best = (all, share, log)
        }
    };
    // From a change every few trees' worth of branches to hundreds on this one.
    for step in 0..14 {
        let all = 10f64.powf(-0.5 + 3.2 * step as f64 / 13.0) / shape.total;
        for share in [0.03, 0.08, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.92, 0.97] {
            attempt(all, share, &mut best)
        }
    }
    for round in 0..6 {
        let reach = 0.6f64.powi(round / 2);
        let (all, share, _) = best;
        for factor in [0.6, 0.8, 1.25, 1.6] {
            attempt(all * f64::powf(factor, reach), share, &mut best)
        }
        let (all, logit) = (best.0, (share / (1.0 - share)).ln());
        for shift in [-0.5, -0.2, 0.2, 0.5] {
            attempt(all, 1.0 / (1.0 + (-(logit + shift * reach)).exp()), &mut best)
        }
    }
    (at(best.0, best.1), best.2)
}

/// The log-likelihood of two families' joint distribution, given each one's rates and their coupling.
/// `state` says what a genome has: 0 neither, 1 the first, 2 the second, 3 both.
pub fn pair_loglik(shape: &Shape, state: impl Fn(usize) -> usize, a: Rates, b: Rates, coupling: f64) -> f64 {
    let sign = |present: bool| if present { 1.0 } else { -1.0 };
    let has = |s: usize| (s & 1 == 1, s >> 1 == 1);
    // How often each state is found in the long run. It makes the table of rates symmetric (below).
    let mut often = [0.0f64; 4];
    for (s, o) in often.iter_mut().enumerate() {
        let (first, second) = has(s);
        *o = (if first { (a.gain / a.loss).ln() } else { 0.0 })
            + (if second { (b.gain / b.loss).ln() } else { 0.0 })
            + coupling * sign(first) * sign(second);
    }
    let top = often.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    often.iter_mut().for_each(|o| *o = (*o - top).exp());
    let sum: f64 = often.iter().sum();
    often.iter_mut().for_each(|o| *o /= sum);
    let root = often.map(f64::sqrt);
    let mut rates = Matrix4::<f64>::zeros();
    for s in 0..4 {
        let (first, second) = has(s);
        let flip_first = if first {
            a.loss * (-coupling * sign(second)).exp()
        } else {
            a.gain * (coupling * sign(second)).exp()
        };
        let flip_second = if second {
            b.loss * (-coupling * sign(first)).exp()
        } else {
            b.gain * (coupling * sign(first)).exp()
        };
        rates[(s, s ^ 1)] = flip_first * root[s] / root[s ^ 1];
        rates[(s, s ^ 2)] = flip_second * root[s] / root[s ^ 2];
        rates[(s, s)] = -flip_first - flip_second;
    }
    let rates = (rates + rates.transpose()) * 0.5;
    let eigen = rates.symmetric_eigen();
    let (values, vectors) = (eigen.eigenvalues, eigen.eigenvectors);
    let root = Vector4::from(root);

    let n = shape.parent.len();
    let (mut part, mut log) = (vec![Vector4::repeat(1.0); n], 0.0);
    for node in (0..n).rev() {
        if let Some(g) = shape.genome[node] {
            part[node] = Vector4::zeros();
            part[node][state(g)] = 1.0;
        }
        let here = part[node];
        if node == 0 {
            return log + (0..4).map(|s| often[s] * here[s]).sum::<f64>().ln();
        }
        let largest = here.max();
        log += largest.ln();
        // What the branch above this node does to it, through the eigenvectors of the symmetric table.
        let mut turned = vectors.tr_mul(&here.component_mul(&root)) / largest;
        for k in 0..4 {
            turned[k] *= (values[k] * shape.length[node]).exp()
        }
        let above = (vectors * turned).component_div(&root);
        let up = &mut part[shape.parent[node]];
        for s in 0..4 {
            up[s] *= above[s].max(1e-300)
        }
    }
    unreachable!("the root is node 0")
}

/// The coupling under which a pair's joint distribution is most likely, each family keeping the rates it
/// has alone, and twice the gain in log-likelihood over no coupling.
pub fn fit_coupling(shape: &Shape, state: impl Fn(usize) -> usize + Copy, a: Rates, b: Rates) -> (f64, f64) {
    const TRIED: [f64; 9] = [-2.0, -1.2, -0.6, -0.25, 0.0, 0.25, 0.6, 1.2, 2.0];
    let at = |coupling: f64| pair_loglik(shape, state, a, b, coupling);
    let logs = TRIED.map(at);
    let peak = (0..TRIED.len()).max_by(|&x, &y| logs[x].total_cmp(&logs[y])).expect("nine were tried");
    let (mut best, mut log) = (TRIED[peak], logs[peak]);
    let (mut low, mut high) = (TRIED[peak.saturating_sub(1)], TRIED[(peak + 1).min(TRIED.len() - 1)]);
    // Narrow in on the peak between its neighbours.
    for _ in 0..5 {
        for share in [1.0 / 3.0, 2.0 / 3.0] {
            let coupling = low + (high - low) * share;
            let here = at(coupling);
            if here > log {
                (best, log) = (coupling, here)
            }
        }
        let third = (high - low) / 3.0;
        (low, high) = (low.max(best - third), high.min(best + third));
    }
    (best, 2.0 * (log - logs[4]).max(0.0))
}

/// One pair's result. `a` and `b` are units: sets of families with one and the same pattern.
#[derive(Clone, Debug, PartialEq)]
pub struct Coupled {
    pub a: usize,
    pub b: usize,
    pub theta: f64,
    /// The likelihood ratio statistic, before any correction.
    pub ratio: f64,
    pub p: f64,
    pub both: usize,
    /// The exact test's p for the same direction, which ignores the tree.
    pub exact: f64,
}

pub struct Couplings {
    /// Families that share a pattern, as one unit each.
    pub units: Vec<Vec<usize>>,
    pub rates: Vec<Rates>,
    /// Every pair of units, and each unit of several families with itself.
    pub tests: usize,
    pub fitted: usize,
    pub inflation: f64,
    pub pairs: Vec<Coupled>,
}

/// Families present in, and absent from, at least a share of the genomes, those with one and the same
/// pattern together as one unit.
pub fn units(presence: &BitMatrix, rare: f64) -> Vec<Vec<usize>> {
    let n = presence.cols();
    let least = (rare * n as f64).max(1.0);
    let mut unit_of: HashMap<&[u64], usize> = HashMap::new();
    let mut units: Vec<Vec<usize>> = vec![];
    for f in 0..presence.rows() {
        let c = presence.count(f) as f64;
        if c >= least && n as f64 - c >= least {
            let next = units.len();
            let u = *unit_of.entry(presence.row(f)).or_insert(next);
            if u == next {
                units.push(vec![])
            }
            units[u].push(f);
        }
    }
    units
}

/// Fits a coupling to pairs of families. `presence` has its genomes in the order of the tree's tips.
pub fn couplings(
    shape: &Shape,
    presence: &BitMatrix,
    rare: f64,
    most: usize,
    seed: u64,
    job: &Job,
) -> Result<Couplings> {
    let n = presence.cols();
    let units = units(presence, rare);
    let k = units.len();
    let first: Vec<usize> = units.iter().map(|u| u[0]).collect();
    let first = &first;
    let has = |u: usize| move |g: usize| presence.get(first[u], g);
    let rates: Vec<Rates> = (0..k).into_par_iter().map(|u| fit_family(shape, has(u)).0).collect();
    let counts: Vec<usize> = units.iter().map(|u| presence.count(u[0])).collect();
    let both = |a: usize, b: usize| -> usize {
        let (x, y) = (presence.row(units[a][0]), presence.row(units[b][0]));
        x.iter().zip(y).map(|(x, y)| (x & y).count_ones() as usize).sum()
    };
    let factorials = log_factorials(n);
    let exact = |a: usize, b: usize, attract: bool| {
        overlap_tail(both(a, b), n, counts[a], counts[b], attract, &factorials)
    };

    // Which pairs to fit: all of them if there aren't too many.
    let selves: Vec<(usize, usize)> = (0..k).filter(|&u| units[u].len() > 1).map(|u| (u, u)).collect();
    let tests = k * k.saturating_sub(1) / 2 + selves.len();
    let all = k * k.saturating_sub(1) / 2 <= most;
    let mut chosen: Vec<(usize, usize, bool)> = selves.iter().map(|&(a, b)| (a, b, false)).collect();
    if all {
        chosen.extend((0..k).flat_map(|a| (a + 1..k).map(move |b| (a, b, true))));
    } else {
        let mut ranked: Vec<(f64, usize, usize)> = (0..k)
            .into_par_iter()
            .flat_map_iter(|a| {
                let (exact, both, counts) = (&exact, &both, &counts);
                (a + 1..k).filter_map(move |b| {
                    // Nearly every pair shares about as many genomes as chance gives: no need for its exact p.
                    let (ca, cb, n) = (counts[a] as f64, counts[b] as f64, n as f64);
                    let spread = (ca * cb * (n - ca) * (n - cb) / (n * n * (n - 1.0))).sqrt();
                    let over = both(a, b) as f64 - ca * cb / n;
                    if over.abs() < 1.5 * spread {
                        return None;
                    }
                    let p = exact(a, b, over > 0.0);
                    (p <= SCREEN).then_some((p, a, b))
                })
            })
            .collect();
        if ranked.len() > most {
            ranked.select_nth_unstable_by(most, |x, y| x.0.total_cmp(&y.0));
            ranked.truncate(most);
        }
        chosen.extend(ranked.into_iter().map(|(_, a, b)| (a, b, false)));
        let mut rng = Random::new(seed);
        for _ in 0..SAMPLE {
            let (a, b) = (rng.below(k), rng.below(k));
            if a != b {
                chosen.push((a.min(b), a.max(b), true))
            }
        }
        chosen.sort_unstable_by_key(|&(a, b, random)| (a, b, !random));
        chosen.dedup_by_key(|c| (c.0, c.1));
    }
    let done = AtomicU32::new(0);
    let total = chosen.len();
    let fits: Vec<(f64, f64)> = chosen
        .par_iter()
        .map(|&(a, b, _)| {
            job.step(done.fetch_add(1, Relaxed) as usize, total)?;
            let (first, second) = (units[a][0], units[b][0]);
            let state = |g: usize| presence.get(first, g) as usize | (presence.get(second, g) as usize) << 1;
            Ok(fit_coupling(shape, state, rates[a], rates[b]))
        })
        .collect::<Result<_>>()?;

    // Pairs taken without looking show how large the statistic runs when nothing is going on.
    let mut bulk: Vec<f64> = chosen.iter().zip(&fits).filter(|(c, _)| c.2).map(|(_, f)| f.1).collect();
    bulk.sort_by(f64::total_cmp);
    const QUARTER_ABOVE: f64 = 1.323_303_696_931_95; // a quarter of chi-squared values with one degree of freedom exceed this
    let inflation = if bulk.len() >= 200 { (bulk[bulk.len() * 3 / 4] / QUARTER_ABOVE).max(1.0) } else { 1.0 };
    let pairs = chosen
        .iter()
        .zip(&fits)
        .map(|(&(a, b, _), &(theta, ratio))| Coupled {
            a,
            b,
            theta,
            ratio,
            p: chance_above(ratio / inflation),
            both: both(a, b),
            exact: exact(a, b, theta > 0.0),
        })
        .collect();
    Ok(Couplings { units, rates, tests, fitted: total, inflation, pairs })
}

/// The logarithm of every factorial up to n!.
pub fn log_factorials(n: usize) -> Vec<f64> {
    let mut total = 0.0;
    let rest = (1..=n).map(|i| {
        total += (i as f64).ln();
        total
    });
    std::iter::once(0.0).chain(rest).collect()
}

/// The exact (hypergeometric) chance that two families, in `first` and `second` of `n` genomes, share at
/// least `both` genomes (`at_least`) or at most `both`, if which genomes have each is unrelated.
pub fn overlap_tail(
    both: usize,
    n: usize,
    first: usize,
    second: usize,
    at_least: bool,
    factorials: &[f64],
) -> f64 {
    let choose = |n: usize, k: usize| factorials[n] - factorials[k] - factorials[n - k];
    let (fewest, most) = ((first + second).saturating_sub(n), first.min(second));
    let exactly = |k: usize| (choose(first, k) + choose(n - first, second - k) - choose(n, second)).exp();
    let tail: f64 = if at_least {
        (both.max(fewest)..=most).map(exactly).sum()
    } else {
        (fewest..=both.min(most)).map(exactly).sum()
    };
    tail.min(1.0)
}

/// The chance that a chi-squared value with one degree of freedom is above `x`.
pub fn chance_above(x: f64) -> f64 {
    // The complementary error function of the square root of half of it (Press et al., Numerical Recipes).
    let z = (x.max(0.0) / 2.0).sqrt();
    let t = 1.0 / (1.0 + 0.5 * z);
    let series = -1.265_512_23
        + t * (1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87 + t * (-0.822_152_23 + t * 0.170_872_77))))))));
    (t * (-z * z + series).exp()).min(1.0)
}

/// p-values corrected for `tests` tests, of which only these were worth fitting.
pub fn adjust(p: &[f64], tests: usize, bonferroni: bool) -> Vec<f64> {
    if bonferroni {
        return p.iter().map(|p| (p * tests as f64).min(1.0)).collect();
    }
    // Benjamini and Hochberg: the smallest share of false discoveries at which each would still be reported.
    let mut order: Vec<usize> = (0..p.len()).collect();
    order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let (mut q, mut lowest) = (vec![1.0; p.len()], 1.0f64);
    for (rank, &i) in order.iter().enumerate().rev() {
        lowest = lowest.min(p[i] * tests as f64 / (rank + 1) as f64);
        q[i] = lowest;
    }
    q
}

/// What the backbone says of one pair that another test has picked out.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Checked {
    pub theta: f64,
    /// One-sided, for the direction that was asked about.
    pub p: f64,
    /// Gains and losses of each family on the backbone, by parsimony.
    pub changes: [usize; 2],
}

/// Fits the coupling to pairs chosen elsewhere, and judges each for attraction or for avoidance.
/// `pool` is every family that was tested: pairs taken from it at random show any inflation.
/// `presence` has its genomes in the order of the tree's tips.
pub fn check_pairs(
    tree: &Tree,
    presence: &BitMatrix,
    pairs: &[(usize, usize)],
    attract: bool,
    pool: &[usize],
    seed: u64,
    job: &Job,
) -> Result<Vec<Checked>> {
    let shape = Shape::of(tree)?;
    let mut rng = Random::new(seed);
    let random: Vec<(usize, usize)> = (0..if pool.len() >= 30 { 2000 } else { 0 })
        .map(|_| (pool[rng.below(pool.len())], pool[rng.below(pool.len())]))
        .filter(|(a, b)| presence.row(*a) != presence.row(*b))
        .collect();
    let mut families: Vec<usize> = pairs.iter().chain(&random).flat_map(|&(a, b)| [a, b]).collect();
    families.sort_unstable();
    families.dedup();
    let fitted: HashMap<usize, (Rates, usize)> = families
        .par_iter()
        .map(|&f| {
            let has = |g: usize| presence.get(f, g);
            (f, (fit_family(&shape, has).0, super::treewas::states(tree, has).1))
        })
        .collect();
    let done = AtomicU32::new(0);
    let total = pairs.len() + random.len();
    let fit = |&(a, b): &(usize, usize)| {
        job.step(done.fetch_add(1, Relaxed) as usize, total)?;
        let state = |g: usize| presence.get(a, g) as usize | (presence.get(b, g) as usize) << 1;
        Ok(fit_coupling(&shape, state, fitted[&a].0, fitted[&b].0))
    };
    let mut bulk: Vec<f64> = random.par_iter().map(|p| fit(p).map(|f| f.1)).collect::<Result<_>>()?;
    bulk.sort_by(f64::total_cmp);
    const QUARTER_ABOVE: f64 = 1.323_303_696_931_95;
    let inflation = if bulk.len() >= 200 { (bulk[bulk.len() * 3 / 4] / QUARTER_ABOVE).max(1.0) } else { 1.0 };
    pairs
        .par_iter()
        .map(|pair| {
            let (theta, ratio) = fit(pair)?;
            let either = chance_above(ratio / inflation);
            let p = if (theta > 0.0) == attract { either / 2.0 } else { 1.0 - either / 2.0 };
            Ok(Checked { theta, p, changes: [fitted[&pair.0].1, fitted[&pair.1].1] })
        })
        .collect()
}
