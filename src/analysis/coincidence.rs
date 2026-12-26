//! Gene families that turn up together, or avoid each other, more often than chance: Coinfinder's
//! analyses, rewritten from the description in its paper and checked against the program's own output.
//!
//! Three steps. Every pair of families gets a binomial test of how often the two coincide. Families in a
//! pair that passes are joined into linked groups. And, with a backbone, each of those families gets
//! Fritz and Purvis's D, which says how far its distribution simply follows the tree.
use super::random::Random;
use super::*;
use crate::{
    data::BitMatrix,
    plot::{Heat, Ranked, Ranking, count},
    tree::Tree,
};
use rayon::prelude::*;

pub struct Coincidence;

const TOGETHER: &str = "Families found together";
const APART: &str = "Families that avoid each other";
const BONFERRONI: &str = "Bonferroni correction";
/// More pairs than this is a sign of no correction on a large pangenome.
const MOST_PAIRS: usize = 5_000_000;
/// The table of pairs stops here, with the strongest first. The linked groups still come from every pair.
const PAIRS_SHOWN: usize = 100_000;
const SIMULATIONS: usize = 1000;

impl Analysis for Coincidence {
    fn about(&self) -> About {
        About {
            name: "Coincident families (Coinfinder)".into(),
            menu: "Genes".into(),
            summary: "Finds gene families that turn up together, or avoid each other, more often than chance, and says how far each just follows the backbone.".into(),
            credits: vec![
                Credit::new(
                    "Whelan FJ, Rusilowicz M, McInerney JO",
                    2020,
                    "Coinfinder: detecting significant associations and dissociations in pangenomes",
                    "Microbial Genomics 6:e000338",
                    "10.1099/mgen.0.000338",
                ),
                Credit::new(
                    "Fritz SA, Purvis A",
                    2010,
                    "Selectivity in mammalian extinction risk and threat types: a new measure of phylogenetic signal strength in binary traits",
                    "Conservation Biology 24:1042–1051",
                    "10.1111/j.1523-1739.2010.01455.x",
                ),
            ],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        vec![
            Param::choice(
                "look",
                "Look for",
                vec![TOGETHER.into(), APART.into()],
                "Which kind of pair to test for.",
            ),
            Param::choice(
                "correction",
                "Multiple tests",
                vec![BONFERRONI.into(), "No correction".into()],
                "With few genomes, no pair may survive the correction.",
            ),
            Param::number("level", "Significance level", 0.05, (0.0, 1.0), "Before any correction."),
            Param::number(
                "rare",
                "Leave out below (% of genomes)",
                5.0,
                (0.0, 50.0),
                "Families in fewer genomes than this are not tested. Rare families can't give a significant pair, and each one adds to the number of tests.",
            ),
            Param::seed(),
        ]
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let look = if options.text("look") == APART { Look::Apart } else { Look::Together };
        let corrected = options.text("correction") == BONFERRONI;
        let tested = pairs(
            &data.presence,
            look,
            options.number("level"),
            corrected,
            options.number("rare") / 100.0,
            job,
        )?;
        let (kind, verb, seen) = match look {
            Look::Together => ("found together", "are found together", "Genomes with both"),
            Look::Apart => ("avoiding each other", "avoid each other", "Genomes with only one"),
        };
        let mut notes = vec![format!(
            "{} of the {} pairs of families tested {verb} more often than chance (p at most {:.3e}{}).",
            count(tested.pairs.len()),
            count(tested.tests),
            tested.threshold,
            if corrected {
                ", after Bonferroni correction"
            } else {
                ", with no correction for the number of tests"
            }
        )];
        notes.push(format!(
            "{} families were tested. Those in every genome, and those in fewer than {}% of genomes, were left out.",
            count(tested.families.len()),
            options.number("rare")
        ));
        notes.push("These are Coinfinder's tests, which count every genome as a separate observation. Genomes that share an ancestor are not, so pairs can pass here on shared ancestry alone. Attraction and avoidance (on the backbone), in this menu, is a different method that allows for it.".into());
        if tested.pairs.is_empty() {
            notes.push("With few genomes even a perfect pair can fail the correction. Try it without, and treat what passes as leads.".into());
            let counts = data.family_counts();
            let rows = tested.families.iter().map(|&f| vec![data.families[f].clone(), counts[f].to_string()]);
            let tables = vec![Sheet::new("Families tested", &["Family", "Genomes"], rows.collect())];
            return Ok(Report {
                title: format!("Coincident families: {kind}"),
                notes,
                tables,
                ..Report::default()
            });
        }
        let groups = linked(&tested.pairs);
        let group_of: HashMap<usize, usize> = groups
            .iter()
            .enumerate()
            .flat_map(|(g, families)| families.iter().map(move |&f| (f, g)))
            .collect();
        let in_pairs: Vec<usize> = groups.iter().flatten().copied().collect();

        // Lineage dependence, for the genomes that are on the backbone.
        let on_tree = data.on_tree().ok();
        let lineage = match &on_tree {
            Some((d, tree)) => {
                match lineage_dependence(
                    tree,
                    &d.presence,
                    &in_pairs,
                    SIMULATIONS,
                    options.whole("seed") as u64,
                    job,
                ) {
                    Ok(l) => Some(l),
                    Err(why) => {
                        notes.push(format!("Lineage dependence was left out: {why}"));
                        None
                    }
                }
            }
            None => {
                notes.push("Without a backbone tree there is no telling which pairs only reflect shared ancestry. Add one from the File menu to get each family's lineage dependence.".into());
                None
            }
        };
        let d_of: HashMap<usize, f64> = lineage
            .iter()
            .flat_map(|l| in_pairs.iter().zip(l).map(|(&f, l)| (f, l.d)))
            .filter(|(_, d)| d.is_finite())
            .collect();
        if !d_of.is_empty() {
            let clumped = d_of.values().filter(|d| **d < 0.5).count();
            notes.push(format!(
                "{} of the {} families in these pairs follow the backbone closely (D below 0.5), as traits inherited down the tree do. A pair of such families may {} only because {}; pairs of families with D near 1 or above are spread across the tree, and are the stronger leads.",
                count(clumped),
                count(d_of.len()),
                if look == Look::Together { "be found together" } else { "avoid each other" },
                if look == Look::Together {
                    "both sit in the same lineages"
                } else {
                    "they sit in different lineages"
                }
            ));
        }

        let counts = data.family_counts();
        let d_text = |f: usize| d_of.get(&f).map_or(String::new(), |d| format!("{d:.3}"));
        let mut order: Vec<&Pair> = tested.pairs.iter().collect();
        order.sort_by(|x, y| x.p.total_cmp(&y.p).then((x.a, x.b).cmp(&(y.a, y.b))));
        if order.len() > PAIRS_SHOWN {
            notes.push(format!(
                "The table of pairs holds the {} with the smallest p. The linked groups and the table of families come from all of them.",
                count(PAIRS_SHOWN)
            ));
        }
        // What the backbone says of the strongest pairs: Coinfinder's tests count related genomes as
        // separate observations, and the coupling of gains and losses along the tree does not.
        let level = options.number("level");
        let checked = match &on_tree {
            Some((on, tree)) if tree.has_lengths() => {
                let strongest: Vec<(usize, usize)> = order.iter().take(CHECKED).map(|p| (p.a, p.b)).collect();
                let seed = options.whole("seed") as u64;
                let found = super::coupling::check_pairs(
                    tree,
                    &on.presence,
                    &strongest,
                    look == Look::Together,
                    &tested.families,
                    seed,
                    job,
                )?;
                let q = super::coupling::adjust(
                    &found.iter().map(|c| c.p).collect::<Vec<_>>(),
                    found.len(),
                    false,
                );
                Some((found, q))
            }
            _ => None,
        };
        let verdict = |i: usize| {
            checked.as_ref().filter(|c| i < c.0.len()).map(|(found, q)| {
                if q[i] <= level {
                    "Confirmed on the backbone"
                } else if found[i].changes.iter().any(|c| *c < FEW_CHANGES) {
                    "Follows the tree"
                } else {
                    "Not confirmed"
                }
            })
        };
        if let Some((found, _)) = &checked {
            let how_many =
                |which: &str| count((0..found.len()).filter(|&i| verdict(i) == Some(which)).count());
            notes.insert(
                1,
                format!(
                    "Checked on the backbone, the {} strongest pairs divide into {} confirmed, {} that follow the tree and {} not confirmed. Confirmed: the two families' gains and losses are coupled along the tree, at a false discovery rate of {:.0}%. Follows the tree: one of the two changed fewer than {FEW_CHANGES} times, so the pattern is what shared ancestry alone gives, and says where lineages differ, not that the genes interact. Not confirmed: both changed often enough to tell, and their changes are not coupled.",
                    count(found.len()),
                    how_many("Confirmed on the backbone"),
                    how_many("Follows the tree"),
                    how_many("Not confirmed"),
                    100.0 * level
                ),
            );
        }
        let pair_rows = order.iter().take(PAIRS_SHOWN).enumerate().map(|(i, p)| {
            let mut row = vec![
                data.families[p.a].clone(),
                data.families[p.b].clone(),
                format!("{:.3e}", p.p),
                p.seen.to_string(),
                format!("{:.1}", p.expected),
                counts[p.a].to_string(),
                counts[p.b].to_string(),
                d_text(p.a),
                d_text(p.b),
                (group_of[&p.a] + 1).to_string(),
            ];
            if let Some((found, q)) = &checked {
                row.extend(match found.get(i) {
                    Some(c) => vec![
                        verdict(i).unwrap_or_default().to_string(),
                        format!("{:.2}", c.theta),
                        format!("{:.3e}", c.p),
                        format!("{:.3e}", q[i]),
                        c.changes[0].to_string(),
                        c.changes[1].to_string(),
                    ],
                    None => vec![
                        "Not checked".to_string(),
                        String::new(),
                        String::new(),
                        String::new(),
                        String::new(),
                        String::new(),
                    ],
                });
            }
            row
        });
        let mut pair_header: Vec<String> = [
            "Family",
            "Family",
            "p",
            seen,
            "Expected by chance",
            "Genomes with the first",
            "Genomes with the second",
            "D of the first",
            "D of the second",
            "Linked group",
        ]
        .map(String::from)
        .into();
        if checked.is_some() {
            pair_header.extend(
                [
                    "On the backbone",
                    "Coupling",
                    "p on the backbone",
                    "q on the backbone",
                    "Changes of the first",
                    "Changes of the second",
                ]
                .map(String::from),
            );
        }
        let mut degree: HashMap<usize, usize> = HashMap::new();
        for p in &tested.pairs {
            *degree.entry(p.a).or_default() += 1;
            *degree.entry(p.b).or_default() += 1;
        }
        let mut family_header: Vec<String> =
            ["Family", "Linked group", "Pairs", "Genomes", "Lineage dependence (D)"].map(String::from).into();
        family_header.extend(data.family_info.columns.iter().map(|(name, _)| name.clone()));
        let family_rows = in_pairs.iter().map(|&f| {
            let mut row = vec![
                data.families[f].clone(),
                (group_of[&f] + 1).to_string(),
                degree[&f].to_string(),
                counts[f].to_string(),
                d_text(f),
            ];
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f].clone()));
            row
        });
        let group_rows = groups.iter().enumerate().map(|(g, families)| {
            let names: Vec<&str> = families.iter().map(|&f| data.families[f].as_str()).collect();
            vec![(g + 1).to_string(), families.len().to_string(), names.join(", ")]
        });

        // The network of the strongest pairs, coloured by linked group.
        let mut strongest: Vec<&Pair> = tested.pairs.iter().collect();
        strongest.sort_by(|a, b| a.p.total_cmp(&b.p));
        strongest.truncate(super::coupling::EDGES_DRAWN);
        let (mut node_of, mut nodes, mut edges) = (HashMap::new(), vec![], vec![]);
        for p in strongest {
            let ends = [p.a, p.b].map(|f| {
                *node_of.entry(f).or_insert_with(|| {
                    let said: Vec<&str> = data
                        .family_info
                        .columns
                        .iter()
                        .map(|(_, v)| v[f].as_str())
                        .filter(|v| !v.is_empty())
                        .collect();
                    let detail =
                        format!("{}\nIn {} of {} genomes", said.join(", "), counts[f], data.genomes.len());
                    nodes.push(crate::plot::NetNode {
                        name: data.families[f].clone(),
                        detail: detail.trim().to_string(),
                        cluster: Some(group_of[&f]),
                    });
                    nodes.len() - 1
                })
            });
            edges.push((ends[0], ends[1], look == Look::Together));
        }
        let clusters = (0..groups.len()).map(|g| format!("Group {} ({})", g + 1, groups[g].len())).collect();
        let network = crate::plot::Network::new(nodes, edges, clusters, options.whole("seed") as u64);

        // The picture: who has the families of each linked group, in backbone order when there is one.
        let shown = on_tree.as_ref().map_or(data, |(d, _)| d);
        // Within a group, the commonest families first, and families with the same pattern side by side.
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
        let heat = Heat {
            tree: on_tree.as_ref().map(|(_, t)| t.clone()),
            genomes: shown.genomes.clone(),
            groups: groups.iter().enumerate().map(|(g, f)| (format!("Group {}", g + 1), f.len())).collect(),
            cells: shown.presence.pick(&columns).transpose(),
            pairs: false,
            marks: None,
        };
        let largest = groups.iter().enumerate().take(20).map(|(g, families)| Ranked {
            name: format!("Group {}", g + 1),
            value: families.len() as f64,
            detail: String::new(),
        });
        notes.insert(
            1,
            format!(
                "They join {} families into {} linked group{}, the largest of {}.",
                count(in_pairs.len()),
                count(groups.len()),
                if groups.len() == 1 { "" } else { "s" },
                count(groups[0].len())
            ),
        );
        Ok(Report {
            title: format!("Coincident families: {kind}"),
            notes,
            files: vec![("coincident_families_network.graphml".into(), network.graphml().into_bytes())],
            plots: vec![
                ("Network".into(), Box::new(network)),
                ("Who has the linked groups".into(), Box::new(heat)),
                (
                    "Sizes of the linked groups".into(),
                    Box::new(Ranking { label: "Families in the group".into(), rows: largest.collect() }),
                ),
            ],
            tables: vec![
                Sheet { name: "Pairs".into(), header: pair_header, rows: pair_rows.collect() },
                Sheet { name: "Families".into(), header: family_header, rows: family_rows.collect() },
                Sheet::new("Linked groups", &["Group", "Families", "Which"], group_rows.collect()),
            ],
            ..Report::default()
        })
    }
}

use std::collections::HashMap;

/// The most pairs checked on the backbone: the strongest.
const CHECKED: usize = 20_000;
/// With fewer gains and losses than this, a family's pattern is what the tree alone gives.
const FEW_CHANGES: usize = 5;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Look {
    Together,
    Apart,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pair {
    pub a: usize,
    pub b: usize,
    pub p: f64,
    /// Genomes with both families, or with only one of them when looking for avoidance.
    pub seen: usize,
    pub expected: f64,
}

pub struct Tested {
    /// The families that were neither too rare nor in every genome.
    pub families: Vec<usize>,
    pub tests: usize,
    /// The p-value a pair had to reach.
    pub threshold: f64,
    pub pairs: Vec<Pair>,
}

/// Tests every pair of families, and keeps the pairs that pass.
///
/// If two families were independent, the chance of a genome having both is the product of their
/// frequencies, and the chance of it having exactly one follows in the same way. The test is of whether
/// the number of such genomes is larger than a binomial with that chance allows.
pub fn pairs(
    presence: &BitMatrix,
    look: Look,
    level: f64,
    bonferroni: bool,
    rare: f64,
    job: &Job,
) -> Result<Tested> {
    let n = presence.cols();
    let counts: Vec<usize> = (0..presence.rows()).map(|f| presence.count(f)).collect();
    let families: Vec<usize> = (0..presence.rows())
        .filter(|&f| counts[f] < n && counts[f] as f64 >= rare * n as f64 && counts[f] > 0)
        .collect();
    let tests = families.len() * families.len().saturating_sub(1) / 2;
    let threshold = if bonferroni { level / tests.max(1) as f64 } else { level };
    let factorials = log_factorials(n);
    let done = AtomicU32::new(0);
    let found = (0..families.len())
        .into_par_iter()
        .map(|i| {
            job.step(done.fetch_add(1, Relaxed) as usize, families.len())?;
            let (a, pa) = (families[i], counts[families[i]] as f64 / n as f64);
            let mut row = vec![];
            for &b in &families[i + 1..] {
                let pb = counts[b] as f64 / n as f64;
                let both: u32 =
                    presence.row(a).iter().zip(presence.row(b)).map(|(x, y)| (x & y).count_ones()).sum();
                let (seen, chance) = match look {
                    Look::Together => (both as usize, pa * pb),
                    Look::Apart => {
                        (counts[a] + counts[b] - 2 * both as usize, pa * (1.0 - pb) + pb * (1.0 - pa))
                    }
                };
                let p = at_least(seen, n, chance, &factorials);
                if p <= threshold {
                    row.push(Pair { a, b, p, seen, expected: chance * n as f64 });
                }
            }
            Ok(row)
        })
        .collect::<Result<Vec<_>>>()?;
    let pairs: Vec<Pair> = found.into_iter().flatten().collect();
    if pairs.len() > MOST_PAIRS {
        return Err(format!(
            "{} pairs passed, too many to make sense of. Use the Bonferroni correction or a stricter level.",
            count(pairs.len())
        ));
    }
    Ok(Tested { families, tests, threshold, pairs })
}

/// The logarithm of every factorial up to n!.
fn log_factorials(n: usize) -> Vec<f64> {
    let mut total = 0.0;
    std::iter::once(0.0)
        .chain((1..=n).map(|i| {
            total += (i as f64).ln();
            total
        }))
        .collect()
}

/// The chance of `k` or more successes in `n` tries that each succeed with chance `p`.
pub fn at_least(k: usize, n: usize, p: f64, factorials: &[f64]) -> f64 {
    if k == 0 {
        return 1.0;
    }
    let exactly = |j: usize| {
        (factorials[n] - factorials[j] - factorials[n - j]
            + j as f64 * p.ln()
            + (n - j) as f64 * (1.0 - p).ln())
        .exp()
    };
    let odds = p / (1.0 - p);
    // Add up whichever tail is the shorter, one term from the last.
    if k as f64 > n as f64 * p {
        let (mut term, mut total) = (exactly(k), 0.0);
        for j in k..=n {
            total += term;
            if term < total * 1e-17 {
                break;
            }
            term *= (n - j) as f64 / (j + 1) as f64 * odds;
        }
        total
    } else {
        let (mut term, mut total) = (exactly(k - 1), 0.0);
        for j in (0..k).rev() {
            total += term;
            if term < total * 1e-17 || j == 0 {
                break;
            }
            term *= j as f64 / (n - j + 1) as f64 / odds;
        }
        (1.0 - total).max(0.0)
    }
}

/// Families joined through any chain of pairs, largest group first.
pub fn linked(pairs: &[Pair]) -> Vec<Vec<usize>> {
    let mut parent: HashMap<usize, usize> = HashMap::new();
    fn top(parent: &mut HashMap<usize, usize>, x: usize) -> usize {
        let up = *parent.entry(x).or_insert(x);
        if up == x {
            return x;
        }
        let root = top(parent, up);
        parent.insert(x, root);
        root
    }
    for p in pairs {
        let (a, b) = (top(&mut parent, p.a), top(&mut parent, p.b));
        parent.insert(a.max(b), a.min(b));
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut families: Vec<usize> = parent.keys().copied().collect();
    families.sort_unstable();
    for f in families {
        groups.entry(top(&mut parent, f)).or_default().push(f)
    }
    let mut groups: Vec<Vec<usize>> = groups.into_values().collect();
    groups.sort_by(|a, b| b.len().cmp(&a.len()).then(a[0].cmp(&b[0])));
    groups
}

/// How far a family's distribution follows the tree.
#[derive(Clone, Debug, PartialEq)]
pub struct Lineage {
    /// About 0 for a trait inherited down the tree by Brownian motion, about 1 for one scattered at
    /// random, below 0 for one more clumped than that, above 1 for one more evenly spread.
    pub d: f64,
    /// The sum of differences between sister clades, and what it averages for the same number of genomes
    /// scattered at random and inherited by Brownian motion.
    pub observed: f64,
    pub random: f64,
    pub brownian: f64,
}

/// A fully resolved tree laid out for adding up differences between sister clades.
struct Sisters {
    /// For each node, its two children, or nothing at a tip.
    children: Vec<Option<[usize; 2]>>,
    length: Vec<f64>,
    /// For each node that is a tip, which genome it is.
    genome: Vec<usize>,
    parent: Vec<usize>,
}

impl Sisters {
    fn of(tree: &Tree) -> Result<Self> {
        let known: Vec<f64> =
            tree.nodes.iter().skip(1).filter_map(|n| n.length).filter(|l| *l > 0.0).collect();
        if known.is_empty() {
            return Err("the backbone has no branch lengths.".into());
        }
        // A branch of no length would make its clade count for everything; give it a sliver.
        let sliver = known.iter().sum::<f64>() / known.len() as f64 * 1e-6;
        let mut genome = vec![0; tree.nodes.len()];
        tree.tips().enumerate().for_each(|(i, t)| genome[t] = i);
        let children = tree
            .nodes
            .iter()
            .map(|n| match n.children[..] {
                [] => Ok(None),
                [a, b] => Ok(Some([a, b])),
                _ => {
                    Err("the backbone has to be fully resolved, with two branches at every fork.".to_string())
                }
            })
            .collect::<Result<_>>()?;
        Ok(Self {
            children,
            length: tree.nodes.iter().map(|n| n.length.unwrap_or(0.0).max(sliver)).collect(),
            parent: tree.nodes.iter().map(|n| n.parent.unwrap_or(0)).collect(),
            genome,
        })
    }

    /// Works a value out for every fork as independent contrasts do (Felsenstein 1985), and adds up how
    /// much the two sides of each fork differ.
    fn differences(&self, has: impl Fn(usize) -> bool) -> f64 {
        let n = self.children.len();
        let (mut value, mut length, mut total) = (vec![0.0f64; n], self.length.clone(), 0.0);
        for node in (0..n).rev() {
            match self.children[node] {
                None => value[node] = if has(self.genome[node]) { 1.0 } else { 0.0 },
                Some([a, b]) => {
                    total += (value[a] - value[b]).abs();
                    value[node] =
                        (value[a] / length[a] + value[b] / length[b]) / (1.0 / length[a] + 1.0 / length[b]);
                    length[node] += length[a] * length[b] / (length[a] + length[b]);
                }
            }
        }
        total
    }
}

/// Fritz and Purvis's D for some of the families. `presence` has its genomes in the order of the tree's tips.
///
/// What a family is compared with depends only on how many genomes have it, so the simulations are done
/// once for each such number and shared.
pub fn lineage_dependence(
    tree: &Tree,
    presence: &BitMatrix,
    families: &[usize],
    simulations: usize,
    seed: u64,
    job: &Job,
) -> Result<Vec<Lineage>> {
    let sisters = Sisters::of(tree)?;
    let tips = presence.cols();
    let mut sizes: Vec<usize> = families.iter().map(|&f| presence.count(f)).collect();
    sizes.sort_unstable();
    sizes.dedup();
    let done = AtomicU32::new(0);
    let sums = (0..simulations)
        .into_par_iter()
        .map(|s| {
            job.step(done.fetch_add(1, Relaxed) as usize, simulations)?;
            let mut rng = Random::stream(seed, s);
            // Scattered at random: the first so many genomes of a shuffle.
            let mut shuffled: Vec<usize> = (0..tips).collect();
            rng.shuffle(&mut shuffled);
            // Inherited: a trait that wanders down the tree, present in the genomes where it ends up highest.
            let mut trait_at = vec![0.0; sisters.children.len()];
            for node in 1..trait_at.len() {
                trait_at[node] =
                    trait_at[sisters.parent[node]] + normal(&mut rng) * sisters.length[node].sqrt();
            }
            let mut ranked: Vec<(f64, usize)> = (0..trait_at.len())
                .filter(|&n| sisters.children[n].is_none())
                .map(|n| (trait_at[n], sisters.genome[n]))
                .collect();
            ranked.sort_by(|a, b| b.0.total_cmp(&a.0));
            let mut place = [vec![0; tips], vec![0; tips]];
            shuffled.iter().enumerate().for_each(|(i, &g)| place[0][g] = i);
            ranked.iter().enumerate().for_each(|(i, &(_, g))| place[1][g] = i);
            Ok(sizes
                .iter()
                .map(|&k| place.each_ref().map(|p| sisters.differences(|g| p[g] < k)))
                .collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>>>()?;
    let mean =
        |size: usize, which: usize| sums.iter().map(|s| s[size][which]).sum::<f64>() / simulations as f64;
    Ok(families
        .iter()
        .map(|&f| {
            let size = sizes.binary_search(&presence.count(f)).expect("every size was simulated");
            let (observed, random, brownian) =
                (sisters.differences(|g| presence.get(f, g)), mean(size, 0), mean(size, 1));
            Lineage { d: (observed - brownian) / (random - brownian), observed, random, brownian }
        })
        .collect())
}

/// A number from the bell curve (Box and Muller 1958).
fn normal(rng: &mut Random) -> f64 {
    let unit = |rng: &mut Random| ((rng.bits() >> 11) as f64 + 0.5) / (1u64 << 53) as f64;
    (-2.0 * unit(rng).ln()).sqrt() * (std::f64::consts::TAU * unit(rng)).cos()
}
