//! Predicts something about a genome from its genes, and says which genes the prediction leans on.
use super::groups::{dense, known_groups, needs_columns};
use super::random::Random;
use super::*;
use crate::{
    data::BitMatrix,
    plot::{Grid, Ranked, Ranking},
    tree::Tree,
};
use rayon::prelude::*;
use std::collections::HashMap;

pub struct RandomForest;

const BACKBONE: &str = "Backbone tree";
const NONE: &str = "Not known";

impl Analysis for RandomForest {
    fn about(&self) -> About {
        About {
            name: "Random forest".into(),
            menu: "Genomes".into(),
            summary: "Predicts a genome's group from its genes, and ranks the genes that matter most.".into(),
            credits: vec![
                Credit::new(
                    "Breiman L",
                    2001,
                    "Random forests",
                    "Machine Learning 45:5–32",
                    "10.1023/A:1010933404324",
                ),
                Credit::new(
                    "Beavan AJS, Domingo-Sananes MR, McInerney JO",
                    2026,
                    "PanForest: predicting genes in genomes using random forests",
                    "Bioinformatics 42(1)",
                    "10.1093/bioinformatics/btag005",
                ),
            ],
        }
    }

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        let mut lineages = vec![];
        if data.tree.is_some() {
            lineages.push(BACKBONE.to_string())
        }
        lineages.extend(columns(data));
        lineages.push(NONE.into());
        vec![
            Param::choice("group", "Predict", columns(data), "What to predict from gene content."),
            Param::choice(
                "lineages",
                "Lineages from",
                lineages,
                "Close relatives share genes whatever their group, so whole lineages are held out together to test the forest fairly.",
            ),
            Param::whole(
                "clades",
                "Lineages on the backbone",
                10,
                (2, 1000),
                "How many lineages to cut the backbone into.",
            ),
            Param::whole("folds", "Folds", 5, (2, 20), "The genomes are held out in this many batches."),
            Param::whole("trees", "Trees", 500, (50, 10_000), "More trees give steadier importances."),
            Param::seed(),
        ]
    }

    fn needs(&self, data: &Pangenome) -> Option<String> {
        needs_columns(data)
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let (column, lineages) = (options.text("group"), options.text("lineages"));
        if column == lineages {
            return Err(format!("{column} can't be both the thing to predict and the lineages to hold out."));
        }
        let (mut data, mut groups, mut notes) = known_groups(data, column)?;
        if lineages == BACKBONE && data.tree.is_some() {
            let before = data.genomes.len();
            data = data.on_tree()?.0;
            groups = data.groups(column)?;
            if data.genomes.len() < before {
                notes.push(format!(
                    "{} genomes that aren't in the backbone were left out.",
                    before - data.genomes.len()
                ))
            }
        }
        let (of, k, n) = (dense(&groups), groups.names.len(), data.genomes.len());
        let (trees, seed, folds) =
            (options.whole("trees"), options.whole("seed") as u64, options.whole("folds").min(n));
        let features = Features::of(&data.presence);
        if features.patterns.is_empty() {
            return Err("Every genome has the same genes, so there is nothing to learn from.".into());
        }

        let random = cross_validate(&features, &of, k, &random_folds(n, folds, seed), trees, seed, job)?;
        let relatives = match (lineages, &data.tree) {
            (BACKBONE, Some(tree)) => Some(clades(tree, options.whole("clades"))),
            _ => {
                data.groups(lineages).ok().map(|g| g.of.iter().map(|x| x.unwrap_or(g.names.len())).collect())
            }
        };
        let fair = match &relatives {
            Some(r) => Some(cross_validate(&features, &of, k, &folds_of_groups(r, folds), trees, seed, job)?),
            None => None,
        };
        let forest = Forest::grow(&features, &of, k, trees, seed, job)?;

        let percent = |x: f64| format!("{:.0}%", 100.0 * x);
        let score = |guess: &[usize]| balanced_accuracy(&of, guess, k);
        let chance = 1.0 / k as f64;
        let verdict = match &fair {
            Some(f) => format!(
                "Tested on lineages it had never seen, the forest gets {column} right {} of the time (balanced accuracy). Tested on genomes held out at random it gets {}. Guessing gives {}.",
                percent(score(f)),
                percent(score(&random)),
                percent(chance)
            ),
            None => format!(
                "Tested on genomes held out at random, the forest gets {column} right {} of the time (balanced accuracy). Guessing gives {}. Without lineages to hold out, this score can be inflated by close relatives.",
                percent(score(&random)),
                percent(chance)
            ),
        };
        notes.insert(0, verdict);
        if fair.as_ref().is_some_and(|f| score(&random) - score(f) > 0.1) {
            notes.insert(
                1,
                "The gap between the two scores means the forest is partly recognising relatives.".into(),
            );
        }
        let guess = fair.as_ref().unwrap_or(&random);
        let sizes = groups.sizes();
        let called: Vec<Vec<usize>> = (0..k)
            .map(|truth| {
                (0..k)
                    .map(|g| of.iter().zip(guess).filter(|&(&t, &x)| t == truth && x == g).count())
                    .collect()
            })
            .collect();
        let confusion = (0..k).map(|truth| {
            std::iter::once(groups.names[truth].clone())
                .chain(called[truth].iter().map(usize::to_string))
                .collect()
        });
        let predictions = Grid {
            down: format!("True {column}"),
            across: format!(
                "What the forest called it ({})",
                if fair.is_some() { "lineages it had never seen" } else { "genomes held out at random" }
            ),
            rows: groups.names.iter().zip(&sizes).map(|(g, n)| format!("{g} ({n})")).collect(),
            columns: groups.names.clone(),
            cells: (0..k)
                .map(|t| {
                    let cell = |&n: &usize| {
                        let share = n as f64 / sizes[t] as f64;
                        (share, format!("{n} ({:.0}%)", 100.0 * share))
                    };
                    called[t].iter().map(cell).collect()
                })
                .collect(),
        };
        // The group each is hardest to tell apart from, for the summary.
        let worst = (0..k)
            .filter(|&t| sizes[t] > 0)
            .min_by(|&a, &b| {
                let recall = |t: usize| called[t][t] as f64 / sizes[t] as f64;
                recall(a).total_cmp(&recall(b))
            })
            .expect("there are groups");
        if called[worst][worst] < sizes[worst] {
            let other = (0..k).filter(|&g| g != worst).max_by_key(|&g| called[worst][g]).expect("two groups");
            notes.insert(
                1,
                format!(
                    "It does worst on {}: {} of {} right, most often mistaken for {}.",
                    groups.names[worst], called[worst][worst], sizes[worst], groups.names[other]
                ),
            );
        }
        let mut confusion_header = vec![format!("True {column}")];
        confusion_header.extend(groups.names.iter().map(|g| format!("Called {g}")));

        let ranked = forest.ranked();
        let has = |family: usize, g: usize| {
            data.presence.ones(family).filter(|&i| of[i] == g).count() as f64 / sizes[g] as f64
        };
        let share = |family: usize, g: usize| format!("{:.0}", 100.0 * has(family, g));
        let twins: HashMap<usize, usize> =
            features.families.iter().flat_map(|f| f.iter().map(move |&x| (x, f.len() - 1))).collect();
        let rows = ranked.iter().filter(|(_, i)| *i > 0.0).map(|&(f, importance)| {
            let mut row = vec![data.families[f].clone(), format!("{importance:.5}"), twins[&f].to_string()];
            row.extend((0..k).map(|g| share(f, g)));
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f].clone()));
            row
        });
        let mut header =
            vec!["Family".to_string(), "Importance".into(), "Families with the same pattern".into()];
        header.extend(groups.names.iter().map(|g| format!("% of {g}")));
        header.extend(data.family_info.columns.iter().map(|(name, _)| name.clone()));
        let product = data.family_info.column("Product");
        let leading: Vec<(usize, f64)> = ranked.iter().take(20).filter(|(_, i)| *i > 0.0).copied().collect();
        let top = leading.iter().map(|&(f, value)| Ranked {
            name: data.families[f].clone(),
            value,
            detail: product.map_or(String::new(), |p| p[f].clone()),
        });
        let carried = Grid {
            down: "Most important families, most important first".into(),
            across: format!("Share of each {column}'s genomes that have the family"),
            rows: leading.iter().map(|&(f, _)| data.families[f].clone()).collect(),
            columns: groups.names.clone(),
            cells: leading
                .iter()
                .map(|&(f, _)| (0..k).map(|g| (has(f, g), format!("{:.0}%", 100.0 * has(f, g)))).collect())
                .collect(),
        };
        notes.push(
            "A family is important when shuffling it among the genomes makes the forest's predictions worse. That shows the forest leans on it, not that it causes the difference: a family carried by one lineage can stand in for everything else that lineage has.".into(),
        );
        Ok(Report {
            title: format!("Random forest for {column}"),
            notes,
            plots: vec![
                ("Predictions".into(), Box::new(predictions)),
                (
                    "Most important families".into(),
                    Box::new(Ranking {
                        label: "Importance (drop in accuracy when shuffled)".into(),
                        rows: top.collect(),
                    }),
                ),
                ("Who carries them".into(), Box::new(carried)),
            ],
            tables: vec![
                Sheet { name: "Importance".into(), header, rows: rows.collect() },
                Sheet {
                    name: "Held-out predictions".into(),
                    header: confusion_header,
                    rows: confusion.collect(),
                },
            ],
            ..Report::default()
        })
    }
}

/// Distinct presence patterns, so genes that always travel together count once.
pub struct Features {
    patterns: Vec<Vec<u64>>,
    /// The families that share each pattern.
    families: Vec<Vec<usize>>,
}

impl Features {
    pub fn of(presence: &BitMatrix) -> Self {
        let mut seen: HashMap<&[u64], usize> = HashMap::new();
        let (mut patterns, mut families): (Vec<Vec<u64>>, Vec<Vec<usize>>) = (vec![], vec![]);
        for f in (0..presence.rows()).filter(|&f| (1..presence.cols()).contains(&presence.count(f))) {
            let next = patterns.len();
            let i = *seen.entry(presence.row(f)).or_insert(next);
            if i == next {
                patterns.push(presence.row(f).to_vec());
                families.push(vec![])
            }
            families[i].push(f);
        }
        Self { patterns, families }
    }
    fn has(&self, pattern: usize, genome: usize) -> bool {
        self.patterns[pattern][genome / 64] >> (genome % 64) & 1 == 1
    }
}

enum Step {
    Ask { pattern: usize, absent: usize, present: usize },
    Say(usize),
}

pub struct Forest {
    trees: Vec<Vec<Step>>,
    groups: usize,
    /// For each family, how much accuracy falls when its pattern is shuffled.
    importance: Vec<(usize, f64)>,
}

impl Forest {
    pub fn grow(
        x: &Features,
        of: &[usize],
        groups: usize,
        trees: usize,
        seed: u64,
        job: &Job,
    ) -> Result<Self> {
        Self::grow_on(x, of, groups, &(0..of.len()).collect::<Vec<_>>(), trees, seed, job)
    }

    /// Learns from the genomes in `rows` alone.
    fn grow_on(
        x: &Features,
        of: &[usize],
        groups: usize,
        rows: &[usize],
        trees: usize,
        seed: u64,
        job: &Job,
    ) -> Result<Self> {
        let members: Vec<Vec<usize>> = (0..groups)
            .map(|g| rows.iter().copied().filter(|&i| of[i] == g).collect::<Vec<_>>())
            .filter(|m| !m.is_empty())
            .collect();
        let done = AtomicU32::new(0);
        let grown = (0..trees)
            .into_par_iter()
            .map(|t| {
                job.step(done.fetch_add(1, Relaxed) as usize, trees)?;
                let mut rng = Random::stream(seed, t);
                // Every group is drawn equally often, so a large group can't swamp a small one.
                let sample: Vec<usize> = rows
                    .iter()
                    .map(|_| {
                        let m = &members[rng.below(members.len())];
                        m[rng.below(m.len())]
                    })
                    .collect();
                let tree = grow_tree(x, of, groups, sample.clone(), &mut rng);
                let mut left_out = rows.to_vec();
                left_out.retain(|i| !sample.contains(i));
                let drops = shuffled_drops(x, of, &members, &tree, &left_out, &mut rng);
                Ok((tree, drops))
            })
            .collect::<Result<Vec<_>>>()?;
        let mut total = vec![0.0; x.patterns.len()];
        for (pattern, drop) in grown.iter().flat_map(|(_, d)| d) {
            total[*pattern] += drop / trees as f64
        }
        let importance =
            x.families.iter().zip(&total).flat_map(|(f, &t)| f.iter().map(move |&f| (f, t))).collect();
        Ok(Self { trees: grown.into_iter().map(|(t, _)| t).collect(), groups, importance })
    }

    /// Families from most to least important.
    pub fn ranked(&self) -> Vec<(usize, f64)> {
        let mut r = self.importance.clone();
        r.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        r
    }

    fn predict(&self, x: &Features, genome: usize) -> usize {
        let mut votes = vec![0; self.groups];
        for t in &self.trees {
            votes[follow(t, |p| x.has(p, genome))] += 1
        }
        (0..self.groups).max_by_key(|&g| (votes[g], std::cmp::Reverse(g))).expect("there are groups")
    }
}

/// Walks down a tree, asking whether each pattern is present.
fn follow(tree: &[Step], has: impl Fn(usize) -> bool) -> usize {
    let mut at = 0;
    loop {
        match tree[at] {
            Step::Say(group) => return group,
            Step::Ask { pattern, absent, present } => at = if has(pattern) { present } else { absent },
        }
    }
}

fn grow_tree(x: &Features, of: &[usize], groups: usize, sample: Vec<usize>, rng: &mut Random) -> Vec<Step> {
    let tries = (x.patterns.len() as f64).sqrt().ceil() as usize;
    let mut order: Vec<usize> = (0..x.patterns.len()).collect();
    let mut tree = vec![Step::Say(0)];
    let mut todo = vec![(0, sample)];
    while let Some((at, genomes)) = todo.pop() {
        let mut counts = vec![0usize; groups];
        for &g in &genomes {
            counts[of[g]] += 1
        }
        tree[at] = Step::Say(
            (0..groups).max_by_key(|&g| (counts[g], std::cmp::Reverse(g))).expect("there are groups"),
        );
        if counts.iter().filter(|&&c| c > 0).count() < 2 {
            continue;
        }
        // Look at a random handful of patterns, or more until one of them splits these genomes.
        let mut best: Option<(f64, usize)> = None;
        for tried in 0..order.len() {
            if tried >= tries && best.is_some() {
                break;
            }
            let pick = tried + rng.below(order.len() - tried);
            order.swap(tried, pick);
            let pattern = order[tried];
            let mut with = vec![0usize; groups];
            for &g in &genomes {
                if x.has(pattern, g) {
                    with[of[g]] += 1
                }
            }
            let size: usize = with.iter().sum();
            if size == 0 || size == genomes.len() {
                continue;
            }
            let purity = |c: &mut dyn Iterator<Item = usize>, n: usize| {
                c.map(|c| (c * c) as f64).sum::<f64>() / n as f64
            };
            let score = purity(&mut with.iter().copied(), size)
                + purity(&mut counts.iter().zip(&with).map(|(a, b)| a - b), genomes.len() - size);
            if best.is_none_or(|(b, _)| score > b) {
                best = Some((score, pattern))
            }
        }
        let Some((_, pattern)) = best else { continue };
        let (present, absent): (Vec<usize>, Vec<usize>) =
            genomes.into_iter().partition(|&g| x.has(pattern, g));
        let next = tree.len();
        tree[at] = Step::Ask { pattern, absent: next, present: next + 1 };
        tree.extend([Step::Say(0), Step::Say(0)]);
        todo.extend([(next, absent), (next + 1, present)]);
    }
    tree
}

/// How much worse one tree does on genomes it didn't see when each pattern it uses is shuffled.
fn shuffled_drops(
    x: &Features,
    of: &[usize],
    members: &[Vec<usize>],
    tree: &[Step],
    left_out: &[usize],
    rng: &mut Random,
) -> Vec<(usize, f64)> {
    let size: HashMap<usize, f64> = members.iter().map(|m| (of[m[0]], m.len() as f64)).collect();
    let weights: f64 = left_out.iter().map(|&g| 1.0 / size[&of[g]]).sum();
    if left_out.is_empty() {
        return vec![];
    }
    let right = |guess: &dyn Fn(usize) -> usize| {
        (0..left_out.len())
            .filter(|&i| guess(i) == of[left_out[i]])
            .map(|i| 1.0 / size[&of[left_out[i]]])
            .sum::<f64>()
            / weights
    };
    let before = right(&|i| follow(tree, |p| x.has(p, left_out[i])));
    let mut used: Vec<usize> = tree
        .iter()
        .filter_map(|s| if let Step::Ask { pattern, .. } = s { Some(*pattern) } else { None })
        .collect();
    used.sort_unstable();
    used.dedup();
    used.into_iter()
        .map(|pattern| {
            let mut shuffled: Vec<bool> = left_out.iter().map(|&g| x.has(pattern, g)).collect();
            rng.shuffle(&mut shuffled);
            let after =
                right(&|i| follow(tree, |p| if p == pattern { shuffled[i] } else { x.has(p, left_out[i]) }));
            (pattern, before - after)
        })
        .collect()
}

/// Predicts each genome with a forest that never saw its fold.
pub fn cross_validate(
    x: &Features,
    of: &[usize],
    groups: usize,
    folds: &[usize],
    trees: usize,
    seed: u64,
    job: &Job,
) -> Result<Vec<usize>> {
    let mut guess = vec![0; of.len()];
    for fold in 0..=folds.iter().copied().max().unwrap_or(0) {
        let train: Vec<usize> = (0..of.len()).filter(|&i| folds[i] != fold).collect();
        if train.is_empty() {
            return Err(
                "There is only one lineage, so nothing is left to learn from when it is held out.".into()
            );
        }
        let forest = Forest::grow_on(x, of, groups, &train, trees, seed + 1 + fold as u64, job)?;
        for i in (0..of.len()).filter(|&i| folds[i] == fold) {
            guess[i] = forest.predict(x, i)
        }
    }
    Ok(guess)
}

pub fn random_folds(genomes: usize, folds: usize, seed: u64) -> Vec<usize> {
    let mut f: Vec<usize> = (0..genomes).map(|i| i % folds).collect();
    Random::new(seed).shuffle(&mut f);
    f
}

/// Puts whole groups into folds, largest first, keeping the folds as even as possible.
pub fn folds_of_groups(groups: &[usize], folds: usize) -> Vec<usize> {
    let mut sizes: BTreeMap<usize, usize> = BTreeMap::new();
    for &g in groups {
        *sizes.entry(g).or_default() += 1
    }
    let mut largest: Vec<(usize, usize)> = sizes.into_iter().collect();
    largest.sort_by_key(|&(g, size)| (std::cmp::Reverse(size), g));
    let mut filled = vec![0; folds.min(largest.len()).max(1)];
    let mut fold_of = HashMap::new();
    for (g, size) in largest {
        let emptiest = (0..filled.len()).min_by_key(|&f| (filled[f], f)).expect("there are folds");
        filled[emptiest] += size;
        fold_of.insert(g, emptiest);
    }
    groups.iter().map(|g| fold_of[g]).collect()
}

/// Cuts a tree into about this many clades by splitting whichever clade is deepest. One number per tip, in order.
pub fn clades(tree: &Tree, wanted: usize) -> Vec<usize> {
    let lengths = tree.has_lengths();
    let mut depth = vec![0.0f64; tree.nodes.len()];
    for n in (1..tree.nodes.len()).rev() {
        let p = tree.nodes[n].parent.expect("only the root has no parent");
        depth[p] = depth[p].max(depth[n] + if lengths { tree.nodes[n].length.unwrap_or(0.0) } else { 1.0 });
    }
    let mut open = vec![0];
    while open.len() < wanted {
        let Some(deepest) = (0..open.len())
            .filter(|&i| !tree.is_tip(open[i]))
            .max_by(|&a, &b| depth[open[a]].total_cmp(&depth[open[b]]))
        else {
            break;
        };
        let node = open.swap_remove(deepest);
        open.extend(&tree.nodes[node].children);
    }
    let mut clade = vec![usize::MAX; tree.nodes.len()];
    for (i, &n) in open.iter().enumerate() {
        clade[n] = i
    }
    for n in 1..tree.nodes.len() {
        if clade[n] == usize::MAX {
            clade[n] = clade[tree.nodes[n].parent.expect("only the root has no parent")]
        }
    }
    tree.tips().map(|t| clade[t]).collect()
}

/// The share of genomes called correctly, averaged over groups so that each counts equally.
pub fn balanced_accuracy(truth: &[usize], guess: &[usize], groups: usize) -> f64 {
    let shares: Vec<f64> = (0..groups)
        .filter_map(|g| {
            let of: Vec<usize> = (0..truth.len()).filter(|&i| truth[i] == g).collect();
            (!of.is_empty()).then(|| of.iter().filter(|&&i| guess[i] == g).count() as f64 / of.len() as f64)
        })
        .collect();
    shares.iter().sum::<f64>() / shares.len() as f64
}
