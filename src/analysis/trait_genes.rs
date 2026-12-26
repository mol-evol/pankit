//! Which gene families go with a trait of the genomes: what Scoary is used for (pan-GWAS).
//!
//! Scoary (Brynildsrud et al. 2016) has two steps: Fisher's exact test of each family against the trait,
//! which counts related genomes as separate observations, and a pairwise comparisons test on the tree for
//! the families that pass. The first step is reproduced here. In place of the second, the trait is treated
//! as one more character gained and lost along the backbone, and its coupling to each family is tested as in
//! [`super::coupling`]: one likelihood ratio for every family, with no search over pairings of genomes.
use super::coupling::{
    FDR, Rates, Shape, adjust, chance_above, fit_coupling, fit_family, log_factorials, units,
};
use super::groups::{known_groups, needs_columns};
use super::pyseer::{Fixed, Mixed, Structure};
use super::scoary::{Pairs, pairwise};
use super::treewas::treewas;
use super::*;
use crate::{
    data::{BitMatrix, Groups},
    plot::{Across, Heat, Scatter, count},
};
use rayon::prelude::*;

pub struct TraitGenes;

const POINTS_SHOWN: usize = 6000;
const ROWS_SHOWN: usize = 100_000;
const DRAWN_FOR_EACH: usize = 12;
/// A value of the trait is tested when at least this many genomes have it, and as many don't.
const FEWEST: usize = 3;

impl Analysis for TraitGenes {
    fn about(&self) -> About {
        About {
            name: "Genes associated with a trait".into(),
            menu: "Genes".into(),
            summary: "Scores every gene family for association with each value of a trait, as Scoary does (pan-GWAS). Fisher's exact test is Scoary's; with a backbone, the family and the trait are also followed along the tree, so that an association owed to shared ancestry alone does not pass.".into(),
            credits: vec![
                Credit::new(
                    "Brynildsrud O, Bohlin J, Scheffer L, Eldholm V",
                    2016,
                    "Rapid scoring of genes in microbial pan-genome-wide association studies with Scoary",
                    "Genome Biology 17:238",
                    "10.1186/s13059-016-1108-8",
                ),
                Credit::new(
                    "Collins C, Didelot X",
                    2018,
                    "A phylogenetic method to perform genome-wide association studies in microbes that accounts for population structure and recombination",
                    "PLoS Computational Biology 14:e1005958",
                    "10.1371/journal.pcbi.1005958",
                ),
                Credit::new(
                    "Lees JA, Galardini M, Bentley SD, Weiser JN, Corander J",
                    2018,
                    "pyseer: a comprehensive tool for microbial pangenome-wide association studies",
                    "Bioinformatics 34:4310–4312",
                    "10.1093/bioinformatics/bty539",
                ),
                Credit::new(
                    "Pagel M",
                    1994,
                    "Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters",
                    "Proceedings of the Royal Society B 255:37–45",
                    "10.1098/rspb.1994.0006",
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

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        vec![
            Param::choice(
                "group",
                "Trait",
                columns(data),
                "Each value in this column is tested against all the others.",
            ),
            Param::choice(
                "correction",
                "Multiple tests",
                vec![FDR.into(), "Bonferroni correction".into()],
                "The false discovery rate is the share of the families reported that are expected to be chance.",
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
            Param::switch(
                "treewas",
                "treeWAS scores too",
                true,
                "Adds the three scores of treeWAS, each judged against families simulated on the backbone.",
            ),
            Param::switch(
                "others",
                "Scoary's and pyseer's tests too",
                true,
                "Adds Scoary's pairwise comparisons and pyseer's fixed-effects and mixed models, with the backbone as the population structure.",
            ),
            Param::seed(),
        ]
    }

    fn needs(&self, data: &Pangenome) -> Option<String> {
        needs_columns(data)
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let column = options.text("group");
        let (mut data, mut groups, mut notes) = known_groups(data, column)?;
        // On the backbone if there is one with branch lengths; by Fisher's test alone if not.
        let mut tree = None;
        if data.tree.is_some() {
            let (on, t) = data.on_tree()?;
            match Shape::of(&t) {
                Ok(shape) => {
                    groups = on.groups(column)?;
                    data = on;
                    tree = Some((t, shape));
                }
                Err(why) => notes.push(format!("Only the exact test was run: {why}")),
            }
        } else {
            notes.push("Without a backbone tree only the exact test can be run, and it counts related genomes as separate observations. Add a tree from the File menu for the test on the backbone.".into());
        }
        let n = data.genomes.len();
        let bonferroni = options.text("correction") != FDR;
        let (level, rare) = (options.number("level"), options.number("rare") / 100.0);
        let sizes = groups.sizes();
        let tested: Vec<usize> =
            (0..groups.names.len()).filter(|&v| sizes[v] >= FEWEST && n - sizes[v] >= FEWEST).collect();
        if tested.is_empty() {
            return Err(format!(
                "No value of {column} is in at least {FEWEST} genomes and missing from {FEWEST}."
            ));
        }
        // Two groups are one question asked twice.
        let tested = if groups.names.len() == 2 { tested[..1].to_vec() } else { tested };

        struct Row {
            value: usize,
            unit: usize,
            found: Association,
            q: f64,
            q_exact: f64,
            /// treeWAS: the share of simulated families scoring as high, for each score, and whether it is found.
            treewas: Option<([f64; 3], bool)>,
            /// Scoary's pairs, and pyseer's fixed-effects and mixed-model p.
            others: Option<(Pairs, Option<f64>, Option<f64>)>,
        }
        // Population structure for pyseer's models: the same for every value of the trait.
        let structure = match &tree {
            Some((t, _)) if options.on("others") => Some(Structure::of(t, 10)),
            _ => None,
        };
        let (mut rows, mut all_units, mut inflated, mut by_treewas) = (vec![], vec![], vec![], vec![]);
        for &value in &tested {
            let has: Vec<bool> = groups.of.iter().map(|g| *g == Some(value)).collect();
            let found = associations(tree.as_ref().map(|t| &t.1), &data.presence, &has, rare, job)?;
            if found.rows.is_empty() {
                return Err("No families are left to test. Lower the share of genomes below which families are left out.".into());
            }
            let p: Vec<f64> = found.rows.iter().map(|r| r.p.unwrap_or(r.exact)).collect();
            let exact: Vec<f64> = found.rows.iter().map(|r| r.exact).collect();
            let (q, q_exact) = (adjust(&p, p.len(), bonferroni), adjust(&exact, exact.len(), bonferroni));
            if found.inflation > 1.05 {
                inflated.push(format!("{} ({:.2})", groups.names[value], found.inflation));
            }
            let scored = match &tree {
                Some((t, _)) if options.on("treewas") => {
                    Some(treewas(t, &data.presence, &found.units, &has, options.whole("seed") as u64, job)?)
                }
                _ => None,
            };
            let others: Option<Vec<_>> = match (&tree, &structure) {
                (Some((t, _)), Some(structure)) => {
                    let (fixed, mixed) = (Fixed::new(&has, &structure.axes), Mixed::new(&has, structure));
                    let each = |u: &Vec<usize>| {
                        job.step(0, 1)?;
                        let family = |g: usize| data.presence.get(u[0], g);
                        Ok((pairwise(t, family, |g| has[g]), fixed.test(family), mixed.test(family)))
                    };
                    Some(found.units.par_iter().map(each).collect::<Result<_>>()?)
                }
                _ => None,
            };
            if let Some(s) = &scored {
                by_treewas.push(format!(
                    "{}: {}",
                    groups.names[value],
                    count(s.found.iter().filter(|f| **f).count())
                ));
            }
            rows.extend(found.rows.into_iter().enumerate().map(|(unit, found)| Row {
                treewas: scored.as_ref().map(|s| (s.p[unit], s.found[unit])),
                others: others.as_ref().map(|o| o[unit]),
                value,
                unit,
                found,
                q: q[unit],
                q_exact: q_exact[unit],
            }));
            all_units = found.units;
        }
        rows.sort_by(|a, b| {
            let p = |r: &Row| r.found.p.unwrap_or(r.found.exact);
            p(a).total_cmp(&p(b))
                .then(a.found.exact.total_cmp(&b.found.exact))
                .then((a.value, a.unit).cmp(&(b.value, b.unit)))
        });
        let name = |r: &Row| data.families[all_units[r.unit][0]].clone();
        let more = |r: &Row| r.found.theta.map_or(r.found.odds() > 1.0, |t| t > 0.0);
        let passes = |r: &Row| r.q <= level;

        let how = if bonferroni {
            format!("at a level of {level} after Bonferroni correction")
        } else {
            format!("at a false discovery rate of {:.0}%", 100.0 * level)
        };
        let by = if tree.is_some() { "on the backbone" } else { "by the exact test" };
        let mut summary = vec![];
        for &v in &tested {
            let with = rows.iter().filter(|r| r.value == v && passes(r) && more(r)).count();
            let without = rows.iter().filter(|r| r.value == v && passes(r) && !more(r)).count();
            summary.push(format!(
                "{}: {} more often and {} less often",
                groups.names[v],
                count(with),
                count(without)
            ));
        }
        notes.insert(0, format!("Families found {by} with each value of {column}, {how}: {}. {} patterns of presence were tested for each.", summary.join("; "), count(all_units.len())));
        if tree.is_some() {
            let only_exact = rows.iter().filter(|r| r.q_exact <= level && !passes(r)).count();
            let exact_all = rows.iter().filter(|r| r.q_exact <= level).count();
            let why = if only_exact == 0 {
                "All of them pass on the backbone too.".to_string()
            } else {
                format!(
                    "{} of them do not pass on the backbone: the family and the trait are found together, but they were gained and lost together too few times to tell association from shared ancestry.",
                    count(only_exact)
                )
            };
            notes.push(format!(
                "The exact test, which is Scoary's first step and counts related genomes as separate observations, passes {} associations. {why}",
                count(exact_all)
            ));
            if !inflated.is_empty() {
                notes.push(format!(
                    "Statistics ran higher than chance allows and were divided by that much, for {}.",
                    inflated.join(", ")
                ));
            }
            notes.push(
                "This is not Scoary's pairwise comparisons test, and its p-values are not Scoary's.".into(),
            );
            if !by_treewas.is_empty() {
                notes.push(format!(
                    "Families found by treeWAS's scores, at its level of {} corrected for the families and the three scores: {}. The scores were written from the paper and have not yet been checked against the treeWAS program.",
                    super::treewas::LEVEL,
                    by_treewas.join("; ")
                ));
            }
        }

        // Strength against evidence, coloured by the value a family goes with.
        let keep: Vec<usize> = {
            let quiet: Vec<usize> = (0..rows.len()).filter(|&i| !passes(&rows[i])).collect();
            let step = quiet.len().div_ceil(POINTS_SHOWN).max(1);
            (0..rows.len()).filter(|&i| passes(&rows[i])).chain(quiet.into_iter().step_by(step)).collect()
        };
        let strength = |r: &Row| r.found.theta.unwrap_or_else(|| r.found.odds().ln().clamp(-6.0, 6.0));
        let volcano = Scatter {
            x_label: if tree.is_some() {
                "Coupling (less often < 0 < more often)".into()
            } else {
                "Log odds ratio".into()
            },
            y_label: "Evidence (−log10 of p)".into(),
            points: keep
                .iter()
                .map(|&i| {
                    [strength(&rows[i]), -rows[i].found.p.unwrap_or(rows[i].found.exact).max(1e-300).log10()]
                })
                .collect(),
            names: keep
                .iter()
                .map(|&i| format!("{} and {}", name(&rows[i]), groups.names[rows[i].value]))
                .collect(),
            groups: Some(Groups {
                names: groups.names.clone(),
                of: keep.iter().map(|&i| passes(&rows[i]).then_some(rows[i].value)).collect(),
            }),
            across: Across::Numbers,
            counts: vec![],
        };
        let mut plots: Vec<(String, Box<dyn Plot>)> =
            vec![("Strength and evidence".into(), Box::new(volcano))];

        // The leading families of each value against the backbone, the genomes marked by their value.
        let any = rows.iter().any(|r| passes(r) && more(r));
        let mut columns_of = vec![vec![]; groups.names.len()];
        for r in rows.iter().filter(|r| more(r) && (passes(r) || !any)) {
            let limit = if any { DRAWN_FOR_EACH } else { DRAWN_FOR_EACH / 2 };
            if columns_of[r.value].len() < limit {
                columns_of[r.value].push(all_units[r.unit][0])
            }
        }
        let columns: Vec<usize> = columns_of.iter().flatten().copied().collect();
        if !columns.is_empty() {
            plots.push((
                if any {
                    "Associated families and the trait".into()
                } else {
                    "Strongest families (none passes)".into()
                },
                Box::new(Heat {
                    tree: tree.as_ref().map(|t| t.0.clone()),
                    genomes: data.genomes.clone(),
                    groups: groups
                        .names
                        .iter()
                        .zip(&columns_of)
                        .map(|(n, c)| (format!("with {n}"), c.len()))
                        .collect(),
                    cells: data.presence.pick(&columns).transpose(),
                    pairs: false,
                    marks: Some(groups.of.clone()),
                }),
            ));
        }

        let mut header: Vec<String> =
            vec![column.to_string(), "Family".into(), "Others with its pattern".into(), "Direction".into()];
        if tree.is_some() {
            header.extend(
                [
                    "Coupling",
                    "p on the backbone",
                    if bonferroni { "p after Bonferroni" } else { "q (false discovery rate)" },
                    "Passes",
                ]
                .map(String::from),
            );
        } else {
            header.push("Passes".into());
        }
        header.extend(
            [
                "p of the exact test",
                if bonferroni { "Exact p after Bonferroni" } else { "q of the exact test" },
                "Odds ratio",
                "With the trait and the family",
                "With the trait, without the family",
                "Without the trait, with the family",
                "With neither",
                "Sensitivity (%)",
                "Specificity (%)",
            ]
            .map(String::from),
        );
        if rows.iter().any(|r| r.treewas.is_some()) {
            header.extend(
                ["treeWAS terminal p", "treeWAS simultaneous p", "treeWAS subsequent p", "Found by treeWAS"]
                    .map(String::from),
            );
        }
        if structure.is_some() {
            header.extend(
                [
                    "Scoary pairs",
                    "Scoary supporting pairs",
                    "Scoary opposing pairs",
                    "Scoary best p",
                    "Scoary worst p",
                    "pyseer fixed-effects p",
                    "pyseer mixed-model p",
                ]
                .map(String::from),
            );
            notes.push("Scoary's pairwise comparisons and pyseer's two models are in the table too, rewritten here and checked against Scoary 1.6.16 and pyseer 1.4.2. pyseer's models take the population structure from the backbone: ten axes of the distances along the tree, and kinship as shared path from the root.".into());
        }
        header.extend(data.family_info.columns.iter().map(|(name, _)| name.clone()));
        let table_rows = rows.iter().take(ROWS_SHOWN).map(|r| {
            let (a, f) = (&r.found, all_units[r.unit][0]);
            let with_trait = sizes[r.value];
            let mut row = vec![
                groups.names[r.value].clone(),
                name(r),
                (all_units[r.unit].len() - 1).to_string(),
                if more(r) { "More often" } else { "Less often" }.to_string(),
            ];
            if let (Some(theta), Some(p)) = (a.theta, a.p) {
                row.extend([format!("{theta:.2}"), format!("{p:.3e}"), format!("{:.3e}", r.q)]);
            }
            row.push(if passes(r) { "Yes" } else { "No" }.into());
            let odds = a.odds();
            row.extend([
                format!("{:.3e}", a.exact),
                format!("{:.3e}", r.q_exact),
                if odds.is_finite() { format!("{odds:.2}") } else { "Infinite".into() },
                a.both.to_string(),
                (with_trait - a.both).to_string(),
                (a.family - a.both).to_string(),
                (n + a.both - with_trait - a.family).to_string(),
                format!("{:.1}", 100.0 * a.both as f64 / with_trait as f64),
                format!(
                    "{:.1}",
                    100.0 * (n + a.both - with_trait - a.family) as f64 / (n - with_trait) as f64
                ),
            ]);
            if let Some((p, found)) = r.treewas {
                row.extend(p.map(|p| format!("{p:.3e}")));
                row.push(if found { "Yes" } else { "No" }.into());
            }
            if let Some((pairs, fixed, mixed)) = r.others {
                let p = |p: Option<f64>| p.map_or(String::new(), |p| format!("{p:.3e}"));
                row.extend([
                    pairs.most.to_string(),
                    pairs.supporting.to_string(),
                    pairs.opposing.to_string(),
                ]);
                row.extend([p(Some(pairs.best_p)), p(Some(pairs.worst_p)), p(fixed), p(mixed)]);
            }
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f].clone()));
            row
        });
        let tables = vec![Sheet { name: "Associations".into(), header, rows: table_rows.collect() }];
        Ok(Report {
            title: format!("Genes associated with {column}"),
            notes,
            plots,
            tables,
            ..Report::default()
        })
    }
}

/// One family (or several with one pattern) against the trait.
#[derive(Clone, Debug, PartialEq)]
pub struct Association {
    /// Genomes with the trait and the family, with the family, with the trait, and in all.
    pub both: usize,
    pub family: usize,
    pub with_trait: usize,
    pub genomes: usize,
    /// Fisher's exact test, two-sided.
    pub exact: f64,
    /// The coupling of family and trait along the backbone and its p, when there is a backbone.
    pub theta: Option<f64>,
    pub p: Option<f64>,
}

impl Association {
    /// How many times likelier the family is with the trait than without it.
    pub fn odds(&self) -> f64 {
        let (a, b, c) = (self.both, self.with_trait - self.both, self.family - self.both);
        let d = self.genomes - a - b - c;
        (a as f64 * d as f64) / (b as f64 * c as f64)
    }
}

pub struct Associations {
    pub units: Vec<Vec<usize>>,
    pub inflation: f64,
    /// One for each unit.
    pub rows: Vec<Association>,
}

/// Tests every family against a trait that each genome has or lacks. With a backbone, the genomes are in
/// the order of its tips.
pub fn associations(
    shape: Option<&Shape>,
    presence: &BitMatrix,
    has: &[bool],
    rare: f64,
    job: &Job,
) -> Result<Associations> {
    let n = presence.cols();
    let units = units(presence, rare);
    let with_trait = has.iter().filter(|h| **h).count();
    let factorials = log_factorials(n);
    let trait_rates: Option<Rates> = shape.map(|s| fit_family(s, |g| has[g]).0);
    let done = AtomicU32::new(0);
    let fits: Vec<(Association, f64)> = units
        .par_iter()
        .map(|unit| {
            job.step(done.fetch_add(1, Relaxed) as usize, units.len())?;
            let f = unit[0];
            let both = presence.ones(f).filter(|&g| has[g]).count();
            let family = presence.count(f);
            let (mut theta, mut ratio) = (None, 0.0);
            if let (Some(shape), Some(trait_rates)) = (shape, trait_rates) {
                let rates = fit_family(shape, |g| presence.get(f, g)).0;
                let state = |g: usize| presence.get(f, g) as usize | (has[g] as usize) << 1;
                let (t, r) = fit_coupling(shape, state, rates, trait_rates);
                (theta, ratio) = (Some(t), r);
            }
            let exact = fisher(both, n, family, with_trait, &factorials);
            Ok((Association { both, family, with_trait, genomes: n, exact, theta, p: None }, ratio))
        })
        .collect::<Result<_>>()?;
    // Most families have nothing to do with the trait: their statistics show any inflation.
    let mut bulk: Vec<f64> = fits.iter().map(|f| f.1).collect();
    bulk.sort_by(f64::total_cmp);
    const QUARTER_ABOVE: f64 = 1.323_303_696_931_95;
    let inflation = if shape.is_some() && bulk.len() >= 200 {
        (bulk[bulk.len() * 3 / 4] / QUARTER_ABOVE).max(1.0)
    } else {
        1.0
    };
    let rows = fits
        .into_iter()
        .map(|(mut a, ratio)| {
            a.p = a.theta.map(|_| chance_above(ratio / inflation));
            a
        })
        .collect();
    Ok(Associations { units, inflation, rows })
}

/// Fisher's exact test, two-sided: the chance of a table no likelier than this one, given its margins.
pub fn fisher(both: usize, n: usize, first: usize, second: usize, factorials: &[f64]) -> f64 {
    let choose = |n: usize, k: usize| factorials[n] - factorials[k] - factorials[n - k];
    let (fewest, most) = ((first + second).saturating_sub(n), first.min(second));
    let chance = |k: usize| (choose(first, k) + choose(n - first, second - k) - choose(n, second)).exp();
    let seen = chance(both.clamp(fewest, most)) * (1.0 + 1e-7);
    (fewest..=most).map(chance).filter(|c| *c <= seen).sum::<f64>().min(1.0)
}
