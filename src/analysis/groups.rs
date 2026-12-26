//! Do groups of genomes differ in gene content? PERMANOVA, with the check on spread that it needs.
use super::distance::{Distances, Index};
use super::ordination::distance_param;
use super::random::Random;
use super::*;
use crate::{
    data::Groups,
    plot::{Across, Scatter},
};
use rayon::prelude::*;

pub struct GroupDifferences;

impl Analysis for GroupDifferences {
    fn about(&self) -> About {
        About {
            name: "Group differences".into(),
            menu: "Genomes".into(),
            summary: "Tests whether groups of genomes differ in gene content (PERMANOVA), and whether they differ in spread (PERMDISP).".into(),
            credits: vec![
                Credit::new("Anderson MJ", 2001, "A new method for non-parametric multivariate analysis of variance", "Austral Ecology 26:32–46", "10.1111/j.1442-9993.2001.01070.pp.x"),
                Credit::new("Anderson MJ", 2006, "Distance-based tests for homogeneity of multivariate dispersions", "Biometrics 62:245–253", "10.1111/j.1541-0420.2005.00440.x"),
            ],
        }
    }

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        let mut within = vec!["Anywhere".to_string()];
        within.extend(columns(data));
        vec![
            Param::choice("group", "Groups", columns(data), "The groups to compare."),
            distance_param(),
            Param::choice(
                "within",
                "Shuffle within",
                within,
                "Shuffles genomes only inside these blocks. Choosing lineages stops the test mistaking shared ancestry for a group difference.",
            ),
            Param::whole("permutations", "Permutations", 999, (99, 99_999), "More gives a finer p-value."),
            Param::seed(),
        ]
    }

    fn needs(&self, data: &Pangenome) -> Option<String> {
        needs_columns(data)
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let (column, within) = (options.text("group"), options.text("within"));
        let (data, groups, mut notes) = known_groups(data, column)?;
        let of = dense(&groups);
        let index = Index::named(options.text("distance"));
        let (permutations, seed) = (options.whole("permutations"), options.whole("seed") as u64);
        let d = Distances::between(&data.presence, index);
        let blocks = data.groups(within).ok().map(|b| {
            let other = b.names.len();
            b.of.iter().map(|g| g.unwrap_or(other)).collect::<Vec<_>>()
        });
        let test = permanova(&d, &of, blocks.as_deref(), permutations, seed, job)?;
        let spread = dispersion(&d, &of, permutations, seed);
        let differ = if test.p <= 0.05 { "differ" } else { "don't clearly differ" };
        notes.insert(0, format!(
            "Groups by {column} {differ} in gene content (p = {}). They account for {:.1}% of the variation.",
            p_value(test.p, permutations), 100.0 * test.r2
        ));
        if spread.p <= 0.05 {
            notes.push(format!("The groups also differ in spread (p = {}), so part of the difference may be spread rather than position.", p_value(spread.p, permutations)));
        }
        if blocks.is_none() {
            notes.push("Shuffling treats every genome as independent. If groups follow lineages, shuffle within a lineage column.".into());
        }
        let (n, k) = (of.len(), groups.names.len());
        let f = |x: f64| format!("{x:.5}");
        let row = |name: &str, df: usize, ss: f64, r2: f64, rest: [String; 2]| {
            let [f_value, p] = rest;
            vec![name.to_string(), df.to_string(), f(ss), f(r2), f_value, p]
        };
        let blank = || [String::new(), String::new()];
        let table = vec![
            row(column, k - 1, test.between, test.r2, [f(test.f), p_value(test.p, permutations)]),
            row("Residual", n - k, test.within, 1.0 - test.r2, blank()),
            row("Total", n - 1, test.between + test.within, 1.0, blank()),
        ];
        let sizes = groups.sizes();
        let by_group = groups
            .names
            .iter()
            .enumerate()
            .map(|(g, name)| vec![name.clone(), sizes[g].to_string(), f(spread.means[g])]);
        let mut rng = Random::new(seed);
        let points = spread
            .distances
            .iter()
            .zip(&of)
            .map(|(z, g)| [*g as f64 + 0.5 + (rng.below(1000) as f64 / 999.0 - 0.5) * 0.5, *z]);
        let plot = Scatter {
            x_label: String::new(),
            y_label: "Distance to group centre".into(),
            points: points.collect(),
            names: data.genomes.clone(),
            groups: Some(groups.clone()),
            across: Across::Groups,
            counts: vec![],
        };
        Ok(Report {
            title: format!("Differences by {column}"),
            notes,
            plots: vec![("Spread within groups".into(), Box::new(plot))],
            tables: vec![
                Sheet::new("PERMANOVA", &["Source", "df", "Sum of squares", "R²", "F", "p"], table),
                Sheet::new(
                    "Spread (PERMDISP)",
                    &["Test", "F", "p"],
                    vec![vec!["Between groups".into(), f(spread.f), p_value(spread.p, permutations)]],
                ),
                Sheet::new("Groups", &["Group", "Genomes", "Mean distance to centre"], by_group.collect()),
            ],
            credits: vec![index.credit()],
            files: vec![],
        })
    }
}

/// Why a comparison of groups can't run yet, if it can't.
pub fn needs_columns(data: &Pangenome) -> Option<String> {
    columns(data)
        .is_empty()
        .then(|| "This needs genome information, such as host or lineage. Add it from the File menu.".into())
}

/// The genomes that have a value in this column, their groups, and a note about any left out.
pub fn known_groups(data: &Pangenome, column: &str) -> Result<(Pangenome, Groups, Vec<String>)> {
    let known: Vec<usize> =
        data.groups(column)?.of.iter().enumerate().filter_map(|(i, g)| g.map(|_| i)).collect();
    let left_out = data.genomes.len() - known.len();
    let data = data.with_genomes(&known);
    let groups = data.groups(column)?;
    if groups.names.len() < 2 {
        return Err(format!("{column} has fewer than two groups to compare."));
    }
    if groups.names.len() > known.len() / 2 {
        return Err(format!(
            "{column} has {} different values for {} genomes, too many to compare as groups.",
            groups.names.len(),
            known.len()
        ));
    }
    let s = if left_out == 1 { "" } else { "s" };
    let notes =
        if left_out == 0 { vec![] } else { vec![format!("{left_out} genome{s} with no {column} left out.")] };
    Ok((data, groups, notes))
}

pub fn dense(groups: &Groups) -> Vec<usize> {
    groups.of.iter().map(|g| g.expect("genomes without a group were left out")).collect()
}

fn p_value(p: f64, permutations: usize) -> String {
    let decimals = ((permutations + 1) as f64).log10().ceil() as usize;
    format!("{p:.decimals$}")
}

pub struct Permanova {
    pub f: f64,
    pub r2: f64,
    /// Sums of squares between and within groups.
    pub between: f64,
    pub within: f64,
    pub p: f64,
}

pub fn permanova(
    d: &Distances,
    of: &[usize],
    blocks: Option<&[usize]>,
    permutations: usize,
    seed: u64,
    job: &Job,
) -> Result<Permanova> {
    let (n, k) = (d.n, of.iter().max().map_or(0, |m| m + 1));
    let mut sizes = vec![0.0; k];
    for &g in of {
        sizes[g] += 1.0
    }
    let total = (0..n).map(|i| (0..i).map(|j| d.get(i, j).powi(2)).sum::<f64>()).sum::<f64>() / n as f64;
    let within = |of: &[usize]| {
        let mut sums = vec![0.0; k];
        for i in 0..n {
            for j in (0..i).filter(|&j| of[j] == of[i]) {
                sums[of[i]] += d.get(i, j).powi(2)
            }
        }
        sums.iter().zip(&sizes).map(|(s, n)| s / n).sum::<f64>()
    };
    let f = |w: f64| ((total - w) / (k - 1) as f64) / (w / (n - k) as f64);
    let observed = within(of);

    let mut members: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..n {
        members.entry(blocks.map_or(0, |b| b[i])).or_default().push(i)
    }
    let done = AtomicU32::new(0);
    let as_large = (0..permutations)
        .into_par_iter()
        .map(|p| {
            job.step(done.fetch_add(1, Relaxed) as usize, permutations)?;
            let (mut rng, mut shuffled) = (Random::stream(seed, p), of.to_vec());
            for block in members.values() {
                let mut labels: Vec<usize> = block.iter().map(|&i| of[i]).collect();
                rng.shuffle(&mut labels);
                for (&i, label) in block.iter().zip(labels) {
                    shuffled[i] = label
                }
            }
            Ok(usize::from(f(within(&shuffled)) >= f(observed) * (1.0 - 1e-9)))
        })
        .sum::<Result<usize>>()?;
    let p = (as_large + 1) as f64 / (permutations + 1) as f64;
    Ok(Permanova {
        f: f(observed),
        r2: (total - observed) / total,
        between: total - observed,
        within: observed,
        p,
    })
}

pub struct Dispersion {
    /// From each genome to the centre of its group.
    pub distances: Vec<f64>,
    pub means: Vec<f64>,
    pub f: f64,
    pub p: f64,
}

pub fn dispersion(d: &Distances, of: &[usize], permutations: usize, seed: u64) -> Dispersion {
    let k = of.iter().max().map_or(0, |m| m + 1);
    let members: Vec<Vec<usize>> = (0..k).map(|g| (0..of.len()).filter(|&i| of[i] == g).collect()).collect();
    // The distance to a centroid follows from the distances between members, without finding the centroid.
    let around: Vec<f64> = members
        .iter()
        .map(|m| {
            m.iter().flat_map(|&i| m.iter().map(move |&j| d.get(i, j).powi(2))).sum::<f64>()
                / (2.0 * (m.len() * m.len()) as f64)
        })
        .collect();
    let distances: Vec<f64> = (0..of.len())
        .map(|i| {
            let m = &members[of[i]];
            (m.iter().map(|&j| d.get(i, j).powi(2)).sum::<f64>() / m.len() as f64 - around[of[i]])
                .abs()
                .sqrt()
        })
        .collect();
    let mean = |z: &[f64], m: &[usize]| m.iter().map(|&i| z[i]).sum::<f64>() / m.len() as f64;
    let f = |z: &[f64]| {
        let grand = z.iter().sum::<f64>() / z.len() as f64;
        let between: f64 = members.iter().map(|m| m.len() as f64 * (mean(z, m) - grand).powi(2)).sum();
        let within: f64 = members
            .iter()
            .map(|m| {
                let c = mean(z, m);
                m.iter().map(|&i| (z[i] - c).powi(2)).sum::<f64>()
            })
            .sum();
        (between / (k - 1) as f64) / (within / (z.len() - k) as f64)
    };
    let means: Vec<f64> = members.iter().map(|m| mean(&distances, m)).collect();
    let residuals: Vec<f64> = distances.iter().zip(of).map(|(z, &g)| z - means[g]).collect();
    let observed = f(&distances);
    let as_large = (0..permutations)
        .into_par_iter()
        .filter(|&p| {
            let mut shuffled = residuals.clone();
            Random::stream(seed ^ 0xD15E, p).shuffle(&mut shuffled);
            f(&shuffled) >= observed * (1.0 - 1e-9)
        })
        .count();
    Dispersion { distances, means, f: observed, p: (as_large + 1) as f64 / (permutations + 1) as f64 }
}
