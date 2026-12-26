//! How the pangenome grows, and the core shrinks, as genomes are added.
use super::distance::{Distances, Index};
use super::random::Random;
use super::*;
use crate::{
    data::BitMatrix,
    plot::{Curve, Curves},
};
use rayon::prelude::*;

pub struct Accumulation;

impl Analysis for Accumulation {
    fn about(&self) -> About {
        About {
            name: "Accumulation curves".into(),
            menu: "Pangenome".into(),
            summary: "Shows how the pangenome grows as genomes are added, and whether it looks open.".into(),
            credits: vec![
                Credit::new(
                    "Tettelin H, Riley D, Cattuto C, Medini D",
                    2008,
                    "Comparative genomics: the bacterial pan-genome",
                    "Current Opinion in Microbiology 11:472–477",
                    "10.1016/j.mib.2008.09.006",
                ),
                Credit::new(
                    "Snipen L, Liland KH",
                    2015,
                    "micropan: an R-package for microbial pan-genomics",
                    "BMC Bioinformatics 16:79",
                    "10.1186/s12859-015-0517-0",
                ),
                Credit::new(
                    "Colwell RK, Mao CX, Chang J",
                    2004,
                    "Interpolating, extrapolating, and comparing incidence-based species accumulation curves",
                    "Ecology 85:2717–2727",
                    "10.1890/03-0557",
                ),
                Credit::new(
                    "Kislyuk AO, Haegeman B, Bergman NH, Weitz JS",
                    2011,
                    "Genomic fluidity: an integrative view of gene diversity within microbial populations",
                    "BMC Genomics 12:32",
                    "10.1186/1471-2164-12-32",
                ),
            ],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        vec![
            Param::whole(
                "orders",
                "Random orders",
                100,
                (10, 10_000),
                "The shaded band covers the middle 90% of these. The line itself is exact.",
            ),
            Param::seed(),
        ]
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let n = data.genomes.len();
        if n < 4 {
            return Err("This needs at least four genomes.".into());
        }
        let (pan, core) = expected(&data.family_counts(), n);
        let h = heaps(&pan);
        let (fluidity, error) = fluidity(&Distances::between(&data.presence, Index::named("Dice")));
        let bands =
            spread(&data.presence.transpose(), options.whole("orders"), options.whole("seed") as u64, job)?;
        let open = if h.alpha <= 1.0 {
            "at or below 1, which suggests an open pangenome"
        } else {
            "above 1, which suggests a closed pangenome"
        };
        let rows = (0..n).map(|i| {
            vec![
                (i + 1).to_string(),
                format!("{:.2}", pan[i]),
                format!("{:.2}", core[i]),
                format!("{:.2}", if i == 0 { pan[0] } else { pan[i] - pan[i - 1] }),
            ]
        });
        let points = |y: &[f64]| y.iter().enumerate().map(|(i, &y)| [(i + 1) as f64, y]).collect();
        let [pan_band, core_band] = bands;
        let summary = [
            ("Pangenome size", pan[n - 1].round().to_string()),
            ("Core size (every genome)", core[n - 1].round().to_string()),
            ("Heaps' law alpha", format!("{:.3}", h.alpha)),
            ("Heaps' law intercept", format!("{:.1}", h.intercept)),
            ("Genomic fluidity", format!("{fluidity:.4}")),
            ("Standard error of fluidity", format!("{error:.4}")),
        ];
        Ok(Report {
            title: "Accumulation curves".into(),
            notes: vec![
                format!("Heaps' law alpha is {:.2}, {open}.", h.alpha),
                "Alpha depends on which genomes were sampled and on annotation error, so compare it only between pangenomes of similar size and sampling.".into(),
                format!("Two genomes picked at random differ in {:.1}% of their genes on average (genomic fluidity).", 100.0 * fluidity),
            ],
            plots: vec![("Accumulation curves".into(), Box::new(Curves {
                x_label: "Genomes".into(),
                y_label: "Gene families".into(),
                curves: vec![
                    Curve { name: "Pangenome".into(), points: points(&pan), band: pan_band },
                    Curve { name: "Core".into(), points: points(&core), band: core_band },
                ],
            }))],
            tables: vec![
                Sheet::new("Summary", &["Measure", "Value"], summary.map(|(k, v)| vec![k.into(), v]).to_vec()),
                Sheet::new("Curves", &["Genomes", "Pangenome", "Core", "New families"], rows.collect()),
            ],
            ..Report::default()
        })
    }
}

/// Expected pangenome and core genome sizes for 1, 2, ... genomes, averaged over every order of adding them.
pub fn expected(counts: &[usize], genomes: usize) -> (Vec<f64>, Vec<f64>) {
    let mut with_count = vec![0.0; genomes + 1];
    for &c in counts {
        with_count[c] += 1.0
    }
    let (mut pan, mut core) = (vec![0.0; genomes], vec![0.0; genomes]);
    for (count, families) in with_count.iter().enumerate().skip(1).filter(|(_, f)| **f > 0.0) {
        // Chances that the genomes drawn so far all lack, or all have, a family that `count` genomes have.
        let (mut none, mut all) = (1.0, 1.0);
        for drawn in 0..genomes {
            let left = (genomes - drawn) as f64;
            none *= (genomes - count).saturating_sub(drawn) as f64 / left;
            all *= count.saturating_sub(drawn) as f64 / left;
            pan[drawn] += families * (1.0 - none);
            core[drawn] += families * all;
        }
    }
    (pan, core)
}

/// New families at genome number x follow intercept × x^-alpha.
pub struct Heaps {
    pub intercept: f64,
    pub alpha: f64,
}

pub fn heaps(pan: &[f64]) -> Heaps {
    let new: Vec<(f64, f64)> = (1..pan.len()).map(|i| ((i + 1) as f64, pan[i] - pan[i - 1])).collect();
    // For any alpha the best intercept is known, which leaves one number to search for.
    let fit = |alpha: f64| {
        let (xy, xx) = new.iter().fold((0.0, 0.0), |(xy, xx), (x, y)| {
            let p = x.powf(-alpha);
            (xy + p * y, xx + p * p)
        });
        let intercept = xy / xx;
        (new.iter().map(|(x, y)| (y - intercept * x.powf(-alpha)).powi(2)).sum::<f64>(), intercept)
    };
    let mut alpha = 1.0;
    let mut step = 0.02;
    for _ in 0..5 {
        let tries = (-50..=50).map(|i| (alpha + i as f64 * step).clamp(0.0, 2.0));
        alpha = tries.min_by(|a, b| fit(*a).0.total_cmp(&fit(*b).0)).expect("there are tries");
        step /= 25.0;
    }
    Heaps { intercept: fit(alpha).1, alpha }
}

/// Mean Dice distance over all pairs, with its jackknife standard error.
fn fluidity(d: &Distances) -> (f64, f64) {
    let n = d.n as f64;
    let rows: Vec<f64> = (0..d.n).map(|i| (0..d.n).map(|j| d.get(i, j)).sum()).collect();
    let sum: f64 = rows.iter().sum();
    let mean = sum / (n * (n - 1.0));
    let without = rows.iter().map(|r| (sum - 2.0 * r) / ((n - 1.0) * (n - 2.0)));
    let variance = (n - 1.0) / n * without.map(|m| (m - mean).powi(2)).sum::<f64>();
    (mean, variance.sqrt())
}

type Band = Vec<[f64; 2]>;

/// The middle 90% of pangenome and core sizes over random orders of adding genomes.
fn spread(genomes: &BitMatrix, orders: usize, seed: u64, job: &Job) -> Result<[Band; 2]> {
    let n = genomes.rows();
    let done = AtomicU32::new(0);
    let runs = (0..orders)
        .into_par_iter()
        .map(|o| {
            job.step(done.fetch_add(1, Relaxed) as usize, orders)?;
            let mut order: Vec<usize> = (0..n).collect();
            Random::stream(seed, o).shuffle(&mut order);
            let (mut any, mut all) = (vec![0u64; genomes.row(0).len()], vec![u64::MAX; genomes.row(0).len()]);
            let size = |words: &[u64]| words.iter().map(|w| w.count_ones()).sum::<u32>() as f64;
            Ok(order
                .iter()
                .map(|&g| {
                    for ((any, all), w) in any.iter_mut().zip(&mut all).zip(genomes.row(g)) {
                        *any |= w;
                        *all &= w
                    }
                    [size(&any), size(&all)]
                })
                .collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>>>()?;
    Ok([0, 1].map(|which| {
        (0..n)
            .map(|i| {
                let mut sizes: Vec<f64> = runs.iter().map(|r| r[i][which]).collect();
                sizes.sort_by(f64::total_cmp);
                let at = |q: f64| sizes[((sizes.len() - 1) as f64 * q).round() as usize];
                [at(0.05), at(0.95)]
            })
            .collect()
    }))
}
