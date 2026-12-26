//! Ordination: genomes as points, close together when their gene content is similar.
//!
//! Three ways of doing it. PCoA starts from any distance. PCA and correspondence analysis start from the
//! table of presence and absence, so they can also say which families lie behind each axis.
use super::distance::{Distances, Index};
use super::*;
use crate::{
    data::BitMatrix,
    plot::{Across, Ranked, Ranking, Scatter, Scree},
};
use nalgebra::{DMatrix, SymmetricEigen};
use rayon::prelude::*;

/// How many axes to work out. Any two of them can be drawn.
const AXES: usize = 5;

pub struct Pcoa;
pub struct Pca;
pub struct Ca;

impl Analysis for Pcoa {
    fn about(&self) -> About {
        About {
            name: "Ordination (PCoA)".into(),
            menu: "Genomes".into(),
            summary: "Places genomes so that those with similar gene content sit close together, starting from a distance of your choice.".into(),
            credits: vec![Credit::new(
                "Gower JC",
                1966,
                "Some distance properties of latent root and vector methods used in multivariate analysis",
                "Biometrika 53:325–338",
                "10.1093/biomet/53.3-4.325",
            )],
        }
    }

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        std::iter::once(distance_param()).chain(drawing(data)).collect()
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let index = Index::named(options.text("distance"));
        let o = pcoa(&Distances::between(&data.presence, index), AXES);
        let mut report = report(data, options, &o, &format!("PCoA, {}", index.name), "variation")?;
        report.notes[0] += &format!(" in {} distance.", index.name);
        let negative = o.eigenvalues.iter().filter(|e| **e < -1e-9).count();
        if negative > 0 {
            report.notes.push(format!(
                "{negative} of the {} axes have negative eigenvalues: {} distances can't be drawn exactly in flat space. The scree plot shows only the others.",
                o.eigenvalues.len(),
                index.name
            ))
        }
        report.credits = vec![index.credit()];
        Ok(report)
    }
}

impl Analysis for Pca {
    fn about(&self) -> About {
        About {
            name: "Ordination (PCA)".into(),
            menu: "Genomes".into(),
            summary: "Finds the directions along which genomes differ most in gene content, and the families behind each.".into(),
            credits: vec![Credit::new(
                "Hotelling H",
                1933,
                "Analysis of a complex of statistical variables into principal components",
                "Journal of Educational Psychology 24:417–441",
                "10.1037/h0071325",
            )],
        }
    }

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        drawing(data)
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let o = pca(&data.presence, AXES);
        let mut report = report(data, options, &o, "PCA", "variance")?;
        report.notes[0] += ".";
        report.notes.push(
            "Every family counts the same, present or absent, so the picture is led by families found in about half the genomes. The genomes sit where a PCoA on the number of families that differ would put them; what PCA adds is the families behind each axis.".into(),
        );
        Ok(report)
    }
}

impl Analysis for Ca {
    fn about(&self) -> About {
        About {
            name: "Ordination (correspondence analysis)".into(),
            menu: "Genomes".into(),
            summary: "Places genomes and gene families together, so that a genome sits among the families it carries.".into(),
            credits: vec![Credit::new(
                "Benzécri JP",
                1973,
                "L'analyse des données. Tome II: L'analyse des correspondances",
                "Dunod, Paris",
                "",
            )],
        }
    }

    fn params(&self, data: &Pangenome) -> Vec<Param> {
        drawing(data)
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let o = ca(&data.presence, AXES)?;
        let mut report = report(data, options, &o, "Correspondence analysis", "inertia")?;
        report.notes[0] += ".";
        report.notes.push(
            "Rare families weigh heavily here. A genome with many families of its own can take over an axis, so check which families lead it before reading anything into the picture.".into(),
        );
        Ok(report)
    }
}

pub fn distance_param() -> Param {
    Param::choice(
        "distance",
        "Distance",
        Index::names(),
        "How to measure the difference between two genomes.",
    )
}

/// The options for the picture: colours and which two axes.
fn drawing(data: &Pangenome) -> Vec<Param> {
    colour_by(data)
        .into_iter()
        .chain([
            Param::whole("x", "Across", 1, (1, AXES), "The axis to draw across."),
            Param::whole("y", "Up", 2, (1, AXES), "The axis to draw up."),
        ])
        .collect()
}

/// A number to this many decimal places, with no minus sign on a zero.
fn digits(x: f64, places: usize) -> String {
    let text = format!("{x:.places$}");
    let zero = !text.contains(|c: char| ('1'..='9').contains(&c));
    if zero { text.trim_start_matches('-').into() } else { text }
}

/// Where one family sits on each axis, and how much of each axis it accounts for.
pub struct FamilyAxes {
    pub family: usize,
    pub at: Vec<f64>,
    pub share: Vec<f64>,
}

pub struct Ordinated {
    /// All of them, largest first. In PCoA some are negative when the distances can't be drawn exactly.
    pub eigenvalues: Vec<f64>,
    pub share: Vec<f64>,
    /// Coordinates of every genome on each of the first axes.
    pub axes: Vec<Vec<f64>>,
    /// Empty for PCoA, which knows nothing about families.
    pub families: Vec<FamilyAxes>,
}

/// The figures and tables that every kind of ordination gives.
fn report(data: &Pangenome, options: &Options, o: &Ordinated, title: &str, of: &str) -> Result<Report> {
    if o.axes.len() < 2 {
        return Err("These genomes differ in too few ways to draw.".into());
    }
    let axis = |key: &str| options.whole(key).clamp(1, o.axes.len()) - 1;
    let (x, y) = (axis("x"), axis("y"));
    let label = |a: usize| format!("Axis {} ({:.1}% of {of})", a + 1, 100.0 * o.share[a]);
    let scatter = Scatter {
        x_label: label(x),
        y_label: label(y),
        points: (0..data.genomes.len()).map(|g| [o.axes[x][g], o.axes[y][g]]).collect(),
        names: data.genomes.clone(),
        groups: data.groups(options.text("group")).ok(),
        across: Across::SameAsUp,
        counts: vec![],
    };
    let scree = Scree {
        y_label: format!("% of {of}"),
        shares: o.share.iter().take_while(|s| **s > 1e-12).take(20).map(|s| 100.0 * s).collect(),
    };
    let mut plots: Vec<(String, Box<dyn Plot>)> =
        vec![("Ordination".into(), Box::new(scatter)), ("Scree plot".into(), Box::new(scree))];

    let mut header = vec!["Genome".to_string()];
    header.extend((1..=o.axes.len()).map(|a| format!("Axis {a}")));
    let rows = data.genomes.iter().enumerate().map(|(g, name)| {
        std::iter::once(name.clone()).chain(o.axes.iter().map(|a| digits(a[g], 6))).collect()
    });
    let mut running = 0.0;
    let axes = o.eigenvalues.iter().zip(&o.share).take(20).enumerate().map(|(a, (e, s))| {
        running += 100.0 * s;
        vec![(a + 1).to_string(), digits(*e, 5), digits(100.0 * s, 2), digits(running, 2)]
    });
    let mut tables = vec![
        Sheet { name: "Coordinates".into(), header, rows: rows.collect() },
        Sheet::new(
            "Axes",
            &["Axis", "Eigenvalue", &format!("% of {of}"), "Running total (%)"],
            axes.collect(),
        ),
    ];

    if !o.families.is_empty() {
        let product = data.family_info.column("Product");
        for a in if x == y { vec![x] } else { vec![x, y] } {
            let mut leading: Vec<&FamilyAxes> = o.families.iter().collect();
            leading.sort_by(|p, q| q.share[a].total_cmp(&p.share[a]).then(p.family.cmp(&q.family)));
            let rows = leading.iter().take(20).map(|f| Ranked {
                name: data.families[f.family].clone(),
                value: 100.0 * f.share[a],
                detail: product.map_or(String::new(), |p| p[f.family].clone()),
            });
            plots.push((
                format!("Families behind axis {}", a + 1),
                Box::new(Ranking { label: format!("% of axis {}", a + 1), rows: rows.collect() }),
            ));
        }
        let counts = data.family_counts();
        let mut header = vec!["Family".to_string(), "Genomes".into()];
        for a in 1..=o.axes.len() {
            header.extend([format!("Axis {a}"), format!("% of axis {a}")]);
        }
        header.extend(data.family_info.columns.iter().map(|(name, _)| name.clone()));
        let mut order: Vec<&FamilyAxes> = o.families.iter().collect();
        order.sort_by(|p, q| q.share[x].total_cmp(&p.share[x]).then(p.family.cmp(&q.family)));
        let rows = order.into_iter().map(|f| {
            let mut row = vec![data.families[f.family].clone(), counts[f.family].to_string()];
            for a in 0..o.axes.len() {
                row.extend([digits(f.at[a], 5), digits(100.0 * f.share[a], 3)]);
            }
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f.family].clone()));
            row
        });
        tables.push(Sheet { name: "Families".into(), header, rows: rows.collect() });
    }
    let together = if x == y { o.share[x] } else { o.share[x] + o.share[y] };
    Ok(Report {
        title: title.into(),
        notes: vec![
            format!(
                "The axes drawn hold {:.0}% of the {of}{}",
                100.0 * together,
                if o.families.is_empty() { "" } else { " in gene content" }
            ),
            "Clusters here often just follow the phylogeny, so compare with the backbone.".into(),
        ],
        plots,
        tables,
        ..Report::default()
    })
}

/// How many families each pair of genomes shares, given one row per genome.
fn shared(genomes: &BitMatrix) -> DMatrix<f64> {
    let n = genomes.rows();
    let mut values = vec![0.0; n * n];
    values.par_chunks_mut(n.max(1)).enumerate().for_each(|(i, row)| {
        for (j, cell) in row.iter_mut().enumerate() {
            let both = genomes.row(i).iter().zip(genomes.row(j)).map(|(a, b)| (a & b).count_ones());
            *cell = both.sum::<u32>() as f64;
        }
    });
    DMatrix::from_vec(n, n, values)
}

/// Eigenvalues from the largest down, and the first few unit eigenvectors that have something to show.
fn leading(matrix: DMatrix<f64>, axes: usize) -> (Vec<f64>, Vec<(f64, Vec<f64>)>) {
    let eigen = SymmetricEigen::new(matrix);
    let mut order: Vec<usize> = (0..eigen.eigenvalues.len()).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[b].total_cmp(&eigen.eigenvalues[a]));
    let eigenvalues: Vec<f64> = order.iter().map(|&i| eigen.eigenvalues[i]).collect();
    let floor = 1e-12 * eigenvalues.first().copied().unwrap_or(0.0).max(1.0);
    let vectors = order.iter().take(axes).filter(|&&i| eigen.eigenvalues[i] > floor).map(|&i| {
        let v = eigen.eigenvectors.column(i);
        // An axis can point either way; always choose the same one.
        let furthest = v.iter().copied().fold(0.0, |a: f64, b| if b.abs() > a.abs() + 1e-9 { b } else { a });
        (eigen.eigenvalues[i], v.iter().map(|x| x * furthest.signum()).collect())
    });
    (eigenvalues, vectors.collect())
}

/// Takes the row and column means off a square table.
fn centred(m: &DMatrix<f64>) -> DMatrix<f64> {
    let n = m.nrows();
    let means: Vec<f64> = (0..n).map(|i| m.row(i).sum() / n as f64).collect();
    let mean = means.iter().sum::<f64>() / n as f64;
    DMatrix::from_fn(n, n, |i, j| m[(i, j)] - means[i] - means[j] + mean)
}

fn shares(eigenvalues: &[f64], total: f64) -> Vec<f64> {
    eigenvalues.iter().map(|e| if total > 0.0 { e / total } else { 0.0 }).collect()
}

/// Principal coordinates analysis (Gower 1966).
pub fn pcoa(d: &Distances, axes: usize) -> Ordinated {
    let squared = DMatrix::from_fn(d.n, d.n, |i, j| -0.5 * d.get(i, j).powi(2));
    let centred = centred(&squared);
    let total = centred.trace();
    let (eigenvalues, vectors) = leading(centred, axes);
    let axes = vectors.iter().map(|(e, v)| v.iter().map(|x| x * e.sqrt()).collect());
    Ordinated { axes: axes.collect(), share: shares(&eigenvalues, total), eigenvalues, families: vec![] }
}

/// Principal components analysis of presence and absence, with nothing rescaled.
pub fn pca(presence: &BitMatrix, axes: usize) -> Ordinated {
    let n = presence.cols();
    let centred = centred(&shared(&presence.transpose()));
    let total = centred.trace();
    let (eigenvalues, vectors) = leading(centred, axes);
    let varies = (0..presence.rows()).filter(|&f| (1..n).contains(&presence.count(f)));
    let families = varies.map(|family| {
        let at: Vec<f64> = vectors
            .iter()
            .map(|(e, v)| presence.ones(family).map(|g| v[g]).sum::<f64>() / e.sqrt())
            .collect();
        FamilyAxes { family, share: at.iter().map(|a| a * a).collect(), at }
    });
    let spread = (n.max(2) - 1) as f64;
    Ordinated {
        families: families.collect(),
        axes: vectors.iter().map(|(e, v)| v.iter().map(|x| x * e.sqrt()).collect()).collect(),
        share: shares(&eigenvalues, total),
        eigenvalues: eigenvalues.iter().map(|e| e / spread).collect(),
    }
}

/// Correspondence analysis of presence and absence. Genomes and families are in principal coordinates.
pub fn ca(presence: &BitMatrix, axes: usize) -> Result<Ordinated> {
    let n = presence.cols();
    let counts: Vec<usize> = (0..presence.rows()).map(|f| presence.count(f)).collect();
    let genomes = presence.transpose();
    let sizes: Vec<f64> = (0..n).map(|g| genomes.count(g) as f64).collect();
    if sizes.contains(&0.0) {
        return Err("A genome with no gene families can't be placed by correspondence analysis.".into());
    }
    let all: f64 = sizes.iter().sum();
    // For each pair of genomes, the families they share, each counting less the more genomes have it.
    let mut weighted = DMatrix::zeros(n, n);
    let mut by_count: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (f, &c) in counts.iter().enumerate().filter(|(_, c)| **c > 0) {
        by_count.entry(c).or_default().push(f)
    }
    for (count, families) in &by_count {
        // Whichever is less work: genome by genome with whole words, or family by family.
        if families.len() * count * count > n * n * families.len().div_ceil(64) {
            weighted += shared(&presence.pick(families).transpose()) / *count as f64;
        } else {
            for &f in families {
                let has: Vec<usize> = presence.ones(f).collect();
                for &i in &has {
                    for &j in &has {
                        weighted[(i, j)] += 1.0 / *count as f64
                    }
                }
            }
        }
    }
    let table = DMatrix::from_fn(n, n, |i, j| {
        let both = (sizes[i] * sizes[j]).sqrt();
        weighted[(i, j)] / both - both / all
    });
    let total = table.trace();
    let (eigenvalues, vectors) = leading(table, axes);
    // A genome's standard coordinate; a family sits at the average of the genomes that have it.
    let standard = |v: &[f64], g: usize| v[g] * (all / sizes[g]).sqrt();
    let families = (0..presence.rows()).filter(|&f| counts[f] > 0).map(|family| {
        let at: Vec<f64> = vectors
            .iter()
            .map(|(_, v)| presence.ones(family).map(|g| standard(v, g)).sum::<f64>() / counts[family] as f64)
            .collect();
        let weight = counts[family] as f64 / all;
        let share = at.iter().zip(&vectors).map(|(a, (e, _))| weight * a * a / e).collect();
        FamilyAxes { family, at, share }
    });
    Ok(Ordinated {
        families: families.collect(),
        axes: vectors.iter().map(|(e, v)| (0..n).map(|g| standard(v, g) * e.sqrt()).collect()).collect(),
        share: shares(&eigenvalues, total),
        eigenvalues,
    })
}
