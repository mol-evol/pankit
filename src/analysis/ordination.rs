//! Principal coordinates analysis: genomes as points, close together when their gene content is similar.
use super::distance::{Distances, Index};
use super::*;
use crate::plot::{Across, Scatter};
use nalgebra::{DMatrix, SymmetricEigen};

pub struct Ordination;

impl Analysis for Ordination {
    fn about(&self) -> About {
        About {
            name: "Ordination (PCoA)".into(),
            menu: "Genomes".into(),
            summary: "Places genomes so that those with similar gene content sit close together.".into(),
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
        [distance_param()]
            .into_iter()
            .chain(colour_by(data))
            .chain([
                Param::whole("x", "Across", 1, (1, 5), "The axis to draw across."),
                Param::whole("y", "Up", 2, (1, 5), "The axis to draw up."),
            ])
            .collect()
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let index = Index::named(options.text("distance"));
        let o = pcoa(&Distances::between(&data.presence, index), 5);
        let axis = |key: &str| options.whole(key).clamp(1, o.axes.len().max(1)) - 1;
        if o.axes.len() < 2 {
            return Err("These genomes differ in too few ways to draw.".into());
        }
        let label = |a: usize| format!("Axis {} ({:.1}% of variation)", a + 1, 100.0 * o.share[a]);
        let (x, y) = (axis("x"), axis("y"));
        let groups = data.groups(options.text("group")).ok();
        let plot = Scatter {
            x_label: label(x),
            y_label: label(y),
            points: (0..data.genomes.len()).map(|g| [o.axes[x][g], o.axes[y][g]]).collect(),
            names: data.genomes.clone(),
            groups,
            across: Across::SameAsUp,
            counts: vec![],
        };
        let mut header = vec!["Genome".to_string()];
        header.extend((1..=o.axes.len()).map(|a| format!("Axis {a}")));
        let rows = data.genomes.iter().enumerate().map(|(g, name)| {
            std::iter::once(name.clone()).chain(o.axes.iter().map(|a| digits(a[g], 6))).collect()
        });
        let axes = o.eigenvalues.iter().zip(&o.share).take(10).enumerate();
        let axes = axes.map(|(a, (e, s))| vec![(a + 1).to_string(), digits(*e, 5), digits(100.0 * s, 2)]);
        Ok(Report {
            title: format!("PCoA, {}", index.name),
            notes: vec![format!(
                "The first two axes hold {:.0}% of the variation in {} distance. Clusters here often just follow the phylogeny, so compare with the backbone.",
                100.0 * (o.share[0] + o.share[1]),
                index.name
            )],
            plots: vec![("Ordination".into(), Box::new(plot))],
            tables: vec![
                Sheet { name: "Coordinates".into(), header, rows: rows.collect() },
                Sheet::new("Axes", &["Axis", "Eigenvalue", "% of variation"], axes.collect()),
            ],
            credits: vec![index.credit()],
            files: vec![],
        })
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

/// A number to this many decimal places, with no minus sign on a zero.
fn digits(x: f64, places: usize) -> String {
    let text = format!("{x:.places$}");
    let zero = !text.contains(|c: char| ('1'..='9').contains(&c));
    if zero { text.trim_start_matches('-').into() } else { text }
}

pub struct Pcoa {
    /// All of them, largest first. Some are negative when the distances can't be drawn exactly.
    pub eigenvalues: Vec<f64>,
    pub share: Vec<f64>,
    /// Coordinates of every genome on each of the first axes.
    pub axes: Vec<Vec<f64>>,
}

pub fn pcoa(d: &Distances, axes: usize) -> Pcoa {
    let n = d.n;
    let squared = DMatrix::from_fn(n, n, |i, j| -0.5 * d.get(i, j).powi(2));
    let means: Vec<f64> = (0..n).map(|i| squared.row(i).sum() / n as f64).collect();
    let mean = means.iter().sum::<f64>() / n as f64;
    let centred = DMatrix::from_fn(n, n, |i, j| squared[(i, j)] - means[i] - means[j] + mean);
    let total = centred.trace();
    let eigen = SymmetricEigen::new(centred);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[b].total_cmp(&eigen.eigenvalues[a]));
    let eigenvalues: Vec<f64> = order.iter().map(|&i| eigen.eigenvalues[i]).collect();
    let share = eigenvalues.iter().map(|e| if total > 0.0 { e / total } else { 0.0 }).collect();
    let drawable = order.iter().take(axes).filter(|&&i| eigen.eigenvalues[i] > 1e-12);
    let axes = drawable.map(|&i| {
        let v = eigen.eigenvectors.column(i) * eigen.eigenvalues[i].sqrt();
        // An axis can point either way; always choose the same one.
        let furthest = v.iter().copied().fold(0.0, |a: f64, b| if b.abs() > a.abs() + 1e-9 { b } else { a });
        v.iter().map(|x| x * furthest.signum()).collect()
    });
    Pcoa { axes: axes.collect(), eigenvalues, share }
}
