//! The two association models of pyseer (Lees et al. 2018), written from its description and checked
//! against the program: a logistic regression with axes of population structure as covariates (fixed
//! effects), and a linear mixed model with a kinship matrix (FaST-LMM; Lippert et al. 2011).
//!
//! Here both take the population structure from the backbone: the kinship of two genomes is the length
//! of the path they share from the root, and the axes are a classical scaling of the distances between
//! genomes along the tree.
use crate::tree::Tree;
use nalgebra::{DMatrix, DVector};

/// Kinship and axes of structure, for genomes in the order of the tree's tips.
pub struct Structure {
    pub kinship: DMatrix<f64>,
    /// One column for each axis.
    pub axes: DMatrix<f64>,
    /// The kinship scaled to a mean of 1 on its diagonal, taken apart: its vectors and their weights.
    vectors: DMatrix<f64>,
    values: Vec<f64>,
}

impl Structure {
    pub fn of(tree: &Tree, dimensions: usize) -> Self {
        let m = tree.nodes.len();
        let mut depth = vec![0.0; m];
        for node in 1..m {
            depth[node] = depth[tree.nodes[node].parent.expect("only the root has no parent")]
                + tree.nodes[node].length.unwrap_or(0.0).max(0.0);
        }
        let mut tip_of = vec![usize::MAX; m];
        tree.tips().enumerate().for_each(|(i, t)| tip_of[t] = i);
        let n = tree.tips().count();
        let mut kinship = DMatrix::zeros(n, n);
        // Two genomes first met at a node share the path down to it.
        let mut below: Vec<Vec<usize>> = vec![vec![]; m];
        for node in (0..m).rev() {
            if tree.is_tip(node) {
                below[node] = vec![tip_of[node]];
                kinship[(tip_of[node], tip_of[node])] = depth[node];
                continue;
            }
            let mut all: Vec<usize> = vec![];
            for &child in &tree.nodes[node].children {
                let these = std::mem::take(&mut below[child]);
                for &a in &all {
                    for &b in &these {
                        kinship[(a, b)] = depth[node];
                        kinship[(b, a)] = depth[node];
                    }
                }
                all.extend(these);
            }
            below[node] = all;
        }
        // Classical scaling of the distances along the tree.
        let distance = |i: usize, j: usize| kinship[(i, i)] + kinship[(j, j)] - 2.0 * kinship[(i, j)];
        let squared = DMatrix::from_fn(n, n, |i, j| distance(i, j).powi(2));
        let rows: Vec<f64> = (0..n).map(|i| squared.row(i).sum() / n as f64).collect();
        let all = rows.iter().sum::<f64>() / n as f64;
        let centred = DMatrix::from_fn(n, n, |i, j| -0.5 * (squared[(i, j)] - rows[i] - rows[j] + all));
        let eigen = centred.symmetric_eigen();
        let mut order: Vec<usize> = (0..n).filter(|&k| eigen.eigenvalues[k] > 1e-9).collect();
        order.sort_by(|&a, &b| eigen.eigenvalues[b].total_cmp(&eigen.eigenvalues[a]));
        order.truncate(dimensions);
        let axes = DMatrix::from_fn(n, order.len(), |i, k| {
            eigen.eigenvectors[(i, order[k])] * eigen.eigenvalues[order[k]].sqrt()
        });
        let scaled = (&kinship * (n as f64 / kinship.trace())).symmetric_eigen();
        let values = scaled.eigenvalues.iter().copied().collect();
        Self { kinship, axes, vectors: scaled.eigenvectors, values }
    }
}

// ---- fixed effects

fn chance(x: &DMatrix<f64>, beta: &DVector<f64>) -> DVector<f64> {
    (x * beta).map(|e| 1.0 / (1.0 + (-e).exp()))
}

fn loglik(y: &[bool], p: &DVector<f64>) -> f64 {
    y.iter()
        .zip(p.iter())
        .map(|(y, p)| if *y { p.max(1e-300).ln() } else { (1.0 - p).max(1e-300).ln() })
        .sum()
}

/// X'WX for a logistic model.
fn information(x: &DMatrix<f64>, p: &DVector<f64>) -> DMatrix<f64> {
    let weighted = DMatrix::from_fn(x.nrows(), x.ncols(), |i, j| x[(i, j)] * p[i] * (1.0 - p[i]));
    x.transpose() * weighted
}

/// Newton's method from pyseer's starting point. Returns the log-likelihood and the standard error of the
/// second coefficient, or nothing when the fit breaks down or predicts every genome perfectly.
fn logistic(x: &DMatrix<f64>, y: &[bool]) -> Option<(f64, f64)> {
    let share = y.iter().filter(|y| **y).count() as f64 / y.len() as f64;
    let mut beta = DVector::zeros(x.ncols());
    beta[0] = (share / (1.0 - share)).ln();
    let target = DVector::from_iterator(y.len(), y.iter().map(|y| *y as u8 as f64));
    for _ in 0..35 {
        let p = chance(x, &beta);
        let step = information(x, &p).try_inverse()? * (x.transpose() * (&target - &p));
        beta += &step;
        if !beta.iter().all(|b| b.is_finite()) {
            return None;
        }
        if step.amax() < 1e-8 {
            break;
        }
    }
    let p = chance(x, &beta);
    if p.iter().zip(y).all(|(p, y)| (p - *y as u8 as f64).abs() < 1e-8) {
        return None;
    }
    let spread = information(x, &p).try_inverse()?;
    let error = if x.ncols() > 1 { spread[(1, 1)].max(0.0).sqrt() } else { 0.0 };
    Some((loglik(y, &p), error))
}

/// Firth's penalised likelihood, which stays finite when a family separates the trait perfectly.
fn firth(x: &DMatrix<f64>, y: &[bool]) -> Option<f64> {
    let share = y.iter().filter(|y| **y).count() as f64 / y.len() as f64;
    let target = DVector::from_iterator(y.len(), y.iter().map(|y| *y as u8 as f64));
    let penalised = |beta: &DVector<f64>| {
        let p = chance(x, beta);
        loglik(y, &p) + 0.5 * information(x, &p).determinant().max(1e-300).ln()
    };
    let mut beta = DVector::zeros(x.ncols());
    beta[0] = (share / (1.0 - share)).ln();
    for _ in 0..1000 {
        let p = chance(x, &beta);
        let spread = information(x, &p).try_inverse()?;
        // How much each genome's own value pulls its fitted value.
        let pull: Vec<f64> = (0..x.nrows())
            .map(|i| {
                let row = x.row(i);
                p[i] * (1.0 - p[i]) * (row * &spread * row.transpose())[(0, 0)]
            })
            .collect();
        let score =
            x.transpose() * DVector::from_fn(x.nrows(), |i, _| target[i] - p[i] + pull[i] * (0.5 - p[i]));
        let mut next = &beta + &spread * score;
        let mut halvings = 0;
        while penalised(&next) < penalised(&beta) {
            next = &beta + (&next - &beta) * 0.5;
            halvings += 1;
            if halvings > 1000 {
                return None;
            }
        }
        let moved = (&next - &beta).norm();
        beta = next;
        if moved < 1e-4 {
            return Some(penalised(&beta));
        }
    }
    None
}

/// The fixed-effects model, with what does not change from family to family worked out once.
pub struct Fixed {
    trait_of: Vec<bool>,
    axes: DMatrix<f64>,
    null: Option<f64>,
    null_firth: Option<f64>,
}

impl Fixed {
    pub fn new(trait_of: &[bool], axes: &DMatrix<f64>) -> Self {
        let n = trait_of.len();
        let x = DMatrix::from_fn(n, 1 + axes.ncols(), |i, j| if j == 0 { 1.0 } else { axes[(i, j - 1)] });
        Self {
            trait_of: trait_of.to_vec(),
            axes: axes.clone(),
            null: logistic(&x, trait_of).map(|f| f.0),
            null_firth: firth(&x, trait_of),
        }
    }

    /// The p of the likelihood ratio test for one family, or nothing where no model could be fitted.
    pub fn test(&self, family: impl Fn(usize) -> bool) -> Option<f64> {
        let n = self.trait_of.len();
        let x = DMatrix::from_fn(n, 2 + self.axes.ncols(), |i, j| match j {
            0 => 1.0,
            1 => family(i) as u8 as f64,
            _ => self.axes[(i, j - 2)],
        });
        // As pyseer does: with few genomes in a cell of the two-by-two table, go straight to Firth.
        let mut cells = [0usize; 4];
        (0..n).for_each(|i| cells[family(i) as usize | (self.trait_of[i] as usize) << 1] += 1);
        let sparse = cells.iter().any(|c| *c <= 1) || cells.iter().filter(|c| **c <= 5).count() > 1;
        let plain = if sparse { None } else { logistic(&x, &self.trait_of).filter(|f| f.1 <= 3.0) };
        let ratio = match (plain, self.null) {
            (Some((fit, _)), Some(null)) => 2.0 * (fit - null),
            _ => 2.0 * (firth(&x, &self.trait_of)? - self.null_firth?),
        };
        Some(if ratio > 0.0 { super::coupling::chance_above(ratio) } else { 1.0 })
    }
}

// ---- mixed model

/// The mixed model: the trait as family effect, plus an effect shared by kin, plus noise.
pub struct Mixed {
    vectors: DMatrix<f64>,
    /// Variance of each rotated genome at the fitted share of kinship.
    weights: Vec<f64>,
    trait_rotated: DVector<f64>,
    ones_rotated: DVector<f64>,
    /// The share of the trait's variance that follows kinship.
    pub heritability: f64,
}

impl Mixed {
    pub fn new(trait_of: &[bool], structure: &Structure) -> Self {
        let n = trait_of.len();
        let (vectors, values) = (structure.vectors.clone(), structure.values.clone());
        let y = DVector::from_iterator(n, trait_of.iter().map(|y| *y as u8 as f64));
        let (trait_rotated, ones_rotated) = (vectors.tr_mul(&y), vectors.tr_mul(&DVector::repeat(n, 1.0)));
        let weights_at =
            |h: f64| -> Vec<f64> { values.iter().map(|s| (h * s + 1.0 - h).max(1e-12)).collect() };
        // Minus the log-likelihood with only the mean in the model.
        let minus = |h: f64| {
            let w = weights_at(h);
            let (mut a, mut b) = (0.0, 0.0);
            for i in 0..n {
                a += ones_rotated[i] * ones_rotated[i] / w[i];
                b += ones_rotated[i] * trait_rotated[i] / w[i];
            }
            let mean = b / a;
            let left: f64 = (0..n).map(|i| (trait_rotated[i] - mean * ones_rotated[i]).powi(2) / w[i]).sum();
            // Restricted maximum likelihood, as pyseer's fit does.
            let m = n as f64 - 1.0;
            0.5 * (m * (2.0 * std::f64::consts::PI * left / m).ln()
                + w.iter().map(|w| w.ln()).sum::<f64>()
                + a.ln()
                + m)
        };
        // A grid, then a narrowing search around its lowest point.
        const TOP: f64 = 0.99999;
        let grid: Vec<f64> = (0..=10).map(|i| TOP * i as f64 / 10.0).collect();
        let lowest = (0..grid.len())
            .min_by(|&a, &b| minus(grid[a]).total_cmp(&minus(grid[b])))
            .expect("eleven points");
        let (mut low, mut high) = (grid[lowest.saturating_sub(1)], grid[(lowest + 1).min(10)]);
        for _ in 0..60 {
            let (one, two) = (low + (high - low) * 0.382, low + (high - low) * 0.618);
            if minus(one) < minus(two) { high = two } else { low = one }
        }
        let heritability = (low + high) / 2.0;
        Self { vectors, weights: weights_at(heritability), trait_rotated, ones_rotated, heritability }
    }

    /// The p for one family: its effect against its standard error, as an F test.
    pub fn test(&self, family: impl Fn(usize) -> bool) -> Option<f64> {
        let n = self.weights.len();
        let x = self.vectors.tr_mul(&DVector::from_fn(n, |i, _| family(i) as u8 as f64));
        let (mut aa, mut ab, mut bb, mut ay, mut by) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            let (one, w) = (self.ones_rotated[i], self.weights[i]);
            aa += one * one / w;
            ab += one * x[i] / w;
            bb += x[i] * x[i] / w;
            ay += one * self.trait_rotated[i] / w;
            by += x[i] * self.trait_rotated[i] / w;
        }
        let det = aa * bb - ab * ab;
        if det.abs() < 1e-12 * aa * bb {
            return None;
        }
        let (mean, effect) = ((bb * ay - ab * by) / det, (aa * by - ab * ay) / det);
        let left: f64 = (0..n)
            .map(|i| {
                (self.trait_rotated[i] - mean * self.ones_rotated[i] - effect * x[i]).powi(2)
                    / self.weights[i]
            })
            .sum();
        let variance = left / (n as f64 - 2.0) * aa / det;
        Some(f_tail(effect * effect / variance, (n - 2) as f64))
    }
}

/// The chance that an F value with 1 and `below` degrees of freedom is above `f`.
pub fn f_tail(f: f64, below: f64) -> f64 {
    if !f.is_finite() || f <= 0.0 {
        return if f > 0.0 { 0.0 } else { 1.0 };
    }
    incomplete_beta(below / (below + f), below / 2.0, 0.5)
}

fn ln_gamma(x: f64) -> f64 {
    // Lanczos' approximation (Press et al., Numerical Recipes).
    const C: [f64; 6] = [
        76.180_091_729_471_46,
        -86.505_320_329_416_77,
        24.014_098_240_830_91,
        -1.231_739_572_450_155,
        0.120_865_097_386_617_9e-2,
        -0.539_523_938_495_3e-5,
    ];
    let t = x + 5.5 - (x + 0.5) * (x + 5.5).ln();
    let series = C.iter().enumerate().fold(1.000_000_000_190_015, |s, (i, c)| s + c / (x + 1.0 + i as f64));
    -t + (2.506_628_274_631_000_5 * series / x).ln()
}

/// The regularised incomplete beta function, by its continued fraction.
fn incomplete_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let front = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    let fraction = |x: f64, a: f64, b: f64| {
        let tiny = 1e-300;
        let (mut c, mut d) = (1.0, 1.0 - (a + b) * x / (a + 1.0));
        d = 1.0 / if d.abs() < tiny { tiny } else { d };
        let mut h = d;
        for m in 1..500 {
            let m = m as f64;
            for num in [
                m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m)),
                -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0)),
            ] {
                d = 1.0 + num * d;
                d = 1.0 / if d.abs() < tiny { tiny } else { d };
                c = 1.0 + num / c;
                if c.abs() < tiny {
                    c = tiny
                }
                h *= d * c;
            }
            if (d * c - 1.0).abs() < 1e-15 {
                break;
            }
        }
        h
    };
    if x < (a + 1.0) / (a + b + 2.0) {
        front * fraction(x, a, b) / a
    } else {
        1.0 - front * fraction(1.0 - x, b, a) / b
    }
}
