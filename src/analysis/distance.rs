//! How different two genomes are, from the genes they do and don't share.
//!
//! To add an index, add a line to [`INDICES`].
use super::Credit;
use crate::data::BitMatrix;
use rayon::prelude::*;

pub struct Index {
    pub name: &'static str,
    /// From the numbers of families in both genomes, only the first, only the second, and neither.
    distance: fn(f64, f64, f64, f64) -> f64,
    credit: (&'static str, u16, &'static str, &'static str, &'static str),
}

pub const INDICES: &[Index] = &[
    Index {
        name: "Jaccard",
        distance: |both, a, b, _| (a + b) / (both + a + b),
        credit: (
            "Jaccard P",
            1912,
            "The distribution of the flora in the alpine zone",
            "New Phytologist 11:37–50",
            "10.1111/j.1469-8137.1912.tb05611.x",
        ),
    },
    Index {
        name: "Dice",
        distance: |both, a, b, _| (a + b) / (2.0 * both + a + b),
        credit: (
            "Dice LR",
            1945,
            "Measures of the amount of ecologic association between species",
            "Ecology 26:297–302",
            "10.2307/1932409",
        ),
    },
    Index {
        name: "Ochiai",
        distance: |both, a, b, _| 1.0 - both / ((both + a) * (both + b)).sqrt(),
        credit: (
            "Ochiai A",
            1957,
            "Zoogeographical studies on the soleoid fishes found in Japan and its neighbouring regions II",
            "Nippon Suisan Gakkaishi 22:526–530",
            "10.2331/suisan.22.526",
        ),
    },
    Index {
        name: "Simple matching",
        distance: |both, a, b, neither| (a + b) / (both + a + b + neither),
        credit: SOKAL_MICHENER,
    },
];

pub const SOKAL_MICHENER: (&str, u16, &str, &str, &str) = (
    "Sokal RR, Michener CD",
    1958,
    "A statistical method for evaluating systematic relationships",
    "University of Kansas Science Bulletin 38:1409–1438",
    "",
);

impl Index {
    pub fn named(name: &str) -> &'static Index {
        INDICES.iter().find(|i| i.name == name).unwrap_or(&INDICES[0])
    }
    pub fn names() -> Vec<String> {
        INDICES.iter().map(|i| i.name.into()).collect()
    }
    pub fn credit(&self) -> Credit {
        let (authors, year, title, source, doi) = self.credit;
        Credit::new(authors, year, title, source, doi)
    }
}

/// A square table of distances.
#[derive(Clone, Debug)]
pub struct Distances {
    pub n: usize,
    values: Vec<f64>,
}

impl Distances {
    /// Between genomes, given one row per family and one column per genome.
    pub fn between(presence: &BitMatrix, index: &Index) -> Self {
        Self::between_rows(&presence.transpose(), index)
    }

    /// Between genomes, given one row per genome.
    pub fn between_rows(genomes: &BitMatrix, index: &Index) -> Self {
        let (n, families) = (genomes.rows(), genomes.cols() as f64);
        let sizes: Vec<f64> = (0..n).map(|g| genomes.count(g) as f64).collect();
        let mut values = vec![0.0; n * n];
        values.par_chunks_mut(n.max(1)).enumerate().for_each(|(i, row)| {
            for (j, cell) in row.iter_mut().enumerate().filter(|(j, _)| *j != i) {
                let shared =
                    genomes.row(i).iter().zip(genomes.row(j)).map(|(a, b)| (a & b).count_ones()).sum::<u32>();
                let both = shared as f64;
                let (a, b) = (sizes[i] - both, sizes[j] - both);
                // Two empty genomes are the same; an empty one and a full one share nothing.
                let d = (index.distance)(both, a, b, families - both - a - b);
                *cell = if a + b == 0.0 {
                    0.0
                } else if d.is_nan() {
                    1.0
                } else {
                    d
                };
            }
        });
        Self { n, values }
    }

    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.values[i * self.n + j]
    }
}
