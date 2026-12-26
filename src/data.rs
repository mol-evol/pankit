//! The pangenome in memory.
use crate::{Result, tree::Tree};
use std::{
    cmp::Reverse,
    collections::{BTreeSet, HashMap, HashSet},
};

/// Presence and absence, one bit per cell.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BitMatrix {
    rows: usize,
    cols: usize,
    /// Words per row.
    stride: usize,
    words: Vec<u64>,
}

impl BitMatrix {
    pub fn new(rows: usize, cols: usize) -> Self {
        let stride = cols.div_ceil(64);
        Self { rows, cols, stride, words: vec![0; rows * stride] }
    }
    pub fn rows(&self) -> usize {
        self.rows
    }
    pub fn cols(&self) -> usize {
        self.cols
    }
    pub fn set(&mut self, row: usize, col: usize) {
        self.words[row * self.stride + col / 64] |= 1 << (col % 64)
    }
    pub fn get(&self, row: usize, col: usize) -> bool {
        self.words[row * self.stride + col / 64] >> (col % 64) & 1 == 1
    }
    pub fn row(&self, row: usize) -> &[u64] {
        &self.words[row * self.stride..(row + 1) * self.stride]
    }
    /// How many cells of a row are present.
    pub fn count(&self, row: usize) -> usize {
        self.row(row).iter().map(|w| w.count_ones() as usize).sum()
    }
    /// How many cells of a row are present between two columns, not counting the second.
    pub fn count_between(&self, row: usize, from: usize, to: usize) -> usize {
        let words = self.row(row);
        (from / 64..to.div_ceil(64))
            .map(|i| {
                let mut w = words[i];
                if i == from / 64 {
                    w &= u64::MAX << (from % 64);
                }
                if i == to / 64 {
                    w &= !(u64::MAX << (to % 64));
                }
                w.count_ones() as usize
            })
            .sum()
    }
    /// The columns present in a row.
    pub fn ones(&self, row: usize) -> impl Iterator<Item = usize> + '_ {
        self.row(row).iter().enumerate().flat_map(|(i, &word)| {
            std::iter::successors(Some(word), |w| Some(w & w.wrapping_sub(1)))
                .take_while(|&w| w != 0)
                .map(move |w| i * 64 + w.trailing_zeros() as usize)
        })
    }
    pub fn add_row(&mut self) {
        self.rows += 1;
        self.words.resize(self.rows * self.stride, 0)
    }
    /// Some of the rows, in the order given.
    pub fn pick(&self, rows: &[usize]) -> Self {
        let words = rows.iter().flat_map(|&r| self.row(r)).copied().collect();
        Self { rows: rows.len(), cols: self.cols, stride: self.stride, words }
    }
    pub fn transpose(&self) -> Self {
        let mut out = Self::new(self.cols, self.rows);
        for r in 0..self.rows {
            for c in self.ones(r) {
                out.set(c, r)
            }
        }
        out
    }
}

/// Named columns of text about genomes or gene families, one value per row.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table {
    pub columns: Vec<(String, Vec<String>)>,
}

impl Table {
    pub fn column(&self, name: &str) -> Option<&[String]> {
        self.columns.iter().find(|(n, _)| n == name).map(|(_, values)| values.as_slice())
    }
    /// The same columns with rows picked out and reordered. `None` leaves a blank.
    fn pick(&self, rows: &[Option<usize>]) -> Self {
        let pick =
            |values: &[String]| rows.iter().map(|r| r.map_or(String::new(), |r| values[r].clone())).collect();
        Self { columns: self.columns.iter().map(|(name, values)| (name.clone(), pick(values))).collect() }
    }
}

/// Genomes sorted into the groups named in one column. `None` is a missing value.
#[derive(Clone, Debug, PartialEq)]
pub struct Groups {
    pub names: Vec<String>,
    pub of: Vec<Option<usize>>,
}

impl Groups {
    pub fn sizes(&self) -> Vec<usize> {
        let mut sizes = vec![0; self.names.len()];
        for &g in self.of.iter().flatten() {
            sizes[g] += 1
        }
        sizes
    }
}

#[derive(Clone, Debug)]
pub struct Pangenome {
    pub name: String,
    pub genomes: Vec<String>,
    pub families: Vec<String>,
    /// One row per family, one column per genome.
    pub presence: BitMatrix,
    pub genome_info: Table,
    pub family_info: Table,
    /// The backbone phylogeny, holding only genomes that are in the pangenome.
    pub tree: Option<Tree>,
}

impl Pangenome {
    pub fn new(name: &str, genomes: Vec<String>, families: Vec<String>, presence: BitMatrix) -> Result<Self> {
        for (what, names) in [("genome", &genomes), ("gene family", &families)] {
            let mut seen = HashSet::new();
            if let Some(twice) = names.iter().find(|n| !seen.insert(*n)) {
                return Err(format!("The {what} {twice} appears twice."));
            }
        }
        Ok(Self {
            name: name.into(),
            genomes,
            families,
            presence,
            genome_info: Table::default(),
            family_info: Table::default(),
            tree: None,
        })
    }

    /// A pangenome with nothing in it, for asking what an analysis needs before one is open.
    pub fn nothing() -> Self {
        Self::new("", vec![], vec![], BitMatrix::new(0, 0)).expect("no names, so none twice")
    }

    /// How many genomes have each family.
    pub fn family_counts(&self) -> Vec<usize> {
        (0..self.families.len()).map(|f| self.presence.count(f)).collect()
    }

    pub fn groups(&self, column: &str) -> Result<Groups> {
        let values = self
            .genome_info
            .column(column)
            .ok_or(format!("There is no genome information called {column}."))?;
        let missing = |v: &str| ["", "na", "n/a", "nan", "null", "?"].contains(&v.to_lowercase().as_str());
        let names: Vec<String> =
            values.iter().filter(|v| !missing(v)).cloned().collect::<BTreeSet<_>>().into_iter().collect();
        let of = values.iter().map(|v| names.binary_search(v).ok()).collect();
        Ok(Groups { names, of })
    }

    /// The types of feature in it, most numerous first. None if there is nothing to choose between.
    pub fn types(&self) -> Vec<String> {
        let mut counts: HashMap<&str, usize> = HashMap::new();
        for t in self.family_info.column("Type").unwrap_or_default().iter().filter(|t| !t.is_empty()) {
            *counts.entry(t).or_default() += 1;
        }
        if counts.len() < 2 {
            return vec![];
        }
        let mut types: Vec<(&str, usize)> = counts.into_iter().collect();
        types.sort_by_key(|&(name, n)| (Reverse(n), name));
        types.into_iter().map(|(name, _)| name.into()).collect()
    }

    /// The families of one type, or all of them if the name is blank.
    pub fn of_type(&self, name: &str) -> Self {
        let Some(types) = self.family_info.column("Type").filter(|_| !name.is_empty()) else {
            return self.clone();
        };
        let keep: Vec<usize> = (0..self.families.len()).filter(|&f| types[f] == name).collect();
        Self {
            families: keep.iter().map(|&f| self.families[f].clone()).collect(),
            presence: self.presence.pick(&keep),
            family_info: self.family_info.pick(&keep.iter().map(|&f| Some(f)).collect::<Vec<_>>()),
            ..self.clone()
        }
    }

    /// The pangenome of some of the genomes, in the order given. Families stay, even if now absent.
    pub fn with_genomes(&self, keep: &[usize]) -> Self {
        let mut presence = BitMatrix::new(self.families.len(), keep.len());
        for f in 0..self.families.len() {
            for (new, &old) in keep.iter().enumerate() {
                if self.presence.get(f, old) {
                    presence.set(f, new)
                }
            }
        }
        let genomes: Vec<String> = keep.iter().map(|&g| self.genomes[g].clone()).collect();
        let kept: HashSet<&str> = genomes.iter().map(String::as_str).collect();
        let tree = self.tree.as_ref().and_then(|t| t.keep_tips(|n| kept.contains(n)).ok());
        let genome_info = self.genome_info.pick(&keep.iter().map(|&g| Some(g)).collect::<Vec<_>>());
        Self {
            name: self.name.clone(),
            genomes,
            families: self.families.clone(),
            presence,
            genome_info,
            family_info: self.family_info.clone(),
            tree,
        }
    }

    /// The genomes that are in the backbone, in the order the tree is drawn, and the tree itself.
    pub fn on_tree(&self) -> Result<(Self, Tree)> {
        let tree = self.tree.as_ref().ok_or("This needs a backbone tree.")?;
        let place: HashMap<&str, usize> =
            self.genomes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
        let order: Vec<usize> = tree.tip_names().iter().map(|t| place[t]).collect();
        Ok((self.with_genomes(&order), tree.clone()))
    }

    /// Joins a table to the genomes by name. Returns what happened, for the status line.
    pub fn add_genome_info(&mut self, names: &[String], info: Table) -> Result<String> {
        if info.columns.len() > 1000 {
            return Err(format!(
                "That table has {} columns, so it looks like a pangenome rather than genome information.",
                info.columns.len()
            ));
        }
        let place: HashMap<&str, usize> = names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
        let rows: Vec<Option<usize>> = self.genomes.iter().map(|g| place.get(g.as_str()).copied()).collect();
        let without: Vec<&str> =
            self.genomes.iter().zip(&rows).filter(|(_, r)| r.is_none()).map(|(g, _)| g.as_str()).collect();
        let found = self.genomes.len() - without.len();
        if found == 0 {
            return Err(self.no_match("table", names.first().map_or("nothing", |n| n)));
        }
        self.genome_info = info.pick(&rows);
        let mut said = format!("Information for {found} of {} genomes.", self.genomes.len());
        if !without.is_empty() {
            said += &format!(" Nothing for {}.", list(&without))
        }
        Ok(said)
    }

    /// Fits a backbone tree to the genomes. Returns what happened, for the status line.
    pub fn add_tree(&mut self, tree: Tree) -> Result<String> {
        let genomes: HashSet<&str> = self.genomes.iter().map(String::as_str).collect();
        let tips: HashSet<&str> = tree.tip_names().into_iter().collect();
        let dropped: Vec<&str> = tree.tip_names().into_iter().filter(|t| !genomes.contains(t)).collect();
        let without: Vec<&str> =
            self.genomes.iter().map(String::as_str).filter(|g| !tips.contains(g)).collect();
        let found = self.genomes.len() - without.len();
        if found < 3 {
            return Err(self.no_match("tree", tree.tip_names()[0]));
        }
        let mut said = format!("The backbone has {found} of {} genomes.", self.genomes.len());
        if !without.is_empty() {
            said += &format!(" Not in the tree: {}.", list(&without))
        }
        if !dropped.is_empty() {
            said += &format!(" Dropped from the tree: {}.", list(&dropped))
        }
        let mut kept = tree.keep_tips(|t| genomes.contains(t))?;
        // Most programs that build trees leave them without a root, written as three branches meeting.
        if tree.nodes[0].children.len() > 2 && tree.has_lengths() {
            kept = kept.rooted_at_midpoint();
            said += " It had no root, so it was rooted at its midpoint.";
        }
        self.tree = Some(kept);
        Ok(said)
    }

    fn no_match(&self, what: &str, theirs: &str) -> String {
        format!(
            "The names in this {what} don't match the pangenome. It starts with {theirs}; the pangenome starts with {}.",
            self.genomes[0]
        )
    }
}

/// "a, b and c", or "a, b, c and 12 more".
pub fn list(names: &[&str]) -> String {
    match names {
        [] => String::new(),
        [one] => one.to_string(),
        [start @ .., last] if names.len() <= 4 => format!("{} and {last}", start.join(", ")),
        _ => format!("{} and {} more", names[..3].join(", "), names.len() - 3),
    }
}
