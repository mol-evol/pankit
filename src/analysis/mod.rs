//! What every analysis looks like, and the list of them.
//!
//! To add one: write a file here with a type that implements [`Analysis`], and add it to [`all`].
//! Its menu entry, options form, progress bar, tables, figures and credit then appear by themselves.

pub mod accumulation;
pub mod coincidence;
pub mod content_tree;
pub mod coupling;
pub mod distance;
pub mod forest;
pub mod frequency;
pub mod gain_loss;
pub mod groups;
pub mod ordination;
pub mod pyseer;
pub mod random;
pub mod scoary;
pub mod trait_genes;
pub mod treewas;

use crate::{Result, data::Pangenome, plot::Plot};
use std::{
    collections::BTreeMap,
    sync::atomic::{AtomicBool, AtomicU32, Ordering::Relaxed},
};

/// The built-in analyses, in menu order.
pub fn all() -> Vec<Box<dyn Analysis>> {
    vec![
        Box::new(frequency::GeneFrequencies),
        Box::new(accumulation::Accumulation),
        Box::new(ordination::Pcoa),
        Box::new(ordination::Pca),
        Box::new(ordination::Ca),
        Box::new(groups::GroupDifferences),
        Box::new(forest::RandomForest),
        Box::new(content_tree::ContentTree),
        Box::new(gain_loss::GainLoss),
        Box::new(trait_genes::TraitGenes),
        Box::new(coupling::Coupling),
        Box::new(coincidence::Coincidence),
    ]
}

pub trait Analysis: Send + Sync {
    fn about(&self) -> About;
    /// The options to offer for this pangenome.
    fn params(&self, data: &Pangenome) -> Vec<Param>;
    /// What has to be loaded or installed before this can run, if anything.
    fn needs(&self, _data: &Pangenome) -> Option<String> {
        None
    }
    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report>;
}

pub struct About {
    pub name: String,
    pub menu: String,
    pub summary: String,
    /// Whose method this is.
    pub credits: Vec<Credit>,
}

/// A paper to cite.
#[derive(Clone, Debug, PartialEq, serde::Deserialize)]
pub struct Credit {
    pub authors: String,
    pub year: u16,
    pub title: String,
    pub source: String,
    pub doi: String,
}

impl Credit {
    pub fn new(authors: &str, year: u16, title: &str, source: &str, doi: &str) -> Self {
        let [authors, title, source, doi] = [authors, title, source, doi].map(String::from);
        Self { authors, year, title, source, doi }
    }
    pub fn citation(&self) -> String {
        let doi = if self.doi.is_empty() { String::new() } else { format!(" https://doi.org/{}", self.doi) };
        format!("{} ({}) {}. {}.{doi}", self.authors, self.year, self.title, self.source)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Number(f64),
    Text(String),
    Switch(bool),
}

#[derive(Clone, Debug, PartialEq)]
pub enum Kind {
    Number { min: f64, max: f64, whole: bool },
    Choice(Vec<String>),
    Switch,
}

/// One option on an analysis's form.
#[derive(Clone, Debug, PartialEq)]
pub struct Param {
    pub key: String,
    pub label: String,
    pub help: String,
    pub kind: Kind,
    pub default: Value,
}

impl Param {
    fn new(key: &str, label: &str, kind: Kind, default: Value, help: &str) -> Self {
        Self { key: key.into(), label: label.into(), help: help.into(), kind, default }
    }
    pub fn whole(key: &str, label: &str, default: usize, (min, max): (usize, usize), help: &str) -> Self {
        let kind = Kind::Number { min: min as f64, max: max as f64, whole: true };
        Self::new(key, label, kind, Value::Number(default as f64), help)
    }
    pub fn number(key: &str, label: &str, default: f64, (min, max): (f64, f64), help: &str) -> Self {
        Self::new(key, label, Kind::Number { min, max, whole: false }, Value::Number(default), help)
    }
    /// A list to pick from. The first is the default.
    pub fn choice(key: &str, label: &str, options: Vec<String>, help: &str) -> Self {
        let first = options.first().cloned().unwrap_or_default();
        Self::new(key, label, Kind::Choice(options), Value::Text(first), help)
    }
    pub fn switch(key: &str, label: &str, default: bool, help: &str) -> Self {
        Self::new(key, label, Kind::Switch, Value::Switch(default), help)
    }
    /// The starting point for anything random, so a result can be repeated exactly.
    pub fn seed() -> Self {
        Self::whole("seed", "Random seed", 1, (0, 999_999), "The same seed gives the same result.")
    }
}

/// The settings an analysis runs with.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Options(pub BTreeMap<String, Value>);

impl Options {
    pub fn defaults(params: &[Param]) -> Self {
        Self(params.iter().map(|p| (p.key.clone(), p.default.clone())).collect())
    }
    pub fn set(&mut self, key: &str, value: Value) {
        self.0.insert(key.into(), value);
    }
    pub fn number(&self, key: &str) -> f64 {
        if let Some(Value::Number(n)) = self.0.get(key) { *n } else { 0.0 }
    }
    pub fn whole(&self, key: &str) -> usize {
        self.number(key) as usize
    }
    pub fn text(&self, key: &str) -> &str {
        if let Some(Value::Text(t)) = self.0.get(key) { t } else { "" }
    }
    pub fn on(&self, key: &str) -> bool {
        matches!(self.0.get(key), Some(Value::Switch(true)))
    }
}

/// Connects a running analysis to the window: progress one way, cancelling the other.
#[derive(Default)]
pub struct Job {
    percent: AtomicU32,
    cancelled: AtomicBool,
}

impl Job {
    /// Reports how far along the work is, and stops it with an error if it was cancelled.
    pub fn step(&self, done: usize, of: usize) -> Result<()> {
        self.percent.store((100 * done / of.max(1)) as u32, Relaxed);
        if self.cancelled.load(Relaxed) { Err("Cancelled.".into()) } else { Ok(()) }
    }
    pub fn percent(&self) -> u32 {
        self.percent.load(Relaxed)
    }
    pub fn cancel(&self) {
        self.cancelled.store(true, Relaxed);
    }
}

/// What an analysis found.
#[derive(Default)]
pub struct Report {
    pub title: String,
    /// The result in sentences, with anything to be careful about.
    pub notes: Vec<String>,
    pub plots: Vec<(String, Box<dyn Plot>)>,
    pub tables: Vec<Sheet>,
    /// Anyone to cite because of the options chosen, on top of those the analysis always credits.
    pub credits: Vec<Credit>,
    /// Anything else worth saving, such as a tree: file name and contents.
    pub files: Vec<(String, Vec<u8>)>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Sheet {
    pub name: String,
    pub header: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

impl Sheet {
    pub fn new(name: &str, header: &[&str], rows: Vec<Vec<String>>) -> Self {
        Self { name: name.into(), header: header.iter().map(|h| h.to_string()).collect(), rows }
    }
    pub fn csv(&self) -> String {
        let mut out = csv::Writer::from_writer(vec![]);
        for row in std::iter::once(&self.header).chain(&self.rows) {
            out.write_record(row).expect("writing to memory");
        }
        String::from_utf8(out.into_inner().expect("writing to memory")).expect("text in, text out")
    }
}

/// Columns of genome information to choose from.
fn columns(data: &Pangenome) -> Vec<String> {
    data.genome_info.columns.iter().map(|(name, _)| name.clone()).collect()
}

/// What to colour genomes by, if there is any genome information.
fn colour_by(data: &Pangenome) -> Option<Param> {
    let mut choices = columns(data);
    if choices.is_empty() {
        return None;
    }
    choices.push("Nothing".into());
    Some(Param::choice("group", "Colour by", choices, "Genome information to colour the genomes by."))
}
