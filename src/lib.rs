//! panKit: a workbench for prokaryote pangenomes that have already been built.
//!
//! * [`data`]: the pangenome in memory: which genomes have which gene families,
//!   what is known about each, and the backbone tree.
//! * [`read`] and [`write`]: file formats in and out.
//! * [`tree`] holds phylogenies.
//! * [`analysis`]: the built-in analyses, one file each, behind one trait.
//! * [`programs`]: other people's command-line programs, behind the same trait.
//! * [`overview`]: the backbone beside who has which genes.
//! * [`gui`]: the window.
//! * [`plot`] and [`figure`]: drawings that look the same on screen and in an SVG file.

pub mod analysis;
pub mod data;
pub mod figure;
pub mod gui;
pub mod overview;
pub mod plot;
pub mod programs;
pub mod read;
pub mod tree;
pub mod write;

/// Errors are sentences for the person at the screen.
pub type Result<T> = std::result::Result<T, String>;
