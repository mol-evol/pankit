# panKit

A workbench for prokaryote pangenomes that have already been built. It opens one window, needs nothing
else installed, and works on macOS, Windows and Linux. (The name is a working title.)

## Run it

You need [Rust](https://rustup.rs) 1.95 or later.

    cargo run --release

Choose **Open the example** to try it. You can also name files on the command line, in any order after the
pangenome:

    cargo run --release -- my_output_folder backbone.nwk genomes.tsv

## What it opens

- **Pangenome:** a PanGenomePlus, Roary, Panaroo or PPanGGOLiN output folder, or one presence/absence file.
  PanGenomePlus mixes proteins, intergenic regions, tRNAs, rRNAs and CRISPRs, so you can choose one type or
  take them all.
- **Backbone tree:** any Newick file. Genomes missing from either side are left out, and panKit says which.
  A tree without a root is rooted at its midpoint.
- **Genome information:** a table with genome names in its first column and anything else in the others.

## What it does

| Menu | Analysis | Checked against |
|---|---|---|
| Pangenome | Gene frequencies: core, soft core, shell and cloud | counts in the file |
| Pangenome | Accumulation curves, Heaps' law, genomic fluidity | vegan, micropan |
| Genomes | Ordination by PCoA on four distances, PCA or correspondence analysis, each with a scree plot | vegan, ape, prcomp |
| Genomes | Group differences: PERMANOVA and PERMDISP | vegan |
| Genomes | Random forest, tested on lineages it hasn't seen, with its predictions and leading families drawn | scikit-learn |
| Trees | Gene content tree, bootstrapped and compared with the backbone | ape, phangorn |
| Trees | Gains and losses on the backbone, by parsimony | phangorn |
| Genes | Genes associated with a trait (pan-GWAS): Fisher's exact test as in Scoary, and a test of family and trait together on the backbone in place of Scoary's pairwise comparisons, with Scoary's pairwise comparisons, pyseer's fixed-effects and mixed models and treeWAS's three scores beside them ([what is and is not Scoary's](docs/trait-associations.md)) | R, Scoary, pyseer, simulation |
| Genes | Attraction and avoidance on the backbone: a coupling between two families' gains and losses, after Pagel's test of correlated evolution; not Coinfinder's method ([how the two differ](docs/coincidence-tests.md)), with the passing pairs as a network of attracting groups and the avoidance between them, saved as GraphML for Cytoscape or Gephi | phytools, simulation |
| Genes | Coincident families: Coinfinder's tests of association and avoidance, linked groups and lineage dependence (D), with each of the strongest pairs checked on the backbone | Coinfinder, caper |
| Genes | Coinfinder itself, if it is installed | the program itself |

Each analysis shows whose method it is, and **Help > Credits and citations** lists them all.

## Add an analysis

Write one file in `src/analysis/`, then add its module and its type to the lists at the top of
`src/analysis/mod.rs`. The menu entry, options form, progress bar, tables, figures, saving and credit
follow from that. The smallest useful one looks like this:

```rust
//! How many gene families each genome has.
use super::*;

pub struct GenomeSizes;

impl Analysis for GenomeSizes {
    fn about(&self) -> About {
        About {
            name: "Genome sizes".into(),
            menu: "Genomes".into(),
            summary: "Counts the gene families in each genome.".into(),
            credits: vec![],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        vec![]
    }

    fn run(&self, data: &Pangenome, _options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let of = data.presence.transpose();
        let row = |(g, name): (usize, &String)| vec![name.clone(), of.count(g).to_string()];
        let rows = data.genomes.iter().enumerate().map(row).collect();
        Ok(Report {
            title: "Genome sizes".into(),
            tables: vec![Sheet::new("Genomes", &["Genome", "Families"], rows)],
            ..Report::default()
        })
    }
}
```

## Add a command-line program

No Rust needed. **Programs > Edit my programs** opens a text file with instructions and Coinfinder's entry as
an example. Each program you describe there gets a menu entry, an options form and a results tab.

## Test it

    cargo test

`tests/make_reference.R` makes the answers that the statistics are compared with, and `tests/coinfinder`
holds Coinfinder's own output for the example. `tests/coupling.rs` also tests attraction and avoidance on
simulated families, where the truth is known.

## Licences

MIT. The fonts have their own licence, in `assets/FONTS.txt`. The example data are simulated.
