//! How many genomes each gene family is found in.
use super::*;
use crate::plot::{Bar, Histogram, comma, count};

pub struct GeneFrequencies;

const CLASSES: [&str; 4] = ["Core", "Soft core", "Shell", "Cloud"];

impl Analysis for GeneFrequencies {
    fn about(&self) -> About {
        About {
            name: "Gene frequencies".into(),
            menu: "Pangenome".into(),
            summary: "Counts how many genomes have each gene family, and sorts families into core, shell and cloud.".into(),
            credits: vec![
                Credit::new("Tettelin H, Masignani V, Cieslewicz MJ, et al.", 2005, "Genome analysis of multiple pathogenic isolates of Streptococcus agalactiae: implications for the microbial “pan-genome”", "PNAS 102:13950–13955", "10.1073/pnas.0506758102"),
                Credit::new("Page AJ, Cummins CA, Hunt M, et al.", 2015, "Roary: rapid large-scale prokaryote pan genome analysis", "Bioinformatics 31:3691–3693", "10.1093/bioinformatics/btv421"),
            ],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        let share = (0.0, 100.0);
        vec![
            Param::number(
                "core",
                "Core, at least (%)",
                99.0,
                share,
                "Families in at least this share of genomes are core. The defaults are Roary's.",
            ),
            Param::number(
                "soft",
                "Soft core, at least (%)",
                95.0,
                share,
                "PanGenomePlus calls everything from 95% core; set both to 95 to match it.",
            ),
            Param::number("shell", "Shell, at least (%)", 15.0, share, "Anything rarer is cloud."),
            Param::switch(
                "log",
                "Logarithmic scale",
                false,
                "Shows the rare middle frequencies next to the very common ends.",
            ),
        ]
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let n = data.genomes.len();
        let limits = ["core", "soft", "shell"].map(|k| options.number(k) / 100.0 * n as f64);
        let class = |count: usize| limits.iter().position(|&l| count as f64 >= l - 1e-9).unwrap_or(3);
        let counts = data.family_counts();
        let edges = edges(n);
        let bar = |w: &[usize]| Bar { from: w[0] as f64, to: w[1] as f64, height: 0.0, series: class(w[1]) };
        let mut bars: Vec<Bar> = edges.windows(2).map(bar).collect();
        let mut totals = [0usize; 4];
        for &c in counts.iter().filter(|&&c| c > 0) {
            bars[(c - 1) / edges[1]].height += 1.0;
            totals[class(c)] += 1;
        }
        let families: usize = totals.iter().sum();
        let per_genome = counts.iter().sum::<usize>() as f64 / n as f64;
        let share = |x: usize| format!("{:.1}", 100.0 * x as f64 / families.max(1) as f64);
        let singles = counts.iter().filter(|&&c| c == 1).count();
        let table =
            CLASSES.iter().zip(totals).map(|(name, t)| vec![name.to_string(), t.to_string(), share(t)]);
        let each = data.families.iter().zip(&counts).enumerate().map(|(f, (name, &c))| {
            let mut row = vec![
                name.clone(),
                c.to_string(),
                format!("{:.1}", 100.0 * c as f64 / n as f64),
                CLASSES[class(c)].into(),
            ];
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f].clone()));
            row
        });
        let mut header = vec!["Family", "Genomes", "% of genomes", "Class"];
        header.extend(data.family_info.columns.iter().map(|(name, _)| name.as_str()));
        Ok(Report {
            title: "Gene frequencies".into(),
            notes: vec![
                format!(
                    "{} families in {} genomes; {} in the average genome.",
                    count(families),
                    count(n),
                    comma(per_genome.round())
                ),
                format!(
                    "{} families ({}%) are in one genome only. Annotation errors land here too, so treat them with care.",
                    count(singles),
                    share(singles)
                ),
            ],
            plots: vec![(
                "Gene frequencies".into(),
                Box::new(Histogram {
                    x_label: "Genomes with the family".into(),
                    y_label: "Families".into(),
                    bars,
                    series: CLASSES.map(String::from).to_vec(),
                    log: options.on("log"),
                }),
            )],
            tables: vec![
                Sheet::new("Classes", &["Class", "Families", "%"], table.collect()),
                Sheet::new("Families", &header, each.collect()),
            ],
            ..Report::default()
        })
    }
}

/// Where histogram bars start and end: one genome each, or equal steps when that would be over 100 bars.
pub fn edges(genomes: usize) -> Vec<usize> {
    (0..genomes).step_by(genomes.div_ceil(100).max(1)).chain([genomes]).collect()
}
