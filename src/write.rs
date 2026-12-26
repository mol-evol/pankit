//! File formats out.
use crate::data::Pangenome;

/// Presence and absence as 0 and 1, laid out like Roary's gene_presence_absence.Rtab.
pub fn matrix(p: &Pangenome) -> String {
    let mut out = format!("Gene\t{}\n", p.genomes.join("\t"));
    for (f, family) in p.families.iter().enumerate() {
        out += family;
        for g in 0..p.genomes.len() {
            out += if p.presence.get(f, g) { "\t1" } else { "\t0" };
        }
        out.push('\n');
    }
    out
}

/// The same laid out like Roary's gene_presence_absence.csv, which many programs read.
/// Gene names are made up from the genome and family, because a pangenome only holds who has what.
pub fn roary_csv(p: &Pangenome) -> String {
    let mut out = csv::WriterBuilder::new().quote_style(csv::QuoteStyle::Always).from_writer(vec![]);
    let header = crate::read::DESCRIPTIONS.iter().copied().chain(p.genomes.iter().map(String::as_str));
    out.write_record(header).expect("writing to memory");
    let products = p.family_info.column("Product");
    for (f, family) in p.families.iter().enumerate() {
        let count = p.presence.count(f).to_string();
        let mut row = vec![String::new(); crate::read::DESCRIPTIONS.len()];
        row[0] = family.clone();
        row[2] = products.map_or(String::new(), |v| v[f].clone());
        row[3..6].clone_from_slice(&[count.clone(), count, "1".into()]);
        row.extend(
            p.genomes.iter().enumerate().map(|(g, name)| {
                if p.presence.get(f, g) { format!("{name}_{family}") } else { String::new() }
            }),
        );
        out.write_record(&row).expect("writing to memory");
    }
    String::from_utf8(out.into_inner().expect("writing to memory")).expect("text in, text out")
}

/// What is known about each genome, tab-separated.
pub fn genome_info(p: &Pangenome) -> String {
    let columns = &p.genome_info.columns;
    let mut out = std::iter::once("genome")
        .chain(columns.iter().map(|(n, _)| n.as_str()))
        .collect::<Vec<_>>()
        .join("\t");
    for (g, genome) in p.genomes.iter().enumerate() {
        out.push('\n');
        out += &std::iter::once(genome.as_str())
            .chain(columns.iter().map(|(_, v)| v[g].as_str()))
            .collect::<Vec<_>>()
            .join("\t");
    }
    out + "\n"
}
