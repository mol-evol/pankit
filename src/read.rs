//! File formats in.
use crate::{
    Result,
    analysis::Sheet,
    data::{BitMatrix, Pangenome, Table},
    tree::Tree,
};
use std::{
    collections::{BTreeMap, HashMap},
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
};

/// Columns that Roary, Panaroo and PPanGGOLiN put before the genomes.
pub const DESCRIPTIONS: [&str; 14] = [
    "Gene",
    "Non-unique Gene name",
    "Annotation",
    "No. isolates",
    "No. sequences",
    "Avg sequences per isolate",
    "Genome Fragment",
    "Order within Fragment",
    "Accessory Fragment",
    "Accessory Order with Fragment",
    "QC",
    "Min group size nuc",
    "Max group size nuc",
    "Avg group size nuc",
];

/// Opens a pangenome: an output folder from PanGenomePlus, Roary, Panaroo or PPanGGOLiN, or one matrix file.
pub fn pangenome(path: &Path) -> Result<Pangenome> {
    let name = path.file_stem().map_or("pangenome".into(), |n| n.to_string_lossy());
    if !path.is_dir() {
        return matrix(open(path)?, &name);
    }
    // PanGenomePlus always writes the list of genes, and the matrix only when asked for more.
    let plus = ["matrices/presence_absence_matrix.csv", "families/gene_to_family.tsv"].map(|f| path.join(f));
    if let Some(file) = plus.iter().find(|f| f.exists()) {
        let mut p = matrix(open(file)?, &name)?;
        add_pangenomeplus_info(&mut p, path);
        return Ok(p);
    }
    ["gene_presence_absence.csv", "gene_presence_absence.Rtab", "matrix.csv"].iter().map(|f| path.join(f)).find(|f| f.exists())
        .ok_or(format!("No pangenome in {name}. Choose a PanGenomePlus, Roary, Panaroo or PPanGGOLiN output folder, or a presence/absence file."))
        .and_then(|f| matrix(open(&f)?, &name))
}

fn open(path: &Path) -> Result<File> {
    File::open(path).map_err(|e| format!("Couldn't open {}: {e}.", path.display()))
}

/// Files that PanGenomePlus writes beside its matrix, the column to take, and what to call it.
const BESIDE: [(&str, &str, &str); 2] = [
    ("matrices/family_summary.tsv", "Feature_Type", "Type"),
    ("roary/roary_compatible_output.csv", "Annotation", "Product"),
];

/// Adds feature types and product names, where those files are there.
fn add_pangenomeplus_info(p: &mut Pangenome, folder: &Path) {
    for (file, column, title) in BESIDE {
        if let Ok(f) = open(&folder.join(file)) {
            add_family_info(p, f, column, title);
        }
    }
}

/// PanGenomePlus's codes for types of feature, spelled out.
fn feature_type(code: &str) -> &str {
    match code {
        "P" => "Protein",
        "I" => "Intergenic",
        "T" => "tRNA",
        "R" => "rRNA",
        "C" => "CRISPR",
        other => other,
    }
}

fn add_family_info(p: &mut Pangenome, from: impl Read, column: &str, title: &str) {
    if p.family_info.column(title).is_some() {
        return;
    }
    let Ok((names, info)) = genome_info(from) else { return };
    let Some(values) = info.column(column) else { return };
    let of: HashMap<&str, &str> =
        names.iter().map(String::as_str).zip(values.iter().map(String::as_str)).collect();
    let value = |f: &String| feature_type(of.get(f.as_str()).copied().unwrap_or("")).to_string();
    p.family_info.columns.push((title.into(), p.families.iter().map(value).collect()));
}

/// The simulated pangenome that comes with panKit, laid out as PanGenomePlus would.
pub fn example() -> Result<Pangenome> {
    let mut p = matrix(
        include_bytes!("../example/matrices/presence_absence_matrix.csv").as_slice(),
        "Example (simulated)",
    )?;
    let files: [&[u8]; 2] = [
        include_bytes!("../example/matrices/family_summary.tsv"),
        include_bytes!("../example/roary/roary_compatible_output.csv"),
    ];
    for (file, (_, column, title)) in files.into_iter().zip(BESIDE) {
        add_family_info(&mut p, file, column, title);
    }
    let (names, info) = genome_info(include_bytes!("../example/genomes.tsv").as_slice())?;
    p.add_genome_info(&names, info)?;
    p.add_tree(Tree::parse(include_str!("../example/backbone.nwk"))?)?;
    Ok(p)
}

/// Reads any presence/absence table: 0/1, copy numbers, or gene names in the cells; genomes across or down;
/// or a list of genes with the family and genome of each.
pub fn matrix(from: impl Read, name: &str) -> Result<Pangenome> {
    let mut rows = Rows::new(from, None)?;
    let header = rows.next().ok_or("The file is empty.")??;
    let place = |name: &str| header.iter().position(|h| h == name);
    if let (Some(family), Some(genome)) = (place("family_id"), place("genome_id")) {
        return gene_list(rows, family, genome, place("feature_type"), name);
    }
    let describes = |h: &str| DESCRIPTIONS.contains(&h);
    // The first column names the rows; genomes (or families) start after any descriptions.
    let start = 1 + header.iter().skip(1).take_while(|h| describes(h)).count();
    let holds_names = start > 1;
    let across = header[start..].to_vec();
    let product = header.iter().position(|h| h == "Annotation");
    let (mut down, mut products, mut bits) = (vec![], vec![], BitMatrix::new(0, across.len()));
    for (i, row) in rows.enumerate() {
        let row = row?;
        if row.len() != header.len() {
            return Err(format!(
                "Line {} ({}) has {} values but the header has {}.",
                i + 2,
                row[0],
                row.len() - 1,
                header.len() - 1
            ));
        }
        bits.add_row();
        for (c, cell) in row[start..].iter().enumerate() {
            let cell = cell.trim();
            let present = if holds_names || cell.is_empty() {
                !cell.is_empty()
            } else {
                cell.parse::<f64>().map_err(|_| {
                    format!("Line {} ({}) says {cell} where a 0 or 1 should be.", i + 2, row[0])
                })? > 0.0
            };
            if present {
                bits.set(down.len(), c)
            }
        }
        if let Some(p) = product {
            products.push(row[p].clone())
        }
        down.push(row[0].clone());
    }
    if down.is_empty() || across.is_empty() {
        return Err("The file has a header but no gene families.".into());
    }
    let first = header[0].to_lowercase();
    let genomes_down = match first.as_str() {
        "genome" | "genomes" | "strain" | "isolate" | "sample" => true,
        "gene" | "genes" | "family" | "gene_family" | "cluster" | "orthogroup" => false,
        _ => down.len() < across.len(),
    };
    if genomes_down {
        return Pangenome::new(name, down, across, bits.transpose());
    }
    let mut p = Pangenome::new(name, across, down, bits)?;
    if product.is_some() {
        p.family_info.columns.push(("Product".into(), products))
    }
    Ok(p)
}

/// A row for each gene, saying which family and which genome it belongs to.
fn gene_list(rows: Rows, family: usize, genome: usize, kind: Option<usize>, name: &str) -> Result<Pangenome> {
    // Each name's place in order of first appearance; the maps themselves are in alphabetical order.
    let (mut families, mut genomes) = (BTreeMap::new(), BTreeMap::new());
    let (mut kinds, mut cells) = (vec![], vec![]);
    for row in rows {
        let row = row?;
        let value = |i: usize| row.get(i).cloned().unwrap_or_default();
        let (next_family, next_genome) = (families.len(), genomes.len());
        let f = *families.entry(value(family)).or_insert(next_family);
        if f == next_family {
            kinds.push(kind.map_or(String::new(), value));
        }
        cells.push((f, *genomes.entry(value(genome)).or_insert(next_genome)));
    }
    if cells.is_empty() {
        return Err("The file has a header but no genes.".into());
    }
    let alphabetical = |names: &BTreeMap<String, usize>| {
        let mut to = vec![0; names.len()];
        for (new, &old) in names.values().enumerate() {
            to[old] = new
        }
        to
    };
    let (row, column) = (alphabetical(&families), alphabetical(&genomes));
    let mut presence = BitMatrix::new(families.len(), genomes.len());
    for (f, g) in cells {
        presence.set(row[f], column[g])
    }
    let types = families.values().map(|&f| feature_type(&kinds[f]).to_string()).collect();
    let (genomes, families) = (genomes.into_keys().collect(), families.into_keys().collect());
    let mut p = Pangenome::new(name, genomes, families, presence)?;
    if kind.is_some() {
        p.family_info.columns.push(("Type".into(), types));
    }
    Ok(p)
}

/// A table with names in its first column: the names, and everything else.
pub fn genome_info(from: impl Read) -> Result<(Vec<String>, Table)> {
    let mut rows = Rows::new(from, None)?;
    let header = rows.next().ok_or("The file is empty.")??;
    let (mut names, mut columns) =
        (vec![], header[1..].iter().map(|h| (h.clone(), vec![])).collect::<Vec<_>>());
    if columns.is_empty() {
        return Err("The file has only one column. Separate columns with tabs or commas.".into());
    }
    for row in rows {
        let row = row?;
        names.push(row[0].clone());
        for (i, (_, values)) in columns.iter_mut().enumerate() {
            values.push(row.get(i + 1).cloned().unwrap_or_default())
        }
    }
    Ok((names, Table { columns }))
}

/// Any table that a program wrote. Files without column names need them given.
pub fn sheet(from: &[u8], name: &str, commas: bool, header: Option<Vec<String>>) -> Result<Sheet> {
    let mut rows = Rows::new(from, Some(if commas { b',' } else { b'\t' }))?;
    let header = match header {
        Some(h) => h,
        None => rows.next().ok_or("The file is empty.")??,
    };
    let mut rows = rows.collect::<Result<Vec<_>>>()?;
    for row in &mut rows {
        row.resize(header.len(), String::new());
    }
    Ok(Sheet { name: name.into(), header, rows })
}

/// Rows of a text table, separated by whichever of tab, comma or semicolon the header uses most.
struct Rows {
    records: csv::ByteRecordsIntoIter<Box<dyn Read>>,
}

impl Rows {
    fn new(from: impl Read, delimiter: Option<u8>) -> Result<Self> {
        let mut from = BufReader::new(from);
        let start = from.fill_buf().map_err(|e| format!("Couldn't read the file: {e}."))?;
        let header = start.split(|&b| b == b'\n').next().unwrap_or(&[]);
        let uses = |d: &&u8| header.iter().filter(|b| b == d).count();
        let delimiter = delimiter.unwrap_or(*b";\t,".iter().max_by_key(uses).expect("there are three"));
        let mut text = vec![];
        from.read_to_end(&mut text).map_err(|e| format!("Couldn't read the file: {e}."))?;
        let boxed: Box<dyn Read> = Box::new(std::io::Cursor::new(text));
        Ok(Self {
            records: csv::ReaderBuilder::new()
                .delimiter(delimiter)
                .has_headers(false)
                .flexible(true)
                .from_reader(boxed)
                .into_byte_records(),
        })
    }
}

impl Iterator for Rows {
    type Item = Result<Vec<String>>;
    fn next(&mut self) -> Option<Self::Item> {
        let record = self.records.next()?;
        Some(
            record
                .map_err(|e| format!("Couldn't read the file: {e}."))
                .map(|r| r.iter().map(|c| String::from_utf8_lossy(c).trim().to_string()).collect()),
        )
    }
}
