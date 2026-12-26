use pankit::{data::Table, read};
use std::path::Path;

fn matrix(text: &str) -> pankit::Result<pankit::data::Pangenome> {
    read::matrix(text.as_bytes(), "test")
}

/// Families present in a genome, by name.
fn genes(p: &pankit::data::Pangenome, genome: &str) -> Vec<String> {
    let g = p.genomes.iter().position(|x| x == genome).expect("genome is there");
    (0..p.families.len()).filter(|&f| p.presence.get(f, g)).map(|f| p.families[f].clone()).collect()
}

#[test]
fn opens_a_pangenomeplus_output_folder() {
    let p = read::pangenome(Path::new("example")).unwrap();
    assert_eq!((p.genomes.len(), p.families.len()), (60, 1851));
    assert_eq!(p.genomes[0], "SIM001");
    assert_eq!(p.families[0], "FAM_P1");
    let cells: usize = (0..p.families.len()).map(|f| p.presence.count(f)).sum();
    assert_eq!(cells, 53686, "every 1 in the file and nothing else");
    assert_eq!(p.family_info.column("Product").unwrap().len(), 1851);
    assert!(p.family_info.column("Product").unwrap().iter().any(|x| x == "conserved protein"));
    assert_eq!(p.family_info.column("Type").unwrap()[0], "Protein");
}

#[test]
fn reads_rtab_with_families_down_the_side() {
    let p = matrix("Gene\tg1\tg2\tg3\ndnaA\t1\t1\t1\nblaZ\t0\t1\t0\n").unwrap();
    assert_eq!(p.genomes, ["g1", "g2", "g3"]);
    assert_eq!(genes(&p, "g1"), ["dnaA"]);
    assert_eq!(genes(&p, "g2"), ["dnaA", "blaZ"]);
}

#[test]
fn reads_roary_csv_where_cells_hold_gene_names() {
    let head = "\"Gene\",\"Non-unique Gene name\",\"Annotation\",\"No. isolates\",\"No. sequences\",\"Avg sequences per isolate\",\"Genome Fragment\",\"Order within Fragment\",\"Accessory Fragment\",\"Accessory Order with Fragment\",\"QC\",\"Min group size nuc\",\"Max group size nuc\",\"Avg group size nuc\",\"g1\",\"g2\"\n";
    let p = matrix(&format!("{head}\"dnaA\",\"\",\"Replication, initiator\",\"2\",\"3\",\"1.5\",\"1\",\"1\",\"\",\"\",\"\",\"9\",\"9\",\"9\",\"a_1\",\"b_1\tb_2\"\n\"blaZ\",\"\",\"Beta-lactamase\",\"1\",\"1\",\"1\",\"1\",\"2\",\"\",\"\",\"\",\"9\",\"9\",\"9\",\"\",\"b_3\"\n")).unwrap();
    assert_eq!(p.genomes, ["g1", "g2"]);
    assert_eq!(genes(&p, "g1"), ["dnaA"]);
    assert_eq!(genes(&p, "g2"), ["dnaA", "blaZ"]);
    assert_eq!(p.family_info.column("Product").unwrap(), ["Replication, initiator", "Beta-lactamase"]);
}

#[test]
fn reads_panaroo_csv_with_three_description_columns() {
    let p = matrix("Gene,Non-unique Gene name,Annotation,g1,g2\nmecA,,PBP2a,,x_1\n").unwrap();
    assert_eq!(p.genomes, ["g1", "g2"]);
    assert_eq!(genes(&p, "g2"), ["mecA"]);
    assert!(genes(&p, "g1").is_empty());
}

#[test]
fn an_unlabelled_table_has_families_on_its_longer_side() {
    let wide = matrix(",f1,f2,f3,f4\ng1,1,0,0,1\ng2,1,1,0,0\n").unwrap();
    assert_eq!(wide.genomes, ["g1", "g2"]);
    assert_eq!(genes(&wide, "g2"), ["f1", "f2"]);
    let tall = matrix(",g1,g2\nf1,1,1\nf2,0,1\nf3,1,0\n").unwrap();
    assert_eq!(tall.genomes, ["g1", "g2"]);
    assert_eq!(genes(&tall, "g1"), ["f1", "f3"]);
}

#[test]
fn copy_numbers_count_as_present() {
    let p = matrix("Gene\tg1\tg2\nis3\t4\t0\n").unwrap();
    assert_eq!(genes(&p, "g1"), ["is3"]);
    assert!(genes(&p, "g2").is_empty());
}

#[test]
fn windows_files_read_the_same() {
    let p = matrix("\u{feff}Gene\tg1\tg2\r\ndnaA\t1\t0\r\n").unwrap();
    assert_eq!(p.genomes, ["g1", "g2"]);
    assert_eq!(p.families, ["dnaA"]);
    assert_eq!(genes(&p, "g1"), ["dnaA"]);
}

#[test]
fn problems_are_explained() {
    assert!(matrix("").unwrap_err().contains("empty"));
    let e = matrix("Gene\tg1\tg2\ndnaA\t1\n").unwrap_err();
    assert!(e.contains("Line 2") && e.contains("dnaA"), "{e}");
    let e = matrix("Gene\tg1\tg1\ndnaA\t1\t1\n").unwrap_err();
    assert!(e.contains("g1") && e.contains("twice"), "{e}");
    let e = matrix("Gene\tg1\tg2\ndnaA\t1\tyes\n").unwrap_err();
    assert!(e.contains("yes"), "{e}");
    let e = read::pangenome(Path::new("tests")).unwrap_err();
    assert!(e.contains("PanGenomePlus"), "{e}");
}

#[test]
fn genome_information_joins_by_name_in_any_order() {
    let mut p = matrix("Gene\tg1\tg2\tg3\ndnaA\t1\t1\t1\n").unwrap();
    let (names, info) =
        read::genome_info("strain,host,year\ng3,cattle,2019\ng1,human,\nother,pig,2020\n".as_bytes())
            .unwrap();
    let said = p.add_genome_info(&names, info).unwrap();
    assert!(said.contains('2') && said.contains("g2"), "{said}");
    assert_eq!(p.genome_info.column("host").unwrap(), ["human", "", "cattle"]);
    let g = p.groups("host").unwrap();
    assert_eq!(g.names, ["cattle", "human"]);
    assert_eq!(g.of, [Some(1), None, Some(0)]);
}

#[test]
fn na_is_a_missing_value() {
    let mut p = matrix("Gene\tg1\tg2\tg3\ndnaA\t1\t1\t1\n").unwrap();
    let info = Table { columns: vec![("host".into(), vec!["NA".into(), "pig".into(), "n/a".into()])] };
    p.add_genome_info(&["g1".into(), "g2".into(), "g3".into()], info).unwrap();
    assert_eq!(p.groups("host").unwrap().of, [None, Some(0), None]);
}

#[test]
fn information_about_other_genomes_is_refused() {
    let mut p = matrix("Gene\tg1\tg2\ndnaA\t1\t1\n").unwrap();
    let (names, info) = read::genome_info("strain\thost\nA_1\tpig\n".as_bytes()).unwrap();
    let e = p.add_genome_info(&names, info).unwrap_err();
    assert!(e.contains("A_1") && e.contains("g1"), "shows both spellings: {e}");
}

#[test]
fn keeping_some_genomes_keeps_everything_in_step() {
    let mut p = read::pangenome(Path::new("example")).unwrap();
    let (names, info) = read::genome_info(std::fs::File::open("example/genomes.tsv").unwrap()).unwrap();
    p.add_genome_info(&names, info).unwrap();
    let small = p.with_genomes(&[5, 2]);
    assert_eq!(small.genomes, ["SIM006", "SIM003"]);
    assert_eq!(small.families.len(), p.families.len());
    assert_eq!(genes(&small, "SIM003"), genes(&p, "SIM003"));
    assert_eq!(small.genome_info.column("host").unwrap()[1], p.genome_info.column("host").unwrap()[2]);
}

#[test]
fn counting_part_of_a_row_agrees_with_counting_cell_by_cell() {
    let p = read::pangenome(Path::new("example")).unwrap();
    let wide = p.presence.transpose();
    for (from, to) in [(0, 0), (0, 64), (3, 5), (63, 65), (64, 128), (100, 1700), (1800, 1851), (0, 1851)] {
        let one_by_one = (from..to).filter(|&c| wide.get(7, c)).count();
        assert_eq!(wide.count_between(7, from, to), one_by_one, "{from}..{to}");
    }
}

#[test]
fn one_type_of_feature_can_be_looked_at_alone() {
    let mut p = matrix("Genome,a,b,c,d\ng1,1,0,1,1\ng2,1,1,0,0\n").unwrap();
    assert!(p.types().is_empty(), "nothing is known about types");
    let kinds = |k: [&str; 4]| ("Type".to_string(), k.map(String::from).to_vec());
    p.family_info.columns.push(kinds(["Protein"; 4]));
    assert!(p.types().is_empty(), "one type leaves nothing to choose");
    p.family_info.columns = vec![kinds(["Protein", "tRNA", "Protein", "Intergenic"])];
    p.add_tree(pankit::tree::Tree::parse("(g1,g2,g3);").unwrap()).unwrap_err();
    assert_eq!(p.types(), ["Protein", "Intergenic", "tRNA"], "the most numerous first");

    let proteins = p.of_type("Protein");
    assert_eq!(proteins.families, ["a", "c"]);
    assert_eq!(proteins.genomes, p.genomes);
    assert_eq!(
        (genes(&proteins, "g1"), genes(&proteins, "g2")),
        (vec!["a".into(), "c".into()], vec!["a".into()])
    );
    assert_eq!(proteins.family_info.column("Type").unwrap(), ["Protein", "Protein"]);
    assert_eq!(p.of_type("").families, p.families, "no type in particular means everything");
}

#[test]
fn reads_a_list_of_genes_with_their_families() {
    let list = "compact_id\tfamily_id\tgenome_id\tfeature_type\nP1\tF2\tg2\tP\nP2\tF1\tg1\tP\nP3\tF1\tg1\tP\nI1\tF3\tg1\tI\n";
    let p = matrix(list).unwrap();
    assert_eq!(p.genomes, ["g1", "g2"]);
    assert_eq!(p.families, ["F1", "F2", "F3"]);
    assert_eq!((genes(&p, "g1"), genes(&p, "g2")), (vec!["F1".into(), "F3".into()], vec!["F2".into()]));
    assert_eq!(p.family_info.column("Type").unwrap(), ["Protein", "Protein", "Intergenic"]);
    assert!(matrix("family_id\tgenome_id\n").is_err());
}

/// Unless it is asked for downstream analysis, PanGenomePlus writes no matrix.
#[test]
fn opens_a_pangenomeplus_folder_that_has_no_matrix() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("default_run");
    std::fs::create_dir_all(folder.join("families")).unwrap();
    let list = "compact_id\tfamily_id\tgenome_id\tfeature_type\nP1\tF1\tg1\tP\nP2\tF1\tg2\tP\n";
    std::fs::write(folder.join("families/gene_to_family.tsv"), list).unwrap();
    let p = read::pangenome(&folder).unwrap();
    assert_eq!((p.name.as_str(), p.genomes.len(), p.families.len()), ("default_run", 2, 1));
}
