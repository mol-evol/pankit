//! Scoary's pairwise comparisons and pyseer's two models, against the programs' own output
//! (Scoary 1.6.16 and pyseer 1.4.2 on a simulated pangenome of 300 genomes; tests/gwas).
mod common;
use common::close;
use pankit::analysis::{
    pyseer::{Fixed, Mixed, Structure, f_tail},
    scoary::{even_split, pairwise},
};
use pankit::{data::Pangenome, read, tree::Tree};
use std::{collections::HashMap, fs, path::Path};

struct Theirs {
    pairs: [usize; 3],
    best: f64,
    worst: f64,
    fixed: f64,
    mixed: f64,
}

fn simulated() -> (Pangenome, Tree, Vec<bool>, HashMap<String, Theirs>) {
    let mut p = read::pangenome(Path::new("tests/gwas")).unwrap();
    let (names, info) = read::genome_info(fs::File::open("tests/gwas/genomes.tsv").unwrap()).unwrap();
    p.add_genome_info(&names, info).unwrap();
    p.add_tree(Tree::parse(&fs::read_to_string("tests/gwas/backbone.nwk").unwrap()).unwrap()).unwrap();
    let (p, tree) = p.on_tree().unwrap();
    let groups = p.groups("trait").unwrap();
    let yes = groups.names.iter().position(|n| n == "yes").unwrap();
    let has = groups.of.iter().map(|g| *g == Some(yes)).collect();
    let theirs = fs::read_to_string("tests/gwas/theirs.csv")
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let c: Vec<&str> = line.split(',').collect();
            let n = |i: usize| c[i].parse::<f64>().unwrap();
            let pairs = [n(1) as usize, n(2) as usize, n(3) as usize];
            (c[0].to_string(), Theirs { pairs, best: n(4), worst: n(5), fixed: n(6), mixed: n(7) })
        })
        .collect();
    (p, tree, has, theirs)
}

#[test]
fn pairs_of_a_worked_example() {
    // One pair for the association (a has both, b neither) and one against (c and d have one each).
    let tree = Tree::parse("((a:1,b:1):1,(c:1,d:1):1);").unwrap();
    let found = pairwise(&tree, |g| g == 0 || g == 2, |g| g == 0 || g == 3);
    assert_eq!((found.most, found.supporting, found.opposing), (2, 1, 1));
    close(found.best_p, 1.0, 1e-12);
    close(even_split(6, 6), 0.03125, 1e-12);
    close(even_split(4, 6), 0.6875, 1e-12);
}

#[test]
fn pairwise_comparisons_agree_with_scoary() {
    let (p, tree, has, theirs) = simulated();
    let (mut same, mut same_p) = (0, 0);
    for (f, name) in p.families.iter().enumerate() {
        let (ours, t) = (pairwise(&tree, |g| p.presence.get(f, g), |g| has[g]), &theirs[name]);
        assert_eq!(ours.most, t.pairs[0], "{name}");
        if [ours.supporting, ours.opposing] == t.pairs[1..] {
            same += 1;
            close(ours.best_p, t.best, 1e-9);
            close(ours.worst_p, t.worst, 1e-9);
            same_p += 1;
        }
    }
    println!("supporting and opposing pairs as Scoary's in {same} of {} families", p.families.len());
    // In about one family in 500, Scoary counts one more supporting pair (docs/trait-associations.md).
    assert!(same * 200 >= p.families.len() * 199 && same_p == same, "{same}");
}

#[test]
fn both_models_agree_with_pyseer() {
    let (p, tree, has, theirs) = simulated();
    // pyseer was given six axes of the distances along the tree, and the tree's kinship.
    let structure = Structure::of(&tree, 6);
    let (fixed, mixed) = (Fixed::new(&has, &structure.axes), Mixed::new(&has, &structure));
    let (mut fixed_same, mut worst) = (0, 0.0f64);
    for (f, name) in p.families.iter().enumerate() {
        let (family, t) = (|g: usize| p.presence.get(f, g), &theirs[name]);
        // pyseer prints three figures.
        let apart = |ours: f64, theirs: f64| (ours / theirs).ln().abs();
        fixed_same += (apart(fixed.test(family).unwrap(), t.fixed) < 0.01) as usize;
        let m = apart(mixed.test(family).unwrap(), t.mixed);
        worst = worst.max(m);
        assert!(m < 0.01, "{name}: mixed model {:?}, pyseer {}", mixed.test(family), t.mixed);
    }
    println!(
        "fixed effects within 1% of pyseer in {fixed_same} of {}; mixed model at worst {worst}",
        p.families.len()
    );
    // Where pyseer falls back on Firth's regression, the two can stop at slightly different points.
    assert!(fixed_same * 100 >= p.families.len() * 99, "{fixed_same}");
}

#[test]
fn the_f_tail_is_right_at_known_points() {
    // scipy.stats.f.sf
    close(f_tail(4.964603, 10.0), 0.05, 1e-6);
    close(f_tail(6.720302, 298.0), 0.010002080377298193, 1e-12);
    close(f_tail(25.0, 298.0) / 9.802360828661687e-07, 1.0, 1e-9);
    close(f_tail(0.3, 7.0), 0.6009026279700935, 1e-12);
    close(f_tail(0.0, 10.0), 1.0, 1e-12);
}
