//! Genes associated with a trait: the exact test against R, and both tests where the truth is known.
mod common;
use common::{close, evolve, example, length, numbers, random_tree, reference};
use pankit::analysis::{
    Analysis, Job, Options,
    coupling::{Coupling, Rates, Shape, log_factorials},
    random::Random,
    trait_genes::{TraitGenes, associations, fisher},
    treewas::{scores, states, treewas},
};
use pankit::{data::BitMatrix, tree::Tree};

#[test]
fn the_exact_test_agrees_with_fisher_test() {
    let f = log_factorials(60);
    for (both, theirs) in numbers(&reference()["coupling"]["fisher"]).into_iter().enumerate() {
        close(fisher(both, 60, 20, 30, &f) / theirs, 1.0, 1e-8);
        close(fisher(both, 60, 30, 20, &f) / theirs, 1.0, 1e-8);
    }
}

fn column(sheet: &pankit::analysis::Sheet, name: &str) -> usize {
    sheet.header.iter().position(|h| h == name).unwrap_or_else(|| panic!("no column {name}"))
}

#[test]
fn the_planted_families_lead_for_their_host() {
    let p = example();
    let report = TraitGenes.run(&p, &Options::defaults(&TraitGenes.params(&p)), &Job::default()).unwrap();
    let t = &report.tables[0];
    let (host, product, passes, direction) =
        (column(t, "host"), column(t, "Product"), column(t, "Passes"), column(t, "Direction"));
    let found: Vec<_> = t
        .rows
        .iter()
        .filter(|r| r[host] == "cattle" && r[passes] == "Yes" && r[direction] == "More often")
        .collect();
    let planted = found.iter().filter(|r| r[product].contains("cattle-associated")).count();
    assert_eq!(planted, 6, "of {} found for cattle", found.len());
    assert!(t.rows[0][product].contains("cattle-associated"), "leading row {:?}", t.rows[0]);
    let plots: Vec<&str> = report.plots.iter().map(|(n, _)| n.as_str()).collect();
    assert_eq!(plots, ["Strength and evidence", "Associated families and the trait"]);
    assert!(report.notes.iter().any(|n| n.contains("not Scoary's pairwise comparisons")));
}

#[test]
fn without_a_backbone_the_exact_test_is_run_and_said_to_be_all() {
    let mut p = pankit::read::pangenome(std::path::Path::new("example")).unwrap();
    let (names, info) =
        pankit::read::genome_info(std::fs::File::open("example/genomes.tsv").unwrap()).unwrap();
    p.add_genome_info(&names, info).unwrap();
    let report = TraitGenes.run(&p, &Options::defaults(&TraitGenes.params(&p)), &Job::default()).unwrap();
    assert!(report.notes.iter().any(|n| n.contains("only the exact test")));
    assert!(!report.tables[0].header.iter().any(|h| h == "Coupling"));
    assert!(report.tables[0].rows.iter().all(|r| r.len() == report.tables[0].header.len()));
}

#[test]
fn a_trait_that_follows_the_tree_fools_the_exact_test_and_not_the_backbone_test() {
    let mut rng = Random::new(21);
    let tree = random_tree(300, &mut rng);
    let shape = Shape::of(&tree).unwrap();
    // A trait that changed about 6 times, and 400 families that have nothing to do with it.
    let slow = Rates { gain: 6.0 / length(&tree), loss: 6.0 / length(&tree) };
    let has: Vec<bool> = loop {
        let t: Vec<bool> = evolve(&tree, slow, slow, 0.0, &mut rng).iter().map(|s| s & 1 == 1).collect();
        let with = t.iter().filter(|h| **h).count();
        if (60..=240).contains(&with) {
            break t;
        }
    };
    let r = Rates { gain: 10.0 / length(&tree), loss: 10.0 / length(&tree) };
    let mut presence = BitMatrix::new(400, 300);
    for f in 0..400 {
        let states = evolve(&tree, r, r, 0.0, &mut rng);
        states.iter().enumerate().filter(|(_, s)| **s & 1 == 1).for_each(|(g, _)| presence.set(f, g));
    }
    let found = associations(Some(&shape), &presence, &has, 0.05, &Job::default()).unwrap();
    let share = |p: &dyn Fn(&pankit::analysis::trait_genes::Association) -> f64| {
        found.rows.iter().filter(|a| p(a) < 0.05).count() as f64 / found.rows.len() as f64
    };
    let (exact, backbone) = (share(&|a| a.exact), share(&|a| a.p.unwrap()));
    println!("{} families; called at 0.05: exact test {exact}, on the backbone {backbone}", found.rows.len());
    assert!(exact > 0.2 && backbone < 0.07, "exact {exact}, backbone {backbone}");
}

// ---- the networks

#[test]
fn the_network_has_every_passing_pair_and_opens_as_graphml() {
    let p = example();
    let report = Coupling.run(&p, &Options::defaults(&Coupling.params(&p)), &Job::default()).unwrap();
    assert_eq!(report.plots[1].0, "Network");
    let (name, bytes) = &report.files[0];
    assert!(name.ends_with(".graphml"));
    let text = String::from_utf8(bytes.clone()).unwrap();
    let doc = roxmltree::Document::parse(&text).unwrap();
    let count = |tag: &str| doc.descendants().filter(|n| n.has_tag_name(tag)).count();
    let passing = report.tables[0].rows.iter().filter(|r| r[8] == "Yes").count();
    assert_eq!(count("edge"), passing);
    assert!(count("node") >= 2 && count("node") <= 2 * passing);
    // Every family in the picture says what it is when the pointer is on it.
    let figure = report.plots[1].1.draw(900.0, 600.0);
    assert_eq!(figure.hover.len(), count("node"));
    assert!(figure.hover.iter().any(|(_, text)| text.contains("cattle-associated")));
}

// ---- treeWAS's scores, written from the paper

#[test]
fn the_three_scores_of_a_worked_example() {
    // Four genomes in two pairs; the trait is in the first pair.
    let tree = Tree::parse("((a:1,b:1):1,(c:1,d:1):1);").unwrap();
    let (has, _) = states(&tree, |g| g < 2);
    // A family in the same genomes: together at every tip, one branch where both change.
    let (same, changes) = states(&tree, |g| g < 2);
    assert_eq!(changes, 1);
    let s = scores(&tree, &has, &same);
    close(s[0], 1.0, 1e-12);
    close(s[1], 1.0, 1e-12);
    close(s[2], 16.0 / 3.0, 1e-12);
    // A family in the other pair: apart at every tip, never changing on the same branch.
    let (other, _) = states(&tree, |g| g >= 2);
    let s = scores(&tree, &has, &other);
    close(s[0], 1.0, 1e-12);
    close(s[1], 0.0, 1e-12);
    close(s[2], 4.0, 1e-12);
}

#[test]
fn treewas_finds_the_planted_families_and_few_unrelated_ones() {
    let (p, tree) = example().on_tree().unwrap();
    let units = pankit::analysis::coupling::units(&p.presence, 0.05);
    let host = p.groups("host").unwrap();
    let cattle = host.names.iter().position(|n| n == "cattle").unwrap();
    let has: Vec<bool> = host.of.iter().map(|g| *g == Some(cattle)).collect();
    let run = || treewas(&tree, &p.presence, &units, &has, 1, &Job::default()).unwrap();
    let (found, again) = (run(), run());
    assert_eq!(found.p, again.p);
    let product = p.family_info.column("Product").unwrap();
    let planted: Vec<usize> =
        (0..units.len()).filter(|&u| product[units[u][0]].contains("cattle-associated")).collect();
    assert_eq!(planted.len(), 6);
    let hits = planted.iter().filter(|&&u| found.found[u]).count();
    let others = found.found.iter().filter(|f| **f).count() - hits;
    println!(
        "treeWAS on the example: {hits} of 6 planted families found, {others} others of {}",
        units.len()
    );
    assert!(hits >= 4 && others <= 3, "{hits} planted, {others} others");
    assert!(found.p.iter().flatten().all(|p| *p > 0.0 && *p <= 1.0));
}

#[test]
fn treewas_scores_of_unrelated_families_are_seldom_in_the_tail() {
    let mut rng = Random::new(8);
    let tree = random_tree(200, &mut rng);
    let slow = Rates { gain: 8.0 / length(&tree), loss: 8.0 / length(&tree) };
    let has: Vec<bool> = evolve(&tree, slow, slow, 0.0, &mut rng).iter().map(|s| s & 1 == 1).collect();
    let r = Rates { gain: 20.0 / length(&tree), loss: 20.0 / length(&tree) };
    let mut presence = BitMatrix::new(300, 200);
    for f in 0..300 {
        let states = evolve(&tree, r, r, 0.0, &mut rng);
        states.iter().enumerate().filter(|(_, s)| **s & 1 == 1).for_each(|(g, _)| presence.set(f, g));
    }
    let units = pankit::analysis::coupling::units(&presence, 0.05);
    let found = treewas(&tree, &presence, &units, &has, 1, &Job::default()).unwrap();
    for score in 0..3 {
        let share = found.p.iter().filter(|p| p[score] < 0.05).count() as f64 / found.p.len() as f64;
        println!("score {}: {share} of unrelated families below 0.05", score + 1);
        assert!(share < 0.12, "score {}: {share}", score + 1);
    }
    assert!(found.found.iter().filter(|f| **f).count() <= 1);
}
