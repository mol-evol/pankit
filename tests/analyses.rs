//! Every rewritten method has to give the original program's answer.
mod common;
use common::{close, example, numbers, reference};
use pankit::analysis::{
    self, Analysis, Job, Options, Value, accumulation,
    content_tree::{average_linkage, neighbour_joining},
    distance::{Distances, INDICES, Index},
    forest, frequency, gain_loss, groups, ordination,
    random::Random,
};
use pankit::tree::{Tree, robinson_foulds};

fn jaccard() -> Distances {
    Distances::between(&example().presence, Index::named("Jaccard"))
}

// ---- distances: vegan

#[test]
fn distances_agree_with_vegan() {
    let (p, r) = (example(), reference());
    for (index, key) in
        [("Jaccard", "jaccard"), ("Dice", "dice"), ("Ochiai", "ochiai"), ("Simple matching", "simple")]
    {
        let d = Distances::between(&p.presence, Index::named(index));
        for (j, theirs) in numbers(&r[key]).into_iter().enumerate() {
            close(d.get(0, j + 1), theirs, 1e-9);
            close(d.get(j + 1, 0), theirs, 1e-9);
        }
        assert_eq!(d.get(3, 3), 0.0);
    }
}

#[test]
fn genomes_with_no_genes_are_not_a_division_by_zero() {
    assert!(!INDICES.is_empty());
    let empty = pankit::data::BitMatrix::new(4, 3);
    for index in INDICES {
        assert_eq!(Distances::between(&empty, index).get(0, 1), 0.0, "{}", index.name);
    }
}

// ---- ordination: cmdscale and ape

#[test]
fn ordination_agrees_with_cmdscale() {
    let (r, o) = (reference(), ordination::pcoa(&jaccard(), 3));
    for (ours, theirs) in o.eigenvalues.iter().zip(numbers(&r["pcoa_eig"])) {
        close(*ours, theirs, 1e-8);
    }
    for (ours, theirs) in o.share.iter().zip(numbers(&r["pcoa_rel"])) {
        close(*ours, theirs, 1e-8);
    }
    for (g, row) in r["pcoa_axes"].as_array().unwrap().iter().enumerate() {
        for (axis, theirs) in numbers(row).into_iter().enumerate() {
            close(o.axes[axis][g].abs(), theirs, 1e-7);
        }
    }
}

// ---- group differences: adonis2 and betadisper

fn hosts() -> Vec<usize> {
    example().groups("host").unwrap().of.into_iter().map(Option::unwrap).collect()
}

#[test]
fn permanova_agrees_with_adonis2() {
    let r = &reference()["permanova"];
    let a = groups::permanova(&jaccard(), &hosts(), None, 9999, 1, &Job::default()).unwrap();
    close(a.f, r["F"].as_f64().unwrap(), 1e-6);
    close(a.r2, r["R2"].as_f64().unwrap(), 1e-8);
    let ss = numbers(&r["SS"]);
    close(a.between, ss[0], 1e-8);
    close(a.within, ss[1], 1e-8);
    close(a.p, r["p"].as_f64().unwrap(), 0.006); // both are estimates from 9,999 shuffles
}

#[test]
fn shuffling_within_blocks_keeps_each_block_together() {
    // Group and block are the same thing here, so no shuffle can change anything.
    let of = hosts();
    let a = groups::permanova(&jaccard(), &of, Some(&of), 99, 1, &Job::default()).unwrap();
    assert_eq!(a.p, 1.0);
}

#[test]
fn dispersion_agrees_with_betadisper() {
    let r = &reference()["dispersion"];
    let d = groups::dispersion(&jaccard(), &hosts(), 9999, 1);
    for (ours, theirs) in d.distances.iter().zip(numbers(&r["distances"])) {
        close(*ours, theirs, 1e-8);
    }
    close(d.f, r["F"].as_f64().unwrap(), 1e-6);
    close(d.p, r["p"].as_f64().unwrap(), 0.02);
}

// ---- gene frequencies

#[test]
fn bars_cover_equal_numbers_of_genomes() {
    // Uneven bars would put false spikes in the middle of the U.
    assert_eq!(frequency::edges(60), (0..=60).collect::<Vec<_>>());
    let e = frequency::edges(250);
    assert_eq!((e[0], e[1], e[2], e[e.len() - 1]), (0, 3, 6, 250));
    assert!(e.windows(2).rev().skip(1).all(|w| w[1] - w[0] == 3));
}

#[test]
fn classes_follow_the_thresholds() {
    let p = example();
    let mut options = Options::defaults(&frequency::GeneFrequencies.params(&p));
    let core = |options: &Options| {
        frequency::GeneFrequencies.run(&p, options, &Job::default()).unwrap().tables[0].rows[0][1].clone()
    };
    assert_eq!(core(&options), "653"); // in all 60, since 59 of 60 is 98.3%
    options.set("core", Value::Number(95.0));
    assert_eq!(core(&options), "691"); // what PanGenomePlus calls core
}

// ---- accumulation: vegan's exact curve and micropan

#[test]
fn accumulation_agrees_with_specaccum() {
    let p = example();
    let (pan, core) = accumulation::expected(&p.family_counts(), p.genomes.len());
    for (ours, theirs) in pan.iter().zip(numbers(&reference()["accumulation"])) {
        close(*ours, theirs, 1e-6);
    }
    assert_eq!(pan[59].round() as usize, 1851);
    let everywhere = p.family_counts().iter().filter(|&&c| c == 60).count();
    close(core[59], everywhere as f64, 1e-9);
    close(core[0], pan[0], 1e-9);
}

#[test]
fn openness_agrees_with_micropan() {
    let (p, r) = (example(), &reference()["heaps"]);
    let h = accumulation::heaps(&accumulation::expected(&p.family_counts(), 60).0);
    close(h.alpha, r["alpha"].as_f64().unwrap(), 0.02); // micropan averages 3,000 random orders; ours is exact
    close(h.intercept, r["Intercept"].as_f64().unwrap(), 6.0);
}

// ---- trees from gene content: ape and phangorn

#[test]
fn neighbour_joining_agrees_with_ape() {
    let ours = neighbour_joining(&jaccard(), &example().genomes);
    let theirs = Tree::parse(reference()["nj"].as_str().unwrap()).unwrap();
    assert_eq!(robinson_foulds(&ours, &theirs).unwrap().differing, 0);
    let total = |t: &Tree| t.nodes.iter().filter_map(|n| n.length).sum::<f64>();
    close(total(&ours), total(&theirs), 1e-6);
}

#[test]
fn average_linkage_agrees_with_phangorn() {
    let ours = average_linkage(&jaccard(), &example().genomes);
    let theirs = Tree::parse(reference()["upgma"].as_str().unwrap()).unwrap();
    assert_eq!(robinson_foulds(&ours, &theirs).unwrap().differing, 0);
}

// ---- gains and losses: phangorn

#[test]
fn gains_and_losses_agree_with_phangorn() {
    let (p, tree) = example().on_tree().unwrap();
    let (r, all) = (reference(), gain_loss::reconstruct(&tree, &p.presence).families);
    let mut compared = 0;
    for (name, h) in p.families.iter().zip(&all) {
        let Some(theirs) = r["changes"].get(name) else {
            assert_eq!(h.changes(), 0, "{name} is in every genome");
            continue;
        };
        assert_eq!(h.changes() as u64, theirs.as_u64().unwrap(), "{name}");
        close(h.consistency().unwrap(), r["ci"][name].as_f64().unwrap(), 1e-9);
        match (h.retention(), r["ri"][name].as_f64()) {
            (Some(ours), Some(theirs)) => close(ours, theirs, 1e-9),
            (ours, theirs) => assert_eq!(ours, theirs, "{name}"),
        }
        compared += 1;
    }
    assert!(compared > 1000);
}

#[test]
fn a_gene_in_one_clade_was_gained_once() {
    let tree = Tree::parse("(((a,b),(c,d)),(e,f));").unwrap();
    let mut m = pankit::data::BitMatrix::new(2, 6);
    for t in [0, 1] {
        m.set(0, t); // only in a and b
    }
    for t in [0, 1, 2, 4, 5] {
        m.set(1, t); // missing from d alone
    }
    let h = gain_loss::reconstruct(&tree, &m).families;
    assert_eq!((h[0].gains, h[0].losses), (1, 0));
    assert_eq!((h[1].gains, h[1].losses), (0, 1));
}

// ---- random forest

#[test]
fn the_forest_finds_the_planted_genes() {
    let p = example();
    let f = forest::Forest::grow(&forest::Features::of(&p.presence), &hosts(), 3, 300, 1, &Job::default())
        .unwrap();
    let product = p.family_info.column("Product").unwrap();
    let top: Vec<&str> = f.ranked().iter().take(5).map(|&(family, _)| product[family].as_str()).collect();
    assert_eq!(top, ["cattle-associated protein (planted)"; 5]);
}

#[test]
fn a_forest_cannot_predict_noise() {
    let p = example();
    let mut rng = Random::new(3);
    let mut coin: Vec<usize> = (0..60).map(|i| i % 2).collect();
    rng.shuffle(&mut coin);
    let held = forest::cross_validate(
        &forest::Features::of(&p.presence),
        &coin,
        2,
        &forest::random_folds(60, 5, 1),
        200,
        1,
        &Job::default(),
    )
    .unwrap();
    close(forest::balanced_accuracy(&coin, &held, 2), 0.5, 0.17);
}

#[test]
fn whole_lineages_are_held_out_together() {
    let p = example();
    let (on_tree, tree) = p.on_tree().unwrap();
    let clades = forest::clades(&tree, 6);
    let lineage = on_tree.groups("lineage").unwrap().of;
    // Cutting the backbone into six gives back the six simulated lineages.
    for i in 0..60 {
        for j in 0..i {
            assert_eq!(clades[i] == clades[j], lineage[i] == lineage[j]);
        }
    }
    let folds = forest::folds_of_groups(&clades, 3);
    for i in 0..60 {
        for j in 0..i {
            assert!(clades[i] != clades[j] || folds[i] == folds[j]);
        }
    }
    assert_eq!(folds.iter().max(), Some(&2));
}

// ---- everything, as the window runs it

#[test]
fn every_analysis_runs_with_its_defaults_and_is_repeatable() {
    let p = example();
    for a in analysis::all() {
        let name = a.about().name;
        assert_eq!(a.needs(&p), None, "{name}");
        let options = Options::defaults(&a.params(&p));
        let run = || a.run(&p, &options, &Job::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (one, two) = (run(), run());
        assert!(!one.plots.is_empty() || !one.tables.is_empty(), "{name} shows nothing");
        assert_eq!(one.tables, two.tables, "{name} gave two different answers");
        for t in &one.tables {
            assert!(t.rows.iter().all(|r| r.len() == t.header.len()), "{name}: uneven table {}", t.name);
        }
    }
}

#[test]
fn the_distance_chosen_is_credited_too() {
    let p = example();
    for a in analysis::all() {
        let mut options = Options::defaults(&a.params(&p));
        if options.text("distance").is_empty() {
            continue;
        }
        options.set("distance", Value::Text("Ochiai".into()));
        let r = a.run(&p, &options, &Job::default()).unwrap();
        assert!(r.credits.iter().any(|c| c.authors.starts_with("Ochiai")), "{}", a.about().name);
    }
}

#[test]
fn every_analysis_can_be_cancelled() {
    let (p, job) = (example(), Job::default());
    job.cancel();
    for a in analysis::all() {
        let options = Options::defaults(&a.params(&p));
        assert_eq!(a.run(&p, &options, &job).err().as_deref(), Some("Cancelled."), "{}", a.about().name);
    }
}

#[test]
fn what_is_missing_is_named() {
    let bare = pankit::read::pangenome(std::path::Path::new("example")).unwrap();
    for a in analysis::all() {
        let name = a.about().name;
        match (name.as_str(), a.needs(&bare)) {
            ("Group differences" | "Random forest", Some(what)) => {
                assert!(what.contains("genome information"), "{what}")
            }
            ("Gains and losses", Some(what)) => assert!(what.contains("backbone"), "{what}"),
            (_, needs) => assert_eq!(needs, None, "{name}"),
        }
    }
}

#[test]
fn group_analyses_leave_out_genomes_with_no_value() {
    let mut p = example();
    p.genome_info.columns[0].1[0] = String::new();
    for a in analysis::all()
        .iter()
        .filter(|a| ["Group differences", "Random forest"].contains(&a.about().name.as_str()))
    {
        let mut options = Options::defaults(&a.params(&p));
        options.set("group", Value::Text("host".into()));
        let r = a.run(&p, &options, &Job::default()).unwrap();
        assert!(r.notes.iter().any(|n| n.contains("1 genome") && n.contains("left out")), "{:?}", r.notes);
    }
}
