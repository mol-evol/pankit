//! Every rewritten method has to give the original program's answer.
mod common;
use common::{close, example, numbers, reference};
use pankit::analysis::{
    self, Analysis, Job, Options, Value, accumulation, coincidence,
    content_tree::{average_linkage, neighbour_joining},
    distance::{Distances, INDICES, Index},
    forest, frequency, gain_loss, groups, ordination,
    random::Random,
};
use pankit::tree::{Tree, robinson_foulds};
use std::collections::HashMap;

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

// ---- PCA and correspondence analysis: prcomp and vegan

fn agrees(o: &ordination::Ordinated, r: &serde_json::Value, eigenvalues: &str) {
    let p = example();
    for (ours, theirs) in o.eigenvalues.iter().zip(numbers(&r[eigenvalues])) {
        close(*ours, theirs, 1e-8);
    }
    close(o.eigenvalues[0] / o.share[0], r["total"].as_f64().unwrap(), 1e-8);
    for (g, row) in r["genomes"].as_array().unwrap().iter().enumerate() {
        for (axis, theirs) in numbers(row).into_iter().enumerate() {
            close(o.axes[axis][g].abs(), theirs, 1e-7);
        }
    }
    let names = reference()["ord_families"].as_array().unwrap().clone();
    for (name, row) in names.iter().zip(r["families"].as_array().unwrap()) {
        let f = p.families.iter().position(|f| f == name.as_str().unwrap()).unwrap();
        let ours = o.families.iter().find(|x| x.family == f).unwrap();
        for (axis, theirs) in numbers(row).into_iter().enumerate() {
            close(ours.at[axis].abs(), theirs, 1e-7);
        }
    }
    // What each family adds to an axis sums to all of it.
    for axis in 0..3 {
        close(o.families.iter().map(|f| f.share[axis]).sum(), 1.0, 1e-9);
    }
}

#[test]
fn pca_agrees_with_prcomp() {
    agrees(&ordination::pca(&example().presence, 3), &reference()["pca"], "variance");
}

#[test]
fn correspondence_analysis_agrees_with_vegan() {
    agrees(&ordination::ca(&example().presence, 3).unwrap(), &reference()["ca"], "inertia");
}

#[test]
fn a_genome_with_no_families_stops_correspondence_analysis_with_a_reason() {
    let mut m = pankit::data::BitMatrix::new(3, 3);
    [(0, 0), (1, 0), (1, 1), (2, 1)].into_iter().for_each(|(f, g)| m.set(f, g));
    assert!(ordination::ca(&m, 2).err().unwrap().contains("no gene families"));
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
            ("Group differences" | "Random forest" | "Genes associated with a trait", Some(what)) => {
                assert!(what.contains("genome information"), "{what}")
            }
            ("Gains and losses" | "Attraction and avoidance (on the backbone)", Some(what)) => {
                assert!(what.contains("backbone"), "{what}")
            }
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

// ---- coincident families: Coinfinder 1.2.1 and caper
//
// tests/coinfinder holds what Coinfinder gave for the example, from a file of "family<TAB>genome" lines:
//   coinfinder -i ex.tsv -p example/backbone.nwk -d -m -L 0.05   (pairs, linked groups and D)
//   coinfinder -i ex.tsv -p example/backbone.nwk -a -n -L 0.05   (every 50th pair)

fn their_pairs(file: &str) -> Vec<(String, String, f64)> {
    let text = std::fs::read_to_string(format!("tests/coinfinder/{file}")).unwrap();
    let line = |l: &str| {
        let c: Vec<&str> = l.split('\t').collect();
        (c[0].min(c[1]).to_string(), c[0].max(c[1]).to_string(), c[2].parse().unwrap())
    };
    text.lines().skip(1).map(line).collect()
}

fn our_pairs(
    look: coincidence::Look,
    bonferroni: bool,
) -> (coincidence::Tested, HashMap<(String, String), f64>) {
    let p = example();
    let t = coincidence::pairs(&p.presence, look, 0.05, bonferroni, 0.05, &Job::default()).unwrap();
    let name = |a: usize, b: usize| {
        let (a, b) = (p.families[a].clone(), p.families[b].clone());
        (a.clone().min(b.clone()), a.max(b))
    };
    let by_name = t.pairs.iter().map(|x| (name(x.a, x.b), x.p)).collect();
    (t, by_name)
}

#[test]
fn pairs_that_avoid_each_other_agree_with_coinfinder() {
    let (t, ours) = our_pairs(coincidence::Look::Apart, true);
    assert_eq!((t.families.len(), t.tests), (771, 296_835));
    let theirs = their_pairs("avoid_pairs.tsv");
    assert_eq!(ours.len(), theirs.len());
    for (a, b, p) in theirs {
        let mine = ours[&(a, b)];
        close(mine / p, 1.0, 1e-5); // Coinfinder prints six figures
    }
}

#[test]
fn pairs_found_together_agree_with_coinfinder() {
    let (t, ours) = our_pairs(coincidence::Look::Together, false);
    assert_eq!(t.pairs.len(), 49_530);
    for (a, b, p) in their_pairs("together_sample.tsv") {
        close(ours[&(a, b)] / p, 1.0, 1e-5);
    }
    // With the correction, Coinfinder found none in these sixty genomes.
    assert!(our_pairs(coincidence::Look::Together, true).0.pairs.is_empty());
}

#[test]
fn linked_groups_agree_with_coinfinder() {
    let p = example();
    let (t, _) = our_pairs(coincidence::Look::Apart, true);
    let mut ours: Vec<Vec<&str>> = coincidence::linked(&t.pairs)
        .iter()
        .map(|g| {
            let mut names: Vec<&str> = g.iter().map(|&f| p.families[f].as_str()).collect();
            names.sort_unstable();
            names
        })
        .collect();
    let text = std::fs::read_to_string("tests/coinfinder/avoid_groups.tsv").unwrap();
    let mut theirs: Vec<Vec<&str>> = text
        .lines()
        .map(|l| {
            let mut names: Vec<&str> = l.split('\t').nth(1).unwrap().split(',').collect();
            names.sort_unstable();
            names
        })
        .collect();
    assert!(ours.windows(2).all(|w| w[0].len() >= w[1].len()), "largest first");
    ours.sort();
    theirs.sort();
    assert_eq!(ours, theirs);
}

#[test]
fn the_chance_of_at_least_so_many_is_right_at_the_edges() {
    let f: Vec<f64> = std::iter::once(0.0)
        .chain((1..=10).scan(0.0, |t, i| {
            *t += (i as f64).ln();
            Some(*t)
        }))
        .collect();
    close(coincidence::at_least(0, 10, 0.3, &f), 1.0, 0.0);
    close(coincidence::at_least(10, 10, 0.3, &f), 0.3f64.powi(10), 1e-18);
    close(coincidence::at_least(1, 10, 0.3, &f), 1.0 - 0.7f64.powi(10), 1e-12);
    close(coincidence::at_least(4, 10, 0.3, &f), 0.350_389_281_6, 1e-10); // 1 - pbinom(3, 10, 0.3)
}

#[test]
fn lineage_dependence_agrees_with_caper() {
    let (p, tree) = example().on_tree().unwrap();
    let r = &reference()["lineage"];
    let names: Vec<&String> = r.as_object().unwrap().keys().collect();
    let families: Vec<usize> =
        names.iter().map(|n| p.families.iter().position(|f| f == *n).unwrap()).collect();
    let ours =
        coincidence::lineage_dependence(&tree, &p.presence, &families, 5000, 1, &Job::default()).unwrap();
    for (name, l) in names.iter().zip(&ours) {
        let theirs = &r[name.as_str()];
        let number = |key: &str| theirs[key].as_f64().unwrap();
        close(l.observed, number("observed"), 1e-8);
        // Both sides are averages of 5,000 simulations.
        close(l.random / number("random"), 1.0, 0.02);
        close(l.brownian / number("brownian"), 1.0, 0.04);
        // D divides by the gap between the two, so it is only steady where that gap is wide.
        if number("random") - number("brownian") > 5.0 {
            close(l.d, number("d"), 0.03);
        }
    }
}

#[test]
fn lineage_dependence_is_near_coinfinders_for_every_family_it_gave() {
    let (p, tree) = example().on_tree().unwrap();
    let text = std::fs::read_to_string("tests/coinfinder/avoid_d.tsv").unwrap();
    let theirs: Vec<(usize, f64)> = text
        .lines()
        .skip(1)
        .map(|l| l.split_once('\t').unwrap())
        .map(|(name, d)| (p.families.iter().position(|f| f == name).unwrap(), d.parse().unwrap()))
        .collect();
    let families: Vec<usize> = theirs.iter().map(|t| t.0).collect();
    let ours =
        coincidence::lineage_dependence(&tree, &p.presence, &families, 1000, 1, &Job::default()).unwrap();
    // Each of Coinfinder's values comes from its own 1,000 simulations, so they scatter around ours.
    let gaps: Vec<f64> = ours.iter().zip(&theirs).map(|(o, t)| (o.d - t.1).abs()).collect();
    let mean = gaps.iter().sum::<f64>() / gaps.len() as f64;
    assert!(mean < 0.03, "mean gap {mean}");
    assert!(gaps.iter().all(|g| *g < 0.15), "largest gap {:?}", gaps.iter().copied().fold(0.0, f64::max));
}

#[test]
fn a_backbone_with_a_three_way_fork_gives_a_reason_not_a_number() {
    let tree = Tree::parse("((a:1,b:1,c:1):1,d:1);").unwrap();
    let mut m = pankit::data::BitMatrix::new(1, 4);
    m.set(0, 0);
    let e = coincidence::lineage_dependence(&tree, &m, &[0], 10, 1, &Job::default()).unwrap_err();
    assert!(e.contains("fully resolved"), "{e}");
}

#[test]
fn coinfinders_pairs_are_checked_on_the_backbone() {
    let p = example();
    let a = coincidence::Coincidence;
    let run = |look: &str, correction: Option<&str>| {
        let mut options = Options::defaults(&a.params(&p));
        options.set("look", Value::Text(look.into()));
        if let Some(c) = correction {
            options.set("correction", Value::Text(c.into()));
        }
        a.run(&p, &options, &Job::default()).unwrap()
    };
    let count = |r: &analysis::Report, verdict: &str| {
        let t = &r.tables[0];
        let column = t.header.iter().position(|h| h == "On the backbone").expect("a verdict for each pair");
        t.rows.iter().filter(|row| row[column] == verdict).count()
    };
    // Avoidance: thousands of pairs by Coinfinder's test, none of them planted, and none confirmed.
    let avoid = run("Families that avoid each other", None);
    assert_eq!(count(&avoid, "Confirmed on the backbone"), 0);
    assert!(count(&avoid, "Follows the tree") > 1000);
    assert!(avoid.notes.iter().any(|n| n.contains("follow the tree")));
    // Together, uncorrected: the pairs among the six planted families are confirmed.
    let params = a.params(&p);
    let none = match &params.iter().find(|x| x.key == "correction").unwrap().kind {
        analysis::Kind::Choice(c) => c.iter().find(|c| !c.contains("Bonferroni")).unwrap().clone(),
        _ => unreachable!(),
    };
    let together = run("Families found together", Some(&none));
    println!(
        "together: {} confirmed, {} follow the tree, {} not confirmed",
        count(&together, "Confirmed on the backbone"),
        count(&together, "Follows the tree"),
        count(&together, "Not confirmed")
    );
    assert!(count(&together, "Confirmed on the backbone") >= 15);
}
