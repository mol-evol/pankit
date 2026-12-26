//! Attraction and avoidance on the backbone: the likelihoods against phytools, the tails against R,
//! and what the whole test calls on simulated families, where the truth is known.
mod common;
use common::{close, example, numbers, reference};
use pankit::analysis::{
    Analysis, Job, Options, Value,
    coupling::{
        Coupling, Rates, Shape, adjust, chance_above, couplings, family_loglik, fit_coupling, fit_family,
        log_factorials, overlap_tail, pair_loglik,
    },
    random::Random,
};
use pankit::{data::BitMatrix, tree::Tree};

fn family(p: &pankit::data::Pangenome, name: &str) -> usize {
    p.families.iter().position(|f| f == name).unwrap()
}

// ---- the likelihoods: phytools

#[test]
fn one_familys_likelihood_agrees_with_phytools() {
    let (p, tree) = example().on_tree().unwrap();
    let (shape, r) = (Shape::of(&tree).unwrap(), &reference()["coupling"]);
    let rates = Rates { gain: r["gain_a"].as_f64().unwrap(), loss: r["loss_a"].as_f64().unwrap() };
    for (name, theirs) in r["families"].as_array().unwrap().iter().zip(numbers(&r["single"])) {
        let f = family(&p, name.as_str().unwrap());
        close(family_loglik(&shape, |g| p.presence.get(f, g), rates), theirs, 1e-6);
    }
}

#[test]
fn the_best_rates_for_a_family_are_as_good_as_r_finds() {
    let (p, tree) = example().on_tree().unwrap();
    let (shape, r) = (Shape::of(&tree).unwrap(), &reference()["coupling"]);
    for (name, theirs) in r["best"].as_object().unwrap() {
        let f = family(&p, name);
        let (rates, log) = fit_family(&shape, |g| p.presence.get(f, g));
        let best = theirs["loglik"].as_f64().unwrap();
        // The search may stop a little short of the top, and may not pass it.
        assert!(log > best - 0.02 && log < best + 1e-6, "{name}: ours {log} at {rates:?}, theirs {best}");
        close(family_loglik(&shape, |g| p.presence.get(f, g), rates), log, 1e-9);
    }
}

#[test]
fn a_coupled_pairs_likelihood_agrees_with_phytools() {
    let (p, tree) = example().on_tree().unwrap();
    let (shape, r) = (Shape::of(&tree).unwrap(), &reference()["coupling"]);
    let rate =
        |gain: &str, loss: &str| Rates { gain: r[gain].as_f64().unwrap(), loss: r[loss].as_f64().unwrap() };
    let (a, b) = (rate("gain_a", "loss_a"), rate("gain_b", "loss_b"));
    for pair in r["pairs"].as_array().unwrap() {
        let (first, second) =
            (family(&p, pair["a"].as_str().unwrap()), family(&p, pair["b"].as_str().unwrap()));
        let state = |g: usize| p.presence.get(first, g) as usize | (p.presence.get(second, g) as usize) << 1;
        for (theta, theirs) in numbers(&r["thetas"]).into_iter().zip(numbers(&pair["loglik"])) {
            close(pair_loglik(&shape, state, a, b, theta), theirs, 1e-6);
        }
    }
}

#[test]
fn with_no_coupling_a_pair_is_two_families_side_by_side() {
    let (p, tree) = example().on_tree().unwrap();
    let shape = Shape::of(&tree).unwrap();
    let (a, b) = (Rates { gain: 0.4, loss: 1.1 }, Rates { gain: 2.0, loss: 0.3 });
    for (first, second) in [(3, 400), (250, 251), (900, 1200)] {
        let apart = family_loglik(&shape, |g| p.presence.get(first, g), a)
            + family_loglik(&shape, |g| p.presence.get(second, g), b);
        let state = |g: usize| p.presence.get(first, g) as usize | (p.presence.get(second, g) as usize) << 1;
        close(pair_loglik(&shape, state, a, b, 0.0), apart, 1e-8);
    }
}

// ---- the tails: R

#[test]
fn the_exact_tails_agree_with_phyper() {
    let (r, f) = (&reference()["coupling"], log_factorials(60));
    for (both, (least, most)) in numbers(&r["at_least"]).into_iter().zip(numbers(&r["at_most"])).enumerate() {
        // The reference file keeps ten figures.
        close(overlap_tail(both, 60, 20, 30, true, &f) / least, 1.0, 1e-9);
        close(overlap_tail(both, 60, 20, 30, false, &f) / most, 1.0, 1e-9);
    }
    // Two families that cannot both be absent anywhere share at least 10 genomes.
    close(overlap_tail(10, 60, 30, 40, false, &f), overlap_tail(10, 60, 40, 30, false, &f), 1e-15);
    assert_eq!(overlap_tail(9, 60, 30, 40, false, &f), 0.0);
    close(overlap_tail(10, 60, 30, 40, true, &f), 1.0, 1e-12);
}

#[test]
fn the_chi_squared_tail_agrees_with_pchisq() {
    let theirs = numbers(&reference()["coupling"]["chi"]);
    for (x, theirs) in [0.0, 0.5, 1.3233, 3.841459, 10.0, 30.0, 80.0, 400.0].into_iter().zip(theirs) {
        let ours = chance_above(x);
        assert!((ours / theirs - 1.0).abs() < 2e-7, "{x}: ours {ours}, theirs {theirs}");
    }
}

#[test]
fn the_false_discovery_rate_agrees_with_p_adjust() {
    // p.adjust(c(0.01, 0.04, 0.03, 0.005), "BH"), and the same with four more tests that were never fitted
    let p = [0.01, 0.04, 0.03, 0.005];
    assert_eq!(adjust(&p, 4, false), [0.02, 0.04, 0.04, 0.02]);
    assert_eq!(adjust(&p, 8, false), [0.04, 0.08, 0.08, 0.04]);
    assert_eq!(adjust(&p, 8, true), [0.08, 0.32, 0.24, 0.04]);
    assert_eq!(adjust(&[0.5], 8, true), [1.0]);
}

// ---- simulated families, where the truth is known

/// A number from 0 up to, but not including, 1.
fn unit(rng: &mut Random) -> f64 {
    (rng.bits() >> 11) as f64 / (1u64 << 53) as f64
}

/// A random tree of `tips` genomes, all the same distance from the root.
fn random_tree(tips: usize, rng: &mut Random) -> Tree {
    let mut lineages: Vec<(String, f64)> = (0..tips).map(|i| (format!("g{i}"), 0.0)).collect();
    let mut now = 0.0;
    while lineages.len() > 1 {
        let k = lineages.len() as f64;
        now += -(1.0 - unit(rng)).ln() / (k * (k - 1.0) / 2.0);
        let (a, at_a) = lineages.swap_remove(rng.below(lineages.len()));
        let (b, at_b) = lineages.swap_remove(rng.below(lineages.len()));
        lineages.push((format!("({a}:{},{b}:{})", now - at_a, now - at_b), now));
    }
    Tree::parse(&format!("{};", lineages[0].0)).unwrap()
}

/// Two families evolved down the tree with a coupling; with none, they are independent.
fn evolve(tree: &Tree, a: Rates, b: Rates, coupling: f64, rng: &mut Random) -> Vec<usize> {
    let sign = |present: bool| if present { 1.0 } else { -1.0 };
    let leave = |s: usize| {
        let (first, second) = (s & 1 == 1, s >> 1 == 1);
        [
            if first {
                a.loss * (-coupling * sign(second)).exp()
            } else {
                a.gain * (coupling * sign(second)).exp()
            },
            if second {
                b.loss * (-coupling * sign(first)).exp()
            } else {
                b.gain * (coupling * sign(first)).exp()
            },
        ]
    };
    let mut state = vec![0usize; tree.nodes.len()];
    // Long enough before the root for the start not to matter.
    let burn = 50.0 / (a.gain + a.loss).min(b.gain + b.loss);
    for n in 0..tree.nodes.len() {
        let (mut s, mut left) = match tree.nodes[n].parent {
            Some(p) => (state[p], tree.nodes[n].length.unwrap()),
            None => (0, burn),
        };
        loop {
            let [first, second] = leave(s);
            left -= -(1.0 - unit(rng)).ln() / (first + second);
            if left < 0.0 {
                break;
            }
            s ^= if unit(rng) * (first + second) < first { 1 } else { 2 };
        }
        state[n] = s;
    }
    tree.tips().map(|t| state[t]).collect()
}

fn length(tree: &Tree) -> f64 {
    tree.nodes.iter().filter_map(|n| n.length).sum()
}

#[test]
fn families_with_one_pattern_attract_and_mirror_images_avoid() {
    let mut rng = Random::new(3);
    let tree = random_tree(80, &mut rng);
    let (shape, r) =
        (Shape::of(&tree).unwrap(), Rates { gain: 12.0 / length(&tree), loss: 12.0 / length(&tree) });
    let has: Vec<bool> = evolve(&tree, r, r, 0.0, &mut rng).iter().map(|s| s & 1 == 1).collect();
    let rates = fit_family(&shape, |g| has[g]).0;
    let mirror = Rates { gain: rates.loss, loss: rates.gain };
    let (together, _) = fit_coupling(&shape, |g| 3 * has[g] as usize, rates, rates);
    let (apart, _) = fit_coupling(&shape, |g| 1 + has[g] as usize, rates, mirror);
    assert!(together > 1.0 && apart < -1.0, "together {together}, apart {apart}");
}

#[test]
fn unrelated_families_are_seldom_called_and_coupled_ones_are_found() {
    let mut rng = Random::new(11);
    let tree = random_tree(300, &mut rng);
    let shape = Shape::of(&tree).unwrap();
    // About 60 changes a family. With 15 almost nothing is found, with 30 about half, with 120 everything
    // (docs/coincidence-tests.md); the share of unrelated pairs called stays at or under 5% throughout.
    let r = Rates { gain: 60.0 / length(&tree), loss: 60.0 / length(&tree) };
    let (free, each) = (50, 25);
    let mut presence = BitMatrix::new(free + 4 * each, 300);
    let mut put = |row: usize, states: &[usize], bit: usize| {
        states.iter().enumerate().filter(|(_, s)| *s >> bit & 1 == 1).for_each(|(g, _)| presence.set(row, g))
    };
    for f in 0..free {
        put(f, &evolve(&tree, r, r, 0.0, &mut rng), 0);
    }
    for pair in 0..2 * each {
        let coupling = if pair < each { 1.0 } else { -1.0 };
        let states = evolve(&tree, r, r, coupling, &mut rng);
        put(free + 2 * pair, &states, 0);
        put(free + 2 * pair + 1, &states, 1);
    }
    let found = couplings(&shape, &presence, 0.05, 1_000_000, 1, &Job::default()).unwrap();
    assert_eq!(found.fitted, found.tests);
    let unit_of = |f: usize| found.units.iter().position(|u| u.contains(&f));
    let partner = |f: usize| (f >= free).then(|| free + ((f - free) ^ 1));
    let (mut unrelated, mut called) = (0, 0);
    let (mut attract, mut avoid) = (0, 0);
    for p in &found.pairs {
        let (a, b) = (found.units[p.a][0], found.units[p.b][0]);
        if partner(a) == Some(b) {
            let truly_attract = (a - free) / 2 < each;
            if p.p < 0.001 && (p.theta > 0.0) == truly_attract {
                *(if truly_attract { &mut attract } else { &mut avoid }) += 1
            }
        } else {
            unrelated += 1;
            called += (p.p < 0.05) as usize;
        }
    }
    assert!(unit_of(0).is_some());
    let share = called as f64 / unrelated as f64;
    println!(
        "{called} of {unrelated} unrelated at 0.05; {attract} attracting and {avoid} avoiding of {each} at 0.001"
    );
    assert!(share < 0.06, "{called} of {unrelated} unrelated pairs called at 0.05");
    assert!(
        attract >= each / 2 && avoid >= each / 2,
        "found {attract} attracting and {avoid} avoiding of {each} each"
    );
    // After correction for the number of tests, what is reported is nearly all true.
    let q = adjust(&found.pairs.iter().map(|p| p.p).collect::<Vec<_>>(), found.tests, false);
    let reported: Vec<bool> = found
        .pairs
        .iter()
        .zip(&q)
        .filter(|(_, q)| **q <= 0.05)
        .map(|(p, _)| partner(found.units[p.a][0]) == Some(found.units[p.b][0]))
        .collect();
    let wrong = reported.iter().filter(|t| !**t).count();
    println!("{wrong} wrong of {} reported at a false discovery rate of 5%", reported.len());
    assert!(
        reported.len() >= each && wrong * 5 <= reported.len(),
        "{wrong} wrong of {} reported",
        reported.len()
    );
}

#[test]
fn rates_that_differ_between_clades_are_seen_and_allowed_for() {
    // Families that change ten times faster in one half of the tree: the trap of Maddison & FitzJohn.
    let mut rng = Random::new(5);
    let tree = random_tree(300, &mut rng);
    let shape = Shape::of(&tree).unwrap();
    let below = tree.tips_below();
    let clades: Vec<usize> = (1..tree.nodes.len()).filter(|&n| (40..=260).contains(&below[n])).collect();
    let r = Rates { gain: 8.0 / length(&tree), loss: 8.0 / length(&tree) };
    let mut presence = BitMatrix::new(70, 300);
    for f in 0..70 {
        // Each family has a clade of its own in which it changes ten times faster.
        let fast_clade = clades[rng.below(clades.len())];
        let mut stretched = tree.clone();
        let mut fast = vec![false; tree.nodes.len()];
        for n in 1..tree.nodes.len() {
            fast[n] = n == fast_clade || fast[tree.nodes[n].parent.unwrap()];
            if fast[n] {
                stretched.nodes[n].length = tree.nodes[n].length.map(|l| l * 10.0)
            }
        }
        let states = evolve(&stretched, r, r, 0.0, &mut rng);
        states.iter().enumerate().filter(|(_, s)| **s & 1 == 1).for_each(|(g, _)| presence.set(f, g));
    }
    let found = couplings(&shape, &presence, 0.05, 1_000_000, 1, &Job::default()).unwrap();
    assert!(found.inflation > 1.1, "inflation {}", found.inflation);
    let raw =
        found.pairs.iter().filter(|p| chance_above(p.ratio) < 0.05).count() as f64 / found.pairs.len() as f64;
    let corrected = found.pairs.iter().filter(|p| p.p < 0.05).count() as f64 / found.pairs.len() as f64;
    println!("inflation {}, uncorrected {raw}, corrected {corrected}", found.inflation);
    assert!(raw > 0.07 && corrected < 0.06, "uncorrected {raw}, corrected {corrected}");
}

// ---- the analysis as the window runs it

#[test]
fn both_directions_are_shown_the_same_way() {
    let p = example();
    let options = Options::defaults(&Coupling.params(&p));
    let report = Coupling.run(&p, &options, &Job::default()).unwrap();
    let plots: Vec<&str> = report.plots.iter().map(|(name, _)| name.as_str()).collect();
    assert_eq!(plots[0], "Coupling and evidence");
    assert!(
        plots.iter().any(|n| n.contains("attracting pairs"))
            && plots.iter().any(|n| n.contains("avoiding pairs"))
    );
    let pairs = &report.tables[0];
    let direction = pairs.header.iter().position(|h| h == "Direction").unwrap();
    for kind in ["Attract", "Avoid"] {
        assert!(pairs.rows.iter().any(|r| r[direction] == kind), "no pair listed as {kind}");
    }
    // Strongest first, whichever direction.
    let ps: Vec<f64> = pairs.rows.iter().map(|r| r[6].parse().unwrap()).collect();
    assert!(ps.windows(2).all(|w| w[0] <= w[1]));
    assert!(report.notes.iter().any(|n| n.contains("not Coinfinder's test")));
    assert!(!Coupling.about().name.contains("Coinfinder"));
}

#[test]
fn with_too_many_pairs_the_likeliest_are_fitted_and_all_are_counted() {
    let p = example();
    let mut options = Options::defaults(&Coupling.params(&p));
    options.set("most", Value::Number(1000.0));
    let (data, tree) = p.on_tree().unwrap();
    let shape = Shape::of(&tree).unwrap();
    let found = couplings(&shape, &data.presence, 0.05, 1000, 1, &Job::default()).unwrap();
    let k = found.units.len();
    assert!(found.tests >= k * (k - 1) / 2 && found.fitted < found.tests);
    assert!(found.fitted >= 1000 && found.fitted <= 1000 + 20_000 + k);
    assert!(
        Coupling
            .run(&p, &options, &Job::default())
            .unwrap()
            .notes
            .iter()
            .any(|n| n.contains("more pairs than"))
    );
}

#[test]
fn a_backbone_without_branch_lengths_gives_a_reason() {
    let tree = Tree::parse("((a,b),(c,d));").unwrap();
    assert!(Shape::of(&tree).err().unwrap().contains("no branch lengths"));
}
