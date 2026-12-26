use pankit::{
    read,
    tree::{Tree, robinson_foulds},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

fn reference() -> serde_json::Value {
    serde_json::from_str(include_str!("reference.json")).unwrap()
}

#[test]
fn newick_survives_a_round_trip() {
    for s in ["((a:1,b:2):0.5,c:3);", "(a,b,(c,d));", "('it''s here':1,b:2);", "((a:1,b:2)95:0.5,c:3);"] {
        let t = Tree::parse(s).unwrap();
        assert_eq!(Tree::parse(&t.newick()).unwrap(), t, "{s}");
    }
}

#[test]
fn reads_what_other_programs_write() {
    let t = Tree::parse("  [&R] ((a:1e-3,b:2)0.98[comment]:0.5,\n 'odd name (1)':3)root;").unwrap();
    assert_eq!(t.tip_names(), ["a", "b", "odd name (1)"]);
}

#[test]
fn broken_newick_is_refused() {
    for s in ["", "((a,b);", "(a,b))", "not a tree", "(a:x,b:1);"] {
        assert!(Tree::parse(s).is_err(), "{s:?} should not be a tree");
    }
}

#[test]
fn dropping_tips_joins_branches() {
    let t = Tree::parse("(((a:1,b:2):0.5,c:3):1,d:4);").unwrap().keep_tips(|n| n != "b").unwrap();
    assert_eq!(t, Tree::parse("((a:1.5,c:3):1,d:4);").unwrap());
}

#[test]
fn robinson_foulds_agrees_with_phangorn() {
    let r = reference();
    let backbone = Tree::parse(&std::fs::read_to_string("example/backbone.nwk").unwrap()).unwrap();
    let nj = Tree::parse(r["nj"].as_str().unwrap()).unwrap();
    let upgma = Tree::parse(r["upgma"].as_str().unwrap()).unwrap();
    let rf = robinson_foulds(&nj, &backbone).unwrap();
    assert_eq!(rf.differing as u64, r["rf_nj"].as_u64().unwrap());
    assert!((rf.differing as f64 / rf.total as f64 - r["rf_nj_normalised"].as_f64().unwrap()).abs() < 1e-6);
    assert_eq!(robinson_foulds(&upgma, &backbone).unwrap().differing as u64, r["rf_upgma"].as_u64().unwrap());
}

#[test]
fn where_the_root_sits_makes_no_difference() {
    let a = Tree::parse("(((a,b),c),(d,e));").unwrap();
    let b = Tree::parse("(a,b,(c,(d,e)));").unwrap();
    assert_eq!(robinson_foulds(&a, &b).unwrap().differing, 0);
}

#[test]
fn trees_of_different_genomes_cannot_be_compared() {
    let a = Tree::parse("((a,b),(c,d));").unwrap();
    assert!(robinson_foulds(&a, &Tree::parse("((a,b),(c,x));").unwrap()).is_err());
}

#[test]
fn a_backbone_is_matched_to_the_genomes() {
    let mut p = read::matrix("Gene\tg1\tg2\tg3\tg4\ndnaA\t1\t1\t1\t1\n".as_bytes(), "t").unwrap();
    let said = p.add_tree(Tree::parse("(((g1:1,g2:1):1,g3:1):1,outgroup:5);").unwrap()).unwrap();
    assert!(said.contains("g4"), "says which genome has no tip: {said}");
    assert!(said.contains("outgroup"), "says which tip was dropped: {said}");
    assert_eq!(p.tree.as_ref().unwrap().tip_names(), ["g1", "g2", "g3"]);
    let e = p.add_tree(Tree::parse("((x1,x2),x3);").unwrap()).unwrap_err();
    assert!(e.contains("x1") && e.contains("g1"), "{e}");
}

#[test]
fn the_example_backbone_fits_the_example_pangenome() {
    let mut p = read::pangenome(Path::new("example")).unwrap();
    p.add_tree(Tree::parse(&std::fs::read_to_string("example/backbone.nwk").unwrap()).unwrap()).unwrap();
    assert_eq!(p.tree.unwrap().tip_names().len(), 60);
}

#[test]
fn midpoint_rooting_halves_the_longest_path() {
    // The longest path runs from a to d: 1 + 1 + 6 = 8, so the root goes 4 above d.
    let t = Tree::parse("(a:1,b:1,(c:1,d:6):1);").unwrap().rooted_at_midpoint();
    let depth = |name: &str| {
        let mut n = (0..t.nodes.len()).find(|&n| t.nodes[n].name == name).unwrap();
        let mut sum = 0.0;
        while let Some(p) = t.nodes[n].parent {
            sum += t.nodes[n].length.unwrap();
            n = p;
        }
        sum
    };
    assert_eq!((depth("a"), depth("d")), (4.0, 4.0));
    assert_eq!(t.nodes[0].children.len(), 2);
}

#[test]
fn rerooting_changes_no_groupings_or_total_length() {
    let nj = Tree::parse(reference()["nj"].as_str().unwrap()).unwrap();
    let rooted = nj.rooted_at_midpoint();
    assert_eq!(robinson_foulds(&nj, &rooted).unwrap().differing, 0);
    let total = |t: &Tree| t.nodes.iter().filter_map(|n| n.length).sum::<f64>();
    assert!((total(&nj) - total(&rooted)).abs() < 1e-9);
}

#[test]
fn turning_branches_round_keeps_the_same_tree() {
    let t = Tree::parse("((a:1,b:2):1,(c:1,(d:1,e:1):1):1);").unwrap();
    let turned = t.in_order_of(&["e", "d", "c", "b", "a"]);
    assert_eq!(turned.tip_names(), ["e", "d", "c", "b", "a"]);
    assert_eq!(robinson_foulds(&t, &turned).unwrap().differing, 0);
}

/// Each labelled branch, as the genomes on one side of it.
fn supports(t: &Tree) -> BTreeMap<Vec<String>, String> {
    let all: BTreeSet<&str> = t.tip_names().into_iter().collect();
    (1..t.nodes.len())
        .filter(|&n| !t.is_tip(n) && !t.nodes[n].name.is_empty())
        .map(|n| {
            let below: BTreeSet<&str> = t
                .tips()
                .filter(|&tip| std::iter::successors(Some(tip), |&m| t.nodes[m].parent).any(|m| m == n))
                .map(|tip| t.nodes[tip].name.as_str())
                .collect();
            let side: Vec<&str> = if below.contains("a") {
                all.difference(&below).copied().collect()
            } else {
                below.into_iter().collect()
            };
            (side.into_iter().map(String::from).collect(), t.nodes[n].name.clone())
        })
        .collect()
}

#[test]
fn support_values_stay_with_their_branches_when_the_root_moves() {
    let t = Tree::parse("((a:1,b:1)90:1,(c:1,(d:1,(e:1,f:30)60:1)70:1)80:1,g:1);").unwrap();
    let rooted = t.rooted_at_midpoint();
    assert_eq!(rooted.nodes[0].children.len(), 2);
    assert_eq!(supports(&t).len(), 4);
    assert_eq!(supports(&rooted), supports(&t));
}

#[test]
fn a_backbone_without_a_root_is_given_one() {
    let mut p = read::example().unwrap();
    let star = "(SIM001:1,SIM002:1,(SIM003:1,SIM004:9)95:1);";
    let said = p.add_tree(Tree::parse(star).unwrap()).unwrap();
    assert!(said.contains("rooted at its midpoint"), "{said}");
    assert_eq!(p.tree.as_ref().unwrap().nodes[0].children.len(), 2);
    let rooted = "((SIM001:1,SIM002:1):1,(SIM003:1,SIM004:9):1);";
    let said = p.add_tree(Tree::parse(rooted).unwrap()).unwrap();
    assert!(!said.contains("midpoint"), "{said}");
    assert_eq!(p.tree.unwrap().newick(), rooted);
}
