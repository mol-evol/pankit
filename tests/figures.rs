mod common;
use common::{check, example};
use pankit::{
    analysis::{self, Job, Options, Value},
    figure::{Anchor, Figure, Shape},
    plot::{comma, ticks},
};

#[test]
fn every_figure_fits_at_every_size() {
    let p = example();
    for a in analysis::all() {
        let mut options = Options::defaults(&a.params(&p));
        let name = a.about().name;
        for group in ["host", "lineage", "year"] {
            options.set("group", Value::Text(group.into()));
            if group == "lineage" {
                options.set("log", Value::Switch(true));
                options.set("lineages", Value::Text("host".into()));
                options.set("look", Value::Text("Families that avoid each other".into()));
            }
            let r = a.run(&p, &options, &Job::default()).unwrap();
            for (title, plot) in &r.plots {
                for (w, h) in [(360.0, 260.0), (820.0, 520.0), (1700.0, 1000.0)] {
                    check(&format!("{name}, {title}, by {group}"), &plot.draw(w, h));
                }
            }
        }
    }
}

#[test]
fn a_tree_without_a_backbone_is_drawn_alone() {
    let mut p = example();
    p.tree = None;
    for a in analysis::all().iter().filter(|a| a.about().name == "Gene content tree") {
        let r = a.run(&p, &Options::defaults(&a.params(&p)), &Job::default()).unwrap();
        check("one tree", &r.plots[0].1.draw(800.0, 600.0));
    }
}

#[test]
fn svg_keeps_awkward_names_intact() {
    let text = "blaZ <1> & \"mecA\"";
    let f = Figure {
        width: 200.0,
        height: 50.0,
        shapes: vec![Shape::Text {
            at: [5.0, 20.0],
            text: text.into(),
            size: 12.0,
            colour: [0, 0, 0],
            anchor: Anchor::Start,
            bold: true,
            upright: false,
        }],
        hover: vec![],
    };
    let svg = f.svg();
    let doc = roxmltree::Document::parse(&svg).unwrap();
    assert_eq!(doc.descendants().find(|n| n.has_tag_name("text")).unwrap().text(), Some(text));
}

#[test]
fn axes_are_marked_at_round_numbers() {
    assert_eq!(ticks(0.0, 1851.0, 5), [0.0, 500.0, 1000.0, 1500.0]);
    assert_eq!(ticks(0.0, 1.0, 5), [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]);
    assert_eq!(ticks(-0.13, 0.21, 4), [-0.1, 0.0, 0.1, 0.2]);
    assert_eq!(ticks(3.0, 3.0, 5), [3.0], "a range of nothing is still an axis");
}

#[test]
fn numbers_are_written_for_people() {
    assert_eq!([0.0, 0.2, 12.0, 1851.0, -1234567.0].map(comma), ["0", "0.2", "12", "1,851", "-1,234,567"]);
    assert_eq!(comma(0.1 + 0.2), "0.3");
}

#[test]
fn short_genome_names_are_never_cut() {
    let p = example();
    let all = analysis::all();
    let trees = all.iter().find(|a| a.about().name == "Gene content tree").unwrap();
    let r = trees.run(&p, &Options::defaults(&trees.params(&p)), &Job::default()).unwrap();
    let overview = pankit::overview::Overview::new(&p);
    let view = pankit::overview::View { shown: 1851.0, ..Default::default() };
    for step in 0..60 {
        let (w, h) = (900.0 + step as f32 * 7.0, 560.0 + step as f32 * 5.0);
        for f in [r.plots[0].1.draw(w, h), overview.draw(&p, &view, w, h)] {
            let cut = f.shapes.iter().find_map(|s| match s {
                Shape::Text { text, .. } if text.ends_with('…') => Some(text),
                _ => None,
            });
            assert_eq!(cut, None, "at {w}x{h}");
        }
    }
}
