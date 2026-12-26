mod common;
use common::{check, example};
use pankit::{
    figure::Shape,
    overview::{Overview, View},
};

fn all(p: &pankit::data::Pangenome) -> View {
    View { shown: p.families.len() as f64, strip: "host".into(), ..View::default() }
}

#[test]
fn families_run_from_common_to_rare() {
    let p = example();
    let o = Overview::new(&p);
    let counts: Vec<usize> = o.families().iter().map(|&f| p.presence.count(f)).collect();
    assert_eq!(counts.len(), 1851);
    assert!(counts.is_sorted_by(|a, b| a >= b));
}

#[test]
fn it_fits_at_every_size_with_and_without_a_tree() {
    let mut p = example();
    for _ in 0..2 {
        let o = Overview::new(&p);
        for (w, h) in [(420.0, 300.0), (1000.0, 640.0), (1800.0, 1100.0)] {
            for dark in [false, true] {
                let view = View { dark, find: "planted".into(), ..all(&p) };
                check("overview", &o.draw(&p, &view, w, h));
            }
        }
        p.tree = None;
        p.genome_info.columns.clear();
    }
}

#[test]
fn the_picture_and_the_pointer_agree_with_the_data() {
    let p = example();
    let o = Overview::new(&p);
    // Zoomed in far enough for every cell to have its own pixel.
    let view = View { first: 700.0, shown: 40.0, ..all(&p) };
    let size = [1000.0, 700.0];
    let f = o.draw(&p, &view, size[0], size[1]);
    let Some(Shape::Image { at, size: across, pixels }) =
        f.shapes.iter().find(|s| matches!(s, Shape::Image { .. }))
    else {
        panic!("no picture")
    };
    assert_eq!((pixels.width, pixels.height), (40, 60));
    let (mut present, mut seen) = (0, 0);
    let colours: Vec<_> = pixels.colours.clone();
    let mut colour_of = [None, None];
    for row in 0..60 {
        for column in 0..40 {
            let x = at[0] + (column as f32 + 0.5) * across[0] / 40.0;
            let y = at[1] + (row as f32 + 0.5) * across[1] / 60.0;
            let cell = o.cell_at(&p, &view, size, [x, y]).expect("inside the picture");
            assert_eq!(cell.family, o.families()[700 + column]);
            let here = p.presence.get(cell.family, cell.genome);
            let colour = colours[row * 40 + column];
            assert_eq!(
                *colour_of[here as usize].get_or_insert(colour),
                colour,
                "one colour for present, one for absent"
            );
            present += here as usize;
            seen += 1;
        }
    }
    assert!(present > 0 && present < seen && colour_of[0] != colour_of[1]);
    assert!(o.cell_at(&p, &view, size, [2.0, 2.0]).is_none());
}

#[test]
fn genomes_follow_the_backbone_and_the_rest_come_last() {
    let mut p = example();
    let tree = p.tree.take().unwrap().keep_tips(|n| n != "SIM010").unwrap();
    p.tree = Some(tree);
    let o = Overview::new(&p);
    let view = all(&p);
    let last = o.cell_at(&p, &view, [1000.0, 700.0], [900.0, 690.0]).unwrap();
    assert_eq!(p.genomes[last.genome], "SIM010");
}

#[test]
fn a_family_stays_under_the_pointer_while_dragging_and_zooming() {
    let p = example();
    let o = Overview::new(&p);
    let size = [1000.0, 700.0];
    let mut view = View { first: 700.0, shown: 200.0, ..all(&p) };
    let family = |view: &View, x: f32| {
        let f = o.cell_at(&p, view, size, [x, 400.0]).unwrap().family;
        o.families().iter().position(|&g| g == f).unwrap() as i32
    };
    let held = family(&view, 800.0);
    for step in [50.0, 150.0, 200.0] {
        o.drag(&p, &mut view, size, -step);
    }
    assert!((family(&view, 400.0) - held).abs() <= 1, "dragged from {held} to {}", family(&view, 400.0));
    for by in [1.0, 0.5, -2.0] {
        o.zoom(&p, &mut view, size, 400.0, by);
        assert!((family(&view, 400.0) - held).abs() <= 1, "zoomed from {held} to {}", family(&view, 400.0));
    }
}

#[test]
fn the_view_never_leaves_the_pangenome() {
    let p = example();
    let o = Overview::new(&p);
    let size = [1000.0, 700.0];
    let mut view = all(&p);
    let whole = view.clone();
    o.drag(&p, &mut view, size, -500.0);
    o.zoom(&p, &mut view, size, 600.0, -3.0);
    assert_eq!(view, whole);
    for by in [9.0, -0.5, 20.0] {
        o.zoom(&p, &mut view, size, 990.0, by);
        o.drag(&p, &mut view, size, -9999.0);
        assert!(
            view.first >= 0.0 && view.shown >= 10.0 && view.first + view.shown <= 1851.0 + 1e-6,
            "{view:?}"
        );
    }
}

#[test]
fn classes_split_the_families_by_how_common_they_are() {
    let p = example();
    let o = Overview::new(&p);
    let at_least =
        |share: f64| p.family_counts().iter().filter(|&&c| c as f64 >= share * 60.0 - 1e-9).count();
    for share in [0.0, 0.15, 0.95, 1.0, 1.1] {
        assert_eq!(o.at_least(share), at_least(share));
    }
}
