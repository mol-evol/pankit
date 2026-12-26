//! Works the window by clicking on what it says, as a person would.
use eframe::egui::{
    Event, Modifiers, MouseWheelSource, MouseWheelUnit, TouchPhase, accesskit::Role, pos2, vec2,
};
use egui_kittest::{Harness, kittest::Queryable};
use pankit::{
    analysis::{self, Sheet},
    gui::App,
};
use std::{path::Path, time::Duration};

type Window = Harness<'static, App>;

fn window() -> Window {
    let mut w = Harness::builder().with_size([1280.0, 820.0]).build_eframe(|cc| App::new(&cc.egui_ctx));
    w.run_steps(3);
    w
}

fn with_example() -> Window {
    let mut w = window();
    click(&mut w, "Open the example");
    w
}

#[track_caller]
fn click(w: &mut Window, label: &str) {
    w.get_by_role_and_label(Role::Button, label).click();
    w.run_steps(4);
}

/// Opens a menu: some of their names are also options or table headings further down.
#[track_caller]
fn menu(w: &mut Window, name: &str) {
    let bar = |y: f32| y < 25.0;
    w.get_all_by_label(name).find(|n| bar(n.rect().center().y)).expect("no such menu").click();
    w.run_steps(4);
}

#[track_caller]
fn heading(w: &mut Window, name: &str) {
    let table = |y: f32| y > 110.0;
    w.get_all_by_label(name).find(|n| table(n.rect().center().y)).expect("no such heading").click();
    w.run_steps(4);
}

#[track_caller]
fn wait_for(w: &mut Window, text: &str) {
    for _ in 0..1500 {
        w.step();
        if w.query_by_label_contains(text).is_some() {
            return;
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    panic!("never said “{text}”");
}

#[test]
fn every_analysis_runs_from_its_menu() {
    let mut w = with_example();
    for a in analysis::all() {
        let about = a.about();
        menu(&mut w, &about.menu);
        click(&mut w, &format!("{}…", about.name));
        click(&mut w, "Run");
        wait_for(&mut w, &format!("{} finished.", about.name));
    }
    // Every result keeps its own tab.
    assert!(w.query_by_label("PCoA, Jaccard").is_some());
    assert!(w.query_by_label("Random forest for host").is_some());
    click(&mut w, "Gains and losses");
    click(&mut w, "Branches");
    assert!(w.query_by_label("Genomes below").is_some());
}

#[test]
fn cancelling_leaves_everything_as_it_was() {
    let mut w = with_example();
    menu(&mut w, "Genomes");
    click(&mut w, "Random forest…");
    click(&mut w, "Run");
    click(&mut w, "Cancel");
    wait_for(&mut w, "Cancelled.");
    assert!(w.query_by_label("Run").is_some());
    assert!(w.query_by_label("Random forest for host").is_none());
}

#[test]
fn tables_sort_when_their_headings_are_clicked() {
    let mut w = with_example();
    menu(&mut w, "Trees");
    click(&mut w, "Gains and losses…");
    click(&mut w, "Run");
    wait_for(&mut w, "Gains and losses finished.");
    click(&mut w, "Families");
    heading(&mut w, "Genomes");
    assert!(w.query_by_label("Genomes ▼").is_some());
    heading(&mut w, "Genomes ▼");
    assert!(w.query_by_label("Genomes ▲").is_some());
}

#[test]
fn numbers_sort_by_size_and_blanks_go_with_the_words() {
    let cells = ["10", "9", "", "100", "0.5"];
    let t = Sheet::new("t", &["n"], cells.iter().map(|c| vec![c.to_string()]).collect());
    let sorted = |down| pankit::gui::sort(&t, 0, down).into_iter().map(|r| cells[r]).collect::<Vec<_>>();
    assert_eq!(sorted(false), ["", "0.5", "9", "10", "100"]);
    assert_eq!(sorted(true), ["100", "10", "9", "0.5", ""]);
}

#[test]
fn what_is_missing_is_said_and_run_waits_for_it() {
    let mut w = window();
    w.state_mut().open(Path::new("example/matrices/presence_absence_matrix.csv"));
    w.run_steps(3);
    menu(&mut w, "Trees");
    click(&mut w, "Gains and losses…");
    assert!(w.query_by_label_contains("This needs a backbone tree").is_some());
    click(&mut w, "Run");
    assert!(w.query_by_label("Cancel").is_none(), "nothing should have started");
    w.state_mut().open(Path::new("example/backbone.nwk"));
    w.run_steps(3);
    assert!(w.query_by_label("Backbone with 60 genomes").is_some());
    click(&mut w, "Run");
    wait_for(&mut w, "Gains and losses finished.");
}

#[test]
fn a_file_that_cannot_be_read_is_explained_and_changes_nothing() {
    let mut w = with_example();
    w.state_mut().open(Path::new("tests/reference.json"));
    w.run_steps(3);
    assert!(w.query_by_label("That didn't work").is_some());
    click(&mut w, "Close");
    assert!(w.query_by_label("That didn't work").is_none());
    assert!(w.query_by_label("60 genomes, 1,851 families").is_some());
}

#[test]
fn options_that_no_longer_exist_are_replaced() {
    let mut w = with_example();
    menu(&mut w, "Genomes");
    click(&mut w, "Group differences…");
    let other = Path::new(env!("CARGO_TARGET_TMPDIR")).join("other.tsv");
    let rows: String =
        (1..=60).map(|i| format!("SIM{i:03}\t{}\n", if i % 2 == 0 { "warm" } else { "cold" })).collect();
    std::fs::write(&other, format!("genome\tclimate\n{rows}")).unwrap();
    w.state_mut().open(&other);
    w.run_steps(3);
    click(&mut w, "Run");
    wait_for(&mut w, "Group differences finished.");
    assert!(w.query_by_label("Differences by climate").is_some());
}

#[test]
fn a_new_pangenome_starts_afresh() {
    let mut w = with_example();
    menu(&mut w, "Pangenome");
    click(&mut w, "Gene frequencies…");
    click(&mut w, "Run");
    wait_for(&mut w, "Gene frequencies finished.");
    w.state_mut().open(Path::new("example"));
    w.run_steps(3);
    assert!(w.query_by_label("Classes").is_none(), "results from the last pangenome are gone");
}

#[test]
fn zooming_and_dragging_stay_inside_the_pangenome() {
    let mut w = with_example();
    let middle = pos2(1000.0, 450.0);
    let wheel = |y: f32| Event::MouseWheel {
        unit: MouseWheelUnit::Point,
        delta: vec2(0.0, y),
        phase: TouchPhase::Move,
        source: MouseWheelSource::Unknown,
        modifiers: Modifiers::NONE,
    };
    w.hover_at(middle);
    for y in [400.0, 4000.0, -9000.0, 900.0] {
        w.event(wheel(y));
        w.run_steps(20);
    }
    for x in [-4000.0, 4000.0] {
        w.drag_at(middle);
        w.hover_at(middle + vec2(x, 0.0));
        w.run_steps(3);
        w.drop_at(middle + vec2(x, 0.0));
        w.run_steps(3);
    }
    let v = w.state().view().unwrap();
    assert!(v.first >= 0.0 && v.shown >= 10.0 && v.first + v.shown <= 1851.0 + 1e-6, "{v:?}");
    assert!(v.shown < 1851.0, "it did zoom in");
}

#[test]
fn finding_a_gene_takes_you_to_it() {
    let mut w = with_example();
    w.get_by_label("Find").click();
    w.run_steps(2);
    w.get_by_role_and_label(Role::TextInput, "Find").type_text("planted");
    w.run_steps(3);
    assert!(w.query_by_label("6 found").is_some());
    click(&mut w, "Go to them");
    assert!(w.state().view().unwrap().shown < 200.0);
}

#[test]
fn a_result_for_the_last_pangenome_does_not_turn_up_in_the_next() {
    let mut w = with_example();
    menu(&mut w, "Genomes");
    click(&mut w, "Random forest…");
    click(&mut w, "Run");
    assert!(w.query_by_label("Cancel").is_some(), "it should still be running");
    w.state_mut().open(Path::new("example/matrices/presence_absence_matrix.csv"));
    std::thread::sleep(Duration::from_secs(3));
    w.run_steps(5);
    assert!(w.query_by_label("Random forest for host").is_none());
    assert!(w.query_by_label("Cancel").is_none());
}

#[test]
fn another_matrix_for_the_same_genomes_is_opened_not_added() {
    let mut w = with_example();
    w.state_mut().open(Path::new("example/matrices/presence_absence_matrix.csv"));
    w.run_steps(3);
    assert!(w.query_by_label("presence_absence_matrix").is_some());
    assert!(w.query_by_label("Add genome information…").is_some());
}

#[test]
fn columns_are_as_wide_as_what_is_in_them() {
    let mut w = with_example();
    menu(&mut w, "Trees");
    click(&mut w, "Gene content tree…");
    click(&mut w, "Run");
    wait_for(&mut w, "Gene content tree finished.");
    click(&mut w, "Against the backbone");
    for cell in ["Groupings in only one tree", "Normalised Robinson–Foulds distance"] {
        let width = w.get_by_label(cell).rect().width();
        assert!(width > 5.5 * cell.chars().count() as f32, "“{cell}” is cut to {width}");
    }
}

/// A PanGenomePlus folder that mixes proteins with intergenic regions, as it does by default.
fn mixed() -> std::path::PathBuf {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("mixed");
    std::fs::create_dir_all(folder.join("matrices")).unwrap();
    std::fs::copy(
        "example/matrices/presence_absence_matrix.csv",
        folder.join("matrices/presence_absence_matrix.csv"),
    )
    .unwrap();
    let types: String =
        (1..=1851).map(|i| format!("FAM_P{i}\t{}\n", if i <= 1000 { "P" } else { "I" })).collect();
    std::fs::write(folder.join("matrices/family_summary.tsv"), format!("Family_ID\tFeature_Type\n{types}"))
        .unwrap();
    folder
}

#[test]
fn feature_types_can_be_looked_at_one_at_a_time() {
    let mut w = window();
    w.state_mut().open(&mixed());
    w.state_mut().open(Path::new("example/backbone.nwk"));
    w.run_steps(3);
    assert!(w.query_by_label("60 genomes, 1,851 families").is_some());
    w.get_by_role_and_label(Role::ComboBox, "Features").click();
    w.run_steps(3);
    click(&mut w, "Protein");
    assert!(w.query_by_label("60 genomes, 1,000 families").is_some());
    assert_eq!(w.state().view().unwrap().shown, 1000.0);
    menu(&mut w, "Pangenome");
    click(&mut w, "Gene frequencies…");
    click(&mut w, "Run");
    wait_for(&mut w, "1,000 families in 60 genomes");
    assert!(w.query_by_label_contains("Protein only").is_some(), "the result says what it covers");
    // Adding something keeps the choice, and the whole pangenome is still there to go back to.
    w.state_mut().open(Path::new("example/genomes.tsv"));
    w.run_steps(3);
    assert!(w.query_by_label("60 genomes, 1,000 families").is_some());
    w.get_by_role_and_label(Role::ComboBox, "Features").click();
    w.run_steps(3);
    click(&mut w, "All");
    assert!(w.query_by_label("60 genomes, 1,851 families").is_some());
    assert!(w.query_by_label("Backbone with 60 genomes").is_some());
}

#[test]
fn a_tree_needs_a_pangenome_first() {
    let mut w = window();
    w.state_mut().open(Path::new("example/backbone.nwk"));
    w.run_steps(3);
    assert!(w.query_by_label("Open a pangenome first.").is_some());
}

#[test]
fn what_happened_to_the_tree_can_still_be_read_later() {
    let mut w = window();
    w.state_mut().open(Path::new("example"));
    let tree = Path::new(env!("CARGO_TARGET_TMPDIR")).join("small.nwk");
    std::fs::write(&tree, "(SIM001:1,SIM002:1,(SIM003:1,SIM004:9):1);").unwrap();
    w.state_mut().open(&tree);
    w.state_mut().open(Path::new("example/genomes.tsv"));
    w.run_steps(3);
    assert!(w.query_by_label_contains("rooted at its midpoint").is_none(), "the status line has moved on");
    w.get_by_label("Backbone with 4 genomes").hover();
    w.run_steps(30);
    assert!(w.query_by_label_contains("rooted at its midpoint").is_some());
}

#[test]
fn an_option_with_nothing_to_choose_from_is_left_out() {
    let mut w = window();
    w.state_mut().open(Path::new("example"));
    w.run_steps(3);
    menu(&mut w, "Genomes");
    click(&mut w, "Ordination (PCoA)…");
    assert!(w.query_by_label("Distance").is_some());
    assert!(w.query_by_label("Colour by").is_none());
    click(&mut w, "Run");
    wait_for(&mut w, "Ordination (PCoA) finished.");
}

#[test]
fn ordinations_and_coincident_families_run_from_their_menus() {
    let mut w = window();
    for file in ["example", "example/backbone.nwk", "example/genomes.tsv"] {
        w.state_mut().open(Path::new(file));
    }
    w.run_steps(3);
    for (in_menu, name, tab) in [
        ("Genomes", "Ordination (PCA)", "Scree plot"),
        ("Genomes", "Ordination (correspondence analysis)", "Families behind axis 1"),
        ("Genomes", "Random forest", "Who carries them"),
        ("Genes", "Coincident families (Coinfinder)", "Families tested"),
        ("Genes", "Attraction and avoidance (on the backbone)", "Strongest avoiding pairs (none passes)"),
        ("Genes", "Attraction and avoidance (on the backbone)", "Network"),
        ("Genes", "Genes associated with a trait", "Associated families and the trait"),
    ] {
        menu(&mut w, in_menu);
        click(&mut w, &format!("{name}…"));
        click(&mut w, "Run");
        wait_for(&mut w, &format!("{name} finished."));
        click(&mut w, tab);
    }
}
