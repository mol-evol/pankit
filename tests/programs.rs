//! Running outside programs. A small shell script stands in for the program.
#![cfg(unix)]
mod common;
use common::example;
use pankit::{
    analysis::{Analysis, Job, Options, Value},
    data::Pangenome,
    programs::{self, Program},
};
use std::{fs, os::unix::fs::PermissionsExt, path::PathBuf, sync::Arc, time::Duration};

/// Writes a script and an entry that runs it.
fn script(name: &str, body: &str, entry: &str) -> Program {
    let path: PathBuf = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    fs::write(&path, format!("#!/bin/sh\n{body}\n")).unwrap();
    fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).unwrap();
    let toml = format!(
        "[[program]]\nname = \"{name}\"\nmenu = \"Genes\"\nsummary = \"A test\"\nrun = \"{}\"\n\
         credit = {{ authors = \"A\", year = 2020, title = \"T\", source = \"S\", doi = \"\" }}\n{entry}",
        path.display()
    );
    Program::list(&toml).unwrap().remove(0)
}

fn run(p: &Program, data: &Pangenome) -> pankit::Result<pankit::analysis::Report> {
    p.run(data, &Options::defaults(&p.params(data)), &Job::default())
}

#[test]
fn the_built_in_list_is_sound() {
    let all = Program::list(programs::BUILT_IN).unwrap();
    assert_eq!(all[0].about().name, "Coinfinder (the original program)");
    assert!(all[0].about().credits[0].citation().contains("Whelan"));
    let labels: Vec<String> = all[0].params(&example()).into_iter().map(|p| p.label).collect();
    assert_eq!(labels, ["Look for", "Multiple tests", "Significance level"]);
}

#[test]
fn the_program_is_given_what_it_asks_for() {
    let p = script(
        "inputs",
        "cp \"$1\" got_matrix.tsv; cp \"$2\" got_roary.csv; cp \"$3\" got_tree.nwk; cp \"$4\" got_genomes.tsv; echo \"$5 $6 $#\" > got_options.txt",
        "command = [\"{matrix}\", \"{roary_csv}\", \"{tree}\", \"{genomes}\", \"{mode}\", \"--level={level}\", \"{extra}\"]\n\
         [[program.option]]\nkey = \"mode\"\nlabel = \"Mode\"\nchoices = [[\"Together\", \"-a\"], [\"Apart\", \"-d\"]]\n\
         [[program.option]]\nkey = \"level\"\nlabel = \"Level\"\nnumber = 0.05\n\
         [[program.option]]\nkey = \"extra\"\nlabel = \"Extra\"\nswitch = \"-x\"\n",
    );
    let data = example();
    let mut options = Options::defaults(&p.params(&data));
    options.set("mode", Value::Text("Apart".into()));
    let r = p.run(&data, &options, &Job::default()).unwrap();
    let file = |name: &str| {
        String::from_utf8(
            r.files.iter().find(|(n, _)| n == name).unwrap_or_else(|| panic!("no {name}")).1.clone(),
        )
        .unwrap()
    };

    // What was written can be read straight back in, by the same reader that opens Roary's files.
    for name in ["got_matrix.tsv", "got_roary.csv"] {
        let back = pankit::read::matrix(file(name).as_bytes(), name).unwrap();
        assert_eq!(back.genomes, data.genomes, "{name}");
        assert!(
            back.families == data.families && back.presence == data.presence,
            "{name} came back different"
        );
    }
    assert!(file("got_tree.nwk").starts_with('(') && file("got_tree.nwk").contains("SIM001:"));
    assert!(file("got_genomes.tsv").starts_with("genome\thost\t"));
    // The switch is off, so its place in the command is left out altogether.
    assert_eq!(file("got_options.txt").trim(), "-d --level=0.05 6");
}

#[test]
fn tables_are_shown_and_everything_else_can_be_saved() {
    let p = script(
        "outputs",
        "printf 'Source\\tTarget\\nblaZ\\tmecA\\n' > pairs.tsv; printf '1\\ta,b\\n2\\tc\\n' > groups.tsv; printf '\\001\\002' > plot.pdf",
        "command = []\ntables = [{ file = \"pairs.tsv\", name = \"Pairs\" }, { file = \"groups.tsv\", name = \"Groups\", header = [\"Group\", \"Genes\"] }, { file = \"never_made.tsv\", name = \"Missing\" }]\n",
    );
    let r = run(&p, &example()).unwrap();
    assert_eq!(r.tables.len(), 2);
    assert_eq!(r.tables[0].header, ["Source", "Target"]);
    assert_eq!(r.tables[0].rows, [["blaZ", "mecA"]]);
    assert_eq!(r.tables[1].header, ["Group", "Genes"]);
    assert_eq!(r.tables[1].rows, [["1", "a,b"], ["2", "c"]]);
    assert_eq!(r.files.iter().find(|(n, _)| n == "plot.pdf").unwrap().1, [1, 2]);
    assert!(r.notes.iter().any(|n| n.contains("outputs")), "says what was run: {:?}", r.notes);
}

#[test]
fn a_failure_shows_what_the_program_said() {
    let p = script("fails", "echo 'No significant pairs.'; exit 3", "command = []\n");
    let e = run(&p, &example()).err().unwrap();
    assert!(e.contains("fails") && e.contains("No significant pairs."), "{e}");
}

#[test]
fn a_running_program_can_be_cancelled() {
    let p = script("slow", "sleep 30", "command = []\n");
    let job = Arc::new(Job::default());
    let other = job.clone();
    std::thread::spawn(move || {
        std::thread::sleep(Duration::from_millis(300));
        other.cancel();
    });
    let start = std::time::Instant::now();
    let data = example();
    assert_eq!(p.run(&data, &Options::default(), &job).err().unwrap(), "Cancelled.");
    assert!(start.elapsed() < Duration::from_secs(5));
}

#[test]
fn what_is_missing_is_named() {
    let bare = pankit::read::pangenome(std::path::Path::new("example")).unwrap();
    let p = script("tree", "true", "command = [\"{tree}\"]\n");
    assert!(p.needs(&bare).unwrap().contains("backbone"));
    assert_eq!(p.needs(&example()), None);
    let toml = programs::BUILT_IN.replace("run = \"coinfinder\"", "run = \"no-such-program-here\"");
    let absent = Program::list(&toml).unwrap().remove(0);
    assert!(!absent.installed());
    let e = absent.needs(&example()).unwrap();
    assert!(e.contains("isn't installed") && e.contains("conda install"), "{e}");
}

#[test]
fn mistakes_in_the_list_are_explained() {
    let list = |s: &str| Program::list(s).err().unwrap();
    let e = list(&programs::BUILT_IN.replace("{level}", "{levle}"));
    assert!(e.contains("Coinfinder") && e.contains("levle"), "{e}");
    let e = list("[[program]]\nname = \"X\"\n");
    assert!(e.contains("missing field"), "{e}");
}

#[test]
fn programs_are_found_on_the_path() {
    assert!(programs::find("sh").is_some());
    assert!(programs::find("no-such-program-here").is_none());
}
