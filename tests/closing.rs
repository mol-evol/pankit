//! Closing the window, with a home folder of its own so that it has its own list of programs.
#![cfg(unix)]
use eframe::egui::accesskit::Role;
use egui_kittest::{Harness, kittest::Queryable};
use pankit::gui::App;
use std::{env, fs, path::PathBuf, process::Command, time::Duration};

#[test]
fn closing_the_window_stops_an_outside_program() {
    let home = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("home");
    let note = home.join("pid");
    fs::create_dir_all(home.join(".pankit")).unwrap();
    let _ = fs::remove_file(&note);
    let list = format!(
        "[[program]]\nname = \"Sleeper\"\nmenu = \"Genes\"\nsummary = \"Sleeps\"\nrun = \"sh\"\n\
         command = [\"-c\", \"echo $$ > '{}'; sleep 60\"]\n\
         credit = {{ authors = \"A\", year = 2020, title = \"T\", source = \"S\", doi = \"\" }}\n",
        note.display()
    );
    fs::write(home.join(".pankit/programs.toml"), list).unwrap();
    // This is the only test in this file, so nothing else is reading the environment.
    unsafe { env::set_var("HOME", &home) };

    let mut w = Harness::builder().with_size([1280.0, 820.0]).build_eframe(|cc| App::new(&cc.egui_ctx));
    w.run_steps(3);
    for button in ["Open the example", "Genes", "Sleeper…  (outside program)", "Run"] {
        w.get_by_role_and_label(Role::Button, button).click();
        w.run_steps(4);
    }
    let pid = (0..200)
        .find_map(|_| {
            std::thread::sleep(Duration::from_millis(20));
            fs::read_to_string(&note).ok().filter(|p| p.ends_with('\n'))
        })
        .expect("the program never started");
    let running = || Command::new("kill").args(["-0", pid.trim()]).output().unwrap().status.success();
    assert!(running());
    drop(w);
    assert!(!running(), "still going after the window closed");
    let room = env::temp_dir().join(format!("pankit-{}-0", std::process::id()));
    assert!(!room.exists(), "its temporary folder is still there");
}
