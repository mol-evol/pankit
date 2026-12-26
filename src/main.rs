// On Windows, don't open a console behind the window.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

/// Files can be named on the command line: a pangenome first, then a tree and genome information.
fn main() -> eframe::Result {
    pankit::gui::run(std::env::args_os().skip(1).map(Into::into).collect())
}
