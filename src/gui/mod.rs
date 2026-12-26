//! The window.
mod form;
mod loaded;
mod paint;
mod result;
mod style;

use crate::{
    Result,
    analysis::{self, Analysis, Credit, Job, Options, Report},
    data::Pangenome,
    overview::View,
    plot::count,
    programs::{self, Program},
    read,
    tree::Tree,
};
use eframe::egui::{self, Color32, RichText, Ui};
use loaded::Loaded;
use paint::Textures;
pub use result::sort;
use result::{ResultTab, ToSave};
use rfd::FileDialog;
use std::{
    collections::HashMap,
    fs, mem,
    path::{Path, PathBuf},
    sync::{Arc, mpsc},
    time::Duration,
};
use style::{ACCENT, ERROR, WARNING, bold, heading};

/// Opens the window, with any files named on the command line.
pub fn run(files: Vec<PathBuf>) -> eframe::Result {
    let viewport = egui::ViewportBuilder::default()
        .with_title("panKit")
        .with_inner_size([1280.0, 820.0])
        .with_min_inner_size([860.0, 540.0]);
    let options = eframe::NativeOptions { viewport, ..Default::default() };
    eframe::run_native(
        "panKit",
        options,
        Box::new(move |cc| {
            let mut app = App::new(&cc.egui_ctx);
            for file in &files {
                app.open(file);
            }
            Ok(Box::new(app))
        }),
    )
}

/// The menus that analyses go in, left to right. Any others come after these.
const MENUS: [&str; 4] = ["Pangenome", "Genomes", "Trees", "Genes"];
const TREES: [&str; 8] = ["nwk", "newick", "tree", "tre", "treefile", "contree", "nw", "txt"];

pub struct App {
    loaded: Option<Loaded>,
    /// Built-in analyses, then outside programs. The window treats them all alike.
    analyses: Vec<Arc<dyn Analysis>>,
    built_in: usize,
    chosen: Option<usize>,
    options: HashMap<usize, Options>,
    results: Vec<ResultTab>,
    /// 0 for the overview, or one more than the place of a result.
    tab: usize,
    work: Option<Work>,
    /// The status line, and what it said when the tree and the genome information were added.
    said: String,
    about_tree: String,
    about_info: String,
    problem: Option<String>,
    show_credits: bool,
    textures: Textures,
}

/// An analysis on its way. Letting go of it stops it.
struct Work {
    name: String,
    how: String,
    credits: Vec<Credit>,
    job: Arc<Job>,
    answer: mpsc::Receiver<Result<Report>>,
}

impl Drop for Work {
    fn drop(&mut self) {
        self.job.cancel();
        // Long enough to stop an outside program and clear up after it. Finished work has nothing to wait for.
        let _ = self.answer.recv_timeout(Duration::from_secs(2));
    }
}

impl App {
    pub fn new(ctx: &egui::Context) -> Self {
        style::apply(ctx);
        let mut app = Self {
            loaded: None,
            analyses: vec![],
            built_in: 0,
            chosen: None,
            options: HashMap::new(),
            results: vec![],
            tab: 0,
            work: None,
            said: String::new(),
            about_tree: String::new(),
            about_info: String::new(),
            problem: None,
            show_credits: false,
            textures: Textures::default(),
        };
        app.find_analyses();
        app
    }

    /// Lists the built-in analyses, and looks for outside programs.
    fn find_analyses(&mut self) {
        self.analyses = analysis::all().into_iter().map(Arc::from).collect();
        self.built_in = self.analyses.len();
        let mine = programs::my_list().and_then(|p| fs::read_to_string(p).ok()).unwrap_or_default();
        for list in [programs::BUILT_IN, &mine] {
            match Program::list(list) {
                Ok(found) => {
                    self.analyses.extend(found.into_iter().map(|p| Arc::new(p) as Arc<dyn Analysis>))
                }
                Err(e) => self.problem = Some(e),
            }
        }
        self.chosen = self.chosen.filter(|&i| i < self.built_in);
        self.options.retain(|&i, _| i < self.built_in);
    }

    /// What the overview is showing.
    pub fn view(&self) -> Option<&View> {
        self.loaded.as_ref().map(|l| &l.view)
    }

    // ---- opening things

    /// Opens a file as whatever it looks like: a pangenome, a tree, or genome information.
    pub fn open(&mut self, path: &Path) {
        let ending = path.extension().map_or(String::new(), |e| e.to_string_lossy().to_lowercase());
        let is_tree = TREES[..TREES.len() - 1].contains(&ending.as_str());
        let outcome = if is_tree {
            self.add_tree(path)
        } else if self.loaded.is_some() && !path.is_dir() {
            self.add_genome_info(path).or_else(|e| {
                let also = |f| format!("As genome information: {e}\nAs another pangenome: {f}");
                self.open_pangenome(path).map_err(also)
            })
        } else {
            self.open_pangenome(path)
        };
        self.report(outcome);
    }

    fn report(&mut self, outcome: Result<String>) {
        match outcome {
            Ok(said) => self.said = said,
            Err(e) => self.problem = Some(e),
        }
    }

    fn open_pangenome(&mut self, path: &Path) -> Result<String> {
        let data = read::pangenome(path)?;
        Ok(self.start_with(data))
    }

    fn start_with(&mut self, data: Pangenome) -> String {
        let said = format!(
            "Opened {}: {} genomes and {} families.",
            data.name,
            count(data.genomes.len()),
            count(data.families.len())
        );
        self.loaded = Some(Loaded::new(Arc::new(data), String::new(), View::default()));
        // Anything still running is about the last pangenome.
        self.work = None;
        self.results.clear();
        self.tab = 0;
        self.about_tree.clear();
        self.about_info.clear();
        said
    }

    fn add_tree(&mut self, path: &Path) -> Result<String> {
        let text = fs::read_to_string(path).map_err(|e| format!("Couldn't open {}: {e}.", path.display()))?;
        let said = self.change(|p| p.add_tree(Tree::parse(&text)?))?;
        self.about_tree.clone_from(&said);
        Ok(said)
    }

    fn add_genome_info(&mut self, path: &Path) -> Result<String> {
        let file = fs::File::open(path).map_err(|e| format!("Couldn't open {}: {e}.", path.display()))?;
        let (names, info) = read::genome_info(file)?;
        let said = self.change(|p| p.add_genome_info(&names, info))?;
        self.about_info.clone_from(&said);
        Ok(said)
    }

    /// Adds something to the pangenome that is open.
    fn change(&mut self, change: impl FnOnce(&mut Pangenome) -> Result<String>) -> Result<String> {
        let loaded = self.loaded.as_ref().ok_or("Open a pangenome first.")?;
        let mut whole = (*loaded.whole).clone();
        let said = change(&mut whole)?;
        self.loaded = Some(Loaded::new(Arc::new(whole), loaded.only.clone(), loaded.view.clone()));
        Ok(said)
    }

    fn ask_for_tree(&mut self) {
        if let Some(path) = FileDialog::new()
            .set_title("Backbone tree in Newick format")
            .add_filter("Trees", &TREES)
            .add_filter("All files", &["*"])
            .pick_file()
        {
            let outcome = self.add_tree(&path);
            self.report(outcome);
        }
    }

    fn ask_for_genome_info(&mut self) {
        if let Some(path) =
            FileDialog::new().set_title("A table with genome names in its first column").pick_file()
        {
            let outcome = self.add_genome_info(&path);
            self.report(outcome);
        }
    }

    fn save(&mut self, (name, bytes): ToSave) {
        if let Some(path) = FileDialog::new().set_file_name(name).save_file() {
            let outcome = fs::write(&path, bytes)
                .map(|_| format!("Saved {}.", path.display()))
                .map_err(|e| format!("Couldn't save {}: {e}.", path.display()));
            self.report(outcome);
        }
    }

    // ---- running things

    fn choose(&mut self, i: usize) {
        self.chosen = Some(i);
    }

    fn start(&mut self, i: usize, ctx: &egui::Context) {
        let Some(loaded) = &self.loaded else { return };
        let (data, analysis) = (loaded.data.clone(), self.analyses[i].clone());
        let (about, params) = (analysis.about(), analysis.params(&data));
        let options = self.options.entry(i).or_insert_with(|| Options::defaults(&params)).clone();
        let how = form::described(&about, &params, &options, &loaded.only);
        let job = Arc::new(Job::default());
        let (send, answer) = mpsc::channel();
        let (theirs, ctx) = (job.clone(), ctx.clone());
        std::thread::spawn(move || {
            // If the window has moved on, nobody is listening, and that's fine.
            let _ = send.send(analysis.run(&data, &options, &theirs));
            ctx.request_repaint();
        });
        self.said.clear();
        self.work = Some(Work { name: about.name, how, credits: about.credits, job, answer });
    }

    fn collect(&mut self) {
        let Some(work) = &self.work else { return };
        let outcome = match work.answer.try_recv() {
            Err(mpsc::TryRecvError::Empty) => return,
            Err(mpsc::TryRecvError::Disconnected) => {
                Err(format!("{} stopped because of a mistake in panKit.", work.name))
            }
            Ok(outcome) => outcome,
        };
        let mut work = self.work.take().expect("checked above");
        match outcome {
            Ok(mut report) => {
                self.said = format!("{} finished.", work.name);
                work.credits.append(&mut report.credits);
                let (how, credits) = (mem::take(&mut work.how), mem::take(&mut work.credits));
                self.results.push(ResultTab::new(report, how, credits));
                self.tab = self.results.len();
            }
            Err(e) if e == "Cancelled." => self.said = e,
            Err(e) => self.problem = Some(e),
        }
    }

    // ---- drawing

    fn menus(&mut self, ui: &mut Ui) {
        egui::MenuBar::new().ui(ui, |ui| {
            ui.menu_button("File", |ui| self.file_menu(ui));
            let mut names: Vec<String> = MENUS.map(String::from).to_vec();
            let abouts: Vec<analysis::About> = self.analyses.iter().map(|a| a.about()).collect();
            for a in &abouts {
                if !names.contains(&a.menu) {
                    names.push(a.menu.clone());
                }
            }
            for menu in &names {
                let entries: Vec<usize> = (0..abouts.len()).filter(|&i| abouts[i].menu == *menu).collect();
                if entries.is_empty() {
                    continue;
                }
                ui.menu_button(menu, |ui| {
                    for i in entries {
                        let outside = if i >= self.built_in { "  (outside program)" } else { "" };
                        if ui
                            .button(format!("{}…{outside}", abouts[i].name))
                            .on_hover_text(&abouts[i].summary)
                            .clicked()
                        {
                            self.choose(i);
                            ui.close();
                        }
                    }
                });
            }
            ui.menu_button("Programs", |ui| self.programs_menu(ui));
            ui.menu_button("Help", |ui| {
                if ui.button("Credits and citations…").clicked() {
                    self.show_credits = true;
                    ui.close();
                }
            });
        });
    }

    fn file_menu(&mut self, ui: &mut Ui) {
        if ui
            .button("Open output folder…")
            .on_hover_text("From PanGenomePlus, Roary, Panaroo or PPanGGOLiN.")
            .clicked()
        {
            ui.close();
            if let Some(path) = FileDialog::new().pick_folder() {
                let outcome = self.open_pangenome(&path);
                self.report(outcome);
            }
        }
        if ui.button("Open presence/absence file…").clicked() {
            ui.close();
            if let Some(path) = FileDialog::new().pick_file() {
                let outcome = self.open_pangenome(&path);
                self.report(outcome);
            }
        }
        if ui
            .button("Open the example")
            .on_hover_text("Sixty simulated genomes with a backbone and hosts.")
            .clicked()
        {
            self.open_example();
            ui.close();
        }
        ui.separator();
        ui.add_enabled_ui(self.loaded.is_some(), |ui| {
            if ui.button("Add backbone tree…").clicked() {
                ui.close();
                self.ask_for_tree();
            }
            if ui.button("Add genome information…").clicked() {
                ui.close();
                self.ask_for_genome_info();
            }
        });
        ui.separator();
        if ui.button("Quit").clicked() {
            ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }

    fn open_example(&mut self) {
        self.said = match read::example() {
            Ok(p) => self.start_with(p),
            Err(e) => e,
        };
    }

    fn programs_menu(&mut self, ui: &mut Ui) {
        for (i, a) in self.analyses.iter().enumerate().skip(self.built_in) {
            let missing = a.needs(&Pangenome::nothing()).filter(|n| n.contains("isn't installed"));
            let state = if missing.is_some() { "not installed" } else { "found" };
            let hint = missing.unwrap_or(a.about().summary);
            if ui.button(format!("{}  ({state})", a.about().name)).on_hover_text(hint).clicked() {
                self.chosen = Some(i);
                ui.close();
            }
        }
        ui.separator();
        if ui
            .button("Edit my programs…")
            .on_hover_text("A text file. Each program you describe there appears in the menus.")
            .clicked()
        {
            ui.close();
            let outcome = programs::edit_my_list();
            self.report(outcome);
        }
        if ui.button("Look for programs again").clicked() {
            ui.close();
            self.find_analyses();
            self.said = "Looked for programs again.".into();
        }
    }

    fn side(&mut self, ui: &mut Ui) {
        ui.add_space(4.0);
        let Some(loaded) = &self.loaded else {
            ui.label("Open a PanGenomePlus folder, or a presence/absence file from Roary, Panaroo or PPanGGOLiN. You can also drop it on this window.");
            ui.add_space(8.0);
            if ui.button("Open output folder…").clicked()
                && let Some(path) = FileDialog::new().pick_folder()
            {
                let outcome = self.open_pangenome(&path);
                self.report(outcome);
            }
            if ui.button("Open the example").clicked() {
                self.open_example();
            }
            return;
        };
        let data = loaded.data.clone();
        ui.add(egui::Label::new(heading(&data.name)).truncate());
        ui.label(format!("{} genomes, {} families", count(data.genomes.len()), count(data.families.len())));
        let mut only = loaded.only.clone();
        if !loaded.types.is_empty() {
            ui.horizontal(|ui| {
                let name = ui.label("Features").id;
                let list = egui::ComboBox::from_id_salt("features")
                    .selected_text(if only.is_empty() { "All" } else { &only })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut only, String::new(), "All");
                        for t in &loaded.types {
                            ui.selectable_value(&mut only, t.clone(), t);
                        }
                    });
                list.response.labelled_by(name).on_hover_text("Everything panKit does is about these.");
            });
        }
        let (mut tree, mut info) = (false, false);
        match &data.tree {
            Some(t) => {
                let backbone = ui.label(format!("Backbone with {} genomes", count(t.tips().count())));
                hint(backbone, &self.about_tree);
            }
            None => tree = ui.button("Add backbone tree…").clicked(),
        }
        match data.genome_info.columns.len() {
            0 => info = ui.button("Add genome information…").clicked(),
            _ => {
                let names: Vec<&str> = data.genome_info.columns.iter().map(|(n, _)| n.as_str()).collect();
                let info = ui.add(egui::Label::new(format!("Information: {}", names.join(", "))).wrap());
                hint(info, &self.about_info);
            }
        }
        if only != loaded.only {
            let view = View { first: 0.0, shown: 0.0, ..loaded.view.clone() };
            self.loaded = Some(Loaded::new(loaded.whole.clone(), only, view));
            return;
        }
        if tree {
            self.ask_for_tree();
        }
        if info {
            self.ask_for_genome_info();
        }
        ui.add_space(8.0);
        ui.separator();
        ui.add_space(4.0);
        let Some(i) = self.chosen else {
            ui.weak("Choose an analysis from the menus.");
            return;
        };
        let analysis = self.analyses[i].clone();
        let (about, params) = (analysis.about(), analysis.params(&data));
        ui.label(heading(&about.name));
        ui.add(egui::Label::new(&about.summary).wrap());
        form::options(ui, &params, self.options.entry(i).or_default());
        ui.add_space(12.0);
        let needs = analysis.needs(&data);
        if let Some(n) = &needs {
            ui.add(egui::Label::new(RichText::new(n).color(WARNING)).wrap());
            ui.add_space(6.0);
        }
        match &self.work {
            Some(work) => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    let percent = work.job.percent();
                    ui.label(if percent > 0 {
                        format!("{} {percent}%", work.name)
                    } else {
                        work.name.clone()
                    });
                    if ui.button("Cancel").clicked() {
                        work.job.cancel();
                    }
                });
                ui.ctx().request_repaint_after(Duration::from_millis(100));
            }
            None => {
                let run = egui::Button::new(RichText::new("Run").color(Color32::WHITE)).fill(ACCENT);
                let clicked = |ui: &mut Ui| ui.add_sized([96.0, 28.0], run).clicked();
                if ui.add_enabled_ui(needs.is_none(), clicked).inner {
                    self.start(i, ui.ctx());
                }
            }
        }
        ui.add_space(12.0);
        form::credits(ui, &about);
    }

    fn tabs(&mut self, ui: &mut Ui) {
        let mut close = None;
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.tab, 0, "Backbone and genes");
            for (i, r) in self.results.iter().enumerate() {
                ui.spacing_mut().item_spacing.x = 2.0;
                ui.separator();
                ui.selectable_value(&mut self.tab, i + 1, &r.report.title);
                if ui.small_button("×").on_hover_text("Close").clicked() {
                    close = Some(i);
                }
            }
        });
        if let Some(i) = close {
            self.results.remove(i);
            if self.tab > i {
                self.tab -= 1;
            }
        }
    }

    fn credits_window(&mut self, ctx: &egui::Context) {
        let mut open = self.show_credits;
        let middle = ctx.content_rect().center();
        let window = egui::Window::new("Credits and citations")
            .collapsible(false)
            .default_size([620.0, 460.0])
            .pivot(egui::Align2::CENTER_CENTER)
            .default_pos(middle);
        window.open(&mut open).show(ctx, |ui| {
            ui.label("panKit rewrites methods that other people worked out, and runs programs that they wrote. Please cite them.");
            let used: Vec<String> = self.results.iter().flat_map(|r| r.credits.iter().map(Credit::citation)).collect();
            if ui.add_enabled(!used.is_empty(), egui::Button::new("Copy citations for the results that are open")).clicked() {
                let mut once: Vec<String> = vec![];
                for c in used {
                    if !once.contains(&c) {
                        once.push(c);
                    }
                }
                ctx.copy_text(once.join("\n"));
            }
            ui.add_space(6.0);
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                for a in &self.analyses {
                    let about = a.about();
                    ui.add_space(6.0);
                    ui.label(bold(&about.name));
                    for c in &about.credits {
                        ui.add(egui::Label::new(c.citation()).wrap());
                    }
                }
                ui.add_space(6.0);
                ui.label(bold("Distances"));
                for i in analysis::distance::INDICES {
                    ui.add(egui::Label::new(format!("{}: {}", i.name, i.credit().citation())).wrap());
                }
            });
        });
        self.show_credits = open;
    }

    fn problem_window(&mut self, ctx: &egui::Context) {
        let Some(problem) = self.problem.clone() else { return };
        let closed = egui::Modal::new(egui::Id::unique("problem")).show(ctx, |ui| {
            ui.set_max_width(460.0);
            ui.label(bold("That didn't work").color(ERROR));
            ui.add_space(4.0);
            ui.add(egui::Label::new(&problem).wrap());
            ui.add_space(8.0);
            ui.button("Close").clicked()
        });
        if closed.inner || closed.should_close() {
            self.problem = None;
        }
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut Ui, _frame: &mut eframe::Frame) {
        self.collect();
        for file in ui.input(|i| i.raw.dropped_files.clone()) {
            self.open(file.path());
        }
        egui::Panel::top("menus").show(ui, |ui| self.menus(ui));
        egui::Panel::bottom("status").show(ui, |ui| {
            ui.horizontal(|ui| {
                let found: Vec<String> = self.analyses[self.built_in..]
                    .iter()
                    .filter(|a| a.needs(&Pangenome::nothing()).is_none_or(|n| !n.contains("isn't installed")))
                    .map(|a| a.about().name)
                    .collect();
                let found = if found.is_empty() { "none found".into() } else { found.join(", ") };
                ui.small(format!("Outside programs: {found}"));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| ui.small(&self.said));
            });
        });
        egui::Panel::left("side").default_size(270.0).size_range(220.0..=420.0).show(ui, |ui| {
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| self.side(ui));
        });
        let save = egui::CentralPanel::default().show(ui, |ui| {
            self.tabs(ui);
            ui.separator();
            match self.tab.checked_sub(1) {
                Some(i) => self.results[i].show(ui, &mut self.textures),
                None => match &mut self.loaded {
                    Some(loaded) => loaded.show(ui, &mut self.textures),
                    None => {
                        paint::message(ui, "Nothing is open yet");
                        None
                    }
                },
            }
        });
        if let Some(file) = save.inner {
            self.save(file);
        }
        self.credits_window(ui.ctx());
        self.problem_window(ui.ctx());
    }
}

/// Shows some text when the pointer rests on something, if there is any to show.
fn hint(on: egui::Response, text: &str) {
    if !text.is_empty() {
        on.on_hover_text(text);
    }
}
