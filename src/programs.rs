//! Other people's command-line programs, run from the menus like any other analysis.
//!
//! Each is described in a text file, so adding one needs no Rust; see `programs.toml`.
use crate::{Result, analysis::*, data::Pangenome, read, write};
use serde::Deserialize;
use std::{
    collections::HashSet,
    env,
    fs::{self, File},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    sync::atomic::{AtomicU32, Ordering::Relaxed},
    time::Duration,
};

/// The programs panKit comes knowing about.
pub const BUILT_IN: &str = include_str!("../programs.toml");

/// What a command calls a file, the file's name, and how panKit writes it.
type Input = (&'static str, &'static str, fn(&Pangenome) -> String);

/// Files panKit writes when a command asks for them.
const INPUTS: [Input; 4] = [
    ("matrix", "presence_absence.Rtab", write::matrix),
    ("roary_csv", "gene_presence_absence.csv", write::roary_csv),
    ("tree", "backbone.nwk", |p| p.tree.as_ref().map_or(String::new(), |t| t.newick())),
    ("genomes", "genomes.tsv", write::genome_info),
];

#[derive(Deserialize)]
struct List {
    #[serde(default)]
    program: Vec<Entry>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Entry {
    name: String,
    menu: String,
    summary: String,
    run: String,
    #[serde(default)]
    install: String,
    command: Vec<String>,
    #[serde(default)]
    tables: Vec<Output>,
    credit: Credit,
    #[serde(default)]
    option: Vec<Setting>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Output {
    file: String,
    name: String,
    /// For files that don't start with column names.
    header: Option<Vec<String>>,
}

/// One option on a program's form: a `number`, a list of `choices`, or a `switch`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Setting {
    key: String,
    label: String,
    #[serde(default)]
    help: String,
    number: Option<f64>,
    min: Option<f64>,
    max: Option<f64>,
    #[serde(default)]
    whole: bool,
    /// What the form says, and what the command gets.
    choices: Option<Vec<[String; 2]>>,
    /// What the command gets when it is on.
    switch: Option<String>,
    #[serde(default)]
    on: bool,
}

pub struct Program {
    entry: Entry,
    path: Option<PathBuf>,
}

impl Program {
    /// Reads a list of programs and looks for each on this computer.
    pub fn list(toml: &str) -> Result<Vec<Program>> {
        let list: List =
            toml::from_str(toml).map_err(|e| format!("The list of programs has a mistake.\n{e}"))?;
        list.program
            .into_iter()
            .map(|entry| {
                let known: Vec<&str> = INPUTS
                    .iter()
                    .map(|i| i.0)
                    .chain(["threads"])
                    .chain(entry.option.iter().map(|o| o.key.as_str()))
                    .collect();
                for word in entry.command.iter().flat_map(|w| blanks(w)) {
                    if !known.contains(&word) {
                        return Err(format!(
                            "{} uses {{{word}}}, which isn't one of its options or a file panKit can write.",
                            entry.name
                        ));
                    }
                }
                Ok(Program { path: find(&entry.run), entry })
            })
            .collect()
    }

    pub fn installed(&self) -> bool {
        self.path.is_some()
    }

    fn uses(&self, blank: &str) -> bool {
        self.entry.command.iter().any(|word| blanks(word).any(|b| b == blank))
    }
}

/// The names in curly brackets.
fn blanks(word: &str) -> impl Iterator<Item = &str> {
    word.split('{').skip(1).filter_map(|rest| rest.split_once('}').map(|(name, _)| name))
}

impl Analysis for Program {
    fn about(&self) -> About {
        let e = &self.entry;
        About {
            name: e.name.clone(),
            menu: e.menu.clone(),
            summary: e.summary.clone(),
            credits: vec![e.credit.clone()],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        self.entry
            .option
            .iter()
            .map(|o| {
                if let Some(choices) = &o.choices {
                    return Param::choice(
                        &o.key,
                        &o.label,
                        choices.iter().map(|c| c[0].clone()).collect(),
                        &o.help,
                    );
                }
                if o.switch.is_some() {
                    return Param::switch(&o.key, &o.label, o.on, &o.help);
                }
                let (default, min, max) =
                    (o.number.unwrap_or(0.0), o.min.unwrap_or(0.0), o.max.unwrap_or(1e9));
                if o.whole {
                    Param::whole(&o.key, &o.label, default as usize, (min as usize, max as usize), &o.help)
                } else {
                    Param::number(&o.key, &o.label, default, (min, max), &o.help)
                }
            })
            .collect()
    }

    fn needs(&self, data: &Pangenome) -> Option<String> {
        let name = &self.entry.name;
        if !self.installed() {
            let how = if self.entry.install.is_empty() {
                String::new()
            } else {
                format!(" To install it: {}", self.entry.install)
            };
            return Some(format!("{name} isn't installed on this computer.{how}"));
        }
        if self.uses("tree") && data.tree.is_none() {
            return Some("This needs a backbone tree. Add it from the File menu.".into());
        }
        if self.uses("genomes") && data.genome_info.columns.is_empty() {
            return Some("This needs genome information. Add it from the File menu.".into());
        }
        None
    }

    fn run(&self, data: &Pangenome, options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        if let Some(problem) = self.needs(data) {
            return Err(problem);
        }
        let (entry, path) = (&self.entry, self.path.as_ref().expect("needs() checked that it is installed"));
        let mut notes = vec![];
        // A program given a tree wants the same genomes in the matrix.
        let on_tree;
        let data = match data.tree.as_ref().filter(|_| self.uses("tree")) {
            None => data,
            Some(tree) => {
                let tips: HashSet<&str> = tree.tip_names().into_iter().collect();
                let kept: Vec<usize> =
                    (0..data.genomes.len()).filter(|&g| tips.contains(data.genomes[g].as_str())).collect();
                let left_out = data.genomes.len() - kept.len();
                if left_out > 0 {
                    notes.push(format!("{left_out} genomes that aren't in the backbone were left out."));
                }
                on_tree = data.with_genomes(&kept);
                &on_tree
            }
        };

        let room = Room::new()?;
        for (_, file, contents) in INPUTS.iter().filter(|i| self.uses(i.0)) {
            fs::write(room.inputs().join(file), contents(data))
                .map_err(|e| format!("Couldn't write the files {} needs: {e}.", entry.name))?;
        }
        let fill = |full: bool| -> Vec<String> {
            entry
                .command
                .iter()
                .filter_map(|word| {
                    let mut out = word.clone();
                    for (blank, file, _) in INPUTS {
                        let file = if full {
                            room.inputs().join(file).display().to_string()
                        } else {
                            file.to_string()
                        };
                        out = out.replace(&format!("{{{blank}}}"), &file);
                    }
                    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
                    out = out.replace("{threads}", &threads.to_string());
                    for o in &entry.option {
                        out = out.replace(&format!("{{{}}}", o.key), &o.given(options))
                    }
                    (!out.is_empty()).then_some(out)
                })
                .collect()
        };
        let log = File::create(room.log())
            .and_then(|f| Ok((f.try_clone()?, f)))
            .map_err(|e| format!("Couldn't start {}: {e}.", entry.name))?;
        let mut command = Command::new(path);
        command
            .args(fill(true))
            .current_dir(room.work())
            .env("PATH", path_for(path))
            .stdin(Stdio::null())
            .stdout(log.0)
            .stderr(log.1);
        #[cfg(unix)]
        std::os::unix::process::CommandExt::process_group(&mut command, 0);
        let mut child = command.spawn().map_err(|e| format!("Couldn't start {}: {e}.", entry.name))?;
        let status = loop {
            if let Some(status) =
                child.try_wait().map_err(|e| format!("Lost track of {}: {e}.", entry.name))?
            {
                break status;
            }
            if let Err(cancelled) = job.step(0, 1) {
                stop(&mut child);
                return Err(cancelled);
            }
            std::thread::sleep(Duration::from_millis(50));
        };
        if !status.success() {
            let said =
                fs::read(room.log()).map(|b| String::from_utf8_lossy(&b).into_owned()).unwrap_or_default();
            let lines: Vec<&str> = said.lines().map(str::trim).filter(|l| !l.is_empty()).collect();
            return Err(format!(
                "{} stopped without finishing. It said:\n{}",
                entry.name,
                lines[lines.len().saturating_sub(4)..].join("\n")
            ));
        }

        let mut files: Vec<(String, Vec<u8>)> = fs::read_dir(room.work())
            .into_iter()
            .flatten()
            .flatten()
            .filter_map(|f| Some((f.file_name().to_string_lossy().into_owned(), fs::read(f.path()).ok()?)))
            .filter(|(name, _)| !name.starts_with('.'))
            .collect();
        files.sort();
        let tables = entry
            .tables
            .iter()
            .filter_map(|t| {
                let (_, bytes) = files.iter().find(|(name, _)| *name == t.file)?;
                read::sheet(bytes, &t.name, t.file.ends_with(".csv"), t.header.clone()).ok()
            })
            .collect();
        notes.insert(0, format!("panKit ran: {} {}", entry.run, fill(false).join(" ")));
        Ok(Report { title: entry.name.clone(), notes, tables, files, ..Report::default() })
    }
}

impl Setting {
    /// What the command gets for this option.
    fn given(&self, options: &Options) -> String {
        if let Some(choices) = &self.choices {
            return choices
                .iter()
                .find(|c| c[0] == options.text(&self.key))
                .map_or(String::new(), |c| c[1].clone());
        }
        if let Some(switch) = &self.switch {
            return if options.on(&self.key) { switch.clone() } else { String::new() };
        }
        options.number(&self.key).to_string()
    }
}

/// Where to look for programs. An app started from the desktop is given only a short PATH,
/// so look where conda, Homebrew and pip put things as well.
fn places() -> Vec<PathBuf> {
    let mut places: Vec<PathBuf> = env::split_paths(&env::var_os("PATH").unwrap_or_default()).collect();
    places.extend(["/opt/homebrew/bin", "/usr/local/bin", "/opt/local/bin"].map(PathBuf::from));
    let Some(home) = env::home_dir() else { return places };
    places.push(home.join(".local/bin"));
    for conda in ["miniforge3", "mambaforge", "miniconda3", "anaconda3", "opt/anaconda3", "micromamba"] {
        let environments =
            fs::read_dir(home.join(conda).join("envs")).into_iter().flatten().flatten().map(|e| e.path());
        for environment in std::iter::once(home.join(conda)).chain(environments) {
            places.extend([environment.join("bin"), environment.join("Scripts")]);
        }
    }
    places
}

/// Finds a program by name, or checks a full path.
pub fn find(name: &str) -> Option<PathBuf> {
    let endings: &[&str] = if cfg!(windows) { &[".exe", ".bat", ".cmd", ""] } else { &[""] };
    let direct = Path::new(name).components().count() > 1;
    let folders = if direct { vec![PathBuf::new()] } else { places() };
    folders
        .iter()
        .flat_map(|p| endings.iter().map(move |e| p.join(format!("{name}{e}"))))
        .find(|p| p.is_file())
}

/// The program's own folder first, so that it finds the versions of things it was installed with.
fn path_for(program: &Path) -> std::ffi::OsString {
    env::join_paths(program.parent().map(Path::to_path_buf).into_iter().chain(places())).unwrap_or_default()
}

/// Stops a program and anything it started.
fn stop(child: &mut Child) {
    let id = child.id();
    let _ = if cfg!(windows) {
        Command::new("taskkill").args(["/T", "/F", "/PID", &id.to_string()]).output()
    } else {
        Command::new("kill").args(["-KILL", "--", &format!("-{id}")]).output()
    };
    let _ = child.kill();
    let _ = child.wait();
}

/// A temporary folder for one run, removed when the run is over.
struct Room(PathBuf);

impl Room {
    fn new() -> Result<Self> {
        static NUMBER: AtomicU32 = AtomicU32::new(0);
        let room = Self(env::temp_dir().join(format!(
            "pankit-{}-{}",
            std::process::id(),
            NUMBER.fetch_add(1, Relaxed)
        )));
        for folder in [room.inputs(), room.work()] {
            fs::create_dir_all(folder).map_err(|e| format!("Couldn't make a temporary folder: {e}."))?
        }
        Ok(room)
    }
    fn inputs(&self) -> PathBuf {
        self.0.join("inputs")
    }
    fn work(&self) -> PathBuf {
        self.0.join("work")
    }
    fn log(&self) -> PathBuf {
        self.0.join("log.txt")
    }
}

impl Drop for Room {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The user's own list of programs.
pub fn my_list() -> Option<PathBuf> {
    Some(env::home_dir()?.join(".pankit").join("programs.toml"))
}

/// Opens the user's list in a text editor, starting it off with instructions and an example.
pub fn edit_my_list() -> Result<String> {
    let path = my_list().ok_or("Couldn't find your home folder.")?;
    let fail = |e: std::io::Error| format!("Couldn't open {}: {e}.", path.display());
    if !path.exists() {
        fs::create_dir_all(path.parent().expect("it is in a folder")).map_err(fail)?;
        let example: String = BUILT_IN
            .lines()
            .map(|l| if l.is_empty() || l.starts_with('#') { format!("{l}\n") } else { format!("# {l}\n") })
            .collect();
        fs::write(&path, example).map_err(fail)?;
    }
    let (editor, first) = if cfg!(target_os = "macos") {
        ("open", Some("-t"))
    } else if cfg!(windows) {
        ("notepad", None)
    } else {
        ("xdg-open", None)
    };
    Command::new(editor).args(first).arg(&path).spawn().map_err(fail)?;
    Ok(format!(
        "Your programs are listed in {}. Choose “Look for programs again” after changing it.",
        path.display()
    ))
}
