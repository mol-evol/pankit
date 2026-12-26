//! One result: what it found, its figures and its tables.
use super::{
    paint::{self, Textures},
    style::bold,
};
use crate::{
    analysis::{Credit, Report, Sheet},
    figure::Figure,
};
use eframe::egui::{self, Color32, RichText, Ui};
use egui_extras::{Column, TableBuilder};

pub struct ResultTab {
    pub report: Report,
    /// How it was made.
    pub how: String,
    pub credits: Vec<Credit>,
    /// Which figure or table is showing: figures first, then tables.
    part: usize,
    drawn: Option<(usize, [f32; 2], Figure)>,
    /// The column a table is sorted by, whether it runs downwards, and the order that gives.
    sorted: Option<(usize, usize, bool, Vec<usize>)>,
}

/// Something to save: a suggested file name and what goes in it.
pub type ToSave = (String, Vec<u8>);

impl ResultTab {
    pub fn new(report: Report, how: String, credits: Vec<Credit>) -> Self {
        Self { report, how, credits, part: 0, drawn: None, sorted: None }
    }

    /// Shows the result, and returns a file if one is to be saved.
    pub fn show(&mut self, ui: &mut Ui, textures: &mut Textures) -> Option<ToSave> {
        let mut save = None;
        for (i, note) in self.report.notes.iter().enumerate() {
            let text = if i == 0 { bold(note) } else { RichText::new(note) };
            ui.add(egui::Label::new(text).wrap());
        }
        ui.add_space(6.0);
        let figures = self.report.plots.len();
        ui.horizontal_wrapped(|ui| {
            let names =
                self.report.plots.iter().map(|p| &p.0).chain(self.report.tables.iter().map(|t| &t.name));
            for (i, name) in names.enumerate() {
                ui.selectable_value(&mut self.part, i, name);
            }
            ui.separator();
            if self.part < figures {
                if ui
                    .button("Save figure…")
                    .on_hover_text("An SVG file, which Illustrator and Inkscape can edit.")
                    .clicked()
                {
                    save = self.drawn.as_ref().map(|(_, _, f)| {
                        (file_name(&self.report.plots[self.part].0, "svg"), f.svg().into_bytes())
                    });
                }
            } else if let Some(t) = self.report.tables.get(self.part - figures)
                && ui.button("Save table…").clicked()
            {
                let name = file_name(&format!("{} {}", self.report.title, t.name), "csv");
                save = Some((name, t.csv().into_bytes()));
            }
            if !self.report.files.is_empty() {
                ui.menu_button("Save file", |ui| {
                    for (name, bytes) in &self.report.files {
                        if ui.button(format!("{name}…")).clicked() {
                            save = Some((name.clone(), bytes.clone()));
                            ui.close();
                        }
                    }
                });
            }
            if !self.credits.is_empty()
                && ui.button("Copy citations").on_hover_text("Whose methods this result rests on.").clicked()
            {
                ui.ctx().copy_text(self.credits.iter().map(Credit::citation).collect::<Vec<_>>().join("\n"));
            }
        });
        ui.add_space(4.0);
        egui::Panel::bottom("how").show_separator_line(false).show(ui, |ui| {
            ui.add(egui::Label::new(RichText::new(&self.how).small().weak()).truncate())
                .on_hover_text(&self.how);
        });
        if self.part < figures {
            let size = ui.available_size().max(egui::vec2(320.0, 220.0));
            let size = [size.x.floor(), size.y.floor()];
            if self.drawn.as_ref().is_none_or(|(part, at, _)| (*part, *at) != (self.part, size)) {
                self.drawn = Some((self.part, size, self.report.plots[self.part].1.draw(size[0], size[1])));
            }
            let (_, _, figure) = self.drawn.as_ref().expect("just drawn");
            paint::show(ui, figure, Color32::WHITE, textures);
        } else if let Some(t) = self.report.tables.get(self.part - figures) {
            table(ui, (&self.how, self.part), t, &mut self.sorted);
        } else {
            paint::message(
                ui,
                "There is nothing to draw. Look under “Save file” for what the program wrote.",
            );
        }
        save
    }
}

/// A name that every computer accepts.
pub fn file_name(title: &str, ending: &str) -> String {
    let safe: String =
        title.chars().map(|c| if c.is_alphanumeric() { c.to_ascii_lowercase() } else { '_' }).collect();
    let words: Vec<&str> = safe.split('_').filter(|w| !w.is_empty()).collect();
    format!("{}.{ending}", words.join("_"))
}

/// Rows in order of one column: numbers by size, anything else alphabetically.
pub fn sort(t: &Sheet, column: usize, down: bool) -> Vec<usize> {
    let key = |r: usize| (t.rows[r][column].parse::<f64>().ok(), t.rows[r][column].as_str());
    let mut order: Vec<usize> = (0..t.rows.len()).collect();
    order.sort_by(|&a, &b| {
        let ((x, s), (y, t)) = (key(a), key(b));
        let by_size = match (x, y) {
            (Some(x), Some(y)) => x.total_cmp(&y),
            _ => s.cmp(t),
        };
        if down { by_size.reverse() } else { by_size }
    });
    order
}

/// Room for each heading and what is under it, going by the first rows.
fn widths(ui: &Ui, t: &Sheet) -> Vec<f32> {
    let font = egui::TextStyle::Body.resolve(ui.style());
    let width =
        |text: &str| ui.painter().layout_no_wrap(text.into(), font.clone(), Color32::BLACK).size().x.ceil();
    (0..t.header.len())
        .map(|c| {
            let cells = t.rows.iter().take(60).map(|row| width(&row[c]));
            // The heading is bolder than it is measured, and may gain an arrow.
            cells.fold(width(&t.header[c]) * 1.08 + 16.0, f32::max).clamp(56.0, 420.0)
        })
        .collect()
}

fn table(
    ui: &mut Ui,
    (how, part): (&str, usize),
    t: &Sheet,
    sorted: &mut Option<(usize, usize, bool, Vec<usize>)>,
) {
    if sorted.as_ref().is_some_and(|s| s.0 != part) {
        *sorted = None;
    }
    let mut clicked = None;
    egui::ScrollArea::horizontal().show(ui, |ui| {
        let widths = widths(ui, t);
        let mut table = TableBuilder::new(ui)
            .id_salt((how, part))
            .striped(true)
            .resizable(true)
            .auto_shrink([false, false]);
        for w in widths {
            table = table.column(Column::initial(w).at_least(40.0).clip(true));
        }
        let now = sorted.as_ref();
        let arrow = |c: usize| match now {
            Some((_, by, down, _)) if *by == c => {
                if *down {
                    " ▼"
                } else {
                    " ▲"
                }
            }
            _ => "",
        };
        table
            .header(24.0, |mut row| {
                for (c, name) in t.header.iter().enumerate() {
                    row.col(|ui| {
                        let text = bold(&format!("{name}{}", arrow(c)));
                        if ui
                            .add(egui::Label::new(text).sense(egui::Sense::click()))
                            .on_hover_text("Sort")
                            .clicked()
                        {
                            clicked = Some(c);
                        }
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, t.rows.len(), |mut row| {
                    let i = row.index();
                    let r = now.map_or(i, |s| s.3[i]);
                    for cell in &t.rows[r] {
                        row.col(|ui| {
                            ui.add(egui::Label::new(cell).truncate());
                        });
                    }
                });
            });
    });
    if let Some(c) = clicked {
        // The first click shows the largest first, which is usually what is wanted of a number.
        let down = !matches!(sorted, Some((_, by, true, _)) if *by == c);
        *sorted = Some((part, c, down, sort(t, c, down)));
    }
}
