//! The pangenome that is open, and the main view of it.
use super::{
    paint::{self, Textures, colour},
    result::{ToSave, file_name},
};
use crate::{
    data::Pangenome,
    figure::Figure,
    overview::{DARK, Overview, Page, View},
    plot::{Plot, count},
};
use eframe::egui::{self, Ui, vec2};
use std::sync::Arc;

/// A pangenome and what the overview needs to draw it.
pub struct Loaded {
    /// Everything that was opened.
    pub whole: Arc<Pangenome>,
    /// The part being looked at: one type of feature, or all of them if `only` is blank.
    pub data: Arc<Pangenome>,
    pub only: String,
    pub types: Vec<String>,
    overview: Overview,
    pub view: View,
    drawn: Option<(View, [f32; 2], Figure)>,
}

impl Loaded {
    pub fn new(whole: Arc<Pangenome>, only: String, mut view: View) -> Self {
        let data = if only.is_empty() { whole.clone() } else { Arc::new(whole.of_type(&only)) };
        view.dark = true;
        if view.shown == 0.0 {
            view.shown = data.families.len() as f64;
        }
        if data.genome_info.column(&view.strip).is_none() {
            view.strip = data.genome_info.columns.first().map_or(String::new(), |(name, _)| name.clone());
        }
        Self { overview: Overview::new(&data), types: whole.types(), whole, data, only, view, drawn: None }
    }

    /// Shows the backbone beside the genes, and returns a file if one is to be saved.
    pub fn show(&mut self, ui: &mut Ui, textures: &mut Textures) -> Option<ToSave> {
        let mut save = None;
        let (data, all) = (self.data.clone(), self.data.families.len() as f64);
        ui.horizontal_wrapped(|ui| {
            if !data.genome_info.columns.is_empty() {
                ui.label("Colour genomes by");
                egui::ComboBox::from_id_salt("strip").selected_text(self.view.strip.as_str()).show_ui(
                    ui,
                    |ui| {
                        for (name, _) in &data.genome_info.columns {
                            ui.selectable_value(&mut self.view.strip, name.clone(), name);
                        }
                    },
                );
                ui.separator();
            }
            ui.label("Show");
            let above = |share: f64| self.overview.at_least(share) as f64;
            for (name, from, to, hint) in [
                ("All", 0.0, all, "Every family"),
                ("Core", 0.0, above(0.95), "In at least 95% of genomes"),
                ("Shell", above(0.95), above(0.15), "In 15% to 95% of genomes"),
                ("Cloud", above(0.15), all, "In fewer than 15% of genomes"),
            ] {
                if ui.add_enabled(to > from, egui::Button::new(name)).on_hover_text(hint).clicked() {
                    (self.view.first, self.view.shown) = (from, to - from);
                }
            }
            ui.separator();
            let name = ui.label("Find").id;
            ui.add(
                egui::TextEdit::singleline(&mut self.view.find)
                    .hint_text("gene or product")
                    .desired_width(130.0),
            )
            .labelled_by(name);
            if !self.view.find.trim().is_empty() {
                let found = self.overview.matches(&data, &self.view.find);
                ui.label(format!("{} found", count(found.len())));
                if let (Some(&a), Some(&b)) = (found.first(), found.last())
                    && ui.button("Go to them").clicked()
                {
                    let room = ((b - a) as f64 * 0.1).max(8.0);
                    self.view.first = (a as f64 - room).max(0.0);
                    self.view.shown = ((b - a) as f64 + 1.0 + 2.0 * room).min(all);
                }
            }
            ui.separator();
            if ui.button("Save figure…").on_hover_text("An SVG file on a white background.").clicked() {
                let page = Page { overview: &self.overview, data: &data, view: self.view.clone() };
                save = Some((
                    file_name(&format!("{} backbone and genes", data.name), "svg"),
                    page.draw(1100.0, 700.0).svg().into_bytes(),
                ));
            }
        });
        ui.add_space(4.0);
        let size = ui.available_size().max(vec2(420.0, 300.0));
        let size = [size.x.floor(), size.y.floor()];
        if self.drawn.as_ref().is_none_or(|(view, at, _)| *view != self.view || *at != size) {
            self.drawn =
                Some((self.view.clone(), size, self.overview.draw(&data, &self.view, size[0], size[1])));
        }
        let (_, _, figure) = self.drawn.as_ref().expect("just drawn");
        let response = paint::show(ui, figure, colour(DARK), textures);
        let corner = response.rect.min;

        // Scroll to zoom in on the family under the pointer; drag to move along.
        if let Some(p) = response.hover_pos() {
            let by =
                ui.input(|i| f64::from(i.smooth_scroll_delta().y) * 0.004 + f64::from(i.zoom_delta()).ln());
            if by != 0.0 {
                self.overview.zoom(&data, &mut self.view, size, p.x - corner.x, by);
            }
        }
        if response.dragged() {
            self.overview.drag(&data, &mut self.view, size, response.drag_delta().x);
        }
        let cell = response
            .hover_pos()
            .and_then(|p| self.overview.cell_at(&data, &self.view, size, [p.x - corner.x, p.y - corner.y]));
        if let Some(c) = cell {
            let has = if data.presence.get(c.family, c.genome) { "has" } else { "lacks" };
            let mut text = format!("{} {has} {}", data.genomes[c.genome], data.families[c.family]);
            for (_, values) in data.family_info.columns.iter().filter(|(_, v)| !v[c.family].is_empty()) {
                text += &format!("\n{}", values[c.family]);
            }
            text += &format!("\nIn {} of {} genomes", data.presence.count(c.family), data.genomes.len());
            response.on_hover_text_at_pointer(text);
        }
        save
    }
}
