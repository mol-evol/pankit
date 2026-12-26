//! The options for an analysis, made from its list of parameters.
use crate::analysis::{About, Kind, Options, Param, Value};
use eframe::egui::{self, RichText, Ui};

pub fn options(ui: &mut Ui, params: &[Param], options: &mut Options) {
    for p in params {
        ui.add_space(6.0);
        let value = options.0.entry(p.key.clone()).or_insert_with(|| p.default.clone());
        let label = |ui: &mut Ui| ui.label(&p.label).on_hover_text(&p.help).id;
        match (&p.kind, value) {
            (Kind::Number { min, max, whole }, Value::Number(n)) => {
                ui.horizontal(|ui| {
                    let name = label(ui);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let speed = if *whole {
                            ((max - min) / 1000.0).clamp(0.05, 10.0)
                        } else {
                            (max - min) / 500.0
                        };
                        let drag = egui::DragValue::new(n).range(*min..=*max).speed(speed);
                        let drag = if *whole { drag.fixed_decimals(0) } else { drag.max_decimals(6) };
                        ui.add(drag).labelled_by(name).on_hover_text(&p.help);
                    });
                });
            }
            (Kind::Choice(choices), Value::Text(chosen)) => {
                // A choice can stop being offered, for example when other genome information is loaded.
                if !choices.contains(chosen) {
                    *chosen = choices.first().cloned().unwrap_or_default();
                }
                let name = label(ui);
                let list = egui::ComboBox::from_id_salt(&p.key)
                    .width(ui.available_width())
                    .selected_text(chosen.as_str());
                let list = list.show_ui(ui, |ui| {
                    for c in choices {
                        ui.selectable_value(chosen, c.clone(), c);
                    }
                });
                list.response.labelled_by(name).on_hover_text(&p.help);
            }
            (Kind::Switch, Value::Switch(on)) => {
                ui.checkbox(on, &p.label).on_hover_text(&p.help);
            }
            // The value is of the wrong kind, so start again from the default.
            (_, value) => *value = p.default.clone(),
        }
    }
}

/// Who to credit, each linked to its paper.
pub fn credits(ui: &mut Ui, about: &About) {
    if about.credits.is_empty() {
        return;
    }
    ui.label(RichText::new("Please cite").small().weak());
    for c in &about.credits {
        let text = RichText::new(format!("{} {}", c.authors, c.year)).small();
        if c.doi.is_empty() {
            ui.label(text)
        } else {
            ui.hyperlink_to(text, format!("https://doi.org/{}", c.doi))
        }
        .on_hover_text(c.citation());
    }
}

/// The settings as a sentence, to keep with a result.
pub fn described(about: &About, params: &[Param], options: &Options, only: &str) -> String {
    let settings = params.iter().map(|p| {
        let value = match options.0.get(&p.key).unwrap_or(&p.default) {
            Value::Number(n) => n.to_string(),
            Value::Text(t) => t.clone(),
            Value::Switch(on) => if *on { "yes" } else { "no" }.into(),
        };
        format!("{}: {value}", p.label)
    });
    std::iter::once(format!("panKit {}", env!("CARGO_PKG_VERSION")))
        .chain((!only.is_empty()).then(|| format!("{only} only")))
        .chain([about.name.clone()])
        .chain(settings)
        .collect::<Vec<_>>()
        .join(" · ")
}
