//! Fonts and colours.
use super::paint::FIGURE_FONT;
use eframe::egui::{self, Color32, FontData, FontDefinitions, FontFamily, RichText, vec2};
use std::sync::Arc;

pub const ACCENT: Color32 = Color32::from_rgb(0x25, 0x7d, 0xe0);
pub const WARNING: Color32 = Color32::from_rgb(0x9a, 0x5b, 0x00);
pub const ERROR: Color32 = Color32::from_rgb(0xb4, 0x23, 0x24);

pub fn bold(text: &str) -> RichText {
    RichText::new(text).family(FontFamily::Name("semibold".into()))
}

pub fn heading(text: &str) -> RichText {
    bold(text).size(16.0)
}

pub fn apply(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::default();
    let mut add = |name: &str, bytes: &'static [u8], family: FontFamily, first: bool| {
        fonts.font_data.insert(name.into(), Arc::new(FontData::from_static(bytes)));
        // The fonts egui comes with stay on as spares, for symbols that these don't have.
        let spares = if first { vec![] } else { fonts.families[&FontFamily::Proportional].clone() };
        let list = fonts.families.entry(family).or_insert(spares);
        list.insert(0, name.into());
    };
    add("inter", include_bytes!("../../assets/Inter-Regular.otf"), FontFamily::Proportional, true);
    add(
        "semibold",
        include_bytes!("../../assets/Inter-SemiBold.otf"),
        FontFamily::Name("semibold".into()),
        false,
    );
    add(
        "liberation",
        include_bytes!("../../assets/LiberationSans-Regular.ttf"),
        FontFamily::Name(FIGURE_FONT.into()),
        false,
    );
    ctx.set_fonts(fonts);
    ctx.set_theme(egui::Theme::Light);
    ctx.style_mut_of(egui::Theme::Light, |s| {
        s.visuals.panel_fill = Color32::from_rgb(0xf4, 0xf5, 0xf7);
        s.visuals.window_fill = Color32::WHITE;
        s.visuals.selection.bg_fill = Color32::from_rgb(0xcc, 0xe3, 0xfd);
        s.visuals.hyperlink_color = Color32::from_rgb(0x1b, 0x64, 0xbe);
        let ink = Color32::from_rgb(0x19, 0x19, 0x19);
        let w = &mut s.visuals.widgets;
        for look in [&mut w.noninteractive, &mut w.inactive, &mut w.hovered, &mut w.active, &mut w.open] {
            look.fg_stroke.color = ink;
        }
        s.text_styles.insert(egui::TextStyle::Small, egui::FontId::proportional(11.5));
        s.spacing.item_spacing = vec2(8.0, 5.0);
        s.spacing.button_padding = vec2(8.0, 4.0);
        s.interaction.tooltip_delay = 0.2;
    });
}
