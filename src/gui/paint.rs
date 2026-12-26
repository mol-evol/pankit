//! Puts a [`Figure`] on the screen.
use crate::figure::{Anchor, BAND_OPACITY, Colour, Figure, Pixels, Shape};
use eframe::egui::{
    self, Align2, Color32, FontFamily, FontId, Mesh, Pos2, Rect, Response, Sense, Stroke, TextureHandle,
    TextureOptions, Ui, pos2, vec2,
};
use std::{collections::HashMap, sync::Arc};

/// The font figures are measured for, so that they match their SVG files.
pub const FIGURE_FONT: &str = "figure";

pub fn colour([r, g, b]: Colour) -> Color32 {
    Color32::from_rgb(r, g, b)
}

/// Pictures already sent to the graphics card. Kept with the pixels, so an address can't be reused.
#[derive(Default)]
pub struct Textures(HashMap<usize, (Arc<Pixels>, TextureHandle)>);

impl Textures {
    fn get(&mut self, ctx: &egui::Context, pixels: &Arc<Pixels>) -> egui::TextureId {
        let address = Arc::as_ptr(pixels) as usize;
        // Drop pictures that no figure holds any more.
        self.0.retain(|a, (p, _)| *a == address || Arc::strong_count(p) > 1);
        let (_, handle) = self.0.entry(address).or_insert_with(|| {
            let bytes = pixels.colours.as_flattened();
            let image = egui::ColorImage::from_rgb([pixels.width, pixels.height], bytes);
            (pixels.clone(), ctx.load_texture("picture", image, TextureOptions::NEAREST))
        });
        handle.id()
    }
}

/// Draws a figure at its own size, and says what is under the pointer.
pub fn show(ui: &mut Ui, f: &Figure, paper: Color32, textures: &mut Textures) -> Response {
    let (area, response) = ui.allocate_exact_size(vec2(f.width, f.height), Sense::click_and_drag());
    let painter = ui.painter_at(area);
    painter.rect_filled(area, 3.0, paper);
    let place = |[x, y]: [f32; 2]| pos2(area.left() + x, area.top() + y);
    let places = |points: &[[f32; 2]]| points.iter().map(|p| place(*p)).collect::<Vec<Pos2>>();
    for shape in &f.shapes {
        match shape {
            Shape::Line { points, width, colour: c } => {
                painter.add(egui::Shape::line(places(points), Stroke::new(*width, colour(*c))));
            }
            Shape::Polygon { points, colour: c } => {
                painter.add(egui::Shape::convex_polygon(places(points), colour(*c), Stroke::NONE));
            }
            Shape::Band { top, bottom, colour: c } => {
                let mut mesh = Mesh::default();
                let faint = colour(*c).gamma_multiply(BAND_OPACITY);
                for (i, (t, b)) in top.iter().zip(bottom).enumerate() {
                    mesh.colored_vertex(place(*t), faint);
                    mesh.colored_vertex(place(*b), faint);
                    if i > 0 {
                        let n = 2 * i as u32;
                        mesh.add_triangle(n - 2, n - 1, n);
                        mesh.add_triangle(n - 1, n, n + 1);
                    }
                }
                painter.add(mesh);
            }
            Shape::Dot { at, radius, colour: c } => {
                painter.circle_filled(place(*at), *radius, colour(*c));
            }
            Shape::Image { at, size, pixels } => {
                let id = textures.get(ui.ctx(), pixels);
                let whole = Rect::from_min_max(pos2(0.0, 0.0), pos2(1.0, 1.0));
                painter.image(
                    id,
                    Rect::from_min_size(place(*at), vec2(size[0], size[1])),
                    whole,
                    Color32::WHITE,
                );
            }
            Shape::Text { at, text, size, colour: c, anchor, upright, .. } => {
                let font = FontId::new(*size, FontFamily::Name(FIGURE_FONT.into()));
                let galley = painter.layout_no_wrap(text.clone(), font, colour(*c));
                let back = match anchor {
                    Anchor::Start => 0.0,
                    Anchor::Middle => galley.size().x / 2.0,
                    Anchor::End => galley.size().x,
                };
                // From the top of the line down to the baseline.
                let down = galley.rows.first().map_or(*size, |r| r.glyphs.first().map_or(*size, |g| g.pos.y));
                let at = place(*at);
                if *upright {
                    let corner = pos2(at.x - down, at.y + back);
                    painter.add(
                        egui::epaint::TextShape::new(corner, galley, colour(*c))
                            .with_angle(-std::f32::consts::FRAC_PI_2),
                    );
                } else {
                    painter.galley(pos2(at.x - back, at.y - down), galley, colour(*c));
                }
            }
        }
    }
    let under = response.hover_pos().map(|p| [p.x - area.left(), p.y - area.top()]);
    let tip = under.and_then(|[x, y]| {
        // Later shapes are drawn on top, so look at those first.
        f.hover.iter().rev().find(|([l, t, r, b], _)| (*l..=*r).contains(&x) && (*t..=*b).contains(&y))
    });
    match tip {
        Some((_, text)) => response.on_hover_text_at_pointer(text),
        None => response,
    }
}

/// A message in the middle of an empty space.
pub fn message(ui: &mut Ui, text: &str) {
    let area = ui.available_rect_before_wrap();
    let c = ui.visuals().weak_text_color();
    ui.painter().text(area.center(), Align2::CENTER_CENTER, text, FontId::proportional(15.0), c);
}
