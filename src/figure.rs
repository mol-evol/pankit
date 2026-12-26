//! Drawings made of simple shapes, so they look the same on screen and in an SVG file.
use std::{fmt::Write, sync::Arc};

pub type Colour = [u8; 3];
pub type Point = [f32; 2];

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Anchor {
    Start,
    Middle,
    End,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pixels {
    pub width: usize,
    pub height: usize,
    pub colours: Vec<Colour>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Shape {
    Line {
        points: Vec<Point>,
        width: f32,
        colour: Colour,
    },
    /// Any shape without dents.
    Polygon {
        points: Vec<Point>,
        colour: Colour,
    },
    /// The faint area between two lines.
    Band {
        top: Vec<Point>,
        bottom: Vec<Point>,
        colour: Colour,
    },
    Dot {
        at: Point,
        radius: f32,
        colour: Colour,
    },
    /// `at` is on the baseline. Upright text reads from bottom to top.
    Text {
        at: Point,
        text: String,
        size: f32,
        colour: Colour,
        anchor: Anchor,
        bold: bool,
        upright: bool,
    },
    Image {
        at: Point,
        size: Point,
        pixels: Arc<Pixels>,
    },
}

/// How solid a [`Shape::Band`] is.
pub const BAND_OPACITY: f32 = 0.14;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Figure {
    pub width: f32,
    pub height: f32,
    pub shapes: Vec<Shape>,
    /// What to say when the pointer is near a place: left, top, right, bottom.
    pub hover: Vec<([f32; 4], String)>,
}

impl Figure {
    pub fn new(width: f32, height: f32) -> Self {
        Self { width, height, ..Self::default() }
    }
    pub fn line(&mut self, points: Vec<Point>, width: f32, colour: Colour) {
        self.shapes.push(Shape::Line { points, width, colour });
    }
    pub fn bar(&mut self, [x0, y0, x1, y1]: [f32; 4], colour: Colour) {
        self.shapes.push(Shape::Polygon { points: vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]], colour });
    }
    pub fn text(&mut self, at: Point, text: &str, size: f32, colour: Colour, anchor: Anchor) {
        let text = text.to_string();
        self.shapes.push(Shape::Text { at, text, size, colour, anchor, bold: false, upright: false });
    }

    pub fn svg(&self) -> String {
        let (w, h) = (self.width, self.height);
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" font-family=\"Helvetica, Arial, sans-serif\">\n<rect width=\"100%\" height=\"100%\" fill=\"#fff\"/>\n"
        );
        for shape in &self.shapes {
            // Writing to a string can't fail.
            let _ = match shape {
                Shape::Line { points, width, colour } => writeln!(
                    out,
                    "<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{width}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"/>",
                    path(points),
                    hex(colour)
                ),
                Shape::Polygon { points, colour } => {
                    writeln!(out, "<polygon points=\"{}\" fill=\"{}\"/>", path(points), hex(colour))
                }
                Shape::Band { top, bottom, colour } => {
                    let round: Vec<Point> = top.iter().chain(bottom.iter().rev()).copied().collect();
                    writeln!(
                        out,
                        "<polygon points=\"{}\" fill=\"{}\" fill-opacity=\"{BAND_OPACITY}\"/>",
                        path(&round),
                        hex(colour)
                    )
                }
                Shape::Dot { at: [x, y], radius, colour } => {
                    writeln!(
                        out,
                        "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"{radius}\" fill=\"{}\"/>",
                        hex(colour)
                    )
                }
                Shape::Text { at: [x, y], text, size, colour, anchor, bold, upright } => {
                    let anchor = match anchor {
                        Anchor::Start => "start",
                        Anchor::Middle => "middle",
                        Anchor::End => "end",
                    };
                    let turn = if *upright {
                        format!(" transform=\"rotate(-90 {x:.2} {y:.2})\"")
                    } else {
                        String::new()
                    };
                    let weight = if *bold { " font-weight=\"bold\"" } else { "" };
                    writeln!(
                        out,
                        "<text x=\"{x:.2}\" y=\"{y:.2}\" font-size=\"{size}\" fill=\"{}\" text-anchor=\"{anchor}\"{weight}{turn}>{}</text>",
                        hex(colour),
                        escape(text)
                    )
                }
                Shape::Image { at: [x, y], size: [w, h], pixels } => writeln!(
                    out,
                    "<image x=\"{x:.2}\" y=\"{y:.2}\" width=\"{w:.2}\" height=\"{h:.2}\" preserveAspectRatio=\"none\" image-rendering=\"pixelated\" href=\"data:image/png;base64,{}\"/>",
                    base64(&png(pixels))
                ),
            };
        }
        out + "</svg>\n"
    }
}

/// Roughly how wide a line of text is, for laying things out.
pub fn text_width(text: &str, size: f32) -> f32 {
    let letter = |c: char| match c {
        'i' | 'l' | 'j' | '.' | ',' | ':' | ';' | '|' | '\'' | ' ' | 'I' | 't' | 'f' | '(' | ')' => 0.32,
        'm' | 'w' | 'M' | 'W' | '%' | '@' => 0.88,
        c if c.is_ascii_uppercase() => 0.70,
        _ => 0.56,
    };
    text.chars().map(letter).sum::<f32>() * size
}

fn path(points: &[Point]) -> String {
    points.iter().map(|[x, y]| format!("{x:.2},{y:.2}")).collect::<Vec<_>>().join(" ")
}

fn hex([r, g, b]: &Colour) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn png(p: &Pixels) -> Vec<u8> {
    let mut out = vec![];
    let mut encoder = png::Encoder::new(&mut out, p.width as u32, p.height as u32);
    encoder.set_color(png::ColorType::Rgb);
    let mut writer = encoder.write_header().expect("writing to memory");
    writer.write_image_data(p.colours.as_flattened()).expect("one colour for each pixel");
    drop(writer);
    out
}

fn base64(bytes: &[u8]) -> String {
    const LETTERS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for three in bytes.chunks(3) {
        let n = three.iter().fold(0u32, |n, &b| n << 8 | b as u32) << (8 * (3 - three.len()));
        for i in 0..4 {
            out.push(if i <= three.len() { LETTERS[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    out
}
