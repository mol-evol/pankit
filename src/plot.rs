//! The kinds of figure an analysis can make.
//!
//! To add one: a struct holding the data, and a [`Plot`] that turns it into a [`Figure`].
use crate::{
    data::{BitMatrix, Groups},
    figure::{Anchor, Colour, Figure, Point, Shape, text_width},
    tree::Tree,
};
use std::collections::HashMap;

pub trait Plot: Send + Sync {
    fn draw(&self, width: f32, height: f32) -> Figure;
}

pub const INK: Colour = [25, 25, 25];
pub const MUTED: Colour = [102, 102, 102];
pub const GRID: Colour = [230, 230, 230];
/// Eight group colours that colour-blind readers can tell apart from their neighbours.
pub const GROUPS: [Colour; 8] = [
    [0x25, 0x7d, 0xe0],
    [0xf4, 0x72, 0x30],
    [0x00, 0xb8, 0x94],
    [0xf2, 0xa6, 0x00],
    [0xee, 0x7f, 0xac],
    [0x00, 0x8a, 0x17],
    [0x6a, 0x4c, 0xe2],
    [0xec, 0x46, 0x47],
];
pub const OTHER: Colour = [175, 175, 175];
/// Four colours for classes that have an order: they run from dark to light, and each is a different
/// colour, so that neighbours can be told apart at a glance and by colour-blind readers.
pub const STEPS: [Colour; 4] =
    [[0x5b, 0x3f, 0xd0], [0x1f, 0x86, 0xd6], [0x00, 0xad, 0x8c], [0xe6, 0xa0, 0x00]];
/// The dark end of a shaded cell.
const DEEP: Colour = [0x0e, 0x3d, 0x7e];

/// Groups past the eighth share a grey, because a ninth colour would look like one of the others.
pub fn group_colour(group: Option<usize>) -> Colour {
    group.and_then(|g| GROUPS.get(g)).copied().unwrap_or(OTHER)
}

// ---- axes

const SMALL: f32 = 12.0;

struct Axis {
    from: f64,
    to: f64,
    marks: Vec<(f64, String)>,
    label: String,
}

impl Axis {
    fn numbers(from: f64, to: f64, label: &str, about: usize) -> Self {
        let marks = ticks(from, to, about).into_iter().map(|t| (t, comma(t))).collect();
        Self { from, to, marks, label: label.into() }
    }
    /// The same with a little room at each end, for points that would sit on the edge.
    fn padded(from: f64, to: f64, label: &str, about: usize) -> Self {
        let room = if to > from { (to - from) * 0.04 } else { 0.5 };
        Self::numbers(from - room, to + room, label, about)
    }
}

/// The rectangle that data is drawn in, and how to place a value in it.
struct Area {
    left: f32,
    top: f32,
    right: f32,
    bottom: f32,
    x: (f64, f64),
    y: (f64, f64),
}

impl Area {
    fn at(&self, x: f64, y: f64) -> Point {
        let share = |v: f64, (from, to): (f64, f64)| ((v - from) / (to - from)) as f32;
        [
            self.left + share(x, self.x) * (self.right - self.left),
            self.bottom - share(y, self.y) * (self.bottom - self.top),
        ]
    }
}

/// Draws both axes and returns the space between them.
fn axes(f: &mut Figure, top: f32, x: &Axis, y: &Axis) -> Area {
    let widest = y.marks.iter().map(|(_, m)| text_width(m, SMALL)).fold(0.0, f32::max);
    let left = 24.0 + widest + 8.0;
    let bottom = f.height - if x.label.is_empty() { 24.0 } else { 42.0 };
    let last = x.marks.last().map_or(0.0, |(_, m)| text_width(m, SMALL) / 2.0);
    let area = Area { left, top, right: f.width - 8.0 - last, bottom, x: (x.from, x.to), y: (y.from, y.to) };
    for (at, mark) in &y.marks {
        let [_, py] = area.at(x.from, *at);
        f.line(vec![[left, py], [area.right, py]], 1.0, GRID);
        f.text([left - 6.0, py + 4.0], mark, SMALL, MUTED, Anchor::End);
    }
    f.line(vec![[left, bottom], [area.right, bottom]], 1.0, MUTED);
    let mut free_from = 0.0;
    for (at, mark) in &x.marks {
        let [px, _] = area.at(*at, y.from);
        let half = text_width(mark, SMALL) / 2.0;
        // Leave out a mark that would run into the one before it.
        if px - half >= free_from {
            f.text([px, bottom + 16.0], mark, SMALL, MUTED, Anchor::Middle);
            free_from = px + half + 6.0;
        }
    }
    f.text([(left + area.right) / 2.0, f.height - 7.0], &x.label, 13.0, INK, Anchor::Middle);
    let y_label = fit(&y.label, bottom - top + 20.0, 13.0);
    let middle = ((top + bottom) / 2.0).max(text_width(&y_label, 13.0) / 2.0);
    f.shapes.push(Shape::Text {
        at: [14.0, middle],
        text: y_label,
        size: 13.0,
        colour: INK,
        anchor: Anchor::Middle,
        bold: false,
        upright: true,
    });
    area
}

/// Round numbers from one end of a range to the other.
pub fn ticks(from: f64, to: f64, about: usize) -> Vec<f64> {
    if to <= from {
        return vec![from];
    }
    let rough = (to - from) / about as f64;
    let size = 10f64.powf(rough.log10().floor());
    let step =
        [1.0, 2.0, 5.0, 10.0].map(|m| m * size).into_iter().find(|s| *s >= rough * 0.999).unwrap_or(rough);
    let first = (from / step - 1e-9).ceil() as i64;
    let last = (to / step + 1e-9).floor() as i64;
    let digits = (1.0 - step.log10()).max(0.0) as i32;
    let round = 10f64.powi(digits);
    (first..=last).map(|i| (i as f64 * step * round).round() / round + 0.0).collect()
}

/// 1851 as 1,851, and 0.30000000000000004 as 0.3.
pub fn comma(n: f64) -> String {
    let whole = n.abs().trunc();
    let mut digits = format!("{whole}");
    for i in (1..digits.len()).rev().filter(|i| (digits.len() - i).is_multiple_of(3)).collect::<Vec<_>>() {
        digits.insert(i, ',');
    }
    let rest = format!("{:.4}", n.abs() - whole);
    let rest = rest.trim_start_matches('0').trim_end_matches('0').trim_end_matches('.');
    if rest.starts_with('1') {
        return comma(n.signum() * (whole + 1.0));
    }
    format!("{}{digits}{rest}", if n < 0.0 { "-" } else { "" })
}

/// A whole number, written for people.
pub fn count(n: usize) -> String {
    comma(n as f64)
}

/// Text cut short to fit a width.
pub(crate) fn fit(text: &str, width: f32, size: f32) -> String {
    // Widths are sums, which can come out a hair wider than the space made for them.
    if text_width(text, size) <= width + 0.01 {
        return text.into();
    }
    let mut kept = text.to_string();
    while !kept.is_empty() && text_width(&kept, size) + text_width("…", size) > width {
        kept.pop();
    }
    if kept.is_empty() { kept } else { kept.trim_end().to_string() + "…" }
}

// ---- marks and legends

/// Each group has its own shape as well as its own colour.
fn marker(f: &mut Figure, [x, y]: Point, radius: f32, group: Option<usize>, colour: Colour) {
    let (corners, turn) = match group {
        Some(1) => (4, 45.0),
        Some(2) => (3, -90.0),
        Some(3) => (4, 0.0),
        Some(4) => (3, 90.0),
        Some(5) => (5, -90.0),
        Some(6) => (6, 0.0),
        _ => return f.shapes.push(Shape::Dot { at: [x, y], radius, colour }),
    };
    let reach = radius * if corners == 3 { 1.35 } else { 1.2 };
    let corner = |i: usize| {
        let angle = (turn + 360.0 * i as f32 / corners as f32).to_radians();
        [x + reach * angle.cos(), y + reach * angle.sin()]
    };
    f.shapes.push(Shape::Polygon { points: (0..corners).map(corner).collect(), colour });
}

/// A row of names, wrapped if it has to be. Returns how far down the page it reached.
pub(crate) fn legend(
    f: &mut Figure,
    entries: &[(Option<usize>, Colour, String)],
    marks: bool,
    ink: Colour,
) -> f32 {
    let (mut x, mut y) = (12.0, 16.0);
    for (group, colour, name) in entries {
        let name = fit(name, f.width - 40.0, SMALL);
        let wide = 16.0 + text_width(&name, SMALL) + 14.0;
        if x + wide > f.width && x > 12.0 {
            (x, y) = (12.0, y + 18.0);
        }
        if marks {
            marker(f, [x + 5.0, y - 4.0], 4.5, *group, *colour)
        } else {
            f.bar([x, y - 9.0, x + 10.0, y + 1.0], *colour)
        }
        f.text([x + 16.0, y], &name, SMALL, ink, Anchor::Start);
        x += wide;
    }
    if entries.is_empty() { 10.0 } else { y + 12.0 }
}

/// Legend entries for groups, with everything past the eighth as one.
pub(crate) fn group_entries(names: &[String]) -> Vec<(Option<usize>, Colour, String)> {
    let mut entries: Vec<_> =
        names.iter().take(GROUPS.len()).enumerate().map(|(g, n)| (Some(g), GROUPS[g], n.clone())).collect();
    if names.len() > GROUPS.len() {
        entries.push((None, OTHER, format!("{} others", names.len() - GROUPS.len())));
    }
    entries
}

fn span(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| (low.min(v), high.max(v)))
}

// ---- histogram

pub struct Bar {
    pub from: f64,
    pub to: f64,
    pub height: f64,
    pub series: usize,
}

pub struct Histogram {
    pub x_label: String,
    pub y_label: String,
    pub bars: Vec<Bar>,
    /// Names of up to four classes, in order.
    pub series: Vec<String>,
    pub log: bool,
}

impl Plot for Histogram {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let entries: Vec<_> = self.series.iter().zip(STEPS).map(|(n, c)| (None, c, n.clone())).collect();
        let top = legend(&mut f, &entries, false, INK);
        // On a log scale a bar of one still needs some height.
        let scale = |h: f64| {
            if !self.log {
                h
            } else if h < 1.0 {
                0.0
            } else {
                h.log10() + 0.2
            }
        };
        let tallest = self.bars.iter().map(|b| b.height).fold(1.0, f64::max);
        let mut y = Axis::numbers(0.0, scale(tallest) * 1.04, &self.y_label, 5);
        if self.log {
            y.marks =
                (0..=tallest.log10() as i32).map(|p| (scale(10f64.powi(p)), comma(10f64.powi(p)))).collect();
            y.label += " (log scale)";
        }
        let end = self.bars.last().map_or(1.0, |b| b.to);
        let area = axes(&mut f, top, &Axis::numbers(0.0, end, &self.x_label, 8), &y);
        for b in self.bars.iter().filter(|b| b.height > 0.0) {
            let [x0, y0] = area.at(b.from, scale(b.height));
            let [x1, _] = area.at(b.to, 0.0);
            let gap = ((x1 - x0) * 0.15).min(2.0);
            f.bar([x0 + gap / 2.0, y0, x1 - gap / 2.0, area.bottom], STEPS[b.series]);
            let genomes = if b.to - b.from <= 1.0 {
                comma(b.to)
            } else {
                format!("{}–{}", comma(b.from.floor() + 1.0), comma(b.to.floor()))
            };
            let what = &self.series[b.series];
            f.hover.push((
                [x0, area.top, x1, area.bottom],
                format!("{} families in {genomes} genomes ({what})", comma(b.height)),
            ));
        }
        f
    }
}

// ---- scree plot

/// How much each axis of an ordination holds, largest first.
pub struct Scree {
    pub y_label: String,
    /// Percentages.
    pub shares: Vec<f64>,
}

impl Plot for Scree {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let n = self.shares.len();
        let most = self.shares.iter().copied().fold(1e-9, f64::max);
        let marks = (1..=n).map(|a| (a as f64, a.to_string())).collect();
        let x = Axis { from: 0.4, to: n as f64 + 0.6, marks, label: "Axis".into() };
        let area = axes(&mut f, 10.0, &x, &Axis::numbers(0.0, most * 1.04, &self.y_label, 5));
        let mut running = 0.0;
        for (i, share) in self.shares.iter().enumerate() {
            running += share;
            let [x0, y0] = area.at(i as f64 + 0.6, *share);
            let [x1, _] = area.at(i as f64 + 1.4, 0.0);
            f.bar([x0, y0, x1, area.bottom], GROUPS[0]);
            f.hover.push((
                [x0, area.top, x1, area.bottom],
                format!("Axis {}: {share:.1}%\nAxes 1 to {}: {running:.1}%", i + 1, i + 1),
            ));
        }
        f
    }
}

// ---- curves

pub struct Curve {
    pub name: String,
    pub points: Vec<[f64; 2]>,
    /// The low and high edge of a shaded band at each point. Empty for none.
    pub band: Vec<[f64; 2]>,
}

pub struct Curves {
    pub x_label: String,
    pub y_label: String,
    pub curves: Vec<Curve>,
}

impl Plot for Curves {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let entries: Vec<_> = self
            .curves
            .iter()
            .enumerate()
            .map(|(i, c)| (Some(i), group_colour(Some(i)), c.name.clone()))
            .collect();
        let top = legend(&mut f, &entries, false, INK);
        let (x0, x1) = span(self.curves.iter().flat_map(|c| c.points.iter().map(|p| p[0])));
        let highest = self
            .curves
            .iter()
            .flat_map(|c| c.points.iter().map(|p| p[1]).chain(c.band.iter().map(|b| b[1])))
            .fold(0.0, f64::max);
        let area = axes(
            &mut f,
            top,
            &Axis::numbers(x0, x1, &self.x_label, 8),
            &Axis::numbers(0.0, highest * 1.04, &self.y_label, 5),
        );
        for (i, c) in self.curves.iter().enumerate() {
            let colour = group_colour(Some(i));
            if !c.band.is_empty() {
                let edge =
                    |e: usize| c.points.iter().zip(&c.band).map(|(p, b)| area.at(p[0], b[e])).collect();
                f.shapes.push(Shape::Band { top: edge(1), bottom: edge(0), colour });
            }
            f.line(c.points.iter().map(|p| area.at(p[0], p[1])).collect(), 2.0, colour);
        }
        // One tip for each position along the axis, naming every curve.
        let step = (area.right - area.left) / (self.curves[0].points.len().max(2) - 1) as f32;
        for (i, p) in self.curves[0].points.iter().enumerate() {
            let [x, _] = area.at(p[0], 0.0);
            let values: Vec<String> =
                self.curves.iter().map(|c| format!("{} {}", c.name, comma(c.points[i][1].round()))).collect();
            f.hover.push((
                [x - step / 2.0, area.top, x + step / 2.0, area.bottom],
                format!("{} {}\n{}", comma(p[0]), self.x_label.to_lowercase(), values.join("\n")),
            ));
        }
        f
    }
}

// ---- scatter

#[derive(Clone, Debug, Default, PartialEq)]
pub enum Across {
    #[default]
    Numbers,
    /// The same scale both ways, so distances on the page are true.
    SameAsUp,
    /// One named column for each group.
    Groups,
}

#[derive(Default)]
pub struct Scatter {
    pub x_label: String,
    pub y_label: String,
    pub points: Vec<[f64; 2]>,
    /// What each point is, for hovering.
    pub names: Vec<String>,
    pub groups: Option<Groups>,
    pub across: Across,
    /// How many things each point stands for. Empty when it is always one.
    pub counts: Vec<usize>,
}

impl Plot for Scatter {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let named = self.groups.as_ref().filter(|_| self.across != Across::Groups);
        let entries = named.map_or(vec![], |g| group_entries(&g.names));
        let mut top = legend(&mut f, &entries, true, INK);
        if self.counts.iter().any(|&c| c > 1) {
            f.text([12.0, top + 6.0], "Larger marks stand for more of them", SMALL, MUTED, Anchor::Start);
            top += 16.0;
        }
        let (x0, x1) = span(self.points.iter().map(|p| p[0]));
        let (y0, y1) = span(self.points.iter().map(|p| p[1]));
        let mut y = Axis::padded(y0, y1, &self.y_label, 5);
        let mut x = Axis::padded(x0, x1, &self.x_label, 7);
        if self.across == Across::SameAsUp {
            // Widen whichever axis has room to spare.
            let ratio = ((width - 70.0) / (height - top - 42.0)) as f64;
            let (wide, tall) = (x.to - x.from, y.to - y.from);
            let extra = |a: &Axis, to: f64, label: &str, n| {
                Axis::numbers((a.from + a.to - to) / 2.0, (a.from + a.to + to) / 2.0, label, n)
            };
            if wide < tall * ratio {
                x = extra(&x, tall * ratio, &self.x_label, 7)
            } else {
                y = extra(&y, wide / ratio, &self.y_label, 5)
            }
        }
        if let (Across::Groups, Some(g)) = (&self.across, &self.groups) {
            let marks = g
                .names
                .iter()
                .enumerate()
                .map(|(i, n)| (i as f64 + 0.5, fit(n, width / g.names.len() as f32 - 10.0, SMALL)));
            x = Axis { from: 0.0, to: g.names.len() as f64, marks: marks.collect(), label: String::new() };
        }
        let area = axes(&mut f, top, &x, &y);
        // Large marks first, so small ones stay visible on top of them.
        let mut order: Vec<usize> = (0..self.points.len()).collect();
        let count = |i: usize| self.counts.get(i).copied().unwrap_or(1);
        order.sort_by_key(|&i| std::cmp::Reverse(count(i)));
        let base = if self.points.len() > 2000 { 2.5 } else { 4.0 };
        for i in order {
            let at = area.at(self.points[i][0], self.points[i][1]);
            let group = self.groups.as_ref().and_then(|g| g.of[i]);
            let colour = if self.groups.is_some() { group_colour(group) } else { GROUPS[0] };
            let radius = (base * (count(i) as f32).powf(0.35)).min(18.0);
            marker(&mut f, at, radius + 1.2, group, [255; 3]);
            marker(&mut f, at, radius, group, colour);
            let reach = radius.max(5.0);
            let name = match (&self.groups, group) {
                (Some(g), Some(k)) => format!("{}\n{}", self.names[i], g.names[k]),
                _ => self.names[i].clone(),
            };
            f.hover.push(([at[0] - reach, at[1] - reach, at[0] + reach, at[1] + reach], name));
        }
        f
    }
}

// ---- ranking

pub struct Ranked {
    pub name: String,
    pub value: f64,
    pub detail: String,
}

pub struct Ranking {
    pub label: String,
    pub rows: Vec<Ranked>,
}

impl Plot for Ranking {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        // Only as many rows as there is room to label.
        let rows = &self.rows[..self.rows.len().min(((height - 52.0) / 15.0).max(1.0) as usize)];
        let names: Vec<String> = rows
            .iter()
            .map(|r| if r.detail.is_empty() { r.name.clone() } else { format!("{} · {}", r.name, r.detail) })
            .collect();
        let widest = names.iter().map(|n| text_width(n, SMALL)).fold(0.0, f32::max).min(width * 0.45);
        let (left, right, top, bottom) = (widest + 16.0, width - 20.0, 8.0, height - 42.0);
        let most = rows.iter().map(|r| r.value).fold(1e-9, f64::max);
        let x = |v: f64| left + (v / (most * 1.02)) as f32 * (right - left);
        for t in ticks(0.0, most * 1.02, 5) {
            f.line(vec![[x(t), top], [x(t), bottom]], 1.0, GRID);
            f.text([x(t), bottom + 16.0], &comma(t), SMALL, MUTED, Anchor::Middle);
        }
        let each = (bottom - top) / rows.len().max(1) as f32;
        let thick = (each * 0.7).min(18.0);
        for (i, (r, name)) in rows.iter().zip(&names).enumerate() {
            let middle = top + (i as f32 + 0.5) * each;
            f.bar([left, middle - thick / 2.0, x(r.value.max(0.0)), middle + thick / 2.0], GROUPS[0]);
            f.text([left - 8.0, middle + 4.0], &fit(name, widest, SMALL), SMALL, INK, Anchor::End);
            f.hover.push((
                [0.0, middle - each / 2.0, width, middle + each / 2.0],
                format!("{name}\n{:.5}", r.value),
            ));
        }
        let label = fit(&self.label, width - 10.0, 13.0);
        let half = text_width(&label, 13.0) / 2.0;
        f.text(
            [((left + right) / 2.0).min(width - half - 4.0), height - 7.0],
            &label,
            13.0,
            INK,
            Anchor::Middle,
        );
        f
    }
}

// ---- grid

/// A table drawn as shaded cells: the darker the cell, the larger its share.
pub struct Grid {
    /// What the rows are, and what the columns are.
    pub down: String,
    pub across: String,
    pub rows: Vec<String>,
    pub columns: Vec<String>,
    /// For each row, each cell's share from 0 to 1 and what to write in it.
    pub cells: Vec<Vec<(f64, String)>>,
}

impl Plot for Grid {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let (pale, dark) = ([238.0, 244.0, 252.0], DEEP.map(f32::from));
        // Only as many rows as there is room to label.
        let rows = &self.rows[..self.rows.len().min(((height - 60.0) / 15.0).max(1.0) as usize)];
        let widest = rows.iter().map(|n| text_width(n, SMALL)).fold(0.0, f32::max).min(width * 0.4);
        let (left, right, top, bottom) = (30.0 + widest + 8.0, width - 8.0, 44.0, height - 8.0);
        let wide = (right - left) / self.columns.len().max(1) as f32;
        let tall = ((bottom - top) / rows.len().max(1) as f32).min(64.0);
        f.text(
            [(left + right) / 2.0, 15.0],
            &fit(&self.across, right - left, 13.0),
            13.0,
            INK,
            Anchor::Middle,
        );
        let down = fit(&self.down, height - 8.0, 13.0);
        let half = text_width(&down, 13.0) / 2.0 + 2.0;
        let middle = (top + tall * rows.len() as f32 / 2.0).clamp(half, (height - half).max(half));
        f.shapes.push(Shape::Text {
            at: [14.0, middle],
            text: down,
            size: 13.0,
            colour: INK,
            anchor: Anchor::Middle,
            bold: false,
            upright: true,
        });
        for (c, name) in self.columns.iter().enumerate() {
            let x = left + (c as f32 + 0.5) * wide;
            f.text([x, 36.0], &fit(name, wide - 6.0, SMALL), SMALL, MUTED, Anchor::Middle);
        }
        for (r, name) in rows.iter().enumerate() {
            let y = top + r as f32 * tall;
            f.text([left - 8.0, y + tall / 2.0 + 4.0], &fit(name, widest, SMALL), SMALL, INK, Anchor::End);
            for (c, (share, text)) in self.cells[r].iter().enumerate() {
                let x = left + c as f32 * wide;
                let share = share.clamp(0.0, 1.0) as f32;
                let colour = [0, 1, 2].map(|i| (pale[i] + (dark[i] - pale[i]) * share) as u8);
                f.bar([x + 1.0, y + 1.0, x + wide - 1.0, y + tall - 1.0], colour);
                let ink = if share > 0.5 { [255; 3] } else { INK };
                if tall >= 14.0 {
                    let text = fit(text, wide - 6.0, SMALL);
                    f.text([x + wide / 2.0, y + tall / 2.0 + 4.0], &text, SMALL, ink, Anchor::Middle);
                }
                f.hover.push(([x, y, x + wide, y + tall], format!("{name}\n{}: {text}", self.columns[c])));
            }
        }
        f
    }
}

// ---- heat map

/// Who has which families, with the families in named blocks and the genomes in the order of a tree.
pub struct Heat {
    /// Drawn down the left side. Its tips are in the order of the rows.
    pub tree: Option<Tree>,
    pub genomes: Vec<String>,
    /// Each block's name and how many columns it has, from the left.
    pub groups: Vec<(String, usize)>,
    /// One row per genome, one column per family.
    pub cells: BitMatrix,
    /// Every block is a pair of families: two colours take turns, and the names are left to hovering.
    pub pairs: bool,
    /// A group for each genome, marked beside the picture in the colour of the block with that number.
    pub marks: Option<Vec<Option<usize>>>,
}

impl Plot for Heat {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let names: Vec<String> =
            self.groups.iter().map(|(name, n)| format!("{name} ({})", count(*n))).collect();
        let names = if self.pairs {
            vec!["The first family of each pair".to_string(), "The second".to_string()]
        } else {
            names
        };
        let top = legend(&mut f, &group_entries(&names), false, INK) + 4.0;
        let (bottom, right) = (height - 22.0, width - 8.0);
        let mut left = if self.tree.is_some() { 8.0 + (width * 0.22).min(240.0) + 8.0 } else { 8.0 };
        let (rows, columns) = (self.cells.rows().max(1), self.cells.cols().max(1));
        let row = (bottom - top) / rows as f32;
        let tree_ends = left;
        if let Some(marks) = &self.marks {
            for (r, mark) in marks.iter().enumerate().filter_map(|(r, m)| m.map(|m| (r, m))) {
                let y = top + r as f32 * row;
                f.bar([left, y, left + 10.0, y + row.max(1.0)], group_colour(Some(mark)));
            }
            left += 14.0;
        }
        if let Some(tree) = &self.tree {
            let place = layout(tree);
            branches(
                &mut f,
                tree,
                &place,
                |[d, r]| [8.0 + d * (tree_ends - 20.0), top + (r + 0.5) * row],
                1.0,
                INK,
            );
        }
        // Which block each column is in.
        let block: Vec<usize> = self.groups.iter().enumerate().flat_map(|(g, (_, n))| vec![g; *n]).collect();
        let high = rows.min((bottom - top) as usize).max(1);
        let split = |i: usize, parts: usize, of: usize| {
            (i * of / parts, ((i + 1) * of / parts).max(i * of / parts + 1))
        };
        // The columns from one to another as a picture between two places across the figure.
        let mut picture = |from: usize, to: usize, x0: f32, x1: f32, ink: &dyn Fn(usize) -> [u8; 3]| {
            let wide = (to - from).min((x1 - x0) as usize).max(1);
            let mut colours = Vec::with_capacity(wide * high);
            for y in 0..high {
                let (r0, r1) = split(y, high, rows);
                for x in 0..wide {
                    let (c0, c1) = split(x, wide, to - from);
                    let present: usize =
                        (r0..r1).map(|r| self.cells.count_between(r, from + c0, from + c1)).sum();
                    let share = present as f32 / ((r1 - r0) * (c1 - c0)) as f32;
                    let ink = ink(from + c0);
                    colours.push([0, 1, 2].map(|i| (238.0 + (ink[i] as f32 - 238.0) * share).round() as u8));
                }
            }
            let pixels = std::sync::Arc::new(crate::figure::Pixels { width: wide, height: high, colours });
            f.shapes.push(Shape::Image { at: [x0, top], size: [x1 - x0, bottom - top], pixels });
        };
        if self.pairs {
            // Each pair apart from the next, its two families side by side in two colours.
            let each = (right - left) / self.groups.len().max(1) as f32;
            let gap = (each * 0.25).min(8.0);
            for b in 0..self.groups.len() {
                let x0 = left + b as f32 * each;
                picture(2 * b, 2 * b + 2, x0, x0 + each - gap, &|c| group_colour(Some(c % 2)));
            }
            for (b, (name, _)) in self.groups.iter().enumerate() {
                let x0 = left + b as f32 * each;
                f.hover.push(([x0, top, x0 + each, bottom], name.clone()));
            }
        } else {
            picture(0, columns, left, right, &|c| group_colour(Some(block[c])));
        }
        let reach = if self.pairs { left } else { width };
        for (r, name) in self.genomes.iter().enumerate() {
            let y = top + r as f32 * row;
            f.hover.push(([0.0, y, reach, y + row], name.clone()));
        }
        let note = if self.pairs {
            format!(
                "{} genomes down; {} pairs across, strongest first, each pair two columns",
                count(rows),
                count(self.groups.len())
            )
        } else {
            format!("{} genomes down, {} families across", count(rows), count(columns))
        };
        f.text(
            [(left + right) / 2.0, height - 7.0],
            &fit(&note, right - left, SMALL),
            SMALL,
            MUTED,
            Anchor::Middle,
        );
        f
    }
}

// ---- trees

/// Group names, and which group each genome is in.
pub type GroupOf = (Vec<String>, HashMap<String, Option<usize>>);

/// One tree, or two facing each other with a line between each genome's two places.
pub struct Trees {
    pub left: (String, Tree),
    pub right: Option<(String, Tree)>,
    pub groups: Option<GroupOf>,
}

/// Where every node of a tree goes: how far from the root as a share of the deepest tip, and which row.
pub fn layout(tree: &Tree) -> Vec<[f32; 2]> {
    let lengths = tree.has_lengths();
    let mut place = vec![[0.0f32; 2]; tree.nodes.len()];
    for n in 1..tree.nodes.len() {
        let length = if lengths { tree.nodes[n].length.unwrap_or(0.0).max(0.0) as f32 } else { 1.0 };
        place[n][0] = place[tree.nodes[n].parent.expect("only the root has no parent")][0] + length;
    }
    let deepest = place.iter().map(|p| p[0]).fold(f32::MIN_POSITIVE, f32::max);
    let mut row = 0.0;
    for (n, p) in place.iter_mut().enumerate() {
        p[0] /= deepest;
        if tree.is_tip(n) {
            p[1] = row;
            row += 1.0;
        }
    }
    for n in (0..tree.nodes.len()).rev().filter(|&n| !tree.is_tip(n)) {
        let kids = &tree.nodes[n].children;
        place[n][1] = kids.iter().map(|&c| place[c][1]).sum::<f32>() / kids.len() as f32;
    }
    place
}

/// Draws the branches. `at` turns a place in the layout into a place on the page.
pub fn branches(
    f: &mut Figure,
    tree: &Tree,
    place: &[[f32; 2]],
    at: impl Fn([f32; 2]) -> Point,
    width: f32,
    colour: Colour,
) {
    for n in 1..tree.nodes.len() {
        let parent = place[tree.nodes[n].parent.expect("only the root has no parent")];
        f.line(vec![at(parent), at([parent[0], place[n][1]]), at(place[n])], width, colour);
    }
}

impl Plot for Trees {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let entries = self.groups.as_ref().map_or(vec![], |(names, _)| group_entries(names));
        let top = legend(&mut f, &entries, false, INK) + 14.0;
        let bottom = height - 22.0;
        let colour = |name: &str| {
            self.groups.as_ref().map_or(MUTED, |(_, of)| group_colour(of.get(name).copied().flatten()))
        };
        let sides: Vec<&(String, Tree)> = std::iter::once(&self.left).chain(&self.right).collect();
        let most = sides.iter().map(|(_, t)| t.tips().count()).max().unwrap_or(1) as f32;
        let row = (bottom - top) / most;
        let size = row.min(11.0);
        let names = size >= 6.5;
        let widest =
            sides.iter().flat_map(|(_, t)| t.tip_names()).map(|n| text_width(n, size)).fold(0.0, f32::max);
        let room = if names { widest.min(width * 0.2) + 6.0 } else { 6.0 };
        let share = if self.right.is_some() { (width - 2.0 * room) * 0.4 } else { width - room - 16.0 };
        let mut rows: Vec<HashMap<&str, f32>> = vec![];
        for (side, (title, tree)) in sides.iter().enumerate() {
            let place = layout(tree);
            let facing = side == 1;
            let across = |depth: f32| if facing { width - 8.0 - depth * share } else { 8.0 + depth * share };
            let down = |r: f32| top + (r + 0.5) * row;
            branches(&mut f, tree, &place, |[d, r]| [across(d), down(r)], 1.0, INK);
            let mut firm = false;
            for n in (1..tree.nodes.len()).filter(|&n| !tree.is_tip(n)) {
                if tree.nodes[n].name.parse::<f32>().is_ok_and(|s| s >= 70.0)
                    && title.starts_with("Gene content")
                {
                    firm = true;
                    f.shapes.push(Shape::Dot {
                        at: [across(place[n][0]), down(place[n][1])],
                        radius: 2.2,
                        colour: INK,
                    });
                }
            }
            let (edge, anchor) = if facing { (width - 8.0, Anchor::End) } else { (8.0, Anchor::Start) };
            f.text([edge, top - 6.0], &fit(title, width * 0.45, 13.0), 13.0, INK, anchor);
            if firm {
                f.text(
                    [edge, height - 6.0],
                    &fit("• at least 70% bootstrap support", width * 0.48, 11.0),
                    11.0,
                    MUTED,
                    anchor,
                );
            }
            let end = across(1.0) + if facing { -4.0 } else { 4.0 };
            for t in tree.tips() {
                let (name, y) = (tree.nodes[t].name.as_str(), down(place[t][1]));
                f.shapes.push(Shape::Dot {
                    at: [across(place[t][0]), y],
                    radius: (row * 0.3).clamp(1.0, 3.0),
                    colour: colour(name),
                });
                if names {
                    let anchor = if facing { Anchor::End } else { Anchor::Start };
                    f.text([end, y + size * 0.35], &fit(name, room - 6.0, size), size, INK, anchor);
                }
                f.hover.push((
                    [across(0.0).min(end), y - row / 2.0, across(0.0).max(end), y + row / 2.0],
                    name.into(),
                ));
            }
            rows.push(tree.tips().map(|t| (tree.nodes[t].name.as_str(), down(place[t][1]))).collect());
        }
        if let [left, right] = &rows[..] {
            let (from, to) = (8.0 + share + room, width - 8.0 - share - room);
            let mut pairs: Vec<_> =
                left.iter().filter_map(|(name, y)| right.get(name).map(|z| (*name, *y, *z))).collect();
            pairs.sort_by(|a, b| a.1.total_cmp(&b.1));
            for (name, y, z) in pairs {
                f.line(vec![[from, y], [to, z]], 1.2, colour(name));
            }
        }
        f
    }
}

// ---- networks

/// One family, or several with one pattern, in a network.
pub struct NetNode {
    pub name: String,
    /// What else to say when the pointer is on it.
    pub detail: String,
    pub cluster: Option<usize>,
}

/// Families joined by lines where they attract (`true`) or avoid each other.
pub struct Network {
    pub nodes: Vec<NetNode>,
    pub edges: Vec<(usize, usize, bool)>,
    pub clusters: Vec<String>,
    /// Where each node goes, as shares of the width and height.
    places: Vec<[f32; 2]>,
}

pub const ATTRACTS: Colour = [120, 150, 190];
pub const AVOIDS: Colour = [225, 120, 50];

impl Network {
    /// Places families that attract each other close together (Fruchterman & Reingold 1991).
    pub fn new(
        nodes: Vec<NetNode>,
        edges: Vec<(usize, usize, bool)>,
        clusters: Vec<String>,
        seed: u64,
    ) -> Self {
        let n = nodes.len();
        let mut rng = crate::analysis::random::Random::new(seed);
        let mut unit = || (rng.bits() >> 11) as f32 / (1u64 << 53) as f32;
        let mut at: Vec<[f32; 2]> = (0..n).map(|_| [unit(), unit()]).collect();
        let ideal = (1.0 / n.max(1) as f32).sqrt();
        const ROUNDS: usize = 200;
        for round in 0..ROUNDS {
            let mut push = vec![[0.0f32; 2]; n];
            for a in 0..n {
                for b in a + 1..n {
                    let (dx, dy) = (at[a][0] - at[b][0], at[a][1] - at[b][1]);
                    let far = (dx * dx + dy * dy).max(1e-6);
                    let by = ideal * ideal / far;
                    push[a] = [push[a][0] + dx * by, push[a][1] + dy * by];
                    push[b] = [push[b][0] - dx * by, push[b][1] - dy * by];
                }
                // A pull to the middle keeps separate clusters in the picture.
                push[a] = [
                    push[a][0] - (at[a][0] - 0.5) * 2.5 * ideal,
                    push[a][1] - (at[a][1] - 0.5) * 2.5 * ideal,
                ];
            }
            // Attraction pulls families together; with none to show, the lines there are do.
            let all_pull = !edges.iter().any(|e| e.2);
            for &(a, b, _) in edges.iter().filter(|e| (e.2 || all_pull) && e.0 != e.1) {
                let (dx, dy) = (at[a][0] - at[b][0], at[a][1] - at[b][1]);
                let by = (dx * dx + dy * dy).sqrt() / ideal;
                push[a] = [push[a][0] - dx * by, push[a][1] - dy * by];
                push[b] = [push[b][0] + dx * by, push[b][1] + dy * by];
            }
            let most = 0.1 * (1.0 - round as f32 / ROUNDS as f32);
            for (place, push) in at.iter_mut().zip(&push) {
                let long = (push[0] * push[0] + push[1] * push[1]).sqrt().max(1e-9);
                let step = long.min(most) / long;
                *place = [place[0] + push[0] * step, place[1] + push[1] * step];
            }
        }
        // Fill the picture.
        for axis in 0..2 {
            let (low, high) = span(at.iter().map(|p| f64::from(p[axis])));
            let wide = ((high - low) as f32).max(1e-6);
            at.iter_mut().for_each(|p| p[axis] = if n > 1 { (p[axis] - low as f32) / wide } else { 0.5 });
        }
        Self { nodes, edges, clusters, places: at }
    }

    /// The network for Cytoscape, Gephi and others (GraphML).
    pub fn graphml(&self) -> String {
        let safe = |t: &str| {
            t.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
        };
        let mut out = String::from(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<graphml xmlns=\"http://graphml.graphdrawing.org/xmlns\">\n<key id=\"name\" for=\"node\" attr.name=\"name\" attr.type=\"string\"/>\n<key id=\"detail\" for=\"node\" attr.name=\"detail\" attr.type=\"string\"/>\n<key id=\"cluster\" for=\"node\" attr.name=\"cluster\" attr.type=\"string\"/>\n<key id=\"kind\" for=\"edge\" attr.name=\"kind\" attr.type=\"string\"/>\n<graph edgedefault=\"undirected\">\n",
        );
        for (i, node) in self.nodes.iter().enumerate() {
            let cluster = node.cluster.map_or("", |c| self.clusters[c].as_str());
            out += &format!(
                "<node id=\"n{i}\"><data key=\"name\">{}</data><data key=\"detail\">{}</data><data key=\"cluster\">{}</data></node>\n",
                safe(&node.name),
                safe(&node.detail),
                safe(cluster)
            );
        }
        for (a, b, attract) in &self.edges {
            let kind = if *attract { "attract" } else { "avoid" };
            out +=
                &format!("<edge source=\"n{a}\" target=\"n{b}\"><data key=\"kind\">{kind}</data></edge>\n");
        }
        out + "</graph>\n</graphml>\n"
    }
}

impl Plot for Network {
    fn draw(&self, width: f32, height: f32) -> Figure {
        let mut f = Figure::new(width, height);
        let top = legend(&mut f, &group_entries(&self.clusters), false, INK) + 10.0;
        let (left, right, bottom) = (16.0, width - 16.0, height - 30.0);
        let at = |n: usize| {
            [left + self.places[n][0] * (right - left), top + self.places[n][1] * (bottom - top).max(1.0)]
        };
        // Avoidance under attraction, and both under the families.
        for &(a, b, attract) in self.edges.iter().filter(|e| !e.2).chain(self.edges.iter().filter(|e| e.2)) {
            if a != b {
                f.line(
                    vec![at(a), at(b)],
                    if attract { 1.4 } else { 0.9 },
                    if attract { ATTRACTS } else { AVOIDS },
                );
            }
        }
        let mut lines = vec![0usize; self.nodes.len()];
        self.edges.iter().for_each(|&(a, b, _)| {
            lines[a] += 1;
            lines[b] += usize::from(a != b);
        });
        let radius =
            |n: usize| if self.nodes.len() > 400 { 2.5 } else { 3.5 + (lines[n] as f32).sqrt().min(4.0) };
        for (n, node) in self.nodes.iter().enumerate() {
            let ([x, y], r) = (at(n), radius(n));
            f.shapes.push(Shape::Dot {
                at: [x, y],
                radius: r,
                colour: node.cluster.map_or(OTHER, |c| group_colour(Some(c))),
            });
            let reach = r.max(6.0);
            let detail = if node.detail.is_empty() { String::new() } else { format!("\n{}", node.detail) };
            f.hover.push(([x - reach, y - reach, x + reach, y + reach], format!("{}{detail}", node.name)));
            // Names, where there are few enough to read and room beside the dot.
            let short = node.name.split(" (+").next().unwrap_or(&node.name);
            let long = text_width(short, SMALL);
            if self.nodes.len() <= 40 && x + r + 4.0 + long <= width - 2.0 {
                f.text([x + r + 4.0, (y + 4.0).min(height - 2.0)], short, SMALL, INK, Anchor::Start);
            }
        }
        let attract = self.edges.iter().filter(|e| e.2).count();
        let note = format!(
            "{} families; {} blue lines join families that attract, {} orange lines families that avoid each other",
            count(self.nodes.len()),
            count(attract),
            count(self.edges.len() - attract)
        );
        f.text([width / 2.0, height - 7.0], &fit(&note, width - 16.0, SMALL), SMALL, MUTED, Anchor::Middle);
        f
    }
}
