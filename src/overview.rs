//! The backbone beside who has which genes.
use crate::{
    data::{BitMatrix, Pangenome},
    figure::{Anchor, Colour, Figure, Pixels, Shape, text_width},
    plot::{self, GROUPS, INK, MUTED, OTHER, branches, count, fit, group_entries, layout, legend},
    tree::Tree,
};
use std::{cmp::Reverse, collections::HashMap, sync::Arc};

/// Which columns are in view, and what to show beside the genomes.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct View {
    /// The first column in view, and how many there are.
    pub first: f64,
    pub shown: f64,
    /// Genome information to show as a strip of colour.
    pub strip: String,
    /// Points out families with this in their name or description.
    pub find: String,
    /// Light on dark for the screen; dark on light for the page.
    pub dark: bool,
}

/// Genomes in the order of the backbone, and families from common to rare.
pub struct Overview {
    rows: Vec<usize>,
    columns: Vec<usize>,
    /// Presence with both of those orders applied.
    cells: BitMatrix,
    counts: Vec<usize>,
    tree: Option<(Tree, Vec<[f32; 2]>)>,
}

pub struct Cell {
    pub genome: usize,
    pub family: usize,
}

struct Theme {
    ink: Colour,
    line: Colour,
    absent: Colour,
    present: Colour,
    found: Colour,
}

/// CRAIC's dark canvas.
pub const DARK: Colour = [0x14, 0x18, 0x1d];
const ON_DARK: Theme = Theme {
    ink: [0xdf, 0xe6, 0xee],
    line: [0x8a, 0x97, 0xa6],
    absent: [0x22, 0x28, 0x31],
    present: [0xb4, 0xc3, 0xd4],
    found: [0xe7, 0x66, 0x24],
};
const ON_PAPER: Theme = Theme {
    ink: INK,
    line: MUTED,
    absent: [0xee, 0xf1, 0xf5],
    present: [0x3c, 0x4f, 0x65],
    found: GROUPS[1],
};
/// The group colours again, stepped to suit a dark background.
const GROUPS_ON_DARK: [Colour; 8] = [
    [0x33, 0x8c, 0xed],
    [0xe7, 0x66, 0x24],
    [0x00, 0xa8, 0x88],
    [0xd2, 0x8e, 0x05],
    [0xe2, 0x4d, 0x8b],
    [0x0a, 0xac, 0x23],
    [0x98, 0x87, 0xef],
    [0xeb, 0x62, 0x63],
];
const TRACK: f32 = 26.0;

impl Overview {
    pub fn new(data: &Pangenome) -> Self {
        let tree = data.tree.as_ref().map(|t| {
            let t = t.ladderized();
            let place = layout(&t);
            (t, place)
        });
        let index: HashMap<&str, usize> =
            data.genomes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
        let mut rows: Vec<usize> = tree.iter().flat_map(|(t, _)| t.tip_names()).map(|n| index[n]).collect();
        let mut placed = vec![false; data.genomes.len()];
        for &r in &rows {
            placed[r] = true;
        }
        rows.extend((0..data.genomes.len()).filter(|&g| !placed[g]));

        // Families found in equally many genomes sit next to others with the same pattern.
        let mut row_of = vec![0; rows.len()];
        for (row, &g) in rows.iter().enumerate() {
            row_of[g] = row;
        }
        let pattern = |family: usize| {
            let mut words = vec![0u64; rows.len().div_ceil(64)];
            for row in data.presence.ones(family).map(|g| row_of[g]) {
                words[row / 64] |= 1 << (63 - row % 64);
            }
            words
        };
        let counts = data.family_counts();
        let mut columns: Vec<usize> = (0..data.families.len()).collect();
        columns.sort_by_cached_key(|&f| (Reverse(counts[f]), Reverse(pattern(f))));
        let mut cells = BitMatrix::new(rows.len(), columns.len());
        for (column, &f) in columns.iter().enumerate() {
            for g in data.presence.ones(f) {
                cells.set(row_of[g], column);
            }
        }
        let counts = columns.iter().map(|&f| counts[f]).collect();
        Self { rows, columns, cells, counts, tree }
    }

    /// From left to right.
    pub fn families(&self) -> &[usize] {
        &self.columns
    }

    /// How many families are in at least this share of genomes.
    pub fn at_least(&self, share: f64) -> usize {
        self.counts.partition_point(|&c| c as f64 >= share * self.rows.len() as f64 - 1e-9)
    }

    /// Columns whose family has this in its name or description.
    pub fn matches(&self, data: &Pangenome, text: &str) -> Vec<usize> {
        let text = text.trim().to_lowercase();
        if text.is_empty() {
            return vec![];
        }
        let says = |s: &str| s.to_lowercase().contains(&text);
        let hit =
            |f: usize| says(&data.families[f]) || data.family_info.columns.iter().any(|(_, v)| says(&v[f]));
        (0..self.columns.len()).filter(|&c| hit(self.columns[c])).collect()
    }

    /// Whole columns in view.
    fn window(&self, view: &View) -> (usize, usize) {
        let shown = (view.shown.round() as usize).clamp(1, self.columns.len());
        ((view.first.round() as usize).min(self.columns.len() - shown), shown)
    }

    /// Where the picture goes: left, top, right, bottom; and how wide the genome names are.
    fn place(&self, data: &Pangenome, view: &View, width: f32, height: f32) -> ([f32; 4], f32) {
        let groups = data.groups(&view.strip).ok();
        let entries = groups.as_ref().map_or(vec![], |g| group_entries(&g.names));
        let top = legend(&mut Figure::new(width, height), &entries, false, INK) + 16.0 + TRACK;
        let bottom = height - 4.0;
        let row = (bottom - top) / self.rows.len() as f32;
        let widest = || data.genomes.iter().map(|g| text_width(g, row.min(11.0))).fold(0.0, f32::max);
        let names = if row >= 7.0 { widest().min(width * 0.16) + 8.0 } else { 0.0 };
        let tree = if self.tree.is_some() { (width * 0.2).min(240.0) } else { 0.0 };
        let strip = if groups.is_some() { 16.0 } else { 0.0 };
        ([(8.0 + tree + names + strip).max(66.0), top, width - 8.0, bottom], names)
    }

    /// What is under a point on the page.
    pub fn cell_at(
        &self,
        data: &Pangenome,
        view: &View,
        [width, height]: [f32; 2],
        [x, y]: [f32; 2],
    ) -> Option<Cell> {
        let ([left, top, right, bottom], _) = self.place(data, view, width, height);
        if x < left || x >= right || y < top || y >= bottom {
            return None;
        }
        let (first, shown) = self.window(view);
        let column = first + ((x - left) / (right - left) * shown as f32) as usize;
        let row = ((y - top) / (bottom - top) * self.rows.len() as f32) as usize;
        Some(Cell {
            genome: self.rows[row.min(self.rows.len() - 1)],
            family: self.columns[column.min(self.columns.len() - 1)],
        })
    }

    /// Moves along with a pointer that has gone this far across the page.
    pub fn drag(&self, data: &Pangenome, view: &mut View, [width, height]: [f32; 2], by: f32) {
        let ([left, _, right, _], _) = self.place(data, view, width, height);
        view.first -= f64::from(by / (right - left)) * view.shown;
        self.stay_inside(view);
    }

    /// Zooms in on the family at `x`, or out if `by` is negative.
    pub fn zoom(&self, data: &Pangenome, view: &mut View, [width, height]: [f32; 2], x: f32, by: f64) {
        let ([left, _, right, _], _) = self.place(data, view, width, height);
        let share = f64::from((x - left) / (right - left)).clamp(0.0, 1.0);
        let under = view.first + share * view.shown;
        view.shown *= (-by).exp();
        self.stay_inside(view);
        view.first = under - share * view.shown;
        self.stay_inside(view);
    }

    fn stay_inside(&self, view: &mut View) {
        let all = self.columns.len() as f64;
        view.shown = view.shown.clamp(10.0f64.min(all), all);
        view.first = view.first.clamp(0.0, all - view.shown);
    }

    pub fn draw(&self, data: &Pangenome, view: &View, width: f32, height: f32) -> Figure {
        let theme = if view.dark { ON_DARK } else { ON_PAPER };
        let mut f = Figure::new(width, height);
        let ([left, top, right, bottom], names) = self.place(data, view, width, height);
        let (first, shown) = self.window(view);
        let row = (bottom - top) / self.rows.len() as f32;
        let middle = |r: f32| top + (r + 0.5) * row;

        if let Ok(groups) = data.groups(&view.strip) {
            let palette = if view.dark { GROUPS_ON_DARK } else { GROUPS };
            let colour = |g: Option<usize>| g.and_then(|g| palette.get(g)).copied().unwrap_or(OTHER);
            let mut entries = group_entries(&groups.names);
            for e in &mut entries {
                e.1 = colour(e.0);
            }
            legend(&mut f, &entries, false, theme.ink);
            for (r, &g) in self.rows.iter().enumerate() {
                let y = top + r as f32 * row;
                f.bar([left - 14.0, y, left - 4.0, y + row], colour(groups.of[g]));
            }
        }
        if let Some((tree, place)) = &self.tree {
            let wide = (width * 0.2).min(240.0);
            branches(
                &mut f,
                tree,
                place,
                |[depth, r]| [8.0 + depth * (wide - 4.0), middle(r)],
                1.0,
                theme.line,
            );
        }
        if names > 0.0 {
            let (size, strip) = (row.min(11.0), if data.groups(&view.strip).is_ok() { 16.0 } else { 0.0 });
            for (r, &g) in self.rows.iter().enumerate() {
                let name = fit(&data.genomes[g], names - 8.0, size);
                f.text(
                    [left - strip - 5.0, middle(r as f32) + size * 0.35],
                    &name,
                    size,
                    theme.ink,
                    Anchor::End,
                );
            }
        }

        // A track of how common each family is.
        let share = |c: usize| self.counts[c] as f32 / self.rows.len() as f32;
        let steps = shown.min((right - left) as usize).max(1);
        let column = |i: usize| first + i * shown / steps;
        let line: Vec<_> = (0..steps)
            .flat_map(|i| {
                let y = top - 3.0 - share(column(i)) * (TRACK - 5.0);
                [i, i + 1].map(|e| [left + (right - left) * e as f32 / steps as f32, y])
            })
            .collect();
        let floor = line.iter().map(|p| [p[0], top - 3.0]).collect();
        f.shapes.push(Shape::Band { top: line.clone(), bottom: floor, colour: theme.present });
        f.line(line, 1.5, theme.present);
        f.text([left - 6.0, top - 10.0], "Frequency", 11.0, theme.line, Anchor::End);
        let range = format!(
            "Families {}–{} of {}",
            count(first + 1),
            count(first + shown),
            count(self.columns.len())
        );
        f.text([right, top - TRACK - 5.0], &range, 11.0, theme.line, Anchor::End);

        f.shapes.push(self.picture(first, shown, [left, top, right, bottom], &theme));

        let marks = self.matches(data, &view.find);
        for c in marks.into_iter().filter(|c| (first..first + shown).contains(c)).take(500) {
            let x = left + (right - left) * ((c - first) as f32 + 0.5) / shown as f32;
            f.shapes.push(Shape::Polygon {
                points: vec![[x - 4.0, top - 7.0], [x + 4.0, top - 7.0], [x, top]],
                colour: theme.found,
            });
        }
        f
    }

    /// Presence as pixels. Where several families or genomes share a pixel, its shade is the share present.
    fn picture(
        &self,
        first: usize,
        shown: usize,
        [left, top, right, bottom]: [f32; 4],
        theme: &Theme,
    ) -> Shape {
        let (wide, high) =
            (shown.min((right - left) as usize).max(1), self.rows.len().min((bottom - top) as usize).max(1));
        let split = |i: usize, parts: usize, of: usize| {
            (i * of / parts, ((i + 1) * of / parts).max(i * of / parts + 1))
        };
        let mut colours = Vec::with_capacity(wide * high);
        for y in 0..high {
            let (r0, r1) = split(y, high, self.rows.len());
            for x in 0..wide {
                let (c0, c1) = split(x, wide, shown);
                let present: usize =
                    (r0..r1).map(|r| self.cells.count_between(r, first + c0, first + c1)).sum();
                let share = present as f32 / ((r1 - r0) * (c1 - c0)) as f32;
                let mix = |i: usize| {
                    (theme.absent[i] as f32 + (theme.present[i] as f32 - theme.absent[i] as f32) * share)
                        .round() as u8
                };
                colours.push([mix(0), mix(1), mix(2)]);
            }
        }
        let pixels = Arc::new(Pixels { width: wide, height: high, colours });
        Shape::Image { at: [left, top], size: [right - left, bottom - top], pixels }
    }
}

/// The overview as a figure for the page, whatever it looks like on screen.
pub struct Page<'a> {
    pub overview: &'a Overview,
    pub data: &'a Pangenome,
    pub view: View,
}

impl plot::Plot for Page<'_> {
    fn draw(&self, width: f32, height: f32) -> Figure {
        self.overview.draw(self.data, &View { dark: false, ..self.view.clone() }, width, height)
    }
}
