//! The fewest gene gains and losses on the backbone that explain who has what.
use super::*;
use crate::{
    data::{BitMatrix, list},
    plot::{Scatter, count},
    tree::Tree,
};
use rayon::prelude::*;

pub struct GainLoss;

impl Analysis for GainLoss {
    fn about(&self) -> About {
        About {
            name: "Gains and losses".into(),
            menu: "Trees".into(),
            summary:
                "Finds the fewest gains and losses on the backbone that explain each family's distribution."
                    .into(),
            credits: vec![
                Credit::new(
                    "Fitch WM",
                    1971,
                    "Toward defining the course of evolution: minimum change for a specific tree topology",
                    "Systematic Zoology 20:406–416",
                    "10.1093/sysbio/20.4.406",
                ),
                Credit::new(
                    "Hartigan JA",
                    1973,
                    "Minimum mutation fits to a given tree",
                    "Biometrics 29:53–65",
                    "10.2307/2529676",
                ),
                Credit::new(
                    "Kluge AG, Farris JS",
                    1969,
                    "Quantitative phyletics and the evolution of anurans",
                    "Systematic Zoology 18:1–32",
                    "10.1093/sysbio/18.1.1",
                ),
                Credit::new(
                    "Farris JS",
                    1989,
                    "The retention index and the rescaled consistency index",
                    "Cladistics 5:417–419",
                    "10.1111/j.1096-0031.1989.tb00573.x",
                ),
            ],
        }
    }

    fn params(&self, _data: &Pangenome) -> Vec<Param> {
        vec![]
    }

    fn needs(&self, data: &Pangenome) -> Option<String> {
        data.tree.is_none().then(|| "This needs a backbone tree. Add it from the File menu.".into())
    }

    fn run(&self, data: &Pangenome, _options: &Options, job: &Job) -> Result<Report> {
        job.step(0, 1)?;
        let (on_tree, tree) = data.on_tree()?;
        let r = reconstruct(&tree, &on_tree.presence);
        let n = on_tree.genomes.len();
        let changed: Vec<usize> = (0..r.families.len()).filter(|&f| r.families[f].changes() > 0).collect();
        let (gains, losses) = r.families.iter().fold((0, 0), |(g, l), h| (g + h.gains, l + h.losses));
        // A gene shared by several genomes that arrived once is riding its lineage.
        let shared: Vec<&History> = r.families.iter().filter(|h| h.present > 1 && h.present < n).collect();
        let once = shared.iter().filter(|h| h.changes() == 1).count();
        let mut notes = vec![
            format!("{} families vary between genomes, with at least {} gains and {} losses.", count(changed.len()), count(gains), count(losses)),
            format!("{} of {} families shared by some genomes changed only once, so their frequency just follows their lineage. Families that changed often are moving between lineages, or are being gained and lost repeatedly.", count(once), count(shared.len())),
            "Which changes are gains and which are losses depends on where the backbone is rooted. The total doesn't.".into(),
        ];
        if n < data.genomes.len() {
            notes.push(format!(
                "{} genomes that aren't in the backbone were left out.",
                data.genomes.len() - n
            ))
        }
        let number = |x: Option<f64>| x.map_or(String::new(), |x| format!("{x:.3}"));
        let mut order = changed.clone();
        order.sort_by_key(|&f| std::cmp::Reverse(r.families[f].changes()));
        let families = order.iter().map(|&f| {
            let h = &r.families[f];
            let mut row = vec![
                data.families[f].clone(),
                h.present.to_string(),
                h.changes().to_string(),
                h.gains.to_string(),
                h.losses.to_string(),
                number(h.consistency()),
                number(h.retention()),
            ];
            row.extend(data.family_info.columns.iter().map(|(_, v)| v[f].clone()));
            row
        });
        let mut header =
            vec!["Family", "Genomes", "Changes", "Gains", "Losses", "Consistency index", "Retention index"];
        header.extend(data.family_info.columns.iter().map(|(name, _)| name.as_str()));
        let below = tree.tips_below();
        let first_tip =
            |b: usize| (b..).find(|&t| tree.is_tip(t)).map_or("", |t| &tree.nodes[t].name).to_string();
        let branches = (1..tree.nodes.len()).map(|b| {
            let name = if tree.is_tip(b) {
                tree.nodes[b].name.clone()
            } else {
                format!("{} genomes including {}", below[b], first_tip(b))
            };
            let [gains, losses] = r.branches[b];
            vec![name, below[b].to_string(), gains.to_string(), losses.to_string()]
        });
        // Many families share a place in the figure, so draw each place once, larger for more families.
        let mut together: BTreeMap<(usize, usize), Vec<&str>> = BTreeMap::new();
        for &f in &changed {
            together
                .entry((r.families[f].present, r.families[f].changes()))
                .or_default()
                .push(&data.families[f])
        }
        let plot = Scatter {
            x_label: "Genomes with the family".into(),
            y_label: "Changes on the backbone".into(),
            points: together.keys().map(|&(genomes, changes)| [genomes as f64, changes as f64]).collect(),
            names: together
                .iter()
                .map(|(&(genomes, changes), names)| {
                    format!("{}\nin {genomes} genomes, changed {changes} times", list(names))
                })
                .collect(),
            counts: together.values().map(Vec::len).collect(),
            ..Scatter::default()
        };
        Ok(Report {
            title: "Gains and losses".into(),
            notes,
            plots: vec![("Changes against frequency".into(), Box::new(plot))],
            tables: vec![
                Sheet::new("Families", &header, families.collect()),
                Sheet::new(
                    "Branches",
                    &["Branch to", "Genomes below", "Gains", "Losses"],
                    branches.collect(),
                ),
            ],
            ..Report::default()
        })
    }
}

/// What happened to one family.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct History {
    pub gains: usize,
    pub losses: usize,
    pub present: usize,
    pub genomes: usize,
}

impl History {
    pub fn changes(&self) -> usize {
        self.gains + self.losses
    }
    /// 1 when a single change explains everything; lower the more often it changed.
    pub fn consistency(&self) -> Option<f64> {
        (self.changes() > 0).then(|| 1.0 / self.changes() as f64)
    }
    /// 1 when the family follows the tree perfectly, 0 when it is scattered as widely as it could be.
    pub fn retention(&self) -> Option<f64> {
        let most = self.present.min(self.genomes - self.present);
        (most > 1).then(|| (most - self.changes()) as f64 / (most - 1) as f64)
    }
}

pub struct Reconstruction {
    pub families: Vec<History>,
    /// Gains and losses on the branch above each node.
    pub branches: Vec<[usize; 2]>,
}

/// Columns of `presence` are the tips of the tree, in order.
pub fn reconstruct(tree: &Tree, presence: &BitMatrix) -> Reconstruction {
    let tips: Vec<usize> = tree.tips().collect();
    let each = |f: usize| {
        // Tips to root: which states (1 = absent, 2 = present) are among the best at each node.
        let (mut best, mut votes) = (vec![0u8; tree.nodes.len()], vec![[0u32; 2]; tree.nodes.len()]);
        for (i, &t) in tips.iter().enumerate() {
            best[t] = 1 + presence.get(f, i) as u8
        }
        for n in (0..tree.nodes.len()).rev() {
            if !tree.is_tip(n) {
                let [absent, present] = votes[n];
                best[n] = (absent >= present) as u8 | ((present >= absent) as u8) << 1;
            }
            if let Some(p) = tree.nodes[n].parent {
                votes[p][0] += (best[n] & 1) as u32;
                votes[p][1] += (best[n] >> 1) as u32;
            }
        }
        // Root to tips: keep the parent's state unless that costs a change here anyway.
        let mut state = vec![false; tree.nodes.len()];
        let mut changes = vec![];
        state[0] = best[0] == 2;
        for n in 1..tree.nodes.len() {
            let before = state[tree.nodes[n].parent.expect("only the root has no parent")];
            state[n] = if best[n] == 3 { before } else { best[n] == 2 };
            if state[n] != before {
                changes.push((n, before))
            }
        }
        changes
    };
    let all: Vec<Vec<(usize, bool)>> = (0..presence.rows()).into_par_iter().map(each).collect();
    let mut branches = vec![[0, 0]; tree.nodes.len()];
    for &(n, lost) in all.iter().flatten() {
        branches[n][lost as usize] += 1
    }
    let families = all
        .iter()
        .enumerate()
        .map(|(f, changes)| {
            let losses = changes.iter().filter(|(_, lost)| *lost).count();
            History { gains: changes.len() - losses, losses, present: presence.count(f), genomes: tips.len() }
        })
        .collect();
    Reconstruction { families, branches }
}
