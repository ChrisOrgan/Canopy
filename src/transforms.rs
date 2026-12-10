//! BayesTraits local transforms (`*.VarRates.txt` from runs with RJ Local
//! Lambda, Kappa or Delta): λ, κ and δ placed on clades by reversible-jump MCMC.
//!
//! The file is laid out as in variable-rates runs (see `varrates`), with
//! "Lambda", "Kappa" or "Delta" in the last field of each entry.
//!
//! Each transform rescales the branches inside its node's clade; the stem branch
//! is left alone (so a transform at the root is one of the whole tree). With
//! depths d measured from the node, a branch from d₀ to d₁ becomes
//!
//! * λ: λ(d₁ − d₀), or d₁ − λd₀ for a tip, which keeps its depth;
//! * κ: (d₁ − d₀)^κ;
//! * δ: d₁^δ − d₀^δ.
//!
//! Nested transforms apply in the order listed, each to the lengths left by the
//! one before, and nothing is rescaled to the original height. This reproduces
//! the branch lengths of the trees BayesTraits samples (`*.Output.trees`).

use crate::consensus::hpd;
use crate::mcmc::{par_map, Param};
use crate::style::Layer;
use crate::tree::{format_num, Attr, NodeId, Tree};
use crate::varrates::{median_of, tip_name, VrNode};
use anyhow::{bail, Result};
use std::collections::{BTreeSet, HashMap};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    Lambda,
    Kappa,
    Delta,
}

impl Kind {
    pub const ALL: [Kind; 3] = [Kind::Lambda, Kind::Kappa, Kind::Delta];

    pub fn symbol(self) -> &'static str {
        match self {
            Kind::Lambda => "λ",
            Kind::Kappa => "κ",
            Kind::Delta => "δ",
        }
    }

    /// Prefix of the node attributes: `local_delta_pp`, `local_delta_mean`, ...
    pub fn key(self) -> &'static str {
        match self {
            Kind::Lambda => "local_lambda",
            Kind::Kappa => "local_kappa",
            Kind::Delta => "local_delta",
        }
    }

    /// The kind named by the last field of an entry ("Lambda", "Kappa", "Delta").
    pub fn from_entry(s: &str) -> Option<Kind> {
        Kind::ALL.into_iter().find(|k| s.trim().eq_ignore_ascii_case(&k.key()["local_".len()..]))
    }

    /// What values of the parameter mean.
    pub fn meaning(self) -> &'static str {
        match self {
            Kind::Lambda => "λ (phylogenetic signal): 1 as expected from shared ancestry, 0 none",
            Kind::Kappa => "κ (mode of change): 1 gradual, 0 punctuated (change at speciation, whatever the branch length), above 1 more change on long branches",
            Kind::Delta => "δ (tempo): below 1 change concentrated early in the clade, above 1 late, 1 constant",
        }
    }
}

#[derive(Clone)]
pub struct Entry {
    pub node: usize,
    pub value: f64,
    pub kind: Kind,
}

pub struct Transforms {
    pub taxa: Vec<String>,
    pub nodes: Vec<VrNode>,
    pub iterations: Vec<Vec<Entry>>,
    /// Log-likelihood of each iteration ("Lh" column; NaN if absent).
    pub lh: Vec<f64>,
}

/// One kind of transform at one node, over the sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placed {
    /// Posterior probability: the proportion of iterations with it at the node.
    pub pp: f64,
    /// Mean, median and 95% HPD of its value, over the iterations with one (1,
    /// no change, if none).
    pub mean: f64,
    pub median: f64,
    pub hpd: (f64, f64),
}

/// Summary of one node.
pub struct NodeTransforms {
    pub id: usize,
    pub n_taxa: usize,
    /// One per kind in `Transforms::kinds`, in that order.
    pub placed: Vec<Placed>,
    /// Mean and median length of the node's own branch after the transforms.
    pub length_mean: f64,
    pub length_median: f64,
    pub is_root: bool,
    /// The matching node in the Canopy tree, if found.
    pub tree_node: Option<NodeId>,
}

impl NodeTransforms {
    /// Whether any transform was ever placed here.
    pub fn any(&self) -> bool {
        self.placed.iter().any(|p| p.pp > 0.0)
    }
}

pub fn parse(text: &str) -> Result<Transforms> {
    let (taxa, nodes, iterations, lh) = crate::varrates::parse_entries(text, |node, value, kind| match Kind::from_entry(kind) {
        Some(kind) => Ok(Entry { node, value, kind }),
        None => bail!("expected Lambda, Kappa or Delta, found '{}' (is this a local-transforms run?)", kind),
    })?;
    Ok(Transforms { taxa, nodes, iterations, lh })
}

/// "λ, κ": the symbols of `kinds`.
pub fn symbols(kinds: &[Kind]) -> String {
    kinds.iter().map(|k| k.symbol()).collect::<Vec<_>>().join(", ")
}

impl Transforms {
    /// The kinds of transform in the sample.
    pub fn kinds(&self) -> Vec<Kind> {
        let found: BTreeSet<Kind> = self.iterations.iter().flatten().map(|e| e.kind).collect();
        found.into_iter().collect()
    }

    /// Several runs of the same analysis pooled into one posterior (see
    /// `VarRates::combine`); they must also place the same kinds of transform.
    pub fn combine(runs: &[Transforms]) -> Result<Transforms> {
        let Some(first) = runs.first() else { bail!("no runs to combine") };
        for (i, r) in runs.iter().enumerate().skip(1) {
            if r.kinds() != first.kinds() {
                bail!("run {} places {} but run 1 places {}; only runs of the same analysis can be combined, so load these separately", i + 1, symbols(&r.kinds()), symbols(&first.kinds()));
            }
            if r.taxa != first.taxa {
                bail!("run {} has different taxa from run 1; runs can only be combined when they analyse the same tree and data", i + 1);
            }
            if r.nodes.len() != first.nodes.len() || !r.nodes.iter().zip(&first.nodes).all(|(a, b)| a.id == b.id && a.taxa == b.taxa) {
                bail!("run {} has different tree nodes from run 1; runs can only be combined when they analyse the same tree", i + 1);
            }
        }
        Ok(Transforms {
            taxa: first.taxa.clone(),
            nodes: first.nodes.clone(),
            iterations: runs.iter().flat_map(|r| r.iterations.iter().cloned()).collect(),
            lh: runs.iter().flat_map(|r| r.lh.iter().copied()).collect(),
        })
    }

    /// Parent of each node (by position; None for the root).
    fn parents(&self) -> Vec<Option<usize>> {
        let mut order: Vec<usize> = (0..self.nodes.len()).collect();
        order.sort_by_key(|&j| std::cmp::Reverse(self.nodes[j].taxa.len()));
        // The smallest clade so far around each taxon, going from large to small.
        let mut around: HashMap<usize, usize> = HashMap::new();
        let mut parents = vec![None; self.nodes.len()];
        for j in order {
            parents[j] = self.nodes[j].taxa.iter().next().and_then(|t| around.get(t).copied());
            for &t in &self.nodes[j].taxa {
                around.insert(t, j);
            }
        }
        parents
    }

    /// Every branch's length after the transforms of each iteration, in node
    /// order (the root, which has no branch, 0).
    pub fn branch_lengths(&self) -> Vec<Vec<f64>> {
        let parents = self.parents();
        let mut kids = vec![Vec::new(); self.nodes.len()];
        for (j, p) in parents.iter().enumerate() {
            if let Some(p) = p {
                kids[*p].push(j);
            }
        }
        let index: HashMap<usize, usize> = self.nodes.iter().enumerate().map(|(j, n)| (n.id, j)).collect();
        // The nodes inside each transformed clade, parents first.
        let used: BTreeSet<usize> = self.iterations.iter().flatten().filter_map(|e| index.get(&e.node).copied()).collect();
        let inside: HashMap<usize, Vec<usize>> = used
            .into_iter()
            .map(|a| {
                let mut v = kids[a].clone();
                let mut i = 0;
                while i < v.len() {
                    v.extend_from_slice(&kids[v[i]]);
                    i += 1;
                }
                (a, v)
            })
            .collect();
        let start: Vec<f64> = self.nodes.iter().map(|n| n.length.max(0.0)).collect();
        let mut out = vec![Vec::with_capacity(self.iterations.len()); self.nodes.len()];
        let mut depth = vec![0.0; self.nodes.len()];
        for row in &self.iterations {
            let mut len = start.clone();
            for e in row {
                let Some(&a) = index.get(&e.node) else { continue };
                depth[a] = 0.0;
                for &j in &inside[&a] {
                    let d0 = parents[j].map(|p| depth[p]).unwrap_or(0.0);
                    let d1 = d0 + len[j];
                    depth[j] = d1;
                    len[j] = match e.kind {
                        Kind::Lambda if kids[j].is_empty() => d1 - e.value * d0,
                        Kind::Lambda => e.value * len[j],
                        Kind::Kappa => len[j].powf(e.value),
                        Kind::Delta => d1.powf(e.value) - d0.powf(e.value),
                    };
                }
            }
            for (o, l) in out.iter_mut().zip(len) {
                o.push(l);
            }
        }
        out
    }

    /// Each kind's value at node `id` in every iteration with one.
    fn values(&self, id: usize, kind: Kind) -> Vec<f64> {
        self.iterations.iter().flatten().filter(|e| e.node == id && e.kind == kind).map(|e| e.value).collect()
    }

    pub fn summarize(&self) -> Vec<NodeTransforms> {
        let kinds = self.kinds();
        let k = self.iterations.len().max(1) as f64;
        let jobs: Vec<(&VrNode, Vec<f64>)> = self.nodes.iter().zip(self.branch_lengths()).collect();
        par_map(&jobs, |(n, lengths)| NodeTransforms {
            id: n.id,
            n_taxa: n.taxa.len(),
            placed: kinds
                .iter()
                .map(|&kind| {
                    let v = self.values(n.id, kind);
                    Placed { pp: v.len() as f64 / k, mean: crate::varrates::mean_or_one(&v), median: median_of(&v).unwrap_or(1.0), hpd: hpd(&v, 0.95).unwrap_or((1.0, 1.0)) }
                })
                .collect(),
            length_mean: lengths.iter().sum::<f64>() / k,
            length_median: median_of(lengths).unwrap_or(0.0),
            is_root: n.length < 0.0,
            tree_node: None,
        })
    }

    /// Find each node in `tree` by its species and store the summaries on it:
    /// `local_lambda_pp`, `_mean`, `_median`, `_hpd` (likewise `local_kappa` and
    /// `local_delta`) where a transform was placed, and `transformed_length_mean` /
    /// `_median` on every branch. Values of an earlier import are removed.
    /// Returns warnings (nodes not found, branch lengths that differ).
    pub fn apply(&self, rows: &mut [NodeTransforms], tree: &mut Tree) -> Vec<String> {
        for n in tree.preorder() {
            let a = &mut tree.nodes[n].attrs;
            for k in Kind::ALL {
                for what in ["pp", "mean", "median", "hpd"] {
                    a.remove(&format!("{}_{}", k.key(), what));
                }
            }
            a.remove(LENGTH_MEAN);
            a.remove(LENGTH_MEDIAN);
        }
        let kinds = self.kinds();
        let tips = crate::varrates::tips_by_name(tree);
        let (mut lost, mut differ) = (0, 0);
        for (r, n) in rows.iter_mut().zip(&self.nodes) {
            let Ok(m) = crate::varrates::find_node(tree, &tips, &self.taxa, &n.taxa) else {
                lost += 1;
                continue;
            };
            r.tree_node = Some(m);
            let length = tree.nodes[m].length;
            let a = &mut tree.nodes[m].attrs;
            for (k, p) in kinds.iter().zip(&r.placed).filter(|(_, p)| p.pp > 0.0) {
                a.insert(format!("{}_pp", k.key()), Attr::Num(p.pp));
                a.insert(format!("{}_mean", k.key()), Attr::Num(p.mean));
                a.insert(format!("{}_median", k.key()), Attr::Num(p.median));
                a.insert(format!("{}_hpd", k.key()), Attr::Range(p.hpd.0, p.hpd.1));
            }
            if !r.is_root {
                differ += length.is_some_and(|l| (l - n.length).abs() > 1e-4 * l.abs().max(1.0)) as usize;
                a.insert(LENGTH_MEAN.into(), Attr::Num(r.length_mean));
                a.insert(LENGTH_MEDIAN.into(), Attr::Num(r.length_median));
            }
        }
        let mut warnings = Vec::new();
        if lost > 0 {
            warnings.push(format!("{} of the run's {} nodes are not clades of this tree, so their values are not shown on it", lost, self.nodes.len()));
        }
        if differ > 0 {
            warnings.push(format!("{} branch lengths differ from the tree BayesTraits read. Open the tree given to the run, not its Output.trees, whose branches are already transformed", differ));
        }
        warnings
    }

    /// Positions of the nodes that ever carried each kind of transform.
    fn used(runs: &[Transforms]) -> Vec<(Kind, usize)> {
        let index: HashMap<usize, usize> = runs[0].nodes.iter().enumerate().map(|(j, n)| (n.id, j)).collect();
        let found: BTreeSet<(Kind, usize)> = runs.iter().flat_map(|r| r.iterations.iter().flatten()).filter_map(|e| index.get(&e.node).map(|&j| (e.kind, j))).collect();
        found.into_iter().collect()
    }

    /// The value of `kind` at node `id` in every iteration (1 when it has none).
    fn trace(&self, id: usize, kind: Kind) -> Vec<f64> {
        self.iterations.iter().map(|row| row.iter().find(|e| e.node == id && e.kind == kind).map(|e| e.value).unwrap_or(1.0)).collect()
    }
}

/// Attributes holding a branch's mean and median transformed length.
pub const LENGTH_MEAN: &str = "transformed_length_mean";
pub const LENGTH_MEDIAN: &str = "transformed_length_median";

/// MCMC diagnostics of one or more runs (named `names`): the log-likelihood and
/// the value of every transform at each node that carried one (1 in iterations
/// without it), plus the posterior probabilities across several runs.
pub fn diagnostics(runs: &[Transforms], names: &[String]) -> crate::mcmc::Diagnostics {
    let mut params = vec![Param { name: "Log-likelihood".into(), chains: runs.iter().map(|r| r.lh.clone()).collect() }];
    for (kind, j) in Transforms::used(runs) {
        let n = &runs[0].nodes[j];
        params.push(Param { name: format!("{}: node {} ({} taxa)", kind.symbol(), n.id, n.taxa.len()), chains: runs.iter().map(|r| r.trace(n.id, kind)).collect() });
    }
    crate::mcmc::Diagnostics {
        title: String::new(),
        runs: runs.iter().zip(names).map(|(r, nm)| (nm.clone(), r.iterations.len())).collect(),
        params,
        report: (runs.len() > 1).then(|| convergence(runs, names)),
        cache: Default::default(),
    }
}

/// Convergence of several runs (named `names`): the log-likelihood, and at each
/// node that carried a transform its posterior probability in each run.
pub fn convergence(runs: &[Transforms], names: &[String]) -> crate::mcmc::Report {
    let used = Transforms::used(runs);
    let kinds: Vec<Kind> = used.iter().map(|u| u.0).collect::<BTreeSet<_>>().into_iter().collect();
    let nodes: Vec<usize> = used.iter().map(|u| u.1).collect::<BTreeSet<_>>().into_iter().collect();
    let lh: Vec<Vec<f64>> = runs.iter().map(|r| r.lh.clone()).collect();
    let branches = par_map(&nodes, |&j| {
        let n = &runs[0].nodes[j];
        let chains: Vec<Vec<Vec<f64>>> = kinds.iter().map(|&k| runs.iter().map(|r| r.trace(n.id, k)).collect()).collect();
        crate::mcmc::BranchCheck {
            id: n.id,
            n_taxa: n.taxa.len(),
            tip: tip_name(&runs[0].taxa, &n.taxa),
            pp: kinds.iter().map(|&k| runs.iter().map(|r| r.values(n.id, k).len() as f64 / r.iterations.len().max(1) as f64).collect()).collect(),
            // The worst of the node's transforms.
            rhat: chains.iter().map(|c| crate::mcmc::rhat(c)).fold(f64::NAN, f64::max),
            ess: chains.iter().map(|c| crate::mcmc::ess(c)).fold(f64::NAN, f64::min),
        }
    });
    crate::mcmc::Report {
        runs: runs.iter().zip(names).map(|(r, nm)| (nm.clone(), r.iterations.len(), r.lh.iter().sum::<f64>() / r.lh.len().max(1) as f64)).collect(),
        lh_rhat: crate::mcmc::rhat(&lh),
        lh_ess: crate::mcmc::ess(&lh),
        branches,
        placed: kinds.iter().map(|k| k.symbol().to_string()).collect(),
    }
}

/// Node points colored by the mean (or median) value of `kind` and sized by its
/// posterior probability, at the nodes where that is at least `min_pp`.
pub fn node_layer(kind: Kind, median: bool, min_pp: f64) -> Layer {
    let mut l = Layer::default_node_points();
    if let Layer::NodePoints(s) = &mut l {
        let pp = format!("{}_pp", kind.key());
        s.color_by = Some(format!("{}_{}", kind.key(), if median { "median" } else { "mean" }));
        s.legend_title = Some(format!("{} {}", if median { "Median" } else { "Mean" }, kind.symbol()));
        s.size_by = Some(pp.clone());
        s.filter = Some((pp, min_pp));
        (s.size_min, s.size) = (4.0, 13.0);
    }
    l
}

/// Legend title of a transform's posterior-probability attribute: "δ PP".
pub fn pp_title(attr: &str) -> Option<String> {
    Kind::ALL.into_iter().find(|k| attr.strip_prefix(k.key()) == Some("_pp")).map(|k| format!("{} PP", k.symbol()))
}

/// Whether `l` is a layer made by `node_layer`.
pub fn is_node_layer(l: &Layer) -> bool {
    matches!(l, Layer::NodePoints(s) if s.color_by.as_ref().is_some_and(|c| Kind::ALL.iter().any(|k| c.starts_with(k.key()))))
}

/// Copy of `tree` with each branch at its mean (or median) transformed length.
pub fn transformed_tree(tree: &Tree, median: bool) -> Tree {
    let mut t = tree.compact();
    for n in t.preorder() {
        if let Some(l) = t.nodes[n].attrs.get(if median { LENGTH_MEDIAN } else { LENGTH_MEAN }).and_then(Attr::as_f64) {
            t.nodes[n].length = Some(l);
        }
    }
    t.name = Some(if median { "median_transformed" } else { "mean_transformed" }.into());
    t
}

/// The nodes that carried a transform, as text cells: Node ID, No Taxa, then for
/// each kind its mean, median, 95% HPD and PP (blank where it was never placed).
/// The last value gives the row of `rows` behind each line.
pub fn table(rows: &[NodeTransforms], kinds: &[Kind]) -> (Vec<String>, Vec<Vec<String>>, Vec<usize>) {
    let mut header = vec!["Node ID".to_string(), "No Taxa".to_string()];
    for k in kinds {
        let s = k.symbol();
        header.extend([format!("Mean {}", s), format!("Median {}", s), format!("{} 95% HPD Lower", s), format!("{} 95% HPD Upper", s), format!("{} PP", s)]);
    }
    let shown: Vec<usize> = (0..rows.len()).filter(|&i| rows[i].any()).collect();
    let cells = shown
        .iter()
        .map(|&i| {
            let r = &rows[i];
            let mut c = vec![r.id.to_string(), r.n_taxa.to_string()];
            for p in &r.placed {
                if p.pp > 0.0 {
                    c.extend([p.mean, p.median, p.hpd.0, p.hpd.1].map(|x| format_num(x, 6)));
                } else {
                    c.extend(std::iter::repeat_n(String::new(), 4));
                }
                c.push(format_num(p.pp, 9));
            }
            c
        })
        .collect();
    (header, cells, shown)
}

#[cfg(test)]
mod tests {
    use super::*;

    // ((A:1,B:1):2,C:3); nodes: 0 root, 1 AB, 2 A, 3 B, 4 C.
    fn run(rows: &[&str]) -> Transforms {
        let head = "3\n0\tA\n1\tB\n2\tC\n5\n0\t-1\t3\t0\t1\t2\n1\t2\t2\t0\t1\n2\t1\t1\t0\n3\t1\t1\t1\n4\t3\t1\t2\nIt\tLh\tNode ID\tScaler\tCreat It\tNode / Branch\t\n";
        parse(&format!("{}{}\n", head, rows.join("\n"))).unwrap()
    }

    fn close(a: &[f64], b: &[f64]) {
        assert!(a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-9), "{:?} vs {:?}", a, b);
    }

    #[test]
    fn transforms_rescale_the_clade_but_not_its_stem() {
        let lengths = |row: &str| run(&[row]).branch_lengths().iter().map(|v| v[0]).collect::<Vec<f64>>();
        // Whole tree: tips keep their depth under lambda.
        close(&lengths("1\t-1\t0\t0.5\t1\tLambda\t"), &[0.0, 1.0, 2.0, 2.0, 3.0]);
        close(&lengths("1\t-1\t0\t2\t1\tKappa\t"), &[0.0, 4.0, 1.0, 1.0, 9.0]);
        close(&lengths("1\t-1\t0\t2\t1\tDelta\t"), &[0.0, 4.0, 5.0, 5.0, 9.0]);
        // At AB: its own branch (length 2) is unchanged.
        close(&lengths("1\t-1\t1\t2\t1\tDelta\t"), &[0.0, 2.0, 1.0, 1.0, 3.0]);
        // Listed order, each on the lengths left by the one before.
        close(&lengths("1\t-1\t0\t2\t1\tKappa\t0\t0.5\t1\tLambda\t"), &[0.0, 2.0, 3.0, 3.0, 9.0]);
        close(&lengths("1\t-1\t0\t0.5\t1\tLambda\t0\t2\t1\tKappa\t"), &[0.0, 1.0, 4.0, 4.0, 9.0]);
    }

    #[test]
    fn summarizes_and_applies_by_species() {
        let r = run(&["1\t-1\t0\t2\t1\tDelta\t", "2\t-2\t0\t1\t1\tDelta\t1\t0.5\t1\tKappa\t", "3\t-3", "4\t-4"]);
        assert_eq!(r.kinds(), [Kind::Kappa, Kind::Delta]);
        let mut rows = r.summarize();
        assert_eq!((rows[0].placed[1].pp, rows[0].placed[1].mean), (0.5, 1.5));
        assert_eq!((rows[1].placed[0].pp, rows[1].placed[0].mean), (0.25, 0.5));
        let mut t = crate::io::newick::parse_newick("(C:3,(B:1,A:1):2);").unwrap();
        assert!(r.apply(&mut rows, &mut t).is_empty());
        let ab = rows[1].tree_node.unwrap();
        assert_eq!(t.nodes[ab].attrs.get("local_kappa_pp").and_then(Attr::as_f64), Some(0.25));
        // Never placed there: no value, so no point is drawn.
        assert!(!t.nodes[ab].attrs.contains_key("local_delta_pp"));
        // AB's branch is 4 in one of four samples, else 2.
        let s = transformed_tree(&t, false);
        let m = s.tips().into_iter().find(|&x| s.label(x) == "A").and_then(|x| s.nodes[x].parent).unwrap();
        assert_eq!(s.nodes[m].length, Some(2.5));
        // The plot layer is told apart from other node points; its size legend has a title.
        assert!(is_node_layer(&node_layer(Kind::Delta, false, 0.1)) && !is_node_layer(&Layer::default_node_points()));
        assert_eq!(pp_title("local_delta_pp").as_deref(), Some("δ PP"));
        assert_eq!(pp_title("posterior"), None);
        // Only the nodes that carried something are listed.
        let (h, cells, shown) = table(&rows, &r.kinds());
        assert_eq!((h.len(), shown), (12, vec![0, 1]));
        assert_eq!(cells[0][2], "");
        // Branches that differ from the run's tree are reported.
        let mut other = crate::io::newick::parse_newick("(C:3,(B:1,A:1):9);").unwrap();
        assert_eq!(r.apply(&mut rows, &mut other).len(), 1);
    }

    #[test]
    fn runs_combine_and_compare() {
        let a = run(&["1\t-1\t0\t2\t1\tDelta\t", "2\t-1"]);
        let b = run(&["1\t-1\t0\t2\t1\tDelta\t", "2\t-1\t0\t2\t1\tDelta\t"]);
        let c = convergence(&[a, b], &["x".into(), "y".into()]);
        assert_eq!(c.placed, ["δ"]);
        assert_eq!(c.branches[0].pp, [[0.5, 1.0]]);
        assert_eq!(c.table().0.last().unwrap(), "δ PP SD");
        let k = run(&["1\t-1\t0\t2\t1\tKappa\t"]);
        assert!(Transforms::combine(&[run(&["1\t-1\t0\t2\t1\tDelta\t"]), k]).is_err());
    }

    /// The transforms of each iteration give the tree BayesTraits sampled in it
    /// (the example runs; skipped where they are not present).
    #[test]
    fn reproduces_bayestraits_output_trees() {
        for run in ["Delta", "LambdaKappa"] {
            let base = format!("{}/examples/Marsupials.RJ_{}", env!("CARGO_MANIFEST_DIR"), run);
            let (Ok(text), Ok(trees)) = (std::fs::read_to_string(format!("{}.VarRates.txt", base)), crate::io::read_trees(format!("{}.Output.trees", base).as_ref())) else { continue };
            let r = parse(&text).unwrap();
            assert_eq!(r.iterations.len(), trees.len());
            let lengths = r.branch_lengths();
            for i in (0..trees.len()).step_by(100) {
                let t = &trees[i];
                let tips = crate::varrates::tips_by_name(t);
                for (n, l) in r.nodes.iter().zip(&lengths).filter(|(n, _)| n.length >= 0.0) {
                    let m = crate::varrates::find_node(t, &tips, &r.taxa, &n.taxa).unwrap();
                    let want = t.nodes[m].length.unwrap();
                    assert!((l[i] - want).abs() <= 1e-4 * want.abs().max(1.0), "{} iteration {} node {}: {} vs {}", run, i, n.id, l[i], want);
                }
            }
        }
    }
}
