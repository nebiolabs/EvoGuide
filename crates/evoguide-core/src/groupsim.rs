//! GroupSim functional-divergence scoring (Capra & Singh 2008) as implemented in
//! `evoguide.groupsim` (`groupsim_original`, `groupsim_mod`, `groupsim_2D`,
//! `groupsim_adapter`, `parse_groups_file`).
//!
//! The Python code compares every pair of residues; here the same sums are formed
//! from per-column residue counts (O(N) per column instead of O(N²)). All sums in
//! the original are exact integers, so the results are identical.

use rayon::prelude::*;

use crate::fasta::{Alignment, ENCODE, GAP};
use crate::table::{csv_line, json_str, parse_delimited, py_float, py_round};
use crate::Error;

/// Symbols in matrix order (`AMINO_ACIDS` in the Python modules).
const Q: usize = 21;
const AMINO: &[u8; 21] = b"ARNDCQEGHILKMFPSTWYV-";
/// Sorted display order for count JSON (`DISPLAY_ALIGNMENT_SYMBOLS`).
const DISPLAY: &[u8; 21] = b"ACDEFGHIKLMNPQRSTVWY-";

/// BLOSUM62 background frequencies used by `_js_divergence`.
const BG: [f64; 20] = [
    0.074, 0.052, 0.045, 0.054, 0.025, 0.034, 0.054, 0.074, 0.026, 0.068, 0.099, 0.058, 0.025,
    0.047, 0.039, 0.057, 0.051, 0.013, 0.032, 0.073,
];

#[rustfmt::skip]
const BLOSUM62: [[i8; 21]; 21] = [
    [ 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0,  0],
    [-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3,  0],
    [-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  0],
    [-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  0],
    [ 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1,  0],
    [-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0],
    [-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  0],
    [ 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3,  0],
    [-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3,  0],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1,  0],
    [-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0],
    [-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1,  0],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1,  0],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2,  0],
    [ 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0],
    [ 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0,  0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3,  0],
    [-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1,  0],
    [ 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4,  0],
    [ 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// `groupsim_mod`: sum-of-pairs × max pairwise group JSD; >2-group conservation scaling.
    Modified,
    /// `groupsim_original`.
    Original,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Matrix {
    Identity,
    Blosum62,
}

impl Matrix {
    #[inline]
    fn get(self, a: usize, b: usize) -> f64 {
        match self {
            Matrix::Identity => (a == b) as u8 as f64,
            Matrix::Blosum62 => BLOSUM62[a][b] as f64,
        }
    }
}

#[derive(Debug, Clone)]
pub struct GroupSimOptions {
    pub method: Method,
    pub matrix: Matrix,
    pub group_gap_cutoff: f64,
    pub column_gap_cutoff: f64,
    pub include_gaps: bool,
    /// Conservation window radius; 0 disables.
    pub cons_win_len: usize,
    pub lamb: f64,
    /// Rescale raw scores to [0, 1] before the window (CLI default: on).
    pub normalize: bool,
    /// Reference header for position mapping (`None` = first sequence).
    pub reference: Option<String>,
    pub ref_positions_only: bool,
}

impl Default for GroupSimOptions {
    /// CLI defaults (`AnalysisConfig` + argument parser).
    fn default() -> Self {
        Self {
            method: Method::Modified,
            matrix: Matrix::Identity,
            group_gap_cutoff: 0.5,
            column_gap_cutoff: 0.3,
            include_gaps: false,
            cons_win_len: 3,
            lamb: 0.7,
            normalize: true,
            reference: None,
            ref_positions_only: false,
        }
    }
}

/// Alignment sanitised like `groupsim_adapter.MSA`: upper-cased, anything outside
/// the 20 amino acids and `-` becomes `-`.
#[derive(Debug, Clone)]
pub struct GsMsa {
    pub names: Vec<String>,
    pub n: usize,
    pub ncol: usize,
    /// Symbol indices into [`AMINO`], row-major.
    pub states: Vec<u8>,
}

impl GsMsa {
    pub fn new(aln: &Alignment) -> Self {
        let states = aln
            .raw
            .iter()
            .map(|&b| ENCODE[b.to_ascii_uppercase() as usize])
            .collect();
        GsMsa {
            names: aln.headers.clone(),
            n: aln.n,
            ncol: aln.ncol,
            states,
        }
    }

    #[inline]
    fn at(&self, s: usize, c: usize) -> usize {
        self.states[s * self.ncol + c] as usize
    }

    fn row_char(&self, s: usize, c: usize) -> u8 {
        AMINO[self.at(s, c)]
    }

    /// Resolve member names to sequence indices (first match), listing any missing.
    pub fn resolve_groups(
        &self,
        groups: &[(String, Vec<String>)],
    ) -> Result<Vec<(String, Vec<usize>)>, Error> {
        if groups.len() < 2 {
            return Err(Error::Input("at least 2 groups are required".into()));
        }
        let mut out = Vec::with_capacity(groups.len());
        for (name, members) in groups {
            if members.is_empty() {
                return Err(Error::Input(format!(
                    "group '{name}' sequence list is empty"
                )));
            }
            let mut idx = Vec::with_capacity(members.len());
            let mut missing = Vec::new();
            for m in members {
                match self.names.iter().position(|h| h == m) {
                    Some(i) => idx.push(i),
                    None => missing.push(m.as_str()),
                }
            }
            if !missing.is_empty() {
                return Err(Error::Input(format!(
                    "Sequences not found in alignment: {}",
                    missing.join(", ")
                )));
            }
            out.push((name.clone(), idx));
        }
        Ok(out)
    }

    fn reference_row(&self, reference: Option<&str>) -> Result<usize, Error> {
        match reference {
            None => Ok(0),
            Some(r) => self.names.iter().position(|h| h == r).ok_or_else(|| {
                Error::Input(format!("Reference sequence '{r}' not found in alignment."))
            }),
        }
    }

    /// 1-based reference residue number for each column (None where the reference has `-`).
    fn ref_numbers(&self, reference: usize) -> Vec<Option<usize>> {
        let mut pos = 0;
        (0..self.ncol)
            .map(|c| {
                if self.at(reference, c) == GAP as usize {
                    None
                } else {
                    pos += 1;
                    Some(pos)
                }
            })
            .collect()
    }
}

/// Parse a groups table (CSV or TSV text): first row = group names, one member per
/// cell below; empty cells and `nan` are skipped (`parse_groups_file`).
pub fn parse_groups_table(
    text: &str,
    delimiter: char,
) -> Result<Vec<(String, Vec<String>)>, Error> {
    let clean = |s: &str| {
        let t = s.trim();
        if t.eq_ignore_ascii_case("nan") {
            String::new()
        } else {
            t.to_string()
        }
    };
    let rows: Vec<Vec<String>> = parse_delimited(text, delimiter)
        .into_iter()
        .map(|r| r.iter().map(|c| clean(c)).collect::<Vec<_>>())
        .filter(|r| r.iter().any(|c| !c.is_empty()))
        .collect();
    groups_from_rows(&rows)
}

/// `_groups_from_rows`: also used for spreadsheets read on the JS side.
pub fn groups_from_rows(rows: &[Vec<String>]) -> Result<Vec<(String, Vec<String>)>, Error> {
    let header = rows
        .first()
        .ok_or_else(|| Error::Input("Groups file is empty".into()))?;
    if header.iter().all(|h| h.trim().is_empty()) {
        return Err(Error::Input(
            "Groups file has no group names in the header row".into(),
        ));
    }
    let mut groups: Vec<(String, Vec<String>)> = Vec::new();
    for (col, name) in header.iter().enumerate() {
        let name = name.trim();
        if name.is_empty() {
            continue;
        }
        let members: Vec<String> = rows[1..]
            .iter()
            .filter_map(|r| {
                r.get(col)
                    .map(|c| c.trim().to_string())
                    .filter(|c| !c.is_empty())
            })
            .collect();
        // Python dict semantics: a repeated name replaces the earlier entry in place.
        if let Some(slot) = groups.iter_mut().find(|(n, _)| n == name) {
            slot.1 = members;
        } else {
            groups.push((name.to_string(), members));
        }
    }
    let empty: Vec<&str> = groups
        .iter()
        .filter(|(_, m)| m.is_empty())
        .map(|(n, _)| n.as_str())
        .collect();
    if !empty.is_empty() {
        return Err(Error::Input(format!(
            "The following groups have no members: {}",
            empty.join(", ")
        )));
    }
    Ok(groups)
}

// ------------------------------------------------------------ helpers ----

/// `_freq_count` with pseudo count `pc`: counts formed by repeated `+= 1.0`
/// exactly as in Python, normalised by their (sequential) sum.
fn freq_count(counts: &[u32; Q], nsym: usize, pc: f64) -> Vec<f64> {
    let mut f: Vec<f64> = (0..nsym)
        .map(|k| {
            let mut x = pc;
            for _ in 0..counts[k] {
                x += 1.0;
            }
            x
        })
        .collect();
    let total: f64 = f.iter().sum();
    if total == 0.0 {
        return vec![0.0; nsym];
    }
    f.iter_mut().for_each(|x| *x /= total);
    f
}

#[inline]
fn log2(x: f64) -> f64 {
    // Python math.log(x, 2) == log(x) / log(2)
    x.ln() / std::f64::consts::LN_2
}

/// `_js_divergence(col)` against the BLOSUM62 background.
fn js_divergence(col_counts: &[u32; Q], n: usize, include_gaps: bool) -> f64 {
    let nsym = if include_gaps { 21 } else { 20 };
    let fc1 = freq_count(col_counts, nsym, 0.001);
    let mut fc2: Vec<f64> = BG.to_vec();
    if include_gaps {
        fc2.push(0.001);
    }
    let mut d = 0.0;
    for k in 0..nsym {
        let (a, b) = (fc1[k], fc2[k]);
        let m = 0.5 * a + 0.5 * b;
        if m != 0.0 {
            if a == 0.0 {
                d += b * log2(b / m);
            } else if b == 0.0 {
                d += a * log2(a / m);
            } else {
                d += a * log2(a / m) + b * log2(b / m);
            }
        }
    }
    d /= 2.0;
    if include_gaps {
        d
    } else {
        (1.0 - col_counts[GAP as usize] as f64 / n as f64) * d
    }
}

/// `_modified_jsd`: (mean of max(jsd, 1−jsd), max jsd) over group pairs.
fn modified_jsd(group_counts: &[[u32; Q]], include_gaps: bool) -> (f64, f64) {
    let nsym = if include_gaps { 21 } else { 20 };
    let dists: Vec<Vec<f64>> = group_counts
        .iter()
        .map(|c| freq_count(c, nsym, 0.0))
        .collect();
    let mut jsds = Vec::new();
    for j in 0..dists.len() {
        for k in j + 1..dists.len() {
            let mut div = 0.0;
            for s in 0..nsym {
                let (a, b) = (dists[j][s], dists[k][s]);
                let r = 0.5 * (a + b);
                if r > 0.0 {
                    if a > 0.0 {
                        div += a * log2(a / r);
                    }
                    if b > 0.0 {
                        div += b * log2(b / r);
                    }
                }
            }
            jsds.push(div / 2.0);
        }
    }
    let mean = jsds.iter().map(|&x| x.max(1.0 - x)).sum::<f64>() / jsds.len() as f64;
    let max = jsds.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    (mean, max)
}

/// `_matrix_sum_pairs` from per-group counts.
fn matrix_sum_pairs(group_counts: &[[u32; Q]], m: Matrix, include_gaps: bool) -> f64 {
    let g = group_counts.len();
    let mut within = 0.0;
    for c in group_counts {
        let n: u64 = c.iter().map(|&x| x as u64).sum();
        if n < 2 {
            continue;
        }
        let mut s = 0.0;
        for a in 0..Q {
            if c[a] == 0 {
                continue;
            }
            for b in 0..Q {
                s += (c[a] as f64) * (c[b] as f64) * m.get(a, b);
            }
            s -= c[a] as f64 * m.get(a, a);
        }
        within += (s / 2.0) / ((n * (n - 1) / 2) as f64);
    }
    within /= g as f64;

    let mut between = 0.0;
    let mut num_pairs = 0.0;
    for g1 in 0..g {
        for g2 in 0..g1 {
            num_pairs += 1.0;
            let (c1, c2) = (&group_counts[g1], &group_counts[g2]);
            let n1: u64 = c1.iter().map(|&x| x as u64).sum();
            let n2: u64 = c2.iter().map(|&x| x as u64).sum();
            let mut s = 0.0;
            for a in 0..Q {
                if c1[a] == 0 {
                    continue;
                }
                for b in 0..Q {
                    s += (c1[a] as f64) * (c2[b] as f64) * m.get(a, b);
                }
            }
            if n1 * n2 > 0 {
                between += s / (n1 * n2) as f64;
            }
        }
    }
    if num_pairs > 0.0 {
        between /= num_pairs;
    }
    if include_gaps {
        return within - between;
    }
    let total: u64 = group_counts
        .iter()
        .flat_map(|c| c.iter())
        .map(|&x| x as u64)
        .sum();
    let gaps: u64 = group_counts.iter().map(|c| c[GAP as usize] as u64).sum();
    let gap_frac = if total == 0 {
        0.0
    } else {
        gaps as f64 / total as f64
    };
    (1.0 - gap_frac) * (within - between)
}

/// `_norm_01` over the present values.
fn norm01(scores: &mut [Option<f64>]) {
    let vals: Vec<f64> = scores.iter().flatten().copied().collect();
    if vals.is_empty() {
        return;
    }
    let mn = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let mx = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let rng = mx - mn;
    for s in scores.iter_mut().flatten() {
        *s = if rng == 0.0 { 1.0 } else { (*s - mn) / rng };
    }
}

/// Windowed average of `cons` (excluding the centre, skipping missing/negative).
fn window_average(cons: &[Option<f64>], present: &[bool], window: usize) -> Vec<Option<f64>> {
    let n = cons.len();
    (0..n)
        .map(|i| {
            if !present[i] {
                return None;
            }
            let lo = i.saturating_sub(window);
            let hi = (i + window + 1).min(n);
            let (mut s, mut k) = (0.0, 0usize);
            for j in lo..hi {
                if j == i {
                    continue;
                }
                if let Some(c) = cons[j] {
                    if c >= 0.0 {
                        k += 1;
                        s += c;
                    }
                }
            }
            Some(if k != 0 { s / k as f64 } else { 0.0 })
        })
        .collect()
}

struct ColumnCounts {
    all: Vec<[u32; Q]>,
    /// `[column][group]`
    groups: Vec<Vec<[u32; Q]>>,
}

fn column_counts(msa: &GsMsa, groups: &[(String, Vec<usize>)]) -> ColumnCounts {
    let mut all = vec![[0u32; Q]; msa.ncol];
    for s in 0..msa.n {
        for c in 0..msa.ncol {
            all[c][msa.at(s, c)] += 1;
        }
    }
    let mut gc = vec![vec![[0u32; Q]; groups.len()]; msa.ncol];
    for (g, (_, members)) in groups.iter().enumerate() {
        for &s in members {
            for c in 0..msa.ncol {
                gc[c][g][msa.at(s, c)] += 1;
            }
        }
    }
    ColumnCounts { all, groups: gc }
}

fn gap_frac(c: &[u32; Q]) -> f64 {
    let n: u32 = c.iter().sum();
    if n == 0 {
        0.0
    } else {
        c[GAP as usize] as f64 / n as f64
    }
}

// ----------------------------------------------------------------- 1D ----

/// Per-column scores (`groupsim_original_scores` / `groupsim_mod`), `None` for
/// filtered columns.
pub fn scores_1d(
    msa: &GsMsa,
    groups: &[(String, Vec<usize>)],
    o: &GroupSimOptions,
) -> Vec<Option<f64>> {
    let cc = column_counts(msa, groups);
    let mut scores: Vec<Option<f64>> = (0..msa.ncol)
        .map(|c| {
            if cc.groups[c]
                .iter()
                .any(|g| gap_frac(g) > o.group_gap_cutoff)
            {
                return None;
            }
            if gap_frac(&cc.all[c]) > o.column_gap_cutoff {
                return None;
            }
            let sp = matrix_sum_pairs(&cc.groups[c], o.matrix, o.include_gaps);
            Some(match o.method {
                Method::Original => sp,
                Method::Modified => sp * modified_jsd(&cc.groups[c], o.include_gaps).1,
            })
        })
        .collect();
    if o.normalize {
        norm01(&mut scores);
    }
    if o.cons_win_len > 0 {
        let present: Vec<bool> = scores.iter().map(|s| s.is_some()).collect();
        let cons: Vec<Option<f64>> = (0..msa.ncol)
            .map(|c| {
                if !present[c] {
                    return None;
                }
                let mut jsd = js_divergence(&cc.all[c], msa.n, o.include_gaps);
                if o.method == Method::Modified && groups.len() > 2 {
                    jsd *= modified_jsd(&cc.groups[c], o.include_gaps).0;
                }
                Some(jsd)
            })
            .collect();
        let mut win = window_average(&cons, &present, o.cons_win_len);
        norm01(&mut win);
        for (s, w) in scores.iter_mut().zip(&win) {
            if let (Some(sv), Some(wv)) = (s.as_mut(), w) {
                *sv = (1.0 - o.lamb) * wv + o.lamb * *sv;
            }
        }
    }
    scores
}

#[derive(Debug, Clone)]
pub struct Row1d {
    pub rank: usize,
    /// 1-based MSA column.
    pub msa_index: usize,
    pub ref_index: Option<usize>,
    /// Rounded to 4 decimals (the CLI reports it as both `jsd` and `score`).
    pub score: f64,
    /// Per group, counts in [`DISPLAY`] order.
    pub counts: Vec<[u32; Q]>,
}

#[derive(Debug, Clone)]
pub struct Result1d {
    pub group_names: Vec<String>,
    pub rows: Vec<Row1d>,
    /// pandas prints `ref_index` as float when any scored column maps to a reference gap.
    pub ref_index_is_float: bool,
}

/// `score_1d` from the adapter: ranked rows with reference mapping and counts.
pub fn score_1d(
    msa: &GsMsa,
    groups: &[(String, Vec<String>)],
    o: &GroupSimOptions,
) -> Result<Result1d, Error> {
    let groups = msa.resolve_groups(groups)?;
    let raw = scores_1d(msa, &groups, o);
    let mut rows: Vec<Row1d> = raw
        .iter()
        .enumerate()
        .filter_map(|(c, s)| {
            s.map(|v| Row1d {
                rank: 0,
                msa_index: c + 1,
                ref_index: None,
                score: py_round(v, 4),
                counts: Vec::new(),
            })
        })
        .collect();
    rows.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let group_names = groups.iter().map(|g| g.0.clone()).collect();
    if rows.is_empty() {
        return Ok(Result1d {
            group_names,
            rows,
            ref_index_is_float: false,
        });
    }
    let reference = msa.reference_row(o.reference.as_deref())?;
    let refnum = msa.ref_numbers(reference);
    for r in rows.iter_mut() {
        r.ref_index = refnum[r.msa_index - 1];
    }
    let ref_index_is_float = rows.iter().any(|r| r.ref_index.is_none());
    if o.ref_positions_only {
        rows.retain(|r| r.ref_index.is_some());
    }
    for (k, r) in rows.iter_mut().enumerate() {
        r.rank = k + 1;
        let c = r.msa_index - 1;
        r.counts = groups
            .iter()
            .map(|(_, members)| {
                let mut cnt = [0u32; Q];
                for &s in members {
                    cnt[msa.at(s, c)] += 1;
                }
                cnt
            })
            .collect();
    }
    Ok(Result1d {
        group_names,
        rows,
        ref_index_is_float,
    })
}

fn counts_json(c: &[u32; Q]) -> String {
    let parts: Vec<String> = DISPLAY
        .iter()
        .map(|&sym| {
            format!(
                "\"{}\": {}",
                sym as char,
                c[AMINO.iter().position(|&x| x == sym).unwrap()]
            )
        })
        .collect();
    format!("{{{}}}", parts.join(", "))
}

impl Result1d {
    fn ref_text(&self, r: &Row1d) -> String {
        match r.ref_index {
            None => String::new(),
            Some(v) if self.ref_index_is_float => format!("{v}.0"),
            Some(v) => v.to_string(),
        }
    }

    /// `data/groupsim_1d_scores.csv` exactly as the CLI writes it.
    pub fn to_csv(&self) -> String {
        if self.rows.is_empty() {
            return "\n".into();
        }
        let mut header = vec![
            "rank".to_string(),
            "msa_index".into(),
            "ref_index".into(),
            "jsd".into(),
            "score".into(),
        ];
        header.extend(self.group_names.iter().map(|g| format!("{g}_counts")));
        let mut out = csv_line(&header);
        out.push('\n');
        for r in &self.rows {
            let mut f = vec![
                r.rank.to_string(),
                r.msa_index.to_string(),
                self.ref_text(r),
                py_float(r.score),
                py_float(r.score),
            ];
            f.extend(r.counts.iter().map(counts_json));
            out.push_str(&csv_line(&f));
            out.push('\n');
        }
        out
    }

    /// `results_df.to_json(orient="records")` as injected into `groupsim_1d.html`.
    pub fn to_records_json(&self) -> String {
        let recs: Vec<String> = self
            .rows
            .iter()
            .map(|r| {
                let refv = match r.ref_index {
                    None => "null".to_string(),
                    Some(v) if self.ref_index_is_float => format!("{v}.0"),
                    Some(v) => v.to_string(),
                };
                let mut s = format!(
                    "{{\"rank\":{},\"msa_index\":{},\"ref_index\":{},\"jsd\":{},\"score\":{}",
                    r.rank,
                    r.msa_index,
                    refv,
                    json_num(r.score),
                    json_num(r.score)
                );
                for (g, c) in self.group_names.iter().zip(&r.counts) {
                    s.push_str(&format!(
                        ",{}:{}",
                        json_str(&format!("{g}_counts")),
                        json_str(&counts_json(c))
                    ));
                }
                s.push('}');
                s
            })
            .collect();
        format!("[{}]", recs.join(","))
    }
}

fn json_num(x: f64) -> String {
    if x.is_finite() {
        format!("{x}")
    } else {
        "null".into()
    }
}

// ----------------------------------------------------------------- 2D ----

#[derive(Debug, Clone)]
pub struct Row2d {
    /// 1-based MSA columns.
    pub msa_i: usize,
    pub msa_j: usize,
    pub ref_i: Option<usize>,
    pub ref_j: Option<usize>,
    pub score: f64,
    /// Per group: residue pairs (e.g. `"GS"`) with counts, in first-seen order.
    pub counts: Vec<Vec<([u8; 2], u32)>>,
}

#[derive(Debug, Clone)]
pub struct Result2d {
    pub group_names: Vec<String>,
    pub rows: Vec<Row2d>,
}

/// 2D (column-pair) GroupSim (`groupsim_2D.groupsim_2d_scores` + adapter `score_2d`).
pub fn score_2d(
    msa: &GsMsa,
    groups: &[(String, Vec<String>)],
    o: &GroupSimOptions,
) -> Result<Result2d, Error> {
    let groups = msa.resolve_groups(groups)?;
    let cc = column_counts(msa, &groups);
    let ncol = msa.ncol;
    let ok: Vec<bool> = (0..ncol)
        .map(|c| {
            gap_frac(&cc.all[c]) <= o.column_gap_cutoff
                && cc.groups[c]
                    .iter()
                    .all(|g| gap_frac(g) <= o.group_gap_cutoff)
        })
        .collect();
    let valid: Vec<usize> = (0..ncol).filter(|&c| ok[c]).collect();
    let g = groups.len();
    let sizes: Vec<usize> = groups.iter().map(|x| x.1.len()).collect();
    let total_members: usize = sizes.iter().sum();

    // Pair scores for all valid column pairs, parallel over the first column.
    let mut pairs: Vec<(usize, usize, f64)> = valid
        .par_iter()
        .enumerate()
        .flat_map_iter(|(vi, &c1)| {
            let groups = &groups;
            let sizes = &sizes;
            valid[vi + 1..].iter().map(move |&c2| {
                let mut within = 0.0;
                let mut cells: Vec<Vec<u32>> = Vec::with_capacity(g);
                let mut gapped = 0usize;
                for (k, (_, members)) in groups.iter().enumerate() {
                    let mut cnt = vec![0u32; Q * Q];
                    for &s in members {
                        let (a, b) = (msa.at(s, c1), msa.at(s, c2));
                        cnt[a * Q + b] += 1;
                        if a == GAP as usize || b == GAP as usize {
                            gapped += 1;
                        }
                    }
                    let n = sizes[k] as u64;
                    if n >= 2 {
                        let same: u64 = cnt
                            .iter()
                            .map(|&x| x as u64 * (x as u64).saturating_sub(1) / 2)
                            .sum();
                        within += same as f64 / ((n * (n - 1) / 2) as f64);
                    }
                    cells.push(cnt);
                }
                within /= g as f64;
                let (mut between, mut np) = (0.0, 0.0);
                for g1 in 0..g {
                    for g2 in 0..g1 {
                        np += 1.0;
                        let s: u64 = cells[g1]
                            .iter()
                            .zip(&cells[g2])
                            .map(|(&a, &b)| a as u64 * b as u64)
                            .sum();
                        let denom = (sizes[g1] * sizes[g2]) as f64;
                        if denom > 0.0 {
                            between += s as f64 / denom;
                        }
                    }
                }
                if np > 0.0 {
                    between /= np;
                }
                let frac = if total_members == 0 {
                    0.0
                } else {
                    gapped as f64 / total_members as f64
                };
                (c1, c2, (1.0 - frac) * (within - between))
            })
        })
        .collect();

    if o.normalize && !pairs.is_empty() {
        let mn = pairs.iter().map(|p| p.2).fold(f64::INFINITY, f64::min);
        let mx = pairs.iter().map(|p| p.2).fold(f64::NEG_INFINITY, f64::max);
        let rng = mx - mn;
        for p in pairs.iter_mut() {
            p.2 = if rng == 0.0 { 1.0 } else { (p.2 - mn) / rng };
        }
    }
    if o.cons_win_len > 0 {
        let cons: Vec<Option<f64>> = (0..ncol)
            .map(|c| Some(js_divergence(&cc.all[c], msa.n, false)))
            .collect();
        let mut win = window_average(&cons, &vec![true; ncol], o.cons_win_len);
        norm01(&mut win);
        for p in pairs.iter_mut() {
            let avg = 0.5 * (win[p.0].unwrap() + win[p.1].unwrap());
            p.2 = (1.0 - o.lamb) * avg + o.lamb * p.2;
        }
    }

    let reference = msa.reference_row(o.reference.as_deref())?;
    let refnum = msa.ref_numbers(reference);
    let mut rows: Vec<Row2d> = pairs
        .into_iter()
        .map(|(c1, c2, s)| Row2d {
            msa_i: c1 + 1,
            msa_j: c2 + 1,
            ref_i: refnum[c1],
            ref_j: refnum[c2],
            score: py_round(s, 4),
            counts: Vec::new(),
        })
        .collect();
    // Python iterates pairs in (c1, c2) order and sorts stably by rounded score.
    rows.sort_by(|a, b| (a.msa_i, a.msa_j).cmp(&(b.msa_i, b.msa_j)));
    rows.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    if o.ref_positions_only {
        rows.retain(|r| r.ref_i.is_some() && r.ref_j.is_some());
    }
    rows.par_iter_mut().for_each(|r| {
        r.counts = groups
            .iter()
            .map(|(_, members)| {
                let mut seen: Vec<([u8; 2], u32)> = Vec::new();
                for &s in members {
                    let key = [msa.row_char(s, r.msa_i - 1), msa.row_char(s, r.msa_j - 1)];
                    match seen.iter_mut().find(|(k, _)| *k == key) {
                        Some(e) => e.1 += 1,
                        None => seen.push((key, 1)),
                    }
                }
                seen
            })
            .collect();
    });
    Ok(Result2d {
        group_names: groups.into_iter().map(|g| g.0).collect(),
        rows,
    })
}

impl Result2d {
    /// `groupsim_2d_scores.csv` (`with_counts = false`) or
    /// `groupsim_2d_scores_with_counts.csv` (`true`).
    pub fn to_csv(&self, with_counts: bool) -> String {
        if self.rows.is_empty() {
            return "\n".into();
        }
        let mut header = vec!["msa_index".to_string(), "ref_index".into(), "score".into()];
        if with_counts {
            header.extend(self.group_names.iter().map(|g| format!("{g}_counts")));
        }
        let mut out = String::with_capacity(self.rows.len() * if with_counts { 160 } else { 40 });
        out.push_str(&csv_line(&header));
        out.push('\n');
        for r in &self.rows {
            let refs = match (r.ref_i, r.ref_j) {
                (Some(a), Some(b)) => format!("({a}, {b})"),
                _ => String::new(),
            };
            let mut f = vec![
                format!("({}, {})", r.msa_i, r.msa_j),
                refs,
                py_float(r.score),
            ];
            if with_counts {
                for c in &r.counts {
                    let parts: Vec<String> = c
                        .iter()
                        .map(|(k, n)| format!("\"{}{}\": {}", k[0] as char, k[1] as char, n))
                        .collect();
                    f.push(format!("{{{}}}", parts.join(", ")));
                }
            }
            out.push_str(&csv_line(&f));
            out.push('\n');
        }
        out
    }
}
