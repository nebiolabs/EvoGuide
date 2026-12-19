//! Common residue-pair tables (`evoguide.coevo.csv_pair_processor`).
//!
//! For every pair of gap-filtered columns, counts residue pairs and reports the
//! reference pair (the chosen reference sequence) and the most frequent non-reference pair under
//! three exclusion rules. Ties go to the pair seen first in sequence order, as with
//! Python's `Counter` + `max`.

use rayon::prelude::*;

use crate::fasta::{Alignment, ENCODE, GAP};
use crate::table::{csv_line, py_float, py_round};

const Q: usize = 21;
const AMINO: &[u8; 21] = b"ARNDCQEGHILKMFPSTWYV-";

#[derive(Debug, Clone, Copy)]
pub struct Top {
    pub a: u8,
    pub b: u8,
    pub count: u32,
}

#[derive(Debug, Clone)]
pub struct PairRow {
    pub msa_i: usize,
    pub msa_j: usize,
    /// 1-based reference residue number, or `None` where the reference has a gap.
    pub ref_i: Option<usize>,
    pub ref_j: Option<usize>,
    pub ref_a: u8,
    pub ref_b: u8,
    pub ref_pair_count: u32,
    pub ref_i_count: u32,
    pub ref_j_count: u32,
    pub nonref: Top,
    pub nonref_pf: Option<Top>,
    pub nonref_ff: Option<Top>,
    counts_i: [u32; Q],
    counts_j: [u32; Q],
}

#[derive(Debug, Clone)]
pub struct PairTables {
    pub n: usize,
    pub rows: Vec<PairRow>,
}

#[inline]
fn idx(c: u8) -> usize {
    AMINO.iter().position(|&x| x == c).unwrap()
}

/// Build the pair tables (`process_fasta_to_pair_tables`). `reference` is the row
/// index of the reference sequence. Columns are filtered exactly as the
/// coevolution analysis filters them, so the two agree: the gap filter, then (when
/// `filter_on_ref`) the reference filter.
pub fn pair_tables(
    aln: &Alignment,
    gap_cutoff: f64,
    reference: usize,
    filter_on_ref: bool,
) -> PairTables {
    let (n, ncol) = (aln.n, aln.ncol);
    // Upper-cased; anything else is a gap (amino_acid_to_int).
    let states: Vec<u8> = aln
        .raw
        .iter()
        .map(|&b| ENCODE[b.to_ascii_uppercase() as usize])
        .collect();
    let mut gaps = vec![0usize; ncol];
    for row in states.chunks_exact(ncol) {
        for (g, &s) in gaps.iter_mut().zip(row) {
            *g += (s == GAP) as usize;
        }
    }
    let ref_raw = aln.row(reference);
    let kept: Vec<usize> = (0..ncol)
        .filter(|&c| (gaps[c] as f64 / n as f64) < gap_cutoff)
        .filter(|&c| !filter_on_ref || ENCODE[ref_raw[c] as usize] != GAP)
        .collect();
    let cols: Vec<Vec<u8>> = kept
        .iter()
        .map(|&c| (0..n).map(|s| states[s * ncol + c]).collect())
        .collect();
    let col_counts: Vec<[u32; Q]> = cols
        .iter()
        .map(|col| {
            let mut c = [0u32; Q];
            col.iter().for_each(|&x| c[x as usize] += 1);
            c
        })
        .collect();
    // Ungapped reference position: residues (raw char != '-') up to and including
    // the column; `None` where the reference itself has a gap.
    let mut prefix = vec![0usize; ncol + 1];
    for c in 0..ncol {
        prefix[c + 1] = prefix[c] + (ref_raw[c] != b'-') as usize;
    }

    let k = kept.len();
    let rows: Vec<PairRow> = (0..k)
        .into_par_iter()
        .flat_map_iter(|i| {
            let (cols, col_counts, kept, prefix) = (&cols, &col_counts, &kept, &prefix);
            let mut count = vec![0u32; Q * Q];
            let mut first = vec![u32::MAX; Q * Q];
            (i + 1..k).filter_map(move |j| {
                count.fill(0);
                first.fill(u32::MAX);
                let (ci, cj) = (&cols[i], &cols[j]);
                for s in 0..n {
                    let cell = ci[s] as usize * Q + cj[s] as usize;
                    if count[cell] == 0 {
                        first[cell] = s as u32;
                    }
                    count[cell] += 1;
                }
                let (ra, rb) = (ci[reference] as usize, cj[reference] as usize);
                let ref_cell = ra * Q + rb;
                let best = |keep: &dyn Fn(usize, usize) -> bool| -> Option<Top> {
                    let mut top: Option<(u32, u32, usize)> = None; // (count, first, cell)
                    for cell in 0..Q * Q {
                        let c = count[cell];
                        if c == 0 || cell == ref_cell || !keep(cell / Q, cell % Q) {
                            continue;
                        }
                        let better = match top {
                            None => true,
                            Some((tc, tf, _)) => c > tc || (c == tc && first[cell] < tf),
                        };
                        if better {
                            top = Some((c, first[cell], cell));
                        }
                    }
                    top.map(|(c, _, cell)| Top {
                        a: AMINO[cell / Q],
                        b: AMINO[cell % Q],
                        count: c,
                    })
                };
                let nonref = best(&|_, _| true)?;
                let nonref_pf = best(&|a, b| a != ra && b != rb);
                let nonref_ff = best(&|a, b| a != ra && a != rb && b != ra && b != rb);
                let (mi, mj) = (kept[i] + 1, kept[j] + 1);
                let refnum = |c: usize, m: usize| {
                    if ref_raw[c] == b'-' {
                        None
                    } else {
                        Some(prefix[m])
                    }
                };
                Some(PairRow {
                    msa_i: mi,
                    msa_j: mj,
                    ref_i: refnum(kept[i], mi),
                    ref_j: refnum(kept[j], mj),
                    ref_a: AMINO[ra],
                    ref_b: AMINO[rb],
                    ref_pair_count: count[ref_cell],
                    ref_i_count: col_counts[i][ra],
                    ref_j_count: col_counts[j][rb],
                    nonref,
                    nonref_pf,
                    nonref_ff,
                    counts_i: col_counts[i],
                    counts_j: col_counts[j],
                })
            })
        })
        .collect();
    PairTables { n, rows }
}

/// Which of the three CLI tables to write.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairTable {
    /// `*_pairs_all_nonref.csv`
    AllNonref,
    /// `*_pairs_position_filtered.csv`
    PositionFiltered,
    /// `*_pairs_fully_filtered.csv`
    FullyFiltered,
}

impl PairTables {
    fn freq(&self, c: u32) -> String {
        py_float(py_round(c as f64 / self.n as f64 * 100.0, 1))
    }

    /// CSV for one table, sorted by the non-reference pair frequency (descending,
    /// stable, as in the CLI).
    pub fn to_csv(&self, table: PairTable) -> String {
        let tag = match table {
            PairTable::AllNonref => "nonref",
            PairTable::PositionFiltered => "nonref_pf",
            PairTable::FullyFiltered => "nonref_ff",
        };
        let mut header: Vec<String> = [
            "msa_i",
            "msa_j",
            "ref_i",
            "ref_j",
            "ref_pair_aa",
            "ref_pair_count",
            "ref_pair_freq",
            "ref_i_aa",
            "ref_i_count",
            "ref_i_freq",
            "ref_j_aa",
            "ref_j_count",
            "ref_j_freq",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        for suffix in [
            "pair_aa",
            "pair_count",
            "pair_freq",
            "i_aa",
            "i_count",
            "i_freq",
            "j_aa",
            "j_count",
            "j_freq",
        ] {
            header.push(format!("{tag}_{suffix}"));
        }
        let mut sel: Vec<(&PairRow, Top)> = self
            .rows
            .iter()
            .filter_map(|r| {
                let t = match table {
                    PairTable::AllNonref => Some(r.nonref),
                    PairTable::PositionFiltered => r.nonref_pf,
                    PairTable::FullyFiltered => r.nonref_ff,
                };
                t.map(|t| (r, t))
            })
            .collect();
        sel.sort_by_key(|s| std::cmp::Reverse(s.1.count));
        let mut out = String::with_capacity(sel.len() * 110 + 400);
        out.push_str(&csv_line(&header));
        out.push('\n');
        for (r, t) in sel {
            let ci = r.counts_i[idx(t.a)];
            let cj = r.counts_j[idx(t.b)];
            let fields = [
                r.msa_i.to_string(),
                r.msa_j.to_string(),
                r.ref_i.map(|v| v.to_string()).unwrap_or_default(),
                r.ref_j.map(|v| v.to_string()).unwrap_or_default(),
                format!("{}/{}", r.ref_a as char, r.ref_b as char),
                r.ref_pair_count.to_string(),
                self.freq(r.ref_pair_count),
                (r.ref_a as char).to_string(),
                r.ref_i_count.to_string(),
                self.freq(r.ref_i_count),
                (r.ref_b as char).to_string(),
                r.ref_j_count.to_string(),
                self.freq(r.ref_j_count),
                format!("{}/{}", t.a as char, t.b as char),
                t.count.to_string(),
                self.freq(t.count),
                (t.a as char).to_string(),
                ci.to_string(),
                self.freq(ci),
                (t.b as char).to_string(),
                cj.to_string(),
                self.freq(cj),
            ];
            out.push_str(&csv_line(&fields));
            out.push('\n');
        }
        out
    }
}
