//! Column filtering and sequence weighting (`mk_msa` + `filter_on_ref` in the CLI).

use rayon::prelude::*;

use crate::fasta::{Alignment, ENCODE, GAP};
use crate::Error;

/// Encoded, column-filtered alignment ready for GREMLIN.
#[derive(Debug, Clone)]
pub struct ModelMsa {
    /// Number of sequences.
    pub n: usize,
    /// Number of modeled columns.
    pub l: usize,
    /// Encoded states, row-major `n * l`.
    pub states: Vec<u8>,
    /// 0-based original alignment column of each modeled column.
    pub columns: Vec<usize>,
    /// Per-sequence weights (1 / number of neighbours at >= `eff_cutoff` identity).
    pub weights: Vec<f32>,
    /// Sum of weights.
    pub neff: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct FilterOptions {
    pub gap_cutoff: f64,
    pub eff_cutoff: f64,
    pub filter_on_ref: bool,
}

impl Default for FilterOptions {
    fn default() -> Self {
        Self {
            gap_cutoff: 0.5,
            eff_cutoff: 0.9,
            filter_on_ref: true,
        }
    }
}

/// Columns whose gap fraction is `< gap_cutoff` (CLI `filt_gaps`).
pub fn gap_filtered_columns(states: &[u8], n: usize, ncol: usize, gap_cutoff: f64) -> Vec<usize> {
    let mut gaps = vec![0u32; ncol];
    for row in states.chunks_exact(ncol) {
        for (g, &s) in gaps.iter_mut().zip(row) {
            *g += (s == GAP) as u32;
        }
    }
    (0..ncol)
        .filter(|&c| (gaps[c] as f64 / n as f64) < gap_cutoff)
        .collect()
}

/// Gather the given columns into a new row-major matrix.
pub fn select_columns(states: &[u8], ncol: usize, columns: &[usize]) -> Vec<u8> {
    let mut out = Vec::with_capacity(states.len() / ncol.max(1) * columns.len());
    for row in states.chunks_exact(ncol) {
        out.extend(columns.iter().map(|&c| row[c]));
    }
    out
}

/// Sequence weights: `1 / #{m : identity(n, m) >= cutoff}`, where identity counts
/// matching states (gap == gap counts as a match) over all `l` columns. Identical
/// to the CLI `get_eff`. O(N^2 L), parallel over rows.
pub fn sequence_weights(states: &[u8], n: usize, l: usize, cutoff: f64) -> Vec<f32> {
    if n == 0 || l == 0 {
        return vec![1.0; n];
    }
    let lf = l as f64;
    (0..n)
        .into_par_iter()
        .map(|i| {
            let a = &states[i * l..(i + 1) * l];
            let mut count = 0u32;
            for j in 0..n {
                let b = &states[j * l..(j + 1) * l];
                if (matches(a, b) as f64 / lf) >= cutoff {
                    count += 1;
                }
            }
            (1.0f64 / count as f64) as f32
        })
        .collect()
}

#[inline]
fn matches(a: &[u8], b: &[u8]) -> u32 {
    // Accumulate in u8 lanes for <=255 bytes at a time so LLVM emits packed compares.
    let mut total = 0u32;
    for (ca, cb) in a.chunks(255).zip(b.chunks(255)) {
        let mut acc = 0u8;
        for (x, y) in ca.iter().zip(cb) {
            acc = acc.wrapping_add((x == y) as u8);
        }
        total += acc as u32;
    }
    total
}

/// Build the modeled MSA exactly as the CLI does:
/// 1. drop columns with gap fraction >= `gap_cutoff`;
/// 2. compute sequence weights on those columns;
/// 3. if `filter_on_ref`, additionally drop columns the reference cannot model,
///    i.e. where the reference residue encodes as a gap (`-`, or a non-standard
///    character such as X/B/Z). Weights are *not* recomputed, matching
///    `run_gremlin_analysis`. Reference *numbering* still counts X as a residue,
///    so residue numbers keep following the reference protein.
pub fn build_model_msa(
    aln: &Alignment,
    reference: usize,
    opts: &FilterOptions,
) -> Result<ModelMsa, Error> {
    let encoded = aln.encode();
    let mut columns = gap_filtered_columns(&encoded, aln.n, aln.ncol, opts.gap_cutoff);
    let gap_filtered = select_columns(&encoded, aln.ncol, &columns);
    let weights = sequence_weights(&gap_filtered, aln.n, columns.len(), opts.eff_cutoff);
    let neff = weights.iter().map(|&w| w as f64).sum();

    let states = if opts.filter_on_ref {
        let ref_row = aln.row(reference);
        let keep: Vec<usize> = (0..columns.len())
            .filter(|&k| ENCODE[ref_row[columns[k]] as usize] != GAP)
            .collect();
        let narrowed = select_columns(&gap_filtered, columns.len(), &keep);
        columns = keep.iter().map(|&k| columns[k]).collect();
        narrowed
    } else {
        gap_filtered
    };
    if columns.len() < 2 {
        return Err(Error::Input(format!(
            "only {} column(s) remain after gap/reference filtering; at least 2 are required",
            columns.len()
        )));
    }
    Ok(ModelMsa {
        n: aln.n,
        l: columns.len(),
        states,
        columns,
        weights,
        neff,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fasta::parse_fasta;

    #[test]
    fn weights_match_bruteforce() {
        let aln = parse_fasta(b">a\nACDE\n>b\nACDF\n>c\nWWWW\n>d\nACDE\n").unwrap();
        let st = aln.encode();
        let w = sequence_weights(&st, 4, 4, 0.75);
        // a,b,d mutually >=75% identical; c alone.
        assert_eq!(w, vec![1.0 / 3.0, 1.0 / 3.0, 1.0, 1.0 / 3.0]);
    }

    #[test]
    fn filter_order_matches_cli() {
        // column 1 gappy (2/3 gaps), column 3 gap in reference only.
        let aln = parse_fasta(b">r\nA-C-\n>s\nA-CD\n>t\nAACD\n").unwrap();
        let m = build_model_msa(&aln, 0, &FilterOptions::default()).unwrap();
        assert_eq!(m.columns, vec![0, 2]);
        // weights computed on columns [0,2,3] before the reference filter.
        assert!((m.neff - (1.0 / 1.0 + 1.0 / 2.0 + 1.0 / 2.0)).abs() < 1e-6);
    }
}
