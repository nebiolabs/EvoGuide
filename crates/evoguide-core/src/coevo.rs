//! Coevolution pipeline: `run_gremlin_analysis` + `get_mtx` + `extract_gremlin_couplings`.

use crate::fasta::{reference_labels, Alignment};
use crate::gremlin::{self, GremlinOptions, Mrf, Progress};
use crate::msa::{build_model_msa, FilterOptions, ModelMsa};
use crate::stats::{apc, boxcox_zscore};
use crate::table::{json_str, py_float, py_round};
use crate::Error;

/// CLI hard limit (`_MAX_COLUMNS` in coevo_analysis.py).
pub const CLI_MAX_COLUMNS: usize = 1800;

#[derive(Debug, Clone)]
pub struct CoevoOptions {
    pub filter: FilterOptions,
    pub gremlin: GremlinOptions,
    pub min_sep: usize,
    /// Reference header; `None` = first sequence.
    pub reference: Option<String>,
    pub max_columns: usize,
}

impl Default for CoevoOptions {
    fn default() -> Self {
        Self {
            filter: FilterOptions::default(),
            gremlin: GremlinOptions::default(),
            min_sep: 0,
            reference: None,
            max_columns: CLI_MAX_COLUMNS,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Contact {
    /// 1-based MSA columns.
    pub msa_i: usize,
    pub msa_j: usize,
    pub zscore: f64,
    pub ref_i: Option<String>,
    pub ref_j: Option<String>,
}

#[derive(Debug, Clone)]
pub struct CoevoResult {
    pub reference_index: usize,
    pub msa: ModelMsa,
    pub mrf: Mrf,
    /// Sorted by descending z-score, filtered by `min_sep`.
    pub contacts: Vec<Contact>,
    pub couplings: CouplingView,
}

pub fn resolve_reference(aln: &Alignment, name: Option<&str>) -> Result<usize, Error> {
    match name {
        None => Ok(0),
        Some(h) => aln.index_of(h).ok_or_else(|| {
            Error::Input(format!("reference sequence '{h}' not found in alignment"))
        }),
    }
}

/// Prepare the modeled MSA (cheap) so callers can show limits/estimates before fitting.
pub fn prepare(aln: &Alignment, opts: &CoevoOptions) -> Result<(usize, ModelMsa), Error> {
    let reference = resolve_reference(aln, opts.reference.as_deref())?;
    let msa = build_model_msa(aln, reference, &opts.filter)?;
    if msa.l > opts.max_columns {
        return Err(Error::TooLarge(format!(
            "{} columns remain after filtering; the maximum is {}. Enable reference filtering, \
             strengthen gap filtering, or trim the alignment.",
            msa.l, opts.max_columns
        )));
    }
    Ok((reference, msa))
}

/// Neff/L below this: too few effective sequences for meaningful couplings
/// (Kamisetty et al. 2013; Ovchinnikov et al. 2014).
pub const NEFF_PER_L_USABLE: f64 = 1.0;
/// Neff/L at or above this: couplings are reliable.
pub const NEFF_PER_L_RELIABLE: f64 = 5.0;

/// Alignment depth, Neff/L. L is the length of the reference sequence (its
/// non-gap characters), not the number of modeled columns. Same fields as
/// `alignment_depth()` in the Python CLI, and `data/alignment_depth.json`.
#[derive(Debug, Clone)]
pub struct AlignmentDepth {
    /// Sum of sequence weights (see `ModelMsa::weights`).
    pub neff: f64,
    /// L: residues in the reference sequence.
    pub reference_length: usize,
    /// `neff / reference_length` (0 for an empty reference).
    pub neff_per_l: f64,
    pub reference: String,
    pub n_sequences: usize,
    pub modeled_columns: usize,
    pub eff_cutoff: f64,
    pub gap_cutoff: f64,
    pub filter_on_ref: bool,
}

impl AlignmentDepth {
    pub fn new(aln: &Alignment, reference: usize, msa: &ModelMsa, filter: &FilterOptions) -> Self {
        let reference_length = aln.row(reference).iter().filter(|&&c| c != b'-').count();
        Self {
            neff: msa.neff,
            reference_length,
            neff_per_l: if reference_length > 0 {
                msa.neff / reference_length as f64
            } else {
                0.0
            },
            reference: aln.headers[reference].clone(),
            n_sequences: msa.n,
            modeled_columns: msa.l,
            eff_cutoff: filter.eff_cutoff,
            gap_cutoff: filter.gap_cutoff,
            filter_on_ref: filter.filter_on_ref,
        }
    }

    /// `"low"` (< 1), `"moderate"` (1 to < 5) or `"good"` (≥ 5).
    pub fn level(&self) -> &'static str {
        if self.neff_per_l < NEFF_PER_L_USABLE {
            "low"
        } else if self.neff_per_l < NEFF_PER_L_RELIABLE {
            "moderate"
        } else {
            "good"
        }
    }

    pub fn to_json(&self) -> String {
        format!(
            "{{\"neff\": {}, \"reference_length\": {}, \"neff_per_l\": {}, \"level\": {}, \
             \"usable_min\": {}, \"reliable_min\": {}, \"reference\": {}, \"n_sequences\": {}, \
             \"modeled_columns\": {}, \"eff_cutoff\": {}, \"gap_cutoff\": {}, \"filter_on_ref\": {}}}",
            py_float(py_round(self.neff, 2)),
            self.reference_length,
            py_float(py_round(self.neff_per_l, 6)),
            json_str(self.level()),
            py_float(NEFF_PER_L_USABLE),
            py_float(NEFF_PER_L_RELIABLE),
            json_str(&self.reference),
            self.n_sequences,
            self.modeled_columns,
            py_float(self.eff_cutoff),
            py_float(self.gap_cutoff),
            self.filter_on_ref,
        )
    }
}

/// Full analysis. Returns `Ok(None)` if cancelled.
pub fn run(
    aln: &Alignment,
    opts: &CoevoOptions,
    progress: &mut Progress,
) -> Result<Option<CoevoResult>, Error> {
    let (reference, msa) = prepare(aln, opts)?;
    let Some(mrf) = gremlin::fit(&msa, &opts.gremlin, progress) else {
        return Ok(None);
    };
    Ok(Some(finish(aln, reference, msa, mrf, opts.min_sep)))
}

/// Post-fit scoring shared by all backends (CPU / WebGPU).
pub fn finish(
    aln: &Alignment,
    reference: usize,
    msa: ModelMsa,
    mrf: Mrf,
    min_sep: usize,
) -> CoevoResult {
    let contacts = contacts(&mrf, &msa.columns, aln.row(reference), min_sep);
    let couplings = CouplingView::new(&mrf, &msa.columns, aln.row(reference), min_sep);
    CoevoResult {
        reference_index: reference,
        msa,
        mrf,
        contacts,
        couplings,
    }
}

/// Frobenius norm → APC → Box-Cox z-score → filter/sort (CLI `get_mtx` + DataFrame logic).
pub fn contacts(
    mrf: &Mrf,
    columns: &[usize],
    reference_row: &[u8],
    min_sep: usize,
) -> Vec<Contact> {
    let l = mrf.l;
    let raw = mrf.frobenius_norms();
    let corrected = apc(&raw, l);
    let mut upper = Vec::with_capacity(l * (l - 1) / 2);
    for i in 0..l {
        for j in i + 1..l {
            upper.push(corrected[i * l + j]);
        }
    }
    let z = boxcox_zscore(&upper);
    let labels = reference_labels(reference_row);
    let mut out = Vec::new();
    let mut k = 0;
    for i in 0..l {
        for j in i + 1..l {
            let (ci, cj) = (columns[i], columns[j]);
            // One rule everywhere: keep pairs at least `min_sep` columns apart.
            if cj - ci >= min_sep {
                out.push(Contact {
                    msa_i: ci + 1,
                    msa_j: cj + 1,
                    zscore: (z[k] * 1e6).round() / 1e6,
                    ref_i: labels[ci].clone(),
                    ref_j: labels[cj].clone(),
                });
            }
            k += 1;
        }
    }
    out.sort_by(|a, b| {
        b.zscore
            .partial_cmp(&a.zscore)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    out
}

/// Format like pandas `to_csv` for `coevolution_contacts.csv`.
pub fn contacts_csv(contacts: &[Contact]) -> String {
    let mut s = String::with_capacity(contacts.len() * 32 + 32);
    s.push_str("msa_i,msa_j,zscore,ref_i,ref_j\n");
    for c in contacts {
        s.push_str(&format!(
            "{},{},{},{},{}\n",
            c.msa_i,
            c.msa_j,
            py_float(c.zscore),
            c.ref_i.as_deref().unwrap_or("-"),
            c.ref_j.as_deref().unwrap_or("-"),
        ));
    }
    s
}

/// z-scored coupling tensor used by the single-site dashboard
/// (`extract_gremlin_couplings`), over every column GREMLIN modeled. Values are
/// computed on demand from the MRF; only the normalisation constants are stored.
///
/// With `filter_on_ref` (the default) the modeled columns are exactly those where
/// the reference has a residue; without it, reference-gap columns are kept too,
/// with `ref_pos` 0 and `ref_aa` `-` (docs/cli-quirks.md C13).
#[derive(Debug, Clone)]
pub struct CouplingView {
    /// Index of each entry among the modeled columns.
    pub model_index: Vec<usize>,
    /// 1-based MSA column for each entry.
    pub msa_pos: Vec<usize>,
    /// 1-based reference residue number; 0 where the reference has a gap.
    pub ref_pos: Vec<usize>,
    /// Reference residue letter (`-` where the reference has a gap).
    pub ref_aa: Vec<u8>,
    pub min_sep: usize,
    pub mean: f64,
    pub std: f64,
}

impl CouplingView {
    pub fn new(mrf: &Mrf, columns: &[usize], reference_row: &[u8], min_sep: usize) -> Self {
        let mut ref_number = vec![0usize; reference_row.len()];
        let mut pos = 0;
        for (c, &ch) in reference_row.iter().enumerate() {
            if ch != b'-' {
                pos += 1;
                ref_number[c] = pos;
            }
        }
        let mut view = CouplingView {
            model_index: Vec::new(),
            msa_pos: Vec::new(),
            ref_pos: Vec::new(),
            ref_aa: Vec::new(),
            min_sep,
            mean: 0.0,
            std: 0.0,
        };
        // Every modeled column: dropping the reference-gap ones here would hide
        // couplings GREMLIN fitted (docs/cli-quirks.md C13). `ref_number` is 0 at
        // a gap, which `positions_json` writes as null.
        for (k, &c) in columns.iter().enumerate() {
            view.model_index.push(k);
            view.msa_pos.push(c + 1);
            view.ref_pos.push(ref_number[c]);
            view.ref_aa.push(reference_row[c]);
        }
        // Mean/std over the scored entries only: self-pairs and pairs excluded by
        // `min_sep` carry no coupling, so including their zeros would shift every
        // z-score (docs/cli-quirks.md C6).
        let lr = view.model_index.len();
        let (mut s1, mut s2, mut allowed_pairs) = (0f64, 0f64, 0usize);
        for x in 0..lr {
            for y in x + 1..lr {
                if !view.pair_allowed(x, y) {
                    continue;
                }
                allowed_pairs += 1;
                let (i, j) = (view.model_index[x], view.model_index[y]);
                for a in 0..20 {
                    for b in 0..20 {
                        let w = mrf.w(i, a, j, b) as f64;
                        s1 += 2.0 * w;
                        s2 += 2.0 * w * w;
                    }
                }
            }
        }
        let total = (allowed_pairs * 2 * 400) as f64;
        if total > 0.0 {
            view.mean = s1 / total;
            view.std = (s2 / total - view.mean * view.mean).max(0.0).sqrt();
        }
        view
    }

    #[inline]
    pub fn pair_allowed(&self, x: usize, y: usize) -> bool {
        x != y && self.msa_pos[x].abs_diff(self.msa_pos[y]) >= self.min_sep
    }

    /// z-scored coupling between reference positions `x`, `y` (indices into this
    /// view), or NaN for a pair that was not scored (a self-pair, or closer than
    /// `min_sep`). The CLI's JSON writes those as `null`.
    pub fn zscore(&self, mrf: &Mrf, x: usize, a: usize, y: usize, b: usize) -> f64 {
        if !self.pair_allowed(x, y) {
            return f64::NAN;
        }
        let w = mrf.w(self.model_index[x], a, self.model_index[y], b) as f64;
        if self.std > 0.0 {
            (w - self.mean) / self.std
        } else {
            0.0
        }
    }

    /// Number of reference positions.
    pub fn len(&self) -> usize {
        self.model_index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.model_index.is_empty()
    }

    /// `scores[x][a][:][:]` flattened (`len() * 20`), i.e. what the single-site
    /// dashboard reads for one residue at one position.
    pub fn row(&self, mrf: &Mrf, x: usize, a: usize) -> Vec<f32> {
        let lr = self.len();
        let mut out = vec![0f32; lr * 20];
        for y in 0..lr {
            for b in 0..20 {
                out[y * 20 + b] = self.zscore(mrf, x, a, y, b) as f32;
            }
        }
        out
    }

    /// `positions` array of `gremlin_couplings.json`. `refPos` is null where the
    /// reference has a gap, as the pair tables leave `ref_i`/`ref_j` blank there.
    pub fn positions_json(&self) -> String {
        let items: Vec<String> = (0..self.len())
            .map(|k| {
                let ref_pos = match self.ref_pos[k] {
                    0 => "null".to_string(),
                    p => p.to_string(),
                };
                format!(
                    "{{\"msaPos\":{},\"refPos\":{},\"refAA\":{}}}",
                    self.msa_pos[k],
                    ref_pos,
                    json_str(&(self.ref_aa[k] as char).to_string())
                )
            })
            .collect();
        format!("[{}]", items.join(","))
    }

    /// The CLI's `data/gremlin_couplings.json` (z-scores rounded to 3 decimals).
    /// Size grows as (20·L)²: ~150 MB at L = 263.
    pub fn to_json(&self, mrf: &Mrf) -> String {
        let lr = self.len();
        let mut s = String::with_capacity(lr * lr * 400 * 6 + 64);
        s.push_str("{\"positions\":");
        s.push_str(&self.positions_json());
        s.push_str(",\"alphabet\":\"ARNDCQEGHILKMFPSTWYV\",\"scores\":[");
        for x in 0..lr {
            if x > 0 {
                s.push(',');
            }
            s.push('[');
            for a in 0..20 {
                if a > 0 {
                    s.push(',');
                }
                s.push('[');
                for y in 0..lr {
                    if y > 0 {
                        s.push(',');
                    }
                    s.push('[');
                    for b in 0..20 {
                        if b > 0 {
                            s.push(',');
                        }
                        // np.round(z, 3): rint(z·1000)/1000; unscored pairs are null.
                        let z = self.zscore(mrf, x, a, y, b);
                        if z.is_nan() {
                            s.push_str("null");
                        } else {
                            s.push_str(&py_float((z * 1000.0).round_ties_even() / 1000.0));
                        }
                    }
                    s.push(']');
                }
                s.push(']');
            }
            s.push(']');
        }
        s.push_str(&format!("],\"min_sep\":{}}}", self.min_sep));
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gremlin::Mrf;

    /// L is the reference's residue count, whatever the column filters keep.
    #[test]
    fn depth_uses_reference_length() {
        let aln = crate::fasta::parse_fasta(
            b">ref\nAC-DEF--\n>a\nACADEFGH\n>b\nAC-DEYGH\n>c\nWWWWWWWW\n",
        )
        .unwrap();
        let opts = CoevoOptions::default();
        let (reference, msa) = prepare(&aln, &opts).unwrap();
        let depth = AlignmentDepth::new(&aln, reference, &msa, &opts.filter);
        assert_eq!(depth.reference_length, 5);
        assert_eq!(depth.modeled_columns, 5);
        assert!((depth.neff_per_l - msa.neff / 5.0).abs() < 1e-12);
        assert_eq!(depth.level(), "low");
        let json = depth.to_json();
        assert!(json.contains("\"reference_length\": 5"), "{json}");
        assert!(json.contains("\"level\": \"low\""), "{json}");
        assert!(json.contains("\"reference\": \"ref\""), "{json}");
    }

    /// Build an MRF with distinct couplings so the statistics are not degenerate.
    fn toy_mrf(l: usize) -> Mrf {
        let blocks = l * (l - 1) / 2;
        let w_tmp: Vec<f32> = (0..blocks * 400)
            .map(|k| ((k % 37) as f32 - 18.0) / 11.0)
            .collect();
        Mrf {
            l,
            v: vec![0.0; l * 20],
            w_tmp,
        }
    }

    /// With the statistics taken over the scored entries only, those entries are
    /// standardised: mean 0, standard deviation 1 (docs/cli-quirks.md C6).
    #[test]
    fn scored_zscores_are_standardised() {
        let l = 7;
        let mrf = toy_mrf(l);
        let columns: Vec<usize> = (0..l).map(|k| k * 2).collect();
        let reference_row: Vec<u8> = (0..l * 2).map(|_| b'A').collect();
        for min_sep in [0usize, 5] {
            let view = CouplingView::new(&mrf, &columns, &reference_row, min_sep);
            let mut vals = Vec::new();
            for x in 0..view.len() {
                for y in 0..view.len() {
                    for a in 0..20 {
                        for b in 0..20 {
                            let z = view.zscore(&mrf, x, a, y, b);
                            // Unscored pairs are NaN, never a number that looks real.
                            assert_eq!(z.is_nan(), !view.pair_allowed(x, y));
                            if !z.is_nan() {
                                vals.push(z);
                            }
                        }
                    }
                }
            }
            assert!(!vals.is_empty(), "min_sep {min_sep}: nothing scored");
            let n = vals.len() as f64;
            let mean = vals.iter().sum::<f64>() / n;
            let sd = (vals.iter().map(|z| (z - mean) * (z - mean)).sum::<f64>() / n).sqrt();
            assert!(mean.abs() < 1e-6, "min_sep {min_sep}: mean {mean}");
            assert!((sd - 1.0).abs() < 1e-6, "min_sep {min_sep}: sd {sd}");
        }
    }

    /// Without the reference filter, the modeled columns where the reference has
    /// a gap stay in the coupling view (docs/cli-quirks.md C13).
    #[test]
    fn reference_gap_columns_are_kept() {
        let l = 5;
        let mrf = toy_mrf(l);
        let columns: Vec<usize> = (0..l).map(|k| k * 2).collect();
        // Reference gaps at the modeled columns 2 and 6 (entries 1 and 3).
        let mut reference_row: Vec<u8> = (0..l * 2).map(|_| b'A').collect();
        reference_row[2] = b'-';
        reference_row[6] = b'-';
        let view = CouplingView::new(&mrf, &columns, &reference_row, 0);
        assert_eq!(view.len(), l);
        assert_eq!(view.msa_pos, vec![1, 3, 5, 7, 9]);
        // Reference numbering counts every non-gap column of the row, modeled or not.
        assert_eq!(view.ref_pos, vec![1, 0, 4, 0, 7]);
        assert_eq!(view.ref_aa, b"A-A-A");
        // A gap column carries real couplings, and its refPos is JSON null.
        assert!(view.zscore(&mrf, 1, 0, 3, 0).is_finite());
        let json = view.positions_json();
        assert!(
            json.contains("{\"msaPos\":3,\"refPos\":null,\"refAA\":\"-\"}"),
            "{json}"
        );
        assert!(
            json.contains("{\"msaPos\":5,\"refPos\":4,\"refAA\":\"A\"}"),
            "{json}"
        );
    }

    /// min_sep means the same thing for contacts and for couplings.
    #[test]
    fn min_sep_rule_is_shared() {
        let l = 6;
        let mrf = toy_mrf(l);
        let columns: Vec<usize> = (0..l).map(|k| k * 3).collect();
        let reference_row: Vec<u8> = (0..l * 3).map(|_| b'A').collect();
        let min_sep = 6;
        let kept = contacts(&mrf, &columns, &reference_row, min_sep);
        for c in &kept {
            assert!(c.msa_j - c.msa_i >= min_sep);
        }
        let view = CouplingView::new(&mrf, &columns, &reference_row, min_sep);
        for x in 0..view.len() {
            for y in 0..view.len() {
                let apart = view.msa_pos[x].abs_diff(view.msa_pos[y]);
                assert_eq!(view.pair_allowed(x, y), x != y && apart >= min_sep);
            }
        }
    }
}
