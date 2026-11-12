//! Coevolution pipeline: `run_gremlin_analysis` + `get_mtx` + `extract_gremlin_couplings`.

use crate::fasta::{reference_labels, Alignment};
use crate::gremlin::{self, GremlinOptions, Mrf, Progress};
use crate::msa::{build_model_msa, FilterOptions, ModelMsa};
use crate::stats::{apc, boxcox_zscore};
use crate::table::{json_str, py_float};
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
    let couplings = CouplingView::new(&mrf, &msa.columns, aln.row(reference), min_sep.max(1));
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
            if cj - ci > min_sep {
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

/// Reference-restricted, z-scored coupling tensor used by the single-site dashboard
/// (`extract_gremlin_couplings`). Values are computed on demand from the MRF; only
/// the normalisation constants are stored.
#[derive(Debug, Clone)]
pub struct CouplingView {
    /// Indices into the modeled columns that map to reference residues.
    pub model_index: Vec<usize>,
    /// 1-based MSA column for each entry.
    pub msa_pos: Vec<usize>,
    /// 1-based reference residue number.
    pub ref_pos: Vec<usize>,
    /// Reference residue letter.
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
        for (k, &c) in columns.iter().enumerate() {
            if reference_row[c] != b'-' {
                view.model_index.push(k);
                view.msa_pos.push(c + 1);
                view.ref_pos.push(ref_number[c]);
                view.ref_aa.push(reference_row[c]);
            }
        }
        // Mean/std over the full L×20×L×20 tensor including the zeroed entries.
        let lr = view.model_index.len();
        let total = (lr * 20) as f64 * (lr * 20) as f64;
        let (mut s1, mut s2) = (0f64, 0f64);
        for x in 0..lr {
            for y in x + 1..lr {
                if !view.pair_allowed(x, y) {
                    continue;
                }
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

    /// z-scored coupling between reference positions `x`, `y` (indices into this view).
    pub fn zscore(&self, mrf: &Mrf, x: usize, a: usize, y: usize, b: usize) -> f64 {
        let w = if self.pair_allowed(x, y) {
            mrf.w(self.model_index[x], a, self.model_index[y], b) as f64
        } else {
            0.0
        };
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

    /// `positions` array of `gremlin_couplings.json`.
    pub fn positions_json(&self) -> String {
        let items: Vec<String> = (0..self.len())
            .map(|k| {
                format!(
                    "{{\"msaPos\":{},\"refPos\":{},\"refAA\":{}}}",
                    self.msa_pos[k],
                    self.ref_pos[k],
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
                        // np.round(z, 3): rint(z·1000)/1000
                        let z = (self.zscore(mrf, x, a, y, b) * 1000.0).round_ties_even() / 1000.0;
                        s.push_str(&py_float(z));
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
