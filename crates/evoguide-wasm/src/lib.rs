//! JavaScript bindings for the EvoGuide engine.

use evoguide_core::coevo::{self, AlignmentDepth, CoevoOptions, CoevoResult};
use evoguide_core::fasta::{parse_alignment, Alignment, AlignmentReport, Lowercase};
use evoguide_core::gremlin::{self, estimate_bytes, estimate_macs_per_iteration};
use evoguide_core::groupsim::{self, GroupSimOptions, GsMsa, Matrix, Method};
use evoguide_core::msa::ModelMsa;
use evoguide_core::pairs::{pair_tables, PairTable};
use evoguide_core::structure::{distances_csv, parse_structure, Format};
use wasm_bindgen::prelude::*;

#[cfg(feature = "threads")]
pub use wasm_bindgen_rayon::init_thread_pool;

/// Number of threads rayon will use (1 without the `threads` feature).
#[wasm_bindgen(js_name = threadCount)]
pub fn thread_count() -> usize {
    rayon::current_num_threads()
}

fn js_err(e: impl std::fmt::Display) -> JsError {
    JsError::new(&e.to_string())
}

/// One coevolution analysis: parse → configure → fit → read results.
#[wasm_bindgen]
pub struct CoevoJob {
    aln: Alignment,
    opts: CoevoOptions,
    prepared: Option<(usize, ModelMsa)>,
    result: Option<CoevoResult>,
    report: AlignmentReport,
}

#[wasm_bindgen]
impl CoevoJob {
    /// Parse an aligned FASTA file. `lowercase` is "auto" (default), "insert" or
    /// "residue"; `fileName` is used only to spot .a3m / .a2m extensions.
    #[wasm_bindgen(constructor)]
    pub fn new(
        fasta: &[u8],
        lowercase: Option<String>,
        file_name: Option<String>,
    ) -> Result<CoevoJob, JsError> {
        let policy = match lowercase {
            Some(ref name) => Lowercase::from_name(name).map_err(js_err)?,
            None => Lowercase::Auto,
        };
        let (aln, report) = parse_alignment(fasta, policy, file_name.as_deref()).map_err(js_err)?;
        Ok(CoevoJob {
            aln,
            opts: CoevoOptions::default(),
            prepared: None,
            result: None,
            report,
        })
    }

    /// How the alignment was read, as JSON (see `AlignmentReport`).
    #[wasm_bindgen(getter, js_name = alignmentReport)]
    pub fn alignment_report(&self) -> String {
        self.report.to_json()
    }

    /// The alignment as analysed, after any insertion columns were removed. This
    /// is what reports should embed, so their column numbering matches the scores.
    #[wasm_bindgen(getter, js_name = processedFasta)]
    pub fn processed_fasta(&self) -> String {
        self.aln.to_fasta()
    }

    #[wasm_bindgen(getter, js_name = nSequences)]
    pub fn n_sequences(&self) -> usize {
        self.aln.n
    }

    #[wasm_bindgen(getter, js_name = nColumns)]
    pub fn n_columns(&self) -> usize {
        self.aln.ncol
    }

    pub fn headers(&self) -> Vec<String> {
        self.aln.headers.clone()
    }

    /// Set options (CLI defaults in parentheses) and build the modeled MSA.
    /// `reference`: header or undefined for the first sequence.
    #[allow(clippy::too_many_arguments)]
    pub fn configure(
        &mut self,
        reference: Option<String>,
        gap_cutoff: f64,     // 0.5
        eff_cutoff: f64,     // 0.9
        filter_on_ref: bool, // true
        lam_v: f64,          // 0.01
        lam_w: f64,          // 0.01
        iterations: usize,   // 100
        learning_rate: f64,  // 1.0
        min_sep: usize,      // 0
        max_columns: usize,
    ) -> Result<(), JsError> {
        self.opts.reference = reference;
        self.opts.filter.gap_cutoff = gap_cutoff;
        self.opts.filter.eff_cutoff = eff_cutoff;
        self.opts.filter.filter_on_ref = filter_on_ref;
        self.opts.gremlin.lam_v = lam_v;
        self.opts.gremlin.lam_w = lam_w;
        self.opts.gremlin.iterations = iterations;
        self.opts.gremlin.learning_rate = learning_rate;
        self.opts.min_sep = min_sep;
        self.opts.max_columns = max_columns;
        self.result = None;
        self.prepared = None;
        self.prepared = Some(coevo::prepare(&self.aln, &self.opts).map_err(js_err)?);
        Ok(())
    }

    fn msa(&self) -> Result<&ModelMsa, JsError> {
        self.prepared
            .as_ref()
            .map(|p| &p.1)
            .ok_or_else(|| JsError::new("call configure() first"))
    }

    #[wasm_bindgen(getter, js_name = modeledColumns)]
    pub fn modeled_columns(&self) -> Result<usize, JsError> {
        Ok(self.msa()?.l)
    }

    #[wasm_bindgen(getter)]
    pub fn neff(&self) -> Result<f64, JsError> {
        Ok(self.msa()?.neff)
    }

    /// Alignment depth (Neff, L = reference length, Neff/L, level) as JSON;
    /// the CLI writes the same object to `data/alignment_depth.json`.
    #[wasm_bindgen(getter, js_name = depthJson)]
    pub fn depth_json(&self) -> Result<String, JsError> {
        let (reference, msa) = self
            .prepared
            .as_ref()
            .ok_or_else(|| JsError::new("call configure() first"))?;
        Ok(AlignmentDepth::new(&self.aln, *reference, msa, &self.opts.filter).to_json())
    }

    /// Estimated resident bytes for the CPU fit.
    #[wasm_bindgen(js_name = estimateBytes)]
    pub fn estimate_bytes(&self) -> Result<f64, JsError> {
        let m = self.msa()?;
        Ok(estimate_bytes(m.n, m.l) as f64)
    }

    /// Multiply-accumulates for the whole fit.
    #[wasm_bindgen(js_name = estimateMacs)]
    pub fn estimate_macs(&self) -> Result<f64, JsError> {
        let m = self.msa()?;
        Ok(estimate_macs_per_iteration(m.n, m.l) as f64 * self.opts.gremlin.iterations as f64)
    }

    /// Fit on the CPU. `progress(iteration, loss)` is called after every iteration;
    /// return `false` from it to cancel. Returns `false` if cancelled.
    pub fn fit(&mut self, progress: &js_sys::Function) -> Result<bool, JsError> {
        let (reference, msa) = self
            .prepared
            .clone()
            .ok_or_else(|| JsError::new("call configure() first"))?;
        let mut cb = |it: usize, loss: f64| -> bool {
            match progress.call2(
                &JsValue::NULL,
                &JsValue::from(it as u32),
                &JsValue::from(loss),
            ) {
                Ok(v) => v.as_bool() != Some(false),
                Err(_) => false,
            }
        };
        let Some(mrf) = gremlin::fit(&msa, &self.opts.gremlin, &mut cb) else {
            return Ok(false);
        };
        self.result = Some(coevo::finish(
            &self.aln,
            reference,
            msa,
            mrf,
            self.opts.min_sep,
        ));
        Ok(true)
    }

    // ---- Hooks for the WebGPU backend --------------------------------------

    /// Modeled states packed 4 per u32 (little-endian bytes), row-major with
    /// `ceil(l / 4)` words per sequence.
    #[wasm_bindgen(js_name = packedStates)]
    pub fn packed_states(&self) -> Result<Vec<u32>, JsError> {
        let m = self.msa()?;
        let words = m.l.div_ceil(4);
        let mut out = vec![0u32; m.n * words];
        for s in 0..m.n {
            for i in 0..m.l {
                out[s * words + i / 4] |= (m.states[s * m.l + i] as u32) << (8 * (i % 4));
            }
        }
        Ok(out)
    }

    /// Sequence weights divided by neff.
    #[wasm_bindgen(js_name = normalizedWeights)]
    pub fn normalized_weights(&self) -> Result<Vec<f32>, JsError> {
        let m = self.msa()?;
        Ok(m.weights
            .iter()
            .map(|&w| (w as f64 / m.neff) as f32)
            .collect())
    }

    /// Initial one-body parameters (`l * 20`).
    #[wasm_bindgen(js_name = initialV)]
    pub fn initial_v(&self) -> Result<Vec<f32>, JsError> {
        Ok(gremlin::init_v(self.msa()?, &self.opts.gremlin))
    }

    /// `[reg_v, reg_w]` gradient coefficients.
    #[wasm_bindgen(js_name = regCoefficients)]
    pub fn reg_coefficients(&self) -> Result<Vec<f32>, JsError> {
        let m = self.msa()?;
        let (a, b) = gremlin::reg_coefficients(m.l, m.neff, &self.opts.gremlin);
        Ok(vec![a, b])
    }

    /// Score parameters fitted by another backend (`v`: l×20, `w_tmp`: upper blocks).
    #[wasm_bindgen(js_name = finishWithParams)]
    pub fn finish_with_params(&mut self, v: Vec<f32>, w_tmp: Vec<f32>) -> Result<(), JsError> {
        let (reference, msa) = self
            .prepared
            .clone()
            .ok_or_else(|| JsError::new("call configure() first"))?;
        if v.len() != msa.l * 20 || w_tmp.len() != gremlin::n_blocks(msa.l) * gremlin::BLOCK {
            return Err(JsError::new(
                "parameter sizes do not match the modeled alignment",
            ));
        }
        let mrf = gremlin::Mrf { l: msa.l, v, w_tmp };
        self.result = Some(coevo::finish(
            &self.aln,
            reference,
            msa,
            mrf,
            self.opts.min_sep,
        ));
        Ok(())
    }

    fn result(&self) -> Result<&CoevoResult, JsError> {
        self.result
            .as_ref()
            .ok_or_else(|| JsError::new("no fitted model; call fit() first"))
    }

    /// `coevolution_contacts.csv` exactly as the CLI writes it.
    #[wasm_bindgen(js_name = contactsCsv)]
    pub fn contacts_csv(&self) -> Result<String, JsError> {
        Ok(coevo::contacts_csv(&self.result()?.contacts))
    }

    /// Number of scored contacts.
    #[wasm_bindgen(getter, js_name = contactCount)]
    pub fn contact_count(&self) -> Result<usize, JsError> {
        Ok(self.result()?.contacts.len())
    }

    // ---- Single-site couplings (extract_gremlin_couplings) ----------------

    /// `positions` of `gremlin_couplings.json`: `[{msaPos, refPos, refAA}, ...]`.
    #[wasm_bindgen(js_name = couplingPositionsJson)]
    pub fn coupling_positions_json(&self) -> Result<String, JsError> {
        Ok(self.result()?.couplings.positions_json())
    }

    #[wasm_bindgen(getter, js_name = couplingMinSep)]
    pub fn coupling_min_sep(&self) -> Result<usize, JsError> {
        Ok(self.result()?.couplings.min_sep)
    }

    /// `scores[pos][aa]` flattened to `positions * 20` z-scores.
    #[wasm_bindgen(js_name = couplingRow)]
    pub fn coupling_row(&self, pos: usize, aa: usize) -> Result<Vec<f32>, JsError> {
        let r = self.result()?;
        if pos >= r.couplings.len() || aa >= 20 {
            return Err(JsError::new("coupling index out of range"));
        }
        Ok(r.couplings.row(&r.mrf, pos, aa))
    }

    /// Modeled-column index of each coupling position (for computing rows in JS).
    #[wasm_bindgen(js_name = couplingModelIndex)]
    pub fn coupling_model_index(&self) -> Result<Vec<u32>, JsError> {
        Ok(self
            .result()?
            .couplings
            .model_index
            .iter()
            .map(|&k| k as u32)
            .collect())
    }

    /// 1-based MSA column of each coupling position.
    #[wasm_bindgen(js_name = couplingMsaPos)]
    pub fn coupling_msa_pos(&self) -> Result<Vec<u32>, JsError> {
        Ok(self
            .result()?
            .couplings
            .msa_pos
            .iter()
            .map(|&k| k as u32)
            .collect())
    }

    /// `[mean, std]` used to z-score couplings.
    #[wasm_bindgen(js_name = couplingStats)]
    pub fn coupling_stats(&self) -> Result<Vec<f64>, JsError> {
        let c = &self.result()?.couplings;
        Ok(vec![c.mean, c.std])
    }

    /// Copy of the fitted upper-triangle `W_tmp` blocks (`W = 2·W_tmp`).
    #[wasm_bindgen(js_name = wTmp)]
    pub fn w_tmp(&self) -> Result<Vec<f32>, JsError> {
        Ok(self.result()?.mrf.w_tmp.clone())
    }

    /// The CLI's `gremlin_couplings.json` (large: about 2.2·(20·L)² bytes).
    #[wasm_bindgen(js_name = couplingsJson)]
    pub fn couplings_json(&self) -> Result<String, JsError> {
        let r = self.result()?;
        Ok(r.couplings.to_json(&r.mrf))
    }

    // ---- Pair tables (csv_pair_processor) ---------------------------------

    /// `[all_nonref, position_filtered, fully_filtered]` CSVs. Columns are filtered
    /// exactly as the coevolution analysis filters them.
    /// `reference`: header, or undefined for the first sequence.
    #[wasm_bindgen(js_name = pairTables)]
    pub fn pair_tables(
        &self,
        gap_cutoff: f64,
        reference: Option<String>,
        filter_on_ref: bool,
    ) -> Result<Vec<String>, JsError> {
        let reference =
            coevo::resolve_reference(&self.aln, reference.as_deref()).map_err(js_err)?;
        let t = pair_tables(&self.aln, gap_cutoff, reference, filter_on_ref);
        Ok(vec![
            t.to_csv(PairTable::AllNonref),
            t.to_csv(PairTable::PositionFiltered),
            t.to_csv(PairTable::FullyFiltered),
        ])
    }
}

/// `structure_distances.csv` from PDB/mmCIF text. `file_name` selects the format
/// (.pdb/.ent or .cif/.mmcif); `chain` = undefined for all chains.
#[wasm_bindgen(js_name = structureDistances)]
pub fn structure_distances(
    text: &str,
    file_name: &str,
    chain: Option<String>,
    min_sep: i32,
) -> Result<String, JsError> {
    let format = Format::from_name(file_name).map_err(js_err)?;
    let chains = chain.map(|c| vec![c]);
    let residues = parse_structure(text, format, chains.as_deref()).map_err(js_err)?;
    if residues.is_empty() {
        return Err(JsError::new(
            match chains {
                Some(c) => format!(
                    "Chain '{}' not found in structure file. Please check the chain ID.",
                    c[0]
                ),
                None => "No standard amino acid residues found in structure file.".to_string(),
            }
            .as_str(),
        ));
    }
    Ok(distances_csv(&residues, min_sep as i64))
}

/// Parse a groups table (`parse_groups_file` semantics) from CSV (`,`) or TSV
/// (`\t`) text. Returns JSON `[[name, [member, ...]], ...]` in column order.
#[wasm_bindgen(js_name = parseGroups)]
pub fn parse_groups(text: &str, delimiter: char) -> Result<String, JsError> {
    use evoguide_core::table::json_str;
    let groups = groupsim::parse_groups_table(text, delimiter).map_err(js_err)?;
    let items: Vec<String> = groups
        .iter()
        .map(|(n, m)| {
            format!(
                "[{},[{}]]",
                json_str(n),
                m.iter().map(|x| json_str(x)).collect::<Vec<_>>().join(",")
            )
        })
        .collect();
    Ok(format!("[{}]", items.join(",")))
}

/// GroupSim options; the constructor gives the CLI defaults.
#[wasm_bindgen]
#[derive(Clone)]
pub struct GroupSimConfig {
    /// `"mod"` (default) or `"original"`.
    #[wasm_bindgen(getter_with_clone)]
    pub method: String,
    /// `"default"` (identity) or `"blosum62"`.
    #[wasm_bindgen(getter_with_clone)]
    pub matrix: String,
    #[wasm_bindgen(js_name = groupGapCutoff)]
    pub group_gap_cutoff: f64,
    #[wasm_bindgen(js_name = columnGapCutoff)]
    pub column_gap_cutoff: f64,
    #[wasm_bindgen(js_name = includeGaps)]
    pub include_gaps: bool,
    #[wasm_bindgen(js_name = consWinLen)]
    pub cons_win_len: usize,
    pub lamb: f64,
    pub normalize: bool,
    #[wasm_bindgen(getter_with_clone)]
    pub reference: Option<String>,
    #[wasm_bindgen(js_name = refPositionsOnly)]
    pub ref_positions_only: bool,
}

#[wasm_bindgen]
impl GroupSimConfig {
    #[wasm_bindgen(constructor)]
    pub fn new() -> GroupSimConfig {
        let d = GroupSimOptions::default();
        GroupSimConfig {
            method: "mod".into(),
            matrix: "default".into(),
            group_gap_cutoff: d.group_gap_cutoff,
            column_gap_cutoff: d.column_gap_cutoff,
            include_gaps: d.include_gaps,
            cons_win_len: d.cons_win_len,
            lamb: d.lamb,
            normalize: d.normalize,
            reference: None,
            ref_positions_only: d.ref_positions_only,
        }
    }
}

impl Default for GroupSimConfig {
    fn default() -> Self {
        Self::new()
    }
}

impl GroupSimConfig {
    fn options(&self) -> Result<GroupSimOptions, JsError> {
        Ok(GroupSimOptions {
            method: match self.method.as_str() {
                "mod" => Method::Modified,
                "original" => Method::Original,
                m => return Err(JsError::new(&format!("unknown scoring method '{m}'"))),
            },
            matrix: match self.matrix.as_str() {
                "default" | "identity" => Matrix::Identity,
                "blosum62" => Matrix::Blosum62,
                m => return Err(JsError::new(&format!("unknown similarity matrix '{m}'"))),
            },
            group_gap_cutoff: self.group_gap_cutoff,
            column_gap_cutoff: self.column_gap_cutoff,
            include_gaps: self.include_gaps,
            cons_win_len: self.cons_win_len,
            lamb: self.lamb,
            normalize: self.normalize,
            reference: self.reference.clone(),
            ref_positions_only: self.ref_positions_only,
        })
    }
}

/// GroupSim analysis over one alignment and a set of named groups.
#[wasm_bindgen]
pub struct GroupSimJob {
    msa: GsMsa,
    groups: Vec<(String, Vec<String>)>,
    processed_fasta: String,
    report: AlignmentReport,
}

#[wasm_bindgen]
impl GroupSimJob {
    #[wasm_bindgen(constructor)]
    pub fn new(
        fasta: &[u8],
        lowercase: Option<String>,
        file_name: Option<String>,
    ) -> Result<GroupSimJob, JsError> {
        let policy = match lowercase {
            Some(ref name) => Lowercase::from_name(name).map_err(js_err)?,
            None => Lowercase::Auto,
        };
        let (aln, report) = parse_alignment(fasta, policy, file_name.as_deref()).map_err(js_err)?;
        Ok(GroupSimJob {
            msa: GsMsa::new(&aln),
            groups: Vec::new(),
            processed_fasta: aln.to_fasta(),
            report,
        })
    }

    /// How the alignment was read, as JSON (see `AlignmentReport`).
    #[wasm_bindgen(getter, js_name = alignmentReport)]
    pub fn alignment_report(&self) -> String {
        self.report.to_json()
    }

    /// The alignment as analysed, after any insertion columns were removed.
    #[wasm_bindgen(getter, js_name = processedFasta)]
    pub fn processed_fasta(&self) -> String {
        self.processed_fasta.clone()
    }

    pub fn headers(&self) -> Vec<String> {
        self.msa.names.clone()
    }

    /// Replace the groups from a CSV (`,`) or TSV (`\t`) table: one column per
    /// group, names in the first row. Returns the group names.
    #[wasm_bindgen(js_name = setGroupsFromTable)]
    pub fn set_groups_from_table(
        &mut self,
        text: &str,
        delimiter: char,
    ) -> Result<Vec<String>, JsError> {
        self.groups = groupsim::parse_groups_table(text, delimiter).map_err(js_err)?;
        Ok(self.groups.iter().map(|g| g.0.clone()).collect())
    }

    #[wasm_bindgen(js_name = clearGroups)]
    pub fn clear_groups(&mut self) {
        self.groups.clear();
    }

    /// Add (or replace) one group by member sequence names.
    #[wasm_bindgen(js_name = setGroup)]
    pub fn set_group(&mut self, name: String, members: Vec<String>) {
        if let Some(g) = self.groups.iter_mut().find(|g| g.0 == name) {
            g.1 = members;
        } else {
            self.groups.push((name, members));
        }
    }

    #[wasm_bindgen(js_name = groupNames)]
    pub fn group_names(&self) -> Vec<String> {
        self.groups.iter().map(|g| g.0.clone()).collect()
    }

    /// 1D scores: `groupsim_1d_scores.csv`.
    #[wasm_bindgen(js_name = score1d)]
    pub fn score_1d(&self, config: &GroupSimConfig) -> Result<GroupSim1d, JsError> {
        let r = groupsim::score_1d(&self.msa, &self.groups, &config.options()?).map_err(js_err)?;
        Ok(GroupSim1d { inner: r })
    }

    /// 2D (column-pair) scores. The number of rows grows with columns².
    #[wasm_bindgen(js_name = score2d)]
    pub fn score_2d(&self, config: &GroupSimConfig) -> Result<GroupSim2d, JsError> {
        let r = groupsim::score_2d(&self.msa, &self.groups, &config.options()?).map_err(js_err)?;
        Ok(GroupSim2d { inner: r })
    }
}

#[wasm_bindgen]
pub struct GroupSim1d {
    inner: groupsim::Result1d,
}

#[wasm_bindgen]
impl GroupSim1d {
    pub fn csv(&self) -> String {
        self.inner.to_csv()
    }

    /// Records as injected into the 1D dashboard (`RESULTS_JSON`).
    #[wasm_bindgen(js_name = recordsJson)]
    pub fn records_json(&self) -> String {
        self.inner.to_records_json()
    }

    #[wasm_bindgen(getter, js_name = rowCount)]
    pub fn row_count(&self) -> usize {
        self.inner.rows.len()
    }

    #[wasm_bindgen(js_name = groupNames)]
    pub fn group_names(&self) -> Vec<String> {
        self.inner.group_names.clone()
    }
}

#[wasm_bindgen]
pub struct GroupSim2d {
    inner: groupsim::Result2d,
}

#[wasm_bindgen]
impl GroupSim2d {
    /// `groupsim_2d_scores_with_counts.csv` (`true`) or `groupsim_2d_scores.csv`.
    pub fn csv(&self, with_counts: bool) -> String {
        self.inner.to_csv(with_counts)
    }

    #[wasm_bindgen(getter, js_name = rowCount)]
    pub fn row_count(&self) -> usize {
        self.inner.rows.len()
    }
}
