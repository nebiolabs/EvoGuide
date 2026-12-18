# CLI behaviours worth revisiting

These are behaviours of the `evoguide-coevo` / `evoguide-groupsim` Python CLI that
were found while porting it to the browser engine (`crates/evoguide-core`). The
browser engine reproduces them on purpose, so that results match the CLI. Each
one may be worth changing later. If one is changed, change it in both
implementations and regenerate the golden fixtures
(`crates/evoguide-core/tests/golden/generate.py`).

**Status** says whether the web engine copies the CLI (**matches**), does
something different (**differs**, with the reason), or whether the behaviour has
been changed in both (**fixed**). Fixed rows stay in the tables as a record of
what changed.

## Input parsing

| # | Behaviour | Where | Status |
|---|---|---|---|
| P1 | The coevolution pipeline used three different FASTA parsers. `coevo_analysis.parse_fasta` only stripped trailing whitespace and crashed on blank lines (`line[0]`). `pipeline.read_fasta` and `html_generators._parse_fasta` skipped blank lines and removed spaces. `csv_pair_processor.parse_fasta` and `groupsim_adapter.MSA.from_fasta` each had their own variant, and the GroupSim one kept spaces *inside* sequence lines, which then became gaps. | `evoguide/fasta.py` | **fixed**: every analysis uses `evoguide.fasta`, which follows the same rules as the web engine (ignore blank lines, drop all whitespace inside sequence lines, reject data before the first header and sequences of unequal length) |
| P2 | Letter case is handled inconsistently. GREMLIN (`str2int`) treats lowercase residues as gaps, while the pair tables and GroupSim upper-case them first. So the same alignment gives different residue sets in different analyses. | `coevo_analysis.py:51`, `csv_pair_processor.py:55`, `groupsim_adapter.py:31` | matches |
| P3 | Characters outside `ARNDCQEGHILKMFPSTWYV-` (X, B, Z, `.`, …) are silently turned into gaps everywhere. | all parsers | matches |
| P4 | Duplicate FASTA headers were accepted; reference and group lookups used the first match. | `evoguide/fasta.py`, `fasta.rs` | **fixed**: duplicate headers are an error in both |
| P5 | The structure format was chosen only by extension (`.pdb`/`.cif`); `.ent`, `.mmcif` and compressed files were rejected. | `distances.py` | **fixed**: `.ent` and `.mmcif` are accepted in both; compressed files are still rejected |

## Coevolution (GREMLIN)

| # | Behaviour | Where | Status |
|---|---|---|---|
| C1 | Sequence weights are computed on the gap-filtered columns *before* the reference-column filter, and are not recomputed afterwards. | `coevo_analysis.py:476-489` | matches |
| C2 | The reference-column filter compares the raw character with `'-'`. A reference `X` or lowercase letter keeps the column, even though it is encoded as a gap. | `coevo_analysis.py:482` | matches |
| C3 | Identity for sequence weighting counts gap = gap as a match. | `get_eff` | matches |
| C4 | `min_sep` means different things in different places. Contacts keep `msa_j − msa_i > min_sep` (strictly greater), while the single-site couplings use `max(1, min_sep)` and keep `abs(Δ) ≥ min_sep`. | `coevo_analysis.py:538`, `pipeline.py:254`, `coevo_analysis.py:385` | matches |
| C5 | Box-Cox and the z-scores are fitted on all column pairs, *including* those later dropped by `min_sep`, so the z-scores depend on `min_sep` only through the filtering. | `get_mtx` | matches |
| C6 | The single-site coupling z-scores use a mean and std taken over the full L×20×L×20 tensor, *including* the zeroed self-pairs and `min_sep`-masked entries. | `extract_gremlin_couplings` | matches |
| C7 | The full coupling tensor is written as JSON and inlined into `single_site_dashboard.html`: about 150 MB at L ≈ 263, and it grows as (20L)². | `pipeline.py:251-291` | **differs**: the in-app view reads coupling rows on demand; exporting the file is optional |
| C8 | Ranking ties were ordered by pandas' default (unstable) sort. | `coevo_analysis.py`, `csv_pair_processor.py` | **fixed**: stable sort in both (ties keep column order) |
| C9 | Importing `coevo_analysis` set `CUDA_VISIBLE_DEVICES=1` if it was unset, which hid GPU 0 from TensorFlow on single-GPU machines. | `coevo_analysis.py` | **fixed**: removed |
| C10 | The `gap_cutoff ≤ 0.9` check existed only in `main()`; calling `run_pipeline` directly skipped it. | `pipeline.py` (`validate_args`) | **fixed**: `run_pipeline` validates it (the web form also validates it) |
| C11 | `--structure-chain` defaults to `A`, so a structure without chain A fails unless a chain is given; there was no way to ask for all chains. | `pipeline.py` (`structure_chains`) | **fixed**: `--structure-chain all` selects every chain; the default is still `A` |
| C12 | The single-site page skips self-couplings with `s === 0 && j === posIdx`, but after z-scoring a zeroed self-coupling equals `−mean/std`, not 0, so the skip never fires and self-pairs appear in the partner list. | `single_template.html:1152`, C6 | matches |

## Pair tables (`--generate-pairwise`)

| # | Behaviour | Where | Status |
|---|---|---|---|
| T1 | The reference was always the **first** sequence; `--ref-name` was ignored. | `csv_pair_processor.py`, `pairs.rs` | **fixed**: `--ref-name` (web: the reference field) chooses the reference in both |
| T2 | `eff_cutoff` was accepted but never used. | `build_msa` | **fixed**: parameter removed |
| T3 | Only the gap filter is applied, never the reference filter, so the columns differ from those used for contacts. | `process_fasta_to_pair_tables` | matches |
| T4 | `ref_i`/`ref_j` count reference residues up to *and including* the column. At a reference gap this gives the number of the previous residue rather than a blank. | `msa_pos_to_ungapped_ref_pos` | matches |
| T5 | Column pairs with no non-reference pair are dropped from all three tables. | `csv_pair_processor.py:218` | matches |

## Structure distances

| # | Behaviour | Where | Status |
|---|---|---|---|
| S1 | Residues are keyed by (chain, number). Residues with insertion codes merge into the base residue and take the first residue's name. | `distances.py:58` | matches |
| S2 | Residue labels (`A59`) carried no chain ID, so labels from different chains collided in multi-chain output. | `distances.py` (`residue_label`), `structure.rs` | **fixed**: when the residues span more than one chain, labels carry the chain (`A:V59`); single-chain output is unchanged |
| S3 | `--structure-min-sep` applies only within a chain and uses `≤` (other `min_sep` options use `<` or `>`; see C4). | `distances.py:78` | matches |
| S4 | Only atoms with element `H` are dropped; deuterium (`D`) is kept. | `distances.py:39` | matches |
| S5 | Coordinates are float32. Differences are taken in float32 and then squared and summed in float64, because NumPy promotes `np.float32 ** 2`. | `pairwise_distances` | matches (reproduced exactly) |
| S6 | This file used CRLF line endings (`csv.writer`); every other CSV uses LF. | `write_csv` | **fixed**: LF in both |

## GroupSim

| # | Behaviour | Where | Status |
|---|---|---|---|
| G1 | The default conservation window differs by entry point: 0 with legacy command-line flags, 3 with `--config` and in `AnalysisConfig`. | `groupsim/pipeline.py:286, 346, 32` | the web form uses 3 (config default) |
| G2 | Gap-cutoff defaults differ between layers: pipeline 0.5/0.3 (group/column), adapter 0.3/0.3, scoring functions 0.3/0.1. | `pipeline.py:30`, `groupsim_adapter.py:132`, `groupsim_mod.py:300` | the web form uses the pipeline defaults |
| G3 | `--max-position` was accepted but ignored. | `groupsim/pipeline.py` | **fixed**: deprecated; hidden from `--help`, and setting it (flag or config key) prints a warning |
| G4 | The legacy flags had no way to choose the scoring method; it could only be set through `--config`. | `groupsim/pipeline.py` | **fixed**: `--scoring-method {mod,original}`; also in the web form |
| G5 | The `--similarity-matrix` help said it only applies to `mod`, but `original` uses it too. | `groupsim/pipeline.py` | **fixed**: help text corrected |
| G6 | The 1D CSV has a `jsd` column that is always identical to `score`. | `groupsim_adapter.py:195` | matches |
| G7 | `ref_index` printed as a float (`65.0`) if any scored column fell on a reference gap, otherwise as an int (`65`); this came from pandas dtype inference. | `groupsim_adapter.py`, `groupsim.rs` | **fixed**: always an integer, blank (JSON `null`) at reference gaps |
| G8 | 2D scoring ignores `method`, `similarity_matrix` and `include_gaps_in_scoring` (identity on residue pairs, gaps excluded). | `groupsim_2D.py` | matches |
| G9 | The 1D conservation window only uses scored columns; the 2D window uses every column, including filtered ones. | `groupsim_mod.py:213`, `groupsim_2D.py:183` | matches |
| G10 | 2D always scores every column pair. `valid_positions` (restrict to 1D-passing columns) exists but the pipeline never passes it, so the output grows as L². | `groupsim/pipeline.py:228` | matches |
| G11 | The JSD background frequencies (BLOSUM62) are not normalised (they sum to 1.0 only approximately). | `_js_divergence` | matches |
| G12 | With fewer than 2 groups, `_modified_jsd` divides by zero; this is guarded only by the pipeline's two-group check. | `groupsim_mod.py:196` | matches (rejected up front) |
| G13 | The bundled `examples/reports/groupsim_cbm9` was generated by an older version: its count JSON had no `-` key. | example report | **fixed**: regenerated with the current CLI (scores unchanged) |
| G14 | `include_gaps_in_scoring` existed in `AnalysisConfig` and in the scorers, but neither a CLI flag nor a `--config` key set it, so it was always off. | `groupsim/pipeline.py` | **fixed**: `--include-gaps-in-scoring` and the `include_gaps_in_scoring` config key; an advanced option (off by default) in the web form |

## Report templates

| # | Behaviour | Where | Status |
|---|---|---|---|
| R1 | **Fixed:** the GroupSim builder's `addGroup()` iterated `filter.clauses`, which `parseFilter()` never returns, so no group could be added. | `groupsim_builder_template.html` | fixed in the template (and the legacy copy) |
| R2 | The coevolution dashboard parses CSV with a naive `split(',')`. | `coevo_template.html:686` | matches |
| R3 | `generate_groupsim_1d_dashboard` took `fasta_content` but never used it. (`groupsim_2d.html` does use `FASTA_CONTENT`, for its residue distributions.) | `groupsim/html_generators.py` | **fixed**: parameter removed |
| R4 | The GroupSim navigation shell posted pause/resume messages that no page listens for. | `groupsim/templates/navigation.html` | **fixed**: removed |
| R5 | The GroupSim builder has its own JavaScript GroupSim ("port of groupsim_original.py"), separate from the Python scorer. Agreement between the two has not been verified. | `groupsim_builder_template.html:761` | unverified |
| R6 | `network.html` loaded an unpinned `d3@7` from a CDN, so reports could change when d3 did. | `network.html` | **fixed** in the CLI: pinned to `d3@7.9.0` (still loaded from the CDN, so CLI reports need network access). **differs**: the web app inlines the same version |
| R7 | Data was inlined into `<script>` with plain `json.dumps`, so `</script>` inside a FASTA header or group name ended the script early and broke the page (a script-injection risk with untrusted alignments). | `evoguide/_html.py` (`script_json`), `generators.ts` (`scriptJson`) | **fixed**: `<` in injected JSON is escaped as `\u003c` in both |
| R8 | The single-site FASTA had backticks backslash-escaped *before* JSON encoding, so a header containing a backtick reached the page with an extra backslash. | `coevo/html_generators.py`, `generators.ts` | **fixed**: the extra escape is removed in both |
| R9 | The 2D dashboard's download button saved the *with-counts* CSV (`CSV_DATA`) under the name `groupsim_2d_scores.csv`. | `groupsim_2d.html` | **fixed**: the download is named `groupsim_2d_scores_with_counts.csv`, matching its contents |

## Previous browser app (Pyodide)

| # | Behaviour | Status |
|---|---|---|
| W1 | `webapp/gremlin_numpy.py` computed sequence weights *after* the reference filter, unlike the CLI (C1), so its contacts did not match the CLI. | superseded by the Rust engine |
