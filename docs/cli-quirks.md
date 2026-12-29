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

The one row still open (G10) is written up as a task, with file
pointers and an approach, in
[cli-quirks-tier3.md](cli-quirks-tier3.md).

Note: `examples/reports/` was regenerated with the current CLI on 2026-12-19, and
`tests/parity_1xpb.rs` uses its `coevolution_contacts.csv` as its golden set.
Rebuild them with `examples/rebuild_examples.sh` (add `--check` to compare without
changing anything), in the `evoguide` environment.

## Input parsing

| # | Behaviour | Where | Status |
|---|---|---|---|
| P1 | The coevolution pipeline used three different FASTA parsers. `coevo_analysis.parse_fasta` only stripped trailing whitespace and crashed on blank lines (`line[0]`). `pipeline.read_fasta` and `html_generators._parse_fasta` skipped blank lines and removed spaces. `csv_pair_processor.parse_fasta` and `groupsim_adapter.MSA.from_fasta` each had their own variant, and the GroupSim one kept spaces *inside* sequence lines, which then became gaps. | `evoguide/fasta.py` | **fixed**: every analysis uses `evoguide.fasta`, which follows the same rules as the web engine (ignore blank lines, drop all whitespace inside sequence lines, reject data before the first header and sequences of unequal length) |
| P2 | Letter case was handled inconsistently. GREMLIN (`str2int`) treated lower-case residues as gaps, while the pair tables and GroupSim upper-cased them first, so the same alignment gave different residue sets in different analyses. | `evoguide/fasta.py`, `fasta.rs` | **fixed**: the shared parser settles it once, before any analysis sees the alignment. What lower-case means is now a choice, `--lowercase`: `insert` removes lower-case letters and `.` as insertions relative to the query (A3M/A2M), `residue` upper-cases them, and `auto` (default) works it out from the file -- an `.a3m`/`.a2m` name, rows that line up only once insertions are removed, or A2M insert columns. With lower-case letters and nothing else to go on it falls back to `residue` and says so. What it did is printed, saved to `data/alignment_summary.json`, and shown in the web app. |
| P3 | Characters outside `ARNDCQEGHILKMFPSTWYV-` (X, B, Z, …) are turned into gaps everywhere. Silently, until now. | `evoguide/fasta.py`, `fasta.rs` | **fixed** (reported, not changed): they are still treated as gaps, but counted per character in the alignment summary, so the user can see it. `.` is handled by the `--lowercase` policy instead. |
| P4 | Duplicate FASTA headers were accepted; reference and group lookups used the first match. | `evoguide/fasta.py`, `fasta.rs` | **fixed**: duplicate headers are an error in both |
| P5 | The structure format was chosen only by extension (`.pdb`/`.cif`); `.ent`, `.mmcif` and compressed files were rejected. | `distances.py` | **fixed**: `.ent` and `.mmcif` are accepted in both; compressed files are still rejected |

## Coevolution (GREMLIN)

| # | Behaviour | Where | Status |
|---|---|---|---|
| C1 | Sequence weights are computed on the gap-filtered columns *before* the reference-column filter, and are not recomputed afterwards. | `coevo_analysis.py:476-489` | matches |
| C2 | The reference-column filter compared the raw character with `'-'`, so a reference `X` (or lower-case letter) kept the column even though it encodes as a gap. | `coevo_analysis.py`, `msa.rs` | **fixed**: the filter now tests the encoded value, so a column the reference cannot model is dropped. Reference *numbering* still counts `X` as a residue, so residue numbers keep following the reference protein. |
| C3 | Identity for sequence weighting counts gap = gap as a match. | `get_eff` | matches |
| C4 | `min_sep` meant different things in different places. Contacts kept `msa_j − msa_i > min_sep` (strictly greater), while the single-site couplings used `max(1, min_sep)` and kept `abs(Δ) ≥ min_sep`. | `coevo_analysis.py`, `coevo.rs`, and S3 | **fixed**: one rule everywhere -- keep a pair when `abs(Δ) ≥ min_sep`. At the default `min_sep = 0` nothing changes; above it, contacts and structure distances now keep pairs exactly `min_sep` apart, as the couplings always did. |
| C5 | Box-Cox and the z-scores are fitted on all column pairs, *including* those later dropped by `min_sep`, so the z-scores depend on `min_sep` only through the filtering. | `get_mtx` | matches |
| C6 | The single-site coupling z-scores used a mean and std taken over the full L×20×L×20 tensor, *including* the zeroed self-pairs and `min_sep`-masked entries, which pulled every z-score towards those zeros. | `extract_gremlin_couplings`, `coevo.rs` | **fixed**: the statistics are taken over the scored entries only, so those entries are standardised (mean 0, sd 1). Both implementations assert this. |
| C7 | The full coupling tensor is written as JSON and inlined into `single_site_dashboard.html`: about 150 MB at L ≈ 263, and it grows as (20L)². | `pipeline.py`, `couplings.py`, `single_template.html`, `couplings.ts` | **fixed**: the page embeds a compressed payload that it decodes in the browser (roughly one byte per z-score, about (20L)² bytes — 28 MB at L = 276 — exactly the JSON's 3-decimal values; a shallow alignment, whose couplings are almost all near zero, packs an order of magnitude smaller), or with `--couplings topk` only the strongest partners of each residue. `data/` gets the full tensor as `gremlin_couplings.npz`; the JSON is opt-in (`--couplings-json`). The web app's zip offers the same choices and writes the same files. |
| C8 | Ranking ties were ordered by pandas' default (unstable) sort. | `coevo_analysis.py`, `csv_pair_processor.py` | **fixed**: stable sort in both (ties keep column order) |
| C9 | Importing `coevo_analysis` set `CUDA_VISIBLE_DEVICES=1` if it was unset, which hid GPU 0 from TensorFlow on single-GPU machines. | `coevo_analysis.py` | **fixed**: removed |
| C10 | The `gap_cutoff ≤ 0.9` check existed only in `main()`; calling `run_pipeline` directly skipped it. | `pipeline.py` (`validate_args`) | **fixed**: `run_pipeline` validates it (the web form also validates it) |
| C11 | `--structure-chain` defaults to `A`, so a structure without chain A fails unless a chain is given; there was no way to ask for all chains. | `pipeline.py` (`structure_chains`) | **fixed**: `--structure-chain all` selects every chain; the default is still `A` |
| C12 | The single-site page skipped self-couplings with `s === 0 && j === posIdx`, but after z-scoring a zeroed self-coupling equals `−mean/std`, not 0, so the skip never fired and self-pairs appeared in the partner list. | `single_template.html`, `couplings.ts` | **fixed**: pairs that were not scored are written as `null` (CLI JSON) or `NaN` (in-app engine) rather than a number that looks real, and the page skips self-pairs by index and unscored pairs by value. |
| C13 | The coupling export kept only columns where the reference has a residue, whatever `--filter-on-ref` said, so with `--no-filter-on-ref` GREMLIN fitted columns that never reached `gremlin_couplings.npz`, the JSON or the single-site page (78 modeled columns, a (54, 20, 54, 20) tensor). | `couplings.py` (`compute_couplings`), `coevo.rs` (`CouplingView::new`), `couplings.ts` | **fixed**: every modeled column is exported, with `refPos` null (`ref_pos` 0 in the `.npz`) and `refAA` `-` at a reference gap, as the pair tables already leave `ref_i`/`ref_j` blank there (T4). With the default `--filter-on-ref` the modeled columns all have a reference residue, so nothing changes; with `--no-filter-on-ref` the z-scores also change, because the statistics (C6) now cover every modeled pair. |

## Pair tables (`--generate-pairwise`)

| # | Behaviour | Where | Status |
|---|---|---|---|
| T1 | The reference was always the **first** sequence; `--ref-name` was ignored. | `csv_pair_processor.py`, `pairs.rs` | **fixed**: `--ref-name` (web: the reference field) chooses the reference in both |
| T2 | `eff_cutoff` was accepted but never used. | `build_msa` | **fixed**: parameter removed |
| T3 | Only the gap filter was applied, never the reference filter, so the tables covered different columns from the contacts. | `csv_pair_processor.py`, `pairs.rs` | **fixed**: the tables follow `--filter-on-ref` like the rest of the analysis, so the two agree by default. |
| T4 | `ref_i`/`ref_j` count reference residues up to *and including* the column, so at a reference gap they gave the previous residue's number instead of a blank. | `msa_pos_to_ungapped_ref_pos`, `pairs.rs` | **fixed**: blank at a reference gap (visible only with `--no-filter-on-ref`, since T3 now drops those columns by default). |
| T5 | Column pairs with no non-reference pair are dropped from all three tables. | `csv_pair_processor.py:218` | matches |

## Structure distances

| # | Behaviour | Where | Status |
|---|---|---|---|
| S1 | Residues were keyed by (chain, number), so a residue with an insertion code merged into the base residue and took the first residue's name -- wrong distances for antibody (Kabat/Chothia) numbering. | `distances.py`, `structure.rs` | **fixed**: residues are keyed by (chain, number, insertion code), sorted in that order (`52` before `52A`) and labelled `S52A` (`A:S52A` in multi-chain output). `--structure-min-sep` now counts along the chain: each step adds the gap in residue number, or 1 when the number repeats, so `52, 52A, 53` are 1 apart in turn. Structures without insertion codes give the same output as before. |
| S2 | Residue labels (`A59`) carried no chain ID, so labels from different chains collided in multi-chain output. | `distances.py` (`residue_label`), `structure.rs` | **fixed**: when the residues span more than one chain, labels carry the chain (`A:V59`); single-chain output is unchanged |
| S3 | `--structure-min-sep` applies only within a chain, and used `≤` where the other `min_sep` options used `<` or `>` (see C4). | `distances.py`, `structure.rs` | **fixed**: same rule as C4 (`abs(Δ) ≥ min_sep`). Still within a chain only. |
| S4 | Only atoms with element `H` are dropped; deuterium (`D`) is kept. | `distances.py:39` | matches |
| S5 | Coordinates are float32. Differences are taken in float32 and then squared and summed in float64, because NumPy promotes `np.float32 ** 2`. | `pairwise_distances` | matches (reproduced exactly) |
| S6 | This file used CRLF line endings (`csv.writer`); every other CSV uses LF. | `write_csv` | **fixed**: LF in both |

## GroupSim

| # | Behaviour | Where | Status |
|---|---|---|---|
| G1 | The default conservation window differed by entry point: 0 with legacy command-line flags, 3 with `--config` and in `AnalysisConfig`. | `groupsim/defaults.py` | **fixed**: every entry point reads one set of defaults, so the window is 3 everywhere. Legacy-flag runs that relied on the old 0 need `--cons-win-len 0`. |
| G2 | Gap-cutoff defaults differed between layers: pipeline 0.5/0.3 (group/column), adapter 0.3/0.3, scoring functions 0.3/0.1. | `groupsim/defaults.py` | **fixed**: all layers take their defaults from `groupsim/defaults.py` (0.5/0.3), so they cannot drift apart again. |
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
| G15 | Score normalisation was on in the CLI (off only with `--no-normalize`) and in the browser engine, but `defaults.NORMALIZE_SCORES` was `False`, so `AnalysisConfig`, `score_1d`/`score_2d` and the scoring functions returned raw scores unless told otherwise. | `groupsim/defaults.py` | **fixed**: `NORMALIZE_SCORES = True`, used by every layer. Python callers that relied on raw scores by default need `normalize=False` (or `map_scores_to_01=False`). CLI output is unchanged. |
| G16 | `--help` did not say how to give groups: the `--groupN-name`/`--groupN-sequences` flags are read from unrecognised arguments, and a groups file could only be named in `--config`. It also showed no defaults. | `groupsim/pipeline.py` | **fixed**: `--groups-file`, and a help epilog describing all three ways to give groups; `--help` shows defaults. Several help texts were also corrected (`--ref-positions-only` filters after scoring, `--cons-win-len` is a half-width, `--lamb` weights the column's own score). Unrecognised arguments, which were silently ignored (so a mistyped option ran with its default), are now an error, as are incomplete or repeated `--groupN` flags and repeated group names; the `--groupN` flags are taken out before strict parsing, so they may come anywhere on the line. |

## Report templates

| # | Behaviour | Where | Status |
|---|---|---|---|
| R1 | **Fixed:** the GroupSim builder's `addGroup()` iterated `filter.clauses`, which `parseFilter()` never returns, so no group could be added. | `groupsim_builder_template.html` | fixed in the template (and the legacy copy) |
| R2 | The coevolution dashboard parses CSV with a naive `split(',')`. | `coevo_template.html:686` | matches |
| R3 | `generate_groupsim_1d_dashboard` took `fasta_content` but never used it. (`groupsim_2d.html` does use `FASTA_CONTENT`, for its residue distributions.) | `groupsim/html_generators.py` | **fixed**: parameter removed |
| R4 | The GroupSim navigation shell posted pause/resume messages that no page listens for. | `groupsim/templates/navigation.html` | **fixed**: removed |
| R5 | The GroupSim builder has its own JavaScript GroupSim ("port of groupsim_original.py"), separate from the Python scorer. Compared: the maths was identical, but non-reference columns were dropped before the conservation window rather than after, ambiguity codes (X, B, Z) counted as residues rather than gaps, and a setting of 0 for a gap cutoff or lambda was silently replaced by its default. The builder could also only use `original` without normalisation, not the CLI's defaults (`mod`, normalised). | `groupsim_builder_template.html` (`scoreGroupSim`) | **fixed**: the three differences are fixed, and the builder now has a method selector (`mod` by default) and a "rescale to 0–1" option (on by default), giving exactly the CLI's scores with `--ref-positions-only` and the same method and normalisation (stated on the page). `webapp/e2e/engine.test.mjs` runs the page's scorer against Python fixtures `case_builder_{a..g}_1d.csv`, which the Rust tests also check. The JavaScript was kept rather than bundling the engine, to keep WebAssembly out of the Python package. |
| R6 | `network.html` loaded an unpinned `d3@7` from a CDN, so reports could change when d3 did. | `network.html` | **fixed** in the CLI: pinned to `d3@7.9.0` (still loaded from the CDN, so CLI reports need network access). **differs**: the web app inlines the same version |
| R7 | Data was inlined into `<script>` with plain `json.dumps`, so `</script>` inside a FASTA header or group name ended the script early and broke the page (a script-injection risk with untrusted alignments). | `evoguide/_html.py` (`script_json`), `generators.ts` (`scriptJson`) | **fixed**: `<` in injected JSON is escaped as `\u003c` in both |
| R8 | The single-site FASTA had backticks backslash-escaped *before* JSON encoding, so a header containing a backtick reached the page with an extra backslash. | `coevo/html_generators.py`, `generators.ts` | **fixed**: the extra escape is removed in both |
| R9 | The 2D dashboard's download button saved the *with-counts* CSV (`CSV_DATA`) under the name `groupsim_2d_scores.csv`. | `groupsim_2d.html` | **fixed**: the download is named `groupsim_2d_scores_with_counts.csv`, matching its contents |

## Previous browser app (Pyodide)

| # | Behaviour | Status |
|---|---|---|
| W1 | `webapp/gremlin_numpy.py` computed sequence weights *after* the reference filter, unlike the CLI (C1), so its contacts did not match the CLI. | superseded by the Rust engine |
