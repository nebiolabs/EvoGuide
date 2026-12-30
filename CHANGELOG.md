# Changelog

All notable changes to EvoGuide are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). The version number
covers the Python package, the Rust engine and the web app together.

Row IDs such as C7 or G15 refer to [docs/cli-quirks.md](docs/cli-quirks.md),
which explains each change in detail.

## [Unreleased]

### Changed

- **Nothing is loaded from other sites any more.** `evoguide-coevo` writes d3
  into `network.html` (about 280 kB) instead of linking to a CDN, so the page
  works offline, as the web app's reports already did (R6). The web app serves
  its own fonts instead of fetching them from Google Fonts.

### Fixed

- **`--no-filter-on-ref` dropped modeled columns from the coupling export.**
  The exported couplings kept only the columns where the reference has a
  residue, whatever `--filter-on-ref` said, so columns GREMLIN had fitted were
  missing from `data/gremlin_couplings.npz`, `data/gremlin_couplings.json` and
  the single-site page. They are all there now, with `ref_pos` 0 (`refPos`
  `null` in the JSON) and `ref_aa` `-` at a reference gap, like the blank
  `ref_i`/`ref_j` of the pair tables. Output with the default
  `--filter-on-ref` is unchanged; with `--no-filter-on-ref` the z-scores
  change as well, because their mean and standard deviation now cover every
  modeled pair (C13).

## [1.0.1] - 2026-12-28

A better coevolution example. Analysis results for a given alignment and options
are the same as in 1.0.0.

### Changed

- The bundled coevolution example, and the web app's example button, now use
  `BLAT_ECOLX_aln.fasta`, a diverse set of 450 beta-lactamase homologues
  (N<sub>eff</sub>/L = 1.57), in place of the much shallower `1XPB_aln.fasta`
  (0.004), whose predicted contacts were at chance level.
- The example report embeds the 100 strongest coupling partners per residue
  (`--couplings topk`), and `data/gremlin_couplings.npz` (about 83 MB) is no
  longer kept in the repository.
- Corrected the stated size of the embedded couplings in `--help` and the
  documentation: about (20·L)² bytes, for example 28 MB at L = 276.

## [1.0.0] - 2026-12-22

First release. Earlier work was distributed only as the scripts in
`coevolution/` and `groupsim/`. The "Changed" and "Fixed" sections list what is
different from those scripts, including changes that alter results.

### Added

- `evoguide-coevo`: GREMLIN coevolution analysis with interactive
  coevolution, network, single-site, pairs and GroupSim-builder dashboards.
- `evoguide-groupsim`: 1D and 2D GroupSim functional-divergence scoring with
  interactive dashboards.
- Browser app (`webapp/`): both tools running locally in the browser on a
  Rust/WebAssembly engine (`crates/`), multithreaded and with an optional
  WebGPU path. It uses the same options and writes the same reports and `data/`
  files as the command-line tools.
- `--version` on both commands. The version is printed at the start of each
  run and shown in the tab bar of every report's `navigation.html`.
- `data/run_parameters.json` in every output folder. It records the EvoGuide
  version, the input file names and every analysis option. Its `parameters`
  object is a valid `--config` file for the same tool, so a run can be repeated
  from its own output.
- `--lowercase auto|insert|residue` on both tools, to say what lower-case
  letters and `.` mean: insertions (A3M/A2M) or ordinary residues. With
  `auto`, the meaning is detected and the tool warns when it has to guess.
- `data/alignment.fasta` (the alignment as analysed), `data/alignment_summary.json`
  (what the parser did), and `data/alignment_original.fasta` when insertions
  were removed.
- N<sub>eff</sub>/L alignment-depth report (`data/alignment_depth.json`), shown
  as a banner on the coevolution dashboard, with a warning below 1.
- `--couplings full|topk|none` and `--couplings-topk` to choose what the
  single-site page embeds. `data/gremlin_couplings.npz` always holds the full
  coupling tensor, and `--couplings-json` also writes it as JSON (C7).
- `--structure-chain all`, and `.ent`/`.mmcif` structure files (C11, P5).
- GroupSim: `--groups-file`, `--scoring-method`, `--include-gaps-in-scoring`,
  and a `--help` that describes every way to give groups and shows defaults
  (G4, G14, G16).
- Apptainer definition `containers/evoguide.def`, with both commands.
- Test suite (`tests/`, pytest) checking the Python package against the same
  golden fixtures as the Rust engine; CI for Python (ruff, pytest) and Rust
  (rustfmt, clippy, tests).
- `CONTRIBUTING.md`, `CITATION.cff` and `THIRD_PARTY_NOTICES.md`.

### Changed

- **License:** EvoGuide is now distributed under GPL-3.0-or-later (previously
  stated as MIT), because it incorporates GroupSim code licensed under
  GPL-2.0-or-later. See `THIRD_PARTY_NOTICES.md`.
- **Single-site coupling z-scores** are standardised over the scored pairs only,
  not over a tensor including zeroed self-pairs and masked pairs. Values differ
  from the old scripts (C6, C12).
- **`min_sep`** means one thing everywhere: keep a pair when the column distance
  is at least `min_sep`. Contacts at the default of 0 are unchanged (C4, S3).
- **Pair tables** follow `--ref-name` and `--filter-on-ref` like the rest of the
  analysis, and leave `ref_i`/`ref_j` blank at reference gaps (T1, T3, T4).
- **The reference-column filter** drops columns where the reference has `X` or
  another character that cannot be modelled (C2).
- **Lower-case residues** are no longer treated as gaps by GREMLIN while being
  kept by the other analyses; the alignment is parsed once for all of them (P1, P2).
- **GroupSim defaults** are the same at every entry point: conservation window 3,
  gap cutoffs 0.5 (group) and 0.3 (column). Runs that relied on the old
  legacy-flag window of 0 need `--cons-win-len 0` (G1, G2).
- **GroupSim library API:** score normalisation is on by default in
  `AnalysisConfig`, `score_1d`/`score_2d` and the scoring functions, matching
  the command line and the browser. Python callers that relied on raw scores
  must pass `normalize=False` (G15).
- **GroupSim** rejects unknown command-line options instead of ignoring them (G16).
- **Structure residues** are keyed by insertion code too (`S52A`), and labels carry
  the chain when more than one chain is used (`A:V59`) (S1, S2).
- Command-line errors in input files and option values are reported as a
  one-line `ERROR:` message with exit code 1, without a traceback.
- `--max-position` is deprecated: it never had an effect, and now prints a
  warning (G3).

### Removed

- The legacy `coevolution/` and `groupsim/` script folders and their apptainer
  files, replaced by the `evoguide` package and `containers/evoguide.def`.
- Unused dependencies: biopython, and the FastAPI/uvicorn web-server stack from
  `environment.yml`.

### Fixed

- `</script>` in a FASTA header or group name could break a report page
  (a script-injection risk with untrusted alignments) (R7).
- Duplicate FASTA headers are rejected instead of silently using the first match (P4).
- Ranking ties are ordered stably (C8).
- Importing the coevolution module no longer hides GPU 0 from TensorFlow (C9).
- `ref_index` in GroupSim tables is always an integer, or blank at reference gaps (G7).
- The GroupSim builder could not add groups; its scorer now matches the Python
  scorer, and is tested against the same fixtures (R1, R5).
- The 2D dashboard's download is named after its contents (R9); a backtick in a
  header no longer gains a backslash on the single-site page (R8); `network.html`
  pins d3 to 7.9.0 (R6).

[Unreleased]: https://github.com/nebiolabs/EvoGuide/compare/v1.0.1...HEAD
[1.0.1]: https://github.com/nebiolabs/EvoGuide/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/nebiolabs/EvoGuide/releases/tag/v1.0.0
