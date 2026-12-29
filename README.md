# EvoGuide

EvoGuide is a bioinformatics toolkit for analyzing protein multiple-sequence
alignments. It provides command-line tools for coevolution analysis and
functional divergence scoring, and generates interactive HTML reports.

# Web version

[https://nebiolabs.github.io/EvoGuide/](https://nebiolabs.github.io/EvoGuide/)

# Local version quickstart

From a checkout of the repository, create the Conda environment and install
EvoGuide:

```bash
conda env create -f environment.yml
conda activate evoguide
python -m pip install -e .
```

Run either command-line tool with `--help` to see its options, or `--version`
to see which EvoGuide version is installed:

```bash
evoguide-coevo --help
evoguide-groupsim --help
```

# Contents

- [Overview and key features](#overview-and-key-features)
- [Repository layout](#repository-layout)
- [Program descriptions](#program-descriptions)
- [Requirements and installation](#requirements-and-installation)
- [Examples](#examples)
- [Output files](#output-files)
- [Citing EvoGuide](#citing-evoguide)
- [Development](#development)
- [License](#license)

# Overview and key features

EvoGuide takes protein multiple-sequence alignments in FASTA format and
produces interactive HTML dashboards alongside downloadable analysis tables.
Its two analysis workflows are:

- **Coevolution:** GREMLIN-based residue-pair scoring and contact prediction.
  Optionally generate pairwise analysis tables and calculate residue distances
  from a PDB or CIF structure.
- **GroupSim:** Score functional divergence at individual sites (1D) and
  pairs of sites (2D) across user-defined sequence groups. Configure gap
  filtering, score normalization, reference-sequence positions, and amino-acid
  similarity scoring.

Both tools write their results to an output directory, including HTML reports
and a `data/` subdirectory with analysis tables.

# Repository layout

- `src/evoguide/`: installable EvoGuide Python package.
- `examples/alignments/`: sample multiple-sequence alignments.
- `examples/structures/`: the 1XPB structure used by the coevolution example.
- `examples/reports/`: pre-generated example dashboards and result files, built
  by `examples/rebuild_examples.sh`.
- `data/groupsim/`: GroupSim research datasets.
- `notebooks/`: research and results-reproduction notebooks.
- `webapp/`: static GitHub Pages app running both tools in the browser.
- `crates/`: Rust analysis engine used by the web app (WebAssembly).
- `containers/`: Apptainer definition with both command-line tools.
- `tests/`: Python test suite.
- `docs/`: notes, including CLI behaviours worth revisiting.

The notebooks import the installed `evoguide` package, and their data paths are
relative to the repository root: run them with the repository root as the
working directory, in the `evoguide` environment.

# Program descriptions

| Command | Input | Description |
| --- | --- | --- |
| `evoguide-coevo` | FASTA alignment; optionally a PDB or CIF structure | Runs GREMLIN coevolution analysis and creates interactive dashboards. Pairwise analysis is optional. |
| `evoguide-groupsim` | FASTA alignment and sequence-group definitions | Runs 1D and 2D GroupSim analysis and creates interactive dashboards. |

For detailed command options, run the program with `--help`.

# Requirements and installation

EvoGuide requires Python 3.10 or later. Its Python dependencies are listed in
`pyproject.toml`; the repository's `environment.yml` provides the Conda
environment used for development.

## Install from source

```bash
conda env create -f environment.yml
conda activate evoguide
python -m pip install -e .
```

## Containers

`containers/evoguide.def` builds an Apptainer (Singularity) image with both
tools. Build it from the repository root:

```bash
apptainer build evoguide.sif containers/evoguide.def
apptainer run evoguide.sif coevo alignment.fasta --outdir coevo_results
apptainer run evoguide.sif groupsim alignment.fasta --groups-file groups.csv --outdir groupsim_results
```

# Examples

## Included demo alignments and reports

The repository includes example alignments under
[`examples/alignments/`](examples/alignments/),
along with pre-generated HTML reports and result tables:

- **Coevolution (TEM-1 beta-lactamase):**
  [Alignment](examples/alignments/coevo/BLAT_ECOLX_aln.fasta),
  [structure](examples/structures/1XPB.pdb) and
  [pre-generated report](examples/reports/coevo_1XPB_eff09/navigation.html). The report
  links to the coevolution dashboard, network view (with structure distances),
  single-site dashboard, and GroupSim builder. Its
  [result data](examples/reports/coevo_1XPB_eff09/data/) includes
  coevolution contacts and structure distances.
  `BLAT_ECOLX_aln.fasta` is a diversity-curated set of 450 beta-lactamase
  homologues: every sequence survives the 0.9 identity reweighting, so
  N<sub>eff</sub> = 450 and N<sub>eff</sub>/L = 1.57. Against the 1XPB
  structure its top L/5 long-range predictions are all true contacts at 8 A,
  and the top L are 78% correct against a 6% background.
  `data/gremlin_couplings.npz` is not kept in the repository: the full tensor
  is about 83 MB at this length. `examples/rebuild_examples.sh`, or the web
  app, writes it.
  [`1XPB_aln.fasta`](examples/alignments/coevo/1XPB_aln.fasta) is kept as the
  fixture for `crates/evoguide-core/tests/parity_1xpb.rs`. It is a much
  shallower set (N<sub>eff</sub>/L = 0.004) and predicts contacts at chance,
  so it is a regression target, not a worked example.
- **GroupSim (CBM9):**
  [Alignment](examples/alignments/groupsim/cbm9.ali),
  [groups](examples/alignments/groupsim/cbm9_groups.csv) and
  [site definitions](examples/alignments/groupsim/cbm9.sites), with a
  pre-generated
  [1D dashboard](examples/reports/groupsim_cbm9/navigation.html) and
  [score table](examples/reports/groupsim_cbm9/data/groupsim_1d_scores.csv).
- **Additional coevolution alignment:**
  [1YLT](examples/alignments/coevo/1YLT_aln.fasta)
  is also included as a larger example alignment.

Open the linked `navigation.html` files in a browser to explore the generated
reports.

`examples/rebuild_examples.sh` rebuilds these reports with every option spelled
out; run it in the `evoguide` environment. `examples/rebuild_examples.sh --check`
rebuilds them into a temporary folder and reports any file that differs from the
committed ones, without changing anything.

## In the browser

The [web app](webapp/) runs both tools — coevolution (GREMLIN, pairwise tables,
structure distances) and GroupSim — locally in the browser, with the same
options, the same interactive reports and the same `data/` files as the CLI.
It uses a Rust/WebAssembly engine (`crates/`) with multithreading and an
optional WebGPU path, and handles alignments up to roughly 1,000 modeled
columns; above that it warns that runs may be slow or run out of memory, and
like the CLI it stops above 1,800 (see [Alignment size](#alignment-size)). See
the [web app guide](webapp/README.md) for usage, development and GitHub Pages
deployment, and [docs/cli-quirks.md](docs/cli-quirks.md) for CLI behaviours the
port reproduces.

## Alignment input

Alignments are aligned FASTA with unique sequence names. Blank lines and
whitespace inside sequence lines are ignored.

Lower-case letters mean different things depending on where an alignment came
from, so `--lowercase` (on both tools) says what to do with them and with `.`:

| Value | Meaning |
| --- | --- |
| `auto` (default) | Work it out from the file (see below). |
| `insert` | Insertions relative to the query, as in A3M and A2M: remove them. |
| `residue` | Ordinary residues written in lower case, as in alignments from MAFFT or Clustal: upper-case them. `.` becomes a gap. |

`auto` reads a file as A3M or A2M when the name ends in `.a3m`/`.a2m`, when rows
of unequal length line up once lower-case letters and `.` are removed, or when
every column holding a lower-case letter or `.` holds only those (A2M insert
columns). Given lower-case letters and nothing else to go on, it treats them as
residues and warns, so an alignment is never quietly read the wrong way.

What was done is printed when the tool runs, saved to
`data/alignment_summary.json`, and shown in the web app. The alignment actually
analysed is written to `data/alignment.fasta`; when insertions were removed, the
file as supplied is kept beside it as `data/alignment_original.fasta`.

Characters outside `ARNDCQEGHILKMFPSTWYV-` (X, B, Z and so on) are treated as
gaps by every analysis, and counted in the same summary.

## Coevolution

Analyze an alignment and write the report to `coevo_results`:

```bash
evoguide-coevo alignment.fasta --outdir coevo_results
```

To also generate pairwise analysis and structure-based residue distances:

```bash
evoguide-coevo alignment.fasta \
  --generate-pairwise \
  --structure structure.cif \
  --structure-chain A \
  --outdir coevo_results
```

Use `--structure-chain all` to include every chain; residue labels then carry
the chain ID (`A:V59`). Structure files can be `.pdb`, `.ent`, `.cif` or
`.mmcif`.

### Alignment depth (N<sub>eff</sub>/L)

Coevolution needs enough *independent* sequences. Both the CLI and the web app
report N<sub>eff</sub>/L, where

- **N<sub>eff</sub>** is the effective number of sequences: each sequence is
  weighted 1/m, with m the number of sequences (itself included) at least
  `--eff-cutoff` identical to it, so a cluster of near-identical sequences
  counts about once. N<sub>eff</sub> is the sum of those weights.
- **L** is the **length of the reference sequence** — its non-gap characters,
  not the number of modeled columns. L does not move when gap filtering does,
  and it is the protein length the published thresholds are quoted against.

GREMLIN fits a 20x20 coupling matrix per position pair, so the parameter count
grows as L^2 and N<sub>eff</sub>/L says how much independent data backs each
position. The usable regime is N<sub>eff</sub>/L >= 1, with reliable couplings
around N<sub>eff</sub>/L >= 5 (Kamisetty et al., PNAS 2013; Ovchinnikov et al.,
eLife 2014). The thresholds are usually quoted for weighting at 80% identity;
EvoGuide's default `--eff-cutoff 0.9` gives a somewhat larger N<sub>eff</sub>.

The value is printed when the tool runs, written to
`data/alignment_depth.json`, and shown in a banner at the top of the
coevolution dashboard with a `?` that explains it. Below 1 the CLI warns that
most predicted pairs are likely noise, and the banner turns red; between 1 and
5 it warns that weaker pairs and individual couplings are less reliable, and
the banner is amber.

The single-site page embeds the per-residue coupling z-scores in compressed
form, at roughly one byte per z-score: about (20·L)² bytes, so 1 MB for a
46-residue reference and 28 MB for a 276-residue one, growing with the square
of the reference length. A shallow alignment packs much smaller than that,
because almost all of its couplings come out near zero and compress away; do
not read a small page as a sign that the fit went well. For long alignments, `--couplings topk` keeps only the strongest
partners of each residue (`--couplings-topk`, default 100), and
`--couplings none` leaves them out. Either way `data/gremlin_couplings.npz`
holds every z-score as float32 (`scores[x, a, y, b]`, NaN for pairs that were
not scored, with `msa_pos`, `ref_pos`, `ref_aa`, `alphabet`, `min_sep`, `mean`
and `std`; open it with `numpy.load`). `--couplings-json` also writes the same
values as `data/gremlin_couplings.json`, rounded to 3 decimals; that file is
large (about 150 MB for 263 residues).

The index `x` runs over the columns GREMLIN modeled. By default those are the
columns where the reference has a residue; with `--no-filter-on-ref` they also
include columns where the reference has a gap, and there `ref_pos` is 0 in the
`.npz` (`refPos` is `null` in the JSON) and `ref_aa` is `-`.

### Alignment size

GREMLIN's memory use grows with the square of the number of modeled columns
(those left after gap filtering). Both the CLI and the web app stop with an
error above 1,800 modeled columns: lower `--gap-cutoff` to drop more gappy
columns, or trim the alignment.


## GroupSim

GroupSim sequence names must match the FASTA headers. Define groups in a CSV,
TSV, TXT, or XLSX file with one group per column, group names in the first row,
and sequence names below them. For example, `groups.csv`:

```csv
Group A,Group B
seq_1,seq_3
seq_2,seq_4
```

Run the analysis:

```bash
evoguide-groupsim alignment.fasta --groups-file groups.csv --outdir groupsim_results
```

Alternatively, put the groups and options in a JSON file, `groupsim.json`, and
pass `--config groupsim.json`. Its keys are the option names with underscores;
every option except `--outdir` is then read from the file:

```json
{
  "groups_file": "groups.csv",
  "cons_win_len": 3
}
```

`evoguide-groupsim --help` lists every option with its default.

By default, GroupSim runs both 1D and 2D analysis. Add `--skip-2d` to run only
the 1D analysis.

## Repeating a run

Every output folder holds `data/run_parameters.json`, with the EvoGuide version,
the names of the input files and every analysis option. Pass it to `--config` to
repeat the run with the same options (the input files are still given on the
command line):

```bash
evoguide-groupsim alignment.fasta --config results/data/run_parameters.json --outdir results_again
```

Its `parameters` object, on its own, is also a valid `--config` file, and a
starting point for writing one.

# Output files

Open `navigation.html` in a browser: it holds every report page in tabs and
shows the EvoGuide version that made them. The `data/` folder holds the results
as files.

## `evoguide-coevo`

| File | Contents |
| --- | --- |
| `navigation.html` | Tabs for all the pages below |
| `coevo_dashboard.html` | Ranked coevolving column pairs, with the N<sub>eff</sub>/L depth banner |
| `network.html` | Coevolution network; with `--structure`, coloured by residue distance |
| `single_site_dashboard.html` | Residue frequencies and coupling partners of each position |
| `pairs_dashboard.html` | Residue combinations at each column pair (`--generate-pairwise`) |
| `groupsim_builder.html` | Define sequence groups and score them with GroupSim in the page |
| `data/coevolution_contacts.csv` | Every scored pair: `msa_i`, `msa_j` (alignment columns), `zscore`, `ref_i`, `ref_j` (reference residue numbers) |
| `data/gremlin_couplings.npz` | The full coupling z-score tensor (see [Alignment depth](#alignment-depth-neffl)) |
| `data/gremlin_couplings.json` | The same as JSON (`--couplings-json`) |
| `data/structure_distances.csv` | `distance`, `residue_i`, `residue_j` from the structure (`--structure`) |
| `data/pairs_pairs_*.csv` | Pair tables behind the pairs dashboard (`--generate-pairwise`) |
| `data/alignment_depth.json` | N<sub>eff</sub>, reference length L and N<sub>eff</sub>/L |

## `evoguide-groupsim`

| File | Contents |
| --- | --- |
| `navigation.html` | Tabs for the pages below |
| `groupsim_1d_dashboard.html` | Positions ranked by GroupSim score |
| `groupsim_2d_dashboard.html` | Position pairs ranked by score (not with `--skip-2d`) |
| `data/groupsim_1d_scores.csv` | `rank`, `msa_index`, `ref_index`, `jsd`, `score`, and residue counts per group |
| `data/groupsim_2d_scores.csv` | `msa_index`, `ref_index` (column pairs) and `score` (not with `--skip-2d`) |
| `data/groupsim_2d_scores_with_counts.csv` | The same, with residue counts per group, as the 2D dashboard reads it |

## Both tools

| File | Contents |
| --- | --- |
| `data/alignment.fasta` | The alignment as analysed |
| `data/alignment_original.fasta` | The file as supplied, when insertions were removed from it |
| `data/alignment_summary.json` | How the alignment was read (see [Alignment input](#alignment-input)) |
| `data/run_parameters.json` | EvoGuide version, input file names and every option (see [Repeating a run](#repeating-a-run)) |

The web app writes the same files into its downloadable zip.

# Citing EvoGuide

See [CITATION.cff](CITATION.cff). Please also cite the methods EvoGuide
implements:

- **GroupSim:** Capra JA and Singh M. Characterization and prediction of
  residues determining protein functional specificity. *Bioinformatics*
  24(13):1473–1480, 2008.
- **GREMLIN:** Kamisetty H, Ovchinnikov S and Baker D. Assessing the utility of
  coevolution-based residue–residue contact predictions in a sequence- and
  structure-rich era. *PNAS* 110(39):15674–15679, 2013; and Balakrishnan S,
  Kamisetty H, Carbonell JG, Lee SI and Langmead CJ. Learning generative models
  for protein fold families. *Proteins* 79(4):1061–1078, 2011.

# Development

See [CONTRIBUTING.md](CONTRIBUTING.md) for the development setup, the tests and
linters, how to change an analysis in both implementations, and the release
checklist. Changes are recorded in [CHANGELOG.md](CHANGELOG.md).

# License

Copyright (C) 2026 New England Biolabs

EvoGuide is free software, distributed under the GNU General Public License,
version 3 or (at your option) any later version. See [LICENSE](LICENSE).

EvoGuide includes GroupSim code by Capra and Singh, licensed under GPL-2.0 or
later, and is adapted from GREMLIN code by Sergey Ovchinnikov. See
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for these and the other
third-party components and datasets.
