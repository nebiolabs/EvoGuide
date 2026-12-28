# EvoGuide in the browser

A static GitHub Pages app that runs the EvoGuide command-line tools,
`evoguide-coevo` and `evoguide-groupsim`, entirely in the browser. It accepts
the same inputs and options and produces the same interactive reports and data
files. Alignments and structures never leave the user's device.

The engine is Rust compiled to WebAssembly (`../crates/evoguide-core`). It uses
SIMD and multithreading, plus a WebGPU path for the GREMLIN fit. The reports are
the CLI's own HTML templates, read from `../src/evoguide/*/templates`, so the
CLI and the web app share a single copy.

## Using the app

### Coevolution

Load an aligned FASTA and, optionally, a PDB/mmCIF structure. Set the
`evoguide-coevo` options, then run.

- **Preview:** before a run, the app shows the modeled column count, Neff,
  the reference length L, Neff/L, estimated memory and estimated CPU time.
- **Alignment depth (Neff/L):** shown as a colour-coded badge in the preview
  and the results line, with a `?` that explains the number; L is the reference
  sequence's length. A shallow alignment (Neff/L below 1) is also called out in
  the results notes. The same banner appears on the downloaded coevolution
  dashboard, and the figures go to `data/alignment_depth.json`. See the
  [main README](../README.md#alignment-depth-nsubeffsubl).
- **Compute on:**
  - **Auto** times one CPU iteration and two GPU iterations, then uses the
    faster backend.
  - If WebGPU fails, the fit falls back to the CPU.
- **Reports** open as tabs: Coevolution, Network, Single Site, Pairs (with
  *Pairwise tables*), and GroupSim builder.

### GroupSim

Load an aligned FASTA. Then define two or more groups, either from a groups
file or in the editor:

- **Groups file:** `.xlsx`, `.csv`, `.tsv` or `.txt`, with one column per group
  and the group names in row 1.
- **Editor:** "Add matching" adds every header that contains the typed text.

Reports: 1D Analysis and 2D Analysis (unless *Skip 2D* is set).

The **maximize** button (top right of the results) expands the reports to the
whole window. Press it again, or Esc, to restore.

### Downloads

- **Download report (.zip):** the same folder layout the CLI writes,
  `navigation.html`, the dashboards and `data/`.
- **couplings** (CLI `--couplings`): what the downloaded single-site page
  embeds. *all* keeps every coupling z-score, compressed to roughly one byte
  per z-score, so about (20·L)² bytes: 28 MB for the beta-lactamase example
  at L = 276, and much less for a shallow alignment, whose couplings are
  mostly near zero. The app shows the figure next to the option before you
  download. *strongest per residue* keeps the given number of partners per
  position and residue, for long alignments; *none* leaves them out. The zip
  always has `data/gremlin_couplings.npz` with every z-score.
- **JSON** (CLI `--couplings-json`): also adds `data/gremlin_couplings.json`,
  about (20·L)² × 6 bytes.
- **Data files:** downloads each CSV individually.

## Layout

```
crates/evoguide-core/     Rust engine (native for tests/benchmarks, WebAssembly for the app)
  src/fasta.rs msa.rs     FASTA parsing, gap/reference filtering, sequence weights
  src/gremlin.rs          GREMLIN fit (CPU), half storage + fused Adam
  src/coevo.rs stats.rs   APC, SciPy-compatible Box-Cox, contacts, coupling z-scores
  src/pairs.rs            csv_pair_processor
  src/structure.rs        PDB/mmCIF parsing and residue distances (biotite behaviour)
  src/groupsim.rs         GroupSim 1D (mod/original) and 2D, groups files
  tests/                  golden fixtures from the Python CLI + TensorFlow parity test
crates/evoguide-wasm/     wasm-bindgen API (CoevoJob, GroupSimJob, structureDistances, …)
webapp/
  index.html src/app/     the app (forms, worker client, results, xlsx reader)
  src/engine/             worker, protocol, WebGPU kernels (gpu/gremlin.wgsl)
  src/reports/            TypeScript port of html_generators.py, lazy couplings, zip
  e2e/                    Node and headless-Chrome tests, benchmark driver
  bench.html              engine benchmark page
```

How GREMLIN fits in a browser (the maths is identical to the CLI):

- **Half storage.** `W` stays symmetric, so `W` and the Adam first moment are
  kept as upper-triangle 20×20 blocks only.
- **No gradient tensor.** Each block's gradient is folded straight into the
  Adam moment.
- **Gathers instead of dense matrix multiplies.** One-hot × `W` is computed as
  row gathers, which is 20× fewer multiply-adds than TensorFlow's `tensordot`.

## Development

Requirements:

- **Rust:** the version pinned in `rust-toolchain.toml` at the repository root.
  rustup installs it, with the `wasm32-unknown-unknown` target, on first use.
- **Threaded build:** the pinned `nightly-2026-11-01` toolchain with `rust-src`.
  Override the toolchain with `EVOGUIDE_NIGHTLY`, or skip the threaded build
  with `EVOGUIDE_SKIP_MT=1`.
- **wasm-bindgen CLI:** the version must match the one pinned in
  `crates/evoguide-wasm/Cargo.toml`.
- **Node:** version 22 or later.

```bash
cd webapp
npm install
npm run build:wasm     # src/engine/pkg/{st,mt}
npm run dev            # http://localhost:5173 (sends COOP/COEP headers)
npm run build          # dist/ for GitHub Pages
```

On WSL with the repository on a Windows drive (`/mnt/c`), file-change events
don't reach Vite. Start the dev server with `VITE_POLL=1 npm run dev`.

### Tests

```bash
cargo test --release -p evoguide-core   # golden fixtures + TensorFlow parity (repo root)
npm test                                # same checks through the WebAssembly build
npm run test:e2e                       # full app in headless Chrome, both tools
```

`test:e2e` loads `examples/structures/1XPB.pdb` unless given `--structure
other.pdb` (or `--structure none`). It compares the downloaded
`alignment_summary.json` and `structure_distances.csv` byte for byte with the
example reports, and `run_parameters.json` with theirs (allowing for the options
the test sets differently). Rebuild the examples (`examples/rebuild_examples.sh`)
after changing any of these outputs.

Regenerate the golden fixtures with
`python crates/evoguide-core/tests/golden/generate.py`, run in the `evoguide`
conda environment.

### Benchmarks

```bash
cargo run --release -p evoguide-core --bin evoguide-bench -- alignment.fasta out/prefix
node e2e/bench.mjs --file alignment.fasta --backend cpu|gpu|auto
```

To benchmark a real GPU from WSL, drive Windows Chrome with Windows Node.
WSL's Chrome only gets SwiftShader, a software renderer:

```bash
"/mnt/c/Program Files/nodejs/node.exe" e2e/bench.mjs --url http://localhost:5173/ \
  --chrome 'C:\Program Files\Google\Chrome\Application\chrome.exe' \
  --chrome-args "--enable-unsafe-webgpu --enable-gpu --use-angle=d3d11 --force_high_performance_gpu" \
  --file 'C:\path\to\alignment.fasta' --backend gpu
```

## Deployment

`.github/workflows/pages.yml` runs on pushes to `main` (and checks pull
requests). It installs the Rust toolchains and `wasm-bindgen`, runs the Rust and
WebAssembly tests, builds, and deploys `webapp/dist`. In the repository's
**Settings → Pages**, select **GitHub Actions** as the source.

GitHub Pages cannot send the COOP/COEP headers that WebAssembly threads need.
`public/coi-serviceworker.min.js` adds them through a service worker, which
reloads the page once on the first visit. Without it, the app falls back to the
single-threaded build.

## Limits

- **Memory:**
  - W + Adam moment come to about `L(L−1)/2 × 3.2 kB`, plus `N·L·80 B` for
    residuals: 109 MB for 1YLT, 1.8 GB at `L = 1000`.
  - The CPU path is limited by WebAssembly's 4 GB address space, which is
    enough for about 1,000 modeled columns.
  - The GPU path needs each buffer to fit the adapter's
    `maxStorageBufferBindingSize`.
- **Time:** grows with `N·L²·iterations`; see the measurements below. The app
  shows an estimate before each run.
- **Browsers:**
  - WebGPU: Chrome/Edge, Safari 26, Firefox on Windows. Everything else uses
    the CPU path.
  - On weak integrated GPUs the CPU is often faster, which *Auto* detects.
- **Progress bar:** keep CSS animations off it during GPU fits. Compositor
  animations share Chrome's GPU process with WebGPU, and an animated bar slowed
  GPU fits about 4× (`styles.css`).

## Measurements

Test machine: Intel i9-10900K (10 cores / 20 threads), Chrome, 100 iterations
with CLI default options. For comparison, the TensorFlow CLI on the same machine
took 30 s (1XPB) and 170 s (1YLT).

| Alignment (N × modeled columns) | Native Rust, 20 threads | Browser WASM, 20 threads | Browser WASM, 4 threads | WebGPU, RTX 6000 | WebGPU, Intel UHD 630 |
|---|---|---|---|---|---|
| 1XPB (498 × 263) | 4.4 s | 5.1 s | — | 1.1–1.7 s | 36 s |
| 1YLT (8,500 × 261) | 47 s | 57 s | ≈136 s | 10.9 s | ≈700 s |
| synthetic (2,000 × 600) | ≈91 s | ≈125 s | — | ≈21 s | — |
| synthetic (2,000 × 1,000) | ≈380 s | ≈490 s | — | ≈57 s | — |

Values marked ≈ are extrapolated from 3–10 iterations.

## Parity with the CLI

| Output | Check |
|---|---|
| `coevolution_contacts.csv` | 1XPB and 1YLT against TensorFlow: top-L contacts 100% identical, z-score Pearson r = 1.0000, Spearman ρ ≥ 0.998. The WebGPU and CPU paths give identical loss trajectories. |
| `gremlin_couplings.json`, `.npz`, single-site payload | From the same W: 99.994% of values identical; the rest differ by 0.001 (float32 vs float64 rounding). The packed payload and `.npz` use the CLI's layout. |
| `pairs_pairs_*.csv` | Same rows on 1XPB (tie order within equal frequencies may differ) |
| `structure_distances.csv` | Byte-identical (RCSB 1XPB in PDB and mmCIF, plus synthetic edge cases) |
| `alignment.fasta`, `alignment_original.fasta` | Byte-identical (1XPB, CBM9 and an A3M file); like the CLI, the file as uploaded is kept only when insertions were removed |
| `alignment_summary.json` | Byte-identical, except the wording of the lower-case warning, which names the app's menu rather than `--lowercase` |
| `groupsim_1d_scores.csv`, `groupsim_2d_scores*.csv` | Byte-identical across methods, matrices, windows, normalisation, reference options and 2- or 3-group cases |

These hold for the files downloaded from the app, not only for the engine in
isolation (`e2e/app.mjs` plus comparison against the CLI).

The web engine reproduces the CLI's behaviour, including several quirks.
[`../docs/cli-quirks.md`](../docs/cli-quirks.md) lists them, with the few places
where the web app deliberately differs.
