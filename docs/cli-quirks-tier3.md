# Remaining work from docs/cli-quirks.md

One item from [cli-quirks.md](cli-quirks.md) is still open, G10 (C7, R5 and S1
in this list are done). They were left out
of the first two rounds because each is a design change rather than a fix, not
because they are low value. Each section below is self-contained: take one, ignore
the rest.

Read [cli-quirks.md](cli-quirks.md) first for what the row says and why the
behaviour exists. **Rows already marked "fixed" there are done** -- do not redo
them.

## How this repo works

The same analyses exist twice and must stay in step:

| | Python CLI | Rust engine (native + WebAssembly) |
| --- | --- | --- |
| Coevolution | `src/evoguide/coevo/` | `crates/evoguide-core/src/{coevo,gremlin,msa}.rs` |
| Pair tables | `src/evoguide/coevo/csv_pair_processor.py` | `crates/evoguide-core/src/pairs.rs` |
| Structure | `src/evoguide/coevo/distances.py` | `crates/evoguide-core/src/structure.rs` |
| GroupSim | `src/evoguide/groupsim/` | `crates/evoguide-core/src/groupsim.rs` |
| Alignment parsing | `src/evoguide/fasta.py` | `crates/evoguide-core/src/fasta.rs` |
| Report templates | `src/evoguide/*/templates/*.html` (shared: the web app imports these same files) | `webapp/src/reports/generators.ts` |

**Change both, or say clearly in the commit message why only one.** Golden
fixtures in `crates/evoguide-core/tests/fixtures/` are generated from the Python
side and compared against the Rust side, so a one-sided change fails the tests --
which is the point.

Work directly on `main`; this project has no releases yet and output formats may
change. Do not create a branch unless asked.

### Commands

```bash
PY=/home/sean/miniforge3/envs/evoguide/bin/python   # the `evoguide` conda env

cargo test -p evoguide-core --release               # 34 tests; needs --release
cargo clippy --release -p evoguide-core -p evoguide-wasm --all-targets
$PY crates/evoguide-core/tests/golden/generate.py   # regenerate fixtures
cd webapp && npm run build:wasm && npm run typecheck && npm test
cd webapp && node e2e/app.mjs --backend cpu         # real browser, needs Chrome
```

Rebuild the WebAssembly (`npm run build:wasm`) after **any** Rust change, or the
web tests silently check a stale engine.

When a change moves numbers, regenerate the fixtures and read the diff before
trusting it: confirm each changed file is one you expected, and that the rows
changed the way the fix predicts. A useful trick is to generate the *old*
behaviour alongside the new one as a second fixture (as `pairs_nofilt_*` does for
T3/T4) so the two effects can be separated.

### Things that will mislead you

- **`examples/reports/` was regenerated on 2026-12-19** with the current CLI
  by `examples/rebuild_examples.sh`. Before then it was stale; the new 1XPB contacts kept
  the same top-L pairs. `crates/evoguide-core/tests/parity_1xpb.rs` compares the
  Rust engine to its `coevolution_contacts.csv` by rank correlation, so it shows
  close agreement with the Python CLI, not byte equality.
- GREMLIN runs **are** reproducible here: the same input twice gives byte-identical
  contacts, so comparing two runs is a valid way to tell a real change from noise.
- A full 1XPB run (498 sequences, 263 modelled columns, 100 iterations) takes about
  a minute in Python. Run it in the background rather than blocking on it.

---

## C7 -- done

The single-site page now embeds a compressed payload rather than the JSON
tensor (1XPB: 152 MB -> 2.1 MB page). `--couplings full|topk|none` chooses what
it holds, `data/gremlin_couplings.npz` always holds the full float32 tensor, and
`--couplings-json` still writes the old file (byte-identical to before). The
payload format is documented in `src/evoguide/coevo/couplings.py`; the page
decodes it in `setGremlinCouplings` (`single_template.html`), and the web app
writes the same payload and `.npz` (`webapp/src/reports/couplings.ts`).

---

## G10 -- 2D GroupSim output grows as L²

**Problem.** 2D scoring evaluates every column pair. `valid_positions` (restrict
to the columns that passed 1D filtering) exists in the adapter and is plumbed
through the pipeline, but nothing ever passes it, so it is dead.

**Where.** `src/evoguide/groupsim/pipeline.py:127` (`run_2d_analysis(self,
valid_positions=None)`) and its only caller in `run()`, which omits the argument;
the filter itself is `src/evoguide/groupsim/groupsim_adapter.py:256`. The pair
loop is `src/evoguide/groupsim/groupsim_2D.py:283`. Rust: `score_2d` at
`crates/evoguide-core/src/groupsim.rs:741`, which already computes a `valid`
column list for gap cutoffs.

**Careful -- this is not simply "pass the 1D positions".** 1D and 2D deliberately
filter differently today (cli-quirks G9: the 1D conservation window uses scored
columns only, the 2D window uses every column). Restricting 2D to 1D-passing
columns changes which pairs exist *and* can change the window scores. So:

- Make it opt-in (a flag plus a config key), default off, so existing output is
  unchanged.
- Decide and document whether the 2D conservation window still sees all columns.
  Changing that is a separate behaviour change and should not ride along silently.

Worth checking first with the user whether they want the restriction to be the
default eventually; that decides whether this is a flag or a migration.

**Verification.** Add a fixture case with the flag on, alongside the existing
`case_a_2d.csv` / `case_c_2d.csv` with it off, so both paths are covered.

---

## R5 -- done

Kept the builder's JavaScript scorer (no WebAssembly in CLI reports) and tested
it instead. The scoring code sits between `// <groupsim-scorer>` markers in
`groupsim_builder_template.html` as a DOM-free `scoreGroupSim()`;
`webapp/e2e/engine.test.mjs` extracts it and checks it against the Python
fixtures `case_builder_{a..g}_1d.csv` (the settings the page can express:
`mod` or `original`, with or without normalisation; identity matrix, gaps not
scored, reference positions only). The page now defaults to the CLI's `mod`
with normalisation; it used to offer only `original` without normalisation.
The comparison found three differences, now fixed: non-reference columns were
dropped before the conservation window, ambiguity codes counted as residues, and
a 0 setting fell back to the default (`webapp/e2e/app.mjs` covers that one in
the page). The group filter is now parsed rather than compiled to JavaScript,
with real precedence (`!`, then `&`, then `|`) and nested parentheses;
`engine.test.mjs` tests it too.

---

## S1 -- done

Residues are keyed by (chain, number, insertion code) in `distances.py` and
`structure.rs`, sorted in that order, and labelled `S52A` (`A:S52A` with several
chains). For `--structure-min-sep`, separation is counted along the ordered chain
(`chain_positions` on both sides): each step adds the gap in residue number, or 1
when the number repeats. So `52, 52A, 53` sit at 52, 53, 54, and gaps in numbering
still count as before. Without insertion codes this is the residue number itself,
so the C4/S3 rule (`abs(Δ) ≥ min_sep`) and its output are unchanged; two real PDB
files gave byte-identical CSVs before and after. The `SER A 4 A` residue in the
synthetic fixture is now its own residue.

---

## Also open

- `coevolution/bin/` and `groupsim/bin/` are older, diverged copies of
  `src/evoguide/` (26 tracked files, including their own `templates/`) that
  received none of the recent fixes -- so the security fix for `</script>` in a
  FASTA header (cli-quirks R7) is missing from those template copies. Deleting
  them was recommended; the user has not decided, so ask first. Nothing packages
  them: neither `pyproject.toml`, `bioconda/meta.yaml` nor
  `coevolution/apptainer.def` refers to them.
- Rows in cli-quirks.md marked "matches" are deliberate and were reviewed: C1, C3,
  C5, G11, S5, T5, G6, G8, G9, R2. Do not "fix" them without discussing it -- some
  reproduce the published GREMLIN and GroupSim methods on purpose.
