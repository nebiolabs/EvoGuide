# Contributing to EvoGuide

EvoGuide has two implementations of the same analyses, and they must agree:

- **Python package** (`src/evoguide/`): the `evoguide-coevo` and `evoguide-groupsim`
  commands.
- **Rust engine** (`crates/`): compiled to WebAssembly for the browser app in
  `webapp/`.

## Development setup

```bash
conda env create -f environment.yml    # Python 3.10, dependencies, pytest, ruff
conda activate evoguide
python -m pip install -e ".[dev]"
```

For the Rust engine and the web app, see the
[web app guide](webapp/README.md#development). It covers the Rust toolchains,
wasm-bindgen and Node.

## Checks

Run these before sending a change; CI (`.github/workflows/ci.yml` and
`pages.yml`) runs the same commands.

```bash
# Python
ruff check .
ruff format --check .
pytest

# Rust (repository root)
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --release -p evoguide-core    # release: the TensorFlow parity test is slow in debug

# Web app (webapp/)
npm run build:wasm && npm run typecheck
npm test                                 # engine checks through WebAssembly
npm run test:e2e                         # the whole app in headless Chrome
```

`pytest` needs TensorFlow for the coevolution command tests and skips them when
it is not installed. Everything else runs without it.

## Changing an analysis

1. **Change both implementations.** A change to parsing, scoring or output in
   `src/evoguide/` needs the same change in `crates/evoguide-core/`, and the
   reverse. [docs/cli-quirks.md](docs/cli-quirks.md) records past changes made
   this way, and behaviours kept on purpose. Read the rows marked "matches"
   before "fixing" one.
2. **Regenerate the golden fixtures** from the Python implementation:
   `python crates/evoguide-core/tests/golden/generate.py`. Both `pytest` and
   `cargo test` compare against these files, so a mismatch between the two
   implementations fails the tests.
3. **Rebuild the example reports** if the change affects output:
   `examples/rebuild_examples.sh`. `pytest` compares a fresh GroupSim run with
   `examples/reports/groupsim_cbm9` byte for byte. The Rust parity test and
   `npm run test:e2e` also read the examples.
4. **Add a line to [CHANGELOG.md](CHANGELOG.md)** under `[Unreleased]`. Call
   out anything that changes results.

Report templates live in `src/evoguide/*/templates/`. The web app fills the
same files (`webapp/src/reports/generators.ts`), so a placeholder added to a
template needs filling in both places.

## Style

- Python: ruff lints and formats (configuration in `pyproject.toml`).
  `.git-blame-ignore-revs` lists the commit that first formatted the codebase.
  Run `git config blame.ignoreRevsFile .git-blame-ignore-revs` to skip it in
  `git blame`.
- Rust: `cargo fmt` and `cargo clippy`.
- TypeScript: strict type-checking (`npm run typecheck`).

## Release checklist

1. Set the version in `src/evoguide/__init__.py`, the `[workspace.package]`
   section of `Cargo.toml`, and `webapp/package.json` and
   `webapp/package-lock.json`. `tests/test_version.py` fails if they differ.
2. In `CHANGELOG.md`, rename `[Unreleased]` to `[X.Y.Z] - YYYY-MM-DD`, start a
   new empty `[Unreleased]` section, and update the links at the bottom.
3. Rebuild the examples (`examples/rebuild_examples.sh`), so their reports carry
   the new version, then check them with `examples/rebuild_examples.sh --check`.
4. Run every check above, and build the container:
   `apptainer build evoguide.sif containers/evoguide.def`, then
   `apptainer test evoguide.sif`.
5. Commit, tag `vX.Y.Z`, and push the tag.
