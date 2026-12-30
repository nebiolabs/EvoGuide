# Third-party notices

EvoGuide is Copyright (C) 2026 New England Biolabs. EvoGuide as a whole is
distributed under the GNU General Public License, version 3 or (at your option)
any later version. See [LICENSE](LICENSE). It includes or is derived from the
following third-party work.

## Code

### GroupSim (Capra & Singh 2008)

- Files: `src/evoguide/groupsim/groupsim_original.py`,
  `src/evoguide/groupsim/groupsim_mod.py`, `src/evoguide/groupsim/groupsim_2D.py`
  (modified), and their Rust translation in
  `crates/evoguide-core/src/groupsim.rs`.
- License: GNU General Public License, version 2 or (at your option) any later
  version. The original notice is kept at the top of each Python file.
- Cite: Capra JA and Singh M. Characterization and prediction of residues
  determining protein functional specificity. *Bioinformatics* 24(13):1473–1480,
  2008.

### GREMLIN (Sergey Ovchinnikov)

- Files: `src/evoguide/coevo/coevo_analysis.py` (adapted), and its Rust
  translation in `crates/evoguide-core/src/gremlin.rs`.
- License: "THE BEER-WARE LICENSE" (Revision 42). The original notice is kept in
  `coevo_analysis.py`.
- Cite: Kamisetty H, Ovchinnikov S and Baker D. Assessing the utility of
  coevolution-based residue–residue contact predictions in a sequence- and
  structure-rich era. *PNAS* 110(39):15674–15679, 2013.

### d3 (Mike Bostock)

- File: `src/evoguide/coevo/templates/d3.min.js`
  ([d3](https://d3js.org/) 7.9.0), inlined into every `network.html` report by
  the command-line tool and the web app.
- License: ISC. The notice is kept at the top of the file.

### Web app dependencies

Bundled into the browser app (`webapp/`):

| Package | License |
| --- | --- |
| [fflate](https://github.com/101arrowz/fflate) | MIT |
| [coi-serviceworker](https://github.com/gzuidhof/coi-serviceworker) (`webapp/public/coi-serviceworker.min.js`) | MIT |
| [DM Sans](https://github.com/googlefonts/dm-fonts) and [DM Mono](https://github.com/googlefonts/dm-mono) fonts, from [Fontsource](https://fontsource.org/) | OFL-1.1 |

The Rust engine depends on [rayon](https://github.com/rayon-rs/rayon),
[wasm-bindgen](https://github.com/rustwasm/wasm-bindgen) and
[wasm-bindgen-rayon](https://github.com/RReverser/wasm-bindgen-rayon), all
available under the MIT or Apache-2.0 licenses.

## Data

The research datasets in `data/groupsim/` are third-party data, included only to
reproduce published benchmarks. See [data/groupsim/README.md](data/groupsim/README.md)
for where each comes from and what to cite.
