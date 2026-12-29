// Node smoke tests of the WebAssembly engine (single-threaded build) against the
// Python golden fixtures. Run: node --test e2e/engine.test.mjs (after build:wasm).
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { test } from "node:test";
import * as wasm from "../src/engine/pkg/st/evoguide_wasm.js";

const here = new URL(".", import.meta.url);
const fixtures = new URL("../../crates/evoguide-core/tests/fixtures/", here);
const read = (p) => readFileSync(new URL(p, fixtures), "utf8");
const bytes = (p) => readFileSync(new URL(p, fixtures));
wasm.initSync({ module: readFileSync(new URL("../src/engine/pkg/st/evoguide_wasm_bg.wasm", here)) });

const sortedRows = (csv) => csv.trim().split(/\r?\n/).slice(1).sort();

test("GroupSim 1D and 2D match the CLI", () => {
  const job = new wasm.GroupSimJob(bytes("groupsim/cbm9.fasta"));
  assert.deepEqual(job.setGroupsFromTable(read("groupsim/groups2.csv"), ","), ["Sub1", "Sub2"]);
  const cfg = new wasm.GroupSimConfig();
  const r1 = job.score1d(cfg);
  assert.equal(r1.csv(), read("groupsim/case_a_1d.csv"));
  const records = JSON.parse(r1.recordsJson());
  assert.equal(records.length, r1.rowCount);
  assert.equal(typeof JSON.parse(records[0].Sub1_counts).G, "number");

  const job80 = new wasm.GroupSimJob(bytes("groupsim/cbm9_80.fasta"));
  job80.setGroupsFromTable(read("groupsim/groups2.csv"), ",");
  assert.equal(job80.score2d(cfg).csv(true), read("groupsim/case_a_2d.csv"));
});

test("GroupSim groups can be set from JS (e.g. parsed spreadsheets)", () => {
  const job = new wasm.GroupSimJob(bytes("groupsim/cbm9.fasta"));
  const names = job.headers();
  job.setGroup("Sub1", names.filter((n) => n.includes(" Sub1 ")));
  job.setGroup("Sub2", names.filter((n) => n.includes(" Sub2 ")));
  assert.equal(job.score1d(new wasm.GroupSimConfig()).csv(), read("groupsim/case_a_1d.csv"));
});

// The GroupSim builder page (CLI reports and web app) has its own JavaScript
// scorer. Run that code, taken from the template between its markers, against
// the CLI fixtures written for the settings the page can express.
const builderTemplate = readFileSync(
  new URL("../../src/evoguide/coevo/templates/groupsim_builder_template.html", here), "utf8");
const scorerSource = builderTemplate.match(/\/\/ <groupsim-scorer>([\s\S]*?)\/\/ <\/groupsim-scorer>/)[1];
const scoreGroupSim = new Function(`${scorerSource}\nreturn scoreGroupSim;`)();

function parseFastaText(text) {
  const headers = [], seqs = [];
  for (const block of text.split(">").slice(1)) {
    const [h, ...rest] = block.split(/\r?\n/);
    headers.push(h.trim());
    seqs.push(rest.join("").trim());
  }
  return { headers, seqs };
}

// Quoted fields hold the counts JSON (with doubled quotes); the rest are plain.
const csvFields = (line) =>
  [...line.matchAll(/"((?:[^"]|"")*)"|([^,]*)/g)]
    .filter((m) => m.index === 0 || line[m.index - 1] === ",")
    .map((m) => (m[1] !== undefined ? m[1].replace(/""/g, '"') : m[2]));

test("GroupSim builder's JavaScript scorer matches the CLI", () => {
  const cases = JSON.parse(read("groupsim/cases.json"));
  const builderCases = Object.entries(cases).filter(([, c]) => c.builder);
  assert.ok(builderCases.length >= 7);
  for (const [name, c] of builderCases) {
    const { headers, seqs } = parseFastaText(read(`groupsim/${c.alignment ?? "cbm9.fasta"}`));
    const delimiter = c.groups.endsWith(".tsv") ? "\t" : ",";
    const table = read(`groupsim/${c.groups}`).trim().split(/\r?\n/).map((l) => l.split(delimiter));
    const groupIndices = table[0].map((_, g) =>
      table.slice(1).map((r) => r[g]).filter(Boolean).map((m) => headers.indexOf(m)));

    // As setReference() in the page.
    const ref = seqs[c.ref_seq_name === null ? 0 : headers.indexOf(c.ref_seq_name)];
    const refMap = {};
    let resNum = 0;
    for (let col = 0; col < ref.length; col++) if (ref[col] !== "-") refMap[col] = ++resNum;

    const rows = scoreGroupSim(seqs, groupIndices, refMap, {
      method: c.method,
      normalize: c.normalize,
      columnGapCutoff: c.column_gap_cutoff,
      groupGapCutoff: c.group_gap_cutoff,
      consWinLen: c.cons_win_len,
      lambda: c.lamb,
    });

    const [head, ...lines] = read(`groupsim/case_${name}_1d.csv`).trim().split(/\r?\n/);
    const groupCols = head.split(",").slice(5);
    assert.equal(rows.length, lines.length, `${name}: row count`);
    lines.forEach((line, k) => {
      const f = csvFields(line);
      const got = rows[k];
      const label = `${name} rank ${f[0]}`;
      assert.deepEqual(
        [got.rank, got.msa_index, got.ref_index, got.score],
        [Number(f[0]), Number(f[1]), Number(f[2]), Number(f[4])], label);
      groupCols.forEach((_, g) => assert.deepEqual(got.counts[g], JSON.parse(f[5 + g]), `${label} counts`));
    });
  }
});

test("GroupSim builder's group filter parses precedence, parentheses and errors", () => {
  const source = builderTemplate.match(/\/\/ <group-filter>([\s\S]*?)\/\/ <\/group-filter>/)[1];
  const parseFilter = new Function(`${source}\nreturn parseFilter;`)();
  // A sequence is the set of residues it has, e.g. "A1 D3".
  const matches = (filter, residues) => {
    const have = new Set(residues.split(" ").filter(Boolean));
    const parsed = parseFilter(filter);
    assert.equal(parsed.error, undefined, `${filter}: ${parsed.error}`);
    return parsed.fn((aa, pos) => have.has(`${aa}${pos}`));
  };
  const cases = [
    // filter, residues, expected
    ["A1", "A1", true],
    ["a1", "A1", true],
    ["A1 & C2", "A1", false],
    ["A1&C2", "A1 C2", true], // no spaces
    ["A1|C2", "C2", true],
    ["A1 | C2 & D3", "A1", true], // & binds tighter than |
    ["A1 | C2 & D3", "C2", false],
    ["(A1 | C2) & D3", "A1", false],
    ["(A1 | C2) & D3", "C2 D3", true],
    ["!A1 & C2", "C2", true], // ! binds tightest
    ["!(A1 & C2)", "C2", true],
    ["!(A1 | C2)", "C2", false],
    ["!!A1", "A1", true],
    ["((A1 | (C2 & !D3)))", "C2 D3", false],
    ["((A1 | (C2 & !D3)))", "C2", true],
    ["NOT A1 AND (C2 OR D3)", "D3", true],
    ["A1 && C2 || D3", "D3", true],
  ];
  for (const [filter, residues, want] of cases) assert.equal(matches(filter, residues), want, `${filter} on [${residues}]`);
  assert.deepEqual(parseFilter("A1 & (C2 | !A1) & D30").positions, [1, 2, 30]);

  const errors = [
    ["", /empty/],
    ["(A1 | C2", /expected '\)' but found the end/],
    ["A1 | C2)", /'\)' without a matching '\('/],
    ["A1 &", /expected a residue like Y41 but found the end/],
    ["A1 C2", /expected &, \| or the end of the filter but found 'C2'/],
    ["()", /expected a residue like Y41 but found '\)'/],
    ["A1 & alert(1)", /'alert' is not a residue/],
    ["Y41x", /'Y41x' is not a residue/],
  ];
  for (const [filter, re] of errors) assert.match(parseFilter(filter).error ?? "(no error)", re, filter);
});

test("pair tables match the CLI", () => {
  const job = new wasm.CoevoJob(bytes("pairs/input.fasta"));
  const [all, pf, ff] = job.pairTables(0.5, undefined, true);
  assert.deepEqual(sortedRows(all), sortedRows(read("pairs/pairs_pairs_all_nonref.csv")));
  assert.deepEqual(sortedRows(pf), sortedRows(read("pairs/pairs_pairs_position_filtered.csv")));
  assert.deepEqual(sortedRows(ff), sortedRows(read("pairs/pairs_pairs_fully_filtered.csv")));
});

test("lower-case handling matches the CLI", () => {
  // The same alignment as A3M and as A2M must give the same processed alignment.
  const a3m = new wasm.CoevoJob(bytes("alignment/inserts.a3m"), "auto", "inserts.a3m");
  const a2m = new wasm.CoevoJob(bytes("alignment/inserts.a2m"), "auto", "inserts.a2m");
  assert.equal(a3m.processedFasta, read("alignment/expected_inserts_a3m.fasta"));
  assert.equal(a2m.processedFasta, read("alignment/expected_inserts_a2m.fasta"));
  assert.equal(a3m.processedFasta, a2m.processedFasta);
  for (const [job, file] of [[a3m, "a3m"], [a2m, "a2m"]]) {
    const got = JSON.parse(job.alignmentReport);
    const want = JSON.parse(read(`alignment/expected_inserts_${file}.json`));
    for (const k of ["format", "policy", "requested", "n_columns", "removed_chars", "removed_columns", "guessed"])
      assert.deepEqual(got[k], want[k], `${file}: ${k}`);
    // The web app writes this as data/alignment_summary.json; it must be the CLI's file.
    assert.equal(JSON.stringify(got, null, 1), read(`alignment/expected_inserts_${file}.json`), `${file}: alignment_summary.json`);
  }
  // Ambiguous lower case is kept as residues, and says so.
  const plain = new wasm.CoevoJob(bytes("alignment/lowercase.fasta"), "auto", "lowercase.fasta");
  const report = JSON.parse(plain.alignmentReport);
  assert.equal(report.format, "plain");
  assert.ok(report.guessed && report.warnings.length === 1);
  assert.equal(plain.processedFasta, read("alignment/expected_lowercase_fasta.fasta"));
  // Reading an A3M as plain residues cannot work, and is refused.
  assert.throws(() => new wasm.CoevoJob(bytes("alignment/inserts.a3m"), "residue", "inserts.a3m"), /same length/);
});

test("structure distances match the CLI", () => {
  for (const ext of ["pdb", "cif"]) {
    const text = read(`structure/mini.${ext}`);
    assert.equal(wasm.structureDistances(text, `mini.${ext}`, undefined, 0), read(`structure/expected_${ext}_all_sep0.csv`));
    assert.equal(wasm.structureDistances(text, `mini.${ext}`, "A", 2), read(`structure/expected_${ext}_A_sep2.csv`));
  }
  assert.throws(() => wasm.structureDistances(read("structure/mini.pdb"), "mini.pdb", "Z", 0), /Chain 'Z' not found/);
});

test("coevolution fit exposes contacts and couplings", () => {
  const job = new wasm.CoevoJob(bytes("groupsim/cbm9.fasta"));
  job.configure(undefined, 0.5, 0.9, true, 0.01, 0.01, 20, 1.0, 0, 1800);
  assert.equal(job.fit(() => true), true);
  const csv = job.contactsCsv();
  assert.match(csv, /^msa_i,msa_j,zscore,ref_i,ref_j\n/);
  const positions = JSON.parse(job.couplingPositionsJson());
  assert.equal(positions[0].refPos, 1);
  const row = job.couplingRow(0, 0);
  assert.equal(row.length, positions.length * 20);
  const full = JSON.parse(job.couplingsJson());
  assert.equal(full.scores.length, positions.length);
  assert.ok(Math.abs(full.scores[0][0][5][3] - row[5 * 20 + 3]) <= 0.0005 + 1e-9);
});

// Without the reference filter, every modeled column is exported, reference-gap
// columns included, with refPos null there (docs/cli-quirks.md C13).
test("couplings cover every modeled column without the reference filter", () => {
  const job = new wasm.CoevoJob(bytes("groupsim/cbm9.fasta"));
  job.configure(undefined, 0.5, 0.9, false, 0.01, 0.01, 2, 1.0, 0, 1800);
  assert.equal(job.fit(() => true), true);
  const positions = JSON.parse(job.couplingPositionsJson());
  assert.equal(positions.length, job.modeledColumns);
  const gaps = positions.filter((p) => p.refPos === null);
  assert.ok(gaps.length > 0, "the reference has no gap among the modeled columns");
  assert.ok(gaps.every((p) => p.refAA === "-"));
  assert.ok(positions.filter((p) => p.refPos !== null).every((p) => p.refPos >= 1 && p.refAA !== "-"));
  // A reference-gap column carries real couplings, not a hole.
  const x = positions.findIndex((p) => p.refPos === null);
  const row = job.couplingRow(x, 0);
  assert.equal(row.length, positions.length * 20);
  assert.ok(row.some(Number.isFinite));
});
