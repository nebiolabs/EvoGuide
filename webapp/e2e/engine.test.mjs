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
    for (const k of ["format", "policy", "n_columns", "removed_chars", "removed_columns", "guessed"])
      assert.deepEqual(got[k], want[k], `${file}: ${k}`);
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
