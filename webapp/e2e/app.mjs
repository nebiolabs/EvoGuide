// End-to-end check of the app in headless Chrome.
// node e2e/app.mjs [--structure file.pdb|none] [--out dir] [--backend cpu|gpu|auto] [--url http://...] [--chrome path] [--chrome-args "..."]
import { mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { basename, join, resolve } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { unzipSync, strFromU8 } from "fflate";
import { chromium } from "playwright-core";

const arg = (name, dflt) => {
  const i = process.argv.indexOf(`--${name}`);
  return i > 0 ? process.argv[i + 1] : dflt;
};
const root = fileURLToPath(new URL("..", import.meta.url));
const out = arg("out", join(root, "e2e-out"));
// The bundled examples, built by examples/rebuild_examples.sh from the same inputs
// as the app's demo buttons: files that do not depend on the GREMLIN backend must
// match them byte for byte.
const examples = join(root, "..", "examples");
const examplePdb = join(examples, "structures", "1XPB.pdb");
const structureArg = arg("structure", examplePdb);
const structure = structureArg === "none" ? null : structureArg;
const sameAsExample = (bytes, path) => strFromU8(bytes) === readFileSync(join(examples, "reports", path), "utf8");
// data/run_parameters.json: the CLI example's record, with the options this test
// sets differently, must equal the app's (same keys, same order, same values).
const sameRunAsExample = (bytes, path, changes) => {
  const example = JSON.parse(readFileSync(join(examples, "reports", path), "utf8"));
  const expected = { ...example, inputs: { ...example.inputs, ...changes.inputs }, parameters: { ...example.parameters, ...changes.parameters } };
  const actual = JSON.parse(strFromU8(bytes));
  const same = JSON.stringify(actual) === JSON.stringify(expected);
  if (!same) console.log("run_parameters.json\n  app:     ", JSON.stringify(actual), "\n  expected:", JSON.stringify(expected));
  return same;
};
mkdirSync(out, { recursive: true });

let server = null;
let base = arg("url");
if (!base) {
  const { createServer } = await import("vite");
  server = await createServer({ root, server: { port: 5198, strictPort: true }, logLevel: "warn" }).then((s) => s.listen());
  base = "http://localhost:5198/";
}
const browser = await chromium.launch({
  executablePath: arg("chrome", process.env.CHROME ?? "/usr/bin/google-chrome"),
  headless: !process.argv.includes("--headed"),
  args: arg("chrome-args", "--enable-unsafe-webgpu --ignore-gpu-blocklist").split(" "),
});
const failures = [];
const check = (ok, what) => {
  console.log(`${ok ? "✔" : "✘"} ${what}`);
  if (!ok) failures.push(what);
};

try {
  const context = await browser.newContext({ acceptDownloads: true });
  const page = await context.newPage();
  const errors = [];
  page.on("pageerror", (e) => errors.push(`pageerror: ${e.message}`));
  page.on("console", (m) => { if (m.type() === "error" && !/Failed to load resource/.test(m.text())) errors.push(`console: ${m.text()}`); });
  context.on("response", (r) => { if (r.status() >= 400 && !r.url().endsWith("/favicon.ico")) errors.push(`HTTP ${r.status()}: ${r.url()}`); });
  await page.goto(base + (arg("query") ?? ""));
  await page.waitForFunction(() => !document.getElementById("environment").textContent.startsWith("Checking"));
  console.log(await page.textContent("#environment"));

  // ------------------------------------------------------------- coevolution
  check((await page.isVisible("#tool-coevo")) && !(await page.isVisible("#tool-groupsim")), "tool tabs: Coevolution form shown alone at start");
  const { version } = JSON.parse(readFileSync(join(root, "package.json"), "utf8"));
  check((await page.textContent("#app-version")) === version, `footer shows EvoGuide ${version}`);
  await page.click("#coevo-demo");
  await page.waitForFunction(() => document.getElementById("coevo-status").textContent === "Ready.", null, { timeout: 120_000, polling: 500 });
  const preflight = (await page.textContent("#coevo-preflight")).trim();
  console.log("preflight:", preflight);
  // The beta-lactamase demo is a curated set with no non-standard characters;
  // what it does show is a real alignment depth, so check the badge.
  check(/moderate/.test(preflight), `alignment depth badge reports the demo's depth: ${preflight}`);

  // Non-standard characters: the demo no longer carries any, so paste a small
  // alignment with an X and check the note still reports it.
  await page.$eval("#coevo-paste", (el, text) => {
    el.closest("details")?.setAttribute("open", "");   // the paste box starts collapsed
    el.value = text;
    el.dispatchEvent(new Event("change", { bubbles: true }));
  }, ">q\nMKVLAX\n>h1\nMKVLAT\n>h2\nMK-LAT\n");
  await page.waitForFunction(() => /non-standard/.test(document.getElementById("coevo-alignment-note").textContent), null, { timeout: 30_000, polling: 200 });
  check(/non-standard/.test(await page.textContent("#coevo-alignment-note")), "alignment note reports non-standard characters");

  // Lower-case handling: paste an A3M-style alignment (ragged, lower-case
  // insertions) and check it is detected, then that the override is obeyed.
  const a3m = ">q\nMKVLAT\n>h1\nMKqwVLAT\n>h2\nMK-LAT\n";
  await page.$eval("#coevo-paste", (el, text) => {
    el.closest("details")?.setAttribute("open", "");   // the paste box starts collapsed
    el.value = text;
    el.dispatchEvent(new Event("change", { bubbles: true }));
  }, a3m);
  await page.waitForFunction(() => /A3M|lower-case/.test(document.getElementById("coevo-alignment-note").textContent), null, { timeout: 30_000, polling: 200 });
  check(/A3M/.test(await page.textContent("#coevo-alignment-note")), `A3M detected: ${(await page.textContent("#coevo-alignment-note")).trim()}`);
  check(/6 aligned columns/.test(await page.textContent("#coevo-info")), `insertions removed: ${(await page.textContent("#coevo-info")).trim()}`);
  await page.selectOption("#coevo-lowercase", "residue");
  await page.waitForFunction(() => document.getElementById("coevo-status").classList.contains("error"), null, { timeout: 30_000, polling: 200 });
  check(/same length/.test(await page.textContent("#coevo-status")), "reading A3M as residues is refused with a clear message");
  await page.selectOption("#coevo-lowercase", "auto");

  // Back to the demo alignment for the rest of the run.
  await page.click("#coevo-demo");
  await page.waitForFunction(() => document.getElementById("coevo-status").textContent === "Ready.", null, { timeout: 120_000, polling: 500 });
  await page.check("#generate-pairwise");
  if (structure) {
    await page.setInputFiles("#coevo-structure", structure);
    await page.waitForFunction(() => document.getElementById("coevo-structure-name").textContent !== "No structure");
  }
  await page.selectOption("#backend", arg("backend", "cpu"));
  await page.click("#coevo-run");
  await page.waitForFunction(() => !document.getElementById("results").hidden || document.getElementById("coevo-status").classList.contains("error"), null, { timeout: 600_000, polling: 500 });
  check(!(await page.$eval("#coevo-status", (e) => e.classList.contains("error"))), `coevolution run: ${await page.textContent("#coevo-status")}`);
  console.log("summary:", await page.textContent("#results-summary"));
  console.log("timings:", JSON.stringify(await page.evaluate(() => window.__lastTimings)));
  const notes = await page.textContent("#results-notes");
  if (notes) console.log("notes:", notes);
  const tabs = await page.$$eval(".report-tab", (b) => b.map((x) => x.textContent));
  check(JSON.stringify(tabs) === JSON.stringify(["Coevolution", "Network", "Single Site", "Pairs", "GroupSim"]), `coevolution tabs ${tabs.join(", ")}`);

  // Maximize: the panel covers the viewport and the active report fills it;
  // Esc restores it, and the report iframe is not reloaded.
  const checkMaximize = async (tool) => {
    const before = await page.$eval(".report-frame:not([hidden]) iframe", (i) => { i.dataset.mark = "1"; return i.getBoundingClientRect().height; });
    await page.click("#maximize-results");
    await page.waitForTimeout(300);
    const vp = page.viewportSize();
    const box = await page.$eval("#results", (e) => e.getBoundingClientRect().toJSON());
    const ih = await page.$eval(".report-frame:not([hidden]) iframe", (i) => i.getBoundingClientRect().height);
    await page.screenshot({ path: join(out, `${tool}_maximized.png`) });
    check(box.x === 0 && box.y === 0 && box.width === vp.width && box.height === vp.height && ih > vp.height - 200,
      `${tool}: maximized fills the window (panel ${box.width}×${box.height}, report ${Math.round(ih)} px, was ${Math.round(before)} px)`);
    await page.keyboard.press("Escape");
    const restored = await page.$eval("#results", (e) => !e.classList.contains("maximized"));
    const kept = await page.$eval(".report-frame:not([hidden]) iframe", (i) => i.dataset.mark === "1");
    check(restored && kept, `${tool}: Esc restores, report not reloaded`);
  };
  const frameFor = async (label) => {
    await page.click(`.report-tab:text-is("${label}")`);
    const handle = await page.waitForSelector(`.report-frame:not([hidden]) iframe[title="${label}"]`);
    const frame = await handle.contentFrame();
    await frame.waitForLoadState("load");
    await page.waitForTimeout(800);
    return frame;
  };
  let f = await frameFor("Coevolution");
  check((await f.$$eval("#tableContainer tbody tr", (r) => r.length)) > 10, "Coevolution: contacts table rendered");
  await checkMaximize("coevo");
  f = await frameFor("Network");
  const nets = await f.evaluate(() => (typeof datasets !== "undefined" ? datasets.length : -1));
  check(nets === (structure ? 2 : 1), `Network: ${nets} datasets loaded`);
  f = await frameFor("Single Site");
  const gd = await f.evaluate(() => {
    const row = gremlinData.scores[3][gremlinData.alphabet.indexOf("A")];
    return { n: gremlinData.positions.length, row: row.length, cell: row[10].length, v: row[10][2] };
  });
  check(gd.n > 200 && gd.row === gd.n && gd.cell === 20 && Number.isFinite(gd.v), `Single Site: lazy couplings ${JSON.stringify(gd)}`);
  // Two whole rows, to compare with what the downloaded pages decode. The in-app
  // rows are Float32Arrays, so take them back to the 3-decimal values.
  const inAppRows = await f.evaluate(() => [[3, "A"], [100, "W"]].map(([x, aa]) =>
    Array.from(gremlinData.scores[x][gremlinData.alphabet.indexOf(aa)], (r) => Array.from(r, (v) => (Number.isFinite(v) ? Math.round(v * 1000) / 1000 : null)))));
  check((await f.$$eval("#resultsTable tbody tr, table tbody tr", (r) => r.length)) > 10, "Single Site: site table rendered");
  f = await frameFor("Pairs");
  check((await f.evaluate(() => appState.csvData.none.length)) > 1000, "Pairs: tables loaded");
  f = await frameFor("GroupSim");
  await f.fill("#groupFilterInput", "F149");
  await f.evaluate(() => addGroup());
  check((await f.evaluate(() => groups.length)) === 1, "GroupSim builder: group added (template fix)");
  await f.fill("#groupFilterInput", "!F149");
  await f.evaluate(() => addGroup());
  // Settings: 0 is honoured (it used to fall back to the default), out-of-range is refused.
  const gs = await f.evaluate(() => {
    const lam = document.getElementById("settingLambda");
    const scores = () => computeGroupSim().data.map((r) => `${r.msa_index}:${r.score}`).join();
    lam.value = "";
    const byDefault = scores();
    lam.value = "0.7";
    const explicit = scores();
    lam.value = "0";
    const zero = scores();
    lam.value = "2";
    let refused = false;
    try { computeGroupSim(); } catch { refused = true; }
    lam.value = "0.7";
    const method = document.getElementById("settingMethod");
    method.value = "original";
    const original = scores();
    method.value = "mod";
    return { rows: byDefault.split(",").length, same: byDefault === explicit, zeroDiffers: zero !== byDefault, refused,
             methodDiffers: original !== byDefault };
  });
  check(gs.rows > 10 && gs.same && gs.zeroDiffers && gs.refused && gs.methodDiffers, `GroupSim builder: settings ${JSON.stringify(gs)}`);
  // A parenthesised filter that selects the same sequences as the first group (F149);
  // added, sized, then removed again.
  const paren = await f.evaluate(() => {
    const before = groups.length;
    document.getElementById("groupNameInput").value = "paren";
    document.getElementById("groupFilterInput").value = "(F149 | F149) & !(!F149)";
    addGroup();
    const added = groups.length === before + 1 && groups.at(-1).indices.length === groups[0].indices.length;
    if (added) removeGroup(groups.length - 1);
    return added;
  });
  check(paren, "GroupSim builder: parenthesised filter");

  // Downloaded report: the single-site page embeds the packed couplings, decoded in the page.
  const readZip = (path) => unzipSync(new Uint8Array(readFileSync(path)));
  const downloadZip = async (name) => {
    const [dl] = await Promise.all([page.waitForEvent("download", { timeout: 600_000 }), page.click("#download-zip")]);
    await dl.saveAs(join(out, name));
    return readZip(join(out, name));
  };
  const decodedRows = async (files, name) => {
    writeFileSync(join(out, name), files["single_site_dashboard.html"]);
    const p = await context.newPage();
    p.on("pageerror", (e) => errors.push(`${name}: pageerror: ${e.message}`));
    await p.goto(pathToFileURL(join(out, name)).href);
    await p.waitForFunction(() => gremlinData !== null || gremlinDataError !== null, null, { timeout: 60_000 });
    const rows = await p.evaluate(() => [[3, "A"], [100, "W"]].map(([x, aa]) =>
      Array.from(gremlinData.scores[x][gremlinData.alphabet.indexOf(aa)], (r) => Array.from(r, (v) => (Number.isFinite(v) ? v : null)))));
    // Pick a position and click its reference residue, so the page builds its
    // partner table from the decoded data.
    await p.evaluate(() => displayFrequencies(gremlinData.positions[3].msaPos));
    await p.click(".freq-bar.wildtype-row");
    await p.waitForSelector("#CovarianceDisplay .covariance-table", { timeout: 30_000 });
    const tableRows = await p.$$eval("#CovarianceDisplay .covariance-table tbody tr", (r) => r.length);
    const note = await p.textContent("#CovarianceDisplay");
    await p.close();
    return { rows, tableRows, note };
  };

  await page.selectOption("#couplings-mode", "full");
  await page.check("#couplings-json");
  const files = await downloadZip("coevo_report.zip");
  const names = Object.keys(files).sort();
  console.log("coevo zip:", names.join(", "));
  for (const n of ["navigation.html", "coevo_dashboard.html", "network.html", "single_site_dashboard.html", "pairs_dashboard.html", "groupsim_builder.html", "data/alignment.fasta", "data/alignment_summary.json", "data/coevolution_contacts.csv", "data/gremlin_couplings.npz", "data/gremlin_couplings.json", "data/pairs_pairs_all_nonref.csv"]) {
    check(n in files, `zip contains ${n}`);
  }
  for (const [n, data] of Object.entries(files)) if (n.startsWith("data/")) writeFileSync(join(out, `coevo_${n.slice(5)}`), data);
  check(sameAsExample(files["data/alignment_summary.json"], "coevo_1XPB_eff09/data/alignment_summary.json"), "data/alignment_summary.json matches the CLI's byte for byte");
  check(!("data/alignment_original.fasta" in files), "plain FASTA: no data/alignment_original.fasta, like the CLI");
  check(
    "data/run_parameters.json" in files &&
      sameRunAsExample(files["data/run_parameters.json"], "coevo_1XPB_eff09/data/run_parameters.json", {
        inputs: { structure: structure ? basename(structure) : null },
        parameters: { generate_pairwise: true, couplings_json: true, couplings: "full" },
      }),
    "data/run_parameters.json records the run like the CLI",
  );
  check(strFromU8(files["navigation.html"]).includes("(web app)</span>"), "navigation page names the EvoGuide version");
  if (structure && resolve(structure) === examplePdb)
    check(sameAsExample(files["data/structure_distances.csv"], "coevo_1XPB_eff09/data/structure_distances.csv"), "data/structure_distances.csv matches the CLI's byte for byte");
  const single = strFromU8(files["single_site_dashboard.html"]);
  check(single.includes('const PRELOADED_GREMLIN_COUPLINGS = {"format":"evoguide-couplings/1","encoding":"full"'), "zip single-site page embeds packed couplings like the CLI");
  const embedMb = files["single_site_dashboard.html"].length / 1e6;
  const jsonMb = files["data/gremlin_couplings.json"].length / 1e6;
  check(files["single_site_dashboard.html"].length < files["data/gremlin_couplings.json"].length / 4,
    `zip single-site page is far smaller than the raw JSON it replaces (${embedMb.toFixed(1)} MB vs ${jsonMb.toFixed(0)} MB)`);
  const fullPage = await decodedRows(files, "single_site_full.html");
  check(JSON.stringify(fullPage.rows) === JSON.stringify(inAppRows), "zip single-site page (full) decodes the same rows as the in-app view");
  check(fullPage.tableRows > 0, `zip single-site page (full) lists partners (${fullPage.tableRows} rows)`);
  const json = JSON.parse(strFromU8(files["data/gremlin_couplings.json"]));
  check(JSON.stringify(json.scores[3][json.alphabet.indexOf("A")]) === JSON.stringify(inAppRows[0]), "data/gremlin_couplings.json matches the in-app row");

  // .npz: NumPy arrays of the full float32 tensor and its metadata.
  const npz = unzipSync(files["data/gremlin_couplings.npz"]);
  check(["scores", "msa_pos", "ref_pos", "ref_aa", "alphabet", "min_sep", "mean", "std"].every((k) => `${k}.npy` in npz), `npz arrays: ${Object.keys(npz).join(", ")}`);
  const npy = npz["scores.npy"];
  const headerLen = npy[8] | (npy[9] << 8);
  const header = strFromU8(npy.subarray(10, 10 + headerLen));
  const n = json.positions.length;
  check(header.includes(`'shape': (${n}, 20, ${n}, 20)`) && (10 + headerLen) % 64 === 0 && npy.length === 10 + headerLen + n * 400 * n * 4, `npz scores.npy header: ${header.trim()}`);
  const scores = new Float32Array(npy.slice(10 + headerLen).buffer);
  const a = json.alphabet.indexOf("A");
  const npzRow = Array.from({ length: n }, (_, y) => Array.from({ length: 20 }, (_, b) => {
    const v = scores[((3 * 20 + a) * n + y) * 20 + b];
    return Number.isNaN(v) ? null : Math.round(v * 1000) / 1000;
  }));
  const close = npzRow.every((r, y) => r.every((v, b) => (v === null) === (inAppRows[0][y][b] === null) && (v === null || Math.abs(v - inAppRows[0][y][b]) <= 0.0011)));
  check(close, "npz scores match the in-app row");

  // Top-k: only the k strongest partners of each residue.
  await page.selectOption("#couplings-mode", "topk");
  await page.fill("#couplings-topk", "7");
  await page.uncheck("#couplings-json");
  const topFiles = await downloadZip("coevo_report_topk.zip");
  check(!("data/gremlin_couplings.json" in topFiles) && "data/gremlin_couplings.npz" in topFiles, "top-k zip: npz without JSON");
  const topPage = await decodedRows(topFiles, "single_site_topk.html");
  const expectTop = (row) => {
    const cells = row.flatMap((r, y) => r.map((v, b) => ({ j: y * 20 + b, v }))).filter((c) => c.v !== null);
    cells.sort((p, q) => Math.abs(q.v) - Math.abs(p.v) || p.j - q.j);
    const keep = new Map(cells.slice(0, 7).map((c) => [c.j, c.v]));
    return row.map((r, y) => r.map((_, b) => keep.get(y * 20 + b) ?? null));
  };
  check(JSON.stringify(topPage.rows) === JSON.stringify(inAppRows.map(expectTop)), "zip single-site page (top-k) holds exactly the 7 strongest partners");
  check(/7 strongest partners/.test(topPage.note), "zip single-site page (top-k) says only the strongest partners are kept");

  await page.selectOption("#couplings-mode", "none");
  const noneFiles = await downloadZip("coevo_report_none.zip");
  check(!strFromU8(noneFiles["single_site_dashboard.html"]).includes("const PRELOADED_GREMLIN_COUPLINGS"), "couplings none: single-site page embeds no couplings");

  // A3M input: the zip holds the alignment as analysed, the file as uploaded and the
  // summary, each matching what the CLI wrote for the same file (golden fixtures).
  const alignmentFixtures = join(root, "..", "crates", "evoguide-core", "tests", "fixtures", "alignment");
  const fixtureText = (name) => readFileSync(join(alignmentFixtures, name), "utf8");
  await page.setInputFiles("#coevo-fasta", join(alignmentFixtures, "inserts.a3m"));
  await page.waitForFunction(() => document.getElementById("coevo-status").textContent === "Ready.", null, { timeout: 60_000, polling: 200 });
  await page.click("#coevo-run");
  await page.waitForFunction(() => /^Done in/.test(document.getElementById("coevo-status").textContent) || document.getElementById("coevo-status").classList.contains("error"), null, { timeout: 120_000, polling: 200 });
  check(!(await page.$eval("#coevo-status", (e) => e.classList.contains("error"))), `A3M coevolution run: ${await page.textContent("#coevo-status")}`);
  const a3mFiles = await downloadZip("coevo_report_a3m.zip");
  for (const [zipName, fixture] of [
    ["data/alignment.fasta", "expected_inserts_a3m.fasta"],
    ["data/alignment_original.fasta", "inserts.a3m"],
    ["data/alignment_summary.json", "expected_inserts_a3m.json"],
  ])
    check(zipName in a3mFiles && strFromU8(a3mFiles[zipName]) === fixtureText(fixture), `A3M: ${zipName} matches the CLI's byte for byte`);

  // ---------------------------------------------------------------- GroupSim
  await page.click('.tool-tab[data-tool="groupsim"]');
  check(!(await page.isVisible("#tool-coevo")) && (await page.isVisible("#tool-groupsim")), "tool tabs: GroupSim tab shows only the GroupSim form");
  await page.click("#gs-demo");
  await page.waitForFunction(() => document.getElementById("gs-status").textContent === "Ready.", null, { timeout: 60_000, polling: 500 });
  await page.click("#gs-run");
  await page.waitForFunction(() => document.getElementById("results-title").textContent === "GroupSim reports" || document.getElementById("gs-status").classList.contains("error"), null, { timeout: 300_000, polling: 500 });
  check(!(await page.$eval("#gs-status", (e) => e.classList.contains("error"))), `GroupSim run: ${await page.textContent("#gs-status")}`);
  console.log("summary:", await page.textContent("#results-summary"));
  f = await frameFor("1D Analysis");
  check((await f.evaluate(() => allData.length)) > 100, "GroupSim 1D page rendered");
  check(!(await page.isVisible("#couplings-option")), "GroupSim results: coupling-scores option hidden");
  f = await frameFor("2D Analysis");
  check((await f.evaluate(() => allData.length)) > 1000, "GroupSim 2D page rendered");
  await checkMaximize("groupsim");
  const [dl2] = await Promise.all([page.waitForEvent("download"), page.click("#download-zip")]);
  const zip2 = join(out, "groupsim_report.zip");
  await dl2.saveAs(zip2);
  const files2 = readZip(zip2);
  console.log("groupsim zip:", Object.keys(files2).sort().join(", "));
  for (const [n, data] of Object.entries(files2)) if (n.startsWith("data/")) writeFileSync(join(out, `groupsim_${n.slice(5)}`), data);
  check("data/alignment_summary.json" in files2 && sameAsExample(files2["data/alignment_summary.json"], "groupsim_cbm9/data/alignment_summary.json"), "GroupSim data/alignment_summary.json matches the CLI's byte for byte");
  check(
    "data/run_parameters.json" in files2 &&
      sameRunAsExample(files2["data/run_parameters.json"], "groupsim_cbm9/data/run_parameters.json", {
        inputs: { groups_file: null },
        parameters: { skip_2d: false },
      }),
    "GroupSim data/run_parameters.json records the run like the CLI",
  );

  check(errors.length === 0, `no page errors${errors.length ? ":\n  " + errors.slice(0, 10).join("\n  ") : ""}`);
} finally {
  await browser.close();
  if (server) await server.close();
}
console.log(failures.length ? `\n${failures.length} check(s) failed` : "\nall checks passed");
process.exit(failures.length ? 1 : 0);
