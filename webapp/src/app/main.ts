import blatExampleUrl from "../../../examples/alignments/coevo/BLAT_ECOLX_aln.fasta?url";
import cbm9ExampleUrl from "../../../examples/alignments/groupsim/cbm9.ali?url";
import { CancelledError, EngineClient } from "../engine/client";
import type {
  AlignmentReport,
  Backend,
  CoevoOptions,
  GroupSimOptions,
  Prepared,
  WorkerMessage,
} from "../engine/protocol";
import type { Report, ZipOptions } from "../reports/bundle";
import { type CouplingEmbed, DEFAULT_TOP_K } from "../reports/couplings";
import { depthBadge, depthWarning, initDepthTooltips } from "./depth";
import { initTips } from "./tips";
import { readXlsxRows, rowsToTsv } from "./xlsx";

const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;
const num = (id: string) => Number($<HTMLInputElement>(id).value);
const checked = (id: string) => $<HTMLInputElement>(id).checked;
const engine = new EngineClient();
const encoder = new TextEncoder();
const fmtBytes = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.max(1, Math.round(b / 1e6))} MB`);
const fmtTime = (s: number) => (s < 90 ? `${Math.max(1, Math.round(s))} s` : s < 5400 ? `${Math.round(s / 60)} min` : `${(s / 3600).toFixed(1)} h`);
const WASM_LIMIT = 3.8e9; // 4 GiB address space minus headroom

// ------------------------------------------------------------- environment --

let gpuName: string | null = null;
let threads = navigator.hardwareConcurrency || 4;

async function describeEnvironment() {
  const parts: string[] = [];
  const isolated = self.crossOriginIsolated === true;
  threads = isolated ? navigator.hardwareConcurrency || 4 : 1;
  parts.push(isolated ? `CPU: ${threads} threads` : "CPU: 1 thread (multithreading unavailable)");
  if ("gpu" in navigator && navigator.gpu) {
    try {
      const adapter = await navigator.gpu.requestAdapter({ powerPreference: "high-performance" });
      if (adapter) {
        const info = adapter.info;
        gpuName = [info?.vendor, info?.architecture, info?.description].filter(Boolean).join(" ") || "available";
        parts.push(`GPU: ${gpuName}`);
      } else parts.push("GPU: no WebGPU adapter");
    } catch {
      parts.push("GPU: unavailable");
    }
  } else parts.push("GPU: WebGPU not supported (CPU only)");
  $("environment").textContent = parts.join(" · ");
  if (!gpuName) {
    $<HTMLSelectElement>("backend").value = "cpu";
    ($<HTMLSelectElement>("backend").querySelector('option[value="gpu"]') as HTMLOptionElement).disabled = true;
  }
}

// ---------------------------------------------------------------- tool tabs --

for (const tab of document.querySelectorAll<HTMLButtonElement>(".tool-tab")) {
  tab.addEventListener("click", () => {
    for (const t of document.querySelectorAll<HTMLButtonElement>(".tool-tab")) {
      const on = t === tab;
      t.classList.toggle("active", on);
      t.setAttribute("aria-selected", String(on));
      $(`tool-${t.dataset.tool}`).hidden = !on;
    }
  });
}

// ------------------------------------------------------------- file inputs --

function onFile(inputId: string, handler: (file: File) => void) {
  const input = $<HTMLInputElement>(inputId);
  input.addEventListener("change", () => {
    const f = input.files?.[0];
    if (f) handler(f);
  });
  const picker = document.querySelector<HTMLElement>(`[data-drop="${inputId}"]`);
  if (!picker) return;
  for (const ev of ["dragenter", "dragover"]) picker.addEventListener(ev, (e) => (e.preventDefault(), picker.classList.add("dragover")));
  for (const ev of ["dragleave", "drop"]) picker.addEventListener(ev, (e) => (e.preventDefault(), picker.classList.remove("dragover")));
  picker.addEventListener("drop", (e) => {
    const f = (e as DragEvent).dataTransfer?.files?.[0];
    if (f) handler(f);
  });
}

function setStatus(prefix: "coevo" | "gs", message: string, fraction: number | null = null, error = false) {
  const el = $(`${prefix}-status`);
  el.textContent = message;
  el.classList.toggle("error", error);
  if (fraction !== null) $(`${prefix}-progress`).style.width = `${Math.max(0, Math.min(1, fraction)) * 100}%`;
}

function fillReferences(selectId: string, headers: string[]) {
  const sel = $<HTMLSelectElement>(selectId);
  sel.replaceChildren(
    ...headers.map((h, i) => {
      const o = document.createElement("option");
      o.value = h;
      o.textContent = i === 0 ? `${h} (first sequence)` : h;
      return o;
    }),
  );
  sel.disabled = headers.length === 0;
}

// ------------------------------------------------------------ coevolution --

const coevo = {
  text: "",
  name: "",
  headers: [] as string[],
  structure: null as { text: string; name: string } | null,
  prepared: null as Prepared | null,
};

/** Show what the parser did with lower-case letters, and any warning. */
function showAlignmentNote(id: string, report: AlignmentReport) {
  const el = $(id);
  const lines: string[] = [];
  if (report.format === "a3m" || report.format === "a2m")
    lines.push(`Read as ${report.format.toUpperCase()} (${report.reason}): removed ${report.removed_chars.toLocaleString()} insertion characters${report.removed_columns ? ` in ${report.removed_columns.toLocaleString()} columns` : ""}.`);
  else if (report.lowercase_chars)
    lines.push(`Treated ${report.lowercase_chars.toLocaleString()} lower-case letters as residues.`);
  const ns = Object.entries(report.nonstandard);
  if (ns.length) {
    const total = ns.reduce((t, [, n]) => t + n, 0);
    lines.push(`${total.toLocaleString()} non-standard character(s) treated as gaps (${ns.slice(0, 5).map(([c, n]) => `${c}: ${n.toLocaleString()}`).join(", ")}).`);
  }
  lines.push(...report.warnings);
  el.innerHTML = lines.join(" ");
  el.classList.toggle("warn", report.guessed || report.warnings.length > 0);
  el.hidden = lines.length === 0;
}

function coevoOptions(): CoevoOptions {
  const sel = $<HTMLSelectElement>("coevo-ref");
  const o: CoevoOptions = {
    reference: sel.selectedIndex > 0 ? sel.value : null,
    gapCutoff: num("gap-cutoff"),
    effCutoff: num("eff-cutoff"),
    lamV: num("lam-v"),
    lamW: num("lam-w"),
    iterations: Math.round(num("iterations")),
    learningRate: num("learning-rate"),
    minSep: Math.round(num("min-sep")),
    filterOnRef: checked("filter-on-ref"),
    generatePairwise: checked("generate-pairwise"),
    maxColumns: 1800,
    lowercase: $<HTMLSelectElement>("coevo-lowercase").value as CoevoOptions["lowercase"],
  };
  const bad =
    !(o.gapCutoff > 0 && o.gapCutoff <= 0.9) ? "Gap cutoff must be greater than 0 and at most 0.9 (the CLI maximum)." :
    !(o.effCutoff > 0 && o.effCutoff <= 1) ? "Sequence identity must be between 0 and 1." :
    !(o.iterations >= 1) ? "Iterations must be at least 1." :
    !(o.learningRate > 0) ? "Learning rate must be positive." :
    !(o.lamV >= 0 && o.lamW >= 0) ? "Regularization must be non-negative." :
    !(o.minSep >= 0) ? "Minimum separation must be non-negative." : null;
  if (bad) throw new Error(bad);
  return o;
}

async function loadCoevoText(text: string, name: string) {
  coevo.text = text;
  coevo.name = name;
  coevo.prepared = null;
  $("coevo-file").textContent = `${name} · ${fmtBytes(text.length)}`;
  $<HTMLButtonElement>("coevo-run").disabled = true;
  setStatus("coevo", "Reading alignment…", 0);
  try {
    const m = await engine.request<Extract<WorkerMessage, { type: "inspected" }>>({
      type: "inspect",
      fasta: encoder.encode(text).buffer as ArrayBuffer,
      name,
      lowercase: $<HTMLSelectElement>("coevo-lowercase").value as CoevoOptions["lowercase"],
    });
    coevo.headers = m.headers;
    fillReferences("coevo-ref", m.headers);
    $("coevo-info").textContent = `${m.n.toLocaleString()} sequences · ${m.ncol.toLocaleString()} aligned columns`;
    showAlignmentNote("coevo-alignment-note", m.alignment);
    $("coevo-engine").innerHTML = `<span aria-hidden="true">◉</span> ${m.engine.replace("CPU · ", "")}`;
    await preflight();
  } catch (error) {
    setStatus("coevo", (error as Error).message, 0, true);
  }
}

initDepthTooltips();
initTips();
$("app-version").textContent = __EVOGUIDE_VERSION__;

let preflightTimer = 0;
async function preflight() {
  if (!coevo.text) return;
  let o: CoevoOptions;
  try {
    o = coevoOptions();
  } catch (error) {
    setStatus("coevo", (error as Error).message, 0, true);
    $<HTMLButtonElement>("coevo-run").disabled = true;
    return;
  }
  const box = $("coevo-preflight");
  try {
    const m = await engine.request<Extract<WorkerMessage, { type: "prepared" }>>({
      type: "coevo-prepare",
      fasta: encoder.encode(coevo.text).buffer as ArrayBuffer,
      name: coevo.name,
      options: o,
    });
    const p = (coevo.prepared = m.prepared);
    const cpuSeconds = p.estimateMacs / (2.0e9 * threads);
    const warnings: string[] = [];
    if (p.estimateBytes > WASM_LIMIT) warnings.push(`Needs ~${fmtBytes(p.estimateBytes)} on the CPU, above the browser's 4 GB WebAssembly limit — use the GPU, or trim the alignment.`);
    if (p.l > 1000) warnings.push("Above ~1,000 modeled columns runs may be slow or exceed browser memory.");
    const shallow = depthWarning(p.depth);
    if (shallow && p.depth.level === "low") warnings.push(shallow);
    box.innerHTML =
      `<span aria-hidden="true">↗</span><p><strong>${p.l.toLocaleString()} modeled columns</strong> of ${p.ncol.toLocaleString()} · ` +
      `N<sub>eff</sub> ${p.neff.toFixed(1)} · L ${p.depth.reference_length.toLocaleString()} reference residues · ${depthBadge(p.depth)} · memory ~${fmtBytes(p.estimateBytes)} (CPU) / ~${fmtBytes(p.gpuBytes)} (GPU) · ` +
      `CPU estimate ~${fmtTime(cpuSeconds)} for ${o.iterations} iterations${gpuName ? "; a GPU is usually much faster" : ""}.` +
      (warnings.length ? `<br><strong class="warn">${warnings.join(" ")}</strong>` : "") +
      `</p>`;
    box.hidden = false;
    setStatus("coevo", "Ready.", 0);
    $<HTMLButtonElement>("coevo-run").disabled = false;
  } catch (error) {
    box.hidden = true;
    setStatus("coevo", (error as Error).message, 0, true);
    $<HTMLButtonElement>("coevo-run").disabled = true;
  }
}

$("coevo-lowercase").addEventListener("change", () => {
  if (coevo.text) loadCoevoText(coevo.text, coevo.name);
});
onFile("coevo-fasta", async (f) => loadCoevoText(await f.text(), f.name));
$<HTMLTextAreaElement>("coevo-paste").addEventListener("change", (e) => {
  const t = (e.target as HTMLTextAreaElement).value;
  if (t.trim()) loadCoevoText(t, "pasted-alignment.fasta");
});
$("coevo-demo").addEventListener("click", async () => {
  setStatus("coevo", "Loading the beta-lactamase example…", 0);
  const r = await fetch(blatExampleUrl);
  await loadCoevoText(await r.text(), "BLAT_ECOLX_aln.fasta");
});
onFile("coevo-structure", async (f) => {
  coevo.structure = { text: await f.text(), name: f.name };
  $("coevo-structure-name").textContent = `${f.name} · ${fmtBytes(f.size)}`;
});
for (const id of ["coevo-ref", "gap-cutoff", "eff-cutoff", "iterations", "learning-rate", "lam-v", "lam-w", "min-sep", "filter-on-ref"]) {
  $(id).addEventListener("change", () => {
    clearTimeout(preflightTimer);
    preflightTimer = window.setTimeout(preflight, 250);
  });
}

function running(prefix: "coevo" | "gs", on: boolean) {
  $<HTMLButtonElement>(`${prefix}-run`).disabled = on;
  $(`${prefix}-cancel`).hidden = !on;
}

$("coevo-run").addEventListener("click", async () => {
  let options: CoevoOptions;
  try {
    options = coevoOptions();
  } catch (error) {
    return setStatus("coevo", (error as Error).message, 0, true);
  }
  const backend = $<HTMLSelectElement>("backend").value as Backend;
  const chain = $<HTMLInputElement>("coevo-chain").value.trim();
  running("coevo", true);
  setStatus("coevo", "Starting…", 0.01);
  const started = performance.now();
  const uploaded = coevo.text; // kept as data/alignment_original.fasta when insertions are removed
  try {
    const m = await engine.request<Extract<WorkerMessage, { type: "coevo-result" }>>(
      {
        type: "coevo-run",
        fasta: encoder.encode(uploaded).buffer as ArrayBuffer,
        name: coevo.name,
        options,
        backend,
        structure: coevo.structure
          ? { text: coevo.structure.text, name: coevo.structure.name, chain: chain || null, minSep: Math.round(num("coevo-structure-min-sep")) }
          : undefined,
      },
      (msg) => {
        if (msg.type === "status") setStatus("coevo", msg.message, null);
        else if (msg.type === "progress") {
          const eta = (msg.elapsed / msg.iteration) * (msg.iterations - msg.iteration);
          setStatus("coevo", `Iteration ${msg.iteration} / ${msg.iterations} · loss ${msg.loss.toFixed(2)} · ${fmtTime(eta)} left`, 0.05 + 0.9 * (msg.iteration / msg.iterations));
        }
      },
    );
    const r = m.result;
    (window as unknown as { __lastTimings: unknown }).__lastTimings = r.timings;
    setStatus("coevo", `Done in ${fmtTime((performance.now() - started) / 1000)}.`, 1);
    // Report templates (and inlined d3) are loaded on first use.
    const { coevoReport } = await import("../reports/bundle");
    const report = coevoReport(r, r.processedFasta, uploaded, {
      alignmentName: coevo.name,
      structureName: coevo.structure?.name ?? null,
      structureChain: chain || null,
      structureMinSep: Math.round(num("coevo-structure-min-sep")),
      options,
    });
    const summary =
      `${r.prepared.n.toLocaleString()} sequences · ${r.prepared.l} modeled columns · N<sub>eff</sub> ${r.prepared.neff.toFixed(1)} · ` +
      `L ${r.prepared.depth.reference_length.toLocaleString()} reference residues · ${depthBadge(r.prepared.depth)} · ` +
      `${r.contactCount.toLocaleString()} scored pairs · fit ${fmtTime(r.timings.fit)} on ${r.device ?? r.backend}`;
    const shallow = depthWarning(r.prepared.depth);
    showResults("Coevolution reports", summary, shallow ? [shallow, ...r.notes] : r.notes, report, (report as Report & { couplings: { estimatedJsonBytes(): number } }).couplings.estimatedJsonBytes());
  } catch (error) {
    if (error instanceof CancelledError) setStatus("coevo", "Stopped. Your inputs are still loaded.", 0);
    else setStatus("coevo", (error as Error).message, 0, true);
  } finally {
    running("coevo", false);
  }
});
$("coevo-cancel").addEventListener("click", () => engine.cancel());

// ---------------------------------------------------------------- GroupSim --

const gs = { text: "", name: "", headers: [] as string[], groupsFile: null as string | null };

function groupRows(): HTMLElement[] {
  return Array.from($("gs-groups").querySelectorAll<HTMLElement>(".group"));
}

function addGroupRow(name = "", members: string[] = []) {
  const row = document.createElement("div");
  row.className = "group";
  row.innerHTML = `
    <div class="group-head">
      <input class="group-name" type="text" placeholder="Group name" aria-label="Group name">
      <input class="group-match" type="text" placeholder="Add matching…" aria-label="Add headers containing text">
      <button class="group-remove text-button" type="button" aria-label="Remove group">✕</button>
    </div>
    <textarea class="group-members" spellcheck="false" placeholder="One FASTA header per line"></textarea>
    <p class="group-info hint"></p>`;
  (row.querySelector(".group-name") as HTMLInputElement).value = name;
  (row.querySelector(".group-members") as HTMLTextAreaElement).value = members.join("\n");
  row.querySelector(".group-remove")!.addEventListener("click", () => (row.remove(), validateGroups()));
  row.querySelector(".group-members")!.addEventListener("input", validateGroups);
  row.querySelector(".group-name")!.addEventListener("input", validateGroups);
  row.querySelector(".group-match")!.addEventListener("keydown", (e) => {
    const ev = e as KeyboardEvent;
    if (ev.key !== "Enter") return;
    ev.preventDefault();
    const input = ev.target as HTMLInputElement;
    const needle = input.value.trim().toLowerCase();
    if (!needle) return;
    const area = row.querySelector(".group-members") as HTMLTextAreaElement;
    const existing = new Set(area.value.split("\n").map((s) => s.trim()).filter(Boolean));
    for (const h of gs.headers) if (h.toLowerCase().includes(needle)) existing.add(h);
    area.value = Array.from(existing).join("\n");
    input.value = "";
    validateGroups();
  });
  $("gs-groups").append(row);
  validateGroups();
}

function currentGroups(): [string, string[]][] {
  return groupRows().map((row) => [
    (row.querySelector(".group-name") as HTMLInputElement).value.trim(),
    (row.querySelector(".group-members") as HTMLTextAreaElement).value.split(/\r?\n/).map((s) => s.trim()).filter(Boolean),
  ]);
}

function validateGroups(): boolean {
  const known = new Set(gs.headers);
  let ok = gs.text !== "";
  const names = new Set<string>();
  const rows = groupRows();
  rows.forEach((row) => {
    const name = (row.querySelector(".group-name") as HTMLInputElement).value.trim();
    const members = (row.querySelector(".group-members") as HTMLTextAreaElement).value.split(/\r?\n/).map((s) => s.trim()).filter(Boolean);
    const missing = members.filter((m) => !known.has(m));
    const info = row.querySelector(".group-info") as HTMLElement;
    let msg = `${members.length} member${members.length === 1 ? "" : "s"}`;
    let bad = false;
    if (!name) (msg += " · needs a name"), (bad = true);
    else if (names.has(name)) (msg += " · duplicate name"), (bad = true);
    if (members.length === 0) (msg += " · empty"), (bad = true);
    if (gs.headers.length && missing.length) (msg += ` · ${missing.length} not in the alignment (e.g. “${missing[0].slice(0, 40)}”)`), (bad = true);
    names.add(name);
    info.textContent = msg;
    info.classList.toggle("error", bad);
    if (bad) ok = false;
  });
  if (rows.length < 2) ok = false;
  $<HTMLButtonElement>("gs-run").disabled = !ok;
  if (gs.text) setStatus("gs", ok ? "Ready." : rows.length < 2 ? "Define at least two groups." : "Fix the highlighted groups.", 0);
  return ok;
}

async function loadGsText(text: string, name: string) {
  gs.text = text;
  gs.name = name;
  $("gs-file").textContent = `${name} · ${fmtBytes(text.length)}`;
  try {
    const m = await engine.request<Extract<WorkerMessage, { type: "inspected" }>>({
      type: "inspect",
      fasta: encoder.encode(text).buffer as ArrayBuffer,
      name,
      lowercase: $<HTMLSelectElement>("gs-lowercase").value as GroupSimOptions["lowercase"],
    });
    gs.headers = m.headers;
    fillReferences("gs-ref", m.headers);
    $("gs-info").textContent = `${m.n.toLocaleString()} sequences · ${m.ncol.toLocaleString()} aligned columns`;
    showAlignmentNote("gs-alignment-note", m.alignment);
  } catch (error) {
    setStatus("gs", (error as Error).message, 0, true);
  }
  validateGroups();
}

function setGroups(groups: [string, string[]][]) {
  $("gs-groups").replaceChildren();
  for (const [n, m] of groups) addGroupRow(n, m);
  validateGroups();
}

$("gs-lowercase").addEventListener("change", () => {
  if (gs.text) loadGsText(gs.text, gs.name);
});
onFile("gs-fasta", async (f) => loadGsText(await f.text(), f.name));
onFile("gs-groups-file", async (f) => {
  try {
    const lower = f.name.toLowerCase();
    let text: string;
    let delimiter = "\t";
    if (lower.endsWith(".xlsx")) text = rowsToTsv(readXlsxRows(new Uint8Array(await f.arrayBuffer())));
    else if (lower.endsWith(".csv")) (text = await f.text()), (delimiter = ",");
    else if (lower.endsWith(".tsv") || lower.endsWith(".txt")) text = await f.text();
    else throw new Error(`Unsupported file format '${f.name}'. Accepted formats: .xlsx, .csv, .tsv, .txt`);
    const m = await engine.request<Extract<WorkerMessage, { type: "groups" }>>({ type: "parse-groups", text, delimiter });
    setGroups(m.groups);
    gs.groupsFile = f.name;
    $("gs-groups-name").textContent = `${f.name} · ${m.groups.length} groups`;
  } catch (error) {
    setStatus("gs", (error as Error).message, 0, true);
  }
});
$("gs-add-group").addEventListener("click", () => addGroupRow());
$("gs-demo").addEventListener("click", async () => {
  const r = await fetch(cbm9ExampleUrl);
  await loadGsText(await r.text(), "cbm9.ali");
  setGroups([
    ["Sub1", gs.headers.filter((h) => h.includes(" Sub1 "))],
    ["Sub2", gs.headers.filter((h) => h.includes(" Sub2 "))],
  ]);
  gs.groupsFile = null;
  $("gs-groups-name").textContent = "Example groups: CBM9 subfamilies 1 and 2";
});

function gsOptions(): GroupSimOptions {
  const sel = $<HTMLSelectElement>("gs-ref");
  return {
    reference: sel.selectedIndex > 0 ? sel.value : null,
    method: $<HTMLSelectElement>("gs-method").value as GroupSimOptions["method"],
    matrix: $<HTMLSelectElement>("gs-matrix").value as GroupSimOptions["matrix"],
    groupGapCutoff: num("gs-group-gap"),
    columnGapCutoff: num("gs-column-gap"),
    consWinLen: Math.max(0, Math.round(num("gs-window"))),
    lamb: num("gs-lamb"),
    normalize: checked("gs-normalize"),
    refPositionsOnly: checked("gs-ref-only"),
    includeGaps: checked("gs-include-gaps"),
    skip2d: checked("gs-skip-2d"),
    lowercase: $<HTMLSelectElement>("gs-lowercase").value as GroupSimOptions["lowercase"],
  };
}

$("gs-run").addEventListener("click", async () => {
  if (!validateGroups()) return;
  running("gs", true);
  setStatus("gs", "Starting…", 0.05);
  const started = performance.now();
  const uploaded = gs.text;
  const groups = currentGroups();
  const options = gsOptions();
  try {
    const m = await engine.request<Extract<WorkerMessage, { type: "groupsim-result" }>>(
      { type: "groupsim-run", fasta: encoder.encode(uploaded).buffer as ArrayBuffer, name: gs.name, groups, options },
      (msg) => {
        if (msg.type === "status") setStatus("gs", msg.message, 0.5);
      },
    );
    const r = m.result;
    setStatus("gs", `Done in ${fmtTime((performance.now() - started) / 1000)}.`, 1);
    const summary =
      `${r.groupNames.length} groups (${r.groupNames.join(", ")}) · ${r.rows1d.toLocaleString()} scored positions` +
      (r.rows2d !== undefined ? ` · ${r.rows2d.toLocaleString()} scored position pairs` : "");
    const { groupsimReport } = await import("../reports/bundle");
    const report = groupsimReport(r, r.processedFasta, uploaded, { alignmentName: gs.name, groupsFile: gs.groupsFile, groups, options });
    showResults("GroupSim reports", summary, [], report, null);
  } catch (error) {
    if (error instanceof CancelledError) setStatus("gs", "Stopped.", 0);
    else setStatus("gs", (error as Error).message, 0, true);
  } finally {
    running("gs", false);
  }
});
$("gs-cancel").addEventListener("click", () => engine.cancel());

// ----------------------------------------------------------------- results --

let liveUrls: string[] = [];

function download(name: string, blob: Blob) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 60_000);
}

function showResults(title: string, summaryHtml: string, notes: string[], report: Report, couplingBytes: number | null) {
  for (const u of liveUrls) URL.revokeObjectURL(u);
  liveUrls = [];
  $("results-title").textContent = title;
  $("results-summary").innerHTML = summaryHtml;
  $("results-notes").replaceChildren(...notes.map((n) => Object.assign(document.createElement("li"), { textContent: n })));

  const tabs = $("report-tabs");
  const frames = $("report-frames");
  tabs.replaceChildren();
  frames.replaceChildren();
  report.pages.forEach((page, i) => {
    const btn = document.createElement("button");
    btn.className = "report-tab";
    btn.textContent = page.label;
    btn.setAttribute("role", "tab");
    const holder = document.createElement("div");
    holder.className = "report-frame";
    holder.hidden = true;
    const activate = () => {
      for (const b of tabs.children) b.classList.toggle("active", b === btn);
      for (const f of frames.children) (f as HTMLElement).hidden = f !== holder;
      if (!holder.firstChild) {
        const url = URL.createObjectURL(new Blob([page.html()], { type: "text/html" }));
        liveUrls.push(url);
        const iframe = document.createElement("iframe");
        iframe.title = page.label;
        iframe.src = url;
        holder.append(iframe);
      }
    };
    btn.addEventListener("click", activate);
    tabs.append(btn);
    frames.append(holder);
    if (i === 0) activate();
  });

  const option = $("couplings-option");
  option.hidden = couplingBytes === null;
  const mode = $<HTMLSelectElement>("couplings-mode");
  const topK = $<HTMLInputElement>("couplings-topk");
  mode.onchange = () => {
    topK.hidden = mode.value !== "topk";
  };
  mode.onchange(new Event("change"));
  if (couplingBytes !== null) $("couplings-size").textContent = `(~${fmtBytes(couplingBytes)})`;
  const zipBtn = $<HTMLButtonElement>("download-zip");
  zipBtn.onclick = async () => {
    const label = zipBtn.innerHTML;
    zipBtn.disabled = true;
    try {
      const options: ZipOptions = {
        couplings: mode.value as CouplingEmbed,
        topK: Math.max(1, Math.floor(Number(topK.value)) || DEFAULT_TOP_K),
        couplingsJson: couplingBytes !== null && checked("couplings-json"),
      };
      const blob = await report.zip(options, (f) => {
        zipBtn.textContent = `Packing… ${Math.round(f * 100)}%`;
      });
      download(title.startsWith("Coevolution") ? "evoguide_coevo_report.zip" : "evoguide_groupsim_report.zip", blob);
    } catch (error) {
      alert(`Could not build the report: ${(error as Error).message}`);
    } finally {
      zipBtn.disabled = false;
      zipBtn.innerHTML = label;
    }
  };
  const list = $("data-files");
  list.replaceChildren(
    ...Array.from(report.data.entries()).map(([name, text]) => {
      const b = document.createElement("button");
      b.type = "button";
      b.className = "file-link";
      b.textContent = `${name} (${fmtBytes(text.length)})`;
      b.addEventListener("click", () => download(name, new Blob([text], { type: name.endsWith(".csv") ? "text/csv" : "text/plain" })));
      return b;
    }),
  );
  $("results").hidden = false;
  $("results").scrollIntoView({ behavior: "smooth", block: "start" });
}

function setMaximized(on: boolean) {
  const results = $("results");
  const btn = $("maximize-results");
  results.classList.toggle("maximized", on);
  document.documentElement.classList.toggle("report-maximized", on);
  btn.setAttribute("aria-pressed", String(on));
  const label = on ? "Restore reports (Esc)" : "Maximize reports (Esc to restore)";
  btn.title = label;
  btn.setAttribute("aria-label", label.replace(/ \(.*\)$/, ""));
  if (!on) results.scrollIntoView({ block: "start" });
}
$("maximize-results").addEventListener("click", () => setMaximized(!$("results").classList.contains("maximized")));
// Esc pressed in this page. Keys pressed inside a report iframe stay with the
// report, whose own dialogs use Esc.
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape" && $("results").classList.contains("maximized")) setMaximized(false);
});

describeEnvironment();
