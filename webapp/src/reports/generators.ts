// TypeScript port of evoguide/coevo/html_generators.py and
// evoguide/groupsim/html_generators.py. The report templates are imported from
// the Python package, so the CLI and the web app share one copy.
//
// Intentional difference (docs/cli-quirks.md, R6): d3 is inlined instead of
// loaded from a CDN. Both escape "<" in injected JSON (R7, `script_json` in
// src/evoguide/_html.py).
import type { AlignmentDepth } from "../engine/protocol";
import coevoTemplate from "../../../src/evoguide/coevo/templates/coevo_template.html?raw";
import groupsimBuilderTemplate from "../../../src/evoguide/coevo/templates/groupsim_builder_template.html?raw";
import networkTemplate from "../../../src/evoguide/coevo/templates/network.html?raw";
import pairTemplate from "../../../src/evoguide/coevo/templates/pair_template.html?raw";
import singleTemplate from "../../../src/evoguide/coevo/templates/single_template.html?raw";
import coevoNavTemplate from "../../../src/evoguide/coevo/templates/navigation_template.html?raw";
import groupsim1dTemplate from "../../../src/evoguide/groupsim/templates/groupsim_1d.html?raw";
import groupsim2dTemplate from "../../../src/evoguide/groupsim/templates/groupsim_2d.html?raw";
import groupsimNavTemplate from "../../../src/evoguide/groupsim/templates/navigation.html?raw";
import popupTemplate from "../../../src/evoguide/groupsim/templates/pair_matrix_popup.html?raw";
// d3 restricts deep imports through its package "exports"; import the file directly.
import d3Source from "../../node_modules/d3-dist/dist/d3.min.js?raw";
import { GENERATED_BY } from "./provenance";

/** JSON for embedding inside a <script> element. */
export function scriptJson(value: unknown): string {
  return JSON.stringify(value)
    .replace(/</g, "\\u003c")
    .replace(/[\u2028\u2029]/g, (c) => (c === "\u2028" ? "\\u2028" : "\\u2029"));
}

/** Text for an HTML element or attribute (Python's html.escape). */
function escapeHtml(text: string): string {
  const map: Record<string, string> = { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#x27;" };
  return text.replace(/[&<>"']/g, (c) => map[c]);
}

function injectBeforeClosingScript(html: string, injection: string): string {
  const marker = "</script>";
  const idx = html.lastIndexOf(marker);
  if (idx === -1) throw new Error("Template does not contain a </script> tag for injection");
  return `${html.slice(0, idx)}${injection}\n${marker}${html.slice(idx + marker.length)}`;
}

/** `_parse_fasta` in html_generators.py. */
export function parseFastaForReport(text: string): { headers: string[]; sequences: string[] } {
  const headers: string[] = [];
  const sequences: string[] = [];
  let current: string[] = [];
  let header: string | null = null;
  for (const raw of text.split(/\r\n|\r|\n/)) {
    const line = raw.trim();
    if (!line) continue;
    if (line.startsWith(">")) {
      if (header !== null) {
        sequences.push(current.join(""));
        current = [];
      }
      header = line.slice(1).trim();
      headers.push(header);
    } else if (header !== null) {
      current.push(line.replaceAll(" ", ""));
    }
  }
  if (header !== null) sequences.push(current.join(""));
  return { headers, sequences };
}

function countCsvRows(csv: string): number {
  // csv.reader row count minus the header (rows here never contain newlines).
  const lines = csv.split(/\r\n|\n/);
  if (lines.length && lines[lines.length - 1] === "") lines.pop();
  return Math.max(lines.length - 1, 0);
}

function inlineD3(html: string): string {
  return html.replace(
    /<script src="https:\/\/cdn\.jsdelivr\.net\/npm\/d3@7\.9\.0\/dist\/d3\.min\.js"><\/script>/,
    () => `<script>/* d3 v7.9.0 (ISC license) */\n${d3Source}</script>`,
  );
}

/** `depth`: the Neff/L record (`data/alignment_depth.json`), shown in a banner. */
export function covarianceDashboard(
  csvText: string,
  fastaContent: string,
  filenames: { csv: string; fasta: string },
  depth: AlignmentDepth | null = null,
): string {
  const info = parseFastaForReport(fastaContent);
  const payload = {
    csvText,
    rowCount: countCsvRows(csvText),
    fasta: {
      name: filenames.fasta || "alignment.fasta",
      headers: info.headers,
      sequences: info.sequences,
      numSequences: info.sequences.length,
      size: new TextEncoder().encode(fastaContent).length,
    },
    csvName: (filenames.csv || "contacts.csv").split("/").pop(),
    filenames,
    depth,
  };
  const injection = `

// ===== PRELOADED COVARIANCE DATA =====
const PRELOADED_COVARIANCE = ${scriptJson(payload)};

document.addEventListener('DOMContentLoaded', function preloadCovarianceDashboard() {
  try {
    const payload = PRELOADED_COVARIANCE;
    window.__COVARIANCE_PAYLOAD__ = payload;

    const uploadSection = document.querySelector('.file-upload-section');
    if (uploadSection) uploadSection.remove();

    const status = document.getElementById('fastaStatus');
    if (status) {
      const seqCount = payload.fasta.numSequences;
      const label = seqCount === 1 ? 'sequence' : 'sequences';
      status.textContent = \`\${seqCount} \${label} preloaded from \${payload.fasta.name}\`;
    }

    if (payload.depth) renderAlignmentDepth(payload.depth);

    const analysisSection = document.getElementById('analysisTypeSection');
    if (analysisSection) analysisSection.style.display = '';

    const analysisSelect = document.getElementById('analysisType');
    if (analysisSelect) analysisSelect.value = 'coevolution';

    const csvText = payload.csvText;
    if (csvText) {
      displayCSV(csvText);
      csvLoaded = true;
    }

    window._currentFasta = {
      name: payload.fasta.name,
      headers: payload.fasta.headers,
      sequences: payload.fasta.sequences,
      size: payload.fasta.size,
      type: 'text/plain'
    };
    fastaLoaded = true;

    const table = document.querySelector('#tableContainer table');
    const firstRow = table && table.tBodies ? table.tBodies[0].querySelector('tr') : null;
    if (firstRow) {
      firstRow.classList.add('row-selected');
      firstRow.setAttribute('aria-selected', 'true');
      firstRow.click();
    } else {
      const matrixContainer = document.getElementById('matrixContainer');
      if (matrixContainer) matrixContainer.style.display = 'none';
      const frequencyContainer = document.getElementById('frequencyContainer');
      if (frequencyContainer) frequencyContainer.style.display = 'none';
    }

    const matrixInfo = document.getElementById('matrixInfo');
    if (matrixInfo && payload.rowCount) {
      const pairsLabel = payload.rowCount === 1 ? 'pair' : 'pairs';
      matrixInfo.insertAdjacentHTML(
        'afterbegin',
        \`<p style="margin-bottom:6px;color:#2c3e50"><strong>\${payload.rowCount}</strong> coevolving \${pairsLabel} preloaded from \${payload.fasta.name} (\${payload.csvName}).</p>\`
      );
    }
  } catch (error) {
    console.error('Failed to initialise preloaded covariance dashboard:', error);
  }
});
`;
  return injectBeforeClosingScript(coevoTemplate, injection);
}

/** Parse a CSV produced by the engine into rows of strings (`read_csv_rows`). */
export function csvRows(csv: string): string[][] {
  const rows: string[][] = [];
  for (const line of csv.split(/\r\n|\n/)) {
    if (!line) continue;
    const row: string[] = [];
    let field = "";
    let quoted = false;
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (quoted) {
        if (c === '"' && line[i + 1] === '"') {
          field += '"';
          i++;
        } else if (c === '"') quoted = false;
        else field += c;
      } else if (c === '"' && field === "") quoted = true;
      else if (c === ",") {
        row.push(field);
        field = "";
      } else field += c;
    }
    row.push(field);
    rows.push(row);
  }
  return rows;
}

export function pairsDashboard(
  tables: { none: string; excludeRef: string; excludeBoth: string },
  fasta: { headers: string[]; sequences: string[] },
  filenames: Record<string, string>,
): string {
  const payload = {
    csv: { none: csvRows(tables.none), excludeRef: csvRows(tables.excludeRef), excludeBoth: csvRows(tables.excludeBoth) },
    fasta,
    filenames,
  };
  const injection = `

// ===== PRELOADED DASHBOARD DATA =====
const PRELOADED_COMMON_PAIRS = ${scriptJson(payload)};

document.addEventListener('DOMContentLoaded', function preloadCommonPairs() {
  try {
    window.__COMMON_PAIRS_PAYLOAD__ = PRELOADED_COMMON_PAIRS;
    const fastaData = PRELOADED_COMMON_PAIRS.fasta;
    const csvData = PRELOADED_COMMON_PAIRS.csv;

    appState.csvData.none = csvData.none;
    appState.csvData.excludeRef = csvData.excludeRef;
    appState.csvData.excludeBoth = csvData.excludeBoth;
    appState.csvLoaded = true;

    appState.fastaData = fastaData;
    appState.fastaLoaded = true;

    const uploadSection = document.querySelector('.file-upload-section');
    if (uploadSection) uploadSection.remove();

    document.querySelectorAll('#fastaStatus, #csvStatus').forEach(el => el.remove());

    const emptyState = document.querySelector('#resultsDisplay .no-data');
    if (emptyState) {
      emptyState.innerHTML = 'Data preloaded from the GREMLIN pipeline. Select a row to explore pair details.';
    }

    const controls = document.getElementById('controlsSection');
    if (controls) controls.style.display = 'flex';

    displayFilteredResults('none');
  } catch (error) {
    console.error('Failed to initialise preloaded pairs dashboard:', error);
  }
});
`;
  return injectBeforeClosingScript(pairTemplate, injection);
}

/**
 * Single-site dashboard. `couplings` is either JSON text of the packed payload
 * (standalone report, as the CLI writes it; `CouplingStore.packFull`/`packTopK`)
 * or a JavaScript expression evaluated inside the page that yields an object
 * shaped like `gremlin_couplings.json` (in-app view, computed lazily). The
 * page's `setGremlinCouplings` accepts either.
 */
export function singleSiteDashboard(
  fastaContent: string,
  fastaName: string,
  couplings?: { json: string } | { expression: string },
): string {
  const payload = { content: fastaContent, filename: fastaName };
  let couplingsBlock = "";
  if (couplings) {
    const source = "json" in couplings ? couplings.json : couplings.expression;
    couplingsBlock = `

// ===== PRELOADED GREMLIN COUPLING DATA =====
const PRELOADED_GREMLIN_COUPLINGS = ${source};

document.addEventListener('DOMContentLoaded', function preloadGremlinCouplings() {
  setGremlinCouplings(PRELOADED_GREMLIN_COUPLINGS);
});
`;
  }
  const injection = `

// ===== PRELOADED SINGLE-SITE DATA =====
const PRELOADED_SINGLE_SITE = ${scriptJson(payload)};

// Provide fallbacks for helpers removed during sanitization
if (typeof setupTooltipPositioning !== 'function') {
  window.setupTooltipPositioning = function() {
    const positionTooltip = (icon, tooltipWidth) => {
      const tooltip = icon.querySelector('.help-tooltip') || icon.querySelector('.title-help-tooltip');
      if (!tooltip) return;

      const rect = icon.getBoundingClientRect();
      let left = rect.left + (rect.width / 2) - (tooltipWidth / 2);
      let top = rect.bottom + 10;

      if (left < 10) left = 10;
      if (left + tooltipWidth > window.innerWidth) {
        left = window.innerWidth - tooltipWidth - 10;
      }
      if (top + 200 > window.innerHeight) {
        top = rect.top - 210;
      }

      tooltip.style.left = \`\${left}px\`;
      tooltip.style.top = \`\${top}px\`;
      tooltip.style.position = 'fixed';
    };

    document.querySelectorAll('.help-icon').forEach(icon => {
      icon.addEventListener('mouseenter', () => positionTooltip(icon, 280));
    });

    const titleIcon = document.querySelector('.title-help-icon');
    if (titleIcon) {
      titleIcon.addEventListener('mouseenter', () => positionTooltip(titleIcon, 320));
    }
  };
}

if (typeof setupControls !== 'function') {
  window.setupControls = function() {
    const sortDropdown = document.getElementById('sortOrder');
    if (sortDropdown) {
      sortDropdown.addEventListener('change', function() {
        displayResults(this.value);
      });
    }

    const includeGappedCheckbox = document.getElementById('includeGapped');
    if (includeGappedCheckbox) {
      includeGappedCheckbox.addEventListener('change', () => {
        const sortValue = document.getElementById('sortOrder')?.value || 'position';
        displayResults(sortValue);
      });
    }

    const showNonGapCheckbox = document.getElementById('showNonGapNonRef');
    if (showNonGapCheckbox) {
      showNonGapCheckbox.addEventListener('change', () => {
        const sortValue = document.getElementById('sortOrder')?.value || 'position';
        displayResults(sortValue);
      });
    }
  };
}

document.addEventListener('DOMContentLoaded', function preloadSingleSite() {
  try {
    const fastaText = PRELOADED_SINGLE_SITE.content;
    const parsed = parseFASTA(fastaText);
    fastaData = parsed;

    const uploadSection = document.querySelector('.file-upload-section');
    if (uploadSection) uploadSection.remove();

    const statusBadge = document.getElementById('fastaStatus');
    if (statusBadge) statusBadge.remove();

    const controls = document.getElementById('controlsSection');
    if (controls) controls.style.display = 'flex';

    setupTooltipPositioning?.();
    setupControls?.();

    analyzeSites();
    displayResults('position');
  } catch (error) {
    console.error('Failed to initialise preloaded single-site dashboard:', error);
  }
});
${couplingsBlock}`;
  return injectBeforeClosingScript(singleTemplate, injection);
}

export function networkDashboard(
  contactsCsv: string | null,
  distancesCsv: string | null,
  filenames: { contacts: string | null; distances: string | null },
): string {
  const payload = { contacts: contactsCsv, distances: distancesCsv, filenames };
  const injection = `

// ===== PRELOADED NETWORK DATA =====
const PRELOADED_NETWORK_DATA = ${scriptJson(payload)};

document.addEventListener('DOMContentLoaded', function preloadNetworkData() {
  try {
    const payload = PRELOADED_NETWORK_DATA;
    window.__NETWORK_PAYLOAD__ = payload;

    let loadedCount = 0;
    let expectedCount = 0;

    // Load contacts CSV if available
    if (payload.contacts) {
      expectedCount++;
      try {
        addDatasetFromCSV(payload.contacts, payload.filenames.contacts || 'contacts.csv');
        loadedCount++;
      } catch (err) {
        console.warn('Error loading preloaded contacts CSV:', err);
      }
    }

    // Load distances CSV if available
    if (payload.distances) {
      expectedCount++;
      try {
        addDatasetFromCSV(payload.distances, payload.filenames.distances || 'distances.csv');
        loadedCount++;
      } catch (err) {
        console.warn('Error loading preloaded distances CSV:', err);
      }
    }

    // Update status
    if (loadedCount === 0) {
      updateStatus('Ready. Add CSV files.');
    } else {
      const filesList = loadedCount === 1 ? '1 file' : \`\${loadedCount} files\`;
      updateStatus(\`Auto-loaded \${filesList}. Click 'Update All' to visualize or load additional CSV files.\`);
    }
  } catch (error) {
    console.error('Failed to initialise preloaded network dashboard:', error);
    updateStatus('Ready. Add CSV files.');
  }
});
`;
  return injectBeforeClosingScript(inlineD3(networkTemplate), injection);
}

export function groupsimBuilderDashboard(fastaContent: string, refName: string | null): string {
  const info = parseFastaForReport(fastaContent);
  if (refName !== null && !info.headers.includes(refName)) {
    throw new Error(`Reference sequence '${refName}' not found in alignment. `);
  }
  return groupsimBuilderTemplate
    .replace("{MSA_HEADERS_JSON}", () => scriptJson(info.headers))
    .replace("{MSA_SEQUENCES_JSON}", () => scriptJson(info.sequences))
    .replace("{REF_NAME_JSON}", () => scriptJson(refName));
}

/** Coevolution navigation shell (tab order as in the CLI). */
export function coevoNavigation(pages: Partial<Record<"covariance" | "network" | "single_site" | "pairs" | "groupsim", string>>): string {
  const order: [string, string | undefined][] = [
    ["Coevolution", pages.covariance],
    ["Network", pages.network],
    ["Single Site", pages.single_site],
    ["Pairs", pages.pairs],
    ["GroupSim", pages.groupsim],
  ];
  const tabs = order.filter((t): t is [string, string] => !!t[1]);
  const buttons = tabs.map(([label], i) => `<button class="tab-button${i === 0 ? " active" : ""}" data-tab="tab${i}">${label}</button>`).join("");
  const contents = tabs
    .map(([, src], i) => `<div id="tab${i}" class="tab-content${i === 0 ? " active" : ""}" data-src="${src}"><iframe${i === 0 ? ` src="${src}"` : ""}></iframe></div>`)
    .join("");
  return coevoNavTemplate
    .replace("{{TAB_BUTTONS}}", () => buttons)
    .replace("{{TAB_CONTENTS}}", () => contents)
    .replaceAll("{{GENERATED_BY}}", () => escapeHtml(GENERATED_BY));
}

/** GroupSim navigation shell: labels from keys ("1d_analysis" -> "1D Analysis"). */
export function groupsimNavigation(pages: [string, string][]): string {
  const title = (s: string) => s.replace(/_/g, " ").replace(/\w\S*/g, (w) => w[0].toUpperCase() + w.slice(1).toLowerCase());
  const buttons = pages.map(([k], i) => `<button class="tab-button${i === 0 ? " active" : ""}" data-tab="tab${i}">${title(k)}</button>`).join("");
  const contents = pages
    .map(([, f], i) => `<div id="tab${i}" class="tab-content${i === 0 ? " active" : ""}" data-src="${f}"><iframe${i === 0 ? ` src="${f}"` : ""}></iframe></div>`)
    .join("");
  return groupsimNavTemplate
    .replace("{TAB_BUTTONS}", () => buttons)
    .replace("{TAB_CONTENTS}", () => contents)
    .replaceAll("{GENERATED_BY}", () => escapeHtml(GENERATED_BY));
}

/**
 * 1D GroupSim dashboard. `downloadUrl` overrides the template's relative
 * `data/groupsim_1d_scores.csv` link (needed when the page is not inside a
 * report folder, e.g. the in-app view).
 */
export function groupsim1dDashboard(recordsJson: string, groupNames: string[], downloadUrl?: string): string {
  let html = groupsim1dTemplate
    .replace("{RESULTS_JSON}", () => recordsJson.replace(/</g, "\\u003c"))
    .replace("{GROUP_NAMES_JSON}", () => scriptJson(groupNames));
  if (downloadUrl) {
    html = html
      .replace('const DATA_DOWNLOAD_PATH = "data/groupsim_1d_scores.csv";', () =>
        `const DATA_DOWNLOAD_PATH = ${scriptJson(downloadUrl)};`)
      .replace("link.download = DATA_DOWNLOAD_PATH.split('/').pop();", () => `link.download = "groupsim_1d_scores.csv";`);
  }
  return html;
}

export function groupsim2dDashboard(csvWithCounts: string, fastaContent: string): string {
  return groupsim2dTemplate
    .replace("const CSV_DATA = null;", () => `const CSV_DATA = ${scriptJson(csvWithCounts)};`)
    .replace("const FASTA_CONTENT = null;", () => `const FASTA_CONTENT = ${scriptJson(fastaContent)};`)
    .replace("const POPUP_TEMPLATE = null;", () => `const POPUP_TEMPLATE = ${scriptJson(popupTemplate)};`);
}
