const fastaInput = document.querySelector("#fasta-text");
const fileInput = document.querySelector("#fasta-file");
const fileName = document.querySelector("#file-name");
const referenceInput = document.querySelector("#reference");
const alignmentInfo = document.querySelector("#alignment-info");
const runButton = document.querySelector("#run-analysis");
const cancelButton = document.querySelector("#cancel-analysis");
const status = document.querySelector("#status");
const progressBar = document.querySelector("#progress-bar");
const loadingOverlay = document.querySelector("#loading-overlay");
const loadingBarFill = document.querySelector("#loading-bar-fill");
const resultsSection = document.querySelector("#results");
const resultsBody = document.querySelector("#results-body");
const resultSummary = document.querySelector("#result-summary");
const resultCount = document.querySelector("#result-count");
let worker = null;
let lastContacts = [];
let currentFileName = "alignment.fasta";

function readHeaders(text) {
  return text.split(/\r?\n/)
    .map((line) => line.trim())
    .filter((line) => line.startsWith(">"))
    .map((line) => line.slice(1).trim())
    .filter(Boolean);
}

function refreshAlignmentInfo() {
  const text = fastaInput.value.trim();
  const headers = readHeaders(text);
  const sequences = [];
  let current = "";
  for (const line of text.split(/\r?\n/)) {
    if (line.trim().startsWith(">")) {
      if (current) sequences.push(current);
      current = "";
    } else {
      current += line.replace(/\s/g, "");
    }
  }
  if (current) sequences.push(current);

  referenceInput.replaceChildren();
  for (const header of headers) {
    const option = document.createElement("option");
    option.value = header;
    option.textContent = header;
    referenceInput.append(option);
  }
  referenceInput.disabled = headers.length === 0;
  if (!headers.length) {
    const option = document.createElement("option");
    option.textContent = "Load an alignment first";
    referenceInput.append(option);
  }

  if (headers.length && sequences.length === headers.length) {
    const widths = new Set(sequences.map((sequence) => sequence.length));
    const width = sequences[0]?.length ?? 0;
    const aligned = widths.size === 1 && width > 0;
    alignmentInfo.textContent = aligned
      ? `${headers.length} sequences · ${width} aligned columns`
      : "Sequences must have equal, non-zero aligned lengths.";
    runButton.disabled = !aligned;
  } else {
    alignmentInfo.textContent = "Protein sequences must have equal aligned lengths. Unrecognized characters are treated as gaps.";
    runButton.disabled = true;
  }
}

function setStatus(message, fraction = null, isError = false) {
  status.textContent = message;
  status.classList.toggle("error", isError);
  if (fraction !== null) {
    progressBar.style.width = `${Math.max(0, Math.min(1, fraction)) * 100}%`;
  }
}

function updateLoadingProgress(loadingFraction) {
  loadingBarFill.style.width = `${Math.max(0, Math.min(1, loadingFraction)) * 100}%`;
}

function showLoadingOverlay(show = true) {
  if (show) {
    loadingOverlay.classList.add("active");
    updateLoadingProgress(0);
  } else {
    loadingOverlay.classList.remove("active");
  }
}

function showResults(result) {
  lastContacts = result.contacts;
  resultsBody.replaceChildren();
  const rows = document.createDocumentFragment();
  result.contacts.slice(0, 100).forEach((contact, index) => {
    const row = document.createElement("tr");
    const values = [
      index + 1,
      contact.msa_i,
      contact.msa_j,
      contact.ref_i,
      contact.ref_j,
      contact.zscore.toFixed(6),
    ];
    values.forEach((value, valueIndex) => {
      const cell = document.createElement("td");
      cell.textContent = value;
      if (valueIndex === 5) cell.className = "numeric";
      row.append(cell);
    });
    rows.append(row);
  });
  resultsBody.append(rows);
  resultSummary.textContent =
    `${result.n_sequences} sequences · ${result.n_columns} modeled columns · ` +
    `Neff ${result.n_eff} · reference ${result.reference}`;
  resultCount.textContent =
    `Showing ${Math.min(result.contacts.length, 100)} of ${result.total_pairs} scored pairs` +
    (result.total_pairs > result.contacts.length ? ` · CSV contains the top ${result.contacts.length}` : "");
  resultsSection.hidden = false;
  resultsSection.scrollIntoView({ behavior: "smooth", block: "start" });
}

function readConfig() {
  const number = (selector) => Number(document.querySelector(selector).value);
  const config = {
    reference: referenceInput.value,
    gap_cutoff: number("#gap-cutoff"),
    eff_cutoff: number("#eff-cutoff"),
    iterations: number("#iterations"),
    learning_rate: number("#learning-rate"),
    lam_v: number("#lam-v"),
    lam_w: number("#lam-w"),
    min_sep: number("#min-sep"),
    filter_on_reference: document.querySelector("#filter-reference").checked,
  };
  if (!config.reference || !Number.isFinite(config.gap_cutoff) ||
      config.gap_cutoff <= 0 || config.gap_cutoff >= 1 ||
      !Number.isFinite(config.eff_cutoff) || config.eff_cutoff <= 0 ||
      config.eff_cutoff > 1 || !Number.isInteger(config.iterations) ||
      config.iterations < 1 || config.iterations > 200 ||
      !Number.isFinite(config.learning_rate) || config.learning_rate <= 0 ||
      config.learning_rate > 2 ||
      !Number.isFinite(config.lam_v) || config.lam_v < 0 ||
      config.lam_v > 1 ||
      !Number.isFinite(config.lam_w) || config.lam_w < 0 ||
      config.lam_w > 1 ||
      !Number.isInteger(config.min_sep) || config.min_sep < 0 ||
      config.min_sep > 500) {
    throw new Error("Check the analysis parameters; one or more values are outside the allowed range.");
  }
  return config;
}

function stopWorker() {
  if (worker) {
    worker.terminate();
    worker = null;
  }
  showLoadingOverlay(false);
  runButton.disabled = fastaInput.value.trim().length === 0;
  cancelButton.hidden = true;
}

fileInput.addEventListener("change", async () => {
  const file = fileInput.files?.[0];
  if (!file) return;
  fastaInput.value = await file.text();
  currentFileName = file.name;
  fileName.textContent = file.name;
  resultsSection.hidden = true;
  refreshAlignmentInfo();
});

fastaInput.addEventListener("input", () => {
  currentFileName = "pasted-alignment.fasta";
  fileName.textContent = "Pasted alignment";
  refreshAlignmentInfo();
});

document.querySelector("#load-demo").addEventListener("click", async () => {
  try {
    const response = await fetch(new URL("./demo.fasta", import.meta.url));
    if (!response.ok) throw new Error(`Could not load the example alignment (${response.status}).`);
    fastaInput.value = await response.text();
    currentFileName = "demo.fasta";
    fileName.textContent = "Built-in miniature example";
    resultsSection.hidden = true;
    refreshAlignmentInfo();
    setStatus("Example loaded. Adjust parameters or run the analysis.", 0);
  } catch (error) {
    setStatus(error.message, 0, true);
  }
});

const filePicker = document.querySelector(".file-picker");
for (const eventName of ["dragenter", "dragover"]) {
  filePicker.addEventListener(eventName, (event) => {
    event.preventDefault();
    filePicker.classList.add("dragover");
  });
}
for (const eventName of ["dragleave", "drop"]) {
  filePicker.addEventListener(eventName, (event) => {
    event.preventDefault();
    filePicker.classList.remove("dragover");
  });
}
filePicker.addEventListener("drop", async (event) => {
  const file = event.dataTransfer?.files?.[0];
  if (!file) return;
  fastaInput.value = await file.text();
  currentFileName = file.name;
  fileName.textContent = file.name;
  resultsSection.hidden = true;
  refreshAlignmentInfo();
});

runButton.addEventListener("click", () => {
  try {
    const config = readConfig();
    if (worker) stopWorker();
    resultsSection.hidden = true;
    progressBar.style.width = "0";
    runButton.disabled = true;
    cancelButton.hidden = false;
    showLoadingOverlay(true);
    setStatus("Starting browser-based analysis…", 0.02);
    worker = new Worker(new URL("./gremlin-worker.js", import.meta.url), { type: "module" });
    worker.onmessage = (event) => {
      const message = event.data;
      if (message.type === "status") {
        updateLoadingProgress(message.progress ?? 0.2);
        setStatus(message.message, 0.03);
      } else if (message.type === "progress") {
        showLoadingOverlay(false);
        setStatus(message.message, message.fraction);
      } else if (message.type === "result") {
        showLoadingOverlay(false);
        setStatus("Analysis complete.", 1);
        showResults(message.result);
        stopWorker();
      } else if (message.type === "error") {
        showLoadingOverlay(false);
        setStatus(message.message, 0, true);
        stopWorker();
      }
    };
    worker.onerror = (event) => {
      showLoadingOverlay(false);
      setStatus(event.message || "The analysis worker failed.", 0, true);
      stopWorker();
    };
    worker.postMessage({ type: "analyze", fasta: fastaInput.value, config });
  } catch (error) {
    showLoadingOverlay(false);
    setStatus(error.message, 0, true);
  }
});

cancelButton.addEventListener("click", () => {
  stopWorker();
  setStatus("Analysis stopped. Your alignment is still in the page.", 0);
});

document.querySelector("#download-csv").addEventListener("click", () => {
  const columns = ["msa_i", "msa_j", "ref_i", "ref_j", "zscore"];
  const rows = [columns.join(",")];
  for (const contact of lastContacts) {
    rows.push(columns.map((column) => {
      const value = String(contact[column]);
      return /[",\r\n]/.test(value) ? `"${value.replaceAll('"', '""')}"` : value;
    }).join(","));
  }
  const blob = new Blob([`${rows.join("\r\n")}\r\n`], { type: "text/csv;charset=utf-8" });
  const url = URL.createObjectURL(blob);
  const anchor = document.createElement("a");
  anchor.href = url;
  anchor.download = `${currentFileName.replace(/\.[^.]+$/, "")}_gremlin_contacts.csv`;
  anchor.click();
  URL.revokeObjectURL(url);
});

refreshAlignmentInfo();
