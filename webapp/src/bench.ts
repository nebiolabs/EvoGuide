// Engine benchmark page (also driven headlessly by e2e/bench.mjs).
import { EngineClient } from "./engine/client";
import type { Backend, CoevoResult, WorkerMessage } from "./engine/protocol";

const $ = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const log = (line: string) => {
  $("log").textContent += line + "\n";
};

declare global {
  interface Window {
    __bench?: { status: "running" | "done" | "error"; messages: WorkerMessage[]; csv?: string; result?: Omit<CoevoResult, "couplings"> };
  }
}

$("env").textContent = `crossOriginIsolated=${self.crossOriginIsolated} · hardwareConcurrency=${navigator.hardwareConcurrency} · WebGPU=${"gpu" in navigator}`;

$("run").addEventListener("click", async () => {
  const file = $<HTMLInputElement>("file").files?.[0];
  if (!file) return log("Choose an alignment file first.");
  const backend = $<HTMLSelectElement>("backend").value as Backend;
  const iterations = Number($<HTMLInputElement>("iters").value);
  const threadsValue = $<HTMLInputElement>("threads").value;
  const state: NonNullable<Window["__bench"]> = { status: "running", messages: [] };
  window.__bench = state;
  log(`--- ${file.name} (${(file.size / 1e6).toFixed(1)} MB) backend=${backend} iterations=${iterations}`);
  const client = new EngineClient(threadsValue ? Number(threadsValue) : undefined);
  try {
    const m = await client.request<Extract<WorkerMessage, { type: "coevo-result" }>>(
      {
        type: "coevo-run",
        backend,
        fasta: await file.arrayBuffer(),
        options: { reference: null, gapCutoff: 0.5, effCutoff: 0.9, filterOnRef: true, lamV: 0.01, lamW: 0.01, iterations, learningRate: 1.0, minSep: 0, maxColumns: 1800, generatePairwise: false, lowercase: "auto" },
      },
      (msg) => {
        state.messages.push(msg);
        if (msg.type === "status") log(msg.message);
        else if (msg.type === "prepared") {
          const p = msg.prepared;
          log(`engine=${p.engine} N=${p.n} columns=${p.ncol} modeled=${p.l} neff=${p.neff.toFixed(2)} est=${(p.estimateBytes / 1e6).toFixed(0)} MB ${(p.estimateMacs / 1e12).toFixed(2)} TMAC`);
        } else if (msg.type === "progress") log(`iteration ${msg.iteration}: loss=${msg.loss.toFixed(2)} (${msg.elapsed.toFixed(1)} s)`);
      },
    );
    const { couplings: _c, ...rest } = m.result;
    for (const n of rest.notes) log(n);
    log(`done: ${rest.contactCount} contacts on ${rest.device ?? rest.backend} ${JSON.stringify(rest.timings)}`);
    state.csv = rest.contactsCsv;
    state.result = rest;
    state.status = "done";
  } catch (error) {
    log(`ERROR: ${(error as Error).message}`);
    state.status = "error";
  }
});
