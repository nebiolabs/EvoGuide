// Analysis worker: loads the WASM engine (multithreaded when the page is
// cross-origin isolated) and runs the CLI analyses on request.
import { fitGpu, type GpuFitInput } from "./gpu/gremlin-gpu";
import type {
  CoevoOptions,
  CoevoResult,
  GroupSimOptions,
  GroupSimResult,
  Prepared,
  WorkerMessage,
  WorkerRequest,
} from "./protocol";

type Wasm = typeof import("./pkg/st/evoguide_wasm");
type CoevoJob = InstanceType<Wasm["CoevoJob"]>;

const post = (m: WorkerMessage, transfer: Transferable[] = []) => (self as unknown as Worker).postMessage(m, transfer);
let wasmPromise: Promise<{ mod: Wasm; engine: string }> | null = null;

function loadWasm(threads?: number) {
  if (!wasmPromise) {
    wasmPromise = (async () => {
      const isolated = (self as unknown as { crossOriginIsolated?: boolean }).crossOriginIsolated === true;
      if (isolated && typeof SharedArrayBuffer !== "undefined") {
        try {
          const mod = (await import("./pkg/mt/evoguide_wasm")) as unknown as Wasm & { initThreadPool(n: number): Promise<void> };
          await mod.default();
          const count = Math.max(1, threads ?? navigator.hardwareConcurrency ?? 4);
          await mod.initThreadPool(count);
          return { mod, engine: `CPU · WebAssembly SIMD · ${count} threads` };
        } catch (error) {
          console.warn("Threaded engine unavailable, using single-threaded build:", error);
        }
      }
      const mod = await import("./pkg/st/evoguide_wasm");
      await mod.default();
      return { mod, engine: "CPU · WebAssembly SIMD · 1 thread" };
    })();
  }
  return wasmPromise;
}

const now = () => performance.now() / 1000;

function configure(job: CoevoJob, o: CoevoOptions, iterations = o.iterations) {
  job.configure(o.reference ?? undefined, o.gapCutoff, o.effCutoff, o.filterOnRef, o.lamV, o.lamW, iterations, o.learningRate, o.minSep, o.maxColumns);
}

function gpuInput(job: CoevoJob, o: CoevoOptions, iterations: number): GpuFitInput {
  const [regV, regW] = job.regCoefficients();
  return {
    n: job.nSequences,
    l: job.modeledColumns,
    packedStates: job.packedStates(),
    normalizedWeights: job.normalizedWeights(),
    initialV: job.initialV(),
    regV,
    regW,
    neff: job.neff,
    lamV: o.lamV,
    lamW: o.lamW,
    iterations,
    learningRate: o.learningRate,
  };
}

function prepared(job: CoevoJob, engine: string): Prepared {
  return {
    n: job.nSequences,
    ncol: job.nColumns,
    l: job.modeledColumns,
    neff: job.neff,
    depth: JSON.parse(job.depthJson),
    estimateBytes: job.estimateBytes(),
    estimateMacs: job.estimateMacs(),
    gpuBytes: (2 * (job.modeledColumns * (job.modeledColumns - 1)) / 2) * 1600 + job.nSequences * job.modeledColumns * 80,
    engine,
    gpuAvailable: "gpu" in navigator && !!navigator.gpu,
  };
}

/** Seconds per iteration on the CPU (time to the first iteration). */
function cpuTrial(job: CoevoJob): number {
  const t0 = now();
  let t1 = 0;
  job.fit(() => {
    t1 = now();
    return false;
  });
  return t1 - t0;
}

/** Seconds per iteration on WebGPU (between the 2nd and 3rd iteration). */
async function gpuTrial(job: CoevoJob, o: CoevoOptions): Promise<{ seconds: number; device: string }> {
  const stamps: number[] = [];
  const out = await fitGpu(gpuInput(job, o, 3), () => {
    stamps.push(now());
  }, 1);
  return { seconds: stamps[2] - stamps[1], device: out?.adapterInfo ?? "WebGPU" };
}

async function runCoevo(req: Extract<WorkerRequest, { type: "coevo-run" }>) {
  const o = req.options;
  const { mod, engine } = await loadWasm(req.threads);
  post({ type: "status", id: req.id, message: "Preparing alignment…" });
  const t0 = now();
  const job = new mod.CoevoJob(new Uint8Array(req.fasta), o.lowercase, req.name);
  configure(job, o);
  const prep = prepared(job, engine);
  post({ type: "prepared", id: req.id, prepared: prep });
  const tPrep = now() - t0;

  let backend = req.backend;
  let device: string | undefined;
  const notes: string[] = [];
  if (backend !== "cpu" && !prep.gpuAvailable) {
    if (backend === "gpu") notes.push("WebGPU is not available in this browser; ran on the CPU.");
    backend = "cpu";
  }
  if (backend === "auto") {
    post({ type: "status", id: req.id, message: "Timing CPU and GPU…" });
    try {
      const cpu = cpuTrial(job);
      const gpu = await gpuTrial(job, o);
      backend = gpu.seconds < cpu ? "gpu" : "cpu";
      notes.push(`Auto-selected ${backend.toUpperCase()}: ${gpu.seconds.toFixed(3)} s/iteration on ${gpu.device} vs ${cpu.toFixed(3)} s on the CPU.`);
    } catch (error) {
      notes.push(`WebGPU trial failed (${error instanceof Error ? error.message : error}); ran on the CPU.`);
      backend = "cpu";
    }
  }

  const tf = now();
  let firstIteration = 0;
  const progress = (iteration: number, loss: number) => {
    if (!firstIteration) firstIteration = now() - tf;
    post({ type: "progress", id: req.id, iteration, iterations: o.iterations, loss, elapsed: now() - tf });
    return true;
  };
  if (backend === "gpu") {
    try {
      post({ type: "status", id: req.id, message: "Fitting on WebGPU…" });
      const out = await fitGpu(gpuInput(job, o, o.iterations), progress, Math.max(1, Math.min(10, Math.floor(o.iterations / 20) || 1)));
      if (!out) throw new Error("cancelled");
      device = out.adapterInfo;
      job.finishWithParams(out.v, out.wTmp);
    } catch (error) {
      notes.push(`WebGPU failed (${error instanceof Error ? error.message : error}); re-ran on the CPU.`);
      backend = "cpu";
    }
  }
  if (backend === "cpu") {
    post({ type: "status", id: req.id, message: "Fitting on the CPU…" });
    job.fit(progress);
  }
  const tFit = now() - tf;

  const t2 = now();
  const contactsCsv = job.contactsCsv();
  const stats = job.couplingStats();
  const wTmp = new Float32Array(job.wTmp());
  const couplings = {
    l: job.modeledColumns,
    positionsJson: job.couplingPositionsJson(),
    modelIndex: new Uint32Array(job.couplingModelIndex()),
    msaPos: new Uint32Array(job.couplingMsaPos()),
    minSep: job.couplingMinSep,
    mean: stats[0],
    std: stats[1],
    wTmp,
  };

  let pairs: CoevoResult["pairs"];
  if (o.generatePairwise) {
    post({ type: "status", id: req.id, message: "Building pair tables…" });
    const [none, excludeRef, excludeBoth] = job.pairTables(o.gapCutoff, o.reference ?? undefined, o.filterOnRef);
    pairs = { none, excludeRef, excludeBoth };
  }
  let distances: string | undefined;
  if (req.structure) {
    post({ type: "status", id: req.id, message: "Computing structure distances…" });
    distances = mod.structureDistances(req.structure.text, req.structure.name, req.structure.chain ?? undefined, req.structure.minSep);
  }
  const result: CoevoResult = {
    prepared: prep,
    processedFasta: job.processedFasta,
    alignment: JSON.parse(job.alignmentReport),
    backend,
    device: backend === "gpu" ? device : engine,
    notes,
    contactsCsv,
    contactCount: job.contactCount,
    couplings,
    pairs,
    distances,
    timings: { prepare: tPrep, fit: tFit, firstIteration, finish: now() - t2 },
  };
  job.free();
  post({ type: "coevo-result", id: req.id, result }, [wTmp.buffer, couplings.modelIndex.buffer, couplings.msaPos.buffer]);
}

async function runGroupSim(req: Extract<WorkerRequest, { type: "groupsim-run" }>) {
  const { mod } = await loadWasm(req.threads);
  const o: GroupSimOptions = req.options;
  const t0 = now();
  const job = new mod.GroupSimJob(new Uint8Array(req.fasta), o.lowercase, req.name);
  for (const [name, members] of req.groups) job.setGroup(name, members);
  const cfg = new mod.GroupSimConfig();
  cfg.method = o.method;
  cfg.matrix = o.matrix;
  cfg.groupGapCutoff = o.groupGapCutoff;
  cfg.columnGapCutoff = o.columnGapCutoff;
  cfg.includeGaps = o.includeGaps;
  cfg.consWinLen = o.consWinLen;
  cfg.lamb = o.lamb;
  cfg.normalize = o.normalize;
  cfg.reference = o.reference ?? undefined;
  cfg.refPositionsOnly = o.refPositionsOnly;
  post({ type: "status", id: req.id, message: "Scoring single positions (1D)…" });
  const r1 = job.score1d(cfg);
  const result: GroupSimResult = {
    groupNames: r1.groupNames(),
    processedFasta: job.processedFasta,
    alignment: JSON.parse(job.alignmentReport),
    csv1d: r1.csv(),
    records1d: r1.recordsJson(),
    rows1d: r1.rowCount,
    timings: {},
  };
  r1.free();
  if (!o.skip2d) {
    post({ type: "status", id: req.id, message: "Scoring position pairs (2D)…" });
    const r2 = job.score2d(cfg);
    result.csv2dCounts = r2.csv(true);
    result.csv2d = r2.csv(false);
    result.rows2d = r2.rowCount;
    r2.free();
  }
  result.timings.total = now() - t0;
  cfg.free();
  job.free();
  post({ type: "groupsim-result", id: req.id, result });
}

self.onmessage = async (event: MessageEvent<WorkerRequest>) => {
  const req = event.data;
  try {
    if (req.type === "inspect") {
      const { mod, engine } = await loadWasm(req.threads);
      const job = new mod.CoevoJob(new Uint8Array(req.fasta), req.lowercase, req.name);
      post({
        type: "inspected",
        id: req.id,
        headers: job.headers(),
        n: job.nSequences,
        ncol: job.nColumns,
        engine,
        alignment: JSON.parse(job.alignmentReport),
      });
      job.free();
    } else if (req.type === "coevo-prepare") {
      const { mod, engine } = await loadWasm(req.threads);
      const job = new mod.CoevoJob(new Uint8Array(req.fasta), req.options.lowercase, req.name);
      configure(job, req.options);
      post({ type: "prepared", id: req.id, prepared: prepared(job, engine) });
      job.free();
    } else if (req.type === "coevo-run") {
      await runCoevo(req);
    } else if (req.type === "parse-groups") {
      const { mod } = await loadWasm(req.threads);
      post({ type: "groups", id: req.id, groups: JSON.parse(mod.parseGroups(req.text, req.delimiter)) });
    } else if (req.type === "groupsim-run") {
      await runGroupSim(req);
    }
  } catch (error) {
    post({ type: "error", id: req.id, message: error instanceof Error ? error.message : String(error) });
  }
};
