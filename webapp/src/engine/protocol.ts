// Messages between the page and the analysis worker.

export type Backend = "auto" | "cpu" | "gpu";

/** Mirrors the `evoguide-coevo` command-line options (CLI defaults in comments). */
export interface CoevoOptions {
  reference: string | null; // --ref-name (first sequence)
  gapCutoff: number; // --gap-cutoff 0.5 (max 0.9)
  effCutoff: number; // --eff-cutoff 0.9
  lamV: number; // --lam-v 0.01
  lamW: number; // --lam-w 0.01
  iterations: number; // --opt-iter 100
  learningRate: number; // --opt-rate 1.0
  minSep: number; // --min-sep 0
  filterOnRef: boolean; // --filter-on-ref (on)
  generatePairwise: boolean; // --generate-pairwise (off)
  maxColumns: number;
}

export interface StructureInput {
  text: string;
  name: string; // file name (selects .pdb / .cif)
  chain: string | null; // --structure-chain A (null = all chains)
  minSep: number; // --structure-min-sep 0
}

/** Mirrors `evoguide-groupsim` options (`--config` defaults). */
export interface GroupSimOptions {
  reference: string | null;
  method: "mod" | "original";
  matrix: "default" | "blosum62";
  groupGapCutoff: number; // 0.5
  columnGapCutoff: number; // 0.3
  consWinLen: number; // 3
  lamb: number; // 0.7
  normalize: boolean; // true (--no-normalize turns off)
  refPositionsOnly: boolean;
  includeGaps: boolean; // not settable in the CLI (docs/cli-quirks.md G14)
  skip2d: boolean;
}

export interface Prepared {
  n: number;
  ncol: number;
  l: number;
  neff: number;
  estimateBytes: number;
  estimateMacs: number;
  gpuBytes: number;
  engine: string;
  gpuAvailable: boolean;
}

export interface CouplingPayload {
  l: number;
  positionsJson: string;
  modelIndex: Uint32Array;
  msaPos: Uint32Array;
  minSep: number;
  mean: number;
  std: number;
  wTmp: Float32Array;
}

export interface CoevoResult {
  prepared: Prepared;
  backend: Backend;
  device?: string;
  notes: string[];
  contactsCsv: string;
  contactCount: number;
  couplings: CouplingPayload;
  pairs?: { none: string; excludeRef: string; excludeBoth: string };
  distances?: string;
  timings: Record<string, number>;
}

export interface GroupSimResult {
  groupNames: string[];
  csv1d: string;
  records1d: string;
  rows1d: number;
  csv2d?: string;
  csv2dCounts?: string;
  rows2d?: number;
  timings: Record<string, number>;
}

export type WorkerRequest =
  | { type: "inspect"; id: number; fasta: ArrayBuffer; threads?: number }
  | { type: "coevo-prepare"; id: number; fasta: ArrayBuffer; options: CoevoOptions; threads?: number }
  | { type: "coevo-run"; id: number; fasta: ArrayBuffer; options: CoevoOptions; backend: Backend; structure?: StructureInput; threads?: number }
  | { type: "parse-groups"; id: number; text: string; delimiter: string; threads?: number }
  | { type: "groupsim-run"; id: number; fasta: ArrayBuffer; groups: [string, string[]][]; options: GroupSimOptions; threads?: number };

export type WorkerMessage =
  | { type: "status"; id: number; message: string }
  | { type: "inspected"; id: number; headers: string[]; n: number; ncol: number; engine: string }
  | { type: "prepared"; id: number; prepared: Prepared }
  | { type: "progress"; id: number; iteration: number; iterations: number; loss: number; elapsed: number }
  | { type: "coevo-result"; id: number; result: CoevoResult }
  | { type: "groups"; id: number; groups: [string, string[]][] }
  | { type: "groupsim-result"; id: number; result: GroupSimResult }
  | { type: "error"; id: number; message: string };
