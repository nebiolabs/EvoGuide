// z-scored GREMLIN couplings over every modeled column, computed on demand from
// the fitted upper-triangle W_tmp blocks (same rule as
// evoguide_core::coevo::CouplingView), and the files and report payloads built
// from them. The packed payload and the .npz match the CLI's
// (src/evoguide/coevo/couplings.py describes both).
import { Zip, ZipDeflate, Zlib, strToU8 } from "fflate";
import type { CouplingPayload } from "../engine/protocol";

export const ALPHABET = "ARNDCQEGHILKMFPSTWYV";
export const PAYLOAD_FORMAT = "evoguide-couplings/1";
export const DEFAULT_TOP_K = 100;
/** What the single-site page of a downloaded report embeds (CLI `--couplings`). */
export type CouplingEmbed = "full" | "topk" | "none";

const UNSCORED = -2147483648;
const NO_PARTNER = 0xffffffff;

export interface PackedCouplings {
  format: string;
  encoding: "full" | "topk";
  k?: number;
  positions: Position[];
  alphabet: string;
  min_sep: number;
  /** base64 of zlib-compressed little-endian integers. */
  data: string;
}

function base64(bytes: Uint8Array): string {
  let binary = "";
  for (let i = 0; i < bytes.length; i += 0x8000) {
    binary += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
  }
  return btoa(binary);
}

function concat(parts: Uint8Array[]): Uint8Array {
  const out = new Uint8Array(parts.reduce((n, p) => n + p.length, 0));
  let at = 0;
  for (const p of parts) {
    out.set(p, at);
    at += p.length;
  }
  return out;
}

/** A NumPy `.npy` (version 1.0) header for a C-ordered array. */
function npyHeader(descr: string, shape: number[]): Uint8Array {
  const shapeText = shape.length === 1 ? `(${shape[0]},)` : `(${shape.join(", ")})`;
  let header = `{'descr': '${descr}', 'fortran_order': False, 'shape': ${shapeText}, }`;
  header += " ".repeat((64 - ((10 + header.length + 1) % 64)) % 64) + "\n";
  const out = new Uint8Array(10 + header.length);
  out.set([0x93, 0x4e, 0x55, 0x4d, 0x50, 0x59, 1, 0]); // \x93NUMPY, version 1.0
  out[8] = header.length & 0xff;
  out[9] = header.length >> 8;
  out.set(strToU8(header), 10);
  return out;
}

/** Fixed-width UTF-32LE text, as NumPy stores `<U{width}` strings (ASCII only here). */
function utf32(text: string, width: number): Uint8Array {
  const out = new Uint8Array(width * 4);
  for (let i = 0; i < text.length; i++) out[i * 4] = text.charCodeAt(i);
  return out;
}

function bytesOf(view: ArrayBufferView): Uint8Array {
  return new Uint8Array(view.buffer, view.byteOffset, view.byteLength);
}

interface Position {
  msaPos: number;
  /** null where the reference has a gap (only with `--no-filter-on-ref`). */
  refPos: number | null;
  refAA: string;
}

/** Python `repr(float)` for 3-decimal values ("1.0", "-0.0", "0.123"). */
function pyFloat(x: number): string {
  if (Object.is(x, -0)) return "-0.0";
  return Number.isInteger(x) ? x.toFixed(1) : String(x);
}

export class CouplingStore {
  readonly positions: Position[];
  private readonly l: number;
  private cache = new Map<number, Float32Array[]>();

  constructor(private readonly c: CouplingPayload) {
    this.positions = JSON.parse(c.positionsJson);
    this.l = c.l;
  }

  get length(): number {
    return this.positions.length;
  }

  private blk(p: number, q: number): number {
    return (p * (2 * this.l - p - 1)) / 2 + (q - p - 1);
  }

  /**
   * z-scored coupling between reference positions x, y for residues a, b, or NaN
   * for a pair that was not scored (a self-pair, or closer than minSep). The
   * CLI's JSON writes those as null; the dashboard skips both.
   */
  z(x: number, a: number, y: number, b: number): number {
    const { msaPos, modelIndex, minSep, mean, std, wTmp } = this.c;
    if (x === y || Math.abs(msaPos[x] - msaPos[y]) < minSep) return NaN;
    const i = modelIndex[x];
    const j = modelIndex[y];
    let w = 0;
    if (i < j) w = 2 * wTmp[this.blk(i, j) * 400 + a * 20 + b];
    else if (i > j) w = 2 * wTmp[this.blk(j, i) * 400 + b * 20 + a];
    return std > 0 ? (w - mean) / std : 0;
  }

  /** z × 1000 rounded (the CLI JSON's 3-decimal value), or UNSCORED. */
  private milli(x: number, a: number, y: number, b: number): number {
    const z = this.z(x, a, y, b);
    return Number.isNaN(z) ? UNSCORED : Math.round(z * 1000);
  }

  /** `scores[x][a]` as `length` rows of 20 values, rounded to 3 decimals like the CLI JSON. */
  row(x: number, a: number): Float32Array[] {
    const key = x * 20 + a;
    let rows = this.cache.get(key);
    if (!rows) {
      const flat = new Float32Array(this.length * 20);
      for (let y = 0; y < this.length; y++) {
        for (let b = 0; b < 20; b++) flat[y * 20 + b] = Math.round(this.z(x, a, y, b) * 1000) / 1000;
      }
      rows = Array.from({ length: this.length }, (_, y) => flat.subarray(y * 20, y * 20 + 20));
      if (this.cache.size > 256) this.cache.clear();
      this.cache.set(key, rows);
    }
    return rows;
  }

  /** Object with the shape of the CLI's `gremlin_couplings.json`, computed lazily. */
  gremlinData(): { positions: Position[]; alphabet: string; scores: unknown; min_sep: number } {
    const store = this;
    const n = this.length;
    const byPosition = (x: number) =>
      new Proxy([] as unknown[], {
        get(_t, prop) {
          if (prop === "length") return 20;
          const a = typeof prop === "string" ? Number(prop) : NaN;
          return Number.isInteger(a) && a >= 0 && a < 20 ? store.row(x, a) : undefined;
        },
      });
    const scores = new Proxy([] as unknown[], {
      get(_t, prop) {
        if (prop === "length") return n;
        const x = typeof prop === "string" ? Number(prop) : NaN;
        return Number.isInteger(x) && x >= 0 && x < n ? byPosition(x) : undefined;
      },
    });
    return { positions: this.positions, alphabet: ALPHABET, scores, min_sep: this.c.minSep };
  }

  private packed(encoding: "full" | "topk", data: Uint8Array, k?: number): PackedCouplings {
    return {
      format: PAYLOAD_FORMAT,
      encoding,
      ...(k === undefined ? {} : { k }),
      positions: this.positions,
      alphabet: ALPHABET,
      min_sep: this.c.minSep,
      data: base64(data),
    };
  }

  /** Every scored value: int32 z × 1000 for each pair x < y, 400 values at a*20+b. */
  packFull(): PackedCouplings {
    const n = this.length;
    const parts: Uint8Array[] = [];
    const zlib = new Zlib({ level: 6 }, (chunk) => parts.push(chunk));
    for (let x = 0; x < n; x++) {
      const block = new Int32Array((n - x - 1) * 400);
      let i = 0;
      for (let y = x + 1; y < n; y++) {
        for (let a = 0; a < 20; a++) {
          for (let b = 0; b < 20; b++) block[i++] = this.milli(x, a, y, b);
        }
      }
      zlib.push(bytesOf(block), x === n - 1);
    }
    if (n === 0) zlib.push(new Uint8Array(0), true);
    return this.packed("full", concat(parts));
  }

  /**
   * The k strongest partners (largest |z|, ties to the lowest y*20+b) of each
   * (position, residue): all uint32 indices y*20+b, then all int32 z × 1000.
   */
  packTopK(k: number): PackedCouplings {
    if (!(k >= 1)) throw new Error("top-k must be at least 1");
    const n = this.length;
    const width = n * 20;
    const kEff = Math.min(k, width);
    const index = new Uint32Array(n * 20 * k).fill(NO_PARTNER);
    const values = new Int32Array(n * 20 * k).fill(UNSCORED);
    const row = new Int32Array(width);
    const strength = new Int32Array(width);
    for (let x = 0; x < n; x++) {
      for (let a = 0; a < 20; a++) {
        for (let y = 0; y < n; y++) {
          for (let b = 0; b < 20; b++) {
            const v = this.milli(x, a, y, b);
            row[y * 20 + b] = v;
            strength[y * 20 + b] = v === UNSCORED ? -1 : Math.abs(v);
          }
        }
        if (kEff === 0) continue;
        // The kEff-th largest strength; take everything above it, then entries
        // equal to it in index order until kEff are taken.
        const cut = strength.slice().sort()[width - kEff];
        let ties = kEff;
        for (let j = 0; j < width; j++) if (strength[j] > cut) ties--;
        const picked: number[] = [];
        for (let j = 0; j < width; j++) {
          const s = strength[j];
          if (s < 0) continue;
          if (s > cut) picked.push(j);
          else if (s === cut && ties > 0) {
            picked.push(j);
            ties--;
          }
        }
        picked.sort((p, q) => strength[q] - strength[p] || p - q);
        const base = (x * 20 + a) * k;
        picked.forEach((j, i) => {
          index[base + i] = j;
          values[base + i] = row[j];
        });
      }
    }
    const zlib = new Zlib({ level: 6 });
    const parts: Uint8Array[] = [];
    zlib.ondata = (chunk) => parts.push(chunk);
    zlib.push(bytesOf(index));
    zlib.push(bytesOf(values), true);
    return this.packed("topk", concat(parts), k);
  }

  /**
   * `data/gremlin_couplings.npz`, as the CLI writes it: `scores` (L, 20, L, 20)
   * float32 z-scores with NaN for unscored pairs, plus msa_pos, ref_pos, ref_aa,
   * alphabet, min_sep, mean and std. Produced in chunks (one position at a time).
   */
  *npzChunks(): Generator<Uint8Array> {
    const n = this.length;
    const pending: Uint8Array[] = [];
    const zip = new Zip((err, chunk) => {
      if (err) throw err;
      pending.push(chunk);
    });
    const array = function* (name: string, descr: string, shape: number[], body: Iterable<Uint8Array>) {
      const file = new ZipDeflate(`${name}.npy`, { level: 6 });
      zip.add(file);
      file.push(npyHeader(descr, shape));
      for (const chunk of body) {
        file.push(chunk);
        yield* pending.splice(0);
      }
      file.push(new Uint8Array(0), true);
      yield* pending.splice(0);
    };
    const store = this;
    yield* array("scores", "<f4", [n, 20, n, 20], (function* () {
      for (let x = 0; x < n; x++) {
        const block = new Float32Array(20 * n * 20);
        let i = 0;
        for (let a = 0; a < 20; a++) {
          for (let y = 0; y < n; y++) {
            for (let b = 0; b < 20; b++) block[i++] = store.z(x, a, y, b);
          }
        }
        yield bytesOf(block);
      }
    })());
    const ints = (values: number[]) => [bytesOf(Int32Array.from(values))];
    yield* array("msa_pos", "<i4", [n], ints(this.positions.map((p) => p.msaPos)));
    // 0 where the reference has a gap, as the CLI's int32 `ref_pos` has it.
    yield* array("ref_pos", "<i4", [n], ints(this.positions.map((p) => p.refPos ?? 0)));
    yield* array("ref_aa", "<U1", [n], [concat(this.positions.map((p) => utf32(p.refAA, 1)))]);
    yield* array("alphabet", `<U${ALPHABET.length}`, [], [utf32(ALPHABET, ALPHABET.length)]);
    yield* array("min_sep", "<i8", [], [bytesOf(BigInt64Array.of(BigInt(this.c.minSep)))]);
    yield* array("mean", "<f8", [], [bytesOf(Float64Array.of(this.c.mean))]);
    yield* array("std", "<f8", [], [bytesOf(Float64Array.of(this.c.std))]);
    zip.end();
    yield* pending.splice(0);
  }

  /** Approximate size of the CLI JSON in bytes. */
  estimatedJsonBytes(): number {
    return this.length * this.length * 400 * 6.5;
  }

  /** The CLI's `gremlin_couplings.json`, produced in chunks (one position at a time). */
  *jsonChunks(): Generator<string> {
    const n = this.length;
    yield `{"positions":${this.c.positionsJson},"alphabet":"${ALPHABET}","scores":[`;
    for (let x = 0; x < n; x++) {
      const parts: string[] = [];
      for (let a = 0; a < 20; a++) {
        const rows: string[] = [];
        for (let y = 0; y < n; y++) {
          const vals: string[] = [];
          for (let b = 0; b < 20; b++) {
            // Unscored pairs are null, as in the CLI's JSON (NaN is not JSON).
            const z = this.z(x, a, y, b);
            vals.push(Number.isNaN(z) ? "null" : pyFloat(Math.round(z * 1000) / 1000));
          }
          rows.push(`[${vals.join(",")}]`);
        }
        parts.push(`[${rows.join(",")}]`);
      }
      yield `${x > 0 ? "," : ""}[${parts.join(",")}]`;
    }
    yield `],"min_sep":${this.c.minSep}}`;
  }
}
