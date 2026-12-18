// Reference-restricted, z-scored GREMLIN couplings computed on demand from the
// fitted upper-triangle W_tmp blocks (same rule as evoguide_core::coevo::CouplingView).
import type { CouplingPayload } from "../engine/protocol";

export const ALPHABET = "ARNDCQEGHILKMFPSTWYV";

interface Position {
  msaPos: number;
  refPos: number;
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
          for (let b = 0; b < 20; b++) vals.push(pyFloat(Math.round(this.z(x, a, y, b) * 1000) / 1000));
          rows.push(`[${vals.join(",")}]`);
        }
        parts.push(`[${rows.join(",")}]`);
      }
      yield `${x > 0 ? "," : ""}[${parts.join(",")}]`;
    }
    yield `],"min_sep":${this.c.minSep}}`;
  }

  jsonText(): string {
    return Array.from(this.jsonChunks()).join("");
  }
}
