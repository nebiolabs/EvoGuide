// Promise-based client for the analysis worker. Cancelling terminates the
// worker (the only way to stop a synchronous WASM fit) and starts a fresh one.
import type { WorkerMessage, WorkerRequest } from "./protocol";

type Req = WorkerRequest extends infer R ? (R extends { id: number } ? Omit<R, "id"> : never) : never;

const FINAL: Record<WorkerRequest["type"], WorkerMessage["type"]> = {
  inspect: "inspected",
  "coevo-prepare": "prepared",
  "coevo-run": "coevo-result",
  "parse-groups": "groups",
  "groupsim-run": "groupsim-result",
};

interface Pending {
  final: WorkerMessage["type"];
  resolve: (m: WorkerMessage) => void;
  reject: (e: Error) => void;
  onMessage?: (m: WorkerMessage) => void;
}

export class CancelledError extends Error {
  constructor() {
    super("Analysis stopped.");
  }
}

export class EngineClient {
  private worker!: Worker;
  private nextId = 1;
  private pending = new Map<number, Pending>();

  constructor(private threads?: number) {
    this.spawn();
  }

  private spawn() {
    this.worker = new Worker(new URL("./engine-worker.ts", import.meta.url), { type: "module" });
    this.worker.onmessage = (event: MessageEvent<WorkerMessage>) => {
      const m = event.data;
      const p = this.pending.get(m.id);
      if (!p) return;
      if (m.type === "error") {
        this.pending.delete(m.id);
        p.reject(new Error(m.message));
      } else if (m.type === p.final) {
        this.pending.delete(m.id);
        p.resolve(m);
      } else {
        p.onMessage?.(m);
      }
    };
    this.worker.onerror = (event) => {
      const error = new Error(event.message || "The analysis worker crashed (possibly out of memory).");
      for (const p of this.pending.values()) p.reject(error);
      this.pending.clear();
      this.worker.terminate();
      this.spawn();
    };
  }

  request<T extends WorkerMessage>(req: Req, onMessage?: (m: WorkerMessage) => void, transfer: Transferable[] = []): Promise<T> {
    const id = this.nextId++;
    return new Promise<T>((resolve, reject) => {
      this.pending.set(id, { final: FINAL[req.type], resolve: resolve as (m: WorkerMessage) => void, reject, onMessage });
      this.worker.postMessage({ ...req, id, threads: this.threads }, transfer);
    });
  }

  /** Stop everything in flight. */
  cancel() {
    this.worker.terminate();
    for (const p of this.pending.values()) p.reject(new CancelledError());
    this.pending.clear();
    this.spawn();
  }
}
