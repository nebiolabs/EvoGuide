// WebGPU driver for GREMLIN fitting. Mirrors evoguide_core::gremlin::fit.
import shaderSource from "./gremlin.wgsl?raw";

export interface GpuFitInput {
  n: number;
  l: number;
  packedStates: Uint32Array; // 4 states / u32, ceil(l/4) words per sequence
  normalizedWeights: Float32Array; // w / neff
  initialV: Float32Array; // l * 20
  regV: number;
  regW: number;
  neff: number;
  lamV: number;
  lamW: number;
  iterations: number;
  learningRate: number;
}

export interface GpuFitOutput {
  v: Float32Array;
  wTmp: Float32Array;
  adapterInfo: string;
}

/** (iteration, loss·neff) → return false to cancel. Loss is reported every `reportEvery` iterations. */
export type GpuProgress = (iteration: number, loss: number) => boolean | void;

const FWG = 256;
const TB = 4;

export function nBlocks(l: number): number {
  return (l * (l - 1)) / 2;
}

/** Bytes of GPU memory the fit needs (dominant buffers). */
export function estimateGpuBytes(n: number, l: number): number {
  const w = nBlocks(l) * 400 * 4;
  return 2 * w + n * l * 20 * 4 + n * Math.ceil(l / 4) * 4;
}

export async function requestDevice(): Promise<{ device: GPUDevice; info: string }> {
  if (!("gpu" in navigator) || !navigator.gpu) throw new Error("WebGPU is not available in this browser.");
  const adapter = await navigator.gpu.requestAdapter({ powerPreference: "high-performance" });
  if (!adapter) throw new Error("No WebGPU adapter is available.");
  const lim = adapter.limits;
  const device = await adapter.requestDevice({
    requiredLimits: {
      maxStorageBufferBindingSize: lim.maxStorageBufferBindingSize,
      maxBufferSize: lim.maxBufferSize,
      maxStorageBuffersPerShaderStage: Math.max(8, Math.min(lim.maxStorageBuffersPerShaderStage, 10)),
      maxComputeWorkgroupStorageSize: lim.maxComputeWorkgroupStorageSize,
    },
  });
  const ai = adapter.info;
  const info = `${ai?.vendor ?? "?"} ${ai?.architecture ?? ""} ${ai?.description ?? ""}`.trim();
  return { device, info };
}

export async function fitGpu(input: GpuFitInput, progress: GpuProgress, reportEvery = 10): Promise<GpuFitOutput | null> {
  const { device, info } = await requestDevice();
  try {
    return await run(device, info, input, progress, reportEvery);
  } finally {
    device.destroy();
  }
}

async function run(device: GPUDevice, info: string, input: GpuFitInput, progress: GpuProgress, reportEvery: number) {
  const { n, l } = input;
  const nW = nBlocks(l) * 400;
  const words = Math.ceil(l / 4);

  // Backward work list: (p, q0) for chunks of TB blocks along each row p.
  const work: number[] = [];
  for (let p = 0; p < l; p++) for (let q0 = p + 1; q0 < l; q0 += TB) work.push(p, q0);
  const nBwork = work.length / 2;
  const nFwdWg = Math.ceil(n / FWG) * l;

  const lossOff = 16;
  const ssOff = lossOff + nFwdWg;
  const gvOff = ssOff + 2 * nBwork;
  const mvOff = gvOff + l * 20;
  const scratchLen = mvOff + l * 20;

  const maxBind = device.limits.maxStorageBufferBindingSize;
  const need = { W: nW * 4, residuals: n * l * 20 * 4 };
  for (const [name, bytes] of Object.entries(need)) {
    if (bytes > maxBind) {
      throw new Error(`GPU buffer for ${name} needs ${(bytes / 2 ** 20).toFixed(0)} MiB; this device allows ${(maxBind / 2 ** 20).toFixed(0)} MiB per binding.`);
    }
  }

  const S = GPUBufferUsage.STORAGE;
  const mk = (size: number, usage: number, label: string) => device.createBuffer({ size: Math.max(16, Math.ceil(size / 4) * 4), usage, label });
  const upload = (data: ArrayBufferView, usage: number, label: string) => {
    const b = mk(data.byteLength, usage | GPUBufferUsage.COPY_DST, label);
    device.queue.writeBuffer(b, 0, data.buffer, data.byteOffset, data.byteLength);
    return b;
  };

  device.pushErrorScope("out-of-memory");
  const params = new ArrayBuffer(64);
  const pu = new Uint32Array(params);
  const pf = new Float32Array(params);
  pu.set([n, l, words, nBwork, nW, lossOff, ssOff, gvOff, mvOff, nFwdWg]);
  pf[10] = input.regV;
  pf[11] = input.regW;
  pf[12] = input.learningRate;
  const uParams = mk(64, GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST, "params");
  device.queue.writeBuffer(uParams, 0, params);

  const bStates = upload(input.packedStates, S, "states");
  const bWn = upload(input.normalizedWeights, S, "weights");
  const bWork = upload(new Uint32Array(work), S, "bwork");
  const bV = upload(input.initialV, S | GPUBufferUsage.COPY_SRC, "v");
  const bWt = mk(nW * 4, S | GPUBufferUsage.COPY_SRC, "w_tmp"); // zero-initialised
  const bMw = mk(nW * 4, S, "m_w");
  const bResid = mk(n * l * 20 * 4, S, "residuals");
  const bScratch = mk(scratchLen * 4, S | GPUBufferUsage.COPY_SRC, "scratch");
  const oom = await device.popErrorScope();
  if (oom) throw new Error(`GPU out of memory: ${oom.message}`);

  const module = device.createShaderModule({ code: shaderSource, label: "gremlin" });
  const compileErrors = (await module.getCompilationInfo()).messages.filter((m) => m.type === "error");
  if (compileErrors.length) {
    throw new Error("WGSL compilation failed:\n" + compileErrors.map((m) => `  ${m.lineNum}:${m.linePos} ${m.message}`).join("\n"));
  }
  const ro = { type: "read-only-storage" } as const;
  const rw = { type: "storage" } as const;
  const layout = device.createBindGroupLayout({
    entries: [
      { binding: 0, visibility: GPUShaderStage.COMPUTE, buffer: { type: "uniform" } },
      { binding: 1, visibility: GPUShaderStage.COMPUTE, buffer: ro },
      { binding: 2, visibility: GPUShaderStage.COMPUTE, buffer: ro },
      { binding: 3, visibility: GPUShaderStage.COMPUTE, buffer: ro },
      ...[4, 5, 6, 7, 8].map((binding) => ({ binding, visibility: GPUShaderStage.COMPUTE, buffer: rw })),
    ],
  });
  const bind = device.createBindGroup({
    layout,
    entries: [uParams, bStates, bWn, bWork, bV, bWt, bMw, bResid, bScratch].map((buffer, binding) => ({ binding, resource: { buffer } })),
  });
  const pipeLayout = device.createPipelineLayout({ bindGroupLayouts: [layout] });
  const [pForward, pBackward, pVgrad, pVstep, pWreduce, pWupdate] = await Promise.all(
    ["forward", "backward", "vgrad", "vstep", "wreduce", "wupdate"].map((e) =>
      device.createComputePipelineAsync({ layout: pipeLayout, compute: { module, entryPoint: e } }),
    ),
  );

  const bwX = Math.min(nBwork, 65535);
  const bwY = Math.ceil(nBwork / bwX);
  const updX = Math.min(65535, Math.ceil(nW / 256));

  const lossBytes = (ssOff + 2 * nBwork) * 4; // scalars + loss partials + backward partials
  const readback = device.createBuffer({ size: lossBytes, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });

  for (let it = 1; it <= input.iterations; it++) {
    const enc = device.createCommandEncoder();
    const pass = enc.beginComputePass();
    pass.setBindGroup(0, bind);
    pass.setPipeline(pForward);
    pass.dispatchWorkgroups(Math.ceil(n / FWG), l);
    pass.setPipeline(pVgrad);
    pass.dispatchWorkgroups(l);
    pass.setPipeline(pVstep);
    pass.dispatchWorkgroups(1);
    pass.setPipeline(pBackward);
    pass.dispatchWorkgroups(bwX, bwY);
    pass.setPipeline(pWreduce);
    pass.dispatchWorkgroups(1);
    pass.setPipeline(pWupdate);
    pass.dispatchWorkgroups(updX);
    pass.end();
    const report = it === 1 || it % reportEvery === 0 || it === input.iterations;
    if (report) enc.copyBufferToBuffer(bScratch, 0, readback, 0, lossBytes);
    device.queue.submit([enc.finish()]);

    if (report) {
      await readback.mapAsync(GPUMapMode.READ);
      const sc = new Float32Array(readback.getMappedRange().slice(0));
      readback.unmap();
      let pll = 0;
      for (let k = 0; k < nFwdWg; k++) pll += sc[lossOff + k];
      // Regularisation at the pre-step parameters: Σv² (scratch[3]), Σw_tmp² (scratch[4]).
      const scale = (l - 1) * 20;
      const loss = pll + (input.lamV * sc[3] + 0.5 * input.lamW * scale * 8 * sc[4]) / input.neff;
      if (progress(it, loss * input.neff) === false) return null;
    }
  }

  const readV = device.createBuffer({ size: bV.size, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });
  const readW = device.createBuffer({ size: bWt.size, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });
  const enc = device.createCommandEncoder();
  enc.copyBufferToBuffer(bV, 0, readV, 0, bV.size);
  enc.copyBufferToBuffer(bWt, 0, readW, 0, bWt.size);
  device.queue.submit([enc.finish()]);
  await Promise.all([readV.mapAsync(GPUMapMode.READ), readW.mapAsync(GPUMapMode.READ)]);
  const v = new Float32Array(readV.getMappedRange().slice(0, l * 20 * 4));
  const wTmp = new Float32Array(readW.getMappedRange().slice(0, nW * 4));
  return { v, wTmp, adapterInfo: info };
}
