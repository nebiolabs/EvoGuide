// GREMLIN pseudo-likelihood fitting on WebGPU.
//
// Same algorithm and storage as crates/evoguide-core/src/gremlin.rs:
//   * W_tmp is stored as upper-triangle 20x20 blocks (p < q), W = 2 * W_tmp.
//   * forward  : one-hot gathers -> softmax -> weighted residuals R[j][s][b].
//   * backward : per-block gradient folded straight into Adam's first moment m.
//   * Adam uses one scalar second moment per variable (TF `opt_adam`).

struct Params {
  n: u32,          // sequences
  l: u32,          // modeled columns
  words: u32,      // u32 words per packed sequence row (4 states / word)
  n_bwork: u32,    // backward work items (p, q0)
  n_w: u32,        // number of W_tmp elements (blocks * 400)
  loss_off: u32,   // scratch offsets (in f32 elements)
  ss_off: u32,
  gv_off: u32,
  mv_off: u32,
  n_fwd_wg: u32,   // forward workgroups (= loss partial count)
  reg_v: f32,
  reg_w: f32,
  lr: f32,
  _pad0: u32,
  _pad1: u32,
  _pad2: u32,
};

// scratch[0] = vt_w, [1] = vt_v, [2] = step_w, [3] = sum(v^2) before the step.
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> states: array<u32>;
@group(0) @binding(2) var<storage, read> wn: array<f32>;
@group(0) @binding(3) var<storage, read> bwork: array<u32>;
@group(0) @binding(4) var<storage, read_write> v: array<f32>;
@group(0) @binding(5) var<storage, read_write> wt: array<f32>;
@group(0) @binding(6) var<storage, read_write> mw: array<f32>;
@group(0) @binding(7) var<storage, read_write> resid: array<f32>;
@group(0) @binding(8) var<storage, read_write> scratch: array<f32>;

const GAP: u32 = 20u;
const B1: f32 = 0.9;
const B2: f32 = 0.999;
const EPS: f32 = 1e-8;
const FLT_MIN: f32 = 1.17549435e-38;

fn state(s: u32, i: u32) -> u32 {
  return (states[s * P.words + i / 4u] >> ((i % 4u) * 8u)) & 0xffu;
}

fn blk(p: u32, q: u32) -> u32 {
  return p * (2u * P.l - p - 1u) / 2u + (q - p - 1u);
}

// ---------------------------------------------------------------- forward ----

const FWG: u32 = 256u;     // sequences per workgroup
const IC: u32 = 8u;        // columns staged per shared-memory round
const SLICE: u32 = 3360u;  // IC * 21 * 20

var<workgroup> slice: array<f32, SLICE>;
var<workgroup> red: array<f32, FWG>;

@compute @workgroup_size(FWG)
fn forward(@builtin(workgroup_id) wg: vec3u,
           @builtin(num_workgroups) nwg: vec3u,
           @builtin(local_invocation_index) lid: u32) {
  let j = wg.y;
  let s = wg.x * FWG + lid;
  let valid = s < P.n;

  var acc: array<f32, 20>;
  for (var b = 0u; b < 20u; b++) { acc[b] = v[j * 20u + b]; }

  for (var i0 = 0u; i0 < P.l; i0 += IC) {
    // Stage W[i, a, j, :] for i in [i0, i0 + IC), a in 0..21 (gap row = 0).
    for (var e = lid; e < SLICE; e += FWG) {
      let k = e / 420u;
      let r = e % 420u;
      let a = r / 20u;
      let b = r % 20u;
      let i = i0 + k;
      var val = 0.0;
      if (i < P.l && a < 20u && i != j) {
        if (i < j) {
          val = 2.0 * wt[blk(i, j) * 400u + a * 20u + b];
        } else {
          val = 2.0 * wt[blk(j, i) * 400u + b * 20u + a];
        }
      }
      slice[e] = val;
    }
    workgroupBarrier();
    if (valid) {
      let kmax = min(IC, P.l - i0);
      for (var k = 0u; k < kmax; k++) {
        let base = (k * 21u + state(s, i0 + k)) * 20u;
        for (var b = 0u; b < 20u; b++) { acc[b] += slice[base + b]; }
      }
    }
    workgroupBarrier();
  }

  var loss = 0.0;
  if (valid) {
    let t = state(s, j);
    let o = (j * P.n + s) * 20u;
    if (t == GAP) {
      for (var b = 0u; b < 20u; b++) { resid[o + b] = 0.0; }
    } else {
      var mx = acc[0];
      for (var b = 1u; b < 20u; b++) { mx = max(mx, acc[b]); }
      var z = 0.0;
      for (var b = 0u; b < 20u; b++) { z += exp(acc[b] - mx); }
      let w = wn[s];
      let inv = w / z;
      for (var b = 0u; b < 20u; b++) {
        var r = exp(acc[b] - mx) * inv;
        if (abs(r) < FLT_MIN) { r = 0.0; }
        if (b == t) { r -= w; }
        resid[o + b] = r;
      }
      loss = w * (mx + log(z) - acc[t]);
    }
  }
  red[lid] = loss;
  workgroupBarrier();
  for (var stride = FWG / 2u; stride > 0u; stride >>= 1u) {
    if (lid < stride) { red[lid] += red[lid + stride]; }
    workgroupBarrier();
  }
  if (lid == 0u) { scratch[P.loss_off + wg.y * nwg.x + wg.x] = red[0]; }
}

// --------------------------------------------------------------- backward ----

const TB: u32 = 4u;          // blocks (p, q0..q0+TB) per workgroup
const BWG: u32 = 80u;        // TB * 20 threads: thread = (block k, column c)
const GACC: u32 = 1680u;     // TB * 21 * 20

var<workgroup> g1: array<f32, GACC>;
var<workgroup> g2: array<f32, GACC>;
var<workgroup> red2: array<vec2f, 128>;

@compute @workgroup_size(BWG)
fn backward(@builtin(workgroup_id) wg: vec3u,
            @builtin(num_workgroups) nwg: vec3u,
            @builtin(local_invocation_index) lid: u32) {
  let widx = wg.y * nwg.x + wg.x;
  if (widx >= P.n_bwork) { return; }   // uniform across the workgroup
  let p = bwork[2u * widx];
  let q0 = bwork[2u * widx + 1u];
  let k = lid / 20u;
  let c = lid % 20u;
  let q = q0 + k;
  let in_range = q < P.l;

  for (var a = 0u; a < 21u; a++) {
    g1[(k * 21u + a) * 20u + c] = 0.0;
    g2[(k * 21u + a) * 20u + c] = 0.0;
  }
  // Each thread owns column c of its block's accumulators: no races, no barriers.
  if (in_range) {
    let rq0 = q * P.n * 20u + c;
    let rp0 = p * P.n * 20u + c;
    for (var s = 0u; s < P.n; s++) {
      let xp = state(s, p);
      let xq = state(s, q);
      g1[(k * 21u + xp) * 20u + c] += resid[rq0 + s * 20u];
      g2[(k * 21u + xq) * 20u + c] += resid[rp0 + s * 20u];
    }
  }
  workgroupBarrier();

  var ss = 0.0;
  var w2 = 0.0;
  if (in_range) {
    let base = blk(p, q) * 400u;
    // g[a][b] = g1[a][b] + g2[b][a] + reg_w * w_tmp; this thread handles b = c.
    for (var a = 0u; a < 20u; a++) {
      let idx = base + a * 20u + c;
      let w = wt[idx];
      let g = g1[(k * 21u + a) * 20u + c] + g2[(k * 21u + c) * 20u + a] + P.reg_w * w;
      ss += g * g;
      w2 += w * w;
      mw[idx] = B1 * mw[idx] + (1.0 - B1) * g;
    }
  }
  red2[lid] = vec2f(ss, w2);
  if (lid < 128u - BWG) { red2[BWG + lid] = vec2f(0.0); }
  workgroupBarrier();
  for (var stride = 64u; stride > 0u; stride >>= 1u) {
    if (lid < stride) { red2[lid] += red2[lid + stride]; }
    workgroupBarrier();
  }
  if (lid == 0u) {
    scratch[P.ss_off + 2u * widx] = red2[0].x;
    scratch[P.ss_off + 2u * widx + 1u] = red2[0].y;
  }
}

// --------------------------------------------------------- V gradient/step ----

const VWG: u32 = 64u;
var<workgroup> vred: array<f32, 1280>;  // VWG * 20

// One workgroup per column j: g_v[j][b] = sum_s R[j][s][b] + reg_v * v[j][b].
@compute @workgroup_size(VWG)
fn vgrad(@builtin(workgroup_id) wg: vec3u, @builtin(local_invocation_index) lid: u32) {
  let j = wg.x;
  var acc: array<f32, 20>;
  for (var s = lid; s < P.n; s += VWG) {
    let o = (j * P.n + s) * 20u;
    for (var b = 0u; b < 20u; b++) { acc[b] += resid[o + b]; }
  }
  for (var b = 0u; b < 20u; b++) { vred[lid * 20u + b] = acc[b]; }
  workgroupBarrier();
  for (var stride = VWG / 2u; stride > 0u; stride >>= 1u) {
    if (lid < stride) {
      for (var b = 0u; b < 20u; b++) { vred[lid * 20u + b] += vred[(lid + stride) * 20u + b]; }
    }
    workgroupBarrier();
  }
  if (lid < 20u) {
    let idx = j * 20u + lid;
    scratch[P.gv_off + idx] = vred[lid] + P.reg_v * v[idx];
  }
}

const SWG: u32 = 256u;
var<workgroup> sred: array<vec2f, SWG>;
var<workgroup> sstep: f32;

// Single workgroup: Adam step for V (needs the global sum of g_v^2).
@compute @workgroup_size(SWG)
fn vstep(@builtin(local_invocation_index) lid: u32) {
  let count = P.l * 20u;
  var ss = 0.0;
  var v2 = 0.0;
  for (var i = lid; i < count; i += SWG) {
    let g = scratch[P.gv_off + i];
    ss += g * g;
    v2 += v[i] * v[i];
    scratch[P.mv_off + i] = B1 * scratch[P.mv_off + i] + (1.0 - B1) * g;
  }
  sred[lid] = vec2f(ss, v2);
  workgroupBarrier();
  for (var stride = SWG / 2u; stride > 0u; stride >>= 1u) {
    if (lid < stride) { sred[lid] += sred[lid + stride]; }
    workgroupBarrier();
  }
  if (lid == 0u) {
    let vt = B2 * scratch[1] + (1.0 - B2) * sred[0].x;
    scratch[1] = vt;
    scratch[3] = sred[0].y;
    sstep = P.lr / (sqrt(vt) + EPS);
  }
  workgroupBarrier();
  let step = sstep;
  for (var i = lid; i < count; i += SWG) {
    v[i] -= step * scratch[P.mv_off + i];
  }
}

// Single workgroup: reduce backward partials -> vt_w and the W step size.
@compute @workgroup_size(SWG)
fn wreduce(@builtin(local_invocation_index) lid: u32) {
  var acc = vec2f(0.0);
  for (var i = lid; i < P.n_bwork; i += SWG) {
    acc += vec2f(scratch[P.ss_off + 2u * i], scratch[P.ss_off + 2u * i + 1u]);
  }
  sred[lid] = acc;
  workgroupBarrier();
  for (var stride = SWG / 2u; stride > 0u; stride >>= 1u) {
    if (lid < stride) { sred[lid] += sred[lid + stride]; }
    workgroupBarrier();
  }
  if (lid == 0u) {
    // Each stored upper block appears twice in the full tensor.
    let vt = B2 * scratch[0] + (1.0 - B2) * 2.0 * sred[0].x;
    scratch[0] = vt;
    scratch[2] = P.lr / (sqrt(vt) + EPS);
    scratch[4] = sred[0].y;   // sum(w_tmp^2) at the pre-step parameters
  }
}

// W_tmp -= step_w * m (grid-stride).
@compute @workgroup_size(256)
fn wupdate(@builtin(global_invocation_id) gid: vec3u, @builtin(num_workgroups) nwg: vec3u) {
  let step = scratch[2];
  let stride = nwg.x * 256u;
  for (var i = gid.x; i < P.n_w; i += stride) {
    wt[i] -= step * mw[i];
  }
}
