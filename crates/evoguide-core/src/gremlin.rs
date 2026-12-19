//! GREMLIN pseudo-likelihood MRF fitting (CPU backend).
//!
//! Exact re-implementation of `coevo_analysis.GREMLIN` (TensorFlow, full batch,
//! `ignore_gap=True`, scalar-second-moment Adam) with two memory/compute changes
//! that do not alter the maths:
//!
//! * **Upper-triangle block storage.** TF optimises `W_tmp` with
//!   `W = (W_tmp + W_tmpᵀ) ⊙ mask`. `W_tmp` starts at zero and its gradient
//!   `G + Gᵀ` is symmetric, so `W_tmp`, its gradient and the Adam first moment stay
//!   symmetric forever. We store only blocks `(p, q)` with `p < q`, each a 20×20
//!   matrix `[a][b] = W_tmp[p, a, q, b]`; then `W = 2·W_tmp` off the diagonal.
//! * **One-hot gathers instead of dense matmuls.** `onehot(x) · W` is a sum of one
//!   row of `W` per column, i.e. `N·L²·20` MACs per pass instead of `2·N·(20L)²`.
//!
//! The gradient is never materialised: each block's gradient is formed in
//! registers, folded into the first moment `m`, and its squared norm accumulated
//! for the scalar second moment. A cheap second pass then applies the step.

use rayon::prelude::*;

use crate::fasta::{A, GAP};
use crate::msa::ModelMsa;

/// Elements per 20×20 coupling block.
pub const BLOCK: usize = A * A;
/// Panel rows per column: 20 residues + 1 all-zero gap row (removes branches).
const ROWS: usize = A + 1;
/// Columns per side of a backward-pass tile (each tile covers up to TILE² blocks).
const TILE: usize = 6;

const B1: f64 = 0.9;
const B2: f64 = 0.999;
const EPS: f64 = 1e-8;

#[derive(Debug, Clone, Copy)]
pub struct GremlinOptions {
    pub lam_v: f64,
    pub lam_w: f64,
    pub iterations: usize,
    pub learning_rate: f64,
}

impl Default for GremlinOptions {
    fn default() -> Self {
        Self {
            lam_v: 0.01,
            lam_w: 0.01,
            iterations: 100,
            learning_rate: 1.0,
        }
    }
}

/// Number of upper-triangle blocks for `l` columns.
#[inline]
pub fn n_blocks(l: usize) -> usize {
    l * l.saturating_sub(1) / 2
}

/// Index of block `(p, q)`, `p < q`, in row-major upper-triangle order.
#[inline]
pub fn block_index(l: usize, p: usize, q: usize) -> usize {
    debug_assert!(p < q && q < l);
    p * (2 * l - p - 1) / 2 + (q - p - 1)
}

/// Bytes of resident state for a run (W_tmp + Adam m + residuals + MSA copies).
pub fn estimate_bytes(n: usize, l: usize) -> u64 {
    let tri = (n_blocks(l) * BLOCK * 4) as u64;
    let resid = (n * l * A * 4) as u64;
    let panels = (rayon::current_num_threads() * l * ROWS * A * 4) as u64;
    2 * tri + resid + 2 * (n * l) as u64 + panels
}

/// Multiply-accumulates per iteration (forward + backward gathers).
pub fn estimate_macs_per_iteration(n: usize, l: usize) -> u64 {
    2 * (n as u64) * (l as u64) * (l as u64) * A as u64
}

/// Fitted MRF.
#[derive(Debug, Clone)]
pub struct Mrf {
    pub l: usize,
    /// One-body terms, `l * 20`.
    pub v: Vec<f32>,
    /// Upper-triangle blocks of `W_tmp` (so `W = 2·w_tmp`), `n_blocks(l) * 400`.
    pub w_tmp: Vec<f32>,
}

impl Mrf {
    /// Symmetrised coupling `W[i, a, j, b]` (0 on the diagonal blocks).
    #[inline]
    pub fn w(&self, i: usize, a: usize, j: usize, b: usize) -> f32 {
        use std::cmp::Ordering::*;
        match i.cmp(&j) {
            Less => 2.0 * self.w_tmp[block_index(self.l, i, j) * BLOCK + a * A + b],
            Greater => 2.0 * self.w_tmp[block_index(self.l, j, i) * BLOCK + b * A + a],
            Equal => 0.0,
        }
    }

    /// Frobenius norm of each `W[i, :, j, :]`, as a dense symmetric `l × l` matrix.
    pub fn frobenius_norms(&self) -> Vec<f64> {
        let l = self.l;
        let mut out = vec![0f64; l * l];
        for p in 0..l {
            for q in p + 1..l {
                let blk = &self.w_tmp[block_index(l, p, q) * BLOCK..][..BLOCK];
                let ss: f64 = blk.iter().map(|&x| (2.0 * x as f64).powi(2)).sum();
                let norm = ss.sqrt();
                out[p * l + q] = norm;
                out[q * l + p] = norm;
            }
        }
        out
    }
}

/// Initial one-body terms: log weighted frequencies + pseudo count, centred per
/// column when `lam_v > 0` (as in the CLI).
pub fn init_v(msa: &ModelMsa, opts: &GremlinOptions) -> Vec<f32> {
    let (n, l) = (msa.n, msa.l);
    let pseudo = 0.01 * msa.neff.ln();
    let mut freq = vec![0f64; l * A];
    for s in 0..n {
        let w = msa.weights[s] as f64;
        for i in 0..l {
            let x = msa.states[s * l + i];
            if x != GAP {
                freq[i * A + x as usize] += w;
            }
        }
    }
    let mut v: Vec<f32> = freq.iter().map(|&f| (f + pseudo).ln() as f32).collect();
    if opts.lam_v > 0.0 {
        for row in v.as_chunks_mut::<A>().0 {
            let mean = row.iter().map(|&x| x as f64).sum::<f64>() / A as f64;
            row.iter_mut().for_each(|x| *x = (*x as f64 - mean) as f32);
        }
    }
    v
}

/// Regularisation gradient coefficients `(reg_v, reg_w)` such that
/// `g_v += reg_v·v` and `g_w_tmp += reg_w·w_tmp`.
pub fn reg_coefficients(l: usize, neff: f64, opts: &GremlinOptions) -> (f32, f32) {
    let scale = ((l - 1) * A) as f64;
    (
        (2.0 * opts.lam_v / neff) as f32,
        (4.0 * opts.lam_w * scale / neff) as f32,
    )
}

/// Per-iteration progress report. Return `false` to cancel.
pub type Progress<'a> = dyn FnMut(usize, f64) -> bool + 'a;

/// Fit GREMLIN. Returns `None` if cancelled via `progress`.
pub fn fit(msa: &ModelMsa, opts: &GremlinOptions, progress: &mut Progress) -> Option<Mrf> {
    let (n, l) = (msa.n, msa.l);
    let neff = msa.neff;
    let nb = n_blocks(l);

    // Column-major copy for the backward pass (contiguous over sequences).
    let mut states_t = vec![GAP; l * n];
    for s in 0..n {
        for i in 0..l {
            states_t[i * n + s] = msa.states[s * l + i];
        }
    }
    let wn: Vec<f32> = msa
        .weights
        .iter()
        .map(|&w| (w as f64 / neff) as f32)
        .collect();

    let mut v = init_v(msa, opts);

    let mut w_tmp = vec![0f32; nb * BLOCK];
    let mut m_w = vec![0f32; nb * BLOCK];
    let mut m_v = vec![0f32; l * A];
    let (mut vt_w, mut vt_v) = (0f64, 0f64);
    let mut resid = vec![0f32; l * n * A];

    // d(L2_W/neff)/dW_tmp = 2·lam_w·scale·W/neff = 4·lam_w·scale·W_tmp/neff
    let scale = ((l - 1) * A) as f64;
    let (reg_v, reg_w) = reg_coefficients(l, neff, opts);

    let mut prof = Profiler::default();
    for it in 0..opts.iterations {
        prof.start();
        let pll_loss = forward(&msa.states, n, l, &v, &w_tmp, &wn, &mut resid);
        prof.lap(0);

        // V: gradient, Adam.
        let mut g_v = vec![0f64; l * A];
        resid
            .par_chunks(n * A)
            .zip(g_v.par_chunks_mut(A))
            .for_each(|(rj, gj)| {
                for r in rj.as_chunks::<A>().0 {
                    for b in 0..A {
                        gj[b] += r[b] as f64;
                    }
                }
            });
        let mut ss_v = 0f64;
        for k in 0..l * A {
            let g = g_v[k] + reg_v as f64 * v[k] as f64;
            ss_v += g * g;
            m_v[k] = (B1 * m_v[k] as f64 + (1.0 - B1) * g) as f32;
        }

        // W: fused backward + first-moment update.
        prof.lap(1);
        let ss_w_upper = backward_update_m(&states_t, n, l, &resid, &w_tmp, &mut m_w, reg_w);
        prof.lap(2);
        // Every upper block appears twice in the full tensor.
        let ss_w = 2.0 * ss_w_upper;

        vt_v = B2 * vt_v + (1.0 - B2) * ss_v;
        vt_w = B2 * vt_w + (1.0 - B2) * ss_w;
        let step_v = (opts.learning_rate / (vt_v.sqrt() + EPS)) as f32;
        let step_w = (opts.learning_rate / (vt_w.sqrt() + EPS)) as f32;

        // Regularisation part of the loss at the pre-step parameters.
        let sum_v2: f64 = v.iter().map(|&x| (x as f64).powi(2)).sum();
        let sum_wt2: f64 = w_tmp.par_iter().map(|&x| (x as f64).powi(2)).sum();
        // full ΣW² = 2 blocks · (2·w_tmp)² = 8·Σ w_tmp²
        let loss =
            pll_loss + (opts.lam_v * sum_v2 + 0.5 * opts.lam_w * scale * 8.0 * sum_wt2) / neff;

        v.iter_mut().zip(&m_v).for_each(|(x, &m)| *x -= step_v * m);
        w_tmp
            .par_chunks_mut(1 << 16)
            .zip(m_w.par_chunks(1 << 16))
            .for_each(|(w, m)| w.iter_mut().zip(m).for_each(|(x, &mm)| *x -= step_w * mm));

        prof.lap(3);
        if !progress(it + 1, loss * neff) {
            return None;
        }
    }
    prof.report();

    Some(Mrf { l, v, w_tmp })
}

/// Optional per-phase timing (native only; set `EVOGUIDE_PROFILE=1`).
#[derive(Default)]
struct Profiler {
    #[cfg(not(target_arch = "wasm32"))]
    t: Option<std::time::Instant>,
    #[cfg(not(target_arch = "wasm32"))]
    secs: [f64; 4],
}

impl Profiler {
    #[cfg(not(target_arch = "wasm32"))]
    fn start(&mut self) {
        self.t = Some(std::time::Instant::now());
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn lap(&mut self, k: usize) {
        if let Some(t) = self.t.replace(std::time::Instant::now()) {
            self.secs[k] += t.elapsed().as_secs_f64();
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn report(&self) {
        if std::env::var_os("EVOGUIDE_PROFILE").is_some() {
            let s = self.secs;
            eprintln!(
                "profile: forward {:.2}s, v-grad {:.2}s, backward {:.2}s, update {:.2}s",
                s[0], s[1], s[2], s[3]
            );
        }
    }
    #[cfg(target_arch = "wasm32")]
    fn start(&mut self) {}
    #[cfg(target_arch = "wasm32")]
    fn lap(&mut self, _k: usize) {}
    #[cfg(target_arch = "wasm32")]
    fn report(&self) {}
}

/// Build the forward panel for target column `j`: row `(i, a)` holds
/// `W[i, a, j, :]` (20 floats); gap rows and `i == j` rows are zero.
fn build_panel(panel: &mut [f32], w_tmp: &[f32], l: usize, j: usize) {
    for i in 0..l {
        let rows = &mut panel[i * ROWS * A..(i + 1) * ROWS * A];
        if i == j {
            rows.fill(0.0);
            continue;
        }
        if i < j {
            let blk = &w_tmp[block_index(l, i, j) * BLOCK..][..BLOCK];
            for (dst, src) in rows[..BLOCK].iter_mut().zip(blk) {
                *dst = 2.0 * src;
            }
        } else {
            let blk = &w_tmp[block_index(l, j, i) * BLOCK..][..BLOCK];
            for a in 0..A {
                for b in 0..A {
                    rows[a * A + b] = 2.0 * blk[b * A + a];
                }
            }
        }
        rows[BLOCK..].fill(0.0);
    }
}

/// Forward pass. Writes weighted residuals `R[j][s][b] = w_s/neff · (p_b − 1[b = x_sj])`
/// (zero where `x_sj` is a gap) and returns the weighted negative pseudo-log-likelihood.
fn forward(
    states: &[u8],
    n: usize,
    l: usize,
    v: &[f32],
    w_tmp: &[f32],
    wn: &[f32],
    resid: &mut [f32],
) -> f64 {
    resid
        .par_chunks_mut(n * A)
        .enumerate()
        .map_init(
            || vec![0f32; l * ROWS * A],
            |panel, (j, rj)| {
                build_panel(panel, w_tmp, l, j);
                let vj: &[f32; A] = v[j * A..(j + 1) * A].try_into().unwrap();
                let mut loss = 0f64;
                for s in 0..n {
                    let row = &states[s * l..(s + 1) * l];
                    let out: &mut [f32; A] = (&mut rj[s * A..(s + 1) * A]).try_into().unwrap();
                    let t = row[j];
                    if t == GAP {
                        out.fill(0.0);
                        continue;
                    }
                    let mut acc = *vj;
                    for (i, &x) in row.iter().enumerate() {
                        let p: &[f32; A] = panel[(i * ROWS + x as usize) * A..][..A]
                            .try_into()
                            .unwrap();
                        for b in 0..A {
                            acc[b] += p[b];
                        }
                    }
                    let mx = acc.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                    let mut z = 0f32;
                    for b in 0..A {
                        let e = (acc[b] - mx).exp();
                        out[b] = e;
                        z += e;
                    }
                    let lse = mx + z.ln();
                    let w = wn[s];
                    let inv = w / z;
                    for b in 0..A {
                        // Flush would-be denormals to zero (as TF's FTZ/DAZ CPU mode
                        // does). Denormal operands make the backward adds ~50× slower
                        // and WebAssembly has no FTZ mode.
                        let r = out[b] * inv;
                        out[b] = if r.abs() < f32::MIN_POSITIVE { 0.0 } else { r };
                    }
                    out[t as usize] -= w;
                    loss += w as f64 * (lse - acc[t as usize]) as f64;
                }
                loss
            },
        )
        .sum()
}

/// Backward pass fused with the Adam first-moment update. For every block
/// `(p, q)`, `g[a][b] = Σ_s 1[x_sp=a]·R[q][s][b] + 1[x_sq=b]·R[p][s][a] + reg·w_tmp`,
/// then `m ← β₁m + (1−β₁)g`. Returns `Σ g²` over upper blocks.
///
/// Work is split into `TILE × TILE` tiles of blocks so that each residual row
/// `R[i][s]` is streamed from memory once per tile and reused `TILE` times.
fn backward_update_m(
    states_t: &[u8],
    n: usize,
    l: usize,
    resid: &[f32],
    w_tmp: &[f32],
    m_w: &mut [f32],
    reg_w: f32,
) -> f64 {
    const ACC: usize = ROWS * A;
    let nt = l.div_ceil(TILE);
    let tiles: Vec<(usize, usize)> = (0..nt)
        .flat_map(|pt| (pt..nt).map(move |qt| (pt, qt)))
        .collect();
    let m_ptr = SyncPtr(m_w.as_mut_ptr());

    tiles
        .into_par_iter()
        .map_init(
            || vec![0f32; TILE * TILE * 2 * ACC],
            |acc, (pt, qt)| {
                let ps: Vec<usize> = (pt * TILE..((pt + 1) * TILE).min(l)).collect();
                let qs: Vec<usize> = (qt * TILE..((qt + 1) * TILE).min(l)).collect();
                acc.fill(0.0);
                let mut xp = [0usize; TILE];
                let mut xq = [0usize; TILE];
                for s in 0..n {
                    for (k, &p) in ps.iter().enumerate() {
                        xp[k] = states_t[p * n + s] as usize;
                    }
                    for (k, &q) in qs.iter().enumerate() {
                        xq[k] = states_t[q * n + s] as usize;
                    }
                    for (kp, &p) in ps.iter().enumerate() {
                        let rps: &[f32; A] = resid[(p * n + s) * A..][..A].try_into().unwrap();
                        for (kq, &q) in qs.iter().enumerate() {
                            if q <= p {
                                continue;
                            }
                            let rqs: &[f32; A] = resid[(q * n + s) * A..][..A].try_into().unwrap();
                            let base = (kp * TILE + kq) * 2 * ACC;
                            add20(
                                (&mut acc[base + xp[kp] * A..][..A]).try_into().unwrap(),
                                rqs,
                            );
                            add20(
                                (&mut acc[base + ACC + xq[kq] * A..][..A])
                                    .try_into()
                                    .unwrap(),
                                rps,
                            );
                        }
                    }
                }
                let mut ss = 0f64;
                for (kp, &p) in ps.iter().enumerate() {
                    for (kq, &q) in qs.iter().enumerate() {
                        if q <= p {
                            continue;
                        }
                        let base = (kp * TILE + kq) * 2 * ACC;
                        let (g1, g2) = acc[base..base + 2 * ACC].split_at(ACC);
                        let bi = block_index(l, p, q);
                        let wblk = &w_tmp[bi * BLOCK..][..BLOCK];
                        // SAFETY: each block (p, q) belongs to exactly one tile, so the
                        // 400-element ranges written here are disjoint across threads.
                        let mblk = unsafe {
                            std::slice::from_raw_parts_mut(m_ptr.get().add(bi * BLOCK), BLOCK)
                        };
                        for a in 0..A {
                            for b in 0..A {
                                let g = g1[a * A + b] + g2[b * A + a] + reg_w * wblk[a * A + b];
                                ss += (g as f64) * (g as f64);
                                let m = &mut mblk[a * A + b];
                                *m = (B1 as f32) * *m + (1.0 - B1 as f32) * g;
                            }
                        }
                    }
                }
                ss
            },
        )
        .sum()
}

/// `dst += src` for one 20-state row. A separate function so LLVM sees the
/// arguments as non-aliasing and emits packed SIMD (it would not inline).
#[inline(always)]
fn add20(dst: &mut [f32; A], src: &[f32; A]) {
    let mut t = *dst;
    for c in 0..A {
        t[c] += src[c];
    }
    *dst = t;
}

#[derive(Clone, Copy)]
struct SyncPtr(*mut f32);
// SAFETY: used only for disjoint writes (see `backward_update_m`).
unsafe impl Send for SyncPtr {}
unsafe impl Sync for SyncPtr {}
impl SyncPtr {
    #[inline]
    fn get(self) -> *mut f32 {
        self.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Full loss (PLL + regularisation) at given parameters, via the forward pass.
    #[allow(clippy::too_many_arguments)]
    fn total_loss(
        states: &[u8],
        n: usize,
        l: usize,
        wn: &[f32],
        v: &[f32],
        w_tmp: &[f32],
        neff: f64,
        o: &GremlinOptions,
    ) -> f64 {
        let mut resid = vec![0f32; l * n * A];
        let pll = forward(states, n, l, v, w_tmp, wn, &mut resid);
        let scale = ((l - 1) * A) as f64;
        let v2: f64 = v.iter().map(|&x| (x as f64).powi(2)).sum();
        let w2: f64 = w_tmp.iter().map(|&x| (x as f64).powi(2)).sum();
        pll + (o.lam_v * v2 + 0.5 * o.lam_w * scale * 8.0 * w2) / neff
    }

    #[test]
    fn fused_gradient_matches_finite_differences() {
        // Deterministic pseudo-random small problem with gaps.
        let (n, l) = (9usize, 5usize);
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as f64) / ((1u64 << 31) as f64)
        };
        let states: Vec<u8> = (0..n * l)
            .map(|_| {
                if rnd() < 0.1 {
                    GAP
                } else {
                    (rnd() * 20.0) as u8 % 20
                }
            })
            .collect();
        let weights: Vec<f32> = (0..n).map(|_| 0.3 + rnd() as f32).collect();
        let neff: f64 = weights.iter().map(|&w| w as f64).sum();
        let wn: Vec<f32> = weights.iter().map(|&w| (w as f64 / neff) as f32).collect();
        let v: Vec<f32> = (0..l * A).map(|_| (rnd() - 0.5) as f32).collect();
        let mut w_tmp: Vec<f32> = (0..n_blocks(l) * BLOCK)
            .map(|_| ((rnd() - 0.5) * 0.4) as f32)
            .collect();
        let o = GremlinOptions {
            lam_v: 0.02,
            lam_w: 0.03,
            iterations: 1,
            learning_rate: 1.0,
        };

        let mut states_t = vec![0u8; l * n];
        for s in 0..n {
            for i in 0..l {
                states_t[i * n + s] = states[s * l + i];
            }
        }
        let mut resid = vec![0f32; l * n * A];
        forward(&states, n, l, &v, &w_tmp, &wn, &mut resid);
        let reg_w = (4.0 * o.lam_w * ((l - 1) * A) as f64 / neff) as f32;
        let mut m = vec![0f32; w_tmp.len()];
        backward_update_m(&states_t, n, l, &resid, &w_tmp, &mut m, reg_w);
        // m = (1-β1)·g from zero.
        let g_upper: Vec<f64> = m.iter().map(|&x| x as f64 / (1.0 - B1)).collect();

        let eps = 1e-3f32;
        for &k in &[0usize, 17, BLOCK + 3, 3 * BLOCK + 399, 7 * BLOCK + 210] {
            let orig = w_tmp[k];
            w_tmp[k] = orig + eps;
            let up = total_loss(&states, n, l, &wn, &v, &w_tmp, neff, &o);
            w_tmp[k] = orig - eps;
            let lo = total_loss(&states, n, l, &wn, &v, &w_tmp, neff, &o);
            w_tmp[k] = orig;
            // Perturbing a stored upper block moves both W_tmp[p,a,q,b] and its mirror,
            // so the numeric derivative is 2× the per-entry TF gradient.
            let numeric = (up - lo) / (2.0 * eps as f64) / 2.0;
            assert!(
                (numeric - g_upper[k]).abs() < 2e-3,
                "k={k}: numeric {numeric} vs analytic {}",
                g_upper[k]
            );
        }
    }

    #[test]
    fn block_indexing_is_dense_and_ordered() {
        let l = 7;
        let mut expect = 0;
        for p in 0..l {
            for q in p + 1..l {
                assert_eq!(block_index(l, p, q), expect);
                expect += 1;
            }
        }
        assert_eq!(expect, n_blocks(l));
    }
}
