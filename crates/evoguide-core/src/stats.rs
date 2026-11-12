//! Statistics helpers: SciPy-compatible Box-Cox and z-scores.

/// SciPy `stats.boxcox_llf`.
pub fn boxcox_llf(lmb: f64, logx: &[f64], sum_log: f64) -> f64 {
    let n = logx.len() as f64;
    let var = if lmb == 0.0 {
        variance(logx.iter().copied())
    } else {
        // var(x^λ/λ); shift by the max exponent for stability.
        let mx = logx.iter().fold(f64::NEG_INFINITY, |m, &v| m.max(lmb * v));
        let scaled = logx.iter().map(|&v| (lmb * v - mx).exp());
        let var_scaled = variance(scaled);
        if var_scaled <= 0.0 {
            return f64::NEG_INFINITY;
        }
        return (lmb - 1.0) * sum_log
            - n / 2.0 * (var_scaled.ln() + 2.0 * mx - 2.0 * lmb.abs().ln());
    };
    (lmb - 1.0) * sum_log - n / 2.0 * var.ln()
}

fn variance(it: impl Iterator<Item = f64> + Clone) -> f64 {
    let (mut n, mut mean, mut m2) = (0f64, 0f64, 0f64);
    for x in it {
        n += 1.0;
        let d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
    }
    if n == 0.0 {
        0.0
    } else {
        m2 / n
    }
}

/// SciPy `optimize.bracket` (golden-section expansion with parabolic steps).
fn bracket(f: &impl Fn(f64) -> f64, mut xa: f64, mut xb: f64) -> (f64, f64, f64, f64, f64, f64) {
    const GOLD: f64 = 1.618034;
    const GROW_LIMIT: f64 = 110.0;
    const VERY_SMALL: f64 = 1e-21;
    let (mut fa, mut fb) = (f(xa), f(xb));
    if fa < fb {
        std::mem::swap(&mut xa, &mut xb);
        std::mem::swap(&mut fa, &mut fb);
    }
    let mut xc = xb + GOLD * (xb - xa);
    let mut fc = f(xc);
    let mut iter = 0;
    while fc < fb && iter < 1000 {
        iter += 1;
        let tmp1 = (xb - xa) * (fb - fc);
        let tmp2 = (xb - xc) * (fb - fa);
        let val = tmp2 - tmp1;
        let denom = if val.abs() < VERY_SMALL {
            2.0 * VERY_SMALL
        } else {
            2.0 * val
        };
        let mut w = xb - ((xb - xc) * tmp2 - (xb - xa) * tmp1) / denom;
        let wlim = xb + GROW_LIMIT * (xc - xb);
        let mut fw;
        if (w - xc) * (xb - w) > 0.0 {
            fw = f(w);
            if fw < fc {
                xa = xb;
                xb = w;
                fa = fb;
                fb = fw;
                break;
            } else if fw > fb {
                xc = w;
                fc = fw;
                break;
            }
            w = xc + GOLD * (xc - xb);
            fw = f(w);
        } else if (w - wlim) * (wlim - xc) >= 0.0 {
            w = wlim;
            fw = f(w);
        } else if (w - wlim) * (xc - w) > 0.0 {
            fw = f(w);
            if fw < fc {
                xb = xc;
                xc = w;
                w = xc + GOLD * (xc - xb);
                fb = fc;
                fc = fw;
                fw = f(w);
            }
        } else {
            w = xc + GOLD * (xc - xb);
            fw = f(w);
        }
        xa = xb;
        xb = xc;
        xc = w;
        fa = fb;
        fb = fc;
        fc = fw;
    }
    (xa, xb, xc, fa, fb, fc)
}

/// Brent minimisation (SciPy `optimize.brent`, tol = 1.48e-8).
fn brent(f: impl Fn(f64) -> f64, brack: (f64, f64)) -> f64 {
    const TOL: f64 = 1.48e-8;
    const CG: f64 = 0.381_966_0;
    const MINTOL: f64 = 1.0e-11;
    let (xa, xb, xc, _, fb, _) = bracket(&f, brack.0, brack.1);
    let (mut x, mut w, mut v) = (xb, xb, xb);
    let (mut fx, mut fw, mut fv) = (fb, fb, fb);
    let (mut a, mut b) = if xa < xc { (xa, xc) } else { (xc, xa) };
    let mut deltax: f64 = 0.0;
    let mut rat: f64 = 0.0;
    for _ in 0..500 {
        let tol1 = TOL * x.abs() + MINTOL;
        let tol2 = 2.0 * tol1;
        let xmid = 0.5 * (a + b);
        if (x - xmid).abs() < (tol2 - 0.5 * (b - a)) {
            break;
        }
        if deltax.abs() <= tol1 {
            deltax = if x >= xmid { a - x } else { b - x };
            rat = CG * deltax;
        } else {
            let tmp1 = (x - w) * (fx - fv);
            let mut tmp2 = (x - v) * (fx - fw);
            let mut p = (x - v) * tmp2 - (x - w) * tmp1;
            tmp2 = 2.0 * (tmp2 - tmp1);
            if tmp2 > 0.0 {
                p = -p;
            }
            tmp2 = tmp2.abs();
            let dx_temp = deltax;
            deltax = rat;
            if p > tmp2 * (a - x) && p < tmp2 * (b - x) && p.abs() < (0.5 * tmp2 * dx_temp).abs() {
                rat = p / tmp2;
                let u = x + rat;
                if (u - a) < tol2 || (b - u) < tol2 {
                    rat = if xmid - x >= 0.0 { tol1 } else { -tol1 };
                }
            } else {
                deltax = if x >= xmid { a - x } else { b - x };
                rat = CG * deltax;
            }
        }
        let u = if rat.abs() < tol1 {
            if rat >= 0.0 {
                x + tol1
            } else {
                x - tol1
            }
        } else {
            x + rat
        };
        let fu = f(u);
        if fu > fx {
            if u < x {
                a = u
            } else {
                b = u
            }
            if fu <= fw || w == x {
                v = w;
                w = u;
                fv = fw;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        } else {
            if u >= x {
                a = x
            } else {
                b = x
            }
            v = w;
            w = x;
            x = u;
            fv = fw;
            fw = fx;
            fx = fu;
        }
    }
    x
}

/// `scipy.stats.boxcox(x - min(x) + 1)[0]`, then z-scored (population std),
/// i.e. `coevo_analysis.normalize`.
pub fn boxcox_zscore(values: &[f64]) -> Vec<f64> {
    if values.is_empty() {
        return Vec::new();
    }
    let mn = values.iter().copied().fold(f64::INFINITY, f64::min);
    let logx: Vec<f64> = values.iter().map(|&v| (v - mn + 1.0).ln()).collect();
    let sum_log: f64 = logx.iter().sum();
    let lmb = brent(|l| -boxcox_llf(l, &logx, sum_log), (-2.0, 2.0));
    let y: Vec<f64> = if lmb == 0.0 {
        logx
    } else {
        logx.iter().map(|&lx| (lmb * lx).exp_m1() / lmb).collect()
    };
    zscore(&y)
}

/// `(x − mean) / std` with population std; zeros if std is 0.
pub fn zscore(y: &[f64]) -> Vec<f64> {
    let n = y.len() as f64;
    let mean = y.iter().sum::<f64>() / n;
    let std = (y.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / n).sqrt();
    if std == 0.0 || !std.is_finite() {
        return vec![0.0; y.len()];
    }
    y.iter().map(|&v| (v - mean) / std).collect()
}

/// Average-product-corrected matrix (dense `l × l`, symmetric, diag included as in
/// the CLI's `get_mtx`).
pub fn apc(raw: &[f64], l: usize) -> Vec<f64> {
    let row: Vec<f64> = (0..l)
        .map(|i| raw[i * l..(i + 1) * l].iter().sum())
        .collect();
    let total: f64 = row.iter().sum();
    let mut out = vec![0f64; l * l];
    if total == 0.0 {
        return out;
    }
    for i in 0..l {
        for j in 0..l {
            out[i * l + j] = raw[i * l + j] - row[i] * row[j] / total;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boxcox_lambda_matches_scipy() {
        // scipy 1.14: stats.boxcox([1,2,3,4,5,10,20])[1] == -0.09336680157072215
        let x = [1.0, 2.0, 3.0, 4.0, 5.0, 10.0, 20.0];
        let logx: Vec<f64> = x.iter().map(|v: &f64| v.ln()).collect();
        let s: f64 = logx.iter().sum();
        let lmb = brent(|l| -boxcox_llf(l, &logx, s), (-2.0, 2.0));
        assert!(
            (lmb - (-0.093_366_801_570_722_15)).abs() < 1e-6,
            "lambda {lmb}"
        );
    }
}
