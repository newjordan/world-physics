//! A small linear-programme solver for the planner: `min c.x  s.t.  A x = b, x >= 0`, by the two-phase tableau simplex.
//!
//! A planning problem is badly behaved: most balance rows have a zero right side (so most pivots are degenerate), and one
//! recipe may move 53,570 moles of steam while another moves two of something. So:
//! - columns and rows are scaled to unit largest entries first, and the answer is scaled back;
//! - the entering column is Dantzig's (the most negative reduced cost), falling back to Bland's (the lowest index, which cannot
//!   cycle) while the pivots are degenerate;
//! - every `REFACTOR` pivots the tableau is rebuilt from the original columns by Gauss-Jordan elimination of the current basis
//!   (partial pivoting), so rounding does not pile up.
//!
//! The planner's problems have a few hundred columns and under two hundred rows, so the dense tableau is cheap.

const EPS: f64 = 1e-9;
/// The smallest element a pivot may be.
const PIVOT_TOL: f64 = 1e-9;
/// Pivots between rebuilds of the tableau.
const REFACTOR: usize = 25;

/// A solution: the variables and the objective.
#[derive(Clone, Debug)]
pub struct Solution {
    pub x: Vec<f64>,
    pub obj: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LpError {
    Infeasible,
    Unbounded,
    /// The iteration limit: the rounding of a badly scaled problem.
    Stalled,
}

/// Solve `min c.x` subject to the rows `a[i].x = b[i]`, `x >= 0`. A negative `b[i]` flips its row.
pub fn solve(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, LpError> {
    let (m, n) = (a.len(), c.len());
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    let mut cs = c.to_vec();
    let mut col = vec![1.0f64; n];
    for j in 0..n {
        let mx = (0..m).map(|i| a[i][j].abs()).fold(0.0, f64::max);
        if mx > 0.0 {
            col[j] = mx;
            for row in a.iter_mut() {
                row[j] /= mx;
            }
            cs[j] /= mx;
        }
    }
    for i in 0..m {
        let mx = a[i].iter().fold(0.0f64, |x, y| x.max(y.abs()));
        if mx > 0.0 {
            for v in a[i].iter_mut() {
                *v /= mx;
            }
            b[i] /= mx;
        }
    }
    // a tie-breaker the scaling does not shrink: a millionth of a cost unit for every scaled unit, so that a zero-cost loop
    // (burn sulphur, make it again) is never run for nothing
    for v in cs.iter_mut() {
        *v += 1e-6;
    }
    let sol = solve_scaled(&a, &b, &cs)?;
    let x: Vec<f64> = sol.x.iter().zip(&col).map(|(x, s)| x / s).collect();
    let obj = x.iter().zip(c).map(|(a, b)| a * b).sum();
    Ok(Solution { x, obj })
}

/// The problem as the tableau starts from it (rows flipped to a non-negative right side, an artificial to each row).
struct Orig {
    /// m x (n + m).
    a: Vec<Vec<f64>>,
    b: Vec<f64>,
}

fn solve_scaled(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, LpError> {
    let (m, n) = (a.len(), c.len());
    let w = n + m + 1; // columns: n variables, m artificials, the right side
    let mut t = vec![vec![0.0f64; w]; m + 1];
    let mut orig = Orig { a: vec![vec![0.0; n + m]; m], b: vec![0.0; m] };
    for i in 0..m {
        let s = if b[i] < 0.0 { -1.0 } else { 1.0 };
        for j in 0..n {
            t[i][j] = s * a[i][j];
            orig.a[i][j] = t[i][j];
        }
        t[i][n + i] = 1.0;
        orig.a[i][n + i] = 1.0;
        t[i][w - 1] = s * b[i];
        orig.b[i] = t[i][w - 1];
    }
    let mut basis: Vec<usize> = (0..m).map(|i| n + i).collect();

    // phase 1: minimise the sum of the artificials
    let mut cost1 = vec![0.0; n + m];
    for v in cost1[n..].iter_mut() {
        *v = 1.0;
    }
    reduce(&mut t, &basis, &cost1, m);
    run(&mut t, &mut basis, m, n + m, &orig, &cost1)?;
    if -t[m][w - 1] > 1e-6 {
        return Err(LpError::Infeasible);
    }
    // drive the artificials out of the basis where a real column can take their place (else the row is redundant)
    for i in 0..m {
        if basis[i] >= n {
            if let Some(j) = (0..n).find(|&j| t[i][j].abs() > 1e-7) {
                pivot(&mut t, &mut basis, i, j);
            }
        }
    }
    // phase 2: the real objective; the artificials stay out
    let mut cost2 = vec![0.0; n + m];
    cost2[..n].copy_from_slice(c);
    refactor(&orig, &basis, &mut t);
    reduce(&mut t, &basis, &cost2, m);
    run(&mut t, &mut basis, m, n, &orig, &cost2)?;
    let mut x = vec![0.0; n];
    for i in 0..m {
        if basis[i] < n {
            x[basis[i]] = t[i][w - 1].max(0.0);
        }
    }
    let obj = x.iter().zip(c).map(|(a, b)| a * b).sum();
    Ok(Solution { x, obj })
}

/// Set the objective row from a cost vector and the basis: `c_j - c_B B^-1 a_j`.
fn reduce(t: &mut [Vec<f64>], basis: &[usize], cost: &[f64], m: usize) {
    let w = t[0].len();
    for j in 0..w {
        t[m][j] = if j < cost.len() { cost[j] } else { 0.0 };
    }
    for i in 0..m {
        let k = cost[basis[i]];
        if k != 0.0 {
            for j in 0..w {
                t[m][j] -= k * t[i][j];
            }
        }
    }
}

/// Rebuild the tableau rows from the original columns for `basis`: Gauss-Jordan on `[B | A | b]`. If the basis is singular
/// to rounding the tableau is left as it is.
fn refactor(orig: &Orig, basis: &[usize], t: &mut [Vec<f64>]) {
    let m = basis.len();
    let nc = orig.a[0].len();
    let w = m + nc + 1;
    let mut g = vec![vec![0.0f64; w]; m];
    for i in 0..m {
        for (k, &bj) in basis.iter().enumerate() {
            g[i][k] = orig.a[i][bj];
        }
        g[i][m..m + nc].copy_from_slice(&orig.a[i]);
        g[i][w - 1] = orig.b[i];
    }
    for k in 0..m {
        let p = (k..m).max_by(|&x, &y| g[x][k].abs().partial_cmp(&g[y][k].abs()).unwrap()).unwrap();
        if g[p][k].abs() < 1e-11 {
            return;
        }
        g.swap(k, p);
        let d = g[k][k];
        for v in g[k].iter_mut() {
            *v /= d;
        }
        let pr = g[k].clone();
        for (i, row) in g.iter_mut().enumerate() {
            if i != k {
                let f = row[k];
                if f != 0.0 {
                    for (v, p) in row.iter_mut().zip(&pr) {
                        *v -= f * p;
                    }
                    row[k] = 0.0;
                }
            }
        }
    }
    // row k of g is now the row of the basic variable basis[k]
    for k in 0..m {
        t[k][..nc].copy_from_slice(&g[k][m..m + nc]);
        let last = t[k].len() - 1;
        t[k][last] = g[k][w - 1].max(0.0);
    }
}

/// Iterate the simplex over the first `ncols` columns until no column improves: Dantzig's rule (the most negative reduced
/// cost enters, the largest pivot among ties leaves), falling back to Bland's while the steps are degenerate.
fn run(t: &mut [Vec<f64>], basis: &mut [usize], m: usize, ncols: usize, orig: &Orig, cost: &[f64]) -> Result<(), LpError> {
    let w = t[0].len();
    let mut stalled = 0usize;
    let mut since = 0usize;
    for _ in 0..2_000_000 {
        if since >= REFACTOR {
            since = 0;
            refactor(orig, basis, t);
            reduce(t, basis, cost, m);
        }
        let bland = stalled > 30;
        let enter = if bland {
            (0..ncols).find(|&j| t[m][j] < -EPS)
        } else {
            (0..ncols).filter(|&j| t[m][j] < -EPS).min_by(|&a, &b| t[m][a].partial_cmp(&t[m][b]).unwrap())
        };
        let Some(j) = enter else { return Ok(()) };
        // the ratio test: the smallest ratio; ties to the lowest basic index (Bland) or the largest pivot (Dantzig)
        let mut best: Option<(f64, usize)> = None; // (ratio, row)
        for i in 0..m {
            if t[i][j] > PIVOT_TOL {
                let r = t[i][w - 1].max(0.0) / t[i][j];
                let better = match best {
                    None => true,
                    Some((br, bi)) => r < br - 1e-12 || (r <= br + 1e-12 && if bland { basis[i] < basis[bi] } else { t[i][j] > t[bi][j] }),
                };
                if better {
                    best = Some((r, i));
                }
            }
        }
        let Some((ratio, row)) = best else {
            // a stale tableau may only look unbounded: rebuild it and look again
            if since > 0 {
                since = REFACTOR;
                continue;
            }
            // on a fresh tableau a column that only rounding made attractive is dropped; a real ray is unbounded
            if t[m][j] > -1e-7 {
                t[m][j] = 0.0;
                continue;
            }
            return Err(LpError::Unbounded);
        };
        stalled = if ratio <= 1e-12 { stalled + 1 } else { 0 };
        pivot(t, basis, row, j);
        since += 1;
    }
    Err(LpError::Stalled)
}

fn pivot(t: &mut [Vec<f64>], basis: &mut [usize], row: usize, col: usize) {
    let w = t[0].len();
    let p = t[row][col];
    for j in 0..w {
        t[row][j] /= p;
    }
    let pr = t[row].clone();
    for (i, r) in t.iter_mut().enumerate() {
        if i == row {
            continue;
        }
        let f = r[col];
        if f != 0.0 {
            for j in 0..w {
                r[j] -= f * pr[j];
            }
            r[col] = 0.0;
        }
    }
    basis[row] = col;
}
