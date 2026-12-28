//! The pressure solve: the lid of the air holds the column's mass still, and the
//! push that does it is the solution of a variable-coefficient Poisson equation on
//! the grid, solved by conjugate gradients with a multigrid V-cycle as its
//! preconditioner. Periodic in both directions; a wall is a face of zero
//! conductance.
//!
//! The operator is A p = - sum over the four faces of B_f (p_nbr - p_c): symmetric
//! and positive semi-definite, its null space the constants, so the right-hand
//! side must sum to zero (it does: it is the divergence of a flux).

use super::par::{self, Cells};

/// Levels with fewer cells than this run on the calling thread (a call of the pool costs more than the work).
const PAR_MIN_CELLS: usize = 100_000;

#[derive(Clone)]
struct Level {
    nx: usize,
    ny: usize,
    /// Conductance of the face east and north of each cell.
    bx: Vec<f64>,
    by: Vec<f64>,
    /// Diagonal of A.
    diag: Vec<f64>,
}

impl Level {
    fn new(nx: usize, ny: usize, bx: Vec<f64>, by: Vec<f64>) -> Level {
        let mut l = Level { nx, ny, bx, by, diag: vec![0.0; nx * ny] };
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                let (w, s) = (l.west(i, j), l.south(i, j));
                l.diag[c] = l.bx[c] + l.bx[w] + l.by[c] + l.by[s];
            }
        }
        l
    }

    #[inline]
    fn west(&self, i: usize, j: usize) -> usize {
        j * self.nx + if i == 0 { self.nx - 1 } else { i - 1 }
    }

    #[inline]
    fn south(&self, i: usize, j: usize) -> usize {
        (if j == 0 { self.ny - 1 } else { j - 1 }) * self.nx + i
    }

    /// y = A x
    fn apply(&self, x: &[f64], y: &mut [f64], nt: usize) {
        let (nx, ny) = (self.nx, self.ny);
        let nt = if nx * ny >= PAR_MIN_CELLS { nt } else { 1 };
        let cy = Cells::new(y);
        par::chunks(nt, ny, |_, jlo, jhi| {
            for j in jlo..jhi {
                let (jn, js) = ((j + 1) % ny, if j == 0 { ny - 1 } else { j - 1 });
                for i in 0..nx {
                    let (ie, iw) = ((i + 1) % nx, if i == 0 { nx - 1 } else { i - 1 });
                    let c = j * nx + i;
                    let xc = x[c];
                    let v = self.bx[c] * (xc - x[j * nx + ie]) + self.bx[j * nx + iw] * (xc - x[j * nx + iw]) + self.by[c] * (xc - x[jn * nx + i]) + self.by[js * nx + i] * (xc - x[js * nx + i]);
                    // SAFETY: row j is written by the chunk that owns it
                    unsafe { cy.set(c, v) };
                }
            }
        });
    }

    /// One red-black Gauss-Seidel sweep for A x = b, colour `first` then the other.
    fn smooth(&self, x: &mut [f64], b: &[f64], reverse: bool, nt: usize) {
        let (nx, ny) = (self.nx, self.ny);
        let nt = if nx * ny >= PAR_MIN_CELLS { nt } else { 1 };
        let cx = Cells::new(x);
        for pass in 0..2 {
            let colour = if reverse { 1 - pass } else { pass };
            par::chunks(nt, ny, |_, jlo, jhi| {
                for j in jlo..jhi {
                    let (jn, js) = ((j + 1) % ny, if j == 0 { ny - 1 } else { j - 1 });
                    for i in 0..nx {
                        if (i + j) & 1 != colour {
                            continue;
                        }
                        let (ie, iw) = ((i + 1) % nx, if i == 0 { nx - 1 } else { i - 1 });
                        let c = j * nx + i;
                        let d = self.diag[c];
                        if d <= 0.0 {
                            continue;
                        }
                        // SAFETY: cells of this colour are written (by the chunk of their row) and read only the other colour's neighbours, which nobody writes in this pass
                        unsafe {
                            let s = self.bx[c] * cx.get(j * nx + ie) + self.bx[j * nx + iw] * cx.get(j * nx + iw) + self.by[c] * cx.get(jn * nx + i) + self.by[js * nx + i] * cx.get(js * nx + i);
                            cx.set(c, (b[c] + s) / d);
                        }
                    }
                }
            });
        }
    }
}

pub struct Poisson {
    levels: Vec<Level>,
    /// Scratch per level: solution, right-hand side, residual.
    xs: Vec<Vec<f64>>,
    bs: Vec<Vec<f64>>,
    rs: Vec<Vec<f64>>,
    /// CG vectors.
    r: Vec<f64>,
    z: Vec<f64>,
    p: Vec<f64>,
    ap: Vec<f64>,
    /// Threads the finest levels run on.
    pub threads: usize,
}

impl Poisson {
    /// `bx[c]` is the conductance between cell `c` and the cell east of it, `by[c]`
    /// to the cell north of it (row j + 1).
    pub fn new(nx: usize, ny: usize, bx: Vec<f64>, by: Vec<f64>) -> Poisson {
        let mut levels = vec![Level::new(nx, ny, bx, by)];
        loop {
            let l = levels.last().unwrap();
            if l.nx % 2 != 0 || l.ny % 2 != 0 || l.nx <= 6 || l.ny <= 6 {
                break;
            }
            let (cx, cy) = (l.nx / 2, l.ny / 2);
            let mut bx = vec![0.0; cx * cy];
            let mut by = vec![0.0; cx * cy];
            for j in 0..cy {
                for i in 0..cx {
                    let (fi, fj) = (2 * i, 2 * j);
                    // east face of the coarse cell = east faces of its two eastern fine cells,
                    // in parallel, over a doubled distance
                    bx[j * cx + i] = 0.5 * (l.bx[fj * l.nx + fi + 1] + l.bx[(fj + 1) * l.nx + fi + 1]);
                    by[j * cx + i] = 0.5 * (l.by[(fj + 1) * l.nx + fi] + l.by[(fj + 1) * l.nx + fi + 1]);
                }
            }
            let next = Level::new(cx, cy, bx, by);
            levels.push(next);
        }
        let n = nx * ny;
        let xs = levels.iter().map(|l| vec![0.0; l.nx * l.ny]).collect();
        let bs = levels.iter().map(|l| vec![0.0; l.nx * l.ny]).collect();
        let rs = levels.iter().map(|l| vec![0.0; l.nx * l.ny]).collect();
        Poisson { levels, xs, bs, rs, r: vec![0.0; n], z: vec![0.0; n], p: vec![0.0; n], ap: vec![0.0; n], threads: 1 }
    }

    pub fn size(&self) -> (usize, usize) {
        (self.levels[0].nx, self.levels[0].ny)
    }

    /// One V-cycle: z <- M^-1 r (zero initial guess).
    fn vcycle(&mut self, lev: usize) {
        let nl = self.levels.len();
        let nt = self.threads;
        // Work on the level's own scratch: xs[lev] solution (zeroed), bs[lev] rhs (set by caller).
        for v in self.xs[lev].iter_mut() {
            *v = 0.0;
        }
        if lev + 1 == nl {
            // coarsest: many sweeps
            let (l, x, b) = (&self.levels[lev], &mut self.xs[lev], &self.bs[lev]);
            for _ in 0..40 {
                l.smooth(x, b, false, nt);
                l.smooth(x, b, true, nt);
            }
            return;
        }
        {
            let (l, x, b) = (&self.levels[lev], &mut self.xs[lev], &self.bs[lev]);
            l.smooth(x, b, false, nt);
            l.smooth(x, b, false, nt);
        }
        // residual r = b - A x
        {
            let l = &self.levels[lev];
            let (xs, bs, rs) = (&self.xs[lev], &self.bs[lev], &mut self.rs[lev]);
            l.apply(xs, rs, nt);
            for (r, b) in rs.iter_mut().zip(bs.iter()) {
                *r = *b - *r;
            }
        }
        // restrict (sum of the four fine cells) to the coarse rhs
        {
            let (fx, fy) = (self.levels[lev].nx, self.levels[lev].ny);
            let cx = fx / 2;
            let (lo, hi) = self.bs.split_at_mut(lev + 1);
            let rf = &self.rs[lev];
            let bc = &mut hi[0];
            let _ = lo;
            for j in 0..fy / 2 {
                for i in 0..cx {
                    let (a, b2) = (2 * j * fx + 2 * i, (2 * j + 1) * fx + 2 * i);
                    bc[j * cx + i] = rf[a] + rf[a + 1] + rf[b2] + rf[b2 + 1];
                }
            }
        }
        self.vcycle(lev + 1);
        // prolong (piecewise constant) and add
        {
            let (fx, fy) = (self.levels[lev].nx, self.levels[lev].ny);
            let cx = fx / 2;
            let (lo, hi) = self.xs.split_at_mut(lev + 1);
            let xf = &mut lo[lev];
            let xc = &hi[0];
            for j in 0..fy {
                for i in 0..fx {
                    xf[j * fx + i] += xc[(j / 2) * cx + i / 2];
                }
            }
        }
        {
            let (l, x, b) = (&self.levels[lev], &mut self.xs[lev], &self.bs[lev]);
            l.smooth(x, b, true, nt);
            l.smooth(x, b, true, nt);
        }
    }

    /// Solve A p = b (b's mean is removed), starting from `p` as given. Returns
    /// the iterations used and the final residual norm over the norm of b. The sums are made in fixed blocks and added in order, so the answer is the
    /// same for any number of threads.
    pub fn solve(&mut self, b: &[f64], p: &mut [f64], tol: f64, max_iter: usize) -> (usize, f64) {
        let n = b.len();
        let nt = if n >= PAR_MIN_CELLS { self.threads } else { 1 };
        let mean = par::sum_blocks(1, n, |lo, hi| b[lo..hi].iter().sum::<f64>()) / n as f64;
        // r = b - A p
        {
            let mut ap = std::mem::take(&mut self.ap);
            self.levels[0].apply(p, &mut ap, nt);
            self.ap = ap;
        }
        let bnorm = par::sum_blocks(nt, n, |lo, hi| (lo..hi).map(|c| (b[c] - mean) * (b[c] - mean)).sum::<f64>()).sqrt();
        {
            let (r, ap) = (Cells::new(&mut self.r), &self.ap);
            par::chunks(nt, n, |_, lo, hi| {
                for c in lo..hi {
                    // SAFETY: own indices
                    unsafe { r.set(c, (b[c] - mean) - ap[c]) };
                }
            });
        }
        if bnorm == 0.0 {
            return (0, 0.0);
        }
        let dot = |a: &[f64], b: &[f64]| par::sum_blocks(nt, n, |lo, hi| (lo..hi).map(|c| a[c] * b[c]).sum::<f64>());
        let mut rnorm = dot(&self.r, &self.r).sqrt();
        if rnorm <= tol * bnorm {
            return (0, rnorm / bnorm);
        }
        // z = M^-1 r
        let precond = |s: &mut Poisson| {
            let rr = std::mem::take(&mut s.r);
            s.bs[0].copy_from_slice(&rr);
            s.r = rr;
            s.vcycle(0);
            let zz = std::mem::take(&mut s.z);
            let mut zz = zz;
            zz.copy_from_slice(&s.xs[0]);
            s.z = zz;
        };
        precond(self);
        self.p.copy_from_slice(&self.z);
        let mut rz: f64 = dot(&self.r, &self.z);
        let mut it = 0;
        while it < max_iter {
            {
                let pp = std::mem::take(&mut self.p);
                let mut ap = std::mem::take(&mut self.ap);
                self.levels[0].apply(&pp, &mut ap, nt);
                self.p = pp;
                self.ap = ap;
            }
            let pap: f64 = dot(&self.p, &self.ap);
            if pap <= 0.0 {
                break;
            }
            let alpha = rz / pap;
            {
                let (cp, cr, pv, apv) = (Cells::new(p), Cells::new(&mut self.r), &self.p, &self.ap);
                par::chunks(nt, n, |_, lo, hi| {
                    for c in lo..hi {
                        // SAFETY: own indices
                        unsafe {
                            *cp.at_mut(c) += alpha * pv[c];
                            *cr.at_mut(c) -= alpha * apv[c];
                        }
                    }
                });
            }
            it += 1;
            rnorm = dot(&self.r, &self.r).sqrt();
            if rnorm <= tol * bnorm {
                break;
            }
            precond(self);
            let rz_new: f64 = dot(&self.r, &self.z);
            let beta = rz_new / rz;
            rz = rz_new;
            {
                let (cp, zv) = (Cells::new(&mut self.p), &self.z);
                par::chunks(nt, n, |_, lo, hi| {
                    for c in lo..hi {
                        // SAFETY: own indices
                        unsafe { cp.set(c, zv[c] + beta * cp.get(c)) };
                    }
                });
            }
        }
        (it, rnorm / bnorm)
    }
}
