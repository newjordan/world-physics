//! A sparse temperature field in the rock round lava and hot water.
//!
//! Only rock cells near a heat source are held. Each holds its temperature, its conductivity (`mechanics::Props::cond`:
//! the mechanics table's mineral conductivities by Robertson's geometric mean, W/m/K) and its heat capacity per volume
//! (its density times `mechanics::heat_capacity_at`, the ds62 Maier-Kelley heat capacities by mass, refreshed at its
//! temperature each step). Liquid cells the caller names (lava, water) are held at their own temperatures (`fix`). A
//! neighbour of a held cell that is rock not yet held is the far ground's temperature; one that is not rock (air, or a
//! liquid the caller did not name) passes no heat (judgment: still air conducts about 0.03 W/m/K against rock's 1-3, and
//! the convection a sim would need to carry heat off a wall is not modelled here). With no `props` every neighbour not held
//! is far ground.
//!
//! Conduction: backward Euler on the cells, the face conductance the harmonic mean of the two cells' conductivities over
//! the cell's edge, solved by conjugate gradients with a diagonal preconditioner (the system is symmetric; backward Euler is unconditionally
//! stable: a fast-forward takes years in a step). The field
//! grows: a rock cell beside a held cell that is more than `GROW_K` from the far temperature (or beside a fixed cell that
//! is) is taken in, with the properties the caller's `props` gives it.

use std::collections::HashMap;

use super::V3;

/// judgment: a neighbour is taken into the field when a held cell beside it is this far (K) from the far temperature.
pub const GROW_K: f64 = 0.5;
/// The solver stops when no cell's residual over its diagonal (K) exceeds this, or after `MAX_SWEEPS` iterations (a
/// numerical tolerance, not physics).
pub const TOL_K: f64 = 1.0e-5;
pub const MAX_SWEEPS: usize = 4000;

const N6: [[i32; 3]; 6] = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cell {
    pub t: f64,
    /// W/m/K.
    pub k: f64,
    /// J/m3/K at its temperature, and a function of T held as density x cp(T) (the caller refreshes it: `set_cap`).
    pub cap: f64,
}

pub struct Heat {
    pub h: f64,
    pub far_k: f64,
    pub cells: HashMap<V3, Cell>,
    pub fixed: HashMap<V3, f64>,
    /// Cells the field may take in, with their conductivity and the density and heat capacity at a temperature: what is
    /// rock (None: not rock, never held).
    pub props: Option<Box<dyn Fn(V3, f64) -> Option<(f64, f64)> + Send + Sync>>,
    /// The box the field may hold cells in (inclusive corners); rock outside it is the far ground.
    pub bound: Option<(V3, V3)>,
}

impl Heat {
    pub fn new(h: f64, far_k: f64) -> Heat {
        Heat { h, far_k, cells: HashMap::new(), fixed: HashMap::new(), props: None, bound: None }
    }

    pub fn t(&self, at: V3) -> Option<f64> {
        self.cells.get(&at).map(|c| c.t).or_else(|| self.fixed.get(&at).copied())
    }

    /// Hold a rock cell (at the far temperature unless it is held already).
    pub fn add(&mut self, at: V3, k: f64, cap: f64) {
        let far = self.far_k;
        self.cells.entry(at).or_insert(Cell { t: far, k, cap });
    }

    /// Hold a liquid cell at a temperature (a Dirichlet cell).
    pub fn fix(&mut self, at: V3, t_k: f64) {
        self.cells.remove(&at);
        self.fixed.insert(at, t_k);
    }

    pub fn unfix_all(&mut self) {
        self.fixed.clear();
    }

    /// REACT v2. The temperature through a wall cell (one the field holds, beside a held liquid cell): the midpoints of `n`
    /// equal slabs from the wetted face inward, by Fourier's law in one dimension (linear between the face, at the liquid's
    /// temperature, and the cell's centre, then between the centre and the next cell's centre beyond it: the same law and
    /// the same cells the field is solved on; judgment: no film resistance at the face, and the steady profile).
    /// `source notes: react2.md`. Of the liquid faces, the one farthest from the cell's own temperature; `None` where
    /// the field does not hold the cell or it touches no held liquid.
    pub fn skin(&self, at: V3, n: usize) -> Option<Vec<f64>> {
        let tc = self.cells.get(&at)?.t;
        let (d, tw) = N6.iter().filter_map(|&d| self.fixed.get(&Heat::nb(at, d)).map(|&t| (d, t))).max_by(|a, b| (a.1 - tc).abs().total_cmp(&(b.1 - tc).abs()))?;
        let op = Heat::nb(at, [-d[0], -d[1], -d[2]]);
        let to = self.t(op).unwrap_or(self.far_k);
        let n = n.max(1);
        Some(
            (0..n)
                .map(|i| {
                    // x in cell edges from the wetted face
                    let x = (i as f64 + 0.5) / n as f64;
                    if x < 0.5 { tw + (tc - tw) * x / 0.5 } else { tc + (to - tc) * (x - 0.5) }
                })
                .collect(),
        )
    }

    fn nb(at: V3, d: [i32; 3]) -> V3 {
        [at[0] + d[0], at[1] + d[1], at[2] + d[2]]
    }

    /// The heat held in the field over the far temperature, J (cells only).
    ///
    /// Summed in the cells' own order (sorted): a float sum over a `HashMap`'s order differs in its last bits from run to
    /// run, and this is the number the demos and the energy tests compare.
    pub fn excess_j(&self) -> f64 {
        let v = self.h.powi(3);
        let mut cells: Vec<(&V3, &Cell)> = self.cells.iter().collect();
        cells.sort_by_key(|x| *x.0);
        cells.iter().map(|(_, c)| c.cap * v * (c.t - self.far_k)).sum()
    }

    /// Advance `dt` seconds. The field grows (rock beside a warm held cell or a warm fixed cell is taken in) and the step
    /// is solved again until the solution warms no rock beyond the field, so a long step reaches as far as its heat does.
    /// Returns the solver's iterations.
    pub fn step(&mut self, dt: f64) -> usize {
        let start: HashMap<V3, f64> = self.cells.iter().map(|(k, c)| (*k, c.t)).collect();
        let mut its = 0;
        for round in 0..64 {
            let grown = self.grow();
            if round > 0 && grown == 0 {
                break;
            }
            // every held cell starts the step where it was (a new cell at the far ground)
            for (k, c) in self.cells.iter_mut() {
                c.t = start.get(k).copied().unwrap_or(self.far_k);
            }
            its += self.solve(dt);
        }
        its
    }

    /// Take in the rock beside warm cells; returns how many.
    fn grow(&mut self) -> usize {
        let mut added = 0;
        if let Some(props) = &self.props {
            let mut want: Vec<V3> = Vec::new();
            for (at, t) in self.fixed.iter() {
                if (t - self.far_k).abs() <= GROW_K {
                    continue;
                }
                for d in N6 {
                    let n = Self::nb(*at, d);
                    if !self.cells.contains_key(&n) && !self.fixed.contains_key(&n) {
                        want.push(n);
                    }
                }
            }
            for (at, c) in self.cells.iter() {
                if (c.t - self.far_k).abs() > GROW_K {
                    for d in N6 {
                        let n = Self::nb(*at, d);
                        if !self.cells.contains_key(&n) && !self.fixed.contains_key(&n) {
                            want.push(n);
                        }
                    }
                }
            }
            want.sort();
            want.dedup();
            if let Some((lo, hi)) = self.bound {
                want.retain(|v| (0..3).all(|k| v[k] >= lo[k] && v[k] <= hi[k]));
            }
            let far = self.far_k;
            for n in want {
                if let Some((k, cap)) = props(n, far) {
                    self.cells.insert(n, Cell { t: far, k, cap });
                    added += 1;
                }
            }
            // heat capacities at the cells' present temperatures
            for (at, c) in self.cells.iter_mut() {
                if let Some((_, cap)) = props(*at, c.t) {
                    c.cap = cap;
                }
            }
        }
        added
    }

    /// One backward-Euler solve of the held cells over `dt` from their present temperatures.
    fn solve(&mut self, dt: f64) -> usize {
        if dt <= 0.0 || self.cells.is_empty() {
            return 0;
        }
        // the cells in a fixed order, and each one's six faces: another held cell, or a fixed temperature (its
        // conductance), or nothing (insulated)
        let mut keys: Vec<V3> = self.cells.keys().copied().collect();
        keys.sort();
        let pos: HashMap<V3, usize> = keys.iter().enumerate().map(|(i, k)| (*k, i)).collect();
        let h2 = self.h * self.h;
        let n = keys.len();
        let mut t: Vec<f64> = keys.iter().map(|k| self.cells[k].t).collect();
        let old = t.clone();
        let mut diag = vec![0.0f64; n];
        let mut rhs = vec![0.0f64; n];
        let mut nbrs: Vec<[(usize, f64); 6]> = vec![[(usize::MAX, 0.0); 6]; n];
        for (i, at) in keys.iter().enumerate() {
            let c = self.cells[at];
            let a = c.cap / dt;
            diag[i] = a;
            rhs[i] = a * old[i];
            for (f, d) in N6.iter().enumerate() {
                let nb = Self::nb(*at, *d);
                let kf = |kn: f64| 2.0 * c.k * kn / (c.k + kn).max(1e-30) / h2;
                if let Some(&j) = pos.get(&nb) {
                    let g = kf(self.cells[&nb].k);
                    nbrs[i][f] = (j, g);
                    diag[i] += g;
                } else if let Some(&tf) = self.fixed.get(&nb) {
                    let g = kf(c.k);
                    diag[i] += g;
                    rhs[i] += g * tf;
                } else {
                    let rock = match &self.props {
                        Some(p) => p(nb, self.far_k).map(|x| x.0),
                        None => Some(c.k),
                    };
                    if let Some(kn) = rock {
                        let g = kf(kn);
                        diag[i] += g;
                        rhs[i] += g * self.far_k;
                    }
                }
            }
        }
        // the system A t = rhs is symmetric (a face's conductance is the same from either side) and diagonally dominant:
        // conjugate gradients with the diagonal as preconditioner, from the old field, until no cell's residual over its
        // diagonal exceeds `TOL_K`
        let apply = |x: &[f64], out: &mut [f64]| {
            for i in 0..n {
                let mut v = diag[i] * x[i];
                for &(j, g) in &nbrs[i] {
                    if j != usize::MAX {
                        v -= g * x[j];
                    }
                }
                out[i] = v;
            }
        };
        let mut ax = vec![0.0f64; n];
        apply(&t, &mut ax);
        let mut res: Vec<f64> = (0..n).map(|i| rhs[i] - ax[i]).collect();
        let mut z: Vec<f64> = (0..n).map(|i| res[i] / diag[i]).collect();
        let mut p = z.clone();
        let mut rz: f64 = (0..n).map(|i| res[i] * z[i]).sum();
        let mut ap = vec![0.0f64; n];
        let mut sweeps = 0;
        for _ in 0..MAX_SWEEPS {
            if z.iter().fold(0.0f64, |m, &x| m.max(x.abs())) < TOL_K {
                break;
            }
            sweeps += 1;
            apply(&p, &mut ap);
            let pap: f64 = (0..n).map(|i| p[i] * ap[i]).sum();
            if pap <= 0.0 {
                break;
            }
            let alpha = rz / pap;
            for i in 0..n {
                t[i] += alpha * p[i];
                res[i] -= alpha * ap[i];
                z[i] = res[i] / diag[i];
            }
            let rz1: f64 = (0..n).map(|i| res[i] * z[i]).sum();
            let beta = rz1 / rz;
            rz = rz1;
            for i in 0..n {
                p[i] = z[i] + beta * p[i];
            }
        }
        for (i, at) in keys.iter().enumerate() {
            self.cells.get_mut(at).expect("held").t = t[i];
        }
        sweeps
    }
}
