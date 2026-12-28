//! Where the water goes: over the ground with its hollows filled (priority flood, Barnes, Lehman & Mulla 2014, as `fine::make`
//! routes), each node sending its flow to ONE or TWO or several lower neighbours by a scheme, the order that puts every receiver
//! before its donors, the area and the discharge each node drains, and which nodes stand under still water (a filled hollow or the sea).
//!
//! THE SCHEMES (`Scheme`; `source notes: flow-routing.md`):
//!
//!  * `D8` (O'Callaghan & Mark 1984): all the flow to the steepest of eight neighbours. Exact on the grid's own directions and
//!    wrong off them: every path runs along one of eight directions, so channels and debris lines are ruler-straight along rows, columns
//!    and diagonals whatever the ground does ("grid bias", Tarboton 1997). Kept to measure that.
//!  * `DInf` (Tarboton 1997), the default: one continuous direction from the steepest of eight triangular facets (`facet.rs`), the flow
//!    shared between the two neighbours it lies between in proportion to its angle to each. It agrees with D8 on the grid's directions,
//!    follows the surface between them, and never shares between more than two.
//!  * `Mfd { exponent }` (Quinn et al. 1991: exponent 1; Freeman 1991: 1.1; Holmgren 1994: 4 to 6): the flow shared over every lower
//!    neighbour by `(tan beta x contour length)^x`. Follows the surface too, but disperses a channel's flow across its banks
//!    (Tarboton: "flow from a pixel is dispersed to all neighbouring pixels with lower elevation"), more so for a small exponent.
//!
//! A node's receivers are all strictly lower on the filled ground, so any order of falling height is an order of flow (receivers first):
//! the engine's implicit bedrock law and its sediment sweep run down it with several receivers as they did with one.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::facet;
use super::types::Patch;

const NB: [(i64, i64, f64); 8] = [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0), (1, 1, std::f64::consts::SQRT_2), (-1, 1, std::f64::consts::SQRT_2), (1, -1, std::f64::consts::SQRT_2), (-1, -1, std::f64::consts::SQRT_2)];

/// The raise over a hollow's spill that the flood leaves so every node has a way down (m): `fine::make`'s 1e-4.
pub const FLOOD_EPS_M: f64 = 1.0e-4;
/// A node is under a lake where the flood raised it by more than this (m).
pub const LAKE_MIN_M: f64 = 1.0e-3;

/// How a node shares its flow among its lower neighbours.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Scheme {
    D8,
    DInf,
    Mfd { exponent: f64 },
}

#[derive(Clone, Debug, Default)]
pub struct Routing {
    /// The principal receiver (the largest share; the node itself at an outlet or a sink).
    pub recv: Vec<u32>,
    /// Receivers before donors.
    pub order: Vec<u32>,
    /// Every receiver of node `k`: `rto[rstart[k]..rstart[k + 1]]` with the shares `rw` (they sum to one) and the distances `rlen` (m).
    pub rstart: Vec<u32>,
    pub rto: Vec<u32>,
    pub rw: Vec<f64>,
    pub rlen: Vec<f64>,
    /// Drained area, m2 (own node included).
    pub area: Vec<f64>,
    /// Discharge, m3/s: the runoff of everything upstream, own node included.
    pub q: Vec<f64>,
    /// The ground with its hollows filled.
    pub zf: Vec<f64>,
    /// Under still water: a lake, or the sea.
    pub still: Vec<bool>,
    /// Distance to the principal receiver, m.
    pub len: Vec<f64>,
    /// The water surface's gradient the node drains by: the steepest facet's (D-infinity) or the shares' mean (0 under still water
    /// and at outlets).
    pub slope: Vec<f64>,
    /// Channels: the drained area is past the channel head (Montgomery & Dietrich's `A_cr = 1790 tan^-1.84` m2, the world's:
    /// `voxel.rs`, rivers-laws.md 8.2), or the node is under still water, or it is the principal receiver of a channel. Above them the ground sheds by
    /// creep, not by rivers.
    pub chan: Vec<bool>,
}

/// Montgomery & Dietrich's channel head, A_cr = 1790 tan(theta)^-1.84 m2 (rivers-laws.md 8.2), as `voxel.rs` has it.
pub const ACR_C: f64 = 1790.0;
pub const ACR_E: f64 = -1.84;

impl Routing {
    pub fn nodes(&self) -> usize {
        self.recv.len()
    }
    /// The receivers of node `k`: (node, share, distance).
    #[inline]
    pub fn receivers(&self, k: usize) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
        (self.rstart[k] as usize..self.rstart[k + 1] as usize).map(move |i| (self.rto[i] as usize, self.rw[i], self.rlen[i]))
    }
    #[inline]
    pub fn nrec(&self, k: usize) -> usize {
        (self.rstart[k + 1] - self.rstart[k]) as usize
    }
}

/// Route the patch's surface with the default scheme (D-infinity). `runoff` is each node's own runoff, m/s (m3 per m2 per s);
/// `acr_scale` scales the channel head's area (1 for the world's `A_cr`; a patch much smaller than a channel head's catchment can
/// lower it, a test does).
pub fn route(p: &Patch, runoff: &[f64], acr_scale: f64) -> Routing {
    route_with(p, runoff, acr_scale, Scheme::DInf)
}

pub fn route_with(p: &Patch, runoff: &[f64], acr_scale: f64, scheme: Scheme) -> Routing {
    let (nx, ny) = (p.nx as i64, p.ny as i64);
    let nn = p.len();
    let z = p.surfaces();
    let mut frecv = vec![0u32; nn];
    let mut zf = vec![0.0f64; nn];
    let mut done = vec![false; nn];
    let key_of = |v: f64| (v * 1.0e5) as i64;
    let mut heap: BinaryHeap<Reverse<(i64, u32)>> = BinaryHeap::new();
    for k in 0..nn {
        if p.fixed[k] {
            zf[k] = z[k];
            frecv[k] = k as u32;
            done[k] = true;
            heap.push(Reverse((key_of(zf[k]), k as u32)));
        }
    }
    while let Some(Reverse((_, k))) = heap.pop() {
        let k = k as usize;
        let (i, j) = ((k as i64) % nx, (k as i64) / nx);
        for &(dx, dy, _) in &NB {
            let (ni, nj) = (i + dx, j + dy);
            if ni < 0 || nj < 0 || ni >= nx || nj >= ny {
                continue;
            }
            let m = (nj * nx + ni) as usize;
            if done[m] {
                continue;
            }
            done[m] = true;
            zf[m] = z[m].max(zf[k] + FLOOD_EPS_M);
            frecv[m] = k as u32;
            heap.push(Reverse((key_of(zf[m]), m as u32)));
        }
    }
    // a node the flood never reached (no outlet in the patch): its own sink
    for k in 0..nn {
        if !done[k] {
            zf[k] = z[k];
            frecv[k] = k as u32;
        }
    }
    // the receivers of every node over the filled ground
    let mut rstart = vec![0u32; nn + 1];
    let mut rto: Vec<u32> = Vec::with_capacity(nn + nn / 4);
    let mut rw: Vec<f64> = Vec::with_capacity(nn + nn / 4);
    let mut rlen: Vec<f64> = Vec::with_capacity(nn + nn / 4);
    let mut slope = vec![0.0f64; nn];
    let mut recv = vec![0u32; nn];
    for k in 0..nn {
        recv[k] = k as u32;
        rstart[k] = rto.len() as u32;
        if p.fixed[k] || frecv[k] as usize == k {
            continue;
        }
        let (i, j) = (k % p.nx, k / p.nx);
        let n0 = rto.len();
        match scheme {
            Scheme::D8 => {
                let r0 = frecv[k] as usize;
                let mut best = (r0, (zf[k] - zf[r0]) / dist(k, r0, nx, p.dx), dist(k, r0, nx, p.dx));
                for &(dx, dy, w) in &NB {
                    let (ni, nj) = (i as i64 + dx, j as i64 + dy);
                    if ni < 0 || nj < 0 || ni >= nx || nj >= ny {
                        continue;
                    }
                    let m = (nj * nx + ni) as usize;
                    let sl = (zf[k] - zf[m]) / (w * p.dx);
                    if sl > best.1 && zf[m] < zf[k] {
                        best = (m, sl, w * p.dx);
                    }
                }
                rto.push(best.0 as u32);
                rw.push(1.0);
                rlen.push(best.2);
                slope[k] = best.1.max(0.0);
            }
            Scheme::DInf => match facet::steepest(&zf, p.nx, p.ny, p.dx, i, j) {
                Some(f) => {
                    slope[k] = f.s;
                    for &(m, w, l) in &[(f.a, f.wa, p.dx), (f.b, f.wb, std::f64::consts::SQRT_2 * p.dx)] {
                        if w > 0.0 {
                            rto.push(m as u32);
                            rw.push(w);
                            rlen.push(l);
                        }
                    }
                }
                None => {
                    // no facet falls (the flood's own tiny steps are all that is left): the flood's receiver
                    let r0 = frecv[k] as usize;
                    rto.push(r0 as u32);
                    rw.push(1.0);
                    rlen.push(dist(k, r0, nx, p.dx));
                    slope[k] = ((zf[k] - zf[r0]) / dist(k, r0, nx, p.dx)).max(0.0);
                }
            },
            Scheme::Mfd { exponent } => {
                // Quinn et al. 1991's effective contour lengths: 0.5 dx across a cardinal face, 0.354 dx across a diagonal one
                let mut tot = 0.0;
                let mut s_mean = 0.0;
                for &(dx, dy, w) in &NB {
                    let (ni, nj) = (i as i64 + dx, j as i64 + dy);
                    if ni < 0 || nj < 0 || ni >= nx || nj >= ny {
                        continue;
                    }
                    let m = (nj * nx + ni) as usize;
                    let tanb = (zf[k] - zf[m]) / (w * p.dx);
                    if zf[m] < zf[k] && tanb > 0.0 {
                        let c = if w == 1.0 { 0.5 } else { 0.354 };
                        let wt = (tanb * c).powf(exponent);
                        rto.push(m as u32);
                        rw.push(wt);
                        rlen.push(w * p.dx);
                        tot += wt;
                        s_mean += wt * tanb;
                    }
                }
                if tot > 0.0 {
                    for q in n0..rto.len() {
                        rw[q] /= tot;
                    }
                    slope[k] = s_mean / tot;
                } else {
                    let r0 = frecv[k] as usize;
                    rto.push(r0 as u32);
                    rw.push(1.0);
                    rlen.push(dist(k, r0, nx, p.dx));
                    slope[k] = ((zf[k] - zf[r0]) / dist(k, r0, nx, p.dx)).max(0.0);
                }
            }
        }
        // the principal receiver: the largest share (the first of equals)
        let mut bi = n0;
        for q in n0..rto.len() {
            if rw[q] > rw[bi] {
                bi = q;
            }
        }
        recv[k] = rto[bi];
    }
    rstart[nn] = rto.len() as u32;
    // order: receivers before donors (every receiver is strictly lower, so there is one). A walk up from the outlets with a stack, a node
    // taken once every one of its receivers has been: the donors of a node come right after it, so the sweeps along the order stay near their
    // data (the same order by sorting the heights costs 3 times more in the sweeps: every node is a cache miss)
    let mut dstart = vec![0u32; nn + 1];
    for &r in &rto {
        dstart[r as usize + 1] += 1;
    }
    for k in 0..nn {
        dstart[k + 1] += dstart[k];
    }
    let mut dfill = dstart.clone();
    let mut donors = vec![0u32; rto.len()];
    for k in 0..nn {
        for i in rstart[k] as usize..rstart[k + 1] as usize {
            let r = rto[i] as usize;
            donors[dfill[r] as usize] = k as u32;
            dfill[r] += 1;
        }
    }
    let mut waiting: Vec<u8> = (0..nn).map(|k| (rstart[k + 1] - rstart[k]) as u8).collect();
    let mut order: Vec<u32> = Vec::with_capacity(nn);
    let mut stack: Vec<u32> = (0..nn as u32).filter(|&k| waiting[k as usize] == 0).collect();
    while let Some(k) = stack.pop() {
        order.push(k);
        for &d in &donors[dstart[k as usize] as usize..dstart[k as usize + 1] as usize] {
            waiting[d as usize] -= 1;
            if waiting[d as usize] == 0 {
                stack.push(d);
            }
        }
    }
    debug_assert_eq!(order.len(), nn);
    let a = p.cell_area();
    let mut area = vec![a; nn];
    let mut q: Vec<f64> = (0..nn).map(|k| runoff[k].max(0.0) * a).collect();
    for &k in order.iter().rev() {
        let k = k as usize;
        for i in rstart[k] as usize..rstart[k + 1] as usize {
            let r = rto[i] as usize;
            let w = rw[i];
            area[r] += w * area[k];
            q[r] += w * q[k];
        }
    }
    let sea = p.sea_m;
    let still: Vec<bool> = (0..nn).map(|k| zf[k] - z[k] > LAKE_MIN_M || z[k] <= sea).collect();
    let len: Vec<f64> = (0..nn).map(|k| dist(k, recv[k] as usize, nx, p.dx)).collect();
    for k in 0..nn {
        if still[k] || recv[k] as usize == k {
            slope[k] = 0.0;
        }
    }
    let mut chan: Vec<bool> = (0..nn)
        .map(|k| {
            if recv[k] as usize == k || still[k] {
                return still[k];
            }
            // the gradient the node drains by, at least 1e-4 as `voxel::rivers` takes it
            let s = slope[k].max(1.0e-4);
            area[k] >= acr_scale * ACR_C * s.powf(ACR_E)
        })
        .collect();
    // a channel, once begun, runs on to the outlet whatever the slope under it (along its principal receiver: the other receiver of a
    // shared flow is a channel only if it drains enough on its own, so a channel running along a hillslope does not mark the slope)
    for &k in order.iter().rev() {
        let k = k as usize;
        if chan[k] && recv[k] as usize != k {
            chan[recv[k] as usize] = true;
        }
    }
    Routing { recv, order, rstart, rto, rw, rlen, area, q, zf, still, len, slope, chan }
}

fn dist(k: usize, r: usize, nx: i64, dx: f64) -> f64 {
    let (ki, kj, ri, rj) = ((k as i64) % nx, (k as i64) / nx, (r as i64) % nx, (r as i64) / nx);
    if ki != ri && kj != rj { std::f64::consts::SQRT_2 * dx } else { dx }
}
