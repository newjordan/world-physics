//! The hillslope: weathering of rock to regolith, creep of the cover, and failure of ground too steep (with the debris's run-out).
//!
//! WEATHERING. Bedrock under `h` metres of cover is lowered at the world's soil production `P(h) = P0 exp(-h/h0)` (Heimsath,
//! Furbish & Dietrich 2005 Eq. 2, `chem::denude::soil_production_m_yr`, 88 m/Myr bare, depth scale 0.59 m): the rock's mass
//! becomes cover in the rock's own grain classes (`RockInfo::prod`); a share `weather_diss` of it goes into solution and is
//! booked as dissolved. Carbonates and evaporites are lowered by their dissolution instead (`solute.rs`).
//!
//! CREEP. The world's linear law, Culling's `dz/dt = D lap z` (`fine::D_LIFELESS` 4.1e-4 m2/yr for a lifeless world,
//! `hillslope-creep.md` 1.0, 1.1), as volume fluxes over the four faces of each node: `D (z_a - z_b) dt` from the higher node
//! to the lower. What moves is cover (the donor's cover, species in its own proportions), so a node with no cover sheds
//! none: soil production supplies it.
//!
//! FAILURE. The slope is the surface's gradient by the scheme that settled the fine ground (`grad_and_limit`: Godunov's upwind eikonal, so
//! the fine ground stands, and a slope across the grid's diagonal fails at the angle one along a row does). Cohesionless cover (the
//! world's: no roots) stands at its friction `tan phi (1 - ru)` (infinite slope: Skempton & DeLory 1957, Iverson 2000's Eq., `landslide.md`),
//! the mechanics lane's by grain class (sand 34 deg, regolith and rubble 37.5 deg): what stands above that line slides, no more than the cover
//! there is, so a thin slab on a steep bed slides whole and a thick pile slumps its excess and keeps its base; cohesive cover slides what
//! is deeper than `c (1 + u^2) / (rho g (u - (1 - ru) tan phi))`. Ground steeper than the threshold hillslope (`fine::S_CRIT`, tan 32 deg,
//! Montgomery 2001; the rock's own where the mechanics give it; the cover's friction where a metre of cover lies over the rock and its
//! friction is the greater) fails to it, cover first and then rock, as the fine ground's `settle_threshold` cuts it, but the mass is not
//! lost: it is debris. Debris runs out as ONE parcel that shares over the two neighbours of the steepest facet at every node (D-infinity,
//! `facet.rs`), while the ground stays under its energy line (Heim's ratio, the straight distance from the source), laying down the share
//! the slope allows (Benda & Cundy 1990) within the room a node has (a fan that stands at the threshold, not a tower), squeezing on downhill
//! what does not fit. The cascade runs in passes, highest first, capped per step: its cost is the ground that moves.

use super::facet;
use super::route::Routing;
use super::types::*;
use crate::world::chem::denude;

const NB8: [(i64, i64); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)];

/// What the slope processes read.
#[derive(Clone, Debug)]
pub struct SlopeParams {
    /// Creep, m2/yr (`fine::D_LIFELESS`).
    pub d_m2_yr: f64,
    pub gravity: f64,
    /// Friction (tan of the angle) and cohesion (Pa) of loose cover by grain class (gravel, sand, fines); the pore-pressure ratio (0 dry)
    /// comes with the forcing. `Params::world`: the mechanics lane's repose angles (sand 34 deg, soil and rubble 37.5 deg) and no cohesion.
    pub tan_phi: [f64; NC],
    pub cohesion_pa: [f64; NC],
    /// What fails off bedrock is debris of these classes (judgment, `DEBRIS_PROD`).
    pub debris: [f64; NC],
    /// The run-out: the energy line's gradient (tan of the angle of reach, Heim's ratio H/L) falls with the volume as
    /// `reach_k V^reach_exp` (Lucas et al. 2014: 1.2 V^-0.089, V in m3), at most `reach_cap` (their lab friction mu_0 0.84); and
    /// the slopes between which debris deposits (full deposition at or under `dep_lo`, none at or over `dep_hi`).
    pub reach_k: f64,
    pub reach_exp: f64,
    pub reach_cap: f64,
    pub dep_hi: f64,
    pub dep_lo: f64,
    pub max_passes: usize,
}

/// judgment: rock that fails off a cliff arrives as blocks, cobbles and fines: 80 % gravel, 15 % sand, 5 % fines.
pub const DEBRIS_PROD: [f64; NC] = [0.80, 0.15, 0.05];

/// What a relaxation did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FailStats {
    pub passes: usize,
    pub cover_slides: usize,
    pub rock_falls: usize,
    /// Mass set in motion, kg.
    pub moved_kg: f64,
    /// The longest run-out path, m.
    pub longest_m: f64,
    /// Nodes the debris passed over (the cost of the run-outs).
    pub pops: usize,
}

/// The bedrock lowered (m) in `dt_yr` years under `h_m` of cover by the soil production `P0 exp(-h/h0)` when each metre of rock
/// lowered adds `swell` metres of cover (the rock's grain classes at their bulk densities, less what dissolves): the exact solution of
/// `dh/dt = swell P0 exp(-h/h0)`, `h(t) = h0 ln(exp(h/h0) + swell P0 t / h0)`, written as `h0 ln(1 + x)` so a deep cover cannot overflow.
/// With `swell` 0 (all of it dissolves) the cover does not thicken and the rate holds.
pub fn soil_lowering_m(h_m: f64, swell: f64, dt_yr: f64) -> f64 {
    let p = denude::soil_production_m_yr(h_m);
    if swell <= 0.0 {
        return p * dt_yr;
    }
    let x = swell * p * dt_yr / denude::SOIL_H0_M;
    denude::SOIL_H0_M * x.ln_1p() / swell
}

/// Weather the bedrock: soil production under the cover, `dt_yr` years. Returns the mass released, kg.
///
/// Each node is independent here (the creep and the rivers act after), so the soil production is integrated over the whole step in
/// closed form (`soil_lowering_m`): the limit of the substepping it replaced (220 substeps of 0.1 m in a 250 kyr step), exact for any
/// step, at the cost of one pass. A carbonate's or an evaporite's dissolution does not depend on the cover, so its step is its rate
/// times the step. Weathering stops at the sea: the bed is lowered no further than `sea_m` (the substepped law stopped within a
/// substep of it).
pub fn weather(p: &mut Patch, dt_yr: f64, skip: &dyn Fn(usize) -> bool, dissolve: &dyn Fn(usize, &RockInfo) -> f64) -> f64 {
    let mut tot = 0i64;
    // per rock: metres of cover one metre of its bed makes (the kept share in its classes at their bulk densities)
    let mut swell = [0.0f64; NR];
    for (r, info) in p.rocks.iter().enumerate() {
        let a = p.cell_area();
        let units_per_m = info.density * a / UNIT_KG;
        swell[r] = units_per_m * (1.0 - info.weather_diss) * (0..NC).map(|c| info.prod[c] * p.inv_bulk(r * NC + c)).sum::<f64>();
    }
    for k in 0..p.len() {
        if p.fixed[k] || p.zb[k] <= p.sea_m {
            continue;
        }
        let r = p.rock[k] as usize;
        if r >= p.rocks.len() {
            continue;
        }
        let info = &p.rocks[r];
        let (dz, diss_share) = match info.solute {
            Solute::None => {
                if skip(k) {
                    continue;
                }
                (soil_lowering_m(p.thickness(k), swell[r], dt_yr), info.weather_diss)
            }
            _ => {
                // dissolved whole, the rate of the water through it (`solute.rs`); what stays is the residue
                (dissolve(k, info) * dt_yr, 1.0 - info.residue)
            }
        };
        let dz = dz.min(p.zb[k] - p.sea_m);
        // a soluble bed dissolves down to its base and no further: what is under it is another rock
        let dz = if matches!(info.solute, Solute::None) { dz } else { dz.min((p.zb[k] - p.solute_base[k]).max(0.0)) };
        let units = p.units_of_lowering(k, dz);
        if units <= 0 {
            continue;
        }
        let diss = (units as f64 * diss_share).round() as i64;
        let diss = diss.clamp(0, units);
        let keep = units - diss;
        let prod = if matches!(info.solute, Solute::None) { info.prod } else { [0.0, 0.0, 1.0] };
        let mut parts = [0i64; NC];
        split_units(keep, &prod, &mut parts);
        let soluble_m3 = if matches!(info.solute, Solute::None) { 0.0 } else { units as f64 * UNIT_KG / info.density };
        p.cut_bedrock(k, units);
        p.audit.soluble_m3 += soluble_m3;
        p.books.released[r] += units;
        p.books.dissolved[r] += diss;
        for c in 0..NC {
            if parts[c] > 0 {
                // made at the rock, under the cover (under its active layer when it has one: `put_below` is `put` without)
                p.put_below(k, r * NC + c, parts[c]);
            }
        }
        tot += units;
    }
    tot as f64 * UNIT_KG
}

/// Creep of the cover, `dt_yr` years (substeps keep `D dt / dx^2` under 0.2).
pub fn creep(p: &mut Patch, d: f64, dt_yr: f64) {
    if d <= 0.0 || dt_yr <= 0.0 {
        return;
    }
    let lim = 0.2 * p.dx * p.dx / d;
    let steps = ((dt_yr / lim).ceil() as usize).max(1);
    let sub = dt_yr / steps as f64;
    for _ in 0..steps {
        creep_step(p, d, sub);
    }
}

fn creep_step(p: &mut Patch, d: f64, dt: f64) {
    let (nx, ny) = (p.nx, p.ny);
    let nn = p.len();
    let a = p.cell_area();
    // face volumes: for node k, to its east (k+1) and south (k+nx): signed, positive from k to the neighbour
    let mut east = vec![0.0f64; nn];
    let mut south = vec![0.0f64; nn];
    let mut out = vec![0.0f64; nn];
    let z: Vec<f64> = p.surfaces().to_vec();
    let sea = p.sea_m;
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if i + 1 < nx {
                let m = k + 1;
                if z[k] > sea || z[m] > sea {
                    let v = d * (z[k] - z[m]) * dt;
                    east[k] = v;
                }
            }
            if j + 1 < ny {
                let m = k + nx;
                if z[k] > sea || z[m] > sea {
                    let v = d * (z[k] - z[m]) * dt;
                    south[k] = v;
                }
            }
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if i + 1 < nx {
                if east[k] > 0.0 { out[k] += east[k] } else { out[k + 1] -= east[k] }
            }
            if j + 1 < ny {
                if south[k] > 0.0 { out[k] += south[k] } else { out[k + nx] -= south[k] }
            }
        }
    }
    // what each donor can give: its cover's volume
    let mut share = vec![0.0f64; nn];
    for k in 0..nn {
        if out[k] > 0.0 && !p.fixed[k] {
            let have = p.thickness(k) * a;
            share[k] = if have <= 0.0 { 0.0 } else { (have / out[k]).min(1.0) };
        }
    }
    // the node's cover as it is before anything moves: faces take fractions of it
    let face = |p: &mut Patch, from: usize, to: usize, vol: f64, orig: &[i64; NSP], have_m3: f64| {
        if vol <= 0.0 || share[from] <= 0.0 || have_m3 <= 0.0 {
            return;
        }
        let phi = (vol * share[from] / have_m3).min(1.0);
        for s in 0..NSP {
            if orig[s] == 0 {
                continue;
            }
            let cur = p.cov[from * NSP + s];
            let take = ((orig[s] as f64 * phi).round() as i64).min(cur);
            if take <= 0 {
                continue;
            }
            p.put(from, s, -take);
            deposit(p, to, s, take);
        }
        p.audit.creep_m3 += vol * share[from];
    };
    // each donor's original cover, once, then its faces (kept for the donors only: a full-size table of them was 200 bytes a node
    // allocated every round)
    let mut oslot: Vec<u32> = vec![u32::MAX; nn];
    let mut ostore: Vec<([i64; NSP], f64)> = Vec::new();
    for k in 0..nn {
        if out[k] > 0.0 && share[k] > 0.0 {
            let mut o = [0i64; NSP];
            o.copy_from_slice(&p.cov[k * NSP..(k + 1) * NSP]);
            oslot[k] = ostore.len() as u32;
            ostore.push((o, p.thickness(k) * a));
        }
    }
    let origs = |k: usize| -> Option<([i64; NSP], f64)> { if oslot[k] == u32::MAX { None } else { Some(ostore[oslot[k] as usize]) } };
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if i + 1 < nx {
                let m = k + 1;
                let v = east[k];
                let (from, to, vol) = if v > 0.0 { (k, m, v) } else { (m, k, -v) };
                if let Some((o, h)) = origs(from) {
                    face(p, from, to, vol, &o, h);
                }
            }
            if j + 1 < ny {
                let m = k + nx;
                let v = south[k];
                let (from, to, vol) = if v > 0.0 { (k, m, v) } else { (m, k, -v) };
                if let Some((o, h)) = origs(from) {
                    face(p, from, to, vol, &o, h);
                }
            }
        }
    }
}

/// Put grains at a node: onto its cover, or, at an outlet, off the patch (booked as exported).
#[inline]
pub fn deposit(p: &mut Patch, k: usize, sp: usize, units: i64) {
    if units == 0 {
        return;
    }
    if p.fixed[k] {
        p.books.exported[sp] += units;
    } else {
        p.put(k, sp, units);
    }
}

/// The cover depth stable on gradient `u` (m): infinite slope with friction `tan_phi`, cohesion `c` (Pa), weight `rho g`.
pub fn stable_depth_m(u: f64, tan_phi: f64, c: f64, rho_g: f64) -> f64 {
    if u <= tan_phi {
        return f64::INFINITY;
    }
    if c <= 0.0 {
        return 0.0;
    }
    c * (1.0 + u * u) / (rho_g * (u - tan_phi))
}

/// Failure smaller than this (m) is not made: it is under the f32 precision of the fine tiles the ground is read from (1.4e-4 m at
/// 2,300 m) and the cut would only shuffle a few kilograms. judgment: 1 mm.
pub const FAIL_TOL_M: f64 = 1.0e-3;
/// judgment: a metre of cover over the rock is what makes its friction, not the rock's threshold hillslope, the limit of the ground
/// (the fine ground's regolith is at most 3 m: `voxel::SOIL_MAX_M`).
pub const COVER_GOVERNS_M: f64 = 1.0;

/// The gradient of the surface at node `(i, j)` and the height its gradient `sc` allows it, by the scheme that settled the fine ground
/// (`fine::settle_threshold`): Godunov's upwind eikonal, `|grad z|^2 = max(0, a_x)^2 + max(0, a_y)^2` with `a_x`, `a_y` the steeper of the
/// two one-sided differences along each axis, the allowed height the root of `(z - ax)^2 + (z - ay)^2 = (sc dx)^2` (or the lower
/// neighbour's plus `sc dx` where one axis is shallow), and no higher than any of the eight neighbours' plus `sc` times its distance.
/// The fine ground is a fixed point of it, to its precision, at its own threshold, and it reads a slope across the grid's diagonal at the
/// angle it has (a plane at any bearing has the gradient it has: tested), where the steepest of eight differences reads it low by up to 8 %.
/// Returns (gradient, allowed height).
pub fn grad_and_limit(z: &[f64], nx: usize, ny: usize, dx: f64, i: usize, j: usize, sc: f64) -> (f64, f64) {
    let k = j * nx + i;
    let z0 = z[k];
    let inf = f64::INFINITY;
    let (xm, xp) = (if i > 0 { z[k - 1] } else { inf }, if i + 1 < nx { z[k + 1] } else { inf });
    let (ym, yp) = (if j > 0 { z[k - nx] } else { inf }, if j + 1 < ny { z[k + nx] } else { inf });
    let ax = xm.min(xp);
    let ay = ym.min(yp);
    let dxs = ((z0 - ax) / dx).max(0.0);
    let dys = ((z0 - ay) / dx).max(0.0);
    let g = dxs.hypot(dys);
    let f = sc * dx;
    let mut lim = if ax.is_finite() && ay.is_finite() && (ax - ay).abs() < f { 0.5 * (ax + ay + (2.0 * f * f - (ax - ay) * (ax - ay)).sqrt()) } else { ax.min(ay) + f };
    let fd = f * std::f64::consts::SQRT_2;
    for &(di, dj) in &[(1i64, 1i64), (-1, 1), (1, -1), (-1, -1)] {
        let (ni, nj) = (i as i64 + di, j as i64 + dj);
        if ni >= 0 && nj >= 0 && ni < nx as i64 && nj < ny as i64 {
            lim = lim.min(z[nj as usize * nx + ni as usize] + fd);
        }
    }
    (g, lim)
}

/// The strength of the cover at a node: the mass-weighted friction (tan phi) and cohesion (Pa) of its grain classes
/// (`SlopeParams::tan_phi`, `cohesion_pa`: the mechanics lane's repose angles by what the cover is).
pub fn cover_strength(p: &Patch, k: usize, sp: &SlopeParams) -> (f64, f64) {
    let c = &p.cov[k * NSP..(k + 1) * NSP];
    let (mut m, mut tf, mut co) = (0.0f64, 0.0f64, 0.0f64);
    for s in 0..NSP {
        if c[s] > 0 {
            let w = c[s] as f64;
            let cl = s % NC;
            m += w;
            tf += w * sp.tan_phi[cl];
            co += w * sp.cohesion_pa[cl];
        }
    }
    if m > 0.0 { (tf / m, co / m) } else { (sp.tan_phi[SAND], sp.cohesion_pa[SAND]) }
}

/// The steepest gradient anywhere on the surface (the same measure the failure judges, `grad_and_limit`) as a check.
pub fn max_gradient(p: &Patch, _r: &Routing) -> f64 {
    let mut g = 0.0f64;
    for j in 0..p.ny {
        for i in 0..p.nx {
            g = g.max(grad_and_limit(p.surfaces(), p.nx, p.ny, p.dx, i, j, 1.0).0);
        }
    }
    g
}

/// Debris handed to the rivers: what a failure's run-out brought into a channel, by node and species, for the sediment sweep to carry
/// (`fluvial::carry`) within the same step. Sparse: a slot per node, the species only where debris arrived.
#[derive(Clone, Debug, Default)]
pub struct Debris {
    slot: Vec<u32>,
    pub nodes: Vec<u32>,
    pub units: Vec<[i64; NSP]>,
}

impl Debris {
    pub fn new(nn: usize) -> Debris {
        Debris { slot: vec![NIL; nn], nodes: Vec::new(), units: Vec::new() }
    }
    /// Add `v` units of species `s` at node `k`.
    pub fn add(&mut self, k: usize, s: usize, v: i64) {
        if v == 0 {
            return;
        }
        if self.slot.len() <= k {
            self.slot.resize(k + 1, NIL);
        }
        if self.slot[k] == NIL {
            self.slot[k] = self.nodes.len() as u32;
            self.nodes.push(k as u32);
            self.units.push([0; NSP]);
        }
        self.units[self.slot[k] as usize][s] += v;
    }
    /// The debris at node `k` (None where none arrived).
    pub fn at(&self, k: usize) -> Option<&[i64; NSP]> {
        match self.slot.get(k) {
            Some(&i) if i != NIL => Some(&self.units[i as usize]),
            _ => None,
        }
    }
    pub fn total_units(&self) -> i64 {
        self.units.iter().map(|u| u.iter().sum::<i64>()).sum()
    }
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }
}

/// Failures to a stable state, as a cascade: cover too deep for its slope slides, bedrock too steep is cut to the threshold,
/// and the debris runs out. Returns what was done. (`relax_into` with no channels: all the debris is laid on the ground.)
pub fn relax(p: &mut Patch, sp: &SlopeParams, ru: &dyn Fn(usize) -> f64) -> FailStats {
    let mut none = Debris::default();
    relax_into(p, sp, ru, None, &mut none)
}

/// Failures to a stable state, as a cascade (`relax`), where the debris that runs into a channel (`chan[k]`, the routing's: past the channel
/// head or under still water) is handed to the river (`out`) instead of being laid there: a slope that fails into a river feeds the river's
/// load (Burbank et al. 1996, abstract: "landsliding allowing hillslopes to adjust efficiently to rapid river down-cutting"; Larsen &
/// Montgomery 2012: "lateral river erosion is a key driver of landslide erosion on threshold hillslopes", `rivers-laws.md` 7.3-7.4), and
/// the river carries it at its capacity in the step (`fluvial::carry`), laying down what it cannot. Laid as a pile in the channel, the debris
/// propped the bank it fell from until the next step's sweep stripped it, the bank failed again into the same pile, and so on once a step
/// whatever the step's length: the landscape lowered by the same metres a step at a 500 yr step as at a 100 kyr one
/// (`docs/WORLD-EROSION.md` 11).
///
/// THE RELAXATION IS A STATE, NOT A RATE. It runs until no node stands past its threshold (within `FAIL_TOL_M`): a node that fails puts its
/// eight neighbours, and every node its debris was laid on, back in the queue AT ONCE. The queue is a heap, LOWEST FIRST: a node's limit is
/// set by its lower neighbours, so judged after them it is cut once, to its final height, and a bank's retreat climbs its slope in the one
/// relaxation (the order of a fast-marching solution of the eikonal the limit is; judgment). Highest first, the first pass of this queue, cut
/// each node over and over as the ground under it fell: on the coast tile (22, 20) 2.26 million failures for 154,000 nodes moved, 37
/// million debris passes, 17 s; lowest first 0.35 million, 1.2 million, 1 s. (The two orders reach different states, both standing: the
/// order is part of the law, and the end state is the one the ground's foot sets.) `max_passes` caps the depth of the chain of
/// re-judgements (`FailStats::passes`), a cost bound past any slope's length. A second relaxation at no time moves nothing (tested).
///
/// The slope is the surface's gradient by the fine ground's own scheme (`grad_and_limit`), not the steepest of eight differences, so a
/// slope across the diagonal of the grid fails at the angle a slope along a row does, and the fine ground (settled by that scheme) stands.
/// Only nodes that could exceed a threshold are judged at first; the neighbourhood of every change is judged again, so the cost grows with
/// the ground that moves, not with the patch.
pub fn relax_into(p: &mut Patch, sp: &SlopeParams, ru: &dyn Fn(usize) -> f64, chan: Option<&[bool]>, out: &mut Debris) -> FailStats {
    relax_core(p, sp, ru, chan, out, true)
}

/// `relax_into`, with the ground's failure to its threshold (`ground`) or without it (the cover at its friction only: the mantle's own
/// infinite-slope failure, which the slides of `slides_into` leave to it).
fn relax_core(p: &mut Patch, sp: &SlopeParams, ru: &dyn Fn(usize) -> f64, chan: Option<&[bool]>, out: &mut Debris, ground: bool) -> FailStats {
    let mut st = FailStats::default();
    let nn = p.len();
    let (nx, ny) = (p.nx as i64, p.ny as i64);
    let a = p.cell_area();
    let dx = p.dx;
    // the lowest threshold any node could be under: a node whose gradient is under it is stable
    let sc_min = p.rocks.iter().map(|r| r.s_crit).fold(crate::world::fine::S_CRIT, f64::min);
    let phi_min = sp.tan_phi.iter().cloned().fold(f64::INFINITY, f64::min);
    // the queue: a heap, lowest first (ties by node), each node at most once in it; `depth` is the length of the chain of failures that
    // put it there (the first judgement is depth 1)
    let mut heap: std::collections::BinaryHeap<(i64, std::cmp::Reverse<u32>)> = std::collections::BinaryHeap::new();
    let mut queued = vec![false; nn];
    let mut depth = vec![0u32; nn];
    {
        let z = p.surfaces();
        for j in 0..p.ny {
            for i in 0..p.nx {
                let k = j * p.nx + i;
                if p.fixed[k] || p.surface(k) <= p.sea_m - 50.0 {
                    continue;
                }
                let (g, lim) = grad_and_limit(z, p.nx, p.ny, dx, i, j, sc_min);
                if lim < z[k] - FAIL_TOL_M || g > phi_min * (1.0 - ru(k)).max(0.0) {
                    heap.push((-zkey(z[k]), std::cmp::Reverse(k as u32)));
                    queued[k] = true;
                    depth[k] = 1;
                }
            }
        }
    }
    let mut touched: Vec<usize> = Vec::new();
    // the cover's relaxation between EROSION v5's slide passes (`ground` false): its debris fills closed hollows and spills too (a slide's
    // debris pond, deep in a narrow hollow, made node-wide towers of hundreds of metres where its cover failed and lay all at a pit)
    let mut rs = if ground { RunScratch::new(nn) } else { RunScratch::filling(nn) };
    let sinks = chan;
    while let Some((_, std::cmp::Reverse(kk))) = heap.pop() {
        {
            let k = kk as usize;
            queued[k] = false;
            let dk = depth[k];
            st.passes = st.passes.max(dk as usize);
            if p.fixed[k] || p.surface(k) <= p.sea_m - 50.0 {
                continue;
            }
            let (i, j) = (k % p.nx, k / p.nx);
            let r = p.rock[k] as usize;
            let sc = if r < p.rocks.len() { p.rocks[r].s_crit } else { crate::world::fine::S_CRIT };
            let mut moved_any = false;
            let mut parcel = [0i64; NSP];
            // COVER. Cohesionless cover (the world's, no roots) stands at its friction: the surface over what it covers may not be
            // steeper than `tan phi (1 - ru)` (the pore pressure takes friction from it: infinite slope, Skempton & DeLory; TRIGRS Eq. 18
            // with c = 0), so what stands above that line slides, no more than the cover there is: a thin slab on a steep bed slides
            // whole, a thick pile (a sand wedge at a corner) slumps its excess and keeps its base. Cohesive cover slides what is deeper than
            // the depth its cohesion holds (`stable_depth_m`).
            let h = p.thickness(k);
            if h > 0.0 {
                let kg = p.cover_units(k) as f64 * UNIT_KG;
                let rho_b = kg / (h * a);
                let (tf, co) = cover_strength(p, k, sp);
                let tan_phi = tf * (1.0 - ru(k)).max(0.0);
                let slide_h = if co <= 0.0 {
                    let (_, limc) = grad_and_limit(p.surfaces(), p.nx, p.ny, dx, i, j, tan_phi);
                    (p.surface(k) - limc).clamp(0.0, h)
                } else {
                    let (g0, _) = grad_and_limit(p.surfaces(), p.nx, p.ny, dx, i, j, sc);
                    let hc = stable_depth_m(g0, tan_phi, co, rho_b * sp.gravity);
                    if h > hc { h - hc } else { 0.0 }
                };
                if slide_h > FAIL_TOL_M {
                    if p.act_on() {
                        // the top of the cover slides: its active layer first (EROSION v5)
                        let got = p.take_depth(k, slide_h);
                        for s in 0..NSP {
                            parcel[s] += got[s];
                        }
                    } else {
                        let phi = (slide_h / h).clamp(0.0, 1.0);
                        for s in 0..NSP {
                            let cur = p.cov[k * NSP + s];
                            let take = ((cur as f64 * phi).round() as i64).min(cur);
                            if take > 0 {
                                p.put(k, s, -take);
                                parcel[s] += take;
                            }
                        }
                    }
                    st.cover_slides += 1;
                    moved_any = true;
                }
            }
            // THE GROUND: steeper than the threshold hillslope (`fine::S_CRIT`, Montgomery 2001; the rock's own where the mechanics lane
            // gives it) fails to it, the cover first and then the rock, as the fine ground's `settle_threshold` cuts it (but the mass is
            // debris, not lost). Where a metre or more of cover lies over the rock and its friction is the greater (sand, 34 deg), the
            // cover's friction is the limit of the ground there (judgment: `COVER_GOVERNS_M`, blended over the first metre).
            let h = p.thickness(k);
            let sc = if h > 0.0 {
                let (tf, _) = cover_strength(p, k, sp);
                let tf = tf * (1.0 - ru(k)).max(0.0);
                if tf > sc { sc + (tf - sc) * (h / COVER_GOVERNS_M).min(1.0) } else { sc }
            } else {
                sc
            };
            let (_, lim) = grad_and_limit(p.surfaces(), p.nx, p.ny, dx, i, j, sc);
            let fall = if ground { p.surface(k) - lim } else { 0.0 };
            if fall > FAIL_TOL_M {
                let mut dh = fall;
                let h = p.thickness(k);
                if h > 0.0 {
                    let take_h = dh.min(h);
                    if p.act_on() {
                        let got = p.take_depth(k, take_h);
                        for s in 0..NSP {
                            parcel[s] += got[s];
                        }
                    } else {
                        let phi = (take_h / h).clamp(0.0, 1.0);
                        for s in 0..NSP {
                            let cur = p.cov[k * NSP + s];
                            let take = ((cur as f64 * phi).round() as i64).min(cur);
                            if take > 0 {
                                p.put(k, s, -take);
                                parcel[s] += take;
                            }
                        }
                    }
                    dh -= take_h;
                    st.cover_slides += 1;
                    moved_any = true;
                }
                if dh > 0.0 && r < p.rocks.len() {
                    let units = p.units_of_lowering(k, dh);
                    if units > 0 {
                        let mut parts = [0i64; NC];
                        split_units(units, &sp.debris, &mut parts);
                        p.cut_bedrock(k, units);
                        p.books.released[r] += units;
                        for c in 0..NC {
                            parcel[r * NC + c] += parts[c];
                        }
                        st.rock_falls += 1;
                        moved_any = true;
                    }
                }
            }
            if moved_any {
                st.moved_kg += parcel.iter().sum::<i64>() as f64 * UNIT_KG;
                touched.clear();
                let len = run_out_into(p, k, &mut parcel, sp, &mut rs, &mut touched, sinks, out);
                if (dk as usize) < sp.max_passes {
                    // judged again: the failed node's eight neighbours (one of their neighbours fell) and itself, and every node the debris
                    // was laid on (a node raised can only stand steeper itself: its neighbours' lowest neighbour is no lower than it was)
                    let (ti, tj) = ((k % p.nx) as i64, (k / p.nx) as i64);
                    for dj in -1..=1i64 {
                        for di in -1..=1i64 {
                            let (ni, nj) = (ti + di, tj + dj);
                            if ni >= 0 && nj >= 0 && ni < nx && nj < ny {
                                touched.push((nj * nx + ni) as usize);
                            }
                        }
                    }
                    for &m in touched.iter() {
                        if !queued[m] {
                            queued[m] = true;
                            depth[m] = dk + 1;
                            heap.push((-zkey(p.surface(m)), std::cmp::Reverse(m as u32)));
                        }
                    }
                }
                st.longest_m = st.longest_m.max(len);
            }
        }
    }
    st.pops = rs.pops;
    st
}

/// DISCRETE SLIDES (EROSION v5, opt-in: `Params::slides`). The ground fails in slides whose size, depth and shape come from the stress on a
/// failure plane and the strength of the ground, not from the grid: Culmann's wedge (the failure plane through the slope's toe that bisects
/// the slope and the friction angle is the critical plane of a planar slope; Densmore et al. 1998 and HyLands, Campforts et al. 2020 Eq. 8,
/// `source notes: threshold-hillslope-v4.md` B4 and `slides-v5.md`), read in three dimensions with the true (Euclidean) distance, so
/// a slope fails the same at any bearing to the grid (`a_slide_fails_the_same_volume_at_any_bearing`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SlideParams {
    /// The ground's effective cohesion at the scale of a hillslope, Pa: HyLands' 15 kPa (Campforts et al. 2020 §3.2.3), inside the 10-35 kPa
    /// Jeandet et al. 2019 inverted from landslide inventories (as Campforts et al. print it). One number for every rock (judgment: no source
    /// read gives it by rock; the intact rock's Hoek-Brown cohesion, MPa, is the strength of a sample, not of a jointed hillslope).
    pub cohesion_pa: f64,
    /// The farthest a scar reaches from its toe, m: a bound on the cost of the search (judgment: 1.5 km, past any slope of a tile's
    /// relief at its threshold, and HyLands' own `ALSmax` is an option of the same kind).
    pub r_max_m: f64,
    /// Which wedge goes: the largest the ground cannot hold (true: the shallowest plane through the toe with a factor of safety under one,
    /// the envelope of the failure and the retreat it sets off, the relaxation's end in one slide) or Culmann's critical one (false: the
    /// least factor of safety, the first to go; the retreat follows as further slides).
    pub largest: bool,
}

impl SlideParams {
    pub fn world() -> SlideParams {
        SlideParams { cohesion_pa: SLIDE_COHESION_PA, r_max_m: 1500.0, largest: true }
    }
}

/// HyLands' effective cohesion, Pa (`SlideParams::cohesion_pa`).
pub const SLIDE_COHESION_PA: f64 = 15.0e3;

/// One slide (`slides_into`'s log): where it began, its scar and its plane.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SlideRec {
    pub toe: u32,
    pub nodes: u32,
    pub area_m2: f64,
    pub vol_m3: f64,
    pub depth_max_m: f64,
    pub depth_mean_m: f64,
    /// The plane's gradient (tan theta), the friction at the toe (tan phi) and the factor of safety on the plane.
    pub tan_theta: f64,
    pub tan_phi: f64,
    pub fs: f64,
    /// The scar's long and short axes (four times the standard deviations of its nodes along its principal axes, m: an ellipse's axes),
    /// the long axis's bearing and the bearing from the toe to the scar's centre (the fall line, up), degrees from the grid's +x.
    pub len_m: f64,
    pub wid_m: f64,
    pub axis_deg: f64,
    pub fall_deg: f64,
}

/// The friction (tan phi) the ground has at a node: the rock's threshold hillslope (`s_crit`, the mechanics lane's), or the cover's
/// friction where a metre or more of cover with the greater friction lies over it (blended, `COVER_GOVERNS_M`), less the pore pressure:
/// the old failure's limit, here the friction of the slide's plane.
fn friction_at(p: &Patch, k: usize, sp: &SlopeParams, ru: &dyn Fn(usize) -> f64) -> f64 {
    let r = p.rock[k] as usize;
    let sc = if r < p.rocks.len() { p.rocks[r].s_crit } else { crate::world::fine::S_CRIT };
    let h = p.thickness(k);
    if h > 0.0 {
        let (tf, _) = cover_strength(p, k, sp);
        let tf = tf * (1.0 - ru(k)).max(0.0);
        if tf > sc { sc + (tf - sc) * (h / COVER_GOVERNS_M).min(1.0) } else { sc }
    } else {
        sc
    }
}

/// THE CULMANN SEARCH at one toe: `nodes` are the ground above the toe's friction cone, each (node, horizontal distance d from the toe, m,
/// height e over the toe, m, its weight per metre of height, N/m, and the unit vector from the toe to it), sorted by `e / d` falling. For a
/// plane rising `t = tan theta` from the toe the wedge is every node with `e > t d`, of weight `W_i = w_i (e_i - t d_i)` a node, on a base of
/// its plan area over cos theta. Culmann's planar wedge (Densmore et al. 1998; HyLands Eq. 8 is its two-dimensional limit) read as a rigid
/// wedge that slides toward its toe: the cohesion on the base and the friction of its weight resist, `c A / cos theta + cos theta tan phi sum W_i`,
/// and what drives is the weight's pull down the plane in the one direction the wedge can move, `sin theta |sum W_i u_i|` (u_i the
/// horizontal unit vector from the toe: the pulls of a wedge's two flanks toward its toe cancel across it; for a wedge along one bearing it is
/// `W sin theta`, Culmann's). So `FS = (c A_plan (1 + t^2) + tan phi sum W_i) / (t |sum W_i u_i|)`. Returns the critical plane (least FS over
/// t > tan phi) as (FS, t, how many of `nodes` it takes).
pub fn culmann(nodes: &[(u32, f64, f64, f64, [f64; 2])], tan_phi: f64, c_pa: f64, cell_m2: f64) -> (f64, f64, usize) {
    culmann_min(nodes, tan_phi, c_pa, cell_m2, 1)
}

/// `culmann` among wedges of at least `min_n` of `nodes`.
pub fn culmann_min(nodes: &[(u32, f64, f64, f64, [f64; 2])], tan_phi: f64, c_pa: f64, cell_m2: f64, min_n: usize) -> (f64, f64, usize) {
    culmann_any(nodes, tan_phi, c_pa, cell_m2, min_n, false)
}

/// The Culmann search, returning the critical plane (`largest` false: least FS) or the shallowest plane on which the ground cannot stand
/// (`largest`: the least t with FS under one, the largest wedge that fails; its FS returned).
pub fn culmann_any(nodes: &[(u32, f64, f64, f64, [f64; 2])], tan_phi: f64, c_pa: f64, cell_m2: f64, min_n: usize, largest: bool) -> (f64, f64, usize) {
    let n = nodes.len();
    let mut best = (f64::INFINITY, tan_phi, 0usize);
    let mut big = (f64::INFINITY, f64::INFINITY, 0usize);
    let (mut s_we, mut s_wd) = (0.0f64, 0.0f64);
    let (mut v_we, mut v_wd) = ([0.0f64; 2], [0.0f64; 2]);
    for k in 0..n {
        let (_, d, e, w, u) = nodes[k];
        s_we += w * e;
        s_wd += w * d;
        for x in 0..2 {
            v_we[x] += w * e * u[x];
            v_wd[x] += w * d * u[x];
        }
        let hi = e / d;
        let lo = if k + 1 < n { nodes[k + 1].2 / nodes[k + 1].1 } else { tan_phi };
        let lo = lo.max(tan_phi);
        if hi <= lo || k + 1 < min_n {
            continue;
        }
        let a = (k + 1) as f64 * cell_m2;
        // FS(t) on [lo, hi): the wedge is the first k + 1 nodes; a few points (its minimum is smooth inside)
        for q in 0..=8 {
            let t = lo + (hi - lo) * q as f64 / 8.0;
            let t = if q == 8 { hi - 1.0e-9 * hi } else { t };
            if t <= tan_phi {
                continue;
            }
            let wgt = (s_we - t * s_wd) * cell_m2;
            let pull = ((v_we[0] - t * v_wd[0]).hypot(v_we[1] - t * v_wd[1])) * cell_m2;
            if wgt <= 0.0 || pull <= 0.0 {
                continue;
            }
            let fs = (c_pa * a * (1.0 + t * t) + wgt * tan_phi) / (pull * t);
            if fs < best.0 {
                best = (fs, t, k + 1);
            }
            if fs < 1.0 && t < big.1 {
                big = (fs, t, k + 1);
            }
        }
    }
    if largest && big.2 > 0 { big } else { best }
}

/// FAILURE BY DISCRETE SLIDES (EROSION v5, opt-in: `Params::slides`), to a standing state. First the cover at its friction (the mantle's
/// infinite-slope failure, `relax_into`'s cover rule, no rock). Then every node whose ground rises from it steeper than its friction is a toe
/// that may fail: the ground above its friction cone (`e > tan phi d`, d the TRUE horizontal distance, connected to the toe, within
/// `r_max_m`) is gathered, Culmann's critical plane found on it (`culmann`), and where its factor of safety is under one the wedge above the
/// plane slides: the cover from the top down and then the rock (as debris, `DEBRIS_PROD`), the scar cut to the plane, and the debris runs
/// out from the toe (`run_out_into`: into a river it is the river's). Toes are taken lowest first and every node a slide changed (the scar's
/// neighbours, where its debris lay) is judged again, so a slide that steepens the slope above it can set off the next; the cover rule and
/// the slides alternate until neither moves. Each slide is logged (`SlideRec`). No grid direction enters: the cone and the plane are in metres
/// of true distance and the toe is found by the eight neighbours' rise at a tolerance that takes in every bearing (`tan phi cos 22.5 deg`).
pub fn slides_into(p: &mut Patch, sp: &SlopeParams, sl: &SlideParams, ru: &dyn Fn(usize) -> f64, chan: Option<&[bool]>, out: &mut Debris, log: &mut Vec<SlideRec>) -> FailStats {
    slides_memo(p, sp, sl, ru, chan, out, log, None)
}

/// What the slides knew at the end of their last call (a cost memo, `slides_memo`): the surface then, and the toes judged to stand.
#[derive(Clone, Debug, Default)]
pub struct SlideMemo {
    z: Vec<f64>,
    stable: Vec<bool>,
    calls: u32,
}

/// The ground a toe's judgement is kept for: a toe judged to stand is judged again only when the ground within `MEMO_REACH` nodes of it moved
/// more than `MEMO_TOL_M` since the last call, or every `MEMO_FULL` calls (judgment: a cost bound; the whole ground is judged at least every
/// sixteen calls, five rounds of the step, 1,300 years).
pub const MEMO_TOL_M: f64 = 0.01;
pub const MEMO_REACH: i64 = 2;
pub const MEMO_FULL: u32 = 16;

/// `slides_into` with a memo of the toes that stood (`SlideMemo`): the cost of judging every toe of a threshold landscape every round.
#[allow(clippy::too_many_arguments)]
pub fn slides_memo(p: &mut Patch, sp: &SlopeParams, sl: &SlideParams, ru: &dyn Fn(usize) -> f64, chan: Option<&[bool]>, out: &mut Debris, log: &mut Vec<SlideRec>, mut memo: Option<&mut SlideMemo>) -> FailStats {
    let mut st = FailStats::default();
    // which toes may be passed: judged to stand last time, nothing near them moved
    let skip: Vec<bool> = match memo.as_deref_mut() {
        Some(m) if m.z.len() == p.len() && m.calls % MEMO_FULL != 0 => {
            let (nx, ny) = (p.nx as i64, p.ny as i64);
            let moved: Vec<bool> = (0..p.len()).map(|k| (p.surface(k) - m.z[k]).abs() > MEMO_TOL_M).collect();
            let mut near = vec![false; p.len()];
            for k in 0..p.len() {
                if !moved[k] {
                    continue;
                }
                let (i, j) = ((k as i64) % nx, (k as i64) / nx);
                for dj in -MEMO_REACH..=MEMO_REACH {
                    for di in -MEMO_REACH..=MEMO_REACH {
                        let (a, b) = (i + di, j + dj);
                        if a >= 0 && b >= 0 && a < nx && b < ny {
                            near[(b * nx + a) as usize] = true;
                        }
                    }
                }
            }
            (0..p.len()).map(|k| m.stable[k] && !near[k]).collect()
        }
        _ => vec![false; p.len()],
    };
    let mut stood = vec![false; p.len()];
    let nn = p.len();
    let (nx, ny) = (p.nx, p.ny);
    let dx = p.dx;
    let a = p.cell_area();
    let g = sp.gravity;
    let mut rs = RunScratch::filling(nn);
    let mut stamp = vec![0u32; nn];
    let mut stamp_gen = 0u32;
    let mut touched: Vec<usize> = Vec::new();
    let rmax_n = (sl.r_max_m / dx).ceil() as i64;
    let cos_tol = (22.5f64).to_radians().cos() - 1.0e-6;
    for _iter in 0..8 {
        let f0 = relax_core(p, sp, ru, chan, out, false);
        st.moved_kg += f0.moved_kg;
        st.cover_slides += f0.cover_slides;
        st.passes = st.passes.max(f0.passes);
        st.longest_m = st.longest_m.max(f0.longest_m);
        let mut heap: std::collections::BinaryHeap<(i64, std::cmp::Reverse<u32>)> = std::collections::BinaryHeap::new();
        let mut queued = vec![false; nn];
        // a toe may be an outlet (a held node: the sea, a patch's edge): what fails into it leaves
        let is_toe = |p: &Patch, k: usize| -> bool {
            if p.surface(k) <= p.sea_m - 50.0 {
                return false;
            }
            let tp = friction_at(p, k, sp, ru) * cos_tol;
            let (i, j) = ((k % nx) as i64, (k / nx) as i64);
            let zk = p.surface(k);
            for &(di, dj) in &NB8 {
                let (ni, nj) = (i + di, j + dj);
                if ni < 0 || nj < 0 || ni >= nx as i64 || nj >= ny as i64 {
                    continue;
                }
                let l = if di != 0 && dj != 0 { std::f64::consts::SQRT_2 * dx } else { dx };
                if p.surface((nj * nx as i64 + ni) as usize) - zk > tp * l + FAIL_TOL_M {
                    return true;
                }
            }
            false
        };
        for k in 0..nn {
            if (_iter > 0 || !skip[k]) && is_toe(p, k) {
                heap.push((-zkey(p.surface(k)), std::cmp::Reverse(k as u32)));
                queued[k] = true;
            } else if _iter == 0 && skip[k] {
                stood[k] = true;
            }
        }
        let mut slid = 0usize;
        let mut pops = 0usize;
        while let Some((_, std::cmp::Reverse(tt))) = heap.pop() {
            let t = tt as usize;
            queued[t] = false;
            pops += 1;
            if pops > sp.max_passes.saturating_mul(16).max(nn * 4) {
                break;
            }
            stood[t] = true;
            if !is_toe(p, t) {
                continue;
            }
            let tp = friction_at(p, t, sp, ru);
            let zt = p.surface(t);
            let (ti, tj) = ((t % nx) as i64, (t / nx) as i64);
            // the ground above the toe's friction cone, connected to it
            stamp_gen = stamp_gen.wrapping_add(1);
            if stamp_gen == 0 {
                stamp.iter_mut().for_each(|x| *x = 0);
                stamp_gen = 1;
            }
            stamp[t] = stamp_gen;
            let mut nodes: Vec<(u32, f64, f64, f64, [f64; 2])> = Vec::new();
            let mut stack: Vec<usize> = vec![t];
            while let Some(m) = stack.pop() {
                let (mi, mj) = ((m % nx) as i64, (m / nx) as i64);
                for &(di, dj) in &NB8 {
                    let (ni, nj) = (mi + di, mj + dj);
                    if ni < 0 || nj < 0 || ni >= nx as i64 || nj >= ny as i64 || (ni - ti).abs() > rmax_n || (nj - tj).abs() > rmax_n {
                        continue;
                    }
                    let q = (nj * nx as i64 + ni) as usize;
                    if stamp[q] == stamp_gen || p.fixed[q] {
                        continue;
                    }
                    stamp[q] = stamp_gen;
                    let d = dx * (((ni - ti) * (ni - ti) + (nj - tj) * (nj - tj)) as f64).sqrt();
                    if d > sl.r_max_m {
                        continue;
                    }
                    let e = p.surface(q) - zt;
                    if e - tp * d > FAIL_TOL_M {
                        let r = p.rock[q] as usize;
                        let rho = if r < p.rocks.len() { p.rocks[r].density } else { 2700.0 };
                        let (ux, uy) = (dx * (ni - ti) as f64 / d, dx * (nj - tj) as f64 / d);
                        nodes.push((q as u32, d, e, rho * g, [ux, uy]));
                        stack.push(q);
                    }
                }
            }
            if nodes.is_empty() {
                continue;
            }
            // the wedge moves one way: the ground ahead of the toe's pull (the excess over the cone weighted, summed as vectors), the
            // half-plane in front of it; the ground behind (the far wall of a pit) is another wedge with another toe
            let (mut px, mut py) = (0.0f64, 0.0f64);
            for &(_, d, e, w, u) in &nodes {
                let x = w * (e - tp * d);
                px += x * u[0];
                py += x * u[1];
            }
            let pl = px.hypot(py);
            if pl > 0.0 {
                nodes.retain(|q| q.4[0] * px + q.4[1] * py > 0.0);
            }
            if nodes.is_empty() {
                continue;
            }
            nodes.sort_by(|x, y| (y.2 / y.1).total_cmp(&(x.2 / x.1)).then(x.0.cmp(&y.0)));
            let (fs, tc, nsl) = culmann_any(&nodes, tp, sl.cohesion_pa, a, 1, sl.largest);
            if !(fs < 1.0) || nsl == 0 {
                continue;
            }
            stood[t] = false;
            // the slide: every node over the plane is cut to it, the cover from the top and then the rock
            let mut parcel = [0i64; NSP];
            let (mut vol, mut dmax, mut cx, mut cy) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            let mut cut_nodes: Vec<(usize, f64)> = Vec::with_capacity(nsl);
            for &(q, d, e, _, _) in &nodes[..nsl] {
                let dz = e - tc * d;
                if dz <= 0.0 {
                    continue;
                }
                cut_nodes.push((q as usize, dz));
            }
            for &(q, dz) in &cut_nodes {
                let mut dh = dz;
                let h = p.thickness(q);
                if h > 0.0 {
                    let take_h = dh.min(h);
                    let got = p.take_depth(q, take_h);
                    for s in 0..NSP {
                        parcel[s] += got[s];
                    }
                    dh -= take_h;
                }
                let r = p.rock[q] as usize;
                if dh > 0.0 && r < p.rocks.len() {
                    let units = p.units_of_lowering(q, dh);
                    if units > 0 {
                        let mut parts = [0i64; NC];
                        split_units(units, &sp.debris, &mut parts);
                        p.cut_bedrock(q, units);
                        p.books.released[r] += units;
                        for c in 0..NC {
                            parcel[r * NC + c] += parts[c];
                        }
                    }
                }
                vol += dz * a;
                dmax = dmax.max(dz);
                let (qi, qj) = ((q % nx) as f64, (q / nx) as f64);
                cx += qi;
                cy += qj;
            }
            let ncut = cut_nodes.len();
            if ncut == 0 {
                continue;
            }
            // the scar's shape: the principal axes of its nodes
            let (mx, my) = (cx / ncut as f64, cy / ncut as f64);
            let (mut sxx, mut syy, mut sxy) = (0.0f64, 0.0f64, 0.0f64);
            for &(q, _) in &cut_nodes {
                let (qx, qy) = ((q % nx) as f64 - mx, (q / nx) as f64 - my);
                sxx += qx * qx;
                syy += qy * qy;
                sxy += qx * qy;
            }
            let nf = ncut as f64;
            let (sxx, syy, sxy) = (sxx / nf + 1.0 / 12.0, syy / nf + 1.0 / 12.0, sxy / nf);
            let tr = sxx + syy;
            let det = sxx * syy - sxy * sxy;
            let disc = (tr * tr / 4.0 - det).max(0.0).sqrt();
            let (l1, l2) = (tr / 2.0 + disc, (tr / 2.0 - disc).max(1.0e-12));
            let axis = 0.5 * (2.0 * sxy).atan2(sxx - syy);
            let rec = SlideRec {
                toe: t as u32,
                nodes: ncut as u32,
                area_m2: nf * a,
                vol_m3: vol,
                depth_max_m: dmax,
                depth_mean_m: vol / (nf * a),
                tan_theta: tc,
                tan_phi: tp,
                fs,
                len_m: 4.0 * l1.sqrt() * dx,
                wid_m: 4.0 * l2.sqrt() * dx,
                axis_deg: axis.to_degrees(),
                fall_deg: (my - tj as f64).atan2(mx - ti as f64).to_degrees(),
            };
            log.push(rec);
            slid += 1;
            st.rock_falls += 1;
            st.moved_kg += parcel.iter().sum::<i64>() as f64 * UNIT_KG;
            touched.clear();
            let len = run_out_into(p, t, &mut parcel, sp, &mut rs, &mut touched, chan, out);
            st.longest_m = st.longest_m.max(len);
            // judged again: the toe, the scar and its neighbours, and where the debris lay
            let mut again: Vec<usize> = touched.clone();
            again.push(t);
            for &(q, _) in &cut_nodes {
                let (qi, qj) = ((q % nx) as i64, (q / nx) as i64);
                for dj in -1..=1i64 {
                    for di in -1..=1i64 {
                        let (ni, nj) = (qi + di, qj + dj);
                        if ni >= 0 && nj >= 0 && ni < nx as i64 && nj < ny as i64 {
                            again.push((nj * nx as i64 + ni) as usize);
                        }
                    }
                }
            }
            for m in again {
                if !queued[m] {
                    queued[m] = true;
                    heap.push((-zkey(p.surface(m)), std::cmp::Reverse(m as u32)));
                }
            }
        }
        st.pops += pops;
        st.passes = st.passes.max(1);
        if slid == 0 {
            break;
        }
        // after slides, the cover once more and the slides only where the ground moved (`_iter` > 0 judges every toe again: a full pass
        // only when the memo is off)
        if memo.is_some() {
            let f1 = relax_core(p, sp, ru, chan, out, false);
            st.moved_kg += f1.moved_kg;
            st.cover_slides += f1.cover_slides;
            break;
        }
    }
    st.pops += rs.pops;
    if let Some(m) = memo {
        m.z = p.surfaces().to_vec();
        m.stable = stood;
        m.calls = m.calls.wrapping_add(1);
    }
    st
}

/// One parcel of debris on its way: the grains still moving and the grains laid down, by species, at a node, and the height the laid
/// grains make there (m of cover).
struct Pend {
    node: u32,
    moving: [i64; NSP],
    laid: [i64; NSP],
    laid_h: f64,
    /// Times debris filled a hollow from here (EROSION v5's `fill_hollow`).
    fills: u32,
}

/// The scratch a run-out uses (made once per relaxation; a run only touches the nodes it reaches).
pub struct RunScratch {
    slot: Vec<u32>,
    pend: Vec<Pend>,
    heap: std::collections::BinaryHeap<(i64, std::cmp::Reverse<u32>)>,
    /// Nodes passed by all the runs so far (the cost).
    pub pops: usize,
    /// EROSION v5's slides: the run reads the ground with what it has laid on it so far (`laid_h`), and debris that reaches a closed
    /// hollow fills it level and spills on from its rim (`fill_hollow`) instead of lying all at the hollow's node.
    fill: bool,
}

const NIL: u32 = u32::MAX;

impl RunScratch {
    pub fn new(nn: usize) -> RunScratch {
        RunScratch { slot: vec![NIL; nn], pend: Vec::new(), heap: std::collections::BinaryHeap::new(), pops: 0, fill: false }
    }

    /// The scratch of EROSION v5's slides: closed hollows fill and spill (`fill_hollow`).
    pub fn filling(nn: usize) -> RunScratch {
        RunScratch { fill: true, ..RunScratch::new(nn) }
    }

    fn laid_h(&self, node: usize) -> f64 {
        if self.slot[node] == NIL { 0.0 } else { self.pend[self.slot[node] as usize].laid_h }
    }

    fn at(&mut self, node: usize) -> usize {
        if self.slot[node] == NIL {
            self.slot[node] = self.pend.len() as u32;
            self.pend.push(Pend { node: node as u32, moving: [0; NSP], laid: [0; NSP], laid_h: 0.0, fills: 0 });
        }
        self.slot[node] as usize
    }

    fn clear(&mut self) {
        for pd in &self.pend {
            self.slot[pd.node as usize] = NIL;
        }
        self.pend.clear();
        self.heap.clear();
    }
}

/// Debris `mov` that reached node `k`, a closed hollow or a flat of the ground as the run found it (with what this run has laid on it):
/// it fills the hollow level, node by node from the lowest of its rim (a local priority flood), until it is spent or the level reaches a
/// rim node that drains (lower ground beyond it, or a held node: an outlet); there the rest spills on (returned: the node it goes on
/// from, as moving debris; the run reads the pond's level from then on, so nothing flows back into it). A node past the rim lower than
/// the level that does not drain is the next hollow: it fills too (so a flat or a row of hollows fills as one pond). A held node higher
/// than the level is a wall. Judgment: a level fill (a debris pond), the species in the same share at every node; a pond of over 4,096
/// nodes is filled level where the flood stopped. `spill_ok` false: nothing spills, the pond spreads level over whatever lies under it.
fn fill_hollow(p: &Patch, k: usize, mov: [i64; NSP], rs: &mut RunScratch, spill_ok: bool) -> Option<usize> {
    use std::collections::{BinaryHeap, HashSet};
    let (nx, ny) = (p.nx as i64, p.ny as i64);
    let e = |rs: &RunScratch, m: usize| p.surface(m) + rs.laid_h(m);
    let nbs = |m: usize| {
        let (i, j) = ((m % p.nx) as i64, (m / p.nx) as i64);
        NB8.iter().filter_map(move |&(di, dj)| {
            let (ni, nj) = (i + di, j + dj);
            if ni < 0 || nj < 0 || ni >= nx || nj >= ny { None } else { Some((nj * nx + ni) as usize) }
        })
    };
    let tot: f64 = (0..NSP).map(|s| mov[s] as f64 * p.inv_bulk(s)).sum();
    let mut lake = vec![k];
    let mut in_lake: HashSet<usize> = HashSet::new();
    in_lake.insert(k);
    let mut seen: HashSet<usize> = HashSet::new();
    seen.insert(k);
    let mut front: BinaryHeap<(std::cmp::Reverse<i64>, u32)> = BinaryHeap::new();
    for q in nbs(k) {
        if seen.insert(q) {
            front.push((std::cmp::Reverse(zkey(e(rs, q))), q as u32));
        }
    }
    let mut level = e(rs, k);
    let mut left = tot;
    let mut spill = None;
    // a node past the rim that the rest only partly fills: (index in `lake`, its depth)
    let mut part: Option<(usize, f64)> = None;
    while let Some((_, q)) = front.pop() {
        let q = q as usize;
        let eq = e(rs, q);
        if eq < level {
            let drains = spill_ok && (p.fixed[q] || nbs(q).any(|n| !in_lake.contains(&n) && e(rs, n) < eq));
            if drains {
                spill = Some(q);
                break;
            }
            // the next hollow, under the level: it fills to the level, or as far as what is left goes
            let deficit = level - eq;
            lake.push(q);
            in_lake.insert(q);
            if deficit >= left || lake.len() >= 4096 {
                part = Some((lake.len() - 1, left));
                left = 0.0;
                break;
            }
            left -= deficit;
        } else {
            if p.fixed[q] {
                // a held node above the level is a wall (it takes no debris)
                continue;
            }
            let need = lake.len() as f64 * (eq - level);
            if need >= left || lake.len() >= 4096 {
                break;
            }
            left -= need;
            level = eq;
            lake.push(q);
            in_lake.insert(q);
        }
        for n in nbs(q) {
            if seen.insert(n) {
                front.push((std::cmp::Reverse(zkey(e(rs, n))), n as u32));
            }
        }
    }
    if spill.is_none() && part.is_none() {
        level += left / lake.len() as f64;
        left = 0.0;
    }
    // each node's depth of debris: to the level, the partly filled one its share
    let depth: Vec<f64> = lake.iter().enumerate().map(|(x, &m)| match part {
        Some((px, d)) if px == x => d,
        _ => (level - e(rs, m)).max(0.0),
    }).collect();
    let used: f64 = depth.iter().sum();
    // what spills on: the share of the parcel the pond did not take (whole units); the pond takes the rest in the parcel's mixture, each
    // node its depth, and the rounding's last units lie at the hollow's node (so a small parcel is laid, not bounced on whole)
    let mut out = [0i64; NSP];
    if spill.is_some() && tot > 0.0 {
        let share = (left / tot).clamp(0.0, 1.0);
        for s in 0..NSP {
            out[s] = ((mov[s] as f64 * share).round() as i64).clamp(0, mov[s]);
        }
    }
    let mut rest = [0i64; NSP];
    for s in 0..NSP {
        rest[s] = mov[s] - out[s];
    }
    let pond: [i64; NSP] = rest;
    if used > 0.0 {
        for (x, &m) in lake.iter().enumerate() {
            if m == k || depth[x] <= 0.0 {
                continue;
            }
            let f = (depth[x] / used).min(1.0);
            let ix = rs.at(m);
            for s in 0..NSP {
                let d = ((pond[s] as f64 * f).floor() as i64).min(rest[s]);
                if d > 0 {
                    rs.pend[ix].laid[s] += d;
                    rs.pend[ix].laid_h += d as f64 * p.inv_bulk(s);
                    rest[s] -= d;
                }
            }
        }
    }
    let ix = rs.at(k);
    for s in 0..NSP {
        if rest[s] > 0 {
            rs.pend[ix].laid[s] += rest[s];
            rs.pend[ix].laid_h += rest[s] as f64 * p.inv_bulk(s);
        }
    }
    match spill {
        Some(q) if out.iter().any(|&v| v > 0) => {
            let ix = rs.at(q);
            for s in 0..NSP {
                rs.pend[ix].moving[s] += out[s];
            }
            Some(q)
        }
        _ => None,
    }
}

/// A node's height as a heap key (micrometres; ties and the rounding cannot break correctness: a node that is popped too early is
/// pushed again when more debris reaches it).
fn zkey(z: f64) -> i64 {
    (z * 1.0e6) as i64
}

/// How much cover (m) a node can take before it stands steeper than its threshold slope above any neighbour (a deposit builds a fan
/// that stands at the threshold hillslope (the rock's `s_crit`: Montgomery 2001), not a tower that would only fail again). Zero where it
/// is already so.
fn room_m(p: &Patch, m: usize) -> f64 {
    let (nx, ny, dx) = (p.nx as i64, p.ny as i64, p.dx);
    let r = p.rock[m] as usize;
    let s_dep = if r < p.rocks.len() { p.rocks[r].s_crit } else { crate::world::fine::S_CRIT };
    let (i, j) = ((m % p.nx) as i64, (m / p.nx) as i64);
    let mut lowest = f64::INFINITY;
    for &(di, dj) in &NB8 {
        let (ni, nj) = (i + di, j + dj);
        if ni < 0 || nj < 0 || ni >= nx || nj >= ny {
            continue;
        }
        let l = if di != 0 && dj != 0 { std::f64::consts::SQRT_2 * dx } else { dx };
        lowest = lowest.min(p.surface((nj * nx + ni) as usize) + s_dep * l);
    }
    (lowest - p.surface(m)).max(0.0)
}

/// Debris from node `start` runs down the surface while the ground stays under its energy line, as one parcel that SHARES over the
/// two neighbours of the steepest facet (Tarboton 1997, `facet.rs`) at every node, so a slope across the grid is followed across the
/// grid and not along a row or a diagonal. The energy line falls `reach_tan` per metre of horizontal distance from the source (Corominas
/// 1996's angle of reach, Heim's ratio H/L: the horizontal distance L is the straight one, Lucas et al. 2014); the debris lays down the
/// share `f` of what arrives as the slope falls from `dep_hi` to `dep_lo`, but no more than a node has room for (`room_m`: a fan, not a
/// tower), and what does not fit goes on downhill past the line until it finds room; where the line meets the ground what is left lies
/// where it stopped (as far as it fits). The ground the debris runs over is the ground when it began to move: what it lays down is added
/// when it has stopped (so a node is passed once, highest first). Returns the farthest horizontal distance reached, m.
pub fn run_out(p: &mut Patch, start: usize, parcel: &mut [i64; NSP], sp: &SlopeParams, rs: &mut RunScratch, touched: &mut Vec<usize>) -> f64 {
    let mut none = Debris::default();
    run_out_into(p, start, parcel, sp, rs, touched, None, &mut none)
}

/// `run_out`, where a channel node (`sinks[k]`) takes whatever reaches it into the river (`out`) and lets none of it go on or lie there.
#[allow(clippy::too_many_arguments)]
pub fn run_out_into(p: &mut Patch, start: usize, parcel: &mut [i64; NSP], sp: &SlopeParams, rs: &mut RunScratch, touched: &mut Vec<usize>, sinks: Option<&[bool]>, out: &mut Debris) -> f64 {
    let is_sink = |k: usize| sinks.is_some_and(|s| s[k]);
    let (nx, ny) = (p.nx, p.ny);
    let dx = p.dx;
    let z_src = p.surface(start);
    let (si, sj) = ((start % nx) as f64, (start / nx) as f64);
    let vol_m3: f64 = (0..NSP).map(|s| parcel[s] as f64 * p.inv_bulk(s)).sum::<f64>() * p.cell_area();
    let reach_tan = (sp.reach_k * vol_m3.max(1.0).powf(sp.reach_exp)).min(sp.reach_cap);
    rs.clear();
    let i0 = rs.at(start);
    rs.pend[i0].moving = *parcel;
    *parcel = [0; NSP];
    rs.heap.push((zkey(z_src), std::cmp::Reverse(start as u32)));
    let mut far = 0.0f64;
    let limit = 64 * (nx + ny) + 256;
    let mut pops = 0usize;
    while let Some((_, std::cmp::Reverse(kk))) = rs.heap.pop() {
        pops += 1;
        rs.pops += 1;
        if pops > limit {
            break;
        }
        let k = kk as usize;
        let ix = rs.slot[k];
        if ix == NIL {
            continue;
        }
        let ix = ix as usize;
        let mov = std::mem::replace(&mut rs.pend[ix].moving, [0; NSP]);
        if mov.iter().all(|&v| v == 0) {
            continue;
        }
        if rs.fill && p.fixed[k] && k != start {
            // EROSION v5: a held node is an outlet, as `dest_split` has it: it takes it all
            for s in 0..NSP {
                rs.pend[ix].laid[s] += mov[s];
            }
            continue;
        }
        if is_sink(k) && !p.fixed[k] {
            // a channel: the river takes it (below)
            for s in 0..NSP {
                rs.pend[ix].laid[s] += mov[s];
            }
            continue;
        }
        let (i, j) = (k % nx, k / nx);
        // where it can go: the facet's two neighbours that lie under the energy line (the first step is always free)
        let facet = if rs.fill {
            let rsr = &*rs;
            facet::steepest_by(|m| p.surface(m) + rsr.laid_h(m), nx, ny, dx, i, j)
        } else {
            facet::steepest(p.surfaces(), nx, ny, dx, i, j)
        };
        let mut dest = [(usize::MAX, 0.0f64); 2];
        let mut nd = 0;
        let mut slope = 0.0;
        let mut forced = false;
        if let Some(f) = facet {
            slope = f.s;
            for (m, w) in [(f.a, f.wa), (f.b, f.wb)] {
                if w <= 0.0 {
                    continue;
                }
                let (mi, mj) = ((m % nx) as f64 - si, (m / nx) as f64 - sj);
                let line = z_src - reach_tan * dx * mi.hypot(mj);
                let zm = if rs.fill { p.surface(m) + rs.laid_h(m) } else { p.surface(m) };
                if k == start || zm <= line {
                    dest[nd] = (m, w);
                    nd += 1;
                }
            }
            if nd == 0 {
                // the ground meets the energy line: it stops here as far as it fits, and what does not fit is squeezed on downhill
                for (m, w) in [(f.a, f.wa), (f.b, f.wb)] {
                    if w > 0.0 {
                        dest[nd] = (m, w);
                        nd += 1;
                    }
                }
                forced = true;
            }
        }
        if nd == 0 && rs.fill && !p.fixed[k] {
            // EROSION v5: a closed hollow fills and spills (a safety bound: after 64 fills from one node in a run, what comes again
            // fills a level pond there and spills no more; judgment)
            rs.pend[ix].fills += 1;
            let spill_ok = rs.pend[ix].fills <= 64;
            if let Some(q) = fill_hollow(p, k, mov, rs, spill_ok) {
                let (mi, mj) = ((q % nx) as f64 - si, (q / nx) as f64 - sj);
                far = far.max(dx * mi.hypot(mj));
                rs.heap.push((zkey(p.surface(q)), std::cmp::Reverse(q as u32)));
            }
            continue;
        }
        if nd == 0 {
            // a pit or a flat: it lies here
            for s in 0..NSP {
                rs.pend[ix].laid[s] += mov[s];
            }
            continue;
        }
        let wsum: f64 = dest[..nd].iter().map(|d| d.1).sum();
        // the share of what arrives that stays as the slope falls
        let fdep = if forced { 0.0 } else if slope >= sp.dep_hi { 0.0 } else if slope <= sp.dep_lo { 1.0 } else { (sp.dep_hi - slope) / (sp.dep_hi - sp.dep_lo) };
        let mut mx = [0usize; 2];
        let mut arrived = [false; 2];
        for q in 0..nd {
            mx[q] = rs.at(dest[q].0);
        }
        // a stopped parcel (forced) lays down what fits here first
        if forced {
            let room = (room_m(p, k) - rs.pend[ix].laid_h).max(0.0);
            let mut want = 0.0;
            for s in 0..NSP {
                want += mov[s] as f64 * p.inv_bulk(s);
            }
            let keep = if want > 0.0 { (room / want).min(1.0) } else { 1.0 };
            let mut left = mov;
            for s in 0..NSP {
                let d = (mov[s] as f64 * keep).floor() as i64;
                if d > 0 {
                    rs.pend[ix].laid[s] += d;
                    rs.pend[ix].laid_h += d as f64 * p.inv_bulk(s);
                    left[s] -= d;
                }
            }
            for s in 0..NSP {
                dest_split(&mut rs.pend, &mx, &dest, nd, wsum, s, left[s], 0.0, p, &mut arrived, false);
            }
        } else {
            for s in 0..NSP {
                dest_split(&mut rs.pend, &mx, &dest, nd, wsum, s, mov[s], fdep, p, &mut arrived, true);
            }
        }
        for q in 0..nd {
            if arrived[q] {
                let m = dest[q].0;
                let (mi, mj) = ((m % nx) as f64 - si, (m / nx) as f64 - sj);
                far = far.max(dx * mi.hypot(mj));
                rs.heap.push((zkey(p.surface(m)), std::cmp::Reverse(m as u32)));
            }
        }
    }
    // what is still moving (the safety limit) and everything laid down is added to the ground
    for ix in 0..rs.pend.len() {
        let node = rs.pend[ix].node as usize;
        let mut any = false;
        let river = is_sink(node) && !p.fixed[node];
        for s in 0..NSP {
            let v = rs.pend[ix].laid[s] + rs.pend[ix].moving[s];
            if v > 0 {
                if river {
                    out.add(node, s, v);
                } else {
                    deposit(p, node, s, v);
                    any = true;
                }
            }
        }
        if any {
            touched.push(node);
        }
    }
    rs.clear();
    far
}

/// Share `v` units of species `s` over the destinations in whole units (the first its rounded share, the last the rest); at each,
/// lay down the share `fdep` of what arrives (all of it at an outlet), within the room the node has (`room_m`, when `capped`),
/// and the rest goes on moving.
#[allow(clippy::too_many_arguments)]
fn dest_split(pend: &mut [Pend], mx: &[usize; 2], dest: &[(usize, f64); 2], nd: usize, wsum: f64, s: usize, v: i64, fdep: f64, p: &Patch, arrived: &mut [bool; 2], capped: bool) {
    if v == 0 {
        return;
    }
    let first = if nd == 1 { v } else { ((v as f64 * dest[0].1 / wsum).round() as i64).clamp(0, v) };
    let parts = [first, v - first];
    for q in 0..nd {
        let part = parts[q];
        if part == 0 {
            continue;
        }
        let m = dest[q].0;
        if p.fixed[m] {
            // an outlet takes it all
            pend[mx[q]].laid[s] += part;
            continue;
        }
        let mut d = ((part as f64 * fdep).round() as i64).min(part);
        if d > 0 {
            if capped {
                let room = (room_m(p, m) - pend[mx[q]].laid_h).max(0.0);
                let h = d as f64 * p.inv_bulk(s);
                if h > room {
                    d = (room / p.inv_bulk(s)).floor() as i64;
                }
            }
        }
        if d > 0 {
            pend[mx[q]].laid[s] += d;
            pend[mx[q]].laid_h += d as f64 * p.inv_bulk(s);
        }
        pend[mx[q]].moving[s] += part - d;
        if part - d > 0 {
            arrived[q] = true;
        }
    }
}
