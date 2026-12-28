//! The fine ground: the land under the realm's 1 km cells, made by the processes that make land at that scale. The
//! settings know one height a square kilometre; inside it the ground has valleys and ridges, and their spacing and
//! depth are set by the rivers that cut and the slopes that creep, not by noise.
//!
//! A TILE of the map (`TILE_M` square plus `MARGIN_M` round it) is laid on a grid of `DX_M` nodes and run to a steady
//! landscape under:
//!
//!  * UPLIFT at the cell's own rate of lowering, so that the land holds while it wears: Ahnert 1970's denudation per unit
//!    relief (`globe::AHNERT_PER_MYR`, `denudation.md` 3.2; judgment: a cell's relief is its height over the lowest of
//!    its eight neighbours, or over the sea), laid between the cells' middles.
//!  * RIVERS: E = K A^m S^n (Stock & Montgomery 1999; `chem::river::Set`: m 0.4, n 1, K by the rock the node stands in,
//!    `river::Set::k`), solved implicitly down the flow lines (Braun & Willett 2013's O(n) scheme: stable at any step),
//!    the water routed by steepest descent over the ground with its hollows filled (priority flood, Barnes et al. 2014,
//!    so every node drains to the tile's edge or the sea).
//!  * CREEP: dz/dt = D lap z (Culling's linear law, `hillslope-creep.md` 1.0) with D for a lifeless world (judgment: the
//!    geometric mean of Hurst et al. 2013's unvegetated arid sites, 5.1e-5 to 3.3e-3 m2/yr, = 4.1e-4 m2/yr; a world with
//!    life (`chem::island::Settings::life`; the caller says) takes Struble & Roering 2021's Oregon Coast Range 0.003 m2/yr).
//!  * THE STEEPEST SLOPE: ground steeper than the threshold hillslope (tan 32 deg, `S_CRIT`: Montgomery 2001) fails to
//!    it down its fall line.
//!
//! The run starts from the cells' heights through C1 splines (`coarse_smooth`; the uplift too) with a seeded roughness of a metre (judgment: the initial
//! condition only; the run erases it) and stops when the ground's mean rate of change is under 2 % of the mean uplift,
//! or at `T_MAX_MYR`. Then each cell's mean is put back to its own height (the cells' offsets laid bilinear and taken
//! off), so the fine ground averages to the settings' ground.
//!
//! The benchmark (printed, not asserted): first-order valleys every 6.4 to 12.7 Lc, Lc = (D/K)^(1/(2m+1)) (Perron,
//! Kirchner & Dietrich 2009, `stream-spacing.md` 2.5).
//!
//! The sea and the tile's edge are base level (fixed). Not here: deposition (filled hollows are routed over, not
//! filled with sediment), landslides beyond the threshold slope, glaciers, a runoff that varies (K is at the river
//! law's reference runoff). Tiles are made one at a time; two tiles meet at their margins, which are not blended yet.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::chem::river::{Lith, Set as RiverSet};
use super::geology::{Rock, Water, H, W};
use super::globe::AHNERT_PER_MYR;
use super::settings::Settings;

/// The grid's spacing, the tile's side and its margin, m.
pub const DX_M: f64 = 16.0;
pub const TILE_M: f64 = 8000.0;
pub const MARGIN_M: f64 = 2000.0;
/// The run's step and its longest time, years.
pub const DT_YR: f64 = 50_000.0;
pub const T_MAX_MYR: f64 = 60.0;
/// Creep, m2/yr (module doc).
pub const D_LIFELESS: f64 = 4.1e-4;
pub const D_LIFE: f64 = 3.0e-3;
/// The steepest slope ground holds, as a gradient: bedrock threshold hillslopes (Montgomery 2001, `rivers-laws.md` 7.1:
/// "Mean slopes are greater in the core of the range, where they are uniformly 28° to 32°"; Larsen & Montgomery 2012:
/// landsliding climbs past 30 deg). judgment: tan 32 deg, the top of that range, as the angle steeper ground fails at.
/// (Roering et al. 1999's S_c = 1.25 is the creep law's own asymptote, which they say "should not be observable in the
/// field": not a failure angle.)
pub const S_CRIT: f64 = 0.624_869_351_909_327_2;

/// The class of a rock for the rivers (`river_realm::lith_of`'s classes, by the settings' rock names).
pub fn lith(r: Rock) -> Lith {
    match r {
        Rock::Gneiss | Rock::Schist | Rock::Granite | Rock::Slate | Rock::Quartzite => Lith::Crystalline,
        Rock::Basalt | Rock::Seafloor => Lith::Lava,
        Rock::Tuff | Rock::Breccia => Lith::Volcaniclastic,
        Rock::Limestone | Rock::Chalk | Rock::Marble => Lith::Carbonate,
        Rock::Sandstone | Rock::Shale | Rock::Peat | Rock::Coal | Rock::Ironstone => Lith::Clastic,
        Rock::Salt => Lith::Salt,
    }
}

/// One tile of fine ground.
#[derive(Clone, Debug)]
pub struct Tile {
    pub key: (i32, i32),
    /// The map metres of node (0, 0), and the nodes a side.
    pub x0: f64,
    pub y0: f64,
    pub n: usize,
    pub z: Vec<f32>,
    /// Drained area, m2, and the node each drains to (itself at base level).
    pub area: Vec<f32>,
    pub recv: Vec<u32>,
    pub fixed: Vec<bool>,
    /// The run: years run, and the last step's mean rate of change over the mean uplift.
    pub years: f64,
    pub settle: f64,
    pub d: f64,
    /// Signed distance to the shoreline (the ground's 0 m line), m: positive under the sea, negative on land, capped at
    /// `SHORE_CAP_M` (made from `z` by `Tile::shore_field`, not stored on disk).
    pub shore: Vec<f32>,
}

/// How far the shoreline's distance is followed, m.
pub const SHORE_CAP_M: f64 = 1500.0;

impl Tile {
    /// The ground at map metres, bilinear between nodes; None off the tile.
    pub fn height(&self, mx: f64, my: f64) -> Option<f64> {
        let fx = (mx - self.x0) / DX_M;
        let fy = (my - self.y0) / DX_M;
        if fx < 0.0 || fy < 0.0 || fx > (self.n - 1) as f64 || fy > (self.n - 1) as f64 {
            return None;
        }
        let (i, j) = ((fx.floor() as usize).min(self.n - 2), (fy.floor() as usize).min(self.n - 2));
        let (tx, ty) = (fx - i as f64, fy - j as f64);
        let at = |i: usize, j: usize| f64::from(self.z[j * self.n + i]);
        Some(at(i, j) * (1.0 - tx) * (1.0 - ty) + at(i + 1, j) * tx * (1.0 - ty) + at(i, j + 1) * (1.0 - tx) * ty + at(i + 1, j + 1) * tx * ty)
    }

    /// The node nearest map metres.
    pub fn node(&self, mx: f64, my: f64) -> Option<usize> {
        let i = ((mx - self.x0) / DX_M).round();
        let j = ((my - self.y0) / DX_M).round();
        if i < 0.0 || j < 0.0 || i >= self.n as f64 || j >= self.n as f64 {
            return None;
        }
        Some(j as usize * self.n + i as usize)
    }

    pub fn xy(&self, k: usize) -> (f64, f64) {
        (self.x0 + (k % self.n) as f64 * DX_M, self.y0 + (k / self.n) as f64 * DX_M)
    }

    /// Whether map metres lie in the tile's core (not its margin).
    pub fn core(&self, mx: f64, my: f64) -> bool {
        let (cx, cy) = (f64::from(self.key.0) * TILE_M, f64::from(self.key.1) * TILE_M);
        mx >= cx && my >= cy && mx < cx + TILE_M && my < cy + TILE_M
    }
}

fn h01(a: u64, b: u64, s: u32) -> f64 {
    let mut x = a.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ b.wrapping_mul(0xc2b2_ae3d_27d4_eb4f) ^ u64::from(s).wrapping_mul(0x1656_67b1_9e37_79f9);
    x ^= x >> 31;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

/// The cells' heights laid bilinear between their middles (the settings' ground; `voxel::Voxels::surface_m`).
pub fn coarse(s: &Settings, mx: f64, my: f64) -> f64 {
    let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
    let (x0, y0) = (fx.floor(), fy.floor());
    let (tx, ty) = (fx - x0, fy - y0);
    let (x0, y0) = (x0 as i32, y0 as i32);
    let h = |x: i32, y: i32| f64::from(s.cell(x.clamp(0, W - 1), y.clamp(0, H - 1)).height);
    h(x0, y0) * (1.0 - tx) * (1.0 - ty) + h(x0 + 1, y0) * tx * (1.0 - ty) + h(x0, y0 + 1) * (1.0 - tx) * ty + h(x0 + 1, y0 + 1) * tx * ty
}

/// A field given at the cells' middles, read at map metres through Catmull-Rom splines (C1: no creases along the lines
/// through the cells' middles, which a bilinear field has and the fine run would carve into straight scarps).
pub fn smooth_cells(f: &dyn Fn(i32, i32) -> f64, mx: f64, my: f64) -> f64 {
    let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
    let (x0, y0) = (fx.floor(), fy.floor());
    let (tx, ty) = (fx - x0, fy - y0);
    let (x0, y0) = (x0 as i32, y0 as i32);
    let cr = |p: [f64; 4], t: f64| {
        0.5 * (2.0 * p[1] + (-p[0] + p[2]) * t + (2.0 * p[0] - 5.0 * p[1] + 4.0 * p[2] - p[3]) * t * t + (-p[0] + 3.0 * p[1] - 3.0 * p[2] + p[3]) * t * t * t)
    };
    let mut rows = [0.0; 4];
    for (r, dy) in (-1..=2).enumerate() {
        let p = [f(x0 - 1, y0 + dy), f(x0, y0 + dy), f(x0 + 1, y0 + dy), f(x0 + 2, y0 + dy)];
        rows[r] = cr(p, tx);
    }
    cr(rows, ty)
}

/// The cells' heights through `smooth_cells`: the ground the fine run starts from and is held to.
pub fn coarse_smooth(s: &Settings, mx: f64, my: f64) -> f64 {
    smooth_cells(&|x, y| f64::from(s.cell(x.clamp(0, W - 1), y.clamp(0, H - 1)).height), mx, my)
}

/// A cell's uplift, m/yr: Ahnert's lowering of its relief (module doc).
pub fn uplift(s: &Settings, x: i32, y: i32) -> f64 {
    let c = s.cell(x.clamp(0, W - 1), y.clamp(0, H - 1));
    if c.water == Water::Sea {
        return 0.0;
    }
    let h = f64::from(c.height).max(0.0);
    let mut low = h;
    for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)] {
        let (nx, ny) = (x + dx, y + dy);
        if (0..W).contains(&nx) && (0..H).contains(&ny) {
            low = low.min(f64::from(s.cell(nx, ny).height).max(0.0));
        }
    }
    AHNERT_PER_MYR * (h - low) * 1.0e-6
}

/// Make a tile: `rock(mx, my, z)` is the rock at a point (the voxels' `rock_at`), read for each node's K.
pub fn make(s: &Settings, key: (i32, i32), life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock) -> Tile {
    let n = ((TILE_M + 2.0 * MARGIN_M) / DX_M) as usize + 1;
    let (x0, y0) = (f64::from(key.0) * TILE_M - MARGIN_M, f64::from(key.1) * TILE_M - MARGIN_M);
    let nn = n * n;
    let set = RiverSet::default();
    let d = if life { D_LIFE } else { D_LIFELESS };
    let mut z0 = vec![0.0f64; nn];
    let mut z = vec![0.0f64; nn];
    let mut u = vec![0.0f64; nn];
    let mut fixed = vec![false; nn];
    for j in 0..n {
        for i in 0..n {
            let k = j * n + i;
            let (mx, my) = (x0 + i as f64 * DX_M, y0 + j as f64 * DX_M);
            z0[k] = coarse_smooth(s, mx, my);
            let (cx, cy) = ((mx / 1000.0).floor() as i32, (my / 1000.0).floor() as i32);
            let off = !(0.0..f64::from(W) * 1000.0).contains(&mx) || !(0.0..f64::from(H) * 1000.0).contains(&my);
            let sea = off || s.cell(cx.clamp(0, W - 1), cy.clamp(0, H - 1)).water == Water::Sea;
            fixed[k] = i == 0 || j == 0 || i == n - 1 || j == n - 1 || (sea && z0[k] <= 0.0);
            // the uplift between the cells' middles
            let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
            let (ax, ay) = (fx.floor(), fy.floor());
            let (tx, ty) = (fx - ax, fy - ay);
            let (ax, ay) = (ax as i32, ay as i32);
            let _ = (tx, ty, ax, ay);
            u[k] = smooth_cells(&|x, y| uplift(s, x, y), mx, my).max(0.0);
            if fixed[k] {
                u[k] = 0.0;
            }
            // judgment: a metre of seeded roughness, the start only
            z[k] = z0[k] + if fixed[k] { 0.0 } else { h01(k as u64, (key.0 as i64 * 7919 + key.1 as i64) as u64, s.roll) - 0.5 };
        }
    }
    let mut kk = vec![0.0f64; nn];
    let read_k = |z: &[f64], kk: &mut [f64]| {
        for k in 0..nn {
            let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
            let l = lith(rock(mx, my, z[k] - 0.5));
            kk[k] = set.k[l as usize];
        }
    };
    read_k(&z, &mut kk);
    let mean_u = u.iter().sum::<f64>() / nn as f64;
    let nb: [(i64, i64, f64); 8] = [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0), (1, 1, std::f64::consts::SQRT_2), (-1, 1, std::f64::consts::SQRT_2), (1, -1, std::f64::consts::SQRT_2), (-1, -1, std::f64::consts::SQRT_2)];
    let mut recv = vec![0u32; nn];
    let mut area = vec![0.0f64; nn];
    let mut order: Vec<u32> = Vec::with_capacity(nn);
    let mut years = 0.0;
    let mut settle = f64::INFINITY;
    let steps = (T_MAX_MYR * 1.0e6 / DT_YR) as usize;
    let mut zf = vec![0.0f64; nn];
    let mut done = vec![false; nn];
    for step in 0..steps {
        let before = z.clone();
        for k in 0..nn {
            z[k] += u[k] * DT_YR;
        }
        // priority flood from the fixed nodes: each node is reached from the one it drains to
        order.clear();
        done.iter_mut().for_each(|x| *x = false);
        let mut heap: BinaryHeap<Reverse<(i64, u32)>> = BinaryHeap::new();
        let key_of = |v: f64| (v * 1.0e4) as i64;
        for k in 0..nn {
            if fixed[k] {
                zf[k] = z[k];
                recv[k] = k as u32;
                done[k] = true;
                heap.push(Reverse((key_of(zf[k]), k as u32)));
            }
        }
        while let Some(Reverse((_, k))) = heap.pop() {
            let k = k as usize;
            order.push(k as u32);
            let (i, j) = ((k % n) as i64, (k / n) as i64);
            for &(dx, dy, _) in &nb {
                let (ni, nj) = (i + dx, j + dy);
                if ni < 0 || nj < 0 || ni >= n as i64 || nj >= n as i64 {
                    continue;
                }
                let m = (nj as usize) * n + ni as usize;
                if done[m] {
                    continue;
                }
                done[m] = true;
                zf[m] = z[m].max(zf[k] + 1.0e-4);
                recv[m] = k as u32;
                heap.push(Reverse((key_of(zf[m]), m as u32)));
            }
        }
        // steepest descent over the filled ground where it is lower than the flood's choice
        for &k in &order {
            let k = k as usize;
            if fixed[k] {
                continue;
            }
            let (i, j) = ((k % n) as i64, (k / n) as i64);
            let mut best = (recv[k] as usize, (zf[k] - zf[recv[k] as usize]) / DX_M);
            for &(dx, dy, w) in &nb {
                let (ni, nj) = (i + dx, j + dy);
                if ni < 0 || nj < 0 || ni >= n as i64 || nj >= n as i64 {
                    continue;
                }
                let m = (nj as usize) * n + ni as usize;
                let sl = (zf[k] - zf[m]) / (w * DX_M);
                if sl > best.1 && zf[m] < zf[k] {
                    best = (m, sl);
                }
            }
            recv[k] = best.0 as u32;
        }
        // the order must put every receiver before its giver: redo it as a walk from the base level
        // children of each node, flat: counts, starts, then the list
        let mut start = vec![0u32; nn + 1];
        for k in 0..nn {
            if recv[k] as usize != k {
                start[recv[k] as usize + 1] += 1;
            }
        }
        for k in 0..nn {
            start[k + 1] += start[k];
        }
        let mut fill = start.clone();
        let mut kids = vec![0u32; start[nn] as usize];
        for k in 0..nn {
            let r = recv[k] as usize;
            if r != k {
                kids[fill[r] as usize] = k as u32;
                fill[r] += 1;
            }
        }
        order.clear();
        let mut stack: Vec<u32> = (0..nn).filter(|&k| recv[k] as usize == k).map(|k| k as u32).collect();
        while let Some(k) = stack.pop() {
            order.push(k);
            let k = k as usize;
            stack.extend_from_slice(&kids[start[k] as usize..start[k + 1] as usize]);
        }
        // drained area
        area.iter_mut().for_each(|a| *a = DX_M * DX_M);
        for &k in order.iter().rev() {
            let r = recv[k as usize] as usize;
            if r != k as usize {
                area[r] += area[k as usize];
            }
        }
        // the rivers, implicitly (n = 1), receivers first
        for &k in &order {
            let k = k as usize;
            let r = recv[k] as usize;
            if r == k || fixed[k] {
                continue;
            }
            let (i, j, ri, rj) = (k % n, k / n, r % n, r / n);
            let len = if i != ri && j != rj { std::f64::consts::SQRT_2 * DX_M } else { DX_M };
            if z[k] <= z[r] {
                continue;
            }
            let f = kk[k] * area[k].powf(set.m) * DT_YR / len;
            z[k] = (z[k] + f * z[r]) / (1.0 + f);
        }
        // creep, explicit (stable: D dt / dx2 = 0.08 at 16 m)
        let lap: Vec<f64> = (0..nn)
            .map(|k| {
                let (i, j) = (k % n, k / n);
                if fixed[k] || i == 0 || j == 0 || i == n - 1 || j == n - 1 {
                    return 0.0;
                }
                (z[k - 1] + z[k + 1] + z[k - n] + z[k + n] - 4.0 * z[k]) / (DX_M * DX_M)
            })
            .collect();
        for k in 0..nn {
            z[k] += d * DT_YR * lap[k];
        }
        // the steepest slope: ground steeper than the critical gradient down its fall line (toward the node it drains to)
        // fails to it, receivers first (judgment: down the fall line only; clipping against all eight neighbours carves
        // eight-sided pyramids with compass-aligned faces)
        for &k in &order {
            let k = k as usize;
            let r = recv[k] as usize;
            if fixed[k] || r == k {
                continue;
            }
            let (i, j, ri, rj) = (k % n, k / n, r % n, r / n);
            let len = if i != ri && j != rj { std::f64::consts::SQRT_2 * DX_M } else { DX_M };
            let lim = z[r] + S_CRIT * len;
            if z[k] > lim {
                z[k] = lim;
            }
        }
        years += DT_YR;
        let rate = (0..nn).map(|k| (z[k] - before[k]).abs()).sum::<f64>() / nn as f64 / DT_YR;
        settle = if mean_u > 0.0 { rate / mean_u } else { 0.0 };
        if step % 40 == 39 {
            read_k(&z, &mut kk);
        }
        if step > 40 && settle < 0.02 {
            break;
        }
    }
    // each cell's mean back to the cells' own ground: the offsets per cell (fine minus the cells' bilinear ground) laid
    // bilinear between the cells' middles and taken off, repeated until the worst cell is within a decimetre (a bilinear
    // field of offsets does not hand each cell exactly its own mean, so the residue is taken again)
    let (cx0, cy0) = ((x0 / 1000.0).floor() as i32 - 1, (y0 / 1000.0).floor() as i32 - 1);
    let cw = ((n as f64 * DX_M) / 1000.0).ceil() as i32 + 3;
    // diagnostic switch: FINE_NO_MEAN=1 leaves the run's ground as it is
    let passes = if std::env::var("FINE_NO_MEAN").is_ok_and(|v| v == "1") { 0 } else { 40 };
    for _pass in 0..passes.max(1) {
        if passes == 0 {
            break;
        }
        let mut sum = vec![0.0f64; (cw * cw) as usize];
        let mut cnt = vec![0.0f64; (cw * cw) as usize];
        for k in 0..nn {
            if fixed[k] {
                continue;
            }
            let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
            let (cx, cy) = ((mx / 1000.0).floor() as i32 - cx0, (my / 1000.0).floor() as i32 - cy0);
            if (0..cw).contains(&cx) && (0..cw).contains(&cy) {
                sum[(cy * cw + cx) as usize] += z[k] - z0[k];
                cnt[(cy * cw + cx) as usize] += 1.0;
            }
        }
        let worst = (0..sum.len()).filter(|&k| cnt[k] > 0.0).map(|k| (sum[k] / cnt[k]).abs()).fold(0.0, f64::max);
        if worst < 0.1 {
            break;
        }
        let off = |cx: i32, cy: i32| {
            let (a, b) = ((cx - cx0).clamp(0, cw - 1), (cy - cy0).clamp(0, cw - 1));
            let k = (b * cw + a) as usize;
            if cnt[k] > 0.0 { sum[k] / cnt[k] } else { 0.0 }
        };
        for k in 0..nn {
            if fixed[k] {
                continue;
            }
            let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
            // the offsets through the same C1 splines as the ground (a bilinear field of them draws the cells' lines)
            let o = smooth_cells(&off, mx, my);
            z[k] -= o;
        }
        // the offsets tilt the ground, and a wall beside a channel that does not drain it is steeper than the fall-line
        // rule sees: every node fails to no higher than each neighbour's settled ground plus the threshold's rise (a
        // shortest-path settle from the lowest node, exact; once per pass, so the means and the slopes settle together)
        settle_threshold(&mut z, &fixed, n);
    }
    let mut t = Tile { key, x0, y0, n, z: z.iter().map(|&v| v as f32).collect(), area: area.iter().map(|&v| v as f32).collect(), recv, fixed, years, settle, d, shore: Vec::new() };
    t.shore_field();
    t
}

impl Tile {
    /// The shoreline's signed distance at every node: a two-pass chamfer (3-4) distance transform from the nodes on the
    /// other side of the 0 m line, run once for the sea and once for the land.
    pub fn shore_field(&mut self) {
        let n = self.n;
        let cap = (SHORE_CAP_M / DX_M * 3.0) as i32;
        let side = |want_sea: bool| -> Vec<i32> {
            // distance (chamfer units, 3 a node) from the nearest node of the other side
            let mut d = vec![cap; n * n];
            for k in 0..n * n {
                let sea = self.z[k] <= 0.0;
                if sea != want_sea {
                    d[k] = 0;
                }
            }
            for j in 0..n {
                for i in 0..n {
                    let k = j * n + i;
                    let mut v = d[k];
                    if i > 0 { v = v.min(d[k - 1] + 3); }
                    if j > 0 { v = v.min(d[k - n] + 3); }
                    if i > 0 && j > 0 { v = v.min(d[k - n - 1] + 4); }
                    if i + 1 < n && j > 0 { v = v.min(d[k - n + 1] + 4); }
                    d[k] = v;
                }
            }
            for j in (0..n).rev() {
                for i in (0..n).rev() {
                    let k = j * n + i;
                    let mut v = d[k];
                    if i + 1 < n { v = v.min(d[k + 1] + 3); }
                    if j + 1 < n { v = v.min(d[k + n] + 3); }
                    if i + 1 < n && j + 1 < n { v = v.min(d[k + n + 1] + 4); }
                    if i > 0 && j + 1 < n { v = v.min(d[k + n - 1] + 4); }
                    d[k] = v;
                }
            }
            d
        };
        let sea = side(true);
        let land = side(false);
        self.shore = (0..n * n)
            .map(|k| {
                // half a node to the line itself
                if self.z[k] <= 0.0 { (f64::from(sea[k]) / 3.0 * DX_M - 0.5 * DX_M).max(0.0) as f32 } else { -((f64::from(land[k]) / 3.0 * DX_M - 0.5 * DX_M).max(0.0) as f32) }
            })
            .collect();
    }

    /// The shoreline's signed distance at map metres, bilinear between nodes.
    pub fn shore_at(&self, mx: f64, my: f64) -> Option<f64> {
        let fx = (mx - self.x0) / DX_M;
        let fy = (my - self.y0) / DX_M;
        if fx < 0.0 || fy < 0.0 || fx > (self.n - 1) as f64 || fy > (self.n - 1) as f64 {
            return None;
        }
        let (i, j) = ((fx.floor() as usize).min(self.n - 2), (fy.floor() as usize).min(self.n - 2));
        let (tx, ty) = (fx - i as f64, fy - j as f64);
        let at = |i: usize, j: usize| f64::from(self.shore[j * self.n + i]);
        Some(at(i, j) * (1.0 - tx) * (1.0 - ty) + at(i + 1, j) * tx * (1.0 - ty) + at(i, j + 1) * (1.0 - tx) * ty + at(i + 1, j + 1) * tx * ty)
    }

    /// The tile as bytes (a cache on disk; the same on every machine, since `make` is).
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut b = Vec::with_capacity(48 + self.n * self.n * 13);
        for v in [self.key.0 as i64, self.key.1 as i64, self.n as i64] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for v in [self.x0, self.y0, self.years, self.settle, self.d] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for k in 0..self.n * self.n {
            b.extend_from_slice(&self.z[k].to_le_bytes());
            b.extend_from_slice(&self.area[k].to_le_bytes());
            b.extend_from_slice(&self.recv[k].to_le_bytes());
            b.push(u8::from(self.fixed[k]));
        }
        b
    }
    pub fn from_bytes(b: &[u8]) -> Option<Tile> {
        let i64_at = |o: usize| b.get(o..o + 8).map(|s| i64::from_le_bytes(s.try_into().unwrap()));
        let f64_at = |o: usize| b.get(o..o + 8).map(|s| f64::from_le_bytes(s.try_into().unwrap()));
        let (kx, ky, n) = (i64_at(0)?, i64_at(8)?, i64_at(16)? as usize);
        let (x0, y0, years, settle, d) = (f64_at(24)?, f64_at(32)?, f64_at(40)?, f64_at(48)?, f64_at(56)?);
        let mut t = Tile { key: (kx as i32, ky as i32), x0, y0, n, z: Vec::new(), area: Vec::new(), recv: Vec::new(), fixed: Vec::new(), years, settle, d, shore: Vec::new() };
        let mut o = 64;
        for _ in 0..n * n {
            let s = b.get(o..o + 13)?;
            t.z.push(f32::from_le_bytes(s[0..4].try_into().unwrap()));
            t.area.push(f32::from_le_bytes(s[4..8].try_into().unwrap()));
            t.recv.push(u32::from_le_bytes(s[8..12].try_into().unwrap()));
            t.fixed.push(s[12] != 0);
            o += 13;
        }
        t.shore_field();
        Some(t)
    }
}

/// Every node to no more than each neighbour's settled height plus `S_CRIT` times their distance (Dijkstra from the lowest;
/// fixed nodes keep their height), and no higher than the eikonal threshold surface |grad z| = `S_CRIT` reaching it from
/// the nodes settled before it (the fast-marching update of Sethian 1996 on the four axis neighbours). The eight
/// directions alone leave a threshold slope an octagonal cone of planar facets; the eikonal surface is the cone itself.
/// Both bounds are at or above the exact (Euclidean) envelope, so the ground is never lowered past what the threshold
/// demands.
pub fn settle_threshold(z: &mut [f64], fixed: &[bool], n: usize) {
    let nn = n * n;
    let key = |v: f64| (v * 1.0e4).round() as i64;
    let mut done = vec![false; nn];
    let mut heap: BinaryHeap<Reverse<(i64, u32)>> = (0..nn).map(|k| Reverse((key(z[k]), k as u32))).collect();
    let nb: [(i64, i64, f64); 8] = [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0), (1, 1, std::f64::consts::SQRT_2), (-1, 1, std::f64::consts::SQRT_2), (1, -1, std::f64::consts::SQRT_2), (-1, -1, std::f64::consts::SQRT_2)];
    let f = S_CRIT * DX_M;
    while let Some(Reverse((hk, k))) = heap.pop() {
        let k = k as usize;
        if done[k] || hk != key(z[k]) {
            continue;
        }
        done[k] = true;
        let (i, j) = ((k % n) as i64, (k / n) as i64);
        for &(dx, dy, w) in &nb {
            let (ni, nj) = (i + dx, j + dy);
            if ni < 0 || nj < 0 || ni >= n as i64 || nj >= n as i64 {
                continue;
            }
            let m = (nj as usize) * n + ni as usize;
            if done[m] || fixed[m] {
                continue;
            }
            let mut lim = z[k] + S_CRIT * w * DX_M;
            // the eikonal update from m's settled axis neighbours
            let settled = |a: i64, b: i64| -> f64 {
                if a < 0 || b < 0 || a >= n as i64 || b >= n as i64 {
                    return f64::INFINITY;
                }
                let q = (b as usize) * n + a as usize;
                if done[q] { z[q] } else { f64::INFINITY }
            };
            let ax = settled(ni - 1, nj).min(settled(ni + 1, nj));
            let ay = settled(ni, nj - 1).min(settled(ni, nj + 1));
            let eik = if ax.is_finite() && ay.is_finite() && (ax - ay).abs() < f {
                0.5 * (ax + ay + (2.0 * f * f - (ax - ay) * (ax - ay)).sqrt())
            } else {
                ax.min(ay) + f
            };
            lim = lim.min(eik);
            if z[m] > lim {
                z[m] = lim;
                heap.push(Reverse((key(z[m]), m as u32)));
            }
        }
    }
}

/// Lc = (D/K)^(1/(2m+1)), m (Perron et al. 2009).
pub fn lc_m(d: f64, k: f64, m: f64) -> f64 {
    (d / k).powf(1.0 / (2.0 * m + 1.0))
}

// ---------------------------------------------------------------------------------------------------------------------
// v8: the fine ground as the steady state of the live erosion engine's own laws
// ---------------------------------------------------------------------------------------------------------------------
//
// `make` (v7, the tiles under the key `fine-v7`) runs laws of its own: D8 routing, a fall-line clip that deletes mass, soil as rock
// volume, creep on bare rock, one threshold for every rock, and a mean-fit that offsets heights after the run. The live engine
// (`erosion`) runs others, so the v7 ground drifts as soon as it runs (`docs/WORLD-EROSION.md` 8). `make_v8` builds the tile WITH the
// live engine: the tile is a `Patch`, the forcing a `Climate` read from the settings as `erosion::RealmSource` reads it, and the run is
// `Erosion::step` itself (D-infinity routing, bedrock incision over every receiver, sediment carried and sorted, soil produced and
// crept as cover, failure as a cascade with its debris, each rock at its own threshold, uplift in rock volume, frost and karst), so
// the tile is the engine's steady state by construction. Not run: the wind and the waves (they move sand at the coast over years, not
// the ground's form over the millions of years of the steady state).
//
// THE MEAN-FIT IS BY UPLIFT. Each 1 km cell's mean must be the settings' height. The steady ground's relief follows the uplift, so the
// run holds each cell's mean there by setting each cell's uplift (laid through the same C1 splines as the Ahnert rate it starts from):
// every step the cells' uplift is changed so that each held cell's mean stops changing and closes on its target with a time constant
// (`V8::tau_yr`), solving for the spline weights' coupling of neighbouring cells. When the ground has settled the uplift has too: the
// tile is a steady state of the laws under that uplift, and its mean is the settings' (no height is offset after the run). The fitted
// uplift and the cover are kept after the tile's records (`V8Extra`): the v7 reader (`Tile::from_bytes`) reads the same records and
// stops before them.

use super::erosion::{self, route, Climate, Erosion, Params, Patch as EPatch};
use super::geology::ROCKS;

/// The cache file's tag for v8 tiles (the v7 tiles keep theirs).
pub const V8_TAG: &str = "fine-v8";

/// A v8 tile's file in a cache directory.
pub fn v8_path(dir: &std::path::Path, roll: u32, key: (i32, i32)) -> std::path::PathBuf {
    dir.join(format!("{V8_TAG}-{roll:08x}-{}-{}.bin", key.0, key.1))
}

/// Where the run starts.
pub enum Start<'a> {
    /// The cells' C1 ground with a metre of seeded roughness (as `make`).
    Scratch,
    /// A tile already made (a v7 tile): its heights as the bedrock, no cover.
    From(&'a Tile),
}

/// What `make_v8` is run with.
#[derive(Clone, Debug)]
pub struct V8 {
    /// Each rock's threshold slope (`geology::ROCKS` order), as `erosion::wire::rock_s_crit` gives it from the makeup's realm mean of the
    /// rock (`v8_thresholds`).
    pub s_crit: [f64; 18],
    /// The soil air's CO2, atm (the karst's; seed 22's present 2.52e-4, `realm-22.json` p_co2_ppm_end 252, as `RealmSource` takes it).
    pub co2_atm: f64,
    /// The construction step, years. judgment: 100 kyr (the engine's rivers are implicit and its soil closed-form, so any step is
    /// stable; the failure cascade is run to its end each step, `max_passes`).
    pub dt_yr: f64,
    /// Settled when the ground's settle blocks (`block` nodes a side) changed in the mean, over the last `settle_window` steps, by less
    /// than `settle` of what the uplift added in that time, for `settle_steps` steps running, and every held core cell's mean is within
    /// `fit_tol_m` of the cells' ground (judgment: 2 m, under the v7 test's 1 % of a cell's relief or 3 m); never before `t_min_yr` nor
    /// after `t_max_yr` (a tile that reaches `t_max_yr` is written and its report says it did not settle).
    pub settle: f64,
    pub settle_steps: usize,
    pub block: usize,
    pub t_min_yr: f64,
    pub t_max_yr: f64,
    pub fit_tol_m: f64,
    /// The mean-fit's time constant, years, and its gain on each step's correction (judgment: 1 Myr, 0.7).
    pub tau_yr: f64,
    pub gain: f64,
    /// Re-read the rock under each node every this many steps (the uplift raises the beds through the surface).
    pub retag_every: usize,
    /// The settle's window, steps.
    pub settle_window: usize,
    /// The share of a cell's nodes that must be free for the cell's mean to be held.
    pub held_share: f64,
    /// The failure cascade's passes a step (`SlopeParams::max_passes`: the live engine caps it at 40 so a game step costs what moves; a
    /// steady state needs each step's failures finished, or the slopes lag the uplift by the passes they missed).
    pub max_passes: usize,
    /// After the settle, steps of this length (years) and count with the uplift held (the live engine's shorter steps: the tile is the
    /// state they leave).
    pub polish_dt_yr: f64,
    pub polish_steps: usize,
}

impl V8 {
    /// The defaults with the thresholds given.
    pub fn with_thresholds(s_crit: [f64; 18]) -> V8 {
        V8 {
            s_crit,
            co2_atm: 2.52e-4,
            dt_yr: 100_000.0,
            settle: 0.1,
            settle_steps: 5,
            block: 32,
            t_min_yr: 2.0e6,
            t_max_yr: 60.0e6,
            fit_tol_m: 2.0,
            tau_yr: 1.0e6,
            gain: 0.7,
            retag_every: 20,
            // judgment: 1 Myr at the 100 kyr step (the churn of one step is metres to a hundred metres at a node, of the order of the
            // uplift in a block; ten steps average it down)
            settle_window: 10,
            // judgment: a quarter of a cell
            held_share: 0.25,
            max_passes: 100_000,
            polish_dt_yr: 10_000.0,
            // none: the engine's state depends on its step (at 10 kyr the steady ground of the 100 kyr step is lowered by failure and
            // its debris carried off at 3-5 times the uplift: docs/WORLD-EROSION.md section 8), so ten short steps at the end only
            // moved the cells' means off by 6-11 m; the tile is the 100 kyr step's fixed point
            polish_steps: 0,
        }
    }
}

/// Each rock's threshold slope as the mechanics give it (`erosion::wire::rock_s_crit` of the makeup's composition of the rock), in
/// `geology::ROCKS` order.
pub fn v8_thresholds(mk: &super::makeup::Makeup, mech: &super::mechanics::Mechanics) -> [f64; 18] {
    let mut out = [S_CRIT; 18];
    for (i, &r) in ROCKS.iter().enumerate() {
        let id = erosion::wire::rock_comp(mk, r, 0.0, 0.0);
        out[i] = erosion::wire::rock_s_crit(mech.props(id));
    }
    out
}

/// What a v8 run did.
#[derive(Clone, Debug, Default)]
pub struct V8Report {
    pub steps: usize,
    pub years: f64,
    /// The last construction step's block drift over the mean uplift.
    pub settle: f64,
    /// The worst and the mean absolute core cell miss at the end, m.
    pub fit_worst_m: f64,
    /// The worst miss of a core cell not held (under a quarter of it land), m.
    pub fit_unheld_m: f64,
    pub fit_mean_m: f64,
    pub cpu_s: f64,
    /// The cells' uplift at the end against the Ahnert rate they started from, m/yr: the largest raise and the largest cut, the lowest
    /// cell rate (below zero: subsidence), and the mean uplift of the tile's nodes at the end and at the start.
    pub du_max: f64,
    pub du_min: f64,
    pub u_min: f64,
    pub mean_u_end: f64,
    pub mean_u_start: f64,
}

/// What a v8 tile keeps after its records: the cells' uplift it was made under (m/yr, cells `cx0..cx0+cw`, `cy0..cy0+ch`, row by row) and
/// the cover at each node (m).
#[derive(Clone, Debug, PartialEq)]
pub struct V8Extra {
    pub cx0: i32,
    pub cy0: i32,
    pub cw: i32,
    pub ch: i32,
    pub uplift: Vec<f64>,
    pub cover: Vec<f32>,
}

const V8_MAGIC: &[u8; 4] = b"FV8\x01";

impl V8Extra {
    /// The uplift at map metres, through `smooth_cells` (the cells outside its span take the nearest cell's).
    pub fn uplift_at(&self, mx: f64, my: f64) -> f64 {
        let f = |x: i32, y: i32| {
            let (i, j) = ((x - self.cx0).clamp(0, self.cw - 1), (y - self.cy0).clamp(0, self.ch - 1));
            self.uplift[(j * self.cw + i) as usize]
        };
        smooth_cells(&f, mx, my)
    }

    /// The tile's bytes with this after them.
    pub fn bytes_with(&self, t: &Tile) -> Vec<u8> {
        let mut b = t.to_bytes();
        b.extend_from_slice(V8_MAGIC);
        for v in [self.cx0, self.cy0, self.cw, self.ch] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for v in &self.uplift {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for v in &self.cover {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b
    }

    /// Read it from a v8 tile's bytes (None for a v7 tile).
    pub fn from_bytes(b: &[u8]) -> Option<V8Extra> {
        let n = b.get(16..24).map(|s| i64::from_le_bytes(s.try_into().unwrap()))? as usize;
        let mut o = 64 + n * n * 13;
        if b.get(o..o + 4)? != V8_MAGIC {
            return None;
        }
        o += 4;
        let i32_at = |o: usize| b.get(o..o + 4).map(|s| i32::from_le_bytes(s.try_into().unwrap()));
        let (cx0, cy0, cw, ch) = (i32_at(o)?, i32_at(o + 4)?, i32_at(o + 8)?, i32_at(o + 12)?);
        o += 16;
        let mut uplift = Vec::with_capacity((cw * ch) as usize);
        for _ in 0..cw * ch {
            uplift.push(f64::from_le_bytes(b.get(o..o + 8)?.try_into().unwrap()));
            o += 8;
        }
        let mut cover = Vec::with_capacity(n * n);
        for _ in 0..n * n {
            cover.push(f32::from_le_bytes(b.get(o..o + 4)?.try_into().unwrap()));
            o += 4;
        }
        Some(V8Extra { cx0, cy0, cw, ch, uplift, cover })
    }
}

/// The cells a tile's nodes read through `smooth_cells`: the lowest cell index each way and the count.
fn cell_span(x0: f64, n: usize) -> (i32, i32) {
    let lo = (x0 / 1000.0 - 0.5).floor() as i32 - 1;
    let hi = ((x0 + (n - 1) as f64 * DX_M) / 1000.0 - 0.5).floor() as i32 + 2;
    (lo, hi - lo + 1)
}

/// Catmull-Rom weights of the four points round `t` (the weights `smooth_cells` lays a cell's value with).
fn cr_weights(t: f64) -> [f64; 4] {
    let (t2, t3) = (t * t, t * t * t);
    [0.5 * (-t + 2.0 * t2 - t3), 0.5 * (2.0 - 5.0 * t2 + 3.0 * t3), 0.5 * (t + 4.0 * t2 - 3.0 * t3), 0.5 * (-t2 + t3)]
}

/// A tile's grid: nodes a side, the map metres of node (0, 0), the cells' C1 ground at each node and which nodes are base level (the
/// tile's edge, and the sea's nodes at or under 0 m).
fn v8_grid(s: &Settings, key: (i32, i32)) -> (usize, f64, f64, Vec<f64>, Vec<bool>) {
    let n = ((TILE_M + 2.0 * MARGIN_M) / DX_M) as usize + 1;
    let (x0, y0) = (f64::from(key.0) * TILE_M - MARGIN_M, f64::from(key.1) * TILE_M - MARGIN_M);
    let mut z0 = vec![0.0f64; n * n];
    let mut fixed = vec![false; n * n];
    for j in 0..n {
        for i in 0..n {
            let k = j * n + i;
            let (mx, my) = (x0 + i as f64 * DX_M, y0 + j as f64 * DX_M);
            z0[k] = coarse_smooth(s, mx, my);
            let (cx, cy) = ((mx / 1000.0).floor() as i32, (my / 1000.0).floor() as i32);
            let off = !(0.0..f64::from(W) * 1000.0).contains(&mx) || !(0.0..f64::from(H) * 1000.0).contains(&my);
            let sea = off || s.cell(cx.clamp(0, W - 1), cy.clamp(0, H - 1)).water == Water::Sea;
            fixed[k] = i == 0 || j == 0 || i == n - 1 || j == n - 1 || (sea && z0[k] <= 0.0);
        }
    }
    (n, x0, y0, z0, fixed)
}

/// Tag each node's bedrock by the rock under it (`rock(mx, my, zb - 0.5)`), each rock at its threshold slope.
fn v8_tag(p: &mut EPatch, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V8, tag_of: &mut [Option<u8>; 18]) {
    for k in 0..p.len() {
        v8_tag_node(p, k, rock, laws, tag_of);
    }
}

/// judgment: how far down a soluble rock's base is looked for, and the step the look takes (refined by halving to 1 m): a step of the
/// construction dissolves limestone by metres and an exposed salt bed by up to its whole depth, and a base not found within the look is
/// put at its foot (the node is looked at again when it gets there).
const BASE_LOOK_M: f64 = 64.0;
const BASE_STEP_M: f64 = 8.0;

/// Tag one node, and if its rock is soluble, find the base of it under the node (`solute_base`): dissolution stops there.
fn v8_tag_node(p: &mut EPatch, k: usize, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V8, tag_of: &mut [Option<u8>; 18]) {
    let (mx, my) = p.xy(k);
    let top = p.zb[k] - 0.5;
    let r = rock(mx, my, top);
    let ri = ROCKS.iter().position(|&x| x == r).unwrap_or(0);
    let t = match tag_of[ri] {
        Some(t) => t,
        None => {
            let mut info = erosion::ground::rock_info(r);
            info.s_crit = laws.s_crit[ri];
            let t = p.rock_tag(&info);
            tag_of[ri] = Some(t);
            t
        }
    };
    p.rock[k] = t;
    p.solute_base[k] = if matches!(p.rocks[t as usize].solute, erosion::Solute::None) {
        f64::NEG_INFINITY
    } else {
        let mut d = BASE_STEP_M;
        while d <= BASE_LOOK_M && rock(mx, my, top - d) == r {
            d += BASE_STEP_M;
        }
        if d > BASE_LOOK_M {
            p.zb[k] - BASE_LOOK_M
        } else {
            let (mut lo, mut hi) = (d - BASE_STEP_M, d);
            while hi - lo > 1.0 {
                let mid = 0.5 * (lo + hi);
                if rock(mx, my, top - mid) == r {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            top - lo
        }
    };
}

/// Retag the nodes whose soluble bed has dissolved (or been cut) down to its base.
fn v8_retag_at_base(p: &mut EPatch, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V8, tag_of: &mut [Option<u8>; 18]) -> usize {
    let mut c = 0;
    for k in 0..p.len() {
        if p.zb[k] <= p.solute_base[k] + 0.01 {
            v8_tag_node(p, k, rock, laws, tag_of);
            c += 1;
        }
    }
    c
}

/// The forcing, as `RealmSource` reads the cells: runoff, warmth and its swing laid between the cells' middles (the uplift is set by
/// the caller).
fn v8_climate(s: &Settings, n: usize, x0: f64, y0: f64, laws: &V8) -> Climate {
    let nn = n * n;
    let mut cl = Climate::uniform(nn, super::mechanics::world_gravity(s), 0.0, 283.0);
    cl.co2_atm = laws.co2_atm;
    for k in 0..nn {
        let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
        let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
        let (ax, ay) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - ax, fy - ay);
        let (mut ru, mut tk, mut sw) = (0.0f64, 0.0f64, 0.0f64);
        for (ox, oy, w) in [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)] {
            let c = s.cell((ax as i32 + ox).clamp(0, W - 1), (ay as i32 + oy).clamp(0, H - 1));
            ru += w * f64::from((i32::from(c.rain) - i32::from(c.drunk)).max(0));
            tk += w * f64::from(c.warm);
            sw += w * f64::from(c.swing);
        }
        cl.runoff_m_s[k] = ru / 1000.0 / erosion::YEAR_S;
        cl.temp_k[k] = 273.15 + tk / 10.0;
        cl.swing_k[k] = sw / 10.0;
    }
    cl
}

/// The live engine's laws as `make_v8` runs them: `Params::world` at the world's gravity and creep, the failure cascade run to its end
/// (`V8::max_passes`), no wind and no waves.
pub fn v8_params(s: &Settings, life: bool, laws: &V8) -> Params {
    let mut par = Params::world(super::mechanics::world_gravity(s));
    par.slope.d_m2_yr = if life { D_LIFE } else { D_LIFELESS };
    par.slope.max_passes = laws.max_passes;
    par.on.wind = false;
    par.on.waves = false;
    par
}

/// The live engine on a baked v8 tile: the bedrock is the surface less the kept cover, the cover is the node's rock's own grain classes
/// (the bake's mixture of debris and soil is not kept, only its depth), the uplift is the one the tile was made under. The fixed-point
/// test runs it on.
pub fn v8_engine(s: &Settings, t: &Tile, x: &V8Extra, life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V8) -> Erosion {
    let (n, x0, y0, _, fixed) = v8_grid(s, t.key);
    let mut p = EPatch::new(n, n, DX_M, x0, y0);
    p.sea_m = 0.0;
    p.fixed = fixed;
    for k in 0..n * n {
        p.zb[k] = f64::from(t.z[k]) - f64::from(x.cover[k]);
    }
    let mut tag_of: [Option<u8>; 18] = [None; 18];
    v8_tag(&mut p, rock, laws, &mut tag_of);
    for k in 0..n * n {
        let tag = p.rock[k] as usize;
        erosion::ground::fill_cover(&mut p, k, tag, f64::from(x.cover[k]));
    }
    p.refresh();
    let mut cl = v8_climate(s, n, x0, y0, laws);
    for k in 0..n * n {
        let (mx, my) = p.xy(k);
        cl.uplift_m_yr[k] = if p.fixed[k] { 0.0 } else { x.uplift_at(mx, my) };
    }
    Erosion::new(p, cl, v8_params(s, life, laws))
}

/// Make a v8 tile. `rock(mx, my, z)` is the rock at a point (the voxels' `rock_at`). Returns the tile, what it keeps after its records,
/// the engine at its end (its patch holds the cover and its climate the uplift; the fixed-point test runs it on), and what the run did.
pub fn make_v8(s: &Settings, key: (i32, i32), life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V8, start: Start) -> (Tile, V8Extra, Erosion, V8Report) {
    let t_cpu = std::time::Instant::now();
    let (n, x0, y0, z0, fixed0) = v8_grid(s, key);
    let nn = n * n;
    let d = if life { D_LIFE } else { D_LIFELESS };
    let mut p = EPatch::new(n, n, DX_M, x0, y0);
    p.sea_m = 0.0;
    p.fixed = fixed0;
    for k in 0..nn {
        p.zb[k] = if p.fixed[k] {
            z0[k]
        } else {
            match &start {
                Start::Scratch => z0[k] + h01(k as u64, (key.0 as i64 * 7919 + key.1 as i64) as u64, s.roll) - 0.5,
                Start::From(t) => f64::from(t.z[k]),
            }
        };
    }
    // the rocks: each node's rock as the erosion's (`ground::rock_info`) at its own threshold slope
    let mut tag_of: [Option<u8>; 18] = [None; 18];
    let retag = |p: &mut EPatch, tag_of: &mut [Option<u8>; 18]| v8_tag(p, rock, laws, tag_of);
    retag(&mut p, &mut tag_of);
    p.refresh();
    let mut cl = v8_climate(s, n, x0, y0, laws);
    // the uplift: each cell's rate (from Ahnert's) laid through the C1 splines; each node's 16 cells and their weights
    let (cx_lo, cw) = cell_span(x0, n);
    let (cy_lo, ch) = cell_span(y0, n);
    let ncell = (cw * ch) as usize;
    let base_u: Vec<f64> = (0..ncell).map(|c| uplift(s, cx_lo + (c as i32 % cw), cy_lo + (c as i32 / cw))).collect();
    let mut cu = base_u.clone();
    let wts: Vec<[(u32, f32); 16]> = (0..nn)
        .map(|k| {
            let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
            let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
            let (ax, ay) = (fx.floor(), fy.floor());
            let (wx, wy) = (cr_weights(fx - ax), cr_weights(fy - ay));
            let mut out = [(0u32, 0.0f32); 16];
            for b in 0..4 {
                for a in 0..4 {
                    let (cx, cy) = (ax as i32 - 1 + a as i32 - cx_lo, ay as i32 - 1 + b as i32 - cy_lo);
                    out[b * 4 + a] = ((cy * cw + cx) as u32, (wx[a] * wy[b]) as f32);
                }
            }
            out
        })
        .collect();
    let lay_uplift = |cl: &mut Climate, fixed: &[bool], cu: &[f64]| {
        for k in 0..nn {
            cl.uplift_m_yr[k] = if fixed[k] { 0.0 } else { wts[k].iter().map(|&(c, w)| f64::from(w) * cu[c as usize]).sum::<f64>() };
        }
    };
    lay_uplift(&mut cl, &p.fixed, &cu);
    let free: Vec<usize> = (0..nn).filter(|&k| !p.fixed[k]).collect();
    let mean_u_of = |cl: &Climate| free.iter().map(|&k| cl.uplift_m_yr[k]).sum::<f64>() / free.len().max(1) as f64;
    let mut rep = V8Report { mean_u_start: mean_u_of(&cl), ..V8Report::default() };
    let par = v8_params(s, life, laws);
    let fixed = p.fixed.clone();
    let mut e = Erosion::new(p, cl, par);
    // the held cells: those with at least `held_share` of a cell's nodes free (a cell mostly under the sea is not held: its few land nodes
    // are the shore's); the free nodes' mean is the cell's (a fixed node keeps the cells' height)
    let cell_of = |k: usize| -> usize {
        let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
        (((my / 1000.0).floor() as i32 - cy_lo) * cw + ((mx / 1000.0).floor() as i32 - cx_lo)) as usize
    };
    let mut nf = vec![0usize; ncell];
    for &k in &free {
        nf[cell_of(k)] += 1;
    }
    let full = (1000.0 / DX_M) * (1000.0 / DX_M);
    let rows: Vec<usize> = (0..ncell).filter(|&c| nf[c] as f64 >= laws.held_share * full).collect();
    let core_cell = |c: usize| {
        let (cx, cy) = (cx_lo + (c as i32 % cw), cy_lo + (c as i32 / cw));
        cx >= key.0 * 8 && cx < key.0 * 8 + 8 && cy >= key.1 * 8 && cy < key.1 * 8 + 8
    };
    // W[row][cell]: the mean weight of a cell's uplift over the held cell's free nodes; the fit's normal matrix W^T W + lambda I
    let mut wm = vec![vec![0.0f64; ncell]; rows.len()];
    let row_of: Vec<Option<usize>> = {
        let mut r = vec![None; ncell];
        for (i, &c) in rows.iter().enumerate() {
            r[c] = Some(i);
        }
        r
    };
    for &k in &free {
        if let Some(ri) = row_of[cell_of(k)] {
            for &(c, w) in &wts[k] {
                wm[ri][c as usize] += f64::from(w) / nf[rows[ri]] as f64;
            }
        }
    }
    let mut ata = vec![vec![0.0f64; ncell]; ncell];
    for row in &wm {
        for i in 0..ncell {
            if row[i] == 0.0 {
                continue;
            }
            for j in 0..ncell {
                ata[i][j] += row[i] * row[j];
            }
        }
    }
    let diag = (0..ncell).map(|i| ata[i][i]).sum::<f64>() / ncell as f64;
    // judgment: damping 1e-3 of the mean diagonal (a cell no held cell sees is left as it is)
    for i in 0..ncell {
        ata[i][i] += 1.0e-3 * diag.max(1.0e-30);
    }
    let misses = |e: &Erosion| -> Vec<f64> {
        let mut sum = vec![0.0f64; ncell];
        for &k in &free {
            sum[cell_of(k)] += e.patch.surface(k) - z0[k];
        }
        (0..ncell).map(|c| if nf[c] > 0 { sum[c] / nf[c] as f64 } else { 0.0 }).collect()
    };
    // the settle blocks: the mean surface of `block` x `block` nodes
    let nb = n.div_ceil(laws.block);
    let blocks = |e: &Erosion| -> Vec<f64> {
        let mut sum = vec![0.0f64; nb * nb];
        let mut c = vec![0.0f64; nb * nb];
        for k in 0..nn {
            let b = (k / n / laws.block) * nb + (k % n) / laws.block;
            sum[b] += e.patch.surface(k);
            c[b] += 1.0;
        }
        (0..nb * nb).map(|b| sum[b] / c[b]).collect()
    };
    // diagnostic switch: FINE_V8_TRACE=1 prints each step
    let trace = std::env::var("FINE_V8_TRACE").is_ok_and(|v| v == "1");
    let mut miss_prev = misses(&e);
    let mut rate = vec![0.0f64; ncell];
    let mut ok = 0;
    let mut blk_hist: std::collections::VecDeque<Vec<f64>> = std::collections::VecDeque::new();
    blk_hist.push_back(blocks(&e));
    while rep.years < laws.t_max_yr {
        let before: Vec<f64> = if trace { e.patch.surfaces().to_vec() } else { Vec::new() };
        e.step(laws.dt_yr);
        rep.steps += 1;
        rep.years += laws.dt_yr;
        if rep.steps % laws.retag_every == 0 {
            retag(&mut e.patch, &mut tag_of);
        } else {
            v8_retag_at_base(&mut e.patch, rock, laws, &mut tag_of);
        }
        // the settle: the blocks' mean drift over the last `settle_window` steps (or as many as there have been) over the mean uplift
        // of that time (a step's debris moves a block's mean up and down; over a window the churn cancels and the trend is left)
        let blk_now = blocks(&e);
        let mu = free.iter().map(|&k| e.climate.uplift_m_yr[k].abs()).sum::<f64>() / free.len().max(1) as f64;
        let old = blk_hist.front().unwrap();
        let w = blk_hist.len() as f64;
        let drift = (0..old.len()).map(|b| (blk_now[b] - old[b]).abs()).sum::<f64>() / old.len() as f64;
        rep.settle = if mu > 0.0 { drift / (mu * laws.dt_yr * w) } else { 0.0 };
        blk_hist.push_back(blk_now);
        if blk_hist.len() > laws.settle_window {
            blk_hist.pop_front();
        }
        // the mean-fit: each held cell's mean rate and its miss; the change of the cells' uplift that makes each held cell's mean close
        // on its target in `tau_yr` (W du = -(rate + miss / tau), least squares)
        let miss = misses(&e);
        for c in 0..ncell {
            let r = (miss[c] - miss_prev[c]) / laws.dt_yr;
            // judgment: the rate is smoothed over two steps (a step's debris moves a cell's mean by a little either way)
            rate[c] = if rep.steps == 1 { r } else { 0.5 * (rate[c] + r) };
        }
        miss_prev = miss.clone();
        let mut b = vec![0.0f64; ncell];
        for (ri, &c) in rows.iter().enumerate() {
            let want = -(rate[c] + miss[c] / laws.tau_yr);
            for i in 0..ncell {
                b[i] += wm[ri][i] * want;
            }
        }
        let du = solve(ata.clone(), b);
        for c in 0..ncell {
            // judgment: a cell's rate may go below zero (subsidence): a cell that the ground round it fills with its debris and sediment
            // is held at its height only by sinking as it fills, as a basin does
            cu[c] += laws.gain * du[c];
        }
        lay_uplift(&mut e.climate, &fixed, &cu);
        let core: Vec<f64> = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss[c].abs()).collect();
        rep.fit_unheld_m = (0..ncell).filter(|&c| core_cell(c) && nf[c] > 0 && row_of[c].is_none()).map(|c| miss[c].abs()).fold(0.0, f64::max);
        rep.fit_worst_m = core.iter().fold(0.0, |a: f64, &m| a.max(m));
        rep.fit_mean_m = core.iter().sum::<f64>() / core.len().max(1) as f64;
        if trace {
            let dz: Vec<f64> = (0..nn).map(|k| e.patch.surface(k) - before[k]).collect();
            let mean = dz.iter().sum::<f64>() / nn as f64;
            let cov = (0..nn).map(|k| e.patch.thickness(k)).sum::<f64>() / nn as f64;
            let big = dz.iter().filter(|d| d.abs() > 5.0).count();
            let wc = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).max_by(|&a, &b| miss[a].abs().total_cmp(&miss[b].abs())).unwrap_or(0);
            eprintln!(
                "[fine v8]   worst cell ({}, {}): miss {:.2} m, rate {:.2e} m/yr, uplift {:.2e} (Ahnert {:.2e}), free nodes {}",
                cx_lo + (wc as i32 % cw), cy_lo + (wc as i32 / cw), miss[wc], rate[wc], cu[wc], base_u[wc], nf[wc]
            );
            eprintln!(
                "[fine v8] step {} {:.1} Myr settle {:.4} fit worst {:.2} mean {:.2} m (unheld {:.1}); mean u {:.3e} (start {:.3e}); mean dz {mean:.3} |dz|>5m {big} cover {cov:.2}; failure moved {:.2e} kg passes {}; s failure {:.2} rivers {:.2}",
                rep.steps, rep.years / 1e6, rep.settle, rep.fit_worst_m, rep.fit_mean_m, rep.fit_unheld_m, mu, rep.mean_u_start, e.last.fail.moved_kg, e.last.fail.passes, e.last.times.failure, e.last.times.rivers
            );
        }
        ok = if rep.settle < laws.settle && rep.fit_worst_m < laws.fit_tol_m { ok + 1 } else { 0 };
        if ok >= laws.settle_steps && rep.years >= laws.t_min_yr {
            break;
        }
    }
    // the polish: the live engine's shorter steps with the uplift held
    for _ in 0..laws.polish_steps {
        e.step(laws.polish_dt_yr);
        rep.years += laws.polish_dt_yr;
    }
    let miss = misses(&e);
    let core: Vec<f64> = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss[c].abs()).collect();
        rep.fit_unheld_m = (0..ncell).filter(|&c| core_cell(c) && nf[c] > 0 && row_of[c].is_none()).map(|c| miss[c].abs()).fold(0.0, f64::max);
    rep.fit_worst_m = core.iter().fold(0.0, |a: f64, &m| a.max(m));
    rep.fit_mean_m = core.iter().sum::<f64>() / core.len().max(1) as f64;
    for c in 0..ncell {
        rep.du_max = rep.du_max.max(cu[c] - base_u[c]);
        rep.du_min = rep.du_min.min(cu[c] - base_u[c]);
        rep.u_min = rep.u_min.min(cu[c]);
    }
    rep.mean_u_end = mean_u_of(&e.climate);
    // the tile: the surface, the routing's dispersed area and principal receiver
    let runoff = e.climate.runoff_m_s.clone();
    let rt = route::route_with(&e.patch, &runoff, e.params.channel_scale, e.params.routing);
    let mut t = Tile {
        key,
        x0,
        y0,
        n,
        z: e.patch.surfaces().iter().map(|&v| v as f32).collect(),
        area: rt.area.iter().map(|&v| v as f32).collect(),
        recv: rt.recv.clone(),
        fixed: e.patch.fixed.clone(),
        years: rep.years,
        settle: rep.settle,
        d,
        shore: Vec::new(),
    };
    t.shore_field();
    let extra = V8Extra { cx0: cx_lo, cy0: cy_lo, cw, ch, uplift: cu, cover: (0..nn).map(|k| e.patch.thickness(k) as f32).collect() };
    rep.cpu_s = t_cpu.elapsed().as_secs_f64();
    (t, extra, e, rep)
}

// ---------------------------------------------------------------------------------------------------------------------
// v9: the v8 construction under the step-convergent engine, with smooth uplift
// ---------------------------------------------------------------------------------------------------------------------
//
// `make_v9` is `make_v8` with three changes. (1) The engine is the step-convergent one (`erosion::Erosion::step`: failure a state
// relaxation whose debris the rivers carry in the same step; `docs/WORLD-EROSION.md` 3 and 11), so its fixed point is the fixed point at
// any step and the ground stands under its failure rule at the end. (2) The cells' uplift is laid through cubic B-splines (`v9_weights`:
// non-negative weights over four cells, C2), not the Catmull-Rom splines `make_v8` lays it with: Catmull-Rom interpolates the cells'
// middles and turns a jump between two cells' rates into a ramp one cell wide with an overshoot either side, and the fit's rates jump
// (a subsiding cell beside a rising one), which the v8 ground carved into straight scarps along the cells' borders. (3) The fit's rates
// are held smooth (`V9::smooth`, a Laplacian penalty on the cells' rates), so the fit does not buy a cell's mean with a jump. The mean-fit
// itself is unchanged (each held cell's mean closes on the settings' height: the fit's weights are the B-splines', so it holds the means
// through them). A v9 file is a v8 file (the same records and trailer) under the tag `fine-v9`; its trailer's cell rates are laid
// through `v9_weights` (`v9_uplift_at`, `v9_engine`), not `V8Extra::uplift_at`.

/// The cache file's tag for v9 tiles.
pub const V9_TAG: &str = "fine-v9";

/// A v9 tile's file in a cache directory.
pub fn v9_path(dir: &std::path::Path, roll: u32, key: (i32, i32)) -> std::path::PathBuf {
    dir.join(format!("{V9_TAG}-{roll:08x}-{}-{}.bin", key.0, key.1))
}

/// What `make_v9` is run with: `make_v8`'s laws, the weight of the smoothness of the controller's changes (`smooth`) and of the cells' rates
/// themselves (`rough`), both of the fit's mean diagonal.
#[derive(Clone, Debug)]
pub struct V9 {
    pub base: V8,
    pub smooth: f64,
    pub rough: f64,
}

impl V9 {
    /// `V8::with_thresholds` and the smoothness weights. judgment: the changes 0.05 of the fit's mean diagonal (a neighbouring cell's change pulls
    /// on a cell's a twentieth as hard as its own mean's miss does); the rates 0.01. Without a weight on the rates the B-spline's weak response to a
    /// checkerboard let neighbouring cells run to +1.4 and -1.6 mm/yr against each other (limestone tile (8, 14), measured); at 0.05 on the rates the
    /// held cells missed their means by 10-41 m (measured): the rate weight trades the field's smoothness against the fit, and is reported.
    pub fn with_thresholds(s_crit: [f64; 18]) -> V9 {
        V9 { base: V8::with_thresholds(s_crit), smooth: 0.05, rough: 0.01 }
    }
}

/// Cubic B-spline weights of the four cells round `t` (in [0, 1) from the second): non-negative, summing to one, C2.
pub fn v9_weights(t: f64) -> [f64; 4] {
    let u = 1.0 - t;
    [u * u * u / 6.0, (3.0 * t * t * t - 6.0 * t * t + 4.0) / 6.0, (-3.0 * t * t * t + 3.0 * t * t + 3.0 * t + 1.0) / 6.0, t * t * t / 6.0]
}

/// A v9 tile's uplift at map metres: its cells' rates (the trailer) laid through `v9_weights` (the cells outside its span take the nearest
/// cell's).
pub fn v9_uplift_at(x: &V8Extra, mx: f64, my: f64) -> f64 {
    let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
    let (ax, ay) = (fx.floor(), fy.floor());
    let (wx, wy) = (v9_weights(fx - ax), v9_weights(fy - ay));
    let mut u = 0.0;
    for b in 0..4 {
        for a in 0..4 {
            let (cx, cy) = (ax as i32 - 1 + a as i32, ay as i32 - 1 + b as i32);
            let (i, j) = ((cx - x.cx0).clamp(0, x.cw - 1), (cy - x.cy0).clamp(0, x.ch - 1));
            u += wx[a] * wy[b] * x.uplift[(j * x.cw + i) as usize];
        }
    }
    u
}

/// The live engine on a baked v9 tile (`v8_engine`, the uplift through `v9_uplift_at`).
pub fn v9_engine(s: &Settings, t: &Tile, x: &V8Extra, life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V8) -> Erosion {
    let mut e = v8_engine(s, t, x, life, rock, laws);
    for k in 0..e.patch.len() {
        let (mx, my) = e.patch.xy(k);
        e.climate.uplift_m_yr[k] = if e.patch.fixed[k] { 0.0 } else { v9_uplift_at(x, mx, my) };
    }
    e
}

/// Make a v9 tile: `make_v8` under the step-convergent engine (`docs/WORLD-EROSION.md` 8, the v9 tiles), the cells' uplift laid through
/// cubic B-splines (`v9_weights`) and the fit's cell rates held smooth (`V9::smooth`). Returns what `make_v8` returns.
pub fn make_v9(s: &Settings, key: (i32, i32), life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock, v9: &V9, start: Start) -> (Tile, V8Extra, Erosion, V8Report) {
    let laws = &v9.base;
    let t_cpu = std::time::Instant::now();
    let (n, x0, y0, z0, fixed0) = v8_grid(s, key);
    let nn = n * n;
    let d = if life { D_LIFE } else { D_LIFELESS };
    let mut p = EPatch::new(n, n, DX_M, x0, y0);
    p.sea_m = 0.0;
    p.fixed = fixed0;
    for k in 0..nn {
        p.zb[k] = if p.fixed[k] {
            z0[k]
        } else {
            match &start {
                Start::Scratch => z0[k] + h01(k as u64, (key.0 as i64 * 7919 + key.1 as i64) as u64, s.roll) - 0.5,
                Start::From(t) => f64::from(t.z[k]),
            }
        };
    }
    // the rocks: each node's rock as the erosion's (`ground::rock_info`) at its own threshold slope
    let mut tag_of: [Option<u8>; 18] = [None; 18];
    let retag = |p: &mut EPatch, tag_of: &mut [Option<u8>; 18]| v8_tag(p, rock, laws, tag_of);
    retag(&mut p, &mut tag_of);
    p.refresh();
    let mut cl = v8_climate(s, n, x0, y0, laws);
    // the uplift: each cell's rate (from Ahnert's) laid through the C1 splines; each node's 16 cells and their weights
    let (cx_lo, cw) = cell_span(x0, n);
    let (cy_lo, ch) = cell_span(y0, n);
    let ncell = (cw * ch) as usize;
    let base_u: Vec<f64> = (0..ncell).map(|c| uplift(s, cx_lo + (c as i32 % cw), cy_lo + (c as i32 / cw))).collect();
    let mut cu = base_u.clone();
    let wts: Vec<[(u32, f32); 16]> = (0..nn)
        .map(|k| {
            let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
            let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
            let (ax, ay) = (fx.floor(), fy.floor());
            let (wx, wy) = (v9_weights(fx - ax), v9_weights(fy - ay));
            let mut out = [(0u32, 0.0f32); 16];
            for b in 0..4 {
                for a in 0..4 {
                    let (cx, cy) = (ax as i32 - 1 + a as i32 - cx_lo, ay as i32 - 1 + b as i32 - cy_lo);
                    out[b * 4 + a] = ((cy * cw + cx) as u32, (wx[a] * wy[b]) as f32);
                }
            }
            out
        })
        .collect();
    let lay_uplift = |cl: &mut Climate, fixed: &[bool], cu: &[f64]| {
        for k in 0..nn {
            cl.uplift_m_yr[k] = if fixed[k] { 0.0 } else { wts[k].iter().map(|&(c, w)| f64::from(w) * cu[c as usize]).sum::<f64>() };
        }
    };
    lay_uplift(&mut cl, &p.fixed, &cu);
    let free: Vec<usize> = (0..nn).filter(|&k| !p.fixed[k]).collect();
    let mean_u_of = |cl: &Climate| free.iter().map(|&k| cl.uplift_m_yr[k]).sum::<f64>() / free.len().max(1) as f64;
    let mut rep = V8Report { mean_u_start: mean_u_of(&cl), ..V8Report::default() };
    let par = v8_params(s, life, laws);
    let fixed = p.fixed.clone();
    let mut e = Erosion::new(p, cl, par);
    // the held cells: those with at least `held_share` of a cell's nodes free (a cell mostly under the sea is not held: its few land nodes
    // are the shore's); the free nodes' mean is the cell's (a fixed node keeps the cells' height)
    let cell_of = |k: usize| -> usize {
        let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
        (((my / 1000.0).floor() as i32 - cy_lo) * cw + ((mx / 1000.0).floor() as i32 - cx_lo)) as usize
    };
    let mut nf = vec![0usize; ncell];
    for &k in &free {
        nf[cell_of(k)] += 1;
    }
    let full = (1000.0 / DX_M) * (1000.0 / DX_M);
    let rows: Vec<usize> = (0..ncell).filter(|&c| nf[c] as f64 >= laws.held_share * full).collect();
    let core_cell = |c: usize| {
        let (cx, cy) = (cx_lo + (c as i32 % cw), cy_lo + (c as i32 / cw));
        cx >= key.0 * 8 && cx < key.0 * 8 + 8 && cy >= key.1 * 8 && cy < key.1 * 8 + 8
    };
    // W[row][cell]: the mean weight of a cell's uplift over the held cell's free nodes; the fit's normal matrix W^T W + lambda I
    let mut wm = vec![vec![0.0f64; ncell]; rows.len()];
    let row_of: Vec<Option<usize>> = {
        let mut r = vec![None; ncell];
        for (i, &c) in rows.iter().enumerate() {
            r[c] = Some(i);
        }
        r
    };
    for &k in &free {
        if let Some(ri) = row_of[cell_of(k)] {
            for &(c, w) in &wts[k] {
                wm[ri][c as usize] += f64::from(w) / nf[rows[ri]] as f64;
            }
        }
    }
    let mut ata = vec![vec![0.0f64; ncell]; ncell];
    for row in &wm {
        for i in 0..ncell {
            if row[i] == 0.0 {
                continue;
            }
            for j in 0..ncell {
                ata[i][j] += row[i] * row[j];
            }
        }
    }
    let diag = (0..ncell).map(|i| ata[i][i]).sum::<f64>() / ncell as f64;
    // judgment: damping 1e-3 of the mean diagonal (a cell no held cell sees is left as it is)
    for i in 0..ncell {
        ata[i][i] += 1.0e-3 * diag.max(1.0e-30);
    }
    // the controller's changes held smooth: `V9::smooth` of the mean diagonal times the cells' Laplacian (each cell against its four
    // neighbours) on the change `du`, not on the rate (a penalty on the rate itself biased the fit: held cells missed their means by
    // 10-41 m after 10-15 Myr, measured), so the field the cells need is reached by smooth steps and nothing pulls it off its means
    let lap_nb = |c: usize| -> Vec<usize> {
        let (cx, cy) = ((c as i32) % cw, (c as i32) / cw);
        [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().filter_map(|&(dx, dy)| {
            let (x, y) = (cx + dx, cy + dy);
            if x >= 0 && y >= 0 && x < cw && y < ch { Some((y * cw + x) as usize) } else { None }
        }).collect()
    };
    let lam = v9.smooth * diag.max(1.0e-30);
    for i in 0..ncell {
        for j in lap_nb(i) {
            ata[i][i] += lam;
            ata[i][j] -= lam;
        }
    }
    // and the rates' own roughness (`V9::rough`): its Laplacian on the left, and the present rates' roughness off the right
    let mut ata_r = ata.clone();
    for i in 0..ncell {
        for j in lap_nb(i) {
            ata_r[i][i] += v9.rough * diag.max(1.0e-30);
            ata_r[i][j] -= v9.rough * diag.max(1.0e-30);
        }
    }
    let misses = |e: &Erosion| -> Vec<f64> {
        let mut sum = vec![0.0f64; ncell];
        for &k in &free {
            sum[cell_of(k)] += e.patch.surface(k) - z0[k];
        }
        (0..ncell).map(|c| if nf[c] > 0 { sum[c] / nf[c] as f64 } else { 0.0 }).collect()
    };
    // the settle blocks: the mean surface of `block` x `block` nodes
    let nb = n.div_ceil(laws.block);
    let blocks = |e: &Erosion| -> Vec<f64> {
        let mut sum = vec![0.0f64; nb * nb];
        let mut c = vec![0.0f64; nb * nb];
        for k in 0..nn {
            let b = (k / n / laws.block) * nb + (k % n) / laws.block;
            sum[b] += e.patch.surface(k);
            c[b] += 1.0;
        }
        (0..nb * nb).map(|b| sum[b] / c[b]).collect()
    };
    // diagnostic switch: FINE_V8_TRACE=1 prints each step
    let trace = std::env::var("FINE_V9_TRACE").is_ok_and(|v| v == "1");
    let mut miss_prev = misses(&e);
    let mut miss_hist: std::collections::VecDeque<Vec<f64>> = std::collections::VecDeque::new();
    let mut rate = vec![0.0f64; ncell];
    let mut ok = 0;
    let mut blk_hist: std::collections::VecDeque<Vec<f64>> = std::collections::VecDeque::new();
    blk_hist.push_back(blocks(&e));
    while rep.years < laws.t_max_yr {
        let before: Vec<f64> = if trace { e.patch.surfaces().to_vec() } else { Vec::new() };
        e.step(laws.dt_yr);
        rep.steps += 1;
        rep.years += laws.dt_yr;
        if rep.steps % laws.retag_every == 0 {
            retag(&mut e.patch, &mut tag_of);
        } else {
            v8_retag_at_base(&mut e.patch, rock, laws, &mut tag_of);
        }
        // the settle: the blocks' mean drift over the last `settle_window` steps (or as many as there have been) over the mean uplift
        // of that time (a step's debris moves a block's mean up and down; over a window the churn cancels and the trend is left)
        let blk_now = blocks(&e);
        let mu = free.iter().map(|&k| e.climate.uplift_m_yr[k].abs()).sum::<f64>() / free.len().max(1) as f64;
        let old = blk_hist.front().unwrap();
        let w = blk_hist.len() as f64;
        let drift = (0..old.len()).map(|b| (blk_now[b] - old[b]).abs()).sum::<f64>() / old.len() as f64;
        rep.settle = if mu > 0.0 { drift / (mu * laws.dt_yr * w) } else { 0.0 };
        blk_hist.push_back(blk_now);
        if blk_hist.len() > laws.settle_window {
            blk_hist.pop_front();
        }
        // the mean-fit: each held cell's mean rate and its miss; the change of the cells' uplift that makes each held cell's mean close
        // on its target in `tau_yr` (W du = -(rate + miss / tau), least squares)
        let miss = misses(&e);
        for c in 0..ncell {
            let r = (miss[c] - miss_prev[c]) / laws.dt_yr;
            // judgment: the rate is smoothed over two steps (a step's debris moves a cell's mean by a little either way)
            rate[c] = if rep.steps == 1 { r } else { 0.5 * (rate[c] + r) };
        }
        miss_prev = miss.clone();
        let mut b = vec![0.0f64; ncell];
        for (ri, &c) in rows.iter().enumerate() {
            let want = -(rate[c] + miss[c] / laws.tau_yr);
            for i in 0..ncell {
                b[i] += wm[ri][i] * want;
            }
        }
        let lam_r = v9.rough * diag.max(1.0e-30);
        for i in 0..ncell {
            for j in lap_nb(i) {
                b[i] -= lam_r * (cu[i] - cu[j]);
            }
        }
        let du = solve(ata_r.clone(), b);
        for c in 0..ncell {
            // judgment: a cell's rate may go below zero (subsidence): a cell that the ground round it fills with its debris and sediment
            // is held at its height only by sinking as it fills, as a basin does
            cu[c] += laws.gain * du[c];
        }
        lay_uplift(&mut e.climate, &fixed, &cu);
        // judgment: the fit is judged on each cell's miss averaged over the last `settle_steps` steps. Run to its end each step, the failure
        // moves a slope's whole excess at once (1e12 kg a 100 kyr step on these tiles), so a cell's mean jumps by metres a step about its
        // target (measured: the worst held cell's miss 5-28 m from step to step after 10 Myr, the mean 1.3-3 m); the fixed point is the
        // mean about which it jumps
        miss_hist.push_back(miss.clone());
        if miss_hist.len() > laws.settle_steps {
            miss_hist.pop_front();
        }
        let miss_avg: Vec<f64> = (0..ncell).map(|c| miss_hist.iter().map(|m| m[c]).sum::<f64>() / miss_hist.len() as f64).collect();
        let worst_now = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss[c].abs()).fold(0.0, f64::max);
        let core: Vec<f64> = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss_avg[c].abs()).collect();
        rep.fit_unheld_m = (0..ncell).filter(|&c| core_cell(c) && nf[c] > 0 && row_of[c].is_none()).map(|c| miss[c].abs()).fold(0.0, f64::max);
        rep.fit_worst_m = core.iter().fold(0.0, |a: f64, &m| a.max(m));
        rep.fit_mean_m = core.iter().sum::<f64>() / core.len().max(1) as f64;
        if trace {
            let dz: Vec<f64> = (0..nn).map(|k| e.patch.surface(k) - before[k]).collect();
            let mean = dz.iter().sum::<f64>() / nn as f64;
            let cov = (0..nn).map(|k| e.patch.thickness(k)).sum::<f64>() / nn as f64;
            let big = dz.iter().filter(|d| d.abs() > 5.0).count();
            let wc = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).max_by(|&a, &b| miss[a].abs().total_cmp(&miss[b].abs())).unwrap_or(0);
            eprintln!(
                "[fine v9]   worst cell ({}, {}): miss {:.2} m, rate {:.2e} m/yr, uplift {:.2e} (Ahnert {:.2e}), free nodes {}",
                cx_lo + (wc as i32 % cw), cy_lo + (wc as i32 / cw), miss[wc], rate[wc], cu[wc], base_u[wc], nf[wc]
            );
            eprintln!(
                "[fine v9] step {} {:.1} Myr settle {:.4} fit worst {:.2} mean {:.2} m (this step's worst {worst_now:.2}; unheld {:.1}); mean u {:.3e} (start {:.3e}); mean dz {mean:.3} |dz|>5m {big} cover {cov:.2}; failure moved {:.2e} kg passes {}; s failure {:.2} rivers {:.2}",
                rep.steps, rep.years / 1e6, rep.settle, rep.fit_worst_m, rep.fit_mean_m, rep.fit_unheld_m, mu, rep.mean_u_start, e.last.fail.moved_kg, e.last.fail.passes, e.last.times.failure, e.last.times.rivers
            );
        }
        ok = if rep.settle < laws.settle && rep.fit_worst_m < laws.fit_tol_m { ok + 1 } else { 0 };
        if ok >= laws.settle_steps && rep.years >= laws.t_min_yr {
            break;
        }
    }
    // the polish: the live engine's shorter steps with the uplift held
    for _ in 0..laws.polish_steps {
        e.step(laws.polish_dt_yr);
        rep.years += laws.polish_dt_yr;
    }
    let miss = misses(&e);
    let core: Vec<f64> = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss[c].abs()).collect();
        rep.fit_unheld_m = (0..ncell).filter(|&c| core_cell(c) && nf[c] > 0 && row_of[c].is_none()).map(|c| miss[c].abs()).fold(0.0, f64::max);
    rep.fit_worst_m = core.iter().fold(0.0, |a: f64, &m| a.max(m));
    rep.fit_mean_m = core.iter().sum::<f64>() / core.len().max(1) as f64;
    for c in 0..ncell {
        rep.du_max = rep.du_max.max(cu[c] - base_u[c]);
        rep.du_min = rep.du_min.min(cu[c] - base_u[c]);
        rep.u_min = rep.u_min.min(cu[c]);
    }
    rep.mean_u_end = mean_u_of(&e.climate);
    // the tile: the surface, the routing's dispersed area and principal receiver
    let runoff = e.climate.runoff_m_s.clone();
    let rt = route::route_with(&e.patch, &runoff, e.params.channel_scale, e.params.routing);
    let mut t = Tile {
        key,
        x0,
        y0,
        n,
        z: e.patch.surfaces().iter().map(|&v| v as f32).collect(),
        area: rt.area.iter().map(|&v| v as f32).collect(),
        recv: rt.recv.clone(),
        fixed: e.patch.fixed.clone(),
        years: rep.years,
        settle: rep.settle,
        d,
        shore: Vec::new(),
    };
    t.shore_field();
    let extra = V8Extra { cx0: cx_lo, cy0: cy_lo, cw, ch, uplift: cu, cover: (0..nn).map(|k| e.patch.thickness(k) as f32).collect() };
    rep.cpu_s = t_cpu.elapsed().as_secs_f64();
    (t, extra, e, rep)
}

/// Gaussian elimination with partial pivoting (the fit's small dense system).
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let piv = (col..n).max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs())).unwrap();
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        if d.abs() < 1e-300 {
            continue;
        }
        for r in col + 1..n {
            let f = a[r][col] / d;
            if f == 0.0 {
                continue;
            }
            for c in col..n {
                a[r][c] -= f * a[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = vec![0.0f64; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for c in r + 1..n {
            s -= a[r][c] * x[c];
        }
        x[r] = if a[r][r].abs() < 1e-300 { 0.0 } else { s / a[r][r] };
    }
    x
}

// ---------------------------------------------------------------------------------------------------------------------
// v10: the v8 tile run on to the round engine's fixed point (2026-12-02, EROSION v2)
// ---------------------------------------------------------------------------------------------------------------------
//
// `make_v10` starts from a baked v8 tile (its ground, its cover and its cells' uplift: `v8_engine`) and runs `make_v8`'s mean-fit on
// the engine of `docs/WORLD-EROSION.md` 11: a step is rounds of `erosion::ROUND_YR`, each round re-routing the flow, so the fixed point
// is the same at any step (bit for bit at steps that are whole rounds). The uplift is laid as v8 lays it (Catmull-Rom, `V8Extra::
// uplift_at`): the v8 tiles carry the branching valley networks the v9 tiles lost (`docs/WORLD-EROSION.md` 8), and their cells' rates are
// the start. On a coast tile the waves run too (`V10::waves`: `erosion::coast::step`, the world's wind over the sea's fetch; the sea's
// nodes stay base level, so the waves move the sand of the land's swash band along the shore, not the sea's cover). A v10 file is a v8
// file (the same records and trailer) under the tag `fine-v10`; `v10_engine` runs on it.

/// The cache file's tag for v10 tiles.
pub const V10_TAG: &str = "fine-v10";

/// A v10 tile's file in a cache directory.
pub fn v10_path(dir: &std::path::Path, roll: u32, key: (i32, i32)) -> std::path::PathBuf {
    dir.join(format!("{V10_TAG}-{roll:08x}-{}-{}.bin", key.0, key.1))
}

/// What `make_v10` is run with: `make_v8`'s laws (its settle and fit tests, run from the v8 tile) and whether the waves run.
#[derive(Clone, Debug)]
pub struct V10 {
    pub base: V8,
    pub waves: bool,
}

impl V10 {
    /// `V8::with_thresholds`, run from the v8 tile: judgment: at least 1 Myr (the settle's window is 1 Myr: the run is judged on drift it
    /// made itself, not the v8 engine's) and at most 6 Myr (what the bake can pay: `docs/WORLD-EROSION.md` 11), the waves on.
    pub fn with_thresholds(s_crit: [f64; 18]) -> V10 {
        let mut base = V8::with_thresholds(s_crit);
        base.t_min_yr = 1.0e6;
        base.t_max_yr = 6.0e6;
        V10 { base, waves: true }
    }
}

/// The deep-water waves on a tile's coast: the world's wind (`Air::wind`, from the quarter `Air::from`) over the sea's run upwind of the
/// tile's middle cell (the first sea met going upwind, then its run of sea cells, 1 km each; None past the map's edge: fully grown), by
/// the SPM law (`erosion::coast::fetch_waves`). None for a tile with no sea cell in it or round it (judgment: the tile's 8 x 8 cells and
/// one more each way).
pub fn v10_waves(s: &Settings, key: (i32, i32)) -> Option<erosion::coast::Waves> {
    let sea_at = |x: i32, y: i32| x >= 0 && y >= 0 && x < W && y < H && s.cell(x, y).water == Water::Sea;
    let (cx0, cy0) = (key.0 * 8, key.1 * 8);
    if !(cy0 - 1..cy0 + 9).any(|y| (cx0 - 1..cx0 + 9).any(|x| sea_at(x, y))) {
        return None;
    }
    // the way the waves travel (downwind), map x east, y south; `Geology::wind`'s quarters: 0 west, 1 east, 2 north, 3 south
    let (dx, dy) = match s.air.from {
        0 => (1, 0),
        1 => (-1, 0),
        2 => (0, 1),
        _ => (0, -1),
    };
    let (mut x, mut y) = (cx0 + 4, cy0 + 4);
    // upwind to the first sea, then along its run
    while x >= 0 && y >= 0 && x < W && y < H && !sea_at(x, y) {
        x -= dx;
        y -= dy;
    }
    let mut run = 0.0;
    let fetch = loop {
        if x < 0 || y < 0 || x >= W || y >= H {
            break None;
        }
        if !sea_at(x, y) {
            break Some(run);
        }
        run += 1000.0;
        x -= dx;
        y -= dy;
    };
    let g = super::mechanics::world_gravity(s);
    let (hs0, tp) = erosion::coast::fetch_waves(f64::from(s.air.wind) / 10.0, fetch, g);
    Some(erosion::coast::Waves { hs0, tp, dir: (dy as f64).atan2(dx as f64) })
}

/// The live engine on a baked v10 tile: `v8_engine`, with the waves on a coast (`V10::waves`).
pub fn v10_engine(s: &Settings, t: &Tile, x: &V8Extra, life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock, laws: &V10) -> Erosion {
    let mut e = v8_engine(s, t, x, life, rock, &laws.base);
    if laws.waves {
        if let Some(w) = v10_waves(s, t.key) {
            e.climate.waves = Some(w);
            e.params.on.waves = true;
        }
    }
    e
}

/// Make a v10 tile from the v8 tile `from` and its trailer `fx`: `make_v8`'s mean-fit and settle (`V8`'s laws) on the round engine, from
/// the v8 ground, cover and cells' rates. Returns what `make_v8` returns (the report's `du` is against Ahnert's rates, as v8's).
pub fn make_v10(s: &Settings, key: (i32, i32), life: bool, rock: &dyn Fn(f64, f64, f64) -> Rock, v10: &V10, from: &Tile, fx: &V8Extra) -> (Tile, V8Extra, Erosion, V8Report) {
    let laws = &v10.base;
    let t_cpu = std::time::Instant::now();
    let (n, x0, y0, z0, _) = v8_grid(s, key);
    let nn = n * n;
    let d = if life { D_LIFE } else { D_LIFELESS };
    let mut e = v10_engine(s, from, fx, life, rock, v10);
    let mut tag_of: [Option<u8>; 18] = [None; 18];
    v8_tag(&mut e.patch, rock, laws, &mut tag_of);
    e.patch.refresh();
    let (cx_lo, cw) = cell_span(x0, n);
    let (cy_lo, ch) = cell_span(y0, n);
    assert!(cx_lo == fx.cx0 && cy_lo == fx.cy0 && cw == fx.cw && ch == fx.ch, "the v8 trailer's cells are not this tile's");
    let ncell = (cw * ch) as usize;
    let base_u: Vec<f64> = (0..ncell).map(|c| uplift(s, cx_lo + (c as i32 % cw), cy_lo + (c as i32 / cw))).collect();
    let mut cu = fx.uplift.clone();
    let wts: Vec<[(u32, f32); 16]> = (0..nn)
        .map(|k| {
            let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
            let (fxx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
            let (ax, ay) = (fxx.floor(), fy.floor());
            let (wx, wy) = (cr_weights(fxx - ax), cr_weights(fy - ay));
            let mut out = [(0u32, 0.0f32); 16];
            for b in 0..4 {
                for a in 0..4 {
                    let (cx, cy) = (ax as i32 - 1 + a as i32 - cx_lo, ay as i32 - 1 + b as i32 - cy_lo);
                    out[b * 4 + a] = ((cy * cw + cx) as u32, (wx[a] * wy[b]) as f32);
                }
            }
            out
        })
        .collect();
    let fixed = e.patch.fixed.clone();
    let lay_uplift = |cl: &mut Climate, cu: &[f64]| {
        for k in 0..nn {
            cl.uplift_m_yr[k] = if fixed[k] { 0.0 } else { wts[k].iter().map(|&(c, w)| f64::from(w) * cu[c as usize]).sum::<f64>() };
        }
    };
    lay_uplift(&mut e.climate, &cu);
    let free: Vec<usize> = (0..nn).filter(|&k| !fixed[k]).collect();
    let mean_u_of = |cl: &Climate| free.iter().map(|&k| cl.uplift_m_yr[k]).sum::<f64>() / free.len().max(1) as f64;
    let mut rep = V8Report { mean_u_start: mean_u_of(&e.climate), ..V8Report::default() };
    // the held cells, the fit's matrix, the misses and the settle blocks: as `make_v8`
    let cell_of = |k: usize| -> usize {
        let (mx, my) = (x0 + (k % n) as f64 * DX_M, y0 + (k / n) as f64 * DX_M);
        (((my / 1000.0).floor() as i32 - cy_lo) * cw + ((mx / 1000.0).floor() as i32 - cx_lo)) as usize
    };
    let mut nf = vec![0usize; ncell];
    for &k in &free {
        nf[cell_of(k)] += 1;
    }
    let full = (1000.0 / DX_M) * (1000.0 / DX_M);
    let rows: Vec<usize> = (0..ncell).filter(|&c| nf[c] as f64 >= laws.held_share * full).collect();
    let core_cell = |c: usize| {
        let (cx, cy) = (cx_lo + (c as i32 % cw), cy_lo + (c as i32 / cw));
        cx >= key.0 * 8 && cx < key.0 * 8 + 8 && cy >= key.1 * 8 && cy < key.1 * 8 + 8
    };
    let mut wm = vec![vec![0.0f64; ncell]; rows.len()];
    let row_of: Vec<Option<usize>> = {
        let mut r = vec![None; ncell];
        for (i, &c) in rows.iter().enumerate() {
            r[c] = Some(i);
        }
        r
    };
    for &k in &free {
        if let Some(ri) = row_of[cell_of(k)] {
            for &(c, w) in &wts[k] {
                wm[ri][c as usize] += f64::from(w) / nf[rows[ri]] as f64;
            }
        }
    }
    let mut ata = vec![vec![0.0f64; ncell]; ncell];
    for row in &wm {
        for i in 0..ncell {
            if row[i] == 0.0 {
                continue;
            }
            for j in 0..ncell {
                ata[i][j] += row[i] * row[j];
            }
        }
    }
    let diag = (0..ncell).map(|i| ata[i][i]).sum::<f64>() / ncell as f64;
    for i in 0..ncell {
        ata[i][i] += 1.0e-3 * diag.max(1.0e-30);
    }
    let misses = |e: &Erosion| -> Vec<f64> {
        let mut sum = vec![0.0f64; ncell];
        for &k in &free {
            sum[cell_of(k)] += e.patch.surface(k) - z0[k];
        }
        (0..ncell).map(|c| if nf[c] > 0 { sum[c] / nf[c] as f64 } else { 0.0 }).collect()
    };
    let nb = n.div_ceil(laws.block);
    let blocks = |e: &Erosion| -> Vec<f64> {
        let mut sum = vec![0.0f64; nb * nb];
        let mut c = vec![0.0f64; nb * nb];
        for k in 0..nn {
            let b = (k / n / laws.block) * nb + (k % n) / laws.block;
            sum[b] += e.patch.surface(k);
            c[b] += 1.0;
        }
        (0..nb * nb).map(|b| sum[b] / c[b]).collect()
    };
    // diagnostic switch: FINE_V10_TRACE=1 prints each step
    let trace = std::env::var("FINE_V10_TRACE").is_ok_and(|v| v == "1");
    let mut miss_prev = misses(&e);
    let mut rate = vec![0.0f64; ncell];
    let mut ok = 0;
    let mut blk_hist: std::collections::VecDeque<Vec<f64>> = std::collections::VecDeque::new();
    blk_hist.push_back(blocks(&e));
    while rep.years < laws.t_max_yr {
        e.step(laws.dt_yr);
        rep.steps += 1;
        rep.years += laws.dt_yr;
        if rep.steps % laws.retag_every == 0 {
            v8_tag(&mut e.patch, rock, laws, &mut tag_of);
        } else {
            v8_retag_at_base(&mut e.patch, rock, laws, &mut tag_of);
        }
        let blk_now = blocks(&e);
        let mu = free.iter().map(|&k| e.climate.uplift_m_yr[k].abs()).sum::<f64>() / free.len().max(1) as f64;
        let old = blk_hist.front().unwrap();
        let w = blk_hist.len() as f64;
        let drift = (0..old.len()).map(|b| (blk_now[b] - old[b]).abs()).sum::<f64>() / old.len() as f64;
        rep.settle = if mu > 0.0 { drift / (mu * laws.dt_yr * w) } else { 0.0 };
        blk_hist.push_back(blk_now);
        if blk_hist.len() > laws.settle_window {
            blk_hist.pop_front();
        }
        let miss = misses(&e);
        for c in 0..ncell {
            let r = (miss[c] - miss_prev[c]) / laws.dt_yr;
            rate[c] = if rep.steps == 1 { r } else { 0.5 * (rate[c] + r) };
        }
        miss_prev = miss.clone();
        let mut b = vec![0.0f64; ncell];
        for (ri, &c) in rows.iter().enumerate() {
            let want = -(rate[c] + miss[c] / laws.tau_yr);
            for i in 0..ncell {
                b[i] += wm[ri][i] * want;
            }
        }
        let du = solve(ata.clone(), b);
        for c in 0..ncell {
            cu[c] += laws.gain * du[c];
        }
        lay_uplift(&mut e.climate, &cu);
        let core: Vec<f64> = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss[c].abs()).collect();
        rep.fit_unheld_m = (0..ncell).filter(|&c| core_cell(c) && nf[c] > 0 && row_of[c].is_none()).map(|c| miss[c].abs()).fold(0.0, f64::max);
        rep.fit_worst_m = core.iter().fold(0.0, |a: f64, &m| a.max(m));
        rep.fit_mean_m = core.iter().sum::<f64>() / core.len().max(1) as f64;
        if trace {
            let cov = (0..nn).map(|k| e.patch.thickness(k)).sum::<f64>() / nn as f64;
            eprintln!(
                "[fine v10] step {} {:.1} Myr settle {:.4} fit worst {:.2} mean {:.2} m (unheld {:.1}); mean u {:.3e} (start {:.3e}); cover {cov:.2}; rounds {} failure {:.2e} kg; s {:.1} (rivers {:.1}, waves {:.1})",
                rep.steps, rep.years / 1e6, rep.settle, rep.fit_worst_m, rep.fit_mean_m, rep.fit_unheld_m, mu, rep.mean_u_start, e.last.joint_rounds, e.last.fail.moved_kg, e.last.times.total(), e.last.times.rivers, e.last.times.waves
            );
        }
        ok = if rep.settle < laws.settle && rep.fit_worst_m < laws.fit_tol_m { ok + 1 } else { 0 };
        if ok >= laws.settle_steps && rep.years >= laws.t_min_yr {
            break;
        }
    }
    let miss = misses(&e);
    let core: Vec<f64> = (0..ncell).filter(|&c| core_cell(c) && row_of[c].is_some()).map(|c| miss[c].abs()).collect();
    rep.fit_unheld_m = (0..ncell).filter(|&c| core_cell(c) && nf[c] > 0 && row_of[c].is_none()).map(|c| miss[c].abs()).fold(0.0, f64::max);
    rep.fit_worst_m = core.iter().fold(0.0, |a: f64, &m| a.max(m));
    rep.fit_mean_m = core.iter().sum::<f64>() / core.len().max(1) as f64;
    for c in 0..ncell {
        rep.du_max = rep.du_max.max(cu[c] - base_u[c]);
        rep.du_min = rep.du_min.min(cu[c] - base_u[c]);
        rep.u_min = rep.u_min.min(cu[c]);
    }
    rep.mean_u_end = mean_u_of(&e.climate);
    let runoff = e.climate.runoff_m_s.clone();
    let rt = route::route_with(&e.patch, &runoff, e.params.channel_scale, e.params.routing);
    let mut t = Tile {
        key,
        x0,
        y0,
        n,
        z: e.patch.surfaces().iter().map(|&v| v as f32).collect(),
        area: rt.area.iter().map(|&v| v as f32).collect(),
        recv: rt.recv.clone(),
        fixed: e.patch.fixed.clone(),
        years: from.years + rep.years,
        settle: rep.settle,
        d,
        shore: Vec::new(),
    };
    t.shore_field();
    let extra = V8Extra { cx0: cx_lo, cy0: cy_lo, cw, ch, uplift: cu, cover: (0..nn).map(|k| e.patch.thickness(k) as f32).collect() };
    rep.cpu_s = t_cpu.elapsed().as_secs_f64();
    (t, extra, e, rep)
}

#[cfg(test)]
#[path = "../../tests/world/fine__tests.rs"]
mod tests;

// ---------------------------------------------------------------------------------------------------------------------
// the shore laws on a fine tile (2026-12-02, EROSION v4): the waves and the wind, as `RealmSource` lays them
// ---------------------------------------------------------------------------------------------------------------------

/// Turn the waves and the wind on in an engine made on a fine tile (`v8_engine`, `v10_engine`): the waves of `v10_waves` (none off the
/// sea), the world's 10 m wind laid between the cells' middles (`Cell::wind`, tenths of m/s, bilinear as `RealmSource` lays it) blowing
/// the way `Air::from` says, and the air's density at the tile's mean warmth (`RealmSource`'s: 1.2 kg/m3 x `world.air` thousandths x
/// 288.15 K / T; judgment there). Returns whether the waves are on (a tile with no sea gets the wind only).
pub fn shore_on(s: &Settings, e: &mut Erosion, key: (i32, i32)) -> bool {
    let n = e.patch.len();
    e.climate.wind_dir = match s.air.from {
        0 => 0.0,
        1 => std::f64::consts::PI,
        2 => std::f64::consts::FRAC_PI_2,
        _ => -std::f64::consts::FRAC_PI_2,
    };
    for k in 0..n {
        let (mx, my) = e.patch.xy(k);
        let (fx, fy) = (mx / 1000.0 - 0.5, my / 1000.0 - 0.5);
        let (ax, ay) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - ax, fy - ay);
        let mut wd = 0.0f64;
        for (ox, oy, w) in [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)] {
            let c = s.cell((ax as i32 + ox).clamp(0, W - 1), (ay as i32 + oy).clamp(0, H - 1));
            wd += w * f64::from(c.wind);
        }
        e.climate.u10[k] = wd / 10.0;
    }
    let mean_t = e.climate.temp_k.iter().sum::<f64>() / n.max(1) as f64;
    e.climate.air_density = 1.2 * (f64::from(s.world.air) / 1000.0) * 288.15 / mean_t;
    e.params.on.wind = true;
    let w = v10_waves(s, key);
    e.climate.waves = w;
    e.params.on.waves = w.is_some();
    w.is_some()
}
