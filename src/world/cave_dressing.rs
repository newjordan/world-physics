//! CAVE DRESSING: what the water did to a passage after it opened it, and what it left there. (`world::dressing` is
//! the overworld's set dressing; this is the caves'.) Off unless a caller asks (`wander`, `Voxels::with_cave_dressing`);
//! then everything is ordinary voids and fills, so it is walked on, dug and hauled like any other ground.
//!
//! Two things happen. **The shape**: a passage wanders off its ruler line along the region's two joint sets (`wander`);
//! its walls take niches and buttresses, its roof bell holes and pockets, here and there a collapsed dome with the
//! fallen blocks under it; a drained passage's stream leaves a narrow winding slot under the old tube (a keyhole), as
//! deep as the world says it had time to cut (`Seg::canyon`). **What is left behind** (`Dressing::fill`): dripstone,
//! flowstone and rimstone pools under rock that holds carbonate; gypsum needles and blades in the sour caves and under
//! sulphate rock; salt under salt.
//!
//! What the world decides: where the passages are, their size, their canyon, the water table, the minerals of the rock
//! over each roof, the rain and the drying power of the air over the cell, and which caves are sour. What is judgment:
//! every shape, spacing and size here.
//!
//! The air has about 250 ppm of CO2 and the ground has no life, so the world's own book (`chem::caves`: a drip from a
//! soil as lean as the air) says calcite barely drips out of it. judgment: dripstone is drawn anyway, as the work of
//! very long evaporation and of water warming in the rock, thin where the rain is thin, and only under rock that holds
//! the mineral. Gypsum and salt need no CO2.

use std::sync::Arc;

use super::chem::brine::Salt;
use super::chem::phase::Phase;
use super::geology::Rock;
use super::halls::Room;
use super::makeup::{Makeup, Mineral};
use super::voxel::{self, Column, Mat, Passages, Seg, Voxels, CELL_M, FRESH};

/// Calcite laid by water: flowstone, dripstone, rimstone.
pub const FLOWSTONE: Mat = 12;
/// Aragonite: needles and frostwork.
pub const ARAGONITE: Mat = 13;
pub const GYPSUM: Mat = 14;
pub const HALITE: Mat = 15;

pub fn is_deposit(m: Mat) -> bool {
    (FLOWSTONE..=HALITE).contains(&m)
}

// ───────────────────────── noise ─────────────────────────

fn unit(x: i64, y: i64, s: u32) -> f64 {
    (f64::from(crate::hash(x as i32, y as i32, s)) + 0.5) / 4_294_967_296.0
}

/// Smooth value noise, -1 to 1, one lattice step to the unit.
fn noise(x: f64, y: f64, s: u32) -> f64 {
    let (ix, iy) = (x.floor(), y.floor());
    let (fx, fy) = (x - ix, y - iy);
    let (ux, uy) = (fx * fx * (3.0 - 2.0 * fx), fy * fy * (3.0 - 2.0 * fy));
    let v = |dx: i64, dy: i64| unit(ix as i64 + dx, iy as i64 + dy, s) * 2.0 - 1.0;
    let a = v(0, 0) + (v(1, 0) - v(0, 0)) * ux;
    let b = v(0, 1) + (v(1, 1) - v(0, 1)) * ux;
    a + (b - a) * uy
}

/// A triangle wave of period 1, -1 to 1.
fn tri(t: f64) -> f64 {
    4.0 * (t - (t + 0.5).floor()).abs() - 1.0
}

/// The thing of a jittered lattice (spacing `cell`, one chance in each square, `share` of them taken) nearest in
/// proportion to its own reach: (distance, its centre, its three numbers). Centres sit on column middles.
fn sites(mx: f64, my: f64, cell: f64, share: f64, salt: u32, mut f: impl FnMut(f64, (f64, f64), [f64; 3])) {
    let (i0, j0) = ((mx / cell).floor() as i64, (my / cell).floor() as i64);
    for j in j0 - 1..=j0 + 1 {
        for i in i0 - 1..=i0 + 1 {
            if unit(i, j, salt) >= share {
                continue;
            }
            let c = (
                ((i as f64 + 0.15 + 0.7 * unit(i, j, salt ^ 0x11)) * cell).floor() + 0.5,
                ((j as f64 + 0.15 + 0.7 * unit(i, j, salt ^ 0x22)) * cell).floor() + 0.5,
            );
            let q = (mx - c.0).hypot(my - c.1);
            if q < cell {
                f(q, c, [unit(i, j, salt ^ 0x33), unit(i, j, salt ^ 0x44), unit(i, j, salt ^ 0x55)]);
            }
        }
    }
}

// ───────────────────────── joints, and the wander ─────────────────────────

const BLOCK_M: f64 = 8000.0;

/// The region's two joint sets, radians (the same draw as `cave_mature::genesis`: one pair an 8 km block).
pub fn joint_sets(bx: i64, by: i64) -> [f64; 2] {
    let t1 = unit(bx, by, 0x701e) * std::f64::consts::PI;
    let t2 = t1 + std::f64::consts::FRAC_PI_2 + (unit(bx, by, 0x702e) - 0.5) * 30f64.to_radians();
    [t1, t2]
}

// judgment: a passage bends up to 17 m off its line over about a hundred metres, and jogs a few metres sideways where
// it steps from one joint to the next, every 43 and 61 m.
const BEND_M: f64 = 17.0;
const BEND_CELL_M: f64 = 105.0;
const JOG: [(f64, f64); 2] = [(3.4, 43.0), (2.6, 61.0)];

/// How far, east and south, whatever lies at a point of the plan is moved. Continuous, so what joined still joins.
pub fn shift(x: f64, y: f64) -> (f64, f64) {
    let (bx, by) = (x / BEND_CELL_M, y / BEND_CELL_M);
    let mut d = (BEND_M * noise(bx, by, 0xbe4d), BEND_M * noise(bx, by, 0xbe4e));
    let (gx, gy) = (x / BLOCK_M - 0.5, y / BLOCK_M - 0.5);
    let (ix, iy) = (gx.floor(), gy.floor());
    for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
        let w = (if i == 0 { 1.0 - (gx - ix) } else { gx - ix }) * (if j == 0 { 1.0 - (gy - iy) } else { gy - iy });
        if w <= 0.0 {
            continue;
        }
        for (k, th) in joint_sets(ix as i64 + i, iy as i64 + j).into_iter().enumerate() {
            let (ux, uy) = (th.cos(), th.sin());
            let s = x * ux + y * uy + 9.0 * noise(x / 70.0, y / 70.0, 0x1f0 + k as u32);
            let off = w * JOG[k].0 * tri(s / JOG[k].1);
            d.0 -= off * uy;
            d.1 += off * ux;
        }
    }
    d
}

/// Take every passage and room off its ruler line (`shift`), cutting long pieces so they can follow.
pub fn wander(caves: &mut [Passages], rooms: &mut [Room]) {
    let moved = |p: [f64; 3]| {
        let d = shift(p[0], p[1]);
        [p[0] + d.0, p[1] + d.1, p[2]]
    };
    for p in caves.iter_mut() {
        let mut segs = Vec::with_capacity(p.segs.len() * 2);
        let mut standing = usize::MAX;
        for (k, g) in p.segs.iter().enumerate() {
            if k == p.standing_from {
                standing = segs.len();
            }
            let n = (g.len_m() / 7.0).ceil().max(1.0) as usize;
            let at = |q: usize| {
                let t = q as f64 / n as f64;
                moved([g.a[0] + (g.b[0] - g.a[0]) * t, g.a[1] + (g.b[1] - g.a[1]) * t, g.a[2] + (g.b[2] - g.a[2]) * t])
            };
            for q in 0..n {
                segs.push(Seg { a: at(q), b: at(q + 1), ..*g });
            }
        }
        if p.standing_from == p.segs.len() {
            standing = segs.len();
        }
        p.segs = segs;
        p.standing_from = standing;
        if p.cave.mouth {
            let (x0, y0) = (f64::from(p.cave.at.0) * CELL_M, f64::from(p.cave.at.1) * CELL_M);
            let (x, y) = p.mouth_xy.unwrap_or((x0 + CELL_M / 2.0, y0 + CELL_M / 2.0));
            let d = shift(x, y);
            // a shaft is found by its own cell: it stays in it
            p.mouth_xy = Some(((x + d.0).clamp(x0 + 0.5, x0 + CELL_M - 0.5), (y + d.1).clamp(y0 + 0.5, y0 + CELL_M - 0.5)));
        }
    }
    for r in rooms.iter_mut() {
        r.floor = moved(r.floor);
    }
}

// ───────────────────────── the shape of a passage ─────────────────────────

/// A collapsed dome over a passage: (how much of its height the point stands under, 0 to 1; its radius; its height).
/// judgment: one chance in each 62 m square, 6 to 12 m across the half, 5 to 15 m high.
fn dome(mx: f64, my: f64) -> Option<(f64, f64, f64)> {
    let mut out: Option<(f64, f64, f64)> = None;
    sites(mx, my, 62.0, 0.45, 0xd0e1, |q, _, [a, b, _]| {
        let r = 6.0 + 6.0 * a;
        if q < r {
            let k = (1.0 - (q / r).powi(2)).sqrt();
            if out.is_none_or(|o| k > o.0) {
                out = Some((k, r, 5.0 + 10.0 * b));
            }
        }
    });
    out
}

/// Bell holes and pockets: how far a roof is eaten up into here, m. judgment: sizes and how many.
fn pocket(mx: f64, my: f64) -> f64 {
    let mut up = 0.0f64;
    sites(mx, my, 6.5, 0.42, 0x90c1, |q, _, [a, b, _]| {
        let r = 1.2 + 2.0 * a;
        if q < r {
            up = up.max(r * (0.5 + 1.2 * b) * (1.0 - (q / r).powi(2)).sqrt());
        }
    });
    up
}

/// What every piece over a column shares: worked out once for the column (many pieces overlap each one).
#[derive(Clone, Copy)]
struct Shared {
    wall: f64,
    fallen: Option<(f64, f64, f64)>,
    pocket: f64,
}

fn shared(mx: f64, my: f64) -> Shared {
    thread_local! {
        static LAST: std::cell::Cell<Option<(u64, u64, Shared)>> = const { std::cell::Cell::new(None) };
    }
    let key = (mx.to_bits(), my.to_bits());
    if let Some((x, y, s)) = LAST.get()
        && (x, y) == key
    {
        return s;
    }
    let s = Shared {
        wall: (1.0 + 0.24 * noise(mx / 13.0, my / 13.0, 0x3a11) + 0.17 * noise(mx / 3.7, my / 3.7, 0x3a12)).clamp(0.8, 1.3),
        fallen: dome(mx, my),
        pocket: pocket(mx, my) + 0.3 * noise(mx / 2.3, my / 2.3, 0x3a13),
    };
    LAST.set(Some((key.0, key.1, s)));
    s
}

/// The void one passage piece makes in the column at a point, as the water shaped it: (floor, roof).
pub fn span(g: &Seg, mx: f64, my: f64) -> Option<(f64, f64)> {
    let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 { (((mx - g.a[0]) * dx + (my - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
    let (px, py) = (mx - g.a[0] - t * dx, my - g.a[1] - t * dy);
    let d = px.hypot(py);
    let hw = g.w / 2.0;
    if d > hw * 2.0 {
        return None;
    }
    // niches and buttresses along the walls; a collapse widens the passage into a chamber
    let Shared { wall, fallen, pocket: eaten } = shared(mx, my);
    let hwe = hw * wall * (1.0 + 0.5 * fallen.map_or(0.0, |f| f.0));
    if d >= hwe.min(hw * 2.0) {
        return None;
    }
    let u2 = (d / hwe).powi(2);
    let zc = g.a[2] + t * (g.b[2] - g.a[2]);
    let round = (1.0 - u2).max(0.0).sqrt();
    // a floor flatter than the roof (it lies on a bedding plane, and what the water dropped lies on it)
    let mut floor = zc - g.h / 2.0 * 0.85 * (1.0 - u2 * u2).max(0.0).sqrt();
    let mut roof = zc + g.h / 2.0 * round + g.arch * (1.0 - u2).max(0.0);
    roof += eaten * round;
    if let Some((k, _, high)) = fallen {
        roof += high * k * round.sqrt();
    }
    // the keyhole: the stream's own slot under the old tube, winding across its floor, shallowing now and then so there
    // is a way down into it and out again (judgment: width, winding and where it shallows; the depth is the piece's)
    if g.canyon > 0.5 {
        let side = if dx * py - dy * px >= 0.0 { d } else { -d };
        let off = side - 0.5 * hw * noise(mx / 17.0, my / 17.0, 0x51a1);
        let half = 1.35 + 0.45 * noise(mx / 7.0, my / 7.0, 0x51a2);
        if off.abs() < half {
            let depth = g.canyon * (0.7 + 1.5 * noise(mx / 48.0, my / 48.0, 0x51a3)).clamp(0.1, 1.0);
            let k = (off.abs() / half).powi(4);
            // ledges where a harder bed held
            let ledge = if off.abs() > half * 0.55 && noise(mx / 11.0, my / 11.0, 0x51a4) > 0.15 { 0.45 } else { 0.0 };
            floor = floor.min(zc - g.h / 2.0 * 0.7 - depth * (1.0 - 0.35 * k - ledge));
        }
    }
    (roof - floor > 0.3).then_some((floor, roof))
}

/// A great hall's roof is no smooth dome either: ribs, pockets and hanging blocks. Takes and gives (floor, roof).
pub fn vault((floor, roof): (f64, f64), mx: f64, my: f64) -> (f64, f64) {
    if roof - floor < 4.5 {
        return (floor, roof);
    }
    let rib = 2.2 * noise(mx / 9.0, my / 9.0, 0x7a01).abs() + 0.9 * noise(mx / 3.1, my / 3.1, 0x7a02);
    (floor, roof - rib.min(roof - floor - 4.0) + 0.6 * pocket(mx, my))
}

// ───────────────────────── what the water left ─────────────────────────

/// The caves' deposits, laid column by column.
pub struct Dressing {
    mk: Arc<Makeup>,
}

/// Where a column stands in a passage: the piece it is deepest inside.
#[derive(Clone, Copy)]
struct Here {
    cave: usize,
    /// From the piece's line, m, and that over its half width.
    d: f64,
    u: f64,
    zc: f64,
    h: f64,
    canyon: f64,
    hall: bool,
}

/// What the rock over a roof can give the water, as mass shares.
#[derive(Clone, Copy, Default)]
struct Gives {
    carbonate: f64,
    sulphate: f64,
    salt: f64,
}

impl Dressing {
    pub fn new(mk: Arc<Makeup>) -> Dressing {
        Dressing { mk }
    }

    fn here(&self, v: &Voxels, mx: f64, my: f64, floor: f64, roof: f64) -> Option<Here> {
        let mut best: Option<Here> = None;
        for &(ci, gi) in v.pieces_near(mx, my) {
            let p = &v.caves[ci as usize];
            let g = &p.segs[gi as usize];
            let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
            let l2 = dx * dx + dy * dy;
            let t = if l2 > 0.0 { (((mx - g.a[0]) * dx + (my - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let d = (mx - g.a[0] - t * dx).hypot(my - g.a[1] - t * dy);
            let u = d / (g.w / 2.0).max(0.5);
            let zc = g.a[2] + t * (g.b[2] - g.a[2]);
            if u > 1.9 || zc < floor - 1.0 || zc > roof + g.h {
                continue;
            }
            if best.is_none_or(|b| u < b.u) {
                best = Some(Here { cave: ci as usize, d, u, zc, h: g.h, canyon: g.canyon, hall: gi as usize >= p.standing_from });
            }
        }
        best
    }

    fn gives(&self, mat: Mat, mx: f64, my: f64, z: f64, depth: f64) -> Gives {
        let mut out = Gives::default();
        for &(m, f) in &self.mk.comp(self.mk.comp_at(mat, mx, my, z, depth)).minerals {
            match m {
                Mineral::Phase(Phase::Calcite | Phase::Aragonite | Phase::Dolomite) | Mineral::Salt(Salt::Calcite | Salt::Aragonite | Salt::Dolomite) => out.carbonate += f,
                Mineral::Phase(Phase::Gypsum | Phase::Anhydrite) | Mineral::Salt(Salt::Gypsum | Salt::Anhydrite) => out.sulphate += f,
                Mineral::Phase(Phase::Halite | Phase::Sylvite) | Mineral::Salt(Salt::Halite) => out.salt += f,
                _ => {}
            }
        }
        out
    }

    /// Lay what lies in this column's dry hollows.
    pub fn fill(&self, v: &Voxels, col: &mut Column, mx: f64, my: f64) {
        if col.voids.is_empty() {
            return;
        }
        let mut air: Vec<(f64, f64)> = col.voids.iter().filter(|s| !s.2).map(|s| (s.0, s.1)).collect();
        air.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut merged: Vec<(f64, f64)> = Vec::with_capacity(air.len());
        for (lo, hi) in air {
            match merged.last_mut() {
                Some(l) if lo <= l.1 => l.1 = l.1.max(hi),
                _ => merged.push((lo, hi)),
            }
        }
        for (lo, hi) in merged {
            // a shaft to the sky is left as it is
            if hi > col.ground - 2.5 {
                continue;
            }
            // what already lies on this floor (the stream's sand, the fallen roof)
            let mut floor = lo;
            while let Some(f) = col.fills.iter().find(|f| voxel::is_solid(f.2) && f.0 <= floor + 0.3 && f.1 > floor + 0.01) {
                floor = f.1;
            }
            if hi - floor < 1.2 {
                continue;
            }
            self.dress(v, col, mx, my, floor, hi);
        }
    }

    fn dress(&self, v: &Voxels, col: &mut Column, mx: f64, my: f64, floor: f64, roof: f64) {
        let Some(at) = self.here(v, mx, my, floor, roof) else { return };
        let over = v.mat_in(col, roof + 0.8);
        if !voxel::is_solid(over) || is_deposit(over) {
            return;
        }
        let gives = self.gives(over, mx, my, roof + 0.8, (col.ground - roof - 0.8).max(0.0));
        let cell = v.s.cell((mx / CELL_M) as i32, (my / CELL_M) as i32);
        let (rain, thirst) = (f64::from(cell.rain), f64::from(cell.thirst));
        // judgment: the drip goes with the rain, the evaporites with how much more the air could drink than falls
        let drip = (rain / 900.0).clamp(0.25, 1.0);
        let dry = ((thirst - rain) / 900.0 + 0.45).clamp(0.2, 1.0);
        let sour = v.caves[at.cave].cave.sour;
        // judgment: the world holds two histories of its rock and they often differ (`halls`). Where either calls the
        // roof limestone the water has carbonate to give: the chemistry's share of it, or, where only the geology's
        // record says limestone (it is why the cave is here), a middling one.
        let named = matches!(voxel::mat_rock(over), Some(Rock::Limestone | Rock::Chalk | Rock::Marble));
        let carbonate = if gives.carbonate > 0.12 { (gives.carbonate * 1.6).min(1.0) } else if named { 0.7 } else { 0.0 };
        let gypsum = (gives.sulphate * 6.0).max(if sour { 0.85 } else { 0.0 }).min(1.0) * (0.45 + 0.55 * dry);
        let salt = (gives.salt * 4.0).min(1.0);
        // the longer a passage has stood dry, the more has grown (its canyon is the world's clock for that)
        let age = if at.hall { 1.0 } else { (0.55 + at.canyon / 10.0).min(1.2) };
        let clear = roof - floor;
        // the way a walker takes: nothing tall stands in it, nothing hangs into it
        let lane = !at.hall && at.d < 1.5;
        let in_slot = !at.hall && floor < at.zc - at.h / 2.0 - 0.8;
        let mut top = floor;

        self.breakdown(col, mx, my, &at, floor, roof, over, lane);
        if carbonate > 0.0 {
            if !in_slot {
                top = self.rimstone(v, col, mx, my, &at, floor, roof, drip);
            }
            if top <= floor {
                self.flowstone(col, mx, my, &at, floor, roof, carbonate * drip);
            }
            self.dripstone(col, mx, my, &at, floor.max(top), roof, carbonate * drip * age, lane, FLOWSTONE);
        }
        if salt > 0.0 {
            self.dripstone(col, mx, my, &at, floor, roof, salt * age, lane, HALITE);
            self.garden(col, mx, my, &at, floor, roof, salt, HALITE, 0x5a17);
        }
        if gypsum > 0.0 {
            self.garden(col, mx, my, &at, floor.max(top), roof, gypsum, GYPSUM, 0x6199);
            self.blades(col, mx, my, &at, floor.max(top), roof, gypsum);
        }
        // aragonite frostwork: where the air dries a carbonate roof, and in the sour caves
        let frost = (carbonate * dry).max(if sour { 0.35 } else { 0.0 });
        if frost > 0.15 && clear > 2.4 {
            sites(mx, my, 8.0, 0.4 * frost, 0xa4a9, |q, _, [a, _, _]| {
                let r = 1.5 + 2.0 * a;
                if q < r {
                    let spike = unit(mx.floor() as i64, my.floor() as i64, 0xa4aa);
                    let len = (0.25 + 1.5 * spike.powi(3)) * (1.0 - (q / r).powi(2));
                    col.fills.push((roof - len.min(clear - 2.2), roof + 0.2, ARAGONITE));
                }
            });
        }
    }

    /// The roof that fell out of a dome lies under it, in blocks; a few lie alone along the way.
    #[allow(clippy::too_many_arguments)]
    fn breakdown(&self, col: &mut Column, mx: f64, my: f64, at: &Here, floor: f64, roof: f64, over: Mat, lane: bool) {
        if at.hall {
            return;
        }
        // blocks about 2 m on a side, broken along the joints
        let th = joint_sets((mx / BLOCK_M) as i64, (my / BLOCK_M) as i64)[0];
        let (s, c) = th.sin_cos();
        let (bu, bv) = (((mx * c + my * s) / 2.3).floor() as i64, ((my * c - mx * s) / 2.3).floor() as i64);
        let block = unit(bu, bv, 0xb10c);
        let mut high = 0.0;
        if let Some((k, _, h)) = dome(mx, my) {
            high = (0.36 * h * k * (0.35 + 1.3 * block)).min(4.5);
        } else if block > 0.965 && at.u > 0.35 {
            high = 0.5 + 1.2 * unit(bu, bv, 0xb10d);
        }
        // the way through is trodden flat enough to walk
        if lane {
            high = high.min(if block > 0.6 { 0.6 } else { 0.0 });
        }
        high = high.min(roof - floor - 2.4);
        if high > 0.25 {
            col.fills.push((floor - 0.3, floor + high, over));
        }
    }

    /// Rimstone: dams of calcite across a flowing floor, each holding its own still pool. Returns the top of what it
    /// laid (the floor itself where it laid nothing).
    #[allow(clippy::too_many_arguments)]
    fn rimstone(&self, v: &Voxels, col: &mut Column, mx: f64, my: f64, at: &Here, floor: f64, roof: f64, drip: f64) -> f64 {
        // judgment: pools in about a quarter of the way, 6 m across in a passage and 11 m in a hall
        let size = if at.hall { 11.0 } else { 5.5 };
        let (wx, wy) = (mx + 1.5 * noise(mx / 4.5, my / 4.5, 0x6002), my + 1.5 * noise(mx / 4.5, my / 4.5, 0x6003));
        let (i0, j0) = ((wx / size).floor() as i64, (wy / size).floor() as i64);
        let (mut d1, mut d2, mut seed) = (f64::INFINITY, f64::INFINITY, (0.0, 0.0));
        for j in j0 - 1..=j0 + 1 {
            for i in i0 - 1..=i0 + 1 {
                let c = ((i as f64 + 0.15 + 0.7 * unit(i, j, 0x6004)) * size, (j as f64 + 0.15 + 0.7 * unit(i, j, 0x6005)) * size);
                let d = (wx - c.0).hypot(wy - c.1);
                if d < d1 {
                    (d2, d1, seed) = (d1, d, c);
                } else if d < d2 {
                    d2 = d;
                }
            }
        }
        // a whole pool is there or not by what holds at its own middle, so none is cut off part way
        if noise(seed.0 / 41.0, seed.1 / 41.0, 0x6001) < 0.42 - 0.2 * drip {
            return floor;
        }
        // a pool lies level: its height is the floor at its own middle
        let floor_at = |x: f64, y: f64| v.cave_voids(x, y, col.ground).into_iter().filter(|s| !s.2 && s.0 < roof && s.1 > floor - 1.0).map(|s| s.0).min_by(|a, b| (a - floor).abs().total_cmp(&(b - floor).abs()));
        let Some(base) = floor_at(seed.0, seed.1) else { return floor };
        let level = ((base + 0.55) * 4.0).round() / 4.0;
        // a dam is a step a walker takes: never higher than that over the floor it stands on
        if level <= floor + 0.1 || level - floor > 0.85 || level > roof - 2.2 {
            return floor;
        }
        let (bed, water) = ((level - 0.75).max(floor), level - 0.4);
        // a dam round every pool, and wherever the floor beside falls away: that is where the water laid it
        let hollow = floor_at(mx, my).unwrap_or(floor).min(bed);
        let lip = d2 - d1 < 1.15 || [(1.2, 0.0), (-1.2, 0.0), (0.0, 1.2), (0.0, -1.2)].iter().any(|o| floor_at(mx + o.0, my + o.1).is_none_or(|f| f < hollow - 0.45));
        if lip {
            let rise = 0.14 * noise(mx / 2.2, my / 2.2, 0x6006);
            col.fills.push((floor - 0.3, (level + rise).max(floor + 0.1), FLOWSTONE));
        } else {
            if bed > floor + 0.01 {
                col.fills.push((floor - 0.3, bed, FLOWSTONE));
            }
            if water > bed + 0.05 {
                col.fills.push((bed + 0.001, water, FRESH));
            }
        }
        level
    }

    /// Sheets of flowstone up the foot of a wall in rounded steps, and ribs of it down the wall under a joint.
    #[allow(clippy::too_many_arguments)]
    fn flowstone(&self, col: &mut Column, mx: f64, my: f64, at: &Here, floor: f64, roof: f64, much: f64) {
        if at.u < 0.5 {
            return;
        }
        let patch = noise(mx / 12.0, my / 12.0, 0xf105);
        if patch < 0.35 - 0.5 * much {
            return;
        }
        let rise = (at.u - 0.5) * (2.2 + 2.6 * noise(mx / 3.4, my / 3.4, 0xf106));
        let step = (rise / 0.45).floor() * 0.45;
        if step > 0.2 {
            col.fills.push((floor - 0.3, floor + step.min((roof - floor) * 0.7), FLOWSTONE));
        }
        // organ pipes and curtains: where a joint meets the wall the water runs down it, to the floor where the wall
        // is low, hanging in a fold where it is high
        if at.u > 0.78 && joint_off(mx, my, 7.5) < 1.1 {
            let clear = roof - floor;
            let n = unit(mx.floor() as i64, my.floor() as i64, 0xf107);
            if clear < 8.0 {
                if n < 0.65 * much {
                    col.fills.push((floor - 0.3, roof + 0.3, FLOWSTONE));
                }
            } else if n < much {
                let fold = 1.5 + clear * 0.3 * (0.5 + 0.5 * noise((mx + my) / 2.6, (mx - my) / 9.0, 0xf108));
                col.fills.push((roof - fold, roof + 0.4, FLOWSTONE));
            }
        }
    }

    /// Stalactites in rows along the joints, stalagmites under the ones that drip fastest, columns where they met.
    #[allow(clippy::too_many_arguments)]
    fn dripstone(&self, col: &mut Column, mx: f64, my: f64, at: &Here, floor: f64, roof: f64, much: f64, lane: bool, mat: Mat) {
        let clear = roof - floor;
        if clear < 1.8 {
            return;
        }
        // judgment: a seep every 3.4 m of joint, more rarely off it; most are small
        let mut lay = |q: f64, c: (f64, f64), n: [f64; 3], big: f64| {
            let on_joint = joint_off(c.0, c.1, 9.0) < 1.4;
            if n[2] > much * if on_joint { 1.0 } else { 0.18 } {
                return;
            }
            let size = n[0].powf(2.0);
            let r = (0.6 + 1.1 * size) * big;
            let len = (0.7 + 4.5 * size) * big;
            // the hanging one
            if q < r {
                let mut t = len * (1.0 - q / r).powf(1.3) + 0.35;
                t = if lane { t.min(clear - 2.3) } else { t.min(clear * 0.92) };
                if t > 0.15 {
                    col.fills.push((roof - t, roof + 0.4, mat));
                }
            }
            if lane || (n[1] < 0.35) {
                return;
            }
            let high = (len * (0.4 + 0.8 * n[1])).min(clear * 0.8);
            let rg = r * 1.35;
            if q < rg {
                // knobbed and fluted: the splash builds it unevenly
                let flute = 1.0 + 0.22 * noise(mx * 0.9, my * 0.9, 0xd21b);
                let s = high * (1.0 - (q / rg).powf(1.4)).max(0.0).powf(1.5) * flute + 0.25;
                col.fills.push((floor - 0.3, floor + s.min(clear - 0.3), mat));
            }
            // they met: a column, waisted, flaring into floor and roof (only where it is thick enough to have stood)
            if len + high > clear * 0.95 && r > clear / 11.0 {
                if q < r * 0.55 {
                    col.fills.push((floor - 0.3, roof + 0.4, mat));
                } else if q < r * 1.25 {
                    let flare = (1.0 - (q - r * 0.55) / (r * 0.7)).powi(2) * clear * 0.42;
                    col.fills.push((floor - 0.3, floor + flare, mat));
                    col.fills.push((roof - flare, roof + 0.4, mat));
                }
            }
        };
        sites(mx, my, 3.4, 0.85, 0xd21a ^ u32::from(mat), |q, c, n| lay(q, c, n, 1.0));
        // the old giants, where there is room for them
        if clear > 7.0 {
            let big = (clear / 9.0).min(2.6);
            sites(mx, my, 17.0, 0.55, 0x61a7 ^ u32::from(mat), |q, c, n| lay(q, c, [n[0].max(0.45), n[1], n[2] * 0.6], big));
        }
        let _ = at;
    }

    /// A garden of needles standing from the floor and hanging from the roof, off to the sides.
    #[allow(clippy::too_many_arguments)]
    fn garden(&self, col: &mut Column, mx: f64, my: f64, at: &Here, floor: f64, roof: f64, much: f64, mat: Mat, salt: u32) {
        let clear = roof - floor;
        if !at.hall && at.d < 1.8 {
            return;
        }
        // judgment: a cluster in about one 9 m square in three, needles to 2.5 m (5 m in a hall)
        let tall = if at.hall { 4.5 } else { 2.4 };
        sites(mx, my, 9.0, 0.42 * much, salt, |q, _, [a, b, _]| {
            let r = 1.8 + 2.4 * a;
            if q >= r {
                return;
            }
            let spike = unit(mx.floor() as i64, my.floor() as i64, salt ^ 0x77);
            let h = (0.25 + tall * spike.powi(3)) * (1.0 - (q / r).powi(2));
            if b < 0.65 {
                col.fills.push((floor - 0.3, floor + h.min(clear * 0.5), mat));
            } else if clear > 3.0 {
                col.fills.push((roof - h.min(clear - 2.4), roof + 0.3, mat));
            }
        });
    }

    /// Great blades of selenite, in sprays, where the sulphate water stood and cooled slowly (judgment: as at Naica,
    /// whose water had oxygen; this world's has none, and its sulphate is the rock's and the brines').
    #[allow(clippy::too_many_arguments)]
    fn blades(&self, col: &mut Column, mx: f64, my: f64, at: &Here, floor: f64, roof: f64, much: f64) {
        let clear = roof - floor;
        if clear < 3.5 || (!at.hall && at.d < 2.2) {
            return;
        }
        let (cell, big) = if at.hall { (21.0, 1.0) } else { (16.0, 0.45) };
        sites(mx, my, cell, 0.5 * much, 0xb1ad, |_, c, [a, b, _]| {
            for k in 0..5i64 {
                let n = unit(c.0 as i64 + k, c.1 as i64, 0xb1ae);
                let th = std::f64::consts::TAU * (k as f64 / 5.0 + 0.16 * n + a);
                let len = (3.5 + 6.0 * unit(c.0 as i64, c.1 as i64 + k, 0xb1af)) * big;
                let (s, co) = th.sin_cos();
                let (rx, ry) = (mx - c.0, my - c.1);
                let along = rx * co + ry * s;
                if along < -0.5 || along > len || (ry * co - rx * s).abs() > 0.75 {
                    continue;
                }
                // a blade leaning out of the cluster: its under side lifts off the floor as it goes, its point is high
                let f = (along / len).clamp(0.0, 1.0);
                let lean = len * (0.7 + 0.5 * b) * (0.5 + 0.7 * n);
                let hi = (lean * f + 1.6 * big).min(clear * 0.8);
                let lo = (lean * f - 1.8 * big * (1.0 - f) - 0.4).max(-0.3).min(hi - 0.5);
                col.fills.push((floor + lo, floor + hi, GYPSUM));
            }
        });
    }
}

/// How far a point is from the nearest line of the first joint set, drawn `every` metres, m.
fn joint_off(x: f64, y: f64, every: f64) -> f64 {
    let (s, c) = joint_sets((x / BLOCK_M) as i64, (y / BLOCK_M) as i64)[0].sin_cos();
    let off = y * c - x * s + 1.8 * noise(x / 19.0, y / 19.0, 0x101f);
    (off - (off / every).round() * every).abs()
}

/// A deposit's colour at a point, linear: its mineral, banded by what else the water carried when it laid each layer
/// (judgment: iron out of the basalts reddens calcite, copper greens aragonite).
pub fn tint(m: Mat, x: f64, y: f64, z: f64) -> [f32; 3] {
    let mix = |a: [f64; 3], b: [f64; 3], t: f64| -> [f64; 3] { std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t.clamp(0.0, 1.0)) };
    let band = (z * 1.35 + 4.0 * noise(x / 7.0, y / 7.0, 0x7147) + 1.6 * noise(z / 1.9, (x + y) / 13.0, 0x714a)).sin() * 0.5 + 0.5;
    let patch = noise(x / 23.0, y / 23.0, 0x7148);
    let c = match m {
        FLOWSTONE => {
            let c = mix([0.50, 0.44, 0.31], [0.40, 0.21, 0.07], 0.25 + 0.5 * band * (0.5 + 0.9 * patch) + 0.3 * patch);
            mix(c, [0.26, 0.07, 0.035], (noise(x / 9.0, y / 9.0, 0x7149) - 0.4) * 2.5 * (0.4 + 0.6 * band))
        }
        ARAGONITE => mix([0.58, 0.55, 0.49], [0.33, 0.47, 0.48], (patch - 0.3) * 2.0),
        GYPSUM => mix([0.46, 0.50, 0.56], [0.52, 0.40, 0.22], (patch - 0.1) * 1.4 + 0.25 * band),
        _ => mix([0.60, 0.55, 0.53], [0.52, 0.25, 0.19], (patch + 0.3) * band * 1.6),
    };
    c.map(|v| v as f32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_wander_keeps_what_joined_joined_and_never_folds() {
        for k in 0..4000 {
            let (x, y) = (f64::from(k) * 37.7 + 11.0, f64::from(k % 97) * 211.3);
            let (a, b) = (shift(x, y), shift(x + 1.0, y));
            let (c, d) = (shift(x, y + 1.0), shift(x, y));
            // a metre of plan stays within a metre of itself: no passage doubles back through itself
            assert!((b.0 - a.0).hypot(b.1 - a.1) < 1.0 && (c.0 - d.0).hypot(c.1 - d.1) < 1.0, "folds at {x},{y}");
        }
    }

    #[test]
    fn a_keyhole_is_wide_enough_to_walk_and_no_deeper_than_its_canyon() {
        let g = Seg { a: [0.0, 0.0, -100.0], b: [600.0, 0.0, -100.0], w: 9.0, h: 6.0, canyon: 7.0, arch: 0.0, table: f64::NEG_INFINITY };
        let mut deepest = 0.0f64;
        for x in 0..600 {
            let slot = (-12..=12).filter(|y| span(&g, f64::from(x) + 0.5, f64::from(*y) + 0.5).is_some_and(|s| s.0 < -103.5)).count();
            assert!(slot <= 6);
            for y in -12..=12 {
                if let Some((lo, hi)) = span(&g, f64::from(x) + 0.5, f64::from(y) + 0.5) {
                    assert!(hi > lo);
                    deepest = deepest.min(lo + 100.0);
                }
            }
        }
        assert!(deepest < -5.0 && deepest > -11.0, "{deepest}");
    }
}
