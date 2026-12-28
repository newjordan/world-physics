//! The world the grain store is generated from: a function of position, true at any resolution.
//!
//! A `Ground` answers a point with its material and composition. It is the world's own function (`Voxels::column` +
//! `mat_in` + `Makeup::comp_in` for the realm; `Planet::mat_at` + `Makeup::at_planet` for the globe), so a cell
//! sampled at 1/4 m shows what the world is at 1/4 m: cave walls, bed boundaries, the ground, not an interpolation of
//! a 4 m voxel.

use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use super::super::geology::{H, W};
use super::super::makeup::{wet_of_column, CompId, Makeup};
use super::super::voxel::{self, Column, Mat, Voxels, AIR, CORE, INNER_CORE, LOWER_MANTLE, TRANSITION};
use super::super::voxel_planet::Planet;
use super::cell::{Domain, UNITS_PER_M};
use super::content::VOID;

pub trait Ground: Sync {
    /// The compositions (densities, minerals, elements) the cells' `CompId`s name.
    fn makeup(&self) -> &Makeup;
    /// The box that holds matter; nothing outside it is counted.
    fn domain(&self) -> Domain;
    /// The level of the cells the store is rooted at: they cover the domain.
    fn top_level(&self) -> i8;
    /// A number that names this world (its seed): saved edits carry it so they are not replayed over another.
    fn world_id(&self) -> u64;
    /// What is at a point of the frame (metres).
    fn sample(&self, p: [f64; 3]) -> (Mat, CompId);
    /// What is at the points `(x, y, z)` for each `z`: a column, so a world with a costly column can share it.
    fn sample_column(&self, x: f64, y: f64, zs: &[f64], out: &mut Vec<(Mat, CompId)>) {
        for &z in zs {
            out.push(self.sample([x, y, z]));
        }
    }
    /// Whether a whole box (metres, `[lo, hi)`) is known to be one thing without sampling it.
    fn uniform_hint(&self, _lo: [f64; 3], _hi: [f64; 3]) -> Option<(Mat, CompId)> {
        None
    }
    /// The vertical line at `(x, y)` over `[z0, z1]` as pieces `(from, to, mat, comp)`, contiguous: cut at the heights
    /// where this world's content changes along it (the ground, the water's top, a cave's roof and floor), and at
    /// `splits` even steps besides, each piece sampled at its middle. A coarse cell's mixture is made from these, so
    /// the ground a probe column crosses is exact in it. The default cuts only at the even steps.
    fn column_pieces(&self, x: f64, y: f64, z0: f64, z1: f64, splits: usize, out: &mut Vec<(f64, f64, Mat, CompId)>) {
        let n = splits.max(1);
        let zs: Vec<f64> = (0..n).map(|i| z0 + (z1 - z0) * (i as f64 + 0.5) / n as f64).collect();
        let mut res = Vec::with_capacity(n);
        self.sample_column(x, y, &zs, &mut res);
        for (i, (m, k)) in res.into_iter().enumerate() {
            out.push((z0 + (z1 - z0) * i as f64 / n as f64, z0 + (z1 - z0) * (i as f64 + 1.0) / n as f64, m, k));
        }
    }
    /// Whether a box may hold structure that a sparse sample would not show (the ground's surface, a cave's wall, a
    /// vein): a cell there is not taken for uniform because its samples came out alike, and keeps splitting down to
    /// the level asked for.
    fn hidden_detail(&self, _lo: [f64; 3], _hi: [f64; 3]) -> bool {
        false
    }
}

// ───────────────────────── the realm ─────────────────────────

/// The realm (`voxel`): 240 x 176 km, from its floor (-6000 m) to the highest ground.
pub struct RealmGround {
    pub v: Arc<Voxels>,
    pub mk: Arc<Makeup>,
    dom: Domain,
    /// Every cave piece (its two ends, the radius inside which it is all void and the radius outside which it is none)
    /// and every mouth's shaft (a box), binned on a `CAVE_BIN_M` grid.
    pieces: Vec<Piece>,
    shafts: Vec<([f64; 3], [f64; 3])>,
    bins: HashMap<(i32, i32), Vec<u32>>,
    shaft_bins: HashMap<(i32, i32), Vec<u32>>,
    /// The columns made lately, shared between threads: (x, y) -> the ground's top and, once asked, the deep column.
    cols: Vec<Mutex<HashMap<(u64, u64), Arc<ColEntry>>>>,
    /// How many columns were made (the ground's top, the deep column): the world's own cost.
    made_top: AtomicUsize,
    made_deep: AtomicUsize,
}

/// One piece of a cave (or its canyon): its two ends, the radius inside which it is all void, the radius outside which it
/// is none, and (a tube) its cross-section's half axes, horizontal and vertical.
#[derive(Clone, Copy)]
struct Piece {
    a: [f64; 3],
    b: [f64; 3],
    r_in: f64,
    r_out: f64,
    ellipse: Option<(f64, f64)>,
}

impl Piece {
    /// The distance from a point to the line's piece, and the point's place in the tube's cross-section: how many
    /// half axes out it is (1 on the wall).
    fn at(&self, p: [f64; 3]) -> (f64, f64) {
        let d: [f64; 3] = std::array::from_fn(|k| self.b[k] - self.a[k]);
        let l2: f64 = d.iter().map(|x| x * x).sum();
        let t = if l2 > 0.0 { ((0..3).map(|k| (p[k] - self.a[k]) * d[k]).sum::<f64>() / l2).clamp(0.0, 1.0) } else { 0.0 };
        let q: [f64; 3] = std::array::from_fn(|k| p[k] - self.a[k] - t * d[k]);
        let dist = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
        let rho = match self.ellipse {
            Some((sw, sh)) => ((q[0] * q[0] + q[1] * q[1]) / (sw * sw) + q[2] * q[2] / (sh * sh)).sqrt(),
            None => f64::NAN,
        };
        (dist, rho)
    }
}

struct ColEntry {
    top: Column,
    deep: OnceLock<Column>,
}

const COL_SHARDS: usize = 64;
const COL_SHARD_MAX: usize = 2048;

/// The cave pieces' bin, m.
pub const CAVE_BIN_M: f64 = 256.0;

/// judgment: how far the ground may lie out of the range of its heights at nine points over a box, as a share of the
/// box's width.
pub const SURFACE_SLACK: f64 = 0.1;

/// judgment: on the fine ground the relief can stand over the cells' heights; the domain's top is the highest cell
/// height (or lake level) plus this, m. Ground over it would be cut off, not counted.
pub const FINE_TOP_MARGIN_M: f64 = 400.0;

impl RealmGround {
    pub fn new(v: Arc<Voxels>, mk: Arc<Makeup>) -> RealmGround {
        let (mw, mh) = (f64::from(W) * voxel::CELL_M, f64::from(H) * voxel::CELL_M);
        let mut top = 0.0f64;
        for y in 0..H {
            for x in 0..W {
                let c = v.s.cell(x, y);
                top = top.max(f64::from(c.height)).max(f64::from(c.level));
            }
        }
        if v.fine.is_none() {
            top = top.max(v.top_bound(0.0, 0.0, mw, mh));
        } else {
            top += FINE_TOP_MARGIN_M;
        }
        let ztop = ((top + 16.0) / 16.0).ceil() * 16.0;
        let dom = Domain::of_metres([0.0, 0.0, v.spec.z_floor_m], [mw, mh, ztop]);
        // the caves: each piece's tube and canyon, and each mouth's shaft up to the ground
        let mut pieces = Vec::new();
        let mut shafts = Vec::new();
        let (mut bins, mut shaft_bins): (HashMap<(i32, i32), Vec<u32>>, HashMap<(i32, i32), Vec<u32>>) = (HashMap::new(), HashMap::new());
        let b_ = |m: f64| (m / CAVE_BIN_M).floor() as i32;
        let b = b_;
        for p in &v.caves {
            for g in &p.segs {
                // the tube: a point within the smaller half axis of the line is in it; past the larger it is not. A dry
                // cave's canyon, a slot under the floor (the parabola's depth, `cw` wide each side), is a second piece
                // along the line shifted down.
                let mut add = |a: [f64; 3], b: [f64; 3], r_in: f64, r_out: f64, ellipse: Option<(f64, f64)>| {
                    let i = pieces.len() as u32;
                    for by in b_(a[1].min(b[1]) - r_out)..=b_(a[1].max(b[1]) + r_out) {
                        for bx in b_(a[0].min(b[0]) - r_out)..=b_(a[0].max(b[0]) + r_out) {
                            bins.entry((bx, by)).or_default().push(i);
                        }
                    }
                    pieces.push(Piece { a, b, r_in: r_in.max(0.0), r_out, ellipse });
                };
                add(g.a, g.b, g.w.min(g.h) / 2.0 - 0.5, g.w.max(g.h) / 2.0 + 0.5, Some((g.w / 2.0, g.h / 2.0)));
                if g.canyon > 0.0 {
                    let cw = voxel::CANYON_SHARE * g.w / 2.0;
                    let drop = g.h / 2.0 + g.canyon / 2.0;
                    add([g.a[0], g.a[1], g.a[2] - drop], [g.b[0], g.b[1], g.b[2] - drop], cw.min(g.canyon / 2.0) - 0.5, cw.max(g.canyon / 2.0) + 0.5, None);
                }
            }
            if p.cave.mouth && !p.cave.flooded {
                let (cx, cy) = ((f64::from(p.cave.at.0) + 0.5) * voxel::CELL_M, (f64::from(p.cave.at.1) + 0.5) * voxel::CELL_M);
                let r = p.width.min(20.0) / 2.0 + 1.0;
                let i = shafts.len() as u32;
                for by in b(cy - r)..=b(cy + r) {
                    for bx in b(cx - r)..=b(cx + r) {
                        shaft_bins.entry((bx, by)).or_default().push(i);
                    }
                }
                shafts.push(([cx - r, cy - r, (p.top_m + p.bot_m) / 2.0], [cx + r, cy + r, ztop]));
            }
        }
        let cols = (0..COL_SHARDS).map(|_| Mutex::new(HashMap::new())).collect();
        RealmGround { v, mk, dom, pieces, shafts, bins, shaft_bins, cols, made_top: AtomicUsize::new(0), made_deep: AtomicUsize::new(0) }
    }

    /// The columns made so far: (the ground's tops, the deep columns).
    pub fn columns_made(&self) -> (usize, usize) {
        (self.made_top.load(Ordering::Relaxed), self.made_deep.load(Ordering::Relaxed))
    }

    /// The column at a point, made once and shared (the cells stacked in a column ask for the same one).
    fn col(&self, x: f64, y: f64) -> Arc<ColEntry> {
        let key = (x.to_bits(), y.to_bits());
        let shard = ((key.0.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ key.1.wrapping_mul(0xC2B2_AE3D_27D4_EB4F)) >> 20) as usize % COL_SHARDS;
        if let Some(e) = self.cols[shard].lock().expect("column cache").get(&key) {
            return e.clone();
        }
        self.made_top.fetch_add(1, Ordering::Relaxed);
        let e = Arc::new(ColEntry { top: self.v.column(x, y, false), deep: OnceLock::new() });
        let mut m = self.cols[shard].lock().expect("column cache");
        if m.len() >= COL_SHARD_MAX {
            m.clear();
        }
        m.insert(key, e.clone());
        e
    }

    fn deep<'a>(&self, e: &'a ColEntry, x: f64, y: f64) -> &'a Column {
        e.deep.get_or_init(|| {
            self.made_deep.fetch_add(1, Ordering::Relaxed);
            self.v.column(x, y, true)
        })
    }
}

impl Ground for RealmGround {
    fn makeup(&self) -> &Makeup {
        &self.mk
    }

    fn domain(&self) -> Domain {
        self.dom
    }

    fn top_level(&self) -> i8 {
        18
    }

    fn world_id(&self) -> u64 {
        u64::from(self.v.s.seed) << 32 | u64::from(self.v.s.roll)
    }

    fn sample(&self, p: [f64; 3]) -> (Mat, CompId) {
        let mut out = Vec::with_capacity(1);
        self.sample_column(p[0], p[1], &[p[2]], &mut out);
        out[0]
    }

    fn sample_column(&self, x: f64, y: f64, zs: &[f64], out: &mut Vec<(Mat, CompId)>) {
        // the ground and the water over it first (cheap): above both it is air, whatever lies under
        let e = self.col(x, y);
        let ceil = e.top.ground.max(e.top.water_top);
        for &z in zs {
            if z > ceil {
                out.push((AIR, self.mk.fixed(AIR)));
                continue;
            }
            let col = self.deep(&e, x, y);
            let mat = self.v.mat_in(col, z);
            // the water that stands over the column fills the rock's pores under it, as `Makeup::at_voxel` has it
            out.push((mat, self.mk.comp_in(mat, x, y, z, col.ground - z, wet_of_column(col))));
        }
    }

    fn column_pieces(&self, x: f64, y: f64, z0: f64, z1: f64, splits: usize, out: &mut Vec<(f64, f64, Mat, CompId)>) {
        let v = &*self.v;
        let e = self.col(x, y);
        let ceil = e.top.ground.max(e.top.water_top);
        let mut bs: Vec<f64> = Vec::new();
        let cut = |b: f64, bs: &mut Vec<f64>| {
            if b > z0 && b < z1 {
                bs.push(b);
            }
        };
        cut(e.top.ground, &mut bs);
        if e.top.water_top.is_finite() {
            cut(e.top.water_top, &mut bs);
        }
        if z0 < ceil {
            let col = self.deep(&e, x, y);
            cut(col.ground - col.sand, &mut bs);
            cut(col.ground - col.sand - col.soil, &mut bs);
            let (surf, _) = v.ground_and_sand(x, y);
            for (lo, hi, _) in v.cave_voids(x, y, surf) {
                cut(lo, &mut bs);
                cut(hi, &mut bs);
            }
        }
        for i in 1..splits.max(1) {
            cut(z0 + (z1 - z0) * i as f64 / splits as f64, &mut bs);
        }
        bs.sort_by(|a, b| a.total_cmp(b));
        bs.push(z1);
        let mut a = z0;
        for b in bs {
            if b - a < 1.0 / UNITS_PER_M * 0.5 {
                continue;
            }
            let mid = (a + b) / 2.0;
            let (mat, comp) = if mid > ceil {
                (AIR, self.mk.fixed(AIR))
            } else {
                let col = self.deep(&e, x, y);
                let mat = v.mat_in(col, mid);
                (mat, self.mk.comp_in(mat, x, y, mid, col.ground - mid, wet_of_column(col)))
            };
            out.push((a, b, mat, comp));
            a = b;
        }
    }

    fn hidden_detail(&self, lo: [f64; 3], hi: [f64; 3]) -> bool {
        // the ground's (and the water's) surface: its height on a 3 x 3 grid over the box, with slack for what lies between
        let (mut gmin, mut gmax) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in 0..3 {
            for i in 0..3 {
                let e = self.col(lo[0] + (hi[0] - lo[0]) * f64::from(i) / 2.0, lo[1] + (hi[1] - lo[1]) * f64::from(j) / 2.0);
                let s = e.top.ground.max(e.top.water_top);
                gmin = gmin.min(s);
                gmax = gmax.max(s);
            }
        }
        let slack = SURFACE_SLACK * (hi[0] - lo[0]).max(hi[1] - lo[1]) + 0.5;
        if hi[2] > gmin - slack && lo[2] < gmax + slack {
            return true;
        }
        // a cave's wall: the box is neither wholly inside a tube nor wholly clear of it
        let c = [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0, (lo[2] + hi[2]) / 2.0];
        let hd = (0..3).map(|k| ((hi[k] - lo[k]) / 2.0).powi(2)).sum::<f64>().sqrt();
        let b = |m: f64| (m / CAVE_BIN_M).floor() as i32;
        for by in b(lo[1])..=b(hi[1]) {
            for bx in b(lo[0])..=b(hi[0]) {
                if let Some(v) = self.bins.get(&(bx, by)) {
                    for &i in v {
                        let pc = &self.pieces[i as usize];
                        let (dist, _) = pc.at(c);
                        if dist - hd >= pc.r_out || dist + hd <= pc.r_in {
                            continue;
                        }
                        // a box small against the tube: its corners and middle say whether the wall passes through it
                        match pc.ellipse {
                            Some((sw, sh)) if hd < 0.5 * sw.min(sh) => {
                                let (mut lo_r, mut hi_r) = (f64::INFINITY, f64::NEG_INFINITY);
                                for k in 0..9u32 {
                                    let p = if k == 8 { c } else { [if k & 1 == 0 { lo[0] } else { hi[0] }, if k & 2 == 0 { lo[1] } else { hi[1] }, if k & 4 == 0 { lo[2] } else { hi[2] }] };
                                    let (_, rho) = pc.at(p);
                                    lo_r = lo_r.min(rho);
                                    hi_r = hi_r.max(rho);
                                }
                                if lo_r < 1.0 && hi_r > 1.0 {
                                    return true;
                                }
                            }
                            _ => return true,
                        }
                    }
                }
                if let Some(v) = self.shaft_bins.get(&(bx, by)) {
                    for &i in v {
                        let (bl, bh) = &self.shafts[i as usize];
                        if (0..3).all(|k| bh[k] > lo[k] && bl[k] < hi[k]) {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    fn uniform_hint(&self, lo: [f64; 3], hi: [f64; 3]) -> Option<(Mat, CompId)> {
        // the bound over the highest ground is the voxels' own (`Voxels::chunk` skips on it); on the fine ground it
        // would load tiles, so there only the domain's top (everything above it is outside) is used
        if self.v.fine.is_none() && lo[2] > self.v.top_bound(lo[0], lo[1], hi[0], hi[1]) + 1.0 {
            return Some((AIR, self.mk.fixed(AIR)));
        }
        None
    }
}

// ───────────────────────── the planet ─────────────────────────

/// The whole planet (`voxel_planet`): the realm set into the globe, the deep under.
pub struct PlanetGround {
    pub p: Arc<Planet>,
    pub mk: Arc<Makeup>,
    dom: Domain,
}

/// judgment: the air stands to this height over the sea's sphere, m (12 km: `Planet::half_extent`'s margin over the
/// highest ground); beyond it is vacuum (`VOID`, no mass).
pub const ATMOSPHERE_M: f64 = 12_000.0;
/// The domain is the cube `[-2^23, 2^23]` m, which holds worlds up to 8388 km less the air.
pub const PLANET_HALF_M: f64 = 8_388_608.0;

impl PlanetGround {
    pub fn new(p: Arc<Planet>, mk: Arc<Makeup>) -> PlanetGround {
        assert!(p.radius_m + ATMOSPHERE_M <= PLANET_HALF_M, "the planet and its air fit the root cube");
        let dom = Domain::of_metres([-PLANET_HALF_M; 3], [PLANET_HALF_M; 3]);
        PlanetGround { p, mk, dom }
    }
}

fn near_far(lo: [f64; 3], hi: [f64; 3]) -> (f64, f64) {
    let (mut n, mut f) = (0.0f64, 0.0f64);
    for k in 0..3 {
        let nn = if lo[k] > 0.0 {
            lo[k]
        } else if hi[k] < 0.0 {
            -hi[k]
        } else {
            0.0
        };
        let ff = lo[k].abs().max(hi[k].abs());
        n += nn * nn;
        f += ff * ff;
    }
    (n.sqrt(), f.sqrt())
}

impl Ground for PlanetGround {
    fn makeup(&self) -> &Makeup {
        &self.mk
    }

    fn domain(&self) -> Domain {
        self.dom
    }

    fn top_level(&self) -> i8 {
        23
    }

    fn world_id(&self) -> u64 {
        (u64::from(self.p.realm.s.seed) << 32 | u64::from(self.p.realm.s.roll)) ^ 0x504c_414e
    }

    fn sample(&self, pos: [f64; 3]) -> (Mat, CompId) {
        let r = (pos[0] * pos[0] + pos[1] * pos[1] + pos[2] * pos[2]).sqrt();
        if r > self.p.radius_m + ATMOSPHERE_M {
            return (AIR, VOID);
        }
        (self.p.mat_at(pos), self.mk.at_planet(&self.p, pos))
    }

    fn uniform_hint(&self, lo: [f64; 3], hi: [f64; 3]) -> Option<(Mat, CompId)> {
        let (near, far) = near_far(lo, hi);
        let p = &self.p;
        if near > p.radius_m + ATMOSPHERE_M {
            return Some((AIR, VOID));
        }
        if far < p.inner_core_m {
            return Some((INNER_CORE, self.mk.fixed(INNER_CORE)));
        }
        if near >= p.inner_core_m && far < p.core_m {
            return Some((CORE, self.mk.fixed(CORE)));
        }
        if near >= p.core_m && far < p.radius_m - p.d670_m {
            return Some((LOWER_MANTLE, self.mk.fixed(LOWER_MANTLE)));
        }
        if near >= p.radius_m - p.d670_m && far < p.radius_m - p.d400_m {
            return Some((TRANSITION, self.mk.fixed(TRANSITION)));
        }
        None
    }
}
