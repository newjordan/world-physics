//! CANYONS: the cross-sections of the big rivers' valleys, laid over the fine ground.
//!
//! The fine ground cuts every valley side to one angle (`fine::S_CRIT`, tan 32 deg) whatever the rock is, and its 16 m
//! nodes cannot hold a cliff. Rock does not behave so: a strong bed stands as a cliff, a weak one lies back as a slope,
//! and where weak lies on strong the weak is stripped back and leaves a bench. So along a river that is big enough, in
//! ground that already stands high enough over it, the valley's side is stood up again bed by bed:
//!
//!  * the FLOOR is the river's own water line (the fine ground's channel nodes: their heights are the world's uplift and
//!    discharge at work, and nothing here deepens them);
//!  * the RIM is the ground's own ridges beside the river (a high envelope of the fine ground), so no wall is higher than
//!    the relief the world made;
//!  * between them the wall's SETBACK is summed up the beds: each metre of rise costs `cot` of the angle its rock holds;
//!  * every side channel of the fine ground keeps its own bed and gets walls from it (side canyons; slots in limestone);
//!  * the filled ground is stripped to the top of a hard bed (flat mesas);
//!  * TALUS at the foot, FALLEN BLOCKS on it, TOWERS capped by a hard bed left inside, and here and there a BREAK, a ramp
//!    of fallen rock a body can climb to the rim.
//!
//! The water, the river's course and the 16 m cache are not touched.

use std::collections::HashMap;
use std::sync::{Arc, RwLock};

use super::fine;
use super::geology::{Rock, Water, H, W};
use super::voxel::{mat_rock, Mat, Voxels};

/// The rim's grid runs this many 64 m steps past its square, so two squares judge a river between them alike.
const PAD: usize = 9;
/// The index is made in squares of this side, and its segments binned, m.
const BLOCK_M: f64 = 2048.0;
const BIN_M: f64 = 64.0;
/// judgment: the walls are stood within this of the river, fading out over the last 200 m.
const REACH_M: f64 = 520.0;
const SIDE_REACH_M: f64 = 190.0;
const SLOT_REACH_M: f64 = 90.0;
/// judgment: a river cuts a canyon from this discharge, m3/s, and a side channel from this drained area, m2.
pub const Q_MAIN: f64 = 6.0;
const A_SIDE: f64 = 260_000.0;
/// judgment: the walls come in where the ridges stand this far over the water, and are whole from the second, m.
const RELIEF_MIN: f64 = 35.0;
const RELIEF_FULL: f64 = 90.0;
/// judgment: talus lies at 35 degrees.
const TALUS: f64 = 0.70;
/// judgment: the beds dip 0.8 degrees to the south-east, so a ledge climbs as it is walked.
const DIP: (f64, f64) = (0.012, 0.008);
/// The strata's table: its step, and the squares it is made on, m.
const DU: f64 = 2.0;
const PROF_M: f64 = 512.0;

fn hash(a: i64, b: i64, s: u64) -> f64 {
    let mut h = (a as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (b as u64).wrapping_mul(0xc2b2_ae3d_27d4_eb4f) ^ s.wrapping_mul(0x1656_67b1_9e37_79f9);
    h ^= h >> 29;
    h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h ^= h >> 32;
    (h >> 11) as f64 / (1u64 << 53) as f64
}

fn noise(x: f64, y: f64, s: u64) -> f64 {
    let (i, j) = (x.floor(), y.floor());
    let (tx, ty) = (x - i, y - j);
    let (u, v) = (tx * tx * (3.0 - 2.0 * tx), ty * ty * (3.0 - 2.0 * ty));
    let (i, j) = (i as i64, j as i64);
    let a = hash(i, j, s) * (1.0 - u) + hash(i + 1, j, s) * u;
    let b = hash(i, j + 1, s) * (1.0 - u) + hash(i + 1, j + 1, s) * u;
    a * (1.0 - v) + b * v
}

fn smooth(a: f64, b: f64, x: f64) -> f64 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// How far the beds have dipped at a point, m.
fn dip(x: f64, y: f64) -> f64 {
    -(DIP.0 * (x % 40_000.0 - 20_000.0).abs() + DIP.1 * (y % 40_000.0 - 20_000.0).abs()) + 24.0 * noise(x / 1400.0, y / 1400.0, 41)
}

/// The member of the beds at a stratigraphic height: whether it is a hard one, its bottom and top, and whether it is one
/// of the great massive ones. judgment: members of 9 to 27 m, six in ten hard; one slice in seven is a massive hard
/// bed of 54 m.
pub fn member(u: f64) -> (bool, f64, f64, bool) {
    const BIG: f64 = 126.0;
    let big = (u / BIG).floor();
    let at = big * BIG + 18.0 + 40.0 * hash(big as i64, 0, 7);
    if u >= at && u < at + 54.0 {
        return (true, at, at + 54.0, true);
    }
    const T: f64 = 18.0;
    let edge = |k: f64| k * T + 9.0 * (hash(k as i64, 1, 8) - 0.5);
    let mut k = (u / T).floor();
    if u < edge(k) {
        k -= 1.0;
    } else if u >= edge(k + 1.0) {
        k += 1.0;
    }
    let (mut lo, mut hi) = (edge(k), edge(k + 1.0));
    if u < at {
        hi = hi.min(at);
    } else {
        lo = lo.max(at + 54.0);
    }
    (hash(k as i64, 2, 9) < 0.64, lo, hi, false)
}

/// The colour of a bed on a face of layered rock, as a multiplier of the rock's own: each member has its own grain and
/// share of iron. The air holds no oxygen, so the iron stays ferrous: its beds go grey-green or dark, never rust red.
/// judgment: tones within 0.72 to 1.18, thin partings every few metres; crystalline rock shows a third of it.
pub fn banded(albedo: [f32; 3], mat: Mat, x: f64, y: f64, z: f64) -> [f32; 3] {
    let Some(rock) = mat_rock(mat) else { return albedo };
    let u = z - dip(x, y) + 1.2 * noise(x / 19.0, y / 19.0, 60);
    let (hard, lo, _, big) = member(u);
    let k = lo.floor() as i64;
    let tone = if big { 1.08 + 0.12 * hash(k, 3, 61) } else if hard { 0.9 + 0.3 * hash(k, 3, 61) } else { 0.62 + 0.2 * hash(k, 3, 61) };
    let thin = hash((u / 3.0).floor() as i64, 4, 62);
    let tone = tone * (0.9 + 0.2 * thin);
    let hue = hash(k, 5, 63);
    let tint: [f64; 3] = if hue < 0.28 {
        [0.9, 1.02, 0.94] // ferrous green-grey
    } else if hue < 0.52 {
        [1.1, 1.01, 0.87] // buff
    } else if hue < 0.68 {
        [0.92, 0.95, 1.06] // slate blue
    } else {
        [1.0, 1.0, 1.0]
    };
    let share = match rock {
        Rock::Sandstone | Rock::Shale | Rock::Limestone | Rock::Chalk | Rock::Tuff | Rock::Ironstone | Rock::Slate | Rock::Marble => 1.0,
        Rock::Basalt | Rock::Breccia | Rock::Schist | Rock::Seafloor => 0.6,
        _ => 0.33,
    };
    std::array::from_fn(|c| (f64::from(albedo[c]) * (1.0 + (tone * tint[c] - 1.0) * share)) as f32)
}

/// The angle a rock's face stands at, degrees: (in a hard member, in a soft one). judgment, ordered by the strengths of
/// `mechanics` (quartz and feldspar rock 250 MPa and up, limestone 140, clay rock 35, salt 11).
fn angles(r: Rock) -> (f64, f64) {
    match r {
        Rock::Granite | Rock::Gneiss | Rock::Quartzite | Rock::Marble => (84.0, 66.0),
        Rock::Basalt | Rock::Limestone | Rock::Ironstone => (84.0, 47.0),
        Rock::Sandstone => (82.0, 42.0),
        Rock::Schist | Rock::Slate | Rock::Seafloor | Rock::Breccia => (74.0, 45.0),
        Rock::Chalk => (76.0, 50.0),
        Rock::Shale | Rock::Tuff => (58.0, 32.0),
        Rock::Coal | Rock::Peat | Rock::Salt => (45.0, 30.0),
    }
}

fn slotting(r: Rock) -> bool {
    matches!(r, Rock::Limestone | Rock::Marble | Rock::Chalk)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Main,
    Side,
    Slot,
    Break(i8),
}

#[derive(Clone, Copy, Debug)]
struct Seg {
    a: (f64, f64),
    b: (f64, f64),
    za: f64,
    zb: f64,
    /// Half the floor's width, and half the water's, m.
    hw: f64,
    water: f64,
    kind: Kind,
    /// How much of the walls this river has earned (relief), 0 to 1.
    full: f64,
}

#[derive(Clone, Copy, Debug)]
struct Tower {
    x: f64,
    y: f64,
    r: f64,
    /// The stratigraphic height of its cap's top.
    cap: f64,
}

#[derive(Default)]
struct Index {
    x0: f64,
    y0: f64,
    segs: Vec<Seg>,
    bins: Vec<Vec<u32>>,
    /// The rim's height on a 64 m grid from `x0 - PAD * BIN_M`.
    rim: Vec<f32>,
    rim_n: usize,
    /// The strata's summed setbacks, on a `PROF_M` grid.
    prof: Vec<Vec<f32>>,
    prof_n: usize,
    u0: f64,
    towers: Vec<Tower>,
    top: f64,
}

/// What the canyon makes of a column.
#[derive(Clone, Debug)]
pub struct Cut {
    pub ground: f64,
    /// Loose rock over the bed there, and river sand, m.
    pub soil: f64,
    pub sand: f64,
}

#[derive(Default)]
pub struct Canyons {
    blocks: RwLock<HashMap<(i32, i32), Arc<Index>>>,
    /// Each cell's water per area drained, m/s.
    q_spec: Vec<f64>,
}

/// The weights of a point in the strata's grid.
struct Strata<'a> {
    t: [(&'a [f32], f64); 4],
    u0: f64,
    n: usize,
}

impl Strata<'_> {
    fn node(&self, k: usize) -> f64 {
        self.t.iter().map(|&(t, w)| f64::from(t[k]) * w).sum()
    }
    /// The setback summed up to a stratigraphic height.
    fn at(&self, u: f64) -> f64 {
        let f = ((u - self.u0) / DU).clamp(0.0, (self.n - 1) as f64);
        let k = (f.floor() as usize).min(self.n - 2);
        let a = self.node(k);
        a + (self.node(k + 1) - a) * (f - k as f64)
    }
    /// The stratigraphic height a setback reaches.
    fn up(&self, c: f64) -> f64 {
        let (mut lo, mut hi) = (0usize, self.n - 1);
        if c >= self.node(hi) {
            return self.u0 + hi as f64 * DU + (c - self.node(hi)) * 1.5;
        }
        while hi - lo > 1 {
            let m = (lo + hi) / 2;
            if self.node(m) <= c { lo = m } else { hi = m }
        }
        let (a, b) = (self.node(lo), self.node(hi));
        self.u0 + (lo as f64 + ((c - a) / (b - a).max(1.0e-6)).clamp(0.0, 1.0)) * DU
    }
}

impl Index {
    fn strata(&self, x: f64, y: f64) -> Strata<'_> {
        let fx = ((x - self.x0) / PROF_M).clamp(0.0, (self.prof_n - 1) as f64);
        let fy = ((y - self.y0) / PROF_M).clamp(0.0, (self.prof_n - 1) as f64);
        let (i, j) = ((fx.floor() as usize).min(self.prof_n - 2), (fy.floor() as usize).min(self.prof_n - 2));
        let (tx, ty) = (fx - i as f64, fy - j as f64);
        let p = |i: usize, j: usize| self.prof[j * self.prof_n + i].as_slice();
        Strata { t: [(p(i, j), (1.0 - tx) * (1.0 - ty)), (p(i + 1, j), tx * (1.0 - ty)), (p(i, j + 1), (1.0 - tx) * ty), (p(i + 1, j + 1), tx * ty)], u0: self.u0, n: self.prof[0].len() }
    }

    fn rim_at(&self, x: f64, y: f64) -> f64 {
        let n = self.rim_n;
        let fx = ((x - self.x0) / BIN_M + PAD as f64).clamp(0.0, (n - 1) as f64);
        let fy = ((y - self.y0) / BIN_M + PAD as f64).clamp(0.0, (n - 1) as f64);
        let (i, j) = ((fx.floor() as usize).min(n - 2), (fy.floor() as usize).min(n - 2));
        let (tx, ty) = (fx - i as f64, fy - j as f64);
        let at = |i: usize, j: usize| f64::from(self.rim[j * n + i]);
        at(i, j) * (1.0 - tx) * (1.0 - ty) + at(i + 1, j) * tx * (1.0 - ty) + at(i, j + 1) * (1.0 - tx) * ty + at(i + 1, j + 1) * tx * ty
    }

    fn near(&self, x: f64, y: f64) -> &[u32] {
        let n = (BLOCK_M / BIN_M) as i64;
        let i = (((x - self.x0) / BIN_M).floor() as i64).clamp(0, n - 1);
        let j = (((y - self.y0) / BIN_M).floor() as i64).clamp(0, n - 1);
        &self.bins[(j * n + i) as usize]
    }
}

/// The nearest the walls come to a point.
struct Wall {
    /// The height the walls stand at here, if the river beside it were all there was.
    z: f64,
    /// The floor of the river that decides it, and how far past its floor's edge the point lies.
    floor: f64,
    past: f64,
    kind: Kind,
    /// The least distance to any main river's water.
    water_gap: f64,
    /// How much of the shaping holds here, 0 to 1.
    weight: f64,
    /// The water line of the nearest main river here, and how far the point is from its water.
    line: (f64, f64),
}

/// judgment: the floor rises at least this much a metre from the water, and more than the river itself falls (a steep
/// gorge's floor is a V of boulders), up to the second.
const FLOOR_RISE: (f64, f64) = (0.08, 0.45);

/// The height of a wall at `e` metres past the floor's edge.
fn profile(st: &Strata, d: f64, floor: f64, e: f64, kind: Kind, talus_m: f64) -> f64 {
    if e <= 0.0 {
        return floor;
    }
    match kind {
        // judgment: a slot's walls stand at 83 degrees; a break is a ramp of fallen rock at 37 degrees
        Kind::Slot => floor + e * 8.0,
        Kind::Break(_) => floor + e * 0.75 + (e - 260.0).max(0.0) * 3.0,
        _ => {
            // (a side channel's wall climbs out of the way before its reach ends)
            let past = if kind == Kind::Side { (e - 110.0).max(0.0) * 5.0 } else { 0.0 };
            if e < talus_m {
                return floor + e * TALUS;
            }
            let foot = floor + talus_m * TALUS;
            st.up(st.at(foot - d) + (e - talus_m)) + d + past
        }
    }
}

impl Canyons {
    pub fn new(v: &Voxels) -> Canyons {
        let area = super::voxel::drained(&v.s);
        let mut q_spec: Vec<f64> = (0..(W * H) as usize)
            .map(|i| {
                let c = &v.s.cells[i];
                if c.water != Water::Land || c.river == 0 {
                    return 0.0;
                }
                f64::from(c.river) * 1000.0 / (365.25 * 86400.0) / (f64::from(area[i]) * 1.0e6)
            })
            .collect();
        // a river runs on through a shore or lake square the cells give no discharge: it takes its neighbours'
        for _ in 0..2 {
            let was = q_spec.clone();
            for i in 0..(W * H) as usize {
                if was[i] <= 0.0 {
                    let (x, y) = (i as i32 % W, i as i32 / W);
                    q_spec[i] = (-1..=1).flat_map(|b| (-1..=1).map(move |a| (x + a, y + b))).filter(|&(a, b)| a >= 0 && b >= 0 && a < W && b < H).map(|(a, b)| was[(b * W + a) as usize]).fold(0.0, f64::max);
                }
            }
        }
        Canyons { blocks: RwLock::default(), q_spec }
    }

    fn index(&self, v: &Voxels, key: (i32, i32)) -> Arc<Index> {
        if let Some(i) = self.blocks.read().unwrap().get(&key) {
            return i.clone();
        }
        let made = Arc::new(self.make(v, key));
        self.blocks.write().unwrap().entry(key).or_insert(made).clone()
    }

    fn make(&self, v: &Voxels, key: (i32, i32)) -> Index {
        let (x0, y0) = (f64::from(key.0) * BLOCK_M, f64::from(key.1) * BLOCK_M);
        let (lo_x, lo_y, hi_x, hi_y) = (x0 - REACH_M, y0 - REACH_M, x0 + BLOCK_M + REACH_M, y0 + BLOCK_M + REACH_M);
        // the channel nodes of the fine tiles under the square, each from the tile whose core holds it
        struct Node {
            a: (f64, f64),
            b: (f64, f64),
            za: f64,
            zb: f64,
            q: f64,
            area: f64,
        }
        let t = fine::TILE_M;
        let (mut mains, mut sides): (Vec<Node>, Vec<Node>) = (Vec::new(), Vec::new());
        for ky in (lo_y / t).floor() as i32..=(hi_y / t).floor() as i32 {
            for kx in (lo_x / t).floor() as i32..=(hi_x / t).floor() as i32 {
                if kx < 0 || ky < 0 || f64::from(kx) * t >= f64::from(W) * 1000.0 || f64::from(ky) * t >= f64::from(H) * 1000.0 {
                    continue;
                }
                let Some(tile) = v.tile((kx, ky)) else { continue };
                let (cx0, cy0) = (f64::from(kx) * t, f64::from(ky) * t);
                let n = tile.n as i64;
                let idx = |m: f64, o: f64| ((m - o) / fine::DX_M).floor() as i64;
                let (i0, i1) = (idx(lo_x.max(cx0), tile.x0).max(0), idx(hi_x.min(cx0 + t), tile.x0).min(n - 1));
                let (j0, j1) = (idx(lo_y.max(cy0), tile.y0).max(0), idx(hi_y.min(cy0 + t), tile.y0).min(n - 1));
                for j in j0..=j1 {
                    for i in i0..=i1 {
                        let m = (j * n + i) as usize;
                        let area = f64::from(tile.area[m]);
                        let r = tile.recv[m] as usize;
                        if area < A_SIDE || r == m {
                            continue;
                        }
                        let a = tile.xy(m);
                        if !tile.core(a.0, a.1) {
                            continue;
                        }
                        let (za, zb) = (f64::from(tile.z[m]), f64::from(tile.z[r]));
                        let (cx, cy) = ((a.0 / 1000.0) as i32, (a.1 / 1000.0) as i32);
                        if cx < 0 || cy < 0 || cx >= W || cy >= H {
                            continue;
                        }
                        let q = self.q_spec[(cy * W + cx) as usize] * area;
                        let node = Node { a, b: tile.xy(r), za, zb: zb.min(za), q, area };
                        if q >= Q_MAIN { mains.push(node) } else { sides.push(node) }
                    }
                }
            }
        }
        let mut ix = Index { x0, y0, ..Index::default() };
        if mains.is_empty() {
            return ix;
        }
        // the rim: the ridges beside the river, the highest ground within 320 m (a round window), then smoothed
        let rn = (BLOCK_M / BIN_M) as usize + 2 * PAD + 1;
        let (m, r) = (rn + 16, 8usize);
        let raw: Vec<f32> = (0..m * m).map(|k| v.ground_m(x0 + ((k % m) as f64 - (r + PAD) as f64) * BIN_M, y0 + ((k / m) as f64 - (r + PAD) as f64) * BIN_M) as f32).collect();
        let window = |src: &[f32], w: usize, rad: i64, max: bool| -> Vec<f32> {
            let pass = |s: &[f32], dx: i64, dy: i64| -> Vec<f32> {
                (0..w * w)
                    .map(|k| {
                        let (i, j) = ((k % w) as i64, (k / w) as i64);
                        let (mut acc, mut c) = (if max { f32::MIN } else { 0.0 }, 0.0);
                        for o in -rad..=rad {
                            let (a, b) = ((i + o * dx).clamp(0, w as i64 - 1), (j + o * dy).clamp(0, w as i64 - 1));
                            let z = s[(b * w as i64 + a) as usize];
                            if max { acc = acc.max(z) } else { acc += z }
                            c += 1.0;
                        }
                        if max { acc } else { acc / c }
                    })
                    .collect()
            };
            pass(&pass(src, 1, 0), 0, 1)
        };
        let disc: Vec<(i64, i64)> = (-5i64..=5).flat_map(|b| (-5i64..=5).map(move |a| (a, b))).filter(|&(a, b)| a * a + b * b <= 27).collect();
        let round: Vec<f32> = (0..m * m)
            .map(|k| {
                let (i, j) = ((k % m) as i64, (k / m) as i64);
                disc.iter().map(|&(a, b)| raw[((j + b).clamp(0, m as i64 - 1) * m as i64 + (i + a).clamp(0, m as i64 - 1)) as usize]).fold(f32::MIN, f32::max)
            })
            .collect();
        let high = window(&window(&round, m, 2, false), m, 2, false);
        let mean = window(&raw, m, 4, false);
        ix.rim_n = rn;
        ix.rim = (0..rn * rn)
            .map(|k| {
                let o = (k / rn + r) * m + k % rn + r;
                0.8 * high[o] + 0.2 * mean[o]
            })
            .collect();
        // the segments
        let mut segs = Vec::new();
        for n in &mains {
            let mid = ((n.a.0 + n.b.0) / 2.0, (n.a.1 + n.b.1) / 2.0);
            let relief = ix.rim_at(mid.0, mid.1) - n.za;
            let full = if n.za < 1.0 { 0.0 } else { smooth(RELIEF_MIN, RELIEF_FULL, relief) };
            let water = 9.0 * (n.q / 37.8).sqrt();
            // judgment: a floor a body can walk beside the water, wider for a bigger river
            let hw = water + 5.0 + 1.6 * n.q.sqrt() + 22.0 * (noise(mid.0 / 260.0, mid.1 / 260.0, 5) - 0.35).max(0.0);
            segs.push(Seg { a: n.a, b: n.b, za: n.za, zb: n.zb, hw, water, kind: Kind::Main, full });
        }
        if !segs.iter().any(|s| s.full > 0.0) {
            return ix;
        }
        // breaks: judgment, one to a 600 m square of river, on one bank
        let mut breaks: HashMap<(i64, i64), (f64, usize)> = HashMap::new();
        for (k, s) in segs.iter().enumerate().filter(|(_, s)| s.full > 0.6) {
            let c = ((s.a.0 / 600.0).floor() as i64, (s.a.1 / 600.0).floor() as i64);
            let h = hash(s.a.0 as i64, s.a.1 as i64, 11);
            let e = breaks.entry(c).or_insert((h, k));
            if h < e.0 {
                *e = (h, k);
            }
        }
        let mut broken: Vec<Seg> = breaks.iter().map(|(c, &(_, k))| Seg { kind: Kind::Break(if hash(c.0, c.1, 12) < 0.5 { 1 } else { -1 }), ..segs[k] }).collect();
        broken.sort_by(|a, b| a.a.0.total_cmp(&b.a.0).then(a.a.1.total_cmp(&b.a.1)));
        segs.extend(broken);
        // side channels near a walled river
        let mains_end = segs.len();
        let nb = (BLOCK_M / BIN_M) as usize;
        let mut near_main = vec![0.0f64; nb * nb];
        for s in &segs[..mains_end] {
            for (k, d) in cells(x0, y0, s, REACH_M - 60.0) {
                let _ = d;
                near_main[k] = near_main[k].max(s.full);
            }
        }
        for n in &sides {
            let full = cells_at(x0, y0, n.a).map_or(0.0, |k| near_main[k]);
            let full = if full > 0.0 {
                full
            } else if n.a.0 < x0 || n.a.1 < y0 || n.a.0 >= x0 + BLOCK_M || n.a.1 >= y0 + BLOCK_M {
                // just outside the square: it still walls the square's edge
                let c = (n.a.0.clamp(x0, x0 + BLOCK_M - 1.0), n.a.1.clamp(y0, y0 + BLOCK_M - 1.0));
                cells_at(x0, y0, c).map_or(0.0, |k| near_main[k])
            } else {
                0.0
            };
            if full <= 0.0 {
                continue;
            }
            let slot = slotting(v.rock_at(n.a.0, n.a.1, n.za + 8.0));
            let (hw, kind) = if slot { (1.4 + 1.4 * noise(n.a.0 / 70.0, n.a.1 / 70.0, 6), Kind::Slot) } else { (2.0 + (n.area / 1.0e6).sqrt() * 2.0, Kind::Side) };
            segs.push(Seg { a: n.a, b: n.b, za: n.za, zb: n.zb, hw: hw.min(14.0), water: 0.0, kind, full });
        }
        let mut bins = vec![Vec::new(); nb * nb];
        for (k, s) in segs.iter().enumerate() {
            let reach = match s.kind {
                Kind::Main => REACH_M,
                Kind::Break(_) => REACH_M * 0.8,
                Kind::Side => SIDE_REACH_M,
                Kind::Slot => SLOT_REACH_M,
            };
            for (c, _) in cells(x0, y0, s, reach) {
                bins[c].push(k as u32);
            }
        }
        // the strata
        let zlo = segs.iter().map(|s| s.zb).fold(f64::MAX, f64::min);
        let zhi = ix.rim.iter().fold(f32::MIN, |a, &b| a.max(b));
        let (dlo, dhi) = (0..25).map(|k| dip(x0 + (k % 5) as f64 * PROF_M, y0 + (k / 5) as f64 * PROF_M)).fold((f64::MAX, f64::MIN), |a, d| (a.0.min(d), a.1.max(d)));
        ix.u0 = ((zlo - dhi - 110.0) / DU).floor() * DU;
        let nu = ((f64::from(zhi) - dlo + 110.0 - ix.u0) / DU).ceil() as usize + 2;
        let pn = (BLOCK_M / PROF_M) as usize + 1;
        ix.prof_n = pn;
        ix.prof = (0..pn * pn)
            .map(|k| {
                let (x, y) = (x0 + (k % pn) as f64 * PROF_M, y0 + (k / pn) as f64 * PROF_M);
                let d = dip(x, y);
                let mut acc = 0.0f64;
                let (mut was_hard, mut was_big) = (false, false);
                (0..nu)
                    .map(|i| {
                        let u = ix.u0 + i as f64 * DU;
                        let (hard, lo, hi, big) = member(u);
                        let rock = v.rock_at(x, y, u + d);
                        let (a, b) = angles(rock);
                        let angle: f64 = if hard { a } else { b };
                        if i > 0 {
                            acc += DU / angle.to_radians().tan();
                            // a bench where weak rock lies on strong: judgment, 4 to 22 m wide
                            if was_hard && !hard {
                                acc += 4.0 + 18.0 * hash(lo as i64, hi as i64, 13).powi(2);
                            }
                            // small ledges at the thin partings inside a bed: judgment, 1 to 3 m, every 8 m or so
                            let part = (u / 8.0).floor();
                            if part != ((u - DU) / 8.0).floor() && hash(part as i64, 7, 15) < 0.55 {
                                acc += 0.9 + 2.2 * hash(part as i64, 8, 16);
                            }
                            // and a broad platform under each massive bed, where its foot has retreated: 18 to 40 m
                            if big && !was_big {
                                acc += 18.0 + 22.0 * hash(lo as i64, 5, 14);
                            }
                        }
                        was_hard = hard;
                        was_big = big;
                        acc as f32
                    })
                    .collect()
            })
            .collect();
        ix.segs = segs;
        ix.bins = bins;
        ix.top = f64::from(zhi) + 5.0;
        // towers: stumps of the old wall left standing on the floors and benches, each capped by a hard bed
        let mut towers = Vec::new();
        const TW: f64 = 110.0;
        for gj in (y0 / TW).floor() as i64 - 2..=((y0 + BLOCK_M) / TW).floor() as i64 + 2 {
            for gi in (x0 / TW).floor() as i64 - 2..=((x0 + BLOCK_M) / TW).floor() as i64 + 2 {
                // judgment: one square in three of the canyon's ground keeps one
                if hash(gi, gj, 20) > 0.34 {
                    continue;
                }
                let x = (gi as f64 + 0.15 + 0.7 * hash(gi, gj, 21)) * TW;
                let y = (gj as f64 + 0.15 + 0.7 * hash(gi, gj, 22)) * TW;
                if x < x0 - 135.0 || y < y0 - 135.0 || x > x0 + BLOCK_M + 135.0 || y > y0 + BLOCK_M + 135.0 {
                    continue;
                }
                let r = 7.0 + 14.0 * hash(gi, gj, 23).powi(2);
                let Some(w) = ix.wall(x, y) else { continue };
                let rim = ix.rim_at(x, y);
                if w.weight < 0.9 || w.water_gap < r + 22.0 || w.past > 150.0 || w.z > rim - 60.0 || matches!(w.kind, Kind::Slot) {
                    continue;
                }
                // its cap: the top of a hard member part way up
                let want = w.floor + (rim - w.floor) * (0.4 + 0.5 * hash(gi, gj, 24)) - dip(x, y);
                let (mut hard, mut lo, mut hi, _) = member(want);
                let mut guard = 0;
                while !hard && guard < 6 {
                    (hard, lo, hi, _) = member(lo - 0.5);
                    guard += 1;
                }
                let cap = hi - 0.2;
                if cap + dip(x, y) - w.z.max(w.floor) < 28.0 {
                    continue;
                }
                towers.push(Tower { x, y, r, cap });
            }
        }
        ix.towers = towers;
        ix
    }

    /// The ground a column takes, or nothing if no canyon is near.
    pub fn cut(&self, v: &Voxels, mx: f64, my: f64, ground: f64) -> Option<Cut> {
        let key = ((mx / BLOCK_M).floor() as i32, (my / BLOCK_M).floor() as i32);
        let ix = self.index(v, key);
        if ix.segs.is_empty() {
            return None;
        }
        let w = ix.wall(mx, my)?;
        let st = ix.strata(mx, my);
        let d = dip(mx, my);
        let rim = ix.rim_at(mx, my);
        // the wall where the beds put it; the ground is cut down to it, and filled up to it no higher than the rim
        let crag = 1.8 * (noise(mx / 9.0, my / 9.0, 31) - 0.5);
        let ragged = 22.0 * (noise(mx / 170.0, my / 170.0, 32) - 0.5);
        let lift = w.z.min(caprock(rim - d + ragged) + d + 1.2 * (noise(mx / 11.0, my / 11.0, 44) - 0.5));
        let mut z = if ground > w.z { w.z } else { ground.max(lift) };
        let walled = w.z <= rim;
        if walled && w.past > 3.0 {
            z += crag * smooth(3.0, 12.0, w.past);
        }
        // rubble lies thin on the filled tops; a face is bare
        let (mut soil, mut sand) = (if walled { 0.0 } else { 1.0 }, 0.0);
        let talus_m = talus_at(mx, my);
        if w.past <= 0.0 {
            // the floor: gravel bars and sand
            z += 0.45 + 0.9 * smooth(0.0, 9.0, w.water_gap) * noise(mx / 23.0, my / 23.0, 33);
            if noise(mx / 47.0, my / 47.0, 34) > 0.45 && w.kind != Kind::Slot {
                sand = 0.8;
            } else {
                soil = 0.4;
            }
        } else if w.past < talus_m || matches!(w.kind, Kind::Break(_)) {
            if walled {
                z += 1.6 * (noise(mx / 4.0, my / 4.0, 35) - 0.5);
                soil = 1.5;
            }
        }
        // fallen blocks, on the floor's edges and the talus
        if w.kind != Kind::Slot && w.water_gap > 4.0 && w.past > -14.0 && w.past < talus_m + 22.0 && z < rim - 12.0 {
            let h = blocks(mx, my);
            if h > 0.0 {
                z += h;
                soil = 0.0;
                sand = 0.0;
            }
        }
        // the towers
        for t in &ix.towers {
            let (dx, dy) = (mx - t.x, my - t.y);
            if dx.abs() > 130.0 || dy.abs() > 130.0 {
                continue;
            }
            // judgment: two sets of joints 70 degrees apart bound a tower, and it is longer along one
            let a = 3.1 * hash(t.x as i64, t.y as i64, 25);
            let long = 1.0 + 0.9 * hash(t.x as i64, t.y as i64, 26);
            let p = (dx * a.cos() + dy * a.sin()) / long;
            let q = -dx * a.sin() + dy * a.cos();
            let blocky = p.abs().max((0.34 * p + 0.94 * q).abs()).max(0.8 * (dx * dx + dy * dy).sqrt() / long);
            let out = blocky - t.r * (0.5 + 1.0 * noise(mx / 17.0 + t.x, my / 17.0, 36)) + 7.0 * (noise(mx / 8.0, my / 8.0, 37) - 0.5);
            let zt = if out <= 0.0 {
                t.cap + d + 1.5 * noise(mx / 6.0, my / 6.0, 38)
            } else {
                // down the beds, and its own talus at the foot
                let beds = st.up(st.at(t.cap) - out * 1.15) + d;
                let skirt = w.floor + 14.0 + t.r * 0.8 - out * TALUS;
                beds.max(skirt).min(t.cap + d)
            };
            if out < 60.0 && zt > z && w.water_gap > 5.0 {
                z = zt;
                soil = 0.0;
                sand = 0.0;
            }
        }
        // beside the water the floor is never under the river's own line: a lower reach downstream does not drain it
        if w.line.1 < 7.0 {
            z = z.max(w.line.0 + 0.2);
        }
        let weight = w.weight;
        let z = ground + (z - ground) * weight;
        if (z - ground).abs() < 0.05 {
            return None;
        }
        Some(Cut { ground: z, soil, sand })
    }

    /// The highest the canyons can raise anything near a box of the map.
    pub fn top_bound(&self, v: &Voxels, m0x: f64, m0y: f64, m1x: f64, m1y: f64) -> f64 {
        let mut top = f64::MIN;
        for ky in (m0y / BLOCK_M).floor() as i32..=(m1y / BLOCK_M).floor() as i32 {
            for kx in (m0x / BLOCK_M).floor() as i32..=(m1x / BLOCK_M).floor() as i32 {
                let ix = self.index(v, (kx, ky));
                if !ix.segs.is_empty() {
                    top = top.max(ix.top);
                }
            }
        }
        top
    }
}

/// The surface the weather strips the filled ground to: the top of the highest hard member at or under a stratigraphic
/// height. So what stands between two gullies is a flat-topped mesa, not a lump.
fn caprock(u: f64) -> f64 {
    let mut at = u + 7.0;
    for _ in 0..8 {
        let (hard, lo, hi, _) = member(at);
        if hard && hi <= u + 7.0 {
            return hi;
        }
        at = lo - 0.2;
    }
    u
}

fn talus_at(x: f64, y: f64) -> f64 {
    // judgment: 8 to 55 m of talus run, in drifts along the wall
    8.0 + 47.0 * noise(x / 90.0, y / 90.0, 30).powi(2)
}

/// The height a fallen block adds at a point. judgment: one to a 17 m square where the dice say, 2 to 12 m across.
fn blocks(x: f64, y: f64) -> f64 {
    const G: f64 = 17.0;
    let (gi, gj) = ((x / G).floor() as i64, (y / G).floor() as i64);
    let mut out = 0.0f64;
    for j in gj - 1..=gj + 1 {
        for i in gi - 1..=gi + 1 {
            if hash(i, j, 50) > 0.34 {
                continue;
            }
            let (cx, cy) = ((i as f64 + hash(i, j, 51)) * G, (j as f64 + hash(i, j, 52)) * G);
            let s = 1.2 + 6.0 * hash(i, j, 53).powi(3);
            let a = hash(i, j, 54) * std::f64::consts::PI;
            let (dx, dy) = (x - cx, y - cy);
            let (p, q) = (dx * a.cos() + dy * a.sin(), -dx * a.sin() + dy * a.cos());
            if p.abs() < s && q.abs() < s * 0.7 {
                let tilt = p * (hash(i, j, 55) - 0.5) * 0.8 + q * (hash(i, j, 56) - 0.5) * 0.8;
                out = out.max((s * 0.95 + tilt).max(0.0));
            }
        }
    }
    out
}

/// The bin of a point of the block, if inside it.
fn cells_at(x0: f64, y0: f64, p: (f64, f64)) -> Option<usize> {
    let n = (BLOCK_M / BIN_M) as i64;
    let (i, j) = (((p.0 - x0) / BIN_M).floor() as i64, ((p.1 - y0) / BIN_M).floor() as i64);
    (i >= 0 && j >= 0 && i < n && j < n).then(|| (j * n + i) as usize)
}

/// The bins of a block a segment reaches.
fn cells(x0: f64, y0: f64, s: &Seg, reach: f64) -> impl Iterator<Item = (usize, f64)> {
    let n = (BLOCK_M / BIN_M) as i64;
    let mid = ((s.a.0 + s.b.0) / 2.0, (s.a.1 + s.b.1) / 2.0);
    let r = reach + BIN_M * 0.75 + 12.0;
    let i0 = (((mid.0 - r - x0) / BIN_M).floor() as i64).max(0);
    let i1 = (((mid.0 + r - x0) / BIN_M).floor() as i64).min(n - 1);
    let j0 = (((mid.1 - r - y0) / BIN_M).floor() as i64).max(0);
    let j1 = (((mid.1 + r - y0) / BIN_M).floor() as i64).min(n - 1);
    (j0..=j1).flat_map(move |j| {
        (i0..=i1).filter_map(move |i| {
            let c = (x0 + (i as f64 + 0.5) * BIN_M, y0 + (j as f64 + 0.5) * BIN_M);
            let d = (c.0 - mid.0).hypot(c.1 - mid.1);
            (d <= r).then_some(((j * n + i) as usize, d))
        })
    })
}

impl Index {
    fn wall(&self, x: f64, y: f64) -> Option<Wall> {
        let list = self.near(x, y);
        if list.is_empty() {
            return None;
        }
        let st = self.strata(x, y);
        let d = dip(x, y);
        // buttresses, alcoves and flutes: the face is not a swept section
        let flute = 11.0 * (1.0 - (2.0 * noise(x / 67.0, y / 67.0, 1) - 1.0).abs()) - 5.0 + 3.5 * (noise(x / 17.0, y / 17.0, 2) - 0.5) + 44.0 * (noise(x / 190.0, y / 190.0, 3) - 0.5);
        // and the joints are opened into cracks (judgment: 4 m deep, every 20 m or so)
        let cracks = 4.0 * (1.0 - 9.0 * (noise(x / 13.0, y / 13.0, 49) - 0.5).abs()).max(0.0) + 8.0 * (1.0 - 11.0 * (noise((x + y) / 52.0, (x - y) / 52.0, 59) - 0.5).abs()).max(0.0);
        let talus_m = talus_at(x, y);
        // a slot winds
        let wind = (
            52.0 * (noise(x / 105.0, y / 105.0, 4) - 0.5) + 12.0 * (noise(x / 27.0, y / 27.0, 45) - 0.5),
            52.0 * (noise(x / 105.0, y / 105.0, 14) - 0.5) + 12.0 * (noise(x / 27.0, y / 27.0, 46) - 0.5),
        );
        let mut best: Option<(f64, f64, f64, Kind)> = None;
        let (mut main_d, mut main_full, mut water_gap) = (f64::MAX, 0.0f64, f64::MAX);
        let mut line = (0.0, f64::MAX);
        for &k in list {
            let s = &self.segs[k as usize];
            let (px, py) = if s.kind == Kind::Slot { (x + wind.0, y + wind.1) } else { (x, y) };
            let (dx, dy) = (s.b.0 - s.a.0, s.b.1 - s.a.1);
            let t = (((px - s.a.0) * dx + (py - s.a.1) * dy) / (dx * dx + dy * dy).max(1.0)).clamp(0.0, 1.0);
            let dist = (px - s.a.0 - t * dx).hypot(py - s.a.1 - t * dy);
            let floor = s.za + (s.zb - s.za) * t;
            if let Kind::Break(side) = s.kind {
                if (dx * (py - s.a.1) - dy * (px - s.a.0)) * f64::from(side) < 0.0 {
                    continue;
                }
            }
            let mut e = dist - s.hw;
            if s.kind == Kind::Main {
                if dist - s.water < line.1 {
                    line = (floor, dist - s.water);
                }
                water_gap = water_gap.min(dist - s.water);
                // the nearest river says how much it has earned
                if dist < main_d - 1.0 {
                    main_d = dist;
                    main_full = s.full;
                } else if dist < main_d + 60.0 {
                    main_full = main_full.max(s.full * (1.0 - (dist - main_d) / 60.0));
                }
            }
            if e > 0.0 {
                let f = if s.kind == Kind::Slot { 0.0 } else { flute * smooth(0.0, 14.0, e) + cracks * (1.0 - smooth(50.0, 130.0, e)) };
                e = (e + f).max(0.01);
            }
            let fall = (s.za - s.zb) / dx.hypot(dy).max(1.0);
            let floor = floor + (1.35 * fall).clamp(FLOOR_RISE.0, FLOOR_RISE.1) * dist.min(s.hw + 10.0);
            let z = profile(&st, d, floor, e, s.kind, talus_m);
            if best.is_none_or(|b| z < b.0) {
                best = Some((z, floor, e, s.kind));
            }
        }
        let (z, floor, past, kind) = best?;
        if main_d == f64::MAX {
            return None;
        }
        let edge = main_d + 140.0 * (noise(x / 260.0, y / 260.0, 47) - 0.5);
        let weight = main_full * (1.0 - smooth(REACH_M - 250.0, REACH_M - 30.0, edge)) * (1.0 - smooth(REACH_M - 80.0, REACH_M - 20.0, main_d));
        (weight > 0.001).then_some(Wall { z, floor, past, kind, water_gap, weight, line })
    }
}

/// One canyon of the realm: a run of river whose walls both stand `SURVEY_M` over it.
#[derive(Clone, Debug)]
pub struct Found {
    /// The greatest depth (the lower of the two walls over the water), the rim-to-rim width there, and the run, m.
    pub depth: f64,
    pub width: f64,
    pub length: f64,
    /// Where it is deepest: map metres, the floor's height, the way downstream as a heading, the discharge, m3/s.
    pub at: (f64, f64),
    pub floor: f64,
    pub heading: f64,
    pub q: f64,
    pub rock: String,
}

const SURVEY_M: f64 = 100.0;

/// The walls beside a river node: (depth: the lower wall, width rim to rim).
fn section(v: &Voxels, at: (f64, f64), way: (f64, f64), floor: f64) -> (f64, f64) {
    let side = |sg: f64| -> (f64, f64) {
        let z: Vec<f64> = (1..=45)
            .map(|i| {
                let d = f64::from(i) * 9.0 * sg;
                v.column(at.0 - way.1 * d, at.1 + way.0 * d, false).ground - floor
            })
            .collect();
        let top = z.iter().fold(0.0f64, |a, &b| a.max(b));
        let reach = z.iter().position(|&h| h >= 0.85 * top).unwrap_or(44);
        (top, (reach + 1) as f64 * 9.0)
    };
    let (a, b) = (side(1.0), side(-1.0));
    (a.0.min(b.0), a.1 + b.1)
}

/// The `most` greatest canyons of the realm, deepest first (reads every fine tile under `fine_dir`).
pub fn survey(v: &Voxels, fine_dir: &std::path::Path, most: usize) -> Vec<Found> {
    let Some(c) = &v.canyons else { return Vec::new() };
    let t = fine::TILE_M;
    // the river nodes by their grid place: (height, downstream, discharge)
    let mut nodes: HashMap<(i64, i64), (f64, (i64, i64), f64)> = HashMap::new();
    let mut likely = Vec::new();
    let grid = |p: (f64, f64)| ((p.0 / fine::DX_M).round() as i64, (p.1 / fine::DX_M).round() as i64);
    for ky in 0..(f64::from(H) * 1000.0 / t).ceil() as i32 {
        for kx in 0..(f64::from(W) * 1000.0 / t).ceil() as i32 {
            let path = fine_dir.join(format!("fine-v7-{:08x}-{}-{}.bin", v.s.roll, kx, ky));
            let Some(tile) = std::fs::read(path).ok().and_then(|b| fine::Tile::from_bytes(&b)) else { continue };
            for m in 0..tile.n * tile.n {
                let r = tile.recv[m] as usize;
                let a = tile.xy(m);
                if r == m || f64::from(tile.area[m]) < 3.0e5 || !tile.core(a.0, a.1) {
                    continue;
                }
                let (cx, cy) = ((a.0 / 1000.0) as i32, (a.1 / 1000.0) as i32);
                if cx < 0 || cy < 0 || cx >= W || cy >= H {
                    continue;
                }
                let q = c.q_spec[(cy * W + cx) as usize] * f64::from(tile.area[m]);
                let z = f64::from(tile.z[m]);
                if q < Q_MAIN || z < 1.0 {
                    continue;
                }
                nodes.insert(grid(a), (z, grid(tile.xy(r)), q));
                // a quick look for ridges beside it
                let high = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0), (0.7, 0.7), (-0.7, 0.7), (0.7, -0.7), (-0.7, -0.7)]
                    .iter()
                    .filter(|d| [150.0, 300.0].iter().any(|&l| tile.height(a.0 + d.0 * l, a.1 + d.1 * l).is_some_and(|h| h > z + SURVEY_M)))
                    .count();
                if high >= 4 {
                    likely.push(grid(a));
                }
            }
        }
    }
    // the main way up from a node: its greatest donor
    let mut donor: HashMap<(i64, i64), ((i64, i64), f64)> = HashMap::new();
    for (&k, &(_, d, q)) in &nodes {
        let e = donor.entry(d).or_insert((k, q));
        if q > e.1 || (q == e.1 && k < e.0) {
            *e = (k, q);
        }
    }
    let way_at = |k: (i64, i64)| -> (f64, f64) {
        let mut d = k;
        for _ in 0..8 {
            match nodes.get(&d) {
                Some(n) => d = n.1,
                None => break,
            }
        }
        let (dx, dy) = ((d.0 - k.0) as f64, (d.1 - k.1) as f64);
        let l = dx.hypot(dy).max(1.0);
        (dx / l, dy / l)
    };
    let place = |k: (i64, i64)| (k.0 as f64 * fine::DX_M, k.1 as f64 * fine::DX_M);
    likely.sort_unstable();
    let mut cuts: Vec<(f64, f64, (i64, i64))> = likely.iter().step_by(11).map(|&k| {
        let (depth, width) = section(v, place(k), way_at(k), nodes[&k].0);
        (depth, width, k)
    }).filter(|c| c.0 >= SURVEY_M).collect();
    cuts.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.2.cmp(&b.2)));
    let mut taken: Vec<(f64, f64)> = Vec::new();
    let mut out = Vec::new();
    for (depth, width, k) in cuts {
        let at = place(k);
        if taken.iter().any(|p| (p.0 - at.0).hypot(p.1 - at.1) < 700.0) {
            continue;
        }
        // follow it down and up while the walls hold (two shallow looks in a row end it)
        let mut length = 0.0;
        for up in [false, true] {
            let (mut n, mut run, mut held, mut misses) = (k, 0.0, 0.0, 0);
            for step in 1..4000 {
                let next = if up { donor.get(&n).map(|d| d.0) } else { nodes.get(&n).map(|x| x.1) };
                let Some(next) = next.filter(|x| nodes.contains_key(x)) else { break };
                run += ((next.0 - n.0) as f64).hypot((next.1 - n.1) as f64) * fine::DX_M;
                n = next;
                if step % 6 == 0 {
                    taken.push(place(n));
                    if section(v, place(n), way_at(n), nodes[&n].0).0 >= SURVEY_M {
                        held = run;
                        misses = 0;
                    } else {
                        misses += 1;
                        if misses > 2 {
                            break;
                        }
                    }
                }
            }
            length += held;
        }
        taken.push(at);
        let way = way_at(k);
        let floor = nodes[&k].0;
        let mut rock: Vec<String> = Vec::new();
        for j in 0..8 {
            let r = format!("{:?}", v.rock_at(at.0 - way.1 * 90.0, at.1 + way.0 * 90.0, floor + depth * (f64::from(j) + 0.5) / 8.0));
            if rock.last() != Some(&r) {
                rock.push(r);
            }
        }
        out.push(Found { depth, width, length, at, floor, heading: way.0.atan2(-way.1).to_degrees(), q: nodes[&k].2, rock: rock.join("/") });
        if out.len() >= most {
            break;
        }
    }
    out
}

/// What a body can do from a canyon's floor, on a 1 m grid within `r` metres, by the client's own limits (a step of
/// 0.65 m walking, a ledge of 2.2 m scrambling; drops to 3 m): how far it gets walking, and the highest it can climb.
pub fn footing(v: &Voxels, at: (f64, f64), floor: f64, r: i64) -> (f64, f64) {
    let n = (2 * r + 1) as usize;
    let mut z = vec![f64::NAN; n * n];
    let mut height = |k: usize| -> f64 {
        if z[k].is_nan() {
            z[k] = v.column(at.0 + ((k % n) as i64 - r) as f64 + 0.5, at.1 + ((k / n) as i64 - r) as f64 + 0.5, false).ground;
        }
        z[k]
    };
    // start on the lowest dry footing near the river
    let mid = (r as usize) * n + r as usize;
    let mut run = |up: f64| -> (f64, f64) {
        let mut seen = vec![false; n * n];
        let mut todo = vec![mid];
        seen[mid] = true;
        let (mut far, mut high) = (0.0f64, floor);
        while let Some(k) = todo.pop() {
            let (i, j) = ((k % n) as i64, (k / n) as i64);
            let here = height(k);
            far = far.max(((i - r) as f64).hypot((j - r) as f64));
            high = high.max(here);
            for (a, b) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                let (x, y) = (i + a, j + b);
                if x < 0 || y < 0 || x >= n as i64 || y >= n as i64 {
                    continue;
                }
                let m = (y as usize) * n + x as usize;
                let there = height(m);
                if !seen[m] && there - here <= up && here - there <= 3.0 {
                    seen[m] = true;
                    todo.push(m);
                }
            }
        }
        (far, high - floor)
    };
    (run(0.65).0, run(2.2).1)
}
