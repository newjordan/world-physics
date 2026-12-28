//! THE OPEN COUNTRY: the landmarks that make someone walk toward the horizon. Nothing in the 16 m fine ground is
//! changed: every shape is laid on top of it, column by column, from what the world already knows.
//!
//! WHERE each stands is read from the settings' square kilometres (`Landforms::new`):
//! - **Mesas, buttes and needles** where the column holds a strong bed over weak ones: what is left of beds the plain
//!   has lost. Each bed stands at the face its strength holds, so cliffs, benches and talus follow the beds.
//! - **Fins and arches** in thick sandstone or limestone in dry country.
//! - **Hoodoos** in soft beds under harder ones in dry country.
//! - **Tors and boulder fields** on jointed crystalline rock.
//! - **Dunes** where it is dry, the wind lifts sand and there is sand; they march with the world's own wind.
//! - **Salt pans** on the floors of closed basins where the air takes more water than falls.
//! - **Sinks** on limestone and chalk where rain dissolves it, down to the water table.
//! - **Cinder cones and spring terraces** by the vents.
//!
//! HOW BIG and exactly what outline is judgment, marked where chosen. Sites keep clear of seas, lakes and the larger
//! rivers. A column learns of a landmark as solid spans standing on (or hanging over) its ground (`Land`), sand laid
//! on it, or a cut into it.

use std::collections::{BTreeMap, HashMap};
use std::f64::consts::{PI, TAU};
use std::sync::{Arc, OnceLock};

use super::ecology::{Cover, Soil};
use super::geology::{Rock, Water, H, W};
use super::settings::Settings;
use super::voxel::{rock_mat, Column, Mat, Voxels, AIR, CELL_M, FRESH};

/// judgment: one place is looked at for a landmark in every square of this side, so there is something on most horizons.
const LATTICE_M: f64 = 2600.0;
const BIN_M: f64 = 512.0;
/// judgment: ground drier than this (rain over what the air could drink; UNEP's drylands end here) keeps its cliffs.
const DRYLAND: f64 = 0.65;
/// judgment: a cell passing more than this (thousand m3 a year, about 3 m3/s) is a river's, and landmarks stay off it.
const RIVER: u32 = 95_000;
/// judgment: the mean wind that moves sand, m/s: Earth's is about 5, and this world's air is twice as dense.
const SAND_WIND: f64 = 3.6;

// ── chance ──────────────────────────────────────────────────────────────

fn bits(a: i64, b: i64, seed: u32) -> u64 {
    let mut h = (a as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (b as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F) ^ u64::from(seed).wrapping_mul(0x1656_67B1_9E37_79F9);
    h ^= h >> 30;
    h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94D0_49BB_1331_11EB);
    h ^ (h >> 31)
}

fn unit(a: i64, b: i64, seed: u32) -> f64 {
    (bits(a, b, seed) >> 11) as f64 / (1u64 << 53) as f64
}

fn smooth(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Smooth noise, -1 to 1, a bump to a unit.
fn noise(x: f64, y: f64, seed: u32) -> f64 {
    let (xi, yi) = (x.floor(), y.floor());
    let (u, v) = (smooth(x - xi), smooth(y - yi));
    let (i, j) = (xi as i64, yi as i64);
    let (a, b, c, d) = (unit(i, j, seed), unit(i + 1, j, seed), unit(i, j + 1, seed), unit(i + 1, j + 1, seed));
    2.0 * (a + (b - a) * u + (c - a) * v + (a - b - c + d) * u * v) - 1.0
}

fn fbm(x: f64, y: f64, seed: u32) -> f64 {
    (noise(x, y, seed) + 0.5 * noise(2.03 * x, 2.03 * y, seed ^ 0x51) + 0.25 * noise(4.1 * x, 4.1 * y, seed ^ 0xa7)) / 1.75
}

/// A stream of numbers for making one site.
struct Dice(u32, i64);
impl Dice {
    fn next(&mut self) -> f64 {
        self.1 += 1;
        unit(self.1, 77, self.0)
    }
    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

// ── rock ────────────────────────────────────────────────────────────────

/// judgment: a handbook's middle unconfined strength, MPa: what decides which bed stands as a cliff.
fn strength(r: Rock) -> f64 {
    match r {
        Rock::Quartzite => 250.0,
        Rock::Basalt => 200.0,
        Rock::Seafloor => 180.0,
        Rock::Granite => 170.0,
        Rock::Gneiss | Rock::Ironstone => 150.0,
        Rock::Slate => 110.0,
        Rock::Marble => 100.0,
        Rock::Limestone => 90.0,
        Rock::Sandstone => 70.0,
        Rock::Schist => 55.0,
        Rock::Breccia => 45.0,
        Rock::Salt => 25.0,
        Rock::Shale => 20.0,
        Rock::Coal | Rock::Tuff => 15.0,
        Rock::Chalk => 12.0,
        Rock::Peat => 1.0,
    }
}

/// The beds under a cell as (rock, depth of its top, thickness), to 420 m.
fn runs(s: &Settings, cx: i32, cy: i32) -> Vec<(Rock, f64, f64)> {
    let mut out: Vec<(Rock, f64, f64)> = Vec::new();
    for d in 0..420 {
        let r = s.rock_under(cx, cy, d + 1);
        match out.last_mut() {
            Some(l) if l.0 == r => l.2 += 1.0,
            _ => out.push((r, f64::from(d), 1.0)),
        }
    }
    out
}

/// The strong bed over weak ones that a table-land would be left of, if the column has one.
fn cap_of(runs: &[(Rock, f64, f64)]) -> Option<usize> {
    (0..runs.len()).find(|&i| {
        let (r, d, t) = runs[i];
        if d > 260.0 || t < 6.0 || strength(r) < 60.0 {
            return false;
        }
        let weak: f64 = runs[i + 1..].iter().filter(|b| b.1 < d + t + 170.0 && strength(b.0) <= 0.65 * strength(r)).map(|b| b.2).sum();
        weak >= 18.0
    })
}

#[derive(Clone, Copy, Debug)]
struct Bedlet {
    top: f64,
    thick: f64,
    rock: Rock,
    /// Rise over run of the face it holds.
    rise: f64,
    tint: [f32; 3],
}

/// judgment: what the iron and the dark grains of a bed do to its rock's colour, from reduced grey through bare and
/// buff to the hematite reds. All under 1: a stain never makes a rock brighter.
const BED_TINTS: [[f32; 3]; 7] = [[0.40, 0.41, 0.43], [0.86, 0.85, 0.82], [0.80, 0.66, 0.48], [0.74, 0.48, 0.27], [0.62, 0.30, 0.18], [0.40, 0.19, 0.15], [0.26, 0.23, 0.23]];

/// A landmark's beds, from its top down: the column's own, read from `from` metres under its surface.
#[derive(Debug)]
pub struct Strata {
    x: f64,
    y: f64,
    from: f64,
    beds: Vec<Bedlet>,
}

impl Strata {
    fn bed(&self, down: f64) -> &Bedlet {
        let i = self.beds.partition_point(|b| b.top <= down);
        &self.beds[i.saturating_sub(1)]
    }

    /// `hue` is the region's iron: -1 grey and buff, 1 red.
    #[allow(clippy::too_many_arguments)]
    fn of(x: f64, y: f64, runs: &[(Rock, f64, f64)], first: usize, need: f64, hue: f64, capped: bool, seed: u32) -> Strata {
        Strata::bedded(x, y, runs, first, need, hue, capped, seed, (3.0, 14.0))
    }

    /// Unbedded crystalline rock: the colour its composition gives, a little lighter and darker.
    fn bare(mut self) -> Strata {
        for (k, b) in self.beds.iter_mut().enumerate() {
            let l = (0.74 + 0.2 * unit(k as i64, 5, 11)) as f32;
            b.tint = [l, l * 0.97, l * 0.95];
        }
        self
    }

    #[allow(clippy::too_many_arguments)]
    fn bedded(x: f64, y: f64, runs: &[(Rock, f64, f64)], first: usize, need: f64, hue: f64, capped: bool, seed: u32, beds_m: (f64, f64)) -> Strata {
        let from = runs[first].1;
        let mut beds: Vec<Bedlet> = Vec::new();
        let (mut down, mut k) = (0.0f64, 0i64);
        let mut i = first;
        let mut left = runs[i].2;
        while down < need {
            if left <= 0.0 {
                if i + 1 < runs.len() {
                    i += 1;
                    left = runs[i].2;
                } else {
                    left = 40.0;
                }
            }
            // the cap is several beds of one hard rock: one cliff, banded
            let cap = capped && down < (0.30 * need).clamp(12.0, 44.0);
            let rock = if cap { runs[first].0 } else { runs[i].0 };
            // no life yet: what the geology calls peat or coal stands here as the mud it is
            let rock = if matches!(rock, Rock::Peat | Rock::Coal) { Rock::Shale } else { rock };
            // judgment: the layering inside a formation (3 to 14 m a bed, each a little stronger or weaker), and each
            // bed's own shade and iron stain on the colour its composition gives
            let thick = if cap { 3.0 + 7.0 * unit(k, 1, seed) } else { (beds_m.0 + (beds_m.1 - beds_m.0) * unit(k, 1, seed)).min(left.max(beds_m.0)) };
            let st = strength(rock) * if cap { 1.3 } else { 0.4 + 1.2 * unit(k, 2, seed) };
            let rise = if st >= 62.0 { 9.0 } else if st >= 30.0 { 1.6 } else { 0.64 };
            let at = (2.6 + 1.7 * hue + 4.6 * (unit(k, 3, seed) - 0.5)).round().clamp(0.0, 6.0) as usize;
            let light = (0.86 + 0.24 * unit(k, 4, seed)) as f32;
            let tint = BED_TINTS[at].map(|c| c * light);
            beds.push(Bedlet { top: down, thick, rock, rise, tint });
            down += thick;
            if !cap {
                left -= thick;
            }
            k += 1;
        }
        Strata { x, y, from, beds }
    }
}

/// How high a tower stands `d` metres out from its cap's edge, over its foot: each bed at the face it holds, and the
/// talus of what has fallen below.
fn profile(strata: &Strata, h: f64, d: f64) -> f64 {
    if d <= 0.0 {
        return h;
    }
    let (mut at, mut z) = (0.0, h);
    for b in &strata.beds {
        if z <= 0.0 {
            break;
        }
        let dz = b.thick.min(z);
        // judgment: below a third of the height the fallen blocks mantle every bed
        let rise = if z < 0.36 * h { b.rise.min(0.64) } else { b.rise };
        let run = dz / rise;
        if d <= at + run {
            return z - (d - at) * rise;
        }
        at += run;
        z -= dz;
    }
    z - (d - at) * 0.3
}

// ── what a column learns ────────────────────────────────────────────────

/// What a span of a landmark is made of.
#[derive(Clone, Debug)]
pub enum Stuff {
    /// The landmark's beds, their top at this height.
    Beds(Arc<Strata>, f64),
    /// Scoria: its cone's foot and height.
    Cinder(f64, f64),
    Lava,
    /// Salt crust: 0 a polygon's plate, 1 its raised edge, under 0 damp mud.
    Salt(f32),
    /// Hot-spring stone: its iron stain, 0 to 1.
    Sinter(f32),
}

/// How a span looks and what it is.
#[derive(Clone, Copy, Debug)]
pub struct Skin {
    pub mat: Mat,
    /// Where to ask the chemistry (x, y, depth), when the colour is the composition's.
    pub chem: Option<(f64, f64, f64)>,
    /// A colour of its own (linear reflectance), the colour of the mineral that makes it.
    pub own: Option<[f32; 3]>,
    pub tint: [f32; 3],
}

fn mix(a: [f32; 3], b: [f32; 3], t: f32) -> [f32; 3] {
    let t = t.clamp(0.0, 1.0);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

impl Stuff {
    fn skin(&self, z: f64) -> Skin {
        let own = |rock: Rock, c: [f32; 3]| Skin { mat: rock_mat(rock), chem: None, own: Some(c), tint: [1.0; 3] };
        match self {
            Stuff::Beds(s, top) => {
                let down = (top - z).max(0.0);
                let b = s.bed(down);
                Skin { mat: rock_mat(b.rock), chem: Some((s.x, s.y, s.from + down)), own: None, tint: b.tint }
            }
            // judgment: scoria black below and rusted red toward the rim, where the hot gas rose through it
            Stuff::Cinder(foot, h) => {
                let t = ((z - foot) / h.max(1.0)) as f32;
                let band = (noise(z / 3.5, 0.0, 9) * 0.5 + 0.5) as f32;
                own(Rock::Basalt, mix([0.040, 0.032, 0.030], [0.215, 0.062, 0.030], (t - 0.45) * 2.4 + 0.35 * (band - 0.5)))
            }
            Stuff::Lava => own(Rock::Basalt, [0.036, 0.033, 0.034]),
            // halite and gypsum, muddied where the ground is damp
            Stuff::Salt(k) => own(Rock::Salt, if *k < 0.0 { mix([0.40, 0.34, 0.27], [0.17, 0.125, 0.085], -*k) } else { mix([0.43, 0.39, 0.35], [0.60, 0.56, 0.52], *k) }),
            // calcite, iron-stained where the water runs
            Stuff::Sinter(k) => own(Rock::Limestone, mix([0.55, 0.49, 0.37], [0.42, 0.17, 0.045], *k)),
        }
    }
}

/// A column's landmark: solid spans (bottom, top) over the ground it stood on.
#[derive(Clone, Debug)]
pub struct Land {
    pub base: f64,
    parts: Vec<(f64, f64, Stuff)>,
    /// Open air cut back under the rim of a sink.
    air: Vec<(f64, f64)>,
}

impl Land {
    fn holds(&self, z: f64) -> Option<&(f64, f64, Stuff)> {
        self.parts.iter().find(|p| z >= p.0 - 1.0e-6 && z <= p.1 + 1.0e-6)
    }

    pub fn mat(&self, z: f64) -> Option<Mat> {
        if z <= self.base {
            return None;
        }
        self.holds(z).map(|p| p.2.skin(z).mat)
    }

    /// The skin of the span at or nearest a height; None down in the natural ground.
    pub fn skin(&self, z: f64) -> Option<Skin> {
        if z < self.base - 0.6 {
            return None;
        }
        let far = |p: &(f64, f64, Stuff)| (p.0 - z).max(z - p.1).max(0.0);
        let p = self.parts.iter().min_by(|a, b| far(a).total_cmp(&far(b)))?;
        Some(p.2.skin(z.clamp(p.0, p.1)))
    }

    /// Whether a height is open air under one of the spans (inside an arch, under a hoodoo's cap).
    pub fn open(&self, z: f64) -> bool {
        self.air.iter().any(|a| z >= a.0 && z <= a.1) || (z > self.base - 0.3 && self.parts.iter().any(|p| p.0 > z) && !self.parts.iter().any(|p| z > p.0 + 0.2 && z < p.1 - 0.2))
    }
}

// ── sites ───────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Mesas,
    Arches,
    Hoodoos,
    Tors,
    Dunes,
    SaltPan,
    Sinks,
    Cones,
    Terraces,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Mesas => "mesas and buttes",
            Kind::Arches => "fins and arches",
            Kind::Hoodoos => "hoodoo field",
            Kind::Tors => "tors and boulders",
            Kind::Dunes => "dune field",
            Kind::SaltPan => "salt pan",
            Kind::Sinks => "sinkhole field",
            Kind::Cones => "cinder cones",
            Kind::Terraces => "spring terraces",
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Blk {
    dx: f64,
    dy: f64,
    dz: f64,
    a: f64,
    b: f64,
    c: f64,
    yaw: f64,
}

#[derive(Clone, Debug)]
enum Shape {
    Tower { needle: bool },
    /// A wall of rock; its opening (where along it, half its span, its rise).
    Fin { thick: f64, hole: Option<(f64, f64, f64)> },
    Stack(Vec<Blk>),
    Field,
    Star,
    Cone { breach: f64, flow: bool },
    Fan,
    Pit,
}

/// One piece of a site.
#[derive(Debug)]
pub struct Member {
    pub x: f64,
    pub y: f64,
    pub r: f64,
    pub h: f64,
    seed: u32,
    pub yaw: f64,
    shape: Shape,
    foot: OnceLock<f64>,
    fan: OnceLock<(f64, f64, f64)>,
}

impl Member {
    fn new(x: f64, y: f64, r: f64, h: f64, seed: u32, yaw: f64, shape: Shape) -> Member {
        Member { x, y, r, h, seed, yaw, shape, foot: OnceLock::new(), fan: OnceLock::new() }
    }

    /// The lowest of the ground at its middle and round it: what it stands on.
    pub fn foot(&self, v: &Voxels) -> f64 {
        *self.foot.get_or_init(|| {
            let d = (0.7 * self.r).min(220.0);
            [(0.0, 0.0), (d, 0.0), (-d, 0.0), (0.0, d), (0.0, -d)].iter().map(|&(a, b)| v.ground_m(self.x + a, self.y + b)).fold(f64::INFINITY, f64::min)
        })
    }

    /// The ground at its middle: what a small thing sits on.
    fn seat(&self, v: &Voxels) -> f64 {
        *self.foot.get_or_init(|| v.ground_m(self.x, self.y) - 0.5)
    }

    /// A spring fan: the way its water runs (down the slope there) and the ground at the spring.
    pub fn fan(&self, v: &Voxels) -> (f64, f64, f64) {
        *self.fan.get_or_init(|| {
            let g = |a: f64, b: f64| v.ground_m(self.x + a, self.y + b);
            let (sx, sy) = (g(120.0, 0.0) - g(-120.0, 0.0), g(0.0, 120.0) - g(0.0, -120.0));
            let n = sx.hypot(sy);
            let d = if n > 1.0e-3 { (-sx / n, -sy / n) } else { (self.yaw.cos(), self.yaw.sin()) };
            (d.0, d.1, g(0.0, 0.0))
        })
    }
}

#[derive(Debug)]
pub struct Site {
    pub kind: Kind,
    pub x: f64,
    pub y: f64,
    /// Nothing of the site is farther than this from its middle, m.
    pub reach: f64,
    /// How tall its tallest thing stands (or how deep it goes), m.
    pub height: f64,
    pub rock: Rock,
    pub seed: u32,
    strata: Option<Arc<Strata>>,
    pub members: Vec<Member>,
    wind: (f64, f64),
    /// How far under the ground the water table lies, m; a salt pan round a lake keeps the lake's level here.
    table: f64,
    level: OnceLock<f64>,
}

pub struct Landforms {
    pub sites: Vec<Site>,
    bins: HashMap<(i32, i32), Vec<u32>>,
}

struct Work<'a> {
    v: &'a Voxels,
    x: f64,
    y: f64,
    ground: f64,
    water: f64,
    parts: Vec<(f64, f64, Stuff)>,
    sand: f64,
    cut: f64,
    pool: f64,
    voids: Vec<(f64, f64, bool)>,
    /// A voxel column (not a far sample): only these are given the small loose blocks.
    close: bool,
}

impl Work<'_> {
    fn stand(&mut self, lo: f64, hi: f64, stuff: Stuff) {
        if hi > self.ground.min(self.cut) + 0.12 && hi > lo {
            self.parts.push((lo, hi, stuff));
        }
    }
}

/// The span a rounded block (a corestone, a fallen piece) fills over a point: half sides `a`, `b`, `c` about `zc`.
fn block_span(dx: f64, dy: f64, k: &Blk, zc: f64, square: i32) -> Option<(f64, f64)> {
    let (s, c) = k.yaw.sin_cos();
    let u = ((dx * c + dy * s) / k.a).abs();
    let v = ((-dx * s + dy * c) / k.b).abs();
    let rest = 1.0 - u.powi(square) - v.powi(square);
    (rest > 0.0).then(|| {
        let w = k.c * rest.powf(1.0 / f64::from(square));
        (zc - w, zc + w)
    })
}

/// Loose blocks strewn on a jittered grid, as thick as `keep` says at each one's middle.
fn scatter(w: &mut Work, grid: f64, seed: u32, size: (f64, f64), keep: &dyn Fn(f64, f64) -> f64, stuff: &dyn Fn(f64) -> Stuff) {
    // a far sheet of heights samples a boulder as a tent: leave them to the voxels
    if !w.close {
        return;
    }
    let (gi, gj) = ((w.x / grid).floor() as i64, (w.y / grid).floor() as i64);
    for j in gj - 1..=gj + 1 {
        for i in gi - 1..=gi + 1 {
            let q = unit(i, j, seed ^ 3);
            let a = size.0 + (size.1 - size.0) * q * q * q;
            let cx = (i as f64 + 0.1 + 0.8 * unit(i, j, seed ^ 1)) * grid;
            let cy = (j as f64 + 0.1 + 0.8 * unit(i, j, seed ^ 2)) * grid;
            let (dx, dy) = (w.x - cx, w.y - cy);
            if dx.abs() > a * 1.3 || dy.abs() > a * 1.3 || unit(i, j, seed) >= keep(cx, cy) {
                continue;
            }
            let k = Blk { dx: 0.0, dy: 0.0, dz: 0.0, a, b: a * (0.6 + 0.4 * unit(i, j, seed ^ 4)), c: a * (0.45 + 0.4 * unit(i, j, seed ^ 5)), yaw: TAU * unit(i, j, seed ^ 6) };
            let zc = w.v.ground_m(cx, cy) + 0.4 * k.c;
            if let Some((lo, hi)) = block_span(dx, dy, &k, zc, 4) {
                w.stand(lo.min(w.ground), hi, stuff(zc + k.c));
            }
        }
    }
}

fn tower(w: &mut Work, strata: &Arc<Strata>, m: &Member, needle: bool) {
    let (dx, dy) = (w.x - m.x, w.y - m.y);
    let far = m.r * 1.45 + m.h / 0.5 + 100.0;
    if dx * dx + dy * dy > far * far {
        return;
    }
    // judgment: the outline's bays and headlands, the fluting, and the joints the cliff falls back along
    let k = 0.75 * m.r + 14.0;
    let wx = fbm(w.x / k, w.y / k, m.seed) * m.r * 0.55;
    let wy = fbm(w.x / k + 31.7, w.y / k - 11.3, m.seed ^ 5) * m.r * 0.55;
    let flute = (m.r * 0.14).min(7.0);
    let mut rr = (dx + wx).hypot(dy + wy) + flute * (1.6 * noise(w.x / 13.0, w.y / 13.0, m.seed ^ 7).abs() - 0.5);
    let (js, jc) = m.yaw.sin_cos();
    for (along, gap) in [(dx * jc + dy * js, 31.0), (-dx * js + dy * jc, 47.0)] {
        let f = (along / gap + 0.4 * noise(along / 55.0, 0.5, m.seed)).rem_euclid(1.0);
        if f < 0.09 {
            rr += flute * 1.4 * (1.0 - (f / 0.045 - 1.0).abs());
        }
    }
    let d = rr - m.r;
    let mut h = profile(strata, m.h, if needle { 1.8 * d } else { d });
    if h < m.h - 1.0 {
        // gullies down the talus
        let n = dx.hypot(dy).max(1.0);
        let round = (m.r + 70.0) / 24.0;
        let g = 1.0 - noise(dx / n * round, dy / n * round + d / 160.0, m.seed ^ 11).abs();
        h -= g.powi(4) * 9.0 * ((m.h - h) / 45.0).min(1.0) * (h / m.h).clamp(0.0, 1.0);
    } else {
        h += 2.2 * fbm(w.x / 60.0, w.y / 60.0, m.seed ^ 13) - 2.0 * smooth((d + 12.0) / 12.0) * noise(w.x / 9.0, w.y / 9.0, m.seed ^ 17).abs();
    }
    let foot = m.foot(w.v);
    w.stand(w.ground, foot + h, Stuff::Beds(strata.clone(), foot + m.h));
    // blocks fallen from the cap, lying down the talus and out onto the flat
    let run = m.h / 0.6;
    if !needle && d > 0.2 * run && d < run + 90.0 {
        let cap = strata.beds[0];
        let edge = (m.x, m.y, m.r);
        scatter(
            w,
            17.0,
            m.seed ^ 23,
            (0.8, 6.5),
            &|cx, cy| {
                let out = (cx - edge.0).hypot(cy - edge.1) - edge.2;
                if out < 0.35 * run { 0.1 } else { 0.5 * (1.0 - (out - 0.35 * run) / (0.65 * run + 90.0)).max(0.0) }
            },
            &|top| Stuff::Beds(strata.clone(), top + 0.4 * cap.thick),
        );
    }
}

fn fin(w: &mut Work, strata: &Arc<Strata>, m: &Member, thick: f64, hole: Option<(f64, f64, f64)>) {
    let (dx, dy) = (w.x - m.x, w.y - m.y);
    let (s, c) = m.yaw.sin_cos();
    let (u, n) = (dx * c + dy * s, -dx * s + dy * c);
    if u.abs() > m.r + 6.0 || n.abs() > 1.2 * thick + 16.0 {
        return;
    }
    let n = n + 4.5 * fbm(u / 38.0, 0.3, m.seed);
    let end = 1.0 - (u.abs() / m.r).powi(4);
    if end <= 0.0 {
        return;
    }
    // judgment: round ends and shoulders, a ragged crest, walls that swell and pinch, cracks down the cross joints
    let mut crest = m.h * end.sqrt() * (0.86 + 0.14 * noise(u / 17.0, 0.0, m.seed ^ 3)) + 2.6 * noise(u / 5.0, 2.0, m.seed ^ 4);
    // the span over an opening is still whole: at least nine metres of rock above it
    let over = hole.is_some_and(|(u0, a, _)| (u - u0).abs() < 0.9 * a);
    if let Some((u0, a, rise)) = hole
        && (u - u0).abs() < 1.15 * a
    {
        crest = crest.max(rise + 10.0 + 1.5 * noise(u / 6.0, 4.0, m.seed ^ 14));
    }
    let half = 0.5 * thick * (1.0 + 0.3 * noise(u / 14.0, 7.0, m.seed ^ 5));
    let crack = (u / 23.0 + 0.5 * noise(u / 31.0, 1.0, m.seed ^ 6)).rem_euclid(1.0);
    let crack = if crack < 0.1 && !over { 1.0 - (crack / 0.05 - 1.0).abs() } else { 0.0 };
    let foot = m.foot(w.v);
    let top_h = foot + m.h;
    let open = hole.and_then(|(u0, a, rise)| {
        let t = (u - u0) / a;
        (t.abs() < 1.0).then(|| foot + rise * (1.0 - t * t).powf(0.55) + 2.2 * fbm(u / 7.0, n / 7.0, m.seed ^ 8))
    });
    if n.abs() < 1.6 * half {
        // up the wall: hard beds stand out as ledges, soft ones are cut back, and the foot spreads
        let lo = open.map_or(w.ground, |o| o.max(w.ground));
        let hi = foot + crest;
        let mut from: Option<f64> = None;
        let mut z = lo;
        loop {
            let up = z - foot;
            let bed = strata.bed((top_h - z).max(0.0));
            let hard = if bed.rise > 5.0 { 1.18 } else if bed.rise > 1.0 { 0.92 } else { 0.74 };
            let spread = 0.75 * (1.0 - up / 11.0).max(0.0);
            let shoulder = 1.0 - 0.55 * smooth((up - crest + 9.0) / 9.0);
            let wide = half * (hard + spread + 0.28 * fbm(u / 8.0, z / 6.0, m.seed ^ 11) - 0.45 * crack) * shoulder;
            let inside = z <= hi && n.abs() < wide;
            match (inside, from) {
                (true, None) => from = Some(z),
                (false, Some(a)) => {
                    if z - a > 0.9 {
                        w.stand(a, z - 0.4, Stuff::Beds(strata.clone(), top_h));
                    }
                    from = None;
                }
                _ => {}
            }
            if z > hi {
                break;
            }
            z += 0.8;
        }
    }
    // fallen slabs banked against the walls
    if open.is_none() && n.abs() >= half && n.abs() < half + 11.0 {
        let bank = (half + 11.0 - n.abs()) * (0.45 + 0.35 * noise(u / 6.0, n / 6.0, m.seed ^ 9)) * end;
        w.stand(w.ground, w.ground + bank, Stuff::Beds(strata.clone(), w.ground + bank + 3.0));
    }
}

fn hoodoos(w: &mut Work, site: &Site, strata: &Arc<Strata>) {
    let f = &site.members[0];
    let out = (w.x - f.x).hypot(w.y - f.y) / f.r;
    if out >= 1.05 {
        return;
    }
    // one pile of beds through the whole field: the same ledges at the same height on every pillar
    let top_z = f.foot(w.v) + 1.35 * f.h + 6.0;
    // the badland the pillars stand on: low sharp ridges between gullies
    let swell = (1.0 - out * out).max(0.0);
    let gully = (1.0 - noise(w.x / 31.0 + 0.7 * noise(w.x / 19.0, w.y / 19.0, f.seed ^ 61), w.y / 31.0, f.seed ^ 60).abs()).powi(2);
    let ridge = (0.26 * f.h) * swell * (0.15 + 0.85 * gully) * (0.7 + 0.5 * fbm(w.x / 90.0, w.y / 90.0, f.seed ^ 62)) - 0.6;
    if ridge > 0.3 {
        w.stand(w.ground, w.ground + ridge, Stuff::Beds(strata.clone(), top_z));
    }
    // judgment: a pillar in most 11 m squares of the field's thick, standing in clumps and rows
    let grid = 11.0;
    let (gi, gj) = ((w.x / grid).floor() as i64, (w.y / grid).floor() as i64);
    for j in gj - 1..=gj + 1 {
        for i in gi - 1..=gi + 1 {
            let cx = (i as f64 + 0.15 + 0.7 * unit(i, j, f.seed ^ 1)) * grid;
            let cy = (j as f64 + 0.15 + 0.7 * unit(i, j, f.seed ^ 2)) * grid;
            let (dx, dy) = (w.x - cx, w.y - cy);
            if dx.abs() > 10.0 || dy.abs() > 10.0 {
                continue;
            }
            let away = (cx - f.x).hypot(cy - f.y) / f.r;
            let clump = (0.45 + 1.9 * fbm(cx / 75.0, cy / 75.0, f.seed ^ 9)).clamp(0.0, 1.0);
            if away >= 1.0 || unit(i, j, f.seed) > 1.05 * (1.0 - away * away) * clump {
                continue;
            }
            let tall = unit(i, j, f.seed ^ 3);
            let h = 3.0 + 1.25 * f.h * tall * tall * (1.0 - 0.45 * away) * clump.max(0.5) + 3.0 * unit(i, j, f.seed ^ 8);
            let r0 = (1.05 + 0.095 * h * (0.5 + unit(i, j, f.seed ^ 4))).min(4.3);
            // lopsided in plan: a pillar is what two crossing sets of joints left
            let lean = 0.55 * noise(dx / 2.6 + cx, dy / 2.6 + cy, f.seed ^ 12) + 0.3 * noise(w.x / 1.3, w.y / 1.3, f.seed);
            let rho = dx.hypot(dy) * (1.0 + 0.22 * lean) + lean;
            if rho > 2.7 * r0 {
                continue;
            }
            let foot = w.v.ground_m(cx, cy) - 0.8;
            let capped = unit(i, j, f.seed ^ 5) < 0.55;
            let radius = |z: f64| {
                let t = z / h;
                // the harder beds bulge and the soft ones are cut in
                let bed = strata.bed((top_z - foot - z).max(0.0));
                let hard = if bed.rise > 5.0 { 1.22 } else if bed.rise > 1.0 { 0.92 } else { 0.68 };
                let mut r = r0 * (1.25 - 0.8 * t) * hard;
                if z < 4.0 {
                    r *= 1.0 + (4.0 - z) * 0.3;
                }
                if capped && t > 0.87 {
                    r = r0 * 0.95 + 0.35;
                } else if t > 0.8 {
                    r *= 1.0 - 2.5 * (t - 0.8);
                }
                r
            };
            let mut lo: Option<f64> = None;
            let mut z = 0.0;
            while z <= h + 0.5 {
                let inside = z <= h && rho <= radius(z);
                match (inside, lo) {
                    (true, None) => lo = Some(z),
                    (false, Some(a)) => {
                        w.stand(foot + a, foot + z - 0.25, Stuff::Beds(strata.clone(), top_z));
                        lo = None;
                    }
                    _ => {}
                }
                z += 0.5;
            }
        }
    }
}

fn tors(w: &mut Work, site: &Site, strata: &Arc<Strata>) {
    for m in &site.members {
        let Shape::Stack(blocks) = &m.shape else { continue };
        let (dx, dy) = (w.x - m.x, w.y - m.y);
        if dx.abs() > m.r || dy.abs() > m.r {
            continue;
        }
        let foot = m.seat(w.v);
        for k in blocks {
            if let Some((lo, hi)) = block_span(dx - k.dx, dy - k.dy, k, foot + k.dz, 6) {
                // the face of a block weathers into knobs and hollows
                let knob = 0.35 * noise(w.x / 2.3, w.y / 2.3, m.seed);
                w.stand(lo, hi + knob, Stuff::Beds(strata.clone(), foot + m.h + 4.0));
            }
        }
    }
    // the clitter: boulders thickest near the stacks and thinning out over the field
    let stacks: Vec<(f64, f64)> = site.members.iter().map(|m| (m.x, m.y)).collect();
    let (sx, sy, reach, seed) = (site.x, site.y, site.reach, site.seed);
    let top = |zt: f64| Stuff::Beds(strata.clone(), zt + 2.0);
    scatter(
        w,
        10.5,
        seed ^ 31,
        (0.6, 4.2),
        &|cx, cy| {
            let near = stacks.iter().map(|&(a, b)| (cx - a).hypot(cy - b)).fold(f64::INFINITY, f64::min);
            let field = (1.0 - ((cx - sx).hypot(cy - sy) / reach).powi(2)).max(0.0);
            let streams = (0.4 + 1.6 * fbm(cx / 70.0, cy / 70.0, seed ^ 33)).clamp(0.0, 1.0);
            0.75 * (-near / 55.0).exp() + 0.35 * field * streams
        },
        &top,
    );
}

fn dunes(w: &mut Work, site: &Site) {
    let f = &site.members[0];
    let (wx, wy) = site.wind;
    let open = quiet(&w.v.s, w.x, w.y);
    if open <= 0.0 {
        return;
    }
    let away = (w.x - f.x).hypot(w.y - f.y) / f.r + 0.3 * fbm(w.x / 420.0, w.y / 420.0, f.seed ^ 2);
    let sea = smooth((1.0 - away) * 2.6);
    if sea > 0.0 {
        let (s, t) = (w.x * wx + w.y * wy, -w.x * wy + w.y * wx);
        // judgment: crests 190 m apart that wander across the wind; a long back and a slip face at the sand's repose
        let lambda = 190.0;
        let sw = s + 60.0 * fbm(t / 240.0, s / 700.0, f.seed) + 24.0 * noise(t / 62.0, s / 170.0, f.seed ^ 3);
        let saw = |p: f64| {
            let q = p.rem_euclid(1.0);
            if q < 0.82 { (q / 0.82).powf(1.55) } else { 1.0 - (q - 0.82) / 0.18 }
        };
        let swell = 0.5 + 0.5 * noise(t / 150.0, 3.1 * (sw / lambda).floor(), f.seed ^ 4);
        let big = f.h * sea * (0.35 + 0.65 * swell) * saw(sw / lambda);
        let small = 2.2 * sea * saw((sw + 0.35 * t + 9.0 * noise(t / 21.0, s / 40.0, f.seed ^ 6)) / 34.0);
        w.sand = w.sand.max(open * (big + small));
    }
    // the great star dunes, where the wind's turning heaps the sand
    for m in &site.members[1..] {
        let (dx, dy) = (w.x - m.x, w.y - m.y);
        let rho = dx.hypot(dy);
        if rho >= m.r {
            continue;
        }
        let th = dy.atan2(dx) + 0.55 * (rho / 85.0 + m.yaw).sin() * (rho / m.r);
        let arm = (1.5 * (th - m.yaw)).cos().abs().powi(3);
        let reach = m.r * (0.36 + 0.64 * arm);
        let t = (1.0 - rho / reach).max(0.0);
        w.sand = w.sand.max(open * (m.h * t.powf(1.5) + 1.1 * t.min(0.2) * (rho / 7.0).sin()));
    }
}

/// The distance from a point to the edge of the dried mud's polygon it lies in, m.
fn polygon_edge(x: f64, y: f64, side: f64, seed: u32) -> f64 {
    let (gi, gj) = ((x / side).floor() as i64, (y / side).floor() as i64);
    let (mut a, mut b) = (f64::INFINITY, f64::INFINITY);
    for j in gj - 1..=gj + 1 {
        for i in gi - 1..=gi + 1 {
            let cx = (i as f64 + 0.15 + 0.7 * unit(i, j, seed)) * side;
            let cy = (j as f64 + 0.15 + 0.7 * unit(i, j, seed ^ 1)) * side;
            let d = (x - cx).hypot(y - cy);
            if d < a {
                (a, b) = (d, a);
            } else if d < b {
                b = d;
            }
        }
    }
    0.5 * (b - a)
}

fn salt(w: &mut Work, site: &Site) {
    let seed = site.members[0].seed;
    let reach = site.members.iter().map(|f| (w.x - f.x).hypot(w.y - f.y) / f.r).fold(f64::INFINITY, f64::min);
    let away = reach + 0.28 * fbm(w.x / 380.0, w.y / 380.0, seed ^ 2);
    if away >= 1.0 {
        return;
    }
    // round a lake the flat lies at the water's edge; in a dry floor, at the level the washed mud has filled it to
    // (judgment: two fifths of the floor's ground lies under it)
    let level = if site.table < 1.0e8 {
        site.table + 0.5
    } else {
        *site.level.get_or_init(|| {
            let mut g: Vec<f64> = site.members.iter().flat_map(|f| [(0.0, 0.0), (0.4, 0.0), (-0.4, 0.0), (0.0, 0.4), (0.0, -0.4)].map(|(a, b)| w.v.ground_m(f.x + a * f.r, f.y + b * f.r))).collect();
            g.sort_by(f64::total_cmp);
            g[g.len() * 2 / 5] + 0.5
        })
    };
    // flat where the ground is near the level, easing into the land as it is at the rim, round hills and into deep
    // holes (no step at any edge); a lake or the sea stays water
    let hold = smooth((level + 5.0 - w.ground) / 3.0) * smooth((w.ground - level + 14.0) / 6.0) * smooth((1.0 - away) * 7.0);
    if hold <= 0.02 || w.water - w.ground > 1.5 {
        return;
    }
    // judgment: plates about 9 m across (a playa's are a few metres; larger to be seen at a metre's voxel), edges 0.4 m up
    let e = polygon_edge(w.x, w.y, 9.5, seed ^ 7);
    let ridge = (-(e / 0.75).powi(2)).exp();
    let top = level + 0.42 * ridge + 0.05 * noise(w.x / 3.0, w.y / 3.0, seed ^ 8);
    let damp = 2.2 * fbm(w.x / 230.0, w.y / 230.0, seed ^ 9) - 0.75 + 3.0 * (away - 0.72).max(0.0);
    let damp = damp + 1.6 * (0.8 - hold).max(0.0);
    let shade = if damp > 0.0 { -(damp.min(1.0)) * (1.0 - 0.6 * ridge) } else { ridge };
    let top = w.ground + (top - w.ground) * hold;
    let lo = w.ground.min(top - 0.5);
    w.cut = w.cut.min(lo);
    w.stand(lo, top, Stuff::Salt(shade as f32));
}

/// A sink: round, `r` from the middle to the wall, `depth` down; a collapse has walls that overhang.
#[allow(clippy::too_many_arguments)]
fn pit(w: &mut Work, cx: f64, cy: f64, r: f64, depth: f64, collapse: bool, table: f64, seed: u32) {
    let (dx, dy) = (w.x - cx, w.y - cy);
    if dx.abs() > 1.6 * r || dy.abs() > 1.6 * r {
        return;
    }
    let rho = dx.hypot(dy) + 0.24 * r * fbm(w.x / (0.7 * r + 6.0), w.y / (0.7 * r + 6.0), seed);
    if rho >= 1.3 * r {
        return;
    }
    let rim = w.v.ground_m(cx, cy);
    let floor = rim - depth;
    let water = rim - table;
    if collapse {
        if rho < r {
            // the fallen roof heaped on the floor, highest under the walls
            let heap = depth * 0.16 * (rho / r).powi(5) + 2.4 * noise(w.x / 7.0, w.y / 7.0, seed ^ 3).abs();
            let z = floor + heap;
            if z < w.ground {
                w.cut = w.cut.min(z);
                if water > z + 0.8 {
                    w.pool = w.pool.max(water);
                }
            }
        } else if rho < 1.22 * r {
            let t = (rho - r) / (0.22 * r);
            let roof = rim - 4.0 - depth * 0.55 * t * t;
            let lo = floor + depth * 0.2 * t;
            if roof > lo + 2.0 && roof < w.ground - 2.5 {
                if water > lo {
                    w.voids.push((lo, water.min(roof), true));
                }
                if roof > water {
                    w.voids.push((lo.max(water), roof, false));
                }
            }
        }
    } else if rho < r {
        let z = rim - depth * (1.0 - (rho / r).powi(2)).powf(0.8);
        if z < w.ground {
            w.cut = w.cut.min(z);
            if water > z + 0.8 {
                w.pool = w.pool.max(water);
            }
        }
    }
}

fn sinks(w: &mut Work, site: &Site) {
    for m in &site.members[1..] {
        pit(w, m.x, m.y, m.r, m.h, true, site.table, m.seed);
    }
    let f = &site.members[0];
    let grid = 125.0;
    let (gi, gj) = ((w.x / grid).floor() as i64, (w.y / grid).floor() as i64);
    for j in gj - 1..=gj + 1 {
        for i in gi - 1..=gi + 1 {
            let cx = (i as f64 + 0.15 + 0.7 * unit(i, j, f.seed ^ 1)) * grid;
            let cy = (j as f64 + 0.15 + 0.7 * unit(i, j, f.seed ^ 2)) * grid;
            let away = (cx - f.x).hypot(cy - f.y) / f.r;
            if away >= 1.0 || unit(i, j, f.seed) > 0.55 * (1.0 - away * away) || site.members[1..].iter().any(|m| (cx - m.x).hypot(cy - m.y) < 1.8 * m.r) {
                continue;
            }
            // judgment: most are soup bowls of solution; one in four a roof fallen in
            let r = 9.0 + 42.0 * unit(i, j, f.seed ^ 3).powi(2);
            let collapse = unit(i, j, f.seed ^ 4) < 0.25;
            let depth = if collapse { r * (0.55 + 0.5 * unit(i, j, f.seed ^ 5)) } else { r * (0.2 + 0.2 * unit(i, j, f.seed ^ 5)) };
            pit(w, cx, cy, r, depth, collapse, site.table, f.seed ^ (i as u32).wrapping_mul(31) ^ j as u32);
        }
    }
}

fn cone(w: &mut Work, m: &Member, breach: f64, flow: bool) {
    let (dx, dy) = (w.x - m.x, w.y - m.y);
    let rho = dx.hypot(dy) + 0.07 * m.r * fbm(w.x / (0.45 * m.r), w.y / (0.45 * m.r), m.seed);
    if rho < 1.08 * m.r {
        let rc = 0.23 * m.r;
        let turn = ((dy.atan2(dx) - breach + PI).rem_euclid(TAU) - PI).abs();
        let gap = smooth(1.0 - turn / 0.75);
        let rim = m.h * (1.0 - 0.42 * gap + 0.05 * noise(dx / 25.0, dy / 25.0, m.seed ^ 2));
        let hh = if rho >= rc {
            let t = ((m.r - rho) / (m.r - rc)).clamp(0.0, 1.0);
            let n = dx.hypot(dy).max(1.0);
            let g = 1.0 - noise(dx / n * 11.0, dy / n * 11.0, m.seed ^ 3).abs();
            rim * t.powf(1.16) - g.powi(5) * 0.07 * m.h * 4.0 * t * (1.0 - t)
        } else {
            let hole = 0.34 * m.h * (1.0 - (rho / rc).powi(2));
            (m.h - hole).min(rim) - 0.5 * noise(w.x / 6.0, w.y / 6.0, m.seed ^ 4).abs()
        };
        let foot = m.foot(w.v);
        w.stand(w.ground, foot + hh, Stuff::Cinder(foot, m.h));
    }
    if !flow {
        return;
    }
    // the lava that broke out of the low side: a tongue of clinker with steep edges
    let (s, c) = breach.sin_cos();
    let (u, n) = (dx * c + dy * s, -dx * s + dy * c);
    if u > 0.55 * m.r && u < 3.4 * m.r {
        let t = u / (3.4 * m.r);
        let mid = 0.65 * m.r * fbm(u / (1.1 * m.r), 0.7, m.seed ^ 5) * t * 2.0;
        let half = m.r * (0.18 + 0.34 * t) * (1.0 + 0.4 * fbm(u / 60.0, n / 60.0, m.seed ^ 6)) * smooth((1.0 - t) * 4.0);
        let in_by = half - (n - mid).abs();
        if in_by > 0.0 {
            let thick = 11.0 * (1.0 - 0.45 * t);
            let h = thick * smooth(in_by / 9.0) + 2.6 * noise(w.x / 5.5, w.y / 5.5, m.seed ^ 7).abs() + 1.1 * noise(w.x / 2.4, w.y / 2.4, m.seed ^ 8) + 2.0 * smooth(1.0 - (in_by - 9.0).abs() / 6.0);
            w.stand(w.ground, w.ground + h * quiet(&w.v.s, w.x, w.y), Stuff::Lava);
        }
    }
}

fn terraces(w: &mut Work, m: &Member) {
    let (dx, dy) = (w.x - m.x, w.y - m.y);
    if dx.abs() > 1.5 * m.r || dy.abs() > 1.5 * m.r {
        return;
    }
    let (ex, ey, spring) = m.fan(w.v);
    let (s, t) = (dx * ex + dy * ey, -dx * ey + dy * ex);
    if !(-60.0..=m.r).contains(&s) {
        return;
    }
    let half = (46.0 + 0.55 * s.max(0.0)) * (1.0 + 0.3 * fbm(s / 55.0, t / 55.0, m.seed ^ 1)) * smooth((s + 60.0) / 45.0);
    let q = t / half.max(1.0);
    if q.abs() >= 1.0 {
        return;
    }
    // judgment: an apron of travertine up to 16 m thick at the spring, thinning down its run; rimstone dams 1.7 m
    // apart in height that follow its contours, their lips lobed
    let step = 1.7;
    let thick = 16.0 * (1.0 - (s.max(0.0) / m.r)).powf(1.25) * (1.0 - q.powi(4)) * smooth((s + 60.0) / 40.0);
    let lobe = 1.7 * fbm(w.x / 30.0, w.y / 30.0, m.seed ^ 2) + 0.6 * noise(w.x / 10.0, w.y / 10.0, m.seed ^ 3);
    let surface = w.ground + thick + lobe;
    let stain = (0.15 + 1.5 * noise(t / 9.0, s / 80.0, m.seed ^ 4) + 0.15 * noise(w.x / 3.0, w.y / 3.0, m.seed)).clamp(0.0, 1.0) as f32;
    // the spring itself: a deep round pool on top of its own mound
    let eye = dx.hypot(dy);
    let head = spring + 18.0;
    if eye < 20.0 {
        if eye < 14.0 {
            let floor = head - 1.0 - 8.0 * (1.0 - (eye / 14.0).powi(2));
            w.cut = w.cut.min(floor.min(w.ground));
            w.stand(w.ground.min(floor - 1.0), floor, Stuff::Sinter(0.8));
            w.pool = w.pool.max(head - 0.6);
        } else {
            w.stand(w.ground, head - 0.35 * (eye - 15.0).abs(), Stuff::Sinter(0.45 + 0.4 * stain));
        }
        return;
    }
    if thick < 0.8 {
        return;
    }
    let k = (surface / step).floor();
    let f = surface / step - k;
    let crest = (k + 1.0) * step;
    let dam = f < 0.22 || q.abs() > 0.93;
    let top = if dam { crest } else { crest - 0.95 };
    w.stand(w.ground, top.max(w.ground + 0.15), Stuff::Sinter(if dam { 0.2 * stain } else { stain }));
    if !dam {
        w.pool = w.pool.max(crest - 0.16);
    }
}

// ── placing ─────────────────────────────────────────────────────────────

fn cell_of(x: f64, y: f64) -> (i32, i32) {
    (((x / CELL_M).floor() as i32).clamp(0, W - 1), ((y / CELL_M).floor() as i32).clamp(0, H - 1))
}

fn each_near(cx: i32, cy: i32, ring: i32) -> impl Iterator<Item = (i32, i32)> {
    (cy - ring..=cy + ring).flat_map(move |y| (cx - ring..=cx + ring).map(move |x| (x.clamp(0, W - 1), y.clamp(0, H - 1))))
}

/// Land, clear of seas, lakes and the larger rivers.
fn clear(s: &Settings, cx: i32, cy: i32, ring: i32) -> bool {
    each_near(cx, cy, ring).all(|(x, y)| {
        let c = s.cell(x, y);
        c.water == Water::Land && c.river < RIVER && c.height > 6
    })
}

fn relief(s: &Settings, cx: i32, cy: i32, ring: i32) -> f64 {
    let (lo, hi) = each_near(cx, cy, ring).fold((i16::MAX, i16::MIN), |(lo, hi), (x, y)| {
        let h = s.cell(x, y).height;
        (lo.min(h), hi.max(h))
    });
    f64::from(hi) - f64::from(lo)
}

/// 1 on open land, easing to 0 toward a sea, a lake or a river's cell: what spreads far (sand, lava) stops there.
fn quiet(s: &Settings, x: f64, y: f64) -> f64 {
    let (fx, fy) = (x / CELL_M - 0.5, y / CELL_M - 0.5);
    let (ax, ay) = (fx.floor() as i32, fy.floor() as i32);
    let (tx, ty) = (fx - fx.floor(), fy - fy.floor());
    let q: f64 = [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)].iter().map(|&(a, b, w)| if clear(s, (ax + a).clamp(0, W - 1), (ay + b).clamp(0, H - 1), 0) { w } else { 0.0 }).sum();
    smooth((q - 0.45) / 0.5)
}

/// Rain over what the air could drink.
fn wetness(s: &Settings, cx: i32, cy: i32) -> f64 {
    let c = s.cell(cx, cy);
    f64::from(c.rain) / f64::from(c.thirst.max(1))
}

impl Landforms {
    pub fn new(s: &Settings) -> Landforms {
        let mut sites: Vec<Site> = Vec::new();
        let seed = s.roll ^ 0x0a17_f0e5;
        // the way the wind blows over the map (east +x, south +y)
        let wind = match s.air.from {
            0 => (1.0, 0.0),
            1 => (-1.0, 0.0),
            2 => (0.0, 1.0),
            _ => (0.0, -1.0),
        };
        let blank = |kind: Kind, x: f64, y: f64, seed: u32| Site { kind, x, y, reach: 0.0, height: 0.0, rock: Rock::Basalt, seed, strata: None, members: Vec::new(), wind, table: 1.0e9, level: OnceLock::new() };
        let taken = |sites: &[Site], x: f64, y: f64, r: f64| sites.iter().any(|o| (o.x - x).hypot(o.y - y) < 0.75 * (o.reach.min(1400.0) + r));
        let (lw, lh) = ((f64::from(W) * CELL_M / LATTICE_M) as i64, (f64::from(H) * CELL_M / LATTICE_M) as i64);

        // ── by the vents: cinder cones and the hot springs round them ──
        for (n, vent) in s.vents.iter().enumerate() {
            let (cx, cy) = (i32::from(vent.tile.0), i32::from(vent.tile.1));
            let mut d = Dice(seed ^ 0xc0de ^ n as u32, 0);
            // the vent's cell, or the nearest dry one beside it
            let Some((cx, cy)) = [0, 1, 2, 3].iter().flat_map(|&r| each_near(cx, cy, r)).find(|&(x, y)| clear(s, x, y, 1)) else { continue };
            let (x, y) = ((f64::from(cx) + d.between(0.3, 0.7)) * CELL_M, (f64::from(cy) + d.between(0.3, 0.7)) * CELL_M);
            if !taken(&sites, x, y, 700.0) {
                let mut site = blank(Kind::Cones, x, y, d.0);
                // judgment: one great cone and a scatter of small ones, as cinder fields come; sides at the clinker's repose
                let r = d.between(280.0, 520.0);
                let h = r * d.between(0.44, 0.52);
                let breach = d.between(0.0, TAU);
                site.members.push(Member::new(x, y, r, h, d.0 ^ 1, breach, Shape::Cone { breach, flow: true }));
                let few = 2 + (d.next() * 5.0) as usize;
                for k in 0..few {
                    let (a, off) = (d.between(0.0, TAU), r + d.between(150.0, 1300.0));
                    let (px, py) = (x + off * a.cos(), y + off * a.sin());
                    if !clear(s, cell_of(px, py).0, cell_of(px, py).1, 0) {
                        continue;
                    }
                    let r2 = d.between(70.0, 190.0);
                    site.members.push(Member::new(px, py, r2, r2 * d.between(0.4, 0.5), d.0 ^ (k as u32 + 2), 0.0, Shape::Cone { breach: d.between(0.0, TAU), flow: false }));
                }
                site.height = h;
                site.reach = site.members.iter().map(|m| (m.x - x).hypot(m.y - y) + 1.2 * m.r).fold(3.5 * r, f64::max) + 30.0;
                sites.push(site);
            }
            // springs: where the heated water comes out low on the flanks
            // judgment: at one vent in three, so a terrace is a find
            let mut found = 0;
            for k in 0..40 {
                if found >= usize::from(n % 3 == 0) {
                    break;
                }
                let (a, off) = (d.between(0.0, TAU), d.between(1200.0, 5200.0));
                let (px, py) = (x + off * a.cos(), y + off * a.sin());
                let (qx, qy) = cell_of(px, py);
                if !clear(s, qx, qy, 1) || relief(s, qx, qy, 1) < if k < 25 { 40.0 } else { 0.0 } || taken(&sites, px, py, 400.0) {
                    continue;
                }
                let mut site = blank(Kind::Terraces, px, py, d.0 ^ k);
                let len = d.between(280.0, 520.0);
                site.members.push(Member::new(px, py, len, len * 0.2, d.0 ^ k ^ 9, a, Shape::Fan));
                site.height = len * 0.2;
                site.reach = 1.15 * len + 40.0;
                site.rock = Rock::Limestone;
                sites.push(site);
                found += 1;
            }
        }

        // ── closed basins: salt pans ──
        // the hollows of dry country the geology itself marks (`Water::Playa`), joined where they touch
        let mut seen = vec![false; (W * H) as usize];
        let mut pans: Vec<Vec<(i32, i32)>> = Vec::new();
        for y in 0..H {
            for x in 0..W {
                let salty = |x: i32, y: i32| {
                    let c = s.cell(x, y);
                    c.water == Water::Playa || (c.water == Water::Land && (c.cover == Cover::SaltPan || c.soil == Soil::Salt))
                };
                if seen[(y * W + x) as usize] || !salty(x, y) {
                    continue;
                }
                let (mut open, mut cells) = (vec![(x, y)], Vec::new());
                seen[(y * W + x) as usize] = true;
                while let Some((a, b)) = open.pop() {
                    cells.push((a, b));
                    for (c, d) in each_near(a, b, 1) {
                        if !seen[(d * W + c) as usize] && salty(c, d) && cells.len() < 60 {
                            seen[(d * W + c) as usize] = true;
                            open.push((c, d));
                        }
                    }
                }
                pans.push(cells);
            }
        }
        // and the low floors of dry craters and dry sinks
        for c in &s.craters {
            let (cx, cy) = (i32::from(c.tile.0), i32::from(c.tile.1));
            if wetness(s, cx, cy) < DRYLAND {
                pans.push(vec![(cx, cy)]);
            }
        }
        for y in 2..H - 2 {
            for x in 2..W - 2 {
                let c = s.cell(x, y);
                if c.water == Water::Land && c.river < RIVER && wetness(s, x, y) < DRYLAND && each_near(x, y, 1).all(|(a, b)| (a, b) == (x, y) || s.cell(a, b).height > c.height) {
                    pans.push(vec![(x, y)]);
                }
            }
        }
        for (n, cells) in pans.iter().enumerate() {
            let mid = |c: &(i32, i32)| ((f64::from(c.0) + 0.5) * CELL_M, (f64::from(c.1) + 0.5) * CELL_M);
            let (mut x, mut y) = cells.iter().map(mid).fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
            (x, y) = (x / cells.len() as f64, y / cells.len() as f64);
            if taken(&sites, x, y, 600.0) {
                continue;
            }
            let mut d = Dice(seed ^ 0x5a17 ^ n as u32, 0);
            let mut site = blank(Kind::SaltPan, x, y, d.0);
            for c in cells {
                let (px, py) = mid(c);
                let r = if cells.len() == 1 { d.between(650.0, 1100.0) } else { d.between(800.0, 1000.0) };
                site.members.push(Member::new(px, py, r, 1.4, d.0 ^ 1, 0.0, Shape::Field));
            }
            let (cx, cy) = cells[0];
            if s.cell(cx, cy).water == Water::Lake {
                site.table = f64::from(s.cell(cx, cy).level);
            }
            site.height = 1.0;
            site.reach = site.members.iter().map(|m| (m.x - x).hypot(m.y - y) + 1.3 * m.r).fold(0.0, f64::max);
            site.rock = Rock::Salt;
            sites.push(site);
        }

        // ── the open country, square by square ──
        for j in 0..lh {
            for i in 0..lw {
                let mut d = Dice(seed ^ (bits(i, j, seed) as u32), 0);
                let (x, y) = ((i as f64 + d.between(0.15, 0.85)) * LATTICE_M, (j as f64 + d.between(0.15, 0.85)) * LATTICE_M);
                let (cx, cy) = cell_of(x, y);
                if !clear(s, cx, cy, 1) {
                    continue;
                }
                let cell = s.cell(cx, cy);
                let wet = wetness(s, cx, cy);
                let dry = wet < DRYLAND;
                let rise = relief(s, cx, cy, 2);
                let column = runs(s, cx, cy);
                let surface = s.rock_under(cx, cy, 2);
                // judgment: each region some 34 km across has its own iron and its own stature
                let region = ((x / 34_000.0).floor() as i64, (y / 34_000.0).floor() as i64);
                let hue = 2.0 * unit(region.0, region.1, seed ^ 0x4e) - 0.8;
                let stature = 0.75 + 0.65 * unit(region.0, region.1, seed ^ 0x57);

                let cap = (rise < 240.0 && clear(s, cx, cy, 2)).then(|| cap_of(&column)).flatten();
                let wall = column.iter().position(|b| matches!(b.0, Rock::Sandstone | Rock::Limestone) && b.1 < 45.0 && b.2 >= 22.0);
                let soft = column.iter().position(|b| matches!(b.0, Rock::Shale | Rock::Tuff | Rock::Chalk | Rock::Sandstone | Rock::Breccia) && b.1 < 45.0 && b.2 >= 8.0);
                let hard = matches!(surface, Rock::Granite | Rock::Gneiss | Rock::Quartzite | Rock::Seafloor);
                let lime = column.iter().any(|b| matches!(b.0, Rock::Limestone | Rock::Chalk) && b.1 < 12.0 && b.2 >= 25.0);
                let sandy = cell.soil == Soil::Sand || cell.cover == Cover::Desert || each_near(cx, cy, 2).any(|(a, b)| s.rock_under(a, b, 2) == Rock::Sandstone);
                let blown = f64::from(cell.wind) / 10.0 >= SAND_WIND;

                // judgment: how often each takes the square when the ground allows it
                let mut can: Vec<(f64, Kind)> = Vec::new();
                // judgment: this world's driest plains take about half what their air could drink: dunes there
                if wet < 0.56 && blown && sandy && rise < 190.0 && clear(s, cx, cy, 1) {
                    can.push((0.5, Kind::Dunes));
                }
                if cap.is_some() {
                    can.push((if dry { 0.34 } else { 0.09 }, Kind::Mesas));
                }
                if wall.is_some() && dry && rise < 260.0 {
                    can.push((0.09, Kind::Arches));
                }
                if soft.is_some() && wet < 0.8 && rise < 260.0 {
                    can.push((if dry { 0.34 } else { 0.09 }, Kind::Hoodoos));
                }
                if hard && rise < 450.0 {
                    can.push((0.38, Kind::Tors));
                }
                if lime && cell.rain >= 380 && rise < 220.0 {
                    can.push((if cell.rain >= 700 { 0.11 } else { 0.04 }, Kind::Sinks));
                }
                let total: f64 = can.iter().map(|c| c.0).sum();
                if total <= 0.0 {
                    continue;
                }
                let mut roll = d.next() * total.max(0.9);
                let Some(kind) = can
                    .iter()
                    .find(|c| {
                        roll -= c.0;
                        roll < 0.0
                    })
                    .map(|c| c.1)
                else {
                    continue;
                };
                let mut site = blank(kind, x, y, d.0);
                site.rock = surface;
                let (ax, ay) = ((f64::from(cx) + 0.5) * CELL_M, (f64::from(cy) + 0.5) * CELL_M);
                match kind {
                    Kind::Mesas => {
                        let first = cap.unwrap_or(0);
                        let h = (d.between(55.0, 150.0) * stature).clamp(45.0, 210.0);
                        let strata = Arc::new(Strata::of(ax, ay, &column, first, h + 60.0, hue, true, d.0));
                        site.rock = column[first].0;
                        let r = 110.0 + 470.0 * d.next().powi(2);
                        let joint = d.between(0.0, PI);
                        site.members.push(Member::new(x, y, r, h, d.0 ^ 1, joint, Shape::Tower { needle: false }));
                        let buttes = 2 + (d.next() * 5.0) as usize;
                        let needles = (d.next() * 4.5) as usize;
                        for k in 0..buttes + needles {
                            let needle = k >= buttes;
                            let (a, off) = (d.between(0.0, TAU), r + h * 0.9 + d.between(40.0, if needle { 320.0 } else { 620.0 }));
                            let (px, py) = (x + off * a.cos(), y + off * a.sin());
                            if !clear(s, cell_of(px, py).0, cell_of(px, py).1, 0) {
                                continue;
                            }
                            let (r2, h2) = if needle { (d.between(7.0, 15.0), h * d.between(0.55, 0.85)) } else { (24.0 + 70.0 * d.next().powi(2), h * d.between(0.68, 1.0)) };
                            site.members.push(Member::new(px, py, r2, h2, d.0 ^ (k as u32 + 3), joint, Shape::Tower { needle }));
                        }
                        site.strata = Some(strata);
                        site.height = h;
                        site.reach = site.members.iter().map(|m| (m.x - x).hypot(m.y - y) + 1.45 * m.r + m.h / 0.5 + 100.0).fold(0.0, f64::max);
                    }
                    Kind::Arches => {
                        let first = wall.unwrap_or(0);
                        let great = d.next() < 0.4;
                        let h = if great { d.between(55.0, 82.0) } else { d.between(26.0, 42.0) };
                        let strata = Arc::new(Strata::of(ax, ay, &column, first, h + 20.0, hue + 0.35, false, d.0));
                        site.rock = column[first].0;
                        let yaw = d.between(0.0, PI);
                        let (nx, ny) = (-yaw.sin(), yaw.cos());
                        // the great arch stands in its own fin, the lesser fins in joint-spaced rank beside it
                        let half = if great { d.between(80.0, 105.0) } else { d.between(55.0, 85.0) };
                        let span = (h * d.between(0.5, 0.66)).min(half * 0.55);
                        let thick = if great { d.between(12.0, 16.0) } else { d.between(7.0, 10.0) };
                        let hole = (d.between(-0.12, 0.12) * half, span, h - d.between(11.0, 14.0));
                        site.members.push(Member::new(x, y, half, h, d.0 ^ 1, yaw, Shape::Fin { thick, hole: Some(hole) }));
                        let few = 2 + (d.next() * 4.0) as usize;
                        let mut off = 0.0;
                        for k in 0..few {
                            off += d.between(34.0, 52.0);
                            let (along, hh) = (d.between(-60.0, 60.0), d.between(16.0, 34.0));
                            let l = d.between(35.0, 100.0);
                            let hole = (d.next() < 0.3).then(|| (d.between(-0.3, 0.3) * l, hh * 0.3, hh * 0.55));
                            let thick = d.between(5.0, 9.0);
                            site.members.push(Member::new(x + nx * off + yaw.cos() * along, y + ny * off + yaw.sin() * along, l, hh, d.0 ^ (k as u32 + 2), yaw, Shape::Fin { thick, hole }));
                        }
                        site.strata = Some(strata);
                        site.height = h;
                        site.reach = off + 220.0;
                    }
                    Kind::Hoodoos => {
                        let first = soft.unwrap_or(0);
                        let h = d.between(11.0, 27.0);
                        let strata = Arc::new(Strata::bedded(ax, ay, &column, first, 1.4 * h + 16.0, hue + 0.4, false, d.0, (1.2, 4.2)));
                        site.rock = column[first].0;
                        let r = d.between(130.0, 360.0);
                        site.members.push(Member::new(x, y, r, h, d.0 ^ 1, 0.0, Shape::Field));
                        site.strata = Some(strata);
                        site.height = h;
                        site.reach = r + 20.0;
                    }
                    Kind::Tors => {
                        let strata = Arc::new(Strata::of(ax, ay, &column, 0, 60.0, 0.0, false, d.0).bare());
                        let joint = d.between(0.0, PI);
                        let stacks = 1 + (d.next() * 4.0) as usize;
                        for k in 0..stacks {
                            let (px, py) = if k == 0 { (x, y) } else { (x + d.between(-170.0, 170.0), y + d.between(-170.0, 170.0)) };
                            // judgment: a tor is the joint blocks left standing when the grit round them washed away
                            let mut blocks = Vec::new();
                            let big = if k == 0 { d.between(8.0, 14.0) } else { d.between(4.5, 9.0) };
                            let piers = 1 + (d.next() * 3.0) as usize;
                            let mut top = 0.0f64;
                            for p in 0..piers {
                                let (ox, oy) = if p == 0 { (0.0, 0.0) } else { (d.between(-1.6, 1.6) * big, d.between(-1.6, 1.6) * big) };
                                let levels = 2 + (d.next() * 4.0) as usize;
                                let mut z = -0.6;
                                let mut a = big * d.between(0.7, 1.0);
                                for _ in 0..levels {
                                    let c = d.between(1.4, 3.3) * (big / 10.0).max(0.7);
                                    blocks.push(Blk { dx: ox + d.between(-1.2, 1.2), dy: oy + d.between(-1.2, 1.2), dz: z + c * 0.92, a, b: a * d.between(0.55, 0.9), c, yaw: joint + d.between(-0.14, 0.14) });
                                    z += 1.78 * c;
                                    a *= d.between(0.72, 0.96);
                                }
                                top = top.max(z);
                            }
                            site.members.push(Member::new(px, py, 3.2 * big + 6.0, top, d.0 ^ (k as u32 + 1), joint, Shape::Stack(blocks)));
                            site.height = site.height.max(top);
                        }
                        site.strata = Some(strata);
                        site.reach = d.between(280.0, 420.0);
                    }
                    Kind::Dunes => {
                        let r = d.between(900.0, 2400.0);
                        let h = d.between(12.0, 23.0);
                        site.members.push(Member::new(x, y, r, h, d.0 ^ 1, 0.0, Shape::Field));
                        let stars = (d.next() * 3.2) as usize;
                        for k in 0..stars {
                            let hh = d.between(45.0, 95.0);
                            site.members.push(Member::new(x + d.between(-0.4, 0.4) * r, y + d.between(-0.4, 0.4) * r, 5.4 * hh, hh, d.0 ^ (k as u32 + 2), d.between(0.0, TAU), Shape::Star));
                        }
                        site.height = site.members.iter().map(|m| m.h).fold(h, f64::max);
                        site.reach = 1.3 * r + 200.0;
                        site.rock = Rock::Sandstone;
                    }
                    Kind::Sinks => {
                        let r = d.between(380.0, 900.0);
                        site.members.push(Member::new(x, y, r, 0.0, d.0 ^ 1, 0.0, Shape::Field));
                        // judgment: one great collapse in two fields of three (China's tiankeng are 100 m across and more)
                        if d.next() < 0.66 {
                            let rr = d.between(55.0, 120.0);
                            let depth = rr * d.between(0.6, 0.95);
                            site.members.push(Member::new(x + d.between(-0.3, 0.3) * r, y + d.between(-0.3, 0.3) * r, rr, depth, d.0 ^ 2, 0.0, Shape::Pit));
                            site.height = depth;
                        }
                        site.table = f64::from(cell.table).max(4.0);
                        site.reach = r + 80.0;
                        site.rock = Rock::Limestone;
                    }
                    _ => continue,
                }
                if taken(&sites, x, y, site.reach.min(900.0)) {
                    continue;
                }
                sites.push(site);
            }
        }

        let mut bins: HashMap<(i32, i32), Vec<u32>> = HashMap::new();
        for (n, site) in sites.iter().enumerate() {
            let (x0, x1) = (((site.x - site.reach) / BIN_M).floor() as i32, ((site.x + site.reach) / BIN_M).floor() as i32);
            let (y0, y1) = (((site.y - site.reach) / BIN_M).floor() as i32, ((site.y + site.reach) / BIN_M).floor() as i32);
            for y in y0..=y1 {
                for x in x0..=x1 {
                    bins.entry((x, y)).or_default().push(n as u32);
                }
            }
        }
        Landforms { sites, bins }
    }

    /// How many sites of each kind, and their pieces.
    pub fn census(&self) -> BTreeMap<Kind, (usize, usize)> {
        let mut out = BTreeMap::new();
        for s in &self.sites {
            let e: &mut (usize, usize) = out.entry(s.kind).or_default();
            e.0 += 1;
            e.1 += s.members.len();
        }
        out
    }

    fn near(&self, x: f64, y: f64) -> impl Iterator<Item = &Site> {
        self.bins.get(&((x / BIN_M).floor() as i32, (y / BIN_M).floor() as i32)).into_iter().flatten().map(|&n| &self.sites[n as usize]).filter(move |s| (s.x - x).hypot(s.y - y) <= s.reach)
    }

    /// Lay the landmarks on a column as generated.
    pub fn apply(&self, v: &Voxels, x: f64, y: f64, col: &mut Column, deep: bool) {
        let mut near = self.near(x, y).peekable();
        if near.peek().is_none() {
            return;
        }
        let mut w = Work { v, x, y, ground: col.ground, water: col.water_top, parts: Vec::new(), sand: 0.0, cut: f64::INFINITY, pool: f64::NEG_INFINITY, voids: Vec::new(), close: deep };
        for site in near {
            match site.kind {
                Kind::Mesas | Kind::Arches => {
                    let Some(strata) = &site.strata else { continue };
                    for m in &site.members {
                        match m.shape {
                            Shape::Tower { needle } => tower(&mut w, strata, m, needle),
                            Shape::Fin { thick, hole } => fin(&mut w, strata, m, thick, hole),
                            _ => {}
                        }
                    }
                }
                Kind::Hoodoos => {
                    if let Some(strata) = &site.strata {
                        hoodoos(&mut w, site, strata);
                    }
                }
                Kind::Tors => {
                    if let Some(strata) = &site.strata {
                        tors(&mut w, site, strata);
                    }
                }
                Kind::Dunes => dunes(&mut w, site),
                Kind::SaltPan => salt(&mut w, site),
                Kind::Sinks => sinks(&mut w, site),
                Kind::Cones => {
                    for m in &site.members {
                        if let Shape::Cone { breach, flow } = m.shape {
                            cone(&mut w, m, breach, flow);
                        }
                    }
                }
                Kind::Terraces => terraces(&mut w, &site.members[0]),
            }
        }
        let Work { parts, sand, cut, pool, voids, .. } = w;
        if sand > 0.05 && col.water_top <= col.ground {
            col.ground += sand;
            col.sand += sand;
            col.soil = 0.0;
        }
        if cut < col.ground {
            col.ground = cut;
            col.soil = 0.0;
            col.sand = 0.0;
            col.water_top = f64::NEG_INFINITY;
            col.water_mat = AIR;
        }
        // a deep shaft stays open: nothing is stood over a cave's mouth. A shallow passage breaking the ground is
        // simply buried under what stands on it (washed mud fills a pan's holes the same way).
        let base = col.ground;
        let pan = parts.iter().any(|p| matches!(p.2, Stuff::Salt(_)));
        if !parts.is_empty() && (pan || !col.voids.iter().any(|h| h.1 >= base - 1.0 && h.0 <= base - 10.0)) {
            let mut parts: Vec<(f64, f64, Stuff)> = parts.into_iter().filter(|p| p.1 > base + 0.12).map(|p| (if p.0 < base + 0.3 { base } else { p.0 }, p.1, p.2)).collect();
            if !parts.is_empty() {
                parts.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut reach = base;
                for p in &parts {
                    if deep && p.0 > reach + 0.3 {
                        col.voids.push((reach, p.0, false));
                    }
                    reach = reach.max(p.1);
                }
                col.ground = reach;
                col.sand = 0.0;
                col.soil = 0.0;
                if col.water_top <= reach {
                    col.water_top = f64::NEG_INFINITY;
                    col.water_mat = AIR;
                }
                col.land = Some(Box::new(Land { base, parts, air: Vec::new() }));
            }
        }
        if pool > col.ground + 0.05 {
            col.water_top = pool;
            col.water_mat = FRESH;
        }
        if deep && !voids.is_empty() {
            let air: Vec<(f64, f64)> = voids.iter().filter(|v| !v.2).map(|v| (v.0, v.1)).collect();
            match &mut col.land {
                Some(l) => l.air = air,
                None => col.land = Some(Box::new(Land { base: col.ground, parts: Vec::new(), air })),
            }
            col.voids.extend(voids);
        }
    }

    /// A height no landmark touching a box of the map rises over, given the highest natural thing in it.
    pub fn top_bound(&self, v: &Voxels, m0x: f64, m0y: f64, m1x: f64, m1y: f64, natural: f64) -> f64 {
        let mut top = natural;
        for s in &self.sites {
            if s.x + s.reach < m0x || s.x - s.reach > m1x || s.y + s.reach < m0y || s.y - s.reach > m1y {
                continue;
            }
            top = top.max(natural + s.height + 20.0);
            for m in &s.members {
                let far = 1.5 * m.r + m.h / 0.3 + 100.0;
                if m.x + far < m0x || m.x - far > m1x || m.y + far < m0y || m.y - far > m1y {
                    continue;
                }
                let stands = match s.kind {
                    Kind::Terraces => m.fan(v).2 + 30.0,
                    _ => m.foot(v) + m.h + 20.0,
                };
                top = top.max(stands);
            }
        }
        top
    }

    /// Whether a box of the map holds something tall enough to be known by its outline from far off.
    pub fn tall_in(&self, m0x: f64, m0y: f64, m1x: f64, m1y: f64) -> bool {
        self.sites.iter().any(|s| {
            matches!(s.kind, Kind::Mesas | Kind::Cones | Kind::Arches) && s.height >= 40.0 && s.x + s.reach > m0x && s.x - s.reach < m1x && s.y + s.reach > m0y && s.y - s.reach < m1y && s.members.iter().any(|m| m.h >= 40.0 && m.x + m.r > m0x && m.x - m.r < m1x && m.y + m.r > m0y && m.y - m.r < m1y)
        })
    }

    /// The chunk columns (32 m) near a point where a landmark has openings that a far sheet of heights cannot show.
    pub fn open_columns(&self, x: f64, y: f64, arches_m: f64, hoodoos_m: f64) -> Vec<(i32, i32)> {
        let mut out = Vec::new();
        let chunk = |m: f64| (m / 32.0).floor() as i32;
        for s in &self.sites {
            let far = (s.x - x).hypot(s.y - y);
            if s.kind == Kind::Arches && far < arches_m + s.reach {
                for m in &s.members {
                    let (c, sn) = (m.yaw.cos(), m.yaw.sin());
                    let mut u = -m.r;
                    while u <= m.r {
                        let (px, py) = (m.x + c * u, m.y + sn * u);
                        if (px - x).hypot(py - y) < arches_m {
                            out.push((chunk(px), chunk(py)));
                        }
                        u += 12.0;
                    }
                }
            } else if s.kind == Kind::Hoodoos && far < hoodoos_m + s.reach {
                for cy in chunk(s.y - s.reach)..=chunk(s.y + s.reach) {
                    for cx in chunk(s.x - s.reach)..=chunk(s.x + s.reach) {
                        let (px, py) = (f64::from(cx) * 32.0 + 16.0, f64::from(cy) * 32.0 + 16.0);
                        if (px - s.x).hypot(py - s.y) < s.reach && (px - x).hypot(py - y) < hoodoos_m {
                            out.push((cx, cy));
                        }
                    }
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn beds_stand_at_their_faces_and_never_rise_outward() {
        let runs = vec![(Rock::Sandstone, 0.0, 30.0), (Rock::Shale, 30.0, 200.0)];
        assert_eq!(cap_of(&runs), Some(0));
        let s = Strata::of(0.0, 0.0, &runs, 0, 160.0, 0.0, true, 5);
        let mut was = profile(&s, 100.0, 0.0);
        assert_eq!(was, 100.0);
        for k in 1..900 {
            let h = profile(&s, 100.0, f64::from(k));
            assert!(h <= was + 1.0e-9, "rose at {k}");
            was = h;
        }
        assert!(was < 0.0);
    }

    #[test]
    fn a_span_over_the_ground_leaves_open_air_under_it() {
        let land = Land { base: 10.0, parts: vec![(20.0, 25.0, Stuff::Lava)], air: Vec::new() };
        assert!(land.open(15.0));
        assert!(!land.open(22.0));
        assert!(!land.open(30.0));
        assert_eq!(land.mat(15.0), None);
        assert!(land.mat(22.0).is_some());
    }

    #[test]
    fn the_open_country_of_seed_22_has_its_landmarks_on_land() {
        let s = Settings::of(22);
        let l = Landforms::new(&s);
        let c = l.census();
        println!("census {c:?}");
        assert!(l.sites.len() > 100, "{c:?}");
        for site in l.sites.iter().filter(|t| t.kind != Kind::SaltPan) {
            let (x, y) = cell_of(site.x, site.y);
            assert_eq!(s.cell(x, y).water, Water::Land, "{:?} at {},{}", site.kind, site.x, site.y);
        }
    }
}
