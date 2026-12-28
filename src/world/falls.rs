//! Waterfalls: where a river with water in it comes down a great step of the fine ground, the step is gathered into one
//! fall, the way a fall that has worked its way upstream leaves it. Nothing is laid on the land: rock is only taken
//! away (and the blocks that came off the face lie where they fell).
//!
//! - **Where** is read from the fine ground: the river's own drainage (`Tile::recv`, `Tile::area`) and its discharge,
//!   and the strength of the beds the world holds there (a strong bed over a weak one is where a lip holds).
//! - **The lip** stands at the river's height at the top of the step; **the foot** at its height where the old river
//!   is rejoined, at most `GORGE_MAX_M` downstream. Between them is the gorge the fall left behind it.
//! - **The walls** stand as steep as each bed's strength lets them, so hard beds make cliffs and weak ones benches.
//! - **The recess** behind the curtain is cut where the weak beds are under the cap.
//! - **The plunge pool** is as deep as Veronese's scour law says; **the fallen blocks** are the cap's own rock.
//!
//! Coordinates as `voxel`: map metres east and south, heights against today's sea.

use std::collections::HashMap;
use std::path::Path;

use super::fine::{self, Tile};
use super::geology::{Rock, Water, H, W};
use super::settings::Settings;
use super::voxel::{self, Column, CELL_M, FRESH, SEA};

/// judgment: how many falls are made, how far apart, and what is too small to be one.
const GREAT: usize = 48;
const APART_M: f64 = 2500.0;
const LEAST_DROP_M: f64 = 25.0;
const LEAST_Q: f64 = 4.0;
/// judgment: the longest gorge a fall has left behind it here.
const GORGE_MAX_M: f64 = 900.0;
/// judgment: over a bare bedrock lip a river spreads wider than its regime channel.
const LIP_SPREAD: f64 = 1.35;
const KEPT_VERSION: u32 = 4;

/// judgment: the beds' partings, one every 4 to 20 m, lying nearly flat; a parting weathers back as a ledge, and each
/// bed breaks along its own joints.
fn parting(k: i64) -> f64 {
    k as f64 * 12.0 + (hash(k, 71) - 0.5) * 8.0
}

fn dipped(x: f64, y: f64, z: f64) -> f64 {
    z + x * 0.011 + y * 0.007
}

/// The bed a dipped height lies in.
fn bed_of(z: f64) -> i64 {
    let k = (z / 12.0).floor() as i64;
    if z < parting(k) {
        k - 1
    } else if z >= parting(k + 1) {
        k + 1
    } else {
        k
    }
}

/// How far a joint block of a bed stands out or back at a point, m.
fn joints(x: f64, y: f64, bed: i64) -> f64 {
    let cell = |c: f64, s: f64, size: f64, salt: i64| {
        let (a, b) = (((x * c + y * s) / size).floor() as i64, ((y * c - x * s) / size).floor() as i64);
        hash(a * 7919 + b, bed * 31 + salt) - 0.5
    };
    cell(0.8, 0.6, 9.0, 1) * 3.6 + cell(0.45, -0.89, 3.6, 2) * 1.3
}

/// A block fallen from the face.
#[derive(Clone, Copy, Debug)]
struct Boulder {
    at: [f64; 2],
    half: [f64; 2],
    turn: [f64; 2],
    base: f64,
    top: f64,
    tilt: [f64; 2],
}

/// One waterfall.
#[derive(Clone, Debug)]
pub struct Fall {
    /// The middle of the lip (map m), and the way the water leaves it (a unit).
    pub lip: [f64; 2],
    pub dir: [f64; 2],
    /// The water's height at the lip and in the plunge pool, m.
    pub top: f64,
    pub foot: f64,
    /// Discharge, m3/s, and the width of the water at the lip, m.
    pub q: f64,
    pub width: f64,
    /// The approach, upstream first and the lip last, and the gorge, the lip first: x, y, the water's height.
    pub up: Vec<[f64; 3]>,
    pub down: Vec<[f64; 3]>,
    /// The strong bed at the lip: its thickness (m), how much weaker the rock under it is (0..1), and both rocks.
    pub cap: f64,
    pub weak: f64,
    pub cap_rock: Rock,
    pub under_rock: Rock,
    /// How far back a wall stands at each 2 m over the foot, m.
    setback: Vec<f32>,
    /// Falls into the sea.
    pub sea: bool,
    /// The wind at the ground here, m/s.
    pub wind: f64,
    boulders: Vec<Boulder>,
    box_min: [f64; 2],
    box_max: [f64; 2],
}

fn smooth(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

fn hash(a: i64, b: i64) -> f64 {
    let mut x = (a as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (b as u64).wrapping_mul(0xc2b2_ae3d_27d4_eb4f);
    x ^= x >> 31;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

fn noise1(x: f64, salt: i64) -> f64 {
    let i = x.floor();
    let t = smooth(x - i);
    (hash(i as i64, salt) * (1.0 - t) + hash(i as i64 + 1, salt) * t) * 2.0 - 1.0
}

/// The nearest point of a line to a point: how far off it, how far along, and the line's height there.
fn nearest(line: &[[f64; 3]], x: f64, y: f64) -> (f64, f64, f64) {
    let (mut best, mut along, mut run, mut z) = (f64::INFINITY, 0.0, 0.0, 0.0);
    for s in line.windows(2) {
        let (a, b) = (s[0], s[1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let len2 = dx * dx + dy * dy;
        let t = if len2 > 0.0 { (((x - a[0]) * dx + (y - a[1]) * dy) / len2).clamp(0.0, 1.0) } else { 0.0 };
        let d = (x - a[0] - t * dx).hypot(y - a[1] - t * dy);
        let len = len2.sqrt();
        if d < best {
            (best, along, z) = (d, run + t * len, a[2] + t * (b[2] - a[2]));
        }
        run += len;
    }
    (best, along, z)
}

impl Fall {
    /// How high it falls, m.
    pub fn height(&self) -> f64 {
        self.top - self.foot
    }

    /// The amphitheatre's half width round the plunge pool, m (judgment).
    pub fn amphitheatre(&self) -> f64 {
        (self.width * 0.9 + self.height() * 0.22).max(18.0)
    }

    /// The speed the water leaves the lip at, m/s: a free overfall's brink depth is 0.715 of critical (Rouse).
    pub fn brink_speed(&self, g: f64) -> f64 {
        let q = self.q / self.width;
        (g * q).cbrt() / 0.715
    }

    /// The water's depth at the brink, m.
    pub fn brink_depth(&self, g: f64) -> f64 {
        0.715 * (self.q * self.q / (self.width * self.width * g)).cbrt()
    }

    /// Where the jet comes down: so far out from the lip, m (a free parabola; judgment: drag is left out).
    pub fn throw(&self, g: f64) -> f64 {
        self.brink_speed(g) * (2.0 * self.height() / g).sqrt()
    }

    /// The plunge pool: its middle, radius and depth (Veronese 1937: D = 1.9 H^0.225 q^0.54).
    pub fn pool(&self) -> ([f64; 2], f64, f64) {
        let d = 1.9 * self.height().powf(0.225) * (self.q / self.width).powf(0.54);
        let r = self.width * 0.55 + self.height() * 0.07 + 8.0;
        // judgment: the pool's middle a little under the thrown jet
        let out = (self.throw(13.0) * 0.8).max(r * 0.35);
        ([self.lip[0] + self.dir[0] * out, self.lip[1] + self.dir[1] * out], r, d.clamp(3.0, 40.0))
    }

    fn local(&self, x: f64, y: f64) -> (f64, f64) {
        let (dx, dy) = (x - self.lip[0], y - self.lip[1]);
        (dx * self.dir[0] + dy * self.dir[1], -dx * self.dir[1] + dy * self.dir[0])
    }

    /// The map point at `u` m downstream of the lip and `v` m across.
    pub fn at(&self, u: f64, v: f64) -> [f64; 2] {
        [self.lip[0] + self.dir[0] * u - self.dir[1] * v, self.lip[1] + self.dir[1] * u + self.dir[0] * v]
    }

    /// Where the face stands, m downstream of the lip, `v` m across it: a horseshoe open downstream, broken along
    /// joints (judgment).
    pub fn edge(&self, v: f64) -> f64 {
        let a = self.amphitheatre();
        let s = (self.lip[0] + self.lip[1]) as i64;
        let rough = noise1(v / 11.0, s) * 2.6 + noise1(v / 3.7, s + 1) * 1.0;
        let mid = smooth((v.abs() - self.width * 0.4) / (self.width * 0.4));
        0.5 * a * (v / a).powi(2).min(1.0) + rough * (0.25 + 0.75 * mid)
    }

    /// The undercut cap's thickness as it is cut, m.
    fn cap_eff(&self) -> f64 {
        self.cap.clamp(3.0, (0.3 * self.height()).max(3.0))
    }

    /// How deep the recess goes behind the face at `v` across (judgment: weak beds under a cap are what spray and frost
    /// take out).
    pub fn recess(&self, v: f64) -> f64 {
        let r0 = (self.height() * (0.07 + 0.2 * self.weak)).clamp(4.0, 26.0);
        let w = (self.width * 0.5 + 14.0).max(self.amphitheatre() * 0.75);
        r0 * (1.0 - (v / w).powi(2)).max(0.0)
    }

    /// The recess's floor and roof at a point `d` m in behind the face, if it is open there.
    fn recess_span(&self, v: f64, d: f64) -> Option<(f64, f64)> {
        let r = self.recess(v);
        if d >= r || d < -0.5 {
            return None;
        }
        let k = (d / r).max(0.0);
        let lo = self.foot + 0.8 + d.max(0.0) * 0.3;
        let room = self.height() - self.cap_eff() - 0.8;
        let hi = lo + room * (1.0 - k * k).sqrt() - d.max(0.0) * 0.3;
        (hi > lo + 1.2).then_some((lo, hi))
    }

    fn wall(&self, out: f64) -> f64 {
        // the height over the foot at which the wall stands `out` m back
        if out <= 0.0 {
            return 0.0;
        }
        let o = out as f32;
        let k = self.setback.partition_point(|&s| s < o);
        if k >= self.setback.len() {
            return 2.0 * self.setback.len() as f64 + (out - f64::from(self.setback[self.setback.len() - 1])) * 3.0;
        }
        let (a, b) = (if k == 0 { 0.0 } else { self.setback[k - 1] }, self.setback[k]);
        2.0 * k as f64 + 2.0 * f64::from((o - a) / (b - a).max(1.0e-3))
    }

    /// The river's half width in the gorge at `s` m down it.
    fn river_half(&self, s: f64) -> f64 {
        let regime = self.width / LIP_SPREAD * 0.5;
        regime * (1.0 + 0.5 * (-s / 60.0).exp())
    }

    /// The gorge's floor half width at `s` m down it: the amphitheatre narrowing to the gorge.
    fn floor_half(&self, s: f64) -> f64 {
        let a = self.amphitheatre();
        let narrow = self.width / LIP_SPREAD * 0.8 + 7.0;
        a + (narrow - a) * smooth((s - a) / (2.5 * a))
    }

    fn water_depth(&self) -> f64 {
        (0.95 * (self.q / 37.8).powf(0.35)).max(0.5)
    }

    /// Shape one column by this fall.
    fn shape(&self, x: f64, y: f64, col: &mut Column, deep: bool) {
        let (u, v) = self.local(x, y);
        let edge = self.edge(v);
        let a = self.amphitheatre();
        let was = col.ground;
        let (d, s, water) = nearest(&self.down, x, y);
        // the line's end: nothing is shaped beyond it
        let length: f64 = self.down.windows(2).map(|p| (p[1][0] - p[0][0]).hypot(p[1][1] - p[0][1])).sum();
        let ending = smooth((length - s) / 60.0);
        let (pool_at, pool_r, pool_d) = self.pool();
        let pool = (x - pool_at[0]).hypot(y - pool_at[1]);
        let beyond = u > edge && (u > a * 0.6 || v.abs() < a * 2.0);
        if beyond && ending > 0.0 {
            let half = self.floor_half(s);
            let out = d.min(if pool < a { pool + half - a } else { f64::INFINITY }) - half;
            let river = self.river_half(s);
            let floor = if d < river {
                water - self.water_depth() * (1.0 - (d / river).powi(2)) - 0.1
            } else {
                water + 0.35 + (d - river) * 0.05 + noise1((x - y) / 6.0, 13).max(0.0) * 0.7
            };
            // the walls stand in joint blocks, each bed's own
            let bed = bed_of(dipped(x, y, self.foot + self.wall(out)));
            let broken = out + joints(x, y, bed) * smooth((out + 3.0) / 6.0);
            let mut cut = if broken <= 0.0 { floor } else { floor.max(self.foot) + self.wall(broken) };
            if pool < pool_r {
                cut = cut.min(self.foot - pool_d * (1.0 - (pool / pool_r).powi(2)));
            }
            // the gorge dies into the old valley where it rejoins it
            cut += (1.0 - ending) * (col.ground - cut).max(0.0);
            if cut < col.ground {
                col.ground = cut;
            }
            if col.ground < was - 0.05 || d < half {
                col.sand = 0.0;
                col.soil = 0.0;
                let level = water;
                let wet = (d < river || pool < pool_r) && col.ground < level;
                if self.sea && col.ground < 0.0 {
                    (col.water_top, col.water_mat) = (0.0, SEA);
                } else if wet {
                    (col.water_top, col.water_mat) = (level, FRESH);
                } else {
                    (col.water_top, col.water_mat) = (f64::NEG_INFINITY, voxel::AIR);
                }
            }
        } else {
            // the face and the approach: the river over bare rock to the brink
            let (du, su, level) = nearest(&self.up, x, y);
            let run: f64 = self.up.windows(2).map(|p| (p[1][0] - p[0][0]).hypot(p[1][1] - p[0][1])).sum();
            let to_lip = (run - su).max(0.0);
            // spreading to the lip's width over the last stretch
            let half = self.width * 0.5 / LIP_SPREAD * (1.0 + (LIP_SPREAD - 1.0) * (-to_lip / 50.0).exp());
            let fade = smooth(su / 60.0);
            if fade > 0.0 && du < half + 40.0 {
                let deep_m = self.brink_depth(13.0).max(0.4) + (self.water_depth() - self.brink_depth(13.0).max(0.4)) * smooth(to_lip / 80.0);
                let ledge = noise1((x + y) / 5.0, 21) * 0.25 + noise1((x - y) / 2.3, 22) * 0.15;
                let cut = if du < half {
                    level - deep_m * (1.0 - 0.5 * (du / half).powi(2)) + ledge
                } else {
                    level + 0.2 + (du - half) * 0.35 + ledge
                };
                if cut < col.ground {
                    col.ground = col.ground + (cut - col.ground) * fade;
                    col.sand = 0.0;
                    col.soil = 0.0;
                }
                if du < half && col.ground < level {
                    (col.water_top, col.water_mat) = (level, FRESH);
                } else if col.ground < was - 0.05 {
                    (col.water_top, col.water_mat) = (f64::NEG_INFINITY, voxel::AIR);
                }
            }
        }
        // the recess behind the curtain
        let inside = edge - u;
        if deep && inside > -0.5 && inside < 40.0 {
            if let Some((lo, hi)) = self.recess_span(v, inside) {
                let hi = hi.min(col.ground - 1.5);
                if hi > lo + 0.8 {
                    col.voids.push((lo, hi, false));
                }
            }
        }
        // the fallen blocks
        for b in &self.boulders {
            let (dx, dy) = (x - b.at[0], y - b.at[1]);
            if dx.abs() > 12.0 || dy.abs() > 12.0 {
                continue;
            }
            let (p, q) = (dx * b.turn[0] + dy * b.turn[1], -dx * b.turn[1] + dy * b.turn[0]);
            let (ep, eq) = (b.half[0] - p.abs(), b.half[1] - q.abs());
            if ep <= 0.0 || eq <= 0.0 {
                continue;
            }
            let top = (b.top + b.tilt[0] * p + b.tilt[1] * q).min(b.base + 0.4 + ep.min(eq) * 3.5);
            if top > col.ground + 0.2 && col.ground > b.base - 5.0 {
                let lo = col.ground - 0.5;
                col.ground = top;
                if deep {
                    col.fills.push((lo, top, voxel::rock_mat(self.cap_rock)));
                }
                col.sand = 0.0;
                col.soil = 0.0;
            }
        }
    }

    fn lay_boulders(&mut self) {
        let a = self.amphitheatre();
        let big = (self.cap * 0.35).clamp(2.2, 6.5);
        let seed = (self.lip[0] * 31.0 + self.lip[1]) as i64;
        let (pool_at, pool_r, _) = self.pool();
        let mut out = Vec::new();
        for k in 0..170i64 {
            let r = |n: i64| hash(seed + n * 977, k);
            let side = if r(0) < 0.5 { -1.0 } else { 1.0 };
            let at = if k < 70 {
                // the heap along the foot of the face, either side of the jet
                let v = side * (self.width * 0.35 + r(1).powf(1.4) * (a - self.width * 0.35).max(4.0));
                self.at(self.edge(v) + 1.0 + r(2) * r(2) * a * 0.45, v)
            } else if k < 115 {
                // round the pool's rim
                let t = r(1) * std::f64::consts::TAU;
                let d = pool_r * (0.88 + r(2) * 0.55);
                [pool_at[0] + t.cos() * d, pool_at[1] + t.sin() * d]
            } else {
                // down the gorge, thinning
                let u = a * 0.5 + r(1) * r(1) * a * 5.0;
                let v = side * (self.river_half(u) * 0.6 + r(2) * self.floor_half(u));
                self.at(u, v)
            };
            let size = 0.7 + (big - 0.7) * r(3).powi(3);
            let (d, s, water) = nearest(&self.down, at[0], at[1]);
            // none out on the walls, none in the jet's own hole
            let (u, v) = self.local(at[0], at[1]);
            if d > self.floor_half(s) || u < self.edge(v) + 0.5 || (at[0] - pool_at[0]).hypot(at[1] - pool_at[1]) < pool_r * 0.75 {
                continue;
            }
            let base = if d < self.river_half(s) { water - self.water_depth() } else { water };
            let t = r(4) * std::f64::consts::TAU;
            out.push(Boulder {
                at,
                half: [size * (0.8 + r(5) * 0.7), size * (0.6 + r(6) * 0.5)],
                turn: [t.cos(), t.sin()],
                base,
                top: base + size * (0.8 + r(7) * 0.8),
                tilt: [(r(8) - 0.5) * 0.7, (r(9) - 0.5) * 0.7],
            });
        }
        self.boulders = out;
    }

    fn bounds(&mut self) {
        let pad = self.amphitheatre() * 1.4 + (self.height() * 0.8).max(90.0);
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in self.down.iter().chain(&self.up) {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k] - pad);
                hi[k] = hi[k].max(p[k] + pad);
            }
        }
        (self.box_min, self.box_max) = (lo, hi);
    }

    fn near(&self, x: f64, y: f64) -> bool {
        x >= self.box_min[0] && y >= self.box_min[1] && x <= self.box_max[0] && y <= self.box_max[1]
    }
}

/// The realm's falls, greatest first (height times width of water).
#[derive(Default)]
pub struct Falls {
    pub all: Vec<Fall>,
}

impl Falls {
    /// Shape a column the falls reach.
    pub fn shape(&self, x: f64, y: f64, col: &mut Column, deep: bool) {
        for f in self.all.iter().filter(|f| f.near(x, y)) {
            f.shape(x, y, col, deep);
        }
    }

    /// What a fall does to the rock at a point: how wet its spray makes it (0..1); in a recess, how much of the sky it
    /// still sees; how much darker the rock stands; whether it is rock the fall has bared (1) so that its beds show;
    /// and, for the shader to soak a tall face pixel by pixel, how near the pool it is (0..1) and how far under the
    /// soaked height (m).
    #[allow(clippy::type_complexity)]
    pub fn touch(&self, x: f64, y: f64, z: f64) -> Option<(f32, Option<f32>, f32, f32, [f32; 2])> {
        let mut out: Option<(f32, Option<f32>, f32, f32, [f32; 2])> = None;
        for f in self.all.iter().filter(|f| f.near(x, y)) {
            let (u, v) = f.local(x, y);
            let (pool_at, pool_r, _) = f.pool();
            // judgment: the spray reaches this far, farther down the gorge than up the wind
            let reach = pool_r * 1.6 + f.height() * 0.3 + 10.0;
            let (dx, dy) = (x - pool_at[0], y - pool_at[1]);
            let along = dx * f.dir[0] + dy * f.dir[1];
            let r = (dx.hypot(dy) - along.max(0.0) * 0.35).max(0.0);
            let patch = noise1((x + y * 0.6) / 13.0 + z / 9.0, 31) * 0.18 + noise1((y - x * 0.3) / 4.0 - z / 3.0, 32) * 0.1;
            // judgment: soaked low down, drying with height as the mist thins
            let high = smooth((f.foot + f.height() * (0.7 + patch) + 8.0 - z) / (f.height() * 0.4 + 8.0));
            let mut wet = smooth((1.0 - r / reach) * 2.0 + patch) * high;
            // and the face beside the curtain, splashed all the way down
            if u > f.edge(v) - 3.0 && u < f.edge(v) + 6.0 {
                wet = wet.max(smooth((f.width * (0.95 + patch) - v.abs()) / (f.width * 0.35)) * smooth((f.top + 2.0 - z) / 6.0));
            }
            let (du, _, level) = nearest(&f.up, x, y);
            if u < f.edge(v) + 1.0 && du < f.width * 0.5 + 10.0 {
                wet = wet.max(smooth(1.0 - (du - f.width * 0.5) / 10.0) * smooth((level + 2.5 - z) / 2.0) * smooth((z - level + 6.0) / 2.0));
            }
            let (_, s, water) = nearest(&f.down, x, y);
            if u > f.edge(v) && s > 0.0 {
                wet = wet.max(smooth((water + 3.0 + patch * 6.0 - z) / 2.5));
            }
            let inside = f.edge(v) - u;
            let sky = (inside > 0.3 && inside < f.recess(v) + 1.0 && z < f.top - f.cap_eff() + 1.0 && z > f.foot - 2.0)
                .then(|| (0.95 - 0.4 * inside / f.recess(v).max(1.0)).clamp(0.55, 0.95) as f32);
            if sky.is_some() {
                wet = wet.max(0.75);
            }
            // the fall's own bared rock: the face, the recess and the gorge's walls
            let (d, s, _) = nearest(&f.down, x, y);
            let bared = if u > f.edge(v) - 2.5 {
                let stands = f.floor_half(s) + f64::from(f.setback[(((z - f.foot) / 2.0).max(0.0) as usize).min(f.setback.len() - 1)]);
                d < stands + 7.0 && z < f.top + 220.0
            } else {
                v.abs() < f.amphitheatre() && ((f.edge(v) - u < 40.0 && z < f.top - 1.5) || (f.edge(v) - u < 8.0 && z < f.top + 40.0))
            };
            // judgment: soaked to about two thirds of the height
            let soak = [smooth((1.0 - r / reach) * 2.0 + patch) as f32, (f.foot + f.height() * 0.65 - z) as f32];
            let tone = 1.0 - 0.18 * wet;
            let bared = if bared { 1.0f32 } else { 0.0 };
            if wet > 0.01 || sky.is_some() || bared > 0.0 {
                let w = out.map_or(wet as f32, |o| o.0.max(wet as f32));
                let soak = out.map_or(soak, |o| if o.4[0] > soak[0] { o.4 } else { soak });
                out = Some((w, sky.or(out.and_then(|o| o.1)), out.map_or(tone as f32, |o| o.2.min(tone as f32)), out.map_or(bared, |o| o.3.max(bared)), soak));
            }
        }
        out
    }

    /// The lowest height a fall's recess reaches in a box of the map, if any does.
    pub fn lowest(&self, x0: f64, y0: f64, x1: f64, y1: f64) -> Option<f64> {
        self.all
            .iter()
            .filter(|f| {
                let r = f.amphitheatre() + 30.0;
                f.lip[0] > x0 - r && f.lip[0] < x1 + r && f.lip[1] > y0 - r && f.lip[1] < y1 + r
            })
            .map(|f| f.foot - 1.0)
            .min_by(f64::total_cmp)
    }

    /// The falls of a realm: kept beside the fine cache once found.
    pub fn find(s: &Settings, dir: &Path, rock: &dyn Fn(f64, f64, f64) -> (f64, Rock)) -> Falls {
        let kept = dir.parent().unwrap_or(dir).join(format!("pluto-falls-{:08x}.txt", s.roll));
        let mut falls = std::fs::read_to_string(&kept).ok().and_then(|t| read(&t)).unwrap_or_else(|| {
            let all = search(s, dir, rock);
            let _ = std::fs::write(&kept, write(&all));
            all
        });
        for f in &mut falls {
            f.lay_boulders();
            f.bounds();
        }
        Falls { all: falls }
    }
}

fn write(falls: &[Fall]) -> String {
    use std::fmt::Write;
    let mut o = format!("{KEPT_VERSION}\n");
    for f in falls {
        let _ = write!(o, "{} {} {} {} {} {} {} {} {} {} {} {} {} {}", f.lip[0], f.lip[1], f.dir[0], f.dir[1], f.top, f.foot, f.q, f.width, f.cap, f.weak, f.cap_rock as u8, f.under_rock as u8, u8::from(f.sea), f.wind);
        for list in [&f.up, &f.down] {
            let _ = write!(o, " {}", list.len());
            for p in list.iter() {
                let _ = write!(o, " {} {} {}", p[0], p[1], p[2]);
            }
        }
        let _ = write!(o, " {}", f.setback.len());
        for v in &f.setback {
            let _ = write!(o, " {v}");
        }
        o.push('\n');
    }
    o
}

fn read(text: &str) -> Option<Vec<Fall>> {
    let mut lines = text.lines();
    if lines.next()?.parse::<u32>().ok()? != KEPT_VERSION {
        return None;
    }
    lines
        .map(|l| {
            let mut it = l.split_ascii_whitespace().map(|v| v.parse::<f64>().ok());
            let mut n = move || it.next().flatten();
            let lip = [n()?, n()?];
            let dir = [n()?, n()?];
            let (top, foot, q, width, cap, weak) = (n()?, n()?, n()?, n()?, n()?, n()?);
            let (cap_rock, under_rock) = (*super::geology::ROCKS.get(n()? as usize)?, *super::geology::ROCKS.get(n()? as usize)?);
            let (sea, wind) = (n()? > 0.5, n()?);
            let mut lists = [Vec::new(), Vec::new()];
            for list in &mut lists {
                for _ in 0..n()? as usize {
                    list.push([n()?, n()?, n()?]);
                }
            }
            let mut setback = Vec::new();
            for _ in 0..n()? as usize {
                setback.push(n()? as f32);
            }
            let [up, down] = lists;
            Some(Fall { lip, dir, top, foot, q, width, up, down, cap, weak, cap_rock, under_rock, setback, sea, wind, boulders: Vec::new(), box_min: [0.0; 2], box_max: [0.0; 2] })
        })
        .collect()
}

/// The fine tiles read for the search (not the world's own cache: they are let go after).
struct Tiles<'a> {
    s: &'a Settings,
    dir: &'a Path,
    held: HashMap<(i32, i32), Option<Tile>>,
}

impl Tiles<'_> {
    fn get(&mut self, key: (i32, i32)) -> Option<&Tile> {
        let (s, dir) = (self.s, self.dir);
        self.held.entry(key).or_insert_with(|| std::fs::read(dir.join(format!("fine-v7-{:08x}-{}-{}.bin", s.roll, key.0, key.1))).ok().and_then(|b| Tile::from_bytes(&b))).as_ref()
    }

    /// The ground as the voxels lay it: the tiles cross-faded at their seams (`Voxels::fine_weights`).
    fn ground(&mut self, mx: f64, my: f64) -> Option<f64> {
        let t = fine::TILE_M;
        let (kx, ky) = ((mx / t).floor() as i32, (my / t).floor() as i32);
        let b = voxel::FINE_BLEND_M;
        let axis = |m: f64, k: i32| {
            let u = m - f64::from(k) * t;
            let lo = (0.5 - u / (2.0 * b)).max(0.0);
            let hi = (0.5 - (t - u) / (2.0 * b)).max(0.0);
            [(k - 1, lo), (k, 1.0 - lo - hi), (k + 1, hi)]
        };
        let mut h = 0.0;
        for (ty, wy) in axis(my, ky) {
            for (tx, wx) in axis(mx, kx) {
                if wx * wy > 0.0 {
                    h += wx * wy * self.get((tx, ty))?.height(mx, my)?;
                }
            }
        }
        Some(h)
    }
}

/// The river through a step: from some way above it to well below, node by node.
fn trace(tiles: &mut Tiles, at: [f64; 2]) -> Option<(Vec<[f64; 2]>, Vec<f64>, usize)> {
    let key = ((at[0] / fine::TILE_M).floor() as i32, (at[1] / fine::TILE_M).floor() as i32);
    let t = tiles.get(key)?;
    let start = t.node(at[0], at[1])?;
    let n = t.n as i64;
    let (mut line, mut area) = (vec![start], Vec::new());
    // upstream by the greatest water
    let mut k = start;
    for _ in 0..24 {
        let (i, j) = (k as i64 % n, k as i64 / n);
        let mut best: Option<usize> = None;
        for dj in -1..=1 {
            for di in -1..=1 {
                let (a, b) = (i + di, j + dj);
                if (di, dj) == (0, 0) || a < 0 || b < 0 || a >= n || b >= n {
                    continue;
                }
                let m = (b * n + a) as usize;
                if t.recv[m] as usize == k && best.is_none_or(|x| t.area[m] > t.area[x]) {
                    best = Some(m);
                }
            }
        }
        let Some(m) = best else { break };
        k = m;
        line.insert(0, m);
    }
    let here = line.len() - 1;
    let mut k = start;
    for _ in 0..90 {
        let r = t.recv[k] as usize;
        if r == k {
            break;
        }
        k = r;
        line.push(r);
    }
    let mut pts: Vec<[f64; 2]> = line.iter().map(|&k| [t.xy(k).0, t.xy(k).1]).collect();
    area.extend(line.iter().map(|&k| f64::from(t.area[k])));
    // the grid's zigzag smoothed out
    for _ in 0..4 {
        let was = pts.clone();
        for i in 1..pts.len() - 1 {
            for c in 0..2 {
                pts[i][c] = 0.25 * was[i - 1][c] + 0.5 * was[i][c] + 0.25 * was[i + 1][c];
            }
        }
    }
    Some((pts, area, here))
}

fn search(s: &Settings, dir: &Path, rock: &dyn Fn(f64, f64, f64) -> (f64, Rock)) -> Vec<Fall> {
    let steps = survey(s, dir, LEAST_Q, 1500.0, |p| p.drop[2].max(1.6 * p.drop[1]) * p.q.sqrt());
    let qa = water_per_area(s);
    let mut tiles = Tiles { s, dir, held: HashMap::new() };
    let mut found: Vec<(f64, Fall)> = Vec::new();
    for step in steps.iter().take(150) {
        let Some((pts, area, here)) = trace(&mut tiles, step.at) else { continue };
        // the water surface: the ground along it, never rising downstream
        let mut z = Vec::with_capacity(pts.len());
        for p in &pts {
            let Some(g) = tiles.ground(p[0], p[1]) else { break };
            z.push(z.last().map_or(g, |&l: &f64| g.min(l)).max(0.0));
        }
        let len = z.len();
        if len < 8 {
            continue;
        }
        let mut run = vec![0.0; len];
        for i in 1..len {
            run[i] = run[i - 1] + (pts[i][0] - pts[i - 1][0]).hypot(pts[i][1] - pts[i - 1][1]);
        }
        // the lip and the rejoining: most drop for the shortest gorge, a strong bed over a weak one preferred
        let mut best: Option<(f64, usize, usize, [f64; 4], Rock, Rock)> = None;
        for i in 2..len.min(here + 30) {
            let (x, y) = (pts[i][0], pts[i][1]);
            let (top_ucs, top_rock) = rock(x, y, z[i] - 2.0);
            let mut j = i;
            while j + 1 < len && run[j + 1] - run[i] <= GORGE_MAX_M {
                j += 1;
            }
            let most = z[i] - z[j];
            if most < LEAST_DROP_M {
                continue;
            }
            // the strong bed's thickness and the rock under it
            let mut cap = 2.0;
            while cap < most && rock(x, y, z[i] - cap - 2.0).0 > 0.7 * top_ucs {
                cap += 2.0;
            }
            let (mut sum, mut n, mut soft, mut soft_rock) = (0.0, 0.0, f64::INFINITY, top_rock);
            let mut d = cap + 2.0;
            while d < most {
                let (u, r) = rock(x, y, z[i] - d);
                sum += u;
                n += 1.0;
                if u < soft {
                    (soft, soft_rock) = (u, r);
                }
                d += 4.0;
            }
            let weak = if n > 0.0 { ((top_ucs - sum / n) / top_ucs.max(1.0)).clamp(0.0, 1.0) } else { 0.0 };
            for j in i + 2..=j {
                let drop = z[i] - z[j];
                let score = drop * (1.0 + 0.35 * weak) - 0.09 * (run[j] - run[i]);
                if drop >= LEAST_DROP_M && best.as_ref().is_none_or(|b| score > b.0) {
                    best = Some((score, i, j, [cap, weak, top_ucs, 0.0], top_rock, soft_rock));
                }
            }
        }
        let Some((_, i, j, [cap, weak, _, _], cap_rock, under_rock)) = best else { continue };
        let (x, y) = (pts[i][0], pts[i][1]);
        let (cx, cy) = (((x / CELL_M).floor() as i32).clamp(0, W - 1), ((y / CELL_M).floor() as i32).clamp(0, H - 1));
        let q = qa[(cy * W + cx) as usize] * area[i];
        if q < LEAST_Q {
            continue;
        }
        let sea = z[j] < 1.0;
        let gorge = run[j] - run[i];
        let foot = if sea { 0.0 } else { z[j] + 0.003 * gorge };
        let top = z[i];
        if top - foot < LEAST_DROP_M {
            continue;
        }
        let ahead = (i + 1..len).find(|&k| run[k] - run[i] > 90.0).unwrap_or(len - 1);
        let (dx, dy) = (pts[ahead][0] - x, pts[ahead][1] - y);
        let l = dx.hypot(dy).max(1.0e-6);
        // the gorge's water: nearly level from the pool, then the old river
        let mut down = Vec::new();
        for k in i..len {
            let along = run[k] - run[i];
            let w = if k <= j { foot + (z[j] - foot) * (along / gorge) } else { z[k].min(z[j]) };
            down.push([pts[k][0], pts[k][1], w]);
            if along > gorge + 180.0 {
                break;
            }
        }
        let first = (0..i).rev().find(|&k| run[i] - run[k] > 260.0).unwrap_or(0);
        let up: Vec<[f64; 3]> = (first..=i).map(|k| [pts[k][0], pts[k][1], z[k].max(top).min(top + (run[i] - run[k]) * 0.12)]).collect();
        // how far back the walls stand, bed by bed: 45 degrees where the rock is weak to near upright where strong
        // (judgment)
        let mut setback = Vec::new();
        let mut back = 0.0;
        for k in 0..220 {
            let u = rock(x, y, foot + 2.0 * f64::from(k) + 1.0).0;
            let angle = (44.0 + (u - 15.0) * 0.38).clamp(44.0, 86.0f64);
            back += 2.0 / angle.to_radians().tan();
            let z = dipped(x, y, foot + 2.0 * f64::from(k));
            let bed = bed_of(z + 2.0);
            if bed_of(z) != bed {
                back += 0.6 + 4.2 * hash(bed, 73).powi(2);
            }
            setback.push(back as f32);
        }
        let width = (18.0 * (q / 37.8).sqrt() * LIP_SPREAD).max(4.0);
        let f = Fall {
            lip: [x, y],
            dir: [dx / l, dy / l],
            top,
            foot,
            q,
            width,
            up,
            down,
            cap,
            weak,
            cap_rock,
            under_rock,
            setback,
            sea,
            wind: f64::from(s.cells[(cy * W + cx) as usize].wind) / 10.0,
            boulders: Vec::new(),
            box_min: [0.0; 2],
            box_max: [0.0; 2],
        };
        let score = f.height() * f.width * (1.0 + 0.25 * weak);
        found.push((score, f));
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut out: Vec<Fall> = Vec::new();
    for (_, f) in found {
        if out.len() < GREAT && out.iter().all(|o| (o.lip[0] - f.lip[0]).hypot(o.lip[1] - f.lip[1]) > APART_M) {
            out.push(f);
        }
    }
    out.sort_by(|a, b| (b.height() * b.width).total_cmp(&(a.height() * a.width)));
    out
}

/// Each cell's water per area drained, m/s (as the fine channels are cut with, `Voxels::with_fine`).
fn water_per_area(s: &Settings) -> Vec<f64> {
    let area = voxel::drained(s);
    (0..(W * H) as usize)
        .map(|i| {
            let c = &s.cells[i];
            if c.water != Water::Land || c.river == 0 {
                return 0.0;
            }
            f64::from(c.river) * 1000.0 / (365.25 * 86400.0) / (f64::from(area[i]) * CELL_M * CELL_M)
        })
        .collect()
}

/// A steep step of a river on the fine ground: where, its discharge, and the drop over the next so many metres.
#[derive(Clone, Copy, Debug)]
pub struct Step {
    pub at: [f64; 2],
    pub z: f64,
    pub q: f64,
    pub drop: [f64; 3],
}

pub const SPANS: [f64; 3] = [100.0, 300.0, 900.0];

fn steps_in(t: &Tile, qa: &[f64], q_min: f64) -> Vec<Step> {
    let mut out = Vec::new();
    for k in 0..t.n * t.n {
        let (x, y) = t.xy(k);
        if !t.core(x, y) || t.z[k] < 1.0 {
            continue;
        }
        let (cx, cy) = ((x / CELL_M).floor() as i32, (y / CELL_M).floor() as i32);
        if cx < 0 || cy < 0 || cx >= W || cy >= H {
            continue;
        }
        let q = qa[(cy * W + cx) as usize] * f64::from(t.area[k]);
        if q < q_min {
            continue;
        }
        let z0 = f64::from(t.z[k]);
        let (mut at, mut run, mut drop) = (k, 0.0, [0.0f64; 3]);
        while run < SPANS[2] {
            let r = t.recv[at] as usize;
            if r == at {
                break;
            }
            let (a, b) = (t.xy(at), t.xy(r));
            run += (a.0 - b.0).hypot(a.1 - b.1);
            at = r;
            let d = z0 - f64::from(t.z[at]).max(0.0);
            for (n, span) in SPANS.iter().enumerate() {
                if run <= *span + 1.0 {
                    drop[n] = drop[n].max(d);
                }
            }
        }
        out.push(Step { at: [x, y], z: z0, q, drop });
    }
    out
}

/// Every steep river step of the realm, read from the fine cache's tiles (made ones only), greatest first, one a
/// neighbourhood of `apart` metres.
pub fn survey(s: &Settings, dir: &Path, q_min: f64, apart: f64, score: impl Fn(&Step) -> f64 + Sync) -> Vec<Step> {
    let qa = water_per_area(s);
    let keys: Vec<(i32, i32)> = (0..(f64::from(H) * CELL_M / fine::TILE_M).ceil() as i32).flat_map(|y| (0..(f64::from(W) * CELL_M / fine::TILE_M).ceil() as i32).map(move |x| (x, y))).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let all = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|sc| {
        for _ in 0..10 {
            sc.spawn(|| loop {
                let n = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some(&key) = keys.get(n) else { break };
                let path = dir.join(format!("fine-v7-{:08x}-{}-{}.bin", s.roll, key.0, key.1));
                let Some(t) = std::fs::read(path).ok().and_then(|b| Tile::from_bytes(&b)) else { continue };
                let mut st = steps_in(&t, &qa, q_min);
                st.sort_by(|a, b| score(b).total_cmp(&score(a)));
                let mut kept: Vec<Step> = Vec::new();
                for p in st {
                    if score(&p) <= 0.0 || kept.len() >= 8 {
                        break;
                    }
                    if kept.iter().all(|k| (k.at[0] - p.at[0]).hypot(k.at[1] - p.at[1]) > apart) {
                        kept.push(p);
                    }
                }
                all.lock().unwrap().extend(kept);
            });
        }
    });
    let mut st = all.into_inner().unwrap();
    st.sort_by(|a, b| score(b).total_cmp(&score(a)).then(a.at[0].total_cmp(&b.at[0])));
    let mut kept: Vec<Step> = Vec::new();
    for p in st {
        if kept.iter().all(|k| (k.at[0] - p.at[0]).hypot(k.at[1] - p.at[1]) > apart) {
            kept.push(p);
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one() -> Fall {
        let setback: Vec<f32> = (1..220).map(|k| k as f32 * 0.6).collect();
        let mut f = Fall {
            lip: [1000.0, 1000.0],
            dir: [1.0, 0.0],
            top: 220.0,
            foot: 20.0,
            q: 300.0,
            width: 68.0,
            up: vec![[800.0, 1000.0, 224.0], [1000.0, 1000.0, 220.0]],
            down: vec![[1000.0, 1000.0, 20.0], [1600.0, 1000.0, 18.0]],
            cap: 20.0,
            weak: 0.4,
            cap_rock: Rock::Basalt,
            under_rock: Rock::Shale,
            setback,
            sea: false,
            wind: 3.0,
            boulders: Vec::new(),
            box_min: [0.0; 2],
            box_max: [0.0; 2],
        };
        f.lay_boulders();
        f.bounds();
        f
    }

    #[test]
    fn a_fall_is_kept_and_read_back() {
        let f = one();
        let back = read(&write(std::slice::from_ref(&f))).expect("reads");
        assert_eq!(back.len(), 1);
        assert_eq!((back[0].lip, back[0].top, back[0].foot, back[0].cap_rock), (f.lip, f.top, f.foot, f.cap_rock));
        assert_eq!((back[0].up.clone(), back[0].down.clone(), back[0].setback.clone()), (f.up.clone(), f.down.clone(), f.setback.clone()));
    }

    #[test]
    fn the_recess_stays_under_the_cap_and_the_walls_only_rise() {
        let f = one();
        let (lo, hi) = f.recess_span(0.0, 4.0).expect("open behind the curtain");
        assert!(lo > f.foot && hi < f.top - 3.0 && hi > lo + 20.0, "{lo} {hi}");
        assert!(f.recess_span(0.0, f.recess(0.0) + 0.1).is_none());
        let mut last = 0.0;
        for k in 0..400 {
            let h = f.wall(f64::from(k) * 0.5);
            assert!(h >= last - 1.0e-6, "{k}: {h} under {last}");
            last = h;
        }
        let (_, radius, depth) = f.pool();
        assert!(radius > 20.0 && depth > 3.0 && depth < 40.0);
        assert!(f.throw(13.2) > 10.0 && f.throw(13.2) < 80.0);
    }

    #[test]
    fn the_blocks_lie_on_the_gorge_floor_below_the_face() {
        let f = one();
        assert!(f.boulders.len() > 40);
        for b in &f.boulders {
            assert!(b.top > b.base && b.top - b.base < 12.0 && b.base < f.foot + 1.0);
            assert!(b.at[0] > f.lip[0] - 2.0, "behind the face: {:?}", b.at);
        }
    }
}
