//! THE GREAT HALLS: the open space the cave records hold and the passages do not draw.
//!
//! A cave record (`fluids::Cave`) says what share of its bed stands open under its cell. `voxel::passages` draws one
//! trunk of a fixed bore whatever that share is, so most of the recorded void is not in the voxels (seed 22: 43 km3
//! recorded, 3.9 % drawn). This module opens the rest of it for the caves sour water ate from below (`Cave::sour`,
//! dry ones), as chambers with galleries between them. Nothing else changes: a chamber is ordinary `Seg` pieces (a
//! point piece with a dome over it), so the digger, the collapse engine, the maturing and the renderer already read it.
//! Off unless a caller asks (`open`), and the world without it is byte for byte what it was.
//!
//! What the simulation decides: which caves, the bed (depth, thickness), the volume (`open` x bed x cell, less what is
//! already drawn), the host rock's mass strength and the weight on it. How big a room stands and how much rock is left
//! as pillars follow from the ratio of those last two, so halls deeper down are smaller with thicker pillars, and
//! where the weight exceeds what the rock can bear nothing is opened.
//!
//! `judgment:` every constant below, and the layout (rooms on a jittered grid outward from the cell's middle, each
//! a cluster of overlapping domes with pockets in its walls and roof, and fallen roof on the floor, `Rubble`). No
//! cave survey was read for them.
//!
//! The strength comes from the composition the chemistry holds at the bed, which is often not the rock the geology
//! names there (`makeup`: "the two simulations are not one history").
//!
//! Open question for the world's chemistry, not settled here: `fluids` gives a sour cave 6 % of its bed on top of what
//! the water dissolves, but sour gas makes sulphuric acid only with free oxygen, and this world's air has none.

use std::collections::HashMap;

use super::fluids::Cave;
use super::voxel::{Column, Mat, Passages, Seg, CELL_M};

/// Rock overhead, kg/m3.
const OVERBURDEN_KG_M3: f64 = 2650.0;
/// Under this ratio of rock-mass strength to the weight on it, no room is opened: the rock would crush.
const CRUSH_RATIO: f64 = 1.2;
/// A room's span, m, per unit of that ratio, and the bounds on it.
const SPAN_PER_RATIO_M: f64 = 24.0;
const SPAN_M: (f64, f64) = (14.0, 90.0);
/// The most of a level's plan that rooms may take (the rest is pillar).
const PLAN_SHARE: (f64, f64) = (0.08, 0.4);
/// A room's dished floor (its depth below the rim, doubled), m; and the rock left between levels, m.
const DISH_M: f64 = 5.0;
const FLOOR_ROCK_M: f64 = 8.0;
/// The galleries between rooms, m.
const GALLERY_W_M: f64 = 5.0;
const GALLERY_H_M: f64 = 4.0;
/// A room's span, as a share of the widest its rock holds: the smallest and the largest.
const SPAN_SPREAD: (f64, f64) = (0.45, 1.0);
/// The domes of a room hold about this much more than its main dome alone.
const LOBES: f64 = 1.4;
/// The rock a room keeps over it, in spans; and how far over its dome the roof pockets bite, in radii.
const COVER_SPANS: f64 = 0.4;
const CUPOLA_BITE: f64 = 0.2;
/// Broken walls: side pockets at the floor's rim, and pockets eaten up into the roof, per room.
const ALCOVES: u32 = 7;
const CUPOLAS: u32 = 5;

/// What was opened.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Report {
    /// Sour dry caves looked at; those given rooms; those whose rock would crush; those whose bed is too thin.
    pub caves: usize,
    pub opened: usize,
    pub crushed: usize,
    pub thin: usize,
    pub rooms: usize,
    /// The recorded void not drawn by the passages, in the caves looked at, m3; and how much of it rooms now hold.
    pub missing_m3: f64,
    pub opened_m3: f64,
}

/// One opened room, for whoever wants to go there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Room {
    /// The middle of its floor (map metres, and height against the sea).
    pub floor: [f64; 3],
    pub span: f64,
    pub height: f64,
    /// Which cave of the list it belongs to.
    pub cave: usize,
}

/// FALLEN ROOF: what lies on a hall's floor. A mound of broken rock under the roof's high point and slabs strewn over
/// the middle of the floor, of the host bed's own rock, added to a column's `fills` as it is read. `judgment:` the
/// mound's height (a sixth of the room's), the number of slabs and their sizes (many small, few large).
pub struct Rubble {
    rooms: Vec<(Room, Mat)>,
    bins: HashMap<(i32, i32), Vec<u32>>,
}

const RUBBLE_BIN_M: f64 = 32.0;
/// Blocks keep within this share of the room's radius, clear of the gallery mouths.
const STREWN: f64 = 0.74;

impl Rubble {
    pub fn new(rooms: &[Room], mat: impl Fn(&Room) -> Mat) -> Rubble {
        let mut bins: HashMap<(i32, i32), Vec<u32>> = HashMap::new();
        let list: Vec<(Room, Mat)> = rooms.iter().map(|r| (*r, mat(r))).collect();
        let b = |v: f64| (v / RUBBLE_BIN_M).floor() as i32;
        for (k, (r, _)) in list.iter().enumerate() {
            let reach = r.span * 0.5;
            for j in b(r.floor[1] - reach)..=b(r.floor[1] + reach) {
                for i in b(r.floor[0] - reach)..=b(r.floor[0] + reach) {
                    bins.entry((i, j)).or_default().push(k as u32);
                }
            }
        }
        Rubble { rooms: list, bins }
    }

    /// Lay the blocks of whatever halls lie over or under a point into its column.
    pub fn fill(&self, col: &mut Column, mx: f64, my: f64) {
        let Some(near) = self.bins.get(&((mx / RUBBLE_BIN_M).floor() as i32, (my / RUBBLE_BIN_M).floor() as i32)) else { return };
        for &k in near {
            let (room, mat) = &self.rooms[k as usize];
            let r = room.span / 2.0;
            let (dx, dy) = (mx - room.floor[0], my - room.floor[1]);
            let d = dx.hypot(dy);
            if d >= r || room.floor[2] > col.ground {
                continue;
            }
            let (a, b) = (room.floor[0] as i32, room.floor[1] as i32 * 31 + room.floor[2] as i32);
            // the mound, lumpy
            let lump = 0.75 + 0.4 * lumps(mx, my, 8.0, 0x10bb) + 0.08 * lumps(mx, my, 2.5, 0x10bc);
            let mut top = (room.height / 6.0) * (1.0 - d / (0.55 * r)).max(0.0) * lump;
            // the blocks: each a slab lying on its broad face over the mound, on its own turn and a little tilted
            let mound = top;
            let blocks = ((r / 4.0).powi(2) as u32).clamp(4, 70);
            for n in 0..blocks {
                let size = 1.0 + (0.3 * r).min(8.0) * unit(a, b, 0x200 + n).powi(3);
                let (ang, out) = (unit(a, b, 0x400 + n) * std::f64::consts::TAU, STREWN * r * unit(a, b, 0x600 + n).sqrt());
                let (px, py) = (dx - ang.cos() * out, dy - ang.sin() * out);
                if px.abs() > size || py.abs() > size {
                    continue;
                }
                let turn = unit(a, b, 0x800 + n) * std::f64::consts::TAU;
                let (s, c) = turn.sin_cos();
                let (u, v) = (px * c + py * s, -px * s + py * c);
                let wide = size * (0.35 + 0.25 * unit(a, b, 0xa00 + n));
                if u.abs() > 0.5 * size || v.abs() > wide {
                    continue;
                }
                // no thicker than half its narrow side
                let thick = wide.min(0.5 * size) * (0.5 + 0.5 * unit(a, b, 0x1000 + n));
                let tilt = (unit(a, b, 0xc00 + n) - 0.5) * 0.35 * u + (unit(a, b, 0xe00 + n) - 0.5) * 0.35 * v;
                top = f64::max(top, mound + thick + tilt);
            }
            if top > 0.2 {
                col.fills.push((room.floor[2] - 1.0, room.floor[2] + top, *mat));
            }
        }
    }
}

/// The open volume a cave's record holds under its cell, m3.
pub fn recorded_m3(c: &Cave) -> f64 {
    c.open as f64 / 1000.0 * f64::from(c.thick.max(1)) * CELL_M * CELL_M
}

/// The span a room can have, and the share of a level's plan rooms can take, where the rock mass bears `strength_pa`
/// at `depth_m` under `gravity`. None where it would crush.
pub fn stands(strength_pa: f64, depth_m: f64, gravity: f64) -> Option<(f64, f64)> {
    let weight = OVERBURDEN_KG_M3 * gravity * depth_m.max(1.0);
    let ratio = strength_pa / weight;
    if ratio < CRUSH_RATIO {
        return None;
    }
    Some(((SPAN_PER_RATIO_M * ratio).clamp(SPAN_M.0, SPAN_M.1), (1.0 - 1.0 / ratio).clamp(PLAN_SHARE.0, PLAN_SHARE.1)))
}

/// The void of one dome of radius `r`: a dished floor `DISH_M` and a parabola of rise `arch` over it, m3.
fn dome_m3(r: f64, arch: f64) -> f64 {
    2.0 * std::f64::consts::PI * r * r * (DISH_M / 3.0 + arch / 4.0)
}

fn unit(a: i32, b: i32, salt: u32) -> f64 {
    f64::from(crate::hash(a, b, salt) % 10_000) / 10_000.0
}

/// Smooth lumps, 0 to 1, on a grid `step` metres wide.
fn lumps(x: f64, y: f64, step: f64, salt: u32) -> f64 {
    let (fx, fy) = (x / step, y / step);
    let (i, j) = (fx.floor() as i32, fy.floor() as i32);
    let (u, v) = (fx - fx.floor(), fy - fy.floor());
    let a = unit(i, j, salt) * (1.0 - u) + unit(i + 1, j, salt) * u;
    let b = unit(i, j + 1, salt) * (1.0 - u) + unit(i + 1, j + 1, salt) * u;
    a * (1.0 - v) + b * v
}

/// Open the halls of a cave list. `strength_pa` is the rock-mass compressive strength of a cave's host bed;
/// `ground_m` the height of the surface over a map point (a room keeps `COVER_SPANS` of rock over it, or is not opened).
pub fn open(
    mut caves: Vec<Passages>,
    strength_pa: impl Fn(&Cave) -> f64,
    ground_m: impl Fn(f64, f64) -> f64,
    gravity: f64,
) -> (Vec<Passages>, Vec<Room>, Report) {
    let mut report = Report::default();
    let mut rooms = Vec::new();
    for (ci, p) in caves.iter_mut().enumerate() {
        let c = p.cave;
        if !c.sour || c.flooded {
            continue;
        }
        report.caves += 1;
        let missing = (recorded_m3(&c) - p.void_m3).max(0.0);
        report.missing_m3 += missing;
        let thick = p.top_m - p.bot_m;
        let Some((span, share)) = stands(strength_pa(&c), f64::from(c.depth) + thick / 2.0, gravity) else {
            report.crushed += 1;
            continue;
        };
        // a room no taller than half its span, inside its bed
        let height = (0.5 * span).min(thick - 3.0);
        if height < DISH_M + 1.0 {
            report.thin += 1;
            continue;
        }
        // a grid whose cells give each room its share of the plan, levels with rock between them
        let step = span / 2.0 * (std::f64::consts::PI / share).sqrt();
        let side = (((CELL_M - 2.0 * span) / step).floor() as i32 + 1).max(1);
        let levels = (((thick + FLOOR_ROCK_M) / (height + FLOOR_ROCK_M)).floor() as i32).max(1);
        // the smallest room still worth opening
        if missing < 0.5 * dome_m3(SPAN_SPREAD.0 * span / 2.0, (SPAN_SPREAD.0 * height - DISH_M).max(1.0)) * LOBES {
            continue;
        }
        let (cx, cy) = ((f64::from(c.at.0) + 0.5) * CELL_M, (f64::from(c.at.1) + 0.5) * CELL_M);
        let key = c.at.0 * 1009 + c.at.1 * 9176 + c.bed as i32;
        // the middle level is where the trunk runs
        let mid = (p.top_m + p.bot_m) / 2.0;
        let base = (mid - 0.5 * (f64::from(levels) * (height + FLOOR_ROCK_M) - FLOOR_ROCK_M)).max(p.bot_m);
        let mut sites: Vec<(f64, i32, i32, i32)> = Vec::with_capacity((side * side * levels) as usize);
        for l in 0..levels {
            for j in 0..side {
                for i in 0..side {
                    let (u, v) = (f64::from(i) - f64::from(side - 1) / 2.0, f64::from(j) - f64::from(side - 1) / 2.0);
                    let away = (f64::from(l) - f64::from(levels - 1) / 2.0).abs();
                    // outward from the trunk, ragged at the edge
                    let order = u.hypot(v) + 0.8 * away + 1.4 * unit(key + i * 31 + l * 977, j, 0x4a11);
                    sites.push((order, i, j, l));
                }
            }
        }
        sites.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the highest water standing in this cave's own passages: a room under it would be a bubble of air
        let water = p.segs.iter().map(|s| s.table).filter(|t| t.is_finite()).fold(f64::NEG_INFINITY, f64::max);
        let first = rooms.len();
        let mut opened = 0.0;
        p.standing_from = p.standing_from.min(p.segs.len());
        for &(_, i, j, l) in &sites {
            let k = key + i * 31 + l * 977;
            // no two alike: up to the widest the rock holds, and each at its own height within its level
            let spread = SPAN_SPREAD.0 + (SPAN_SPREAD.1 - SPAN_SPREAD.0) * unit(k, j, 4).sqrt();
            let (span, tall) = (span * spread, (height * spread * (0.75 + 0.35 * unit(k, j, 5))).clamp(DISH_M + 1.0, height));
            let (r, arch) = (span / 2.0, tall - DISH_M);
            let one = dome_m3(r, arch) * LOBES;
            if opened + 0.5 * one > missing {
                break;
            }
            let slack = (step - span).max(0.0);
            let x = cx + (f64::from(i) - f64::from(side - 1) / 2.0) * step + (unit(k, j, 1) - 0.5) * slack;
            let y = cy + (f64::from(j) - f64::from(side - 1) / 2.0) * step + (unit(k, j, 2) - 0.5) * slack;
            let floor = base + f64::from(l) * (height + FLOOR_ROCK_M) + unit(k, j, 6) * (height - tall);
            // the bed is measured from the cell's height; the true surface can dip into it
            let roof = floor + tall + CUPOLA_BITE * r;
            let thin = [(0.0, 0.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)].iter().any(|&(u, v)| ground_m(x + u * r, y + v * r) - roof < COVER_SPANS * span);
            if thin || floor < water {
                continue;
            }
            opened += one;
            // three domes: the main one and two smaller leaning off it
            let turn = unit(k, j, 3) * std::f64::consts::TAU;
            for (n, (off, rr, rise, drop)) in [(0.0, 1.0, 1.0, 0.0), (0.7, 0.68, 0.75, 1.0), (0.78, 0.55, 0.55, -1.5)].into_iter().enumerate() {
                let a = turn + n as f64 * 2.3 + unit(k, j, 10 + n as u32);
                let at = [x + a.cos() * off * r, y + a.sin() * off * r, floor + DISH_M / 2.0 + drop];
                let arch = (arch * rise).min(p.top_m - at[2] - DISH_M / 2.0).max(0.5);
                p.segs.push(Seg { a: at, b: at, w: span * rr, h: DISH_M, canyon: 0.0, arch, table: f64::NEG_INFINITY });
            }
            for n in 0..ALCOVES {
                let a = turn + std::f64::consts::TAU * (f64::from(n) + unit(k, j, 20 + n)) / f64::from(ALCOVES);
                let rr = r * (0.14 + 0.2 * unit(k, j, 40 + n));
                let off = r * (0.82 + 0.24 * unit(k, j, 60 + n));
                let at = [x + a.cos() * off, y + a.sin() * off, floor + DISH_M / 2.0 + 5.0 * (unit(k, j, 80 + n) - 0.4)];
                let rise = (rr * (0.4 + 1.1 * unit(k, j, 100 + n))).min(p.top_m - at[2] - DISH_M / 2.0).max(0.5);
                p.segs.push(Seg { a: at, b: at, w: 2.0 * rr, h: DISH_M.min(rr), canyon: 0.0, arch: rise, table: f64::NEG_INFINITY });
            }
            for n in 0..CUPOLAS {
                let a = unit(k, j, 120 + n) * std::f64::consts::TAU;
                let rr = r * (0.13 + 0.17 * unit(k, j, 140 + n));
                let off = r * 0.62 * unit(k, j, 160 + n);
                // up under the dome's own roof at that distance, biting a little higher
                let roof = floor + DISH_M / 2.0 + arch * (1.0 - (off / r).powi(2));
                // (its own top is a radius over `z`; half the rock between levels stays)
                let z = (roof - 0.2 * rr).min(p.top_m - rr).min(floor + tall + FLOOR_ROCK_M / 2.0 - rr);
                if z > floor + DISH_M {
                    // drawn out along the cave's main joint set, where the water found its way up
                    let joint = unit(p.cave.at.0, p.cave.at.1, 0x701) * std::f64::consts::PI + 0.35 * (unit(k, j, 180 + n) - 0.5);
                    let half = rr * 1.5 * unit(k, j, 200 + n);
                    let (px, py) = (x + a.cos() * off, y + a.sin() * off);
                    let (jx, jy) = (joint.cos() * half, joint.sin() * half);
                    p.segs.push(Seg { a: [px - jx, py - jy, z], b: [px + jx, py + jy, z], w: 1.4 * rr, h: 1.3 * rr, canyon: 0.0, arch: 0.35 * rr, table: f64::NEG_INFINITY });
                }
            }
            // a gallery to the nearest room already open (the first one to the trunk)
            let here = [x, y, floor + GALLERY_H_M / 2.0];
            let to = rooms[first..]
                .iter()
                .map(|o: &Room| [o.floor[0], o.floor[1], o.floor[2] + GALLERY_H_M / 2.0])
                .min_by(|a, b| {
                    let far = |q: &[f64; 3]| (q[0] - x).hypot(q[1] - y) + 4.0 * (q[2] - here[2]).abs();
                    far(a).total_cmp(&far(b))
                })
                .unwrap_or([cx, cy, mid]);
            p.segs.push(Seg { a: to, b: here, w: GALLERY_W_M, h: GALLERY_H_M, canyon: 0.0, arch: 0.0, table: f64::NEG_INFINITY });
            rooms.push(Room { floor: [x, y, floor], span, height: tall, cave: ci });
        }
        if rooms.len() == first {
            continue;
        }
        p.void_m3 += opened;
        report.opened += 1;
        report.rooms += rooms.len() - first;
        report.opened_m3 += opened;
    }
    (caves, rooms, report)
}

#[cfg(test)]
#[path = "../../tests/world/halls__tests.rs"]
mod tests;
