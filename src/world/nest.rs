//! The nest: each square of the realm holds smaller squares, and each of
//! those smaller ones again (a matryoshka). A cell of a kilometre holds 16 x
//! 16 plots of 62.5 m; a plot holds 4 x 4 patches of about 16 m.
//!
//! Nothing is ever one thing. A square's rock is a mix: its own beds, the
//! rocks that always come with its main rock (granite carries quartz veins
//! and dykes of basalt; sandstone carries partings of shale), and a share
//! of each neighbour's rock, which is the ground along their shared edge
//! where one grades into the other. Its soil is a mix of stone, sand, silt,
//! clay and the dead, and its ore a few parts per million of each ore.
//!
//! Drilling down, a square's mix is shared out among its children, and
//! where each part goes is the work of a named process at the child's own
//! size (`Process`): a neighbour's rock to the children along that
//! neighbour's edge, the bed the ground cuts at a child's height to that
//! child, dykes and lodes along their lines, stones to crests and steep
//! ground, fines and the dead to hollows, soil deepest where it gathers.
//! At the next level down the same: a patch by the edge of its plot takes
//! more of the rock of the plot across that edge.
//!
//! The guardrails, held by the tests at every level:
//!
//! - **Nothing is made or lost.** Added up, the children are exactly the
//!   parent: every part of the rock and of the soil, the soil's depth, and
//!   every ore.
//! - **Every child is a true mix.** Its rock parts and its soil parts each
//!   sum to a thousand, and none is below nothing.
//! - **No rock from nowhere.** Every rock in a child is in its parent's mix.
//! - **Every difference has a cause** (`Process`).
//!
//! Whole numbers only, so a host and a guest, Rust and the page, nest the
//! same world alike.

use super::ecology::Soil;
use super::geology::{vnoise, Rock, Water, H, ROCKS, W};
use super::settings::Settings;
use crate::hash;

/// Plots a side in a cell, and patches a side in a plot.
pub const PLOTS: i32 = 16;
pub const PATCHES: i32 = 4;
/// A plot's side in decimetres (62.5 m).
pub const PLOT_DM: i32 = 625;
/// Rocks a mix keeps (`ROCKS`).
pub const KINDS: usize = 18;

/// The parts of a soil, in a thousand: stones, sand, silt, clay, and the
/// dead and rotting (organic).
pub const PARTS: usize = 5;
pub const PART_NAMES: [&str; PARTS] = ["stone", "sand", "silt", "clay", "organic"];

/// The ores the nest keeps, in parts per million of the ground's top.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Ore {
    Mithril,
    Adamant,
    Starmetal,
    Deepglass,
    Sunstone,
    Iron,
    Coal,
    Salt,
    Garnet,
    Amber,
    Emerald,
    Sapphire,
    Amethyst,
}

pub const ORES: [Ore; 13] = [
    Ore::Mithril,
    Ore::Adamant,
    Ore::Starmetal,
    Ore::Deepglass,
    Ore::Sunstone,
    Ore::Iron,
    Ore::Coal,
    Ore::Salt,
    Ore::Garnet,
    Ore::Amber,
    Ore::Emerald,
    Ore::Sapphire,
    Ore::Amethyst,
];

impl Ore {
    pub fn name(self) -> &'static str {
        match self {
            Ore::Mithril => "mithril",
            Ore::Adamant => "adamant",
            Ore::Starmetal => "starmetal",
            Ore::Deepglass => "deepglass",
            Ore::Sunstone => "sunstone",
            Ore::Iron => "iron",
            Ore::Coal => "coal",
            Ore::Salt => "salt",
            Ore::Garnet => "garnet",
            Ore::Amber => "amber",
            Ore::Emerald => "emerald",
            Ore::Sapphire => "sapphire",
            Ore::Amethyst => "amethyst",
        }
    }

    /// The rock a bedded ore lies in (it is found where that rock is), or
    /// none for an ore that runs in veins.
    pub fn bedded(self) -> Option<Rock> {
        match self {
            Ore::Iron => Some(Rock::Ironstone),
            Ore::Coal => Some(Rock::Coal),
            Ore::Salt => Some(Rock::Salt),
            _ => None,
        }
    }
}

/// The causes siblings may differ by. Each shares a parent's amount out
/// among its children by a weight; nothing else moves anything.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Process {
    /// A neighbour's rock lies along the edge it shares.
    Contact,
    /// The bed the ground cuts at a child's height is that child's rock.
    Outcrop,
    /// Dykes and veins of a rock's companions, and lode ores, run in lines.
    Veins,
    /// Stones are left where soil creeps off: crests and steep ground.
    Creep,
    /// Sand settles on footslopes and flats.
    Footslope,
    /// Silt and clay settle in hollows and on the flat.
    Settling,
    /// The dead pile up where water stands.
    Waterlogging,
    /// Soil is thickest in hollows and on the flat, thinnest on crests.
    Depth,
    /// Under a plot: boulders gathered in fields, fines between them.
    Clumping,
}

/// What a square is made of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Makeup {
    /// Rock at and just under the surface, parts in a thousand (`ROCKS`).
    pub rock: [i64; KINDS],
    /// Soil parts in a thousand (`PART_NAMES`).
    pub soil: [i64; PARTS],
    /// Soil depth, centimetres.
    pub depth: i64,
    /// Ore, parts per million (`ORES`).
    pub ore: [i64; 13],
}

impl Default for Makeup {
    fn default() -> Makeup {
        Makeup { rock: [0; KINDS], soil: [0; PARTS], depth: 0, ore: [0; 13] }
    }
}

impl Makeup {
    /// The rock it has most of.
    pub fn main_rock(&self) -> Rock {
        ROCKS[(0..KINDS).max_by_key(|&k| (self.rock[k], std::cmp::Reverse(k))).unwrap_or(0)]
    }
}

/// One plot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Plot {
    /// Height above the sea, decimetres.
    pub height: i32,
    /// The bed the ground cuts at its height (from its own cell's beds).
    pub outcrop: Rock,
    /// How steep (drop to the lowest neighbour, per thousand), and how it
    /// bends: above nothing a crest, below a hollow (decimetres).
    pub slope: i32,
    pub bend: i32,
    pub makeup: Makeup,
}

fn rk(r: Rock) -> usize {
    ROCKS.iter().position(|q| *q == r).unwrap_or(0)
}

/// The rocks that always come with a rock, parts in a thousand of it.
pub fn companions(r: Rock) -> &'static [(Rock, i64)] {
    match r {
        Rock::Granite => &[(Rock::Quartzite, 15), (Rock::Basalt, 10)],
        Rock::Gneiss => &[(Rock::Granite, 30), (Rock::Schist, 30)],
        Rock::Schist => &[(Rock::Quartzite, 20), (Rock::Gneiss, 20)],
        Rock::Basalt => &[(Rock::Tuff, 30)],
        Rock::Tuff => &[(Rock::Basalt, 40)],
        Rock::Seafloor => &[(Rock::Basalt, 40)],
        Rock::Sandstone => &[(Rock::Shale, 60), (Rock::Ironstone, 5)],
        Rock::Shale => &[(Rock::Sandstone, 50), (Rock::Limestone, 20)],
        Rock::Limestone => &[(Rock::Shale, 40), (Rock::Chalk, 10)],
        Rock::Chalk => &[(Rock::Limestone, 30)],
        Rock::Slate => &[(Rock::Quartzite, 20)],
        Rock::Marble => &[(Rock::Schist, 20)],
        Rock::Quartzite => &[(Rock::Schist, 20)],
        Rock::Breccia => &[(Rock::Sandstone, 60), (Rock::Granite, 30)],
        Rock::Coal => &[(Rock::Shale, 100)],
        Rock::Peat => &[(Rock::Shale, 30)],
        Rock::Salt => &[(Rock::Shale, 40)],
        Rock::Ironstone => &[(Rock::Shale, 60)],
    }
}

// ── Sharing out ──────────────────────────────────────────────────────────

/// Share a whole amount among children by their weights, exactly: each
/// gets its floor share, and what is left goes a unit each to those whose
/// share was cut most (the first of equals first).
pub fn share(total: i64, weights: &[i64]) -> Vec<i64> {
    let sum: i64 = weights.iter().sum();
    let n = weights.len() as i64;
    if sum <= 0 {
        return (0..n).map(|k| total / n + i64::from(k < total % n)).collect();
    }
    let mut out: Vec<i64> = weights.iter().map(|w| total * w / sum).collect();
    let left = total - out.iter().sum::<i64>();
    let mut order: Vec<usize> = (0..weights.len()).collect();
    order.sort_by_key(|&k| (std::cmp::Reverse(total * weights[k] % sum), k));
    for &k in order.iter().take(left as usize) {
        out[k] += 1;
    }
    out
}

/// Make every child's parts sum to a thousand by moving parts from the
/// fullest to the emptiest (so no part's total across the children moves).
fn to_thousands(rows: &mut [Vec<i64>]) {
    let sum = |r: &Vec<i64>| r.iter().sum::<i64>();
    let over: Vec<usize> = (0..rows.len()).filter(|&k| sum(&rows[k]) > 1000).collect();
    let under: Vec<usize> = (0..rows.len()).filter(|&k| sum(&rows[k]) < 1000).collect();
    let (mut a, mut b) = (0, 0);
    while a < over.len() && b < under.len() {
        let (i, j) = (over[a], under[b]);
        let need = (sum(&rows[i]) - 1000).min(1000 - sum(&rows[j]));
        // The part the full child has most of, that the empty child also
        // has (so no child takes a rock its makeup never had), else any.
        let parts = rows[i].len();
        let pick = (0..parts)
            .filter(|&p| rows[j][p] > 0)
            .max_by_key(|&p| (rows[i][p], std::cmp::Reverse(p)))
            .filter(|&p| rows[i][p] > 0)
            .unwrap_or_else(|| (0..parts).max_by_key(|&p| (rows[i][p], std::cmp::Reverse(p))).unwrap_or(0));
        let m = need.min(rows[i][pick]);
        rows[i][pick] -= m;
        rows[j][pick] += m;
        if sum(&rows[i]) == 1000 {
            a += 1;
        }
        if sum(&rows[j]) == 1000 {
            b += 1;
        }
    }
}

/// Share a parent's makeup among n children. `rock_w(r)`, `soil_w(p)`,
/// `ore_w(o)` give each child's weight for that part; `depth_w` for depth.
fn share_makeup(parent: &Makeup, n: usize, rock_w: &dyn Fn(usize) -> Vec<i64>, soil_w: &dyn Fn(usize) -> Vec<i64>, depth_w: &[i64], ore_w: &dyn Fn(usize) -> Vec<i64>) -> Vec<Makeup> {
    let mut kids = vec![Makeup::default(); n];
    let mut rock: Vec<Vec<i64>> = vec![vec![0; KINDS]; n];
    for r in 0..KINDS {
        if parent.rock[r] == 0 {
            continue;
        }
        for (k, v) in share(parent.rock[r] * n as i64, &rock_w(r)).into_iter().enumerate() {
            rock[k][r] = v;
        }
    }
    to_thousands(&mut rock);
    let mut soil: Vec<Vec<i64>> = vec![vec![0; PARTS]; n];
    for p in 0..PARTS {
        for (k, v) in share(parent.soil[p] * n as i64, &soil_w(p)).into_iter().enumerate() {
            soil[k][p] = v;
        }
    }
    to_thousands(&mut soil);
    for (k, v) in share(parent.depth * n as i64, depth_w).into_iter().enumerate() {
        kids[k].depth = v;
    }
    for o in 0..ORES.len() {
        if parent.ore[o] == 0 {
            continue;
        }
        for (k, v) in share(parent.ore[o] * n as i64, &ore_w(o)).into_iter().enumerate() {
            kids[k].ore[o] = v;
        }
    }
    for k in 0..n {
        kids[k].rock.copy_from_slice(&rock[k]);
        kids[k].soil.copy_from_slice(&soil[k]);
    }
    kids
}

// ── The level above: what a cell is made of ──────────────────────────────

/// A soil kind's parts, in a thousand.
pub fn parts_of(soil: Soil) -> [i64; PARTS] {
    match soil {
        Soil::Bare => [900, 60, 20, 10, 10],
        Soil::Sand => [60, 720, 120, 60, 40],
        Soil::Loam => [80, 400, 330, 150, 40],
        Soil::Clay => [40, 200, 300, 420, 40],
        Soil::Lime => [180, 200, 300, 260, 60],
        Soil::Silt => [20, 200, 580, 160, 40],
        Soil::Peat => [0, 40, 120, 60, 780],
        Soil::Salt => [50, 500, 250, 150, 50],
        Soil::Ash => [150, 450, 250, 100, 50],
        Soil::Frost => [250, 300, 250, 120, 80],
    }
}

/// A cell's own rock near the surface: its beds in the top 30 m by
/// thickness, with each main rock's companions taken out of it.
pub fn own_rock(s: &Settings, x: i32, y: i32) -> [i64; KINDS] {
    let mut samples = [0i64; KINDS];
    for k in 0..6 {
        samples[rk(s.rock_under(x, y, k * 5))] += 1;
    }
    let mut w = [0i64; KINDS];
    for r in 0..KINDS {
        if samples[r] == 0 {
            continue;
        }
        let part = samples[r] * 1000;
        let mut left = part;
        for &(c, per) in companions(ROCKS[r]) {
            let take = part * per / 1000;
            w[rk(c)] += take;
            left -= take;
        }
        w[r] += left;
    }
    let mut out = [0i64; KINDS];
    out.copy_from_slice(&share(1000, &w));
    out
}

/// The four edge neighbours of a cell, east, west, south, north.
pub const EDGES: [(i32, i32); 4] = [(1, 0), (-1, 0), (0, 1), (0, -1)];
/// Parts in a thousand of a cell that are the contact zone along each edge.
pub const CONTACT: i64 = 80;

fn metres_of(s: &Settings, x: i32, y: i32, rock: Rock) -> i64 {
    (0..10).filter(|k| s.rock_under(x, y, k * 10) == rock).count() as i64 * 10
}

/// What a cell is made of: the level the nest shares out. Its rock is its
/// own, with the contact zone along each edge taking the rock across it.
pub fn cell_makeup(s: &Settings, x: i32, y: i32) -> Makeup {
    let c = s.cell(x, y);
    let mut m = Makeup::default();
    let own = own_rock(s, x, y);
    let mut w = [0i64; KINDS];
    for r in 0..KINDS {
        w[r] = own[r] * (1000 - 4 * CONTACT);
    }
    for (dx, dy) in EDGES {
        let (nx, ny) = (x + dx, y + dy);
        let across = if nx < 0 || ny < 0 || nx >= W || ny >= H || s.cell(nx, ny).water == Water::Sea { own } else { own_rock(s, nx, ny) };
        for r in 0..KINDS {
            w[r] += across[r] * CONTACT;
        }
    }
    m.rock.copy_from_slice(&share(1000, &w));
    m.soil = parts_of(c.soil);
    // A rich soil holds more of the dead, taken from its stones and sand.
    let more = i64::from(c.rich) / 5;
    let from_stone = more.min(m.soil[0]);
    m.soil[0] -= from_stone;
    m.soil[1] -= more - from_stone;
    m.soil[4] += more;
    m.depth = i64::from(c.earth);
    let near = |t: (i16, i16)| (i32::from(t.0) - x).abs().max((i32::from(t.1) - y).abs());
    for l in &s.lodes {
        m.ore[l.what as usize] += match near(l.tile) {
            0 => 5000,
            1 => 600,
            _ => 0,
        };
    }
    for g in &s.gems {
        m.ore[8 + g.what as usize] += match near(g.tile) {
            0 => 400,
            1 => 50,
            _ => 0,
        };
    }
    m.ore[5] = metres_of(s, x, y, Rock::Ironstone) * 3000;
    m.ore[6] = metres_of(s, x, y, Rock::Coal) * 8000;
    m.ore[7] = metres_of(s, x, y, Rock::Salt) * 8000;
    m
}

// ── Plots ────────────────────────────────────────────────────────────────

/// A plot's height above the sea in decimetres, by its global plot place:
/// the cells' heights read straight between their middles, and the small
/// relief of rough country (as much as the cell differs from its
/// neighbours) laid over it.
pub fn plot_height(s: &Settings, gx: i32, gy: i32) -> i32 {
    let h = |x: i32, y: i32| i64::from(s.cell(x, y).height) * 10;
    let (ux, uy) = (i64::from(gx) * 2 + 1 - 16, i64::from(gy) * 2 + 1 - 16);
    let (cx, cy) = (ux.div_euclid(32), uy.div_euclid(32));
    let (fx, fy) = (ux - cx * 32, uy - cy * 32);
    let (cx, cy) = (cx as i32, cy as i32);
    let base = (h(cx, cy) * (32 - fx) * (32 - fy) + h(cx + 1, cy) * fx * (32 - fy) + h(cx, cy + 1) * (32 - fx) * fy + h(cx + 1, cy + 1) * fx * fy).div_euclid(1024);
    let (x, y) = (gx.div_euclid(PLOTS).clamp(0, W - 1), gy.div_euclid(PLOTS).clamp(0, H - 1));
    if s.cell(x, y).water != Water::Land {
        return base as i32;
    }
    let mut rough = 0i64;
    for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)] {
        rough = rough.max((h(x + dx, y + dy) - h(x, y)).abs());
    }
    let amp = (200 + rough * 3 / 10).min(4000);
    let seed = s.roll ^ 0x9e57;
    let n = i64::from(vnoise(gx, gy, 8, seed) * 3 + vnoise(gx, gy, 3, seed ^ 0x55)) / 4;
    (base + (n - 128) * amp / 128).max(10) as i32
}

/// The dyke and vein lines through a cell: one to three, each through a
/// point of the cell along one of eight ways, in plot units.
fn veins(s: &Settings, x: i32, y: i32) -> Vec<(i64, i64, i64, i64)> {
    const WAYS: [(i64, i64); 8] = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (2, -1), (1, -2)];
    let r = hash(x, y, s.roll ^ 0x7e17);
    let n = 1 + (r % 3) as i32;
    (0..n)
        .map(|k| {
            let q = hash(x * 7 + k, y * 13 - k, s.roll ^ 0x7e18);
            let (dx, dy) = WAYS[(q % 8) as usize];
            (i64::from((q >> 3) % 16), i64::from((q >> 8) % 16), dx, dy)
        })
        .collect()
}

/// A vein's pull on a place (twice its place in units of 1/scale plot):
/// strong on the line, falling off fast.
fn vein_weight(lines: &[(i64, i64, i64, i64)], px2: i64, py2: i64, scale: i64) -> i64 {
    let mut w = 1;
    for &(ax, ay, dx, dy) in lines {
        let cross = (px2 - (ax * 2 + 1) * scale) * dy - (py2 - (ay * 2 + 1) * scale) * dx;
        let d2 = cross * cross * 4 / ((dx * dx + dy * dy) * scale * scale);
        w += 4096 >> d2.min(12);
    }
    w
}

/// How near an edge a place is, as a pull (4096 on the edge, halving each
/// step in), for a child at `k` of `side` along that axis.
fn edge_pull(k: i32, side: i32, toward_high: bool) -> i64 {
    let d = if toward_high { side - 1 - k } else { k };
    4096 >> d.min(12)
}

/// A cell's plots, row by row.
pub fn plots(s: &Settings, x: i32, y: i32) -> Vec<Plot> {
    let n = (PLOTS * PLOTS) as usize;
    let parent = cell_makeup(s, x, y);
    let side = PLOTS + 2;
    let mut hz = vec![0i32; (side * side) as usize];
    for j in 0..side {
        for i in 0..side {
            hz[(j * side + i) as usize] = plot_height(s, x * PLOTS + i - 1, y * PLOTS + j - 1);
        }
    }
    let at = |i: i32, j: i32| hz[((j + 1) * side + i + 1) as usize];
    let cell_h = i32::from(s.cell(x, y).height) * 10;
    let mut out = Vec::with_capacity(n);
    for py in 0..PLOTS {
        for px in 0..PLOTS {
            let h = at(px, py);
            let nb = [at(px + 1, py), at(px - 1, py), at(px, py + 1), at(px, py - 1)];
            let drop = nb.iter().map(|&v| h - v).max().unwrap_or(0).max(0);
            let below = (cell_h - h).max(0) / 10;
            out.push(Plot { height: h, outcrop: s.rock_under(x, y, below), slope: drop * 1000 / PLOT_DM, bend: 4 * h - nb.iter().sum::<i32>(), makeup: Makeup::default() });
        }
    }
    // The rock across each edge (what the contact zone along it holds).
    let across: Vec<[i64; KINDS]> = EDGES
        .iter()
        .map(|&(dx, dy)| {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= W || ny >= H || s.cell(nx, ny).water == Water::Sea { own_rock(s, x, y) } else { own_rock(s, nx, ny) }
        })
        .collect();
    let own = own_rock(s, x, y);
    let lines = veins(s, x, y);
    let rock_w = |r: usize| -> Vec<i64> {
        (0..n)
            .map(|k| {
                let (px, py) = ((k as i32) % PLOTS, (k as i32) / PLOTS);
                // Contact: each edge's rock toward that edge.
                let pulls = [edge_pull(px, PLOTS, true), edge_pull(px, PLOTS, false), edge_pull(py, PLOTS, true), edge_pull(py, PLOTS, false)];
                let mut w = 0;
                for e in 0..4 {
                    w += across[e][r] * pulls[e] / 16;
                }
                // Outcrop: the cell's own rock where the ground cuts it, a
                // little of it everywhere else.
                w += own[r] * if rk(out[k].outcrop) == r { 400 } else { 20 };
                // Veins: a rock's companions (dykes, veins) along lines.
                if own[r] > 0 && own.iter().enumerate().any(|(q, &v)| v > 0 && q != r && companions(ROCKS[q]).iter().any(|c| rk(c.0) == r)) {
                    w += own[r] * vein_weight(&lines, i64::from(px) * 2 + 1, i64::from(py) * 2 + 1, 1) / 64;
                }
                w.max(1)
            })
            .collect()
    };
    let wet = i64::from(s.cell(x, y).table <= 2) * 200;
    let crest = |p: &Plot| i64::from(p.bend.max(0));
    let hollow = |p: &Plot| i64::from((-p.bend).max(0));
    let slope = |p: &Plot| i64::from(p.slope);
    let soil_w = |part: usize| -> Vec<i64> {
        out.iter()
            .map(|p| match part {
                0 => 100 + slope(p) / 4 + crest(p) / 10,
                1 => 100 + (300 - slope(p)).max(0) / 6,
                2 => 100 + hollow(p) / 10 + (200 - slope(p)).max(0) / 4,
                3 => 100 + hollow(p) / 6,
                _ => 100 + hollow(p) / 6 + wet * i64::from(p.slope < 60),
            })
            .collect()
    };
    let depth_w: Vec<i64> = out.iter().map(|p| (100 + hollow(p) / 5 + (400 - slope(p)).max(0) / 4 - crest(p) / 12).max(5)).collect();
    let ore_w = |o: usize| -> Vec<i64> {
        match ORES[o].bedded() {
            Some(rock) => out.iter().map(|p| if p.outcrop == rock { 60 } else { 1 }).collect(),
            None => (0..n as i64).map(|k| vein_weight(&lines, (k % i64::from(PLOTS)) * 2 + 1, (k / i64::from(PLOTS)) * 2 + 1, 1)).collect(),
        }
    };
    let kids = share_makeup(&parent, n, &rock_w, &soil_w, &depth_w, &ore_w);
    for (p, m) in out.iter_mut().zip(kids) {
        p.makeup = m;
    }
    out
}

// ── Patches ──────────────────────────────────────────────────────────────

/// A plot's patches, row by row. Its makeup shared again: a patch by an
/// edge of its plot takes more of the rock of the plot across that edge
/// (`beside`: the plots east, west, south, north, or the plot itself where
/// there is none), boulders gather in fields with the fines between them,
/// and the ore keeps to the same veins drawn finer.
pub fn patches(s: &Settings, x: i32, y: i32, plot: usize, of: &Plot, beside: [&Makeup; 4]) -> Vec<Makeup> {
    let n = (PATCHES * PATCHES) as usize;
    let (px, py) = ((plot as i32) % PLOTS, (plot as i32) / PLOTS);
    let (gx, gy) = ((x * PLOTS + px) * PATCHES, (y * PLOTS + py) * PATCHES);
    let lumpy: Vec<i64> = (0..n as i32).map(|k| i64::from(vnoise(gx + k % PATCHES, gy + k / PATCHES, 3, s.roll ^ 0xb01d))).collect();
    let rock_w = |r: usize| -> Vec<i64> {
        (0..n)
            .map(|k| {
                let (qx, qy) = ((k as i32) % PATCHES, (k as i32) / PATCHES);
                let pulls = [edge_pull(qx, PATCHES, true), edge_pull(qx, PATCHES, false), edge_pull(qy, PATCHES, true), edge_pull(qy, PATCHES, false)];
                let mut w = of.makeup.rock[r] * 1024;
                for e in 0..4 {
                    w += beside[e].rock[r] * pulls[e] / 4;
                }
                w.max(1)
            })
            .collect()
    };
    let soil_w = |part: usize| -> Vec<i64> {
        lumpy
            .iter()
            .map(|&v| match part {
                0 => 1 + v * v / 64,
                1 => 100 + (255 - v) / 4,
                2 | 3 => 100 + (255 - v) / 3,
                _ => 100 + (255 - v) / 2,
            })
            .collect()
    };
    let depth_w: Vec<i64> = lumpy.iter().map(|&v| 40 + (255 - v)).collect();
    let lines = veins(s, x, y);
    let ore_w = |o: usize| -> Vec<i64> {
        match ORES[o].bedded() {
            Some(_) => lumpy.iter().map(|&v| 50 + v).collect(),
            None => (0..n as i64)
                .map(|k| {
                    let (qx, qy) = (i64::from(px) * i64::from(PATCHES) + k % i64::from(PATCHES), i64::from(py) * i64::from(PATCHES) + k / i64::from(PATCHES));
                    vein_weight(&lines, qx * 2 + 1, qy * 2 + 1, i64::from(PATCHES))
                })
                .collect(),
        }
    };
    share_makeup(&of.makeup, n, &rock_w, &soil_w, &depth_w, &ore_w)
}

/// All a cell's patches, plot by plot, each plot's neighbours found (in
/// this cell, or across the cell's edge from that cell's own plots).
pub fn cell_patches(s: &Settings, x: i32, y: i32) -> Vec<Vec<Makeup>> {
    let mine = plots(s, x, y);
    let side: Vec<Option<Vec<Plot>>> = EDGES
        .iter()
        .map(|&(dx, dy)| {
            let (nx, ny) = (x + dx, y + dy);
            (nx >= 0 && ny >= 0 && nx < W && ny < H).then(|| plots(s, nx, ny))
        })
        .collect();
    (0..mine.len())
        .map(|k| {
            let (px, py) = ((k as i32) % PLOTS, (k as i32) / PLOTS);
            let pick = |e: usize| -> &Makeup {
                let (dx, dy) = EDGES[e];
                let (qx, qy) = (px + dx, py + dy);
                if (0..PLOTS).contains(&qx) && (0..PLOTS).contains(&qy) {
                    &mine[(qy * PLOTS + qx) as usize].makeup
                } else {
                    match &side[e] {
                        Some(ps) => &ps[(qy.rem_euclid(PLOTS) * PLOTS + qx.rem_euclid(PLOTS)) as usize].makeup,
                        None => &mine[k].makeup,
                    }
                }
            };
            patches(s, x, y, k, &mine[k], [pick(0), pick(1), pick(2), pick(3)])
        })
        .collect()
}

#[cfg(test)]
#[path = "../../tests/world/nest__tests.rs"]
mod tests;
