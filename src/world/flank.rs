//! FLANK MARGIN CAVES: the chambers fresh water eats where it meets the sea inside coastal limestone.
//!
//! No free oxygen is needed: two waters that are each saturated with calcite can make a mix that is not (mixing
//! corrosion). This world's sea and its air's CO2 are put through that sum (`mixing`).
//!
//! Sources. Only abstracts and search summaries of them were read (the full texts refused an automated fetch):
//!  * Mylroie & Carew 1990, Earth Surf. Process. Landforms 15: 413: "phreatic chambers with complex interconnections
//!    and blind tubes", made where discharging fresh ground water mixes with sea water under the flanks of the land; in
//!    the Bahamas they stand 2-7 m over today's sea, left by a higher one that did not last long.
//!  * Mylroie & Mylroie 2007, J. Cave Karst Stud. 69: 59: mixing-zone dissolution in the distal margin of the
//!    fresh-water lens, under the flank of the enclosing land.
//!  * Roth 2004 (thesis, Mississippi State): small oval chambers of up to about 100 m2 join into larger caves of about
//!    1,000 m2, spread wide and low.
//!  * Mylroie et al. 1994 (USGS): chambers over 1,000 m3 on San Salvador, to 14,000 m3 elsewhere in the Bahamas, a few
//!    over 100,000 m3 on Isla de Mona.
//!
//! SOLVED here: how much calcite a mix of this planet's sea with its fresh water can take up; how long the geology says
//! the sea stood at each level (`sea_stands`); where today's ground crosses that level; whether the rock there is
//! soluble, how wide it holds and how much of it is overhead; and so how many chambers there are and how big (the
//! water passing a stretch of shore times what it can take up times the years).
//!
//! PRESCRIBED (`judgment:`): the chambers' outline (a cluster of flat oval lobes with two blind tubes, a low passage
//! between the chambers of one stretch), height against
//! span, where they sit against their sea, the length of a stretch of shore, how far inland the water of one comes and
//! how far in a chamber may lie, and that all the mixing's work at a stretch goes into chambers (an upper bound: some
//! of it only makes the rock porous).
//!
//! Not modelled: entrances (these caves have none until the hill is cut back into them), the ground as it was at the
//! older stands (today's is used), brackish water (a drowned chamber reads as the voxels' cave water), and any water
//! table over today's sea (a raised chamber is dry; the solved ground water is not consulted).
//!
//! The mix depends on the rain water meeting its air on the way down (the dry rock over a lens). Closed off from the
//! air instead, it eats nothing at this world's CO2.

use std::collections::{HashMap, HashSet};

use super::chem::brine;
use super::fluids::Cave;
use super::geology::{Rock, Water, GLACIALS, GLACIAL_KA, H, LOWSTAND, W};
use super::halls::{self, Room};
use super::matter::{El, N_EL};
use super::settings::Settings;
use super::voxel::{self, Passages, Seg, CELL_M};

/// judgment: the mix is worked at 25 C, where the salts' constants of `chem::brine` stand.
const T_K: f64 = 298.15;
const WATER_MOL_PER_KG: f64 = 55.50837;
const CALCITE_KG_MOL: f64 = 0.100087;
const CALCITE_KG_M3: f64 = 2710.0;

/// The years each cold spell held the sea at its low (`geology`'s own judgment, 10 kyr).
const LOW_YEARS: f64 = 10_000.0;
/// A catchment this big is a river, and the table under it is the river's, not the sea's (`geology`'s threshold).
const RIVER_KM2: u32 = 25;
/// judgment: a recorded table this high over today's sea, in a coastal cell with no river, is an older raised sea;
/// lower ones are today's stand again.
const RAISED_MIN_M: f64 = 8.0;

/// judgment: one stretch of shore, the water that feeds it, and the most chambers it holds.
const STRETCH_M: f64 = 200.0;
const LENS_MAX_M: f64 = 1000.0;
const PER_STRETCH: usize = 3;
/// judgment: how far inland of its shore a chamber's middle may lie.
const INLAND_MAX_M: f64 = 150.0;
/// The smallest chamber opened, m3 (Roth: about 100 m2 in plan; 2 m high is judgment).
const MIN_M3: f64 = 200.0;
/// The narrowest and widest chamber, m (the widest and `halls::stands`' own limit).
const SPAN_M: (f64, f64) = (14.0, 90.0);
/// judgment: height against span (wide and low), and its bounds, m.
const TALL_PER_SPAN: f64 = 1.0 / 6.0;
const TALL_M: (f64, f64) = (2.5, 10.0);
/// judgment: the share of a chamber's height under its sea's level (the Bahamian caves stand 2-7 m over today's sea
/// from one a few metres higher than today's).
const UNDER_SEA: f64 = 0.8;
/// judgment: rock kept over a chamber: this many spans, and never less than this many metres.
const COVER_SPANS: f64 = 0.25;
const COVER_MIN_M: f64 = 4.0;
/// The union of a chamber's lobes, as a share of span x span x height (measured off the shape drawn).
const FILL: f64 = 0.43;

/// The ground water's mix at a shore.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mix {
    /// Ca in the fresh water saturated with calcite, mol/m3.
    pub fresh_ca: f64,
    /// The most calcite the mix takes up, mol per m3 of FRESH water, and the share of sea water at which it does.
    pub capacity: f64,
    pub sea_share: f64,
    /// The sea's own saturation index for calcite.
    pub sea_si: f64,
}

/// A water (mol per kg of each element) speciated: closed with its own carbon, or with `gas` held at that CO2.
fn speciated(m: &[f64; N_EL], gas: Option<f64>) -> brine::Speciation {
    const KG: f64 = 1.0e9;
    let mut n = [0i64; N_EL];
    for (out, &v) in n.iter_mut().zip(m) {
        *out = (v * KG).round() as i64;
    }
    brine::speciate_sea(&n, (WATER_MOL_PER_KG * KG) as i64, T_K, gas)
}

fn si_calcite(m: &[f64; N_EL]) -> f64 {
    brine::saturation_index(brine::Salt::Calcite, &speciated(m, None))
}

/// Rain water saturated with calcite while still open to air at `p_co2_atm` (the dry rock over a water table).
fn rain_on_limestone(p_co2_atm: f64) -> [f64; N_EL] {
    let mut m = [0.0; N_EL];
    let (mut lo, mut hi) = (1.0e-8, 0.05);
    for _ in 0..40 {
        m[El::Ca as usize] = 0.5 * (lo + hi);
        if brine::saturation_index(brine::Salt::Calcite, &speciated(&m, Some(p_co2_atm))) < 0.0 {
            lo = m[El::Ca as usize];
        } else {
            hi = m[El::Ca as usize];
        }
    }
    m[El::Ca as usize] = lo;
    m[El::C as usize] = brine::carbon_molality(&speciated(&m, Some(p_co2_atm)));
    m
}

/// Calcite a water (mol per kg of each element) takes up before it is saturated, mol/kg.
fn takes(m: &[f64; N_EL]) -> f64 {
    let with = |d: f64| {
        let mut a = *m;
        a[El::Ca as usize] += d;
        a[El::C as usize] += d;
        si_calcite(&a)
    };
    if with(1.0e-8) >= 0.0 {
        return 0.0;
    }
    let (mut lo, mut hi) = (1.0e-8, 0.05);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if with(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// The mix, closed to the air, of a sea (moles of each element, water as its hydrogen) with rain water that came down
/// through limestone open to air at `p_co2_atm`.
pub fn mixing(sea_el: &[i64; N_EL], p_co2_atm: f64) -> Mix {
    let water = sea_el[El::H as usize] as f64 / 2.0;
    let mut sea = [0.0; N_EL];
    for el in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si] {
        sea[el as usize] = sea_el[el as usize] as f64 / water * WATER_MOL_PER_KG;
    }
    let fresh = rain_on_limestone(p_co2_atm);
    let ca = fresh[El::Ca as usize];
    // only what the MIXING adds: a sea under saturation would eat the rock with no fresh water at all
    let alone = takes(&sea);
    let mut best = (0.0f64, 0.0f64);
    for pct in 1..=95 {
        let x = f64::from(pct) / 100.0;
        let mut m = [0.0; N_EL];
        for k in 0..N_EL {
            m[k] = x * sea[k] + (1.0 - x) * fresh[k];
        }
        let per_fresh = (takes(&m) - x * alone).max(0.0) / (1.0 - x);
        if per_fresh > best.0 {
            best = (per_fresh, x);
        }
    }
    Mix { fresh_ca: ca * 1000.0, capacity: best.0 * 1000.0, sea_share: best.1, sea_si: si_calcite(&sea) }
}

/// A sea stand at a cell: the level (m against today's sea) and the years the sea held it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stand {
    pub cell: (i32, i32),
    pub level_m: f64,
    pub years: f64,
}

/// The cell and the eight round it.
fn round(s: &Settings, x: i32, y: i32) -> impl Iterator<Item = &super::settings::Cell> {
    (-1..=1).flat_map(move |dy| (-1..=1).map(move |dx| s.cell(x + dx, y + dy)))
}

/// The geology's sea stands. Today's level (it holds the sea there between the cold spells, since the first of them:
/// 260 kyr; Earth's sea was there less of the time, so this stand's chambers are on the large side), the cold spells'
/// low (`LOWSTAND`), and older seas now raised: its recorded water tables (`Settings::hollows`) in coastal cells with
/// no river, where the table was the sea's.
pub fn sea_stands(s: &Settings) -> Vec<Stand> {
    let mut out = Vec::new();
    let low = -f64::from(LOWSTAND);
    for y in 1..H - 1 {
        for x in 1..W - 1 {
            if round(s, x, y).any(|c| c.water == Water::Sea) && round(s, x, y).any(|c| c.water != Water::Sea) {
                out.push(Stand { cell: (x, y), level_m: 0.0, years: f64::from(GLACIAL_KA[0]) * 1000.0 });
            }
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for c in round(s, x, y) {
                lo = lo.min(f64::from(c.height));
                hi = hi.max(f64::from(c.height));
            }
            if lo < low && hi >= low {
                out.push(Stand { cell: (x, y), level_m: low, years: GLACIALS as f64 * LOW_YEARS });
            }
        }
    }
    let area = voxel::drained(s);
    let mut seen = HashSet::new();
    for &(c, h) in &s.hollows {
        let (x, y) = (c as i32 % W, c as i32 / W);
        let cell = s.cell(x, y);
        let beds = s.beds(x, y);
        let k = usize::from(h.bed);
        if k >= beds.len() || cell.water == Water::Sea || area[c as usize] >= RIVER_KM2 || !round(s, x, y).any(|c| c.water == Water::Sea) {
            continue;
        }
        let over: i32 = beds[k + 1..].iter().map(|b| i32::from(b.thick)).sum();
        let level = f64::from(i32::from(cell.height) - (over + i32::from(beds[k].thick) - i32::from(h.up)));
        if level >= RAISED_MIN_M && seen.insert((x, y, (level / 10.0).round() as i32)) {
            // judgment: no longer than today's stand. The geology's older epochs hold one sea for millions of years
            // (seed 22: median 9,500 kyr); a sea that moves with the ice does not stand still so long
            out.push(Stand { cell: (x, y), level_m: level, years: f64::from(h.kyr.min(GLACIAL_KA[0] as u32)) * 1000.0 });
        }
    }
    out
}

/// What goes into the ground at a cell, m a year: the rain less what is drunk (on karst nearly all of that sinks).
pub fn recharge_m(s: &Settings, cell: (i32, i32)) -> f64 {
    let of = |c: &super::settings::Cell| f64::from(c.rain.saturating_sub(c.drunk)) / 1000.0;
    let c = s.cell(cell.0, cell.1);
    if c.water != Water::Sea {
        return of(c);
    }
    round(s, cell.0, cell.1).filter(|c| c.water != Water::Sea).map(of).fold(0.0, f64::max)
}

/// What the chambers are cut from. Heights are against today's sea, places in map metres.
pub struct Shore<'a> {
    pub ground: &'a dyn Fn(f64, f64) -> f64,
    pub soluble: &'a dyn Fn(f64, f64, f64) -> bool,
    /// The rock mass's compressive strength, Pa.
    pub strength_pa: &'a dyn Fn(f64, f64, f64) -> f64,
    pub rock: &'a dyn Fn(f64, f64, f64) -> Rock,
    pub recharge_m: &'a dyn Fn((i32, i32)) -> f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Report {
    /// Stands looked at (cell and level), and those with soluble rock at that level.
    pub stands: usize,
    pub soluble: usize,
    /// Stretches of soluble shore; those whose water could not eat the smallest chamber; those with no place that has
    /// rock enough round and over it.
    pub stretches: usize,
    pub starved: usize,
    pub no_room: usize,
    /// Chambers: all dry (floor over today's sea), part under water, and all under it.
    pub rooms: usize,
    pub dry: usize,
    pub wading: usize,
    pub drowned: usize,
    /// What the mixing could eat at those stretches, and what stands open in the chambers, m3.
    pub budget_m3: f64,
    pub opened_m3: f64,
}

fn unit(a: i32, b: i32, salt: u32) -> f64 {
    f64::from(crate::hash(a, b, salt) % 10_000) / 10_000.0
}

fn tall_of(span: f64) -> f64 {
    (span * TALL_PER_SPAN).clamp(TALL_M.0, TALL_M.1)
}

/// The span of a chamber holding `m3`.
fn span_of(m3: f64) -> f64 {
    let mut span = (m3 / (FILL * TALL_PER_SPAN)).cbrt();
    let t = tall_of(span);
    if t != span * TALL_PER_SPAN {
        span = (m3 / (FILL * t)).sqrt();
    }
    span.clamp(SPAN_M.0, SPAN_M.1)
}

/// The open volume of some point pieces (`voxel`'s dished ellipse), m3, on a 1 m grid.
fn void_m3(segs: &[Seg]) -> f64 {
    let (mut x0, mut x1, mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for g in segs {
        x0 = x0.min(g.a[0].min(g.b[0]) - g.w / 2.0);
        x1 = x1.max(g.a[0].max(g.b[0]) + g.w / 2.0);
        y0 = y0.min(g.a[1].min(g.b[1]) - g.w / 2.0);
        y1 = y1.max(g.a[1].max(g.b[1]) + g.w / 2.0);
    }
    let mut sum = 0.0;
    let mut spans: Vec<(f64, f64)> = Vec::new();
    let mut y = y0 + 0.5;
    while y < y1 {
        let mut x = x0 + 0.5;
        while x < x1 {
            spans.clear();
            for g in segs {
                let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
                let l2 = dx * dx + dy * dy;
                let t = if l2 > 0.0 { (((x - g.a[0]) * dx + (y - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
                let u2 = ((x - g.a[0] - t * dx).powi(2) + (y - g.a[1] - t * dy).powi(2)) / (g.w / 2.0).powi(2);
                if u2 < 1.0 {
                    let half = g.h / 2.0 * (1.0 - u2).sqrt();
                    let z = g.a[2] + t * (g.b[2] - g.a[2]);
                    spans.push((z - half, z + half));
                }
            }
            spans.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut top = f64::NEG_INFINITY;
            for &(lo, hi) in &spans {
                sum += (hi - lo.max(top)).max(0.0);
                top = top.max(hi);
            }
            x += 1.0;
        }
        y += 1.0;
    }
    sum
}

const RIM: [(f64, f64); 8] = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0), (0.7, 0.7), (-0.7, 0.7), (0.7, -0.7), (-0.7, -0.7)];
/// Grid of ground heights for finding a cell's shore: nodes a side, and their spacing.
const NODES: usize = 26;
const NODE_M: f64 = CELL_M / (NODES - 1) as f64;
const BIN_M: f64 = 128.0;

#[derive(Default)]
struct Taken {
    bins: HashMap<(i32, i32), Vec<(f64, f64, f64, f64, f64)>>,
}

impl Taken {
    fn key(x: f64, y: f64) -> (i32, i32) {
        ((x / BIN_M).floor() as i32, (y / BIN_M).floor() as i32)
    }

    /// Whether a chamber here would break into one already cut.
    fn clash(&self, x: f64, y: f64, span: f64, floor: f64, roof: f64) -> bool {
        let (i, j) = Self::key(x, y);
        (j - 1..=j + 1).any(|j| {
            (i - 1..=i + 1).any(|i| {
                self.bins.get(&(i, j)).is_some_and(|v| v.iter().any(|&(ox, oy, os, lo, hi)| (x - ox).hypot(y - oy) < 0.5 * (span + os) && floor < hi + 2.0 && roof > lo - 2.0))
            })
        })
    }
}

/// The first place inland of a shore point where a chamber of this span has soluble rock round it, rock enough over it
/// and a span the rock holds: (x, y, floor, span, height).
fn site(shore: &Shore, taken: &Taken, from: (f64, f64), inland: (f64, f64), n: usize, level: f64, mut span: f64, gravity: f64) -> Option<(f64, f64, f64, f64, f64)> {
    loop {
        let tall = tall_of(span);
        let (floor, roof) = (level - UNDER_SEA * tall, level + (1.0 - UNDER_SEA) * tall);
        let mid = floor + tall / 2.0;
        let r = span / 2.0;
        // the second and third lie either side along the shore
        let along = [0.0, 1.05, -1.05][n.min(2)] * span;
        let mut d = r + 5.0;
        while d <= INLAND_MAX_M.max(r + 5.0) {
            let x = from.0 + inland.0 * d - inland.1 * along;
            let y = from.1 + inland.1 * d + inland.0 * along;
            d += 10.0;
            let cover = (COVER_SPANS * span).max(COVER_MIN_M);
            if (shore.ground)(x, y) - roof < cover || RIM.iter().any(|&(u, v)| (shore.ground)(x + u * r, y + v * r) - roof < cover) {
                continue;
            }
            if !(shore.soluble)(x, y, mid) || !(shore.soluble)(x, y, floor - 1.0) || !(shore.soluble)(x, y, roof + 1.0) || RIM.iter().any(|&(u, v)| !(shore.soluble)(x + u * 0.8 * r, y + v * 0.8 * r, mid)) {
                continue;
            }
            let depth = (shore.ground)(x, y) - mid;
            let holds = halls::stands((shore.strength_pa)(x, y, mid), depth, gravity);
            if holds.is_some_and(|(widest, _)| widest >= span) && !taken.clash(x, y, span, floor, roof) {
                return Some((x, y, floor, span, tall));
            }
        }
        if span <= SPAN_M.0 {
            return None;
        }
        span = (0.75 * span).max(SPAN_M.0);
    }
}

/// The pieces of one chamber: a flat oval middle, five lobes within its span, and blind tubes off the rim where the
/// rock allows. Today's sea stands in whatever of it lies under 0.
fn carve(shore: &Shore, x: f64, y: f64, floor: f64, span: f64, tall: f64) -> Vec<Seg> {
    let (a, b) = (x as i32, y as i32 * 31 + floor as i32);
    let piece = |from: [f64; 3], to: [f64; 3], w: f64, h: f64| Seg { a: from, b: to, w, h, canyon: 0.0, arch: 0.0, table: 0.0 };
    let mid = [x, y, floor + tall / 2.0];
    let mut out = vec![piece(mid, mid, 0.72 * span, tall)];
    let turn = unit(a, b, 1) * std::f64::consts::TAU;
    for n in 0..5 {
        let ang = turn + std::f64::consts::TAU * (f64::from(n) + 0.5 * unit(a, b, 10 + n)) / 5.0;
        let w = span * (0.34 + 0.1 * unit(a, b, 20 + n));
        let h = tall * (0.6 + 0.35 * unit(a, b, 30 + n));
        let off = 0.5 * span - 0.5 * w;
        let at = [x + ang.cos() * off, y + ang.sin() * off, floor + h / 2.0 + 0.08 * tall];
        out.push(piece(at, at, w, h));
    }
    for n in 0..2 {
        let ang = turn + 1.3 + 2.9 * f64::from(n) + unit(a, b, 40 + n);
        let end = span * (0.7 + 0.3 * unit(a, b, 50 + n));
        let z = floor + 0.4 * tall;
        let tip = [x + ang.cos() * end, y + ang.sin() * end, z];
        if (shore.ground)(tip[0], tip[1]) - (z + 1.1) >= COVER_MIN_M && (shore.soluble)(tip[0], tip[1], z) {
            out.push(piece([x + ang.cos() * 0.4 * span, y + ang.sin() * 0.4 * span, z], tip, 2.6, 2.2));
        }
    }
    out
}

/// Cut the flank margin chambers of some sea stands into a cave list. `capacity` is `Mix::capacity`.
pub fn open(mut caves: Vec<Passages>, shore: &Shore, stands: &[Stand], capacity: f64, gravity: f64) -> (Vec<Passages>, Vec<Room>, Report) {
    let mut report = Report::default();
    let mut rooms: Vec<Room> = Vec::new();
    // m3 of rock eaten per m3 of fresh water
    let eats = capacity * CALCITE_KG_MOL / CALCITE_KG_M3;
    if eats <= 0.0 {
        return (caves, rooms, report);
    }
    let mut taken = Taken::default();
    let mut used: HashMap<(i32, i32, i32), Vec<(f64, f64)>> = HashMap::new();
    let mut grids: HashMap<(i32, i32), Vec<f64>> = HashMap::new();
    for st in stands {
        report.stands += 1;
        let (cx, cy) = (f64::from(st.cell.0) * CELL_M, f64::from(st.cell.1) * CELL_M);
        let level = st.level_m;
        let any = (0..36).any(|k| (shore.soluble)(cx + (f64::from(k % 6) + 0.5) * CELL_M / 6.0, cy + (f64::from(k / 6) + 0.5) * CELL_M / 6.0, level - 2.0));
        if !any {
            continue;
        }
        report.soluble += 1;
        let grid = grids.entry(st.cell).or_insert_with(|| (0..NODES * NODES).map(|k| (shore.ground)(cx + (k % NODES) as f64 * NODE_M, cy + (k / NODES) as f64 * NODE_M)).collect());
        // the shore: where two nodes lie either side of the level
        let mut edges = Vec::new();
        for j in 0..NODES {
            for i in 0..NODES {
                let here = grid[j * NODES + i];
                for (di, dj) in [(1, 0), (0, 1)] {
                    if i + di >= NODES || j + dj >= NODES {
                        continue;
                    }
                    let there = grid[(j + dj) * NODES + i + di];
                    if (here < level) != (there < level) {
                        let up = if there > here { 1.0 } else { -1.0 };
                        let p = (cx + (i as f64 + 0.5 * di as f64) * NODE_M, cy + (j as f64 + 0.5 * dj as f64) * NODE_M);
                        edges.push((p, (up * di as f64, up * dj as f64)));
                    }
                }
            }
        }
        let mut segs: Vec<Seg> = Vec::new();
        let mut mine: Vec<Room> = Vec::new();
        let mut cut = 0.0;
        for (p, across) in edges {
            let key = ((level / 10.0).round() as i32, (p.0 / STRETCH_M).floor() as i32, (p.1 / STRETCH_M).floor() as i32);
            let near = (-1..=1).any(|j| (-1..=1).any(|i| used.get(&(key.0, key.1 + i, key.2 + j)).is_some_and(|v| v.iter().any(|q| (q.0 - p.0).hypot(q.1 - p.1) < STRETCH_M))));
            if near {
                continue;
            }
            // inland is up the slope
            let (gx, gy) = ((shore.ground)(p.0 + NODE_M, p.1) - (shore.ground)(p.0 - NODE_M, p.1), (shore.ground)(p.0, p.1 + NODE_M) - (shore.ground)(p.0, p.1 - NODE_M));
            let steep = gx.hypot(gy);
            let inland = if steep > 0.1 { (gx / steep, gy / steep) } else { across };
            if !(shore.soluble)(p.0 + inland.0 * 30.0, p.1 + inland.1 * 30.0, level - 2.0) {
                continue;
            }
            used.entry(key).or_default().push(p);
            report.stretches += 1;
            // the land behind drains to this shore, or half to it and half to a far one
            let mut behind = LENS_MAX_M;
            let mut d = NODE_M;
            while d < LENS_MAX_M {
                if (shore.ground)(p.0 + inland.0 * d, p.1 + inland.1 * d) < level {
                    behind = d / 2.0;
                    break;
                }
                d += NODE_M;
            }
            let cell = (((p.0 + inland.0 * 100.0) / CELL_M) as i32, ((p.1 + inland.1 * 100.0) / CELL_M) as i32);
            let mut left = (shore.recharge_m)(cell) * STRETCH_M * behind * eats * st.years;
            report.budget_m3 += left;
            if left < MIN_M3 {
                report.starved += 1;
                continue;
            }
            for n in 0..PER_STRETCH {
                if left < MIN_M3 {
                    break;
                }
                let Some((x, y, floor, span, tall)) = site(shore, &taken, p, inland, n, level, span_of(left), gravity) else {
                    if n == 0 {
                        report.no_room += 1;
                    }
                    break;
                };
                let pieces = carve(shore, x, y, floor, span, tall);
                let held = void_m3(&pieces);
                // a chamber is at least the smallest, and no bigger than twice what is left to eat
                if held > 2.0 * left {
                    break;
                }
                left -= held;
                cut += held;
                // the chambers of one stretch join into one cave, by a low passage from the one before
                if n > 0 && let Some(q) = mine.last() {
                    let from = [q.floor[0], q.floor[1], q.floor[2] + 0.4 * q.height];
                    let to = [x, y, floor + 0.4 * tall];
                    let half = ((from[0] + x) / 2.0, (from[1] + y) / 2.0, (from[2] + to[2]) / 2.0);
                    if (shore.ground)(half.0, half.1) - (half.2 + 1.3) >= COVER_MIN_M && (shore.soluble)(half.0, half.1, half.2) {
                        segs.push(Seg { a: from, b: to, w: 4.0, h: 2.5, canyon: 0.0, arch: 0.0, table: 0.0 });
                    }
                }
                taken.bins.entry(Taken::key(x, y)).or_default().push((x, y, span, floor, floor + tall));
                segs.extend(pieces);
                mine.push(Room { floor: [x, y, floor], span, height: tall, cave: caves.len() });
            }
        }
        // the biggest first: the tour of the halls takes a cave's first room
        mine.sort_by(|a, b| (b.span * b.span * b.height).total_cmp(&(a.span * a.span * a.height)));
        let Some(first) = mine.first().copied() else { continue };
        for r in &mine {
            report.rooms += 1;
            if r.floor[2] >= 0.0 {
                report.dry += 1;
            } else if r.floor[2] + r.height > 0.0 {
                report.wading += 1;
            } else {
                report.drowned += 1;
            }
        }
        report.opened_m3 += cut;
        let top = mine.iter().map(|r| r.floor[2] + r.height).fold(f64::NEG_INFINITY, f64::max);
        let bot = mine.iter().map(|r| r.floor[2]).fold(f64::INFINITY, f64::min);
        let thick = (top - bot).ceil().max(1.0);
        let ground = (shore.ground)(first.floor[0], first.floor[1]);
        let cave = Cave {
            at: ((first.floor[0] / CELL_M) as i32, (first.floor[1] / CELL_M) as i32),
            bed: 0,
            rock: (shore.rock)(first.floor[0], first.floor[1], first.floor[2] - 1.0),
            depth: (ground - top).max(0.0) as i32,
            thick: thick as i32,
            open: (cut / (thick * CELL_M * CELL_M) * 1000.0).round() as i64,
            flooded: top <= 0.0,
            sour: false,
            mouth: false,
        };
        caves.push(Passages { cave, top_m: top, bot_m: bot, runs: Vec::new(), width: first.span, height: first.height, segs, standing_from: 0, void_m3: cut, table_m: 0.0, mouth_xy: None });
        rooms.extend(mine);
    }
    (caves, rooms, report)
}

#[cfg(test)]
#[path = "../../tests/world/flank__tests.rs"]
mod tests;
