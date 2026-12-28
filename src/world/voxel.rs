//! The world as voxels: the locked settings' ground (`super::settings`) and the
//! caves the water opened in it (`super::fluids`), cut into cubes of one size
//! and handed out a chunk at a time, made when asked, the same on every machine.
//!
//! Nothing here is drawn or invented in substance. Every voxel is answered from
//! what the simulation locked for its square kilometre:
//!
//! - **The ground's surface** is each cell's height laid between the cells'
//!   centres (bilinear): the settings know one height a square kilometre, and
//!   that is all the surface says. No noise is added.
//! - **The rock** is the cell's own column. Between cells the beds are matched
//!   by the epoch they were laid in (beds of one epoch are one formation), so a
//!   bed runs on from cell to cell, thinning where it thins and pinching out
//!   where a cell has none of it: each epoch's top is laid between the cells'
//!   centres like the surface, and a voxel inside an epoch's band takes the rock
//!   at the same fraction of that band in the nearest cell that has the epoch.
//!   Under the beds the basement (its leaning bands and any granite) is the
//!   nearest cell's at the same depth under its basement's top. What the rock
//!   is at a point of a cell's own column is `Settings::rock_under`'s answer,
//!   exactly.
//! - **The sea** stands over ground under today's sea level where a cell beside
//!   is sea; **lakes** stand to their level in the cells that are lake.
//! - **The rivers** run from each cell's centre to the centre of the cell its
//!   water goes to (`Settings::down`), where the ground's water has gathered
//!   enough to cut a channel: a channel begins where the area drained exceeds
//!   `A_cr = 1790 tan(theta)^-1.84` m2 (Montgomery & Dietrich's field fit,
//!   `source notes: rivers-laws.md` 8.2). Its width goes as Q^0.5 (Lave &
//!   Avouac; Whittaker 2007: W ~ A^0.5, H ~ A^0.35, so H ~ Q^0.35), anchored on
//!   Lamb's South Fork Eel River (Table 1: W 18 m, H 0.95 m, q_w 2.1 m2/s, so
//!   Q 37.8 m3/s); the discharge is the cell's `river`. The channel is cut to
//!   its depth under the line between the two cells' heights, water in it, and
//!   the ground over that line is cut away (the valley the river holds).
//! - **The caves** are `Fluids::caves`: each lies in one bed under one cell, in
//!   a band (its depth and thickness), with the share of the band that stands
//!   open. That share of the band's volume under the cell is made void as
//!   passages: one from the cell's middle to each side whose neighbour has a
//!   cave too (so the levels join into a network), a short one where none does.
//!   A passage is round until it fills its band, then grows wide and flat (a
//!   chamber under a bed's roof). Flooded caves are full of water; a cave with a
//!   mouth has a shaft up to the surface at its cell's middle. The layout of the
//!   passages within the cell is the only made-up part (judgment: straight
//!   runs with a gentle meander); their volume, depth, band and wetness are the
//!   simulation's.
//!
//! Coordinates: `x` east and `y` south in voxels from the map's north-west
//! corner, `z` up in voxels from `Spec::z_floor_m` (metres against today's sea).

mod beds;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, RwLock};

/// What the water at a point is doing (channel, shore).
mod flow;
pub use flow::Channel;

use super::cave_mature::Maturity;
use super::fine::{self, Tile};

use super::fluids::{Cave, Fluids};
use super::geology::{Rock, Water, EPOCHS, H, ROCKS, W};
use super::settings::Settings;

/// A chunk's side, voxels.
pub const CHUNK: usize = 32;
/// A cell's side, metres (the settings' square kilometre).
pub const CELL_M: f64 = 1000.0;

/// What fills a voxel.
pub type Mat = u8;
pub const AIR: Mat = 0;
/// Sea water.
pub const SEA: Mat = 1;
/// Fresh water: a lake, a river, a flooded cave.
pub const FRESH: Mat = 2;
/// The planet's deep (`super::voxel_planet`, PREM's layers, `source notes: prem.md`): the upper mantle, the liquid outer
/// core, the mantle's transition zone (from the 400), the lower mantle (from the 670) and the solid inner core.
pub const MANTLE: Mat = 3;
pub const CORE: Mat = 4;
pub const TRANSITION: Mat = 5;
pub const LOWER_MANTLE: Mat = 6;
pub const INNER_CORE: Mat = 7;
/// Loose weathered rock over the bedrock on the fine ground (`Voxels::regolith_m`).
pub const REGOLITH: Mat = 8;
/// Heimsath, Furbish & Dietrich 2005 Eq. 2 (`denudation.md` 1.1): soil production 88 m/Myr under no cover, falling as
/// e^(-0.017 H) with H in cm (h0 = 0.59 m). judgment: measured under a vegetated Earth; taken for every world (a lifeless
/// world's regolith production is not measured), and capped at 3 m where the land barely lowers.
pub const SOIL_P0_M_YR: f64 = 88.0e-6;
pub const SOIL_H0_M: f64 = 1.0 / 1.7;
pub const SOIL_MAX_M: f64 = 3.0;
/// Loose sand: the beaches and shorefaces on the fine ground (`Voxels::beach`).
pub const SAND: Mat = 9;
/// THE BEACH (`source notes: beach-profile.md`: Dean 1991 as Hong Kong CEDD's Port Works Design Manual App. A states it):
/// the shoreface stands at d = A x^(2/3) below still water x metres from the shoreline, A = 0.21 D^0.48 (D in mm), down to
/// the closure depth 1.75 Hs (Hs exceeded 12 hours a year). judgment: D 0.3 mm (medium sand: A = 0.118 m^1/3) and Hs 4 m
/// (closure 7 m at 457 m) for every coast (the world has no wave climate yet); sand fills the shoreface where the ground
/// lies deeper than the profile, and past the closure falls at its angle of repose (judgment: 30 deg) to the floor. On land
/// a berm 2 m high (judgment: the manual leaves the crest height to design), reached at a foreshore slope of 0.1 and
/// 100 m wide, then falling back at 30 deg (judgments: no foreshore-slope law was read), only where the land is lower.
pub const BEACH_D_MM: f64 = 0.3;
pub const BEACH_HS_M: f64 = 4.0;
pub const BERM_M: f64 = 2.0;
pub const FORESHORE: f64 = 0.1;
pub const BERM_WIDTH_M: f64 = 100.0;
pub const SAND_REPOSE: f64 = 0.577_350_269_189_625_8;
pub fn dean_a() -> f64 {
    0.21 * BEACH_D_MM.powf(0.48)
}
pub fn closure_m() -> f64 {
    1.75 * BEACH_HS_M
}
/// The first rock's number: rock `r` is `ROCK0 + ` its place in `ROCKS`.
pub const ROCK0: Mat = 16;

pub fn rock_mat(r: Rock) -> Mat {
    ROCK0 + ROCKS.iter().position(|&x| x == r).unwrap_or(0) as Mat
}

pub fn mat_rock(m: Mat) -> Option<Rock> {
    (m >= ROCK0).then(|| ROCKS.get(usize::from(m - ROCK0)).copied()).flatten()
}

pub fn is_solid(m: Mat) -> bool {
    m >= ROCK0 || m == REGOLITH || m == SAND || super::cave_dressing::is_deposit(m)
}

/// The voxels' size and the height range they cover.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spec {
    /// A voxel's edge, metres.
    pub vox_m: f64,
    /// The bottom of the voxel world, metres against today's sea.
    pub z_floor_m: f64,
}

impl Default for Spec {
    fn default() -> Self {
        Spec { vox_m: 4.0, z_floor_m: -6000.0 }
    }
}

/// One chunk: `CHUNK`^3 voxels, x fastest, then y, then z.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chunk {
    pub at: (i32, i32, i32),
    pub mats: Vec<Mat>,
}

impl Chunk {
    pub fn get(&self, x: usize, y: usize, z: usize) -> Mat {
        self.mats[(z * CHUNK + y) * CHUNK + x]
    }
    pub fn empty(&self) -> bool {
        self.mats.iter().all(|&m| m == AIR)
    }
}

/// A river's run from one cell's centre to the next's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reach {
    pub from: (i32, i32),
    pub to: (i32, i32),
    /// Discharge, m3/s; channel width and depth, m.
    pub q: f64,
    pub width: f64,
    pub depth: f64,
}

/// One straight piece of a cave passage: its two ends (map metres and height), its tube's width and height, and the
/// canyon cut in its floor (m; 0 in a flooded cave).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seg {
    pub a: [f64; 3],
    pub b: [f64; 3],
    pub w: f64,
    pub h: f64,
    pub canyon: f64,
    /// The natural arch drawn over the tube's crown (`with_cave_rules`): Protodyakonov's rise `b / f` over the half-span, m, as a
    /// parabola across the tube (0: the tube's own ellipse, as generated).
    pub arch: f64,
    /// The water table at the piece, m against today's sea: the void under it is water, over it air. As generated it is the
    /// geology's flag (`Cave::flooded`): +infinity for a flooded network, -infinity for a dry one; `with_cave_rules` puts the
    /// solved table there (`makeup`'s ground water).
    pub table: f64,
}

impl Seg {
    /// The piece's floor (the canyon's bottom), crown (over the arch) and middle height at its middle, m.
    pub fn floor_crown(&self) -> (f64, f64) {
        let zc = (self.a[2] + self.b[2]) / 2.0;
        (zc - self.h / 2.0 - self.canyon, zc + self.h / 2.0 + self.arch)
    }

    /// Length along the map, m.
    pub fn len_m(&self) -> f64 {
        ((self.b[0] - self.a[0]).powi(2) + (self.b[1] - self.a[1]).powi(2)).sqrt()
    }

    /// No part of it is under the water table (its floor is over it).
    pub fn dry(&self) -> bool {
        self.table <= self.floor_crown().0
    }

    /// All of it is under the water table (a phreatic tube).
    pub fn wet(&self) -> bool {
        self.table >= self.floor_crown().1
    }
}

/// A cave's passages under one cell, laid out.
#[derive(Clone, Debug, PartialEq)]
pub struct Passages {
    pub cave: Cave,
    /// The band's top and bottom against today's sea at the cell's middle, m.
    pub top_m: f64,
    pub bot_m: f64,
    /// The trunk's runs: from the cell's middle toward a side (dx, dy; (0, 0) a spur) and their length (m); the trunk
    /// tube's width and height (m).
    pub runs: Vec<((i32, i32), f64)>,
    pub width: f64,
    pub height: f64,
    /// Every piece of the network: trunk runs and tributaries.
    pub segs: Vec<Seg>,
    /// The pieces from this one on were drawn at their standing shape (`halls`): the maturing does not rework them.
    /// `usize::MAX` as generated.
    pub standing_from: usize,
    /// The void the network makes, m3 (tubes and canyons, along the pieces).
    pub void_m3: f64,
    /// The water table at the cell's middle (the mouth's shaft), m against today's sea (as generated: +/- infinity by the
    /// geology's flag, as `Seg::table`).
    pub table_m: f64,
    /// Where the mouth's shaft stands, map metres (CAVES v4: a network laid by its genesis puts its way in at its sink); None: the
    /// cell's middle, as generated.
    pub mouth_xy: Option<(f64, f64)>,
}

pub struct Voxels {
    pub s: Arc<Settings>,
    pub spec: Spec,
    pub reaches: Vec<Reach>,
    /// Reaches by the cells they touch.
    reach_at: HashMap<(i32, i32), Vec<usize>>,
    pub caves: Vec<Passages>,
    cave_at: HashMap<(i32, i32), Vec<usize>>,
    /// The caves' pieces binned on a `SEG_BIN_M` grid (every bin a piece's tube or canyon can reach): (cave, piece).
    seg_bins: HashMap<(i32, i32), Vec<(u32, u32)>>,
    /// The fine ground (`super::fine`), when asked for (`with_fine`): the land under the cells, tile by tile.
    pub fine: Option<FineGround>,
    /// The caves matured (`super::cave_mature`: breakdown, piles, fill, dolines), when asked for (`with_mature_caves`). Off by
    /// default: the generated networks stand exactly as dug.
    pub mature: Option<Arc<Maturity>>,
    /// The fallen roof in the great halls (`halls::Rubble`, `with_rubble`). None as generated.
    pub rubble: Option<Arc<super::halls::Rubble>>,
    /// What the cave rules did to the generated pieces (`with_cave_rules`): pieces and metres by what happened. None as generated.
    pub rules: Option<RuleTally>,
    /// The waterfalls (`super::falls`, `with_falls`): shaped on top of the ground. None as generated.
    pub falls: Option<Arc<super::falls::Falls>>,
    /// The passages shaped and furnished by their water (`super::cave_dressing`, `with_cave_dressing`). None as generated.
    pub dress: Option<Arc<super::cave_dressing::Dressing>>,
    /// The open country's landmarks (`super::landforms`), when asked for (`with_landforms`).
    pub landforms: Option<Arc<super::landforms::Landforms>>,
    /// The big rivers' canyon walls over the fine ground (`super::canyons`, `with_canyons`). None as generated.
    pub canyons: Option<Arc<super::canyons::Canyons>>,
}

/// What a set of cave rules says of one generated piece (`CaveRules::piece`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Verdict {
    /// The piece is made, as it comes back (its width, arch, canyon and water table the rules'), and why (a short tag).
    Keep(Seg, &'static str),
    /// No passage here, and why.
    Drop(&'static str),
}

/// Rules a generated cave piece must obey (`Voxels::with_cave_rules`): the mechanics of its roof and the water table it lies
/// under, rock by rock (`super::cave_mature::rules` is the realm's). Each piece is judged on the world as generated.
pub trait CaveRules: Sync {
    fn piece(&self, v: &Voxels, p: &Passages, g: &Seg) -> Verdict;
    /// The water table at a network's cell middle (its mouth's shaft), m against today's sea.
    fn shaft_table(&self, v: &Voxels, p: &Passages) -> f64;
}

/// The tally of `with_cave_rules`: by verdict tag, (pieces, metres of passage along the map).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RuleTally {
    pub kept: std::collections::BTreeMap<&'static str, (u64, f64)>,
    pub dropped: std::collections::BTreeMap<&'static str, (u64, f64)>,
    /// What the second pass changed, by its verdict's tag (a drop's tag is prefixed "second pass, dropped:").
    pub second: std::collections::BTreeMap<&'static str, (u64, f64)>,
    /// Networks left with no piece (removed with their mouths), and the seconds the rules took.
    pub networks_gone: u64,
    pub seconds: f64,
}

/// The fine ground's tiles, made when first needed (and kept on disk when a folder is given).
pub struct FineGround {
    tiles: RwLock<HashMap<(i32, i32), Arc<Tile>>>,
    dir: Option<PathBuf>,
    /// Each cell's water per area drained, m/s: its river's discharge over its drained area (0 where it has no river).
    q_spec: Vec<f64>,
}

/// The caves' index: a bin's side, m.
pub const SEG_BIN_M: f64 = 32.0;

/// judgment: two tiles' grounds are cross-faded over 1200 m each side of their seam (inside both tiles' 2 km margins).
pub const FINE_BLEND_M: f64 = 1200.0;

/// Lamb's anchor (rivers-laws.md, Table 1, South Fork Eel River): discharge, width, depth.
const Q_ANCHOR: f64 = 37.8;
const W_ANCHOR: f64 = 18.0;
const H_ANCHOR: f64 = 0.95;
/// Montgomery & Dietrich's channel head, A_cr = 1790 tan^-1.84 m2 (rivers-laws.md 8.2).
const ACR_C: f64 = 1790.0;
const ACR_E: f64 = -1.84;
/// THE CAVES' FORM (Palmer 1991 abstract and Palmer 2002, `karst-palmer-dreybrodt.md` 2.1-2.4, `karst-realm.md` 1.1):
/// "Sinkhole recharge forms branching caves with tributaries that join downstream as higher-order passages"; the major
/// passages of Mammoth Cave are "about 5-10 m" across; "passages that formed at the water table are strongly
/// strike-oriented, with very low gradients"; a vadose canyon entrenches "as slow as 10-20 mm per thousand years".
/// The trunk's diameter: the middle of Mammoth's 5-10 m (judgment: one number for every trunk).
pub const TRUNK_D_M: f64 = 7.5;
/// judgment: a tube along the bedding is wider than tall, height 0.65 of its width at the trunk's area.
pub const TUBE_ASPECT: f64 = 0.65;
/// The canyon a dry cave's stream cut in its floor: 15 mm/kyr (the middle of Palmer's 10-20) over 500 kyr since the
/// level drained (judgment: the time is not tracked per cave), 7.5 m; its width 0.35 of the tube's (judgment).
pub const CANYON_M: f64 = 0.015 * 500.0;
pub const CANYON_SHARE: f64 = 0.35;
/// judgment: a tributary every 150 m of trunk on alternate sides (hash-jittered), 60-250 m long, half the trunk's
/// diameter, climbing 4 % toward its inlet; trunks meander 1.2 widths off their line, one wave per 11 widths, the bends
/// closing to nought at the cell's middle and its sides so the runs of two cells meet.
const TRIB_EVERY_M: f64 = 150.0;
const TRIB_RISE: f64 = 0.04;
pub(crate) const MEANDER_AMP: f64 = 1.2;
pub(crate) const MEANDER_M: f64 = 11.0;
/// judgment: a mouth's shaft is as wide as its passage, at most 20 m.
pub(crate) const SHAFT_MAX_M: f64 = 20.0;
/// A spur where no neighbour has a cave: judgment, 400 m.
const SPUR_M: f64 = 400.0;

const SIDES: [(i32, i32); 4] = [(1, 0), (-1, 0), (0, 1), (0, -1)];

/// The caves' indexes: the networks by the cells round their own, the pieces by the bins their tubes reach.
#[allow(clippy::type_complexity)]
fn index_caves(caves: &[Passages]) -> (HashMap<(i32, i32), Vec<usize>>, HashMap<(i32, i32), Vec<(u32, u32)>>) {
    let mut cave_at: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
    for (k, p) in caves.iter().enumerate() {
        let (x, y) = p.cave.at;
        for (dx, dy) in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)] {
            cave_at.entry((x + dx, y + dy)).or_default().push(k);
        }
    }
    let mut seg_bins: HashMap<(i32, i32), Vec<(u32, u32)>> = HashMap::new();
    for (ci, p) in caves.iter().enumerate() {
        for (gi, g) in p.segs.iter().enumerate() {
            // (and as far again as a dressed passage may widen)
            let r = g.w / 2.0 + (g.w / 2.0).min(9.0);
            let b = |v: f64| (v / SEG_BIN_M).floor() as i32;
            for by in b(g.a[1].min(g.b[1]) - r)..=b(g.a[1].max(g.b[1]) + r) {
                for bx in b(g.a[0].min(g.b[0]) - r)..=b(g.a[0].max(g.b[0]) + r) {
                    seg_bins.entry((bx, by)).or_default().push((ci as u32, gi as u32));
                }
            }
        }
    }
    (cave_at, seg_bins)
}

/// The tag of a piece the second pass drops.
fn second_drop(tag: &'static str) -> &'static str {
    match tag {
        "above the ground" => "dropped: above the ground",
        "no rock over it (at the ground)" => "dropped: no rock over it (at the ground)",
        "roof in loose ground" => "dropped: roof in loose ground",
        "squeezes" => "dropped: squeezes",
        "thin cover: no roof stands (collapses to the ground)" => "dropped: thin cover: no roof stands (collapses to the ground)",
        "not karst: insoluble host" => "dropped: not karst: insoluble host",
        _ => "dropped: other",
    }
}

fn inside(x: i32, y: i32) -> bool {
    x >= 0 && y >= 0 && x < W && y < H
}

impl Voxels {
    pub fn new(s: Arc<Settings>, spec: Spec) -> Voxels {
        let reaches = rivers(&s);
        let mut reach_at: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
        for (k, r) in reaches.iter().enumerate() {
            reach_at.entry(r.from).or_default().push(k);
            if r.to != r.from {
                reach_at.entry(r.to).or_default().push(k);
            }
        }
        let fl = Fluids::of(&s);
        let caves = passages(&s, &fl.caves);
        let (cave_at, seg_bins) = index_caves(&caves);
        Voxels { s, spec, reaches, reach_at, caves, cave_at, seg_bins, fine: None, mature: None, rubble: None, rules: None, falls: None, dress: None, landforms: None, canyons: None }
    }

    /// The same voxels with every generated cave piece put to `rules` (judged on the world as generated, on `threads` workers;
    /// the verdicts do not depend on the number): a piece is kept as the rules give it back (narrowed, arched, its water
    /// table set) or not made; a network with no piece left is gone with its mouth. A second pass judges every piece again on the
    /// world the first made (a piece whose roof was another passage's floor, where that passage is not made, is judged on its own
    /// roof); what it changes is tallied apart (`RuleTally::second`). Call before `with_mature_caves`.
    pub fn with_cave_rules(mut self, rules: &dyn CaveRules, threads: usize) -> Voxels {
        let t0 = std::time::Instant::now();
        let mut tally = RuleTally::default();
        for pass in 0..2 {
            let verdicts = self.judge(rules, threads);
            let mut caves = Vec::with_capacity(self.caves.len());
            for (p, (vs, shaft)) in std::mem::take(&mut self.caves).into_iter().zip(verdicts) {
                let mut segs = Vec::with_capacity(p.segs.len());
                for (g, v) in p.segs.iter().zip(vs) {
                    let (book, tag, keep) = match v {
                        Verdict::Keep(k, why) => (if pass == 0 { &mut tally.kept } else { &mut tally.second }, why, Some(k)),
                        Verdict::Drop(why) => (if pass == 0 { &mut tally.dropped } else { &mut tally.second }, why, None),
                    };
                    // the second pass tallies only what it changes
                    if pass == 0 || keep != Some(*g) {
                        let e = book.entry(if pass == 0 || keep.is_some() { tag } else { second_drop(tag) }).or_default();
                        e.0 += 1;
                        e.1 += keep.map_or(g.len_m(), |k| k.len_m());
                    }
                    if let Some(k) = keep {
                        segs.push(k);
                    }
                }
                if segs.is_empty() {
                    tally.networks_gone += 1;
                    continue;
                }
                let void_m3 = segs.iter().map(|g| g.len_m() * (std::f64::consts::PI / 4.0 * g.w * g.h + 2.0 / 3.0 * g.w * g.arch + 2.0 / 3.0 * CANYON_SHARE * g.w * g.canyon)).sum();
                let mut cave = p.cave;
                cave.flooded = segs.iter().all(|g| g.wet());
                let width = segs.first().map_or(p.width, |g| g.w);
                caves.push(Passages { cave, segs, void_m3, width, table_m: shaft, ..p });
            }
            let (cave_at, seg_bins) = index_caves(&caves);
            self.caves = caves;
            self.cave_at = cave_at;
            self.seg_bins = seg_bins;
        }
        tally.seconds = t0.elapsed().as_secs_f64();
        self.rules = Some(tally);
        self
    }

    /// The same voxels with their caves laid by another hand (CAVES v4: `cave_mature::genesis`, the networks the water's chemistry cuts,
    /// and the other caves the geology makes): the generated networks are replaced by `caves`, indexed as the generator's are. Call
    /// before `with_cave_rules` (which judges them) and `with_mature_caves`. Without it the caves are the generator's, as before.
    pub fn with_caves(mut self, caves: Vec<Passages>) -> Voxels {
        let (cave_at, seg_bins) = index_caves(&caves);
        self.caves = caves;
        self.cave_at = cave_at;
        self.seg_bins = seg_bins;
        self
    }

    /// Every piece's verdict and every network's shaft table, in the order of the caves (`threads` workers).
    fn judge(&self, rules: &dyn CaveRules, threads: usize) -> Vec<(Vec<Verdict>, f64)> {
        let threads = threads.max(1);
        std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads)
                .map(|t| {
                    sc.spawn(move || {
                        let mut out = Vec::new();
                        for (k, p) in self.caves.iter().enumerate() {
                            if k % threads != t {
                                continue;
                            }
                            out.push((k, (p.segs.iter().map(|g| rules.piece(self, p, g)).collect::<Vec<_>>(), rules.shaft_table(self, p))));
                        }
                        out
                    })
                })
                .collect();
            let mut all: Vec<(usize, (Vec<Verdict>, f64))> = hs.into_iter().flat_map(|h| h.join().unwrap()).collect();
            all.sort_by_key(|x| x.0);
            all.into_iter().map(|x| x.1).collect()
        })
    }

    /// The same voxels on the fine ground (`super::fine`): its tiles kept in `dir` when given. Its rivers are the fine
    /// ground's own channels in place of the cells' reaches.
    pub fn with_fine(mut self, dir: Option<PathBuf>) -> Voxels {
        let area = drained(&self.s);
        let q_spec = (0..(W * H) as usize)
            .map(|i| {
                let c = &self.s.cells[i];
                if c.water != Water::Land || c.river == 0 {
                    return 0.0;
                }
                f64::from(c.river) * 1000.0 / (365.25 * 86400.0) / (f64::from(area[i]) * CELL_M * CELL_M)
            })
            .collect();
        if let Some(d) = &dir {
            let _ = std::fs::create_dir_all(d);
        }
        self.fine = Some(FineGround { tiles: RwLock::new(HashMap::new()), dir, q_spec });
        self
    }

    /// The same voxels with the caves matured (`super::cave_mature`): the roofs that cannot stand under their rock have fallen
    /// and lie as rubble on the floors, the streams' floors hold their sediment, a dome that reached the ground has made a
    /// doline. Made lazily, a kilometre tile at a time, the same on every machine. Default off.
    /// Stand the open country's landmarks on the ground (`super::landforms`). The fine ground itself is untouched.
    pub fn with_landforms(mut self) -> Voxels {
        self.landforms = Some(Arc::new(super::landforms::Landforms::new(&self.s)));
        self
    }

    pub fn with_rubble(mut self, r: Arc<super::halls::Rubble>) -> Voxels {
        self.rubble = Some(r);
        self
    }

    pub fn with_falls(mut self, f: Arc<super::falls::Falls>) -> Voxels {
        self.falls = Some(f);
        self
    }

    /// The same voxels with the passages shaped as their water left them and what it laid down in them
    /// (`super::cave_dressing`). Default off.
    pub fn with_cave_dressing(mut self, d: Arc<super::cave_dressing::Dressing>) -> Voxels {
        self.dress = Some(d);
        self
    }

    /// The same voxels with the canyons stood up along the big rivers (`super::canyons`); needs the fine ground.
    pub fn with_canyons(mut self) -> Voxels {
        self.canyons = self.fine.is_some().then(|| Arc::new(super::canyons::Canyons::new(&self)));
        self
    }

    pub fn with_mature_caves(mut self, m: Arc<Maturity>) -> Voxels {
        self.mature = Some(m);
        self
    }

    /// A fine tile, made (or read from disk) the first time.
    pub fn tile(&self, key: (i32, i32)) -> Option<Arc<Tile>> {
        let f = self.fine.as_ref()?;
        if let Some(t) = f.tiles.read().unwrap().get(&key) {
            return Some(t.clone());
        }
        let path = f.dir.as_ref().map(|d| d.join(format!("fine-v7-{:08x}-{}-{}.bin", self.s.roll, key.0, key.1)));
        let t = path.as_ref().and_then(|p| std::fs::read(p).ok()).and_then(|b| Tile::from_bytes(&b)).unwrap_or_else(|| {
            let t = fine::make(&self.s, key, false, &|x, y, z| self.rock_at(x, y, z));
            if let Some(p) = &path {
                let _ = std::fs::write(p, t.to_bytes());
            }
            t
        });
        let t = Arc::new(t);
        f.tiles.write().unwrap().insert(key, t.clone());
        Some(t)
    }

    /// Where the fine ground's tiles are cached.
    pub fn fine_dir(&self) -> Option<&std::path::Path> {
        self.fine.as_ref()?.dir.as_deref()
    }

    /// The fine tiles held in memory now, and the way to let some go (a survey of the whole map reads every one): a tile
    /// let go is read again from the cache when next asked for.
    pub fn fine_held(&self) -> Vec<(i32, i32)> {
        self.fine.as_ref().map_or(Vec::new(), |f| f.tiles.read().unwrap().keys().copied().collect())
    }

    pub fn forget_fine(&self, keys: &[(i32, i32)]) {
        if let Some(f) = &self.fine {
            let mut held = f.tiles.write().unwrap();
            for k in keys {
                held.remove(k);
            }
        }
    }

    /// Make the fine tiles that cover a box of the map (metres), on as many threads as there are tiles.
    pub fn warm_fine(&self, m0x: f64, m0y: f64, m1x: f64, m1y: f64) {
        if self.fine.is_none() {
            return;
        }
        let k = |m: f64| (m / fine::TILE_M).floor() as i32;
        let keys: Vec<(i32, i32)> = (k(m0y - FINE_BLEND_M)..=k(m1y + FINE_BLEND_M)).flat_map(|y| (k(m0x - FINE_BLEND_M)..=k(m1x + FINE_BLEND_M)).map(move |x| (x, y))).collect();
        std::thread::scope(|sc| {
            for key in keys {
                sc.spawn(move || {
                    self.tile(key);
                });
            }
        });
    }

    /// Let go of the fine tiles `keep` does not want (they are read back from the folder when next asked for).
    pub fn forget_fine_where(&self, keep: &dyn Fn((i32, i32)) -> bool) {
        if let Some(f) = self.fine.as_ref().filter(|f| f.dir.is_some()) {
            f.tiles.write().unwrap().retain(|k, _| keep(*k));
        }
    }

    /// The tiles round a point and their weights (they sum to one): each tile's own core, cross-faded at its seams.
    fn fine_weights(&self, mx: f64, my: f64) -> Vec<((i32, i32), f64)> {
        let t = fine::TILE_M;
        let (kx, ky) = ((mx / t).floor() as i32, (my / t).floor() as i32);
        let axis = |m: f64, k: i32| -> [(i32, f64); 3] {
            let u = m - f64::from(k) * t;
            let lo = (0.5 - u / (2.0 * FINE_BLEND_M)).max(0.0);
            let hi = (0.5 - (t - u) / (2.0 * FINE_BLEND_M)).max(0.0);
            [(k - 1, lo), (k, 1.0 - lo - hi), (k + 1, hi)]
        };
        let mut out = Vec::new();
        for (ty, wy) in axis(my, ky) {
            for (tx, wx) in axis(mx, kx) {
                if wx * wy > 0.0 {
                    out.push(((tx, ty), wx * wy));
                }
            }
        }
        out
    }

    /// The ground at a point (metres): the fine ground's when it is on (with its beaches), else the cells' heights laid
    /// bilinear.
    pub fn ground_m(&self, mx: f64, my: f64) -> f64 {
        self.ground_and_sand(mx, my).0
    }

    /// The fine ground's rock (or regolith) top and its shoreline distance at a point, cross-faded over tiles.
    fn fine_raw(&self, mx: f64, my: f64) -> (f64, f64) {
        let (mut h, mut sh) = (0.0, 0.0);
        for (key, w) in self.fine_weights(mx, my) {
            let t = self.tile(key).unwrap();
            h += w * t.height(mx, my).unwrap_or_else(|| fine::coarse(&self.s, mx, my));
            sh += w * t.shore_at(mx, my).unwrap_or(fine::SHORE_CAP_M);
        }
        (h, sh)
    }

    /// The ground at a point and the sand laid on it there (m): the beach's profile over the fine ground (`BERM_M` etc.).
    pub fn ground_and_sand(&self, mx: f64, my: f64) -> (f64, f64) {
        if self.fine.is_none() {
            return (self.corners(mx, my).iter().map(|&((x, y), w)| w * f64::from(self.s.cell(x, y).height)).sum(), 0.0);
        }
        let (rock, shore) = self.fine_raw(mx, my);
        let beach = if shore >= 0.0 {
            // under the sea: Dean's profile to the closure, then the sand's toe
            let xc = (closure_m() / dean_a()).powf(1.5);
            if shore <= xc { -dean_a() * shore.powf(2.0 / 3.0) } else { -closure_m() - (shore - xc) * SAND_REPOSE }
        } else {
            // on land: the foreshore up to the berm, its width, then the back slope
            let d = -shore;
            (FORESHORE * d).min(BERM_M).min(BERM_M - (d - BERM_WIDTH_M).max(0.0) * SAND_REPOSE)
        };
        if beach > rock { (beach, beach - rock) } else { (rock, 0.0) }
    }

    /// The regolith's depth at a point on the fine ground, m: the steady soil H = h0 ln(P0 / E) with E the land's lowering
    /// there (in the steady fine ground, its uplift, `fine::uplift` laid between the cells); none where E >= P0 (bare rock),
    /// on slopes past 1 (judgment: rock walls shed their cover), or without the fine ground.
    pub fn regolith_m(&self, mx: f64, my: f64) -> f64 {
        if self.fine.is_none() {
            return 0.0;
        }
        let (fx, fy) = (mx / CELL_M - 0.5, my / CELL_M - 0.5);
        let (ax, ay) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - ax, fy - ay);
        let (ax, ay) = (ax as i32, ay as i32);
        let u = |x: i32, y: i32| fine::uplift(&self.s, x, y);
        let e = u(ax, ay) * (1.0 - tx) * (1.0 - ty) + u(ax + 1, ay) * tx * (1.0 - ty) + u(ax, ay + 1) * (1.0 - tx) * ty + u(ax + 1, ay + 1) * tx * ty;
        let d = fine::DX_M;
        let sx = (self.ground_m(mx + d, my) - self.ground_m(mx - d, my)) / (2.0 * d);
        let sy = (self.ground_m(mx, my + d) - self.ground_m(mx, my - d)) / (2.0 * d);
        if (sx * sx + sy * sy).sqrt() > 1.0 || e >= SOIL_P0_M_YR {
            return 0.0;
        }
        (SOIL_H0_M * (SOIL_P0_M_YR / e.max(1.0e-12)).ln()).min(SOIL_MAX_M)
    }

    /// A fine channel at a point, if one runs there: its water line and its bed (metres against the sea).
    fn fine_channel(&self, mx: f64, my: f64) -> Option<(f64, f64)> {
        let f = self.fine.as_ref()?;
        let (key, _) = self.fine_weights(mx, my).into_iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
        let t = self.tile(key)?;
        let k = t.node(mx, my)?;
        let n = t.n as i64;
        let (ki, kj) = ((k as i64) % n, (k as i64) / n);
        let mut best: Option<(f64, f64)> = None;
        for dj in -1..=1 {
            for di in -1..=1 {
                let (i, j) = (ki + di, kj + dj);
                if i < 0 || j < 0 || i >= n || j >= n {
                    continue;
                }
                let m = (j * n + i) as usize;
                let r = t.recv[m] as usize;
                if r == m {
                    continue;
                }
                let (ax, ay) = t.xy(m);
                let (bx, by) = t.xy(r);
                let len = ((bx - ax).powi(2) + (by - ay).powi(2)).sqrt();
                let (za, zb) = (f64::from(t.z[m]), f64::from(t.z[r]));
                let slope = ((za - zb) / len).max(1.0e-4);
                let a = f64::from(t.area[m]);
                if a < ACR_C * slope.powf(ACR_E) {
                    continue;
                }
                let (cx, cy) = ((ax / CELL_M).floor() as i32, (ay / CELL_M).floor() as i32);
                if !inside(cx, cy) {
                    continue;
                }
                let q = f.q_spec[(cy * W + cx) as usize] * a;
                let width = W_ANCHOR * (q / Q_ANCHOR).sqrt();
                if width < 0.5 {
                    continue;
                }
                let depth = H_ANCHOR * (q / Q_ANCHOR).powf(0.35);
                let tt = (((mx - ax) * (bx - ax) + (my - ay) * (by - ay)) / (len * len)).clamp(0.0, 1.0);
                let d = ((mx - ax - tt * (bx - ax)).powi(2) + (my - ay - tt * (by - ay)).powi(2)).sqrt();
                if d > width / 2.0 {
                    continue;
                }
                let line = za + tt * (zb - za);
                let bed = line - depth * (1.0 - (2.0 * d / width).powi(2));
                if best.is_none_or(|b| bed < b.1) {
                    best = Some((line, bed));
                }
            }
        }
        best
    }

    /// The world's size in voxels across and down the map.
    pub fn size_xy(&self) -> (i32, i32) {
        ((f64::from(W) * CELL_M / self.spec.vox_m) as i32, (f64::from(H) * CELL_M / self.spec.vox_m) as i32)
    }

    /// Metres east and south of the map's corner of a voxel's middle, and up against today's sea.
    pub fn metres(&self, x: i32, y: i32, z: i32) -> (f64, f64, f64) {
        let v = self.spec.vox_m;
        ((f64::from(x) + 0.5) * v, (f64::from(y) + 0.5) * v, self.spec.z_floor_m + (f64::from(z) + 0.5) * v)
    }

    /// The voxel z of a height against today's sea.
    pub fn z_of(&self, m: f64) -> i32 {
        ((m - self.spec.z_floor_m) / self.spec.vox_m).floor() as i32
    }

    /// The four cells round a point (metres) and their bilinear weights.
    fn corners(&self, mx: f64, my: f64) -> [((i32, i32), f64); 4] {
        let (fx, fy) = (mx / CELL_M - 0.5, my / CELL_M - 0.5);
        let (x0, y0) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - x0, fy - y0);
        let (x0, y0) = (x0 as i32, y0 as i32);
        let c = |x: i32, y: i32| (x.clamp(0, W - 1), y.clamp(0, H - 1));
        [
            (c(x0, y0), (1.0 - tx) * (1.0 - ty)),
            (c(x0 + 1, y0), tx * (1.0 - ty)),
            (c(x0, y0 + 1), (1.0 - tx) * ty),
            (c(x0 + 1, y0 + 1), tx * ty),
        ]
    }

    /// The ground's surface at a point (metres), against today's sea (the fine ground's when it is on).
    pub fn surface_m(&self, mx: f64, my: f64) -> f64 {
        self.ground_m(mx, my)
    }

    /// A column of one cell: per epoch (-1 the basement's top, then 0..EPOCHS), the top of all laid up to it.
    fn tops(&self, x: i32, y: i32) -> [f64; EPOCHS + 1] {
        let c = self.s.cell(x, y);
        let beds = self.s.beds(x, y);
        let total: i32 = beds.iter().map(|b| i32::from(b.thick)).sum();
        let base = f64::from(i32::from(c.height) - total);
        let mut out = [base; EPOCHS + 1];
        let mut acc = base;
        let mut k = 0;
        for e in 0..EPOCHS {
            while k < beds.len() && usize::from(beds[k].age) <= e {
                acc += f64::from(beds[k].thick);
                k += 1;
            }
            out[e + 1] = acc;
        }
        // beds whose age runs past the epochs (none should) are counted at the top
        while k < beds.len() {
            acc += f64::from(beds[k].thick);
            k += 1;
        }
        out[EPOCHS] = acc;
        out
    }

    /// The rock at a point under the ground (metres; `z` under `surface_m`). See the module doc.
    pub fn rock_at(&self, mx: f64, my: f64, z: f64) -> Rock {
        let cs = self.corners(mx, my);
        let tops: Vec<[f64; EPOCHS + 1]> = cs.iter().map(|&((x, y), _)| self.tops(x, y)).collect();
        self.rock_in(&cs, &tops, z)
    }

    fn rock_in(&self, cs: &[((i32, i32), f64); 4], tops: &[[f64; EPOCHS + 1]], z: f64) -> Rock {
        let mut t = [0.0f64; EPOCHS + 1];
        for (k, &(_, w)) in cs.iter().enumerate() {
            for e in 0..=EPOCHS {
                t[e] += w * tops[k][e];
            }
        }
        // corners by weight, heaviest first
        let mut order = [0usize, 1, 2, 3];
        order.sort_by(|&a, &b| cs[b].1.total_cmp(&cs[a].1).then(a.cmp(&b)));
        // the metre of a column a height lies in is read at its bottom (`rock_under` counts a bed's bottom in it)
        let at_depth = |k: usize, zc: f64| {
            let (x, y) = cs[k].0;
            let h = f64::from(self.s.cell(x, y).height);
            self.s.rock_under(x, y, (h - zc).ceil() as i32)
        };
        if z <= t[0] {
            let k = order[0];
            return at_depth(k, tops[k][0] - (t[0] - z));
        }
        let e = (1..=EPOCHS).find(|&e| z <= t[e]).unwrap_or(EPOCHS);
        let f = ((z - t[e - 1]) / (t[e] - t[e - 1]).max(1e-9)).clamp(0.0, 1.0);
        for &k in &order {
            let (lo, hi) = (tops[k][e - 1], tops[k][e]);
            if hi - lo >= 1.0 {
                // inside the band, never on its top edge (that height is the bed above's bottom)
                let zc = (lo + f * (hi - lo)).min(hi - 1.0e-6).max(lo + 1.0e-6);
                return at_depth(k, zc);
            }
        }
        at_depth(order[0], z)
    }

    /// The reaches and caves that may touch a box of the map (metres), each once.
    fn features_in(&self, m0x: f64, m0y: f64, m1x: f64, m1y: f64) -> (Vec<usize>, Vec<usize>) {
        let cells_x = ((m0x / CELL_M).floor() as i32 - 1)..=((m1x / CELL_M).floor() as i32 + 1);
        let cells_y = ((m0y / CELL_M).floor() as i32 - 1)..=((m1y / CELL_M).floor() as i32 + 1);
        let mut reaches: Vec<usize> = Vec::new();
        let mut caves: Vec<usize> = Vec::new();
        for gy in cells_y.clone() {
            for gx in cells_x.clone() {
                if let Some(v) = self.reach_at.get(&(gx, gy)) {
                    reaches.extend(v);
                }
                if let Some(v) = self.cave_at.get(&(gx, gy)) {
                    caves.extend(v);
                }
            }
        }
        reaches.sort_unstable();
        reaches.dedup();
        caves.sort_unstable();
        caves.dedup();
        (reaches, caves)
    }

    /// The column at a point of the map (metres): its ground, the water over it, and (when `deep`) what lies under.
    pub fn column(&self, mx: f64, my: f64, deep: bool) -> Column {
        let (reaches, caves) = self.features_in(mx, my, mx, my);
        let mut col = self.column_with(mx, my, &reaches, &caves, deep);
        if deep {
            self.finish_column(mx, my, &mut col);
        }
        if let Some(f) = &self.falls {
            f.shape(mx, my, &mut col, deep);
        }
        col
    }

    /// What happens to a column after it is generated: the matured caves' fall and fill, what of that a standing room
    /// has taken the place of cleared away, and the halls' own fallen roof.
    fn finish_column(&self, mx: f64, my: f64, col: &mut Column) {
        if let Some(m) = &self.mature {
            m.fix(self, mx, my, col);
            self.clear_rooms(mx, my, col);
        }
        if let Some(r) = &self.rubble {
            r.fill(col, mx, my);
        }
        if let Some(d) = &self.dress {
            d.fill(self, col, mx, my);
        }
    }

    /// The maturing settles passages as if the standing rooms were not there (`column_to_mature`), so a heap or a bank of
    /// sand can be left where a room has opened. Inside a standing room nothing the maturing laid stays higher than half
    /// a metre over the room's floor: the room's own fallen roof (`halls::Rubble`) is what lies in it.
    fn clear_rooms(&self, mx: f64, my: f64, col: &mut Column) {
        if col.fills.is_empty() {
            return;
        }
        let Some(near) = self.seg_bins.get(&((mx / SEG_BIN_M).floor() as i32, (my / SEG_BIN_M).floor() as i32)) else { return };
        let mut spans: Vec<(f64, f64)> = near
            .iter()
            .filter(|&&(ci, gi)| gi as usize >= self.caves[ci as usize].standing_from)
            .filter_map(|&(ci, gi)| piece_span(&self.caves[ci as usize].segs[gi as usize], mx, my))
            .collect();
        spans.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut rooms: Vec<(f64, f64)> = Vec::with_capacity(spans.len());
        for (lo, hi) in spans {
            match rooms.last_mut() {
                Some(l) if lo <= l.1 => l.1 = l.1.max(hi),
                _ => rooms.push((lo, hi)),
            }
        }
        for &(lo, hi) in &rooms {
            col.fills.retain_mut(|f| {
                if f.1 <= lo + 0.5 || f.0 >= hi {
                    return true;
                }
                f.1 = lo + 0.5;
                f.1 > f.0
            });
        }
    }

    /// The column as generated, whatever `with_mature_caves` did (the matured caves are made from it).
    pub fn column_raw(&self, mx: f64, my: f64, deep: bool) -> Column {
        let (reaches, caves) = self.features_in(mx, my, mx, my);
        self.column_with(mx, my, &reaches, &caves, deep)
    }

    /// `column_raw` without the standing pieces: what the maturing settles. It only ever adds fallen space to a column, so
    /// the standing rooms stay where they are, and it need not weigh their roofs again.
    pub fn column_to_mature(&self, mx: f64, my: f64) -> Column {
        let (reaches, caves) = self.features_in(mx, my, mx, my);
        self.column_with_rooms(mx, my, &reaches, &caves, true, false)
    }

    fn column_with(&self, mx: f64, my: f64, reaches: &[usize], caves: &[usize], deep: bool) -> Column {
        self.column_with_rooms(mx, my, reaches, caves, deep, true)
    }

    #[allow(clippy::too_many_arguments)]
    fn column_with_rooms(&self, mx: f64, my: f64, reaches: &[usize], caves: &[usize], deep: bool, standing: bool) -> Column {
        let cs = self.corners(mx, my);
        let (surf, sand) = self.ground_and_sand(mx, my);
        // the water over the ground here
        let near = cs.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map(|c| c.0).unwrap_or((0, 0));
        let any_sea = cs.iter().any(|&((x, y), w)| w > 0.0 && self.s.cell(x, y).water == Water::Sea);
        let nc = self.s.cell(near.0, near.1);
        let (mut ground, mut water_top, mut water_mat) = (surf, f64::NEG_INFINITY, AIR);
        if any_sea {
            water_top = 0.0;
            water_mat = SEA;
        } else if nc.water == Water::Lake {
            water_top = f64::from(nc.level);
            water_mat = FRESH;
        }
        let canyon = self.canyons.as_ref().filter(|_| surf > water_top.max(0.5)).and_then(|c| c.cut(self, mx, my, surf));
        if let Some(c) = &canyon {
            ground = c.ground;
        }
        // on the fine ground its own channels: a parabola cut under the water line between two nodes
        if self.fine.is_some()
            && let Some((line, bed)) = self.fine_channel(mx, my)
            && bed < ground
            && canyon.as_ref().is_none_or(|c| c.ground < line + 8.0)
        {
            ground = bed;
            if line > water_top {
                water_top = line;
                water_mat = if any_sea && line <= 0.0 { SEA } else { FRESH };
            }
        }
        // a river's channel: cut under the line between its cells, water in it, the ground above the line gone
        for &k in reaches.iter().filter(|_| self.fine.is_none()) {
            let r = &self.reaches[k];
            if let Some((line, along)) = reach_line(&self.s, r, mx, my) {
                let _ = along;
                let wl = line.min(surf);
                if wl - r.depth < ground {
                    ground = ground.min(wl - r.depth);
                    if wl > water_top {
                        water_top = wl;
                        water_mat = if any_sea && wl <= 0.0 { SEA } else { FRESH };
                    }
                }
            }
        }
        let soil = if deep && sand <= 0.0 && ground >= surf - 1.0e-9 { self.regolith_m(mx, my) } else { 0.0 };
        // a channel cut through the sand takes the sand it cut
        let sand = (sand - (surf - ground)).max(0.0);
        let (soil, sand) = match &canyon {
            Some(c) => (c.soil, c.sand),
            None => (soil, sand),
        };
        let mut col = Column { ground, water_top, water_mat, cs, tops: Vec::new(), voids: Vec::new(), soil, sand, fills: Vec::new(), land: None, layered: canyon.is_some() };
        if deep {
            col.tops = cs.iter().map(|&((x, y), _)| self.tops(x, y)).collect();
            // the cave voids in this column: (bottom, top, flooded)
            let _ = caves;
            col.voids = self.voids_of(mx, my, surf, standing);
        }
        if let Some(l) = &self.landforms {
            l.apply(self, mx, my, &mut col, deep);
        }
        col
    }

    /// What fills a column (made `deep`) at a height `z` against today's sea.
    pub fn mat_in(&self, col: &Column, z: f64) -> Mat {
        if z > col.ground {
            if z <= col.water_top { col.water_mat } else { AIR }
        } else if let Some(&(_, _, m)) = col.fills.iter().find(|&&(lo, hi, _)| z >= lo && z <= hi) {
            m
        } else if let Some(&(_, _, wet)) = col.voids.iter().find(|&&(lo, hi, _)| z >= lo && z <= hi) {
            if wet { FRESH } else { AIR }
        } else if let Some(m) = col.land.as_ref().and_then(|l| l.mat(z)) {
            m
        } else if z > col.ground - col.sand {
            SAND
        } else if z > col.ground - col.sand - col.soil {
            REGOLITH
        } else {
            rock_mat(self.rock_in(&col.cs, &col.tops, z))
        }
    }

    /// A bound over everything that can stand in a box of the map (metres): the highest ground (the fine ground's nodes,
    /// whose bilinear surface never rises over them, and a berm's crest; or the cells' heights), and the highest water.
    pub fn top_bound(&self, m0x: f64, m0y: f64, m1x: f64, m1y: f64) -> f64 {
        let (c0x, c0y) = ((m0x / CELL_M).floor() as i32 - 1, (m0y / CELL_M).floor() as i32 - 1);
        let (c1x, c1y) = ((m1x / CELL_M).floor() as i32 + 1, (m1y / CELL_M).floor() as i32 + 1);
        let mut top = 0.0f64;
        for y in c0y..=c1y {
            for x in c0x..=c1x {
                let c = self.s.cell(x.clamp(0, W - 1), y.clamp(0, H - 1));
                top = top.max(f64::from(c.level));
                if self.fine.is_none() {
                    top = top.max(f64::from(c.height));
                }
            }
        }
        if self.fine.is_some() {
            top = top.max(BERM_M);
            for (key, _) in self.fine_weights(m0x, m0y).into_iter().chain(self.fine_weights(m1x, m1y)).chain(self.fine_weights(m0x, m1y)).chain(self.fine_weights(m1x, m0y)) {
                let Some(t) = self.tile(key) else { continue };
                let i0 = (((m0x - t.x0) / fine::DX_M).floor() as i64 - 1).clamp(0, t.n as i64 - 1) as usize;
                let i1 = (((m1x - t.x0) / fine::DX_M).ceil() as i64 + 1).clamp(0, t.n as i64 - 1) as usize;
                let j0 = (((m0y - t.y0) / fine::DX_M).floor() as i64 - 1).clamp(0, t.n as i64 - 1) as usize;
                let j1 = (((m1y - t.y0) / fine::DX_M).ceil() as i64 + 1).clamp(0, t.n as i64 - 1) as usize;
                for j in j0..=j1 {
                    for i in i0..=i1 {
                        top = top.max(f64::from(t.z[j * t.n + i]));
                    }
                }
                // a box off the tile's nodes reads the cells' smooth ground: take the cells' heights
                if m0x < t.x0 || m0y < t.y0 || m1x > t.x0 + (t.n - 1) as f64 * fine::DX_M || m1y > t.y0 + (t.n - 1) as f64 * fine::DX_M {
                    for y in c0y..=c1y {
                        for x in c0x..=c1x {
                            top = top.max(f64::from(self.s.cell(x.clamp(0, W - 1), y.clamp(0, H - 1)).height) + 200.0);
                        }
                    }
                }
            }
        }
        if let Some(l) = &self.landforms {
            top = l.top_bound(self, m0x, m0y, m1x, m1y, top);
        }
        if let Some(c) = &self.canyons {
            top = top.max(c.top_bound(self, m0x, m0y, m1x, m1y));
        }
        top
    }

    /// One chunk, made from the settings.
    pub fn chunk(&self, cx: i32, cy: i32, cz: i32) -> Chunk {
        let n = CHUNK as i32;
        let mut mats = vec![AIR; CHUNK * CHUNK * CHUNK];
        let v = self.spec.vox_m;
        let z_lo = self.spec.z_floor_m + f64::from(cz * n) * v;
        let z_hi = z_lo + f64::from(n) * v;
        // what may touch the chunk
        let (m0x, m0y) = (f64::from(cx * n) * v, f64::from(cy * n) * v);
        let (m1x, m1y) = (m0x + f64::from(n) * v, m0y + f64::from(n) * v);
        // wholly over all ground and water: air, without a column's work (a cave's shaft rises only to its ground)
        if z_lo > self.top_bound(m0x, m0y, m1x, m1y) + 1.0 {
            return Chunk { at: (cx, cy, cz), mats };
        }
        let (reaches, caves) = self.features_in(m0x, m0y, m1x, m1y);
        for ly in 0..n {
            for lx in 0..n {
                let (x, y) = (cx * n + lx, cy * n + ly);
                let (mx, my, _) = self.metres(x, y, 0);
                let top = self.column_with(mx, my, &reaches, &caves, false);
                if z_lo > top.ground.max(top.water_top) {
                    continue;
                }
                let mut col = self.column_with(mx, my, &reaches, &caves, true);
                self.finish_column(mx, my, &mut col);
                for lz in 0..n {
                    let z = z_lo + (f64::from(lz) + 0.5) * v;
                    if z > z_hi {
                        break;
                    }
                    mats[((lz as usize) * CHUNK + ly as usize) * CHUNK + lx as usize] = self.mat_in(&col, z);
                }
            }
        }
        Chunk { at: (cx, cy, cz), mats }
    }
}

/// One column of the realm's voxels (`Voxels::column`).
#[derive(Clone, Debug)]
pub struct Column {
    /// The ground (river channels cut), the water's top over it and what water it is.
    pub ground: f64,
    pub water_top: f64,
    pub water_mat: Mat,
    cs: [((i32, i32), f64); 4],
    tops: Vec<[f64; EPOCHS + 1]>,
    pub voids: Vec<(f64, f64, bool)>,
    /// The regolith over the bedrock, m (0 but on the fine ground).
    pub soil: f64,
    /// The beach's sand over it, m.
    pub sand: f64,
    /// What lies on the floors of the voids (matured caves only): (bottom, top, material) of the stream sediment and the
    /// breakdown rubble, each inside a void.
    pub fills: Vec<(f64, f64, Mat)>,
    /// Inside a canyon, whose beds then show on its faces.
    pub layered: bool,
    /// A landmark standing on this column (`super::landforms`): what it is made of over the ground it stands on.
    pub land: Option<Box<super::landforms::Land>>,
}

/// Where a point lies on a reach's channel: the water line there (m) and how far along (0..1), if the point is in it.
fn reach_line(s: &Settings, r: &Reach, mx: f64, my: f64) -> Option<(f64, f64)> {
    let a = ((f64::from(r.from.0) + 0.5) * CELL_M, (f64::from(r.from.1) + 0.5) * CELL_M);
    let b = ((f64::from(r.to.0) + 0.5) * CELL_M, (f64::from(r.to.1) + 0.5) * CELL_M);
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let t = if len2 > 0.0 { (((mx - a.0) * dx + (my - a.1) * dy) / len2).clamp(0.0, 1.0) } else { 0.0 };
    let (px, py) = (a.0 + t * dx, a.1 + t * dy);
    let d = ((mx - px).powi(2) + (my - py).powi(2)).sqrt();
    if d > r.width / 2.0 {
        return None;
    }
    let ha = f64::from(s.cell(r.from.0, r.from.1).height).max(0.0);
    let hb = f64::from(s.cell(r.to.0, r.to.1).height).max(0.0);
    Some((ha + t * (hb - ha), t))
}

/// Each cell's drained area, cells (km2): each cell adds itself to every cell downstream.
pub fn drained(s: &Settings) -> Vec<u32> {
    let n = (W * H) as usize;
    let mut area = vec![1u32; n];
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(s.cells[i].height));
    for &i in &order {
        let (x, y) = (i as i32 % W, i as i32 / W);
        if let Some((nx, ny)) = s.down(x, y) {
            if inside(nx, ny) {
                let j = (ny * W + nx) as usize;
                if s.cells[j].height <= s.cells[i].height {
                    area[j] += area[i];
                }
            }
        }
    }
    area
}

/// The rivers: every land cell whose drained area makes a channel, to the cell its water goes to.
pub fn rivers(s: &Settings) -> Vec<Reach> {
    let n = (W * H) as usize;
    let area = drained(s);
    let mut out = Vec::new();
    for i in 0..n {
        let (x, y) = (i as i32 % W, i as i32 / W);
        let c = &s.cells[i];
        if c.water != Water::Land || c.river == 0 {
            continue;
        }
        let Some((nx, ny)) = s.down(x, y) else { continue };
        if !inside(nx, ny) {
            continue;
        }
        let run = if nx != x && ny != y { CELL_M * std::f64::consts::SQRT_2 } else { CELL_M };
        let drop = (f64::from(c.height) - f64::from(s.cell(nx, ny).height).max(0.0)).max(0.0);
        let slope = (drop / run).max(1.0e-4);
        let a_cr = ACR_C * slope.powf(ACR_E);
        if f64::from(area[i]) * CELL_M * CELL_M < a_cr {
            continue;
        }
        // thousands of m3 a year to m3/s
        let q = f64::from(c.river) * 1000.0 / (365.25 * 86400.0);
        let width = W_ANCHOR * (q / Q_ANCHOR).sqrt();
        let depth = H_ANCHOR * (q / Q_ANCHOR).powf(0.35);
        if width < 0.5 {
            continue;
        }
        out.push(Reach { from: (x, y), to: (nx, ny), q, width, depth });
    }
    out
}

/// The caves' passages: each cave's open share of its band laid out as runs from its cell's middle.
pub fn passages(s: &Settings, caves: &[Cave]) -> Vec<Passages> {
    let mut by_cell: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
    for (k, c) in caves.iter().enumerate() {
        by_cell.entry(c.at).or_default().push(k);
    }
    let band = |c: &Cave| {
        let top = f64::from(s.cell(c.at.0, c.at.1).height) - f64::from(c.depth);
        (top, top - f64::from(c.thick.max(1)))
    };
    let mut out = Vec::new();
    for (ci, c) in caves.iter().enumerate() {
        let (top, bot) = band(c);
        let thick = top - bot;
        let mid = (top + bot) / 2.0;
        // the tube: the trunk's area, wider than tall, no taller than its band
        let w0 = TRUNK_D_M / TUBE_ASPECT.sqrt();
        let (w, h) = (w0, (w0 * TUBE_ASPECT).min(thick));
        let canyon = if c.flooded { 0.0 } else { CANYON_M.min((mid - h / 2.0 - bot).max(0.0)) };
        let geo_table = if c.flooded { f64::INFINITY } else { f64::NEG_INFINITY };
        // a side joins where the neighbour has a cave whose band overlaps this one's; the run ends at the side's middle at
        // the two levels' mean, so the two cells' runs meet
        let mut runs: Vec<((i32, i32), f64, f64)> = Vec::new();
        for &(dx, dy) in &SIDES {
            let nb = (c.at.0 + dx, c.at.1 + dy);
            let other = by_cell.get(&nb).and_then(|v| {
                v.iter().map(|&k| band(&caves[k])).find(|&(ht, hb)| hb <= top + thick && ht >= bot - thick && (hb + ht) / 2.0 - mid < 2.0 * thick.max(10.0))
            });
            if let Some((ht, hb)) = other {
                runs.push(((dx, dy), CELL_M / 2.0, 0.5 * (mid + (ht + hb) / 2.0)));
            }
        }
        if runs.is_empty() {
            runs.push(((0, 0), SPUR_M, mid));
        }
        let (cx, cy) = ((f64::from(c.at.0) + 0.5) * CELL_M, (f64::from(c.at.1) + 0.5) * CELL_M);
        let mut segs = Vec::new();
        for (ri, &((dx, dy), len, end_z)) in runs.iter().enumerate() {
            let (ux, uy) = if (dx, dy) == (0, 0) { (1.0, 0.0) } else { (f64::from(dx), f64::from(dy)) };
            let (px, py) = (-uy, ux);
            let amp = MEANDER_AMP * w;
            let wave = MEANDER_M * w;
            let phase = f64::from(crate::hash(c.at.0 * 4 + ri as i32, c.at.1, 0x5ca7) % 1000) / 1000.0 * std::f64::consts::TAU;
            let at = |t: f64| -> [f64; 3] {
                let along = t * len;
                // the bend closes at both ends (sin envelope), so the run starts at the middle and ends at the side's middle
                let off = amp * (std::f64::consts::PI * t).sin() * (along / wave * std::f64::consts::TAU + phase).sin();
                [cx + ux * along + px * off, cy + uy * along + py * off, mid + (end_z - mid) * t]
            };
            let steps = ((len / 12.0).ceil() as usize).max(2);
            for k in 0..steps {
                let (t0, t1) = (k as f64 / steps as f64, (k + 1) as f64 / steps as f64);
                segs.push(Seg { a: at(t0), b: at(t1), w, h, canyon, arch: 0.0, table: geo_table });
            }
            // tributaries along the run
            let mut along = TRIB_EVERY_M * (0.5 + f64::from(crate::hash(c.at.0, c.at.1 * 7 + ri as i32, 0x7e1b) % 100) / 200.0);
            let mut side = if crate::hash(c.at.0, c.at.1, 0x51de + ri as u32) % 2 == 0 { 1.0 } else { -1.0 };
            let mut k = 0;
            while along < len - 30.0 {
                let r = crate::hash(c.at.0 * 31 + k, c.at.1 * 17 + ri as i32, 0x7a1b);
                let tl = 60.0 + f64::from(r % 191);
                let ang = (50.0 + f64::from((r >> 8) % 21)).to_radians();
                // the tributary heads up-system: back against the trunk's way, off to its side
                let (tx, ty) = (-ux * ang.cos() + side * px * ang.sin(), -uy * ang.cos() + side * py * ang.sin());
                let a0 = at(along / len);
                let (tw, th) = (0.5 * w, (0.5 * w * TUBE_ASPECT).min(thick));
                let tc = if c.flooded { 0.0 } else { 0.5 * canyon };
                let n = ((tl / 12.0).ceil() as usize).max(2);
                for q in 0..n {
                    let (s0, s1) = (q as f64 / n as f64 * tl, (q + 1) as f64 / n as f64 * tl);
                    let p = |sv: f64| [a0[0] + tx * sv, a0[1] + ty * sv, (a0[2] + TRIB_RISE * sv).min(top - th / 2.0).max(a0[2])];
                    segs.push(Seg { a: p(s0), b: p(s1), w: tw, h: th, canyon: tc, arch: 0.0, table: geo_table });
                }
                along += TRIB_EVERY_M * (0.75 + f64::from((r >> 16) % 100) / 200.0);
                side = -side;
                k += 1;
            }
        }
        let void_m3 = segs
            .iter()
            .map(|g| {
                let l = ((g.b[0] - g.a[0]).powi(2) + (g.b[1] - g.a[1]).powi(2)).sqrt();
                l * (std::f64::consts::PI / 4.0 * g.w * g.h + 2.0 / 3.0 * CANYON_SHARE * g.w * g.canyon)
            })
            .sum();
        let _ = ci;
        out.push(Passages { cave: *c, top_m: top, bot_m: bot, runs: runs.iter().map(|r| (r.0, r.1)).collect(), width: w, height: h, segs, standing_from: usize::MAX, void_m3, table_m: geo_table, mouth_xy: None });
    }
    out
}

impl Voxels {
    /// The cave pieces (cave, piece) whose tube or canyon may reach the column at a point.
    pub fn pieces_near(&self, mx: f64, my: f64) -> &[(u32, u32)] {
        self.seg_bins.get(&((mx / SEG_BIN_M).floor() as i32, (my / SEG_BIN_M).floor() as i32)).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// The caves' voids in the column at a point (the pieces in its bin, and the mouths' shafts of the caves round it).
    pub fn cave_voids(&self, mx: f64, my: f64, surf: f64) -> Vec<(f64, f64, bool)> {
        self.voids_of(mx, my, surf, true)
    }

    /// `cave_voids`, with or without the pieces drawn at their standing shape (`Passages::standing_from`).
    fn voids_of(&self, mx: f64, my: f64, surf: f64, standing: bool) -> Vec<(f64, f64, bool)> {
        let mut out = Vec::new();
        if let Some(v) = self.seg_bins.get(&((mx / SEG_BIN_M).floor() as i32, (my / SEG_BIN_M).floor() as i32)) {
            for &(ci, gi) in v {
                let p = &self.caves[ci as usize];
                if !standing && gi as usize >= p.standing_from {
                    continue;
                }
                let g = &p.segs[gi as usize];
                let span = match &self.dress {
                    None => piece_span(g, mx, my),
                    Some(_) if (gi as usize) < p.standing_from => super::cave_dressing::span(g, mx, my),
                    Some(_) => piece_span(g, mx, my).map(|s| super::cave_dressing::vault(s, mx, my)),
                };
                if let Some((lo, hi)) = span {
                    split_at_table(lo, hi, g.table, &mut out);
                }
            }
        }
        let (cx, cy) = ((mx / CELL_M).floor() as i32, (my / CELL_M).floor() as i32);
        if let Some(v) = self.cave_at.get(&(cx, cy)) {
            for &k in v {
                let p = &self.caves[k];
                if p.cave.at == (cx, cy) && p.cave.mouth && !p.cave.flooded {
                    let (ccx, ccy) = p.mouth_xy.unwrap_or(((f64::from(cx) + 0.5) * CELL_M, (f64::from(cy) + 0.5) * CELL_M));
                    let r = (p.width.min(SHAFT_MAX_M)) / 2.0;
                    if (mx - ccx).powi(2) + (my - ccy).powi(2) <= r * r {
                        split_at_table((p.top_m + p.bot_m) / 2.0, surf + 1.0, p.table_m, &mut out);
                    }
                }
            }
        }
        out
    }
}

/// The void one piece makes in the column at a point, if the point is under it: (bottom, top). The roof is the tube's
/// ellipse with the piece's arch over it (a parabola of rise `arch` across the tube).
fn piece_span(g: &Seg, mx: f64, my: f64) -> Option<(f64, f64)> {
    let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 { (((mx - g.a[0]) * dx + (my - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
    let d = ((mx - g.a[0] - t * dx).powi(2) + (my - g.a[1] - t * dy).powi(2)).sqrt();
    let hw = g.w / 2.0;
    if d > hw {
        return None;
    }
    let zc = g.a[2] + t * (g.b[2] - g.a[2]);
    let u2 = (d / hw).powi(2);
    let hh = g.h / 2.0 * (1.0 - u2).max(0.0).sqrt();
    let cw = CANYON_SHARE * hw;
    let floor = if g.canyon > 0.0 && d < cw { zc - hh - g.canyon * (1.0 - (d / cw).powi(2)) } else { zc - hh };
    let top = if g.arch > 0.0 { zc + hh + g.arch * (1.0 - u2).max(0.0) } else { zc + hh };
    Some((floor, top))
}

/// A void from `lo` to `hi` under a water table at `table`: its water under the table, its air over it (an infinite table: all one).
fn split_at_table(lo: f64, hi: f64, table: f64, out: &mut Vec<(f64, f64, bool)>) {
    if table >= hi {
        out.push((lo, hi, true));
    } else if table <= lo {
        out.push((lo, hi, false));
    } else {
        out.push((lo, table, true));
        out.push((table, hi, false));
    }
}

/// The void a cave's passages make in the column at a point: (bottom, top, flooded) for each piece it is inside. A tube
/// is an ellipse across its line; a dry cave's canyon is a parabola cut under the tube's floor.
#[allow(dead_code)]
fn cave_span(p: &Passages, mx: f64, my: f64, surf: f64) -> Vec<(f64, f64, bool)> {
    let mut out = Vec::new();
    for g in &p.segs {
        let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
        let l2 = dx * dx + dy * dy;
        let t = if l2 > 0.0 { (((mx - g.a[0]) * dx + (my - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let d = ((mx - g.a[0] - t * dx).powi(2) + (my - g.a[1] - t * dy).powi(2)).sqrt();
        let hw = g.w / 2.0;
        if d > hw {
            continue;
        }
        let zc = g.a[2] + t * (g.b[2] - g.a[2]);
        let hh = g.h / 2.0 * (1.0 - (d / hw).powi(2)).max(0.0).sqrt();
        let cw = CANYON_SHARE * hw;
        let floor = if g.canyon > 0.0 && d < cw { zc - hh - g.canyon * (1.0 - (d / cw).powi(2)) } else { zc - hh };
        out.push((floor, zc + hh, p.cave.flooded));
    }
    if p.cave.mouth && !p.cave.flooded {
        let (cx, cy) = ((f64::from(p.cave.at.0) + 0.5) * CELL_M, (f64::from(p.cave.at.1) + 0.5) * CELL_M);
        let r = (p.width.min(SHAFT_MAX_M)) / 2.0;
        if (mx - cx).powi(2) + (my - cy).powi(2) <= r * r {
            out.push(((p.top_m + p.bot_m) / 2.0, surf + 1.0, false));
        }
    }
    out
}

#[cfg(test)]
#[path = "../../tests/world/voxel__tests.rs"]
mod tests;
