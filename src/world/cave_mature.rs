//! CAVE MATURITY: what time does to a cave that was only dug (`super::voxel::passages`).
//!
//! The generated networks are tubes and canyons that stand wherever they are drawn. Real caves in such rock do not: a roof that
//! cannot span its opening under its own rock fails bed by bed and stopes upward until it arches or the rubble it makes chokes
//! the void (Hoek, Practical Rock Engineering, "structurally controlled instability": "This failure process will continue until
//! natural arching in the rock mass prevents further unravelling or until the opening is full of fallen material"; Betournay,
//! FHWA abandoned-mine workshop: "Equating the total volume of collapsed material with the space available will provide the
//! maximum height of collapse"; Garrard 1981: "Bulking and arching have been recognised as the 'normal' limiting factors on the
//! height of collapse"; White & White 2003: "Breakdown occurs widely in caves. For the most part, breakdown results from simple
//! mechanical processes of bed failure under gravitational load"). Nothing of that was in the world. This module adds it, opt-in
//! (`Voxels::with_mature_caves`, default off), and keeps every number it uses either in the mechanics lane's engine or marked
//! `judgment:` (sources: `source notes: caves-breakdown.md`, `caves-v3.md`).
//!
//! HOW. The matured world is the fixed point of the game's own collapse engine (`mechanics::collapse::settle`) on a FINE lattice
//! (`Params::cell_m`, 1 m: the 4 m cell of v2 made domes from stacked 4 m cubes, doline chains of square pits and piles of cubes),
//! held sparsely round the passages only (a column of the lattice exists where a box of a settle reached it), so a settled world
//! does not move when settled again:
//!
//! 1. A kilometre TILE of the map is matured the first time one of its columns is asked for (and never again), by whoever asks, on
//!    any thread: the same tile is the same on every machine and in every order of asking. The tile's STATIONS are the pieces of
//!    every dry cave network in it and a halo round it (`Params::halo_m`), one every ~12 m (`Params::station_m`), in the order of
//!    the cave and the piece; a flooded cave is supported by its water and left alone (White & White: breakdown follows "removal
//!    of buoyant support when the water level lowers below a passage horizon", so the networks that never drained do not break).
//! 2. At each station `settle` reads the world as dug (the column's own rock, `Makeup::comp_in` of the chemistry's bed, the
//!    world's gravity 13.19 m/s2, Hoek-Brown rock mass at GSI 65) and drops what cannot stand: roofs by Roark's beam and plate
//!    theory against the rock mass's tensile strength, pendants, crushed ribs and pillars (Obert & Duvall), cantilevers. The
//!    fallen cells become void and their mass lands as rubble (bulking 1.6, the rock's own composition, angle of repose 37.5 deg),
//!    heaped on the floor in columns whose heights are kept to the millimetre (a talus cone at repose, not a stack of cubes); a
//!    heap that reaches the roof holds it up, which is where a choked collapse stops. The result is kept and the next station
//!    sees it; the stations whose boxes a fall touched are settled again until a whole sweep drops nothing.
//! 3. THE NATURAL ARCH (`Env`). A flat roof is the conservative reading (a slab in bending); once a bed has failed the rock above
//!    an opening stands on an arch. Protodyakonov's pressure arch (after Szechy 1970, in Garrard 1981, ch. 7, fig. 7.7 and table
//!    7.1) is a parabola of height `h = b / f` over an opening of half-span `b`, `f` the coefficient of firmness of the rock
//!    (`f = sigma_k / 100`, `sigma_k` the cube strength in kgf/cm2, 0.3 for plastic soil to 20 for the strongest rock); "arching
//!    does not occur" where the cover is under 2.5 spans. So a roof cell can fall only inside that arch over the dry opening it
//!    spans (`Env::top`, from the footprint of the dry passages: its half-span is the largest circle of the footprint that covers
//!    the column, its rise the paraboloid `h (2u - u^2)` with `u` the share of the half-span between the column and the edge of the
//!    footprint); the rock above it is held by the arch and no roof check fails it. A stope therefore ends in one of three places:
//!    at its arch (strong rock: under one cell; weak rock: a dome), choked by its own bulked rubble (computed by the engine:
//!    Garrard's `h = 2t / (B - 1)` for a paraboloid dome of void height `t`, bulking `B`), or, where the cover is under 2.5 spans,
//!    at the ground (a collapse doline).
//! 4. The mass book closes exactly: every kilogram of ground that fell is a kilogram of rubble in a heap (or left the box:
//!    `Book::escaped_kg`); the rubble takes `bulking` times the rock's volume, so each collapse swallows `(bulking - 1)/bulking`
//!    of its own void and no more (`Book`).
//! 5. A dome that reaches the ground leaves a collapse doline: the column's ground drops to the rubble's top (a cover-collapse
//!    sinkhole; Betournay: "sinkholes that are created to surface are less than 3 m in diameter but can reach up to 10 m"). The
//!    loose cover (regolith, sand) round the pit slumps to its angle of repose into it (the engine's own rule for loose ground),
//!    which is the bowl and its rim; bare rock round a pit stands vertical (Geological Survey of Ireland: bedrock collapse dolines
//!    "typically have vertical bedrock walls and a high depth-to-width ratio").
//! 6. The floors of the dry passages hold the sediment of the streams that cut their canyons (`Params::fill_share` of the
//!    canyon's depth as loose sand, the erosion lane's 0.3 mm class; White & White 2003: Turner Avenue has "a thin layer of sand
//!    and silt sediment on the floor" and its "breakdown lies unconformably above the clastic sediments": the sediment is laid
//!    first, the rubble on top of it).
//!
//! The query is a column's `Voxels::column` after the hook (`Maturity::fix`): removed cells join its voids, a heap's cells are
//! `REGOLITH` (loose rock: the makeup's regolith composition, the mechanics lane's loose properties) from the floor to the heap's
//! top, the sediment is `SAND`, a doline's ground is lowered. Bedding planes are the makeup's own bed tops: the compositions
//! change there, `Maturity::beds_in` lists them for a column and `bed_hash` names a bed, so a renderer can draw them.
//!
//! Costs: a tile with caves takes seconds (the first column asked in it pays; `Book::seconds`); a tile without any costs a hash
//! lookup. `Maturity::audit` classifies every dry piece of a realm by the closed forms (no settle) in seconds.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::{Arc, OnceLock, RwLock};

use super::makeup::{wet_of_column, CompId, Makeup, Provenance, Wet};
use super::mechanics::collapse::{self, Arch, Cell, Collapse, Why, P3};
use super::mechanics::{self, Mechanics};
use super::settings::Settings;
use super::voxel::{self, Column, Mat, Voxels, AIR, CANYON_SHARE, CELL_M, REGOLITH, SAND};

/// The fine lattice the caves are matured on, metres (`Params::cell_m`'s default). Finer than the game's 4 m voxel on purpose: a
/// cave that stands on it stands for any coarser view of it.
pub const LATTICE_M: f64 = 1.0;
/// Lattice cells across a tile (a world cell, 1 km) at the default lattice.
pub const TILE_CELLS: i32 = (CELL_M / LATTICE_M) as i32;

/// One kgf/cm2 in Pa (Protodyakonov's strengths are in kgf/cm2).
const KGF_CM2_PA: f64 = 98_066.5;

/// The rules of one maturing.
#[derive(Clone, Debug)]
pub struct Params {
    /// Geological Strength Index of the rock mass (`mechanics::collapse::Params::gsi`): Hoek's "blocky / very good".
    pub gsi: f64,
    /// Volume of rubble over the volume of the rock it was (`mechanics::BULKING_ROCK`; the BGS Civils table of Church 1981 and
    /// Hartman 1992 gives strong rocks 63-72 %: limestone 63, basalt 64, gabbro 67, granite 72: `caves-breakdown.md` 5).
    pub bulking: f64,
    /// The lattice cell, metres (1.0; 0.5 costs 8 times the cells).
    pub cell_m: f64,
    /// The box a settle reads round a station, metres each way, and how far above the box the load is read (the thickness that
    /// counts is capped at a span, the weight on a pillar is the whole overburden).
    pub reach_m: f64,
    pub cover_m: f64,
    /// The most a station's box reaches above it, to take in the ground over a cave.
    pub up_max_m: f64,
    /// How far under a station the box is taken to reach, so that rubble finds the floor of a canyon or a shaft inside it and
    /// does not leave the box.
    pub below_m: f64,
    /// judgment: a station every 12 m of passage (a box reaches 12 m each way, so each station sees the one before it).
    pub station_m: f64,
    /// judgment: the stations of the cells beside a tile and up to this far outside it join its sweeps, so that the collapses
    /// near its edge are made with what lies beyond it (96 m).
    pub halo_m: f64,
    /// The most sweeps over the stations (a sweep that drops nothing ends it).
    pub sweeps: u32,
    /// judgment: the share of a dry canyon's depth that its stream's own sediment fills (Palmer: a vadose canyon is cut into
    /// fill and bedrock alike; White & White, Hill: "breakdown ... within sediment, on top of sediment"). 0 for none.
    pub fill_share: f64,
    pub sediment: bool,
    /// The natural arch over a dry opening (`Env`); off, a roof is a flat slab and a stope runs to its choke.
    pub arch: bool,
    /// Garrard 1981 ch. 7 (Protodyakonov): "arching does not occur" where the cover is under 2.5 times the span.
    pub arch_min_cover_spans: f64,
    /// Protodyakonov's table 7.1 range of the coefficient of firmness: 0.3 (plastic ground) to 20 (solid dense quartzite, basalt).
    pub f_min: f64,
    pub f_max: f64,
    /// Hoek 2000: "the strain increases asymptotically when the ratio of rock mass strength to in situ stress falls below about 0.2.
    /// This indicates the onset of severe instability and, without adequate support, the tunnel and the face would both collapse."
    /// Under it an opening does not stand on an arch (the rock yields round it), so its roof is judged as a flat slab and the
    /// ground there is left to the engine's crushing of walls and pillars.
    pub squeeze_ratio: f64,
    /// Keep the columns of the halo as well (the tile's neighbours' view of the border; the tests read them).
    pub keep_halo: bool,
}

impl Default for Params {
    fn default() -> Params {
        Params {
            gsi: 65.0,
            bulking: mechanics::BULKING_ROCK,
            cell_m: LATTICE_M,
            reach_m: 12.0,
            cover_m: 150.0,
            up_max_m: 48.0,
            below_m: 8.0,
            station_m: 12.0,
            halo_m: 96.0,
            sweeps: 48,
            fill_share: 0.5,
            sediment: true,
            arch: true,
            arch_min_cover_spans: 2.5,
            f_min: 0.3,
            f_max: 20.0,
            squeeze_ratio: 0.2,
            keep_halo: false,
        }
    }
}

impl Params {
    fn cells(&self, m: f64) -> i32 {
        (m / self.cell_m).ceil() as i32
    }
    /// Lattice cells across a tile.
    pub fn tile_cells(&self) -> i32 {
        (CELL_M / self.cell_m).round() as i32
    }
}

/// The mass book of one tile's maturing (its stations and halo together).
#[derive(Clone, Debug, Default)]
pub struct Book {
    pub stations: usize,
    pub settles: usize,
    pub sweeps: u32,
    /// Ground that fell: rock, and the loose cover or sediment (kg), and the rock's volume in the ground (m3).
    pub fallen_kg: f64,
    pub rock_kg: f64,
    pub rock_m3: f64,
    /// The loose ground (sediment, soil, sand) that fell, m3 in the ground.
    pub loose_m3: f64,
    /// Lying in heaps at the end, and left the box (kg); and the heaps' volume (m3).
    pub rubble_kg: f64,
    pub escaped_kg: f64,
    pub rubble_m3: f64,
    /// Cells fallen out of the ground (each a lattice cell), by why they failed (`Why` order: Orphan, Roof, Cantilever, Pendant,
    /// Crush, Loose, Slump), and cells of loose rubble that slid.
    pub by_why: [usize; 7],
    pub cells_fallen: usize,
    pub cells_slid: usize,
    /// Mass the settles' heaps claimed over the rubble they really had (a cell of the lattice is whole, a heap's top is not),
    /// taken off the new heaps so that the book stays exact.
    pub phantom_kg: f64,
    /// Columns where a dome reached the ground (collapse dolines).
    pub dolines: usize,
    pub seconds: f64,
    /// Cells of ground that fell in each sweep (the last is 0 when the tile reached its fixed point).
    pub per_sweep: Vec<usize>,
    /// Columns of the dry passages' footprint with a natural arch over them, and of those with none (cover under 2.5 spans).
    pub arch_cols: usize,
    pub open_cols: usize,
    /// Where the time went: laying the stations out and the arch, the settles, taking their results in (s); the engine's passes
    /// and the cells its boxes read, summed over the settles.
    pub secs_setup: f64,
    pub secs_settle: f64,
    pub secs_apply: f64,
    pub passes: u64,
    pub examined: u64,
    /// The first few cells that fell for each reason (lattice cell, `Why` index), to look at what a tile did.
    pub sample: Vec<([i32; 3], usize)>,
}

impl Book {
    /// The rock that fell over the rubble and the escaped: nought when the book is exact.
    pub fn residual_kg(&self) -> f64 {
        self.fallen_kg - self.rubble_kg - self.escaped_kg
    }
}

/// One heap on a floor, as the world keeps it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HeapRec {
    /// The floor's lattice cell (the first free cell over the ground) and the heap's height over its bottom, m.
    pub fb: i32,
    pub h_m: f64,
    /// Lattice cells the heap fills (its cells whose middle lies under its top).
    pub n: i32,
    /// The composition that is most of it (a rubble composition of `Maturity::mech`), and its mass, kg.
    pub comp: CompId,
    pub kg: f64,
}

/// A matured tile.
#[derive(Debug, Default)]
pub struct Tile {
    pub at: (i32, i32),
    /// The lattice cell these columns are on, metres.
    pub cell_m: f64,
    pub book: Book,
    /// Lattice cells that were ground and are void now, by column: runs of z cells (first, last), in order.
    pub runs: HashMap<(i32, i32), Vec<(i32, i32)>>,
    /// The heaps by column.
    pub heaps: HashMap<(i32, i32), Vec<HeapRec>>,
    /// The natural arches over the dry passages (tile and halo): the settle's `Arch`.
    pub env: Arc<Env>,
    /// The runs and heaps of the halo's columns too (`Params::keep_halo`).
    pub halo_runs: HashMap<(i32, i32), Vec<(i32, i32)>>,
    pub halo_heaps: HashMap<(i32, i32), Vec<HeapRec>>,
}

/// The index of the dry caves by the cell they lie under, and the tiles that have any near them.
struct Index {
    by_cell: HashMap<(i32, i32), Vec<usize>>,
    near: HashSet<(i32, i32)>,
}

/// The matured caves of one world (its makeup, its mechanics, its tiles made so far).
pub struct Maturity {
    pub params: Params,
    pub mk: Arc<Makeup>,
    /// The mechanics of the makeup's compositions with the rubble of each added (`Mechanics::with_rubble`).
    pub mech: Mechanics,
    pub g: f64,
    index: OnceLock<Index>,
    tiles: RwLock<HashMap<(i32, i32), Arc<OnceLock<Arc<Tile>>>>>,
}

// ───────────────────────── the natural arch ─────────────────────────

/// The loosened zone over every dry opening of a tile and its halo: for each column of the passages' footprint, the height
/// (metres against the sea) under which a roof cell may fall; above it the rock stands on its arch. `f32::INFINITY` where no
/// arch forms (the cover is under `arch_min_cover_spans` spans). A column that is not over a dry opening holds its rock (it is
/// not a roof). The settle's `Arch`.
#[derive(Debug, Default)]
pub struct Env {
    pub cell_m: f64,
    pub z_floor: f64,
    top: HashMap<(i32, i32), f32>,
    /// Columns under an arch, and columns with none.
    pub arch_cols: usize,
    pub open_cols: usize,
}

impl Env {
    /// The top of the loosened zone at a column of the env's lattice, if it is over a dry opening.
    pub fn top_at(&self, i: i32, j: i32) -> Option<f32> {
        self.top.get(&(i, j)).copied()
    }
    /// The columns the env knows.
    pub fn columns(&self) -> usize {
        self.top.len()
    }
}

impl Arch for Env {
    fn holds(&self, p: P3, vox_m: f64) -> bool {
        let (mx, my) = ((f64::from(p[0]) + 0.5) * vox_m, (f64::from(p[1]) + 0.5) * vox_m);
        let zc = self.z_floor + (f64::from(p[2]) + 0.5) * vox_m;
        let key = ((mx / self.cell_m).floor() as i32, (my / self.cell_m).floor() as i32);
        match self.top.get(&key) {
            Some(&t) => zc as f32 > t,
            None => true,
        }
    }
}

/// A column of the dry passages' footprint, before its arch is worked out.
struct FCol {
    roof: f64,
    ground: f64,
    f: f64,
    /// The rock mass's strength over the weight of the ground at the opening is under `Params::squeeze_ratio`: no arch.
    squeeze: bool,
}

/// Squared distance (cells^2) from each cell of `mask` that is true to the nearest false cell (Felzenszwalb & Huttenlocher 2012's
/// exact transform: two passes of lower envelopes of parabolas).
fn edt_sq(mask: &[bool], w: usize, h: usize) -> Vec<f64> {
    const INF: f64 = 1e30;
    let mut g: Vec<f64> = mask.iter().map(|&m| if m { INF } else { 0.0 }).collect();
    let n = w.max(h);
    let (mut f, mut d, mut v, mut z) = (vec![0.0f64; n], vec![0.0f64; n], vec![0usize; n], vec![0.0f64; n + 1]);
    let one = |f: &[f64], d: &mut [f64], v: &mut [usize], z: &mut [f64]| {
        let n = f.len();
        let mut k = 0usize;
        v[0] = 0;
        z[0] = -INF;
        z[1] = INF;
        for q in 1..n {
            let sect = |k: usize| ((f[q] + (q * q) as f64) - (f[v[k]] + (v[k] * v[k]) as f64)) / (2.0 * (q as f64 - v[k] as f64));
            let mut s = sect(k);
            while s <= z[k] {
                k -= 1;
                s = sect(k);
            }
            k += 1;
            v[k] = q;
            z[k] = s;
            z[k + 1] = INF;
        }
        k = 0;
        for q in 0..n {
            while z[k + 1] < q as f64 {
                k += 1;
            }
            let p = v[k];
            d[q] = ((q as f64 - p as f64).powi(2)) + f[p];
        }
    };
    for x in 0..w {
        for y in 0..h {
            f[y] = g[y * w + x];
        }
        one(&f[..h], &mut d[..h], &mut v, &mut z);
        for y in 0..h {
            g[y * w + x] = d[y];
        }
    }
    for y in 0..h {
        for x in 0..w {
            f[x] = g[y * w + x];
        }
        one(&f[..w], &mut d[..w], &mut v, &mut z);
        for x in 0..w {
            g[y * w + x] = d[x];
        }
    }
    g
}

/// The arch over a footprint of columns: each column's half-span `B` (the radius of the largest circle of the footprint that
/// covers it, found by painting a disk of radius `r` at every ridge point of the distance transform), its edge distance `e` (m),
/// and the top of the loosened zone `roof + (B / f) (2u - u^2)`, `u = e / B` (a parabola over the half-span: `h` at the middle
/// of it, 0 at its abutments), or none where the cover is under `min_spans` spans. Returns the env and its counts.
fn arch_over(fp: &HashMap<(i32, i32), FCol>, cell_m: f64, z_floor: f64, min_spans: f64) -> Env {
    let mut env = Env { cell_m, z_floor, ..Default::default() };
    if fp.is_empty() {
        return env;
    }
    let (mut i0, mut i1, mut j0, mut j1) = (i32::MAX, i32::MIN, i32::MAX, i32::MIN);
    for &(i, j) in fp.keys() {
        i0 = i0.min(i);
        i1 = i1.max(i);
        j0 = j0.min(j);
        j1 = j1.max(j);
    }
    let (ox, oy) = (i0 - 2, j0 - 2);
    let (w, h) = ((i1 - i0 + 5) as usize, (j1 - j0 + 5) as usize);
    let mut mask = vec![false; w * h];
    for &(i, j) in fp.keys() {
        mask[((j - oy) as usize) * w + (i - ox) as usize] = true;
    }
    let d2 = edt_sq(&mask, w, h);
    // the covering radius, cells
    let rad = |ix: usize| d2[ix].sqrt();
    let mut cover: Vec<f32> = (0..w * h).map(|ix| if mask[ix] { (rad(ix) - 0.5).max(0.5) as f32 } else { 0.0 }).collect();
    for y in 1..h - 1 {
        for x in 1..w - 1 {
            let ix = y * w + x;
            if !mask[ix] {
                continue;
            }
            let c = d2[ix];
            let ridge = [(-1i32, -1i32), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)].iter().all(|&(dx, dy)| d2[((y as i32 + dy) as usize) * w + (x as i32 + dx) as usize] <= c);
            if !ridge {
                continue;
            }
            let r = c.sqrt();
            let b = (r - 0.5).max(0.5) as f32;
            let rr = r.ceil() as i32;
            for dy in -rr..=rr {
                for dx in -rr..=rr {
                    if f64::from(dx * dx + dy * dy) <= c + 1e-9 {
                        let (px, py) = (x as i32 + dx, y as i32 + dy);
                        if px >= 0 && py >= 0 && (px as usize) < w && (py as usize) < h {
                            let q = (py as usize) * w + px as usize;
                            if mask[q] && cover[q] < b {
                                cover[q] = b;
                            }
                        }
                    }
                }
            }
        }
    }
    for (&(i, j), fc) in fp {
        let ix = ((j - oy) as usize) * w + (i - ox) as usize;
        let e = ((rad(ix) - 0.5).max(0.5)) * cell_m;
        let b = (f64::from(cover[ix]) * cell_m).max(e);
        let depth = fc.ground - fc.roof;
        if fc.squeeze || depth < min_spans * 2.0 * b {
            env.top.insert((i, j), f32::INFINITY);
            env.open_cols += 1;
        } else {
            let u = (e / b).min(1.0);
            env.top.insert((i, j), (fc.roof + b / fc.f * (2.0 * u - u * u)) as f32);
            env.arch_cols += 1;
        }
    }
    env
}

// ───────────────────────── the lattice and what is on it ─────────────────────────

/// One lattice column as the world has it (generated, with the sediment), and its cells by height, made as asked.
struct LCol {
    col: Column,
    mx: f64,
    my: f64,
    k0: i32,
    cells: Vec<Cell>,
}

struct Lattice<'a> {
    v: &'a Voxels,
    m: &'a Maturity,
    zf: f64,
    cell: f64,
    air: Cell,
    cols: HashMap<(i32, i32), LCol>,
}

impl<'a> Lattice<'a> {
    fn new(v: &'a Voxels, m: &'a Maturity) -> Lattice<'a> {
        Lattice { v, m, zf: v.spec.z_floor_m, cell: m.params.cell_m, air: Cell { mat: AIR, comp: m.mk.fixed(AIR) }, cols: HashMap::new() }
    }

    fn lcol(&mut self, i: i32, j: i32) -> &mut LCol {
        let (v, m, cell) = (self.v, self.m, self.cell);
        self.cols.entry((i, j)).or_insert_with(|| {
            let (mx, my) = ((f64::from(i) + 0.5) * cell, (f64::from(j) + 0.5) * cell);
            let mut col = v.column_to_mature(mx, my);
            m.add_sediment(v, mx, my, &mut col);
            LCol { col, mx, my, k0: 0, cells: Vec::new() }
        })
    }

    /// The ground's own cell at lattice (i, j, k): what the generated world holds there (water and air are void to the structure,
    /// as in a settle of the world as dug).
    fn raw(&mut self, p: P3) -> Cell {
        let (zf, air, cell) = (self.zf, self.air, self.cell);
        let (v, m) = (self.v, self.m);
        let lc = self.lcol(p[0], p[1]);
        let kg = ((lc.col.ground - zf) / cell).floor() as i32;
        if p[2] > kg + 1 {
            return air;
        }
        if lc.cells.is_empty() {
            lc.k0 = p[2];
        }
        // grow the strip to hold the cell
        while p[2] < lc.k0 {
            let c = Self::make(v, m, lc, zf, cell, lc.k0 - 1);
            lc.cells.insert(0, c);
            lc.k0 -= 1;
        }
        while p[2] >= lc.k0 + lc.cells.len() as i32 {
            let k = lc.k0 + lc.cells.len() as i32;
            let c = Self::make(v, m, lc, zf, cell, k);
            lc.cells.push(c);
        }
        lc.cells[(p[2] - lc.k0) as usize]
    }

    fn make(v: &Voxels, m: &Maturity, lc: &LCol, zf: f64, cell: f64, k: i32) -> Cell {
        let z = zf + (f64::from(k) + 0.5) * cell;
        let mat = v.mat_in(&lc.col, z);
        // water and air are void to the structure (the mechanics' convention: no buoyancy), so the water of a flooded cave is a
        // hole in the lattice as it is in a settle of the world as dug; the flooded caves themselves are not stations
        if !voxel::is_solid(mat) {
            return Cell { mat: AIR, comp: m.mk.fixed(AIR) };
        }
        Cell { mat, comp: m.mk.comp_in(mat, lc.mx, lc.my, z, lc.col.ground - z, wet_of_column(&lc.col)) }
    }
}

// ───────────────────────── what the collapses leave ─────────────────────────

/// One heap of rubble standing on a floor, by composition (a rubble composition of the mechanics' book, kg).
#[derive(Clone, Debug, Default)]
struct Heap {
    kg: Vec<(CompId, f64)>,
}

impl Heap {
    fn total_kg(&self) -> f64 {
        self.kg.iter().map(|e| e.1).sum()
    }
    fn vol(&self, mech: &Mechanics) -> f64 {
        self.kg.iter().map(|e| e.1 / mech.props(e.0).density.max(1.0)).sum()
    }
    /// The height over the floor, m, on a lattice of the given cell.
    fn height(&self, mech: &Mechanics, cell: f64) -> f64 {
        self.vol(mech) / (cell * cell)
    }
    /// Lattice cells whose middle lies under the top.
    fn cells(&self, mech: &Mechanics, cell: f64) -> i32 {
        ((self.height(mech, cell) / cell - 0.5).ceil().max(0.0)) as i32
    }
    fn dominant(&self) -> CompId {
        self.kg.iter().max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0))).map(|e| e.0).unwrap_or(0)
    }
    fn add(&mut self, comp: CompId, kg: f64) {
        match self.kg.iter_mut().find(|e| e.0 == comp) {
            Some(e) => e.1 += kg,
            None => {
                self.kg.push((comp, kg));
                self.kg.sort_by_key(|e| e.0);
            }
        }
    }
}

struct Overlay {
    cell: f64,
    /// Cells of ground that fell.
    removed: HashSet<P3>,
    /// Heaps by column: (floor cell, heap), floors ascending.
    heaps: BTreeMap<(i32, i32), Vec<(i32, Heap)>>,
}

impl Overlay {
    fn new(cell: f64) -> Overlay {
        Overlay { cell, removed: HashSet::new(), heaps: BTreeMap::new() }
    }

    /// The cell of the overlay at p, if it changes the ground's: a hole where the ground fell, rubble where a heap stands.
    fn cell(&self, p: P3, mech: &Mechanics, air: Cell) -> Option<Cell> {
        // rubble first: a heap stands in the cells of a dome that fell as well as in the passage's own
        if let Some(hs) = self.heaps.get(&(p[0], p[1])) {
            for (fb, h) in hs {
                if p[2] >= *fb && p[2] < *fb + h.cells(mech, self.cell) {
                    return Some(Cell { mat: REGOLITH, comp: h.dominant() });
                }
            }
        }
        if self.removed.contains(&p) {
            return Some(air);
        }
        None
    }

    /// The heap that holds a lattice cell (its index in its column's list).
    fn heap_cell(&self, p: P3, mech: &Mechanics) -> Option<usize> {
        let hs = self.heaps.get(&(p[0], p[1]))?;
        hs.iter().position(|(fb, h)| p[2] >= *fb && p[2] < *fb + h.cells(mech, self.cell))
    }

    /// Take a settle's result in: the ground that fell is void, the rubble heaps on the floors, exactly.
    fn apply(&mut self, c: &Collapse, mech: &Mechanics, book: &mut Book) {
        let cell = self.cell;
        // 1. classify against the heaps as the settle read them
        let mut orig_kg = 0.0;
        let mut rock_kg = 0.0;
        let mut rock_m3 = 0.0;
        let mut from_heap: Vec<((i32, i32), usize, f64)> = Vec::new();
        let mut orig: Vec<P3> = Vec::new();
        for f in &c.fallen {
            if let Some(ix) = self.heap_cell(f.at, mech) {
                from_heap.push(((f.at[0], f.at[1]), ix, f.kg));
                book.cells_slid += 1;
            } else {
                orig.push(f.at);
                orig_kg += f.kg;
                let pr = mech.props(f.comp);
                if pr.loose.is_none() {
                    rock_kg += f.kg;
                    rock_m3 += f.kg / pr.density.max(1.0);
                } else {
                    book.loose_m3 += f.kg / pr.density.max(1.0);
                }
                book.cells_fallen += 1;
                book.by_why[why_ix(f.why)] += 1;
                if book.by_why[why_ix(f.why)] <= 12 {
                    book.sample.push((f.at, why_ix(f.why)));
                }
            }
        }
        // 2. what the heaps give up (never more than they hold)
        let mut taken = 0.0;
        for (xy, ix, kg) in &from_heap {
            let h = &mut self.heaps.get_mut(xy).unwrap()[*ix].1;
            let tot = h.total_kg();
            let take = kg.min(tot);
            if tot > 0.0 {
                for e in h.kg.iter_mut() {
                    e.1 -= take * e.1 / tot;
                }
            }
            taken += take;
        }
        let asked: f64 = from_heap.iter().map(|x| x.2).sum();
        // 3. the new heaps carry exactly what fell out of the ground plus what the old heaps really gave, less what left the box
        let landed_kg: f64 = c.landed.iter().flat_map(|l| l.kg.iter()).map(|x| x.1).sum();
        let expect = (orig_kg + taken - c.escaped_kg).max(0.0);
        let alpha = if landed_kg > 0.0 { expect / landed_kg } else { 0.0 };
        book.phantom_kg += (orig_kg + asked - c.escaped_kg) - expect;
        for p in orig {
            self.removed.insert(p);
        }
        // drop the heaps that are empty now
        for hs in self.heaps.values_mut() {
            hs.retain(|(_, h)| h.total_kg() > 1e-9);
        }
        self.heaps.retain(|_, hs| !hs.is_empty());
        for l in &c.landed {
            let xy = (l.at[0], l.at[1]);
            let fk = l.at[2];
            let list = self.heaps.entry(xy).or_default();
            let at = list.iter().position(|(fb, h)| fk >= *fb && fk <= *fb + h.cells(mech, cell));
            let ix = match at {
                Some(i) => i,
                None => {
                    list.push((fk, Heap::default()));
                    list.sort_by_key(|x| x.0);
                    list.iter().position(|(fb, _)| *fb == fk).unwrap()
                }
            };
            for &(comp, kg) in &l.kg {
                // rock lands as its own rubble; loose ground (sand, regolith, rubble) as itself
                let c2 = if mech.props(comp).loose.is_some() { comp } else { mech.rubble_of(comp) };
                list[ix].1.add(c2, kg * alpha);
            }
        }
        book.fallen_kg += orig_kg;
        book.rock_kg += rock_kg;
        book.rock_m3 += rock_m3;
        book.escaped_kg += c.escaped_kg;
    }
}

fn why_ix(w: Why) -> usize {
    match w {
        Why::Orphan => 0,
        Why::Roof => 1,
        Why::Cantilever => 2,
        Why::Pendant => 3,
        Why::Crush => 4,
        Why::Loose => 5,
        Why::Slump => 6,
    }
}

// ───────────────────────── the maturing ─────────────────────────

/// A place to settle: the lattice cell of a piece of passage and the cell some way over it (the box takes in both), and the
/// column box the settle reads (lattice cells, inclusive).
struct Station {
    lo: P3,
    hi: P3,
    bx: [i32; 4],
}

impl Maturity {
    /// The matured caves of a world whose compositions are `mk`.
    pub fn new(mk: Arc<Makeup>, s: &Settings, params: Params) -> Arc<Maturity> {
        let g = mechanics::world_gravity(s);
        let mech = Mechanics::new(&mk, g).with_rubble(params.bulking);
        Arc::new(Maturity { params, mk, mech, g, index: OnceLock::new(), tiles: RwLock::new(HashMap::new()) })
    }

    fn index(&self, v: &Voxels) -> &Index {
        self.index.get_or_init(|| {
            let mut by_cell: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
            let mut near = HashSet::new();
            for (ci, p) in v.caves.iter().enumerate() {
                if p.cave.flooded {
                    continue;
                }
                by_cell.entry(p.cave.at).or_default().push(ci);
                for dy in -1..=1 {
                    for dx in -1..=1 {
                        near.insert((p.cave.at.0 + dx, p.cave.at.1 + dy));
                    }
                }
            }
            Index { by_cell, near }
        })
    }

    /// The hook of `Voxels::column`: the matured column at a point of the map (metres). `col` is the column as generated.
    pub fn fix(&self, v: &Voxels, mx: f64, my: f64, col: &mut Column) {
        self.add_sediment(v, mx, my, col);
        let c = self.params.cell_m;
        let (i, j) = ((mx / c).floor() as i32, (my / c).floor() as i32);
        let tc = self.params.tile_cells();
        let at = (i.div_euclid(tc), j.div_euclid(tc));
        if !self.index(v).near.contains(&at) {
            return;
        }
        let t = self.tile(v, at);
        t.shape(self, v, i, j, mx, my, col);
    }

    /// The tile at a place of the tile grid, matured the first time (every thread that asks gets the one made).
    pub fn tile(&self, v: &Voxels, at: (i32, i32)) -> Arc<Tile> {
        let slot = {
            let r = self.tiles.read().unwrap();
            r.get(&at).cloned()
        };
        let slot = match slot {
            Some(s) => s,
            None => self.tiles.write().unwrap().entry(at).or_insert_with(|| Arc::new(OnceLock::new())).clone(),
        };
        slot.get_or_init(|| Arc::new(self.solve(v, at))).clone()
    }

    /// The settle rules a tile was matured with, to settle its world again (the natural arches of the tile; loose heaps read
    /// within a cell's quantisation): `lattice_m` is the edge of the lattice the caller reads the world on.
    pub fn settle_params(&self, tile: &Tile, lattice_m: f64) -> collapse::Params {
        let mut prm = collapse::Params::new(lattice_m, self.g);
        prm.gsi = self.params.gsi;
        prm.bulking = self.params.bulking;
        prm.loose_tol = 1.0;
        if self.params.arch {
            prm.arch = Some(tile.env.clone());
        }
        prm
    }

    /// The stream sediment on the floors of the dry canyons at a point: a share of the canyon's depth under the tube's floor
    /// (judgment: where the stream ran; one loose-sand class, the erosion lane's 0.3 mm).
    pub fn add_sediment(&self, v: &Voxels, mx: f64, my: f64, col: &mut Column) {
        if !self.params.sediment || self.params.fill_share <= 0.0 {
            return;
        }
        for &(ci, gi) in v.pieces_near(mx, my) {
            let p = &v.caves[ci as usize];
            if p.cave.flooded {
                continue;
            }
            let g = &p.segs[gi as usize];
            if g.canyon <= 0.0 {
                continue;
            }
            let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
            let l2 = dx * dx + dy * dy;
            let t = if l2 > 0.0 { (((mx - g.a[0]) * dx + (my - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let d = ((mx - g.a[0] - t * dx).powi(2) + (my - g.a[1] - t * dy).powi(2)).sqrt();
            let hw = g.w / 2.0;
            let cw = CANYON_SHARE * hw;
            if d >= cw {
                continue;
            }
            let zc = g.a[2] + t * (g.b[2] - g.a[2]);
            let hh = g.h / 2.0 * (1.0 - (d / hw).powi(2)).max(0.0).sqrt();
            let depth = g.canyon * (1.0 - (d / cw).powi(2));
            let floor = zc - hh - depth;
            let (lo, hi) = (floor, floor + self.params.fill_share * depth);
            // sediment does not lie over (or in) the water of a flooded passage: it would hang there
            if col.voids.iter().any(|&(vl, vh, wet)| wet && vl < hi + self.params.cell_m && vh > lo - self.params.cell_m) {
                continue;
            }
            col.fills.push((lo, hi, SAND));
        }
    }

    /// The dry caves whose pieces can lie in a tile and its halo: those under it and the eight cells round it.
    fn caves_round(&self, v: &Voxels, at: (i32, i32)) -> Vec<usize> {
        let ix = self.index(v);
        let mut ids: Vec<usize> = Vec::new();
        for dy in -1..=1 {
            for dx in -1..=1 {
                if let Some(c) = ix.by_cell.get(&(at.0 + dx, at.1 + dy)) {
                    ids.extend(c);
                }
            }
        }
        ids.sort_unstable();
        ids.dedup();
        ids
    }

    /// The tile's region: the tile and its halo, metres.
    fn region(&self, at: (i32, i32)) -> (f64, f64, f64, f64) {
        let h = self.params.halo_m;
        (f64::from(at.0) * CELL_M - h, f64::from(at.0 + 1) * CELL_M + h, f64::from(at.1) * CELL_M - h, f64::from(at.1 + 1) * CELL_M + h)
    }

    /// The footprint of the dry passages in a tile and its halo, and the natural arch over it. A column is in it where a dry
    /// void of the generated column does not open to the sky (a mouth's shaft has no roof); its roof is the top of that void and
    /// its rock's coefficient of firmness Protodyakonov's `f = sigma_k / 100` (the rock's unconfined strength in kgf/cm2).
    fn env(&self, v: &Voxels, at: (i32, i32)) -> Env {
        let c = self.params.cell_m;
        let (x0, x1, y0, y1) = self.region(at);
        let mut fp: HashMap<(i32, i32), FCol> = HashMap::new();
        let mut seen: HashSet<(i32, i32)> = HashSet::new();
        for ci in self.caves_round(v, at) {
            for g in v.caves[ci].segs.iter().take(v.caves[ci].standing_from) {
                let hw = g.w / 2.0;
                let (bx0, bx1) = (g.a[0].min(g.b[0]) - hw - c, g.a[0].max(g.b[0]) + hw + c);
                let (by0, by1) = (g.a[1].min(g.b[1]) - hw - c, g.a[1].max(g.b[1]) + hw + c);
                if bx1 < x0 || bx0 > x1 || by1 < y0 || by0 > y1 {
                    continue;
                }
                let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
                let l2 = dx * dx + dy * dy;
                for j in ((by0.max(y0) / c).floor() as i32)..=((by1.min(y1) / c).floor() as i32) {
                    for i in ((bx0.max(x0) / c).floor() as i32)..=((bx1.min(x1) / c).floor() as i32) {
                        let (mx, my) = ((f64::from(i) + 0.5) * c, (f64::from(j) + 0.5) * c);
                        let t = if l2 > 0.0 { (((mx - g.a[0]) * dx + (my - g.a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
                        if (mx - g.a[0] - t * dx).powi(2) + (my - g.a[1] - t * dy).powi(2) > hw * hw || !seen.insert((i, j)) {
                            continue;
                        }
                        let col = v.column_to_mature(mx, my);
                        let dry = col.voids.iter().filter(|&&(lo, hi, wet)| !wet && hi < col.ground - 0.5 * c && hi > lo);
                        let roof = dry.map(|x| x.1).fold(f64::NEG_INFINITY, f64::max);
                        if roof == f64::NEG_INFINITY {
                            continue;
                        }
                        let z = roof + 0.5 * c;
                        let mat = v.mat_in(&col, z);
                        let (f, squeeze) = if voxel::is_solid(mat) {
                            let comp = self.mk.comp_in(mat, mx, my, z, col.ground - z, wet_of_column(&col));
                            let p = self.mech.props(comp);
                            if p.loose.is_some() {
                                (0.0, false)
                            } else {
                                let p0 = self.overburden(v, &col, mx, my, roof - 0.5 * g.h);
                                (p.ucs / (KGF_CM2_PA * 100.0), p0 > 0.0 && p.rock_mass(self.params.gsi, 0.0).sigma_cm / p0 < self.params.squeeze_ratio)
                            }
                        } else {
                            (0.0, false)
                        };
                        fp.insert((i, j), FCol { roof, ground: col.ground, f: f.clamp(self.params.f_min, self.params.f_max), squeeze });
                    }
                }
            }
        }
        arch_over(&fp, c, v.spec.z_floor_m, self.params.arch_min_cover_spans)
    }

    /// The weight of the ground over a height at a column, Pa: the density of the rock of each 4 m slice from there to the surface
    /// at the world's gravity (a void or water over it weighs nothing).
    fn overburden(&self, v: &Voxels, col: &Column, mx: f64, my: f64, z0: f64) -> f64 {
        let step: f64 = 4.0;
        let wet = wet_of_column(col);
        let (mut p, mut z) = (0.0, z0);
        while z < col.ground {
            let dz = step.min(col.ground - z);
            let zm = z + 0.5 * dz;
            let mat = v.mat_in(col, zm);
            if voxel::is_solid(mat) {
                let comp = self.mk.comp_in(mat, mx, my, zm, col.ground - zm, wet);
                p += self.mech.props(comp).density * self.g * dz;
            }
            z += dz;
        }
        p
    }

    /// The stations of a tile: a piece of passage every `station_m`, in the order of the cave and the piece, deduplicated by cell.
    fn stations(&self, v: &Voxels, at: (i32, i32), lat: &mut Lattice) -> Vec<Station> {
        let ids = self.caves_round(v, at);
        let (x0, x1, y0, y1) = self.region(at);
        let zf = v.spec.z_floor_m;
        let c = self.params.cell_m;
        let (reach, up_max) = (self.params.cells(self.params.reach_m), self.params.cells(self.params.up_max_m));
        // two stations closer than 4 m are one
        let key_m = 4.0;
        let mut seen: HashSet<(i64, i64, i64)> = HashSet::new();
        let mut out = Vec::new();
        let mut push = |x: f64, y: f64, z: f64, lat: &mut Lattice| {
            if x < x0 || x > x1 || y < y0 || y > y1 {
                return;
            }
            if !seen.insert(((x / key_m).floor() as i64, (y / key_m).floor() as i64, ((z - zf) / key_m).floor() as i64)) {
                return;
            }
            let cell = [(x / c).floor() as i32, (y / c).floor() as i32, ((z - zf) / c).floor() as i32];
            let ground = lat.lcol(cell[0], cell[1]).col.ground;
            let depth_cells = ((ground - z) / c).ceil() as i32;
            let up = (depth_cells + 2).clamp(4, up_max);
            out.push(Station { lo: cell, hi: [cell[0], cell[1], cell[2] + up], bx: [cell[0] - reach, cell[1] - reach, cell[0] + reach, cell[1] + reach] });
        };
        for ci in ids {
            let p = &v.caves[ci];
            for g in p.segs.iter().take(p.standing_from).filter(|g| !g.wet()) {
                let l = ((g.b[0] - g.a[0]).powi(2) + (g.b[1] - g.a[1]).powi(2)).sqrt();
                let n = ((l / self.params.station_m).round() as usize).max(1);
                for s in 0..n {
                    let t = (s as f64 + 0.5) / n as f64;
                    push(g.a[0] + t * (g.b[0] - g.a[0]), g.a[1] + t * (g.b[1] - g.a[1]), g.a[2] + t * (g.b[2] - g.a[2]), lat);
                }
            }
            if p.cave.mouth {
                let (cx, cy) = ((f64::from(p.cave.at.0) + 0.5) * CELL_M, (f64::from(p.cave.at.1) + 0.5) * CELL_M);
                push(cx, cy, (p.top_m + p.bot_m) / 2.0, lat);
            }
        }
        out
    }

    /// Mature one tile: sweep `settle` over its stations until a sweep drops nothing (after the first, only the stations whose
    /// boxes a fall touched are settled again).
    fn solve(&self, v: &Voxels, at: (i32, i32)) -> Tile {
        let t0 = std::time::Instant::now();
        let c = self.params.cell_m;
        let mut lat = Lattice::new(v, self);
        let stations = self.stations(v, at, &mut lat);
        let env = Arc::new(if self.params.arch { self.env(v, at) } else { Env { cell_m: c, z_floor: v.spec.z_floor_m, ..Default::default() } });
        let secs_setup = t0.elapsed().as_secs_f64();
        let mut prm = collapse::Params::new(c, self.g);
        prm.reach = self.params.cells(self.params.reach_m);
        prm.cover = self.params.cells(self.params.cover_m);
        prm.gsi = self.params.gsi;
        prm.bulking = self.params.bulking;
        prm.cell_cap = 400_000;
        prm.loose_tol = 1.0;
        if self.params.arch {
            prm.arch = Some(env.clone());
        }
        let below = self.params.cells(self.params.below_m);
        let mut ov = Overlay::new(c);
        let mut book = Book { stations: stations.len(), arch_cols: env.arch_cols, open_cols: env.open_cols, secs_setup, ..Default::default() };
        let air = lat.air;
        let mut dirty = vec![true; stations.len()];
        for _ in 0..self.params.sweeps {
            let before = book.cells_fallen;
            let mut changed: Vec<[i32; 4]> = Vec::new();
            for (si, st) in stations.iter().enumerate() {
                if !dirty[si] {
                    continue;
                }
                dirty[si] = false;
                let ts = std::time::Instant::now();
                let cl = {
                    let ovr = &ov;
                    let top = st.hi[2] + prm.reach;
                    collapse::settle(
                        &self.mech,
                        |p| {
                            // above the box only the ground is read (the load on a pillar)
                            if p[2] > top {
                                return lat.raw(p);
                            }
                            match ovr.cell(p, &self.mech, air) {
                                Some(c) => c,
                                None => lat.raw(p),
                            }
                        },
                        &[st.lo, st.hi, [st.lo[0], st.lo[1], st.lo[2] - below]],
                        &prm,
                    )
                };
                book.settles += 1;
                book.secs_settle += ts.elapsed().as_secs_f64();
                book.passes += u64::from(cl.passes);
                book.examined += cl.examined as u64;
                if cl.fallen.is_empty() {
                    continue;
                }
                let ta = std::time::Instant::now();
                // a sweep goes on while ground falls; heaps that only shift (a lattice's quantised heap slumps again each time it
                // is read) are kept but do not by themselves ask for another sweep
                let fell = book.cells_fallen;
                ov.apply(&cl, &self.mech, &mut book);
                if book.cells_fallen > fell {
                    let (mut b0, mut b1, mut b2, mut b3) = (i32::MAX, i32::MAX, i32::MIN, i32::MIN);
                    for f in &cl.fallen {
                        b0 = b0.min(f.at[0]);
                        b1 = b1.min(f.at[1]);
                        b2 = b2.max(f.at[0]);
                        b3 = b3.max(f.at[1]);
                    }
                    changed.push([b0, b1, b2, b3]);
                }
                book.secs_apply += ta.elapsed().as_secs_f64();
            }
            book.sweeps += 1;
            book.per_sweep.push(book.cells_fallen - before);
            if changed.is_empty() {
                break;
            }
            for (si, st) in stations.iter().enumerate() {
                if changed.iter().any(|b| b[0] <= st.bx[2] && b[2] >= st.bx[0] && b[1] <= st.bx[3] && b[3] >= st.bx[1]) {
                    dirty[si] = true;
                }
            }
        }
        // the whole solve's heaps, and what of it belongs to this tile
        for hs in ov.heaps.values() {
            for (_, h) in hs {
                book.rubble_kg += h.total_kg();
                book.rubble_m3 += h.vol(&self.mech);
            }
        }
        let tc = self.params.tile_cells();
        let (i0, j0) = (at.0 * tc, at.1 * tc);
        let inside = |x: i32, y: i32| x >= i0 && x < i0 + tc && y >= j0 && y < j0 + tc;
        let (h0, h1, g0, g1) = self.region(at);
        let in_halo = |x: i32, y: i32| {
            let (mx, my) = ((f64::from(x) + 0.5) * c, (f64::from(y) + 0.5) * c);
            mx >= h0 && mx <= h1 && my >= g0 && my <= g1
        };
        let mut cols: BTreeMap<(i32, i32), Vec<i32>> = BTreeMap::new();
        for p in &ov.removed {
            if inside(p[0], p[1]) || (self.params.keep_halo && in_halo(p[0], p[1])) {
                cols.entry((p[0], p[1])).or_default().push(p[2]);
            }
        }
        let mut runs: HashMap<(i32, i32), Vec<(i32, i32)>> = HashMap::new();
        let mut halo_runs: HashMap<(i32, i32), Vec<(i32, i32)>> = HashMap::new();
        let zf = v.spec.z_floor_m;
        for (xy, mut ks) in cols {
            ks.sort_unstable();
            let mut r: Vec<(i32, i32)> = Vec::new();
            for k in ks {
                match r.last_mut() {
                    Some(last) if last.1 + 1 == k => last.1 = k,
                    _ => r.push((k, k)),
                }
            }
            if inside(xy.0, xy.1) {
                if let Some(&(_, k1)) = r.last() {
                    let ground = lat.lcol(xy.0, xy.1).col.ground;
                    book.dolines += usize::from(zf + f64::from(k1 + 1) * c >= ground - 1e-9);
                }
                runs.insert(xy, r.clone());
            }
            if self.params.keep_halo {
                halo_runs.insert(xy, r);
            }
        }
        let mut heaps: HashMap<(i32, i32), Vec<HeapRec>> = HashMap::new();
        let mut halo_heaps: HashMap<(i32, i32), Vec<HeapRec>> = HashMap::new();
        for (&xy, hs) in &ov.heaps {
            let keep_in = inside(xy.0, xy.1);
            if !keep_in && !(self.params.keep_halo && in_halo(xy.0, xy.1)) {
                continue;
            }
            let recs: Vec<HeapRec> = hs.iter().map(|(fb, h)| HeapRec { fb: *fb, h_m: h.height(&self.mech, c), n: h.cells(&self.mech, c), comp: h.dominant(), kg: h.total_kg() }).collect();
            if self.params.keep_halo {
                halo_heaps.insert(xy, recs.clone());
            }
            if keep_in {
                heaps.insert(xy, recs);
            }
        }
        book.seconds = t0.elapsed().as_secs_f64();
        Tile { at, cell_m: c, book, runs, heaps, env, halo_runs, halo_heaps }
    }

    // ───────────────────────── bedding ─────────────────────────

    /// A bed's name as a number (`bed_name`).
    pub fn bed_hash(&self, comp: CompId) -> u32 {
        bed_name(&self.mk, comp)
    }

    /// The beds a column of the matured world crosses between two heights (m): (bottom, top, composition) of each run of one bed,
    /// bottom first, sampled every `step_m`. The bed tops of the makeup are where one run ends and the next begins; air, water,
    /// loose ground and the rubble are not beds.
    pub fn beds_in(&self, v: &Voxels, mx: f64, my: f64, z0: f64, z1: f64, step_m: f64) -> Vec<(f64, f64, CompId)> {
        let col = v.column(mx, my, true);
        let mut out: Vec<(f64, f64, CompId)> = Vec::new();
        let mut z = z0 + step_m / 2.0;
        while z < z1 {
            let mat = v.mat_in(&col, z);
            if voxel::mat_rock(mat).is_some() {
                let c = self.mk.comp_in(mat, mx, my, z, col.ground - z, Wet::Table);
                match out.last_mut() {
                    Some(l) if self.bed_hash(l.2) == self.bed_hash(c) && (z - step_m - l.1).abs() < 1e-6 => l.1 = z,
                    _ => out.push((z - step_m / 2.0, z, c)),
                }
            }
            z += step_m;
        }
        for o in out.iter_mut() {
            o.1 += step_m / 2.0;
        }
        out
    }
}

/// A bed's name as a number: the makeup's bed (column and place in its pile) a composition came from, the same for its dry and wet
/// variants; the composition itself for what is not a bed (regolith, sand, water, air).
pub fn bed_name(mk: &Makeup, comp: CompId) -> u32 {
    match mk.provenance(comp) {
        Provenance::Bed(c, b) => c.wrapping_mul(0x9e37_79b1) ^ (u32::from(b) + 1).wrapping_mul(0x85eb_ca6b),
        _ => 0x8000_0000 | u32::from(comp),
    }
}

// ───────────────────────── a tile shaping a column ─────────────────────────

impl Tile {
    /// The matured column at lattice (i, j): add what fell (void), what lies on the floors (rubble), and lower the ground where a
    /// dome reached it.
    fn shape(&self, m: &Maturity, v: &Voxels, i: i32, j: i32, mx: f64, my: f64, col: &mut Column) {
        let zf = v.spec.z_floor_m;
        let c = self.cell_m;
        let runs = self.runs.get(&(i, j));
        let heaps = self.heaps.get(&(i, j));
        if runs.is_none() && heaps.is_none() {
            return;
        }
        let ground0 = col.ground;
        if let Some(rs) = runs {
            for &(k0, k1) in rs {
                let (lo, hi) = (zf + f64::from(k0) * c, zf + f64::from(k1 + 1) * c);
                col.voids.push((lo, hi, false));
            }
        }
        // the sediment of a cell that fell fell with it
        if let Some(rs) = runs {
            for &(k0, k1) in rs {
                let (lo, hi) = (zf + f64::from(k0) * c, zf + f64::from(k1 + 1) * c);
                let mut out: Vec<(f64, f64, Mat)> = Vec::with_capacity(col.fills.len());
                for &(a, b, mat) in &col.fills {
                    if b <= lo || a >= hi {
                        out.push((a, b, mat));
                    } else {
                        if a < lo {
                            out.push((a, lo, mat));
                        }
                        if b > hi {
                            out.push((hi, b, mat));
                        }
                    }
                }
                col.fills = out;
            }
        }
        // the rubble: where a heap stands, from its floor to its top, in the voids of the column (the passages, flooded or dry,
        // and the cells that fell): rubble sinks to the floor of a flooded passage and the water is under it
        if let Some(hs) = heaps {
            let mut air: Vec<(f64, f64)> = col.voids.iter().map(|v| (v.0, v.1)).collect();
            air.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut merged: Vec<(f64, f64)> = Vec::new();
            for (lo, hi) in air {
                match merged.last_mut() {
                    Some(l) if lo <= l.1 + 1e-9 => l.1 = l.1.max(hi),
                    _ => merged.push((lo, hi)),
                }
            }
            for h in hs {
                let base = zf + f64::from(h.fb) * c;
                let top = self.heap_top(zf, i, j, h, mx, my);
                for &(lo, hi) in &merged {
                    let (a, b) = (lo.max(base), hi.min(top));
                    if b > a {
                        col.fills.insert(0, (a, b, REGOLITH));
                    }
                }
            }
        }
        let _ = m;
        // a dome that reached the ground: the surface falls to the top of what lies in the hole
        if let Some(rs) = runs {
            if let Some(&(k0, _)) = rs.iter().find(|&&(_, k1)| zf + f64::from(k1 + 1) * c >= ground0 - 1e-9) {
                let mut g = zf + f64::from(k0) * c;
                for &(fl, ft, mat) in &col.fills {
                    if mat == REGOLITH && fl >= g - c && ft > g && ft <= ground0 {
                        g = g.max(ft);
                    }
                }
                if g < ground0 {
                    // the loose layers keep their own heights: the sand and the soil are measured down from the ground
                    let drop = ground0 - g;
                    let sand = (col.sand - drop).max(0.0);
                    col.soil = (col.soil + col.sand - sand - drop).max(0.0);
                    col.sand = sand;
                    col.ground = g;
                }
            }
        }
    }

    /// The height of a heap's surface at a point of its column, m: the heap is kept as one height for each lattice column, exact at
    /// the column's middle; between the middles of two columns that carry a heap on the same floor the surface is their bilinear
    /// blend, so a talus reads as a slope at any finer sampling and not as 1 m stairs (a query at a column's middle, which is what
    /// the lattice reads, gets its exact height; where a neighbour has no heap on that floor the column's own height is used).
    fn heap_top(&self, zf: f64, i: i32, j: i32, h: &HeapRec, mx: f64, my: f64) -> f64 {
        let c = self.cell_m;
        let own = zf + f64::from(h.fb) * c + h.h_m;
        let (qx, qy) = (mx / c - 0.5, my / c - 0.5);
        let (x0, y0) = (qx.floor() as i32, qy.floor() as i32);
        let (tx, ty) = (qx - f64::from(x0), qy - f64::from(y0));
        if tx.abs() < 1e-9 && ty.abs() < 1e-9 {
            return own;
        }
        let mut acc = 0.0;
        for (dx, dy, w) in [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)] {
            let key = (x0 + dx, y0 + dy);
            let top = if key == (i, j) {
                own
            } else {
                self.heaps.get(&key).and_then(|hs| hs.iter().find(|o| o.fb == h.fb)).map_or(own, |o| zf + f64::from(o.fb) * c + o.h_m)
            };
            acc += w * top;
        }
        acc
    }

    /// Cells that fell in this tile, lattice cells.
    pub fn cells_removed(&self) -> usize {
        self.runs.values().map(|r| r.iter().map(|&(a, b)| (b - a + 1) as usize).sum::<usize>()).sum()
    }
}

// ───────────────────────── the audit ─────────────────────────

/// What the physics says of one class of dry passage (a rock's, or the realm's): the closed forms, no settle.
#[derive(Clone, Debug, Default)]
pub struct AuditRow {
    pub pieces: u64,
    pub km: f64,
    /// The roof stands as it was drawn: Roark's beam over the width, the rock mass's tensile strength, thickness capped at the span
    /// (`collapse::roof_check`, the engine's own).
    pub stands_flat: u64,
    /// The flat roof fails and the rock above stands on Protodyakonov's arch within a cell of the crown (the stope is invisible).
    pub arch_in_crown: u64,
    /// The flat roof fails and the arch is a dome higher than a cell: a stope to the arch (`h = b / f`) that its own bulked rubble
    /// does not choke first (Garrard: a paraboloid dome chokes at `2 t / (B - 1)`).
    pub arch_dome: u64,
    /// The arch is higher than the choke: the rubble fills the void first, the passage is a breakdown choke.
    pub choked: u64,
    /// The flat roof fails and the cover is under 2.5 spans: no arch, the stope goes to the ground (a collapse doline).
    pub breaks_to_surface: u64,
    /// The rock mass's strength is under `squeeze_ratio` of the weight of the ground (Hoek 2000): no arch, the opening closes.
    pub squeezes: u64,
    /// Not exclusive: the stress at the walls of the elliptical opening (Inglis, Sheorey's horizontal stress) is over the rock mass's
    /// strength.
    pub wall_yield: u64,
    /// Sums for the means: the widest flat roof that stands in this rock at a cover of a span or more (`2 sigma_t / (rho g)`, m) and the
    /// deepest cover at which the opening does not squeeze (`sigma_cm / (0.2 rho g)`, m).
    pub sum_span_max_m: f64,
    pub sum_depth_max_m: f64,
    pub sum_width_m: f64,
    pub sum_cover_m: f64,
    /// Sum of the domes' rise over the crown (`b / f`, m), over the pieces counted in `arch_dome`.
    pub sum_dome_rise_m: f64,
}

impl AuditRow {
    fn add(&mut self, o: &AuditRow) {
        self.pieces += o.pieces;
        self.km += o.km;
        self.stands_flat += o.stands_flat;
        self.arch_in_crown += o.arch_in_crown;
        self.arch_dome += o.arch_dome;
        self.choked += o.choked;
        self.breaks_to_surface += o.breaks_to_surface;
        self.squeezes += o.squeezes;
        self.wall_yield += o.wall_yield;
        self.sum_span_max_m += o.sum_span_max_m;
        self.sum_depth_max_m += o.sum_depth_max_m;
        self.sum_width_m += o.sum_width_m;
        self.sum_cover_m += o.sum_cover_m;
        self.sum_dome_rise_m += o.sum_dome_rise_m;
    }
    /// The pieces whose roof, as drawn, cannot stand (everything but `stands_flat`, with the arched ones that stand as dug counted
    /// among them: the flat roof failed, the arch holds it).
    pub fn flat_fails(&self) -> u64 {
        self.pieces - self.stands_flat
    }
    /// The pieces that end as breakdown, not as a stable opening: choked, broken to the surface, or squeezed shut.
    pub fn collapses(&self) -> u64 {
        self.choked + self.breaks_to_surface + self.squeezes
    }
}

/// The realm's dry passages by the closed forms of the physics, in total and by the rock of the crown.
#[derive(Clone, Debug, Default)]
pub struct Audit {
    pub total: AuditRow,
    pub by_rock: BTreeMap<&'static str, AuditRow>,
    /// Pieces skipped: no dry void at the piece's middle, or its crown not in rock.
    pub skipped: u64,
    /// Pieces of the dry networks that lie wholly under their water table (`voxel::Seg::wet`, after `Voxels::with_cave_rules`): held
    /// up by their water, not audited (0 for the networks as generated, whose pieces share their network's flag).
    pub phreatic: u64,
    pub seconds: f64,
}

impl Maturity {
    /// Classifies every `stride`-th dry piece of the realm's networks (the tubes and canyons; a mouth's shaft is not a piece, a flooded network is not in it) by the closed
    /// forms: the flat roof by the engine's `roof_check` (a beam over the tube's width), the natural arch by Protodyakonov's `h = b / f`
    /// with the choke of Garrard's paraboloid, squeezing by Hoek's `sigma_cm / p0 < 0.2`, the walls by Inglis with Sheorey's `k`.
    /// No settle: seconds for the whole realm. `threads` workers.
    pub fn audit(&self, v: &Voxels, stride: usize, threads: usize) -> Audit {
        let t0 = std::time::Instant::now();
        let dry: Vec<usize> = (0..v.caves.len()).filter(|&i| !v.caves[i].cave.flooded).collect();
        let threads = threads.max(1);
        // Each cave's own audit (its pieces added in their order), the caves dealt out to the threads; the realm's is the sum of the
        // caves' in cave order. (Summing a thread's share first, then the shares, made the float sums depend on how many threads ran:
        // 1 and 7 threads gave different last bits; now the thread count only changes the time.)
        let parts: Vec<Vec<(usize, Audit)>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads)
                .map(|t| {
                    let dry = &dry;
                    sc.spawn(move || {
                        let mut out = Vec::new();
                        for (k, &ci) in dry.iter().enumerate() {
                            if k % threads != t {
                                continue;
                            }
                            let mut a = Audit::default();
                            for g in v.caves[ci].segs.iter().step_by(stride.max(1)) {
                                self.audit_piece(v, g, &mut a);
                            }
                            out.push((k, a));
                        }
                        out
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut by_cave: Vec<Option<Audit>> = vec![None; dry.len()];
        for (k, a) in parts.into_iter().flatten() {
            by_cave[k] = Some(a);
        }
        let mut out = Audit::default();
        for p in by_cave.into_iter().flatten() {
            out.total.add(&p.total);
            out.skipped += p.skipped;
            out.phreatic += p.phreatic;
            for (k, r) in p.by_rock {
                out.by_rock.entry(k).or_default().add(&r);
            }
        }
        out.seconds = t0.elapsed().as_secs_f64();
        out
    }

    fn audit_piece(&self, v: &Voxels, g: &voxel::Seg, a: &mut Audit) {
        let (mx, my, zc) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
        if g.wet() {
            a.phreatic += 1;
            return;
        }
        let col = v.column_raw(mx, my, true);
        // the dry void at the piece's middle; a piece whose water stands over its middle (the solved table) is read at its crown
        let crown = zc + g.h / 2.0 + g.arch - 0.01;
        let dry_at = |z: f64| col.voids.iter().find(|x| !x.2 && x.0 <= z && x.1 >= z).copied();
        let Some((_, roof, _)) = dry_at(zc).or_else(|| (g.table > zc).then(|| dry_at(crown)).flatten()) else {
            a.skipped += 1;
            return;
        };
        let zr = roof + 0.5;
        let mat = v.mat_in(&col, zr);
        let Some(rock) = voxel::mat_rock(mat).or_else(|| voxel::is_solid(mat).then_some(v.rock_at(mx, my, zr))) else {
            a.skipped += 1;
            return;
        };
        let wet = wet_of_column(&col);
        let comp = self.mk.comp_in(mat, mx, my, zr, col.ground - zr, wet);
        let props = self.mech.props(comp);
        if props.loose.is_some() || props.ucs <= 0.0 {
            a.skipped += 1;
            return;
        }
        let rm = props.rock_mass(self.params.gsi, 0.0);
        let (w, h) = (g.w, g.h);
        let cover = (col.ground - roof).max(0.0);
        let km = ((g.b[0] - g.a[0]).powi(2) + (g.b[1] - g.a[1]).powi(2) + (g.b[2] - g.a[2]).powi(2)).sqrt() / 1000.0;
        let rho = props.density;
        let p0 = self.overburden(v, &col, mx, my, zc);
        let mut r = AuditRow { pieces: 1, km, sum_width_m: w, sum_cover_m: cover, ..Default::default() };
        r.sum_span_max_m = 2.0 * rm.sigma_t / (rho * self.g);
        r.sum_depth_max_m = rm.sigma_cm / (self.params.squeeze_ratio * rho * self.g);
        // the walls: Inglis' ellipse of semi-axes w/2, h/2 in Sheorey's stress field
        let depth = (col.ground - zc).max(1.0);
        let k = (0.25 + 7.0 * (rm.e_rm / 1e9) * (0.001 + 1.0 / depth)).clamp(0.3, 3.0);
        let (sw, _) = collapse::opening_stress(w / 2.0, h / 2.0, p0, k * p0);
        if sw > rm.sigma_cm {
            r.wall_yield = 1;
        }
        let flat = collapse::roof_check(rho, self.g, cover, w, 1.0e3, 2, 2, 1.0, rm.sigma_t);
        let f = (props.ucs / (KGF_CM2_PA * 100.0)).clamp(self.params.f_min, self.params.f_max);
        // the rise of the arch over the crown as drawn: a piece drawn with its arch (`Seg::arch`) has none of it left to stope
        let rise = ((w / 2.0) / f - g.arch).max(0.0);
        let choke = 2.0 * h / (self.params.bulking - 1.0);
        if p0 > 0.0 && rm.sigma_cm / p0 < self.params.squeeze_ratio {
            r.squeezes = 1;
        } else if flat.factor() >= 1.0 {
            r.stands_flat = 1;
        } else if cover < self.params.arch_min_cover_spans * w {
            r.breaks_to_surface = 1;
        } else if rise <= self.params.cell_m {
            r.arch_in_crown = 1;
        } else if rise <= choke {
            r.arch_dome = 1;
            r.sum_dome_rise_m = rise;
        } else {
            r.choked = 1;
        }
        a.total.add(&r);
        a.by_rock.entry(rock.name()).or_default().add(&r);
    }
}


pub mod rules;
pub mod genesis;
pub mod other;

#[cfg(test)]
#[path = "../../tests/world/cave_mature__tests.rs"]
mod tests;
