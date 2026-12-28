//! The ground's water in a liquids' region (WIRE): the pores of the region's rock hold the world's own ground water (`makeup::Makeup::seed_water`, the
//! table the makeup bakes), it moves through the rock and it trades with the liquid sim's water where rock meets an open cell.
//!
//! THE METHOD (docs/WORLD-LIQUID.md, "Ground water"):
//!
//! - **The store.** Each rock cell's pores hold whole grams of H2O up to what they hold full (`SeedCell::cap_h2o_kg`). A column of the region (the cells
//!   over one map cell) is one Dupuit-Forchheimer aquifer: its water fills its pores from the bottom up, and the height it reaches is the column's table
//!   `H` (the head, hydrostatic down the column). The makeup's own ground water is Dupuit-Forchheimer too (`chem::ground`), so the region's water and the
//!   realm's are one model at two scales. Pores of sea water or brine (under the Ghyben-Herzberg interface, under the sea floor) are not this store: they
//!   stand (judgment: no density-driven flow, the interface does not move).
//! - **Flow between columns.** Darcy across each face between two columns: `Q = T (H_a - H_b)` (the face as wide as the cells are apart), `T` the sum
//!   over the levels both columns hold pores of the cells' conductivity (harmonic mean of the two) times the thickness saturated in the column with the
//!   higher table (upstream weighting, the usual Dupuit-Forchheimer reading). Beyond the region's sides the far ground holds its own table (the
//!   column's at the start: the world's solved table) and trades with the side columns the same way.
//! - **Where rock meets an open cell** (a cave, a pit, the ground's surface, the sea floor at the shore): Darcy across the face, `q = K A (psi - phi) /
//!   (FACE_L h)` from the rock cell's middle to the face (`FACE_L` judgment), `psi` the rock's head (its column's `H` where the cell holds water at the
//!   face; the cell's own height where it is dry: no suction, judgment) and `phi` the open side's (the free surface of the water standing there, else
//!   the face's lowest point: a seepage face at the air's pressure; the water's head is the liquid's own potential, `Liquids::water_head`). Out of the rock: springs, seeps, a pit filling, a cave's walls running; into it:
//!   standing water soaking in. A cave the region holds sealed (no open path to the region's top or sides) keeps its air: the air is pressed as water
//!   comes in (Boyle, isothermal) and holds the water back by its pressure over the air's.
//! - **Time.** Backward Euler in the heads (the faces' `T` and the seepage conductances held at the step's start, the outflows to open cells implicit,
//!   the water soaking in explicit), solved by conjugate gradients, so a step of an hour or a day is stable; the grams then move by the solved heads,
//!   whole grams, no column giving more than it holds, and each column's table is read again from its grams. The books are exact whatever the step.
//! - **Rain** (`RainIn`): what falls on a column's ground soaks in as far as the rock takes it (its conductivity at a unit gradient, the room in its
//!   pores: Horton's excess and Dunne's saturation excess as one rule) and the rest lands on the liquid as surface water.
//! - **The books** (`GroundBook`), per chemistry column of the makeup: what was seeded, what came across the region's sides from the column's far ground,
//!   what came in from another column's cells in the region, what rain put straight into the pores, what went to the liquid (net of what soaked in).
//!   The column's store is always `seeded + far + lateral + rain - to_liquid`, to the gram; the makeup's book of the column leaves by
//!   `to_liquid - lateral - rain` (`Ground::sync_draws` posts it: `Makeup::draw_ground`).
//!
//! Units: m, s, kg (grams in the books), K, Pa. The world's pull and water density come from the region's `Ambient`.

use std::collections::{BTreeMap, HashMap};

use super::{Liquids, Region};
use crate::world::makeup::{Makeup, SeedCell};

/// The seepage path from a rock cell's middle to its face, as a share of the cell's side (judgment: half a cell, the distance itself).
pub const FACE_L: f64 = 0.5;
/// The least specific yield a column's table is stepped with (judgment, numerics: a table in a cell of almost no pores still has a storage to step).
pub const SY_MIN: f64 = 1.0e-4;
/// Conjugate gradients: stop when the residual is this share of the right-hand side's norm (judgment, numerics), or after `CG_MAX` iterations.
pub const CG_TOL: f64 = 1.0e-10;
pub const CG_MAX: usize = 4000;
/// Picard iterations a step takes at most to settle which seepage faces drain (judgment, numerics), and the heads' change that ends them, m.
pub const PICARD_MAX: usize = 12;
pub const PICARD_TOL_M: f64 = 1.0e-3;
/// WIRE v2: a body of standing water whose surface would spread over more than this many cells of a layer is not given an implicit level (its water runs
/// off or spreads too wide to rise within a step: its faces see its level as it stands). judgment, numerics.
pub const BODY_AREA_CAP: usize = 4096;
/// WIRE v2: the least surface a body's implicit level is stepped with, cells (a body under a sealed roof cannot rise; its air holds it: judgment, numerics).
pub const BODY_AREA_MIN: f64 = 1.0e-3;
/// WIRE v3: the specific storage of the saturated rock under the table, 1/m: the water a full cell gives per metre its head falls (the rock's and the
/// water's compressibility, `Ss = rho g (alpha + n beta)`, Freeze & Cherry 1979 eq. 2.60): sound rock's 3.24e-6 1/m (GW-Project Box 2, Table Box 2-2,
/// from Domenico & Mifflin 1965; fissured rock 3.28e-6 to 6.68e-5; source notes: wire3.md).
pub const SPECIFIC_STORAGE_PER_M: f64 = 3.24e-6;
/// WIRE v3: the least saturated thickness a table cell is given in its vertical conductance, as a share of the cell (judgment, numerics: a table at a
/// cell's very bottom still joins the cell under it).
pub const TABLE_MIN_SHARE: f64 = 0.05;

/// LIVE CYCLE v4: Ghyben-Herzberg's ratio, the depth of the fresh lens under the sea's level to its table's height over it: groundwater-B-hawaii.md 1
/// (USGS): "Assuming specific gravities for freshwater and saltwater of 1.000 and 1.025, respectively, the Ghyben-Herzberg relation predicts
/// that every foot of freshwater above sea level must be balanced by 40 ft of freshwater below sea level".
pub const LENS_ALPHA: f64 = 40.0;

/// WIRE v3: one slab of the rock under a region's floor (`makeup::Makeup::seed_base_layers`): its thickness (m), its transmissivity (m2/s: the integral of
/// its horizontal conductivity over the saturated part of it), and its resistance to vertical flow (s: the integral of dz / K_v over it; nought: none of
/// its own, the v2 base).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Slab {
    pub th_m: f64,
    pub t_m2_s: f64,
    pub rv_s: f64,
}

/// WIRE v3: a side of a side column where the region's ground trades with the far ground: the column, which side (0 +x, 1 -x, 2 +y, 3 -y), and the far
/// ground's head (m over the sea) at the far boundary's distance (`Ground::far_m`) beyond it: a general-head (Robin) boundary, the flow
/// `C (h_far - h)` with `C = T w / L` (T the node's transmissivity, w the cell's side, L the distance).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Far {
    pub c: usize,
    pub side: u8,
    pub h_m: f64,
}

/// What falls on a region's ground as liquid water, kg per m2 per second, at a map point (x east, y south).
pub trait RainIn {
    fn water_kg_m2_s(&self, x: f64, y: f64) -> f64;
}

/// A stand-in driver: the same rain everywhere.
#[derive(Clone, Copy, Debug)]
pub struct SteadyRain(pub f64);

impl RainIn for SteadyRain {
    fn water_kg_m2_s(&self, _x: f64, _y: f64) -> f64 {
        self.0
    }
}

/// The weather's rain falling now (`atmos::Atmos::ground_at`, mm of water an hour: 1 mm on a m2 is 1 kg). Read only. Its water is ALSO kept by the
/// weather's own land bucket (`atmos::Surface::soil`, overflowing as its `runoff`): wired this way the water is in two books. `AtmosRunoff` is the
/// one-book hand-over.
pub struct AtmosRain<'a>(pub &'a crate::world::atmos::Atmos);

impl RainIn for AtmosRain<'_> {
    fn water_kg_m2_s(&self, x: f64, y: f64) -> f64 {
        (self.0.ground_at(x, y).rain_mm_h / 3600.0).max(0.0)
    }
}

/// The water the weather's land bucket lets go (`atmos::Surface::runoff`, kg/m2 since the weather's start: rain the bucket could not hold), as a rate
/// between two reads of it: water that has left the weather's book, so handing it to the ground keeps one book. `AtmosRunoff::read` takes a reading,
/// `since` the rate from an earlier one.
#[derive(Clone, Debug)]
pub struct AtmosRunoff {
    pub at_s: f64,
    runoff: Vec<f64>,
    rate: Vec<f64>,
    // the weather's grid, to find a point's cell (as `Atmos::ground_at` does)
    dx: f64,
    ny_spec: usize,
    x0: usize,
    y0: usize,
    nx: usize,
    ny: usize,
}

impl AtmosRunoff {
    /// A reading of the bucket's overflow now (no rate yet: nought everywhere).
    pub fn read(a: &crate::world::atmos::Atmos) -> AtmosRunoff {
        let (nx, ny) = (a.m.grid.nx, a.m.grid.ny);
        // (WIRE v2: when the weather books its bucket's drainage, `Surface::drain` as specified in docs/WORLD-REACT.md, it is added here to the runoff)
        AtmosRunoff { at_s: a.time, runoff: a.s.runoff.clone(), rate: vec![0.0; a.s.runoff.len()], dx: a.spec.dx, ny_spec: a.spec.ny, x0: a.x0, y0: a.y0, nx, ny }
    }
    /// A reading now, its rate the overflow since `before` over the time between.
    pub fn since(a: &crate::world::atmos::Atmos, before: &AtmosRunoff) -> AtmosRunoff {
        let mut r = AtmosRunoff::read(a);
        let dt = r.at_s - before.at_s;
        if dt > 0.0 && before.runoff.len() == r.runoff.len() {
            r.rate = r.runoff.iter().zip(&before.runoff).map(|(n, o)| ((n - o) / dt).max(0.0)).collect();
        }
        r
    }
}

impl AtmosRunoff {
    /// The weather's cell a point is in (the weather's own point-to-cell rule, `atmos::api`: grid_pos, rounded): its index in the weather's surface.
    pub fn cell_of(&self, x: f64, y: f64) -> usize {
        let fx = (x / self.dx - 0.5 + self.x0 as f64).clamp(0.0, self.nx as f64 - 1.0001);
        let fy = ((self.ny_spec as f64 * self.dx - y) / self.dx - 0.5 + self.y0 as f64).clamp(0.0, self.ny as f64 - 1.0001);
        (fy.round() as usize) * self.nx + fx.round() as usize
    }
    /// The weather's cells (the length of its surface's fields).
    pub fn cells(&self) -> usize {
        self.nx * self.ny
    }
}

impl RainIn for AtmosRunoff {
    fn water_kg_m2_s(&self, x: f64, y: f64) -> f64 {
        self.rate.get(self.cell_of(x, y)).copied().unwrap_or(0.0)
    }
}

/// The ground water's books, grams of H2O per chemistry column of the makeup (`SeedCell::column`; `u32::MAX`: cells no column holds).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GroundBook {
    /// Put in the region's pores at the start (the makeup's seed).
    pub seeded_g: BTreeMap<u32, i64>,
    /// Came in across the region's sides from the column's far ground (negative: went out to it).
    pub far_in_g: BTreeMap<u32, i64>,
    /// Came into the column's cells from another column's cells in the region (negative: went to them). Sums to nought over the columns.
    pub lateral_g: BTreeMap<u32, i64>,
    /// Rain that soaked straight into the column's pores.
    pub rain_g: BTreeMap<u32, i64>,
    /// Went to the liquid (springs, seeps, walls, a dug cell's own water) less what soaked in from it.
    pub to_liquid_g: BTreeMap<u32, i64>,
    /// Of `to_liquid_g`: the pore water of dug cells, given to the liquid in the cell.
    pub dug_g: i64,
    /// WIRE v2: of `to_liquid_g`, the fresh pore water boiled in hot rock and given to the liquid's air as steam (`Ground::boil`).
    pub steam_g: BTreeMap<u32, i64>,
    /// WIRE v2: the sea water and brine standing in the pores (not moved; not a column's book): seeded, and given to the liquid (a dug cell's, steam).
    pub static_seeded_g: i64,
    pub static_out_g: i64,
    /// Of `static_out_g`: boiled to steam.
    pub static_steam_g: i64,
    /// Rain that fell on the region (all of it, grams), and of it what the liquid took (the rest is `rain_g`).
    pub rain_fallen_g: i64,
    pub rain_liquid_g: i64,
    /// What has been posted to the makeup's exchange ledger so far (`Ground::sync_draws`).
    pub posted_g: BTreeMap<u32, i64>,
}

impl GroundBook {
    /// The draw on a column's book: what left its pores for the liquid, less what came to it from other columns and from the rain.
    pub fn draw(&self, c: u32) -> i64 {
        let g = |m: &BTreeMap<u32, i64>| m.get(&c).copied().unwrap_or(0);
        g(&self.to_liquid_g) - g(&self.lateral_g) - g(&self.rain_g)
    }
    /// What the books say a column's cells in the region hold: `seeded + far + lateral + rain - to_liquid`.
    pub fn expected(&self, c: u32) -> i64 {
        let g = |m: &BTreeMap<u32, i64>| m.get(&c).copied().unwrap_or(0);
        g(&self.seeded_g) + g(&self.far_in_g) + g(&self.lateral_g) + g(&self.rain_g) - g(&self.to_liquid_g)
    }
    /// Everything the ground gave the liquid (net): the columns' `to_liquid_g` and the standing sea water and brine let out (`static_out_g`).
    pub fn all_to_liquid_g(&self) -> i64 {
        self.to_liquid_g.values().sum::<i64>() + self.static_out_g
    }
    pub fn columns(&self) -> Vec<u32> {
        let mut v: Vec<u32> = self.seeded_g.keys().chain(self.far_in_g.keys()).chain(self.lateral_g.keys()).chain(self.to_liquid_g.keys()).chain(self.rain_g.keys()).copied().collect();
        v.sort_unstable();
        v.dedup();
        v
    }
}

fn add(m: &mut BTreeMap<u32, i64>, c: u32, g: i64) {
    if g != 0 {
        *m.entry(c).or_insert(0) += g;
    }
}

/// What a step did (grams; the solver's work).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Report {
    pub to_liquid_g: i64,
    pub soaked_g: i64,
    pub far_in_g: i64,
    /// WIRE v3: of it, what the columns that gave to the far ground gave (grams, positive).
    pub far_out_g: i64,
    pub rain_ground_g: i64,
    pub rain_liquid_g: i64,
    pub faces: usize,
    pub draining_faces: usize,
    pub sealed_pockets: usize,
    /// WIRE v2: bodies of standing water given an implicit level this step, and steam boiled out of the pores (grams).
    pub implicit_bodies: usize,
    pub steam_g: i64,
    pub cg_iters: usize,
    pub cg_resid: f64,
    pub picard: usize,
    /// WIRE v3: the nodes of the solve (the full cells under the tables, the table cells, the slabs under the floor).
    pub nodes: usize,
    pub ns: u128,
}

/// A face where a store cell meets an open cell: the rock cell, the open cell (region indices) and which face of the rock cell (0 +x, 1 -x, 2 +y, 3 -y,
/// 4 its top, 5 its bottom).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Face {
    rock: u32,
    open: u32,
    side: u8,
}

/// A face that may drain the rock (`Ground::step`): its column, its open cell, the open side's head as it stands (`phi`), the face's low point and its
/// cell's bottom, the rock's conductivity, which face, the sealed air's head over it, and the body of standing water it drains into (WIRE v2: an
/// implicit level's index).
#[derive(Clone, Copy, Debug)]
struct Cand {
    c: usize,
    /// WIRE v3: the node of the solve whose head drains through the face (the rock cell's, or its column's table cell's over the table).
    n: usize,
    open: u32,
    phi: f64,
    low: f64,
    zb: f64,
    kk: f64,
    side: u8,
    ph: f64,
    body: Option<usize>,
    /// WIRE v3: standing water is over the face (it may soak in, in the solve).
    wet: bool,
}

/// WIRE v2: a body with an implicit level: its level's layer at the step's start, its surface's cells at each layer from there up, its level then.
#[derive(Clone, Debug)]
struct Imp {
    k0: usize,
    areas: Vec<usize>,
    l0: f64,
}

impl Imp {
    fn layer_area(&self, n: i64) -> f64 {
        let a = if n < 0 { self.areas.first() } else { self.areas.get(n as usize).or(self.areas.last()) };
        (a.copied().unwrap_or(0) as f64).max(BODY_AREA_MIN)
    }
    /// The surface's area at a level, cells.
    fn area_at(&self, z0: f64, h: f64, lv: f64) -> f64 {
        self.layer_area(((lv - z0) / h).floor() as i64 - self.k0 as i64)
    }
    /// The water's volume over (under: negative) the start's to bring the level to `lv`, m3.
    fn dv(&self, z0: f64, h: f64, lv: f64) -> f64 {
        let (lo, hi, sign) = if lv >= self.l0 { (self.l0, lv, 1.0) } else { (lv, self.l0, -1.0) };
        let k_lo = ((lo - z0) / h).floor() as i64;
        let k_hi = ((hi - z0) / h).floor() as i64;
        let mut v = 0.0;
        for k in k_lo..=k_hi {
            let (zb, zt) = (z0 + k as f64 * h, z0 + (k + 1) as f64 * h);
            let o = (hi.min(zt) - lo.max(zb)).max(0.0);
            if o > 0.0 {
                v += self.layer_area(k - self.k0 as i64) * h * h * o;
            }
        }
        sign * v
    }
}

/// A cave the region holds sealed: its open cells and the air in it (its pressure times its volume, Pa m3: held while it is sealed, Boyle).
#[derive(Clone, Debug)]
pub struct Pocket {
    pub cells: Vec<u32>,
    pub pv: f64,
    /// Its air's pressure at the last step, Pa.
    pub p_pa: f64,
}

/// One water flow between the ground and the liquid in a step, for the chemistry (`react::hook`): the open cell, grams (positive into the liquid), the
/// chemistry column whose water it is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flow {
    pub cell: [usize; 3],
    pub grams: i64,
    pub column: u32,
    /// WIRE v3: what water it is: 0 the column's fresh pore water; 2 sea water and 3 a basin's brine that stood in a dug cell's pores (`column`
    /// u32::MAX: not the column's book), whose chemistry is the sea's or the brine of `pore_col`.
    pub kind: u8,
    pub pore_col: u32,
}

/// The ground water of a liquids' region.
pub struct Ground {
    pub region: Region,
    /// Per cell: grams of H2O its pores hold full (0: no store: open, pore-less, or holding sea water or brine), its hydraulic conductivity, m/s.
    cap: Vec<i32>,
    kc: Vec<f32>,
    /// Per column (x fastest): grams in its pores, the chemistry column.
    g: Vec<i64>,
    mcol: Vec<u32>,
    /// WIRE v3: the far ground at the region's sides (`Far`) and the distance to it, m (the seed's: one cell, v2's held head one cell away).
    pub far: Vec<Far>,
    pub far_m: f64,
    /// WIRE v3: the vertical conductivity of the region's rock as a share of its horizontal (`makeup::aquifer::KV_OVER_KH`, the makeup's own), and the
    /// specific storage of rock under the table (`SPECIFIC_STORAGE_PER_M`).
    pub kv_over_kh: f64,
    pub ss_per_m: f64,
    /// WIRE v3: each region cell's head at the last step's end where it was a node of the solve (NaN: none), and each base slab's: the full cells'
    /// heads are not the table's (vertical flow), and their storage steps from them.
    phi_cell: Vec<f64>,
    phi_base: Vec<Vec<f64>>,
    /// Per column: a head held (a test's boundary, a pumped ring); None: free.
    pub held: Vec<Option<f64>>,
    /// Grams of sea water and brine standing in pores (not moved), in all and per cell.
    pub static_g: i64,
    stat: Vec<i32>,
    /// WIRE v3: what stands in each cell's pores that is not the column's fresh water: 2 sea water, 3 a basin's brine (`SeedCell::pores`).
    stat_kind: Vec<u8>,
    /// WIRE v3: per column, the slabs of the fresh ground water's rock under the region's floor, the top one first (`Makeup::seed_base_layers`; v2's
    /// `seed_base_t` is one slab with no vertical resistance of its own; empty: none).
    base: Vec<Vec<Slab>>,
    /// WIRE v2: cells lava made rock that have been given their pores (`makeup::aquifer::set_lava_pores`).
    made_pored: std::collections::HashSet<usize>,
    /// LIVE CYCLE v6 (off): the pores of a pile of clasts, `(porosity, permeability m2)`, for the hyaloclastite lava made (`rebuild`): a fresh pile of clasts
    /// is porous and the sea goes through it. None: `makeup::aquifer::set_lava_pores` (a lab core's, Valgardur Table 5: 0.34, 10^-12.9 m2).
    pub pile_pores: Option<(f64, f64)>,
    pub book: GroundBook,
    faces: Vec<Face>,
    dirty: bool,
    /// The liquids' made-rock count when the faces were last read (lava that set closes cells).
    seen_made: usize,
    pocket_of: HashMap<u32, u32>,
    pub pockets: Vec<Pocket>,
    /// Gas let out of pockets a dig opened to the air (Pa m3).
    pub vented_pv: f64,
    rain_carry: Vec<f64>,
    /// The ground water's temperature as it comes out, K (judgment: the air's; no heat in the ground water).
    pub t_k: f64,
    pub time_s: f64,
    /// Flows to and from the liquid since the chemistry last took them (`take_flows`).
    flows: Vec<Flow>,
    /// WIRE v3: pore water boiled since the last `take_boiled`.
    boiled: Vec<Flow>,
    pub last: Report,
    /// LIVE CYCLE v3: the sea's salt carried by the columns' fresh-store water (`salt`, mg per column, the sea's solutes as one, as the liquid
    /// carries them: `Liquids::salt`): what soaks in from the liquid brings its cell's salt, what goes out (to the liquid, to the far ground,
    /// to another column) takes its column's share by grams (`salt_with`), rain and the far ground's water come in fresh (judgment: the far
    /// ground's is the column's seed, the world's fresh ground water), what boils stays in the rock (`salt_boiled_mg`). A column is one
    /// well-mixed store (Dupuit-Forchheimer: no interface within it; judgment). Off: as before (the liquid books the salt it lets soak in as
    /// out).
    pub salt_on: bool,
    pub salt: Vec<i64>,
    pub salt_from_liquid_mg: i64,
    pub salt_to_liquid_mg: i64,
    pub salt_far_mg: i64,
    pub salt_boiled_mg: i64,
    /// LIVE CYCLE v4: each column's water is a fresh lens over the sea's water (`lens_layers`: a sharp interface at Ghyben-Herzberg's depth, `LENS_ALPHA`
    /// times the table's height over the sea under the sea's level), the sea's water under it at the sea's own salt (this, mg per g) and the
    /// rest of the column's salt in the lens. What leaves a column at a height takes the salt of the layer it leaves from (`salt_at`): springs,
    /// seeps and the flow between columns from the lens first (the table's top), a cell's boiling or digging from its own height. None: one
    /// well-mixed store (as before).
    pub lens: Option<f64>,
}

impl Ground {
    /// The region's ground water from the makeup's seed (`Makeup::seed_water` over the same region): a cell is a store where the liquids hold rock and
    /// the seed has pores that are dry or hold fresh ground water.
    pub fn seed(l: &Liquids, seed: &[SeedCell]) -> Ground {
        let region = l.region;
        let [nx, ny, nz] = region.n;
        assert_eq!(seed.len(), nx * ny * nz, "the seed is the region's");
        let n = nx * ny * nz;
        let mut cap = vec![0i32; n];
        let mut kc = vec![0f32; n];
        let mut g = vec![0i64; nx * ny];
        let mut mcol = vec![u32::MAX; nx * ny];
        let mut book = GroundBook::default();
        let mut static_g = 0i64;
        let mut stat = vec![0i32; n];
        let mut stat_kind = vec![0u8; n];
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let idx = (k * ny + j) * nx + i;
                    let s = &seed[idx];
                    let c = j * nx + i;
                    if mcol[c] == u32::MAX && s.column != u32::MAX {
                        mcol[c] = s.column;
                    }
                    if l.solid[idx] == 0 || !(s.cap_h2o_kg > 0.0) {
                        continue;
                    }
                    let grams = (s.h2o_kg * 1000.0).round() as i64;
                    if s.pores >= 2 {
                        let gs = grams.clamp(0, i64::from(i32::MAX));
                        static_g += gs;
                        stat[idx] = gs as i32;
                        stat_kind[idx] = s.pores;
                        continue;
                    }
                    cap[idx] = (s.cap_h2o_kg * 1000.0).round().min(f64::from(i32::MAX)) as i32;
                    kc[idx] = s.conductivity_m_s;
                    g[c] += grams.min(i64::from(cap[idx]));
                }
            }
        }
        for c in 0..nx * ny {
            add(&mut book.seeded_g, mcol[c], g[c]);
        }
        book.static_seeded_g = static_g;
        let mut gr = Ground {
            region,
            cap,
            kc,
            g,
            mcol,
            far: Vec::new(),
            far_m: region.h,
            kv_over_kh: crate::world::makeup::aquifer::KV_OVER_KH,
            ss_per_m: SPECIFIC_STORAGE_PER_M,
            phi_cell: vec![f64::NAN; n],
            phi_base: vec![Vec::new(); nx * ny],
            held: vec![None; nx * ny],
            static_g,
            stat,
            stat_kind,
            base: vec![Vec::new(); nx * ny],
            made_pored: std::collections::HashSet::new(),
            pile_pores: None,
            book,
            faces: Vec::new(),
            dirty: true,
            seen_made: l.made.len(),
            pocket_of: HashMap::new(),
            pockets: Vec::new(),
            vented_pv: 0.0,
            rain_carry: vec![0.0; nx * ny],
            t_k: l.amb.t_k,
            time_s: 0.0,
            flows: Vec::new(),
            boiled: Vec::new(),
            last: Report::default(),
            salt_on: false,
            salt: vec![0; nx * ny],
            salt_from_liquid_mg: 0,
            salt_to_liquid_mg: 0,
            salt_far_mg: 0,
            salt_boiled_mg: 0,
            lens: None,
        };
        // the far ground beyond the sides holds each side column's own table at the start (the world's solved table), one cell away (v2's boundary:
        // `set_far` moves it)
        let mut far = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                let Some(hd) = gr.head(c) else { continue };
                for (side, on) in [(0u8, i + 1 == nx), (1, i == 0), (2, j + 1 == ny), (3, j == 0)] {
                    if on {
                        far.push(Far { c, side, h_m: hd });
                    }
                }
            }
        }
        gr.far = far;
        gr
    }

    /// WIRE v2: the transmissivity under the region's floor of each column (`Makeup::seed_base_t`, m2/s): the far ground and the columns trade
    /// through it as well as through the region's own cells (it is always full: it lies under the table). WIRE v3: one slab with no vertical resistance
    /// of its own (v2's base; `set_base` gives the layered one).
    pub fn set_base_t(&mut self, t: &[f64]) {
        assert_eq!(t.len(), self.base.len(), "one value a column");
        self.base = t.iter().map(|&x| if x.is_finite() && x > 0.0 { vec![Slab { th_m: 0.0, t_m2_s: x, rv_s: 0.0 }] } else { Vec::new() }).collect();
        self.phi_base = vec![Vec::new(); self.base.len()];
    }

    /// WIRE v3: THE LAYERED ROCK UNDER THE REGION (`Makeup::seed_base_layers`): each column's slabs, the top one first, each with its own head in the
    /// solve, joined to the slab over it and to the region's lowest cell by their resistance to vertical flow.
    pub fn set_base(&mut self, slabs: &[Vec<Slab>]) {
        assert_eq!(slabs.len(), self.base.len(), "one list a column");
        self.base = slabs.iter().map(|v| v.iter().copied().filter(|s| s.t_m2_s.is_finite() && s.t_m2_s >= 0.0 && s.rv_s.is_finite() && s.rv_s >= 0.0).collect()).collect();
        self.phi_base = vec![Vec::new(); self.base.len()];
    }

    /// WIRE v3: the far ground at the region's sides (`Makeup::seed_far_heads`: the realm's sub-cell table at `far_m` beyond each side) and its
    /// distance, m.
    pub fn set_far(&mut self, far: &[Far], far_m: f64) {
        assert!(far_m > 0.0, "the far boundary lies beyond the side");
        self.far = far.to_vec();
        self.far_m = far_m;
    }

    /// WIRE v3: the head of a region cell at the last step's end (its column's table where it was not solved on its own: over the table, or before
    /// any step).
    pub fn cell_head(&self, i: usize, j: usize, k: usize) -> Option<f64> {
        let [nx, ny, _] = self.region.n;
        let x = (k * ny + j) * nx + i;
        let p = self.phi_cell.get(x).copied().unwrap_or(f64::NAN);
        if p.is_finite() { Some(p) } else { self.head(j * nx + i) }
    }

    /// WIRE v3: the heads of a column's base slabs at the last step's end (the top one first).
    pub fn base_heads(&self, c: usize) -> &[f64] {
        &self.phi_base[c]
    }

    /// Grams of sea water or brine standing in a cell's pores.
    pub fn cell_static(&self, i: usize, j: usize, k: usize) -> i64 {
        let [nx, ny, _] = self.region.n;
        i64::from(self.stat[(k * ny + j) * nx + i])
    }

    fn col_cells(&self, c: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        let [nx, ny, nz] = self.region.n;
        (0..nz).map(move |k| (k, (k * ny + c / nx) * nx + c % nx))
    }

    /// The pores' total in a column, grams.
    pub fn capacity(&self, c: usize) -> i64 {
        self.col_cells(c).map(|(_, x)| i64::from(self.cap[x])).sum()
    }

    /// Grams of pore water in a column.
    pub fn grams(&self, c: usize) -> i64 {
        self.g[c]
    }

    /// The column's chemistry column.
    pub fn column_of(&self, c: usize) -> u32 {
        self.mcol[c]
    }

    /// Every column's pore water, grams.
    pub fn total_g(&self) -> i64 {
        self.g.iter().sum()
    }

    /// The pore water of the region's cells of each chemistry column, grams.
    pub fn store_by_column(&self) -> BTreeMap<u32, i64> {
        let mut m = BTreeMap::new();
        for (c, &g) in self.g.iter().enumerate() {
            *m.entry(self.mcol[c]).or_insert(0) += g;
        }
        m
    }

    /// The column's table, m over the sea: its water filling its pores from the bottom up (None where it has no pores).
    pub fn head(&self, c: usize) -> Option<f64> {
        let h = self.region.h;
        let mut left = self.g[c];
        let mut last = None;
        for (k, x) in self.col_cells(c) {
            let cp = i64::from(self.cap[x]);
            if cp <= 0 {
                continue;
            }
            let z = self.region.z0 + k as f64 * h;
            if left <= 0 {
                return Some(last.unwrap_or(z));
            }
            if left < cp {
                return Some(z + h * left as f64 / cp as f64);
            }
            left -= cp;
            last = Some(z + h);
        }
        last.map(|z: f64| z + if left > 0 { left as f64 / (self.region.h * self.region.h * 1000.0 * 1000.0) } else { 0.0 })
    }

    /// LIVE CYCLE v4 (`lens`): a column's two waters: (the lens's grams, its salt mg, the sea water's grams under it, its salt mg, the interface's
    /// height m). Ghyben-Herzberg (groundwater-B-hawaii.md 1): "the thickness of freshwater below sea level is 40 times the height of the
    /// freshwater head above sea level" (`LENS_ALPHA`); the interface at -40 h under a table h over the sea (the sea's level at 0), the grams
    /// under it the pores' to that height (`grams_at_head`). The sea's water holds the sea's salt as far as the column has it; the lens the
    /// rest. A table at or under the sea's level holds no lens (all one water, its salt shared by grams).
    pub fn lens_layers(&self, c: usize) -> (i64, i64, i64, i64, f64) {
        let (g, mg) = (self.g[c], self.salt[c]);
        let (Some(sea_mg_g), Some(hd)) = (self.lens, self.head(c)) else { return (0, 0, g, mg, f64::INFINITY) };
        if hd <= 0.0 || g <= 0 {
            return (0, 0, g, mg, f64::INFINITY);
        }
        let zi = -LENS_ALPHA * hd;
        let gs = self.grams_at_head(c, zi).clamp(0, g);
        let ms = ((gs as f64 * sea_mg_g).floor() as i64).min(mg);
        (g - gs, mg - ms, gs, ms, zi)
    }

    /// LIVE CYCLE v4, tests: set a column's water and salt (outside the books: a test's own state).
    #[cfg(test)]
    pub(crate) fn set_column(&mut self, c: usize, g: i64, mg: i64) {
        self.g[c] = g;
        self.salt[c] = mg;
    }

    /// LIVE CYCLE v4: the salt `g` grams leaving column `c` at height `z` take (`lens`): from the layer at that height first, the rest from the other;
    /// without the lens, the column's share by grams (`salt_with`, as before).
    pub fn salt_at(&self, c: usize, g: i64, z: f64) -> i64 {
        if self.lens.is_none() {
            return super::salt_with(self.salt[c], self.g[c], g);
        }
        let (fg, fm, sg, sm, zi) = self.lens_layers(c);
        let (first, second) = if z >= zi { ((fg, fm), (sg, sm)) } else { ((sg, sm), (fg, fm)) };
        let a = g.min(first.0);
        let mut mg = super::salt_with(first.1, first.0, a);
        if g > a {
            mg += super::salt_with(second.1, second.0, (g - a).min(second.0));
        }
        mg.min(self.salt[c])
    }

    /// The grams a column holds with its table at `hd` (its pores filled from the bottom up to that height).
    pub fn grams_at_head(&self, c: usize, hd: f64) -> i64 {
        let h = self.region.h;
        let mut g = 0i64;
        for (k, x) in self.col_cells(c) {
            let cp = i64::from(self.cap[x]);
            if cp <= 0 {
                continue;
            }
            let z = self.region.z0 + k as f64 * h;
            let f = ((hd - z) / h).clamp(0.0, 1.0);
            g += (cp as f64 * f).round() as i64;
        }
        g
    }

    /// The grams of water a cell's pores hold full (0: no pores, or not rock).
    pub fn cell_capacity(&self, i: usize, j: usize, k: usize) -> i64 {
        let nx = self.region.n[0];
        let c = j * nx + i;
        self.col_cells(c).find(|&(kk, _)| kk == k).map(|(_, x)| i64::from(self.cap[x])).unwrap_or(0)
    }

    /// The grams a cell holds by its column's fill (full below the table, the share under it in the cell it crosses).
    pub fn cell_grams(&self, i: usize, j: usize, k: usize) -> i64 {
        let [nx, ny, _] = self.region.n;
        let c = j * nx + i;
        let mut left = self.g[c];
        for (kk, x) in self.col_cells(c) {
            let cp = i64::from(self.cap[x]);
            if cp <= 0 {
                continue;
            }
            let here = left.clamp(0, cp);
            if kk == k {
                return here;
            }
            left -= cp;
        }
        let _ = ny;
        0
    }

    /// The specific yield at the table (the pores' share of the cell it stands in, or of the next store cell over it where it stands on a cell's top).
    fn sy(&self, c: usize, hd: f64) -> f64 {
        let h = self.region.h;
        let full = h * h * h * 1.0e6;
        let mut best = None;
        for (k, x) in self.col_cells(c) {
            if self.cap[x] <= 0 {
                continue;
            }
            let z = self.region.z0 + k as f64 * h;
            best = Some(f64::from(self.cap[x]) / full);
            if hd < z + h {
                break;
            }
        }
        best.unwrap_or(0.0).max(SY_MIN)
    }

    /// WIRE v3: the cell a column's table stands in (its TABLE CELL: the store cell the column's water, filling its pores from the bottom up, ends in; the
    /// full cell under it where the water ends exactly at a cell's top; the top store cell where the column is full). None: no pores.
    fn table_cell(&self, c: usize) -> Option<usize> {
        let mut left = self.g[c];
        let mut prev = None;
        for (k, x) in self.col_cells(c) {
            let cp = i64::from(self.cap[x]);
            if cp <= 0 {
                continue;
            }
            if left <= 0 {
                return Some(prev.unwrap_or(k));
            }
            if left < cp {
                return Some(k);
            }
            left -= cp;
            prev = Some(k);
        }
        prev
    }

    /// Read the faces where store cells meet open cells, and the sealed pockets, from the liquids' rock (after a dig, or lava setting).
    fn rebuild(&mut self, l: &Liquids) {
        let [nx, ny, nz] = self.region.n;
        let n = nx * ny * nz;
        // cells lava closed: no pores (lava rock: judgment, `Liquids::rock_comp`'s porosity nought)
        for x in 0..n {
            if l.solid[x] == 0 && self.cap[x] > 0 {
                // a cell opened behind the ground's back (`Liquids::dig` without `Ground::dig`): its water stays in its column's book
                self.cap[x] = 0;
                self.kc[x] = 0.0;
            }
        }
        // WIRE v2: rock lava made has the pores of a fresh lava of its kind (`makeup::aquifer::set_lava_pores`), dry at first: water standing over it
        // soaks in, the column's water rises into it
        let mut made: Vec<(usize, super::Set)> = l.made.iter().map(|(&x, &s)| (x, s)).collect();
        made.sort_unstable_by_key(|m| m.0);
        let vol = self.region.h.powi(3);
        for (x, set) in made {
            if x >= n || l.solid[x] == 0 || self.cap[x] > 0 || !self.made_pored.insert(x) {
                continue;
            }
            let (phi, log_k) = match (set, self.pile_pores) {
                (super::Set::Hyaloclastite, Some((p, k_m2))) => (p, k_m2.log10()),
                _ => crate::world::makeup::aquifer::set_lava_pores(set),
            };
            self.cap[x] = (phi * vol * l.amb.water_density * 1000.0).round().min(f64::from(i32::MAX)) as i32;
            self.kc[x] = (10f64.powf(log_k) * l.amb.water_density * l.amb.g / 1.0e-3) as f32;
        }
        self.faces.clear();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let x = (k * ny + j) * nx + i;
                    if self.cap[x] <= 0 || l.solid[x] == 0 {
                        continue;
                    }
                    let nb: [(i64, i64, i64, u8); 6] = [(1, 0, 0, 0), (-1, 0, 0, 1), (0, 1, 0, 2), (0, -1, 0, 3), (0, 0, 1, 4), (0, 0, -1, 5)];
                    for (di, dj, dk, side) in nb {
                        let (a, b, c) = (i as i64 + di, j as i64 + dj, k as i64 + dk);
                        if a < 0 || b < 0 || c < 0 || a >= nx as i64 || b >= ny as i64 || c >= nz as i64 {
                            continue;
                        }
                        let o = ((c as usize * ny + b as usize) * nx) + a as usize;
                        if l.solid[o] == 0 {
                            self.faces.push(Face { rock: x as u32, open: o as u32, side });
                        }
                    }
                }
            }
        }
        // pockets: open cells with no open path to the region's top or sides
        let mut vented = vec![false; n];
        let mut stack: Vec<usize> = Vec::new();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let x = (k * ny + j) * nx + i;
                    if l.solid[x] == 0 && (k + 1 == nz || i == 0 || j == 0 || i + 1 == nx || j + 1 == ny) {
                        vented[x] = true;
                        stack.push(x);
                    }
                }
            }
        }
        let nbr = |x: usize| -> [Option<usize>; 6] {
            let (i, j, k) = (x % nx, (x / nx) % ny, x / (nx * ny));
            [
                (i + 1 < nx).then(|| x + 1),
                (i > 0).then(|| x - 1),
                (j + 1 < ny).then(|| x + nx),
                (j > 0).then(|| x - nx),
                (k + 1 < nz).then(|| x + nx * ny),
                (k > 0).then(|| x - nx * ny),
            ]
        };
        while let Some(x) = stack.pop() {
            for y in nbr(x).into_iter().flatten() {
                if !vented[y] && l.solid[y] == 0 {
                    vented[y] = true;
                    stack.push(y);
                }
            }
        }
        let old = std::mem::take(&mut self.pockets);
        let mut label: HashMap<u32, u32> = HashMap::new();
        let mut pockets: Vec<Pocket> = Vec::new();
        for x in 0..n {
            if l.solid[x] != 0 || vented[x] || label.contains_key(&(x as u32)) {
                continue;
            }
            let id = pockets.len() as u32;
            let mut cells = vec![x as u32];
            label.insert(x as u32, id);
            let mut st = vec![x];
            while let Some(a) = st.pop() {
                for y in nbr(a).into_iter().flatten() {
                    if l.solid[y] == 0 && !vented[y] && !label.contains_key(&(y as u32)) {
                        label.insert(y as u32, id);
                        cells.push(y as u32);
                        st.push(y);
                    }
                }
            }
            cells.sort_unstable();
            pockets.push(Pocket { cells, pv: f64::NAN, p_pa: l.amb.p_pa });
        }
        // the air of the old pockets: each goes with its first cell (to the pocket now holding it, or out, if that cell is vented now)
        for p in &old {
            let Some(&first) = p.cells.first() else { continue };
            match label.get(&first) {
                Some(&nid) => {
                    let q = &mut pockets[nid as usize];
                    q.pv = if q.pv.is_nan() { p.pv } else { q.pv + p.pv };
                }
                None => self.vented_pv += p.pv,
            }
        }
        // a pocket new to the books holds the air's pressure over the room its water leaves
        let vol = self.region.h.powi(3);
        let rho = l.amb.water_density;
        for p in pockets.iter_mut().filter(|p| p.pv.is_nan()) {
            let w: i64 = p.cells.iter().map(|&x| l.grams(x as usize % nx, (x as usize / nx) % ny, x as usize / (nx * ny)).0).sum();
            let vg = (p.cells.len() as f64 * vol - w as f64 / (1000.0 * rho)).max(1.0e-6 * vol);
            p.pv = l.amb.p_pa * vg;
        }
        self.pocket_of = label;
        self.pockets = pockets;
        self.dirty = false;
        self.seen_made = l.made.len();
    }

    /// The pocket's air's pressure over the outside air's as a head of water, m (0 for an open cell that is vented).
    fn pocket_head(&self, open: u32, l: &Liquids) -> f64 {
        match self.pocket_of.get(&open) {
            Some(&p) => (self.pockets[p as usize].p_pa - l.amb.p_pa) / (l.amb.water_density * l.amb.g),
            None => 0.0,
        }
    }

    /// The head of the water standing in each open cell of a face that holds water (m over the sea): the water's own level where it stands in the cell
    /// (its bottom and its fill), or the level its whole body (the water connected to it, 6 ways) would stand at if it were still, filling its cells from
    /// the bottom up, whichever is higher. A body's hydrostatic level holds a cave's water at the head of the shaft's surface whatever the liquid's
    /// sloshing does to the pressing of a cell (`Liquids::water_head`); a stream down a slope stands at its own level, cell by cell.
    fn levels(&self, l: &Liquids) -> (HashMap<u32, f64>, HashMap<u32, usize>, Vec<(f64, Vec<u32>)>) {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let rho = l.amb.water_density;
        let mut out: HashMap<u32, f64> = HashMap::new();
        let mut body_of: HashMap<u32, f64> = HashMap::new();
        // WIRE v2: each body's index, its still level and its cells (in the order the faces first meet them: the faces' order, fixed)
        let mut body_ix: HashMap<u32, usize> = HashMap::new();
        let mut bodies: Vec<(f64, Vec<u32>)> = Vec::new();
        let cell_ijk = |x: usize| (x % nx, (x / nx) % ny, x / (nx * ny));
        for f in &self.faces {
            let o = f.open;
            if out.contains_key(&o) {
                continue;
            }
            let (oi, oj, ok) = cell_ijk(o as usize);
            if l.grams(oi, oj, ok).0 <= 0 {
                continue;
            }
            if !body_of.contains_key(&o) {
                // the body: its cells by layer, its water's volume
                let mut seen = vec![o];
                let mut st = vec![o as usize];
                let mut set: std::collections::HashSet<u32> = std::collections::HashSet::from([o]);
                while let Some(x) = st.pop() {
                    let (i, j, k) = cell_ijk(x);
                    let nb = [
                        (i + 1 < nx).then(|| x + 1),
                        (i > 0).then(|| x - 1),
                        (j + 1 < ny).then(|| x + nx),
                        (j > 0).then(|| x - nx),
                        (k + 1 < nz).then(|| x + nx * ny),
                        (k > 0).then(|| x - nx * ny),
                    ];
                    for y in nb.into_iter().flatten() {
                        let (a, b, c) = cell_ijk(y);
                        if !set.contains(&(y as u32)) && l.solid[y] == 0 && l.grams(a, b, c).0 > 0 {
                            set.insert(y as u32);
                            seen.push(y as u32);
                            st.push(y);
                        }
                    }
                }
                let mut per_k = vec![0usize; nz];
                let mut vol = 0.0;
                for &x in &seen {
                    let (i, j, k) = cell_ijk(x as usize);
                    per_k[k] += 1;
                    vol += l.grams(i, j, k).0 as f64 / (1000.0 * rho);
                }
                let mut lv = self.region.z0;
                for (k, &n) in per_k.iter().enumerate() {
                    if n == 0 {
                        continue;
                    }
                    let cap = n as f64 * h * h * h;
                    lv = self.region.z0 + k as f64 * h + h * (vol / cap).min(1.0);
                    vol -= cap;
                    if vol <= 0.0 {
                        break;
                    }
                }
                // WIRE v2: the water's own surface where a column of it stands on rock or on full water (the shaft's water over a cave whose air the
                // liquid keeps under it): the walls under it bear that head, whatever filling the body from the bottom would make of its volume
                for &x in &seen {
                    let (i, j, k) = cell_ijk(x as usize);
                    let below_full = k == 0 || {
                        let y = x as usize - nx * ny;
                        l.solid[y] != 0 || l.fills(i, j, k - 1).0 >= 0.99
                    };
                    if below_full {
                        let (fw, fl, ff) = l.fills(i, j, k);
                        lv = lv.max(self.region.z0 + k as f64 * h + h * (fw + fl + ff).min(1.0));
                    }
                }
                let b = bodies.len();
                for &x in &seen {
                    body_of.insert(x, lv);
                    body_ix.insert(x, b);
                }
                let mut cells = seen;
                cells.sort_unstable();
                bodies.push((lv, cells));
            }
            let (_, fw_own, _) = l.fills(oi, oj, ok);
            let _ = fw_own;
            let (fw, fl, ff) = l.fills(oi, oj, ok);
            let own = self.region.z0 + ok as f64 * h + h * (fw + fl + ff).min(1.0);
            out.insert(o, own.max(body_of[&o]));
        }
        (out, body_ix, bodies)
    }

    /// WIRE v2: the cells a body's surface would cover at each layer from its level's layer up to `k_hi` (open cells over it and beside them in the layer,
    /// 4 ways), for its implicit level; None where it spreads past `BODY_AREA_CAP` (its water runs off: it is not given one).
    fn body_areas(&self, l: &Liquids, level: f64, cells: &[u32], k_hi: usize) -> Option<(usize, Vec<usize>)> {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let k0 = (((level - self.region.z0) / h).floor().max(0.0) as usize).min(nz - 1);
        let open = |x: usize| l.solid[x] == 0;
        let mut layer: Vec<usize> = Vec::new();
        let mut seen: std::collections::HashSet<usize> = std::collections::HashSet::new();
        for &c in cells {
            let x = c as usize;
            let k = x / (nx * ny);
            if k == k0 {
                layer.push(x);
            } else if k + 1 == k0 && open(x + nx * ny) {
                layer.push(x + nx * ny);
            }
        }
        let mut areas = Vec::new();
        for k in k0..=k_hi.min(nz - 1) {
            if k > k0 {
                layer = layer.iter().filter_map(|&x| (x + nx * ny < nx * ny * nz && open(x + nx * ny)).then_some(x + nx * ny)).collect();
            }
            // spread in the layer
            let mut st: Vec<usize> = Vec::new();
            for &x in &layer {
                if seen.insert(x) {
                    st.push(x);
                }
            }
            let mut here: Vec<usize> = st.clone();
            while let Some(x) = st.pop() {
                let (i, j) = (x % nx, (x / nx) % ny);
                let nb = [(i + 1 < nx).then(|| x + 1), (i > 0).then(|| x - 1), (j + 1 < ny).then(|| x + nx), (j > 0).then(|| x - nx)];
                for y in nb.into_iter().flatten() {
                    if open(y) && seen.insert(y) {
                        st.push(y);
                        here.push(y);
                    }
                }
                if here.len() > BODY_AREA_CAP {
                    return None;
                }
            }
            here.sort_unstable();
            areas.push(here.len());
            layer = here;
            if layer.is_empty() {
                break;
            }
        }
        Some((k0, areas))
    }

    /// Dig a cell of the region open through the ground's books: the liquids open it (`Liquids::dig`), its pore water (its share of its column's fill)
    /// goes into the liquid in the cell, booked to the liquid. Returns the grams released (None: the cell was open already).
    pub fn dig(&mut self, l: &mut Liquids, i: usize, j: usize, k: usize) -> Option<i64> {
        l.dig(i, j, k)?;
        let [nx, ny, _] = self.region.n;
        let x = (k * ny + j) * nx + i;
        let c = j * nx + i;
        let held = self.cell_grams(i, j, k);
        self.cap[x] = 0;
        self.kc[x] = 0.0;
        let mg = if self.salt_on { self.salt_at(c, held, self.region.z0 + (k as f64 + 0.5) * self.region.h) } else { 0 };
        self.g[c] -= held;
        let put = if self.salt_on { l.give_cell_salt(i, j, k, held, self.t_k, mg) } else { l.give_cell(i, j, k, held, self.t_k, false) };
        if self.salt_on && put > 0 {
            self.salt[c] -= mg;
            self.salt_to_liquid_mg += mg;
        }
        debug_assert_eq!(put, held);
        let mc = self.mcol[c];
        add(&mut self.book.to_liquid_g, mc, put);
        self.book.dug_g += put;
        // pore water the cell held over what the liquid could take (never: a cell's pores are less than its volume) stays in the column
        self.g[c] += held - put;
        if put > 0 {
            self.flows.push(Flow { cell: [i, j, k], grams: put, column: mc, kind: 0, pore_col: mc });
        }
        // WIRE v2: the sea water or brine standing in its pores goes into the cell too (booked as the standing water's, its chemistry not the column's)
        let st = i64::from(self.stat[x]);
        let mut put_s = 0;
        if st > 0 {
            put_s = l.give_cell(i, j, k, st, self.t_k, false);
            self.stat[x] -= put_s as i32;
            self.static_g -= put_s;
            self.book.static_out_g += put_s;
            if put_s > 0 {
                self.flows.push(Flow { cell: [i, j, k], grams: put_s, column: u32::MAX, kind: self.stat_kind[x], pore_col: mc });
            }
        }
        self.dirty = true;
        Some(put + put_s)
    }

    /// The flows between the ground and the liquid since the last call (the chemistry books them with the ground water's own chemistry).
    pub fn take_flows(&mut self) -> Vec<Flow> {
        std::mem::take(&mut self.flows)
    }

    /// LIVE CYCLE v3: the columns' salt now against its book (`salt_on`): (now, from the liquid - to it - to the far ground - boiled), mg.
    pub fn salt_books(&self) -> (i64, i64) {
        (self.salt.iter().sum(), self.salt_from_liquid_mg - self.salt_to_liquid_mg - self.salt_far_mg - self.salt_boiled_mg)
    }

    /// LIVE CYCLE v3: a column's grams of fresh-store water and its salt, mg (`salt_on`).
    pub fn column_salt(&self, c: usize) -> (i64, i64) {
        (self.g[c], self.salt[c])
    }

    /// Post the books' draw on each chemistry column to the makeup's exchange ledger (`Makeup::draw_ground`): what has not been posted yet.
    pub fn sync_draws(&mut self, mk: &Makeup) {
        for c in self.book.columns() {
            if c == u32::MAX {
                continue;
            }
            let want = self.book.draw(c);
            let had = self.book.posted_g.get(&c).copied().unwrap_or(0);
            if want != had {
                mk.draw_ground(c, want - had);
                self.book.posted_g.insert(c, want);
            }
        }
    }

    /// Step the ground water `dt` seconds against the liquids, with rain from `rain` (None: none falls). See the module's doc.
    pub fn step(&mut self, l: &mut Liquids, dt: f64, rain: Option<&dyn RainIn>) -> Report {
        let t0 = std::time::Instant::now();
        if self.dirty || l.made.len() != self.seen_made {
            self.rebuild(l);
        }
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let nc = nx * ny;
        let rho = l.amb.water_density;
        let gpm3 = rho * 1000.0; // grams in a m3 of water
        let area = h * h;
        let mut rep = Report { faces: self.faces.len(), sealed_pockets: self.pockets.len(), ..Report::default() };
        // the pockets' air: pressed by the water in them (Boyle)
        let vol = h * h * h;
        for p in self.pockets.iter_mut() {
            let w: i64 = p.cells.iter().map(|&x| l.grams(x as usize % nx, (x as usize / nx) % ny, x as usize / (nx * ny)).0).sum();
            let vg = (p.cells.len() as f64 * vol - w as f64 / gpm3).max(1.0e-6 * vol);
            p.p_pa = p.pv / vg;
        }
        // the tables, the storage, the pores' room
        let heads: Vec<Option<f64>> = (0..nc).map(|c| self.head(c)).collect();
        let capsum: Vec<i64> = (0..nc).map(|c| self.capacity(c)).collect();
        let mut room: Vec<i64> = (0..nc).map(|c| (capsum[c] - self.g[c]).max(0)).collect();
        // explicit sources (grams into each column's pores this step), the liquid's water each open cell still has to give
        let mut src = vec![0i64; nc];
        let mut avail: HashMap<u32, i64> = HashMap::new();
        // rain on each column's ground
        let mut rain_liquid: Vec<(usize, usize, usize, i64)> = Vec::new();
        if let Some(rn) = rain {
            for j in 0..ny {
                for i in 0..nx {
                    let c = j * nx + i;
                    let (x, y) = (self.region.x0 + (i as f64 + 0.5) * h, self.region.y0 + (j as f64 + 0.5) * h);
                    let r = rn.water_kg_m2_s(x, y).max(0.0) * area * dt * 1000.0 + self.rain_carry[c];
                    let g = r.floor() as i64;
                    self.rain_carry[c] = r - g as f64;
                    if g <= 0 {
                        continue;
                    }
                    self.book.rain_fallen_g += g;
                    // the column's ground: the top rock cell under an open cell (from the region's top down)
                    let mut top_open = None;
                    let mut skin = None;
                    for k in (0..nz).rev() {
                        let x = (k * ny + j) * nx + i;
                        if l.solid[x] == 0 {
                            top_open = Some(k);
                        } else {
                            skin = Some((k, x));
                            break;
                        }
                    }
                    let to_ground = match (top_open, skin) {
                        (Some(ko), Some((_, xs))) if l.grams(i, j, ko).0 == 0 && self.cap[xs] > 0 => {
                            // unit gradient through the skin cell, the room in the column's pores
                            let f = (f64::from(self.kc[xs]) * area * dt * gpm3).floor() as i64;
                            g.min(f).min(room[c])
                        }
                        (None, Some(_)) => g.min(room[c]),
                        _ => 0,
                    };
                    if to_ground > 0 {
                        room[c] -= to_ground;
                        src[c] += to_ground;
                        add(&mut self.book.rain_g, self.mcol[c], to_ground);
                        rep.rain_ground_g += to_ground;
                    }
                    let rest = g - to_ground;
                    if rest > 0 {
                        // onto the liquid at the column's surface (its water's top cell, or the open cell over the ground)
                        let ko = top_open.map(|k0| {
                            let mut k = k0;
                            while k + 1 < nz && l.grams(i, j, k + 1).0 > 0 {
                                k += 1;
                            }
                            k
                        });
                        match ko {
                            Some(k) => rain_liquid.push((i, j, k, rest)),
                            None => {
                                // no open cell over the column (the region's top is rock): the pores take it pressed (judgment, never on a region
                                // that holds its ground)
                                src[c] += rest;
                                add(&mut self.book.rain_g, self.mcol[c], rest);
                                rep.rain_ground_g += rest;
                            }
                        }
                    }
                }
            }
        }
        // WIRE v3: THE NODES OF THE SOLVE. Each column's table (`head`, from its grams) stands in one cell, its TABLE CELL (`table_cell`), the only one
        // that stores water by its table moving (the specific yield); the store cells under it are full and each has a head of its own, so water flows
        // up and down inside the rock (vertical conductance from the rock's own anisotropy, `kv_over_kh`) and an opening drains the cells beside it first
        // (partial penetration). The slabs of the rock under the region's floor (`base`) are full nodes too. Cells over the table are dry (no suction:
        // judgment). A column is a chain of nodes from its deepest slab up to its table cell; every node's grams are the column's (its store is one
        // number, the table read from it), so the books are v2's.
        let lpath = FACE_L * h;
        let kt: Vec<Option<usize>> = (0..nc).map(|c| self.table_cell(c)).collect();
        let ncell = nx * ny * nz;
        let mut node_cell: Vec<u32> = vec![u32::MAX; ncell];
        let mut ncol: Vec<u32> = Vec::new();
        // >= 0: the region's layer k; < 0: base slab -(s + 1)
        let mut nwhat: Vec<i32> = Vec::new();
        let mut col_start = vec![0usize; nc + 1];
        let mut vlink: Vec<f64> = Vec::new();
        let mut stor: Vec<f64> = Vec::new();
        let mut h0: Vec<f64> = Vec::new();
        let kv = |x: usize| f64::from(self.kc[x]) * self.kv_over_kh;
        for c in 0..nc {
            col_start[c] = ncol.len();
            let hc = heads[c];
            let slabs = &self.base[c];
            // the slabs, the deepest first
            let mut prev_r: Option<f64> = None; // the half resistance (s/m... dz/Kv halved) of the node under, if the chain runs on
            for s in (0..slabs.len()).rev() {
                let sl = slabs[s];
                let r_half = 0.5 * sl.rv_s;
                vlink.push(prev_r.map_or(0.0, |rp| area / (rp + r_half).max(1.0e-12)));
                ncol.push(c as u32);
                nwhat.push(-(s as i32) - 1);
                stor.push(self.ss_per_m * sl.th_m * area);
                h0.push(self.phi_base[c].get(s).copied().filter(|x| x.is_finite()).or(hc).unwrap_or(0.0));
                prev_r = Some(r_half);
            }
            let Some(kt_c) = kt[c] else {
                continue;
            };
            let hc = hc.unwrap_or(self.region.z0);
            let mut last_k: Option<usize> = None;
            for k in 0..=kt_c {
                let x = (k * ny + c / nx) * nx + c % nx;
                if self.cap[x] <= 0 {
                    continue;
                }
                let zb = self.region.z0 + k as f64 * h;
                let th = if k == kt_c { (hc - zb).clamp(TABLE_MIN_SHARE * h, h) } else { h };
                let kvx = kv(x);
                let r_half = if kvx > 0.0 { 0.5 * th / kvx } else { f64::INFINITY };
                // the link to the node under: the store cell right under it, or (from the region's floor) the top slab
                let link = match (last_k, prev_r) {
                    (Some(kl), Some(rp)) if kl + 1 == k => area / (rp + r_half),
                    (None, Some(rp)) if k == 0 => area / (rp + r_half),
                    _ => 0.0,
                };
                vlink.push(if link.is_finite() { link } else { 0.0 });
                node_cell[x] = ncol.len() as u32;
                ncol.push(c as u32);
                nwhat.push(k as i32);
                // a column whose pores are full has no table to move: its top cell is a full one (its own head, under a cave's water or a sealed roof)
                if k == kt_c && self.g[c] < capsum[c] {
                    stor.push(self.sy(c, hc) * area);
                    h0.push(hc);
                } else {
                    stor.push(self.ss_per_m * h * area);
                    h0.push(self.phi_cell[x].is_finite().then_some(self.phi_cell[x]).unwrap_or(hc));
                }
                last_k = Some(k);
                prev_r = Some(r_half);
            }
        }
        col_start[nc] = ncol.len();
        let nnode = ncol.len();
        rep.nodes = nnode;
        let table_node: Vec<usize> = (0..nc).map(|c| kt[c].map_or(usize::MAX, |k| node_cell[(k * ny + c / nx) * nx + c % nx] as usize)).collect();
        // the node a layer of a column trades through: its own cell's under the table, the table cell's over it
        let node_at = |c: usize, k: usize| -> usize {
            let kk = kt[c].map_or(k, |t| k.min(t));
            node_cell[(kk * ny + c / nx) * nx + c % nx] as usize
        };
        let base_node = |c: usize, s: usize| -> usize { col_start[c] + (self.base[c].len() - 1 - s) };
        // the faces: where standing water is over the rock's head it soaks in (explicit); every other face may drain the rock (implicit)
        let (levels, body_ix, bodies) = self.levels(l);
        let mut cands: Vec<Cand> = Vec::new();
        let mut soak: Vec<(usize, u32, i64)> = Vec::new();
        let mut soak_n: Vec<(usize, i64)> = Vec::new();
        for f in &self.faces {
            let x = f.rock as usize;
            let (i, j, k) = (x % nx, (x / nx) % ny, x / (nx * ny));
            let c = j * nx + i;
            let Some(hd) = heads[c] else { continue };
            let kk = f64::from(self.kc[x]);
            if kk <= 0.0 {
                continue;
            }
            let o = f.open as usize;
            let (oi, oj, ok) = (o % nx, (o / nx) % ny, o / (nx * ny));
            let zb = self.region.z0 + k as f64 * h;
            let zc = zb + 0.5 * h;
            let low = if f.side == 4 { zb + h } else { zb };
            let level = levels.get(&f.open).copied();
            let ph = self.pocket_head(f.open, l);
            let phi = level.unwrap_or(low).max(low) + ph;
            let nd = node_at(c, k);
            // the rock's head at the face at the step's start: a full cell's own (the last step's), else the table
            let psi0 = if (kt[c].is_some_and(|t| k < t) || self.g[c] >= capsum[c]) && self.phi_cell[x].is_finite() { self.phi_cell[x] } else { hd };
            // WIRE v3: standing water soaks into rock over the table at its face (the rock's head under the face's middle: unsaturated, the explicit
            // v2 soak at the rock's conductivity); rock at or under the table trades with the water both ways in the solve (`Cand::wet`)
            if let Some(lv) = level
                && lv + ph > psi0.max(zc)
                && psi0 < zc
            {
                // standing water soaks into the rock
                let psi = psi0.max(zc);
                let a = match f.side {
                    0..=3 => h * (lv - self.region.z0 - ok as f64 * h).clamp(0.0, h),
                    _ => area,
                };
                let q = kk * a / lpath * (lv + ph - psi) * dt * gpm3;
                let have = *avail.entry(f.open).or_insert_with(|| l.grams(oi, oj, ok).0);
                let g = (q.floor() as i64).min(have).min(room[c]);
                if g > 0 {
                    *avail.get_mut(&f.open).unwrap() -= g;
                    room[c] -= g;
                    src[c] += g;
                    soak.push((c, f.open, g));
                    // WIRE v3: it enters the rock at the face's node (a full cell's under the table), not at the table
                    soak_n.push((nd, g));
                }
                continue;
            }
            cands.push(Cand { c, n: nd, open: f.open, phi, low, zb, kk, side: f.side, ph, body: body_ix.get(&f.open).copied(), wet: level.is_some() });
        }
        // WIRE v2: THE IMPLICIT SEEPAGE FACE. A body of standing water the faces drain into rises as they fill it, within the step: its level is an
        // unknown of the solve beside the nodes' heads (backward Euler on its volume, its surface's area by layer: `body_areas`), so a long ground step
        // never lifts a cave's or a pit's water over the heads that feed it (v1 read the level at the step's start: the shaft overshot). A body that
        // spreads past `BODY_AREA_CAP` keeps its level as it stands.
        let mut imp: Vec<Option<usize>> = vec![None; bodies.len()];
        let mut imps: Vec<Imp> = Vec::new();
        {
            let mut top: Vec<f64> = vec![f64::NEG_INFINITY; bodies.len()];
            for cd in &cands {
                if let Some(b) = cd.body {
                    top[b] = top[b].max(h0[cd.n]);
                }
            }
            for (b, (lv, cells)) in bodies.iter().enumerate() {
                if !top[b].is_finite() {
                    continue;
                }
                let k_hi = (((top[b].max(*lv) - self.region.z0) / h).floor().max(0.0) as usize + 1).min(nz - 1);
                if let Some((k0, areas)) = self.body_areas(l, *lv, cells, k_hi) {
                    imp[b] = Some(imps.len());
                    imps.push(Imp { k0, areas, l0: *lv });
                }
            }
        }
        for cd in cands.iter_mut() {
            cd.body = cd.body.and_then(|b| imp[b]);
        }
        rep.implicit_bodies = imps.len();
        let nb = imps.len();
        let nn = nnode + nb;
        // held heads (a test's boundary): every node of a held column is its head
        let held_n: Vec<Option<f64>> = (0..nnode).map(|n| self.held[ncol[n] as usize]).collect();
        // the lateral links between columns: each layer both hold pores, the harmonic mean of the cells' conductivities times the thickness saturated
        // under the higher of the two tables (upstream, Dupuit-Forchheimer's reading at the table; a full cell's whole side under it); each slab both
        // have, the harmonic mean of their transmissivities
        let mut edges: Vec<(u32, u32, f64)> = Vec::new();
        for c in 0..nc {
            let (i, j) = (c % nx, c / nx);
            for b in [(i + 1 < nx).then(|| c + 1), (j + 1 < ny).then(|| c + nx)].into_iter().flatten() {
                if let (Some(ha), Some(hb)) = (heads[c], heads[b]) {
                    let up = ha.max(hb);
                    for k in 0..nz {
                        let (xa, xb) = ((k * ny + j) * nx + i, (k * ny + b / nx) * nx + b % nx);
                        if self.cap[xa] <= 0 || self.cap[xb] <= 0 {
                            continue;
                        }
                        let th = (up - (self.region.z0 + k as f64 * h)).clamp(0.0, h);
                        if th <= 0.0 {
                            break;
                        }
                        let (ka, kb) = (f64::from(self.kc[xa]), f64::from(self.kc[xb]));
                        if ka > 0.0 && kb > 0.0 {
                            edges.push((node_at(c, k) as u32, node_at(b, k) as u32, 2.0 * ka * kb / (ka + kb) * th));
                        }
                    }
                }
                for s in 0..self.base[c].len().min(self.base[b].len()) {
                    let (ta, tb) = (self.base[c][s].t_m2_s, self.base[b][s].t_m2_s);
                    if ta > 0.0 && tb > 0.0 {
                        edges.push((base_node(c, s) as u32, base_node(b, s) as u32, 2.0 * ta * tb / (ta + tb)));
                    }
                }
            }
        }
        // the far ground (`far`, a general-head boundary `far_m` beyond the side): each layer of the side column under the higher of its table and the
        // far head, and each slab, `T w / L`
        let wl = h / self.far_m;
        let mut far_links: Vec<(usize, f64, f64)> = Vec::new(); // node, conductance, far head
        for fr in &self.far {
            let c = fr.c;
            if c >= nc || self.held[c].is_some() || !fr.h_m.is_finite() {
                continue;
            }
            if let Some(hc) = heads[c] {
                let up = hc.max(fr.h_m);
                for (k, x) in self.col_cells(c) {
                    if self.cap[x] <= 0 {
                        continue;
                    }
                    let th = (up - (self.region.z0 + k as f64 * h)).clamp(0.0, h);
                    if th <= 0.0 {
                        break;
                    }
                    let kx = f64::from(self.kc[x]);
                    if kx > 0.0 {
                        far_links.push((node_at(c, k), kx * th * wl, fr.h_m));
                    }
                }
            }
            for s in 0..self.base[c].len() {
                let t = self.base[c][s].t_m2_s;
                if t > 0.0 {
                    far_links.push((base_node(c, s), t * wl, fr.h_m));
                }
            }
        }
        // the system without the drains: storage, links, the far ground; a held node is its head, its links go to its neighbours' right-hand side
        let mut diag0 = vec![0.0f64; nnode];
        let mut rhs0 = vec![0.0f64; nnode];
        for n in 0..nnode {
            diag0[n] = stor[n] / dt;
            rhs0[n] = stor[n] / dt * h0[n];
        }
        let mut at_face = vec![0i64; nc];
        for &(n, g) in &soak_n {
            if n < nnode {
                at_face[ncol[n] as usize] += g;
                rhs0[n] += g as f64 / gpm3 / dt;
            }
        }
        for c in 0..nc {
            let rest = src[c] - at_face[c];
            if rest != 0 && table_node[c] != usize::MAX {
                rhs0[table_node[c]] += rest as f64 / gpm3 / dt;
            }
        }
        for &(n, cf, hf) in &far_links {
            diag0[n] += cf;
            rhs0[n] += cf * hf;
        }
        let mut vl = vlink.clone();
        for n in 0..nnode {
            if vl[n] > 0.0 {
                diag0[n] += vl[n];
                diag0[n - 1] += vl[n];
            }
        }
        for &(a, b, cf) in &edges {
            diag0[a as usize] += cf;
            diag0[b as usize] += cf;
        }
        for n in 0..nnode {
            if vl[n] > 0.0 {
                match (held_n[n - 1], held_n[n]) {
                    (Some(ha), None) => rhs0[n] += vl[n] * ha,
                    (None, Some(hb)) => rhs0[n - 1] += vl[n] * hb,
                    _ => {}
                }
                if held_n[n - 1].is_some() || held_n[n].is_some() {
                    vl[n] = 0.0;
                }
            }
        }
        let mut eo: Vec<(u32, u32, f64)> = Vec::with_capacity(edges.len());
        for &(a, b, cf) in &edges {
            match (held_n[a as usize], held_n[b as usize]) {
                (None, None) => eo.push((a, b, cf)),
                (Some(ha), None) => rhs0[b as usize] += cf * ha,
                (None, Some(hb)) => rhs0[a as usize] += cf * hb,
                _ => {}
            }
        }
        for n in 0..nnode {
            if let Some(hh) = held_n[n] {
                diag0[n] = 1.0;
                rhs0[n] = hh;
            } else if !(diag0[n] > 0.0) {
                // a node joined to nothing (a store cell walled in by open cells and rock with no pores): it keeps its head
                diag0[n] = 1.0;
                rhs0[n] = h0[n];
            }
        }
        // the drains are a seepage face: a face drains only where the head is over it, through the part of it under the head. Picard iterations on the
        // step's end heads and levels (`PICARD_MAX`): each assembles the drains the last iterate opens, until the set, the heads and the levels hold
        let z0 = self.region.z0;
        let phi_of = |x: &[f64], cd: &Cand| -> f64 {
            match cd.body {
                Some(b) => x[nnode + b].max(cd.low) + cd.ph,
                None => cd.phi,
            }
        };
        // WIRE v3: a face with standing water over it is two-way: the rock drains into the water where its head is higher, the water soaks into the
        // rock where it is lower (through the part of the face under the higher of the two)
        let drain_of = |hk: f64, phi: f64, cd: &Cand| -> f64 {
            let out = hk > phi && hk > cd.low;
            let inn = cd.wet && phi > hk && phi > cd.low;
            if !(out || inn) {
                return 0.0;
            }
            let top = if out { hk } else { phi };
            let a = if cd.side <= 3 { h * (top - cd.zb).clamp(0.0, h) } else { area };
            cd.kk * a / lpath
        };
        let mut hn: Vec<f64> = (0..nnode).map(|n| held_n[n].unwrap_or(h0[n])).collect();
        hn.extend(imps.iter().map(|b| b.l0));
        let mut cnd: Vec<f64> = vec![0.0; cands.len()];
        let mut iters = 0;
        // the preconditioner: each column's chain solved whole (tridiagonal, Thomas), the bodies' levels by their diagonal
        let mut cp_ = vec![0.0f64; nnode];
        let mut dp_ = vec![0.0f64; nnode];
        for pic in 0..PICARD_MAX {
            let hk = hn.clone();
            let mut diag = diag0.clone();
            let mut rhs = rhs0.clone();
            diag.resize(nn, 0.0);
            rhs.resize(nn, 0.0);
            for (b, bd) in imps.iter().enumerate() {
                let lv = hk[nnode + b];
                let sb = h * h * bd.area_at(z0, h, lv) / dt;
                diag[nnode + b] = sb;
                rhs[nnode + b] = sb * lv - bd.dv(z0, h, lv) / dt;
            }
            let mut off: Vec<(usize, usize, f64)> = Vec::new();
            for (q, cd) in cands.iter().enumerate() {
                let n = cd.n;
                let phi = phi_of(&hk, cd);
                cnd[q] = if held_n[n].is_some() { 0.0 } else { drain_of(hk[n], phi, cd) };
                if cnd[q] <= 0.0 {
                    continue;
                }
                diag[n] += cnd[q];
                match cd.body {
                    Some(b) if hk[nnode + b] > cd.low => {
                        // under the body's surface: the face and the body's level, one implicit pair
                        off.push((n, nnode + b, cnd[q]));
                        diag[nnode + b] += cnd[q];
                        rhs[n] += cnd[q] * cd.ph;
                        rhs[nnode + b] -= cnd[q] * cd.ph;
                    }
                    Some(b) => {
                        // over it: the face drains at the air's pressure into the body (its flow into the body taken at the iterate)
                        rhs[n] += cnd[q] * (cd.low + cd.ph);
                        rhs[nnode + b] += cnd[q] * (hk[n] - cd.low - cd.ph);
                    }
                    None => rhs[n] += cnd[q] * phi,
                }
            }
            let matvec = |v: &[f64], out: &mut [f64]| {
                for n in 0..nn {
                    out[n] = diag[n] * v[n];
                }
                for n in 1..nnode {
                    if vl[n] > 0.0 {
                        out[n] -= vl[n] * v[n - 1];
                        out[n - 1] -= vl[n] * v[n];
                    }
                }
                for &(a, b, t) in &eo {
                    let (a, b) = (a as usize, b as usize);
                    out[a] -= t * v[b];
                    out[b] -= t * v[a];
                }
                for &(a, b, t) in &off {
                    out[a] -= t * v[b];
                    out[b] -= t * v[a];
                }
            };
            // the chains' factors (Thomas: c' and the pivots)
            for c in 0..nc {
                let (s0, s1) = (col_start[c], col_start[c + 1]);
                for n in s0..s1 {
                    let sub = if n > s0 { -vl[n] } else { 0.0 };
                    let piv = diag[n] - if n > s0 { sub * cp_[n - 1] } else { 0.0 };
                    dp_[n] = piv;
                    let sup = if n + 1 < s1 { -vl[n + 1] } else { 0.0 };
                    cp_[n] = sup / piv;
                }
            }
            let precond = |r: &[f64], z: &mut [f64]| {
                for c in 0..nc {
                    let (s0, s1) = (col_start[c], col_start[c + 1]);
                    for n in s0..s1 {
                        let sub = if n > s0 { -vl[n] } else { 0.0 };
                        z[n] = (r[n] - if n > s0 { sub * z[n - 1] } else { 0.0 }) / dp_[n];
                    }
                    for n in (s0..s1).rev() {
                        if n + 1 < s1 {
                            z[n] -= cp_[n] * z[n + 1];
                        }
                    }
                }
                for n in nnode..nn {
                    z[n] = r[n] / diag[n];
                }
            };
            // preconditioned conjugate gradients, from the last iterate
            let mut r = vec![0.0; nn];
            matvec(&hn, &mut r);
            for n in 0..nn {
                r[n] = rhs[n] - r[n];
            }
            let bnorm = rhs.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0e-300);
            let mut z = vec![0.0; nn];
            precond(&r, &mut z);
            let mut p = z.clone();
            let mut rz: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
            let mut ap = vec![0.0; nn];
            let mut it = 0;
            let mut rn = r.iter().map(|x| x * x).sum::<f64>().sqrt();
            while it < CG_MAX && rn > CG_TOL * bnorm {
                matvec(&p, &mut ap);
                let pap: f64 = p.iter().zip(&ap).map(|(a, b)| a * b).sum();
                if !(pap > 0.0) {
                    break;
                }
                let alpha = rz / pap;
                for n in 0..nn {
                    hn[n] += alpha * p[n];
                    r[n] -= alpha * ap[n];
                }
                precond(&r, &mut z);
                let rz1: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
                let beta = rz1 / rz;
                rz = rz1;
                for n in 0..nn {
                    p[n] = z[n] + beta * p[n];
                }
                rn = r.iter().map(|x| x * x).sum::<f64>().sqrt();
                it += 1;
            }
            rep.cg_iters += it;
            rep.cg_resid = rn / bnorm;
            iters = pic + 1;
            // held: the same faces open, and the heads and levels within a millimetre
            let same = cands.iter().enumerate().all(|(q, cd)| (cnd[q] > 0.0) == (held_n[cd.n].is_none() && drain_of(hn[cd.n], phi_of(&hn, cd), cd) > 0.0));
            let moved = (0..nn).map(|n| (hn[n] - hk[n]).abs()).fold(0.0, f64::max);
            if same && moved < PICARD_TOL_M {
                break;
            }
        }
        rep.picard = iters;
        // the heads the step ends at, kept for the next (the full cells' and the slabs' storage, the soaking faces' rock heads)
        for x in self.phi_cell.iter_mut() {
            *x = f64::NAN;
        }
        for n in 0..nnode {
            let c = ncol[n] as usize;
            let w = nwhat[n];
            if w >= 0 {
                self.phi_cell[(w as usize * ny + c / nx) * nx + c % nx] = hn[n];
            } else {
                let s = (-w - 1) as usize;
                let pb = &mut self.phi_base[c];
                if pb.len() != self.base[c].len() {
                    *pb = vec![f64::NAN; self.base[c].len()];
                }
                pb[s] = hn[n];
            }
        }
        let drains: Vec<(usize, u32, f64, f64, usize)> = cands.iter().enumerate().filter(|(q, _)| cnd[*q] > 0.0).map(|(q, cd)| (cd.c, cd.open, cnd[q], phi_of(&hn, cd), cd.n)).collect();
        // the grams each link moves by the solved heads; no column gives more than it held at the step's start plus what came to it explicitly
        let mut out = vec![0i64; nc];
        let mut lat: Vec<(usize, usize, i64)> = Vec::new(); // from, to, grams
        for &(a, b, t) in &edges {
            let (a, b) = (a as usize, b as usize);
            let (ca, cb) = (ncol[a] as usize, ncol[b] as usize);
            let g = (t * (hn[a] - hn[b]) * dt * gpm3).round() as i64;
            if g > 0 {
                lat.push((ca, cb, g));
                out[ca] += g;
            } else if g < 0 {
                lat.push((cb, ca, -g));
                out[cb] -= g;
            }
        }
        let mut side_g = vec![0i64; nc];
        for &(n, cf, hf) in &far_links {
            side_g[ncol[n] as usize] += (cf * (hf - hn[n]) * dt * gpm3).round() as i64;
        }
        for c in 0..nc {
            if side_g[c] < 0 {
                out[c] -= side_g[c];
            }
        }
        let mut drain_g: Vec<i64> = Vec::with_capacity(drains.len());
        for &(c, o, cnd, phi, n) in &drains {
            let raw = if held_n[n].is_some() { 0.0 } else { cnd * (hn[n] - phi) * dt * gpm3 };
            let g = raw.round().max(0.0) as i64;
            if raw < 0.0 {
                // WIRE v3: the water soaks into the rock (a wet face, in the solve): whole grams, no more than the open cell holds or the column has room for
                let ou = o as usize;
                let (oi, oj, ok) = (ou % nx, (ou / nx) % ny, ou / (nx * ny));
                let have = *avail.entry(o).or_insert_with(|| l.grams(oi, oj, ok).0);
                let gs = ((-raw).floor() as i64).min(have).min(room[c]).max(0);
                if gs > 0 {
                    *avail.get_mut(&o).unwrap() -= gs;
                    room[c] -= gs;
                    src[c] += gs;
                    soak.push((c, o, gs));
                }
            }
            drain_g.push(g);
            out[c] += g;
        }
        let active: Vec<bool> = (0..nc).map(|c| heads[c].is_some()).collect();
        let held: Vec<Option<f64>> = (0..nc).map(|c| if active[c] { self.held[c] } else { None }).collect();
        // no column gives more than it has: what it held at the step's start, what came to it explicitly and what the other faces bring it. The share each
        // column may give (`fac`, a fraction have/out where it is asked for more) is found as a fixed point (a giver held back brings its receivers less):
        // whole grams, every move floored, so no column ends below nought.
        let mut moves: Vec<(usize, Option<usize>, i64)> = Vec::new(); // giver, receiver (None: the far ground or a drain), grams asked
        for &(a, b, g) in &lat {
            moves.push((a, Some(b), g));
        }
        for c in 0..nc {
            if side_g[c] < 0 {
                moves.push((c, None, -side_g[c]));
            }
        }
        for (q, &(c, _, _, _, _)) in drains.iter().enumerate() {
            if drain_g[q] > 0 {
                moves.push((c, None, drain_g[q]));
            }
        }
        let base: Vec<i64> = (0..nc).map(|c| self.g[c] + src[c] + side_g[c].max(0)).collect();
        let mut fac: Vec<(i128, i128)> = vec![(1, 1); nc];
        let moved = |fac: &Vec<(i128, i128)>, giver: usize, g: i64| -> i64 { ((g as i128 * fac[giver].0) / fac[giver].1) as i64 };
        for _ in 0..64 {
            let mut have = base.clone();
            for &(a, b, g) in &moves {
                if let Some(b) = b {
                    have[b] += moved(&fac, a, g);
                }
            }
            let mut changed = false;
            for c in 0..nc {
                if held[c].is_some() || out[c] <= 0 {
                    continue;
                }
                let f = if out[c] > have[c] { (have[c].max(0) as i128, out[c] as i128) } else { (1, 1) };
                // only ever lower
                if f.0 * fac[c].1 < fac[c].0 * f.1 {
                    fac[c] = f;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let scale = |c: usize, g: i64| -> i64 { if held[c].is_some() { g } else { moved(&fac, c, g) } };
        // apply: the explicit sources first (rain, soaking in), then the faces
        for c in 0..nc {
            self.g[c] += src[c];
        }
        for &(c, o, g) in &soak {
            let o = o as usize;
            let (oi, oj, ok) = (o % nx, (o / nx) % ny, o / (nx * ny));
            let got = l.take_cell(oi, oj, ok, g);
            debug_assert_eq!(got, g);
            if self.salt_on && got > 0 {
                self.salt[c] += l.took_salt_mg;
                self.salt_from_liquid_mg += l.took_salt_mg;
            }
            // what was counted in `src` but not taken goes back
            self.g[c] -= g - got;
            add(&mut self.book.to_liquid_g, self.mcol[c], -got);
            rep.soaked_g += got;
            if got > 0 {
                self.flows.push(Flow { cell: [oi, oj, ok], grams: -got, column: self.mcol[c], kind: 0, pore_col: self.mcol[c] });
            }
        }
        for &(a, b, g) in &lat {
            let g = scale(a, g);
            if g == 0 {
                continue;
            }
            if self.salt_on {
                let mg = self.salt_at(a, g, f64::INFINITY);
                self.salt[a] -= mg;
                self.salt[b] += mg;
            }
            self.g[a] -= g;
            self.g[b] += g;
            let (ma, mb) = (self.mcol[a], self.mcol[b]);
            if ma != mb {
                add(&mut self.book.lateral_g, ma, -g);
                add(&mut self.book.lateral_g, mb, g);
            }
        }
        for c in 0..nc {
            let mut q = side_g[c];
            if q < 0 {
                q = -scale(c, -q);
            }
            if q != 0 {
                if self.salt_on && q < 0 {
                    let mg = self.salt_at(c, -q, f64::INFINITY);
                    self.salt[c] -= mg;
                    self.salt_far_mg += mg;
                }
                self.g[c] += q;
                add(&mut self.book.far_in_g, self.mcol[c], q);
                rep.far_in_g += q;
                if q < 0 {
                    rep.far_out_g -= q;
                }
            }
        }
        for (n, &(c, o, _, _, _)) in drains.iter().enumerate() {
            let g = scale(c, drain_g[n]);
            if g <= 0 {
                continue;
            }
            let o = o as usize;
            let (oi, oj, ok) = (o % nx, (o / nx) % ny, o / (nx * ny));
            let put = if self.salt_on {
                let mg = self.salt_at(c, g, self.region.z0 + (ok as f64 + 0.5) * self.region.h);
                let put = l.give_cell_salt(oi, oj, ok, g, self.t_k, mg);
                if put > 0 {
                    self.salt[c] -= mg;
                    self.salt_to_liquid_mg += mg;
                }
                put
            } else {
                l.give_cell(oi, oj, ok, g, self.t_k, false)
            };
            self.g[c] -= put;
            add(&mut self.book.to_liquid_g, self.mcol[c], put);
            rep.to_liquid_g += put;
            rep.draining_faces += 1;
            if put > 0 {
                self.flows.push(Flow { cell: [oi, oj, ok], grams: put, column: self.mcol[c], kind: 0, pore_col: self.mcol[c] });
            }
        }
        // a column over full gives the rest to the open cell over its ground (return flow); with none it holds it pressed (judgment)
        for c in 0..nc {
            if !active[c] || held[c].is_some() || self.g[c] <= capsum[c] {
                continue;
            }
            let (i, j) = (c % nx, c / nx);
            let ko = (0..nz).rev().take_while(|&k| l.solid[(k * ny + j) * nx + i] == 0).last();
            if let Some(k) = ko {
                let over = self.g[c] - capsum[c];
                let put = if self.salt_on {
                    let mg = self.salt_at(c, over, f64::INFINITY);
                    let put = l.give_cell_salt(i, j, k, over, self.t_k, mg);
                    if put > 0 {
                        self.salt[c] -= mg;
                        self.salt_to_liquid_mg += mg;
                    }
                    put
                } else {
                    l.give_cell(i, j, k, over, self.t_k, false)
                };
                self.g[c] -= put;
                add(&mut self.book.to_liquid_g, self.mcol[c], put);
                rep.to_liquid_g += put;
                if put > 0 {
                    self.flows.push(Flow { cell: [i, j, k], grams: put, column: self.mcol[c], kind: 0, pore_col: self.mcol[c] });
                }
            }
        }
        debug_assert!(self.g.iter().all(|&g| g >= 0), "no column below nought");
        // a held column keeps its head: the far ground (the boundary) gives or takes what holds it there
        for c in 0..nc {
            if let Some(hh) = held[c] {
                let want = self.grams_at_head(c, hh);
                let d = want - self.g[c];
                if d != 0 {
                    if self.salt_on && d < 0 {
                        let mg = self.salt_at(c, -d, f64::INFINITY);
                        self.salt[c] -= mg;
                        self.salt_far_mg += mg;
                    }
                    self.g[c] = want;
                    add(&mut self.book.far_in_g, self.mcol[c], d);
                    rep.far_in_g += d;
                }
            }
        }
        // rain onto the liquid
        for (i, j, k, g) in rain_liquid {
            let put = l.give_cell(i, j, k, g, self.t_k, true);
            self.book.rain_liquid_g += put;
            rep.rain_liquid_g += put;
            // a cell that could not take it (never: an open cell takes any grams) leaves it uncounted as rain
            self.book.rain_fallen_g -= g - put;
        }
        self.time_s += dt;
        rep.ns = t0.elapsed().as_nanos();
        self.last = rep;
        rep
    }

    /// WIRE v2: STEAM OUT OF HOT ROCK. Pore water in rock hotter than its boiling point (at the pressure of the water over it: the column's table, or the
    /// sea's level for the sea water standing in the pores) boils: `heat(cell, t_sat_k, j_per_g, max_g)` is the rock's heat (the chemistry's field,
    /// `react::heat`, through `react::wire`), which gives the heat for as many grams as it holds over the boil and takes it out of the rock; the steam
    /// rises through the rock's pores to the first open cell over it in its column (judgment: within the step, and none condenses in the cooler rock on
    /// the way) and on as the liquid's own steam does (`Liquids::give_vapour`, booked as the ground's: it condenses in water cooler than its boil, the
    /// rest goes into the air over the water). The heat a gram takes: the water's warming from the ground
    /// water's temperature to the boil and its latent heat (IAPWS-IF97's, `props`). Fresh pore water leaves its column's book (`to_liquid_g`, of it
    /// `steam_g`); sea water and brine leave the standing water's (`static_out_g`, of it `static_steam_g`); their solutes stay in the rock (judgment: not
    /// booked in the chemistry). Returns the grams boiled.
    pub fn boil(&mut self, l: &mut Liquids, heat: &mut dyn FnMut([usize; 3], f64, f64, i64) -> i64) -> i64 {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let rho = l.amb.water_density;
        let cw = l.amb.water_cp;
        let mut total = 0;
        for c in 0..nx * ny {
            let (i, j) = (c % nx, c / nx);
            // each rock cell's outlet: the first open cell over it in its column (none: the steam has no way out of the region's rock, it does not boil)
            let mut outlet = vec![None; nz];
            let mut above = None;
            for k in (0..nz).rev() {
                if l.solid[(k * ny + j) * nx + i] == 0 {
                    above = Some(k);
                } else {
                    outlet[k] = above;
                }
            }
            for k in 0..nz {
                let x = (k * ny + j) * nx + i;
                let Some(ko) = outlet[k] else { continue };
                if l.solid[x] == 0 {
                    continue;
                }
                let st = i64::from(self.stat[x]);
                let fresh = if self.cap[x] > 0 { self.cell_grams(i, j, k) } else { 0 };
                if st <= 0 && fresh <= 0 {
                    continue;
                }
                let zc = self.region.z0 + (k as f64 + 0.5) * h;
                let over = if st > 0 { self.head(c).unwrap_or(0.0).max(0.0) } else { self.head(c).unwrap_or(zc) };
                let p = l.amb.p_pa + rho * l.amb.g * (over - zc).max(0.0);
                let t_sat = super::props::t_sat(p);
                let e_g = (cw * (t_sat - self.t_k).max(0.0) + super::props::latent(t_sat)) / 1000.0;
                let want = if st > 0 { st } else { fresh };
                let got = heat([i, j, k], t_sat, e_g, want).clamp(0, want);
                if got <= 0 {
                    continue;
                }
                let put = l.give_vapour(i, j, ko, got, t_sat);
                assert_eq!(put, got, "the outlet is an open cell");
                // WIRE v3: what the water held stays in the rock (`take_boiled`: the chemistry lays it)
                self.boiled.push(Flow { cell: [i, j, k], grams: put, column: if st > 0 { u32::MAX } else { self.mcol[c] }, kind: if st > 0 { self.stat_kind[x] } else { 0 }, pore_col: self.mcol[c] });
                if st > 0 {
                    self.stat[x] -= put as i32;
                    self.static_g -= put;
                    self.book.static_out_g += put;
                    self.book.static_steam_g += put;
                } else {
                    if self.salt_on {
                        let mg = self.salt_at(c, put, self.region.z0 + (k as f64 + 0.5) * self.region.h);
                        self.salt[c] -= mg;
                        self.salt_boiled_mg += mg;
                    }
                    self.g[c] -= put;
                    let mc = self.mcol[c];
                    add(&mut self.book.to_liquid_g, mc, put);
                    add(&mut self.book.steam_g, mc, put);
                }
                total += put;
            }
        }
        self.last.steam_g += total;
        total
    }

    /// WIRE v3: the pore water that boiled since the last call (each rock cell's grams of H2O and what water it was), for its solutes.
    pub fn take_boiled(&mut self) -> Vec<Flow> {
        std::mem::take(&mut self.boiled)
    }

    /// The faces where store cells meet open cells (after the last step's read).
    pub fn face_count(&self) -> usize {
        self.faces.len()
    }

    /// Mark the faces to be read again (after the liquids' rock changed by some other hand).
    pub fn touch(&mut self) {
        self.dirty = true;
    }
}
