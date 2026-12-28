//! What the world is made of, voxel by voxel: the chemistry realm's piles (`chem::realm`) carried into the voxels
//! (`voxel`, `voxel_planet`), so mining, building and industry act on real compositions.
//!
//! THE NESTING (each level opens into the next only when something asks):
//!
//! 1. A voxel: its `Mat` (one byte: a rock of the 18, regolith, sand, sea, fresh water, air, a layer of the deep).
//! 2. A composition (`CompId`, two bytes, into `Makeup::comps`): what that voxel's rock is HERE — one bed of the
//!    nearest chemistry column whose rock matches the voxel's, dry or with its pores full of the ground water (`Pores`), or the
//!    deep's layer of the seed's own mantle and core, or the sea or the rivers' water.
//! 3. Its minerals (`Comp::minerals`): mass fractions of the chemistry's phases (ds62 and LLNL formulas), its glass,
//!    its salts, its pore water, and the trace metals its column's melts left (the ore record).
//! 4. Each mineral's formula (`chem::phase::formula`) and so its elements (`matter::El`), whole moles per kilogram.
//! 5. Elements and minerals are what industry works: `Comp::take` gives the kilograms of each mineral and element in a
//!    mass of voxel; processes turn them into products by balanced reactions (`makeup::process`).
//!
//! THE WATERS (`Waters`, from `Bake::chem`): the sea is the realm's sea box at the present, every ion the chemistry's book holds
//! (its major ions are the last epoch's row); the fresh water of lakes, rivers and fresh pores is what the last epoch's rain
//! dissolved (the realm's `load`) in the water that went through its soils, with the rain's sea salt; a closed basin's pores hold
//! its pan's bittern. Below a column's water table the pores are full of the ground water (the chemistry's own table,
//! `chem::ground`: the rivers' water down to the Ghyben-Herzberg interface, the sea's under it; the pan's brine in a closed
//! basin), above it dry; `Makeup::comp_at` answers for the voxel's depth under the ground, `comp_in` for the water over it, and a
//! composition's density is its whole weight (solids and the pores' water). `Makeup::provenance` says whether a composition is the
//! seed's own chemistry or a judgment.
//!
//! THE APPROXIMATIONS (a game's, each a judgment and logged):
//! - The chemistry runs on columns 8 km apart (`chem::realm::Settings::grid_n`); a voxel takes the composition of the
//!   nearest column's bed whose rock is its own rock, nearest in relative depth. Boundaries between columns are where the
//!   voxels' own rock boundaries are (the geology's), never a new seam. The water table is a column's, one for its 8 km block.
//! - The two simulations are not one history: the voxels' beds are the geology's (`settings`), the compositions the
//!   chemistry's. A rock the column does not hold takes the realm's mean of that rock, else a textbook mode (marked).
//! - The deep: element budget = the seed's own mantle (`chem::mantle::silicate_stock`); its minerals are the textbook
//!   assemblages of each layer put into the mantle's own Si, Mg, Fe, Ca and Al by mass balance, every Mg-Fe phase at the
//!   mantle's own Mg# (`mantle_modes`: judgments); the core is iron-nickel with light elements.
//! - Everything is per kilogram: a voxel's mass is its volume times the composition's bulk density.
//!
//! The bake (`Bake`: the piles `Strata` and what the realm kept beside them `Chem`) holds the realm at the present: run once
//! (the N=8 realm is ~1,460 s wall, ~6,700 CPU-s: `Bake::bake`), kept on disk (`bake_path`).

pub mod process;
mod ground_bake;
pub use ground_bake::{maps_on, pass_in, voxel_ground, GRock, GroundMaps, OnGround, PassIn, VoxelGround};
pub mod aquifer;
pub mod show;
pub use aquifer::{ColAq, GroundDraw, MeanGround, Perched, SeedCell, Spring, WaterAt, WellYield};

use super::chem::brine::Salt;
use super::chem::gems::{self, Gem};
use super::chem::ground::Set;
use super::chem::island;
use super::chem::mantle;
use super::chem::phase::{self, Phase, PHASES};
use super::chem::realm::{self, Kind, Realm};
use super::cosmos::{Cosmos, Disc};
use super::geology::{Rock, H as MAP_H, ROCKS, W as MAP_W};
use super::matter::{El, ELS, N_EL};
use super::voxel::{self, Mat, Voxels, AIR, CHUNK, CORE, FRESH, INNER_CORE, LOWER_MANTLE, MANTLE, REGOLITH, SAND, SEA, TRANSITION};

/// The kinds of bed, in a fixed order for the bake.
pub const KINDS: [Kind; 10] = [
    Kind::Cumulate,
    Kind::Intrusive,
    Kind::Basement,
    Kind::Flow,
    Kind::Pillow,
    Kind::Hyaloclastite,
    Kind::Regolith,
    Kind::Clastic,
    Kind::Carbonate,
    Kind::Evaporite,
];

fn kind_ix(k: Kind) -> u8 {
    KINDS.iter().position(|&x| x == k).unwrap_or(0) as u8
}

/// One bed of a column at the present, as the chemistry left it.
#[derive(Clone, Debug, PartialEq)]
pub struct BedRec {
    pub kind: Kind,
    /// Cooked by burial (metamorphic).
    pub meta: bool,
    /// The chemistry's own name for it (`realm::bed_name`: TAS / QAPF, facies after protolith).
    pub name: String,
    pub thick_m: f64,
    pub porosity_pm: u16,
    pub grain_log2_um: i8,
    pub pore_water_mol: i64,
    /// Crystalline phases, moles of formula units (per the column's sampled area).
    pub phases: Vec<(Phase, i64)>,
    /// The glass, moles of each element (`El` order).
    pub glass: [i64; N_EL],
}

impl Default for BedRec {
    fn default() -> BedRec {
        BedRec { kind: Kind::Clastic, meta: false, name: String::new(), thick_m: 0.0, porosity_pm: 0, grain_log2_um: 0, pore_water_mol: 0, phases: Vec::new(), glass: [0; N_EL] }
    }
}

/// One chemistry column at the present.
#[derive(Clone, Debug, PartialEq)]
pub struct ColRec {
    /// Its map cell (1 km cells).
    pub at: (i32, i32),
    /// Oldest bed first, as the realm keeps them.
    pub beds: Vec<BedRec>,
    /// What the column's arc fluids carried (the ore record), moles of each element.
    pub ore: [f64; N_EL],
    /// The basin's salts the phase table has no entry for, whole moles.
    pub salts: Vec<(Salt, i64)>,
    /// The gems its melts crystallised: the gem, moles, depth (km).
    pub gems: Vec<(Gem, i64, f64)>,
}

impl Default for ColRec {
    fn default() -> ColRec {
        ColRec { at: (0, 0), beds: Vec::new(), ore: [0.0; N_EL], salts: Vec::new(), gems: Vec::new() }
    }
}

/// The chemistry's piles at the present, every sampled column.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Strata {
    pub seed: u32,
    pub grid_n: i32,
    /// The sampled area each column's moles stand for, m2.
    pub area_m2: f64,
    pub cols: Vec<ColRec>,
}

// ───────────────────────── what the realm kept beside the piles ─────────────────────────
//
// (Held apart from `Strata` so that the records above keep their fields: other code builds them by literal. A bake is
// `Bake { strata, chem }`; `Makeup::new(strata)` alone makes the compositions of a bake of the first format, with no waters.)

/// What a bed's own pore fluid holds dissolved and when it was laid, beside its `BedRec`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BedChem {
    /// Dissolved moles of each element on top of the H and O of its water: the chemistry's `Layer::solutes` (the sulphur of a
    /// magma that froze, the salts a burial left). The bed's own record; the ground water that fills its pores below the table
    /// is a separate account (`Table`).
    pub solutes: [i64; N_EL],
    /// The epoch it was laid.
    pub born: u16,
}

impl Default for BedChem {
    fn default() -> BedChem {
        BedChem { solutes: [0; N_EL], born: 0 }
    }
}

/// Where a column's river ends at the present (the chemistry's `Fate`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Drain {
    /// Not recorded.
    #[default]
    Unknown,
    /// A sea column.
    Sea,
    /// Its river reaches the sea.
    Coast,
    /// Its water ends in a lake that does not spill: a closed basin (THE PAN).
    Closed,
    /// Its water leaves the map over its edge by land.
    Edge,
}

impl Drain {
    fn code(self) -> u8 {
        match self {
            Drain::Unknown => 0,
            Drain::Sea => 1,
            Drain::Coast => 2,
            Drain::Closed => 3,
            Drain::Edge => 4,
        }
    }
    fn of_code(c: u8) -> Drain {
        match c {
            1 => Drain::Sea,
            2 => Drain::Coast,
            3 => Drain::Closed,
            4 => Drain::Edge,
            _ => Drain::Unknown,
        }
    }
}

/// A column's ground water at the end of the last epoch (the chemistry's `ground::ColWater`, from its own solver
/// `chem::ground`): the table under the column's own cell.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct WaterRec {
    /// The ground the column stands on and the water table, m over the sea; the depth to the table; whether the table
    /// stands at the ground (a spring or a stream's seep).
    pub z_m: f64,
    pub head_m: f64,
    pub depth_m: f64,
    pub spring: bool,
    /// The water that soaked in and the water that ran off, m/yr.
    pub recharge_m_yr: f64,
    pub runoff_m_yr: f64,
}

/// What the rain dissolved off one column's own soil (the realm's weathering run on its present pile, `Bake::of_realm`): moles of
/// Ca, Mg, Na, K, SiO2 and HCO3 in `water_mol` moles of the water that went through it. The column's own fresh water.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SoilWater {
    pub load: [f64; 6],
    pub water_mol: f64,
}

/// What the realm kept of one column beside its piles.
#[derive(Clone, Debug, PartialEq)]
pub struct ColChem {
    /// One per bed of `ColRec::beds`.
    pub beds: Vec<BedChem>,
    /// The column's height over the sea at the end of the history, m.
    pub elev_m: f64,
    /// The column stands under the sea (its ground is at or under sea level).
    pub submerged: bool,
    /// Where its river ends.
    pub drain: Drain,
    /// Its ground water (none: a realm with the ground water off).
    pub water: Option<WaterRec>,
    /// The water in the pores under the table, moles of H2O (the realm's book).
    pub ground_mol: f64,
    /// What the lake of a closed basin holds of what its rivers dissolved, moles of each element (`Column::pan`: on the
    /// basin's lowest column).
    pub pan: [f64; N_EL],
    /// The column's weathered top: what the chemistry's own weathering makes of its present top (`Bake::of_realm`), with its
    /// pore solutes. None where the column is under the sea, or none was made. A bed of the realm's own `Kind::Regolith` is in
    /// `ColRec::beds`.
    pub regolith: Option<(BedRec, [i64; N_EL])>,
    /// The water that went through the column's soil in that run: the recharge's own chemistry (none: a sea column).
    pub soil_water: Option<SoilWater>,
    /// MAKEUP v3 (`STRATA03`): the rock the realm's ground water saw under the column's ground at the last epoch (the weathered mantle's layers
    /// over the beds, top down, with the class, age and porosity the permeability law read) and the conductivity of the column's surface, m/yr
    /// (what the rain's infiltration met). Empty / 0 in a bake of an older format.
    pub rocks: Vec<GRock>,
    pub k_inf_m_yr: f64,
}

impl Default for ColChem {
    fn default() -> ColChem {
        ColChem { beds: Vec::new(), elev_m: 0.0, submerged: false, drain: Drain::Unknown, water: None, ground_mol: 0.0, pan: [0.0; N_EL], regolith: None, soil_water: None, rocks: Vec::new(), k_inf_m_yr: 0.0 }
    }
}

/// The realm's sea at the end of the history: its element book (moles of every element in the sea box, water included)
/// and the last epoch's row (`island::SeaRow`: the major ions per kilogram of sea water, the carbonate system).
#[derive(Clone, Debug, PartialEq)]
pub struct SeaRec {
    /// Moles of each element in the sea (`Realm::sea`).
    pub el: [i64; N_EL],
    /// Its mass, kg.
    pub kg: f64,
    /// The last epoch's row (`EpochRow::sea`): mmol per kg of sea water unless said, practical salinity.
    pub na_mmol: f64,
    pub mg_mmol: f64,
    pub ca_mmol: f64,
    pub k_mmol: f64,
    pub cl_mmol: f64,
    pub so4_mmol: f64,
    pub si_umol: f64,
    pub fe_umol: f64,
    pub dic_mmol: f64,
    pub ta_mmol: f64,
    pub ph: f64,
    pub salinity: f64,
    /// The planet's mean surface temperature at the end of the last epoch, K.
    pub t_k: f64,
}

/// The realm's rivers in the last epoch: what the rain dissolved off the land columns (`EpochRow::load`) in the water
/// that went through their soils, and the chloride of the rain's sea salt that went down the rivers.
#[derive(Clone, Debug, PartialEq)]
pub struct RiverRec {
    /// The epoch they are of.
    pub epoch: u32,
    /// Moles dissolved over the epoch: Ca, Mg, Na, K, SiO2, HCO3.
    pub load: [f64; 6],
    /// The water through the soils over the epoch, moles of H2O.
    pub water_mol: f64,
    /// The rain's chloride that ran down the rivers to the sea, mol.
    pub rain_cl_river_mol: f64,
    /// The runoff the epoch's rain saw, m/yr.
    pub runoff_m_yr: f64,
}

/// One closed basin's pan at the present (`realm::PanRow` of the last epoch).
#[derive(Clone, Debug, PartialEq)]
pub struct PanRec {
    /// The basin's lowest cell, and the chemistry columns (indices into `Strata::cols`) its evaporites were laid on.
    pub sink: u32,
    pub cols: Vec<u32>,
    /// The water the evaporation stopped with, mol H2O, and the ionic strength there, mol/kg.
    pub water_left_mol: f64,
    pub ionic: f64,
    pub ph_end: f64,
    /// What the pan kept: moles of each element in its water left (the bittern).
    pub bittern: Vec<(El, f64)>,
    /// The salts it laid in the epoch: the salt, moles.
    pub salts: Vec<(Salt, f64)>,
}

/// The ground water's density ratio: the interface between fresh and salt water stands `delta` times the table's height
/// under the sea (Ghyben-Herzberg, `chem::ground::delta_of`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GroundRec {
    pub rho_fresh: f64,
    pub rho_salt: f64,
    /// The planet's gravity, m/s2 (what turns a permeability into a conductivity; `STRATA03`).
    pub g_m_s2: f64,
}

impl GroundRec {
    pub fn delta(&self) -> f64 {
        super::chem::ground::delta_of(self.rho_fresh, self.rho_salt)
    }
}

impl Default for GroundRec {
    fn default() -> GroundRec {
        // the chemistry's own: `ground::Set::rho_w` and the book's sea density (`realm::RHO_SEA`)
        GroundRec { rho_fresh: 1000.0, rho_salt: 1030.0, g_m_s2: 9.80665 }
    }
}

/// What the realm kept beside the piles: per column (parallel to `Strata::cols`) and for the realm as a whole.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Chem {
    pub cols: Vec<ColChem>,
    /// The sea, the rivers and the closed basins' pans at the present.
    pub sea: Option<SeaRec>,
    pub rivers: Option<RiverRec>,
    pub pans: Vec<PanRec>,
    pub ground: GroundRec,
    /// MAKEUP v3: the realm's ground water over its whole 1 km map (`STRATA03`; none in a bake of an older format).
    pub maps: Option<GroundMaps>,
}

/// A realm's bake: its piles and what it kept beside them (`STRATA02`; `STRATA03` adds the ground water's rocks and maps).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Bake {
    pub strata: Strata,
    pub chem: Chem,
}

/// The file a bake is kept in: `target/planet-cache/makeup/strata-v3-<seed>-n<grid>.bin` (the v2 bake's file, `bake_path_v2`, still reads).
pub fn bake_path(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-v3-{seed}-n{grid_n}.bin"))
}

/// WIRE v2: the bake WATER TABLE v2 wrote (`strata-wt2-<seed>-n<grid>.bin`, the same format; for seed 22 its piles, waters and 1 km maps are v3's to the
/// bit, only the pass's seconds differ), and its spring points (`chem::ground::spring_points` of the realm's last pass) beside it (`-springs.txt`).
pub fn bake_path_wt2(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-wt2-{seed}-n{grid_n}.bin"))
}

pub fn spring_points_path_wt2(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-wt2-{seed}-n{grid_n}-springs.txt"))
}

/// GROUND AGREEMENT: the WATER TABLE v2 bake with the present's table on the voxels' ground (`Bake::on_voxel_ground`; `strata-ga-<seed>-n<grid>.bin`, the
/// same format), and its spring points beside it (`-springs.txt`, as `spring_points_path_wt2`'s).
pub fn bake_path_ga(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-ga-{seed}-n{grid_n}.bin"))
}

pub fn spring_points_path_ga(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-ga-{seed}-n{grid_n}-springs.txt"))
}

/// ONE GROUND: the bake of the realm steered to end on the settings' ground (`realm::Settings::one_ground`; `strata-og-<seed>-n<grid>.bin`, the same
/// format), its spring points beside it (`-springs.txt`).
pub fn bake_path_og(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-og-{seed}-n{grid_n}.bin"))
}

pub fn spring_points_path_og(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-og-{seed}-n{grid_n}-springs.txt"))
}

/// The file of the bake MAKEUP v2 made (`STRATA02`): kept, and read by the same `Bake::from_bytes`.
pub fn bake_path_v2(seed: u32, grid_n: i32) -> std::path::PathBuf {
    std::path::PathBuf::from("target/planet-cache/makeup").join(format!("strata-v2-{seed}-n{grid_n}.bin"))
}

/// How far (cells of the realm's map) the depth to the table of the nearest land cell is carried over the realm's sea for the voxels whose ground is land
/// where the realm's is sea (`Makeup::table_in`). judgment: the two histories' coasts are a few cells apart; further out there is no land table to borrow.
pub const FILL_CELLS: i32 = 12;

fn fill_depths(m: &GroundMaps) -> Vec<f32> {
    let (w, h) = (MAP_W as usize, MAP_H as usize);
    let n = m.z_m.len().min(w * h);
    let mut out = vec![f32::NAN; n];
    let mut dist = vec![i32::MAX; n];
    let mut queue = std::collections::VecDeque::new();
    for i in 0..n {
        if m.z_m[i] > 0 {
            out[i] = (f32::from(m.z_m[i]) - m.head_m[i]).max(0.0);
            dist[i] = 0;
            queue.push_back(i);
        }
    }
    while let Some(i) = queue.pop_front() {
        if dist[i] >= FILL_CELLS {
            continue;
        }
        let (x, y) = ((i % w) as i32, (i / w) as i32);
        for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= MAP_W || ny >= MAP_H {
                continue;
            }
            let j = ny as usize * w + nx as usize;
            if j < n && dist[j] == i32::MAX {
                dist[j] = dist[i] + 1;
                out[j] = out[i];
                queue.push_back(j);
            }
        }
    }
    out
}

fn bed_rec(b: &realm::Bed, area_m2: f64) -> (BedRec, BedChem) {
    (
        BedRec {
            kind: b.kind,
            meta: b.meta.is_some(),
            name: realm::bed_name(b),
            thick_m: island::thickness_m(&b.layer, area_m2),
            porosity_pm: b.layer.porosity_pm,
            grain_log2_um: b.layer.grain_log2_um,
            pore_water_mol: b.layer.pore_water,
            phases: b.layer.phases.clone(),
            glass: b.layer.glass.map(|g| g.el).unwrap_or([0; N_EL]),
        },
        BedChem { solutes: b.layer.solutes, born: b.born.min(u16::MAX as usize) as u16 },
    )
}

impl Bake {
    /// Play the chemistry realm for a seed (`Settings { grid_n, .. }`, the rest the defaults) and read what it left at
    /// the present. N = 8 is ~1,460 s wall (~6,700 CPU-s); N = 16 about a fifth of that.
    pub fn bake_n(seed: u32, grid_n: i32) -> Bake {
        use realm::{Settings, World};
        let t = std::time::Instant::now();
        let set = Settings { grid_n, ..Settings::default() };
        let world = std::sync::Arc::new(World::of_seed(seed, &set));
        let mut r = Realm::new(world, &set).expect("the realm");
        eprintln!("realm: {} columns, built in {:.1} s", r.cols.len(), t.elapsed().as_secs_f64());
        r.run().expect("the epochs");
        eprintln!("realm played in {:.0} s", t.elapsed().as_secs_f64());
        let b = Bake::of_realm(&r, seed);
        eprintln!("bake read in {:.0} s", t.elapsed().as_secs_f64());
        b
    }

    /// The N = 8 bake of a seed, as `bake_n`.
    pub fn bake(seed: u32) -> Bake {
        Bake::bake_n(seed, 8)
    }

    /// The N = 8 bake of a seed from its file (`bake_path`), played and written there if it is not.
    pub fn load_or_bake(seed: u32) -> Bake {
        let path = bake_path(seed, 8);
        if let Some(b) = std::fs::read(&path).ok().and_then(|b| Bake::from_bytes(&b)) {
            return b;
        }
        let b = Bake::bake(seed);
        let _ = std::fs::create_dir_all(path.parent().unwrap());
        std::fs::write(&path, b.to_bytes()).expect("the bake is written");
        b
    }

    /// Read a played realm: its piles (`Strata::of_realm`) and what it kept beside them.
    pub fn of_realm(r: &Realm, seed: u32) -> Bake {
        use realm::Fate;
        let area = r.set.column_km2 * 1.0e6;
        let last = r.t_next.saturating_sub(1);
        let waters = r.water.last();
        let elevs = r.elev.last();
        let sea_level = r.sea_level_m.last().copied().unwrap_or(0.0);
        let routes = r.routes.last();
        let (regoliths, soil_waters) = regoliths_of(r, last);
        let rocks = ground_bake::rocks_of(r, last);
        let cols: Vec<ColChem> = r
            .cols
            .iter()
            .enumerate()
            .map(|(ci, c)| {
                let water = waters.and_then(|w| w.get(ci)).map(|w| WaterRec { z_m: w.z_m, head_m: w.head_m, depth_m: w.depth_m, spring: w.spring, recharge_m_yr: w.recharge_m_yr, runoff_m_yr: w.runoff_m_yr });
                let elev_m = elevs.and_then(|e| e.get(ci)).copied().unwrap_or(0.0);
                let submerged = match water {
                    Some(w) => !(w.z_m > 0.0),
                    None => elev_m <= sea_level,
                };
                let drain = match routes.and_then(|rt| rt.get(ci)).map(|rt| rt.fate) {
                    Some(Fate::Sea) => Drain::Sea,
                    Some(Fate::Coast) => Drain::Coast,
                    Some(Fate::Closed) => Drain::Closed,
                    Some(Fate::Edge) => Drain::Edge,
                    None => Drain::Unknown,
                };
                ColChem {
                    beds: c.beds.iter().map(|b| bed_rec(b, area).1).collect(),
                    elev_m,
                    submerged,
                    drain,
                    water,
                    ground_mol: c.ground_mol as f64,
                    pan: c.pan.map(|m| m as f64),
                    regolith: regoliths.get(ci).cloned().flatten(),
                    soil_water: soil_waters.get(ci).copied().flatten(),
                    rocks: rocks.get(ci).cloned().unwrap_or_default(),
                    k_inf_m_yr: waters.and_then(|w| w.get(ci)).map_or(0.0, |w| w.k_inf_m_yr),
                }
            })
            .collect();
        let sea = r.rows.last().map(|row| SeaRec {
            el: r.sea,
            kg: row.sea.kg,
            na_mmol: row.sea.na_mmol,
            mg_mmol: row.sea.mg_mmol,
            ca_mmol: row.sea.ca_mmol,
            k_mmol: row.sea.k_mmol,
            cl_mmol: row.sea.cl_mmol,
            so4_mmol: row.sea.so4_mmol,
            si_umol: row.sea.si_umol,
            fe_umol: row.sea.fe_umol,
            dic_mmol: row.sea.dic_mmol,
            ta_mmol: row.sea.ta_mmol,
            ph: row.sea.ph,
            salinity: row.sea.salinity,
            t_k: row.t_k_end,
        });
        let rivers = r.rows.last().map(|row| RiverRec {
            epoch: row.t as u32,
            load: row.load.map(|m| m as f64),
            water_mol: row.water_mol as f64,
            rain_cl_river_mol: row.rain_cl_river_mol as f64,
            runoff_m_yr: row.runoff_m_per_yr,
        });
        let pans = r.rows.last().map_or_else(Vec::new, |row| {
            row.pans
                .iter()
                .map(|p| PanRec {
                    sink: p.sink,
                    cols: p.cols.iter().map(|&c| c as u32).collect(),
                    water_left_mol: p.water_left_mol as f64,
                    ionic: p.ionic,
                    ph_end: p.ph_end,
                    bittern: p.bittern.iter().map(|&(e, m)| (e, m as f64)).collect(),
                    salts: p.salts.iter().map(|s| (s.salt, s.mol as f64)).collect(),
                })
                .collect()
        });
        let ground = GroundRec { rho_fresh: r.set.ground.rho_w, g_m_s2: ground_bake::gravity_of(seed), ..GroundRec::default() };
        let maps = ground_bake::maps_of(r, seed);
        Bake { strata: Strata::of_realm(r, seed), chem: Chem { cols, sea, rivers, pans, ground, maps } }
    }

    /// What a bake holds, in words (for the bake's own report).
    pub fn summary(&self) -> String {
        let (st, ch) = (&self.strata, &self.chem);
        let beds: usize = st.cols.iter().map(|c| c.beds.len()).sum();
        let land = ch.cols.iter().filter(|c| !c.submerged).count();
        let wet = ch.cols.iter().filter(|c| c.water.is_some()).count();
        let reg = ch.cols.iter().filter(|c| c.regolith.is_some()).count();
        let salts = st.cols.iter().filter(|c| !c.salts.is_empty()).count();
        let evap = st.cols.iter().filter(|c| c.beds.iter().any(|b| b.kind == Kind::Evaporite)).count();
        let pan = ch.cols.iter().filter(|c| c.pan.iter().any(|&m| m > 0.0)).count();
        let solutes: usize = ch.cols.iter().flat_map(|c| &c.beds).filter(|b| b.solutes.iter().any(|&m| m != 0)).count();
        let closed = ch.cols.iter().filter(|c| c.drain == Drain::Closed).count();
        let mut o = format!(
            "{} columns ({land} land, {wet} with ground water, {closed} in closed basins), {beds} beds ({solutes} with pore solutes); {reg} regoliths; {salts} columns hold salts, {evap} hold evaporite beds, {pan} hold pan solutes; {} pans",
            st.cols.len(),
            ch.pans.len()
        );
        if let Some(s) = &ch.sea {
            o += &format!("\nsea: {:.3e} kg, S {:.3}, pH {:.3}, Na {:.2} Mg {:.2} Ca {:.2} K {:.2} Cl {:.2} SO4 {:.2} DIC {:.3} mmol/kg", s.kg, s.salinity, s.ph, s.na_mmol, s.mg_mmol, s.ca_mmol, s.k_mmol, s.cl_mmol, s.so4_mmol, s.dic_mmol);
        }
        if let Some(x) = &ch.rivers {
            o += &format!("\nrivers of epoch {}: load Ca {:.3e} Mg {:.3e} Na {:.3e} K {:.3e} SiO2 {:.3e} HCO3 {:.3e} mol in {:.3e} mol of water; rain chloride to the rivers {:.3e} mol", x.epoch, x.load[0], x.load[1], x.load[2], x.load[3], x.load[4], x.load[5], x.water_mol, x.rain_cl_river_mol);
        }
        o
    }

    pub fn to_bytes(&self) -> Vec<u8> {
        let mut w = W(Vec::new());
        let v3 = self.chem.maps.is_some() || self.chem.cols.iter().any(|c| !c.rocks.is_empty());
        w.0.extend_from_slice(if v3 { b"STRATA03" } else { b"STRATA02" });
        self.strata.write_body(&mut w);
        let ch = &self.chem;
        w.f64(ch.ground.rho_fresh);
        w.f64(ch.ground.rho_salt);
        w.u32(ch.cols.len() as u32);
        for c in &ch.cols {
            w.u32(c.beds.len() as u32);
            for b in &c.beds {
                for s in b.solutes {
                    w.i64(s);
                }
                w.u32(u32::from(b.born));
            }
            w.f64(c.elev_m);
            w.0.push(u8::from(c.submerged));
            w.0.push(c.drain.code());
            match c.water {
                Some(x) => {
                    w.0.push(1);
                    for v in [x.z_m, x.head_m, x.depth_m, x.recharge_m_yr, x.runoff_m_yr] {
                        w.f64(v);
                    }
                    w.0.push(u8::from(x.spring));
                }
                None => w.0.push(0),
            }
            w.f64(c.ground_mol);
            for p in c.pan {
                w.f64(p);
            }
            match &c.regolith {
                Some((b, solutes)) => {
                    w.0.push(1);
                    w.bed(b);
                    for &s in solutes {
                        w.i64(s);
                    }
                }
                None => w.0.push(0),
            }
            match c.soil_water {
                Some(x) => {
                    w.0.push(1);
                    for v in x.load {
                        w.f64(v);
                    }
                    w.f64(x.water_mol);
                }
                None => w.0.push(0),
            }
        }
        match &ch.sea {
            Some(s) => {
                w.0.push(1);
                for m in s.el {
                    w.i64(m);
                }
                for v in [s.kg, s.na_mmol, s.mg_mmol, s.ca_mmol, s.k_mmol, s.cl_mmol, s.so4_mmol, s.si_umol, s.fe_umol, s.dic_mmol, s.ta_mmol, s.ph, s.salinity, s.t_k] {
                    w.f64(v);
                }
            }
            None => w.0.push(0),
        }
        match &ch.rivers {
            Some(x) => {
                w.0.push(1);
                w.u32(x.epoch);
                for v in x.load {
                    w.f64(v);
                }
                for v in [x.water_mol, x.rain_cl_river_mol, x.runoff_m_yr] {
                    w.f64(v);
                }
            }
            None => w.0.push(0),
        }
        w.u32(ch.pans.len() as u32);
        for p in &ch.pans {
            w.u32(p.sink);
            w.u32(p.cols.len() as u32);
            for &c in &p.cols {
                w.u32(c);
            }
            for v in [p.water_left_mol, p.ionic, p.ph_end] {
                w.f64(v);
            }
            w.u32(p.bittern.len() as u32);
            for &(e, m) in &p.bittern {
                w.0.push(e as u8);
                w.f64(m);
            }
            w.u32(p.salts.len() as u32);
            for &(s, m) in &p.salts {
                w.0.push(Salt::ALL.iter().position(|&x| x == s).unwrap_or(0) as u8);
                w.f64(m);
            }
        }
        if v3 {
            // the ground water's extension: the gravity, per column its conductivity at the surface and its rocks, then the 1 km maps
            w.f64(ch.ground.g_m_s2);
            for c in &ch.cols {
                w.f64(c.k_inf_m_yr);
                ground_bake::write_rocks(&mut w, &c.rocks);
            }
            match &ch.maps {
                Some(m) => {
                    w.0.push(1);
                    ground_bake::write_maps(&mut w, m);
                }
                None => w.0.push(0),
            }
        }
        w.0
    }

    /// Read a bake (`STRATA03`, `STRATA02`). A bake of the first format (`STRATA01`: the piles only) reads with `Chem::default()`; one of
    /// the second has no rocks and no maps (`ColChem::rocks` empty, `Chem::maps` none).
    pub fn from_bytes(b: &[u8]) -> Option<Bake> {
        let (v2, v3) = match b.get(..8)? {
            b"STRATA01" => (false, false),
            b"STRATA02" => (true, false),
            b"STRATA03" => (true, true),
            _ => return None,
        };
        let mut r = Rd { b, at: 8 };
        let strata = Strata::read_body(&mut r)?;
        if !v2 {
            return Some(Bake { strata, chem: Chem::default() });
        }
        let ground = GroundRec { rho_fresh: r.f64()?, rho_salt: r.f64()?, ..GroundRec::default() };
        let n = r.u32()? as usize;
        let mut cols = Vec::with_capacity(n);
        for _ in 0..n {
            let nb = r.u32()? as usize;
            let mut beds = Vec::with_capacity(nb);
            for _ in 0..nb {
                let mut solutes = [0i64; N_EL];
                for s in solutes.iter_mut() {
                    *s = r.i64()?;
                }
                beds.push(BedChem { solutes, born: r.u32()? as u16 });
            }
            let mut c = ColChem { beds, elev_m: r.f64()?, submerged: r.u8()? != 0, drain: Drain::of_code(r.u8()?), ..ColChem::default() };
            if r.u8()? != 0 {
                let (z_m, head_m, depth_m, recharge_m_yr, runoff_m_yr) = (r.f64()?, r.f64()?, r.f64()?, r.f64()?, r.f64()?);
                c.water = Some(WaterRec { z_m, head_m, depth_m, spring: r.u8()? != 0, recharge_m_yr, runoff_m_yr });
            }
            c.ground_mol = r.f64()?;
            for p in c.pan.iter_mut() {
                *p = r.f64()?;
            }
            if r.u8()? != 0 {
                let bed = r.bed()?;
                let mut solutes = [0i64; N_EL];
                for s in solutes.iter_mut() {
                    *s = r.i64()?;
                }
                c.regolith = Some((bed, solutes));
            }
            if r.u8()? != 0 {
                let mut load = [0.0; 6];
                for x in load.iter_mut() {
                    *x = r.f64()?;
                }
                c.soil_water = Some(SoilWater { load, water_mol: r.f64()? });
            }
            cols.push(c);
        }
        let (mut sea, mut rivers, mut pans) = (None, None, Vec::new());
        if r.u8()? != 0 {
            let mut el = [0i64; N_EL];
            for m in el.iter_mut() {
                *m = r.i64()?;
            }
            let mut v = [0.0f64; 14];
            for x in v.iter_mut() {
                *x = r.f64()?;
            }
            sea = Some(SeaRec { el, kg: v[0], na_mmol: v[1], mg_mmol: v[2], ca_mmol: v[3], k_mmol: v[4], cl_mmol: v[5], so4_mmol: v[6], si_umol: v[7], fe_umol: v[8], dic_mmol: v[9], ta_mmol: v[10], ph: v[11], salinity: v[12], t_k: v[13] });
        }
        if r.u8()? != 0 {
            let epoch = r.u32()?;
            let mut load = [0.0; 6];
            for x in load.iter_mut() {
                *x = r.f64()?;
            }
            rivers = Some(RiverRec { epoch, load, water_mol: r.f64()?, rain_cl_river_mol: r.f64()?, runoff_m_yr: r.f64()? });
        }
        let np = r.u32()? as usize;
        for _ in 0..np {
            let sink = r.u32()?;
            let nc = r.u32()? as usize;
            let mut pcols = Vec::with_capacity(nc);
            for _ in 0..nc {
                pcols.push(r.u32()?);
            }
            let (water_left_mol, ionic, ph_end) = (r.f64()?, r.f64()?, r.f64()?);
            let nb = r.u32()? as usize;
            let mut bittern = Vec::with_capacity(nb);
            for _ in 0..nb {
                let e = *ELS.get(r.u8()? as usize)?;
                bittern.push((e, r.f64()?));
            }
            let nsalt = r.u32()? as usize;
            let mut salts = Vec::with_capacity(nsalt);
            for _ in 0..nsalt {
                let s = *Salt::ALL.get(r.u8()? as usize)?;
                salts.push((s, r.f64()?));
            }
            pans.push(PanRec { sink, cols: pcols, water_left_mol, ionic, ph_end, bittern, salts });
        }
        let mut maps = None;
        let mut ground = ground;
        if v3 {
            ground.g_m_s2 = r.f64()?;
            for c in cols.iter_mut() {
                c.k_inf_m_yr = r.f64()?;
                c.rocks = ground_bake::read_rocks(&mut r)?;
            }
            if r.u8()? != 0 {
                maps = Some(ground_bake::read_maps(&mut r)?);
            }
        }
        Some(Bake { strata, chem: Chem { cols, sea, rivers, pans, ground, maps } })
    }
}

impl Strata {
    /// Read a played realm's piles.
    pub fn of_realm(r: &Realm, seed: u32) -> Strata {
        let area = r.set.column_km2 * 1.0e6;
        let cols = r
            .cols
            .iter()
            .map(|c| {
                let beds = c.beds.iter().map(|b| bed_rec(b, area).0).collect();
                let gems = c.finds.iter().filter(|f| f.verdict == gems::Verdict::Saturated).map(|f| (f.gem, f.mol, f.depth_km)).collect();
                ColRec { at: c.at, beds, ore: c.ore.map(|m| m as f64), salts: c.minerals.clone(), gems }
            })
            .collect();
        Strata { seed, grid_n: r.set.grid_n, area_m2: area, cols }
    }

    /// The piles as a file of the first format (`STRATA01`): what `planet_film`'s bake and others read.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut w = W(Vec::new());
        w.0.extend_from_slice(b"STRATA01");
        self.write_body(&mut w);
        w.0
    }

    /// Read the piles from a file of either format (the second's waters are `Bake::from_bytes`').
    pub fn from_bytes(b: &[u8]) -> Option<Strata> {
        match b.get(..8)? {
            b"STRATA01" | b"STRATA02" | b"STRATA03" => Strata::read_body(&mut Rd { b, at: 8 }),
            _ => None,
        }
    }

    fn write_body(&self, w: &mut W) {
        w.u32(self.seed);
        w.i32(self.grid_n);
        w.f64(self.area_m2);
        w.u32(self.cols.len() as u32);
        for c in &self.cols {
            w.i32(c.at.0);
            w.i32(c.at.1);
            w.u32(c.beds.len() as u32);
            for b in &c.beds {
                w.bed(b);
            }
            for o in c.ore {
                w.f64(o);
            }
            w.u32(c.salts.len() as u32);
            for &(s, m) in &c.salts {
                w.0.push(Salt::ALL.iter().position(|&x| x == s).unwrap_or(0) as u8);
                w.i64(m);
            }
            w.u32(c.gems.len() as u32);
            for &(g, m, d) in &c.gems {
                w.0.push(gems::GEMS.iter().position(|&x| x == g).unwrap_or(0) as u8);
                w.i64(m);
                w.f64(d);
            }
        }
    }

    fn read_body(r: &mut Rd) -> Option<Strata> {
        let seed = r.u32()?;
        let grid_n = r.i32()?;
        let area_m2 = r.f64()?;
        let n = r.u32()? as usize;
        let mut cols = Vec::with_capacity(n);
        for _ in 0..n {
            let at = (r.i32()?, r.i32()?);
            let nb = r.u32()? as usize;
            let mut beds = Vec::with_capacity(nb);
            for _ in 0..nb {
                beds.push(r.bed()?);
            }
            let mut ore = [0.0; N_EL];
            for o in ore.iter_mut() {
                *o = r.f64()?;
            }
            let ns = r.u32()? as usize;
            let mut salts = Vec::with_capacity(ns);
            for _ in 0..ns {
                let s = *Salt::ALL.get(r.u8()? as usize)?;
                salts.push((s, r.i64()?));
            }
            let ng = r.u32()? as usize;
            let mut gems_v = Vec::with_capacity(ng);
            for _ in 0..ng {
                let g = *gems::GEMS.get(r.u8()? as usize)?;
                gems_v.push((g, r.i64()?, r.f64()?));
            }
            cols.push(ColRec { at, beds, ore, salts, gems: gems_v });
        }
        Some(Strata { seed, grid_n, area_m2, cols })
    }
}

/// The weathered top of every land column of a played realm, by the realm's own weathering (`chem::denude`): one more
/// short run of the rain on the column's present pile, under the last epoch's climate and the column's own rate of
/// denudation at the epoch's end, and the first slab it strips (the soil's own rock, with the secondary phases the soil
/// made of it, the glass and the pore fluid it kept) is the column's regolith. The sea columns have none; a column whose
/// run fails (or whose pile is bare) has none either (the caller's fallback is a marked judgment).
///
/// judgment: the run is one twentieth of an epoch (the soil of a slab does not depend on the years: they set how many
/// slabs go), so that it costs about a twentieth of the epoch's own weathering.
fn regoliths_of(r: &Realm, last: usize) -> (Vec<Option<(BedRec, [i64; N_EL])>>, Vec<Option<SoilWater>>) {
    use super::chem::denude::{self, Climate};
    use std::sync::atomic::{AtomicUsize, Ordering};
    let n = r.cols.len();
    let area = r.set.column_km2 * 1.0e6;
    let mut out: Vec<Option<(BedRec, [i64; N_EL])>> = vec![None; n];
    let mut waters_out: Vec<Option<SoilWater>> = vec![None; n];
    if r.t_next == 0 || r.rows.is_empty() {
        return (out, waters_out);
    }
    let waters = r.water.last();
    let land: Vec<bool> = (0..n).map(|c| waters.and_then(|w| w.get(c)).map_or(false, |w| w.z_m > 0.0)).collect();
    let runoff = |c: usize| r.runoff_of(c, last);
    let climate = |runoff: f64| -> Climate {
        let base = Climate::of_thermostat(&r.carbon.th, runoff, r.set.soil_excess_atm);
        match &r.land_zone {
            Some(z) => Climate::seasonal(z.warm_frac, z.warm_mean_k, z.cold_mean_k, runoff, base.p_co2_atm),
            None => base,
        }
    };
    let years = r.set.epoch_years / 20.0;
    let next = AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map_or(4, |p| p.get()).min(24);
    let results: Vec<std::sync::Mutex<(Option<(BedRec, [i64; N_EL])>, Option<SoilWater>)>> = (0..n).map(|_| std::sync::Mutex::new((None, None))).collect();
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let c = next.fetch_add(1, Ordering::Relaxed);
                if c >= n {
                    break;
                }
                if !land[c] || r.cols[c].beds.is_empty() {
                    continue;
                }
                let mut stack: Vec<_> = r.cols[c].beds.iter().map(|b| b.layer.clone()).collect();
                let e = r.iso_path_cut(c, last, None).e_m_yr.last().copied().unwrap_or(0.0);
                if !(e > 0.0 && e.is_finite()) {
                    continue;
                }
                let Ok(d) = denude::denude_at_rate(&mut stack, area, years, &climate(runoff(c)), e, None, &r.set.denude) else { continue };
                // the water that went through the soil, and what it carried off
                if d.water_mol > 0 {
                    let sol = |el: El| d.solute_moles[el as usize] as f64;
                    results[c].lock().unwrap().1 = Some(SoilWater { load: [sol(El::Ca), sol(El::Mg), sol(El::Na), sol(El::K), sol(El::Si), d.hco3_mol as f64], water_mol: d.water_mol as f64 });
                }
                // the slabs the stripping took, top first: the soil is the first with anything in it and the ones under it down to the
                // soil's own depth, poured into one (the top of a pile can be a sliver of a bed, a layer with no moles at all)
                let mut top: Option<super::chem::layer::Layer> = None;
                let mut cum = 0.0;
                for l in d.eroded {
                    if l.phases.is_empty() && l.glass.is_none() {
                        continue;
                    }
                    if top.is_some() && cum >= d.soil_end_m {
                        break;
                    }
                    cum += island::thickness_m(&l, area);
                    match top.as_mut() {
                        None => top = Some(l),
                        Some(t) => {
                            for &(p, n) in &l.phases {
                                let _ = t.add(p, n);
                            }
                            if let Some(g) = &l.glass {
                                let _ = t.add_glass(g);
                            }
                            t.pore_water += l.pore_water;
                            for i in 0..N_EL {
                                t.solutes[i] += l.solutes[i];
                            }
                        }
                    }
                }
                let Some(top) = top else { continue };
                let bed = realm::Bed { layer: top, kind: Kind::Regolith, born: last, meta: None, no_assemblage: None };
                let (mut rec, chem) = bed_rec(&bed, area);
                if d.soil_end_m > 0.0 {
                    rec.thick_m = d.soil_end_m;
                }
                results[c].lock().unwrap().0 = Some((rec, chem.solutes));
            });
        }
    });
    for (c, m) in results.into_iter().enumerate() {
        let (reg, wat) = m.into_inner().unwrap();
        out[c] = reg;
        waters_out[c] = wat;
    }
    (out, waters_out)
}

struct W(Vec<u8>);
impl W {
    fn u32(&mut self, v: u32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn i32(&mut self, v: i32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn i64(&mut self, v: i64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn f64(&mut self, v: f64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn str(&mut self, s: &str) {
        self.u32(s.len() as u32);
        self.0.extend_from_slice(s.as_bytes());
    }
    fn bed(&mut self, b: &BedRec) {
        self.0.push(kind_ix(b.kind));
        self.0.push(u8::from(b.meta));
        self.str(&b.name);
        self.f64(b.thick_m);
        self.u32(u32::from(b.porosity_pm));
        self.0.push(b.grain_log2_um as u8);
        self.i64(b.pore_water_mol);
        self.u32(b.phases.len() as u32);
        for &(p, m) in &b.phases {
            self.0.push(p as u8);
            self.i64(m);
        }
        for g in b.glass {
            self.i64(g);
        }
    }
}

struct Rd<'a> {
    b: &'a [u8],
    at: usize,
}
impl Rd<'_> {
    fn take<const K: usize>(&mut self) -> Option<[u8; K]> {
        let s = self.b.get(self.at..self.at + K)?;
        self.at += K;
        s.try_into().ok()
    }
    fn u8(&mut self) -> Option<u8> {
        Some(self.take::<1>()?[0])
    }
    fn u32(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(self.take()?))
    }
    fn i32(&mut self) -> Option<i32> {
        Some(i32::from_le_bytes(self.take()?))
    }
    fn i64(&mut self) -> Option<i64> {
        Some(i64::from_le_bytes(self.take()?))
    }
    fn f64(&mut self) -> Option<f64> {
        Some(f64::from_le_bytes(self.take()?))
    }
    fn str(&mut self) -> Option<String> {
        let n = self.u32()? as usize;
        let s = self.b.get(self.at..self.at + n)?;
        self.at += n;
        String::from_utf8(s.to_vec()).ok()
    }
    fn bed(&mut self) -> Option<BedRec> {
        let kind = *KINDS.get(self.u8()? as usize)?;
        let meta = self.u8()? != 0;
        let name = self.str()?;
        let thick_m = self.f64()?;
        let porosity_pm = self.u32()? as u16;
        let grain_log2_um = self.u8()? as i8;
        let pore_water_mol = self.i64()?;
        let np = self.u32()? as usize;
        let mut phases = Vec::with_capacity(np);
        for _ in 0..np {
            let code = self.u8()?;
            let p = *PHASES.iter().find(|&&p| p as u8 == code)?;
            phases.push((p, self.i64()?));
        }
        let mut glass = [0i64; N_EL];
        for g in glass.iter_mut() {
            *g = self.i64()?;
        }
        Some(BedRec { kind, meta, name, thick_m, porosity_pm, grain_log2_um, pore_water_mol, phases, glass })
    }
}

// ───────────────────────── level 3: minerals ─────────────────────────

/// The minerals of the deep the chemistry's table does not hold (high pressure), and the core's metal. Their formulas are the Mg
/// end-members (the iron of the seed's mantle is carried by the table's phases of the Fe end-members' formulas: `mantle_modes`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Deep {
    /// (Mg,Fe)2SiO4 of the transition zone's top (beta) and bottom (gamma).
    Wadsleyite,
    Ringwoodite,
    /// Garnet with pyroxene dissolved in it, Mg3(MgSi)Si3O12.
    Majorite,
    /// (Mg,Fe)SiO3 perovskite, the lower mantle's bulk.
    Bridgmanite,
    /// (Mg,Fe)O.
    Ferropericlase,
    /// CaSiO3 perovskite.
    CaPerovskite,
    /// The core's iron-nickel with its light elements (its composition is the comp's own elements).
    Alloy,
}

impl Deep {
    pub fn name(self) -> &'static str {
        match self {
            Deep::Wadsleyite => "wadsleyite",
            Deep::Ringwoodite => "ringwoodite",
            Deep::Majorite => "majorite",
            Deep::Bridgmanite => "bridgmanite",
            Deep::Ferropericlase => "ferropericlase",
            Deep::CaPerovskite => "calcium perovskite",
            Deep::Alloy => "iron-nickel alloy",
        }
    }
}

/// Anything a composition is made of: the next level down from a voxel's composition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mineral {
    /// A phase of the chemistry's table (ds62 / LLNL formulas: `phase::formula`).
    Phase(Phase),
    /// Volcanic glass: its elements are the composition's `glass_el`.
    Glass,
    /// A basin's salt (`brine::Salt::elements`).
    Salt(Salt),
    /// A gem a melt crystallised (`gems::Gem::formula`).
    Gem(Gem),
    Deep(Deep),
    /// Water: pore water, a lake, the sea (its solutes are the composition's elements beyond H2O).
    Water,
    /// The ore record's metals, carried in veins as they are (elements only: the composition's `trace_el`).
    Trace,
    /// The air's gases (the composition's elements).
    Gas,
}

impl Mineral {
    pub fn name(self) -> String {
        match self {
            Mineral::Phase(p) => phase::name(p).to_string(),
            Mineral::Glass => "volcanic glass".into(),
            Mineral::Salt(s) => s.name().to_string(),
            Mineral::Gem(g) => g.name().to_string(),
            Mineral::Deep(d) => d.name().to_string(),
            Mineral::Water => "water".into(),
            Mineral::Trace => "trace elements".into(),
            Mineral::Gas => "air".into(),
        }
    }

    /// Its formula as whole atoms per formula unit, where it has a fixed one.
    pub fn formula(self) -> Option<Vec<(El, i64)>> {
        match self {
            Mineral::Phase(p) => Some(phase::formula(p).iter().map(|&(e, n)| (e, i64::from(n))).collect()),
            Mineral::Salt(s) => Some(s.elements()),
            Mineral::Gem(g) => Some(g.formula().to_vec()),
            Mineral::Water => Some(vec![(El::H, 2), (El::O, 1)]),
            Mineral::Deep(d) => match d {
                // the Mg end-members (the iron the seed's mantle holds is in the phases of the Fe end-members' formulas
                // beside them, `mantle_modes`)
                Deep::Wadsleyite | Deep::Ringwoodite => Some(vec![(El::Mg, 2), (El::Si, 1), (El::O, 4)]),
                Deep::Majorite => Some(vec![(El::Mg, 4), (El::Si, 4), (El::O, 12)]),
                Deep::Bridgmanite => Some(vec![(El::Mg, 1), (El::Si, 1), (El::O, 3)]),
                Deep::Ferropericlase => Some(vec![(El::Mg, 1), (El::O, 1)]),
                Deep::CaPerovskite => Some(vec![(El::Ca, 1), (El::Si, 1), (El::O, 3)]),
                Deep::Alloy => None,
            },
            Mineral::Glass | Mineral::Trace | Mineral::Gas => None,
        }
    }

    /// Grams per mole of formula units, where it has a formula.
    pub fn molar_mass(self) -> Option<f64> {
        let f = self.formula()?;
        Some(f.iter().map(|&(e, n)| phase::atomic_weight(e).unwrap_or(0.0) * n as f64).sum())
    }
}

// ───────────────────────── level 2: compositions ─────────────────────────

pub type CompId = u16;

/// Where a composition came from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Source {
    /// A bed of a chemistry column (index into `Strata::cols`, bed index), dry or with its pores full of the ground water. Two
    /// indices are not a piled bed: bed `REGOLITH_BED` is the column's weathered top (`ColChem::regolith`), and column
    /// `REALM_WATER` is no column but the realm's own sea (bed `REALM_SEA`) or rivers (`REALM_RIVERS`): `Makeup::provenance`
    /// tells them apart from a column's bed.
    Bed(u32, u16),
    /// The mass-weighted mean of every bed of one rock over the realm.
    RealmMean(Rock),
    /// A vein through a column's igneous beds: its ore record concentrated (column index).
    Lode(u32),
    /// A gem pocket in a column's granite (column index).
    Pocket(u32),
    /// A layer of the deep, from the seed's own mantle and core.
    Deep,
    /// A judgment (no chemistry holds it): marked so.
    Judgment,
}

/// One composition: what a voxel of it is made of, per kilogram.
#[derive(Clone, Debug)]
pub struct Comp {
    pub name: String,
    /// The voxel class it belongs to.
    pub mat: Mat,
    pub source: Source,
    /// Mass fractions of its minerals, largest first (they sum to one).
    pub minerals: Vec<(Mineral, f64)>,
    /// Mass fractions of its elements (they sum to one): the minerals' formulas, the glass, the water's solutes, the traces.
    pub el: [f64; N_EL],
    /// The glass's own element mass fractions (for `Mineral::Glass`), and the ore metals' (for `Mineral::Trace`).
    pub glass_el: [f64; N_EL],
    pub trace_el: [f64; N_EL],
    /// Bulk density, kg/m3: the whole weight, solids and what is in the pores (empty for a dry composition, the ground water for
    /// a wet one), and the porosity.
    pub density: f64,
    pub porosity: f64,
}

/// A haul: what a mass of a composition gives, in kilograms.
#[derive(Clone, Debug)]
pub struct Haul {
    pub minerals: Vec<(Mineral, f64)>,
    pub elements: [f64; N_EL],
}

impl Comp {
    /// What `kg` of it is: kilograms of each mineral and of each element.
    pub fn take(&self, kg: f64) -> Haul {
        Haul { minerals: self.minerals.iter().map(|&(m, f)| (m, f * kg)).collect(), elements: self.el.map(|f| f * kg) }
    }

    /// The mass of one voxel of `edge_m`, kg.
    pub fn voxel_kg(&self, edge_m: f64) -> f64 {
        self.density * edge_m * edge_m * edge_m
    }

    /// The water in one voxel of `edge_m`, kg: the pores' water (and what is dissolved in it) of a wet composition, the sea's or
    /// a lake's whole mass for a water.
    pub fn water_kg(&self, edge_m: f64) -> f64 {
        self.mineral(Mineral::Water) * self.voxel_kg(edge_m)
    }

    /// Mass fraction of an element.
    pub fn frac(&self, e: El) -> f64 {
        self.el[e as usize]
    }

    /// Mass fraction of a mineral.
    pub fn mineral(&self, m: Mineral) -> f64 {
        self.minerals.iter().filter(|x| x.0 == m).map(|x| x.1).sum()
    }
}

/// Grams of each element in a formula unit count.
fn add_formula(el: &mut [f64; N_EL], f: &[(El, i64)], mol: f64) {
    for &(e, n) in f {
        el[e as usize] += mol * n as f64 * phase::atomic_weight(e).unwrap_or(0.0);
    }
}

fn normalise(v: &mut [f64; N_EL]) -> f64 {
    let t: f64 = v.iter().sum();
    if t > 0.0 {
        for x in v.iter_mut() {
            *x /= t;
        }
    }
    t
}

/// Molar mass of water, g/mol.
const M_H2O: f64 = 18.015;

/// The density a solution has over water's: IAPWS R13-08 Table 8, a): seawater of normal salinity (S_n = 0.035 165 04 kg/kg) at
/// 273.15 K and 101 325 Pa is 0.102 810 720 x 10^4 kg/m3 and water there 0.999 843 086 x 10^3, so a kilogram of dissolved salt
/// per kilogram of solution raises the density by (1028.107 20 - 999.843 086) / 0.035 165 04 = 803.8 kg/m3 (`source notes:
/// makeup-water.md`). judgment: that slope for every solution, at every temperature (at 10 C the true slope is 3 % lower, at a
/// halite brine's 26 % it is within 1 % of the slope read at 3.5 %).
pub const SOLUTE_DENSITY_SLOPE: f64 = (1028.107_20 - 999.843_086) / 0.035_165_04;

/// An evaporite's bulk density where the phase table has none (a salt of the soda lakes: trona 2.14, nahcolite 2.2,
/// glauberite 2.78 g/cm3, halite 2.17, gypsum 2.31). judgment: 2.2 g/cm3.
pub const SALT_DENSITY_G_CM3: f64 = 2.2;

/// A water that can fill pores: the sea, the rivers' fresh water, a closed basin's brine. Its elements are those of the
/// solution (water and what is dissolved in it, as the chemistry's element book holds them); its minerals are `Water`.
#[derive(Clone, Debug)]
pub struct Fluid {
    pub name: String,
    /// Mass fractions of the elements of the solution (sum one).
    pub el: [f64; N_EL],
    /// Kilograms per cubic metre.
    pub density: f64,
    /// Mass fraction dissolved (not H2O).
    pub dissolved: f64,
}

impl Fluid {
    /// A solution from the moles of each element in it, `water_mol` of them water (the rest of the H and O are the
    /// solutes').
    pub fn of_moles(name: &str, mol: &[f64; N_EL], water_mol: f64) -> Fluid {
        let mut g = [0.0; N_EL];
        for i in 0..N_EL {
            g[i] = mol[i].max(0.0) * phase::atomic_weight(ELS[i]).unwrap_or(0.0);
        }
        let total: f64 = g.iter().sum();
        let water_g = (water_mol * M_H2O).min(total);
        let dissolved = if total > 0.0 { 1.0 - water_g / total } else { 0.0 };
        let mut el = g;
        normalise(&mut el);
        Fluid { name: name.to_string(), el, density: 1000.0 + SOLUTE_DENSITY_SLOPE * dissolved, dissolved }
    }

    /// Fresh-water density at zero salt: the chemistry's ground water's (`ground::Set::rho_w`).
    fn with_fresh_density(mut self, rho_fresh: f64) -> Fluid {
        self.density = rho_fresh + SOLUTE_DENSITY_SLOPE * self.dissolved;
        self
    }
}

/// What a bed's pores hold below the water table: the water it is filled with, or nothing (dry, an air whose mass is under
/// 0.04 % of the rock's and is left out).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pores {
    Dry,
    /// The rivers' water: rain that soaked in (above the interface of the ground water's own fresh lens).
    Fresh,
    /// The sea's water: under the sea floor, and under the lens's interface.
    Sea,
    /// A closed basin's bittern (the brine of the pan's last water).
    Brine,
}

/// A bed as a composition (the bed's solids: its phases, glass, salts and ore metals; its own pore fluid as the chemistry kept it,
/// dissolved elements and water): the DRY rock, its pores empty (`wet_of` fills them). `ore_g` adds the column's ore metals spread
/// through it (grams of each element).
///
/// It is the bed's composition over `area_m2` of the column's sample, with the column's `salts` (held by their formulas) among
/// its solids. Per cubic metre of the bed: its solids have the mass of their molar volumes less the pores (the porosity), and
/// the bed's own record of pore fluid (`solutes`, `BedChem::solutes`, and `pore_water_mol`, over `thick_m x area_m2`) is added.
/// The result is made fractions of the whole (minerals and elements sum to one), its density the sum. (A one-square-kilometre
/// shorthand, `comp_of_bed`, stood beside it: nothing called it but two tests, which now hold it themselves.)
fn comp_of_bed_in(b: &BedRec, area_m2: f64, mat: Mat, source: Source, ore_g: Option<&[f64; N_EL]>, salts: &[(Salt, i64)], solutes: Option<&[i64; N_EL]>) -> Comp {
    let mut minerals: Vec<(Mineral, f64)> = Vec::new();
    let mut el = [0.0f64; N_EL];
    let mut solid_g = 0.0;
    let mut solid_cm3 = 0.0;
    for &(p, mol) in &b.phases {
        let m = Mineral::Phase(p);
        let g = mol as f64 * phase::molar_mass(p);
        add_formula(&mut el, &m.formula().unwrap_or_default(), mol as f64);
        minerals.push((m, g));
        solid_g += g;
        // judgment: a phase without a molar volume in the tables at 2,700 kg/m3
        solid_cm3 += g / phase::density(p).unwrap_or(2.7);
    }
    for &(s, mol) in salts {
        let m = Mineral::Salt(s);
        let g = mol as f64 * m.molar_mass().unwrap_or(100.0);
        add_formula(&mut el, &m.formula().unwrap_or_default(), mol as f64);
        match minerals.iter_mut().find(|x| x.0 == m) {
            Some(x) => x.1 += g,
            None => minerals.push((m, g)),
        }
        solid_g += g;
        solid_cm3 += g / SALT_DENSITY_G_CM3;
    }
    let mut glass_el = [0.0f64; N_EL];
    let mut glass_g = 0.0;
    for (i, &mol) in b.glass.iter().enumerate() {
        let g = mol as f64 * phase::atomic_weight(ELS[i]).unwrap_or(0.0);
        glass_el[i] += g;
        el[i] += g;
        glass_g += g;
    }
    if glass_g > 0.0 {
        minerals.push((Mineral::Glass, glass_g));
        normalise(&mut glass_el);
        solid_g += glass_g;
        // judgment: basaltic glass ~2,700 kg/m3
        solid_cm3 += glass_g / 2.7;
    }
    let mut trace_el = [0.0f64; N_EL];
    if let Some(o) = ore_g {
        let tg: f64 = o.iter().sum();
        if tg > 0.0 {
            for i in 0..N_EL {
                trace_el[i] = o[i];
                el[i] += o[i];
            }
            normalise(&mut trace_el);
            minerals.push((Mineral::Trace, tg));
            solid_g += tg;
            solid_cm3 += tg / 5.0;
        }
    }
    // per cubic metre of bed: the solids' kilograms are their molar volumes' density less the pores
    let porosity = f64::from(b.porosity_pm) / 1000.0;
    let rho_solid = if solid_cm3 > 0.0 { solid_g / solid_cm3 * 1000.0 } else { 2700.0 };
    let k = if solid_g > 0.0 { rho_solid * (1.0 - porosity) / solid_g } else { 0.0 };
    for m in minerals.iter_mut() {
        m.1 *= k;
    }
    for x in el.iter_mut() {
        *x *= k;
    }
    // the bed's own pore fluid, kilograms per cubic metre of bed (the realm's sample is `thick_m x area_m2`)
    let vol = b.thick_m * area_m2;
    let per_m3 = if vol > 0.0 { 1.0e-3 / vol } else { 0.0 };
    let mut own_el = [0.0f64; N_EL];
    for i in 0..N_EL {
        own_el[i] = solutes.map_or(0, |s| s[i]) as f64 * phase::atomic_weight(ELS[i]).unwrap_or(0.0) * per_m3;
    }
    let own_water_kg = b.pore_water_mol as f64 * M_H2O * per_m3;
    // dry: the pores hold only what the chemistry kept in them
    if own_water_kg > 0.0 {
        own_el[El::H as usize] += own_water_kg * 2.0 * phase::atomic_weight(El::H).unwrap_or(1.008) / M_H2O;
        own_el[El::O as usize] += own_water_kg * phase::atomic_weight(El::O).unwrap_or(15.999) / M_H2O;
    }
    let water_kg: f64 = own_el.iter().sum();
    for i in 0..N_EL {
        el[i] += own_el[i];
    }
    if water_kg > 0.0 {
        minerals.push((Mineral::Water, water_kg));
    }
    let total: f64 = minerals.iter().map(|m| m.1).sum();
    for m in minerals.iter_mut() {
        m.1 /= total.max(1e-300);
    }
    minerals.sort_by(|a, c| c.1.total_cmp(&a.1));
    normalise(&mut el);
    Comp { name: b.name.clone(), mat, source, minerals, el, glass_el, trace_el, density: total, porosity }
}

// ───────────────────────── which of the 18 rocks a bed is ─────────────────────────

/// SiO2 wt% of a bed's solids (from its Si).
fn sio2_wt(c: &Comp) -> f64 {
    c.frac(El::Si) * 60.084 / 28.085 * 100.0
}

/// The voxels' rock a chemistry bed is (judgment: the classing below, by the bed's kind, burial, grain and chemistry;
/// `None` for regolith, which is its own voxel material).
pub fn rock_of(b: &BedRec, c: &Comp) -> Option<Rock> {
    let si = sio2_wt(c);
    let fe = (c.frac(El::Fe) * 71.844 / 55.845) * 100.0;
    let carb = c.mineral(Mineral::Phase(Phase::Calcite)) + c.mineral(Mineral::Phase(Phase::Aragonite)) + c.mineral(Mineral::Phase(Phase::Dolomite));
    let organic = c.mineral(Mineral::Phase(Phase::Organic));
    if organic > 0.5 {
        return Some(if b.meta { Rock::Coal } else { Rock::Peat });
    }
    Some(match b.kind {
        Kind::Regolith => return None,
        Kind::Evaporite => Rock::Salt,
        Kind::Carbonate => {
            if b.meta {
                Rock::Marble
            } else if b.grain_log2_um <= 3 && b.porosity_pm >= 300 {
                Rock::Chalk
            } else {
                Rock::Limestone
            }
        }
        Kind::Clastic => {
            if carb > 0.5 {
                if b.meta { Rock::Marble } else { Rock::Limestone }
            } else if fe > 20.0 {
                Rock::Ironstone
            } else if b.grain_log2_um >= 11 {
                Rock::Breccia
            } else if b.grain_log2_um >= 6 {
                if b.meta { Rock::Quartzite } else { Rock::Sandstone }
            } else if b.meta {
                if si > 60.0 { Rock::Schist } else { Rock::Slate }
            } else {
                Rock::Shale
            }
        }
        Kind::Hyaloclastite => Rock::Tuff,
        Kind::Flow | Kind::Pillow => {
            if si >= 57.0 {
                Rock::Tuff
            } else if b.kind == Kind::Pillow {
                Rock::Seafloor
            } else {
                Rock::Basalt
            }
        }
        Kind::Cumulate => Rock::Seafloor,
        Kind::Intrusive | Kind::Basement => {
            if b.meta {
                if si >= 57.0 { Rock::Gneiss } else { Rock::Schist }
            } else if si >= 63.0 {
                Rock::Granite
            } else if b.kind == Kind::Basement {
                Rock::Gneiss
            } else {
                Rock::Basalt
            }
        }
    })
}

// ───────────────────────── level 1 -> 2: the voxels' compositions ─────────────────────────

/// A composition with its pore-filled variants: dry, and the pores full of the fresh water, the sea, a basin's brine (`Pores`'
/// wet kinds, in that order). A kind a composition has none of is the nearest it has.
#[derive(Clone, Copy, Debug)]
struct Wets {
    dry: CompId,
    wet: [CompId; 3],
    /// MAKEUP v3: where the banded variants are (`Makeup::band_tab`); `NO_BANDS` where the column has no ground-water profile.
    bx: u32,
}

/// `Wets::bx` of a composition with no banded variants.
const NO_BANDS: u32 = u32::MAX;

/// The banded wet variants of one composition: from band `b0`, per band, the compositions with the pores full of the fresh water, the sea, a brine.
#[derive(Clone, Debug)]
struct BandTab {
    b0: u8,
    ids: Vec<[CompId; 3]>,
}

impl Wets {
    fn pick(&self, p: Pores) -> CompId {
        match p {
            Pores::Dry => self.dry,
            Pores::Fresh => self.wet[0],
            Pores::Sea => self.wet[1],
            Pores::Brine => self.wet[2],
        }
    }
}

/// One bed of a column's index: its depth span from the column's top (m) and its compositions.
#[derive(Clone, Copy, Debug)]
struct BedIx {
    top: f64,
    bot: f64,
    w: Wets,
}

/// Where a column's water table stands and what fills the rock under it (the chemistry's own ground water,
/// `chem::ground`, at the end of the last epoch).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Table {
    /// The depth of the table under the ground, m (0: at the ground: a spring, a seep or the sea floor).
    pub depth_m: f64,
    /// The depth under the ground at which the fresh water of the rain gives way to salt water, m: the Ghyben-Herzberg
    /// interface, `delta` times the table's height under the sea (`Strata::ground`); infinity where no salt water is in reach.
    pub salt_below_m: f64,
    /// The water under the interface: the sea, or a closed basin's brine.
    pub salt: Pores,
    /// The table stands at the ground (a spring).
    pub spring: bool,
}

impl Table {
    /// What fills the pores at a depth under the ground, m.
    pub fn pores_at(&self, depth_m: f64) -> Pores {
        if depth_m < self.depth_m {
            Pores::Dry
        } else if depth_m < self.salt_below_m {
            Pores::Fresh
        } else {
            self.salt
        }
    }
}

/// What stands over a voxel's column as far as its pores go (`Makeup::comp_in`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Wet {
    /// The chemistry column's own water table (`Table`): the rock is wet from the table down, dry above.
    Table,
    /// Water stands over the ground (a sea, a lake, a river: the voxel column's `water_mat`): the pores are full from the
    /// ground down, of that water's kind (the sea's water under the sea, fresh water under a lake).
    Under(Mat),
}

/// One chemistry column's candidates for each rock, and its water.
#[derive(Clone, Debug, Default)]
struct ColIx {
    at: (i32, i32),
    by_rock: Vec<Vec<BedIx>>,
    /// Every rock bed of the column, whatever its rock: the chemistry's own pile.
    all: Vec<BedIx>,
    regolith: Option<Wets>,
    sand: Option<Wets>,
    /// The vein composition of its igneous beds and their depth span; the vein share of the host's volume.
    lode: Option<(CompId, f64, f64)>,
    /// Its gem pockets: composition, depth (m) and how many pockets a cubic kilometre of host holds.
    pockets: Vec<(CompId, f64, f64)>,
    table: Option<Table>,
    /// MAKEUP v3: the column's ground water in bands (`aquifer::ColAq`); none in a bake of an older format.
    aq: Option<ColAq>,
}

/// How far (m) from a voxel's depth the column's bed of the voxel's own rock may lie and still be taken; past it the
/// column's bed at the voxel's depth is (judgment).
pub const SAME_ROCK_M: f64 = 250.0;

/// The share of an igneous host's volume its veins take (judgment: a stockwork's order).
pub const VEIN_SHARE: f64 = 0.01;
/// A vein's half width, m, and the spacing of the vein sets, m (judgment).
pub const VEIN_HALF_M: f64 = 0.6;
pub const VEIN_CELL_M: f64 = 60.0;
/// A gem pocket's radius, m, and the half height of the depth band they sit in round their find's depth, m (judgment).
pub const POCKET_R_M: f64 = 1.5;
pub const POCKET_BAND_M: f64 = 150.0;

/// The bed index `Source::Bed` carries for a column's weathered top (its regolith, `ColRec::regolith`), which is not one of
/// its piled beds; and the column index it carries for a water of the realm as a whole (`REALM_SEA`, `REALM_RIVERS`: the sea and
/// the rivers belong to no one column).
pub const REGOLITH_BED: u16 = u16::MAX;
pub const REALM_WATER: u32 = u32::MAX;
pub const REALM_SEA: u16 = 0;
pub const REALM_RIVERS: u16 = 1;

/// Where a composition's chemistry came from, finer than `Source`: the question "is it the world's own?".
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Provenance {
    /// A bed of a column as the chemistry piled it (column, bed); `Salts` the salts of a closed basin's pan, held by their
    /// formulas, on that column (a bed of their own where the column has no evaporite bed).
    Bed(u32, u16),
    Salts(u32),
    /// A column's weathered top (the chemistry's own weathering of its present pile).
    Weathered(u32),
    /// A bed (or a weathered top) with its pores full of the ground water of a kind (`Pores`).
    Wet(u32, u16, Pores),
    /// The sea, the rivers' water, a closed basin's bittern (column): the chemistry's own waters at the present.
    RealmSea,
    RealmRivers,
    Brine(u32),
    /// The mean of a rock over the realm; a vein; a gem pocket.
    Mean(Rock),
    Vein(u32),
    Pocket(u32),
    /// A layer of the deep, from the seed's own mantle and core.
    Deep,
    /// A judgment: no chemistry of the seed holds it (textbook modes, air, the fallbacks of a bake without waters).
    Judgment,
    /// REACT v2: made in play out of the world's compositions (a reaction's product, a mixture: `Makeup::register_made`).
    Made,
}

impl Provenance {
    /// The chemistry of the seed made it (everything but a judgment).
    pub fn is_the_worlds(&self) -> bool {
        !matches!(self, Provenance::Judgment)
    }
}

/// A composition's name that outlives a re-bake: what it IS, not where the bake happened to put it. A `CompId` is a position in
/// `Makeup::comps`, which a re-bake (another column, a changed pile) renumbers; a `CompKey` is made of what the composition is
/// made of (a column by its map cell and not its index in the bake, a bed by its place in the column's pile and its name, a
/// rock by its name), so a saved edit that names a composition by its key finds it again in any bake that still has it
/// (`Makeup::key`, `Makeup::id_of`), and finds nothing, cleanly, in one that does not.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CompKey {
    /// One of the world's own fixed compositions: air, the sea, fresh water, a layer of the deep (by its voxel class).
    Fixed(Mat),
    /// The fallback sand or regolith of a column that has none of its own, dry or with its pores full (judgment).
    Fallback(Mat, Pores),
    /// A bed of the chemistry column at a map cell, as piled: its index in the column's pile, a hash of the chemistry's name for
    /// it (a re-bake that makes another rock of the same place is another bed), dry or with its pores full.
    Bed { at: (i32, i32), bed: u16, tag: u32, pores: Pores },
    /// A column's weathered top, dry or with its pores full.
    Weathered { at: (i32, i32), pores: Pores },
    /// The salts of a closed basin's pan kept on a column, dry or with its pores full.
    Salts { at: (i32, i32), pores: Pores },
    /// The veins of a column's igneous beds.
    Vein { at: (i32, i32) },
    /// The `nth` pocket of a gem (a hash of its name) in a column's granite.
    Pocket { at: (i32, i32), gem: u32, nth: u8 },
    /// The realm's mean of a rock (or, where no column holds the rock, its textbook mode: the same place in the world).
    Mean(Rock),
    /// MAKEUP v3: a bed (or the weathered top: `bed` = `REGOLITH_BED`, the pan's salts: `bed` = `SALTS_BED`) of a column at a depth band
    /// (`aquifer::BAND_EDGES_M`) with its pores full of the ground water of a kind: the water it holds there is the column's own profile. The
    /// v2 keys (`Bed`, `Weathered`, `Salts` with `pores`) stay: those compositions (pores full at the bed's own porosity) are in every bake.
    Banded { at: (i32, i32), bed: u16, tag: u32, band: u8, pores: Pores },
    /// REACT v2: a composition made in play and registered at run time (`Makeup::register_made`): what it was made from (a hash of
    /// the key bytes of its source: a world composition a reaction ran on, lava, a crust, a mixture's parts) and a hash of what it
    /// is (a reaction's exact book, a mixture's shares). No bake holds one; a saved edit that names one carries the composition
    /// itself (`write_comp`), so it loads over any makeup.
    Made { from: u64, book: u64 },
    /// GLOBE v2: the globe's crust off the realm: an epoch's MORB (`arc` false) or arc melt (`arc` true).
    Globe { epoch: u8, arc: bool },
}

/// The bed index a `CompKey::Banded` carries for the salts a closed basin's pan kept on a column.
pub const SALTS_BED: u16 = u16::MAX - 1;

/// FNV-1a, 32 bits: the hash a key keeps of a name.
fn fnv32(s: &str) -> u32 {
    let mut h = 0x811c_9dc5u32;
    for b in s.bytes() {
        h ^= u32::from(b);
        h = h.wrapping_mul(0x0100_0193);
    }
    h
}

impl CompKey {
    /// The same composition with its pores full of `p` (a key that has no wet variants is itself).
    pub fn with_pores(self, p: Pores) -> CompKey {
        match self {
            CompKey::Fallback(m, _) => CompKey::Fallback(m, p),
            CompKey::Bed { at, bed, tag, .. } => CompKey::Bed { at, bed, tag, pores: p },
            CompKey::Weathered { at, .. } => CompKey::Weathered { at, pores: p },
            CompKey::Salts { at, .. } => CompKey::Salts { at, pores: p },
            CompKey::Banded { at, bed, tag, band, .. } => CompKey::Banded { at, bed, tag, band, pores: p },
            k => k,
        }
    }

    /// The key as bytes (a saved record names its compositions with them): a tag byte, then its fields, integers as zigzag
    /// varints. The bytes are the key's: nothing of the bake's numbering is in them.
    pub fn write(&self, out: &mut Vec<u8>) {
        fn var(out: &mut Vec<u8>, v: i64) {
            let mut z = ((v << 1) ^ (v >> 63)) as u64;
            loop {
                let b = (z & 0x7f) as u8;
                z >>= 7;
                if z == 0 {
                    out.push(b);
                    return;
                }
                out.push(b | 0x80);
            }
        }
        let pores = |p: Pores| match p {
            Pores::Dry => 0u8,
            Pores::Fresh => 1,
            Pores::Sea => 2,
            Pores::Brine => 3,
        };
        match *self {
            CompKey::Fixed(m) => out.extend_from_slice(&[1, m]),
            CompKey::Fallback(m, p) => out.extend_from_slice(&[2, m, pores(p)]),
            CompKey::Bed { at, bed, tag, pores: p } => {
                out.push(3);
                var(out, i64::from(at.0));
                var(out, i64::from(at.1));
                var(out, i64::from(bed));
                out.extend_from_slice(&tag.to_le_bytes());
                out.push(pores(p));
            }
            CompKey::Weathered { at, pores: p } | CompKey::Salts { at, pores: p } => {
                out.push(if matches!(self, CompKey::Weathered { .. }) { 4 } else { 5 });
                var(out, i64::from(at.0));
                var(out, i64::from(at.1));
                out.push(pores(p));
            }
            CompKey::Vein { at } => {
                out.push(6);
                var(out, i64::from(at.0));
                var(out, i64::from(at.1));
            }
            CompKey::Pocket { at, gem, nth } => {
                out.push(7);
                var(out, i64::from(at.0));
                var(out, i64::from(at.1));
                out.extend_from_slice(&gem.to_le_bytes());
                out.push(nth);
            }
            CompKey::Mean(r) => {
                out.push(8);
                out.push(r.name().len() as u8);
                out.extend_from_slice(r.name().as_bytes());
            }
            CompKey::Banded { at, bed, tag, band, pores: p } => {
                out.push(9);
                var(out, i64::from(at.0));
                var(out, i64::from(at.1));
                var(out, i64::from(bed));
                out.extend_from_slice(&tag.to_le_bytes());
                out.push(band);
                out.push(pores(p));
            }
            CompKey::Made { from, book } => {
                out.push(10);
                out.extend_from_slice(&from.to_le_bytes());
                out.extend_from_slice(&book.to_le_bytes());
            }
            CompKey::Globe { epoch, arc } => out.extend_from_slice(&[11, epoch, u8::from(arc)]),
        }
    }

    /// A key from the bytes `write` made, and how many bytes it took; `None` for bytes that are no key (a cut record, a rock
    /// this build does not know).
    pub fn read(b: &[u8]) -> Option<(CompKey, usize)> {
        struct R<'a> {
            b: &'a [u8],
            i: usize,
        }
        impl R<'_> {
            fn byte(&mut self) -> Option<u8> {
                let v = *self.b.get(self.i)?;
                self.i += 1;
                Some(v)
            }
            fn var(&mut self) -> Option<i64> {
                let (mut z, mut s) = (0u64, 0u32);
                loop {
                    let b = self.byte()?;
                    if s >= 64 {
                        return None;
                    }
                    z |= u64::from(b & 0x7f) << s;
                    if b & 0x80 == 0 {
                        return Some(((z >> 1) as i64) ^ -((z & 1) as i64));
                    }
                    s += 7;
                }
            }
            fn at(&mut self) -> Option<(i32, i32)> {
                Some((i32::try_from(self.var()?).ok()?, i32::try_from(self.var()?).ok()?))
            }
            fn u32(&mut self) -> Option<u32> {
                let mut v = 0u32;
                for k in 0..4 {
                    v |= u32::from(self.byte()?) << (8 * k);
                }
                Some(v)
            }
            fn pores(&mut self) -> Option<Pores> {
                Some(match self.byte()? {
                    0 => Pores::Dry,
                    1 => Pores::Fresh,
                    2 => Pores::Sea,
                    3 => Pores::Brine,
                    _ => return None,
                })
            }
        }
        let mut r = R { b, i: 0 };
        let key = match r.byte()? {
            1 => CompKey::Fixed(r.byte()?),
            2 => CompKey::Fallback(r.byte()?, r.pores()?),
            3 => {
                let at = r.at()?;
                let bed = u16::try_from(r.var()?).ok()?;
                let tag = r.u32()?;
                CompKey::Bed { at, bed, tag, pores: r.pores()? }
            }
            4 => {
                let at = r.at()?;
                CompKey::Weathered { at, pores: r.pores()? }
            }
            5 => {
                let at = r.at()?;
                CompKey::Salts { at, pores: r.pores()? }
            }
            6 => CompKey::Vein { at: r.at()? },
            7 => {
                let at = r.at()?;
                let gem = r.u32()?;
                CompKey::Pocket { at, gem, nth: r.byte()? }
            }
            8 => {
                let n = r.byte()? as usize;
                let name = r.b.get(r.i..r.i + n)?;
                r.i += n;
                CompKey::Mean(*ROCKS.iter().find(|x| x.name().as_bytes() == name)?)
            }
            9 => {
                let at = r.at()?;
                let bed = u16::try_from(r.var()?).ok()?;
                let tag = r.u32()?;
                let band = r.byte()?;
                CompKey::Banded { at, bed, tag, band, pores: r.pores()? }
            }
            10 => {
                let (lo, hi) = (u64::from(r.u32()?), u64::from(r.u32()?));
                let from = lo | hi << 32;
                let (lo, hi) = (u64::from(r.u32()?), u64::from(r.u32()?));
                CompKey::Made { from, book: lo | hi << 32 }
            }
            11 => CompKey::Globe { epoch: r.byte()?, arc: r.byte()? != 0 },
            _ => return None,
        };
        Some((key, r.i))
    }
}

/// What the world is made of, ready to answer any voxel.
pub struct Makeup {
    pub comps: Vec<Comp>,
    pub strata: Strata,
    /// What the realm kept beside the piles (empty for a bake of the first format).
    pub chem: Chem,
    cols: Vec<ColIx>,
    /// Columns by their sample block (x / grid_n, y / grid_n).
    grid: std::collections::HashMap<(i32, i32), u32>,
    rock_mean: Vec<Option<CompId>>,
    fixed: [CompId; 16],
    /// The fallback sand and regolith with their wet variants, for a column that has none of its own.
    fb: [Wets; 2],
    prov: Vec<Provenance>,
    /// Each composition's key (`CompKey`), and the composition of each key.
    keys: Vec<CompKey>,
    by_key: std::collections::HashMap<CompKey, CompId>,
    /// The waters the pores can hold: the fresh, the sea's, each pan's brine (by pan).
    pub fluids: Waters,
    /// Beds of the piles with no solids at all (slivers of the chemistry's rounding), which have no composition.
    pub empty_beds: usize,
    seed: u32,
    /// MAKEUP v3: the banded wet variants of the compositions (`Wets::bx`), how many columns went without them for want of two-byte ids, and the
    /// ratio of the realm's sea to fresh water's density that puts the interface under a table (`GroundRec::delta`).
    band_tab: Vec<BandTab>,
    pub band_skipped: usize,
    delta: f64,
    /// The depth to the table of every cell of the realm's map, m, the nearest land cell's (within `FILL_CELLS`) for a cell under the realm's sea; NaN
    /// where none (`Makeup::table_in`). Empty where the bake has no map.
    cell_depth: Vec<f32>,
    /// REACT v2: the compositions made in play (ids from `comps.len()` up), registered through `&self`.
    made: MadeReg,
    /// GLOBE v2: the globe's crust's compositions per epoch (`with_globe`; empty until then).
    globe_floor: Vec<CompId>,
    globe_arc: Vec<CompId>,
    /// Phosphorus and fixed nitrogen laid over the compositions (`with_nutrients`; `None` unless asked for).
    pub nutrients: Option<Box<super::nutrients::Report>>,
    /// WIRE: the ground water play has taken out of each column's book (`GroundDraw`; `Makeup::draw_ground`).
    drawn: GroundDraw,
    /// WIRE v3: the world's voxels (`attach_voxels`), whose mean ground per map cell puts the sub-cell table (`table_sub`) under every voxel the
    /// makeup is asked about, and those means as read (each a pure function of the voxels and the cell: the order they are read in changes nothing).
    mean_vox: std::sync::OnceLock<std::sync::Arc<Voxels>>,
    mean_cache: std::sync::RwLock<std::collections::HashMap<(i32, i32), f64>>,
}

/// The chemistry's waters at the present (`Strata::sea`, `rivers`, `pans`), as pore fluids.
#[derive(Clone, Debug)]
pub struct Waters {
    pub fresh: Fluid,
    pub sea: Fluid,
    /// One brine per `Strata::pans`.
    pub brines: Vec<Fluid>,
    /// One per `Chem::cols`: the water that went through the column's own soil (the recharge under it), where there is one; else
    /// the rivers' `fresh` stands.
    pub soil: Vec<Option<Fluid>>,
    /// The sea's and the rivers' water are the chemistry's own (false: the first format's bake: judgments).
    pub own_sea: bool,
    pub own_rivers: bool,
}

impl Waters {
    /// Read the strata's waters.
    ///
    /// THE SEA: the realm's sea box (`Strata::sea`, the elements' moles), water and every ion in it as the book holds them.
    /// THE RIVERS: what the rain dissolved off the last epoch's land (`RiverRec::load`: Ca, Mg, Na, K, SiO2, HCO3) in the water
    /// that went through its soils, and the sea salt of the rain that went down the rivers (`rain_cl_river_mol`, in the sea's own
    /// proportions to its chloride: the chemistry sends the rain's ions that way, `Realm::land_finish`). judgment: that mix is the
    /// fresh water of every lake, river and fresh pore (the chemistry has no ground-water chemistry of its own: the pores' water is
    /// the open ocean's in its book, `realm_water.rs`, and the rain's water over the interface).
    /// A closed basin's brine: the bittern its pan kept (`PanRec`) in the water it stopped with.
    pub fn of(st: &Chem) -> Waters {
        let rho_fresh = st.ground.rho_fresh;
        let (sea, own_sea) = match &st.sea {
            Some(s) => {
                let mol: [f64; N_EL] = s.el.map(|m| m as f64);
                // water = (H - C) / 2: the book's hydrogen is the water's and the bicarbonate's (one H a carbon), and no more than the oxygen allows
                let w = ((mol[El::H as usize] - mol[El::C as usize]) / 2.0).min(mol[El::O as usize]);
                (Fluid::of_moles("sea water (the chemistry's own sea)", &mol, w), true)
            }
            None => {
                // judgment (a bake without a sea): water with 3.5 % of sea salt as halite
                let (w, h) = (0.965 / M_H2O, 0.035 / phase::molar_mass(Phase::Halite));
                let mut mol = [0.0; N_EL];
                mol[El::H as usize] = 2.0 * w;
                mol[El::O as usize] = w;
                mol[El::Na as usize] = h;
                mol[El::Cl as usize] = h;
                (Fluid::of_moles("sea water (3.5 % halite: a judgment)", &mol, w), false)
            }
        };
        // the rain's sea salt per kilogram of the water the rivers carried, and the fresh water of a load in a mass of water
        let rain_per_kg = match &st.rivers {
            Some(r) if r.water_mol > 0.0 => r.rain_cl_river_mol / (r.water_mol * M_H2O / 1000.0),
            _ => 0.0,
        };
        let fresh_of = |name: &str, load: &[f64; 6], water_mol: f64| -> Fluid {
            let kg = water_mol * M_H2O / 1000.0;
            let mut mol = [0.0; N_EL];
            // the weathering's load, per kilogram of the water it went in
            for (e, n) in [El::Ca, El::Mg, El::Na, El::K].iter().zip(load) {
                mol[*e as usize] += n / kg;
            }
            mol[El::Si as usize] += load[4] / kg;
            mol[El::O as usize] += 2.0 * load[4] / kg;
            mol[El::H as usize] += load[5] / kg;
            mol[El::C as usize] += load[5] / kg;
            mol[El::O as usize] += 3.0 * load[5] / kg;
            // the rain's sea salt, in the sea's proportions to its chloride
            if let Some(s) = &st.sea {
                let cl = s.el[El::Cl as usize] as f64;
                if cl > 0.0 && rain_per_kg > 0.0 {
                    for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S] {
                        mol[e as usize] += rain_per_kg * s.el[e as usize] as f64 / cl;
                    }
                    mol[El::O as usize] += 4.0 * rain_per_kg * s.el[El::S as usize] as f64 / cl;
                }
            }
            // the kilogram of water itself
            let w = 1000.0 / M_H2O;
            mol[El::H as usize] += 2.0 * w;
            mol[El::O as usize] += w;
            Fluid::of_moles(name, &mol, w).with_fresh_density(rho_fresh)
        };
        let (fresh, own_rivers) = match (&st.rivers, &st.sea) {
            (Some(r), Some(_)) if r.water_mol > 0.0 => (fresh_of("fresh water (the chemistry's rivers)", &r.load, r.water_mol), true),
            _ => {
                let w = 1000.0 / M_H2O;
                let mut mol = [0.0; N_EL];
                mol[El::H as usize] = 2.0 * w;
                mol[El::O as usize] = w;
                (Fluid::of_moles("fresh water (pure: a judgment)", &mol, w).with_fresh_density(rho_fresh), false)
            }
        };
        // each column's own soil water, where the realm's weathering of its soil ran (the recharge's chemistry); a load over 5 % dissolved is not
        // water (a soil run on a bare slab): the rivers' mean stands there
        let soil: Vec<Option<Fluid>> = st
            .cols
            .iter()
            .map(|c| {
                if !own_rivers {
                    return None;
                }
                c.soil_water.filter(|w| w.water_mol > 0.0).map(|w| fresh_of("fresh water (the column's own soil water)", &w.load, w.water_mol)).filter(|f| f.dissolved < 0.05)
            })
            .collect();
        let brines = st
            .pans
            .iter()
            .map(|p| {
                let mut mol = [0.0; N_EL];
                for &(e, n) in &p.bittern {
                    mol[e as usize] += n;
                }
                mol[El::H as usize] += 2.0 * p.water_left_mol;
                mol[El::O as usize] += p.water_left_mol;
                Fluid::of_moles(&format!("brine (the bittern of the pan at cell {})", p.sink), &mol, p.water_left_mol)
            })
            .collect();
        Waters { fresh, sea, brines, soil, own_sea, own_rivers }
    }
}

/// The thickness of the rock a record holds over `area_m2`, m: its solids' molar volumes over the share of it that is not pores.
fn slab_thickness_m(b: &BedRec, area_m2: f64) -> f64 {
    let mut cm3: f64 = b.phases.iter().map(|&(p, n)| n as f64 * phase::molar_mass(p) / phase::density(p).unwrap_or(2.7)).sum();
    // judgment: glass at 2,700 kg/m3 as in `comp_of_bed_in`
    cm3 += b.glass.iter().enumerate().map(|(i, &n)| n as f64 * phase::atomic_weight(ELS[i]).unwrap_or(0.0)).sum::<f64>() / 2.7;
    cm3 * 1.0e-6 / (1.0 - f64::from(b.porosity_pm) / 1000.0).max(0.05) / area_m2.max(1.0)
}

fn hash3(x: i64, y: i64, z: i64, s: u64) -> u64 {
    let mut h = (x as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (y as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F) ^ (z as u64).wrapping_mul(0x1656_67B1_9E37_79F9) ^ s;
    h ^= h >> 31;
    h = h.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    h ^= h >> 29;
    h
}

fn unit(h: u64) -> f64 {
    (h >> 11) as f64 / (1u64 << 53) as f64
}

/// A composition with its pores full of a water: the solids as they are, the pores (the porosity of the bulk) `fluid`'s, less
/// the pore water the composition holds already (its own record of pore fluid). The mass is the sum, the fractions made again.
fn wet_of(c: &Comp, f: &Fluid, label: &str, source: Source) -> Comp {
    let own: f64 = c.minerals.iter().filter(|m| m.0 == Mineral::Water).map(|m| m.1).sum::<f64>() * c.density;
    let add = (c.porosity * f.density - own).max(0.0);
    wet_with(c, f, add, label, source)
}

/// A composition with `add` kg of the fluid in each cubic metre beyond what it holds (`wet_of`'s rule given the amount: the banded wet compositions, which
/// hold the column's own profile of the ground water).
fn wet_with(c: &Comp, f: &Fluid, add: f64, label: &str, source: Source) -> Comp {
    let total = c.density + add;
    let mut minerals: Vec<(Mineral, f64)> = c.minerals.iter().map(|&(m, x)| (m, x * c.density)).collect();
    match minerals.iter_mut().find(|m| m.0 == Mineral::Water) {
        Some(w) => w.1 += add,
        None => minerals.push((Mineral::Water, add)),
    }
    for m in minerals.iter_mut() {
        m.1 /= total;
    }
    minerals.retain(|m| m.1 > 0.0);
    minerals.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut el = [0.0; N_EL];
    for i in 0..N_EL {
        el[i] = (c.el[i] * c.density + f.el[i] * add) / total;
    }
    normalise(&mut el);
    Comp { name: format!("{} ({label})", c.name), mat: c.mat, source, minerals, el, glass_el: c.glass_el, trace_el: c.trace_el, density: total, porosity: c.porosity }
}

/// A composition that is a water: the fluid, whole, of a porosity of one.
fn comp_of_fluid(f: &Fluid, mat: Mat, source: Source) -> Comp {
    Comp { name: f.name.clone(), mat, source, minerals: vec![(Mineral::Water, 1.0)], el: f.el, glass_el: [0.0; N_EL], trace_el: [0.0; N_EL], density: f.density, porosity: 0.0 }
}

impl Makeup {
    /// Build every composition from the baked piles and the seed's own deep. With no waters of the chemistry (the first
    /// format): the sea and fresh water are marked judgments, no rock has a table (all dry).
    pub fn new(strata: Strata) -> Makeup {
        Makeup::with_chem(strata, Chem::default())
    }

    /// Build every composition from a bake (`Bake`): the piles, and the sea, rivers, ground water, pans and weathered tops
    /// the realm kept beside them.
    pub fn of_bake(b: Bake) -> Makeup {
        Makeup::with_chem(b.strata, b.chem)
    }

    /// `of_bake`, from its two halves.
    pub fn with_chem(strata: Strata, chem: Chem) -> Makeup {
        let mut comps: Vec<Comp> = Vec::new();
        let mut prov: Vec<Provenance> = Vec::new();
        let mut keys: Vec<CompKey> = Vec::new();
        let mut cols = Vec::with_capacity(strata.cols.len());
        let fluids = Waters::of(&chem);
        let delta = chem.ground.delta();
        let wet_kinds = [Pores::Fresh, Pores::Sea, Pores::Brine];
        // rock means: grams of each mineral and element summed over every bed of the rock
        let mut means: Vec<Vec<(Comp, f64)>> = vec![Vec::new(); ROCKS.len()];
        let area = strata.area_m2;
        // the pan each column belongs to, if any
        let pan_of = |ci: usize| chem.pans.iter().position(|p| p.cols.contains(&(ci as u32)));
        let none_chem = ColChem::default();
        let mut empty_beds = 0usize;
        for (ci, c) in strata.cols.iter().enumerate() {
            let mut ix = ColIx { at: c.at, by_rock: vec![Vec::new(); ROCKS.len()], ..Default::default() };
            let pan = pan_of(ci);
            let cc = chem.cols.get(ci).unwrap_or(&none_chem);
            // THE SALTS (pan, minerals): the salts the phase table has no entry for are held by their formulas with the column; they go
            // into its top evaporite bed, or a bed of their own on the pile's top where it has none (judgment: the realm lays what a
            // closed basin holds at the present on top of the pile, and keeps their bed's thickness apart)
            let mut beds: Vec<BedRec> = c.beds.clone();
            let mut salt_bed: Option<usize> = beds.iter().rposition(|b| b.kind == Kind::Evaporite);
            if salt_bed.is_none() && !c.salts.is_empty() {
                let g: f64 = c.salts.iter().map(|&(s, m)| m as f64 * Mineral::Salt(s).molar_mass().unwrap_or(100.0)).sum();
                let thick = g / (SALT_DENSITY_G_CM3 * 1.0e6) / area.max(1.0);
                beds.push(BedRec { kind: Kind::Evaporite, name: "evaporite (the basin's salts)".into(), thick_m: thick, porosity_pm: 20, grain_log2_um: 6, ..BedRec::default() });
                salt_bed = Some(beds.len() - 1);
            }
            // the column's water: its table and what is under it
            let table = cc.water.map(|w| {
                if cc.submerged {
                    Table { depth_m: 0.0, salt_below_m: 0.0, salt: Pores::Sea, spring: false }
                } else if pan.is_some() {
                    Table { depth_m: w.depth_m, salt_below_m: w.depth_m, salt: Pores::Brine, spring: w.spring }
                } else {
                    // the Ghyben-Herzberg interface stands `delta` x the table's height under the sea: `z + delta h` under the ground
                    let salt_below = (w.z_m + delta * w.head_m.max(0.0)).max(w.depth_m);
                    Table { depth_m: w.depth_m, salt_below_m: salt_below, salt: Pores::Sea, spring: w.spring }
                }
            });
            ix.table = table.or(cc.submerged.then_some(Table { depth_m: 0.0, salt_below_m: 0.0, salt: Pores::Sea, spring: false }));
            // the fluid of a kind for this column (brine only where it has a pan)
            let fluid_of = |k: Pores| -> Option<&Fluid> {
                match k {
                    Pores::Fresh => Some(fluids.soil.get(ci).and_then(|f| f.as_ref()).unwrap_or(&fluids.fresh)),
                    Pores::Sea => Some(&fluids.sea),
                    Pores::Brine => pan.and_then(|p| fluids.brines.get(p)),
                    Pores::Dry => None,
                }
            };
            // a composition and its wet variants, the ids pushed
            let add = |comps: &mut Vec<Comp>, prov: &mut Vec<Provenance>, keys: &mut Vec<CompKey>, dry: Comp, pv: Provenance, key: CompKey, wet_of_bed: Option<(u32, u16)>| -> Wets {
                comps.push(dry.clone());
                prov.push(pv);
                keys.push(key);
                let id = (comps.len() - 1) as CompId;
                let mut w = Wets { dry: id, wet: [id; 3], bx: NO_BANDS };
                if dry.porosity > 0.0 && dry.mat != SEA && dry.mat != FRESH {
                    let mut last = id;
                    for (k, &kind) in wet_kinds.iter().enumerate() {
                        if let Some(f) = fluid_of(kind) {
                            let label = match kind {
                                Pores::Fresh => "pores full of fresh water",
                                Pores::Sea => "pores full of sea water",
                                _ => "pores full of brine",
                            };
                            comps.push(wet_of(&dry, f, label, dry.source));
                            keys.push(key.with_pores(kind));
                            prov.push(match wet_of_bed {
                                Some((cc, bb)) => Provenance::Wet(cc, bb, kind),
                                None => pv,
                            });
                            last = (comps.len() - 1) as CompId;
                            w.wet[k] = last;
                        } else {
                            // no brine here: the sea's water is the nearest
                            w.wet[k] = if k == 2 { w.wet[1] } else { last };
                        }
                    }
                }
                w
            };
            // depth of each bed's top, from the column's top (the last bed is the surface)
            let total: f64 = beds.iter().map(|b| b.thick_m).sum();
            // the beds are oldest (deepest) first: each one's base height over the pile's floor
            let mut base = 0.0;
            let mut igneous_g = 0.0;
            let mut ig_span = (f64::INFINITY, 0.0f64);
            let mut host: Option<Comp> = None;
            let mut granite_span: Vec<(f64, f64)> = Vec::new();
            for (bi, b) in beds.iter().enumerate() {
                let (d0, d1) = (base, base + b.thick_m);
                base += b.thick_m;
                // depth from the column's surface: the surface is at `total`
                let (dep_top, dep_bot) = (total - d1, total - d0);
                let salts: &[(Salt, i64)] = if Some(bi) == salt_bed { &c.salts } else { &[] };
                // a bed with no solids at all (a sliver the realm's rounding left: no moles of any phase, glass or salt) is no rock: it
                // takes its place in the pile and no composition
                if b.phases.iter().all(|x| x.1 == 0) && b.glass.iter().all(|&g| g == 0) && salts.is_empty() {
                    empty_beds += 1;
                    continue;
                }
                let solutes = cc.beds.get(bi).filter(|_| bi < c.beds.len()).map(|x| &x.solutes);
                let comp = comp_of_bed_in(b, area, voxel::ROCK0, Source::Bed(ci as u32, bi as u16), None, salts, solutes);
                let salt_pan = b.name == "evaporite (the basin's salts)" && bi >= c.beds.len();
                let pv = if salt_pan { Provenance::Salts(ci as u32) } else { Provenance::Bed(ci as u32, bi as u16) };
                let ky = if salt_pan { CompKey::Salts { at: c.at, pores: Pores::Dry } } else { CompKey::Bed { at: c.at, bed: bi as u16, tag: fnv32(&b.name), pores: Pores::Dry } };
                match rock_of(b, &comp) {
                    None => {
                        let mut r = comp;
                        r.mat = REGOLITH;
                        ix.regolith = Some(add(&mut comps, &mut prov, &mut keys, r, pv, ky, Some((ci as u32, bi as u16))));
                    }
                    Some(rock) => {
                        let mut r = comp;
                        r.mat = voxel::rock_mat(rock);
                        let igneous = matches!(b.kind, Kind::Intrusive | Kind::Flow | Kind::Pillow | Kind::Hyaloclastite | Kind::Basement | Kind::Cumulate);
                        if igneous && b.thick_m > 0.0 {
                            igneous_g += r.density * b.thick_m * area * 1000.0;
                            ig_span = (ig_span.0.min(dep_top), ig_span.1.max(dep_bot));
                            if host.as_ref().is_none_or(|h| h.density * 0.0 < b.thick_m) {
                                host = Some(r.clone());
                            }
                        }
                        if rock == Rock::Granite {
                            granite_span.push((dep_top, dep_bot));
                        }
                        means[ROCKS.iter().position(|&x| x == rock).unwrap()].push((r.clone(), b.thick_m * r.density));
                        let w = add(&mut comps, &mut prov, &mut keys, r, pv, ky, Some((ci as u32, bi as u16)));
                        if rock == Rock::Sandstone {
                            ix.sand = Some(w);
                        }
                        let bix = BedIx { top: dep_top, bot: dep_bot, w };
                        ix.by_rock[ROCKS.iter().position(|&x| x == rock).unwrap()].push(bix);
                        ix.all.push(bix);
                    }
                }
            }
            // THE WEATHERED TOP (the chemistry's own weathering of the column's present pile) where the realm piled no regolith bed
            if ix.regolith.is_none()
                && let Some((rg, rg_solutes)) = &cc.regolith
            {
                // (the record's thickness is the soil's; its moles and pore fluid are the stripped slabs': their own thickness gives the fluid its
                // share per cubic metre)
                let slab = BedRec { thick_m: slab_thickness_m(rg, area), ..rg.clone() };
                let mut r = comp_of_bed_in(&slab, area, REGOLITH, Source::Bed(ci as u32, REGOLITH_BED), None, &[], Some(rg_solutes));
                // the soil's own porosity is the sediment's (a weathered rock's pores are in its record): at least a soil's (judgment: 0.35, as the fallback)
                if r.porosity < 0.2 {
                    r = loosen(&r, 0.35);
                }
                r.name = format!("regolith ({})", rg.name);
                ix.regolith = Some(add(&mut comps, &mut prov, &mut keys, r, Provenance::Weathered(ci as u32), CompKey::Weathered { at: c.at, pores: Pores::Dry }, Some((ci as u32, REGOLITH_BED))));
            }
            // THE LODE: the column's ore record (moles per the sampled area) concentrated into veins through its igneous beds
            let ore_g: [f64; N_EL] = std::array::from_fn(|i| c.ore[i] * phase::atomic_weight(ELS[i]).unwrap_or(0.0));
            let ore_total: f64 = ore_g.iter().sum();
            if ore_total > 0.0 && igneous_g > 0.0
                && let Some(h) = host
            {
                // the veins hold all of it: per gram of vein, the ore's grams over (the host's grams x the vein share)
                let k = 1.0 / (igneous_g * VEIN_SHARE);
                let per_g: [f64; N_EL] = ore_g.map(|g| g * k);
                let metal: f64 = per_g.iter().sum();
                // a vein: quartz and pyrite (judgment: the gangue of a hydrothermal vein) round the metals
                let mut minerals = vec![(Mineral::Phase(Phase::Quartz), (1.0 - metal) * 0.8), (Mineral::Phase(Phase::Pyrite), (1.0 - metal) * 0.2), (Mineral::Trace, metal)];
                minerals.retain(|m| m.1 > 0.0);
                let mut el = [0.0; N_EL];
                add_formula(&mut el, &Mineral::Phase(Phase::Quartz).formula().unwrap(), (1.0 - metal) * 0.8 / phase::molar_mass(Phase::Quartz));
                add_formula(&mut el, &Mineral::Phase(Phase::Pyrite).formula().unwrap(), (1.0 - metal) * 0.2 / phase::molar_mass(Phase::Pyrite));
                for i in 0..N_EL {
                    el[i] += per_g[i];
                }
                normalise(&mut el);
                let mut trace_el = per_g;
                normalise(&mut trace_el);
                comps.push(Comp {
                    name: format!("ore vein in {}", h.name),
                    mat: h.mat,
                    source: Source::Lode(ci as u32),
                    minerals,
                    el,
                    glass_el: [0.0; N_EL],
                    trace_el,
                    density: 2900.0,
                    porosity: 0.0,
                });
                prov.push(Provenance::Vein(ci as u32));
                keys.push(CompKey::Vein { at: c.at });
                ix.lode = Some(((comps.len() - 1) as CompId, ig_span.0, ig_span.1));
            }
            // THE POCKETS: each gem find's crystals in pockets of the column's granite near the find's depth
            let host_span = granite_span.first().copied().or(if ig_span.0.is_finite() { Some(ig_span) } else { None });
            if let Some((g0, g1)) = host_span {
                let mut seen: Vec<(Gem, u8)> = Vec::new();
                for &(gem, mol, depth_km) in &c.gems {
                    let gem_g = mol as f64 * Mineral::Gem(gem).molar_mass().unwrap_or(100.0);
                    let pocket_g = 4.0 / 3.0 * std::f64::consts::PI * POCKET_R_M.powi(3) * 2650.0 * 1000.0;
                    // judgment: a pocket is a fifth gem, the rest quartz and feldspar
                    let n_pockets = (gem_g / (pocket_g * 0.2)).max(1.0);
                    let band_vol_km3 = area / 1.0e6 * (2.0 * POCKET_BAND_M / 1000.0);
                    let per_km3 = n_pockets / band_vol_km3.max(1e-9);
                    let depth = (depth_km * 1000.0).clamp(g0, g1.max(g0));
                    let minerals = vec![(Mineral::Gem(gem), 0.2), (Mineral::Phase(Phase::Quartz), 0.5), (Mineral::Phase(Phase::KFeldspar), 0.3)];
                    let mut el = [0.0; N_EL];
                    add_formula(&mut el, &Mineral::Gem(gem).formula().unwrap_or_default(), 0.2 / Mineral::Gem(gem).molar_mass().unwrap_or(100.0));
                    add_formula(&mut el, &Mineral::Phase(Phase::Quartz).formula().unwrap(), 0.5 / phase::molar_mass(Phase::Quartz));
                    add_formula(&mut el, &Mineral::Phase(Phase::KFeldspar).formula().unwrap(), 0.3 / phase::molar_mass(Phase::KFeldspar));
                    normalise(&mut el);
                    comps.push(Comp {
                        name: format!("{} pocket", gem.name()),
                        mat: voxel::rock_mat(Rock::Granite),
                        source: Source::Pocket(ci as u32),
                        minerals,
                        el,
                        glass_el: [0.0; N_EL],
                        trace_el: [0.0; N_EL],
                        density: 2650.0,
                        porosity: 0.0,
                    });
                    prov.push(Provenance::Pocket(ci as u32));
                    let nth = match seen.iter_mut().find(|x| x.0 == gem) {
                        Some(x) => {
                            x.1 = x.1.saturating_add(1);
                            x.1
                        }
                        None => {
                            seen.push((gem, 0));
                            0
                        }
                    };
                    keys.push(CompKey::Pocket { at: c.at, gem: fnv32(gem.name()), nth });
                    ix.pockets.push(((comps.len() - 1) as CompId, depth, per_km3));
                }
            }
            // MAKEUP v3: the column's ground water in bands, closed against the realm's book (a bake with the realm's rock list)
            if !cc.rocks.is_empty() {
                let layers = aquifer::layers_of(&cc.rocks);
                // each band's reference bed (the column's own bed at its middle) and the water that bed holds of its own where it is porous
                let mut own_ref = [0.0; aquifer::NB];
                for (b, o) in own_ref.iter_mut().enumerate() {
                    let mid = 0.5 * (aquifer::BAND_EDGES_M[b] + aquifer::BAND_EDGES_M[b + 1]);
                    if let Some((_, w)) = ix.all.iter().map(|x| (dist(x, mid), x.w)).min_by(|a, b| a.0.total_cmp(&b.0)) {
                        let c = &comps[w.dry as usize];
                        if c.porosity > 0.0 {
                            *o = c.mineral(Mineral::Water) * c.density;
                        }
                    }
                }
                let wr = cc.water.filter(|_| !cc.submerged);
                let fl = if pan.is_some() { fluid_of(Pores::Brine) } else { fluid_of(Pores::Fresh) };
                let (rho, h2o) = fl.map_or((1000.0, 1.0), |f| (f.density, 1.0 - f.dissolved));
                let table = ix.table.unwrap_or(Table { depth_m: 0.0, salt_below_m: 0.0, salt: Pores::Sea, spring: false });
                let closure_bot = wr.map_or(0.0, |w| (w.z_m + delta * w.head_m.max(0.0)).max(w.depth_m).min(aquifer::D_MAX_M));
                ix.aq = Some(ColAq::build(aquifer::AqIn {
                    layers,
                    own_ref,
                    table_depth_m: table.depth_m,
                    closure_bot_m: closure_bot,
                    book_kg: wr.map(|_| cc.ground_mol * M_H2O / 1000.0),
                    rho,
                    h2o,
                    recharge_m_yr: wr.map_or(0.0, |w| w.recharge_m_yr),
                    g_m_s2: chem.ground.g_m_s2,
                    area_m2: area,
                    hill_len_m: Set::default().hillslope.map_or(100.0, |h| h.length_m),
                    label: "",
                }));
            }
            cols.push(ix);
        }
        // the realm's mean of each rock: its beds' fractions weighted by their mass
        let mut rock_mean = vec![None; ROCKS.len()];
        for (ri, list) in means.iter().enumerate() {
            let w: f64 = list.iter().map(|x| x.1).sum();
            if list.is_empty() || w <= 0.0 {
                continue;
            }
            let mut mins: Vec<(Mineral, f64)> = Vec::new();
            let mut el = [0.0; N_EL];
            // the glass's and the traces' own element fractions are weighted by each bed's glass (trace) mass, not by the bed's
            // mass: weighted by the bed's mass a bed with a little glass of another make would set the mean's glass, and the
            // mean's minerals would no longer hold its elements (REACT v2: seed 22's sea-floor basalt mean was 2.6 % over in Mn)
            let mut glass_el = [0.0; N_EL];
            let mut trace_el = [0.0; N_EL];
            let (mut rho, mut por) = (0.0, 0.0);
            for (c, wt) in list {
                for &(m, f) in &c.minerals {
                    match mins.iter_mut().find(|x| x.0 == m) {
                        Some(x) => x.1 += f * wt / w,
                        None => mins.push((m, f * wt / w)),
                    }
                }
                let (fg, ft) = (c.mineral(Mineral::Glass), c.mineral(Mineral::Trace));
                for i in 0..N_EL {
                    el[i] += c.el[i] * wt / w;
                    glass_el[i] += c.glass_el[i] * fg * wt / w;
                    trace_el[i] += c.trace_el[i] * ft * wt / w;
                }
                rho += c.density * wt / w;
                por += c.porosity * wt / w;
            }
            let mut minerals = mins;
            minerals.sort_by(|a, c| c.1.total_cmp(&a.1));
            normalise(&mut glass_el);
            normalise(&mut trace_el);
            comps.push(Comp {
                name: format!("{} (the realm's mean)", ROCKS[ri].name()),
                mat: voxel::rock_mat(ROCKS[ri]),
                source: Source::RealmMean(ROCKS[ri]),
                minerals,
                el,
                glass_el,
                trace_el,
                density: rho,
                porosity: por,
            });
            prov.push(Provenance::Mean(ROCKS[ri]));
            keys.push(CompKey::Mean(ROCKS[ri]));
            rock_mean[ri] = Some((comps.len() - 1) as CompId);
        }
        // a rock no column holds: a textbook mode (judgment, marked)
        for (ri, rock) in ROCKS.iter().enumerate() {
            if rock_mean[ri].is_none() {
                comps.push(textbook(*rock));
                prov.push(Provenance::Judgment);
                keys.push(CompKey::Mean(*rock));
                rock_mean[ri] = Some((comps.len() - 1) as CompId);
            }
        }
        // the fixed: air, the waters, the deep (from the seed's own body), sand and regolith fallbacks
        let mut fixed = [0 as CompId; 16];
        let mut fb = [Wets { dry: 0, wet: [0; 3], bx: NO_BANDS }; 2];
        let seed = strata.seed;
        for (mat, c, pv) in fixed_comps(seed, &comps, &rock_mean, &fluids) {
            if mat == SAND || mat == REGOLITH {
                let k = usize::from(mat == SAND);
                comps.push(c.clone());
                prov.push(pv);
                keys.push(CompKey::Fallback(mat, Pores::Dry));
                let id = (comps.len() - 1) as CompId;
                let mut w = Wets { dry: id, wet: [id; 3], bx: NO_BANDS };
                for (j, f) in [&fluids.fresh, &fluids.sea].into_iter().enumerate() {
                    comps.push(wet_of(&c, f, if j == 0 { "pores full of fresh water" } else { "pores full of sea water" }, c.source));
                    prov.push(pv);
                    keys.push(CompKey::Fallback(mat, if j == 0 { Pores::Fresh } else { Pores::Sea }));
                    w.wet[j] = (comps.len() - 1) as CompId;
                }
                w.wet[2] = w.wet[1];
                fb[k] = w;
                fixed[mat as usize] = id;
            } else {
                comps.push(c);
                prov.push(pv);
                keys.push(CompKey::Fixed(mat));
                fixed[mat as usize] = (comps.len() - 1) as CompId;
            }
        }
        // MAKEUP v3: the banded wet compositions of every column that has a ground-water profile (`ColIx::aq`): per bed that a voxel can pick, per depth
        // band it can be picked at (the bed's span and `SAME_ROCK_M` either side; the deepest bed to 10 km; the weathered top and the sand to the depths they
        // lie at), the bed with its pores full of the fresh water, the sea, a brine, each holding the column's profile of water at that depth. Put after
        // every other composition: the ids of a v2 bake's compositions are what they were.
        let mut band_tab: Vec<BandTab> = Vec::new();
        let mut band_skipped = 0usize;
        const ID_LIMIT: usize = 65_000;
        for pass in 0..2 {
            for (ci, ix) in cols.iter_mut().enumerate() {
                let submerged = chem.cols.get(ci).is_some_and(|c| c.submerged);
                if (pass == 1) != submerged {
                    continue;
                }
                let Some(aq) = ix.aq.clone() else { continue };
                let pan = pan_of(ci);
                // the spans each composition is wanted over: (dry id, first band, last band)
                let mut want: Vec<(CompId, usize, usize)> = Vec::new();
                let mut add_range = |dry: CompId, lo: f64, hi: f64| {
                    let (a, b) = (aquifer::band_of(lo), aquifer::band_of(hi.min(aquifer::D_MAX_M - 1.0e-6)));
                    match want.iter_mut().find(|x| x.0 == dry) {
                        Some(x) => {
                            x.1 = x.1.min(a);
                            x.2 = x.2.max(b);
                        }
                        None => want.push((dry, a, b)),
                    }
                };
                let deepest = ix.all.iter().map(|x| x.bot).fold(0.0, f64::max);
                for x in &ix.all {
                    let hi = if x.bot >= deepest { aquifer::D_MAX_M } else { x.bot + SAME_ROCK_M };
                    add_range(x.w.dry, (x.top - SAME_ROCK_M).max(0.0), hi);
                }
                if let Some(w) = ix.regolith {
                    add_range(w.dry, 0.0, 300.0);
                }
                if let Some(w) = ix.sand {
                    add_range(w.dry, 0.0, 30.0);
                }
                let need: usize = want.iter().map(|x| (x.2 - x.1 + 1) * (2 + usize::from(pan.is_some()))).sum();
                if comps.len() + need >= ID_LIMIT {
                    band_skipped += 1;
                    continue;
                }
                let fl = |k: Pores| -> Option<&Fluid> {
                    match k {
                        Pores::Fresh => Some(fluids.soil.get(ci).and_then(|f| f.as_ref()).unwrap_or(&fluids.fresh)),
                        Pores::Sea => Some(&fluids.sea),
                        Pores::Brine => pan.and_then(|p| fluids.brines.get(p)),
                        Pores::Dry => None,
                    }
                };
                for (dry, lo, hi) in want {
                    let (at, bed, tag) = match keys[dry as usize] {
                        CompKey::Bed { at, bed, tag, .. } => (at, bed, tag),
                        CompKey::Weathered { at, .. } => (at, REGOLITH_BED, 0),
                        CompKey::Salts { at, .. } => (at, SALTS_BED, 1),
                        _ => continue,
                    };
                    let (base, pv) = (comps[dry as usize].clone(), prov[dry as usize]);
                    let wet_pv = |kind: Pores| match pv {
                        Provenance::Bed(c, b) | Provenance::Wet(c, b, _) => Provenance::Wet(c, b, kind),
                        Provenance::Weathered(c) => Provenance::Wet(c, REGOLITH_BED, kind),
                        Provenance::Salts(c) => Provenance::Wet(c, SALTS_BED, kind),
                        other => other,
                    };
                    let mut ids: Vec<[CompId; 3]> = Vec::with_capacity(hi - lo + 1);
                    for b in lo..=hi {
                        let make = |kind: Pores, comps: &mut Vec<Comp>, prov: &mut Vec<Provenance>, keys: &mut Vec<CompKey>| -> Option<CompId> {
                            let f = fl(kind)?;
                            let add = aq.add_kg_m3(b, f.density);
                            if add <= 0.0 {
                                return Some(dry);
                            }
                            let label = match kind {
                                Pores::Fresh => "pores of the ground water",
                                Pores::Sea => "pores of sea water",
                                _ => "pores of brine",
                            };
                            let mut c = wet_with(&base, f, add, &format!("{label}, {:.0}-{:.0} m", aquifer::BAND_EDGES_M[b], aquifer::BAND_EDGES_M[b + 1]), base.source);
                            c.porosity = c.porosity.max(aq.phi(b));
                            comps.push(c);
                            prov.push(wet_pv(kind));
                            keys.push(CompKey::Banded { at, bed, tag, band: b as u8, pores: kind });
                            Some((comps.len() - 1) as CompId)
                        };
                        let sea = make(Pores::Sea, &mut comps, &mut prov, &mut keys).unwrap_or(dry);
                        // (a sea column has the fresh variants too: the voxels' ground over it may be land, the chemistry's and the geology's coasts differ)
                        let fresh = make(Pores::Fresh, &mut comps, &mut prov, &mut keys).unwrap_or(sea);
                        let brine = if pan.is_some() { make(Pores::Brine, &mut comps, &mut prov, &mut keys).unwrap_or(sea) } else { sea };
                        ids.push([fresh, sea, brine]);
                    }
                    let bx = band_tab.len() as u32;
                    band_tab.push(BandTab { b0: lo as u8, ids });
                    let set = |w: &mut Wets| {
                        if w.dry == dry {
                            w.bx = bx;
                        }
                    };
                    for list in ix.by_rock.iter_mut() {
                        for x in list.iter_mut() {
                            set(&mut x.w);
                        }
                    }
                    for x in ix.all.iter_mut() {
                        set(&mut x.w);
                    }
                    if let Some(w) = ix.regolith.as_mut() {
                        set(w);
                    }
                    if let Some(w) = ix.sand.as_mut() {
                        set(w);
                    }
                }
            }
        }
        let g = strata.grid_n;
        let grid = cols.iter().enumerate().map(|(i, c): (usize, &ColIx)| ((c.at.0.div_euclid(g), c.at.1.div_euclid(g)), i as u32)).collect();
        assert!(comps.len() < CompId::MAX as usize, "compositions fit two bytes ({} of them)", comps.len());
        debug_assert_eq!(comps.len(), prov.len());
        debug_assert_eq!(comps.len(), keys.len());
        // the first composition of a key is its composition (two columns at one map cell would share keys: a bake has none)
        let mut by_key = std::collections::HashMap::with_capacity(keys.len());
        for (i, &k) in keys.iter().enumerate() {
            by_key.entry(k).or_insert(i as CompId);
        }
        let cell_depth = chem.maps.as_ref().map_or_else(Vec::new, fill_depths);
        let made = MadeReg::new(comps.len());
        let drawn = GroundDraw::new(cols.len());
        Makeup { comps, strata, chem, cols, grid, rock_mean, fixed, fb, prov, keys, by_key, fluids, empty_beds, seed, band_tab, band_skipped, delta, cell_depth, made, globe_floor: Vec::new(), globe_arc: Vec::new(), nutrients: None, drawn, mean_vox: std::sync::OnceLock::new(), mean_cache: std::sync::RwLock::new(std::collections::HashMap::new()) }
    }

    /// The chemistry column whose block holds a map point (or the nearest one).
    pub fn column_of(&self, mx: f64, my: f64) -> Option<u32> {
        let g = self.strata.grid_n;
        let (cx, cy) = ((mx / voxel::CELL_M).floor() as i32, (my / voxel::CELL_M).floor() as i32);
        let key = (cx.div_euclid(g), cy.div_euclid(g));
        if let Some(&i) = self.grid.get(&key) {
            return Some(i);
        }
        // the nearest sampled column
        self.cols.iter().enumerate().min_by_key(|(_, c)| (c.at.0 - cx).pow(2) + (c.at.1 - cy).pow(2)).map(|(i, _)| i as u32)
    }

    /// The water table of the chemistry column at a map point (`Table`): none where the bake has no ground water. Where the bake holds the realm's 1 km
    /// map of the table (`Chem::maps`, `STRATA03`) it is the table of the map's cell under the point (`table_in`).
    pub fn table_at(&self, mx: f64, my: f64) -> Option<Table> {
        self.column_of(mx, my).and_then(|ci| self.table_in(ci, mx, my, None))
    }

    /// The table at a point of a column's block, as the voxels need it. Without the voxel ground (`None`) it is the realm's own: the column's for its sample
    /// cell, for any other cell of the block the map's (the depth of the table under the realm's ground there, the Ghyben-Herzberg interface `delta` times
    /// the table's height over the sea under the realm's ground). With the voxel column's ground (`Some(g)`, m over the sea) it is the same depth to the
    /// table under THAT ground, kept above the sea level (judgment: a table under land is not under the sea's level, the sea is the aquifer's boundary: the
    /// depth is at most `g`), the interface `g + delta h` under it with `h = g - depth` the voxels' own height of the table. Where the realm's map has the cell
    /// under its sea but the voxel's ground is land (the two histories' coasts differ), the table is the nearest land cell's depth (`cell_depth`); a sample
    /// cell of a column under the realm's sea is treated alike. A bake with no map: the column's own table.
    pub fn table_in(&self, ci: u32, mx: f64, my: f64, ground_m: Option<f64>) -> Option<Table> {
        let ix = &self.cols[ci as usize];
        let base = ix.table;
        let Some(m) = &self.chem.maps else { return base };
        let submerged = self.chem.cols.get(ci as usize).is_some_and(|c| c.submerged);
        let (cx, cy) = ((mx / voxel::CELL_M).floor() as i32, (my / voxel::CELL_M).floor() as i32);
        let own = (cx, cy) == ix.at && !submerged;
        let in_map = cx >= 0 && cy >= 0 && cx < MAP_W && cy < MAP_H;
        if !own && !in_map {
            return if submerged { None } else { base };
        }
        let pan = base.is_some_and(|b| b.salt == Pores::Brine);
        // the realm's depth to the table here, and the realm's ground
        let (depth, spring, z_realm) = if own {
            let b = base?;
            (b.depth_m, b.spring, self.chem.cols[ci as usize].water.map_or(f64::from(m.z_m[(cy * MAP_W + cx) as usize]), |w| w.z_m))
        } else {
            let i = (cy * MAP_W + cx) as usize;
            if i >= m.z_m.len() {
                return base;
            }
            let land = m.z_m[i] > 0;
            let d = if land { (f64::from(m.z_m[i]) - f64::from(m.head_m[i])).max(0.0) } else { f64::from(self.cell_depth.get(i).copied().unwrap_or(f32::NAN)) };
            if !d.is_finite() {
                return if submerged { None } else { base };
            }
            (d, land && m.spring[i], f64::from(m.z_m[i]).max(0.0))
        };
        if pan && own {
            return base;
        }
        match ground_m {
            None => {
                let h = (z_realm - depth).max(0.0);
                Some(Table { depth_m: depth, salt_below_m: if pan { depth } else { (z_realm + self.delta * h).max(depth) }, salt: if pan { Pores::Brine } else { Pores::Sea }, spring })
            }
            Some(g) => {
                let d = depth.min(g.max(0.0));
                let h = (g - d).max(0.0);
                Some(Table { depth_m: d, salt_below_m: if pan { d } else { (g.max(0.0) + self.delta * h).max(d) }, salt: if pan { Pores::Brine } else { Pores::Sea }, spring: spring || d <= 0.0 })
            }
        }
    }

    /// The composition of a bed (a `Wets`) with its pores full of a kind of water at a depth: the banded one where the column has a profile.
    fn pick_w(&self, w: &Wets, pores: Pores, depth_m: f64) -> CompId {
        if w.bx == NO_BANDS || pores == Pores::Dry {
            return w.pick(pores);
        }
        let t = &self.band_tab[w.bx as usize];
        let i = aquifer::band_of(depth_m).saturating_sub(t.b0 as usize).min(t.ids.len() - 1);
        t.ids[i][match pores {
            Pores::Fresh => 0,
            Pores::Sea => 1,
            _ => 2,
        }]
    }

    /// What fills the pores of rock at a map point `depth_m` under the ground, by the chemistry column's own table.
    pub fn pores_at(&self, mx: f64, my: f64, depth_m: f64) -> Pores {
        self.table_at(mx, my).map_or(Pores::Dry, |t| t.pores_at(depth_m))
    }

    /// The composition of a voxel of material `mat` at a map point, `depth_m` under the ground (the voxel's own
    /// column's ground), `z` its height (for the veins' and pockets' pattern). Rock is wet from the chemistry column's own
    /// water table down and dry above it (`Wet::Table`): its pores hold the ground water, so its density is the whole
    /// weight a game lifts.
    pub fn comp_at(&self, mat: Mat, mx: f64, my: f64, z: f64, depth_m: f64) -> CompId {
        self.comp_in(mat, mx, my, z, depth_m, Wet::Table)
    }

    /// `comp_at` with what stands over the voxel's column told (`Wet`): under a sea or a lake the rock's pores are full.
    pub fn comp_in(&self, mat: Mat, mx: f64, my: f64, z: f64, depth_m: f64, wet: Wet) -> CompId {
        if (mat as usize) < 16 && mat != REGOLITH && mat != SAND {
            return self.fixed[mat as usize];
        }
        let Some(ci) = self.column_of(mx, my) else { return self.fixed[mat.min(15) as usize] };
        let pores = match wet {
            Wet::Under(SEA) => Pores::Sea,
            Wet::Under(FRESH) => Pores::Fresh,
            // WIRE v3: the sub-cell table (`table_sub`) where the world's voxels are attached (`attach_voxels`), else the 1 km table under the ground
            _ => self.table_for(None, None, ci, mx, my, z + depth_m).map_or(Pores::Dry, |t| t.pores_at(depth_m)),
        };
        self.comp_with_pores(mat, ci, mx, my, z, depth_m, pores)
    }

    /// WIRE v3: `comp_in` for a voxel of `v` (`at_voxel`, `chunk`): the sub-cell table under the voxels' own mean ground (`mg`'s, or the attached
    /// voxels' kept means, or read).
    #[allow(clippy::too_many_arguments)]
    pub fn comp_in_voxels(&self, v: &Voxels, mg: Option<&MeanGround>, mat: Mat, mx: f64, my: f64, z: f64, depth_m: f64, wet: Wet) -> CompId {
        if (mat as usize) < 16 && mat != REGOLITH && mat != SAND {
            return self.fixed[mat as usize];
        }
        let Some(ci) = self.column_of(mx, my) else { return self.fixed[mat.min(15) as usize] };
        let pores = match wet {
            Wet::Under(SEA) => Pores::Sea,
            Wet::Under(FRESH) => Pores::Fresh,
            _ => self.table_for(Some(v), mg, ci, mx, my, z + depth_m).map_or(Pores::Dry, |t| t.pores_at(depth_m)),
        };
        self.comp_with_pores(mat, ci, mx, my, z, depth_m, pores)
    }

    /// `comp_in` with the water of the pores decided by the caller (WIRE v2: `water_in` decides it by the sub-cell table, `table_sub`).
    pub(crate) fn comp_with_pores(&self, mat: Mat, ci: u32, mx: f64, my: f64, z: f64, depth_m: f64, pores: Pores) -> CompId {
        if (mat as usize) < 16 && mat != REGOLITH && mat != SAND {
            return self.fixed[mat as usize];
        }
        let col = &self.cols[ci as usize];
        // a perched body holds water over the table (`aquifer::perched_bodies`)
        let pores = if pores == Pores::Dry && col.aq.as_ref().is_some_and(|a| a.perched_at(depth_m).is_some()) { Pores::Fresh } else { pores };
        if mat == REGOLITH {
            return self.pick_w(&col.regolith.unwrap_or(self.fb[0]), pores, depth_m);
        }
        if mat == SAND {
            return self.pick_w(&col.sand.unwrap_or(self.fb[1]), pores, depth_m);
        }
        let Some(rock) = voxel::mat_rock(mat) else { return self.fixed[0] };
        let ri = ROCKS.iter().position(|&x| x == rock).unwrap();
        // the gem pockets and the veins, in the column's igneous beds
        for &(id, depth, per_km3) in &col.pockets {
            if (depth_m - depth).abs() < POCKET_BAND_M && self.in_pocket(mx, my, z, per_km3, id) {
                return id;
            }
        }
        if let Some((id, d0, d1)) = col.lode
            && depth_m >= d0
            && depth_m <= d1
            && self.in_vein(mx, my, z, ci)
        {
            return id;
        }
        let pick = |list: &Vec<BedIx>| -> Option<(f64, Wets)> { list.iter().map(|x| (dist(x, depth_m), x.w)).min_by(|a, b| a.0.total_cmp(&b.0)) };
        // the column's bed of the voxel's own rock, if one lies within `SAME_ROCK_M` of the depth
        if let Some((d, w)) = pick(&col.by_rock[ri])
            && d <= SAME_ROCK_M
        {
            return self.pick_w(&w, pores, depth_m);
        }
        // else the chemistry wins: the column's own bed at that depth, whatever the geology calls the rock
        if let Some((_, w)) = pick(&col.all) {
            return self.pick_w(&w, pores, depth_m);
        }
        // a column with no rock beds at all: the realm's mean of the rock, else a textbook mode
        self.rock_mean[ri].unwrap_or(self.fixed[0])
    }

    /// The rock the chemistry says a composition is (its class: rock, regolith, sand, water, air, deep).
    pub fn mat_of(&self, id: CompId) -> Mat {
        self.comp(id).mat
    }

    /// Where a composition's chemistry came from (see `Provenance`).
    pub fn provenance(&self, id: CompId) -> Provenance {
        match self.prov.get(id as usize) {
            Some(p) => *p,
            None => {
                assert!(self.made.get(id).is_some(), "composition {id} is neither the bake's nor made in play");
                Provenance::Made
            }
        }
    }

    /// The composition's stable key (`CompKey`): the same in every bake that holds the composition, whatever its `CompId` is there.
    pub fn key(&self, id: CompId) -> CompKey {
        match self.keys.get(id as usize) {
            Some(k) => *k,
            None => self.made.get(id).expect("a composition of the bake or made in play").1,
        }
    }

    /// The composition a key names in this makeup, or `None` where the bake no longer holds it (its column or bed is gone, or a
    /// bed there is another rock).
    pub fn id_of(&self, key: CompKey) -> Option<CompId> {
        match key {
            CompKey::Made { .. } => self.made.id_of(key),
            _ => self.by_key.get(&key).copied(),
        }
    }

    /// Whether a point lies in a vein: three sets of planar veins per `VEIN_CELL_M` cell, each a random plane through
    /// the cell, `VEIN_HALF_M` thick either side; the sets' share of the volume is about `VEIN_SHARE` (judgment).
    fn in_vein(&self, mx: f64, my: f64, z: f64, col: u32) -> bool {
        let c = VEIN_CELL_M;
        let (ix, iy, iz) = ((mx / c).floor() as i64, (my / c).floor() as i64, (z / c).floor() as i64);
        // a plane's slab of half width w in a cell of side c takes ~ 2w/c of it; sets needed for the share
        let per_cell = (VEIN_SHARE * c / (2.0 * VEIN_HALF_M)).max(0.0);
        let sets = per_cell.ceil() as u64;
        for k in 0..sets {
            let h = hash3(ix, iy, iz, (self.seed as u64) << 32 ^ (col as u64) << 8 ^ k);
            if unit(h) > per_cell / sets as f64 {
                continue;
            }
            let (a, b) = (unit(hash3(ix, iy, iz, h ^ 1)) * std::f64::consts::TAU, (unit(hash3(ix, iy, iz, h ^ 2)) * 2.0 - 1.0).acos());
            let n = [a.cos() * b.sin(), a.sin() * b.sin(), b.cos()];
            let o = [(ix as f64 + unit(hash3(ix, iy, iz, h ^ 3))) * c, (iy as f64 + unit(hash3(ix, iy, iz, h ^ 4))) * c, (iz as f64 + unit(hash3(ix, iy, iz, h ^ 5))) * c];
            let d = (mx - o[0]) * n[0] + (my - o[1]) * n[1] + (z - o[2]) * n[2];
            if d.abs() < VEIN_HALF_M {
                return true;
            }
        }
        false
    }

    /// Whether a point lies in a gem pocket: pockets scattered at `per_km3`, one at most per 50 m cell (judgment).
    fn in_pocket(&self, mx: f64, my: f64, z: f64, per_km3: f64, id: CompId) -> bool {
        let c = 50.0;
        let p_cell = (per_km3 * (c / 1000.0f64).powi(3)).min(1.0);
        let (ix, iy, iz) = ((mx / c).floor() as i64, (my / c).floor() as i64, (z / c).floor() as i64);
        let h = hash3(ix, iy, iz, (self.seed as u64) << 40 ^ u64::from(id));
        if unit(h) > p_cell {
            return false;
        }
        let o = [(ix as f64 + unit(hash3(ix, iy, iz, h ^ 7))) * c, (iy as f64 + unit(hash3(ix, iy, iz, h ^ 8))) * c, (iz as f64 + unit(hash3(ix, iy, iz, h ^ 9))) * c];
        (mx - o[0]).powi(2) + (my - o[1]).powi(2) + (z - o[2]).powi(2) < POCKET_R_M * POCKET_R_M
    }

    /// The composition of a voxel of the realm (a point of the map, `z` against the sea). Under the water that stands over the
    /// voxel's column (a sea, a lake) the rock's pores are full of it; elsewhere the chemistry column's own table says.
    pub fn at_voxel(&self, v: &Voxels, mx: f64, my: f64, z: f64) -> CompId {
        let col = v.column(mx, my, true);
        let mat = v.mat_in(&col, z);
        self.comp_in_voxels(v, None, mat, mx, my, z, col.ground - z, wet_of_column(&col))
    }

    /// A chunk's compositions, in `Voxels::chunk`'s order (x fastest, then y, then z): two bytes a voxel beside the
    /// chunk's one-byte materials.
    pub fn chunk(&self, v: &Voxels, cx: i32, cy: i32, cz: i32) -> Vec<CompId> {
        let n = CHUNK as i32;
        let mut out = vec![0 as CompId; CHUNK * CHUNK * CHUNK];
        // WIRE v3: the map cells' mean ground round the chunk, read once
        let mut mg = MeanGround::default();
        let (x0, y0, _) = v.metres(cx * n, cy * n, 0);
        let (x1, y1, _) = v.metres(cx * n + n, cy * n + n, 0);
        if self.mean_vox.get().is_none_or(|a| !std::ptr::eq(&**a, v)) {
            mg.fill(v, x0.min(x1), y0.min(y1), x0.max(x1), y0.max(y1));
        }
        let mgr = if mg.is_empty() { None } else { Some(&mg) };
        for y in 0..n {
            for x in 0..n {
                let (mx, my, _) = v.metres(cx * n + x, cy * n + y, 0);
                let col = v.column(mx, my, true);
                let wet = wet_of_column(&col);
                for z in 0..n {
                    let (_, _, mz) = v.metres(0, 0, cz * n + z);
                    let mat = v.mat_in(&col, mz);
                    out[((z * n + y) * n + x) as usize] = self.comp_in_voxels(v, mgr, mat, mx, my, mz, col.ground - mz, wet);
                }
            }
        }
        out
    }

    /// Give the globe's crust its own compositions (once, before the makeup is shared and before anything is made in play):
    /// per epoch its ridge's MORB as sea floor and its arc's melt as arc crust, each the melt's elements (mass fractions) in an
    /// igneous rock's common phases filled in a norm's order, the rest as trace (REACT v2: `fill_modes`, so the minerals hold
    /// exactly the elements; the textbook modes GLOBE v2 proposed held up to 24 % more of an element than the melt).
    pub fn with_globe(&mut self, chem: &super::globe::Chem) {
        if !self.globe_floor.is_empty() {
            return;
        }
        // REACT v2: the ids made in play follow the bake's; none may be made before the globe's are put in
        assert_eq!(self.made.len(), 0, "the globe's crust is put in before anything is made in play");
        for (e, (morb, arc)) in chem.morb.iter().zip(&chem.arc).enumerate() {
            for (ox, rock, is_arc) in [(morb, Rock::Seafloor, false), (arc, Rock::Tuff, true)] {
                let mut c = textbook(rock);
                c.name = format!("{} of epoch {e} (the globe's {})", rock.name(), if is_arc { "arc melt" } else { "ridge MORB" });
                // the source stays the textbook mode's `Source::Judgment`: the minerals are judged, the elements are the melt's
                // REACT v2: `el_of_oxides` gives MOLE fractions; a `Comp`'s elements are MASS fractions (taken as moles they put
                // 27 % more oxygen and ten times the hydrogen in the melt than it holds)
                let x = super::voxel_planet::el_of_oxides(ox);
                for i in 0..N_EL {
                    c.el[i] = x[i] * phase::atomic_weight(ELS[i]).unwrap_or(0.0);
                }
                normalise(&mut c.el);
                // REACT v2: the textbook's minerals filled to the melt's own elements, what they cannot hold as trace, so the
                // minerals hold exactly the elements (`fill_modes`)
                // judgment: the melt crystallised as an igneous rock's common phases, each in turn as far as the melt's elements
                // go, in a norm's order (ilmenite, the feldspars, the pyroxenes, the olivines, magnetite for the iron left, quartz last: the order of a
                // CIPW norm, not read here); the textbook's modes are not used
                use Mineral::Phase as P;
                let modes: Vec<(Mineral, f64)> = [Phase::Ilmenite, Phase::KFeldspar, Phase::Albite, Phase::Anorthite, Phase::Diopside, Phase::Hedenbergite, Phase::Enstatite, Phase::Ferrosilite, Phase::Forsterite, Phase::Fayalite, Phase::Magnetite, Phase::Quartz].iter().map(|&p| (P(p), 0.0)).collect();
                let (minerals, trace_el) = fill_modes(&modes, &c.el);
                c.minerals = minerals;
                c.trace_el = trace_el;
                self.comps.push(c);
                self.prov.push(Provenance::Judgment);
                let key = CompKey::Globe { epoch: e as u8, arc: is_arc };
                self.keys.push(key);
                let id = (self.comps.len() - 1) as CompId;
                self.by_key.insert(key, id);
                if is_arc { self.globe_arc.push(id) } else { self.globe_floor.push(id) }
            }
        }
        assert!(self.comps.len() < CompId::MAX as usize, "compositions fit two bytes");
        self.made = MadeReg::new(self.comps.len());
    }

    /// The composition of any point of the planet (m from its centre): the realm's voxels where the map is, the globe's crust
    /// elsewhere (its own crust where `with_globe` gave it one, else each of its rocks the realm's mean of that rock: judgment),
    /// the deep's layers under.
    pub fn at_planet(&self, p: &super::voxel_planet::Planet, pos: [f64; 3]) -> CompId {
        use super::voxel_planet::{GlobeLayer, Where};
        let mat = p.mat_at(pos);
        let r = (pos[0] * pos[0] + pos[1] * pos[1] + pos[2] * pos[2]).sqrt();
        let d = [pos[0] / r, pos[1] / r, pos[2] / r];
        match p.where_is(d) {
            Where::Realm(mx, my) => {
                let col = p.realm.column(mx, my, false);
                self.comp_in(mat, mx, my, r - p.radius_m, col.ground - (r - p.radius_m), wet_of_column(&col))
            }
            _ => {
                // the globe's own crust where its history made it (`with_globe`): the floor its epoch's MORB, arc crust and
                // a continent's crust more than half arc-made the arc's melt (the present epoch's)
                if let Some(r) = p.globe_rock_at(pos)
                    && let Some((_, share)) = r.made_of
                    && !self.globe_floor.is_empty()
                {
                    let now = self.globe_arc.len() - 1;
                    match r.layer {
                        GlobeLayer::Floor => return self.globe_floor[r.col.floor_epoch.min(now)],
                        GlobeLayer::ArcCrust => return self.globe_arc[now],
                        GlobeLayer::UpperCrust | GlobeLayer::LowerCrust if share > 0.5 => return self.globe_arc[now],
                        _ => {}
                    }
                }
                match voxel::mat_rock(mat) {
                    Some(rock) => self.rock_mean[ROCKS.iter().position(|&x| x == rock).unwrap()].unwrap_or(self.fixed[0]),
                    None => self.fixed[mat.min(15) as usize],
                }
            }
        }
    }

    /// A composition: the bake's, or one made in play (`register_made`). Panics on an id neither holds (`get` asks).
    pub fn comp(&self, id: CompId) -> &Comp {
        match self.comps.get(id as usize) {
            Some(c) => c,
            None => &self.made.get(id).expect("a composition of the bake or made in play").0,
        }
    }

    /// A composition, if the bake or the play holds it.
    pub fn get(&self, id: CompId) -> Option<&Comp> {
        self.comps.get(id as usize).or_else(|| self.made.get(id).map(|m| &m.0))
    }

    /// REACT v2. Register a composition made in play (a reaction's product, a mixture) under its key (`CompKey::Made`) and return
    /// its id: the same key twice is one composition (the first registered; the key is a hash of what it is, so the caller
    /// gives the same composition for the same key). Through `&self`, so a makeup shared in an `Arc` (the grain store's, the
    /// erosion's) takes it while its readers hold it. `None` when the key is not a made one or the ids are spent (`CompId` is
    /// two bytes; the made ones run from the bake's last + 1 to 65,534).
    pub fn register_made(&self, key: CompKey, comp: Comp) -> Option<CompId> {
        if !matches!(key, CompKey::Made { .. }) {
            return None;
        }
        self.made.register(key, comp)
    }

    /// How many compositions were made in play, and their ids (`comps.len()` up, in the order registered).
    pub fn made_len(&self) -> usize {
        self.made.len()
    }

    pub fn made_ids(&self) -> std::ops::Range<CompId> {
        let b = self.comps.len() as CompId;
        b..b + self.made.len() as CompId
    }

    /// REACT v2. The mixture of the makeup's compositions by mass (`parts`: id and kilograms; `mix`), its shares rounded to
    /// `1/quantum` of its mass (largest remainders; a part under half a quantum drops out), registered as made (`CompKey::Made`:
    /// the parts' keys and shares) and its id returned. A mixture of one composition is that composition. `None` when
    /// nothing is left of it or the ids are spent. The shares are what the mixture holds: placing it puts those shares in.
    pub fn register_mix(&self, parts: &[(CompId, f64)], quantum: u32) -> Option<CompId> {
        let mut agg: Vec<(CompId, f64)> = Vec::new();
        for &(id, kg) in parts {
            if !(kg > 0.0) {
                continue;
            }
            match agg.iter_mut().find(|x| x.0 == id) {
                Some(x) => x.1 += kg,
                None => agg.push((id, kg)),
            }
        }
        let tot: f64 = agg.iter().map(|x| x.1).sum();
        if agg.is_empty() || !(tot > 0.0) || quantum == 0 {
            return None;
        }
        // shares in whole quanta, largest remainders
        let mut q: Vec<(CompId, u32, f64)> = agg
            .iter()
            .map(|&(id, kg)| {
                let x = kg / tot * f64::from(quantum);
                (id, x.floor() as u32, x - x.floor())
            })
            .collect();
        let short = quantum - q.iter().map(|x| x.1).sum::<u32>();
        let mut ord: Vec<usize> = (0..q.len()).collect();
        ord.sort_by(|&a, &b| q[b].2.total_cmp(&q[a].2).then(q[a].0.cmp(&q[b].0)));
        for &i in ord.iter().take(short as usize) {
            q[i].1 += 1;
        }
        q.retain(|x| x.1 > 0);
        q.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        if q.len() == 1 {
            return Some(q[0].0);
        }
        // the key: the parts' own keys and their shares (the mixture is the same in any makeup that holds its parts)
        let mut what = Vec::new();
        what.extend_from_slice(&quantum.to_le_bytes());
        for &(id, n, _) in &q {
            self.key(id).write(&mut what);
            what.extend_from_slice(&n.to_le_bytes());
        }
        let key = CompKey::Made { from: fnv64(b"mixture"), book: fnv64(&what) };
        if let Some(id) = self.id_of(key) {
            return Some(id);
        }
        let comps: Vec<(&Comp, f64)> = q.iter().map(|&(id, n, _)| (self.comp(id), f64::from(n))).collect();
        let name = q.iter().map(|&(id, n, _)| format!("{} {:.0} %", self.comp(id).name, 100.0 * f64::from(n) / f64::from(quantum))).collect::<Vec<_>>().join(" + ");
        self.register_made(key, mix(&comps, &format!("mixture: {name}")))
    }

    /// The composition of a layer of the deep or of the waters and air.
    pub fn fixed(&self, mat: Mat) -> CompId {
        self.fixed[mat.min(15) as usize]
    }
}

// ───────────────────────── compositions made in play (REACT v2) ─────────────────────────

/// FNV-1a, 64 bits: the hash a made composition's key keeps of what it came from and what it is.
pub fn fnv64(b: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &x in b {
        h ^= u64::from(x);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// The compositions made in play: append-only slots (never freed while the makeup lives, so `Makeup::comp` hands out a plain
/// reference), a lock only round registering.
struct MadeReg {
    base: usize,
    slots: Box<[std::sync::OnceLock<Box<(Comp, CompKey)>>]>,
    next: std::sync::atomic::AtomicUsize,
    by_key: std::sync::Mutex<std::collections::HashMap<CompKey, CompId>>,
}

impl MadeReg {
    fn new(base: usize) -> MadeReg {
        // the ids left in two bytes, VOID (65,535) excepted
        let n = (CompId::MAX as usize).saturating_sub(base);
        MadeReg { base, slots: (0..n).map(|_| std::sync::OnceLock::new()).collect(), next: std::sync::atomic::AtomicUsize::new(0), by_key: std::sync::Mutex::new(std::collections::HashMap::new()) }
    }

    fn len(&self) -> usize {
        self.next.load(std::sync::atomic::Ordering::Acquire)
    }

    fn get(&self, id: CompId) -> Option<&(Comp, CompKey)> {
        let i = (id as usize).checked_sub(self.base)?;
        self.slots.get(i)?.get().map(|b| &**b)
    }

    fn id_of(&self, key: CompKey) -> Option<CompId> {
        self.by_key.lock().expect("the made compositions' keys").get(&key).copied()
    }

    fn register(&self, key: CompKey, comp: Comp) -> Option<CompId> {
        let mut map = self.by_key.lock().expect("the made compositions' keys");
        if let Some(&id) = map.get(&key) {
            return Some(id);
        }
        let i = self.next.load(std::sync::atomic::Ordering::Acquire);
        let slot = self.slots.get(i)?;
        let _ = slot.set(Box::new((comp, key)));
        self.next.store(i + 1, std::sync::atomic::Ordering::Release);
        let id = (self.base + i) as CompId;
        map.insert(key, id);
        Some(id)
    }
}

/// The mixture of compositions by mass (`parts`: a composition and its kilograms, or any weights in proportion): elements and
/// minerals add by kilogram (each sums to one), the glass's and the traces' own element fractions by each part's glass (trace)
/// mass, the bulk density is the total mass over the total volume (the parts' pores and what is in them included), the porosity
/// the volume-weighted one. Its material is the heaviest part's; its source a judgment (no chemistry of the seed holds a mixture;
/// `Provenance::Made` once registered). Its minerals hold exactly its elements when every part's do.
pub fn mix(parts: &[(&Comp, f64)], name: &str) -> Comp {
    let tot: f64 = parts.iter().map(|p| p.1.max(0.0)).sum();
    assert!(tot > 0.0, "a mixture of nothing");
    let mut el = [0.0; N_EL];
    let mut glass_el = [0.0; N_EL];
    let mut trace_el = [0.0; N_EL];
    let mut minerals: Vec<(Mineral, f64)> = Vec::new();
    let (mut vol, mut pore_vol) = (0.0, 0.0);
    let mut heavy = (parts[0].0.mat, f64::NEG_INFINITY);
    for &(c, kg) in parts {
        let kg = kg.max(0.0);
        let w = kg / tot;
        let (fg, ft) = (c.mineral(Mineral::Glass), c.mineral(Mineral::Trace));
        for e in 0..N_EL {
            el[e] += w * c.el[e];
            glass_el[e] += w * fg * c.glass_el[e];
            trace_el[e] += w * ft * c.trace_el[e];
        }
        for &(m, f) in &c.minerals {
            match minerals.iter_mut().find(|x| x.0 == m) {
                Some(x) => x.1 += w * f,
                None => minerals.push((m, w * f)),
            }
        }
        let v = kg / c.density.max(1.0e-9);
        vol += v;
        pore_vol += v * c.porosity;
        if kg > heavy.1 {
            heavy = (c.mat, kg);
        }
    }
    normalise(&mut glass_el);
    normalise(&mut trace_el);
    minerals.sort_by(|a, b| b.1.total_cmp(&a.1));
    Comp { name: name.to_string(), mat: heavy.0, source: Source::Judgment, minerals, el, glass_el, trace_el, density: tot / vol, porosity: pore_vol / vol }
}

const DEEPS: [Deep; 7] = [Deep::Wadsleyite, Deep::Ringwoodite, Deep::Majorite, Deep::Bridgmanite, Deep::Ferropericlase, Deep::CaPerovskite, Deep::Alloy];

/// A composition as bytes, whole (a saved edit of a made composition carries it: `grain`'s codec): its name, material, source,
/// minerals by mass and the element vectors as the f64s they are, so it reads back bit for bit.
pub fn write_comp(c: &Comp, out: &mut Vec<u8>) {
    let nm = c.name.as_bytes();
    let nl = nm.len().min(u16::MAX as usize);
    out.extend_from_slice(&(nl as u16).to_le_bytes());
    out.extend_from_slice(&nm[..nl]);
    out.push(c.mat);
    match c.source {
        Source::Bed(ci, b) => {
            out.push(0);
            out.extend_from_slice(&ci.to_le_bytes());
            out.extend_from_slice(&b.to_le_bytes());
        }
        Source::RealmMean(r) => {
            out.push(1);
            out.push(ROCKS.iter().position(|x| *x == r).expect("a rock") as u8);
        }
        Source::Lode(ci) => {
            out.push(2);
            out.extend_from_slice(&ci.to_le_bytes());
        }
        Source::Pocket(ci) => {
            out.push(3);
            out.extend_from_slice(&ci.to_le_bytes());
        }
        Source::Deep => out.push(4),
        Source::Judgment => out.push(5),
    }
    out.extend_from_slice(&(c.minerals.len() as u16).to_le_bytes());
    for &(m, f) in &c.minerals {
        let (tag, ix) = match m {
            Mineral::Phase(p) => (0u8, PHASES.iter().position(|x| *x == p).expect("a phase")),
            Mineral::Glass => (1, 0),
            Mineral::Salt(x) => (2, Salt::ALL.iter().position(|y| *y == x).expect("a salt")),
            Mineral::Gem(g) => (3, gems::GEMS.iter().position(|y| *y == g).expect("a gem")),
            Mineral::Deep(d) => (4, DEEPS.iter().position(|y| *y == d).expect("a deep mineral")),
            Mineral::Water => (5, 0),
            Mineral::Trace => (6, 0),
            Mineral::Gas => (7, 0),
        };
        out.push(tag);
        out.extend_from_slice(&(ix as u16).to_le_bytes());
        out.extend_from_slice(&f.to_le_bytes());
    }
    out.push(N_EL as u8);
    for v in [&c.el, &c.glass_el, &c.trace_el] {
        for x in v.iter() {
            out.extend_from_slice(&x.to_le_bytes());
        }
    }
    out.extend_from_slice(&c.density.to_le_bytes());
    out.extend_from_slice(&c.porosity.to_le_bytes());
}

/// A composition from the bytes `write_comp` made, and how many it took; `None` for bytes that are none (cut, or of a build with
/// another element list).
pub fn read_comp(b: &[u8]) -> Option<(Comp, usize)> {
    let mut i = 0usize;
    let mut take = |n: usize| -> Option<&[u8]> {
        let s = b.get(i..i + n)?;
        i += n;
        Some(s)
    };
    let u16_ = |s: &[u8]| u16::from_le_bytes([s[0], s[1]]);
    let f64_ = |s: &[u8]| f64::from_le_bytes(s.try_into().expect("eight bytes"));
    let u32_ = |s: &[u8]| u32::from_le_bytes(s.try_into().expect("four bytes"));
    let nl = u16_(take(2)?) as usize;
    let name = String::from_utf8(take(nl)?.to_vec()).ok()?;
    let mat = take(1)?[0];
    let source = match take(1)?[0] {
        0 => {
            let ci = u32_(take(4)?);
            Source::Bed(ci, u16_(take(2)?))
        }
        1 => Source::RealmMean(*ROCKS.get(take(1)?[0] as usize)?),
        2 => Source::Lode(u32_(take(4)?)),
        3 => Source::Pocket(u32_(take(4)?)),
        4 => Source::Deep,
        5 => Source::Judgment,
        _ => return None,
    };
    let nm = u16_(take(2)?) as usize;
    let mut minerals = Vec::with_capacity(nm);
    for _ in 0..nm {
        let tag = take(1)?[0];
        let ix = u16_(take(2)?) as usize;
        let m = match tag {
            0 => Mineral::Phase(*PHASES.get(ix)?),
            1 => Mineral::Glass,
            2 => Mineral::Salt(*Salt::ALL.get(ix)?),
            3 => Mineral::Gem(*gems::GEMS.get(ix)?),
            4 => Mineral::Deep(*DEEPS.get(ix)?),
            5 => Mineral::Water,
            6 => Mineral::Trace,
            7 => Mineral::Gas,
            _ => return None,
        };
        minerals.push((m, f64_(take(8)?)));
    }
    if take(1)?[0] as usize != N_EL {
        return None;
    }
    let mut vs = [[0.0f64; N_EL]; 3];
    for v in vs.iter_mut() {
        for x in v.iter_mut() {
            *x = f64_(take(8)?);
        }
    }
    let density = f64_(take(8)?);
    let porosity = f64_(take(8)?);
    let [el, glass_el, trace_el] = vs;
    Some((Comp { name, mat, source, minerals, el, glass_el, trace_el, density, porosity }, i))
}

/// What stands over a voxel column's ground: water (a sea, a lake, a river) fills the rock's pores under it. (`Makeup::comp_in`'s
/// `wet` for a voxel of this column: `at_voxel`, `chunk` and the grain store's realm ground all ask it.)
pub fn wet_of_column(col: &voxel::Column) -> Wet {
    if col.water_top > col.ground && (col.water_mat == SEA || col.water_mat == FRESH) { Wet::Under(col.water_mat) } else { Wet::Table }
}

fn dist(a: &BedIx, d: f64) -> f64 {
    if d < a.top {
        a.top - d
    } else if d > a.bot {
        d - a.bot
    } else {
        0.0
    }
}

/// A composition of fixed mineral fractions (elements from their formulas).
fn of_minerals(name: &str, mat: Mat, source: Source, minerals: &[(Mineral, f64)], density: f64, porosity: f64) -> Comp {
    let mut el = [0.0; N_EL];
    for &(m, f) in minerals {
        if let (Some(fo), Some(mm)) = (m.formula(), m.molar_mass()) {
            add_formula(&mut el, &fo, f / mm);
        }
    }
    normalise(&mut el);
    let mut minerals = minerals.to_vec();
    minerals.sort_by(|a, c| c.1.total_cmp(&a.1));
    Comp { name: name.to_string(), mat, source, minerals, el, glass_el: [0.0; N_EL], trace_el: [0.0; N_EL], density, porosity }
}

/// The same solids with a new porosity: a rock loosened into a soil or a sand keeps its minerals, its bulk density is the
/// solids' (its old density over the old solid share) times the new solid share.
fn loosen(c: &Comp, porosity: f64) -> Comp {
    let solid = c.density / (1.0 - c.porosity).max(1e-9);
    Comp { density: solid * (1.0 - porosity), porosity, ..c.clone() }
}

/// REACT v2. Minerals of a composition whose elements are given (`el`, mass fractions) and whose minerals are judged (`modes`,
/// phases by mass): the modes scaled down together until no element is over the book, then each phase in turn filled with
/// what the elements still hold, the rest as `Mineral::Trace` (its element fractions returned). The minerals then hold
/// exactly the elements. A mode without a formula is dropped.
fn fill_modes(modes: &[(Mineral, f64)], el: &[f64; N_EL]) -> (Vec<(Mineral, f64)>, [f64; N_EL]) {
    let aw = |e: El| phase::atomic_weight(e).unwrap_or(0.0);
    // moles per kilogram of each element, and of each phase
    let have: Vec<f64> = (0..N_EL).map(|i| if aw(ELS[i]) > 0.0 { el[i] * 1000.0 / aw(ELS[i]) } else { 0.0 }).collect();
    let ph: Vec<(Mineral, Vec<(El, i64)>, f64)> = modes.iter().filter_map(|&(m, f)| Some((m, m.formula()?, m.molar_mass()?)).map(|(m, fo, mm)| (m, fo, f * 1000.0 / mm))).collect();
    let mut placed = vec![0.0f64; N_EL];
    for (_, fo, x) in &ph {
        for &(e, n) in fo {
            placed[e as usize] += x * n as f64;
        }
    }
    let s = (0..N_EL).filter(|&i| placed[i] > 0.0).map(|i| have[i] / placed[i]).fold(1.0f64, f64::min).max(0.0);
    let mut x: Vec<f64> = ph.iter().map(|p| p.2 * s).collect();
    let mut used = vec![0.0f64; N_EL];
    for (k, (_, fo, _)) in ph.iter().enumerate() {
        for &(e, n) in fo {
            used[e as usize] += x[k] * n as f64;
        }
    }
    for (k, (_, fo, _)) in ph.iter().enumerate() {
        let more = fo.iter().filter(|f| f.1 > 0).map(|&(e, n)| ((have[e as usize] - used[e as usize]) / n as f64).max(0.0)).fold(f64::INFINITY, f64::min);
        if more.is_finite() && more > 0.0 {
            x[k] += more;
            for &(e, n) in fo {
                used[e as usize] += more * n as f64;
            }
        }
    }
    let mut minerals: Vec<(Mineral, f64)> = Vec::new();
    for (k, (m, _, _)) in ph.iter().enumerate() {
        let kg = x[k] * m.molar_mass().unwrap_or(0.0) / 1000.0;
        if kg > 0.0 {
            minerals.push((*m, kg));
        }
    }
    let mut trace = [0.0f64; N_EL];
    for i in 0..N_EL {
        trace[i] = ((have[i] - used[i]).max(0.0) * aw(ELS[i]) / 1000.0).min(el[i]);
    }
    let tg: f64 = trace.iter().sum();
    if tg > 0.0 {
        minerals.push((Mineral::Trace, tg));
    }
    let tot: f64 = minerals.iter().map(|m| m.1).sum();
    for m in minerals.iter_mut() {
        m.1 /= tot.max(1e-300);
    }
    minerals.sort_by(|a, b| b.1.total_cmp(&a.1));
    normalise(&mut trace);
    (minerals, trace)
}

/// A rock no chemistry column holds (judgment: textbook modes, marked `Source::Judgment`).
fn textbook(r: Rock) -> Comp {
    use Mineral::Phase as P;
    let mat = voxel::rock_mat(r);
    let m: Vec<(Mineral, f64)> = match r {
        Rock::Granite => vec![(P(Phase::Quartz), 0.3), (P(Phase::KFeldspar), 0.35), (P(Phase::Albite), 0.25), (P(Phase::Muscovite), 0.05), (P(Phase::Annite), 0.05)],
        Rock::Basalt | Rock::Seafloor => vec![(P(Phase::Anorthite), 0.3), (P(Phase::Albite), 0.15), (P(Phase::Diopside), 0.3), (P(Phase::Forsterite), 0.15), (P(Phase::Magnetite), 0.05), (P(Phase::Ilmenite), 0.05)],
        Rock::Sandstone | Rock::Quartzite => vec![(P(Phase::Quartz), 0.85), (P(Phase::KFeldspar), 0.1), (P(Phase::Kaolinite), 0.05)],
        Rock::Shale | Rock::Slate | Rock::Schist => vec![(P(Phase::Illite), 0.45), (P(Phase::Quartz), 0.3), (P(Phase::Kaolinite), 0.15), (P(Phase::Albite), 0.1)],
        Rock::Limestone | Rock::Chalk | Rock::Marble => vec![(P(Phase::Calcite), 0.95), (P(Phase::Quartz), 0.05)],
        Rock::Salt => vec![(P(Phase::Halite), 0.9), (P(Phase::Anhydrite), 0.1)],
        Rock::Ironstone => vec![(P(Phase::Hematite), 0.4), (P(Phase::Goethite), 0.2), (P(Phase::Quartz), 0.4)],
        Rock::Coal | Rock::Peat => vec![(P(Phase::Organic), 0.8), (P(Phase::Kaolinite), 0.1), (P(Phase::Quartz), 0.1)],
        Rock::Gneiss => vec![(P(Phase::Quartz), 0.3), (P(Phase::KFeldspar), 0.25), (P(Phase::Albite), 0.25), (P(Phase::Annite), 0.1), (P(Phase::Almandine), 0.1)],
        Rock::Tuff => vec![(P(Phase::Albite), 0.4), (P(Phase::Quartz), 0.2), (P(Phase::Smectite), 0.3), (P(Phase::KFeldspar), 0.1)],
        Rock::Breccia => vec![(P(Phase::Quartz), 0.4), (P(Phase::Albite), 0.3), (P(Phase::Calcite), 0.3)],
    };
    // dry: 2,650 kg/m3 of solid less the 5 % pores
    of_minerals(&format!("{} (textbook mode)", r.name()), mat, Source::Judgment, &m, 2650.0 * 0.95, 0.05)
}

/// The mantle's minerals in each of its three layers, as moles of formula units, from the seed's own mantle (its element
/// moles `m`): the major elements (Si, Mg, Fe, Ca, Al) are put into the layer's minerals by mass balance, every Mg-Fe phase at the
/// mantle's own Mg# (judgment: one Fe-Mg distribution coefficient of 1 for every phase; the real ones are 0.3 to 1 and
/// are measured at the layer's pressures, which no source of this seed's chemistry holds), and what is left (the minor
/// elements, and the FeO of the lower mantle's ferropericlase) is the layer's `Mineral::Trace`.
///
/// UPPER MANTLE (a spinel / garnet peridotite): olivine (forsterite and fayalite), orthopyroxene (enstatite and ferrosilite),
/// clinopyroxene (diopside and hedenbergite: all the Ca), garnet (pyrope and almandine: all the Al, two Al a formula unit).
/// TRANSITION ZONE: wadsleyite and ringwoodite (the olivine's formula, half and half), majorite garnet (the pyroxene's formula in
/// the garnet structure: Mg4Si4O12, and its Fe end as the table's ferrosilite, two Fe2Si2O6 to a Fe4Si4O12), the Al in pyrope-almandine
/// and the Ca in calcium perovskite (judgment: the Ca leaves the garnet for CaSiO3 over the layer, as it does by 600 km).
/// LOWER MANTLE: bridgmanite (MgSiO3, and its Fe end as the table's ferrosilite: the same formula), periclase's Mg end of the
/// ferropericlase, calcium perovskite, and the Al as corundum's formula (judgment: bridgmanite takes its Al by a coupled
/// substitution this table does not itemise).
///
/// JUDGMENT: the Fe end-members of the high-pressure phases are the table's phases of the same formula, whose polymorph (and
/// elastic numbers) are the surface mineral's (fayalite for the Fe2SiO4 of wadsleyite and ringwoodite, ferrosilite for the FeSiO3
/// of majorite and bridgmanite): `Deep` has no Fe end-members (adding them would break every exhaustive match on `Deep`). The
/// FeO of ferropericlase has no phase of its formula in the table: it is in the layer's trace, with its oxygen.
fn mantle_modes(m: &[f64; N_EL]) -> [Vec<(Mineral, f64)>; 3] {
    use Mineral::{Deep as D, Phase as P};
    let g = |e: El| m[e as usize].max(0.0);
    let (mg, fe, si, ca, al) = (g(El::Mg), g(El::Fe), g(El::Si), g(El::Ca), g(El::Al));
    let mm = mg + fe;
    let x = if mm > 0.0 { mg / mm } else { 1.0 };
    let (n_gt, n_ca) = (al / 2.0, ca);
    // upper: the olivine and the orthopyroxene from what is left of the silicon and of the Mg + Fe
    let si_rem = (si - 3.0 * n_gt - 2.0 * n_ca).max(0.0);
    let m_rem = (mm - 3.0 * n_gt - n_ca).max(0.0);
    let n_ol = (m_rem - si_rem).max(0.0);
    let n_opx = ((2.0 * si_rem - m_rem) / 2.0).max(0.0);
    let upper = vec![
        (P(Phase::Forsterite), n_ol * x),
        (P(Phase::Fayalite), n_ol * (1.0 - x)),
        (P(Phase::Enstatite), n_opx * x),
        (P(Phase::Ferrosilite), n_opx * (1.0 - x)),
        (P(Phase::Diopside), n_ca * x),
        (P(Phase::Hedenbergite), n_ca * (1.0 - x)),
        (P(Phase::Pyrope), n_gt * x),
        (P(Phase::Almandine), n_gt * (1.0 - x)),
    ];
    // transition zone: Si_rem = n_ol + 4 n_mj, Mg+Fe_rem = 2 n_ol + 4 n_mj
    let si_t = (si - 3.0 * n_gt - n_ca).max(0.0);
    let m_t = (mm - 3.0 * n_gt).max(0.0);
    let n_olt = (m_t - si_t).max(0.0);
    let n_mj = ((2.0 * si_t - m_t) / 4.0).max(0.0);
    let tz = vec![
        (D(Deep::Wadsleyite), n_olt * 0.5 * x),
        (D(Deep::Ringwoodite), n_olt * 0.5 * x),
        (P(Phase::Fayalite), n_olt * (1.0 - x)),
        (D(Deep::Majorite), n_mj * x),
        (P(Phase::Ferrosilite), 2.0 * n_mj * (1.0 - x)),
        (P(Phase::Pyrope), n_gt * x),
        (P(Phase::Almandine), n_gt * (1.0 - x)),
        (D(Deep::CaPerovskite), n_ca),
    ];
    // lower mantle: Si = n_bm + n_ca, Mg + Fe = n_bm + n_fp
    let n_bm = (si - n_ca).max(0.0);
    let n_fp = (mm - n_bm).max(0.0);
    let lower = vec![
        (D(Deep::Bridgmanite), n_bm * x),
        (P(Phase::Ferrosilite), n_bm * (1.0 - x) / 2.0),
        (D(Deep::Ferropericlase), n_fp * x),
        (D(Deep::CaPerovskite), n_ca),
        (P(Phase::Corundum), n_gt),
    ];
    [upper, tz, lower]
}

/// A layer of the deep: its minerals (moles of formula units, `mantle_modes`) over the seed's mantle (element moles `m`), the
/// remainder of each element the minerals' formulas do not take as its `Mineral::Trace`, so that the elements are the seed's own
/// mantle exactly and the minerals' formulas hold the major ones (a mantle too poor in an element for the minerals asked is
/// clamped: the elements are then the minerals', renormalised).
fn deep_of(name: &str, mat: Mat, modes: &[(Mineral, f64)], m: &[f64; N_EL], density: f64) -> Comp {
    let aw = |i: usize| phase::atomic_weight(ELS[i]).unwrap_or(0.0);
    let mut taken = [0.0f64; N_EL];
    let mut minerals: Vec<(Mineral, f64)> = Vec::new();
    for &(mn, n) in modes {
        if n <= 0.0 {
            continue;
        }
        let (Some(fo), Some(mmass)) = (mn.formula(), mn.molar_mass()) else { continue };
        add_formula(&mut taken, &fo, n);
        minerals.push((mn, n * mmass));
    }
    let mut trace_el = [0.0f64; N_EL];
    for i in 0..N_EL {
        trace_el[i] = (m[i].max(0.0) * aw(i) - taken[i]).max(0.0);
    }
    let trace_g: f64 = trace_el.iter().sum();
    let mut el = [0.0; N_EL];
    for i in 0..N_EL {
        el[i] = taken[i] + trace_el[i];
    }
    if trace_g > 0.0 {
        minerals.push((Mineral::Trace, trace_g));
    }
    let total: f64 = minerals.iter().map(|x| x.1).sum();
    for x in minerals.iter_mut() {
        x.1 /= total.max(1e-300);
    }
    minerals.sort_by(|a, c| c.1.total_cmp(&a.1));
    normalise(&mut el);
    normalise(&mut trace_el);
    Comp { name: name.to_string(), mat, source: Source::Deep, minerals, el, glass_el: [0.0; N_EL], trace_el, density, porosity: 0.0 }
}

/// The deep's layers (the seed's own mantle and core), the waters, the air, and fallbacks for sand and regolith.
fn fixed_comps(seed: u32, comps: &[Comp], rock_mean: &[Option<CompId>], waters: &Waters) -> Vec<(Mat, Comp, Provenance)> {
    use Mineral::{Deep as D, Phase as P};
    use super::cave_dressing::{ARAGONITE, FLOWSTONE, GYPSUM, HALITE};
    let cosmos = Cosmos::of_with(seed, Disc::Sossi2022);
    let body = cosmos.bodies[cosmos.home.index];
    // element masses: the mantle's (the silicate stock) and the core's (`Body::core_parts`)
    // (`Body::rock`, `silicate_stock` and `core_parts` are MASSES of each element in pico-Earths, not moles: `chem::mantle`'s
    // `oxide_masses` reads `s[el]` as "el_mass")
    let to_frac = |s: &[i64; N_EL]| -> [f64; N_EL] {
        let mut v = s.map(|x| x.max(0) as f64);
        normalise(&mut v);
        v
    };
    let stock = mantle::silicate_stock(&body);
    // the mantle's moles (in the stock's unit of mass per atomic weight): what the minerals' formulas are balanced against
    let mut mantle_mol: [f64; N_EL] = stock.map(|x| x.max(0) as f64);
    for (i, m) in mantle_mol.iter_mut().enumerate() {
        *m /= phase::atomic_weight(ELS[i]).filter(|&w| w > 0.0).unwrap_or(f64::INFINITY);
    }
    let core_el = to_frac(&body.core_parts());
    let [m_upper, m_tz, m_lower] = mantle_modes(&mantle_mol);
    // PREM's densities in each layer (source notes: prem.md), mid-layer (judgment: one density a layer; the seed's iron-richer
    // mantle would weigh more, PREM is Earth's)
    let upper = deep_of("peridotite (the upper mantle)", MANTLE, &m_upper, &mantle_mol, 3380.0);
    let tz = deep_of("the transition zone", TRANSITION, &m_tz, &mantle_mol, 3720.0);
    let lower = deep_of("the lower mantle", LOWER_MANTLE, &m_lower, &mantle_mol, 4900.0);
    let core = |name: &str, mat: Mat, density: f64| Comp {
        name: name.to_string(),
        mat,
        source: Source::Deep,
        minerals: vec![(D(Deep::Alloy), 1.0)],
        el: core_el,
        glass_el: [0.0; N_EL],
        trace_el: [0.0; N_EL],
        density,
        porosity: 0.0,
    };
    let outer = core("the outer core (molten)", CORE, 10900.0);
    let inner = core("the inner core", INNER_CORE, 12900.0);
    // the waters: the chemistry's own sea and rivers (`Waters`), else a judgment (marked)
    let (sea_src, sea_pv) = if waters.own_sea { (Source::Bed(REALM_WATER, REALM_SEA), Provenance::RealmSea) } else { (Source::Judgment, Provenance::Judgment) };
    let (riv_src, riv_pv) = if waters.own_rivers { (Source::Bed(REALM_WATER, REALM_RIVERS), Provenance::RealmRivers) } else { (Source::Judgment, Provenance::Judgment) };
    let water = comp_of_fluid(&waters.fresh, FRESH, riv_src);
    let sea = comp_of_fluid(&waters.sea, SEA, sea_src);
    // the air: a lifeless world's (no free oxygen; judgment: nitrogen, argon, a trace of CO2)
    let mut air_el = [0.0; N_EL];
    air_el[El::N as usize] = 0.986;
    air_el[El::C as usize] = 0.0001;
    air_el[El::O as usize] = 0.0003;
    air_el[El::Ar as usize] = 0.0136;
    normalise(&mut air_el);
    let air = Comp { name: "air (no free oxygen)".into(), mat: AIR, source: Source::Judgment, minerals: vec![(Mineral::Gas, 1.0)], el: air_el, glass_el: [0.0; N_EL], trace_el: [0.0; N_EL], density: 1.2, porosity: 1.0 };
    let (sand, sand_pv) = match rock_mean[ROCKS.iter().position(|&r| r == Rock::Sandstone).unwrap()] {
        Some(id) if matches!(comps[id as usize].source, Source::RealmMean(_)) => {
            let mut c = loosen(&comps[id as usize], 0.4);
            c.name = "sand (the realm's sandstone, loose)".into();
            c.mat = SAND;
            (c, Provenance::Mean(Rock::Sandstone))
        }
        _ => (of_minerals("sand", SAND, Source::Judgment, &[(P(Phase::Quartz), 0.9), (P(Phase::KFeldspar), 0.1)], 2650.0 * 0.6, 0.4), Provenance::Judgment),
    };
    // judgment: a quartz-kaolinite-smectite-goethite soil of 35 % pores, dry (2,650 kg/m3 of solid)
    let regolith = of_minerals("regolith", REGOLITH, Source::Judgment, &[(P(Phase::Quartz), 0.4), (P(Phase::Kaolinite), 0.3), (P(Phase::Smectite), 0.2), (P(Phase::Goethite), 0.1)], 2650.0 * 0.65, 0.35);
    vec![
        (AIR, air, Provenance::Judgment),
        (SEA, sea, sea_pv),
        (FRESH, water, riv_pv),
        (MANTLE, upper, Provenance::Deep),
        (TRANSITION, tz, Provenance::Deep),
        (LOWER_MANTLE, lower, Provenance::Deep),
        (CORE, outer, Provenance::Deep),
        (INNER_CORE, inner, Provenance::Deep),
        (SAND, sand, sand_pv),
        (REGOLITH, regolith, Provenance::Judgment),
        // what cave water lays down (`cave_dressing`). judgment: the shares, densities and porosities
        (FLOWSTONE, of_minerals("flowstone", FLOWSTONE, Source::Judgment, &[(P(Phase::Calcite), 0.96), (P(Phase::Goethite), 0.04)], 2500.0, 0.08), Provenance::Judgment),
        (ARAGONITE, of_minerals("aragonite frostwork", ARAGONITE, Source::Judgment, &[(P(Phase::Aragonite), 1.0)], 2400.0, 0.18), Provenance::Judgment),
        (GYPSUM, of_minerals("gypsum (selenite)", GYPSUM, Source::Judgment, &[(P(Phase::Gypsum), 1.0)], 2300.0, 0.02), Provenance::Judgment),
        (HALITE, of_minerals("rock salt, grown in a cave", HALITE, Source::Judgment, &[(P(Phase::Halite), 1.0)], 2100.0, 0.05), Provenance::Judgment),
    ]
}

#[cfg(test)]
#[path = "../../tests/world/makeup__tests.rs"]
mod tests;
