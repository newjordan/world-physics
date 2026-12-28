//! Liquids that move: water, lava and the steam between them, on the world's own voxels, a box of it at a time (the
//! region round a player for a game, a place for a film).
//!
//! THE METHOD (docs/WORLD-LIQUID.md has the whole of it):
//!
//! - **Cells.** The region is cut into cubes of side `h` (1 m for a game, half a metre for film). A cell is rock (the
//!   world's own material, `voxel::is_solid`) or open. An open cell holds water and lava (lava under water, the denser
//!   at the bottom), and lava that has set (`frozen`) as a floor that rises in it until the cell is rock. Every mass is
//!   a whole number of grams, and every move takes a whole number of grams from one cell and gives it to another: the
//!   books are exact, step after step, on any machine.
//! - **Weight.** Each liquid's pressure is the weight of what stands on it, read down each column (`potentials`). Water
//!   in an open cell under a full one carries that cell's pressure, so a basin, a shaft, a flooded passage all hold
//!   their head; a cell full to a rock roof takes its pressure from the liquid pressed into it past its volume (a
//!   stiffened compressibility, `HEAD_STIFF_M`: judgment, the liquid's real stiffness would need a step a thousand times
//!   shorter). The potential of a liquid in a cell is its pressure over its density plus `g z` at its layer's base.
//! - **Flow.** Between every pair of open neighbours (six faces, up and down included) each liquid has a flux that the
//!   difference of its potentials accelerates (the "virtual pipes" of O'Brien & Hodgins 1995 and Mei, Decaudin & Hu
//!   2007, carried to three dimensions and two liquids), checked by the liquid's own friction: water's turbulent drag
//!   (judgment), lava's viscosity by Jeffreys' law for a sheet and its Bingham yield strength (`props`). Out of a cell
//!   flows no more than it holds (fluxes scaled). Liquid in a cell over open air falls; liquid level with its
//!   neighbours rests; heavier lava runs in under water and the water is pressed out over it.
//! - **Heat.** Lava loses heat from its top by radiation and convection to the air (through its crust: Shaw's growth
//!   law), by conduction into the rock it lies on, and to water it touches (boiling). It crystallises at the rate
//!   lava is seen to (Cashman et al.), its latent heat coming out as it does, its viscosity rising with its crystals;
//!   it sets when it can no longer flow. Lava that set with few crystals is glass: in water, hyaloclastite where it
//!   met the water at its surface and broke, pillows where it oozed under; in air, glassy crust. Water heated past its
//!   boiling point (at its own pressure) boils: the steam's mass is the heat over the latent heat.
//! - **Steam** (`gas`) is a field of vapour and condensed mist in the air on a coarser grid: lifted by its lightness
//!   in the world's air, carried by an incompressible flow, mixing, condensing as it cools (the mist is what is seen),
//!   the mist settling back as water.
//!
//! Units: metres, seconds, kilograms (grams for the books), kelvin, pascals (gauge for liquid pressure; the air's own
//! pressure added where a liquid boils). Coordinates are the map's: x east, y south, z up against today's sea; a cell
//! (i, j, k) has its middle at (x0 + (i + 0.5) h, y0 + (j + 0.5) h, z0 + (k + 0.5) h).

pub mod gas;
pub mod ground;
pub mod heat;
pub mod par;
pub mod props;

use std::collections::HashMap;

use par::Shared;
use props::{Ambient, Melt};

use super::voxel::{self, Mat, Voxels};

/// A brick's side, cells. Storage and work are by bricks: only those with liquid (and their neighbours) are kept.
pub const B: usize = 8;
const BC: usize = B * B * B;
const NONE: u32 = u32::MAX;

/// judgment: the head (m) that one whole cell's volume pressed into a full cell stands for: 1 % past full is 30 m of
/// head. The real liquid is 50 times stiffer (water's bulk modulus 2.2 GPa is 170 km of head at this world's g), which
/// an explicit step could not follow; at this stiffness a flooded passage under 30 m of water holds 1 % more than its
/// volume, and the step stays stable at `h / sqrt(g HEAD_STIFF_M)` (12 ms at a metre).
pub const HEAD_STIFF_M: f64 = 3000.0;

/// judgment: water's drag. A turbulent bed friction c_f u|u| / d with c_f 0.004 (the order of a smooth channel's), and a
/// linear calming 0.2 /s standing for what a metre's grid cannot resolve (waves breaking, jets' turbulence, the losses
/// where a passage opens into a pool): without it a sloshing basin rings for minutes. Water thinner than `WATER_FILM_M` does not run sideways
/// (it wets the ground and stays: a film's surface tension and the bed's roughness).
pub const WATER_CF: f64 = 0.004;
pub const WATER_CALM: f64 = 0.2;
pub const WATER_FILM_M: f64 = 0.001;

/// judgment: the fastest a liquid moves through a face, m/s, a guard on the explicit step only (water falling 50 m
/// reaches 36 m/s in this world's pull).
pub const V_MAX: f64 = 40.0;

/// Sleeping (cost only): a brick still for this many sub-steps among still bricks sleeps; a face whose potentials differ
/// by more than `PHI_WAKE` (J/kg: 0.1 mm of head) wakes it; a face slower than `F_STILL` (m/s) is still, and a cell
/// changing by `QUIET_G` or less. Kept bricks are
/// tended every `TEND_EVERY` sub-steps (liquid crosses at most one cell a sub-step, a brick is 8).
const Q_SLEEP: u16 = 16;
const PHI_WAKE: f32 = 1.3e-3;
const F_STILL: f32 = 5.0e-3;
/// Grams a cell may gain or lose in a sub-step and still count as still (a pressed cell's last grams rocking): this or a
/// ten-thousandth of what it holds.
const QUIET_G: i64 = 5;
const TEND_EVERY: u64 = 4;
/// judgment: a cell carries the weight of the liquid standing on it in proportion over its last 5 % of fill (stable
/// where a step switch is not; at rest every cell under a surface is full and carries all of it).
const CARRY_RAMP: f64 = 0.05;
/// judgment: water over a cell at least this full of water that stands on something is a pool's surface (its crest),
/// carried as standing water, not a free jet; a jet landing in the pool stops at its surface (a jet's cells over air or
/// over a falling cell are free as before).
const POOL_TOP: f64 = 0.5;
/// judgment: a face between two full cells (a pressed passage) is calmed by 1 /s more (the explicit pressure waves'
/// ringing; a flow driven by 1 m of head over a metre still runs at 13 m/s).
const PRESSED_CALM: f64 = 1.0;
/// A cell within this share of full counts as full for its faces' calming and momentum (whole grams leave a deep
/// cell a few grams short).
const FULL_TOL: f64 = 1.0e-3;
/// Grams under which a cell's liquid moves as one parcel (`drip`).
const SMALL_G: i32 = 1000;
/// The end depth of a free overfall: at the brink the water stands 0.715 of the critical depth (Rouse 1936; quoted in
/// `source notes: falling-jet.md`), so it leaves at sqrt(g y) / 0.715^1.5 for the depth y over the brink (q = sqrt(g)
/// y_c^1.5 through y_b = 0.715 y_c). A face out of standing water into a cell where it falls free runs no faster than
/// this for the head over the face's base: the faces have no curvature of the stream at a brink to hold it back.
const BRINK_END: f64 = 0.715;
/// `drip`'s mark of a free jet's water moving sideways whole through a face (the face's `FACES` index under it).
const PARCEL: u8 = 0x40;

/// A box of the map, cut into cells.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Region {
    /// The north-west-bottom corner (map metres, z against the sea).
    pub x0: f64,
    pub y0: f64,
    pub z0: f64,
    /// A cell's side, m.
    pub h: f64,
    /// Cells along x, y, z.
    pub n: [usize; 3],
}

impl Region {
    /// LIVE CYCLE v5: a depth band of the cell level `k` (its centre against the sea at z = 0): 0 over the sea, then 0-4, 4-8, 8-12, 12-16, 16-24, 24-32, over 32 m deep.
    pub fn depth_band(&self, k: usize) -> usize {
        let d = -(self.z0 + (k as f64 + 0.5) * self.h);
        if d < 0.0 { 0 } else if d < 16.0 { 1 + (d / 4.0) as usize } else if d < 32.0 { 5 + ((d - 16.0) / 8.0) as usize } else { 7 }
    }
}

impl Region {
    pub fn cells(&self) -> usize {
        self.n[0] * self.n[1] * self.n[2]
    }
    pub fn centre(&self, i: usize, j: usize, k: usize) -> [f64; 3] {
        [self.x0 + (i as f64 + 0.5) * self.h, self.y0 + (j as f64 + 0.5) * self.h, self.z0 + (k as f64 + 0.5) * self.h]
    }
    /// The cell holding a point, if it is inside.
    pub fn cell_of(&self, p: [f64; 3]) -> Option<(usize, usize, usize)> {
        let f = |v: f64, o: f64, n: usize| {
            let c = ((v - o) / self.h).floor();
            (c >= 0.0 && (c as usize) < n).then_some(c as usize)
        };
        Some((f(p[0], self.x0, self.n[0])?, f(p[1], self.y0, self.n[1])?, f(p[2], self.z0, self.n[2])?))
    }
}

/// Which liquid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Water,
    Lava,
}

/// A steady source (a spring, a breach, a vent): kilograms a second into the cell at a point, at a temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Source {
    pub at: [f64; 3],
    pub kind: Kind,
    pub kg_s: f64,
    pub t_k: f64,
    /// Seconds of the sim's clock between which it runs.
    pub from_s: f64,
    pub to_s: f64,
}

/// How lava set (`Liquids::frozen_texture`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Set {
    /// Crystalline: cooled slowly enough to grow its crystals (a flow's interior).
    Crystalline,
    /// Glass in air: a flow's chilled crust (tachylite).
    GlassyCrust,
    /// Glass broken by the water it met at its surface: hyaloclastite (`chem::quench::Contact::Fragmenting`).
    Hyaloclastite,
    /// Glass that oozed out under water: pillows (`chem::quench::Contact::Effusive`).
    Pillow,
}

impl Set {
    pub const ALL: [Set; 4] = [Set::Crystalline, Set::GlassyCrust, Set::Hyaloclastite, Set::Pillow];
    fn code(self) -> u8 {
        self as u8 + 1
    }
    fn of_code(c: u8) -> Option<Set> {
        Set::ALL.get(usize::from(c).wrapping_sub(1)).copied()
    }
    /// The rock the voxels call it (the same mapping `makeup::rock_of` gives the chemistry's beds: a flow is basalt,
    /// hyaloclastite tuff, pillows seafloor).
    pub fn rock(self) -> super::geology::Rock {
        use super::geology::Rock;
        match self {
            Set::Crystalline | Set::GlassyCrust => Rock::Basalt,
            Set::Hyaloclastite => Rock::Tuff,
            Set::Pillow => Rock::Seafloor,
        }
    }
}

/// The books, kept as the sim runs.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ledger {
    /// Grams added by sources and by `add`, and taken by `remove`.
    pub water_in_g: i64,
    pub water_out_g: i64,
    pub lava_in_g: i64,
    pub lava_out_g: i64,
    /// LIVE CYCLE v4: the heat the lava took out of the region through its side walls (`Liquids::lava_walls`), J.
    pub lava_out_j: f64,
    /// Grams of lava set in cells that became wholly rock (their grams leave `frozen` and are kept here).
    pub lava_rock_g: i64,
    /// Grams of water boiled to vapour, and of vapour and mist come back as water.
    pub boiled_g: i64,
    pub returned_g: i64,
    /// Heat, J: radiated by lava to the sky, convected by lava to the air, conducted by lava into rock, given by lava to
    /// water (sensible and boiling), taken by boiling as latent heat.
    pub radiated_j: f64,
    pub convected_j: f64,
    pub ground_j: f64,
    pub lava_to_water_j: f64,
    pub latent_j: f64,
    /// The heat the steam carried out of the water into the air (its sensible heat over nought C and its latent), J.
    pub steam_out_j: f64,
    /// The enthalpy lava held when it set (`props::lava_enthalpy`), J: its heat is the rock's from then on.
    pub lava_set_j: f64,
    /// WIRE: grams of water the ground's pores gave the liquid (springs, seeps, a pit's or a cave's walls, a dug cell's own pore water) and took from it
    /// (water soaking into the rock), and rain fallen into the liquid (`ground::Ground`). Not counted in `water_in_g` / `water_out_g`.
    pub ground_in_g: i64,
    pub ground_out_g: i64,
    pub rain_g: i64,
    /// WIRE v2: grams of water pumped out of the region (`Liquids::pump`: a pit kept dry, a well), its own line (not `water_out_g`, not vapour).
    pub pumped_g: i64,
    /// WIRE v2: of `ground_in_g`, the grams the ground's pores gave as steam (pore water boiled in hot rock, `Liquids::give_vapour`); of them, the grams
    /// that condensed in the water they rose through (the rest went into the air as vapour); the heat the condensed steam brought the water (its
    /// enthalpy over water at nought C: sensible and latent), J.
    pub ground_steam_g: i64,
    pub ground_steam_condensed_g: i64,
    pub ground_steam_j: f64,
    /// LIVE CYCLE v2: every gram the lava boiled, by where its steam went: `made_g` = `boiled_g` (left the water into the air) +
    /// `recondensed_g` (condensed in cooler water over it on the way up, `heat::rise`) + `trapped_g` (under rock with no way out:
    /// condensed back where it formed). Of `boiled_g`, the grams that left through the porous rock the lava made over the water
    /// (`vented_g`).
    pub made_g: i64,
    pub recondensed_g: i64,
    pub trapped_g: i64,
    pub vented_g: i64,
    /// LIVE CYCLE v2: water a cell's set lava closed round, pushed out into the open cell over or beside it when the cell turned
    /// to rock (`heat::set_lava`), grams; and the times a full set cell had no open cell to push it into (left open).
    pub set_displaced_g: i64,
    pub set_stuck: i64,
    /// LIVE CYCLE v2: water a falling block of the lava's rock pushed aside where it came to rest (`Liquids::place_rock`), grams.
    pub fallen_displaced_g: i64,
    /// LIVE CYCLE v2: dissolved salt (mg; the sea's solutes as a whole, `Liquids::salt`): put in (`salt_water`) and gone out with
    /// water that left the region (drained at the edges, taken, pumped, soaked into the ground's pores). What is in = dissolved +
    /// laid as crust (`Liquids::salt_total_mg`) + out.
    pub salt_in_mg: i64,
    pub salt_out_mg: i64,
    /// LIVE CYCLE v3 (`Liquids::granulate`): grams of lava the contact with water quenched and broke into clasts (hyaloclastite), laid on the
    /// cell's set floor as they broke; of them, the grams in cells that have since become whole rock.
    pub granulated_g: i64,
    /// LIVE CYCLE v5 (a trace, in no book): the grams the contact broke into clasts by the water depth of the cell they broke in, and of the cell
    /// they came to rest in (`Region::depth_band`), and the grams times the cells they ran sideways (`heat::route_clasts`).
    pub clast_break_g: [i64; 8],
    pub clast_land_g: [i64; 8],
    pub clast_run_gcells: i64,
    pub gran_rock_g: i64,
    /// LIVE CYCLE v3 (`Liquids::inflate`): lava faces into the open air a crust held shut (counted per sub-step and face), and crusts lifted
    /// with the lava pushed up under them into an empty cell (per sub-step and cell).
    pub fronts_held: i64,
    pub crusts_lifted: i64,
    /// LIVE CYCLE v3: littoral bursts (`littoral_bursts`) and the steam they flashed, g.
    pub bursts: i64,
    pub burst_steam_g: i64,
    /// LIVE CYCLE v3: sea spray lifted into the air with the steam (`Liquids::spray`), g.
    pub spray_g: i64,
    /// LIVE CYCLE v4: water flashed to steam past its boil away from the lava's contact (`heat::flash`), g (in `made_g`).
    pub flashed_g: i64,
}

/// A probe of the liquids at a point.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Probe {
    /// Which liquid fills the point, if any (lava below water in a cell that holds both).
    pub water: bool,
    pub lava: bool,
    /// Depth of liquid over the point to its free surface, m (0 in air), and the pressure there, Pa (absolute: the
    /// air's plus the liquid's).
    pub depth_m: f64,
    pub pressure_pa: f64,
    /// The temperature at the point (the liquid's, else the air's), K.
    pub t_k: f64,
    /// The density of what fills the point, kg/m3 (the air's where no liquid).
    pub density: f64,
    /// Lava's crystal fraction and viscosity there (Pa s), and its crust's thickness (m) where it meets the air.
    pub crystals: f64,
    pub viscosity: f64,
    pub crust_m: f64,
}

/// The liquids of a region.
pub struct Liquids {
    pub region: Region,
    pub amb: Ambient,
    pub melt: Melt,
    /// Each cell: the world's material where it is rock (0 where open). Lava that set wholly makes a cell rock.
    pub solid: Vec<Mat>,
    /// Cells made rock by lava, and how they set.
    pub made: HashMap<usize, Set>,
    nb: [usize; 3],
    /// Brick -> its storage slot (NONE where nothing is kept), and slot -> brick.
    bmap: Vec<u32>,
    bat: Vec<u32>,
    free: Vec<u32>,
    /// Per kept cell (slot * BC + local): grams of water and lava, grams of lava set in it (its floor), how that set.
    water: Vec<i32>,
    lava: Vec<i32>,
    frozen: Vec<i32>,
    froze_as: Vec<u8>,
    /// Water's and lava's temperature (K), lava's crystal fraction, how long its top has stood open to the air (s: its
    /// crust), how long the cell has held lava (s: the rock under it warming).
    tw: Vec<f64>,
    tl: Vec<f64>,
    xl: Vec<f32>,
    skin: Vec<f32>,
    wet: Vec<f32>,
    /// Each liquid's velocity through the cell's +x, +y, +z faces, m/s.
    fw: Vec<[f32; 3]>,
    fl: Vec<[f32; 3]>,
    /// The velocity of the water in a cell with nothing under it to stand on (falling free: `sup` nought), m/s, carried
    /// with the water as its momentum (a free jet keeps its speed and its direction: `fluxes`).
    jet: Vec<[f32; 3]>,
    /// Where the water of a cell falling free stands across the cell (its middle's offset from the cell's middle along x
    /// and y, in cells): a free jet moves sideways as one parcel when its middle crosses a face, not spread through the
    /// cells beside it a share at a time (`limit`, `transfer`).
    jp: Vec<[f32; 2]>,
    /// Scratch for a step: potentials (J/kg from the region's floor) and the outflow scales.
    pot: Vec<[f32; 2]>,
    /// Each cell's water and lava layer thickness and open height (m), as the sub-step began (read by every pass).
    lay: Vec<[f32; 3]>,
    /// How far each cell's water stands on something (1: rock, set lava, a full cell under it; 0: falling free), as
    /// the sub-step began (`potentials`).
    sup: Vec<f32>,
    scale: Vec<[f32; 2]>,
    /// A cell holding less than `SMALL_G` of a liquid gives it whole through its strongest outflow face (`FACES`
    /// index; 255 for none): a few grams can move though a step's share of them is under a gram.
    drip: Vec<[u8; 2]>,
    /// Per brick slot: whether it holds anything (liquid, flux), sub-steps it has stood still, whether it sleeps (a
    /// still brick among still bricks is skipped: a sea at rest costs nothing), and a call to wake it.
    busy: Vec<bool>,
    frozen_any: Vec<bool>,
    quiet: Vec<u16>,
    asleep: Vec<bool>,
    wake: Vec<std::sync::atomic::AtomicBool>,
    substeps: u64,
    need_tend: bool,
    want_tend: std::sync::atomic::AtomicBool,
    /// The steam and the air over the liquids.
    pub gas: gas::Gas,
    pub ledger: Ledger,
    pub sources: Vec<Source>,
    /// The sim's clock, s.
    pub time: f64,
    /// Whether lava loses heat into the rock it lies on (off for a test's insulated box).
    pub ground_conduction: bool,
    /// Whether lava's top loses heat to the air (off for a test's closed box).
    pub air_cooling: bool,
    /// LIVE CYCLE v2: steam made at the lava's face (`heat::exchange`): of the heat the lava gives a water cell, what the water's bulk below its boil
    /// cannot carry away from the face (`props::h_subcooled` x its shortfall to the boil x the contact) boils at the face and rises, the rest warms the
    /// bulk as before. Without it the cell's water is one mean temperature and boils only when all of it reaches the boil, so the steam a cell size
    /// gives depends on the cell size. Off by default (as before).
    pub film_boil: bool,
    /// The composition crystalline lava sets to, where the caller has it (the column's own flow from `makeup`); without
    /// it the rock is the melt as glass.
    pub flow_comp: Option<super::makeup::Comp>,
    /// Whether still bricks may sleep (a cost saving only; off to compare).
    pub sleep_on: bool,
    /// Water at the region's side edges at or above this height (m) leaves it (booked as `water_out_g`): land running
    /// on past the box. None: the edges are walls.
    pub drain_edges: Option<f64>,
    /// WIRE v2: steam the ground's pores gave (`give_vapour`) waiting for the next step's air (gas cell, mg, K); counted in `water_total_g`.
    pub pending_vapour: Vec<(usize, i64, f64)>,
    /// LIVE CYCLE (`world::cycle`): where the water boiled, when the caller keeps a log (None: no log, as before): the cell, the grams boiled and
    /// whether the boiling left the cell dry (sea water boiled to dryness leaves its salts there as a crust). Taken by the caller; not saved.
    pub boil_log: Option<Vec<Boiled>>,
    /// LIVE CYCLE v2: per kept cell, the salt dissolved in its water and the salt laid as crust in it where its water boiled away
    /// (mg of the sea's solutes taken as one: `salt_water` puts them in, they move with the water, stay when it boils, and are
    /// laid when it boils dry or past `salt_sat_mg_g`; water coming back dissolves its crust again).
    salt: Vec<i64>,
    crust: Vec<i64>,
    /// The field indices of the cells holding crust (in order, for the dissolving).
    crust_cells: std::collections::BTreeSet<usize>,
    /// The most salt a gram of water holds before the rest is laid as crust (mg/g); None: only boiling dry lays it.
    pub salt_sat_mg_g: Option<f64>,
    /// LIVE CYCLE v2: where crust was laid (mg, positive) and dissolved again (negative), when the caller keeps a log (None: no
    /// log). Taken by the caller; not saved.
    pub crust_log: Option<Vec<([usize; 3], i64)>>,
    /// LIVE CYCLE v3: quench granulation from the contact's physics (`heat::granulate_rate`): lava the water quenches through its glass
    /// transition breaks into clasts where the thermal stress over the quenched skin passes the glass's strength, as fast as the heat the
    /// water takes from the face cools it there; the clasts are laid on the cell's set floor (`gran`, grams per cell). Off (as before): a
    /// cell sets whole by `FRAG_DEPTH_M`'s rule.
    pub granulate: bool,
    gran: Vec<i32>,
    /// LIVE CYCLE v3: pahoehoe inflation (`Liquids::front_held`): a lava face into the open air is held shut while the crust the lava has
    /// grown since it came (`props::crust_m`, Hon et al. 1994's law) is strong enough for the core's push on it; lava pushed up under a crust
    /// into an empty cell lifts the crust with it. Off: as before.
    pub inflate: bool,
    /// LIVE CYCLE v3: the room boiling leaves in a cell under standing water is filled from the water over it (`heat::refill_from_surface`),
    /// not by the lava pressed under it. Off: as before.
    pub boil_refill: bool,
    /// LIVE CYCLE v3: the salt (mg) the last `take_cell` took with its water (the ground's salt book reads it).
    pub took_salt_mg: i64,
    /// LIVE CYCLE v3: sea spray lifted into the air with the steam that leaves the water, grams of the water per gram of steam (`heat::rise`);
    /// 0: none (as before).
    pub spray: f64,
    /// LIVE CYCLE v3: the spray's grams owed and not yet lifted (the fraction of a gram each lift leaves; carried to the next, so the
    /// spray does not hang on how many grams each boiling carries: floored per lift, 1 m cells lifted 0.003 of the steam against 2 m's 0.06).
    pub spray_owed: f64,
    /// LIVE CYCLE v3 diagnostic (`HeatProbe`, off: `None`): the lava's heat book read across each pass of a sub-step.
    pub heat_probe: Option<Box<HeatProbe>>,
    /// LIVE CYCLE v3: the lava gives no more heat in a sub-step than it holds over the air's temperature by every path (`heat::step`: the
    /// water's was bounded, the air's and the rock's were not), and a rest a near-whole quench leaves goes with the clasts when its
    /// temperature's bounds cannot hold its enthalpy (`heat::granulate_out`). Without it the floor of `props::lava_temperature` (150 K)
    /// kept what a film gave past what it held: heat from nothing (v2's residual, -7.9e-4 of the lava's heat; v3's 2 h run, -6.4e-2).
    /// Off: as before.
    pub heat_bounds: bool,
    /// LIVE CYCLE v4 diagnostic: wall-clock ns spent in each pass of the sub-steps (sources+tend, potentials, fluxes+limit, transfer,
    /// heat, drain+v4 passes) and the sum over sub-steps of the live and the awake bricks (the cost's profile; never read by the physics).
    pub pass_ns: [u64; 6],
    pub bricks_live: u64,
    pub bricks_awake: u64,
    /// LIVE CYCLE v4: water past its boil at the weight of the water over it flashes to its boil wherever it stands (`heat::flash`); the
    /// fraction of a gram's latent heat its whole grams leave, J (the water's, owed to the next flash). Off: as before.
    pub flash: bool,
    pub flash_owed_j: f64,
    /// LIVE CYCLE v4: a diagnostic: when set, each `step` records the most water stands over its boil (`superheat`) after its sub-steps and after
    /// its air's step (K).
    pub sh_probe: Option<Vec<(f64, f64)>>,
    /// LIVE CYCLE v4: the clasts the contact breaks (`granulate`) avalanche down the delta's front to rest at the angle of repose (`heat::route_clasts`:
    /// tan of it), and lie at their packing (the share of their deposit's volume that is grains: `floor_m3`). None: they lie where they broke, at the
    /// rock's density (as before).
    pub clast_repose: Option<f64>,
    pub clast_packing: Option<f64>,
    /// LIVE CYCLE v4: the region's side walls let the lava through (`lava_out_walls`): the lava that reaches a wall's cells flows on out of the
    /// region with its heat, as it would along a coast wider than the region. Off: the walls hold it (as before).
    pub lava_walls: bool,
}

/// LIVE CYCLE v3 diagnostic: the lava's heat book (the enthalpy its liquid holds in every kept cell, plus every path out booked:
/// set, radiated, convected, to the ground, to the water) read before and after each pass of a sub-step; what each pass changed it
/// by is summed in `by` (J). The sources' pass is read against what they put in (`src_j`). A pass that only moves heat changes it
/// by nothing; `by[0]` is what changed it outside the liquid's steps (the caller's own passes).
#[derive(Clone, Debug, Default)]
pub struct HeatProbe {
    pub last: f64,
    pub primed: bool,
    pub src_j: f64,
    pub by: [f64; HeatProbe::PASSES],
    /// grams of liquid lava left in cells made rock (`rock_if_full` after `granulate_out`), at the last read
    pub lava_in_rock_g: i64,
    /// J: the lava's side of its contacts with water; the water's side (`Ledger::lava_to_water_j`'s); what the lava's temperature's
    /// bounds (`props::lava_temperature`) kept from its enthalpy in the pass and in `granulate_out`
    pub extra: [f64; 6],
    /// LIVE CYCLE v3 diagnostic: the liquid's salt book (`Ledger::salt_in_mg` less dissolved, crust and out, mg) changed by each
    /// pass, the first (time, pass) it moved, and `salt_only` to skip the heat (the salt's sums are cheap)
    pub salt_only: bool,
    pub salt_last: i64,
    pub salt_by: [i64; HeatProbe::PASSES],
    pub salt_first: Option<(f64, usize)>,
}

impl HeatProbe {
    pub const PASSES: usize = 12;
    pub const NAMES: [&'static str; HeatProbe::PASSES] =
        ["outside", "sources", "tend", "fluxes", "transfer", "heat_pass", "granulate_out", "precipitate", "books_rise_set", "drain", "dissolve", "gas"];
}

/// LIVE CYCLE: one boiling the liquid logged (`Liquids::boil_log`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Boiled {
    pub cell: [usize; 3],
    pub g: i64,
    pub dry: bool,
}

fn bidx(nb: &[usize; 3], bi: usize, bj: usize, bk: usize) -> usize {
    (bk * nb[1] + bj) * nb[0] + bi
}

/// A cell's place in its brick.
/// A slice of plain values written as its length and its bytes (read back by the same build only).
pub(crate) fn put<T: Copy>(o: &mut Vec<u8>, v: &[T]) {
    o.extend_from_slice(&(v.len() as u64).to_le_bytes());
    // SAFETY: T is plain data (integers, floats, bools, arrays and structs of them); its bytes are read back as T
    let b = unsafe { std::slice::from_raw_parts(v.as_ptr().cast::<u8>(), std::mem::size_of_val(v)) };
    o.extend_from_slice(b);
}

pub(crate) fn take<T: Copy + Default>(r: &mut &[u8]) -> Vec<T> {
    let n = u64::from_le_bytes(r[..8].try_into().unwrap()) as usize;
    let bytes = n * std::mem::size_of::<T>();
    let mut v = vec![T::default(); n];
    // SAFETY: the bytes were written by `put` from the same T (bools as 0 or 1)
    unsafe { std::ptr::copy_nonoverlapping(r[8..8 + bytes].as_ptr(), v.as_mut_ptr().cast::<u8>(), bytes) };
    *r = &r[8 + bytes..];
    v
}

pub(crate) fn local(i: usize, j: usize, k: usize) -> usize {
    ((k % B) * B + (j % B)) * B + (i % B)
}

/// The six faces: the axis and the side.
pub(crate) const FACES: [(usize, i64); 6] = [(0, 1), (0, -1), (1, 1), (1, -1), (2, 1), (2, -1)];

impl Liquids {
    /// An empty region: every cell open, no liquid. `solid` is filled by the caller or by `from_world`.
    pub fn new(region: Region, amb: Ambient, melt: Melt) -> Liquids {
        let nb = [region.n[0].div_ceil(B), region.n[1].div_ceil(B), region.n[2].div_ceil(B)];
        let gas = gas::Gas::new(&region, &amb);
        Liquids {
            region,
            amb,
            melt,
            solid: vec![0; region.cells()],
            made: HashMap::new(),
            nb,
            bmap: vec![NONE; nb[0] * nb[1] * nb[2]],
            bat: Vec::new(),
            free: Vec::new(),
            water: Vec::new(),
            lava: Vec::new(),
            frozen: Vec::new(),
            froze_as: Vec::new(),
            tw: Vec::new(),
            tl: Vec::new(),
            xl: Vec::new(),
            skin: Vec::new(),
            wet: Vec::new(),
            fw: Vec::new(),
            fl: Vec::new(),
            jet: Vec::new(),
            jp: Vec::new(),
            pot: Vec::new(),
            lay: Vec::new(),
            sup: Vec::new(),
            scale: Vec::new(),
            drip: Vec::new(),
            busy: Vec::new(),
            frozen_any: Vec::new(),
            quiet: Vec::new(),
            asleep: Vec::new(),
            wake: Vec::new(),
            substeps: 0,
            need_tend: true,
            want_tend: std::sync::atomic::AtomicBool::new(false),
            gas,
            ledger: Ledger::default(),
            sources: Vec::new(),
            time: 0.0,
            ground_conduction: true,
            air_cooling: true,
            film_boil: false,
            flow_comp: None,
            sleep_on: true,
            drain_edges: None,
            pending_vapour: Vec::new(),
            boil_log: None,
            salt: Vec::new(),
            crust: Vec::new(),
            crust_cells: std::collections::BTreeSet::new(),
            salt_sat_mg_g: None,
            crust_log: None,
            granulate: false,
            gran: Vec::new(),
            inflate: false,
            boil_refill: false,
            took_salt_mg: 0,
            spray: 0.0,
            spray_owed: 0.0,
            heat_probe: None,
            heat_bounds: false,
            pass_ns: [0; 6],
            bricks_live: 0,
            bricks_awake: 0,
            flash: false,
            flash_owed_j: 0.0,
            sh_probe: None,
            clast_repose: None,
            clast_packing: None,
            lava_walls: false,
        }
    }

    /// The world's own region: rock where the voxels are solid (sampled at each cell's middle), the sea and the lakes
    /// and the flooded caves as water, filled to their own level (the cell holding a water line partly).
    pub fn from_world(v: &Voxels, region: Region, amb: Ambient, melt: Melt) -> Liquids {
        let mut l = Liquids::new(region, amb, melt);
        let [nx, ny, nz] = region.n;
        let h = region.h;
        // per column: its materials, and where open water stands its top
        let cols: Vec<std::sync::Mutex<Vec<(Mat, f64)>>> = (0..nx * ny).map(|_| std::sync::Mutex::new(Vec::new())).collect();
        par::run(nx * ny, &|c| {
            let (i, j) = (c % nx, c / nx);
            let [mx, my, _] = region.centre(i, j, 0);
            let col = v.column(mx, my, true);
            let mut out = Vec::with_capacity(nz);
            for k in 0..nz {
                let z = region.z0 + (k as f64 + 0.5) * h;
                let m = v.mat_in(&col, z);
                // the fraction of the cell under the water's top (for the cell the line crosses)
                let (lo, hi) = (z - 0.5 * h, z + 0.5 * h);
                let wet = if m == voxel::SEA || m == voxel::FRESH {
                    1.0
                } else if !voxel::is_solid(m) && col.water_top > lo && col.water_top < hi && col.water_top > col.ground {
                    (col.water_top - lo) / h
                } else {
                    0.0
                };
                out.push((m, wet));
            }
            *cols[c].lock().unwrap() = out;
        });
        let rho = l.amb.water_density;
        let full_g = rho * h * h * h * 1000.0;
        for (c, m) in cols.into_iter().enumerate() {
            let (i, j) = (c % nx, c / nx);
            let m = m.into_inner().unwrap();
            // the open water's surface over the column (its top wet cell under air), for its cells' pressing
            let mut surface: Option<f64> = None;
            for (k, &(mat, wet)) in m.iter().enumerate().rev() {
                if voxel::is_solid(mat) {
                    surface = None;
                    continue;
                }
                if wet > 0.0 && surface.is_none() && (k + 1 >= nz || m[k + 1].1 == 0.0) {
                    surface = Some(region.z0 + (k as f64 + wet) * h);
                }
                let idx = (k * ny + j) * nx + i;
                if wet > 0.0 {
                    // a full cell under the surface holds the water over it pressed into it (`HEAD_STIFF_M`): the
                    // standing water starts at rest
                    let top = region.z0 + (k as f64 + 1.0) * h;
                    let press = if wet >= 1.0 { surface.map(|z| ((z - top) / HEAD_STIFF_M).max(0.0)).unwrap_or(0.0) } else { 0.0 };
                    let g = (full_g * (wet + press)).round() as i32;
                    let s = l.slot_for(i, j, k);
                    l.water[s] = g;
                    l.tw[s] = l.amb.t_k;
                }
                let _ = idx;
            }
            for (k, &(mat, _)) in m.iter().enumerate() {
                if voxel::is_solid(mat) {
                    l.solid[(k * ny + j) * nx + i] = mat;
                }
            }
        }
        l
    }

    // ───────────────────────── storage ─────────────────────────

    fn brick_of(&self, i: usize, j: usize, k: usize) -> usize {
        bidx(&self.nb, i / B, j / B, k / B)
    }

    /// The field index of a cell, if its brick is kept.
    pub fn at(&self, i: usize, j: usize, k: usize) -> Option<usize> {
        let s = self.bmap[self.brick_of(i, j, k)];
        (s != NONE).then(|| s as usize * BC + local(i, j, k))
    }

    /// The field index of a cell, its brick kept from now.
    fn slot_for(&mut self, i: usize, j: usize, k: usize) -> usize {
        let b = self.brick_of(i, j, k);
        if self.bmap[b] == NONE {
            self.keep(b);
        }
        let s = self.bmap[b] as usize;
        self.busy[s] = true;
        self.asleep[s] = false;
        self.quiet[s] = 0;
        s * BC + local(i, j, k)
    }

    fn keep(&mut self, b: usize) {
        let t = self.amb.t_k as f32;
        let s = if let Some(s) = self.free.pop() {
            let su = s as usize;
            let r = su * BC..(su + 1) * BC;
            self.water[r.clone()].fill(0);
            self.lava[r.clone()].fill(0);
            self.frozen[r.clone()].fill(0);
            self.froze_as[r.clone()].fill(0);
            self.tw[r.clone()].fill(f64::from(t));
            self.tl[r.clone()].fill(f64::from(t));
            self.xl[r.clone()].fill(0.0);
            self.skin[r.clone()].fill(0.0);
            self.wet[r.clone()].fill(0.0);
            self.fw[r.clone()].fill([0.0; 3]);
            self.jet[r.clone()].fill([0.0; 3]);
            self.jp[r.clone()].fill([0.0; 2]);
            self.sup[r.clone()].fill(1.0);
            self.salt[r.clone()].fill(0);
            self.crust[r.clone()].fill(0);
            self.gran[r.clone()].fill(0);
            self.fl[r].fill([0.0; 3]);
            self.bat[su] = b as u32;
            self.busy[su] = false;
            self.frozen_any[su] = false;
            self.quiet[su] = 0;
            self.asleep[su] = false;
            self.wake[su].store(false, std::sync::atomic::Ordering::Relaxed);
            s
        } else {
            let s = self.bat.len() as u32;
            self.bat.push(b as u32);
            self.water.extend(std::iter::repeat_n(0, BC));
            self.lava.extend(std::iter::repeat_n(0, BC));
            self.frozen.extend(std::iter::repeat_n(0, BC));
            self.froze_as.extend(std::iter::repeat_n(0, BC));
            self.tw.extend(std::iter::repeat_n(f64::from(t), BC));
            self.tl.extend(std::iter::repeat_n(f64::from(t), BC));
            self.xl.extend(std::iter::repeat_n(0.0, BC));
            self.skin.extend(std::iter::repeat_n(0.0, BC));
            self.wet.extend(std::iter::repeat_n(0.0, BC));
            self.fw.extend(std::iter::repeat_n([0.0; 3], BC));
            self.fl.extend(std::iter::repeat_n([0.0; 3], BC));
            self.jet.extend(std::iter::repeat_n([0.0; 3], BC));
            self.jp.extend(std::iter::repeat_n([0.0; 2], BC));
            self.pot.extend(std::iter::repeat_n([0.0; 2], BC));
            self.lay.extend(std::iter::repeat_n([0.0; 3], BC));
            self.sup.extend(std::iter::repeat_n(1.0, BC));
            self.scale.extend(std::iter::repeat_n([0.0; 2], BC));
            self.drip.extend(std::iter::repeat_n([255; 2], BC));
            self.salt.extend(std::iter::repeat_n(0, BC));
            self.crust.extend(std::iter::repeat_n(0, BC));
            self.gran.extend(std::iter::repeat_n(0, BC));
            self.busy.push(false);
            self.frozen_any.push(false);
            self.quiet.push(0);
            self.asleep.push(false);
            self.wake.push(std::sync::atomic::AtomicBool::new(false));
            s
        };
        self.bmap[b] = s;
    }

    /// The brick's cells' range along each axis.
    fn brick_cells(&self, b: usize) -> ([usize; 3], [usize; 3]) {
        let [nbx, nby, _] = self.nb;
        let (bi, bj, bk) = (b % nbx, (b / nbx) % nby, b / (nbx * nby));
        let lo = [bi * B, bj * B, bk * B];
        let hi = [(lo[0] + B).min(self.region.n[0]), (lo[1] + B).min(self.region.n[1]), (lo[2] + B).min(self.region.n[2])];
        (lo, hi)
    }

    /// The six bricks round a brick (those inside the region).
    fn brick_nbrs(&self, b: usize) -> impl Iterator<Item = usize> + '_ {
        let [nbx, nby, nbz] = self.nb;
        let (bi, bj, bk) = ((b % nbx) as i64, ((b / nbx) % nby) as i64, (b / (nbx * nby)) as i64);
        FACES.iter().filter_map(move |&(axis, d)| {
            let mut c = [bi, bj, bk];
            c[axis] += d;
            (c[0] >= 0 && c[1] >= 0 && c[2] >= 0 && c[0] < nbx as i64 && c[1] < nby as i64 && c[2] < nbz as i64)
                .then(|| bidx(&self.nb, c[0] as usize, c[1] as usize, c[2] as usize))
        })
    }

    /// Keep every brick next to one with liquid or moving flux; let go of those with nothing in or near them.
    fn tend_bricks(&mut self) {
        let n = self.bat.len();
        let mut want: Vec<usize> = Vec::new();
        for s in 0..n {
            if self.bat[s] != NONE && self.busy[s] {
                want.extend(self.brick_nbrs(self.bat[s] as usize));
            }
        }
        for b in want {
            if self.bmap[b] == NONE && !self.brick_all_rock(b) {
                self.keep(b);
            }
        }
        for s in 0..n {
            if self.bat[s] == NONE || self.busy[s] || self.frozen_any[s] || self.asleep[s] {
                continue;
            }
            // LIVE CYCLE v3 (`heat_bounds`, the v3 books' guard): a brick whose dry cells still hold salt (a few mg its water's
            // last grams left by `salt_with`'s rounding) or crust is kept: letting it go dropped them from the salt's books
            // (every 0.5 m run: 40-78 mg off from ~100 s; the probe's `tend` pass, `CY_HPROBE=2`)
            if self.heat_bounds && (self.salt[s * BC..(s + 1) * BC].iter().any(|&m| m != 0) || self.crust[s * BC..(s + 1) * BC].iter().any(|&m| m != 0)) {
                continue;
            }
            let b = self.bat[s] as usize;
            let near_busy = self.brick_nbrs(b).any(|q| {
                let qs = self.bmap[q];
                qs != NONE && self.busy[qs as usize]
            });
            if !near_busy {
                self.bmap[b] = NONE;
                self.bat[s] = NONE;
                self.free.push(s as u32);
            }
        }
        self.need_tend = false;
    }

    /// Bricks still for `Q_SLEEP` sub-steps among bricks as still go to sleep (their fluxes are nought); a brick called
    /// awake wakes.
    fn tend_sleep(&mut self) {
        use std::sync::atomic::Ordering;
        let n = self.bat.len();
        for s in 0..n {
            if self.wake[s].swap(false, Ordering::Relaxed) {
                self.asleep[s] = false;
                self.quiet[s] = 0;
            }
        }
        let mut sleep = Vec::new();
        for s in (0..n).filter(|_| self.sleep_on) {
            if self.bat[s] == NONE || self.asleep[s] || self.quiet[s] < Q_SLEEP {
                continue;
            }
            let b = self.bat[s] as usize;
            if self.brick_nbrs(b).all(|q| {
                let qs = self.bmap[q];
                qs == NONE || self.asleep[qs as usize] || self.quiet[qs as usize] >= Q_SLEEP
            }) {
                sleep.push(s);
            }
        }
        for s in sleep {
            self.asleep[s] = true;
            self.fw[s * BC..(s + 1) * BC].fill([0.0; 3]);
            self.fl[s * BC..(s + 1) * BC].fill([0.0; 3]);
        }
    }

    fn brick_all_rock(&self, b: usize) -> bool {
        let (lo, hi) = self.brick_cells(b);
        let [nx, ny, _] = self.region.n;
        for k in lo[2]..hi[2] {
            for j in lo[1]..hi[1] {
                for i in lo[0]..hi[0] {
                    if self.solid[(k * ny + j) * nx + i] == 0 {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// A cell's field index if its brick is kept and awake (faces to any other cell are closed this sub-step).
    fn awake_at(&self, i: usize, j: usize, k: usize) -> Option<usize> {
        let s = self.bmap[self.brick_of(i, j, k)];
        (s != NONE && !self.asleep[s as usize]).then(|| s as usize * BC + local(i, j, k))
    }

    /// Wake a sleeping brick at the next sub-step (or keep a brick that is not kept).
    fn call(&self, i: usize, j: usize, k: usize) {
        let s = self.bmap[self.brick_of(i, j, k)];
        if s == NONE {
            self.want_tend.store(true, std::sync::atomic::Ordering::Relaxed);
        } else {
            self.wake[s as usize].store(true, std::sync::atomic::Ordering::Relaxed);
        }
    }

    // ───────────────────────── the game's calls ─────────────────────────

    /// Put liquid into the cell at a point (kg, K). Returns the grams put (0 if the point is outside or in rock).
    pub fn add(&mut self, at: [f64; 3], kind: Kind, kg: f64, t_k: f64) -> i64 {
        let Some((i, j, k)) = self.region.cell_of(at) else { return 0 };
        let idx = self.cell(i, j, k);
        if self.solid[idx] != 0 || !(kg > 0.0) {
            return 0;
        }
        let g = (kg * 1000.0).round() as i64;
        let s = self.slot_for(i, j, k);
        let g = g.min(i64::from(i32::MAX) - i64::from(self.water[s].max(self.lava[s])));
        match kind {
            Kind::Water => {
                let m0 = f64::from(self.water[s]);
                self.tw[s] = (m0 * self.tw[s] + g as f64 * t_k) / (m0 + g as f64);
                // the water put in is at rest: a free jet's momentum is shared with it
                let keep = (m0 / (m0 + g as f64)) as f32;
                self.jet[s] = self.jet[s].map(|v| v * keep);
                self.water[s] += g as i32;
                self.ledger.water_in_g += g;
            }
            Kind::Lava => {
                let m0 = f64::from(self.lava[s]);
                let x0 = f64::from(self.xl[s]);
                let xe = props::crystals_eq(t_k);
                let xm = (m0 * x0 + g as f64 * xe) / (m0 + g as f64);
                if self.heat_bounds {
                    // LIVE CYCLE v3 (`heat_bounds`): mixed as enthalpy, as `transfer` mixes (the books take the source at
                    // H(t_k, crystals_eq(t_k)); the temperature-weighted mean left a few 1e-8 of the lava's heat unbooked)
                    let hm = (m0 * props::lava_enthalpy(self.tl[s], x0) + g as f64 * props::lava_enthalpy(t_k, xe)) / (m0 + g as f64);
                    let guess = (m0 * self.tl[s] + g as f64 * t_k) / (m0 + g as f64);
                    let (t, xs) = props::lava_temperature_stored(hm, xm, guess);
                    self.tl[s] = t;
                    self.xl[s] = xs;
                } else {
                    self.tl[s] = (m0 * self.tl[s] + g as f64 * t_k) / (m0 + g as f64);
                    self.xl[s] = xm as f32;
                }
                self.skin[s] = (f64::from(self.skin[s]) * m0 / (m0 + g as f64)) as f32;
                self.lava[s] += g as i32;
                self.ledger.lava_in_g += g;
            }
        }
        g
    }

    /// Take liquid out of the cell at a point (kg asked); returns the kilograms taken.
    pub fn remove(&mut self, at: [f64; 3], kind: Kind, kg: f64) -> f64 {
        let Some((i, j, k)) = self.region.cell_of(at) else { return 0.0 };
        let Some(s) = self.at(i, j, k) else { return 0.0 };
        let want = (kg * 1000.0).round().max(0.0) as i64;
        if kind == Kind::Water {
            let g = want.min(i64::from(self.water[s]));
            self.salt_out(s, g);
        }
        let (field, out) = match kind {
            Kind::Water => (&mut self.water, &mut self.ledger.water_out_g),
            Kind::Lava => (&mut self.lava, &mut self.ledger.lava_out_g),
        };
        let g = want.min(i64::from(field[s]));
        field[s] -= g as i32;
        *out += g;
        g as f64 / 1000.0
    }

    /// WIRE: put `g` grams of water at `t_k` into an open cell, booked as the ground's (`Ledger::ground_in_g`) or as rain (`Ledger::rain_g`). Returns the
    /// grams put (0 in rock or outside).
    pub fn give_cell(&mut self, i: usize, j: usize, k: usize, g: i64, t_k: f64, rain: bool) -> i64 {
        let [nx, ny, nz] = self.region.n;
        if i >= nx || j >= ny || k >= nz || g <= 0 || self.solid[self.cell(i, j, k)] != 0 {
            return 0;
        }
        let s = self.slot_for(i, j, k);
        let g = g.min(i64::from(i32::MAX) - i64::from(self.water[s].max(self.lava[s])));
        let m0 = f64::from(self.water[s]);
        self.tw[s] = (m0 * self.tw[s] + g as f64 * t_k) / (m0 + g as f64);
        let keep = (m0 / (m0 + g as f64)) as f32;
        self.jet[s] = self.jet[s].map(|v| v * keep);
        self.water[s] += g as i32;
        if rain {
            self.ledger.rain_g += g;
        } else {
            self.ledger.ground_in_g += g;
        }
        self.call(i, j, k);
        g
    }

    /// LIVE CYCLE v3 (`Ground::salt_on`): `give_cell` with `mg` of the sea's salt dissolved in the grams (the ground water's), booked
    /// `Ledger::salt_in_mg`. Returns the grams put (the salt goes in only with them).
    pub fn give_cell_salt(&mut self, i: usize, j: usize, k: usize, g: i64, t_k: f64, mg: i64) -> i64 {
        let put = self.give_cell(i, j, k, g, t_k, false);
        if put > 0 && mg > 0 {
            let s = self.at(i, j, k).expect("given");
            self.salt[s] += mg;
            self.ledger.salt_in_mg += mg;
        }
        put
    }

    /// WIRE v2: pump up to `g` grams of water out of a cell and out of the region (a pit kept dry, a well), booked as `Ledger::pumped_g`. Returns the grams
    /// taken.
    pub fn pump(&mut self, i: usize, j: usize, k: usize, g: i64) -> i64 {
        let [nx, ny, nz] = self.region.n;
        if i >= nx || j >= ny || k >= nz || g <= 0 {
            return 0;
        }
        let Some(s) = self.at(i, j, k) else { return 0 };
        let g = g.min(i64::from(self.water[s]));
        self.salt_out(s, g);
        self.water[s] -= g as i32;
        self.ledger.pumped_g += g;
        let sl = s / BC;
        self.busy[sl] = true;
        self.asleep[sl] = false;
        self.quiet[sl] = 0;
        g
    }

    /// WIRE v2: steam the ground's pores give the liquid at an open cell (`g` grams at `t_k`, its boil: pore water boiled in hot rock, the first open cell
    /// over it in its column), booked as the ground's (`Ledger::ground_in_g`, and of it `ground_steam_g`). It rises as the liquid's own steam does
    /// (`heat::rise`): through the water over the cell, condensing into any cooler than its boil (`ground_steam_condensed_g`, its heat
    /// `ground_steam_j`), and what is left joins the air over the water at the next step (`pending_vapour`). Returns the grams taken (0 where the cell is
    /// rock or outside).
    pub fn give_vapour(&mut self, i: usize, j: usize, k: usize, g: i64, t_k: f64) -> i64 {
        let [nx, ny, nz] = self.region.n;
        if i >= nx || j >= ny || k >= nz || g <= 0 || self.solid[self.cell(i, j, k)] != 0 {
            return 0;
        }
        heat::ground_steam(self, i, j, k, g, t_k);
        self.ledger.ground_in_g += g;
        self.ledger.ground_steam_g += g;
        g
    }

    /// LIVE CYCLE (`world::cycle`): take `g` whole grams of mist out of a gas cell as rain (the droplets grown to fall), booked as taken out of the
    /// region (`Ledger::water_out_g`): the caller lets it fall and hands it back as rain (`ground::RainIn`) or books where it fell beyond the box.
    /// Returns the grams taken (at most what the cell's mist holds in whole grams).
    pub fn take_mist(&mut self, gc: usize, g: i64) -> i64 {
        if gc >= self.gas.mist.len() || g <= 0 {
            return 0;
        }
        let g = g.min(self.gas.mist[gc].max(0) / 1000);
        self.gas.mist[gc] -= g * 1000;
        self.ledger.water_out_g += g;
        g
    }

    /// WIRE: take up to `g` grams of water out of a cell into the ground's pores (`Ledger::ground_out_g`); returns the grams taken.
    pub fn take_cell(&mut self, i: usize, j: usize, k: usize, g: i64) -> i64 {
        let [nx, ny, nz] = self.region.n;
        if i >= nx || j >= ny || k >= nz || g <= 0 {
            return 0;
        }
        let Some(s) = self.at(i, j, k) else { return 0 };
        let g = g.min(i64::from(self.water[s]));
        self.took_salt_mg = salt_with(self.salt[s], i64::from(self.water[s]), g);
        self.salt_out(s, g);
        self.water[s] -= g as i32;
        self.ledger.ground_out_g += g;
        let sl = s / BC;
        self.busy[sl] = true;
        self.asleep[sl] = false;
        self.quiet[sl] = 0;
        g
    }

    /// WIRE: the free surface of the water a cell holds (m over the sea): up its column through cells full of liquid to the first that is not; None where the
    /// cell holds no water.
    pub fn water_level(&self, i: usize, j: usize, k: usize) -> Option<f64> {
        let h = self.region.h;
        let s0 = self.at(i, j, k)?;
        if self.water[s0] <= 0 {
            return None;
        }
        let mut kk = k;
        loop {
            let idx = self.cell(i, j, kk);
            if self.solid[idx] != 0 {
                return Some(self.region.z0 + kk as f64 * h);
            }
            let Some(s) = self.at(i, j, kk) else { return Some(self.region.z0 + kk as f64 * h) };
            let (vw, vl, cap, hf) = self.volumes(s, idx);
            if vw + vl < cap * (1.0 - 1.0e-6) || kk + 1 >= self.region.n[2] {
                return Some(self.region.z0 + kk as f64 * h + hf + ((vw + vl) / (h * h)).min(h - hf));
            }
            kk += 1;
        }
    }

    /// WIRE: the head of the water a cell holds (m over the sea): its potential at its layer's base over the pull (`potentials`: its own layer's weight and
    /// the pressing of what stands on it), the height its water would stand to in a pipe open to the air. None where the cell holds no water; a cell whose
    /// potential has not been reckoned yet (kept since the last sub-step) gives its free surface (`water_level`).
    pub fn water_head(&self, i: usize, j: usize, k: usize) -> Option<f64> {
        let s = self.at(i, j, k)?;
        if self.water[s] <= 0 {
            return None;
        }
        let p = f64::from(self.pot[s][0]);
        if p > 0.0 { Some(self.region.z0 + p / self.amb.g) } else { self.water_level(i, j, k) }
    }

    /// WIRE: dig a rock cell open (a game's pick or a film's breach): it is open from now, its brick kept and awake. Returns the material it was (None:
    /// already open or outside). The rock's own mass is the caller's to book (`grain::Grain::mine`); its pore water is the ground's (`ground::Ground::dig`).
    pub fn dig(&mut self, i: usize, j: usize, k: usize) -> Option<Mat> {
        let [nx, ny, nz] = self.region.n;
        if i >= nx || j >= ny || k >= nz {
            return None;
        }
        let idx = self.cell(i, j, k);
        let m = self.solid[idx];
        if m == 0 {
            return None;
        }
        self.solid[idx] = 0;
        self.made.remove(&idx);
        self.slot_for(i, j, k);
        // the cells round it wake: water beside a new opening moves at once
        for &(axis, d) in FACES.iter() {
            let mut c = [i as i64, j as i64, k as i64];
            c[axis] += d;
            if c.iter().zip(self.region.n.iter()).all(|(&x, &n)| x >= 0 && (x as usize) < n) {
                let (a, b, e) = (c[0] as usize, c[1] as usize, c[2] as usize);
                if self.at(a, b, e).is_some() {
                    self.call(a, b, e);
                }
            }
        }
        self.need_tend = true;
        Some(m)
    }

    pub fn cell(&self, i: usize, j: usize, k: usize) -> usize {
        (k * self.region.n[1] + j) * self.region.n[0] + i
    }

    /// Grams of water and of lava in a cell (lava set in it not counted).
    pub fn grams(&self, i: usize, j: usize, k: usize) -> (i64, i64) {
        self.at(i, j, k).map(|s| (i64::from(self.water[s]), i64::from(self.lava[s]))).unwrap_or((0, 0))
    }

    /// Grams of lava set in a cell (a floor rising in it; a cell wholly set is rock and its grams are in the ledger).
    pub fn frozen_g(&self, i: usize, j: usize, k: usize) -> i64 {
        self.at(i, j, k).map(|s| i64::from(self.frozen[s])).unwrap_or(0)
    }

    /// How lava set in a cell (a floor, or the whole cell made rock).
    pub fn frozen_texture(&self, i: usize, j: usize, k: usize) -> Option<Set> {
        let idx = self.cell(i, j, k);
        if let Some(&s) = self.made.get(&idx) {
            return Some(s);
        }
        self.at(i, j, k).and_then(|s| Set::of_code(self.froze_as[s]))
    }

    /// The velocities of water and of lava through a cell's +x, +y, +z faces (m/s), for drawing.
    pub fn face_velocity(&self, i: usize, j: usize, k: usize) -> ([f32; 3], [f32; 3]) {
        self.at(i, j, k).map(|s| (self.fw[s], self.fl[s])).unwrap_or(([0.0; 3], [0.0; 3]))
    }

    /// The velocity of a cell's water where it falls free (nothing under it to stand on), m/s (map x, y, z); None where
    /// it stands on something or the cell holds none.
    pub fn jet_velocity(&self, i: usize, j: usize, k: usize) -> Option<[f32; 3]> {
        self.at(i, j, k).filter(|&s| self.water[s] > 0 && self.sup[s] <= 0.0).map(|s| self.jet[s])
    }

    /// The whole state written to a file (a game's save; a film's preroll kept). It is read back by `load_state` into
    /// a `Liquids` made over the same region with the same build.
    pub fn save_state(&self, path: &std::path::Path) -> std::io::Result<()> {
        let mut o = Vec::new();
        put(&mut o, &self.solid);
        let made: Vec<(u64, u8)> = self.made.iter().map(|(&c, &s)| (c as u64, s.code())).collect();
        put(&mut o, &made);
        put(&mut o, &self.bmap);
        put(&mut o, &self.bat);
        put(&mut o, &self.free);
        put(&mut o, &self.water);
        put(&mut o, &self.lava);
        put(&mut o, &self.frozen);
        put(&mut o, &self.froze_as);
        put(&mut o, &self.tw);
        put(&mut o, &self.tl);
        put(&mut o, &self.xl);
        put(&mut o, &self.skin);
        put(&mut o, &self.wet);
        put(&mut o, &self.fw);
        put(&mut o, &self.fl);
        put(&mut o, &self.jet);
        put(&mut o, &self.jp);
        put(&mut o, &self.pot);
        put(&mut o, &self.lay);
        put(&mut o, &self.sup);
        put(&mut o, &self.scale);
        put(&mut o, &self.drip);
        put(&mut o, &self.busy);
        put(&mut o, &self.frozen_any);
        put(&mut o, &self.quiet);
        put(&mut o, &self.asleep);
        let wake: Vec<bool> = self.wake.iter().map(|w| w.load(std::sync::atomic::Ordering::Relaxed)).collect();
        put(&mut o, &wake);
        put(&mut o, &[self.substeps]);
        put(&mut o, &[self.need_tend]);
        put(&mut o, &[self.ledger]);
        put(&mut o, &[self.time]);
        self.gas.save(&mut o);
        // WIRE v3: the steam the ground gave that has not yet joined the air (`pending_vapour`), and the vapour that left by each column since the
        // weather last took it (`Gas::escaped_col_mg`): both in the books, so both kept (a save written before WIRE v3 ends here; it loads with none)
        let pc: Vec<u64> = self.pending_vapour.iter().map(|v| v.0 as u64).collect();
        let pg: Vec<i64> = self.pending_vapour.iter().map(|v| v.1).collect();
        let pt: Vec<f64> = self.pending_vapour.iter().map(|v| v.2).collect();
        put(&mut o, &pc);
        put(&mut o, &pg);
        put(&mut o, &pt);
        put(&mut o, &self.gas.escaped_col_mg);
        // LIVE CYCLE v2: the salt and the crust per cell (in the salt's books)
        put(&mut o, &self.salt);
        put(&mut o, &self.crust);
        // LIVE CYCLE v3: the granulated grams per cell (only where granulation is on: the file is v2's otherwise)
        if self.granulate {
            put(&mut o, &self.gran);
        }
        std::fs::write(path, o)
    }

    /// Read back what `save_state` wrote (this `Liquids` made over the same region, its sources set again).
    pub fn load_state(&mut self, path: &std::path::Path) -> std::io::Result<()> {
        let all = std::fs::read(path)?;
        let mut r: &[u8] = &all;
        self.solid = take(&mut r);
        let made: Vec<(u64, u8)> = take(&mut r);
        self.made = made.into_iter().filter_map(|(c, s)| Set::of_code(s).map(|s| (c as usize, s))).collect();
        self.bmap = take(&mut r);
        self.bat = take(&mut r);
        self.free = take(&mut r);
        self.water = take(&mut r);
        self.lava = take(&mut r);
        self.frozen = take(&mut r);
        self.froze_as = take(&mut r);
        self.tw = take(&mut r);
        self.tl = take(&mut r);
        self.xl = take(&mut r);
        self.skin = take(&mut r);
        self.wet = take(&mut r);
        self.fw = take(&mut r);
        self.fl = take(&mut r);
        self.jet = take(&mut r);
        self.jp = take(&mut r);
        self.pot = take(&mut r);
        self.lay = take(&mut r);
        self.sup = take(&mut r);
        self.scale = take(&mut r);
        self.drip = take(&mut r);
        self.busy = take(&mut r);
        self.frozen_any = take(&mut r);
        self.quiet = take(&mut r);
        self.asleep = take(&mut r);
        let wake: Vec<bool> = take(&mut r);
        self.wake = wake.into_iter().map(std::sync::atomic::AtomicBool::new).collect();
        self.substeps = take::<u64>(&mut r)[0];
        self.need_tend = take::<bool>(&mut r)[0];
        self.ledger = take::<Ledger>(&mut r)[0];
        self.time = take::<f64>(&mut r)[0];
        self.gas.load(&mut r);
        self.pending_vapour.clear();
        if !r.is_empty() {
            let pc: Vec<u64> = take(&mut r);
            let pg: Vec<i64> = take(&mut r);
            let pt: Vec<f64> = take(&mut r);
            if pc.len() != pg.len() || pc.len() != pt.len() {
                return Err(std::io::Error::other("liquid state: the pending steam is torn"));
            }
            self.pending_vapour = pc.into_iter().zip(pg).zip(pt).map(|((c, g), t)| (c as usize, g, t)).collect();
            self.gas.escaped_col_mg = take(&mut r);
        }
        if r.is_empty() {
            self.salt = vec![0; self.water.len()];
            self.crust = vec![0; self.water.len()];
        } else {
            self.salt = take(&mut r);
            self.crust = take(&mut r);
        }
        self.gran = if r.is_empty() { vec![0; self.water.len()] } else { take(&mut r) };
        self.crust_cells = (0..self.crust.len()).filter(|&a| self.crust[a] > 0).collect();
        if self.solid.len() != self.region.n[0] * self.region.n[1] * self.region.n[2] || !r.is_empty() {
            return Err(std::io::Error::other("liquid state: not this region's"));
        }
        Ok(())
    }

    /// The kept bricks' cell ranges (min and max corner, exclusive), for drawing only what holds anything.
    pub fn kept_boxes(&self) -> Vec<([usize; 3], [usize; 3])> {
        (0..self.bat.len()).filter(|&s| self.bat[s] != NONE).map(|s| self.brick_cells(self.bat[s] as usize)).collect()
    }

    /// Cells kept, and of those awake (cost).
    pub fn counts(&self) -> (usize, usize) {
        let kept = self.bat.iter().filter(|&&b| b != NONE).count();
        let awake = (0..self.bat.len()).filter(|&s| self.bat[s] != NONE && !self.asleep[s]).count();
        (kept * BC, awake * BC)
    }

    /// The composition of rock lava set as: its melt's elements, whole. Glass for glassy crust, hyaloclastite and
    /// pillows (`chem::quench::quench` keeps the melt whole as sideromelane; its density 2.8 g/cm3, `GLASS_DENSITY_G_CM3`);
    /// a crystalline flow is the column's own flow (`flow_comp`) where given, else the same glass. Its porosity is a fresh lava's of its kind (WIRE v2:
    /// `makeup::aquifer::set_lava_pores`, Valgardur's unaltered lava flows and hyaloclastites, Hole 504B's pillows; v1 had none, quench's own
    /// judgment), and the source is marked `Judgment` (`makeup::Source` has no entry for a rock the game made).
    pub fn rock_comp(&self, set: Set) -> super::makeup::Comp {
        use super::makeup::{Comp, Mineral, Source};
        let mat = voxel::rock_mat(set.rock());
        let porosity = super::makeup::aquifer::set_lava_pores(set).0;
        if set == Set::Crystalline
            && let Some(c) = &self.flow_comp
        {
            let mut c = c.clone();
            c.mat = mat;
            c.name = format!("{} (set from lava)", c.name);
            c.porosity = porosity;
            return c;
        }
        let name = match set {
            Set::Crystalline | Set::GlassyCrust => "basalt glass (set from lava)",
            Set::Hyaloclastite => "hyaloclastite (lava quenched in water)",
            Set::Pillow => "pillow basalt (lava quenched under water)",
        };
        Comp {
            name: name.into(),
            mat,
            source: Source::Judgment,
            minerals: vec![(Mineral::Glass, 1.0)],
            el: self.melt.el,
            glass_el: self.melt.el,
            trace_el: [0.0; super::matter::N_EL],
            density: super::chem::quench::GLASS_DENSITY_G_CM3 * 1000.0,
            porosity,
        }
    }

    /// Water's and lava's temperature in a cell (K), lava's crystal fraction and the time its top has stood open (s).
    pub fn cell_heat(&self, i: usize, j: usize, k: usize) -> (f64, f64, f64, f64) {
        let t = self.amb.t_k;
        self.at(i, j, k).map(|s| (f64::from(self.tw[s]), f64::from(self.tl[s]), f64::from(self.xl[s]), f64::from(self.skin[s]))).unwrap_or((t, t, 0.0, 0.0))
    }

    /// All the water in the region, grams: liquid, and the vapour and mist in the air.
    pub fn water_total_g(&self) -> (i64, i64, i64) {
        let liquid: i64 = self.water.iter().map(|&g| i64::from(g)).sum();
        let (vap, mist) = self.gas.totals_mg();
        let pend: i64 = self.pending_vapour.iter().map(|v| v.1).sum();
        (liquid, vap + pend, mist)
    }

    /// All the lava, grams: liquid, set in cells still open, set as whole rock cells.
    pub fn lava_total_g(&self) -> (i64, i64, i64) {
        let liquid: i64 = self.lava.iter().map(|&g| i64::from(g)).sum();
        let frozen: i64 = self.frozen.iter().map(|&g| i64::from(g)).sum();
        (liquid, frozen, self.ledger.lava_rock_g)
    }

    /// The liquids at a point.
    pub fn probe(&self, at: [f64; 3]) -> Probe {
        let mut p = Probe { t_k: self.amb.t_k, pressure_pa: self.amb.p_pa, density: self.amb.air_density(self.amb.t_k), ..Default::default() };
        let Some((i, j, k)) = self.region.cell_of(at) else { return p };
        let h = self.region.h;
        // the liquid over the point, read up its column to the first free surface
        let (mut depth, mut press) = (0.0f64, 0.0f64);
        let z_in = at[2] - (self.region.z0 + k as f64 * h);
        let mut kk = k;
        let mut first = true;
        loop {
            let idx = self.cell(i, j, kk);
            if self.solid[idx] != 0 {
                break;
            }
            let Some(s) = self.at(i, j, kk) else { break };
            let (vw, vl, cap, hf) = self.volumes(s, idx);
            let open = h - hf;
            let (hl, hw) = if vw + vl > cap && cap > 0.0 { (open * vl / (vw + vl), open * vw / (vw + vl)) } else { (vl / (h * h), vw / (h * h)) };
            let base = if first { z_in } else { 0.0 };
            // the liquid above `base` in this cell
            let lava_above = (hf + hl - base).clamp(0.0, hl);
            let water_above = (hf + hl + hw - base.max(hf + hl)).clamp(0.0, hw);
            if first {
                if base < hf + hl && hl > 0.0 {
                    p.lava = true;
                } else if base < hf + hl + hw && hw > 0.0 {
                    p.water = true;
                }
                if p.lava {
                    p.t_k = f64::from(self.tl[s]);
                    p.density = self.melt.density;
                    p.crystals = f64::from(self.xl[s]);
                    p.viscosity = self.melt.viscosity(p.t_k, p.crystals);
                    p.crust_m = props::crust_m(f64::from(self.skin[s]));
                } else if p.water {
                    p.t_k = f64::from(self.tw[s]);
                    p.density = self.amb.water_density;
                }
                if !(p.lava || p.water) {
                    break;
                }
            }
            depth += lava_above + water_above;
            press += self.amb.g * (self.melt.density * lava_above + self.amb.water_density * water_above);
            first = false;
            let full = vw + vl >= cap * (1.0 - 1.0e-6);
            if !full || kk + 1 >= self.region.n[2] {
                break;
            }
            kk += 1;
        }
        p.depth_m = depth;
        p.pressure_pa = self.amb.p_pa + press;
        if !(p.lava || p.water) {
            p.t_k = self.gas.temperature_at(&self.region, at).unwrap_or(self.amb.t_k);
        }
        p
    }

    /// The net upward force (N) on a body of `volume_m3` and `density` whose middle is at a point: the weight of the
    /// liquid (or air) it pushes aside less its own (Archimedes).
    pub fn buoyancy(&self, at: [f64; 3], volume_m3: f64, density: f64) -> f64 {
        let p = self.probe(at);
        (p.density - density) * volume_m3 * self.amb.g
    }

    /// The liquid's surface over a map point: the top of the highest liquid in its column under `z_below`, and which
    /// (None where the column holds none).
    pub fn surface_at(&self, x: f64, y: f64, z_below: f64) -> Option<(f64, Kind)> {
        let (i, j, k0) = self.region.cell_of([x, y, z_below.min(self.region.z0 + (self.region.n[2] as f64 - 0.5) * self.region.h)])?;
        let h = self.region.h;
        for k in (0..=k0).rev() {
            let idx = self.cell(i, j, k);
            if self.solid[idx] != 0 {
                continue;
            }
            let Some(s) = self.at(i, j, k) else { continue };
            let (vw, vl, _, hf) = self.volumes(s, idx);
            if vw + vl > 0.0 {
                let top = self.region.z0 + k as f64 * h + hf + ((vw + vl) / (h * h)).min(h - hf);
                return Some((top, if vw > 0.0 { Kind::Water } else { Kind::Lava }));
            }
        }
        None
    }

    /// A cell's water and lava volume, its open volume (m3) and the height of the set lava on its floor (m).
    fn volumes(&self, s: usize, _idx: usize) -> (f64, f64, f64, f64) {
        let h = self.region.h;
        let vw = f64::from(self.water[s]) / (1000.0 * self.amb.water_density);
        let vl = f64::from(self.lava[s]) / (1000.0 * self.melt.density);
        let vf = self.floor_m3(s);
        let hf = (vf / (h * h)).min(h);
        (vw, vl, (h * h * h - vf).max(0.0), hf)
    }

    /// The volume a cell's set floor takes, m3: its grams at the rock's density; LIVE CYCLE v4 (`clast_packing`), the clasts at their packing.
    pub(crate) fn floor_m3(&self, s: usize) -> f64 {
        let rho = 1000.0 * self.melt.solid_density;
        match self.clast_packing {
            Some(p) => f64::from(self.frozen[s] - self.gran[s]) / rho + f64::from(self.gran[s]) / (rho * p),
            None => f64::from(self.frozen[s]) / rho,
        }
    }

    /// LIVE CYCLE v4: the water over its boil at the air's pressure and the weight of the water over it (`heat::flash`'s boil), where its steam has a
    /// way out (`heat::vents`): the most it is over (K), the grams of the water that is over, the cells.
    pub fn superheat(&self) -> (f64, i64, usize) {
        heat::superheat(self)
    }

    /// LIVE CYCLE v4: the hottest water over its boil (as `superheat`): its cell, grams, temperature and boil (K), the water standing over it (m),
    /// and the liquid lava in it and its six neighbours (g). A diagnostic.
    pub fn superheat_worst(&self) -> Option<([usize; 3], i64, f64, f64, f64, i64)> {
        let [nx, ny, nz] = self.region.n;
        let mut best: Option<([usize; 3], i64, f64, f64, f64, i64)> = None;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let Some(a) = self.at(i, j, k) else { continue };
                    if self.water[a] <= 0 || self.solid[self.cell(i, j, k)] != 0 {
                        continue;
                    }
                    let ts = heat::hydro_boil(self, a, i, j, k);
                    if self.tw[a] > ts && heat::vents(self, i, j, k) && best.is_none_or(|b| self.tw[a] - ts > b.2 - b.3) {
                        let mut lava = i64::from(self.lava[a]);
                        for &(axis, side) in FACES.iter() {
                            let mut c = [i as i64, j as i64, k as i64];
                            c[axis] += side;
                            if c.iter().zip(self.region.n.iter()).all(|(&x, &n)| x >= 0 && (x as usize) < n) {
                                lava += self.lava_g_at(c[0] as usize, c[1] as usize, c[2] as usize).0;
                            }
                        }
                        let d = heat::depth_above_w(self, &self.water, i, j, k);
                        best = Some(([i, j, k], i64::from(self.water[a]), self.tw[a], ts, d, lava));
                    }
                }
            }
        }
        best
    }

    /// LIVE CYCLE v4: a cell's set floor: its volume (m3, `floor_m3`) and the share of its grams that are clasts.
    pub fn floor_of(&self, i: usize, j: usize, k: usize) -> (f64, f64) {
        match self.at(i, j, k) {
            Some(s) if self.frozen[s] > 0 => (self.floor_m3(s), f64::from(self.gran[s]) / f64::from(self.frozen[s])),
            _ => (0.0, 0.0),
        }
    }

    /// Water's fill of a cell (0..1, past 1 when pressed) and lava's, for drawing.
    pub fn fills(&self, i: usize, j: usize, k: usize) -> (f64, f64, f64) {
        let Some(s) = self.at(i, j, k) else { return (0.0, 0.0, 0.0) };
        let idx = self.cell(i, j, k);
        let v = self.region.h.powi(3);
        let (vw, vl, _, hf) = self.volumes(s, idx);
        (vw / v, vl / v, hf / self.region.h)
    }

    /// The sim's step bound (s): the pressed liquid's wave and the fastest flow must not cross a cell in a step.
    pub fn max_step(&self) -> f64 {
        let h = self.region.h;
        let c = (self.amb.g * HEAD_STIFF_M).sqrt();
        (0.5 * h / c).min(0.5 * h / V_MAX)
    }

    /// Advance the sim `dt` seconds (in sub-steps no longer than `max_step`); the steam's air moves once per call.
    pub fn step(&mut self, dt: f64) {
        let n = (dt / self.max_step()).ceil().max(1.0) as usize;
        let ds = dt / n as f64;
        let mut inj = gas::Inject::default();
        inj.vapour.append(&mut self.pending_vapour);
        for _ in 0..n {
            self.sub_step(ds, &mut inj);
        }
        let sh0 = if self.sh_probe.is_some() { heat::superheat(self).0 } else { 0.0 };
        if !self.crust_cells.is_empty() {
            self.dissolve_crusts();
        }
        self.hprobe(10);
        if self.gas.on || !inj.vapour.is_empty() || !inj.heat.is_empty() || !inj.mist.is_empty() {
            let open = self.gas_open();
            let amb = self.amb;
            let back = self.gas.step(dt, open, inj, &amb);
            // mist settled onto the ground and the water comes back as water
            for (gc, mg) in back.deposits {
                self.deposit(gc, mg);
            }
        }
        self.hprobe(11);
        if self.sh_probe.is_some() {
            let sh1 = heat::superheat(self).0;
            if let Some(v) = self.sh_probe.as_mut() {
                v.push((sh0, sh1));
            }
        }
    }

    /// Which gas cells are open to the air: those whose liquid cells are at least half air (not rock, not liquid).
    pub fn gas_open(&self) -> Vec<u8> {
        let g = &self.gas;
        let r = g.r;
        let [gx, gy, gz] = g.n;
        let [nx, ny, nz] = self.region.n;
        let mut out = vec![1u8; gx * gy * gz];
        // LIVE CYCLE v2: a padded box's columns beyond the region take the nearest edge column's ground
        let (pad, ix, iy) = (g.pad, nx.div_ceil(r), ny.div_ceil(r));
        {
            let o = Shared::new(&mut out);
            par::run(gz, &|gk| {
                for gj_out in 0..gy {
                    for gi_out in 0..gx {
                        let gi = gi_out.saturating_sub(pad).min(ix - 1);
                        let gj = gj_out.saturating_sub(pad).min(iy - 1);
                        let (mut air, mut all) = (0usize, 0usize);
                        for k in gk * r..((gk + 1) * r) {
                            for j in gj * r..((gj + 1) * r).min(ny) {
                                for i in gi * r..((gi + 1) * r).min(nx) {
                                    all += 1;
                                    if k >= nz {
                                        air += 1;
                                        continue;
                                    }
                                    let idx = (k * ny + j) * nx + i;
                                    if self.solid[idx] != 0 {
                                        continue;
                                    }
                                    let (w, l, f) = self.fills(i, j, k);
                                    if w + l + f < 0.5 {
                                        air += 1;
                                    }
                                }
                            }
                        }
                        unsafe { *o.at((gk * gy + gj_out) * gx + gi_out) = u8::from(2 * air >= all.max(1)) };
                    }
                }
            });
        }
        out
    }

    /// Mist come down as water: into the lowest open cell of the gas cell (milligrams: whole grams go into the cell, the
    /// rest waits in the gas's book).
    fn deposit(&mut self, gc: usize, mg: i64) {
        self.gas.carry_mg += mg;
        let g = self.gas.carry_mg / 1000;
        if g == 0 {
            return;
        }
        let r = self.gas.r;
        let [gx, gy, _] = self.gas.n;
        let (gi, gj, gk) = (gc % gx, (gc / gx) % gy, gc / (gx * gy));
        let Some((gi, gj)) = self.gas.inner_col(&self.region, gi, gj) else {
            // LIVE CYCLE v2: settled beside the region (a padded box): it left the box there, to the weather's column
            self.gas.carry_mg -= g * 1000;
            self.gas.escaped_mg += g * 1000;
            let col = (gc / gx) % gy * gx + gc % gx;
            if self.gas.escaped_col_mg.len() != gx * gy {
                self.gas.escaped_col_mg.resize(gx * gy, 0);
            }
            self.gas.escaped_col_mg[col] += g * 1000;
            return;
        };
        let [nx, ny, nz] = self.region.n;
        let mut at = None;
        'find: for k in gk * r..((gk + 1) * r).min(nz) {
            for dj in 0..r {
                for di in 0..r {
                    let (i, j) = ((gi * r + (di + r / 2) % r).min(nx - 1), (gj * r + (dj + r / 2) % r).min(ny - 1));
                    if self.solid[self.cell(i, j, k)] == 0 {
                        at = Some((i, j, k));
                        break 'find;
                    }
                }
            }
        }
        let Some((i, j, k)) = at else { return };
        self.gas.carry_mg -= g * 1000;
        let s = self.slot_for(i, j, k);
        let m0 = f64::from(self.water[s]);
        let mut t_in = f64::from(self.gas.t[gc]);
        if self.flash {
            // LIVE CYCLE v4: the mist settles as liquid water, no hotter than the boil where it lands (air hotter than that over the lava
            // cannot hold liquid drops at its temperature; they come down at their boil): the rest of their heat stays in the air's cell.
            // Before, a few grams of mist out of a 150 C cell over the lava landed on a film of a few grams and left it 20 K over its boil.
            let water_over = heat::depth_above_w(self, &self.water, i, j, k);
            let t_cap = props::t_sat(self.amb.p_pa + self.amb.water_density * self.amb.g * water_over);
            if t_in > t_cap {
                let j_back = g as f64 / 1000.0 * self.amb.water_cp * (t_in - t_cap);
                self.gas.warm(gc, j_back, &self.amb);
                t_in = t_cap;
            }
        }
        self.tw[s] = (m0 * self.tw[s] + g as f64 * t_in) / (m0 + g as f64);
        self.water[s] += g as i32;
        self.ledger.returned_g += g;
        let sl = s / BC;
        self.busy[sl] = true;
        self.asleep[sl] = false;
        self.quiet[sl] = 0;
    }

    /// The lava's heat book as `HeatProbe` reads it (J): what its liquid holds in every kept cell, read as `Cycle::heat` reads it,
    /// plus every path out booked.
    pub fn lava_heat_book_j(&self) -> (f64, i64) {
        let [nx, ny, nz] = self.region.n;
        let (mut now, mut in_rock) = (0.0, 0i64);
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if let Some(s) = self.at(i, j, k)
                        && self.lava[s] > 0
                    {
                        now += f64::from(self.lava[s]) / 1000.0 * props::lava_enthalpy(self.tl[s], f64::from(self.xl[s]));
                        if self.solid[self.cell(i, j, k)] != 0 {
                            in_rock += i64::from(self.lava[s]);
                        }
                    }
                }
            }
        }
        let led = &self.ledger;
        (now + led.lava_set_j + led.radiated_j + led.convected_j + led.ground_j + led.lava_to_water_j, in_rock)
    }

    /// `HeatProbe`: what the pass just done changed the lava's heat book by (nothing when the probe is off).
    pub fn hprobe(&mut self, pass: usize) {
        if self.heat_probe.is_none() {
            return;
        }
        let (sd, sc) = self.salt_total_mg();
        let salt_r = self.ledger.salt_in_mg - sd - sc - self.ledger.salt_out_mg;
        let time = self.time;
        let salt_only = self.heat_probe.as_ref().is_some_and(|p| p.salt_only);
        let (t, in_rock) = if salt_only { (0.0, 0) } else { self.lava_heat_book_j() };
        let p = self.heat_probe.as_mut().expect("on");
        let ds = salt_r - p.salt_last;
        if p.primed && ds != 0 {
            p.salt_by[pass] += ds;
            if p.salt_first.is_none() {
                p.salt_first = Some((time, pass));
            }
        }
        p.salt_last = salt_r;
        let mut d = t - p.last;
        if pass == 1 {
            d -= std::mem::take(&mut p.src_j);
        }
        if p.primed {
            p.by[pass] += d;
        }
        p.primed = true;
        p.last = t;
        p.lava_in_rock_g = in_rock;
    }

    fn sub_step(&mut self, dt: f64, inj: &mut gas::Inject) {
        use std::sync::atomic::Ordering;
        self.hprobe(0);
        // the sources
        let srcs: Vec<Source> = self.sources.iter().copied().filter(|s| self.time >= s.from_s && self.time < s.to_s).collect();
        for s in srcs {
            if let Some((i, j, k)) = self.region.cell_of(s.at) {
                let put = self.add(s.at, s.kind, s.kg_s * dt, s.t_k);
                if s.kind == Kind::Lava
                    && let Some(p) = self.heat_probe.as_mut()
                {
                    p.src_j += put as f64 / 1000.0 * props::lava_enthalpy(s.t_k, props::crystals_eq(s.t_k));
                }
                if let Some(q) = self.at(i, j, k) {
                    let sl = q / BC;
                    self.busy[sl] = true;
                    self.asleep[sl] = false;
                    self.quiet[sl] = 0;
                }
            }
        }
        self.hprobe(1);
        let c0 = std::time::Instant::now();
        if self.need_tend || self.want_tend.swap(false, Ordering::Relaxed) || self.substeps % TEND_EVERY == 0 {
            self.tend_bricks();
        }
        self.tend_sleep();
        self.hprobe(2);
        let live: Vec<usize> = (0..self.bat.len()).filter(|&s| self.bat[s] != NONE).collect();
        let awake: Vec<usize> = live.iter().copied().filter(|&s| !self.asleep[s]).collect();
        self.bricks_live += live.len() as u64;
        self.bricks_awake += awake.len() as u64;
        let c1 = std::time::Instant::now();
        // a sleeping column's potentials stand as they were
        self.potentials(&awake);
        let c2 = std::time::Instant::now();
        self.fluxes(&awake, dt);
        self.limit(&awake, dt);
        self.hprobe(3);
        let c3 = std::time::Instant::now();
        self.transfer(&awake, dt);
        self.hprobe(4);
        let c4 = std::time::Instant::now();
        heat::step(self, &awake, dt, inj);
        let c5 = std::time::Instant::now();
        if self.flash {
            heat::flash(self, &awake, inj);
        }
        if let Some(z_min) = self.drain_edges {
            self.drain(z_min);
        }
        if self.lava_walls {
            self.lava_out_walls();
        }
        self.hprobe(9);
        let c6 = std::time::Instant::now();
        for (q, (a, b)) in [(c0, c1), (c1, c2), (c2, c3), (c3, c4), (c4, c5), (c5, c6)].into_iter().enumerate() {
            self.pass_ns[q] += (b - a).as_nanos() as u64;
        }
        self.time += dt;
        self.substeps += 1;
    }

    /// Take the water standing in the side edges' cells at or above `z_min` out of the region.
    fn drain(&mut self, z_min: f64) {
        let [nx, ny, nz] = self.region.n;
        let k0 = (((z_min - self.region.z0) / self.region.h).floor().max(0.0) as usize).min(nz);
        for k in k0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if i != 0 && j != 0 && i != nx - 1 && j != ny - 1 {
                        continue;
                    }
                    if let Some(s) = self.at(i, j, k)
                        && self.water[s] > 0
                    {
                        self.salt_out(s, i64::from(self.water[s]));
                        self.ledger.water_out_g += i64::from(self.water[s]);
                        self.water[s] = 0;
                    }
                }
            }
        }
    }

    /// LIVE CYCLE v4 (`lava_walls`): the liquid lava in the side walls' cells leaves the region with its heat (`Ledger::lava_out_g`, `lava_out_j`).
    fn lava_out_walls(&mut self) {
        let [nx, ny, nz] = self.region.n;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if i != 0 && j != 0 && i != nx - 1 && j != ny - 1 {
                        continue;
                    }
                    if let Some(s) = self.at(i, j, k)
                        && self.lava[s] > 0
                    {
                        let g = self.lava[s];
                        self.ledger.lava_out_j += f64::from(g) / 1000.0 * props::lava_enthalpy(self.tl[s], f64::from(self.xl[s]));
                        self.ledger.lava_out_g += i64::from(g);
                        self.lava[s] = 0;
                        self.quiet[s / BC] = 0;
                    }
                }
            }
        }
    }

    // ───────────────────────── weight ─────────────────────────

    /// Each liquid's potential (J/kg over the region's floor) in every kept cell, read down each column.
    fn potentials(&mut self, live: &[usize]) {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let g = self.amb.g;
        let (rw, rl) = (self.amb.water_density, self.melt.density);
        let mut cols: Vec<usize> = live.iter().map(|&s| self.bat[s] as usize % (self.nb[0] * self.nb[1])).collect();
        cols.sort_unstable();
        cols.dedup();
        let mut pot_v = std::mem::take(&mut self.pot);
        let mut lay_v = std::mem::take(&mut self.lay);
        let mut sup_v = std::mem::take(&mut self.sup);
        {
            let pot = Shared::new(&mut pot_v);
            let lay = Shared::new(&mut lay_v);
            let sup = Shared::new(&mut sup_v);
            let this = &*self;
            par::run(cols.len(), &|c| {
                let bc = cols[c];
                let (bi, bj) = (bc % this.nb[0], bc / this.nb[0]);
                for j in bj * B..((bj + 1) * B).min(ny) {
                    for i in bi * B..((bi + 1) * B).min(nx) {
                        for k in (0..nz).rev() {
                            let idx = (k * ny + j) * nx + i;
                            let Some(s) = this.at(i, j, k) else {
                                continue;
                            };
                            if this.solid[idx] != 0 {
                                unsafe {
                                    *pot.at(s) = [0.0, 0.0];
                                    *lay.at(s) = [0.0, 0.0, 0.0];
                                    *sup.at(s) = 1.0;
                                }
                                continue;
                            }
                            let (vw, vl, cap, hf) = this.volumes(s, idx);
                            // what the cell's water stands on: rock, set lava on its own floor, lava in the cell, or a cell under it full
                            // (over its last `CARRY_RAMP` of fill, as the weight is carried); else it falls free
                            let st = if hf > 0.0 || vl > 0.0 || k == 0 || this.solid[idx - nx * ny] != 0 {
                                1.0
                            } else {
                                match this.at(i, j, k - 1) {
                                    Some(sb) => {
                                        let (bw, bl, bcap, _) = this.volumes(sb, idx - nx * ny);
                                        let fb = if bcap > 0.0 { (bw + bl) / bcap } else { 1.0 };
                                        // a pool's surface: the cell under holds water at least `POOL_TOP` full that itself
                                        // stands on rock or on a full cell; what is over it is the pool's own water (a
                                        // wave's crest, a ripple), not a jet falling free
                                        let pool = fb >= POOL_TOP
                                            && (k == 1 || this.solid[idx - 2 * nx * ny] != 0 || this.at(i, j, k - 2).is_some_and(|sc| {
                                                let (cw, cl, ccap, _) = this.volumes(sc, idx - 2 * nx * ny);
                                                ccap <= 0.0 || (cw + cl) / ccap >= 1.0 - CARRY_RAMP
                                            }));
                                        if pool { 1.0 } else { ((fb - (1.0 - CARRY_RAMP)) / CARRY_RAMP).clamp(0.0, 1.0) }
                                    }
                                    None => 0.0,
                                }
                            };
                            let z_base = k as f64 * h + hf;
                            let open = h - hf;
                            // LIVE CYCLE v2: a cell with no room that holds liquid is pressed by all of it (read against a
                            // thousandth of its volume, `set_lava`'s own tolerance), not taken as exactly full: before, such a
                            // cell took every gram pushed at it and never pushed back
                            let fill = if cap > 0.0 {
                                (vw + vl) / cap
                            } else if vw + vl > 0.0 {
                                (vw + vl) / (1.0e-3 * h * h * h)
                            } else {
                                1.0
                            };
                            let full = fill >= 1.0 - 1.0e-9;
                            let (hl, hw) = if full && vw + vl > 0.0 { (open * vl / (vw + vl), open * vw / (vw + vl)) } else { (vl / (h * h), vw / (h * h)) };
                            // what stands on a cell presses it past full: its weight is held by the cell's pressing
                            // (`HEAD_STIFF_M`), so every push is the gradient of one energy (a weight carried down the
                            // column is not, and it pumped the sloshing)
                            let top = 0.0;
                            let rho_bulk = if vw + vl > 0.0 { (rw * vw + rl * vl) / (vw + vl) } else { rw };
                            let pe = if fill > 1.0 { rho_bulk * g * HEAD_STIFF_M * (fill - 1.0) } else { 0.0 };
                            // water falling free carries no pressure of its own weight (a free jet is at the air's
                            // pressure through and through): it is not pressed sideways, so a falling stream does not
                            // spread as a puddle would; lava's weight is reckoned as before
                            let p_wb = top + pe + rw * g * hw;
                            let p_bot = p_wb + rl * g * hl;
                            let pw = (top + pe + st * rw * g * hw) / rw + g * (z_base + hl);
                            let pl = p_bot / rl + g * z_base;
                            unsafe {
                                *pot.at(s) = [pw as f32, pl as f32];
                                *lay.at(s) = [hw as f32, hl as f32, open as f32];
                                *sup.at(s) = st as f32;
                            }
                        }
                    }
                }
            });
        }
        self.pot = pot_v;
        self.lay = lay_v;
        self.sup = sup_v;
    }

    // ───────────────────────── flow ─────────────────────────

    /// A cell's water and lava layer thickness, its open height, lava's temperature and crystals.
    /// (From the sub-step's start: every pass of a sub-step reads the same layers.)
    fn layers(&self, s: usize, _idx: usize) -> (f64, f64, f64, f64, f64) {
        let l = self.lay[s];
        (f64::from(l[0]), f64::from(l[1]), f64::from(l[2]), self.tl[s], f64::from(self.xl[s]))
    }

    /// Each face's fluxes, accelerated by the potentials and checked by friction.
    fn fluxes(&mut self, awake: &[usize], dt: f64) {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let rl = self.melt.density;
        let mut fw_v = std::mem::take(&mut self.fw);
        let mut fl_v = std::mem::take(&mut self.fl);
        let fw_old = fw_v.clone();
        // LIVE CYCLE v3: lava faces into the open air held shut by their crust this sub-step (`front_held`)
        let held = std::sync::atomic::AtomicI64::new(0);
        {
            let fw_old = &fw_old;
            let fw = Shared::new(&mut fw_v);
            let fl = Shared::new(&mut fl_v);
            let this = &*self;
            par::run(awake.len(), &|li| {
                let s0 = awake[li];
                let (lo, hi) = this.brick_cells(this.bat[s0] as usize);
                for k in lo[2]..hi[2] {
                    for j in lo[1]..hi[1] {
                        for i in lo[0]..hi[0] {
                            let idx = (k * ny + j) * nx + i;
                            let a = s0 * BC + local(i, j, k);
                            let fwa = unsafe { fw.at(a) };
                            let fla = unsafe { fl.at(a) };
                            if this.solid[idx] != 0 {
                                *fwa = [0.0; 3];
                                *fla = [0.0; 3];
                                continue;
                            }
                            let ga = this.layers(a, idx);
                            // the faces the cells below, north and west own: a sleeping or unkept cell there is woken
                            // (or kept) when anything would cross (it does not run to see it itself)
                            for axis in 0..3 {
                                let c = [i, j, k];
                                if c[axis] == 0 {
                                    continue;
                                }
                                let mut m = c;
                                m[axis] -= 1;
                                let (mi, mj, mk) = (m[0], m[1], m[2]);
                                if this.solid[(mk * ny + mj) * nx + mi] != 0 || this.awake_at(mi, mj, mk).is_some() {
                                    continue;
                                }
                                let differs = match this.at(mi, mj, mk) {
                                    Some(q) => {
                                        let gq = this.layers(q, (mk * ny + mj) * nx + mi);
                                        let pq = this.pot[q];
                                        ((this.pot[a][0] - pq[0]).abs() > PHI_WAKE && (ga.0 > 0.0 || gq.0 > 0.0))
                                            || ((this.pot[a][1] - pq[1]).abs() > PHI_WAKE && (ga.1 > 0.0 || gq.1 > 0.0))
                                            || (ga.0 > 0.0 && this.sup[a] <= 0.0 && this.jet[a][axis] < 0.0)
                                    }
                                    None => ga.0 > 0.0 || ga.1 > 0.0,
                                };
                                if differs {
                                    this.call(mi, mj, mk);
                                }
                            }
                            for axis in 0..3 {
                                let (ni, nj, nk) = match axis {
                                    0 => (i + 1, j, k),
                                    1 => (i, j + 1, k),
                                    _ => (i, j, k + 1),
                                };
                                if ni >= nx || nj >= ny || nk >= nz || this.solid[(nk * ny + nj) * nx + ni] != 0 {
                                    fwa[axis] = 0.0;
                                    fla[axis] = 0.0;
                                    continue;
                                }
                                let nidx = (nk * ny + nj) * nx + ni;
                                let Some(b) = this.awake_at(ni, nj, nk) else {
                                    // a sleeping or unkept neighbour: closed now, woken if anything would cross
                                    let pb = this.at(ni, nj, nk).map(|q| this.pot[q]);
                                    let differs = match pb {
                                        Some(pb) => {
                                            let gb = this.layers(this.at(ni, nj, nk).unwrap(), nidx);
                                            let dw = (this.pot[a][0] - pb[0]).abs() > PHI_WAKE && (ga.0 > 0.0 || gb.0 > 0.0);
                                            let dl = (this.pot[a][1] - pb[1]).abs() > PHI_WAKE && (ga.1 > 0.0 || gb.1 > 0.0);
                                            let dj = ga.0 > 0.0 && this.sup[a] <= 0.0 && this.jet[a][axis] > 0.0;
                                            dw || dl || dj
                                        }
                                        None => ga.0 > 0.0 || ga.1 > 0.0,
                                    };
                                    if differs {
                                        this.call(ni, nj, nk);
                                    }
                                    fwa[axis] = 0.0;
                                    fla[axis] = 0.0;
                                    continue;
                                };
                                let (pa, pb) = (this.pot[a], this.pot[b]);
                                let gb = this.layers(b, nidx);
                                // water: the face's velocity
                                {
                                    // (water over a cell that is not full falls on the potentials alone: g (1 + f) for a
                                    // layer f of a cell thick, a thin falling stream at g; any other push would not come
                                    // from a potential and would pump the sloshing)
                                    let dphi = f64::from(pa[0]) - f64::from(pb[0]);
                                    let up = if dphi >= 0.0 { ga } else { gb };
                                    let depth = if axis == 2 { h } else { up.0 };
                                    let mut u = f64::from(fwa[axis]);
                                    // a free jet: water falling free (nothing under it) keeps its own velocity, so a face
                                    // out of it toward where it is going runs at its speed that way (no pressure acts in a
                                    // free jet; the air's drag on it is neglected, judgment: `jet` in docs/WORLD-LIQUID.md)
                                    let ja = axis == 2 && ga.0 > 0.0 && this.sup[a] <= 0.0 && this.jet[a][axis] > 0.0;
                                    let jb = axis == 2 && gb.0 > 0.0 && this.sup[b] <= 0.0 && this.jet[b][axis] < 0.0;
                                    if ja || jb {
                                        let ma = if ja { ga.0 * f64::from(this.jet[a][axis]) } else { 0.0 };
                                        let mb = if jb { -gb.0 * f64::from(this.jet[b][axis]) } else { 0.0 };
                                        u = if ma >= mb { f64::from(this.jet[a][axis]) } else { f64::from(this.jet[b][axis]) };
                                        u = u.clamp(-V_MAX, V_MAX);
                                    } else if up.0 > 0.0 && (axis == 2 || depth > WATER_FILM_M) {
                                        // the water's momentum carried along the axis: the face's velocity taken from upstream
                                        // of it (first-order upwind of u du/dx, by the face's own velocity)
                                        let up_full = up.0 + up.1 >= up.2 * (1.0 - FULL_TOL);
                                        let both_full = ga.0 + ga.1 >= ga.2 * (1.0 - FULL_TOL) && gb.0 + gb.1 >= gb.2 * (1.0 - FULL_TOL);
                                        // only for water falling through air (the face down into a cell that is not full):
                                        // carried through pools and passages it pumps the sloshing up
                                        let falling = axis == 2 && dphi < 0.0 && ga.0 + ga.1 < ga.2 * (1.0 - CARRY_RAMP);
                                        if u == 0.0 && !up_full && falling {
                                            // the face upstream, if water is there to carry its speed in (its own upwind
                                            // cell holds water)
                                            let ups = if dphi > 0.0 {
                                                let mut c = [i as i64, j as i64, k as i64];
                                                c[axis] -= 1;
                                                (c[axis] >= 0)
                                                    .then(|| this.awake_at(c[0] as usize, c[1] as usize, c[2] as usize))
                                                    .flatten()
                                                    .filter(|&q| this.water[q] > 0 && fw_old[q][axis] > 0.0)
                                                    .map(|q| f64::from(fw_old[q][axis]))
                                            } else {
                                                let mut c = [ni as i64, nj as i64, nk as i64];
                                                c[axis] += 1;
                                                (c[axis] < this.region.n[axis] as i64)
                                                    .then(|| this.awake_at(c[0] as usize, c[1] as usize, c[2] as usize))
                                                    .flatten()
                                                    .filter(|&q| this.water[q] > 0 && fw_old[b][axis] < 0.0)
                                                    .map(|_| f64::from(fw_old[b][axis]))
                                            };
                                            // a face newly wet by falling water takes the speed of the water falling into it
                                            if let Some(uu) = ups {
                                                u = uu;
                                            }
                                        }
                                        let damp = WATER_CALM + WATER_CF * u.abs() / depth.max(0.01) + if both_full { PRESSED_CALM } else { 0.0 };
                                        u = (u + dt * dphi / h) / (1.0 + dt * damp);
                                        u = u.clamp(-V_MAX, V_MAX);
                                        // nothing flows out of a cell with no water
                                        let src = if u >= 0.0 { ga } else { gb };
                                        if src.0 <= 0.0 {
                                            u = 0.0;
                                        }
                                    } else {
                                        u = 0.0;
                                    }
                                    // water falling free goes sideways only as a whole parcel (`limit`), never a share
                                    // of it through a face: no pressure acts in a free jet to spread it; and water
                                    // standing on something leaves over a brink into the air at the brink's speed at most
                                    if axis != 2 {
                                        let (src, dst, gs) = if u >= 0.0 { (a, b, ga) } else { (b, a, gb) };
                                        if gs.0 > 0.0 && this.sup[src] <= 0.0 {
                                            u = 0.0;
                                        } else if this.sup[src] > 0.0 && this.sup[dst] <= 0.0 && dphi * u > 0.0 {
                                            let cap = dphi.abs().sqrt() / BRINK_END.powf(1.5);
                                            u = u.clamp(-cap, cap);
                                        }
                                    }
                                    fwa[axis] = u as f32;
                                }
                                // lava: the face's velocity
                                {
                                    let dphi = f64::from(pa[1]) - f64::from(pb[1]);
                                    let up = if dphi >= 0.0 { ga } else { gb };
                                    let depth = if axis == 2 { h } else { up.1 };
                                    let mut u = f64::from(fla[axis]);
                                    if up.1 > 0.0 {
                                        let eta = this.melt.viscosity(up.3, up.4);
                                        let tau_y = props::yield_strength(up.4);
                                        let d = depth.max(0.02);
                                        // the base's shear stress against the yield strength: a Bingham body runs only past it
                                        let tau = rl * d * dphi.abs() / h;
                                        if tau > tau_y && eta.is_finite() {
                                            let accel = dphi / h * (1.0 - tau_y / tau);
                                            // Jeffreys' sheet: mean speed rho g sin(theta) d^2 / (3 eta), as a drag 3 eta / (rho d^2)
                                            let damp = 3.0 * eta / (rl * d * d);
                                            u = ((u + dt * accel) / (1.0 + dt * damp)).clamp(-V_MAX, V_MAX);
                                            let src = if u >= 0.0 { ga } else { gb };
                                            if src.1 <= 0.0 {
                                                u = 0.0;
                                            }
                                            // LIVE CYCLE v3: pahoehoe's front held by its crust (lava into an empty cell beside it)
                                            if this.inflate && axis != 2 && u != 0.0 {
                                                let (s_src, g_src, g_dst) = if u > 0.0 { (a, ga, gb) } else { (b, gb, ga) };
                                                if g_dst.0 <= 0.0 && g_dst.1 <= 0.0 && this.front_held(s_src, g_src, k) {
                                                    u = 0.0;
                                                    held.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                                }
                                            }
                                        } else {
                                            u = 0.0;
                                        }
                                    } else {
                                        u = 0.0;
                                    }
                                    fla[axis] = u as f32;
                                }
                            }
                        }
                    }
                }
            });
        }
        self.fw = fw_v;
        self.fl = fl_v;
        self.ledger.fronts_held += held.into_inner();
    }

    /// LIVE CYCLE v3: whether the crust of a cell's lava holds its face into an empty cell beside it shut (`inflate`). Hon et al. 1994: a
    /// crust 2-5 cm thick "develops enough strength to retain incoming lava, thus increasing the hydrostatic head at the flow front"; the head
    /// "is distributed evenly through the liquid lava core", lifting the sheet. So the front holds while its crust (`props::crust_m` of the
    /// time the cell has held lava, Hon's sqrt-of-time law) is past `props::CRUST_RETAIN_M` and the core's excess pressure at the layer's base
    /// (the pressure there from the potentials less the layer's own weight: the head from upstream) is under `props::CORE_EXCESS_PA`; past it
    /// the front breaks out. `g_src` is the cell's layers (`layers`), `k` its level.
    fn front_held(&self, src: usize, g_src: (f64, f64, f64, f64, f64), k: usize) -> bool {
        let h = self.region.h;
        let (rl, g) = (self.melt.density, self.amb.g);
        let hl = g_src.1;
        if hl <= 0.0 || props::crust_m(f64::from(self.wet[src])) < props::CRUST_RETAIN_M {
            return false;
        }
        let z_base = k as f64 * h + (h - g_src.2);
        let p_bot = rl * (f64::from(self.pot[src][1]) - g * z_base);
        p_bot - rl * g * hl < props::CORE_EXCESS_PA
    }

    /// The flow through a face of a cell (field index `a`) on `side` of `axis`, kg/s out of the cell (negative in), per
    /// liquid, and the field index across. Each liquid's face velocity times its upwind cell's layer times the face's
    /// width times its density. None where the face is closed (the region's edge, a sleeping or unkept cell).
    fn face_out(&self, i: usize, j: usize, k: usize, a: usize, axis: usize, side: i64) -> Option<([f64; 2], usize)> {
        let n = self.region.n;
        let mut c = [i as i64, j as i64, k as i64];
        c[axis] += side;
        if c[0] < 0 || c[1] < 0 || c[2] < 0 || c[0] >= n[0] as i64 || c[1] >= n[1] as i64 || c[2] >= n[2] as i64 {
            return None;
        }
        let (ci, cj, ck) = (c[0] as usize, c[1] as usize, c[2] as usize);
        let b = self.awake_at(ci, cj, ck)?;
        // the face's owner is the lower cell; velocities positive along +axis
        let (lo, hi, lo_idx, hi_idx) = if side > 0 { (a, b, self.cell(i, j, k), self.cell(ci, cj, ck)) } else { (b, a, self.cell(ci, cj, ck), self.cell(i, j, k)) };
        let (uw, ul) = (f64::from(self.fw[lo][axis]), f64::from(self.fl[lo][axis]));
        let h = self.region.h;
        let flow = |u: f64, q: usize| -> f64 {
            if u == 0.0 {
                return 0.0;
            }
            let (up, up_idx) = if u > 0.0 { (lo, lo_idx) } else { (hi, hi_idx) };
            let lay = self.layers(up, up_idx);
            let (layer, rho) = if q == 0 { (lay.0, self.amb.water_density) } else { (lay.1, self.melt.density) };
            rho * h * layer * u
        };
        let f = [flow(uw, 0), flow(ul, 1)];
        // out of `a`: along +axis if `a` is the lower cell
        Some((if side > 0 { f } else { [-f[0], -f[1]] }, b))
    }

    /// Each cell's outflow scale: what flows out in a step is at most what it holds.
    fn limit(&mut self, awake: &[usize], dt: f64) {
        let mut sc_v = std::mem::take(&mut self.scale);
        let mut dr_v = std::mem::take(&mut self.drip);
        {
            let scale = Shared::new(&mut sc_v);
            let drip = Shared::new(&mut dr_v);
            let this = &*self;
            par::run(awake.len(), &|li| {
                let s0 = awake[li];
                let (lo, hi) = this.brick_cells(this.bat[s0] as usize);
                for k in lo[2]..hi[2] {
                    for j in lo[1]..hi[1] {
                        for i in lo[0]..hi[0] {
                            let a = s0 * BC + local(i, j, k);
                            let mut out = [0.0f64; 2];
                            let mut best = [(0.0f64, 255u8); 2];
                            for (fi, (axis, side)) in FACES.into_iter().enumerate() {
                                if let Some((f, _)) = this.face_out(i, j, k, a, axis, side) {
                                    for q in 0..2 {
                                        if f[q] > 0.0 {
                                            out[q] += f[q];
                                            if f[q] > best[q].0 {
                                                best[q] = (f[q], fi as u8);
                                            }
                                        }
                                    }
                                }
                            }
                            let small = [this.water[a] > 0 && this.water[a] < SMALL_G, this.lava[a] > 0 && this.lava[a] < SMALL_G];
                            let mut dw = if small[0] { best[0].1 } else { 255 };
                            // a free jet's water whose middle crosses a side face this step goes through it whole, where
                            // the cell across is open and has room for it (else it waits, falling)
                            if let Some(p) = this.parcel_at(a, dt) {
                                let over = [p[0].abs() - 0.5, p[1].abs() - 0.5];
                                let axis = if over[0] >= over[1] { 0 } else { 1 };
                                if over[axis] > 0.0 {
                                    let side: i64 = if p[axis] > 0.0 { 1 } else { -1 };
                                    let fi = FACES.iter().position(|&f| f == (axis, side)).unwrap();
                                    if let Some((_, b)) = this.face_out(i, j, k, a, axis, side) {
                                        let mut c = [i, j, k];
                                        c[axis] = (c[axis] as i64 + side) as usize;
                                        let lb = this.lay[b];
                                        let room = f64::from(lb[2]) - f64::from(lb[0]) - f64::from(lb[1]);
                                        if this.solid[this.cell(c[0], c[1], c[2])] == 0 && f64::from(this.lay[a][0]) <= room {
                                            dw = PARCEL | fi as u8;
                                        }
                                    }
                                }
                            }
                            unsafe { *drip.at(a) = [dw, if small[1] { best[1].1 } else { 255 }] };
                            let have = [f64::from(this.water[a]) / 1000.0, f64::from(this.lava[a]) / 1000.0];
                            let mut sc = [1.0f32; 2];
                            for q in 0..2 {
                                let o = out[q] * dt;
                                sc[q] = if o > have[q] { (have[q] / o) as f32 } else { 1.0 };
                            }
                            unsafe { *scale.at(a) = sc };
                        }
                    }
                }
            });
        }
        self.scale = sc_v;
        self.drip = dr_v;
    }

    /// Grams of liquid `q` given by cell `donor` through its face `fi` (`FACES` index) carrying `f` kg/s: the flux times
    /// the donor's scale, whole grams toward nought (a cell never gives more than it holds); a small parcel goes whole
    /// through its strongest face, a gram a step at least. Both cells of a face reckon the same number.
    fn grams_through(&self, donor: usize, fi: usize, f: f64, dt: f64, q: usize) -> i64 {
        let d = self.drip[donor][q];
        if d != 255 && d & PARCEL != 0 {
            // a free jet's water moving whole gives nothing through its faces' flows (`transfer` moves it)
            return 0;
        }
        if d != 255 {
            if usize::from(d) != fi {
                return 0;
            }
            let have = i64::from(if q == 0 { self.water[donor] } else { self.lava[donor] });
            return ((f.abs() * dt * f64::from(self.scale[donor][q]) * 1000.0).ceil() as i64).min(have);
        }
        (f.abs() * dt * f64::from(self.scale[donor][q]) * 1000.0).floor() as i64
    }

    /// Where a free jet's water stands across its cell at the end of a step of `dt` (x and y, in cells from the cell's
    /// middle) if it kept to its cell: None where the cell's water is not falling free.
    fn parcel_at(&self, a: usize, dt: f64) -> Option<[f64; 2]> {
        if self.water[a] <= 0 || self.lava[a] > 0 || self.sup[a] > 0.0 {
            return None;
        }
        let h = self.region.h;
        let (p, v) = (self.jp[a], self.jet[a]);
        Some([f64::from(p[0]) + f64::from(v[0]) * dt / h, f64::from(p[1]) + f64::from(v[1]) * dt / h])
    }

    /// Move the grams, carrying each liquid's heat, crystals and crust with it.
    fn transfer(&mut self, awake: &[usize], dt: f64) {
        #[derive(Clone, Copy, Default)]
        struct D {
            w: i64,
            l: i64,
            tw: f64,
            tl: f64,
            xl: f64,
            sk: f64,
            tt: f64,
            wt: f64,
            jv: [f32; 3],
            jp: [f32; 2],
            s: i64,
        }
        let mut d: Vec<D> = vec![D::default(); awake.len() * BC];
        let heat_bounds = self.heat_bounds;
        // LIVE CYCLE v3: crusts lifted with the lava pushed up under them (`inflate`)
        let lifted = std::sync::atomic::AtomicI64::new(0);
        {
            let dd = Shared::new(&mut d);
            let this = &*self;
            par::run(awake.len(), &|li| {
                let s0 = awake[li];
                let (lo, hi) = this.brick_cells(this.bat[s0] as usize);
                for k in lo[2]..hi[2] {
                    for j in lo[1]..hi[1] {
                        for i in lo[0]..hi[0] {
                            let l = local(i, j, k);
                            let a = s0 * BC + l;
                            let w0 = i64::from(this.water[a]);
                            let l0 = i64::from(this.lava[a]);
                            let (mut out_w, mut out_l) = (0i64, 0i64);
                            // LIVE CYCLE v2: the salt the water carries out (`salt_with`: both cells of a face reckon the same)
                            let mut out_s = 0i64;
                            let mut acc = D::default();
                            // LIVE CYCLE v3: the age of the crust lifted into this cell (the lava's time under it), where lava came up
                            // into it from below holding none (`inflate`)
                            let mut wt = f64::from(this.wet[a]);
                            // the water's velocity at the cell's middle (its faces' mean), and the momentum (g m/s)
                            // the water coming in brings: a free jet's own velocity, else the face's
                            let mut vc = [0.0f64; 3];
                            let mut mom = [0.0f64; 3];
                            // where across the cell the water coming in stands (x, y in cells; grams times offset)
                            let mut pin = [0.0f64; 2];
                            // a free jet's water at the step's end, kept to its cell (clamped to it: a face it could not
                            // cross holds it)
                            let at = |c: usize| this.parcel_at(c, dt).map(|p| p.map(|x| x.clamp(-0.5, 0.5))).unwrap_or([0.0; 2]);
                            for (fi, (axis, side)) in FACES.into_iter().enumerate() {
                                let Some((f, b)) = this.face_out(i, j, k, a, axis, side) else { continue };
                                let uf = f64::from(if side > 0 { this.fw[a][axis] } else { this.fw[b][axis] });
                                vc[axis] += 0.5 * uf;
                                // a free jet's water moving whole: out through this face, or in from the cell across
                                if this.drip[a][0] == PARCEL | fi as u8 {
                                    out_w += w0;
                                    out_s += this.salt[a];
                                }
                                if this.drip[b][0] == PARCEL | (fi ^ 1) as u8 {
                                    let g = i64::from(this.water[b]);
                                    acc.w += g;
                                    acc.s += this.salt[b];
                                    acc.tw += g as f64 * f64::from(this.tw[b]);
                                    for (q, m) in mom.iter_mut().enumerate() {
                                        *m += g as f64 * f64::from(this.jet[b][q]);
                                    }
                                    // its place across the cell it came from, unclamped, taken into this cell's frame
                                    let mut p = this.parcel_at(b, dt).unwrap_or([0.0; 2]);
                                    p[axis] += side as f64;
                                    pin[0] += g as f64 * p[0].clamp(-0.5, 0.5);
                                    pin[1] += g as f64 * p[1].clamp(-0.5, 0.5);
                                }
                                if f[0] > 0.0 {
                                    let g = this.grams_through(a, fi, f[0], dt, 0);
                                    out_w += g;
                                    out_s += salt_with(this.salt[a], w0, g);
                                } else if f[0] < 0.0 {
                                    let g = this.grams_through(b, fi ^ 1, f[0], dt, 0);
                                    acc.w += g;
                                    acc.s += salt_with(this.salt[b], i64::from(this.water[b]), g);
                                    acc.tw += g as f64 * f64::from(this.tw[b]);
                                    // falling in from above or below: where it stood across its own cell; across a side
                                    // face: at this cell's face
                                    let p = if axis == 2 {
                                        at(b)
                                    } else {
                                        let mut p = [0.0; 2];
                                        p[axis] = side as f64 * 0.5;
                                        p
                                    };
                                    pin[0] += g as f64 * p[0];
                                    pin[1] += g as f64 * p[1];
                                    if this.sup[b] <= 0.0 {
                                        for (q, m) in mom.iter_mut().enumerate() {
                                            *m += g as f64 * f64::from(this.jet[b][q]);
                                        }
                                    } else if axis != 2 || uf < 0.0 {
                                        // judgment: water pressed up out of a full cell into the air comes in at rest
                                        // (its push is the full cells' pressing, `HEAD_STIFF_M`, a stand-in for the
                                        // weight over them, not a head that would throw a fountain)
                                        mom[axis] += g as f64 * uf;
                                    }
                                }
                                if f[1] > 0.0 {
                                    out_l += this.grams_through(a, fi, f[1], dt, 1);
                                } else if f[1] < 0.0 {
                                    let g = this.grams_through(b, fi ^ 1, f[1], dt, 1);
                                    acc.l += g;
                                    acc.tl += g as f64 * props::lava_enthalpy(this.tl[b], f64::from(this.xl[b]));
                                    acc.tt += g as f64 * this.tl[b];
                                    acc.xl += g as f64 * f64::from(this.xl[b]);
                                    // lava come up from below brings no crust; along the top it brings its own. LIVE CYCLE v3 (`inflate`):
                                    // lava pushed up from below into a cell that held none lifts the crust over it: the crust and its age
                                    // come up with it
                                    let lift = this.inflate && axis == 2 && side < 0 && l0 == 0;
                                    let sk = if axis == 2 && side < 0 && !lift { 0.0 } else { f64::from(this.skin[b]) };
                                    acc.sk += g as f64 * sk;
                                    if lift && g > 0 {
                                        wt = wt.max(f64::from(this.wet[b]));
                                        lifted.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    }
                                }
                            }
                            let keep_w = w0 - out_w;
                            let keep_l = l0 - out_l;
                            let nw = keep_w + acc.w;
                            let nl = keep_l + acc.l;
                            // the water's velocity: falling free, its momentum mixed with what came in, the pull's
                            // speed added, stopped where it meets rock (or the region's edge); else its faces' mean
                            let jv = if nw > 0 && this.sup[a] <= 0.0 {
                                let mut v = [0.0f64; 3];
                                for q in 0..3 {
                                    v[q] = (keep_w as f64 * f64::from(this.jet[a][q]) + mom[q]) / nw as f64;
                                }
                                v[2] -= this.amb.g * dt;
                                for q in 0..3 {
                                    let mut c = [i as i64, j as i64, k as i64];
                                    c[q] += if v[q] > 0.0 { 1 } else { -1 };
                                    let n = this.region.n;
                                    if c[q] < 0 || c[q] >= n[q] as i64 || this.solid[this.cell(c[0] as usize, c[1] as usize, c[2] as usize)] != 0 {
                                        v[q] = 0.0;
                                    }
                                }
                                v.map(|x| x.clamp(-V_MAX, V_MAX) as f32)
                            } else {
                                vc.map(|x| x as f32)
                            };
                            let jp = if nw > 0 && this.sup[a] <= 0.0 {
                                let pk = at(a);
                                [((keep_w as f64 * pk[0] + pin[0]) / nw as f64) as f32, ((keep_w as f64 * pk[1] + pin[1]) / nw as f64) as f32]
                            } else {
                                [0.0; 2]
                            };
                            let tw = if nw > 0 { (keep_w as f64 * f64::from(this.tw[a]) + acc.tw) / nw as f64 } else { f64::from(this.tw[a]) };
                            let (tl, xl, sk) = if nl > 0 {
                                (
                                    {
                                        // lava's heat mixed as enthalpy (its heat capacity varies with temperature)
                                        let xm = (keep_l as f64 * f64::from(this.xl[a]) + acc.xl) / nl as f64;
                                        let hm = (keep_l as f64 * props::lava_enthalpy(this.tl[a], f64::from(this.xl[a])) + acc.tl) / nl as f64;
                                        // the guess: the lava's mass-weighted temperature
                                        let guess = (keep_l as f64 * this.tl[a] + acc.tt) / nl as f64;
                                        if acc.l == 0 {
                                            this.tl[a]
                                        } else if heat_bounds {
                                            // LIVE CYCLE v3 (`heat_bounds`): the temperature for the crystal fraction as it is
                                            // stored (f32), polished by one Newton step past the solver's 1e-3 J/kg: a move then
                                            // keeps the enthalpy it carried (before, the rounding and the tolerance, kept to one
                                            // side by the mass-weighted guess, drifted the 2 h run's book to -2.6e-5)
                                            props::lava_temperature_stored(hm, xm, guess).0
                                        } else {
                                            props::lava_temperature(hm, xm, guess)
                                        }
                                    },
                                    (keep_l as f64 * f64::from(this.xl[a]) + acc.xl) / nl as f64,
                                    (keep_l as f64 * f64::from(this.skin[a]) + acc.sk) / nl as f64,
                                )
                            } else {
                                (f64::from(this.tl[a]), f64::from(this.xl[a]), f64::from(this.skin[a]))
                            };
                            let ns = this.salt[a] - out_s + acc.s;
                            unsafe { *dd.at(li * BC + l) = D { w: nw, l: nl, tw, tl, xl, sk, tt: 0.0, wt, jv, jp, s: ns } };
                        }
                    }
                }
            });
        }
        // apply; keep each face's flux as what moved; each brick's busy and still
        let (bat, bmap, asleep, nb, n) = (&self.bat, &self.bmap, &self.asleep, self.nb, self.region.n);
        let scale = &self.scale;
        let water = Shared::new(&mut self.water);
        let lava = Shared::new(&mut self.lava);
        let tw = Shared::new(&mut self.tw);
        let tl = Shared::new(&mut self.tl);
        let xl = Shared::new(&mut self.xl);
        let skin = Shared::new(&mut self.skin);
        let inflate = self.inflate;
        let wet = Shared::new(&mut self.wet);
        let fw = Shared::new(&mut self.fw);
        let fl = Shared::new(&mut self.fl);
        let jet = Shared::new(&mut self.jet);
        let jpv = Shared::new(&mut self.jp);
        let salt = Shared::new(&mut self.salt);
        let busy = Shared::new(&mut self.busy);
        let quiet = Shared::new(&mut self.quiet);
        let frozen = &self.frozen;
        par::run(awake.len(), &|li| {
            let s0 = awake[li];
            let b = bat[s0] as usize;
            let (bi, bj, bk) = (b % nb[0], (b / nb[0]) % nb[1], b / (nb[0] * nb[1]));
            let (mut any, mut moved) = (false, false);
            for l in 0..BC {
                let (i, j, k) = (bi * B + l % B, bj * B + (l / B) % B, bk * B + l / (B * B));
                if i >= n[0] || j >= n[1] || k >= n[2] {
                    continue;
                }
                let a = s0 * BC + l;
                let v = d[li * BC + l];
                unsafe {
                    if (i64::from(*water.at(a)) - v.w).abs() > QUIET_G.max(i64::from(*water.at(a)) / 10_000) || i64::from(*lava.at(a)) != v.l {
                        moved = true;
                    }
                    *water.at(a) = v.w as i32;
                    *lava.at(a) = v.l as i32;
                    *tw.at(a) = v.tw;
                    *tl.at(a) = v.tl;
                    *xl.at(a) = v.xl as f32;
                    *skin.at(a) = v.sk as f32;
                    if inflate {
                        *wet.at(a) = v.wt as f32;
                    }
                    *jet.at(a) = v.jv;
                    *jpv.at(a) = v.jp;
                    *salt.at(a) = v.s;
                    if v.w != 0 || v.l != 0 {
                        any = true;
                    }
                    if v.l != 0 {
                        moved = true;
                    }
                    let fwa = fw.at(a);
                    let fla = fl.at(a);
                    for axis in 0..3 {
                        let mut c = [i, j, k];
                        c[axis] += 1;
                        if c[axis] >= n[axis] {
                            continue;
                        }
                        let nbk = bmap[bidx(&nb, c[0] / B, c[1] / B, c[2] / B)];
                        let other = (nbk != NONE && !asleep[nbk as usize]).then(|| nbk as usize * BC + local(c[0], c[1], c[2]));
                        let up_w = if fwa[axis] >= 0.0 { Some(a) } else { other };
                        let up_l = if fla[axis] >= 0.0 { Some(a) } else { other };
                        fwa[axis] *= up_w.map(|u| scale[u][0]).unwrap_or(0.0);
                        fla[axis] *= up_l.map(|u| scale[u][1]).unwrap_or(0.0);
                        if fwa[axis].abs() > F_STILL || fla[axis].abs() > F_STILL {
                            moved = true;
                        }
                        if fwa[axis] != 0.0 || fla[axis] != 0.0 {
                            any = true;
                        }
                    }
                }
                if frozen[a] != 0 {
                    // set lava keeps its brick, not its neighbours
                }
            }
            unsafe {
                *busy.at(s0) = any;
                let q = quiet.at(s0);
                *q = if moved { 0 } else { q.saturating_add(1) };
            }
        });
        self.ledger.crusts_lifted += lifted.into_inner();
    }

    // ───────────────────────── for heat ─────────────────────────

    pub(crate) fn live_cells(&self, s0: usize) -> ([usize; 3], [usize; 3]) {
        self.brick_cells(self.bat[s0] as usize)
    }
}

pub(crate) use local as cell_local;

/// LIVE CYCLE v2: the salt (mg) that `g` grams of a cell's water carry out of it, its `salt` in its `water` grams: whole mg
/// toward nought, the same whichever side of a face reckons it.
pub(crate) fn salt_with(salt: i64, water: i64, g: i64) -> i64 {
    if water <= 0 || g <= 0 || salt <= 0 {
        return 0;
    }
    (i128::from(salt) * i128::from(g.min(water)) / i128::from(water)) as i64
}
pub(crate) const BRICK_CELLS: usize = BC;

#[cfg(test)]
#[path = "../../tests/world/liquid__tests.rs"]
mod tests;

/// LIVE CYCLE (`world::cycle`): a cell's lava, grams, read for the cycle's vent guard and its lava book.
impl Liquids {
    /// The liquid lava and the set lava still in the cell (not yet rock), grams; (0, 0) where the cell's brick is not kept.
    pub fn lava_g_at(&self, i: usize, j: usize, k: usize) -> (i64, i64) {
        self.at(i, j, k).map_or((0, 0), |s| (i64::from(self.lava[s]), i64::from(self.frozen[s])))
    }

    /// The liquid water in the cell, grams (0 where its brick is not kept).
    pub fn water_g_at(&self, i: usize, j: usize, k: usize) -> i64 {
        self.at(i, j, k).map_or(0, |s| i64::from(self.water[s]))
    }

    /// The cell holding the most liquid lava: its cell, its liquid lava, set lava and water (grams), and how many of its six
    /// faces open onto a kept cell that is not rock. None where no cell holds lava.
    pub fn fullest_lava(&self) -> Option<([usize; 3], i64, i64, i64, usize)> {
        let [nx, ny, nz] = self.region.n;
        let mut best: Option<([usize; 3], i64)> = None;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if let Some(s) = self.at(i, j, k) {
                        let g = i64::from(self.lava[s]);
                        if g > 0 && best.is_none_or(|b| g > b.1) {
                            best = Some(([i, j, k], g));
                        }
                    }
                }
            }
        }
        let ([i, j, k], g) = best?;
        let s = self.at(i, j, k)?;
        let n = [nx, ny, nz];
        let mut open = 0;
        for axis in 0..3 {
            for d in [-1i64, 1] {
                let mut c = [i as i64, j as i64, k as i64];
                c[axis] += d;
                if c[axis] < 0 || c[axis] >= n[axis] as i64 {
                    continue;
                }
                let (a, b, e) = (c[0] as usize, c[1] as usize, c[2] as usize);
                if self.solid[self.cell(a, b, e)] == 0 && self.at(a, b, e).is_some() {
                    open += 1;
                }
            }
        }
        Some(([i, j, k], g, i64::from(self.frozen[s]), i64::from(self.water[s]), open))
    }

    /// LIVE CYCLE v2: open cells whose set lava fills them (`heat::set_lava`'s test) and that are still open (none should be:
    /// `set_lava` pushes their water out and makes them rock; `Ledger::set_stuck` counts those it could not).
    /// LIVE CYCLE v2: put a cell of the lava's rock (`set`) into an open cell holding no lava nor set lava (a block of the shore that
    /// fell: `cycle::Cycle::shore_settle`): its water and salt go whole into the first open cell round it (`heat::push_water_out`,
    /// booked `Ledger::fallen_displaced_g`). False, and nothing done, where the cell is not open or its water has nowhere to go.
    pub fn place_rock(&mut self, i: usize, j: usize, k: usize, set: Set) -> bool {
        let [nx, ny, nz] = self.region.n;
        if i >= nx || j >= ny || k >= nz {
            return false;
        }
        let idx = self.cell(i, j, k);
        if self.solid[idx] != 0 {
            return false;
        }
        if let Some(s) = self.at(i, j, k) {
            if self.lava[s] > 0 || self.frozen[s] > 0 {
                return false;
            }
            let g = i64::from(self.water[s]);
            if g > 0 {
                let before = self.ledger.set_displaced_g;
                if !heat::push_water_out(self, i, j, k) {
                    return false;
                }
                self.ledger.set_displaced_g = before;
                self.ledger.fallen_displaced_g += g;
            }
        }
        self.solid[idx] = voxel::rock_mat(set.rock());
        self.made.insert(idx, set);
        if let Some(s) = self.at(i, j, k) {
            self.fw[s] = [0.0; 3];
            self.fl[s] = [0.0; 3];
        }
        for &(axis, d) in FACES.iter() {
            let mut c = [i as i64, j as i64, k as i64];
            c[axis] += d;
            if c.iter().zip(self.region.n.iter()).all(|(&x, &n)| x >= 0 && (x as usize) < n) {
                let (a, b, e) = (c[0] as usize, c[1] as usize, c[2] as usize);
                if self.at(a, b, e).is_some() {
                    self.call(a, b, e);
                }
            }
        }
        self.need_tend = true;
        true
    }

    /// LIVE CYCLE v2: whether a cell is open to a falling block: in the region, not rock, no lava and no set lava in it.
    pub fn open_for_rock(&self, i: i64, j: i64, k: i64) -> bool {
        let [nx, ny, nz] = self.region.n;
        if i < 0 || j < 0 || k < 0 || i >= nx as i64 || j >= ny as i64 || k >= nz as i64 {
            return false;
        }
        let (i, j, k) = (i as usize, j as usize, k as usize);
        if self.solid[self.cell(i, j, k)] != 0 {
            return false;
        }
        self.at(i, j, k).is_none_or(|s| self.lava[s] <= 0 && self.frozen[s] <= 0)
    }

    /// LIVE CYCLE v2: the water cells that touch lava and whose steam has no way out (`heat::vents`: sealed under rock that is not
    /// the lava's porous rock): where Mattox and Mangan's littoral explosions start (water trapped under or against lava). Read only.
    pub fn sealed_against_lava(&self) -> Vec<[usize; 3]> {
        let [nx, ny, nz] = self.region.n;
        let mut out = Vec::new();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let Some(s) = self.at(i, j, k) else { continue };
                    if self.water[s] <= 0 || self.solid[self.cell(i, j, k)] != 0 {
                        continue;
                    }
                    let mut touch = self.lava[s] > 0;
                    for &(axis, d) in FACES.iter() {
                        if touch {
                            break;
                        }
                        let mut c = [i as i64, j as i64, k as i64];
                        c[axis] += d;
                        if c.iter().zip(self.region.n.iter()).all(|(&x, &n)| x >= 0 && (x as usize) < n) {
                            touch = self.at(c[0] as usize, c[1] as usize, c[2] as usize).is_some_and(|q| self.lava[q] > 0);
                        }
                    }
                    if touch && !heat::vents(self, i, j, k) {
                        out.push([i, j, k]);
                    }
                }
            }
        }
        out
    }

    /// LIVE CYCLE v3: Mattox & Mangan 1997's confined mixing (`source notes: cycle2-littoral.md`): water sealed against lava under rock
    /// (`sealed_against_lava`) takes the trapped steam back as heat (`heat::rise`), so it warms past its boil at its own pressure; its
    /// saturation pressure (IAPWS-IF97, `props::p_sat`) less that pressure is the pocket's overpressure. M&M reckon the confining pressure as
    /// the weight over the pocket ("a 1-m-thick layer of melt overlain by 1-6 m of rock ... a melt and rock density of 2160 ... and 2300 ...
    /// kg/m3": 0.14-0.25 MPa); here the weight of what stands over the cell up its column to the first open cell (its lava and water by their
    /// grams, a rock cell at M&M's 2300 kg/m3). Past it the pocket bursts: the superheated water flashes to steam at its boil until it is at
    /// its boil (m cw (T - Tsat) = m_steam L, exact), the steam joins the air over the column (`pending_vapour`; booked made = out, its heat
    /// `latent_j` and `steam_out_j`), and the lava's rock over the pocket is broken (its texture hyaloclastite: loose, it falls and slides by
    /// `Cycle::shore_settle`). judgment: the roof's own strength is not counted (M&M's weight only); the blast's throw of clasts is not made
    /// (the broken rock stays in its cells until it falls); the native rock over a pocket is not broken (it is the world's). Returns the
    /// bursts: (cell, overpressure Pa, confining Pa, steam g, work p dV J, rock cells broken, the overburden's mass kg).
    pub fn littoral_bursts(&mut self, cells: &[[usize; 3]]) -> Vec<([usize; 3], f64, f64, i64, f64, usize, f64)> {
        const ROCK_RHO: f64 = 2300.0;
        let h = self.region.h;
        let nz = self.region.n[2];
        let g = self.amb.g;
        let cw = self.amb.water_cp;
        let mut out = Vec::new();
        for &[i, j, k] in cells {
            let Some(s) = self.at(i, j, k) else { continue };
            if self.water[s] <= 0 {
                continue;
            }
            let p_loc = self.amb.p_pa + heat::water_gauge(self, s, k);
            let tw = f64::from(self.tw[s]);
            let ts = props::t_sat(p_loc);
            if tw <= ts {
                continue;
            }
            let dp = props::p_sat(tw) - p_loc;
            // the weight over the pocket, and the rock of the lava's over it
            let (mut kg, mut kk, mut broken) = (0.0f64, k + 1, Vec::new());
            while kk < nz {
                let idx = self.cell(i, j, kk);
                if self.solid[idx] != 0 {
                    kg += ROCK_RHO * h * h * h;
                    if self.made.contains_key(&idx) {
                        broken.push(idx);
                    }
                } else {
                    let (gw, gl) = self.at(i, j, kk).map_or((0, 0), |q| (self.water[q], self.lava[q]));
                    if gw <= 0 && gl <= 0 {
                        break;
                    }
                    kg += f64::from(gw.max(0) + gl.max(0)) / 1000.0;
                }
                kk += 1;
            }
            let confine = kg * g / (h * h);
            if dp <= confine {
                continue;
            }
            let m = f64::from(self.water[s]) / 1000.0;
            let lat = props::latent(ts);
            let steam = ((m * cw * (tw - ts) / lat) * 1000.0).floor() as i64;
            let steam = steam.min(i64::from(self.water[s]));
            if steam <= 0 {
                continue;
            }
            let kz = kk.min(nz - 1);
            let Some(gc) = self.gas.cell_of_liquid(&self.region, i, j, kz) else { continue };
            self.water[s] -= steam as i32;
            self.tw[s] = ts;
            self.pending_vapour.push((gc, steam * 1000, ts));
            let sg = steam as f64 / 1000.0;
            self.ledger.made_g += steam;
            self.ledger.boiled_g += steam;
            self.ledger.latent_j += sg * lat;
            self.ledger.steam_out_j += sg * (cw * ts + lat);
            self.ledger.bursts += 1;
            self.ledger.burst_steam_g += steam;
            if let Some(log) = self.boil_log.as_mut() {
                log.push(Boiled { cell: [i, j, k], g: steam, dry: false });
            }
            for &idx in &broken {
                self.made.insert(idx, Set::Hyaloclastite);
                self.solid[idx] = super::voxel::rock_mat(Set::Hyaloclastite.rock());
            }
            self.quiet[s / BC] = 0;
            let v = sg / (p_loc * props::M_WATER / (props::R_GAS * ts));
            out.push(([i, j, k], dp, confine, steam, dp * v, broken.len(), kg));
        }
        out
    }

    /// LIVE CYCLE v4: a tephra jet (Mattox & Mangan 1997, cycle2-littoral.md 1c, "open mixing"): a bench's collapse opened the liquid lava of cell
    /// (i, j, k) to the sea. "Waves impacting this stream of lava "explode" in a cloud of steam and black tephra"; "We estimate a water/melt mass
    /// mixing ratio of ~0.15". Up to `ratio` of the lava's mass of sea water from the water in the cell and
    /// its six neighbours (`FACES` order), then in the cell its clasts come to rest in and its six, is boiled by the lava's heat (from each water's temperature to its boil, and its latent heat), as much of
    /// it as the lava's heat over its glass transition pays for; the lava breaks to clasts (tephra) holding the rest of its heat (booked
    /// `lava_set_j`) and avalanches to rest (`heat::route_clasts`, or where it broke without `clast_repose`); the steam goes to the air over the
    /// water's column (as the v3 bursts' does). Returns (lava kg, steam g, heat to the water J, the steam's expansion work at the air's pressure J).
    pub fn tephra_jet(&mut self, i: usize, j: usize, k: usize, ratio: f64) -> Option<(f64, i64, f64, f64)> {
        let a = self.at(i, j, k)?;
        let gl = self.lava[a];
        if gl <= 0 {
            return None;
        }
        let cw = self.amb.water_cp;
        let m_l = f64::from(gl) / 1000.0;
        let (t_l, x_l) = (self.tl[a], f64::from(self.xl[a]));
        let h_l = props::lava_enthalpy(t_l, x_l);
        let q_max = (m_l * (h_l - props::lava_enthalpy(self.melt.tg_k.min(t_l), x_l))).max(0.0);
        let mut want = (ratio * f64::from(gl)).floor() as i64;
        let (mut q, mut steam, mut work) = (0.0f64, 0i64, 0.0f64);
        let n = self.region.n;
        // where its clasts come to rest (the lava out of its cell: a bench's stream pours down the new front to the sea, "Lava poured from the
        // exposed tube several meters below the top of the new sea cliff", cycle4-bench-collapse.md): the water round its cell first, then round
        // where it lands
        self.lava[a] = 0;
        let [di, dj, dk] = match self.clast_repose {
            Some(tr) => heat::route_clasts(self, i, j, k, tr),
            None => [i, j, k],
        };
        let mut cells: Vec<[i64; 3]> = Vec::new();
        for o in [[i, j, k], [di, dj, dk]] {
            let o = [o[0] as i64, o[1] as i64, o[2] as i64];
            for c in std::iter::once(o).chain(FACES.iter().map(|&(axis, side)| {
                let mut c = o;
                c[axis] += side;
                c
            })) {
                if !cells.contains(&c) {
                    cells.push(c);
                }
            }
        }
        for c in cells {
            if want <= 0 || c.iter().zip(n.iter()).any(|(&x, &nn)| x < 0 || x >= nn as i64) {
                continue;
            }
            let (ci, cj, ck) = (c[0] as usize, c[1] as usize, c[2] as usize);
            if self.solid[self.cell(ci, cj, ck)] != 0 {
                continue;
            }
            let Some(b) = self.at(ci, cj, ck) else { continue };
            if self.water[b] <= 0 {
                continue;
            }
            let ts = props::t_sat(self.amb.p_pa + heat::water_gauge(self, b, ck));
            let lat = props::latent(ts);
            let per_g = (cw * (ts - self.tw[b]).max(0.0) + lat) / 1000.0;
            let g = want.min(i64::from(self.water[b])).min(((q_max - q) / per_g).floor().max(0.0) as i64);
            if g <= 0 {
                continue;
            }
            // the steam to the air over the water's column
            let mut kk = ck + 1;
            while kk < n[2] && self.at(ci, cj, kk).is_some_and(|q| self.water[q] > 0) && self.solid[self.cell(ci, cj, kk)] == 0 {
                kk += 1;
            }
            let Some(gc) = self.gas.cell_of_liquid(&self.region, ci, cj, kk.min(n[2] - 1)) else { continue };
            self.water[b] -= g as i32;
            if self.salt[b] > 0 {
                self.precipitate(b);
            }
            self.pending_vapour.push((gc, g * 1000, ts));
            let sg = g as f64 / 1000.0;
            q += sg * 1000.0 * per_g;
            self.ledger.made_g += g;
            self.ledger.boiled_g += g;
            self.ledger.latent_j += sg * lat;
            self.ledger.steam_out_j += sg * (cw * ts + lat);
            if let Some(log) = self.boil_log.as_mut() {
                log.push(Boiled { cell: [ci, cj, ck], g, dry: self.water[b] == 0 });
            }
            work += sg / props::M_WATER * props::R_GAS * ts;
            self.quiet[b / BC] = 0;
            steam += g;
            want -= g;
        }
        // the lava breaks whole to tephra, holding what the water did not take
        self.ledger.lava_to_water_j += q;
        self.ledger.lava_set_j += m_l * h_l - q;
        self.ledger.granulated_g += i64::from(gl);
        let d = self.slot_for(di, dj, dk);
        if self.frozen[d] == 0 {
            self.froze_as[d] = Set::Hyaloclastite.code();
        }
        self.frozen[d] += gl;
        self.gran[d] += gl;
        self.frozen_any[d / BC] = true;
        self.quiet[d / BC] = 0;
        self.quiet[a / BC] = 0;
        heat::rock_if_full_pub(self, di, dj, dk);
        Some((m_l, steam, q, work))
    }

    /// LIVE CYCLE v3: open every cell of material `mat` (a coast's beach sand, where the caller's site has none): the part of it under
    /// `sea_top` (m) filled with water as `from_world` fills the sea (pressed by the water over it, `HEAD_STIFF_M`), at the ambient
    /// temperature. A seed, before the books start. Marks the cells in `opened`; returns the cells opened and the water's grams.
    pub fn open_to_sea(&mut self, mat: Mat, sea_top: f64, opened: &mut [bool]) -> (usize, i64) {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let full_g = self.amb.water_density * h * h * h * 1000.0;
        let (mut n, mut grams) = (0usize, 0i64);
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let idx = self.cell(i, j, k);
                    if self.solid[idx] != mat {
                        continue;
                    }
                    self.solid[idx] = 0;
                    opened[idx] = true;
                    n += 1;
                    let lo = self.region.z0 + k as f64 * h;
                    let wet = ((sea_top - lo) / h).clamp(0.0, 1.0);
                    if wet <= 0.0 {
                        continue;
                    }
                    let press = if wet >= 1.0 { ((sea_top - (lo + h)) / HEAD_STIFF_M).max(0.0) } else { 0.0 };
                    let g = (full_g * (wet + press)).round() as i32;
                    let s = self.slot_for(i, j, k);
                    self.water[s] = g;
                    self.tw[s] = self.amb.t_k;
                    grams += i64::from(g);
                }
            }
        }
        self.need_tend = true;
        (n, grams)
    }

    /// LIVE CYCLE v3: the granulated grams (`granulate`) on the set floors of open cells now, and in cells made whole rock
    /// (`Ledger::gran_rock_g`).
    pub fn granulated_now_g(&self) -> (i64, i64) {
        (self.gran.iter().map(|&g| i64::from(g)).sum(), self.ledger.gran_rock_g)
    }

    /// LIVE CYCLE v8: a share of a cell's set floor falls and comes to rest as clasts (`heat::floor_fall`): (grams moved, of them coherent before).
    pub fn floor_fall(&mut self, i: usize, j: usize, k: usize, take_coh: bool, frac: f64) -> Option<(i64, i64)> {
        heat::floor_fall(self, i, j, k, take_coh, frac)
    }

    /// LIVE CYCLE v3: a cell's granulated grams on its set floor.
    pub fn gran_at(&self, i: usize, j: usize, k: usize) -> i64 {
        self.at(i, j, k).map_or(0, |s| i64::from(self.gran[s]))
    }

    pub fn full_set_open(&self) -> usize {
        let [nx, ny, nz] = self.region.n;
        let h = self.region.h;
        let full_m3 = h * h * h * (1.0 - 1.0e-3);
        let mut n = 0;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if let Some(s) = self.at(i, j, k)
                        && self.floor_m3(s) >= full_m3
                        && self.solid[self.cell(i, j, k)] == 0
                    {
                        n += 1;
                    }
                }
            }
        }
        n
    }

    /// LIVE CYCLE v2: salt (mg of the sea's solutes) into the water of every kept cell `pick` chooses, `mg_per_g` per gram of its
    /// water (the sea's own salinity, given by the caller's chemistry), booked `Ledger::salt_in_mg`. Returns the mg put in.
    pub fn salt_water(&mut self, mg_per_g: f64, pick: &dyn Fn(usize, usize, usize) -> bool) -> i64 {
        let [nx, ny, nz] = self.region.n;
        let mut put = 0;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let Some(s) = self.at(i, j, k) else { continue };
                    if self.water[s] <= 0 || !pick(i, j, k) {
                        continue;
                    }
                    let mg = (f64::from(self.water[s]) * mg_per_g).round() as i64;
                    self.salt[s] += mg;
                    put += mg;
                }
            }
        }
        self.ledger.salt_in_mg += put;
        put
    }

    /// LIVE CYCLE v2: the salt in the region, mg: dissolved in the water, laid as crust.
    pub fn salt_total_mg(&self) -> (i64, i64) {
        (self.salt.iter().sum(), self.crust.iter().sum())
    }

    /// LIVE CYCLE v2: a cell's dissolved salt and crust, mg.
    pub fn salt_at(&self, i: usize, j: usize, k: usize) -> (i64, i64) {
        self.at(i, j, k).map_or((0, 0), |s| (self.salt[s], self.crust[s]))
    }

    /// The salt `g` grams of water leaving a cell carry out of the region, booked `Ledger::salt_out_mg`.
    fn salt_out(&mut self, s: usize, g: i64) {
        let mg = salt_with(self.salt[s], i64::from(self.water[s]), g);
        self.salt[s] -= mg;
        self.ledger.salt_out_mg += mg;
    }

    /// A field index's cell.
    fn coords_of(&self, a: usize) -> [usize; 3] {
        let b = self.bat[a / BC] as usize;
        let l = a % BC;
        let (bi, bj, bk) = (b % self.nb[0], (b / self.nb[0]) % self.nb[1], b / (self.nb[0] * self.nb[1]));
        [bi * B + l % B, bj * B + (l / B) % B, bk * B + l / (B * B)]
    }

    /// Lay `mg` of a cell's dissolved salt as crust (its brick kept from then: `frozen_any`, as set lava keeps it).
    fn lay_crust(&mut self, a: usize, mg: i64) {
        if mg <= 0 {
            return;
        }
        self.salt[a] -= mg;
        self.crust[a] += mg;
        self.crust_cells.insert(a);
        self.frozen_any[a / BC] = true;
        if self.crust_log.is_some() {
            let c = self.coords_of(a);
            if let Some(log) = self.crust_log.as_mut() {
                log.push((c, mg));
            }
        }
    }

    /// LIVE CYCLE v2: a cell whose water boiled: where it boiled dry its salt is laid as crust; where it holds more than
    /// `salt_sat_mg_g` per gram, the rest is.
    pub(crate) fn precipitate(&mut self, a: usize) {
        let (w, s) = (i64::from(self.water[a]), self.salt[a]);
        if s <= 0 {
            return;
        }
        let keep = if w <= 0 { 0 } else { self.salt_sat_mg_g.map_or(s, |c| ((w as f64 * c).floor() as i64).min(s)) };
        self.lay_crust(a, s - keep);
    }

    /// LIVE CYCLE v2: water back in a cell with crust dissolves it again, up to what it can hold (`salt_sat_mg_g`; judgment:
    /// at once: halite and the magnesium salts are very soluble, and the liquid's step is seconds).
    fn dissolve_crusts(&mut self) {
        let cells: Vec<usize> = self.crust_cells.iter().copied().collect();
        for a in cells {
            let w = i64::from(self.water[a]);
            if w <= 0 || self.solid_at_slot(a) {
                continue;
            }
            let room = self.salt_sat_mg_g.map_or(i64::MAX, |c| ((w as f64 * c).floor() as i64 - self.salt[a]).max(0));
            let d = self.crust[a].min(room);
            if d <= 0 {
                continue;
            }
            self.crust[a] -= d;
            self.salt[a] += d;
            if self.crust[a] == 0 {
                self.crust_cells.remove(&a);
            }
            if self.crust_log.is_some() {
                let c = self.coords_of(a);
                if let Some(log) = self.crust_log.as_mut() {
                    log.push((c, -d));
                }
            }
        }
    }

    fn solid_at_slot(&self, a: usize) -> bool {
        let [i, j, k] = self.coords_of(a);
        self.solid[self.cell(i, j, k)] != 0
    }
}
