//! The realm's geology, worked out from its history.
//!
//! Nothing here is placed by hand. A world's seed sets six plates of crust
//! adrift (`plates`), and twenty-four epochs are then played forward over
//! the realm's map, oldest first:
//!
//! - where plates close, ranges rise, the crust in front of them sags into
//!   a basin, granite melts its way up beneath them and volcanoes stand over
//!   a sinking sea floor; where plates part, a rift drops and floods with
//!   basalt; where they slide, the rock is sheared and weak;
//! - the sea rises and falls, the realm drifts through wet and dry skies,
//!   and the wind drops its rain on the windward side of whatever stands in
//!   its way (`surface`);
//! - rivers find their way down, cut the high ground by how much water they
//!   carry and how steep and soft it is, and lay what they cut in the lakes
//!   and seas they reach; quiet warm shallows grow limestone, swamps on the
//!   deltas lay down peat, dry basins and lagoons leave salt;
//! - what is buried deep is cooked: peat to coal, mud to slate, limestone to
//!   marble; and what stood under the ranges is laid bare as they wear away.
//!
//! Halfway through (`TURN`) the plates change course, so an old range, worn
//! to its roots, can lie beside a young one still rising.
//!
//! Each cell of the map ends as a **column**: its basement and the beds laid
//! on it, oldest at the bottom, each with the epoch it was laid in. The
//! rare things are where their making puts them (`minerals`): starmetal
//! where iron fell from the sky, adamant in pipes blown up through the
//! oldest thick crust, sunstone in the roofs of granite, mithril in sheared
//! mountain roots, deepglass under the rifts. A prospector who knows how a
//! thing is made knows where to look.
//!
//! Every step is whole-number arithmetic, so a seed makes the same world on
//! the host and in a browser guest. Nothing here draws.

use super::cosmos::{Cosmos, Given};
use crate::{MAP_H, MAP_W};
use super::will::{Chaos, Thing};
use crate::hash;
use crate::strata::{Critical, Province};
use std::sync::{Arc, Mutex};

mod minerals;
mod plates;
mod surface;

pub use minerals::{Gem, GemSite, Lode, GEMS};
pub use plates::{Crust, Plate, Regime, Seam, Tectonics};
pub use surface::Water;

pub const W: i32 = MAP_W;
pub const H: i32 = MAP_H;
pub const N: usize = (W * H) as usize;
/// How many epochs a world's history is played for.
pub const EPOCHS: usize = 24;
/// The epoch the plates change course at.
pub const TURN: usize = 10;
/// How many epochs ago the realm's heart began to rise.
pub const SWELL: usize = 4;
/// The cold spells at the end of the realm's history (`Geology::ice_ages`).
pub const GLACIALS: usize = 3;
/// How far the sea falls in a cold spell, metres (`ice_ages`): the lowest
/// of the last 798 kyr in Spratt & Lisiecki's sea-level stack (2016,
/// Climate of the Past 12: 1079; NOAA paleo data), -130 m.
pub const LOWSTAND: i32 = 130;
/// Where the sea stood on time-average through the cold spells and the
/// warm between them, metres under today's: the same stack's time-weighted
/// mean over 0-798 ka, -52.9 m (its median -50.8). The last epoch, the one
/// the ice ages close, works the shore at it (`play_with`).
pub const GLACIAL_MEAN: i32 = 53;
/// When the cold spells peaked, thousands of years ago: the last glacial
/// maximum some 20 ka (the sea's low 19-20 ka, Clark et al. 2009, Lambeck
/// et al. 2014), the one before some 155-140 ka (Rohling et al. 2017),
/// and marine isotope stage 8's (it begins ~300 ka; its peak taken as
/// 260 - MY reading, no firm figure found). Oldest first.
pub const GLACIAL_KA: [i32; GLACIALS] = [260, 147, 20];
/// Metres of rock to one layer of the strata.
pub const LAYER_M: i32 = 10;
pub const NONE: u32 = u32::MAX;
const NO_ROOF: i32 = i32::MIN;

/// Rain below this is desert, at or above `WET` is swamp weather.
pub const ARID: u8 = 12;
pub const WET: u8 = 28;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum Rock {
    Gneiss,
    Schist,
    Seafloor,
    Granite,
    Basalt,
    Tuff,
    Sandstone,
    Shale,
    Limestone,
    Chalk,
    Peat,
    Coal,
    Salt,
    Ironstone,
    Slate,
    Marble,
    Quartzite,
    Breccia,
}

pub const ROCKS: [Rock; 18] = [
    Rock::Gneiss,
    Rock::Schist,
    Rock::Seafloor,
    Rock::Granite,
    Rock::Basalt,
    Rock::Tuff,
    Rock::Sandstone,
    Rock::Shale,
    Rock::Limestone,
    Rock::Chalk,
    Rock::Peat,
    Rock::Coal,
    Rock::Salt,
    Rock::Ironstone,
    Rock::Slate,
    Rock::Marble,
    Rock::Quartzite,
    Rock::Breccia,
];

impl Rock {
    pub fn name(self) -> &'static str {
        match self {
            Rock::Gneiss => "gneiss",
            Rock::Schist => "schist",
            Rock::Seafloor => "sea-floor basalt",
            Rock::Granite => "granite",
            Rock::Basalt => "basalt",
            Rock::Tuff => "tuff",
            Rock::Sandstone => "sandstone",
            Rock::Shale => "shale",
            Rock::Limestone => "limestone",
            Rock::Chalk => "chalk",
            Rock::Peat => "peat",
            Rock::Coal => "coal",
            Rock::Salt => "salt",
            Rock::Ironstone => "ironstone",
            Rock::Slate => "slate",
            Rock::Marble => "marble",
            Rock::Quartzite => "quartzite",
            Rock::Breccia => "breccia",
        }
    }

    /// How the rock came to be, in a line.
    pub fn made(self) -> &'static str {
        match self {
            Rock::Gneiss => "the oldest crust, the floor of the shields",
            Rock::Schist => "younger crust, pressed and folded",
            Rock::Seafloor => "the floor of the deep sea",
            Rock::Granite => "melt that rose under a range and set below ground",
            Rock::Basalt => "lava poured out where the crust was pulled apart",
            Rock::Tuff => "ash from the volcanoes over a sinking sea floor",
            Rock::Sandstone => "sand a river laid until its water was full",
            Rock::Shale => "mud settled in deep or quiet water",
            Rock::Limestone => "shell and reef grown in clear warm shallows",
            Rock::Chalk => "the fine rain of deeper clear water, flint in it",
            Rock::Peat => "a swamp's dead growth, not yet buried",
            Rock::Coal => "peat buried and pressed",
            Rock::Salt => "what a dried sea or a desert lake left",
            Rock::Ironstone => "iron that rusted out of the first seas",
            Rock::Slate => "mud cooked under a range",
            Rock::Marble => "limestone cooked under a range or beside granite",
            Rock::Quartzite => "sandstone cooked under a range",
            Rock::Breccia => "rock shattered by a fall from the sky or a blast from below",
        }
    }

    /// Its weight, kilograms to a cubic metre.
    pub fn density(self) -> i64 {
        match self {
            Rock::Peat => 500,
            Rock::Coal => 1300,
            Rock::Chalk => 2000,
            Rock::Salt => 2150,
            Rock::Tuff => 2200,
            Rock::Sandstone => 2350,
            Rock::Shale => 2450,
            Rock::Breccia => 2500,
            Rock::Limestone => 2600,
            Rock::Granite | Rock::Quartzite => 2650,
            Rock::Marble | Rock::Gneiss => 2700,
            Rock::Slate | Rock::Schist => 2800,
            Rock::Basalt | Rock::Seafloor => 2950,
            Rock::Ironstone => 3400,
        }
    }

    /// How easily running water cuts it (granite 4, loose peat 16).
    pub(crate) fn soft(self) -> i32 {
        match self {
            Rock::Quartzite => 3,
            Rock::Granite | Rock::Gneiss => 4,
            Rock::Basalt | Rock::Seafloor | Rock::Ironstone => 5,
            Rock::Schist | Rock::Marble | Rock::Slate | Rock::Breccia => 6,
            Rock::Limestone => 7,
            Rock::Sandstone => 8,
            Rock::Chalk => 10,
            Rock::Tuff => 11,
            Rock::Shale | Rock::Coal => 12,
            Rock::Salt => 14,
            Rock::Peat => 16,
        }
    }
}

/// One bed of a column: what it is, how thick in metres, and the epoch it
/// was laid in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Unit {
    pub rock: Rock,
    pub thick: i32,
    pub age: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Sky {
    Humid,
    Arid,
    Mild,
}

/// A body of granite: where it rose, how far it reaches, when, and whether
/// it fed a volcano (an arc's) or melted out of thickened crust.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Pluton {
    pub at: (i32, i32),
    pub reach: i32,
    pub epoch: u8,
    pub arc: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Vent {
    pub at: (i32, i32),
    pub epoch: u8,
    pub rift: bool,
    /// What made it (`VentKind`): a sea plume's shield, its rifts and its
    /// seamount erupt basalt; an arc's volcano, over the granite a closing
    /// seam melts, andesite.
    pub kind: VentKind,
}

/// What a vent is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum VentKind {
    /// Where plates part: a basalt cone on the rift.
    Rift = 1,
    /// A plume under a continent: flood basalt and a caldera.
    Continental = 2,
    /// The living summit of a sea plume's shield.
    ShieldSummit = 3,
    /// A shield's rift-zone vent, low on its flank.
    ShieldRift = 4,
    /// The seamount growing ahead of the chain.
    Seamount = 5,
    /// Over an arc's granite, where a seam closes.
    Arc = 6,
}

/// A level where the water table once stood in rock that water
/// dissolves: there the water ran to its spring and opened passages
/// (caves form at and just below the table - Palmer 1991, "Origin and
/// morphology of limestone caves", GSA Bulletin 103). Kept by its bed (the
/// bed's place in the column, bottom first) and its height over that bed's
/// base, so it rides with the bed as the ground rises or is buried; gone
/// when the bed is worn through it. When the rivers cut down or the ground
/// rises, the table falls away below it and it stands dry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hollow {
    pub bed: u8,
    pub up: u16,
    /// Thousands of years the water stood at it.
    pub kyr: u32,
}

/// A plume: a column of hot mantle rising under a plate, fixed while the
/// plate slides over it. `at` is where it rises now (map cells), `track`
/// each epoch's volcano (or None while it was under the map's edge).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Plume {
    pub at: (i32, i32),
    pub ocean: bool,
    /// Metres of rock a volcano over it piles up in an epoch, at its middle.
    pub flux: i32,
    pub track: Vec<Option<(i32, i32)>>,
    /// The young chain at the map's own scale: each volcano's middle, its
    /// age in millions of years, and its summit over today's sea, metres.
    pub chain: Vec<((i32, i32), i32, i32)>,
    /// The next volcano, still growing on the sea floor ahead of the
    /// youngest island (its middle), if the map holds it.
    pub seamount: Option<(i32, i32)>,
    /// Flanks that slid into the sea: the island's middle, the way the
    /// slide went (thousandths of a radian), the rock it moved and how much
    /// of it lies on the map (metres summed over kilometre cells: millions
    /// of cubic metres; the rest ran on past the map's edge).
    pub slides: Vec<((i32, i32), i32, i64, i64)>,
    /// Each older island's reef: its middle, what kind (fringing, barrier,
    /// atoll, or none and why), and its cells of ring and of fringe.
    pub reefs: Vec<((i32, i32), &'static str, i32, i32)>,
    /// Each older island's drowned reef: its middle, the cells of the
    /// terrace, and how deep the island has sunk (m).
    pub terraces: Vec<((i32, i32), i32, i32)>,
    /// Each older island's ice-age reefs, drowned as the ice melted: its
    /// middle, and each spell's terrace (depth today, m; cells).
    pub lowstands: Vec<((i32, i32), Vec<(i32, i32)>)>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Crater {
    pub at: (i32, i32),
    pub reach: i32,
    pub epoch: u8,
}

pub struct Geology {
    pub seed: u32,
    /// The seed the history was rolled from: the world's own, unless the
    /// Keep's ground had to be looked for (`make`).
    pub roll: u32,
    /// The sky this world was born under, and what it gave the ground.
    pub sky: Arc<Cosmos>,
    pub given: Given,
    /// The will's hand in this ground's making (`super::will::Chaos`).
    pub will: Chaos,
    /// The will the deep has spent raising the land in the realm's epochs,
    /// and the will rain and rivers have spent bringing it down
    /// (`super::will`).
    pub lifted: i64,
    pub worn: i64,
    pub tect: Tectonics,
    /// The basement rock under each cell: bands of the plate's old fabric.
    pub base: Vec<Rock>,
    /// Each plate's grain: the way across its bands.
    pub grain: Vec<(i32, i32)>,
    /// The wind's quarter: 0 from the west, 1 from the east, 2 from the
    /// north, 3 from the south.
    pub wind: u8,
    pub skies: [Sky; EPOCHS],
    pub seas: [i32; EPOCHS],
    /// Top of the basement, metres.
    pub floor: Vec<i32>,
    /// The beds on the basement, oldest first.
    pub cols: Vec<Vec<Unit>>,
    /// The beds' whole thickness.
    pub cover: Vec<i32>,
    /// Basement worn away, metres.
    pub stripped: Vec<i32>,
    /// Mountain-building taken, metres of uplift.
    pub squeeze: Vec<i32>,
    pub stretch: Vec<i32>,
    pub shear: Vec<i32>,
    /// The roof of any granite under the cell, metres above the basement's
    /// first top (`floor + stripped`); `i32::MIN` where there is none.
    roof: Vec<i32>,
    /// And its underside, on the same scale.
    keel: Vec<i32>,
    scree: Vec<i32>,
    /// Metres the ice ages ground out of each cell (`ice_ages`).
    pub ice: Vec<i32>,
    /// How far the heart rises in each of its last epochs, at its middle.
    pub lift: i32,
    pub plutons: Vec<Pluton>,
    pub vents: Vec<Vent>,
    pub plumes: Vec<Plume>,
    /// Each cell's old water-table levels in rock that dissolves.
    pub hollows: Vec<Vec<Hollow>>,
    /// Where the table stood against the cell's basement at the last stage
    /// looked at (`hollow`), metres; i32::MIN before the first.
    table_was: Vec<i32>,
    /// Ground a young volcano built in the last few million years: its age,
    /// tenths of a million years (-1: older ground). The ice ages cut it
    /// only in the cold spells after it stood.
    pub born: Vec<i16>,
    pub craters: Vec<Crater>,
    pub pipes: Vec<(i32, i32)>,
    /// Today's sea level, metres on the same scale as `floor`.
    pub sea: i32,
    pub rain: Vec<u8>,
    /// Today's water surface where there is water, else the ground.
    pub level: Vec<i32>,
    pub flow: Vec<u32>,
    pub down: Vec<u32>,
    /// Every cell, lowest water first (a cell after the one it drains to).
    pub order: Vec<u32>,
    pub water: Vec<Water>,
    pub province: Vec<Province>,
    pub lodes: Vec<Lode>,
    pub gems: Vec<GemSite>,
}

pub fn at(x: i32, y: i32) -> usize {
    (y * W + x) as usize
}

pub fn inside(x: i32, y: i32) -> bool {
    x >= 0 && y >= 0 && x < W && y < H
}

pub fn xy(i: usize) -> (i32, i32) {
    ((i as i32) % W, (i as i32) / W)
}

pub(crate) fn isqrt(v: u32) -> i32 {
    v.isqrt() as i32
}

/// Smooth value noise, `0..=255`, in whole numbers.
pub(crate) fn vnoise(x: i32, y: i32, cell: i32, seed: u32) -> i32 {
    let (gx, gy) = (x.div_euclid(cell), y.div_euclid(cell));
    let fx = x.rem_euclid(cell) * 256 / cell;
    let fy = y.rem_euclid(cell) * 256 / cell;
    let sx = fx * fx * (768 - 2 * fx) >> 16;
    let sy = fy * fy * (768 - 2 * fy) >> 16;
    let v = |a: i32, b: i32| (hash(a, b, seed) & 255) as i32;
    let top = v(gx, gy) * (256 - sx) + v(gx + 1, gy) * sx;
    let bot = v(gx, gy + 1) * (256 - sx) + v(gx + 1, gy + 1) * sx;
    (top * (256 - sy) + bot * sy) >> 16
}

pub(crate) fn fbm(x: i32, y: i32, seed: u32) -> i32 {
    (vnoise(x, y, 40, seed) * 4 + vnoise(x, y, 19, seed ^ 0x51) * 2 + vnoise(x, y, 9, seed ^ 0xa2)) / 7
}

pub(crate) const AROUND: [(i32, i32); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)];

impl Geology {
    /// The world a seed makes, made once and kept.
    pub fn of(seed: u32) -> Arc<Geology> {
        static KEPT: Mutex<Vec<Arc<Geology>>> = Mutex::new(Vec::new());
        {
            let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(g) = kept.iter().find(|g| g.seed == seed) {
                return g.clone();
            }
        }
        let made = Arc::new(Geology::make(seed));
        let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
        if kept.len() >= 4 {
            kept.remove(0);
        }
        kept.push(made.clone());
        made
    }

    /// Make a seed's world. The realm is built where the ground is fit to
    /// build on: a history that leaves the Keep's ground under water is
    /// another place on that world, and the next is tried (six at most).
    pub fn make(seed: u32) -> Geology {
        Geology::make_under(seed, &Cosmos::of(seed), false)
    }

    /// The same world's ground with the will's hand held still: what the
    /// laws alone would have made under the same sky. For measuring what
    /// the will's chaos does; the realm is never built on it.
    pub fn still(seed: u32) -> Geology {
        Geology::make_under(seed, &Cosmos::of(seed), true)
    }

    fn make_under(seed: u32, sky: &Arc<Cosmos>, still: bool) -> Geology {
        let mut first = None;
        for k in 0..6 {
            let roll = if k == 0 { seed } else { hash(k, 0x6e0, seed) };
            let will = if still { Chaos::still(roll) } else { Chaos::of(roll) };
            let g = Geology::play_with(seed, roll, sky, will, &mut |_, _| {});
            if g.keep_stands() {
                return g;
            }
            first.get_or_insert(g);
        }
        first.expect("six worlds were played")
    }

    /// Whether the Keep's ground and the home cave's mouth are dry land,
    /// above the sea and below the snows.
    pub fn keep_stands(&self) -> bool {
        use crate::KEEP;
        let home = crate::HOME_TILE;
        let (tx, ty, tw, th) = KEEP;
        let mut cells: Vec<usize> = (ty..ty + th).flat_map(|y| (tx..tx + tw).map(move |x| at(x, y))).collect();
        cells.push(at(home.0, home.1));
        cells.iter().all(|&i| self.water[i] == Water::Land && (3..=1500).contains(&(self.height(i) - self.sea)))
    }

    /// Make a seed's world again with someone watching: `watch` is shown
    /// the world after each epoch (its number, and the world as it then
    /// stood, the sea at that epoch's level).
    pub fn watched(seed: u32, mut watch: impl FnMut(usize, &Geology)) -> Geology {
        let roll = Geology::make(seed).roll;
        Geology::play_with(seed, roll, &Cosmos::of(seed), Chaos::of(roll), &mut watch)
    }

    fn play_with(seed: u32, roll: u32, sky: &Arc<Cosmos>, will: Chaos, watch: &mut dyn FnMut(usize, &Geology)) -> Geology {
        let given = sky.given();
        let tect = Tectonics::raise(roll, &given);
        let mut g = Geology {
            seed,
            roll,
            sky: sky.clone(),
            given,
            will,
            lifted: 0,
            worn: 0,
            tect,
            wind: (hash(3, 9, roll ^ 0x0a1d) % 4) as u8,
            skies: skies(roll, given.wet, given.dry),
            seas: seas(roll, given.sea_shift),
            base: vec![Rock::Gneiss; N],
            grain: Vec::new(),
            keel: vec![NO_ROOF; N],
            floor: vec![0; N],
            cols: vec![Vec::new(); N],
            cover: vec![0; N],
            stripped: vec![0; N],
            squeeze: vec![0; N],
            stretch: vec![0; N],
            shear: vec![0; N],
            roof: vec![NO_ROOF; N],
            scree: vec![0; N],
            ice: vec![0; N],
            lift: 0,
            plutons: Vec::new(),
            vents: Vec::new(),
            plumes: Vec::new(),
            hollows: vec![Vec::new(); N],
            table_was: vec![i32::MIN; N],
            born: vec![-1; N],
            craters: Vec::new(),
            pipes: Vec::new(),
            sea: 0,
            rain: vec![0; N],
            level: vec![0; N],
            flow: vec![0; N],
            down: vec![NONE; N],
            order: Vec::new(),
            water: vec![Water::Land; N],
            province: vec![Province::Granite; N],
            lodes: Vec::new(),
            gems: Vec::new(),
        };
        g.found();
        let falls = minerals::falls(roll, given.falls);
        let pull = sky.home.gravity;
        for t in 0..EPOCHS {
            // The will's two great spendings on the land are kept: what
            // the deep puts into its height, and what the rain takes out.
            let before = g.held_in_height(pull);
            g.heave(t);
            g.magma(t);
            g.plume(t);
            g.strikes(t, &falls);
            let raised = g.held_in_height(pull);
            // (The last epoch, the ice ages', works its shore and rivers at
            // the cold spells' time-mean sea, GLACIAL_MEAN under its own:
            // the shelf seen today was cut and built at it - a judgment on
            // the timing - and today's sea stands over it.)
            let worked = if t + 1 == EPOCHS { g.seas[t] - GLACIAL_MEAN } else { g.seas[t] };
            g.weather(t, worked, g.skies[t], true);
            g.cook();
            g.lifted += (raised - before).max(0);
            g.worn += (raised - g.held_in_height(pull)).max(0);
            watch(t, &g);
        }
        g.young_islands();
        g.live_arcs();
        g.ice_ages(watch);
        g.settle();
        g.prospect();
        g.chart();
        g
    }

    pub fn height(&self, i: usize) -> i32 {
        self.floor[i] + self.cover[i]
    }

    /// An amount of change at a cell in an epoch, as the will leaves it.
    fn swayed(&self, amount: i32, what: Thing, i: usize, t: usize) -> i32 {
        let (x, y) = xy(i);
        self.will.sway_over(i64::from(amount), what, x, y, t as i32) as i32
    }

    /// The will held in the height of all the ground that stands above the
    /// level the sea keeps on average.
    fn held_in_height(&self, pull: i64) -> i64 {
        (0..N).map(|i| super::will::in_height(i64::from(self.height(i)), pull)).sum()
    }

    /// Metres above today's sea (below it, negative).
    pub fn above_sea(&self, x: i32, y: i32) -> i32 {
        self.height(at(x, y)) - self.sea
    }

    pub fn basement(&self, i: usize) -> Rock {
        self.base[i]
    }

    pub fn crust(&self, i: usize) -> Crust {
        self.tect.plates[usize::from(self.tect.plate[i])].crust
    }

    /// Where the granite's roof stands under a cell, if any does.
    pub fn granite_top(&self, i: usize) -> Option<i32> {
        (self.roof[i] != NO_ROOF).then(|| self.floor[i] + self.stripped[i] + self.roof[i])
    }

    /// The roof and the keel of any granite under a cell, metres above
    /// the basement's first top (`floor + stripped`).
    pub fn granite_lens(&self, i: usize) -> Option<(i32, i32)> {
        (self.roof[i] != NO_ROOF).then(|| (self.roof[i], self.keel[i]))
    }

    fn granite_at(&self, i: usize, height: i32) -> bool {
        if self.roof[i] == NO_ROOF {
            return false;
        }
        let rel = height - self.floor[i] - self.stripped[i];
        rel <= self.roof[i] && rel >= self.keel[i]
    }

    /// The basement rock at a height under a cell. Its bands lean: a tile
    /// sideways for every 250 m down, across the plate's grain, so a shaft
    /// passes from band to band.
    fn bedrock(&self, i: usize, height: i32) -> Rock {
        let lean = (self.floor[i] + self.stripped[i] - height).max(0) / 250;
        let (a, b) = self.grain[usize::from(self.tect.plate[i])];
        let (x, y) = xy(i);
        let j = at((x + lean * a / 3).clamp(0, W - 1), (y + lean * b / 3).clamp(0, H - 1));
        if self.tect.plate[j] == self.tect.plate[i] { self.base[j] } else { self.base[i] }
    }

    /// The rock at the surface.
    pub fn top(&self, i: usize) -> Rock {
        if self.granite_at(i, self.height(i)) {
            return Rock::Granite;
        }
        self.cols[i].last().map_or_else(|| self.bedrock(i, self.height(i)), |u| u.rock)
    }

    /// The rock so many metres under the surface of a tile.
    pub fn rock_under(&self, x: i32, y: i32, depth_m: i32) -> Rock {
        let i = at(x.clamp(0, W - 1), y.clamp(0, H - 1));
        let want = self.height(i) - depth_m.max(0);
        if self.granite_at(i, want) {
            return Rock::Granite;
        }
        let mut top = self.height(i);
        for u in self.cols[i].iter().rev() {
            top -= u.thick;
            if want >= top {
                return u.rock;
            }
        }
        self.bedrock(i, want)
    }

    /// The rock a strata layer of a cave sunk on a tile is cut in.
    pub fn rock_of_layer(&self, x: i32, y: i32, layer: u16) -> Rock {
        self.rock_under(x, y, i32::from(layer) * LAYER_M)
    }

    /// How hard the country was cooked and how much of it shows: 0 not at
    /// all, 3 the deep core of a range laid bare.
    pub fn grade(&self, i: usize) -> u8 {
        let (sq, st) = (self.squeeze[i], self.stripped[i]);
        if sq >= 2400 && st >= 1200 {
            3
        } else if sq >= 1500 && st >= 500 {
            2
        } else if sq >= 600 && st >= 120 {
            1
        } else {
            0
        }
    }

    /// The thickness of the given rocks in the top so many metres.
    pub fn thick_of(&self, i: usize, rocks: &[Rock], within: i32) -> i32 {
        let mut deep = 0;
        let mut sum = 0;
        for u in self.cols[i].iter().rev() {
            if deep >= within {
                break;
            }
            if rocks.contains(&u.rock) {
                sum += u.thick.min(within - deep);
            }
            deep += u.thick;
        }
        sum
    }

    pub(crate) fn lay(&mut self, i: usize, rock: Rock, thick: i32, age: u8) {
        if thick <= 0 {
            return;
        }
        match self.cols[i].last_mut() {
            Some(u) if u.rock == rock => u.thick += thick,
            _ => self.cols[i].push(Unit { rock, thick, age }),
        }
        self.cover[i] += thick;
    }

    pub(crate) fn strip(&mut self, i: usize, amount: i32) {
        let mut left = amount.max(0);
        while left > 0 {
            match self.cols[i].last_mut() {
                Some(u) if u.thick > left => {
                    u.thick -= left;
                    self.cover[i] -= left;
                    left = 0;
                }
                Some(u) => {
                    left -= u.thick;
                    self.cover[i] -= u.thick;
                    self.cols[i].pop();
                }
                None => {
                    self.floor[i] -= left;
                    self.stripped[i] += left;
                    left = 0;
                }
            }
        }
        // A cave level goes with its bed: gone when the bed is, and when the
        // bed is worn down through it.
        if !self.hollows[i].is_empty() {
            let n = self.cols[i].len();
            let top = self.cols[i].last().map_or(0, |u| u.thick);
            self.hollows[i].retain(|h| usize::from(h.bed) + 1 < n || (usize::from(h.bed) + 1 == n && i32::from(h.up) < top));
        }
    }

    /// The first ground: each plate's crust at its own height, the shields
    /// standing proud, the sea floor down a continental slope to the depth
    /// of its age, with the joins eased. (No shelf is laid here: shelves are
    /// the waves' work on what the rivers bring, made in `wear` epoch by
    /// epoch at each epoch's sea.)
    fn found(&mut self) {
        // How far each cell lies from the nearest cell of the other kind of
        // crust (sea floor or land), kilometres (a chamfer, 3 a side, 4 a
        // corner, so near round).
        let ocean: Vec<bool> = (0..N).map(|i| self.crust(i) == Crust::Ocean).collect();
        let mut edge = vec![i32::MAX / 2; N];
        for i in 0..N {
            let (x, y) = xy(i);
            if [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|&(dx, dy)| inside(x + dx, y + dy) && ocean[at(x + dx, y + dy)] != ocean[i]) {
                edge[i] = 1;
            }
        }
        for pass in 0..2 {
            let order: Vec<usize> = if pass == 0 { (0..N).collect() } else { (0..N).rev().collect() };
            for i in order {
                let (x, y) = xy(i);
                for (dx, dy, w) in [(-1, 0, 3), (0, -1, 3), (-1, -1, 4), (1, -1, 4)] {
                    let (dx, dy) = if pass == 0 { (dx, dy) } else { (-dx, -dy) };
                    if inside(x + dx, y + dy) {
                        let j = at(x + dx, y + dy);
                        if ocean[j] == ocean[i] && edge[j] < i32::MAX / 2 {
                            edge[i] = edge[i].min(edge[j] + w);
                        }
                    }
                }
            }
        }
        // The sea floor's age, millions of years: crust made at a ridge and
        // carried off it, so its distance from a seam that is parting now
        // over the spreading rate - a side of the Mid-Atlantic Ridge's
        // "average spreading rate of about 2.5 centimetres per year"
        // (Wikipedia, "Mid-Atlantic Ridge"), 12.5 km a million years. Where
        // no parting seam of its plate is on the map, its ridge is far off
        // and its floor old: the oldest the sea floor keeps, "about up to
        // 180-200 million years" ("Oceanic crust"; deeper, older floor has
        // gone back down into the mantle), 180.
        let ridge = |i: usize| -> f64 {
            let p = self.tect.plate[i];
            self.tect
                .seams
                .iter()
                .filter(|s| (s.a == p || s.b == p) && s.regime[1] == plates::Regime::Diverge && s.far[i] != u16::MAX)
                .map(|s| f64::from(s.far[i]) / 5.0 / 12.5)
                .fold(180.0, f64::min)
        };
        // Its depth by that age (Parsons & Sclater 1977, J. Geophys. Res.
        // 82: 803, the North Pacific and North Atlantic): 2500 + 350 sqrt(t)
        // m to 20 My, then the cooling plate's 6400 - 3200 exp(-t / 62.8).
        let deep = |t: f64| if t < 20.0 { 2500.0 + 350.0 * t.sqrt() } else { 6400.0 - 3200.0 * (-t / 62.8).exp() };
        let mut base: Vec<i32> = (0..N)
            .map(|i| match self.tect.plates[usize::from(self.tect.plate[i])].crust {
                Crust::Craton => 260,
                Crust::Terrane => 110,
                // The sea floor: from its edge at the shelf's break, "roughly
                // 140 m", down the continental slope at its "average angle
                // ... 3 deg" (52 m a km; Wikipedia, "Continental shelf",
                // "Continental margin") to the floor's own depth. (The shelf
                // itself is built over the join out of what the rivers
                // bring, in `wear`.)
                Crust::Ocean => -((140.0 + 52.4 * f64::from(edge[i].min(10_000)) / 3.0).min(deep(ridge(i))) as i32),
            })
            .collect();
        for _ in 0..3 {
            base = surface::blur(&base, 4);
        }
        // Each plate's basement is banded along its own old grain: belts of
        // greenstone and domes of old granite in a shield's gneiss, slate,
        // quartzite and marble folded into a younger land's schist. Hard
        // bands will stand as ridges when the rivers get to them.
        const GRAIN: [(i32, i32); 6] = [(3, 1), (1, 3), (2, 2), (3, -1), (1, -3), (2, -2)];
        self.grain = (0..self.tect.plates.len()).map(|k| GRAIN[(hash(k as i32, 5, self.roll ^ 0x62a1) % 6) as usize]).collect();
        for i in 0..N {
            let (x, y) = xy(i);
            self.floor[i] = base[i] + (fbm(x, y, self.roll ^ 0xf100) - 128) * 3 / 2;
            let k = i32::from(self.tect.plate[i]);
            let (a, b) = self.grain[k as usize];
            let band = (x * a + y * b + (fbm(x, y, self.roll ^ 0x62a2) - 128) * 30 / 128).div_euclid(11);
            let lot = hash(band, k, self.roll ^ 0x62a3) % 16;
            self.base[i] = match self.crust(i) {
                Crust::Craton => match lot {
                    0..=2 => Rock::Schist,
                    3..=6 => Rock::Granite,
                    _ => Rock::Gneiss,
                },
                Crust::Terrane => match lot {
                    0..=2 => Rock::Slate,
                    3..=4 => Rock::Quartzite,
                    5 => Rock::Marble,
                    _ => Rock::Schist,
                },
                Crust::Ocean => Rock::Seafloor,
            };
        }
    }

    fn heave(&mut self, t: usize) {
        let p = usize::from(t >= TURN);
        // The heart of the realm is a basin: it sinks slowly for most of
        // the world's history, taking in whatever each epoch lays, and in
        // the last four epochs the whole of it swells up and out of the
        // water. So the Keep stands on dry ground with the realm's history
        // in beds under it.
        let (hx, hy) = plates::HEART;
        if t + SWELL == EPOCHS {
            // It rises as far as it must to stand clear of the highest sea
            // still to come.
            use crate::KEEP;
            let (tx, ty, tw, th) = KEEP;
            let low = (ty..ty + th).flat_map(|y| (tx..tx + tw).map(move |x| at(x, y))).map(|i| self.height(i)).min().unwrap_or(0);
            let high_sea = self.seas[t..].iter().copied().max().unwrap_or(0);
            self.lift = ((high_sea + 90 - low) * 10 / 7 / SWELL as i32 + 1).max(30);
        }
        // The basin's deepest place is between the Keep and the home cave's
        // mouth (so the cave goes down through the thick of the beds), and
        // the swell lifts one side higher than the other, by lot: so the
        // heart is country with a lie to it, crossed by rivers, not a bowl
        // with the Keep at the bottom or a dome with it on top.
        let home = crate::HOME_TILE;
        let (bx, by) = ((hx + home.0) / 2, (hy + home.1) / 2);
        let (tx, ty) = AROUND[(hash(7, 2, self.roll ^ 0xba50) % 8) as usize];
        for i in 0..N {
            let (x, y) = xy(i);
            let d2 = (x - hx).pow(2) + (y - hy).pow(2);
            if t + SWELL < EPOCHS {
                // (Its edge wanders: no hollow in the ground is a drawn
                // circle.)
                let b2 = ((x - bx).pow(2) + (y - by).pow(2)) * 256 / (96 + fbm(x, y, self.roll ^ 0xba51) * 5 / 4);
                if b2 < 42 * 42 {
                    self.floor[i] -= self.swayed(50 * (42 * 42 - b2) / (42 * 42), Thing::Heave, i, t);
                }
            } else {
                let s2 = d2 * 256 / (160 + fbm(x, y, self.roll ^ 0x5e11) * 3 / 4);
                if s2 < 60 * 60 {
                    let lean = 90 + (x - hx) * tx + (y - hy) * ty;
                    self.floor[i] += self.swayed(self.lift * lean / 90 * (60 * 60 - s2) / (60 * 60), Thing::Heave, i, t);
                }
            }
            let mut h = self.tect.heave[p][i];
            // A range is pushed up against the world's pull: higher on a
            // light world, lower on a heavy one.
            if h.rise > 0 {
                h.rise = h.rise * self.given.heft / 1000;
                h.squeeze = h.squeeze * self.given.heft / 1000;
            }
            // (The will sways the rise and the squeeze together: it is one
            // push.)
            let lean = self.will.lean_over(Thing::Heave, x, y, t as i32 + 100);
            self.floor[i] += self.will.moved(i64::from(h.rise), lean, Thing::Heave, i as i32, t as i32) as i32;
            self.squeeze[i] += self.will.moved(i64::from(h.squeeze), lean, Thing::Heave, i as i32, t as i32 + 50) as i32;
            self.stretch[i] += h.stretch * (1 + p as i32);
            self.shear[i] = self.shear[i].max(h.shear);
        }
    }

    /// Melt: granite and volcanoes where plates close, basalt where they part.
    fn magma(&mut self, t: usize) {
        let p = usize::from(t >= TURN);
        for k in 0..self.tect.seams.len() {
            let (regime, force, under) = {
                let s = &self.tect.seams[k];
                (s.regime[p], s.force[p], s.under[p])
            };
            let salt = self.roll ^ (t as u32 * 131 + k as u32 * 17);
            match regime {
                Regime::Converge => {
                    let arc = under.is_some();
                    if !arc && t % 3 != 0 {
                        continue;
                    }
                    let (lo, hi) = if arc { (6, 11) } else { (3, 10) };
                    // Along the seam, by lot, and by choice not on top of
                    // a body already there.
                    let pick = (0..N)
                        .filter(|&i| {
                            let d = i32::from(self.tect.seams[k].far[i]) / 5;
                            let (x, y) = xy(i);
                            d >= lo && d <= hi && Some(self.tect.plate[i]) != under && x >= 8 && y >= 8 && x < W - 8 && y < H - 8
                        })
                        .min_by_key(|&i| {
                            let (x, y) = xy(i);
                            let crowded = self.plutons.iter().any(|p| (p.at.0 - x).abs().max((p.at.1 - y).abs()) < 9);
                            (crowded, hash(x, y, salt ^ 0x3a93))
                        });
                    if let Some(i) = pick {
                        self.intrude(i, t, arc);
                    }
                }
                Regime::Diverge => {
                    for i in 0..N {
                        let d = i32::from(self.tect.seams[k].far[i]) / 5;
                        if d <= 2 {
                            // Lava poured out under the sea is quenched into
                            // pillows on the floor; on land it runs out as
                            // flows.
                            let rock = if self.height(i) < self.seas[t] { Rock::Seafloor } else { Rock::Basalt };
                            self.lay(i, rock, self.swayed((40 + force / 2) * (3 - d) / 3, Thing::Melt, i, t), t as u8);
                        }
                    }
                    // (A cone every other epoch - and in the last, where a
                    // seam still parting has its vent erupting now: its
                    // lava is laid in this epoch as in every other.)
                    if t % 2 == 0 || t + 1 == EPOCHS {
                        let pick = (0..N)
                            .filter(|&i| {
                                let (x, y) = xy(i);
                                self.tect.seams[k].far[i] <= 5 && x >= 8 && y >= 8 && x < W - 8 && y < H - 8
                            })
                            .min_by_key(|&i| {
                                let (x, y) = xy(i);
                                hash(x, y, salt ^ 0xba5a)
                            });
                        if let Some(c) = pick {
                            let (cx, cy) = xy(c);
                            let peak = self.will.sway(260, Thing::Melt, c as i32, t as i32) as i32;
                            self.cone(cx, cy, 5, peak, Rock::Basalt, t);
                            self.vents.push(Vent { at: (cx, cy), epoch: t as u8, rift: true, kind: VentKind::Rift });
                        }
                    }
                }
                _ => {}
            }
        }
    }

    /// Plumes: one to three columns of hot mantle, rising under the sea floor
    /// away from the plates' seams (now and then under a continent). The
    /// plate slides over each, so the volcano it feeds in an epoch stands
    /// where the plate was over it then: down the plate's drift from where
    /// the plume rises now, a step for each epoch since. Over the sea floor
    /// each feeds a shield volcano, broad and gentle, built of what lava
    /// becomes in the water it pours into: pillows in the deep, shattered
    /// glass and ash (hyaloclastite, kept as tuff) in the last two hundred
    /// metres below the surface where it bursts water to steam, and flows
    /// once it stands above the sea: an island. Carried off the plume, the
    /// crust under a volcano cools and sinks (fast at first, slower as it
    /// ages), and the island goes down while the waves and the rain wear it;
    /// in warm water the reef keeps building at the surface as it sinks. A
    /// plume under a continent pours out flood basalt and leaves a caldera
    /// of ash instead.
    fn plume(&mut self, t: usize) {
        if t == 0 {
            let n = 1 + (hash(3, 7, self.roll ^ 0x9f01) % 3) as usize;
            for k in 0..n {
                let pick = (0..N)
                    .filter(|&i| {
                        let (x, y) = xy(i);
                        let near_seam = self.tect.seams.iter().any(|s| s.far[i] < 60);
                        // (Not on sea floor the plates will push up out of
                        // the sea - its island would stand on raised margin,
                        // not grow from the floor.)
                        let pushed = (0..EPOCHS).map(|t| self.tect.heave[usize::from(t >= TURN)][i].rise.max(0) * self.given.heft / 1000).sum::<i32>();
                        let raised = self.crust(i) == Crust::Ocean && self.floor[i] + pushed >= self.seas.iter().copied().min().unwrap_or(0);
                        x >= 24 && y >= 24 && x < W - 24 && y < H - 24 && !near_seam && !raised && !self.plumes.iter().any(|p| (p.at.0 - x).abs() + (p.at.1 - y).abs() < 50)
                    })
                    .min_by_key(|&i| {
                        let (x, y) = xy(i);
                        // Mostly under the sea floor.
                        let ocean = self.crust(i) == Crust::Ocean;
                        (u32::from(!ocean) * u32::from(hash(k as i32, 1, self.roll ^ 0x9f02) % 4 != 0), hash(x, y, self.roll ^ (0x9f03 + k as u32)))
                    });
                if let Some(i) = pick {
                    let ocean = self.crust(i) == Crust::Ocean;
                    let flux = 500 + (hash(k as i32, 2, self.roll ^ 0x9f04) % 500) as i32;
                    self.plumes.push(Plume { at: xy(i), ocean, flux, track: Vec::new(), chain: Vec::new(), seamount: None, slides: Vec::new(), reefs: Vec::new(), terraces: Vec::new(), lowstands: Vec::new() });
                }
            }
        }
        let age = usize::from(t >= TURN);
        let sea = self.seas[t];
        for k in 0..self.plumes.len() {
            let (px, py) = self.plumes[k].at;
            let plate = usize::from(self.tect.plate[at(px, py)]);
            // Where the plate was over the plume this epoch, on today's map:
            // up the drift of every epoch since.
            let (mut x, mut y) = (px, py);
            for s in t + 1..EPOCHS {
                let d = self.tect.plates[plate].drift[usize::from(s >= TURN)];
                x += d.0;
                y += d.1;
            }
            let _ = age;
            let here = inside(x, y).then_some((x, y));
            self.plumes[k].track.push(here);
            let Some((cx, cy)) = here else { continue };
            let flux = self.swayed(self.plumes[k].flux, Thing::Melt, at(cx, cy), t);
            if self.plumes[k].ocean {
                let r = 7;
                for yy in cy - r..=cy + r {
                    for xx in cx - r..=cx + r {
                        let d2 = (xx - cx).pow(2) + (yy - cy).pow(2);
                        if !inside(xx, yy) || d2 >= r * r {
                            continue;
                        }
                        let i = at(xx, yy);
                        // A shield: thick at the middle, thinning to its feet.
                        let u = r * r - d2;
                        let thick = flux * u / (r * r) * u / (r * r);
                        if thick <= 0 {
                            continue;
                        }
                        let h = self.height(i);
                        let deep = (sea - 200 - h).clamp(0, thick);
                        let shallow = (sea - h - deep).clamp(0, thick - deep);
                        if deep > 0 {
                            self.lay(i, Rock::Seafloor, deep, t as u8);
                        }
                        if shallow > 0 {
                            self.lay(i, Rock::Tuff, shallow, t as u8);
                        }
                        if thick - deep - shallow > 0 {
                            self.lay(i, Rock::Basalt, thick - deep - shallow, t as u8);
                        }
                    }
                }
            } else {
                // Under a continent: flood basalt over a wide round, and a
                // caldera's ash at its middle.
                for yy in cy - 12..=cy + 12 {
                    for xx in cx - 12..=cx + 12 {
                        let d2 = (xx - cx).pow(2) + (yy - cy).pow(2);
                        if inside(xx, yy) && d2 < 144 {
                            self.lay(at(xx, yy), Rock::Basalt, flux / 4 * (144 - d2) / 144, t as u8);
                        }
                    }
                }
                self.caldera(cx, cy, t, t + 1 == EPOCHS);
            }
            let kind = if self.plumes[k].ocean { VentKind::ShieldSummit } else { VentKind::Continental };
            self.vents.push(Vent { at: (cx, cy), epoch: t as u8, rift: false, kind });
            // The crust carried off the plume cools and sinks: an epoch after
            // it was fed, three hundred metres, less each epoch after.
            for (a, step) in self.plumes[k].track.clone().iter().enumerate() {
                let Some((ox, oy)) = *step else { continue };
                let since = t - a;
                if since == 0 {
                    continue;
                }
                let sink = 300 / since as i32;
                for yy in oy - 9..=oy + 9 {
                    for xx in ox - 9..=ox + 9 {
                        let d2 = (xx - ox).pow(2) + (yy - oy).pow(2);
                        if inside(xx, yy) && d2 < 81 {
                            self.floor[at(xx, yy)] -= sink * (81 - d2) / 81;
                        }
                    }
                }
            }
        }
    }

    /// The young end of each sea-floor plume's chain, at the map's own
    /// scale. An epoch is twenty million years: the plate carries a volcano
    /// a thousand kilometres and more off its plume in that time, so the
    /// epoch's track (`plume`) is a row of drowned seamounts, buried in the
    /// sea's mud. What a map of a few hundred kilometres shows of a living
    /// chain is its last few million years: shields some forty-five
    /// kilometres apart down the plate's drift, each a million and a fifth
    /// years older than the one before. The newest stands over the plume,
    /// a shield two and a half kilometres over the sea and still erupting,
    /// a caldera at its top; each older one lower, sunk as its crust cools
    /// and cut down by rain and waves (some six hundred metres for every
    /// million and a fifth years); in warm water a reef keeps building at
    /// the surface round it as it sinks, so the old ones wear a ring of
    /// limestone, and the oldest are an atoll: the reef alone at the sea.
    fn young_islands(&mut self) {
        let t = EPOCHS - 1;
        let sea = self.seas[t];
        // (By the sea's own rule for clear shallows: limestone, but salt in
        // an arid age.)
        let warm_sea = self.skies[EPOCHS - 1] != Sky::Arid;
        // Reef corals build only where the sea's coldest month stays at 18
        // degrees or more (Kleypas et al. 1999: the limit of the world's
        // reefs): the sea level's year-round warmth less half its swing
        // between summer and winter at the coast (the map is too small for
        // its latitude to matter).
        let h = &self.sky.home;
        let coldest_tenths = (h.warmth * 10 - 2731) - h.tilt * 40 / 23;
        // And no reef where the warmest month passes some 34 degrees (the
        // warmest seas reefs live in, Kleypas et al. 1999; the Persian
        // Gulf's survive summers near 35).
        let warmest_tenths = (h.warmth * 10 - 2731) + h.tilt * 40 / 23;
        let reefs_grow = warm_sea && coldest_tenths >= 180 && warmest_tenths <= 340;
        let mut jobs: Vec<(usize, usize, i32, i32)> = Vec::new();
        for k in 0..self.plumes.len() {
            if !self.plumes[k].ocean {
                continue;
            }
            let (px, py) = self.plumes[k].at;
            let plate = usize::from(self.tect.plate[at(px, py)]);
            let d = self.tect.plates[plate].drift[1];
            let len = ((d.0 * d.0 + d.1 * d.1) as f64).sqrt().max(1.0);
            let (ux, uy) = (d.0 as f64 / len, d.1 as f64 / len);
            for n in 0..8 {
                let cx = px + (ux * 45.0 * n as f64).round() as i32;
                let cy = py + (uy * 45.0 * n as f64).round() as i32;
                // The chain rides the plume's own plate, on its ocean floor:
                // where the plate has carried it into a seam (under another
                // plate, or against a continent's margin) it ends.
                if !inside(cx, cy) || usize::from(self.tect.plate[at(cx, cy)]) != plate || self.crust(at(cx, cy)) != Crust::Ocean {
                    break;
                }
                jobs.push((n, k, cx, cy));
            }
        }
        // Oldest first: a younger volcano is built over the valleys and reef
        // of an older one, never cut by them.
        jobs.sort_by_key(|j| std::cmp::Reverse(j.0));
        for (n, k, cx, cy) in jobs {
            let age = n as i32 * 12; // tenths of a million years
            let c = at(cx, cy);
            // A shield rises from the deep floor round it and drapes over
            // whatever stands there (an older island's flank among it): its
            // foot is that floor - the lower quarter of the ground in a ring
            // 20 to 40 cells out - not the ground under its own middle,
            // which on an older island's flank would stand it on a mesa.
            let foot = {
                let mut ring: Vec<i32> = Vec::new();
                for yy in cy - 40..=cy + 40 {
                    for xx in cx - 40..=cx + 40 {
                        let d2 = (xx - cx).pow(2) + (yy - cy).pow(2);
                        if inside(xx, yy) && (400..=1600).contains(&d2) {
                            ring.push(self.height(at(xx, yy)));
                        }
                    }
                }
                ring.sort_unstable();
                if ring.is_empty() { self.height(c) } else { ring[ring.len() / 4].min(self.height(c)) }
            };
            // How far it has sunk since it was built to 2500 m: its weight
            // bends the plate under it - 2.4 mm a year at Hawaii Island
            // (Campbell 1986, from drowned terraces; USGS: 2-3 mm along its
            // coast), 1.9 at Lanai some 1.3 My on - slowing as the plate
            // carries it off the hotspot onto the flexural arch (Oahu's
            // shores are raised), then only the old plate's cooling, some
            // 0.02 mm a year. Scaled by the volcano's own weight against
            // Hawaii's (relief over the floor, ~9.5 km; my scaling, as the
            // lava/glass line's): its first My at s0, falling to nothing
            // by 3 My, then the cooling.
            let s0 = 2.4 * f64::from((sea + 2500 - foot).max(0)) / 9500.0; // mm a year
            // Built by its plume's supply: the more lava, the bigger the
            // shield, and at one shape (height a twentieth of the width) its
            // height goes as the cube root of its volume - so as the cube
            // root of the plume's flux, the middle flux (750 m an epoch)
            // building the 2500 m over the sea this chapter always built.
            // (Hawaii's summits run 1.2-4.2 km.)
            let built = foot + ((sea + 2500 - foot).max(0) as f64 * (f64::from(self.plumes[k].flux) / 750.0).cbrt()) as i32 - sea;
            let summit = built - sunk_m(f64::from(age) / 10.0, s0) as i32; // over today's sea
            let relief = sea + summit - foot;
            self.plumes[k].chain.push(((cx, cy), age, summit));
            // (The ground each cell stood at before this volcano: a slide
            // takes the volcano, not the floor under it.)
            let mut under: std::collections::HashMap<usize, i32> = std::collections::HashMap::new();
            if relief <= 0 {
                continue;
            }
            // A shield: "about one twentieth" as high as it is wide
            // (Wikipedia, Shield volcano), so its radius ten times its
            // relief, a mean slope of atan(1/10) = 5.7 degrees (Mauna Loa's
            // ~5.8); drawn out
            // along two or three rift zones from the summit (where its
            // flanks split and the lava wells out, ridges that reach the
            // sea as capes), its shore lobed by the flows.
            let r = (relief * 10 / 1000).clamp(6, 40);
            let salt = self.roll ^ (k as u32 * 977 + n as u32 * 131);
            let rifts = 2 + (hash(cx, cy, salt) % 2) as usize;
            let rift_at: Vec<f64> = (0..rifts).map(|q| (hash(q as i32, cy, salt ^ 0x51) % 6283) as f64 / 1000.0).collect();
            let reach = r * 9 / 5;
            for yy in cy - reach..=cy + reach {
                for xx in cx - reach..=cx + reach {
                    if !inside(xx, yy) {
                        continue;
                    }
                    let (dx, dy) = ((xx - cx) as f64, (yy - cy) as f64);
                    let dist = (dx * dx + dy * dy).sqrt();
                    let lobes = (fbm(xx * 3, yy * 3, salt ^ 0x52) - 128) as f64 / 128.0 * 0.18;
                    let span = r as f64 * (1.0 + lobes);
                    // A rift zone: a ridge along the line of its fissures,
                    // its crest falling from the summit out to half as far
                    // again as the flanks reach, round across, and wider the
                    // farther down it (each flow spills sideways from the
                    // fissures and spreads as it runs down: Kilauea's east
                    // rift meets the sea as a broad cape, Kumukahi).
                    let mut ridge = 0.0f64;
                    for a in &rift_at {
                        let along = dx * a.cos() + dy * a.sin();
                        let across = (-dx * a.sin() + dy * a.cos()).abs();
                        let w = r as f64 * (0.2 + 0.4 * (along / span).clamp(0.0, 1.5));
                        if along > 0.0 && across < w {
                            ridge = ridge.max((1.0 - along / (span * 1.5)).max(0.0) * (1.0 - (across / w).powi(2)));
                        }
                    }
                    let u = (1.0 - dist / span).max(0.0).max(ridge);
                    if u <= 0.0 {
                        continue;
                    }
                    let i = at(xx, yy);
                    let want = foot + (relief as f64 * shield_profile(u)) as i32;
                    let h = self.height(i);
                    let thick = want - h;
                    if thick <= 0 {
                        continue;
                    }
                    self.born[i] = if self.born[i] < 0 { age as i16 } else { self.born[i].min(age as i16) };
                    under.entry(i).or_insert(h);
                    // A shield sinks as it grows (its weight bends the plate),
                    // carrying lava that cooled in the air down under the
                    // sea: Mauna Kea's change from lava flows to the glass of
                    // the shallows lies 1079 m under today's sea (the Hawaii
                    // Scientific Drilling Project), its relief over the floor
                    // some 9.5 km: so the line lies down a ninth of the
                    // volcano's relief (my scaling of that one hole).
                    let line = sea - relief / 9;
                    let deep = (line - 200 - h).clamp(0, thick);
                    let shallow = (line - h - deep).clamp(0, thick - deep);
                    if deep > 0 {
                        self.lay(i, Rock::Seafloor, deep, t as u8);
                    }
                    if shallow > 0 {
                        self.lay(i, Rock::Tuff, shallow, t as u8);
                    }
                    if thick - deep - shallow > 0 {
                        self.lay(i, Rock::Basalt, thick - deep - shallow, t as u8);
                    }
                }
            }
            // Rain on an island that has stood a while cuts valleys down
            // its flanks, radial, deepest halfway down, deeper the older
            // it is (some three hundred metres in a million years on a
            // wet windward side), until the old ones are ridges and
            // amphitheatre heads round a worn-down summit.
            // A giant flank collapse. An island's seaward flank, unbuttressed
            // and loaded, slides into the sea: some seventy such slides lie
            // round the Hawaiian chain (Moore et al. 1989), about one to a
            // volcano's first million years or so; their headwalls are the
            // great cliffs (Molokai's north shore, the Nuuanu pali), their
            // debris hummocky fields far out on the sea floor (Nuuanu's runs
            // 230 km). So by an island's age a, a slide with chance
            // 1 - e^(-a / 1 My): a sector some 70 degrees wide falls away
            // from a headwall high on the island down to the old floor; what
            // moved is
            // laid as breccia in blocks on the floor beyond, out to four
            // times the island's reach (all of it: no rock made or lost).
            if n >= 1 && f64::from(hash(cx, cy, salt ^ 0x5d) % 10_000) / 10_000.0 < 1.0 - (-(age as f64) / 10.0).exp() {
                let half = 35f64.to_radians();
                // The headwall stands near the island's summit ridge (the
                // Nuuanu pali is the Koolau's summit ridge): a quarter of the
                // way from the summit to its own shore (where its profile
                // meets the sea), past the caldera.
                let shore = r as f64 * (1.0 - shield_u((f64::from(sea - foot) / f64::from(relief)).max(0.0)));
                let head = (shore * 0.25).max(1.0);
                let edge = reach as f64 * 1.1;
                let far = reach * 4;
                // The flank that goes is the one facing open deep water (no
                // land to buttress it, room for its debris): of sixteen ways,
                // the one with the most deep floor ahead.
                let room = |g: &Self, dir: f64| {
                    let mut n = 0;
                    for d in (edge as i32)..=far {
                        for s in -3..=3 {
                            let a = dir + f64::from(s) * half / 3.0;
                            let (x, y) = (cx + (a.cos() * f64::from(d)).round() as i32, cy + (a.sin() * f64::from(d)).round() as i32);
                            // (Past the map's edge: open sea, as far as it knows.)
                            if !inside(x, y) || g.height(at(x, y)) <= sea - 200 {
                                n += 1;
                            }
                        }
                    }
                    n
                };
                let turn = f64::from(hash(cy, cx, salt ^ 0x5e) % 16);
                let dir = (0..16).map(|q| ((f64::from(q) + turn) * std::f64::consts::PI / 8.0).rem_euclid(2.0 * std::f64::consts::PI)).max_by_key(|&a| room(self, a)).unwrap_or(0.0);
                let mut moved = 0i64;
                for yy in cy - far..=cy + far {
                    for xx in cx - far..=cx + far {
                        if !inside(xx, yy) {
                            continue;
                        }
                        let (dx, dy) = ((xx - cx) as f64, (yy - cy) as f64);
                        let dist = (dx * dx + dy * dy).sqrt();
                        if dist < head || dist > edge {
                            continue;
                        }
                        let off = (dy.atan2(dx) - dir).rem_euclid(2.0 * std::f64::consts::PI);
                        let off = off.min(2.0 * std::f64::consts::PI - off);
                        if off > half {
                            continue;
                        }
                        let i = at(xx, yy);
                        // (Only what this island built goes: a slide is its
                        // own flank's.)
                        if self.born[i] != age as i16 {
                            continue;
                        }
                        // The slip face: down from the headwall at the sea's
                        // level as steep as the faults that bound it (some 45
                        // degrees, a kilometre a cell), then along the old sea
                        // floor the volcano was built on (its slides ride the
                        // floor's muds): all the island's own flank seaward of
                        // it goes.
                        let slip = (f64::from(sea) - (dist - head) * 1000.0).max(f64::from(foot));
                        let cut = self.height(i) - (slip as i32).max(under.get(&i).copied().unwrap_or(i32::MAX));
                        if cut > 0 {
                            self.strip(i, cut);
                            moved += i64::from(cut);
                        }
                    }
                }
                // The debris: over the floor beyond, thinning outward, in
                // blocks (the hummocks), all of what moved.
                let mut weight = Vec::new();
                let mut sum = 0.0f64;
                // (Past the map's edge it runs on out of the map, its share
                // gone with it, as the rivers' water goes.)
                let mut off_map = 0.0f64;
                for yy in cy - far..=cy + far {
                    for xx in cx - far..=cx + far {
                        let (dx, dy) = ((xx - cx) as f64, (yy - cy) as f64);
                        let dist = (dx * dx + dy * dy).sqrt();
                        if dist <= edge || dist > far as f64 {
                            continue;
                        }
                        let off = (dy.atan2(dx) - dir).rem_euclid(2.0 * std::f64::consts::PI);
                        let off = off.min(2.0 * std::f64::consts::PI - off);
                        if off > half * 1.2 {
                            continue;
                        }
                        let fall = 1.0 - (dist - edge) / (far as f64 - edge);
                        if !inside(xx, yy) {
                            off_map += fall;
                            sum += fall;
                            continue;
                        }
                        if self.height(at(xx, yy)) > sea - 200 {
                            continue;
                        }
                        let w = fall * (0.3 + f64::from(fbm(xx * 5, yy * 5, salt ^ 0x5f)) / 255.0 * 1.4);
                        if w > 0.0 {
                            weight.push((at(xx, yy), w));
                            sum += w;
                        }
                    }
                }
                let on_map = if sum > 0.0 { ((moved as f64) * (1.0 - off_map / sum)) as i64 } else { 0 };
                let mut left = on_map;
                let count = weight.len();
                let wsum: f64 = weight.iter().map(|w| w.1).sum();
                for (q, (i, w)) in weight.into_iter().enumerate() {
                    let m = if q + 1 == count { left } else { ((on_map as f64) * w / wsum) as i64 }.min(left);
                    if m > 0 {
                        self.lay(i, Rock::Breccia, m as i32, t as u8);
                        left -= m;
                    }
                }
                if moved > 0 {
                    self.plumes[k].slides.push(((cx, cy), (dir * 1000.0) as i32, moved, on_map - left));
                }
            }
            if n >= 1 {
                let valleys = 6 + 2 * n;
                let deepest = 300 * age / 10;
                for v in 0..valleys {
                    let a = (hash(v as i32, n as i32, salt ^ 0x53) % 6283) as f64 / 1000.0;
                    let (vx, vy) = (a.cos(), a.sin());
                    for yy in cy - reach..=cy + reach {
                        for xx in cx - reach..=cx + reach {
                            if !inside(xx, yy) {
                                continue;
                            }
                            let (dx, dy) = ((xx - cx) as f64, (yy - cy) as f64);
                            let along = dx * vx + dy * vy;
                            if along <= 0.0 {
                                continue;
                            }
                            let across = (dx * vy - dy * vx).abs();
                            let f = along / reach as f64;
                            if f > 1.0 {
                                continue;
                            }
                            let width = 1.0 + 2.5 * f;
                            if across > width {
                                continue;
                            }
                            let i = at(xx, yy);
                            if self.height(i) <= sea {
                                continue;
                            }
                            let cut = (deepest as f64 * (1.0 - across / width) * (4.0 * f * (1.0 - f)).max(0.0)) as i32;
                            let cut = cut.min(self.height(i) - sea - 2).max(0);
                            if cut > 0 {
                                self.strip(i, cut);
                            }
                        }
                    }
                }
            }
            if n == 0 {
                // The living summit: a caldera sunk where the magma
                // drained, its floor fresh lava.
                for yy in cy - 2..=cy + 2 {
                    for xx in cx - 2..=cx + 2 {
                        if inside(xx, yy) && (xx - cx).pow(2) + (yy - cy).pow(2) <= 5 {
                            self.strip(at(xx, yy), 150);
                            self.lay(at(xx, yy), Rock::Basalt, 20, t as u8);
                        }
                    }
                }
                self.vents.push(Vent { at: (cx, cy), epoch: t as u8, rift: false, kind: VentKind::ShieldSummit });
                // Its own ice-age reef. A volcano erupting now is not new:
                // Kilauea's first lavas reached the ocean floor 210-280 ka and
                // its oldest lavas above the sea (the Hilina Basalt) are
                // 50-70 ka (USGS). So from some 60 ka it had a shore, and a
                // cold spell since put a reef at a shore 130 m down, drowned
                // when the ice melted and sunk since at its s0: a terrace at
                // 130 m and s0 x the spell's age. (Hawaii's own: the -150 m
                // reef, drowned 14.7-14.2 ka, Webster et al. 2004.)
                if reefs_grow {
                    let mut lows = Vec::new();
                    for &ka in GLACIAL_KA.iter().filter(|&&ka| ka <= 60) {
                        let deep = 130 + (s0 * f64::from(ka)) as i32;
                        let mut cells = 0;
                        for yy in cy - reach..=cy + reach {
                            for xx in cx - reach..=cx + reach {
                                if !inside(xx, yy) {
                                    continue;
                                }
                                let i = at(xx, yy);
                                if self.born[i] != 0 {
                                    continue;
                                }
                                let h = self.height(i);
                                if h <= sea - deep && h > sea - deep - 40 {
                                    self.lay(i, Rock::Limestone, 20, t as u8);
                                    cells += 1;
                                }
                            }
                        }
                        lows.push((deep, cells));
                    }
                    self.plumes[k].lowstands.push(((cx, cy), lows));
                }
                // And down each rift zone, low on the flank near the
                // sea, a vent of its own: where the shield splits, the
                // magma runs out along the crack and breaks out there
                // (its lava reaches the sea, and boils it).
                for a in &rift_at {
                    // (Most of a shield is under the sea: its shore lies some
                    // three fifths of the way down. The vent breaks out a
                    // little above it.)
                    let far = r as f64 * 1.5 * 0.38;
                    let (vx, vy) = (cx + (a.cos() * far).round() as i32, cy + (a.sin() * far).round() as i32);
                    if inside(vx, vy) && self.height(at(vx, vy)) > sea + 30 {
                        self.vents.push(Vent { at: (vx, vy), epoch: t as u8, rift: false, kind: VentKind::ShieldRift });
                    }
                }
            } else if reefs_grow {
                // Darwin's reefs: a reef keeps up with its island while it
                // builds up faster than the island sinks; where it can't, it
                // drowns and lies on as a terrace offshore, and a living reef
                // takes hold again at the shore once the sinking slows below
                // its growth (Grigg 1982: the Darwin Point at 29 N in the
                // Hawaiian chain, past which reefs drown into guyots).
                // Reef growth: Holocene framework some 3-6 mm a year, little
                // changed by latitude (Montaggioni 2005) - taken as 4 where
                // the coldest month is at reefs' optimum and over, "26-27 C"
                // ("The optimum temperature for most coral reefs is 26-27 C,
                // and few reefs exist in waters below 18 C": Wikipedia "Coral
                // reef"), falling to nothing at 18 C (Kleypas: reefs' limit).
                // The straight line between is MINE, no measured curve found.
                // (Before: full growth from 21 C - mine.)
                let grow = 4.0 * ((coldest_tenths - 180) as f64 / 80.0).clamp(0.0, 1.0); // mm a year
                let a_my = f64::from(age) / 10.0;
                let total = sunk_m(a_my, s0);
                // When the sinking first fell to the reef's growth (My).
                let caught = reef_caught(grow, s0);
                let living = caught.filter(|&tc| tc <= a_my);
                // The living reef's ring: where the shore stood when it caught
                // up, sunk since by total - sunk then.
                let ring_at = living.map(|tc| (total - sunk_m(tc, s0)) as i32);
                let mut ring = 0;
                let mut fringe = 0;
                let mut terrace = 0;
                for yy in cy - reach..=cy + reach {
                    for xx in cx - reach..=cx + reach {
                        if !inside(xx, yy) {
                            continue;
                        }
                        let i = at(xx, yy);
                        if self.born[i] != age as i16 {
                            continue;
                        }
                        let h = self.height(i);
                        let was_shore = ring_at.is_some_and(|d| h <= sea - d && h > sea - d - 40);
                        let is_shore = living.is_some() && h < sea && h > sea - 40;
                        // The drowned first reef: at the young shore, sunk by
                        // all of it, a cap of some 20 m that did not keep up.
                        let drowned = living != Some(0.0) && h <= sea - total as i32 && h > sea - total as i32 - 40;
                        if was_shore || is_shore {
                            self.lay(i, Rock::Limestone, sea - h, t as u8);
                            if was_shore { ring += 1 } else { fringe += 1 }
                        } else if drowned {
                            self.lay(i, Rock::Limestone, 20, t as u8);
                            terrace += 1;
                        }
                    }
                }
                let top = (cy - reach..=cy + reach)
                    .flat_map(|yy| (cx - reach..=cx + reach).map(move |xx| (xx, yy)))
                    .filter(|&(xx, yy)| inside(xx, yy) && self.born[at(xx, yy)] == age as i16)
                    .map(|(xx, yy)| self.height(at(xx, yy)))
                    .max()
                    .unwrap_or(sea);
                // The ice ages' reefs. In each cold spell the sea stood some
                // 130 m lower (the last one's low: -125 to -134 m, Lambeck et
                // al. 2014) and a reef grew at that low shore; when the ice
                // melted the sea rose some 12 mm a year on the average (40
                // at its fastest, the meltwater pulse 1A), three times what
                // a reef builds, and once the water over its crest passed
                // some 30-40 m the reef drowned - as Hawaii's -150 m reef
                // did 14.7-14.2 ka (Webster et al. 2004) - and it has sunk
                // with its island since: a terrace at 130 m and the sinking
                // since that spell. (The spells are the ice ages' own three,
                // GLACIAL_KA: 260, 147, 20 ka.)
                let mut lows = Vec::new();
                for spell in 0..GLACIALS {
                    let ago = f64::from(GLACIAL_KA[spell]) / 1000.0;
                    if ago > a_my {
                        continue;
                    }
                    let deep = 130 + (total - sunk_m(a_my - ago, s0)) as i32;
                    let mut cells = 0;
                    for yy in cy - reach..=cy + reach {
                        for xx in cx - reach..=cx + reach {
                            if !inside(xx, yy) {
                                continue;
                            }
                            let i = at(xx, yy);
                            if self.born[i] != age as i16 {
                                continue;
                            }
                            let h = self.height(i);
                            if h <= sea - deep && h > sea - deep - 40 {
                                self.lay(i, Rock::Limestone, 20, t as u8);
                                cells += 1;
                            }
                        }
                    }
                    lows.push((deep, cells));
                }
                self.plumes[k].lowstands.push(((cx, cy), lows));
                let kind = if living.is_none() {
                    "drowned: a terrace only"
                } else if ring == 0 || ring_at == Some(0) {
                    "fringing"
                } else if top > sea {
                    "barrier"
                } else {
                    "atoll"
                };
                self.plumes[k].reefs.push(((cx, cy), kind, ring, fringe));
                self.plumes[k].terraces.push(((cx, cy), terrace, total as i32));
            } else if n >= 1 {
                self.plumes[k].reefs.push(((cx, cy), if !warm_sea { "none: an arid age" } else if warmest_tenths > 340 { "none: the sea too hot" } else { "none: the sea too cold" }, 0, 0));
            }
        }
        for p in &mut self.plumes {
            p.chain.sort_by_key(|c| c.1);
        }
        // (After every island is built, so none is laid over it.)
        for k in 0..self.plumes.len() {
            if !self.plumes[k].ocean || self.plumes[k].chain.is_empty() {
                continue;
            }
            let (px, py) = self.plumes[k].at;
            let plate = usize::from(self.tect.plate[at(px, py)]);
            let d = self.tect.plates[plate].drift[1];
            let len = ((d.0 * d.0 + d.1 * d.1) as f64).sqrt().max(1.0);
            let (ux, uy) = (d.0 as f64 / len, d.1 as f64 / len);
            // Ahead of the youngest, where the plate is carrying fresh floor
            // over the plume's leading edge, the next volcano is growing on
            // the sea floor: a seamount, its summit still about a kilometre
            // down, all pillows, erupting (Hawaii's Kamaehuakanaloa, Loihi,
            // some 35 km off Kilauea, its top 975 m under the sea).
            // (Where the island's own flank already stands that high it
            // grows a little farther on, up to 40 km: the first floor at
            // least 100 m under its summit - a judgment.)
            let top = sea - 975;
            let site = (35..=40).map(|r| (px - (ux * f64::from(r)).round() as i32, py - (uy * f64::from(r)).round() as i32)).find(|&(sx, sy)| {
                inside(sx, sy) && usize::from(self.tect.plate[at(sx, sy)]) == plate && self.crust(at(sx, sy)) == Crust::Ocean && top - self.height(at(sx, sy)) >= 100
            });
            let Some((sx, sy)) = site else { continue };
            let foot = self.height(at(sx, sy));
            let relief = top - foot;
            let r = (relief * 10 / 1000).clamp(4, 30);
            for yy in sy - r..=sy + r {
                for xx in sx - r..=sx + r {
                    if !inside(xx, yy) {
                        continue;
                    }
                    let dist = (((xx - sx).pow(2) + (yy - sy).pow(2)) as f64).sqrt();
                    let lobes = (fbm(xx * 3, yy * 3, self.roll ^ 0x5e4) - 128) as f64 / 128.0 * 0.15;
                    let span = r as f64 * (1.0 + lobes);
                    if dist >= span {
                        continue;
                    }
                    let i = at(xx, yy);
                    let want = foot + (relief as f64 * (1.0 - dist / span).powf(1.6)) as i32;
                    let thick = want - self.height(i);
                    if thick > 0 {
                        self.lay(i, Rock::Seafloor, thick, t as u8);
                    }
                }
            }
            self.vents.push(Vent { at: (sx, sy), epoch: t as u8, rift: false, kind: VentKind::Seamount });
            self.plumes[k].seamount = Some((sx, sy));
        }
    }

    // (sunk_m is a free function below the impl.)
    /// A volcano's cone. Where it builds up through water the melt meets
    /// the water and bursts it to steam, and what piles up is shattered
    /// glass and ash (tuff), not flows, until the cone stands clear of the
    /// water; above, it is the rock the vent pours.
    fn cone(&mut self, cx: i32, cy: i32, r: i32, peak: i32, rock: Rock, t: usize) {
        let sea = self.seas[t];
        for y in cy - r..=cy + r {
            for x in cx - r..=cx + r {
                let d2 = (x - cx).pow(2) + (y - cy).pow(2);
                if inside(x, y) && d2 < r * r {
                    let i = at(x, y);
                    let thick = peak * (r * r - d2) / (r * r);
                    let wet = (sea - self.height(i)).clamp(0, thick);
                    if rock == Rock::Basalt && wet > 0 {
                        self.lay(i, Rock::Tuff, wet, t as u8);
                        self.lay(i, rock, thick - wet, t as u8);
                    } else {
                        self.lay(i, rock, thick, t as u8);
                    }
                }
            }
        }
    }

    /// A plume's caldera under a continent: the great eruption empties the
    /// magma under it and its roof falls in ("ground subsidence after
    /// especially large volcanic eruptions that partially empty the
    /// underlying magma reservoir causing its roof to collapse", NPS,
    /// Resurgent calderas). By the volume out over the floor fallen: the
    /// Yellowstone caldera, 85 x 45 km after some 1,000 km3 of the Lava Creek
    /// Tuff (NPS; USGS), sank 1,000 / (pi/4 x 85 x 45) = 0.33 km. Here each
    /// is the size of its smallest, Henry's Fork, 16 km across (NPS; the
    /// map is too small for the 85 km one - a judgment), sunk 333 m inside
    /// its ring fault, and what came out lies round it as a sheet of ash
    /// (ignimbrite, kept as tuff) out to 20 km, thinning outward: the same
    /// volume.
    /// (An older one - the plume drifts little on this map, so its
    /// calderas fall one on another, epoch on epoch - is filled with its own
    /// ash, the intracaldera tuff that fills such calderas: the ground level
    /// again over it, tuff to the depth it fell. Only the one erupting now
    /// stands open, its ash out round it.)
    fn caldera(&mut self, cx: i32, cy: i32, t: usize, now: bool) {
        const RIM: i32 = 8;
        const OUT: i32 = 20;
        const SINK: i32 = 333;
        let mut fallen = 0i64;
        for y in cy - RIM..=cy + RIM {
            for x in cx - RIM..=cx + RIM {
                if inside(x, y) && (x - cx).pow(2) + (y - cy).pow(2) <= RIM * RIM {
                    let i = at(x, y);
                    self.floor[i] -= SINK;
                    if now {
                        fallen += i64::from(SINK);
                    } else {
                        self.lay(i, Rock::Tuff, SINK, t as u8);
                    }
                }
            }
        }
        if !now {
            return;
        }
        // The sheet: thickness falling straight from the rim to nothing at
        // OUT, scaled to hold what fell.
        let mut weight = 0i64;
        let ring = |x: i32, y: i32| -> i64 {
            let d = f64::from((x - cx).pow(2) + (y - cy).pow(2)).sqrt();
            if d <= f64::from(RIM) || d >= f64::from(OUT) { 0 } else { ((f64::from(OUT) - d) * 100.0) as i64 }
        };
        for y in cy - OUT..=cy + OUT {
            for x in cx - OUT..=cx + OUT {
                if inside(x, y) {
                    weight += ring(x, y);
                }
            }
        }
        if weight == 0 {
            return;
        }
        for y in cy - OUT..=cy + OUT {
            for x in cx - OUT..=cx + OUT {
                if inside(x, y) {
                    let w = ring(x, y);
                    if w > 0 {
                        self.lay(at(x, y), Rock::Tuff, (fallen * w / weight) as i32, t as u8);
                    }
                }
            }
        }
    }

    /// An arc's volcano: a stratovolcano of ash and lava in layers, steep at
    /// the top and spreading at its foot - concave, the "hyperbolic sine"
    /// profile of Mayon (Wikipedia, Mayon; UNESCO: "unusually concave").
    /// Fitted to Mayon's surveyed gradients (JICA report: 1/2.5 from the
    /// summit to 500 m, then 1/7.8 and 1/19.9 to the foot; 2463 m high on a
    /// base of some 10 km radius, PHIVOLCS): h = H (1 - r/R)^2.4, R = 4.06 H
    /// (eighty per cent of the height in the inner half of the radius).
    /// (All of it laid as tuff, the ash and broken lava of its layers.)
    fn strato(&mut self, cx: i32, cy: i32, peak: i32, t: usize) {
        let reach = peak as f64 * 4.06 / 1000.0;
        let r = reach.ceil() as i32;
        for y in cy - r..=cy + r {
            for x in cx - r..=cx + r {
                if !inside(x, y) {
                    continue;
                }
                let u = (f64::from((x - cx).pow(2) + (y - cy).pow(2))).sqrt() / reach.max(0.5);
                if u >= 1.0 {
                    continue;
                }
                let i = at(x, y);
                self.lay(i, Rock::Tuff, (f64::from(peak) * (1.0 - u).powf(2.4)) as i32, t as u8);
            }
        }
    }

    /// The arc volcanoes erupting now, whole: built after the history (an
    /// arc volcano lives some hundreds of thousands of years; the epoch's
    /// twenty million would wear it away), each a Mayon (2463 m, the will
    /// swaying it a thirtieth - a judgment: one measured volcano for all).
    fn live_arcs(&mut self) {
        let live: Vec<(i32, i32)> = self.vents.iter().filter(|v| v.kind == VentKind::Arc && usize::from(v.epoch) + 1 == EPOCHS).map(|v| v.at).collect();
        for (cx, cy) in live {
            let peak = self.will.sway(2463, Thing::Melt, at(cx, cy) as i32, 0x5a70) as i32;
            self.strato(cx, cy, peak, EPOCHS - 1);
        }
    }

    fn intrude(&mut self, c: usize, t: usize, arc: bool) {
        let (cx, cy) = xy(c);
        let reach = 5 + (hash(cx, cy, self.roll ^ 0x9124) % 4) as i32;
        // (How deep a body of granite stops rising, and how high its ash
        // is piled, are the will's to sway.)
        let deep = self.will.sway(if arc { 1200 } else { 2200 }, Thing::Melt, c as i32, t as i32 + 200) as i32;
        let top = self.height(c) - deep - (self.floor[c] + self.stripped[c]);
        // A lens: domed above, bowled below, three kilometres through.
        for y in cy - reach..=cy + reach {
            for x in cx - reach..=cx + reach {
                let d2 = (x - cx).pow(2) + (y - cy).pow(2);
                if inside(x, y) && d2 <= reach * reach {
                    let i = at(x, y);
                    let roof = top - 500 * d2 / (reach * reach);
                    let keel = top - 3000 + 2400 * d2 / (reach * reach);
                    self.keel[i] = if self.roof[i] == NO_ROOF { keel } else { self.keel[i].min(keel) };
                    self.roof[i] = self.roof[i].max(roof);
                }
            }
        }
        if arc {
            let peak = self.will.sway(420, Thing::Melt, c as i32, t as i32 + 300) as i32;
            self.strato(cx, cy, peak, t);
            self.vents.push(Vent { at: (cx, cy), epoch: t as u8, rift: false, kind: VentKind::Arc });
        }
        self.plutons.push(Pluton { at: (cx, cy), reach, epoch: t as u8, arc });
    }

    /// Falls from the sky, and the pipes blown up through the shields.
    fn strikes(&mut self, t: usize, falls: &[Crater]) {
        for f in falls.iter().filter(|f| usize::from(f.epoch) == t) {
            let (cx, cy) = f.at;
            let r = f.reach;
            let dug = self.will.sway(420, Thing::Fall, cx, cy) as i32;
            for y in cy - r - 2..=cy + r + 2 {
                for x in cx - r - 2..=cx + r + 2 {
                    if !inside(x, y) {
                        continue;
                    }
                    let d2 = (x - cx).pow(2) + (y - cy).pow(2);
                    let i = at(x, y);
                    if d2 <= r * r {
                        self.strip(i, dug * (r * r - d2) / (r * r));
                        self.lay(i, Rock::Breccia, 50, t as u8);
                    } else if d2 <= (r + 2) * (r + 2) {
                        self.lay(i, Rock::Breccia, 110, t as u8);
                    }
                }
            }
            self.craters.push(*f);
        }
        if t == minerals::pipes_epoch(self.roll) {
            self.pipes = minerals::pipes(self);
            for (x, y) in self.pipes.clone() {
                self.lay(at(x, y), Rock::Breccia, 20, t as u8);
            }
        }
    }

    /// One epoch's weather: rain, the rivers' way down, what they cut and
    /// lay, and what grows in the water. With `work` off it only reads the
    /// land (today's rivers), changing nothing.
    /// Where the water table stands in this ground, and the levels it
    /// opens in rock that dissolves (`Hollow`). In karst the water runs
    /// through the rock to the spring at the river it feeds, so the table
    /// lies near flat at that river's level (Palmer 1991): each cell's
    /// table is the level of the first water or river down its way - a
    /// river here being a catchment of 25 km2 or more (a judgment: a
    /// stream that runs the year round). Where that level falls within a
    /// bed that dissolves, under at least ten metres of roof, the water
    /// stood there its dwell: `kyr` thousand years over the ten-metre
    /// bands the table crossed in that time.
    fn hollow(&mut self, height: &[i32], d: &surface::Drain, sea: i32, kyr: u32, record: bool) {
        const RIVER_KM2: u32 = 25;
        let mut area = vec![1u32; N];
        for &i in d.order.iter().rev() {
            let r = d.down[i as usize];
            if r != NONE {
                area[r as usize] += area[i as usize];
            }
        }
        let wet = |i: usize| height[i] <= sea || d.level[i] > height[i];
        let mut base = vec![sea; N];
        for &i in &d.order {
            let i = i as usize;
            let r = d.down[i];
            base[i] = if wet(i) || area[i] >= RIVER_KM2 {
                d.level[i]
            } else if r == NONE {
                sea.min(height[i])
            } else {
                base[r as usize]
            };
        }
        for i in 0..N {
            // How long the table stood in each ten metres of the rock: it
            // sweeps through the rock as the rivers cut down and the ground
            // rises or sinks, so a level holds it the stage's span over the
            // ten-metre bands it crossed since the last stage (all of it if
            // it moved less).
            let rel = base[i] - self.floor[i];
            let was = std::mem::replace(&mut self.table_was[i], rel);
            let dwell = if was == i32::MIN { kyr } else { (i64::from(kyr) * 10 / i64::from((rel - was).abs().max(10))) as u32 };
            if !record || wet(i) || height[i] - base[i] < 10 {
                continue;
            }
            let kyr = dwell;
            let b = base[i];
            let mut bottom = self.floor[i];
            for (k, u) in self.cols[i].iter().enumerate() {
                if b >= bottom && b < bottom + u.thick {
                    if matches!(u.rock, Rock::Limestone | Rock::Chalk | Rock::Marble | Rock::Salt) && k < 256 {
                        let up = (b - bottom).clamp(0, i32::from(u16::MAX)) as u16;
                        match self.hollows[i].iter_mut().find(|h| usize::from(h.bed) == k && (i32::from(h.up) - i32::from(up)).abs() <= 10) {
                            Some(h) => h.kyr += kyr,
                            None => self.hollows[i].push(Hollow { bed: k as u8, up, kyr }),
                        }
                    }
                    break;
                }
                bottom += u.thick;
            }
        }
    }

    fn weather(&mut self, t: usize, sea: i32, sky: Sky, work: bool) {
        let height: Vec<i32> = (0..N).map(|i| self.height(i)).collect();
        let mut rain = surface::rain(&height, sea, sky, self.wind, self.roll ^ t as u32);
        for (i, r) in rain.iter_mut().enumerate() {
            *r = self.swayed(i32::from(*r), Thing::Rain, i, t).clamp(1, 255) as u8;
        }
        let drain = surface::drain(&height, sea, self.roll ^ t as u32);
        let water = surface::waters(&height, &drain, sea, &rain);
        let flow = surface::flow(&drain, &water, &rain);
        // The table, every epoch; the caves of the last epochs, the swell's
        // (older ones taken as filled, fallen in or buried: a judgment -
        // most caves are less than a few million years old, Palmer 1991).
        if work {
            self.hollow(&height, &drain, sea, 20_000, t + SWELL >= EPOCHS);
        } else if t == EPOCHS {
            // Today's table, where it has stood since the last cold spell.
            self.hollow(&height, &drain, sea, GLACIAL_KA[GLACIALS - 1] as u32, true);
        }
        if work {
            let laid = self.wear(t, &drain, &water, &flow, sea);
            self.grow(t, &drain, &water, &flow, &rain, &laid, sea, sky);
        }
        self.sea = sea;
        self.rain = rain;
        self.level = drain.level;
        self.down = drain.down;
        self.order = drain.order;
        self.flow = flow;
        self.water = water;
    }

    /// How deep the waves work each sea cell's bed, metres: (the outer
    /// limit of the shoal zone, the depth the waves still move sand; the
    /// depth below which they stir it at all, the wave base). Waves from the
    /// world's own wind (`ecology::Air`, on the sea as on open ground) over
    /// its fetch, the sea upwind of the cell; a sea open at the map's edge
    /// runs on past it, so its waves are full grown. Shore Protection
    /// Manual 1984 (via Deo, IIT Bombay): U_A = 0.71 U10^1.23,
    /// gHs/U_A^2 = 0.283 tanh(0.0125 (gF/U_A^2)^0.42),
    /// gTs/U_A = 7.54 tanh(0.077 (gF/U_A^2)^0.25); the outer limit
    /// (Hallermeier 1981, via Birkemeier 1985): Hs Ts sqrt(g / (5000 D50)),
    /// D50 0.2 mm (fine sand - a judgment: the shelf's sand); the wave
    /// base, half the wavelength g Ts^2 / 4 pi. (The waves of the world's
    /// own wind only: no swell from far storms, and its mean wind, not its
    /// gales.)
    fn surf(&self, water: &[Water]) -> (Vec<i32>, Vec<i32>) {
        let g = 9.81 * self.sky.home.gravity as f64 / 1000.0;
        let u10 = f64::from(super::ecology::Air::of(self).wind) / 10.0;
        let ua = 0.71 * u10.powf(1.23);
        let waves = |f: Option<f64>| {
            let (hs, ts) = match f {
                Some(f) => {
                    let n = g * f / (ua * ua);
                    (0.283 * (0.0125 * n.powf(0.42)).tanh() * ua * ua / g, 7.54 * (0.077 * n.powf(0.25)).tanh() * ua / g)
                }
                None => (0.283 * ua * ua / g, 7.54 * ua / g),
            };
            ((hs * ts * (g / (5000.0 * 0.0002)).sqrt()).round() as i32, (g * ts * ts / (4.0 * std::f64::consts::PI)).round() as i32)
        };
        // Down the wind's lines as `surface::rain` reads them: the sea run
        // so far along each, kilometres (None: open past the map's edge).
        let (lines, len) = if self.wind < 2 { (H, W) } else { (W, H) };
        let (mut reach, mut stir) = (vec![0; N], vec![0; N]);
        for l in 0..lines {
            let mut run: Option<f64> = None;
            for s in 0..len {
                let k = if self.wind % 2 == 0 { s } else { len - 1 - s };
                let i = if self.wind < 2 { at(k, l) } else { at(l, k) };
                if water[i] != Water::Sea {
                    run = Some(0.0);
                    continue;
                }
                run = run.map(|r| r + 1000.0);
                (reach[i], stir[i]) = waves(run);
            }
        }
        (reach, stir)
    }

    /// The sea's work on its bed at a sea level: what the waves rework and
    /// what comes down to the sea (`load`) settling down the slope (`wear`;
    /// and at the cold spells' low seas, `ice_ages`).
    fn shore(&mut self, age: u8, water: &[Water], sea: i32, load: &mut [i32], laid: &mut [i32]) {
        // The waves: what lies loose on the sea bed above their reach is
        // worked off it and goes on down the slope with the rivers' load.
        // (Sand and mud only: reef and shelf lime is built in place, and
        // rock is not cut here.)
        let (reach, stir) = self.surf(water);
        let mut bed: Vec<i32> = (0..N).map(|i| self.height(i)).collect();
        for i in 0..N {
            if water[i] != Water::Sea {
                continue;
            }
            let mut over = bed[i] - (sea - reach[i]);
            while over > 0 {
                match self.cols[i].last() {
                    Some(u) if matches!(u.rock, Rock::Sandstone | Rock::Shale) => {
                        let take = over.min(u.thick);
                        self.strip(i, take);
                        load[i] += take;
                        over -= take;
                    }
                    _ => break,
                }
            }
            bed[i] = self.height(i);
        }
        // In the sea what the rivers bring goes down the slope of the bed,
        // shallowest first, settling as it goes: never shallower than the
        // waves' reach (the shelf: built out at that depth, so its break
        // follows the epoch's sea), and never steeper than the continental
        // slope's average 3 degrees below its highest neighbour (52 m a km
        // side, 74 a corner; Wikipedia, "Continental margin") - so the shelf
        // grows out over a slope. Sand where the waves stir the bed, mud
        // below. So much a cell in an epoch, the rest on.
        let mut wet: Vec<usize> = (0..N).filter(|&i| water[i] == Water::Sea).collect();
        wet.sort_by_key(|&i| (std::cmp::Reverse(bed[i]), i));
        for i in wet {
            if load[i] <= 0 {
                continue;
            }
            let (x, y) = xy(i);
            let around: Vec<(usize, i32)> = AROUND
                .into_iter()
                .filter(|(dx, dy)| inside(x + dx, y + dy))
                .map(|(dx, dy)| (at(x + dx, y + dy), if dx != 0 && dy != 0 { 74 } else { 52 }))
                .collect();
            let lower = around.iter().map(|&(n, _)| n).filter(|&n| water[n] == Water::Sea && bed[n] < bed[i]).min_by_key(|&n| (bed[n], n));
            let lean = around.iter().map(|&(n, drop)| bed[n] - drop).max().unwrap_or(sea);
            let top = (sea - reach[i]).min(lean);
            let put = load[i].min(top - bed[i]).min(150).max(0);
            if put > 0 {
                self.lay(i, if bed[i] + put >= sea - stir[i] { Rock::Sandstone } else { Rock::Shale }, put, age);
                laid[i] = put;
                bed[i] += put;
            }
            if let Some(n) = lower {
                load[n] += load[i] - put;
            }
        }
    }

    /// Rivers cut the land by their water, their fall and the rock's
    /// softness, carry what they cut, and lay it in the first water deep
    /// enough to take it: sand where they fill it, mud where they do not.
    fn wear(&mut self, t: usize, d: &surface::Drain, water: &[Water], flow: &[u32], sea: i32) -> Vec<i32> {
        let mut load = std::mem::replace(&mut self.scree, vec![0; N]);
        let mut laid = vec![0i32; N];
        for &i in d.order.iter().rev() {
            let i = i as usize;
            let r = d.down[i];
            if water[i] == Water::Sea {
                continue;
            }
            if water[i] == Water::Land {
                let fall = if r == NONE { (self.height(i) - sea).max(0) / 8 } else { (d.level[i] - d.level[r as usize]).max(0) };
                let soft = self.top(i).soft() * (8 + self.shear[i].min(96) / 12) / 8;
                // Above the snow line ice does what rivers cannot: nothing
                // stands far over it for long.
                let ice = (self.height(i) - sea - self.given.snow).max(0) / 4;
                let cut = self.swayed((soft * isqrt(flow[i]) * fall / 300).min(fall * 3 / 4).min(450) + ice, Thing::Wear, i, t);
                if cut > 0 {
                    self.strip(i, cut);
                    load[i] += cut;
                }
                if r != NONE {
                    load[r as usize] += load[i];
                }
            } else {
                let depth = (d.level[i] - self.height(i)).max(0);
                let put = load[i].min(depth).min(200);
                if put > 0 {
                    self.lay(i, if put == depth { Rock::Sandstone } else { Rock::Shale }, put, t as u8);
                    laid[i] = put;
                }
                let rest = load[i] - put;
                if r != NONE && rest > 0 && !(water[i] == Water::Playa && water[r as usize] != Water::Playa) {
                    load[r as usize] += rest;
                }
            }
        }
        self.shore(t as u8, water, sea, &mut load, &mut laid);
        // Slopes too steep to stand slide to the foot, and go down the
        // river next epoch.
        for i in 0..N {
            if water[i] != Water::Land {
                continue;
            }
            let (x, y) = xy(i);
            let low = [(1, 0), (-1, 0), (0, 1), (0, -1)]
                .into_iter()
                .filter(|(dx, dy)| inside(x + dx, y + dy))
                .map(|(dx, dy)| at(x + dx, y + dy))
                .min_by_key(|&n| self.height(n));
            let Some(n) = low else { continue };
            let over = self.height(i) - self.height(n) - 260;
            if over > 0 {
                self.strip(i, over / 3);
                self.scree[n] += over / 3;
            }
        }
        laid
    }

    /// What grows and settles out of the water itself.
    #[allow(clippy::too_many_arguments)]
    fn grow(&mut self, t: usize, d: &surface::Drain, water: &[Water], flow: &[u32], rain: &[u8], laid: &[i32], sea: i32, sky: Sky) {
        let age = t as u8;
        for i in 0..N {
            let depth = (d.level[i] - self.height(i)).max(0);
            // What the water lays, and how thick, by the rule.
            let (rock, thick) = match water[i] {
                Water::Sea => {
                    if t < 4 && depth <= 300 && self.tect.by_shield(i) {
                        (Rock::Ironstone, depth.min(30))
                    } else if laid[i] < 10 && depth <= 150 {
                        if sky == Sky::Arid && depth <= 40 {
                            (Rock::Salt, depth.min(40))
                        } else {
                            (Rock::Limestone, depth.min(90))
                        }
                    } else if laid[i] < 10 && depth <= 500 {
                        (Rock::Chalk, 25)
                    } else {
                        (Rock::Shale, depth.min(8))
                    }
                }
                Water::Lake => {
                    if depth <= 12 && rain[i] >= WET {
                        (Rock::Peat, depth.min(10))
                    } else {
                        (Rock::Shale, depth.min(60))
                    }
                }
                Water::Playa => (Rock::Salt, depth.clamp(6, 25)),
                Water::Land => {
                    let r = d.down[i];
                    let fall = if r == NONE { 99 } else { d.level[i] - d.level[r as usize] };
                    let low = self.height(i) - sea <= 30;
                    if fall <= 3 && (low || isqrt(flow[i]) >= 110) && rain[i] >= WET {
                        (Rock::Peat, 12)
                    } else {
                        continue;
                    }
                }
            };
            // One time in thirty the will lays the bed the next water over
            // would have: chalk for limestone and limestone for chalk, mud
            // for peat and peat for mud.
            let rock = if self.will.strays(Thing::Bed, i as i32, t as i32) {
                match rock {
                    Rock::Limestone => Rock::Chalk,
                    Rock::Chalk => Rock::Limestone,
                    Rock::Peat => Rock::Shale,
                    Rock::Shale if water[i] == Water::Lake => Rock::Peat,
                    r => r,
                }
            } else {
                rock
            };
            // (Never thicker than the water is deep.)
            let thick = self.swayed(thick, Thing::Bed, i, t);
            self.lay(i, rock, if matches!(water[i], Water::Land | Water::Playa) { thick } else { thick.min(depth) }, age);
        }
    }

    /// Burial and the squeeze of a range cook what lies deep; granite bakes
    /// what it rises beside.
    fn cook(&mut self) {
        let will = self.will;
        for i in 0..N {
            let sq = self.squeeze[i];
            let granite = self.granite_top(i);
            let mut burial = 0;
            let mut top = self.height(i);
            // (The will leans on how hard a column cooks, the same through
            // the whole of the realm's history: a bed once cooked is not
            // uncooked by it.)
            let (x, y) = xy(i);
            let lean = will.lean_over(Thing::Cook, x, y, 0);
            for u in self.cols[i].iter_mut().rev() {
                let felt = will.moved(i64::from(burial), lean, Thing::Cook, i as i32, 0) as i32;
                let deep = felt + sq / 2;
                let base = top - u.thick;
                let baked = granite.is_some_and(|r| base - r < 900);
                u.rock = match u.rock {
                    Rock::Peat if felt >= 200 => Rock::Coal,
                    Rock::Shale if (deep >= 2200 && sq >= 600) || baked => Rock::Slate,
                    Rock::Limestone | Rock::Chalk if (deep >= 2600 && sq >= 600) || baked => Rock::Marble,
                    Rock::Sandstone if (deep >= 3200 && sq >= 600) || baked => Rock::Quartzite,
                    r => r,
                };
                burial += u.thick;
                top = base;
            }
        }
    }

    /// The ice ages: the last of the realm's history, in three cold spells.
    ///
    /// The snow comes some nine hundred metres lower than it lies today.
    /// Above that line snow outlasts the summer and gathers into ice, as
    /// much as the height above the line and the rain allow; below it the
    /// ice melts, the more the lower it goes. The ice flows down the way
    /// the water would, gathering what joins it, until it has melted away.
    /// Where it moves it grinds the ground out by how much of it moves (the
    /// root of its flux) and how soft the rock is, and the great ones grind
    /// their sides back too: a trunk glacier cuts deeper than the glaciers
    /// that feed it, which leaves their valleys hanging over its own. It is
    /// not bound by the way out as a river is, so it scoops hollows below
    /// its own lip. What it grinds rides on it and is dropped where it
    /// melts away: the moraine. When the ice is gone the hollows hold lakes,
    /// and the lakes fill with silt about half way: flat valley floors.
    fn ice_ages(&mut self, watch: &mut dyn FnMut(usize, &Geology)) {
        let t = EPOCHS - 1;
        let age = t as u8;
        let sea = self.seas[EPOCHS - 1];
        for spell in 0..GLACIALS {
            // (When this spell peaked, in tenths of a million years, as the
            // ground's own ages are counted: ground born after it is not
            // cut by its ice.)
            let ago_ka = GLACIAL_KA[spell];
            let drop = self.will.sway(900, Thing::Wear, spell as i32, 0x1ce) as i32;
            let line = self.given.snow - drop;
            let height: Vec<i32> = (0..N).map(|i| self.height(i)).collect();
            let drain = surface::drain(&height, sea, self.roll ^ (0x1ce0 + spell as u32));
            // The table the last spell's ice left stood until this one: its
            // caves, the time between the spells.
            if spell > 0 {
                self.hollow(&height, &drain, sea, (GLACIAL_KA[spell - 1] - GLACIAL_KA[spell]) as u32, true);
            }
            let mut flux = vec![0i64; N];
            let mut load = vec![0i32; N];
            for &i in drain.order.iter().rev() {
                let i = i as usize;
                if height[i] <= sea {
                    // Ice reaching the sea breaks off and floats away with
                    // what it carries.
                    continue;
                }
                let above = height[i] - sea - line;
                let gain = if above > 0 { i64::from(above.min(2500)) * i64::from(self.rain[i].max(8)) / 20 } else { i64::from(above) * 4 };
                let f = (flux[i] + gain).max(0);
                let r = drain.down[i];
                if f > 0 {
                    let soft = self.top(i).soft();
                    // (Ground not yet built in this spell is not cut.)
                    let stood = self.born[i] < 0 || i32::from(self.born[i]) * 100 >= ago_ka;
                    let root = if stood { isqrt(u32::try_from((f * 30).min(i64::from(u32::MAX))).unwrap_or(u32::MAX)) } else { 0 };
                    let cut = self.swayed((root * (soft + 6) / 16).min(240), Thing::Wear, i, t + spell);
                    if cut > 0 {
                        self.strip(i, cut);
                        self.ice[i] += cut;
                        load[i] += cut;
                    }
                    // A great glacier grinds back the ground beside it.
                    if f > 300 {
                        let (x, y) = xy(i);
                        for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                            if !inside(x + dx, y + dy) {
                                continue;
                            }
                            let n = at(x + dx, y + dy);
                            if r == n as u32 || drain.down[n] == i as u32 || self.height(n) <= self.height(i) || (self.born[n] >= 0 && i32::from(self.born[n]) * 100 < ago_ka) {
                                continue;
                            }
                            let side = (cut / 2).min(self.height(n) - self.height(i));
                            if side > 0 {
                                self.strip(n, side);
                                self.ice[n] += side;
                                load[i] += side;
                            }
                        }
                    }
                    if r != NONE {
                        flux[r as usize] += f;
                        load[r as usize] += load[i];
                    }
                } else if load[i] > 0 {
                    // The snout: the moraine, and the sand the meltwater
                    // washes out of it a little way on.
                    let heap = load[i].min(160);
                    self.lay(i, Rock::Breccia, heap, age);
                    if r != NONE && height[r as usize] > sea {
                        self.lay(r as usize, Rock::Sandstone, ((load[i] - heap) / 2).min(60), age);
                    }
                }
            }
            // At the spell's height the ice holds so much water that the sea
            // stands 130 m lower (`LOWSTAND`, Spratt & Lisiecki's lowest): the
            // waves work the bed at that sea, planing what lies loose down
            // to their reach and sending it on down the slope, and the karst
            // by the sea drains to it - caves the sea drowns again when the
            // ice melts (blue holes). (A spell's low sea held ten thousand
            // years: a judgment - the last one some seven, Clark et al.
            // 2009, my memory.)
            {
                let low = sea - LOWSTAND;
                let height: Vec<i32> = (0..N).map(|i| self.height(i)).collect();
                let drain = surface::drain(&height, low, self.roll ^ (0x10f0 + spell as u32));
                let water = surface::waters(&height, &drain, low, &self.rain);
                let (mut load, mut laid) = (vec![0i32; N], vec![0i32; N]);
                self.shore(age, &water, low, &mut load, &mut laid);
                let was = self.table_was.clone();
                self.hollow(&height, &drain, low, 10, true);
                self.table_was = was;
            }
            // (Shown to whoever watches as the epoch after the last, and
            // the next: the cold spells are the history's last chapter.)
            watch(EPOCHS + spell, self);
        }
        // The lakes the ice left, half filled with silt.
        let height: Vec<i32> = (0..N).map(|i| self.height(i)).collect();
        let drain = surface::drain(&height, sea, self.roll ^ 0x1cef);
        for (i, &h) in height.iter().enumerate() {
            if self.ice[i] > 0 && h > sea && drain.level[i] > h {
                self.lay(i, Rock::Sandstone, (drain.level[i] - h) * 55 / 100, age);
            }
        }
        // What the ice and its lakes buried deep is pressed as anything
        // buried is.
        self.cook();
    }

    /// Today: the sea where the last epoch left it, and today's rain and
    /// rivers on the land as it now lies.
    fn settle(&mut self) {
        self.weather(EPOCHS, self.seas[EPOCHS - 1], Sky::Mild, false);
    }

    fn prospect(&mut self) {
        self.lodes = minerals::lodes(self);
        self.gems = minerals::gems(self);
    }

    fn chart(&mut self) {
        self.province = minerals::provinces(self);
    }

    pub fn province_at(&self, x: i32, y: i32) -> Province {
        self.province[at(x.clamp(0, W - 1), y.clamp(0, H - 1))]
    }

    pub fn lodes_of(&self, what: Critical) -> impl Iterator<Item = &Lode> {
        self.lodes.iter().filter(move |l| l.what == what)
    }

    /// A number that changes if anything about the world does.
    pub fn fingerprint(&self) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        let mut eat = |v: u64| {
            h ^= v;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        };
        for i in 0..N {
            eat(self.height(i) as u32 as u64);
            eat(self.top(i) as u64);
            eat(self.province[i] as u64);
            eat(u64::from(self.flow[i]));
            eat(self.cols[i].len() as u64);
        }
        for l in &self.lodes {
            eat(l.what as u64);
            eat(at(l.tile.0, l.tile.1) as u64);
        }
        for g in &self.gems {
            eat(g.gem as u64);
            eat(at(g.tile.0, g.tile.1) as u64);
        }
        h
    }
}

/// The realm's drift through the sky's belts: a wet span and a dry one, in
/// either order, and mild weather since.
fn skies(seed: u32, wet: usize, dry: usize) -> [Sky; EPOCHS] {
    // How long each span runs is the world's own (a warm wet world's wet
    // span is longer), give or take an epoch.
    let wet = (wet + (hash(1, 1, seed ^ 0x5c1e) % 3) as usize).saturating_sub(1).clamp(3, 9);
    let dry = (dry + (hash(2, 1, seed ^ 0x5c1e) % 3) as usize).saturating_sub(1).clamp(2, 8);
    let lead = (hash(3, 1, seed ^ 0x5c1e) % 3) as usize;
    let wet_first = hash(4, 1, seed ^ 0x5c1e) % 2 == 0;
    let mut out = [Sky::Mild; EPOCHS];
    let (a, b) = if wet_first { ((Sky::Humid, wet), (Sky::Arid, dry)) } else { ((Sky::Arid, dry), (Sky::Humid, wet)) };
    for t in 0..a.1 {
        out[lead + t] = a.0;
    }
    for t in 0..b.1 {
        out[lead + a.1 + 1 + t] = b.0;
    }
    out
}

/// The sea's rise and fall: two tides of different lengths, one over the
/// other.
fn seas(seed: u32, shift: i32) -> [i32; EPOCHS] {
    let a = (hash(1, 2, seed ^ 0x5ea5) % 8) as i32;
    let b = (hash(2, 2, seed ^ 0x5ea5) % 5) as i32;
    let tri = |t: i32, period: i32| ((t.rem_euclid(period) * 200 / period) - 100).abs() - 50;
    let mut out = [0; EPOCHS];
    for (t, s) in out.iter_mut().enumerate() {
        // (A world with more water than ours stands its sea higher.)
        *s = shift + 90 * tri(t as i32 + a, 8) / 50 + 50 * tri(t as i32 + b, 5) / 50;
    }
    out
}

#[cfg(test)]
#[path = "../../tests/world/geology__tests.rs"]
mod tests;

/// How far a chain volcano has sunk by an age (My), metres: s0 mm a year for
/// its first My, falling straight to nothing by 3 My (the flexural arch),
/// then the old plate's cooling, 0.02 mm a year.
/// A shield's height (a share of its relief) at u = 1 - its distance out
/// over its radius. A Hawaiian shield rises "gentle (usually 2 to 3
/// degrees)" at its foot, "gradually steepens with elevation (reaching
/// approximately 10 degrees) before flattening near the summit ... an
/// overall upwardly convex shape" (Wikipedia, Shield volcano; Mauna Loa's
/// flanks "about 12 degrees at their steepest"). A cubic through those:
/// f(1) = 1, f'(1) = 0 (a flat top), and the foot's slope 2.5 degrees - with
/// the radius at ten times the relief (height a twentieth of the width:
/// mean slope atan(1/10) = 5.7 degrees) that is f'(0) = tan 2.5 / tan 5.7 =
/// 0.44. Its steepest then comes out at ~8.0 degrees, mid-flank (not set:
/// a check against the "approximately 10" and Mauna Loa's 12 at its
/// steepest). (Was seven times the relief, 8.1 degrees mean; before that
/// u^1.6: steepest at the summit, a peak.)
fn shield_profile(u: f64) -> f64 {
    let c = (2.5f64.to_radians()).tan() / (1.0f64 / 10.0);
    let a = c - 2.0;
    let b = 3.0 - 2.0 * c;
    let u = u.clamp(0.0, 1.0);
    // (a u^3 + b u^2 + c u: f(1) = a + b + c = 1, f'(1) = 3a + 2b + c = 0.)
    ((a * u + b) * u + c) * u
}

/// The u at which a shield stands at share h of its relief (the profile's
/// inverse; it rises all the way, so a bisection finds it).
fn shield_u(h: f64) -> f64 {
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if shield_profile(mid) < h {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn sunk_m(a: f64, s0: f64) -> f64 {
    let first = s0 * a.min(1.0);
    let falling = if a > 1.0 {
        let b = a.min(3.0);
        s0 / 2.0 * (3.0 * (b - 1.0) - (b * b - 1.0) / 2.0)
    } else {
        0.0
    };
    let cooling = if a > 3.0 { 0.02 * (a - 3.0) } else { 0.0 };
    (first + falling + cooling) * 1000.0
}

/// When (My) a reef growing `grow` mm a year first keeps up with a volcano
/// sinking as `sunk_m` with s0: from the start if it outgrows s0; else once
/// the sinking has slowed to its growth on the arch (s0 (3 - a) / 2 =
/// grow); never if it cannot outgrow even the old plate's cooling.
fn reef_caught(grow: f64, s0: f64) -> Option<f64> {
    if grow >= s0 {
        Some(0.0)
    } else if grow >= 0.02 {
        Some((3.0 - 2.0 * grow / s0.max(1e-9)).max(1.0))
    } else {
        None
    }
}
