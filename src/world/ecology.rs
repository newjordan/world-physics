//! Ecology: what the sky and the ground give life to work with.
//!
//! The third book, read off a finished ground (`super::geology`) under its
//! sky (`super::cosmos`). For every square kilometre of the realm: how
//! warm it is and how far the year swings, how the wind blows, what rain
//! falls and where that water goes, how deep the water and the soil lie
//! and how rich the soil is, how much grows in a year, and what covers
//! the land. And under every square kilometre, for each of the thousand
//! layers a cave can reach (`deep`): how hot the rock is, whether it is
//! dry, flooded or brine, how much of it stands open, what the air is,
//! how much food reaches it, and so what kind of place it is.
//!
//! Two books are closed. **Water**: all the rain that falls on the land
//! is drunk by the air, or dries off a lake or a salt pan, or runs off
//! the map, or reaches the sea; the parts add up to the rain to the last
//! thousand cubic metres. **Growth**, the will the living world catches
//! from the star in a year: all that grows is eaten or rots where it
//! grew, or is washed away, or is buried as peat, or is carried down
//! under the ground; and what is carried down is laid layer by layer
//! until none is left.
//!
//! The world's own measures run all through it. Its pull sets how fast
//! the air cools with height and how deep a cave can stand open; its tilt
//! sets the swing of the year; its star's light and the weight of its air
//! set the wind; the fire in its deep sets how fast the rock warms going
//! down; and what a soil can feed comes from what its parent rock is made
//! of (`super::matter::made_of`). The will sways every amount by its
//! thirtieth and breaks the rules of soil and cover one time in thirty
//! (`super::will::Chaos`).
//!
//! Whole numbers only, like the books under it.

use super::cosmos::icbrt;
use super::geology::{at, inside, isqrt, xy, Crust, Geology, Rock, Water, EPOCHS, H, LAYER_M, N, NONE, W};
use super::matter::{made_of, El};
use super::will::{Chaos, Thing};
use std::collections::VecDeque;

/// One of the ground's measures of rain is thirty millimetres in a year
/// (so its dry country, under 12, has less than 360, and its wet, over 28,
/// more than 840).
pub const RAIN_MM: i32 = 30;
/// A stream: water enough passing in a year to run the year round (about
/// a cubic metre a second), in thousands of cubic metres.
pub const STREAM: i64 = 30_000;
/// A gram of dry growth holds 17.5 thousand joules, so a gram on every
/// square metre of a cell is 17,500 million.
pub const GROWTH_MJ: i64 = 17_500;
/// One will (`super::will`), in millions of joules.
pub const WILL_MJ: i64 = 26_460_000_000;
/// What the star lays on a cell in a year on a world lit as ours is, in
/// millions of joules (`super::will::SUN_YEAR`).
pub const SUN_MJ: i64 = 7_673_400_000;
/// Nothing lives in rock hotter than 122 degrees (tenths).
pub const TOO_HOT: i32 = 1220;

/// The ground life roots in.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Soil {
    /// Bare rock, scree or ice; and the beds of waters.
    Bare,
    Sand,
    Loam,
    Clay,
    /// Thin red or black earth over lime rock.
    Lime,
    /// What a river has laid on its own flats.
    Silt,
    Peat,
    Salt,
    /// The young ash and lava of a volcano.
    Ash,
    /// Ground frozen most of the year.
    Frost,
}

pub const SOILS: [Soil; 10] = [Soil::Bare, Soil::Sand, Soil::Loam, Soil::Clay, Soil::Lime, Soil::Silt, Soil::Peat, Soil::Salt, Soil::Ash, Soil::Frost];

impl Soil {
    pub fn name(self) -> &'static str {
        match self {
            Soil::Bare => "bare rock",
            Soil::Sand => "sand",
            Soil::Loam => "loam",
            Soil::Clay => "clay",
            Soil::Lime => "lime earth",
            Soil::Silt => "river silt",
            Soil::Peat => "peat",
            Soil::Salt => "salt",
            Soil::Ash => "ash",
            Soil::Frost => "frozen ground",
        }
    }
}

/// What covers a square kilometre.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Cover {
    DeepSea,
    Shelf,
    Reef,
    Lake,
    SaltPan,
    Ice,
    BareRock,
    Bog,
    Marsh,
    Tundra,
    Taiga,
    Steppe,
    Desert,
    Scrub,
    Woodland,
    Forest,
    RainForest,
    Savanna,
    DryForest,
    Jungle,
}

pub const COVERS: [Cover; 20] = [
    Cover::DeepSea,
    Cover::Shelf,
    Cover::Reef,
    Cover::Lake,
    Cover::SaltPan,
    Cover::Ice,
    Cover::BareRock,
    Cover::Bog,
    Cover::Marsh,
    Cover::Tundra,
    Cover::Taiga,
    Cover::Steppe,
    Cover::Desert,
    Cover::Scrub,
    Cover::Woodland,
    Cover::Forest,
    Cover::RainForest,
    Cover::Savanna,
    Cover::DryForest,
    Cover::Jungle,
];

impl Cover {
    pub fn name(self) -> &'static str {
        match self {
            Cover::DeepSea => "deep sea",
            Cover::Shelf => "shallow sea",
            Cover::Reef => "reef",
            Cover::Lake => "lake",
            Cover::SaltPan => "salt pan",
            Cover::Ice => "ice",
            Cover::BareRock => "bare rock",
            Cover::Bog => "bog",
            Cover::Marsh => "marsh",
            Cover::Tundra => "tundra",
            Cover::Taiga => "cold forest",
            Cover::Steppe => "grassland",
            Cover::Desert => "desert",
            Cover::Scrub => "scrub",
            Cover::Woodland => "open woodland",
            Cover::Forest => "forest",
            Cover::RainForest => "rain forest",
            Cover::Savanna => "savanna",
            Cover::DryForest => "dry forest",
            Cover::Jungle => "jungle",
        }
    }

    /// How many storeys of growth stand on it, one above another: ground,
    /// shrubs, an under-wood, a roof of leaves, and trees that stand out
    /// above the roof.
    pub fn storeys(self) -> u8 {
        match self {
            Cover::DeepSea | Cover::SaltPan | Cover::Ice => 0,
            Cover::Shelf | Cover::Lake | Cover::BareRock | Cover::Bog | Cover::Tundra | Cover::Steppe | Cover::Desert => 1,
            Cover::Reef | Cover::Marsh | Cover::Scrub | Cover::Savanna => 2,
            Cover::Taiga | Cover::Woodland => 3,
            Cover::Forest | Cover::DryForest => 4,
            Cover::RainForest | Cover::Jungle => 5,
        }
    }

    pub fn is_land(self) -> bool {
        !matches!(self, Cover::DeepSea | Cover::Shelf | Cover::Reef | Cover::Lake)
    }

    /// How deep its roots go where the water lies deep, metres.
    fn roots(self) -> i32 {
        match self {
            Cover::Desert | Cover::Scrub => 30,
            Cover::Savanna | Cover::DryForest => 20,
            Cover::Woodland => 12,
            Cover::Forest | Cover::RainForest => 8,
            Cover::Jungle => 5,
            Cover::Steppe => 3,
            Cover::Taiga => 2,
            Cover::Marsh | Cover::Bog => 1,
            _ => 0,
        }
    }
}

/// The sky's part in it: the same over the whole realm.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Air {
    /// The world's pull and the weight of its air, thousandths of ours.
    pub pull: i32,
    pub press: i32,
    /// How warm the year is at the sea's level, tenths of a degree above
    /// freezing.
    pub warm: i32,
    /// How much colder a kilometre up, tenths: ours loses six and a half
    /// degrees, a heavier world more.
    pub lapse: i32,
    /// Half the swing between summer and winter at the coast, tenths: by
    /// the world's tilt.
    pub swing: i32,
    /// The wind on open flat ground, tenths of a metre a second, and the
    /// quarter it blows from (`Geology::wind`).
    pub wind: i32,
    pub from: u8,
    /// The world's own days in its year.
    pub days: i32,
    /// How much rain one of the ground's measures is here, in a hundred:
    /// warm air carries more water.
    pub wetter: i32,
    /// How fast the rock warms going down where nothing stirs it, tenths
    /// of a degree to the kilometre: by the fire in the world's deep.
    pub hot: i32,
    /// How high the snow lies, metres above the sea.
    pub snow: i32,
}

impl Air {
    pub fn of(g: &Geology) -> Air {
        let h = &g.sky.home;
        // The wind is the star's light stirring the air: about a hundredth
        // of the light goes into it, and the speed it keeps goes as the
        // cube root of that over the air's weight. Six metres a second on
        // a world like ours.
        let stir = h.flux * 1000 / h.air.max(1);
        Air {
            pull: h.gravity as i32,
            press: h.air as i32,
            warm: (h.warmth * 10 - 2731) as i32,
            lapse: (65 * h.gravity / 1000) as i32,
            swing: (h.tilt * 40 / 23) as i32,
            wind: (60 * icbrt(stir * 1_000_000) / 1000).clamp(10, 200) as i32,
            from: g.wind,
            days: (h.year * 24 / h.day.max(1)) as i32,
            wetter: (100 + 25 * (h.warmth - 288) / 10).clamp(50, 200) as i32,
            hot: (250 * h.heat / 1000).clamp(60, 900) as i32,
            snow: g.given.snow,
        }
    }
}

/// Where the land's rain goes in a year, thousands of cubic metres.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct WaterBook {
    /// All that falls on the land and its lakes.
    pub rain: i64,
    /// Drunk back into the air by the ground and what grows on it.
    pub drunk: i64,
    /// Dried off the lakes, and off the salt pans.
    pub lakes: i64,
    pub pans: i64,
    /// Run to the sea, and run off the edge of the map.
    pub to_sea: i64,
    pub off_map: i64,
}

impl WaterBook {
    pub fn accounted(&self) -> i64 {
        self.drunk + self.lakes + self.pans + self.to_sea + self.off_map
    }
}

/// What grows in the realm in a year and where it goes, millions of
/// joules.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GrowthBook {
    /// What the star lays on the whole realm.
    pub light: i64,
    /// All that grows, on land and in water.
    pub grown: i64,
    /// Eaten or rotted where it grew: what the living world above ground
    /// runs on.
    pub eaten: i64,
    /// Washed down the rivers.
    pub washed: i64,
    /// Buried where peat is growing.
    pub buried: i64,
    /// Carried down under the ground.
    pub under: i64,
}

impl GrowthBook {
    pub fn accounted(&self) -> i64 {
        self.eaten + self.washed + self.buried + self.under
    }
}

pub struct Ecology {
    pub seed: u32,
    /// The water as the rain leaves it (the geology's, with any ground a
    /// closed basin's lake has flooded), and its level.
    pub waters: Vec<Water>,
    pub levels: Vec<i32>,
    pub air: Air,
    /// The year's warmth, tenths of a degree above freezing, and half its
    /// swing.
    pub warm: Vec<i32>,
    pub swing: Vec<i32>,
    /// Months of the twelve warm enough to grow in (five degrees).
    pub months: Vec<u8>,
    /// Rain, what the air could drink, and what is drunk: millimetres a
    /// year.
    pub rain: Vec<i32>,
    pub thirst: Vec<i32>,
    pub drunk: Vec<i32>,
    /// Water leaving the cell down its river, thousands of cubic metres a
    /// year.
    pub river: Vec<i64>,
    /// Wind at the ground, tenths of a metre a second.
    pub wind: Vec<i32>,
    /// How far down the water lies, metres.
    pub table: Vec<i32>,
    pub soil: Vec<Soil>,
    /// The soil's depth, centimetres, and its richness, 0 to 100.
    pub earth: Vec<i32>,
    pub rich: Vec<i32>,
    /// What grows in a year, grams of dry growth to the square metre.
    pub growth: Vec<i32>,
    pub cover: Vec<Cover>,
    /// What each cell sends under ground (`Under`).
    pub hot: Vec<i32>,
    pub seep: Vec<i64>,
    pub pass: Vec<i32>,
    pub roots: Vec<i32>,
    pub chem: Vec<i32>,
    pub melt: Vec<bool>,
    pub water: WaterBook,
    pub book: GrowthBook,
}

/// The twelve months round the year, as the turn of the swing in
/// thousandths.
const MONTHS: [i32; 12] = [1000, 866, 500, 0, -500, -866, -1000, -866, -500, 0, 500, 866];

/// How far from a live vent its lava keeps paving the volcano's face, km.
const FACE_KM: i32 = 30;

/// Years since a live volcano's last flow over a spot, from a lot in a
/// thousand: the spread of t = -450 ln(1 - lot) (Kilauea, Holcomb 1987),
/// to the oldest the playback reaches (99.5% of the face paved).
fn flow_years(lot: u32) -> i32 {
    between(
        &[(0, 0), (100, 47), (200, 100), (300, 161), (400, 230), (500, 312), (600, 412), (700, 542), (800, 724), (850, 854), (900, 1036), (950, 1348), (975, 1660), (990, 2072), (995, 2384)],
        lot as i32,
    )
}

/// Years for forest to close over fresh lava by a year's rain (mm): 150 at
/// 3000 mm, 1500 at 1000, as 150 (3000 / rain)^(ln 10 / ln 3), between the
/// wet and dry flanks of Hawaii.
fn canopy_years(rain_mm: i32) -> i32 {
    between(
        &[(200, 43759), (300, 18707), (400, 10236), (500, 6412), (600, 4376), (700, 3168), (800, 2394), (900, 1871), (1000, 1500), (1250, 940), (1500, 641), (1750, 464), (2000, 351), (2500, 220), (3000, 150), (3500, 109), (4000, 82), (5000, 51), (8000, 19)],
        rain_mm,
    )
}

/// How much slower than in Hilo's warmth the land grows over fresh lava at a
/// year's mean warmth (tenths of a degree): on Mauna Loa's flows all of it -
/// biomass, soil, the coming and going of kinds - speeds with warmth as one
/// rate, e^(-e / kT) with e = 1.8 eV (Q10 ~12), "only about a century old in
/// the wet lowlands" a growing forest while "flows the same age above a
/// 2,000-m elevation support little or no vegetation and soil" (Anderson-
/// Teixeira, Vitousek & Brown 2008, PNAS 105:228). The canopy years above are
/// a wet lowland's: Hilo's, 23.3 C and 3058 mm a year (NOAA 1991-2020
/// normals, via Wikipedia).
pub fn slower_by_cold(warm_tenths: i32) -> f64 {
    let t = 273.15 + f64::from(warm_tenths) / 10.0;
    let k = 8.617e-5;
    (1.8 / k * (1.0 / t - 1.0 / (273.15 + 23.3))).exp()
}

/// The share of a young flow's ground that has grown over, by its years and
/// the years to a closed canopy where it lies. Measured on Mauna Loa's dry
/// leeward flows (Kinney et al. 2015, PLoS ONE 10:e0123995, Table 3: the mean
/// photosynthetic cover of each age class from its bins' middles, aa and
/// pahoehoe together): ~5% at under 300 years (146-270), 9% at 0.75-1.5 ky,
/// 13.1% at 1.5-3 ky, 13.8% at 3-5 ky, 41.3% on the Pleistocene flows (their
/// working age 65 ky) - a site where the canopy, by `canopy_years` and
/// `slower_by_cold` (500 mm, ~12.8 C), would close at ~85,000 years. Another
/// place's years are carried to that site's by the ratio of their canopy
/// years; between the classes straight in log years (from nothing at none to
/// the first); past 65 ky rising straight to the whole at the canopy.
pub(crate) fn young_cover(years: i32, canopy: i32) -> f64 {
    if canopy <= 0 || years >= canopy {
        return 1.0;
    }
    let a = f64::from(years.max(0)) * 85_000.0 / f64::from(canopy);
    const PTS: [(f64, f64); 6] = [(208.0, 0.050), (1061.0, 0.090), (2121.0, 0.131), (3873.0, 0.138), (65_000.0, 0.413), (85_000.0, 1.0)];
    if a <= PTS[0].0 {
        return PTS[0].1 * a / PTS[0].0;
    }
    for w in PTS.windows(2) {
        let ((a0, c0), (a1, c1)) = (w[0], w[1]);
        if a <= a1 {
            let f = (a.ln() - a0.ln()) / (a1.ln() - a0.ln());
            return c0 + (c1 - c0) * f;
        }
    }
    1.0
}

/// A value read off a table of points, straight between them.
fn between(points: &[(i32, i32)], x: i32) -> i32 {
    let first = points[0];
    let last = points[points.len() - 1];
    if x <= first.0 {
        return first.1;
    }
    if x >= last.0 {
        return last.1;
    }
    let k = points.iter().position(|p| p.0 > x).unwrap_or(points.len() - 1);
    let (a, b) = (points[k - 1], points[k]);
    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
}

/// What a year's warmth lets grow, and what a year's water lets grow,
/// grams of dry growth to the square metre (the measured curves of our own
/// world's growth against its warmth and its rain; the lesser of the two
/// is what grows).
fn grows_by_warmth(tenths: i32) -> i32 {
    between(&[(-200, 73), (-100, 226), (0, 635), (50, 982), (100, 1406), (150, 1846), (200, 2231), (250, 2521), (300, 2715), (350, 2836)], tenths)
}

fn grows_by_water(mm: i32) -> i32 {
    between(&[(0, 0), (250, 459), (500, 848), (1000, 1456), (1500, 1892), (2000, 2205), (3000, 2591), (4000, 2789)], mm)
}

/// How well a rock feeds what grows on it, 0 to 100: by the phosphorus,
/// potassium, lime and magnesium in what it is made of.
pub fn feeds(rock: Rock) -> i32 {
    let of = |el: El| made_of(rock).iter().find(|(e, _)| *e == el).map_or(0, |(_, parts)| *parts as i32);
    ((of(El::P) * 20 + of(El::K) / 2 + of(El::Ca).min(80) / 2 + of(El::Mg)) * 100 / 126).min(100)
}

fn lime(rock: Rock) -> bool {
    matches!(rock, Rock::Limestone | Rock::Chalk | Rock::Marble)
}

/// How fast water passes through a rock, metres a second (its hydraulic
/// conductivity, as the field measures it: Freeze and Cherry's ranges,
/// Hawaii's aquifers). Lava of the last few million years is open: its
/// clinker, tubes and cooling joints pass water as gravel does (Hawaii's
/// young basalts, 1e-3 to 1e-2); older basalt is weathered shut toward a
/// hundredth of that.
pub fn conductivity(rock: Rock, young: bool) -> f64 {
    match rock {
        Rock::Basalt => if young { 1e-3 } else { 1e-5 },
        Rock::Seafloor => 1e-5,
        Rock::Tuff => 1e-6,
        Rock::Sandstone | Rock::Breccia => 1e-5,
        Rock::Limestone => 5e-5,
        Rock::Chalk => 2e-5,
        Rock::Peat => 1e-6,
        Rock::Granite | Rock::Ironstone | Rock::Marble => 1e-7,
        Rock::Gneiss | Rock::Schist | Rock::Coal | Rock::Quartzite => 1e-8,
        Rock::Shale | Rock::Slate => 1e-9,
        Rock::Salt => 1e-10,
    }
}

fn porous(rock: Rock) -> bool {
    matches!(rock, Rock::Sandstone | Rock::Limestone | Rock::Chalk | Rock::Marble | Rock::Basalt | Rock::Tuff | Rock::Breccia)
}

impl Ecology {
    pub fn of(g: &Geology) -> Ecology {
        Ecology::read(g, g.will)
    }

    /// Read a ground with the will's hand as given: its own (`of`), or
    /// held still, to see what the laws alone would grow on it.
    pub fn read(g: &Geology, will: Chaos) -> Ecology {
        let air = Air::of(g);
        let above = |i: usize| g.height(i) - g.sea;
        let land = |i: usize| g.water[i] == Water::Land;

        // How far each cell is from the sea, and how steep it is.
        let mut far = vec![i32::MAX; N];
        let mut queue: VecDeque<usize> = (0..N).filter(|&i| g.water[i] == Water::Sea).collect();
        for &i in &queue {
            far[i] = 0;
        }
        while let Some(i) = queue.pop_front() {
            let (x, y) = xy(i);
            for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                if inside(x + dx, y + dy) && far[at(x + dx, y + dy)] == i32::MAX {
                    far[at(x + dx, y + dy)] = far[i] + 1;
                    queue.push_back(at(x + dx, y + dy));
                }
            }
        }
        let steep: Vec<i32> = (0..N)
            .map(|i| {
                let (x, y) = xy(i);
                [(1, 0), (-1, 0), (0, 1), (0, -1)]
                    .into_iter()
                    .filter(|(dx, dy)| inside(x + dx, y + dy))
                    .map(|(dx, dy)| (g.height(i).max(g.sea) - g.height(at(x + dx, y + dy)).max(g.sea)).abs())
                    .max()
                    .unwrap_or(0)
            })
            .collect();

        // ── The air ─────────────────────────────────────────────────────
        let mut warm = vec![0i32; N];
        let mut swing = vec![0i32; N];
        let mut months = vec![0u8; N];
        let mut thirst = vec![0i32; N];
        let mut rain = vec![0i32; N];
        let mut wind = vec![0i32; N];
        let (ux, uy) = [(-1, 0), (1, 0), (0, -1), (0, 1)][usize::from(air.from % 4)];
        for i in 0..N {
            let (x, y) = xy(i);
            // Colder with height, by the world's pull.
            let up = above(i).max(0);
            warm[i] = air.warm - will.sway_over(i64::from(air.lapse * up / 1000), Thing::Warmth, x, y, 0) as i32;
            // The year swings least by the sea and most far inland.
            let inland = far[i].min(150);
            let full = if land(i) { air.swing + air.swing * 11 / 4 * inland / 150 } else { air.swing * 3 / 4 };
            swing[i] = will.sway_over(i64::from(full), Thing::Warmth, x, y, 1) as i32;
            let months_at: [i32; 12] = MONTHS.map(|m| warm[i] + swing[i] * m / 1000);
            months[i] = months_at.iter().filter(|&&t| t >= 50).count() as u8;
            // What the air could drink in a year: 58.93 millimetres for
            // each degree of the year's warmth, counting no month as
            // colder than freezing or warmer than thirty.
            let felt: i32 = months_at.iter().map(|&t| t.clamp(0, 300)).sum::<i32>() / 12;
            thirst[i] = will.sway_over(i64::from(felt * 5893 / 1000), Thing::Thirst, x, y, 0) as i32;
            rain[i] = i32::from(g.rain[i]) * RAIN_MM * air.wetter / 100;
            // Wind: harder on ground that stands above what lies upwind of
            // it and on high ground, slack in the lee, and freest over
            // water.
            let ground = |j: usize| g.height(j).max(g.sea);
            let (mut sum, mut n) = (0, 0);
            for k in 1..=6 {
                if inside(x + ux * k, y + uy * k) {
                    sum += ground(at(x + ux * k, y + uy * k));
                    n += 1;
                }
            }
            let shelter = if n == 0 { 0 } else { ground(i) - sum / n };
            let share = if land(i) { (100 + shelter / 5 + up / 60).clamp(40, 220) } else { 125 };
            wind[i] = (will.sway_over(i64::from(air.wind * share / 100), Thing::Wind, x, y, 0) as i32).clamp(0, 255);
        }

        // ── Water ───────────────────────────────────────────────────────
        // Rain that the air does not drink back runs down the rivers
        // (`Geology::down`), highest cell first. A cell a river runs
        // through drinks from the river too, up to all the air can take.
        let mut drunk = vec![0i32; N];
        let mut river = vec![0i64; N];
        let mut inflow = vec![0i64; N];
        let mut water = WaterBook::default();
        // (The water as it stands once the rain has had its way: a closed
        // basin's lake may flood ground the land's own making left dry,
        // and its level.)
        let mut wet = g.water.clone();
        let mut level = g.level.clone();
        let mut seen = vec![false; N];
        for &i in g.order.iter().rev() {
            let i = i as usize;
            if g.water[i] == Water::Sea {
                continue;
            }
            let (fell, could) = (i64::from(rain[i]), i64::from(thirst[i]));
            let have = inflow[i] + fell;
            water.rain += fell;
            let down = g.down[i];
            let (gone, out) = match g.water[i] {
                Water::Land => {
                    // (What rain alone gives the air: all of a little, and
                    // no more than its thirst of a lot.)
                    let root = i64::from(isqrt((fell * fell + could * could).min(i64::from(u32::MAX)) as u32)).max(1);
                    let of_rain = fell * could / root;
                    let of_river = if inflow[i] >= STREAM { (could - of_rain).clamp(0, inflow[i]) } else { 0 };
                    water.drunk += of_rain + of_river;
                    (of_rain + of_river, have - of_rain - of_river)
                }
                Water::Lake => {
                    let dried = could.min(have);
                    water.lakes += dried;
                    (dried, have - dried)
                }
                Water::Playa | Water::Sea => {
                    let last = down == NONE || g.water[down as usize] != Water::Playa;
                    if !last {
                        let dried = could.min(have);
                        water.pans += dried;
                        (dried, have - dried)
                    } else {
                        // A closed basin's last pan. All that reaches it the
                        // air must take, over the water's own face: what one
                        // cell cannot dry floods the hollow round it, lowest
                        // ground first, each flooded cell drying as much as
                        // its air can take of open water, until the lake's
                        // face dries all that comes in (a closed lake: the
                        // Dead Sea's, Lake Eyre's balance) - or until it
                        // reaches the hollow's rim (the next lowest ground
                        // lies under its level) and the rest spills out down
                        // the basin's outlet.
                        let mut left = have;
                        let mut dried = 0i64;
                        let mut lake_at = g.height(i);
                        let mut flooded: Vec<usize> = Vec::new();
                        let mut heap = std::collections::BinaryHeap::new();
                        heap.push(std::cmp::Reverse((g.height(i), i)));
                        seen[i] = true;
                        while let Some(std::cmp::Reverse((h, c))) = heap.pop() {
                            if h < lake_at || (c != i && wet[c] == Water::Sea) {
                                break; // the rim: the water spills out here
                            }
                            lake_at = lake_at.max(h);
                            let room = if c == i { could } else { (i64::from(thirst[c]) - i64::from(drunk[c])).max(0) };
                            let take = room.min(left);
                            if c != i {
                                drunk[c] += take as i32;
                            }
                            dried += take;
                            left -= take;
                            flooded.push(c);
                            if left == 0 {
                                break;
                            }
                            let (x, y) = xy(c);
                            for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                                if inside(x + dx, y + dy) {
                                    let j = at(x + dx, y + dy);
                                    if !seen[j] {
                                        seen[j] = true;
                                        heap.push(std::cmp::Reverse((g.height(j), j)));
                                    }
                                }
                            }
                        }
                        for c in flooded {
                            // (A pan under the lake is lake bed now.)
                            if wet[c] == Water::Land || wet[c] == Water::Playa {
                                wet[c] = Water::Lake;
                            }
                            level[c] = lake_at;
                        }
                        water.pans += dried;
                        // (Its own share; the flooded cells' shares are in
                        // their own drunk.)
                        (could.min(dried), left)
                    }
                }
            };
            drunk[i] = gone.min(i64::from(i32::MAX)) as i32;
            river[i] = out;
            if down == NONE {
                water.off_map += out;
            } else if g.water[down as usize] == Water::Sea {
                water.to_sea += out;
            } else {
                inflow[down as usize] += out;
            }
        }

        // (From here the land is what the water left dry.)
        let land = |i: usize| wet[i] == Water::Land;
        // How far down the water lies. In open rock the water that soaks in
        // stands as a mound over the level it drains to (the sea, a lake,
        // a river), the higher the more soaks in and the tighter the rock
        // (Dupuit: h = d sqrt(W / K), d the distance to that level). Over
        // the sea the fresh water floats on salt water in the rock, sinking
        // forty metres under the sea for each it stands over it (Ghyben-
        // Herzberg: densities 1.000 and 1.025), and the whole lens carries
        // it: h = d sqrt(W / 41 K). (So young lava islands keep their water
        // a few metres over the sea, Hawaii's 1-15 m, however wet; tight
        // rock is full to the ground.) The table lies at the ground or below
        // it. (d to the nearest such level across the cells; the cell taken
        // as a divide, so it is the mound's top: an upper bound.)
        // (And how far each cell stands over the stream it drains to, for
        // the marshes: low, flat and wet.)
        let mut base = vec![0i32; N];
        for &i in &g.order {
            let i = i as usize;
            let down = g.down[i];
            let stream = !land(i) || inflow[i] >= STREAM || down == NONE;
            base[i] = if stream { g.level[i] } else { base[down as usize].min(g.height(i)) };
        }
        let mut dist = vec![i32::MAX; N];
        let mut floor = vec![0i32; N];
        let mut on_sea = vec![false; N];
        let mut queue = std::collections::VecDeque::new();
        // (A lake on open rock - young lava, 1e-3 m/s, some 86 m a day under a
        // unit gradient - cannot hold its water over the ground water: it
        // soaks away to the table under it (a volcano's summit holds a lake
        // only where its floor reaches the ground water: Kilauea's
        // Halemaumau, dry at 85 m deep, met it ~500 m down in 2019). So it is
        // no level the ground water stands on: its cells take the mound's
        // table as land does. Its water budget is the lake's as before -
        // the books unchanged; what would soak through is not followed here.)
        let young_at = |i: usize| g.cols[i].last().is_some_and(|u| usize::from(u.age) + 1 >= EPOCHS) || g.born[i] >= 0;
        let open_lake = |i: usize| matches!(wet[i], Water::Lake | Water::Playa) && conductivity(g.top(i), young_at(i)) >= 1e-4;
        // (Open rock has no streams of its own to drain to: what runs on
        // young lava sinks into it. Its water's level is the sea's, or a
        // lake's on tight ground. Water in open rock runs to the lowest
        // level it can reach through it: so first the sea, through all the
        // open rock joined to it; then every other cell to its nearest
        // water.)
        let open_rock = |i: usize| (land(i) || open_lake(i)) && conductivity(g.top(i), young_at(i)) >= 1e-4;
        // (Each cell's way to its level: the cell it was reached from, and
        // the order they were reached in.)
        let mut toward = vec![usize::MAX; N];
        let mut reached: Vec<usize> = Vec::with_capacity(N);
        for pass in 0..2 {
            for i in 0..N {
                if !land(i) && !open_lake(i) && (pass == 1 || wet[i] == Water::Sea) {
                    if pass == 0 {
                        reached.push(i);
                    } else if wet[i] != Water::Sea {
                        reached.push(i);
                    }
                    dist[i] = 0;
                    floor[i] = level[i];
                    on_sea[i] = wet[i] == Water::Sea;
                    queue.push_back(i);
                }
            }
            while let Some(i) = queue.pop_front() {
                let (x, y) = xy(i);
                for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                    if !inside(x + dx, y + dy) {
                        continue;
                    }
                    let j = at(x + dx, y + dy);
                    if dist[j] == i32::MAX && (pass == 1 || open_rock(j)) {
                        dist[j] = dist[i] + 1;
                        floor[j] = floor[i];
                        on_sea[j] = on_sea[i];
                        toward[j] = i;
                        reached.push(j);
                        queue.push_back(j);
                    }
                }
            }
        }
        // In open rock the water that soaks in flows down that way to its
        // level, and each cell passes on all that soaked in above it as well
        // as its own: the flow through a kilometre of width, m3/s. (Water
        // reaching tight rock goes to that rock's streams, not on through
        // the lens.) Then the lens stands on its level as Dupuit's
        // unconfined flow with that flow: q = K t dh/dx, the thickness t
        // the head h over a lake or river, 41 h over the sea (Ghyben-
        // Herzberg: 40 m of fresh water under the sea for each over it), so
        // h^2 rises by 2 q dx / (41 K) a cell. A coast under wet uplands
        // carries the uplands' water: Kona's 250 mm-a-year shore lets out 8
        // m3 a metre a day, 20-60% fresh, fed from rain of ~1 m a year at
        // 600-1800 m (Waters 2015, UH SOEST thesis, after Engott 2011 and
        // Giambelluca et al. 2013). (Before: each cell's mound from its own
        // rain alone, h = d sqrt(W / 41 K).)
        let open = |i: usize| (land(i) || open_lake(i)) && dist[i] > 0 && conductivity(g.top(i), young_at(i)) >= 1e-4;
        let mut through = vec![0f64; N];
        for &i in reached.iter().rev() {
            if !open(i) {
                continue;
            }
            through[i] += f64::from((rain[i] - drunk[i]).max(0)) / 1000.0 / 31_557_600.0 * 1.0e6;
            let p = toward[i];
            if p != usize::MAX && open(p) {
                through[p] += through[i];
            }
        }
        let mut lens = vec![0f64; N];
        for &i in &reached {
            if !open(i) {
                continue;
            }
            let k = conductivity(g.top(i), young_at(i)) * if on_sea[i] { 41.0 } else { 1.0 };
            let p = toward[i];
            let below = if p != usize::MAX && open(p) { lens[p] } else { 0.0 };
            lens[i] = (below * below + 2.0 * (through[i] / 1000.0) * 1000.0 / k).sqrt();
        }
        let mut table = vec![0i32; N];
        for i in 0..N {
            if (!land(i) && !open_lake(i)) || dist[i] == 0 {
                continue;
            }
            let (x, y) = xy(i);
            let young = young_at(i);
            let k_rock = conductivity(g.top(i), young);
            // Rock that holds its water is cut by streams every few hundred
            // metres or a kilometre, far smaller than the rivers counted
            // here, and its water moves to those: there the table lies some
            // share of the height over the stream it drains to, deepest in
            // dry country. (The mound rule holds where the rock is so open
            // that streams are few and the water goes to the sea or a great
            // river: young lava, 1e-3 m/s.)
            if k_rock < 1e-4 {
                let stands = (g.height(i) - base[i]).max(0);
                let wet = if thirst[i] > 0 { rain[i] * 100 / thirst[i] } else { 500 };
                // (In karst the water runs off down its caves to the springs
                // at the river, and the table lies near flat at the river's
                // level: a dry zone tens to hundreds of metres thick over it
                // - Palmer 1991; Ford & Williams 2007, Karst Hydrogeology
                // and Geomorphology, ch. 5. Karst as `karst` below: lime at
                // the top, or 50 m of it in the top 150.)
                let karst = lime(g.top(i)) || g.thick_of(i, &[Rock::Limestone, Rock::Chalk, Rock::Marble], 150) >= 50;
                let share = if karst { 100 } else { (110 - 85 * wet / 100).clamp(25, 100) * if porous(g.top(i)) { 130 } else { 80 } / 100 };
                table[i] = (will.sway_over(i64::from(stands * share / 100), Thing::Table, x, y, 0) as i32).clamp(0, 3000);
                continue;
            }
            let mound = lens[i];
            // (The will sways the mound, as it sways the rock's openness and
            // the rain: the water never under its level.)
            let mound = will.sway_over(mound.min(10_000.0) as i64, Thing::Table, x, y, 0) as i32;
            let water = floor[i] + mound.max(0);
            table[i] = (g.height(i) - water).clamp(0, 3000);
        }

        // ── Soil ────────────────────────────────────────────────────────
        let mut soil = vec![Soil::Bare; N];
        let mut earth = vec![0i32; N];
        let mut rich = vec![0i32; N];
        // A live volcano's face: each cell's years since its last flow and
        // its years to a closed canopy (none: -1).
        let mut face = vec![(-1i32, 0i32); N];
        let young_top = |i: usize| g.cols[i].last().is_some_and(|u| usize::from(u.age) + 1 >= EPOCHS);
        for i in (0..N).filter(|&i| land(i)) {
            let (x, y) = xy(i);
            let top = g.top(i);
            let young = g.cols[i].last().is_some_and(|u| usize::from(u.age) + 5 >= EPOCHS);
            let wet = if thirst[i] > 0 { rain[i] * 100 / thirst[i] } else { 500 };
            let warmest = warm[i] + swing[i];
            let frozen = above(i) >= air.snow || warmest <= 0;
            let mut kind = if frozen || steep[i] > 350 {
                Soil::Bare
            } else if top == Rock::Peat {
                Soil::Peat
            } else if top == Rock::Salt {
                Soil::Salt
            } else if warm[i] < -20 {
                Soil::Frost
            } else if inflow[i] >= 10 * STREAM && steep[i] <= 15 {
                Soil::Silt
            } else if matches!(top, Rock::Tuff | Rock::Basalt) && young {
                Soil::Ash
            } else {
                match top {
                    Rock::Sandstone | Rock::Quartzite => Soil::Sand,
                    Rock::Granite | Rock::Gneiss | Rock::Schist | Rock::Breccia => Soil::Loam,
                    Rock::Limestone | Rock::Chalk | Rock::Marble => Soil::Lime,
                    _ => Soil::Clay,
                }
            };
            // One time in thirty the will lays a pocket of other ground.
            if matches!(kind, Soil::Sand | Soil::Loam | Soil::Clay | Soil::Lime) && will.strays(Thing::Soil, x, y) {
                kind = [Soil::Sand, Soil::Loam, Soil::Clay][(will.lot(Thing::Soil, x, y) % 3) as usize];
            }
            // Soil is rock rotted where it lies: deeper on soft rock, in
            // the wet and the warm, and thinner the steeper the ground it
            // must cling to. How the warmth speeds it: as the rock's own
            // weathering, e^(-Ea / kT), basalt's Ea in the field 0.4-0.5 eV
            // (lab silicates 0.4-0.9; as Anderson-Teixeira, Vitousek &
            // Brown 2008, PNAS 105:228, give them) - at its middle, 0.45 eV,
            // each month's own warmth, none while frozen, against 15 C's
            // (the old rule's middle). (Before: in step with the warmth,
            // tenfold from 3 to 30 C - mine; this is 5.4-fold.)
            let speed: f64 = MONTHS
                .iter()
                .map(|m| {
                    let t = (warm[i] + swing[i] * m / 1000).min(350);
                    if t <= 0 { 0.0 } else { (0.45 / 8.617e-5 * (1.0 / 288.15 - 1.0 / (273.15 + f64::from(t) / 10.0))).exp() }
                })
                .sum::<f64>()
                / 12.0;
            let rotted = (f64::from(12 * top.soft() * wet.clamp(20, 150) / 100) * speed) as i32 * 100 / (100 + steep[i] / 2);
            let deep = match kind {
                Soil::Bare => 0,
                Soil::Peat => 100 + (g.thick_of(i, &[Rock::Peat], 40) * 100).min(400),
                Soil::Salt => 10,
                Soil::Silt => rotted + 150,
                Soil::Ash => rotted * 13 / 10,
                Soil::Frost => rotted / 2,
                _ => rotted,
            };
            earth[i] = (will.sway_over(i64::from(deep), Thing::Soil, x, y, 1) as i32).clamp(0, 2000);
            // A volcano erupting now keeps paving its own face: Kilauea's
            // is some 70% younger than 500 years and 90% younger than 1100
            // (Holcomb 1987), a spot's age since its last flow running as
            // e^(-t / 450 y). So a cell of the live lava within 30 km of a
            // live vent draws its last flow's age from that spread, and
            // grows by it and by its rain as Hawaii's lava chronosequences
            // do: bare rock until the first plants, scrub on ash until the
            // canopy closes (150 years at 3000 mm of rain, 1500 at 1000, in
            // Hilo's warmth; slower in the cold, `slower_by_cold`). In
            // the wet rainforest "a lichen, Stereocaulon vulcani, becomes
            // obvious in four years" and "seed plants now arrive early,
            // commonly after 4 yr, with the endemic Metrosideros ... among
            // the first", a juvenile open stand at 50-100 yr (Mueller-Dombois
            // & Boehmer 2013, Biogeosciences 10:5171); "a forest can develop
            // in wet regions in less than 150 years", more slowly where dry
            // (USGS Volcano Watch, 21 Jan 1999). So bare for 4/150 of the
            // years to a canopy (before: three tenths - mine), scrub on ash
            // until the canopy closes, then what the climate grows, on the
            // soil the flow has weathered to (a tenth of a millimetre a
            // year where it is wet). The living-land page plays the same
            // spread out as flows down the volcano's face, tile by tile.
            let on_face = young_top(i)
                && g
                    .vents
                    .iter()
                    .filter(|v| usize::from(v.epoch) + 1 == EPOCHS)
                    .any(|v| (v.at.0 - x).pow(2) + (v.at.1 - y).pow(2) <= FACE_KM * FACE_KM);
            if on_face {
                let years = flow_years(will.lot(Thing::Soil, y * 4096 + x, 4111) % 1000);
                let canopy = (f64::from(canopy_years(rain[i])) * slower_by_cold(warm[i])).min(1.0e9) as i32;
                face[i] = (years, canopy);
                // (Grown over or bare by the measured share: this cell's
                // own lot against it.)
                let grown = f64::from(will.lot(Thing::Soil, y * 4096 + x, 4112) % 1000) / 1000.0 < young_cover(years, canopy);
                if !grown {
                    kind = Soil::Bare;
                    earth[i] = 0;
                } else if kind == Soil::Bare {
                    earth[i] = 0;
                } else {
                    kind = Soil::Ash;
                    // (Its soil builds as its life does, slower in the cold:
                    // soil C, N and P on Mauna Loa's flows accumulate with
                    // e > 1.3-2.6 eV, all of it at 1.8 (Anderson-Teixeira et
                    // al. 2008) - the same factor as the canopy's. The tenth
                    // of a millimetre a year in Hilo's warm wet is mine.)
                    earth[i] = earth[i].min((f64::from(years * rain[i] / 250_000) / slower_by_cold(warm[i])) as i32).max(1);
                }
            } else if earth[i] < 6 {
                kind = Soil::Bare;
                earth[i] = 0;
            }
            soil[i] = kind;
            // What it can feed: by what its rock is made of, more where a
            // river or a volcano renews it, less where the rain has long
            // washed it or nothing rots.
            let of_kind = match kind {
                Soil::Bare => 0,
                Soil::Silt => 150,
                Soil::Ash => 140,
                Soil::Sand => 80,
                Soil::Frost => 60,
                Soil::Peat => 50,
                Soil::Salt => 10,
                _ => 100,
            };
            let washed = if wet > 150 && warm[i] > 200 {
                60
            } else if wet > 100 {
                85
            } else {
                100
            };
            let fed = feeds(top).max(if kind == Soil::Peat { 40 } else { 0 });
            rich[i] = (will.sway_over(i64::from(fed * of_kind / 100 * washed / 100), Thing::Richness, x, y, 0) as i32).clamp(0, 100);
        }

        // ── Growth and cover ────────────────────────────────────────────
        let mut growth = vec![0i32; N];
        let mut cover = vec![Cover::DeepSea; N];
        for i in 0..N {
            let (x, y) = xy(i);
            let by_warmth = grows_by_warmth(warm[i]);
            let depth = (level[i] - g.height(i)).max(0);
            if !land(i) {
                // In water growth goes by the warmth and by how shallow it
                // is: light reaches the bed of a shallow sea.
                let (kind, grows) = match wet[i] {
                    Water::Lake => (Cover::Lake, 400),
                    Water::Playa => (Cover::SaltPan, 5),
                    _ if depth > 200 => (Cover::DeepSea, 120),
                    _ if warm[i] >= 200 && depth <= 60 && lime(g.top(i)) => (Cover::Reef, 1500),
                    _ => (Cover::Shelf, 350),
                };
                cover[i] = kind;
                growth[i] = will.sway_over(i64::from(grows * by_warmth / 1846), Thing::Growth, x, y, 0) as i32;
                continue;
            }
            // The water a cell's growth has: its rain, and what it drinks
            // from a river running through it.
            let wet_mm = rain[i].max(drunk[i]);
            let wet = if thirst[i] > 0 { wet_mm * 100 / thirst[i] } else { 500 };
            let warmest = warm[i] + swing[i];
            let stands = (g.height(i) - base[i]).max(0);
            let mut kind = if above(i) >= air.snow || warmest <= 0 {
                Cover::Ice
            } else if soil[i] == Soil::Bare {
                Cover::BareRock
            } else if face[i].0 >= 0 && face[i].0 < face[i].1 {
                Cover::Scrub
            } else if soil[i] == Soil::Salt {
                Cover::SaltPan
            } else if soil[i] == Soil::Peat {
                Cover::Bog
            } else if stands <= 2 && steep[i] <= 4 && wet >= 70 {
                Cover::Marsh
            } else if warmest < 100 {
                // No tree grows where the warmest month is under ten
                // degrees.
                Cover::Tundra
            } else if warm[i] < 30 {
                if wet >= 50 { Cover::Taiga } else { Cover::Steppe }
            } else if warm[i] < 200 {
                match wet {
                    ..20 => Cover::Desert,
                    20..45 => Cover::Steppe,
                    45..65 => Cover::Scrub,
                    65..90 => Cover::Woodland,
                    _ if wet >= 180 && rain[i] >= 1800 => Cover::RainForest,
                    _ => Cover::Forest,
                }
            } else {
                match wet {
                    ..20 => Cover::Desert,
                    20..45 => Cover::Scrub,
                    45..80 => Cover::Savanna,
                    80..130 => Cover::DryForest,
                    _ => Cover::Jungle,
                }
            };
            // One time in thirty the will grows what the next country
            // over would: a step wetter or a step drier, by its own lot.
            const LADDER: [Cover; 6] = [Cover::Desert, Cover::Steppe, Cover::Scrub, Cover::Woodland, Cover::Forest, Cover::RainForest];
            const WARM_LADDER: [Cover; 5] = [Cover::Desert, Cover::Scrub, Cover::Savanna, Cover::DryForest, Cover::Jungle];
            if will.strays(Thing::Cover, x, y) {
                let ladder: &[Cover] = if warm[i] < 200 { &LADDER } else { &WARM_LADDER };
                if let Some(k) = ladder.iter().position(|c| *c == kind) {
                    let step = if will.lot(Thing::Cover, x, y) % 2 == 0 { k.saturating_sub(1) } else { (k + 1).min(ladder.len() - 1) };
                    kind = ladder[step];
                }
            }
            cover[i] = kind;
            let grows = match kind {
                Cover::Ice => 0,
                Cover::BareRock | Cover::SaltPan => 10,
                _ => {
                    let lawful = by_warmth.min(grows_by_water(wet_mm));
                    let by_soil = 60 + rich[i] * 2 / 5;
                    let by_depth = if earth[i] >= 50 { 100 } else { 40 + earth[i] * 6 / 5 };
                    lawful * by_soil / 100 * by_depth / 100
                }
            };
            growth[i] = (will.sway_over(i64::from(grows), Thing::Growth, x, y, 0) as i32).clamp(0, 4000);
        }

        // ── Where the growth goes, and what goes under ground ───────────
        let mut book = GrowthBook { light: SUN_MJ * g.sky.home.flux / 1000 * N as i64, ..GrowthBook::default() };
        let mut hot = vec![0i32; N];
        let mut seep = vec![0i64; N];
        let mut pass = vec![0i32; N];
        let mut roots = vec![0i32; N];
        let mut chem = vec![0i32; N];
        let mut melt = vec![false; N];
        for i in 0..N {
            let (x, y) = xy(i);
            let top = g.top(i);
            let grown = i64::from(growth[i]) * GROWTH_MJ;
            // Water going down takes growth with it: most where the rock
            // is lime and full of holes, least where it is tight. And it
            // is laid layer by layer on the way, so many parts in a
            // thousand passing each layer.
            let karst = lime(top) || g.thick_of(i, &[Rock::Limestone, Rock::Chalk, Rock::Marble], 150) >= 50;
            let (goes, passes) = if !land(i) {
                (5, 670)
            } else if karst {
                (30, 920)
            } else if porous(top) {
                (8, 846)
            } else {
                (2, 670)
            };
            let ran = if rain[i] > 0 { (rain[i] - drunk[i].min(rain[i])) * 100 / rain[i] } else { 0 };
            let under = will.sway_over(grown * goes / 1000 * i64::from(50 + ran / 2) / 100, Thing::Deep, x, y, 0).clamp(0, grown);
            let buried = match cover[i] {
                Cover::Bog => grown * 5 / 100,
                Cover::Marsh => grown * 2 / 100,
                _ => 0,
            };
            let washed = if land(i) { (grown - under - buried) * i64::from(ran) / 100 / 50 } else { 0 };
            book.grown += grown;
            book.under += under;
            book.buried += buried;
            book.washed += washed;
            book.eaten += grown - under - buried - washed;
            seep[i] = under;
            pass[i] = passes;
            roots[i] = cover[i].roots().min(table[i].max(1));
            // How fast the rock warms going down: slowly in an old cold
            // shield, faster under sea floor and where the crust has been
            // pulled thin, and fastest beside melt that has not long
            // stopped rising.
            let crust = match g.crust(i) {
                Crust::Craton => 70,
                Crust::Terrane => 100,
                Crust::Ocean => 115,
            };
            let mut near = 0;
            let fresh = |epoch: u8| (i32::from(epoch) + 1).pow(2) * 100 / (EPOCHS as i32).pow(2);
            for (at_melt, epoch) in g.plutons.iter().map(|p| (p.at, p.epoch)).chain(g.vents.iter().map(|v| (v.at, v.epoch))) {
                let d = isqrt(((x - at_melt.0).pow(2) + (y - at_melt.1).pow(2)) as u32);
                if d < 10 {
                    near = near.max((10 - d) * 10 * fresh(epoch) / 100);
                }
            }
            melt[i] = near >= 40;
            let felt = air.hot * (crust + near + g.stretch[i].min(1200) / 20) / 100;
            hot[i] = (will.sway_over(i64::from(felt), Thing::Deep, x, y, 1) as i32).clamp(60, 2000);
            // What the rock itself gives a layer to live on: a ten
            // thousandth part of the deep's heat coming up through it, as
            // the work of water on rock. Thousands of joules a year.
            chem[i] = (2750 * hot[i] / 250).clamp(0, 60_000);
        }

        Ecology { seed: g.seed, air, warm, swing, months, rain, thirst, drunk, river, wind, table, soil, earth, rich, growth, cover, hot, seep, pass, roots, chem, melt, water, waters: wet, levels: level, book }
    }

    /// What a cell sends down to the layers under it.
    pub fn under(&self, g: &Geology, i: usize) -> Under {
        Under {
            warm: self.warm[i],
            hot: self.hot[i],
            table: self.table[i],
            seep: self.seep[i],
            pass: self.pass[i],
            roots: self.roots[i],
            chem: self.chem[i],
            shear: g.shear[i].clamp(0, 255),
            sea: self.waters[i] == Water::Sea,
            melt: self.melt[i],
        }
    }

    /// What a strata layer under a tile is like.
    pub fn deep(&self, g: &Geology, x: i32, y: i32, layer: u16) -> Deep {
        let i = at(x.clamp(0, W - 1), y.clamp(0, H - 1));
        deep(&self.under(g, i), g.rock_of_layer(x, y, layer), layer, self.air.pull)
    }
}

/// What the layers under a cell are given from above and below.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Under {
    /// The year's warmth at the surface, tenths of a degree.
    pub warm: i32,
    /// How fast the rock warms going down, tenths of a degree a kilometre.
    pub hot: i32,
    /// How far down the water lies, metres.
    pub table: i32,
    /// What the water carries down in a year, millions of joules, and how
    /// many parts in a thousand of it pass each layer.
    pub seep: i64,
    pub pass: i32,
    /// How deep roots go, metres.
    pub roots: i32,
    /// What the rock gives each layer, thousands of joules a year.
    pub chem: i32,
    /// How broken the rock is by a seam where plates slide.
    pub shear: i32,
    /// Under the sea; beside young melt.
    pub sea: bool,
    pub melt: bool,
}

/// What stands in a layer's open rock.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Wet {
    Dry,
    /// Under the water's level in rock that holds it tight: damp walls,
    /// no standing water.
    Sealed,
    Flooded,
    Brine,
    Steam,
}

/// What there is to breathe.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Breath {
    Fresh,
    Stale,
    /// The gas of coal and peat: it burns.
    Firedamp,
    /// The breath of melt: it chokes.
    Sulphur,
    /// Under water.
    None,
}

/// The kind of place a layer is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Zone {
    /// As deep as roots go.
    Roots,
    /// Dry open rock.
    Cave,
    /// Lime rock eaten into halls by water.
    Karst,
    /// Open rock under water: rivers and lakes with no sky.
    Blackwater,
    /// Rock full of water, with no room to stand.
    Aquifer,
    Brine,
    /// Coal, peat, or rock beside melt: what burns.
    Ember,
    /// Too warm for anything from the surface, not for what lives on
    /// hot water and rock.
    Hotrock,
    /// Rock with nothing open in it and nothing moving.
    Tight,
    /// Hotter than anything can live.
    Dead,
}

pub const ZONES: [Zone; 10] = [Zone::Roots, Zone::Cave, Zone::Karst, Zone::Blackwater, Zone::Aquifer, Zone::Brine, Zone::Ember, Zone::Hotrock, Zone::Tight, Zone::Dead];

impl Zone {
    pub fn name(self) -> &'static str {
        match self {
            Zone::Roots => "roots",
            Zone::Cave => "dry cave",
            Zone::Karst => "karst halls",
            Zone::Blackwater => "blackwater",
            Zone::Aquifer => "water-rock",
            Zone::Brine => "brine",
            Zone::Ember => "ember",
            Zone::Hotrock => "hot rock",
            Zone::Tight => "tight rock",
            Zone::Dead => "dead heat",
        }
    }
}

/// One strata layer under one cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Deep {
    pub rock: Rock,
    /// Tenths of a degree above freezing.
    pub warm: i32,
    pub wet: Wet,
    /// How much of the layer stands open, in a hundred.
    pub open: i32,
    pub air: Breath,
    /// What reaches the layer to live on in a year, thousands of joules
    /// under the whole square kilometre.
    pub food: i64,
    pub zone: Zone,
}

/// So many parts in a million of what goes under ground are still going
/// after so many layers.
fn still_going(pass: i32, layers: u32) -> i64 {
    let (mut out, mut p, mut n) = (1_000_000i64, i64::from(pass) * 1000, layers);
    while n > 0 {
        if n & 1 == 1 {
            out = out * p / 1_000_000;
        }
        p = p * p / 1_000_000;
        n >>= 1;
    }
    out
}

/// What the water going down lays in one layer in a year, thousands of
/// joules: of what is still going when it gets there, the part that does
/// not pass. Layer by layer it adds up to all that went under.
pub fn laid(u: &Under, layer: u16) -> i64 {
    u.seep * 1000 * still_going(u.pass, u32::from(layer)) / 1_000_000 * i64::from(1000 - u.pass) / 1000
}

/// What a strata layer is like: from what the cell above gives it, the
/// rock it is cut in, how deep it lies, and the world's pull.
pub fn deep(u: &Under, rock: Rock, layer: u16, pull: i32) -> Deep {
    let depth = i32::from(layer) * LAYER_M;
    let warm = u.warm + u.hot * depth / 1000;
    // How much stands open. Lime rock is eaten out most where the water's
    // level lies in it; young lava holds tubes near the top; a seam breaks
    // the rock along it; and the weight of the rock above closes
    // everything with depth, sooner on a heavy world.
    let mut open = match rock {
        Rock::Limestone | Rock::Chalk | Rock::Marble => 10,
        Rock::Breccia => 8,
        Rock::Salt | Rock::Basalt | Rock::Tuff => 6,
        Rock::Sandstone => 5,
        Rock::Coal | Rock::Peat => 3,
        _ => 2,
    };
    if lime(rock) && (depth - u.table).abs() <= 150 {
        open += 25 * (150 - (depth - u.table).abs()) / 150;
    }
    if rock == Rock::Basalt && depth <= 100 {
        open += 8;
    }
    open += u.shear / 16;
    let closes = 3000 * 1000 / pull.max(100);
    let open = open * closes / (closes + depth);

    let wet = if warm >= 3740 {
        Wet::Steam
    } else if depth < u.table {
        Wet::Dry
    } else if rock == Rock::Salt || u.sea || depth >= 3000 {
        Wet::Brine
    } else if porous(rock) || open >= 4 {
        Wet::Flooded
    } else {
        Wet::Sealed
    };
    let air = if matches!(wet, Wet::Flooded | Wet::Brine | Wet::Steam) {
        Breath::None
    } else if matches!(rock, Rock::Coal | Rock::Peat) {
        Breath::Firedamp
    } else if u.melt && warm >= 600 {
        Breath::Sulphur
    } else if wet == Wet::Dry && (depth <= 300 || open >= 8) {
        Breath::Fresh
    } else {
        Breath::Stale
    };
    // Food: what the water above carried this far and lays here, and what
    // the rock itself gives (most where there is iron to rust or old
    // growth to eat).
    let laid = laid(u, layer);
    let of_rock = i64::from(u.chem)
        * match rock {
            Rock::Coal | Rock::Peat => 40,
            Rock::Basalt | Rock::Seafloor | Rock::Ironstone => 5,
            Rock::Shale | Rock::Slate => 3,
            _ => 1,
        };
    let food = laid + if rock == Rock::Salt { of_rock / 5 } else { of_rock };

    let zone = if warm >= TOO_HOT {
        Zone::Dead
    } else if matches!(rock, Rock::Coal | Rock::Peat) || (u.melt && warm >= 600) {
        Zone::Ember
    } else if wet == Wet::Brine {
        Zone::Brine
    } else if wet == Wet::Dry && depth <= u.roots {
        Zone::Roots
    } else if warm >= 450 {
        Zone::Hotrock
    } else if wet == Wet::Flooded {
        if open >= 8 { Zone::Blackwater } else { Zone::Aquifer }
    } else if wet == Wet::Dry && lime(rock) && open >= 12 {
        Zone::Karst
    } else if wet == Wet::Dry && open >= 4 {
        Zone::Cave
    } else {
        Zone::Tight
    };
    Deep { rock, warm, wet, open, air, food, zone }
}

#[cfg(test)]
#[path = "../../tests/world/ecology__tests.rs"]
mod tests;
