//! What moves in the rock: oil, natural gas, ice that holds gas, water
//! fresh and salt and hot, and the caves water opens. All of it from the
//! locked settings' own beds, their warmth and the water going down.
//!
//! **Oil and gas.** The dead laid in a bed (shale, coal, peat; a little in
//! chalk and lime) are its kerogen. Shallow and cool, microbes turn a
//! part of it to gas (marsh gas, the gas of coal beds). Buried long and
//! warm enough, heat cooks it: shale to oil, coal to gas, and oil cooked
//! on to gas (Lopatin's time-temperature index: the cooking doubles every
//! ten degrees). A part stays in its bed (gas and oil held in the shale
//! itself); the rest is driven out and rises. It rises through rock that
//! lets it until it meets a seal (shale, salt, slate, coal); under a seal
//! it runs up the bed it is in, cell to cell, to where that bed lies
//! highest: a trap. A trap holds as much as the bed's pores, gas on top;
//! more spills on along the bed, or through a seal too thin or too broken
//! to hold. What reaches the surface seeps out (tar and burning gas on
//! land, bubbles under water), unless the ground is cold enough to lock
//! gas into ice (under deep cold sea, and in frozen ground).
//!
//! **Water.** Every bed that lets water through is an aquifer: fresh
//! where rain goes down to it, brine where salt lies near or it is deep,
//! sea water under the sea. Where the rock is hot and broken, water goes
//! deep and comes up warm: hot springs, and geysers where it boils.
//! (The aquifers are **deprecated**: they disagree with the realm's own
//! water, and only the geology atlas reads them; the ground's water is
//! `makeup::Makeup::water_at`. The springs, fumaroles and caves stand.)
//!
//! **Caves.** Water going down dissolves the beds that dissolve (lime,
//! chalk, marble, salt) near the water table, and faster where the
//! ground's plants make it sour; where oil and gas rise into lime, their
//! sour gas dissolves it from below.
//!
//! The book, held exactly by the tests: all that cooked = what stays in
//! the source beds + what lies trapped + what locked into ice + what
//! seeped out.

use super::geology::{Rock, Water, EPOCHS, H, N, W};
use super::settings::Settings;
use super::ecology::Soil;

/// Myriad years an epoch lasts (millions of years: 20).
pub const EPOCH_MYR: i64 = 20;
/// Gas the soil's microbes eat under a cell over the world's time, kt.
pub const MICROBES_KT: i64 = 2000;
/// The world's cells a side for neighbours.
const AROUND: [(i32, i32); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)];

/// The dead in a rock, parts in a thousand of its weight.
pub fn kerogen_of(r: Rock) -> i64 {
    match r {
        Rock::Shale => 25,
        Rock::Coal => 650,
        Rock::Peat => 450,
        Rock::Chalk | Rock::Limestone => 4,
        _ => 0,
    }
}

/// How much of a rock stands open (pores and cracks), parts in a thousand.
pub fn pores_of(r: Rock) -> i64 {
    match r {
        Rock::Sandstone => 200,
        Rock::Tuff => 220,
        Rock::Chalk => 250,
        Rock::Breccia => 150,
        Rock::Limestone => 110,
        Rock::Ironstone => 90,
        Rock::Basalt => 70,
        Rock::Seafloor => 60,
        Rock::Shale => 60,
        Rock::Coal => 40,
        Rock::Peat => 500,
        Rock::Quartzite | Rock::Marble => 15,
        _ => 10,
    }
}

/// A rock oil, gas and water move through freely.
pub fn carries(r: Rock) -> bool {
    matches!(r, Rock::Sandstone | Rock::Tuff | Rock::Chalk | Rock::Breccia | Rock::Limestone | Rock::Ironstone | Rock::Basalt | Rock::Seafloor)
}

/// A rock that holds them back.
pub fn seals(r: Rock) -> bool {
    matches!(r, Rock::Shale | Rock::Salt | Rock::Slate | Rock::Coal)
}

/// How fast water dissolves a rock, in a hundred (salt the fastest).
pub fn dissolves(r: Rock) -> i64 {
    match r {
        Rock::Salt => 100,
        Rock::Limestone => 12,
        Rock::Chalk => 10,
        Rock::Marble => 6,
        _ => 0,
    }
}

/// A trap: oil and gas held in one bed under one cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Trap {
    pub at: (i32, i32),
    /// The bed (its place in the cell's column, oldest first), its rock,
    /// and how deep its top lies, metres.
    pub bed: usize,
    pub rock: Rock,
    pub depth: i32,
    /// Thousands of tonnes.
    pub oil: i64,
    pub gas: i64,
}

/// What came out at one cell, thousands of tonnes over the world's time.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Seep {
    pub oil: i64,
    pub gas: i64,
}

/// What water a bed holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Brine {
    Fresh,
    Salt,
    Sea,
}

/// **Deprecated** (MAKEUP v3's finding): these aquifers are the settings' own water, a bed at a time from `Settings::under`'s
/// table, and they disagree with the realm's water (the chemistry realm's table and the ground-water book spread into the voxels,
/// closing per column). Nothing in the game reads them: only `examples/geology_atlas.rs` does. For the water in the ground ask
/// `makeup::Makeup::water_at` (a voxel's saturation, water level and depth to the table, what its pores hold, its porosity and
/// permeability and the water's chemistry), `Makeup::springs` and `Makeup::well_at`. Kept until the atlas is moved over; do not build on them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Aquifer {
    pub bed: usize,
    pub rock: Rock,
    pub depth: i32,
    /// Water held, megalitres (thousands of cubic metres) under the cell.
    pub water: i64,
    pub brine: Brine,
    /// Its warmth, tenths of a degree.
    pub warm: i32,
}

/// A spring of deep water: tenths of a degree, and whether it boils over.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Spring {
    pub at: (i32, i32),
    pub warm: i32,
    pub geyser: bool,
    /// Gas comes up with it (fizzing).
    pub fizz: bool,
}

/// A fumarole: a vent of hot gas in the ground of a live volcano. Tenths
/// of a degree; thousands of tonnes of steam a year; whether the gas is the
/// magma's own (sulphur crusts round it) or ground water boiled by a dike.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fumarole {
    pub at: (i32, i32),
    pub warm: i32,
    pub steam: i64,
    pub sulphur: bool,
}

/// A cave in one bed under one cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cave {
    pub at: (i32, i32),
    pub bed: usize,
    pub rock: Rock,
    pub depth: i32,
    pub thick: i32,
    /// How much of the bed stands open, parts in a thousand.
    pub open: i64,
    /// Under the water table (flooded), dissolved by sour gas from below,
    /// open at the surface (its mouth is a sinkhole or a cave mouth).
    pub flooded: bool,
    pub sour: bool,
    pub mouth: bool,
}

/// The whole of it, and its book (thousands of tonnes).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fluids {
    pub traps: Vec<Trap>,
    /// Per cell, row by row: what came out where its path gathered it (a
    /// bed it ran along, a trap that leaked, a broken seal): seeps; and
    /// what rose straight from its bed spread thin, eaten by the soil's
    /// microbes as it came (`breathed`).
    pub seeps: Vec<Seep>,
    pub breathed: Vec<i64>,
    pub hydrate: Vec<i64>,
    pub kept: Vec<i64>,
    /// **Deprecated**: see [`Aquifer`]; the realm's water is `makeup::Makeup::water_at` (read only by the geology atlas).
    pub aquifers: Vec<Vec<Aquifer>>,
    pub springs: Vec<Spring>,
    pub fumaroles: Vec<Fumarole>,
    pub caves: Vec<Cave>,
    /// All that cooked, kept in source beds, trapped, locked in ice, seeped.
    pub made: i64,
    pub made_oil: i64,
    pub made_gas: i64,
}

impl Fluids {
    /// Made, kept in source beds, trapped, locked in ice, seeped (gathered
    /// and spread thin together).
    pub fn book(&self) -> (i64, i64, i64, i64, i64) {
        let trapped = self.traps.iter().map(|t| t.oil + t.gas).sum();
        let seeped = self.seeps.iter().map(|s| s.oil + s.gas).sum::<i64>() + self.breathed.iter().sum::<i64>();
        (self.made, self.kept.iter().sum(), trapped, self.hydrate.iter().sum(), seeped)
    }

    pub fn seep(&self, x: i32, y: i32) -> Seep {
        self.seeps[cell(x, y)]
    }
}

fn cell(x: i32, y: i32) -> usize {
    (y.clamp(0, H - 1) * W + x.clamp(0, W - 1)) as usize
}

/// Two to the power of a tenth-step (k tenths), in thousandths.
fn pow2_tenths(k: i64) -> i64 {
    const FRAC: [i64; 10] = [1000, 1072, 1149, 1231, 1320, 1414, 1516, 1625, 1741, 1866];
    let (whole, part) = (k.div_euclid(10), k.rem_euclid(10) as usize);
    if whole >= 0 {
        FRAC[part] << whole.min(40)
    } else {
        FRAC[part] >> (-whole).min(62)
    }
}

/// The time-temperature index of a bed, in thousandths: Lopatin's sum, the
/// bed taken as sinking steadily to its depth over the time it has lain. The most it can be is 2^40 x 1.866 (the exponent's
/// cap) x every epoch's years (`EPOCHS x EPOCH_MYR`) / 3, 3.3 x 10^17: inside an i64 with 28 times to spare, and far past the
/// windows it is read against (`through`), which all end at or before 1.5 x 10^6.
pub fn tti(warm_tenths: i64, myr: i64) -> i64 {
    // Over a steady sinking the sum is near a third of the time spent at
    // the deepest warmth (the last ten degrees count most).
    pow2_tenths((warm_tenths - 1050).div_euclid(10)) * myr / 3
}

/// Share part of a whole to a fraction given in thousandths.
fn part(of: i64, per: i64) -> i64 {
    of * per.clamp(0, 1000) / 1000
}

/// How far a time-temperature index `t` (thousandths) has got through the
/// window that opens at `from` and is `span` wide: thousandths, 0 before it
/// and 1000 past it. The index is held to the window BEFORE it is scaled:
/// a very hot bed's index runs far past the window (the exponent is capped
/// at 2^40, so `t` reaches 3 x 10^17 where the windows all end at or before
/// 1.5 x 10^6) and `(t - from) * 1000` overflowed an i64 on such beds (seed 22),
/// panicking in a checked build and wrapping to an arbitrary fraction in a
/// release one. Clamping first gives the same fraction wherever the product
/// did fit (the fraction was clamped to 0..=1000 by `part` after) and the
/// right one, a full window, where it did not.
fn through(t: i64, from: i64, span: i64) -> i64 {
    (t - from).clamp(0, span) * 1000 / span
}

struct Column {
    rocks: Vec<Rock>,
    ages: Vec<u8>,
    /// Depth of each bed's top, and its thickness, metres.
    top: Vec<i32>,
    thick: Vec<i32>,
}

fn column(s: &Settings, x: i32, y: i32) -> Column {
    let beds = s.beds(x, y);
    let n = beds.len();
    let mut top = vec![0; n];
    let mut d = 0;
    for k in (0..n).rev() {
        top[k] = d;
        d += i32::from(beds[k].thick);
    }
    Column { rocks: beds.iter().map(|b| b.rock).collect(), ages: beds.iter().map(|b| b.age).collect(), top, thick: beds.iter().map(|b| i32::from(b.thick)).collect() }
}

/// The ground's warmth at the top of the rock, tenths of a degree: the
/// year's warmth on land, cold bottom water under deep sea.
fn ground_warm(s: &Settings, x: i32, y: i32) -> i64 {
    let c = s.cell(x, y);
    let w = i64::from(c.warm);
    if c.water == Water::Sea && i32::from(c.level) - i32::from(c.height) > 200 {
        w.min(40)
    } else {
        w.max(10)
    }
}

/// Warmth so deep under a cell, tenths of a degree.
fn warm_at(s: &Settings, x: i32, y: i32, depth: i32) -> i64 {
    ground_warm(s, x, y) + i64::from(s.under(x, y).hot) * i64::from(depth.max(0)) / 1000
}

/// Gas, kilograms a cubic metre at a depth (by the weight of water above).
fn gas_density(depth: i32) -> i64 {
    (i64::from(depth.max(10)) * 7 / 100).clamp(1, 250)
}

/// What a trap's bed holds, thousands of tonnes of oil (all its pores
/// filled to three fifths), and of gas.
fn room(rock: Rock, thick: i32, depth: i32) -> (i64, i64) {
    let vol = i64::from(thick) * 1_000_000 * pores_of(rock) / 1000 * 6 / 10; // m3
    (vol * 850 / 1_000_000, vol * gas_density(depth) / 1_000_000)
}

/// A bed at so many metres can lock gas into ice: under cold sea a few
/// hundred metres deep, or in frozen ground.
fn locks_ice(s: &Settings, x: i32, y: i32) -> bool {
    let c = s.cell(x, y);
    let deep_sea = c.water == Water::Sea && i32::from(c.level) - i32::from(c.height) > 300 && ground_warm(s, x, y) <= 50;
    let frozen = c.water == Water::Land && (c.soil == Soil::Frost || c.warm < 0);
    deep_sea || frozen
}

impl Fluids {
    pub fn of(s: &Settings) -> Fluids {
        let cols: Vec<Column> = (0..N).map(|i| column(s, i as i32 % W, i as i32 / W)).collect();
        let mut traps: Vec<Trap> = Vec::new();
        let mut trap_at: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
        let mut seeps = vec![Seep::default(); N];
        let mut breathed = vec![0i64; N];
        let mut hydrate = vec![0i64; N];
        let mut kept = vec![0i64; N];
        let (mut made_oil, mut made_gas) = (0i64, 0i64);
        let mut sour = vec![false; N];

        // ── Cooking ──
        for i in 0..N {
            let (x, y) = (i as i32 % W, i as i32 / W);
            let col = &cols[i];
            let mut parcels: Vec<(usize, i64, i64)> = Vec::new(); // bed, oil, gas
            for k in 0..col.rocks.len() {
                let toc = kerogen_of(col.rocks[k]);
                if toc == 0 || col.thick[k] == 0 {
                    continue;
                }
                let kerogen = i64::from(col.thick[k]) * col.rocks[k].density() * toc / 1000;
                // Ice ground off what lay above it; it was that much deeper.
                let mid = col.top[k] + col.thick[k] / 2 + i32::from(s.cell(x, y).ice);
                let warm = warm_at(s, x, y, mid);
                let myr = i64::from(EPOCHS as i32 - i32::from(col.ages[k])).max(1) * EPOCH_MYR;
                let t = tti(warm, myr);
                let (mut oil, mut gas) = (0i64, 0i64);
                // Microbes, while cool: a fiftieth of it to gas.
                if warm < 750 {
                    gas += kerogen * 20 / 1000;
                }
                // Heat: shale to oil, coal and peat to gas, oil cooked on.
                let window = through(t, 15_000, 145_000);
                match col.rocks[k] {
                    Rock::Shale | Rock::Chalk | Rock::Limestone => oil += part(kerogen * 250 / 1000, window),
                    _ => gas += part(kerogen * 120 / 1000, through(t, 15_000, 500_000)),
                }
                let cracked = part(oil, through(t, 160_000, 1_340_000));
                oil -= cracked;
                gas += cracked;
                made_oil += oil;
                made_gas += gas;
                // A fifth stays in its own bed.
                let (stay_o, stay_g) = (oil / 5, gas / 5);
                kept[i] += stay_o + stay_g;
                if oil - stay_o + gas - stay_g > 0 {
                    parcels.push((k, oil - stay_o, gas - stay_g));
                }
            }
            // ── Moving ──
            for (k, oil, gas) in parcels {
                let left = rise(s, &cols, i, k + 1, oil, gas, &mut traps, &mut trap_at, &mut seeps, &mut breathed, &mut hydrate, &mut sour);
                debug_assert_eq!(left, (0, 0));
            }
        }

        // Thin gas coming up is eaten by the soil's microbes: they take a
        // hundredth of a gram from a square metre a year (less than soils
        // take of the air's own marsh gas), two million tonnes under a
        // square kilometre over the world's time. Only more than that
        // comes out where it can be seen.
        for i in 0..N {
            let eat = seeps[i].gas.min(MICROBES_KT);
            seeps[i].gas -= eat;
            breathed[i] += eat;
        }

        // ── Water ──
        let mut aquifers = vec![Vec::new(); N];
        let mut springs = Vec::new();
        for i in 0..N {
            let (x, y) = (i as i32 % W, i as i32 / W);
            let c = s.cell(x, y);
            let u = s.under(x, y);
            let col = &cols[i];
            let salt_near = col.rocks.contains(&Rock::Salt);
            for k in 0..col.rocks.len() {
                if !carries(col.rocks[k]) {
                    continue;
                }
                let depth = col.top[k];
                let wet_part = (i64::from(col.thick[k]) - i64::from((u.table - depth).max(0))).max(0);
                if wet_part == 0 {
                    continue;
                }
                let brine = if c.water == Water::Sea {
                    Brine::Sea
                } else if salt_near || depth > 600 || c.drunk >= c.rain {
                    Brine::Salt
                } else {
                    Brine::Fresh
                };
                aquifers[i].push(Aquifer {
                    bed: k,
                    rock: col.rocks[k],
                    depth,
                    water: wet_part * 1_000_000 * pores_of(col.rocks[k]) / 1000 / 1000,
                    brine,
                    warm: warm_at(s, x, y, depth + col.thick[k] / 2) as i32,
                });
            }
            // Hot water: where the rock is hot and broken (young melt, a
            // plate seam), rain goes down a kilometre or two and comes back.
            // (It comes out where ground water comes out: a hollow, lower
            // than six of the eight round it.)
            let h = i32::from(c.height);
            let higher = AROUND.iter().filter(|(dx, dy)| i32::from(s.cell(x + dx, y + dy).height) > h).count();
            if c.water == Water::Land && (u.melt || u.shear > 60) && higher >= 6 && c.rain > c.drunk {
                let reach = if u.melt { 2500 } else { 1500 };
                // It comes up fast up a fault, losing a fifth of its warmth.
                let warm = (warm_at(s, x, y, reach) * 8 / 10) as i32;
                // (A hot spring: "a natural spring with water temperature
                // above human body temperature (normally about 37 C)" - the
                // first of Wikipedia "Hot spring"'s definitions; others take
                // 21 C or 50 C. Before: 35 C - mine.)
                if warm > 370 {
                    let boil = 1000 - i32::from(c.height.max(0)) / 30; // water boils cooler up high
                    springs.push(Spring { at: (x, y), warm: warm.min(boil), geyser: u.melt && warm >= boil, fizz: u.melt || seeps[i].gas > 0 });
                }
            }
        }

        // ── Caves ──
        let mut caves = Vec::new();
        for i in 0..N {
            let (x, y) = (i as i32 % W, i as i32 / W);
            let c = s.cell(x, y);
            if c.water == Water::Sea {
                continue;
            }
            let u = s.under(x, y);
            let col = &cols[i];
            let going = i64::from(c.rain.saturating_sub(c.drunk)); // mm a year
            let sour_soil = 100 + i64::from(c.growth) / 10; // plants' breath makes it sour
            let n = col.rocks.len();
            for k in 0..n {
                let sol = dissolves(col.rocks[k]);
                if sol == 0 {
                    continue;
                }
                let depth = col.top[k];
                // Water reaches it: it is the top bed, or what lies on it lets
                // water through.
                let reached = k + 1 == n || (k + 1..n).all(|j| carries(col.rocks[j]) || col.thick[j] < 5);
                let near_table = depth <= u.table + 80;
                let acid = sour[i] && col.rocks[k] != Rock::Salt;
                // (Caves at the water's tables, today's among them, are the
                // old levels below (`Hollow`); here only what sour gas
                // dissolves from below, whatever the table.)
                let _ = (reached, near_table);
                if !acid {
                    continue;
                }
                let myr = i64::from(EPOCHS as i32 - i32::from(col.ages[k])).max(1) * EPOCH_MYR;
                let mut open = going * sour_soil * sol * myr.min(100) / 2_000_000;
                if acid {
                    open += 60;
                }
                let open = open.min(350);
                if open < 30 {
                    continue;
                }
                caves.push(Cave {
                    at: (x, y),
                    bed: k,
                    rock: col.rocks[k],
                    depth,
                    thick: col.thick[k],
                    open,
                    flooded: depth > u.table,
                    sour: acid,
                    // Open to the air where a valley beside it is cut below
                    // the cave's middle, or as sinkholes where little lies on it.
                    mouth: {
                        let mid = i32::from(c.height) - depth - col.thick[k] / 2;
                        open >= 100 && (depth < 15 || AROUND.iter().any(|(dx, dy)| i32::from(s.cell(x + dx, y + dy).height) < mid))
                    },
                });
            }
        }

        // The old levels (`Hollow`): passages opened where the table once
        // stood, a band ten metres high about it (one strata layer: the
        // table's rise and fall in a wet and dry year, a judgment), opened
        // by the water that ran through it while the table held there
        // (walls retreat up to 0.001-0.1 cm a year where the water runs
        // fastest, Palmer 1991: a metre-wide passage in 10^4-10^5 years of
        // a wet land's water). Dry where today's table has fallen below it.
        for &(c, h) in &s.hollows {
            let i = c as usize;
            let (x, y) = (i as i32 % W, i as i32 / W);
            let cell = s.cell(x, y);
            let col = &cols[i];
            let k = usize::from(h.bed);
            if k >= col.rocks.len() || cell.water == Water::Sea {
                continue;
            }
            let sol = dissolves(col.rocks[k]);
            if sol == 0 {
                continue;
            }
            let level = col.top[k] + col.thick[k] - i32::from(h.up); // depth of the old table, m
            let (top, band) = ((level - 5).max(0), 10.min(level.max(1)));
            let going = i64::from(cell.rain.saturating_sub(cell.drunk));
            let sour_soil = 100 + i64::from(cell.growth) / 10;
            // (By the water that ran through it: the rock goes in solution
            // with the water, so what opens is the recharge over the time
            // held - a level of a dry land held long opens as one of a wet
            // land held a short while - up to a level's full growth, a wet
            // land's 500 mm a year for Palmer's 100 kyr (500 mm: a judgment),
            // where it is the rule above at its full: some 4% of a ten-metre
            // band open in lime, about a big cave's level - not more however
            // long it is held.)
            let water = (going * i64::from(h.kyr)).min(500 * 100);
            let open = (sour_soil * sol * water / 2_000_000).min(350);
            if open < 30 {
                continue;
            }
            let table = i32::from(s.under(x, y).table);
            let mid = i32::from(cell.height) - level;
            caves.push(Cave {
                at: (x, y),
                bed: k,
                rock: col.rocks[k],
                depth: top,
                thick: band,
                open,
                // (Wet where today's table stands in the band's lower half:
                // the stream cave the water runs in now.)
                flooded: table < level + 5,
                sour: false,
                // A way in: a dry level a valley beside it is cut below, or
                // one under less than 15 m of rock.
                mouth: table >= level + 5 && (top < 15 || AROUND.iter().any(|(dx, dy)| i32::from(s.cell(x + dx, y + dy).height) < mid)),
            });
        }

        let made = made_oil + made_gas;
        let fumaroles = fumaroles(s);
        Fluids { traps, seeps, breathed, hydrate, kept, aquifers, springs, fumaroles, caves, made, made_oil, made_gas }
    }
}

/// The gas of the live volcanoes. Over a vent erupting now the magma
/// stands a few hundred metres down, giving off its own gas: mostly water,
/// with carbon dioxide and sulphur gases; a quiet summit lets out of the
/// order of a thousand tonnes of it a day (Kilauea's, Etna's, between
/// eruptions). It cools rising through the cracks and comes out at a few
/// hundred degrees (the hottest of Kilauea's and Vulcano's, 300-600 C), and
/// the sulphur gases, meeting the air, leave yellow crusts.
///
/// Down a rift zone, where the volcano splits and magma has filled the
/// crack as dikes, the rain that soaks into the broken ground meets the hot
/// dike and comes back up as steam, at the boiling point: steaming cracks
/// along the rift, as much steam as the rain that soaks in round them.
/// (A rift zone is one volcano's: a live vent joined to the highest live
/// vent within thirty kilometres by dry ground all the way.)
fn fumaroles(s: &Settings) -> Vec<Fumarole> {
    use super::settings::{LIVE_VENT, VENT_KIND};
    let live: Vec<(i32, i32)> = s.vents.iter().filter(|v| v.what & LIVE_VENT != 0).map(|v| (i32::from(v.tile.0), i32::from(v.tile.1))).filter(|&(x, y)| s.cell(x, y).water == Water::Land).collect();
    // (A plume under a continent: geology's VentKind::Continental, 2.)
    let caldera: std::collections::HashSet<(i32, i32)> = s.vents.iter().filter(|v| v.what & LIVE_VENT != 0 && v.what / VENT_KIND == 2).map(|v| (i32::from(v.tile.0), i32::from(v.tile.1))).collect();
    // (A sea plume's shield summit: VentKind::ShieldSummit, 3.)
    let shield_top: std::collections::HashSet<(i32, i32)> = s.vents.iter().filter(|v| v.what & LIVE_VENT != 0 && v.what / VENT_KIND == 3).map(|v| (i32::from(v.tile.0), i32::from(v.tile.1))).collect();
    let h = |x: i32, y: i32| i32::from(s.cell(x, y).height);
    let boil = |x: i32, y: i32| 1000 - h(x, y).max(0) / 30;
    let mut out: Vec<Fumarole> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for &(x, y) in &live {
        if seen.insert((x, y)) {
            if caldera.contains(&(x, y)) {
                // A continent's caldera does not breathe the magma's gas so
                // much as boil its ground water over the magma: "the overall
                // heat flux around Yellowstone is estimated to be about 2
                // W/m2, about 30 times greater than the global average"
                // (USGS YVO, Caldera Chronicles, 25 Oct 2021; its steam
                // alone 4-8 GW by the chloride inventory - Hurwitz et al.
                // 2012). Over this caldera's ash, four cells round (50 km2),
                // 100 MW, carried off as ground water boiled from 20 C
                // (0.34 + 2.26 MJ/kg): ~39 kg/s, 1220 thousand tonnes a year
                // of steam, at the boiling point. (Before: a quiet summit's
                // thousand tonnes a day at 400 C, 38 MW.)
                let watts = 2.0 * std::f64::consts::PI * 16.0e6;
                let kt = watts / 2.6e6 * 31_557_600.0 / 1.0e6;
                out.push(Fumarole { at: (x, y), warm: boil(x, y), steam: kt as i64, sulphur: true });
            } else if shield_top.contains(&(x, y)) {
                // A shield's summit: Kilauea's caldera floor lets out "about
                // 8,500 tons per day" of carbon dioxide (USGS HVO Volcano
                // Watch, 23 Feb 2006; "more than 8,000 tonnes each day", 12
                // Jun 2003), and "carbon dioxide is the most abundant next
                // to water vapor" (2003): at least as many molecules of
                // water, 8,500 x 18/44 = 3,480 tonnes of steam a day, 1270
                // thousand a year - a lower bound. (Before: a thousand
                // tonnes a day of all gases - under the CO2 alone.)
                out.push(Fumarole { at: (x, y), warm: 4000, steam: 1270, sulphur: true });
            } else {
                // A thousand tonnes a day, warm as it cools from the magma's
                // 1150 C through the last few hundred metres (a third of it).
                // (An arc's or a parting rift's: no measured rate read yet.)
                out.push(Fumarole { at: (x, y), warm: 4000, steam: 365, sulphur: true });
            }
        }
    }
    for &(x, y) in &live {
        // The summit this vent belongs to.
        let top = live
            .iter()
            .filter(|&&(a, b)| (a, b) != (x, y) && (a - x).pow(2) + (b - y).pow(2) <= 900 && h(a, b) > h(x, y))
            .filter(|&&(a, b)| {
                let n = (a - x).abs().max((b - y).abs());
                (0..=n).all(|k| {
                    let (px, py) = (x + (a - x) * k / n, y + (b - y) * k / n);
                    s.cell(px, py).water == Water::Land
                })
            })
            .max_by_key(|&&(a, b)| h(a, b));
        let Some(&(a, b)) = top else { continue };
        let n = (a - x).abs().max((b - y).abs());
        for k in 1..n {
            let (px, py) = (x + (a - x) * k / n, y + (b - y) * k / n);
            if !seen.insert((px, py)) {
                continue;
            }
            // The rain that soaks in over the three cells across the rift
            // (a third of what is not drunk); a tenth of it finds the dike
            // before it flows away under ground, and is boiled off. (A
            // millimetre of rain on a square kilometre is a thousand
            // tonnes: tens of kilograms a second of steam a kilometre of
            // rift in a wet climate.)
            let c = s.cell(px, py);
            let soaks = i64::from(c.rain.saturating_sub(c.drunk)) * 3 / 3 / 10;
            // (How warm it is in the crack: Kilauea's Steaming Flats, rain
            // water heated by an old intrusion - "The temperature in these
            // cracks is about 145 degrees Fahrenheit" (USGS HVO Volcano
            // Watch, 19 Jul 1996; its water meteoric by tritium, and by
            // silica, 20 Apr 2000): 63 C, the steam cooling and mixing with
            // the air in the cracks. Before: the boiling point there - mine.)
            out.push(Fumarole { at: (px, py), warm: 630.min(boil(px, py)), steam: soaks.max(1), sulphur: false });
        }
    }
    out
}

/// Oil and gas rising from bed `from` of cell `i` (or entering it), until
/// all of it lies in traps, ice, or has seeped out.
#[allow(clippy::too_many_arguments)]
fn rise(
    s: &Settings,
    cols: &[Column],
    i: usize,
    from: usize,
    mut oil: i64,
    mut gas: i64,
    traps: &mut Vec<Trap>,
    trap_at: &mut std::collections::HashMap<(usize, usize), usize>,
    seeps: &mut [Seep],
    breathed: &mut [i64],
    hydrate: &mut [i64],
    sour: &mut [bool],
) -> (i64, i64) {
    let (mut i, mut k) = (i, from);
    // Gathered: it has run along a bed or leaked from a trap.
    let mut gathered = false;
    let mut seen: Vec<(usize, usize)> = Vec::new();
    for _ in 0..512 {
        if oil + gas == 0 {
            break;
        }
        let col = &cols[i];
        let (x, y) = (i as i32 % W, i as i32 / W);
        // Out at the top.
        if k >= col.rocks.len() {
            if locks_ice(s, x, y) {
                hydrate[i] += gas;
                gas = 0;
            }
            if gathered {
                seeps[i].oil += oil;
                seeps[i].gas += gas;
            } else {
                breathed[i] += oil + gas;
            }
            return (0, 0);
        }
        let rock = col.rocks[k];
        if !carries(rock) {
            // A seal or tight rock: through it, upward (it held nothing to
            // run along).
            k += 1;
            continue;
        }
        // Gathered oil and gas rising into lime make it sour from below
        // (their sulphur meets the water: acid that eats the rock).
        if gathered && dissolves(rock) > 0 && (oil > 0 || gas > 100) {
            sour[i] = true;
        }
        // In a carrier. What lies over it?
        let broken = s.under(x, y).shear > 60;
        let sealed_over = k + 1 < col.rocks.len() && seals(col.rocks[k + 1]) && col.thick[k + 1] >= 10 && !broken;
        if !sealed_over {
            // Up a fault it comes out gathered.
            gathered |= broken && k + 1 < col.rocks.len() && seals(col.rocks[k + 1]);
            k += 1;
            continue;
        }
        seen.push((i, k));
        // Run up the bed: to the neighbour where the same bed lies highest,
        // if higher than here.
        let top_here = i32::from(s.cell(x, y).height) - col.top[k];
        let mut best: Option<(i32, usize, usize)> = None;
        for (dx, dy) in AROUND {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= W || ny >= H {
                continue;
            }
            let j = cell(nx, ny);
            let nc = &cols[j];
            let Some(nk) = (0..nc.rocks.len()).find(|&q| nc.ages[q] == col.ages[k] && nc.rocks[q] == rock) else { continue };
            if seen.contains(&(j, nk)) {
                continue;
            }
            let top_there = i32::from(s.cell(nx, ny).height) - nc.top[nk];
            if top_there > top_here && best.is_none_or(|b| top_there > b.0) {
                best = Some((top_there, j, nk));
            }
        }
        if let Some((_, j, nk)) = best {
            i = j;
            k = nk;
            gathered = true;
            continue;
        }
        // The highest place along the bed: a trap. Gas takes the top.
        let t = *trap_at.entry((i, k)).or_insert_with(|| {
            traps.push(Trap { at: (x, y), bed: k, rock, depth: col.top[k], oil: 0, gas: 0 });
            traps.len() - 1
        });
        let (room_oil, room_gas) = room(rock, col.thick[k], col.top[k]);
        // Space in oil-units: gas fills from the top, oil below it.
        let used = traps[t].oil * room_gas.max(1) + traps[t].gas * room_oil.max(1);
        let all = room_oil.max(1) * room_gas.max(1);
        let free = (all - used).max(0);
        let take_gas = gas.min(free / room_oil.max(1));
        traps[t].gas += take_gas;
        gas -= take_gas;
        let free = (free - take_gas * room_oil.max(1)).max(0);
        let take_oil = oil.min(free / room_gas.max(1));
        traps[t].oil += take_oil;
        oil -= take_oil;
        if oil + gas == 0 {
            break;
        }
        // Full (gas pushes oil out under it): what is left spills along the
        // bed, over the lowest rim to the highest place it has not been;
        // with nowhere to spill, it leaks up through the seal.
        let mut spill: Option<(i32, usize, usize)> = None;
        for (dx, dy) in AROUND {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= W || ny >= H {
                continue;
            }
            let j = cell(nx, ny);
            let nc = &cols[j];
            let Some(nk) = (0..nc.rocks.len()).find(|&q| nc.ages[q] == col.ages[k] && nc.rocks[q] == rock) else { continue };
            if seen.contains(&(j, nk)) {
                continue;
            }
            let top_there = i32::from(s.cell(nx, ny).height) - nc.top[nk];
            if spill.is_none_or(|b| top_there > b.0) {
                spill = Some((top_there, j, nk));
            }
        }
        gathered = true;
        match spill {
            Some((_, j, nk)) => {
                i = j;
                k = nk;
            }
            None => k += 1,
        }
    }
    // A path too long: what is left seeps where it stands.
    if oil + gas > 0 {
        seeps[i].oil += oil;
        seeps[i].gas += gas;
    }
    let _ = gathered;
    (0, 0)
}

#[cfg(test)]
#[path = "../../tests/world/fluids__tests.rs"]
mod tests;
