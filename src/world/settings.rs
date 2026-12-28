//! The game's settings for a world: everything play needs to know of it,
//! worked out once and locked.
//!
//! The simulation (`super::cosmos`, `super::geology`, `super::ecology`)
//! may be as slow and as deep as it likes, because the game never runs it
//! while anyone plays. It is run once. What it found is cut down to this:
//! a few small numbers for each square kilometre, the beds under each,
//! and a handful of the world's own measures. Asking the settings a
//! question is a look-up and a little arithmetic.
//!
//! **Cheap, and all the way there.** Every answer play can ask of the
//! simulation, the settings give exactly as the simulation would: the
//! rock at any depth under any tile, the province and the lodes, the
//! warmth, wind, water, soil, growth and cover of any cell, and what any
//! strata layer under it is like. The tests hold the two equal, cell by
//! cell and layer by layer.
//!
//! **Locked.** The settings carry a seal: one number made from every byte
//! of them. The simulation is whole numbers only, so two machines that
//! lock the same seed get the same seal, and a host and a guest can check
//! they stand on the same world by comparing one number. A realm saved
//! with its settings keeps them: the simulation can be made deeper later
//! without moving the rock under a realm already played.

use super::ecology::{self, Air, Cover, Deep, Ecology, GrowthBook, Soil, Under, WaterBook, COVERS, SOILS};
use super::geology::{at, Gem, Geology, Hollow, Rock, Water, GEMS, EPOCHS, H, LAYER_M, N, NONE, ROCKS, W};
use super::will::{self, Chaos};
use crate::strata::{Critical, Province, CRITICALS, PROVINCES};
use std::sync::{Arc, Mutex};

/// The form of the settings. A change to what is kept, or to any rule the
/// look-ups work by, is a new number, and old settings are not read as
/// new ones.
pub const VERSION: u16 = 4;
/// A vent's flags: it stands on a rift (else over a sinking plate or a
/// plume); it is erupting now (its volcano's last epoch is this one).
pub const RIFT_VENT: u8 = 1;
pub const LIVE_VENT: u8 = 2;
/// A vent's kind (`geology::VentKind`, 1-6), in the bits from this one up.
pub const VENT_KIND: u8 = 4;
const MARK: [u8; 4] = *b"AXWS";
/// Bytes one cell takes in the kept form.
const CELL_BYTES: usize = 59;
// (A cave level names its cell in two bytes.)
const _: () = assert!(N <= 65536);
const NO_GRANITE: i16 = i16::MIN;

/// The game's own fixed numbers the settings were locked under.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rules {
    pub version: u16,
    /// The map, in cells, and a cell's side in metres.
    pub wide: u16,
    pub high: u16,
    pub cell_m: u16,
    /// Metres of rock to a strata layer.
    pub layer_m: u16,
    /// The will's part in every change: one in so many.
    pub chaos: u16,
    /// Millimetres of rain a year to one of the ground's measures.
    pub rain_mm: u16,
}

impl Rules {
    pub const NOW: Rules = Rules {
        version: VERSION,
        wide: W as u16,
        high: H as u16,
        cell_m: will::CELL_M as u16,
        layer_m: LAYER_M as u16,
        chaos: will::CHAOS as u16,
        rain_mm: ecology::RAIN_MM as u16,
    };
}

/// The world's own measures (`super::cosmos::Home`), as play needs them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct World {
    /// Weight, width and pull, thousandths of ours.
    pub mass: i32,
    pub radius: i32,
    pub gravity: i32,
    /// Its year in our days, its day in hours, its tilt in degrees.
    pub year: i32,
    pub day: i32,
    pub tilt: i32,
    /// Its moon and its tides, thousandths of ours.
    pub moon: i32,
    pub tide: i32,
    /// The star's light on it, thousandths of ours; its air's warmth,
    /// degrees above absolute cold; its air's weight, thousandths.
    pub flux: i32,
    pub warmth: i32,
    pub air: i32,
    /// The fire in its deep for each part of its surface, thousandths.
    pub heat: i32,
}

/// One bed of a cell's column.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bed {
    pub rock: Rock,
    pub thick: u16,
    pub age: u8,
}

/// One square kilometre.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cell {
    // ── The ground ──
    /// The surface, metres above today's sea.
    pub height: i16,
    /// The basement's first top (before anything was worn off it), metres
    /// above today's sea, and the roof and keel of any granite in it,
    /// metres above that.
    first: i16,
    roof: i16,
    keel: i16,
    /// The basement's band here, and the plate it belongs to.
    base: Rock,
    plate: u8,
    /// How many beds lie on the basement, and where the first is kept.
    beds: u8,
    beds_at: u32,
    pub water: Water,
    /// The water's surface where there is water, metres above the sea.
    pub level: i16,
    /// Which of the eight cells round it it drains to (8: off the map).
    pub down: u8,
    pub province: Province,
    // ── The air and the water ──
    /// The year's warmth and half its swing, tenths of a degree.
    pub warm: i16,
    pub swing: u8,
    /// Months warm enough to grow in.
    pub months: u8,
    /// Rain, what the air could drink and what is drunk, millimetres a
    /// year.
    pub rain: u16,
    pub thirst: u16,
    pub drunk: u16,
    /// Water leaving down the river, thousands of cubic metres a year.
    pub river: u32,
    /// Wind at the ground, tenths of a metre a second.
    pub wind: u8,
    /// How far down the water lies, metres.
    pub table: u16,
    // ── The living ground ──
    pub soil: Soil,
    /// Soil depth, centimetres, and richness, 0 to 100.
    pub earth: u16,
    pub rich: u8,
    /// A year's growth, grams of dry growth to the square metre.
    pub growth: u16,
    pub cover: Cover,
    // ── What goes under ──
    hot: u16,
    seep: u32,
    pass: u16,
    roots: u8,
    chem: u16,
    shear: u8,
    melt: bool,
    /// Metres the ice ages ground out of it.
    pub ice: u16,
}

/// A thing worth finding, and where.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Find<T> {
    pub what: T,
    pub tile: (i16, i16),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Settings {
    pub rules: Rules,
    pub seed: u32,
    /// The roll the ground's history was played from: the will's dice for
    /// this world are made from it (`Settings::will`).
    pub roll: u32,
    pub world: World,
    pub air: Air,
    /// Each plate's grain: the way across its bands.
    grain: Vec<(i8, i8)>,
    pub cells: Vec<Cell>,
    beds: Vec<Bed>,
    pub lodes: Vec<Find<Critical>>,
    pub gems: Vec<Find<Gem>>,
    /// Volcanoes (`RIFT_VENT`: a rift's; `LIVE_VENT`: erupting now) and
    /// the craters of falls from the sky (with how far each reaches).
    pub vents: Vec<Find<u8>>,
    pub craters: Vec<Find<u8>>,
    /// Old water-table levels in rock that dissolves, by cell (row by
    /// row): where the caves are (`geology::Hollow`).
    pub hollows: Vec<(u32, Hollow)>,
    /// The two closed books of the living world.
    pub water: WaterBook,
    pub growth: GrowthBook,
    /// One number made from every byte of the settings.
    pub seal: u64,
}

const AROUND: [(i32, i32); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)];

fn fit<T: TryFrom<i64>>(v: impl Into<i64>, what: &str) -> Result<T, String> {
    let v = v.into();
    T::try_from(v).map_err(|_| format!("{what} of {v} does not fit the settings"))
}

impl Settings {
    /// A seed's settings, locked once and kept.
    pub fn of(seed: u32) -> Arc<Settings> {
        static KEPT: Mutex<Vec<Arc<Settings>>> = Mutex::new(Vec::new());
        {
            let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(s) = kept.iter().find(|s| s.seed == seed) {
                return s.clone();
            }
        }
        let made = Arc::new(Settings::lock(seed).expect("a world's numbers fit its settings"));
        let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
        if kept.len() >= 4 {
            kept.remove(0);
        }
        kept.push(made.clone());
        made
    }

    /// Simulate a seed's world from the gas to what grows on it, and lock
    /// what play needs of it.
    pub fn lock(seed: u32) -> Result<Settings, String> {
        let g = Geology::of(seed);
        Settings::cut(&g, &Ecology::of(&g))
    }

    /// Cut the settings from a simulated world.
    pub fn cut(g: &Geology, e: &Ecology) -> Result<Settings, String> {
        let h = &g.sky.home;
        let world = World {
            mass: fit(h.mass, "weight")?,
            radius: fit(h.radius, "width")?,
            gravity: fit(h.gravity, "pull")?,
            year: fit(h.year, "year")?,
            day: fit(h.day, "day")?,
            tilt: fit(h.tilt, "tilt")?,
            moon: fit(h.moon, "moon")?,
            tide: fit(h.tide, "tide")?,
            flux: fit(h.flux, "light")?,
            warmth: fit(h.warmth, "warmth")?,
            air: fit(h.air, "air")?,
            heat: fit(h.heat, "heat")?,
        };
        let mut beds = Vec::new();
        let mut cells = Vec::with_capacity(N);
        for i in 0..N {
            let first = g.floor[i] + g.stripped[i];
            let (roof, keel) = match g.granite_lens(i) {
                Some((roof, keel)) => (fit(roof, "granite roof")?, fit(keel, "granite keel")?),
                None => (NO_GRANITE, NO_GRANITE),
            };
            if g.granite_lens(i).is_some() && roof == NO_GRANITE {
                return Err("a granite roof at the very bottom of the count".into());
            }
            let beds_at = beds.len() as u32;
            for u in &g.cols[i] {
                beds.push(Bed { rock: u.rock, thick: fit(u.thick, "a bed's thickness")?, age: u.age });
            }
            let down = match g.down[i] {
                NONE => 8,
                d => {
                    let (x, y) = (i as i32 % W, i as i32 / W);
                    let (dx, dy) = (d as i32 % W - x, d as i32 / W - y);
                    AROUND.iter().position(|a| *a == (dx, dy)).ok_or("a cell drains to one that is not beside it")? as u8
                }
            };
            cells.push(Cell {
                height: fit(g.height(i) - g.sea, "height")?,
                first: fit(first - g.sea, "basement top")?,
                roof,
                keel,
                base: g.base[i],
                plate: g.tect.plate[i],
                beds: fit(g.cols[i].len() as i64, "beds in a column")?,
                beds_at,
                water: e.waters[i],
                level: fit(e.levels[i] - g.sea, "water level")?,
                down,
                province: g.province[i],
                warm: fit(e.warm[i], "warmth")?,
                // (Half a year's swing past 25.5 degrees, the deep inland of a
                // big continent, is kept as 25.5: the byte holds no more.)
                swing: fit(e.swing[i].min(255), "swing")?,
                months: e.months[i],
                rain: fit(e.rain[i], "rain")?,
                thirst: fit(e.thirst[i], "thirst")?,
                drunk: fit(e.drunk[i], "drunk")?,
                river: fit(e.river[i], "river")?,
                wind: fit(e.wind[i], "wind")?,
                table: fit(e.table[i], "water table")?,
                soil: e.soil[i],
                earth: fit(e.earth[i], "soil depth")?,
                rich: fit(e.rich[i], "richness")?,
                growth: fit(e.growth[i], "growth")?,
                cover: e.cover[i],
                hot: fit(e.hot[i], "deep warmth")?,
                seep: fit(e.seep[i], "seep")?,
                pass: fit(e.pass[i], "pass")?,
                roots: fit(e.roots[i], "roots")?,
                chem: fit(e.chem[i], "rock food")?,
                shear: fit(g.shear[i].clamp(0, 255), "shear")?,
                melt: e.melt[i],
                ice: fit(g.ice[i].min(i32::from(u16::MAX)), "ice")?,
            });
        }
        let tile = |t: (i32, i32)| (t.0 as i16, t.1 as i16);
        let mut s = Settings {
            rules: Rules::NOW,
            seed: g.seed,
            roll: g.roll,
            world,
            air: e.air,
            grain: g.grain.iter().map(|&(a, b)| (a as i8, b as i8)).collect(),
            cells,
            beds,
            lodes: g.lodes.iter().map(|l| Find { what: l.what, tile: tile(l.tile) }).collect(),
            gems: g.gems.iter().map(|m| Find { what: m.gem, tile: tile(m.tile) }).collect(),
            vents: g.vents.iter().map(|v| Find { what: u8::from(v.rift) * RIFT_VENT + u8::from(usize::from(v.epoch) + 1 == EPOCHS) * LIVE_VENT + (v.kind as u8) * VENT_KIND, tile: tile(v.at) }).collect(),
            craters: g.craters.iter().map(|c| Find { what: c.reach.clamp(0, 255) as u8, tile: tile(c.at) }).collect(),
            hollows: g.hollows.iter().enumerate().flat_map(|(i, v)| v.iter().map(move |h| (i as u32, Hollow { kyr: h.kyr.min(u32::from(u16::MAX)), ..*h }))).collect(),
            water: e.water,
            growth: e.book,
            seal: 0,
        };
        s.seal = seal_of(&s.body());
        Ok(s)
    }

    /// The will's hand in this world (`super::will::Chaos`): the same dice
    /// its making was swayed by, for whatever play makes on it.
    pub fn will(&self) -> Chaos {
        Chaos::of(self.roll)
    }

    // ── Asking ───────────────────────────────────────────────────────────

    pub fn cell(&self, x: i32, y: i32) -> &Cell {
        &self.cells[at(x.clamp(0, W - 1), y.clamp(0, H - 1))]
    }

    fn beds_of(&self, c: &Cell) -> &[Bed] {
        &self.beds[c.beds_at as usize..c.beds_at as usize + usize::from(c.beds)]
    }

    /// The beds under a tile, oldest first.
    pub fn beds(&self, x: i32, y: i32) -> &[Bed] {
        self.beds_of(self.cell(x, y))
    }

    fn granite_at(c: &Cell, height: i32) -> bool {
        if c.roof == NO_GRANITE {
            return false;
        }
        let rel = height - i32::from(c.first);
        rel <= i32::from(c.roof) && rel >= i32::from(c.keel)
    }

    /// The basement rock at a height under a cell: its bands lean a tile
    /// sideways for every 250 m down, across the plate's grain.
    fn bedrock(&self, i: usize, height: i32) -> Rock {
        let c = &self.cells[i];
        let lean = (i32::from(c.first) - height).max(0) / 250;
        let (a, b) = self.grain[usize::from(c.plate)];
        let (x, y) = (i as i32 % W, i as i32 / W);
        let j = at((x + lean * i32::from(a) / 3).clamp(0, W - 1), (y + lean * i32::from(b) / 3).clamp(0, H - 1));
        if self.cells[j].plate == c.plate { self.cells[j].base } else { c.base }
    }

    /// The rock so many metres under the surface of a tile.
    pub fn rock_under(&self, x: i32, y: i32, depth_m: i32) -> Rock {
        let i = at(x.clamp(0, W - 1), y.clamp(0, H - 1));
        let c = &self.cells[i];
        let want = i32::from(c.height) - depth_m.max(0);
        if Settings::granite_at(c, want) {
            return Rock::Granite;
        }
        let mut top = i32::from(c.height);
        for bed in self.beds_of(c).iter().rev() {
            top -= i32::from(bed.thick);
            if want >= top {
                return bed.rock;
            }
        }
        self.bedrock(i, want)
    }

    /// The rock a strata layer of a cave sunk on a tile is cut in.
    pub fn rock_of_layer(&self, x: i32, y: i32, layer: u16) -> Rock {
        self.rock_under(x, y, i32::from(layer) * i32::from(self.rules.layer_m))
    }

    pub fn province_at(&self, x: i32, y: i32) -> Province {
        self.cell(x, y).province
    }

    /// The cell a cell's water runs to, if it stays on the map.
    pub fn down(&self, x: i32, y: i32) -> Option<(i32, i32)> {
        let d = usize::from(self.cell(x, y).down);
        (d < 8).then(|| (x + AROUND[d].0, y + AROUND[d].1))
    }

    /// What a cell gives the layers under it.
    pub fn under(&self, x: i32, y: i32) -> Under {
        let c = self.cell(x, y);
        Under {
            warm: i32::from(c.warm),
            hot: i32::from(c.hot),
            table: i32::from(c.table),
            seep: i64::from(c.seep),
            pass: i32::from(c.pass),
            roots: i32::from(c.roots),
            chem: i32::from(c.chem),
            shear: i32::from(c.shear),
            sea: c.water == Water::Sea,
            melt: c.melt,
        }
    }

    /// What a strata layer under a tile is like (`super::ecology::deep`).
    pub fn deep(&self, x: i32, y: i32, layer: u16) -> Deep {
        ecology::deep(&self.under(x, y), self.rock_of_layer(x, y, layer), layer, self.air.pull)
    }

    // ── Keeping ──────────────────────────────────────────────────────────

    /// The settings as bytes: what a realm's save keeps and a host sends.
    pub fn bytes(&self) -> Vec<u8> {
        let mut out = self.body();
        out.extend_from_slice(&self.seal.to_le_bytes());
        out
    }

    fn body(&self) -> Vec<u8> {
        let mut o = Out(Vec::with_capacity(N * CELL_BYTES + self.beds.len() * 4 + 512));
        o.0.extend_from_slice(&MARK);
        let r = &self.rules;
        for v in [r.version, r.wide, r.high, r.cell_m, r.layer_m, r.chaos, r.rain_mm] {
            o.u16(v);
        }
        o.u32(self.seed);
        o.u32(self.roll);
        let w = &self.world;
        for v in [w.mass, w.radius, w.gravity, w.year, w.day, w.tilt, w.moon, w.tide, w.flux, w.warmth, w.air, w.heat] {
            o.i32(v);
        }
        let a = &self.air;
        for v in [a.pull, a.press, a.warm, a.lapse, a.swing, a.wind, i32::from(a.from), a.days, a.wetter, a.hot, a.snow] {
            o.i32(v);
        }
        o.u32(self.grain.len() as u32);
        for &(x, y) in &self.grain {
            o.0.extend_from_slice(&[x as u8, y as u8]);
        }
        o.u32(self.cells.len() as u32);
        for c in &self.cells {
            o.i16(c.height);
            o.i16(c.first);
            o.i16(c.roof);
            o.i16(c.keel);
            o.0.extend_from_slice(&[rock_no(c.base), c.plate, c.beds, c.water as u8, c.down, province_no(c.province)]);
            o.u32(c.beds_at);
            o.i16(c.level);
            o.i16(c.warm);
            o.0.extend_from_slice(&[c.swing, c.months, c.wind, c.soil as u8, c.rich, c.cover as u8, c.roots, c.shear, u8::from(c.melt)]);
            for v in [c.rain, c.thirst, c.drunk, c.table, c.earth, c.growth, c.hot, c.pass, c.chem, c.ice] {
                o.u16(v);
            }
            o.u32(c.river);
            o.u32(c.seep);
        }
        o.u32(self.beds.len() as u32);
        for b in &self.beds {
            o.0.extend_from_slice(&[rock_no(b.rock), b.age]);
            o.u16(b.thick);
        }
        let mut finds = |n: usize, each: &mut dyn FnMut(usize) -> (u8, (i16, i16))| {
            o.u32(n as u32);
            for k in 0..n {
                let (what, tile) = each(k);
                o.0.push(what);
                o.i16(tile.0);
                o.i16(tile.1);
            }
        };
        finds(self.lodes.len(), &mut |k| (CRITICALS.iter().position(|c| *c == self.lodes[k].what).unwrap_or(0) as u8, self.lodes[k].tile));
        finds(self.gems.len(), &mut |k| (GEMS.iter().position(|c| *c == self.gems[k].what).unwrap_or(0) as u8, self.gems[k].tile));
        finds(self.vents.len(), &mut |k| (self.vents[k].what, self.vents[k].tile));
        finds(self.craters.len(), &mut |k| (self.craters[k].what, self.craters[k].tile));
        // (Seven bytes a level: the cell, row by row, in two - the map is
        // under 65536 cells - and the time held in thousands of years, kept
        // to 65 million: only its first hundred thousand opens anything.)
        o.u32(self.hollows.len() as u32);
        for &(c, h) in &self.hollows {
            o.u16(c as u16);
            o.0.push(h.bed);
            o.u16(h.up);
            o.u16(h.kyr.min(u32::from(u16::MAX)) as u16);
        }
        let (wb, gb) = (&self.water, &self.growth);
        for v in [wb.rain, wb.drunk, wb.lakes, wb.pans, wb.to_sea, wb.off_map, gb.light, gb.grown, gb.eaten, gb.washed, gb.buried, gb.under] {
            o.0.extend_from_slice(&v.to_le_bytes());
        }
        o.0
    }

    /// Read settings back from their bytes. Refused if they are not
    /// settings, are of another form, or do not match their seal.
    pub fn open(bytes: &[u8]) -> Result<Settings, &'static str> {
        if bytes.len() < 12 || bytes[..4] != MARK {
            return Err("THESE ARE NOT A WORLD'S SETTINGS");
        }
        let (body, tail) = bytes.split_at(bytes.len() - 8);
        let seal = u64::from_le_bytes(tail.try_into().map_err(|_| "THE SETTINGS ARE CUT SHORT")?);
        if seal_of(body) != seal {
            return Err("THE SETTINGS DO NOT MATCH THEIR SEAL");
        }
        let mut i = In { bytes: body, at: 4 };
        let rules = Rules { version: i.u16()?, wide: i.u16()?, high: i.u16()?, cell_m: i.u16()?, layer_m: i.u16()?, chaos: i.u16()?, rain_mm: i.u16()? };
        if rules.version != VERSION {
            return Err("THE SETTINGS ARE OF ANOTHER FORM");
        }
        if usize::from(rules.wide) * usize::from(rules.high) != N || rules.wide != W as u16 {
            return Err("THE SETTINGS ARE FOR ANOTHER MAP");
        }
        let (seed, roll) = (i.u32()?, i.u32()?);
        let world = World {
            mass: i.i32()?,
            radius: i.i32()?,
            gravity: i.i32()?,
            year: i.i32()?,
            day: i.i32()?,
            tilt: i.i32()?,
            moon: i.i32()?,
            tide: i.i32()?,
            flux: i.i32()?,
            warmth: i.i32()?,
            air: i.i32()?,
            heat: i.i32()?,
        };
        let air = Air {
            pull: i.i32()?,
            press: i.i32()?,
            warm: i.i32()?,
            lapse: i.i32()?,
            swing: i.i32()?,
            wind: i.i32()?,
            from: i.i32()? as u8,
            days: i.i32()?,
            wetter: i.i32()?,
            hot: i.i32()?,
            snow: i.i32()?,
        };
        let plates = i.count(2)?;
        let mut grain = Vec::with_capacity(plates);
        for _ in 0..plates {
            grain.push((i.u8()? as i8, i.u8()? as i8));
        }
        if i.count(CELL_BYTES)? != N {
            return Err("THE SETTINGS ARE FOR ANOTHER MAP");
        }
        let mut cells = Vec::with_capacity(N);
        for _ in 0..N {
            let (height, first, roof, keel) = (i.i16()?, i.i16()?, i.i16()?, i.i16()?);
            let (base, plate, beds, water, down, province) = (rock_of(i.u8()?)?, i.u8()?, i.u8()?, water_of(i.u8()?)?, i.u8()?, province_of(i.u8()?)?);
            let (beds_at, level, warm) = (i.u32()?, i.i16()?, i.i16()?);
            let (swing, months, wind) = (i.u8()?, i.u8()?, i.u8()?);
            let soil = *SOILS.get(usize::from(i.u8()?)).ok_or("THE SETTINGS NAME A SOIL THERE IS NOT")?;
            let rich = i.u8()?;
            let cover = *COVERS.get(usize::from(i.u8()?)).ok_or("THE SETTINGS NAME A COVER THERE IS NOT")?;
            let (roots, shear, melt) = (i.u8()?, i.u8()?, i.u8()? != 0);
            let (rain, thirst, drunk, table, earth, growth, hot, pass, chem, ice) = (i.u16()?, i.u16()?, i.u16()?, i.u16()?, i.u16()?, i.u16()?, i.u16()?, i.u16()?, i.u16()?, i.u16()?);
            let (river, seep) = (i.u32()?, i.u32()?);
            if usize::from(plate) >= plates || down > 8 {
                return Err("THE SETTINGS NAME A PLATE OR A WAY DOWN THERE IS NOT");
            }
            cells.push(Cell {
                height,
                first,
                roof,
                keel,
                base,
                plate,
                beds,
                beds_at,
                water,
                level,
                down,
                province,
                warm,
                swing,
                months,
                rain,
                thirst,
                drunk,
                river,
                wind,
                table,
                soil,
                earth,
                rich,
                growth,
                cover,
                hot,
                seep,
                pass,
                roots,
                chem,
                shear,
                melt,
                ice,
            });
        }
        let n = i.count(4)?;
        let mut beds = Vec::with_capacity(n);
        for _ in 0..n {
            let (rock, age) = (rock_of(i.u8()?)?, i.u8()?);
            beds.push(Bed { rock, age, thick: i.u16()? });
        }
        if cells.iter().any(|c| c.beds_at as usize + usize::from(c.beds) > beds.len()) {
            return Err("THE SETTINGS NAME BEDS THERE ARE NOT");
        }
        let mut finds = || -> Result<Vec<(u8, (i16, i16))>, &'static str> {
            let n = i.count(5)?;
            (0..n).map(|_| Ok((i.u8()?, (i.i16()?, i.i16()?)))).collect()
        };
        let lodes: Vec<Find<Critical>> = finds()?.into_iter().map(|(w, tile)| CRITICALS.get(usize::from(w)).map(|&what| Find { what, tile }).ok_or("THE SETTINGS NAME A LODE THERE IS NOT")).collect::<Result<_, _>>()?;
        let gems: Vec<Find<Gem>> = finds()?.into_iter().map(|(w, tile)| GEMS.get(usize::from(w)).map(|&what| Find { what, tile }).ok_or("THE SETTINGS NAME A GEM THERE IS NOT")).collect::<Result<_, _>>()?;
        let vents = finds()?.into_iter().map(|(what, tile)| Find { what, tile }).collect();
        let craters = finds()?.into_iter().map(|(what, tile)| Find { what, tile }).collect();
        let n = i.count(7)?;
        let mut hollows = Vec::with_capacity(n);
        for _ in 0..n {
            let c = u32::from(i.u16()?);
            if c as usize >= N {
                return Err("THE SETTINGS NAME A CELL THERE IS NOT");
            }
            hollows.push((c, Hollow { bed: i.u8()?, up: i.u16()?, kyr: u32::from(i.u16()?) }));
        }
        let mut book = [0i64; 12];
        for v in &mut book {
            *v = i.i64()?;
        }
        if i.at != body.len() {
            return Err("THE SETTINGS RUN ON PAST THEIR END");
        }
        Ok(Settings {
            rules,
            seed,
            roll,
            world,
            air,
            grain,
            cells,
            beds,
            lodes,
            gems,
            vents,
            craters,
            hollows,
            water: WaterBook { rain: book[0], drunk: book[1], lakes: book[2], pans: book[3], to_sea: book[4], off_map: book[5] },
            growth: GrowthBook { light: book[6], grown: book[7], eaten: book[8], washed: book[9], buried: book[10], under: book[11] },
            seal,
        })
    }
}

fn rock_no(rock: Rock) -> u8 {
    ROCKS.iter().position(|r| *r == rock).unwrap_or(0) as u8
}

fn rock_of(n: u8) -> Result<Rock, &'static str> {
    ROCKS.get(usize::from(n)).copied().ok_or("THE SETTINGS NAME A ROCK THERE IS NOT")
}

fn province_no(p: Province) -> u8 {
    PROVINCES.iter().position(|q| *q == p).unwrap_or(0) as u8
}

fn province_of(n: u8) -> Result<Province, &'static str> {
    PROVINCES.get(usize::from(n)).copied().ok_or("THE SETTINGS NAME A PROVINCE THERE IS NOT")
}

fn water_of(n: u8) -> Result<Water, &'static str> {
    [Water::Land, Water::Sea, Water::Lake, Water::Playa].get(usize::from(n)).copied().ok_or("THE SETTINGS NAME A WATER THERE IS NOT")
}

/// One number from every byte: each byte folded in turn into a running
/// product (the FNV fold, 64 bits).
fn seal_of(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ u64::from(*b)).wrapping_mul(0x0000_0100_0000_01b3))
}

struct Out(Vec<u8>);

impl Out {
    fn u16(&mut self, v: u16) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn i16(&mut self, v: i16) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn u32(&mut self, v: u32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn i32(&mut self, v: i32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
}

struct In<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl In<'_> {
    fn take<const K: usize>(&mut self) -> Result<[u8; K], &'static str> {
        let part = self.bytes.get(self.at..self.at + K).ok_or("THE SETTINGS ARE CUT SHORT")?;
        self.at += K;
        part.try_into().map_err(|_| "THE SETTINGS ARE CUT SHORT")
    }
    fn u8(&mut self) -> Result<u8, &'static str> {
        Ok(self.take::<1>()?[0])
    }
    fn u16(&mut self) -> Result<u16, &'static str> {
        Ok(u16::from_le_bytes(self.take()?))
    }
    fn i16(&mut self) -> Result<i16, &'static str> {
        Ok(i16::from_le_bytes(self.take()?))
    }
    fn u32(&mut self) -> Result<u32, &'static str> {
        Ok(u32::from_le_bytes(self.take()?))
    }
    fn i32(&mut self) -> Result<i32, &'static str> {
        Ok(i32::from_le_bytes(self.take()?))
    }
    fn i64(&mut self) -> Result<i64, &'static str> {
        Ok(i64::from_le_bytes(self.take()?))
    }
    /// A count of things each so many bytes long: refused if the bytes
    /// left could not hold them.
    fn count(&mut self, each: usize) -> Result<usize, &'static str> {
        let n = self.u32()? as usize;
        if n.saturating_mul(each) > self.bytes.len() - self.at { Err("THE SETTINGS ARE CUT SHORT") } else { Ok(n) }
    }
}

#[cfg(test)]
#[path = "../../tests/world/settings__tests.rs"]
mod tests;
