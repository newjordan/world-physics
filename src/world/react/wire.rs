//! WIRE: one loop over the liquids (`liquid`), the ground's water (`liquid::ground`), the chemistry (`react` through the `hook::Coupler`), the makeup's
//! ground-water exchange ledger (`Makeup::draw_ground`) and the grain store (`grain::Grain::place`, its saves), with the books of all of them read
//! together (`Wire::books`).
//!
//! A tick (`Wire::tick`) runs, in this order, on one thread's order (each part spreads its own work over the pool and comes to the same bits whatever
//! the pool's size: `liquid::par`):
//!
//! 1. the ground's water `ground_dt` seconds against the liquid as it stands (`Ground::step`: springs, seeps, a cave's walls running, water soaking in,
//!    rain);
//! 2. the liquid `liquid_s` seconds (`Liquids::step`). `liquid_s == ground_dt` runs the two on one clock (an entry of lava, a flood); `liquid_s <
//!    ground_dt` lets the liquid settle for `liquid_s` after each ground step of `ground_dt`: an operator split for flows the ground feeds slowly
//!    (judgment: the liquid's own waves pass in seconds, a seep fills a cave in hours, so the liquid is near its rest between ground steps; the test
//!    `a_sealed_cave_floods...` reads the split's error);
//! 3. the ground's flows of the tick to the chemistry (`Coupler::couple_with`), `ground_dt` seconds of chemistry, and the draw on each chemistry column
//!    posted to the makeup (`Ground::sync_draws`).
//!
//! What the chemistry made (`React::commit`) goes into the grain store through its public API (`Wire::commit_to_grain`): placed, saved, loaded back.
//!
//! The books (`Books`): the liquid's water (in grams, its own ledger), the ground's water per chemistry column (its own book), the makeup's draw (what
//! play took of each column's water), the chemistry's moles (`React::total_closed`, unchanged by any exchange: `Ledger::ground_in` / `ground_out` and `world_in` book the
//! ground's water in and out of its bodies). `Books::check` holds every one to the gram or the mole.

use std::collections::BTreeMap;
use std::sync::Arc;

use super::hook::{Coupler, LiquidSim, Report as CReport};
use super::{React, V3};
use crate::world::grain::{self, Grain, Shape};
use crate::world::liquid::ground::{Ground, RainIn, Report as GReport};
use crate::world::liquid::Liquids;
use crate::world::makeup::{CompId, Makeup};
use crate::world::matter::N_EL;

/// What a tick cost, nanoseconds.
#[derive(Clone, Copy, Debug, Default)]
pub struct Costs {
    pub ticks: u64,
    pub ground_ns: u128,
    pub liquid_ns: u128,
    pub react_ns: u128,
}

impl Costs {
    pub fn per_tick_ms(&self) -> (f64, f64, f64) {
        let n = self.ticks.max(1) as f64;
        (self.ground_ns as f64 / 1e6 / n, self.liquid_ns as f64 / 1e6 / n, self.react_ns as f64 / 1e6 / n)
    }
}

/// The coupled region.
pub struct Wire {
    pub l: Liquids,
    pub gr: Ground,
    pub r: React,
    pub cp: Coupler,
    pub mk: Arc<Makeup>,
    /// Seconds of the coupled world run.
    pub time_s: f64,
    /// The liquid's seconds are run in calls of at most this (`Liquids::step`; infinity: one call a tick).
    pub liquid_chunk_s: f64,
    pub costs: Costs,
    pub last_ground: GReport,
    pub last_couple: CReport,
    /// Grams of ground water the ticks handed the chemistry, in (to the liquid) and out (soaked in).
    pub flows_in_g: i64,
    pub flows_out_g: i64,
    /// WIRE v2: the vapour and mist handed to the weather so far (`vapour_to_air`), mg.
    pub to_air_mg: i64,
    /// WIRE v2: each heat cell's temperature after the last boil (the heat a cell gained since is what boils its skin's pores: `boil_heat`).
    pub heat_prev: std::collections::HashMap<V3, f64>,
    /// WIRE v2: steam the last tick boiled out of the pores, grams; the last tick's flows between the ground and the liquid (`Ground::take_flows`).
    pub last_steam_g: i64,
    pub last_flows: Vec<crate::world::liquid::ground::Flow>,
    // the books at the start
    liquid0_g: i64,
    react0: [i128; N_EL],
    drawn0: BTreeMap<u32, i64>,
}

/// The books read together (see the module's doc).
#[derive(Clone, Debug)]
pub struct Books {
    /// The liquid's water now (mg: liquid, vapour, mist, carried and escaped) and what its ledger says it should be.
    pub liquid_mg: i64,
    pub liquid_expected_mg: i64,
    /// The ground's water now and what its book says it should be, grams; the columns whose store is off its book.
    pub ground_g: i64,
    pub ground_expected_g: i64,
    pub ground_columns_off: usize,
    /// WIRE v2: the sea water and brine standing in the pores now, and what its book says (seeded less let out).
    pub ground_static_g: i64,
    pub ground_static_expected_g: i64,
    /// WIRE v2: water pumped out of the liquid (`Liquids::pump`: its own ledger line), and steam the pores gave the liquid's air (of the ground's to it).
    pub pumped_g: i64,
    pub ground_steam_g: i64,
    pub liquid_ground_steam_g: i64,
    /// The ground's water handed to the liquid (net) by the ground's book and by the liquid's ledger.
    pub ground_to_liquid_g: i64,
    pub liquid_from_ground_g: i64,
    /// Rain: fallen, into the pores, onto the liquid (the ground's book), onto the liquid (the liquid's ledger).
    pub rain_fallen_g: i64,
    pub rain_pores_g: i64,
    pub rain_liquid_g: i64,
    pub liquid_rain_g: i64,
    /// The makeup's draw on the columns since the start, and the ground's book's draw: grams, and the columns where they differ.
    pub makeup_drawn_g: i64,
    pub ground_drawn_g: i64,
    pub draw_columns_off: usize,
    /// The chemistry's moles now and at the start (each element).
    pub react: [i128; N_EL],
    pub react0: [i128; N_EL],
    /// The ground water the chemistry took into its bodies and gave back (mol H, from `Ledger::ground_in` / `ground_out`), and the flows' grams.
    pub react_ground_in_h_mol: i128,
    pub react_ground_out_h_mol: i128,
    pub flows_in_g: i64,
    pub flows_out_g: i64,
}

impl Books {
    /// Every book against its own: Err names the first that is off and by how much.
    pub fn check(&self) -> Result<(), String> {
        if self.liquid_mg != self.liquid_expected_mg {
            return Err(format!("the liquid's water {} mg against its ledger's {} mg", self.liquid_mg, self.liquid_expected_mg));
        }
        if self.ground_g != self.ground_expected_g || self.ground_columns_off > 0 {
            return Err(format!("the ground's water {} g against its book's {} g ({} columns off)", self.ground_g, self.ground_expected_g, self.ground_columns_off));
        }
        if self.ground_static_g != self.ground_static_expected_g {
            return Err(format!("the pores' standing sea water {} g against its book's {} g", self.ground_static_g, self.ground_static_expected_g));
        }
        if self.ground_steam_g != self.liquid_ground_steam_g {
            return Err(format!("the pores' steam {} g by the ground, {} g by the liquid", self.ground_steam_g, self.liquid_ground_steam_g));
        }
        if self.ground_to_liquid_g != self.liquid_from_ground_g {
            return Err(format!("the ground gave {} g, the liquid took {} g", self.ground_to_liquid_g, self.liquid_from_ground_g));
        }
        if self.rain_pores_g + self.rain_liquid_g != self.rain_fallen_g || self.rain_liquid_g != self.liquid_rain_g {
            return Err(format!("rain {} g fell, {} g in the pores, {} g on the liquid ({} g by its ledger)", self.rain_fallen_g, self.rain_pores_g, self.rain_liquid_g, self.liquid_rain_g));
        }
        if self.makeup_drawn_g != self.ground_drawn_g || self.draw_columns_off > 0 {
            return Err(format!("the makeup's draw {} g against the ground's {} g ({} columns off)", self.makeup_drawn_g, self.ground_drawn_g, self.draw_columns_off));
        }
        if self.react != self.react0 {
            let d: Vec<i128> = (0..N_EL).map(|i| self.react[i] - self.react0[i]).collect();
            return Err(format!("the chemistry's moles moved: {d:?}"));
        }
        Ok(())
    }

    /// The whole water of the region and its ground, grams: the liquid's (all of it) and the ground's.
    pub fn water_g(&self) -> f64 {
        self.liquid_mg as f64 / 1000.0 + self.ground_g as f64
    }
}

/// The world-metre box of a region's cell.
pub fn cell_box(l: &Liquids, c: V3) -> ([f64; 3], [f64; 3]) {
    let r = l.region;
    let lo = [r.x0 + c[0] as f64 * r.h, r.y0 + c[1] as f64 * r.h, r.z0 + c[2] as f64 * r.h];
    (lo, [lo[0] + r.h, lo[1] + r.h, lo[2] + r.h])
}

impl Wire {
    /// WIRE v2, ONE WATER BOOK WITH THE AIR (the wire's side of the hand-over; the weather's side is specified in docs/WORLD-REACT.md "The wire"): the
    /// vapour and mist that left the liquid's box since the last call (the liquid's evaporation, its boiling and the ground's steam: `Gas::escaped_mg`),
    /// by the weather's cell over each column of the box's air (`AtmosRunoff::cell_of`), mg. The weather is to add it to its vapour (its `from_below`
    /// line); the wire books it as handed over (`to_air_mg`). Its pair is `AtmosRunoff` (`liquid::ground`): the water the weather's land bucket lets go,
    /// read as the ground's rain, so the water crosses each way once.
    pub fn vapour_to_air(&mut self, air: &crate::world::liquid::ground::AtmosRunoff) -> BTreeMap<usize, i64> {
        let gas = &mut self.l.gas;
        let cols = gas.take_escaped_by_column();
        let gnx = gas.n[0];
        let mut out: BTreeMap<usize, i64> = BTreeMap::new();
        for (c, &mg) in cols.iter().enumerate() {
            if mg == 0 {
                continue;
            }
            let (i, j) = (c % gnx, c / gnx);
            // LIVE CYCLE v2: the column's middle (a padded gas box reaches past the region)
            let (x, y) = gas.col_xy(&self.l.region, i, j);
            *out.entry(air.cell_of(x, y)).or_insert(0) += mg;
            self.to_air_mg += mg;
        }
        out
    }
}

/// WIRE v2: the heat for boiling the pore water of a rock cell the field holds (`liquid::ground::Ground::boil`'s `heat`). The field's cells are a metre:
/// a cell's mean warms slowly while the skin by its hot face is over the boil. The heat that boils is the heat the cell gained since the last boil
/// (`prev`: what came in through its hot face, the boiling front takes it first) and its own heat over the boil where its mean is over it, whichever is
/// more; the pores that boil are the share of the cell's 16 slabs over the boil (`Heat::skin`: from its hottest liquid face; the cell's own
/// temperature where it touches none) of `max_g`. The heat is taken out of the cell. Grams.
pub fn boil_heat(heat: &mut super::heat::Heat, prev: &std::collections::HashMap<V3, f64>, h3: f64, c: [usize; 3], t_sat: f64, e_g: f64, max_g: i64) -> i64 {
    let at = [c[0] as i32, c[1] as i32, c[2] as i32];
    let Some(cell) = heat.cells.get(&at).copied() else { return 0 };
    let n = 16;
    let slabs = heat.skin(at, n).unwrap_or_else(|| vec![cell.t; n]);
    let hot = slabs.iter().filter(|&&t| t > t_sat).count();
    if hot == 0 || !(e_g > 0.0) || max_g <= 0 {
        return 0;
    }
    let gained = prev.get(&at).map_or(0.0, |&t0| (cell.t - t0).max(0.0));
    let avail = gained.max(cell.t - t_sat).max(0.0) * cell.cap * h3;
    let by_heat = (avail / e_g).floor() as i64;
    let by_pores = max_g * hot as i64 / n as i64;
    let g = by_heat.min(by_pores).max(0);
    if g > 0
        && let Some(cl) = heat.cells.get_mut(&at)
    {
        cl.t -= g as f64 * e_g / (cl.cap * h3);
    }
    g
}

/// FNV-1a over bytes.
fn fnv(h: &mut u64, b: &[u8]) {
    for &x in b {
        *h ^= u64::from(x);
        *h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
}

impl Wire {
    /// Couple a liquid region and its ground water (seeded: `Ground::seed`) to the chemistry. The books start here: the makeup's draw is read from
    /// its value now, so the wire's own draw is what it adds.
    pub fn new(l: Liquids, gr: Ground, r: React, cp: Coupler, mk: Arc<Makeup>) -> Wire {
        let (liq, vap, mist) = l.water_total_g();
        let liquid0_g = liq;
        let _ = (vap, mist);
        let react0 = r.total_closed();
        let drawn0 = gr.book.columns().into_iter().filter(|&c| c != u32::MAX).map(|c| (c, mk.ground_drawn_g(c))).collect();
        Wire {
            l,
            gr,
            r,
            cp,
            mk,
            time_s: 0.0,
            liquid_chunk_s: f64::INFINITY,
            costs: Costs::default(),
            last_ground: GReport::default(),
            last_couple: CReport::default(),
            flows_in_g: 0,
            flows_out_g: 0,
            last_steam_g: 0,
            to_air_mg: 0,
            heat_prev: std::collections::HashMap::new(),
            last_flows: Vec::new(),
            liquid0_g,
            react0,
            drawn0,
        }
    }

    /// One tick (see the module's doc): `ground_dt` seconds of the ground and the chemistry, `liquid_s` of the liquid.
    pub fn tick(&mut self, ground_dt: f64, liquid_s: f64, rain: Option<&dyn RainIn>) {
        let t = std::time::Instant::now();
        self.last_ground = self.gr.step(&mut self.l, ground_dt, rain);
        self.costs.ground_ns += t.elapsed().as_nanos();
        let t = std::time::Instant::now();
        let mut left = liquid_s;
        while left > 1.0e-12 {
            let d = left.min(self.liquid_chunk_s);
            self.l.step(d);
            left -= d;
        }
        self.costs.liquid_ns += t.elapsed().as_nanos();
        let t = std::time::Instant::now();
        let flows = self.gr.take_flows();
        for f in &flows {
            if f.grams > 0 {
                self.flows_in_g += f.grams;
            } else {
                self.flows_out_g -= f.grams;
            }
        }
        self.last_couple = self.cp.couple_with(&mut self.r, &mut self.l, ground_dt, &flows);
        self.last_flows = flows;
        // WIRE v2: pore water in rock the heat field holds over its boil turns to steam (`Ground::boil`), its heat taken out of the field
        if !self.r.heat.cells.is_empty() {
            let heat = &mut self.r.heat;
            let h3 = heat.h.powi(3);
            let prev = &self.heat_prev;
            self.last_steam_g = self.gr.boil(&mut self.l, &mut |c, t_sat, e_g, max_g| boil_heat(heat, prev, h3, c, t_sat, e_g, max_g));
            self.heat_prev = self.r.heat.cells.iter().map(|(&k, c)| (k, c.t)).collect();
        } else {
            self.last_steam_g = 0;
        }
        // WIRE v3: what the boiled pore water held stays in the rock: the column's ground water's solutes, the sea's salts, a brine's
        for f in self.gr.take_boiled() {
            let Some(book) = super::hook::Coupler::pore_book(&self.mk, self.cp.sea.as_ref(), &mut self.cp.ground_carry, f.column, f.kind, f.pore_col, f.grams) else {
                continue;
            };
            let n = (f.grams as f64 / super::book::m_h2o()).round() as i64;
            let at = [f.cell[0] as i32, f.cell[1] as i32, f.cell[2] as i32];
            self.r.lay_pore_salts(at, &book, n, f.kind == 2);
        }
        self.gr.sync_draws(&self.mk);
        self.costs.react_ns += t.elapsed().as_nanos();
        self.costs.ticks += 1;
        self.time_s += ground_dt;
    }

    /// Dig a cell of the region open: the liquid's cell opens (`Liquids::dig`), the ground lets its pore water out into it (`Ground::dig`, booked as
    /// the ground's), and a rock the chemistry ran there leaves its books with what it is now (booked out of `Ledger::world_in`: the dug rock goes to
    /// the haul as the chemistry made it). Returns the grams of pore water let out and the chemistry's rock (None: the cell was not rock).
    pub fn dig(&mut self, c: [usize; 3]) -> Option<(i64, Option<super::Rock>)> {
        let g = self.gr.dig(&mut self.l, c[0], c[1], c[2])?;
        self.gr.sync_draws(&self.mk);
        let rk = self.r.rocks.remove(&[c[0] as i32, c[1] as i32, c[2] as i32]);
        if let Some(rk) = &rk {
            let e = rk.book.elements();
            for i in 0..N_EL {
                self.r.ledger.world_in[i] -= e[i];
            }
        }
        Some((g, rk))
    }

    /// The books now (see `Books`).
    pub fn books(&self) -> Books {
        let l = &self.l;
        let (liq, vap, mist) = l.water_total_g();
        let liquid_mg = liq * 1000 + vap + mist + l.gas.carry_mg + l.gas.escaped_mg;
        let led = l.ledger;
        let liquid_expected_mg = (self.liquid0_g + led.water_in_g - led.water_out_g + led.ground_in_g - led.ground_out_g + led.rain_g - led.pumped_g) * 1000;
        let store = self.gr.store_by_column();
        let b = &self.gr.book;
        let mut ground_expected_g = 0;
        let mut off = 0;
        for c in b.columns() {
            let e = b.expected(c);
            ground_expected_g += e;
            if store.get(&c).copied().unwrap_or(0) != e {
                off += 1;
            }
        }
        let mut makeup_drawn_g = 0;
        let mut ground_drawn_g = 0;
        let mut draw_off = 0;
        for c in b.columns() {
            if c == u32::MAX {
                continue;
            }
            let m = self.mk.ground_drawn_g(c) - self.drawn0.get(&c).copied().unwrap_or(0);
            let g = b.draw(c);
            makeup_drawn_g += m;
            ground_drawn_g += g;
            if m != g {
                draw_off += 1;
            }
        }
        let h = crate::world::matter::ELS.iter().position(|&e| e == crate::world::matter::El::H).unwrap_or(0);
        Books {
            liquid_mg,
            liquid_expected_mg,
            ground_g: self.gr.total_g(),
            ground_expected_g,
            ground_columns_off: off,
            ground_static_g: self.gr.static_g,
            ground_static_expected_g: b.static_seeded_g - b.static_out_g,
            pumped_g: led.pumped_g,
            ground_steam_g: b.steam_g.values().sum::<i64>() + b.static_steam_g,
            liquid_ground_steam_g: led.ground_steam_g,
            ground_to_liquid_g: b.all_to_liquid_g(),
            liquid_from_ground_g: led.ground_in_g - led.ground_out_g,
            rain_fallen_g: b.rain_fallen_g,
            rain_pores_g: b.rain_g.values().sum(),
            rain_liquid_g: b.rain_liquid_g,
            liquid_rain_g: led.rain_g,
            makeup_drawn_g,
            ground_drawn_g,
            draw_columns_off: draw_off,
            react: self.r.total_closed(),
            react0: self.react0,
            react_ground_in_h_mol: self.r.ledger.ground_in[h],
            react_ground_out_h_mol: self.r.ledger.ground_out[h],
            flows_in_g: self.flows_in_g,
            flows_out_g: self.flows_out_g,
        }
    }

    /// A digest of the whole coupled state: every cell's water and lava and their temperatures' bits, the ground's water by column, the chemistry's
    /// totals, every rock's and body's book, the makeup's draw since the wire's start. Two runs, or one run on 1 and on N threads, agree to the bit iff it agrees.
    pub fn digest(&self) -> u64 {
        let p = self.digest_parts();
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for x in p {
            fnv(&mut h, &x.to_le_bytes());
        }
        h
    }

    /// The digest's parts: the liquid's cells, the ground's water and the makeup's draw, the chemistry's rocks, its bodies.
    pub fn digest_parts(&self) -> [u64; 4] {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        let [nx, ny, nz] = self.l.region.n;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let c = [i, j, k];
                    let (w, lv) = self.l.grams(i, j, k);
                    let (tw, tl) = LiquidSim::temps(&self.l, c);
                    fnv(&mut h, &w.to_le_bytes());
                    fnv(&mut h, &lv.to_le_bytes());
                    if w > 0 {
                        fnv(&mut h, &tw.to_bits().to_le_bytes());
                    }
                    if lv > 0 {
                        fnv(&mut h, &tl.to_bits().to_le_bytes());
                    }
                    fnv(&mut h, &[u8::from(LiquidSim::is_rock(&self.l, c))]);
                }
            }
        }
        let liquid = h;
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for (c, g) in self.gr.store_by_column() {
            fnv(&mut h, &c.to_le_bytes());
            fnv(&mut h, &g.to_le_bytes());
            fnv(&mut h, &(self.mk.ground_drawn_g(c) - self.drawn0.get(&c).copied().unwrap_or(0)).to_le_bytes());
        }
        // WIRE v2: the sea water standing in the pores
        fnv(&mut h, &self.gr.static_g.to_le_bytes());
        let ground = h;
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for x in self.r.total() {
            fnv(&mut h, &x.to_le_bytes());
        }
        for (at, rk) in &self.r.rocks {
            fnv(&mut h, format!("{at:?}{:?}{:?}", rk.book, rk.rind).as_bytes());
        }
        for (at, e) in &self.r.pore_salts {
            fnv(&mut h, format!("{at:?}{e:?}").as_bytes());
        }
        let rocks = h;
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for b in &self.r.bodies {
            fnv(&mut h, format!("{:?}", b.book).as_bytes());
            fnv(&mut h, &b.t_k.to_bits().to_le_bytes());
        }
        [liquid, ground, rocks, h]
    }

    /// Write what the chemistry made into the grain store (`React::commit`, `Grain::place` over each changed rock's cell, as the makeup's own
    /// composition), the region's cells being the store's cells of the same edge. Returns each placed cell, its composition and the edit's net kg.
    pub fn commit_to_grain<G: grain::Ground>(&mut self, g: &mut Grain<G>) -> Vec<(V3, CompId, f64)> {
        let res = self.l.region.h.log2().round() as i8;
        let mut out = Vec::new();
        for (at, id) in self.r.commit() {
            let mat = self.r.rocks.get(&at).map(|r| r.mat).unwrap_or_else(|| self.mk.mat_of(id));
            let (lo, hi) = cell_box(&self.l, at);
            let e = g.place(Shape::Box { lo, hi }, res, mat, id, false);
            out.push((at, id, e.net_kg()));
        }
        out
    }
}
