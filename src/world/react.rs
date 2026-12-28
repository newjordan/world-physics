//! The live chemistry of the world: what happens, voxel by voxel, where its liquids, heat and air touch its rock.
//!
//! The chemistry modules (`chem::*`) hold the sourced laws: the quench of lava against water and the palagonitisation of
//! its glass (`chem::quench`, Gislason & Oelkers via `chem::rate`), calcite and aragonite against CO2-bearing water (the
//! PWP rate, `chem::rate`; the carbonate system of `chem::weather` / `chem::speleo`), the evaporite sequence of a drying
//! water (Pitzer, `chem::brine`), the balanced reactions (`chem::reaction`) and the ds62 Gibbs energies
//! (`chem::thermo`). This module runs them in play, on the voxels that touch something, and writes what they make back
//! as compositions with exact element books.
//!
//! - `book`: a voxel's book (whole moles: a `chem::layer::Layer` plus what no reaction here moves) and a water body's
//!   (whole moles of every element, its water's H and O included), to and from `makeup::Comp`.
//! - `overlay`: the compositions the reactions make, registered at run time (`&self`, so a shared `Arc` takes them), keyed
//!   by the world's `CompKey` they came from and the exact book they hold (`MadeKey`).
//! - `heat`: a sparse temperature field in the rock round lava and hot water (implicit conduction, the mechanics
//!   table's conductivities, the makeup's heat capacities).
//! - `air`: the air's chemistry from the world (its O2 from the cosmos's breath; its CO2 from the realm's own sea).
//! - `rx`: the reactions, each with its source.
//! - `hook`: the trait the liquid sim is coupled through, and its implementation over `liquid::Liquids`.
//! - `png`: diagnostic pictures (a plain PNG writer, no dependency).
//! - `wire` (WIRE): one loop over the liquids, the ground's water (`liquid::ground`), the chemistry, the makeup's ground-water book and the grain store,
//!   with the books of all of them read together.
//!
//! Exactness: every reaction moves whole moles from one book to another (a rock, a water body, the air's ledger), so the
//! sum over all books is constant to the mole (tested). Only the first reading of a world composition into a book
//! (`RockBook::of_comp`) rounds, once: the book is then the voxel's chemistry.

pub mod air;
pub mod book;
pub mod heat;
pub mod hook;
pub mod overlay;
pub mod png;
pub mod rx;
pub mod wire;

use std::collections::BTreeMap;
use std::sync::Arc;

use super::chem::quench::Rind;
use super::makeup::Comp;
use super::matter::N_EL;
use super::voxel::Mat;

pub use air::Air;
pub use book::{RockBook, WaterBook};
pub use heat::Heat;
pub use overlay::{AnyKey, Comps, MadeKey, Overlay, OVERLAY_BASE};

/// A voxel's place on the lattice the engine runs on (integer cell coordinates; the caller says what a cell is).
pub type V3 = [i32; 3];

/// Seconds in a year (the Julian year, as `chem::quench::YEAR_S`).
pub const YEAR_S: f64 = super::chem::quench::YEAR_S;

/// A rock voxel the chemistry is running on.
#[derive(Clone, Debug)]
pub struct Rock {
    pub book: RockBook,
    /// How much of the book's glass is gel and matured palagonite (`chem::quench::Rind`).
    pub rind: Rind,
    /// The composition it was read from, and its voxel class.
    pub from: AnyKey,
    pub mat: Mat,
    pub name: String,
    /// Its volume, m3 (the cell's): a composition's density is its book's mass over this.
    pub volume_m3: f64,
    pub porosity: f64,
    /// Sub-mole remainders of the rate laws, carried to the next step (whole moles are moved, the rest waits).
    pub carry: Carry,
    /// The book changed since its composition was last registered.
    pub dirty: bool,
    /// Moles laid on it in order (an evaporite crust's or a speleothem's sequence: the phase and its moles).
    pub laid: Vec<(super::chem::phase::Phase, i64)>,
    /// Grams of lava set into it so far (a cell the liquid sim is setting lava in: `hook`).
    pub set_g: i64,
}

/// Fractions of a mole each rate law has run but not yet moved.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Carry {
    pub carbonate: f64,
    pub pyrite: f64,
    /// The palagonite law's summed k t since its last whole mole; the olivine the voxel held when water first reached it
    /// (the shrinking core's start).
    pub glass_kt: f64,
    pub olivine0: f64,
    /// The shrinking core's progress 1 - (1 - x)^(1/3) of each slab of the voxel from its wetted face in (`rx::NSUB_SKIN`:
    /// REACT v2), the olivine moles counted reacted, the fayalite share at the start, the fayalite owed to magnetite (moles,
    /// a fraction carried), and the H2 per gram of the olivine the last step reacted (its slabs', weighted by what each
    /// reacted).
    pub core: [f64; rx::NSUB_SKIN],
    pub h2_g: f64,
    pub reacted: f64,
    pub fa_share0: f64,
    pub mag_fa: f64,
}

/// A water body: a connected water the engine holds well mixed (judgment: one chemistry per body; a sea, a pool, a
/// spring's water).
#[derive(Clone, Debug)]
pub struct Body {
    pub book: WaterBook,
    pub t_k: f64,
    /// Its surface open to the air, m2 (degassing, evaporation), and the air over it.
    pub open_m2: f64,
    pub air: Air,
    /// Pressure at its middle, Pa (the air's plus its own depth).
    pub p_pa: f64,
    /// A body the size of a sea: its chemistry is held at its own start (it is far larger than anything a region does to
    /// it; what it gives and takes is booked in `Ledger::sea_in`).
    pub reservoir: bool,
    /// The floor its salts fall on when it dries (voxels; the crust's moles are shared among them).
    pub floor: Vec<V3>,
    pub name: String,
    /// What its rate laws have run but not yet moved.
    pub carry_co2: f64,
    /// REACT v2: a water open to the realm's sea (a region's sea that runs on past the region's edge): the e-folding time, s,
    /// on which its water is replaced by the realm's own sea (`React::sea`; `open_sea_time_s`); 0: closed.
    pub open_sea_s: f64,
    /// The time its exchange has run but not yet moved, s.
    pub sea_dt_s: f64,
}

/// Okubo (1971) Eq. 3 (via Nordam et al., arXiv:2009.12954, eq. A.7; `source notes: react2.md`): the variance of a dye
/// patch in the sea's surface layer grows as sigma2 = 0.0108 t^2.34 (cm2, t in s), over dye releases of 100 m to 10 km and
/// hours to weeks.
pub const OKUBO_A: f64 = 0.0108;
pub const OKUBO_N: f64 = 2.34;

/// The time on which a region's sea of horizontal scale `l_m` is replaced by the open sea's: the time a patch's variance
/// takes to grow to the region's scale squared, by Okubo's law. judgment: that reading of the exchange (dispersion across the
/// body's own scale); a scale under Okubo's 100 m is extrapolated. 48 m: 2.7 hours.
pub fn open_sea_time_s(l_m: f64) -> f64 {
    let l_cm = l_m.max(0.0) * 100.0;
    libm::pow(l_cm * l_cm / OKUBO_A, 1.0 / OKUBO_N)
}

/// judgment (numerics): an open sea's exchange moves whole moles once it has run for this share of its e-folding time, so a
/// play step of a second does not round every minor element's exchange to nought.
pub const SEA_EXCHANGE_MIN: f64 = 0.01;

/// Where a rock voxel touches something.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Side {
    Body(usize),
    /// The air (the engine's `Air`), through this many m2.
    Air,
    Lava { t_k: f64 },
}

/// One face of contact: a rock voxel, what it touches, and the area, m2.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Link {
    pub rock: V3,
    pub to: Side,
    pub area_m2: f64,
}

/// Everything that left or entered the books of the rocks and bodies (moles of each element), and what each process did.
#[derive(Clone, Debug, PartialEq)]
pub struct Ledger {
    /// Moles of each element given to the air (CO2, water vapour, H2; negative: taken from it).
    pub air: [i128; N_EL],
    /// Moles of each element that came into the engine's books from outside its bodies: what a reservoir body (the sea) gave
    /// a rock (negative: took from it), every water that came into the engine's bodies from the world (the liquid's new
    /// water, the sea or the fresh), and what an open sea's exchange brought in less what it carried off (`Body::open_sea_s`).
    /// REACT v2: the coupler booked the world's water given to a body with the wrong sign (as taken), so `total()` held only
    /// from the end of a coupled entry; it now holds through it.
    pub sea_in: [i128; N_EL],
    /// Moles of each element lava brought into the engine's rocks as it set (the liquid sim's, outside these books).
    pub lava_in: [i128; N_EL],
    /// WIRE: moles of each element the ground's water brought into the bodies (springs, seeps, a cave's or a pit's walls: the column's own pore water,
    /// `liquid::ground`), and what the bodies' water carried into the ground soaking in (its water and what is in it).
    pub ground_in: [i128; N_EL],
    pub ground_out: [i128; N_EL],
    /// WIRE: moles of each element of the world's rock the engine started running (`add_rock`: a wall the water reached), less a rock dug out
    /// (`wire::Wire::dig`). Not in `total()`, whose
    /// tests read a rock read in as the engine's own; `total_closed()` takes it out, so it holds from the engine's start through every wall reached.
    pub world_in: [i128; N_EL],
    pub co2_out_mol: i128,
    pub vapour_mol: i128,
    pub h2_mol: i128,
    /// Moles of glass silicon converted to gel palagonite; CaCO3 moles dissolved (positive) and laid (negative), by
    /// calcite and aragonite; salts laid; chrysotile, brucite and magnetite made; pyrite oxidised.
    pub glass_si_mol: i128,
    pub calcite_net_mol: i128,
    pub aragonite_net_mol: i128,
    pub salts: BTreeMap<super::chem::phase::Phase, i128>,
    pub chrysotile_mol: i128,
    pub brucite_mol: i128,
    pub magnetite_mol: i128,
    pub pyrite_mol: i128,
}

impl Default for Ledger {
    fn default() -> Ledger {
        Ledger {
            air: [0; N_EL],
            sea_in: [0; N_EL],
            lava_in: [0; N_EL],
            ground_in: [0; N_EL],
            ground_out: [0; N_EL],
            world_in: [0; N_EL],
            co2_out_mol: 0,
            vapour_mol: 0,
            h2_mol: 0,
            glass_si_mol: 0,
            calcite_net_mol: 0,
            aragonite_net_mol: 0,
            salts: BTreeMap::new(),
            chrysotile_mol: 0,
            brucite_mol: 0,
            magnetite_mol: 0,
            pyrite_mol: 0,
        }
    }
}

/// The engine's settings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cfg {
    /// A cell's edge, m.
    pub h: f64,
    /// The olivine grain diameter where a book says none, m (judgment: 1 mm, a medium-grained gabbro's crystals).
    pub grain_m: f64,
}

impl Default for Cfg {
    fn default() -> Cfg {
        Cfg { h: 1.0, grain_m: 1.0e-3 }
    }
}

/// The engine: the voxels the chemistry is running on, the waters they touch, the rock's heat, the air.
pub struct React {
    pub cfg: Cfg,
    pub air: Air,
    pub rocks: BTreeMap<V3, Rock>,
    pub bodies: Vec<Body>,
    pub heat: Heat,
    pub overlay: Arc<Overlay>,
    pub ledger: Ledger,
    /// The engine's clock, s.
    pub time_s: f64,
    /// Rock voxel-steps run, and the time they took (the kernels only), ns.
    pub voxel_steps: u64,
    pub kernel_ns: u128,
    /// Where each body's next remainder mole of a salt falls on its floor (turns round it, so no cell gathers them).
    pub turns: BTreeMap<usize, usize>,
    /// REACT v2: the realm's own sea (`makeup::SeaRec`: its moles and kilograms), the water an open body exchanges with.
    pub sea: Option<([i64; N_EL], f64)>,
    /// WIRE v3: the solutes pore water left in the rock where it boiled (the column's ground water's, the sea's or a basin's brine), moles by element
    /// per voxel: the chemistry's, booked in through `Ledger::ground_in` (the sea's: `sea_in`).
    pub pore_salts: BTreeMap<V3, [i64; N_EL]>,
}

impl React {
    pub fn new(cfg: Cfg, air: Air, overlay: Arc<Overlay>) -> React {
        let heat = Heat::new(cfg.h, air.t_k);
        React { cfg, air, rocks: BTreeMap::new(), bodies: Vec::new(), heat, overlay, ledger: Ledger::default(), time_s: 0.0, voxel_steps: 0, kernel_ns: 0, turns: BTreeMap::new(), sea: None, pore_salts: BTreeMap::new() }
    }

    /// Start running the chemistry on a rock voxel of a world composition (`kg` of it, in a cell of `volume_m3`); a voxel
    /// already running is left as it is.
    pub fn add_rock(&mut self, at: V3, comp: &Comp, key: AnyKey, volume_m3: f64) -> &mut Rock {
        let kg = comp.density * volume_m3;
        if !self.rocks.contains_key(&at) {
            let e = RockBook::of_comp(comp, kg).elements();
            for i in 0..N_EL {
                self.ledger.world_in[i] += e[i];
            }
        }
        self.rocks.entry(at).or_insert_with(|| Rock {
            book: RockBook::of_comp(comp, kg),
            rind: Rind::default(),
            from: key,
            mat: comp.mat,
            name: comp.name.clone(),
            volume_m3,
            porosity: comp.porosity,
            carry: Carry::default(),
            dirty: false,
            laid: Vec::new(),
            set_g: 0,
        })
    }

    /// Start a rock voxel from a book (lava set in a cell: `hook`).
    pub fn put_rock(&mut self, at: V3, rock: Rock) {
        self.rocks.insert(at, rock);
    }

    /// Lava set into a voxel: its book joins the voxel's (made if it is new), booked as come from the liquid sim
    /// (`Ledger::lava_in`).
    pub fn set_lava(&mut self, at: V3, book: &RockBook, grams: i64, mat: Mat, name: &str, volume_m3: f64) {
        let e = book.elements();
        for i in 0..N_EL {
            self.ledger.lava_in[i] += e[i];
        }
        let r = self.rocks.entry(at).or_insert_with(|| Rock {
            book: RockBook::default(),
            rind: Rind::default(),
            from: AnyKey::Lava,
            mat,
            name: name.into(),
            volume_m3,
            porosity: 0.0,
            carry: Carry::default(),
            dirty: true,
            laid: Vec::new(),
            set_g: 0,
        });
        let l = &mut r.book.layer;
        for &(p, n) in &book.layer.phases {
            l.add(p, n).expect("set lava's phases fit");
        }
        if let Some(g) = &book.layer.glass {
            l.add_glass(g).expect("set lava's glass fits");
        }
        if l.grain_log2_um == 0 || book.layer.glass.is_some() {
            l.grain_log2_um = book.layer.grain_log2_um;
            l.origin = book.layer.origin;
        }
        l.pore_water += book.layer.pore_water;
        for i in 0..N_EL {
            l.solutes[i] += book.layer.solutes[i];
            r.book.inert[i] += book.inert[i];
        }
        r.set_g += grams;
        r.dirty = true;
    }

    pub fn add_body(&mut self, b: Body) -> usize {
        self.bodies.push(b);
        self.bodies.len() - 1
    }

    /// REACT v2. Drop the bodies whose books are empty (a water merged into another leaves its old body with nothing) and
    /// that `keep` does not name (a water of a few grams, under a mole, is a body with an empty book that is still there):
    /// returns each old index's new one (`None`: dropped). A reservoir is never dropped. Every index into `bodies` the
    /// caller holds must be mapped through the result (`hook::Coupler` does its own); `turns` is mapped here.
    pub fn prune_bodies(&mut self, keep: &dyn Fn(usize) -> bool) -> Vec<Option<usize>> {
        let mut map = Vec::with_capacity(self.bodies.len());
        let mut kept = Vec::with_capacity(self.bodies.len());
        for (i, b) in std::mem::take(&mut self.bodies).into_iter().enumerate() {
            if !b.reservoir && !keep(i) && b.book.el.iter().all(|&x| x == 0) {
                map.push(None);
            } else {
                map.push(Some(kept.len()));
                kept.push(b);
            }
        }
        self.bodies = kept;
        self.turns = std::mem::take(&mut self.turns).into_iter().filter_map(|(b, t)| map.get(b).copied().flatten().map(|nb| (nb, t))).collect();
        map
    }

    /// The rock's temperature: the heat field's where it holds the voxel; else the water it is wet by through a face (a
    /// wall), else the ground's (the field's far temperature: a voxel reached only through its pores, `area_m2` nought, is
    /// as warm as the rock it is in).
    pub fn rock_t(&self, at: V3, links: &[Link]) -> f64 {
        if let Some(t) = self.heat.t(at) {
            return t;
        }
        for l in links {
            if l.rock == at
                && l.area_m2 > 0.0
                && let Side::Body(b) = l.to
            {
                return self.bodies[b].t_k;
            }
        }
        self.heat.far_k
    }

    /// Every element of every book the engine holds, plus what it gave the air and took from the sea: constant to the
    /// mole through any reaction (the test of exactness).
    pub fn total(&self) -> [i128; N_EL] {
        let mut t = [0i128; N_EL];
        for r in self.rocks.values() {
            let e = r.book.elements();
            for i in 0..N_EL {
                t[i] += e[i];
            }
        }
        for b in &self.bodies {
            for i in 0..N_EL {
                t[i] += i128::from(b.book.el[i]);
            }
        }
        for e in self.pore_salts.values() {
            for i in 0..N_EL {
                t[i] += i128::from(e[i]);
            }
        }
        for i in 0..N_EL {
            t[i] += self.ledger.air[i] - self.ledger.sea_in[i] - self.ledger.lava_in[i] - self.ledger.ground_in[i] + self.ledger.ground_out[i];
        }
        t
    }

    /// WIRE v3: lay what boiled pore water leaves in the rock at `at` (its book less its water: `book` is the boiled water's whole book, `h2o_mol` its
    /// water's moles); booked in from the ground (`ground_in`) or the sea (`sea_in`). Returns the moles laid.
    pub fn lay_pore_salts(&mut self, at: V3, book: &book::WaterBook, h2o_mol: i64, from_sea: bool) -> [i64; N_EL] {
        use crate::world::matter::El;
        let mut e = book.el;
        let n = h2o_mol.max(0).min(e[El::O as usize]).min(e[El::H as usize] / 2);
        e[El::H as usize] -= 2 * n;
        e[El::O as usize] -= n;
        if e.iter().all(|&x| x == 0) {
            return e;
        }
        let slot = self.pore_salts.entry(at).or_insert([0; N_EL]);
        for i in 0..N_EL {
            slot[i] += e[i];
            if from_sea {
                self.ledger.sea_in[i] += i128::from(e[i]);
            } else {
                self.ledger.ground_in[i] += i128::from(e[i]);
            }
        }
        e
    }

    /// WIRE: `total()` less the world's rock the engine started running (`Ledger::world_in`): constant from the engine's start, through walls reached.
    pub fn total_closed(&self) -> [i128; N_EL] {
        let mut t = self.total();
        for i in 0..N_EL {
            t[i] -= self.ledger.world_in[i];
        }
        t
    }

    /// Advance every reaction on every linked rock voxel and every body by `dt_s` seconds at the present temperatures
    /// (play: seconds; fast-forward: `fast_forward`). Returns the rock voxels whose books changed.
    pub fn step(&mut self, links: &[Link], dt_s: f64) -> Vec<V3> {
        let t0 = std::time::Instant::now();
        self.exchange_open_sea(dt_s);
        let mut changed = Vec::new();
        // per body: what its water is (computed once a step, shared by every voxel it touches)
        // links grouped by rock
        let mut by_rock: BTreeMap<V3, Vec<Link>> = BTreeMap::new();
        let mut carb = vec![false; self.bodies.len()];
        for l in links {
            by_rock.entry(l.rock).or_default().push(*l);
            if let Side::Body(b) = l.to
                && let Some(r) = self.rocks.get(&l.rock)
                && (r.book.layer.mol_of(super::chem::phase::Phase::Calcite) > 0 || r.book.layer.mol_of(super::chem::phase::Phase::Aragonite) > 0)
            {
                carb[b] = true;
            }
        }
        let views: Vec<rx::WaterView> = self.bodies.iter().enumerate().map(|(b, x)| {
            let v = rx::WaterView::of(x);
            if carb[b] { v.with_pwp() } else { v }
        }).collect();
        let mut steps = 0u64;
        for (at, ls) in &by_rock {
            let t_k = self.rock_t(*at, ls);
            let Some(rock) = self.rocks.get_mut(at) else { continue };
            steps += 1;
            let mut any = false;
            for l in ls {
                match l.to {
                    Side::Body(bi) => {
                        let body = &mut self.bodies[bi];
                        let v = &views[bi];
                        any |= rx::palagonite(rock, body, v, t_k, dt_s, &mut self.ledger);
                        any |= rx::carbonate(rock, body, v, t_k, l.area_m2, dt_s, &mut self.ledger);
                        // a wall (a face of contact) reacts through its skin's temperatures; a voxel reached through its
                        // pores at its own
                        let skin = if l.area_m2 > 0.0 { self.heat.skin(*at, rx::NSUB_SKIN) } else { None };
                        let temps = skin.unwrap_or_else(|| vec![t_k]);
                        any |= rx::serpentine(rock, body, &temps, dt_s, self.cfg.grain_m, &mut self.ledger);
                        any |= rx::pyrite(rock, &self.air, Some((body, v)), l.area_m2, dt_s, &mut self.ledger);
                    }
                    Side::Air => {
                        any |= rx::pyrite(rock, &self.air, None, l.area_m2, dt_s, &mut self.ledger);
                    }
                    Side::Lava { .. } => {}
                }
            }
            if any {
                rock.dirty = true;
                changed.push(*at);
            }
        }
        // the bodies: CO2 to (or from) the air, evaporation and its salts (laid on the body's floor; a body without one lays
        // them on the rock it touches)
        for bi in 0..self.bodies.len() {
            let crust = rx::body_step(&mut self.bodies[bi], &views[bi], dt_s, &mut self.ledger);
            if !crust.is_empty() {
                let floor = if self.bodies[bi].floor.is_empty() {
                    let f: Vec<V3> = by_rock.iter().filter(|(_, ls)| ls.iter().any(|l| l.to == Side::Body(bi))).map(|(at, _)| *at).collect();
                    Some(f)
                } else {
                    None
                };
                changed.extend(self.lay_crust(bi, &crust, floor.as_deref()));
            }
        }
        self.time_s += dt_s;
        self.voxel_steps += steps;
        self.kernel_ns += t0.elapsed().as_nanos();
        changed.sort();
        changed.dedup();
        changed
    }

    /// REACT v2. Every open body (`Body::open_sea_s`) gives the share 1 - exp(-t / tau) of its water and what is in it to the
    /// realm's sea and takes as much water of the realm's sea (its moles scaled to the same moles of H2O), once its exchange
    /// has run `SEA_EXCHANGE_MIN` of tau (until then the time is carried). Whole moles, booked in `Ledger::sea_in`.
    pub fn exchange_open_sea(&mut self, dt_s: f64) {
        let Some((sea_el, sea_kg)) = self.sea else { return };
        let sea_w = WaterBook::of_sea_moles(&sea_el, sea_kg, 1.0).water_mol() as f64;
        if sea_w <= 0.0 {
            return;
        }
        for b in self.bodies.iter_mut() {
            if b.reservoir || b.open_sea_s <= 0.0 {
                continue;
            }
            b.sea_dt_s += dt_s;
            if b.sea_dt_s < SEA_EXCHANGE_MIN * b.open_sea_s {
                continue;
            }
            let f = -libm::expm1(-b.sea_dt_s / b.open_sea_s);
            b.sea_dt_s = 0.0;
            let mut out = WaterBook { el: [0; N_EL] };
            for i in 0..N_EL {
                out.el[i] = ((b.book.el[i] as f64 * f).round() as i64).clamp(0, b.book.el[i].max(0));
            }
            let w = out.water_mol();
            if w <= 0 {
                continue;
            }
            let inn = WaterBook::of_sea_moles(&sea_el, sea_kg, w as f64 / sea_w);
            for i in 0..N_EL {
                b.book.el[i] += inn.el[i] - out.el[i];
                self.ledger.sea_in[i] += i128::from(inn.el[i] - out.el[i]);
            }
        }
    }

    /// Lay a body's salts on its floor voxels: each salt's moles shared among them (largest remainders), in the order laid.
    fn lay_crust(&mut self, bi: usize, salts: &[(super::chem::phase::Phase, i64)], fallback: Option<&[V3]>) -> Vec<V3> {
        let floor = match fallback {
            Some(f) => f.to_vec(),
            None => self.bodies[bi].floor.clone(),
        };
        // judgment: a body with no floor and no rock keeps its salts dissolved (they are given back to its water)
        if floor.is_empty() {
            for &(p, mol) in salts {
                for &(e, n) in super::chem::phase::formula(p) {
                    self.bodies[bi].book.el[e as usize] += i64::from(n) * mol;
                }
            }
            return Vec::new();
        }
        let n = floor.len() as i64;
        let mut out = Vec::new();
        for &(p, mol) in salts {
            let (each, rest) = (mol / n, mol % n);
            let turn = *self.turns.get(&bi).unwrap_or(&0) as i64;
            self.turns.insert(bi, ((turn + rest) % n) as usize);
            for (i, v) in floor.iter().enumerate() {
                // the remainder goes to `rest` cells from the body's turn on, so no cell gathers every remainder
                let m = each + i64::from((i as i64 - turn).rem_euclid(n) < rest);
                if m == 0 {
                    continue;
                }
                let rock = self.rocks.entry(*v).or_insert_with(|| Rock {
                    book: RockBook::default(),
                    rind: Rind::default(),
                    from: AnyKey::Crust,
                    mat: super::voxel::AIR,
                    name: "salt crust".into(),
                    volume_m3: self.cfg.h.powi(3),
                    porosity: 0.0,
                    carry: Carry::default(),
                    dirty: true,
                    laid: Vec::new(),
                    set_g: 0,
                });
                rock.book.layer.add(p, m).expect("a salt's moles fit");
                match rock.laid.last_mut() {
                    Some(last) if last.0 == p => last.1 += m,
                    _ => rock.laid.push((p, m)),
                }
                rock.dirty = true;
                out.push(*v);
            }
        }
        out
    }

    /// Fast-forward: the same laws over `years` at the present temperatures and contacts, in steps that grow from
    /// `first_s` by doubling (each law is bounded within a step: a glass front by its first-order closed form, a carbonate
    /// by the saturation it moves toward, the olivine by its shrinking core, a drying water by its water). The heat field
    /// is stepped implicitly over the same steps. Returns the number of steps.
    pub fn fast_forward(&mut self, links: &[Link], years: f64, first_s: f64, max_step_s: f64) -> usize {
        let end = years * YEAR_S;
        let mut done = 0.0;
        let mut dt = first_s.max(1.0e-3);
        let mut n = 0;
        while done < end {
            let d = dt.min(end - done).min(max_step_s);
            self.heat.step(d);
            self.step(links, d);
            done += d;
            dt *= 2.0;
            n += 1;
        }
        n
    }

    /// Register the composition of every changed rock (`Overlay::register`) and return each voxel's new `CompId`: what a
    /// game writes into its voxels (or `grain` through `Grain::place`, once the makeup takes overlay ids: see
    /// docs/WORLD-REACT.md, "Writing back").
    pub fn commit(&mut self) -> Vec<(V3, super::makeup::CompId)> {
        let mut out = Vec::new();
        for (at, r) in self.rocks.iter_mut() {
            if !r.dirty {
                continue;
            }
            r.dirty = false;
            if let Some(id) = self.overlay.register_book(&r.book, r.from, r.mat, &r.name, r.volume_m3, r.porosity) {
                out.push((*at, id));
            }
        }
        out
    }
}

#[cfg(test)]
#[path = "../../tests/world/react__tests.rs"]
mod tests;
