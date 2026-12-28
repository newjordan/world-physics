//! The liquid sim's hook: what `world::liquid` shows the chemistry each step, and what the chemistry gives back.
//!
//! `LiquidSim` is the view (implemented here for `liquid::Liquids` through its public calls only); `Coupler::couple` is the
//! call a game makes after the liquids' step (or every few: the chemistry is slow): it finds the water bodies (connected
//! water), the faces where water or lava meets rock, makes the books of rock it has not seen (the world's composition at
//! the cell, or the melt for lava that set), holds the liquids' temperatures in the heat field, runs `React::step`, and
//! takes from (or gives to) the liquid the water the reactions used (or freed), so the liquid's grams and the bodies'
//! books stay one water.

use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, Mutex};

use super::book::{m_h2o, RockBook, WaterBook};
use super::{AnyKey, Body, Link, React, Side, V3};
use crate::world::chem::layer::{Glass, Layer, Origin};
use crate::world::chem::quench::{self, Contact};
use crate::world::liquid::{Kind, Liquids, Region, Set};
use crate::world::makeup::{Comp, CompId, Makeup};
use crate::world::matter::{El, ELS, N_EL};
use crate::world::mechanics::{heat_capacity_at, Props};
use crate::world::voxel::{self, Mat};

/// What the chemistry reads of a liquid sim, and the two ways it gives water back.
pub trait LiquidSim {
    fn region(&self) -> Region;
    /// Boxes of cells the sim keeps (where any liquid can be): `[lo, hi)`.
    fn kept(&self) -> Vec<([usize; 3], [usize; 3])>;
    fn is_rock(&self, c: [usize; 3]) -> bool;
    /// Grams of water and lava.
    fn grams(&self, c: [usize; 3]) -> (i64, i64);
    /// Water's and lava's temperature, K.
    fn temps(&self, c: [usize; 3]) -> (f64, f64);
    /// How lava set in the cell, if the whole cell is rock now.
    fn set_as(&self, c: [usize; 3]) -> Option<Set>;
    /// Grams of lava set in a cell not yet wholly rock (its floor), and how it set.
    fn frozen(&self, c: [usize; 3]) -> (i64, Option<Set>);
    /// The composition the sim gives rock set as `set` (its melt as glass, or the column's flow).
    fn set_comp(&self, set: Set) -> Comp;
    /// The melt's element mass fractions, and the density of the rock it sets to (kg/m3).
    fn melt(&self) -> ([f64; N_EL], f64);
    fn take_water(&mut self, at: [f64; 3], kg: f64) -> f64;
    fn give_water(&mut self, at: [f64; 3], kg: f64, t_k: f64);
}

impl LiquidSim for Liquids {
    fn region(&self) -> Region {
        self.region
    }
    fn kept(&self) -> Vec<([usize; 3], [usize; 3])> {
        self.kept_boxes()
    }
    fn is_rock(&self, c: [usize; 3]) -> bool {
        self.solid[self.cell(c[0], c[1], c[2])] != 0
    }
    fn grams(&self, c: [usize; 3]) -> (i64, i64) {
        Liquids::grams(self, c[0], c[1], c[2])
    }
    fn temps(&self, c: [usize; 3]) -> (f64, f64) {
        let (tw, tl, _, _) = self.cell_heat(c[0], c[1], c[2]);
        (tw, tl)
    }
    fn set_as(&self, c: [usize; 3]) -> Option<Set> {
        if self.solid[self.cell(c[0], c[1], c[2])] != 0 { self.made.get(&self.cell(c[0], c[1], c[2])).copied() } else { None }
    }
    fn set_comp(&self, set: Set) -> Comp {
        self.rock_comp(set)
    }
    fn frozen(&self, c: [usize; 3]) -> (i64, Option<Set>) {
        (self.frozen_g(c[0], c[1], c[2]), self.frozen_texture(c[0], c[1], c[2]))
    }
    fn melt(&self) -> ([f64; N_EL], f64) {
        (self.melt.el, self.melt.solid_density)
    }
    fn take_water(&mut self, at: [f64; 3], kg: f64) -> f64 {
        self.remove(at, Kind::Water, kg)
    }
    fn give_water(&mut self, at: [f64; 3], kg: f64, t_k: f64) {
        self.add(at, Kind::Water, kg, t_k);
    }
}

/// The book of lava set in a cell: the melt's elements in whole moles for `kg` (judgment: iron ferrous, as the melt's
/// oxides carry it), quenched (`chem::quench::quench`: fragmenting contact for hyaloclastite, effusive for pillows: the
/// glass grained as the texture), chilled in air as glass (`GlassyCrust`), or the sim's crystalline rock's own book.
pub fn set_book(set: Set, melt_el: &[f64; N_EL], kg: f64, crystalline: &Comp) -> RockBook {
    let mut g = Glass::default();
    for i in 0..N_EL {
        let w = super::book::aw(ELS[i]);
        g.el[i] = if w > 0.0 { (melt_el[i] * kg * 1000.0 / w).round() as i64 } else { 0 };
    }
    let layer = match set {
        Set::Hyaloclastite => quench::quench(&g, Contact::Fragmenting, 0),
        Set::Pillow => quench::quench(&g, Contact::Effusive, 0),
        Set::GlassyCrust => {
            let mut l = Layer::new(Origin::Erupted, 0);
            l.add_glass(&g).expect("melt moles fit");
            l
        }
        Set::Crystalline => return RockBook::of_comp(crystalline, kg),
    };
    RockBook { layer, inert: [0; N_EL] }
}

/// What a `couple` did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Report {
    pub bodies: usize,
    pub links: usize,
    pub new_rocks: usize,
    pub set_rocks: usize,
    pub water_taken_kg: f64,
    pub heat_cells: usize,
    pub changed: usize,
    /// Bodies dropped empty after a merge (REACT v2).
    pub pruned: usize,
    /// WIRE v3: of those, bodies no water held any more (dried or soaked away): their water to the air, their solutes left in the rock.
    pub dried: usize,
}

/// The coupling's own state: the world's compositions, which body each water cell belonged to, the cache of thermal
/// properties.
pub struct Coupler {
    pub mk: Arc<Makeup>,
    /// The world's material and composition at a point (`Makeup::at_voxel` over the voxels, or the grain store's sample).
    pub world: Arc<dyn Fn([f64; 3]) -> (Mat, CompId) + Send + Sync>,
    /// The realm's sea as moles and its mass (`makeup::SeaRec`): a body of the world's sea water takes it.
    pub sea: Option<([i64; N_EL], f64)>,
    /// A body bigger than this (kg) of sea water is a reservoir (judgment: 1e6 t, a region's sea; a pool is far less).
    pub reservoir_kg: f64,
    cell_body: HashMap<usize, usize>,
    pub last: Report,
    /// The faces of contact the last `couple` found (what a fast-forward runs on once the liquids stop).
    pub last_links: Vec<Link>,
    /// The lava's temperature in each cell the last `couple` saw it (a cell that sets enters the heat field at it).
    lava_t: HashMap<usize, f64>,
    /// WIRE: each chemistry column's ground-water moles not yet whole (`couple_with`), carried to its next flow.
    pub ground_carry: BTreeMap<u32, [f64; N_EL]>,
}

impl Coupler {
    pub fn new(mk: Arc<Makeup>, world: Arc<dyn Fn([f64; 3]) -> (Mat, CompId) + Send + Sync>) -> Coupler {
        let sea = mk.chem.sea.as_ref().map(|s| (s.el, s.kg));
        Coupler { mk, world, sea, reservoir_kg: 1.0e9, cell_body: HashMap::new(), last: Report::default(), last_links: Vec::new(), lava_t: HashMap::new(), ground_carry: BTreeMap::new() }
    }

    /// LIVE CYCLE (`world::cycle`): the body (index into `React::bodies`) that held a cell's water at the last coupling, by the cell's index in the
    /// region (`(k ny + j) nx + i`).
    pub fn body_of(&self, cell: usize) -> Option<usize> {
        self.cell_body.get(&cell).copied()
    }

    /// The heat field's view of the world: a point is rock if the world's material there is solid; its conductivity and
    /// heat capacity per volume from its composition (cached by `CompId`).
    pub fn heat_props(&self, region: Region) -> Box<dyn Fn(V3, f64) -> Option<(f64, f64)> + Send + Sync> {
        let world = self.world.clone();
        let mk = self.mk.clone();
        let cache: Arc<Mutex<HashMap<CompId, (f64, f64, Comp)>>> = Arc::new(Mutex::new(HashMap::new()));
        Box::new(move |v: V3, t: f64| {
            if v.iter().any(|&x| x < 0) {
                return None;
            }
            let c = region.centre(v[0] as usize, v[1] as usize, v[2] as usize);
            let (m, id) = world(c);
            if !voxel::is_solid(m) {
                return None;
            }
            let mut ca = cache.lock().ok()?;
            let e = ca.entry(id).or_insert_with(|| {
                let comp = mk.comp(id).clone();
                (Props::of(&comp).cond, comp.density, comp)
            });
            Some((e.0, e.1 * heat_capacity_at(&e.2, t)))
        })
    }

    /// Couple the chemistry to the liquids for `dt_s` seconds (see the module's doc).
    pub fn couple<L: LiquidSim>(&mut self, r: &mut React, l: &mut L, dt_s: f64) -> Report {
        self.couple_with(r, l, dt_s, &[])
    }

    /// `couple`, with the ground's water that came into the liquid (or soaked out of it) since the last coupling (`liquid::ground::Ground::take_flows`):
    /// a body that took ground water takes it as its column's own pore water (`Makeup::fluid_of`, the fresh ground water: its solutes), booked in
    /// `Ledger::ground_in`; a body whose water soaked into the rock gives up that share of everything in it (`Ledger::ground_out`). The rest of a body's
    /// change of water follows as before (vapour lost, or the world's water at the place).
    /// WIRE v3: the book of `g` grams of H2O of pore water: the column's fresh ground water (`kind` 0, `col`), the sea's (2: the open sea's own moles,
    /// `sea`, else the makeup's sea), a basin's brine (3, `pcol`'s). Whole moles; each source's fraction of a mole carried to its next use (`carry`).
    /// None: no chemistry for it (the caller's world water).
    pub fn pore_book(mk: &Makeup, sea: Option<&([i64; N_EL], f64)>, carry: &mut BTreeMap<u32, [f64; N_EL]>, col: u32, kind: u8, pcol: u32, g: i64) -> Option<WaterBook> {
        use crate::world::makeup::Pores;
        let (key, fl) = match kind {
            2 => {
                if let Some((el, skg)) = sea {
                    let kg = g as f64 / 1000.0;
                    // the sea's moles by its water's share: H2O first (whole), the rest by the open sea's own ratio, its fractions carried
                    let wm = WaterBook { el: *el }.water_mol().max(1);
                    let want_w = (kg * 1000.0 / m_h2o()).round() as i64;
                    let c = carry.entry(u32::MAX - 2).or_insert([0.0; N_EL]);
                    let mut out = [0i64; N_EL];
                    for i in 0..N_EL {
                        let m = el[i] as f64 * want_w as f64 / wm as f64 + c[i];
                        out[i] = m.floor().max(0.0) as i64;
                        c[i] = m - out[i] as f64;
                    }
                    let _ = skg;
                    return Some(WaterBook { el: out });
                }
                (u32::MAX - 2, mk.fluid_of(pcol, Pores::Sea)?)
            }
            3 => (u32::MAX - 3 - pcol.min(u32::MAX - 8), mk.fluid_of(pcol, Pores::Brine)?),
            _ => {
                if col == u32::MAX {
                    return None;
                }
                (col, mk.fluid_of(col, Pores::Fresh)?)
            }
        };
        let gs = g as f64 / (1.0 - fl.dissolved).max(1.0e-9);
        let c = carry.entry(key).or_insert([0.0; N_EL]);
        let mut el = [0i64; N_EL];
        for i in 0..N_EL {
            let w = super::book::aw(ELS[i]);
            if w <= 0.0 {
                continue;
            }
            let m = fl.el[i] * gs / w + c[i];
            el[i] = m.floor().max(0.0) as i64;
            c[i] = m - el[i] as f64;
        }
        Some(WaterBook { el })
    }

    pub fn couple_with<L: LiquidSim>(&mut self, r: &mut React, l: &mut L, dt_s: f64, flows: &[crate::world::liquid::ground::Flow]) -> Report {
        let reg = l.region();
        let [nx, ny, nz] = reg.n;
        let h = reg.h;
        let vol = h * h * h;
        let idx = |c: [usize; 3]| (c[2] * ny + c[1]) * nx + c[0];
        let mut rep = Report::default();
        // the liquid cells
        let mut wet: Vec<[usize; 3]> = Vec::new();
        let mut lava: Vec<[usize; 3]> = Vec::new();
        for (lo, hi) in l.kept() {
            for k in lo[2]..hi[2].min(nz) {
                for j in lo[1]..hi[1].min(ny) {
                    for i in lo[0]..hi[0].min(nx) {
                        let c = [i, j, k];
                        let (w, lv) = l.grams(c);
                        if w > 0 {
                            wet.push(c);
                        }
                        if lv > 0 {
                            lava.push(c);
                        }
                    }
                }
            }
        }
        // bodies: connected water (6-neighbours), each matched to the body that held most of its cells before
        let wet_set: HashMap<usize, usize> = wet.iter().enumerate().map(|(n, c)| (idx(*c), n)).collect();
        let mut label = vec![usize::MAX; wet.len()];
        let mut comps: Vec<Vec<usize>> = Vec::new();
        for s in 0..wet.len() {
            if label[s] != usize::MAX {
                continue;
            }
            let id = comps.len();
            let mut stack = vec![s];
            label[s] = id;
            let mut members = Vec::new();
            while let Some(a) = stack.pop() {
                members.push(a);
                let c = wet[a];
                for d in NB6 {
                    let (x, y, z) = (c[0] as i64 + d[0], c[1] as i64 + d[1], c[2] as i64 + d[2]);
                    if x < 0 || y < 0 || z < 0 || x >= nx as i64 || y >= ny as i64 || z >= nz as i64 {
                        continue;
                    }
                    if let Some(&b) = wet_set.get(&idx([x as usize, y as usize, z as usize]))
                        && label[b] == usize::MAX
                    {
                        label[b] = id;
                        stack.push(b);
                    }
                }
            }
            comps.push(members);
        }
        let mut new_map: HashMap<usize, usize> = HashMap::new();
        let mut comp_body = vec![usize::MAX; comps.len()];
        // the largest waters first: each takes the old body most of its cells belonged to; other old bodies in it join it
        // (their books added); a water split from a body already taken takes its share of that body's book
        let grams_of = |members: &Vec<usize>| -> i64 { members.iter().map(|&a| l.grams(wet[a]).0).sum() };
        let mut order: Vec<usize> = (0..comps.len()).collect();
        order.sort_by_key(|&c| std::cmp::Reverse(grams_of(&comps[c])));
        let mut claimed: HashMap<usize, usize> = HashMap::new(); // old body -> the component that took it
        let mut claimed_g: HashMap<usize, i64> = HashMap::new(); // grams of the water that took it
        for &ci in &order {
            let members = &comps[ci];
            let mut votes: HashMap<usize, usize> = HashMap::new();
            for &a in members {
                if let Some(&b) = self.cell_body.get(&idx(wet[a])) {
                    *votes.entry(b).or_insert(0) += 1;
                }
            }
            let grams = grams_of(members);
            let kg = grams as f64 / 1000.0;
            let members_set: std::collections::HashSet<usize> = members.iter().map(|&a| idx(wet[a])).collect();
            // WIRE: the ground's water in and out of this water since the last coupling (each flow's cell, or a dry cell beside this water)
            let mut g_in: BTreeMap<(u32, u8, u32), i64> = BTreeMap::new();
            let mut g_out = 0i64;
            for f in flows {
                let c = f.cell;
                let mut hit = members_set.contains(&idx(c));
                if !hit && !wet_set.contains_key(&idx(c)) {
                    hit = NB6.iter().any(|d| {
                        let (x, y, z) = (c[0] as i64 + d[0], c[1] as i64 + d[1], c[2] as i64 + d[2]);
                        x >= 0 && y >= 0 && z >= 0 && x < nx as i64 && y < ny as i64 && z < nz as i64 && members_set.contains(&idx([x as usize, y as usize, z as usize]))
                    });
                }
                if !hit {
                    continue;
                }
                if f.grams > 0 {
                    *g_in.entry((f.column, f.kind, f.pore_col)).or_insert(0) += f.grams;
                } else {
                    g_out -= f.grams;
                }
            }
            let t = members.iter().map(|&a| l.temps(wet[a]).0 * l.grams(wet[a]).0 as f64).sum::<f64>() / grams.max(1) as f64;
            let mut ranked: Vec<(usize, usize)> = votes.into_iter().collect();
            ranked.sort_by_key(|x| (std::cmp::Reverse(x.1), x.0));
            let at = reg.centre(wet[members[0]][0], wet[members[0]][1], wet[members[0]][2]);
            let (m, id) = (self.world)(at);
            let is_sea = m == voxel::SEA;
            let fresh_id = if voxel::is_solid(m) || m == voxel::AIR { self.mk.fixed(voxel::FRESH) } else { id };
            let world_water = |kg: f64| -> WaterBook {
                match (is_sea, self.sea) {
                    (true, Some((el, skg))) => WaterBook::of_sea_moles(&el, skg, kg),
                    _ => WaterBook::of_comp(self.mk.comp(fresh_id), kg),
                }
            };
            let bi = match ranked.first().copied() {
                Some((b, _)) if !claimed.contains_key(&b) => {
                    claimed.insert(b, ci);
                    claimed_g.insert(b, grams);
                    // the other old bodies in this water join it
                    for &(o, _) in ranked.iter().skip(1) {
                        if !claimed.contains_key(&o) && !r.bodies[o].reservoir && !r.bodies[b].reservoir {
                            claimed.insert(o, ci);
                            let add = std::mem::replace(&mut r.bodies[o].book, WaterBook { el: [0; N_EL] });
                            for i in 0..N_EL {
                                r.bodies[b].book.el[i] += add.el[i];
                            }
                        }
                    }
                    b
                }
                Some((b, _)) => {
                    // split from a body a larger water took: its share of that body's book, by grams
                    let big = claimed_g.get(&b).copied().unwrap_or(0);
                    let f = grams as f64 / (grams + big).max(1) as f64;
                    let mut part = [0i64; N_EL];
                    if !r.bodies[b].reservoir {
                        for i in 0..N_EL {
                            part[i] = (r.bodies[b].book.el[i] as f64 * f).floor() as i64;
                            r.bodies[b].book.el[i] -= part[i];
                        }
                    } else {
                        part = world_water(kg).el;
                        for i in 0..N_EL {
                            r.ledger.sea_in[i] += i128::from(part[i]);
                        }
                    }
                    let src = r.bodies[b].clone();
                    r.add_body(Body { book: WaterBook { el: part }, t_k: t, reservoir: false, floor: Vec::new(), carry_co2: 0.0, sea_dt_s: 0.0, ..src })
                }
                None => {
                    // a new body: the world's water at its first cell (the sea's own moles for the sea); what the ground gave it is the ground's
                    // (WIRE: added below)
                    let book = world_water((kg - g_in.values().sum::<i64>() as f64 / 1000.0).max(0.0));
                    for i in 0..N_EL {
                        r.ledger.sea_in[i] += i128::from(book.el[i]);
                    }
                    let name = if is_sea { "the sea" } else { "fresh water" };
                    r.add_body(Body {
                        book,
                        t_k: t,
                        open_m2: 0.0,
                        air: r.air,
                        p_pa: r.air.p_pa,
                        reservoir: is_sea && kg > self.reservoir_kg,
                        floor: Vec::new(),
                        name: name.into(),
                        carry_co2: 0.0,
                        open_sea_s: 0.0,
                        sea_dt_s: 0.0,
                    })
                }
            };
            comp_body[ci] = bi;
            for &a in members {
                new_map.insert(idx(wet[a]), bi);
            }
            // the body follows the liquid's water: its temperature; its mass where it is not a reservoir (water lost leaves
            // as vapour, its salts staying: judgment, the liquid's losses here are its boiling; water that came in is the
            // world's water at the place, the sea's or the fresh)
            let b = &mut r.bodies[bi];
            b.t_k = t;
            if !b.reservoir && (g_out > 0 || !g_in.is_empty()) {
                // what soaked into the rock: that share of all it holds
                let have = b.book.water_mol();
                if g_out > 0 && have > 0 {
                    let f = ((g_out as f64 / m_h2o()) / have as f64).min(1.0);
                    for i in 0..N_EL {
                        let o = ((b.book.el[i] as f64 * f).round() as i64).clamp(0, b.book.el[i].max(0));
                        b.book.el[i] -= o;
                        r.ledger.ground_out[i] += i128::from(o);
                    }
                }
                // what came from the ground: the column's own pore water (its H2O the flow's grams). A book holds whole moles, and a seep's
                // tick brings a fraction of a mole of its solutes: each column's moles not yet whole are carried to its next flow (`ground_carry`)
                for (&(col, kind, pcol), &g) in &g_in {
                    // WIRE v3: sea water or brine that stood in a dug cell's pores is the sea's or the basin's brine, not the place's water
                    let add = match Self::pore_book(&self.mk, self.sea.as_ref(), &mut self.ground_carry, col, kind, pcol, g) {
                        Some(b) => b,
                        None => world_water(g as f64 / 1000.0),
                    };
                    for i in 0..N_EL {
                        b.book.el[i] += add.el[i];
                        r.ledger.ground_in[i] += i128::from(add.el[i]);
                    }
                }
            }
            let b = &mut r.bodies[bi];
            if !b.reservoir {
                let have = b.book.water_mol();
                let want = (kg * 1000.0 / m_h2o()).round() as i64;
                let d = want - have;
                if d < 0 {
                    let n = -d;
                    b.book.el[El::H as usize] -= 2 * n;
                    b.book.el[El::O as usize] -= n;
                    r.ledger.air[El::H as usize] += 2 * i128::from(n);
                    r.ledger.air[El::O as usize] += i128::from(n);
                    r.ledger.vapour_mol += i128::from(n);
                } else if d > 0 {
                    let add = world_water(d as f64 * m_h2o() / 1000.0);
                    for i in 0..N_EL {
                        b.book.el[i] += add.el[i];
                        r.ledger.sea_in[i] += i128::from(add.el[i]);
                    }
                }
            }
            // REACT v2: a sea that reaches the region's side runs on into the realm's sea: it exchanges with it on Okubo's
            // dispersion time across its own horizontal scale (the square root of its footprint)
            let open_side = is_sea && members.iter().any(|&a| wet[a][0] == 0 || wet[a][1] == 0 || wet[a][0] + 1 == nx || wet[a][1] + 1 == ny);
            r.bodies[bi].open_sea_s = if open_side {
                let mut cols: Vec<(usize, usize)> = members.iter().map(|&a| (wet[a][0], wet[a][1])).collect();
                cols.sort_unstable();
                cols.dedup();
                super::open_sea_time_s((cols.len() as f64).sqrt() * h)
            } else {
                0.0
            };
            let b = &mut r.bodies[bi];
            // its surface open to the air: wet cells with an open, dry cell over them
            let mut open = 0.0;
            for &a in members {
                let c = wet[a];
                if c[2] + 1 < nz {
                    let up = [c[0], c[1], c[2] + 1];
                    if !l.is_rock(up) && l.grams(up).0 == 0 {
                        open += h * h;
                    }
                }
            }
            b.open_m2 = open;
        }
        // REACT v2: the bodies a merge emptied go (and every index to a body is mapped to its new place)
        let live: std::collections::HashSet<usize> = comp_body.iter().copied().filter(|&b| b != usize::MAX).collect();
        // WIRE v3: a body no water holds any more (it dried, or soaked away) goes too: its water's moles to the air as vapour (the liquid's own books
        // took the water as it left), what it held dissolved left in the rock at its lowest cell (`React::pore_salts`)
        {
            let mut low: BTreeMap<usize, usize> = BTreeMap::new();
            for (&x, &b) in &self.cell_body {
                let e = low.entry(b).or_insert(x);
                if x < *e {
                    *e = x;
                }
            }
            for (b, x) in low {
                if b >= r.bodies.len() || live.contains(&b) || r.bodies[b].reservoir || r.bodies[b].book.el.iter().all(|&v| v == 0) {
                    continue;
                }
                let book = std::mem::replace(&mut r.bodies[b].book, WaterBook { el: [0; N_EL] });
                let n = book.water_mol();
                let at = [(x % nx) as i32, ((x / nx) % ny) as i32, (x / (nx * ny)) as i32];
                let mut e = book.el;
                let n = n.max(0).min(e[El::O as usize]).min(e[El::H as usize] / 2);
                e[El::H as usize] -= 2 * n;
                e[El::O as usize] -= n;
                r.ledger.air[El::H as usize] += 2 * i128::from(n);
                r.ledger.air[El::O as usize] += i128::from(n);
                r.ledger.vapour_mol += i128::from(n);
                if e.iter().any(|&v| v != 0) {
                    let slot = r.pore_salts.entry(at).or_insert([0; N_EL]);
                    for i in 0..N_EL {
                        slot[i] += e[i];
                    }
                }
                rep.dried += 1;
            }
        }
        let remap = r.prune_bodies(&|b| live.contains(&b));
        rep.pruned = remap.iter().filter(|x| x.is_none()).count();
        for v in new_map.values_mut() {
            *v = remap[*v].expect("a body a water holds is kept");
        }
        for b in comp_body.iter_mut() {
            if *b != usize::MAX {
                *b = remap[*b].expect("a body a water holds is kept");
            }
        }
        self.cell_body = new_map;
        rep.bodies = comps.len();
        // links, new rocks, the heat field's liquid cells
        r.heat.unfix_all();
        let mut links = Vec::new();
        let (melt_el, solid_rho) = l.melt();
        let mut cryst: Option<Comp> = None;
        let lava_t = std::mem::take(&mut self.lava_t);
        let mut add_link = |r: &mut React, rc: [usize; 3], side: Side, links: &mut Vec<Link>, rep: &mut Report| {
            let v: V3 = [rc[0] as i32, rc[1] as i32, rc[2] as i32];
            if !r.rocks.contains_key(&v) {
                if let Some(set) = l.set_as(rc) {
                    let comp = cryst.get_or_insert_with(|| l.set_comp(Set::Crystalline)).clone();
                    let g = (solid_rho * vol * 1000.0).round() as i64;
                    let book = set_book(set, &melt_el, solid_rho * vol, &comp);
                    let sc = l.set_comp(set);
                    r.set_lava(v, &book, g, sc.mat, &sc.name, vol);
                    let p = Props::of(&sc);
                    // it set at the temperature the lava had when last seen liquid there (else the far ground's)
                    let t_set = lava_t.get(&idx(rc)).copied().unwrap_or(r.heat.far_k);
                    r.heat.cells.insert(v, super::heat::Cell { t: t_set, k: p.cond, cap: sc.density * heat_capacity_at(&sc, t_set) });
                    rep.set_rocks += 1;
                } else {
                    let (m, id) = (self.world)(reg.centre(rc[0], rc[1], rc[2]));
                    if !voxel::is_solid(m) {
                        return;
                    }
                    let comp = self.mk.comp(id).clone();
                    r.add_rock(v, &comp, AnyKey::World(self.mk.key(id)), vol);
                    rep.new_rocks += 1;
                }
            }
            links.push(Link { rock: v, to: side, area_m2: h * h });
        };
        for (n, c) in wet.iter().enumerate() {
            let bi = comp_body[label[n]];
            let (tw, _) = l.temps(*c);
            r.heat.fix([c[0] as i32, c[1] as i32, c[2] as i32], tw);
            for d in NB6 {
                let (x, y, z) = (c[0] as i64 + d[0], c[1] as i64 + d[1], c[2] as i64 + d[2]);
                if x < 0 || y < 0 || z < 0 || x >= nx as i64 || y >= ny as i64 || z >= nz as i64 {
                    continue;
                }
                let rc = [x as usize, y as usize, z as usize];
                if l.is_rock(rc) {
                    add_link(r, rc, Side::Body(bi), &mut links, &mut rep);
                }
            }
        }
        for c in &lava {
            let (_, tl) = l.temps(*c);
            r.heat.fix([c[0] as i32, c[1] as i32, c[2] as i32], tl);
            for d in NB6 {
                let (x, y, z) = (c[0] as i64 + d[0], c[1] as i64 + d[1], c[2] as i64 + d[2]);
                if x < 0 || y < 0 || z < 0 || x >= nx as i64 || y >= ny as i64 || z >= nz as i64 {
                    continue;
                }
                let rc = [x as usize, y as usize, z as usize];
                if l.is_rock(rc) {
                    add_link(r, rc, Side::Lava { t_k: tl }, &mut links, &mut rep);
                }
            }
        }
        // lava setting in open cells (a floor rising in the cell): a rock voxel that grows as it sets, quenched as the sim
        // says it set; it touches the water in its cell and beside it
        for (lo, hi) in l.kept() {
            for k in lo[2]..hi[2].min(nz) {
                for j in lo[1]..hi[1].min(ny) {
                    for i in lo[0]..hi[0].min(nx) {
                        let c = [i, j, k];
                        let (fg, tex) = l.frozen(c);
                        if fg <= 0 || l.is_rock(c) {
                            continue;
                        }
                        let v: V3 = [i as i32, j as i32, k as i32];
                        let had = r.rocks.get(&v).map_or(0, |x| x.set_g);
                        let d = fg - had;
                        let tex = tex.unwrap_or(Set::GlassyCrust);
                        if d > 0 {
                            let comp = cryst.get_or_insert_with(|| l.set_comp(Set::Crystalline)).clone();
                            let book = set_book(tex, &melt_el, d as f64 / 1000.0, &comp);
                            let sc = l.set_comp(tex);
                            r.set_lava(v, &book, d, sc.mat, &sc.name, vol);
                            if !r.heat.cells.contains_key(&v) {
                                let p = Props::of(&sc);
                                let t_set = lava_t.get(&idx(c)).copied().unwrap_or_else(|| l.temps(c).1.max(r.heat.far_k));
                                r.heat.cells.insert(v, super::heat::Cell { t: t_set, k: p.cond, cap: sc.density * heat_capacity_at(&sc, t_set) });
                            }
                            rep.set_rocks += 1;
                        }
                        // its water: in the cell, and beside it
                        let mut touch: Vec<usize> = Vec::new();
                        if let Some(&b) = self.cell_body.get(&idx(c)) {
                            touch.push(b);
                        }
                        for dd in NB6 {
                            let (x, y, z) = (i as i64 + dd[0], j as i64 + dd[1], k as i64 + dd[2]);
                            if x < 0 || y < 0 || z < 0 || x >= nx as i64 || y >= ny as i64 || z >= nz as i64 {
                                continue;
                            }
                            if let Some(&b) = self.cell_body.get(&idx([x as usize, y as usize, z as usize])) {
                                touch.push(b);
                            }
                        }
                        if let Some(&b) = touch.first() {
                            links.push(Link { rock: v, to: Side::Body(b), area_m2: h * h * touch.len() as f64 });
                        }
                    }
                }
            }
        }
        let mut seen = HashMap::new();
        for c in &lava {
            seen.insert(idx(*c), l.temps(*c).1);
        }
        self.lava_t = seen;
        rep.links = links.len();
        // the body water before the reactions, to give the liquid what they used
        r.sea = self.sea;
        let before: Vec<i64> = r.bodies.iter().map(|b| b.book.water_mol()).collect();
        r.heat.step(dt_s);
        let changed = r.step(&links, dt_s);
        rep.changed = changed.len();
        rep.heat_cells = r.heat.cells.len();
        for (bi, b) in r.bodies.iter().enumerate() {
            if b.reservoir || bi >= before.len() {
                continue;
            }
            let d = b.book.water_mol() - before[bi];
            if d == 0 {
                continue;
            }
            // Where the liquid gives or takes it: the body's cell holding the most water, the lowest cell index among equals.
            // (Not the first of the map's iteration: a `HashMap`'s order differs from run to run, so the liquid sim was
            // handed a different cell each run and the demo's faces came out 2729 and 2672 at 120 s.)
            let Some(cell) = self.cell_body.iter().filter(|x| *x.1 == bi).map(|(&c, _)| c).max_by_key(|&c| (l.grams([c % nx, (c / nx) % ny, c / (nx * ny)]).0, std::cmp::Reverse(c))) else { continue };
            let (i, j, k) = (cell % nx, (cell / nx) % ny, cell / (nx * ny));
            let at = reg.centre(i, j, k);
            let kg = d.unsigned_abs() as f64 * m_h2o() / 1000.0;
            if d < 0 {
                rep.water_taken_kg += l.take_water(at, kg);
            } else {
                l.give_water(at, kg, b.t_k);
            }
        }
        self.last = rep;
        self.last_links = links;
        rep
    }

    /// The liquids stop (the chemistry runs on alone, a fast-forward): lava still liquid becomes rock of the sim's
    /// crystalline composition (judgment: a flow's inside crystallises; its book `set_book` of `Set::Crystalline`) held in
    /// the heat field at the lava's temperature, not fixed, so it cools by conduction into the rock and the water about it;
    /// the water cells stay held at their temperatures. Returns the number of lava cells turned to rock.
    pub fn settle<L: LiquidSim>(&mut self, r: &mut React, l: &L) -> usize {
        let reg = l.region();
        let [nx, ny, nz] = reg.n;
        let vol = reg.h * reg.h * reg.h;
        let (melt_el, solid_rho) = l.melt();
        let cryst = l.set_comp(Set::Crystalline);
        let p = Props::of(&cryst);
        let mut n = 0;
        r.heat.unfix_all();
        for (lo, hi) in l.kept() {
            for k in lo[2]..hi[2].min(nz) {
                for j in lo[1]..hi[1].min(ny) {
                    for i in lo[0]..hi[0].min(nx) {
                        let c = [i, j, k];
                        let v: V3 = [i as i32, j as i32, k as i32];
                        let (w, lv) = l.grams(c);
                        let (tw, tl) = l.temps(c);
                        if lv > 0 {
                            let kg = lv as f64 / 1000.0;
                            let book = set_book(Set::Crystalline, &melt_el, kg, &cryst);
                            r.set_lava(v, &book, lv, cryst.mat, &cryst.name, vol);
                            let _ = solid_rho;
                            let t0 = r.heat.cells.get(&v).map_or(tl, |c| c.t.max(tl));
                            r.heat.cells.insert(v, super::heat::Cell { t: t0, k: p.cond, cap: cryst.density * heat_capacity_at(&cryst, t0) });
                            n += 1;
                        } else if w > 0 {
                            r.heat.fix(v, tw);
                        }
                    }
                }
            }
        }
        n
    }
}

const NB6: [[i64; 3]; 6] = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
