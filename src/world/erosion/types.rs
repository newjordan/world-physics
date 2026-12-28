//! The erosion's state: a raster patch of ground (bedrock, and the loose cover on it by rock and grain class), the integer
//! books that make conservation exact, and the descriptors of the rocks the patch holds.
//!
//! MASS IS AN INTEGER. Every kilogram the erosion moves is a whole number of `UNIT_KG` (2^-20 kg, 0.95 mg). Each
//! process computes a flow in floating point, rounds it to whole units at the node it leaves, and the same whole units
//! arrive where it lands (or are booked as exported, dissolved or released from the bedrock). Nothing is created or lost
//! by rounding: `Patch::balance` is an exact integer identity, per rock.
//!
//! THE COVER holds, at each node, the mass of every species (rock, grain class): the rock it came from (so its
//! composition is carried: eroded material keeps the composition of the rock it was cut from, which the realm's makeup
//! reads) and its size class (so rivers and winds sort it). One well-mixed layer per node (judgment: no stratigraphy
//! inside the cover; a deposit and the soil under it mix).

use crate::world::chem::river::Lith;

/// Grain classes: gravel, sand, fines (silt and clay).
pub const NC: usize = 3;
pub const GRAVEL: usize = 0;
pub const SAND: usize = 1;
pub const FINES: usize = 2;
/// Rocks one patch can hold apart (its palette); species are `rock * NC + class`.
pub const NR: usize = 8;
pub const NSP: usize = NR * NC;
/// One unit of mass, kg: 2^-20 (exact in binary).
pub const UNIT_KG: f64 = 1.0 / 1_048_576.0;
/// A Julian year, s (`chem::weather::YEAR_S`).
pub const YEAR_S: f64 = 365.25 * 86400.0;

/// The size of each class, m: the geometric means of the Wentworth classes (gravel 2-64 mm -> 11.3 mm, sand 0.0625-2 mm
/// -> 0.354 mm, here the world's medium sand 0.3 mm, `voxel::BEACH_D_MM`; silt/clay under 0.0625 mm -> 0.02 mm).
/// `source notes: erosion-grain.md`.
pub const D_CLASS_M: [f64; NC] = [11.3e-3, 0.3e-3, 0.02e-3];
/// The porosity of loose cover of each class (`erosion-grain.md`: judgment inside the ranges read there).
pub const POROSITY: [f64; NC] = [0.30, 0.40, 0.55];

/// What a rock dissolves into water as.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Solute {
    /// Silicates and other rocks that do not dissolve whole.
    None,
    /// Carbonates: lowered at `net runoff x s x ceq x V` (`solute::karst_lowering_m_yr`).
    Carbonate,
    /// Evaporites: lowered by water drawn to their saturation (`c_sat` kg/m3).
    Evaporite { c_sat_kg_m3: f64 },
}

/// One rock of a patch.
#[derive(Clone, Debug, PartialEq)]
pub struct RockInfo {
    pub name: String,
    /// Intact density, kg/m3 (also the grains' density).
    pub density: f64,
    /// The rock's class for the rivers and their K at the reference runoff, m^0.2/yr (`chem::river::Set::k`).
    pub lith: Lith,
    pub k: f64,
    /// The share of the mass this rock sheds, by grain class (sums to one).
    pub prod: [f64; NC],
    pub solute: Solute,
    /// The share of a dissolved carbonate or evaporite that stays behind as insoluble residue (fines).
    pub residue: f64,
    /// The share of weathered (not dissolved-whole) rock that goes into solution (judgment: `WEATHER_DISSOLVED`).
    pub weather_diss: f64,
    /// The steepest gradient bare rock holds (`fine::S_CRIT` for every rock unless the mechanics say otherwise).
    pub s_crit: f64,
    /// A sea cliff's retreat in waves, m/yr: Premaillon et al. 2018's field medians, 0.029 hard, 0.10 medium, 0.23 weak rock
    /// (`coast-waves.md`; judgment: which rock is which).
    pub wave_m_yr: f64,
}

impl RockInfo {
    /// A plain rock for tests and stand-ins: crystalline K, the world's threshold slope.
    pub fn plain(name: &str, density: f64, k: f64, prod: [f64; NC]) -> RockInfo {
        RockInfo { name: name.to_string(), density, lith: Lith::Crystalline, k, prod, solute: Solute::None, residue: 0.0, weather_diss: 0.0, s_crit: crate::world::fine::S_CRIT, wave_m_yr: 0.029 }
    }
}

/// The books: every mass that crossed the patch's edge, left it as solute, or came out of the bedrock, by rock (and
/// species where the species matter). All in `UNIT_KG`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Books {
    /// Bedrock turned loose (cover or solute), by rock.
    pub released: [i64; NR],
    /// Mass gone into solution, by rock (the solutes counted: not in the cover, not exported as grains).
    pub dissolved: [i64; NR],
    /// Grains that left over the patch's outlets, by species.
    pub exported: [i64; NSP],
    /// Grains fed in at the patch's inlets (a sediment supply), by species.
    pub imported: [i64; NSP],
    /// The cover at the start of the books, by rock.
    pub cover0: [i64; NR],
    /// Bedrock mass added by uplift, by rock (not part of the cover identity).
    pub uplifted: [i64; NR],
    /// How many times a rock was folded into another because the palette was full (composition then not exact).
    pub blended: u32,
}

/// The exact identity of the cover, per rock: `now - start + exported + dissolved - imported - released` (zero).
#[derive(Clone, Debug, PartialEq)]
pub struct Balance {
    pub residual: [i64; NR],
    pub cover: [i64; NR],
}

impl Balance {
    pub fn exact(&self) -> bool {
        self.residual.iter().all(|&r| r == 0)
    }
}

/// A raster patch of ground.
#[derive(Clone, Debug)]
pub struct Patch {
    pub nx: usize,
    pub ny: usize,
    /// Node spacing, m.
    pub dx: f64,
    /// Map metres of node (0, 0).
    pub x0: f64,
    pub y0: f64,
    /// The bedrock's top, m (against the world's sea).
    pub zb: Vec<f64>,
    /// The bedrock's rock at each node (palette index).
    pub rock: Vec<u8>,
    /// The cover: `NSP` masses a node, units.
    pub cov: Vec<i64>,
    /// Outlets: height held, whatever reaches them leaves the patch (the edge, the world's base level).
    pub fixed: Vec<bool>,
    /// The bedrock's mass change at each node, whole units (positive: rock added by uplift, negative: cut), the exact record `zb` follows
    /// (`GrainSync` reads it to hand the ground's mass to the grain store).
    pub bed_units: Vec<i64>,
    pub rocks: Vec<RockInfo>,
    pub sea_m: f64,
    pub books: Books,
    /// The base of each node's soluble rock, m: dissolution stops there (the rock under it is another, and the caller retags the node).
    /// Minus infinity (the default): no base known, the rock goes on down.
    pub solute_base: Vec<f64>,
    /// The surface (bedrock + cover), kept up to date by the `put` methods; `refresh` recomputes it.
    zs: Vec<f64>,
    /// Metres of cover per unit of each species.
    inv_bulk: [f64; NSP],
    /// Running volumes for the rate audit (`Audit`): the engine reads them around each law.
    pub audit: Audit,
    /// THE SURFACE ACTIVE LAYER (EROSION v5, opt-in: `Params::active_layer_m`; empty when off). The top `act_m` metres of each node's
    /// cover, `NSP` masses a node like `cov` and PART OF IT (`act <= cov` species by species; the substrate under it is `cov - act`, one mixed
    /// layer as before): the layer the surface processes rework and the laws that see grain size read (Hirano 1971's mixing layer, Parker 1991's
    /// active layer; `source notes: active-layer-v5.md`). The books are the cover's, unchanged: the active layer is a label on part of it.
    pub act: Vec<i64>,
    pub act_m: f64,
}

/// Running volumes, m3, since the patch was made: the bedrock cut by every `cut_bedrock` (negative: uplift added), the part of it the
/// weathering dissolved from a soluble rock (carbonate, evaporite), and the cover creep moved across faces. Cheap (one add a call); the
/// engine reads them around each law to split a step's lowering by law (`StepStats::rock`, `docs/WORLD-EROSION.md` 12).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Audit {
    pub cut_m3: f64,
    pub soluble_m3: f64,
    pub creep_m3: f64,
}

impl Patch {
    /// A bare patch (bedrock at 0, no cover, the edge nodes outlets).
    pub fn new(nx: usize, ny: usize, dx: f64, x0: f64, y0: f64) -> Patch {
        let n = nx * ny;
        let mut fixed = vec![false; n];
        for j in 0..ny {
            for i in 0..nx {
                if i == 0 || j == 0 || i == nx - 1 || j == ny - 1 {
                    fixed[j * nx + i] = true;
                }
            }
        }
        Patch { nx, ny, dx, x0, y0, zb: vec![0.0; n], rock: vec![0; n], cov: vec![0; n * NSP], fixed, bed_units: vec![0; n], rocks: Vec::new(), sea_m: 0.0, books: Books::default(), solute_base: vec![f64::NEG_INFINITY; n], zs: vec![0.0; n], inv_bulk: [0.0; NSP], audit: Audit::default(), act: Vec::new(), act_m: 0.0 }
    }

    pub fn len(&self) -> usize {
        self.nx * self.ny
    }
    pub fn is_empty(&self) -> bool {
        self.nx == 0 || self.ny == 0
    }
    /// A node's area, m2.
    pub fn cell_area(&self) -> f64 {
        self.dx * self.dx
    }
    pub fn idx(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }
    pub fn xy(&self, k: usize) -> (f64, f64) {
        (self.x0 + (k % self.nx) as f64 * self.dx, self.y0 + (k / self.nx) as f64 * self.dx)
    }

    /// Put a rock in the palette (the same name twice is one rock). With the palette full the rock is folded into the
    /// first rock of its class (counted in `books.blended`), else into the last.
    pub fn rock_tag(&mut self, info: &RockInfo) -> u8 {
        if let Some(p) = self.rocks.iter().position(|r| r.name == info.name) {
            return p as u8;
        }
        if self.rocks.len() < NR {
            self.rocks.push(info.clone());
            let r = self.rocks.len() - 1;
            for c in 0..NC {
                self.inv_bulk[r * NC + c] = UNIT_KG / (info.density * (1.0 - POROSITY[c]) * self.dx * self.dx);
            }
            return r as u8;
        }
        self.books.blended += 1;
        self.rocks.iter().position(|r| r.lith == info.lith).unwrap_or(NR - 1) as u8
    }

    /// Metres of cover at a node.
    pub fn thickness(&self, k: usize) -> f64 {
        let c = &self.cov[k * NSP..(k + 1) * NSP];
        let mut h = 0.0;
        for s in 0..NSP {
            h += c[s] as f64 * self.inv_bulk[s];
        }
        h
    }

    /// The surface height at a node (bedrock plus cover).
    #[inline]
    pub fn surface(&self, k: usize) -> f64 {
        self.zs[k]
    }
    pub fn surfaces(&self) -> &[f64] {
        &self.zs
    }

    /// Recompute every surface from the bedrock and the cover.
    pub fn refresh(&mut self) {
        for k in 0..self.len() {
            self.zs[k] = self.zb[k] + self.thickness(k);
        }
    }

    pub fn inv_bulk(&self, sp: usize) -> f64 {
        self.inv_bulk[sp]
    }

    /// Give a species the bulk density (kg/m3, pores in) of the loose material it is in the world: the height a mass of it makes then
    /// follows the world's own compositions (`makeup`'s sand and regolith), not the density of its rock and a class's porosity. The cover's
    /// heights are recomputed.
    pub fn set_bulk_density(&mut self, sp: usize, rho: f64) {
        self.inv_bulk[sp] = UNIT_KG / (rho * self.dx * self.dx);
        self.refresh();
    }

    /// Units of cover at a node of one grain class (all rocks).
    pub fn class_units(&self, k: usize, c: usize) -> i64 {
        let mut t = 0;
        for r in 0..NR {
            t += self.cov[k * NSP + r * NC + c];
        }
        t
    }
    /// Units of cover at a node.
    pub fn cover_units(&self, k: usize) -> i64 {
        self.cov[k * NSP..(k + 1) * NSP].iter().sum()
    }

    /// Add `d` units (negative to take) of a species to a node's cover. Panics (in debug) if it would go negative.
    #[inline]
    pub fn put(&mut self, k: usize, sp: usize, d: i64) {
        let v = &mut self.cov[k * NSP + sp];
        *v += d;
        assert!(*v >= 0, "cover went negative at {k} species {sp}: {}", *v);
        self.zs[k] += d as f64 * self.inv_bulk[sp];
        if !self.act.is_empty() {
            // the surface: what arrives lies on top (in the active layer), what leaves leaves from the top first
            let a = &mut self.act[k * NSP + sp];
            *a = if d > 0 { *a + d } else { (*a + d).max(0) };
        }
    }

    /// Add `d` units of a species to a node's cover UNDER its active layer (the soil's production and frost make cover at the rock, not at the
    /// surface). With no active layer it is `put`. Taking (`d < 0`) takes from the substrate first and from the active layer what it lacks.
    #[inline]
    pub fn put_below(&mut self, k: usize, sp: usize, d: i64) {
        if self.act.is_empty() {
            self.put(k, sp, d);
            return;
        }
        let i = k * NSP + sp;
        self.cov[i] += d;
        assert!(self.cov[i] >= 0, "cover went negative at {k} species {sp}: {}", self.cov[i]);
        self.zs[k] += d as f64 * self.inv_bulk[sp];
        if self.act[i] > self.cov[i] {
            self.act[i] = self.cov[i];
        }
    }

    /// Whether the cover has an active layer (EROSION v5).
    #[inline]
    pub fn act_on(&self) -> bool {
        !self.act.is_empty()
    }

    /// Give the cover a surface active layer `la_m` metres thick (EROSION v5): the top of each node's (mixed) cover, its mixture.
    pub fn start_active(&mut self, la_m: f64) {
        self.act = vec![0; self.cov.len()];
        self.act_m = la_m.max(0.0);
        for k in 0..self.len() {
            self.exchange(k);
        }
    }

    /// Metres of the active layer at a node.
    pub fn act_thickness(&self, k: usize) -> f64 {
        let mut h = 0.0;
        for s in 0..NSP {
            h += self.act[k * NSP + s] as f64 * self.inv_bulk[s];
        }
        h
    }

    /// Units of a grain class in a node's active layer (all rocks).
    pub fn act_class_units(&self, k: usize, c: usize) -> i64 {
        (0..NR).map(|r| self.act[k * NSP + r * NC + c]).sum()
    }

    /// HIRANO'S EXCHANGE at the foot of the active layer (EROSION v5): the layer is held at `act_m`. Thicker (the surface built up), its excess
    /// passes into the substrate in the layer's own mixture (aggradation: the interface takes the active layer's composition); thinner (the
    /// surface lowered), the substrate comes up into it in the substrate's mixture (degradation: the interface takes the substrate's), as
    /// far as there is substrate. Only the label moves: the cover, its heights and the books do not change.
    pub fn exchange(&mut self, k: usize) {
        if self.act.is_empty() {
            return;
        }
        let b = k * NSP;
        let la = self.act_m;
        let ha = self.act_thickness(k);
        let tol = 1.0e-4 * la + 1.0e-9;
        if ha > la + tol {
            let phi = (ha - la) / ha;
            for s in 0..NSP {
                let a = self.act[b + s];
                if a > 0 {
                    let mv = ((a as f64 * phi).round() as i64).clamp(0, a);
                    self.act[b + s] = a - mv;
                }
            }
        } else if ha < la - tol {
            let need = la - ha;
            let mut h_sub = 0.0;
            for s in 0..NSP {
                h_sub += (self.cov[b + s] - self.act[b + s]) as f64 * self.inv_bulk[s];
            }
            if h_sub <= 0.0 {
                return;
            }
            if h_sub <= need {
                for s in 0..NSP {
                    self.act[b + s] = self.cov[b + s];
                }
            } else {
                let phi = need / h_sub;
                for s in 0..NSP {
                    let sub = self.cov[b + s] - self.act[b + s];
                    if sub > 0 {
                        self.act[b + s] += ((sub as f64 * phi).round() as i64).clamp(0, sub);
                    }
                }
            }
        }
    }

    /// `exchange` at every node.
    pub fn exchange_all(&mut self) {
        if self.act.is_empty() {
            return;
        }
        for k in 0..self.len() {
            self.exchange(k);
        }
    }

    /// TAKE FROM THE SURFACE (EROSION v5): up to `want[c]` units of each grain class off a node whose cover has an active layer, the surface
    /// lowering no more than `budget_m`, as a flow, a wind or the surf takes grains: from the active layer first, and then, as the surface
    /// lowers, from the substrate Hirano's exchange brings up into the layer in its own mixture, of which the classes not wanted (or no longer
    /// wanted) stay in the layer. So a layer that fills with what the agent cannot take stops it: a lag, an armour, a pavement (the
    /// continuous exchange, solved in closed form: at most `NC + 2` pieces). Returns the units taken by species (removed from the cover).
    pub fn take_top(&mut self, k: usize, want: &[i64; NC], budget_m: f64) -> [i64; NSP] {
        let mut got = [0i64; NSP];
        if self.act.is_empty() {
            return got;
        }
        let b = k * NSP;
        let mut left = *want;
        let mut budget = budget_m.max(0.0);
        // 1. the active layer
        for c in 0..NC {
            if left[c] <= 0 {
                continue;
            }
            let mut w = [0.0f64; NR];
            let (mut have, mut hm) = (0i64, 0.0f64);
            for r in 0..NR {
                let a = self.act[b + r * NC + c];
                w[r] = a as f64;
                have += a;
                hm += a as f64 * self.inv_bulk[r * NC + c];
            }
            if have <= 0 {
                continue;
            }
            let ib = hm / have as f64;
            let t = left[c].min(have).min((budget / ib.max(1.0e-300)).floor().min(9.0e15) as i64);
            if t <= 0 {
                continue;
            }
            let mut parts = [0i64; NR];
            split_units(t, &w, &mut parts);
            let mut took = 0i64;
            for r in 0..NR {
                let s = r * NC + c;
                let u = parts[r].min(self.act[b + s]);
                if u > 0 {
                    self.put(k, s, -u);
                    got[s] += u;
                    took += u;
                    budget -= u as f64 * self.inv_bulk[s];
                }
            }
            left[c] -= took;
        }
        // 2. the substrate, as the surface lowers through it
        for _ in 0..NC + 2 {
            let mut sub = [0i64; NSP];
            let mut m_sub = 0i64;
            for s in 0..NSP {
                sub[s] = self.cov[b + s] - self.act[b + s];
                m_sub += sub[s];
            }
            if m_sub <= 0 || budget <= 0.0 {
                break;
            }
            let w_now: [bool; NC] = std::array::from_fn(|c| left[c] > 0);
            let wanted = |c: usize| w_now[c];
            let (mut hr, mut ht) = (0.0f64, 0.0f64);
            let mut fc = [0.0f64; NC];
            let mut any = false;
            for s in 0..NSP {
                let f = sub[s] as f64 / m_sub as f64;
                let c = s % NC;
                if wanted(c) {
                    ht += f * self.inv_bulk[s];
                    fc[c] += f;
                } else {
                    hr += f * self.inv_bulk[s];
                }
            }
            for c in 0..NC {
                if wanted(c) && fc[c] > 0.0 {
                    any = true;
                }
            }
            if !any {
                break;
            }
            let room = (self.act_m - self.act_thickness(k)).max(0.0);
            let mut m = m_sub as f64;
            if hr > 0.0 {
                m = m.min(room / hr);
            }
            if ht > 0.0 {
                m = m.min(budget / ht);
            }
            for c in 0..NC {
                if wanted(c) && fc[c] > 0.0 {
                    m = m.min(left[c] as f64 / fc[c]);
                }
            }
            if m < 1.0 {
                break;
            }
            let phi = (m / m_sub as f64).min(1.0);
            let mut moved = 0i64;
            for s in 0..NSP {
                if sub[s] <= 0 {
                    continue;
                }
                let u = ((sub[s] as f64 * phi).round() as i64).clamp(0, sub[s]);
                if u <= 0 {
                    continue;
                }
                let c = s % NC;
                if wanted(c) {
                    self.put_below(k, s, -u);
                    got[s] += u;
                    left[c] -= u;
                    budget -= u as f64 * self.inv_bulk[s];
                } else {
                    self.act[b + s] += u;
                }
                moved += u;
            }
            if moved == 0 {
                break;
            }
        }
        got
    }

    /// TAKE A DEPTH OFF THE TOP (EROSION v5): `h_m` metres of a node's cover from the surface down, the active layer first (in its mixture) and
    /// then the substrate (in its own), as a slide or a slip takes the ground above its plane. With no active layer, the mixed column's
    /// share. Returns the units taken by species (removed from the cover).
    pub fn take_depth(&mut self, k: usize, h_m: f64) -> [i64; NSP] {
        let mut got = [0i64; NSP];
        let h = self.thickness(k);
        if h_m <= 0.0 || h <= 0.0 {
            return got;
        }
        let b = k * NSP;
        if self.act.is_empty() {
            let phi = (h_m / h).clamp(0.0, 1.0);
            for s in 0..NSP {
                let cur = self.cov[b + s];
                let t = ((cur as f64 * phi).round() as i64).min(cur);
                if t > 0 {
                    self.put(k, s, -t);
                    got[s] += t;
                }
            }
            return got;
        }
        let ha = self.act_thickness(k);
        let from_act = h_m.min(ha);
        if ha > 0.0 && from_act > 0.0 {
            let phi = (from_act / ha).clamp(0.0, 1.0);
            for s in 0..NSP {
                let a = self.act[b + s];
                let t = ((a as f64 * phi).round() as i64).min(a);
                if t > 0 {
                    self.put(k, s, -t);
                    got[s] += t;
                }
            }
        }
        let rest = h_m - from_act;
        if rest > 0.0 {
            let mut hs = 0.0;
            for s in 0..NSP {
                hs += (self.cov[b + s] - self.act[b + s]) as f64 * self.inv_bulk[s];
            }
            if hs > 0.0 {
                let phi = (rest / hs).clamp(0.0, 1.0);
                for s in 0..NSP {
                    let sub = self.cov[b + s] - self.act[b + s];
                    let t = ((sub as f64 * phi).round() as i64).min(sub);
                    if t > 0 {
                        self.put_below(k, s, -t);
                        got[s] += t;
                    }
                }
            }
        }
        got
    }

    /// Lower (or, negative, raise) the bedrock at a node by a mass of its rock: `units` whole units, the height following
    /// exactly (`units * UNIT_KG / (density * area)`). The mass is returned for the caller to place; nothing is booked.
    pub fn cut_bedrock(&mut self, k: usize, units: i64) {
        let r = &self.rocks[self.rock[k] as usize];
        let dz = units as f64 * UNIT_KG / (r.density * self.cell_area());
        self.zb[k] -= dz;
        self.zs[k] -= dz;
        self.bed_units[k] -= units;
        self.audit.cut_m3 += dz * self.cell_area();
    }

    /// Whole units a depth of bedrock lowered at a node is.
    pub fn units_of_lowering(&self, k: usize, dz_m: f64) -> i64 {
        let r = &self.rocks[self.rock[k] as usize];
        (dz_m * r.density * self.cell_area() / UNIT_KG).round() as i64
    }

    /// The identity of the cover.
    pub fn balance(&self) -> Balance {
        let mut cover = [0i64; NR];
        for k in 0..self.len() {
            for r in 0..NR {
                for c in 0..NC {
                    cover[r] += self.cov[k * NSP + r * NC + c];
                }
            }
        }
        let b = &self.books;
        let mut residual = [0i64; NR];
        for r in 0..NR {
            let mut ex = 0;
            let mut im = 0;
            for c in 0..NC {
                ex += b.exported[r * NC + c];
                im += b.imported[r * NC + c];
            }
            residual[r] = cover[r] - b.cover0[r] + ex + b.dissolved[r] - im - b.released[r];
        }
        Balance { residual, cover }
    }

    /// Start the books from the present cover (call after loading).
    pub fn start_books(&mut self) {
        let mut cover0 = [0i64; NR];
        for k in 0..self.len() {
            for r in 0..NR {
                for c in 0..NC {
                    cover0[r] += self.cov[k * NSP + r * NC + c];
                }
            }
        }
        self.books = Books { cover0, blended: self.books.blended, ..Books::default() };
        self.refresh();
    }

    /// Total mass of cover in kg.
    pub fn cover_kg(&self) -> f64 {
        self.cov.iter().sum::<i64>() as f64 * UNIT_KG
    }

    /// Mass of each rock's cover in kg (composition by rock).
    pub fn cover_by_rock_kg(&self) -> Vec<(String, f64)> {
        let b = self.balance();
        self.rocks.iter().enumerate().map(|(r, i)| (i.name.clone(), b.cover[r] as f64 * UNIT_KG)).collect()
    }
}

/// Split `total` whole units over weights, exactly (largest remainder, ties to the lower index): the shares sum to
/// `total`. Weights need not be normalised; all zero gives everything to the first.
pub fn split_units(total: i64, w: &[f64], out: &mut [i64]) {
    let sum: f64 = w.iter().sum();
    if total <= 0 || !(sum > 0.0) {
        for o in out.iter_mut() {
            *o = 0;
        }
        if total > 0 {
            out[0] = total;
        }
        return;
    }
    let mut given = 0i64;
    let mut best = 0usize;
    let mut best_frac = -1.0f64;
    for i in 0..w.len() {
        let x = total as f64 * w[i] / sum;
        // x >= 0 (weights are not negative), so truncation is the floor: the same number, without a libm call per weight
        let f = if x >= 0.0 && x < 9.0e15 { (x as i64) as f64 } else { x.floor() };
        out[i] = f as i64;
        given += out[i];
        if x - f > best_frac {
            best_frac = x - f;
            best = i;
        }
    }
    // the remainder (at most one unit per weight) goes by largest fractional part: one pass is enough for one; for several
    // give them out one at a time to the largest remaining fractions
    let mut left = total - given;
    if left == 1 {
        // one unit left: it goes to the largest fraction, ties to the lower index, which is `best` (the sort below gives the same; this
        // is only the cost: most splits in a sweep leave one unit)
        out[best] += 1;
    } else if left > 0 {
        let mut buf = [(0.0f64, 0usize); NSP];
        let frac = &mut buf[..w.len()];
        for i in 0..w.len() {
            frac[i] = (total as f64 * w[i] / sum - out[i] as f64, i);
        }
        frac.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        for &(_, i) in frac.iter() {
            if left == 0 {
                break;
            }
            out[i] += 1;
            left -= 1;
        }
        if left > 0 {
            out[best] += left;
        }
    } else if left < 0 {
        out[best] += left;
    }
}
