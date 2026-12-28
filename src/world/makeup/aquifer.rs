//! MAKEUP v3: the ground water in the voxels.
//!
//! The chemistry realm (`chem::ground`, `chem::realm_water`) knows each land column's ground water as ONE number, the pore water
//! between the table and the Ghyben-Herzberg interface down to 10 km (`ColChem::ground_mol`, "the book"), made from the porosity the
//! realm gave each bed (0 for a crystalline one) and a 1 % crust below the pile (`ground::Set::below_porosity`, a placeholder).
//! This module spreads that book into the voxels:
//!
//!  * `BAND_EDGES_M`: twelve depth bands under the ground, shared by the porosity profile, the compositions and `water_at`.
//!  * A column's rock as the realm's ground water saw it (`GRock`: the weathered mantle's layers over the beds, then the crust to 10 km)
//!    gets a porosity of two kinds, by the rock's class and depth: a FIXED one (the realm's own bed porosity, the weathered mantle's
//!    porosity, a lava's porosity falling with depth) and a SCALABLE one (a crystalline rock's matrix and fracture porosity: its
//!    SHAPE with depth is the sources', its amplitude is the book's).
//!  * `ColAq::build` solves the one number that closes the book EXACTLY: the amplitude `scale` of the scalable porosity (reported: it
//!    says how far the realm's 1 % placeholder is from the sources' crystalline rock) so that the water in the bands, kilogram for
//!    kilogram, is the column's book less the perched water.
//!  * Perched bodies (`Perched`): a layer that cannot pass the recharge (its vertical conductivity under it) and has unsaturated rock
//!    under it holds a Dupuit mound of the recharge on top (Brock; the Dupuit lens of the GW Project Box 6).
//!  * The permeability of a band is the realm's own (`Layer::k_m2`: the class permeability at 100 m times the realm's depth law
//!    `ground::DepthLaw`), so the table the realm solved and the water the voxels hold are one system.
//!
//! Sources (all read, quoted in source notes: mk3-A-crystalline.md, mk3-B-basalt.md, mk3-C-wells.md); every constant below names its
//! source or is marked `judgment:`.

use super::*;
use crate::world::chem::ground::{DepthLaw, Lith, Set};

/// The depth bands under the ground, m (judgment: geometric steps of about 2.2; they carry the breaks the sources print at 150 m,
/// 650 m and 1,300 m and the weathered mantle's 30 and 70 m). The last edge is the realm's `ground::Set::d_max_m`.
pub const NB: usize = 12;
pub const BAND_EDGES_M: [f64; NB + 1] = [0.0, 2.0, 5.0, 12.0, 30.0, 70.0, 150.0, 300.0, 650.0, 1300.0, 2700.0, 5500.0, 10_000.0];
pub const D_MAX_M: f64 = 10_000.0;

/// The band holding a depth (the last one for a depth past `D_MAX_M`).
pub fn band_of(depth_m: f64) -> usize {
    let d = depth_m.max(0.0);
    (0..NB).find(|&b| d < BAND_EDGES_M[b + 1]).unwrap_or(NB - 1)
}

/// The thickness of `[a, b)` inside band `bd`, m.
pub fn overlap(bd: usize, a: f64, b: f64) -> f64 {
    (b.min(BAND_EDGES_M[bd + 1]) - a.max(BAND_EDGES_M[bd])).max(0.0)
}

// ───────────────────────── the laws: porosity ─────────────────────────

/// A crystalline rock's connected MATRIX porosity above `CRYST_DEEP_FROM_M`: 0.3 %. Source: "Measured matrix/connected porosity
/// typically 0.20%-0.45% (range 0.2-2.3%)" (van den Berg et al. 2026 introduction, preprint, SECONDARY; mk3-A section 5b); Stober's slide: "Porosity
/// of crystalline basement is very low (~0.5%)" (mk3-A section 5, 1-5 km). judgment: the middle of the typical range.
pub const CRYST_MATRIX_PHI: f64 = 0.003;
/// Below `CRYST_DEEP_FROM_M`: 0.2 %. Source: "connected porosities ... generally <0.002 and perhaps <<0.002" for the deeper crust (Ingebritsen &
/// Manning 2002, PNAS 99:9113, full text, mk3-A section 1a). judgment: the printed bound taken as the value. Achtziger-Zupancic et al. 2017 (JGR
/// 122:3513, full text): "matrix porosity takes over the control of rock-mass permeability below about 1000 m" (the depth below).
pub const CRYST_MATRIX_PHI_DEEP: f64 = 0.002;
pub const CRYST_DEEP_FROM_M: f64 = 1000.0;

/// A crystalline rock's open-fracture (kinematic) porosity by depth: the mean over the four hydraulic rock domains of the Laxemar site of
/// SKB R-08-91 Tables 7-9 and 7-4 (full report; mk3-A section 5b): 0-150 m 2.1, 3.0, 2.9, 4.9e-3; 150-400 m 0.85, 2.2, 0.58, 2.2e-3; 400-650 m 0.47, 1.0,
/// 0.29, 0.63e-3; 650-1000 m 0.035 (the source's own flag: perhaps missing a factor 5), 0.12, 0.12, 0.018e-3. (from m, to m, porosity.)
pub const FRACTURE_BINS: [(f64, f64, f64); 4] = [(0.0, 150.0, 3.225e-3), (150.0, 400.0, 1.4575e-3), (400.0, 650.0, 5.975e-4), (650.0, 1000.0, 7.325e-5)];
/// Below 1 km the fracture porosity follows the cubic law at fixed fracture spacing (k = N b^3 / 12, phi = N b, so phi goes as k^(1/3): GW Project
/// section 5.6, mk3-A section 5b) with Manning & Ingebritsen's k going as z^-3.2 (Ingebritsen & Manning 2002 PNAS Fig. 1, full text): phi goes as
/// z^(-3.2/3). judgment: that fixed spacing. The curve reaches 6.3e-6 at 10 km; the same paper's Snow-curve porosity there is about 5e-6 (read off a figure).
pub const FRACTURE_TAIL_EXPONENT: f64 = 3.2 / 3.0;

/// The saprolite's and a lava's clay saprolite's porosity: 0.35. Source: "regolith porosities that range from 35 to 55 percent" (USGS WRI 02-4105 p. 18,
/// Piedmont, mk3-A section (c)); Hawaii's weathered profile falls from 42 % to 18 % with depth (mk3-B A11, from the archive; mean 30 %). judgment: the low
/// end of the Piedmont range, a little over the Hawaii mean.
pub const SAPROLITE_PHI: f64 = 0.35;
/// The fissured layer under it: 3 %. Source: "a significant porosity from 1 to 5%" (Kouame et al. 2021 citing Marechal et al. 2003; SECONDARY; mk3-A
/// section (c)). judgment: the middle of the range.
pub const FISSURED_PHI: f64 = 0.03;

/// A lava's porosity against depth, as a share of its surface value: Hole 504B (Fisher 1998, Rev. Geophys. 36:143, p. 155-156, after Becker 1985): "11-14%
/// in the upper 150 m of basement to 7-10% in the next 500 m, dropping to 1-3% ... below the upper 700 m": 12.5 %, 8.5 %, 2 % of one another.
/// judgment: ocean-crust lava applied to a subaerial island's lava (Hawaii's own statements are qualitative: mk3-B section (b), "no source gives K(depth)").
pub fn basalt_depth_factor(depth_m: f64) -> f64 {
    if depth_m < 150.0 {
        1.0
    } else if depth_m < 700.0 {
        8.5 / 12.5
    } else {
        2.0 / 12.5
    }
}

/// A crystalline rock's total porosity (matrix and open fractures) at a depth, and the fracture part alone.
pub fn crystalline_phi(depth_m: f64) -> f64 {
    let m = if depth_m < CRYST_DEEP_FROM_M { CRYST_MATRIX_PHI } else { CRYST_MATRIX_PHI_DEEP };
    m + fracture_phi(depth_m)
}

pub fn fracture_phi(depth_m: f64) -> f64 {
    for &(a, b, p) in &FRACTURE_BINS {
        if depth_m < b && depth_m >= a {
            return p;
        }
    }
    let last = FRACTURE_BINS[FRACTURE_BINS.len() - 1];
    last.2 * (depth_m.max(last.1) / last.1).powf(-FRACTURE_TAIL_EXPONENT)
}

// ───────────────────────── WIRE v2: rock lava sets in play ─────────────────────────

/// WIRE v2: the connected porosity and the permeability (log10 m2) of rock lava sets in play (`liquid::Set`), fresh (unaltered). Sources, quoted in
/// source notes: mk3-B-basalt.md and source notes: wire2.md:
///  * a flow's interior and its chilled crust: Valgardur (Scott et al. 2023, ESSD 15:1165, Table 5), lava flow, unaltered: connected porosity "0.13+/-0.10
///    (267)"; its permeability the realm's own youngest lava (`chem::ground::young_k_hawaii`: Kona's young lavas, 7,500 ft/d, WRIR 99-4073 Table 5), the
///    aquifer-scale value (clinker, interflow zones and cracks carry it: USGS SIR p. 22), not the lab core's -15.2;
///  * hyaloclastite: Valgardur, unaltered: "0.34+/-0.10 (114)", log10 k "-12.9+/-1.7 (82)";
///  * pillows: Hole 504B (Fisher 1998 after Becker 1985): "11-14% in the upper 150 m of basement" (12.5 %); bulk permeability "10^-14 to 10^-13 m^2 in
///    the shallowest 200 m" (judgment: the geometric middle, -13.5).
pub fn set_lava_pores(set: crate::world::liquid::Set) -> (f64, f64) {
    use crate::world::liquid::Set as S;
    match set {
        S::Crystalline | S::GlassyCrust => (0.13, crate::world::chem::ground::young_k_hawaii()[0].1),
        S::Hyaloclastite => (0.34, -12.9),
        S::Pillow => (0.125, -13.5),
    }
}

/// The vertical conductivity of a layer as a share of its horizontal: 1/30. Sources: "Kv one to three orders of magnitude less than Kh" (USGS SIR
/// 2015-5164 v2 p. 22) and "5:1 to 200:1" (Hunt 1996 p. B50, mk3-B section (a)). judgment: the geometric middle of 5:1 and 200:1 (32:1).
pub const KV_OVER_KH: f64 = 1.0 / 30.0;

// ───────────────────────── a column's rock ─────────────────────────

/// One layer of a column's rock under the ground, as the realm's ground water saw it: from `top` to `bot` m, its class, the realm's own porosity of
/// the bed, its permeability (log10 m2) at the depth law's reference depth, and the thickness norm of the weathered mantle's layers (their printed
/// conductivity is the layer's mean: `Set::profile_of`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layer {
    pub top: f64,
    pub bot: f64,
    pub lith: Lith,
    pub phi_realm: f64,
    pub log_k_m2: f64,
    pub norm: f64,
}

impl Layer {
    /// The permeability at a depth, m2: the realm's own (class value, depth law, mantle norm).
    pub fn k_m2(&self, depth_m: f64) -> f64 {
        10f64.powf(self.log_k_m2) * DepthLaw::default().f(depth_m.max(0.0)) * self.norm
    }

    /// The porosity at a depth: (fixed part, scalable part).
    pub fn phi_parts(&self, depth_m: f64) -> (f64, f64) {
        match self.lith {
            Lith::Saprolite | Lith::LavaClay => (SAPROLITE_PHI, 0.0),
            Lith::Fissured => (FISSURED_PHI, 0.0),
            Lith::Crystalline => (0.0, crystalline_phi(depth_m)),
            Lith::Basalt => (self.phi_realm * basalt_depth_factor(depth_m), 0.0),
            _ => (self.phi_realm, 0.0),
        }
    }
}

/// The layers of a column from the realm's rock list (`GRock`, top down) to `D_MAX_M`; below the pile the crust is a crystalline rock of the realm's
/// class permeability (`Set::log_k_crystalline`), as the realm's own profile has it (`Set::profile_of`'s `below`).
pub fn layers_of(rocks: &[GRock]) -> Vec<Layer> {
    let law = DepthLaw::default();
    let mut v: Vec<Layer> = Vec::new();
    let mut top = 0.0;
    for r in rocks {
        if top >= D_MAX_M {
            break;
        }
        let th = r.th_m.max(0.0);
        if th <= 0.0 {
            continue;
        }
        let norm = if matches!(r.lith, Lith::Saprolite | Lith::Fissured | Lith::LavaClay) {
            let w = law.integral(top, top + th);
            if w > 0.0 { th / w } else { 1.0 }
        } else {
            1.0
        };
        v.push(Layer { top, bot: (top + th).min(D_MAX_M), lith: r.lith, phi_realm: r.porosity, log_k_m2: r.log_k_m2, norm });
        top += th;
    }
    if top < D_MAX_M {
        v.push(Layer { top, bot: D_MAX_M, lith: Lith::Crystalline, phi_realm: 0.0, log_k_m2: Set::default().log_k_crystalline, norm: 1.0 });
    }
    v
}

/// The class a bed of a kind has in the realm's ground water (`Realm::bed_rock`'s own rule), for a bake that holds no rock list: judgment, the debris
/// as `Siliciclastic`.
pub fn lith_of_kind(kind: Kind, meta: bool) -> Lith {
    match kind {
        Kind::Flow | Kind::Pillow | Kind::Hyaloclastite => Lith::Basalt,
        Kind::Cumulate | Kind::Intrusive | Kind::Basement => Lith::Crystalline,
        _ if meta => Lith::Crystalline,
        Kind::Regolith | Kind::Clastic => Lith::Siliciclastic,
        Kind::Carbonate => Lith::Carbonate,
        Kind::Evaporite => Lith::Evaporite,
    }
}

/// The band means of a column's porosity (fixed and scalable parts) and permeability (log10 m2), by 24 midpoints a layer inside a band.
#[derive(Clone, Debug, PartialEq)]
pub struct Shape {
    pub fixed: [f64; NB],
    pub scal: [f64; NB],
    pub log_k: [f64; NB],
}

pub fn shape_of(layers: &[Layer]) -> Shape {
    let mut s = Shape { fixed: [0.0; NB], scal: [0.0; NB], log_k: [0.0; NB] };
    for b in 0..NB {
        let (a, z) = (BAND_EDGES_M[b], BAND_EDGES_M[b + 1]);
        let w = z - a;
        for l in layers {
            let (lo, hi) = (a.max(l.top), z.min(l.bot));
            if hi <= lo {
                continue;
            }
            let n = 24;
            let dz = (hi - lo) / n as f64;
            for i in 0..n {
                let d = lo + (i as f64 + 0.5) * dz;
                let (f, c) = l.phi_parts(d);
                s.fixed[b] += f * dz / w;
                s.scal[b] += c * dz / w;
                s.log_k[b] += l.k_m2(d).max(1.0e-30).log10() * dz / w;
            }
        }
    }
    s
}

// ───────────────────────── perched bodies ─────────────────────────

/// A perched body: the depths of its top and bottom under the ground, m (it rests on an aquitard's top), the Dupuit mound's crest height, and the
/// conductivities it was made of (m/yr).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Perched {
    pub top_m: f64,
    pub bot_m: f64,
    pub h_max_m: f64,
    pub k_above_m_yr: f64,
    pub k_vertical_below_m_yr: f64,
}

/// The conductivity of a permeability, m/yr, by the realm's own water and gravity (`Set::k_m_yr`).
pub fn k_m_yr(k_m2: f64, g_m_s2: f64) -> f64 {
    let s = Set::default();
    k_m2 * s.rho_w * g_m_s2 / s.mu_pa_s * 365.25 * 86400.0
}

/// The shortest stretch of unsaturated rock under a perching layer that makes a body perched (and not the regional table's own fringe), m. judgment: 2 m,
/// the finest depth band (`BAND_EDGES_M`).
pub const PERCH_MIN_UNSAT_M: f64 = 2.0;

/// The perched bodies of a column: a layer (not the top one: the recharge got through it) whose top lies over the table, with at least `PERCH_MIN_UNSAT_M` of it
/// (or of the layers under it) above the table, and whose vertical conductivity (`KV_OVER_KH` of its horizontal, over the part above the table) is under the
/// recharge `n_m_yr`, holds on its top a Dupuit lens of the recharge in the layer above it:
/// `h_max = (L/2) sqrt((q - K_v) / K_h)` for `q > K_v`, q the flux that reaches the layer (the recharge less what the layers over it hold back: each passes at most its own K_v; the GW Project's Box 6-4 lens, leakage taken at unit gradient: Brock's mound, mk3-C P2/P3;
/// the existence test `N > K_v` is Brock's), L the full width between drains (twice the hillslope length, `Hillslope::length_m`: judgment, the
/// realm's own 100 m). The lens is spread over the layer as its lateral mean, `pi/4` of the crest (the mean of a Dupuit parabola), at most the layer's
/// own thickness. judgment: that spread (the mound is a few hundred metres wide, below the voxel column's own scale of interest). The physical test
/// of the source ("an unsaturated zone between the lens and the regional table") is the rock under the perching layer's top being over the table: a layer
/// that holds the table itself perches water on its top when the part of it over the table is the unsaturated zone (the soil-bedrock contact of a
/// crystalline country: the deep rock's conductivity under the recharge, the table deep in it).
pub fn perched_bodies(layers: &[Layer], n_m_yr: f64, table_depth_m: f64, g_m_s2: f64, hill_len_m: f64) -> Vec<Perched> {
    let mut out = Vec::new();
    if !(n_m_yr > 0.0) || !(table_depth_m > 0.0) || layers.is_empty() {
        return out;
    }
    // the flux that reaches a layer's top: the recharge, less what a layer over it lets through (a layer passes at most its vertical conductivity)
    let mut q = n_m_yr;
    for i in 0..layers.len() {
        let l = &layers[i];
        if table_depth_m - l.top < PERCH_MIN_UNSAT_M {
            break;
        }
        let bot = l.bot.min(table_depth_m);
        let kh = k_m_yr(l.k_m2(0.5 * (l.top + bot)), g_m_s2);
        let kv = kh * KV_OVER_KH;
        if i > 0 && kv < q {
            let above = &layers[i - 1];
            let k1 = k_m_yr(above.k_m2(0.5 * (above.top + above.bot)), g_m_s2);
            if k1 > 0.0 {
                let h_max = hill_len_m * ((q - kv) / k1).sqrt();
                let h = (std::f64::consts::FRAC_PI_4 * h_max).min(above.bot - above.top);
                if h > 0.0 {
                    out.push(Perched { top_m: l.top - h, bot_m: l.top, h_max_m: h_max, k_above_m_yr: k1, k_vertical_below_m_yr: kv });
                }
            }
        }
        q = q.min(kv);
    }
    out
}

// ───────────────────────── a column's water ─────────────────────────

/// What a column's ground water is made of: its layers, their band means, the one scale that closes its book, the reference water its beds hold of
/// their own (kg/m3 per band: a porous bed's own recorded pore water is not added twice), the perched bodies, and the bands' thickness of water the
/// book counts.
#[derive(Clone, Debug, PartialEq)]
pub struct ColAq {
    pub layers: Vec<Layer>,
    pub shape: Shape,
    /// The scale of the crystalline porosity that closes the book (1: not closed against one: a column under the sea, or a bake of no waters), and
    /// the common factor of every porosity where even the fixed one holds more than the book (1 unless it does).
    pub scale: f64,
    pub lam: f64,
    pub own_ref: [f64; NB],
    pub perched: Vec<Perched>,
    /// The thickness of each band the book's water fills (the main body from the table down to the interface or 10 km, and the perched bodies), m.
    pub t_wet: [f64; NB],
    /// The book, kg of H2O under the sample's area, and the water the closure puts there (the same to rounding), and the closure's fluid: its
    /// density kg/m3 and the mass fraction of it that is H2O.
    pub book_kg: f64,
    pub water_kg: f64,
    pub rho: f64,
    pub h2o: f64,
    pub table_depth_m: f64,
    pub closure_bot_m: f64,
    pub area_m2: f64,
    pub closed: bool,
}

/// The inputs of `ColAq::build`.
pub struct AqIn<'a> {
    pub layers: Vec<Layer>,
    pub own_ref: [f64; NB],
    pub table_depth_m: f64,
    pub closure_bot_m: f64,
    /// The book, kg of H2O (None: nothing to close against).
    pub book_kg: Option<f64>,
    pub rho: f64,
    pub h2o: f64,
    pub recharge_m_yr: f64,
    pub g_m_s2: f64,
    pub area_m2: f64,
    pub hill_len_m: f64,
    pub label: &'a str,
}

impl ColAq {
    pub fn build(i: AqIn) -> ColAq {
        let shape = shape_of(&i.layers);
        let perched = perched_bodies(&i.layers, i.recharge_m_yr, i.table_depth_m, i.g_m_s2, i.hill_len_m);
        let mut t_wet = [0.0; NB];
        for b in 0..NB {
            t_wet[b] = overlap(b, i.table_depth_m, i.closure_bot_m);
            for p in &perched {
                t_wet[b] += overlap(b, p.top_m, p.bot_m);
            }
        }
        let mut aq = ColAq {
            layers: i.layers,
            shape,
            scale: 1.0,
            lam: 1.0,
            own_ref: i.own_ref,
            perched,
            t_wet,
            book_kg: i.book_kg.unwrap_or(0.0),
            water_kg: 0.0,
            rho: i.rho,
            h2o: i.h2o,
            table_depth_m: i.table_depth_m,
            closure_bot_m: i.closure_bot_m,
            area_m2: i.area_m2,
            closed: false,
        };
        if let Some(book) = i.book_kg {
            aq.close(book);
        } else {
            aq.water_kg = aq.water_of(1.0, 1.0);
        }
        let _ = i.label;
        aq
    }

    /// The total porosity of a band for a scale and a common factor.
    fn phi_with(&self, b: usize, s: f64, lam: f64) -> f64 {
        lam * (self.shape.fixed[b] + s * self.shape.scal[b])
    }

    /// The water the book counts for a scale and a common factor, kg of H2O.
    fn water_of(&self, s: f64, lam: f64) -> f64 {
        let mut w = 0.0;
        for b in 0..NB {
            if self.t_wet[b] > 0.0 {
                w += self.t_wet[b] * self.h2o * (self.phi_with(b, s, lam) * self.rho - self.own_ref[b]).max(0.0);
            }
        }
        w * self.area_m2
    }

    /// Solve the scale so that the water is the book (to rounding): first the crystalline porosity's amplitude; where even with none the fixed
    /// porosities hold more than the book, every porosity by one factor under 1; where there is no crystalline rock to scale and the fixed ones hold
    /// less, by one factor over 1.
    fn close(&mut self, book: f64) {
        self.book_kg = book;
        if !(book > 0.0) {
            self.scale = 0.0;
            self.lam = 0.0;
            self.water_kg = 0.0;
            self.closed = true;
            return;
        }
        let w0 = self.water_of(0.0, 1.0);
        let bisect = |f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64| -> f64 {
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if f(mid) < book {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        if w0 >= book {
            self.scale = 0.0;
            self.lam = bisect(&|l| self.water_of(0.0, l), 0.0, 1.0);
        } else {
            let mut hi = 1.0;
            while self.water_of(hi, 1.0) < book && hi < 1.0e15 {
                hi *= 2.0;
            }
            if self.water_of(hi, 1.0) >= book {
                self.scale = bisect(&|s| self.water_of(s, 1.0), 0.0, hi);
            } else {
                self.scale = 0.0;
                let mut h = 1.0;
                while self.water_of(0.0, h) < book && h < 1.0e15 {
                    h *= 2.0;
                }
                self.lam = bisect(&|l| self.water_of(0.0, l), 1.0, h);
            }
        }
        self.water_kg = self.water_of(self.scale, self.lam);
        self.closed = (self.water_kg - book).abs() <= 1.0e-9 * book.max(1.0);
    }

    /// The total porosity of a band (all of it, the matrix and the open fractures).
    pub fn phi(&self, band: usize) -> f64 {
        self.phi_with(band.min(NB - 1), self.scale, self.lam)
    }

    /// The water a band's rock holds beyond its own record when its pores are full of a fluid of density `rho`, kg per cubic metre of rock.
    pub fn add_kg_m3(&self, band: usize, rho: f64) -> f64 {
        let b = band.min(NB - 1);
        (self.phi(b) * rho - self.own_ref[b]).max(0.0)
    }

    /// The permeability of a band, m2 (the realm's: the geometric mean over the band).
    pub fn k_m2(&self, band: usize) -> f64 {
        10f64.powf(self.shape.log_k[band.min(NB - 1)])
    }

    /// The perched body holding a depth, if any.
    pub fn perched_at(&self, depth_m: f64) -> Option<&Perched> {
        self.perched.iter().find(|p| depth_m >= p.top_m && depth_m < p.bot_m)
    }

    /// The layer holding a depth.
    pub fn layer_at(&self, depth_m: f64) -> &Layer {
        self.layers.iter().find(|l| depth_m < l.bot).unwrap_or(&self.layers[self.layers.len() - 1])
    }
}

// ───────────────────────── wells and springs ─────────────────────────

/// Meinzer's magnitude of a spring by its discharge, m3/s: class 1 at 10 m3/s or more, 2 at 1 to 10, 3 at 0.1 to 1, 4 at 10 to 100 L/s, 5 at 1 to 10 L/s,
/// 6 at 0.1 to 1 L/s, 7 at 10 to 100 cm3/s, 8 under 10 cm3/s (the metric table, mk3-C S8 p. 53).
pub fn spring_class(q_m3_s: f64) -> u8 {
    const LIMITS: [f64; 7] = [10.0, 1.0, 0.1, 0.01, 0.001, 1.0e-4, 1.0e-5];
    LIMITS.iter().position(|&l| q_m3_s >= l).map_or(8, |i| i as u8 + 1)
}

/// What a dug or drilled well gives at steady state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WellYield {
    /// The steady yield, m3/day (the sum of the wall's and the bottom's inflow), and which limit set it.
    pub q_m3_d: f64,
    pub wall_m3_d: f64,
    pub bottom_m3_d: f64,
    pub limit: &'static str,
    /// The water standing in the rock over the well's bottom, m; the drawdown at the well, m; the radius of influence, m.
    pub saturated_m: f64,
    pub drawdown_m: f64,
    pub radius_of_influence_m: f64,
    /// The mean conductivity of the saturated rock the well cuts, m/day, and its transmissivity, m2/day.
    pub k_m_d: f64,
    pub t_m2_d: f64,
}

/// The lowest the water may stand over a well's bottom: 0.5 m (judgment: a pump's intake or a bucket's reach; the source's rule is "the water level in the
/// well reaches the lowest allowed level (pump intake / bottom + margin)", mk3-C W12).
pub const WELL_MARGIN_M: f64 = 0.5;
/// The cap of the radius of influence, m: half the map's cell (judgment: the realm's table is a 1 km cell mean; mk3-C 5.4 item 1 leaves R to a choice and says
/// Q is logarithmic in it).
pub const WELL_R_CAP_M: f64 = 500.0;

/// The steady yield of a well of radius `r_w` and depth `depth_m` (from the ground) in a column: the unconfined Dupuit-Thiem
/// `Q = pi K (h_e^2 - h_w^2) / ln(R / r_w)` (Lohman 1972 USGS PP 708 eq. 31 magnitude; Louwyck 2022 eq. 2; mk3-C W2) through the wall over the saturated
/// rock above the well's bottom (heads from the bottom: `h_e` the saturated thickness, `h_w` the margin), with R the radius where the recharge
/// `N` on the cone is the well's yield, `R = sqrt(Q / (pi N))` (Ernst 1971, eq. 20 of Louwyck 2022; mk3-C W8) by fixed-point iteration, at most `WELL_R_CAP_M`
/// (then the yield is the Thiem yield at that radius and `limit` says "cap"); plus the flat bottom's inflow `5.5 r K H` (Hvorslev 1951 Fig. 12 case 4 in a
/// uniform soil, `q = 2.75 D k H`, D = 2r; mk3-C W5) with `H = h_e - h_w` (judgment: the two inflows add as parallel conductances, mk3-C 5.4 item 3). `K` is the
/// transmissivity over the rock above the bottom divided by its thickness (the realm's own permeability by layer).
pub fn well_yield(aq: &ColAq, table_depth_m: f64, depth_m: f64, r_w_m: f64, n_m_yr: f64, g_m_s2: f64) -> WellYield {
    let none = |limit| WellYield { q_m3_d: 0.0, wall_m3_d: 0.0, bottom_m3_d: 0.0, limit, saturated_m: 0.0, drawdown_m: 0.0, radius_of_influence_m: 0.0, k_m_d: 0.0, t_m2_d: 0.0 };
    let b = depth_m - table_depth_m;
    if !(b > WELL_MARGIN_M) || !(r_w_m > 0.0) {
        return none("dry");
    }
    // the transmissivity of the rock from the table down to the well's bottom, m2/yr (the layers' own permeability at 20 depths each)
    let mut t_yr = 0.0;
    for l in &aq.layers {
        let (lo, hi) = (l.top.max(table_depth_m), l.bot.min(depth_m));
        if hi <= lo {
            continue;
        }
        let n = 20;
        let dz = (hi - lo) / n as f64;
        for i in 0..n {
            t_yr += k_m_yr(l.k_m2(lo + (i as f64 + 0.5) * dz), g_m_s2) * dz;
        }
    }
    let k_yr = t_yr / b;
    let (k_d, t_d) = (k_yr / 365.25, t_yr / 365.25);
    let h_e = b;
    let h_w = WELL_MARGIN_M.min(0.5 * b);
    let n_d = (n_m_yr / 365.25).max(0.0);
    let thiem = |r: f64| std::f64::consts::PI * k_d * (h_e * h_e - h_w * h_w) / (r / r_w_m).ln().max(1.0e-3);
    let bottom = 5.5 * r_w_m * k_d * (h_e - h_w);
    let (mut r, mut limit) = (WELL_R_CAP_M, "cap");
    let mut q = thiem(r) + bottom;
    if n_d > 0.0 {
        // R from the recharge balance on the whole yield; iterate from the cap
        let mut rr = WELL_R_CAP_M;
        for _ in 0..200 {
            let qq = thiem(rr.max(1.5 * r_w_m)) + bottom;
            let next = (qq / (std::f64::consts::PI * n_d)).sqrt();
            if (next - rr).abs() < 1.0e-9 * rr.max(1.0) {
                rr = next;
                break;
            }
            rr = 0.5 * (rr + next);
        }
        if rr < WELL_R_CAP_M {
            r = rr.max(1.5 * r_w_m);
            q = thiem(r) + bottom;
            limit = "recharge";
        }
    }
    WellYield { q_m3_d: q, wall_m3_d: thiem(r), bottom_m3_d: bottom, limit, saturated_m: b, drawdown_m: b - h_w, radius_of_influence_m: r, k_m_d: k_d, t_m2_d: t_d }
}

/// The modified Bessel function K0(x), x > 0: `K_nu(z) = integral_0^inf exp(-z cosh t) cosh(nu t) dt` (DLMF 10.32.9, |ph z| < pi/2), nu = 0, by the
/// trapezoid rule to where the integrand is under exp(-60) (judgment, numerics: steps of 1/400 of that span, at least 2,000).
pub fn bessel_k0(x: f64) -> f64 {
    if !(x > 0.0) {
        return f64::INFINITY;
    }
    if x > 60.0 {
        return 0.0;
    }
    let t_end = (60.0 / x).acosh();
    let n = 2000.max((t_end * 400.0) as usize);
    let dt = t_end / n as f64;
    let mut sum = 0.5 * ((-x).exp() + (-x * t_end.cosh()).exp());
    for i in 1..n {
        sum += (-x * (i as f64 * dt).cosh()).exp();
    }
    sum * dt
}

/// WIRE v3: THE STEADY YIELD OF A PIT THAT CUTS PART OF THE AQUIFER, in anisotropic rock: Hantush's steady partial-penetration term (Reed 1980, USGS
/// TWRI 3-B3, Solution II eq. 10-11 with the large-time `W(u, n pi a r / b) ~ 2 K0(n pi a r / b)`, pp. 9-10; `a = sqrt(K_z / K_r)`), read at the pit's
/// own wall (the observation screen is the pumped one, d = 0 at the table, l = the cut `b`):
/// `f_s = 4 D^2 / (pi^2 b^2) sum_n (1/n^2) sin^2(n pi b / D) K0(n pi a r_w / D)`, and the steady wall flow
/// `Q = 2 pi T s / (ln(R / r_w) + f_s / 2)` (ours: Reed's `W(u)` read as Thiem's `2 ln(R / r)` at steady state, so with f_s = 0 it is
/// `well_yield`'s confined Thiem over the whole fresh thickness). D is the fresh water's thickness under the table (to `aquifer_bot_m` from the ground),
/// T its transmissivity (the layers' own conductivity), s the cut less `WELL_MARGIN_M` (judgment: the drawdown is small against D, so the confined
/// form; Jacob's unconfined correction is left out); R by `well_yield`'s recharge rule, capped at `WELL_R_CAP_M`. The flat bottom adds Hvorslev's
/// `2.75 D_w k_m H` with `k_m = sqrt(K_v K_h)` (Hvorslev 1951 case 4 in anisotropic soil; `well_yield`'s judgment that the two add). Reed: partial
/// penetration matters for a r / b < 1.5.
#[allow(clippy::too_many_arguments)]
pub fn well_yield_pp(aq: &ColAq, table_depth_m: f64, depth_m: f64, aquifer_bot_m: f64, r_w_m: f64, n_m_yr: f64, g_m_s2: f64, kv_over_kh: f64) -> WellYield {
    let none = |limit| WellYield { q_m3_d: 0.0, wall_m3_d: 0.0, bottom_m3_d: 0.0, limit, saturated_m: 0.0, drawdown_m: 0.0, radius_of_influence_m: 0.0, k_m_d: 0.0, t_m2_d: 0.0 };
    let b = depth_m - table_depth_m;
    let d_aq = aquifer_bot_m.min(D_MAX_M) - table_depth_m;
    if !(b > WELL_MARGIN_M) || !(r_w_m > 0.0) || !(d_aq > 0.0) {
        return none("dry");
    }
    let b = b.min(d_aq);
    // the transmissivity of the fresh water's rock, m2/day (the layers' own permeability; 200 geometric steps from the table: judgment, numerics)
    let n = 200;
    let (z0, z1) = (table_depth_m.max(0.01), table_depth_m.max(0.01) + d_aq);
    let q = (z1 / z0).powf(1.0 / n as f64);
    let mut t_yr = 0.0;
    let mut z = z0;
    for _ in 0..n {
        let w = z * q;
        let mid = (z * w).sqrt();
        t_yr += k_m_yr(aq.layer_at(mid).k_m2(mid), g_m_s2) * (w - z);
        z = w;
    }
    let t_d = t_yr / 365.25;
    let k_d = t_d / d_aq;
    // the cut's own conductivity (the rock it cuts), for the bottom's inflow
    let mut tb = 0.0;
    let m = 40;
    for i in 0..m {
        let mid = table_depth_m + (i as f64 + 0.5) * b / m as f64;
        tb += k_m_yr(aq.layer_at(mid).k_m2(mid), g_m_s2) * b / m as f64;
    }
    let kb_d = tb / b / 365.25;
    let a = kv_over_kh.max(0.0).sqrt();
    let mut fs = 0.0;
    if a > 0.0 {
        let pi = std::f64::consts::PI;
        let x1 = pi * a * r_w_m / d_aq;
        let mut nn = 1usize;
        while (nn as f64) * x1 < 60.0 && nn < 2_000_000 {
            let s = (nn as f64 * pi * b / d_aq).sin();
            fs += s * s * bessel_k0(nn as f64 * x1) / (nn * nn) as f64;
            nn += 1;
        }
        fs *= 4.0 * d_aq * d_aq / (pi * pi * b * b);
    }
    let h_w = WELL_MARGIN_M.min(0.5 * b);
    let s = b - h_w;
    let n_d = (n_m_yr / 365.25).max(0.0);
    let wall = |r: f64| 2.0 * std::f64::consts::PI * t_d * s / ((r / r_w_m).ln().max(1.0e-3) + 0.5 * fs);
    let bottom = 5.5 * r_w_m * (kb_d * kb_d * kv_over_kh.max(0.0)).sqrt() * s;
    let (mut r, mut limit) = (WELL_R_CAP_M, "cap");
    let mut qq = wall(r) + bottom;
    if n_d > 0.0 {
        let mut rr = WELL_R_CAP_M;
        for _ in 0..200 {
            let qn = wall(rr.max(1.5 * r_w_m)) + bottom;
            let next = (qn / (std::f64::consts::PI * n_d)).sqrt();
            if (next - rr).abs() < 1.0e-9 * rr.max(1.0) {
                rr = next;
                break;
            }
            rr = 0.5 * (rr + next);
        }
        if rr < WELL_R_CAP_M {
            r = rr.max(1.5 * r_w_m);
            qq = wall(r) + bottom;
            limit = "recharge";
        }
    }
    let _ = k_d;
    WellYield { q_m3_d: qq, wall_m3_d: wall(r), bottom_m3_d: bottom, limit, saturated_m: d_aq, drawdown_m: s, radius_of_influence_m: r, k_m_d: k_d, t_m2_d: t_d }
}

/// WIRE v3: Hantush's steady partial-penetration term at the pit's wall (`well_yield_pp`'s f_s), for a report.
pub fn partial_penetration_fs(b_m: f64, d_aq_m: f64, r_w_m: f64, kv_over_kh: f64) -> f64 {
    let a = kv_over_kh.max(0.0).sqrt();
    let pi = std::f64::consts::PI;
    let b = b_m.min(d_aq_m);
    let x1 = pi * a * r_w_m / d_aq_m;
    let mut fs = 0.0;
    let mut nn = 1usize;
    while (nn as f64) * x1 < 60.0 && nn < 2_000_000 {
        let s = (nn as f64 * pi * b / d_aq_m).sin();
        fs += s * s * bessel_k0(nn as f64 * x1) / (nn * nn) as f64;
        nn += 1;
    }
    fs * 4.0 * d_aq_m * d_aq_m / (pi * pi * b * b)
}

// ───────────────────────── the voxels' water ─────────────────────────

/// What a point of the world holds of water (`Makeup::water_at`).
#[derive(Clone, Debug)]
pub struct WaterAt<'a> {
    /// The share of the pores holding water: 1 under the table (or in a perched body, or under the water over the ground), 0 over it (judgment: no
    /// capillary fringe and no field-capacity film over the table).
    pub saturation: f64,
    /// The water level of the voxel's water, m over the sea in the voxels' own frame (the voxel column's ground less the depth to the table); NaN where no table.
    pub head_m: f64,
    /// The depth of the table under the ground there, m (0: a spring or the sea floor); and of the interface of fresh and salt water.
    pub table_depth_m: f64,
    pub interface_depth_m: f64,
    /// What the pores hold: nothing, the ground water, sea water, a basin's brine.
    pub water: Pores,
    pub perched: bool,
    pub spring: bool,
    /// The total porosity of the rock there (the matrix and the open fractures: the band's), and its permeability, m2, and conductivity, m/s.
    pub porosity: f64,
    pub permeability_m2: f64,
    pub conductivity_m_s: f64,
    /// The chemistry of the pore water: the column's own (the water that went through its soil, the sea's, the basin's brine).
    pub chemistry: Option<&'a Fluid>,
    /// The voxel's composition (with the water in it).
    pub comp: CompId,
}

/// One cell of a region's seed water (`Makeup::seed_water`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeedCell {
    /// The share of the cell's pores holding water (the cell under the table: the part of it under the table's height), the porosity, the pore fluid's mass in
    /// the cell (kg), the head (m over the sea, voxel frame), the permeability (m2), what the pores hold (0 dry, 1 ground water, 2 sea, 3 brine).
    pub saturation: f32,
    pub porosity: f32,
    pub water_kg: f32,
    pub head_m: f32,
    pub permeability_m2: f32,
    pub pores: u8,
    /// WIRE: the H2O (not the solutes) in the cell's pores, kg, and the H2O they hold full of the column's own fresh ground water (what a dry cell
    /// over the table takes when the table rises into it; a cell of sea water or brine: its own fluid's), kg; the hydraulic conductivity, m/s (the
    /// permeability at the world's pull, `water_at`'s); the chemistry column whose book the water is (`u32::MAX`: none).
    pub h2o_kg: f64,
    pub cap_h2o_kg: f64,
    pub conductivity_m_s: f32,
    pub column: u32,
}

impl SeedCell {
    /// A cell with no pore water of the ground's (open air, open water, the deep, a bake with no ground water).
    pub const NONE: SeedCell = SeedCell { saturation: 0.0, porosity: 0.0, water_kg: 0.0, head_m: f32::NAN, permeability_m2: 0.0, pores: 0, h2o_kg: 0.0, cap_h2o_kg: 0.0, conductivity_m_s: 0.0, column: u32::MAX };
}

/// WIRE v2: the samples a side of a 1 km map cell the voxels' mean ground is read at (`MeanGround`). judgment: 16, one every 62.5 m (the fine
/// ground's nodes are 16 m apart: `fine::DX_M`).
pub const SUB_MEAN_N: usize = 16;

/// WIRE v2: the voxels' mean ground over each 1 km map cell (m over the sea), read once a cell (`SUB_MEAN_N` squared samples at the cell's sub-squares'
/// middles) and kept: one caller's (a region's seed, a scout), for ONE `Voxels`.
#[derive(Clone, Debug, Default)]
pub struct MeanGround(std::collections::HashMap<(i32, i32), f64>);

impl MeanGround {
    fn mean_of(v: &Voxels, cx: i32, cy: i32) -> f64 {
        let n = SUB_MEAN_N;
        let d = voxel::CELL_M / n as f64;
        let mut sum = 0.0;
        for b in 0..n {
            for a in 0..n {
                sum += v.ground_m(f64::from(cx) * voxel::CELL_M + (a as f64 + 0.5) * d, f64::from(cy) * voxel::CELL_M + (b as f64 + 0.5) * d);
            }
        }
        sum / (n * n) as f64
    }
    /// The mean ground of a map cell (read and kept the first time).
    pub fn get(&mut self, v: &Voxels, cx: i32, cy: i32) -> f64 {
        *self.0.entry((cx, cy)).or_insert_with(|| MeanGround::mean_of(v, cx, cy))
    }
    /// Read every map cell whose middle is within a cell of the box `[x0, x1] x [y0, y1]` (m).
    pub fn fill(&mut self, v: &Voxels, x0: f64, y0: f64, x1: f64, y1: f64) {
        let c = |m: f64| (m / voxel::CELL_M - 0.5).floor() as i32;
        for cy in c(y0)..=c(y1) + 1 {
            for cx in c(x0)..=c(x1) + 1 {
                self.get(v, cx, cy);
            }
        }
    }
    /// A kept cell's mean, else read it (not kept: a reader that shares the cache read-only).
    pub fn read(&self, v: &Voxels, cx: i32, cy: i32) -> f64 {
        self.0.get(&(cx, cy)).copied().unwrap_or_else(|| MeanGround::mean_of(v, cx, cy))
    }
    /// No cell read yet.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// WIRE: the exchange ledger of the ground water's book (`ColChem::ground_mol`): grams of H2O play has taken out of each chemistry column's pores (a liquid
/// simulation's springs, seeps, pits and flooded caves; negative: given back, rain soaking in), through `&self` so a shared `Arc<Makeup>` takes them while
/// readers hold it. `Makeup::column_water_now_kg` is the bake's book less what was drawn.
pub struct GroundDraw {
    g: Vec<std::sync::atomic::AtomicI64>,
}

impl GroundDraw {
    pub fn new(n: usize) -> GroundDraw {
        GroundDraw { g: (0..n).map(|_| std::sync::atomic::AtomicI64::new(0)).collect() }
    }
    /// Grams drawn from each column, in column order (what a save writes).
    pub fn grams(&self) -> Vec<i64> {
        self.g.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect()
    }
}

/// A spring of the realm's table (`Makeup::springs`): where the table stands at the ground, the water it gives (the solver's: the recharge of its catchment
/// less what the rock and the sea took) and the water that falls on its own cell. Most such cells are SEEPS (a saturated lowland that gives back its own
/// recharge: median discharge over local recharge 1.00); a spring in the usual sense is fed from upslope (`Spring::fed_from_upslope`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spring {
    pub cell: (i32, i32),
    pub x_m: f64,
    pub y_m: f64,
    pub ground_m: f64,
    pub head_m: f64,
    pub discharge_m3_yr: f64,
    pub discharge_l_s: f64,
    pub local_recharge_m3_yr: f64,
    /// What reaches the cell from upslope: the discharge less its own recharge, m3/yr (negative where the cell gives some to a lower neighbour).
    pub lateral_m3_yr: f64,
    pub saturated_share: f64,
    pub class: u8,
    pub column: Option<u32>,
}

/// The share of its discharge a cell must get from upslope to be a spring and not a seep. judgment: 5 % (the cells' discharge over their own recharge is 1.00 to
/// within 5 % for nine in ten of the table's cells at the ground; the rest are fed from upslope).
pub const SPRING_LATERAL_SHARE: f64 = 0.05;

impl Spring {
    /// The table meets the ground here by water that came from upslope, not by the cell's own recharge alone.
    pub fn fed_from_upslope(&self) -> bool {
        self.lateral_m3_yr > SPRING_LATERAL_SHARE * self.discharge_m3_yr
    }
}

impl Makeup {
    /// The ground-water profile of a chemistry column.
    pub fn aquifer(&self, ci: u32) -> Option<&ColAq> {
        self.cols.get(ci as usize).and_then(|c| c.aq.as_ref())
    }

    fn pan_of(&self, ci: u32) -> Option<usize> {
        self.chem.pans.iter().position(|p| p.cols.contains(&ci))
    }

    /// The fluid a kind of pore water is in a column.
    pub fn fluid_of(&self, ci: u32, p: Pores) -> Option<&Fluid> {
        match p {
            Pores::Fresh => Some(self.fluids.soil.get(ci as usize).and_then(|f| f.as_ref()).unwrap_or(&self.fluids.fresh)),
            Pores::Sea => Some(&self.fluids.sea),
            Pores::Brine => self.pan_of(ci).and_then(|p| self.fluids.brines.get(p)),
            Pores::Dry => None,
        }
    }

    /// The water in the book of a column, kg of H2O, recomputed from the compositions themselves: for each band the book counts, the water the column's own
    /// bed there holds beyond its dry record (the banded composition's water less the dry one's), over the band's thickness of water and the sample's area. It
    /// is the book (`ColChem::ground_mol` times the mass of a mole) to rounding: `aquifer::ColAq::build` closes it.
    pub fn column_water_kg(&self, ci: u32) -> Option<f64> {
        let col = self.cols.get(ci as usize)?;
        let aq = col.aq.as_ref()?;
        let kind = if self.pan_of(ci).is_some() { Pores::Brine } else { Pores::Fresh };
        let f = self.fluid_of(ci, kind)?;
        let mut total = 0.0;
        for b in 0..NB {
            if aq.t_wet[b] <= 0.0 {
                continue;
            }
            let mid = 0.5 * (BAND_EDGES_M[b] + BAND_EDGES_M[b + 1]);
            let Some((_, w)) = col.all.iter().map(|x| (dist(x, mid), x.w)).min_by(|a, b| a.0.total_cmp(&b.0)) else { continue };
            let (wet, dry) = (&self.comps[self.pick_w(&w, kind, mid) as usize], &self.comps[w.dry as usize]);
            let add = wet.mineral(Mineral::Water) * wet.density - dry.mineral(Mineral::Water) * dry.density;
            total += aq.t_wet[b] * add * (1.0 - f.dissolved);
        }
        Some(total * aq.area_m2)
    }

    /// WIRE v2: THE TABLE AT SUB-CELL SCALE, in the voxels' frame. The realm's table is a 1 km field: in each map cell the depth to the table under the
    /// cell's ground, set by the cell's hillslope (its streams' stage under the cell's MEAN ground: `chem::ground::Hillslope`; the WATER TABLE v2
    /// diagnosis) or by the table reaching the ground (a spring cell). `table_in` (v1) carries that depth under every voxel's own ground, so inside a
    /// map cell the table copies the voxels' relief metre for metre and stands at the ground over the whole of a spring cell. Here the head is a smooth
    /// surface: in each map cell the voxels' mean ground (`MeanGround`) less the realm's depth there, laid bilinear between the cells' middles; the voxels'
    /// own relief cuts it, so the table meets the ground in the hollows and on the slopes' feet (a seepage line), and stands under the hills. Kept over
    /// the sea's level under land (as `table_in`); the Ghyben-Herzberg interface `delta` times the head under it. A closed basin's brine, a bake without
    /// the 1 km map, or a point with no land cell's depth around it: `table_in`'s table.
    pub fn table_sub(&self, v: &Voxels, mg: &MeanGround, ci: u32, mx: f64, my: f64, ground_m: f64) -> Option<Table> {
        self.table_sub_by(&|cx, cy| mg.read(v, cx, cy), ci, mx, my, ground_m)
    }

    /// WIRE v3: attach the world's voxels: from now on every composition the makeup gives (`comp_at`, `comp_in`: callers without the voxels) has its
    /// pores by the sub-cell table (`table_sub`) under these voxels' mean ground, as the region's seed (`seed_water`) and `at_voxel` and `chunk` do.
    /// False where voxels were attached already (the first stays).
    pub fn attach_voxels(&self, v: std::sync::Arc<Voxels>) -> bool {
        self.mean_vox.set(v).is_ok()
    }

    /// WIRE v3: the attached voxels' mean ground of a map cell, kept once read.
    fn mean_kept(&self, v: &Voxels, cx: i32, cy: i32) -> f64 {
        if let Some(&x) = self.mean_cache.read().unwrap().get(&(cx, cy)) {
            return x;
        }
        let x = MeanGround::mean_of(v, cx, cy);
        self.mean_cache.write().unwrap().insert((cx, cy), x);
        x
    }

    /// WIRE v3: the table a composition's pores are read by: `table_sub` under `v`'s mean ground (`mg`'s cells where given; the attached voxels'
    /// kept means where `v` is them; else read); with no `v`, under the attached voxels'; with none attached, `table_in` (the 1 km table under the
    /// ground `ground_m`).
    pub fn table_for(&self, v: Option<&Voxels>, mg: Option<&MeanGround>, ci: u32, mx: f64, my: f64, ground_m: f64) -> Option<Table> {
        let att = self.mean_vox.get();
        match (v, att) {
            (Some(v), Some(a)) if std::ptr::eq(&**a, v) && mg.is_none() => self.table_sub_by(&|cx, cy| self.mean_kept(v, cx, cy), ci, mx, my, ground_m),
            (Some(v), _) => match mg {
                Some(mg) => self.table_sub_by(&|cx, cy| mg.read(v, cx, cy), ci, mx, my, ground_m),
                None => self.table_sub_by(&|cx, cy| MeanGround::mean_of(v, cx, cy), ci, mx, my, ground_m),
            },
            (None, Some(a)) => self.table_sub_by(&|cx, cy| self.mean_kept(a, cx, cy), ci, mx, my, ground_m),
            (None, None) => self.table_in(ci, mx, my, Some(ground_m)),
        }
    }

    /// `table_sub` with the map cells' mean ground given by `mean`.
    pub fn table_sub_by(&self, mean: &dyn Fn(i32, i32) -> f64, ci: u32, mx: f64, my: f64, ground_m: f64) -> Option<Table> {
        let base = self.table_in(ci, mx, my, Some(ground_m));
        let Some(m) = &self.chem.maps else { return base };
        if self.cols[ci as usize].table.is_some_and(|b| b.salt == Pores::Brine) || self.cell_depth.is_empty() {
            return base;
        }
        let (fx, fy) = (mx / voxel::CELL_M - 0.5, my / voxel::CELL_M - 0.5);
        let (ax, ay) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - ax, fy - ay);
        let (ax, ay) = (ax as i32, ay as i32);
        let (mut hw, mut ws) = (0.0, 0.0);
        for (dx, dy, w) in [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)] {
            let (cx, cy) = (ax + dx, ay + dy);
            if w <= 0.0 || cx < 0 || cy < 0 || cx >= MAP_W || cy >= MAP_H {
                continue;
            }
            let i = (cy * MAP_W + cx) as usize;
            if i >= m.z_m.len() {
                continue;
            }
            let d = if m.z_m[i] > 0 { (f64::from(m.z_m[i]) - f64::from(m.head_m[i])).max(0.0) } else { f64::from(self.cell_depth.get(i).copied().unwrap_or(f32::NAN)) };
            if !d.is_finite() {
                continue;
            }
            hw += w * (mean(cx, cy) - d);
            ws += w;
        }
        if ws <= 0.0 {
            return base;
        }
        let head = if ground_m > 0.0 { (hw / ws).max(0.0) } else { 0.0 };
        let g = ground_m.max(0.0);
        let d = (g - head).max(0.0);
        let h = (g - d).max(0.0);
        Some(Table { depth_m: d, salt_below_m: (g + self.delta * h).max(d), salt: Pores::Sea, spring: d <= 0.0 })
    }

    /// The water of the voxel at a point of the map and a height (against the sea): see `WaterAt`. WIRE v2: the table is the sub-cell one (`table_sub`).
    pub fn water_at(&self, v: &Voxels, mx: f64, my: f64, z: f64) -> WaterAt<'_> {
        let col = v.column(mx, my, true);
        self.water_in(v, mx, my, &col, z)
    }

    /// `water_at` for a height in a voxel column already read (`Voxels::column`).
    pub fn water_in(&self, v: &Voxels, mx: f64, my: f64, col: &voxel::Column, z: f64) -> WaterAt<'_> {
        self.water_in_with(v, &MeanGround::default(), mx, my, col, z)
    }

    /// `water_in` with the voxels' mean ground of the map cells kept by the caller (`MeanGround`: a region reads each cell once).
    pub fn water_in_with(&self, v: &Voxels, mg: &MeanGround, mx: f64, my: f64, col: &voxel::Column, z: f64) -> WaterAt<'_> {
        let mat = v.mat_in(col, z);
        let wet = wet_of_column(col);
        let depth = col.ground - z;
        let mut w = WaterAt { saturation: 0.0, head_m: f64::NAN, table_depth_m: f64::NAN, interface_depth_m: f64::NAN, water: Pores::Dry, perched: false, spring: false, porosity: 0.0, permeability_m2: 0.0, conductivity_m_s: 0.0, chemistry: None, comp: 0 };
        if mat == AIR {
            w.comp = self.comp_in(mat, mx, my, z, depth, wet);
            return w;
        }
        if mat == SEA || mat == FRESH {
            let p = if mat == SEA { Pores::Sea } else { Pores::Fresh };
            return WaterAt { saturation: 1.0, head_m: col.water_top, water: p, porosity: 1.0, chemistry: if mat == SEA { Some(&self.fluids.sea) } else { Some(&self.fluids.fresh) }, comp: self.comp_in(mat, mx, my, z, depth, wet), ..w };
        }
        if (mat as usize) < 16 && mat != REGOLITH && mat != SAND {
            // the deep: no pore water of the ground's
            w.comp = self.comp_in(mat, mx, my, z, depth, wet);
            return w;
        }
        let Some(ci) = self.column_of(mx, my) else {
            w.comp = self.comp_in(mat, mx, my, z, depth, wet);
            return w;
        };
        let ix = &self.cols[ci as usize];
        let table = self.table_sub(v, mg, ci, mx, my, col.ground);
        let mut pores = match wet {
            Wet::Under(SEA) => Pores::Sea,
            Wet::Under(FRESH) => Pores::Fresh,
            _ => table.map_or(Pores::Dry, |t| t.pores_at(depth)),
        };
        w.comp = self.comp_with_pores(mat, ci, mx, my, z, depth, pores);
        if let Some(t) = table {
            w.table_depth_m = t.depth_m;
            w.interface_depth_m = t.salt_below_m;
            w.head_m = col.ground - t.depth_m;
            w.spring = t.spring;
        }
        if pores == Pores::Dry && ix.aq.as_ref().is_some_and(|a| a.perched_at(depth).is_some()) {
            pores = Pores::Fresh;
            w.perched = true;
        }
        w.water = pores;
        w.saturation = if pores == Pores::Dry { 0.0 } else { 1.0 };
        w.chemistry = self.fluid_of(ci, pores);
        match &ix.aq {
            Some(a) => {
                let b = band_of(depth);
                w.porosity = a.phi(b);
                w.permeability_m2 = a.layer_at(depth).k_m2(depth);
            }
            None => {
                let c = &self.comps[w.comp as usize];
                w.porosity = c.porosity;
                // a bake with no profile: the realm's crystalline class value at 100 m (judgment: nothing else is known of the rock's permeability)
                w.permeability_m2 = 10f64.powf(Set::default().log_k_crystalline) * DepthLaw::default().f(depth.max(0.0));
            }
        }
        let g = if self.chem.ground.g_m_s2 > 0.0 { self.chem.ground.g_m_s2 } else { 9.80665 };
        w.conductivity_m_s = w.permeability_m2 * 1000.0 * g / 1.0e-3;
        w
    }

    /// The seed state of a region's ground water for the liquid simulation (`liquid::Region`, its own box and cells): per cell (x fastest, then y, then z) the
    /// share of its pores that hold water (the part of the cell under the table's height for the cell the table crosses), its porosity, the fluid's mass in
    /// it, its H2O and the H2O it holds full, the head, the permeability and conductivity, the kind of water and the column whose book it is. Cells of open
    /// air, open water and the deep are `SeedCell::NONE` here (the liquid simulation has its own for them). Read column by column on the machine's threads
    /// (each cell from the world alone: the same answer on any number of them).
    pub fn seed_water(&self, v: &Voxels, r: &crate::world::liquid::Region) -> Vec<SeedCell> {
        let [nx, ny, nz] = r.n;
        let mut out = vec![SeedCell::NONE; nx * ny * nz];
        let vol = r.h * r.h * r.h;
        let ncol = nx * ny;
        let threads = std::thread::available_parallelism().map_or(4, |n| n.get()).clamp(1, 16);
        let next = std::sync::atomic::AtomicUsize::new(0);
        let cols: Vec<std::sync::Mutex<Vec<SeedCell>>> = (0..ncol).map(|_| std::sync::Mutex::new(Vec::new())).collect();
        let mut mg = MeanGround::default();
        mg.fill(v, r.x0, r.y0, r.x0 + nx as f64 * r.h, r.y0 + ny as f64 * r.h);
        let mg = &mg;
        std::thread::scope(|sc| {
            for _ in 0..threads {
                sc.spawn(|| loop {
                    let c = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if c >= ncol {
                        break;
                    }
                    let (i, j) = (c % nx, c / nx);
                    let (mx, my) = (r.x0 + (i as f64 + 0.5) * r.h, r.y0 + (j as f64 + 0.5) * r.h);
                    let col = v.column(mx, my, true);
                    let ci = self.column_of(mx, my);
                    let mut cells = vec![SeedCell::NONE; nz];
                    for (k, cell) in cells.iter_mut().enumerate() {
                        let z = r.z0 + (k as f64 + 0.5) * r.h;
                        let mat = v.mat_in(&col, z);
                        if mat == AIR || mat == SEA || mat == FRESH || ((mat as usize) < 16 && mat != REGOLITH && mat != SAND) {
                            continue;
                        }
                        let w = self.water_in_with(v, mg, mx, my, &col, z);
                        // the cell the table crosses: the share of it under the table's height (a perched body or full pores: all of it)
                        let share = if w.saturation <= 0.0 {
                            let top = z + 0.5 * r.h;
                            let tz = col.ground - w.table_depth_m;
                            if w.table_depth_m.is_finite() && tz > z - 0.5 * r.h && tz < top && w.interface_depth_m > w.table_depth_m { ((tz - (z - 0.5 * r.h)) / r.h).clamp(0.0, 1.0) } else { 0.0 }
                        } else {
                            1.0
                        };
                        let rho = w.chemistry.map_or(1000.0, |f| f.density);
                        let kind = if share > 0.0 && w.water == Pores::Dry { Pores::Fresh } else { w.water };
                        // the H2O the pores hold full: of the water they hold, or of the column's fresh ground water where they are dry
                        let full = match (kind, ci) {
                            (Pores::Dry, Some(c)) => self.fluid_of(c, Pores::Fresh),
                            (Pores::Dry, None) => Some(&self.fluids.fresh),
                            (p, Some(c)) => self.fluid_of(c, p),
                            (_, None) => w.chemistry,
                        };
                        let (rho_full, dis_full) = full.map_or((1000.0, 0.0), |f| (f.density, f.dissolved));
                        let cap = w.porosity * rho_full * (1.0 - dis_full) * vol;
                        *cell = SeedCell {
                            saturation: share as f32,
                            porosity: w.porosity as f32,
                            water_kg: (share * w.porosity * rho * vol) as f32,
                            head_m: w.head_m as f32,
                            permeability_m2: w.permeability_m2 as f32,
                            pores: match kind {
                                Pores::Dry => 0,
                                Pores::Fresh => 1,
                                Pores::Sea => 2,
                                Pores::Brine => 3,
                            },
                            h2o_kg: share * cap,
                            cap_h2o_kg: cap,
                            conductivity_m_s: w.conductivity_m_s as f32,
                            column: ci.unwrap_or(u32::MAX),
                        };
                    }
                    *cols[c].lock().unwrap() = cells;
                });
            }
        });
        for (c, m) in cols.into_iter().enumerate() {
            let (i, j) = (c % nx, c / nx);
            for (k, cell) in m.into_inner().unwrap().into_iter().enumerate() {
                out[(k * ny + j) * nx + i] = cell;
            }
        }
        out
    }

    /// WIRE v2: the transmissivity of the fresh ground water's rock UNDER a region's floor, per column of the region (x fastest), m2/s: the
    /// conductivity of the column's own layers (`Layer::k_m2` at the world's pull, as `water_in`) summed over the depth from the region's floor (or the
    /// table, where that is deeper) down to the fresh water's bottom (the Ghyben-Herzberg interface of `table_sub`, at most `D_MAX_M`). The region's own
    /// cells carry the water over its floor; the realm's Dupuit-Forchheimer flow runs through the whole of this thickness (`chem::ground`), so a region
    /// that leaves it out passes a share of the realm's flow only. 0 where the ground is under the sea or the column has no profile.
    pub fn seed_base_t(&self, v: &Voxels, r: &crate::world::liquid::Region) -> Vec<f64> {
        let [nx, ny, _] = r.n;
        let mut mg = MeanGround::default();
        mg.fill(v, r.x0, r.y0, r.x0 + nx as f64 * r.h, r.y0 + ny as f64 * r.h);
        let g = if self.chem.ground.g_m_s2 > 0.0 { self.chem.ground.g_m_s2 } else { 9.80665 };
        let per_k = 1000.0 * g / 1.0e-3;
        (0..nx * ny)
            .map(|c| {
                let (i, j) = (c % nx, c / nx);
                let (mx, my) = (r.x0 + (i as f64 + 0.5) * r.h, r.y0 + (j as f64 + 0.5) * r.h);
                let ground = v.column(mx, my, true).ground;
                if ground <= 0.0 {
                    return 0.0;
                }
                let Some(ci) = self.column_of(mx, my) else { return 0.0 };
                let Some(aq) = self.cols[ci as usize].aq.as_ref() else { return 0.0 };
                let Some(t) = self.table_sub(v, &mg, ci, mx, my, ground) else { return 0.0 };
                let top = (ground - r.z0).max(t.depth_m).max(0.01);
                let bot = t.salt_below_m.min(D_MAX_M);
                if bot <= top {
                    return 0.0;
                }
                // judgment (numerics): 96 geometric steps, the midpoint's conductivity over each
                let n = 96;
                let q = (bot / top).powf(1.0 / n as f64);
                let mut sum = 0.0;
                let mut a = top;
                for _ in 0..n {
                    let b = a * q;
                    let mid = (a * b).sqrt();
                    sum += aq.layer_at(mid).k_m2(mid) * per_k * (b - a);
                    a = b;
                }
                sum
            })
            .collect()
    }

    /// WIRE v3: THE LAYERED ROCK UNDER A REGION'S FLOOR. `seed_base_t`'s rock (from the floor, or the table where it is deeper, down to the salt water or
    /// `D_MAX_M`) cut into slabs, each with a head of its own in the ground's solve (`liquid::ground::Slab`): its transmissivity (the integral of the
    /// layer's hydraulic conductivity over it) and its resistance to vertical flow (the integral of dz / K_v, K_v = K_h `KV_OVER_KH`, the rock's own
    /// anisotropy). The first slab is the region's cell thick, each next one twice the last (judgment, numerics: the vertical gradient under a drain or a
    /// pit is steepest near it); the twelfth runs to the bottom. The slabs' transmissivities sum to `seed_base_t`'s.
    pub fn seed_base_layers(&self, v: &Voxels, r: &crate::world::liquid::Region) -> Vec<Vec<crate::world::liquid::ground::Slab>> {
        use crate::world::liquid::ground::Slab;
        let [nx, ny, _] = r.n;
        let mut mg = MeanGround::default();
        mg.fill(v, r.x0, r.y0, r.x0 + nx as f64 * r.h, r.y0 + ny as f64 * r.h);
        let g = if self.chem.ground.g_m_s2 > 0.0 { self.chem.ground.g_m_s2 } else { 9.80665 };
        let per_k = 1000.0 * g / 1.0e-3;
        (0..nx * ny)
            .map(|c| {
                let (i, j) = (c % nx, c / nx);
                let (mx, my) = (r.x0 + (i as f64 + 0.5) * r.h, r.y0 + (j as f64 + 0.5) * r.h);
                let ground = v.column(mx, my, true).ground;
                if ground <= 0.0 {
                    return Vec::new();
                }
                let Some(ci) = self.column_of(mx, my) else { return Vec::new() };
                let Some(aq) = self.cols[ci as usize].aq.as_ref() else { return Vec::new() };
                let Some(t) = self.table_sub(v, &mg, ci, mx, my, ground) else { return Vec::new() };
                let top = (ground - r.z0).max(t.depth_m).max(0.01);
                let bot = t.salt_below_m.min(D_MAX_M);
                if bot <= top {
                    return Vec::new();
                }
                let mut out = Vec::new();
                let mut a = top;
                let mut th = r.h;
                for s in 0..12 {
                    let b = if s == 11 { bot } else { (a + th).min(bot) };
                    // judgment (numerics): 8 geometric steps a slab, the midpoint's conductivity over each (`seed_base_t`'s rule)
                    let n = 8;
                    let q = (b / a).powf(1.0 / n as f64);
                    let (mut t_sum, mut r_sum) = (0.0, 0.0);
                    let mut z = a;
                    for _ in 0..n {
                        let w = z * q;
                        let mid = (z * w).sqrt();
                        let kh = aq.layer_at(mid).k_m2(mid) * per_k;
                        t_sum += kh * (w - z);
                        let kv = kh * KV_OVER_KH;
                        r_sum += if kv > 0.0 { (w - z) / kv } else { f64::INFINITY };
                        z = w;
                    }
                    out.push(Slab { th_m: b - a, t_m2_s: t_sum, rv_s: if r_sum.is_finite() { r_sum } else { 1.0e30 } });
                    a = b;
                    th *= 2.0;
                    if a >= bot {
                        break;
                    }
                }
                out
            })
            .collect()
    }

    /// WIRE v3: THE FAR GROUND AT A REGION'S SIDES, a general-head boundary (MODFLOW's GHB: Harbaugh 2005 eq 6-4, `Q = C (h_B - h)`): for each side of
    /// each side column, the realm's sub-cell table (`table_sub`) at `far_m` beyond the side (0 m, the sea's level, where that point is sea), for
    /// `Ground::set_far`. The region's side trades with it through `C = T w / far_m` (Harbaugh's conductance `K A / L`, L the distance to the far head:
    /// that join is ours). As `far_m` grows the trade tends to the realm's own gradient over the far distance; v2's boundary was the column's own head one
    /// cell away.
    pub fn seed_far_heads(&self, v: &Voxels, r: &crate::world::liquid::Region, far_m: f64) -> Vec<crate::world::liquid::ground::Far> {
        use crate::world::liquid::ground::Far;
        let [nx, ny, _] = r.n;
        let mut mg = MeanGround::default();
        mg.fill(v, r.x0 - far_m, r.y0 - far_m, r.x0 + nx as f64 * r.h + far_m, r.y0 + ny as f64 * r.h + far_m);
        let mut out = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                let (mx, my) = (r.x0 + (i as f64 + 0.5) * r.h, r.y0 + (j as f64 + 0.5) * r.h);
                for (side, on, dx, dy) in [(0u8, i + 1 == nx, 1.0, 0.0), (1, i == 0, -1.0, 0.0), (2, j + 1 == ny, 0.0, 1.0), (3, j == 0, 0.0, -1.0)] {
                    if !on {
                        continue;
                    }
                    let (fx, fy) = (mx + dx * (0.5 * r.h + far_m), my + dy * (0.5 * r.h + far_m));
                    let ground = v.column(fx, fy, true).ground;
                    let h_m = if ground <= 0.0 {
                        0.0
                    } else {
                        let Some(ci) = self.column_of(fx, fy) else { continue };
                        let Some(t) = self.table_sub(v, &mg, ci, fx, fy, ground) else { continue };
                        ground - t.depth_m
                    };
                    out.push(Far { c, side, h_m });
                }
            }
        }
        out
    }

    /// WIRE: play takes `grams` of H2O out of column `ci`'s ground water (negative: gives it back), booked against the bake's book (`GroundDraw`).
    pub fn draw_ground(&self, ci: u32, grams: i64) {
        if let Some(x) = self.drawn.g.get(ci as usize) {
            x.fetch_add(grams, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// Grams of H2O play has taken out of a column's ground water so far.
    pub fn ground_drawn_g(&self, ci: u32) -> i64 {
        self.drawn.g.get(ci as usize).map_or(0, |x| x.load(std::sync::atomic::Ordering::Relaxed))
    }

    /// The exchange ledger itself (every column's draw).
    pub fn ground_draw(&self) -> &GroundDraw {
        &self.drawn
    }

    /// The ground water a column holds now, kg of H2O: the bake's book (`column_water_kg`) less what play has drawn from it.
    pub fn column_water_now_kg(&self, ci: u32) -> Option<f64> {
        self.column_water_kg(ci).map(|b| b - self.ground_drawn_g(ci) as f64 / 1000.0)
    }

    /// The exchange ledger as bytes (a save: the column count, then each column's grams, little-endian).
    pub fn ground_draw_bytes(&self) -> Vec<u8> {
        let g = self.drawn.grams();
        let mut o = Vec::with_capacity(8 + 8 * g.len());
        o.extend_from_slice(&(g.len() as u64).to_le_bytes());
        for x in g {
            o.extend_from_slice(&x.to_le_bytes());
        }
        o
    }

    /// Read back `ground_draw_bytes` (a save of the same bake: the column count must match), replacing the ledger.
    pub fn load_ground_draw(&self, b: &[u8]) -> Result<(), &'static str> {
        if b.len() < 8 {
            return Err("ground draw: short");
        }
        let n = u64::from_le_bytes(b[..8].try_into().unwrap()) as usize;
        if n != self.drawn.g.len() || b.len() != 8 + 8 * n {
            return Err("ground draw: not this bake's columns");
        }
        for (i, x) in self.drawn.g.iter().enumerate() {
            x.store(i64::from_le_bytes(b[8 + 8 * i..16 + 8 * i].try_into().unwrap()), std::sync::atomic::Ordering::Relaxed);
        }
        Ok(())
    }

    /// The springs and seeps of the realm's map (`Chem::maps`): every land cell where the table stands at the ground and the solver gives water to the surface,
    /// the biggest first (`Spring::fed_from_upslope` picks out the springs from the seeps).
    pub fn springs(&self) -> Vec<Spring> {
        let Some(m) = &self.chem.maps else { return Vec::new() };
        let mut v: Vec<Spring> = (0..m.cells())
            .filter(|&i| m.z_m[i] > 0 && m.spring[i] && m.spring_m3_yr[i] > 0.0)
            .map(|i| {
                let (cx, cy) = ((i as i32) % MAP_W, (i as i32) / MAP_W);
                let q = f64::from(m.spring_m3_yr[i]);
                Spring {
                    cell: (cx, cy),
                    x_m: (f64::from(cx) + 0.5) * voxel::CELL_M,
                    y_m: (f64::from(cy) + 0.5) * voxel::CELL_M,
                    ground_m: f64::from(m.z_m[i]),
                    head_m: f64::from(m.head_m[i]),
                    discharge_m3_yr: q,
                    discharge_l_s: q / (365.25 * 86400.0) * 1000.0,
                    local_recharge_m3_yr: f64::from(m.recharge_m_yr[i]) * voxel::CELL_M * voxel::CELL_M,
                    lateral_m3_yr: q - f64::from(m.recharge_m_yr[i]) * voxel::CELL_M * voxel::CELL_M,
                    saturated_share: f64::from(m.saturated[i]),
                    class: spring_class(q / (365.25 * 86400.0)),
                    column: self.column_of((f64::from(cx) + 0.5) * voxel::CELL_M, (f64::from(cy) + 0.5) * voxel::CELL_M),
                }
            })
            .collect();
        v.sort_by(|a, b| b.discharge_m3_yr.total_cmp(&a.discharge_m3_yr));
        v
    }

    /// The steady yield of a well of radius `r_w_m` and depth `depth_m` under the ground at a point (`well_yield`): the table there, the realm's permeability by
    /// layer, the recharge of the map's cell. `None` where the bake holds no ground-water profile.
    pub fn well_at(&self, mx: f64, my: f64, depth_m: f64, r_w_m: f64) -> Option<WellYield> {
        let ci = self.column_of(mx, my)?;
        let aq = self.cols[ci as usize].aq.as_ref()?;
        let t = self.table_in(ci, mx, my, None)?;
        let (cx, cy) = ((mx / voxel::CELL_M).floor() as i32, (my / voxel::CELL_M).floor() as i32);
        let n = match &self.chem.maps {
            Some(m) if cx >= 0 && cy >= 0 && cx < MAP_W && cy < MAP_H => f64::from(m.recharge_m_yr[(cy * MAP_W + cx) as usize]),
            _ => self.chem.cols.get(ci as usize).and_then(|c| c.water).map_or(0.0, |w| w.recharge_m_yr),
        };
        Some(well_yield(aq, t.depth_m, depth_m, r_w_m, n, self.chem.ground.g_m_s2))
    }
}
