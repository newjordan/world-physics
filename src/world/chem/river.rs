//! Rivers carve canyons: bedrock incision by flowing water on the realm's drainage network.
//! (HANDOFF-FIRST-PRINCIPLES.md, RIVERS DESIGN, 11-27; sources `source notes: rivers.md`, section numbers there.)
//!
//! The realm's land lowers each column by one mean rate (the relief law, `denude.rs`): no river cuts its bed. This module is the
//! river: the detachment-limited stream-power law E = K A^m S^n (Howard et al. 1994 Eq. 11; Whipple & Tucker 1999 Eq. 1) on the
//! realm's 1 km D8 network, solved implicitly (Braun & Willett 2013) from a bed that is carried from epoch to epoch as a depth below
//! the ground. A base-level fall (an uplift step the realm's ground makes between epochs, a sea-level change) is a knickpoint that
//! travels up the river at K A^m (n = 1: Whittaker & Boulton 2012 Eq. 2; Rosenbloom & Anderson 1994 Eq. 7); behind it the bed is lower
//! and the canyon is the bed's depth below the highest ground of the relief window (the interfluve).
//!
//! The module is pure arrays: no `Realm` in it (`river_realm.rs` is the realm's hook, behind `Settings::river.on`). It does not move
//! a mole. What the realm does with its results: the rock the bed's slot takes beyond the column's own strip is added to the column's strip
//! (`Realm::iso_path_cut`), so the incised rock leaves through the realm's existing stack cut, weathering and debris routing, which
//! are exact; and the bed's depth is added to the relief window the relief law reads (`river.relief_feedback`).
//! In `Topo::Map` (the geology's map for every epoch, relief and base fraction made at the seed) the beds are cut and the slots taken,
//! but the depth cannot reach the relief law: `relief_feedback` has nothing to act on.
//!
//! THE FRAME IS THE SEA'S, AND THE ROCK RISES THROUGH THE EPOCH. A column's strip over the epoch is the ROCK it loses, with isostasy feeding it all the way: with `rebound` = rho_c / rho_m
//! the rock of the column rises by `rebound x strip` while its ground comes down by `(1 - rebound) x strip` only (`relief_path_steps`: erosion at E lowers the surface by (1 - rebound) E).
//! The map's heights, the sea at 0 and the bed are all in the sea's frame, so a river on such a column is cut by the law while the rock under it rises at `U = rebound x strip / epoch`
//! (`incise_layered`'s `uplift`): the law it solves is `dz/dt = U - K A^m S^n`, and a bed under a steady rise comes to the slope where it cuts as fast as its rock rises,
//! `S = (U / (K A^m))^(1/n)` (Harkins et al. 2007 Eq. 2, Stock et al. 2005 Eq. 1: rivers.md 6.2, 9.2), holding its profile while the rebound comes up under it. The bed's depth below the ground
//! is then kept in the sea's frame as well: the bed is `z0 - z1` lower against the sea at the end (the solver's own answer, the rise already in it) and the ground at the cell is `(1 - rebound)` of
//! its rock's lowering lower (`deepen`). Rates that are read against the column's denudation (the row's `e_riv`, `faster_cells`) are in the ROCK's frame, the river's cut `z0 - z1 + rebound x strip`
//! against the column's `strip`; the slot's rock is the river's cut beyond the column's own strip, the same number in either frame.
//!
//! K is the rock's, bed by bed: a river cell is cut through the stack of the column that gives its rock, from the depth its bed stands at below its ground
//! down, and each part of the cut uses the K of the class of the bed it is in (`Strata`, `strata_of`, `incise_layered`, whose comment derives why the beds
//! are walked inside the solver and no mean K is made). The depth a cell keeps below its ground is the map cell's own: it falls by the lowering of the ground at the
//! cell, which is `(1 - rebound)` of the columns' lowerings (the rock's, strip and slots) laid over the map as the map's own ground is (bilinear between the columns' centres, `DatumGrid`),
//! whoever gives the cell's rock (`river_realm.rs`).
//!
//! CONSTANTS. Every one cites a read source (`rivers.md`) or is a `judgment:`. The incision law's K by lithology is Stock & Montgomery
//! 1999's Table 2 (m = 0.4, n = 1, A in m2, E in m/yr: K in m^0.2/yr; the paper read in full, `stock-montgomery-1999.md`) and, for lava,
//! Seidl, Dietrich & Kirchner 1994's fit on Kauai's channels (`basalt-rivers.md`).

use libm::{floor, pow};

/// A cell with no downstream cell (a sea cell, or a land cell on the map's edge).
pub const NO_CELL: u32 = u32::MAX;

/// What a river's bed is cut in: the erodibility classes of Stock & Montgomery 1999 (granite and metamorphic, volcaniclastic,
/// mudstone) with the realm's lava (Seidl et al. 1994), carbonate (Whittaker & Boulton 2012) and evaporite (a judgment): `Set::default`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Lith {
    Crystalline = 0,
    Lava = 1,
    Volcaniclastic = 2,
    Carbonate = 3,
    Clastic = 4,
    Salt = 5,
}

pub const LITHS: [Lith; 6] = [Lith::Crystalline, Lith::Lava, Lith::Volcaniclastic, Lith::Carbonate, Lith::Clastic, Lith::Salt];

impl Lith {
    pub fn label(self) -> &'static str {
        match self {
            Lith::Crystalline => "crystalline",
            Lith::Lava => "lava",
            Lith::Volcaniclastic => "volcaniclastic",
            Lith::Carbonate => "carbonate",
            Lith::Clastic => "clastic",
            Lith::Salt => "evaporite",
        }
    }
}

/// The settings of the rivers.
#[derive(Clone, Debug)]
pub struct Set {
    /// Whether the rivers cut at all. Off: the realm of before the rivers, bit for bit.
    // judgment: ON (the lead's decision of 11-29, HANDOFF-FIRST-PRINCIPLES.md "THE RIVERS AS A DEFAULT"). The rivers were the one piece of the water still off. With
    // them on the caches' audit is clean and the play costs the same; a past epoch can be recomputed (`river_extra_kept`, `river_d_kept`); a bed's depth is its cell's
    // and no longer vanishes with a change of owner; and a river cuts with the K of the rock it is in.
    pub on: bool,
    /// Whether the bed's depth is added to the relief window the relief law reads (`Realm::finish_ground`): the map cannot resolve a
    /// gorge narrower than its columns' spacing, so its relief is the ground's and the rivers' depth below it.
    // judgment: on (it is the canyon's only large effect on the land's lowering; `river_realm.rs`).
    pub relief_feedback: bool,
    /// THE COUPLING IN THE EPOCH (with `relief_feedback`): whether the relief the epoch's columns erode by is read with the depth the beds END the epoch with, solved
    /// within the epoch, in place of the depth they started it with. Read at the start, the coupling is explicit over 20 Myr: a canyon read deep makes its window's
    /// columns strip fast, the strip takes the depth, the next epoch reads it shallow and strips slowly, and the depth comes back (seed 22, N = 32, column 16 from epoch 12:
    /// the deepest depth in its window 690, 197, 628, 227, 592 m, its strip 3,334, 1,531, 3,097, 1,654 m against 730 to 780 m without the feedback; HANDOFF-FIRST-PRINCIPLES.md
    /// "THE CANYON'S RELIEF RINGS"). A knickpoint runs 1 to 2 km/Myr and a hillslope answers in about 1 Myr, so the canyon and its rim come to their balance well
    /// inside an epoch: the end's depth is the one the epoch spends most of its time near (the backward step, which damps a cycle the forward step keeps).
    /// judgment: the scheme (backward, solved by the damped fixed point below); no law or constant of the physics is changed by it.
    // judgment: ON (the lead's decision of 11-29, HANDOFF-FIRST-PRINCIPLES.md "THE CANYON'S RELIEF RINGS"): the lagged coupling's two-epoch cycle is a property of the
    // step, not of the land; the backward step takes the strip's ring back to the play's without the feedback (N = 32: 0.078 against 0.275 lagged and 0.071 off).
    pub relief_implicit: bool,
    /// The fixed point of the implicit coupling: the depths the relief is read with move to the depths the epoch ends with (the whole way at the first move,
    /// `relief_damping` of the way after), until the relief every column reads from the end's depths is within `relief_tol_m` of the relief the solve was made with,
    /// or `relief_iter_max` solves were made (the last is kept; the row prints the solves and every solve's residual). The window reads whole metres (its heights are
    /// whole and its lowest point is rounded), so where a column's relief answers its read about one for one the end's and the read's can stand a metre either side of
    /// a step: 2 m is the window's own resolution each way (seed 22, N = 8: epochs that held at 2 m for 17 solves with 1 to 4 columns flipping).
    // judgment: 0.5, 2 m and 24 (at N = 8 the start pass, made again when the relief holds, can move it again: the rivers read its stream runoff).
    pub relief_damping: f32,
    pub relief_tol_m: f32,
    pub relief_iter_max: usize,
    /// The exponents of E = K A^m S^n, A in m2 and S in m/m: Stock & Montgomery 1999 (rivers.md 1): "K A^0.3-0.5 S^1 for Australian
    /// rivers with stable base levels", K for m = 0.4 in m^0.2/yr. n = 1: a base-level fall is a kinematic wave of celerity K A^m
    /// (Whittaker & Boulton 2012 Eq. 2). The field's steady n is nearer 2 (Lague 2014 p. 41): printed, not used.
    pub m: f64,
    pub n: f64,
    /// K by `Lith`, m^0.2/yr, at the relief law's reference runoff (`denude::Settings::runoff_ref_m_yr`).
    /// Stock & Montgomery 1999 TABLE 2, K at m = 0.4 and n = 1, the geometric mean of each class's site means: crystalline 1.5e-6 (granitoids
    /// and metasediments, four Australian rivers over 20 Myr: 4.4e-7, 1.1e-6, 2.3e-6, 4.3e-6), volcaniclastic 1.1e-4 (three Californian creeks
    /// over 0.9 Myr: 8.2e-5, 4.8e-5, 3.0e-4), clastic 1.8e-3 (mudstones and volcaniclastics, two Japanese rivers over 5 kyr: 7.0e-3, 4.7e-4).
    /// Until 11-29 these were the middles of the abstract's decade ranges (3e-7, 3e-5, 1e-3), which lie under every site of the table for the
    /// first two. The table's K falls as the span it was measured over grows, so rock and span are not separated in it; the paper does not say.
    /// Lava 1e-6: Seidl, Dietrich & Kirchner 1994 Fig. 3, erosion rate = 6.10e-6 + 6.51e-11 A S m/yr (A in m2) on sixteen channels of west
    /// Kauai cut in 5.1 Myr basalt flows; at 10 km2 and their slope of 0.1 that is 7.1e-5 m/yr, and K = 7.1e-5 / (1e7^0.4 x 0.1) = 1.1e-6.
    /// Carbonate 3e-6: Whittaker & Boulton 2012 Table 1's limestone Psi_A 1e-7 to 2e-6 /yr (m = 0.5) at 100 km2 moved to m = 0.4 (x 6.3:
    /// 6e-7 to 1.3e-5, geometric mean 3e-6).
    // judgment: the lava's fit is on basins of 10 km2 and less under 0.5 to 1.0 m/yr of rain (no runoff is given), and it is used for the
    // realm's larger rivers at the reference runoff; evaporite 1e-2, the top of the mudstone sites' range (Iwaki's reaches 1.1e-2; a salt is
    // weaker still and soluble).
    pub k: [f64; 6],
    /// A cell is a channel where its catchment is at least this, km2.
    // judgment: 25 km2, the realm's `river_km2` (the old geology's). Flint's law holds downstream of a critical area "between 0.1 and 5 km2"
    // (Whipple 2013 p. 560, rivers.md 6a/8.2), but the map's ground is the columns' elevations interpolated (planar patches `grid_n` km
    // across, D8 lines run long and parallel over them), so under a few cells' catchment the surface is not a valley and the relief
    // law, not a river, lowers it. At 4 km2 almost every land cell of an N = 32 map was a channel (27,000 of 31,000).
    pub channel_km2: u32,
    /// Implicit steps of the epoch's incision (the scheme is stable at any; the front's smearing is about a cell per step at the
    /// celerity). judgment: 100 (200 kyr).
    pub steps: usize,
    /// Channel width W = width_k Q^width_exp, Q in m3/s: Attal et al. 2008 Table 1 k_w = 4.6 m^-1/2 s^1/2 and Eq. 1's exponent 1/2
    /// (Lave & Avouac 2001 p. 26,576; Whittaker 2007 b ~ 0.5: rivers.md 4.4, 5, 4.1).
    pub width_k: f64,
    pub width_exp: f64,
    /// The angle of a valley's sides, degrees: the hillslope law's limiting angle, Montgomery 2001 (Olympic Mountains' mean slopes 28-32
    /// deg, "bedrock threshold hillslopes"), Larsen & Montgomery 2012 (landslide erosion climbs past 30 deg). Roering et al. 1999's
    /// critical gradient 1.25 (51 deg) is the diffusion law's own limit. Used for a canyon's top width.
    // judgment: 30.
    pub side_deg: f64,
    /// A canyon is a chain of channel cells at least this deep below the rim, m, and how many of an epoch's the row keeps.
    // judgment: 100 m and 8. A canyon is made by the rivers: its cells have cut the bed at least `canyon_min_m` below the ground (the part
    // of the depth the map's columns cannot hold) in a river of at least `canyon_km2` of catchment (the realm's `river_km2`, 25).
    pub canyon_min_m: f32,
    pub canyon_km2: u32,
    pub canyons_kept: usize,
}

impl Default for Set {
    fn default() -> Set {
        Set {
            on: true,
            relief_feedback: true,
            relief_implicit: true,
            relief_damping: 0.5,
            relief_tol_m: 2.0,
            relief_iter_max: 24,
            m: 0.4,
            n: 1.0,
            k: [1.5e-6, 1.0e-6, 1.1e-4, 3.0e-6, 1.8e-3, 1.0e-2],
            channel_km2: 25,
            steps: 100,
            width_k: 4.6,
            width_exp: 0.5,
            side_deg: 30.0,
            canyon_min_m: 100.0,
            canyon_km2: 25,
            canyons_kept: 8,
        }
    }
}

impl Set {
    /// K of a class at a runoff, given the relief law's runoff factor for it (`denude::runoff_factor`).
    pub fn k_of(&self, l: Lith, runoff_factor: f64) -> f64 {
        self.k[l as usize] * runoff_factor
    }

    /// The channel's width at a discharge, m.
    pub fn width_m(&self, q_m3_s: f64) -> f64 {
        self.width_k * pow(q_m3_s.max(0.0), self.width_exp)
    }

    /// The top width of a canyon `depth_m` deep over a bed `bed_w_m` wide: its sides at `side_deg`.
    pub fn top_width_m(&self, bed_w_m: f64, depth_m: f64) -> f64 {
        bed_w_m + 2.0 * depth_m / libm::tan(self.side_deg.to_radians())
    }
}

/// The map the network lives on: `w` x `h` cells of 1 km, row by row.
pub struct Net<'a> {
    pub w: usize,
    pub h: usize,
    /// Metres above the sea; at or under 0 is sea.
    pub height: &'a [i16],
    /// The cell each land cell flows to (`NO_CELL`: none).
    pub down: &'a [u32],
    /// Upstream area, km2 (the cell's own included).
    pub area_km2: &'a [u32],
    /// Cells the profile does not touch (the sea, a closed basin's catchment).
    pub skip: &'a [bool],
}

/// The length of the step from cell `i` to cell `d` of a map `w` wide, m (a cell is 1 km, a diagonal a root of two longer).
pub fn step_m(i: usize, d: usize, w: usize) -> f64 {
    let (dx, dy) = ((i % w) as i64 - (d % w) as i64, (i / w) as i64 - (d / w) as i64);
    if dx != 0 && dy != 0 { 1000.0 * std::f64::consts::SQRT_2 } else { 1000.0 }
}

impl Net<'_> {
    fn land(&self, i: usize) -> bool {
        self.height[i] > 0 && !self.skip[i]
    }

    /// The land cells with the cells they drain to before them (outlets first): Kahn's order on the D8 tree.
    pub fn downstream_order(&self) -> Vec<u32> {
        let n = self.height.len();
        let mut indeg = vec![0u32; n];
        for i in 0..n {
            if self.land(i) {
                let d = self.down[i];
                if d != NO_CELL && self.land(d as usize) {
                    indeg[d as usize] += 1;
                }
            }
        }
        let mut up: Vec<u32> = (0..n as u32).filter(|&i| self.land(i as usize) && indeg[i as usize] == 0).collect();
        let mut k = 0;
        while k < up.len() {
            let i = up[k] as usize;
            k += 1;
            let d = self.down[i];
            if d != NO_CELL && self.land(d as usize) {
                indeg[d as usize] -= 1;
                if indeg[d as usize] == 0 {
                    up.push(d);
                }
            }
        }
        up.reverse();
        up
    }
}

/// The filled ground: each cell's height or that of the cell it drains to, whichever is higher (a hollow the drainage filled stands
/// at its lip, so the ground never rises downstream), m. `order` is `Net::downstream_order`.
pub fn filled(net: &Net, order: &[u32]) -> Vec<f64> {
    let mut level = vec![0.0f64; net.height.len()];
    for &iu in order {
        let i = iu as usize;
        let own = f64::from(net.height[i]);
        let d = net.down[i];
        level[i] = if d != NO_CELL && net.land(d as usize) { own.max(level[d as usize]) } else { own };
    }
    level
}

/// The bed at the epoch's start: the filled ground less the canyon the rivers carried in (`depth`, m below the ground), never above the
/// bed downstream of it and never under the sea (the base level of a river that reaches the sea is 0), m.
pub fn start_bed(net: &Net, order: &[u32], level: &[f64], depth: &[f32]) -> Vec<f64> {
    let mut z = vec![0.0f64; net.height.len()];
    for &iu in order {
        let i = iu as usize;
        let d = net.down[i];
        let below = if d != NO_CELL && net.land(d as usize) { z[d as usize] } else { 0.0 };
        let below = if d == NO_CELL { f64::NEG_INFINITY } else { below };
        z[i] = (level[i] - f64::from(depth[i])).max(below).min(level[i]);
    }
    z
}

/// The unknown `y >= 0` of `y + f y^n = y0` (the height of a cell's bed over the bed it drains to, after an implicit step of the
/// stream-power law, Braun & Willett 2013: y1 = y0 - f y1^n): the left side rises with y, so the root is bracketed by `[0, y0]`.
pub fn implicit_height(y0: f64, f: f64, n: f64) -> f64 {
    if !(y0 > 0.0) || !(f > 0.0) {
        return y0.max(0.0);
    }
    if n == 1.0 {
        return y0 / (1.0 + f);
    }
    let g = |y: f64| y + f * pow(y, n) - y0;
    let (mut lo, mut hi) = (0.0f64, y0);
    let mut y = y0;
    for _ in 0..80 {
        let gy = g(y);
        if gy.abs() <= 1.0e-12 * y0 {
            break;
        }
        if gy > 0.0 {
            hi = y;
        } else {
            lo = y;
        }
        let dg = 1.0 + f * n * pow(y.max(1.0e-300), n - 1.0);
        let next = y - gy / dg;
        y = if next > lo && next < hi { next } else { 0.5 * (lo + hi) };
    }
    y
}

/// The per-cell constant of the law: `K A^m / L^n` over the step to the cell downstream (`k`: K in m^(1-2m)/yr at the epoch's runoff), s.t.
/// the incision of a cell is `ka (z - z_down)^n` m/yr for a bed `z - z_down` high over the next. 0 for a cell that is not a channel (area under `channel_km2`).
pub fn incision_coefficients(net: &Net, order: &[u32], k: &[f32], m: f64, n: f64, channel_km2: u32) -> Vec<f64> {
    let mut ka = vec![0.0f64; net.height.len()];
    for &iu in order {
        let i = iu as usize;
        ka[i] = coefficient(net, i, k[i], m, n, channel_km2);
    }
    ka
}

/// The constant of the law of one cell, `K A^m / L^n` (`incision_coefficients`' own expression, for a K that is not the cell's alone): 0 for a cell that is not a channel
/// (nothing downstream, or under `channel_km2` of catchment).
pub fn coefficient(net: &Net, i: usize, k: f32, m: f64, n: f64, channel_km2: u32) -> f64 {
    let d = net.down[i];
    if d == NO_CELL || net.area_km2[i] < channel_km2 {
        return 0.0;
    }
    let a_m2 = f64::from(net.area_km2[i]) * 1.0e6;
    f64::from(k) * pow(a_m2, m) / pow(step_m(i, d as usize, net.w), n)
}

/// Lower the bed `z` (m, from `start_bed`) for `years` in `steps` implicit steps of `E = K A^m S^n` along the network, outlets first (so
/// each cell's step sees the bed it drains to already lowered; the sea is 0 and a cell with nothing downstream is the fixed edge). The
/// scheme is unconditionally stable and first order in time; it is upwind, so a base-level fall travels up the river at `K A^m` for n = 1
/// (the knickpoint celerity, Whipple & Tucker 2002) with a smearing of about a cell over a step. Returns nothing: `z` is the bed after.
pub fn incise(net: &Net, order: &[u32], ka: &[f64], n: f64, years: f64, steps: usize, z: &mut [f64]) {
    let steps = steps.max(1);
    let dt = years / steps as f64;
    for _ in 0..steps {
        for &iu in order {
            let i = iu as usize;
            if !(ka[i] > 0.0) {
                continue;
            }
            let d = net.down[i] as usize;
            let zd = if net.land(d) { z[d] } else { 0.0 };
            let y0 = z[i] - zd;
            if !(y0 > 0.0) {
                continue;
            }
            z[i] = zd + implicit_height(y0, dt * ka[i], n);
        }
    }
}

/// One rock of a cell's cut (`Strata`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stratum {
    /// The elevation of the rock's floor, m above the sea (the last rock of a cell has none: negative infinity, the bed never leaves it).
    pub floor_m: f64,
    /// The constant of the law in this rock, `K A^m / L^n` of the cell (`coefficient` with this rock's K), per year.
    pub ka: f64,
    pub lith: Lith,
}

/// THE ROCKS OF THE CUT: for every channel cell the rocks its bed meets going down from where it stands at the epoch's start, the rock the bed is in first,
/// each with its floor and its constant of the law (`incise_layered`). A cell that is not a channel has none.
#[derive(Clone, Debug, Default)]
pub struct Strata {
    /// Per cell: the range of its rocks in `rock`.
    pub span: Vec<(u32, u32)>,
    pub rock: Vec<Stratum>,
}

impl Strata {
    pub fn new(n_cells: usize) -> Strata {
        Strata { span: vec![(0, 0); n_cells], rock: Vec::new() }
    }

    /// Give cell `i` its rocks, top down (the cell has none yet).
    pub fn set(&mut self, i: usize, rocks: &[Stratum]) {
        let start = self.rock.len() as u32;
        self.rock.extend_from_slice(rocks);
        self.span[i] = (start, self.rock.len() as u32);
    }

    /// The rocks of cell `i`, top down.
    pub fn of(&self, i: usize) -> &[Stratum] {
        let (a, b) = self.span[i];
        &self.rock[a as usize..b as usize]
    }
}

/// The rocks a bed meets going down from `z0_m` (its elevation at the epoch's start) in a stack whose runs of one class end at `column` (the depth of the bottom of each run
/// below the top of the stack, m, top first; the last has no bottom: infinity), under a ground at `ground_m`: the rocks whose floor is under the bed, and the last
/// rock whatever its floor. `ka` gives the constant of the law of the cell in a class.
pub fn strata_of(column: &[(f64, Lith)], ground_m: f64, z0_m: f64, ka: impl Fn(Lith) -> f64) -> Vec<Stratum> {
    let mut out = Vec::with_capacity(column.len());
    for (j, &(bottom, lith)) in column.iter().enumerate() {
        let last = j + 1 == column.len();
        let floor_m = if last { f64::NEG_INFINITY } else { ground_m - bottom };
        if last || floor_m < z0_m {
            out.push(Stratum { floor_m, ka: ka(lith), lith });
        }
    }
    out
}

/// `incise` through the rocks of the cut (`Strata`): the same implicit upwind steps, the constant of the law the one of the rock the bed is in, while the rock under the bed rises
/// at `uplift` (one rate per cell, m/yr).
///
/// WHY THE BEDS ARE WALKED INSIDE THE SOLVER. K is the rock's, and a river that cuts a kilometre passes through every bed of the stack it is cut in. In one cell the step is
/// `y1 + dt ka y1^n = y0` (y the bed's height over the bed it drains to, `ka = K A^m / L^n`). For n = 1 the continuous law is `dy/dt = -ka y`, so the time the bed takes to
/// fall from `y_in` to `y_out` inside a rock of one `ka` is `ln(y_in / y_out) / ka`, and the solver's own sub-step across a rock takes `(y_in / y_out - 1) / ka` (for any n:
/// `(y_in - y_out) / (ka y_out^n)`). Both measure the ratio of the heights y, not the thickness h cut. The thickness-weighted harmonic mean of K, `H / sum(h_j / K_j)`, is the
/// exact one only for a cut at a constant slope (`E = K A^m S` with S fixed takes `h_j / (K_j A^m S)` in each bed), and the slope of this law falls with the cut (S = y / L). A
/// single K per cell, a mean over the beds the cut passes, would also need the cut before the solve, and the cut depends on K. So no mean is made: each step is split at the floor
/// of every rock the bed crosses. The time the step spends above a floor is the time the implicit step takes to bring the bed down to it, `(y - y_floor) / (ka y_floor^n)`; if
/// that is longer than the time the step has left, the step ends in the rock; else the bed is on the floor, the rest of the step is spent in the rock below with its own `ka`, and so
/// on. The time in each rock is the time the law itself gives for it. A step that stays in the first rock is the step of `incise` to the last bit, so a cell of one rock, or
/// one whose cut never leaves its first rock, is cut as before. The last rock of a cell has no floor. A step that crosses a floor is two implicit pieces in a row, which cut
/// by the factor `(1 + x1)(1 + x2) / (1 + x1 + x2)` more than one piece of the same time would (`x = ka` times the time of each piece; for n = 1): about `x1 x2`, second order in
/// the step like the scheme's own error, and the test that follows the law's own solution through a floor at 20,000 steps shows the layered cut converge to it.
///
/// THE ROCK RISES. The heights are the sea's (the sea stays 0, a cell with nothing downstream is the fixed edge), and under a column that is stripped with isostasy feeding it the rock rises
/// (`Realm::river_epoch`: `uplift = rebound x strip / epoch`, the rock's rise at the cell, m/yr; a cell with 0 is cut exactly as `incise` cuts it, to the last bit, and an empty field is all 0).
/// In every step, before the cell's cut, the bed has risen with its rock by `uplift x dt` and so have the floors of the cell's rocks: `Stratum::floor_m` is the floor's height at the epoch's
/// start, and at the time `tau` into the epoch it stands `uplift x tau` higher. The step is then the implicit one of the law `dz/dt = U - ka y^n` (backward Euler: `z1 = z0 + U dt - dt ka y1^n`,
/// `y0` = the bed risen over the bed it drains to, which has already been raised and cut in this step), so its steady state is the continuous one exactly, whatever the step: a bed under
/// a steady rise comes to the height over the next where it cuts as fast as its rock rises, `ka y^n = U`, which is the slope `S = (U / (K A^m))^(1/n)`; and the bed that holds its profile is
/// a bed that is cut through the rock as fast as the rock comes up, which is why the floors must rise with it: a floor is passed when the bed stands under it, and in the rock's frame (the
/// bed's height less `U tau`, the floors fixed) that happens only by the river's cut. The one approximation of the floors' own rise inside a step: they are taken at the height they stand at
/// at the step's END, the same instant the lifted bed stands at, so in the rock's frame every comparison of the bed against a floor, and every time the step spends above a floor, is exact for
/// that step; the rise of a floor within one step (`uplift x dt`) is the first order of the scheme, like the cut. A bed that the bed it drains to has risen above in the step (the two
/// rocks rise at different rates and the height over the next was less than the difference over the step: a pit) is not cut, as a bed with no height over the next never was, and stands at
/// the bed it drains to, the lip of its hollow (`filled` does the same to the ground): the bed never rises downstream, as the realm keeps it (`Realm::river_bed`). The sea's 0 and a fixed edge
/// are not risen above by anything. (For a cell that rises and has a bed to drain to under it, which is every cell of a valid start bed with no rise, this is the old arithmetic exactly.)
pub fn incise_layered(net: &Net, order: &[u32], strata: &Strata, uplift: &[f64], n: f64, years: f64, steps: usize, z: &mut [f64]) {
    incise_core(net, order, strata, uplift, None, n, years, steps, z)
}

/// `incise_layered` UNDER ITS GROUND: the bed is never left standing over the ground beside it.
///
/// The ground at a cell comes down through the epoch too: of the rock a column strips, `rebound` comes back up under it and the ground falls by the rest, so against the sea the
/// ground at the cell stands at `level - fall_per_rise x uplift x tau` at the time `tau` (`level`: the filled ground the bed started under, `filled`; `fall_per_rise` =
/// `(1 - rebound) / rebound`, the ground's fall for each metre its rock rises: `Realm::river_epoch`). The column's strip is the lowering of ALL its surface, its valley floors with it.
/// So where the river's own law cuts slower than the land beside it is lowered, the bed is not left behind above that land: it comes down with it, lowered by what lowers the ground.
/// Without this a weak river under a fast-stripped column was carried up by its rock's rise while its ground fell (N = 8, seed 22: a bed 32 m over the sea at a shore whose ground stood
/// at 5 m), and every bed above it was cut against a base level that was not there. In each step, after the cell's cut, a bed over its ground at the step's end is set on it; but
/// never under the bed it drains to (a hollow stands at its lip, as before). A cell that does not rise has a ground that does not fall, and a valid start bed is under it already:
/// with no rise this is `incise_layered` to the last bit.
pub fn incise_under_ground(net: &Net, order: &[u32], strata: &Strata, uplift: &[f64], level: &[f64], fall_per_rise: f64, n: f64, years: f64, steps: usize, z: &mut [f64]) {
    incise_core(net, order, strata, uplift, Some((level, fall_per_rise)), n, years, steps, z)
}

/// The solver of `incise_layered` and `incise_under_ground` (`ceiling`: the ground over the beds at the start and its fall for each metre of rise; `None`: no ground is held over them).
fn incise_core(net: &Net, order: &[u32], strata: &Strata, uplift: &[f64], ceiling: Option<(&[f64], f64)>, n: f64, years: f64, steps: usize, z: &mut [f64]) {
    let steps = steps.max(1);
    let dt = years / steps as f64;
    // the rock each bed is in: it only goes down (in the rock's frame, where the floors stand still and only the river's cut moves the bed)
    let mut at: Vec<u32> = strata.span.iter().map(|s| s.0).collect();
    for k in 0..steps {
        // the time into the epoch at the end of this step: the instant the lifted bed and the floors are both taken at
        let tau = (k + 1) as f64 * dt;
        for &iu in order {
            let i = iu as usize;
            let (first, end) = strata.span[i];
            if first == end {
                continue;
            }
            let d = net.down[i] as usize;
            let zd = if net.land(d) { z[d] } else { 0.0 };
            // the bed has risen with its rock; a cell that does not rise is not touched by the arithmetic (to the last bit, as before the rise)
            let u = uplift.get(i).copied().unwrap_or(0.0);
            let (mut zc, rise) = if u != 0.0 { (z[i] + u * dt, u * tau) } else { (z[i], 0.0) };
            let at_rise = |f: f64| if rise != 0.0 { f + rise } else { f };
            let mut y = zc - zd;
            // the ground over the bed at the step's end (`incise_under_ground`); with no rise it has not moved
            let ground = match ceiling {
                Some((level, fall_per_rise)) if u != 0.0 => level[i] - fall_per_rise * rise,
                _ => f64::INFINITY,
            };
            if !(y > 0.0) {
                // no height over the bed it drains to: not cut. If the bed it drains to has risen over it (the two rocks rise at different rates) the hollow stands at its lip, as the filled ground does
                let stand = if zc < zd { zd } else { zc };
                z[i] = if stand > ground { ground.max(zd) } else { stand };
                continue;
            }
            let mut left = dt;
            let mut j = at[i] as usize;
            let last = end as usize - 1;
            loop {
                // the floor of a rock stands where its rise has put it (a rock without a floor stays without one: -inf)
                while j < last && zc <= at_rise(strata.rock[j].floor_m) {
                    j += 1;
                }
                let r = &strata.rock[j];
                let floor = at_rise(r.floor_m);
                if j == last || floor <= zd {
                    y = implicit_height(y, left * r.ka, n);
                    break;
                }
                let y_floor = floor - zd;
                let spent = (y - y_floor) / (r.ka * pow(y_floor, n));
                if !(spent < left) {
                    y = implicit_height(y, left * r.ka, n);
                    break;
                }
                left -= spent;
                y = y_floor;
                zc = floor;
                j += 1;
            }
            let cut_to = zd + y;
            // a bed the law leaves over its ground comes down with the ground (never under the bed it drains to)
            z[i] = if cut_to > ground { ground.max(zd) } else { cut_to };
            at[i] = j as u32;
        }
    }
}

/// The depth the rivers keep below the ground at the epoch's end, in the sea's frame (`start_depth + bed lowering - the ground's own lowering`, never negative): the bed is `incised` m
/// lower against the sea than at the start (the solver's answer, the rise of its rock already in it), the ground at the cell `ground_fall` m: `(1 - rebound)` of the rock's lowering
/// (`Realm::river_epoch`), the rest of the rock's strip having come up under the ground as the rebound.
pub fn deepen(depth: f32, incised: f64, ground_fall: f64) -> f32 {
    (f64::from(depth) + incised - ground_fall).max(0.0) as f32
}

/// The discharge of a river of `area_km2` of catchment under a runoff of `runoff_m_yr`, m3/s.
pub fn discharge_m3_s(area_km2: f64, runoff_m_yr: f64) -> f64 {
    area_km2 * 1.0e6 * runoff_m_yr / SECONDS_PER_YEAR
}

/// THE DISCHARGE FIELD: every land cell's discharge, m3/s, as the sum of the local runoff (`runoff_m_yr`, m/yr over each 1 km2 cell: the
/// source of discharge, one array) of every cell that drains to it, its own included, along the D8 tree. With one runoff everywhere it is
/// `discharge_m3_s(area, runoff)`; the ground water's overland runoff (`ground.rs`) or a rain map plugs in as another array.
pub fn discharge_field(net: &Net, order: &[u32], runoff_m_yr: &[f64]) -> Vec<f64> {
    let n = net.height.len();
    let mut q = vec![0.0f64; n];
    for &iu in order {
        let i = iu as usize;
        q[i] = discharge_m3_s(1.0, runoff_m_yr[i]);
    }
    for &iu in order.iter().rev() {
        let i = iu as usize;
        let d = net.down[i];
        if d != NO_CELL && net.land(d as usize) {
            q[d as usize] += q[i];
        }
    }
    q
}

/// Seconds in a year (365.25 d), the unit of the discharge.
pub const SECONDS_PER_YEAR: f64 = 365.25 * 86400.0;

/// The main stream's length above each land cell, km: the longest chain of cells that drains to it (0 for a cell nothing drains to).
pub fn main_stream_km(net: &Net, order: &[u32]) -> Vec<f32> {
    let mut best = vec![0.0f64; net.height.len()];
    for &iu in order.iter().rev() {
        let i = iu as usize;
        let d = net.down[i];
        if d != NO_CELL && net.land(d as usize) {
            let l = best[i] + step_m(i, d as usize, net.w) * 1.0e-3;
            if l > best[d as usize] {
                best[d as usize] = l;
            }
        }
    }
    best.iter().map(|&x| x as f32).collect()
}

/// `y = c x^h` through the points by least squares on the logs: `(c, h, r2)`, or `None` with fewer than 3 points or no spread in x.
pub fn power_fit(pts: &[(f64, f64)]) -> Option<(f64, f64, f64)> {
    let p: Vec<(f64, f64)> = pts.iter().filter(|(x, y)| *x > 0.0 && *y > 0.0).map(|&(x, y)| (libm::log(x), libm::log(y))).collect();
    if p.len() < 3 {
        return None;
    }
    let n = p.len() as f64;
    let (mx, my) = (p.iter().map(|q| q.0).sum::<f64>() / n, p.iter().map(|q| q.1).sum::<f64>() / n);
    let sxx: f64 = p.iter().map(|q| (q.0 - mx) * (q.0 - mx)).sum();
    let sxy: f64 = p.iter().map(|q| (q.0 - mx) * (q.1 - my)).sum();
    let syy: f64 = p.iter().map(|q| (q.1 - my) * (q.1 - my)).sum();
    if !(sxx > 0.0) {
        return None;
    }
    let h = sxy / sxx;
    let r2 = if syy > 0.0 { sxy * sxy / (sxx * syy) } else { 1.0 };
    Some((libm::exp(my - h * mx), h, r2))
}

/// The cells of a window of `radius_km` round cell `i` (the realm's relief window `realm::window_in`'s: centres within the radius).
pub fn window_cells(w: usize, h: usize, i: usize, radius_km: f64) -> Vec<usize> {
    let (cx, cy) = ((i % w) as i64, (i / w) as i64);
    let r = floor(radius_km) as i64;
    let r2 = radius_km * radius_km;
    let mut out = Vec::new();
    for y in (cy - r).max(0)..=(cy + r).min(h as i64 - 1) {
        for x in (cx - r).max(0)..=(cx + r).min(w as i64 - 1) {
            if ((x - cx) * (x - cx) + (y - cy) * (y - cy)) as f64 <= r2 {
                out.push((y as usize) * w + x as usize);
            }
        }
    }
    out
}

/// One canyon: a connected chain of channel cells whose depth below the rim (the highest ground within the relief window) is at least
/// the canyon limit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Canyon {
    /// The deepest point, m, and where (km on the map), and the river's catchment there, km2.
    pub depth_m: f32,
    /// How far below the ground (the map's own surface) the river has cut the bed there: the part of the depth the rivers made and the
    /// map cannot resolve, m.
    pub carved_m: f32,
    /// The river's own bed under the deepest point, m above the sea: the bed the incision solver left there at the epoch's end (`Realm::river_bed`), and the depth of the rim
    /// (the highest ground within the relief window) over it, never negative, m. `depth_m` and `carved_m` are measured to another bed: the ground at the epoch's start less
    /// `Realm::river_d`, which is the lower of the ground and the solver's bed plus the owner column's own lowering by the relief law, so it is not the river's bed; these two
    /// are measured to the solver's. `canyons` leaves both 0: the realm that has the solver's bed fills them (`river_epoch`).
    pub bed_solver_m: f32,
    pub depth_solver_m: f32,
    pub x_km: i32,
    pub y_km: i32,
    pub area_km2: u32,
    /// Length of the main stem inside the canyon, km, and the cells of all its branches.
    pub length_km: f32,
    pub cells: u32,
    /// Where the canyon leaves it downstream (its lowest cell), km on the map.
    pub mouth_x_km: i32,
    pub mouth_y_km: i32,
}

/// Every canyon of the network (`depth_m`: each cell's depth below its rim; cells under `min_m` are not canyon; `carved_m` the depth the
/// bed keeps below the ground), the deepest first.
pub fn canyons(net: &Net, order: &[u32], depth_m: &[f32], carved_m: &[f32], min_m: f32) -> Vec<Canyon> {
    let n = net.height.len();
    let mut comp = vec![u32::MAX; n];
    let mut found: Vec<Canyon> = Vec::new();
    let mut roots: Vec<u32> = Vec::new();
    for &iu in order {
        let i = iu as usize;
        if depth_m[i] < min_m {
            continue;
        }
        let d = net.down[i];
        if d != NO_CELL && net.land(d as usize) && depth_m[d as usize] >= min_m {
            comp[i] = comp[d as usize];
        } else {
            comp[i] = found.len() as u32;
            roots.push(iu);
            found.push(Canyon { mouth_x_km: (i % net.w) as i32, mouth_y_km: (i / net.w) as i32, ..Canyon::default() });
        }
    }
    // the longest chain of canyon cells above each cell (upstream first)
    let mut up = vec![0.0f32; n];
    for &iu in order.iter().rev() {
        let i = iu as usize;
        if comp[i] == u32::MAX {
            continue;
        }
        let c = &mut found[comp[i] as usize];
        c.cells += 1;
        if depth_m[i] > c.depth_m {
            c.depth_m = depth_m[i];
            c.carved_m = carved_m[i];
            c.x_km = (i % net.w) as i32;
            c.y_km = (i / net.w) as i32;
            c.area_km2 = net.area_km2[i];
        }
        let d = net.down[i];
        if d != NO_CELL && net.land(d as usize) && comp[d as usize] == comp[i] {
            let l = up[i] + (step_m(i, d as usize, net.w) * 1.0e-3) as f32;
            if l > up[d as usize] {
                up[d as usize] = l;
            }
        }
    }
    for (k, &r) in roots.iter().enumerate() {
        found[k].length_km = up[r as usize] + 1.0;
    }
    found.sort_by(|a, b| b.depth_m.partial_cmp(&a.depth_m).unwrap_or(std::cmp::Ordering::Equal).then(a.mouth_x_km.cmp(&b.mouth_x_km)).then(a.mouth_y_km.cmp(&b.mouth_y_km)));
    found
}

/// The time a base-level fall at the sea takes to reach each channel cell, years, for n = 1 (a knickpoint travels the river at `K A^m`,
/// so a cell of step length L and coefficient `ka = K A^m / L` is crossed in `1 / ka`): the sum of `1 / ka` along the path from the mouth
/// (0 at the mouth's own cell's downstream face; infinity for a cell with no coefficient and for what drains to one).
pub fn arrival_years(net: &Net, order: &[u32], ka: &[f64]) -> Vec<f64> {
    let mut tau = vec![f64::INFINITY; net.height.len()];
    for &iu in order {
        let i = iu as usize;
        let d = net.down[i];
        if d == NO_CELL {
            tau[i] = 0.0;
            continue;
        }
        if !(ka[i] > 0.0) {
            continue;
        }
        let below = if net.land(d as usize) { tau[d as usize] } else { 0.0 };
        tau[i] = below + 1.0 / ka[i];
    }
    tau
}

/// The slope-area law of the bed `z` (m): Flint's `S = ks A^-theta` fitted through the medians of the channel cells' slopes in bins of
/// a doubling of area (A in m2; bins of at least `min_bin` cells), and the normalized steepness `ksn = S A^theta_ref` (m^0.9 for theta_ref 0.45,
/// Whipple 2013 Eq. 6) of the median. `(theta, ksn_median)`, `None` where the network has too few channel cells.
pub fn slope_area(net: &Net, order: &[u32], z: &[f64], channel_km2: u32, theta_ref: f64, min_bin: usize) -> Option<(f64, f64)> {
    let mut bins: Vec<Vec<(f64, f64)>> = vec![Vec::new(); 32];
    let mut ksn: Vec<f64> = Vec::new();
    for &iu in order {
        let i = iu as usize;
        let d = net.down[i];
        if d == NO_CELL || net.area_km2[i] < channel_km2 {
            continue;
        }
        let zd = if net.land(d as usize) { z[d as usize] } else { 0.0 };
        let s = (z[i] - zd) / step_m(i, d as usize, net.w);
        if !(s > 1.0e-5) {
            continue;
        }
        let a_m2 = f64::from(net.area_km2[i]) * 1.0e6;
        let b = (libm::log2(f64::from(net.area_km2[i]))).floor() as usize;
        bins[b.min(31)].push((a_m2, s));
        ksn.push(s * pow(a_m2, theta_ref));
    }
    let med = |v: &mut Vec<f64>| -> f64 {
        v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        v[v.len() / 2]
    };
    let mut pts: Vec<(f64, f64)> = Vec::new();
    for b in &bins {
        if b.len() >= min_bin {
            let mut aa: Vec<f64> = b.iter().map(|p| p.0).collect();
            let mut ss: Vec<f64> = b.iter().map(|p| p.1).collect();
            pts.push((med(&mut aa), med(&mut ss)));
        }
    }
    let (_, h, _) = power_fit(&pts)?;
    if ksn.is_empty() {
        return None;
    }
    Some((-h, med(&mut ksn)))
}

/// Hack's law of the network: `L = c A^h` through every cell with at least `min_km2` of catchment, L the main stream's length above it
/// and A its area (both km): `(c, h, r2)`.
pub fn hack_fit(net: &Net, order: &[u32], main_km: &[f32], min_km2: u32) -> Option<(f64, f64, f64)> {
    let pts: Vec<(f64, f64)> = order.iter().map(|&i| i as usize).filter(|&i| net.area_km2[i] >= min_km2).map(|i| (f64::from(net.area_km2[i]), f64::from(main_km[i]))).collect();
    power_fit(&pts)
}

/// What the base-level steps at the mouths did to the rivers of at least `min_km2` (n = 1: `arrival_years`): how many rivers there are,
/// how many have their knickpoint still inside the river when the epoch ends (`years` is shorter than the stem's response time), the
/// highest step at a mouth (the bed's height over the sea, m, at the epoch's start), the farthest a front got up its main stem, km, and the
/// median response time of the main stems, Myr.
pub struct Knick {
    pub rivers: u32,
    pub open: u32,
    pub step_max_m: f64,
    pub front_km_max: f64,
    pub response_myr_median: f64,
}

pub fn knickpoints(net: &Net, order: &[u32], ka: &[f64], z0: &[f64], years: f64, min_km2: u32) -> Knick {
    let n = net.height.len();
    let tau = arrival_years(net, order, ka);
    // the biggest river above each cell
    let mut big = vec![NO_CELL; n];
    for &iu in order {
        let i = iu as usize;
        let d = net.down[i];
        if d != NO_CELL && net.land(d as usize) {
            let b = big[d as usize];
            if b == NO_CELL || net.area_km2[i] > net.area_km2[b as usize] {
                big[d as usize] = iu;
            }
        }
    }
    let mut k = Knick { rivers: 0, open: 0, step_max_m: 0.0, front_km_max: 0.0, response_myr_median: 0.0 };
    let mut resp: Vec<f64> = Vec::new();
    for &iu in order {
        let i = iu as usize;
        let d = net.down[i];
        if d == NO_CELL || net.land(d as usize) || net.area_km2[i] < min_km2 || !(ka[i] > 0.0) {
            continue;
        }
        k.rivers += 1;
        k.step_max_m = k.step_max_m.max(z0[i]);
        let (mut cur, mut dist_km) = (i, 0.0f64);
        let mut inside = false;
        loop {
            if tau[cur] > years {
                inside = true;
                break;
            }
            let up = big[cur];
            if up == NO_CELL || !(ka[up as usize] > 0.0) {
                break;
            }
            dist_km += step_m(up as usize, cur, net.w) * 1.0e-3;
            cur = up as usize;
        }
        k.front_km_max = k.front_km_max.max(dist_km);
        k.open += u32::from(inside);
        // the response time of the whole stem: the arrival time of its last channel cell
        let mut top = i;
        while big[top] != NO_CELL && ka[big[top] as usize] > 0.0 {
            top = big[top] as usize;
        }
        resp.push(tau[top] * 1.0e-6);
    }
    if !resp.is_empty() {
        resp.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        k.response_myr_median = resp[resp.len() / 2];
    }
    k
}

/// What one epoch's rivers did, as the rows print it.
#[derive(Clone, Debug, Default)]
pub struct Row {
    pub on: bool,
    /// The implicit coupling (`Set::relief_implicit`): the solves the epoch made (1 when it is off), and the largest move of a cell's depth in the last of them (m: the
    /// relief read from the depths the epoch ended with against the relief the solve was made with, the largest over the columns; 0 when it is off).
    pub relief_solves: u32,
    pub relief_residual_m: f64,
    /// The start passes of the ground water the epoch made (1 when the coupling is off: the rivers are solved alone on one pass while the relief moves).
    pub relief_water_passes: u32,
    /// The residual of every solve, in order (m: the largest difference of a column's relief read from the end's depths and the relief the solve was made with), and
    /// how many columns differed by more than the tolerance in each.
    pub relief_residuals_m: Vec<f32>,
    pub relief_moving_cells: Vec<u32>,
    /// Channel cells (area at least `channel_km2`) and, of them, by `Lith`.
    pub channel_cells: u32,
    pub cells_by_lith: [u32; 6],
    /// Channel cells whose river cut 1 m or more over the epoch, and of them those whose cut beat their own column's strip by more than 1 m. The cut is in the ROCK's frame: the bed's
    /// lowering against the sea (`z0 - z1`, the solver's own answer) plus the rise of the rock under it (`rebound x strip`), the cut the column's strip is the rock's loss of.
    pub cut_cells: u32,
    pub faster_cells: u32,
    /// The river's cut over the channel cells, m/Myr, in the ROCK's frame (`cut_cells`): mean, highest, and the mean by class; the relief law's strip rate of the same cells' columns
    /// (the rock's frame too, the columns' strip laid over the map), m/Myr, so that the two are read against each other.
    pub e_riv_mean_m_myr: f64,
    pub e_riv_max_m_myr: f64,
    pub e_riv_by_lith_m_myr: [f64; 6],
    pub e_col_mean_m_myr: f64,
    /// The slots' rock the columns gave: the river's cut beyond the column's own strip, the same number in the rock's frame and the sea's (km3 of the sample's, i.e. of the columns' 1 km2; the block's is x `map_scale`), its mean over the
    /// land columns (m) and highest on a column, and the rock of rivers whose block no land column could give it to (km3, not moved).
    pub extra_km3: f64,
    pub extra_m_mean: f64,
    pub extra_m_max: f64,
    pub unowned_km3: f64,
    /// The relief law's strip of the land columns over the epoch (m, mean) without the rivers, for the change to its total.
    pub strip_m_mean: f64,
    /// The bed's depth below the ground at the epoch's end (m, in the sea's frame: the bed's lowering against the sea less the ground's fall, `(1 - rebound)` of its rock's lowering): mean over the channel cells and highest.
    pub depth_mean_m: f64,
    pub depth_max_m: f64,
    /// Canyons (chains of at least `canyon_min_m` below the rim), their main stems' total length (km), and the deepest ones.
    pub canyons: u32,
    pub canyon_km: f64,
    pub top: Vec<Canyon>,
    /// The bed's concavity and median normalized steepness (theta_ref 0.45, m^0.9) at the epoch's end; Hack's law of the network.
    pub theta: f64,
    pub ksn_median: f64,
    pub hack_c: f64,
    pub hack_h: f64,
    pub hack_r2: f64,
    /// The knickpoints of the rivers of at least `river_km2` (`Knick`).
    pub rivers: u32,
    pub knick_open: u32,
    pub knick_step_m_max: f64,
    pub knick_front_km_max: f64,
    pub response_myr_median: f64,
    pub secs: f64,
}

#[cfg(test)]
#[path = "../../../tests/world/chem/river__tests.rs"]
mod tests;
