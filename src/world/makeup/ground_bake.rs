//! What the bake keeps of the realm's ground water beside the per-column records (STRATA03): the realm's own 1 km table (its
//! pass of the last epoch run again from the played realm's public parts), the springs it found with their discharge, and the
//! rock list each column's profile was made of (`chem::ground::Rock`: the weathered mantle's layers over the beds, with the
//! class and age the realm's permeability law read).
//!
//! The columns' own records of the last epoch (`ColChem::water`: the table under the column's own cell) are the realm's and are
//! kept as they were; the map is the same pass over every cell, so that a voxel's table is a surface (the 8 km block's one value
//! was a step at the block's edge) and the springs are the cells where it stands at the ground. Where the re-solved head at a
//! column's own cell differs from the realm's own record, `GroundMaps::max_dev_head_m` says by how much.

use super::*;
use crate::world::chem::ground::{self, Lith};
use crate::world::geology::{H, N, W as MAP_W};

/// The realm's hydrolithologies in a fixed order for the bake.
pub const LITHS: [Lith; 13] = [
    Lith::Basalt,
    Lith::Crystalline,
    Lith::UnconsolidatedCoarse,
    Lith::Unconsolidated,
    Lith::UnconsolidatedFine,
    Lith::SiliciclasticCoarse,
    Lith::Siliciclastic,
    Lith::SiliciclasticFine,
    Lith::Carbonate,
    Lith::Evaporite,
    Lith::Saprolite,
    Lith::Fissured,
    Lith::LavaClay,
];

pub fn lith_code(l: Lith) -> u8 {
    LITHS.iter().position(|&x| x == l).unwrap_or(1) as u8
}

/// One layer of a column's rock as the realm's ground water saw it at the last epoch (`ground::Rock`), top down: the weathered
/// mantle's layers first where the column has them, then its beds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GRock {
    pub lith: Lith,
    /// Years since it was laid.
    pub age_yr: f64,
    pub th_m: f64,
    /// The realm's own porosity of the bed (the mantle's layers carry the top bed's).
    pub porosity: f64,
    /// log10 of the layer's permeability at the reference depth, m2 (`ground::Set::log_k`: the lithology class, the lava's age law).
    pub log_k_m2: f64,
}

/// The realm's ground water over its map of 1 km cells (`geology::W` x `geology::H`, row by row), at the end of the last epoch.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct GroundMaps {
    /// The ground the pass was run on (the realm's end ground), m over the sea.
    pub z_m: Vec<i16>,
    /// The water table over the sea, m (0 on sea cells).
    pub head_m: Vec<f32>,
    /// Whether the table stands at the ground (a spring or a stream's seep), and the share of the cell's hillslope that is at the
    /// ground (`Solution::hill_sat`; 1 or 0 where the cell has no drain).
    pub spring: Vec<bool>,
    pub saturated: Vec<f32>,
    /// The water each land cell gives to the surface (springs and its streams' baseflow) and to the sea (shore cells), m3/yr.
    pub spring_m3_yr: Vec<f32>,
    pub coast_m3_yr: Vec<f32>,
    /// The recharge of the cell, m/yr.
    pub recharge_m_yr: Vec<f32>,
    /// What the pass said of itself: whether it converged, its residual (m), the balance (recharge less the springs and the coast,
    /// over the recharge), its seconds.
    pub converged: bool,
    pub resid_m: f64,
    pub imbalance: f64,
    pub secs: f64,
    /// The largest difference between the pass's head at a column's own cell and the realm's own record of it (`ColChem::water`),
    /// and between the pass's book of the pore water under that cell and the realm's `ground_mol` (relative, the worst land column).
    pub max_dev_head_m: f64,
    pub max_dev_book: f64,
}

impl GroundMaps {
    pub fn cells(&self) -> usize {
        self.z_m.len()
    }
    pub fn land(&self, cell: usize) -> bool {
        self.z_m[cell] > 0
    }
}

/// The planet's surface gravity as the realm took it (`RealmPlanet::of_seed`: standard gravity times the home world's thousandths of Earth's), m/s2.
pub fn gravity_of(seed: u32) -> f64 {
    9.80665 * Cosmos::of_with(seed, Disc::Sossi2022).home.gravity as f64 / 1000.0
}

/// The rock list of every column at the last epoch.
pub fn rocks_of(r: &Realm, last: usize) -> Vec<Vec<GRock>> {
    let set = &r.set.ground;
    (0..r.cols.len()).map(|c| r.ground_rocks(c, last).iter().map(|x| GRock { lith: x.lith, age_yr: x.age_yr, th_m: x.th_m, porosity: x.porosity, log_k_m2: set.log_k(x) }).collect()).collect()
}

/// The realm's last ground-water pass run again over its map (`Realm::ground_epoch`'s own steps, from the played realm's public parts:
/// each column's profile, the surface it presents to the rain, the recharge of every cell, the hillslope's drains, `ground::solve_with`).
/// `None` where the realm ran with its ground water off.
pub fn maps_of(r: &Realm, seed: u32) -> Option<GroundMaps> {
    let t0 = std::time::Instant::now();
    let set = r.set.ground.clone();
    if !set.on || r.t_next == 0 {
        return None;
    }
    let t = r.t_next - 1;
    let height = r.height.get(t + 1)?;
    let n = N as usize;
    if height.len() != n {
        return None;
    }
    let n_cols = r.cols.len();
    let g = gravity_of(seed);
    let net = r.runoff_of(0, t);
    let sky = r.sky_index(t);
    let mut profs: Vec<ground::Profile> = Vec::with_capacity(n_cols);
    let mut shed = vec![0.0f64; n_cols];
    for c in 0..n_cols {
        let rocks = r.ground_rocks_with(&set, c, t);
        profs.push(set.profile_of(&rocks, g));
        let k = match set.surface_k_of(&rocks, g) {
            Some(k) => k,
            None => set.k_m_yr(set.log_k_crystalline, g) * set.depth.f(0.0),
        };
        shed[c] = set.runoff_share_in(sky, k);
    }
    let z: Vec<f64> = height.iter().map(|&v| f64::from(v)).collect();
    let block: Vec<u32> = (0..n).map(|cell| r.col_of_cell(cell) as u32).collect();
    let rech: Vec<f64> = (0..n).map(|cell| if z[cell] > 0.0 { net * (1.0 - shed[block[cell] as usize]) } else { 0.0 }).collect();
    let grid = ground::Grid { w: MAP_W as usize, h: H as usize, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &rech };
    // the book's density ratio is the realm's own (`GroundRec`): the fresh water's and the sea's of `realm::RHO_SEA`
    let delta = ground::delta_of(set.rho_w, GroundRec::default().rho_salt);
    let drains = set.hillslope.as_ref().map(|h| {
        let e_col: Vec<f64> = (0..n_cols)
            .map(|c| {
                if h.applies(shed[c]) && r.relief.len() > t && r.base_frac.len() > t {
                    r.iso_path_cut(c, t, None).e_m_yr.last().copied().unwrap_or(f64::NAN)
                } else {
                    f64::NAN
                }
            })
            .collect();
        let cells: Vec<f64> = (0..n).map(|cell| if z[cell] > 0.0 { e_col[block[cell] as usize] } else { f64::NAN }).collect();
        h.drains(&z, &cells)
    });
    let sol = ground::solve_with(&grid, &profs, delta, &set.numerics, None, drains.as_ref());
    // against the realm's own record of the columns' cells
    let (mut dev_h, mut dev_b) = (0.0f64, 0.0f64);
    let mol_per_m3 = set.rho_w * 1000.0 / 18.015;
    if let Some(waters) = r.water.last() {
        for (c, w) in waters.iter().enumerate() {
            let cell = r.cols[c].cell;
            if z[cell] > 0.0 {
                dev_h = dev_h.max((sol.head_m[cell] - w.head_m).abs());
                let m3 = profs[c].water_m(z[cell], sol.head_m[cell], delta) * r.set.column_km2 * 1.0e6;
                let mine = m3 * mol_per_m3;
                let theirs = r.cols[c].ground_mol as f64;
                if theirs > 0.0 {
                    dev_b = dev_b.max((mine / theirs - 1.0).abs());
                }
            }
        }
    }
    let hill_sat = |i: usize| -> f32 {
        let v = sol.hill_sat.get(i).copied().unwrap_or(f64::NAN);
        if v.is_finite() { v as f32 } else if sol.spring[i] { 1.0 } else { 0.0 }
    };
    Some(GroundMaps {
        z_m: height.clone(),
        head_m: sol.head_m.iter().map(|&v| v as f32).collect(),
        spring: sol.spring.clone(),
        saturated: (0..n).map(hill_sat).collect(),
        spring_m3_yr: sol.spring_m3_yr.iter().map(|&v| v as f32).collect(),
        coast_m3_yr: sol.coast_m3_yr.iter().map(|&v| v as f32).collect(),
        recharge_m_yr: rech.iter().map(|&v| v as f32).collect(),
        converged: sol.converged,
        resid_m: sol.resid_m,
        imbalance: sol.imbalance(),
        secs: t0.elapsed().as_secs_f64(),
        max_dev_head_m: dev_h,
        max_dev_book: dev_b,
    })
}

// ───────────────────────── GROUND AGREEMENT: the present's table on the voxels' ground ─────────────────────────
//
// The realm's last pass stands on the realm's own end ground (`Realm::height`), a separate history from the locked settings' 1 km map the voxels are
// built on (`voxel::Voxels::ground_m`: the settings' heights laid bilinear, or the fine ground, whose every cell's mean is put back to the settings'
// height, `fine` module doc). Over seed 22 the two differ by 596 m rms on the cells that are land in both (0.70 correlated; a third of the cells land in
// one and sea in the other), so a table solved on the realm's ground and carried under the voxels' put springs on ridges and dry ground over valleys.
// The table is not a record of the history: it is the steady state of today's recharge on today's ground, which an aquifer reaches in L^2 / D (Simpson
// 2017, arXiv 1707.00369, after Haitjema 2006: "the response time is taken to be approximately L2 /D"; `source notes: ground-agreement.md`), years to
// centuries for kilometres of this realm's rock against its epochs' millions of years. So the present's table is solved again on the ground the voxels
// stand on: the settings' heights (the voxels' cell means), the settings' own lowering for the hillslope's drains (the fine ground's uplift, which its
// steady ground erodes at: `fine::uplift`, the rate `Voxels::regolith_m` reads), and everything the history made kept as the realm left it: each
// column's rock list and its permeability (`ColChem::rocks`), the recharge it takes of the sky's net water, the density ratio, and the water each column
// holds (`ColChem::ground_mol`, the book: unchanged; `aquifer` closes it under the new table).

/// The voxels' 1 km ground for the present's table (`voxel_ground`): per map cell, the ground over the sea (m; the settings' height, a lake's cells at its
/// water's level, sea cells at most 0) and its lowering (m/yr; `fine::uplift`).
#[derive(Clone, Debug)]
pub struct VoxelGround {
    pub z_m: Vec<f64>,
    pub e_m_yr: Vec<f64>,
}

/// The ground the voxels stand on, cell by cell, from the locked settings. A lake stands at its water's level (judgment: the table meets a lake at its surface,
/// the lake being the drain); a sea cell is base level at most at the sea's 0 (the solver's sea is `z <= 0`); a land cell at or under 0 (a dry hollow under the
/// sea's level) is held by the solver as base level (named in the doc, not fixed).
pub fn voxel_ground(s: &crate::world::settings::Settings) -> VoxelGround {
    use crate::world::geology::Water;
    let n = (MAP_W * H) as usize;
    let mut z_m = vec![0.0; n];
    let mut e_m_yr = vec![0.0; n];
    for y in 0..H {
        for x in 0..MAP_W {
            let c = s.cell(x, y);
            let i = (y * MAP_W + x) as usize;
            z_m[i] = match c.water {
                Water::Sea => f64::from(c.height).min(0.0),
                Water::Lake => f64::from(c.level.max(c.height)),
                _ => f64::from(c.height),
            };
            e_m_yr[i] = crate::world::fine::uplift(s, x, y);
        }
    }
    VoxelGround { z_m, e_m_yr }
}

/// What the realm's pass read that the bake keeps, rebuilt for a pass on another ground: each column's profile and the share of the net water its surface
/// sheds, the net water and the sky (both read back from the realm's own recharge map: `net (1 - shed)` on every realm land cell), the cells' columns.
#[derive(Clone, Debug)]
pub struct PassIn {
    pub profs: Vec<ground::Profile>,
    pub shed: Vec<f64>,
    pub net_m_yr: f64,
    pub sky: usize,
    /// The largest relative miss of `net (1 - shed)` against the realm's recharge over its land cells (0 when the rebuild is the realm's).
    pub rech_miss: f64,
    pub block: Vec<u32>,
    pub delta: f64,
    pub set: ground::Set,
}

/// Rebuild the realm's pass inputs from a bake (its rock lists, its recharge map). `None` without the 1 km maps or the rock lists.
pub fn pass_in(b: &Bake) -> Option<PassIn> {
    let maps = b.chem.maps.as_ref()?;
    let n = (MAP_W * H) as usize;
    if maps.z_m.len() != n || b.chem.cols.iter().all(|c| c.rocks.is_empty()) {
        return None;
    }
    let set = ground::Set::default();
    let g = b.chem.ground.g_m_s2;
    let g_n = b.strata.grid_n.max(1);
    let (nx, ny) = ((MAP_W / g_n).max(1), (H / g_n).max(1));
    // the realm's block of a cell (`Realm::col_of_cell`), checked against the bake's columns' own cells
    let block: Vec<u32> = (0..n).map(|i| {
        let (x, y) = ((i as i32) % MAP_W, (i as i32) / MAP_W);
        ((y / g_n).min(ny - 1) * nx + (x / g_n).min(nx - 1)) as u32
    }).collect();
    for (ci, c) in b.strata.cols.iter().enumerate() {
        let i = (c.at.1 * MAP_W + c.at.0) as usize;
        if i >= n || block[i] as usize != ci {
            return None;
        }
    }
    let rocks = |c: &ColChem| -> Vec<ground::Rock> { c.rocks.iter().map(|r| ground::Rock { lith: r.lith, age_yr: r.age_yr, th_m: r.th_m, porosity: r.porosity }).collect() };
    let mut profs = Vec::with_capacity(b.chem.cols.len());
    let mut k_inf = Vec::with_capacity(b.chem.cols.len());
    for c in &b.chem.cols {
        let r = rocks(c);
        profs.push(set.profile_of(&r, g));
        k_inf.push(match set.surface_k_of(&r, g) {
            Some(k) => k,
            None => set.k_m_yr(set.log_k_crystalline, g) * set.depth.f(0.0),
        });
    }
    // the sky and the net water: the one sky under which every realm land cell's recharge is one net water times (1 - its column's shed)
    let land: Vec<usize> = (0..n).filter(|&i| maps.z_m[i] > 0).collect();
    let mut best: Option<(f64, usize, f64)> = None;
    for sky in 0..3 {
        let shed: Vec<f64> = k_inf.iter().map(|&k| set.runoff_share_in(sky, k)).collect();
        let nets: Vec<f64> = land.iter().filter(|&&i| shed[block[i] as usize] < 1.0).map(|&i| f64::from(maps.recharge_m_yr[i]) / (1.0 - shed[block[i] as usize])).collect();
        if nets.is_empty() {
            continue;
        }
        let net = nets.iter().sum::<f64>() / nets.len() as f64;
        let miss = nets.iter().map(|v| (v / net - 1.0).abs()).fold(0.0, f64::max);
        if best.is_none_or(|b| miss < b.0) {
            best = Some((miss, sky, net));
        }
    }
    let (rech_miss, sky, net_m_yr) = best?;
    let shed = k_inf.iter().map(|&k| set.runoff_share_in(sky, k)).collect();
    let delta = ground::delta_of(set.rho_w, b.chem.ground.rho_salt);
    Some(PassIn { profs, shed, net_m_yr, sky, rech_miss, block, delta, set })
}

/// What `maps_on` found beside the maps: the springs as points (`ground::spring_points`, as WATER TABLE v2 found them on the realm's ground).
#[derive(Clone, Debug)]
pub struct OnGround {
    pub maps: GroundMaps,
    pub springs: Vec<ground::SpringPoint>,
}

/// The realm's last pass on a given 1 km ground (`z_m`, with its lowering `e_m_yr` for the hillslope's drains): the same solver, laws, rock, recharge and
/// book as `maps_of`, the ground and its erosion the given ones. `max_dev_head_m` is the largest move of the head at a column's own cell against the realm's
/// record; `max_dev_book` the pass's own pore water under each land column's cell against its book, as `maps_of` reports them.
pub fn maps_on(b: &Bake, p: &PassIn, z_m: &[f64], e_m_yr: &[f64]) -> OnGround {
    let t0 = std::time::Instant::now();
    let n = z_m.len();
    let rech: Vec<f64> = (0..n).map(|i| if z_m[i] > 0.0 { p.net_m_yr * (1.0 - p.shed[p.block[i] as usize]) } else { 0.0 }).collect();
    let grid = ground::Grid { w: MAP_W as usize, h: H as usize, dx_m: 1000.0, z_m, block: &p.block, recharge_m_yr: &rech };
    let drains = p.set.hillslope.as_ref().map(|h| {
        let cells: Vec<f64> = (0..n).map(|i| if z_m[i] > 0.0 && h.applies(p.shed[p.block[i] as usize]) { e_m_yr[i] } else { f64::NAN }).collect();
        h.drains(z_m, &cells)
    });
    let sol = ground::solve_with(&grid, &p.profs, p.delta, &p.set.numerics, None, drains.as_ref());
    let springs = ground::spring_points(&grid, &p.profs, p.delta, &p.set.numerics, &sol.head_m, 0.01);
    let (mut dev_h, mut dev_b) = (0.0f64, 0.0f64);
    let mol_per_m3 = p.set.rho_w * 1000.0 / 18.015;
    for (ci, (c, cc)) in b.strata.cols.iter().zip(&b.chem.cols).enumerate() {
        let i = (c.at.1 * MAP_W + c.at.0) as usize;
        if z_m[i] > 0.0 {
            if let Some(w) = cc.water {
                dev_h = dev_h.max((sol.head_m[i] - w.head_m).abs());
            }
            if cc.ground_mol > 0.0 {
                let mine = p.profs[ci].water_m(z_m[i], sol.head_m[i], p.delta) * b.strata.area_m2 * mol_per_m3;
                dev_b = dev_b.max((mine / cc.ground_mol - 1.0).abs());
            }
        }
    }
    let hill_sat = |i: usize| -> f32 {
        let v = sol.hill_sat.get(i).copied().unwrap_or(f64::NAN);
        if v.is_finite() { v as f32 } else if sol.spring[i] { 1.0 } else { 0.0 }
    };
    let maps = GroundMaps {
        z_m: z_m.iter().map(|&v| v.round().clamp(f64::from(i16::MIN), f64::from(i16::MAX)) as i16).collect(),
        head_m: sol.head_m.iter().map(|&v| v as f32).collect(),
        spring: sol.spring.clone(),
        saturated: (0..n).map(hill_sat).collect(),
        spring_m3_yr: sol.spring_m3_yr.iter().map(|&v| v as f32).collect(),
        coast_m3_yr: sol.coast_m3_yr.iter().map(|&v| v as f32).collect(),
        recharge_m_yr: rech.iter().map(|&v| v as f32).collect(),
        converged: sol.converged,
        resid_m: sol.resid_m,
        imbalance: sol.imbalance(),
        secs: t0.elapsed().as_secs_f64(),
        max_dev_head_m: dev_h,
        max_dev_book: dev_b,
    };
    OnGround { maps, springs }
}

impl Bake {
    /// GROUND AGREEMENT: this bake with the present's table on the voxels' ground (`voxel_ground` of the locked settings `s`): its 1 km maps the pass on that
    /// ground (`maps_on`), and each land column's own water record (`ColChem::water`: the table under its cell, which `Makeup::table_in` and the band book read)
    /// that pass's at the column's cell, or where the voxels have that cell under the sea, at the nearest cell of its block the voxels have as land (none: the
    /// record stays the realm's; no voxel of the block is land). Everything else, the book (`ground_mol`) included, is the bake's. `None` where the bake has no
    /// maps or rock lists to rebuild the pass from.
    pub fn on_voxel_ground(&self, s: &crate::world::settings::Settings) -> Option<(Bake, OnGround)> {
        let p = pass_in(self)?;
        let vg = voxel_ground(s);
        let on = maps_on(self, &p, &vg.z_m, &vg.e_m_yr);
        let mut out = self.clone();
        let g_n = self.strata.grid_n.max(1);
        for (c, cc) in self.strata.cols.iter().zip(out.chem.cols.iter_mut()) {
            let Some(w) = cc.water.as_mut() else { continue };
            if cc.submerged {
                continue;
            }
            let (bx, by) = (c.at.0.div_euclid(g_n) * g_n, c.at.1.div_euclid(g_n) * g_n);
            let mut pick: Option<(i32, usize)> = None;
            for y in by..(by + g_n).min(H) {
                for x in bx..(bx + g_n).min(MAP_W) {
                    let i = (y * MAP_W + x) as usize;
                    if vg.z_m[i] > 0.0 {
                        let d2 = (x - c.at.0).pow(2) + (y - c.at.1).pow(2);
                        if pick.is_none_or(|p| d2 < p.0) {
                            pick = Some((d2, i));
                        }
                    }
                }
            }
            if let Some((_, i)) = pick {
                let z = vg.z_m[i];
                let h = f64::from(on.maps.head_m[i]);
                w.z_m = z;
                w.head_m = h;
                w.depth_m = (z - h).max(0.0);
                w.spring = on.maps.spring[i];
            }
        }
        out.chem.maps = Some(on.maps.clone());
        Some((out, on))
    }
}

impl Makeup {
    /// GROUND AGREEMENT: the makeup of a bake with the present's table on the voxels' ground (`Bake::on_voxel_ground` of the locked settings `s`): the
    /// one the world's voxels should read, so that the table, its springs and the caves' water stand on the ground the voxels are made of. A bake that cannot
    /// be re-solved (no maps or rock lists) is read as it is.
    pub fn of_bake_on_voxel_ground(b: Bake, s: &crate::world::settings::Settings) -> Makeup {
        match b.on_voxel_ground(s) {
            Some((one, _)) => Makeup::of_bake(one),
            None => Makeup::of_bake(b),
        }
    }
}

// ───────────────────────── bytes ─────────────────────────

pub(super) fn write_rocks(w: &mut W_, rocks: &[GRock]) {
    w.u32(rocks.len() as u32);
    for x in rocks {
        w.0.push(lith_code(x.lith));
        w.f64(x.age_yr);
        w.f64(x.th_m);
        w.f64(x.porosity);
        w.f64(x.log_k_m2);
    }
}

pub(super) fn read_rocks(r: &mut Rd) -> Option<Vec<GRock>> {
    let n = r.u32()? as usize;
    let mut v = Vec::with_capacity(n.min(1 << 16));
    for _ in 0..n {
        let lith = *LITHS.get(r.u8()? as usize)?;
        v.push(GRock { lith, age_yr: r.f64()?, th_m: r.f64()?, porosity: r.f64()?, log_k_m2: r.f64()? });
    }
    Some(v)
}

pub(super) fn write_maps(w: &mut W_, m: &GroundMaps) {
    w.u32(m.z_m.len() as u32);
    for &v in &m.z_m {
        w.0.extend_from_slice(&v.to_le_bytes());
    }
    for arr in [&m.head_m, &m.saturated, &m.spring_m3_yr, &m.coast_m3_yr, &m.recharge_m_yr] {
        for &v in arr.iter() {
            w.0.extend_from_slice(&v.to_le_bytes());
        }
    }
    for &s in &m.spring {
        w.0.push(u8::from(s));
    }
    w.0.push(u8::from(m.converged));
    for v in [m.resid_m, m.imbalance, m.secs, m.max_dev_head_m, m.max_dev_book] {
        w.f64(v);
    }
}

pub(super) fn read_maps(r: &mut Rd) -> Option<GroundMaps> {
    let n = r.u32()? as usize;
    if n > (1 << 24) {
        return None;
    }
    let mut m = GroundMaps::default();
    m.z_m = (0..n).map(|_| r.take::<2>().map(i16::from_le_bytes)).collect::<Option<Vec<_>>>()?;
    let f32s = |r: &mut Rd| -> Option<Vec<f32>> { (0..n).map(|_| r.take::<4>().map(f32::from_le_bytes)).collect() };
    m.head_m = f32s(r)?;
    m.saturated = f32s(r)?;
    m.spring_m3_yr = f32s(r)?;
    m.coast_m3_yr = f32s(r)?;
    m.recharge_m_yr = f32s(r)?;
    m.spring = (0..n).map(|_| r.u8().map(|b| b != 0)).collect::<Option<Vec<_>>>()?;
    m.converged = r.u8()? != 0;
    m.resid_m = r.f64()?;
    m.imbalance = r.f64()?;
    m.secs = r.f64()?;
    m.max_dev_head_m = r.f64()?;
    m.max_dev_book = r.f64()?;
    Some(m)
}

pub(super) type W_ = super::W;
