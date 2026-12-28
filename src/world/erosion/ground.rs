//! The ground erosion acts on, and what it hands back.
//!
//! Erosion never reaches into the world: it works on a `Patch` (a raster window of the ground with its cover and rocks) that a
//! `GroundSource` fills, and it gives back what changed (`Overlay`, or the patch itself). Three small interfaces say what the
//! lanes it will meet need to provide:
//!
//!  * `GroundSource::load` makes a patch from a window of a world: heights, the rock under each node (and its composition),
//!    the loose cover, and the forcing (`Climate`): the realm's `RealmSource` does it today from `Voxels` (the fine ground, the
//!    beaches, the regolith and `rock_at`), the settings (rain, wind, warmth, uplift) and, if given, the makeup.
//!  * `Forcing::update` is called each step with the patch and the years: the liquid lane writes the runoff or the discharge it
//!    computed (`Climate::q_override`), the atmos lane the wind and the rain, the mechanics lane the cover's strength.
//!  * `Overlay` is the edit layer for the voxels: the patch's surface, bedrock and cover per column, `Overlay::apply_chunk`
//!    rewrites a `voxel::Chunk` where the ground has changed, and `Overlay::elements_kg` gives the composition of what lies loose.
//!
//! The grain store's hookup is the `Overlay`'s columns turned into `Grain::mine`/`place` edits (one per column that changed,
//! with a `CompId` for each cover mixture): `docs/WORLD-EROSION.md` says what the grain lane must give (a composition mixer).

use super::engine::Climate;
use super::fluvial;
use super::types::*;
use crate::world::chem::river::{Lith, Set as RiverSet};
use crate::world::fine;
use crate::world::geology::{Rock, ROCKS, W, H};
use crate::world::makeup::{CompId, Makeup};
use crate::world::matter::N_EL;
use crate::world::voxel::{self, Chunk, Mat, Voxels, AIR, REGOLITH};

/// A tag for a rock with a composition, named by both (the same rock over another composition is another tag); `prod` replaces the rock's
/// grain classes where given (the sand and the regolith as tags of their own).
fn tag_with(p: &mut Patch, tags: &mut Vec<Rock>, comps: &mut Vec<CompId>, rock: Rock, comp: CompId, name: String, prod: Option<[f64; NC]>) -> usize {
    let mut info = rock_info(rock);
    info.name = name;
    if let Some(pr) = prod {
        info.prod = pr;
    }
    let t = p.rock_tag(&info) as usize;
    if t >= tags.len() {
        tags.resize(t + 1, rock);
        comps.resize(t + 1, comp);
    }
    t
}

/// A tag's loose cover has the density of the world's regolith (gravel, fines) and sand, once.
fn loose_bulk(p: &mut Patch, done: &mut Vec<bool>, tag: usize, mk: &Makeup, regolith: CompId, sand: CompId) {
    if tag >= done.len() {
        done.resize(tag + 1, false);
    }
    if done[tag] {
        return;
    }
    done[tag] = true;
    let (rho_r, rho_s) = (mk.comp(regolith).density, mk.comp(sand).density);
    for (c, rho) in [(GRAVEL, rho_r), (SAND, rho_s), (FINES, rho_r)] {
        p.set_bulk_density(tag * NC + c, rho);
    }
}

/// A window of a world: map metres of its north-west corner, nodes each way, spacing in m.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Window {
    pub x0: f64,
    pub y0: f64,
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
}

/// What a world gives to erosion.
pub struct Loaded {
    pub patch: Patch,
    pub climate: Climate,
    /// Each rock tag's `Rock`, for putting compositions back.
    pub rocks: Vec<Rock>,
    /// Each tag's composition in the makeup, where the patch was loaded wired (`RealmSource::load_wired`): the composition the voxels of
    /// that rock have under the nodes it is tagged on (empty otherwise).
    pub comps: Vec<CompId>,
}

pub trait GroundSource {
    fn load(&self, win: &Window) -> Loaded;
}

/// A hook that sets the forcing each step (the liquid lane's discharge, the atmos lane's wind and rain).
pub trait Forcing {
    fn update(&mut self, patch: &Patch, years: f64, climate: &mut Climate);
}

/// judgment: what each rock sheds, by class (gravel, sand, fines). The realm's makeup holds a grain size for every bed
/// (`BedRec::grain_log2_um`); until the makeup is read here these are by what the rock is made of: coarse crystalline rocks
/// weather to their own sand (grus), fine-grained ones to fines, a sandstone to its sand, a mudstone to mud.
pub fn rock_prod(r: Rock) -> [f64; NC] {
    match r {
        Rock::Granite | Rock::Gneiss | Rock::Schist => [0.15, 0.55, 0.30],
        Rock::Quartzite => [0.40, 0.50, 0.10],
        Rock::Basalt | Rock::Seafloor => [0.30, 0.25, 0.45],
        Rock::Tuff => [0.10, 0.30, 0.60],
        Rock::Sandstone => [0.05, 0.90, 0.05],
        Rock::Shale | Rock::Slate => [0.05, 0.05, 0.90],
        Rock::Breccia => [0.50, 0.30, 0.20],
        Rock::Ironstone => [0.30, 0.30, 0.40],
        Rock::Limestone | Rock::Chalk | Rock::Marble | Rock::Salt => [0.0, 0.0, 1.0],
        Rock::Peat | Rock::Coal => [0.0, 0.10, 0.90],
    }
}

/// The world's rock as erosion's: density, K by the river law's class, what it sheds, how it dissolves, how the sea cuts it.
pub fn rock_info(r: Rock) -> RockInfo {
    let set = RiverSet::default();
    let lith = fine::lith(r);
    let (solute, residue) = match r {
        // judgment: the insoluble residue of an impure carbonate (clay, silt), 3 %
        Rock::Limestone | Rock::Chalk | Rock::Marble => (Solute::Carbonate, 0.03),
        // halite's solubility, CRC: 360 kg/m3 (judgment: for every salt)
        Rock::Salt => (Solute::Evaporite { c_sat_kg_m3: 360.0 }, 0.02),
        _ => (Solute::None, 0.0),
    };
    // West, Galy & Bickle 2005: silicate cations are 8 % of total denudation (A = 0.08, `denude::WEST_A`); judgment: taken as the
    // share of a silicate rock's weathered mass that dissolves; 0.02 for the quartz-rich, none for the organic
    let weather_diss = match r {
        Rock::Granite | Rock::Gneiss | Rock::Schist | Rock::Basalt | Rock::Seafloor | Rock::Tuff | Rock::Slate | Rock::Shale | Rock::Breccia => crate::world::chem::denude::WEST_A,
        Rock::Sandstone | Rock::Quartzite | Rock::Ironstone => 0.02,
        _ => 0.0,
    };
    // Premaillon et al. 2018's field medians by strength: hard 0.029, medium 0.10, weak 0.23 m/yr (judgment: which rock is which)
    let wave_m_yr = match r {
        Rock::Granite | Rock::Gneiss | Rock::Schist | Rock::Basalt | Rock::Seafloor | Rock::Quartzite | Rock::Marble | Rock::Slate | Rock::Ironstone => 0.029,
        Rock::Limestone | Rock::Sandstone | Rock::Breccia => 0.10,
        Rock::Shale | Rock::Chalk | Rock::Tuff | Rock::Coal | Rock::Peat | Rock::Salt => 0.23,
    };
    RockInfo { name: r.name().to_string(), density: r.density() as f64, lith, k: set.k[lith as usize], prod: rock_prod(r), solute, residue, weather_diss, s_crit: fine::S_CRIT, wave_m_yr }
}

/// Put `thickness_m` of cover of one rock's species into a node (mass by the classes' bulk densities, so the height is as given).
pub fn fill_cover(p: &mut Patch, k: usize, tag: usize, thickness_m: f64) {
    if thickness_m <= 0.0 {
        return;
    }
    let prod = p.rocks[tag].prod;
    // thickness = M x sum_c f_c inv_bulk_c  =>  M
    let per_unit: f64 = (0..NC).map(|c| prod[c] * p.inv_bulk(tag * NC + c)).sum();
    let total = (thickness_m / per_unit).round() as i64;
    let mut parts = [0i64; NC];
    split_units(total, &prod, &mut parts);
    for c in 0..NC {
        if parts[c] > 0 {
            p.put(k, tag * NC + c, parts[c]);
        }
    }
}

/// Put sand (one rock's) of the given thickness in a node.
pub fn fill_sand(p: &mut Patch, k: usize, tag: usize, thickness_m: f64) {
    if thickness_m <= 0.0 {
        return;
    }
    let units = (thickness_m / p.inv_bulk(tag * NC + SAND)).round() as i64;
    p.put(k, tag * NC + SAND, units);
}

/// The realm: the fine ground and its beaches (`Voxels::with_fine`), the settings' climate.
pub struct RealmSource<'a> {
    pub v: &'a Voxels,
    /// The soil air's CO2, atm (seed 22's present: 2.5e-4, `realm-22.json` p_co2_ppm_end 252 ppm).
    pub co2_atm: f64,
}

impl GroundSource for RealmSource<'_> {
    fn load(&self, win: &Window) -> Loaded {
        self.load_inner(win, None)
    }
}

impl RealmSource<'_> {
    /// Load wired to the makeup: each palette tag is a rock AS THE VOXELS HAVE IT at the node (its composition, `Makeup::at_voxel` under the
    /// bedrock), so what erodes carries the composition of the beds it was cut from; the sand and the regolith are tags of their own, with
    /// the compositions of the column's sand and regolith, and every species' bulk density is its loose material's (the world's own
    /// densities, so a height and a mass agree with the grain store's cells). The mechanics lane then sets the strengths (`wire::wire_mechanics`).
    pub fn load_wired(&self, win: &Window, mk: &Makeup) -> Loaded {
        self.load_inner(win, Some(mk))
    }

    fn load_inner(&self, win: &Window, mk: Option<&Makeup>) -> Loaded {
        let v = self.v;
        let s = &v.s;
        let (nx, ny) = (win.nx, win.ny);
        let mut p = Patch::new(nx, ny, win.dx, win.x0, win.y0);
        let n = p.len();
        let g = crate::world::mechanics::world_gravity(s);
        let mut cl = Climate::uniform(n, g, 0.0, 283.0);
        let mut tags: Vec<Rock> = Vec::new();
        let mut comps: Vec<CompId> = Vec::new();
        let mut bulk_done: Vec<bool> = Vec::new();
        let mut seen: std::collections::HashMap<(i32, i32, usize), (CompId, CompId, CompId)> = std::collections::HashMap::new();
        // the wind's way (`ecology::Air::from`: 0 from the west to the east, 1 the reverse, 2 north to south, 3 the reverse)
        cl.wind_dir = match s.air.from {
            0 => 0.0,
            1 => std::f64::consts::PI,
            2 => std::f64::consts::FRAC_PI_2,
            _ => -std::f64::consts::FRAC_PI_2,
        };
        // the air: its weight in thousandths of ours, at the cell's warmth (judgment: an ideal gas at our pressure x that)
        let air_w = f64::from(s.world.air) / 1000.0;
        cl.co2_atm = self.co2_atm;
        p.sea_m = 0.0;
        for j in 0..ny {
            for i in 0..nx {
                let k = j * nx + i;
                let (mx, my) = p.xy(k);
                let (ground, sand) = v.ground_and_sand(mx, my);
                let soil = if sand <= 0.0 { v.regolith_m(mx, my) } else { 0.0 };
                let zb = ground - sand - soil;
                let rock = v.rock_at(mx, my, zb - 0.5);
                match mk {
                    None => {
                        let tag = match tags.iter().position(|&r| r == rock) {
                            Some(t) => t,
                            None => tag_with(&mut p, &mut tags, &mut comps, rock, 0, rock.name().to_string(), None),
                        };
                        p.zb[k] = zb;
                        p.rock[k] = tag as u8;
                        fill_cover(&mut p, k, tag, soil);
                        fill_sand(&mut p, k, tag, sand);
                    }
                    Some(m) => {
                        // the bed as the voxels have it under the node, and the sand and the soil as the column has them (one reading a
                        // world cell and rock: the chemistry's columns are not finer than that, and a voxel's column costs milliseconds)
                        let key = ((mx / voxel::CELL_M).floor() as i32, (my / voxel::CELL_M).floor() as i32, ROCKS.iter().position(|&x| x == rock).unwrap_or(0));
                        let (id, rid, sid) = *seen.entry(key).or_insert_with(|| (m.at_voxel(v, mx, my, zb - 0.5), m.comp_at(REGOLITH, mx, my, ground, 1.0), m.comp_at(voxel::SAND, mx, my, ground, 1.0)));
                        let tag = tag_with(&mut p, &mut tags, &mut comps, rock, id, format!("{}#{}", rock.name(), id), None);
                        loose_bulk(&mut p, &mut bulk_done, tag, m, rid, sid);
                        p.zb[k] = zb;
                        p.rock[k] = tag as u8;
                        if sand > 0.0 {
                            let st = tag_with(&mut p, &mut tags, &mut comps, rock, sid, format!("sand#{sid}"), Some([0.0, 1.0, 0.0]));
                            loose_bulk(&mut p, &mut bulk_done, st, m, rid, sid);
                            fill_sand(&mut p, k, st, sand);
                        }
                        if soil > 0.0 {
                            let rt = tag_with(&mut p, &mut tags, &mut comps, rock, rid, format!("regolith#{rid}"), Some(rock_prod(rock)));
                            loose_bulk(&mut p, &mut bulk_done, rt, m, rid, sid);
                            fill_cover(&mut p, k, rt, soil);
                        }
                    }
                }
                // the world's cells are 1 km and each holds one number: laid between the cell centres (bilinear) so a wind or a rain
                // does not change in a step at a cell's edge (a step in the wind is a heap of sand where it drops)
                let (fx, fy) = (mx / voxel::CELL_M - 0.5, my / voxel::CELL_M - 0.5);
                let (ax, ay) = (fx.floor(), fy.floor());
                let (tx, ty) = (fx - ax, fy - ay);
                let (mut ru, mut tk, mut sw, mut wd) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
                for (ox, oy, w) in [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)] {
                    let c = s.cell((ax as i32 + ox).clamp(0, W - 1), (ay as i32 + oy).clamp(0, H - 1));
                    ru += w * f64::from((i32::from(c.rain) - i32::from(c.drunk)).max(0));
                    tk += w * f64::from(c.warm);
                    sw += w * f64::from(c.swing);
                    wd += w * f64::from(c.wind);
                }
                cl.runoff_m_s[k] = ru / 1000.0 / YEAR_S;
                cl.temp_k[k] = 273.15 + tk / 10.0;
                cl.swing_k[k] = sw / 10.0;
                cl.u10[k] = wd / 10.0;
                cl.uplift_m_yr[k] = fine::smooth_cells(&|x, y| fine::uplift(s, x, y), mx, my).max(0.0);
            }
        }
        // the air's density at the patch's mean warmth
        let mean_t = cl.temp_k.iter().sum::<f64>() / n as f64;
        cl.air_density = 1.2 * air_w * 288.15 / mean_t;
        p.refresh();
        p.start_books();
        let comps = if mk.is_some() { comps } else { Vec::new() };
        Loaded { patch: p, climate: cl, rocks: tags, comps }
    }
}

/// What a patch changed, kept as columns: the voxels' edit layer.
#[derive(Clone, Debug)]
pub struct Overlay {
    pub win: Window,
    /// The surface now and the bedrock's top, m; the sand's share of the cover by volume.
    pub surface: Vec<f32>,
    pub bedrock: Vec<f32>,
    pub sand_share: Vec<f32>,
    pub changed: Vec<bool>,
}

impl Overlay {
    /// The patch against a world: where the surface moved by more than `tol_m` from the world's own ground.
    pub fn of(p: &Patch, v: &Voxels, tol_m: f64) -> Overlay {
        let n = p.len();
        let mut o = Overlay { win: Window { x0: p.x0, y0: p.y0, nx: p.nx, ny: p.ny, dx: p.dx }, surface: vec![0.0; n], bedrock: vec![0.0; n], sand_share: vec![0.0; n], changed: vec![false; n] };
        for k in 0..n {
            let (mx, my) = p.xy(k);
            let base = v.ground_m(mx, my);
            o.surface[k] = p.surface(k) as f32;
            o.bedrock[k] = p.zb[k] as f32;
            let tot = p.cover_units(k);
            let mut sand_vol = 0.0;
            let mut vol = 0.0;
            for s in 0..NSP {
                let vv = p.cov[k * NSP + s] as f64 * p.inv_bulk(s);
                vol += vv;
                if s % NC == SAND {
                    sand_vol += vv;
                }
            }
            o.sand_share[k] = if tot > 0 { (sand_vol / vol) as f32 } else { 0.0 };
            o.changed[k] = (p.surface(k) - base).abs() > tol_m;
        }
        o
    }

    fn node_of(&self, mx: f64, my: f64) -> Option<usize> {
        let (i, j) = (((mx - self.win.x0) / self.win.dx).round(), ((my - self.win.y0) / self.win.dx).round());
        if i < 0.0 || j < 0.0 || i >= self.win.nx as f64 || j >= self.win.ny as f64 {
            return None;
        }
        Some(j as usize * self.win.nx + i as usize)
    }

    /// What fills a voxel's middle at map metres and height `z` where the ground has changed, else None (the world's own).
    pub fn mat_at(&self, v: &Voxels, mx: f64, my: f64, z: f64) -> Option<Mat> {
        let k = self.node_of(mx, my)?;
        if !self.changed[k] {
            return None;
        }
        let (zs, zb) = (f64::from(self.surface[k]), f64::from(self.bedrock[k]));
        let col = v.column(mx, my, true);
        if z > zs {
            // over the ground: the world's water where it stands over the new ground, else air
            return Some(if z <= col.water_top { col.water_mat } else { AIR });
        }
        if z > zb {
            return Some(if self.sand_share[k] >= 0.5 { voxel::SAND } else { REGOLITH });
        }
        // rock: the world's own where the world had ground there (caves, its beds), else the rock the bed continues in
        Some(if z <= col.ground { v.mat_in(&col, z) } else { voxel::rock_mat(v.rock_at(mx, my, z)) })
    }

    /// Rewrite a chunk where the ground has changed.
    pub fn apply_chunk(&self, v: &Voxels, ch: &mut Chunk) -> usize {
        let n = voxel::CHUNK as i32;
        let vm = v.spec.vox_m;
        let mut changed = 0;
        for ly in 0..n {
            for lx in 0..n {
                let (x, y) = (ch.at.0 * n + lx, ch.at.1 * n + ly);
                let (mx, my, _) = v.metres(x, y, 0);
                let Some(k) = self.node_of(mx, my) else { continue };
                if !self.changed[k] {
                    continue;
                }
                for lz in 0..n {
                    let (_, _, z) = v.metres(x, y, ch.at.2 * n + lz);
                    if let Some(m) = self.mat_at(v, mx, my, z) {
                        let ix = ((lz as usize) * voxel::CHUNK + ly as usize) * voxel::CHUNK + lx as usize;
                        if ch.mats[ix] != m {
                            ch.mats[ix] = m;
                            changed += 1;
                        }
                    }
                }
                let _ = vm;
            }
        }
        changed
    }
}

impl Patch {
    /// Kilograms of each element the cover holds, given each rock tag's element fractions (the makeup's composition of the rock).
    pub fn elements_kg(&self, el_of_tag: &dyn Fn(usize) -> [f64; N_EL]) -> [f64; N_EL] {
        let b = self.balance();
        let mut out = [0.0; N_EL];
        for (r, &units) in b.cover.iter().enumerate() {
            if units == 0 {
                continue;
            }
            let el = el_of_tag(r);
            for e in 0..N_EL {
                out[e] += el[e] * units as f64 * UNIT_KG;
            }
        }
        out
    }

    /// Kilograms of each element that went into solution (the solutes counted), by the same fractions.
    pub fn dissolved_elements_kg(&self, el_of_tag: &dyn Fn(usize) -> [f64; N_EL]) -> [f64; N_EL] {
        let mut out = [0.0; N_EL];
        for r in 0..NR {
            let u = self.books.dissolved[r];
            if u == 0 {
                continue;
            }
            let el = el_of_tag(r);
            for e in 0..N_EL {
                out[e] += el[e] * u as f64 * UNIT_KG;
            }
        }
        out
    }
}

/// The element fractions of each rock tag from the makeup's realm mean of the rock (`Makeup::comp_at` for a point of the rock).
pub fn makeup_elements(mk: &Makeup, rocks: &[Rock], mx: f64, my: f64, z: f64) -> impl Fn(usize) -> [f64; N_EL] {
    let els: Vec<[f64; N_EL]> = rocks
        .iter()
        .map(|&r| {
            let id: CompId = mk.comp_at(voxel::rock_mat(r), mx, my, z, 5.0);
            mk.comp(id).el
        })
        .collect();
    move |t| els.get(t).copied().unwrap_or([0.0; N_EL])
}

/// All 18 rocks' info (for tests and the doc's table).
pub fn all_rock_info() -> Vec<RockInfo> {
    ROCKS.iter().map(|&r| rock_info(r)).collect()
}

/// A discharge for a Lith, for a check.
pub fn k_of(l: Lith) -> f64 {
    RiverSet::default().k[l as usize]
}

/// The hydraulic anchor (for the doc): the discharge that makes the world's reference channel.
pub fn anchor() -> (f64, f64, f64) {
    (fluvial::Q_ANCHOR, fluvial::W_ANCHOR, fluvial::H_ANCHOR)
}
