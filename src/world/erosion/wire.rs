//! The finished lanes, wired into erosion: `mechanics` (the strength of the cover and of each rock), `makeup` (the composition of what
//! erodes and what it is mixed into) and `grain` (the ground's edits, with mass kept exactly). Method and numbers: `docs/WORLD-EROSION.md`
//! section 9.
//!
//! MECHANICS. The cover's friction and cohesion come from the lane's own loose materials (`Props::loose`: sand 34 deg, regolith 37.5 deg;
//! rubble 37.5 deg for what a rock sheds, `Props::rubble`), by grain class: gravel is rubble, sand is sand, fines are regolith
//! (`cover_strength`). Each rock's threshold slope is the lesser of the landscape's (Montgomery 2001's 32 deg, `fine::S_CRIT`) and the friction
//! of its rock mass (Hoek-Brown at `GSI_HILLSLOPE`, `Props::rock_mass`): a strong rock stands to the landscape's threshold, a weak clay-rich
//! one only to its own friction (`rock_s_crit`). The mass's cohesion (MPa) lets it stand to cliffs at the scale of a node, so it is the
//! friction that is the ceiling of a long slope, as for any cohesionless mass on a slope longer than its cohesion's height
//! (`docs/WORLD-EROSION.md` 9).
//!
//! MAKEUP. A composition is a list of mineral and element fractions; `mix_comps` mixes any number by mass (elements and minerals add by
//! kilogram, the density is total mass over total volume: `makeup::mix`). REACT v2: the makeup takes compositions made in play
//! (`Makeup::register_mix`), so a deposit of several rocks' grains is placed as ITS mixture (`deposit_comp`, `mixed_sediment`: the
//! species gained, by their rocks' compositions, in shares of `MIX_QUANTUM`), not the nearest composition the bake holds
//! (`nearest_comp`, kept for a makeup whose ids are spent). `RealmSource::load_wired` tags the patch's rocks by the composition the voxels under each node have
//! (not one per rock), so what erodes carries the composition of the beds it was cut from.
//!
//! GRAIN. `GrainSync` turns the patch's changes into `Grain::mine` / `Grain::place` edits. The two worlds have their own densities (a
//! patch's cover is a mass per node; the store's cells are a composition's density times a volume), so the sync works in MASS: each column's
//! net change since the last sync (cover species and bedrock, whole units of 2^-20 kg) is converted to the store's mass unit and set in whole
//! cells of the edit's resolution, the part that is less than a cell carried to the next sync as an integer (`owed`). So the books are
//! exact: `mined - placed + owed = the patch's net change`, in quarter units of the store's mass, per column and in total, and what the
//! store says it mined and placed is summed from its own `Edited` records.

use super::types::*;
use crate::world::fine;
use crate::world::geology::Rock;
use crate::world::grain::{Grain, Ground, Shape, MASS_PER_KG};
use crate::world::makeup::{Comp, CompId, Makeup, Source};
use crate::world::matter::N_EL;
use crate::world::mechanics::{Mechanics, Props, BULKING_ROCK};
use crate::world::voxel::{Mat, REGOLITH, SAND};

/// judgment: the Geological Strength Index of a rock mass at hillslope scale, 30 ("blocky / disturbed, poor": Hoek's chart), for the friction
/// that bounds a long slope. The mechanics lane's own default for a standing structure is 65 (`collapse::Params::gsi`), which is a rock
/// mass that stands a cave's roof; a hillslope of tens of metres is cut by the joints and weathering that GSI 30 stands for.
pub const GSI_HILLSLOPE: f64 = 30.0;

/// One erosion mass unit in the store's mass units times four (exact: 4096e6 / 2^20 = 3906.25, so a unit is 15,625 quarter store units).
pub const QUARTERS_PER_UNIT: i128 = 15_625;

/// A rock's threshold slope from its composition's mass: the lesser of the landscape's and the rock mass's friction.
pub fn rock_s_crit(props: &Props) -> f64 {
    let rm = props.rock_mass(GSI_HILLSLOPE, 0.0);
    if rm.friction_deg <= 0.0 {
        return fine::S_CRIT;
    }
    fine::S_CRIT.min(rm.friction_deg.to_radians().tan())
}

/// The strength of the cover by grain class, from the mechanics lane's loose materials at a place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoverStrength {
    pub tan_phi: [f64; NC],
    pub cohesion_pa: [f64; NC],
}

/// Gravel is the rock's rubble (`Props::rubble`), sand is the place's sand composition, fines are the place's regolith.
pub fn cover_strength(mech: &Mechanics, mk: &Makeup, mx: f64, my: f64, z: f64, rock_comp: CompId) -> CoverStrength {
    let rubble = mech.props(rock_comp).rubble(BULKING_ROCK);
    let sand = mech.props(mk.comp_at(SAND, mx, my, z, 1.0));
    let soil = mech.props(mk.comp_at(REGOLITH, mx, my, z, 1.0));
    let of = |p: &Props| p.loose.map(|l| (l.repose_deg.to_radians().tan(), l.cohesion)).unwrap_or((fine::S_CRIT, 0.0));
    let (g, s, f) = (of(&rubble), of(sand), of(soil));
    CoverStrength { tan_phi: [g.0, s.0, f.0], cohesion_pa: [g.1, s.1, f.1] }
}

/// The composition standing for a rock over the realm: the mass-weighted mean of its beds (`Source::RealmMean`), else its composition at
/// a place.
pub fn rock_comp(mk: &Makeup, r: Rock, mx: f64, my: f64) -> CompId {
    if let Some(i) = mk.comps.iter().position(|c| c.source == Source::RealmMean(r)) {
        return i as CompId;
    }
    mk.comp_at(crate::world::voxel::rock_mat(r), mx, my, 0.0, 5.0)
}

/// Set the slope params' cover strength from the mechanics lane and, with `rock_thresholds`, each rock's threshold slope. `rocks` is each
/// palette tag's rock (`Loaded::rocks`), `at` a point of the map to read the place's sand and regolith. Returns each tag's threshold slope
/// as the mechanics give it, set or not.
///
/// The realm's fine ground is made at one threshold for every rock (`fine::S_CRIT`, 32 deg), so with `rock_thresholds` a window of weak rock
/// (limestone 24.6 deg, shale 18.4 deg) is over its threshold everywhere at the start and the whole landscape fails to it first: 318 s for
/// 20 kyr on a 2 km window of limestone and shale, against 3.6 s on granite. That is the fine ground not being a fixed point of the live laws
/// (`docs/WORLD-EROSION.md` 8), not a cost of the cascade; the films run with it off.
pub fn wire_mechanics(par: &mut super::engine::Params, patch: &mut Patch, rocks: &[Rock], mk: &Makeup, mech: &Mechanics, at: (f64, f64), rock_thresholds: bool) -> Vec<f64> {
    let mut sc = Vec::new();
    for (t, &r) in rocks.iter().enumerate() {
        if t >= patch.rocks.len() {
            break;
        }
        let id = rock_comp(mk, r, at.0, at.1);
        let s = rock_s_crit(mech.props(id));
        if rock_thresholds {
            patch.rocks[t].s_crit = s;
        }
        sc.push(s);
    }
    let first = rocks.first().map_or(0, |&r| rock_comp(mk, r, at.0, at.1));
    let cs = cover_strength(mech, mk, at.0, at.1, 0.0, first);
    par.slope.tan_phi = cs.tan_phi;
    par.slope.cohesion_pa = cs.cohesion_pa;
    sc
}

// ---------------------------------------------------------------------------------------------------------------------
// the mixer
// ---------------------------------------------------------------------------------------------------------------------

/// The mass-weighted mixture of compositions (`makeup::mix`): elements and minerals add by kilogram (so each sums to one), the glass's
/// and the traces' own element fractions by each part's glass (trace) mass, the bulk density is the total mass over the total volume (the
/// parts' pores included), the porosity the volume-weighted one. Its material is the heaviest part's; its source is a judgment (no
/// chemistry of the seed holds a mixture).
pub fn mix_comps(parts: &[(&Comp, f64)]) -> Comp {
    crate::world::makeup::mix(parts, "erosion mixture")
}

/// judgment: a deposit's mixture is registered in shares of 1/256 of its mass (`Makeup::register_mix`): its elements are the exact
/// mixture's to within half a share of each part (0.2 %), and a window of two or three rocks makes at most a few hundred compositions,
/// not one per column per sync.
pub const MIX_QUANTUM: u32 = 256;

/// The composition a deposit is: the mixture of the species gained (`gained`, whole units of each species, `NSP`) by the composition of
/// each species' rock tag (`comp_of_tag`, a `Loaded::comps` entry), registered in the makeup as made. `None` when nothing was gained or
/// the makeup's ids are spent.
pub fn deposit_comp(mk: &Makeup, gained: &[i64; NSP], comp_of_tag: &dyn Fn(usize) -> CompId) -> Option<CompId> {
    let parts: Vec<(CompId, f64)> = (0..NSP).filter(|&s| gained[s] > 0).map(|s| (comp_of_tag(s / NC), gained[s] as f64)).collect();
    if parts.is_empty() {
        return None;
    }
    mk.register_mix(&parts, MIX_QUANTUM)
}

/// A `GrainSync::apply` sediment: each column's deposit placed as `mat` of its own mixture (`deposit_comp`); `fallback` where there is
/// none (nothing gained in the column since the last sync, or the ids spent).
pub fn mixed_sediment<'a>(mk: &'a Makeup, mat: Mat, comp_of_tag: &'a dyn Fn(usize) -> CompId, fallback: CompId) -> impl Fn(usize, &[i64; NSP]) -> (Mat, CompId) + 'a {
    move |_, gained| (mat, deposit_comp(mk, gained, comp_of_tag).unwrap_or(fallback))
}

/// How far two compositions are: the sum of the differences of their element mass fractions (0 alike, 2 nothing in common).
pub fn comp_distance(a: &Comp, b: &Comp) -> f64 {
    (0..N_EL).map(|e| (a.el[e] - b.el[e]).abs()).sum()
}

/// The composition of the makeup, of the material `mat` (or of any if `None`), nearest to a mixture: the id the store can be given.
pub fn nearest_comp(mk: &Makeup, mixture: &Comp, mat: Option<Mat>) -> (CompId, f64) {
    let mut best = (0 as CompId, f64::INFINITY);
    for (i, c) in mk.comps.iter().enumerate() {
        if mat.is_some_and(|m| c.mat != m) {
            continue;
        }
        let d = comp_distance(mixture, c);
        if d < best.1 {
            best = (i as CompId, d);
        }
    }
    best
}

// ---------------------------------------------------------------------------------------------------------------------
// the grain store
// ---------------------------------------------------------------------------------------------------------------------

/// What one sync did.
#[derive(Clone, Debug, PartialEq)]
pub struct SyncReport {
    /// Columns edited down and up, cells mined and placed.
    pub columns_mined: usize,
    pub columns_placed: usize,
    pub cells_mined: usize,
    pub cells_placed: usize,
    /// What the store says it took out and put in, its mass units (`MASS_PER_KG` to the kg), summed from its own `Edited`.
    pub mined_mass: u128,
    pub placed_mass: u128,
    /// The patch's net change since the last sync, whole units (cover species and bedrock), summed over every column.
    pub patch_net_units: i64,
    /// Mass owed after this sync, quarter store units, summed over columns (what the patch changed that the store has not yet): its
    /// absolute largest over a column is under half a layer of cells.
    pub owed_quarters: i128,
    pub owed_quarters_worst: i128,
    /// The mass owed before this sync, quarter store units, summed over columns.
    pub owed_before_quarters: i128,
    /// The store's revision of coarse cells' estimates in making the detail the edits needed (`Edited::revised`), mass units: with it the
    /// store's own identity, `after = before + revised - mined + placed`, holds over a region that holds the edits.
    pub revised: i128,
    /// The elements of what was placed, kg, by the exact mixture of the species (the patch's books) and by the compositions the store
    /// was given: their summed absolute difference over their sum is `placed_comp_error`.
    pub placed_elements_exact: [f64; N_EL],
    pub placed_elements_given: [f64; N_EL],
}

impl Default for SyncReport {
    fn default() -> SyncReport {
        SyncReport {
            columns_mined: 0,
            columns_placed: 0,
            cells_mined: 0,
            cells_placed: 0,
            mined_mass: 0,
            placed_mass: 0,
            patch_net_units: 0,
            owed_quarters: 0,
            owed_quarters_worst: 0,
            owed_before_quarters: 0,
            revised: 0,
            placed_elements_exact: [0.0; N_EL],
            placed_elements_given: [0.0; N_EL],
        }
    }
}

impl SyncReport {
    /// The identity of the books, in quarter store units, over every column: what the store was given (`placed - mined`) plus what is owed
    /// after, less what was owed before, is the patch's net change: zero, exactly.
    pub fn residual_quarters(&self) -> i128 {
        4 * (self.placed_mass as i128 - self.mined_mass as i128) + self.owed_quarters - self.owed_before_quarters - QUARTERS_PER_UNIT * self.patch_net_units as i128
    }
    pub fn placed_comp_error(&self) -> f64 {
        let num: f64 = (0..N_EL).map(|e| (self.placed_elements_exact[e] - self.placed_elements_given[e]).abs()).sum();
        let den: f64 = self.placed_elements_exact.iter().sum::<f64>().max(1.0e-12);
        num / den
    }
}

/// The patch's changes as grain edits.
pub struct GrainSync {
    /// The edit resolution (a level: cells of `2^res` m).
    pub res: i8,
    /// The patch as it was at the last sync (cover and bedrock mass), and what the store has been given for each column's top: the
    /// height it was left at.
    before_cov: Vec<i64>,
    before_bed: Vec<i64>,
    top_z: Vec<f64>,
    /// Quarter store units the patch has changed in each column that the store has not: the sync's carry.
    owed: Vec<i128>,
}

impl GrainSync {
    /// Start from the patch as it stands: the store is taken to hold that ground.
    pub fn new(p: &Patch, res: i8) -> GrainSync {
        GrainSync { res, before_cov: p.cov.clone(), before_bed: p.bed_units.clone(), top_z: p.surfaces().to_vec(), owed: vec![0; p.len()] }
    }

    /// The mass owed in a column, quarter store units (positive: the patch has gained mass the store has not been given).
    pub fn owed(&self, k: usize) -> i128 {
        self.owed[k]
    }

    /// Hand the patch's changes since the last sync to the store. `sediment(k, species_gained)` gives the (material, composition) the
    /// deposit in column `k` is placed as; `comp_el_of_tag(t)` the element fractions of palette tag `t` (for the exact books of what was
    /// placed). Columns that changed by less than a cell's mass wait (their change is carried).
    pub fn apply<G: Ground>(&mut self, grain: &mut Grain<G>, p: &Patch, sediment: &dyn Fn(usize, &[i64; NSP]) -> (Mat, CompId), el_of_tag: &dyn Fn(usize) -> [f64; N_EL]) -> SyncReport {
        let mut rep = SyncReport::default();
        let e = (2.0f64).powi(i32::from(self.res));
        let area = p.cell_area();
        let half = p.dx / 2.0;
        rep.owed_before_quarters = self.owed.iter().sum();
        for k in 0..p.len() {
            // the patch's change in this column since the last sync: cover species and bedrock, whole units
            let mut net = p.bed_units[k] - self.before_bed[k];
            let mut gained = [0i64; NSP];
            for s in 0..NSP {
                let d = p.cov[k * NSP + s] - self.before_cov[k * NSP + s];
                net += d;
                if d > 0 {
                    gained[s] = d;
                }
            }
            rep.patch_net_units += net;
            if net == 0 && self.owed[k] == 0 {
                continue;
            }
            self.before_bed[k] = p.bed_units[k];
            self.before_cov[k * NSP..(k + 1) * NSP].copy_from_slice(&p.cov[k * NSP..(k + 1) * NSP]);
            // the mass the store is owed in this column, quarter store units (positive: put cells in)
            let want4 = self.owed[k] + QUARTERS_PER_UNIT * net as i128;
            let (mx, my) = p.xy(k);
            let (lo, hi) = ([mx - half, my - half], [mx + half, my + half]);
            let mut got4 = 0i128;
            // whole layers, again and again until what is left to do is under half a layer of what is there: the first estimate of a layer's
            // weight is the patch's own top (the cover's mass over its thickness, else the bedrock's density), later ones are what the store
            // actually took (its top is a regolith over a rock, and a layer of one weighs another)
            let mut mined_layer_kg: Option<f64> = None;
            for _ in 0..8 {
                let rem4 = want4 - got4;
                if rem4 > 0 {
                    // deposit: layers of the sediment's composition, as many as the mass fills
                    let (mat, comp) = sediment(k, &gained);
                    let rho = grain.makeup().comp(comp).density.max(1.0);
                    let layer_kg = rho * area * e;
                    let n = ((rem4 as f64 / 4.0 / MASS_PER_KG) / layer_kg).round() as i64;
                    if n <= 0 {
                        break;
                    }
                    let z0 = self.top_z[k];
                    let ed = grain.place(Shape::Box { lo: [lo[0], lo[1], z0], hi: [hi[0], hi[1], z0 + n as f64 * e] }, self.res, mat, comp, true);
                    rep.placed_mass += ed.placed_mass;
                    rep.mined_mass += ed.removed.mass;
                    rep.revised += ed.revised;
                    got4 += 4 * (ed.placed_mass as i128 - ed.removed.mass as i128);
                    self.top_z[k] = z0 + n as f64 * e;
                    rep.columns_placed += 1;
                    rep.cells_placed += ed.cells;
                    // the exact books of what was placed: the species gained, by the elements of their rocks; and as given
                    let g_tot: f64 = gained.iter().sum::<i64>() as f64;
                    if g_tot > 0.0 {
                        let kg = ed.placed_mass as f64 / MASS_PER_KG;
                        for s in 0..NSP {
                            if gained[s] > 0 {
                                let el = el_of_tag(s / NC);
                                for x in 0..N_EL {
                                    rep.placed_elements_exact[x] += el[x] * kg * gained[s] as f64 / g_tot;
                                }
                            }
                        }
                        let c = grain.makeup().comp(comp);
                        for x in 0..N_EL {
                            rep.placed_elements_given[x] += c.el[x] * kg;
                        }
                    }
                } else if rem4 < 0 {
                    // erosion: layers off the top until the mass taken is as near the mass lost as whole layers come
                    let z0 = self.top_z[k];
                    let layer_kg = mined_layer_kg.unwrap_or_else(|| {
                        let h = p.thickness(k);
                        let rho = if h > 0.0 { p.cover_units(k) as f64 * UNIT_KG / (h * area) } else { p.rocks.get(p.rock[k] as usize).map_or(2650.0, |r| r.density) };
                        rho.max(1.0) * area * e
                    });
                    let n = (((-rem4) as f64 / 4.0 / MASS_PER_KG) / layer_kg).round() as i64;
                    if n <= 0 {
                        break;
                    }
                    let ed = grain.mine(Shape::Box { lo: [lo[0], lo[1], z0 - n as f64 * e], hi: [hi[0], hi[1], z0] }, self.res);
                    rep.mined_mass += ed.removed.mass;
                    rep.placed_mass += ed.placed_mass;
                    rep.revised += ed.revised;
                    got4 += 4 * (ed.placed_mass as i128 - ed.removed.mass as i128);
                    self.top_z[k] = z0 - n as f64 * e;
                    rep.columns_mined += 1;
                    rep.cells_mined += ed.cells;
                    let took = (ed.removed.mass as f64 - ed.placed_mass as f64) / MASS_PER_KG / n as f64;
                    mined_layer_kg = Some(if took > 1.0 { took } else { layer_kg });
                } else {
                    break;
                }
            }
            self.owed[k] = want4 - got4;
        }
        for k in 0..p.len() {
            rep.owed_quarters += self.owed[k];
            rep.owed_quarters_worst = rep.owed_quarters_worst.max(self.owed[k].abs());
        }
        rep
    }
}
