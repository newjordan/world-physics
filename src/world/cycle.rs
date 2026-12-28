//! LIVE CYCLE: the water and the heat of a young island closed on themselves at the voxel scale, live, in one loop.
//!
//! Lava from the island's own eruption runs into the sea (`liquid`), boils it, the steam rises through the liquid's own air
//! (`liquid::gas`, standing in the weather's own air layer by layer), condenses into the laze plume and rains part of itself back;
//! the rest leaves the box into the realm's weather (`atmos`, `Atmos::from_below`), which carries, condenses and rains it; the
//! weather's rain falls back into the box (the ground's `RainIn`), soaks into the rock (`liquid::ground`) or runs over it to the
//! sea; the boiled sea water leaves its salts on the lava and its chloride to the air (`react`). Every exchange is booked: water
//! to the gram (milligram in the air), the elements to the mole, the heat by path in joules. Method, sources and numbers:
//! docs/WORLD-CYCLE.md.
//!
//! A tick (`Cycle::tick`) runs, in this order:
//! 1. the wire (`react::wire::Wire::tick`): the ground's water, the liquid (its lava, water, steam and air), the chemistry, with the
//!    rain that fell since the last tick (`Fall`: the plume's own rain where it landed, the weather's over the region);
//! 2. what the boiling left (`Cycle::salts`): where sea water boiled to dryness its solutes stay as a crust on the lava
//!    (`React::pore_salts`), and of the crust's chloride the share the measured plumes carry goes to the air as HCl;
//! 3. the plume's rain (`Cycle::plume_rain`): mist past the warm-rain threshold grows into drops (WRF's Kessler law, the weather's
//!    own source) that fall at their speed, drifting with the wind, onto the region (next tick's `Fall`) or beyond it;
//! 4. every `air_every_s`: the vapour and mist that left the box go to the weather's cells over it (`Atmos::from_below`), the
//!    weather steps (and its twin, the same weather without the hand-over: the steam's own effect on the weather is their
//!    difference), and the weather's rain over the region since the last exchange is taken from the weather (out of its land
//!    bucket, `Atmos::drain_soil`; over its sea the rain has already left its books) for the next ticks' `Fall`.

use std::collections::BTreeMap;

use crate::world::atmos::Atmos;
use crate::world::liquid::ground::{AtmosRunoff, RainIn};
use crate::world::liquid::{props, Kind, Liquids, Set};
use crate::world::matter::{El, N_EL};
use crate::world::react::book::{aw, m_h2o, WaterBook};
use crate::world::matter::ELS;
use crate::world::react::wire::Wire;

/// Warm rain: cloud water turns to rain at C1 per second over the threshold C2 (WRF's Kessler scheme, `module_mp_kessler.F`: "c1 = .001",
/// "c2 = .001" kg/kg, `factorn*c1*dt*amax1(qc-c2,0.)`; source notes: atmos-thermo.md B). The threshold is held in density, as the
/// weather holds it (judgment there: this world's air is 2.4 times Earth's, and a drop's growth goes with the water per volume): 1.2 g/m3,
/// WRF's 0.001 kg/kg at Earth's 1.2 kg/m3. Unlike the weather's (lowered to 0.5 g/m3 for its kilometre cells' means) the box's cells
/// are metres, so WRF's own threshold stands.
pub const KESSLER_C1: f64 = 1.0e-3;
pub const KESSLER_LWC: f64 = 1.2e-3;
/// Rain's fall speed, m/s: `36.34 (1e-3 rho q_r)^0.1364 (rho_0 / rho)^0.5` (WRF Kessler, the same file; the weather's `phys` uses it, capped
/// at 15 m/s), with rho_0 Earth's air at the ground, 1.2 kg/m3 (the weather's `RHO_FALL_REF`).
pub const VT_A: f64 = 36.34;
pub const VT_B: f64 = 0.1364;
pub const RHO_FALL_REF: f64 = 1.2;

/// The rain that falls on the region over the next tick (`RainIn`): grams per column (the plume's own rain where it landed) over the tick's
/// seconds, and the weather's rain over the region, kg/m2/s.
#[derive(Clone, Debug, Default)]
pub struct Fall {
    pub x0: f64,
    pub y0: f64,
    pub h: f64,
    pub nx: usize,
    pub ny: usize,
    pub dt: f64,
    pub g_col: Vec<i64>,
    pub rate: f64,
}

impl Default for Books {
    fn default() -> Books {
        Books {
            lava_in_g: 0,
            lava_in_j: 0.0,
            steam_made_g: 0,
            steam_dry_g: 0,
            boil_moment: [0.0; 3],
            boil_band_g: [0; 8],
            plume_rain_g: 0,
            plume_rain_region_g: 0,
            plume_rain_beyond_g: 0,
            rain_mist_drop_mg: 0,
            to_air_mg: 0,
            to_air_owed_mg: BTreeMap::new(),
            air_rain_kg: 0.0,
            air_rain_handed_g: 0.0,
            rain_handed_g: 0.0,
            crust_mol: [0; N_EL],
            crust_back_mol: [0; N_EL],
            crust_at: BTreeMap::new(),
            crust_mg_at: BTreeMap::new(),
            crust_laid_mg: 0,
            crust_back_mg: 0,
            hcl_mol: 0,
            hcl_owed: 0.0,
            hcl_back_steam: 0.0,
            hcl_back_eq: 0.0,
            hcl_room: 0.0,
            salt_carry: [0.0; N_EL],
            hcl_carry: 0.0,
            rain_carry: Vec::new(),
            to_air_latent_j: 0.0,
        }
    }
}

impl RainIn for Fall {
    fn water_kg_m2_s(&self, x: f64, y: f64) -> f64 {
        let (i, j) = (((x - self.x0) / self.h).floor(), ((y - self.y0) / self.h).floor());
        let own = if i >= 0.0 && j >= 0.0 && (i as usize) < self.nx && (j as usize) < self.ny && self.dt > 0.0 {
            self.g_col[j as usize * self.nx + i as usize] as f64 / 1000.0 / (self.h * self.h) / self.dt
        } else {
            0.0
        };
        own + self.rate
    }
}

/// The cycle's own books (grams, milligrams, moles, joules): what crossed between the parts.
#[derive(Clone, Debug)]
pub struct Books {
    /// Lava put in by the sources, grams, and its enthalpy (`props::lava_enthalpy` at the source's temperature and its equilibrium crystals, as the
    /// liquid gives a source's lava), J.
    pub lava_in_g: i64,
    pub lava_in_j: f64,
    /// Water boiled where lava met it (every boiling, `Liquids::boil_log`), grams; of it in cells it left dry.
    pub steam_made_g: i64,
    pub steam_dry_g: i64,
    /// Where it boiled: the grams times each cell's index along x, y, z (their sums), for the entry's middle.
    pub boil_moment: [f64; 3],
    /// LIVE CYCLE v5: the steam made (g) by the water depth band of the cell it boiled in (`Region::depth_band`).
    pub boil_band_g: [i64; 8],
    /// Mist turned to rain in the box (taken out of the liquid's air, `Liquids::take_mist`), grams; of it, what landed on the region (handed to
    /// the ground's `RainIn`) and what fell beyond the box (onto the realm's ground and sea round it).
    pub plume_rain_g: i64,
    pub plume_rain_region_g: i64,
    pub plume_rain_beyond_g: i64,
    /// The mist the box's air lost to the plume's rain, by its own totals before and after (mg): a check on `plume_rain_g`.
    pub rain_mist_drop_mg: i64,
    /// Vapour and mist handed to the weather (`Atmos::from_below`), mg; still owed per weather cell (a cell's net was under nought), mg.
    pub to_air_mg: i64,
    pub to_air_owed_mg: BTreeMap<usize, i64>,
    /// The weather's rain over the region taken from it (its land bucket or its sea's share), kg, and handed to the region as rain, grams.
    pub air_rain_kg: f64,
    pub air_rain_handed_g: f64,
    /// Rain handed to the region in all (the plume's and the weather's), grams (the ground books what fell, to its sub-gram carry per column).
    pub rain_handed_g: f64,
    /// Salt the boiling left: moles of each element laid as crust on the lava (sea water boiled to dryness), and of the crust's chloride, the
    /// moles sent to the air as HCl (with the hydrogen of the water that hydrolysed it).
    pub crust_mol: [i64; N_EL],
    /// Of that crust, what the sea took back where it flooded the cell again (`Cycle::salts`), mol per element.
    pub crust_back_mol: [i64; N_EL],
    /// The crust the cycle has laid and not given back, per cell (its share of `React::pore_salts` there).
    pub crust_at: BTreeMap<[i32; 3], [i64; N_EL]>,
    /// LIVE CYCLE v2: the liquid's crust per cell, mg (its `crust_log` read back), and the mg laid and dissolved again in all.
    pub crust_mg_at: BTreeMap<[i32; 3], i64>,
    pub crust_laid_mg: i64,
    pub crust_back_mg: i64,
    pub hcl_mol: i64,
    /// LIVE CYCLE v5 (`Cycle::hcl_steam`, `hcl_eq_k`): the HCl the crust's hydrolysis owed (2 per Mg laid, `hcl_share`), and what was kept
    /// back as MgCl2 unhydrolysed by cause: the steam that recondensed in the water took its HCl with it (`hcl_back_steam`), the steam that
    /// left could carry no more than the hydrolysis equilibrium holds (`hcl_back_eq`). Moles; `hcl_owed = hcl_mol + hcl_back_steam + hcl_back_eq`
    /// up to the carried fractions.
    pub hcl_owed: f64,
    pub hcl_back_steam: f64,
    pub hcl_back_eq: f64,
    /// The equilibrium's unused room (mol of HCl) carried to the next tick: the crust that stayed MgCl2 hydrolyses later, into later steam.
    pub hcl_room: f64,
    /// Carried fractions of a mole of each element (crust) and of HCl, and fractions of a gram per gas cell (mist to rain).
    salt_carry: [f64; N_EL],
    hcl_carry: f64,
    rain_carry: Vec<f64>,
    /// The latent heat handed to the weather with the vapour (its `from_below_heat`), J.
    pub to_air_latent_j: f64,
}

/// How the cycle is set.
#[derive(Clone, Copy, Debug)]
pub struct Opts {
    /// Seconds between the hand-overs with the weather (and its steps).
    pub air_every_s: f64,
    /// The lava's temperature at the source, K (the enthalpy booked in).
    pub lava_t_k: f64,
    /// The share of a sea-water crust's magnesium whose chloride hydrolyses to HCl in the plume (`Cycle::salts`). Edmonds & Gerlach 2006 (sec. 4.4,
    /// source notes: cycle-entry-steam.md 1): "There are 0.1039 mol of chloride (associated with Mg salts) in 1kg seawater ... assuming that all of
    /// the lava cools to 100°C rapidly enough to vaporise seawater and ideal thermal contact ... this is a maximum"; Gerlach et al. 1991 found "MgO and
    /// Mg(OH)2 crystals on the surfaces of lavas reacted with seawater". 1.0 is their maximum, where sea water boils dry.
    pub hcl_share: f64,
    /// Rain from the plume: on (the Kessler law) or off.
    pub plume_rain: bool,
}

/// LIVE CYCLE v2: what the shore did (`Cycle::shore_settle`) and where water lies trapped against lava (`Liquids::sealed_against_lava`).
#[derive(Clone, Debug, Default)]
pub struct Shore {
    /// Cells of the lava's loose rock (hyaloclastite) that fell (nothing under them) and that slid (steeper than their repose), and cells of its
    /// coherent rock that broke off (a hanging run past its tensile strength), each moved one cell down or down and aside a time.
    pub loose_fell: i64,
    pub loose_slid: i64,
    pub coherent_fell: i64,
    /// Moves refused (the cell they would go into had nowhere to put its water).
    pub refused: i64,
    /// The rock mass's tensile strength the coherent rock is checked against, Pa (`mechanics`: Hoek-Brown of the flow's own composition).
    pub sigma_t_pa: Option<f64>,
    /// Water cells touching lava with no way out for their steam: now, and the most at any tick.
    pub sealed_now: usize,
    pub sealed_max: usize,
    /// LIVE CYCLE v3 (`Cycle::littoral_on`): ticks with any water sealed against lava (the triggers), and the bursts
    /// (`Liquids::littoral_bursts`: time s, cell, overpressure Pa, confining Pa, steam g, work J, rock cells broken, overburden kg).
    pub sealed_ticks: i64,
    pub bursts: Vec<(f64, [usize; 3], f64, f64, i64, f64, usize, f64)>,
    /// The first events: (time s, kind, cell): kinds 0 loose fell, 1 loose slid, 2 coherent broke off.
    pub events: Vec<(f64, u8, [usize; 3])>,
    /// LIVE CYCLE v4 (`Cycle::bench_on`): bench collapses (`bench_check`), the least factor of safety of any wedge at the last check, the
    /// wedges checked, and the littoral explosions the collapses set off (`Burst`).
    pub benches: Vec<Bench>,
    pub fs_min: f64,
    pub wedges: i64,
    pub explosions: Vec<Burst>,
    /// LIVE CYCLE v8: grams of coherent set lava that shattered into clasts when a bench's sheets fell (`bench_sheets`), fronts of sheets read, and the
    /// wave undercut's work (`Cycle::undercut`): notch depth cut (m, summed over the faces), made cells eroded off their piles, floor grams moved.
    pub shattered_g: i64,
    pub sheet_fronts: i64,
    pub notch_m: f64,
    pub notch_cells: i64,
    pub notch_floor_g: i64,
}

/// LIVE CYCLE v7: the lava's made rock, counted for the bench's diagnosis (`Cycle::bench_census`).
#[derive(Clone, Copy, Debug, Default)]
pub struct BenchCensus {
    pub coh_above: usize,
    pub coh_below: usize,
    pub hy_above: usize,
    pub hy_below: usize,
    pub coh_buried: usize,
    pub cols_top_coh: usize,
    pub cols_top_hy: usize,
    pub coh_fronts: usize,
    /// Set floors (a cell's set lava and clasts short of a whole cell): the volume of coherent lava (m3) and of clasts (m3, their solid volume), and the
    /// columns whose highest thing is such a floor with at least 0.25 cell of coherent lava (`bench_check` does not see these as a bench's rock).
    pub floor_coh_m3: f64,
    pub floor_clast_m3: f64,
    pub floor_cols_coh: usize,
    pub floor_cols_coh_lower: usize,
}

/// LIVE CYCLE v4: a bench collapse: when, the edge column and the direction it fell, the wedge's back distance (m) and its failure plane's dip
/// (deg), its factor of safety, its cells (made rock it took, of them coherent), the area of land it took (m2: its columns that stood over the
/// sea), its mass (t) and the bench's thickness over its foundation at the edge (m).
#[derive(Clone, Copy, Debug, Default)]
pub struct Bench {
    pub t_s: f64,
    pub edge: [usize; 2],
    pub dir: (usize, i64),
    pub back_m: f64,
    pub dip_deg: f64,
    pub fs: f64,
    pub cells: usize,
    pub coherent: usize,
    pub land_m2: f64,
    pub mass_t: f64,
    pub bench_m: f64,
}

/// LIVE CYCLE v4: a littoral explosion a bench collapse set off (Mattox & Mangan 1997's types): `kind` 0 a tephra jet (liquid lava the collapse
/// opened to the sea, "open mixing"), 1 a lithic blast (a scarp of the lava's rock hotter than the 160-190 C sea water needs to boil at their
/// contact, shattered); the cell, the lava (or rock) in it (kg), the water it boiled (kg), the heat it gave the water (J), and the work of the
/// steam's expansion per kg of what it broke (J/kg: the steam's whole pV work at the air's pressure, an upper bound on what it could throw).
#[derive(Clone, Copy, Debug, Default)]
pub struct Burst {
    pub t_s: f64,
    pub kind: u8,
    pub cell: [usize; 3],
    pub mass_kg: f64,
    pub steam_kg: f64,
    pub heat_j: f64,
    pub work_j_kg: f64,
}

/// LIVE CYCLE v4: what a cell of a vertical section through the delta's front holds, for the wedge's weight and its plane's strength
/// (`bench_fs`): nothing (water or air), the lava's coherent rock, its loose rock (clasts, at their packing), a floor of a cell (its share, its
/// clasts' share of it), liquid lava (its share of the cell), the island's own rock (no plane passes through it).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SecCell {
    Open,
    Coherent,
    Loose,
    Floor { share: f64, clasts: f64 },
    /// LIVE CYCLE v8 (`Cycle::bench_sheets`): a floor of a cell whose coherent lava is a sheet thick enough to count as bench rock: its share of the cell,
    /// its clasts' share of its grams, and the share of its volume that is coherent.
    Sheet { share: f64, clasts: f64, coh: f64 },
    Lava { share: f64 },
    Old,
}

/// LIVE CYCLE v4: the strengths and densities a wedge is weighed with (`bench_fs`).
#[derive(Clone, Copy, Debug)]
pub struct BenchGround {
    /// The cell, m, and the region's floor, m (the section's cells are from it up).
    pub h: f64,
    pub z0: f64,
    /// The rock's grain density, the sea's, the melt's, kg/m3; the clasts' packing; gravity.
    pub rho_s: f64,
    pub rho_w: f64,
    pub rho_l: f64,
    pub packing: f64,
    pub g: f64,
    /// The loose rock's friction (tan), the coherent rock mass's Mohr-Coulomb cohesion (Pa) and friction (tan).
    pub tan_loose: f64,
    pub c_rock: f64,
    pub tan_rock: f64,
    /// The bench is split by cracks parallel to the coast (`bench_fs`: Hoek & Bray's back), or whole (Culmann's).
    pub cracked: bool,
    /// LIVE CYCLE v8: a plane through an open cell (a notch the waves cut under the bench) has no strength (`Cycle::wave_undercut`); off: it is loose rock.
    pub notches: bool,
}

/// LIVE CYCLE v4: the least factor of safety of the planar wedges through a delta's front along one vertical section, and the wedge it is for:
/// (FS, back distance in columns from the edge, dip in degrees, the plane's height at the back column's middle, m). `back[0]` is the edge column (the bench's seaward column), `back[m]` the m-th
/// column inland of it, `front[0]` the first column seaward of it. The wedge's back is column `L - 1`; its base a plane dipping seaward at `dip`
/// until it meets the surface again (daylights). Two backs:
/// - intact (`gr.cracked` false, Culmann's wedge): the plane leaves the surface of column `L - 1` and cuts the bench's rock; dips from the loose
///   friction's angle + 1 deg (a flatter plane through a cohesionless face holds) to 85 deg;
/// - cracked (Hoek & Bray's planar slide with a tension crack): column `L - 1`'s coherent rock is split from the bench behind it by a crack
///   parallel to the coast down to the foot of that rock (HVO, cycle4-bench-collapse.md: "the bench had developed major cracks, parallel to the
///   coastline, that ran nearly its entire length"; "Substantial cracks cutting across a lava delta are clear indication that the delta is
///   subsiding as it grows across the unstable pile"); the crack holds nothing (open, 1-2 m wide in the photographs), and the plane leaves its
///   foot at any dip from 1 to 85 deg. Liquid lava standing in the crack's column pushes on the wedge (HVO: "molten lava can invade existing
///   cracks and exert pressure on them, thereby decreasing the shear strength of the bench"): its pressure less the sea's on the crack's faces
///   (judgment: the lava standing in the back column, over its rock in a channel or under its crust in a tube, fills the crack to its own top).
/// The wedge's weight (under the sea's level the sea holds what it displaces) bears on the plane: FS = (c_rock l_rock + (W cos dip - V sin dip)
/// tan_mean) / (W sin dip + V cos dip), tan_mean the plane's friction averaged over its length through coherent rock (`tan_rock`) and the rest
/// (`tan_loose`); V the lava's thrust. A plane through the island's own rock is not tried (its strength is not the delta's). Back distances 1
/// to 24 columns, dips every 2 deg.
pub fn bench_fs(back: &[Vec<SecCell>], front: &[Vec<SecCell>], gr: &BenchGround) -> Option<(f64, usize, f64, f64)> {
    let h = gr.h;
    // the surface of a column: the top of its highest cell holding anything solid or lava (its share of the cell)
    let surf = |c: &[SecCell]| -> f64 {
        for k in (0..c.len()).rev() {
            match c[k] {
                SecCell::Open => continue,
                SecCell::Floor { share, .. } | SecCell::Sheet { share, .. } => return gr.z0 + (k as f64 + share) * h,
                SecCell::Lava { share } => return gr.z0 + (k as f64 + share) * h,
                _ => return gr.z0 + (k as f64 + 1.0) * h,
            }
        }
        gr.z0
    };
    let col = |m: i64| -> Option<&Vec<SecCell>> { if m >= 0 { back.get(m as usize) } else { front.get((-m - 1) as usize) } };
    let phi0 = gr.tan_loose.atan().to_degrees();
    let mut best: Option<(f64, usize, f64, f64)> = None;
    let nback = back.len().min(24);
    for l in 1..=nback {
        let Some(exit) = col(l as i64 - 1) else { break };
        // the plane's anchor at the back column's middle, and the lava's thrust on a crack there
        let (z_anchor, thrust) = if gr.cracked {
            // the foot of the coherent rock that tops the column (lava over it, in a channel or a tube under its crust, rides with it)
            let mut k = exit.len();
            while k > 0 && matches!(exit[k - 1], SecCell::Open) {
                k -= 1;
            }
            let top = k;
            while k > 0 && matches!(exit[k - 1], SecCell::Coherent | SecCell::Sheet { .. } | SecCell::Lava { .. }) {
                k -= 1;
            }
            if k == top || !exit[k..top].iter().any(|c| matches!(c, SecCell::Coherent | SecCell::Sheet { .. })) {
                continue;
            }
            let z_foot = gr.z0 + k as f64 * h;
            // the lava in the crack: each cell's share at the pressure of the lava over it, less the sea's at its depth
            let mut v = 0.0f64;
            let mut lava_over = 0.0f64;
            for kk in (k..top).rev() {
                if let SecCell::Lava { share } = exit[kk] {
                    let dz = share * h;
                    let zm = gr.z0 + kk as f64 * h + 0.5 * dz;
                    let p = gr.rho_l * gr.g * (lava_over + 0.5 * dz) - gr.rho_w * gr.g * (-zm).max(0.0);
                    v += p.max(0.0) * dz;
                    lava_over += dz;
                } else if lava_over > 0.0 {
                    lava_over += h;
                }
            }
            (z_foot, v)
        } else {
            (surf(exit), 0.0)
        };
        let mut dip = if gr.cracked { 1.0 } else { phi0 + 1.0 };
        while dip <= 85.0 {
            let t = dip.to_radians().tan();
            let (mut w, mut len_rock, mut len_loose, mut len_void) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            let mut ok = true;
            let mut closed = false;
            // the columns from the back seaward: m from L-1 down to -front.len(); the plane through each column's middle
            let mut m = l as i64 - 1;
            let mut x = if gr.cracked { 0.0 } else { 0.5 * h };
            while let Some(c) = col(m) {
                let zp = z_anchor - t * x;
                let zs = surf(c);
                if zp >= zs && m < l as i64 - 1 {
                    closed = m < 0;
                    if !closed {
                        ok = false;
                    }
                    break;
                }
                // the plane's segment in this column: what it passes through
                // (the cell under the plane's point: at a crack's foot the plane runs along the rock's foot, not through it)
                let kp = ((zp - gr.z0) / h - 1.0e-9).floor();
                if kp >= 0.0 && (kp as usize) < c.len() {
                    let seg = h / dip.to_radians().cos();
                    match c[kp as usize] {
                        SecCell::Old => {
                            ok = false;
                            break;
                        }
                        SecCell::Coherent => len_rock += seg,
                        // LIVE CYCLE v8: a sheet's coherent share of the plane's length through it is rock, the rest loose
                        SecCell::Sheet { coh, .. } => {
                            len_rock += seg * coh;
                            len_loose += seg * (1.0 - coh);
                        }
                        // LIVE CYCLE v8: a notch the waves cut: nothing there to hold (off: it falls to the loose arm as before)
                        SecCell::Open if gr.notches => len_void += seg,
                        _ => len_loose += seg,
                    }
                } else if kp < 0.0 {
                    ok = false;
                    break;
                }
                // the weight over the plane, per metre of the front's width
                for (k, cell) in c.iter().enumerate() {
                    let zb = gr.z0 + k as f64 * h;
                    let over = |top: f64| -> f64 { (top - zp.max(zb)).clamp(0.0, h) };
                    let sub = |z_lo: f64, z_hi: f64| -> f64 { ((0.0f64).min(z_hi) - z_lo).clamp(0.0, z_hi - z_lo) };
                    // (its height over the plane, the share of it that is solid or melt, and their density; pores hold the sea under its
                    // level, and the sea holds what it displaces, so under it only the grains' excess over the sea weighs)
                    let (dz, frac, rho) = match *cell {
                        SecCell::Open => continue,
                        SecCell::Coherent | SecCell::Old => (over(zb + h), 1.0, gr.rho_s),
                        SecCell::Loose => (over(zb + h), gr.packing, gr.rho_s),
                        SecCell::Floor { share, clasts } | SecCell::Sheet { share, clasts, .. } => (over(zb + share * h), 1.0 - clasts * (1.0 - gr.packing), gr.rho_s),
                        SecCell::Lava { share } => (over(zb + share * h), 1.0, gr.rho_l),
                    };
                    if dz <= 0.0 {
                        continue;
                    }
                    let lo = zb.max(zp);
                    let wet = sub(lo, lo + dz);
                    w += gr.g * h * frac * (rho * dz - gr.rho_w * wet);
                }
                m -= 1;
                x += h;
            }
            if ok && closed && w > 0.0 {
                let len = len_rock + len_loose + len_void;
                let (s, co) = (dip.to_radians().sin(), dip.to_radians().cos());
                let n = (w * co - thrust * s).max(0.0);
                let tan_mean = (len_rock * gr.tan_rock + len_loose * gr.tan_loose) / len.max(1e-9);
                let fs = (gr.c_rock * len_rock + n * tan_mean) / (w * s + thrust * co);
                if best.is_none_or(|b| fs < b.0) {
                    let z_back = if gr.cracked { z_anchor } else { z_anchor - t * 0.5 * h };
                    best = Some((fs, l, dip, z_back));
                }
            }
            dip += 2.0;
        }
    }
    best
}


/// The coupled cycle.
/// LIVE CYCLE v8: the waves' undercut of a bench's clast foundation at the sea front (`Cycle::undercut`). Sunamura's toe-erosion law (Sunamura 2015 eq. [7],
/// source notes: coast-waves.md 6.1): `dX/dt = K [rho g H_f / S_c - eps]` with the breaking-wave laboratory fit K = 26.4 cm/h, eps = 0.0015. `hs_m` is the
/// wave height in front of the face (`WAVE_HS_M`), `sc_pa` the pile's strength (`PILE_SC_PA`, judgment). The notch depth each exposed face has cut is carried in
/// `acc` (m), by cell, until a cell's worth has gone.
#[derive(Clone, Debug)]
pub struct WaveCut {
    pub hs_m: f64,
    pub sc_pa: f64,
    pub k_m_s: f64,
    pub eps: f64,
    acc: BTreeMap<usize, f64>,
}

/// Sunamura's breaking-wave K, m/s (26.4 cm/h) and threshold (Sunamura 2015, Fig. 6 as printed on p. 487).
pub const SUNAMURA_K_M_S: f64 = 26.4e-2 / 3600.0;
pub const SUNAMURA_EPS: f64 = 0.0015;
/// The wave height in front of a south-shore Hawaiian face, m: "south shores receive ... swells (3-9 ft or 1-3 m)" (PacIOOS, offshore Hawaii Hs 1-4 m); the middle
/// of the south shore's range (the weather lane's run wind, 1.5 m/s, raises no sea: swell is not the local wind's). Sourced range, judgment: its middle.
pub const WAVE_HS_M: f64 = 2.0;
/// judgment: the strength S_c of a fresh clast pile (weakly packed glassy fragments), Pa. With it Sunamura's law at `WAVE_HS_M` gives 3.5 m/month, inside
/// Sertung's pyroclastic cliffs' 1.4 to 3 m/month in the monsoon (Sunamura 2015 p. 486-487, coast-waves.md 6.1).
pub const PILE_SC_PA: f64 = 1.0e6;

impl WaveCut {
    pub fn standard() -> WaveCut {
        WaveCut { hs_m: WAVE_HS_M, sc_pa: PILE_SC_PA, k_m_s: SUNAMURA_K_M_S, eps: SUNAMURA_EPS, acc: BTreeMap::new() }
    }
    /// Sunamura's notch rate, m/s, for a sea of density `rho_w` kg/m3 and gravity `g`.
    pub fn rate_m_s(&self, rho_w: f64, g: f64) -> f64 {
        (self.k_m_s * (rho_w * g * self.hs_m / self.sc_pa - self.eps)).max(0.0)
    }
}

pub struct Cycle {
    /// LIVE CYCLE v2: the shore acts (`shore_settle`: the lava's rock that the sea undercut falls) and its census (`Shore`). Off by default.
    pub shore_on: bool,
    pub shore: Shore,
    /// LIVE CYCLE v3: water sealed against lava bursts when its steam's pressure passes the weight over it (`Liquids::littoral_bursts`). Off by
    /// default.
    pub littoral_on: bool,
    /// LIVE CYCLE v4: the lava's bench fails on its foundation when a wedge through it and the clasts it stands on weighs more than its plane's
    /// strength (`bench_check`, every `bench_every_s`); the collapse opens its lava to the sea (`Liquids::tephra_jet`). Off by default.
    pub bench_on: bool,
    /// LIVE CYCLE v5 (off): HCl rides the steam. The HCl a tick's hydrolysis makes leaves the water only with the share of that tick's steam
    /// that left it (`Ledger::boiled_g` over what the lava boiled); the rest met cooler water on the way up (`recondensed_g`) or none (`trapped_g`),
    /// where HCl, one of the most soluble gases there is, dissolves in the condensing water (E&G 2006: HCl "removal ... by condensation into water
    /// droplets"; Gerlach et al. 1991's boiled sea water gave an HCl condensate of pH 1): that part stays as MgCl2 in the crust and the brine.
    /// LIVE CYCLE v6: ON by default (the 2 h `main5a`, sparky and toymaker: 14.28 t/d against HVO's 3-30, aarch64 pair identical); `Cycle::hcl_v4` gives v4's back.
    pub hcl_steam: bool,
    /// LIVE CYCLE v5 (0 = off): the hydrolysis equilibrium MgCl2(s) + H2O(g) = MgO(s) + 2 HCl(g) at this temperature, K, holds the steam
    /// that leaves to HCl/H2O (molar) of at most sqrt(K_eq(T) / p_H2O) (`props::hcl_equilibrium`); what is owed past it stays as MgCl2.
    /// LIVE CYCLE v6: `HCL_EQ_K` (373.15 K, the boil) by default; `Cycle::hcl_v4` sets it back to 0.
    pub hcl_eq_k: f64,
    hcl_prev: [i64; 3],
    pub bench_every_s: f64,
    pub bench_cracked: bool,
    /// LIVE CYCLE v7 (None = off): the friction angle (deg) of the clast foundation a bench is weighed on (`bench_ground`), in place of the clasts'
    /// dry repose (`props::CLAST_REPOSE_DEG`, 35). The field's submarine delta slopes fail at about 20 deg and come to rest at about 15 deg (Soule, Zoeller
    /// & Parcheta 2021), well under the dry repose: pore pressure and the sea's work in the pile, which the planar wedge does not carry.
    pub bench_phi_deg: Option<f64>,
    /// LIVE CYCLE v7 (false = off): a floor of mostly coherent set lava over the lava's rock cell counts as that rock's top for `bench_check`'s fronts (a
    /// 0.5 m crust is not a whole 2 m cell of rock; with pore flow the thin sets stand on the rock and the fronts vanished).
    pub bench_floors: bool,
    /// LIVE CYCLE v8 (None = off): the thinnest sheet of coherent set lava (m) in a cell's floor that counts as bench rock over the clasts under it: a sheet thinner
    /// than the cell is a bench (`SecCell::Sheet`), `bench_check` reads fronts where a column's highest thing is such a sheet, `bench_fs` weighs a plane through
    /// it by its coherent share, and a failed wedge's sheets shatter and slide as clasts (`Liquids::floor_fall`). With pores on the lava over the sea sets as
    /// sheets of 1.5 m, under the 2 m cell (v7).
    pub bench_sheets: Option<f64>,
    /// LIVE CYCLE v8 (None = off): the waves' undercut of the clast foundation (`WaveCut`).
    pub wave_undercut: Option<WaveCut>,
    bench_at_s: f64,
    pub w: Wire,
    /// The weather the box hands its vapour to, and its twin (the same weather, never handed anything).
    pub air: Option<Atmos>,
    pub twin: Option<Atmos>,
    pub opts: Opts,
    pub books: Books,
    /// Seconds run, and of the weather's last exchange.
    pub time_s: f64,
    air_at_s: f64,
    /// The rain for the next tick; the weather's rain on the region still to hand (grams) and its rate (grams a second, to the next exchange);
    /// the weather's cumulative rain at the last exchange, per its cell.
    pub fall: Fall,
    air_rain_left_g: f64,
    air_rain_rate: f64,
    air_rain_seen: BTreeMap<usize, f64>,
    /// The weather's cells under the region (by `AtmosRunoff::cell_of`) and how many of the region's columns each holds.
    pub air_cells: BTreeMap<usize, usize>,
    /// Lava grams in by the ledger at the last tick.
    lava_in_last_g: i64,
    /// Wall seconds: wire, salts, plume rain, weather.
    pub cost_s: [f64; 4],
    /// The vent's breakouts (`Cycle::vent_guard`): when, from where, to where (None: no open cell above, the flow stopped).
    pub breakouts: Vec<(f64, [f64; 3], Option<[f64; 3]>)>,
    /// The lava book (`Cycle::lava_book`): the first tick its grams did not close, and by how much (grams).
    pub lava_off: Option<(f64, i64)>,
    /// LIVE CYCLE v2: the moles of each element in a mg of the sea's solutes (`salt_the_sea`): the liquid carries the sea's salt
    /// as one tracer (mg); the crust it lays is these elements.
    pub salt_mol_per_mg: [f64; N_EL],
    /// The sea's salt per gram of its water, mg.
    pub sea_salt_mg_g: f64,
}

/// judgment: a vent cell holding more than this many times its own volume of melt has no way out (a source adds its grams
/// whatever the cell's head, so a vent walled in by its own set rock would keep taking them until the cell's i32 wrapped);
/// a real tube in that state lifts its roof and breaks out (a tumulus), so the source moves up its column to the first cell
/// that is not rock. It has not fired in any run so far (the 2^32 g lost in the first 1 m runs was a full set cell's: the
/// liquid's `set_lava` and `potentials` fixed in LIVE CYCLE v2).
pub const VENT_FULL: f64 = 2.0;

/// McCaffrey, Lazar & Holland 1987 (Inagua solar salt works): "halite at a concentration factor of 10.6" (source notes: evaporites.md).
pub const HALITE_CF: f64 = 10.6;

/// LIVE CYCLE v4: Mattox & Mangan 1997 (cycle2-littoral.md 4.1): "We estimate a water/melt mass mixing ratio of ~0.15" for their tephra jets ("the most
/// common form of littoral hydroexplosion").
pub const LITTORAL_WATER_ROCK: f64 = 0.15;
/// LIVE CYCLE v4: Mattox & Mangan 1997 (cycle2-littoral.md 1, lithic blasts): "In order to attain an interface temperature greater than the boiling
/// point of seawater, the rock must be at a temperature between 160 and 190 °C"; the top taken.
pub const LITHIC_ROCK_K: f64 = 190.0 + 273.15;

/// LIVE CYCLE v2: the coast's porosity from what the island made there. The makeup's columns by this coast hold no ground water of their own book, and
/// its fit (`ColAq::phi`) gives their rock a porosity of 0; the beds under the site are the island's own young flows (the youngest bed hawaiite: v1's
/// site choice). Every rock cell of the seed with a column and no porosity takes the young flow's (`makeup::aquifer::set_lava_pores(Set::Crystalline)`:
/// 0.13, "unaltered lava flow 0.13 +- 0.10", Scott et al. 2023 Table 5, `sources/cycle2-lava-porosity.md`; the HSDP2 core's subaerial flows average 11 %,
/// Garcia et al. 2007) and its permeability (the young-lava law), its pores full of the fluid the seed says they hold (sea, ground water) where they
/// are wet, dry above the table. judgment: the regolith and sand over the flows take the flow's (no measured porosity of them was fetched). The books
/// start from this seed (`Ground::seed`), so they stay exact. Returns the cells changed and the water they took, kg.
pub fn coast_pores(seed: &mut [crate::world::makeup::SeedCell], l: &Liquids, mk: &crate::world::makeup::Makeup) -> (usize, f64) {
    let (phi, log_k) = crate::world::makeup::aquifer::set_lava_pores(Set::Crystalline);
    let vol = l.region.h * l.region.h * l.region.h;
    let k = 10f64.powf(log_k);
    let (mut n, mut kg) = (0usize, 0.0f64);
    for (idx, s) in seed.iter_mut().enumerate() {
        if l.solid[idx] == 0 || s.column == u32::MAX || s.porosity > 0.0 {
            continue;
        }
        let own = if s.pores >= 2 { &mk.fluids.sea } else { &mk.fluids.fresh };
        let full = if s.pores == 0 { &mk.fluids.fresh } else { own };
        s.porosity = phi as f32;
        s.water_kg = (f64::from(s.saturation) * phi * own.density * vol) as f32;
        s.h2o_kg = f64::from(s.water_kg) * (1.0 - own.dissolved);
        s.cap_h2o_kg = phi * full.density * (1.0 - full.dissolved) * vol;
        s.permeability_m2 = k as f32;
        s.conductivity_m_s = (k * 1000.0 * 9.80665 / 1.0e-3) as f32;
        n += 1;
        kg += f64::from(s.water_kg);
    }
    (n, kg)
}

/// What the cycle measures (`Cycle::measure`).
#[derive(Clone, Debug, Default)]
pub struct Measure {
    pub time_s: f64,
    /// Lava in, liquid now, set (in open cells and as whole rock), kg.
    pub lava_in_kg: f64,
    pub lava_liquid_kg: f64,
    pub lava_set_kg: f64,
    /// Of the set lava, kg by how it set: crystalline, glassy crust, hyaloclastite, pillows (whole-rock cells counted full).
    pub set_kg: [f64; 4],
    /// Steam made (all boiling), of it what left the water as vapour into the air (the liquid's `boiled_g`), kg.
    pub steam_made_kg: f64,
    pub steam_out_kg: f64,
    /// LIVE CYCLE v2: of the steam made, what condensed in the water over it on the way up, and what was trapped under rock, kg.
    pub steam_recondensed_kg: f64,
    pub steam_trapped_kg: f64,
    /// Excess vapour and mist in the box's air now, kg; mist that settled back onto the water and ground (`returned_g`), kg; rained out of the
    /// plume onto the region and beyond it, kg; escaped the box, kg; handed to the weather, kg.
    pub air_vapour_kg: f64,
    pub air_mist_kg: f64,
    pub mist_back_kg: f64,
    pub plume_rain_region_kg: f64,
    pub plume_rain_beyond_kg: f64,
    pub escaped_kg: f64,
    pub to_weather_kg: f64,
    /// Rain on the region (the ground's book): fallen, soaked into the pores, onto the liquid, kg; the weather's rain handed, kg.
    pub rain_fallen_kg: f64,
    pub rain_soaked_kg: f64,
    pub rain_liquid_kg: f64,
    pub weather_rain_kg: f64,
    /// Ground water to the liquid net (springs, seeps less soaking), kg; of the liquid's water, what stands on land now (cells over the sea's
    /// level in columns whose ground stood over it at the start), kg.
    pub ground_to_liquid_kg: f64,
    pub water_on_land_kg: f64,
    /// Salt crust: moles of Na and Cl laid, of every element, HCl sent to the air, mol.
    pub crust_na_mol: i64,
    pub crust_cl_mol: i64,
    pub crust_total_mol: i64,
    pub hcl_mol: i64,
    /// New land: columns where the lava's surface (liquid or set, the top of the highest cell holding it by the share it fills) stands over the
    /// sea's level where the ground was under it at the start, m2; columns of the sea floor the lava covered, m2.
    pub new_land_m2: f64,
    pub sea_floor_covered_m2: f64,
}

/// The lava's heat by path (`Cycle::heat`), J.
#[derive(Clone, Debug, Default)]
pub struct Heat {
    pub lava_in_j: f64,
    pub lava_now_j: f64,
    pub lava_set_j: f64,
    pub radiated_j: f64,
    pub convected_j: f64,
    pub ground_j: f64,
    pub to_water_j: f64,
    /// Of the heat given to water: the latent heat of the steam that left the water, the heat the water still holds over its start (sensible),
    /// the enthalpy the steam carried into the air (sensible over 0 C and latent), J.
    pub latent_j: f64,
    pub water_sensible_j: f64,
    pub steam_out_j: f64,
    /// The latent heat handed to the weather with the vapour (L_v kg), J.
    pub to_weather_latent_j: f64,
    /// In less every path out and what is still held: the books' own error, J.
    pub residual_j: f64,
}

/// The plume in the box's air (`Cycle::plume`).
#[derive(Clone, Debug, Default)]
pub struct Plume {
    /// Per gas layer: its middle's height (m over the sea), the excess vapour and the mist it holds (kg), its warmest departure from the
    /// layer's air (K), its fastest rise (m/s).
    pub z_m: Vec<f64>,
    pub vapour_kg: Vec<f64>,
    pub mist_kg: Vec<f64>,
    pub dt_max_k: Vec<f64>,
    pub w_max: Vec<f64>,
    /// The highest layer holding a hundredth of the most mist any layer holds, and of the most excess water (vapour and mist), m over the sea.
    pub top_mist_m: f64,
    pub top_water_m: f64,
    /// The water-weighted mean height of the plume's excess water, m.
    pub centroid_m: f64,
}

/// A buoyant point plume's rise in a stably stratified calm: Briggs (1969) via Cushman-Roisin's eq. 10.24, z_max = 5.0 (F / (pi N^3))^1/4 =
/// 3.76 (F / N^3)^1/4 (F the buoyancy flux, m4/s3; N the buoyancy frequency, 1/s; source notes: diorama2-volcano.md C1).
pub fn briggs_rise_m(f_m4_s3: f64, n_s: f64) -> f64 {
    3.76 * (f_m4_s3 / n_s.powi(3)).powf(0.25)
}

/// LIVE CYCLE v6: the temperature the steam's HCl equilibrium is held at, K: the boil at the air's pressure (judgment; `props::hcl_equilibrium`,
/// source notes: cycle5-hcl-thermo.md). The 2 h `main5a` run's 14.28 t/d (HVO 3-30) is with it.
pub const HCL_EQ_K: f64 = 373.15;

impl Cycle {
    /// Couple a wire (its liquid with the region's lava sources set) to the weather and its twin. The box's air is set to the weather's air
    /// over the region (`stand_in_air`) by the caller.
    pub fn new(mut w: Wire, air: Option<Atmos>, twin: Option<Atmos>, opts: Opts) -> Cycle {
        w.l.boil_log = Some(Vec::new());
        let r = w.l.region;
        let fall = Fall { x0: r.x0, y0: r.y0, h: r.h, nx: r.n[0], ny: r.n[1], dt: 0.0, g_col: vec![0; r.n[0] * r.n[1]], rate: 0.0 };
        let lava_in_last_g = w.l.ledger.lava_in_g;
        let mut air_cells = BTreeMap::new();
        let mut air_rain_seen = BTreeMap::new();
        if let Some(a) = &air {
            let ar = AtmosRunoff::read(a);
            for j in 0..r.n[1] {
                for i in 0..r.n[0] {
                    let c = ar.cell_of(r.x0 + (i as f64 + 0.5) * r.h, r.y0 + (j as f64 + 0.5) * r.h);
                    *air_cells.entry(c).or_insert(0usize) += 1;
                }
            }
            for &c in air_cells.keys() {
                air_rain_seen.insert(c, a.s.rain[c] + a.s.snowfall[c]);
            }
        }
        let n_gas = w.l.gas.vap.len();
        let books = Books { rain_carry: vec![0.0; n_gas], ..Default::default() };
        Cycle {
            w,
            air,
            twin,
            opts,
            books,
            time_s: 0.0,
            air_at_s: 0.0,
            fall,
            air_rain_left_g: 0.0,
            air_rain_rate: 0.0,
            air_rain_seen,
            air_cells,
            lava_in_last_g,
            cost_s: [0.0; 4],
            breakouts: Vec::new(),
            lava_off: None,
            salt_mol_per_mg: [0.0; N_EL],
            sea_salt_mg_g: 0.0,
            shore_on: false,
            shore: Shore::default(),
            littoral_on: false,
            bench_on: false,
            hcl_steam: true,
            hcl_eq_k: HCL_EQ_K,
            hcl_prev: [0; 3],
            bench_every_s: 10.0,
            bench_cracked: true,
            bench_phi_deg: None,
            bench_floors: false,
            bench_sheets: None,
            wave_undercut: None,
            bench_at_s: 0.0,
        }
    }

    /// LIVE CYCLE v6: v4's HCl (the switch that gives the old behaviour back): 2 per Mg of the crust laid, sent whole to the air the tick the crust is
    /// laid, whatever the steam did (`hcl_steam` off, `hcl_eq_k` 0). The v2, v3 and v4 repeat tests pin their historical digests with it.
    pub fn hcl_v4(&mut self) {
        self.hcl_steam = false;
        self.hcl_eq_k = 0.0;
    }

    /// LIVE CYCLE v2: salt the sea. `sea` is a book of the sea's water (`WaterBook::of_sea_moles`); its solutes (`split`'s brine, and
    /// its rest but the spare hydrogen and oxygen, which stay with the water) per gram of its water go into every water cell `pick`
    /// chooses (`Liquids::salt_water`), and the liquid lays the excess over McCaffrey et al. 1987's halite onset as crust: "halite
    /// at a concentration factor of 10.6" (source notes: evaporites.md; judgment: the whole of the sea's solutes taken as one,
    /// laid together at halite's onset; the magnesium and potassium salts that stay dissolved to 70-90 times are laid with it).
    /// Returns the mg put in.
    pub fn salt_the_sea(&mut self, sea: &WaterBook, pick: &dyn Fn(usize, usize, usize) -> bool) -> i64 {
        let (brine, water, rest) = sea.split();
        let (h_i, o_i) = (El::H as usize, El::O as usize);
        let mut n = [0.0f64; N_EL];
        let mut mg = 0.0;
        for e in 0..N_EL {
            let spare = if e == h_i || e == o_i { 0 } else { rest[e] };
            n[e] = (brine[e] + spare).max(0) as f64;
            mg += n[e] * aw(ELS[e]) * 1000.0;
        }
        if water <= 0 || mg <= 0.0 {
            return 0;
        }
        for e in 0..N_EL {
            self.salt_mol_per_mg[e] = n[e] / mg;
        }
        self.sea_salt_mg_g = mg / (water as f64 * m_h2o());
        self.w.l.salt_sat_mg_g = Some(HALITE_CF * self.sea_salt_mg_g);
        self.w.l.crust_log = Some(Vec::new());
        self.w.l.salt_water(self.sea_salt_mg_g, pick)
    }

    /// A lava source whose cell holds more than `VENT_FULL` times its volume of melt is walled in: move it up its column to
    /// the first cell that is not rock (its roof broken out); with none in the region the flow stops there. Booked in
    /// `breakouts`.
    pub fn vent_guard(&mut self) {
        let l = &mut self.w.l;
        let r = l.region;
        let full = VENT_FULL * l.melt.density * r.h * r.h * r.h * 1000.0;
        let now = l.time;
        for n in 0..l.sources.len() {
            let src = l.sources[n];
            if !matches!(src.kind, Kind::Lava) || now < src.from_s || now >= src.to_s {
                continue;
            }
            let Some((i, j, k)) = r.cell_of(src.at) else { continue };
            // LIVE CYCLE v8: a vent cell its own set lava made rock takes no lava (the source added nothing: v7's day-long run's episode 8 delivered none): like a
            // full one, the flow breaks out through its roof, up the column to the first cell that is not rock
            let walled = l.solid[l.cell(i, j, k)] != 0;
            if !walled && (l.lava_g_at(i, j, k).0 as f64) < full {
                continue;
            }
            let up = (k + 1..r.n[2]).find(|&kk| l.solid[l.cell(i, j, kk)] == 0 && (l.lava_g_at(i, j, kk).0 as f64) < full);
            match up {
                Some(kk) => {
                    let to = [src.at[0], src.at[1], r.z0 + (kk as f64 + 0.5) * r.h];
                    l.sources[n].at = to;
                    self.breakouts.push((now, src.at, Some(to)));
                }
                None => {
                    l.sources[n].to_s = now;
                    self.breakouts.push((now, src.at, None));
                }
            }
        }
    }

    /// The lava's grams: what the sources put in = liquid + set in open cells + set as rock + taken out (`Ledger::lava_out_g`).
    /// Returns the grams off (0 when it closes).
    /// LIVE CYCLE v5: step over the quiet time of a flow's pause. The lava still liquid sets where it lies (`heat::set_all_lava`, books exact: its
    /// enthalpy goes to the set rock's), so the delta's coherent rock stands over its clast piles and `bench_check` weighs the benches the flow
    /// grew. The grams set.
    pub fn skip_set_lava(&mut self) -> i64 {
        super::liquid::heat::set_all_lava(&mut self.w.l)
    }

    /// LIVE CYCLE v6: a COOLING STEP between flow episodes. The ground and the chemistry (the rock's heat field, backward Euler, stable at any step; the pores' boiling,
    /// `Ground::boil`) run `ground_dt` s while the liquid settles `liquid_s` s (`Wire::tick`'s operator split: the liquid's waves pass in seconds, a pile of clasts
    /// cools over days). No lava flows in; the weather's exchange is not run over the skip (judgment: `air_at_s` moves with the clock, so the next exchange spans only
    /// the time after it; the steam the pores made stays in the liquid's air until then). What the boiling left is salted as in a tick. The books are the tick's.
    pub fn cool(&mut self, ground_dt: f64, liquid_s: f64) {
        self.vent_guard();
        self.w.tick(ground_dt, liquid_s, None);
        if self.lava_off.is_none() {
            let off = self.lava_book();
            if off != 0 {
                self.lava_off = Some((self.time_s + ground_dt, off));
            }
        }
        self.undercut(ground_dt);
        if self.bench_on && (self.wave_undercut.is_some() || self.bench_sheets.is_some()) {
            self.bench_check();
        }
        if self.shore_on {
            self.shore_settle();
        }
        self.salts();
        self.time_s += ground_dt;
        self.air_at_s = self.time_s;
    }

    pub fn lava_book(&self) -> i64 {
        let (ll, lf, lr) = self.w.l.lava_total_g();
        self.w.l.ledger.lava_in_g - (ll + lf + lr + self.w.l.ledger.lava_out_g)
    }

    /// Stand the box's air in the weather's (`liquid::gas`'s layered air): each gas layer's temperature and vapour from the weather's air at
    /// that height over a point (`mx`, `my`: the caller's choice of the column whose air comes in, judgment), and the wind at the box's sides
    /// from the weather's wind there at `wind_z` m. The box's cells start at their layer's temperature.
    pub fn stand_in_air(&mut self, a: &Atmos, mx: f64, my: f64, wind_z: f64) {
        let amb = self.w.l.amb;
        let r = self.w.l.region;
        let g = &mut self.w.l.gas;
        let nz = g.n[2];
        let layer = g.n[0] * g.n[1];
        let mut t = Vec::with_capacity(nz);
        let mut q = Vec::with_capacity(nz);
        for k in 0..nz {
            let z = r.z0 + (k as f64 + 0.5) * g.h;
            let air = a.air_at(mx, my, z.max(0.0));
            t.push(air.temp as f32);
            // the vapour's density in the box's air: the weather's mixing ratio times the box's air density at the layer's temperature
            q.push(air.vapour * amb.air_density(air.temp));
        }
        for c in 0..g.t.len() {
            g.t[c] = t[c / layer];
        }
        let wind = a.air_at(mx, my, wind_z).wind;
        g.wind = [wind[0], -wind[1]];
        g.amb_t = Some(t);
        g.amb_vap = Some(q);
    }

    /// One tick of `dt` seconds (see the module's doc).
    /// LIVE CYCLE v2: the shore's rock settles (step 1b of a tick, after the wire). The rock the lava made stands or falls by the ground's own
    /// stability, read from the cells:
    /// - its loose rock (hyaloclastite: `mechanics` gives rubble no tensile strength) with an open cell under it falls into it; beside an open cell
    ///   that has an open cell under it, it slides down into that one: a step of one cell is a slope of 45 degrees, steeper than the rubble's repose
    ///   (`mechanics::REPOSE_RUBBLE_DEG` 37.5; the 2018 delta's foreset slopes "mostly 20-40 degrees", Taylor-West et al. 2024, and the steep
    ///   submarine slope "about 20 to 45 degrees", USGS HVO, `sources/cycle2-littoral.md`). judgment: the grid resolves a slope only as flat, 45 or
    ///   90 degrees, so a front stands at 45 where the real one stands at its repose.
    /// - its coherent rock (crystalline, glassy, pillows) with an open cell under it hangs: the run of hanging cells it is part of along each axis is a
    ///   beam, a plate or a cantilever from the cells that stand (`mechanics::collapse::roof_check`), loaded by its own weight and the rock over it,
    ///   against the rock mass's tensile strength (Hoek-Brown of the flow's own composition at `collapse::Params`' GSI); past it, the cell falls.
    /// Moving a cell: it is put into the open cell (`Liquids::place_rock`: the water there goes aside, booked) and dug out where it stood (`Wire::dig`:
    /// its pore water to the liquid, booked the ground's); the chemistry's record of it (its rock, heat and pore salts) goes with it. Mattox and
    /// Mangan's bench collapses are this at the delta's front (a bench of coherent flows over a loose foreset). Also counts the water sealed
    /// against lava (`Liquids::sealed_against_lava`): where their littoral explosions start; the explosions themselves are not made (judgment: the
    /// sealed water is held at its boil, so no overpressure is reckoned).
    pub fn shore_settle(&mut self) {
        use crate::world::mechanics::collapse::{roof_check, Params};
        let l = &self.w.l;
        let h = l.region.h;
        let g = l.amb.g;
        if self.shore.sigma_t_pa.is_none() {
            self.shore.sigma_t_pa = Some(l.flow_comp.as_ref().map_or(0.0, |c| crate::world::mechanics::Props::of(c).rock_mass(Params::new(h, g).gsi, 0.0).sigma_t));
        }
        let sigma_t = self.shore.sigma_t_pa.unwrap_or(0.0);
        let rho = l.melt.solid_density;
        for _pass in 0..8 {
            let l = &self.w.l;
            let [nx, ny, _] = l.region.n;
            let mut cells: Vec<(usize, Set)> = l.made.iter().map(|(&c, &s)| (c, s)).collect();
            cells.sort_unstable_by_key(|c| c.0);
            let mut moves: Vec<([usize; 3], [usize; 3], Set, u8)> = Vec::new();
            let mut taken: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
            for (c, set) in cells {
                let (i, j, k) = (c % nx, (c / nx) % ny, c / (nx * ny));
                let (ii, jj, kk) = (i as i64, j as i64, k as i64);
                if k == 0 || !l.open_for_rock(ii, jj, kk - 1) {
                    if set != Set::Hyaloclastite {
                        continue;
                    }
                    // loose: slides down and aside past its repose
                    for (di, dj) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)] {
                        if k > 0 && l.open_for_rock(ii + di, jj + dj, kk) && l.open_for_rock(ii + di, jj + dj, kk - 1) {
                            let to = [(ii + di) as usize, (jj + dj) as usize, k - 1];
                            if taken.insert(l.cell(to[0], to[1], to[2])) {
                                moves.push(([i, j, k], to, set, 1));
                            }
                            break;
                        }
                    }
                    continue;
                }
                let to = [i, j, k - 1];
                if set == Set::Hyaloclastite {
                    if taken.insert(l.cell(i, j, k - 1)) {
                        moves.push(([i, j, k], to, set, 0));
                    }
                    continue;
                }
                // coherent and hanging: its runs along x and y to the cells that stand (held) or to open ends (free)
                let solid = |a: i64, b: i64, e: i64| -> bool { a >= 0 && b >= 0 && a < nx as i64 && b < ny as i64 && e >= 0 && l.solid[l.cell(a as usize, b as usize, e as usize)] != 0 };
                let stands = |a: i64, b: i64, e: i64| -> bool { solid(a, b, e) && (e == 0 || !l.open_for_rock(a, b, e - 1)) };
                let run = |dx: i64, dy: i64| -> (f64, u8) {
                    let (mut n, mut held) = (1usize, 0u8);
                    for dir in [1i64, -1] {
                        let (mut a, mut b) = (ii, jj);
                        loop {
                            a += dir * dx;
                            b += dir * dy;
                            if stands(a, b, kk) {
                                held += 1;
                                break;
                            }
                            if !solid(a, b, kk) || n > 64 {
                                break;
                            }
                            n += 1;
                        }
                    }
                    (n as f64 * h, held)
                };
                let (span_a, held_a) = run(1, 0);
                let (span_b, held_b) = run(0, 1);
                let mut thick = 1usize;
                while (k + thick) < l.region.n[2] && solid(ii, jj, kk + thick as i64) && thick < 64 {
                    thick += 1;
                }
                let rc = roof_check(rho, g, thick as f64 * h, span_a, span_b, held_a, held_b, h, sigma_t);
                // nothing over it and no abutment on either axis: its runs hang from nothing (roof_check's pendant hangs a cell from the
                // rock over it), so it falls whole (judgment: a run held only diagonally or by another row is taken as free)
                let free = thick == 1 && held_a == 0 && held_b == 0;
                if (free || rc.stress > rc.strength) && taken.insert(l.cell(i, j, k - 1)) {
                    moves.push(([i, j, k], to, set, 2));
                }
            }
            if moves.is_empty() {
                break;
            }
            for (from, to, set, kind) in moves {
                if !self.w.l.place_rock(to[0], to[1], to[2], set) {
                    self.shore.refused += 1;
                    continue;
                }
                let at = |c: [usize; 3]| [c[0] as i32, c[1] as i32, c[2] as i32];
                let rk = self.w.dig(from).and_then(|d| d.1);
                if let Some(rk) = rk {
                    let e = rk.book.elements();
                    for x in 0..N_EL {
                        self.w.r.ledger.world_in[x] += e[x];
                    }
                    self.w.r.rocks.insert(at(to), rk);
                }
                if let Some(hc) = self.w.r.heat.cells.remove(&at(from)) {
                    self.w.r.heat.cells.insert(at(to), hc);
                }
                if let Some(ps) = self.w.r.pore_salts.remove(&at(from)) {
                    self.w.r.pore_salts.insert(at(to), ps);
                }
                match kind {
                    0 => self.shore.loose_fell += 1,
                    1 => self.shore.loose_slid += 1,
                    _ => self.shore.coherent_fell += 1,
                }
                if self.shore.events.len() < 200 {
                    self.shore.events.push((self.time_s, kind, from));
                }
            }
        }
        let sealed = self.w.l.sealed_against_lava();
        let n = sealed.len();
        self.shore.sealed_now = n;
        self.shore.sealed_max = self.shore.sealed_max.max(n);
        // LIVE CYCLE v3: the sealed water's bursts
        if self.littoral_on && n > 0 {
            self.shore.sealed_ticks += 1;
            for (c, dp, conf, g, wk, nb, kg) in self.w.l.littoral_bursts(&sealed) {
                self.shore.bursts.push((self.time_s, c, dp, conf, g, wk, nb, kg));
            }
        }
    }

    /// LIVE CYCLE v4: the strengths a bench is weighed with (`bench_fs`): the clasts' friction at their repose (`props::CLAST_REPOSE_DEG`, Lee et al.
    /// 1994's "equivalent to the friction angle"), the coherent rock mass's Mohr-Coulomb fit (Hoek-Brown of the flow's own composition at
    /// `collapse::Params`' GSI, as `shore_settle` reads its tensile strength), the grains' density, the sea's and the melt's, the clasts' packing.
    pub fn bench_ground(&self) -> BenchGround {
        use crate::world::mechanics::collapse::Params;
        let l = &self.w.l;
        let h = l.region.h;
        let rm = l.flow_comp.as_ref().map(|c| crate::world::mechanics::Props::of(c).rock_mass(Params::new(h, l.amb.g).gsi, 0.0));
        BenchGround {
            h,
            z0: l.region.z0,
            rho_s: l.melt.solid_density,
            rho_w: l.amb.water_density,
            rho_l: l.melt.density,
            packing: l.clast_packing.unwrap_or(props::CLAST_PACKING),
            g: l.amb.g,
            tan_loose: self.bench_phi_deg.unwrap_or(props::CLAST_REPOSE_DEG).to_radians().tan(),
            c_rock: rm.map_or(0.0, |r| r.cohesion),
            tan_rock: rm.map_or(0.0, |r| r.friction_deg.to_radians().tan()),
            cracked: self.bench_cracked,
            notches: self.wave_undercut.is_some(),
        }
    }

    /// LIVE CYCLE v7: where the lava's rock stands, for the bench's diagnosis (`bench_check` finds fronts only where a column's highest rock is the lava's
    /// coherent rock and a neighbour is lower by a cell). Counts the made cells (coherent / hyaloclastite) over and under the sea's level, the columns
    /// topped by each, the coherent-topped columns with a lower neighbour (the fronts' sites), and the coherent cells with hyaloclastite over them in
    /// their column (buried). Reads only.
    pub fn bench_census(&self) -> BenchCensus {
        let gr = self.bench_ground();
        let l = &self.w.l;
        let (nx, ny, nz) = (l.region.n[0], l.region.n[1], l.region.n[2]);
        let mut c = BenchCensus::default();
        let mut surf = vec![f64::NEG_INFINITY; nx * ny];
        let mut top_coh = vec![false; nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let col = j * nx + i;
                let mut seen_hy_above = false;
                let mut top_found = false;
                for k in (0..nz).rev() {
                    let idx = l.cell(i, j, k);
                    if l.solid[idx] == 0 {
                        continue;
                    }
                    let zc = gr.z0 + (k as f64 + 0.5) * gr.h;
                    let is_top = !top_found;
                    if is_top {
                        top_found = true;
                        surf[col] = gr.z0 + (k as f64 + 1.0) * gr.h;
                    }
                    match l.made.get(&idx) {
                        Some(Set::Hyaloclastite) => {
                            if zc > 0.0 { c.hy_above += 1 } else { c.hy_below += 1 }
                            if is_top { c.cols_top_hy += 1 }
                            seen_hy_above = true;
                        }
                        Some(_) => {
                            if zc > 0.0 { c.coh_above += 1 } else { c.coh_below += 1 }
                            if seen_hy_above { c.coh_buried += 1 }
                            if is_top {
                                c.cols_top_coh += 1;
                                top_coh[col] = true;
                            }
                        }
                        None => {}
                    }
                }
            }
        }
        // the set floors (open cells holding set lava)
        let rho = l.melt.solid_density;
        let h3 = gr.h.powi(3);
        let mut fl_top = vec![f64::NEG_INFINITY; nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let col = j * nx + i;
                for k in (0..nz).rev() {
                    let idx = l.cell(i, j, k);
                    if l.solid[idx] != 0 {
                        break;
                    }
                    let (fz, gr_g) = (l.frozen_g(i, j, k), l.gran_at(i, j, k));
                    if fz <= 0 {
                        continue;
                    }
                    let coh = ((fz - gr_g).max(0)) as f64 / 1000.0 / rho;
                    let cl = gr_g as f64 / 1000.0 / rho;
                    c.floor_coh_m3 += coh;
                    c.floor_clast_m3 += cl;
                    if fl_top[col] == f64::NEG_INFINITY {
                        // the highest floor in the column, if no solid rock stands over it
                        let above_solid = (k + 1..nz).any(|kk| l.solid[l.cell(i, j, kk)] != 0);
                        if !above_solid {
                            fl_top[col] = if coh >= 0.25 * h3 { gr.z0 + (k as f64 + 0.5) * gr.h } else { f64::NEG_INFINITY };
                            if coh >= 0.25 * h3 {
                                c.floor_cols_coh += 1;
                            }
                        }
                    }
                }
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                if fl_top[j * nx + i] > f64::NEG_INFINITY {
                    let lowr = |a: i64, b: i64| -> bool {
                        if a < 0 || b < 0 || a >= nx as i64 || b >= ny as i64 {
                            return false;
                        }
                        fl_top[j * nx + i] - fl_top[b as usize * nx + a as usize].max(surf[b as usize * nx + a as usize]) >= gr.h - 1.0e-9
                    };
                    let (ii, jj) = (i as i64, j as i64);
                    if lowr(ii + 1, jj) || lowr(ii - 1, jj) || lowr(ii, jj + 1) || lowr(ii, jj - 1) {
                        c.floor_cols_coh_lower += 1;
                    }
                }
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                if !top_coh[j * nx + i] {
                    continue;
                }
                let s = surf[j * nx + i];
                let lower = |a: i64, b: i64| -> bool {
                    if a < 0 || b < 0 || a >= nx as i64 || b >= ny as i64 {
                        return false;
                    }
                    s - surf[b as usize * nx + a as usize] >= gr.h - 1.0e-9
                };
                let (ii, jj) = (i as i64, j as i64);
                if lower(ii + 1, jj) || lower(ii - 1, jj) || lower(ii, jj + 1) || lower(ii, jj - 1) {
                    c.coh_fronts += 1;
                }
            }
        }
        c
    }

    /// LIVE CYCLE v8: where the coherent sheets stand (`bench_sheets` read only, any threshold `min_m`): columns whose highest solid or floor is a sheet of at least
    /// `min_m` of coherent lava; of them over the sea's level, with a lower neighbour by a cell, and by what is right under the sheet's cell: clasts (a made
    /// hyaloclastite cell or a floor holding clasts), the island's own rock, other made rock, nothing (open).
    pub fn sheet_census(&self, min_m: f64) -> String {
        let l = &self.w.l;
        let [nx, ny, nz] = l.region.n;
        let (h, z0) = (l.region.h, l.region.z0);
        let mut top = vec![f64::NEG_INFINITY; nx * ny];
        let mut sheet = vec![false; nx * ny];
        let mut under = vec![0u8; nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                for k in (0..nz).rev() {
                    let idx = l.cell(i, j, k);
                    if l.solid[idx] != 0 {
                        top[c] = z0 + (k as f64 + 1.0) * h;
                        break;
                    }
                    if l.frozen_g(i, j, k) > 0 {
                        let share = self.floor_sheet(i, j, k).map_or(0.0, |f| f.1);
                        top[c] = z0 + (k as f64 + share) * h;
                        if self.floor_sheet(i, j, k).is_some_and(|f| f.0 >= min_m) {
                            sheet[c] = true;
                            under[c] = if k == 0 {
                                3
                            } else {
                                let b = l.cell(i, j, k - 1);
                                if l.solid[b] != 0 {
                                    match l.made.get(&b) {
                                        Some(Set::Hyaloclastite) => 0,
                                        Some(_) => 2,
                                        None => 1,
                                    }
                                } else if l.gran_at(i, j, k - 1) > 0 {
                                    0
                                } else {
                                    3
                                }
                            };
                        }
                        break;
                    }
                }
            }
        }
        let (mut n, mut above, mut lower, mut by) = (0usize, 0usize, 0usize, [0usize; 4]);
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                if !sheet[c] {
                    continue;
                }
                n += 1;
                if top[c] > 0.0 {
                    above += 1;
                }
                by[under[c] as usize] += 1;
                let nb = [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)].iter().any(|&(di, dj)| {
                    let (a, b) = (i as i64 + di, j as i64 + dj);
                    a >= 0 && b >= 0 && a < nx as i64 && b < ny as i64 && top[c] - top[b as usize * nx + a as usize] >= h - 1.0e-9
                });
                if nb {
                    lower += 1;
                }
            }
        }
        format!("{n} columns topped by a sheet of >= {min_m} m ({above} over the sea's level, {lower} with a lower neighbour); under the sheet: clasts {}, the island's rock {}, other made rock {}, nothing {}", by[0], by[1], by[2], by[3])
    }

    /// LIVE CYCLE v8: a cell's set floor read as a bench's sheet: (thickness of its coherent lava as a sheet over the cell's floor, m; the floor's share of the cell;
    /// its clasts' share of its grams; the coherent share of its volume). None where the cell has no floor.
    fn floor_sheet(&self, i: usize, j: usize, k: usize) -> Option<(f64, f64, f64, f64)> {
        let l = &self.w.l;
        let h = l.region.h;
        let (vf, c) = l.floor_of(i, j, k);
        if vf <= 0.0 {
            return None;
        }
        let coh_v = match l.clast_packing {
            Some(p) => vf * (1.0 - c) / ((1.0 - c) + c / p),
            None => vf * (1.0 - c),
        };
        Some((coh_v / (h * h), (vf / (h * h * h)).min(1.0), c, coh_v / vf))
    }

    /// LIVE CYCLE v4: a vertical section's cells down a column (`bench_fs`).
    fn section_col(&self, i: usize, j: usize) -> Vec<SecCell> {
        let l = &self.w.l;
        let nz = l.region.n[2];
        let h3 = l.region.h.powi(3);
        (0..nz)
            .map(|k| {
                let idx = l.cell(i, j, k);
                if l.solid[idx] != 0 {
                    return match l.made.get(&idx) {
                        Some(Set::Hyaloclastite) => SecCell::Loose,
                        Some(_) => SecCell::Coherent,
                        None => SecCell::Old,
                    };
                }
                let fg = l.frozen_g(i, j, k);
                if fg > 0 {
                    let (vf, clasts) = l.floor_of(i, j, k);
                    if let Some((coh_m, share, clasts, coh)) = self.floor_sheet(i, j, k)
                        && self.bench_sheets.is_some_and(|m| coh_m >= m)
                    {
                        return SecCell::Sheet { share, clasts, coh };
                    }
                    return SecCell::Floor { share: (vf / h3).min(1.0), clasts };
                }
                let (_, gl) = l.grams(i, j, k);
                if gl > 0 {
                    return SecCell::Lava { share: (gl as f64 / 1000.0 / l.melt.density / h3).min(1.0) };
                }
                SecCell::Open
            })
            .collect()
    }

    /// LIVE CYCLE v8: a made cell of rock moves to another cell (the rock, its heat and its pore salts with it), as `shore_settle` moves its rubble. False where the
    /// cell it goes to could not take it.
    fn move_rock(&mut self, from: [usize; 3], to: [usize; 3], set: Set) -> bool {
        if !self.w.l.place_rock(to[0], to[1], to[2], set) {
            self.shore.refused += 1;
            return false;
        }
        let at = |c: [usize; 3]| [c[0] as i32, c[1] as i32, c[2] as i32];
        let rk = self.w.dig(from).and_then(|d| d.1);
        if let Some(rk) = rk {
            let e = rk.book.elements();
            for x in 0..N_EL {
                self.w.r.ledger.world_in[x] += e[x];
            }
            self.w.r.rocks.insert(at(to), rk);
        }
        if let Some(hc) = self.w.r.heat.cells.remove(&at(from)) {
            self.w.r.heat.cells.insert(at(to), hc);
        }
        if let Some(ps) = self.w.r.pore_salts.remove(&at(from)) {
            self.w.r.pore_salts.insert(at(to), ps);
        }
        true
    }

    /// LIVE CYCLE v8: the waves' undercut (`wave_undercut`), `dt` s. Every exposed face of the clast foundation in the surf zone (a made hyaloclastite cell, or a
    /// floor holding clasts, with an open cell beside it, its centre within `hs_m` of the sea's level) is cut back at Sunamura's notch rate
    /// (`WaveCut::rate_m_s`): a floor gives up its clasts' share (`dX / h` of them, `Liquids::floor_fall`, they come to rest at their repose); a made cell carries
    /// its notch depth until a cell's worth has gone, then falls to the cell beside it and under it and slides on from there (`shore_settle`). No mass leaves the
    /// box: it is the pile's own rubble moved down the front, so the books are the move's.
    pub fn undercut(&mut self, dt: f64) {
        let Some(wc) = self.wave_undercut.as_ref() else { return };
        let (hs, rate) = (wc.hs_m, wc.rate_m_s(self.w.l.amb.water_density, self.w.l.amb.g));
        if rate <= 0.0 || dt <= 0.0 {
            return;
        }
        let h = self.w.l.region.h;
        let passes = ((rate * dt) / (0.5 * h)).ceil().max(1.0) as usize;
        let x = rate * dt / passes as f64;
        let [nx, ny, nz] = self.w.l.region.n;
        let z0 = self.w.l.region.z0;
        for _ in 0..passes {
            let mut made_cells: Vec<([usize; 3], [usize; 3])> = Vec::new();
            let mut floors: Vec<[usize; 3]> = Vec::new();
            {
                let l = &self.w.l;
                for k in 0..nz {
                    let zc = z0 + (k as f64 + 0.5) * h;
                    if zc < -hs || zc > hs {
                        continue;
                    }
                    for j in 0..ny {
                        for i in 0..nx {
                            let idx = l.cell(i, j, k);
                            let exposed = || -> Option<[usize; 3]> {
                                for (di, dj) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)] {
                                    if l.open_for_rock(i as i64 + di, j as i64 + dj, k as i64) {
                                        return Some([(i as i64 + di) as usize, (j as i64 + dj) as usize, k]);
                                    }
                                }
                                None
                            };
                            if l.solid[idx] != 0 {
                                if l.made.get(&idx) == Some(&Set::Hyaloclastite)
                                    && let Some(side) = exposed()
                                {
                                    made_cells.push(([i, j, k], side));
                                }
                            } else if l.gran_at(i, j, k) > 0 && exposed().is_some() {
                                floors.push([i, j, k]);
                            }
                        }
                    }
                }
            }
            self.shore.notch_m += x * (made_cells.len() + floors.len()) as f64;
            for c in floors {
                if let Some((g, _)) = self.w.l.floor_fall(c[0], c[1], c[2], false, x / h) {
                    self.shore.notch_floor_g += g;
                }
            }
            for (c, side) in made_cells {
                let idx = self.w.l.cell(c[0], c[1], c[2]);
                let acc = {
                    let wc = self.wave_undercut.as_mut().expect("on");
                    let a = wc.acc.entry(idx).or_insert(0.0);
                    *a += x;
                    *a
                };
                if acc < h {
                    continue;
                }
                // the cell falls: to the open cell beside it, then straight down while the cell under is open
                let mut to = side;
                while to[2] > 0 && self.w.l.open_for_rock(to[0] as i64, to[1] as i64, to[2] as i64 - 1) {
                    to[2] -= 1;
                }
                if self.move_rock(c, to, Set::Hyaloclastite) {
                    self.shore.notch_cells += 1;
                    if let Some(wc) = self.wave_undercut.as_mut() {
                        wc.acc.remove(&idx);
                    }
                }
            }
        }
    }

    /// LIVE CYCLE v4: Mattox & Mangan 1997's bench collapse (cycle2-littoral.md 1b: "the leading edge of the delta becomes prone to catastrophic
    /// collapse"; HVO, cycle4-bench-collapse.md: "Lava deltas are inherently unstable. They are typically built on top of loose rock fragments that
    /// form when the incoming lava hits cold ocean water and shatters. As the lava delta grows, this poor foundation cannot support the added weight, and partial or
    /// wholesale collapse sends chunks sliding into the sea"). Every edge of the
    /// lava's coherent rock (a column topped by it, a column beside it lower by a cell or more) is a front; each front's sections inland of it
    /// are weighed by `bench_fs` (the bench's own weight and the clasts' under it against the plane's strength). A wedge with a factor of safety
    /// under 1 fails: its cells over the plane become loose rock (rubble) and fall and slide down the front (`shore_settle`); liquid lava in it
    /// meets the sea (`Liquids::tephra_jet`, Mattox & Mangan's ~0.15 water/melt); the scarp's rock left hotter than the sea needs to boil at
    /// their contact (their "rock must be at a temperature between 160 and 190 °C"; 190 C taken) is counted as a lithic blast's (not thrown).
    pub fn bench_check(&mut self) {
        let gr = self.bench_ground();
        let (nx, ny, nz) = (self.w.l.region.n[0], self.w.l.region.n[1], self.w.l.region.n[2]);
        let h = gr.h;
        // the columns' surfaces (their highest solid cell, set floor or lava) and whether their highest rock is the lava's coherent rock (the bench:
        // the flow over it, in channels or tubes, rides on it)
        let mut top_coh = vec![false; nx * ny];
        let mut sheet_top = vec![false; nx * ny];
        let mut surf = vec![f64::NEG_INFINITY; nx * ny];
        {
            let l = &self.w.l;
            for j in 0..ny {
                for i in 0..nx {
                    let c = j * nx + i;
                    for k in (0..nz).rev() {
                        let idx = l.cell(i, j, k);
                        if l.solid[idx] != 0 {
                            top_coh[c] = matches!(l.made.get(&idx), Some(s) if *s != Set::Hyaloclastite);
                            if surf[c] == f64::NEG_INFINITY {
                                surf[c] = gr.z0 + (k as f64 + 1.0) * h;
                            }
                            break;
                        }
                        if surf[c] == f64::NEG_INFINITY && (l.frozen_g(i, j, k) > 0 || l.grams(i, j, k).1 > 0) {
                            surf[c] = gr.z0 + k as f64 * h;
                        }
                        // LIVE CYCLE v8 (`bench_sheets`): a floor holding a sheet of coherent lava thick enough is the bench's rock, over the clasts under it
                        if let Some(min_m) = self.bench_sheets
                            && l.frozen_g(i, j, k) > 0
                            && let Some((coh_m, share, _, _)) = self.floor_sheet(i, j, k)
                            && coh_m >= min_m
                        {
                            top_coh[c] = true;
                            sheet_top[c] = true;
                            surf[c] = gr.z0 + (k as f64 + share) * h;
                            break;
                        }
                        // a set floor under the flow is not a bench's rock
                        if l.frozen_g(i, j, k) > 0 {
                            // LIVE CYCLE v7 (`bench_floors`): a floor of mostly coherent lava (a crust short of a whole 2 m cell) over the lava's rock is that
                            // rock's top, not a clast floor: the bench stands under it (cells of 2 m cannot hold a 0.5 m crust as rock)
                            if self.bench_floors && 2 * l.gran_at(i, j, k) <= l.frozen_g(i, j, k) {
                                continue;
                            }
                            break;
                        }
                    }
                }
            }
        }
        let mut fs_min = f64::INFINITY;
        let mut fails: Vec<([usize; 2], (usize, i64), usize, f64, f64, f64)> = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                if !top_coh[j * nx + i] {
                    continue;
                }
                for (axis, side) in [(0usize, 1i64), (0, -1), (1, 1), (1, -1)] {
                    let step = |m: i64| -> Option<(usize, usize)> {
                        let (a, b) = if axis == 0 { (i as i64 + side * m, j as i64) } else { (i as i64, j as i64 + side * m) };
                        (a >= 0 && b >= 0 && a < nx as i64 && b < ny as i64).then_some((a as usize, b as usize))
                    };
                    let Some((fi, fj)) = step(1) else { continue };
                    // LIVE CYCLE v8: a bench of sheets is thinner than a cell, and a clast pile at its repose drops under a cell between columns (h tan 35 deg =
                    // 1.4 m of a 2 m cell): its front is where the sheet stands a sheet's thickness (`bench_sheets`) over the column beside it
                    let need = if sheet_top[j * nx + i] { self.bench_sheets.unwrap_or(h).min(h) - 1.0e-9 } else { h - 1.0e-9 };
                    if surf[j * nx + i] - surf[fj * nx + fi] < need {
                        continue;
                    }
                    let back: Vec<Vec<SecCell>> = (0..24).map_while(|m| step(-m)).map(|(a, b)| self.section_col(a, b)).collect();
                    let front: Vec<Vec<SecCell>> = (1..48).map_while(step).map(|(a, b)| self.section_col(a, b)).collect();
                    self.shore.wedges += 1;
                    if self.bench_sheets.is_some() {
                        self.shore.sheet_fronts += 1;
                    }
                    if let Some((fs, lb, dip, zb)) = bench_fs(&back, &front, &gr) {
                        fs_min = fs_min.min(fs);
                        // judgment: 1e-6 under 1 (a front at its repose sits at 1 to rounding: `bench_fs`'s sums are not exact)
                        if fs < 1.0 - 1.0e-6 {
                            fails.push(([i, j], (axis, side), lb, dip, fs, zb));
                        }
                    }
                }
            }
        }
        self.shore.fs_min = fs_min;
        // the failed wedges, in order: each strip's cells over its plane to rubble
        let mut done = std::collections::BTreeSet::new();
        for ([i, j], (axis, side), lb, dip, fs, z_back) in fails {
            let t = dip.to_radians().tan();
            let col_at = |m: i64| -> Option<(usize, usize)> {
                let (a, b) = if axis == 0 { (i as i64 + side * m, j as i64) } else { (i as i64, j as i64 + side * m) };
                (a >= 0 && b >= 0 && a < nx as i64 && b < ny as i64).then_some((a as usize, b as usize))
            };
            let mut ev = Bench { t_s: self.time_s, edge: [i, j], dir: (axis, side), back_m: lb as f64 * h, dip_deg: dip, fs, ..Default::default() };
            let mut jets: Vec<[usize; 3]> = Vec::new();
            let mut sheets: Vec<[usize; 3]> = Vec::new();
            let mut scarp: Vec<[usize; 3]> = Vec::new();
            let mut m = -(lb as i64 - 1);
            let mut x = 0.0;
            while let Some((a, b)) = col_at(m) {
                let zp = z_back - t * x;
                if m > 0 && zp >= surf[b * nx + a] {
                    break;
                }
                if surf[b * nx + a] > 0.0 && zp < surf[b * nx + a] {
                    ev.land_m2 += h * h;
                }
                for k in 0..nz {
                    let zc = gr.z0 + (k as f64 + 0.5) * h;
                    let l = &self.w.l;
                    let idx = l.cell(a, b, k);
                    if zc <= zp {
                        // the scarp: the lava's rock just under the plane
                        if zc > zp - h && l.made.contains_key(&idx) {
                            scarp.push([a, b, k]);
                        }
                        continue;
                    }
                    if !done.insert(idx) {
                        continue;
                    }
                    if let Some(&set) = l.made.get(&idx) {
                        ev.cells += 1;
                        if set != Set::Hyaloclastite {
                            ev.coherent += 1;
                        }
                        ev.mass_t += gr.rho_s * h * h * h / 1000.0 * if set == Set::Hyaloclastite { gr.packing } else { 1.0 };
                        self.w.l.made.insert(idx, Set::Hyaloclastite);
                    } else if l.solid[idx] == 0 && l.grams(a, b, k).1 > 0 {
                        jets.push([a, b, k]);
                    }
                    // LIVE CYCLE v8: a floor over the plane falls with the wedge (its sheet shatters into clasts that slide to their repose)
                    if self.bench_sheets.is_some() && self.w.l.solid[idx] == 0 && self.w.l.frozen_g(a, b, k) > 0 {
                        let mid = gr.z0 + (k as f64 + 0.5 * self.floor_sheet(a, b, k).map_or(1.0, |f| f.1)) * h;
                        if mid > zp {
                            sheets.push([a, b, k]);
                            ev.cells += 1;
                            if self.floor_sheet(a, b, k).is_some_and(|f| f.3 > 0.5) {
                                ev.coherent += 1;
                            }
                        }
                    }
                }
                if m == 0 {
                    ev.bench_m = surf[b * nx + a] - zp;
                }
                m += 1;
                x += h;
            }
            if ev.cells == 0 {
                continue;
            }
            for c in sheets {
                if let Some((g, gc)) = self.w.l.floor_fall(c[0], c[1], c[2], true, 1.0) {
                    ev.mass_t += g as f64 / 1.0e6;
                    self.shore.shattered_g += gc;
                }
            }
            for c in jets {
                if let Some((kg, g, q, work)) = self.w.l.tephra_jet(c[0], c[1], c[2], LITTORAL_WATER_ROCK) {
                    self.shore.explosions.push(Burst { t_s: self.time_s, kind: 0, cell: c, mass_kg: kg, steam_kg: g as f64 / 1000.0, heat_j: q, work_j_kg: work / kg.max(1e-9) });
                }
            }
            for c in scarp {
                let v = [c[0] as i32, c[1] as i32, c[2] as i32];
                if let Some(hc) = self.w.r.heat.cells.get(&v)
                    && hc.t > LITHIC_ROCK_K
                {
                    self.shore.explosions.push(Burst { t_s: self.time_s, kind: 1, cell: c, mass_kg: gr.rho_s * h * h * h, ..Default::default() });
                }
            }
            self.shore.benches.push(ev);
        }
    }

    pub fn tick(&mut self, dt: f64) {
        // 1. the wire, with the rain that fell since the last tick
        let t0 = std::time::Instant::now();
        // the weather's rain over the region still to hand, spread over the time to the next exchange
        let air_g = (self.air_rain_rate * dt).min(self.air_rain_left_g).max(0.0);
        self.air_rain_left_g -= air_g;
        let r = self.w.l.region;
        let cols = (r.n[0] * r.n[1]) as f64;
        self.fall.rate = air_g / 1000.0 / (cols * r.h * r.h) / dt;
        self.fall.dt = dt;
        self.books.air_rain_handed_g += air_g;
        self.books.rain_handed_g += air_g + self.fall.g_col.iter().sum::<i64>() as f64;
        let fall = std::mem::take(&mut self.fall);
        self.vent_guard();
        self.w.tick(dt, dt, Some(&fall));
        if self.lava_off.is_none() {
            let off = self.lava_book();
            if off != 0 {
                self.lava_off = Some((self.time_s + dt, off));
            }
        }
        self.fall = Fall { g_col: vec![0; fall.g_col.len()], rate: 0.0, ..fall };
        self.undercut(dt);
        if self.bench_on && self.time_s + dt - self.bench_at_s >= self.bench_every_s - 1.0e-9 {
            self.bench_at_s = self.time_s + dt;
            self.bench_check();
        }
        if self.shore_on {
            self.shore_settle();
        }
        let lin = self.w.l.ledger.lava_in_g;
        let d = lin - self.lava_in_last_g;
        self.lava_in_last_g = lin;
        self.books.lava_in_g += d;
        self.books.lava_in_j += d as f64 / 1000.0 * props::lava_enthalpy(self.opts.lava_t_k, props::crystals_eq(self.opts.lava_t_k));
        self.cost_s[0] += t0.elapsed().as_secs_f64();
        // 2. what the boiling left
        let t0 = std::time::Instant::now();
        self.salts();
        self.cost_s[1] += t0.elapsed().as_secs_f64();
        // 3. the plume's rain
        let t0 = std::time::Instant::now();
        if self.opts.plume_rain {
            self.plume_rain(dt);
        }
        self.cost_s[2] += t0.elapsed().as_secs_f64();
        self.time_s += dt;
        // 4. the weather
        if self.time_s - self.air_at_s >= self.opts.air_every_s - 1.0e-9 {
            let t0 = std::time::Instant::now();
            let span = self.time_s - self.air_at_s;
            self.exchange_air(span);
            self.air_at_s = self.time_s;
            self.cost_s[3] += t0.elapsed().as_secs_f64();
        }
    }

    /// What the boiling left (step 2 of a tick). The boilings the liquid logged are counted (`steam_made_g`, by where). The salt
    /// is the liquid's own (LIVE CYCLE v2: carried per cell with the water, `Liquids::salt`): where it laid crust (its water boiled
    /// dry, or past halite's onset) the sea's solutes of that many mg (`salt_mol_per_mg`) leave the body there and are laid as a
    /// crust (`React::pore_salts`); the crust's magnesium chloride (`hcl_share` of it) goes to the air as HCl (`Ledger::air`), with
    /// the hydrogen of the water that hydrolysed it (MgCl2 + H2O = MgO + 2 HCl: a mole of water per two of HCl, its oxygen left in
    /// the crust as MgO). Where water came back and dissolved crust, its share of the moles laid there goes back to the body.
    /// Condensate is fresh: water that boils and condenses again lays no salt the second time.
    pub fn salts(&mut self) {
        let Some(log) = self.w.l.boil_log.as_mut().map(std::mem::take) else { return };
        for b in log {
            self.books.steam_made_g += b.g;
            self.books.boil_band_g[self.w.l.region.depth_band(b.cell[2])] += b.g;
            for a in 0..3 {
                self.books.boil_moment[a] += b.g as f64 * b.cell[a] as f64;
            }
            if b.dry {
                self.books.steam_dry_g += b.g;
            }
        }
        let Some(log) = self.w.l.crust_log.as_mut().map(std::mem::take) else { return };
        // v5: the share of this tick's steam that left the water, and the equilibrium's room in the steam that left (moles of HCl)
        let led = &self.w.l.ledger;
        let now = [led.boiled_g, led.recondensed_g, led.trapped_g];
        let dg = [now[0] - self.hcl_prev[0], now[1] - self.hcl_prev[1], now[2] - self.hcl_prev[2]];
        self.hcl_prev = now;
        let made_g = dg[0] + dg[1] + dg[2];
        let esc = if self.hcl_steam && made_g > 0 { (dg[0] as f64 / made_g as f64).clamp(0.0, 1.0) } else { 1.0 };
        let mut eq_room = if self.hcl_eq_k > 0.0 { (dg[0] as f64 / 18.015) * props::hcl_equilibrium(self.hcl_eq_k, 101_325.0) + self.books.hcl_room } else { f64::INFINITY };
        let [nx, ny, nz] = self.w.l.region.n;
        let (h_i, o_i, cl_i, mg_i) = (El::H as usize, El::O as usize, El::Cl as usize, El::Mg as usize);
        for ([i, j, k], mg) in log {
            let at = [i as i32, j as i32, k as i32];
            // the body the water was in: the cell's, else a neighbour's (a dry cell is in none), else the largest
            let idx = (k * ny + j) * nx + i;
            let mut body = self.w.cp.body_of(idx);
            if body.is_none() {
                for (axis, side) in [(0usize, 1i64), (0, -1), (1, 1), (1, -1), (2, 1), (2, -1)] {
                    let mut c = [i as i64, j as i64, k as i64];
                    c[axis] += side;
                    if c.iter().zip([nx, ny, nz]).any(|(&v, n)| v < 0 || v >= n as i64) {
                        continue;
                    }
                    if let Some(bb) = self.w.cp.body_of((c[2] as usize * ny + c[1] as usize) * nx + c[0] as usize) {
                        body = Some(bb);
                        break;
                    }
                }
            }
            let bodies = &self.w.r.bodies;
            let body = body.filter(|&b| b < bodies.len()).or_else(|| (0..bodies.len()).max_by(|&a, &b| bodies[a].book.kg().total_cmp(&bodies[b].book.kg())));
            let Some(bi) = body else { continue };
            if mg < 0 {
                // dissolved again: the cell's share of what was laid there goes back to the body (what of it the pores still hold)
                let had = self.books.crust_mg_at.get(&at).copied().unwrap_or(0);
                if had <= 0 {
                    continue;
                }
                let d = (-mg).min(had);
                let mine = self.books.crust_at.entry(at).or_insert([0; N_EL]);
                let slot = self.w.r.pore_salts.entry(at).or_insert([0; N_EL]);
                let bk = &mut self.w.r.bodies[bi].book.el;
                for e in 0..N_EL {
                    let want = if d == had { mine[e] } else { (i128::from(mine[e]) * i128::from(d) / i128::from(had)) as i64 };
                    let back = want.min(slot[e]).max(0);
                    slot[e] -= back;
                    mine[e] -= back;
                    bk[e] += back;
                    self.books.crust_back_mol[e] += back;
                }
                if slot.iter().all(|&v| v == 0) {
                    self.w.r.pore_salts.remove(&at);
                }
                self.books.crust_back_mg += d;
                if d == had {
                    self.books.crust_mg_at.remove(&at);
                    self.books.crust_at.remove(&at);
                } else {
                    self.books.crust_mg_at.insert(at, had - d);
                }
                continue;
            }
            // laid: the sea's solutes of `mg`, out of the body (what it has)
            let (brine, water, rest) = self.w.r.bodies[bi].book.split();
            let mut take = [0i64; N_EL];
            for e in 0..N_EL {
                let spare = if e == h_i || e == o_i { 0 } else { rest[e] };
                let have = (brine[e] + spare).max(0);
                let want = mg as f64 * self.salt_mol_per_mg[e] + self.books.salt_carry[e];
                let n = (want.floor() as i64).clamp(0, have);
                self.books.salt_carry[e] = want - n as f64;
                take[e] = n;
            }
            self.books.crust_laid_mg += mg;
            *self.books.crust_mg_at.entry(at).or_insert(0) += mg;
            // the crust's magnesium chloride hydrolysed: two HCl owed per Mg laid (`hcl_share` of them, carried as a fraction), sent as whole
            // pairs from the chloride the crust holds at the cell, with the hydrogen of one mole of the body's water per pair, its oxygen left in
            // the crust as MgO
            let owed = 2.0 * take[mg_i] as f64 * self.opts.hcl_share;
            self.books.hcl_owed += owed;
            let by_steam = owed * (1.0 - esc);
            let mut want = owed - by_steam;
            let by_eq = (want - eq_room.max(0.0)).max(0.0);
            want -= by_eq;
            if eq_room.is_finite() {
                eq_room -= want;
            }
            self.books.hcl_back_steam += by_steam;
            self.books.hcl_back_eq += by_eq;
            self.books.hcl_carry += want;
            let cl_here = self.w.r.pore_salts.get(&at).map_or(0, |e| e[cl_i]) + take[cl_i];
            let mut hcl = (self.books.hcl_carry.floor() as i64).min(cl_here).min(2 * (water - 1)).max(0);
            hcl -= hcl % 2;
            self.books.hcl_carry -= hcl as f64;
            let bk = &mut self.w.r.bodies[bi].book.el;
            for e in 0..N_EL {
                bk[e] -= take[e];
            }
            bk[h_i] -= hcl;
            bk[o_i] -= hcl / 2;
            take[cl_i] -= hcl;
            take[o_i] += hcl / 2;
            self.w.r.ledger.air[cl_i] += i128::from(hcl);
            self.w.r.ledger.air[h_i] += i128::from(hcl);
            self.books.hcl_mol += hcl;
            let slot = self.w.r.pore_salts.entry(at).or_insert([0; N_EL]);
            let mine = self.books.crust_at.entry(at).or_insert([0; N_EL]);
            for e in 0..N_EL {
                slot[e] += take[e];
                mine[e] += take[e];
                self.books.crust_mol[e] += take[e];
            }
        }
        if eq_room.is_finite() {
            self.books.hcl_room = eq_room.max(0.0);
        }
    }

    /// The plume's rain (step 3 of a tick): in every gas cell holding mist past `KESSLER_LWC`, `1 - exp(-KESSLER_C1 dt)` of the excess turns to
    /// rain (whole grams taken out of the liquid's air, `Liquids::take_mist`; the fractions carried per cell); it falls at WRF's speed for the
    /// column's rain (the flux over its fall speed, solved together), drifting with the box's wind, onto the region's column it reaches (next
    /// tick's `Fall`) or beyond the box. Judgments: the drops do not evaporate on the way down, nor collect the mist they pass.
    pub fn plume_rain(&mut self, dt: f64) {
        let l = &mut self.w.l;
        let (gx, gy, gz) = (l.gas.n[0], l.gas.n[1], l.gas.n[2]);
        let gh = l.gas.h;
        let vol = gh * gh * gh;
        let rho_air = l.amb.air_density(l.amb.t_k);
        let r = l.region;
        // per gas column: grams turned to rain and their mean height
        let mut col_g = vec![0i64; gx * gy];
        let mut col_zg = vec![0.0f64; gx * gy];
        let keep = (-KESSLER_C1 * dt).exp();
        let mist0 = l.gas.totals_mg().1;
        for gk in 0..gz {
            for gj in 0..gy {
                for gi in 0..gx {
                    let c = (gk * gy + gj) * gx + gi;
                    let mist_kg = l.gas.mist[c].max(0) as f64 * 1.0e-6;
                    let over = mist_kg - KESSLER_LWC * vol;
                    if over <= 0.0 {
                        continue;
                    }
                    let want = over * (1.0 - keep) * 1000.0 + self.books.rain_carry[c];
                    let g = want.floor() as i64;
                    let got = l.take_mist(c, g);
                    self.books.rain_carry[c] = want - got as f64;
                    if got > 0 {
                        col_g[gj * gx + gi] += got;
                        col_zg[gj * gx + gi] += got as f64 * (r.z0 + (gk as f64 + 0.5) * gh);
                    }
                }
            }
        }
        self.books.rain_mist_drop_mg += mist0 - l.gas.totals_mg().1;
        let wind = l.gas.wind;
        for gj in 0..gy {
            for gi in 0..gx {
                let g = col_g[gj * gx + gi];
                if g == 0 {
                    continue;
                }
                self.books.plume_rain_g += g;
                let z = col_zg[gj * gx + gi] / g as f64;
                let (x, y) = l.gas.col_xy(&r, gi, gj);
                // its fall speed: the rain flux F (kg/s) over the column's area at its speed v holds F / (A v) kg/m3 of rain
                let flux = g as f64 / 1000.0 / dt;
                let mut v = 5.0f64;
                for _ in 0..30 {
                    let rc = flux / (gh * gh * v);
                    v = (VT_A * (1.0e-3 * rc).powf(VT_B) * (RHO_FALL_REF / rho_air).sqrt()).clamp(0.1, 15.0);
                }
                let fall_s = z.max(0.0) / v;
                let (xl, yl) = (x + wind[0] * fall_s, y + wind[1] * fall_s);
                let (i, j) = (((xl - r.x0) / r.h).floor(), ((yl - r.y0) / r.h).floor());
                if i >= 0.0 && j >= 0.0 && (i as usize) < r.n[0] && (j as usize) < r.n[1] {
                    self.fall.g_col[j as usize * r.n[0] + i as usize] += g;
                    self.books.plume_rain_region_g += g;
                } else {
                    self.books.plume_rain_beyond_g += g;
                }
            }
        }
    }

    /// The hand-over with the weather (step 4 of a tick), `span` seconds since the last: the vapour to its cells, its step (and its twin's),
    /// and its rain over the region since, to be handed over the next `span`.
    pub fn exchange_air(&mut self, span: f64) {
        let Some(a) = self.air.as_mut() else { return };
        let ar = AtmosRunoff::read(a);
        let out = self.w.vapour_to_air(&ar);
        for (c, mg) in out {
            *self.books.to_air_owed_mg.entry(c).or_insert(0) += mg;
        }
        let owed: Vec<(usize, i64)> = self.books.to_air_owed_mg.iter().map(|(&c, &m)| (c, m)).filter(|&(_, m)| m > 0).collect();
        for (c, mg) in owed {
            let h0 = a.acc.from_below_heat;
            a.from_below(c, mg as f64 * 1.0e-6);
            self.books.to_air_latent_j += a.acc.from_below_heat - h0;
            self.books.to_air_mg += mg;
            self.books.to_air_owed_mg.insert(c, 0);
        }
        a.step(span);
        if let Some(t) = self.twin.as_mut() {
            t.step(span);
        }
        // the weather's rain on its cells under the region since the last exchange: the region's share of it (by the columns each cell holds)
        let r = self.w.l.region;
        let col_area = r.h * r.h;
        let mut kg = 0.0;
        for (&c, &n) in &self.air_cells {
            let now = a.s.rain[c] + a.s.snowfall[c];
            let before = self.air_rain_seen.insert(c, now).unwrap_or(now);
            let fell_kg_m2 = (now - before).max(0.0);
            if fell_kg_m2 <= 0.0 {
                continue;
            }
            let share_kg = fell_kg_m2 * n as f64 * col_area;
            // out of the weather's land bucket where it lies on land (the same asked of the twin); over its sea the rain has left its books
            let cell_area = a.m.grid.area(c / a.m.grid.nx);
            let got = if a.s.kind[c] == crate::world::atmos::Kind::Land {
                let t = a.drain_soil(c, share_kg / cell_area) * cell_area;
                if let Some(tw) = self.twin.as_mut() {
                    tw.drain_soil(c, share_kg / cell_area);
                }
                t
            } else {
                share_kg
            };
            kg += got;
        }
        self.books.air_rain_kg += kg;
        self.air_rain_left_g += kg * 1000.0;
        self.air_rain_rate = self.air_rain_left_g / span.max(1.0e-9);
    }

    /// The cycle's measures now (see `Measure`). `ground0` is each region column's ground height at the start (m over the sea).
    pub fn measure(&self, ground0: &[f64]) -> Measure {
        let l = &self.w.l;
        let r = l.region;
        let [nx, ny, nz] = r.n;
        let mut m = Measure { time_s: self.time_s, ..Default::default() };
        let (ll, lf, lr) = l.lava_total_g();
        m.lava_in_kg = self.books.lava_in_g as f64 / 1000.0;
        m.lava_liquid_kg = ll as f64 / 1000.0;
        m.lava_set_kg = (lf + lr) as f64 / 1000.0;
        let solid_kg = l.melt.solid_density * r.h * r.h * r.h;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let idx = (k * ny + j) * nx + i;
                    if let Some(set) = l.made.get(&idx) {
                        m.set_kg[set_i(*set)] += solid_kg;
                    }
                    let fg = l.frozen_g(i, j, k);
                    if fg > 0
                        && let Some(set) = l.frozen_texture(i, j, k)
                    {
                        m.set_kg[set_i(set)] += fg as f64 / 1000.0;
                    }
                }
            }
        }
        let led = l.ledger;
        m.steam_made_kg = self.books.steam_made_g as f64 / 1000.0;
        m.steam_out_kg = led.boiled_g as f64 / 1000.0;
        m.steam_recondensed_kg = led.recondensed_g as f64 / 1000.0;
        m.steam_trapped_kg = led.trapped_g as f64 / 1000.0;
        let (_, vap, mist) = l.water_total_g();
        m.air_vapour_kg = vap as f64 * 1.0e-6;
        m.air_mist_kg = mist as f64 * 1.0e-6;
        m.mist_back_kg = led.returned_g as f64 / 1000.0;
        m.plume_rain_region_kg = self.books.plume_rain_region_g as f64 / 1000.0;
        m.plume_rain_beyond_kg = self.books.plume_rain_beyond_g as f64 / 1000.0;
        m.escaped_kg = l.gas.escaped_mg as f64 * 1.0e-6;
        m.to_weather_kg = self.books.to_air_mg as f64 * 1.0e-6;
        let gb = &self.w.gr.book;
        m.rain_fallen_kg = gb.rain_fallen_g as f64 / 1000.0;
        m.rain_soaked_kg = gb.rain_g.values().sum::<i64>() as f64 / 1000.0;
        m.rain_liquid_kg = gb.rain_liquid_g as f64 / 1000.0;
        m.weather_rain_kg = self.books.air_rain_handed_g / 1000.0;
        m.ground_to_liquid_kg = (led.ground_in_g - led.ground_out_g) as f64 / 1000.0;
        for j in 0..ny {
            for i in 0..nx {
                if ground0[j * nx + i] < 0.0 {
                    continue;
                }
                for k in 0..nz {
                    if r.z0 + (k as f64 + 0.5) * r.h < 0.0 {
                        continue;
                    }
                    m.water_on_land_kg += l.grams(i, j, k).0 as f64 / 1000.0;
                }
            }
        }
        m.crust_na_mol = self.books.crust_mol[El::Na as usize];
        m.crust_cl_mol = self.books.crust_mol[El::Cl as usize];
        m.crust_total_mol = self.books.crust_mol.iter().sum();
        m.hcl_mol = self.books.hcl_mol;
        // new land: the top of lava (liquid or set) in a column over the sea's level, where the ground was under it
        for j in 0..ny {
            for i in 0..nx {
                if ground0[j * nx + i] >= 0.0 {
                    continue;
                }
                // the lava's surface: the top of the highest cell holding it, by the share of the cell it fills (whole for rock it made)
                let mut lava_top: Option<f64> = None;
                for k in 0..nz {
                    let idx = (k * ny + j) * nx + i;
                    let fill = if l.made.contains_key(&idx) {
                        1.0
                    } else {
                        let (_, fl, ff) = l.fills(i, j, k);
                        (fl + ff).min(1.0)
                    };
                    if fill > 0.0 {
                        lava_top = Some(r.z0 + (k as f64 + fill) * r.h);
                    }
                }
                if let Some(z) = lava_top {
                    m.sea_floor_covered_m2 += r.h * r.h;
                    if z > 0.0 {
                        m.new_land_m2 += r.h * r.h;
                    }
                }
            }
        }
        m
    }

    /// The lava's heat by path (see `Heat`). `t0_water_k` is the water's starting temperature.
    pub fn heat(&self, t0_water_k: f64) -> Heat {
        let l = &self.w.l;
        let led = l.ledger;
        let [nx, ny, nz] = l.region.n;
        let mut now = 0.0;
        let mut sens = 0.0;
        let cw = l.amb.water_cp;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let (gw, gl) = l.grams(i, j, k);
                    if gw == 0 && gl == 0 {
                        continue;
                    }
                    let (tw, tl, xl, _) = l.cell_heat(i, j, k);
                    if gl > 0 {
                        now += gl as f64 / 1000.0 * props::lava_enthalpy(tl, xl);
                    }
                    if gw > 0 {
                        sens += gw as f64 / 1000.0 * cw * (tw - t0_water_k);
                    }
                }
            }
        }
        let mut h = Heat {
            lava_in_j: self.books.lava_in_j,
            lava_now_j: now,
            lava_set_j: led.lava_set_j,
            radiated_j: led.radiated_j,
            convected_j: led.convected_j,
            ground_j: led.ground_j,
            to_water_j: led.lava_to_water_j,
            latent_j: led.latent_j,
            water_sensible_j: sens,
            steam_out_j: led.steam_out_j,
            to_weather_latent_j: self.books.to_air_latent_j,
            residual_j: 0.0,
        };
        h.residual_j = h.lava_in_j - (h.lava_now_j + h.lava_set_j + h.radiated_j + h.convected_j + h.ground_j + h.to_water_j);
        if led.lava_out_j != 0.0 {
            // LIVE CYCLE v4: what left through the walls (`Liquids::lava_walls`)
            h.residual_j -= led.lava_out_j;
        }
        h
    }

    /// The plume in the box's air (see `Plume`).
    pub fn plume(&self) -> Plume {
        let g = &self.w.l.gas;
        let r = self.w.l.region;
        let (gx, gy, gz) = (g.n[0], g.n[1], g.n[2]);
        let layer = gx * gy;
        let prof = g.amb_t.clone().unwrap_or_else(|| vec![g.t_amb; gz]);
        let mut p = Plume::default();
        for k in 0..gz {
            p.z_m.push(r.z0 + (k as f64 + 0.5) * g.h);
            let (mut v, mut m, mut dtk, mut wm) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for c in k * layer..(k + 1) * layer {
                if g.open[c] == 0 {
                    continue;
                }
                v += g.vap[c] as f64 * 1.0e-6;
                m += g.mist[c] as f64 * 1.0e-6;
                dtk = dtk.max(f64::from(g.t[c] - prof[k]));
                let (i, j) = ((c - k * layer) % gx, (c - k * layer) / gx);
                wm = wm.max(0.5 * f64::from(g.w[(k * gy + j) * gx + i] + g.w[((k + 1) * gy + j) * gx + i]));
            }
            p.vapour_kg.push(v);
            p.mist_kg.push(m);
            p.dt_max_k.push(dtk);
            p.w_max.push(wm);
        }
        let mx = p.mist_kg.iter().cloned().fold(0.0, f64::max);
        let wx = p.vapour_kg.iter().zip(&p.mist_kg).map(|(a, b)| (a + b).max(0.0)).fold(0.0, f64::max);
        let (mut num, mut den) = (0.0, 0.0);
        for k in 0..gz {
            if mx > 0.0 && p.mist_kg[k] >= 0.01 * mx {
                p.top_mist_m = p.z_m[k];
            }
            let wtr = (p.vapour_kg[k] + p.mist_kg[k]).max(0.0);
            if wx > 0.0 && wtr >= 0.01 * wx {
                p.top_water_m = p.z_m[k];
            }
            num += wtr * p.z_m[k];
            den += wtr;
        }
        p.centroid_m = if den > 0.0 { num / den } else { 0.0 };
        p
    }

    /// A digest of the whole cycle: the wire's (`Wire::digest`), the box's air (every gas cell's vapour, mist and temperature bits), the cycle's books and the
    /// weather's water and energy (their bits). Two runs agree to the bit iff it agrees.
    pub fn digest(&self) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        let mut put = |b: &[u8]| {
            for &x in b {
                h ^= u64::from(x);
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        };
        put(&self.w.digest().to_le_bytes());
        let g = &self.w.l.gas;
        for c in 0..g.vap.len() {
            put(&g.vap[c].to_le_bytes());
            put(&g.mist[c].to_le_bytes());
            put(&g.t[c].to_bits().to_le_bytes());
        }
        put(&g.escaped_mg.to_le_bytes());
        let b = &self.books;
        for x in [b.lava_in_g, b.steam_made_g, b.steam_dry_g, b.plume_rain_g, b.plume_rain_region_g, b.plume_rain_beyond_g, b.to_air_mg, b.hcl_mol] {
            put(&x.to_le_bytes());
        }
        for x in b.crust_mol {
            put(&x.to_le_bytes());
        }
        put(&b.air_rain_kg.to_bits().to_le_bytes());
        for a in [&self.air, &self.twin].into_iter().flatten() {
            put(&a.water_total().to_bits().to_le_bytes());
            put(&a.energy_total().to_bits().to_le_bytes());
        }
        h
    }

    /// The entry's middle: where the water boiled, weighted by the grams (map m, and m against the sea); None before any boiled.
    pub fn entry_at(&self) -> Option<[f64; 3]> {
        let g = self.books.steam_made_g as f64;
        if g <= 0.0 {
            return None;
        }
        let r = self.w.l.region;
        let o = [r.x0, r.y0, r.z0];
        Some(std::array::from_fn(|a| o[a] + (self.books.boil_moment[a] / g + 0.5) * r.h))
    }

    /// The water a weather holds and has rained, kg: its air's water and soil and snow (`Atmos::water_total`), and the rain and snow fallen since
    /// its start over every cell, and over the cells within `r_m` (m) of a point's cell.
    pub fn weather_water(a: &Atmos, mx: f64, my: f64, r_m: f64) -> (f64, f64, f64) {
        let nx = a.m.grid.nx;
        let nc = a.m.grid.nc;
        let (mut all, mut near) = (0.0, 0.0);
        let ar = AtmosRunoff::read(a);
        let c0 = ar.cell_of(mx, my);
        let (i0, j0) = ((c0 % nx) as f64, (c0 / nx) as f64);
        let reach = r_m / a.spec.dx;
        for c in 0..nc {
            let fell = (a.s.rain[c] + a.s.snowfall[c]) * a.m.grid.area(c / nx);
            all += fell;
            let (i, j) = ((c % nx) as f64, (c / nx) as f64);
            if (i - i0).hypot(j - j0) <= reach {
                near += fell;
            }
        }
        (a.water_total(), all, near)
    }
}

fn set_i(s: Set) -> usize {
    match s {
        Set::Crystalline => 0,
        Set::GlassyCrust => 1,
        Set::Hyaloclastite => 2,
        Set::Pillow => 3,
    }
}

/// The salt a water book holds per mole of its water (its solutes, `WaterBook::split`'s brine and rest), moles of each element.
pub fn salt_per_mol_water(b: &WaterBook) -> [f64; N_EL] {
    let (brine, water, rest) = b.split();
    let mut out = [0.0; N_EL];
    if water > 0 {
        for e in 0..N_EL {
            out[e] = (brine[e] + rest[e]) as f64 / water as f64;
        }
    }
    out
}

/// The water in a liquid region's cells, grams.
pub fn liquid_water_g(l: &Liquids) -> i64 {
    l.water_total_g().0
}

#[cfg(test)]
#[path = "../../tests/world/cycle__tests.rs"]
mod tests;
