//! THE ROCK'S WATER IN THE REALM'S CAVES AND TUBES (`Settings::rock_water`; a child module of `realm`, as `realm_water.rs` is, so that it reads the realm's own fields).
//!
//! The realm plays its history without computing a drip: its caves lay speleothem by `caves::Climate::dep_mol_yr_site` (the drip is a fixed 0.85 of the open-system
//! saturation, `karst::drip_ca`), and its lava tubes are voids with no water at all. The water that drips into a passage through the rock over it is made by
//! `speleo::grow`, which weathers a column of layers under the cave's rain and soil air and reads what leaves. Until now no code handed `grow` a realm's passage: its
//! callers were the speleo tests, which build a slab by hand. `Realm::drips` is that caller, on the FINISHED realm (it reads the beds, the climate and the water of the
//! present and changes nothing: every row, bed and book of the play is the same whatever `Settings::rock_water` says).
//!
//! For every dry or part-dry lava tube family (`Tube`) and every dry cave level (`caves::Level`) the realm holds at the end of its history:
//!  * THE ROOF is the rock over the passage's ceiling up to the surface: the beds of the column from its top down, the last cut to the passage's ceiling (the ceiling is the
//!    floor, `y_floor_m` over the host bed's bottom, plus the tube's height or the cave's aperture). Its moles are scaled to a catchment of `speleo::SLICE_FOOTPRINT_M2`
//!    (100 m2: the footprint the slicing rule was measured at) with the same thickness (`speleo::roof_part`: dry rock, the pore water and the solutes not carried).
//!    Its beds are handed to the column as they are, one layer each, when the switch is off (every caller of `grow` has always done so).
//!  * THE WATER through it is the ground water's recharge of the column at the epoch (`ColWater::recharge_m_yr`; the climate's runoff where the ground water is off), at
//!    the temperature of the land zone (`land_zone.annual_k`, as `karst_epoch` reads it) and the CO2 of the epoch's rain, the soil's being the air's plus the realm's
//!    `soil_excess_atm` (0: the world is lifeless) unless `caves::Set::drip_p_soil_atm` says otherwise, as `karst_epoch` does.
//!  * THE YEARS a tube has stood (the history's end less its family's `born_yr`) and a cave has stood dry (`Level::dry_years`, what `Level::speleo_room` hands `grow`).
//!
//! With the switch ON the same rock is run by the cured column and the roof is cut by the rule for callers:
//!  * `Cave::cured` (`ColumnModel::converge`, `hold`, `pool_debt`: the solver converges or counts, the sinks' bundles carry, no aluminium is spent twice);
//!  * `Cave::front` on a tube's roof: `weather::Front::pahoehoe` at the land's temperature (a tube runs in pahoehoe, `tube::Tube::speleo_cave_with`); a limestone roof is
//!    not coherent igneous rock to the front (`weather::front_applies`), so a cave's roof has none;
//!  * `Cave::gas`: the air in the rock at the permeability the realm's own ground water gives the host bed, `10^ground::Set::log_k(Realm::bed_rock(..))` at the depth law's
//!    reference depth, with the ground water's own depth law (`weather::GasDepth::of(&set.ground.depth)`), the whole roof unsaturated (a dry passage: the roof is over
//!    the table), the air at the planet's own pressure (`Thermostat::planet.air` atmospheres, `climate.rs`'s `p_bg_bar`). No constant of permeability is added: the host's
//!    class and age are the ones `Realm::ground_rocks` gives the same bed;
//!  * the roof cut into slices by `speleo::slice_roof`.
//!
//! NOT modelled (named): a roof the rain strips and the weathering front renews (the column does not advance); the host's permeability stands for the whole roof (a roof of
//! several beds is not the harmonic mean of its beds: `DripSite::roof_beds` lists them); the weathered mantle (`ground::Set::mantle_over`) over the stack is not in the
//! roof; the speleothems' sites and their drop are the realm's own drip interval (`DRIP_INTERVAL_S`).

use super::*;
use crate::world::chem::ground::Lith;
use crate::world::chem::speleo;
use crate::world::chem::weather;

/// The seconds between the drops at one drip site: Dreybrodt & Romanov 2008's example, the realm's own (`caves::Climate::new`: `Drip { interval_s: 30.0 }`) and Fohlmeister
/// et al. 2020's modelling case (`speleo__tests`: "a drip site's drop every 30 s"). The sites under the 100 m2 catchment are the water through it over a drop a site.
// judgment: the realm's own 30 s for tubes as for caves (no source read gives a tube's seep).
pub const DRIP_INTERVAL_S: f64 = 30.0;

/// The share of the water left in a tube that evaporates from its walls: the seed 22 tube wall of the speleo tests (`seed_22_in_a_world`: `tube.evap_frac = 0.8`), which the
/// water-in-the-rock builders reproduced. It lays the crust, not the water's chemistry.
// judgment: 0.8 (`tube::Tube::speleo_cave`: "the evaporating share is the caller's, no source read gives a tube's").
pub const TUBE_EVAP_FRAC: f64 = 0.8;

/// What the drip is under: a lava tube or a limestone cave.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DripKind {
    Tube,
    Cave,
}

/// One passage's drip at the end of the history.
#[derive(Clone, Debug)]
pub struct DripSite {
    pub kind: DripKind,
    /// The column and its place on the map.
    pub col: usize,
    pub at: (i32, i32),
    /// The host bed's id (the epoch it was laid and its number among that epoch's beds of its kind).
    pub host: (usize, u8),
    /// How many alike: a tube family's expectation, a cave level 1.
    pub count: f64,
    /// The passage's own state (`State::label`, `Hydro` for a cave).
    pub state: String,
    /// The roof's thickness (host's ceiling to the surface), m, and its beds from the top: (kind, thickness m, class of the rock for the water, age yr).
    pub roof_m: f64,
    pub roof_beds: Vec<(Kind, f64, Lith, f64)>,
    /// The host bed's class and age for the ground water, its log10 permeability at the depth law's reference depth (m2) and the permeability.
    pub lith: Lith,
    pub age_yr: f64,
    pub log_k: f64,
    /// The years of the run, the temperature (K), the air's CO2 (atm), the recharge through the roof (m/yr).
    pub years: f64,
    pub t_k: f64,
    pub p_air_atm: f64,
    pub recharge_m_yr: f64,
    /// Whether `Settings::rock_water` was on for this run.
    pub rock_water: bool,
    /// The roof as the realm's beds give it (top first, whole-mole layers over `SLICE_FOOTPRINT_M2`, one layer a bed), before any slicing; the layers the column was
    /// handed (with the switch on, the roof cut by `speleo::slice_roof`); and the cave the run was made for.
    pub roof: Vec<Layer>,
    pub layers: usize,
    pub cave: speleo::Cave,
    /// The wall-clock seconds of the run.
    pub secs: f64,
    /// What `speleo::grow` gave (or why it refused).
    pub outcome: Result<speleo::Outcome, speleo::SpeleoError>,
}

impl DripSite {
    /// The same passage's run on another cut of its roof: `column` (top first, over `cave.area_m2`) weathered for the site's years under the site's cave. How the rule's claim
    /// (a roof's water converges as its layers thin) is tested on a realm's own roof.
    pub fn run_with(&self, mut column: Vec<Layer>) -> Result<speleo::Outcome, speleo::SpeleoError> {
        speleo::grow(&mut column, &self.cave, self.years)
    }
}

impl Realm {
    /// The drip water, and the speleothems it lays, of every dry or part-dry lava tube and every dry cave the realm holds at the end of its history, under the realm's
    /// own switch `Settings::rock_water` (module doc). The realm is not changed.
    pub fn drips(&self) -> Vec<DripSite> {
        self.drips_over(None)
    }

    /// `drips` with every run `years` long (`None`: each passage's own years, a tube's age and a cave's dry years): the length of the earlier measurements of the
    /// water in the rock (2000 yr) beside the realm's own.
    pub fn drips_over(&self, years_all: Option<f64>) -> Vec<DripSite> {
        let n = self.rows.len();
        if n == 0 || self.elev.len() <= n {
            return Vec::new();
        }
        let t = n - 1;
        let row = &self.rows[t];
        let on = self.set.rock_water;
        let area_col = self.area_m2();
        let te = self.set.epoch_years;
        let t_k = self.land_zone.map_or(row.t_k, |c| c.annual_k);
        // (the epoch's CO2 as `karst_epoch` has it: `p0_bar / 1.01325`, the row's ppm being `p0 / P0_BAR * 320`)
        let p_air = row.p_co2_ppm / 320.0 * P0_BAR / 1.01325;
        let p_soil = self.set.karst.drip_p_soil_atm.unwrap_or(p_air + self.set.soil_excess_atm);
        let p_total_pa = self.carbon.th.planet.air * weather::GAS_ATM_PA;
        let climate = caves::Climate::new(&self.set.karst, t_k, p_soil, p_air, self.runoff_of(0, t));
        let mut out: Vec<DripSite> = Vec::new();
        for c in 0..self.cols.len() {
            let col = &self.cols[c];
            if col.tubes.is_empty() && col.caves.is_empty() {
                continue;
            }
            let s1 = self.elev[n][c];
            if s1 <= 0.0 {
                continue;
            }
            let recharge = self.water_of(t, c).map_or_else(|| self.runoff_of(c, t), |w| w.recharge_m_yr);
            for tb in &col.tubes {
                if tb.count <= 0.0 || tb.state == tube::State::Flooded {
                    continue;
                }
                let Some((host_bi, _, z_bot, _)) = self.flow_beds(c, s1).into_iter().find(|b| b.1 == tb.host) else { continue };
                let ceiling_z = z_bot + tb.y_floor_m + tb.height_m;
                let years = years_all.unwrap_or_else(|| (n as f64 * te - tb.born_yr).max(1.0));
                let mut cave = tb.speleo_cave_with_air(t_k, p_soil, p_air, recharge, speleo::SLICE_FOOTPRINT_M2, 1.0, TUBE_EVAP_FRAC, on, None);
                cave.sites = (cave.q_total_cm3_s() * DRIP_INTERVAL_S / cave.v_drop_cm3).max(1.0);
                let state = tb.state.label().to_string();
                if let Some(site) = self.drip_site(c, DripKind::Tube, tb.host, host_bi, tb.count, state, ceiling_z, s1, t, years, t_k, p_air, recharge, cave, p_total_pa, area_col) {
                    out.push(site);
                }
            }
            for lv in &col.caves {
                if lv.state != karst::Hydro::Dry {
                    continue;
                }
                let Some((host_bi, _, z_bot, _)) = self.karst_beds(c, s1).into_iter().find(|b| b.1 == lv.host) else { continue };
                let (aperture_cm, years) = lv.speleo_room();
                let years = years_all.unwrap_or(years.max(1.0));
                let ceiling_z = z_bot + lv.y_floor_m + aperture_cm / 100.0;
                let mut cave = climate.speleo_cave(&self.set.karst, speleo::SLICE_FOOTPRINT_M2, 1.0);
                cave.recharge_m_yr = recharge;
                cave.height_cm = aperture_cm;
                cave.sites = (cave.q_total_cm3_s() * DRIP_INTERVAL_S / cave.v_drop_cm3).max(1.0);
                if let Some(site) = self.drip_site(c, DripKind::Cave, lv.host, host_bi, 1.0, format!("{:?}", lv.state), ceiling_z, s1, t, years, t_k, p_air, recharge, cave, p_total_pa, area_col) {
                    out.push(site);
                }
            }
        }
        out
    }

    /// One passage's run: the roof over `ceiling_z` (the beds of column `c` from the top of its stack, `s1` m over the sea, down to the ceiling), the cave as the switch asks
    /// (`Cave::front`, `gas`, `cured`; the roof sliced by `speleo::slice_roof`), `speleo::grow` for `years`.
    #[allow(clippy::too_many_arguments)]
    fn drip_site(
        &self,
        c: usize,
        kind: DripKind,
        host: (usize, u8),
        host_bi: usize,
        count: f64,
        state: String,
        ceiling_z: f64,
        s1: f64,
        t: usize,
        years: f64,
        t_k: f64,
        p_air: f64,
        recharge: f64,
        mut cave: speleo::Cave,
        p_total_pa: f64,
        area_col: f64,
    ) -> Option<DripSite> {
        let on = self.set.rock_water;
        let te = self.set.epoch_years;
        let late = self.tube_window_yr[c];
        let depth = s1 - ceiling_z;
        if !(depth > 0.0) {
            return None;
        }
        let col = &self.cols[c];
        let host_rock = Self::bed_rock(&self.set.ground, &col.beds[host_bi], t, late, te, area_col);
        let log_k = self.set.ground.log_k(&host_rock);
        // THE ROOF: the beds from the top of the stack down to the ceiling, the last one cut to it
        let mut layers: Vec<Layer> = Vec::new();
        let mut roof_beds: Vec<(Kind, f64, Lith, f64)> = Vec::new();
        let mut left = depth;
        for b in col.beds.iter().rev() {
            if !(left > 1.0e-9) {
                break;
            }
            let th = island::thickness_m(&b.layer, area_col);
            if !(th > 0.0) {
                continue;
            }
            let take = th.min(left);
            let rock = Self::bed_rock(&self.set.ground, b, t, late, te, area_col);
            layers.push(speleo::roof_part(&b.layer, take / th * speleo::SLICE_FOOTPRINT_M2 / area_col));
            roof_beds.push((b.kind, take, rock.lith, rock.age_yr));
            left -= take;
        }
        if layers.is_empty() {
            return None;
        }
        // THE AIR WITHOUT OXYGEN (`Settings::anoxic`): the roof weathers under the air the realm's land does
        cave.anoxic = self.set.anoxic_on();
        if on {
            // THE AIR IN THE ROCK at the host's own permeability; a tube's roof is pahoehoe to the front, a limestone's is not coherent igneous rock
            cave.gas = Some(weather::Gas {
                table_depth_m: None,
                perm_m2: libm::pow(10.0, log_k),
                p_total_pa,
                depth: Some(weather::GasDepth::of(&self.set.ground.depth)),
            });
            cave.cured = true;
            if kind == DripKind::Cave {
                cave.front = None;
            }
        }
        let roof = layers.clone();
        let mut column = if on {
            match speleo::slice_roof(&layers, cave.area_m2) {
                Ok(l) => l,
                Err(e) => {
                    return Some(DripSite {
                        kind,
                        col: c,
                        at: col.at,
                        host,
                        count,
                        state,
                        roof_m: depth,
                        roof_beds,
                        lith: host_rock.lith,
                        age_yr: host_rock.age_yr,
                        log_k,
                        years,
                        t_k,
                        p_air_atm: p_air,
                        recharge_m_yr: recharge,
                        rock_water: on,
                        roof: layers.clone(),
                        layers: layers.len(),
                        cave,
                        secs: 0.0,
                        outcome: Err(e),
                    })
                }
            }
        } else {
            layers
        };
        let n_layers = column.len();
        let clock = std::time::Instant::now();
        let outcome = speleo::grow(&mut column, &cave, years);
        Some(DripSite {
            kind,
            col: c,
            at: col.at,
            host,
            count,
            state,
            roof_m: depth,
            roof_beds,
            lith: host_rock.lith,
            age_yr: host_rock.age_yr,
            log_k,
            years,
            t_k,
            p_air_atm: p_air,
            recharge_m_yr: recharge,
            rock_water: on,
            roof,
            layers: n_layers,
            cave,
            secs: clock.elapsed().as_secs_f64(),
            outcome,
        })
    }
}
