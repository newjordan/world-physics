//! The weather: the dynamical core (`super::model`) with the world's sun, its
//! ground, its radiation, its turbulence and its clouds and rain wrapped round it.
//!
//! One `Atmos` is a patch of the world's air over a map (the realm, with a fringe
//! of sea round it that is nudged to the large-scale air the world's own winds bring), stepped by
//! `step(dt)`. Everything it knows is either the world's (gravity, the weight and
//! warmth of its air, its day, year, tilt, starlight, the ground's height, water and
//! climate) or marked `judgment:` where it is used.

use super::grid::{Grid, GridSpec};
use super::model::Model;
use super::radiation::RadParams;
use super::sun::Sun;
use super::surface::{Kind, Surface};
use super::thermo::*;
use super::hash01;
use super::phys::SBM_RH;
use libm::{cos, sin};
use std::f64::consts::PI;

/// The world as the weather needs it.
#[derive(Clone, Debug)]
pub struct World {
    /// Gravity, m/s2.
    pub g: f64,
    /// Pressure of the air at the sea, Pa.
    pub p_surface: f64,
    /// The year-mean temperature of the air at the sea at the realm, K, the world's own lapse (K/m) and the temperature of its upper air (K).
    pub t_surface: f64,
    pub lapse: f64,
    pub t_strat: f64,
    pub sun: Sun,
    /// Latitude of the map's middle, radians, and its planet's radius, m.
    pub lat: f64,
    pub radius: f64,
    /// The world's wind on open ground: the quarter it blows from (0 west, 1 east, 2 north, 3 south) and its speed at 10 m, m/s.
    pub wind_from: u8,
    pub wind_speed: f64,
    /// Relative humidity of the marine air near the sea the large-scale air carries in (judgment: 0.85, the humidity of a
    /// trade-wind boundary layer's cloud base region; the one number fitted to the world's own rain: see the docs).
    pub rh_marine: f64,
    /// The largest peak ascent the convergence zone may have over the map when it lies over it, m/s (a column's mid-air vertical velocity from the
    /// planetary circulation the map is too small to make; judgment: 0.05, the peak of a tropical convergence zone). The ascent itself is set from
    /// the map's energy budget (`Atmos::zone_p`, `update_zone_budget`), not tuned. 0 for a map outside the tropics' wet belt or a test.
    pub ls_ascent: f64,
    /// The large-scale circulation's scales (`hadley`), from the world's rotation, size, pull and sun.
    pub circ: super::hadley::Circulation,
    /// Seed for the weather's own fluctuation.
    pub seed: u32,
    /// Carbon dioxide in the air, parts per million of its molecules (the spectral longwave's).
    pub co2_ppm: f64,
    /// The heat the ocean's circulation carries away from the sea under the map, W/m2 out of the sea's mixed layer (fourth pass: in place of the
    /// pull to the settings' warmth; `OCEAN_Q`).
    pub ocean_q: f64,
}

impl World {
    pub fn coriolis(&self) -> f64 {
        2.0 * 2.0 * PI / self.sun.day_s * sin(self.lat)
    }

    /// The large-scale circulation's scales for a world of these numbers (`hadley`): the depth of the troposphere is the world's tropopause, the sea
    /// under the zone the 40 m mixed layer, its damping `stats::LAMBDA`.
    pub fn circulation_of(sun: &Sun, g: f64, radius: f64, t_surface: f64, t_strat: f64, lapse: f64) -> super::hadley::Circulation {
        let h = ((t_surface - t_strat) / lapse).max(3000.0);
        super::hadley::Circulation::of(sun, g, radius, h, super::surface::SEA_C, super::stats::LAMBDA)
    }

    /// Half-width in latitude of the world's Hadley cell, radians: Held & Hou's phi_H = sqrt(5 g H Delta_H / (3 (Omega a)^2)) with the depth H of the troposphere
    /// (to the reference's tropopause) and Delta_H the world's own equator-to-pole contrast of radiative-equilibrium warmth (`hadley::delta_h_from_sun`).
    pub fn hadley_half_width(&self) -> f64 {
        self.circ.half_width
    }

    /// Latitude of the convergence zone at a time: the maximum of the radiative-equilibrium warmth follows the sun through the heat capacity of the sea under it,
    /// lagging the declination and reduced (`hadley::ocean_response`).
    pub fn itcz_lat(&self, t: f64) -> f64 {
        super::hadley::zone_latitude(&self.sun, &self.circ, t)
    }

    /// How much of its peak ascent the large-scale circulation gives a map at `lat` at time `t` (0 to 1).
    pub fn ls_share(&self, t: f64, lat: f64) -> f64 {
        let w = self.hadley_half_width();
        libm::exp(-((lat - self.itcz_lat(t)) / w).powi(2))
    }
}

#[derive(Clone, Debug)]
pub struct Spec {
    /// The map's size in columns and its cell size, m.
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    /// Columns of fringe each side.
    pub fringe: usize,
    pub nz: usize,
    pub top: f64,
    pub dz0: f64,
    /// Seconds between physics calls and between radiation calls.
    pub phys_dt: f64,
    pub rad_dt: f64,
    /// (tenth pass, off: 0) The layers above `dz_from` metres are split into equal parts none thicker than `dz_max` metres (`refine_levels`): the
    /// stretched grid's layers 13-15 under the tropopause are 1.3-1.8 km thick. The development knob is the environment: `ATMOS_DZMAX` (and
    /// `ATMOS_DZFROM`, default 5000 m) read by `Spec::new`.
    pub dz_max: f64,
    pub dz_from: f64,
}

impl Spec {
    /// The default for a map of `nx` by `ny` columns of `dx` metres.
    pub fn new(nx: usize, ny: usize, dx: f64) -> Spec {
        // judgment: a lid at 11 km (over the world's tropopause at ~9 km) in 16 layers from 150 m.
        // The fringe is a width of ground, 32 km (the first pass's 8 columns of 4 km), not a count of columns: the air coming in is made the large-scale
        // air's over the fringe, and the realm's rain follows how far it has come under the nudging (8 columns at 2 km, 16 km, rained 0.43 of the 4 km
        // answer over 5 days; 20 columns, 40 km, 0.94: atmos3's resolution runs). Never under 8 columns.
        let fringe = ((FRINGE_M / dx).round() as usize).max(8);
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
        Spec { nx, ny, dx, fringe, nz: 16, top: 11_000.0, dz0: env("ATMOS_DZ0", 150.0), phys_dt: 60.0, rad_dt: 600.0, dz_max: env("ATMOS_DZMAX", 0.0), dz_from: env("ATMOS_DZFROM", 5000.0) }
    }

    pub fn dims(&self) -> (usize, usize) {
        let f = self.fringe;
        // the pressure solver coarsens by eight: make the sides multiples of eight
        let up = |n: usize| (n + 2 * f + 7) / 8 * 8;
        (up(self.nx), up(self.ny))
    }
}

/// The ground under the map, row 0 the southernmost.
pub struct CoreGround {
    pub kind: Vec<Kind>,
    pub height: Vec<f64>,
    pub albedo: Vec<f64>,
    pub z0: Vec<f64>,
    pub soil_cap: Vec<f64>,
    pub t_deep: Vec<f64>,
}

/// What came in and out over the run: joules and kilograms over the whole domain.
#[derive(Clone, Copy, Debug, Default)]
pub struct Budget {
    pub time: f64,
    /// Shortwave in at the top and out again, longwave out, J.
    pub sw_in: f64,
    pub sw_out: f64,
    pub olr: f64,
    /// Heat and water the nudging toward the large-scale air added, J and kg.
    pub nudge_energy: f64,
    pub nudge_water: f64,
    /// Heat and water the large-scale ascent's vertical advection added, J and kg.
    pub ls_energy: f64,
    pub ls_water: f64,
    /// Heat taken from the deep ground and sea, J.
    pub deep_heat: f64,
    /// Water: evaporated off sea and lake, fell on sea and lake, fell as rain and snow on land, ran off, kg.
    pub evap_open: f64,
    pub rain_open: f64,
    pub rain_land: f64,
    pub snow_land: f64,
    pub runoff: f64,
    pub evap_land: f64,
    /// Heat that fell as snow carried off (the latent heat of fusion it keeps), J.
    pub snow_heat: f64,
    /// Water the microphysics moved, kg over the whole domain: cloud turned to rain by autoconversion and by accretion, and rain
    /// and snow evaporated back into the air (for finding where the rain goes).
    pub autoconv: f64,
    pub accretion: f64,
    pub rain_evap: f64,
    /// The wire's hand-over (docs/WORLD-REACT.md, "One water book with the air"): water the ground took out of the land's bucket, kg; vapour the
    /// liquids and the ground gave the air from below, kg, and its latent heat, J (L_v kg: the vapour comes at the air's temperature).
    pub drain: f64,
    pub from_below: f64,
    pub from_below_heat: f64,
    /// (eighth pass) The heat the scalars' advection gave the air, J (`Model::dyn_heat`): the flux of theta_il through the floors between layers of
    /// different Exner function (the anelastic dynamics keeps theta_il, not the enthalpy).
    pub dyn_heat: f64,
}

impl Budget {
    /// Add another budget's increments (the threads' parts) to this one.
    pub fn add(&mut self, o: &Budget) {
        self.time += o.time;
        self.sw_in += o.sw_in;
        self.sw_out += o.sw_out;
        self.olr += o.olr;
        self.nudge_energy += o.nudge_energy;
        self.nudge_water += o.nudge_water;
        self.ls_energy += o.ls_energy;
        self.ls_water += o.ls_water;
        self.deep_heat += o.deep_heat;
        self.evap_open += o.evap_open;
        self.rain_open += o.rain_open;
        self.rain_land += o.rain_land;
        self.snow_land += o.snow_land;
        self.runoff += o.runoff;
        self.evap_land += o.evap_land;
        self.snow_heat += o.snow_heat;
        self.autoconv += o.autoconv;
        self.accretion += o.accretion;
        self.rain_evap += o.rain_evap;
        self.drain += o.drain;
        self.from_below += o.from_below;
        self.from_below_heat += o.from_below_heat;
        self.dyn_heat += o.dyn_heat;
    }
}

pub struct Atmos {
    pub world: World,
    pub spec: Spec,
    pub m: Model,
    pub s: Surface,
    pub time: f64,
    pub rad: RadParams,
    /// The map's place in the grid.
    pub x0: usize,
    pub y0: usize,
    /// Latitude of each row (rad) and the longitude offset of each column from the map's middle (rad).
    pub row_lat: Vec<f64>,
    pub col_lon: Vec<f64>,
    /// Radiation held between calls: energy each cell takes (W/m2), into the ground (shortwave, longwave), outgoing.
    rad_heat: Vec<f64>,
    rad_sw: Vec<f64>,
    rad_lw: Vec<f64>,
    rad_at: f64,
    /// Shortwave out/in and OLR of the last radiation call, W/m2, per column.
    pub col_olr: Vec<f64>,
    pub col_sw_up: Vec<f64>,
    pub col_toa: Vec<f64>,
    /// Large-scale air: profiles of thil, qt, u, v the fringe and the domain mean are nudged to.
    pub drv_thil: Vec<f64>,
    pub drv_qt: Vec<f64>,
    /// (ninth pass) The marine column's own water per layer (the large-scale sea's surface air and its adiabat), kept apart from `drv_qt` (which is
    /// the fringe's own water under `ls_q_own`): the target of `fringe_sea_bl`.
    pub drv_qt_marine: Vec<f64>,
    /// (ninth pass, `knob("flsea")`) Over the fringe's sea, the boundary layer (where `fringe_bl` lets go) is pulled toward the marine column's
    /// boundary layer, temperature and water (the surface air `SEA_AIR_DT` under the large-scale sea at `RH_SEA_AIR`, the TAO buoys' and
    /// Schneider et al.'s): the realm's inflow is air that crossed the open sea, not the realm's own lee air come round the periodic map.
    pub fringe_sea_bl: bool,
    /// (ninth pass, `knob("lnb")`) The deep closure's CAPE and its stability integral (IFS Cy47r1 eqs. 6.22-6.25, C9) summed from the cloud base to
    /// the plume's level of neutral buoyancy, not on through the layers its momentum carries it into: with 16 layers the one over the tropopause is
    /// 1.5 km of isothermal air, and a plume that reaches its middle counted the whole layer's negative buoyancy and stability (at 8 K warmer the
    /// reference column's plume did, and its closure fell eightfold: `debug_reference_plume`). The convective available potential energy is the
    /// positive area up to the equilibrium level (judgment: the IFS integrates to the cloud top on 137 levels, where the overshoot is thin).
    pub cape_lnb: bool,
    pub drv_u: Vec<f64>,
    pub drv_v: Vec<f64>,
    /// Fringe nudging weight of each column, 0 in the map to 1 at the edge.
    pub nudge_w: Vec<f64>,
    pub acc: Budget,
    phys_acc: f64,
    /// Precipitation rates on the ground over the last physics step, kg/m2/s.
    pub rain_rate: Vec<f64>,
    pub snow_rate: Vec<f64>,
    /// Evaporation rate and sensible-heat flux of the last physics step.
    pub evap_rate: Vec<f64>,
    pub sh_flux: Vec<f64>,
    /// Switches (all on in play).
    pub on_radiation: bool,
    pub on_surface: bool,
    /// Fifth pass: the sea's and lakes' fluxes by COARE 3.0 with its cool skin (`coare`); off, the Louis-type bulk formula of the first four passes.
    pub coare_on: bool,
    /// Fifth pass: the convection's reference humidity (and the large-scale air's) over liquid water at every temperature, as the first four passes
    /// (off: of the model's own saturation, over ice where its cloud is ice).
    pub sbm_liq: bool,
    pub on_turbulence: bool,
    pub on_micro: bool,
    pub on_convection: bool,
    pub on_nudge: bool,
    pub on_driver_weather: bool,
    /// The map's humidity follows the large-scale vertical motion its temperature nudge stands for (weak temperature gradient), not a plain relaxation.
    pub on_wtg: bool,
    /// The large-scale air's temperature follows the season (`season_table`): on in play, off to see what the lateral boundary alone does.
    pub on_season: bool,
    /// The seasonal temperature anomaly of the large-scale air through the year, K, at 360 phases from the equinox (the sea's mixed layer's steady periodic answer to the sun's light).
    pub season: Vec<f64>,
    /// Threads the step's loops over columns run on (`par`); 1 is the reference, the answer is the same for any number.
    pub threads: usize,
    /// Seconds spent so far in the parts of a step: the dynamics (with the time step's own bookkeeping), the driver, radiation, applying it, the surface and
    /// turbulence, convection, the saturation adjustment, microphysics, the nudging, the large-scale ascent.
    pub prof: [f64; 10],
    /// The time the deep reservoir's slow temperature remembers, s (`surface::tau_slow`).
    pub tau_slow: f64,
    /// The zone's peak ascent now, m/s (set each physics call from the map's filtered energy budget, `zone_ascent`), a fixed value for tests (`ls_w0_override`),
    /// the zone's rain the energy budget gives, kg/m2/s, and the filtered budget it comes from (air's radiation W/m2, sensible W/m2, evaporation kg/m2/s, started).
    pub ls_w0: f64,
    pub ls_w0_override: Option<f64>,
    pub zone_p: f64,
    pub zone_stat: [f64; 4],
    /// The zone's gross moist stability (the ascent's adiabatic cost over the latent heat of the water it converges) and the energy the air's radiation
    /// takes that the ground does not give back, W/m2, as last set.
    pub zone_gms: f64,
    pub zone_d: f64,
    /// Hold the convergence zone over the map at this share of its peak (for calibrating and tests).
    pub ls_share_override: Option<f64>,
    /// The time cloud water takes to turn into rain and snow, s (`CONV_TAU`; 0: the first pass's Kessler autoconversion above a threshold).
    pub conv_tau: f64,
    /// The first three passes' crutches (fourth pass: off): the deep sea and ground pulled to the settings' year-mean warmth (`Surface::k_deep`) and the
    /// large-scale air the settings' fixed sounding (the world's lapse from its warmth, 85 % humidity). Off: the sea gives the ocean's transport
    /// (`World::ocean_q`) and nothing else to the deep, the land nothing, and the large-scale air is the marine column of the large-scale sea (`marine_column`).
    pub on_pull: bool,
    /// Convection by the simplified Betts-Miller scheme (`phys::sbm_range`; fourth pass, default); false: the first passes' one-parcel overturning.
    pub conv_sbm: bool,
    /// The map's mean temperature (above 1.5 km) held to the large-scale air's over a day, with the vertical motion that stands for (`wtg_moisture`):
    /// on with `on_pull` always; without it (fourth pass) only if this is set (off: the large-scale air reaches the map only through the fringe).
    pub on_interior_relax: bool,
    /// (fourth pass) the large-scale sea follows the domain (`update_ls_sea`, the energy-balance controller: the realm's own radiative-convective
    /// equilibrium); off by default: the large-scale air is the world's tropics' (weak temperature gradients: the free troposphere is set by the whole
    /// tropics, which the realm does not set), the sea under it finds its own warmth, and the fringe's nudging is what the large-scale flow carries in or out
    pub on_ls_follow: bool,
    /// The large-scale sea's warmth, K (without the orbit's season: `update_ls_sea`), and the time it settles over, s (`LS_SEA_TAU`).
    pub ls_sea: f64,
    pub ls_sea_tau: f64,
    /// The large-scale air's tropopause as last made, m.
    pub ls_trop: f64,
    /// The fringe's filtered nudging energy (W/m2 of the domain), started, and the nudging energy booked at the last call.
    pub ls_stat: [f64; 3],
    /// Diagnostics (fifth pass, off when empty): per column, what each stage did to the lowest layer since it was switched on, 16 numbers: its
    /// ice-liquid temperature (as T, K) by the dynamics, the radiation, the surface and turbulence, the convection, the microphysics, the nudging,
    /// the large-scale ascent and one spare, then its total water (kg/kg) by the same eight. `Atmos::diag_on` sizes it.
    pub diag_low: Vec<f64>,
    /// (sixth pass, diagnostics, off when empty) per column, `phys::DIAG_COL` numbers: the column's enthalpy, water and falling water changed by each stage,
    /// and `phys::DIAG_CONV` numbers of the convection's own (see there).
    pub diag_col: Vec<f64>,
    pub diag_conv: Vec<f64>,
    /// (sixth pass) convection by the bulk mass-flux scheme (`mflux`: entraining plume, CAPE closure, downdraught, anvil); off, `conv_sbm` chooses.
    pub conv_mf: bool,
    /// (sixth pass) the convection's rain and snow on its way to the ground, kg/m2 (put down by the microphysics' fall in the same physics call).
    pub conv_rain: Vec<f64>,
    /// (sixth pass) the kind of each column's last convection call: 0 none, 1 shallow, 2 deep (the detrained cloud's erosion is faster under shallow convection)
    pub conv_kind: Vec<u8>,
    pub conv_snow: Vec<f64>,
    /// (sixth pass) the convection's rain and snow that reached the ground in each column since the start, kg/m2 (inside `Surface::rain` and `snowfall`).
    pub conv_total: Vec<f64>,
    /// (sixth pass) the radiation sees each cell's cloud over the share `Atmos::cloud_cover` gives (off: over the whole cell).
    pub cloud_frac: bool,
    /// (seventh pass) the convection's rain and snow fall from where they formed and drift with the wind (`Model::qrc`, `qsc`); off, the sixth
    /// pass's: put on the ground under the column in the same call (`conv_rain`, `conv_snow`).
    pub conv_fall: bool,
    /// (seventh pass) the height of each column's convective cloud base in the last call, m (infinite where it did not convect): the convection's
    /// falling rain evaporates only under it.
    pub conv_base: Vec<f64>,
    /// (seventh pass) the large-scale circulation from the settings: the rain the settings give the realm's sea, kg/m2/s (0: the zone's
    /// energy budget sets the ascent, `update_zone_budget`). The large-scale ascent is then the one whose moisture convergence makes that rain with
    /// the open sea's own evaporation, P = E + J w.
    pub ls_rain: f64,
    /// (seventh pass) the large-scale air's water is the fringe's own (the nudging-weighted mean of each layer, `nudge`): the air that comes in has
    /// been through the same large-scale ascent, convection and sea, so the fringe's nudging moves heat and no water. Off: the marine column's.
    pub ls_q_own: bool,
    /// (seventh pass) the large-scale air's water, kg/kg per layer, as the fringe last had it (`ls_q_own`), and the open sea's evaporation over
    /// the whole domain filtered over a world day, kg/m2/s, and whether it is started.
    pub ls_qt: Vec<f64>,
    pub ls_e_sea: [f64; 2],
    /// (seventh pass) the detrained liquid's rain is enhanced by the precipitation falling through it (IFS Cy47r1 eq. 7.53, F1 = 1 + b1 sqrt(P_loc));
    /// off, F1 = 1 (the sixth pass).
    pub anvil_f1: bool,
    /// (seventh pass) the radiation overlaps the layers' clouds by the IFS's generalized overlap (`radiation::overlap_covers`); off, at random.
    pub cloud_overlap: bool,
    /// (seventh pass) the large-scale air's temperature above its cloud base is the convection's entraining plume at zero buoyancy (`marine_column`);
    /// off, the moist adiabat (the undiluted plume) of the first six passes.
    pub ls_plume: bool,
    /// (seventh pass) the zero-buoyancy plume of `ls_plume` starts with the convection's least parcel excess.
    pub ls_plume_excess: bool,
    /// (seventh pass) the fringe's sea is the large-scale ocean, held at the large-scale sea (`ls_sea` and the season), and the map's sea gives the
    /// ocean what the fringe's gives, filtered over a world month (`ls_q_ocean`, W/m2, started at `World::ocean_q`); off, every sea gives `ocean_q`.
    pub ls_ocean: bool,
    /// (seventh pass) the zero-buoyancy plume in moist static energy with liquid saturation (`knob("zbh=1")`, the first version) in place of the scheme's variables.
    pub ls_plume_h: bool,
    /// (seventh pass, `knob("ae1=1")`, off by default) the anvil's condensate evaporates as the air around it warms, E1 = a dq_sat/dt for
    /// dq_sat/dt > 0 (IFS Cy47r1 eq. 7.46), the cover unaltered until the condensate is gone (7.47); `anvil_qsat` holds the saturation humidity
    /// each layer had at the anvil's last call, kg/kg.
    pub anvil_e1: bool,
    pub anvil_qsat: Vec<f64>,
    pub ls_q_ocean: [f64; 2],
    /// (seventh pass) the heat each sea column gave the ocean in the last call, W/m2 (with `ls_ocean`).
    pub ocean_take: Vec<f64>,
    /// (seventh pass) the net heat each sea column's surface took from the air and the sun in the last call, W/m2 (with `ls_ocean`).
    pub sea_fnet: Vec<f64>,
    /// (eighth pass, diagnostics, off when empty: `diag_on`) per column, `phys::ANVIL_BOOK` numbers, kg/m2 since switched on: the condensate the
    /// convection detrained into the anvil, what the anvil lost to the air by erosion (E2) and by warming (E1) and as vanished traces, what it turned
    /// into rain and snow, what settled out of its layers (into the layer under, or out of the cloud as snow in warm air), and the cover-layers it
    /// held (the sum over layers of the cover, times the call's seconds: its cover-time).
    pub anvil_book: Vec<f64>,
    /// (eighth pass) The anvil's ice falls at the measured ice's mass-weighted speed (`phys::ice_fall_and_capacity`: Heymsfield & Westbrook 2010 with
    /// Heymsfield et al. 2013's particles) in place of the IFS's fixed 0.13 m/s (`knob("hw=0")`).
    pub anvil_hw: bool,
    /// (eighth pass) The anvil's ice sublimates where the cell's air is under ice saturation, at the diffusional rate of its particles (IFS Cy47r1
    /// eqs. 7.34-7.36), and its cover shrinks by PC2's law for subliming ice (`knob("sub=0")`).
    pub anvil_sub: bool,
    /// (eighth pass) Ice that falls into the layer under spreads the anvil's cover there by PC2's overhang (`knob("ovh=0")`).
    pub anvil_ovh: bool,
    /// (eighth pass) The tables of the ice's fall speed, m/s, per layer, temperature and in-cloud ice (`phys::ICE_NT` x `phys::ICE_NQ`), and of its
    /// particles' number times capacitance, 1/m2, per temperature and ice; made at the first call that needs them.
    pub(super) ice_vt: Vec<f64>,
    pub(super) ice_nc: Vec<f64>,
    /// (eighth pass) The large-scale sea's and air's season is the fringe's own mixed layer's (`knob("lss=0")`: the prescribed `season_table`): a
    /// mixed layer's warmth X follows C dX/dt = F - F_year, F the net surface heat the fringe's sea takes (`sea_fnet`, held at the large-scale sea
    /// and the season), F_year its mean over the last world year (`ls_fnet_year`, W/m2, exponential, started at the first world day's mean), C the
    /// fringe sea's mixed layer: the sun's cycle through the realm's own column and the mixed layer, damped by the column's own answer to the sea's
    /// warmth. The season `ls_season_t` = X less its own year's mean (`ls_x[1]`), so the year's mean stays the settings' (`ls_sea`) and nothing
    /// drifts (judgment: the year's mean of the large-scale sea is the settings', the season the column's). X starts at the table's value for the
    /// time; `ls_x` = [X, its year's mean, the first day's F summed (J/m2), the seconds summed].
    /// (eighth pass) The large-scale ascent closes the realm's whole budget (`knob("lsd=0")`: the seventh pass's sea only): w = (P - E) / J with P the
    /// settings' rain over the whole map (`ls_rain_map`, kg/m2/s) and E the whole domain's evaporation, land and sea, filtered over a world day. The
    /// land's P - E is the water the large scale brings it (Trenberth et al. 2011, `atmos8-sources.md` TR1: Earth's land rains 114 and evaporates 74
    /// thousand km3 a year, the other 40 carried in from the sea); the seventh pass took only the sea's E, which left the land's convergence out.
    /// (eighth pass, experiments: `knob("ax=4")`) a factor on the convection closure's grey-zone factor `mflux::alpha_x` (1: the IFS's own).
    pub conv_ax: f64,
    /// (eleventh pass, 1 = the sixth pass's C7) Scale of the convective downdraught's mass flux (`knob("ddf=")`): an experiment on what cools the marine layer.
    pub conv_dd: f64,
    /// (eleventh pass, off) The downdraught's flux dies out linearly from the cloud base to the ground (`knob("ddl")`), as `mflux`'s own comment says it does.
    pub conv_dd_lin: bool,
    /// (eighth pass) The fringe pulls the temperature and the water above its boundary layer only (`phys::fringe_bl`; `knob("flbl=0")`: everywhere).
    pub fringe_bl_own: bool,
    /// (eighth pass) The resolved rain and snow evaporate in the clear part of their own share of the cell and only below the IFS's humidity
    /// threshold (`phys::microphysics_range`, IFS Cy47r1 7.66-7.78; `knob("spf=0")`: over the whole cloud-free cell up to saturation, as before).
    pub strat_pf: bool,
    pub ls_dom: bool,
    pub ls_rain_map: f64,
    /// (eighth pass) the large-scale sea's season from the fringe's own mixed layer (C dX/dt = F - F_year) instead of the table; off: in the
    /// live year (`dx4000-v8`) it drifted 2 K cold with no restoring at periods past a month, and the world with it (`knob("lss")`).
    pub ls_season_own: bool,
    pub ls_season_t: f64,
    pub ls_fnet_year: f64,
    pub ls_x: [f64; 4],
    /// (ninth pass) The large-scale ascent's spread over the map follows each column's own buoyancy at the horizontal scale `ls_dgw_l`, m (0: off,
    /// the eighth pass's one ascent over every column): the weak-pressure-gradient (damped gravity wave) coupling of Romps 2012 (`phys::dgw_flux`),
    /// its Rayleigh rate `ls_dgw_alpha`, 1/s. The map's mean ascent stays the settings' budget's. `ls_mf` holds each column's mass flux through
    /// its floors, kg/m2/s ((nz + 1) per column), as last made, and `ls_dgw_stat` [the map's mean of the columns' largest |w| (m/s), the share of
    /// columns held at `W_DGW_MAX`, calls].
    pub ls_dgw_l: f64,
    pub ls_dgw_alpha: f64,
    pub ls_mf: Vec<f64>,
    pub ls_dgw_stat: [f64; 3],
    /// (ninth pass) The large-scale air's column starts from the fringe's own sea air (its lowest layer's potential temperature and vapour over the
    /// fringe's sea, weighted by the nudging's pull and filtered over a world day: `ls_bl` = [the air's warmth brought to the sea's pressure, K, its
    /// vapour, kg/kg, started]) in place of the marine surface air the fourth pass assumed (the sea's skin less `SEA_AIR_DT` at `RH_SEA_AIR`):
    /// Daleu et al.'s reference from the same model (`source notes: atmos7-largescale.md` D4). `knob("lsbl")`.
    pub ls_bl_own: bool,
    pub ls_bl: [f64; 3],
    /// (ninth pass) The restoring on the large-scale sea's own season (`ls_season_own`), W/m2/K: C dX/dt = F - F_year - lambda X (0: the eighth
    /// pass's, which drifted). `knob("lsr=15")`; 15 is judgment (no source fetched). Tried for a quarter year (`target/planet-cache/atmos9/PROGRESS.md`
    /// lyR): it does not hold the drift (the season as run fell to -1.77 K), so it stays 0 and `ls_season_own` stays off.
    pub ls_season_lambda: f64,
    /// (ninth pass, diagnostics) `diag_low`'s temperature and water at this layer in place of the lowest.
    pub diag_layer: Option<usize>,
    /// (ninth pass) The budget's ascent follows each column's own ground: w = w0 sin(pi (z - z_g) / (z_top - z_g)), nothing at the ground and the
    /// ascent's top (the eighth pass's, `knob("lstf=0")`: sin(pi z / z_top) from the sea's level, which over high ground started at most of its
    /// peak in the first layer over the ground and converged the large-scale air into the mountain's lowest layer). Daleu et al.'s profile is
    /// tied to each column's own surface pressure (omega "to zero at the surface", `source notes: atmos7-largescale.md` D1).
    pub ls_tf: bool,
    /// (tenth pass, off: 0) A trade inversion in the large-scale column (`knob("tinv=z_i")`, m; `knob("tinvrh=...")`): above the inversion's height the
    /// column's air holds `ls_tinv_rh` of saturation (the subsiding trade-wind air above the inversion is dry: Hawaii's summits sit above it, atmos5 I2
    /// "trade inversion ~2200 m; maximum at mid-slope well under it; dry above it"), a 500 m ramp from the convecting tropics' reference humidity.
    /// An experiment of the hypothesis that a dry free troposphere is what caps the slopes' rain; the heights and the humidity are judgment.
    pub ls_tinv: f64,
    pub ls_tinv_rh: f64,
    /// (tenth pass, off) `F_year` of the own season is a running mean since the start until a year long (`knob("lsy")`), `ls_fy_t` the seconds averaged.
    pub ls_fy_cum: bool,
    pub ls_fy_t: f64,
    /// (eleventh pass, off: 0) The trade inversion from the large-scale subsidence (`knob("tsub=cm/s")`, `tsubz=`, `tsubt=` in m): the large-scale
    /// mass flux gets a downward part w_s(z), 0 at the ground, linear up to `ls_tsub_zb` (1500 m), down to 0 again at `ls_tsub_zt` (2100 m), peak
    /// `ls_tsub` m/s: Siebesma et al. 2003 BOMEX (App. B, Table B1: 0, -0.65 cm/s at 1500 m, 0 at 2100 m); 0.37 cm/s is Salathe & Hartmann's 35 hPa/day
    /// (Villiger et al. 2022). `source notes: atmos11-sources.md` S1, S2. The air it brings down is the large-scale column's (warmer and drier
    /// than the layer under it: the inversion); the water it displaces is made up by the ascent (`update_zone_budget` takes its convergence off the budget).
    pub ls_tsub: f64,
    /// (twelfth pass, 6: the first passes') The time, in hours, over which the map's mean wind in each layer is pulled to the world's wind (`knob("tauw=h")`);
    /// the pull stands for the large-scale pressure field's push that holds the settings' trade wind against the sea's drag.
    pub ls_tauw: f64,
    /// (twelfth pass, off: 0) Convective momentum transport (`knob("cmt=m/s")`; 0.3 is the IFS's): the updraught of the mass-flux scheme carries the departure
    /// level's wind up under the cloud base and mixes the environment's in above it, and the compensating motion brings the air around it down (IFS Cy47r1
    /// 6.8, eqs. 6.52-6.53); the value is `upert`, the speed the updraught's wind is cut by. `cmt_du`, `cmt_dv`: what each column's convection did to the wind of
    /// each cell this call (m/s), put on the faces after the columns are done.
    pub conv_cmt: f64,
    /// (thirteenth pass, off) The mixed layer's eddy-diffusivity profile (`knob("kprof")`; IFS Cy47r1 3.3.1, eqs. 3.33-3.42): where the surface's buoyancy flux
    /// is upward, the exchange coefficients from the first model level to the top of the mixed layer (the parcel's cloud base, or where its vertical speed
    /// vanishes) are Troen & Mahrt's K-profile, `K = kappa u* z (1 - z/zi)^2 / Phi`, instead of the local Richardson-number closure alone (the larger of the two
    /// is used). `bl_zi`: each column's mixed-layer depth (m, 0: none), for the diagnostics.
    pub kprof: bool,
    pub bl_zi: Vec<f64>,
    /// (fourteenth pass, off, with `kprof`) The exchange across the mixed layer's top is an explicit entrainment flux: the first interface at or above the top
    /// carries `K = w_e dz` at most (`knob("kentr")`; `w_e = A_e w'thv'_s / dthv`, dry convective closure; judgment A_e 0.2, floor 0.3 K on the jump), not the local closure's K.
    pub kentr: bool,
    /// (fourteenth pass, off, with `kentr`) Cloud-top entrainment of a stratocumulus-topped layer (`knob("scu")`): where the layer under the top holds cloud, its radiative
    /// cooling (the cooling of the cloudy layers under the top, W/m2) adds to the buoyancy flux driving the entrainment (judgment: efficiency 0.2). `bl_we`: each column's
    /// entrainment velocity (m/s, 0: none), `bl_sc`: 1 where the closure took the cloud-top case.
    pub scu: bool,
    pub bl_we: Vec<f64>,
    pub bl_sc: Vec<f64>,
    /// (fifteenth pass, off, with `kprof`) The mixed layer's depth is capped at the cloud base of its own well-mixed air and carried in time (`knob("mlcap")`; Stevens 2006 / Bretherton
    /// & Blossey: the subcloud layer ends at the LCL of its mean state; IFS Cy47r1 3.3.1 gives the cloud-topped case its own treatment): `bl_zp` is each column's depth (m, 0: none),
    /// relaxed to the parcel's top limited by the cloud base at the convective turnover time `zi / w*` (Deardorff's `w*`), and never above the cloud base; `bl_zc` is that cloud base
    /// (m above the ground, 0: none under the top of the model), for the diagnostics. `mlcap_tau` (`knob("mlcap_tau=s")`, 0: the turnover time) fixes the time instead.
    pub mlcap: bool,
    /// (fifteenth pass, off) The large-scale column's humidity between its cloud base and the trade inversion follows the trades' own (`knob("lstrade")`): not the convection's constant
    /// RH (`SBM_RH`) but BOMEX's, whose relative humidity of the total water is 1.00 at the cloud base (520 m), 0.96 at +0.031 of the surface pressure above it, 0.93 at +0.052,
    /// 0.88 at +0.078, 0.82 at +0.102, 0.54 at +0.128 and 0.29 at +0.152 (Siebesma et al. 2003 Table B1's qt and theta_l, `source notes: atmos11-sources.md` S1, saturation by
    /// a Bolton-form fit, judgment, `target/planet-cache/atmos15/PROGRESS.md`); in pressure so that this world's denser air keeps the shape. The column keeps the larger of the two RH (it only moistens),
    /// at most 0.92 (the coarse cell's cloud threshold, as the mixed layer's).
    /// `knob("lstrade=cap")`: the cap on that RH (1 or more: 0.92); 0: off.
    pub ls_trade: f64,
    pub mlcap_tau: f64,
    pub bl_zp: Vec<f64>,
    pub bl_zc: Vec<f64>,
    pub cmt_du: Vec<f64>,
    pub cmt_dv: Vec<f64>,
    pub ls_tsub_zb: f64,
    pub ls_tsub_zt: f64,
    pub(super) sat: Sat,
}

/// The time the large-scale air takes to settle to its balance, s (judgment: 30 Earth days, the radiative-convective adjustment of a tropical
/// column; it sets only how fast the large-scale air settles, `update_ls_sea`).
pub const LS_SEA_TAU: f64 = 30.0 * 86_400.0;

/// Earth's Rayleigh optical depth for the whole sunlight in the shortwave's reflection formula (fitted to Lacis & Hansen 1974 eq. 41: see `Atmos::new`).
pub const RAYLEIGH_TAU_BROADBAND: f64 = 0.0678;

/// The marine surface air: cooler than the sea's skin by this, K, at this relative humidity (fourth pass; sources in `source notes: atmos4-marine.md` G).
pub const SEA_AIR_DT: f64 = 1.0;
/// The heat the ocean's circulation takes out of the sea's mixed layer under the realm, W/m2 (fifth pass): the realm sits at 4.6 S, 54 E of this
/// world, the Seychelles' place on Earth, on the Seychelles-Chagos thermocline ridge (50-75 E, 5-12 S), where the ocean's mixing at the mixed layer's
/// base removes 45 (north-east) to 100 (south-west) W/m2 of the surface's gain and the warming advection (Foltz et al. 2010), and the Indian Ocean
/// north of 15 S gains heat at its surface (Yu, Jin & Weller 2007), 60.3 W/m2 at the Arabian Sea buoy (Weller et al. 1998, in Yu et al.):
/// `source notes: atmos4-marine.md` D4-D5. The buoy's 60.3 is taken (judgment: the one measured annual net in the basin, inside the ridge's
/// range). The fourth pass took the Pacific warm pool's 17.9 +- 10 W/m2 (TOGA COARE, Fairall et al. 1996): a place of weak uptake, not the realm's.
pub const OCEAN_Q: f64 = 60.3;
pub const RH_SEA_AIR: f64 = 0.80;

/// The energy the large-scale air carries out of the realm's column, W/m2 (judgment: 0, the atmosphere's own transport out of an equatorial column is
/// not derived here; with it 0 the realm's top balances the ocean's transport alone), and the sensitivity the large-scale sea's controller assumes for
/// the nudging energy, W/m2/K (judgment: 3, near a column's top-of-air answer to its warmth; it sets only how fast the large-scale air settles).
pub const LS_EXPORT: f64 = 0.0;
pub const LS_LAMBDA: f64 = 3.0;

/// (seventh pass) The cloud ice's shortwave mass extinction, m2/kg: Fu (1996) as the IFS takes it, beta = IWC (a0 + a1 / D), a0 = -9.45458e-5
/// m2/g, a1 = 2.52061 um m2/g, at the IFS's least effective diameter at the equator, 60 um (Sun & Rikus 1999; `source notes: atmos7-largescale.md`
/// I3-I4): 41.9 m2/kg (the first six passes: 54, r_e 30 um). Its longwave absorption, m2/kg: the first passes' 40 at 54 scaled by the same 1/D
/// (judgment: the geometric-optics limit, absorption and extinction both go as the area over the mass).
pub const ICE_EXT_60: f64 = (-9.45458e-5 + 2.52061 / 60.0) * 1000.0;
pub const ICE_K_60: f64 = 40.0 * ICE_EXT_60 / 54.0;

/// The fringe's width, m (judgment: the first pass's 8 columns of 4 km).
pub const FRINGE_M: f64 = 32_000.0;

/// The conversion time of cloud into rain and snow, s: 1000 s, Smith & Barstad's (2004) worked examples (their range 200-2000 s), the top of the
/// cold sites' 500-1000 s (Barstad & Smith 2005, table 8) and of the drops' growth time, 600-1000 s (Roe & Baker 2006, appendix B); the
/// sources in `source notes: atmos3-orographic.md`.
pub const CONV_TAU: f64 = 1000.0;

/// Carbon dioxide's molar mass, kg/mol (12.011 + 2 x 15.999 from the standard atomic weights, `source notes: atomic-weights.md`).
pub const M_CO2: f64 = 44.009e-3;

/// The mass mixing ratio of carbon dioxide in the world's nitrogen air at `ppm` of its molecules, kg/kg.
pub fn co2_mass_ratio(ppm: f64) -> f64 {
    ppm * 1e-6 * M_CO2 / M_N2
}

/// Surface density the rain fall-speed law was fitted at, kg/m3 (judgment: Earth's air at the ground).
pub(super) const RHO_FALL_REF: f64 = 1.2;

/// (tenth pass) The interface heights with every layer above `z_from` split into equal parts none thicker than `dz_max` (none changed for `dz_max` 0).
pub fn refine_levels(zf: &[f64], dz_max: f64, z_from: f64) -> Vec<f64> {
    if dz_max <= 0.0 {
        return zf.to_vec();
    }
    let mut out = vec![zf[0]];
    for k in 0..zf.len() - 1 {
        let (z0, z1) = (zf[k], zf[k + 1]);
        let n = if z0 >= z_from { ((z1 - z0) / dz_max).ceil().max(1.0) as usize } else { 1 };
        for i in 1..=n {
            out.push(z0 + (z1 - z0) * i as f64 / n as f64);
        }
    }
    out
}

/// The planetary albedo the season's sunlight is taken with (judgment: the world's own, `chem::climate::albedo` of its warmth, is 0.296; the live realm's is 0.32).
const SEASON_ALBEDO: f64 = 0.30;

/// The seasonal temperature anomaly of the large-scale air over the map's sea through the world's year, at 360 phases from the equinox, K: the steady periodic
/// answer of the sea's mixed layer (heat capacity `SEA_C`) to the star's daily-mean light at the map's latitude, C dT/dt = (1 - A) (Q(t) - Q_mean) - lambda T, damped by
/// lambda (`stats::LAMBDA`), integrated over six years of its 127-day time constant and kept for the last. The air above an ocean follows its warmth through the
/// boundary layer and the moist adiabat, so this is what the world's orbit gives the large-scale air; the weather's own sea, ground and cloud add their own on top.
pub fn season_table(w: &World) -> Vec<f64> {
    season_response(w, super::surface::SEA_C, super::stats::LAMBDA)
}

/// (tenth pass) The seasonal anomaly of a surface layer of heat capacity `c` (J/m2/K) damped at `lambda` (W/m2/K) under the star's daily-mean light at the
/// world's latitude, as `season_table` (which is this with the sea's mixed layer), 360 phases from the equinox, K.
pub fn season_response(w: &World, c: f64, lambda: f64) -> Vec<f64> {
    let n = 720usize;
    let q: Vec<f64> = (0..n).map(|i| w.sun.daily_mean(w.sun.year_s * (i as f64 + 0.5) / n as f64, w.lat)).collect();
    let qm = q.iter().sum::<f64>() / n as f64;
    let dt = w.sun.year_s / n as f64;
    let mut t = 0.0;
    let mut last = vec![0.0; n];
    for year in 0..6 {
        for i in 0..n {
            t += dt * ((1.0 - SEASON_ALBEDO) * (q[i] - qm) - lambda * t) / c;
            if year == 5 {
                last[i] = t;
            }
        }
    }
    let mean = last.iter().sum::<f64>() / n as f64;
    (0..360).map(|i| last[i * 2 + 1] - mean).collect()
}

/// (tenth pass) The half-swing (half the range between the warmest and the coldest month) of the air over a surface layer of heat capacity `c` at the
/// world's latitude, K: what the latitude and the sun's seasons give (the settings' `Air::swing` is a fixed number by the world's tilt, whatever the latitude).
pub fn season_half_swing(w: &World, c: f64, lambda: f64) -> f64 {
    let t = season_response(w, c, lambda);
    let (lo, hi) = t.iter().fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
    0.5 * (hi - lo)
}

impl Atmos {
    /// The season's temperature anomaly of the large-scale air at a time, K (linear between the table's phases).
    pub fn season_at(&self, t: f64) -> f64 {
        if !self.on_season || self.season.is_empty() {
            return 0.0;
        }
        // (eighth pass) the fringe's own mixed layer's season (`ls_season_own`): the anomaly now, whatever `t`
        if self.ls_season_own && self.ls_ocean && !self.on_pull {
            return self.ls_season_t;
        }
        self.season_table_at(t)
    }

    /// The prescribed season (`season_table`) at a time, K (linear between the table's phases).
    pub fn season_table_at(&self, t: f64) -> f64 {
        if !self.on_season || self.season.is_empty() {
            return 0.0;
        }
        let n = self.season.len();
        let x = (t / self.world.sun.year_s).rem_euclid(1.0) * n as f64 - 0.5;
        let (i, f) = (x.floor(), x - x.floor());
        let (a, b) = (self.season[(i as i64).rem_euclid(n as i64) as usize], self.season[(i as i64 + 1).rem_euclid(n as i64) as usize]);
        a * (1.0 - f) + b * f
    }
}

impl Atmos {
    pub fn new(world: World, spec: Spec, core: &CoreGround) -> Atmos {
        let sat = Sat::new();
        let (nx, ny) = spec.dims();
        let nc = nx * ny;
        let (x0, y0) = ((nx - spec.nx) / 2, (ny - spec.ny) / 2);
        let zf_base = stretched_levels(spec.nz, spec.dz0, spec.top);
        let zf = refine_levels(&zf_base, spec.dz_max, spec.dz_from);
        // ---- ground over the whole grid: the map, and the fringe of sea ----
        let mut s = Surface::flat_sea(nc, world.t_surface);
        let mut height = vec![0.0; nc];
        let mean_sea_t = {
            let (mut sum, mut n) = (0.0, 0);
            for i in 0..spec.nx * spec.ny {
                if core.kind[i] == Kind::Sea {
                    sum += core.t_deep[i];
                    n += 1;
                }
            }
            if n > 0 { sum / n as f64 } else { world.t_surface }
        };
        let land_c = super::surface::land_layers(world.sun.day_s, world.sun.year_s);
        for c in 0..nc {
            s.t_deep[c] = mean_sea_t;
            s.t_g[c] = mean_sea_t;
            s.t_slow[c] = mean_sea_t;
            s.t2[c] = mean_sea_t;
            s.fringe[c] = true;
        }
        for j in 0..spec.ny {
            for i in 0..spec.nx {
                let c = (j + y0) * nx + i + x0;
                let ci = j * spec.nx + i;
                s.fringe[c] = false;
                s.kind[c] = core.kind[ci];
                s.albedo[c] = core.albedo[ci];
                s.rgb[c] = [core.albedo[ci]; 3];
                s.z0[c] = core.z0[ci];
                s.t_deep[c] = core.t_deep[ci];
                s.t_g[c] = core.t_deep[ci];
                s.t_slow[c] = core.t_deep[ci];
                height[c] = core.height[ci];
                match core.kind[ci] {
                    Kind::Land => {
                        s.c_heat[c] = land_c.0;
                        s.g12[c] = land_c.1;
                        s.c2[c] = land_c.2;
                        s.t2[c] = core.t_deep[ci];
                        s.k_deep[c] = super::surface::LAND_K_DEEP;
                        s.soil_cap[c] = core.soil_cap[ci];
                        s.soil[c] = 0.6 * core.soil_cap[ci];
                    }
                    Kind::Lake => {
                        s.c_heat[c] = super::surface::LAKE_C;
                        s.k_deep[c] = super::surface::SEA_K_DEEP;
                    }
                    Kind::Sea => {}
                }
            }
        }
        // the fringe: terrain eases to the sea over the fringe's width, copying the nearest edge column's height
        let f = spec.fringe as f64;
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                if !s.fringe[c] {
                    continue;
                }
                let (ci, cj) = (i.clamp(x0, x0 + spec.nx - 1), j.clamp(y0, y0 + spec.ny - 1));
                let (di, dj) = ((i as f64 - ci as f64).abs(), (j as f64 - cj as f64).abs());
                let d = (di * di + dj * dj).sqrt();
                let edge = height[cj * nx + ci];
                let taper = (1.0 - d / f).max(0.0);
                height[c] = edge * taper * taper;
                // land on the edge continues as land for the first half of the fringe, so a coast is not invented there
                if edge > 5.0 && d <= f * 0.5 {
                    s.kind[c] = Kind::Land;
                    s.albedo[c] = s.albedo[cj * nx + ci];
                    s.rgb[c] = s.rgb[cj * nx + ci];
                    s.z0[c] = s.z0[cj * nx + ci];
                    s.c_heat[c] = land_c.0;
                    s.g12[c] = land_c.1;
                    s.c2[c] = land_c.2;
                    s.k_deep[c] = super::surface::LAND_K_DEEP;
                    s.soil_cap[c] = s.soil_cap[cj * nx + ci];
                    s.soil[c] = 0.6 * s.soil_cap[c];
                    s.t_deep[c] = s.t_deep[cj * nx + ci];
                    s.t_g[c] = s.t_deep[c];
                    s.t2[c] = s.t_deep[c];
                    s.t_slow[c] = s.t_deep[c];
                }
            }
        }
        s.height = height.clone();
        let grid = Grid::new(&sat, &GridSpec { nx, ny, dx: spec.dx, zf: &zf, g: world.g, p_surface: world.p_surface, t_surface: world.t_surface, lapse: world.lapse, t_strat: world.t_strat, height: &height, f0: world.coriolis() });
        let mut m = Model::new(grid, Sat::new());
        if zf.len() != zf_base.len() {
            // (tenth pass) the sponges are the stretched grid's, by height: each refined layer takes the rate of the unrefined layer it lies in
            let sp = super::model::wind_sponge(zf_base.len() - 1);
            let (nb, nr) = (zf_base.len() - 1, zf.len() - 1);
            let base_of = |k: usize| -> usize { let zm = 0.5 * (zf[k] + zf[k + 1]); (0..nb).find(|&b| zm < zf_base[b + 1]).unwrap_or(nb - 1) };
            let scal: Vec<f64> = (0..nb).map(|k| if k + 1 == nb { 1.0 / 600.0 } else if k + 2 == nb { 1.0 / 1800.0 } else if k + 3 == nb { 1.0 / 6000.0 } else { 0.0 }).collect();
            m.sponge_wind = (0..nr).map(|k| sp[base_of(k)]).collect();
            m.sponge = (0..nr).map(|k| scal[base_of(k)]).collect();
        }
        // judgment: cloud forms at 93% humidity in a cell as coarse as these (see `thermo::adjust`)
        m.rh_crit = 0.93;
        // fringe weights: 0 inside the map, rising with the square of the columns outside it
        let mut nudge_w = vec![0.0; nc];
        let reach = ((nx - spec.nx) / 2).max(1) as f64;
        for j in 0..ny {
            for i in 0..nx {
                let di = (x0 as f64 - i as f64).max(i as f64 - (x0 + spec.nx - 1) as f64).max(0.0);
                let dj = (y0 as f64 - j as f64).max(j as f64 - (y0 + spec.ny - 1) as f64).max(0.0);
                nudge_w[j * nx + i] = (di.max(dj) / reach).clamp(0.0, 1.0).powi(2);
            }
        }
        // latitudes of the rows and longitudes of the columns
        let row_lat: Vec<f64> = (0..ny).map(|j| world.lat + (j as f64 - (y0 as f64 + (spec.ny as f64 - 1.0) / 2.0)) * spec.dx / world.radius).collect();
        let col_lon: Vec<f64> = (0..nx).map(|i| (i as f64 - (x0 as f64 + (spec.nx as f64 - 1.0) / 2.0)) * spec.dx / (world.radius * cos(world.lat))).collect();
        // Rayleigh scattering optical depth of the air column for the whole sunlight (fifth pass): the depth at which the shortwave's reflection
        // 0.5 tau / (mu + 0.5 tau) has Lacis & Hansen 1974's spherical albedo of Earth's Rayleigh atmosphere for the entire solar spectrum, 6.0 %
        // (their eq. 41, R(mu) = 0.28 / (1 + 6.43 mu), "the average of R over all sun angles is 6.0% for the entire solar spectrum";
        // `source notes: atmos5-radiation.md` R3): 0.0678 (the formula then follows theirs within 0.004 for mu 0.5-1). Times the world's column
        // mass over Earth's (judgment: linear in the air's mass). The first four passes used the depth at green light, 0.098, for the whole
        // spectrum: Earth's clear sky reflected 8.3 % in place of 6.0 %.
        let tau_ray = RAYLEIGH_TAU_BROADBAND * (world.p_surface / world.g) / EARTH_COLUMN_KG_M2;
        let nz_l = zf.len() - 1;
        let year_s = world.sun.year_s;
        let mut a = Atmos {
            rad: RadParams { a_bg: 0.0, a_v: 0.0, k_l: 100.0, k_i: ICE_K_60, p_surface: world.p_surface, s_c: 0.02, tau_ray, eps_g: 0.98, ext_l: 150.0, ext_i: ICE_EXT_60, spectral: true, q_co2: co2_mass_ratio(world.co2_ppm) },
            world,
            spec,
            m,
            s,
            time: 0.0,
            x0,
            y0,
            row_lat,
            col_lon,
            rad_heat: vec![0.0; nz_l * nc],
            rad_sw: vec![0.0; nc],
            rad_lw: vec![0.0; nc],
            rad_at: -1.0e30,
            col_olr: vec![0.0; nc],
            col_sw_up: vec![0.0; nc],
            col_toa: vec![0.0; nc],
            drv_thil: vec![0.0; nz_l],
            drv_qt: vec![0.0; nz_l],
            drv_qt_marine: vec![0.0; nz_l],
            fringe_sea_bl: false,
            cape_lnb: false,
            drv_u: vec![0.0; nz_l],
            drv_v: vec![0.0; nz_l],
            nudge_w,
            acc: Budget::default(),
            phys_acc: 0.0,
            rain_rate: vec![0.0; nc],
            snow_rate: vec![0.0; nc],
            evap_rate: vec![0.0; nc],
            sh_flux: vec![0.0; nc],
            on_radiation: true,
            on_surface: true,
            coare_on: true,
            sbm_liq: false,
            on_turbulence: true,
            on_micro: true,
            on_convection: true,
            on_nudge: true,
            on_driver_weather: true,
            on_wtg: true,
            on_season: true,
            season: Vec::new(),
            threads: 1,
            prof: [0.0; 10],
            tau_slow: super::surface::tau_slow(year_s),
            ls_w0: 0.0,
            ls_w0_override: None,
            zone_p: 0.0,
            zone_stat: [0.0; 4],
            zone_gms: 0.0,
            zone_d: 0.0,
            ls_share_override: None,
            conv_tau: CONV_TAU,
            on_pull: false,
            conv_sbm: true,
            on_interior_relax: false,
            on_ls_follow: false,
            ls_sea: mean_sea_t,
            ls_sea_tau: LS_SEA_TAU,
            ls_trop: 0.0,
            ls_stat: [0.0; 3],
            diag_low: Vec::new(),
            diag_col: Vec::new(),
            diag_conv: Vec::new(),
            conv_mf: true,
            conv_rain: vec![0.0; nc],
            conv_kind: vec![0; nc],
            conv_snow: vec![0.0; nc],
            conv_total: vec![0.0; nc],
            cloud_frac: true,
            conv_fall: true,
            conv_base: vec![f64::INFINITY; nc],
            ls_rain: 0.0,
            ls_q_own: false,
            ls_qt: Vec::new(),
            ls_e_sea: [0.0; 2],
            anvil_f1: true,
            cloud_overlap: true,
            ls_plume: true,
            ls_plume_excess: false,
            ls_ocean: false,
            ls_plume_h: false,
            anvil_e1: false,
            anvil_qsat: vec![0.0; nz_l * nc],
            ls_q_ocean: [OCEAN_Q, 0.0],
            ocean_take: vec![0.0; nc],
            sea_fnet: vec![0.0; nc],
            anvil_book: Vec::new(),
            anvil_hw: true,
            anvil_sub: true,
            anvil_ovh: true,
            ice_vt: Vec::new(),
            ice_nc: Vec::new(),
            conv_ax: 1.0,
            conv_dd: 1.0,
            conv_dd_lin: false,
            fringe_bl_own: true,
            strat_pf: true,
            ls_dom: true,
            ls_rain_map: 0.0,
            ls_season_own: false,
            ls_season_t: 0.0,
            ls_fnet_year: f64::NAN,
            ls_x: [0.0; 4],
            ls_dgw_l: 0.0,
            ls_dgw_alpha: super::phys::DGW_ALPHA,
            ls_mf: Vec::new(),
            ls_dgw_stat: [0.0; 3],
            ls_bl_own: false,
            ls_bl: [0.0; 3],
            ls_season_lambda: 0.0,
            diag_layer: None,
            ls_tinv: 0.0,
            ls_tinv_rh: 0.35,
            ls_fy_cum: false,
            ls_fy_t: 0.0,
            ls_tsub: 0.0,
            ls_tsub_zb: 1500.0,
            ls_tsub_zt: 2100.0,
            ls_tauw: 6.0,
            conv_cmt: 0.0,
            kprof: false,
            bl_zi: vec![0.0; nc],
            kentr: false,
            scu: false,
            bl_we: vec![0.0; nc],
            bl_sc: vec![0.0; nc],
            mlcap: false,
            ls_trade: 0.0,
            mlcap_tau: 0.0,
            bl_zp: vec![0.0; nc],
            bl_zc: vec![0.0; nc],
            cmt_du: vec![0.0; nz_l * nc],
            cmt_dv: vec![0.0; nz_l * nc],
            ls_tf: false,
            sat,
        };
        a.set_threads(super::par::max_threads().min((nc / 400).max(1)));
        a.season = season_table(&a.world);
        a.ls_season_t = a.season_table_at(a.time);
        a.ls_x[0] = a.ls_season_t;
        a.calibrate_greenhouse_default();
        a.update_driver();
        a.initial_state();
        a
    }

    /// A first greenhouse: the well-mixed gases and vapour absorb in proportion to their mass and the pressure.
    /// judgment: values that put the grey column's surface near the world's warmth; tuned in `calibrate`.
    fn calibrate_greenhouse_default(&mut self) {
        let col = self.world.p_surface / self.world.g;
        // optical depth of the well-mixed part = a_bg * col / 2 ; vapour part a_v * q column
        self.rad.a_bg = 1.6 / (0.5 * col);
        self.rad.a_v = 0.07 * 2.0;
    }

    /// Paint the map's ground with the bare ground's colours (`realm::ground_rgb_of`: linear albedo, one per map column, row 0 the southernmost); the fringe's
    /// land takes its edge column's. For the pictures only (the physics' albedo is `Surface::albedo`).
    pub fn paint_ground(&mut self, rgb: &[[f64; 3]]) {
        let (nx, ny) = (self.spec.nx, self.spec.ny);
        for j in 0..ny {
            for i in 0..nx {
                let c = self.col(i, j);
                if self.s.kind[c] == Kind::Land {
                    self.s.rgb[c] = rgb[j * nx + i];
                }
            }
        }
        let gx = self.m.grid.nx;
        for c in 0..self.m.grid.nc {
            if self.s.fringe[c] && self.s.kind[c] == Kind::Land {
                let (i, j) = (c % gx, c / gx);
                let (ci, cj) = (i.clamp(self.x0, self.x0 + nx - 1), j.clamp(self.y0, self.y0 + ny - 1));
                self.s.rgb[c] = self.s.rgb[cj * gx + ci];
            }
        }
    }

    /// Spin the sea and the ground up to the state they hold under this weather, fast: `years` of the world's years of their slow answer in `years / speed`
    /// of weather, by running with the sea's and lakes' mixed layers, the land's deeper layer and the memory of the deep pull (`tau_slow`) all
    /// `speed` times smaller, then putting them back. The equilibrium of the ground's budget does not depend on its heat capacities or on the pull's
    /// memory (they set only how fast it is reached), so this reaches the same state `speed` times sooner (the accelerated spin-up, judgment: the
    /// day's swing of a mixed layer `speed` times thinner is the one thing it changes, about 0.4 K at 20). Returns the seconds of weather run.
    pub fn spin_up_ground(&mut self, years: f64, speed: f64) -> f64 {
        self.spin_up_ground_watch(years, speed, 0.0, &mut |_, _| {})
    }

    /// `spin_up_ground`, calling `watch(self, fraction of the spin-up done)` every `every` seconds of the sped-up weather (0: only at the end; the
    /// run is stepped in those pieces, so a watched spin-up is not bit-identical to an unwatched one).
    pub fn spin_up_ground_watch(&mut self, years: f64, speed: f64, every: f64, watch: &mut dyn FnMut(&Atmos, f64)) -> f64 {
        let nc = self.m.grid.nc;
        let (c0, c20, tau0) = (self.s.c_heat.clone(), self.s.c2.clone(), self.tau_slow);
        for c in 0..nc {
            if self.s.kind[c] != Kind::Land {
                self.s.c_heat[c] /= speed;
            } else {
                self.s.c2[c] /= speed;
            }
        }
        self.tau_slow /= speed;
        let ls_tau0 = self.ls_sea_tau;
        self.ls_sea_tau /= speed;
        // the orbit sped up with them (the season's light and the large-scale air's season come round `speed` times faster; the day keeps its length), so
        // each sped-up year sees a whole year of the sun; afterwards the clock is put back where it was, the season's phase with it
        let (year0, t0) = (self.world.sun.year_s, self.time);
        self.world.sun.year_s /= speed;
        let span = years * self.world.sun.year_s;
        if every > 0.0 {
            let mut done = 0.0;
            while done < span - 1e-6 {
                let piece = every.min(span - done);
                self.step(piece);
                done += piece;
                watch(self, done / span);
            }
        } else {
            self.step(span);
        }
        self.world.sun.year_s = year0;
        self.time = t0;
        self.rad_at = t0;
        self.s.c_heat = c0;
        self.s.c2 = c20;
        self.tau_slow = tau0;
        self.ls_sea_tau = ls_tau0;
        span
    }

    /// An experiment switch by name, `name` or `name=value` (development: the debug tests' `ATMOS_KNOB`). Unknown names panic, so a typo is not a silent run.
    pub fn knob(&mut self, k: &str) {
        if k.is_empty() {
            return;
        }
        let (name, val) = match k.split_once('=') {
            Some((n, v)) => (n, v.parse::<f64>().unwrap_or(f64::NAN)),
            None => (k, 1.0),
        };
        match name {
            "conv" => self.on_convection = val != 0.0,
            "wtg" => self.on_wtg = val != 0.0,
            "zone" => self.world.ls_ascent = if val != 0.0 { 0.05 } else { 0.0 },
            "season" => self.on_season = val != 0.0,
            "rhc" => self.m.rh_crit = val,
            "nuh" => self.m.nu_h = val,
            "conv_tau" => self.conv_tau = val,
            "grey" => self.rad.spectral = val == 0.0,
            "pull" => self.on_pull = val != 0.0,
            "sbm" => self.conv_sbm = val != 0.0,
            "mf" => self.conv_mf = val != 0.0,
            "cf" => self.cloud_frac = val != 0.0,
            "fall" => self.conv_fall = val != 0.0,
            "lsq" => self.ls_q_own = val != 0.0,
            "lsrain" => self.ls_rain = val / self.world.sun.year_s,
            "f1" => self.anvil_f1 = val != 0.0,
            "ovl" => self.cloud_overlap = val != 0.0,
            "zb" => self.ls_plume = val != 0.0,
            "zbx" => self.ls_plume_excess = val != 0.0,
            "lso" => self.ls_ocean = val != 0.0,
            "zbh" => self.ls_plume_h = val != 0.0,
            "ae1" => self.anvil_e1 = val != 0.0,
            "hw" => self.anvil_hw = val != 0.0,
            "sub" => self.anvil_sub = val != 0.0,
            "ovh" => self.anvil_ovh = val != 0.0,
            "lss" => self.ls_season_own = val != 0.0,
            "dgw" => self.ls_dgw_l = val * 1000.0,
            "dgwa" => self.ls_dgw_alpha = val,
            "lsbl" => self.ls_bl_own = val != 0.0,
            "lsr" => self.ls_season_lambda = val,
            "lstf" => self.ls_tf = val != 0.0,
            "tinv" => self.ls_tinv = val,
            "lsy" => self.ls_fy_cum = val != 0.0,
            "tsub" => self.ls_tsub = val * 0.01,
            "tsubz" => self.ls_tsub_zb = val,
            "tsubt" => self.ls_tsub_zt = val,
            "tauw" => self.ls_tauw = val,
            "cmt" => self.conv_cmt = val,
            "kprof" => self.kprof = val != 0.0,
            "kentr" => self.kentr = val != 0.0,
            "scu" => self.scu = val != 0.0,
            "mlcap" => self.mlcap = val != 0.0,
            "lstrade" => self.ls_trade = if val >= 1.0 { 0.92 } else { val.max(0.0) },
            "mlcap_tau" => self.mlcap_tau = val,
            "dweather" => self.on_driver_weather = val != 0.0,
            "tinvrh" => self.ls_tinv_rh = val,
            "flsea" => self.fringe_sea_bl = val != 0.0,
            "lnb" => self.cape_lnb = val != 0.0,
            "lsd" => self.ls_dom = val != 0.0,
            "ax" => self.conv_ax = val,
            "ddf" => self.conv_dd = val,
            "ddl" => self.conv_dd_lin = val != 0.0,
            "flbl" => self.fringe_bl_own = val != 0.0,
            "spf" => self.strat_pf = val != 0.0,
            "iss" => self.m.sat.ice_ss = val != 0.0,
            "ice60" => {
                // the ice's optics at the sixth pass's r_e 30 um (54 and 40 m2/kg) or the IFS's tropical 60 um (`Atmos::new`)
                if val != 0.0 { self.rad.ext_i = ICE_EXT_60; self.rad.k_i = ICE_K_60; } else { self.rad.ext_i = 54.0; self.rad.k_i = 40.0; }
            }
            "lsair" => self.ls_sea += val,
            "relax" => self.on_interior_relax = val != 0.0,
            "ls_follow" => self.on_ls_follow = val != 0.0,
            "ocean_q" => self.world.ocean_q = val,
            "coare" => self.coare_on = val != 0.0,
            "sbm_liq" => self.sbm_liq = val != 0.0,
            "sponge0" => self.m.sponge_wind.iter_mut().for_each(|s| *s = 0.0),
            _ => panic!("unknown knob {k}"),
        }
    }

    /// Set the threads the step runs on (at most the pool's: `ANGEL_WEATHER_THREADS`, else the machine's cores).
    pub fn set_threads(&mut self, n: usize) {
        self.threads = n.clamp(1, super::par::max_threads());
        self.m.threads = self.threads;
        self.m.poisson.threads = self.threads;
    }

    pub fn nx(&self) -> usize {
        self.m.grid.nx
    }

    pub fn ny(&self) -> usize {
        self.m.grid.ny
    }

    pub(super) fn phys_acc_get(&self) -> f64 {
        self.phys_acc
    }

    pub(super) fn phys_acc_set(&mut self, v: f64) {
        self.phys_acc = v;
    }

    pub(super) fn rad_at_get(&self) -> f64 {
        self.rad_at
    }

    pub(super) fn set_rad_at(&mut self) {
        self.rad_at = self.time;
    }

    pub(super) fn rad_heat(&self) -> &[f64] {
        &self.rad_heat
    }

    pub(super) fn rad_heat_mut(&mut self) -> &mut [f64] {
        &mut self.rad_heat
    }

    pub(super) fn rad_sw(&self) -> &[f64] {
        &self.rad_sw
    }

    pub(super) fn rad_sw_mut(&mut self) -> &mut [f64] {
        &mut self.rad_sw
    }

    /// Shortwave and net longwave into the ground at a column, W/m2, as last computed.
    pub fn rad_sw_pub(&self, c: usize) -> f64 {
        self.rad_sw[c]
    }

    pub fn rad_lw_pub(&self, c: usize) -> f64 {
        self.rad_lw[c]
    }

    pub(super) fn rad_lw(&self) -> &[f64] {
        &self.rad_lw
    }

    pub(super) fn rad_lw_mut(&mut self) -> &mut [f64] {
        &mut self.rad_lw
    }

    /// All the water in the air, the soil and the snow, kg.
    pub fn water_total(&self) -> f64 {
        let (nz, nc, nx) = (self.m.grid.nz, self.m.grid.nc, self.m.grid.nx);
        let mut t = 0.0;
        for k in 0..nz {
            for c in 0..nc {
                let i = k * nc + c;
                t += self.m.grid.cell_mass(k, c) * (self.m.qt[i] + self.m.qr[i] + self.m.qs[i] + self.m.qa[i] + self.m.qw[i] + self.m.qrc[i] + self.m.qsc[i]);
            }
        }
        for c in 0..nc {
            t += (self.s.soil[c] + self.s.swe[c] + self.conv_rain[c] + self.conv_snow[c]) * self.m.grid.area(c / nx);
        }
        t
    }

    /// All the energy of the air and the ground's skin, J: static energy with the latent heat of the vapour, less the heat of
    /// fusion the snow in the air and on the ground holds, plus the skin's heat. (The winds' kinetic energy is not in it.)
    pub fn energy_total(&self) -> f64 {
        let (nz, nc, nx) = (self.m.grid.nz, self.m.grid.nc, self.m.grid.nx);
        let r = &self.m.grid.reference;
        let mut t = 0.0;
        for c in 0..nc {
            let gnd = self.m.grid.ground[c];
            for k in self.m.grid.kg[c]..nz {
                let i = k * nc + c;
                let z = 0.5 * (r.zf[k].max(gnd) + r.zf[k + 1]);
                t += self.m.grid.cell_mass(k, c) * (CP_D * r.pi[k] * self.m.thil[i] + self.world.g * z + L_V * self.m.qt[i] - L_F * (self.m.qs[i] + self.m.qa[i] + self.m.qsc[i]));
            }
            t += self.m.grid.area(c / nx) * (self.s.c_heat[c] * self.s.t_g[c] + self.s.c2[c] * self.s.t2[c] - L_F * (self.s.swe[c] + self.conv_snow[c]));
        }
        t
    }

    /// The energy the budget says came in, J: the star's light taken, the longwave lost, the deep's heat, the nudging, the
    /// large-scale ascent, and the heat of fusion carried off by snow into open water.
    pub fn energy_in(&self) -> f64 {
        let b = &self.acc;
        b.sw_in - b.sw_out - b.olr + b.deep_heat + b.nudge_energy + b.ls_energy + b.snow_heat + b.from_below_heat + b.dyn_heat
    }

    /// The wire's soak-in (docs/WORLD-REACT.md, "One water book with the air"): the ground under column `c` takes up to `kg_m2` of water out of the land's
    /// bucket (`Surface::soil`), booked in `Surface::drain` and `Budget::drain` (times the cell's area) in the same call; nothing off land. Returns the
    /// kg/m2 taken.
    pub fn drain_soil(&mut self, c: usize, kg_m2: f64) -> f64 {
        if self.s.kind[c] != Kind::Land || !(kg_m2 > 0.0) {
            return 0.0;
        }
        let take = kg_m2.min(self.s.soil[c]);
        self.s.soil[c] -= take;
        self.s.drain[c] += take;
        self.acc.drain += take * self.m.grid.area(c / self.m.grid.nx);
        take
    }

    /// The wire's vapour from below: `kg` of water the liquids and the ground let go (evaporation, boiling, the pores' steam) put into the vapour of
    /// column `c`'s lowest air layer at the air's temperature (its liquid-ice potential temperature kept, so the latent heat L_v kg comes with it),
    /// booked in `Budget::from_below` and `from_below_heat`.
    pub fn from_below(&mut self, c: usize, kg: f64) {
        if !(kg > 0.0) {
            return;
        }
        let k = self.m.grid.kg[c];
        let mass = self.m.grid.cell_mass(k, c);
        if mass <= 0.0 {
            return;
        }
        self.m.qt[k * self.m.grid.nc + c] += kg / mass;
        self.acc.from_below += kg;
        self.acc.from_below_heat += L_V * kg;
    }

    /// Run only the physics (no winds) for `n` calls of `dt`, for checking the books.
    pub fn physics_only(&mut self, dt: f64, n: usize) {
        for _ in 0..n {
            self.time += dt;
            self.physics(dt);
        }
    }

    /// Index of the map's column (i, j), j from the south.
    pub fn col(&self, i: usize, j: usize) -> usize {
        (j + self.y0) * self.m.grid.nx + i + self.x0
    }

    /// The large-scale air for the time: the world's own wind and humidity with the passing of weather over them.
    pub fn update_driver(&mut self) {
        let r = self.m.grid.reference.clone();
        let nz = r.nz();
        let t = self.time;
        let day = 86_400.0; // Earth days: judgment, the synoptic spell lengths are in the waves' own terms
        let season = self.season_at(t);
        let (mut fs, mut dir, mut rh) = (1.0, 0.0, self.world.rh_marine);
        if self.on_driver_weather {
            let ph = |k: u32| hash01(self.world.seed, k) * 2.0 * PI;
            // judgment: three spells of 2.7, 6.3 and 11 Earth days: a few waves passing by
            fs = 1.0 + 0.30 * sin(2.0 * PI * t / (2.7 * day) + ph(1)) + 0.20 * sin(2.0 * PI * t / (6.3 * day) + ph(2));
            dir = 0.45 * sin(2.0 * PI * t / (4.1 * day) + ph(3)) + 0.25 * sin(2.0 * PI * t / (9.5 * day) + ph(4));
            rh = self.world.rh_marine + 0.07 * sin(2.0 * PI * t / (5.2 * day) + ph(5)) + 0.04 * sin(2.0 * PI * t / (11.0 * day) + ph(6));
        }
        let (bu, bv) = match self.world.wind_from {
            0 => (1.0, 0.0),
            1 => (-1.0, 0.0),
            2 => (0.0, -1.0),
            _ => (0.0, 1.0),
        };
        let (cd, sd) = (cos(dir), sin(dir));
        // the large-scale air's own column: the settings' sounding (the first passes, `on_pull`) or the marine column of the large-scale sea
        let (col_t, col_q, z_trop) = if self.on_pull {
            let zt = (self.world.t_surface - self.world.t_strat) / self.world.lapse;
            (r.t.clone(), vec![0.0; nz], zt)
        } else {
            // the season is the large-scale sea's: the whole column is the moist adiabat of the season's sea (a uniform warming of the air over a sea
            // whose boundary layer moistened with it put the boundary layer's parcel off its own column, buoyant by up to 4 K at 7 km over the flat sea:
            // the column's humidity, held at its own temperature's, was then under the convection's reference and the convection only shallow)
            self.marine_column(self.ls_sea + season, rh / self.world.rh_marine)
        };
        self.ls_trop = z_trop;
        for k in 0..nz {
            let z = r.zc[k];
            // judgment: the wind rises from its 10 m value to half as much again by 3 km and holds, and dies in the lid's sponge
            let s = self.world.wind_speed * fs * (1.0 + 0.5 * (z / 3000.0).min(1.0));
            let (ex, ey) = (bu * cd - bv * sd, bu * sd + bv * cd);
            self.drv_u[k] = s * ex;
            self.drv_v[k] = s * ey;
            // the season: a uniform ice-liquid temperature anomaly through the troposphere (the boundary layer and the moist adiabat tie it to the sea's warmth; judgment),
            // fading to nothing over the 1.5 km above the tropopause
            let fade = ((z_trop + 1500.0 - z) / 1500.0).clamp(0.0, 1.0);
            if self.on_pull {
                self.drv_thil[k] = col_t[k] / r.pi[k] + season * fade / r.pi[k];
                let qs = self.sat.q_sat_liq(r.t[k] + season * fade, r.p[k]);
                // Manabe-Wetherald shape: relative humidity falls with pressure to zero near the top (judgment)
                let shape = ((r.p[k] / r.p_surface - 0.05) / 0.95).clamp(0.0, 1.0);
                self.drv_qt[k] = rh * shape * qs;
            } else {
                self.drv_thil[k] = col_t[k] / r.pi[k];
                self.drv_qt[k] = if self.ls_q_own && self.ls_qt.len() == nz { self.ls_qt[k] } else { col_q[k] };
                self.drv_qt_marine[k] = col_q[k];
            }
        }
    }

    /// (tenth pass) The mean lapse, K/m, of the large-scale marine column (`marine_column` at the large-scale sea's own warmth) between two heights, from
    /// the model's own layers (interpolated): the number to set against the settings' fixed `Air::lapse`.
    pub fn column_lapse(&self, z0: f64, z1: f64) -> f64 {
        let r = &self.m.grid.reference;
        let (col, _, _) = self.marine_column(self.ls_sea, 1.0);
        let at = |z: f64| -> f64 {
            if z <= r.zc[0] {
                return col[0];
            }
            for k in 1..r.nz() {
                if z <= r.zc[k] {
                    let f = (z - r.zc[k - 1]) / (r.zc[k] - r.zc[k - 1]);
                    return col[k - 1] + f * (col[k] - col[k - 1]);
                }
            }
            col[r.nz() - 1]
        };
        (at(z0) - at(z1)) / (z1 - z0)
    }

    /// The marine column over a sea of skin temperature `sst` (fourth pass): the large-scale air the world's sea makes, in place of the settings' fixed
    /// sounding. At the sea the air is `SEA_AIR_DT` cooler than the skin at `RH_SEA_AIR` humidity (scaled by `rh_scale`, the passing weather's); a
    /// mixed layer above it (its potential temperature and its water the surface air's: the subcloud layer of the trade-wind boundary layer) up to the
    /// level where it saturates (the cloud base); over it the moist pseudo-adiabat of that air (moist static energy cp T + g z + L_v q_s kept, over liquid:
    /// the tropical free troposphere is on the moist adiabat of its boundary layer's air: Held & Soden 2006, Emanuel, Neelin & Bretherton 1994,
    /// `source notes: atmos4-marine.md` H) until the world's upper air `t_strat`, isothermal above. The humidity above the cloud base is the
    /// convection's own reference (`phys::SBM_RH` of saturation: the large-scale air is the convecting tropics' air), above the tropopause the
    /// tropopause's mixing ratio. (The first passes' 85 % with the Manabe-Wetherald shape, `rh_marine`, the one number fitted to the rain, is not used.)
    /// Heights and pressures are the reference's (the model's own thermodynamics). Returns the temperature and the total water of each layer middle,
    /// and the tropopause's height, m.
    pub fn marine_column(&self, sst: f64, rh_scale: f64) -> (Vec<f64>, Vec<f64>, f64) {
        let r = &self.m.grid.reference;
        let nz = r.nz();
        let (g, ps) = (self.world.g, r.p_surface);
        let (ta, q0) = if self.ls_bl_own && self.ls_bl[2] > 0.0 {
            // (ninth pass, `ls_bl_own`) the fringe's own sea air
            (self.ls_bl[0], self.ls_bl[1] * rh_scale)
        } else {
            let ta = sst - SEA_AIR_DT;
            (ta, (RH_SEA_AIR * rh_scale).min(0.99) * self.sat.q_sat_liq(ta, ps))
        };
        // the dry adiabat from the sea to the cloud base, in 5 m steps
        let t_dry = |z: f64| ta * libm::exp(KAPPA * libm::log(self.p_at(z) / ps));
        let mut z_lcl = 0.0;
        while z_lcl < 5000.0 && self.sat.q_sat_liq(t_dry(z_lcl), self.p_at(z_lcl)) > q0 {
            z_lcl += 5.0;
        }
        let t_lcl = t_dry(z_lcl);
        let h0 = CP_D * t_lcl + g * z_lcl + L_V * q0;
        let (mut col_t, mut col_q) = (vec![0.0; nz], vec![0.0; nz]);
        let mut z_trop = r.zf[nz];
        let mut t = t_lcl;
        // the temperature whose saturated moist static energy at (z, p) is h
        let t_of = |h: f64, z: f64, p: f64, guess: f64| -> f64 {
            let mut t = guess;
            for _ in 0..30 {
                let qs = self.sat.q_sat_liq(t, p);
                let f = CP_D * t + g * z + L_V * qs - h;
                let df = CP_D + L_V * (self.sat.q_sat_liq(t + 0.01, p) - qs) / 0.01;
                let step = f / df;
                t -= step;
                if step.abs() < 1e-7 {
                    break;
                }
            }
            t
        };
        // (seventh pass, `ls_plume`) the saturated moist static energy of the column falls with height as the convection's own entraining plume
        // keeps zero buoyancy in it (Singh & O'Gorman 2013's zero-buoyancy plume, `source notes: atmos7-largescale.md` S1-S2): dh/dz = -eps (h - h_e)
        // with the plume saturated at the air's temperature, so dh*/dz = -eps L q* (1 - RH), RH the column's reference humidity and eps the mass-flux
        // scheme's deep entrainment, 1.75e-3 (1.3 - RH) (q*/q*_base)^3 per metre (`mflux`, C3), integrated in 50 m steps (theirs) from the cloud base
        // with all condensate falling out. The moist adiabat (off) is the undiluted plume: a column an entraining plume cannot rise in, the more
        // so the warmer it is (the warmer world's large-scale air stopped the scheme's plume at its cloud base: `debug_reference_plume`).
        let rh_ref = (SBM_RH * rh_scale).min(0.92);
        let qs_base = self.sat.q_sat_liq(t_lcl, self.p_at(z_lcl));
        // (judgment, `ls_plume_excess`) the plume may start with the scheme's least parcel excess, 0.2 K and 1e-4 kg/kg (C8)
        let h_start = if self.ls_plume_excess { h0 + CP_D * super::mflux::DT_MIN + L_V * super::mflux::DQ_MIN } else { h0 };
        let (mut h_s, mut z_s, mut t_s) = (h_start, z_lcl, t_lcl);
        let (mut su, mut qu) = (h_start - L_V * q0, q0);
        for k in 0..nz {
            let (z, p) = (r.zc[k], r.p[k]);
            if z <= z_lcl {
                col_t[k] = t_dry(z);
                // the coarse cell's cloud starts at `rh_crit` of saturation: the mixed layer's top is held just under it (judgment)
                col_q[k] = q0.min(0.92 * self.sat.q_sat_liq(col_t[k], p));
                continue;
            }
            if self.ls_plume && !self.ls_plume_h {
                // the plume in the scheme's own variables (`mflux`): ice-liquid static energy and total water, saturation adjusted with the model's
                // ice share (`thermo::adjust`, the freezing's heat in), entraining the column's air at the reference humidity, all condensate falling out
                // (S2's default), the column's temperature that of equal density (S2: "assuming the density of the plume and environment are equal")
                while z_s < z - 1e-6 {
                    let dz = (z - z_s).min(50.0);
                    let pz = self.p_at(z_s + dz);
                    if t_s > self.world.t_strat {
                        let qs_e = if self.sbm_liq { self.sat.q_sat_liq(t_s, self.p_at(z_s)) } else { self.sat.q_sat(t_s, self.p_at(z_s)) };
                        let x = qs_e / qs_base;
                        let eps = super::mflux::EPS_UP * (1.3 - rh_ref).max(0.0) * x * x * x;
                        let s_e = CP_D * t_s + g * z_s;
                        su -= eps * (su - s_e) * dz;
                        qu -= eps * (qu - rh_ref * qs_e) * dz;
                    }
                    z_s += dz;
                    let st = super::thermo::adjust(&self.sat, (su - g * z_s) / CP_D, qu, pz, 1.0);
                    // fallout: the condensate leaves with its latent heat (as the scheme's precipitation, `mflux`)
                    su += L_V * st.ql + L_S * st.qi;
                    qu = st.qv;
                    // the column's temperature of equal density: T_e (1 + 0.608 q_e) = T_u (1 + 0.608 q_u), q_e at the reference humidity
                    let tv_u = st.t * (1.0 + (1.0 / EPS - 1.0) * st.qv);
                    let mut te = st.t;
                    for _ in 0..4 {
                        let qe = rh_ref * if self.sbm_liq { self.sat.q_sat_liq(te, pz) } else { self.sat.q_sat(te, pz) };
                        te = tv_u / (1.0 + (1.0 / EPS - 1.0) * qe);
                    }
                    t_s = te;
                }
                t = t_s;
            } else if self.ls_plume {
                while z_s < z - 1e-6 {
                    let dz = (z - z_s).min(50.0);
                    if t_s > self.world.t_strat {
                        // the air's own saturation (over ice where it is cold), as the scheme's entrainment and the column's humidity take it
                        let qs = if self.sbm_liq { self.sat.q_sat_liq(t_s, self.p_at(z_s)) } else { self.sat.q_sat(t_s, self.p_at(z_s)) };
                        let x = qs / qs_base;
                        let eps = super::mflux::EPS_UP * (1.3 - rh_ref).max(0.0) * x * x * x;
                        h_s -= eps * L_V * qs * (1.0 - rh_ref) * dz;
                    }
                    z_s += dz;
                    t_s = t_of(h_s, z_s, self.p_at(z_s), t_s);
                }
                t = t_of(h_s, z, p, t);
            } else {
                t = t_of(h0, z, p, t);
            }
            if t <= self.world.t_strat {
                if z_trop > z {
                    z_trop = z;
                }
                t = self.world.t_strat;
            }
            col_t[k] = t.max(self.world.t_strat);
            // the convecting tropics' own humidity: the convection's reference (`phys::SBM_RH` of saturation on the adiabat) to the tropopause, and above it
            // the tropopause's mixing ratio (the cold trap)
            // (fifth pass: of the model's own saturation, over ice where its cloud is ice, as the convection's reference; `sbm_liq` brings back liquid's)
            let qs_k = if self.sbm_liq { self.sat.q_sat_liq(col_t[k], p) } else { self.sat.q_sat(col_t[k], p) };
            let rh_k = {
                let rh0 = (SBM_RH * rh_scale).min(0.92);
                if self.ls_trade > 0.0 {
                    // (fifteenth pass, `ls_trade`) BOMEX's relative humidity above the cloud base, in the fraction of the surface pressure above it
                    const TR: [(f64, f64); 7] = [(0.0, 1.00), (0.031, 0.96), (0.052, 0.93), (0.078, 0.88), (0.102, 0.82), (0.128, 0.54), (0.152, 0.29)];
                    let dx = (self.p_at(z_lcl) - p) / ps;
                    let mut rt = 0.0;
                    for w in TR.windows(2) {
                        if dx >= w[0].0 && dx <= w[1].0 {
                            rt = w[0].1 + (w[1].1 - w[0].1) * (dx - w[0].0) / (w[1].0 - w[0].0);
                        }
                    }
                    rh0.max(rt.min(self.ls_trade))
                } else {
                    rh0
                }
            };
            col_q[k] = if z_trop > z { rh_k * qs_k } else { col_q[k.saturating_sub(1)].min(SBM_RH * qs_k) };
            if self.ls_tinv > 0.0 && z > self.ls_tinv && z_trop > z {
                // (tenth pass, `ls_tinv`) the dry air above the trade inversion
                let ramp = ((z - self.ls_tinv) / 500.0).clamp(0.0, 1.0);
                let rh = (SBM_RH * rh_scale).min(0.92) * (1.0 - ramp) + self.ls_tinv_rh * ramp;
                col_q[k] = col_q[k].min(rh * qs_k);
            }
        }
        (col_t, col_q, z_trop)
    }

    /// Keep the large-scale sea's warmth (fourth pass): the warmth of the tropical sea whose marine column the large-scale air is, held where the air it
    /// brings in carries no net energy into the domain (the realm's column, as a part of the world's tropics, in balance at its own top with only the
    /// ocean's transport carried away: `LS_EXPORT`). The fringe's nudging energy over each call (W/m2 of the domain), filtered over a world day, moves it
    /// by dF/dt = -(N - LS_EXPORT) / (LS_LAMBDA ls_sea_tau): air warmer than the domain's (N > 0, the nudge heats) cools it. Not the local sea's warmth:
    /// tied to the realm's own sea, the large-scale air ran away with it (a 8 x 8 sea under it went 292 -> 328 K in a sped-up year, the nudge heating at
    /// 990 W/m2): the large-scale air is the tropics', which the realm does not set.
    pub(super) fn update_ls_sea(&mut self, dt: f64) {
        let e = self.acc.nudge_energy;
        let dom = self.m.grid.nc as f64 * self.m.grid.area(self.m.grid.ny / 2);
        if self.ls_stat[1] > 0.0 && dt > 0.0 {
            let n_now = (e - self.ls_stat[2]) / dom / dt;
            let f = 1.0 - libm::exp(-dt / self.world.sun.day_s);
            self.ls_stat[0] += f * (n_now - self.ls_stat[0]);
            self.ls_sea -= dt * (self.ls_stat[0] - LS_EXPORT) / (LS_LAMBDA * self.ls_sea_tau);
        }
        self.ls_stat[1] = 1.0;
        self.ls_stat[2] = e;
    }

    pub(super) fn initial_state(&mut self) {
        let nc = self.m.grid.nc;
        let nz = self.m.grid.nz;
        for k in 0..nz {
            for c in 0..nc {
                let i = k * nc + c;
                if self.m.grid.a[i] <= 0.0 {
                    continue;
                }
                self.m.thil[i] = self.drv_thil[k];
                self.m.qt[i] = self.drv_qt[k];
                self.m.u[i] = if self.m.grid.au[i] > 0.0 { self.drv_u[k] } else { 0.0 };
                self.m.v[i] = if self.m.grid.av[i] > 0.0 { self.drv_v[k] } else { 0.0 };
            }
        }
        self.m.diagnose();
        self.m.project();
        self.m.refresh_fluxes();
    }
}
