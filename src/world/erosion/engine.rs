//! The engine: one patch of ground, the forcing on it, and the clock.
//!
//! TWO MODES, ONE SET OF LAWS. Every process is a rate law of the ground and the forcing. In the CLIMATE mode (fast-forward,
//! years to millennia) the forcing is the long-term one: the mean runoff, with the discharge DISTRIBUTION the rivers' sediment
//! law is integrated over (`fluvial::FlowBins`), and the winds' distribution for the sand's flux. In the EVENT mode (a flash flood
//! cutting a channel, a landslide, a dune creeping, seconds to days) the forcing is one storm's runoff, one wind, one wave, and the
//! laws are the same laws at that instant. The bedrock's stream-power K is calibrated on long-term rates (Stock & Montgomery 1999),
//! so in an event it is divided by its mean over the discharge distribution (`fluvial::event_bedrock_factor`): averaged over
//! the distribution the event law gives back the world's K, which is what makes the two modes one law.
//!
//! HONEST TIME SCALING. Real rates are millimetres a year: at game speed 1 only the loose cover moves (a flood in a sand bed,
//! a slide, a dune's few metres a year), and bedrock does not. A game that wants to SEE a river cut rock runs the climate mode
//! at an acceleration of `years per second`; nothing in the laws is sped up, the step is longer.

use super::aeolian::{self, AeolianParams, AeolianStats, WindBins};
use super::coast::{self, CoastParams, CoastStats, Waves};
use super::fluvial::{self, FlowBins, FluvialParams, FluvialStats};
use super::frost;
use super::route::{self, Routing};
use super::slope::{self, FailStats, SlideParams, SlideRec, SlopeParams};
use super::solute;
use super::types::*;
use crate::world::chem::denude;

/// The longest round of a step, years, and the most rounds a step makes (`Erosion::step`). A round re-routes the flow over the ground as
/// it stands, so the round is how long the rivers run on one flow pattern: Hergarten 2020 (ESurf 8:841, §5): "In the worst case, the
/// implicit scheme acts on a deprecated flow pattern over almost the entire time step. ... the limitation of the maximum δt arising from
/// changes in the flow directions is more severe than the numerical error of the implicit scheme itself" (`source notes: erosion-step.md`
/// 6). judgment: 250 yr, from the measurement in `docs/WORLD-EROSION.md` 11 (a 200-node window of the limestone tile, 100 kyr from the v9
/// tile, uplift +2.29 m: the mean changed -3.17 m at rounds of 500 yr, -3.425 at 250, -3.452 at 100; one routing a 100 kyr step gave
/// -0.41); 4096 rounds (a step past 1 Myr has longer rounds).
pub const ROUND_YR: f64 = 250.0;
pub const ROUNDS_MAX: usize = 4096;

/// The forcing the engine reads, per node and for the patch.
#[derive(Clone, Debug)]
pub struct Climate {
    /// The world's gravity, m/s2.
    pub gravity: f64,
    /// Mean net runoff, m3 per m2 per s, each node.
    pub runoff_m_s: Vec<f64>,
    /// Rock uplift relative to base level, m/yr (0 for none).
    pub uplift_m_yr: Vec<f64>,
    /// Mean annual temperature and half the year's swing, K (karst and frost).
    pub temp_k: Vec<f64>,
    pub swing_k: Vec<f64>,
    /// The soil air's CO2, atm.
    pub co2_atm: f64,
    /// Share of the water's hunger a carbonate surface takes (`solute::S_SURFACE`).
    pub karst_s: f64,
    /// Pore-pressure ratio on slopes (0 dry).
    pub pore_ratio: Vec<f64>,
    /// The mean 10 m wind at each node, m/s, the direction it blows toward (radians from +x toward +y of the patch), the air's
    /// density (kg/m3) and a multiple of the sand's threshold at each node (1 dry and bare; moisture or a crust raise it).
    pub u10: Vec<f64>,
    pub wind_dir: f64,
    pub air_density: f64,
    pub thr_mult: Vec<f64>,
    /// The deep-water waves on the coast (`coast::fetch_waves` makes them from the wind and the fetch); none for no sea.
    pub waves: Option<Waves>,
    /// A water engine's own discharge, m3/s per node (the liquid lane): when set it replaces the routing's sum of runoff.
    pub q_override: Option<Vec<f64>>,
}

impl Climate {
    /// One climate over a patch of `n` nodes.
    pub fn uniform(n: usize, gravity: f64, runoff_m_yr: f64, temp_k: f64) -> Climate {
        Climate {
            gravity,
            runoff_m_s: vec![runoff_m_yr / YEAR_S; n],
            uplift_m_yr: vec![0.0; n],
            temp_k: vec![temp_k; n],
            swing_k: vec![10.0; n],
            co2_atm: 4.0e-4,
            karst_s: solute::S_SURFACE,
            pore_ratio: vec![0.0; n],
            u10: vec![0.0; n],
            wind_dir: 0.0,
            air_density: 1.2,
            thr_mult: vec![1.0; n],
            waves: None,
            q_override: None,
        }
    }
    pub fn mean_runoff_m_yr(&self) -> f64 {
        self.runoff_m_s.iter().sum::<f64>() / self.runoff_m_s.len().max(1) as f64 * YEAR_S
    }
}

/// Which processes run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Switches {
    pub uplift: bool,
    pub weathering: bool,
    pub creep: bool,
    pub failure: bool,
    pub incision: bool,
    pub transport: bool,
    pub frost: bool,
    pub wind: bool,
    pub waves: bool,
}

impl Default for Switches {
    fn default() -> Switches {
        Switches { uplift: true, weathering: true, creep: true, failure: true, incision: true, transport: true, frost: true, wind: true, waves: true }
    }
}

#[derive(Clone, Debug)]
pub struct Params {
    pub on: Switches,
    pub slope: SlopeParams,
    /// The area exponent of stream power.
    pub m: f64,
    /// Cover depth that protects the bed, m.
    pub h_star: f64,
    /// Re-route when the surface moved more than this since the last routing, m.
    pub route_tol_m: f64,
    /// The discharge cut of the climate mode.
    pub flow_edges: Vec<f64>,
    pub runoff: denude::Settings,
    /// The sand's laws (`aeolian.rs`) and the Weibull shape of the winds (judgment: 2).
    pub aeolian: AeolianParams,
    pub wind_shape: f64,
    /// A factor on the channel head's catchment area (1: the world's `A_cr = 1790 S^-1.84`).
    pub channel_scale: f64,
    /// How a node shares its flow among its lower neighbours (`route::Scheme`): D-infinity (Tarboton 1997) by default.
    pub routing: route::Scheme,
    /// Cover that is less than this share sand (by mass) is a soil, held by its fines and its moisture, and is not blown: its threshold is
    /// `wind_bound_mult` times the sand's. judgment: 0.8 and 10 (a lifeless world's soils are not vegetated, but the realm's 0.2-1.9 m/yr of
    /// runoff keeps them damp: the sand fraction of a regolith is not loose dry sand, and a first pass that blew it moved 1.3 m of regolith
    /// off a 2 km hillside and heaped it 14 m deep on a lee slope).
    pub wind_free_sand_share: f64,
    pub wind_bound_mult: f64,
    /// The breaking waves lift the fines off the shore and carry them seaward (`coast::winnow`, EROSION v4). Off by default: it moves the
    /// coast tiles' shores (`docs/WORLD-EROSION.md` 13).
    pub coast_winnow: bool,
    /// The coast's berm and foreshore by the measured laws (`coast::berm_and_foreshore`: Takeda & Sunamura 1982, Sunamura 1984) in place of
    /// `voxel.rs`'s judged 2 m and 0.1 (EROSION v4). Off by default: it moves the coast tiles' shores.
    pub coast_measured_beach: bool,
    /// The longest round of a step, years: a step runs its rate laws, the failure and the rivers' carry in `ceil(dt / round_yr)` equal
    /// rounds, at most `ROUNDS_MAX` (`Erosion::step`).
    pub round_yr: f64,
    /// THE SURFACE ACTIVE LAYER (EROSION v5, opt-in; 0 off): the cover's top `active_layer_m` metres are a layer of their own (`Patch::act`),
    /// exchanged with the cover under it as the surface lowers or builds (Hirano 1971, Parker 1991: `Patch::exchange`), and the laws that see
    /// grain size read it: the rivers' and the surf's and the wind's pick-up take from the top (`Patch::take_top`), the winnowing lifts the
    /// layer's fines, the wind's flux is its sand's share, slides and slips take the top first, and the soil is made under it. Off by default
    /// until measured (`docs/WORLD-EROSION.md` 14). `ACTIVE_LAYER_M` is the value measured with.
    pub active_layer_m: f64,
    /// DISCRETE SLIDES (EROSION v5, opt-in; None off): the ground fails in Culmann wedges (`slope::slides_into`) in place of the threshold
    /// trimming of `slope::relax_into` (whose failed volume depends on the slope's bearing to the grid: `docs/WORLD-EROSION.md` 13).
    pub slides: Option<SlideParams>,
}

/// The active layer's thickness the opt-in was measured with, m: two diameters of the coarsest class (Parker's active layer, `n_a D90` with
/// `n_a` 2, the gravel class's 11.3 mm as D90: `source notes: active-layer-v5.md`). judgment: one layer for every process.
pub const ACTIVE_LAYER_M: f64 = 2.0 * D_CLASS_M[GRAVEL];

impl Params {
    /// The world's laws and constants for a lifeless world at gravity `g`.
    pub fn world(gravity: f64) -> Params {
        Params {
            on: Switches::default(),
            slope: SlopeParams {
                d_m2_yr: crate::world::fine::D_LIFELESS,
                gravity,
                // the mechanics lane's angles of repose of what the cover is: gravel is rubble, sand is sand, fines are soil (regolith)
                tan_phi: [
                    crate::world::mechanics::REPOSE_RUBBLE_DEG.to_radians().tan(),
                    crate::world::mechanics::REPOSE_SAND_DEG.to_radians().tan(),
                    crate::world::mechanics::REPOSE_SOIL_DEG.to_radians().tan(),
                ],
                cohesion_pa: [0.0; NC],
                debris: slope::DEBRIS_PROD,
                // Lucas, Mangeney & Ampuero 2014: Heim's ratio H/L = 1.2 V^-0.089 (V m3), the lab friction mu_0 0.84 its cap
                reach_k: 1.2,
                reach_exp: -0.089,
                reach_cap: 0.84,
                // Benda & Cundy 1990: debris flows stop on channels under 3.5 deg; channels over 10 deg are scoured (judgment: a
                // straight ramp of deposition between them)
                dep_hi: 0.176_327, // tan 10 deg
                dep_lo: 0.061_163, // tan 3.5 deg
                // the failure is a state relaxation run to its end (`slope::relax_into`): the cap is on the depth of the chain of
                // re-judgements, a bound on cost past any slope's length (judgment: 100,000; the 40 passes of the first pass left a slope that
                // needed more to the next step, the step-dependent part of the failure)
                max_passes: 100_000,
            },
            m: 0.4,
            h_star: 0.1,
            route_tol_m: 0.05,
            flow_edges: vec![0.0, 0.5, 0.8, 0.95, 0.99, 0.999, 1.0],
            // the fine ground's K is at the river law's reference runoff (`fine.rs`): the runoff exponent 0 keeps the rivers at it; set
            // `RUNOFF_EXP_FERRIER_KAUAI` (0.59, the relief law's default) to scale K with the climate
            runoff: denude::Settings { runoff_exponent: 0.0, ..denude::Settings::default() },
            aeolian: AeolianParams::earthlike(gravity, 1.2),
            wind_shape: 2.0,
            channel_scale: 1.0,
            routing: route::Scheme::DInf,
            wind_free_sand_share: 0.8,
            wind_bound_mult: 10.0,
            coast_winnow: false,
            coast_measured_beach: false,
            round_yr: ROUND_YR,
            active_layer_m: 0.0,
            slides: None,
        }
    }
}

/// The mode of the step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode {
    /// Long-term forcing: the mean runoff and its discharge distribution.
    Climate,
    /// One storm: the runoff is the mean times `rain_mult` all of the step.
    Event { rain_mult: f64, wind_u10: Option<f64> },
}

/// Seconds each process of the last step took (the cost table of the doc).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StepTimes {
    pub uplift: f64,
    pub weather: f64,
    pub frost: f64,
    pub creep: f64,
    pub failure: f64,
    pub rivers: f64,
    pub wind: f64,
    pub waves: f64,
    /// Of `rivers`: the routing, and the carrying (the sweeps).
    pub route: f64,
    pub carry: f64,
}

impl StepTimes {
    pub fn total(&self) -> f64 {
        self.uplift + self.weather + self.frost + self.creep + self.failure + self.rivers + self.wind + self.waves
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StepStats {
    pub times: StepTimes,
    pub fluvial: FluvialStats,
    pub fail: FailStats,
    pub wind: AeolianStats,
    pub coast: CoastStats,
    pub frost_kg: f64,
    pub weathered_kg: f64,
    pub rerouted: bool,
    /// The failure that ran after the rivers carried (what their carrying left past a threshold): the last relaxation of the last round
    /// (`fail_last`) and the relaxations whose debris the rivers lay, summed over the rounds (`fail_second`, mass and most passes); and the
    /// debris the failures handed to the rivers, kg.
    pub fail_last: FailStats,
    pub fail_second: FailStats,
    pub debris_to_rivers_kg: f64,
    /// The rounds the step ran (`Params::round_yr`).
    pub joint_rounds: usize,
    /// The bedrock each law took (m3 of rock over the patch; the uplift's is the rock it added) and the cover creep moved (m3): the rate
    /// audit (`docs/WORLD-EROSION.md` 12).
    pub rock: LawRock,
}

/// The step's bedrock by law, m3 of rock (`StepStats::rock`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LawRock {
    pub uplift: f64,
    pub incision: f64,
    pub soil: f64,
    pub dissolution: f64,
    pub frost: f64,
    pub failure: f64,
    pub waves: f64,
    /// Cover moved across faces by creep, m3.
    pub creep_cover: f64,
}

pub struct Erosion {
    pub patch: Patch,
    pub climate: Climate,
    pub params: Params,
    pub mode: Mode,
    /// Years run.
    pub years: f64,
    pub routing: Option<Routing>,
    route_z: Vec<f64>,
    pub last: StepStats,
    /// A hook that sets the forcing each step (the liquid and atmos lanes).
    pub hook: Option<Box<dyn super::ground::Forcing>>,
    /// The carbonate equilibria met so far (`solute::CeqCache`: the memo is the cost, so it lives as long as the engine).
    ceq: solute::CeqCache,
    /// The slides made since the caller last emptied it (`Params::slides`, EROSION v5).
    pub slide_log: Vec<SlideRec>,
    /// The slides' memo of the toes that stood (a cost memo: `slope::SlideMemo`).
    pub slide_memo: slope::SlideMemo,
}

/// The failure as the parameters have it: the threshold relaxation (`slope::relax_into`), or the slides (`slope::slides_into`).
#[allow(clippy::too_many_arguments)]
fn fail_into(p: &mut Patch, sp: &SlopeParams, slides: Option<&SlideParams>, ru: &dyn Fn(usize) -> f64, chan: Option<&[bool]>, out: &mut slope::Debris, log: &mut Vec<SlideRec>, memo: &mut slope::SlideMemo) -> FailStats {
    match slides {
        Some(sl) => slope::slides_memo(p, sp, sl, ru, chan, out, log, Some(memo)),
        None => slope::relax_into(p, sp, ru, chan, out),
    }
}

impl Erosion {
    pub fn new(mut patch: Patch, climate: Climate, params: Params) -> Erosion {
        patch.refresh();
        patch.start_books();
        let n = patch.len();
        Erosion { patch, climate, params, mode: Mode::Climate, years: 0.0, routing: None, route_z: vec![f64::NAN; n], last: StepStats::default(), hook: None, ceq: solute::CeqCache::default(), slide_log: Vec::new(), slide_memo: slope::SlideMemo::default() }
    }

    fn rain_mult(&self) -> f64 {
        match self.mode {
            Mode::Climate => 1.0,
            Mode::Event { rain_mult, .. } => rain_mult,
        }
    }

    /// The routing for the surface now: made again if the ground moved enough.
    fn ensure_routing(&mut self) -> bool {
        let moved = self.routing.is_none() || {
            let z = self.patch.surfaces();
            let mut worst = 0.0f64;
            for k in 0..z.len() {
                let d = (z[k] - self.route_z[k]).abs();
                if d.is_nan() {
                    worst = f64::INFINITY;
                    break;
                }
                worst = worst.max(d);
            }
            worst > self.params.route_tol_m
        };
        if moved {
            let mult = self.rain_mult();
            let runoff: Vec<f64> = self.climate.runoff_m_s.iter().map(|r| r * mult).collect();
            let mut rt = route::route_with(&self.patch, &runoff, self.params.channel_scale, self.params.routing);
            if let Some(q) = &self.climate.q_override {
                rt.q.copy_from_slice(q);
            }
            self.routing = Some(rt);
            self.route_z.copy_from_slice(self.patch.surfaces());
        }
        moved
    }

    /// Advance `dt_yr` years (any step: the rivers are implicit, the soil's production is integrated in closed form, creep is substepped).
    pub fn step(&mut self, dt_yr: f64) -> StepStats {
        if let Some(h) = self.hook.as_mut() {
            h.update(&self.patch, self.years, &mut self.climate);
        }
        let g = self.climate.gravity;
        let mut st = StepStats::default();
        let on = self.params.on;
        if self.params.active_layer_m > 0.0 && !self.patch.act_on() {
            self.patch.start_active(self.params.active_layer_m);
        }
        let slides = self.params.slides;
        let mut clk = std::time::Instant::now();
        let lap = |c: &mut std::time::Instant| -> f64 {
            let d = c.elapsed().as_secs_f64();
            *c = std::time::Instant::now();
            d
        };
        // THE STEP IN ROUNDS (2026-12-02, EROSION v2). A step is `ceil(dt / round_yr)` equal rounds (`Params::round_yr`, at most
        // `ROUNDS_MAX`), and a round is a whole step of the laws for its share of the time: the uplift; the flow routed again over the ground
        // as it stands (when any node has moved past `route_tol_m`); the rivers' cut of the bedrock under the cover the last round left, the
        // soil's production and the dissolution, frost and creep; the failure, a STATE (`slope::relax_into`: the slopes those left past their
        // threshold go to it at once, and the debris that runs into a channel is handed to the river); the rivers' carry of the bedrock's
        // sediment and that debris with what they pick up (`fluvial::carry_with`); what that picking-up left past a threshold fails, its
        // debris is carried by a sweep that only lays down, and a last relaxation lays what is left; then the wind and the waves. So the
        // ground stands under its failure rule after every round's rivers, and a step of any length is the same as steps of `round_yr`:
        // bit for bit when the step is a whole number of rounds. Why the rounds and why the routing in them (`docs/WORLD-EROSION.md` 11): each rate law
        // is right for any step alone (the cut implicit, the soil's production in closed form, creep substepped, the carry implicit), but the
        // rivers run on the flow pattern they were routed on, and over a long step the ground they built and cut moved under it. On a 200-node
        // window of the limestone tile (8, 14), 100 kyr from the v9 tile lowered the ground 0.41 m at one 100 kyr step and 3.17 m at 500 yr
        // steps; in rounds re-routed, 3.43 m at any step (with 64 rounds a step but one routing, and an earlier form of the sweep, it was
        // 0.61 m) (Hergarten 2020, ESurf 8:841, §5: the implicit scheme "acts on a deprecated flow pattern over almost the entire time step";
        // `source notes: erosion-step.md` 6).
        let rivers = on.incision || on.transport;
        let ru = self.climate.pore_ratio.clone();
        let mut sp = self.params.slope.clone();
        sp.gravity = g;
        let mut fp: Option<FluvialParams> = None;
        if rivers {
            let mean_runoff_yr = self.climate.mean_runoff_m_yr();
            let k_pdf = fluvial::shape_of_runoff(mean_runoff_yr);
            let (bins, bed_fac) = match self.mode {
                Mode::Climate => (FlowBins::climate(k_pdf, &self.params.flow_edges), 1.0),
                Mode::Event { rain_mult, .. } => (FlowBins::single(1.0), fluvial::event_bedrock_factor(rain_mult, k_pdf, self.params.m)),
            };
            fp = Some(FluvialParams { gravity: g, m: self.params.m, h_star: self.params.h_star, transport: on.transport, incise: on.incision, bedrock_factor: bed_fac, bins });
        }
        st.times.rivers += lap(&mut clk);
        let n_rounds = if self.params.round_yr > 0.0 { ((dt_yr / self.params.round_yr).ceil() as usize).clamp(1, ROUNDS_MAX) } else { 1 };
        let dt_r = dt_yr / n_rounds as f64;
        let nn = self.patch.len();
        for _round in 0..n_rounds {
            let mut au = self.patch.audit;
            // uplift, the round's share
            if on.uplift {
                for k in 0..self.patch.len() {
                    let u = self.climate.uplift_m_yr[k];
                    if u != 0.0 && !self.patch.fixed[k] {
                        let r = self.patch.rock[k] as usize;
                        if r >= self.patch.rocks.len() {
                            continue;
                        }
                        let units = self.patch.units_of_lowering(k, -u * dt_r);
                        self.patch.cut_bedrock(k, units);
                        self.patch.books.uplifted[r] -= units;
                    }
                }
            }
            st.times.uplift += lap(&mut clk);
            st.rock.uplift -= self.patch.audit.cut_m3 - au.cut_m3;
            au = self.patch.audit;
            // the flow follows the ground as it is: routed again when any node has moved more than `route_tol_m` since the last routing
            if fp.is_some() && self.ensure_routing() {
                st.rerouted = true;
            }
            let rt_s = lap(&mut clk);
            st.times.route += rt_s;
            st.times.rivers += rt_s;
            let mut shed: Option<fluvial::Shed> = None;
            if let Some(fp) = fp.as_ref() {
                let rt = self.routing.as_ref().unwrap();
                let (rs, set) = (&self.climate.runoff_m_s, &self.params.runoff);
                let k_fac = |k: usize| denude::runoff_factor(set, rs[k] * YEAR_S);
                self.patch.refresh();
                shed = Some(fluvial::cut(&mut self.patch, rt, fp, dt_r, &k_fac, &mut st.fluvial));
            }
            st.times.rivers += lap(&mut clk);
            st.rock.incision += self.patch.audit.cut_m3 - au.cut_m3;
            au = self.patch.audit;
            // weathering and dissolution
            if on.weathering {
                let cl = &self.climate;
                let ceq = &self.ceq;
                let dissolve = |k: usize, info: &RockInfo| -> f64 {
                    let r_yr = cl.runoff_m_s[k] * YEAR_S * 1.0;
                    match info.solute {
                        Solute::Carbonate => ceq.karst_lowering_m_yr(r_yr, cl.temp_k[k], cl.co2_atm, cl.karst_s),
                        Solute::Evaporite { c_sat_kg_m3 } => solute::evaporite_lowering_m_yr(r_yr, cl.karst_s, c_sat_kg_m3, info.density),
                        Solute::None => 0.0,
                    }
                };
                let rt = self.routing.as_ref();
                let skip = |k: usize| rt.is_some_and(|r| r.chan[k]);
                st.weathered_kg += slope::weather(&mut self.patch, dt_r, &skip, &dissolve);
            }
            st.times.weather += lap(&mut clk);
            let sol = self.patch.audit.soluble_m3 - au.soluble_m3;
            st.rock.dissolution += sol;
            st.rock.soil += self.patch.audit.cut_m3 - au.cut_m3 - sol;
            au = self.patch.audit;
            if on.frost {
                let cl = &self.climate;
                st.frost_kg += frost::shatter(&mut self.patch, dt_r, &|k| (cl.temp_k[k], cl.swing_k[k]), &|k| cl.runoff_m_s[k] * YEAR_S);
            }
            self.patch.refresh();
            self.patch.exchange_all();
            st.times.frost += lap(&mut clk);
            st.rock.frost += self.patch.audit.cut_m3 - au.cut_m3;
            au = self.patch.audit;
            if on.creep {
                slope::creep(&mut self.patch, self.params.slope.d_m2_yr, dt_r);
                self.patch.exchange_all();
            }
            st.times.creep += lap(&mut clk);
            st.rock.creep_cover += self.patch.audit.creep_m3 - au.creep_m3;
            au = self.patch.audit;
            if let Some(fp) = fp.as_ref() {
                let rt = self.routing.as_ref().unwrap();
                let chan: Option<&[bool]> = if on.transport { Some(&rt.chan) } else { None };
                let mut debris = slope::Debris::new(nn);
                if on.failure {
                    let fs = fail_into(&mut self.patch, &sp, slides.as_ref(), &|k| ru[k], chan, &mut debris, &mut self.slide_log, &mut self.slide_memo);
                    st.fail.moved_kg += fs.moved_kg;
                    st.fail.cover_slides += fs.cover_slides;
                    st.fail.rock_falls += fs.rock_falls;
                    st.fail.pops += fs.pops;
                    st.fail.passes = st.fail.passes.max(fs.passes);
                    st.fail.longest_m = st.fail.longest_m.max(fs.longest_m);
                }
                st.times.failure += lap(&mut clk);
                fluvial::carry_with(&mut self.patch, rt, fp, dt_r, shed.as_ref(), Some(&debris), true, &mut st.fluvial);
                st.debris_to_rivers_kg += debris.total_units() as f64 * UNIT_KG;
                let c_s = lap(&mut clk);
                st.times.carry += c_s;
                st.times.rivers += c_s;
                if on.failure {
                    // what the carry's picking-up left past a threshold: its debris carried by a sweep that only lays down (at the round's
                    // capacity), then the rest laid
                    let mut d2 = slope::Debris::new(nn);
                    let f2 = fail_into(&mut self.patch, &sp, slides.as_ref(), &|k| ru[k], chan, &mut d2, &mut self.slide_log, &mut self.slide_memo);
                    st.fail_second.moved_kg += f2.moved_kg;
                    st.fail_second.passes = st.fail_second.passes.max(f2.passes);
                    st.times.failure += lap(&mut clk);
                    // (a sweep that only lays down, given nothing, changes nothing: skipped)
                    if !d2.is_empty() {
                        fluvial::carry_with(&mut self.patch, rt, fp, dt_r, None, Some(&d2), false, &mut st.fluvial);
                    }
                    st.debris_to_rivers_kg += d2.total_units() as f64 * UNIT_KG;
                    let c_s = lap(&mut clk);
                    st.times.carry += c_s;
                    st.times.rivers += c_s;
                    st.fail_last = fail_into(&mut self.patch, &sp, slides.as_ref(), &|k| ru[k], None, &mut slope::Debris::default(), &mut self.slide_log, &mut self.slide_memo);
                    st.times.failure += lap(&mut clk);
                }
            } else if on.failure {
                let fs = fail_into(&mut self.patch, &sp, slides.as_ref(), &|k| ru[k], None, &mut slope::Debris::default(), &mut self.slide_log, &mut self.slide_memo);
                st.fail.moved_kg += fs.moved_kg;
                st.fail.cover_slides += fs.cover_slides;
                st.fail.rock_falls += fs.rock_falls;
                st.fail.pops += fs.pops;
                st.fail.passes = st.fail.passes.max(fs.passes);
                st.fail.longest_m = st.fail.longest_m.max(fs.longest_m);
                st.times.failure += lap(&mut clk);
            }
            self.patch.exchange_all();
            st.rock.failure += self.patch.audit.cut_m3 - au.cut_m3;
            au = self.patch.audit;
            // wind: the climate's winds, or an event's
            if on.wind {
                let mean_u = self.climate.u10.iter().sum::<f64>() / self.climate.u10.len().max(1) as f64;
                let winds = match self.mode {
                    Mode::Climate if mean_u > 0.0 => Some(WindBins::weibull(mean_u, self.params.wind_shape)),
                    Mode::Event { wind_u10: Some(u), .. } => Some(WindBins::single(u)),
                    _ => None,
                };
                if let Some(w) = winds {
                    let mut ap = self.params.aeolian.clone();
                    ap.gravity = g;
                    ap.rho_a = self.climate.air_density;
                    let cl = &self.climate;
                    let (free, bound) = (self.params.wind_free_sand_share, self.params.wind_bound_mult);
                    // a snapshot of the sand shares (the cover changes under the wind as it blows)
                    let active = self.patch.act_on();
                    let mult: Vec<f64> = (0..self.patch.len())
                        .map(|k| {
                            if active {
                                // with an active layer the wind sees it: its sand's share scales the flux (`aeolian::transport_impl`), in place of
                                // the 0.8 / 10x judgment on the whole column
                                return cl.thr_mult[k];
                            }
                            let tot = self.patch.cover_units(k);
                            if tot == 0 {
                                return cl.thr_mult[k];
                            }
                            let share = self.patch.class_units(k, SAND) as f64 / tot as f64;
                            cl.thr_mult[k] * if share >= free { 1.0 } else { bound }
                        })
                        .collect();
                    let ws = aeolian::step(&mut self.patch, &ap, &w, cl.wind_dir, dt_r, &|k| mult[k]);
                    st.wind.picked_kg += ws.picked_kg;
                    st.wind.dropped_kg += ws.dropped_kg;
                    st.wind.exported_kg += ws.exported_kg;
                    st.wind.slipped_kg += ws.slipped_kg;
                    st.wind.dust_kg += ws.dust_kg;
                }
            }
            self.patch.exchange_all();
            st.times.wind += lap(&mut clk);
            if on.waves {
                if let Some(w) = self.climate.waves {
                    let cp = CoastParams { gravity: g, waves: w, rho_w: fluvial::RHO_W, rho_s: fluvial::RHO_S, max_sub: 1_000_000 };
                    let cs = coast::step_with(&mut self.patch, &cp, dt_r, self.params.coast_measured_beach);
                    if self.params.coast_winnow {
                        let (lifted, gone) = coast::winnow(&mut self.patch, &cp);
                        st.coast.winnowed_kg += lifted;
                        st.coast.winnow_exported_kg += gone;
                    }
                    st.coast.moved_kg += cs.moved_kg;
                    st.coast.cliff_kg += cs.cliff_kg;
                    st.coast.exported_kg += cs.exported_kg;
                    st.coast.substeps += cs.substeps;
                    self.patch.exchange_all();
                }
            }
            st.times.waves += lap(&mut clk);
            st.rock.waves += self.patch.audit.cut_m3 - au.cut_m3;
        }
        st.joint_rounds = n_rounds;
        self.years += dt_yr;
        self.last = st;
        st
    }

    /// Fast-forward `years` in steps of at most `dt_yr` (the climate mode).
    pub fn run_years(&mut self, years: f64, dt_yr: f64) {
        self.mode = Mode::Climate;
        let n = (years / dt_yr).ceil().max(1.0) as usize;
        let dt = years / n as f64;
        for _ in 0..n {
            self.step(dt);
        }
    }

    /// Run an event: `seconds` of a storm of `rain_mult` times the mean runoff, in steps of `dt_s`.
    pub fn run_event(&mut self, seconds: f64, rain_mult: f64, dt_s: f64) {
        self.run_event_with(seconds, rain_mult, None, dt_s)
    }

    /// An event with a wind too (`wind_u10` m/s at 10 m, blowing toward `climate.wind_dir`), or none.
    pub fn run_event_with(&mut self, seconds: f64, rain_mult: f64, wind_u10: Option<f64>, dt_s: f64) {
        self.mode = Mode::Event { rain_mult, wind_u10 };
        let n = (seconds / dt_s).ceil().max(1.0) as usize;
        let dt = seconds / n as f64 / YEAR_S;
        for _ in 0..n {
            self.step(dt);
        }
        self.mode = Mode::Climate;
    }
}
