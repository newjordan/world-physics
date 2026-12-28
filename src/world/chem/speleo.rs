//! Speleothems from the water that seeps down: stalactites, stalagmites and columns, their calcite or aragonite, the
//! gypsum and opal of evaporating films, and the traces each carries (Mg, Sr, Ba), grown from the drip water the rock above
//! the cave made. Every mole the cave lays comes from the rock above it, and goes into a speleothem, up as CO2 or vapour into the
//! cave's air, or leaves with the drip water: the book is exact (`Outcome::book_ok`, `Book::same`).
//!
//! Sources, all read (`source notes: speleothem-chemistry.md` has each quotation with its place; `speleothems.md` and
//! `karst-palmer-dreybrodt.md` the kinetics):
//!  * stalagmites: Dreybrodt & Romanov 2008 (R = alpha (c - ceq), alpha(T), 1.168e9 cm/yr per mol cm^-2 s^-1, R_eq =
//!    sqrt(V_drop / (pi alpha tau))) and Fohlmeister et al. 2020 (the film's exponential approach, 1e-2 cm film), through
//!    `karst.rs`'s `film_growth_cm_yr`, `equilibrium_radius_cm` and `alpha_precip_cm_s`.
//!  * stalactites: Short, Baygents & Goldstein 2005 (abstract, and the law as Chan & Goldenfeld 2007 quote it): "the local
//!    growth rate is proportional to the local thickness of the fluid layer, itself determined by Stokes flow over the surface",
//!    v_n = G h, and the ideal shape rho ~ zeta^(3/4) (arXiv 2412.18999 Sec. 5.2.1). The straw's tip grows at Dreybrodt &
//!    Romanov's rate on the ring the drop hangs from.
//!  * drip water: the column's own weathering (`weather::weather_column_with`, Palandri & Kharaka rates, the DEEP model: closed
//!    to CO2 below the soil, the calcite, opal and clay sinks), so the water carries what the layers above gave it.
//!  * prior calcite precipitation (PCP): Fairchild et al. 2000 as Wong et al. 2011 and Wassenburg et al. 2020 (Eq. 7-9) use it:
//!    calcite laid before the drip reaches the stalactite takes Ca and the traces by their D's and leaves the water richer in Mg/Ca
//!    and Sr/Ca.
//!  * traces in calcite: D_Mg = 0.013 e^(0.035 T) and D_Sr = 5.0 (Mg/Ca)_calcite + 0.082 (Wassenburg et al. 2020, ten caves,
//!    Eq. 6 and the conclusions); D_Ba = 0.11 e^(0.0011 T) (Day & Henderson 2013 Table 2, measured at 25 and 35 C); in aragonite
//!    D_Mg 9.7e-5, D_Sr 1.38, D_Ba 0.91 (Wassenburg, Scholz & Cheng 2016, abstract). The Rayleigh law is Day & Henderson 2013
//!    Eq. 3-4.
//!  * calcite or aragonite: aragonite where the water's Mg/Ca is above 0.4 (Filipov 1990, as Martin-Garcia et al. 2019 quote it)
//!    and only aragonite above 1.1 (Fairchild, Frisia & Borsato 2002, abstract: "aragonite ray crystals form at the tops of
//!    stalagmites at very low discharge ..., and when fluid Mg/Ca ratio is > 1.1").
//!  * gypsum and opal in evaporating films, and the lava tubes: Mulder et al. 2023 (Scientific Reports, HI-SEAS lava tubes):
//!    "seepage waters percolate through the volcanic rock ... dissolving minerals", gypsum crusts "associated with evaporation of
//!    seepage waters", coralloids of "alternating layers of opal-A and calcite", sodium sulphate powder. Gypsum's log K is
//!    pitzer.dat's (`brine.rs`), amorphous silica's LLNL SiO2(am) (`weather.rs`).
//!
//! What is laid, as phases the table has (`phase.rs`): calcite, aragonite, magnesite (the MgCO3 end member of a Mg-calcite: the
//! calcite's Mg is booked as magnesite moles), gypsum, opal. Sr and Ba are NOT elements of the world (`matter::El`), so the rock's
//! Sr and Ba are a ratio to its Ca (`Cave::host_sr_ca`, `host_ba_ca`) and their moles a tracer ledger kept exact in i128 inside
//! `Outcome` (`tracer_ok`). Mn: no phase of the table holds it, so the water carries none. Fe: the weathering oxidises it to goethite
//! in the layers; whatever reaches the cave stays in the drip.
//!
//! The model, in the order the water meets things.
//!  1. THE DRIP WATER (`Drip`). Rain at the climate's temperature meets the soil air's CO2 and runs down the column (the layers
//!     above), which is weathered for `years`. The water that leaves is the drip: its elements are `Export::out`, exact. Its
//!     carbon and alkalinity fix its pH and the CO2 pressure it carries (found through `weather::speciate`). The water is closed to the
//!     soil's CO2 below the soil zone (`Cave::soil_zone_m`, `weather::SOIL_ZONE_M`) by default; `None` keeps it open all the way, which is
//!     what `island.rs`'s own drip assumes (seed 22's cave lays nothing closed and 4.7 Mmol of calcite open: the benchmark in the tests).
//!     THE PLUG-IN of the ground-water module: `Cave::recharge_m_yr` (water per year through the column) and `Cave::area_m2`.
//!  2. DEGASSING. In the cave's air the water loses CO2 at once (Fohlmeister et al. 2020: it "takes only a few seconds") to the
//!     cave air's pressure at the same alkalinity. The Ca it then holds over the calcite's saturation (Davies activities, no ion
//!     pairs, as `karst.rs`) is the EXCESS E. An undersaturated drip (E <= 0) lays nothing: the lifeless world's soil, as lean in
//!     CO2 as the air, is that case, and it is reported, not hidden.
//!  3. PCP: a share 1 - e^(-t alpha / delta) of the excess is laid in the voids above the cave (`Cave::pcp_s` seconds in them; delta
//!     the film, Fohlmeister's 1e-2 cm).
//!  4. THE STALACTITE (per drip site, `Cave::sites`): the straw lengthens at W = gamma alpha E_tip (Dreybrodt & Romanov Eq. 5 on the
//!     ring); the film running down its outside deposits at v_n = G h(rho), h the Stokes (Nusselt) film of the site's flux on a
//!     cylinder of radius rho, so rho^(4/3) grows linearly in time and the profile is rho ~ zeta^(3/4): the shape Short et al. find
//!     comes out of the law, it is not put in. The film's Ca loss is the mass balance along the shape.
//!  5. THE STALAGMITE: what is left of the excess falls on the floor and lays calcite by `karst::film_growth_cm_yr` over a footprint
//!     pi R_eq^2 (Dreybrodt & Romanov Eq. 5-7).
//!  6. A stalactite and the stalagmite under it meet when their lengths fill the room; that pair is a COLUMN and its tip and apex
//!     stop (the film goes on thickening its stalactite half; the thickening of the stalagmite half is not modelled).
//!  7. EVAPORATION (`Cave::evap_frac`, a dry cave or a lava tube): that share of what is left evaporates from the walls; calcite,
//!     opal and gypsum are laid to their saturation, in that order, as a CRUST.
//!  Each carbonate mole laid sends one mole of CO2 to the cave air (Ca++ + 2 HCO3- = CaCO3 + CO2 + H2O).
//!
//! Judgments sit at their fields. Not modelled, and why: Mg's poisoning of calcite growth (no rate law read); ion pairs
//! (CaHCO3+, CaSO4(aq)); the rate constants of aragonite, gypsum and opal growth (calcite's alpha is used for aragonite, gypsum and
//! opal are laid to saturation only); flowstone, draperies, helictites, coralloids' shapes (no growth law read); the Short prefactor
//! G (not in any text read: fixed to Dreybrodt's alpha at the film thickness, below); thenardite and mirabilite (no phase in
//! `phase.rs`: the sodium and sulphate stay in the drip); sulphide oxidation and Mn (`rate.rs` leaves the sulphides out); D for
//! Fe, Mn and Mg's growth-rate effects; the column's thickening after the join; the variation of the drip with the season; the
//! rivulet (a stalactite's film wets its whole circumference here, Short et al.'s axisymmetric assumption, so the thickening is an upper
//! bound); gypsum in the host (`weather.rs` dissolves it with no saturation brake and its calcite sink then strips the Ca: noted in
//! `Outcome::notes`); the glass of a lava slab (`weather.rs`'s glass law has no saturation limit either: the seed-22 tube with its glass
//! runs to a sodic water, pH 9.8).
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::karst::{self, Fluid};
use super::layer::{Book, Glass, Layer, LayerError, Origin};
use super::phase::{formula, Phase};
use super::reaction::ReactionError;
use super::weather::{
    self, dh_a, feed, log_gamma_davies, log_ksp_aragonite, log_ksp_calcite, speciate, weather_column_with, ColumnModel, Setting, WeatherError, M_H2O, YEAR_S,
};
use crate::world::matter::{El, N_EL};
use libm::{exp, expm1, log, log10, pow, sqrt};

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

/// D_Mg of cave calcite, D = A e^(B T), T in C: Wassenburg et al. 2020 Eq. 6 ("DMg = 0.013 * e^(0.035 T)", ten caves).
pub const D_MG_A: f64 = 0.013;
pub const D_MG_B: f64 = 0.035;
/// The cave-analogue experiments' D_Mg, Day & Henderson 2013 Table 2: 0.0099 e^(0.020 T) (printed against the cave data, not used).
pub const D_MG_LAB: (f64, f64) = (0.0099, 0.020);
/// D_Sr of cave calcite: 5.0 (Mg/Ca)_calcite + 0.082 (Wassenburg et al. 2020, conclusions; the calcite's Mg/Ca in mol/mol).
pub const D_SR_SLOPE: f64 = 5.0;
pub const D_SR_ICPT: f64 = 0.082;
/// The experiments' D_Sr, Day & Henderson 2013 Table 2: 0.13 e^(-0.0011 T) (printed, not used).
pub const D_SR_LAB: (f64, f64) = (0.13, -0.0011);
/// D_Ba of calcite: 0.11 e^(0.0011 T) (Day & Henderson 2013 Table 2; measured at 25 and 35 C only, so below 25 C it is an
/// extrapolation, listed in `Outcome::notes`).
pub const D_BA_A: f64 = 0.11;
pub const D_BA_B: f64 = 0.0011;
/// D in aragonite (Wassenburg, Scholz & Cheng 2016, abstract): Mg 9.7e-5, Sr 1.38, Ba 0.91.
pub const D_MG_ARAG: f64 = 9.7e-5;
pub const D_SR_ARAG: f64 = 1.38;
pub const D_BA_ARAG: f64 = 0.91;
/// Mg/Ca of the water above which aragonite starts to be laid: "aragonite forms when Mg/Ca in the parent waters is higher than
/// 0.4" (Filipov 1990, as Martin-Garcia et al. 2019 quote it).
pub const ARAG_ONSET_MG_CA: f64 = 0.4;
/// Mg/Ca above which only aragonite is laid: "when fluid Mg/Ca ratio is > 1.1" (Fairchild, Frisia & Borsato 2002, abstract).
pub const ARAG_ONLY_MG_CA: f64 = 1.1;

/// Kinematic viscosity of the water, cm2/s: `Fluid::TABLE_3_1` (Dreybrodt, Gabrovsek & Romanov 2005 Table 3.1: eta 1.2e-2
/// g cm^-1 s^-1, rho 1 g cm^-3), the viscosity `karst.rs` already runs its conduits with.
pub const NU_CM2_S: f64 = Fluid::TABLE_3_1.eta / Fluid::TABLE_3_1.rho;

/// The unit of the Sr and Ba tracer ledgers, mol: a micromole (they are not book elements, and the Sr of a speleothem is a part in ten
/// thousand of its calcite, which whole moles would round away in a small cave).
pub const TRACER_UNIT: f64 = 1.0e-6;

/// log10 K of gypsum, CaSO4.2H2O = Ca++ + SO4-- + 2 H2O, pitzer.dat's `-analytic 82.381 0 -3804.5 -29.9952` (`brine.rs`,
/// line 330 of that file's data; -4.59 at 25 C).
const GYPSUM_LOGK: [f64; 4] = [82.381, 0.0, -3804.5, -29.9952];
/// log10 K of amorphous silica, SiO2(am) + 2 H2O = H4SiO4: LLNL's `-analytic` (lines 15547-15553 of llnl.dat, `weather.rs`
/// `LLNL_SIO2_AM`; -2.71 at 25 C).
const SIO2_AM_LOGK: [f64; 6] = [1.2109, 7.0767e-3, 2.3634e3, -3.4449, -4.8591e5, 0.0];

fn pw(x: f64) -> f64 {
    pow(10.0, x)
}

/// `a1 + a2 T + a3/T + a4 log10 T + a5/T^2 + a6 T^2` (PHREEQC's `-analytic`).
fn analytic(t_k: f64, a: &[f64]) -> f64 {
    let g = |i: usize| a.get(i).copied().unwrap_or(0.0);
    g(0) + g(1) * t_k + g(2) / t_k + g(3) * log10(t_k) + g(4) / (t_k * t_k) + g(5) * t_k * t_k
}

// ---------------------------------------------------------------------------
// The laws of partitioning and mineral
// ---------------------------------------------------------------------------

/// D_Mg of calcite at `t_c` C (Wassenburg et al. 2020 Eq. 6).
pub fn d_mg_calcite(t_c: f64) -> f64 {
    D_MG_A * exp(D_MG_B * t_c)
}

/// D_Sr of calcite whose own Mg/Ca is `mg_ca_calcite` (mol/mol): Wassenburg et al. 2020, DSr = 5.0 Mg/Ca + 0.082.
pub fn d_sr_calcite(mg_ca_calcite: f64) -> f64 {
    D_SR_SLOPE * mg_ca_calcite + D_SR_ICPT
}

/// D_Ba of calcite at `t_c` C (Day & Henderson 2013 Table 2).
pub fn d_ba_calcite(t_c: f64) -> f64 {
    D_BA_A * exp(D_BA_B * t_c)
}

/// The slope of ln(Sr/Ca) against ln(Mg/Ca) that prior calcite precipitation leaves in a speleothem: (D_Sr - 1)/(D_Mg - 1)
/// (Sinclair et al. 2012 as Wassenburg et al. 2020 Eq. 2 give it).
pub fn pcp_slope(d_sr: f64, d_mg: f64) -> f64 {
    (d_sr - 1.0) / (d_mg - 1.0)
}

/// The share of the carbonate that is aragonite from the water's Mg/Ca: none below `ARAG_ONSET_MG_CA`, all above
/// `ARAG_ONLY_MG_CA`, linear between.
// judgment: the line between the two sourced marks (no source read gives the mixing between them; Martin-Garcia et al. 2019 add that
// "the Mg/Ca ratio alone is not the major controlling factor", the saturation matters as much, which is not modelled).
pub fn aragonite_share(mg_ca_water: f64) -> f64 {
    ((mg_ca_water - ARAG_ONSET_MG_CA) / (ARAG_ONLY_MG_CA - ARAG_ONSET_MG_CA)).clamp(0.0, 1.0)
}

// ---------------------------------------------------------------------------
// Water
// ---------------------------------------------------------------------------

/// The dissolved content of a water, mol per kg of water. Charged species are the ones the alkalinity balances; Sr and Ba are
/// tracers (not elements of the world), `si` is H4SiO4 (neutral).
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Ions {
    pub ca: f64,
    pub mg: f64,
    pub na: f64,
    pub k: f64,
    pub so4: f64,
    pub cl: f64,
    pub fe: f64,
    pub mn: f64,
    pub si: f64,
    pub sr: f64,
    pub ba: f64,
}

impl Ions {
    /// The alkalinity the cations leave to the carbonate: the charge balance of everything that is not carbonate, eq/kg.
    pub fn alk(&self) -> f64 {
        2.0 * (self.ca + self.mg + self.fe + self.mn + self.sr + self.ba) + self.na + self.k - 2.0 * self.so4 - self.cl
    }

    /// Ionic strength of the non-carbonate ions, mol/kg.
    fn i_ions(&self) -> f64 {
        0.5 * (4.0 * (self.ca + self.mg + self.fe + self.mn + self.sr + self.ba + self.so4) + self.na + self.k + self.cl)
    }

    /// Mg/Ca, Sr/Ca, Ba/Ca (mol/mol); 0 with no Ca.
    pub fn ratios(&self) -> (f64, f64, f64) {
        if self.ca > 0.0 {
            (self.mg / self.ca, self.sr / self.ca, self.ba / self.ca)
        } else {
            (0.0, 0.0, 0.0)
        }
    }
}

/// The carbonate system of a water that carries `ions` and is open to CO2 at `p_atm`, at `t_k`: the speciation with the ionic
/// strength found by repeating the pass (as `karst::omega_open`).
fn carbonates_open(t_k: f64, p_atm: f64, ions: &Ions) -> (weather::Rain, f64) {
    let alk = ions.alk();
    let mut i = ions.i_ions() + alk.max(0.0) * 0.5;
    let mut r = speciate(t_k, p_atm, alk, Some(i));
    for _ in 0..2 {
        i = ions.i_ions() + 0.5 * (r.hco3 + 4.0 * r.co3 + r.h + r.oh);
        r = speciate(t_k, p_atm, alk, Some(i));
    }
    (r, i)
}

/// log10 of the divalent activity coefficient at ionic strength `i`.
fn l_g2(t_k: f64, i: f64) -> f64 {
    log_gamma_davies(2.0, i, dh_a(t_k))
}

/// Saturation of calcite (`arag` false) or aragonite, Omega = gamma_Ca gamma_CO3 m_Ca m_CO3 / Ksp, of `ions` open to CO2 at `p_atm`.
pub fn omega_carbonate(t_k: f64, p_atm: f64, ions: &Ions, arag: bool) -> f64 {
    let (r, i) = carbonates_open(t_k, p_atm, ions);
    let ksp = pw(if arag { log_ksp_aragonite(t_k) } else { log_ksp_calcite(t_k) });
    pw(2.0 * l_g2(t_k, i)) * ions.ca * r.co3 / ksp
}

/// The Ca, mol/kg, at which `ions` (its `ca` ignored) open to CO2 at `p_atm` is saturated with calcite (or aragonite). Omega rises with
/// Ca, so it is a clean bracket (40 halvings of log10 Ca over -9 to 1).
pub fn ca_equilibrium(t_k: f64, p_atm: f64, ions: &Ions, arag: bool) -> f64 {
    let (mut lo, mut hi) = (-9.0f64, 1.0f64);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        let mut w = *ions;
        w.ca = pw(mid);
        if omega_carbonate(t_k, p_atm, &w, arag) < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    pw(0.5 * (lo + hi))
}

/// DIC of the water at `p_atm` and `ions`, mol/kg.
fn dic_open(t_k: f64, p_atm: f64, ions: &Ions) -> f64 {
    let (r, _) = carbonates_open(t_k, p_atm, ions);
    r.co2_aq + r.hco3 + r.co3
}

/// The CO2 pressure (atm) a closed water with DIC `dic` (mol/kg) carries, found by bisection of log10 p over -8 to 1.5 (DIC rises
/// with p at the same alkalinity). A water below the range's end is held at the end.
pub fn p_co2_of_dic(t_k: f64, ions: &Ions, dic: f64) -> f64 {
    let (mut lo, mut hi) = (-8.0f64, 1.5f64);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if dic_open(t_k, pw(mid), ions) < dic {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    pw(0.5 * (lo + hi))
}

/// log10 K of gypsum at `t_k`.
pub fn log_k_gypsum(t_k: f64) -> f64 {
    analytic(t_k, &GYPSUM_LOGK)
}

/// log10 K of amorphous silica at `t_k`.
pub fn log_k_opal(t_k: f64) -> f64 {
    analytic(t_k, &SIO2_AM_LOGK)
}

// ---------------------------------------------------------------------------
// The cave and what comes out
// ---------------------------------------------------------------------------

/// The cave: its air, the water that falls on it, and its judgments. `recharge_m_yr` is the water that goes down through the column
/// over `area_m2` (the catchment of the drip sites): THE PLUG-IN of the ground-water module's recharge (`ground.rs`, when it gives
/// one), now the climate's runoff.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cave {
    /// Temperature of the ground and cave air, K (273 to 373: the weathering's range).
    pub t_k: f64,
    /// The CO2 of the soil air the water left (atm) and of the cave's air. A drip is supersaturated against the cave only where the
    /// soil is richer in CO2 than the air.
    pub p_soil_atm: f64,
    pub p_air_atm: f64,
    /// Water through the column, m/yr, over the catchment `area_m2` the column's layers are measured on.
    pub recharge_m_yr: f64,
    pub area_m2: f64,
    /// Drip sites under the catchment (each one a stalactite over a stalagmite): the water falls from this many points.
    // judgment: the caller's.
    pub sites: f64,
    /// Volume of one drop, cm3: Dreybrodt & Romanov 2008's example (p. 178, 0.1 cm3).
    pub v_drop_cm3: f64,
    /// Floor to ceiling, cm: the length a stalactite and a stalagmite can share.
    // judgment: 300 cm.
    pub height_cm: f64,
    /// Seconds the water spends in the air-filled voids above the cave (PCP).
    // judgment: 0, no PCP (the voids' geometry is not in the column; the PCP benchmarks set it).
    pub pcp_s: f64,
    /// Share of the water that is left that evaporates from the walls (a dry cave, a lava tube): 0 to 0.99.
    // judgment: 0.
    pub evap_frac: f64,
    /// The host's Sr/Ca and Ba/Ca, mol/mol: the Sr and Ba of the rock, per Ca the water takes of it (they are not elements of the book).
    // judgment: the caller's; Wong et al. 2011 Table 1's limestone is Sr/Ca 0.13 mmol/mol (Texas, median).
    pub host_sr_ca: f64,
    pub host_ba_ca: f64,
    /// The straw's wall, cm, and the drop it hangs from sets its outer radius.
    // judgment: 0.01 cm (a straw's wall is a tenth of a millimetre; not in a source read).
    pub wall_cm: f64,
    /// Depth of the soil zone, m: the water is open to the soil air's CO2 above it and closed to it below (`weather::ColumnModel`). `None`:
    /// open all the way (the water keeps meeting soil air: `island.rs`'s drip, 0.85 of the open-system saturation, is that case).
    // judgment: `weather::SOIL_ZONE_M` (2 m), the weathering module's own.
    pub soil_zone_m: Option<f64>,
    /// The thickness of the water film at which Dreybrodt & Romanov's alpha was measured, cm: Fohlmeister et al. 2020's "in the order of
    /// 10^-2 cm" (`karst::FILM_CM`). Short et al.'s G is set to alpha / this (judgment, see `stalactite_k`).
    pub film_cm: f64,
    /// The rock front of the lava above the cave (`weather::Front`): the surface the water wets in coherent rock and the speed of the reaction front
    /// into it, which cap what each step of the column takes of the layers' primary phases and glass. `None`: the column weathers as a soil, as it
    /// always did. A tube's roof is `Tube::speleo_cave_with`'s: the joints of pahoehoe (no clinker) at the cave's temperature.
    pub front: Option<weather::Front>,
    /// THE AIR IN THE ROCK (R3, `weather::Gas`): the lava over the cave holds its own CO2 above the water table and its water is open to that, not
    /// closed to it below `soil_zone_m`. `None`: the column as it was (`soil_zone_m` decides). With it `soil_zone_m` decides nothing.
    pub gas: Option<weather::Gas>,
    /// THE CURED COLUMN (`ColumnModel::converge`, `hold` and `pool_debt`, the three together): the solver converges or counts what it cannot, the sinks' whole bundles carry
    /// their fraction from step to step, and a sink never spends the kaolinite its own owed bundles have already taken (the water-in-the-rock work of 11-27 and 11-28:
    /// HANDOFF-FIRST-PRINCIPLES.md, the entries "THE SOLVER MEASURED AND CURED", "the glass step" and "THE SLICING TRACED"). `false`: the column as it always was, every number bit
    /// for bit. Meant with a roof cut by `slice_roof` (a string of boxes thin enough to converge: the rule for callers), with `front` and `gas` as the roof's rock asks.
    // judgment: false (a caller's switch: `Settings::rock_water` of the realm sets it, off until the lead has the measurement).
    pub cured: bool,
    /// THE AIR WITHOUT OXYGEN (`weather::ColumnModel::anoxic`): the roof weathers under an air that holds no O2, as the realm's land does under
    /// `realm::Settings::anoxic` (its caller, `realm_drip.rs`, sets it from that switch). `false`: the air with O2, every number as it was.
    pub anoxic: bool,
}

impl Cave {
    /// A cave with the judgments at their defaults.
    pub fn new(t_k: f64, p_soil_atm: f64, p_air_atm: f64, recharge_m_yr: f64, area_m2: f64, sites: f64) -> Cave {
        Cave {
            t_k,
            p_soil_atm,
            p_air_atm,
            recharge_m_yr,
            area_m2,
            sites,
            v_drop_cm3: 0.1,
            height_cm: 300.0,
            pcp_s: 0.0,
            evap_frac: 0.0,
            host_sr_ca: 0.0,
            host_ba_ca: 0.0,
            wall_cm: 0.01,
            soil_zone_m: Some(weather::SOIL_ZONE_M),
            film_cm: karst::FILM_CM,
            front: None,
            gas: None,
            cured: false,
            anoxic: false,
        }
    }

    /// Water through the cave, cm3/s.
    pub fn q_total_cm3_s(&self) -> f64 {
        self.recharge_m_yr * self.area_m2 * 1.0e6 / YEAR_S
    }

    /// One site's flux, cm3/s, and the seconds between its drops.
    pub fn q_site_cm3_s(&self) -> f64 {
        self.q_total_cm3_s() / self.sites.max(1.0)
    }

    pub fn interval_s(&self) -> f64 {
        self.v_drop_cm3 / self.q_site_cm3_s()
    }

    /// The radius of one drop, cm, and of the straw it hangs from (the same, judgment).
    pub fn drop_radius_cm(&self) -> f64 {
        pow(3.0 * self.v_drop_cm3 / (4.0 * std::f64::consts::PI), 1.0 / 3.0)
    }
}

/// What kind of deposit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Stalactite,
    Stalagmite,
    /// A stalactite and the stalagmite under it, joined.
    Column,
    /// Calcite laid in the voids above the cave (PCP).
    VadoseCalcite,
    /// What an evaporating film leaves on a wall or floor: calcite, opal, gypsum.
    Crust,
}

/// One class of identical speleothems (the `count` drip sites' worth), as whole moles in a layer.
#[derive(Clone, Debug, PartialEq)]
pub struct Speleothem {
    pub kind: Kind,
    /// How many alike (drip sites).
    pub count: f64,
    /// Everything of the class, whole moles: calcite, aragonite, magnesite (the Mg of the calcite), gypsum, opal.
    pub layer: Layer,
    /// Years it grew.
    pub age_yr: f64,
    /// One speleothem: length (a stalactite's, a stalagmite's height, a column's whole length), cm, and its biggest radius, cm.
    pub length_cm: f64,
    pub radius_cm: f64,
    /// Sr and Ba of the class in micromoles (`TRACER_UNIT`): tracers, not in the layer and not elements of the book.
    pub sr_umol: i128,
    pub ba_umol: i128,
}

impl Speleothem {
    fn new(kind: Kind, count: f64, age_ka: u32) -> Speleothem {
        Speleothem {
            kind,
            count,
            layer: Layer::new(Origin::Precipitated, age_ka),
            age_yr: 0.0,
            length_cm: 0.0,
            radius_cm: 0.0,
            sr_umol: 0,
            ba_umol: 0,
        }
    }

    /// Moles of carbonate in the class (calcite, aragonite, magnesite).
    pub fn carbonate_mol(&self) -> i64 {
        [Phase::Calcite, Phase::Aragonite, Phase::Magnesite].iter().map(|&p| self.layer.mol_of(p)).sum()
    }

    /// The phase the class holds most of (by moles).
    pub fn mineral(&self) -> Option<Phase> {
        self.layer.phases.iter().max_by_key(|e| e.1).map(|e| e.0)
    }

    /// Mg/Ca, Sr/Ca, Ba/Ca of the calcium carbonate (mol/mol): the magnesite end member, Sr and Ba over the calcite and aragonite.
    pub fn mg_ca(&self) -> f64 {
        let ca = (self.layer.mol_of(Phase::Calcite) + self.layer.mol_of(Phase::Aragonite)) as f64;
        if ca > 0.0 {
            self.layer.mol_of(Phase::Magnesite) as f64 / ca
        } else {
            0.0
        }
    }

    pub fn sr_ca(&self) -> f64 {
        let ca = (self.layer.mol_of(Phase::Calcite) + self.layer.mol_of(Phase::Aragonite)) as f64;
        if ca > 0.0 {
            self.sr_umol as f64 * TRACER_UNIT / ca
        } else {
            0.0
        }
    }

    pub fn ba_ca(&self) -> f64 {
        let ca = (self.layer.mol_of(Phase::Calcite) + self.layer.mol_of(Phase::Aragonite)) as f64;
        if ca > 0.0 {
            self.ba_umol as f64 * TRACER_UNIT / ca
        } else {
            0.0
        }
    }

    /// The share of the carbonate's calcium that is aragonite.
    pub fn aragonite_share(&self) -> f64 {
        let (c, a) = (self.layer.mol_of(Phase::Calcite) as f64, self.layer.mol_of(Phase::Aragonite) as f64);
        if c + a > 0.0 {
            a / (c + a)
        } else {
            0.0
        }
    }

    /// Mass of the class, kg.
    pub fn mass_kg(&self) -> f64 {
        self.layer.solid_mass_g() * 1.0e-3
    }
}

/// What the drip water was when it reached the cave air, and the steps to the excess.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Drip {
    /// What it carries, mol/kg (before degassing).
    pub ions: Ions,
    pub dic: f64,
    /// The CO2 pressure it carries (atm) and the cave's.
    pub p_water_atm: f64,
    pub p_air_atm: f64,
    /// Its pH once in equilibrium with the cave air.
    pub ph_air: f64,
    /// Ca of saturation with calcite and with aragonite in the cave air, mol/kg, and the saturation indices (log10 Omega) there.
    pub ceq_cal: f64,
    pub ceq_arag: f64,
    pub si_cal: f64,
    pub si_arag: f64,
    /// The excess over calcite's saturation, mol/kg (negative: undersaturated).
    pub excess: f64,
    /// Kilograms of water in the run, and the water's seconds-per-drop at each site.
    pub kg: f64,
    pub interval_s: f64,
}

/// Why a run stopped.
#[derive(Clone, Debug, PartialEq)]
pub enum SpeleoError {
    Setting(&'static str),
    Weather(WeatherError),
    Layer(LayerError),
    Reaction(ReactionError),
    /// The book moved: per-element difference.
    Book([i128; N_EL]),
    /// The water ran short of an element for a phase.
    Short(&'static str),
    /// The weathering's reservoir of rain and air ran out of this element (the run is not quasi-steady: shorten it).
    Starved(El),
}

impl std::fmt::Display for SpeleoError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SpeleoError::Setting(s) => write!(f, "bad speleothem setting: {s}"),
            SpeleoError::Weather(e) => write!(f, "weathering refused: {e}"),
            SpeleoError::Layer(e) => write!(f, "invalid layer: {e}"),
            SpeleoError::Reaction(e) => write!(f, "reaction refused: {e}"),
            SpeleoError::Book(_) => write!(f, "the element book moved"),
            SpeleoError::Short(s) => write!(f, "the water ran short for {s}"),
            SpeleoError::Starved(e) => write!(f, "the weathering's reservoir ran out of {e:?}"),
        }
    }
}

impl std::error::Error for SpeleoError {}

impl From<WeatherError> for SpeleoError {
    fn from(e: WeatherError) -> Self {
        SpeleoError::Weather(e)
    }
}
impl From<LayerError> for SpeleoError {
    fn from(e: LayerError) -> Self {
        SpeleoError::Layer(e)
    }
}

/// What a run did.
#[derive(Clone, Debug)]
pub struct Outcome {
    pub cave: Cave,
    pub years: f64,
    pub drip: Drip,
    pub speleothems: Vec<Speleothem>,
    /// What left with the drip water (element moles) and went to the cave air (CO2, vapour), the reservoir unspent.
    pub effluent: [i64; N_EL],
    pub air: [i128; N_EL],
    pub unspent: [i64; N_EL],
    /// The book of the layers and reservoir before, and of everything after (the column, the speleothems, the effluent, the air, the
    /// reservoir): equal to the mole.
    pub book_before: Book,
    pub book_after: Book,
    pub book_ok: bool,
    /// Sr and Ba the rock gave the water (host ratio x Ca dissolved), where they went, micromoles: `tracer_ok` when the speleothems
    /// plus the effluent are the whole of it.
    pub sr_in: i128,
    pub ba_in: i128,
    pub sr_out: i128,
    pub ba_out: i128,
    pub tracer_ok: bool,
    /// The stalactite's shape (one of the sites'), and the year its tip met the stalagmite's apex, if it did.
    pub shape: Stalactite,
    pub t_join_yr: Option<f64>,
    /// Whether anything was laid, and what the run did not model.
    pub laid: bool,
    pub notes: Vec<String>,
    /// What the weathering of the column reported of its own water besides the elements (the pH in the rock, the air of each layer, the solver's counts).
    pub roof: RoofReport,
}

/// What a column's weathering said of its own water, besides what `Export::out` carries (`Outcome::roof`): the layers the column was cut into, the pH of the water in
/// the rock (the first step's, at the bottom layer: where the water leaves the rock, before it meets the cave's air), the dissolved inorganic carbon it holds there, the
/// air each layer's water was open to (`weather::GasReport`: empty with the gas off), and how the solver ended (`weather::Conv`: it changes no number).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RoofReport {
    pub layers: usize,
    /// Each layer's thickness over the cave's `area_m2`, m, top first (NaN: a layer of unknown thickness).
    pub thickness_m: Vec<f64>,
    pub steps: u32,
    pub ph_first: f64,
    pub ph_last: f64,
    pub ph_mean: f64,
    /// Steps in which a layer's pH solve ended at one of its bounds (`Export::ph_bound_steps`).
    pub ph_bound_steps: u32,
    /// The dissolved inorganic carbon of the water leaving the bottom layer in the first step, mol/kg (`StagePoint::dic_mol_kg`).
    pub dic_rock_mol_kg: f64,
    pub gas: weather::GasReport,
    pub conv: weather::Conv,
}

impl Outcome {
    pub fn of(&self, k: Kind) -> Option<&Speleothem> {
        self.speleothems.iter().find(|s| s.kind == k)
    }

    /// Whole moles laid in every class, per phase.
    pub fn laid_mol(&self, p: Phase) -> i64 {
        self.speleothems.iter().map(|s| s.layer.mol_of(p)).sum()
    }
}

// ---------------------------------------------------------------------------
// Slicing a roof: THE RULE FOR CALLERS
// ---------------------------------------------------------------------------
//
// The weathering column is a string of boxes, and the water that leaves it depends on how many layers the same rock is cut into until the layers are thin enough:
// a layer "should be cut into slices no thicker than the distance its water takes to load" (Maher & Chamberlain's mixed and piston forms, `weather.rs`'s module doc,
// "Slicing"). THE RULE, from `target/planet-cache/slicing-report.md` section 5 and HANDOFF-FIRST-PRINCIPLES.md (the entry "THE SLICING TRACED", 11-28 01:42, "THE RULE FOR
// CALLERS"): a layer no thicker than a quarter of the LOADING DISTANCE (the depth at which the water first reaches the first sink's saturation: 6 to 9 m on seed 22's lava
// slab, so about 2 m); and, at a 100 m2 footprint (a thin layer then moves few moles a step: the whole-mole remainders cost a few percent), "a GRADED grid of 18 to 25
// layers (the first 0.25 to 1 m, each next 1.3 to 1.5 times thicker, none over 6 to 12 m) is within 4.3 % of the limit on load, Na, Ca, Mg and SiO2 (K to 7.6 %)";
// the grid the report measured closest is 0.5 m x1.3 to 12 m, 20 layers of the 135 m slab: within 1.1 % (load -0.3 %, Ca -0.2, Mg -1.1, SiO2 -0.7, K -3.2), 3 to 4 times
// cheaper than 72 uniform layers. The step stays the whole column's (`weather_drip`'s own rule).

/// The first slice, m: the middle of the rule's 0.25 to 1 m. The grid the slicing report measured closest to the limit starts at 0.5 m.
// judgment: 0.5 m (inside `SLICE_FIRST_BOUNDS_M`; the rule gives a range and the measured grid is this one).
pub const SLICE_FIRST_M: f64 = 0.5;
/// Each next slice's thickness against the one above it: the low end of the rule's 1.3 to 1.5, as the measured grid (0.5 m x1.3 to 12 m).
// judgment: 1.3 (inside `SLICE_RATIO_BOUNDS`).
pub const SLICE_RATIO: f64 = 1.3;
/// No slice thicker than this, m: the top of the rule's 6 to 12 m, as the measured grid and `speleo__tests`' `rockair::GRID_CAP_M` (12 m: "a layer is one well-mixed stage
/// and its gas is one pressure").
// judgment: 12 m (inside `SLICE_CAP_BOUNDS_M`).
pub const SLICE_CAP_M: f64 = 12.0;
/// The rule's own ranges (`slicing-report.md` section 5, item 4), which a roof's slices must stay inside: the first slice, the ratio of a slice to the one above it, the cap.
pub const SLICE_FIRST_BOUNDS_M: (f64, f64) = (0.25, 1.0);
pub const SLICE_RATIO_BOUNDS: (f64, f64) = (1.3, 1.5);
pub const SLICE_CAP_BOUNDS_M: (f64, f64) = (6.0, 12.0);
/// The footprint the rule was measured at, m2: "at a 100 m2 footprint" (the slab of `speleo__tests`, 100 m2). A caller scales the roof's moles and its catchment
/// together to it (the thickness and the water per kg are unchanged: `roof_part`).
pub const SLICE_FOOTPRINT_M2: f64 = 100.0;

/// The thicknesses, m, of the slices a stack of rock `total_m` thick is cut into by the rule, top first: `SLICE_FIRST_M`, then each `SLICE_RATIO` times the one above up to
/// `SLICE_CAP_M`, the last cut to fit; a last slice under half of the one above it is shared with it (two equal halves: never thicker than the one above was, so the cap and
/// the ratio hold). A stack thinner than the first slice is one slice.
pub fn slice_grid_m(total_m: f64) -> Vec<f64> {
    slice_grid_from(total_m, SLICE_FIRST_M).0
}

/// `slice_grid_m` when the stack's first slice is `h0` (a stack that continues a thinner one above it): the slices and the next slice's thickness.
fn slice_grid_from(total_m: f64, h0: f64) -> (Vec<f64>, f64) {
    let mut hs: Vec<f64> = Vec::new();
    let (mut z, mut h) = (0.0f64, h0);
    while z < total_m - 1.0e-9 {
        let step = h.min(total_m - z);
        hs.push(step);
        z += step;
        h = (h * SLICE_RATIO).min(SLICE_CAP_M);
    }
    let n = hs.len();
    if n > 1 && hs[n - 1] < 0.5 * hs[n - 2] {
        let half = 0.5 * (hs[n - 1] + hs[n - 2]);
        hs[n - 2] = half;
        hs[n - 1] = half;
    }
    (hs, h)
}

/// `n` whole moles cut at the cumulative shares `cum` (increasing, the last 1.0): the parts are whole, never negative, and add up to `n` exactly.
fn split_count(n: i64, cum: &[f64]) -> Vec<i64> {
    let mut out = Vec::with_capacity(cum.len());
    let mut prev = 0i64;
    for (i, &f) in cum.iter().enumerate() {
        let upto = if i + 1 == cum.len() { n } else { (libm::floor(n as f64 * f) as i64).clamp(prev, n) };
        out.push(upto - prev);
        prev = upto;
    }
    out
}

/// A layer cut into whole-mole parts whose sum is the layer, element for element (`Book::same`): `thicknesses` are the parts' shares of it (any positive numbers, in the
/// order of the parts, top first), each count of the layer (phases, the glass's elements and its ferric iron, the pore water, the solutes) is cut by the cumulative
/// share (`split_count`), and a part's ferric iron is kept within its iron (the excess moves to the next part, and from the last back). The parts keep the layer's texture,
/// origin and age.
pub fn cut_layer(l: &Layer, thicknesses: &[f64]) -> Result<Vec<Layer>, LayerError> {
    l.check()?;
    let k = thicknesses.len();
    if k == 0 || thicknesses.iter().any(|h| !(*h > 0.0)) {
        return Err(LayerError::Negative("slice thickness"));
    }
    let total: f64 = thicknesses.iter().sum();
    let mut cum = Vec::with_capacity(k);
    let mut acc = 0.0f64;
    for (i, h) in thicknesses.iter().enumerate() {
        acc += h;
        cum.push(if i + 1 == k { 1.0 } else { (acc / total).min(1.0) });
    }
    let mut parts: Vec<Layer> = (0..k).map(|_| Layer::new(l.origin, l.age_ka).with_texture(l.porosity_pm, l.grain_log2_um)).collect();
    for &(p, n) in &l.phases {
        for (part, m) in parts.iter_mut().zip(split_count(n, &cum)) {
            part.add(p, m)?;
        }
    }
    if let Some(g) = l.glass {
        let mut gs = vec![Glass::default(); k];
        for e in 0..N_EL {
            for (gp, m) in gs.iter_mut().zip(split_count(g.el[e], &cum)) {
                gp.el[e] = m;
            }
        }
        for (gp, m) in gs.iter_mut().zip(split_count(g.fe3, &cum)) {
            gp.fe3 = m;
        }
        let fe = El::Fe as usize;
        for i in 0..k.saturating_sub(1) {
            if gs[i].fe3 > gs[i].el[fe] {
                let x = gs[i].fe3 - gs[i].el[fe];
                gs[i].fe3 -= x;
                gs[i + 1].fe3 += x;
            }
        }
        for i in (1..k).rev() {
            if gs[i].fe3 > gs[i].el[fe] {
                let x = gs[i].fe3 - gs[i].el[fe];
                gs[i].fe3 -= x;
                gs[i - 1].fe3 += x;
            }
        }
        for (part, gp) in parts.iter_mut().zip(gs) {
            gp.check()?;
            part.glass = if gp.is_empty() { None } else { Some(gp) };
        }
    }
    for (part, m) in parts.iter_mut().zip(split_count(l.pore_water, &cum)) {
        part.pore_water = m;
    }
    for e in 0..N_EL {
        for (part, m) in parts.iter_mut().zip(split_count(l.solutes[e], &cum)) {
            part.solutes[e] = m;
        }
    }
    for part in &parts {
        part.check()?;
    }
    Ok(parts)
}

/// `f` of a layer's rock as DRY roof rock: the phases and the glass scaled by `f` and rounded to whole moles (the glass's ferric iron kept within its iron), the pore water and the
/// solutes left behind (the seed 22 harness's `slab.pore_water = 0`: the water in a roof's pores is not the drip). It is how a caller scales a bed of a realm's column (the moles
/// of its km2) to a catchment of `SLICE_FOOTPRINT_M2` with the same thickness: `f` is the catchment's share of the column's area times the share of the bed's thickness taken.
pub fn roof_part(l: &Layer, f: f64) -> Layer {
    let r = |n: i64| libm::round(n as f64 * f) as i64;
    let mut out = Layer::new(l.origin, l.age_ka).with_texture(l.porosity_pm, l.grain_log2_um);
    for &(p, n) in &l.phases {
        let m = r(n);
        if m > 0 {
            out.phases.push((p, m));
        }
    }
    if let Some(g) = l.glass {
        let mut gp = Glass::default();
        for e in 0..N_EL {
            gp.el[e] = r(g.el[e]);
        }
        gp.fe3 = r(g.fe3).min(gp.el[El::Fe as usize]);
        if !gp.is_empty() {
            out.glass = Some(gp);
        }
    }
    out
}

/// THE ROOF CUT BY THE RULE: `layers` (top first, measured over `area_m2`) cut into slices by the grid of `slice_grid_m`, the grid running on through the layers (each layer's
/// slices are cut to its own thickness; a layer's last sliver is shared with the slice above it in the same layer). A layer whose thickness is not known is kept whole. The
/// slices are whole-mole parts whose sum is the layer (`cut_layer`): `Book::of` the slices is `Book::of` the layers, exactly.
pub fn slice_roof(layers: &[Layer], area_m2: f64) -> Result<Vec<Layer>, SpeleoError> {
    let mut out: Vec<Layer> = Vec::new();
    let mut next = SLICE_FIRST_M;
    for l in layers {
        match weather::layer_thickness_m(l, area_m2) {
            Some(th) if th > 0.0 && th.is_finite() => {
                let (hs, h_next) = slice_grid_from(th, next);
                next = h_next;
                if hs.len() == 1 {
                    out.push(l.clone());
                } else {
                    out.extend(cut_layer(l, &hs)?);
                }
            }
            _ => out.push(l.clone()),
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// The partitioning stage
// ---------------------------------------------------------------------------

/// What a stage took out of a kilogram of water, mol/kg (Ca as calcite and as aragonite, the Mg of both as magnesite, Sr, Ba).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Take {
    cal: f64,
    arag: f64,
    mgs: f64,
    sr: f64,
    ba: f64,
}

impl Take {
    fn add(&mut self, o: &Take) {
        self.cal += o.cal;
        self.arag += o.arag;
        self.mgs += o.mgs;
        self.sr += o.sr;
        self.ba += o.ba;
    }

    fn scale(&self, k: f64) -> Take {
        Take { cal: self.cal * k, arag: self.arag * k, mgs: self.mgs * k, sr: self.sr * k, ba: self.ba * k }
    }

    fn ca(&self) -> f64 {
        self.cal + self.arag
    }
}

/// Number of Rayleigh substeps a stage is cut into.
// judgment: 24 (the D's are smooth and the fraction of Ca a stage takes is below one).
const RAYLEIGH_N: usize = 24;

/// Take `x` mol/kg of Ca out of `ions` as calcite and aragonite in the share the water's Mg/Ca sets, with the Mg, Sr and Ba the
/// D's give (the Rayleigh integral in `RAYLEIGH_N` steps: the ratios move as the Ca does). `ions` is changed. Returns what was taken.
fn precipitate(ions: &mut Ions, t_c: f64, x: f64) -> Take {
    let mut out = Take::default();
    if !(x > 0.0) {
        return out;
    }
    let x = x.min(ions.ca);
    let dx = x / RAYLEIGH_N as f64;
    for _ in 0..RAYLEIGH_N {
        if !(ions.ca > 0.0) {
            break;
        }
        let (r_mg, _, _) = ions.ratios();
        let s = aragonite_share(r_mg);
        let d_mg = d_mg_calcite(t_c);
        let d_sr = d_sr_calcite(d_mg * r_mg);
        let d_ba = d_ba_calcite(t_c);
        let (dc, da) = ((1.0 - s) * dx, s * dx);
        // a trace with distribution coefficient D, X/Ca_solid = D X/Ca_water, leaves the water as (Ca left)^D: exact within the substep
        // for the substep's mean D (the calcite's and the aragonite's by their shares of the Ca taken)
        let u = -log(1.0 - dx.min(0.999999 * ions.ca) / ions.ca);
        let left = |x: f64, d_c: f64, d_a: f64| x * (1.0 - exp(-((1.0 - s) * d_c + s * d_a) * u));
        let dmg = left(ions.mg, d_mg, D_MG_ARAG);
        let dsr = left(ions.sr, d_sr, D_SR_ARAG);
        let dba = left(ions.ba, d_ba, D_BA_ARAG);
        let dmg = dmg.min(ions.mg);
        let dsr = dsr.min(ions.sr);
        let dba = dba.min(ions.ba);
        ions.ca -= dx;
        ions.mg -= dmg;
        ions.sr -= dsr;
        ions.ba -= dba;
        out.cal += dc;
        out.arag += da;
        out.mgs += dmg;
        out.sr += dsr;
        out.ba += dba;
    }
    out
}

/// The stage's excess: calcite's or aragonite's, in the share the water's Mg/Ca picks, mol/kg.
fn mixed_excess(ions: &Ions, ceq_cal: f64, ceq_arag: f64) -> f64 {
    let s = aragonite_share(ions.ratios().0);
    ions.ca - ((1.0 - s) * ceq_cal + s * ceq_arag)
}

// ---------------------------------------------------------------------------
// The stalactite
// ---------------------------------------------------------------------------

/// A stalactite grown slice by slice from the tip: each slice's radius to the 4/3 (Short's law makes rho^(4/3) linear in time),
/// its length, and the Ca excess it was laid with.
#[derive(Clone, Debug, PartialEq)]
pub struct Stalactite {
    /// Per slice, from the oldest (the base): length dz (cm) and u = rho^(4/3) (cm^(4/3)).
    pub slices: Vec<(f64, f64)>,
    /// The outer radius of the straw, cm, its bore, cm.
    pub a_cm: f64,
    pub bore_cm: f64,
}

impl Stalactite {
    pub fn new(a_cm: f64, wall_cm: f64) -> Stalactite {
        Stalactite { slices: Vec::new(), a_cm, bore_cm: (a_cm - wall_cm).max(0.0) }
    }

    pub fn length_cm(&self) -> f64 {
        self.slices.iter().map(|s| s.0).sum()
    }

    /// Radius of slice `j`, cm.
    pub fn radius_cm(&self, j: usize) -> f64 {
        pow(self.slices[j].1, 0.75)
    }

    /// The widest radius (the base's), cm.
    pub fn base_radius_cm(&self) -> f64 {
        self.slices.first().map_or(self.a_cm, |s| pow(s.1, 0.75))
    }

    /// The volume of the solid, cm3: the straw's wall plus the film's layers (a tube round the bore).
    pub fn volume_cm3(&self) -> f64 {
        let pi = std::f64::consts::PI;
        self.slices.iter().map(|&(dz, u)| pi * (pow(u, 1.5) - self.bore_cm * self.bore_cm) * dz).sum()
    }
}

/// P0 = (3 nu Q / (2 pi g))^(1/3), cm^(4/3): the Nusselt film of flux `q` (cm3/s) round a cylinder of radius rho has thickness h =
/// P0 rho^(-1/3) (q_per_length = Q/(2 pi rho) = g h^3 / (3 nu)).
fn film_p0(q_cm3_s: f64) -> f64 {
    pow(3.0 * NU_CM2_S * q_cm3_s / (2.0 * std::f64::consts::PI * karst::G_CM_S2), 1.0 / 3.0)
}

/// The constant K of Short's law in this module, K = V_m (alpha / delta_ref) P0 (cm^(4/3) per mol cm^-3 per s): v_n = V_m (alpha /
/// delta_ref) h E, and h rho^(1/3) = P0, so d(rho^(4/3))/dt = (4/3) K E.
// judgment: Short et al.'s prefactor G (v_n = G h) is in no text read ("G depends on water chemistry and the input flux", Chan &
// Goldenfeld). G = alpha / delta_ref makes a film of Fohlmeister's thickness lay calcite at Dreybrodt & Romanov's rate; the shape
// exponent 3/4 does not depend on it.
fn stalactite_k(t_c: f64, film_cm: f64, p0: f64) -> f64 {
    karst::V_CALCITE * karst::alpha_precip_cm_s(t_c) / film_cm * p0
}

/// Per slice, from the base: the film's loss exponent over that slice, 2 pi rho (alpha/delta) h dz / Q (dimensionless; h rho = P0 rho^(2/3)).
/// Their running sum down to a slice is `Phi` there: the excess that reaches the slice is E0 e^(-Phi), and the sum of all of them is the
/// loss to the tip.
fn film_terms(st: &Stalactite, t_c: f64, film_cm: f64, q: f64, p0: f64) -> Vec<f64> {
    let k = 2.0 * std::f64::consts::PI * karst::alpha_precip_cm_s(t_c) / film_cm * p0 / q;
    st.slices.iter().map(|&(dz, u)| k * sqrt(u) * dz).collect()
}

// ---------------------------------------------------------------------------
// The book: moving whole moles from the water to the deposits
// ---------------------------------------------------------------------------

/// Check a cave and a run before anything moves.
fn check(cave: &Cave, years: f64) -> Result<(), SpeleoError> {
    if !(cave.t_k >= 273.0 && cave.t_k <= 373.0) {
        return Err(SpeleoError::Setting("t_k outside 273 to 373 K"));
    }
    if !(cave.p_soil_atm > 0.0 && cave.p_air_atm > 0.0) {
        return Err(SpeleoError::Setting("CO2 pressures must be positive"));
    }
    if !(cave.recharge_m_yr > 0.0 && cave.area_m2 > 0.0 && cave.sites >= 1.0 && cave.v_drop_cm3 > 0.0 && cave.height_cm > 0.0) {
        return Err(SpeleoError::Setting("recharge, area, sites, drop and height must be positive"));
    }
    if !(cave.evap_frac >= 0.0 && cave.evap_frac < 1.0 && cave.pcp_s >= 0.0 && cave.film_cm > 0.0 && cave.wall_cm > 0.0) {
        return Err(SpeleoError::Setting("evaporation share, PCP time, film or wall out of range"));
    }
    if !(years > 0.0 && years.is_finite()) {
        return Err(SpeleoError::Setting("years must be positive"));
    }
    Ok(())
}

fn at(e: El) -> usize {
    e as usize
}

/// Take `n` formula units of `p` out of the water vector into `sp`'s layer: every element of the formula, whole moles; nothing moves
/// if the water is short.
fn lay_phase(w: &mut [i64; N_EL], sp: &mut Speleothem, p: Phase, n: i64) -> Result<(), SpeleoError> {
    if n <= 0 {
        return Ok(());
    }
    for &(e, c) in formula(p) {
        if (w[at(e)] as i128) < c as i128 * n as i128 {
            return Err(SpeleoError::Short("a phase's element"));
        }
    }
    for &(e, c) in formula(p) {
        w[at(e)] -= (c as i128 * n as i128) as i64;
    }
    sp.layer.add(p, n)?;
    Ok(())
}

/// A mole of CO2 from the water to the cave air, `n` times (Ca++ + 2 HCO3- = CaCO3 + CO2 + H2O: each carbonate laid frees one).
fn degas(w: &mut [i64; N_EL], air: &mut [i128; N_EL], n: i64) {
    w[at(El::C)] -= n;
    w[at(El::O)] -= 2 * n;
    air[at(El::C)] += n as i128;
    air[at(El::O)] += 2 * n as i128;
}

/// Whole moles of a deposit, rounded from the real amounts, scaled down if the water cannot pay (a rounding of a mole or two at the
/// end of a run; the scale is reported in the notes if it is more than a part in a million).
struct Whole {
    cal: i64,
    arag: i64,
    mgs: i64,
    sr: i128,
    ba: i128,
}

fn whole(t: &Take) -> Whole {
    let r = |x: f64| x.max(0.0).round() as i64;
    let u = |x: f64| (x.max(0.0) / TRACER_UNIT).round() as i128;
    Whole { cal: r(t.cal), arag: r(t.arag), mgs: r(t.mgs), sr: u(t.sr), ba: u(t.ba) }
}

/// Lay a class's carbonates (and its tracers) and send the CO2 each frees to the air. The amounts shrink together to what the
/// water holds if it is short.
fn lay_carbonates(w: &mut [i64; N_EL], air: &mut [i128; N_EL], sp: &mut Speleothem, t: &Take, notes: &mut Vec<String>) -> Result<(), SpeleoError> {
    let mut x = whole(t);
    // what the water holds: Ca for calcite and aragonite, Mg for magnesite, and 2 C and 5 O per carbonate (the solid and the CO2 freed)
    let n_car = (x.cal + x.arag + x.mgs).max(0);
    if n_car > 0 {
        let mut k = 1.0f64;
        let mut want = |have: i64, need: f64| {
            if need > 0.0 {
                k = k.min(have as f64 / need);
            }
        };
        want(w[at(El::Ca)], (x.cal + x.arag) as f64);
        want(w[at(El::Mg)], x.mgs as f64);
        want(w[at(El::C)], 2.0 * n_car as f64);
        want(w[at(El::O)], 5.0 * n_car as f64);
        if k < 1.0 {
            if k < 1.0 - 1.0e-6 {
                notes.push(format!("the water held {:.4} of the carbonate a stage wanted (a {:?} class)", k.max(0.0), sp.kind));
            }
            let s = |n: i64| (n as f64 * k.max(0.0)).floor() as i64;
            x = Whole { cal: s(x.cal), arag: s(x.arag), mgs: s(x.mgs), sr: (x.sr as f64 * k.max(0.0)).floor() as i128, ba: (x.ba as f64 * k.max(0.0)).floor() as i128 };
        }
    }
    lay_phase(w, sp, Phase::Calcite, x.cal)?;
    lay_phase(w, sp, Phase::Aragonite, x.arag)?;
    lay_phase(w, sp, Phase::Magnesite, x.mgs)?;
    degas(w, air, x.cal + x.arag + x.mgs);
    sp.sr_umol += x.sr;
    sp.ba_umol += x.ba;
    Ok(())
}

// ---------------------------------------------------------------------------
// The run
// ---------------------------------------------------------------------------

/// The steps the cave's years are cut into: the stalactite's slices are one a step.
// judgment: 400 (a stalactite of 3 m is slices of under a centimetre; the thickening is exactly linear in time for a steady excess,
// so the step is not an error of the law).
const N_STEPS: usize = 400;

fn kg_of(water_mol: i64) -> f64 {
    water_mol as f64 * M_H2O / 1000.0
}

fn ions_of(w: &[i64; N_EL], kg: f64, cave: &Cave) -> Ions {
    let per = |e: El| w[at(e)] as f64 / kg;
    let ca = per(El::Ca);
    Ions {
        ca,
        mg: per(El::Mg),
        na: per(El::Na),
        k: per(El::K),
        so4: per(El::S),
        cl: per(El::Cl),
        fe: per(El::Fe),
        mn: per(El::Mn),
        si: per(El::Si),
        sr: cave.host_sr_ca * ca,
        ba: cave.host_ba_ca * ca,
    }
}

/// The drip water of a column: weather `column` for `years` under the cave's rain and soil air and read what leaves. Returns the weathering's
/// export and the reservoir it was drawn from (so the caller can keep the book).
fn weather_drip(column: &mut [Layer], cave: &Cave, years: f64) -> Result<(weather::Export, [i64; N_EL]), SpeleoError> {
    let probe = Setting { t_k: cave.t_k, runoff_m_per_yr: cave.recharge_m_yr, p_co2_atm: cave.p_soil_atm, area_m2: cave.area_m2, dt_years: 1.0 };
    // the box wants a step several times the water's transit time down the column (its quasi-steady assumption)
    // (the thickness the weathering itself uses for a layer: `Layer::thickness_m` is None for a layer that holds glass, which made the transit 0 and
    // the step years / 60, R5a of the water-in-the-rock design)
    let transit: f64 =
        column.iter().filter_map(|l| weather::layer_thickness_m(l, cave.area_m2).map(|h| l.porosity_pm as f64 / 1000.0 * h / probe.runoff_m_per_yr)).sum();
    // judgment: five transit times, and at most 60 steps for a run's years (the weathering's cost is its steps)
    let dt = (5.0 * transit).max(years / 60.0).min(years).max(1.0e-3);
    let set = Setting { dt_years: dt, ..probe };
    let mut sol = feed(&set, years);
    // a hydrated host (gypsum) frees water the box's reservoir (exactly the runoff's) cannot hold: one hundredth more water, which the
    // book keeps (what is not used stays in `unspent`)
    let extra = (sol[at(El::H)] / 2) / 100 + 16;
    sol[at(El::H)] += 2 * extra;
    sol[at(El::O)] += extra;
    // R5b. THE CARBON the weathering may ask of the reservoir. `feed`'s CO2 headroom (1 mol per 100 mol of water, 0.55 mol/kg) bounds a rock that loads
    // the water under 0.55 eq/kg for good; the ledger writes every equivalent of alkalinity a layer adds as one HCO3-, one C taken from the reservoir, and
    // a fresh glassy or feldspathoid slab over a short run loads 1 to 2.3 eq/kg (the 100 and 300 yr runs of the seed 22 slab ran the carbon dry in their
    // first steps and `grow` returned `Err(Starved(C))`). The most alkalinity a column can ever add is its own base cations, an HCO3- each at most (a
    // carbonate brings its own carbon: less), so the reservoir also holds that many CO2 (2 O each, the 4 O a mole of `feed`'s headroom counts): a bound
    // of the rock, not a constant. What is not used stays in `unspent`, as all of the headroom does.
    let cation_eq: i128 = column
        .iter()
        .filter_map(|l| l.elements().ok())
        .map(|e| e[at(El::Na)] as i128 + e[at(El::K)] as i128 + 2 * (e[at(El::Mg)] as i128 + e[at(El::Ca)] as i128))
        .sum();
    // (clamped well inside `i64`: the reservoir's other elements add to it)
    let room = |x: i128| i64::try_from(x.clamp(0, i64::MAX as i128 / 16)).unwrap_or(0);
    sol[at(El::C)] += room(cation_eq);
    sol[at(El::O)] += room(4 * cation_eq);
    let model = ColumnModel {
        soil_zone_m: cave.soil_zone_m,
        front: cave.front,
        gas: cave.gas,
        converge: cave.cured,
        hold: cave.cured,
        pool_debt: cave.cured,
        anoxic: cave.anoxic,
        ..ColumnModel::DEEP
    };
    let ex = weather_column_with(column, sol, &set, years, &model);
    if let Some(e) = ex.refused {
        return Err(SpeleoError::Weather(e));
    }
    if let Some(weather::Stop::Starved(e)) = ex.stop {
        return Err(SpeleoError::Starved(e));
    }
    Ok((ex, sol))
}

/// The drip water as it reaches the cave: what it carries, the CO2 pressure it is at, and its excess over calcite in the cave's air.
fn read_drip(cave: &Cave, w: &[i64; N_EL], kg: f64) -> (Drip, Ions) {
    let ions = ions_of(w, kg, cave);
    let dic = w[at(El::C)] as f64 / kg;
    let t_k = cave.t_k;
    let (ceq_cal, ceq_arag, p_w, ph_air, si_cal, si_arag) = if ions.ca > 1.0e-12 && ions.alk() > 0.0 {
        let p_w = p_co2_of_dic(t_k, &ions, dic);
        let (r, _) = carbonates_open(t_k, cave.p_air_atm, &ions);
        (
            ca_equilibrium(t_k, cave.p_air_atm, &ions, false),
            ca_equilibrium(t_k, cave.p_air_atm, &ions, true),
            p_w,
            r.ph,
            log10(omega_carbonate(t_k, cave.p_air_atm, &ions, false).max(1.0e-300)),
            log10(omega_carbonate(t_k, cave.p_air_atm, &ions, true).max(1.0e-300)),
        )
    } else {
        (f64::INFINITY, f64::INFINITY, f64::NAN, f64::NAN, f64::NEG_INFINITY, f64::NEG_INFINITY)
    };
    let d = Drip {
        ions,
        dic,
        p_water_atm: p_w,
        p_air_atm: cave.p_air_atm,
        ph_air,
        ceq_cal,
        ceq_arag,
        si_cal,
        si_arag,
        excess: ions.ca - ceq_cal,
        kg,
        interval_s: cave.interval_s(),
    };
    (d, ions)
}

/// Grow the cave's speleothems for `years` under `column` (the layers above the cave, top first, measured over `cave.area_m2`): the
/// column is weathered by the cave's rain and soil air, the drip it makes meets the cave's air, and the deposits are laid. The column's
/// layers change (they are what the water took its ions from).
pub fn grow(column: &mut [Layer], cave: &Cave, years: f64) -> Result<Outcome, SpeleoError> {
    check(cave, years)?;
    let t_c = cave.t_k - 273.15;
    let mut notes: Vec<String> = Vec::new();
    let before = Book::of(column)?;
    let column_has_gypsum = column.iter().any(|l| l.mol_of(Phase::Gypsum) + l.mol_of(Phase::Anhydrite) > 0);
    // (the layers' thicknesses as they were handed in: the weathering changes them)
    let thickness_m: Vec<f64> = column.iter().map(|l| weather::layer_thickness_m(l, cave.area_m2).unwrap_or(f64::NAN)).collect();
    let (ex, sol) = weather_drip(column, cave, years)?;
    let roof = RoofReport {
        layers: column.len(),
        thickness_m,
        steps: ex.steps,
        ph_first: ex.ph_first,
        ph_last: ex.ph_last,
        ph_mean: ex.ph_mean,
        ph_bound_steps: ex.ph_bound_steps,
        dic_rock_mol_kg: ex.profile.last().map_or(f64::NAN, |p| p.dic_mol_kg),
        gas: ex.gas.clone(),
        conv: ex.conv,
    };
    let mut book_before = before;
    for i in 0..N_EL {
        book_before.el[i] += sol[i] as i128;
    }
    let mut w = ex.out;
    let mut air = [0i128; N_EL];
    let kg = kg_of(ex.water_mol);
    if !(kg > 0.0) {
        return Err(SpeleoError::Short("any water"));
    }
    let (drip, _) = read_drip(cave, &w, kg);
    let sr_in = (cave.host_sr_ca * w[at(El::Ca)] as f64 / TRACER_UNIT).round() as i128;
    let ba_in = (cave.host_ba_ca * w[at(El::Ca)] as f64 / TRACER_UNIT).round() as i128;
    let mut sps: Vec<Speleothem> = Vec::new();
    let age_ka = 0u32;
    if t_c < 25.0 && cave.host_ba_ca > 0.0 {
        notes.push("D_Ba (Day & Henderson 2013) was measured at 25 and 35 C only: below 25 C it is an extrapolation".to_string());
    }
    // the water in the cave's air: CO2 to the pressure of the air, at the same alkalinity
    let laid = drip.ions.ca > 1.0e-12 && drip.ions.alk() > 0.0 && drip.excess > 0.0;
    if drip.ions.ca > 1.0e-12 && drip.ions.alk() > 0.0 {
        let dic_air = dic_open(cave.t_k, cave.p_air_atm, &drip.ions);
        let n_deg = ((drip.dic - dic_air) * kg).round() as i64;
        if (w[at(El::C)] as i128) >= n_deg as i128 && (w[at(El::O)] as i128) >= 2 * n_deg as i128 {
            degas(&mut w, &mut air, n_deg);
        } else {
            return Err(SpeleoError::Short("the CO2 the water frees in the cave's air"));
        }
    }
    if !laid {
        if drip.ions.alk() <= 0.0 {
            notes.push(format!("the drip is acid (the cations of the water do not cover its sulphate and chloride: {:.3e} eq/kg): no carbonate is laid", drip.ions.alk()));
        } else {
            notes.push(format!(
                "the drip is undersaturated against the cave's air (SI calcite {:.2}, excess {:.3e} mol/kg): no carbonate is laid",
                drip.si_cal, drip.excess
            ));
        }
    }
    if column_has_gypsum {
        notes.push("the column holds gypsum: `weather.rs` takes gypsum as far from equilibrium (Sat::Far), so its drip is not held at gypsum's saturation".to_string());
    }
    let mut take_pcp = Take::default();
    let mut take_stal = Take::default();
    let mut take_stag = Take::default();
    let mut stal = Stalactite::new(cave.drop_radius_cm(), cave.wall_cm);
    let mut stag_h = 0.0f64;
    let mut stag_r = 0.0f64;
    let mut t_join: Option<f64> = None;
    if laid {
        let alpha = karst::alpha_precip_cm_s(t_c);
        let n_site = cave.sites;
        let q_site = cave.q_site_cm3_s();
        let tau = cave.interval_s();
        let kg_step = kg / N_STEPS as f64;
        let dt_yr = years / N_STEPS as f64;
        let dt_s = dt_yr * YEAR_S;
        // PCP, the same every step: the share of the excess the voids above the cave take
        let mut water = drip.ions;
        let e_in = mixed_excess(&water, drip.ceq_cal, drip.ceq_arag);
        let f_pcp = if cave.pcp_s > 0.0 { -expm1(-cave.pcp_s * alpha / cave.film_cm) } else { 0.0 };
        let pcp1 = precipitate(&mut water, t_c, f_pcp * e_in);
        take_pcp.add(&pcp1.scale(kg));
        let e0 = mixed_excess(&water, drip.ceq_cal, drip.ceq_arag).max(0.0); // mol/kg
        let e0_cm3 = e0 * 1.0e-3;
        let p0 = film_p0(q_site);
        let k_law = stalactite_k(t_c, cave.film_cm, p0);
        let a = stal.a_cm;
        let ring_area = std::f64::consts::PI * (a * a - stal.bore_cm * stal.bore_cm);
        let r_eq = karst::equilibrium_radius_cm(cave.v_drop_cm3, alpha, tau);
        let v_m = karst::V_CALCITE;
        let mut t_done = 0.0f64;
        for _ in 0..N_STEPS {
            if e0_cm3 <= 0.0 {
                break;
            }
            let mut frac = 1.0f64;
            let terms = film_terms(&stal, t_c, cave.film_cm, q_site, p0);
            let phi_tot: f64 = terms.iter().sum();
            let e_tip = e0_cm3 * exp(-phi_tot);
            let joined = t_join.is_some();
            // the tip and the apex (until the join)
            let (mut dz, mut dh) = (0.0, 0.0);
            let mut n_ring = 0.0;
            let mut n_stag = 0.0;
            if !joined {
                dz = karst::GAMMA * alpha * e_tip * dt_yr;
                n_ring = dz * ring_area / v_m;
                let e_after_ring = (e_tip - n_ring / (q_site * dt_s)).max(0.0);
                let w_stag = karst::film_growth_cm_yr(e_after_ring, 0.0, t_c, cave.film_cm, tau);
                dh = w_stag * dt_yr;
                n_stag = (w_stag * dt_yr * std::f64::consts::PI * r_eq * r_eq / v_m).min(q_site * e_after_ring * dt_s);
                let room = cave.height_cm - stal.length_cm() - stag_h;
                if dz + dh >= room {
                    frac = (room / (dz + dh)).clamp(0.0, 1.0);
                    t_join = Some(t_done + frac * dt_yr);
                }
            }
            let (dz, dh, n_ring, n_stag) = (dz * frac, dh * frac, n_ring * frac, n_stag * frac);
            let dts = dt_s * frac;
            // the film's layers thicken every slice, each by the excess that reaches it
            let mut phi_above = 0.0;
            for j in 0..stal.slices.len() {
                stal.slices[j].1 += 4.0 / 3.0 * k_law * e0_cm3 * exp(-phi_above) * dts;
                phi_above += terms[j];
            }
            if dz > 0.0 {
                stal.slices.push((dz, pow(a, 4.0 / 3.0)));
            }
            stag_h += dh;
            if n_stag > 0.0 {
                stag_r = r_eq;
            }
            // what the film took (Q (E0 - E_tip) a second), the ring's, the apex's: in mol per site, then per kg
            let n_film = q_site * (e0_cm3 - e_tip) * dts;
            let kg_f = kg_step * frac;
            let x_stal = (n_film + n_ring) * n_site / kg_f;
            let x_stag = n_stag * n_site / kg_f;
            let mut w1 = water;
            let t1 = precipitate(&mut w1, t_c, x_stal);
            let t2 = precipitate(&mut w1, t_c, x_stag);
            take_stal.add(&t1.scale(kg_f));
            take_stag.add(&t2.scale(kg_f));
            t_done += frac * dt_yr;
            if frac < 1.0 {
                // the join took the step's remainder: the film thickens the pair for the years left, with no tip or apex growing
                // (the loop goes on with `joined` set, `frac` back at 1)
                let rest = dt_s * (1.0 - frac);
                let terms2 = film_terms(&stal, t_c, cave.film_cm, q_site, p0);
                let e_loc_tot = e0_cm3 * exp(-terms2.iter().sum::<f64>());
                let mut phi_above = 0.0;
                for j in 0..stal.slices.len() {
                    stal.slices[j].1 += 4.0 / 3.0 * k_law * e0_cm3 * exp(-phi_above) * rest;
                    phi_above += terms2[j];
                }
                let n_f2 = q_site * (e0_cm3 - e_loc_tot) * rest;
                let kg_r = kg_step * (1.0 - frac);
                let mut w2 = water;
                let t3 = precipitate(&mut w2, t_c, n_f2 * n_site / kg_r);
                take_stal.add(&t3.scale(kg_r));
                t_done += (1.0 - frac) * dt_yr;
            }
        }
        let _ = t_done;
    }
    // --- whole moles ---
    let mut pcp = Speleothem::new(Kind::VadoseCalcite, 1.0, age_ka);
    let mut stal_sp = Speleothem::new(Kind::Stalactite, cave.sites, age_ka);
    let mut stag_sp = Speleothem::new(Kind::Stalagmite, cave.sites, age_ka);
    lay_carbonates(&mut w, &mut air, &mut pcp, &take_pcp, &mut notes)?;
    lay_carbonates(&mut w, &mut air, &mut stal_sp, &take_stal, &mut notes)?;
    lay_carbonates(&mut w, &mut air, &mut stag_sp, &take_stag, &mut notes)?;
    pcp.age_yr = years;
    stal_sp.age_yr = years;
    stag_sp.age_yr = years;
    stal_sp.length_cm = stal.length_cm();
    stal_sp.radius_cm = stal.base_radius_cm();
    stag_sp.length_cm = stag_h;
    stag_sp.radius_cm = stag_r;
    // a joined pair is a column
    if let Some(tj) = t_join {
        let mut col = Speleothem::new(Kind::Column, cave.sites, age_ka);
        for sp in [&stal_sp, &stag_sp] {
            for &(p, n) in &sp.layer.phases {
                col.layer.add(p, n)?;
            }
            col.sr_umol += sp.sr_umol;
            col.ba_umol += sp.ba_umol;
        }
        col.age_yr = years;
        col.length_cm = cave.height_cm;
        col.radius_cm = stal.base_radius_cm().max(stag_r);
        notes.push(format!("the stalactite and the stalagmite met after {:.0} yr: the column's own thickening by the stagmite half is not modelled", tj));
        sps.push(col);
    } else {
        sps.push(stal_sp);
        sps.push(stag_sp);
    }
    sps.insert(0, pcp);
    // --- evaporation: the crust ---
    let mut crust = Speleothem::new(Kind::Crust, 1.0, age_ka);
    if cave.evap_frac > 0.0 || over_gypsum_or_opal(&w, ex.water_mol, cave) {
        let sr_left = sr_in - sps.iter().map(|s| s.sr_umol).sum::<i128>();
        let ba_left = ba_in - sps.iter().map(|s| s.ba_umol).sum::<i128>();
        crust_stage(&mut w, &mut air, &mut crust, cave, ex.water_mol, (sr_left, ba_left), &mut notes)?;
        crust.age_yr = years;
        sps.push(crust);
    }
    sps.retain(|s| !s.layer.phases.is_empty() || s.sr_umol > 0 || s.ba_umol > 0);
    // --- the book ---
    let mut after = Book::of(column)?;
    for sp in &sps {
        after.add_layer(&sp.layer)?;
    }
    for i in 0..N_EL {
        after.el[i] += w[i] as i128 + air[i] + ex.unspent[i] as i128;
    }
    let book_ok = after.same(&book_before).is_ok();
    let (sr_out, ba_out) = (sps.iter().map(|s| s.sr_umol).sum::<i128>(), sps.iter().map(|s| s.ba_umol).sum::<i128>());
    let tracer_ok = sr_out <= sr_in && ba_out <= ba_in;
    if !book_ok {
        let d = after.same(&book_before).unwrap_err();
        return Err(SpeleoError::Book(d));
    }
    let any = sps.iter().any(|s| s.carbonate_mol() > 0 || s.layer.mol_of(Phase::Gypsum) > 0 || s.layer.mol_of(Phase::Opal) > 0);
    Ok(Outcome {
        cave: *cave,
        years,
        drip,
        speleothems: sps,
        effluent: w,
        air,
        unspent: ex.unspent,
        book_before,
        book_after: after,
        book_ok,
        sr_in,
        ba_in,
        sr_out,
        ba_out,
        tracer_ok,
        shape: stal,
        t_join_yr: t_join,
        laid: any,
        notes,
        roof,
    })
}

/// Whether the water that is left is over gypsum's or amorphous silica's saturation as it is (a host that gave the water more sulphate
/// or silica than it can hold: the box takes gypsum as far from equilibrium, `weather.rs`'s `Sat::Far`).
fn over_gypsum_or_opal(w: &[i64; N_EL], water_mol: i64, cave: &Cave) -> bool {
    let kg = kg_of(water_mol);
    if !(kg > 0.0) {
        return false;
    }
    let ions = ions_of(w, kg, cave);
    let i = ions.i_ions() + 1.0e-4;
    let g2 = pw(l_g2(cave.t_k, i));
    g2 * g2 * ions.ca * ions.so4 > pw(log_k_gypsum(cave.t_k)) || ions.si * pw(weather::log_gamma_neutral(i)) > pw(log_k_opal(cave.t_k))
}

/// The evaporating film: `evap_frac` of the water that is left goes to the air as vapour, the ions that stay are concentrated, and
/// calcite (with the traces its D's give), opal and gypsum are laid to their saturation, in that order.
fn crust_stage(
    w: &mut [i64; N_EL],
    air: &mut [i128; N_EL],
    crust: &mut Speleothem,
    cave: &Cave,
    water_mol: i64,
    tracers: (i128, i128),
    notes: &mut Vec<String>,
) -> Result<(), SpeleoError> {
    let t_k = cave.t_k;
    let t_c = t_k - 273.15;
    // the water the run made is `water_mol`; the share that evaporates leaves the vector as H2O
    let n_evap = (cave.evap_frac * water_mol as f64).round() as i64;
    let kg_left = kg_of(water_mol - n_evap).max(1.0e-30);
    let mut ions = ions_of(w, kg_left, cave);
    // the Sr and Ba the effluent still holds (the tracer ledger's, not the rock's ratio: the earlier stages took their share)
    ions.sr = tracers.0.max(0) as f64 * TRACER_UNIT / kg_left;
    ions.ba = tracers.1.max(0) as f64 * TRACER_UNIT / kg_left;
    // calcite to its saturation in the cave's air (an evaporating film; a drip's own calcite is the stages' above)
    let mut tk = Take::default();
    if cave.evap_frac > 0.0 && ions.ca > 0.0 && ions.alk() > 0.0 {
        let ceq_c = ca_equilibrium(t_k, cave.p_air_atm, &ions, false);
        let ceq_a = ca_equilibrium(t_k, cave.p_air_atm, &ions, true);
        let e = mixed_excess(&ions, ceq_c, ceq_a);
        if e > 0.0 {
            tk = precipitate(&mut ions, t_c, e);
        }
    }
    // the concentrated water's ionic strength after the calcite
    let i_now = ions.i_ions() + 1.0e-4;
    // opal-A: H4SiO4 is uncharged, gamma = 10^(0.1 I) (Davies' rule `weather::log_gamma_neutral`)
    let g0 = pw(weather::log_gamma_neutral(i_now));
    let si_sat = pw(log_k_opal(t_k)) / g0;
    let x_si = (ions.si - si_sat).max(0.0);
    ions.si -= x_si;
    // gypsum: g2^2 (ca - x)(so4 - x) = K (water's activity 1; the ionic strength falls by 4 x as the calcium and the sulphate are laid,
    // 2 x 4 / 2 per mole, and the activity coefficient with it)
    let k_g = pw(log_k_gypsum(t_k));
    let iap = |x: f64| pw(2.0 * l_g2(t_k, (i_now - 4.0 * x).max(0.0))) * (ions.ca - x) * (ions.so4 - x);
    let mut x_g = 0.0;
    if iap(0.0) > k_g {
        let (mut lo, mut hi) = (0.0f64, ions.ca.min(ions.so4));
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if iap(mid) > k_g {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        x_g = 0.5 * (lo + hi);
    }
    // whole moles: per kg left x kg left; the vapour first (the water leaves the vector)
    w[at(El::H)] -= 2 * n_evap;
    w[at(El::O)] -= n_evap;
    air[at(El::H)] += 2 * n_evap as i128;
    air[at(El::O)] += n_evap as i128;
    lay_carbonates(w, air, crust, &tk.scale(kg_left), notes)?;
    lay_phase(w, crust, Phase::Opal, (x_si * kg_left).round() as i64)?;
    lay_phase(w, crust, Phase::Gypsum, (x_g * kg_left).round() as i64)?;
    Ok(())
}

#[cfg(test)]
#[path = "../../../tests/world/chem/speleo__tests.rs"]
mod tests;
