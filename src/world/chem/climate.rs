//! The long-term carbon thermostat: a world's CO2 and surface temperature set
//! by volcanic outgassing against silicate weathering and carbonate burial.
//!
//! Sources, all read from the files named:
//!  * Surface temperature against CO2 and starlight: Caldeira & Kasting 1992,
//!    Nature 360: 721-723, Box 1 eq. 2-5 (`climate-co2.md` section 3, read
//!    from page images there). Eq. 4 prints "30,882" with a thousands comma;
//!    the file shows that reading reproduces present Earth (288 K at 320 ppm)
//!    and 30.882 does not.
//!  * Forcing by CO2, dF = 5.35 ln(C/C0): IPCC TAR WG1 ch. 6 Table 6.2 and
//!    AR5 WG1 ch. 8 SM Table 8.SM.1 (Myhre et al. 1998). Climate sensitivity
//!    to a doubling, ECS: IPCC AR6 WG1 ch. 7 (best 3 K, likely 2.5-4, very
//!    likely 2-5; `climate-co2.md` sections 1-2).
//!  * Starlight over time: Gough 1981, Solar Physics 74: 21-34, eq. (1),
//!    L = L_now / (1 + beta (1 - t / t_now)), beta = 2/5, t_now about
//!    4.7 Gyr (`faint-sun.md` 1.1). Caldeira & Kasting eq. 1 as a second fit.
//!  * The weathering law: Walker, Hays & Kasting 1981, JGR 86: 9776-9782,
//!    eq. (1), W / W0 = (P / P0)^0.3 exp(dT / 13.7), and eq. (2),
//!    P / P0 = (V / V0)^(10/3) exp(-dT / 4.11) at a steady state V = W
//!    (`walker1981.md`). Cross-check law: GEOCARB III (Berner & Kothavala
//!    2001) f_B = exp(ACT dT) (1 + RUN dT)^0.65 RCO2^0.5, ACT 0.09 per K,
//!    RUN 0.045 (cold) or 0.025 (warm), the pre-vascular CO2 exponent 0.5
//!    (`geocarb3.md` section A).
//!  * The present Earth's fluxes (`geocarb3.md` B2, Royer et al. 2014 Table
//!    A3 after Berner 1991 Table 1 and Berner 2004): silicate weathering
//!    Fwsi(0) = 6.67 x 10^18 mol per Myr and carbonate degassing Fmc(0) =
//!    6.67 x 10^18 mol per Myr. Measured volcanic CO2 (`volcanic-co2.md`):
//!    Fischer et al. 2019, 11.7 x 10^11 mol/yr from passively degassing
//!    subaerial volcanoes, 4.1 x 10^10 from eruptions, and the ridges'
//!    1.32 x 10^12 mol/yr as quoted there from Hauri et al.
//!  * The stoichiometry: `reaction.rs` (the table's silicate weathering and
//!    "precipitation from sea ions" entries). Weathering a divalent-cation
//!    silicate puts 2 HCO3- in the sea per cation, burying the cation as a
//!    carbonate gives 1 CO2 back per 2 HCO3-: net one CO2 and one cation
//!    silicate to one carbonate and one silica (Urey), CaSiO3 + CO2 =
//!    CaCO3 + SiO2. The test sums the table's diopside and dolomite entries
//!    and checks that net.
//!  * The ocean: `sea.rs` (the TEOS-10 Reference Composition's alkalinity,
//!    the Guide's constants, `speciate`), the cosmos's own seas and air
//!    (`cosmos.rs`: OUR_SEAS, OUR_AIR, EARTH_KG), atomic weights from `phase`.
//!
//! Transcendentals go through `libm` only (host and wasm agree).
//!
//! What the model is. Four stocks of carbon in whole moles: a deep store
//! (mantle, and what it takes back), the air's CO2, the ocean's dissolved
//! inorganic carbon, and carbonate rock; they sum to a number that never
//! changes (`Thermostat::book`). Each step moves whole moles:
//!  * outgassing: deep -> surface at V;
//!  * silicate weathering with carbonate burial: surface -> rock at W, one
//!    mole of carbon, one of cation silicate used up and one of silica made
//!    per mole (the Urey net). Carbonate burial balances the alkalinity the
//!    weathering brings (2 per cation, 2 per carbonate buried), so the sea's
//!    alkalinity stays what it was;
//!  * the air and the ocean share the surface carbon at the carbonate
//!    system's equilibrium (Henry's law and the acid constants, `speciate`),
//!    and the surface temperature is the Caldeira & Kasting temperature of
//!    that air's CO2 under the world's starlight.
//! Sub-mole remainders carry between sub-steps, so the book is exact.
//!
//! Judgments (each marked `judgment:` where used):
//!  * V0 is the carbon-balancing present degassing, 6.67 x 10^12 mol/yr, not
//!    Fischer et al.'s measured vents alone: those, with the ridges, are
//!    2.5 x 10^12 mol/yr (38%), the rest being metamorphic and diffuse CO2
//!    they did not measure; Earth is at a steady state only if V0 = W0.
//!  * V scales with the world's interior heat per area times its area; W0
//!    with its area (the same land, runoff and rock as ours).
//!  * Weathering is Walker's law at all temperatures; no freezing cut-off
//!    (Walker says it falls very nearly to zero below freezing and gives no
//!    law for it). `Steady::frozen` reports a world that settles below 273 K.
//!  * One well-mixed ocean at the surface temperature, salinity 35, its
//!    alkalinity the Reference Composition's scaled to the sea's mass.
//!  * The air's moles are of nitrogen (the cosmos's air is its nitrogen and
//!    noble gases) and the CO2 pressure p = n_CO2 / n_air x P_air.
//!  * The deep store is sized to feed the present outgassing for 4.5 Gyr and
//!    nothing returns to it (no subduction).

use super::phase::atomic_weight;
use super::sea::{self, speciate, Sol};
use crate::world::cosmos::{Cosmos, Star, OUR_AIR, OUR_SEAS};
use crate::world::matter::El;
use libm::{exp, floor, log, log10, pow, round};

/// Whole moles. i128: carbonate rock alone is 5 x 10^21 mol on Earth, more
/// than a u64 holds.
pub type Mol = i128;

// ---------------------------------------------------------------------------
// Caldeira & Kasting 1992: surface temperature
// ---------------------------------------------------------------------------

/// Present solar constant, W/m2 (Caldeira & Kasting 1992 Box 1 text after
/// eq. 1: "S0 = 1,368 W m-2").
pub const S0_W_M2: f64 = 1368.0;

// SI 2019 defining constants (exact by definition), the same derivation
// `cosmos.rs` uses for sigma_B = 2 pi^5 k^4 / (15 h^3 c^2).
const PLANCK: f64 = 6.626_070_15e-34;
const BOLTZMANN: f64 = 1.380_649e-23;
const LIGHT: f64 = 299_792_458.0;
const PI: f64 = std::f64::consts::PI;
/// Stefan-Boltzmann constant, W/m2/K4 (eq. 2's sigma).
pub const STEFAN_BOLTZMANN: f64 =
    2.0 * PI * PI * PI * PI * PI * BOLTZMANN * BOLTZMANN * BOLTZMANN * BOLTZMANN / (15.0 * PLANCK * PLANCK * PLANCK * LIGHT * LIGHT);

/// The range of Caldeira & Kasting's fit (Box 1: "0 degC <= T <= 100 degC and
/// 1e-8 bar <= P_atm <= 1e-2 bar"), kelvin and bar. The functions below
/// extend past it, so every result can be asked `in_fit`.
pub const FIT_T_MIN_K: f64 = 273.15;
pub const FIT_T_MAX_K: f64 = 373.15;
pub const FIT_P_MIN_BAR: f64 = 1e-8;
pub const FIT_P_MAX_BAR: f64 = 1e-2;
/// Mean errors of the fit (Box 1): 0.5 K for eq. 4 and 0.01 for eq. 5.
pub const FIT_ERR_K: f64 = 0.5;
pub const FIT_ERR_ALBEDO: f64 = 0.01;

/// The present Earth the fit reproduces: P_atm,0 = 320 ppm (Box 1 on eq. 7;
/// `climate-co2.md` section 5 uses 3.2e-4 bar) at T0 = 15 degC.
pub const P0_BAR: f64 = 3.2e-4;
pub const T0_EARTH_K: f64 = 288.15;

// judgment: eq. 4 has psi^-2 and psi^-1 terms that blow up as the CO2
// pressure nears 1 bar (psi = log10 P = 0), far outside its fit. Past this
// pressure the formula is held at it (and likewise at the low end).
const P_EXTRAP_MAX_BAR: f64 = 0.1;
const P_EXTRAP_MIN_BAR: f64 = 1e-12;

/// The temperature scan of `surface_temp_k`: the first fall of the balance
/// through zero between these, found in 5 K steps and then bisected.
const SCAN_LO_K: f64 = 150.0;
const SCAN_HI_K: f64 = 700.0;
const SCAN_STEP_K: f64 = 5.0;

/// Caldeira & Kasting eq. 5, planetary albedo against surface temperature:
/// a = 1.4891 - 0.0065979 T + 8.567e-6 T^2 (mean error < 0.01).
pub fn albedo(t_k: f64) -> f64 {
    1.4891 - 0.0065979 * t_k + 8.567e-6 * t_k * t_k
}

/// Caldeira & Kasting eq. 4, the greenhouse warming dT in kelvin at surface
/// temperature `t_k` and CO2 pressure `p_co2_bar` (psi = log10 P, P in bar;
/// the source file shows base 10 is the reading that reproduces Earth):
/// dT = 815.17 + 4.895e7 T^-2 - 3.9787e5 T^-1 - 6.7084 psi^-2 + 73.221 psi^-1
///      - 30,882 T^-1 psi^-1.
pub fn greenhouse_k(t_k: f64, p_co2_bar: f64) -> f64 {
    let p = p_co2_bar.clamp(P_EXTRAP_MIN_BAR, P_EXTRAP_MAX_BAR);
    let psi = log10(p);
    815.17 + 4.895e7 / (t_k * t_k) - 3.9787e5 / t_k - 6.7084 / (psi * psi) + 73.221 / psi - 30_882.0 / (t_k * psi)
}

/// Caldeira & Kasting eq. 2, the effective temperature of a world of albedo
/// `a` in starlight `solar_rel` times ours: (1 - a) S / 4 = sigma T_eff^4.
pub fn effective_temp_k(solar_rel: f64, a: f64) -> f64 {
    let absorbed = ((1.0 - a) * S0_W_M2 * solar_rel / 4.0).max(0.0);
    pow(absorbed / STEFAN_BOLTZMANN, 0.25)
}

/// The energy balance T_eff(T) + dT(T, P) - T, kelvin (eq. 3): zero at the
/// surface temperature.
fn balance_k(t_k: f64, p_co2_bar: f64, solar_rel: f64) -> f64 {
    effective_temp_k(solar_rel, albedo(t_k)) + greenhouse_k(t_k, p_co2_bar) - t_k
}

/// Surface temperature, kelvin, of a world whose air holds CO2 at
/// `p_co2_bar` under starlight `solar_rel` times ours (Caldeira & Kasting
/// eqs. 2-5: the root of T_eff(T) + dT(T, P) = T, the lowest where the
/// balance falls through zero).
///
/// Valid where the fit is: 273.15 K <= T <= 373.15 K and 1e-8 <= P <= 1e-2
/// bar (`in_fit`), for their model of a water-saturated troposphere with
/// fixed clouds. Outside it the same equations are still solved, so the result
/// is continuous but an extrapolation (it agrees with the source file's own
/// scan where that finds a root below 273 K); the pressure is held at 0.1 bar
/// above that, and the root is searched between 150 K and 700 K (the scan's
/// ends are returned if it finds none).
pub fn surface_temp_k(p_co2_bar: f64, solar_rel: f64) -> f64 {
    let g = |t: f64| balance_k(t, p_co2_bar, solar_rel);
    let mut lo = SCAN_LO_K;
    if g(lo) <= 0.0 {
        return lo;
    }
    let mut hi = lo + SCAN_STEP_K;
    while g(hi) > 0.0 {
        lo = hi;
        hi += SCAN_STEP_K;
        if hi > SCAN_HI_K {
            return SCAN_HI_K;
        }
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if g(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Whether a (pressure, temperature) pair is inside Caldeira & Kasting's fit.
pub fn in_fit(p_co2_bar: f64, t_k: f64) -> bool {
    (FIT_P_MIN_BAR..=FIT_P_MAX_BAR).contains(&p_co2_bar) && (FIT_T_MIN_K..=FIT_T_MAX_K).contains(&t_k)
}

// ---------------------------------------------------------------------------
// The IPCC cross-check
// ---------------------------------------------------------------------------

/// alpha in dF = alpha ln(C/C0), W/m2 (IPCC TAR Table 6.2 row 1, AR5
/// Table 8.SM.1: 5.35).
pub const IPCC_ALPHA_W_M2: f64 = 5.35;
/// AR6 ECS, kelvin per doubling of CO2: best estimate, likely range, very
/// likely range (WG1 ch. 7 Executive Summary).
pub const AR6_ECS_BEST_K: f64 = 3.0;
pub const AR6_ECS_LIKELY_K: (f64, f64) = (2.5, 4.0);
pub const AR6_ECS_VERY_LIKELY_K: (f64, f64) = (2.0, 5.0);

/// Radiative forcing of CO2 going from `c0` to `c` (any one unit), W/m2.
pub fn ipcc_forcing_w_m2(c: f64, c0: f64) -> f64 {
    IPCC_ALPHA_W_M2 * log(c / c0)
}

/// The warming that the forcing law and a climate sensitivity give for CO2
/// going from `c0` to `c`: ECS x ln(c/c0) / ln 2.
// judgment: ERF proportional to ln C, so the temperature is the sensitivity
// times the number of doublings (my derivation from AR6 Eq. 7.1, not an AR6
// statement; `climate-co2.md` section 5).
pub fn ipcc_warming_k(c: f64, c0: f64, ecs_k: f64) -> f64 {
    ecs_k * log(c / c0) / log(2.0)
}

// ---------------------------------------------------------------------------
// The starlight
// ---------------------------------------------------------------------------

/// Gough's beta for the Sun: L(0) = L_now / (1 + beta), "about 0.7 L_sun" at
/// the start (Gough 1981 eq. 1: 2/5; `faint-sun.md` 1.1).
pub const GOUGH_BETA: f64 = 2.0 / 5.0;
/// The Sun's age on the main sequence in Gough's eq. 1, Gyr (Gough 1981 p. 23:
/// "about 4.7 x 10^9 yr").
pub const SUN_AGE_GYR: f64 = 4.7;

/// Gough's law: a star's light at main-sequence age `age_gyr` against its
/// light now (at `now_gyr`), L / L_now = 1 / (1 + beta (1 - age / now)).
pub fn gough(age_gyr: f64, now_gyr: f64, beta: f64) -> f64 {
    1.0 / (1.0 + beta * (1.0 - age_gyr / now_gyr))
}

/// The Sun's light at an age, against today's (Gough 1981).
pub fn solar_rel_sun(age_gyr: f64) -> f64 {
    gough(age_gyr, SUN_AGE_GYR, GOUGH_BETA)
}

/// The cosmos's own star's light at an age (Gyr since it lit), against its
/// light now: Gough's shape anchored on the two numbers the cosmos gives the
/// star, `young` (its light when it lit) and `light` (now), at its age now, so
/// beta = light / young - 1 (L(0) = L_now / (1 + beta); 0.4 for the Sun).
/// Used for evolution only: the light now on a world is the cosmos's
/// `Home::flux`, never recomputed from this.
pub fn solar_rel(age_gyr: f64, star: &Star) -> f64 {
    let beta = star.light as f64 / star.young.max(1) as f64 - 1.0;
    gough(age_gyr, star.age as f64 / 1000.0, beta)
}

/// Caldeira & Kasting eq. 1, S(t) / S0 = 1 / (1 - 0.38 t / tau0), t Gyr from
/// the present (negative in the past), tau0 = 4.55 Gyr; their mean error is
/// under 0.6% for -4.5 < t < 4.77 Gyr.
pub fn solar_rel_ck(t_gyr_from_now: f64) -> f64 {
    1.0 / (1.0 - 0.38 * t_gyr_from_now / 4.55)
}

// ---------------------------------------------------------------------------
// The weathering law
// ---------------------------------------------------------------------------

/// The law that sets weathering from the air's CO2 and the temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Law {
    /// Walker, Hays & Kasting 1981 eq. (1): W / W0 = (P / P0)^0.3 exp(dT / 13.7).
    Walker1981,
    /// GEOCARB III f_B(T, CO2) = exp(ACT dT) (1 + RUN dT)^0.65 RCO2^0.5 (the
    /// pre-vascular-plant CO2 exponent; GEOCARB III eq. 2 and 4).
    Geocarb3 { act: f64, run: f64 },
}

impl Law {
    /// GEOCARB III's standard parameters for the colder periods.
    pub const GEOCARB3_COLD: Law = Law::Geocarb3 { act: 0.09, run: 0.045 };
    /// GEOCARB III's standard parameters for the warmer periods.
    pub const GEOCARB3_WARM: Law = Law::Geocarb3 { act: 0.09, run: 0.025 };
}

/// W / W0 for air at `p_co2_bar` and surface temperature `t_k`, against the
/// reference state (320 ppm, `t0_k`).
pub fn weathering_factor(law: Law, p_co2_bar: f64, t_k: f64, t0_k: f64) -> f64 {
    let r = p_co2_bar / P0_BAR;
    let dt = t_k - t0_k;
    match law {
        Law::Walker1981 => pow(r, 0.3) * exp(dt / 13.7),
        Law::Geocarb3 { act, run } => exp(act * dt) * pow((1.0 + run * dt).max(0.0), 0.65) * pow(r, 0.5),
    }
}

// ---------------------------------------------------------------------------
// The present Earth's fluxes
// ---------------------------------------------------------------------------

const MYR: f64 = 1e6;
/// Present silicate weathering, mol of Ca + Mg cation silicate (= mol of CO2
/// net) per year: Fwsi(0) = 6.67 x 10^18 mol/Myr (Royer et al. 2014 Table
/// A3; Berner 1991 Table 1 prints 6.7).
pub const W0_MOL_YR: f64 = 6.67e18 / MYR;
/// Present carbonate (metamorphic and volcanic) degassing, mol/yr: Fmc(0) =
/// 6.67 x 10^18 mol/Myr (Royer et al. 2014 Table A3). It equals Fwsi(0),
/// which is what makes the present Earth steady (`geocarb3.md` B2).
// judgment: this, not Fischer's measured vents, is the balancing outgassing.
pub const V0_MOL_YR: f64 = 6.67e18 / MYR;
/// Fischer et al. 2019: passively degassing subaerial volcanoes, mol/yr
/// (abstract: 11.7 x 10^11), eruptive degassing 4.1 x 10^10 (p. 4), and the
/// ridges 1.32 x 10^12 (Hauri et al., quoted p. 9).
pub const FISCHER_PASSIVE_MOL_YR: f64 = 11.7e11;
pub const FISCHER_ERUPTIVE_MOL_YR: f64 = 4.1e10;
pub const RIDGE_MOL_YR: f64 = 1.32e12;
/// Holland 1978 volcanic and metamorphic CO2 as Walker et al. 1981 quote it,
/// (3.3 +- 1.1) x 10^14 g/yr, in mol/yr at CO2's molar mass.
pub fn walker_release_mol_yr() -> f64 {
    3.3e14 / co2_molar_mass_g()
}
/// The present carbonate carbon in rock, mol (Berner 1991 Table 1:
/// C(t=0) = 5000 x 10^18 mol).
pub const ROCK_C0_MOL: f64 = 5000e18;
/// Walker's doubling time of the ocean and air carbon at the present release
/// rate: "double the amount of carbon in the ocean and atmosphere in only
/// 400,000 years" (p. 9776), and 1 bar of CO2 in 20 Myr (p. 9781).
pub const WALKER_DOUBLING_YR: f64 = 4.0e5;
pub const WALKER_ONE_BAR_YR: f64 = 2.0e7;

/// CO2's molar mass, g/mol (`phase::atomic_weight`, CIAAW 2024).
pub fn co2_molar_mass_g() -> f64 {
    atomic_weight(El::C).unwrap() + 2.0 * atomic_weight(El::O).unwrap()
}

// ---------------------------------------------------------------------------
// The world
// ---------------------------------------------------------------------------

/// A defined atmosphere (101 325 Pa) in bar.
const ATM_BAR: f64 = 1.01325;
/// An Earth's weight, kg (`cosmos.rs` EARTH_KG: Wang, Lineweaver & Ireland
/// 2018, `volatility-core.md` section 4.1, 5972.2 x 10^21 kg).
const EARTH_KG: f64 = 5.9722e24;
/// The cosmos's weights are pico-Earths.
const PICO: f64 = 1e-12;
/// The cosmos's own sea depth for our world, metres (`cosmos.rs` `Home::seas`:
/// "ours: 2700").
const OUR_SEA_DEPTH_M: f64 = 2700.0;
// judgment: every world's sea is the Reference Composition at salinity 35.
const SALINITY: f64 = 35.0;

/// What a world gives the thermostat, each as a multiple of ours.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Planet {
    /// The starlight on it now (`Home::flux`).
    pub light: f64,
    /// Its interior heat per area (`Home::heat`).
    pub heat: f64,
    /// Its surface area (radius squared).
    pub area: f64,
    /// Its surface gravity.
    pub gravity: f64,
    /// The weight of its air on the ground (`Home::air`).
    pub air: f64,
    /// Its water as a sea over the whole of it, metres deep (`Home::seas`).
    pub sea_m: f64,
}

impl Planet {
    /// Our own world.
    pub const EARTH: Planet = Planet { light: 1.0, heat: 1.0, area: 1.0, gravity: 1.0, air: 1.0, sea_m: OUR_SEA_DEPTH_M };

    /// The realm's world of a cosmos: its light, interior heat, size, air and
    /// seas, all taken from `Home`.
    pub fn of(c: &Cosmos) -> Planet {
        let h = &c.home;
        let r = h.radius as f64 / 1000.0;
        Planet { light: h.flux as f64 / 1000.0, heat: h.heat as f64 / 1000.0, area: r * r, gravity: h.gravity as f64 / 1000.0, air: h.air as f64 / 1000.0, sea_m: h.seas as f64 }
    }

    /// The mass of its water, kg: the cosmos's seas weigh `OUR_SEAS`
    /// pico-Earths at 2700 m deep and `Home::seas` is the depth were they
    /// spread over the whole world, so its water is depth / 2700 times ours
    /// times its area.
    pub fn sea_kg(&self) -> f64 {
        OUR_SEAS as f64 * PICO * EARTH_KG * self.sea_m / OUR_SEA_DEPTH_M * self.area
    }

    /// The mass of its air, kg: `Home::air` is the cosmos's breath (nitrogen
    /// and noble gases) pressing by gravity over the area.
    pub fn air_kg(&self) -> f64 {
        OUR_AIR as f64 * PICO * EARTH_KG * self.air * self.area / self.gravity
    }

    /// Its starlight when its star was `age_gyr` old, against ours now: the
    /// light now the cosmos gives it times the star's own evolution
    /// (`solar_rel`).
    pub fn light_at(&self, age_gyr: f64, star: &Star) -> f64 {
        self.light * solar_rel(age_gyr, star)
    }
}

/// The steady state of the thermostat.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Steady {
    pub p_co2_bar: f64,
    pub t_k: f64,
    /// Inside Caldeira & Kasting's fit (`in_fit`).
    pub in_fit: bool,
    /// The surface settles below freezing, where Walker's law is not
    /// established (no cut-off is applied).
    pub frozen: bool,
}

/// The carbon thermostat of one world.
#[derive(Clone, Debug)]
pub struct Thermostat {
    pub planet: Planet,
    pub law: Law,
    /// The starlight on it now, against ours (set with `set_light`).
    pub solar: f64,
    /// A multiple of the heat-scaled outgassing (1 by default): the
    /// perturbation knob.
    pub outgas_scale: f64,
    /// The deep store, the air's CO2, the ocean's dissolved inorganic
    /// carbon and carbonate rock: whole moles of carbon.
    pub deep_mol: Mol,
    pub air_co2_mol: Mol,
    pub ocean_c_mol: Mol,
    pub rock_c_mol: Mol,
    /// Cation silicate used up and silica made by the Urey net, whole moles.
    pub silicate_mol: Mol,
    pub silica_mol: Mol,
    pub years: f64,
    t_k: f64,
    t0_k: f64,
    carry_out: f64,
    carry_bury: f64,
    book0: Mol,
    rock0: Mol,
    ocean_kg: f64,
    ta_per_kg: f64,
    /// Moles of air besides the CO2, and its pressure in bar.
    n_bg: f64,
    p_bg_bar: f64,
}

/// The Reference Composition's alkalinity at salinity 35, mol/kg:
/// HCO3- + 2 CO3 2- + B(OH)4- + OH- (the terms of `sea::alkalinity_of` that
/// matter; the free-H, HSO4- and HF terms it subtracts are below 1e-7).
fn reference_alkalinity() -> f64 {
    let n = sea::composition(SALINITY);
    n[Sol::HCO3 as usize] + 2.0 * n[Sol::CO3 as usize] + n[Sol::BOH4 as usize] + n[Sol::OH as usize]
}

/// The whole moles of `f` that fit under `cap`, with the remainder carried:
/// `carry` is what was left over, under one mole.
fn take_whole(f: f64, cap: Mol, carry: &mut f64) -> Mol {
    let whole = floor(f);
    let take = (whole as Mol).clamp(0, cap);
    *carry = if take == whole as Mol { f - whole } else { 0.0 };
    take
}

impl Thermostat {
    /// A world with an air of `p_co2_bar`, in equilibrium with its sea, the
    /// present Earth's carbonate rock (scaled by its area) and a deep store
    /// for 4.5 Gyr of its outgassing.
    pub fn new(planet: Planet, p_co2_bar: f64) -> Thermostat {
        // judgment: the air is nitrogen (the cosmos's own air is its nitrogen
        // and noble gases); error against real air's 28.97 g/mol is 3%.
        let m_air_g = 2.0 * atomic_weight(El::N).unwrap();
        let n_bg = planet.air_kg() * 1000.0 / m_air_g;
        let mut th = Thermostat {
            planet,
            law: Law::Walker1981,
            solar: planet.light,
            outgas_scale: 1.0,
            deep_mol: 0,
            air_co2_mol: 0,
            ocean_c_mol: 0,
            rock_c_mol: round(ROCK_C0_MOL * planet.area) as Mol,
            silicate_mol: 0,
            silica_mol: 0,
            years: 0.0,
            t_k: T0_EARTH_K,
            t0_k: surface_temp_k(P0_BAR, 1.0),
            carry_out: 0.0,
            carry_bury: 0.0,
            book0: 0,
            rock0: 0,
            ocean_kg: planet.sea_kg() / (1.0 - sea::S_R / 1000.0),
            ta_per_kg: reference_alkalinity(),
            n_bg,
            p_bg_bar: planet.air * ATM_BAR,
        };
        // judgment: the deep store feeds the present outgassing for 4.5 Gyr.
        th.deep_mol = round(th.outgassing_mol_yr() * 4.5e9) as Mol;
        th.t_k = surface_temp_k(p_co2_bar, th.solar);
        let dic = th.dic_for_pressure(p_co2_bar, th.t_k);
        th.air_co2_mol = round(th.moles_of_pressure(p_co2_bar)) as Mol;
        th.ocean_c_mol = round(dic * th.ocean_kg) as Mol;
        th.rock0 = th.rock_c_mol;
        th.equilibrate();
        th.book0 = th.book();
        th
    }

    /// Our own world at the present (320 ppm, Caldeira & Kasting's present).
    pub fn earth() -> Thermostat {
        Thermostat::new(Planet::EARTH, P0_BAR)
    }

    /// The realm's world of a cosmos, started at the present Earth's CO2.
    pub fn of_cosmos(c: &Cosmos) -> Thermostat {
        Thermostat::new(Planet::of(c), P0_BAR)
    }

    /// Set the starlight on the world, against ours, and settle the surface.
    pub fn set_light(&mut self, solar: f64) {
        self.solar = solar;
        self.equilibrate();
    }

    /// The carbon in all four stocks, whole moles: it never changes.
    pub fn book(&self) -> Mol {
        self.deep_mol + self.air_co2_mol + self.ocean_c_mol + self.rock_c_mol
    }

    /// What the book was at the start.
    pub fn book_at_start(&self) -> Mol {
        self.book0
    }

    /// The carbonate rock's carbon at the start; what it has gained since is
    /// `silicate_mol` and `silica_mol` (the Urey net's one-to-one-to-one).
    pub fn rock_at_start(&self) -> Mol {
        self.rock0
    }

    /// The carbon in the air and the ocean together, whole moles.
    pub fn surface_c_mol(&self) -> Mol {
        self.air_co2_mol + self.ocean_c_mol
    }

    /// The air's CO2 pressure, bar.
    pub fn p_co2_bar(&self) -> f64 {
        self.air_co2_mol as f64 / self.n_bg * self.p_bg_bar
    }

    /// The surface temperature, kelvin.
    pub fn surface_k(&self) -> f64 {
        self.t_k
    }

    /// The ocean's dissolved inorganic carbon, mol per kg of sea water.
    pub fn dic_mol_kg(&self) -> f64 {
        self.ocean_c_mol as f64 / self.ocean_kg
    }

    /// The outgassing, mol/yr: the present degassing times the interior heat
    /// per area, the area, and the perturbation scale.
    // judgment: no source in the files read scales outgassing with a world's
    // heat; it is taken as the heat flow through the whole surface.
    pub fn outgassing_mol_yr(&self) -> f64 {
        V0_MOL_YR * self.planet.heat * self.planet.area * self.outgas_scale
    }

    /// The silicate weathering (and the carbonate burial it brings), mol/yr,
    /// at a CO2 pressure and surface temperature: the present flux scaled by
    /// the area and by the law.
    // judgment: same land, runoff and rock as ours, so W0 scales with area.
    pub fn weathering_at(&self, p_co2_bar: f64, t_k: f64) -> f64 {
        W0_MOL_YR * self.planet.area * weathering_factor(self.law, p_co2_bar, t_k, self.t0_k)
    }

    /// The weathering now.
    pub fn weathering_mol_yr(&self) -> f64 {
        self.weathering_at(self.p_co2_bar(), self.t_k)
    }

    /// Moles of air CO2 for a pressure: p / P_air x n_air.
    fn moles_of_pressure(&self, p_bar: f64) -> f64 {
        p_bar / self.p_bg_bar * self.n_bg
    }

    /// The ocean's CO2 pressure, bar, at a DIC (mol/kg) and temperature;
    /// `None` where the carbonate system has no solution.
    fn pressure_of_dic(&self, dic: f64, t_k: f64) -> Option<f64> {
        speciate(dic, self.ta_per_kg, t_k, SALINITY).map(|c| c.pco2 * ATM_BAR)
    }

    /// The DIC (mol/kg) in equilibrium with a CO2 pressure (bisection; pCO2
    /// rises with DIC at a fixed alkalinity).
    fn dic_for_pressure(&self, p_bar: f64, t_k: f64) -> f64 {
        let (mut lo, mut hi) = (0.0, 0.05);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            match self.pressure_of_dic(mid, t_k) {
                Some(p) if p < p_bar => lo = mid,
                _ => hi = mid,
            }
        }
        0.5 * (lo + hi)
    }

    /// The air's and ocean's shares of `n` moles of surface carbon at
    /// temperature `t_k`: returns (CO2 pressure in bar, DIC in mol/kg).
    /// Bisection on the DIC for air + ocean = n, from a bracket round `guess`.
    fn partition(&self, n: f64, t_k: f64, guess: f64) -> (f64, f64) {
        let f = |dic: f64| -> f64 {
            let air = self.pressure_of_dic(dic, t_k).map_or(f64::MAX, |p| self.moles_of_pressure(p));
            air + dic * self.ocean_kg - n
        };
        let full = n / self.ocean_kg;
        let (mut lo, mut hi) = ((guess * 0.98).min(full), (guess * 1.02).min(full));
        if f(lo) > 0.0 {
            lo = 0.0;
        }
        if f(hi) < 0.0 {
            hi = full;
        }
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if f(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo <= 1e-12 * hi {
                break;
            }
        }
        let dic = 0.5 * (lo + hi);
        (self.pressure_of_dic(dic, t_k).unwrap_or(0.0), dic)
    }

    /// The surface climate of `n` moles of surface carbon: the sea's CO2
    /// pressure and the temperature agreeing with the carbonate system and
    /// with Caldeira & Kasting's temperature of that air. Returns (p bar,
    /// T K, DIC mol/kg).
    fn climate_of(&self, n: f64, t_guess: f64, dic_guess: f64) -> (f64, f64, f64) {
        let (mut t, mut dic, mut p) = (t_guess, dic_guess, 0.0);
        for _ in 0..8 {
            let (pp, d) = self.partition(n, t, dic);
            let t_new = surface_temp_k(pp, self.solar);
            p = pp;
            dic = d;
            let done = (t_new - t).abs() < 1e-7;
            t = t_new;
            if done {
                break;
            }
        }
        (p, t, dic)
    }

    /// Re-share the surface carbon between the air and the sea and set the
    /// temperature; the whole moles still sum to what they were.
    fn equilibrate(&mut self) {
        let n = self.surface_c_mol();
        let (p, _, _) = self.climate_of(n as f64, self.t_k, self.dic_mol_kg());
        let air = (round(self.moles_of_pressure(p)) as Mol).clamp(0, n);
        self.air_co2_mol = air;
        self.ocean_c_mol = n - air;
        self.t_k = surface_temp_k(self.p_co2_bar(), self.solar);
    }

    /// The time, years, a small departure of the surface carbon from a steady
    /// state dies by a factor of e: 1 / (dW / dN), the weathering's change
    /// with the surface carbon by a centred difference, the sea and air kept
    /// in equilibrium. (The outgassing does not depend on N.)
    pub fn response_time_yr(&self) -> f64 {
        let n = self.surface_c_mol() as f64;
        let w = |m: f64| {
            let (p, t, _) = self.climate_of(m, self.t_k, self.dic_mol_kg());
            self.weathering_at(p, t)
        };
        let h = 1e-3 * n;
        1.0 / ((w(n + h) - w(n - h)) / (2.0 * h))
    }

    /// The state the thermostat settles to for the starlight, outgassing and
    /// law it has now: the CO2 where weathering equals outgassing. `None` if
    /// they are equal nowhere between 1e-9 and 0.1 bar.
    pub fn steady_state(&self) -> Option<Steady> {
        let v = self.outgassing_mol_yr();
        let w = |lnp: f64| {
            let p = exp(lnp);
            self.weathering_at(p, surface_temp_k(p, self.solar))
        };
        let (mut lo, mut hi) = (log(1e-9), log(P_EXTRAP_MAX_BAR));
        if !(w(lo) < v && w(hi) > v) {
            return None;
        }
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if w(mid) < v {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let p = exp(0.5 * (lo + hi));
        let t = surface_temp_k(p, self.solar);
        Some(Steady { p_co2_bar: p, t_k: t, in_fit: in_fit(p, t), frozen: t < FIT_T_MIN_K })
    }

    /// Run `dt_yr` years. Each sub-step moves whole moles: outgassing out of
    /// the deep store, and the Urey net (cation silicate + CO2 = carbonate +
    /// silica) at the weathering rate, carbonate burial balancing the
    /// alkalinity the weathering brings. Sub-mole remainders carry to the
    /// next sub-step.
    // judgment: sub-steps are at most a twentieth of the surface carbon over
    // the larger of the two fluxes, fine enough for forward Euler to follow
    // the response (whose time scale is several such spans).
    pub fn step(&mut self, dt_yr: f64) {
        let mut left = dt_yr;
        while left > 0.0 {
            let n = self.surface_c_mol().max(1) as f64;
            let v = self.outgassing_mol_yr();
            let w = self.weathering_mol_yr();
            let h = left.min(0.05 * n / v.max(w).max(1.0));

            let out = take_whole(v * h + self.carry_out, self.deep_mol, &mut self.carry_out);
            self.deep_mol -= out;
            self.ocean_c_mol += out;

            let bury = take_whole(w * h + self.carry_bury, self.surface_c_mol(), &mut self.carry_bury);
            let from_sea = bury.min(self.ocean_c_mol);
            self.ocean_c_mol -= from_sea;
            self.air_co2_mol -= bury - from_sea;
            self.rock_c_mol += bury;
            self.silicate_mol += bury;
            self.silica_mol += bury;

            self.years += h;
            left -= h;
            self.equilibrate();
        }
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/climate__tests.rs"]
mod tests;
