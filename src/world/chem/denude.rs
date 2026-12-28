//! One clock for the land: over an epoch (millions of years) a land column
//! makes soil from rock, weathers it, and loses it to erosion, and the
//! element moles of every step go out exactly.
//!
//! The realm's first land (`realm.rs`, v0) weathered the top 3 m for a window
//! of 2500 years and extrapolated that window to a rate over the epoch. This
//! module has no window: what is weathered is what the denudation strips, and
//! it is weathered for as long as it sits in the soil.
//!
//! Sources, all read from the files named:
//!  * `denudation.md` (the file's own section numbers below):
//!    - 3.1 Montgomery & Brandon 2002, EPSL 201: 481-489, Eq. (2) (denudation
//!      from mean local relief: E = E0 + K Rz / [1 - (Rz/Rc)^2], E0 0.01
//!      mm/yr, Rc 1500 m, K 2.5e-4 mm/yr per m; Fig. 4 caption), and 3.2
//!      Ahnert 1970, Am. J. Sci. 268: 243-263, Fig. 3 (d = 0.0001535 h -
//!      0.01088, mm/yr and m, r = 0.98).
//!    - 1.1 Heimsath, Furbish & Dietrich 2005, Geology 33: 949-952, Eq. (2)
//!      (soil production P = 88 exp(-0.017 H), P in m/Myr, H in cm).
//!    - 2.1 West, Galy & Bickle 2005, EPSL 235: 211-228, Eqs (2) and (7) and
//!      Table 4 (the supply limit and the kinetic law); 2.2 Ferrier, Riebe &
//!      Hahm 2016, Eqs (3)-(4) (CDF = a S^b); 2.5 Dixon & von Blanckenburg
//!      2012 (the speed limits, Table 1; soil residence time).
//!    - 4.1 Dessert et al. 2003, Eq. (2) (basalt CO2 consumption).
//!  * `erosion-climate.md` (the runoff of the denudation; section numbers
//!    its own): 1 Whipple & Tucker 1999, Eqs (8b) and (10a); 2.1 DiBiase &
//!    Whipple 2011 (saturation); 3.1 Ferrier et al. 2013 K ~ P^0.59 (read only
//!    in Perron 2017: SECONDARY); 3.3 Adams et al. 2020, Eq. (1c); 3.5 Riebe
//!    et al. 2001; 4.1 Godsey et al. 2009.
//!  * The weathering itself is `weather.rs`'s kinetic column
//!    (`ColumnModel::DEEP`): Palandri & Kharaka rates, LLNL equilibria, the
//!    Maher & Chamberlain residence-time control, every step a set of whole
//!    balanced reactions through the ledger.
//!
//! The approach, and why. Two ways were open for the weathering: West's
//! parametric law, or the kinetic column run for the time the rock actually
//! spends in the soil. The law gives one number (a silicate cation flux), no
//! elements and no minerals; the book needs whole moles of every element out
//! and the residue's phases left. So the moles come from the kinetic column,
//! run at the soil's residence time tau = h / E (the supply and kinetic limits
//! then come out of it: at low E the residence is long, every weatherable mole
//! is consumed and W is proportional to E; at high E the residence is short, W
//! is E x CDF with CDF falling as 1 / tau and W is the rate the minerals
//! dissolve at in a soil of thickness h), and West's law (with Ferrier's
//! exponent) is the cross-check the tests print and bound.
//!
//! The climate of the denudation. Montgomery & Brandon's relief form gives a
//! denudation from relief alone; the rain enters through the erodibility of
//! the stream-power law, E = K A^m S^n with K proportional to runoff to a
//! power (Whipple & Tucker 1999, Eqs 8b and 10a: K ~ k_q^(2a(1-b)/3) for
//! shear stress and k_q^(a(1-b)) for unit stream power, k_q the discharge-
//! area coefficient, i.e. runoff; 1/3 to 1/2 for a = 1 or 3/2, b = 1/2, c =
//! 1). So the RELIEF term of Eq. (2) is multiplied by `runoff_factor` =
//! (min(R, R_sat) / R_ref)^m and the background E0 (which Montgomery &
//! Brandon say is chemical denudation, not stream power) is not. The sources
//! give m = 0 (Riebe et al. 2001: granite of the Sierra Nevada, no signal of
//! precipitation over 200 to 1800 mm/yr; Ahnert 1970 also finds none), 1/3 to
//! 1/2 (Whipple & Tucker, theory), 0.59 (Ferrier et al. 2013, Kauai basalt,
//! precipitation 0.5 to 9.5 m/yr; read only in Perron 2017's caption:
//! SECONDARY) and 1 (Adams et al. 2020, Bhutan 10Be, 0.72 to 5.9 m/yr,
//! "linear, rather than sublinear"). DiBiase & Whipple 2011's stochastic
//! discharge model saturates above about 500 mm/yr "for much of the parameter
//! space", but the two wet field series (Kauai to 9.5 m/yr, Bhutan to 5.9)
//! show none, so the saturation is a setting, off. Judgments, flagged: (1)
//! R_ref = 0.25 m/yr, the global mean runoff Maher & Chamberlain use
//! (maher.md 3.4); no source says what runoff Montgomery & Brandon's global
//! compilation represents. (2) The factor multiplies the relief term only.
//! (3) A land whose relief already reflects its climate (steady-state
//! steepness falls with runoff as R^-0.5, Lague et al. 2005; Adams et al. say
//! climate then shows in relief, not in E) would be counted twice by a caller
//! that gives the relief of an equilibrium landscape; the factor is for the
//! erodibility at a GIVEN relief.
//!
//! The soil. `P(h) = P0 exp(-h / h0)` (Heimsath 2005). The soil thickens at
//! the production less the lowering of the land, dh/dt = P(h) - E (lengths of
//! rock; judgment: soil and rock are taken at one density in this relation,
//! the book itself is in moles), whose exact solution in u = exp(h / h0) is
//! linear: u(t) = P0/E + (u0 - P0/E) exp(-E t / h0). Steady: P = E, h =
//! h0 ln(P0 / E); and E >= P0 (88 m/Myr) leaves no soil at all (Dixon & von
//! Blanckenburg p. 598: "Erosion rates that exceed the maximum predicted soil
//! production rate ... should result in the thinning of soils to zero"), so
//! the rock is stripped bare and goes to the residue unweathered.
//!
//! One clock. The epoch strips `E x years` of the stack's top. The soil
//! thickness is solved in time windows (one if it starts steady, a handful
//! growing by doubling if it does not), and the rock the stripping takes in a
//! window is cut off the stack top, layer by layer, in whole moles. A soil is
//! a column through which rock rises at E, so a piece of rock spends
//! tau = h / E in it; what is stripped in a window is weathered as one soil
//! of that thickness for that long. The soil of a steady land is stationary, so
//! space stands for time: a slab of thickness z is the z / h soils that the
//! land would turn over, and it is run as ONE soil of thickness h over a
//! footprint z / h times the land's (the water per rock is the same: runoff x
//! footprint x tau = runoff x area x z / E). Every phase scales with the
//! footprint, so this is exact for the box (a test checks that two footprints
//! give the same fractions). A slab so big that its water would not fit the
//! ledger's whole-mole counts is cut into K identical soils, one is run and
//! its products are K times as many whole moles. The slab's crystalline
//! phases and its glass are weathered (the glass by Gislason & Oelkers' law,
//! `weather.rs`; each part's ferrous and ferric iron cut apart so the part
//! and what the slab keeps are both legal glasses); its pore water and pore
//! solutes are not (`weather.rs` does not move them) and go to the residue as
//! they are. The rock's glass dissolves in a soil within tens to hundreds of
//! years (1 mm grains), so it is supply-limited at every denudation the soil
//! can form under: what it gives is its own share of the stripped rock.
//!
//! The batch. The soil is run for tau in steps that start at
//! `Settings::first_step_years`, halve whenever a step would consume more
//! than `max_step_share` of a phase's initial moles, and double when it
//! consumes less than a third of that, so a mineral that is exhausted in
//! years and one that outlives the epoch share one run. Each step is one
//! `weather_column_with` call of one layer, with the water and air it needs
//! from `weather::feed`; what it draws and what leaves are summed exactly.
//!
//! Cost. One soil is 10 to 180 `weather_column_with` calls of one layer (the
//! longer the residence, the more), 0.02 to 0.8 s on one core, and up to 2 s
//! for a layer that holds glass (`weather::SWEEPS_GLASS`); a slab of a
//! stack is one soil, a column of three rock types three. One zone on its own
//! (`Settings::zone_cache` off) is 20 to 60 calls of a CLOSED layer (a step of
//! 30 to 80 ms, ten to thirty times a soil's: 1 to 4 s; 1.05 s a slab on
//! average in the realm at N = 16) and its probes (0.16 s); `Settings::zone_m`
//! = 0 is the soil alone. With the cache (the default, "The zone's cache"
//! below) the probes and the run are paid once per rock and climate and a slab
//! reads them: the realm's 13 400 slabs of the N = 8 run are 2 050 paths of
//! about 36 steps, and a slab on a path already built costs a table read.
//!
//! The year. A land is not one temperature (`Climate`, `zones.rs`). It was: the
//! land weathered when the planet's one global mean was in the box, 273.0 to
//! 373.5 K, and exactly nothing at 272.87 K, a cliff in a world whose tropics
//! are warm. Now the land has a share of the year above freezing and the mean
//! temperature of that season, and the frozen season's mean (`zones::Column`).
//! The soil's reactions run in water for the WET share of the rock's time
//! (`Climate::wet_share` = the warm share + the frozen part's `cold_share`):
//! a step of `dt` years of the rock's residence is `dt x wet` years of the
//! reactions at the warm season's mean temperature (the kinetics are Arrhenius,
//! so they run at that, not at the annual mean), in water that runs `1 / wet`
//! times as fast, so the water of a step (runoff x dt) is the year's, and the
//! moles of every step are whole and balanced as before. Under freezing the
//! sources support a little weathering, not none (`COLD_UNFROZEN_SHARE`:
//! Cuozzo et al. 2020's unfrozen water, 4.0 percent of the ice above -21 C and
//! 2.0 below, times the Arrhenius fall at West et al.'s 63 kJ/mol; West et al.
//! 2005's catchments at -4.0 and -4.6 C mean annual weather in their thaw and
//! Torres et al. 2017's glaciers' fluxes do not fall to zero under ice). A
//! land wet all year (`wet_share` 1) is the old run to the bit; the weathering
//! zone's cached paths are of that land, and a land with a frozen season runs
//! its zone uncached.
//!
//! The weathering zone. Under the soil is the rock the soil is made from,
//! weathered to tens of metres (Riebe, Hahm & Brantley 2017: "tens to hundreds
//! of meters thick"; Kauai's basalt mantle is "commonly about 60 feet thick"
//! and up to 125 feet, Patterson 1971; `weathering-zone.md`). In a steady
//! land the front at its foot advances at the denudation (Brantley et al.
//! 2017: weathering advance = erosion keeps the thickness), so a piece of
//! rock spends Ts = L / E in the zone, in time order BEFORE it spends h / E in
//! the soil: the slab is weathered as one zone, then as one soil. The zone is
//! only under a soil (a land passed by the 88 m/Myr of the soil production is
//! bare: no soil, no zone) and only where there is liquid water. It is OFF in
//! `Settings::default()` (`zone_m` 0: the soil alone, as before) and a caller
//! turns it on with `zone_m: ZONE_KAUAI_TYPICAL_M`. Its numbers by rock and
//! climate are cached across slabs and threads ("The zone's cache" before
//! `denude`; `Settings::zone_cache`).
//!  * Thickness. `Settings::zone_m`, 18.3 m for basalt (`ZONE_KAUAI_TYPICAL_M`), and at
//!    most the relief where `denude` is given it (Rempe & Dietrich 2014's
//!    Eq. 4 is the soil surface above the channel less the water table, so
//!    the zone is not thicker than the hillslope). Their Eq. 4
//!    (`rempe_dietrich_h_m`) is not the setting because its inputs are not in
//!    a column (a bedrock conductivity, a drainable porosity, a hillslope
//!    length, a soil diffusivity), and its answer swings from nothing to the
//!    whole relief across the conductivities the source allows (a test
//!    prints it). A zone thinner than twice `weather::SOIL_ZONE_M` (4 m: a
//!    land of a few metres of relief) is, in the column's own convention,
//!    open to the soil air instead of closed.
//!  * The equation. Maher & Chamberlain 2014 (Science 343, Eqs 1-3, SI S9-S12
//!    and S18; `maher.md`, `weathering-zone.md`): C = Ceq x / (1 + x), x =
//!    tau Dw / q, Dw = L phi Rn,max fw / Ceq, fw = 1 / (1 + m keff A Ts), and
//!    the flux is q C (their "C x q"); C0 = 0, which is their own for SiO2.
//!    tau is their scale factor e^2 as printed (the mineral residence time is
//!    Ts, in fw; Hakim et al. 2021 say Ibarra et al. 2016 take tau = 1, and
//!    the tests print both). m keff A is their 8.5e-5 per year at 15 C, the
//!    feldspars' of their column, scaled to the climate by the rock's own
//!    Rn,max(T) over Rn,max(15 C): their keff is in both Rn,max and fw. phi
//!    is their 0.175 and cancels (Rn,max is per fluid, L phi per bulk).
//!  * Ceq and Rn,max come from `weather.rs`'s DEEP column run on the zone's
//!    rock (the slab's crystalline phases) at the climate's temperature and
//!    soil-air CO2, below an inert 4 m spacer so that every layer is closed to
//!    CO2. Ceq: the cation equivalents (Na + K + 2 Ca + 2 Mg) per m3 of the
//!    water leaving a 10 yr column of the fresh rock (`CEQ_RESIDENCE_YR`; the
//!    DEEP column has no limit to read: its water keeps gaining solute as the
//!    carbon is spent and hydroxide carries the alkalinity, with a shoulder of
//!    3 to 4.5 eq/m3 at 3 to 10 yr, so the number is a judgment and a test
//!    prints the curve). Rn,max: what a 0.5 mm layer of the fresh rock gives
//!    per m3 of rock and year in fast (10 m/yr), rain-fed water, the limit of
//!    the thin layer: a thicker layer loads its water and raises its pH, and the
//!    acid-promoted rates fall (a test prints it).
//!  * The run. The zone's flux, q C, fixes how many cation equivalents leave
//!    the slab in the runoff over its ground-years (volume / E). The slab's
//!    crystalline phases are run as one zone of thickness L over volume / L of
//!    ground (the water per rock is q / E, as the soil's space-for-time) in the
//!    soil's adaptive steps (`zone_max_step_share`), each one
//!    `weather_column_with` call, until that many have left or the rock's
//!    residence L / E is up, whichever is first: the equation is a cap on what
//!    the column's kinetics and the rock's moles can give in the time the
//!    rock is there, and `Denuded::zone_target_eq` / `zone_eq` / `zone_short`
//!    say how often the cap or the kinetics bound. The glass, pore water and
//!    solutes of the slab are not the zone's: the glass goes on to the soil,
//!    where it dissolves as before. With the column's Ceq (4 to 6 eq/m3, a
//!    tenth of what a basalt river carries) the equation does not bind on a
//!    humid land: q Ceq is several times the rock's cations per year, so the
//!    zone gives what its rock and kinetics give in L / E, supply-limited, a
//!    flux the denudation sets and the climate hardly moves; only a Ceq a
//!    tenth of that (`zone_ceq_scale`, a sensitivity) makes the equation
//!    the limit (the tests print both).
//!  * The book. What the zone does goes through the same ledger: solutes,
//!    drawn CO2 and water, the slab's new secondary phases (kaolinite,
//!    goethite, the sinks' opal, smectite, calcite, Montmor-Ca and analcime)
//!    go into the same sums, so `before + drawn == after + solutes + residue`
//!    still. The soil then weathers what the zone left.
//!
//! The book. Per element, `before + drawn == after + solutes + residue`, where
//! `before` and `after` are the books of the stack, `drawn` is what the
//! reactions took from the rain and the air (the CO2, the O2, the water the
//! reactions used), `solutes` is what left in the runoff, and `residue` is
//! the eroded solids (`Denuded::eroded`). The runoff's own water is taken out
//! of both `drawn` and `solutes` (it came from the sea and goes back to it;
//! `water_mol` says how much), so a solute vector is the dissolved load and
//! the carbon of its bicarbonate. `Denuded::closes` holds the result.
//!
//! What is not here: the weathering of the stripped debris in transport (a
//! bare-rock land weathers nothing; `Settings::zone_min_m` is the knob for a
//! soil of at least a given thickness, West 2012's abstract having it vary
//! little with denudation), a zone under bare rock, the zone's glass (it
//! dissolves in the soil as before), the soil's water arriving in the zone
//! with its solutes (C0 of Maher & Chamberlain's Eq. S10 is 0, as theirs for
//! SiO2: soil and zone add, and their sum is not held under Ceq), a relief
//! that falls as the land is stripped (the caller gives the relief of the
//! epoch), and the soil's own moles (the soil in transit is part of the rock
//! below the stack's new top; `Denuded::soil_end_m` is its thickness, to be
//! given back as the next call's `soil_m`).

use super::climate::Thermostat;
use super::island::bulk_volume_m3;
use super::layer::{Book, Glass, Layer, LayerError, Origin};
use super::phase::{atomic_weight, formula, molar_mass, molar_volume, Phase};
use super::reaction::Aq;
use super::weather::{self, feed, maher_dw, maher_mixed, weather_column_with, ColumnModel, Setting, WeatherError, MAHER_TAU};
use crate::world::matter::{El, ELS, N_EL};
use libm::{exp, floor, log, log10, pow, sqrt};

// ---------------------------------------------------------------------------
// Sourced constants
// ---------------------------------------------------------------------------

/// Heimsath, Furbish & Dietrich 2005, Eq. (2), p. 950 (denudation.md 1.1):
/// the soil production under no cover, 88 +/- 6 m per million years.
pub const SOIL_P0_M_YR: f64 = 88.0e-6;
/// Heimsath et al. 2005, Eq. (2): the exponent is 0.017 +/- 0.001 per
/// centimetre of soil, 1.7 per metre; the depth scale is its inverse, m.
pub const SOIL_H0_M: f64 = 1.0 / 1.7;

/// Montgomery & Brandon 2002, Eq. (2) and its Fig. 4 caption (denudation.md
/// 3.1): the background denudation of a flat land (E0, "chemical
/// weathering", mean of the 35 largest basins), mm/yr.
pub const MB_E0_MM_YR: f64 = 0.01;
/// The rate constant K of Eq. (2), mm/yr per metre of relief.
pub const MB_K_MM_YR_PER_M: f64 = 2.5e-4;
/// The limiting relief Rc of Eq. (2), m.
pub const MB_RC_M: f64 = 1500.0;
/// The highest relief the law is evaluated at, m.
// judgment: 1400 m, the highest relief at which denudation.md 3.1 lists a
// value of Eq. (2) (2.7 mm/yr, "matching Fig. 4's rise"); the law runs to
// infinity at Rc = 1500 m, where hillslopes fail by landslides, and the
// source gives no value past 1400 m ("< 2 % of Earth's land mass has Rz >
// 1500 m", p. 487).
pub const MB_RELIEF_CAP_M: f64 = 1400.0;

/// The runoff exponents m of the erodibility K = K_ref (R / R_ref)^m the
/// sources give (erosion-climate.md):
/// Riebe et al. 2001 (3.5): 10Be erosion of Sierra granite "not correlated
/// with climate" over 200 to 1800 mm/yr, so m = 0.
pub const RUNOFF_EXP_RIEBE: f64 = 0.0;
/// Whipple & Tucker 1999 (1), mine from their Eq. (8b) with c = 1, b = 1/2,
/// a = 1: K ~ k_q^(2a(1-b)/3) = k_q^(1/3) (shear stress) ...
pub const RUNOFF_EXP_WHIPPLE_TUCKER_LOW: f64 = 1.0 / 3.0;
/// ... and Eq. (10a), unit stream power with a = 1: k_q^(a(1-b)) = k_q^(1/2)
/// (a = 3/2 shear stress gives the same 1/2; b = 0.4 to 0.6 gives 0.4 to 0.6).
pub const RUNOFF_EXP_WHIPPLE_TUCKER_HIGH: f64 = 0.5;
/// Ferrier et al. 2013 on Kauai's basalt: K ~ P^0.59 (n = 1), read only as
/// Perron 2017's Fig. 1 caption, which prints no uncertainty: SECONDARY.
pub const RUNOFF_EXP_FERRIER_KAUAI: f64 = 0.59;
/// Adams et al. 2020, Eq. (1c): K = Klp R^m, m = 1 (Bhutan, 0.72 to 5.9 m/yr).
pub const RUNOFF_EXP_ADAMS: f64 = 1.0;
/// DiBiase & Whipple 2011 (2.1): modelled erosion is "insensitive to increases
/// in runoff above 500 mm/yr" for much of the parameter space, m/yr.
pub const RUNOFF_SAT_DIBIASE_M_YR: f64 = 0.5;
/// The runoff at which the relief law's erodibility is taken as it is, m/yr.
// judgment: 0.25 m/yr, the global mean land runoff of Maher & Chamberlain
// (maher.md 3.4, "global mean runoff 250 mm/yr"; DiBiase & Whipple's San
// Gabriel mean is 280); no source states the runoff of Montgomery &
// Brandon's compilation.
pub const RUNOFF_REF_M_YR: f64 = 0.25;

/// Ahnert 1970, Fig. 3, p. 251 (denudation.md 3.2): d = 0.0001535 h -
/// 0.01088, d in mm/yr and h in m (the mean relief of 20 x 20 km squares),
/// r = 0.98 on 20 basins.
pub const AHNERT_MM_YR_PER_M: f64 = 0.0001535;
pub const AHNERT_INTERCEPT_MM_YR: f64 = 0.01088;

/// West, Galy & Bickle 2005 (denudation.md 2.1): the supply limit, Eq. (2),
/// p. 219: silicate cation denudation = A x total denudation, A = 0.08 +/-
/// 0.02, log-log slope 0.96 +/- 0.09.
pub const WEST_A: f64 = 0.08;
/// Eq. (7) and Table 4, p. 222, the fit with C = 0: K t/km2/yr, the erosion
/// exponent alpha, the runoff exponent beta, the activation energy kJ/mol,
/// and the reference temperature (11.1 C), denudation (412 t/km2/yr) and
/// runoff (1506 mm/yr).
pub const WEST_K: f64 = 2.82;
pub const WEST_ALPHA: f64 = 0.37;
pub const WEST_BETA: f64 = 0.73;
pub const WEST_EA_KJ_MOL: f64 = 63.0;
pub const WEST_T0_C: f64 = 11.1;
pub const WEST_EPS0: f64 = 412.0;
pub const WEST_GAMMA0: f64 = 1506.0;
/// The gas constant West prints (Table 3), J/(mol K).
pub const WEST_R: f64 = 8.3144;

/// The rock density of the unit conversions, g/cm3 (Dixon & von Blanckenburg
/// 2012, p. 602 note a: 2.6 g/cm3 by default; 1 mm/yr over 1 km2 is then 2600
/// t/km2/yr).
pub const ROCK_G_CM3: f64 = 2.6;

/// One standard atmosphere in bar (101325 Pa, exact by definition).
const ATM_BAR: f64 = 1.01325;

/// The most water, in moles, one soil's whole run may pass through the ledger
/// (a slab needing more is cut into identical soils).
// judgment: 2e18, under a quarter of an i64, so the ledger's sums and its
// steps' rounding never come near the integer's end.
const MAX_WATER_MOL: f64 = 2.0e18;

// ---------------------------------------------------------------------------
// The weathering zone: sourced constants (weathering-zone.md)
// ---------------------------------------------------------------------------

/// The thickness of the weathered basalt mantle of eastern Kauai, "commonly
/// about 60 feet thick" (Patterson 1971, USGS PP 656, p. 4; weathering-zone.md
/// 3.2), m (60 x 0.3048).
pub const ZONE_KAUAI_TYPICAL_M: f64 = 60.0 * 0.3048;
/// The same mantle's greatest thickness, "as much as 125 feet" (ibid.), m.
pub const ZONE_KAUAI_MAX_M: f64 = 125.0 * 0.3048;
/// The effective porosity of Maher & Chamberlain's reactive-transport column
/// (2014 SI Table S1: "0.175 in RTM"), used for the fluid volume of Rn,max and
/// for the reactive flowpath length L phi. The two cancel in Dw = L phi Rn,max
/// fw / Ceq (Rn,max is per fluid volume), so the value does not move a result.
pub const MC_PHI: f64 = 0.175;
/// m keff A of Maher & Chamberlain's Eq. (2) (SI p. 8 and Table S1: "8.5 x
/// 10^-5 g/g/yr"), 1/yr: the share of the fresh reactive mineral that
/// dissolves per year, at the 15 C of their rate constant. It is the feldspars
/// of their granite column (17.8 wt% K-feldspar, 18.2 wt% An20 plagioclase);
/// no source gives the number for basalt.
pub const MC_MKEFFA_PER_YR: f64 = 8.5e-5;
/// The temperature of their rate constant (15 C), K, and the activation energy
/// their SI S4 (Eq. S23) gives keff, J/mol (38 kJ/mol): the zone does not use
/// the energy (see `zone_flux`), only the reference temperature.
pub const MC_T_REF_K: f64 = 288.15;
pub const MC_EA_J_MOL: f64 = 38.0e3;
/// Density of the water, kg/m3 (`weather.rs`'s own 1000).
const RHO_W: f64 = 1000.0;
/// The reference column the zone's Ceq is read from: a column of the fresh
/// rock under an inert spacer whose pore water takes this long to cross it
/// (`phi x depth / runoff`), years, in `CEQ_LAYERS` equal layers.
// judgment: 10 yr. The DEEP column has no thermodynamic limit to read: its
// water keeps gaining solute with its residence time (a test prints the
// curve: a shoulder of about 3 to 4.5 eq/m3 at 3 to 10 yr, then a rise as t^0.4
// to t^0.9 to tens of eq/m3 at pH 12 as the closed water's carbon is spent and
// hydroxide carries the alkalinity). Ten years is the longest fluid residence
// time of the field data Maher fits (Maher 2010 abstract: 5 days to 10 yr);
// 3 yr and 30 yr give 3.3 and 8.5 eq/m3 (16 C, 1 % CO2).
const CEQ_RESIDENCE_YR: f64 = 10.0;
const CEQ_LAYERS: usize = 10;
/// The runoff of the reference column, m/yr (only the residence time matters).
const CEQ_RUNOFF_M_YR: f64 = 1.0;
/// The Rn,max probe: a layer of the fresh rock this thick, m, under rain-fed
/// water at this runoff, m/yr, under an inert spacer of `PROBE_SPACER_M`.
// judgment: 0.5 mm at 10 m/yr. The rock's own rate falls as its water's pH
// climbs (the acid-promoted rates of Palandri & Kharaka), so the rate per
// volume depends on how much water load the layer is allowed to make (a
// test prints it for 0.5 mm to 4 m): the far-from-equilibrium rate Rn,max is
// the limit of a thin layer in fast water, whose pH is the rain's.
const PROBE_M: f64 = 5.0e-4;
const PROBE_RUNOFF_M_YR: f64 = 10.0;
/// The inert goethite layer above the probe: the DEEP column's layers are
/// closed to CO2 only below `weather::SOIL_ZONE_M` (mid-depth), so the probe
/// layer is put under a spacer of this thickness, m.
const PROBE_SPACER_M: f64 = 4.0;
/// The footprint of every probe column, m2.
const PROBE_AREA_M2: f64 = 1.0e6;

// ---------------------------------------------------------------------------
// Judgments
// ---------------------------------------------------------------------------

/// Which relief law gives the denudation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReliefLaw {
    /// Montgomery & Brandon 2002 Eq. (2), the law fitted to tectonically
    /// active and quiet ranges alike.
    MontgomeryBrandon,
    /// Ahnert 1970, a lower limit in active ranges (Montgomery & Brandon
    /// p. 485), fitted to mid-latitude basins.
    Ahnert,
}

/// What the denudation runs under that no source gives.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub law: ReliefLaw,
    /// The column the soil is weathered in.
    // judgment: `DEEP`, as the realm's rain runs it.
    pub model: ColumnModel,
    /// The most of a phase's initial moles one step may consume.
    // judgment: 5 %. Explicit steps of a first-order loss are good to about a
    // fiftieth of a phase's own stock at this size (a test prints the
    // convergence against 1 %).
    pub max_step_share: f64,
    /// The first step of a soil's run, years, and the shortest.
    // judgment: 10 yr, 1 yr. The box is quasi-steady and wants its pore water
    // flushed many times in a step (weather.rs): water residence in a half-
    // metre soil is 0.03 yr at 1.6 m/yr and 1 to 3 yr at 0.05 m/yr.
    pub first_step_years: f64,
    pub min_step_years: f64,
    /// Steps of one soil's run before the rest of it is taken in one.
    // judgment: 600.
    pub max_steps: u32,
    /// The thinnest weathering zone, m: a soil thinner than this is weathered
    /// as if it were this thick (0 = the soil production function alone: a
    /// land eroding faster than 88 m/Myr is bare).
    // judgment: 0.
    pub zone_min_m: f64,
    /// The runoff exponent m of the erodibility (the module doc's climate
    /// paragraph): the relief term of the law is multiplied by
    /// (min(R, `runoff_sat_m_yr`) / `runoff_ref_m_yr`)^m. 0 is the relief
    /// law alone.
    // judgment: 0.59 (`RUNOFF_EXP_FERRIER_KAUAI`): Kauai is basalt and the
    // only source here that fits rain to the erodibility of a basalt land;
    // secondary (Perron 2017's caption). The range the sources allow is 0
    // (Riebe) to 1 (Adams).
    pub runoff_exponent: f64,
    /// The runoff at which the erodibility is the relief law's, m/yr.
    // judgment: `RUNOFF_REF_M_YR`.
    pub runoff_ref_m_yr: f64,
    /// The runoff above which the erodibility stops rising, m/yr (infinite:
    /// never).
    // judgment: never. DiBiase & Whipple's 0.5 m/yr (`RUNOFF_SAT_DIBIASE_M_YR`)
    // is a model result for a stochastic discharge over a threshold; Kauai's
    // basalt (to 9.5 m/yr) and Bhutan (to 5.9) show a power law without it.
    pub runoff_sat_m_yr: f64,
    /// Whether the factor also multiplies the background E0 (Ahnert's
    /// intercept): the whole law instead of its relief term.
    // judgment: no. Montgomery & Brandon's E0 is the chemical denudation of
    // the flat land, not stream-power incision, and the sources give the
    // exponent for the incision coefficient K only. A test prints the whole-law
    // variant.
    pub runoff_scales_background: bool,
    /// The thickness L of the weathering zone under the soil, m (0: no zone,
    /// the soil alone). The module doc's zone paragraph says what the zone is
    /// and why L is a number and not Rempe & Dietrich's Eq. (4).
    // judgment: 0, off. A caller that wants the zone sets
    // `ZONE_KAUAI_TYPICAL_M` (18.3 m, the Kauai basalt mantle; the sourced
    // range is 2 m, Virginia diabase, to tens of m and 38 m, Kauai's greatest);
    // `rempe_dietrich_h_m` is Eq. (4) for a caller that has its inputs (a
    // conductivity, a drainable porosity, a hillslope length). Off because it
    // moves every number the realm's runs and gates print and the realm run
    // does not fit its time with it: seed 22's N = 8 realm on 32 threads (the
    // machine shared with other jobs) took 120 to 130 s with the soil alone,
    // about 1700 s extrapolated from N = 16 (437 s against 46 s) with the zone
    // run slab by slab, and 286 s with the zone's cache (2 050 reaction paths of
    // 36 steps, 1.4 s each: the cost is now the number of distinct rocks times
    // 24 epochs' climates, not the slabs). The realm sets its own `denude`
    // settings (`realm::Settings::denude`, `zone_m: 0.0`), so it stays off there
    // until the realm's own time allows it.
    pub zone_m: f64,
    /// Maher & Chamberlain's m keff A at their 15 C, 1/yr (their Eq. 2), the
    /// share of the fresh reactive rock the zone dissolves per year: fw = 1 /
    /// (1 + m keff A Ts) for a mineral residence time Ts = L / E.
    // judgment: `MC_MKEFFA_PER_YR`, their granite feldspars' value; no source
    // gives one for basalt. Where fw is far under 1 (a long Ts) the zone is
    // supply-limited and Dw does not depend on this number.
    pub zone_mkeffa_per_yr: f64,
    /// The scale factor tau of their Eq. (3), x = tau Dw / q.
    // judgment: none; `weather::MAHER_TAU` = e^2, as printed.
    pub zone_tau: f64,
    /// The pore-water residence time of the reference column whose water is the
    /// zone's Ceq, yr.
    // judgment: `CEQ_RESIDENCE_YR`.
    pub zone_ceq_residence_yr: f64,
    /// The most of a phase's moles one step of the zone's run may consume (the
    /// soil's is `max_step_share`).
    // judgment: 25 %. The zone's amount is set by the equation, not by the
    // integration; the steps only walk the rock down the reaction path to it,
    // and a closed layer's step costs ten to thirty times a soil's. A test
    // prints 5 %, 10 % and 25 % (the cations and CO2 agree within a few percent).
    pub zone_max_step_share: f64,
    /// A factor on the zone's Ceq, 1 as the column gives it. A SENSITIVITY,
    /// not a sourced number: the test of how low the equilibrium would have
    /// to be for the equation to bring the chemostasis of the field data.
    // judgment: 1.
    pub zone_ceq_scale: f64,
    /// Whether the zone's numbers come from the process-wide cache (module doc,
    /// "The zone's cache"): Ceq and Rn,max and the zone's reaction path by
    /// rock and climate, shared by every slab and every thread. Off, every slab
    /// is probed and run on its own, as before the cache (the reference the
    /// tests compare it with).
    // judgment: on. The cache's tolerance is the key's (the module doc says
    // what it is) and a test prints the difference from the uncached run.
    pub zone_cache: bool,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            law: ReliefLaw::MontgomeryBrandon,
            model: ColumnModel::DEEP,
            max_step_share: 0.05,
            first_step_years: 10.0,
            min_step_years: 1.0,
            max_steps: 600,
            zone_min_m: 0.0,
            runoff_exponent: RUNOFF_EXP_FERRIER_KAUAI,
            runoff_ref_m_yr: RUNOFF_REF_M_YR,
            runoff_sat_m_yr: f64::INFINITY,
            runoff_scales_background: false,
            zone_m: 0.0,
            zone_mkeffa_per_yr: MC_MKEFFA_PER_YR,
            zone_tau: MAHER_TAU,
            zone_ceq_residence_yr: CEQ_RESIDENCE_YR,
            zone_max_step_share: 0.25,
            zone_ceq_scale: 1.0,
            zone_cache: true,
        }
    }
}

/// Cuozzo et al. 2020 (GCA 278: 244-260; `climate-zones.md` 6.1): in the ice
/// and salt rich permafrost of Beacon Valley "substantial chemical weathering
/// occurs at subzero temperatures"; where the ground stays above -21 C the
/// modelled unfrozen water is up to 4.0 percent of the ice content and up to
/// 60 percent of the soluble Mg is from the dolerite's weathering (sec. 4.4,
/// p. 249); below -21 C the unfrozen water is under 2.0 percent and 5 percent
/// of the Mg is dolerite's; "regions ... modeled to have no unfrozen water
/// show little or no evidence of chemical weathering". West, Galy & Bickle
/// 2005 (Table 2, p. 217: catchments at mean annual -4.0 and -4.6 C, in a thaw
/// season, still make 0.25 and 0.99 t/km2/yr of silicate cations) and Torres
/// et al. 2017 (glacierized catchments: the flux does not fall to zero under
/// ice) agree that the cold land does not weather nothing.
pub const COLD_UNFROZEN_SHARE: f64 = 0.04;
pub const COLD_UNFROZEN_SHARE_DEEP: f64 = 0.02;
/// The ground temperature, K, below which the second of them holds (-21 C).
pub const COLD_DEEP_K: f64 = 252.15;
/// The freezing point, K.
pub const FREEZE_K: f64 = 273.15;

/// The air and water on the land: a YEAR of it, not one temperature.
///
/// A land above freezing for part of the year weathers in that part
/// (`warm_frac`, at the mean temperature of that season, `t_k`: the kinetics
/// are Arrhenius, so they run at the warm season's, not the annual mean) and
/// below freezing only as far as brine films and unfrozen water carry it
/// (`cold_share`, at the mean temperature of the frozen season, `t_cold_k`).
/// There is no gate at one global mean; `climate.rs` gives the global mean and
/// `zones.rs` spreads it over latitude and season.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Climate {
    /// The temperature the weathering runs at: the mean of the part of the year
    /// that is above freezing, K (the weathering box runs 273 to 373 K, so
    /// a year with no warm season has 273.15, the box's floor, here and
    /// weathers only by `cold_share`).
    pub t_k: f64,
    /// Runoff, m/yr (the year's, whatever part of it the thaw carries).
    pub runoff_m_yr: f64,
    /// The CO2 of the soil air, atm.
    pub p_co2_atm: f64,
    /// The share of the year above freezing, 0 to 1.
    pub warm_frac: f64,
    /// The mean temperature of the frozen part of the year, K (not read when
    /// the whole year is warm).
    pub t_cold_k: f64,
}

impl Climate {
    /// A land held at one temperature all year (the climate before the zones):
    /// at or above freezing it is warm all year at `t_k`; below it, frozen all
    /// year at `t_k`.
    pub fn steady(t_k: f64, runoff_m_yr: f64, p_co2_atm: f64) -> Climate {
        if t_k >= FREEZE_K {
            Climate { t_k, runoff_m_yr, p_co2_atm, warm_frac: 1.0, t_cold_k: 0.0 }
        } else {
            Climate { t_k: FREEZE_K, runoff_m_yr, p_co2_atm, warm_frac: 0.0, t_cold_k: t_k }
        }
    }

    /// A land's year from its zone (`zones::Column`): the share of the year
    /// above freezing, the mean temperature of that season and of the rest.
    pub fn seasonal(warm_frac: f64, warm_mean_k: f64, cold_mean_k: f64, runoff_m_yr: f64, p_co2_atm: f64) -> Climate {
        let warm_frac = warm_frac.clamp(0.0, 1.0);
        Climate { t_k: warm_mean_k.max(FREEZE_K), runoff_m_yr, p_co2_atm, warm_frac, t_cold_k: cold_mean_k }
    }

    /// The thermostat's global mean as one steady temperature, with a runoff,
    /// and the soil air's excess over the free air's
    /// (`realm::Settings::soil_excess_atm`).
    pub fn of_thermostat(th: &Thermostat, runoff_m_yr: f64, soil_excess_atm: f64) -> Climate {
        Climate::steady(th.surface_k(), runoff_m_yr, th.p_co2_bar() / ATM_BAR + soil_excess_atm)
    }

    /// The weathering of the frozen part of the year as a share of the same
    /// time at the warm season's rate: the unfrozen water (`COLD_UNFROZEN_SHARE`
    /// of the ice, 2 percent below -21 C) times the Arrhenius fall of the rate
    /// from the warm season's temperature to the frozen season's, at West et
    /// al.'s 63 kJ/mol. judgment: that the unfrozen water's share of the
    /// ice is the share of the time's weathering that goes on (the sources
    /// give the water and the dissolution, not their product), and the cold
    /// season's mean as the temperature of all of it.
    pub fn cold_share(&self) -> f64 {
        if self.warm_frac >= 1.0 || !(self.t_cold_k > 0.0) || self.t_cold_k >= FREEZE_K {
            return 0.0;
        }
        let theta = if self.t_cold_k >= COLD_DEEP_K { COLD_UNFROZEN_SHARE } else { COLD_UNFROZEN_SHARE_DEEP };
        let arrhenius = exp(-(WEST_EA_KJ_MOL * 1e3 / WEST_R) * (1.0 / self.t_cold_k - 1.0 / self.t_k)).min(1.0);
        theta * arrhenius
    }

    /// The share of the year the land's weathering runs, in years of the warm
    /// season's rate: the warm part and the frozen part's `cold_share`.
    pub fn wet_share(&self) -> f64 {
        self.warm_frac + (1.0 - self.warm_frac) * self.cold_share()
    }
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DenudeError {
    /// An input outside its range; the string says which.
    Setting(&'static str),
    Layer(LayerError),
    Weather(WeatherError),
    /// A mole count would leave its integer type.
    Overflow(&'static str),
}

impl std::fmt::Display for DenudeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DenudeError::Setting(s) => write!(f, "bad denudation setting: {s}"),
            DenudeError::Layer(e) => write!(f, "invalid layer: {e}"),
            DenudeError::Weather(e) => write!(f, "weathering refused: {e}"),
            DenudeError::Overflow(s) => write!(f, "integer overflow in {s}"),
        }
    }
}

impl std::error::Error for DenudeError {}

impl From<LayerError> for DenudeError {
    fn from(e: LayerError) -> DenudeError {
        DenudeError::Layer(e)
    }
}

// ---------------------------------------------------------------------------
// The laws
// ---------------------------------------------------------------------------

/// Denudation from mean local relief, Montgomery & Brandon 2002 Eq. (2), in
/// mm/yr for a relief in m. The relief is held to `MB_RELIEF_CAP_M`.
pub fn montgomery_brandon_mm_yr(relief_m: f64) -> f64 {
    let r = relief_m.clamp(0.0, MB_RELIEF_CAP_M);
    let x = r / MB_RC_M;
    MB_E0_MM_YR + MB_K_MM_YR_PER_M * r / (1.0 - x * x)
}

/// Denudation from mean local relief, Ahnert 1970 Fig. 3, mm/yr for a relief
/// in m; nothing below the relief where the fitted line crosses zero (70.9 m).
pub fn ahnert_mm_yr(relief_m: f64) -> f64 {
    (AHNERT_MM_YR_PER_M * relief_m - AHNERT_INTERCEPT_MM_YR).max(0.0)
}

/// The denudation of a land, m/yr, by `law`.
pub fn denudation_m_yr(law: ReliefLaw, relief_m: f64) -> f64 {
    1e-3 * match law {
        ReliefLaw::MontgomeryBrandon => montgomery_brandon_mm_yr(relief_m),
        ReliefLaw::Ahnert => ahnert_mm_yr(relief_m),
    }
}

/// The factor on the relief term of the denudation for a runoff, from the
/// stream-power erodibility: (min(R, R_sat) / R_ref)^m (module doc). 1 at
/// R_ref, 1 at any runoff for m = 0.
pub fn runoff_factor(set: &Settings, runoff_m_yr: f64) -> f64 {
    let q = runoff_m_yr.max(0.0).min(set.runoff_sat_m_yr);
    pow(q / set.runoff_ref_m_yr, set.runoff_exponent)
}

/// The denudation of a land of `relief_m` under a runoff, m/yr, by the relief
/// law of `set` with its relief term scaled by `runoff_factor` (Ahnert's
/// intercept, like Montgomery & Brandon's E0, is not).
pub fn denudation_in_climate_m_yr(set: &Settings, relief_m: f64, runoff_m_yr: f64) -> f64 {
    let f = runoff_factor(set, runoff_m_yr);
    1e-3 * match set.law {
        ReliefLaw::MontgomeryBrandon => {
            let r = relief_m.clamp(0.0, MB_RELIEF_CAP_M);
            let x = r / MB_RC_M;
            let e0 = if set.runoff_scales_background { f * MB_E0_MM_YR } else { MB_E0_MM_YR };
            e0 + f * MB_K_MM_YR_PER_M * r / (1.0 - x * x)
        }
        ReliefLaw::Ahnert if set.runoff_scales_background => f * (AHNERT_MM_YR_PER_M * relief_m - AHNERT_INTERCEPT_MM_YR).max(0.0),
        ReliefLaw::Ahnert => (f * AHNERT_MM_YR_PER_M * relief_m - AHNERT_INTERCEPT_MM_YR).max(0.0),
    }
}

/// Soil production under `h_m` metres of soil, m/yr (Heimsath et al. 2005).
pub fn soil_production_m_yr(h_m: f64) -> f64 {
    SOIL_P0_M_YR * exp(-h_m.max(0.0) / SOIL_H0_M)
}

/// The steady soil under a denudation of `e_m_yr`: production equals it.
/// Zero for a denudation at or above the production under no cover.
pub fn steady_soil_m(e_m_yr: f64) -> f64 {
    if e_m_yr >= SOIL_P0_M_YR {
        0.0
    } else if e_m_yr > 0.0 {
        SOIL_H0_M * log(SOIL_P0_M_YR / e_m_yr)
    } else {
        f64::INFINITY
    }
}

/// The soil `years` on, from `h0_m`, under a constant denudation: the exact
/// solution of dh/dt = P(h) - E (module doc).
pub fn soil_after_m(h0_m: f64, e_m_yr: f64, years: f64) -> f64 {
    if !(e_m_yr > 0.0) {
        // No denudation: dh/dt = P(h), and exp(h/h0) grows linearly in time.
        let u = exp(h0_m / SOIL_H0_M) + SOIL_P0_M_YR / SOIL_H0_M * years;
        return SOIL_H0_M * log(u);
    }
    let u_ss = SOIL_P0_M_YR / e_m_yr;
    let u0 = exp(h0_m.max(0.0) / SOIL_H0_M);
    let u = u_ss + (u0 - u_ss) * exp(-e_m_yr * years / SOIL_H0_M);
    SOIL_H0_M * log(u.max(1.0))
}

/// West et al.'s kinetic law, Eq. (7) with Table 4's C = 0 fit: the silicate
/// cation denudation rate, t/km2/yr, of a total denudation `eps` (t/km2/yr),
/// runoff (mm/yr) and temperature (C). (1 + d eps / eps0 is taken as
/// eps / eps0, as the source's own arithmetic does: denudation.md 2.1.)
pub fn west_kinetic_t_km2_yr(eps: f64, runoff_mm_yr: f64, t_c: f64) -> f64 {
    let t = t_c + 273.15;
    let t0 = WEST_T0_C + 273.15;
    WEST_K
        * pow(eps / WEST_EPS0, WEST_ALPHA)
        * pow(runoff_mm_yr / WEST_GAMMA0, WEST_BETA)
        * exp(-(WEST_EA_KJ_MOL * 1e3 / WEST_R) * (1.0 / t - 1.0 / t0))
}

/// The denudation, t/km2/yr, at which West's supply limit (Eq. 2, A eps) and
/// kinetic law cross at the reference runoff and temperature: "about 8" (the
/// source's own arithmetic, denudation.md 2.1).
pub fn west_crossing_t_km2_yr() -> f64 {
    pow(WEST_K / (WEST_A * pow(WEST_EPS0, WEST_ALPHA)), 1.0 / (1.0 - WEST_ALPHA))
}

/// West, Galy & Bickle 2005's silicate cation denudation rate, t/km2/yr, for
/// a total denudation `eps`, runoff (mm/yr) and temperature (C): the supply
/// limit (Eq. 2, A eps) below the crossing denudation and the kinetic law
/// (`west_kinetic_t_km2_yr`) above it. The paper prints no combined equation
/// ("two fields", p. 222: "kinetic at most erosion rates but transport limited
/// at very low erosion rates"); the join at the crossing of the reference
/// climate is this function's judgment. Returns the rate and whether the
/// kinetic limb is the one used.
pub fn west_scdr_t_km2_yr(eps: f64, runoff_mm_yr: f64, t_c: f64) -> (f64, bool) {
    if eps < west_crossing_t_km2_yr() {
        (WEST_A * eps, false)
    } else {
        (west_kinetic_t_km2_yr(eps, runoff_mm_yr, t_c), true)
    }
}

/// Ferrier, Riebe & Hahm 2016, Eq. (4): the chemical depletion fraction
/// CDF = a S^b of a supply S (denudation) with the coefficient `a`;
/// b = 0 is the supply limit and b = -1 the kinetic limit.
pub fn ferrier_cdf(a: f64, supply: f64, b: f64) -> f64 {
    a * pow(supply, b)
}

/// Dessert et al. 2003 Eq. (2): the CO2 a basalt land consumes, mol/km2/yr,
/// for a runoff in mm/yr and a temperature in C.
pub fn dessert_co2_mol_km2_yr(runoff_mm_yr: f64, t_c: f64) -> f64 {
    runoff_mm_yr * 323.44 * exp(0.0642 * t_c)
}

// ---------------------------------------------------------------------------
// The result
// ---------------------------------------------------------------------------

/// What an epoch of denudation did to a column.
#[derive(Clone, Debug)]
pub struct Denuded {
    /// The denudation, m/yr, and the thickness of stack the epoch asked for
    /// (E x years) and took (the stack may run out), m.
    pub e_m_yr: f64,
    pub wanted_m: f64,
    pub stripped_m: f64,
    /// The most that whole-mole cutting can have left of `wanted_m` uncut, m, summed over the cuts of the strip (`carve_slack_m`): a strip that is short of what
    /// was asked by no more than this and the float tolerance was not short of rock (`strip_is_short`).
    pub cut_slack_m: f64,
    /// The soil at the start and end of the epoch, m, and the longest and
    /// shortest residence of rock in it over the epoch's windows, years.
    pub soil_start_m: f64,
    pub soil_end_m: f64,
    pub residence_years: (f64, f64),
    /// What left in the runoff, element moles (net of the runoff's own
    /// water; the carbon of the bicarbonate is in it).
    pub solute_moles: [i128; N_EL],
    /// What the reactions took from the rain and the air, element moles (net
    /// of the runoff's own water).
    pub drawn_moles: [i128; N_EL],
    /// The eroded solids, element moles: the book of `eroded`.
    pub residue_moles: [i128; N_EL],
    /// The eroded solids as layers, top first, one per slab stripped: the
    /// weathered rock with its secondary phases, plus the slab's glass (what
    /// the soil left of it), pore water and solutes as they were.
    /// `Origin::Residual`.
    pub eroded: Vec<Layer>,
    /// CO2 the reactions took from the water (`Export::co2_consumed`), mol,
    /// and the HCO3- (alkalinity) the runoff carried, mol.
    pub co2_consumed_mol: i128,
    pub hco3_mol: i128,
    /// Water through the soil, mol.
    pub water_mol: i128,
    /// Solid mass of the weathered part of the slabs (crystalline phases and
    /// glass) before and after, g (pore water and solutes excluded).
    pub solid_mass_before_g: f64,
    pub solid_mass_after_g: f64,
    /// Soils run, and steps taken (the zone's runs' too).
    pub soils: u32,
    pub steps: u32,
    /// The weathering zone's part of the above (module doc): the Maher &
    /// Chamberlain numbers of the last slab it ran on (`None`: no zone ran),
    /// the cation equivalents (Na + K + 2 Ca + 2 Mg) the equation asked for
    /// and the runs delivered, the CO2 its reactions took, the runs, and the
    /// runs that fell short of the equation for want of rock or of time (the
    /// kinetics of the column over the rock's residence in the zone).
    pub zone: Option<ZoneFlux>,
    pub zone_target_eq: f64,
    pub zone_eq: f64,
    pub zone_co2_mol: i128,
    pub zone_runs: u32,
    pub zone_short: u32,
    /// `before + drawn == after + solutes + residue`, per element: `Ok`, or
    /// the per-element difference (before + drawn) - (after + solutes +
    /// residue).
    pub closes: Result<(), [i128; N_EL]>,
}

impl Denuded {
    /// Mass of the dissolved Ca, Mg, Na and K, tonnes (West's silicate
    /// cation denudation, as the ions: `weather::Export::cation_mass_g`).
    pub fn cation_mass_t(&self) -> f64 {
        let mut g = 0.0;
        for e in [El::Ca, El::Mg, El::Na, El::K] {
            g += self.solute_moles[e as usize] as f64 * atomic_weight(e).expect("a read atomic weight");
        }
        g / 1e6
    }

    /// Mass of the rock that went into solution, tonnes, as oxides: the
    /// dissolved elements other than H, O, C and N written as the oxides
    /// `Layer::oxides_wet` reports (Dixon & von Blanckenburg's W is a mass
    /// loss of the rock).
    pub fn dissolved_rock_t(&self) -> f64 {
        let mut l = Layer::new(Origin::Residual, 0);
        for (i, &n) in self.solute_moles.iter().enumerate() {
            if matches!(ELS[i], El::H | El::O | El::C | El::N) {
                continue;
            }
            l.solutes[i] = i64::try_from(n.max(0)).unwrap_or(i64::MAX);
        }
        let pct: f64 = l.oxides_wet().0.iter().sum();
        pct / 100.0 * l.mass_g() / 1e6
    }

    /// The mass the stripped crystalline rock lost, as a share of its mass:
    /// the chemical depletion fraction when the rock's Al is conserved (the
    /// ledger keeps all of it in the solids: Al in the soil, [Al]rock /
    /// [Al]soil = m_soil / m_rock).
    pub fn cdf(&self) -> f64 {
        if self.solid_mass_before_g > 0.0 {
            (1.0 - self.solid_mass_after_g / self.solid_mass_before_g).max(0.0)
        } else {
            0.0
        }
    }

    /// The denudation as a mass flux, t/km2/yr, at `ROCK_G_CM3`.
    pub fn denudation_t_km2_yr(&self) -> f64 {
        self.e_m_yr * ROCK_G_CM3 * 1e6
    }
}

// ---------------------------------------------------------------------------
// The weathering zone
// ---------------------------------------------------------------------------

/// Rempe & Dietrich 2014, PNAS 111: 6576-6581, Eq. (4) (weathering-zone.md
/// 2.1): the thickness, m, of the weathered zone (soil included) at distance
/// `x` from the divide of a steady soil-mantled hillslope of length `l` (m) whose
/// channel incises at `co` (m/yr, = uplift = denudation), soil diffusivity `d`
/// (m2/yr), bulk density ratio weathered rock over soil `rho_ratio`, drainable
/// porosity `phi` and saturated conductivity of the FRESH bedrock `k` (m/yr):
/// H = (rho_r/rho_s)(Co/2D)(L^2 - x^2) - sqrt((phi Co/K)(L^2 - x^2)). The first
/// term is the soil surface above the channel (Eq. 1), the second the top of
/// the undrained fresh bedrock (Eq. 3).
///
/// Its inputs are not in a column of the realm (no conductivity, no drainable
/// porosity, no hillslope length), and the result swings from the relief to
/// nothing across the conductivities the source allows (fresh bedrock stays above
/// the channel only for K/phi between about 1e-13 and 1e-8 m/s), so `Settings`
/// takes a thickness (`zone_m`) and the relief of the land as its bound
/// (`zone_thickness_m`).
pub fn rempe_dietrich_h_m(rho_ratio: f64, co: f64, d: f64, l: f64, x: f64, phi: f64, k: f64) -> f64 {
    let r = (l * l - x * x).max(0.0);
    rho_ratio * (co / (2.0 * d)) * r - sqrt(phi * co / k * r)
}

/// Rempe & Dietrich Eq. (6): the residence time of rock in the weathered
/// zone at the divide, yr, T = H0 / Co = (rho_r/rho_s) L^2 / (2 D) - L
/// sqrt(phi / (Co K)).
pub fn rempe_dietrich_residence_yr(rho_ratio: f64, co: f64, d: f64, l: f64, phi: f64, k: f64) -> f64 {
    rho_ratio * l * l / (2.0 * d) - l * sqrt(phi / (co * k))
}

/// The thickness of the weathering zone of a land, m: `Settings::zone_m`,
/// and never more than the relief when it is known. Eq. (4) above is the
/// soil surface's height above the channel less the water table's, so the zone
/// is never thicker than the hillslope relief; St. Clair et al. 2015 (weathering-
/// zone.md 2.3) find a weathered zone "with a thickness comparable to the
/// topographic relief".
pub fn zone_thickness_m(set: &Settings, relief_m: Option<f64>) -> f64 {
    let l = set.zone_m.max(0.0);
    match relief_m {
        Some(r) => l.min(r.max(0.0)),
        None => l,
    }
}

/// Volume of a mole of a phase, cm3 (a phase without one by mass over the
/// 2.6 g/cm3 `island::bulk_volume_m3` gives it).
fn vol_cm3_per_mol(p: Phase) -> f64 {
    molar_volume(p).unwrap_or_else(|| molar_mass(p) / 2.6)
}

/// A layer of the phases in the volume shares `parts` (any scale), `thick_m`
/// thick over `PROBE_AREA_M2`, whole moles.
pub fn probe_layer(parts: &[(Phase, f64)], pm: u16, grain: i8, thick_m: f64) -> Result<Layer, DenudeError> {
    let mut l = Layer::new(Origin::Intruded, 0).with_texture(pm, grain);
    let total: f64 = parts.iter().map(|x| x.1).sum();
    let solid_cm3 = thick_m * PROBE_AREA_M2 * 1.0e6 * f64::from(1000 - pm.min(999)) / 1000.0;
    for &(p, f) in parts {
        let n = floor(solid_cm3 * f / total / vol_cm3_per_mol(p) + 0.5) as i64;
        l.add(p, n)?;
    }
    Ok(l)
}

/// What the zone's equation takes from a rock and a climate (the cache key):
/// the crystalline phases' volume shares in ten-thousandths, the texture, the
/// temperature in hundredths of a kelvin, the log of the soil air's CO2 in
/// thousandths, and the reference column's residence time in hundredths of a
/// year. The probes
/// are built from these numbers alone, so a result is the key's.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ZoneKey {
    pub phases: Vec<(Phase, u32)>,
    pub pm: u16,
    pub grain: i8,
    pub t_cs: i32,
    pub log_p_m: i32,
    pub res_cyr: i32,
}

impl ZoneKey {
    /// The key of a layer's crystalline rock at a climate (its glass, pore
    /// water and solutes are not the zone's rock); `None` for a layer with no
    /// crystalline phase.
    pub fn of(rock: &Layer, t_k: f64, p_co2_atm: f64, set: &Settings) -> Option<ZoneKey> {
        let vols: Vec<(Phase, f64)> = rock.phases.iter().filter(|x| x.1 > 0).map(|&(p, n)| (p, n as f64 * vol_cm3_per_mol(p))).collect();
        let tot: f64 = vols.iter().map(|x| x.1).sum();
        if !(tot > 0.0) || !(p_co2_atm > 0.0) {
            return None;
        }
        let phases: Vec<(Phase, u32)> = vols.iter().map(|&(p, v)| (p, floor(v / tot * 1.0e4 + 0.5) as u32)).filter(|x| x.1 > 0).collect();
        if phases.is_empty() {
            return None;
        }
        Some(ZoneKey {
            phases,
            pm: rock.porosity_pm,
            grain: rock.grain_log2_um,
            t_cs: floor(t_k * 100.0 + 0.5) as i32,
            log_p_m: floor(log10(p_co2_atm) * 1000.0 + 0.5) as i32,
            res_cyr: floor(set.zone_ceq_residence_yr * 100.0 + 0.5) as i32,
        })
    }

    pub fn shares(&self) -> Vec<(Phase, f64)> {
        self.phases.iter().map(|&(p, f)| (p, f64::from(f))).collect()
    }
}

/// The two numbers the kinetic column gives the zone's equation, for one rock
/// at one climate (module doc, "the zone's numbers").
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZoneState {
    /// Ceq: cation equivalents (Na + K + 2 Ca + 2 Mg) per m3 of water leaving
    /// the bottom of a reference column of the fresh rock, eq/m3, and the
    /// activity pH of that water.
    pub ceq_eq_m3: f64,
    pub ph_deep: f64,
    /// The cation equivalents the fresh rock gives per m3 of BULK rock and year
    /// far from equilibrium, eq/m3/yr (Rn,max is this over the fluid's share of
    /// the volume, `MC_PHI`), at the climate's temperature and at Maher &
    /// Chamberlain's 15 C, and what share of Ceq the probe's water carried.
    pub rate_bulk_eq_m3_yr: f64,
    pub rate_ref_bulk_eq_m3_yr: f64,
    pub probe_share: f64,
}

/// The reservoir-and-run of one column step: the first step's profile.
fn probe_run(layers: &mut [Layer], t_k: f64, p: f64, q: f64, model: &ColumnModel) -> Result<Vec<weather::StagePoint>, DenudeError> {
    let transit: f64 = layers
        .iter()
        .map(|l| f64::from(l.porosity_pm) / 1000.0 * l.thickness_m(PROBE_AREA_M2).unwrap_or(0.0) / q)
        .sum();
    // A step of five transits (at least 200 yr) flushes the quasi-steady
    // column many times, as `weather__tests.rs`'s `column_flux`.
    let dt = (5.0 * transit).max(200.0);
    let st = Setting { t_k, runoff_m_per_yr: q, p_co2_atm: p, area_m2: PROBE_AREA_M2, dt_years: dt };
    let ex = weather_column_with(layers, feed(&st, dt), &st, dt, model);
    if let Some(e) = ex.refused {
        return Err(DenudeError::Weather(e));
    }
    if ex.stop.is_some() {
        return Err(DenudeError::Setting("the weathering reservoir ran out in a zone probe"));
    }
    Ok(ex.profile)
}

/// Ceq and Rn,max of a rock (module doc): both from `weather_column_with`
/// under the column model of `set`, on the key's rock, at its climate.
/// `None` for a rock that gives no cations.
pub fn zone_state_of(key: &ZoneKey, set: &Settings) -> Result<Option<ZoneState>, DenudeError> {
    let t_k = f64::from(key.t_cs) / 100.0;
    let p = pow(10.0, f64::from(key.log_p_m) / 1000.0);
    let shares = key.shares();
    // Ceq: the water leaving the bottom of a reference column of fresh rock,
    // under the same inert spacer as the probe below (so that every layer is
    // closed to CO2), of the residence time the key says.
    let spacer = probe_layer(&[(Phase::Goethite, 1.0)], key.pm, key.grain, PROBE_SPACER_M)?;
    let phi = (f64::from(key.pm) / 1000.0).max(0.01);
    let column_m = f64::from(key.res_cyr) / 100.0 * CEQ_RUNOFF_M_YR / phi;
    let h = column_m / CEQ_LAYERS as f64;
    let mut col: Vec<Layer> = vec![spacer.clone()];
    for _ in 0..CEQ_LAYERS {
        col.push(probe_layer(&shares, key.pm, key.grain, h)?);
    }
    let prof = probe_run(&mut col, t_k, p, CEQ_RUNOFF_M_YR, &set.model)?;
    let Some(last) = prof.last() else { return Ok(None) };
    let (ceq, ph_deep) = (last.cations_eq_kg * RHO_W, last.ph);
    if !(ceq > 0.0 && ceq.is_finite()) {
        return Ok(None);
    }
    // Rn,max: the cations a thin layer of the fresh rock gives per year, under
    // an inert spacer that puts it in the closed (deep) water, in water fast
    // enough that its load stays far under Ceq: the rate of the fresh rock in
    // water of rain's pH. At the climate's temperature and at 15 C.
    let rate_at = |t: f64| -> Result<Option<(f64, f64)>, DenudeError> {
        let mut ls = vec![spacer.clone(), probe_layer(&shares, key.pm, key.grain, PROBE_M)?];
        let prof = probe_run(&mut ls, t, p, PROBE_RUNOFF_M_YR, &set.model)?;
        let c1 = prof.get(1).map_or(0.0, |x| x.cations_eq_kg * RHO_W);
        Ok(if c1 > 0.0 && c1.is_finite() { Some((c1 * PROBE_RUNOFF_M_YR / PROBE_M, c1)) } else { None })
    };
    let Some((rate, c1)) = rate_at(t_k)? else { return Ok(None) };
    let Some((rate_ref, _)) = rate_at(MC_T_REF_K)? else { return Ok(None) };
    Ok(Some(ZoneState { ceq_eq_m3: ceq, ph_deep, rate_bulk_eq_m3_yr: rate, rate_ref_bulk_eq_m3_yr: rate_ref, probe_share: c1 / ceq }))
}

/// Maher & Chamberlain's chemostasis of a zone (module doc): what the
/// equation makes of a rock's `ZoneState` at a runoff and a denudation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZoneFlux {
    /// The zone's thickness L, m, and the mineral's residence time in it Ts =
    /// L / E, yr.
    pub l_m: f64,
    pub ts_yr: f64,
    /// m keff A at the climate's temperature, 1/yr, and fw = 1 / (1 + m keff A
    /// Ts) (their Eq. 2).
    pub mkeffa_per_yr: f64,
    pub fw: f64,
    /// Ceq, eq/m3, and Rn,max per m3 of fluid at `MC_PHI`, eq/m3/yr.
    pub ceq_eq_m3: f64,
    pub rn_max_eq_m3_yr: f64,
    /// Dw = L phi Rn,max fw / Ceq (their Eq. 1), m/yr, and x = tau Dw / q.
    pub dw_m_yr: f64,
    pub x: f64,
    /// C = Ceq x / (1 + x) (their Eq. 3), eq/m3, and d ln C / d ln q = -1 / (1 + x).
    pub c_eq_m3: f64,
    pub slope: f64,
}

/// `ZoneState` at a runoff and denudation: Maher & Chamberlain's Eqs (1)-(3)
/// with C0 = 0 (the paper's own for SiO2), through `weather::maher_dw` and
/// `maher_mixed`.
pub fn zone_flux(st: &ZoneState, runoff_m_yr: f64, e_m_yr: f64, l_m: f64, set: &Settings) -> ZoneFlux {
    let ts = l_m / e_m_yr;
    // keff is in both Rn,max and fw (SI S4): m keff A is Maher & Chamberlain's
    // at their 15 C, scaled to the climate by the rock's own Rn,max over its
    // Rn,max at 15 C (their S23 would take 38 kJ/mol, the feldspars'; the
    // column's basalt rates run steeper, and the two must go together).
    let mkeffa = set.zone_mkeffa_per_yr * st.rate_bulk_eq_m3_yr / st.rate_ref_bulk_eq_m3_yr;
    let fw = 1.0 / (1.0 + mkeffa * ts);
    let rn_max = st.rate_bulk_eq_m3_yr / MC_PHI;
    let ceq = st.ceq_eq_m3 * set.zone_ceq_scale;
    let dw = maher_dw(l_m * MC_PHI, rn_max * fw, ceq);
    let x = set.zone_tau * dw / runoff_m_yr;
    ZoneFlux {
        l_m,
        ts_yr: ts,
        mkeffa_per_yr: mkeffa,
        fw,
        ceq_eq_m3: ceq,
        rn_max_eq_m3_yr: rn_max,
        dw_m_yr: dw,
        x,
        c_eq_m3: maher_mixed(ceq, 0.0, dw, runoff_m_yr, set.zone_tau),
        slope: -1.0 / (1.0 + x),
    }
}

// ---------------------------------------------------------------------------
// The zone's cache
// ---------------------------------------------------------------------------
//
// Cost. A zone is the probes of its rock and climate (Ceq, Rn,max: 0.1 to 0.2
// s) and then its run (20 to 60 calls of a thick closed layer, 1 to 4 s); a
// realm epoch has one climate and a few hundred rocks and thousands of
// slabs, and a slab of rock R in climate C weathers as every other slab of R
// in C: the same column of thickness L over a footprint (vol / L), the same
// water per area, so the run per m2 of footprint is the rock's and climate's, and
// the slab only chooses how long it is there (tau = L / E) and where the
// equation stops it (the target per m2 of footprint). So the cache holds,
// per ROCK and CLIMATE (`ZoneKey`, `RunKey`):
//  * the probes' `ZoneState`, and
//  * the rock's REACTION PATH in the zone: the table of one run of the
//    representative column (the key's own rock at the key's own climate, over
//    `PROBE_AREA_M2`), to as long as any slab has asked for: at every accepted
//    step its time, every phase's moles and the cumulative draw, CO2, HCO3-,
//    water and cation equivalents, per m2. A slab reads the table at its end
//    (the time its residence `tau` or its cation target is reached, the
//    crossing found by linear interpolation of the step it falls in, as the
//    explicit step is itself linear in time) and applies it to its own moles.
//
// The key, and what it costs in accuracy (the tolerance):
//  * ROCK: each crystalline phase's share of the volume rounded to 1e-4
//    (`ZoneKey::of`), so the representative rock's shares are the slab's to
//    5e-5 each; the probes and the run are of the representative.
//  * CLIMATE: T to 0.01 K, log10 of the soil air's CO2 to 0.001 (0.23 %), ln
//    of the runoff to 0.001 (0.1 %), L to 1 mm. The representative's runoff
//    is the key's.
//  * THICKNESS: the crystalline part's thickness over its footprint (a slab
//    with glass has a thinner column of crystals in the zone than the zone,
//    and the water per rock is the part's), ln h to 0.25 %; the slab's moles
//    are scaled to the representative's thickness exactly, the rounding only
//    changes the water per rock by up to 0.13 %.
//  * The run's own settings (step share, first and shortest steps, the
//    column model) are in the key bit for bit.
// The slab's moles are not rounded to the key: a consumed phase is scaled by
// the representative's fraction of it (the slab's own n x rep(t) / rep(0)),
// a phase the zone makes (or one the key left out) by the representative's
// per-m2 change times the slab's footprint, and the solute load is DERIVED from
// the slab's phases and the (scaled) draw so that before + drawn == after +
// solutes holds exactly (the 5e-5 of share the rounding leaves would
// otherwise show as a few moles of an element that nothing dissolved): an
// element the derivation would make negative is paid by the phase of the
// slab that holds it. A slab whose derived cation load is not within 2 % of
// the table's, or that the table cannot serve, is run on its own (the old
// path, `Settings::zone_cache` off), so the cache never gives more than its
// tolerance away.
//
// The run is NOT the uncached run's step for step: the cached run starts at
// the soil's first step and doubles (the uncached starts at tau / 64, which
// is a slab's own speed-up), so the two differ by the explicit step's own
// error (the converge test: 25 % steps to 5 % steps agree to about 10 % in
// CO2); a test prints the difference on the benchmarks' rows.
//
// Threads. The caches are sharded by key hash, each shard one mutex over a
// map; an entry is made empty under the shard's lock and filled under its own
// (a `OnceLock` for the probes, a `Mutex` for the table), so two threads
// asking for one key wait for one build and two keys build side by side. A table is
// the same sequence of steps whoever extends it and whatever it was asked for
// (nothing in a step depends on a slab), so a slab reads the same numbers in any
// order of threads: a test runs the same slabs in two orders and compares them
// bit for bit.

use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrd};
use std::sync::{Arc, Mutex, OnceLock};

// (the key reads every field of `ColumnModel`: the rock front's two numbers and the solver switch were not in it, so a run with a front or with the
// converging solver would have shared a cache entry with one without; so would the carrying quantum, `hold`, the air in the rock, `gas`, and the pool's debts, `pool_debt`)
type ModelBits = (Option<u64>, bool, bool, Option<(u64, u64)>, bool, bool, Option<(Option<u64>, u64, u64, Option<[u64; 4]>)>, bool, bool);

fn model_bits(m: &ColumnModel) -> ModelBits {
    (
        m.soil_zone_m.map(f64::to_bits),
        m.sinks,
        m.glass,
        m.front.map(|f| (f.wetted_m2_m3.to_bits(), f.speed_m_yr.to_bits())),
        m.converge,
        m.hold,
        m.gas.map(|g| {
            (
                g.table_depth_m.map(f64::to_bits),
                g.perm_m2.to_bits(),
                g.p_total_pa.to_bits(),
                g.depth.map(|d| [d.z_ref_m.to_bits(), d.z_e_m.to_bits(), d.z_t_m.to_bits(), d.p.to_bits()]),
            )
        }),
        m.pool_debt,
        // THE AIR WITHOUT OXYGEN (`ColumnModel::anoxic`): a zone weathered under an air with O2 and one without are different paths
        m.anoxic,
    )
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct StateKey {
    zone: ZoneKey,
    model: ModelBits,
}

/// What the zone's reaction path is a function of (module doc, "The zone's
/// cache"): the rock and the climate of `ZoneKey`, the runoff and thickness,
/// and the run's own settings.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct RunKey {
    rock: Vec<(Phase, u32)>,
    pm: u16,
    grain: i8,
    t_cs: i32,
    log_p_m: i32,
    log_q_m: i32,
    l_mm: i64,
    h_q: i32,
    share: u64,
    first: u64,
    min: u64,
    max_steps: u32,
    model: ModelBits,
}

impl RunKey {
    fn of(z: &ZoneKey, clim: &Climate, l_m: f64, h_m: f64, set: &Settings) -> RunKey {
        RunKey {
            rock: z.phases.clone(),
            pm: z.pm,
            grain: z.grain,
            t_cs: z.t_cs,
            log_p_m: z.log_p_m,
            log_q_m: floor(log(clim.runoff_m_yr) * 1000.0 + 0.5) as i32,
            l_mm: floor(l_m * 1000.0 + 0.5) as i64,
            h_q: floor(log(h_m) * H_PER_LN + 0.5) as i32,
            share: set.zone_max_step_share.to_bits(),
            first: set.first_step_years.to_bits(),
            min: set.min_step_years.to_bits(),
            max_steps: set.max_steps,
            model: model_bits(&set.model),
        }
    }
}

/// The most the cache may change a slab's CO2, dissolved rock and zone cations,
/// cached over the slab run on its own (`Settings::zone_cache` off): the
/// tests print the differences and assert this.
pub const ZONE_CACHE_TOLERANCE: f64 = 0.03;

/// The rock's thickness in the key: ln h in steps of 1 / `H_PER_LN` (0.25 %).
const H_PER_LN: f64 = 400.0;

const SHARDS: usize = 16;

struct Sharded<K, V> {
    shards: Vec<Mutex<HashMap<K, Arc<V>>>>,
}

impl<K: std::hash::Hash + Eq + Clone, V> Sharded<K, V> {
    fn new() -> Self {
        Sharded { shards: (0..SHARDS).map(|_| Mutex::new(HashMap::new())).collect() }
    }

    /// The entry of `k`, made (empty: `make` is cheap) if there is none.
    fn entry(&self, k: &K, make: impl FnOnce() -> V) -> Arc<V> {
        use std::hash::Hasher;
        let mut h = std::collections::hash_map::DefaultHasher::new();
        k.hash(&mut h);
        let mut g = self.shards[(h.finish() % SHARDS as u64) as usize].lock().unwrap_or_else(|e| e.into_inner());
        g.entry(k.clone()).or_insert_with(|| Arc::new(make())).clone()
    }

    fn clear(&self) {
        for s in &self.shards {
            s.lock().unwrap_or_else(|e| e.into_inner()).clear();
        }
    }
}

struct Caches {
    states: Sharded<StateKey, OnceLock<Result<Option<ZoneState>, DenudeError>>>,
    runs: Sharded<RunKey, Mutex<Option<Traj>>>,
}

fn caches() -> &'static Caches {
    static C: OnceLock<Caches> = OnceLock::new();
    C.get_or_init(|| Caches { states: Sharded::new(), runs: Sharded::new() })
}

/// What the cache has done.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ZoneCacheStats {
    /// Probes run (`zone_state_of`), and asked for.
    pub states_built: u64,
    pub states_asked: u64,
    /// Reaction paths started, paths' steps taken, slabs served from a path,
    /// and slabs the path could not serve (run on their own).
    pub runs_built: u64,
    pub run_steps: u64,
    pub run_hits: u64,
    pub run_fallbacks: u64,
}

static STATS: [AtomicU64; 6] = [const { AtomicU64::new(0) }; 6];

thread_local! {
    static THREAD_STATS: std::cell::Cell<[u64; 6]> = const { std::cell::Cell::new([0; 6]) };
}

fn bump(i: usize, n: u64) {
    STATS[i].fetch_add(n, AtomicOrd::Relaxed);
    THREAD_STATS.with(|c| {
        let mut a = c.get();
        a[i] += n;
        c.set(a);
    });
}

fn stats_of(a: [u64; 6]) -> ZoneCacheStats {
    ZoneCacheStats { states_built: a[0], states_asked: a[1], runs_built: a[2], run_steps: a[3], run_hits: a[4], run_fallbacks: a[5] }
}

/// What the cache has done in the whole process.
pub fn zone_cache_stats() -> ZoneCacheStats {
    stats_of(std::array::from_fn(|i| STATS[i].load(AtomicOrd::Relaxed)))
}

/// What the cache has done for slabs run on THIS thread (a caller that wants
/// to count its own slabs takes the difference around them).
pub fn zone_cache_thread_stats() -> ZoneCacheStats {
    stats_of(THREAD_STATS.with(|c| c.get()))
}

/// Empty the cache (the results do not change; the next slabs pay again; the
/// counters go on).
pub fn zone_cache_clear() {
    caches().states.clear();
    caches().runs.clear();
}

/// `zone_state_of` through the process-wide cache.
pub fn zone_state_cached(key: &ZoneKey, set: &Settings) -> Result<Option<ZoneState>, DenudeError> {
    let cell = caches().states.entry(&StateKey { zone: key.clone(), model: model_bits(&set.model) }, OnceLock::new);
    bump(1, 1);
    *cell.get_or_init(|| {
        bump(0, 1);
        zone_state_of(key, set)
    })
}

/// One accepted step of the representative column, everything cumulative and
/// per m2 of footprint.
struct Pt {
    t: f64,
    phases: Vec<(Phase, f64)>,
    drawn: [f64; N_EL],
    co2: f64,
    hco3: f64,
    water: f64,
    eq: f64,
}

/// A rock's reaction path in the zone (module doc): the run of its
/// representative column, resumable.
struct Traj {
    part: Layer,
    init: Vec<(Phase, i64)>,
    pts: Vec<Pt>,
    dt: f64,
    calls: u32,
    drawn: [i128; N_EL],
    co2: i128,
    hco3: i128,
    water: i128,
    eq: f64,
    err: Option<DenudeError>,
    t_k: f64,
    p: f64,
    q: f64,
    share: f64,
    min_step: f64,
    dt_max: f64,
    max_steps: u32,
    model: ColumnModel,
}

/// What a slab reads from a path.
struct Sample {
    steps: u32,
    phases: Vec<(Phase, f64)>,
    drawn: [f64; N_EL],
    co2: f64,
    hco3: f64,
    water: f64,
    eq: f64,
}

fn lerp(a: f64, b: f64, f: f64) -> f64 {
    a + (b - a) * f
}

fn lerp_phases(a: &[(Phase, f64)], b: &[(Phase, f64)], f: f64) -> Vec<(Phase, f64)> {
    let mut all: Vec<Phase> = a.iter().chain(b.iter()).map(|x| x.0).collect();
    all.sort();
    all.dedup();
    let get = |v: &[(Phase, f64)], p: Phase| v.iter().find(|x| x.0 == p).map_or(0.0, |x| x.1);
    all.into_iter().map(|p| (p, lerp(get(a, p), get(b, p), f))).collect()
}

impl Traj {
    fn new(k: &RunKey, set: &Settings) -> Result<Traj, DenudeError> {
        let q = exp(f64::from(k.log_q_m) / 1000.0);
        let l = k.l_mm as f64 / 1000.0;
        let h = exp(f64::from(k.h_q) / H_PER_LN);
        let shares: Vec<(Phase, f64)> = k.rock.iter().map(|&(p, f)| (p, f64::from(f))).collect();
        let part = probe_layer(&shares, k.pm, k.grain, h)?;
        // The zone's box is thick: no step shorter than five flushes of its pore water (`weather_zone`).
        let flush = f64::from(k.pm) / 1000.0 * l / q;
        let min_step = f64::from_bits(k.min).max(5.0 * flush);
        let first = f64::from_bits(k.first).max(5.0 * flush);
        let init = part.phases.clone();
        let at0 = Pt { t: 0.0, phases: init.iter().map(|&(p, n)| (p, n as f64 / PROBE_AREA_M2)).collect(), drawn: [0.0; N_EL], co2: 0.0, hco3: 0.0, water: 0.0, eq: 0.0 };
        Ok(Traj {
            part,
            init,
            pts: vec![at0],
            dt: first,
            calls: 0,
            drawn: [0; N_EL],
            co2: 0,
            hco3: 0,
            water: 0,
            eq: 0.0,
            err: None,
            t_k: f64::from(k.t_cs) / 100.0,
            p: pow(10.0, f64::from(k.log_p_m) / 1000.0),
            q,
            share: f64::from_bits(k.share),
            min_step,
            // a step's water stays a quarter of the ledger's whole-mole limit
            dt_max: 0.25 * MAX_WATER_MOL * weather::M_H2O / (q * PROBE_AREA_M2 * 1.0e6),
            max_steps: k.max_steps,
            model: set.model,
        })
    }

    fn t_end(&self) -> f64 {
        self.pts.last().map_or(0.0, |x| x.t)
    }

    /// One accepted step: `weather_part`'s own control (halve a step that
    /// takes more than `share` of a phase's initial moles, double one that
    /// takes under a third of it) without a time to stop at.
    fn grow(&mut self) {
        if self.err.is_some() || self.calls >= self.max_steps {
            return;
        }
        loop {
            let dt_try = self.dt.min(self.dt_max);
            let snap = self.part.clone();
            let st = Setting { t_k: self.t_k, runoff_m_per_yr: self.q, p_co2_atm: self.p, area_m2: PROBE_AREA_M2, dt_years: dt_try };
            let sol = feed(&st, dt_try);
            let ex = weather_column_with(std::slice::from_mut(&mut self.part), sol, &st, dt_try, &self.model);
            if let Some(e) = ex.refused {
                self.part = snap;
                self.err = Some(DenudeError::Weather(e));
                return;
            }
            if ex.stop.is_some() {
                self.part = snap;
                self.err = Some(DenudeError::Setting("the weathering reservoir ran out"));
                return;
            }
            let mut worst = 0.0f64;
            for &(p, n0) in &self.init {
                let (was, now) = (snap.mol_of(p), self.part.mol_of(p));
                if n0 > 0 && now < was && weather::weathers(p) {
                    worst = worst.max((was - now) as f64 / n0 as f64);
                }
            }
            if worst > self.share && dt_try > self.min_step {
                self.part = snap;
                self.dt = (dt_try * 0.5).max(self.min_step);
                continue;
            }
            for i in 0..N_EL {
                self.drawn[i] += sol[i] as i128 - ex.unspent[i] as i128;
            }
            self.eq += cations_eq(&ex.out);
            self.co2 += ex.co2_consumed as i128;
            self.hco3 += ex.load[Aq::HCO3 as usize] as i128;
            self.water += ex.water_mol as i128;
            self.calls += 1;
            let t = self.t_end() + dt_try;
            let a = PROBE_AREA_M2;
            let mut drawn = [0.0; N_EL];
            for i in 0..N_EL {
                drawn[i] = self.drawn[i] as f64 / a;
            }
            self.pts.push(Pt {
                t,
                phases: self.part.phases.iter().map(|&(p, n)| (p, n as f64 / a)).collect(),
                drawn,
                co2: self.co2 as f64 / a,
                hco3: self.hco3 as f64 / a,
                water: self.water as f64 / a,
                eq: self.eq / a,
            });
            self.dt = if worst < self.share / 3.0 { dt_try * 2.0 } else { dt_try };
            return;
        }
    }

    /// Run on until the path covers `tau` or has reached `goal` cation
    /// equivalents per m2 (or cannot go on).
    fn ensure(&mut self, tau: f64, goal: f64) {
        while self.err.is_none() && self.calls < self.max_steps {
            let last = &self.pts[self.pts.len() - 1];
            if last.t >= tau * (1.0 - 1e-12) || last.eq >= goal {
                break;
            }
            self.grow();
        }
    }

    /// The path where a slab's run ends: at `tau`, or where the cations reach
    /// `goal` per m2 if that is first, or where the table ends.
    fn sample(&self, tau: f64, goal: f64) -> Result<Sample, DenudeError> {
        if self.pts.len() < 2 {
            return Err(self.err.unwrap_or(DenudeError::Setting("a zone path without a step")));
        }
        let last_t = self.t_end();
        let mut t_end = tau.min(last_t);
        if let Some(j) = self.pts.iter().skip(1).position(|x| x.eq >= goal).map(|j| j + 1) {
            let (a, b) = (&self.pts[j - 1], &self.pts[j]);
            let tg = a.t + (goal - a.eq) / (b.eq - a.eq) * (b.t - a.t);
            t_end = t_end.min(tg);
        }
        if let Some(e) = self.err {
            if t_end >= last_t && tau > last_t * (1.0 + 1e-12) {
                return Err(e);
            }
        }
        let j = self.pts.iter().position(|x| x.t >= t_end * (1.0 - 1e-12)).unwrap_or(self.pts.len() - 1).max(1);
        let (a, b) = (&self.pts[j - 1], &self.pts[j]);
        let f = ((t_end - a.t) / (b.t - a.t)).clamp(0.0, 1.0);
        let mut drawn = [0.0; N_EL];
        for i in 0..N_EL {
            drawn[i] = lerp(a.drawn[i], b.drawn[i], f);
        }
        Ok(Sample {
            steps: j as u32,
            phases: lerp_phases(&a.phases, &b.phases, f),
            drawn,
            co2: lerp(a.co2, b.co2, f),
            hco3: lerp(a.hco3, b.hco3, f),
            water: lerp(a.water, b.water, f),
            eq: lerp(a.eq, b.eq, f),
        })
    }
}

/// A slab's part of a path (module doc): `part` (the slab's crystalline phases
/// over `f_m2` of footprint) becomes what the path says it becomes. `None`, and
/// `part` untouched, if the derived load does not match the path's.
fn apply(part: &mut Layer, f_m2: f64, smp: &Sample, tr: &Traj) -> Option<Batch> {
    // (f_m2 is the part's footprint scaled to the path's column: its area
    // times its thickness over the column's)
    let before = part.elements_wide().ok()?;
    let r0 = |p: Phase| tr.init.iter().find(|x| x.0 == p).map_or(0.0, |x| x.1 as f64 / PROBE_AREA_M2);
    let rt = |p: Phase| smp.phases.iter().find(|x| x.0 == p).map_or(0.0, |x| x.1);
    let mut all: Vec<Phase> = part.phases.iter().map(|x| x.0).chain(smp.phases.iter().map(|x| x.0)).collect();
    all.sort();
    all.dedup();
    let mut after = part.clone();
    after.phases.clear();
    let mut grew: Vec<Phase> = Vec::new();
    for p in all {
        let n0 = part.mol_of(p);
        let (a, t) = (r0(p), rt(p));
        let n1f = if a > 0.0 && n0 > 0 { n0 as f64 * t / a } else { n0 as f64 + (t - a) * f_m2 };
        let n1 = floor(n1f.max(0.0) + 0.5) as i64;
        if n1 > n0 {
            grew.push(p);
        }
        if n1 > 0 {
            after.phases.push((p, n1));
        }
    }
    after.check().ok()?;
    let mut after_el = after.elements_wide().ok()?;
    let mut drawn = [0i128; N_EL];
    for i in 0..N_EL {
        drawn[i] = floor(smp.drawn[i] * f_m2 + 0.5) as i128;
    }
    let mut out = [0i128; N_EL];
    for i in 0..N_EL {
        out[i] = drawn[i] - (after_el[i] - before[i]);
    }
    // An element the rounding of the key would make negative (more of it in
    // the solid than the draw and the dissolution give) is paid by the slab's
    // phase that holds it, the one the zone grew by preference, the rounding's
    // few moles of it handed back.
    for el in 0..N_EL {
        if out[el] >= 0 {
            continue;
        }
        let count = |p: Phase| formula(p).iter().find(|x| x.0 as usize == el).map_or(0, |x| x.1 as i128);
        let pick = after.phases.iter().filter(|x| count(x.0) > 0).max_by_key(|x| (grew.contains(&x.0), x.1)).map(|x| x.0)?;
        let c = count(pick);
        let k = (-out[el] + c - 1) / c;
        let e = after.phases.iter_mut().find(|x| x.0 == pick)?;
        if i128::from(e.1) < k {
            return None;
        }
        e.1 -= k as i64;
        for &(e2, m) in formula(pick) {
            after_el[e2 as usize] -= k * m as i128;
            out[e2 as usize] += k * m as i128;
        }
        after.phases.retain(|x| x.1 > 0);
    }
    if out.iter().any(|&x| x < 0) {
        return None;
    }
    after.check().ok()?;
    let eq = (out[El::Na as usize] + out[El::K as usize] + 2 * (out[El::Ca as usize] + out[El::Mg as usize])) as f64;
    let want = smp.eq * f_m2;
    if (eq - want).abs() > 0.02 * want + 4.0 {
        return None;
    }
    let water = floor(smp.water * f_m2 + 0.5) as i128;
    let mut b = Batch {
        out,
        drawn,
        co2: floor(smp.co2 * f_m2 + 0.5) as i128,
        hco3: floor(smp.hco3 * f_m2 + 0.5) as i128,
        water,
        steps: smp.steps,
        eq,
    };
    // The runoff's own water is the sea's: out of both sides (`weather_part`).
    b.out[El::H as usize] -= 2 * water;
    b.out[El::O as usize] -= water;
    b.drawn[El::H as usize] -= 2 * water;
    b.drawn[El::O as usize] -= water;
    *part = after;
    Some(b)
}

/// `weather_part` of a zone's `part` from the rock's reaction path: `part` of
/// `f_m2` of footprint, `tau` years, `target` cation equivalents (all of
/// `weather_zone`'s own). `None` if the path cannot serve the slab.
#[allow(clippy::too_many_arguments)]
fn zone_run_cached(part: &mut Layer, f_m2: f64, tau: f64, target: f64, key: &ZoneKey, clim: &Climate, l_m: f64, set: &Settings) -> Result<Option<Batch>, DenudeError> {
    if !(target > 0.0 && target.is_finite() && f_m2 > 0.0 && f_m2.is_finite() && tau > 0.0) {
        return Ok(None);
    }
    // The part's own thickness over its footprint: the crystalline phases of a
    // glassy slab are a thinner column than the zone (the water per rock is
    // the part's).
    let solid_cm3: f64 = part.phases.iter().map(|&(p, n)| n as f64 * vol_cm3_per_mol(p)).sum();
    let h_part = solid_cm3 * 1.0e-6 / (f64::from(1000 - part.porosity_pm.min(999)) / 1000.0) / f_m2;
    if !(h_part > 0.0 && h_part.is_finite()) {
        return Ok(None);
    }
    let rk = RunKey::of(key, clim, l_m, h_part, set);
    let cell = caches().runs.entry(&rk, || Mutex::new(None));
    let mut g = cell.lock().unwrap_or_else(|e| e.into_inner());
    if g.is_none() {
        *g = Some(Traj::new(&rk, set)?);
        bump(2, 1);
    }
    let tr = g.as_mut().expect("the path was just made");
    // The slab's footprint in the path's own column: its thickness over the path's.
    let s = f_m2 * h_part / exp(f64::from(rk.h_q) / H_PER_LN);
    let goal = target / s;
    let calls = tr.calls;
    tr.ensure(tau, goal);
    bump(3, u64::from(tr.calls - calls));
    let smp = tr.sample(tau, goal)?;
    let b = apply(part, s, &smp, tr);
    bump(if b.is_some() { 4 } else { 5 }, 1);
    Ok(b)
}

// ---------------------------------------------------------------------------
// The work
// ---------------------------------------------------------------------------

/// The denudation of a land of mean local relief `relief_m` under the
/// climate's runoff, by the relief law of `set` and its runoff exponent
/// (`denudation_in_climate_m_yr`), over `years` years: `denude_at_rate` at
/// that rate.
///
/// `stack` is the column's rock, the top last (the realm's `beds`), over
/// `area_m2` of ground; `soil_m` is the soil on it at the start (`None`: the
/// steady soil of this denudation).
pub fn denude(
    stack: &mut Vec<Layer>,
    area_m2: f64,
    years: f64,
    climate: &Climate,
    relief_m: f64,
    soil_m: Option<f64>,
    set: &Settings,
) -> Result<Denuded, DenudeError> {
    if !(set.runoff_exponent >= 0.0 && set.runoff_exponent.is_finite()) {
        return Err(DenudeError::Setting("the runoff exponent must not be negative"));
    }
    if !(set.runoff_ref_m_yr > 0.0 && set.runoff_ref_m_yr.is_finite()) {
        return Err(DenudeError::Setting("the reference runoff must be positive"));
    }
    if !(set.runoff_sat_m_yr > 0.0) {
        return Err(DenudeError::Setting("the saturation runoff must be positive"));
    }
    let e = denudation_in_climate_m_yr(set, relief_m, climate.runoff_m_yr);
    denude_with(stack, area_m2, years, climate, e, soil_m, set, zone_thickness_m(set, Some(relief_m)))
}

/// Strip `e_m_yr x years` of the top of `stack`, make and weather the soil
/// the stripping runs through (module doc) and return what went where. The
/// stack changes by the slabs taken off its top; nothing is added to it.
pub fn denude_at_rate(
    stack: &mut Vec<Layer>,
    area_m2: f64,
    years: f64,
    climate: &Climate,
    e_m_yr: f64,
    soil_m: Option<f64>,
    set: &Settings,
) -> Result<Denuded, DenudeError> {
    denude_with(stack, area_m2, years, climate, e_m_yr, soil_m, set, zone_thickness_m(set, None))
}

/// `denude_at_rate` with the zone's thickness given (0: no zone).
#[allow(clippy::too_many_arguments)]
fn denude_with(
    stack: &mut Vec<Layer>,
    area_m2: f64,
    years: f64,
    climate: &Climate,
    e_m_yr: f64,
    soil_m: Option<f64>,
    set: &Settings,
    zone_l_m: f64,
) -> Result<Denuded, DenudeError> {
    if !(area_m2 > 0.0 && area_m2.is_finite()) {
        return Err(DenudeError::Setting("area must be positive"));
    }
    if !(years >= 0.0 && years.is_finite()) {
        return Err(DenudeError::Setting("years must not be negative"));
    }
    if !(e_m_yr >= 0.0 && e_m_yr.is_finite()) {
        return Err(DenudeError::Setting("denudation must not be negative"));
    }
    if !(set.max_step_share > 0.0 && set.first_step_years > 0.0 && set.min_step_years > 0.0) {
        return Err(DenudeError::Setting("step sizes must be positive"));
    }
    if !(set.zone_tau > 0.0
        && set.zone_mkeffa_per_yr >= 0.0
        && set.zone_ceq_residence_yr > 0.0
        && set.zone_m.is_finite()
        && set.zone_max_step_share > 0.0
        && set.zone_ceq_scale > 0.0)
    {
        return Err(DenudeError::Setting("the weathering zone's settings must be positive"));
    }
    let before = Book::of(stack)?;
    // No denudation has no steady soil (it thickens without bound): start bare.
    let soil0 = soil_m.unwrap_or_else(|| Some(steady_soil_m(e_m_yr)).filter(|s| s.is_finite()).unwrap_or(0.0)).max(0.0);
    let mut d = Denuded {
        e_m_yr,
        wanted_m: e_m_yr * years,
        stripped_m: 0.0,
        cut_slack_m: 0.0,
        soil_start_m: soil0,
        soil_end_m: soil0,
        residence_years: (0.0, f64::INFINITY),
        solute_moles: [0; N_EL],
        drawn_moles: [0; N_EL],
        residue_moles: [0; N_EL],
        eroded: Vec::new(),
        co2_consumed_mol: 0,
        hco3_mol: 0,
        water_mol: 0,
        solid_mass_before_g: 0.0,
        solid_mass_after_g: 0.0,
        soils: 0,
        steps: 0,
        zone: None,
        zone_target_eq: 0.0,
        zone_eq: 0.0,
        zone_co2_mol: 0,
        zone_runs: 0,
        zone_short: 0,
        closes: Ok(()),
    };
    if e_m_yr > 0.0 && years > 0.0 {
        d.soil_end_m = soil_after_m(soil0, e_m_yr, years);
        // THE LAND IS WET for the share of the year it is above freezing and
        // as far as its frozen part carries (`Climate::wet_share`); only a land
        // with no water, or whose warm season is past the box (the sources'
        // 373.5 K), weathers nothing. (It was a gate: one global mean at 273.0
        // K, and exactly nothing below it.)
        let wet = climate.wet_share() > 0.0 && climate.t_k >= 273.0 && climate.t_k <= 373.5 && climate.runoff_m_yr > 0.0;
        let mut cache: Vec<(ZoneKey, Option<ZoneState>)> = Vec::new();
        for (t0, t1) in windows(soil0, e_m_yr, years) {
            let h = soil_after_m(soil0, e_m_yr, 0.5 * (t0 + t1)).max(set.zone_min_m);
            let tau = h / e_m_yr;
            if h > 0.0 {
                d.residence_years = (d.residence_years.0.max(tau), d.residence_years.1.min(tau));
            }
            let (slabs, slack_m) = strip(stack, area_m2, e_m_yr * (t1 - t0));
            d.cut_slack_m += slack_m;
            for mut slab in slabs {
                let vol = bulk_volume_m3(&slab);
                d.stripped_m += vol / area_m2;
                if wet && h > 0.0 {
                    // The rock passes the weathering zone (time order: the
                    // front is under the soil) and then the soil.
                    if zone_l_m > 0.0 {
                        weather_zone(&mut slab, vol, e_m_yr, zone_l_m, climate, set, &mut cache, &mut d)?;
                    }
                    let footprint = vol / h;
                    weather_slab(&mut slab, footprint, tau, climate, set, &mut d)?;
                }
                slab.origin = Origin::Residual;
                d.eroded.push(slab);
            }
        }
    }
    if d.residence_years.1 == f64::INFINITY {
        d.residence_years.1 = 0.0;
    }
    let after = Book::of(stack)?;
    d.residue_moles = Book::of(&d.eroded)?.el;
    let mut diff = [0i128; N_EL];
    let mut bad = false;
    for i in 0..N_EL {
        diff[i] = before.el[i] + d.drawn_moles[i] - (after.el[i] + d.solute_moles[i] + d.residue_moles[i]);
        bad |= diff[i] != 0;
    }
    d.closes = if bad { Err(diff) } else { Ok(()) };
    Ok(d)
}

/// The time windows of an epoch (years from its start): one if the soil
/// starts at its steady thickness, else the doublings of the soil's
/// relaxation time (h0 / E) from half of it to five of them, then the rest.
fn windows(soil0: f64, e: f64, years: f64) -> Vec<(f64, f64)> {
    let ss = steady_soil_m(e);
    // judgment: a soil within a fiftieth of h0 (1.2 cm) of the steady one is
    // steady; the windows at 0.5, 1, 2 and 5 relaxation times follow the
    // approach (exp(-5) of the gap is left at the last).
    if !ss.is_finite() || (soil0 - ss).abs() <= 0.02 * SOIL_H0_M {
        return vec![(0.0, years)];
    }
    let tr = SOIL_H0_M / e;
    let mut edges = vec![0.0];
    for f in [0.5, 1.0, 2.0, 5.0] {
        if f * tr < years {
            edges.push(f * tr);
        }
    }
    edges.push(years);
    edges.windows(2).map(|w| (w[0], w[1])).collect()
}

/// `f` of a layer into a new layer of the same kind of rock, each count
/// rounded down to whole moles: together the two layers hold exactly what
/// the one did (`realm.rs`'s own carve).
fn carve(l: &mut Layer, f: f64) -> Layer {
    let f = f.clamp(0.0, 1.0);
    let part = |n: i64| -> i64 {
        if f >= 1.0 {
            n
        } else {
            floor(n as f64 * f) as i64
        }
    };
    let mut out = Layer::new(l.origin, l.age_ka).with_texture(l.porosity_pm, l.grain_log2_um);
    for (p, n) in l.phases.clone() {
        let k = part(n);
        l.take(p, k).expect("a part of what is there");
        out.add(p, k).expect("whole moles");
    }
    if let Some(g) = l.glass {
        let mut o = Glass::default();
        let mut rest = g;
        for i in 0..N_EL {
            o.el[i] = part(g.el[i]);
            rest.el[i] = g.el[i] - o.el[i];
        }
        o.fe3 = part(g.fe3).min(o.el[El::Fe as usize]);
        rest.fe3 = g.fe3 - o.fe3;
        // Each half must be legal: the ferric iron stays where the iron is.
        if rest.fe3 > rest.el[El::Fe as usize] {
            let back = rest.fe3 - rest.el[El::Fe as usize];
            rest.fe3 -= back;
            o.fe3 += back;
        }
        l.glass = if rest.is_empty() { None } else { Some(rest) };
        if !o.is_empty() {
            out.glass = Some(o);
        }
    }
    let w = part(l.pore_water);
    l.pore_water -= w;
    out.pore_water = w;
    for i in 0..N_EL {
        let s = part(l.solutes[i]);
        l.solutes[i] -= s;
        out.solutes[i] = s;
    }
    out
}

/// Take `depth_m` of bulk thickness off the top of the stack (the last
/// layer), top first: whole layers where they fit, the cut part of the one
/// that does not. A layer of no volume is taken whole (its moles, if any,
/// stay in the book). With the slabs, the most whole-mole cutting can have
/// left of `depth_m` uncut (`carve_slack_m` of the layer that was cut; 0 where
/// none was).
fn strip(stack: &mut Vec<Layer>, area_m2: f64, depth_m: f64) -> (Vec<Layer>, f64) {
    let mut out = Vec::new();
    let mut left = depth_m;
    let mut slack_m = 0.0;
    while left > 0.0 {
        let Some(top) = stack.last_mut() else { break };
        let th = bulk_volume_m3(top) / area_m2;
        // (1e-12: a float tolerance, so a layer that is the depth is not cut
        // into a layer and a sliver)
        if th <= left * (1.0 + 1e-12) {
            left -= th;
            out.push(stack.pop().expect("the top layer"));
        } else {
            slack_m += carve_slack_m(top, left, th, area_m2);
            out.push(carve(top, left / th));
            left = 0.0;
        }
    }
    (out, slack_m)
}

/// The most that `carve(layer, depth_m / th_m)` can leave of `depth_m` uncut, m, for a layer `th_m` thick on `area_m2`. `carve` takes `floor(n f)` moles of each
/// phase (`n` its moles, `f` the share), of each element of the glass, and of the pore water and the solutes; only the phases and the glass have a volume
/// (`island::bulk_volume_m3`), so only they shorten the cut. `n f` is a float product of a float `n` and `f` (each rounding is at most 2^-53 of the value, so the
/// product is under `n f` by at most `n f` 2^-52 = `n f` EPSILON), and the floor of a value takes off less than one: each phase and each element of the glass
/// that the layer holds is taken short by less than `1 + n f EPSILON` moles. Over every component that is the volume of one mole of each (the volume of a layer
/// of the same texture that holds one mole of each phase and one of each element of the glass, by `bulk_volume_m3` itself, so the molar volumes, the glass's
/// density and the pores are the ones the strip is measured by) plus EPSILON times the volume the `n f` stand for, which is EPSILON times the depth asked:
///
///   slack = (bulk volume of one mole of every phase and of every glass element the layer holds) / area + EPSILON x depth_m.
///
/// It is a bound, not an estimate: the shortfall of a cut is under it. It is the thickness of a few moles: 1e-10 m or so of a km2 column for most phases, but 2.9e-8 m
/// for one mole of `Phase::Smectite` (its formula unit is 100 times the printed formula, 4057 atoms, and it has no molar volume: its mass over 2.6 g/cm3), so a layer
/// that holds smectite can leave 3e-8 m of a strip uncut, which is 1e-9 of a strip of 30 m.
pub fn carve_slack_m(l: &Layer, depth_m: f64, th_m: f64, area_m2: f64) -> f64 {
    if !(depth_m < th_m) {
        // the whole layer is taken whole (`carve` of a share of 1 rounds nothing)
        return 0.0;
    }
    let mut one = Layer::new(l.origin, l.age_ka).with_texture(l.porosity_pm, l.grain_log2_um);
    one.phases = l.phases.iter().filter(|(_, n)| *n != 0).map(|&(p, _)| (p, 1)).collect();
    if let Some(g) = &l.glass {
        let mut o = Glass::default();
        for i in 0..N_EL {
            o.el[i] = i64::from(g.el[i] != 0);
        }
        one.glass = Some(o);
    }
    bulk_volume_m3(&one) / area_m2 + f64::EPSILON * depth_m
}

/// THE FLOAT TOLERANCE of a strip, relative to what was asked: the one `strip` takes a layer whole at (a layer within it of the depth left is the depth).
pub const STRIP_FLOAT_TOL: f64 = 1.0e-12;

/// Whether a strip is SHORT of rock: it took `stripped_m` of the `wanted_m` asked and lacks more than whole-mole cutting can leave (`cut_slack_m`, the sum of
/// `carve_slack_m` over the strip's cuts, `Denuded::cut_slack_m`) and the float tolerance of the strip (`STRIP_FLOAT_TOL` of what was asked). A strip that
/// lacks no more is whole: what it lacks is the moles a cut rounds down, which a stack of rock does not owe. (It was `stripped < wanted (1 - 1e-9)`: a relative
/// line that a cut of 0.97 of a mole of smectite, 2.9e-8 m of a km2 column, crosses on any strip under about 29 m. With the water the default, two arid epochs of the
/// N=8 and N=16 realms had a column of 28 to 29 m of rock asked, whose layer held smectite, 1.00 to 1.05e-9 short: the stack had not run out, nor was it near.)
pub fn strip_is_short(wanted_m: f64, stripped_m: f64, cut_slack_m: f64) -> bool {
    wanted_m - stripped_m > cut_slack_m + STRIP_FLOAT_TOL * wanted_m
}

fn mul_i64(n: i64, k: i64, what: &'static str) -> Result<i64, DenudeError> {
    n.checked_mul(k).ok_or(DenudeError::Overflow(what))
}

/// Weather a slab as one soil of `footprint_m2` of ground for `tau` years
/// (module doc), in K identical parts when its water would not fit the
/// ledger. The slab becomes the eroded rock; the products go into `d`.
fn weather_slab(
    slab: &mut Layer,
    footprint_m2: f64,
    tau: f64,
    clim: &Climate,
    set: &Settings,
    d: &mut Denuded,
) -> Result<(), DenudeError> {
    let glassy = slab.glass.as_ref().is_some_and(|g| !g.is_empty());
    if slab.phases.is_empty() && !glassy {
        return Ok(());
    }
    // The water of the whole run in whole moles must stay well under an i64
    // (9.2e18): runoff x footprint x tau x (1000 kg/m3 over M_H2O) under
    // `MAX_WATER_MOL`.
    let water = clim.runoff_m_yr * footprint_m2 * tau * 1.0e6 / weather::M_H2O;
    let k = (water / MAX_WATER_MOL).ceil().max(1.0) as i64;
    // The weathered part: 1/K of each crystalline phase and of the glass (its
    // ferrous and ferric iron cut separately, so the part and what the slab
    // keeps are each a legal glass).
    let mut part = Layer::new(slab.origin, slab.age_ka).with_texture(slab.porosity_pm, slab.grain_log2_um);
    for &(p, n) in &slab.phases {
        part.add(p, n / k)?;
    }
    let glass0 = glass_part(slab.glass.as_ref(), k);
    if let Some(g) = glass0 {
        part.glass = Some(g);
    }
    if part.phases.is_empty() && glass0.is_none() {
        return Ok(());
    }
    for &(p, n) in part.phases.clone().iter() {
        slab.take(p, mul_i64(n, k, "a slab's moles")?)?;
    }
    let before_g = part.solid_mass_g() * k as f64;
    let b = weather_part(&mut part, footprint_m2 / k as f64, tau, clim, set, None)?;
    let kk = k as i128;
    for i in 0..N_EL {
        d.solute_moles[i] += b.out[i] * kk;
        d.drawn_moles[i] += b.drawn[i] * kk;
    }
    d.co2_consumed_mol += b.co2 * kk;
    d.hco3_mol += b.hco3 * kk;
    d.water_mol += b.water * kk;
    d.steps += b.steps;
    d.soils += 1;
    d.solid_mass_before_g += before_g;
    d.solid_mass_after_g += part.solid_mass_g() * k as f64;
    for &(p, n) in &part.phases {
        slab.add(p, mul_i64(n, k, "a weathered slab's moles")?)?;
    }
    // The glass: what the slab keeps, less the part's share it started with,
    // plus what is left of that share (`weather_column_with` has dissolved
    // some of it and left kaolinite, gibbsite and goethite in the part).
    if glass0.is_some() {
        let mut g = slab.glass.unwrap_or_default();
        let (a, b) = (glass0.unwrap_or_default(), part.glass.unwrap_or_default());
        for i in 0..N_EL {
            let x = g.el[i] as i128 - k as i128 * a.el[i] as i128 + k as i128 * b.el[i] as i128;
            g.el[i] = i64::try_from(x).map_err(|_| DenudeError::Overflow("a weathered slab's glass"))?;
        }
        let f = g.fe3 as i128 - k as i128 * a.fe3 as i128 + k as i128 * b.fe3 as i128;
        g.fe3 = i64::try_from(f).map_err(|_| DenudeError::Overflow("a weathered slab's glass"))?;
        g.check()?;
        slab.glass = if g.is_empty() { None } else { Some(g) };
    }
    Ok(())
}

/// Weather a slab in the weathering zone (module doc): the crystalline phases
/// of the slab, as one zone of thickness `l_m` over `vol / l_m` of ground,
/// until the cation equivalents Maher & Chamberlain's equation puts in the
/// runoff have left (`ZoneFlux::c_eq_m3` x runoff x the slab's ground-years
/// `vol / e`), or until the rock's residence in the zone `l_m / e` is up. The
/// slab's glass, pore water and solutes are not the zone's. Everything the
/// reactions do is written back to the slab and into `d`, exactly.
#[allow(clippy::too_many_arguments)]
fn weather_zone(
    slab: &mut Layer,
    vol_m3: f64,
    e_m_yr: f64,
    l_m: f64,
    clim: &Climate,
    set: &Settings,
    cache: &mut Vec<(ZoneKey, Option<ZoneState>)>,
    d: &mut Denuded,
) -> Result<(), DenudeError> {
    let Some(key) = ZoneKey::of(slab, clim.t_k, clim.p_co2_atm, set) else { return Ok(()) };
    let st = if set.zone_cache {
        zone_state_cached(&key, set)?
    } else {
        match cache.iter().find(|c| c.0 == key) {
            Some(c) => c.1,
            None => {
                let s = zone_state_of(&key, set)?;
                cache.push((key.clone(), s));
                s
            }
        }
    };
    let Some(st) = st else { return Ok(()) };
    // (the zone's concentration is Maher & Chamberlain's at the flow the thaw carries: the year's runoff over its wet share)
    let wet = clim.wet_share().min(1.0);
    let fl = zone_flux(&st, clim.runoff_m_yr / wet, e_m_yr, l_m, set);
    d.zone = Some(fl);
    let target = fl.c_eq_m3 * clim.runoff_m_yr * vol_m3 / e_m_yr;
    let (footprint, tau) = (vol_m3 / l_m, l_m / e_m_yr);
    let water = clim.runoff_m_yr * footprint * tau * 1.0e6 / weather::M_H2O;
    let k = (water / MAX_WATER_MOL).ceil().max(1.0) as i64;
    let mut part = Layer::new(slab.origin, slab.age_ka).with_texture(slab.porosity_pm, slab.grain_log2_um);
    for &(p, n) in &slab.phases {
        part.add(p, n / k)?;
    }
    if part.phases.is_empty() {
        return Ok(());
    }
    for &(p, n) in part.phases.clone().iter() {
        slab.take(p, mul_i64(n, k, "a slab's moles")?)?;
    }
    let before_g = part.solid_mass_g() * k as f64;
    // The zone's box is thick: its water takes the pore volume over the runoff
    // to cross it (`Export::flush_years`), and a step wants that flushed many
    // times (`weather.rs`), so no step is shorter than five of them.
    let flush = f64::from(part.porosity_pm) / 1000.0 * l_m / clim.runoff_m_yr;
    // The residence is hundreds of thousands of years: a run that starts at
    // the soil's 10 yr spends sixteen doublings getting there, so it starts at a
    // 64th of it (a phase that gives more than the step share in that is
    // halved back, as everywhere).
    let zset = Settings {
        first_step_years: set.first_step_years.max(5.0 * flush).max(tau / 64.0),
        min_step_years: set.min_step_years.max(5.0 * flush),
        max_step_share: set.zone_max_step_share,
        ..*set
    };
    // (the cached paths are of a land wet all year: a land with a frozen season runs its own)
    let cached = if set.zone_cache && wet >= 1.0 { zone_run_cached(&mut part, footprint / k as f64, tau, target / k as f64, &key, clim, l_m, set)? } else { None };
    let b = match cached {
        Some(b) => b,
        None => weather_part(&mut part, footprint / k as f64, tau, clim, &zset, Some(target / k as f64))?,
    };
    let kk = k as i128;
    for i in 0..N_EL {
        d.solute_moles[i] += b.out[i] * kk;
        d.drawn_moles[i] += b.drawn[i] * kk;
    }
    d.co2_consumed_mol += b.co2 * kk;
    d.hco3_mol += b.hco3 * kk;
    d.water_mol += b.water * kk;
    d.zone_co2_mol += b.co2 * kk;
    d.steps += b.steps;
    d.zone_runs += 1;
    d.zone_target_eq += target;
    d.zone_eq += b.eq * k as f64;
    if b.eq * (k as f64) < (1.0 - STOP_TOL) * target {
        d.zone_short += 1;
    }
    // What the zone took from the rock is part of the chemical depletion
    // (the soil's own before/after starts from the zone's output).
    d.solid_mass_before_g += before_g - part.solid_mass_g() * k as f64;
    for &(p, n) in &part.phases {
        slab.add(p, mul_i64(n, k, "a weathered slab's moles")?)?;
    }
    Ok(())
}

/// 1/K of a glass, each element rounded down to whole moles, the ferric and
/// ferrous iron each on their own so that the part and the remainder both
/// satisfy `Glass::check`. `None` for no glass or none in the part.
fn glass_part(g: Option<&Glass>, k: i64) -> Option<Glass> {
    let g = g?;
    let mut out = Glass::default();
    for i in 0..N_EL {
        out.el[i] = g.el[i] / k;
    }
    let (f3, f2) = (g.fe3 / k, (g.el[El::Fe as usize] - g.fe3) / k);
    out.el[El::Fe as usize] = f3 + f2;
    out.fe3 = f3;
    if out.is_empty() { None } else { Some(out) }
}

struct Batch {
    out: [i128; N_EL],
    drawn: [i128; N_EL],
    co2: i128,
    hco3: i128,
    water: i128,
    steps: u32,
    /// Cation equivalents (Na + K + 2 Ca + 2 Mg) that left.
    eq: f64,
}

/// The share of the target a zone run may overshoot or fall short of.
// judgment: 2 %. The step control's own error is a few percent (5 % of a
// phase per step), so a closer stop would be no truer.
const STOP_TOL: f64 = 0.02;

/// Cation equivalents in an export's element moles.
fn cations_eq(out: &[i64; N_EL]) -> f64 {
    out[El::Na as usize] as f64 + out[El::K as usize] as f64 + 2.0 * (out[El::Ca as usize] as f64 + out[El::Mg as usize] as f64)
}

/// One soil: `part` (crystalline phases only) of footprint `area_m2`
/// weathered for `tau` years in adaptive steps, one `weather_column_with`
/// call each.
///
/// With `stop` (cation equivalents, the weathering zone's), the run ends when
/// that many have left in the runoff (within `STOP_TOL`: a step that would pass
/// it is cut to the remainder) or at `tau`, whichever is first, and there is no
/// closing step of the rest of the time: after `max_steps` it just ends.
fn weather_part(part: &mut Layer, area_m2: f64, tau: f64, clim: &Climate, set: &Settings, stop: Option<f64>) -> Result<Batch, DenudeError> {
    let init: Vec<(Phase, i64)> = part.phases.clone();
    // THE YEAR: the soil is wet for `wet` of its time, and the year's water
    // passes in that part: a step of `dt` years of the rock's time is `dt x
    // wet` years of the reactions in water that runs `1 / wet` times as fast
    // (the same water per step: runoff x dt). A land wet all year is `wet` 1,
    // and the product and the quotient are then exact.
    let wet = clim.wet_share().min(1.0);
    let gsi0 = part.glass.map_or(0, |g| g.el[El::Si as usize]);
    let mut b = Batch { out: [0; N_EL], drawn: [0; N_EL], co2: 0, hco3: 0, water: 0, steps: 0, eq: 0.0 };
    let mut t = 0.0;
    let mut dt = set.first_step_years.min(tau);
    let mut calls = 0u32;
    // (1e-12: a float tolerance on the end of the run)
    while t < tau * (1.0 - 1e-12) {
        if stop.is_some() && calls >= set.max_steps {
            break;
        }
        let last = stop.is_none() && calls >= set.max_steps;
        let dt_try = if last { tau - t } else { dt.min(tau - t) };
        let snap = part.clone();
        let dt_box = dt_try * wet;
        let st = Setting {
            t_k: clim.t_k,
            runoff_m_per_yr: clim.runoff_m_yr / wet,
            p_co2_atm: clim.p_co2_atm,
            area_m2,
            dt_years: dt_box,
        };
        let mut sol = feed(&st, dt_box);
        if part.glass.is_some() {
            // A glassy soil turns far more CO2 into alkalinity per kg of water
            // than the crystalline rock the 1 mol of carbon (and of O2) per 100
            // mol of water was sized for: the glass's whole share of base
            // cations, at the rate of a mm grain, in a step. Twenty times the
            // headroom (11 mol/kg of carbon) is no content, only a bound the
            // reactions cannot reach; `drawn` below is what they took.
            let c = sol[El::C as usize];
            sol[El::C as usize] += 19 * c;
            sol[El::O as usize] += 4 * 19 * c;
        }
        let ex = weather_column_with(std::slice::from_mut(part), sol, &st, dt_box, &set.model);
        if let Some(e) = ex.refused {
            *part = snap;
            return Err(DenudeError::Weather(e));
        }
        if ex.stop.is_some() {
            *part = snap;
            return Err(DenudeError::Setting("the weathering reservoir ran out"));
        }
        // The largest share of any phase's initial moles this step consumed
        // (the glass's, by its silicon).
        let mut worst = 0.0f64;
        let gsi = |l: &Layer| l.glass.map_or(0, |g| g.el[El::Si as usize]);
        if gsi0 > 0 && gsi(part) < gsi(&snap) {
            worst = (gsi(&snap) - gsi(part)) as f64 / gsi0 as f64;
        }
        for &(p, n0) in &init {
            let was = snap.mol_of(p);
            let now = part.mol_of(p);
            if n0 > 0 && now < was && weather::weathers(p) {
                worst = worst.max((was - now) as f64 / n0 as f64);
            }
        }
        if worst > set.max_step_share && dt_try > set.min_step_years && !last {
            *part = snap;
            dt = (dt_try * 0.5).max(set.min_step_years);
            continue;
        }
        let step_eq = cations_eq(&ex.out);
        if let Some(target) = stop {
            let remaining = target - b.eq;
            if step_eq > remaining * (1.0 + STOP_TOL) && dt_try > set.min_step_years {
                *part = snap;
                dt = (dt_try * (remaining / step_eq).max(0.0)).max(set.min_step_years);
                if dt >= dt_try {
                    dt = (dt_try * 0.5).max(set.min_step_years);
                }
                continue;
            }
        }
        b.eq += step_eq;
        for i in 0..N_EL {
            b.out[i] += ex.out[i] as i128;
            b.drawn[i] += sol[i] as i128 - ex.unspent[i] as i128;
        }
        b.water += ex.water_mol as i128;
        b.co2 += ex.co2_consumed as i128;
        b.hco3 += ex.load[Aq::HCO3 as usize] as i128;
        b.steps += 1;
        calls += 1;
        t += dt_try;
        if stop.is_some_and(|target| b.eq >= target * (1.0 - STOP_TOL)) {
            break;
        }
        dt = if worst < set.max_step_share / 3.0 { dt_try * 2.0 } else { dt_try };
    }
    // The runoff's own water is the sea's: out of both sides.
    b.out[El::H as usize] -= 2 * b.water;
    b.out[El::O as usize] -= b.water;
    b.drawn[El::H as usize] -= 2 * b.water;
    b.drawn[El::O as usize] -= b.water;
    Ok(b)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/denude__tests.rs"]
mod tests;
