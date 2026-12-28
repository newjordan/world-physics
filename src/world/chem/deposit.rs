//! How the sea makes and moves rock: carbonate grows on seeds, hot basalt
//! trades elements with seawater, and the sea's grains settle and are moved.
//!
//! Sources, all read from the extracts named.
//! Most of them are SECOND-HAND: the papers behind the numbers were not
//! obtained, and each place below says whose printing the number is.
//!  * Carbonate precipitation, `carbonate-precipitation.md`: the rate law
//!    v = k (Omega - 1)^n and its (log k, n) are as the BRGM review (Sanjuan &
//!    Girard 1996, R39062, Tables 2b and 2c, report pp. 63-64) printed them
//!    from Burton & Walter 1987 (Geology 15: 111) at 5, 25 and 37 C, Zhong &
//!    Mucci 1989 (Chem. Geol. 78: 283) and Mucci & Morse 1983. None of the
//!    primary papers was read. The Mg statements are the review's account of
//!    Berner 1975 (also second-hand); the homogeneous-nucleation threshold is
//!    Hashim et al. 2025 (Biogeosciences 22: 7149, read) quoting Morse & He
//!    1993.
//!  * Hydrothermal exchange, `hydrothermal.md`: Von Damm 1990 (Annu. Rev.
//!    Earth Planet. Sci. 18: 173) Tables 2a-2c, read as page images by the
//!    extract's author (one reading of a scan, checked against its OCR
//!    layer); Tivey 2007 (Oceanography 20(1): 50) for the 150 C threshold and
//!    the Mg-poor, sulfate-free end-member; Ligi et al. 2013 (Sci. Rep. 3:
//!    2752) and Shalev et al. 2019 for the water, Mg and Ca fluxes, which are
//!    themselves second-hand from Elderfield & Schultz 1996 (not obtained);
//!    Coogan, Seyfried & Pester 2019 for the sulfate fate.
//!  * Settling and threshold of motion, `settling.md` (its weakest extract):
//!    the Ferguson & Church 2004 equation (J. Sed. Res. 74: 933) is restated
//!    in an arXiv paper and a TU Delft thesis; its two shape constants come
//!    from ONE source, a Wikipedia user draft, not from the paper. The Shields
//!    threshold is the Soulsby & Whitehouse 1997 fit, quoted in an open TU
//!    Delft textbook (Miedema), with the grain parameter D* from the
//!    Wikipedia "Shields formula" page; Buffington & Montgomery 1997 (read)
//!    gives the rough-turbulent range it is checked against.
//!
//! What the sea is. The sea is an element vector `[i64; N_EL]` (whole moles,
//! as `quench.rs` holds it): its water as H and O, its salt as Na, Mg, Ca, K,
//! Cl and S (as sulfate), its dissolved inorganic carbon as C. `read_sea`
//! recovers what the carbonate laws need from that vector alone: the mass,
//! the salinity from the chlorine (a conservative tracer: S_R = Cl M_S /
//! X_Cl), the dissolved inorganic carbon from C, the total calcium, and the
//! alkalinity from the charge balance of the conservative ions. Every
//! deposit moves whole moles between the vector and a `Layer` (or the
//! layer's glass), so the layer's elements plus the sea's are the same sum
//! before and after, exactly.
//!
//! Not modelled: the acid the vent fluid carries and the CO2, CH4, H2, Li, Sr
//! and trace metals of the end-member (the extract transcribes none of them
//! as numbers); nucleation (the rate is per unit of seed surface the caller
//! states); dissolution below Omega = 1; cohesion of mud (the Shields fit is
//! for loose grains). Transcendentals go through `libm` only.

use super::layer::{Layer, LayerError};
use super::phase::{atomic_weight, Phase};
use super::reaction::{apply, by_name, ReactionError};
use super::sea;
use crate::world::matter::{El, ELS, N_EL};
use libm::{cbrt, exp, exp10, floor, log, pow, round, sqrt};

/// Seconds in a year. judgment: the Julian year, 365.25 days (as `quench.rs`).
pub const YEAR_S: f64 = 365.25 * 86400.0;

/// What can go wrong. Whatever it is, nothing has been changed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DepositError {
    /// An argument out of range; the string says which.
    Input(&'static str),
    /// Water outside the range the sources cover; the string says which.
    Range(&'static str),
    /// No pH gives the sea's alkalinity (`sea::speciate` found none).
    NoSpeciation,
    /// The rock layer has no glass to give or take elements.
    NoGlass,
    /// The sea lacks the moles an exchange needs of this element.
    ShortSea(El),
    /// A mole count would leave an `i64`.
    Overflow,
    Reaction(ReactionError),
    Layer(LayerError),
}

impl std::fmt::Display for DepositError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            DepositError::Input(s) => write!(f, "{s}"),
            DepositError::Range(s) => write!(f, "outside the sources' range: {s}"),
            DepositError::NoSpeciation => write!(f, "no pH gives the sea's alkalinity"),
            DepositError::NoGlass => write!(f, "the rock layer has no glass"),
            DepositError::ShortSea(e) => write!(f, "the sea lacks the {e:?} the exchange needs"),
            DepositError::Overflow => write!(f, "integer overflow in the exchange"),
            DepositError::Reaction(e) => write!(f, "{e}"),
            DepositError::Layer(e) => write!(f, "invalid layer: {e}"),
        }
    }
}

impl std::error::Error for DepositError {}

impl From<LayerError> for DepositError {
    fn from(e: LayerError) -> Self {
        DepositError::Layer(e)
    }
}

impl From<ReactionError> for DepositError {
    fn from(e: ReactionError) -> Self {
        DepositError::Reaction(e)
    }
}

// ---------------------------------------------------------------------------
// The sea as an element vector
// ---------------------------------------------------------------------------

/// Mass of an element vector in kg: moles x CIAAW atomic weight (helium and
/// neon weigh nothing, as `Layer::mass_g`).
pub fn mass_kg(sea: &[i64; N_EL]) -> f64 {
    let mut g = 0.0;
    for (i, &n) in sea.iter().enumerate() {
        if let Some(w) = atomic_weight(ELS[i]) {
            g += n as f64 * w;
        }
    }
    g / 1000.0
}

fn x_ref(j: sea::Sol) -> f64 {
    sea::REFERENCE[j as usize].x as f64 * 1.0e-7
}

/// Charge (equivalents per mol of chlorine) of the Reference Composition's
/// conservative ions that the element book cannot hold: 2 Sr - Br - F, from
/// Table D.3's mole fractions.
// judgment: they are kept at the reference ratio to chlorine. Left out, the
// charge balance below would be off by 0.73 mmol/kg of 2.3 (Br alone is 0.84).
fn minor_charge_per_cl() -> f64 {
    (2.0 * x_ref(sea::Sol::Sr) - x_ref(sea::Sol::Br) - x_ref(sea::Sol::F)) / x_ref(sea::Sol::Cl)
}

/// Mg/Cl of the Reference Composition (mol/mol).
fn mg_per_cl_ref() -> f64 {
    x_ref(sea::Sol::Mg) / x_ref(sea::Sol::Cl)
}

/// What the carbonate laws read off the sea vector, per kg of the vector's
/// mass (taken as kg of solution).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Water {
    /// Mass of the sea vector, kg.
    pub kg: f64,
    /// Practical salinity from the chlorine: S_R = [Cl] M_S / X_Cl (the
    /// Reference Composition's fixed Cl fraction; TEOS-10 Manual Table D.3),
    /// S_P = S_R / u_PS.
    pub s: f64,
    /// Dissolved inorganic carbon, mol/kg: the C row (the book's only carbon
    /// in the sea).
    pub dic: f64,
    /// Total alkalinity, mol/kg: the charge excess of the conservative ions,
    /// Na + K + 2 Mg + 2 Ca - Cl - 2 S + (2 Sr - Br - F)/Cl x Cl. The S row
    /// counts as sulfate; Fe, Mn and the other elements count as nothing
    /// (iron and manganese leave the oxic sea as hydroxides, taking their
    /// charge with them).
    // judgment: S as sulfate and Fe, Mn uncounted. H2S oxidising to sulfate
    // makes 2 H+ a sulfur, Fe2+ and Mn2+ hydrolysing make 2 H+ each: the
    // convention is the alkalinity of the sea after those have happened.
    pub ta: f64,
    /// Total calcium, mol/kg.
    pub ca: f64,
    /// Mg/Cl of the sea over the Reference Composition's Mg/Cl: 1 for
    /// seawater, 0 for a sea the vents have stripped.
    pub mg_rel: f64,
}

/// Read the sea. Errors if it holds no mass or no chlorine.
pub fn read_sea(sea: &[i64; N_EL]) -> Result<Water, DepositError> {
    let kg = mass_kg(sea);
    if !(kg > 0.0 && kg.is_finite()) {
        return Err(DepositError::Input("the sea holds no mass"));
    }
    let per = |e: El| sea[e as usize] as f64 / kg;
    let cl = per(El::Cl);
    if !(cl > 0.0) {
        return Err(DepositError::Input("the sea holds no chlorine: it is not seawater"));
    }
    let s_r = cl * sea::M_S / x_ref(sea::Sol::Cl);
    let ta = per(El::Na) + per(El::K) + 2.0 * per(El::Mg) + 2.0 * per(El::Ca) - cl - 2.0 * per(El::S)
        + minor_charge_per_cl() * cl;
    Ok(Water {
        kg,
        s: s_r / sea::U_PS,
        dic: per(El::C),
        ta,
        ca: per(El::Ca),
        mg_rel: per(El::Mg) / cl / mg_per_cl_ref(),
    })
}

/// `kg` of seawater of practical salinity `s` with dissolved inorganic carbon
/// `dic` and alkalinity `ta` (mol/kg), as the element vector `read_sea` reads
/// back: the Reference Composition's Na, Mg, Ca, K, Cl and sulfate scaled to
/// `s`, Na trimmed so the alkalinity is `ta`, the carbon as bicarbonate, the
/// rest of the mass water. Sr, Br, F and B have no element row and are left
/// out (their charge is `read_sea`'s `minor_charge_per_cl`).
pub fn seawater_vector(kg: f64, s: f64, dic: f64, ta: f64) -> [i64; N_EL] {
    use sea::Sol;
    let n = sea::composition(s);
    let x = |j: Sol| n[j as usize];
    let conservative = x(Sol::Na) + x(Sol::K) + 2.0 * x(Sol::Mg) + 2.0 * x(Sol::Ca) - x(Sol::Cl) - 2.0 * x(Sol::SO4)
        + minor_charge_per_cl() * x(Sol::Cl);
    let na = x(Sol::Na) + (ta - conservative);
    let mut v = [0.0f64; N_EL];
    v[El::Na as usize] = na;
    v[El::Mg as usize] = x(Sol::Mg);
    v[El::Ca as usize] = x(Sol::Ca);
    v[El::K as usize] = x(Sol::K);
    v[El::Cl as usize] = x(Sol::Cl);
    // SO4 2-: S and 4 O. HCO3-: H, C and 3 O.
    v[El::S as usize] = x(Sol::SO4);
    v[El::C as usize] = dic;
    v[El::H as usize] = dic;
    v[El::O as usize] = 4.0 * x(Sol::SO4) + 3.0 * dic;
    let mut solute_g = 0.0;
    for (i, &m) in v.iter().enumerate() {
        if let Some(w) = atomic_weight(ELS[i]) {
            solute_g += m * w;
        }
    }
    let water_mol = (1000.0 - solute_g) / (2.0 * atomic_weight(El::H).unwrap() + atomic_weight(El::O).unwrap());
    v[El::H as usize] += 2.0 * water_mol;
    v[El::O as usize] += water_mol;
    v.map(|m| round(m * kg) as i64)
}

// ---------------------------------------------------------------------------
// 1. Carbonate precipitation
// ---------------------------------------------------------------------------

/// The two CaCO3 polymorphs that grow from seawater.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Polymorph {
    Calcite,
    Aragonite,
}

impl Polymorph {
    pub const fn phase(self) -> Phase {
        match self {
            Polymorph::Calcite => Phase::Calcite,
            Polymorph::Aragonite => Phase::Aragonite,
        }
    }

    /// The `reaction.rs` entry that moves the moles.
    const fn reaction(self) -> &'static str {
        match self {
            Polymorph::Calcite => "calcite: precipitation from sea ions",
            Polymorph::Aragonite => "aragonite: precipitation from sea ions",
        }
    }
}

/// Burton & Walter 1987 temperatures, C (carbonate-precipitation.md, Tables
/// 2b and 2c rows "t=5C", "t=25C", "t=37C").
pub const BW_T_C: [f64; 3] = [5.0, 25.0, 37.0];

/// Burton & Walter 1987, calcite, synthetic calcite seed, aged Gulf Stream
/// seawater, pCO2 1e-2 atm, Omega 2.5-17: (log10 k, n) with k in
/// mol cm-2 s-1, at 5, 25 and 37 C. Table 2b (BRGM report p. 63): -12.41 and
/// 0.6; -12.97 and 1.9; -12.99 and 2.3. Second-hand: the BRGM review's
/// printing, the paper itself was not read.
pub const BW_CALCITE: [(f64, f64); 3] = [(-12.41, 0.6), (-12.97, 1.9), (-12.99, 2.3)];

/// Burton & Walter 1987, aragonite, synthetic aragonite seed, same water: Table
/// 2c (BRGM report p. 64): -12.22 and 0.4; -11.95 and 1.7; -11.90 and 2.4.
/// Second-hand as above.
pub const BW_ARAGONITE: [(f64, f64); 3] = [(-12.22, 0.4), (-11.95, 1.7), (-11.90, 2.4)];

/// Zhong & Mucci 1989 at 25 C in synthetic seawater of S = 35 and 44, as the
/// BRGM review's Tables 2b and 2c print them: calcite log k -13.20, n 2.58
/// (Omega 1.8-16.1); aragonite log k -12.45, n 2.26 (Omega 1.1-6.2). Not used
/// by the model; the cross-check the tests hold the Burton & Walter law to.
pub const ZM89_CALCITE: (f64, f64) = (-13.20, 2.58);
pub const ZM89_ARAGONITE: (f64, f64) = (-12.45, 2.26);

/// Mucci et al. 1989 (Chem. Geol. 74: 309), aragonite seeds, 25 C: the rate
/// constant per m2 and the order, as Hashim et al. 2025 sect. 4.3 print them
/// ("26.50 umol m-2 h-1"; "1.48 +/- 0.3", "1.5 +/- 0.3"). Test cross-check
/// only.
pub const MUCCI89_ARAGONITE_K_UMOL_M2_H: f64 = 26.50;
pub const MUCCI89_ARAGONITE_N: f64 = 1.5;

/// Seawater range of the sources: Mucci 1983's solubility fit (`sea.rs`) is
/// for S 5-44 and 5-40 C, and Burton & Walter's seawater is S ~ 35.
pub const S_RANGE: (f64, f64) = (5.0, 44.0);
pub const T_RANGE_C: (f64, f64) = (5.0, 40.0);

/// The (log10 k, n) of the rate law v = k (Omega - 1)^n, v in mol cm-2 s-1,
/// at `t_c` degrees C: Burton & Walter's three temperatures joined by straight
/// lines in T, held at the 5 C values below 5 C and the 37 C values above
/// 37 C.
///
/// Which source, and why. Burton & Walter 1987: aged natural (Gulf Stream)
/// seawater, so the Mg, SO4 and organics that inhibit calcite are in the water
/// the constants were measured in; both polymorphs from the same water on
/// seeds of their own kind; and the only read source with temperature. The
/// others were set against it, not used: Mucci & Morse 1983 and Mucci 1986 were
/// run far from saturation (Omega 7.5-14.5, n ~ 3) and miss the surface ocean
/// (Omega_c ~ 5), Zhong & Mucci 1989 are all at 25 C, and Mucci et al. 1989
/// give only aragonite. Zhong & Mucci's seawater rows agree with this law to
/// within a factor 3 over Omega 2.5-6 (the tests print it).
// judgment: straight-line interpolation of log k and n between the three
// temperatures (no source gives the curve between), and holding the end values
// outside 5-37 C (no source gives the law beyond). Interpolating n linearly
// reproduces Hashim et al.'s "reaction order is expected to increase by ~0.066
// per 1 C (Burton and Walter, 1987)": the table's 5 to 25 C slope is 0.065.
// B&W fitted Omega 2.5-17, so below Omega 2.5 the law is extrapolated.
pub fn rate_law(which: Polymorph, t_c: f64) -> (f64, f64) {
    let tab = match which {
        Polymorph::Calcite => &BW_CALCITE,
        Polymorph::Aragonite => &BW_ARAGONITE,
    };
    let t = t_c.clamp(BW_T_C[0], BW_T_C[2]);
    let i = if t <= BW_T_C[1] { 0 } else { 1 };
    let f = (t - BW_T_C[i]) / (BW_T_C[i + 1] - BW_T_C[i]);
    let mix = |a: f64, b: f64| (1.0 - f) * a + f * b;
    (mix(tab[i].0, tab[i + 1].0), mix(tab[i].1, tab[i + 1].1))
}

/// Precipitation rate per unit seed surface, mol cm-2 s-1, at saturation
/// state `omega` and `t_c` degrees C: k (Omega - 1)^n, zero at or below 1.
pub fn rate_mol_cm2_s(which: Polymorph, omega: f64, t_c: f64) -> f64 {
    if !(omega > 1.0) {
        return 0.0;
    }
    let (log_k, n) = rate_law(which, t_c);
    exp10(log_k) * pow(omega - 1.0, n)
}

/// Berner 1975, as the BRGM review (report p. 40) accounts it: at the same
/// saturation state with respect to calcite, seawater's Mg slowed the growth
/// "by a factor greater than 20" relative to Mg-free seawater, and "at low
/// concentrations of Mg (less than 5% that of normal seawater), no retardation
/// of growth rate occurred". Aragonite: "Dissolved magnesium at seawater level
/// appeared to have no effects on the rate of crystal growth of aragonite".
/// Reddy & Wang 1980 and Reddy 1983 saw the same factor, "more than 20", in
/// dilute solution. Second-hand.
pub const MG_FACTOR: f64 = 20.0;
pub const MG_NO_RETARDATION_BELOW: f64 = 0.05;

/// The multiplier on calcite's seawater rate constant when the sea's Mg is
/// the fraction `mg_rel` of seawater's (Mg/Cl against the Reference
/// Composition): 1 at seawater (the Burton & Walter constants already hold
/// seawater's Mg), `MG_FACTOR` at or below 5 % of it. Aragonite's is 1.
// judgment: the sources give the two ends, not the curve between; log-linear
// in the Mg fraction joins them. Above seawater the factor is held at 1 (no
// source above seawater Mg), and "greater than 20" is taken as 20, the bound.
pub fn mg_factor(which: Polymorph, mg_rel: f64) -> f64 {
    match which {
        Polymorph::Aragonite => 1.0,
        Polymorph::Calcite => {
            if !(mg_rel < 1.0) {
                1.0
            } else if !(mg_rel > MG_NO_RETARDATION_BELOW) {
                MG_FACTOR
            } else {
                pow(MG_FACTOR, log(mg_rel) / log(MG_NO_RETARDATION_BELOW))
            }
        }
    }
}

/// Homogeneous precipitation from seawater needs Omega_aragonite of 13 to 19
/// (Hashim et al. 2025 p. 7158, citing Morse & He 1993, Pytkowicz 1973 and Sun
/// et al. 2015; they note surface seawater is below 5). Why the open ocean
/// stays supersaturated: below this there is no new crystal, with no seed
/// surface (`area_m2` = 0) there is no growth, and on a calcite seed the Mg of
/// seawater slows growth `MG_FACTOR`-fold.
pub const NUCLEATION_OMEGA_ARAGONITE: (f64, f64) = (13.0, 19.0);

fn check_range(w: &Water, t_k: f64) -> Result<(), DepositError> {
    if !t_k.is_finite() || t_k - 273.15 < T_RANGE_C.0 || t_k - 273.15 > T_RANGE_C.1 {
        return Err(DepositError::Range("temperature outside 5 to 40 C"));
    }
    if !(w.s >= S_RANGE.0 && w.s <= S_RANGE.1) {
        return Err(DepositError::Range("salinity outside 5 to 44"));
    }
    Ok(())
}

/// The saturation state Omega = [Ca][CO3] / K*sp of the water at `t_k`, for
/// `which`. `sea::speciate` finds the carbonate ion from the water's DIC,
/// alkalinity and salinity; the calcium is the vector's own (`speciate`'s
/// own Omega uses the Reference Composition's).
pub fn omega_of(w: &Water, which: Polymorph, t_k: f64) -> Result<f64, DepositError> {
    let c = sea::speciate(w.dic, w.ta, t_k, w.s).ok_or(DepositError::NoSpeciation)?;
    let ksp = match which {
        Polymorph::Calcite => sea::ksp_calcite(t_k, w.s),
        Polymorph::Aragonite => sea::ksp_aragonite(t_k, w.s),
    };
    Ok(sea::omega(w.ca, c.co3, ksp))
}

/// (Omega_calcite, Omega_aragonite) of the sea vector at `t_k`.
pub fn saturation(sea: &[i64; N_EL], t_k: f64) -> Result<(f64, f64), DepositError> {
    let w = read_sea(sea)?;
    Ok((omega_of(&w, Polymorph::Calcite, t_k)?, omega_of(&w, Polymorph::Aragonite, t_k)?))
}

/// What one call of `precipitate_carbonate` did.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Precipitated {
    /// Moles of CaCO3 moved from the sea to the layer.
    pub mol: i64,
    pub omega_start: f64,
    pub omega_end: f64,
    pub steps: u32,
}

/// Stop within this of saturation: Omega - 1 below it counts as saturated.
const SATURATED_EPS: f64 = 1.0e-6;
/// Most steps one call takes (each is two speciations).
const MAX_STEPS: u32 = 20_000;
/// Share of the Newton estimate of the way to saturation one step may use.
// judgment: 0.01, so Omega - 1 falls by about a hundredth a step near
// saturation; the explicit step then agrees with a fine RK4 of the same law
// to within a percent (a test holds it to that; 0.1 was 7 % off). The
// estimate (Omega - 1)/|dOmega/dx| is a lower bound on the moles to
// saturation (Omega is convex in the moles removed), and no step moves more
// whole moles than it, so the sea is never taken past saturation.
const STEP_SHARE: f64 = 0.01;

/// Grow `which` on `area_m2` of seed surface (the reactive surface of the
/// layer's carbonate grains, or of whatever the caller says carries seeds)
/// for `years` at `t_k`, taking Ca and carbon from `sea` and putting the
/// moles into `layer`.
///
/// Each step reads the sea (`read_sea`), finds Omega from `sea::speciate`
/// and the vector's own calcium, sets the rate k (Omega - 1)^n x `area_m2` (x
/// calcite's `mg_factor` of the sea's Mg), advances by the smaller of the time
/// left and `STEP_SHARE` of the estimated way to saturation, and runs
/// reaction.rs's "precipitation from sea ions" a whole number of times
/// (`apply`; sub-mole remainders carry between steps and are dropped at the
/// end of the call, as `weather.rs` does). Omega is recomputed from the new
/// vector every step, so the growth slows by itself as the water is spent.
/// Growth stops at Omega <= 1 + 1e-6, or when less than one whole mole is
/// left to saturation (a mole is ~1e-5 of Omega in a sea of 1e9 kg); the
/// sea is never taken past saturation. There is no dissolution here.
///
/// Refuses, changing nothing, on an area or time that is not finite and not
/// negative, on water outside S 5-44 or 5-40 C, on a vector with no
/// chlorine, and on a layer that fails its check.
pub fn precipitate_carbonate(
    sea: &mut [i64; N_EL],
    layer: &mut Layer,
    which: Polymorph,
    t_k: f64,
    area_m2: f64,
    years: f64,
) -> Result<Precipitated, DepositError> {
    if !(area_m2 >= 0.0 && area_m2.is_finite()) {
        return Err(DepositError::Input("seed area must be finite and not negative"));
    }
    if !(years >= 0.0 && years.is_finite()) {
        return Err(DepositError::Input("years must be finite and not negative"));
    }
    layer.check()?;
    let w0 = read_sea(sea)?;
    check_range(&w0, t_k)?;
    let t_c = t_k - 273.15;
    let rxn = by_name(which.reaction()).expect("reaction.rs has the precipitation reactions");

    let mut remaining = years * YEAR_S;
    let mut carry = 0.0f64;
    let mut total: i64 = 0;
    let mut steps = 0u32;
    let mut omega_start = f64::NAN;
    let mut omega_end;
    // Work on copies; commit at the end, so a refusal changes nothing.
    let mut s = *sea;
    let mut l = layer.clone();
    loop {
        let w = read_sea(&s)?;
        check_range(&w, t_k)?;
        let om = omega_of(&w, which, t_k)?;
        if omega_start.is_nan() {
            omega_start = om;
        }
        omega_end = om;
        if !(remaining > 0.0) || !(om - 1.0 > SATURATED_EPS) || area_m2 == 0.0 || steps >= MAX_STEPS {
            break;
        }
        let cap = s[El::Ca as usize].min(s[El::C as usize]).min(s[El::O as usize] / 3);
        if cap <= 0 {
            break;
        }
        // mol/s over the whole seed surface.
        let rate = rate_mol_cm2_s(which, om, t_c) * 1.0e4 * area_m2 * mg_factor(which, w.mg_rel);
        if !(rate > 0.0) {
            break;
        }
        // The way to saturation, from the slope of Omega against the moles
        // removed (a CaCO3 takes 1 Ca, 1 DIC and 2 eq of alkalinity).
        let dx = (1.0e-6f64).min(1.0e-3 * w.dic.min(w.ca));
        let w2 = Water { dic: w.dic - dx, ta: w.ta - 2.0 * dx, ca: w.ca - dx, ..w };
        let slope = (om - omega_of(&w2, which, t_k)?) / dx;
        let to_saturation_mol = if slope > 0.0 { (om - 1.0) / slope * w.kg } else { f64::INFINITY };
        if floor(to_saturation_mol) < 1.0 {
            break;
        }
        let dt = remaining.min(STEP_SHARE * to_saturation_mol / rate);
        remaining = if dt >= remaining { 0.0 } else { remaining - dt };
        carry += rate * dt;
        let ext = (floor(carry) as i64).clamp(0, cap.min(floor(to_saturation_mol) as i64));
        if ext > 0 {
            apply(rxn, ext, &mut l, &mut s)?;
            carry -= ext as f64;
            total += ext;
        }
        steps += 1;
    }
    *sea = s;
    *layer = l;
    Ok(Precipitated { mol: total, omega_start, omega_end, steps })
}

// ---------------------------------------------------------------------------
// 2. Hydrothermal exchange
// ---------------------------------------------------------------------------

/// Seawater is heated past this and its Mg and sulfate are lost to the rock
/// (Tivey 2007 p. 54: "As seawater penetrates deeper and is heated to
/// temperatures above ~150C, Mg is removed from the fluid"; anhydrite
/// "precipitates from seawater at temperatures in excess of ~150C"). Below it
/// `vent_exchange` does nothing.
// judgment: a sharp gate at 150 C. The sources give "~150C" and no curve; the
// measured vents (Von Damm Table 2a) start at 273 C, and the end-member does
// not vary with T in 273-355 C beyond the vent-to-vent scatter.
pub const VENT_MIN_K: f64 = 273.15 + 150.0;

/// One vent's measured fluid, Von Damm 1990. Concentrations per kg of fluid:
/// chlorinity, sodium, potassium, calcium and silica (SiO2) and sulfide in
/// mmol, manganese and iron in umol. Mg and sulfate are not stored: the
/// end-member has none (Von Damm p. 179: "Magnesium is assumed to be zero in
/// the pure hydrothermal fluid"; Tivey 2007 Table 1: Mg 0, SO4 0 for mid-ocean
/// ridge fluids).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vent {
    pub name: &'static str,
    pub cl: f64,
    pub na: f64,
    pub k: f64,
    pub ca: f64,
    pub sio2: f64,
    pub h2s: f64,
    pub mn: f64,
    pub fe: f64,
}

/// The four 21 N East Pacific Rise vents (basalt-hosted, no sediment) of Von
/// Damm 1990, as hydrothermal.md transcribes them from the page images:
/// Table 2a (Na, K, Ca, SiO2: NGS 510, 25.8, 20.8, 19.5; OBS 432, 23.2, 15.6,
/// 17.6; SW 439, 23.2, 16.6, 17.3; HG 443, 23.9, 11.7, 15.6), Table 2b (Cl,
/// H2S: 579, 6.6; 489, 7.3; 496, 7.5; 496, 8.4) and Table 2c (Mn, Fe: 1002,
/// 871; 960, 1664; 699, 750; 878, 2429). The extract's own caveat: one
/// reading of a scan, every number checked against the OCR layer.
// judgment: 21 N EPR as the default end-member because it is the classic
// basalt-hosted black-smoker field with every column filled; the other fields
// scatter widely (Ca 9.9-96 mmol/kg across Table 2a), so the global Ca flux
// from this one field is low (the tests print it).
pub const EPR_21N: [Vent; 4] = [
    Vent { name: "21N EPR NGS", cl: 579.0, na: 510.0, k: 25.8, ca: 20.8, sio2: 19.5, h2s: 6.6, mn: 1002.0, fe: 871.0 },
    Vent { name: "21N EPR OBS", cl: 489.0, na: 432.0, k: 23.2, ca: 15.6, sio2: 17.6, h2s: 7.3, mn: 960.0, fe: 1664.0 },
    Vent { name: "21N EPR SW", cl: 496.0, na: 439.0, k: 23.2, ca: 16.6, sio2: 17.3, h2s: 7.5, mn: 699.0, fe: 750.0 },
    Vent { name: "21N EPR HG", cl: 496.0, na: 443.0, k: 23.9, ca: 11.7, sio2: 15.6, h2s: 8.4, mn: 878.0, fe: 2429.0 },
];

/// Von Damm 1990 Table 2a-2c seawater row: chlorinity 541, Na 464, K 9.8, Ca
/// 10.2, SiO2 0.16 mmol/kg, Mg 52.7 mmol/kg, SO4 27.9 mmol/kg. The standard
/// the end-member differences are quoted against; the model uses the sea's
/// own concentrations instead.
pub const VD90_SEAWATER: Vent =
    Vent { name: "seawater", cl: 541.0, na: 464.0, k: 9.8, ca: 10.2, sio2: 0.16, h2s: 0.0, mn: 0.0, fe: 0.0 };
pub const VD90_SEAWATER_MG_MMOL: f64 = 52.7;
pub const VD90_SEAWATER_SO4_MMOL: f64 = 27.9;

/// The end-member fluid, mol per kg, at the chlorinity of the sea it came
/// from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EndMember {
    pub na: f64,
    pub k: f64,
    pub ca: f64,
    pub si: f64,
    pub h2s: f64,
    pub mn: f64,
    pub fe: f64,
}

/// The mean end-member of `vents` at chlorinity `cl_sea` (mol/kg): every
/// species of every vent scaled by cl_sea / (the vent's own chlorinity), then
/// averaged.
// judgment: chlorine is the tracer the rock does not touch. Von Damm:
// "Chlorinities range from approximately one third to twice the seawater
// value" (p. 201), which is phase separation of the fluid, not exchange with
// rock, so the rock's part is each species per unit chlorine. Scaling per vent
// and then averaging keeps each vent's own phase state out of the mean.
pub fn end_member(vents: &[Vent], cl_sea: f64) -> EndMember {
    let n = vents.len() as f64;
    let mut m = EndMember { na: 0.0, k: 0.0, ca: 0.0, si: 0.0, h2s: 0.0, mn: 0.0, fe: 0.0 };
    for v in vents {
        let f = cl_sea / (v.cl * 1.0e-3);
        m.na += v.na * 1.0e-3 * f / n;
        m.k += v.k * 1.0e-3 * f / n;
        m.ca += v.ca * 1.0e-3 * f / n;
        m.si += v.sio2 * 1.0e-3 * f / n;
        m.h2s += v.h2s * 1.0e-3 * f / n;
        m.mn += v.mn * 1.0e-6 * f / n;
        m.fe += v.fe * 1.0e-6 * f / n;
    }
    m
}

/// Oxygen the rock holds per mole of each cation, the oxide it is reported as
/// (`quench.rs`'s convention: the oxide's own oxygen goes with the cation).
// judgment: Na2O, MgO, SiO2, K2O, CaO, FeO, MnO, and sulfate's four O: the
// rock gains or loses a cation with the oxygen of its oxide, and the oxygen of
// all of the sea's sulfate (reduced to sulfide, anhydrite or both) ends in the
// rock. Hydrogen is not moved: the water's H stays in the sea (H4SiO4, H2S
// and the acid are made from the sea's own water).
fn oxygen_with(e: El) -> f64 {
    match e {
        El::Na | El::K => 0.5,
        El::Mg | El::Ca | El::Fe | El::Mn => 1.0,
        El::Si => 2.0,
        _ => 0.0,
    }
}

/// The elements the exchange moves besides oxygen.
const MOVED: [El; 8] = [El::Na, El::Mg, El::Si, El::S, El::K, El::Ca, El::Mn, El::Fe];

/// Net moles of each element the sea gains per kg of fluid circulated through
/// hot basalt, from the sea's own composition: the fluid leaves as `vents`'
/// end-member (Mg and sulfate gone, Na, K, Ca, Si, Mn, Fe and sulfide at the
/// vent's values per unit chlorine), so each species changes by the end-member
/// minus what the sea held, and Mg is all lost. Negative: the rock takes it.
/// Oxygen is the oxide oxygen of the cations and sulfate that went to or came
/// from the rock (`oxygen_with`); hydrogen does not change. For standard
/// seawater these are the end-member minus seawater differences of Von Damm
/// Table 2 (the tests compare them).
pub fn exchange_per_kg(sea: &[i64; N_EL], vents: &[Vent]) -> Result<[f64; N_EL], DepositError> {
    let kg = mass_kg(sea);
    if !(kg > 0.0 && kg.is_finite()) {
        return Err(DepositError::Input("the sea holds no mass"));
    }
    let per = |e: El| sea[e as usize] as f64 / kg;
    let cl = per(El::Cl);
    if !(cl > 0.0) {
        return Err(DepositError::Input("the sea holds no chlorine: it is not seawater"));
    }
    if vents.is_empty() {
        return Err(DepositError::Input("no vents to take an end-member from"));
    }
    let em = end_member(vents, cl);
    let mut d = [0.0f64; N_EL];
    d[El::Na as usize] = em.na - per(El::Na);
    d[El::Mg as usize] = -per(El::Mg);
    d[El::Si as usize] = em.si - per(El::Si);
    // The sea's S is sulfate; the end-member's S is sulfide.
    d[El::S as usize] = em.h2s - per(El::S);
    d[El::K as usize] = em.k - per(El::K);
    d[El::Ca as usize] = em.ca - per(El::Ca);
    d[El::Mn as usize] = em.mn - per(El::Mn);
    d[El::Fe as usize] = em.fe - per(El::Fe);
    let mut o_rock = 4.0 * per(El::S);
    for e in MOVED {
        o_rock += -d[e as usize] * oxygen_with(e);
    }
    d[El::O as usize] = -o_rock;
    Ok(d)
}

/// What one `vent_exchange` did.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VentExchange {
    /// False when the fluid was too cold for the exchange and nothing moved.
    pub hot: bool,
    /// Net element moles the sea gained (negative: gave). The rock's glass
    /// changed by exactly the opposite.
    pub sea_gain: [i64; N_EL],
    /// Moles the end-member asked of the rock's glass that it did not hold,
    /// so the sea got none of them.
    pub short: [i64; N_EL],
}

/// Circulate `fluid_kg` of the sea through hot basalt at `t_k` and let it
/// leave as the 21 N EPR end-member (`EPR_21N`): see `vent_exchange_with`.
pub fn vent_exchange(
    sea: &mut [i64; N_EL],
    rock: &mut Layer,
    fluid_kg: f64,
    t_k: f64,
) -> Result<VentExchange, DepositError> {
    vent_exchange_with(sea, rock, fluid_kg, t_k, &EPR_21N)
}

fn narrow(x: i128) -> Result<i64, DepositError> {
    i64::try_from(x).map_err(|_| DepositError::Overflow)
}

/// Circulate `fluid_kg` of the sea through the rock layer's glass at `t_k`:
/// at or above `VENT_MIN_K` the fluid leaves as the mean end-member of
/// `vents` (`exchange_per_kg`), the sea taking per kg what that gives, whole
/// moles, and the layer's glass giving the exact opposite, oxide oxygen
/// included.
///
/// The rock is the layer's glass: a variable-composition phase can give and
/// take any element, and no read source gives a reaction set for the whole
/// exchange over fixed-formula phases (chlorite is not a phase). So the
/// glass stands for the whole altered rock; a layer without glass is refused.
/// A gain from the rock is limited by what the glass holds (ferric iron stays
/// in it: only ferrous iron leaves), and the shortfall is in `short`; the
/// sea's own loss is limited to what it holds. Mg goes to the rock whole.
/// The sea's and the rock's elements are the same sum before and after,
/// exactly. Below `VENT_MIN_K` nothing moves (`hot` false).
///
/// Refuses, changing nothing, on a layer without glass, a time or mass that is
/// not finite and not negative, more fluid than the sea holds, a sea without
/// chlorine, or a sea too short of oxygen.
pub fn vent_exchange_with(
    sea: &mut [i64; N_EL],
    rock: &mut Layer,
    fluid_kg: f64,
    t_k: f64,
    vents: &[Vent],
) -> Result<VentExchange, DepositError> {
    if !(t_k > 0.0 && t_k.is_finite()) {
        return Err(DepositError::Input("temperature must be above zero kelvin"));
    }
    if !(fluid_kg >= 0.0 && fluid_kg.is_finite()) {
        return Err(DepositError::Input("fluid mass must be finite and not negative"));
    }
    rock.check()?;
    let glass = rock.glass.ok_or(DepositError::NoGlass)?;
    let kg = mass_kg(sea);
    if fluid_kg > kg {
        return Err(DepositError::Input("more fluid than the sea holds"));
    }
    let none = VentExchange { hot: false, sea_gain: [0; N_EL], short: [0; N_EL] };
    if t_k < VENT_MIN_K {
        return Ok(none);
    }
    let per = exchange_per_kg(sea, vents)?;
    let sulfate_mol = fluid_kg * sea[El::S as usize] as f64 / kg;

    let mut gain = [0i128; N_EL];
    let mut short = [0i64; N_EL];
    for e in MOVED {
        let want = round(per[e as usize] * fluid_kg);
        if !(want.abs() < 4.0e18) {
            return Err(DepositError::Overflow);
        }
        let mut g = want as i128;
        if g < 0 {
            // The sea gives: no more than it holds (rounding at fluid = all).
            g = g.max(-(sea[e as usize] as i128));
        } else {
            // The rock gives: no more than the glass holds (ferrous iron only).
            let held = glass.el[e as usize] - if e == El::Fe { glass.fe3 } else { 0 };
            if g > held as i128 {
                short[e as usize] = narrow(g - held as i128)?;
                g = held as i128;
            }
        }
        gain[e as usize] = g;
    }
    let mut o_rock = 4.0 * sulfate_mol;
    for e in MOVED {
        o_rock += -(gain[e as usize] as f64) * oxygen_with(e);
    }
    let o_rock = round(o_rock);
    if !(o_rock.abs() < 4.0e18) {
        return Err(DepositError::Overflow);
    }
    gain[El::O as usize] = -(o_rock as i128);

    // New states, all checked before either is written.
    let mut new_sea = [0i64; N_EL];
    let mut new_glass = glass;
    let mut sea_gain = [0i64; N_EL];
    for i in 0..N_EL {
        new_sea[i] = narrow(sea[i] as i128 + gain[i])?;
        if new_sea[i] < 0 {
            return Err(DepositError::ShortSea(ELS[i]));
        }
        new_glass.el[i] = narrow(glass.el[i] as i128 - gain[i])?;
        sea_gain[i] = narrow(gain[i])?;
    }
    new_glass.check()?;
    *sea = new_sea;
    rock.glass = Some(new_glass);
    Ok(VentExchange { hot: true, sea_gain, short })
}

// ---------------------------------------------------------------------------
// 3. Clastic settling and the threshold of motion
// ---------------------------------------------------------------------------

/// The two shape parameters of the Ferguson & Church 2004 equation. SECOND-
/// HAND, and the weakest numbers in this file: the table is from a Wikipedia
/// user draft (User:Srw2023/Sediment_transport), which cites the paper as
/// 2006 (Crossref: 2004). The paper (GeoScienceWorld, HTTP 403) was not read.
/// Smooth spheres' C1 = 18 is Stokes' own and is also in the arXiv and Delft
/// restatements; the draft's other entries are not checked against anything.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GrainShape {
    /// Stokes constant: w = R g D^2 / (c1 nu) at small D.
    pub c1: f64,
    /// Asymptotic drag coefficient: w = sqrt(4 R g D / (3 c2)) at large D.
    pub c2: f64,
}

/// Smooth spheres (draft table: C1 18, C2 0.4).
pub const SMOOTH_SPHERES: GrainShape = GrainShape { c1: 18.0, c2: 0.4 };
/// Natural grains, sieve diameters (C1 18, C2 1.0): the draft's worked
/// example, and what `settling_velocity` uses.
pub const NATURAL_SIEVE: GrainShape = GrainShape { c1: 18.0, c2: 1.0 };
/// Natural grains, nominal diameters (C1 20, C2 1.1).
pub const NATURAL_NOMINAL: GrainShape = GrainShape { c1: 20.0, c2: 1.1 };
/// The limit for ultra-angular grains (C1 24, C2 1.2).
pub const ULTRA_ANGULAR: GrainShape = GrainShape { c1: 24.0, c2: 1.2 };

/// Kinematic viscosity of fresh water at 20 C, m2/s: "approximately 1.0 x
/// 10^-6" (the Wikipedia draft). No source in the extracts gives seawater's;
/// callers pass their own mu.
pub const NU_FRESH_20C: f64 = 1.0e-6;

/// Fall velocity, m/s, of a grain of diameter `d_m` (sieve diameter, m) and
/// density `rho_s` in water of density `rho_w` (kg/m3) and dynamic viscosity
/// `mu` (Pa s), under gravity `g` (m/s2), by Ferguson & Church 2004 with
/// `NATURAL_SIEVE` constants:
///
///   w = R g D^2 / (C1 nu + sqrt(0.75 C2 R g D^3)),  R = (rho_s - rho_w)/rho_w,
///   nu = mu / rho_w.
///
/// Stokes' law at small D, a constant drag coefficient C2 at large D. A grain
/// no denser than the water, or of no size, does not settle: 0.
pub fn settling_velocity(d_m: f64, rho_s: f64, rho_w: f64, mu: f64, g: f64) -> f64 {
    settling_velocity_shaped(d_m, rho_s, rho_w, mu, g, NATURAL_SIEVE)
}

/// `settling_velocity` with a stated grain shape.
pub fn settling_velocity_shaped(d_m: f64, rho_s: f64, rho_w: f64, mu: f64, g: f64, shape: GrainShape) -> f64 {
    let r = (rho_s - rho_w) / rho_w;
    if !(d_m > 0.0 && r > 0.0 && mu > 0.0 && g > 0.0) {
        return 0.0;
    }
    let nu = mu / rho_w;
    r * g * d_m * d_m / (shape.c1 * nu + sqrt(0.75 * shape.c2 * r * g * d_m * d_m * d_m))
}

/// Stokes' law, the small-grain limit: R g D^2 / (C1 nu).
pub fn stokes_velocity(d_m: f64, rho_s: f64, rho_w: f64, mu: f64, g: f64, shape: GrainShape) -> f64 {
    let r = (rho_s - rho_w) / rho_w;
    if !(d_m > 0.0 && r > 0.0 && mu > 0.0 && g > 0.0) {
        return 0.0;
    }
    r * g * d_m * d_m / (shape.c1 * mu / rho_w)
}

/// The large-grain limit, a constant drag coefficient: sqrt(4 R g D / (3 C2)).
pub fn drag_velocity(d_m: f64, rho_s: f64, rho_w: f64, g: f64, shape: GrainShape) -> f64 {
    let r = (rho_s - rho_w) / rho_w;
    if !(d_m > 0.0 && r > 0.0 && g > 0.0) {
        return 0.0;
    }
    sqrt(4.0 * r * g * d_m / (3.0 * shape.c2))
}

/// The dimensionless grain size D* = d (R g / nu^2)^(1/3) (the Wikipedia
/// "Shields formula" page, attributing it to Van Rijn 1984).
pub fn grain_parameter(d_m: f64, rho_s: f64, rho_w: f64, mu: f64, g: f64) -> f64 {
    let r = (rho_s - rho_w) / rho_w;
    let nu = mu / rho_w;
    d_m * cbrt(r * g / (nu * nu))
}

/// The critical Shields parameter by the Soulsby & Whitehouse 1997 fit as
/// Miedema's open textbook prints it (second-hand; the original was not
/// obtained): 0.30 / (1 + 1.2 D*) + 0.055 (1 - exp(-0.02 D*)). It tends to
/// 0.055 for coarse grains (Buffington & Montgomery 1997: Shields' own ~0.06,
/// Gessler and Miller et al. ~0.045-0.046, a 0.02-0.065 scatter) and to 0.30
/// for fine ones.
pub fn critical_shields(d_star: f64) -> f64 {
    0.30 / (1.0 + 1.2 * d_star) + 0.055 * (1.0 - exp(-0.02 * d_star))
}

/// Brownlie 1981's fit as the same textbook prints it: 0.22 / D*^0.9 + 0.06
/// exp(-17.77 D*^-0.9). Not used by `moves`; the second fit the source gives,
/// with the 0.06 asymptote, for the tests to bracket the first.
pub fn critical_shields_brownlie(d_star: f64) -> f64 {
    let p = pow(d_star, -0.9);
    0.22 * p + 0.06 * exp(-17.77 * p)
}

/// Critical bed shear stress, Pa, for loose grains of diameter `d_m`: the
/// Shields parameter times (rho_s - rho_w) g d. 0 for a grain no denser than
/// the water.
pub fn critical_shear_stress(d_m: f64, rho_s: f64, rho_w: f64, mu: f64, g: f64) -> f64 {
    if !(d_m > 0.0 && rho_s > rho_w && mu > 0.0 && g > 0.0) {
        return 0.0;
    }
    critical_shields(grain_parameter(d_m, rho_s, rho_w, mu, g)) * (rho_s - rho_w) * g * d_m
}

/// Whether a bed shear stress `tau` (Pa) moves loose grains of diameter
/// `d_m`: it exceeds the critical stress. Cohesion is not modelled (fine mud
/// resists more than the loose-grain fit; the source's Hjulstrom diagram shows
/// the rise but its fit has terms the extract leaves undefined).
pub fn moves(d_m: f64, tau: f64, rho_s: f64, rho_w: f64, mu: f64, g: f64) -> bool {
    tau > critical_shear_stress(d_m, rho_s, rho_w, mu, g)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/deposit__tests.rs"]
mod tests;
