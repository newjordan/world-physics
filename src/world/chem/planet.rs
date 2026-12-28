//! The planet-wide tectonic and carbon ledger: how much crust a world's
//! ridges, arcs and plumes make a year, how much CO2 they let out, how much
//! carbon the trenches take down, and the thermostat that settles the climate.
//! The realm (a 240 km map) reads its T and pCO2 from this and adds its own
//! fluxes as its share; it never drives the planet's climate (`realm.rs`
//! v0 did, and its two clocks disagreed by 1e5).
//!
//! Sources, all read from the files named:
//!  * `tectonic-fluxes.md` (TF): Bird 2003 (G3 4, 1027) Table 3 and the
//!    rate histogram computed from its digital steps file, the ridge and the
//!    subduction class; Jagoutz & Kelemen 2015 (review: ridge crust 18-19
//!    km3/yr), Jicha & Jagoutz 2015 (ABSTRACT ONLY; the 152-220 km3/km/Myr
//!    are second-hand, via Jagoutz & Kelemen p. 392), Clift et al. 2009,
//!    Reymer & Schubert 1984 (abstract only), White, Crisp & Spera 2006
//!    (author preprint; rates per 100 km, no global total); Marty &
//!    Tolstikhin 1998 (ABSTRACT ONLY, EarthRef), Burton, Sawyer & Granieri
//!    2013, Kelemen & Manning 2015 (K&M), Plank & Manning 2019 (P&M).
//!  * `ridge-crust.md` (RC): McKenzie, Jackson & Priestley 2005 (T_P 1315 C
//!    makes 7.0 km, 7.1 +/- 0.8 km observed), Langmuir & Forsyth 2007 ("some
//!    6 km").
//!  * `tp-vs-heat.md` (TP): Korenaga 2006 (heat loss Q ~ T^6.52, as
//!    `ridge::HEAT_EXPONENT`), Herzberg et al. 2007 (ambient T_P 1280-1400 C).
//!  * `plate-cooling.md` (PC): Labrosse & Jaupart 2007 (EPSL; author preprint)
//!    eqs 3-6 and Table 1 (the triangular age distribution, half-space
//!    cooling: k 3.15 W/m/K, kappa 8e-7 m2/s, T_M 1333 C, ocean area 3.09e14
//!    m2, oceanic heat loss 29 TW), Jaupart, Labrosse & Mareschal 2007
//!    (Treatise on Geophysics 7; author preprint) eqs 43-46 and 80-83, Table 3
//!    (total heat loss 46 TW, plate cooling of the oceans 29 +/- 1 TW) and
//!    p. 18 (accretion rate 2.85-3.45 km2/yr, 3.34 adopted; maximum age 180
//!    Myr), Parsons 1982 (ABSTRACT ONLY: dA/dt = C0 (1 - t/tm)).
//!  * `climate-co2.md` and `climate.rs`: the thermostat (Caldeira & Kasting
//!    temperature, Walker weathering, Gough's Sun). This module drives
//!    `climate::Thermostat`'s surface and replaces its outgassing
//!    (`V0 x heat x area`, a judgment there) with the tectonic fluxes below.
//!
//! What the model is. Three stocks of carbon in whole moles that never
//! change in sum: the MANTLE (the planet's own carbon: the cosmos's silicate
//! stock of C), the SURFACE (the thermostat's air, sea and carbonate rock) and
//! the SUBDUCTED (the slab's carbon, in transit and stored in the
//! lithosphere). Each step moves whole moles between them:
//!  * ridge, plume, and the wedge's own share of the arc: mantle -> surface;
//!  * the arc's slab share and the metamorphic CO2: subducted -> surface;
//!  * altered crust, sediment and outer-rise carbon: surface -> subducted;
//!  * the part that reaches the convecting mantle: subducted -> mantle;
//!  * silicate weathering and carbonate burial (an input closure, below):
//!    air and sea -> carbonate rock, inside the surface.
//!
//! Tectonic state of an epoch (`Tectonics::new`), given the planet's size,
//! gravity and its heat per area against ours at that epoch (`heat`, as the
//! cosmos's `Home::heat`, 1 = ours):
//!  * ridge length L = L_Bird x R (R = radius against ours);
//!  * the mantle's potential temperature T_P = T_P,Earth x heat^(1/6.52)
//!    (`ridge::ambient_t_p_c`'s law, Korenaga 2006) from McKenzie's 1315 C;
//!  * area of plate made a year S, from the half-space cooling law (PC): with
//!    the ages of the sea floor spread as a triangle, dA/dtau = S (1 -
//!    tau/tau_m), the ocean's heat loss is Q_oc = (4/3) S k T_M
//!    sqrt(tau_m/(pi kappa)) and its area A = S tau_m / 2, so
//!        S = (3 Q_oc / (4 k T_M))^2 pi kappa / (2 A),  tau_m = 2 A / S.
//!    Q_oc is the planet's heat loss, 46 TW x `heat` x R^2 (`heat` is per area,
//!    `Home::heat` = the rock's fire over ours and over the area), times the
//!    ocean's share of it on Earth (29 of 46 TW); A is Earth's ocean (3.09e14
//!    m2) times R^2; T_M is 1333 C times the planet's T_P over Earth's. So S
//!    = S_Earth x heat^(2 - 2/6.52) x R^2 and tau_m = tau_Earth x
//!    heat^-(2 - 2/6.52);
//!  * the mean full rate u = S / (L x the divergent share Bird's table
//!    implies);
//!  * crust = S x the thickness `ridge::ridge` melts at that T_P, that water
//!    and that gravity (the world's own mantle oxides);
//!  * mantle processed = S x the melting column's mass per area (`Ridge::
//!    column_km` x the mantle's density): the mantle that crosses the
//!    triangle's base under each unit of new plate (`ridge.rs` module doc);
//!  * trench length scales as the ridge's and the subducted area as S against
//!    Earth's S (area made = area destroyed, Bird's para 128; K&M's 2.225
//!    km2/yr is Earth's), arc magma = km of trench x per-km
//!    rate x the convergence rate against ours.
//!
//! Carbon of an epoch (`fluxes`):
//!  * ridge CO2 = mantle processed x the source's carbon (mol per kg). The
//!    carbon the melt takes is the carbon of the mantle it melts: a highly
//!    incompatible element goes into the melt whole (batch melting, D ~ 0), so
//!    CO2 out = C_source x mantle mass processed, whatever the melt fraction.
//!    The source's carbon is the planet's own mantle store's: see the
//!    judgments.
//!  * plume CO2 = a share of the ridge's (K&M: within-plate "10-100% of the
//!    ridge flux");
//!  * subducted carbon = altered crust (K&M: 500-600 ppm C x crust thickness x
//!    density x subducted area: their 22-29 Mt C/yr), sediment (a share of the
//!    carbonate buried, K&M 13-23 Mt C/yr), outer-rise peridotite (K&M 4-15,
//!    per area subducted);
//!  * arc CO2 = a share of the subducted carbon from the slab (K&M: 18-43 Mt
//!    C/yr to the air at arc volcanoes of 40-66 in) plus the wedge's own, one
//!    part in four of the slab's (M&T: "approx. 80% of carbon being derived
//!    from the subducting plate"); metamorphic CO2 and the deep return are
//!    further shares of it.
//!
//! WEATHERING IS AN INPUT. The planet's silicate weathering and carbonate
//! burial is a closure `Fn(p_co2_bar, t_k) -> mol/yr`: later the planet's
//! land fraction times a per-area rate from the realm's land model;
//! `walker_weathering` is `climate.rs`'s own law times a land fraction
//! against ours. The thermostat closes on it.
//!
//! Judgments (each marked `judgment:` where used):
//!  * ridge length scales with the radius (no source gives a size law for
//!    plates);
//!  * the ocean's share of a planet's heat loss is Earth's (29 of 46 TW), its
//!    ocean area is Earth's share of the surface (the cosmos gives the water
//!    as a depth over the whole world, not a hypsometry), and its heat loss
//!    follows its radiogenic fire as Earth's does (`Home::heat`);
//!  * the half-space law's T_M follows the planet's T_P (Earth's 1333 C times
//!    T_P over McKenzie's 1315 C): the surface's own temperature is not
//!    subtracted;
//!  * the law's ocean (3.09e14 m2) counts the marginal basins (Jaupart p. 18:
//!    about 0.38 of Sclater's 3.45 km2/yr); `tectonic-fluxes.md` does not say
//!    whether Bird's ridge class does, so Earth's S, rate and crust here are
//!    14% over Bird's;
//!  * Earth's ambient T_P is McKenzie's 1315 C (their melting model gives 7.0
//!    km, and `ridge.rs` reproduces it), not `ridge::T_AMBIENT_EARTH_C` =
//!    1350 C, at which Katz's melting in `ridge.rs` makes 9.3 km and a
//!    production of 28 km3/yr, 1.5 x the review's 18-19 (observed crust 7.1 +/-
//!    0.8 km, `ridge-crust.md`);
//!  * the source's carbon: the book's silicate C is 0.7 wt% (solar-like;
//!    Earth's mantle source holds tens of ppm), so a melt cannot take it
//!    whole. The Earth reference is calibrated so Earth's ridge makes Marty &
//!    Tolstikhin's 2.2e12 mol/yr, and a planet takes that times the richness
//!    of its mantle in the book's own carbon against our cloud's, times how
//!    much of its mantle store is left. A calibration, not a benchmark;
//!  * the shares of the subducted carbon (arc, metamorphic, deep) and the
//!    plume's share of the ridge, each inside the range its source prints;
//!  * the Earth's subducting geometry is K&M's (44,500 km at 0.05 m/yr), the
//!    one their carbon numbers use; Bird's SUB class is a cross-check.
//!
//! Transcendentals go through `libm` only.

use super::climate::{self, Law, Mol, Planet, Steady, Thermostat, P0_BAR, W0_MOL_YR};
use super::mantle;
use super::oxide::Oxides;
use super::phase::atomic_weight;
use super::ridge;
use crate::world::cosmos::{fire, Cosmos, Disc};
use crate::world::matter::{El, KG};
use libm::{exp, floor, log, pow, round, sqrt};
use std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Sourced numbers: Earth's plate boundaries
// ---------------------------------------------------------------------------

/// Bird 2003 Table 3 (TF 1a), "Oceanic Spreading Ridge": total length, km;
/// mean (relative, full) velocity, mm/yr; area production, m2/s.
pub const BIRD_RIDGE_KM: f64 = 67_338.0;
pub const BIRD_RIDGE_MM_YR: f64 = 46.6;
pub const BIRD_RIDGE_M2_S: f64 = 0.095348;
/// The same table, "Subduction Zone": length km, mean velocity mm/yr, area
/// destruction m2/s.
pub const BIRD_SUB_KM: f64 = 51_310.0;
pub const BIRD_SUB_MM_YR: f64 = 62.3;
pub const BIRD_SUB_M2_S: f64 = 0.086516;
/// Seconds in a year as TF converts Bird's area production ("x 31.5576 Ms/yr").
pub const YEAR_S: f64 = 31_557_600.0;
/// The divergent component's length-weighted mean over the ridge steps, mm/yr
/// (TF 1a, computed by its author from Bird's PB2002 steps file).
pub const BIRD_RIDGE_DIVERGENT_MM_YR: f64 = 44.68;

/// Bird's ridge rate histogram (TF 1a, computed from the steps file by that
/// file's author): (lo, hi) of the full relative rate in mm/yr and the km of
/// ridge in the bin. The last bin is ">= 170", maximum 202.1.
pub const BIRD_RATE_BINS: [(f64, f64, f64); 17] = [
    (0.0, 10.0, 5905.0),
    (10.0, 20.0, 10437.0),
    (20.0, 30.0, 10780.0),
    (30.0, 40.0, 10577.0),
    (40.0, 50.0, 3424.0),
    (50.0, 60.0, 5363.0),
    (60.0, 70.0, 5801.0),
    (70.0, 80.0, 5286.0),
    (80.0, 90.0, 2329.0),
    (90.0, 100.0, 1807.0),
    (100.0, 110.0, 590.0),
    (110.0, 120.0, 714.0),
    (120.0, 130.0, 945.0),
    (130.0, 140.0, 1175.0),
    (140.0, 150.0, 1510.0),
    (150.0, 160.0, 547.0),
    (170.0, 202.1, 120.0),
];

/// Labrosse & Jaupart 2007 Table 1 (PC 2b), the half-space law's Earth: the
/// rock's conductivity W/m/K and diffusivity m2/s, the mantle's temperature
/// under the ridge axis C ("T_m", Parsons & Sclater's 1333 C; the surface is
/// at 0), the ocean's area m2 (273e6 + 27e6 km2 of marginal basins is
/// Jaupart's 300e6) and the maximum age Myr ("a_max 180 Ma").
pub const LJ_K_W_M_K: f64 = 3.15;
pub const LJ_KAPPA_M2_S: f64 = 8.0e-7;
pub const LJ_T_M_C: f64 = 1333.0;
pub const LJ_OCEAN_AREA_M2: f64 = 3.09e14;
pub const LJ_TAU_MAX_MYR: f64 = 180.0;
/// Jaupart, Labrosse & Mareschal 2007 (PC 2c, 3, 5): Earth's total heat loss
/// 46 TW (Table 3, p. 76: 43-49) and the oceans' by plate cooling alone
/// 29 +/- 1 TW (eq 46, p. 19; 32 +/- 2 with the hot spots), TW.
pub const JLM_TOTAL_TW: f64 = 46.0;
pub const JLM_OCEAN_PLATE_TW: f64 = 29.0;
/// The sea floor's area production on Earth, km2/yr (PC 2c, 3; Jaupart p.
/// 18): Cogne & Humler 2.85, Rowley 2.96, Becker 3.0-3.12, the 3.34 Jaupart
/// uses (300e6 km2, 180 Myr), Sclater's 3.45 (with marginal basins).
pub const JLM_S_KM2_YR: (f64, f64, f64) = (2.85, 3.34, 3.45);
/// Earth's mean oceanic heat flux without hot spots, mW/m2 (Jaupart Table 12,
/// p. 82: 94; Labrosse & Jaupart p. 5 "100").
pub const JLM_OCEAN_FLUX_MW_M2: f64 = 94.0;

/// Jagoutz & Kelemen 2015 p. 390 (TF 1d): the review's global ocean-crust
/// production at ridges, km3/yr ("~18-19").
pub const JK_CRUST_KM3_YR: (f64, f64) = (18.0, 19.0);
/// The thicknesses that bracket it (TF 1d, from RC): Langmuir & Forsyth 2007
/// "some 6 km"; McKenzie et al. 2005 "7.1 +/- 0.8 km"; their T_P (p. 342)
/// is 1315 C for 7.0 km.
pub const LF_CRUST_KM: f64 = 6.0;
pub const MCKENZIE_CRUST_KM: (f64, f64) = (7.1, 0.8);
pub const MCKENZIE_T_P_C: f64 = 1315.0;

/// Arc magma per km of trench, km3/km/Myr (TF 2): Jicha & Jagoutz 2015 via
/// Jagoutz & Kelemen p. 392, intraoceanic arcs "152 and 220"; Clift et al.
/// 2009 "94" (3.8 km3/yr; as low as 50, 2.0 km3/yr); Reymer & Schubert 1984
/// "20 to 40".
pub const JICHA_ARC_KM3_KM_MYR: (f64, f64) = (152.0, 220.0);
pub const CLIFT_ARC_KM3_KM_MYR: (f64, f64) = (50.0, 94.0);
pub const REYMER_ARC_KM3_KM_MYR: (f64, f64) = (20.0, 40.0);

// ---------------------------------------------------------------------------
// Sourced numbers: carbon
// ---------------------------------------------------------------------------

/// Marty & Tolstikhin 1998 abstract (TF 4a; abstract only): ridges (2.2 +/-
/// 0.9) x 10^12 mol/yr; arcs ~2.5 x 10^12 with "approx. 80%" from the
/// subducting plate; plumes <= 3 x 10^12; global 6 x 10^12 (4-10 x 10^12).
pub const MT_RIDGE_MOL_YR: f64 = 2.2e12;
pub const MT_RIDGE_SIGMA_MOL_YR: f64 = 0.9e12;
pub const MT_ARC_MOL_YR: f64 = 2.5e12;
pub const MT_ARC_FROM_SLAB: f64 = 0.80;
pub const MT_PLUME_MAX_MOL_YR: f64 = 3.0e12;
pub const MT_GLOBAL_MOL_YR: (f64, f64, f64) = (4.0e12, 6.0e12, 10.0e12);

/// Kelemen & Manning 2015 Table 1 (TF 4c), Mt C/yr (min, max): carbon into
/// subduction zones; total outputs; output to the air at arc volcanoes;
/// diffuse output in arc systems (max "12 or more?"); ridges and ocean
/// islands. Text (p. 1-2, 7): altered crust 22-29, sediment 13-23, outer
/// rise 4-15, total 39-66; AOC 500-600 ppm C at 0.05 m/yr over 44,500 km.
pub const KM_IN_MT_C: (f64, f64) = (40.0, 66.0);
pub const KM_OUT_MT_C: (f64, f64) = (14.0, 66.0);
pub const KM_ARC_AIR_MT_C: (f64, f64) = (18.0, 43.0);
pub const KM_ARC_DIFFUSE_MT_C: (f64, f64) = (4.0, 12.0);
pub const KM_RIDGE_OI_MT_C: (f64, f64) = (8.0, 42.0);
pub const KM_AOC_MT_C: (f64, f64) = (22.0, 29.0);
pub const KM_SED_MT_C: (f64, f64) = (13.0, 23.0);
pub const KM_OUTER_RISE_MT_C: (f64, f64) = (4.0, 15.0);
pub const KM_AOC_PPM_C: (f64, f64) = (500.0, 600.0);
pub const KM_TRENCH_KM: f64 = 44_500.0;
pub const KM_SPEED_M_YR: f64 = 0.05;
/// K&M p. 7: within-plate volcanism "probably 10-100% of the ridge flux".
pub const KM_PLUME_SHARE: (f64, f64) = (0.10, 1.00);

/// Plank & Manning 2019 Box 1 (TF 4d), Mt C/yr: inputs 82 +/- 14, outputs
/// 79 +/- 9 (MORB 16, arcs 23, intraplate 40); arcs "27 (+23/-16)%" of the
/// input.
pub const PM_IN_MT_C: (f64, f64) = (82.0, 14.0);
pub const PM_OUT_MT_C: (f64, f64) = (79.0, 9.0);
pub const PM_MORB_MT_C: f64 = 16.0;
pub const PM_ARC_MT_C: f64 = 23.0;
pub const PM_INTRAPLATE_MT_C: f64 = 40.0;

/// Burton et al. 2013 (TF 4b), Mt CO2/yr: mid-ocean ridges 97 +/- 40
/// (via M&T), subaerial volcanoes 540, all volcanic 637. K&M's SI calls the
/// 540 too high; it is NOT a benchmark here.
pub const BURTON_MOR_MT_CO2: (f64, f64) = (97.0, 40.0);
pub const BURTON_SUBAERIAL_MT_CO2: f64 = 540.0;

// ---------------------------------------------------------------------------
// Judgments
// ---------------------------------------------------------------------------

/// The altered crust's carbon, ppm by mass: the middle of K&M's 500-600.
// judgment: 550.
pub const AOC_PPM_C: f64 = 550.0;
/// Earth's subducted area, km2/yr: K&M's 44,500 km x 0.05 m/yr.
pub fn km_subducted_km2_yr() -> f64 {
    KM_TRENCH_KM * KM_SPEED_M_YR * 1.0e-3
}
/// Outer-rise carbon per unit of plate subducted, Mt C/yr per km2/yr: K&M's
/// mid 4-15 (9.5) over their 44,500 km x 0.05 m/yr (2.225 km2/yr).
// judgment: the middle of the range, proportional to the area subducted.
pub fn outer_rise_mt_c_per_km2_yr() -> f64 {
    0.5 * (KM_OUTER_RISE_MT_C.0 + KM_OUTER_RISE_MT_C.1) / km_subducted_km2_yr()
}
/// Sediment's share of the carbonate buried: K&M's mid 13-23 (18) over the
/// present burial W0 = 6.67e12 mol/yr (`climate::W0_MOL_YR`, Royer et al.
/// 2014 Table A3) in Mt C.
// judgment: the share is constant (a property of the margins, not of the
// climate); the sediment follows the burial.
pub fn sediment_share_of_burial() -> f64 {
    0.5 * (KM_SED_MT_C.0 + KM_SED_MT_C.1) / mol_to_mt_c(W0_MOL_YR)
}
/// The plume's share of the ridge CO2: the middle of K&M's 10-100%.
// judgment: 0.55, and the same share on every planet.
pub const PLUME_SHARE: f64 = 0.55;
/// Of the carbon the trenches take, the shares that leave again.
// judgment: each inside the range its source prints, and summing to 0.79 so
// that 0.21 stays in the lithosphere: the arc's slab carbon 0.46 (K&M: 18-43
// of 40-66 to the air at arcs, P&M 23 of 82); the metamorphic CO2 0.18 (K&M's
// "metamorphic reactions", no number printed; it is what brings Earth's total
// to Royer's 6.67e12 mol/yr and P&M's 79 +/- 9 Mt C/yr); the part that
// reaches the convecting mantle 0.15 (K&M: 0.0001-52 Mt C/yr).
pub const ARC_SLAB_SHARE: f64 = 0.46;
pub const META_SHARE: f64 = 0.18;
pub const DEEP_SHARE: f64 = 0.15;
/// Arc magma per km of trench on Earth, km3/km/Myr: the middle of Jicha &
/// Jagoutz's 152-220 for intraoceanic arcs.
// judgment: global compilations (Clift 50-94, Reymer & Schubert 20-40) are
// 2 to 9 x lower; the sources disagree and nothing here depends on the
// choice but the arc's volume (the arc's carbon is set from the slab's).
pub const ARC_KM3_KM_MYR: f64 = 0.5 * (JICHA_ARC_KM3_KM_MYR.0 + JICHA_ARC_KM3_KM_MYR.1);
/// Every epoch is twenty million years (geology.rs, `young_islands`).
pub const EPOCH_YEARS: f64 = 2.0e7;
// judgment: sub-steps of 0.05 of the surface carbon over the fastest flux,
// as `climate::Thermostat::step`.
const STEP_SHARE: f64 = 0.05;
/// Our Earth's mantle, as a share of its mass: `Home::core` "(ours: 325)"
/// thousandths of its weight is metal.
const EARTH_MANTLE_SHARE: f64 = 1.0 - 0.325;
/// An Earth's weight, kg (`climate.rs` EARTH_KG: Wang, Lineweaver & Ireland
/// 2018, 5972.2 x 10^21 kg).
const EARTH_KG: f64 = 5.9722e24;

/// Carbon's atomic weight, g/mol (`phase::atomic_weight`).
pub fn c_weight() -> f64 {
    atomic_weight(El::C).unwrap()
}

/// Megatons of carbon to moles.
pub fn mt_c_to_mol(mt: f64) -> f64 {
    mt * 1.0e12 / c_weight()
}

/// Moles of carbon to megatons of carbon.
pub fn mol_to_mt_c(mol: f64) -> f64 {
    mol * c_weight() / 1.0e12
}

// ---------------------------------------------------------------------------
// The planet
// ---------------------------------------------------------------------------

/// What a planet gives the ledger: the thermostat's `Planet`, its own mantle,
/// and its mantle's carbon.
#[derive(Clone, Debug)]
pub struct Spec {
    pub planet: Planet,
    /// The world's mantle, oxide wt% (`mantle::silicate_oxides`): the ridge
    /// melts its own.
    pub mantle: Oxides,
    /// The mass of its mantle, kg.
    pub mantle_kg: f64,
    /// The carbon of its mantle, whole moles: the cosmos's silicate C stock.
    pub mantle_c_mol: Mol,
    /// Its mantle's C per kg against our cloud's (1 = ours).
    pub richness: f64,
    /// The carbon one kg of processed source mantle gives its melt, mol/kg,
    /// at the start (the Earth calibration times `richness`).
    pub c_src_mol_kg: f64,
}

/// The reference: our cloud's world as the cosmos makes it (Sossi disc), its
/// mantle's oxides and its mantle's carbon per kg (the ratio does not depend
/// on the body).
fn reference() -> (Oxides, f64) {
    let c = Cosmos::ours_with(1, Disc::Sossi2022);
    let b = c.bodies[c.home.index];
    let frac = mantle::silicate_stock(&b)[El::C as usize] as f64 / b.mantle().max(1) as f64;
    (mantle::silicate_oxides(&b), frac)
}

impl Spec {
    /// The carbon of an Earth-like mantle source that makes Marty &
    /// Tolstikhin's ridge flux on Earth's tectonics, mol/kg (a calibration).
    fn earth_c_src(ox: &Oxides) -> f64 {
        let s = Spec { planet: Planet::EARTH, mantle: *ox, mantle_kg: 1.0, mantle_c_mol: 0, richness: 1.0, c_src_mol_kg: 0.0 };
        MT_RIDGE_MOL_YR / Tectonics::new(&s, 1.0).mantle_kg_yr
    }

    /// Our Earth: its heat, size, air and sea (`Planet::EARTH`), a mantle of
    /// our cloud's stone and the carbon of our cloud's silicate.
    pub fn earth() -> Spec {
        let (ox, frac) = reference();
        let mantle_kg = EARTH_KG * EARTH_MANTLE_SHARE;
        let mol = round(frac * mantle_kg * 1000.0 / c_weight()) as Mol;
        Spec { planet: Planet::EARTH, mantle: ox, mantle_kg, mantle_c_mol: mol, richness: 1.0, c_src_mol_kg: Spec::earth_c_src(&ox) }
    }

    /// The realm's world of a cosmos: its size, heat, gravity, its own mantle
    /// oxides, and its mantle's own carbon (the cosmos's silicate C).
    pub fn of_cosmos(c: &Cosmos) -> Spec {
        let b = &c.bodies[c.home.index];
        let (ref_ox, ref_frac) = reference();
        let mantle_kg = b.mantle().max(1) as f64 * KG as f64;
        let c_kg = mantle::silicate_stock(b)[El::C as usize] as f64 * KG as f64;
        let richness = c_kg / mantle_kg / ref_frac;
        Spec {
            planet: Planet::of(c),
            mantle: mantle::silicate_oxides(b),
            mantle_kg,
            mantle_c_mol: round(c_kg * 1000.0 / c_weight()) as Mol,
            richness,
            c_src_mol_kg: Spec::earth_c_src(&ref_ox) * richness,
        }
    }
}

/// The world's tectonic state in one epoch.
#[derive(Clone, Debug, PartialEq)]
pub struct Tectonics {
    /// Interior heat per area against ours now (`Home::heat` / 1000).
    pub heat: f64,
    /// The ambient mantle's potential temperature, C.
    pub t_p_c: f64,
    /// The half-space law's mantle temperature under the ridge axis, C.
    pub t_m_c: f64,
    /// Ridge length, km.
    pub ridge_km: f64,
    /// The oceans' heat loss by plate cooling, TW, and the ocean's area, km2.
    pub ocean_heat_tw: f64,
    pub ocean_area_km2: f64,
    /// The sea floor's maximum age, Myr (triangular age distribution).
    pub tau_m_myr: f64,
    /// Mean full (relative) spreading rate, mm/yr.
    pub full_rate_mm_yr: f64,
    /// Area of plate made at ridges, km2/yr: the law's S.
    pub area_km2_yr: f64,
    /// The ridge's crust thickness, km; the melting column's height, km; the
    /// mean melt fraction.
    pub crust_km: f64,
    pub column_km: f64,
    pub mean_f: f64,
    /// Crust made a year: km3 and kg.
    pub crust_km3_yr: f64,
    pub crust_kg_yr: f64,
    /// Mantle processed a year, kg.
    pub mantle_kg_yr: f64,
    /// Trench length, km, and the area of plate subducted, km2/yr.
    pub trench_km: f64,
    pub subducted_km2_yr: f64,
    /// Mean convergence rate, mm/yr.
    pub convergence_mm_yr: f64,
    /// Arc magma, km3/yr.
    pub arc_km3_yr: f64,
}

/// Bird's ridge area production, km2/yr (0.095348 m2/s).
pub fn bird_ridge_km2_yr() -> f64 {
    BIRD_RIDGE_M2_S * YEAR_S / 1.0e6
}

/// S_Bird / (L_Bird x u_Bird): the share of the ridges' relative velocity
/// that opens the ridge (Bird's area production over his length times mean
/// velocity). TF's own mean of the divergent component over 46.6 is 0.9588.
pub fn divergent_share() -> f64 {
    bird_ridge_km2_yr() / (BIRD_RIDGE_KM * BIRD_RIDGE_MM_YR * 1.0e-6)
}

/// The oceans' share of a planet's heat loss: Earth's plate cooling over
/// Earth's total (29 / 46 TW).
// judgment: the same share on every planet.
pub fn ocean_heat_share() -> f64 {
    JLM_OCEAN_PLATE_TW / JLM_TOTAL_TW
}

/// The area of sea floor made a year, m2/s, for a triangular age distribution
/// that loses `q_oc_w` watts through `area_m2` of ocean over a mantle `t_m_c`
/// degrees above the surface: Labrosse & Jaupart eqs 4-5 solved for S,
/// S = (3 Q / (4 k T_M))^2 pi kappa / (2 A).
pub fn plate_production_m2_s(q_oc_w: f64, area_m2: f64, t_m_c: f64) -> f64 {
    let x = 3.0 * q_oc_w / (4.0 * LJ_K_W_M_K * t_m_c);
    x * x * PI * LJ_KAPPA_M2_S / (2.0 * area_m2)
}

/// The maximum age of the sea floor, Myr, when `s_m2_s` of it is made a year
/// and the ocean is `area_m2` (the triangle's area is S tau_m / 2).
pub fn max_age_myr(s_m2_s: f64, area_m2: f64) -> f64 {
    2.0 * area_m2 / s_m2_s / YEAR_S * 1.0e-6
}

/// Earth's sea-floor production by the law, km2/yr: 29 TW through 3.09e14 m2
/// over 1333 C. It is the unit the other planets' S, rate and subducted area
/// are measured in.
pub fn earth_production_km2_yr() -> f64 {
    plate_production_m2_s(JLM_OCEAN_PLATE_TW * 1.0e12, LJ_OCEAN_AREA_M2, LJ_T_M_C) * YEAR_S * 1.0e-6
}

/// The mean full spreading rate Earth's ridge needs for that, mm/yr: S over
/// Bird's ridge length and his divergent share.
pub fn earth_full_rate_mm_yr() -> f64 {
    earth_production_km2_yr() / (BIRD_RIDGE_KM * divergent_share()) * 1.0e6
}

impl Tectonics {
    /// The state of a planet whose heat per area (against ours now) is `heat`.
    pub fn new(spec: &Spec, heat: f64) -> Tectonics {
        let h = heat.max(1.0e-3);
        let area_rel = spec.planet.area;
        let ridge_km = BIRD_RIDGE_KM * sqrt(area_rel);
        let t_p = MCKENZIE_T_P_C * pow(h, 1.0 / ridge::HEAT_EXPONENT);
        // The sea floor's production from the half-space cooling law (module
        // doc): the planet's heat loss is Earth's 46 TW x heat per area x its
        // area, the oceans' share of it is Earth's, the ocean is Earth's
        // share of the area, and the mantle under the ridge is Earth's 1333 C
        // times T_P over Earth's (judgments, listed in the module doc).
        let q_oc_tw = ocean_heat_share() * JLM_TOTAL_TW * h * area_rel;
        let ocean_m2 = LJ_OCEAN_AREA_M2 * area_rel;
        let t_m = LJ_T_M_C * t_p / MCKENZIE_T_P_C;
        let s_m2_s = plate_production_m2_s(q_oc_tw * 1.0e12, ocean_m2, t_m);
        let area = s_m2_s * YEAR_S * 1.0e-6;
        let tau_m = max_age_myr(s_m2_s, ocean_m2);
        // judgment: the ridge is as long as Bird's times the radius, so the
        // rate is what makes S over it.
        let full_rate = area / (ridge_km * divergent_share()) * 1.0e6;
        let set = ridge::Settings::default().on_gravity(spec.planet.gravity * 1000.0);
        let rd = ridge::ridge(t_p, ridge::H2O_MOR_PPM, &spec.mantle, &set);
        let (crust_km, column_km, mean_f) = if rd.melts { (rd.crust_km, rd.column_km, rd.mean_f) } else { (0.0, 0.0, 0.0) };
        let crust_km3 = area * crust_km;
        let ratio = area / earth_production_km2_yr();
        let trench = KM_TRENCH_KM * sqrt(area_rel);
        let subducted = km_subducted_km2_yr() * ratio;
        let conv = subducted / trench * 1.0e6;
        Tectonics {
            heat: h,
            t_p_c: t_p,
            t_m_c: t_m,
            ridge_km,
            ocean_heat_tw: q_oc_tw,
            ocean_area_km2: ocean_m2 * 1.0e-6,
            tau_m_myr: tau_m,
            full_rate_mm_yr: full_rate,
            area_km2_yr: area,
            crust_km,
            column_km,
            mean_f,
            crust_km3_yr: crust_km3,
            crust_kg_yr: crust_km3 * 1.0e9 * ridge::RHO_CRUST,
            mantle_kg_yr: area * 1.0e6 * column_km * 1.0e3 * ridge::RHO_MANTLE,
            trench_km: trench,
            subducted_km2_yr: subducted,
            convergence_mm_yr: conv,
            arc_km3_yr: ARC_KM3_KM_MYR * trench * 1.0e-6 * conv / (KM_SPEED_M_YR * 1.0e3),
        }
    }

    /// Bird's rate histogram scaled to this planet: (lo, hi mm/yr, km of
    /// ridge) with every rate times `full_rate / 46.6` and every length times
    /// the ridge's against Bird's.
    pub fn rate_bins(&self) -> Vec<(f64, f64, f64)> {
        let (fr, fl) = (self.full_rate_mm_yr / BIRD_RIDGE_MM_YR, self.ridge_km / BIRD_RIDGE_KM);
        BIRD_RATE_BINS.iter().map(|&(a, b, km)| (a * fr, b * fr, km * fl)).collect()
    }
}

/// The mean of Bird's histogram (bin mid-points weighted by length), mm/yr.
pub fn histogram_mean_mm_yr() -> f64 {
    let (mut s, mut l) = (0.0, 0.0);
    for &(a, b, km) in BIRD_RATE_BINS.iter() {
        s += 0.5 * (a + b) * km;
        l += km;
    }
    s / l
}

// ---------------------------------------------------------------------------
// The fluxes
// ---------------------------------------------------------------------------

/// The carbon fluxes of an epoch, mol/yr.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Fluxes {
    /// Mantle -> surface.
    pub ridge: f64,
    pub plume: f64,
    pub arc_mantle: f64,
    /// Subducted -> surface.
    pub arc_slab: f64,
    pub metamorphic: f64,
    /// Surface -> subducted.
    pub aoc: f64,
    pub sediment: f64,
    pub outer_rise: f64,
    /// Subducted -> mantle.
    pub deep: f64,
    /// The weathering and burial the closure gave (air and sea -> rock).
    pub weathering: f64,
}

impl Fluxes {
    /// Everything that reaches the air and the sea from below.
    pub fn out(&self) -> f64 {
        self.ridge + self.plume + self.arc_mantle + self.arc_slab + self.metamorphic
    }
    /// The carbon the trenches take down.
    pub fn into_slab(&self) -> f64 {
        self.aoc + self.sediment + self.outer_rise
    }
    /// The arc's CO2, all of it.
    pub fn arc(&self) -> f64 {
        self.arc_mantle + self.arc_slab
    }
}

/// The carbon fluxes of a planet in a tectonic state, given the carbon it is
/// burying (`weathering_mol_yr`, the closure's value) and the share of its
/// original mantle carbon that is left (`mantle_left`, 1 at the start).
pub fn fluxes(spec: &Spec, tect: &Tectonics, weathering_mol_yr: f64, mantle_left: f64) -> Fluxes {
    let ridge = tect.mantle_kg_yr * spec.c_src_mol_kg * mantle_left;
    // The altered crust's carbon: area subducted x thickness x density x ppm.
    let aoc = tect.subducted_km2_yr * 1.0e6 * tect.crust_km * 1.0e3 * ridge::RHO_CRUST * AOC_PPM_C * 1.0e-6 * 1000.0 / c_weight();
    let sediment = sediment_share_of_burial() * weathering_mol_yr;
    let outer = mt_c_to_mol(outer_rise_mt_c_per_km2_yr() * tect.subducted_km2_yr);
    let inn = aoc + sediment + outer;
    let arc_slab = ARC_SLAB_SHARE * inn;
    Fluxes {
        ridge,
        plume: PLUME_SHARE * ridge,
        arc_mantle: arc_slab * (1.0 / MT_ARC_FROM_SLAB - 1.0),
        arc_slab,
        metamorphic: META_SHARE * inn,
        aoc,
        sediment,
        outer_rise: outer,
        deep: DEEP_SHARE * inn,
        weathering: weathering_mol_yr,
    }
}

/// Climate.rs's own weathering law (Walker, Hays & Kasting 1981) on a planet
/// of this area, times a land fraction against ours (1 = ours): the default
/// closure. mol/yr from (pCO2 bar, surface K).
pub fn walker_weathering(planet: Planet, land_rel: f64) -> impl Fn(f64, f64) -> f64 {
    let t0 = climate::surface_temp_k(P0_BAR, 1.0);
    move |p, t| W0_MOL_YR * planet.area * land_rel * climate::weathering_factor(Law::Walker1981, p, t, t0)
}

/// The CO2 and surface temperature at which the carbon the tectonics give
/// the surface equals the carbon the closure buries, under starlight
/// `solar` against ours: the thermostat's steady state for these fluxes.
/// `None` if they are equal nowhere between 1e-9 and 0.1 bar.
pub fn steady_state(spec: &Spec, tect: &Tectonics, solar: f64, w: &dyn Fn(f64, f64) -> f64) -> Option<Steady> {
    let g = |lnp: f64| {
        let p = exp(lnp);
        let wp = w(p, climate::surface_temp_k(p, solar));
        wp - fluxes(spec, tect, wp, 1.0).out()
    };
    let (mut lo, mut hi) = (log(1.0e-9), log(0.1));
    if !(g(lo) < 0.0 && g(hi) > 0.0) {
        return None;
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if g(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let p = exp(0.5 * (lo + hi));
    let t = climate::surface_temp_k(p, solar);
    Some(Steady { p_co2_bar: p, t_k: t, in_fit: climate::in_fit(p, t), frozen: t < climate::FIT_T_MIN_K })
}

// ---------------------------------------------------------------------------
// The ledger
// ---------------------------------------------------------------------------

/// Whole moles moved in a run, by flow.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Moved {
    pub ridge: Mol,
    pub plume: Mol,
    pub arc_mantle: Mol,
    pub arc_slab: Mol,
    pub metamorphic: Mol,
    pub aoc: Mol,
    pub sediment: Mol,
    pub outer_rise: Mol,
    pub deep: Mol,
    pub weathering: Mol,
}

impl Moved {
    pub fn out(&self) -> Mol {
        self.ridge + self.plume + self.arc_mantle + self.arc_slab + self.metamorphic
    }
    pub fn into_slab(&self) -> Mol {
        self.aoc + self.sediment + self.outer_rise
    }
}

const N_FLOWS: usize = 10;

/// The whole moles of `f` that fit under `cap`, with the remainder carried
/// (as `climate.rs`'s `take_whole`).
fn take_whole(f: f64, cap: Mol, carry: &mut f64) -> Mol {
    let whole = floor(f);
    let take = (whole as Mol).clamp(0, cap);
    *carry = if take == whole as Mol { f - whole } else { 0.0 };
    take
}

/// The planet's carbon: three stocks of whole moles, the thermostat's
/// surface among them.
#[derive(Clone, Debug)]
pub struct Carbon {
    /// The thermostat: its air, sea and carbonate rock are the SURFACE stock;
    /// its own deep store is not used (zero).
    pub th: Thermostat,
    /// The MANTLE stock, mol C.
    pub mantle_mol: Mol,
    /// The SUBDUCTED stock, mol C (the slab in transit and stored).
    pub slab_mol: Mol,
    pub years: f64,
    mantle0: Mol,
    book0: Mol,
    carry: [f64; N_FLOWS],
}

impl Carbon {
    /// A planet's carbon at the start: its mantle's own carbon, nothing yet
    /// in the slab, and the thermostat's surface at 320 ppm.
    pub fn new(spec: &Spec) -> Carbon {
        let mut th = Thermostat::new(spec.planet, P0_BAR);
        // judgment: the thermostat's own deep store (sized for 4.5 Gyr of its
        // outgassing) is the mantle's carbon here: the cosmos's, not that.
        th.deep_mol = 0;
        let mut c = Carbon { th, mantle_mol: spec.mantle_c_mol, slab_mol: 0, years: 0.0, mantle0: spec.mantle_c_mol, book0: 0, carry: [0.0; N_FLOWS] };
        c.book0 = c.book();
        c
    }

    /// The planet's surface carbon: air, sea and carbonate rock.
    pub fn surface_mol(&self) -> Mol {
        self.th.air_co2_mol + self.th.ocean_c_mol + self.th.rock_c_mol
    }

    /// All the carbon: the three stocks. It never changes.
    pub fn book(&self) -> Mol {
        self.mantle_mol + self.slab_mol + self.surface_mol()
    }

    /// `Ok` if the book is what it was at the start; else the difference.
    pub fn same(&self) -> Result<(), Mol> {
        let d = self.book() - self.book0;
        if d == 0 { Ok(()) } else { Err(d) }
    }

    pub fn book_at_start(&self) -> Mol {
        self.book0
    }

    /// The share of the mantle's starting carbon that is left.
    pub fn mantle_left(&self) -> f64 {
        self.mantle_mol as f64 / self.mantle0.max(1) as f64
    }

    /// Run `dt_yr` years under a tectonic state and a weathering closure
    /// (mol/yr from pCO2 bar and surface K). Each sub-step moves whole moles
    /// between the stocks; sub-mole remainders carry. Returns what moved.
    pub fn step(&mut self, dt_yr: f64, spec: &Spec, tect: &Tectonics, w: &dyn Fn(f64, f64) -> f64) -> Moved {
        let mut mv = Moved::default();
        let mut left = dt_yr;
        while left > 0.0 {
            let (p, t) = (self.th.p_co2_bar(), self.th.surface_k());
            let wr = w(p, t);
            let fl = fluxes(spec, tect, wr, self.mantle_left());
            let n = self.th.surface_c_mol().max(1) as f64;
            let fastest = fl.out().max(wr).max(fl.into_slab()).max(1.0);
            let h = left.min(STEP_SHARE * n / fastest);
            // Down: the surface's rock to the slab.
            for (k, f) in [(0usize, fl.aoc), (1, fl.sediment), (2, fl.outer_rise)] {
                let m = take_whole(f * h + self.carry[k], self.th.rock_c_mol, &mut self.carry[k]);
                self.th.rock_c_mol -= m;
                self.slab_mol += m;
                match k {
                    0 => mv.aoc += m,
                    1 => mv.sediment += m,
                    _ => mv.outer_rise += m,
                }
            }
            // Up from the slab: the arc's, the metamorphic, and the deep return.
            for (k, f) in [(3usize, fl.arc_slab), (4, fl.metamorphic), (5, fl.deep)] {
                let m = take_whole(f * h + self.carry[k], self.slab_mol, &mut self.carry[k]);
                self.slab_mol -= m;
                match k {
                    3 => {
                        self.th.ocean_c_mol += m;
                        mv.arc_slab += m;
                    }
                    4 => {
                        self.th.ocean_c_mol += m;
                        mv.metamorphic += m;
                    }
                    _ => {
                        self.mantle_mol += m;
                        mv.deep += m;
                    }
                }
            }
            // Up from the mantle: ridge, plume, the wedge's.
            for (k, f) in [(6usize, fl.ridge), (7, fl.plume), (8, fl.arc_mantle)] {
                let m = take_whole(f * h + self.carry[k], self.mantle_mol, &mut self.carry[k]);
                self.mantle_mol -= m;
                self.th.ocean_c_mol += m;
                match k {
                    6 => mv.ridge += m,
                    7 => mv.plume += m,
                    _ => mv.arc_mantle += m,
                }
            }
            // Weathering and burial: the Urey net, as climate.rs.
            let bury = take_whole(wr * h + self.carry[9], self.th.surface_c_mol(), &mut self.carry[9]);
            let from_sea = bury.min(self.th.ocean_c_mol);
            self.th.ocean_c_mol -= from_sea;
            self.th.air_co2_mol -= bury - from_sea;
            self.th.rock_c_mol += bury;
            self.th.silicate_mol += bury;
            self.th.silica_mol += bury;
            mv.weathering += bury;
            self.years += h;
            left -= h;
            // Re-share the surface carbon between the air and the sea.
            let solar = self.th.solar;
            self.th.set_light(solar);
        }
        mv
    }
}

// ---------------------------------------------------------------------------
// The epochs
// ---------------------------------------------------------------------------

/// What the planet was in one epoch.
#[derive(Clone, Debug)]
pub struct Row {
    pub epoch: usize,
    pub age_myr: f64,
    pub light: f64,
    pub tect: Tectonics,
    /// The fluxes at the end of the epoch, mol/yr.
    pub flux: Fluxes,
    /// Whole moles moved in the epoch.
    pub moved: Moved,
    pub p_co2_bar: f64,
    pub t_k: f64,
    /// Where the thermostat would settle under this epoch's tectonics.
    pub steady: Option<Steady>,
    pub book_ok: bool,
    pub mantle_mol: Mol,
    pub slab_mol: Mol,
    pub surface_mol: Mol,
}

/// Play epochs of a planet: for each (age Myr, heat against ours now,
/// starlight against ours now), run `epoch_years` under the closure `w`.
/// Errors if the carbon book breaks.
pub fn run_epochs(spec: &Spec, history: &[(f64, f64, f64)], epoch_years: f64, w: &dyn Fn(f64, f64) -> f64) -> Result<Vec<Row>, String> {
    let mut carbon = Carbon::new(spec);
    let mut rows = Vec::with_capacity(history.len());
    for (epoch, &(age, heat, light)) in history.iter().enumerate() {
        let tect = Tectonics::new(spec, heat);
        carbon.th.set_light(light);
        let moved = carbon.step(epoch_years, spec, &tect, w);
        let (p, t) = (carbon.th.p_co2_bar(), carbon.th.surface_k());
        let flux = fluxes(spec, &tect, w(p, t), carbon.mantle_left());
        let ok = carbon.same().is_ok();
        rows.push(Row {
            epoch,
            age_myr: age,
            light,
            steady: steady_state(spec, &tect, light, w),
            tect,
            flux,
            moved,
            p_co2_bar: p,
            t_k: t,
            book_ok: ok,
            mantle_mol: carbon.mantle_mol,
            slab_mol: carbon.slab_mol,
            surface_mol: carbon.surface_mol(),
        });
        if !ok {
            return Err(format!("the carbon book broke at epoch {epoch}: {} mol", carbon.book() - carbon.book0));
        }
    }
    Ok(rows)
}

/// The geology's epochs of twenty million years ending now, at the
/// mid-epoch age of the star, Myr.
pub fn epoch_age_myr(star_age_myr: f64, epoch: usize, epochs: usize) -> f64 {
    star_age_myr - (epochs - epoch) as f64 * EPOCH_YEARS * 1.0e-6 + 0.5 * EPOCH_YEARS * 1.0e-6
}

/// A world's heat per area against ours now at a star age (Myr), from its
/// rock's own uranium, thorium and potassium decayed to that age
/// (`cosmos::fire`): `Home::heat` x the fire then / the fire now.
pub fn heat_at(c: &Cosmos, age_myr: f64) -> f64 {
    let b = &c.bodies[c.home.index];
    let now = fire(&b.rock, c.star.age).all().max(1) as f64;
    let then = fire(&b.rock, round(age_myr) as i64).all() as f64;
    c.home.heat as f64 / 1000.0 * then / now
}

/// A cosmos's history: (age, heat, starlight) of each of its epochs.
pub fn history_of(c: &Cosmos, epochs: usize) -> Vec<(f64, f64, f64)> {
    let planet = Planet::of(c);
    (0..epochs)
        .map(|e| {
            let age = epoch_age_myr(c.star.age as f64, e, epochs);
            (age, heat_at(c, age), planet.light_at(age / 1000.0, &c.star))
        })
        .collect()
}

/// The realm's world of a cosmos, played over `epochs` epochs with the
/// default weathering (`walker_weathering`, land `land_rel` times ours).
pub fn run_cosmos(c: &Cosmos, epochs: usize, land_rel: f64) -> Result<(Spec, Vec<Row>), String> {
    let spec = Spec::of_cosmos(c);
    let w = walker_weathering(spec.planet, land_rel);
    let rows = run_epochs(&spec, &history_of(c, epochs), EPOCH_YEARS, &w)?;
    Ok((spec, rows))
}

#[cfg(test)]
#[path = "../../../tests/world/chem/planet__tests.rs"]
mod tests;
