//! A planet's radiogenic heat and the geotherm of each rock column, from the
//! column's own composition.
//!
//! Sources: `heat-production.md` (Ruedas
//! 2017, GGG 18:3530, arXiv:1710.06721: heat per kg of 40K, 232Th, 235U and
//! 238U, present-day isotopic abundances, half-lives; Robertson 1988, USGS
//! OFR 88-441 for rock U/Th/K and the Wetherill element rates),
//! `conductivity.md` (Robertson 1988: mineral and rock conductivity, the
//! Boltzmann tables, the geometric mixing rule, the pore fluids),
//! `geotherm.md` (Blackwell 1971, AGU Monograph 14; Hacker GEO 264; Sandwell
//! 2001: steady conduction with heat production, half-space cooling), and
//! `ds62-format.md` with the ds62 records in `raw-F/hp/x/tc-ds62.txt` (Holland
//! & Powell 2011: the heat-capacity polynomials). Transcendentals go through
//! `libm` only.
//!
//! THE MODEL, stated.
//!  1. Heat production. A rock's K, Th and U (element moles, from the layer's
//!     own book) carry their natural isotopic abundances (40K/K, 235U/U, with
//!     234U riding with 238U as Ruedas's 238U row does); each nuclide gives
//!     its tabulated W/kg. The abundances are today's grown back in time by
//!     N(t) = N(0) exp(lambda t), and then renormalised within the element:
//!     the element totals are taken as given at the age asked (so the parent
//!     element's own depletion by decay, a few per cent over a Gyr for K, is
//!     not tracked; `power_decayed_w` is the form that decays a stock
//!     forward). Phases hold no Th or U (`phase::formula`): a layer carries
//!     them in its glass or its solutes.
//!  2. Conductivity. A layer's conductivity is the volume-weighted geometric
//!     mean of its minerals' conductivities and its pore fluids' (Robertson's
//!     Eq. 4, `log K = sum n_i log K_i`), each mineral at its quoted 300 K
//!     value and carried to T by its own phonon Boltzmann factor (Robertson's
//!     Tables 4 and 5; see `Mech` for why only that entry). Phases and glass
//!     with no sourced value are left out of the mix and their volume share
//!     is reported, never guessed.
//!  3. Heat capacity. The mass-weighted sum of the minerals' ds62 Cp
//!     polynomials (additive per kg, exact for a mechanical mixture).
//!  4. The geotherm. Steady 1-D conduction, `d2T/dz2 = -A/k`, solved exactly
//!     in each slab of constant k and A (`T = T0 + q0 z/k - A z^2/(2k)`, flux
//!     `q = q0 - A z`, Blackwell Eq. 3 and Hacker lecture 3), the foot of one
//!     slab the top of the next. The top boundary is a surface heat flow or
//!     the temperature at the column's foot (linear, so exact too). A
//!     temperature-dependent k is carried by iterating each layer's k at its
//!     own mean temperature (a judgment, flagged below). Beneath the column
//!     the profile continues with the last slab's k and no heat sources, as
//!     Blackwell extrapolates below his Moho. The exponential-with-depth
//!     crust (Blackwell Eq. 4) and the oceanic half-space (Sandwell Eqs. 23
//!     and 29) are closed forms alongside.
//!  5. `pt_path`: lithostatic pressure from the layers' own bulk densities
//!     above, and the temperature from that geotherm.
//!
//! Not modelled (no source read): the pressure dependence of k, the Landau
//! and order-disorder excess heat capacity of quartz, calcite, magnetite,
//! albite, anorthite and dolomite, the ionic conduction of olivine and
//! pyroxene above 1100 C, the phase change of a conducting layer into melt.

use super::flex::{G_STD, MYR_S, RHO_WATER};
use super::island;
use super::layer::Layer;
use super::phase::{atomic_weight, molar_mass, molar_volume, Phase};
use super::quench;
use crate::world::matter::{El, N_EL};
use libm::{erf, exp, log, sqrt};
use std::f64::consts::{LN_2, PI};

// ---------------------------------------------------------------------------
// Heat production
// ---------------------------------------------------------------------------

/// One heat-producing nuclide: Ruedas 2017 Table 2 (heat-production.md).
#[derive(Clone, Copy, Debug)]
pub struct Nuclide {
    /// Atomic mass, a.m.u.
    pub u_amu: f64,
    /// Half-life, Gyr (Table 2's My / 1000).
    pub half_life_gyr: f64,
    /// Present-day atom fraction in its element.
    pub x_iso: f64,
    /// Specific heat production per kg of the nuclide, W/kg.
    pub h_w_per_kg: f64,
}

/// 40K: u 39.963998166, T1/2 1248 My, X 1.1668e-4, H 2.8761e-5 W/kg
/// (Ruedas Table 2; X from Naumenko et al. 2013, Eq. 13).
pub const K40: Nuclide = Nuclide { u_amu: 39.963998166, half_life_gyr: 1.248, x_iso: 1.1668e-4, h_w_per_kg: 2.8761e-5 };
/// 232Th: u 232.038053689, T1/2 14000 My, X 1, H 2.6368e-5 W/kg (Table 2).
pub const TH232: Nuclide = Nuclide { u_amu: 232.038053689, half_life_gyr: 14.0, x_iso: 1.0, h_w_per_kg: 2.6368e-5 };
/// 235U: u 235.043928190, T1/2 704 My, X 0.0072045, H 5.68402e-4 W/kg
/// (Table 2).
pub const U235: Nuclide = Nuclide { u_amu: 235.043928190, half_life_gyr: 0.704, x_iso: 0.0072045, h_w_per_kg: 5.68402e-4 };
/// 238U with 234U in secular equilibrium: u 238.050786996, T1/2 4468 My,
/// X 0.9927955 ("includes the fraction/contribution of 234U", footnote *),
/// H 9.4946e-5 W/kg (Table 2).
pub const U238: Nuclide = Nuclide { u_amu: 238.050786996, half_life_gyr: 4.468, x_iso: 0.9927955, h_w_per_kg: 9.4946e-5 };

/// Moles of the three heat-producing elements in a rock.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Moles {
    pub k: f64,
    pub th: f64,
    pub u: f64,
}

impl Moles {
    /// From a layer's whole-mole element totals.
    pub fn of(el: &[i64; N_EL]) -> Moles {
        Moles { k: el[El::K as usize] as f64, th: el[El::Th as usize] as f64, u: el[El::U as usize] as f64 }
    }

    /// From exact `i128` totals (a whole book, which can pass an `i64`).
    pub fn of_wide(el: &[i128; N_EL]) -> Moles {
        Moles { k: el[El::K as usize] as f64, th: el[El::Th as usize] as f64, u: el[El::U as usize] as f64 }
    }
}

/// Heat production by nuclide, W.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Power {
    pub k40: f64,
    pub th232: f64,
    pub u235: f64,
    pub u238: f64,
}

impl Power {
    pub fn total(&self) -> f64 {
        self.k40 + self.th232 + self.u235 + self.u238
    }
}

/// How many times more of a nuclide there was `age_gyr` before today:
/// `exp(ln2 age / T1/2)` (Ruedas section 4: about 12, 1.25, 84 and 2 times
/// for 40K, 232Th, 235U and 238U at the start of the Solar System, 4.5 Gyr).
pub fn growth(n: &Nuclide, age_gyr: f64) -> f64 {
    exp(LN_2 * age_gyr / n.half_life_gyr)
}

/// Atom fractions within their elements `age_gyr` before today: today's,
/// each grown by `growth`, renormalised within the element (40K among the
/// stable 39K and 41K; 235U and 238U among themselves; 232Th is all of Th).
/// Returns (40K/K, 235U/U, 238U/U).
pub fn atom_fractions(age_gyr: f64) -> (f64, f64, f64) {
    let g40 = K40.x_iso * growth(&K40, age_gyr);
    let k40 = g40 / (1.0 - K40.x_iso + g40);
    let g5 = U235.x_iso * growth(&U235, age_gyr);
    let g8 = U238.x_iso * growth(&U238, age_gyr);
    (k40, g5 / (g5 + g8), g8 / (g5 + g8))
}

/// Heat production, W, of `m` moles of K, Th and U, with the element totals
/// as given at `born_gyr` before today and their isotopes at that time's
/// abundances (`atom_fractions`), each nuclide then decayed for the
/// `born_gyr - now_gyr` Gyr between (`exp(-ln2 dt / T1/2)`), at the heat per
/// kg of Ruedas Table 2 (mass of a nuclide = moles x its atomic mass).
pub fn power_decayed_w(m: Moles, born_gyr: f64, now_gyr: f64) -> Power {
    let (f40, f5, f8) = atom_fractions(born_gyr);
    let dt = born_gyr - now_gyr;
    let w = |n: &Nuclide, moles: f64| moles * n.u_amu * 1.0e-3 * exp(-LN_2 * dt / n.half_life_gyr) * n.h_w_per_kg;
    Power { k40: w(&K40, m.k * f40), th232: w(&TH232, m.th), u235: w(&U235, m.u * f5), u238: w(&U238, m.u * f8) }
}

/// Heat production, W, of `m` moles of K, Th and U that hold those totals
/// `age_gyr` before today, at that time (no decay between).
pub fn power_w(m: Moles, age_gyr: f64) -> Power {
    power_decayed_w(m, age_gyr, age_gyr)
}

/// The heat production, W per kg of rock, of rock of `mass_kg` holding the
/// element moles `el`, `age_gyr` before today (0 = now). 0 for no mass.
pub fn heat_production_w_per_kg(el: &[i64; N_EL], mass_kg: f64, age_gyr: f64) -> f64 {
    if !(mass_kg > 0.0) {
        return 0.0;
    }
    power_w(Moles::of(el), age_gyr).total() / mass_kg
}

/// The same for an amount of rock too large for `i64` moles (a planet).
pub fn heat_production_w_per_kg_wide(el: &[i128; N_EL], mass_kg: f64, age_gyr: f64) -> f64 {
    if !(mass_kg > 0.0) {
        return 0.0;
    }
    power_w(Moles::of_wide(el), age_gyr).total() / mass_kg
}

/// A layer's bulk density, kg/m3: its whole mass (pore water and solutes
/// included) over its bulk volume (`island::bulk_volume_m3`: phases by molar
/// volume, glass and volume-less phases by the density `island` states).
/// 0 for an empty layer.
pub fn bulk_density_kg_m3(l: &Layer) -> f64 {
    let v = island::bulk_volume_m3(l);
    if !(v > 0.0) {
        return 0.0;
    }
    l.mass_g() * 1.0e-3 / v
}

fn layer_moles(l: &Layer) -> Moles {
    Moles::of_wide(&l.elements_wide().unwrap_or_else(|e| panic!("invalid layer: {e}")))
}

/// A layer's heat production, W per kg of its mass, `age_gyr` before today.
pub fn layer_heat_w_per_kg(l: &Layer, age_gyr: f64) -> f64 {
    let kg = l.mass_g() * 1.0e-3;
    if !(kg > 0.0) {
        return 0.0;
    }
    power_w(layer_moles(l), age_gyr).total() / kg
}

/// A layer's heat production, W per m3 of bulk rock: W/kg times the layer's
/// bulk density (the A of the conduction equation).
pub fn layer_heat_w_per_m3(l: &Layer, age_gyr: f64) -> f64 {
    layer_heat_w_per_kg(l, age_gyr) * bulk_density_kg_m3(l)
}

// ---------------------------------------------------------------------------
// Conductivity
// ---------------------------------------------------------------------------

/// W/m/K in one CU (Robertson's conductivity unit, 10^-3 cal/cm s C): the
/// report's own conversion "1 W/m K = 2.390 x 10^-3 cal/cm sec C"
/// (conductivity.md header; OFR 88-441 p. 3).
pub const CU_W_M_K: f64 = 1.0 / 2.390;

/// The temperature of Robertson's quoted conductivities, K ("near room
/// temperature (300K)", conductivity.md section 1).
pub const T_REF_K: f64 = 300.0;

/// Pore fluid conductivities, CU: the intercepts K_F of Robertson's Eq. 6
/// (air 0.063, water 1.48; conductivity.md section 1 table and notes).
pub const K_AIR_CU: f64 = 0.063;
pub const K_WATER_CU: f64 = 1.48;

/// Clay and sheet-silicate aggregate, CU. Robertson: clay minerals "about 1
/// CU normal to flakes vs 8 CU parallel". judgment: a random aggregate takes
/// the geometric mean of the two, sqrt(1 x 8); the micas (no value in any
/// read source) are taken as the same sheet-silicate rule.
const CLAY_CU: f64 = 2.8284271247461903;

/// A mineral's conductivity at `T_REF_K`, CU, where a read source gives one.
/// Robertson 1988 (conductivity.md, "Mineral values quoted in the text"):
/// quartz 18 ("average K of quartz is about 18 CU"); plagioclase "about 4
/// CU, from andesine through anorthite"; feldspars "about 4-5 CU";
/// olivine/pyroxene/amphibole "about 10 CU"; calcite 8.58 and dolomite 13.16
/// (Horai 1971, single crystals); gypsum 3.15 and anhydrite 14.12 (the K_S
/// intercepts of Fig. 14). judgment: albite and microcline take the middle
/// of the printed 4-5 CU for feldspars (the "about 4" is for andesine to
/// anorthite); aragonite takes calcite's; the amphiboles' "about 10" is used
/// for tremolite and for the iron olivine and pyroxenes alike.
pub fn mineral_k_cu(p: Phase) -> Option<f64> {
    Some(match p {
        Phase::Quartz => 18.0,
        Phase::Anorthite => 4.0,
        Phase::Albite | Phase::KFeldspar => 4.5,
        Phase::Forsterite
        | Phase::Fayalite
        | Phase::Enstatite
        | Phase::Ferrosilite
        | Phase::Diopside
        | Phase::Hedenbergite
        | Phase::Tremolite => 10.0,
        Phase::Calcite | Phase::Aragonite => 8.58,
        Phase::Dolomite => 13.16,
        Phase::Kaolinite
        | Phase::Smectite
        | Phase::Illite
        | Phase::MontmorCa
        | Phase::Muscovite
        | Phase::Phlogopite
        | Phase::Annite => CLAY_CU,
        Phase::Gypsum => 3.15,
        Phase::Anhydrite => 14.12,
        _ => return None,
    })
}

/// The phonon conduction mechanism of Robertson's Boltzmann form (Eq. 9,
/// Tables 4 and 5): `K = K0 exp(-E / kT)`, K0 in CU, E in meV as printed
/// (negative where K falls with T). The tables print three mechanisms per
/// mineral, by range: phonon (about 0-200 C), imperfection (200-600 C),
/// radiation (600-1100 C). judgment: only the phonon entry is used, at every
/// temperature, because the three entries do not join where the ranges meet
/// (microcline at 200 C: 4.4 CU by its phonon entry, 1.4 CU by its
/// imperfection entry; olivine 8.2 against 10.4) and the report's own text
/// says "the K of plagioclase and microcline is roughly constant with T" and
/// that "calculations of variation of conductivity with temperature of rocks
/// from their modes are not accurate from these data"; the phonon form alone
/// reproduces the printed -30% over 0-100 C and Blackwell's lower-crust
/// conductivity (see the tests).
#[derive(Clone, Copy)]
struct Mech {
    k0_cu: f64,
    e_mev: f64,
}

const fn m(k0_cu: f64, e_mev: f64) -> Mech {
    Mech { k0_cu, e_mev }
}

// Robertson Tables 4 (E, 10^-3 eV, phonon column) and 5 (K0, CU, phonon
// column), conductivity.md.
const B_QUARTZ: Mech = m(5.0, -40.0);
const B_MICROCLINE: Mech = m(5.0, 5.0);
const B_PLAG_SODIC: Mech = m(5.0, -1.0);
const B_PLAG_CALCIC: Mech = m(5.0, 5.0);
const B_PYROXENE: Mech = m(5.0, -20.0);
const B_OLIVINE: Mech = m(5.0, -20.0);
const B_CALCITE: Mech = m(3.0, -20.0);

/// 1 eV in J as printed under Robertson's Table 4 (1.6022e-19).
const EV_J: f64 = 1.6022e-19;
/// Boltzmann constant, J/K. judgment: the SI-defined value, not in a read
/// source (Robertson writes only "k = Boltzmann constant").
const K_BOLTZMANN: f64 = 1.380649e-23;

/// ln of the Boltzmann conductivity (CU) at `t_k`.
fn ln_boltz(b: &Mech, t_k: f64) -> f64 {
    log(b.k0_cu) - b.e_mev * 1.0e-3 * EV_J / (K_BOLTZMANN * t_k.max(1.0))
}

fn boltz_of(p: Phase) -> Option<&'static Mech> {
    Some(match p {
        Phase::Quartz => &B_QUARTZ,
        Phase::KFeldspar => &B_MICROCLINE,
        Phase::Albite => &B_PLAG_SODIC,
        Phase::Anorthite => &B_PLAG_CALCIC,
        Phase::Enstatite | Phase::Ferrosilite | Phase::Diopside | Phase::Hedenbergite => &B_PYROXENE,
        Phase::Forsterite | Phase::Fayalite => &B_OLIVINE,
        // judgment: aragonite takes calcite's entry (Table 4 prints a phonon
        // one only for it, 2 CU / -30 meV).
        Phase::Calcite | Phase::Aragonite => &B_CALCITE,
        _ => return None,
    })
}

/// A mineral's conductivity at `t_k`, CU: its quoted 300 K value times the
/// ratio of its Boltzmann conductivity at `t_k` to that at 300 K (so the
/// quoted values are kept and Tables 4 and 5 give the trend). A mineral with
/// a quoted value but no Boltzmann entry (dolomite, the amphiboles, the
/// clays, the sulphates) keeps its 300 K value at every T, a flagged gap.
pub fn mineral_k_at_cu(p: Phase, t_k: f64) -> Option<f64> {
    let k300 = mineral_k_cu(p)?;
    Some(match boltz_of(p) {
        Some(b) => k300 * exp(ln_boltz(b, t_k) - ln_boltz(b, T_REF_K)),
        None => k300,
    })
}

/// A layer's conductivity and how much of its volume the rule could not
/// weigh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Conduct {
    /// W/m/K.
    pub k_w_m_k: f64,
    /// Fraction of the bulk volume held by phases and glass with no sourced
    /// conductivity, left out of the mix (0 = all of it weighed).
    pub unweighed: f64,
}

/// The volume (cm3) of one phase's moles, as `island::bulk_volume_m3` counts
/// it: by molar volume, or by mass over 2.6 g/cm3 where it has none.
// judgment: 2.6 g/cm3 is the density `island.rs` uses for a phase with no
// molar volume (opal, smectite, illite, organic ...).
fn phase_cm3(p: Phase, mol: i64) -> f64 {
    match molar_volume(p) {
        Some(v) => mol as f64 * v,
        None => mol as f64 * molar_mass(p) / 2.6,
    }
}

/// The conductivity of a layer at `t_k`: the volume-weighted geometric mean
/// of its minerals' `mineral_k_at_cu` and its pore fluids' (air or water by
/// how much of the pore space the water fills, at `RHO_WATER` and 18.015
/// g/mol), Robertson's Eq. 4. `None` if nothing in the layer has a sourced
/// conductivity.
pub fn conductivity(l: &Layer, t_k: f64) -> Option<Conduct> {
    let bulk_cm3 = island::bulk_volume_m3(l) * 1.0e6;
    if !(bulk_cm3 > 0.0) {
        return None;
    }
    // Volume (cm3) and volume x ln K of every weighed component; `skipped`
    // is the volume of the rest.
    let mut sum_v = 0.0;
    let mut sum_vlnk = 0.0;
    let mut skipped = 0.0;
    for &(p, mol) in &l.phases {
        let v = phase_cm3(p, mol);
        match mineral_k_at_cu(p, t_k) {
            Some(k) => {
                sum_v += v;
                sum_vlnk += v * log(k);
            }
            None => skipped += v,
        }
    }
    if let Some(g) = &l.glass {
        skipped += quench::glass_mass_g(g) / quench::GLASS_DENSITY_G_CM3;
    }
    if sum_v <= 0.0 {
        return None;
    }
    // Pore space: the part the water fills (1 g/cm3 per RHO_WATER, 18.015
    // g/mol: 2 H + O of `phase::atomic_weight`) takes water's K, the rest air's.
    let pore_cm3 = bulk_cm3 * l.porosity_pm as f64 / 1000.0;
    if pore_cm3 > 0.0 {
        let w_g = atomic_weight(El::H).unwrap_or(0.0) * 2.0 + atomic_weight(El::O).unwrap_or(0.0);
        let water_cm3 = (l.pore_water as f64 * w_g / (RHO_WATER * 1.0e-3)).min(pore_cm3);
        let air_cm3 = pore_cm3 - water_cm3;
        sum_v += water_cm3 + air_cm3;
        sum_vlnk += water_cm3 * log(K_WATER_CU) + air_cm3 * log(K_AIR_CU);
    }
    Some(Conduct { k_w_m_k: exp(sum_vlnk / sum_v) * CU_W_M_K, unweighed: skipped / (skipped + sum_v) })
}

// ---------------------------------------------------------------------------
// Heat capacity
// ---------------------------------------------------------------------------

/// ds62 heat-capacity polynomial `Cp = a + bT + cT^-2 + dT^-1/2` (kJ, K,
/// mol; Holland & Powell 2011 Table 2a footnote, ds62-format.md section 1)
/// for the phases ds62 has, as the third line of each record in
/// `raw-F/hp/x/tc-ds62.txt` (the record's line number is the one
/// `phase::formula` cites, plus 2): a, b, c, d.
fn cp_poly(p: Phase) -> Option<[f64; 4]> {
    Some(match p {
        Phase::Forsterite => [0.2333, 0.000001494, -603.8, -1.8697],
        Phase::Fayalite => [0.2011, 0.000017330, -1960.6, -0.9009],
        Phase::Enstatite => [0.3562, -0.000002990, -596.9, -3.1853],
        Phase::Ferrosilite => [0.3987, -0.000006579, 1290.1, -4.0580],
        Phase::Diopside => [0.3145, 0.000000041, -2745.9, -2.0201],
        Phase::Hedenbergite => [0.3402, 0.000000812, -1047.8, -2.6467],
        Phase::Tremolite => [1.2602, 0.000003830, -11455.0, -8.2376],
        Phase::Muscovite => [0.7564, -0.000019840, -2170.0, -6.9792],
        Phase::Phlogopite => [0.7703, -0.000036939, -2328.9, -6.5316],
        Phase::Annite => [0.8157, -0.000034861, 19.8, -7.4667],
        Phase::Kaolinite => [0.4367, -0.000034295, -4055.9, -2.6991],
        Phase::Albite => [0.4520, -0.000013364, -1275.9, -3.9536],
        Phase::KFeldspar => [0.4488, -0.000010075, -1007.3, -3.9731],
        Phase::Anorthite => [0.3705, 0.000010010, -4339.1, -1.9606],
        Phase::Quartz => [0.0929, -0.000000642, -714.9, -0.7161],
        Phase::Hematite => [0.1639, 0.0, -2257.2, -0.6576],
        Phase::Ilmenite => [0.1389, 0.000005081, -1288.8, -0.4637],
        Phase::Magnetite => [0.2625, -0.000007205, -1926.2, -1.6557],
        Phase::Goethite => [0.1393, 0.000000147, -212.7, -1.0778],
        Phase::Calcite => [0.1409, 0.000005029, -950.7, -0.8584],
        Phase::Aragonite => [0.1671, 0.000010695, 162.0, -1.5649],
        Phase::Dolomite => [0.3589, -0.000004905, 0.0, -3.4562],
        Phase::Sylvite => [0.0462, 0.000017970, 0.0, 0.0],
        Phase::Halite => [0.0452, 0.000017970, 0.0, 0.0],
        Phase::Pyrite => [0.0373, 0.000026715, -1817.0, 0.6493],
        Phase::Anhydrite => [0.1287, 0.000048545, -1223.0, -0.5605],
        _ => return None,
    })
}

/// A mineral's molar heat capacity at `t_k`, J/mol/K, from its ds62
/// polynomial (no Landau or order-disorder term: the polynomial alone), or
/// `None` for a phase ds62 does not have.
pub fn mineral_cp_j_mol_k(p: Phase, t_k: f64) -> Option<f64> {
    let [a, b, c, d] = cp_poly(p)?;
    Some(1000.0 * (a + b * t_k + c / (t_k * t_k) + d / sqrt(t_k)))
}

/// Water's specific heat, J/kg/K. judgment: 1 cal/g/K, the calorie's own
/// definition, at 4.184 J/cal (the factor `flex::CP` and Robertson's
/// "1 J = 0.239 cal" use); no read source tabulates it.
pub const CP_WATER_J_KG_K: f64 = 4184.0;

/// A layer's specific heat at `t_k`, J/kg/K: the mass-weighted mean of the
/// minerals' ds62 Cp and the pore water's. Phases without a ds62 record and
/// the glass are left out of the mean (their mass share is the second
/// number). `None` if nothing in the layer has a Cp.
pub fn specific_heat(l: &Layer, t_k: f64) -> Option<(f64, f64)> {
    let mut j_per_k = 0.0; // J/K of the weighed mass
    let mut kg = 0.0;
    let mut skipped_kg = 0.0;
    for &(p, mol) in &l.phases {
        let mass = mol as f64 * molar_mass(p) * 1.0e-3;
        match mineral_cp_j_mol_k(p, t_k) {
            Some(cp) => {
                j_per_k += mol as f64 * cp;
                kg += mass;
            }
            None => skipped_kg += mass,
        }
    }
    if let Some(g) = &l.glass {
        skipped_kg += quench::glass_mass_g(g) * 1.0e-3;
    }
    if l.pore_water > 0 {
        let w_kg = l.pore_water as f64 * (atomic_weight(El::H).unwrap_or(0.0) * 2.0 + atomic_weight(El::O).unwrap_or(0.0)) * 1.0e-3;
        j_per_k += w_kg * CP_WATER_J_KG_K;
        kg += w_kg;
    }
    if !(kg > 0.0) {
        return None;
    }
    Some((j_per_k / kg, skipped_kg / (skipped_kg + kg)))
}

/// A layer's thermal diffusivity at `t_k`, m2/s: `k / (rho Cp)` (Robertson
/// Eq. 15) from `conductivity`, `bulk_density_kg_m3` and `specific_heat`.
pub fn diffusivity(l: &Layer, t_k: f64) -> Option<f64> {
    let k = conductivity(l, t_k)?.k_w_m_k;
    let cp = specific_heat(l, t_k)?.0;
    let rho = bulk_density_kg_m3(l);
    if !(rho > 0.0) {
        return None;
    }
    Some(k / (rho * cp))
}

// ---------------------------------------------------------------------------
// The geotherm
// ---------------------------------------------------------------------------

/// A slab of rock of constant conductivity and heat production.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slab {
    pub thickness_m: f64,
    /// W/m/K.
    pub k_w_m_k: f64,
    /// Heat production, W/m3.
    pub a_w_m3: f64,
}

/// What is fixed at the ends of the column.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Boundary {
    /// Heat flowing up through the surface, W/m2 (Blackwell's Q).
    SurfaceFlux(f64),
    /// Temperature at the column's foot, K.
    BaseTemperature(f64),
}

/// A solved column: the exact piecewise-quadratic temperature.
#[derive(Clone, Debug)]
pub struct Geotherm {
    pub slabs: Vec<Slab>,
    pub t_surface_k: f64,
    /// Per slab: depth, temperature and upward heat flux at its top.
    tops: Vec<(f64, f64, f64)>,
    /// Depth, temperature and upward flux at the foot of the column.
    pub foot: (f64, f64, f64),
}

fn march(slabs: &[Slab], q0: f64, t0: f64) -> (Vec<(f64, f64, f64)>, (f64, f64, f64)) {
    let mut tops = Vec::with_capacity(slabs.len());
    let (mut z, mut t, mut q) = (0.0, t0, q0);
    for s in slabs {
        tops.push((z, t, q));
        let h = s.thickness_m;
        t += q * h / s.k_w_m_k - s.a_w_m3 * h * h / (2.0 * s.k_w_m_k);
        q -= s.a_w_m3 * h;
        z += h;
    }
    (tops, (z, t, q))
}

/// Solve the column: in each slab `T(z) = T_top + q_top z/k - A z^2/(2k)` and
/// `q(z) = q_top - A z` (z from the slab's top), the foot of one slab the top
/// of the next. With `BaseTemperature` the surface flux is the one value that
/// puts the foot at that temperature (the foot temperature is linear in it).
/// `None` if a slab has no positive finite k or a negative or non-finite
/// thickness, or if a base temperature is asked of a column with no thickness.
pub fn solve_slabs(slabs: &[Slab], bc: Boundary, t_surface_k: f64) -> Option<Geotherm> {
    let sound = |s: &Slab| s.k_w_m_k > 0.0 && s.k_w_m_k.is_finite() && s.thickness_m >= 0.0 && s.thickness_m.is_finite() && s.a_w_m3.is_finite();
    if !slabs.iter().all(sound) {
        return None;
    }
    let q0 = match bc {
        Boundary::SurfaceFlux(q) => q,
        Boundary::BaseTemperature(tb) => {
            let (_, (_, t_foot0, _)) = march(slabs, 0.0, t_surface_k);
            let r: f64 = slabs.iter().map(|s| s.thickness_m / s.k_w_m_k).sum();
            if !(r > 0.0) {
                return None;
            }
            (tb - t_foot0) / r
        }
    };
    let (tops, foot) = march(slabs, q0, t_surface_k);
    Some(Geotherm { slabs: slabs.to_vec(), t_surface_k, tops, foot })
}

impl Geotherm {
    /// Heat flowing up through the surface, W/m2.
    pub fn q_surface(&self) -> f64 {
        self.tops.first().map_or(self.foot.2, |t| t.2)
    }

    /// Total depth of the column, m.
    pub fn depth_m(&self) -> f64 {
        self.foot.0
    }

    /// Temperature, K, at `depth_m`: exact within the column; below it the
    /// foot's temperature continued with the last slab's k and no heat
    /// sources (Blackwell's extrapolation below his Moho).
    pub fn temperature_k(&self, depth_m: f64) -> f64 {
        if depth_m <= 0.0 {
            return self.t_surface_k;
        }
        if depth_m >= self.foot.0 {
            let k = self.slabs.last().map_or(1.0, |s| s.k_w_m_k);
            return self.foot.1 + self.foot.2 * (depth_m - self.foot.0) / k;
        }
        let i = self.slab_at(depth_m);
        let (z0, t0, q0) = self.tops[i];
        let s = &self.slabs[i];
        let dz = depth_m - z0;
        t0 + q0 * dz / s.k_w_m_k - s.a_w_m3 * dz * dz / (2.0 * s.k_w_m_k)
    }

    /// Heat flux flowing up, W/m2, at `depth_m` (the foot's below the column).
    pub fn flux(&self, depth_m: f64) -> f64 {
        if depth_m <= 0.0 {
            return self.q_surface();
        }
        if depth_m >= self.foot.0 {
            return self.foot.2;
        }
        let i = self.slab_at(depth_m);
        let (z0, _, q0) = self.tops[i];
        q0 - self.slabs[i].a_w_m3 * (depth_m - z0)
    }

    fn slab_at(&self, depth_m: f64) -> usize {
        let mut i = 0;
        while i + 1 < self.slabs.len() && depth_m >= self.tops[i + 1].0 {
            i += 1;
        }
        i
    }

    /// (depth m, T K) at the surface, at every slab's foot, and between so
    /// that no step is longer than `dz_max_m`.
    pub fn points(&self, dz_max_m: f64) -> Vec<(f64, f64)> {
        let mut out = vec![(0.0, self.t_surface_k)];
        for (i, s) in self.slabs.iter().enumerate() {
            if s.thickness_m <= 0.0 {
                continue;
            }
            let n = if dz_max_m > 0.0 { (s.thickness_m / dz_max_m).ceil().max(1.0) as usize } else { 1 };
            let z0 = self.tops[i].0;
            for j in 1..=n {
                let z = if j == n { z0 + s.thickness_m } else { z0 + s.thickness_m * j as f64 / n as f64 };
                out.push((z, self.temperature_k(z)));
            }
        }
        out
    }
}

/// Blackwell Eq. 1: the surface heat flow of a crust whose heat production
/// falls off exponentially, `Q = Q0 + A0 b` (the "linear heat flow-heat
/// production relation", W/m2).
pub fn exponential_surface_flux(q0_w_m2: f64, a0_w_m3: f64, b_m: f64) -> f64 {
    q0_w_m2 + a0_w_m3 * b_m
}

/// Blackwell Eq. 4 / Hacker lecture 3: temperature, K, at `z_m` in a crust of
/// conductivity `k` whose heat production is `A0 exp(-z/b)` over a reduced
/// heat flow `Q0`: `T = T0 + Q0 z/k + A0 b^2 (1 - exp(-z/b)) / k`.
pub fn exponential_crust_t_k(z_m: f64, t0_k: f64, q0_w_m2: f64, a0_w_m3: f64, b_m: f64, k_w_m_k: f64) -> f64 {
    t0_k + q0_w_m2 * z_m / k_w_m_k + a0_w_m3 * b_m * b_m * (1.0 - exp(-z_m / b_m)) / k_w_m_k
}

// ---- the layer column ------------------------------------------------------

/// How a column of layers is laid out for the geotherm and the P-T path.
#[derive(Clone, Copy, Debug)]
pub struct Setting {
    /// Footprint, m2: a layer's thickness is its bulk volume over this.
    pub area_m2: f64,
    pub bc: Boundary,
    pub t_surface_k: f64,
    /// Heat production is taken this many Gyr before today (0 = now).
    pub age_gyr: f64,
    /// Gravity for the lithostatic pressure, m/s2.
    pub gravity_m_s2: f64,
}

impl Setting {
    /// Heat production as of now, `flex::G_STD` gravity.
    pub fn new(area_m2: f64, bc: Boundary, t_surface_k: f64) -> Setting {
        Setting { area_m2, bc, t_surface_k, age_gyr: 0.0, gravity_m_s2: G_STD }
    }
}

/// A layer as a slab at temperature `t_k`: its bulk thickness over `area_m2`,
/// its conductivity at `t_k` and its heat production at `age_gyr`.
pub fn slab_of(l: &Layer, area_m2: f64, age_gyr: f64, t_k: f64) -> Option<Slab> {
    if !(area_m2 > 0.0 && area_m2.is_finite()) {
        return None;
    }
    let k = conductivity(l, t_k)?.k_w_m_k;
    Some(Slab { thickness_m: island::bulk_volume_m3(l) / area_m2, k_w_m_k: k, a_w_m3: layer_heat_w_per_m3(l, age_gyr) })
}

/// The geotherm of a column of layers, top first. Each layer's k is taken at
/// the layer's own mean temperature, found by iterating (halved steps from
/// 300 K, until no layer moves 0.01 K or 60 passes). judgment: k constant
/// within a layer, so a layer a few km thick over a large temperature range
/// should be split. `None` if a layer has no sourced conductivity.
pub fn geotherm_of(column: &[Layer], s: &Setting) -> Option<Geotherm> {
    let mut temps = vec![T_REF_K; column.len()];
    let mut last = None;
    for _ in 0..60 {
        let slabs: Option<Vec<Slab>> = column.iter().zip(&temps).map(|(l, &t)| slab_of(l, s.area_m2, s.age_gyr, t)).collect();
        let g = solve_slabs(&slabs?, s.bc, s.t_surface_k)?;
        let mut moved = 0.0f64;
        let mut z = 0.0;
        for (i, sl) in g.slabs.iter().enumerate() {
            let mean = 0.5 * (g.temperature_k(z) + g.temperature_k(z + sl.thickness_m));
            let next = 0.5 * (temps[i] + mean);
            moved = moved.max((next - temps[i]).abs());
            temps[i] = next;
            z += sl.thickness_m;
        }
        last = Some(g);
        if moved < 0.01 {
            break;
        }
    }
    last
}

/// `geotherm_of` as (depth m, T K) points, no step longer than `dz_max_m`.
pub fn geotherm(column: &[Layer], s: &Setting, dz_max_m: f64) -> Option<Vec<(f64, f64)>> {
    Some(geotherm_of(column, s)?.points(dz_max_m))
}

/// Lithostatic pressure, kbar, at `depth_m` down the column: the sum of
/// `rho g dz` over the layers above (each at its own bulk density; 1 kbar =
/// 1e8 Pa). `None` below the foot of the column.
pub fn pressure_kbar(column: &[Layer], s: &Setting, depth_m: f64) -> Option<f64> {
    if !(s.area_m2 > 0.0) || depth_m < 0.0 {
        return None;
    }
    let mut p_pa = 0.0;
    let mut rest = depth_m;
    for l in column {
        let h = island::bulk_volume_m3(l) / s.area_m2;
        let dz = rest.min(h);
        p_pa += bulk_density_kg_m3(l) * s.gravity_m_s2 * dz;
        rest -= dz;
        if rest <= 0.0 {
            return Some(p_pa / 1.0e8);
        }
    }
    if rest <= 1.0e-9 * depth_m.max(1.0) {
        Some(p_pa / 1.0e8)
    } else {
        None
    }
}

/// The hook for metamorphism: (pressure kbar, temperature K) of the rock at
/// `depth_m` down the column, the pressure lithostatic from the layers'
/// densities above and the temperature from `geotherm_of`.
pub fn pt_path(column: &[Layer], s: &Setting, depth_m: f64) -> Option<(f64, f64)> {
    let p = pressure_kbar(column, s, depth_m)?;
    let g = geotherm_of(column, s)?;
    Some((p, g.temperature_k(depth_m)))
}

// ---- the sea floor -----------------------------------------------------------

/// Oceanic lithosphere constants, Sandwell 2001 lecture notes parameter table
/// (geotherm.md B1): mantle temperature 1300 C, diffusivity 8e-7 m2/s,
/// conductivity 3.3 W/m/K (the sea floor's own, `flex::KAPPA` is Parsons &
/// Sclater's 0.804e-6).
pub const OCEAN_T_MANTLE_K: f64 = 1300.0 + 273.15;
pub const OCEAN_KAPPA_M2_S: f64 = 8.0e-7;
pub const OCEAN_K_W_M_K: f64 = 3.3;

/// Half-space cooling (Sandwell Eq. 23): temperature, K, at `z_m` below sea
/// floor of `age_myr`, `T = Ts + (Tm - Ts) erf(z / (2 sqrt(kappa t)))`. At
/// age 0 every depth is the mantle's.
pub fn oceanic_t_k(z_m: f64, age_myr: f64, t_surface_k: f64, t_mantle_k: f64, kappa_m2_s: f64) -> f64 {
    if z_m <= 0.0 {
        return t_surface_k;
    }
    let t = age_myr.max(0.0) * MYR_S;
    if t <= 0.0 {
        return t_mantle_k;
    }
    t_surface_k + (t_mantle_k - t_surface_k) * erf(z_m / (2.0 * sqrt(kappa_m2_s * t)))
}

/// Surface heat flow of that sea floor, W/m2 (Sandwell Eq. 29, Hacker
/// lecture 3): `q = k (Tm - Ts) / sqrt(pi kappa t)`. Infinite at age 0.
pub fn oceanic_heat_flow_w_m2(age_myr: f64, t_surface_k: f64, t_mantle_k: f64, k_w_m_k: f64, kappa_m2_s: f64) -> f64 {
    k_w_m_k * (t_mantle_k - t_surface_k) / sqrt(PI * kappa_m2_s * age_myr.max(0.0) * MYR_S)
}

/// The half-space geotherm of a sea floor at the given depths, (depth m, T K).
pub fn oceanic_geotherm(age_myr: f64, t_surface_k: f64, t_mantle_k: f64, kappa_m2_s: f64, depths_m: &[f64]) -> Vec<(f64, f64)> {
    depths_m.iter().map(|&z| (z, oceanic_t_k(z, age_myr, t_surface_k, t_mantle_k, kappa_m2_s))).collect()
}

#[cfg(test)]
#[path = "../../../tests/world/chem/heat__tests.rs"]
mod tests;
