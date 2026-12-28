//! Physical properties of a melt from its composition: density, the water and
//! carbon dioxide it can hold, and the thermal numbers of Hawaiian basalt lava.
//!
//! Sources, all read in full and extracted in source notes: :
//! - melt-density.md: DensityX (Iacovino & Till 2019, Volcanica 2:1), which
//!   carries the partial molar volumes of Lange & Carmichael 1987, Lange 1997,
//!   Liu 2006, Guo et al. 2014, Ochs & Lange 1999 and Kress & Carmichael 1991.
//!   Chosen over Bottinga & Weill 1970 because it is the one table that has
//!   the pressure term, the iron split (FeO, Fe2O3) and H2O, all verbatim, and
//!   its paper Table 1 and its code agree digit for digit. Bottinga & Weill's
//!   Table 5 is used in the tests as an independent cross-check.
//! - volatile-solubility.md: the Dixon 1997 basalt model as VolatileCalc
//!   implements it (Newman & Lowenstern 2002 eqs. 1-3 and Table 1), with the
//!   speciation and the fugacities of the Dixon 1992 thesis (eq. 12, Tables 8
//!   and 9).
//! - lava-thermal.md: Peck 1978 (USGS PP 935-B) for heat capacity, latent
//!   heat and conductivity; Robertson & Peck 1974 for the porosity law.
//!
//! Not implemented, because no source in those files gives a law (only point
//! values): the effect of crystals and bubbles on viscosity (Chevrel et al.
//! 2018 quote Maron-Pierce and Llewellin & Manga results as numbers, and Shaw
//! et al. 1968 give 25 % crystals doubling the liquid viscosity, but none
//! prints the equation); a liquid-basalt heat capacity above 1400 K; the
//! conductivity of molten basalt (the only statement, Murase & McBirney via
//! Peck, is secondhand and opposite in sign to Peck's own fit); CO2 in the
//! density model (no partial molar volume is printed).
//!
//! Transcendentals go through `libm` only.

use super::lava::glass_transition_k;
use super::oxide::{Ox, Oxides};
use super::rate::R_GAS;

// ---------------------------------------------------------------------------
// Density
// ---------------------------------------------------------------------------

/// One oxide component of the density model: partial molar volume `v`
/// (cm^3/mol) at `t_ref` (K) and 1 bar, and its derivatives with T
/// (cm^3/mol/K) and P (cm^3/mol/bar).
struct Component {
    ox: Ox,
    v: f64,
    dv_dt: f64,
    dv_dp: f64,
    t_ref: f64,
}

/// DensityX components. Values: melt-density.md section B, "Table 1 of the
/// paper" (IMG-verified) and "Code constants" (DensityX.py lines 128-212,
/// read verbatim); the two agree in every value. Sources per footnote: Vbar
/// of SiO2, Al2O3, MgO, CaO, Na2O, K2O from Lange 1997 and TiO2 from Lange &
/// Carmichael 1987 at 1773 K; Fe2O3 (Liu 2006) and FeO (Guo et al. 2014) at
/// 1723 K; H2O (Ochs & Lange 1999) at 1273 K. dV/dT of SiO2 is "-" in the
/// table and 0.0 in the code. dV/dP of the anhydrous oxides is Kress &
/// Carmichael 1991, of H2O Ochs & Lange 1999.
const DENSITY_COMPONENTS: [Component; 10] = [
    Component { ox: Ox::SiO2, v: 26.86, dv_dt: 0.0, dv_dp: -0.000189, t_ref: 1773.0 },
    Component { ox: Ox::TiO2, v: 28.32, dv_dt: 0.00724, dv_dp: -0.000231, t_ref: 1773.0 },
    Component { ox: Ox::Al2O3, v: 37.42, dv_dt: 0.00262, dv_dp: -0.000226, t_ref: 1773.0 },
    Component { ox: Ox::Fe2O3, v: 41.5, dv_dt: 0.0, dv_dp: -0.000253, t_ref: 1723.0 },
    Component { ox: Ox::FeO, v: 12.68, dv_dt: 0.00369, dv_dp: -0.000045, t_ref: 1723.0 },
    Component { ox: Ox::MgO, v: 12.02, dv_dt: 0.00327, dv_dp: 0.000027, t_ref: 1773.0 },
    Component { ox: Ox::CaO, v: 16.9, dv_dt: 0.00374, dv_dp: 0.000034, t_ref: 1773.0 },
    Component { ox: Ox::Na2O, v: 29.65, dv_dt: 0.00768, dv_dp: -0.00024, t_ref: 1773.0 },
    Component { ox: Ox::K2O, v: 47.28, dv_dt: 0.01208, dv_dp: -0.000675, t_ref: 1773.0 },
    Component { ox: Ox::H2O, v: 22.9, dv_dt: 0.0095, dv_dp: -0.00032, t_ref: 1273.0 },
];

/// Density of a silicate melt, kg/m^3, at `t_k` kelvin and `p_bar` bar.
///
/// DensityX paper eqs. 1-3 (melt-density.md B): rho = sum(X_i M_i) / V_liq
/// with V_liq = sum X_i [Vbar_i(Tref, 1 bar) + dVbar_i/dT (T - Tref) +
/// dVbar_i/dP (P - 1 bar)], X_i the oxide mole fractions. Written with the
/// oxide weights w_i it is rho = sum(w_i) / sum(w_i / M_i * Vbar_i(T, P)),
/// so the analysis need not be normalised.
///
/// judgment: oxides the model has no volume for (MnO, P2O5, Cr2O3, NiO, CO2,
/// S, Cl) are left out and the rest taken as the whole melt, as DensityX
/// does with MnO and P2O5 ("not in the model"). judgment: molar masses are
/// the world's (`Ox::molar_mass`, CIAAW 2024), not the code's own, which
/// differ in the fifth figure. Valid range: `in_density_range`. Reproduces
/// in-situ high-pressure densities to within 5 % (2 sigma), paper p.2.
/// Returns 0.0 for an analysis with none of the model's oxides.
pub fn melt_density(ox: &Oxides, t_k: f64, p_bar: f64) -> f64 {
    let mut mass = 0.0;
    let mut volume = 0.0;
    for c in &DENSITY_COMPONENTS {
        let w = ox.get(c.ox);
        if !(w > 0.0) {
            continue;
        }
        mass += w;
        let v = c.v + c.dv_dt * (t_k - c.t_ref) + c.dv_dp * (p_bar - 1.0);
        volume += w / c.ox.molar_mass() * v;
    }
    if !(volume > 0.0) {
        return 0.0;
    }
    1000.0 * mass / volume
}

/// Upper limits of the DensityX calibration, mol% of each oxide over the
/// model's ten (melt-density.md B, "Validity (paper p.2)": "SiO2 37-75 mol%;
/// TiO2 <= 4; Al2O3 <= 27; Fe2O3 <= 15; MgO <= 38; CaO <= 43; Na2O <= 33;
/// K2O <= 29; H2O < 19 mol%").
const DENSITY_MOL_MAX: [(Ox, f64); 8] = [
    (Ox::TiO2, 4.0),
    (Ox::Al2O3, 27.0),
    (Ox::Fe2O3, 15.0),
    (Ox::MgO, 38.0),
    (Ox::CaO, 43.0),
    (Ox::Na2O, 33.0),
    (Ox::K2O, 29.0),
    (Ox::H2O, 19.0),
];

/// Whether `melt_density` is inside what DensityX was calibrated on: oxide
/// mol% inside the limits above (SiO2 37 to 75), 1 to 30000 bar, and T from
/// the glass transition up to 1900 K (1627 C).
///
/// judgment: the paper gives "glass-transition T" as the lower end and no
/// number; the melt's own GRD glass transition (`glass_transition_k`,
/// viscosity 10^12 Pa s) is used.
pub fn in_density_range(ox: &Oxides, t_k: f64, p_bar: f64) -> bool {
    let mut model = Oxides::default();
    for c in &DENSITY_COMPONENTS {
        model.0[c.ox as usize] = ox.get(c.ox);
    }
    if !(model.total() > 0.0) {
        return false;
    }
    let mol = model.mole_fractions();
    let sio2 = 100.0 * mol[Ox::SiO2 as usize];
    if !(sio2 >= 37.0 && sio2 <= 75.0) {
        return false;
    }
    for (o, max) in DENSITY_MOL_MAX {
        if 100.0 * mol[o as usize] > max {
            return false;
        }
    }
    p_bar >= 1.0 && p_bar <= 30_000.0 && t_k >= glass_transition_k(ox) && t_k <= 1900.0
}

// ---------------------------------------------------------------------------
// H2O and CO2 solubility in basaltic melt
// ---------------------------------------------------------------------------

/// Gas constant in cm^3 bar / (mol K): R_GAS in J/(mol K) times 10 (1 J = 10
/// cm^3 bar).
const R_CM3_BAR: f64 = R_GAS * 10.0;

/// Reference temperature of the basalt model, 1200 C = 1473.15 K
/// (volatile-solubility.md A, Table 1: "Reference T for H2O (C) 1200", same
/// for CO2).
const T0_K: f64 = 1473.15;

/// Molar volume of H2O in basalt melt, cm^3/mol (A, Table 1; Dixon et al.
/// 1995), and of CO2 (A, Table 1: 23; Pan et al. 1991).
const V_H2O: f64 = 12.0;
const V_CO2: f64 = 23.0;

/// Weight of the anhydrous melt per single-oxygen formula unit, g/mol (A,
/// Table 1: "Weight of melt, anhydrous single-O basis 36.6", Silver et al.
/// 1990). Converts mole fractions of dissolved volatile to weight.
const MELT_G_PER_MOL: f64 = 36.6;

/// Mole fraction of molecular H2O at 1 bar and 1200 C against the melt's SiO2
/// in wt%: X = -3.04e-5 + 1.29e-6 SiO2 (A, NL2002 eq. 3; Dixon 1997). Equals
/// 3.28e-5 at 49 wt% SiO2, the Dixon et al. 1995 value.
const X_H2O_REF: (f64, f64) = (-3.04e-5, 1.29e-6);

/// Mole fraction of dissolved carbonate at 1 bar and 1200 C against SiO2 in
/// wt%: X = 8.70e-6 - 1.70e-7 SiO2 (A, NL2002 eq. 2; Dixon 1997).
const X_CO3_REF: (f64, f64) = (8.70e-6, -1.70e-7);

/// The composition range the SiO2 terms were fitted on: "tholeiite (~49 wt%)
/// to nephelinite (~40 wt%)" (A and C, VESIcal text on Dixon 1997), and for
/// basalts with more SiO2 "results for 49 wt% SiO2 generally applicable for
/// other basaltic rocks with <52 wt% SiO2" (A, p.601).
///
/// judgment: SiO2 is held inside 40 to 49 wt% before the two lines above are
/// applied. Without the cap the CO2 line goes to zero at 51.2 wt% SiO2 (C:
/// VolatileCalc errors out) while the Dixon 1992 thesis measured 3.8e-7 in a
/// 50.8 wt% MORB glass.
const SIO2_CLAMP: (f64, f64) = (40.0, 49.0);

/// Speciation constants of H2O in basaltic glass, A', B', C' of the thesis
/// regular-solution fit (volatile-solubility.md B, eq. 12, p.29: Silver &
/// Stolper 1989 values for albitic glass, "the thesis adopts these for
/// basalt"): -ln[X_OH^2 / (X_m (1 - X_OH - X_m))] = A' + B' X_OH + C' X_m.
/// judgment: Dixon 1997's own speciation equation was not readable, so the
/// thesis constants stand in.
const SPEC_A: f64 = 0.403;
const SPEC_B: f64 = 15.333;
const SPEC_C: f64 = 10.894;

/// Pure H2O fugacity at 1200 C against total pressure, (bar, bar): Dixon 1992
/// thesis Table 8 (p.65, IMG-verified; modified Redlich-Kwong, Holloway 1977 /
/// Flowers 1979), columns P and fH2O.
const F_H2O_1200: [(f64, f64); 19] = [
    (1.0, 1.000),
    (5.0, 4.999),
    (10.0, 9.998),
    (25.0, 24.986),
    (50.0, 49.946),
    (100.0, 99.794),
    (200.0, 199.238),
    (300.0, 298.426),
    (400.0, 397.460),
    (500.0, 496.407),
    (600.0, 595.386),
    (700.0, 694.481),
    (800.0, 793.781),
    (900.0, 893.376),
    (1000.0, 993.353),
    (2000.0, 2031.960),
    (3000.0, 3190.161),
    (4000.0, 4526.357),
    (5000.0, 6091.760),
];

/// Pure CO2 fugacity at 1200 C against total pressure, (bar, bar): thesis
/// Table 9 (p.66, IMG-verified), columns P and fCO2 (the P = 0 row, f = 0, is
/// left out).
const F_CO2_1200: [(f64, f64); 11] = [
    (100.0, 102.13),
    (200.0, 208.67),
    (300.0, 319.81),
    (400.0, 435.76),
    (500.0, 556.72),
    (600.0, 682.91),
    (700.0, 814.53),
    (800.0, 951.80),
    (900.0, 1095.00),
    (1000.0, 1244.20),
    (2000.0, 3127.11),
];

/// Fugacity of the pure fluid in bar at total pressure `p_bar`, from a table
/// of (P, f) at 1200 C. The fugacity coefficient f/P is interpolated linearly
/// in P between the table rows, from 1 at P = 0 (the definition of fugacity),
/// and continued past the last row on the slope of the last two rows.
///
/// judgment: Holloway's and Flowers's Redlich-Kwong parameters are not in the
/// source files, so the 1200 C table stands in for the equation of state at
/// every temperature. The coefficient of CO2 at 1 kbar falls with T, so the
/// error grows away from 1200 C; the model's own stated reach is within 200 C
/// of it (A, p.598). Linear interpolation of the coefficient reproduces the
/// VolatileCalc check pressures (tests) to a few per cent.
fn fugacity_bar(table: &[(f64, f64)], p_bar: f64) -> f64 {
    if !(p_bar > 0.0) {
        return 0.0;
    }
    let phi_at = |i: usize| table[i].1 / table[i].0;
    let n = table.len();
    let (mut p0, mut phi0) = (0.0, 1.0);
    for i in 0..n {
        let (p1, phi1) = (table[i].0, phi_at(i));
        if p_bar <= p1 {
            return p_bar * (phi0 + (phi1 - phi0) * (p_bar - p0) / (p1 - p0));
        }
        p0 = p1;
        phi0 = phi1;
    }
    let (pa, pb) = (table[n - 2].0, table[n - 1].0);
    let slope = (phi_at(n - 1) - phi_at(n - 2)) / (pb - pa);
    p_bar * (phi_at(n - 1) + slope * (p_bar - pb))
}

fn h2o_fugacity_bar(p_bar: f64) -> f64 {
    fugacity_bar(&F_H2O_1200, p_bar)
}

fn co2_fugacity_bar(p_bar: f64) -> f64 {
    fugacity_bar(&F_CO2_1200, p_bar)
}

/// The melt's SiO2 held to the fitted range (see `SIO2_CLAMP`).
fn sio2_fit(sio2_wt: f64) -> f64 {
    sio2_wt.clamp(SIO2_CLAMP.0, SIO2_CLAMP.1)
}

/// Henry's-law factor of a species: mole fraction in the melt per bar of
/// fugacity at `p_bar` and `t_k`, `x_ref * exp(-V (P - 1) / (R T))` (NL2002
/// eq. 1 with P0 = 1 bar, no heat-of-solution term for basalt, A p.598).
fn henry(x_ref: f64, v_cm3: f64, p_bar: f64, t_k: f64) -> f64 {
    x_ref * libm::exp(-v_cm3 * (p_bar - 1.0) / (R_CM3_BAR * t_k))
}

fn x_h2o_ref(sio2_wt: f64) -> f64 {
    (X_H2O_REF.0 + X_H2O_REF.1 * sio2_fit(sio2_wt)).max(0.0)
}

fn x_co3_ref(sio2_wt: f64) -> f64 {
    (X_CO3_REF.0 + X_CO3_REF.1 * sio2_fit(sio2_wt)).max(0.0)
}

/// Root of an increasing function on `[lo, hi]` by bisection (`f(lo) < 0 <
/// f(hi)` assumed; 200 halvings, far below f64 resolution).
fn bisect_increasing(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Mole fraction of hydroxyl from that of molecular water, by the speciation
/// equation (thesis eq. 12): the root of
/// 2 ln X_OH - ln[X_m (1 - X_OH - X_m)] + A' + B' X_OH + C' X_m, which rises
/// from -infinity at X_OH = 0 to +infinity at 1 - X_m.
fn hydroxyl_fraction(x_m: f64) -> f64 {
    if !(x_m > 0.0) {
        return 0.0;
    }
    bisect_increasing(
        |x| 2.0 * libm::log(x) - libm::log(x_m * (1.0 - x - x_m)) + SPEC_A + SPEC_B * x + SPEC_C * x_m,
        1e-300,
        1.0 - x_m - 1e-15,
    )
}

/// Mole fraction of total water, X_B = X_m + X_OH / 2 (thesis eq. 14).
fn total_water_fraction(x_m: f64) -> f64 {
    x_m + 0.5 * hydroxyl_fraction(x_m)
}

/// Dissolved-species mole fraction `x` of a volatile of molar mass `m` as
/// weight per cent of the melt, on the single-oxygen basis of `MELT_G_PER_MOL`.
fn fraction_to_wt_pct(x: f64, m: f64) -> f64 {
    100.0 * x * m / (x * m + (1.0 - x) * MELT_G_PER_MOL)
}

/// The inverse of `fraction_to_wt_pct`.
fn wt_pct_to_fraction(w: f64, m: f64) -> f64 {
    let n_v = w / m;
    n_v / (n_v + (100.0 - w) / MELT_G_PER_MOL)
}

/// Total H2O dissolved in basaltic melt in equilibrium with pure H2O fluid,
/// wt%, at `p_bar` and `t_k`, for a melt of `sio2_wt` wt% SiO2.
///
/// Molecular water follows Henry's law in fugacity (NL2002 eq. 1 and 3,
/// volatile-solubility.md A), V = 12 cm^3/mol; the hydroxyl is added by the
/// speciation equation and the weight by the single-oxygen melt weight 36.6
/// g/mol. Calibration: pure-H2O experiments 200-980 bar at 1200 C (thesis
/// abstract), the model's own reach "< 5000 bar", T within 200 C of 1200 C
/// (A, p.598), SiO2 40 to 49 wt% (held, see `SIO2_CLAMP`), H2O < 11 wt%. See
/// `solubility_in_range`. Fugacities: see `fugacity_bar`.
pub fn h2o_solubility_wt(p_bar: f64, t_k: f64, sio2_wt: f64) -> f64 {
    let f = h2o_fugacity_bar(p_bar);
    let x_m = henry(x_h2o_ref(sio2_wt), V_H2O, p_bar, t_k) * f;
    fraction_to_wt_pct(total_water_fraction(x_m), Ox::H2O.molar_mass())
}

/// CO2 dissolved as carbonate in basaltic melt in equilibrium with pure CO2
/// fluid, ppm by weight, at `p_bar` and `t_k` for `sio2_wt` wt% SiO2.
///
/// Henry's law in fugacity with the Dixon 1997 SiO2-dependent constant (NL2002
/// eq. 1 and 2; V = 23 cm^3/mol), converted to weight by the single-oxygen
/// melt weight. Calibration as `h2o_solubility_wt`, except the fugacity table
/// ends at 2000 bar. CO2 solubility is independent of H2O (thesis abstract;
/// NL2002 p.598).
pub fn co2_solubility_ppm(p_bar: f64, t_k: f64, sio2_wt: f64) -> f64 {
    let f = co2_fugacity_bar(p_bar);
    let x = henry(x_co3_ref(sio2_wt), V_CO2, p_bar, t_k) * f;
    1.0e4 * fraction_to_wt_pct(x, Ox::CO2.molar_mass())
}

/// Pressure at which a melt with `h2o_wt` wt% total H2O and `co2_ppm` ppm CO2
/// (by weight) is saturated in a mixed H2O-CO2 fluid, bar.
///
/// NL2002 p.598: H2O and CO2 solubilities are independent of each other and
/// the two gases mix ideally in the vapour, so each species needs the
/// fugacity f_i(P) = y_i f_i^pure(P); P is the one where the vapour mole
/// fractions y_H2O + y_CO2 = 1 (NL2002: "P is iterated ... until the mole
/// fractions of CO2 and H2O in the vapor sum to unity"; bisection here).
/// Returns 0.0 for a melt with neither volatile, and `f64::INFINITY` when
/// saturation would lie above 20000 bar, far outside the fugacity tables.
pub fn saturation_pressure_bar(h2o_wt: f64, co2_ppm: f64, t_k: f64, sio2_wt: f64) -> f64 {
    let x_b = wt_pct_to_fraction(h2o_wt.max(0.0), Ox::H2O.molar_mass());
    let x_m = if x_b > 0.0 { bisect_increasing(|x| total_water_fraction(x) - x_b, 1e-300, x_b) } else { 0.0 };
    let x_c = wt_pct_to_fraction(co2_ppm.max(0.0) * 1.0e-4, Ox::CO2.molar_mass());
    if x_m == 0.0 && x_c == 0.0 {
        return 0.0;
    }
    let (kh, kc) = (x_h2o_ref(sio2_wt), x_co3_ref(sio2_wt));
    // The vapour mole fractions the melt demands at pressure p, less one; it
    // falls as p rises.
    let excess = |p: f64| {
        let y_h = if x_m > 0.0 { x_m / (henry(kh, V_H2O, p, t_k) * h2o_fugacity_bar(p)) } else { 0.0 };
        let y_c = if x_c > 0.0 { x_c / (henry(kc, V_CO2, p, t_k) * co2_fugacity_bar(p)) } else { 0.0 };
        y_h + y_c - 1.0
    };
    const P_MAX: f64 = 20_000.0;
    if excess(P_MAX) > 0.0 {
        return f64::INFINITY;
    }
    bisect_increasing(|p| -excess(p), 1e-3, P_MAX)
}

/// Whether the solubility model is inside what it was built and checked on:
/// T within 200 C of the 1200 C reference (NL2002 p.598), P up to 5000 bar
/// for H2O ("isobar macro < 5000 bar", p.602) and 2000 bar for CO2 (the end of
/// the fugacity table), SiO2 40 to 52 wt% (nephelinite to "other basaltic
/// rocks with < 52 wt% SiO2", p.601). `with_co2`: the melt holds CO2, so the
/// tighter pressure limit applies.
pub fn solubility_in_range(p_bar: f64, t_k: f64, sio2_wt: f64, with_co2: bool) -> bool {
    let p_max = if with_co2 { 2000.0 } else { 5000.0 };
    p_bar >= 0.0 && p_bar <= p_max && (t_k - T0_K).abs() <= 200.0 && sio2_wt >= SIO2_CLAMP.0 && sio2_wt < 52.0
}

// ---------------------------------------------------------------------------
// Thermal properties of Hawaiian basalt lava
// ---------------------------------------------------------------------------

/// Joules per thermochemical calorie (definition; lava-thermal.md header:
/// "1 cal = 4.184 J").
const CAL_J: f64 = 4.184;

/// Specific heat of Alae basalt, J/kg/K, at `t_k` kelvin: Peck 1978 abstract
/// (lava-thermal.md A), "calculated by R.A. Robie from modal and laboratory
/// mineral data": c = 0.2356 + 4.3635e-5 T - 6.3440e3 / T^2, cal/g/K, T in K.
/// It follows the printed Table 8 of the same report (0.1783 at 300 K, 0.2927
/// at 1400 K) to 0.5 %.
///
/// Calibrated 300 to 1400 K, a crystalline assemblage of the Alae modal
/// minerals. No liquid-basalt or glass heat capacity is in the sources, so
/// there is none above 1400 K here; the law is not clipped.
pub fn basalt_specific_heat(t_k: f64) -> f64 {
    CAL_J * 1000.0 * (0.2356 + 4.3635e-5 * t_k - 6.3440e3 / (t_k * t_k))
}

/// Latent heat of crystallisation released by Hawaiian tholeiite lava, J/kg:
/// 80 cal/g, "the best match of computed vs observed temperatures" in Alae
/// lava lake, "a latent heat of 80 +- 10 cal/g (from 80 percent
/// crystallization)" (Peck 1978, lava-thermal.md A). Calculated from mineral
/// heats of fusion: 77-67 cal/g released in the lake (94-85 cal/g for fully
/// crystalline basalt).
pub const LATENT_HEAT_CRYSTALLISATION: f64 = 80.0 * CAL_J * 1000.0;

/// Fraction of the latent heat released once the lava has cooled to `t_c`
/// degrees Celsius: Peck's distribution (lava-thermal.md A, p.45): "30 percent
/// from 1,140 to 1,080 C, 41 percent from 1,080 to 1,050 C, and 29 percent
/// from 1,050 to 980 C". judgment: uniform release inside each interval (the
/// source gives only the three totals). 0 above 1140 C, 1 below 980 C.
pub fn latent_heat_released_fraction(t_c: f64) -> f64 {
    const STEPS: [(f64, f64); 4] = [(1140.0, 0.0), (1080.0, 0.30), (1050.0, 0.71), (980.0, 1.0)];
    if t_c >= STEPS[0].0 {
        return 0.0;
    }
    for w in STEPS.windows(2) {
        let ((t_hi, f_hi), (t_lo, f_lo)) = (w[0], w[1]);
        if t_c >= t_lo {
            return f_hi + (f_lo - f_hi) * (t_hi - t_c) / (t_hi - t_lo);
        }
    }
    1.0
}

/// Effective thermal diffusivity of the cooling Alae lava lake, m^2/s: the
/// best constant 1-D fit, 0.006 cm^2/s (Peck 1978 abstract, lava-thermal.md A).
pub const LAVA_DIFFUSIVITY: f64 = 6.0e-7;

/// Thermal conductivity of vesicular basalt, W/m/K, of porosity `porosity`
/// (0 to 1) at `t_c` degrees Celsius.
///
/// At room temperature K = (1.929 - 1.554 phi)^2 in 1e-3 cal/cm/s/C
/// (Robertson & Peck 1974 eq. 12 as Peck 1978 p.41-42: sqrt(K) = a + b
/// (gamma sqrt(K_s) + phi sqrt(K_a)), K_s = 6.1e-3, K_a = 0.063e-3, a = 0.2, b
/// = 0.7; measured on 61 Hawaiian basalts, phi to 0.40; 1 cal/cm/s/C =
/// 418.4 W/m/K, Robertson 1988 via lava-thermal.md D). Its temperature rise
/// is Peck's K_T = K_RT (1 + beta T) with beta = 0.0006 +- 0.0001 per C, the
/// fit to Alae cooling profiles to about 1100 C.
///
/// judgment: the factor is applied as printed, with T in C from 0 (K_RT was
/// measured at 35 C, a 2 % difference). Solid and partly crystalline basalt
/// only; the source's only molten-basalt statement (a 50 % fall to 1100 C,
/// Murase & McBirney, secondhand) disagrees in sign and is not used.
pub fn basalt_conductivity(porosity: f64, t_c: f64) -> f64 {
    let root = 1.929 - 1.554 * porosity.clamp(0.0, 1.0);
    418.4 * 1.0e-3 * root * root * (1.0 + 0.0006 * t_c)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/magma__tests.rs"]
mod tests;
