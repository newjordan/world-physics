//! Seawater: the Reference Composition, the carbonate system's equilibrium
//! constants, speciation from dissolved inorganic carbon (DIC) and total
//! alkalinity (TA), and the saturation state of calcite and aragonite.
//!
//! Sources, all read from the files named:
//!  * Reference Composition: Millero, Feistel, Wright & McDougall 2008, Deep-Sea
//!    Res. I 55: 50-72, as printed in the TEOS-10 Manual (IOC Manuals and
//!    Guides 56, 2010) Table D.3 and D.4 (the paper itself was paywalled; the
//!    Manual states Table D.3 is "extracted from Table 4 of Millero et al.
//!    (2008a) which is the official definition"). Extract:
//!    source notes: seawater-millero2008.md.
//!  * Equilibrium constants K0, K1, K2, KB, KS, KF, KW: Dickson, Sabine &
//!    Christian (eds.) 2007, Guide to Best Practices for Ocean CO2
//!    Measurements, ch. 5 section 7 (the Guide), eq. numbers cited per
//!    function. Concentrations are mol per kg of SOLUTION, T in kelvin, S the
//!    practical salinity. Every acid constant is on the "total" hydrogen ion
//!    scale except KS (bisulfate), which is on the "free" scale (Guide sec. 7
//!    opening paragraph).
//!  * Calcite and aragonite solubility: Mucci 1983, Am. J. Sci. 283: 780-799,
//!    eq. 10, 17 and Table 7, read from the scan. Extract:
//!    source notes: carbonate-constants.md.
//!
//! Transcendentals go through `libm` only (host and wasm agree).
//!
//! Not modelled (the Reference Composition holds none; the Guide's phosphate
//! and silicate constants are not in the extract; ammonia and sulphide are not
//! in the Guide chapter): the phosphate, silicate, NH3 and HS- terms of the
//! Guide's alkalinity definition. The terms that are modelled are HCO3-,
//! CO3 2-, B(OH)4-, OH-, [H+]free, HSO4- and HF.

use libm::{exp, exp10, log, log10, sqrt};

// ---------------------------------------------------------------------------
// The Reference Composition
// ---------------------------------------------------------------------------

/// Reference Salinity of Standard Seawater, g/kg: the Reference Salinity of a
/// Reference-Composition sample whose Practical Salinity is 35 (TEOS-10
/// Manual sec. 2.4: "SR of 35.165 04 g kg-1"; IAPWS R13-08 Table 1: normal
/// salinity 0.035 165 04 kg/kg).
pub const S_R: f64 = 35.165_04;

/// u_PS = 35.165 04 / 35 g/kg (TEOS-10 Manual eq. 2.4.1: S_R ~ u_PS S_P for
/// 2 < S_P < 42).
pub const U_PS: f64 = S_R / 35.0;

/// Molar mass of the Reference Salinity "sea salt", g/mol: M_S = sum X_j M_j
/// (TEOS-10 Manual Table D.4: 31.4038218).
pub const M_S: f64 = 31.403_821_8;

/// One solute of the Reference Composition (TEOS-10 Manual Table D.3).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Solute {
    pub name: &'static str,
    /// Valence Z_j.
    pub charge: i32,
    /// Molar mass M_j, g/mol (Wieser 2006, as printed in Table D.3).
    pub molar_mass: f64,
    /// Mole fraction of the solute X_j, in units of 1e-7 (sums to 10 000 000).
    pub x: u32,
    /// Mass fraction of the solute W_j as printed (sums to 1).
    pub w: f64,
}

/// The solutes, in Table D.3's order. Index with `Sol as usize`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Sol {
    Na,
    Mg,
    Ca,
    K,
    Sr,
    Cl,
    SO4,
    HCO3,
    Br,
    CO3,
    BOH4,
    F,
    OH,
    BOH3,
    CO2,
}

pub const N_SOLUTES: usize = 15;

const fn sol(name: &'static str, charge: i32, molar_mass: f64, x: u32, w: f64) -> Solute {
    Solute { name, charge, molar_mass, x, w }
}

/// Table D.3: "The sea salt composition definition for seawater of
/// Reference-Composition at 25 degC and 101325 Pa" (TEOS-10 Manual p. 144).
/// The species are as the table defines them: SO4 2- is total sulfate, F- is
/// total fluoride, B(OH)3 + B(OH)4- is total boron (no HSO4- or HF is listed).
pub const REFERENCE: [Solute; N_SOLUTES] = [
    sol("Na+", 1, 22.989_769_28, 4_188_071, 0.3065958),
    sol("Mg2+", 2, 24.305_0, 471_678, 0.0365055),
    sol("Ca2+", 2, 40.078, 91_823, 0.0117186),
    sol("K+", 1, 39.098_3, 91_159, 0.0113495),
    sol("Sr2+", 2, 87.62, 810, 0.0002260),
    sol("Cl-", -1, 35.453, 4_874_839, 0.5503396),
    sol("SO4 2-", -2, 96.062_6, 252_152, 0.0771319),
    sol("HCO3-", -1, 61.016_84, 15_340, 0.0029805),
    sol("Br-", -1, 79.904, 7_520, 0.0019134),
    sol("CO3 2-", -2, 60.008_9, 2_134, 0.0004078),
    sol("B(OH)4-", -1, 78.840_4, 900, 0.0002259),
    sol("F-", -1, 18.998_403_2, 610, 0.0000369),
    sol("OH-", -1, 17.007_33, 71, 0.0000038),
    sol("B(OH)3", 0, 61.833_0, 2_807, 0.0005527),
    sol("CO2", 0, 44.009_5, 86, 0.0000121),
];

impl Sol {
    pub fn solute(self) -> &'static Solute {
        &REFERENCE[self as usize]
    }
}

/// Reference Salinity (g/kg) of a sample of Reference Composition whose
/// Practical Salinity is `sp`: S_R = u_PS S_P (TEOS-10 Manual eq. 2.4.1).
pub fn reference_salinity(sp: f64) -> f64 {
    U_PS * sp
}

/// The Reference Composition scaled to Reference Salinity `s_r` (g/kg):
/// mol of each solute per kg of seawater, n_j = X_j S_R / M_S. Conservative
/// scaling: every ratio between solutes stays at the reference value. Only
/// the conservative ions (Na, Mg, Ca, K, Sr, Cl, SO4, Br, F and total boron)
/// mean anything off the reference point; the carbonate and borate species
/// (and OH-) are the reference sample's speciation at 25 degC and are not
/// re-equilibrated here (that is what `speciate` is for).
pub fn composition_sr(s_r: f64) -> [f64; N_SOLUTES] {
    let per_x = s_r / M_S * 1e-7;
    let mut n = [0.0; N_SOLUTES];
    for (i, sol) in REFERENCE.iter().enumerate() {
        n[i] = sol.x as f64 * per_x;
    }
    n
}

/// The Reference Composition at Practical Salinity `s`, mol/kg-solution.
pub fn composition(s: f64) -> [f64; N_SOLUTES] {
    composition_sr(reference_salinity(s))
}

/// Total calcium, mol/kg-solution, at Practical Salinity `s`.
pub fn calcium(s: f64) -> f64 {
    composition(s)[Sol::Ca as usize]
}

/// Total boron B(OH)3 + B(OH)4-, mol/kg-solution.
pub fn boron_total(s: f64) -> f64 {
    let n = composition(s);
    n[Sol::BOH3 as usize] + n[Sol::BOH4 as usize]
}

/// Total sulfate (the table's SO4 2-; it lists no HSO4-), mol/kg-solution.
pub fn sulfate_total(s: f64) -> f64 {
    composition(s)[Sol::SO4 as usize]
}

/// Total fluoride (the table's F-; it lists no HF), mol/kg-solution.
pub fn fluoride_total(s: f64) -> f64 {
    composition(s)[Sol::F as usize]
}

/// Ionic strength of the Reference Composition, mol/kg-solution:
/// I = 1/2 sum n_j Z_j^2 (the Guide's Table 3 prints 0.69734 at S = 35 for
/// its own recipe).
pub fn ionic_strength(s: f64) -> f64 {
    let n = composition(s);
    let mut sum = 0.0;
    for (i, sol) in REFERENCE.iter().enumerate() {
        sum += n[i] * (sol.charge * sol.charge) as f64;
    }
    0.5 * sum
}

// ---------------------------------------------------------------------------
// Equilibrium constants (the Guide, ch. 5 section 7)
// ---------------------------------------------------------------------------

/// ln(K0/k0), Weiss 1974 as the Guide's eq. 30: K0 = [CO2*] / f(CO2), f in
/// atm, so K0 is mol/kg-solution/atm. Guide: ln K0 = -3.5617 at S = 35,
/// 25 degC.
pub fn ln_k0(t: f64, s: f64) -> f64 {
    let tt = t / 100.0;
    93.4517 / tt - 60.2409
        + 23.3585 * log(tt)
        + s * (0.023517 - 0.023656 * tt + 0.0047036 * tt * tt)
}

/// log10(K1/k0), Lueker et al. 2000 as the Guide's eq. 40 (total hydrogen ion
/// scale): K1 = [H+][HCO3-]/[CO2*]. Guide: -5.8472 at S = 35, 25 degC.
pub fn log10_k1(t: f64, s: f64) -> f64 {
    -3633.86 / t + 61.2172 - 9.67770 * log(t) + 0.011555 * s - 0.0001152 * s * s
}

/// log10(K2/k0), Lueker et al. 2000 as the Guide's eq. 43 (total scale):
/// K2 = [H+][CO3 2-]/[HCO3-]. Guide: -8.9660 at S = 35, 25 degC.
pub fn log10_k2(t: f64, s: f64) -> f64 {
    -471.78 / t - 25.9290 + 3.16967 * log(t) + 0.01781 * s - 0.0001122 * s * s
}

/// ln(KB/k0), Dickson 1990b as the Guide's eq. 37 (total scale):
/// KB = [H+][B(OH)4-]/[B(OH)3]. Guide: -19.7964 at S = 35, 25 degC.
pub fn ln_kb(t: f64, s: f64) -> f64 {
    let r = sqrt(s);
    (-8966.90 - 2890.53 * r - 77.942 * s + 1.728 * s * r - 0.0996 * s * s) / t
        + (148.0248 + 137.1942 * r + 1.62142 * s)
        + (-24.4344 - 25.085 * r - 0.2474 * s) * log(t)
        + 0.053105 * r * t
}

/// I/m0, the Guide's eq. 34 ionic strength (mol/kg-H2O) used inside KS.
pub fn ionic_strength_guide(s: f64) -> f64 {
    19.924 * s / (1000.0 - 1.005 * s)
}

/// ln(KS/k0), Dickson 1990a as the Guide's eq. 33 (mol/kg-solution; the
/// hydrogen ion is on the FREE scale): KS = [H+]free [SO4 2-]/[HSO4-].
/// Guide: -2.30 at S = 35, 25 degC.
pub fn ln_ks(t: f64, s: f64) -> f64 {
    let i = ionic_strength_guide(s);
    let r = sqrt(i);
    let lt = log(t);
    -4276.1 / t + 141.328 - 23.093 * lt
        + (-13856.0 / t + 324.57 - 47.986 * lt) * r
        + (35474.0 / t - 771.54 + 114.723 * lt) * i
        - 2698.0 / t * i * r
        + 1776.0 / t * i * i
        + log(1.0 - 0.001005 * s)
}

/// ln(KF/k0), Perez & Fraga 1987 as the Guide's eq. 46 (total scale):
/// KF = [H+][F-]/[HF]. Guide: -6.09 at S = 35, 25 degC.
pub fn ln_kf(t: f64, s: f64) -> f64 {
    874.0 / t - 9.68 + 0.111 * sqrt(s)
}

/// ln(KW/k0^2), Millero 1995 as the Guide's eq. 62 (total scale, 0.015
/// already subtracted from the constant term): KW = [H+][OH-]. Guide: -30.434
/// at S = 35, 25 degC.
pub fn ln_kw(t: f64, s: f64) -> f64 {
    -13847.26 / t + 148.9652 - 23.6521 * log(t)
        + (118.67 / t - 5.977 + 1.0495 * log(t)) * sqrt(s)
        - 0.01615 * s
}

/// The seven constants at one T and S, in the units above.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Constants {
    /// mol/kg-solution/atm (against fugacity).
    pub k0: f64,
    pub k1: f64,
    pub k2: f64,
    pub kb: f64,
    /// Free hydrogen ion scale.
    pub ks: f64,
    pub kf: f64,
    pub kw: f64,
}

/// All seven constants at temperature `t` (K) and practical salinity `s`.
pub fn constants(t: f64, s: f64) -> Constants {
    Constants {
        k0: exp(ln_k0(t, s)),
        k1: exp10(log10_k1(t, s)),
        k2: exp10(log10_k2(t, s)),
        kb: exp(ln_kb(t, s)),
        ks: exp(ln_ks(t, s)),
        kf: exp(ln_kf(t, s)),
        kw: exp(ln_kw(t, s)),
    }
}

// ---------------------------------------------------------------------------
// Solubility of calcite and aragonite (Mucci 1983)
// ---------------------------------------------------------------------------

/// log10 of the thermodynamic solubility product of calcite in pure water at
/// 1 atm, Mucci 1983 eq. 10 (Plummer & Busenberg 1982 form): pK = 8.4798 at
/// 25 degC (Mucci's Table 5 prints 8.48 +/- 0.02).
pub fn log10_ksp_calcite_pure(t: f64) -> f64 {
    -171.9065 - 0.077993 * t + 2839.319 / t + 71.595 * log10(t)
}

/// Aragonite, Mucci 1983 eq. 17 (eq. 16 offset from calcite, with the
/// aragonite/calcite ratio taken as 1.5): pK = 8.3038 at 25 degC.
pub fn log10_ksp_aragonite_pure(t: f64) -> f64 {
    -171.945 - 0.077993 * t + 2903.293 / t + 71.595 * log10(t)
}

/// Table 7 coefficients (b0, b1, b2, c0, d0) of
/// log K* - log K0 = (b0 + b1 T + b2/T) S^0.5 + c0 S + d0 S^1.5 (S in per mil,
/// T in K). The tabulated b1 x 10^3 and d0 x 10^3 are entered divided out.
const MUCCI_CALCITE: [f64; 5] = [-0.77712, 0.0028426, 178.34, -0.07711, 0.0041249];
// judgment: the aragonite c0 digits "-0.1[smudge][smudge]18" are blotted in
// the AJS scan; -0.10018 fits the visible digits, reproduces Mucci's own
// Table 4 measurements (carbonate-constants.md B3) and matches the seacarb
// listing of the same fit. The two middle digits were not read from the page.
const MUCCI_ARAGONITE: [f64; 5] = [-0.068393, 0.0017276, 88.135, -0.10018, 0.0059415];

fn log10_ksp_star(pure: f64, c: &[f64; 5], t: f64, s: f64) -> f64 {
    let r = sqrt(s);
    pure + (c[0] + c[1] * t + c[2] / t) * r + c[3] * s + c[4] * s * r
}

/// Stoichiometric solubility product of calcite, [Ca2+][CO3 2-] in
/// (mol/kg)^2, Mucci 1983 eq. 10 + Table 7 + eq. 18B. 1 atm only (Mucci gives
/// no pressure term). Mucci's range is S 5-44, 5-40 degC. judgment: his
/// per-mil salinity is used as the practical salinity, and his "mol kg-SW"
/// as mol/kg-solution (his constants are in total molalities per kg of
/// seawater).
pub fn ksp_calcite(t: f64, s: f64) -> f64 {
    exp10(log10_ksp_star(log10_ksp_calcite_pure(t), &MUCCI_CALCITE, t, s))
}

/// Stoichiometric solubility product of aragonite, same form and units as
/// `ksp_calcite` (eq. 17 + Table 7).
pub fn ksp_aragonite(t: f64, s: f64) -> f64 {
    exp10(log10_ksp_star(log10_ksp_aragonite_pure(t), &MUCCI_ARAGONITE, t, s))
}

/// Saturation state Omega = [Ca2+][CO3 2-] / K*sp from the total calcium
/// `ca` and carbonate ion `co3` (mol/kg) and a solubility product.
pub fn omega(ca: f64, co3: f64, ksp: f64) -> f64 {
    ca * co3 / ksp
}

// ---------------------------------------------------------------------------
// Fugacity and partial pressure of CO2
// ---------------------------------------------------------------------------

/// Gas constant, cm^3 atm / (mol K): R = 8.314462618 J/(mol K) (exact in the
/// 2019 SI) over 101325 Pa/atm, times 1e6 cm^3/m^3.
pub const R_CM3_ATM: f64 = 8.314_462_618e6 / 101_325.0;

/// First virial coefficient of pure CO2, cm^3/mol, Weiss 1974 as the Guide's
/// eq. 25 (265 < T/K < 320). Guide: -123.2 at 298.15 K.
pub fn virial_b(t: f64) -> f64 {
    -1636.75 + 12.0408 * t - 3.27957e-2 * t * t + 3.16528e-5 * t * t * t
}

/// Cross virial coefficient CO2-air, cm^3/mol, Weiss 1974 as the Guide's
/// eq. 27 (273 < T/K < 313). Guide: 22.5 at 298.15 K.
pub fn virial_delta(t: f64) -> f64 {
    57.7 - 0.118 * t
}

/// f(CO2) / p(CO2), the fugacity coefficient of CO2 in air at total pressure
/// `p_atm`: exp[p (B + 2 delta) / (R T)].
// Source: Guide SOP 24 (Version 3.0, 2007-10-12) eq. 15, read 11-24 from
// ncei.noaa.gov .../Handbook_2007/sop24.pdf (source notes: raw-D2):
// f_B = x_B p exp[(B_BB + 2 x_C^2 delta_B-C) p / RT], delta per eq. 16.
// judgment: x_C (air's mole fraction) taken as 1; it is 1 - x(CO2), so the
// error in the exponent is ~2 x(CO2) relative, ~1e-3 of a ~0.3% correction.
pub fn fugacity_coefficient(t: f64, p_atm: f64) -> f64 {
    exp(p_atm * (virial_b(t) + 2.0 * virial_delta(t)) / (R_CM3_ATM * t))
}

// ---------------------------------------------------------------------------
// Carbonate system
// ---------------------------------------------------------------------------

/// Everything the speciation finds. Concentrations mol/kg-solution; `h` is
/// the TOTAL-scale hydrogen ion, `ph` = -log10 h.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Carbonate {
    pub h: f64,
    pub ph: f64,
    /// Free-scale hydrogen ion, [H+]F.
    pub h_free: f64,
    pub co2: f64,
    pub hco3: f64,
    pub co3: f64,
    pub boh4: f64,
    pub boh3: f64,
    pub oh: f64,
    pub hso4: f64,
    pub so4: f64,
    pub hf: f64,
    /// Fugacity of CO2, atm: [CO2*] / K0 (the Guide's K0 is against
    /// fugacity, not partial pressure).
    pub fco2: f64,
    /// Partial pressure of CO2, atm, at 1 atm total pressure:
    /// fco2 / fugacity_coefficient(t, 1).
    pub pco2: f64,
    pub omega_calcite: f64,
    pub omega_aragonite: f64,
}

/// Total alkalinity of a solution, mol/kg, from the Guide's definition
/// restricted to the terms modelled here:
/// TA = [HCO3-] + 2[CO3 2-] + [B(OH)4-] + [OH-] - [H+]F - [HSO4-] - [HF].
pub fn alkalinity_of(c: &Carbonate) -> f64 {
    c.hco3 + 2.0 * c.co3 + c.boh4 + c.oh - c.h_free - c.hso4 - c.hf
}

/// Dissolved inorganic carbon of a solution, mol/kg: [CO2*] + [HCO3-] + [CO3 2-].
pub fn dic_of(c: &Carbonate) -> f64 {
    c.co2 + c.hco3 + c.co3
}

/// Total alkalinity as a function of the total-scale hydrogen ion `h`, given
/// DIC and the totals. [H+]T = [H+]F + [HSO4-] by definition of the total
/// scale, so -[H+]F - [HSO4-] is -h.
fn alkalinity_at(h: f64, dic: f64, bt: f64, ft: f64, k: &Constants) -> f64 {
    let k1k2 = k.k1 * k.k2;
    let carb = dic * (k.k1 * h + 2.0 * k1k2) / (h * h + k.k1 * h + k1k2);
    let borate = bt * k.kb / (k.kb + h);
    let water = k.kw / h;
    let hf = ft * h / (k.kf + h);
    carb + borate + water - h - hf
}

/// Bisection steps: the bracket spans 32 in ln h; halved 100 times it is far
/// below the spacing of doubles.
const BISECT_STEPS: usize = 100;

/// Speciate seawater of practical salinity `s` at `t` kelvin from its
/// dissolved inorganic carbon `dic` and total alkalinity `ta` (mol/kg-
/// solution), the Guide's constants and the Reference Composition's total
/// boron, sulfate, fluoride and calcium scaled to `s`. Returns `None` when
/// no pH between 0 and 14 on the total scale gives that alkalinity (or the
/// inputs are not finite, DIC negative, T not positive).
///
/// Solver: the alkalinity is strictly decreasing in [H+], so the root of
/// TA(h) - ta is bracketed on h in [1e-14, 1] and found by bisection on the
/// geometric midpoint, a fixed 100 steps, no transcendentals in the loop.
pub fn speciate(dic: f64, ta: f64, t: f64, s: f64) -> Option<Carbonate> {
    if !(dic.is_finite() && ta.is_finite() && t > 0.0 && s >= 0.0 && dic >= 0.0) {
        return None;
    }
    let k = constants(t, s);
    let comp = composition(s);
    let bt = comp[Sol::BOH3 as usize] + comp[Sol::BOH4 as usize];
    let st = comp[Sol::SO4 as usize];
    let ft = comp[Sol::F as usize];
    let ca = comp[Sol::Ca as usize];

    let (mut lo, mut hi) = (1e-14_f64, 1.0_f64);
    if alkalinity_at(lo, dic, bt, ft, &k) < ta || alkalinity_at(hi, dic, bt, ft, &k) > ta {
        return None;
    }
    for _ in 0..BISECT_STEPS {
        let mid = sqrt(lo * hi);
        if alkalinity_at(mid, dic, bt, ft, &k) > ta {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let h = sqrt(lo * hi);

    let d = h * h + k.k1 * h + k.k1 * k.k2;
    let co2 = dic * h * h / d;
    let hco3 = dic * k.k1 * h / d;
    let co3 = dic * k.k1 * k.k2 / d;
    let boh4 = bt * k.kb / (k.kb + h);
    let boh3 = bt - boh4;
    let oh = k.kw / h;
    let hf = ft * h / (k.kf + h);

    // Free scale: h = hf_ + ST hf_/(KS + hf_), the quadratic
    // hf_^2 + (KS + ST - h) hf_ - h KS = 0, positive root.
    // Written as 2c / (b + sqrt(b^2 + 4c)), the same root without the
    // cancellation of -b + sqrt(b^2 + tiny).
    let b = k.ks + st - h;
    let h_free = 2.0 * h * k.ks / (b + sqrt(b * b + 4.0 * h * k.ks));
    let hso4 = st * h_free / (k.ks + h_free);

    let fco2 = co2 / k.k0;
    Some(Carbonate {
        h,
        ph: -log10(h),
        h_free,
        co2,
        hco3,
        co3,
        boh4,
        boh3,
        oh,
        hso4,
        so4: st - hso4,
        hf,
        fco2,
        pco2: fco2 / fugacity_coefficient(t, 1.0),
        omega_calcite: omega(ca, co3, ksp_calcite(t, s)),
        omega_aragonite: omega(ca, co3, ksp_aragonite(t, s)),
    })
}

#[cfg(test)]
#[path = "../../../tests/world/chem/sea__tests.rs"]
mod tests;
