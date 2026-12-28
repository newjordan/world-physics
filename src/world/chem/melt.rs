//! Mantle melting: how much of the mantle is molten at a pressure,
//! temperature and water content, and how much melts as it rises.
//!
//! The law is Katz, Spiegelman & Langmuir 2003, "A new parameterization of
//! hydrous mantle melting", G-cubed 4(9) 1073, doi:10.1029/2002GC000433, with
//! the first author's errata (Nov 2023). Read from the Harvard DASH text copy
//! and the errata; parameters cross-checked against the authors' meltParam
//! code. Extract: source notes: katz2003.md. Temperatures in the
//! parameterisation are degrees Celsius (errata: "It is actually in Celcius"),
//! pressures GPa, water as a mass fraction of the bulk.
//!
//! Decompression melting marches the entropy balance behind Katz's Eq. 20
//! (dS = (cP/T) dT - (alpha/rho) dP + dS_fus dF = 0, with T in kelvin) in
//! small pressure steps, solving each step for F with T(F, P) from Eq. 19
//! (the errata: "Given a solution to (20) as F(P), the temperature T(P) should
//! be reconstructed using equation (19)"). Marching the balance itself rather
//! than integrating dF/dP avoids the infinite dT/dF at F = 0 (the F^(1/beta1)
//! term), which would hold an ODE started on the solidus at F = 0.
//!
//! Transcendentals go through `libm` only (host and wasm agree).

/// Katz et al. 2003 Table 2 ("Summary of Parameters and Values", p. 10),
/// with Eq. 7 subscripts as corrected by the errata (R_cpx = r1 + r2 P).
pub mod katz {
    /// Anhydrous solidus, Eq. 4: A1 + A2 P + A3 P^2 (degC, degC/GPa, degC/GPa^2).
    pub const A1: f64 = 1085.7;
    pub const A2: f64 = 132.9;
    pub const A3: f64 = -5.1;
    /// "Lherzolite liquidus", Eq. 5.
    pub const B1: f64 = 1475.0;
    pub const B2: f64 = 80.0;
    pub const B3: f64 = -3.2;
    /// True liquidus, Eq. 10.
    pub const C1: f64 = 1780.0;
    pub const C2: f64 = 45.0;
    pub const C3: f64 = -2.0;
    /// Reaction coefficient of cpx, Eq. 7 (errata): cpx/melt, cpx/melt/GPa.
    pub const R1: f64 = 0.50;
    pub const R2: f64 = 0.08;
    /// Melting-function exponents, Eqs. 2 and 8.
    pub const BETA1: f64 = 1.50;
    pub const BETA2: f64 = 1.50;
    /// Solidus depression by dissolved water, Eq. 16: K X^gamma, X in wt%.
    pub const K: f64 = 43.0;
    pub const GAMMA: f64 = 0.75;
    /// Bulk solid/melt partition coefficient of water (Eq. 18 by sequence).
    pub const D_H2O: f64 = 0.01;
    /// Water saturation of the melt, Eq. 17: chi1 P^lambda + chi2 P (wt%).
    pub const CHI1: f64 = 12.00;
    pub const CHI2: f64 = 1.00;
    pub const LAMBDA: f64 = 0.60;
    /// Thermodynamics for dF/dP at constant entropy (Table 2).
    pub const CP: f64 = 1000.0; // J kg^-1 K^-1
    pub const ALPHA_S: f64 = 40e-6; // K^-1
    pub const ALPHA_F: f64 = 68e-6; // K^-1
    pub const RHO_S: f64 = 3300.0; // kg m^-3
    pub const RHO_F: f64 = 2900.0; // kg m^-3
    pub const DS: f64 = 300.0; // J kg^-1 K^-1, entropy of fusion
}

use katz::*;

/// Zero Celsius in kelvin.
pub const KELVIN: f64 = 273.15;

/// Anhydrous solidus, degC (Eq. 4).
pub fn t_solidus(p: f64) -> f64 {
    A1 + A2 * p + A3 * p * p
}

/// "Lherzolite liquidus", degC (Eq. 5).
pub fn t_lherz(p: f64) -> f64 {
    B1 + B2 * p + B3 * p * p
}

/// True liquidus, degC (Eq. 10).
pub fn t_liquidus(p: f64) -> f64 {
    C1 + C2 * p + C3 * p * p
}

/// Water content that saturates the melt, wt% (Eq. 17). Zero at 1 atm and
/// 13 wt% at 1 GPa, as the paper's principle 7 states.
pub fn x_sat(p: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    CHI1 * libm::pow(p, LAMBDA) + CHI2 * p
}

/// Melt fraction at which cpx is exhausted (Eq. 6 with Eq. 7 per errata).
pub fn f_cpx_out(p: f64, m_cpx: f64) -> f64 {
    (m_cpx / (R1 + R2 * p)).clamp(0.0, 1.0)
}

/// Water dissolved in the melt, wt%, at melt fraction `f` for bulk water
/// `x_bulk` (mass fraction), by batch partitioning (Eq. 18), capped at
/// saturation: "The thermodynamic properties (e.g., liquidus) of the silicate
/// melt are unaffected by water content beyond saturation" (Section 2.2).
pub fn x_melt(p: f64, f: f64, x_bulk: f64) -> f64 {
    let x = 100.0 * x_bulk / (D_H2O + f * (1.0 - D_H2O));
    x.min(x_sat(p))
}

/// Solidus (and liquidus) depression by the melt's water, K (Eq. 16).
pub fn delta_t(p: f64, f: f64, x_bulk: f64) -> f64 {
    if x_bulk <= 0.0 {
        return 0.0;
    }
    K * libm::pow(x_melt(p, f, x_bulk), GAMMA)
}

/// The temperature (degC) at which the mantle at `p` holds melt fraction
/// `f`: Eqs. 2-3 and 8-9 inverted, with the water shift of Eqs. 11-13
/// evaluated at that `f`. Increasing in `f`, so `f_of_t` can bisect it.
pub fn t_of_f(p: f64, f: f64, x_bulk: f64, m_cpx: f64) -> f64 {
    let f = f.clamp(0.0, 1.0);
    let ts = t_solidus(p);
    let tl = t_lherz(p);
    let fc = f_cpx_out(p, m_cpx);
    let dt = delta_t(p, f, x_bulk);
    if f <= fc {
        ts + libm::pow(f, 1.0 / BETA1) * (tl - ts) - dt
    } else {
        // Eq. 9: the temperature at cpx-out on the dry curve.
        let tc = libm::pow(fc, 1.0 / BETA1) * (tl - ts) + ts;
        let u = (f - fc) / (1.0 - fc);
        tc + libm::pow(u, 1.0 / BETA2) * (t_liquidus(p) - tc) - dt
    }
}

/// Equilibrium (batch) melt fraction at `p` GPa, `t` degC, bulk water
/// `x_bulk` (mass fraction) and modal cpx `m_cpx` (mass fraction). Katz:
/// "no closed form analytical solution for F exists; however, a solution can
/// be found numerically using a root-finder" (Section 2.2). Bisection, a
/// fixed 64 halvings (deterministic, below f64 resolution on [0, 1]).
pub fn f_of_t(p: f64, t: f64, x_bulk: f64, m_cpx: f64) -> f64 {
    if t <= t_of_f(p, 0.0, x_bulk, m_cpx) {
        return 0.0;
    }
    if t >= t_of_f(p, 1.0, x_bulk, m_cpx) {
        return 1.0;
    }
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if t_of_f(p, mid, x_bulk, m_cpx) < t {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Temperature (degC) of solid mantle on its adiabat at `p` GPa, for a
/// potential temperature `tp` degC (the adiabat's value at the surface).
/// From dS = 0 with F = 0: cP dlnT = (alpha_s/rho_s) dP, so
/// T = Tp exp(alpha_s P / (rho_s cP)), T in kelvin, P in Pa. Katz's text:
/// "Below the solidus at 1500 K this amounts to about 18 K/GPa."
pub fn t_solid_adiabat(tp: f64, p: f64) -> f64 {
    (tp + KELVIN) * libm::exp(ALPHA_S / RHO_S * p * 1e9 / CP) - KELVIN
}

/// One state on a rising column.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    pub p: f64,
    pub t: f64,
    pub f: f64,
}

/// A column of mantle rising adiabatically from deep to the top.
#[derive(Clone, Debug, PartialEq)]
pub struct Rise {
    /// Where it first crosses the (wet) solidus, GPa; `None` if it never melts.
    pub p_onset: Option<f64>,
    /// The path from the onset (or just the top, if it never melts), one
    /// entry per step.
    pub path: Vec<Step>,
}

impl Rise {
    pub fn top(&self) -> Step {
        *self.path.last().expect("a rise has at least its top")
    }

    /// Pressure-averaged melt fraction over the melting part of the column,
    /// the mean of F dP from the onset to the top. (How much of it reaches
    /// the crust is the extraction model's business, not this one's.)
    pub fn f_mean(&self) -> f64 {
        let mut s = 0.0;
        let mut h = 0.0;
        for w in self.path.windows(2) {
            let dp = w[0].p - w[1].p;
            s += 0.5 * (w[0].f + w[1].f) * dp;
            h += dp;
        }
        if h > 0.0 { s / h } else { 0.0 }
    }
}

/// Batch decompression melting along an isentrope.
///
/// `tp` potential temperature degC, `x_bulk` bulk water (mass fraction),
/// `m_cpx` modal cpx (mass fraction), from `p_deep` up to `p_top` GPa in
/// steps of `dp` GPa. Each step solves
/// cP ln(T1/T0) + dS_fus (F1 - F0) = (alpha/rho)_mix (P1 - P0)
/// for F1 with T1 = t_of_f(P1, F1) (T in kelvin, P in Pa): the entropy
/// balance of Katz Eq. 20 with the errata's mixture term
/// F alpha_f/rho_f + (1 - F) alpha_s/rho_s, taken at the step's start.
/// F never falls on the way up (melt stays with its residue: batch).
pub fn rise(tp: f64, x_bulk: f64, m_cpx: f64, p_deep: f64, p_top: f64, dp: f64) -> Rise {
    assert!(p_deep > p_top && dp > 0.0);
    let above = |p: f64| t_solid_adiabat(tp, p) > t_of_f(p, 0.0, x_bulk, m_cpx);
    let n = libm::ceil((p_deep - p_top) / dp) as usize;
    let mut onset = None;
    if above(p_deep) {
        onset = Some(p_deep);
    } else {
        for i in 1..=n {
            let p = (p_deep - i as f64 * dp).max(p_top);
            if above(p) {
                let (mut lo, mut hi) = (p, p + dp); // melting at lo, not at hi
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if above(mid) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                onset = Some(lo);
                break;
            }
        }
    }
    let Some(p0) = onset else {
        return Rise { p_onset: None, path: vec![Step { p: p_top, t: t_solid_adiabat(tp, p_top), f: 0.0 }] };
    };
    let mut cur = Step { p: p0, t: t_solid_adiabat(tp, p0), f: 0.0 };
    let mut path = vec![cur];
    while cur.p > p_top + 1e-12 {
        let p1 = (cur.p - dp).max(p_top);
        let mix = cur.f * ALPHA_F / RHO_F + (1.0 - cur.f) * ALPHA_S / RHO_S;
        let target = CP * libm::log(cur.t + KELVIN) + DS * cur.f + mix * (p1 - cur.p) * 1e9;
        let g = |f: f64| CP * libm::log(t_of_f(p1, f, x_bulk, m_cpx) + KELVIN) + DS * f - target;
        let step = if g(cur.f) >= 0.0 {
            // Too cool to melt more at this pressure: F holds and T follows
            // the balance at fixed F (a batch does not unmelt on the way up).
            Step { p: p1, t: libm::exp((target - DS * cur.f) / CP) - KELVIN, f: cur.f }
        } else if g(1.0) <= 0.0 {
            Step { p: p1, t: t_of_f(p1, 1.0, x_bulk, m_cpx), f: 1.0 }
        } else {
            let (mut lo, mut hi) = (cur.f, 1.0f64);
            for _ in 0..64 {
                let mid = 0.5 * (lo + hi);
                if g(mid) < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let f1 = 0.5 * (lo + hi);
            Step { p: p1, t: t_of_f(p1, f1, x_bulk, m_cpx), f: f1 }
        };
        cur = step;
        path.push(cur);
    }
    Rise { p_onset: Some(p0), path }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/melt__tests.rs"]
mod tests;
