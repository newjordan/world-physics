//! Cave growth from limestone dissolution chemistry and flow: the calcite
//! dissolution law of a water-filled conduit, wall retreat, a 1-D fracture
//! that widens until its exit breaks through, and the dry cave it leaves,
//! which decorates instead.
//!
//! Sources, all read from the files named (copies in source notes: ; the
//! section numbers are those files'):
//!  * `karst-palmer-dreybrodt.md` (L1): Dreybrodt, Gabrovsek & Romanov 2005,
//!    *Processes of Speleogenesis* (source A there; page numbers are the
//!    printed ones): the two-branch rate law (p. 29-30, Eq. 2.10-2.12), the
//!    rate table with the diffusion cap (p. 31, Table 2.1), the conversion to
//!    wall retreat (p. 35, Fig. 2.4), the single-fracture model and its
//!    "standard fracture" (p. 33-38, Eq. 3.1-3.7, Table 3.1), the breakthrough
//!    estimates (Eq. 3.12, 3.35); Palmer 2002 (source B, p. 46-49), which
//!    restates Palmer's 1991 law S = 11.7 k (1 - C/Cs)^n and the cm/yr figures;
//!    Dreybrodt's equilibrium Ca (p. 24-25, Eq. 2.5, 2.6, a cross-check only).
//!  * `speleothems.md` (L2): Dreybrodt & Romanov 2008 (Acta Carsologica
//!    37:175-184), the precipitation law R = alpha (c - ceq), alpha(T) and the
//!    conversion to cm/yr (Eq. 2-7); Fohlmeister et al. 2020 (GCA 279), the
//!    water film of thickness ~1e-2 cm and its exponential approach to
//!    equilibrium (Eq. 1-3).
//!  * `weather.rs`: the freshwater carbonate equilibria (`speciate`, Davies
//!    activities, calcite Ksp). `phase.rs`: calcite's molar volume. `reaction.rs`:
//!    the calcite reaction `apply` runs for the book. `rate.rs`: PWP's forward
//!    law, as a printed upper bound only.
//!
//! What the model is.
//!  * Equilibrium. `ceq_open` is the Ca of water open to CO2 at one partial
//!    pressure and temperature that is saturated with calcite (Omega = 1 with
//!    Davies activities, found through `weather::speciate`); `ceq_closed` is the
//!    same water that took its CO2 from the soil at `p0` and was then shut off
//!    from it, so each mole of calcite dissolved uses up one mole of dissolved
//!    carbon (Dreybrodt 2005 p. 25; the closed system of Palmer's Fig. 1-2).
//!  * Rate. Per unit area of wall, F = k_far u^n_far for u = 1 - c/ceq above the
//!    switch, F = k_near u^n_near below it. Dreybrodt's numbers are n_far = 1
//!    (linear, k1 = 4e-11 mol cm^-2 s^-1), n_near = 4, switch at c = 0.9 ceq,
//!    k_near = k1 (1 - 0.9)^(1-4) = 4e-8; Palmer's are 11.7 k u^n cm/yr with
//!    (k, n) = (0.015, 1.7) up to C/Cs = 0.7 and (0.24, 4) beyond. The linear
//!    branch gets Dreybrodt's laminar diffusion cap k1 / (1 + k1 a / (3 D ceq)).
//!  * Retreat. cm/yr = F x (molar volume of calcite) x (seconds in a year):
//!    1.164e9 cm/yr per mol cm^-2 s^-1, from `phase.rs` (the book's 1.168e9).
//!  * Conduit. A plane-parallel fracture of length L and width b >> aperture a,
//!    cut into segments along the flow. The water enters at `c_in`; in each
//!    segment the mass balance Q dc = F P dx is integrated in closed form
//!    (u^(1-n) is linear in x on each branch), so a segment is exact however
//!    long it is. Each wall retreats by the segment's mean F, the aperture
//!    grows by 2 gamma F dt, and the dissolved moles are the water's gain
//!    Q (c_out - c_in) dt, so the calcite removed from the walls and the moles
//!    the book is asked to move are one number. Fixed steps, explicit Euler.
//!    Flow is either a given discharge or the laminar flow a fixed head h drives
//!    through the fracture (cubic law with the rectangular-section factor M,
//!    Eq. 3.1-3.4), which is what makes the widening accelerate: a wider exit
//!    passes more water, the aggressive reach of the water grows, the exit
//!    widens faster. Breakthrough is read three ways, as the book defines it
//!    (p. 38): the linear branch reaches the exit, Re = 2000, Q(t)/Q(0) = 1e3.
//!  * Dry cave. A passage whose floor lies above the water table gets no flow
//!    widening (the laws above are for a water-filled conduit; Palmer's abstract
//!    item 6: enlargement "usually decreases as passages become air-filled").
//!    Its drip water lands on the floor, precipitates calcite at the
//!    Dreybrodt & Romanov rate against the cave air's pCO2, and builds a
//!    stalagmite.
//!
//! Transcendentals go through `libm` only (host and wasm agree).
//!
//! Source conflicts and flags, kept visible:
//!  * The book prints gamma = 1.7e9 on p. 35 and 1.17e9 / 1.168e9 elsewhere
//!    (p. 29 Fig. 2.4's 0.047 cm/yr at 4e-11, 2002 chapter p. 116, Romanov
//!    2008 Eq. 5). 1.7e9 is a typo; the molar volume gives 1.164e9.
//!  * The diffusion cap has 3 (Table 2.1) in the book and 6 (Eq. 3.37, the 2019
//!    paper's Eq. 7) in two other places; Table 2.1, the book's "rate
//!    equations used throughout", is used (`Kinetics::dreybrodt`).
//!  * The order of the near-equilibrium law (n 3 to 6 in 2002, 3 to 11 in
//!    2005, 4 used) and Palmer's unit of k (not printed): the representative
//!    values are used.
//!
//! Not modelled, and why: turbulent flow after breakthrough (Eq. 3.5-3.6 need
//! a roughness the sources' extract does not print), so a run stops at
//! breakthrough; the high-undersaturation law of Dreybrodt & Kaufmann 2007
//! (alpha1 = 5e-4 cm/s below 0.3 ceq: it matters only in the first centimetres
//! of an inlet and adds a third branch the book's own model does not carry);
//! the diffusion cap on the near-equilibrium branch (it binds only above about
//! 1 cm aperture, `Kinetics::diffusion_binds_near`); temperature dependence of
//! the rate constants (only the equilibria carry temperature; the sources print
//! k1 at one condition); Ca ion pairs (CaHCO3+, CaCO3(aq)) in ceq; mixing
//! corrosion, sulphuric and hypogene acids; prior calcite precipitation in the
//! drip water before it lands (the drip's Ca is an input); side-wall retreat
//! (the width b is held); and all 2-D and 3-D network behaviour.

use super::layer::Layer;
use super::phase::{molar_volume, Phase};
use super::reaction::{apply, by_name, Charge, ReactionError};
use super::weather::{dh_a, log_gamma_davies, log_k_henry, log_ksp_calcite, rain, speciate, Rain, YEAR_S};
use crate::world::matter::N_EL;
use libm::{exp, expm1, log, log10, pow, sqrt};

// ---------------------------------------------------------------------------
// Units and constants
// ---------------------------------------------------------------------------

/// Molar volume of calcite, cm3/mol (`phase.rs`: ds62 cc, 36.89).
pub const V_CALCITE: f64 = match molar_volume(Phase::Calcite) {
    Some(v) => v,
    None => panic!("calcite has a molar volume"),
};

/// gamma: wall retreat in cm/yr per mol cm^-2 s^-1 of dissolution, calcite's
/// molar volume times the seconds in a Julian year (`weather::YEAR_S`). The
/// book's value is 1.168e9 (karst-palmer-dreybrodt.md 3.4; speleothems.md 1.2
/// Eq. 4, from 100 / 2.7 cm3/mol and 3.15e7 s).
pub const GAMMA: f64 = V_CALCITE * YEAR_S;

/// Water's density for turning mol/kg into mol/cm3, g/cm3. judgment: 1 (the
/// same fresh-water value `weather.rs` uses, RHO_W = 1000 kg/m3).
const RHO_WATER: f64 = 1.0;

/// Standard gravity, cm s^-2. judgment: the exact CGPM value; the sources'
/// tables print no g (the compiler's own arithmetic in
/// karst-palmer-dreybrodt.md 6 used 981).
pub const G_CM_S2: f64 = 980.665;

/// k1, the linear-branch rate constant, mol cm^-2 s^-1: "k1 = 4e-11 mol cm^-2
/// s^-1, n = 4, cs = 0.9 ceq, and kn = 4e-8 mol cm^-2 s^-1 for limestone"
/// (karst-palmer-dreybrodt.md 3.3; book p. 30; Table 3.1 p. 36).
pub const K1: f64 = 4.0e-11;
/// n, the order of the near-equilibrium law (same place).
pub const N_NEAR: f64 = 4.0;
/// cs / ceq, the switch (same place).
pub const SWITCH_C: f64 = 0.9;
/// D, Ca++ diffusion constant, cm2/s (book p. 29 after Eq. 2.11 and Table 2.1
/// p. 31: "~1e-5").
pub const D_CA: f64 = 1.0e-5;

/// Palmer 2002 p. 48 (karst-palmer-dreybrodt.md 2.2): S = 11.7 k (1 - C/Cs)^n
/// cm/yr. The constant 11.7 ...
pub const PALMER_S0: f64 = 11.7;
/// ... and (k, n) below the switch, "approximately 0.015 and 1.7" ...
pub const PALMER_K_LOW: f64 = 0.015;
pub const PALMER_N_LOW: f64 = 1.7;
/// ... and above it, "roughly 0.24 and 4"; the switch is C/Cs "~0.7".
pub const PALMER_K_HIGH: f64 = 0.24;
pub const PALMER_N_HIGH: f64 = 4.0;
pub const PALMER_SWITCH: f64 = 0.7;

/// Reynolds number above which the flow is turbulent: "turbulent for Re >
/// 2000" (karst-palmer-dreybrodt.md 3.5, book p. 33-34).
pub const RE_TURBULENT: f64 = 2000.0;
/// Q(t) / Q(0) taken as breakthrough: "reaches some value; e.g. 10^3" (book p.
/// 38, karst-palmer-dreybrodt.md 3.5).
pub const Q_RATIO_BREAKTHROUGH: f64 = 1.0e3;

/// Dreybrodt & Romanov 2008 Eq. 3: alpha = (0.52 + 0.04 T + 0.004 T^2) x 1e-5
/// cm/s, T in C, "values ... between 0 degC and 30 degC" (speleothems.md 1.1).
const ALPHA_A: [f64; 3] = [0.52, 0.04, 0.004];
/// Typical thickness of the water film on a stalagmite, cm: "in the order of
/// 10^-2 cm" (speleothems.md 2, Fohlmeister et al. 2020 Methods).
pub const FILM_CM: f64 = 1.0e-2;

fn pw(x: f64) -> f64 {
    pow(10.0, x)
}

// ---------------------------------------------------------------------------
// Equilibrium calcium from the carbonate system
// ---------------------------------------------------------------------------

/// Calcite saturation of water at `t_k` open to CO2 at `p_atm`, carrying
/// `ca` mol/kg Ca++ as its one cation: the alkalinity is 2 ca, the ionic
/// strength is found by repeating the pass, Omega = gamma_Ca gamma_CO3 m_Ca
/// m_CO3 / Ksp. Returns Omega and the speciation.
fn omega_open(t_k: f64, p_atm: f64, ca: f64) -> (f64, Rain) {
    let mut i = 3.0 * ca;
    let mut r = speciate(t_k, p_atm, 2.0 * ca, Some(i));
    for _ in 0..2 {
        i = 0.5 * (4.0 * ca + r.hco3 + 4.0 * r.co3 + r.h + r.oh);
        r = speciate(t_k, p_atm, 2.0 * ca, Some(i));
    }
    let g2 = pw(log_gamma_davies(2.0, i, dh_a(t_k)));
    (g2 * g2 * ca * r.co3 / pw(log_ksp_calcite(t_k)), r)
}

/// Equilibrium Ca of calcite-saturated water open to CO2 at `p_atm`, mol/kg.
// judgment: Ca ion pairs (CaHCO3+, CaCO3(aq)) are left out, as in Dreybrodt's
// Eq. 2.5, which carries activity coefficients only. The search is 40 halvings
// of log10 Ca over 8 decades; Omega rises with Ca, so it is a clean bracket.
pub fn ceq_open_molal(t_k: f64, p_atm: f64) -> f64 {
    let (mut lo, mut hi) = (-8.0f64, 0.0f64);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if omega_open(t_k, p_atm, pw(mid)).0 < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    pw(0.5 * (lo + hi))
}

/// `ceq_open_molal` in mol/cm3 (Dreybrodt's unit).
pub fn ceq_open(t_k: f64, p_atm: f64) -> f64 {
    ceq_open_molal(t_k, p_atm) * 1.0e-3 / RHO_WATER
}

/// A closed-system equilibrium: Ca in mol/cm3 and the CO2 partial pressure the
/// water ends at.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Closed {
    pub ceq: f64,
    pub p_end_atm: f64,
}

/// Equilibrium of water that met CO2 at `p0_atm` (soil air), then dissolved
/// calcite with no further gas exchange: the dissolved inorganic carbon is the
/// water's at `p0_atm` plus one mole per mole of Ca, and the water is
/// saturated. Solved for the final CO2 partial pressure `p`, where the open
/// equilibrium Ca(p) satisfies DIC(Ca(p), p) = DIC0 + Ca(p); that residual is
/// positive at `p0` and negative toward zero (a bisection of log p).
// judgment: the bracket is p0 down six decades and the search 40 halvings (the
// end state sits well inside it for any soil pCO2 from 1e-3 atm up; at 1e-3
// the water ends near 1e-6 atm, still inside).
pub fn ceq_closed(t_k: f64, p0_atm: f64) -> Closed {
    let r0 = rain(t_k, p0_atm);
    let dic0 = r0.co2_aq + r0.hco3 + r0.co3;
    let resid = |p: f64| -> (f64, f64) {
        let x = ceq_open_molal(t_k, p);
        let r = omega_open(t_k, p, x).1;
        (r.co2_aq + r.hco3 + r.co3 - dic0 - x, x)
    };
    let (mut lo, mut hi) = (log10(p0_atm) - 6.0, log10(p0_atm));
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if resid(pw(mid)).0 < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let p = pw(0.5 * (lo + hi));
    Closed { ceq: resid(p).1 * 1.0e-3 / RHO_WATER, p_end_atm: p }
}

/// Henry's constant of CO2 at `t_k`, mol kg^-1 atm^-1 (`weather.rs`).
pub fn k_henry(t_k: f64) -> f64 {
    pw(log_k_henry(t_k))
}

/// The water entering a conduit: its calcite saturation Ca and its Ca.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Water {
    /// Equilibrium Ca, mol/cm3.
    pub ceq: f64,
    /// Ca the water carries on entering, mol/cm3 (0 for fresh rain water).
    pub c_in: f64,
}

impl Water {
    /// Water open to CO2 (a source that keeps topping the water up).
    pub fn open(t_k: f64, p_atm: f64, c_in: f64) -> Water {
        Water { ceq: ceq_open(t_k, p_atm), c_in }
    }

    /// Water closed to CO2 after it met `p0_atm` in the soil.
    pub fn closed(t_k: f64, p0_atm: f64, c_in: f64) -> Water {
        Water { ceq: ceq_closed(t_k, p0_atm).ceq, c_in }
    }

    /// u = 1 - c / ceq at the entrance, clamped to 0..=1.
    pub fn u_in(&self) -> f64 {
        if self.ceq > 0.0 {
            (1.0 - self.c_in / self.ceq).clamp(0.0, 1.0)
        } else {
            0.0
        }
    }
}

// ---------------------------------------------------------------------------
// The rate law
// ---------------------------------------------------------------------------

/// The two-branch dissolution law F(u), u = 1 - c/ceq the undersaturation,
/// mol cm^-2 s^-1: `k_far u^n_far` while u >= `u_switch` (far from
/// equilibrium), `k_near u^n_near` below it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Kinetics {
    pub k_far: f64,
    pub n_far: f64,
    pub k_near: f64,
    pub n_near: f64,
    pub u_switch: f64,
    /// Ca diffusion constant for the laminar cap on a linear far branch, if any.
    pub d: Option<f64>,
}

impl Kinetics {
    /// Dreybrodt, Gabrovsek & Romanov 2005 Eq. 2.12 with their representative
    /// numbers (k1, n = 4, cs = 0.9 ceq); k_near = k1 (1 - cs/ceq)^(1-n)
    /// (continuity at the switch, book p. 41) = 4e-8. The linear branch carries
    /// Table 2.1's laminar cap k1 / (1 + k1 a / (3 D ceq)).
    pub fn dreybrodt() -> Kinetics {
        let u_s = 1.0 - SWITCH_C;
        Kinetics { k_far: K1, n_far: 1.0, k_near: K1 * pow(u_s, 1.0 - N_NEAR), n_near: N_NEAR, u_switch: u_s, d: Some(D_CA) }
    }

    /// Palmer's law as Palmer 2002 restates it, turned from cm/yr into a flux
    /// with `GAMMA`.
    pub fn palmer() -> Kinetics {
        Kinetics {
            k_far: PALMER_S0 * PALMER_K_LOW / GAMMA,
            n_far: PALMER_N_LOW,
            k_near: PALMER_S0 * PALMER_K_HIGH / GAMMA,
            n_near: PALMER_N_HIGH,
            u_switch: 1.0 - PALMER_SWITCH,
            d: None,
        }
    }

    /// The far branch's constant at aperture `a_cm`, with the laminar
    /// diffusion cap when the branch is linear and `d` is set.
    fn k_far_at(&self, a_cm: f64, ceq: f64) -> f64 {
        match self.d {
            Some(d) if (self.n_far - 1.0).abs() < 1e-12 && ceq > 0.0 => {
                self.k_far / (1.0 + self.k_far * a_cm / (3.0 * d * ceq))
            }
            _ => self.k_far,
        }
    }

    /// Flux at undersaturation `u` for a wall `a_cm` apart, mol cm^-2 s^-1.
    pub fn flux(&self, u: f64, a_cm: f64, ceq: f64) -> f64 {
        if u <= 0.0 {
            return 0.0;
        }
        let u = u.min(1.0);
        if u >= self.u_switch {
            self.k_far_at(a_cm, ceq) * pow(u, self.n_far)
        } else {
            self.k_near * pow(u, self.n_near)
        }
    }

    /// Wall retreat at `u`, cm/yr.
    pub fn retreat_cm_yr(&self, u: f64, a_cm: f64, ceq: f64) -> f64 {
        GAMMA * self.flux(u, a_cm, ceq)
    }

    /// Whether the diffusion transport F_D = 2 D (ceq - c) / a of Table 2.1
    /// (laminar) would fall below the surface law at undersaturation `u` and
    /// aperture `a_cm`, so the near-equilibrium branch used here overstates
    /// the rate. Always false without a diffusion constant.
    pub fn diffusion_binds_near(&self, u: f64, a_cm: f64, ceq: f64) -> bool {
        match self.d {
            Some(d) if u < self.u_switch => 2.0 * d * ceq * u / a_cm < self.k_near * pow(u, self.n_near),
            _ => false,
        }
    }
}

/// Palmer's wall retreat S (cm/yr) at saturation ratio `sat` = C/Cs, exactly
/// as the 2002 chapter prints it: S = 11.7 k (1 - C/Cs)^n, k and n as above.
pub fn palmer_retreat_cm_yr(sat: f64) -> f64 {
    let u = 1.0 - sat;
    if u <= 0.0 {
        return 0.0;
    }
    if sat < PALMER_SWITCH {
        PALMER_S0 * PALMER_K_LOW * pow(u, PALMER_N_LOW)
    } else {
        PALMER_S0 * PALMER_K_HIGH * pow(u, PALMER_N_HIGH)
    }
}

/// The PWP forward rate of calcite in pure CO2 water at `t_k` and `p_atm`
/// (mol cm^-2 s^-1): the upper bound the paper itself calls it, kept to print
/// beside the natural-limestone law.
pub fn pwp_upper_flux(t_k: f64, p_atm: f64) -> f64 {
    let r = rain(t_k, p_atm);
    super::rate::pwp_forward(t_k, pw(-r.ph), r.co2_aq, 1.0) * 1.0e-4
}

// ---------------------------------------------------------------------------
// The conduit
// ---------------------------------------------------------------------------

/// The water's viscosity and density (cgs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fluid {
    /// g cm^-1 s^-1.
    pub eta: f64,
    /// g cm^-3.
    pub rho: f64,
}

impl Fluid {
    /// Table 3.1 (book p. 36): eta = 1.2e-2 g/cm/s, rho = 1 g/cm3.
    pub const TABLE_3_1: Fluid = Fluid { eta: 1.2e-2, rho: 1.0 };
}

/// What drives the water through the conduit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Drive {
    /// A fixed head, cm: the laminar flow it forces through the fracture as it
    /// is now (the flow grows as the fracture widens).
    Head(f64),
    /// A fixed discharge, cm3/s (no feedback).
    Discharge(f64),
}

/// A fracture as widened: segments along the flow, one aperture each.
#[derive(Clone, Debug, PartialEq)]
pub struct Conduit {
    /// Segment boundaries from the entrance, cm (n + 1 of them, from 0).
    pub x_cm: Vec<f64>,
    /// Aperture of each segment, cm.
    pub a_cm: Vec<f64>,
    /// Width of the fracture, cm, held fixed (wide: b >> a).
    pub b_cm: f64,
    pub fluid: Fluid,
    /// Years run.
    pub years: f64,
    /// Water that has gone through, cm3.
    pub water_cm3: f64,
    /// Calcite dissolved so far, mol.
    pub dissolved_mol: f64,
    carry_mol: f64,
}

/// Profile of one flow through the conduit.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    pub q: f64,
    /// u = 1 - c/ceq leaving each segment.
    pub u_out: Vec<f64>,
    /// Mean wall flux of each segment, mol cm^-2 s^-1.
    pub flux: Vec<f64>,
}

impl Profile {
    /// Wall retreat of each segment, cm/yr.
    pub fn retreat_cm_yr(&self) -> Vec<f64> {
        self.flux.iter().map(|f| GAMMA * f).collect()
    }
}

/// What one step did.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    pub q: f64,
    /// u = 1 - c/ceq at the exit.
    pub u_exit: f64,
    /// Largest aperture growth of any segment in the step, cm.
    pub max_widen_cm: f64,
}

/// Breakthrough read the three ways the book gives (p. 38). Each is the age of
/// the first step whose starting state meets it, so it is early by under one
/// step; `None` when it was not reached.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Breakthrough {
    /// Q at the start, cm3/s.
    pub q0: f64,
    /// The linear branch reaches the exit (exit c <= cs).
    pub linear_exit_yr: Option<f64>,
    /// Q(t)/Q(0) reaches `Q_RATIO_BREAKTHROUGH`.
    pub q_ratio_yr: Option<f64>,
    /// Re reaches `RE_TURBULENT`.
    pub turbulent_yr: Option<f64>,
    pub years_run: f64,
    pub steps: u64,
}

/// u^(1-n) is linear in x on a power-law branch (du/dx = -kappa u^n), so a
/// reach of `x` cm is exact: u1 from u0.
fn advance(u0: f64, kappa: f64, n: f64, x: f64) -> f64 {
    if u0 <= 0.0 || kappa * x <= 0.0 {
        return u0.max(0.0);
    }
    if (n - 1.0).abs() < 1e-12 {
        u0 * exp(-kappa * x)
    } else {
        pow(pow(u0, 1.0 - n) + (n - 1.0) * kappa * x, 1.0 / (1.0 - n))
    }
}

/// The reach (cm) over which a branch takes u from `u0` down to `u1` < `u0`.
fn reach(u0: f64, u1: f64, kappa: f64, n: f64) -> f64 {
    if (n - 1.0).abs() < 1e-12 {
        log(u0 / u1) / kappa
    } else {
        (pow(u1, 1.0 - n) - pow(u0, 1.0 - n)) / ((n - 1.0) * kappa)
    }
}

/// u leaving a stretch of length `dx` and aperture `a` that enters at `u_in`,
/// water `q` cm3/s through wetted perimeter `p` cm. Crosses the switch inside
/// the stretch when it must.
fn march_segment(kin: &Kinetics, w: &Water, u_in: f64, a: f64, p: f64, dx: f64, q: f64) -> f64 {
    if u_in <= 0.0 || q <= 0.0 || w.ceq <= 0.0 {
        return u_in.max(0.0);
    }
    let scale = p / (q * w.ceq);
    let kappa_far = scale * kin.k_far_at(a, w.ceq);
    let kappa_near = scale * kin.k_near;
    if u_in >= kin.u_switch {
        let u_end = advance(u_in, kappa_far, kin.n_far, dx);
        if u_end >= kin.u_switch {
            return u_end;
        }
        let x_s = reach(u_in, kin.u_switch, kappa_far, kin.n_far).clamp(0.0, dx);
        return advance(kin.u_switch, kappa_near, kin.n_near, dx - x_s);
    }
    advance(u_in, kappa_near, kin.n_near, dx)
}

impl Conduit {
    /// A fracture of `length_cm`, uniform aperture `a0_cm`, width `b_cm`, in `n`
    /// segments whose lengths grow geometrically by `ratio` (1.0: equal), the
    /// first the shortest. The entrance needs short ones: the aggressive reach
    /// of the water there is a metre or two.
    pub fn new(length_cm: f64, a0_cm: f64, b_cm: f64, n: usize, ratio: f64) -> Conduit {
        let n = n.max(1);
        let dx0 = if (ratio - 1.0).abs() < 1e-12 {
            length_cm / n as f64
        } else {
            length_cm * (ratio - 1.0) / (pow(ratio, n as f64) - 1.0)
        };
        let mut x = Vec::with_capacity(n + 1);
        x.push(0.0);
        let mut dx = dx0;
        for _ in 0..n {
            let last = *x.last().expect("x starts with 0");
            x.push(last + dx);
            dx *= ratio;
        }
        *x.last_mut().expect("n + 1 boundaries") = length_cm;
        Conduit {
            x_cm: x,
            a_cm: vec![a0_cm; n],
            b_cm,
            fluid: Fluid::TABLE_3_1,
            years: 0.0,
            water_cm3: 0.0,
            dissolved_mol: 0.0,
            carry_mol: 0.0,
        }
    }

    pub fn n(&self) -> usize {
        self.a_cm.len()
    }

    pub fn length_cm(&self) -> f64 {
        *self.x_cm.last().expect("a conduit has boundaries")
    }

    fn dx(&self, j: usize) -> f64 {
        self.x_cm[j + 1] - self.x_cm[j]
    }

    /// Wetted perimeter of the walls that retreat, cm. judgment: 2 b, the
    /// plane-parallel (wide) fracture of Eq. 3.22. The width is held, so the
    /// calcite the walls lose and the moles dissolved are one number.
    pub fn perimeter_cm(&self) -> f64 {
        2.0 * self.b_cm
    }

    /// Flow resistance, head over discharge, s/cm2:
    /// R = 12 eta / (rho g) sum dx / (a^3 b M), M = 1 - 0.6 a / b (rectangular
    /// section, Eq. 3.4).
    // judgment: Eq. 3.2 is printed with an extra L before the integral that
    // cannot stand (the units would not give a discharge); the cubic law with
    // the sum over segments is what reproduces Eq. 3.22 for a uniform
    // fracture, which the tests check.
    pub fn resistance(&self) -> f64 {
        let mut s = 0.0;
        for j in 0..self.n() {
            let a = self.a_cm[j];
            let m = 1.0 - 0.6 * a / self.b_cm;
            s += self.dx(j) / (a * a * a * self.b_cm * m);
        }
        12.0 * self.fluid.eta / (self.fluid.rho * G_CM_S2) * s
    }

    /// The discharge, cm3/s.
    pub fn flow(&self, drive: Drive) -> f64 {
        match drive {
            Drive::Head(h) => h / self.resistance(),
            Drive::Discharge(q) => q,
        }
    }

    /// Reynolds number 4 rho Q / (eta P) of a discharge `q` (hydraulic diameter
    /// 4 A / P).
    // judgment: the book's Re is not printed in the extract; this is the
    // standard pipe definition on the hydraulic diameter, uniform along a
    // fracture of uniform width.
    pub fn reynolds(&self, q: f64) -> f64 {
        4.0 * self.fluid.rho * q / (self.fluid.eta * self.perimeter_cm())
    }

    /// Mass balance Q dc = F P dx down the conduit for discharge `q`.
    pub fn profile(&self, kin: &Kinetics, w: &Water, q: f64) -> Profile {
        let n = self.n();
        let p = self.perimeter_cm();
        let mut u = w.u_in();
        let mut u_out = Vec::with_capacity(n);
        let mut flux = Vec::with_capacity(n);
        for j in 0..n {
            let dx = self.dx(j);
            let u1 = march_segment(kin, w, u, self.a_cm[j], p, dx, q);
            flux.push(q * w.ceq * (u - u1) / (p * dx));
            u_out.push(u1);
            u = u1;
        }
        Profile { q, u_out, flux }
    }

    /// Mean wall retreat over the whole conduit for discharge `q`, cm/yr
    /// (area-weighted).
    pub fn mean_retreat_cm_yr(&self, kin: &Kinetics, w: &Water, q: f64) -> f64 {
        let pr = self.profile(kin, w, q);
        let mut num = 0.0;
        for j in 0..self.n() {
            num += pr.flux[j] * self.dx(j);
        }
        GAMMA * num / self.length_cm()
    }

    /// One fixed step of `dt_years`: the flow, the profile, every segment's
    /// aperture grown by 2 gamma F dt. Explicit Euler. The dissolved moles are
    /// the water's own gain Q (c_out - c_in) dt.
    pub fn step(&mut self, kin: &Kinetics, w: &Water, drive: Drive, dt_years: f64) -> Step {
        let q = self.flow(drive);
        let pr = self.profile(kin, w, q);
        let mut max_widen: f64 = 0.0;
        for j in 0..self.n() {
            let da = 2.0 * GAMMA * pr.flux[j] * dt_years;
            self.a_cm[j] += da;
            max_widen = max_widen.max(da);
        }
        let u_exit = *pr.u_out.last().expect("a conduit has segments");
        let dt_s = dt_years * YEAR_S;
        let mol = q * w.ceq * (w.u_in() - u_exit) * dt_s;
        self.dissolved_mol += mol;
        self.carry_mol += mol;
        self.water_cm3 += q * dt_s;
        self.years += dt_years;
        Step { q, u_exit, max_widen_cm: max_widen }
    }

    /// Run at constant head until the three breakthrough criteria are all met
    /// or `max_years` pass, in fixed steps of `dt_years`. Laminar flow is
    /// assumed throughout (module doc): the run is meaningful up to
    /// breakthrough and a little past it.
    pub fn run_to_breakthrough(&mut self, kin: &Kinetics, w: &Water, head_cm: f64, dt_years: f64, max_years: f64) -> Breakthrough {
        let q0 = self.flow(Drive::Head(head_cm));
        let mut out = Breakthrough { q0, linear_exit_yr: None, q_ratio_yr: None, turbulent_yr: None, years_run: 0.0, steps: 0 };
        let t_start = self.years;
        while self.years - t_start < max_years {
            let q = self.flow(Drive::Head(head_cm));
            let age = self.years - t_start;
            if out.q_ratio_yr.is_none() && q >= Q_RATIO_BREAKTHROUGH * q0 {
                out.q_ratio_yr = Some(age);
            }
            if out.turbulent_yr.is_none() && self.reynolds(q) > RE_TURBULENT {
                out.turbulent_yr = Some(age);
            }
            let st = self.step(kin, w, Drive::Head(head_cm), dt_years);
            out.steps += 1;
            // The exit is in the linear branch when its c is at or below cs.
            if out.linear_exit_yr.is_none() && st.u_exit >= kin.u_switch {
                out.linear_exit_yr = Some(age);
            }
            if out.q_ratio_yr.is_some() && out.turbulent_yr.is_some() && out.linear_exit_yr.is_some() {
                break;
            }
        }
        out.years_run = self.years - t_start;
        out
    }

    /// Whole moles of calcite dissolved since the last call, the sub-mole
    /// remainder carried (the rule `weather.rs` uses). Hand the result to
    /// `move_calcite`.
    pub fn take_moles(&mut self) -> i64 {
        let m = self.carry_mol.floor().max(0.0);
        self.carry_mol -= m;
        m as i64
    }

    /// Volume of the fracture, cm3 (aperture x width x length).
    pub fn volume_cm3(&self) -> f64 {
        (0..self.n()).map(|j| self.a_cm[j] * self.b_cm * self.dx(j)).sum()
    }
}

/// Analytic breakthrough estimates from the book, to print against the model.
pub mod analytic {
    use super::*;

    /// Eq. 3.35: TB = (1/gamma) ((n-1)/(2n+1)) (1/a0)^((2n+1)/(n-1))
    /// (24 eta L^2 (n-1) / (rho g h ceq))^(n/(n-1)) kn^(1/(n-1)), years, for a
    /// uniform fracture of aperture `a0`, length `l`, head `h` (cm). The book
    /// calls it an upper limit. gamma is `GAMMA`.
    pub fn tb_eq_3_35(kin: &Kinetics, fluid: Fluid, ceq: f64, a0: f64, l: f64, h: f64) -> f64 {
        let n = kin.n_near;
        (1.0 / GAMMA)
            * ((n - 1.0) / (2.0 * n + 1.0))
            * pow(1.0 / a0, (2.0 * n + 1.0) / (n - 1.0))
            * pow(24.0 * fluid.eta * l * l * (n - 1.0) / (fluid.rho * G_CM_S2 * h * ceq), n / (n - 1.0))
            * pow(kin.k_near, 1.0 / (n - 1.0))
    }

    /// The factor tau of Eq. 3.12 for square and circular sections, "9e-14 +/-
    /// 1e-14" (about a tenth of it for wide fractures).
    pub const TAU_EQ_3_12: f64 = 9.0e-14;

    /// Eq. 3.12: TB = tau (L/i)^(n/(n-1)) a0^(-(2n+1)/(n-1)) kn^(1/(n-1))
    /// ceq^(-n/(n-1)), years, with tau as given.
    pub fn tb_eq_3_12(kin: &Kinetics, tau: f64, ceq: f64, a0: f64, l: f64, i: f64) -> f64 {
        let n = kin.n_near;
        tau * pow(l / i, n / (n - 1.0)) * pow(a0, -(2.0 * n + 1.0) / (n - 1.0)) * pow(kin.k_near, 1.0 / (n - 1.0)) * pow(ceq, -n / (n - 1.0))
    }

    /// The flow of a uniform fracture, Eq. 3.22 solved for Q: Q = P rho g a^3
    /// h / (24 eta L) with P = 2 b.
    pub fn q_uniform(fluid: Fluid, a: f64, b: f64, l: f64, h: f64) -> f64 {
        2.0 * b * fluid.rho * G_CM_S2 * a * a * a * h / (24.0 * fluid.eta * l)
    }
}

// ---------------------------------------------------------------------------
// The dry cave and its speleothems
// ---------------------------------------------------------------------------

/// alpha(T), cm/s: Dreybrodt & Romanov 2008 Eq. 3, fitted to 0 to 30 C.
// judgment: outside 0 to 30 C the temperature is held at the nearer end (the
// fit is the paper's range of use).
pub fn alpha_precip_cm_s(t_c: f64) -> f64 {
    let t = t_c.clamp(0.0, 30.0);
    (ALPHA_A[0] + ALPHA_A[1] * t + ALPHA_A[2] * t * t) * 1.0e-5
}

/// Apex growth rate of a stalagmite, cm/yr: W = gamma alpha (c - ceq)
/// (Dreybrodt & Romanov 2008 Eq. 5 with gamma from the molar volume). Negative
/// where the water is undersaturated (the same law dissolves).
pub fn apex_growth_cm_yr(c_in: f64, ceq: f64, t_c: f64) -> f64 {
    GAMMA * alpha_precip_cm_s(t_c) * (c_in - ceq)
}

/// Growth rate from a water film of thickness `film_cm` that rests on the top
/// for `interval_s` between drops (Fohlmeister et al. 2020 Eq. 1-3 with the
/// film's own balance): the film's Ca falls toward ceq as c(t) = ceq + (c_in -
/// ceq) exp(-alpha t / film), the calcite laid in one interval is
/// film x (c_in - c(interval)) x V_m, and the rate is that per interval times
/// the intervals in a year. For an interval short against film / alpha it is
/// `apex_growth_cm_yr`; for a long one the film's own Ca limits it.
// judgment: tau = film / alpha is this module's reading of Fohlmeister's "time
// constant tau refers to calcite precipitation rate": the film balance
// film dc/dt = -alpha (c - ceq) follows from Dreybrodt & Romanov's Eq. 2 (the
// source files print no formula for tau).
pub fn film_growth_cm_yr(c_in: f64, ceq: f64, t_c: f64, film_cm: f64, interval_s: f64) -> f64 {
    let alpha = alpha_precip_cm_s(t_c);
    if !(interval_s > 0.0) || !(film_cm > 0.0) {
        return apex_growth_cm_yr(c_in, ceq, t_c);
    }
    let x = alpha * interval_s / film_cm;
    // film (c_in - c(dt)) = film (c_in - ceq)(1 - e^-x)
    let per_drop = film_cm * (c_in - ceq) * (-expm1(-x));
    per_drop * V_CALCITE * YEAR_S / interval_s
}

/// Equilibrium radius of a stalagmite, cm: R = sqrt(V_drop / (pi alpha tau))
/// (Dreybrodt & Romanov 2008 Eq. 7; 9 cm for 0.1 cm3, 1.3e-5 cm/s, 30 s).
pub fn equilibrium_radius_cm(v_drop_cm3: f64, alpha_cm_s: f64, interval_s: f64) -> f64 {
    sqrt(v_drop_cm3 / (std::f64::consts::PI * alpha_cm_s * interval_s))
}

/// Ca of drip water that left soil air at `p_soil_atm` at `t_k`, closed or open
/// to its CO2, at the fraction `sat` of saturation (Palmer p. 48-49: 0.75 to
/// 0.95 by the time epikarst water reaches a cave), mol/cm3.
pub fn drip_ca(t_k: f64, p_soil_atm: f64, closed: bool, sat: f64) -> f64 {
    let ceq = if closed { ceq_closed(t_k, p_soil_atm).ceq } else { ceq_open(t_k, p_soil_atm) };
    sat * ceq
}

/// The drip that feeds a stalagmite.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Drip {
    /// Ca of the water as it lands, mol/cm3.
    pub ca: f64,
    /// Volume of one drop, cm3.
    pub v_drop_cm3: f64,
    /// Seconds between drops.
    pub interval_s: f64,
    /// Thickness of the water film on the stalagmite top, cm.
    pub film_cm: f64,
    /// Drip sites along the passage (each builds a stalagmite).
    pub sites: f64,
}

/// The cave's air.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Air {
    pub t_k: f64,
    pub p_co2_atm: f64,
}

/// What a dry passage lays down, per year: the apex growth of one stalagmite, cm/yr (`film_growth_cm_yr`
/// against the cave air's equilibrium Ca), and the calcite every drip site together lays, mol/yr, W pi R^2 / V_m
/// per site (R from `equilibrium_radius_cm`; that is the drop's whole excess Ca, Eq. 6, when the film is thin
/// against the interval). Negative where the drip is undersaturated. `Cave::step` uses it for a dry passage;
/// the realm's caves (`caves.rs`) use it for a passage's dry years in one go (the rates are constant in time).
pub fn dry_rates(drip: &Drip, air: &Air) -> (f64, f64) {
    let t_c = air.t_k - 273.15;
    let ceq_air = ceq_open(air.t_k, air.p_co2_atm);
    let w_cm_yr = film_growth_cm_yr(drip.ca, ceq_air, t_c, drip.film_cm, drip.interval_s);
    let r = equilibrium_radius_cm(drip.v_drop_cm3, alpha_precip_cm_s(t_c), drip.interval_s);
    (w_cm_yr, drip.sites * w_cm_yr * std::f64::consts::PI * r * r / V_CALCITE)
}

/// Where the water table is relative to a passage.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hydro {
    /// Water table at or above the roof: the passage is full and pressurised.
    Flooded,
    /// Water table between floor and roof: free-surface flow, no pressure.
    WaterTable,
    /// Water table at or below the floor: air-filled.
    Dry,
}

/// A conduit placed in the ground, with what a dry passage builds.
#[derive(Clone, Debug, PartialEq)]
pub struct Cave {
    pub conduit: Conduit,
    /// Elevation of the floor, cm (a level passage).
    pub z_floor_cm: f64,
    /// Years the passage has stood dry.
    pub dry_years: f64,
    /// Height of a stalagmite at one drip site, cm.
    pub stalagmite_cm: f64,
    /// Calcite laid down by every site together, mol.
    pub deposited_mol: f64,
    carry_dep: f64,
}

impl Cave {
    pub fn new(conduit: Conduit, z_floor_cm: f64) -> Cave {
        Cave { conduit, z_floor_cm, dry_years: 0.0, stalagmite_cm: 0.0, deposited_mol: 0.0, carry_dep: 0.0 }
    }

    /// The passage's roof, cm: floor plus its widest aperture (a horizontal
    /// fissure's opening is its height). judgment.
    pub fn z_roof_cm(&self) -> f64 {
        self.z_floor_cm + self.conduit.a_cm.iter().cloned().fold(0.0, f64::max)
    }

    pub fn hydro(&self, water_table_cm: f64) -> Hydro {
        if water_table_cm >= self.z_roof_cm() {
            Hydro::Flooded
        } else if water_table_cm <= self.z_floor_cm {
            Hydro::Dry
        } else {
            Hydro::WaterTable
        }
    }

    /// One step. Flooded: the conduit widens (`Conduit::step`). Otherwise it
    /// does not widen (no pressure flow law here); and when dry it decorates:
    /// every drip site's stalagmite grows by `film_growth_cm_yr` against the
    /// air's equilibrium Ca and lays W pi R^2 / V_m moles a year (R from
    /// `equilibrium_radius_cm`; that is the drop's whole excess Ca, Eq. 6,
    /// when the film is thin against the interval).
    #[allow(clippy::too_many_arguments)]
    pub fn step(&mut self, kin: &Kinetics, w: &Water, drive: Drive, drip: &Drip, air: &Air, water_table_cm: f64, dt_years: f64) -> Hydro {
        let h = self.hydro(water_table_cm);
        match h {
            Hydro::Flooded => {
                self.conduit.step(kin, w, drive, dt_years);
            }
            Hydro::WaterTable => {
                self.conduit.years += dt_years;
            }
            Hydro::Dry => {
                self.conduit.years += dt_years;
                let (w_cm_yr, mol_yr) = dry_rates(drip, air);
                self.stalagmite_cm = (self.stalagmite_cm + w_cm_yr * dt_years).max(0.0);
                // An undersaturated drip can only take back what was laid.
                let mol = mol_yr * dt_years;
                let mol = mol.max(-self.deposited_mol);
                self.deposited_mol += mol;
                self.carry_dep += mol;
                self.dry_years += dt_years;
            }
        }
        h
    }

    /// Whole moles of calcite laid down since the last call (negative: the
    /// undersaturated drip dissolved some), the remainder carried. Hand the
    /// result, negated, to `move_calcite` (precipitation runs it backwards).
    pub fn take_deposit_moles(&mut self) -> i64 {
        let m = self.carry_dep.trunc();
        self.carry_dep -= m;
        m as i64
    }
}

// ---------------------------------------------------------------------------
// The book
// ---------------------------------------------------------------------------

/// Move `mol` of calcite between the rock layer and the water vector by the
/// reaction table's `calcite: dissolution by carbonic acid` (calcite + CO2(aq)
/// + H2O = Ca++ + 2 HCO3-): positive dissolves calcite into the water, negative
/// precipitates it. Element totals of layer + water are unchanged exactly;
/// nothing changes if it is refused.
pub fn move_calcite(layer: &mut Layer, water: &mut [i64; N_EL], mol: i64) -> Result<Charge, ReactionError> {
    let r = by_name("calcite: dissolution by carbonic acid").expect("reaction.rs holds the calcite dissolution");
    apply(r, mol, layer, water)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/karst__tests.rs"]
mod tests;
