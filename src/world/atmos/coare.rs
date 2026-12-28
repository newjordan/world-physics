//! The sea's surface fluxes by the COARE 3.0 bulk algorithm (fifth pass): Fairall, Bradley, Hare, Grachev & Edson 2003 (J. Climate 16, 571-591)
//! as the NOAA PSL code `cor30a.m` writes it (`source notes: atmos5-surface.md` S1-S2): Monin-Obukhov similarity with COARE's own profile
//! functions (Kansas forms blended with the free-convection limit), the velocity roughness Charnock's plus the smooth-flow limit, the scalar roughness
//! the fit to the roughness Reynolds number (their eq. 28), the convective gustiness (eq. 8) and the cool skin (Fairall et al. 1996: Saunders' sublayer,
//! the code's eqs. 7, 11-13 and 16). The world's own gravity, air density, heat capacity and latent heat are passed in; everything else is the code's.
//! (The warm layer, the rain's heat flux and the Webb correction are left out: judgment, the warm layer lives under a day's sun at a metre and the
//! weather's sea is one mixed layer; the code's own driver adds them outside `cor30a`.)

use libm::{atan, exp, log, pow, sqrt};

/// Von Karman's constant and the gustiness parameter of the code (`Beta=1.2`; the paper's text says 1.25: the code made the reference output).
pub const VON: f64 = 0.4;
pub const BETA: f64 = 1.2;
/// The convective boundary layer's depth the gustiness scales with, m (the code's driver: `zi=600; %inversion ht`).
pub const ZI: f64 = 600.0;
/// Sea water for the cool skin: heat capacity J/kg/K, density kg/m3, kinematic viscosity m2/s, thermal conductivity W/m/K (the code's constants).
const CPW: f64 = 4000.0;
const RHOW: f64 = 1022.0;
const VISW: f64 = 1e-6;
const TCW: f64 = 0.6;
/// Salinity's contraction coefficient of the cool skin's buoyancy (the code's `be`).
const BE: f64 = 0.026;

#[derive(Clone, Copy, Debug)]
pub struct CoareIn {
    /// Wind speed relative to the sea's surface at `zu`, m/s.
    pub u: f64,
    /// Bulk water temperature, K; air temperature at `zt`, K.
    pub ts: f64,
    pub t: f64,
    /// The sea's saturation specific humidity at `ts` (salt included) and the air's at `zq`, kg/kg.
    pub qs: f64,
    pub q: f64,
    /// Shortwave absorbed by the sea (net), W/m2, and the net longwave the surface loses, W/m2 (positive up), for the cool skin.
    pub rns: f64,
    pub rnl: f64,
    /// Or, when `rl > 0`, the downwelling longwave (W/m2) and the sea's emissivity, the net longwave then the code's `eps (sigma (ts - dter)^4 - rl)`.
    pub rl: f64,
    pub eps: f64,
    /// Heights of the wind, temperature and humidity, m; the convective boundary layer's depth, m.
    pub zu: f64,
    pub zt: f64,
    pub zq: f64,
    pub zi: f64,
    /// The air's density kg/m3, heat capacity J/kg/K, the latent heat J/kg, the vapour's gas constant J/kg/K, gravity m/s2.
    pub rho_a: f64,
    pub cp_a: f64,
    pub le: f64,
    pub r_v: f64,
    pub g: f64,
    /// The air's kinematic viscosity, m2/s.
    pub visa: f64,
    /// The cool skin on (the code's `jcool`).
    pub cool: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct CoareOut {
    /// Sensible and latent heat out of the sea, W/m2; stress N/m2.
    pub hsb: f64,
    pub hlb: f64,
    pub tau: f64,
    /// Friction velocity (with gustiness), temperature and humidity scales.
    pub usr: f64,
    pub tsr: f64,
    pub qsr: f64,
    /// The cool skin's temperature and humidity depression (K, kg/kg) and its thickness (m).
    pub dter: f64,
    pub dqer: f64,
    pub tkt: f64,
    /// The gustiness velocity and the wind with it, m/s.
    pub ug: f64,
    pub ut: f64,
    /// Transfer coefficients at the heights, relative to `ut`: momentum, heat, moisture; and the 10 m neutral ones.
    pub cd: f64,
    pub ch: f64,
    pub ce: f64,
    pub cdn10: f64,
    pub chn10: f64,
    pub cen10: f64,
    /// Roughness lengths (m) and the Obukhov length (m).
    pub zo: f64,
    pub zot: f64,
    pub zoq: f64,
    pub l: f64,
}

/// COARE's velocity profile function (`psiu_30.m`).
pub fn psiu(zet: f64) -> f64 {
    if zet > 0.0 {
        let c = (0.35 * zet).min(50.0);
        return -(pow(1.0 + zet, 1.0) + 0.667 * (zet - 14.28) / exp(c) + 8.525);
    }
    let x = pow(1.0 - 15.0 * zet, 0.25);
    let psik = 2.0 * log((1.0 + x) / 2.0) + log((1.0 + x * x) / 2.0) - 2.0 * atan(x) + 2.0 * atan(1.0);
    let x = pow(1.0 - 10.15 * zet, 0.3333);
    let psic = 1.5 * log((1.0 + x + x * x) / 3.0) - sqrt(3.0) * atan((1.0 + 2.0 * x) / sqrt(3.0)) + 4.0 * atan(1.0) / sqrt(3.0);
    let f = zet * zet / (1.0 + zet * zet);
    (1.0 - f) * psik + f * psic
}

/// COARE's scalar profile function (`psit_30.m`).
pub fn psit(zet: f64) -> f64 {
    if zet > 0.0 {
        let c = (0.35 * zet).min(50.0);
        return -(pow(1.0 + 2.0 / 3.0 * zet, 1.5) + 0.6667 * (zet - 14.28) / exp(c) + 8.525);
    }
    let x = pow(1.0 - 15.0 * zet, 0.5);
    let psik = 2.0 * log((1.0 + x) / 2.0);
    let x = pow(1.0 - 34.15 * zet, 0.3333);
    let psic = 1.5 * log((1.0 + x + x * x) / 3.0) - sqrt(3.0) * atan((1.0 + 2.0 * x) / sqrt(3.0)) + 4.0 * atan(1.0) / sqrt(3.0);
    let f = zet * zet / (1.0 + zet * zet);
    (1.0 - f) * psik + f * psic
}

/// The kinematic viscosity of Earth's air at 1 atmosphere and `t_c` Celsius, m2/s (the code's `visa`).
pub fn visa_earth(t_c: f64) -> f64 {
    1.326e-5 * (1.0 + 6.542e-3 * t_c + 8.301e-6 * t_c * t_c - 4.84e-9 * t_c * t_c * t_c)
}

/// One call of COARE 3.0 (`cor30a.m`, `jwave = 0`): the fluxes, scales, cool skin and coefficients.
pub fn coare30(x: &CoareIn) -> CoareOut {
    let (von, g) = (VON, x.g);
    let ts_c = x.ts - 273.16;
    let du = x.u.max(0.0);
    // the dry adiabat's step over the temperature's height (the code's 0.0098 zt: g / cp)
    let dt = x.ts - x.t - g / x.cp_a * x.zt;
    let dq = x.qs - x.q;
    let ta = x.t;
    let al = 2.1e-5 * pow((ts_c + 3.2).max(0.0), 0.79);
    let bigc = 16.0 * g * CPW * pow(RHOW * VISW, 3.0) / (TCW * TCW * x.rho_a * x.rho_a);
    let wetc = x.le * x.qs / (x.r_v * x.ts * x.ts);
    let jc = if x.cool { 1.0 } else { 0.0 };
    // first guess
    let mut ug = 0.5;
    let mut dter = 0.3;
    let mut ut = sqrt(du * du + ug * ug);
    let u10 = ut * log(10.0 / 1e-4) / log(x.zu / 1e-4);
    let mut usr = 0.035 * u10;
    let zo10 = 0.011 * usr * usr / g + 0.11 * x.visa / usr;
    let cd10 = (von / log(10.0 / zo10)).powi(2);
    let ch10 = 0.00115;
    let ct10 = ch10 / sqrt(cd10);
    let zot10 = 10.0 / exp(von / ct10);
    let cd = (von / log(x.zu / zo10)).powi(2);
    let ct = von / log(x.zt / zot10);
    let cc = von * ct / cd;
    let ribcu = -x.zu / x.zi / 0.004 / BETA.powi(3);
    let ribu = -g * x.zu / ta * ((dt - dter * jc) + 0.61 * ta * dq) / (ut * ut);
    let mut nits = 3;
    let zetu = if ribu < 0.0 { cc * ribu / (1.0 + ribu / ribcu) } else { cc * ribu * (1.0 + 27.0 / 9.0 * ribu / cc) };
    let l10 = x.zu / zetu;
    if zetu > 50.0 {
        nits = 1;
    }
    usr = ut * von / (log(x.zu / zo10) - psiu(x.zu / l10));
    let mut tsr = -(dt - dter * jc) * von / (log(x.zt / zot10) - psit(x.zt / l10));
    let mut qsr = -(dq - wetc * dter * jc) * von / (log(x.zq / zot10) - psit(x.zq / l10));
    let mut tkt: f64 = 0.001;
    let charn = if ut > 18.0 { 0.018 } else if ut > 10.0 { 0.011 + (ut - 10.0) / 8.0 * 0.007 } else { 0.011 };
    let (mut zo, mut zot, mut zoq, mut l) = (zo10, zot10, zot10, l10);
    let mut dqer = wetc * dter;
    let (mut hsb, mut hlb) = (0.0, 0.0);
    for _ in 0..nits {
        let zet = von * g * x.zu / ta * (tsr * (1.0 + 0.61 * x.q) + 0.61 * ta * qsr) / (usr * usr) / (1.0 + 0.61 * x.q);
        zo = charn * usr * usr / g + 0.11 * x.visa / usr;
        let rr = zo * usr / x.visa;
        zoq = (5.5e-5 / pow(rr, 0.6)).min(1.15e-4);
        zot = zoq;
        l = x.zu / zet;
        usr = ut * von / (log(x.zu / zo) - psiu(x.zu / l));
        tsr = -(dt - dter * jc) * von / (log(x.zt / zot) - psit(x.zt / l));
        qsr = -(dq - wetc * dter * jc) * von / (log(x.zq / zoq) - psit(x.zq / l));
        let bf = -g / ta * usr * (tsr + 0.61 * ta * qsr);
        ug = if bf > 0.0 { BETA * pow(bf * x.zi, 0.333) } else { 0.2 };
        ut = sqrt(du * du + ug * ug);
        let rnl = if x.rl > 0.0 { x.eps * (5.67e-8 * (x.ts - dter * jc).powi(4) - x.rl) } else { x.rnl };
        hsb = -x.rho_a * x.cp_a * usr * tsr;
        hlb = -x.rho_a * x.le * usr * qsr;
        let qout = rnl + hsb + hlb;
        let dels = x.rns * (0.065 + 11.0 * tkt - 6.6e-5 / tkt * (1.0 - exp(-tkt / 8.0e-4)));
        let qcol = qout - dels;
        let alq = al * qcol + BE * hlb * CPW / x.le;
        if alq > 0.0 {
            let xlamx = 6.0 / pow(1.0 + pow(bigc * alq / usr.powi(4), 0.75), 0.333);
            tkt = xlamx * VISW / (sqrt(x.rho_a / RHOW) * usr);
        } else {
            tkt = (6.0 * VISW / (sqrt(x.rho_a / RHOW) * usr)).min(0.01);
        }
        dter = qcol * tkt / TCW;
        dqer = wetc * dter;
    }
    let tau = x.rho_a * usr * usr * du / ut;
    let cd = tau / x.rho_a / ut / du.max(0.1);
    let ch = if (dt - dter * jc).abs() > 1e-9 { -usr * tsr / ut / (dt - dter * jc) } else { (von / (log(x.zt / zot) - psit(x.zt / l))) * usr / ut };
    let ce = if (dq - dqer * jc).abs() > 1e-12 { -usr * qsr / (dq - dqer * jc) / ut } else { (von / (log(x.zq / zoq) - psit(x.zq / l))) * usr / ut };
    CoareOut {
        hsb,
        hlb,
        tau,
        usr,
        tsr,
        qsr,
        dter: dter * jc,
        dqer: dqer * jc,
        tkt,
        ug,
        ut,
        cd,
        ch,
        ce,
        cdn10: von * von / log(10.0 / zo) / log(10.0 / zo),
        chn10: von * von / log(10.0 / zo) / log(10.0 / zot),
        cen10: von * von / log(10.0 / zo) / log(10.0 / zoq),
        zo,
        zot,
        zoq,
        l,
    }
}
