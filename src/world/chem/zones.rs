//! Climate zones: the temperature of every latitude through the year, from an
//! energy-balance model whose global mean is the thermostat's.
//!
//! The thermostat (`climate.rs`) gives ONE number, the planet's global mean
//! surface temperature. A land that weathers only while that one number is
//! above 273 K switches off all at once (the cliff `denude.rs` had), though on
//! Earth at a global mean of 14 C the land above 0 C is 0.74 of it and a world
//! at 273 K still has a tropical belt and a summer. This module spreads the
//! thermostat's mean over latitude and season so that the land weathers where
//! and when it is above freezing.
//!
//! Sources, all read from `source notes: climate-zones.md` (CZ; its section
//! numbers below), which holds the page-checked values:
//!  * CZ 1, North, Cahalan & Coakley 1981 (Rev. Geophys. Space Phys. 19:
//!    91-121), "NCC81": the diffusive model, Eq. (20)-(22) and (53)
//!    `C dT/dt - D del^2 T + I = Q S a`, the outgoing radiation `I = A + B T`
//!    (Eq. 7, T in C: A 203.3 W/m2, B 2.09 W/m2/K), the diffusion D = 0.649
//!    W/m2/K (p. 96), the land's and the mixed layer's heat capacities (C_L
//!    1.06e7, C_w 3.10e8 J/m2/K, p. 100), the land-sea coupling nu "very
//!    nearly zero" (p. 101: taken as 0) and the belt's temperature
//!    `T = f_L T_L + f_w T_w` (Eq. 56), which the diffusion carries.
//!  * CZ 3, Spiegel, Menou & Scharf 2008 (arXiv 0807.4180) Table 1 and
//!    Dressing et al. 2010 (arXiv 1002.4875) Eq. (3) and Table 1: the albedo
//!    with a smooth freezing transition, `A(T) = 0.525 - 0.245 tanh((T -
//!    268 K) / 5 K)` (about 0.28 warm, 0.77 cold; no step at 273 K, which Held
//!    et al. 1981 show makes the ice cap unstable), the heat capacity of
//!    ice-covered ocean (9.2 C_l between 263 and 273 K, 2.0 C_l below 263 K,
//!    after Williams & Kasting 1997) and the transport's rotation law
//!    `D = D_earth (Omega / Omega_earth)^-2` (their scaling, which they call
//!    idealised).
//!  * CZ 4, Berger 1978 (JAS 35: 2362), Eq. (8)-(10) as implemented in
//!    climlab: the daily-mean insolation at any latitude for any obliquity,
//!    eccentricity and longitude of perihelion, `F = S0/pi (a/r)^2 (H0 sin(phi)
//!    sin(delta) + cos(phi) cos(delta) sin(H0))`, with Kepler's equation for the
//!    orbit. The global mean over the year is `S0/4 / sqrt(1 - e^2)` and the
//!    annual-mean shape at 23.44 deg is North's `1 + S2 P2` with S2 = -0.4767
//!    (CZ 4.2; North's -0.477): both are checked in the tests.
//!  * CZ 5, NCEP/NCAR Reanalysis 1 climatology (computed from NOAA PSL files):
//!    the Earth the tests hold the model to.
//!
//! What the model is. A zonally averaged surface in `bands` latitude bands,
//! each a land part (fraction `f_L`) and an ocean part with its own
//! temperature and heat capacity (an ice-covered ocean has the ice's), driven
//! by the daily-mean insolation of the planet's orbit, losing heat as `A + B
//! T`, with the meridional transport `D del^2` of the belt's mean temperature
//! and a small exchange between land and sea, run step by step through the
//! year (implicit steps; the transport couples the bands and is one
//! tridiagonal system a step) until the year repeats.
//!
//! The pin. The thermostat's temperature is a global mean, so the model's
//! annual global mean must be it. The free number is the outgoing radiation's
//! offset, `A_eff = A + dA`, and the annual-mean state is solved WITH the pin
//! (`Grid::stationary`: Newton on the N band balances and the pin together).
//! That is how a state is held that a model left to find its own temperature
//! would not keep: with the smooth ice albedo the model's own T(A) is
//! S-shaped (a warm branch that ends at the snowball jump, Budyko's and
//! Sellers's catastrophe), and a world at 273 K lies on its unstable middle
//! (the first version of this module, a time-stepped model with `dA` found by
//! secant, fell into the snowball at every `dA` that put Earth's 14 C in
//! reach). Pinned, the ice line is an output. The albedo and the ocean's heat
//! capacity of each band are then fixed by that state, the seasons are
//! the linear response about it, and the year's mean is the stationary
//! state's exactly (the implicit steps telescope), so the pin holds through
//! the seasons. `dA` is the difference between this planet's greenhouse and
//! clouds (and whatever else the thermostat's temperature carries) and the
//! Earth's that NCC81's A fits; the tests print it for the Earth itself,
//! where it is small. The temperatures by latitude and season are the
//! model's own: only their global mean is the thermostat's. Left out: the
//! seasonal snow and sea ice (a band's albedo does not swing with the year).
//!
//! Judgments (each marked `judgment:` where used):
//!  * the cosmos gives the home world's tilt, its year (days) and its day
//!    (hours), not its eccentricity or its longitude of perihelion: Earth's
//!    (e 0.017236, varpi 281.37 deg, climlab's) are taken;
//!  * the transport's rotation law is clamped to the range its source
//!    explored (an 8 h to 72 h day, `D_earth / 9` to `9 D_earth`);
//!  * the heat capacities are NCC81's (mixed layer 75 m) with Dressing's ice;
//!  * the land is the same fraction in every belt unless a profile is given;
//!  * the albedo is one law for land and sea (snow and sea ice both) and is
//!    fixed by the annual-mean state;
//!  * the land-sea exchange `NU_W_M2_K` is fitted to NCEP (the source gives
//!    "very nearly zero").
//!
//! Transcendentals go through `libm` only.

use libm::{acos, asin, atan2, cos, fabs, floor, sin, sqrt, tan, tanh};

use super::climate::S0_W_M2;
use crate::world::cosmos::Home;

const PI: f64 = std::f64::consts::PI;

/// Freezing, K.
pub const T_FREEZE_K: f64 = 273.15;

// ---------------------------------------------------------------------------
// The constants (CZ 1, 3, 4)
// ---------------------------------------------------------------------------

/// NCC81 Eq. (7) and (52): `I = A + B T`, T in degrees C, W/m2 and W/m2/K.
pub const NCC_A_W_M2: f64 = 203.3;
pub const NCC_B_W_M2_K: f64 = 2.09;
/// NCC81 p. 96: the diffusion that gives the observed T2 = -28.0 C with the
/// observed albedo, W/m2/K.
pub const NCC_D_W_M2_K: f64 = 0.649;
/// NCC81 p. 100: the heat capacity of land (0.16 B years) and of the ocean's
/// mixed layer (4.7 B years, 75 m), J/m2/K.
pub const NCC_C_LAND_J_M2_K: f64 = 1.06e7;
pub const NCC_C_OCEAN_J_M2_K: f64 = 3.10e8;
/// Dressing et al. 2010 Table 1: ice-covered ocean, 263 < T < 273 K (9.2 C_l)
/// and T < 263 K (2.0 C_l), C_l = 5.25e9 erg/cm2/K = 5.25e6 J/m2/K.
pub const ICE_C_WARM_J_M2_K: f64 = 4.83e7;
pub const ICE_C_COLD_J_M2_K: f64 = 1.05e7;
/// Spiegel 2008 Table 1 / Dressing 2010 Eq. (3), the albedo A2.
pub const ALBEDO_MID: f64 = 0.525;
pub const ALBEDO_SPAN: f64 = 0.245;
pub const ALBEDO_T0_K: f64 = 268.0;
pub const ALBEDO_WIDTH_K: f64 = 5.0;
/// The Earth's orbit (climlab's constants after Berger 1978).
pub const EARTH_ECCENTRICITY: f64 = 0.017236;
pub const EARTH_PERIHELION_DEG: f64 = 281.37;
pub const EARTH_OBLIQUITY_DEG: f64 = 23.446;
pub const EARTH_YEAR_DAYS: f64 = 365.2422;
pub const EARTH_DAY_HOURS: f64 = 24.0;
/// Dressing et al. 2010 sec. 2: the rotation law's explored range, an 8 h
/// and a 72 h day.
pub const DAY_MIN_H: f64 = 8.0;
pub const DAY_MAX_H: f64 = 72.0;
/// Land's share of the globe in the NCEP mask (CZ 5.1: 28.5 percent by
/// cos-latitude weight).
pub const EARTH_LAND_SHARE: f64 = 0.285;
/// The ice cap's edge: NCC81 Eq. (15), the mean-annual -10 C isotherm
/// (Budyko's rule), C.
pub const ICE_LINE_C: f64 = -10.0;

/// Land-sea coupling per unit of belt, W/m2/K. judgment (a fit): NCC81 give
/// nu only as "very nearly zero" (p. 101) and with nu = 0 the land of the
/// model swings 40 to 60 K a year (NCEP: 15 to 17 K at 45 to 65 N, where the
/// land is half the belt); the sweep the tests print (`nu_sweep`) over 0.5 to
/// 4 gives the land's amplitude closest to NCEP's (CZ 5.1) over the northern
/// belts at 2.
pub const NU_W_M2_K: f64 = 2.0;

/// The tolerance of the pin on the global mean, K.
pub const PIN_TOL_K: f64 = 0.005;

// ---------------------------------------------------------------------------
// The orbit and its insolation
// ---------------------------------------------------------------------------

/// A world's orbit and spin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Orbit {
    pub obliquity_deg: f64,
    pub eccentricity: f64,
    /// The longitude of perihelion from the March equinox, degrees.
    pub perihelion_deg: f64,
    /// The year, in our days.
    pub year_days: f64,
    /// The day, in hours.
    pub day_hours: f64,
}

impl Orbit {
    /// Our own world.
    pub const EARTH: Orbit = Orbit {
        obliquity_deg: EARTH_OBLIQUITY_DEG,
        eccentricity: EARTH_ECCENTRICITY,
        perihelion_deg: EARTH_PERIHELION_DEG,
        year_days: EARTH_YEAR_DAYS,
        day_hours: EARTH_DAY_HOURS,
    };

    /// The realm's world: the cosmos gives its tilt (degrees), year (our days)
    /// and day (hours). judgment: it gives no eccentricity or longitude of
    /// perihelion; Earth's are taken.
    pub fn of_home(h: &Home) -> Orbit {
        Orbit { obliquity_deg: h.tilt as f64, year_days: (h.year as f64).max(1.0), day_hours: (h.day as f64).max(1.0), ..Orbit::EARTH }
    }

    /// The transport's D for this spin (CZ 3, the rotation law), clamped.
    pub fn diffusion_w_m2_k(&self, d_earth: f64) -> f64 {
        let r = self.day_hours.clamp(DAY_MIN_H, DAY_MAX_H) / EARTH_DAY_HOURS;
        d_earth * r * r
    }
}

/// Kepler's equation, E from M, for an eccentricity under 1.
fn kepler_e(m: f64, e: f64) -> f64 {
    let mut x = m + e * sin(m);
    for _ in 0..40 {
        let d = (x - e * sin(x) - m) / (1.0 - e * cos(x));
        x -= d;
        if fabs(d) < 1.0e-14 {
            break;
        }
    }
    x
}

/// The solar longitude (from the March equinox, radians) at `frac` of a year
/// after the northern winter solstice (lambda = 270 deg): the exact orbit,
/// `lambda = nu + varpi` (CZ 4.1).
pub fn longitude_at(frac: f64, o: &Orbit) -> f64 {
    let (e, varpi) = (o.eccentricity, o.perihelion_deg.to_radians());
    let nu0 = 1.5 * PI - varpi;
    let e0 = 2.0 * atan2(sqrt(1.0 - e) * sin(0.5 * nu0), sqrt(1.0 + e) * cos(0.5 * nu0));
    let m = e0 - e * sin(e0) + 2.0 * PI * frac;
    let ea = kepler_e(m, e);
    2.0 * atan2(sqrt(1.0 + e) * sin(0.5 * ea), sqrt(1.0 - e) * cos(0.5 * ea)) + varpi
}

/// Berger 1978 Eq. (8)-(10) as climlab has them: the daily-mean insolation,
/// W/m2, at latitude `lat` (radians) when the sun is at longitude `lambda`
/// (radians from the March equinox), for a flux `s0` at the orbit's semi-major
/// axis.
pub fn daily_insolation(s0: f64, lat: f64, lambda: f64, o: &Orbit) -> f64 {
    let (eps, e, varpi) = (o.obliquity_deg.to_radians(), o.eccentricity, o.perihelion_deg.to_radians());
    let delta = asin(sin(eps) * sin(lambda));
    let h0 = if fabs(delta) - 0.5 * PI + fabs(lat) < 0.0 {
        acos((-tan(lat) * tan(delta)).clamp(-1.0, 1.0))
    } else if lat * delta > 0.0 {
        PI
    } else {
        0.0
    };
    let cosz = h0 * sin(lat) * sin(delta) + cos(lat) * cos(delta) * sin(h0);
    let r = 1.0 + e * cos(lambda - varpi);
    s0 / PI * r * r / ((1.0 - e * e) * (1.0 - e * e)) * cosz
}

/// The smooth albedo of Spiegel 2008 / Dressing 2010 (CZ 3), T in K.
pub fn albedo(t_k: f64) -> f64 {
    ALBEDO_MID - ALBEDO_SPAN * tanh((t_k - ALBEDO_T0_K) / ALBEDO_WIDTH_K)
}

/// The heat capacity of a patch of ocean at `t_k`, J/m2/K: the mixed layer's,
/// and where it is ice covered (the share the albedo's own smooth law gives,
/// `(1 - tanh)/2`) Dressing's two bands for the ice.
fn ocean_c(t_k: f64, p: &Params) -> f64 {
    let ice = 0.5 * (1.0 - tanh((t_k - ALBEDO_T0_K) / ALBEDO_WIDTH_K));
    let c_ice = if t_k < 263.0 { p.c_ice_cold } else { p.c_ice_warm };
    (1.0 - ice) * p.c_ocean + ice * c_ice
}

// ---------------------------------------------------------------------------
// Settings
// ---------------------------------------------------------------------------

/// The land's share of a belt, by latitude (degrees, south negative).
#[derive(Clone, Copy, Debug)]
pub enum Land {
    Uniform(f64),
    Profile(fn(f64) -> f64),
}

impl Land {
    fn at(&self, lat_deg: f64) -> f64 {
        match self {
            Land::Uniform(f) => *f,
            Land::Profile(p) => p(lat_deg),
        }
        .clamp(0.001, 0.999)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub a_w_m2: f64,
    pub b_w_m2_k: f64,
    /// The transport at our day's length, W/m2/K.
    pub d_w_m2_k: f64,
    /// Scale the transport by the day's length (CZ 3).
    pub d_by_day: bool,
    pub c_land: f64,
    pub c_ocean: f64,
    pub c_ice_warm: f64,
    pub c_ice_cold: f64,
    /// Land-sea coupling, W/m2/K of the belt (NCC81: "very nearly zero").
    pub nu_w_m2_k: f64,
    pub land: Land,
    /// Latitude bands (even), and steps in the year (a multiple of 12).
    pub bands: usize,
    pub steps: usize,
}

impl Default for Params {
    fn default() -> Params {
        Params {
            a_w_m2: NCC_A_W_M2,
            b_w_m2_k: NCC_B_W_M2_K,
            d_w_m2_k: NCC_D_W_M2_K,
            d_by_day: true,
            c_land: NCC_C_LAND_J_M2_K,
            c_ocean: NCC_C_OCEAN_J_M2_K,
            c_ice_warm: ICE_C_WARM_J_M2_K,
            c_ice_cold: ICE_C_COLD_J_M2_K,
            nu_w_m2_k: NU_W_M2_K,
            land: Land::Uniform(EARTH_LAND_SHARE),
            bands: 72,
            steps: 96,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ZoneError {
    Setting(&'static str),
    /// The pin did not reach the thermostat's mean (the model has no such
    /// state, or it sits across a jump of its ice).
    Pin { err_k: f64 },
}

impl std::fmt::Display for ZoneError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ZoneError::Setting(s) => write!(f, "bad climate-zone setting: {s}"),
            ZoneError::Pin { err_k } => write!(f, "the zones' global mean missed the thermostat's by {err_k} K"),
        }
    }
}

// ---------------------------------------------------------------------------
// The model
// ---------------------------------------------------------------------------

/// Which surface.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Surface {
    Land,
    Ocean,
    /// The belt's mean, `f_L T_L + f_w T_w`.
    Mean,
}

struct Grid {
    n: usize,
    m: usize,
    dphi: f64,
    /// Band centres, radians; and cos of the centres and of the n + 1 faces.
    phi: Vec<f64>,
    cosc: Vec<f64>,
    cosf: Vec<f64>,
    fl: Vec<f64>,
    /// The daily insolation of every step (m x n), W/m2.
    ins: Vec<f64>,
    /// The albedo and the ocean's heat capacity of every band, fixed by the
    /// annual-mean state (`Grid::stationary`).
    alb: Vec<f64>,
    cw: Vec<f64>,
    dt_s: f64,
    d: f64,
    p: Params,
}

#[derive(Clone)]
struct State {
    l: Vec<f64>,
    w: Vec<f64>,
}

/// One year's record, C, step-major (m x n).
struct Year {
    l: Vec<f64>,
    w: Vec<f64>,
    mean: Vec<f64>,
}

struct Scratch {
    x0l: Vec<f64>,
    x0w: Vec<f64>,
    gl: Vec<f64>,
    gw: Vec<f64>,
    lo: Vec<f64>,
    up: Vec<f64>,
    di: Vec<f64>,
    rhs: Vec<f64>,
    tb: Vec<f64>,
}

impl Scratch {
    fn new(n: usize) -> Scratch {
        let z = || vec![0.0; n];
        Scratch { x0l: z(), x0w: z(), gl: z(), gw: z(), lo: z(), up: z(), di: z(), rhs: z(), tb: z() }
    }
}

impl Grid {
    fn new(orbit: &Orbit, s0: f64, p: &Params) -> Result<Grid, ZoneError> {
        if !(p.bands >= 6 && p.bands % 2 == 0) {
            return Err(ZoneError::Setting("an even number of at least six bands"));
        }
        if !(p.steps >= 12 && p.steps % 12 == 0) {
            return Err(ZoneError::Setting("steps in the year must be a multiple of twelve"));
        }
        if !(s0 > 0.0 && s0.is_finite()) {
            return Err(ZoneError::Setting("the starlight must be positive"));
        }
        if !(orbit.eccentricity >= 0.0 && orbit.eccentricity < 0.9 && orbit.year_days >= 1.0) {
            return Err(ZoneError::Setting("the orbit"));
        }
        let (n, m) = (p.bands, p.steps);
        let dphi = PI / n as f64;
        let phi: Vec<f64> = (0..n).map(|i| -0.5 * PI + (i as f64 + 0.5) * dphi).collect();
        let cosc: Vec<f64> = phi.iter().map(|&x| cos(x)).collect();
        let cosf: Vec<f64> = (0..=n).map(|i| if i == 0 || i == n { 0.0 } else { cos(-0.5 * PI + i as f64 * dphi) }).collect();
        let fl: Vec<f64> = phi.iter().map(|&x| p.land.at(x.to_degrees())).collect();
        let mut ins = vec![0.0; n * m];
        for k in 0..m {
            let lam = longitude_at((k as f64 + 0.5) / m as f64, orbit);
            for i in 0..n {
                ins[k * n + i] = daily_insolation(s0, phi[i], lam, orbit);
            }
        }
        let d = if p.d_by_day { orbit.diffusion_w_m2_k(p.d_w_m2_k) } else { p.d_w_m2_k };
        Ok(Grid { n, m, dphi, phi, cosc, cosf, fl, ins, alb: vec![0.3; n], cw: vec![p.c_ocean; n], dt_s: orbit.year_days * 86400.0 / m as f64, d, p: *p })
    }

    /// One implicit step `k` from `st` (T in C) with the outgoing offset
    /// `a_eff`. The land and the ocean of a belt each balance their own heat
    /// with the transport's term as a number that is not yet known; they are
    /// linear in it, so the belt's mean is one tridiagonal system, and the
    /// transport that comes out gives each its temperature.
    fn step(&self, k: usize, a_eff: f64, st: &mut State, sc: &mut Scratch) {
        let (n, p) = (self.n, &self.p);
        let b = p.b_w_m2_k;
        let coef = self.d / (self.dphi * self.dphi);
        for i in 0..n {
            let f = self.ins[k * n + i];
            let (l, w) = (st.l[i], st.w[i]);
            let cw = self.cw[i];
            let (fl, fw) = (self.fl[i], 1.0 - self.fl[i]);
            let (nl, nw) = (p.nu_w_m2_k / fl, p.nu_w_m2_k / fw);
            let (al, aw) = (p.c_land / self.dt_s + b + nl, cw / self.dt_s + b + nw);
            let rl = p.c_land / self.dt_s * l + f * (1.0 - self.alb[i]) - a_eff;
            let rw = cw / self.dt_s * w + f * (1.0 - self.alb[i]) - a_eff;
            let det = al * aw - nl * nw;
            sc.x0l[i] = (aw * rl + nl * rw) / det;
            sc.x0w[i] = (nw * rl + al * rw) / det;
            sc.gl[i] = (aw + nl) / det;
            sc.gw[i] = (nw + al) / det;
            let g = fl * sc.gl[i] + fw * sc.gw[i];
            let c = g * coef / self.cosc[i];
            let (lo, up) = (c * self.cosf[i], c * self.cosf[i + 1]);
            sc.lo[i] = -lo;
            sc.up[i] = -up;
            sc.di[i] = 1.0 + lo + up;
            sc.rhs[i] = fl * sc.x0l[i] + fw * sc.x0w[i];
        }
        // the tridiagonal system (Thomas)
        for i in 1..n {
            let r = sc.lo[i] / sc.di[i - 1];
            sc.di[i] -= r * sc.up[i - 1];
            sc.rhs[i] -= r * sc.rhs[i - 1];
        }
        sc.tb[n - 1] = sc.rhs[n - 1] / sc.di[n - 1];
        for i in (0..n - 1).rev() {
            sc.tb[i] = (sc.rhs[i] - sc.up[i] * sc.tb[i + 1]) / sc.di[i];
        }
        for i in 0..n {
            let up = if i + 1 < n { self.cosf[i + 1] * (sc.tb[i + 1] - sc.tb[i]) } else { 0.0 };
            let lo = if i > 0 { self.cosf[i] * (sc.tb[i] - sc.tb[i - 1]) } else { 0.0 };
            let lam = coef * (up - lo) / self.cosc[i];
            st.l[i] = sc.x0l[i] + sc.gl[i] * lam;
            st.w[i] = sc.x0w[i] + sc.gw[i] * lam;
        }
    }

    /// One year from `st` (left at the year's last step), every step recorded.
    fn year(&self, a_eff: f64, st: &mut State, sc: &mut Scratch) -> Year {
        let (n, m) = (self.n, self.m);
        let mut y = Year { l: vec![0.0; n * m], w: vec![0.0; n * m], mean: vec![0.0; n * m] };
        for k in 0..m {
            self.step(k, a_eff, st, sc);
            for i in 0..n {
                y.l[k * n + i] = st.l[i];
                y.w[k * n + i] = st.w[i];
                y.mean[k * n + i] = self.fl[i] * st.l[i] + (1.0 - self.fl[i]) * st.w[i];
            }
        }
        y
    }

    /// The annual-mean state whose global mean is `target_c` (C): the bands'
    /// temperatures and the outgoing offset `A_eff` that make the steady
    /// balance `-D del^2 T + A_eff + B T = S (1 - albedo(T))` hold in every
    /// band (S the band's annual-mean insolation) and the area-weighted mean
    /// the target. The unknowns are the N temperatures and `A_eff`, and the
    /// pin is the N + 1st equation, so Newton's method runs on the system
    /// the ice-albedo feedback makes S-shaped (a model that is left to find its own
    /// temperature jumps to the snowball where this state is on its unstable
    /// middle). The Jacobian is a tridiagonal matrix and a border, solved by
    /// two tridiagonal solves. Returns the temperatures (C), `A_eff` and the
    /// iterations made.
    fn stationary(&self, target_c: f64) -> Result<(Vec<f64>, f64, usize), ZoneError> {
        let profile = |mean_c: f64, span: f64| -> Vec<f64> { self.phi.iter().map(|&x| mean_c - span * 0.5 * (3.0 * sin(x) * sin(x) - 1.0)).collect() };
        // From the Earth's span first, then wider ones (a slowly spinning
        // world's transport is weak and its spread wide).
        let mut iters = 0;
        for span in [28.0, 60.0, 100.0] {
            if let Ok((t, a, i)) = self.newton(target_c, profile(target_c, span)) {
                return Ok((t, a, iters + i));
            }
            iters += 80;
        }
        // Else walk down from a warm, ice-free state, each pin the start of
        // the next (the albedo's S shape is followed round its fold, which
        // the pin on the mean passes).
        let mut hot = 320.0 - T_FREEZE_K;
        let mut t = profile(hot, 28.0);
        let mut last_err = ZoneError::Pin { err_k: f64::NAN };
        if let Ok((t0, _, i)) = self.newton(hot, t.clone()) {
            t = t0;
            iters += i;
            while hot > target_c {
                hot = (hot - 4.0).max(target_c);
                match self.newton(hot, t.clone()) {
                    Ok((t1, a1, i)) => {
                        t = t1;
                        iters += i;
                        if hot <= target_c {
                            return Ok((t, a1, iters));
                        }
                    }
                    Err(e) => {
                        last_err = e;
                        break;
                    }
                }
            }
        }
        Err(last_err)
    }

    /// Newton's method of `stationary` from the guess `t`.
    fn newton(&self, target_c: f64, mut t: Vec<f64>) -> Result<(Vec<f64>, f64, usize), ZoneError> {
        let (n, p) = (self.n, &self.p);
        let b = p.b_w_m2_k;
        let coef = self.d / (self.dphi * self.dphi);
        let s: Vec<f64> = (0..n).map(|i| (0..self.m).map(|k| self.ins[k * n + i]).sum::<f64>() / self.m as f64).collect();
        let w: Vec<f64> = (0..n).map(|i| self.weight(i)).collect();
        let mut a = (0..n).map(|i| w[i] * s[i] * (1.0 - albedo(t[i] + T_FREEZE_K))).sum::<f64>() - b * target_c;
        let resid = |t: &[f64], a: f64| -> (Vec<f64>, f64) {
            let f: Vec<f64> = (0..n)
                .map(|i| {
                    let up = if i + 1 < n { self.cosf[i + 1] * (t[i + 1] - t[i]) } else { 0.0 };
                    let lo = if i > 0 { self.cosf[i] * (t[i] - t[i - 1]) } else { 0.0 };
                    a + b * t[i] - s[i] * (1.0 - albedo(t[i] + T_FREEZE_K)) - coef * (up - lo) / self.cosc[i]
                })
                .collect();
            let g = (0..n).map(|i| w[i] * t[i]).sum::<f64>() - target_c;
            (f, g)
        };
        let norm = |f: &[f64], g: f64| f.iter().fold(fabs(g) * 100.0, |m, x| m.max(fabs(*x)));
        let (mut lo, mut di, mut up) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut iters = 0;
        for _ in 0..80 {
            let (f, g) = resid(&t, a);
            let r0 = norm(&f, g);
            if r0 < 1.0e-9 {
                return Ok((t, a, iters));
            }
            iters += 1;
            for i in 0..n {
                let x = (t[i] + T_FREEZE_K - ALBEDO_T0_K) / ALBEDO_WIDTH_K;
                let dalb = -ALBEDO_SPAN * (1.0 - tanh(x) * tanh(x)) / ALBEDO_WIDTH_K;
                lo[i] = -coef * self.cosf[i] / self.cosc[i];
                up[i] = -coef * self.cosf[i + 1] / self.cosc[i];
                di[i] = b + s[i] * dalb + coef * (self.cosf[i] + self.cosf[i + 1]) / self.cosc[i];
            }
            let solve = |rhs: &[f64]| -> Vec<f64> {
                let (mut d, mut r) = (di.clone(), rhs.to_vec());
                for i in 1..n {
                    let q = lo[i] / d[i - 1];
                    d[i] -= q * up[i - 1];
                    r[i] -= q * r[i - 1];
                }
                let mut x = vec![0.0; n];
                x[n - 1] = r[n - 1] / d[n - 1];
                for i in (0..n - 1).rev() {
                    x[i] = (r[i] - up[i] * x[i + 1]) / d[i];
                }
                x
            };
            let mf: Vec<f64> = f.iter().map(|x| -x).collect();
            let u = solve(&mf);
            let v = solve(&vec![-1.0; n]);
            let wu: f64 = (0..n).map(|i| w[i] * u[i]).sum();
            let wv: f64 = (0..n).map(|i| w[i] * v[i]).sum();
            let da = (-g - wu) / wv;
            let dt: Vec<f64> = (0..n).map(|i| u[i] + da * v[i]).collect();
            // a step of at most 15 K, halved until the residual falls
            let big = dt.iter().fold(0.0f64, |m, x| m.max(fabs(*x)));
            let mut lam = if big > 15.0 { 15.0 / big } else { 1.0 };
            let mut moved = false;
            for _ in 0..30 {
                let t2: Vec<f64> = (0..n).map(|i| t[i] + lam * dt[i]).collect();
                let a2 = a + lam * da;
                let (f2, g2) = resid(&t2, a2);
                if norm(&f2, g2) < r0 {
                    t = t2;
                    a = a2;
                    moved = true;
                    break;
                }
                lam *= 0.5;
            }
            if !moved {
                break;
            }
        }
        let (f, g) = resid(&t, a);
        let r = norm(&f, g);
        if r < 1.0e-6 {
            Ok((t, a, iters))
        } else {
            Err(ZoneError::Pin { err_k: r })
        }
    }

    /// The share of the globe's area in band `i`.
    fn weight(&self, i: usize) -> f64 {
        0.5 * (sin(self.phi[i] + 0.5 * self.dphi) - sin(self.phi[i] - 0.5 * self.dphi))
    }

    /// The annual global mean of a year's belt-mean record, C, and the annual
    /// mean of each band.
    fn annual(&self, y: &Year) -> (f64, Vec<f64>) {
        let (n, m) = (self.n, self.m);
        let zonal: Vec<f64> = (0..n).map(|i| (0..m).map(|k| y.mean[k * n + i]).sum::<f64>() / m as f64).collect();
        let g = (0..n).map(|i| self.weight(i) * zonal[i]).sum::<f64>();
        (g, zonal)
    }

    /// Run years until the year repeats (the global mean within 1e-4 K and
    /// every band's within 1e-3 K of the year before), at most `max_years`.
    fn spin(&self, a_eff: f64, st: &mut State, sc: &mut Scratch, max_years: usize) -> (Year, f64, usize) {
        let mut prev: Option<(f64, Vec<f64>)> = None;
        let mut years = 0;
        loop {
            let y = self.year(a_eff, st, sc);
            years += 1;
            let (gm, zonal) = self.annual(&y);
            let done = prev.as_ref().is_some_and(|(pg, pz)| fabs(gm - pg) < 1.0e-4 && zonal.iter().zip(pz).all(|(a, b)| fabs(a - b) < 1.0e-3));
            if done || years >= max_years {
                return (y, gm, years);
            }
            prev = Some((gm, zonal));
        }
    }
}

/// The planet's zones: temperature by latitude band and step of the year.
#[derive(Clone, Debug)]
pub struct Zones {
    pub orbit: Orbit,
    pub params: Params,
    /// The thermostat's global mean it was pinned to, K; the model's own, K;
    /// and the offset of the outgoing radiation that did it, W/m2.
    pub target_k: f64,
    pub model_k: f64,
    pub a_offset_w_m2: f64,
    /// Years the seasons ran to repeat, and Newton iterations of the pin.
    pub years: usize,
    pub evals: usize,
    /// The band centres, degrees, south to north.
    pub lat_deg: Vec<f64>,
    /// Land fraction of each band.
    pub land: Vec<f64>,
    /// Band weights (the shares of the globe's area).
    pub weight: Vec<f64>,
    /// Steps in the year, from the northern winter solstice.
    pub steps: usize,
    /// T in K, step-major (steps x bands).
    pub t_land: Vec<f64>,
    pub t_ocean: Vec<f64>,
    pub t_mean: Vec<f64>,
}

/// One latitude's year of one surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Column {
    pub lat_deg: f64,
    /// Annual mean, K.
    pub annual_k: f64,
    /// The warmest and coldest step of the year, K.
    pub max_k: f64,
    pub min_k: f64,
    /// The share of the year above freezing (273.15 K).
    pub warm_frac: f64,
    /// The mean temperature of the steps above freezing, K (273.15 if none).
    pub warm_mean_k: f64,
    /// The mean temperature of the steps below it, K (273.15 if none).
    pub cold_mean_k: f64,
}

impl Zones {
    /// Solve the zones of `orbit` under a starlight `light` (against ours now)
    /// whose global mean surface temperature is `global_k`.
    pub fn solve(orbit: &Orbit, light: f64, global_k: f64, params: &Params) -> Result<Zones, ZoneError> {
        if !(global_k > 150.0 && global_k < 450.0) {
            return Err(ZoneError::Setting("the global mean temperature"));
        }
        let s0 = S0_W_M2 * light;
        let mut g = Grid::new(orbit, s0, params)?;
        let mut sc = Scratch::new(g.n);
        let target_c = global_k - T_FREEZE_K;
        // THE ANNUAL-MEAN STATE, pinned: where the ice lies and what the
        // outgoing radiation's offset is. The albedo and the ocean's heat
        // capacity of every band are then fixed by it.
        let (t_ann, a_eff, newton) = g.stationary(target_c)?;
        g.alb = t_ann.iter().map(|t| albedo(t + T_FREEZE_K)).collect();
        g.cw = t_ann.iter().map(|t| ocean_c(t + T_FREEZE_K, params)).collect();
        // THE SEASONS about it: the model is linear now, so its year repeats
        // to the annual-mean state's mean.
        let mut st = State { l: t_ann.clone(), w: t_ann };
        let (y, model_c, years) = g.spin(a_eff, &mut st, &mut sc, 200);
        if fabs(model_c - target_c) >= 20.0 * PIN_TOL_K {
            return Err(ZoneError::Pin { err_k: model_c - target_c });
        }
        let (a_used, evals) = (a_eff - params.a_w_m2, newton);
        let to_k = |v: &Vec<f64>| v.iter().map(|x| x + T_FREEZE_K).collect::<Vec<f64>>();
        Ok(Zones {
            orbit: *orbit,
            params: *params,
            target_k: global_k,
            model_k: model_c + T_FREEZE_K,
            a_offset_w_m2: a_used,
            years,
            evals,
            lat_deg: g.phi.iter().map(|p| p.to_degrees()).collect(),
            land: g.fl.clone(),
            weight: (0..g.n).map(|i| g.weight(i)).collect(),
            steps: g.m,
            t_land: to_k(&y.l),
            t_ocean: to_k(&y.w),
            t_mean: to_k(&y.mean),
        })
    }

    pub fn bands(&self) -> usize {
        self.lat_deg.len()
    }

    fn series(&self, s: Surface) -> &[f64] {
        match s {
            Surface::Land => &self.t_land,
            Surface::Ocean => &self.t_ocean,
            Surface::Mean => &self.t_mean,
        }
    }

    /// The band below a latitude and the weight of the one above it (linear
    /// between band centres, the ends held).
    fn at(&self, lat_deg: f64) -> (usize, f64) {
        let n = self.bands();
        let x = (lat_deg - self.lat_deg[0]) / (self.lat_deg[1] - self.lat_deg[0]);
        if x <= 0.0 {
            return (0, 0.0);
        }
        if x >= (n - 1) as f64 {
            return (n - 2, 1.0);
        }
        let i = floor(x) as usize;
        (i, x - i as f64)
    }

    /// The year of `s` at a latitude, K, step by step from the northern
    /// winter solstice.
    pub fn year_k(&self, lat_deg: f64, s: Surface) -> Vec<f64> {
        let (i, w) = self.at(lat_deg);
        let n = self.bands();
        let t = self.series(s);
        (0..self.steps).map(|k| (1.0 - w) * t[k * n + i] + w * t[k * n + i + 1]).collect()
    }

    /// The twelve monthly means (each a twelfth of the year) of `s`, K.
    pub fn monthly_k(&self, lat_deg: f64, s: Surface) -> [f64; 12] {
        let y = self.year_k(lat_deg, s);
        let per = self.steps / 12;
        let mut out = [0.0; 12];
        for (j, o) in out.iter_mut().enumerate() {
            *o = y[j * per..(j + 1) * per].iter().sum::<f64>() / per as f64;
        }
        out
    }

    /// Half the range of the monthly means, K (the seasonal amplitude the
    /// NCEP table gives).
    pub fn amplitude_k(&self, lat_deg: f64, s: Surface) -> f64 {
        let m = self.monthly_k(lat_deg, s);
        0.5 * (m.iter().cloned().fold(f64::MIN, f64::max) - m.iter().cloned().fold(f64::MAX, f64::min))
    }

    /// The annual mean of `s` at a latitude, K.
    pub fn annual_k(&self, lat_deg: f64, s: Surface) -> f64 {
        let y = self.year_k(lat_deg, s);
        y.iter().sum::<f64>() / y.len() as f64
    }

    /// The share of the twelve months whose mean is above freezing.
    pub fn warm_months(&self, lat_deg: f64, s: Surface) -> f64 {
        self.monthly_k(lat_deg, s).iter().filter(|&&t| t > T_FREEZE_K).count() as f64 / 12.0
    }

    /// A latitude's year: what the weathering needs of it.
    pub fn column(&self, lat_deg: f64, s: Surface) -> Column {
        let y = self.year_k(lat_deg, s);
        let n = y.len() as f64;
        let (mut warm, mut warm_sum, mut cold_sum) = (0usize, 0.0, 0.0);
        for &t in &y {
            if t > T_FREEZE_K {
                warm += 1;
                warm_sum += t;
            } else {
                cold_sum += t;
            }
        }
        let cold = y.len() - warm;
        Column {
            lat_deg,
            annual_k: y.iter().sum::<f64>() / n,
            max_k: y.iter().cloned().fold(f64::MIN, f64::max),
            min_k: y.iter().cloned().fold(f64::MAX, f64::min),
            warm_frac: warm as f64 / n,
            warm_mean_k: if warm > 0 { warm_sum / warm as f64 } else { T_FREEZE_K },
            cold_mean_k: if cold > 0 { cold_sum / cold as f64 } else { T_FREEZE_K },
        }
    }

    /// The zonal annual means of the belts, K, south to north.
    pub fn zonal_k(&self, s: Surface) -> Vec<f64> {
        let (n, t) = (self.bands(), self.series(s));
        (0..n).map(|i| (0..self.steps).map(|k| t[k * n + i]).sum::<f64>() / self.steps as f64).collect()
    }

    /// The model's annual global mean of the belts' mean temperature, K.
    pub fn global_k(&self) -> f64 {
        self.zonal_k(Surface::Mean).iter().zip(&self.weight).map(|(t, w)| t * w).sum()
    }

    /// The northern latitude where the annual mean of `s` crosses `t_c` (C)
    /// going poleward, degrees (linear between band centres); `None` if it
    /// never does. NCC81's ice cap edge is `ICE_LINE_C`.
    pub fn isotherm_deg(&self, t_c: f64, s: Surface) -> Option<f64> {
        let z = self.zonal_k(s);
        let lim = t_c + T_FREEZE_K;
        for i in z.len() / 2..z.len() - 1 {
            if z[i] >= lim && z[i + 1] < lim {
                let w = (z[i] - lim) / (z[i] - z[i + 1]);
                return Some(self.lat_deg[i] + w * (self.lat_deg[i + 1] - self.lat_deg[i]));
            }
        }
        None
    }

    /// The share of the land's area whose monthly mean is above freezing,
    /// averaged over the twelve months (the NCEP number's definition, CZ 5.1).
    pub fn land_above_freezing(&self) -> f64 {
        let (n, per) = (self.bands(), self.steps / 12);
        let (mut up, mut all) = (0.0, 0.0);
        for i in 0..n {
            let a = self.land[i] * self.weight[i];
            all += a;
            let warm = (0..12).filter(|&j| (0..per).map(|k| self.t_land[(j * per + k) * n + i]).sum::<f64>() / per as f64 > T_FREEZE_K).count();
            up += a * warm as f64 / 12.0;
        }
        up / all
    }

    /// The northern latitude (degrees) where the annual mean of the belts'
    /// temperature is the global mean: the climate the one-number thermostat
    /// stood for (35.26 deg, where P2 is zero, for a pure two-mode profile).
    /// The crossing nearest 35.26 deg if the profile has several, and
    /// 35.26 deg if it has none.
    pub fn mean_latitude_deg(&self) -> f64 {
        let z = self.zonal_k(Surface::Mean);
        let g = self.global_k();
        let mid = asin(sqrt(1.0 / 3.0)).to_degrees();
        let mut best: Option<f64> = None;
        for i in z.len() / 2..z.len() - 1 {
            if (z[i] - g) * (z[i + 1] - g) <= 0.0 && z[i] != z[i + 1] {
                let w = (g - z[i]) / (z[i + 1] - z[i]);
                let lat = self.lat_deg[i] + w * (self.lat_deg[i + 1] - self.lat_deg[i]);
                if best.is_none_or(|b| fabs(lat - mid) < fabs(b - mid)) {
                    best = Some(lat);
                }
            }
        }
        best.unwrap_or(mid)
    }

    /// The two-mode fit of the annual zonal mean, `T0 + T2 P2(sin lat)`, by
    /// the Legendre projection (NCC81 Eq. 25), K: `(T0, T2)`.
    pub fn legendre_k(&self) -> (f64, f64) {
        let z = self.zonal_k(Surface::Mean);
        let (mut t0, mut t2) = (0.0, 0.0);
        for (i, t) in z.iter().enumerate() {
            let x = sin(self.lat_deg[i].to_radians());
            t0 += self.weight[i] * t;
            t2 += self.weight[i] * t * 0.5 * (3.0 * x * x - 1.0) * 5.0;
        }
        (t0, t2)
    }

    /// An orbit's annual-mean insolation shape `S(x) = 1 + S2 P2(x)` (NCC81
    /// Eq. 3): `S2` by the Legendre projection of the year's mean over the
    /// model's bands.
    pub fn insolation_s2(orbit: &Orbit, p: &Params) -> f64 {
        let g = Grid::new(orbit, S0_W_M2, p).expect("the grid");
        let mean_in: Vec<f64> = (0..g.n).map(|i| (0..g.m).map(|k| g.ins[k * g.n + i]).sum::<f64>() / g.m as f64).collect();
        let tot: f64 = (0..g.n).map(|i| g.weight(i) * mean_in[i]).sum();
        (0..g.n)
            .map(|i| {
                let x = sin(g.phi[i]);
                g.weight(i) * mean_in[i] / tot * 0.5 * (3.0 * x * x - 1.0) * 5.0
            })
            .sum()
    }

    /// An orbit's global annual-mean insolation, W/m2, over the model's bands
    /// and year (the test of Berger's `S0/4/sqrt(1 - e^2)`).
    pub fn insolation_mean_w_m2(orbit: &Orbit, p: &Params, s0: f64) -> f64 {
        let g = Grid::new(orbit, s0, p).expect("the grid");
        (0..g.n).map(|i| g.weight(i) * (0..g.m).map(|k| g.ins[k * g.n + i]).sum::<f64>() / g.m as f64).sum()
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/zones__tests.rs"]
mod tests;
