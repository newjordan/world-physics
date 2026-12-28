//! The world's large-scale circulation from its own rotation, size, pull and sun: Held & Hou's axisymmetric Hadley cell, with Lindzen & Hou's off-equatorial
//! heating, as restated (equations 1 to 9) in `source notes: atmos2-circulation-and-sw.md` A. The source is the arXiv paper of the Hadley cell on planets of
//! large obliquity, which quotes the two classic papers' equations; the classic papers themselves could not be fetched. Nothing here is from memory: the
//! first pass of this module took the cell's width from a formula written from memory, and the equations of the source reproduce it (test).
//!
//! What follows from the world:
//!  * `delta_h`: Delta_H, the meridional fractional change of the radiative-equilibrium temperature, from the sun's own light. In a grey atmosphere the
//!    radiative-equilibrium temperature goes as the fourth root of the light it absorbs, and its sin^2 projection on the planet's annual-mean insolation is
//!    Delta_H (the same projection gives Earth's 0.18, where Held & Hou took 1/6). A world of large tilt has a flatter insolation, so a smaller Delta_H.
//!  * the thermal Rossby number R_t = 2 g H Delta_H / (Omega a)^2 and the width of the cell at the equinox, phi_H = sqrt(5 g H Delta_H / (3 (Omega a)^2));
//!  * the cell about the equator, exactly (`symmetric_edge`: eqs. 5 and 8 without the small-angle step). The cell with its ascent off the equator (Lindzen & Hou:
//!    eqs. 5, 6, 8, 9 for the ascent, its temperature and the two edges) was tried with a Newton solve and did not converge to a physical cell: it is not done;
//!    the zone's latitude comes from the sea's response (below) and its width from the symmetric cell;
//!  * the zone's seasonal course: the radiative-equilibrium temperature maximum follows the sun through the heat capacity of the sea under it (`ocean_response`),
//!    lagging it by atan(C omega / lambda) and reduced by 1 / sqrt(1 + (C omega / lambda)^2) (derived: a surface of heat capacity C damped by lambda).
//!
//! Judgments: the depth H of the troposphere (the world's tropopause); the sea's mixed layer (40 m) and the damping lambda of its warmth (15 W/m2/K, `stats::LAMBDA`).

use super::sun::Sun;
use libm::{asin, atan, cos, sin, sqrt};
use std::f64::consts::PI;

/// The scales of the large-scale circulation of a world.
#[derive(Clone, Copy, Debug)]
pub struct Circulation {
    /// Meridional fractional change of the radiative-equilibrium temperature (Held & Hou's Delta_H).
    pub delta_h: f64,
    /// Thermal Rossby number R_t = 2 g H Delta_H / (Omega a)^2.
    pub r_t: f64,
    /// Half-width of the cell at the equinox, radians: sqrt(5 g H Delta_H / (3 (Omega a)^2)).
    pub half_width: f64,
    /// How far the zone of rain follows the sun: the share of the declination it reaches and the lag behind it, as a share of the year.
    pub zone_amp: f64,
    pub zone_lag: f64,
}

/// Delta_H of a world from its sun's annual-mean light: the sin^2 coefficient of the fourth root of the insolation (normalised to its mean), so that
/// theta_e / theta_0 = 1 + Delta_H / 3 - Delta_H sin^2(phi) in the least-squares sense (Legendre projection on P2).
pub fn delta_h_from_sun(sun: &Sun) -> f64 {
    let n = 360;
    // f(phi) = (Q / <Q>)^(1/4), then renormalised to unit area-mean; c2 = 5 <f P2>; f = 1 + c2 P2, theta_e = 1 - (2/3) Delta_H P2 => Delta_H = -(3/2) c2
    let mut qs = Vec::with_capacity(n);
    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        let phi = ((i as f64 + 0.5) / n as f64 - 0.5) * PI;
        qs.push(sun.annual_mean(phi).max(1e-9));
        w.push(cos(phi));
    }
    let wsum: f64 = w.iter().sum();
    let qmean: f64 = qs.iter().zip(w.iter()).map(|(q, w)| q * w).sum::<f64>() / wsum;
    let f: Vec<f64> = qs.iter().map(|q| libm::pow(q / qmean, 0.25)).collect();
    let fmean: f64 = f.iter().zip(w.iter()).map(|(f, w)| f * w).sum::<f64>() / wsum;
    let mut proj = 0.0;
    for i in 0..n {
        let phi = ((i as f64 + 0.5) / n as f64 - 0.5) * PI;
        let x = sin(phi);
        let p2 = 0.5 * (3.0 * x * x - 1.0);
        proj += (f[i] / fmean) * p2 * w[i];
    }
    let c2 = 5.0 * proj / wsum;
    -1.5 * c2
}

/// How the sea under the zone follows the sun: (amplitude share, lag as a share of the year) for a mixed layer of heat capacity `c` (J/m2/K), damped
/// by `lambda` (W/m2/K), over a year of `year_s` seconds.
pub fn ocean_response(c: f64, lambda: f64, year_s: f64) -> (f64, f64) {
    let x = c * 2.0 * PI / year_s / lambda;
    (1.0 / sqrt(1.0 + x * x), atan(x) / (2.0 * PI))
}

impl Circulation {
    /// The scales for a world of gravity `g`, radius `a` (m), troposphere depth `h` (m), the sun and a sea of mixed-layer capacity `c_sea` damped by `lambda`.
    pub fn of(sun: &Sun, g: f64, a: f64, h: f64, c_sea: f64, lambda: f64) -> Circulation {
        let omega = 2.0 * PI / sun.day_s;
        let delta_h = delta_h_from_sun(sun);
        let oa2 = (omega * a).powi(2);
        let r_t = 2.0 * g * h * delta_h / oa2;
        let half_width = sqrt(5.0 * g * h * delta_h / (3.0 * oa2));
        let (zone_amp, zone_lag) = ocean_response(c_sea, lambda, sun.year_s);
        Circulation { delta_h, r_t, half_width, zone_amp, zone_lag }
    }
}

/// Radiative-equilibrium potential temperature over theta_0 (eq. 4), maximum at latitude `phi0`.
pub fn theta_e(phi: f64, phi0: f64, delta_h: f64) -> f64 {
    1.0 + delta_h / 3.0 * (1.0 - 3.0 * (sin(phi) - sin(phi0)).powi(2))
}

/// The potential temperature over theta_0 of air that rose at `phi1` at temperature `theta1` and conserves its angular momentum poleward (eq. 2),
/// with `k = Omega^2 a^2 / (2 g H) = Delta_H / R_t`.
pub fn theta_m(phi: f64, phi1: f64, theta1: f64, k: f64) -> f64 {
    let d = sin(phi).powi(2) - sin(phi1).powi(2);
    theta1 - k * d * d / cos(phi).powi(2)
}

/// The angular-momentum-conserving zonal wind of air that started at rest at `phi1` (eq. 1), m/s.
pub fn u_m(phi: f64, phi1: f64, omega: f64, a: f64) -> f64 {
    omega * a * (cos(phi1).powi(2) - cos(phi).powi(2)) / cos(phi)
}

/// Integral of (theta_M - theta_e) cos phi between two latitudes (Simpson).
fn area(a: f64, b: f64, phi1: f64, theta1: f64, k: f64, phi0: f64, delta_h: f64) -> f64 {
    let n = 200;
    let h = (b - a) / n as f64;
    let f = |p: f64| (theta_m(p, phi1, theta1, k) - theta_e(p, phi0, delta_h)) * cos(p);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// The symmetric cell (the maximum of theta_e on the equator): the edge phi_H of eqs. 5 and 8 for the exact (not small-angle) equations, and the temperature at the
/// ascent, by bisection of the equal-area condition (continuity at the edge fixes the temperature).
pub fn symmetric_edge(delta_h: f64, r_t: f64) -> (f64, f64) {
    let k = delta_h / r_t;
    let theta1_of = |ph: f64| theta_e(ph, 0.0, delta_h) + k * sin(ph).powi(4) / cos(ph).powi(2);
    let a_of = |ph: f64| area(0.0, ph, 0.0, theta1_of(ph), k, 0.0, delta_h);
    // the equal-area residual is negative for a narrow cell and positive for a wide one: bracket and bisect
    let (mut lo, mut hi) = (1e-4, 1.4);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if a_of(m) < 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    let ph = 0.5 * (lo + hi);
    (ph, theta1_of(ph))
}

/// The latitude of the sun's overhead point at a time (the declination), for the zone's `phi0`: see `Circulation::zone_amp` and `zone_lag`.
pub fn zone_latitude(sun: &Sun, circ: &Circulation, t: f64) -> f64 {
    // the zone follows the lagged, reduced declination (asin(sin(tilt) sin(lambda)) of the lagged year-phase)
    let lagged = t - circ.zone_lag * sun.year_s;
    circ.zone_amp * asin(sin(sun.tilt) * sin(sun.lambda(lagged)))
}
