//! Moist thermodynamics of the world's air: constants, saturation vapour
//! pressure, the saturation adjustment and the reference atmosphere.
//!
//! Sources, all read (quoted in `source notes: atmos-thermo.md`):
//!  * Saturation vapour pressure over ice and liquid water: Murphy & Koop 2005,
//!    QJRMS 131: 1539-1565, eqs. (7) and (10) (the Clausius-Clapeyron equation
//!    integrated with the measured heat capacities), triple point 611.657 Pa at
//!    273.16 K, latent heats of sublimation 51059 and vaporization 45051 J/mol at
//!    the triple point. Cross-checked against IAPWS-IF97 Region 4 and the NIST
//!    saturation table (`water-steam.md` A, B4) by the tests.
//!  * Nitrogen and water: `water-steam.md` C, D (NIST WebBook: M(N2) 28.0134,
//!    M(H2O) 18.0153 g/mol, cp(N2) 1.0439 J/(g K) at 290 K and 0.25 MPa; CODATA
//!    2022 R = 8.314462618 J/(mol K)).
//!
//! The world's air is nitrogen (the cosmos's air is its nitrogen and noble
//! gases, `chem/climate.rs`); its vapour is lighter than it (epsilon 0.643, not
//! Earth's 0.622), so moist air is lighter than dry at the same pressure by a
//! larger share than on Earth.
//!
//! Transcendentals go through `libm` only: every machine steps the same sky.

use libm::{exp, log, tanh};

pub const R_UNIVERSAL: f64 = 8.314_462_618;
pub const M_N2: f64 = 28.0134e-3;
pub const M_H2O: f64 = 18.0153e-3;
/// Gas constants of dry air (nitrogen) and of vapour, J/(kg K).
pub const R_D: f64 = R_UNIVERSAL / M_N2;
pub const R_V: f64 = R_UNIVERSAL / M_H2O;
/// Molar-mass ratio vapour/dry, 0.643.
pub const EPS: f64 = M_H2O / M_N2;
/// Specific heat of the air at constant pressure, J/(kg K): nitrogen at 290 K and
/// 0.25 MPa, the pressure of this world's air near the ground.
pub const CP_D: f64 = 1043.9;
pub const KAPPA: f64 = R_D / CP_D;
pub const T_TRIPLE: f64 = 273.16;
pub const P_TRIPLE: f64 = 611.657;
/// Latent heats at the triple point, J/kg (45051, 51059 J/mol over M(H2O)).
pub const L_V: f64 = 45051.0 / M_H2O;
pub const L_S: f64 = 51059.0 / M_H2O;
pub const L_F: f64 = L_S - L_V;
/// Where water in cloud is all ice: homogeneous freezing, 235 K (judgment: the
/// supercooled-water range Murphy & Koop's liquid fit is written for ends near
/// 235 K; the 123 K floor of their fit is far below any cloud).
pub const T_HOM: f64 = 235.0;
/// Rain falls as snow below this and as rain above it, each 1 K from it
/// (judgment: the rain-snow transition is a degree or two wide at 0 C).
pub const T_SNOW_LO: f64 = T_TRIPLE - 1.0;
pub const T_SNOW_HI: f64 = T_TRIPLE + 1.0;
/// Earth's gravity, for scaling what the source numbers were measured under.
pub const G_EARTH: f64 = 9.80665;
/// Mass of Earth's air over a square metre, kg: 101325 Pa / G_EARTH. The world's
/// `air` is thousandths of this.
pub const EARTH_COLUMN_KG_M2: f64 = 101_325.0 / G_EARTH;

const T0: f64 = 120.0;
const DT: f64 = 0.05;
const NT: usize = 4401;

/// Saturation vapour pressure over liquid water, Pa (Murphy & Koop eq. 10, 123-332 K).
pub fn e_liq_exact(t: f64) -> f64 {
    let lt = log(t);
    let th = tanh(0.0415 * (t - 218.8));
    exp(54.842763 - 6763.22 / t - 4.210 * lt + 0.000367 * t + th * (53.878 - 1331.22 / t - 9.44523 * lt + 0.014025 * t))
}

/// Saturation vapour pressure over ice, Pa (Murphy & Koop eq. 7, above 110 K).
pub fn e_ice_exact(t: f64) -> f64 {
    exp(9.550426 - 5723.265 / t + 3.53068 * log(t) - 0.00728332 * t)
}

/// Tables of both, and of d ln e / dT, so the model never calls exp in its loops.
pub struct Sat {
    /// (eighth pass, experiment: `knob("iss=1")`, off by default) the clear air may hold ice supersaturation below the homogeneous freezing
    /// temperature: the cloud forms over `ss_factor` times the ice saturation (IFS Cy47r1 eqs. 7.31-7.32, `atmos8-sources.md` SS1).
    pub ice_ss: bool,
    el: Vec<f64>,
    ei: Vec<f64>,
    dl: Vec<f64>,
    di: Vec<f64>,
}

impl Sat {
    pub fn new() -> Sat {
        let mut s = Sat { ice_ss: false, el: Vec::with_capacity(NT), ei: Vec::with_capacity(NT), dl: Vec::with_capacity(NT), di: Vec::with_capacity(NT) };
        for n in 0..NT {
            let t = T0 + DT * n as f64;
            s.el.push(e_liq_exact(t));
            s.ei.push(e_ice_exact(t));
            // d ln e / dT by a centred difference of the formulas themselves.
            let h = 0.01;
            s.dl.push((log(e_liq_exact(t + h)) - log(e_liq_exact(t - h))) / (2.0 * h));
            s.di.push((log(e_ice_exact(t + h)) - log(e_ice_exact(t - h))) / (2.0 * h));
        }
        s
    }

    #[inline]
    fn at(tab: &[f64], t: f64) -> f64 {
        let x = ((t - T0) / DT).clamp(0.0, (NT - 1) as f64 - 1e-9);
        let i = x as usize;
        let f = x - i as f64;
        tab[i] * (1.0 - f) + tab[i + 1] * f
    }

    pub fn e_liq(&self, t: f64) -> f64 {
        Sat::at(&self.el, t)
    }

    pub fn e_ice(&self, t: f64) -> f64 {
        Sat::at(&self.ei, t)
    }

    /// Saturation vapour pressure of cloud at `t`: liquid and ice weighted by the
    /// ice share of cloud at that temperature (judgment: bulk mixed-phase
    /// schemes weight the two this way).
    pub fn e_mix(&self, t: f64) -> f64 {
        let w = ice_share(t);
        if w <= 0.0 {
            Sat::at(&self.el, t)
        } else if w >= 1.0 {
            Sat::at(&self.ei, t)
        } else {
            (1.0 - w) * Sat::at(&self.el, t) + w * Sat::at(&self.ei, t)
        }
    }

    /// d ln e_mix / dT.
    pub fn dlne_mix(&self, t: f64) -> f64 {
        let w = ice_share(t);
        (1.0 - w) * Sat::at(&self.dl, t) + w * Sat::at(&self.di, t)
    }

    /// Saturation specific humidity (kg of vapour per kg of moist air) at `t`, `p`.
    #[inline]
    /// (eighth pass) The factor over the saturation at which the clear air makes cloud: 1, or with `ice_ss` below `T_HOM` Kärcher & Lohmann's
    /// homogeneous-nucleation humidity RH_homo = 2.583 - T / 207.8 over ice, at most the liquid's saturation (IFS Cy47r1 eqs. 7.31-7.32).
    pub fn ss_factor(&self, t: f64) -> f64 {
        if self.ice_ss && t < T_HOM {
            (2.583 - t / 207.8).min(self.e_liq(t) / self.e_ice(t)).max(1.0)
        } else {
            1.0
        }
    }

    pub fn q_sat(&self, t: f64, p: f64) -> f64 {
        let e = self.e_mix(t).min(0.5 * p);
        EPS * e / (p - (1.0 - EPS) * e)
    }

    /// Saturation specific humidity over liquid water only (for fog, dew point).
    pub fn q_sat_liq(&self, t: f64, p: f64) -> f64 {
        let e = self.e_liq(t).min(0.5 * p);
        EPS * e / (p - (1.0 - EPS) * e)
    }
}

impl Default for Sat {
    fn default() -> Sat {
        Sat::new()
    }
}

/// Share of cloud water that is ice at `t`: 0 at and above the triple point, 1
/// at `T_HOM` and below, linear between (judgment).
#[inline]
pub fn ice_share(t: f64) -> f64 {
    ((T_TRIPLE - t) / (T_TRIPLE - T_HOM)).clamp(0.0, 1.0)
}

/// Share of falling precipitation that is snow at `t`.
#[inline]
pub fn snow_share(t: f64) -> f64 {
    ((T_SNOW_HI - t) / (T_SNOW_HI - T_SNOW_LO)).clamp(0.0, 1.0)
}

/// Latent heat of the cloud condensate of ice share `w`, J/kg.
#[inline]
pub fn l_cloud(w: f64) -> f64 {
    L_V + w * L_F
}

/// The state of a parcel after saturation adjustment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moist {
    /// Temperature, K.
    pub t: f64,
    /// Vapour, liquid and ice (specific, kg/kg).
    pub qv: f64,
    pub ql: f64,
    pub qi: f64,
}

impl Moist {
    pub fn qc(&self) -> f64 {
        self.ql + self.qi
    }
}

/// Saturation adjustment. From the ice-liquid temperature `til` (T minus the
/// latent heat the condensate holds over cp: conserved by every change of phase
/// and by lifting in the reference atmosphere's pressure) and the total water
/// `qt` (vapour + cloud), find T and the split of the water into vapour and
/// cloud so the air is saturated if it holds any cloud:
///
///   T = til + (L_v ql + L_s qi) / cp,   qc = qt - qs(T) if positive.
///
/// Enthalpy is conserved exactly: cp T - L_v ql - L_s qi = cp til.
///
/// `rh` is the relative humidity at which cloud begins: 1 for a cell that is all one air, below 1 for a cell
/// of a map that holds drier and wetter air than its mean (judgment: the cloud of a coarse cell appears
/// before the cell's mean air is saturated, as in the schemes of Sundqvist 1978 and Smith 1990, not read here).
pub fn adjust(sat: &Sat, til: f64, qt: f64, p: f64, rh: f64) -> Moist {
    let qt = qt.max(0.0);
    let qs0 = rh * sat.q_sat(til, p) * sat.ss_factor(til);
    if qt <= qs0 {
        return Moist { t: til, qv: qt, ql: 0.0, qi: 0.0 };
    }
    // g(T) = T - til - Leff(T) (qt - qs(T)) / cp is increasing in T and negative at
    // T = til: Newton from below converges monotonically.
    let mut t = til;
    for _ in 0..12 {
        let qs = rh * sat.q_sat(t, p) * sat.ss_factor(t);
        let qc = (qt - qs).max(0.0);
        let w = ice_share(t);
        let le = l_cloud(w);
        let g = t - til - le * qc / CP_D;
        // dqs/dT = qs (p / (p - (1-eps) e)) dln e/dT; the factor is within 1% of 1.
        let dqs = qs * sat.dlne_mix(t);
        let dg = 1.0 + if qc > 0.0 { le * dqs / CP_D } else { 0.0 };
        let step = g / dg;
        t -= step;
        if t < til {
            t = til;
        }
        if step.abs() < 1e-10 {
            break;
        }
    }
    let qs = rh * sat.q_sat(t, p) * sat.ss_factor(t);
    let qc = (qt - qs).max(0.0);
    let w = ice_share(t);
    // Put the last drop of closure error into T so enthalpy is exact: the
    // condensate the temperature implies is the condensate the water leaves.
    let t = til + l_cloud(w) * qc / CP_D;
    Moist { t, qv: qt - qc, ql: qc * (1.0 - w), qi: qc * w }
}

/// Virtual (density) temperature: vapour lighter than the air by 1/eps - 1 = 0.555
/// of its share, condensate and precipitation carried as load.
#[inline]
pub fn t_density(m: &Moist, qp: f64) -> f64 {
    m.t * (1.0 + (1.0 / EPS - 1.0) * m.qv - m.ql - m.qi - qp)
}

/// The reference (horizontally uniform, hydrostatic) atmosphere on a set of levels.
#[derive(Clone, Debug)]
pub struct Reference {
    /// Interface heights (nz + 1), thicknesses and mid heights (nz).
    pub zf: Vec<f64>,
    pub dz: Vec<f64>,
    pub zc: Vec<f64>,
    /// Pressure, density, temperature, Exner function and potential temperature at layer mids.
    pub p: Vec<f64>,
    pub rho: Vec<f64>,
    pub t: Vec<f64>,
    pub pi: Vec<f64>,
    pub theta: Vec<f64>,
    /// Density at the interfaces (nz + 1).
    pub rho_f: Vec<f64>,
    pub pi_f: Vec<f64>,
    /// Gravity, surface pressure, the pressure the Exner function is taken against.
    pub g: f64,
    pub p_surface: f64,
    /// The tropopause: the first interface from which the reference is isothermal.
    pub z_tropopause: f64,
}

impl Reference {
    pub fn nz(&self) -> usize {
        self.dz.len()
    }
}

/// Interface heights of `nz` layers, the lowest `dz0` thick, each `r` times the
/// one below, scaled so the top is at `top`.
pub fn stretched_levels(nz: usize, dz0: f64, top: f64) -> Vec<f64> {
    // Solve dz0 (r^nz - 1)/(r - 1) = top for r by bisection.
    let sum = |r: f64| -> f64 {
        if (r - 1.0).abs() < 1e-12 {
            dz0 * nz as f64
        } else {
            dz0 * (exp(nz as f64 * log(r)) - 1.0) / (r - 1.0)
        }
    };
    let (mut lo, mut hi) = (1.0, 2.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if sum(mid) < top {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let r = 0.5 * (lo + hi);
    let mut zf = Vec::with_capacity(nz + 1);
    let mut z = 0.0;
    let mut dz = dz0;
    zf.push(0.0);
    for _ in 0..nz {
        z += dz;
        zf.push(z);
        dz *= r;
    }
    let s = top / z;
    zf.iter().map(|v| v * s).collect()
}

/// Build the reference atmosphere: temperature falling from `t_surface` at the
/// sea by `lapse` kelvin a metre (the world's own: `Air::lapse`, 6.5 K/km of
/// Earth's times the pull over Earth's) until it is `t_strat` (the radiative skin
/// of the world's air), isothermal above; pressure by the hydrostatic equation
/// with this world's gravity.
pub fn reference(_sat: &Sat, zf: &[f64], g: f64, p_surface: f64, t_surface: f64, lapse: f64, t_strat: f64) -> Reference {
    let nz = zf.len() - 1;
    let z_tp = ((t_surface - t_strat) / lapse).max(0.0);
    let t_of = |z: f64| (t_surface - lapse * z).max(t_strat);
    // ln p by exact integration of dp/dz = -p g / (R_d T) over a fine grid
    let h = 10.0;
    let n = (zf[nz] / h).ceil() as usize + 2;
    let mut lp = Vec::with_capacity(n);
    let mut l = log(p_surface);
    for i in 0..n {
        lp.push(l);
        let (z0, z1) = (i as f64 * h, (i + 1) as f64 * h);
        l -= g * h / (R_D * t_of(0.5 * (z0 + z1)));
    }
    let p_at = |zq: f64| {
        let x = (zq / h).clamp(0.0, (lp.len() - 1) as f64 - 1e-9);
        let i = x as usize;
        let f = x - i as f64;
        exp(lp[i] * (1.0 - f) + lp[i + 1] * f)
    };
    let dz: Vec<f64> = (0..nz).map(|k| zf[k + 1] - zf[k]).collect();
    let zc: Vec<f64> = (0..nz).map(|k| 0.5 * (zf[k] + zf[k + 1])).collect();
    let t_arr: Vec<f64> = zc.iter().map(|&zq| t_of(zq)).collect();
    let p_arr: Vec<f64> = zc.iter().map(|&zq| p_at(zq)).collect();
    let rho: Vec<f64> = (0..nz).map(|k| p_arr[k] / (R_D * t_arr[k])).collect();
    let pi: Vec<f64> = p_arr.iter().map(|&p| exp(KAPPA * log(p / p_surface))).collect();
    let theta: Vec<f64> = (0..nz).map(|k| t_arr[k] / pi[k]).collect();
    let rho_f: Vec<f64> = zf.iter().map(|&zq| p_at(zq) / (R_D * t_of(zq))).collect();
    let pi_f: Vec<f64> = zf.iter().map(|&zq| exp(KAPPA * log(p_at(zq) / p_surface))).collect();
    Reference { zf: zf.to_vec(), dz, zc, p: p_arr, rho, t: t_arr, pi, theta, rho_f, pi_f, g, p_surface, z_tropopause: z_tp }
}
