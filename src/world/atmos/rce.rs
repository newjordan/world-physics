//! Radiative-convective equilibrium of one column of the world's air: the warmth its own radiation gives the ground for a given absorbed starlight.
//!
//! The column: the ground at `t_s`; the troposphere on the moist pseudo-adiabat of this air from the ground (moist static energy cp T + g z + L q_s
//! kept by a saturated parcel, its condensate dropped: derived), with a fixed relative humidity; above, the air in radiative equilibrium (each layer
//! marched in time under the longwave's heating until it stops changing, never colder than... nothing: the stratosphere is what the radiation makes);
//! the tropopause is where the adiabat meets the radiative-equilibrium air (convective adjustment: a layer the radiation would leave steeper than the
//! adiabat is put back on it). The ground's warmth is found where the longwave out of the top equals the starlight absorbed less what the column exports
//! sideways (the equator's heat that the circulation carries away: `export`). Shortwave heating of the air is left out of the profile (judgment: it
//! moves the stratosphere's temperature, not the balance at the top, which counts all absorbed light).

use super::thermo::*;

/// What a longwave scheme returns for a column (layers bottom up, `p` Pa, `t` K, `q` vapour kg/kg, `m` kg/m2 each; the ground at `t_g`):
/// the heating of each layer (W/m2), the longwave out of the top and down on the ground (W/m2).
pub struct LwOut {
    pub heat: Vec<f64>,
    pub olr: f64,
    pub down: f64,
}

pub trait Longwave {
    fn column(&self, p: &[f64], t: &[f64], q: &[f64], m: &[f64], t_g: f64) -> LwOut;
}

/// The world's air for the column.
#[derive(Clone, Copy, Debug)]
pub struct ColumnAir {
    pub g: f64,
    pub p_surface: f64,
    /// Relative humidity of the troposphere (and of the stratosphere's vapour, held at the tropopause's mixing ratio).
    pub rh: f64,
}

/// The column's state at equilibrium.
#[derive(Clone, Debug)]
pub struct Equilibrium {
    pub t_s: f64,
    pub olr: f64,
    pub down: f64,
    /// Pressure (Pa) and temperature (K) of each layer, bottom up, and the tropopause's pressure.
    pub p: Vec<f64>,
    pub t: Vec<f64>,
    pub p_trop: f64,
    /// Column water vapour, kg/m2.
    pub vapour: f64,
}

/// Layers equal in pressure from the ground to `p_top`, `n` of them: the middles (Pa) and the mass of each (kg/m2).
pub fn layers(air: &ColumnAir, n: usize, p_top: f64) -> (Vec<f64>, Vec<f64>) {
    let dp = (air.p_surface - p_top) / n as f64;
    let p: Vec<f64> = (0..n).map(|k| air.p_surface - (k as f64 + 0.5) * dp).collect();
    (p, vec![dp / air.g; n])
}

/// The moist pseudo-adiabat from the ground at `t_s` through the layer middles `p` (Pa): temperature of each, K. Moist static energy of a
/// saturated parcel h = cp T + g z + L_v q_s(T, p) kept, the height from the hydrostatic balance of its own virtual temperature (derived).
pub fn moist_adiabat(sat: &Sat, air: &ColumnAir, t_s: f64, p: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(p.len());
    let (mut t, mut z, mut pp) = (t_s, 0.0, air.p_surface);
    let h0 = CP_D * t_s + L_V * sat.q_sat_liq(t_s, air.p_surface);
    for &pk in p {
        // march in small pressure steps to pk
        let nsub = (((pp - pk) / 500.0).ceil() as usize).max(1);
        let dp = (pp - pk) / nsub as f64;
        for _ in 0..nsub {
            let q = sat.q_sat_liq(t, pp);
            let tv = t * (1.0 + (1.0 / EPS - 1.0) * q);
            z += R_D * tv / air.g * dp / pp;
            pp -= dp;
            // solve cp T + g z + L q_s(T, p) = h0 for T (Newton; the vapour turns to ice's saturation never: the pseudo-adiabat over liquid, judgment)
            for _ in 0..20 {
                let qs = sat.q_sat_liq(t, pp);
                let f = CP_D * t + air.g * z + L_V * qs - h0;
                let qs2 = sat.q_sat_liq(t + 0.01, pp);
                let df = CP_D + L_V * (qs2 - qs) / 0.01;
                let step = f / df;
                t -= step;
                if step.abs() < 1e-6 {
                    break;
                }
            }
        }
        out.push(t);
    }
    out
}

/// The column in radiative-convective equilibrium for the ground at `t_s`: the troposphere on the moist adiabat, the air above marched to radiative
/// equilibrium. Returns the state (its `olr` is what the top lets out).
pub fn column_at(lw: &dyn Longwave, sat: &Sat, air: &ColumnAir, t_s: f64, n: usize, p_top: f64) -> Equilibrium {
    let (p, m) = layers(air, n, p_top);
    let adiabat = moist_adiabat(sat, air, t_s, &p);
    let mut t = adiabat.clone();
    // a first stratosphere: nothing colder than the skin temperature of an atmosphere that lets out about 240 W/m2 (judgment, a start only)
    for x in t.iter_mut() {
        *x = x.max(180.0);
    }
    let q_of = |t: &[f64]| -> Vec<f64> {
        // the troposphere's vapour at the humidity; above the cold point, its mixing ratio
        let mut q: Vec<f64> = (0..n).map(|k| air.rh * sat.q_sat(t[k], p[k])).collect();
        let mut qmin = f64::MAX;
        for k in 0..n {
            qmin = qmin.min(q[k]);
            q[k] = q[k].min(qmin);
        }
        q
    };
    let mut out: LwOut;
    // march: heat each layer by its longwave, then put back on the adiabat every layer the adiabat is warmer than (convection)
    for it in 0..4000 {
        let q = q_of(&t);
        out = lw.column(&p, &t, &q, &m, t_s);
        let mut change: f64 = 0.0;
        for k in 0..n {
            // a time step sized so no layer moves more than 2 K a step (pseudo-time: only the end state matters)
            let dt_k = out.heat[k] / (m[k] * CP_D) * 86_400.0 * 2.0;
            let d = dt_k.clamp(-2.0, 2.0);
            let new = (t[k] + d).max(adiabat[k]).max(100.0);
            change = change.max((new - t[k]).abs());
            t[k] = new;
        }
        // the layers in contact with the troposphere: at least the adiabat (no layer colder than the adiabat below the tropopause): done by max above
        if change < 1e-4 && it > 50 {
            break;
        }
    }
    let q = q_of(&t);
    out = lw.column(&p, &t, &q, &m, t_s);
    let mut kt = 0;
    for k in 0..n {
        if (t[k] - adiabat[k]).abs() < 1e-6 {
            kt = k;
        } else {
            break;
        }
    }
    let vapour = (0..n).map(|k| m[k] * q[k]).sum();
    Equilibrium { t_s, olr: out.olr, down: out.down, p_trop: p[kt], p, t, vapour }
}

/// The ground's warmth where the column lets out `absorbed - export` W/m2 at the top (bisection on `t_s` between 200 and 360 K).
pub fn warmth_for(lw: &dyn Longwave, sat: &Sat, air: &ColumnAir, absorbed: f64, export: f64, n: usize, p_top: f64) -> Equilibrium {
    let target = absorbed - export;
    let (mut lo, mut hi) = (200.0, 360.0);
    let mut best = column_at(lw, sat, air, 0.5 * (lo + hi), n, p_top);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        best = column_at(lw, sat, air, mid, n, p_top);
        if best.olr < target {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 0.01 {
            break;
        }
    }
    best
}

/// The weather's own longwave (`radiation::column`, grey or banded as its parameters say) as a column scheme, clear sky.
pub struct ModelLw {
    pub params: super::radiation::RadParams,
}

impl Longwave for ModelLw {
    fn column(&self, p: &[f64], t: &[f64], q: &[f64], m: &[f64], t_g: f64) -> LwOut {
        use super::radiation::{column, ColIn, RadOut, NZ_MAX};
        let n = p.len().min(NZ_MAX);
        let mut a = [[0.0f64; NZ_MAX]; 5];
        for k in 0..n {
            a[0][k] = m[k];
            a[1][k] = p[k] / self.params.p_surface;
            a[2][k] = t[k];
            a[3][k] = q[k];
        }
        let zero = [0.0f64; NZ_MAX];
        let c = ColIn { kg: 0, nz: n, m: &a[0], p_rel: &a[1], t: &a[2], qv: &a[3], ql: &zero, qi: &zero, mu: 0.0, toa: 0.0, t_ground: t_g, albedo: 0.0 };
        let mut out = RadOut::default();
        column(&self.params, &c, &mut out);
        LwOut { heat: out.heat[..n].to_vec(), olr: out.olr, down: out.lw_down }
    }
}

/// The spectral longwave (`radiation::ssm_longwave`) on any number of bands, clear sky.
pub struct BandLw {
    pub params: super::radiation::RadParams,
    pub bands: Vec<super::radiation::SsmBand>,
}

impl Longwave for BandLw {
    fn column(&self, p: &[f64], t: &[f64], q: &[f64], m: &[f64], t_g: f64) -> LwOut {
        use super::radiation::{ssm_longwave, ColIn, RadOut, NZ_MAX};
        let n = p.len().min(NZ_MAX);
        let mut a = [[0.0f64; NZ_MAX]; 4];
        for k in 0..n {
            a[0][k] = m[k];
            a[1][k] = p[k] / self.params.p_surface;
            a[2][k] = t[k];
            a[3][k] = q[k];
        }
        let zero = [0.0f64; NZ_MAX];
        let c = ColIn { kg: 0, nz: n, m: &a[0], p_rel: &a[1], t: &a[2], qv: &a[3], ql: &zero, qi: &zero, mu: 0.0, toa: 0.0, t_ground: t_g, albedo: 0.0 };
        let mut out = RadOut::default();
        ssm_longwave(&self.params, &self.bands, &c, &mut out);
        LwOut { heat: out.heat[..n].to_vec(), olr: out.olr, down: out.lw_down }
    }
}
