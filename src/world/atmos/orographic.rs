//! Smith & Barstad's (2004) linear theory of orographic precipitation, on any map of heights: the benchmark the live weather's rain over a range
//! (and its lee) is held against. Sources quoted in `source notes: atmos3-orographic.md` (Smith & Barstad 2004, J. Atmos. Sci. 61, 1377-1391).
//!
//! In Fourier space the precipitation is
//!   P^(k, l) = C_w i sigma h^(k, l) / ((1 - i m H_w) (1 + i sigma tau_c) (1 + i sigma tau_f)),
//! sigma = U k + V l the intrinsic frequency, m the vertical wavenumber of the hydrostatic or non-hydrostatic mountain wave in air of moist stability N_m,
//! C_w = rho_Sref Gamma_m / gamma the uplift sensitivity (the condensation rate per unit of vertical motion at the ground), H_w the water vapour's scale
//! height, tau_c the time cloud water takes to turn into hydrometeors and tau_f the time they take to fall out. The field is transformed back,
//! a uniform background rate added and the negatives cut to nothing (the lee's descent evaporates only what came over).

use std::f64::consts::PI;

/// A complex number (the module's own: no dependencies).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C {
    pub re: f64,
    pub im: f64,
}

impl C {
    pub fn new(re: f64, im: f64) -> C {
        C { re, im }
    }
    pub fn mul(self, o: C) -> C {
        C::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    pub fn div(self, o: C) -> C {
        let d = o.re * o.re + o.im * o.im;
        C::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
    pub fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
    pub fn scale(self, s: f64) -> C {
        C::new(self.re * s, self.im * s)
    }
}

/// In-place radix-2 FFT of `a` (length a power of two); `inverse` divides by n.
pub fn fft(a: &mut [C], inverse: bool) {
    let n = a.len();
    assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            a.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let ang = 2.0 * PI / len as f64 * if inverse { 1.0 } else { -1.0 };
        let wl = C::new(ang.cos(), ang.sin());
        for s in (0..n).step_by(len) {
            let mut w = C::new(1.0, 0.0);
            for k in 0..len / 2 {
                let u = a[s + k];
                let v = a[s + k + len / 2].mul(w);
                a[s + k] = u.add(v);
                a[s + k + len / 2] = C::new(u.re - v.re, u.im - v.im);
                w = w.mul(wl);
            }
        }
        len <<= 1;
    }
    if inverse {
        let f = 1.0 / n as f64;
        for x in a.iter_mut() {
            *x = x.scale(f);
        }
    }
}

/// 2D FFT of an `nx` by `ny` field (row-major, rows of `nx`).
pub fn fft2(a: &mut [C], nx: usize, ny: usize, inverse: bool) {
    let mut row = vec![C::default(); nx];
    for j in 0..ny {
        row.copy_from_slice(&a[j * nx..(j + 1) * nx]);
        fft(&mut row, inverse);
        a[j * nx..(j + 1) * nx].copy_from_slice(&row);
    }
    let mut col = vec![C::default(); ny];
    for i in 0..nx {
        for j in 0..ny {
            col[j] = a[j * nx + i];
        }
        fft(&mut col, inverse);
        for j in 0..ny {
            a[j * nx + i] = col[j];
        }
    }
}

/// The air the linear theory needs.
#[derive(Clone, Copy, Debug)]
pub struct LtAir {
    /// The wind (east, north), m/s.
    pub u: f64,
    pub v: f64,
    /// Moist buoyancy frequency, 1/s.
    pub n_m: f64,
    /// Uplift sensitivity C_w, kg/m3 (the condensation rate, kg/m2/s, per m/s of ascent at the ground... per unit slope times wind: P = C_w w).
    pub c_w: f64,
    /// Water vapour scale height, m.
    pub h_w: f64,
    /// Conversion and fallout times, s.
    pub tau_c: f64,
    pub tau_f: f64,
    /// Background rate added before the cut, kg/m2/s.
    pub background: f64,
}

/// The linear theory's precipitation, kg/m2/s, on the `nx` by `ny` map of heights `h` (row-major, row 0 the southernmost, cells of `dx` m), padded with
/// flat ground to `pad` times its size (the field is periodic). Non-hydrostatic m (Smith & Barstad's general form).
pub fn precipitation(h: &[f64], nx: usize, ny: usize, dx: f64, air: &LtAir, pad: usize) -> Vec<f64> {
    let (px, py) = ((nx * pad).next_power_of_two(), (ny * pad).next_power_of_two());
    let (ox, oy) = ((px - nx) / 2, (py - ny) / 2);
    let mut a = vec![C::default(); px * py];
    for j in 0..ny {
        for i in 0..nx {
            a[(j + oy) * px + i + ox] = C::new(h[j * nx + i].max(0.0), 0.0);
        }
    }
    fft2(&mut a, px, py, false);
    let i1 = C::new(0.0, 1.0);
    for jj in 0..py {
        let l = 2.0 * PI * (if jj <= py / 2 { jj as f64 } else { jj as f64 - py as f64 }) / (py as f64 * dx);
        for ii in 0..px {
            let k = 2.0 * PI * (if ii <= px / 2 { ii as f64 } else { ii as f64 - px as f64 }) / (px as f64 * dx);
            let idx = jj * px + ii;
            let sigma = air.u * k + air.v * l;
            if sigma == 0.0 {
                a[idx] = C::default();
                continue;
            }
            let kk = k * k + l * l;
            let s2 = sigma * sigma;
            let n2 = air.n_m * air.n_m;
            // vertical wavenumber: propagating (real, sign of sigma) where sigma^2 < N_m^2, evanescent (positive imaginary) above
            let m = if s2 < n2 {
                C::new(sigma.signum() * ((n2 - s2) / s2 * kk).sqrt(), 0.0)
            } else {
                C::new(0.0, ((s2 - n2) / s2 * kk).sqrt())
            };
            let num = i1.scale(air.c_w * sigma);
            let d1 = C::new(1.0, 0.0).add(i1.mul(m).scale(-air.h_w));
            let d2 = C::new(1.0, sigma * air.tau_c);
            let d3 = C::new(1.0, sigma * air.tau_f);
            a[idx] = a[idx].mul(num).div(d1.mul(d2).mul(d3));
        }
    }
    fft2(&mut a, px, py, true);
    let mut p = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            p[j * nx + i] = (a[(j + oy) * px + i + ox].re + air.background).max(0.0);
        }
    }
    p
}

/// The linear theory's air for a world: the sea-level air at `t0` K and `p_s` Pa, the world's lapse `lapse` (K/m, positive cooling upward), its pull `g`,
/// the wind (u, v) and the two times. Smith & Barstad 2004 appendix: rho_Sref = e_s(T_ref) / (R_v T_ref), H_w = R_v T_ref^2 / (L gamma) (A4),
/// C_w = rho_Sref Gamma_m / gamma (A9), N_m^2 = (g / T)(gamma - Gamma_m) (A13, lapse rates as magnitudes here), Gamma_m the moist adiabat's lapse averaged
/// over the first kilometre (as the source averages it), from this air's own moist adiabat (moist static energy kept, derived). Where the world's lapse is
/// steeper than the moist adiabat the air is moist-unstable and N_m^2 < 0: held at 0 (judgment: the theory has no unstable branch).
pub fn lt_air_of(sat: &super::thermo::Sat, g: f64, p_s: f64, t0: f64, lapse: f64, u: f64, v: f64, tau_c: f64, tau_f: f64, background: f64) -> (LtAir, f64) {
    use super::thermo::*;
    // the moist adiabat over the first kilometre, 10 m steps
    let (mut t, mut p, mut z) = (t0, p_s, 0.0);
    let h0 = CP_D * t0 + L_V * sat.q_sat_liq(t0, p_s);
    while z < 1000.0 {
        let q = sat.q_sat_liq(t, p);
        let tv = t * (1.0 + (1.0 / EPS - 1.0) * q);
        let dz = 10.0;
        p *= libm::exp(-g * dz / (R_D * tv));
        z += dz;
        for _ in 0..20 {
            let qs = sat.q_sat_liq(t, p);
            let f = CP_D * t + g * z + L_V * qs - h0;
            let df = CP_D + L_V * (sat.q_sat_liq(t + 0.01, p) - qs) / 0.01;
            t -= f / df;
        }
    }
    let gamma_m = (t0 - t) / 1000.0;
    let rho_s = sat.e_liq(t0) / (R_V * t0);
    let h_w = R_V * t0 * t0 / (L_V * lapse);
    let c_w = rho_s * gamma_m / lapse;
    let n2 = (g / t0) * (gamma_m - lapse);
    (LtAir { u, v, n_m: n2.max(0.0).sqrt(), c_w, h_w, tau_c, tau_f, background }, gamma_m)
}
