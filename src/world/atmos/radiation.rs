//! Radiation through one column: a grey two-stream longwave scheme and a
//! one-beam shortwave scheme, both exactly energy-conserving (what a layer takes
//! is the divergence of the flux through it).
//!
//! Longwave. Each layer has an absorptivity 1 - exp(-1.66 d_tau) (the diffusivity
//! factor 1.66: judgment, the standard grey-gas value, not read here) from its
//! optical depth d_tau = m (a_bg p/p_s + a_v p/p_s q_v + k_l q_l + k_i q_i), m the
//! layer's mass per area. The first two terms are the world's greenhouse gases:
//! the well-mixed ones (its carbon dioxide) and water vapour, each absorbing in
//! proportion to the pressure (pressure broadening: judgment). Clouds absorb as
//! black-ish bodies by their water path. The surface emits as a grey body.
//!
//! Shortwave. The beam, of the star's light at the top times the cosine of the sun's
//! zenith angle, is reflected by Rayleigh scattering of the air (the world's
//! nitrogen), by cloud (two-stream reflectance R = (1-g) tau / (2 mu + (1-g) tau),
//! g = 0.85, tau = 3 LWP / (2 rho r_e): textbook forms, judgment, not read here),
//! absorbed by vapour and cloud, and what reaches the ground is absorbed by it
//! except the share its albedo returns to space. The vapour's absorption is Lacis & Hansen's
//! (1974) empirical law of the effective amount of vapour on the beam's path, as documented
//! by Davies 1982 (`source notes: atmos2-circulation-and-sw.md` B): `lh_absorption`, the pressure and
//! temperature scaling of the amount, the slant-path magnification, and the beam the ground sends back up
//! crossing the vapour again at 5/3 of its path; the first pass's one-parameter law (a share of the beam per kg of
//! vapour) took 70 % of the beam for this world's 16 kg/m2 column where the law of the source takes 13 %.

use libm::exp;

pub const SIGMA: f64 = 5.670_374_419e-8;
/// Maximum layers a column may have.
pub const NZ_MAX: usize = 40;

#[derive(Clone, Copy, Debug)]
pub struct RadParams {
    /// Mass absorption coefficients of the longwave, m2/kg: the well-mixed gases
    /// (per unit pressure ratio), water vapour (likewise), cloud liquid and cloud ice.
    pub a_bg: f64,
    pub a_v: f64,
    pub k_l: f64,
    pub k_i: f64,
    /// Pressure of the world's air at the sea, Pa (the vapour's shortwave absorption scales with the pressure over 101325 Pa, Lacis & Hansen).
    pub p_surface: f64,
    /// The share of the non-reflected cloud beam cloud absorbs per optical depth (judgment).
    pub s_c: f64,
    /// Optical depth of the air to Rayleigh scattering at green light.
    pub tau_ray: f64,
    /// Longwave emissivity of the ground.
    pub eps_g: f64,
    /// Cloud mass extinction, m2/kg, liquid (r_e 10 um) and ice (r_e 30 um).
    pub ext_l: f64,
    pub ext_i: f64,
    /// The longwave by the spectral bands of the world's own vapour and carbon dioxide (`ssm_longwave`, Williams 2026) in place of the grey law;
    /// the carbon dioxide's mass mixing ratio, kg/kg, for it.
    pub spectral: bool,
    pub q_co2: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct RadOut {
    /// Energy each layer takes from the radiation, W/m2 (negative: it loses).
    pub heat: [f64; NZ_MAX],
    /// Shortwave and net longwave into the ground, W/m2.
    pub sw_ground: f64,
    pub lw_ground: f64,
    /// Longwave out of the top, shortwave sent back to space (the reflected beam), W/m2.
    pub olr: f64,
    pub sw_up: f64,
    /// Downwelling longwave on the ground, W/m2.
    pub lw_down: f64,
}

impl Default for RadOut {
    fn default() -> RadOut {
        RadOut { heat: [0.0; NZ_MAX], sw_ground: 0.0, lw_ground: 0.0, olr: 0.0, sw_up: 0.0, lw_down: 0.0 }
    }
}

pub struct ColIn<'a> {
    /// First layer with air, and the number of layers.
    pub kg: usize,
    pub nz: usize,
    /// Mass per area of each layer, kg/m2, and its pressure over the surface pressure.
    pub m: &'a [f64],
    pub p_rel: &'a [f64],
    pub t: &'a [f64],
    pub qv: &'a [f64],
    pub ql: &'a [f64],
    pub qi: &'a [f64],
    /// Cosine of the zenith angle (<= 0 at night), the star's light at the top of the air, W/m2.
    pub mu: f64,
    pub toa: f64,
    pub t_ground: f64,
    pub albedo: f64,
}

/// Lacis & Hansen's fractional absorption of the star's light by water vapour of effective amount `x` (cm of precipitable water):
/// A = 2.9 x / ((1 + 141.5 x)^0.635 + 5.925 x) (Davies 1982, eq. 2.4.1 and the appendix's `AWATER`).
#[inline]
pub fn lh_absorption(x: f64) -> f64 {
    if x <= 0.0 {
        0.0
    } else {
        2.9 * x / (libm::pow(1.0 + 141.5 * x, 0.635) + 5.925 * x)
    }
}

pub fn column(p: &RadParams, c: &ColIn, out: &mut RadOut) {
    column_cf(p, c, None, out);
}

/// (sixth pass) The column with the cloud covering only the share `cf[k]` of each layer (`None`: all of every layer that holds cloud, as
/// the first five passes). The layer's cloud water sits in its cloudy share (in-cloud optical depth tau / cf); each layer's cloudy and clear
/// parts act on the beam and the longwave in proportion to their shares, the layers' covers overlapping at random (judgment: no
/// maximum overlap of adjacent layers; one pass through the column, no second clear-sky column).
/// (seventh pass) The covers the layer-by-layer radiation (which mixes each layer's clear and cloudy parts, so overlaps its layers at random)
/// should take for the clouds to overlap as the IFS's generalized overlap has them (Hogan & Illingworth 2000, decorrelation length `z0` for the
/// cover, 2 km in the operational IFS: `source notes: atmos7-largescale.md` I1-I2): two layers at a distance dz overlap as
/// alpha max(c1, c2) + (1 - alpha)(c1 + c2 - c1 c2), alpha = exp(-dz / z0). From the top down each layer's cover becomes the share of the sky
/// still clear above it that it adds, 1 - (1 - C_pair) / (1 - c_above): the top view's total cover is then the generalized overlap's, the
/// layers' grid-mean optical depth kept (judgment: the part of a layer hidden under the cloud above is put in its exposed part; adjacent
/// pairs only, as the IFS's cloud generator chains them). `zc` the layer middles, m.
pub fn overlap_covers(cf: &mut [f64], zc: &[f64], kg: usize, nz: usize, z0: f64) {
    let mut prev = 0.0f64;
    for k in (kg..nz).rev() {
        let c = cf[k].clamp(0.0, 1.0);
        if k + 1 < nz && prev > 0.0 {
            let alpha = exp(-(zc[k + 1] - zc[k]).abs() / z0);
            let pair = alpha * c.max(prev) + (1.0 - alpha) * (c + prev - c * prev);
            cf[k] = if prev < 1.0 - 1e-9 { (1.0 - (1.0 - pair) / (1.0 - prev)).clamp(0.0, 1.0) } else { c };
        }
        prev = c;
    }
}

/// The IFS's decorrelation length of the cloud cover, m (`overlap_covers`, I1).
pub const OVERLAP_Z0: f64 = 2000.0;

pub fn column_cf(p: &RadParams, c: &ColIn, cf: Option<&[f64]>, out: &mut RadOut) {
    *out = RadOut::default();
    if p.spectral {
        ssm_longwave_cf(p, ssm_table(), c, cf, out);
    } else {
        grey_longwave(p, c, out);
    }
    shortwave(p, c, cf, out);
}

/// The first pass's grey longwave: each layer absorbs 1 - exp(-1.66 tau), tau = m (p/p_s (a_bg + a_v q_v) + k_l q_l + k_i q_i).
fn grey_longwave(p: &RadParams, c: &ColIn, out: &mut RadOut) {
    let (kg, nz) = (c.kg, c.nz);
    let mut eps = [0.0f64; NZ_MAX];
    let mut b = [0.0f64; NZ_MAX];
    for k in kg..nz {
        let tau = c.m[k] * (c.p_rel[k] * (p.a_bg + p.a_v * c.qv[k]) + p.k_l * c.ql[k] + p.k_i * c.qi[k]);
        eps[k] = 1.0 - exp(-1.66 * tau);
        let t2 = c.t[k] * c.t[k];
        b[k] = SIGMA * t2 * t2;
    }
    // downwelling, top to bottom: dn[k] is the flux leaving layer k downward
    let mut dn = [0.0f64; NZ_MAX + 1];
    let mut f = 0.0;
    for k in (kg..nz).rev() {
        f = f * (1.0 - eps[k]) + eps[k] * b[k];
        dn[k] = f;
    }
    let lw_down = if nz > kg { dn[kg] } else { 0.0 };
    let tg2 = c.t_ground * c.t_ground;
    let emit = p.eps_g * SIGMA * tg2 * tg2 + (1.0 - p.eps_g) * lw_down;
    // upwelling, bottom to top: up[k] leaves layer k upward
    let mut up = [0.0f64; NZ_MAX + 1];
    let mut f = emit;
    for k in kg..nz {
        f = f * (1.0 - eps[k]) + eps[k] * b[k];
        up[k] = f;
    }
    // what each layer takes: flux in from below and above less flux out
    for k in kg..nz {
        let below_up = if k == kg { emit } else { up[k - 1] };
        let above_dn = if k + 1 == nz { 0.0 } else { dn[k + 1] };
        let out_up = up[k];
        let out_dn = dn[k];
        out.heat[k] = below_up + above_dn - out_up - out_dn;
    }
    out.olr = if nz > kg { up[nz - 1] } else { emit };
    out.lw_down = lw_down;
    out.lw_ground = p.eps_g * lw_down - p.eps_g * SIGMA * tg2 * tg2;
}

fn shortwave(p: &RadParams, c: &ColIn, cf: Option<&[f64]>, out: &mut RadOut) {
    let (kg, nz) = (c.kg, c.nz);
    if c.mu > 0.0 && c.toa > 0.0 {
        let mu = c.mu.max(0.05);
        let mut flux = c.toa;
        // Rayleigh scattering of the whole air column, reflected in half
        let r_ray = 0.5 * p.tau_ray / (mu + 0.5 * p.tau_ray);
        out.sw_up += r_ray * flux;
        flux *= 1.0 - r_ray;
        // the effective vapour amount above the bottom of each layer, cm (Davies 2.4.2: q (p / 1013 mb) (273 / T)^(1/2) dp / g, 0.1 cm per kg/m2),
        // from the top down; the slant path of the direct beam is magnified by M = 35 / (1224 mu^2 + 1)^(1/2) (Davies sec. 2.1)
        let mag = 35.0 / libm::sqrt(1224.0 * mu * mu + 1.0);
        let mut y_bot = [0.0f64; NZ_MAX]; // amount above the bottom of layer k
        let mut y_top = [0.0f64; NZ_MAX];
        let mut acc = 0.0;
        for k in (kg..nz).rev() {
            y_top[k] = acc;
            acc += 0.1 * c.m[k] * c.qv[k] * (c.p_rel[k] * p.p_surface / 101_325.0) * libm::sqrt(273.0 / c.t[k]);
            y_bot[k] = acc;
        }
        let y_n = acc;
        let a_total = lh_absorption(mag * y_n);
        // the beam, top down: cloud reflects, vapour takes the part Lacis & Hansen's law gives (the fraction of what is left that the layer's
        // share of the law takes), cloud takes its own
        let mut a_prev = 0.0;
        for k in (kg..nz).rev() {
            let tau_c = c.m[k] * (p.ext_l * c.ql[k] + p.ext_i * c.qi[k]);
            // (sixth pass) the cloud in its share of the layer
            let cov = match cf { Some(f) if tau_c > 0.0 => f[k].clamp(1e-3, 1.0), _ => 1.0 };
            let tau_in = tau_c / cov;
            let r = cov * 0.15 * tau_in / (2.0 * mu + 0.15 * tau_in);
            out.sw_up += r * flux;
            let f1 = flux * (1.0 - r);
            let a_next = lh_absorption(mag * y_bot[k]);
            let frac = if a_prev < 1.0 { ((a_next - a_prev) / (1.0 - a_prev)).clamp(0.0, 1.0) } else { 0.0 };
            let abs_v = f1 * frac;
            let a_c = cov * (1.0 - exp(-p.s_c * tau_in / mu));
            let abs_c = (f1 - abs_v) * a_c;
            out.heat[k] += abs_v + abs_c;
            flux = f1 - abs_v - abs_c;
            a_prev = a_next;
        }
        out.sw_ground = (1.0 - c.albedo) * flux;
        // what the ground sends back up crosses the vapour again by the diffuse path (5/3 of it, Davies 2.4.4): the layers take the law's
        // difference of the two ends of their stretch of that path, relative to what the beam left
        let up = c.albedo * flux;
        let norm = (1.0 - a_total).max(1e-6);
        let mut up_left = up;
        for k in kg..nz {
            let (x_lo, x_hi) = (mag * y_n + 5.0 / 3.0 * (y_n - y_bot[k]), mag * y_n + 5.0 / 3.0 * (y_n - y_top[k]));
            let take = (up * (lh_absorption(x_hi) - lh_absorption(x_lo)) / norm).clamp(0.0, up_left);
            out.heat[k] += take;
            up_left -= take;
        }
        out.sw_up += up_left;
    }
}

// ---------------------------------------------------------------------------------------------------------------------------------------
// The spectral longwave: Williams (2026), "Bridging Clarity and Accuracy: A Simple Spectral Longwave Radiation Scheme for Idealized Climate
// Modeling", JAMES, doi 10.1029/2025MS005405 (`source notes: atmos3-longwave.md` section 4): Schwarzschild's two-stream equations at
// wavenumbers from 10 to 2500 cm-1, the absorption of water vapour's lines and of carbon dioxide's 667 cm-1 band (log-linear fits to PyRADS's
// HITRAN2016 cross-sections at 260 K, 500 hPa, 100 % humidity, Table 1), both broadened by the air's pressure (p / p_ref, eq. 7 and 9), and
// the vapour's self-broadened continuum (MT_CKD 3.2, grey in two ranges, scaled by the vapour's pressure and exp(0.02 (T_ref - T)), eq. 8),
// with the diffusivity D = 1.5. Validated by its author against RRTMG in an aquaplanet model (the source's numbers in the doc).
// ---------------------------------------------------------------------------------------------------------------------------------------

/// Williams (2026) Table 1: the reference state and the fits.
pub const SSM_P_REF: f64 = 50_000.0;
pub const SSM_T_REF: f64 = 260.0;
const SSM_K_ROT: f64 = 37.0;
const SSM_K_VR: f64 = 5.0;
const SSM_L_ROT: f64 = 56.0;
const SSM_L_VR1: f64 = 37.0;
const SSM_L_VR2: f64 = 52.0;
const SSM_K_CNT1: f64 = 0.004;
const SSM_K_CNT2: f64 = 0.0002;
const SSM_K_CO2: f64 = 110.0;
const SSM_NU_CO2: f64 = 667.0;
const SSM_L_CO2: f64 = 12.0;
/// The continuum's temperature dependence, 1/K (eq. 8, after Mlawer et al. 1997) and the diffusivity factor (eq. 3).
const SSM_SIGMA: f64 = 0.02;
pub const SSM_D: f64 = 1.5;
/// Wavenumbers the model's longwave is solved at (the source solves at 100 equally spaced from 10 to 2500 cm-1 and finds 20 qualitatively alike;
/// 50 keep the column's equilibrium warmth within 0.05 K of 200 bands, where 20 are 2 K off: `the_spectral_longwave_holds_earths_clear_sky_and_gives_the_worlds_warmth`, `debug_rce`).
pub const SSM_N: usize = 50;

/// The water vapour's line absorption at the reference pressure, m2/kg, at wavenumber `nu` (cm-1): Williams (2026) eq. 4.
pub fn ssm_h2o_line(nu: f64) -> f64 {
    if nu < 200.0 {
        SSM_K_ROT
    } else if nu < 1000.0 {
        SSM_K_ROT * libm::exp(-(nu - 200.0) / SSM_L_ROT)
    } else if nu < 1450.0 {
        SSM_K_VR * libm::exp(-(1450.0 - nu) / SSM_L_VR1)
    } else if nu < 1700.0 {
        SSM_K_VR
    } else {
        SSM_K_VR * libm::exp(-(nu - 1700.0) / SSM_L_VR2)
    }
}

/// Carbon dioxide's absorption at the reference pressure, m2/kg (eq. 5: the bending band, 500-850 cm-1 only).
pub fn ssm_co2(nu: f64) -> f64 {
    if (500.0..=850.0).contains(&nu) { SSM_K_CO2 * libm::exp(-(nu - SSM_NU_CO2).abs() / SSM_L_CO2) } else { 0.0 }
}

/// The vapour's continuum at the reference state, m2/kg (eq. 6).
pub fn ssm_cnt(nu: f64) -> f64 {
    if nu < 1700.0 { SSM_K_CNT1 } else { SSM_K_CNT2 }
}

/// One band: centre and width (cm-1) and the three reference absorptions there.
#[derive(Clone, Copy, Debug)]
pub struct SsmBand {
    pub nu: f64,
    pub dnu: f64,
    pub line: f64,
    pub co2: f64,
    pub cnt: f64,
}

/// `n` bands equally spaced from 10 to 2500 cm-1 (the source's range).
pub fn ssm_bands(n: usize) -> Vec<SsmBand> {
    let dnu = (2500.0 - 10.0) / n as f64;
    (0..n)
        .map(|i| {
            let nu = 10.0 + (i as f64 + 0.5) * dnu;
            SsmBand { nu, dnu, line: ssm_h2o_line(nu), co2: ssm_co2(nu), cnt: ssm_cnt(nu) }
        })
        .collect()
}

fn ssm_table() -> &'static [SsmBand] {
    static T: std::sync::OnceLock<Vec<SsmBand>> = std::sync::OnceLock::new();
    T.get_or_init(|| ssm_bands(SSM_N))
}

/// pi times the Planck radiance at `nu` (cm-1) and temperature `t`, times the band's width `dnu` (cm-1): the band's black-body flux, W/m2.
/// The constants are the SI's defining values (h, c, k_B exact since 2019).
#[inline]
pub fn planck_band(nu: f64, dnu: f64, t: f64) -> f64 {
    const H: f64 = 6.626_070_15e-34;
    const CL: f64 = 299_792_458.0;
    const KB: f64 = 1.380_649e-23;
    let nu_m = nu * 100.0; // 1/m
    let b = 2.0 * H * CL * CL * nu_m * nu_m * nu_m / (libm::exp(H * CL * nu_m / (KB * t)) - 1.0); // W/m2/sr per 1/m
    std::f64::consts::PI * b * dnu * 100.0
}

/// The vapour's pressure at the reference state (260 K, saturated over liquid: judgment, the source's "100 % relative humidity" is not said over which), Pa.
pub fn ssm_pv_ref() -> f64 {
    super::thermo::e_liq_exact(SSM_T_REF)
}

/// The spectral longwave of one column (`bands`), clear and cloudy (cloud grey, as in the grey law), writing the layers' heating, the longwave
/// out of the top, down on the ground and the ground's net longwave into `out`.
pub fn ssm_longwave(p: &RadParams, bands: &[SsmBand], c: &ColIn, out: &mut RadOut) {
    ssm_longwave_cf(p, bands, c, None, out);
}

/// `ssm_longwave` with the cloud covering the share `cf[k]` of each layer (sixth pass; see `column_cf`): each layer's emissivity the shares'
/// mean of its clear and its cloudy part's.
pub fn ssm_longwave_cf(p: &RadParams, bands: &[SsmBand], c: &ColIn, cf: Option<&[f64]>, out: &mut RadOut) {
    use super::thermo::EPS;
    let (kg, nz) = (c.kg, c.nz);
    let pv_ref = ssm_pv_ref();
    // per layer: pressure ratio to the reference, the continuum's factor (vapour pressure over the reference's, the temperature term), and masses
    let mut f_line = [0.0f64; NZ_MAX];
    let mut f_cnt = [0.0f64; NZ_MAX];
    let mut grey = [0.0f64; NZ_MAX];
    for k in kg..nz {
        let pa = c.p_rel[k] * p.p_surface;
        let q = c.qv[k].max(0.0);
        let pv = pa * q / (EPS + (1.0 - EPS) * q);
        f_line[k] = pa / SSM_P_REF;
        f_cnt[k] = pv / pv_ref * libm::exp(SSM_SIGMA * (SSM_T_REF - c.t[k]));
        grey[k] = c.m[k] * (p.k_l * c.ql[k] + p.k_i * c.qi[k]);
    }
    let tg = c.t_ground;
    let mut eps = [0.0f64; NZ_MAX];
    let mut b = [0.0f64; NZ_MAX];
    let mut dn = [0.0f64; NZ_MAX + 1];
    let mut up = [0.0f64; NZ_MAX + 1];
    let (mut olr, mut lw_down, mut emit_tot) = (0.0, 0.0, 0.0);
    for band in bands {
        for k in kg..nz {
            let kappa_v = band.line * f_line[k] + band.cnt * f_cnt[k];
            let tau_g = c.m[k] * (kappa_v * c.qv[k].max(0.0) + band.co2 * f_line[k] * p.q_co2);
            eps[k] = match cf {
                Some(f) if grey[k] > 0.0 => {
                    let cov = f[k].clamp(1e-3, 1.0);
                    let clear = 1.0 - libm::exp(-SSM_D * tau_g);
                    let cloudy = 1.0 - libm::exp(-SSM_D * (tau_g + grey[k] / cov));
                    (1.0 - cov) * clear + cov * cloudy
                }
                _ => 1.0 - libm::exp(-SSM_D * (tau_g + grey[k])),
            };
            b[k] = planck_band(band.nu, band.dnu, c.t[k]);
        }
        let mut f = 0.0;
        for k in (kg..nz).rev() {
            f = f * (1.0 - eps[k]) + eps[k] * b[k];
            dn[k] = f;
        }
        let down_g = if nz > kg { dn[kg] } else { 0.0 };
        let bg = planck_band(band.nu, band.dnu, tg);
        let emit = p.eps_g * bg + (1.0 - p.eps_g) * down_g;
        let mut f = emit;
        for k in kg..nz {
            f = f * (1.0 - eps[k]) + eps[k] * b[k];
            up[k] = f;
        }
        for k in kg..nz {
            let below_up = if k == kg { emit } else { up[k - 1] };
            let above_dn = if k + 1 == nz { 0.0 } else { dn[k + 1] };
            out.heat[k] += below_up + above_dn - up[k] - dn[k];
        }
        olr += if nz > kg { up[nz - 1] } else { emit };
        lw_down += down_g;
        emit_tot += bg;
    }
    out.olr = olr;
    out.lw_down = lw_down;
    // the ground's net longwave: what it absorbs of the air's less what it emits (emissivity eps_g in every band; the bands carry the black body to 2500 cm-1)
    out.lw_ground = p.eps_g * lw_down - p.eps_g * emit_tot;
}
