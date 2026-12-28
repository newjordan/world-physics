//! Convection by a bulk mass-flux scheme (sixth pass): the entraining plume, its rain, its downdraught and its anvil, after the ECMWF
//! IFS scheme (Tiedtke 1989 as revised by Bechtold et al. 2008, 2014), every number from the IFS Documentation Cy47r1, Part IV, chapter 6
//! (`source notes: atmos6-convection.md`, C1-C18) unless marked `judgment:`.
//!
//! One bulk updraught per column leaves the lowest air (the mean of the layers within 60 hPa of the ground, as a share of the world's
//! own surface pressure, with the surface fluxes' excess, C8), rises dry to its condensation level, then entrains the air around it at
//! eps (1.3 - RH) (q_s(T) / q_s(T_base))^3 per metre (eps = 1.75e-3 for deep, twice for shallow, C3) and detrains turbulently (C4) and
//! where its kinetic energy (C5) falls (C6), up to where its vertical speed vanishes. Its condensate turns to rain and snow by
//! Sundqvist's law (C11, C18), which falls through a downdraught (C7: 0.3 of the cloud base's mass flux from the level of least moist static
//! energy, kept saturated by evaporating the rain) and evaporates under the cloud base over 5 % of the cell (C12); the rest reaches the
//! ground (`Atmos::conv_rain`, `conv_snow`, put down by the microphysics' fall). Seventh pass (`Atmos::conv_fall`, the default): what the
//! downdraught leaves is put in the air where it formed (`Model::qrc`, `qsc`) and falls, drifts with the wind, melts (C17) and evaporates (C12)
//! on its way (`phys::conv_fall_column`). What the updraught detrains, its cloud water and ice
//! with it, becomes the cell's own cloud: the anvil and its stratiform rain are the cloud scheme's and the microphysics' (C13).
//! Deep convection (thicker than 200 hPa, as a share of the surface pressure) is closed on its entraining plume's density-weighted CAPE,
//! relaxed over tau = (H / w) alpha_x, 720-10800 s, alpha_x the grid's grey-zone factor (C9, C10); shallow convection on the
//! sub-cloud layer's moist static energy: the surface's moist static energy flux over the plume's excess at its base, the excess at
//! least 0.75 cp (C16).
//! The environment changes by the flux form (C1): the updraught's and downdraught's fluxes of liquid-ice static energy and total water
//! less the compensating motion's, so the column's heat and water change only by the rain that leaves it and what evaporates.
//! Left out (judgment): mid-level convection, the convection's momentum transport, freezing rain, the rain falling inside the updraught.

use super::radiation::NZ_MAX;
use super::sim::Atmos;
use super::surface::Kind;
use super::thermo::*;
use libm::{exp, log, sqrt};

/// Updraught entrainment and turbulent detrainment, 1/m (C3, C4), and the factor for shallow convection's entrainment (C3).
pub(super) const EPS_UP: f64 = 1.75e-3;
const DELTA_UP: f64 = 0.75e-4;
const F_EPS_SHALLOW: f64 = 2.0;
/// The updraught's kinetic energy (C5): virtual-mass coefficient gamma, turbulence factor f, drag Cd and beta, and the speed at the cloud base, m/s.
const KE_GAMMA: f64 = 0.5;
const KE_F: f64 = 2.0;
const KE_BCD: f64 = 1.875 * 0.506;
const W_BASE: f64 = 1.0;
/// The source layer's depth and the deep cloud's least depth as shares of the surface pressure: Earth's 60 hPa and 200 hPa of 1013.25 hPa
/// (C8, C16; judgment: scaled by the world's surface pressure).
const SRC_DP: f64 = 60.0 / 1013.25;
const DEEP_DP: f64 = 200.0 / 1013.25;
/// The test parcel's excess (C8): at least 0.2 K and 1e-4 kg/kg; judgment: at most 3 K and 2e-3 kg/kg, and u* 0.1 m/s in its convective velocity.
pub(super) const DT_MIN: f64 = 0.2;
pub(super) const DQ_MIN: f64 = 1.0e-4;
const DT_MAX: f64 = 3.0;
const DQ_MAX: f64 = 2.0e-3;
/// Conversion of the updraught's condensate to rain and snow (C11): c00 1/s, l_crit kg/kg, the threshold of the conversion over water and over land, kg/kg.
const C00: f64 = 1.4e-3;
const L_CRIT: f64 = 0.5e-3;
const L_MIN_SEA: f64 = 0.3e-3;
const L_MIN_LAND: f64 = 0.5e-3;
/// Bergeron-Findeisen (C18) and the updraught's freezing range (C14), K.
const T_BF: f64 = 268.16;
const T_ICE: f64 = 235.16;
/// The downdraught (C7): its mass flux at the level of free sinking over the cloud base's, and its entrainment = detrainment, 1/m.
const ETA_DOWN: f64 = 0.3;
const EPS_DOWN: f64 = 2.0e-4;
/// Evaporation of the convective rain under the cloud base (C12): the share of the cell it falls in, the humidity it stops at over water and
/// over land, and Kessler's constants.
pub(super) const C_CONV: f64 = 0.05;
pub(super) const RH_CR_SEA: f64 = 0.9;
pub(super) const RH_CR_LAND: f64 = 0.7;
pub(super) const K_A1: f64 = 5.44e-4;
pub(super) const K_A2: f64 = 5.09e-3;
pub(super) const K_A3: f64 = 0.5777;
/// Melting of the falling snow (C17), s.
pub(super) const TAU_MELT_M: f64 = 11_800.0;
/// The closure's time bounds, s (C10).
const TAU_MIN: f64 = 720.0;
const TAU_MAX: f64 = 10_800.0;
/// The most of a layer's mass the scheme may move through an interface in one call (judgment: half).
const CFL_SHARE: f64 = 0.5;

/// The grid's grey-zone factor on the closure's time (C10).
pub fn alpha_x(dx: f64) -> f64 {
    if dx >= 8.0e3 {
        1.0 + 1.66 * dx / 125.0e3
    } else {
        let l = log(1.0e4 / dx);
        1.0 + l * l
    }
}

/// What one column's convection did (for the books and the diagnostics).
#[derive(Clone, Copy, Debug, Default)]
pub struct ConvOut {
    /// 0 none, 1 shallow, 2 deep.
    pub kind: u8,
    /// Cloud base mass flux, kg/m2/s; rain and snow made in the updraught, kg/m2/s; evaporated on the way down, kg/m2/s; reaching the ground, kg/m2/s.
    pub m_base: f64,
    pub made: f64,
    pub evap: f64,
    pub rain: f64,
    pub snow: f64,
    /// The closure's time, s, the cloud's base and top layers.
    pub tau: f64,
    pub kb: usize,
    pub kt: usize,
    /// (ninth pass, diagnostics) the deep closure's density-weighted CAPE, J/m2 (as the closure sums it), and its stability denominator.
    pub pcape: f64,
    pub den: f64,
}

impl Atmos {
    /// The mass-flux convection of the columns `lo..hi` over `dt` seconds.
    pub(super) fn mflux_range(&mut self, dt: f64, lo: usize, hi: usize) {
        let r = self.m.grid.reference.clone();
        for c in lo..hi {
            self.conv_base[c] = f64::INFINITY;
            let o = self.mflux_column(dt, c, &r);
            self.conv_kind[c] = o.kind as u8;
            if !self.diag_conv.is_empty() {
                let d = &mut self.diag_conv[super::phys::DIAG_CONV * c..super::phys::DIAG_CONV * (c + 1)];
                d[0] += o.made * dt;
                match o.kind {
                    2 => d[2] += 1.0,
                    1 => d[3] += 1.0,
                    _ => d[4] += 1.0,
                }
                d[5] += o.m_base;
                d[6] += o.evap * dt;
                // (with the fall, the microphysics counts what reaches the ground)
                if !self.conv_fall {
                    d[7] += (o.rain + o.snow) * dt;
                }
            }
        }
    }

    /// One column's convection; returns what it did.
    pub fn mflux_column(&mut self, dt: f64, c: usize, r: &Reference) -> ConvOut {
        let mut out = ConvOut::default();
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let kg = self.m.grid.kg[c];
        if kg + 3 >= nz {
            return out;
        }
        let g = self.world.g;
        let gnd = self.m.grid.ground[c];
        let land = self.s.kind[c] == Kind::Land;
        // ---- the environment ----
        let mut zc = [0.0f64; NZ_MAX];
        let mut zi = [0.0f64; NZ_MAX + 1];
        let mut m = [0.0f64; NZ_MAX];
        let mut s = [0.0f64; NZ_MAX];
        let mut qt = [0.0f64; NZ_MAX];
        let mut t = [0.0f64; NZ_MAX];
        let mut qv = [0.0f64; NZ_MAX];
        let mut tv = [0.0f64; NZ_MAX];
        let mut qs = [0.0f64; NZ_MAX];
        let mut rh = [0.0f64; NZ_MAX];
        let mut h = [0.0f64; NZ_MAX];
        let mut p = [0.0f64; NZ_MAX];
        let mut pf = [0.0f64; NZ_MAX + 1];
        for k in kg..nz {
            let idx = k * nc + c;
            zi[k] = r.zf[k].max(gnd);
            zc[k] = 0.5 * (zi[k] + r.zf[k + 1]);
            m[k] = r.rho[k] * self.m.grid.a[idx];
            p[k] = r.p[k];
            let st = adjust(&self.sat, self.m.thil[idx] * r.pi[k], self.m.qt[idx], r.p[k], self.m.rh_crit);
            t[k] = st.t;
            qv[k] = st.qv;
            qt[k] = self.m.qt[idx];
            s[k] = CP_D * r.pi[k] * self.m.thil[idx] + g * zc[k];
            tv[k] = st.t * (1.0 + (1.0 / EPS - 1.0) * st.qv - st.ql - st.qi);
            qs[k] = self.sat.q_sat(st.t, r.p[k]);
            rh[k] = (st.qv / qs[k]).min(1.0);
            h[k] = CP_D * st.t + g * zc[k] + L_V * st.qv;
        }
        zi[nz] = r.zf[nz];
        for k in kg..=nz {
            pf[k] = self.p_at(zi[k]);
        }
        let p_g = pf[kg];
        // ---- the source and its excess ----
        let mut ksrc = kg;
        while ksrc + 1 < nz && p_g - p[ksrc + 1] < SRC_DP * r.p_surface {
            ksrc += 1;
        }
        let (mut ms, mut ss, mut qq) = (0.0, 0.0, 0.0);
        for k in kg..=ksrc {
            ms += m[k];
            ss += m[k] * (s[k] - g * zc[k]);
            qq += m[k] * qt[k];
        }
        let rho0 = r.rho[kg];
        let (shf, ef) = (self.sh_flux[c].max(0.0), self.evap_rate[c].max(0.0));
        let ustar = 0.1;
        let buoy = 1.5 * g * zc[kg] * 0.4 / (rho0 * t[kg]) * (shf / CP_D + 0.61 * t[kg] * ef);
        let wstar = 1.2 * libm::cbrt(ustar * ustar * ustar + buoy.max(0.0));
        let d_t = (1.5 * shf / (rho0 * CP_D * wstar)).clamp(DT_MIN, DT_MAX);
        let d_q = (1.5 * ef / (rho0 * wstar)).clamp(DQ_MIN, DQ_MAX);
        // the parcel leaves the top of the source layer: its static energy is the source's at that height, plus the excess
        let s_p0 = ss / ms + g * zc[ksrc] + CP_D * d_t;
        let q_p0 = qq / ms + d_q;
        // ---- the dry ascent to the condensation level ----
        let mut kb = 0;
        for k in ksrc + 1..nz {
            if p_g - p[k] > 0.5 * r.p_surface {
                break;
            }
            let pm = adjust(&self.sat, (s_p0 - g * zc[k]) / CP_D, q_p0, p[k], 1.0);
            if pm.ql + pm.qi > 0.0 {
                kb = k;
                break;
            }
        }
        if kb == 0 {
            return out;
        }
        // ---- the updraught: deep first, shallow if it stays thin ----
        let l_min = if land { L_MIN_LAND } else { L_MIN_SEA };
        let qs_base = qs[kb];
        let plume = |f_eps: f64, shallow: bool, sp: &mut [f64; NZ_MAX], qp: &mut [f64; NZ_MAX], mu: &mut [f64; NZ_MAX + 1], gn: &mut [[f64; 2]; NZ_MAX], bu: &mut [f64; NZ_MAX], lp: &mut [f64; NZ_MAX], wk: &mut [f64; NZ_MAX], dtr: &mut [f64; NZ_MAX]| -> usize {
            // mu[k+1]: the unit mass flux leaving layer k through its top; sp, qp: the plume in layer k (what leaves through its top)
            let (mut s_u, mut q_u) = (s_p0, q_p0);
            let mut ke = 0.5 * W_BASE * W_BASE;
            let mut mflux = 1.0;
            let mut top = 0;
            let mut buoyant_below = true;
            for k in kb..nz {
                let dz = if k == kb { zc[k] - zi[k] } else { zc[k] - zc[k - 1] };
                let fscale = { let x = qs[k] / qs_base; x * x * x };
                let eps = if buoyant_below { EPS_UP * f_eps * (1.3 - rh[k]).max(0.0) * fscale } else { 0.0 };
                let delta = if shallow { eps * (1.6 - rh[k]) } else { DELTA_UP * (1.6 - rh[k]) };
                let e_m = eps * mflux * dz;
                let d_m = (delta * mflux * dz).min(mflux + e_m);
                // mix the entrained air in
                s_u = (mflux * s_u + e_m * s[k]) / (mflux + e_m);
                q_u = (mflux * q_u + e_m * qt[k]) / (mflux + e_m);
                let mut st = adjust(&self.sat, (s_u - g * zc[k]) / CP_D, q_u, p[k], 1.0);
                // rain and snow (C11, C18)
                let mut lw = st.ql + st.qi;
                let cold = st.t < T_TRIPLE;
                let w = sqrt(2.0 * ke).clamp(0.1, 15.0);
                let (mut g_l, mut g_i) = (0.0, 0.0);
                if lw > l_min {
                    let alpha = ((st.t - T_ICE) / (T_TRIPLE - T_ICE)).clamp(0.0, 1.0);
                    let alpha = alpha * alpha;
                    let cbf = if st.t < T_BF { 1.0 + 0.5 * sqrt((T_BF - st.t).min(T_BF - T_ICE)) } else { 1.0 };
                    let c0 = C00 * (1.0 + 0.3 * alpha) * cbf;
                    let lc = L_CRIT / cbf;
                    let frac = 1.0 - exp(-c0 * dz / (0.75 * w) * (1.0 - exp(-(lw / lc) * (lw / lc))));
                    g_l = frac * st.ql;
                    g_i = frac * st.qi;
                    q_u -= g_l + g_i;
                    // what leaves as precipitation takes its condensate's latent heat out of the plume's ice-liquid static energy
                    if !cold {
                        s_u += L_V * g_l + L_S * g_i;
                    } else {
                        s_u += L_S * (g_l + g_i);
                    }
                    st = adjust(&self.sat, (s_u - g * zc[k]) / CP_D, q_u, p[k], 1.0);
                    lw = st.ql + st.qi;
                }
                let tv_u = st.t * (1.0 + (1.0 / EPS - 1.0) * st.qv - lw);
                let b = g * (tv_u - tv[k]) / tv[k];
                // kinetic energy (C5), the drag implicit
                let mix = if eps > 0.0 { eps } else { delta };
                let ke_new = (ke + dz * b / (KE_F * (1.0 + KE_GAMMA))) / (1.0 + dz * (1.0 + KE_BCD) * 2.0 * mix / KE_F);
                if ke_new <= 0.0 {
                    break;
                }
                let mut m_out = mflux + e_m - d_m;
                // organized detrainment where the plume slows (C6)
                if ke_new < ke {
                    m_out = m_out.min(mflux * sqrt(ke_new / ke) * (1.6 - rh[k]));
                }
                m_out = m_out.max(0.0);
                sp[k] = s_u;
                qp[k] = q_u;
                gn[k] = [g_l * (mflux + e_m), g_i * (mflux + e_m)];
                if cold {
                    gn[k] = [0.0, (g_l + g_i) * (mflux + e_m)];
                }
                bu[k] = b;
                lp[k] = lw;
                wk[k] = sqrt(2.0 * ke_new);
                dtr[k] = mflux + e_m - m_out;
                mu[k + 1] = m_out;
                buoyant_below = b > 0.0;
                ke = ke_new;
                mflux = m_out;
                top = k;
                if m_out <= 1e-6 {
                    break;
                }
            }
            // what still rises out of the top layer detrains there
            if top >= kb {
                dtr[top] += mu[top + 1];
                mu[top + 1] = 0.0;
            }
            top
        };
        let mut sp = [0.0f64; NZ_MAX];
        let mut qp = [0.0f64; NZ_MAX];
        let mut mu = [0.0f64; NZ_MAX + 1];
        let mut gn = [[0.0f64; 2]; NZ_MAX];
        let mut bu = [0.0f64; NZ_MAX];
        let mut lp = [0.0f64; NZ_MAX];
        let mut wk = [0.0f64; NZ_MAX];
        let mut dtr = [0.0f64; NZ_MAX];
        let mut kt = plume(1.0, false, &mut sp, &mut qp, &mut mu, &mut gn, &mut bu, &mut lp, &mut wk, &mut dtr);
        if kt < kb {
            return out;
        }
        let deep = pf[kb] - pf[kt + 1] > DEEP_DP * r.p_surface;
        if !deep {
            sp = [0.0; NZ_MAX];
            qp = [0.0; NZ_MAX];
            mu = [0.0; NZ_MAX + 1];
            gn = [[0.0; 2]; NZ_MAX];
            bu = [0.0; NZ_MAX];
            lp = [0.0; NZ_MAX];
            wk = [0.0; NZ_MAX];
            dtr = [0.0; NZ_MAX];
            kt = plume(F_EPS_SHALLOW, true, &mut sp, &mut qp, &mut mu, &mut gn, &mut bu, &mut lp, &mut wk, &mut dtr);
            if kt < kb {
                return out;
            }
        }
        // the unit mass flux under the cloud base: linear in pressure from nothing at the ground to one at the base (C15), carrying the parcel
        mu[kb] = 1.0;
        for k in kg + 1..kb {
            mu[k] = ((p_g - pf[k]) / (p_g - pf[kb])).clamp(0.0, 1.0);
        }
        for k in kg..kb {
            sp[k] = s_p0;
            qp[k] = q_p0;
        }
        // ---- the closure ----
        let (m_base, tau) = if deep {
            let (mut pcape, mut den, mut hh, mut ww, mut nw) = (0.0, 0.0, 0.0, 0.0, 0.0);
            // (ninth pass, `cape_lnb`) the closure's integrals up to the plume's level of neutral buoyancy (the last layer it is buoyant in), not into
            // the layers it overshoots: see `Atmos::cape_lnb`
            let k_end = if self.cape_lnb { (kb..=kt).rev().find(|&k| bu[k] > 0.0).unwrap_or(kt) } else { kt };
            for k in kb..=k_end {
                pcape += g * m[k] * (bu[k] / g - lp[k]);
                let (ka, kb2) = (k.saturating_sub(1).max(kg), (k + 1).min(nz - 1));
                let dtv = (tv[kb2] - tv[ka]) / (zc[kb2] - zc[ka]);
                let mu_mid = 0.5 * (mu[k] + mu[k + 1]);
                den += mu_mid * g / tv[k] * (dtv + g / CP_D) * (zi[k + 1] - zi[k]);
                hh += zi[k + 1] - zi[k];
                ww += wk[k];
                nw += 1.0;
            }
            let tau = (hh / (ww / nw).max(0.1) * alpha_x(self.spec.dx) * self.conv_ax).clamp(TAU_MIN, TAU_MAX * self.conv_ax.max(1.0));
            out.pcape = pcape;
            out.den = den;
            if pcape <= 0.0 || den <= 0.0 {
                return out;
            }
            (pcape / tau / den, tau)
        } else {
            // the plume's moist static energy at its base: its liquid-ice static energy plus the latent heat of all its water (its cloud's too)
            let hu = sp[kb] + L_V * qp[kb];
            let dh = (hu - h[kb]).max(0.75 * CP_D);
            ((shf + L_V * ef) / dh, 0.0)
        };
        let mut mb = m_base.max(0.0);
        // keep every interface's flux under a share of the thinner layer's mass per call
        for k in kg + 1..=kt {
            let cap = CFL_SHARE * m[k - 1].min(m[k]) / dt;
            if mu[k] * mb > cap {
                mb = cap / mu[k];
            }
        }
        if mb <= 0.0 {
            return out;
        }
        out.kind = if deep { 2 } else { 1 };
        self.conv_base[c] = zi[kb];
        out.m_base = mb;
        out.tau = tau;
        out.kb = kb;
        out.kt = kt;
        // ---- the downdraught (deep only) and the rain's fall ----
        let mut md = [0.0f64; NZ_MAX + 1]; // downward mass flux through the bottom of layer k (negative)
        let mut sd = [0.0f64; NZ_MAX];
        let mut qd = [0.0f64; NZ_MAX];
        // kg/m2/s of rain and of snow evaporated into layer k (the downdraught's into the layer it is in: its fluxes carry it on)
        let mut evap = [0.0f64; NZ_MAX];
        let mut evap_s = [0.0f64; NZ_MAX];
        let mut melt = [0.0f64; NZ_MAX];
        let made: f64 = (kb..=kt).map(|k| (gn[k][0] + gn[k][1]) * mb).sum();
        let lfs = if deep && made > 0.0 { (kb + 1..=kt).min_by(|&a, &b| h[a].partial_cmp(&h[b]).unwrap()).unwrap_or(kb) } else { 0 };
        let (mut pr, mut ps) = (0.0f64, 0.0f64);
        // (seventh pass) the rain and snow left in each layer where they formed, kg/m2/s, less what the downdraught takes from the fall through it:
        // handed to the falling convective precipitation (`Model::qrc`, `qsc`), which falls, melts and evaporates in the microphysics
        let fall = self.conv_fall;
        let mut inj_r = [0.0f64; NZ_MAX];
        let mut inj_s = [0.0f64; NZ_MAX];
        let mut d_mass = 0.0f64;
        let (mut s_d, mut q_d) = (0.0, 0.0);
        let mut down_on = false;
        for k in (kg..=kt).rev() {
            pr += gn[k][0] * mb;
            ps += gn[k][1] * mb;
            inj_r[k] += gn[k][0] * mb;
            inj_s[k] += gn[k][1] * mb;
            // melting where the air is over freezing (C17; with the fall, the microphysics melts it where it falls)
            if !fall && ps > 0.0 && t[k] > T_TRIPLE {
                let tau_m = TAU_MELT_M / (1.0 + 0.5 * (t[k] - T_TRIPLE));
                let mlt = ps.min(m[k] * CP_D * (t[k] - T_TRIPLE) / (L_F * tau_m));
                ps -= mlt;
                pr += mlt;
                melt[k] = mlt;
            }
            // the downdraught starts at the level of free sinking: half the updraught's air, half the air around it
            if deep && k == lfs && pr + ps > 0.0 {
                d_mass = ETA_DOWN * self.conv_dd * mb;
                s_d = 0.5 * (sp[k] + s[k]);
                q_d = 0.5 * (qp[k] + qt[k]);
                down_on = true;
            } else if down_on {
                let dz = zc[k + 1] - zc[k];
                let e_m = EPS_DOWN * d_mass * dz;
                s_d = (d_mass * s_d + e_m * s[k]) / (d_mass + e_m);
                q_d = (d_mass * q_d + e_m * qt[k]) / (d_mass + e_m);
            }
            if down_on {
                // kept saturated by the rain it evaporates (all its cloud water evaporated too: its total water is its vapour)
                let til = (s_d - g * zc[k]) / CP_D;
                let qsd = self.sat.q_sat(til, p[k]);
                let need = (qsd - q_d) / (1.0 + L_V * L_V * qsd / (CP_D * R_V * til * til));
                let e = (need.max(0.0) * d_mass).min(pr + ps);
                if e > 0.0 {
                    let er = e * pr / (pr + ps);
                    let es = e - er;
                    // the fall through this layer is what formed above it: each layer's part loses the same share
                    let (fr, fs) = (if pr > 0.0 { (pr - er) / pr } else { 1.0 }, if ps > 0.0 { (ps - es) / ps } else { 1.0 });
                    for j in k..=kt {
                        inj_r[j] *= fr;
                        inj_s[j] *= fs;
                    }
                    pr -= er;
                    ps -= es;
                    q_d += e / d_mass;
                    s_d -= (L_V * er + L_S * es) / d_mass;
                    evap_s[k] += es;
                }
                let st = adjust(&self.sat, (s_d - g * zc[k]) / CP_D, q_d, p[k], 1.0);
                let tv_d = st.t * (1.0 + (1.0 / EPS - 1.0) * st.qv - st.ql - st.qi);
                if tv_d >= tv[k] || k == kg {
                    // it stops sinking (or meets the ground): it detrains here
                    down_on = false;
                } else {
                    md[k] = -d_mass;
                    sd[k] = s_d;
                    qd[k] = q_d;
                }
                evap[k] += e;
            }
            // under the cloud base: the rain falling in its 5 % of the cell evaporates (C12; with the fall, where it falls: `phys::conv_fall_column`)
            if !fall && k < kb && pr + ps > 0.0 {
                let rhc = if land { RH_CR_LAND } else { RH_CR_SEA };
                let def = rhc * qs[k] - qv[k];
                if def > 0.0 {
                    let flux = (pr + ps) / C_CONV * sqrt(p[k] / r.p_surface) / K_A2;
                    let rate = C_CONV * K_A1 * def * libm::pow(flux, K_A3);
                    let lim = def / (1.0 + L_V * L_V * qs[k] / (CP_D * R_V * t[k] * t[k])) * m[k] / dt;
                    let e = (rate * m[k]).min(lim).min(pr + ps);
                    let er = e * pr / (pr + ps);
                    pr -= er;
                    ps -= e - er;
                    evap[k] += e;
                    evap_s[k] += e - er;
                }
            }
        }
        // the downdraught's flux under the cloud base dies out linearly toward the ground: what it brought is detrained in the lowest layer
        // (eleventh pass, `knob("ddl")`, off: the comment's linear decay, which the code never had: the flux kept its full value down to the lowest layer
        // and all it brought was put in that one layer)
        if self.conv_dd_lin && kb > kg {
            for j in kg + 1..=kb {
                md[j] *= ((zi[j] - zi[kg]) / (zi[kb] - zi[kg]).max(1.0)).clamp(0.0, 1.0);
            }
        }
        md[kg] = 0.0;
        // ---- (twelfth pass, `knob("cmt")`) the convective momentum transport, IFS Cy47r1 6.8 ----
        // The updraught's wind under the cloud base is the departure level's (the source layers' mass-weighted mean: "the value at cloud base is set to the
        // environmental value at the departure level"), from there it mixes in the environment's wind with the entrainment and leaves it unchanged by the
        // detrainment (lambda 0, eq. 6.52 for all types since Cy40r3), the flux below the cloud base falls linearly to nothing at the ground (`mu`), the
        // updraught's wind is cut by `upert` (eq. 6.53), and the compensating motion carries the environment's wind the other way, as for `s`. Judgment: the
        // downdraught carries the environment's wind (the IFS's is the average of the updraught's and the large-scale's at the level of free sinking); the
        // kinetic energy the transport dissipates (IFS 6.8's heating) is not put back as heat (the books count none).
        if self.conv_cmt > 0.0 {
            let mut uc = [0.0f64; NZ_MAX];
            let mut vc = [0.0f64; NZ_MAX];
            for k in kg..nz {
                let idx = k * nc + c;
                let (w, s_) = (self.m.grid.iw[c] as usize, self.m.grid.is_[c] as usize);
                let (uw, ue) = (self.m.u[k * nc + w], self.m.u[idx]);
                let (vs, vn) = (self.m.v[k * nc + s_], self.m.v[idx]);
                let (aw, ae) = (self.m.grid.au[k * nc + w] > 0.0, self.m.grid.au[idx] > 0.0);
                let (as_, an) = (self.m.grid.av[k * nc + s_] > 0.0, self.m.grid.av[idx] > 0.0);
                uc[k] = match (aw, ae) {
                    (true, true) => 0.5 * (uw + ue),
                    (true, false) => uw,
                    (false, true) => ue,
                    _ => 0.0,
                };
                vc[k] = match (as_, an) {
                    (true, true) => 0.5 * (vs + vn),
                    (true, false) => vs,
                    (false, true) => vn,
                    _ => 0.0,
                };
            }
            let (mut mm, mut uu, mut vv) = (0.0, 0.0, 0.0);
            for k in kg..=ksrc {
                mm += m[k];
                uu += m[k] * uc[k];
                vv += m[k] * vc[k];
            }
            let (mut u_u, mut v_u) = (uu / mm, vv / mm);
            let upert = self.conv_cmt;
            let cut = |x: f64| x - x.abs().min(upert) * x.signum();
            let mut up_u = [0.0f64; NZ_MAX];
            let mut up_v = [0.0f64; NZ_MAX];
            for k in kg..kb {
                up_u[k] = u_u;
                up_v[k] = v_u;
            }
            for k in kb..=kt {
                let e_m = (mu[k + 1] - mu[k] + dtr[k]).max(0.0);
                let tot = mu[k] + e_m;
                if tot > 0.0 {
                    u_u = (mu[k] * u_u + e_m * uc[k]) / tot;
                    v_u = (mu[k] * v_u + e_m * vc[k]) / tot;
                }
                up_u[k] = u_u;
                up_v[k] = v_u;
            }
            let mut fu = [0.0f64; NZ_MAX + 1];
            let mut fv = [0.0f64; NZ_MAX + 1];
            for j in kg + 1..=kt {
                let mu_j = mu[j] * mb;
                let net = mu_j + md[j];
                let (ue, ve) = if net > 0.0 { (uc[j], vc[j]) } else { (uc[j - 1], vc[j - 1]) };
                fu[j] = mu_j * (cut(up_u[j - 1]) - ue);
                fv[j] = mu_j * (cut(up_v[j - 1]) - ve);
            }
            for k in kg..=kt {
                self.cmt_du[k * nc + c] = dt * (fu[k] - fu[k + 1]) / m[k];
                self.cmt_dv[k * nc + c] = dt * (fv[k] - fv[k + 1]) / m[k];
            }
        }
        // ---- the environment's change: the flux form (C1) ----
        let mut fs = [0.0f64; NZ_MAX + 1];
        let mut fq = [0.0f64; NZ_MAX + 1];
        for j in kg + 1..=kt {
            let mu_j = mu[j] * mb;
            let md_j = md[j];
            let net = mu_j + md_j;
            let (s_env, q_env) = if net > 0.0 { (s[j], qt[j]) } else { (s[j - 1], qt[j - 1]) };
            // the updraught's air through the interface is what left the layer below; the downdraught's what leaves the layer above through its bottom
            fs[j] = mu_j * sp[j - 1] + md_j * sd[j] - net * s_env;
            fq[j] = mu_j * qp[j - 1] + md_j * qd[j] - net * q_env;
        }
        for k in kg..=kt {
            let idx = k * nc + c;
            let ds = (fs[k] - fs[k + 1]) / m[k];
            let dq = (fq[k] - fq[k + 1]) / m[k];
            // what evaporated back (rain at L_v, snow at L_s) and what melted
            // the rain and snow the updraught made in this layer leave the layer's water, their latent heat left in its ice-liquid static energy
            let (g_r, g_s) = (gn[k][0] * mb, gn[k][1] * mb);
            let ds_e = (L_V * g_r + L_S * g_s - L_V * (evap[k] - evap_s[k]) - L_S * evap_s[k] - L_F * melt[k]) / m[k];
            let s_new = s[k] + dt * (ds + ds_e);
            let q_new = (qt[k] + dt * (dq - (g_r + g_s) / m[k] + evap[k] / m[k])).max(0.0);
            self.m.thil[idx] = (s_new - g * zc[k]) / (CP_D * r.pi[k]);
            self.m.qt[idx] = q_new;
            // the anvil (IFS Cy47r1 ch. 7, eqs. 7.22-7.23): in air under freezing the condensate the updraught detrains here, D l_up, is the anvil's ice, taken
            // out of the layer's water (its latent heat of sublimation left in the ice-liquid temperature, as for any condensate that leaves `qt`), and the
            // anvil's cover grows by the detrained mass's share of the layer, on the uncovered part
            // (the same in warm air for the liquid the updraught detrains, `Model::qw`, at the latent heat of vaporization: all types of convection, 7.22)
            if k >= kb && dtr[k] > 0.0 {
                let dl = (dtr[k] * mb * lp[k] * dt).min(self.m.qt[idx] * m[k]);
                if dl > 0.0 {
                    self.m.qt[idx] -= dl / m[k];
                    if t[k] < T_TRIPLE {
                        self.m.thil[idx] += L_S * dl / (m[k] * CP_D * r.pi[k]);
                        self.m.qa[idx] += dl / m[k];
                    } else {
                        self.m.thil[idx] += L_V * dl / (m[k] * CP_D * r.pi[k]);
                        self.m.qw[idx] += dl / m[k];
                    }
                    let a0 = self.m.ca[idx];
                    self.m.ca[idx] = (a0 + (1.0 - a0) * (dtr[k] * mb * dt / m[k])).min(1.0);
                    // (eighth pass) the anvil's book: what is detrained, kg/m2
                    if !self.anvil_book.is_empty() {
                        self.anvil_book[super::phys::ANVIL_BOOK * c] += dl;
                    }
                }
            }
        }
        out.made = made;
        out.evap = (kg..=kt).map(|k| evap[k]).sum();
        out.rain = pr;
        out.snow = ps;
        if fall {
            for k in kg..=kt {
                let idx = k * nc + c;
                self.m.qrc[idx] += inj_r[k] * dt / m[k];
                self.m.qsc[idx] += inj_s[k] * dt / m[k];
            }
        } else {
            self.conv_rain[c] += pr * dt;
            self.conv_snow[c] += ps * dt;
        }
        out
    }
}
