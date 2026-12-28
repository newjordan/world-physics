//! The weather's physics, called every `phys_dt` seconds after the dynamics:
//! radiation, the ground's heat and water, turbulence, cloud and rain, and the
//! nudging of the fringe to the large-scale air.

use super::par::{self, Cells, SelfPtr};
use super::radiation::{self, ColIn, RadOut, NZ_MAX};
use super::sim::{Atmos, Budget, RHO_FALL_REF};
use super::surface::Kind;
use super::thermo::*;
use libm::{exp, log, pow, sqrt};

const VON_KARMAN: f64 = 0.40;
/// Charnock's constant for the sea's roughness, z0 = a u*^2 / g (judgment: 0.011, the usual open-ocean value, not read here).
const CHARNOCK: f64 = 0.011;
/// The lowest wind a gust leaves over open ground, m/s (judgment).
const GUST: f64 = 1.0;
/// Sea water's saturation vapour pressure is this much of fresh water's (judgment: 0.98 for salinity 35).
const SALINITY_FACTOR: f64 = 0.98;
/// Autoconversion of cloud to rain, 1/s (WRF Kessler c1 = 0.001) and its threshold as cloud water per cubic metre of
/// air, kg/m3 (WRF c2 = 0.001 kg/kg, 1.2 g/m3 at 1.2 kg/m3 of air; judgment: held in density, not mixing ratio, because the
/// world's air is 2.4 times denser, and lowered to 0.5 g/m3 because a coarse cell's mean cloud water is less than the
/// water of the clouds in it).
const AUTO_RATE: f64 = 1.0e-3;
const AUTO_LWC: f64 = 0.5e-3;
/// Accretion of cloud by falling rain and snow: rate 2.2 (kg/kg)^-0.875 per s (WRF Kessler c3), exponent 0.875 (c4).
const ACCR_RATE: f64 = 2.2;
const ACCR_EXP: f64 = 0.875;
/// Snow falls at this speed, m/s, scaled like rain: aggregates fall at about 1 m/s almost whatever their size (Locatelli & Hobbs 1974, table 1:
/// unrimed dendrite aggregates V = 0.8 D^0.16 m/s, D in mm; graupel 1-2.7 m/s; `source notes: atmos3-orographic.md`).
const SNOW_FALL: f64 = 1.0;
/// Melting of snow in air above freezing and freezing of rain in air well under it, seconds (judgment).
const TAU_MELT: f64 = 120.0;
const TAU_FREEZE: f64 = 600.0;
const T_FREEZE_RAIN: f64 = T_TRIPLE - 3.0;
/// The excess of warmth a parcel of the lowest layer is given for the convection test, K, and the time the overturning takes
/// (judgment: half a kelvin, the buoyancy a ground-heated parcel keeps over its surroundings; half an hour).
const PARCEL_EXCESS: f64 = 0.5;
const TAU_CONV: f64 = 1800.0;
/// The simplified Betts-Miller scheme's relaxation time, s, and the relative humidity of its reference profile: Frierson 2007, section 3a ("tau_SBM
/// = 2 h and RH_SBM = 0.7"; `source notes: atmos4-sbm.md`; judgment: the parameters were chosen for Earth's climate).
pub(super) const SBM_TAU: f64 = 7200.0;
pub(super) const SBM_RH: f64 = 0.7;
/// The time the map's mean sounding is held to the large-scale air's over (judgment: a day, in Earth's seconds) and the largest large-scale
/// vertical motion that holding stands for, m/s (judgment: a tropical convergence zone's 0.05 m/s peak).
const TAU_SOUNDING: f64 = 86_400.0;
const W_WTG_MAX: f64 = 0.05;
/// (ninth pass) The damped gravity wave's (weak pressure gradient's) Rayleigh rate, 1/s: Romps 2012 (JAS 69, 2846), "a diagnosed Rayleigh damping
/// timescale 1/alpha of about 10 hours", alpha = 2.8e-5 s-1 "diagnosed from the bowling-alley simulation" (`source notes: atmos9-sources.md` R1).
pub const DGW_ALPHA: f64 = 2.8e-5;
/// (ninth pass) The largest |w| the column's own coupling may give it, m/s (judgment: the weak-temperature-gradient motion's cap, `W_WTG_MAX`).
const W_DGW_MAX: f64 = W_WTG_MAX;
/// (sixth pass, diagnostics) numbers kept per column: the column's ice-liquid enthalpy (J/m2), its vapour and cloud (kg/m2), its rain and snow aloft
/// (kg/m2), each changed by the eight stages of `diag_low`; and the convection's own: rain made (kg/m2), its stratiform part (cloud detrained, kg/m2),
/// physics calls with deep, shallow and no convection, the cloud-base mass flux summed (kg/m2/s per call), the convective rain evaporated (kg/m2).
pub const DIAG_COL: usize = 24;
pub const DIAG_CONV: usize = 8;
/// (eighth pass) Numbers per column of `Atmos::anvil_book`, kg/m2 since switched on: 0 detrained, 1 eroded (E2), 2 evaporated as the air warms (E1) and
/// vanished traces, 3 sublimated (the subliming ice, `anvil_sub`), 4 made rain and snow (7.50, 7.56), 5 settled out of the anvil into warm air (as
/// snow); 6 the cover-time, the sum over layers of the cover times seconds.
pub const ANVIL_BOOK: usize = 7;
/// (eighth pass) The thermal conductivity of air, W/m/K, K_AIR0 + K_AIR1 T_c (the Engineering ToolBox's table, KA1 in `atmos8-sources.md`: the line
/// through its 0 and -50 C rows), and the diffusivity of vapour in air, CHI_P / p m2/s with p in Pa (IFS Cy47r1, the text of eq. 7.36).
const K_AIR0: f64 = 24.36e-3;
/// (eighth pass) The falling precipitation's least share of a cell (IFS Cy47r1 7.2.4 j: "a minimum precipitation coverage of 10%"), and the
/// mark for no share (`Atmos::strat_pf` off).
const PF_MIN: f64 = 0.1;
const PF_NONE: f64 = -1.0;
const K_AIR1: f64 = 7.9e-5;
const CHI_P: f64 = 2.21;
/// (eighth pass) The factor i = 0.04 of PC2's subliming ice's vapour width b_i (the PC2 documentation, CF1). PC2's overhang takes no shear term here:
/// its documentation flags the constant w (1.5e-4 1/s) as inconsistent and offers the overhang without it, and with it the realm's anvil spread to
/// full cover at 7 km within three days (`debug_energy_book`, run p8: cover 1.00, LW cloud effect +63.5 W/m2).
const PC2_I: f64 = 0.04;

/// (seventh pass) The fall speed of the convection's rain, m/s: the resolved rain's law (`microphysics_range`) at the rain's content in its shaft, the
/// 5 % of the cell the convective rain falls in (C12's C_conv; judgment: the shaft's content sets the drops' size), `sc` the air's density and
/// gravity's scaling.
fn conv_rain_speed(rho: f64, qrc: f64, sc: f64) -> f64 {
    let rc = 1e-3 * rho * qrc / super::mflux::C_CONV;
    if rc > 0.0 { (36.34 * pow(rc, 0.1364) * sc).min(15.0) } else { 0.0 }
}

/// (eighth pass) The anvil's ice: its particles' fall speed and its sublimation, from measured ice (`source notes: atmos8-sources.md`).
/// Heymsfield & Westbrook 2010 (IF1): the modified Best number X* = (rho / eta^2) 8 m g / (pi Ar^0.5), Re = (d0^2 / 4) [(1 + 4 sqrt(X*) /
/// (d0^2 sqrt(C0)))^0.5 - 1]^2 with C0 = 0.35, d0 = 8.0, and v = eta Re / (D rho): the world's own pull, air density and viscosity enter as they are.
const HW_C0: f64 = 0.35;
const HW_D0: f64 = 8.0;
/// The ice's density, kg/m3 (IFS Cy47r1 table 8.5: 920), for the solid sphere a small particle's mass may not exceed and the capacitance's sphere.
const RHO_ICE: f64 = 920.0;
/// The ice's fall-speed table: temperatures from `ICE_T0` K in steps of `ICE_DT`, in-cloud ice from 10^`ICE_LQ0` kg/m3 in steps of `ICE_DLQ` decades.
pub(super) const ICE_NT: usize = 43;
pub(super) const ICE_NQ: usize = 31;
const ICE_T0: f64 = 190.0;
const ICE_DT: f64 = 2.0;
const ICE_LQ0: f64 = -8.0;
const ICE_DLQ: f64 = 0.2;

/// The ice particles of the measured cold clouds at `t` K (Heymsfield, Schmitt & Bansemer 2013, table 3, IF2; T in Celsius, D in cm, mass in g):
/// mass a D^b with a = 0.0081 e^(0.013 T), b = 2.31 + 0.0054 T; area ratio alpha D^beta with alpha = 0.25 e^(0.0161 T), beta = -0.25 + 0.0033 T
/// (T > -60 C: held at -60 C below it, judgment); the total number Nt = 3.304 e^(-0.04607 T) per litre (T > -60 C), 27 per litre colder.
/// Returns (a, b, alpha, beta, Nt per m3).
fn ice_habit(t: f64) -> (f64, f64, f64, f64, f64) {
    let tc = (t - 273.15).min(0.0);
    let tf = tc.max(-60.0);
    let nt = if tc > -60.0 { 3.304 * exp(-0.04607 * tc) } else { 27.0 } * 1000.0;
    (0.0081 * exp(0.013 * tf), 2.31 + 0.0054 * tf, 0.25 * exp(0.0161 * tf), -0.25 + 0.0033 * tf, nt)
}

/// One particle of maximum dimension `d` m: its mass, kg (the measured law, never over the solid sphere: judgment) and its fall speed, m/s (IF1) in air of
/// density `rho`, dynamic viscosity `eta`, pull `g`.
fn ice_particle(d: f64, hab: (f64, f64, f64, f64, f64), rho: f64, eta: f64, g: f64) -> (f64, f64) {
    let (a, b, al, be, _) = hab;
    let d_cm = d * 100.0;
    let m = (1e-3 * a * pow(d_cm, b)).min(RHO_ICE * std::f64::consts::PI / 6.0 * d * d * d);
    let ar = (al * pow(d_cm, be)).clamp(0.05, 1.0);
    let x = rho / (eta * eta) * 8.0 * m * g / (std::f64::consts::PI * sqrt(ar));
    let re = HW_D0 * HW_D0 / 4.0 * (sqrt(1.0 + 4.0 * sqrt(x) / (HW_D0 * HW_D0 * sqrt(HW_C0))) - 1.0).powi(2);
    (m, eta * re / (d * rho))
}

/// The ice's mass-weighted fall speed, m/s, and its particles' number times their mean capacitance per m3 of cloud, 1/m2, at `t` K and in-cloud ice `iwc`
/// kg/m3, in air of density `rho`: an exponential size distribution (judgment: the measured distributions' simplest form) of the measured number Nt whose
/// slope gives the ice content, the capacitance a sphere of the particle's mass, C = D_eq / 2 (IFS Cy47r1 eq. 7.38's).
pub(super) fn ice_fall_and_capacity(t: f64, iwc: f64, rho: f64, g: f64) -> (f64, f64) {
    let hab = ice_habit(t);
    let nt = hab.4;
    // the air's dynamic viscosity: Earth air's (COARE's) at the temperature (judgment: the world's nitrogen's taken as air's), independent of pressure
    let tc = t - 273.15;
    let eta = super::coare::visa_earth(tc) * (101_325.0 / (287.05 * t));
    const NB: usize = 60;
    let (d0, d1) = (5e-6f64, 2e-2f64);
    let r = pow(d1 / d0, 1.0 / NB as f64);
    let mut bins = [(0.0f64, 0.0f64, 0.0f64, 0.0f64); NB];
    for (i, bn) in bins.iter_mut().enumerate() {
        let lo = d0 * pow(r, i as f64);
        let hi = lo * r;
        let d = sqrt(lo * hi);
        let (m, v) = ice_particle(d, hab, rho, eta, g);
        *bn = (d, hi - lo, m, v);
    }
    let content = |lam: f64| -> f64 { bins.iter().map(|&(d, w, m, _)| nt * lam * exp(-lam * d) * m * w).sum::<f64>() };
    // the slope by bisection in its log: the content falls as the slope rises
    let (mut lo, mut hi) = (log(10.0), log(1e7));
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if content(exp(mid)) > iwc {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let lam = exp(0.5 * (lo + hi));
    let (mut mv, mut mm, mut nc) = (0.0, 0.0, 0.0);
    for &(d, w, m, v) in bins.iter() {
        let n = nt * lam * exp(-lam * d) * w;
        mv += n * m * v;
        mm += n * m;
        nc += n * 0.5 * pow(6.0 * m / (std::f64::consts::PI * RHO_ICE), 1.0 / 3.0);
    }
    (if mm > 0.0 { mv / mm } else { 0.0 }, nc)
}

impl Atmos {
    /// (eighth pass) Make the ice tables (`ice_vt` per layer, `ice_nc`) if they are not made: the fall speed and the particles' capacity of the measured
    /// ice (`ice_fall_and_capacity`) on a grid of temperature and in-cloud ice, in each layer's air.
    pub(super) fn ensure_ice_tables(&mut self) {
        if !self.ice_vt.is_empty() {
            return;
        }
        let nz = self.m.grid.nz;
        let g = self.world.g;
        let mut vt = vec![0.0; nz * ICE_NT * ICE_NQ];
        let mut nc = vec![0.0; ICE_NT * ICE_NQ];
        for it in 0..ICE_NT {
            let t = ICE_T0 + ICE_DT * it as f64;
            for iq in 0..ICE_NQ {
                let iwc = pow(10.0, ICE_LQ0 + ICE_DLQ * iq as f64);
                for k in 0..nz {
                    let (v, n) = ice_fall_and_capacity(t, iwc, self.m.grid.reference.rho[k], g);
                    vt[(k * ICE_NT + it) * ICE_NQ + iq] = v;
                    nc[it * ICE_NQ + iq] = n;
                }
            }
        }
        self.ice_vt = vt;
        self.ice_nc = nc;
    }

    /// (eighth pass) The ice's fall speed (m/s) in layer `k` and its particles' number times capacitance (1/m2) at `t` K and in-cloud ice `iwc` kg/m3,
    /// bilinear in the tables (held at their edges; the content in its log).
    pub(super) fn ice_lookup(&self, k: usize, t: f64, iwc: f64) -> (f64, f64) {
        let x = ((t - ICE_T0) / ICE_DT).clamp(0.0, (ICE_NT - 1) as f64 - 1e-9);
        let y = ((log(iwc.max(1e-12)) / std::f64::consts::LN_10 - ICE_LQ0) / ICE_DLQ).clamp(0.0, (ICE_NQ - 1) as f64 - 1e-9);
        let (i, j) = (x.floor() as usize, y.floor() as usize);
        let (fx, fy) = (x - i as f64, y - j as f64);
        let bil = |tab: &[f64], base: usize| -> f64 {
            let at = |ii: usize, jj: usize| tab[base + ii * ICE_NQ + jj];
            (at(i, j) * (1.0 - fx) + at(i + 1, j) * fx) * (1.0 - fy) + (at(i, j + 1) * (1.0 - fx) + at(i + 1, j + 1) * fx) * fy
        };
        (bil(&self.ice_vt, k * ICE_NT * ICE_NQ), bil(&self.ice_nc, 0))
    }
}

fn thomas(a: &mut [f64], b: &mut [f64], c: &mut [f64], d: &mut [f64], n: usize) {
    // a: sub, b: diag, c: super; solves in place into d
    for i in 1..n {
        let w = a[i] / b[i - 1];
        b[i] -= w * c[i - 1];
        d[i] -= w * d[i - 1];
    }
    d[n - 1] /= b[n - 1];
    for i in (0..n - 1).rev() {
        d[i] = (d[i] - c[i] * d[i + 1]) / b[i];
    }
}

impl Atmos {
    /// Advance the weather by `dt` seconds.
    pub fn step(&mut self, dt: f64) {
        let mut left = dt;
        let dmin = self.m.grid.dy.min(self.m.grid.dxr.iter().cloned().fold(f64::INFINITY, f64::min));
        let c_wave = self.m.wave_speed();
        while left > 1e-9 {
            let cu = self.m.courant().max(1e-9);
            self.m.last_courant = cu;
            let step = (0.4 / cu).min(0.5 * dmin / c_wave).min(left).min((self.spec.phys_dt - self.phys_acc_get()).max(1.0));
            let t_dyn = std::time::Instant::now();
            let snap = self.diag_snap();
            let h0 = self.m.dyn_heat;
            self.m.dynamics(step);
            self.acc.dyn_heat += self.m.dyn_heat - h0;
            self.diag_add(0, &snap);
            self.prof[0] += t_dyn.elapsed().as_secs_f64();
            self.time += step;
            left -= step;
            let acc = self.phys_acc_get() + step;
            self.phys_acc_set(acc);
            if acc >= self.spec.phys_dt - 1e-9 || left <= 1e-9 {
                self.physics(acc);
                self.phys_acc_set(0.0);
            }
        }
    }

    /// One call of all the physics over `dt` seconds.
    pub fn physics(&mut self, dt: f64) {
        let mut t = std::time::Instant::now();
        let mut lap = |prof: &mut [f64; 10], i: usize| {
            prof[i] += t.elapsed().as_secs_f64();
            t = std::time::Instant::now();
        };
        if !self.on_pull && self.on_ls_follow {
            self.update_ls_sea(dt);
        }
        if self.ls_bl_own && !self.on_pull {
            self.update_ls_bl(dt);
        }
        self.update_driver();
        lap(&mut self.prof, 1);
        if self.on_radiation && self.time - self.rad_at_get() >= self.spec.rad_dt {
            self.radiation();
        }
        lap(&mut self.prof, 2);
        let snap = self.diag_snap();
        self.apply_radiation(dt);
        self.diag_add(1, &snap);
        lap(&mut self.prof, 3);
        let snap = self.diag_snap();
        self.surface_and_turbulence(dt);
        self.diag_add(2, &snap);
        lap(&mut self.prof, 4);
        // (the convection's look at its surroundings uses the state the dynamics left, a mixing step stale: one saturation
        // adjustment of every cell here and one at the end of the next dynamics step is all the weather asks for)
        let snap = self.diag_snap();
        if self.on_convection {
            self.convection(dt);
        }
        self.diag_add(3, &snap);
        lap(&mut self.prof, 5);
        self.m.diagnose();
        lap(&mut self.prof, 6);
        let snap = self.diag_snap();
        if self.on_micro {
            self.microphysics(dt);
        }
        self.diag_add(4, &snap);
        lap(&mut self.prof, 7);
        if self.on_nudge {
            let snap = self.diag_snap();
            self.nudge(dt);
            self.diag_add(5, &snap);
            lap(&mut self.prof, 8);
            let snap = self.diag_snap();
            self.large_scale(dt);
            self.diag_add(6, &snap);
            lap(&mut self.prof, 9);
        }
        if !self.on_micro && !self.on_nudge {
            self.m.diagnose();
        }
        self.acc.time += dt;
    }

    /// Switch the lowest layer's diagnostics on (fifth pass, `diag_low`), from zero.
    pub fn diag_on(&mut self) {
        self.diag_low = vec![0.0; 16 * self.m.grid.nc];
        // (sixth pass) the column's books by stage and the convection's own
        self.diag_col = vec![0.0; DIAG_COL * self.m.grid.nc];
        self.diag_conv = vec![0.0; DIAG_CONV * self.m.grid.nc];
        self.anvil_book = vec![0.0; ANVIL_BOOK * self.m.grid.nc];
    }

    /// The lowest layer's temperature (ice-liquid, as T) and total water in every column, when the diagnostics are on.
    fn diag_snap(&self) -> Vec<[f64; 5]> {
        if self.diag_low.is_empty() {
            return Vec::new();
        }
        let (nc, nz, pi) = (self.m.grid.nc, self.m.grid.nz, &self.m.grid.reference.pi);
        (0..nc).map(|c| {
            let k = self.m.grid.kg[c];
            let ar = self.m.grid.area(c / self.m.grid.nx);
            // (sixth pass) the column: its ice-liquid enthalpy cp T_il (J/m2), its vapour and cloud (kg/m2), its rain and snow aloft (kg/m2)
            let (mut h, mut w, mut p) = (0.0, 0.0, 0.0);
            for kk in k..nz {
                let i = kk * nc + c;
                let m = self.m.grid.cell_mass(kk, c) / ar;
                h += m * CP_D * pi[kk] * self.m.thil[i];
                w += m * self.m.qt[i];
                p += m * (self.m.qr[i] + self.m.qs[i] + self.m.qa[i] + self.m.qw[i] + self.m.qrc[i] + self.m.qsc[i]);
            }
            // (ninth pass) `diag_layer`: the first two numbers at that layer in place of the lowest (where the column has air there)
            let kd = match self.diag_layer { Some(kk) if kk >= k && kk < nz => kk, _ => k };
            [self.m.thil[kd * nc + c] * pi[kd], self.m.qt[kd * nc + c], h, w, p]
        }).collect()
    }

    fn diag_add(&mut self, stage: usize, before: &[[f64; 5]]) {
        if before.is_empty() {
            return;
        }
        let now = self.diag_snap();
        for c in 0..now.len() {
            self.diag_low[16 * c + stage] += now[c][0] - before[c][0];
            self.diag_low[16 * c + 8 + stage] += now[c][1] - before[c][1];
            for q in 0..3 {
                self.diag_col[DIAG_COL * c + 8 * q + stage] += now[c][2 + q] - before[c][2 + q];
            }
        }
    }

    /// The radiation of one column now (fifth pass, diagnostics): all sky, or the clear sky (its cloud left out), with the column's own air and ground.
    pub fn column_radiation(&self, c: usize, clear: bool) -> RadOut {
        let (nx, nz, nc) = (self.m.grid.nx, self.m.grid.nz, self.m.grid.nc);
        let r = &self.m.grid.reference;
        let mut m_k = [0.0f64; NZ_MAX];
        let mut p_rel = [0.0f64; NZ_MAX];
        let mut t = [0.0f64; NZ_MAX];
        let mut qv = [0.0f64; NZ_MAX];
        let mut ql = [0.0f64; NZ_MAX];
        let mut qi = [0.0f64; NZ_MAX];
        let mut cf = [0.0f64; NZ_MAX];
        let kg = self.m.grid.kg[c];
        for k in kg..nz {
            let idx = k * nc + c;
            m_k[k] = r.rho[k] * self.m.grid.a[idx];
            p_rel[k] = r.p[k] / r.p_surface;
            t[k] = self.m.t[idx];
            qv[k] = self.m.qv[idx];
            if !clear {
                ql[k] = self.m.ql[idx] + self.m.qw[idx];
                qi[k] = self.m.qi[idx] + self.m.qa[idx];
            }
            cf[k] = self.rad_cover(idx, k);
        }
        if self.cloud_overlap {
            radiation::overlap_covers(&mut cf, &r.zc, kg, nz, radiation::OVERLAP_Z0);
        }
        let mu = self.mu_at(c % nx, c / nx);
        let toa = self.world.sun.flux * mu.max(0.0);
        let snow_f = (self.s.swe[c] / 30.0).min(1.0);
        let albedo = self.s.albedo[c] + (0.75 - self.s.albedo[c]) * snow_f;
        let cin = ColIn { kg, nz, m: &m_k, p_rel: &p_rel, t: &t, qv: &qv, ql: &ql, qi: &qi, mu, toa, t_ground: self.s.t_g[c] - self.s.skin_dt[c], albedo };
        let mut out = RadOut::default();
        radiation::column_cf(&self.rad, &cin, if self.cloud_frac { Some(&cf[..]) } else { None }, &mut out);
        out
    }

    /// (seventh pass) The total cloud cover of a column as the radiation sees it: the layers' covers (`rad_cover`) at the generalized overlap
    /// (`radiation::overlap_covers`; at random without `cloud_overlap`).
    /// (seventh pass) The air's warmth at screen level, 2 m over the ground, K: the dry static energy interpolated between the ground's skin and the
    /// lowest layer with the surface flux's own log profile (IFS Cy47r1 eq. 3.95, `source notes: atmos7-largescale.md` T1), z0H = 0.003 m where
    /// z0M > 0.03 m and z0M otherwise (judgment: the model keeps no separate heat roughness), neutral (judgment: the Psi terms left out). The settings'
    /// warmth is the air at the ground (`ecology`: the sea-level air less its lapse over the height); the lowest layer's centre is ~240 m above it.
    pub fn screen_air(&self, c: usize) -> f64 {
        let (nc, g) = (self.m.grid.nc, self.world.g);
        let kg = self.m.grid.kg[c];
        let gnd = self.m.grid.ground[c];
        let r = &self.m.grid.reference;
        let zn = (0.5 * (r.zf[kg].max(gnd) + r.zf[kg + 1]) - gnd).max(5.0);
        let z0m = match self.s.kind[c] {
            Kind::Sea | Kind::Lake => (CHARNOCK * self.s.ustar2[c].max(1e-4) / g).max(1e-5),
            Kind::Land => self.s.z0[c],
        };
        let z0h = if z0m > 0.03 { 0.003 } else { z0m };
        let z2 = 2.0;
        let f = log((z2 + z0m) / z0h) / log((zn + z0m) / z0h);
        let s_sfc = CP_D * self.s.t_g[c];
        let s_n = CP_D * self.m.t[kg * nc + c] + g * zn;
        (s_sfc + (s_n - s_sfc) * f.clamp(0.0, 1.0) - g * z2) / CP_D
    }

    pub fn total_cover(&self, c: usize) -> f64 {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let kg = self.m.grid.kg[c];
        let mut cf = [0.0f64; NZ_MAX];
        for k in kg..nz {
            cf[k] = self.rad_cover(k * nc + c, k);
        }
        if self.cloud_overlap {
            radiation::overlap_covers(&mut cf, &self.m.grid.reference.zc, kg, nz, radiation::OVERLAP_Z0);
        }
        1.0 - (kg..nz).map(|k| 1.0 - cf[k]).product::<f64>()
    }

    /// (sixth pass) The cover the radiation gives a cell's cloud: the larger of its own cloud's (`cloud_cover`) and the convection's detrained cloud's (`Model::ca`, over `qa` and `qw`)
    /// (judgment: the two overlap at most in one cell).
    pub fn rad_cover(&self, idx: usize, k: usize) -> f64 {
        let own = self.cloud_cover(idx, k);
        if self.m.qa[idx] + self.m.qw[idx] > 0.0 { own.max(self.m.ca[idx]) } else { own }
    }

    /// (sixth pass) The share of cell `idx` (layer `k`) its cloud covers: Sundqvist et al. 1989's cover as the uniform distribution of the cell's total
    /// water gives it (Liu et al. 2021, eq. 3, and Tompkins 2005 as they state it; `source notes: atmos6-convection.md` L1-L2): the total water spread
    /// evenly over +- (1 - RH_c) q_s about its mean, the cloudy share the part over saturation, (q_t / q_s - RH_c) / (2 (1 - RH_c)), RH_c the cell's
    /// `rh_crit` (the humidity at which `thermo::adjust` makes its first cloud). Judgment: the cloud water stays the adjustment's (all the water over
    /// RH_c q_s), not the distribution's (a quarter as much at saturation), so the cover only places it.
    pub fn cloud_cover(&self, idx: usize, k: usize) -> f64 {
        let (ql, qi) = (self.m.ql[idx], self.m.qi[idx]);
        if ql + qi <= 0.0 {
            return 0.0;
        }
        let qs = self.sat.q_sat(self.m.t[idx], self.m.grid.reference.p[k]) * self.m.sat.ss_factor(self.m.t[idx]);
        let rc = self.m.rh_crit.min(0.999);
        ((self.m.qt[idx] / qs - rc) / (2.0 * (1.0 - rc))).clamp(0.0, 1.0)
    }

    /// Cosine of the sun's zenith at a column now.
    pub fn mu_at(&self, i: usize, j: usize) -> f64 {
        self.world.sun.cos_zenith(self.time, self.row_lat[j], self.col_lon[i])
    }

    /// Run a stage on the threads, each on its own columns (`lo..hi`), and put what each gives the books (the budget increments of its columns, added in
    /// chunk order). The stage may write the cells of its own columns and read what no stage in the same call writes.
    pub(super) fn par_columns(&mut self, f: impl Fn(&mut Atmos, usize, usize) -> Budget + Sync) {
        let (nt, nc) = (self.threads, self.m.grid.nc);
        let p = SelfPtr::new(self);
        // SAFETY: the stages write only the columns of their chunk (see `SelfPtr`)
        let parts = par::chunks_map(nt, nc, |_, lo, hi| f(unsafe { p.get() }, lo, hi));
        for b in parts {
            self.acc.add(&b);
        }
    }

    /// Radiation of every column now, held until the next call.
    pub fn radiation(&mut self) {
        self.par_columns(|a, lo, hi| {
            a.radiation_range(lo, hi);
            Budget::default()
        });
        self.set_rad_at();
    }

    fn radiation_range(&mut self, lo: usize, hi: usize) {
        let (nx, nz, nc) = (self.m.grid.nx, self.m.grid.nz, self.m.grid.nc);
        let rho_ref = self.m.grid.reference.rho.clone();
        let p_ref: Vec<f64> = self.m.grid.reference.p.iter().map(|p| p / self.m.grid.reference.p_surface).collect();
        let mut m_k = [0.0f64; NZ_MAX];
        let mut p_rel = [0.0f64; NZ_MAX];
        let mut t = [0.0f64; NZ_MAX];
        let mut qv = [0.0f64; NZ_MAX];
        let mut ql = [0.0f64; NZ_MAX];
        let mut qi = [0.0f64; NZ_MAX];
        let mut out = RadOut::default();
        let mut cf = [0.0f64; NZ_MAX];
        for c in lo..hi {
            let (i, j) = (c % nx, c / nx);
            let kg = self.m.grid.kg[c];
            for k in kg..nz {
                let idx = k * nc + c;
                m_k[k] = rho_ref[k] * self.m.grid.a[idx];
                p_rel[k] = p_ref[k];
                t[k] = self.m.t[idx];
                qv[k] = self.m.qv[idx];
                ql[k] = self.m.ql[idx] + self.m.qw[idx];
                qi[k] = self.m.qi[idx] + self.m.qa[idx];
                cf[k] = self.rad_cover(idx, k);
            }
            if self.cloud_overlap {
                radiation::overlap_covers(&mut cf, &self.m.grid.reference.zc, kg, nz, radiation::OVERLAP_Z0);
            }
            let mu = self.mu_at(i, j);
            let toa = self.world.sun.flux * mu.max(0.0);
            let snow_f = (self.s.swe[c] / 30.0).min(1.0);
            let albedo = self.s.albedo[c] + (0.75 - self.s.albedo[c]) * snow_f;
            let cin = ColIn { kg, nz, m: &m_k, p_rel: &p_rel, t: &t, qv: &qv, ql: &ql, qi: &qi, mu, toa, t_ground: self.s.t_g[c] - self.s.skin_dt[c], albedo };
            radiation::column_cf(&self.rad, &cin, if self.cloud_frac { Some(&cf[..]) } else { None }, &mut out);
            for k in kg..nz {
                self.rad_heat_mut()[k * nc + c] = out.heat[k];
            }
            self.rad_sw_mut()[c] = out.sw_ground;
            self.rad_lw_mut()[c] = out.lw_ground;
            self.col_olr[c] = out.olr;
            self.col_sw_up[c] = out.sw_up;
            self.col_toa[c] = toa;
        }
    }

    fn apply_radiation(&mut self, dt: f64) {
        self.par_columns(|a, lo, hi| {
            let (nz, nc) = (a.m.grid.nz, a.m.grid.nc);
            for k in 0..nz {
                let r = &a.m.grid.reference;
                for c in lo..hi {
                    let idx = k * nc + c;
                    if a.m.grid.a[idx] <= 0.0 {
                        continue;
                    }
                    let mass = r.rho[k] * a.m.grid.a[idx];
                    let q = a.rad_heat()[idx];
                    a.m.thil[idx] += dt * q / (mass * CP_D * r.pi[k]);
                }
            }
            let mut b = Budget::default();
            for c in lo..hi {
                let ar = a.m.grid.area(c / a.m.grid.nx);
                b.sw_in += a.col_toa[c] * ar * dt;
                b.sw_out += a.col_sw_up[c] * ar * dt;
                b.olr += a.col_olr[c] * ar * dt;
            }
            b
        });
    }

    /// Surface fluxes, the ground's heat and water, and the mixing of the air by turbulence.
    fn surface_and_turbulence(&mut self, dt: f64) {
        let (ny, nz, nc) = (self.m.grid.ny, self.m.grid.nz, self.m.grid.nc);
        let g = self.world.g;
        let mut kz = vec![0.0f64; nz * nc]; // conductance coefficient K (m2/s) of the interface under each cell
        // (thirteenth pass, `kprof`) the momentum's own exchange coefficient in the mixed layer (IFS Cy47r1 3.41: Phi_M0 against Phi_H0); empty when off
        let mut kzm = vec![0.0f64; if self.kprof { nz * nc } else { 0 }];
        let mut cdv = vec![0.0f64; nc]; // momentum exchange: C_d V, m/s
        let area_rows: Vec<f64> = (0..ny).map(|j| self.m.grid.area(j)).collect();
        // reference stratification at the interfaces
        let n2ref: Vec<f64> = {
            let r = &self.m.grid.reference;
            (0..nz).map(|k| if k == 0 { 0.0 } else { g * (log(r.theta[k]) - log(r.theta[k - 1])) / (r.zc[k] - r.zc[k - 1]) }).collect()
        };
        {
            let (ckz, ccdv, ckzm) = (Cells::new(&mut kz), Cells::new(&mut cdv), Cells::new(&mut kzm));
            let (area_rows, n2ref) = (&area_rows[..], &n2ref[..]);
            self.par_columns(|a, lo, hi| a.surface_range(dt, lo, hi, &ckz, &ccdv, &ckzm, area_rows, n2ref));
        }
        // (seventh pass) the ocean's take under the large-scale sea, filtered over a world month (CAM's slab ocean takes a Q for each month from its
        // prescribed-SST run: `source notes: atmos7-largescale.md` Q1): the map's sea's q-flux
        if self.ls_ocean && !self.on_pull {
            let (mut sum, mut n, mut cs) = (0.0f64, 0.0f64, 0.0f64);
            for c in 0..nc {
                if self.s.fringe[c] && self.s.kind[c] == Kind::Sea {
                    sum += self.sea_fnet[c];
                    cs += self.s.c_heat[c];
                    n += 1.0;
                }
            }
            if n > 0.0 && dt > 0.0 {
                let (f_now, c_ml) = (sum / n, cs / n);
                // (eighth pass) the prescribed sea's season is part of its q-flux: rho c h dSST/dt = F_net + Q_flx (Q1), so the slab's Q is
                // -(F_net - C dSST/dt), not -F_net (the seventh pass's, which took the season's own heating out of the map's sea with it)
                let ds_dt = if self.ls_season_own && self.on_season {
                    // the fringe's own mixed layer (`ls_season_own`): C dX/dt = F - F_year, the season X less its year's mean
                    if self.ls_fnet_year.is_nan() {
                        // the first world day: F_year is its mean, X waits
                        self.ls_x[2] += f_now * dt;
                        self.ls_x[3] += dt;
                        if self.ls_x[3] >= self.world.sun.day_s {
                            self.ls_fnet_year = self.ls_x[2] / self.ls_x[3];
                            self.ls_fy_t = self.ls_x[3];
                        }
                        0.0
                    } else {
                        let mut fy = 1.0 - exp(-dt / self.world.sun.year_s);
                        if self.ls_fy_cum {
                            // (tenth pass, `lsy`) the mean of F over the time since the start (a running mean) until it is a year long, not the first
                            // world day's mean decaying over a year: the day's weather leaves an offset that drives X for the year (C dX/dt = F - F_year)
                            self.ls_fy_t += dt;
                            fy = fy.max(dt / self.ls_fy_t);
                        }
                        self.ls_fnet_year += fy * (f_now - self.ls_fnet_year);
                        // (ninth pass) with the restoring `ls_season_lambda` on X (0: none, the eighth pass's)
                        let d = (f_now - self.ls_fnet_year - self.ls_season_lambda * self.ls_x[0]) / c_ml;
                        let s0 = self.ls_season_t;
                        self.ls_x[0] += dt * d;
                        self.ls_x[1] += fy * (self.ls_x[0] - self.ls_x[1]);
                        self.ls_season_t = self.ls_x[0] - self.ls_x[1];
                        (self.ls_season_t - s0) / dt
                    }
                } else {
                    (self.season_table_at(self.time + dt) - self.season_table_at(self.time)) / dt
                };
                let f = 1.0 - exp(-dt / (self.world.sun.year_s / 12.0));
                self.ls_q_ocean[0] += f * (f_now - c_ml * ds_dt - self.ls_q_ocean[0]);
            }
        }
        // ---- momentum: mixing and drag ----
        if self.on_turbulence || self.on_surface {
            if self.kprof {
                self.mix_momentum(dt, &kzm, &cdv);
            } else {
                self.mix_momentum(dt, &kz, &cdv);
            }
        }
    }

    /// The surface exchange, the ground's budget and the vertical mixing of the columns `lo..hi`; fills their `kz` and `cdv` for the momentum mixing.
    fn surface_range(&mut self, dt: f64, lo: usize, hi: usize, kz: &Cells<f64>, cdv: &Cells<f64>, kzm: &Cells<f64>, area_rows: &[f64], n2ref: &[f64]) -> Budget {
        let (nx, ny, nz, nc) = (self.m.grid.nx, self.m.grid.ny, self.m.grid.nz, self.m.grid.nc);
        let g = self.world.g;
        let mut b = Budget::default();
        for c in lo..hi {
            let (i, j) = (c % nx, c / nx);
            let kg = self.m.grid.kg[c];
            let gnd = self.m.grid.ground[c];
            let zc_act = |k: usize, grid: &super::grid::Grid| 0.5 * (grid.reference.zf[k].max(gnd) + grid.reference.zf[k + 1]);
            // cell-centred winds
            let mut uc = [0.0f64; NZ_MAX];
            let mut vc = [0.0f64; NZ_MAX];
            for k in kg..nz {
                let idx = k * nc + c;
                let (w, s) = (self.m.grid.iw[c] as usize, self.m.grid.is_[c] as usize);
                let (uw, ue) = (self.m.u[k * nc + w], self.m.u[idx]);
                let (vs, vn) = (self.m.v[k * nc + s], self.m.v[idx]);
                let (aw, ae) = (self.m.grid.au[k * nc + w] > 0.0, self.m.grid.au[idx] > 0.0);
                let (as_, an) = (self.m.grid.av[k * nc + s] > 0.0, self.m.grid.av[idx] > 0.0);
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
            // ---- surface exchange ----
            let idx1 = kg * nc + c;
            let rho1 = self.m.grid.reference.rho[kg];
            let z1 = (zc_act(kg, &self.m.grid) - gnd).max(5.0);
            let v1 = sqrt(uc[kg] * uc[kg] + vc[kg] * vc[kg] + GUST * GUST);
            let tg = self.s.t_g[c];
            let t1 = self.m.t[idx1];
            // dry-static-energy difference, as a temperature: T_g - T_1 - gamma_d z1
            let dth = tg - t1 - g * z1 / CP_D;
            // the bulk Richardson number, positive when the air is warmer than the ground (stable): Ri_b = g z (theta_air - theta_ground) / (T U^2).
            // (fourth pass: the first passes had its sign turned, so a sea or a sunlit ground warmer than its air was damped as if stable and a
            // night's cold ground mixed as if unstable)
            let ri_b = -g * z1 * dth / (t1 * v1 * v1);
            let water = self.s.kind[c] != Kind::Land;
            let z0 = match self.s.kind[c] {
                Kind::Sea | Kind::Lake => (CHARNOCK * self.s.ustar2[c].max(1e-4) / g).max(1e-5),
                Kind::Land => self.s.z0[c],
            };
            let cn = (VON_KARMAN / log(1.0 + z1 / z0)).powi(2);
            // judgment: Louis-type stability functions
            let f = if ri_b >= 0.0 { 1.0 / (1.0 + 10.0 * ri_b * (1.0 + 8.0 * ri_b)) } else { 1.0 + 10.0 * (-ri_b) / (1.0 + 75.0 * cn * sqrt(-ri_b * (1.0 + z1 / z0))) };
            // the exchange speeds (transfer coefficient times wind) for heat, vapour and momentum, m/s
            let (mut chv, mut cev) = (cn * f * v1, cn * f * v1);
            self.s.ustar2[c] = cn * f * v1 * v1;
            let mut cdv_c = chv;
            // fifth pass: over open water, COARE 3.0 (`super::coare`, `source notes: atmos5-surface.md` S1-S2): its roughness (Charnock and the
            // smooth-flow limit; the scalars' own from the roughness Reynolds number), its profile functions, its convective gustiness and its cool skin
            let mut dter = 0.0;
            let mut dqer = 0.0;
            if water && self.coare_on {
                let tgc = tg.clamp(150.0, 335.0);
                let e = self.sat.e_liq(tgc) * if self.s.kind[c] == Kind::Sea { SALINITY_FACTOR } else { 1.0 };
                let p_g = self.p_at(gnd);
                let qs = EPS * e / (p_g - (1.0 - EPS) * e);
                // the kinematic viscosity: Earth air's dynamic viscosity at the temperature over the world's air's density (judgment: the world's
                // nitrogen's viscosity taken as air's, 3 % apart)
                let visa = super::coare::visa_earth(t1 - 273.16) * (101_325.0 / (287.05 * t1)) / rho1;
                let o = super::coare::coare30(&super::coare::CoareIn {
                    u: sqrt(uc[kg] * uc[kg] + vc[kg] * vc[kg]),
                    ts: tg,
                    t: t1,
                    qs,
                    q: self.m.qv[idx1],
                    rns: self.rad_sw()[c],
                    rnl: -self.rad_lw()[c],
                    rl: 0.0,
                    eps: 0.0,
                    zu: z1,
                    zt: z1,
                    zq: z1,
                    zi: super::coare::ZI,
                    rho_a: rho1,
                    cp_a: CP_D,
                    le: L_V,
                    r_v: R_V,
                    g,
                    visa,
                    cool: true,
                });
                if o.ch.is_finite() && o.ce.is_finite() && o.ch > 0.0 && o.ce > 0.0 {
                    chv = o.ch * o.ut;
                    cev = o.ce * o.ut;
                    self.s.ustar2[c] = o.usr * o.usr;
                    cdv_c = o.usr * o.usr / o.ut;
                    dter = o.dter;
                    dqer = o.dqer;
                }
            }
            self.s.skin_dt[c] = dter;
            // SAFETY: own column
            unsafe { cdv.set(c, cdv_c) };
            if !self.on_surface {
                unsafe { cdv.set(c, 0.0) };
            }
            // ---- the ground's budget (all W/m2, positive up out of the ground) ----
            let (qs_g, dqs_dt, l_sfc) = {
                let snow = self.s.swe[c] > 1.0;
                let p_g = self.p_at(gnd);
                let tgc = tg.clamp(150.0, 335.0);
                let e = if snow || (self.s.kind[c] != Kind::Land && tgc < T_TRIPLE - 2.0) { self.sat.e_ice(tgc) } else { self.sat.e_liq(tgc) };
                let e = e * if self.s.kind[c] == Kind::Sea { SALINITY_FACTOR } else { 1.0 };
                let q = EPS * e / (p_g - (1.0 - EPS) * e);
                // d ln e/dT from the table via a short difference
                let e2 = if snow { self.sat.e_ice(tgc + 0.5) } else { self.sat.e_liq(tgc + 0.5) };
                let e1 = if snow { self.sat.e_ice(tgc - 0.5) } else { self.sat.e_liq(tgc - 0.5) };
                let dl = (log(e2) - log(e1)) / 1.0;
                (q, q * dl * p_g / (p_g - (1.0 - EPS) * e), if snow { L_S } else { L_V })
            };
            let beta = match self.s.kind[c] {
                Kind::Sea | Kind::Lake => 1.0,
                Kind::Land => {
                    if self.s.swe[c] > 1.0 {
                        1.0
                    } else if self.s.soil_cap[c] > 0.0 {
                        (self.s.soil[c] / (0.5 * self.s.soil_cap[c])).clamp(0.0, 1.0)
                    } else {
                        0.0
                    }
                }
            };
            let (sh_n, e_n, d_sh, d_e) = if self.on_surface {
                // (over water the interface is the cool skin's `dter` under the mixed layer's `tg`, its vapour `dqer` under)
                let sh = rho1 * CP_D * chv * (dth - dter);
                let e_pot = rho1 * cev * (qs_g - dqer - self.m.qv[idx1]);
                // only land with water in it can lose it; open water and snow lose without limit; dew always forms
                let e = if e_pot > 0.0 { e_pot * beta } else { e_pot };
                (sh, e, rho1 * CP_D * chv, if e_pot > 0.0 { rho1 * cev * dqs_dt * beta } else { rho1 * cev * dqs_dt })
            } else {
                (0.0, 0.0, 0.0, 0.0)
            };
            let lw = self.rad_lw()[c];
            let sw = self.rad_sw()[c];
            // the deep reservoir (the sea's depths, the deep ground) pulls the slow temperature of what it touches to the world's year-mean warmth: a
            // flux out of the lowest layer (the sea's mixed layer, the land's deeper layer) that does not depend on the skin's temperature now
            let land = self.s.kind[c] == Kind::Land;
            // (fourth pass, `on_pull` off: no pull; the sea gives the ocean's circulation what it carries away, the land and the lakes nothing)
            // the land's skin gives heat to the deeper layer through the soil's conductance (implicit, with the turbulent fluxes)
            let g12 = if land { self.s.g12[c] } else { 0.0 };
            let q2 = g12 * (tg - self.s.t2[c]);
            let d_tot = d_sh + l_sfc * d_e + g12;
            // (seventh pass, `ls_ocean`) the fringe's sea is the large-scale ocean: its mixed layer held at the large-scale sea (the settings' warmth and
            // the season), the ocean taking what that needs; the map's sea gives the ocean the fringe's take filtered over a world month (the slab ocean's
            // q-flux from a prescribed-SST run: `source notes: atmos7-largescale.md` Q1)
            let deep = if self.on_pull {
                self.s.k_deep[c] * (self.s.t_slow[c] - self.s.t_deep[c])
            } else if self.s.kind[c] == Kind::Sea {
                if self.ls_ocean && self.s.fringe[c] {
                    let target = self.ls_sea + self.season_at(self.time);
                    (sw + lw - sh_n - l_sfc * e_n) - (target - tg) * (self.s.c_heat[c] + dt * d_tot) / dt
                } else if self.ls_ocean {
                    self.ls_q_ocean[0]
                } else {
                    self.world.ocean_q
                }
            } else {
                0.0
            };
            if self.ls_ocean {
                // the prescribed sea's q-flux is the net surface flux it is held against (Q1: -F_net = Q_flx at constant SST), not the hold's own
                // storage (a start away from the large-scale sea would put its one-time jump into the map's q-flux)
                self.ocean_take[c] = deep;
                self.sea_fnet[c] = sw + lw - sh_n - l_sfc * e_n;
            }
            let f_n = sw + lw - sh_n - l_sfc * e_n - q2 - if land { 0.0 } else { deep };
            let dtg = dt * f_n / (self.s.c_heat[c] + dt * d_tot);
            let sh = sh_n + d_sh * dtg;
            let mut e = e_n + d_e * dtg;
            // water limits on the evaporation from soil and snow
            if self.s.kind[c] == Kind::Land {
                let avail = if self.s.swe[c] > 1.0 { self.s.swe[c] } else { self.s.soil[c] };
                if e > 0.0 && e * dt > avail {
                    // the heat not spent evaporating warms the ground instead (the same step, no iteration: exact closure below)
                    e = avail / dt;
                }
            }
            // ground energy: C dTg = dt (sw + lw - sh - L e - q2(Tg_new)), written so the atmosphere gets exactly what the ground gives
            let q2_new = q2 + g12 * dtg;
            let c_dt = dt * (sw + lw - sh - l_sfc * e - q2_new - if land { 0.0 } else { deep });
            let mut tg_new = tg + c_dt / self.s.c_heat[c];
            let a = area_rows[j];
            if land {
                // the deeper layer: what the skin gives less what the deep ground takes
                self.s.t2[c] += dt * (q2_new - deep) / self.s.c2[c];
            }
            // heat taken from the deep reservoir: positive when the deep gives heat to the lowest layer
            b.deep_heat += -dt * deep * a;
            let t_touch = if land { self.s.t2[c] } else { tg_new };
            self.s.t_slow[c] += (t_touch - self.s.t_slow[c]) * (1.0 - exp(-dt / self.tau_slow));
            // snow melts when the skin is warmer than freezing
            if self.s.kind[c] == Kind::Land && self.s.swe[c] > 0.0 && tg_new > T_TRIPLE {
                let melt = (self.s.swe[c]).min(self.s.c_heat[c] * (tg_new - T_TRIPLE) / L_F);
                self.s.swe[c] -= melt;
                self.s.soil[c] += melt;
                tg_new -= melt * L_F / self.s.c_heat[c];
                b.snow_heat += 0.0;
            }
            // evaporation drains the store
            match self.s.kind[c] {
                Kind::Land => {
                    if e > 0.0 {
                        if self.s.swe[c] > 1.0 {
                            self.s.swe[c] = (self.s.swe[c] - e * dt).max(0.0);
                        } else {
                            self.s.soil[c] = (self.s.soil[c] - e * dt).max(0.0);
                        }
                        b.evap_land += e * dt * a;
                    } else {
                        // dew wets the soil; what the full bucket cannot hold runs off (fourth pass: it was lost from the books)
                        let wet = self.s.soil[c] - e * dt;
                        let cap = self.s.soil_cap[c].max(self.s.soil[c]);
                        if wet > cap {
                            self.s.runoff[c] += wet - cap;
                            b.runoff += (wet - cap) * a;
                        }
                        self.s.soil[c] = wet.min(cap);
                        b.evap_land += e * dt * a;
                    }
                }
                _ => {
                    b.evap_open += e * dt * a;
                }
            }
            self.s.evap[c] += e * dt;
            self.s.t_g[c] = tg_new;
            self.evap_rate[c] = e;
            self.sh_flux[c] = sh;
            // ---- the air: turbulent mixing with the surface fluxes as its lower boundary ----
            if self.on_turbulence || self.on_surface {
                // interface diffusivities
                let r = &self.m.grid.reference;
                let mut zact = [0.0f64; NZ_MAX];
                for k in kg..nz {
                    zact[k] = zc_act(k, &self.m.grid);
                }
                for k in kg + 1..nz {
                    let idx = k * nc + c;
                    let dzc = zact[k] - zact[k - 1];
                    let (du, dv) = (uc[k] - uc[k - 1], vc[k] - vc[k - 1]);
                    let s2 = (du * du + dv * dv) / (dzc * dzc) + 1e-10;
                    let n2 = n2ref[k] + (self.m.b[idx] - self.m.b[idx - nc]) / dzc;
                    let zi = (r.zf[k] - gnd).max(1.0);
                    // judgment: Blackadar's mixing length with a scale of 100 m in the boundary layer and 30 m in free air
                    let lam = if zi < 1000.0 { 100.0 } else if zi > 3000.0 { 30.0 } else { 100.0 - 70.0 * (zi - 1000.0) / 2000.0 };
                    let l = VON_KARMAN * zi / (1.0 + VON_KARMAN * zi / lam);
                    let ri = n2 / s2;
                    let kk = if n2 < 0.0 { l * l * sqrt(s2 + 16.0 * (-n2)) } else { l * l * sqrt(s2) / ((1.0 + 10.0 * ri) * (1.0 + 10.0 * ri)) };
                    unsafe { kz.set(idx, kk.clamp(0.05, 2000.0)) };
                }
                // (thirteenth pass, `kprof`) the mixed layer's K-profile where the surface's buoyancy flux is upward (IFS Cy47r1 3.3.1)
                if self.kprof {
                    for k in kg + 1..nz {
                        unsafe { kzm.set(k * nc + c, kz.get(k * nc + c)) };
                    }
                    let tv_flux = sh / (rho1 * CP_D) + (1.0 / EPS - 1.0) * t1 * e / rho1;
                    self.bl_zi[c] = 0.0;
                    if self.mlcap && tv_flux <= 1e-6 {
                        self.bl_zp[c] = 0.0;
                        self.bl_zc[c] = 0.0;
                    }
                    if tv_flux > 1e-6 {
                        let ustar = sqrt(self.s.ustar2[c]).max(0.02);
                        let water = self.s.kind[c] != Kind::Land;
                        let mut zi_ml = self.mixed_layer_top(c, kg, gnd, tv_flux, ustar, sh / rho1, e / rho1, water);
                        // (fifteenth pass, `mlcap`) the depth is the parcel's top limited by the cloud base of the layer's own mixed air, carried in time
                        if self.mlcap {
                            let z_cb = self.mixed_cloud_base(c, kg, gnd);
                            self.bl_zc[c] = if z_cb.is_finite() { z_cb } else { 0.0 };
                            let target = zi_ml.min(z_cb);
                            let h0 = self.bl_zp[c];
                            let h = if h0 <= 0.0 {
                                target
                            } else {
                                let wstar = libm::cbrt(g / t1 * tv_flux * h0.max(50.0)).max(0.05);
                                let tau = if self.mlcap_tau > 0.0 { self.mlcap_tau } else { h0.max(50.0) / wstar };
                                h0 + (target - h0) * (1.0 - exp(-dt / tau))
                            };
                            zi_ml = h.min(z_cb).max(0.0);
                            self.bl_zp[c] = zi_ml;
                        }
                        self.bl_zi[c] = zi_ml;
                        let l_ob = -ustar * ustar * ustar * t1 / (VON_KARMAN * g * tv_flux);
                        for k in kg + 1..nz {
                            let z = (self.m.grid.reference.zf[k] - gnd).max(1.0);
                            if z >= zi_ml {
                                break;
                            }
                            let idx = k * nc + c;
                            let prof = VON_KARMAN * ustar * z * (1.0 - z / zi_ml) * (1.0 - z / zi_ml);
                            // Phi_H0^-1 = (1 - 39 z/L)^(1/3), Phi_M0^-1 = (1 - 15 z/L)^(1/3), L < 0 here
                            let kh = (prof * libm::cbrt(1.0 - 39.0 * z / l_ob)).clamp(0.05, 2000.0);
                            let km = (prof * libm::cbrt(1.0 - 15.0 * z / l_ob)).clamp(0.05, 2000.0);
                            unsafe {
                                kz.set(idx, kz.get(idx).max(kh));
                                kzm.set(idx, kzm.get(idx).max(km));
                            }
                        }
                        // (fourteenth pass, `kentr`) the top of the mixed layer exchanges by an explicit entrainment flux, not the local closure's K
                        self.bl_we[c] = 0.0;
                        self.bl_sc[c] = 0.0;
                        if self.kentr {
                            let r = &self.m.grid.reference;
                            let mut kt = nz;
                            for k in kg + 1..nz {
                                if r.zf[k] - gnd >= zi_ml {
                                    kt = k;
                                    break;
                                }
                            }
                            if kt < nz && kt > kg {
                                let thv = |k: usize| {
                                    let i = k * nc + c;
                                    self.m.t[i] * (1.0 + (1.0 / EPS - 1.0) * self.m.qv[i] - self.m.ql[i] - self.m.qi[i]) / r.pi[k]
                                };
                                let d_thv = (thv(kt) - thv(kt - 1)).max(0.3); // judgment: the floor
                                let mut flux = tv_flux; // w'thv' at the surface, K m/s
                                // the stratocumulus case: cloud under the top; the radiative cooling of its cloudy layers (W/m2) is a buoyancy flux at the top
                                if self.scu {
                                    let k_lo = (kt - 1).max(kg);
                                    let cloudy = self.m.ql[k_lo * nc + c] + self.m.qi[k_lo * nc + c] > 1e-6;
                                    if cloudy {
                                        let mut cool = 0.0;
                                        for k in (kg..=k_lo).rev() {
                                            let i = k * nc + c;
                                            if self.m.ql[i] + self.m.qi[i] <= 1e-6 {
                                                break;
                                            }
                                            cool -= self.rad_heat()[i];
                                        }
                                        if cool > 0.0 {
                                            // buoyancy flux of the cooling, K m/s (judgment: efficiency 0.2)
                                            flux += 0.2 * cool / (rho1 * CP_D);
                                            self.bl_sc[c] = 1.0;
                                        }
                                    }
                                }
                                let w_e = (0.2 * flux / d_thv).clamp(0.0, 0.05); // judgment: A_e 0.2
                                self.bl_we[c] = w_e;
                                let dz = zact[kt] - zact[kt - 1];
                                let k_e = (w_e * dz).max(0.05);
                                unsafe {
                                    kz.set(kt * nc + c, kz.get(kt * nc + c).min(k_e));
                                    kzm.set(kt * nc + c, kzm.get(kt * nc + c).min(k_e));
                                }
                            }
                        }
                    }
                }
                if self.on_turbulence {
                    // mix static energy s = cp Pi thil + g z, and total water, implicitly
                    let mut hs = [0.0f64; NZ_MAX];
                    let mut qts = [0.0f64; NZ_MAX];
                    let mut mm = [0.0f64; NZ_MAX];
                    for k in kg..nz {
                        let idx = k * nc + c;
                        hs[k] = CP_D * r.pi[k] * self.m.thil[idx] + g * zact[k];
                        qts[k] = self.m.qt[idx];
                        mm[k] = r.rho[k] * self.m.grid.a[idx];
                    }
                    let n = nz - kg;
                    let mut ah = [0.0f64; NZ_MAX];
                    let mut bh = [0.0f64; NZ_MAX];
                    let mut ch_ = [0.0f64; NZ_MAX];
                    let mut dh = [0.0f64; NZ_MAX];
                    let mut dq = [0.0f64; NZ_MAX];
                    for pass in 0..2 {
                        for l in 0..n {
                            let k = kg + l;
                            let g_lo = if k > kg { r.rho_f[k] * unsafe { kz.get(k * nc + c) } / (zact[k] - zact[k - 1]) } else { 0.0 };
                            let g_hi = if k + 1 < nz { r.rho_f[k + 1] * unsafe { kz.get((k + 1) * nc + c) } / (zact[k + 1] - zact[k]) } else { 0.0 };
                            ah[l] = -dt * g_lo / mm[k];
                            ch_[l] = -dt * g_hi / mm[k];
                            bh[l] = 1.0 + dt * (g_lo + g_hi) / mm[k];
                            if pass == 0 {
                                dh[l] = hs[k];
                            } else {
                                dq[l] = qts[k];
                            }
                        }
                        if pass == 0 {
                            dh[0] += dt * sh / mm[kg];
                            thomas(&mut ah[..n], &mut bh[..n], &mut ch_[..n], &mut dh[..n], n);
                        } else {
                            dq[0] += dt * e / mm[kg];
                            thomas(&mut ah[..n], &mut bh[..n], &mut ch_[..n], &mut dq[..n], n);
                        }
                    }
                    for l in 0..n {
                        let k = kg + l;
                        let idx = k * nc + c;
                        self.m.thil[idx] = (dh[l] - g * zact[k]) / (CP_D * r.pi[k]);
                        self.m.qt[idx] = dq[l].max(0.0);
                    }
                } else {
                    let r = &self.m.grid.reference;
                    let mm = r.rho[kg] * self.m.grid.a[idx1];
                    self.m.thil[idx1] += dt * sh / (mm * CP_D * r.pi[kg]);
                    self.m.qt[idx1] += dt * e / mm;
                }
            }
            let _ = (i, ny);
        }
        b
    }

    /// Convective overturning where a parcel from the ground would rise: lift the air of the lowest layer (with a small excess
    /// of warmth, `PARCEL_EXCESS`) with its ice-liquid temperature and total water kept, and, if it stays warmer than its
    /// surroundings for more than one layer (the work of its buoyancy never going negative before the level it stops at: no
    /// energy barrier a parcel with that excess cannot climb), mix the whole column up to that level toward its
    /// mass-weighted mean in static energy and total water, with the time scale `TAU_CONV`. Where the mixed column is above
    /// saturation the adjustment makes the cloud: the cumulus and the storm's tower. Energy and water are kept (a mean over the
    /// layers is the mixing). Judgment throughout: this is a one-parcel adjustment in the family of Manabe's moist convective
    /// adjustment (not read here), not a mass-flux scheme.
    /// (thirteenth pass, `kprof`) The top of the mixed layer of column `c`, m above the ground, by IFS Cy47r1 3.3.1 (eqs. 3.33-3.39): a bulk parcel leaves the lowest
    /// layer with the surface fluxes' excess (3.35, `b` = 1; sigma_w by 3.36 at the first level), entrains the air around it at eps = a + b/z (3.37, a = 2e-4, b = 0.8 /m)
    /// and rises by its kinetic energy (3.34, 1/2 d w^2/dz = -eps w^2 + g (Tv_u - Tv)/Tv, its starting speed 2.05 sigma_w, 3.39, the environment's neglected). Its
    /// top is the cloud base where it condenses (a boundary layer of cumulus: the mixed layer spans the first level to the cloud base; judgment: the stratocumulus
    /// case, EIS > 7 K, is not told apart) or else where its speed vanishes, both interpolated between the levels. `sh_w`, `e_w`: the surface's w's' (J/kg m/s) and
    /// w'q' (m/s).
    fn mixed_layer_top(&self, c: usize, kg: usize, gnd: f64, tv_flux: f64, ustar: f64, sh_w: f64, e_w: f64, water: bool) -> f64 {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let r = &self.m.grid.reference;
        let g = self.world.g;
        let zc = |k: usize| 0.5 * (r.zf[k].max(gnd) + r.zf[k + 1]);
        let t1 = self.m.t[kg * nc + c];
        let z_n = (zc(kg) - gnd).max(5.0);
        let sigma_w = 1.2 * libm::cbrt(ustar * ustar * ustar + 1.5 * VON_KARMAN * g / t1 * tv_flux * z_n);
        let idx1 = kg * nc + c;
        let mut s_u = CP_D * r.pi[kg] * self.m.thil[idx1] + g * zc(kg) + sh_w / sigma_w;
        let mut q_u = self.m.qt[idx1] + e_w / sigma_w;
        let w0 = 2.05 * sigma_w;
        let mut ke = 0.5 * w0 * w0;
        let sat_ex = |s_u: f64, q_u: f64, k: usize| q_u - self.sat.q_sat((s_u - g * zc(k)) / CP_D, r.p[k]);
        let mut ex_prev = sat_ex(s_u, q_u, kg);
        let (mut z_prev, mut ke_prev) = (zc(kg) - gnd, ke);
        let mut z_stop: Option<f64> = None;
        for k in kg + 1..nz {
            let idx = k * nc + c;
            let z = (zc(k) - gnd).max(1.0);
            let dz = z - z_prev;
            let eps = 2.0e-4 + 0.8 / z;
            let s_e = CP_D * r.pi[k] * self.m.thil[idx] + g * zc(k);
            s_u = (s_u + eps * dz * s_e) / (1.0 + eps * dz);
            q_u = (q_u + eps * dz * self.m.qt[idx]) / (1.0 + eps * dz);
            // the cloud base: the parcel's dry state passes saturation
            let ex = sat_ex(s_u, q_u, k);
            if ex > 0.0 {
                let f = if ex > ex_prev { (-ex_prev / (ex - ex_prev)).clamp(0.0, 1.0) } else { 1.0 };
                let z_cb = z_prev + f * dz;
                // over open water the cumulus' cloud base is the mixed layer's top even where the parcel's speed vanished under it: the stable layers there are what
                // a closure shut by its own stability leaves (judgment, see `kprof`); the stop is kept for the dry parcel and over land
                return match z_stop {
                    Some(zs) if !(water && z_cb < 2000.0) => zs,
                    _ => z_cb,
                };
            }
            // the buoyancy and the kinetic energy
            let t_u = (s_u - g * zc(k)) / CP_D;
            let tv_u = t_u * (1.0 + (1.0 / EPS - 1.0) * q_u);
            let tv_e = self.m.t[idx] * (1.0 + (1.0 / EPS - 1.0) * self.m.qv[idx] - self.m.ql[idx] - self.m.qi[idx]);
            let b = g * (tv_u - tv_e) / tv_e;
            ke = (ke + b * dz) / (1.0 + 2.0 * eps * dz);
            if ke <= 0.0 && z_stop.is_none() {
                let f = (ke_prev / (ke_prev - ke).max(1e-12)).clamp(0.0, 1.0);
                z_stop = Some(z_prev + f * dz);
                if !water {
                    return z_stop.unwrap();
                }
            }
            ex_prev = ex;
            z_prev = z;
            ke_prev = ke;
        }
        z_stop.unwrap_or(z_prev)
    }

    /// (fifteenth pass, `mlcap`) The cloud base of column `c`'s own well-mixed air, m above the ground: the height at which the mass-weighted mean of the layers from the first to
    /// a layer's top (static energy and total water, as the turbulence mixes them) is saturated at that layer's top. The lowest such level is the layer a well-mixed subcloud layer
    /// can have (the moist, shallow state); a deeper layer's mean is drier and its own condensation level higher, so a layer deeper than that sits in a self-consistent dry state
    /// (the fourteenth pass). Linear in the saturation excess between the two interfaces; `f64::INFINITY` where the mean never saturates under the model's top.
    fn mixed_cloud_base(&self, c: usize, kg: usize, gnd: f64) -> f64 {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let r = &self.m.grid.reference;
        let g = self.world.g;
        let (mut ms, mut mq, mut mm) = (0.0f64, 0.0f64, 0.0f64);
        for k in kg..nz {
            let idx = k * nc + c;
            let z_lo = r.zf[k].max(gnd);
            let z_hi = r.zf[k + 1];
            let dm = r.rho[k] * (z_hi - z_lo);
            ms += dm * (CP_D * r.pi[k] * self.m.thil[idx] + g * 0.5 * (z_lo + z_hi));
            mq += dm * self.m.qt[idx];
            mm += dm;
            let (s, q) = (ms / mm, mq / mm);
            let ex = |z: f64| q - self.sat.q_sat((s - g * z) / CP_D, self.p_at(z));
            let (e_hi, e_lo) = (ex(z_hi), ex(z_lo));
            if e_hi > 0.0 {
                let f = if e_lo >= 0.0 { 0.0 } else { (-e_lo / (e_hi - e_lo)).clamp(0.0, 1.0) };
                return z_lo + f * (z_hi - z_lo) - gnd;
            }
        }
        f64::INFINITY
    }

    fn convection(&mut self, dt: f64) {
        let cmt = self.conv_cmt > 0.0 && self.conv_mf;
        if cmt {
            self.cmt_du.iter_mut().for_each(|x| *x = 0.0);
            self.cmt_dv.iter_mut().for_each(|x| *x = 0.0);
        }
        self.par_columns(|a, lo, hi| {
            a.convection_range(dt, lo, hi);
            Budget::default()
        });
        if cmt {
            // (twelfth pass, `cmt`) each column's change of the cell-centred wind goes on the faces, half from each of the two cells a face lies between
            let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
            for k in 0..nz {
                for c in 0..nc {
                    let idx = k * nc + c;
                    if self.m.grid.au[idx] > 0.0 {
                        let e = self.m.grid.ie[c] as usize;
                        self.m.u[idx] += 0.5 * (self.cmt_du[idx] + self.cmt_du[k * nc + e]);
                    }
                    if self.m.grid.av[idx] > 0.0 {
                        let n = self.m.grid.inn[c] as usize;
                        self.m.v[idx] += 0.5 * (self.cmt_dv[idx] + self.cmt_dv[k * nc + n]);
                    }
                }
            }
        }
    }

    fn convection_range(&mut self, dt: f64, lo: usize, hi: usize) {
        if self.conv_mf {
            self.mflux_range(dt, lo, hi);
            return;
        }
        if self.conv_sbm {
            self.sbm_range(dt, lo, hi);
            return;
        }
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let g = self.world.g;
        let f = 1.0 - exp(-dt / TAU_CONV);
        let r = self.m.grid.reference.clone();
        for c in lo..hi {
            let kg = self.m.grid.kg[c];
            if kg + 2 >= nz {
                continue;
            }
            let gnd = self.m.grid.ground[c];
            let zact = |k: usize| 0.5 * (r.zf[k].max(gnd) + r.zf[k + 1]);
            let i1 = kg * nc + c;
            let (th_p, qt_p) = (self.m.thil[i1] + PARCEL_EXCESS / r.pi[kg], self.m.qt[i1]);
            let mut ke = 0.0;
            let mut top = kg;
            for k in kg + 1..nz {
                let idx = k * nc + c;
                let m = adjust(&self.sat, th_p * r.pi[k], qt_p, r.p[k], self.m.rh_crit);
                let td_p = t_density(&m, 0.0);
                let td_e = self.m.t[idx] * (1.0 + (1.0 / EPS - 1.0) * self.m.qv[idx] - self.m.ql[idx] - self.m.qi[idx] - self.m.qr[idx] - self.m.qs[idx]);
                let b = g * (td_p - td_e) / td_e;
                ke += b * (zact(k) - zact(k - 1));
                if ke <= 0.0 {
                    break;
                }
                top = k;
            }
            if top < kg + 2 {
                continue;
            }
            // mix kg..=top toward the mass-weighted mean
            let (mut sm, mut sq, mut mt) = (0.0, 0.0, 0.0);
            for k in kg..=top {
                let idx = k * nc + c;
                let mass = r.rho[k] * self.m.grid.a[idx];
                sm += mass * (CP_D * r.pi[k] * self.m.thil[idx] + g * zact(k));
                sq += mass * self.m.qt[idx];
                mt += mass;
            }
            let (hm, qm) = (sm / mt, sq / mt);
            for k in kg..=top {
                let idx = k * nc + c;
                let h = CP_D * r.pi[k] * self.m.thil[idx] + g * zact(k);
                let hn = h + f * (hm - h);
                self.m.thil[idx] = (hn - g * zact(k)) / (CP_D * r.pi[k]);
                self.m.qt[idx] += f * (qm - self.m.qt[idx]);
            }
        }
    }

    /// Convection by the simplified Betts-Miller scheme (fourth pass; Frierson 2007, section 2, quoted in `source notes: atmos4-sbm.md`): a parcel of
    /// the lowest layer is lifted on its moist static energy (dry, then the pseudo-adiabat over liquid, its condensate falling out); from the ground to
    /// its level of zero buoyancy (virtual temperatures) the column's temperature and vapour relax over `SBM_TAU` to the parcel's temperature and
    /// `SBM_RH` of its saturation. Deep convection (both the drying's and the warming's precipitation positive): the reference temperature is shifted
    /// uniformly so the two are equal (enthalpy kept, eqs. 5-6), and the water the drying takes falls as rain (snow where the layer is under freezing,
    /// its heat of fusion given to the layer) from the layers it was taken from, through the microphysics' fall and evaporation. Otherwise the shallow
    /// scheme ("shallower"): the depth lowered to the deepest layer whose drying sums to nothing, the reference humidity and temperature shifted
    /// uniformly over it so no water is made and no enthalpy: moisture carried up, no rain.
    fn sbm_range(&mut self, dt: f64, lo: usize, hi: usize) {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let g = self.world.g;
        let r = self.m.grid.reference.clone();
        let rate = dt / SBM_TAU;
        let mut t = [0.0f64; NZ_MAX];
        let mut q = [0.0f64; NZ_MAX];
        let mut tv = [0.0f64; NZ_MAX];
        let mut m = [0.0f64; NZ_MAX];
        let mut tr = [0.0f64; NZ_MAX];
        let mut qrf = [0.0f64; NZ_MAX];
        for c in lo..hi {
            let kg = self.m.grid.kg[c];
            if kg + 2 >= nz {
                continue;
            }
            let gnd = self.m.grid.ground[c];
            let zact = |k: usize| 0.5 * (r.zf[k].max(gnd) + r.zf[k + 1]);
            for k in kg..nz {
                let idx = k * nc + c;
                let st = adjust(&self.sat, self.m.thil[idx] * r.pi[k], self.m.qt[idx], r.p[k], self.m.rh_crit);
                t[k] = st.t;
                q[k] = st.qv;
                tv[k] = st.t * (1.0 + (1.0 / EPS - 1.0) * st.qv - st.ql - st.qi);
                m[k] = r.rho[k] * self.m.grid.a[idx];
            }
            // the parcel: moist static energy of the lowest layer kept
            let (q0, z0) = (q[kg], zact(kg));
            let h0 = CP_D * t[kg] + g * z0 + L_V * q0;
            let mut lzb = kg;
            let mut tp = t[kg];
            for k in kg + 1..nz {
                let (z, p) = (zact(k), r.p[k]);
                let t_dry = (h0 - g * z - L_V * q0) / CP_D;
                let (tk, qk) = if self.sat.q_sat_liq(t_dry, p) >= q0 {
                    (t_dry, q0)
                } else {
                    tp = tp.min(t_dry.max(150.0)).max(150.0);
                    for _ in 0..30 {
                        let qs = self.sat.q_sat_liq(tp, p);
                        let f = CP_D * tp + g * z + L_V * qs - h0;
                        let df = CP_D + L_V * (self.sat.q_sat_liq(tp + 0.01, p) - qs) / 0.01;
                        let step = f / df;
                        tp -= step;
                        if step.abs() < 1e-6 {
                            break;
                        }
                    }
                    (tp, self.sat.q_sat_liq(tp, p))
                };
                tr[k] = tk;
                // (fifth pass) of the model's own saturation (`Sat::q_sat`: over ice where its cloud is ice), as the cloud scheme sees it; the first four
                // passes took it over liquid, which high in the troposphere is at or over ice saturation (0.7 of liquid's is 0.97 of ice's at 240 K and 1.06 at 230 K (Murphy & Koop), over the
                // cloud's threshold) and kept a thin cirrus deck on the convecting column (`sbm_liq` brings it back)
                qrf[k] = SBM_RH * if self.sbm_liq { self.sat.q_sat_liq(tk, p) } else { self.sat.q_sat(tk, p) };
                if tk * (1.0 + (1.0 / EPS - 1.0) * qk) > tv[k] {
                    lzb = k;
                }
            }
            if lzb < kg + 1 {
                if !self.diag_conv.is_empty() {
                    self.diag_conv[DIAG_CONV * c + 4] += 1.0;
                }
                continue;
            }
            tr[kg] = t[kg];
            qrf[kg] = SBM_RH * if self.sbm_liq { self.sat.q_sat_liq(t[kg], r.p[kg]) } else { self.sat.q_sat(t[kg], r.p[kg]) };
            // first guess: the precipitation of the drying and of the warming over the depth, kg/m2 per unit of the relaxation
            let (mut pq, mut pt, mut mt) = (0.0, 0.0, 0.0);
            for k in kg..=lzb {
                pq += (q[k] - qrf[k]) * m[k];
                pt += CP_D * (tr[k] - t[k]) * m[k] / L_V;
                mt += m[k];
            }
            let mut top = lzb;
            let mut deep = false;
            if pq > 0.0 && pt > 0.0 {
                // enthalpy kept: the reference temperature shifted uniformly so the warming's precipitation is the drying's (eqs. 5-6)
                let shift = (L_V * pq - CP_D * (pt * L_V / CP_D)) / (CP_D * mt);
                for k in kg..=lzb {
                    tr[k] += shift;
                }
                deep = pq > 0.0;
            }
            if !deep {
                // shallow: the deepest layer whose drying sums to nothing (from the ground up, the last level where the running sum of q - qref is still >= 0)
                let mut cum = 0.0;
                top = kg;
                for k in kg..=lzb {
                    cum += (q[k] - qrf[k]) * m[k];
                    if cum >= 0.0 {
                        top = k;
                    }
                }
                if top < kg + 1 {
                    continue;
                }
                let (mut sq, mut st, mut mm) = (0.0, 0.0, 0.0);
                for k in kg..=top {
                    sq += (q[k] - qrf[k]) * m[k];
                    st += (t[k] - tr[k]) * m[k];
                    mm += m[k];
                }
                for k in kg..=top {
                    qrf[k] += sq / mm;
                    tr[k] += st / mm;
                }
            }
            // relax, and make the rain
            let mut taken = 0.0;
            for k in kg..=top {
                taken += ((q[k] - qrf[k]) * rate).max(0.0) * m[k];
            }
            let net: f64 = (kg..=top).map(|k| (q[k] - qrf[k]) * rate * m[k]).sum();
            if !self.diag_conv.is_empty() {
                let d = &mut self.diag_conv[DIAG_CONV * c..DIAG_CONV * (c + 1)];
                if deep && net > 0.0 {
                    d[0] += net;
                    d[2] += 1.0;
                } else {
                    d[3] += 1.0;
                }
            }
            for k in kg..=top {
                let idx = k * nc + c;
                let dq = -(q[k] - qrf[k]) * rate;
                let dtk = -(t[k] - tr[k]) * rate;
                self.m.qt[idx] = (self.m.qt[idx] + dq).max(0.0);
                let mut dth = dtk / r.pi[k];
                if deep && net > 0.0 && dq < 0.0 {
                    let fall = net * (-dq * m[k]) / taken / m[k];
                    if t[k] < T_TRIPLE {
                        self.m.qs[idx] += fall;
                        dth += L_F * fall / (CP_D * r.pi[k]);
                    } else {
                        self.m.qr[idx] += fall;
                    }
                }
                self.m.thil[idx] += dth;
            }
        }
    }

    /// (sixth pass) The convection's detrained cloud in one column over `dt`: the anvil's ice (`Model::qa`), the liquid cloud (`Model::qw`) and their
    /// cover (`Model::ca`), by the IFS cloud scheme's terms (Cy47r1 Part IV ch. 7, `source notes: atmos6-anvil.md`): the cloud's edges eroded by
    /// the air around it, E2 = alpha a (1 - a) K (q_s - q_v), alpha 0.333, K 1e-5 1/s, 1e-4 under shallow convection (eq. 7.48; the condensate
    /// evaporating into the cell's vapour), the cover shrinking by E2 over the in-cloud condensate (7.49); the ice aggregating into snow by Sundqvist's
    /// law with Lin et al.'s rate, c0 = 1e-3 exp(0.03 (T - 273.15)) 1/s, q_crit 3e-5 kg/kg (7.50, 7.56); the liquid turning to rain by Sundqvist's law,
    /// c0 1.67e-4 1/s, q_crit 0.25 g/kg over the sea and 0.55 over land (7.50-7.52, without the collection factor F1: judgment, the rain falling
    /// through is not tracked per cover); the ice settling at 0.13 m/s (7.2.4 (i)) into the layer below (into its snow where that layer is over
    /// freezing). Liquid carried into air under freezing freezes into the anvil's ice, ice into air over it melts into the liquid (judgment: at once).
    pub(super) fn anvil_column(&mut self, dt: f64, c: usize) {
        const ALPHA: f64 = 0.333;
        const K_EROSION: f64 = 1.0e-5;
        const K_EROSION_SHALLOW: f64 = 1.0e-4;
        const QI_CRIT: f64 = 3.0e-5;
        const C0_LIQ: f64 = 1.67e-4;
        const QL_CRIT_SEA: f64 = 0.25e-3;
        const QL_CRIT_LAND: f64 = 0.55e-3;
        const V_ICE: f64 = 0.13;
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let kg = self.m.grid.kg[c];
        let k_er = if self.conv_kind[c] == 1 { K_EROSION_SHALLOW } else { K_EROSION };
        let ql_crit = if self.s.kind[c] == Kind::Land { QL_CRIT_LAND } else { QL_CRIT_SEA };
        let mut fall_in = 0.0; // kg/m2 of anvil ice settling into the layer from above over dt
        // (eighth pass) the cover of the layer above and its ice's fall speed, for PC2's overhang
        let (mut a_above, mut v_above) = (0.0f64, 0.0f64);
        let book = !self.anvil_book.is_empty();
        let mut bk = [0.0f64; ANVIL_BOOK];
        if self.anvil_hw && self.ice_vt.is_empty() {
            // made once, before the threads (`ensure_ice_tables` in `step`); here only for a caller that skipped it
            panic!("anvil ice tables not made: call ensure_ice_tables first");
        }
        // (seventh pass) the precipitation falling into the layer from the one above, kg/m2/s (the resolved rain and snow and the convection's, at the
        // microphysics' speeds), for the collection of the detrained liquid by what falls through it (7.53)
        let gscale = sqrt(self.world.g / G_EARTH);
        let mut p_above = 0.0f64;
        for k in (kg..nz).rev() {
            let idx = k * nc + c;
            let (p, pi) = (self.m.grid.reference.p[k], self.m.grid.reference.pi[k]);
            let mass = self.m.grid.reference.rho[k] * self.m.grid.a[idx];
            if mass <= 0.0 {
                continue;
            }
            let p_in = p_above;
            {
                let rho = self.m.grid.reference.rho[k];
                let sc = sqrt(RHO_FALL_REF / rho) * gscale;
                let rc = 1e-3 * rho * self.m.qr[idx];
                let vr = if rc > 0.0 { (36.34 * pow(rc, 0.1364) * sc).min(15.0) } else { 0.0 };
                p_above = rho * (self.m.qr[idx] * vr + (self.m.qs[idx] + self.m.qsc[idx]) * SNOW_FALL * sc + self.m.qrc[idx] * conv_rain_speed(rho, self.m.qrc[idx], sc));
            }
            let t = self.m.t[idx];
            let cold = t < T_TRIPLE;
            // what settles in from above: anvil ice in cold air, snow in warm
            if fall_in > 0.0 {
                if cold {
                    // (eighth pass) PC2's overhang (CF1): the ice falling in spreads the cover by O = max(C_above - C, 0) (PC2's option without the shear
                    // term w dz / v_i), times the share of the layer the fall fills in the step, min(v dt / dz, 1); never over the clear part
                    if self.anvil_ovh && v_above > 0.0 {
                        let a0 = if self.m.qa[idx] + self.m.qw[idx] > 1e-12 { self.m.ca[idx] } else { 0.0 };
                        let dz = self.m.grid.a[idx].max(1.0);
                        let o = (a_above - a0).clamp(0.0, 1.0);
                        let da = (o * (v_above * dt / dz).min(1.0)).min(1.0 - a0);
                        self.m.ca[idx] = a0 + da.max(0.0);
                    }
                    self.m.qa[idx] += fall_in / mass;
                } else {
                    self.m.qs[idx] += fall_in / mass;
                    bk[5] += fall_in;
                }
                fall_in = 0.0;
            }
            // the phase follows the air (all of the other phase moves, a round-off undershoot of the advection too)
            if cold && self.m.qw[idx] != 0.0 {
                let x = self.m.qw[idx];
                self.m.qw[idx] = 0.0;
                self.m.qa[idx] += x;
                self.m.thil[idx] += L_F * x / (CP_D * pi);
            } else if !cold && self.m.qa[idx] != 0.0 {
                let x = self.m.qa[idx];
                self.m.qa[idx] = 0.0;
                self.m.qw[idx] += x;
                self.m.thil[idx] -= L_F * x / (CP_D * pi);
            }
            let (mut qc, lat) = if cold { (self.m.qa[idx], L_S) } else { (self.m.qw[idx], L_V) };
            // (seventh pass) the saturation humidity's rise since the last call, for E1 (7.46); kept for every layer, cloudy or not
            let mut dqs_up = 0.0;
            if self.anvil_e1 {
                let qs_now = if cold { self.sat.q_sat(t, p) } else { self.sat.q_sat_liq(t, p) };
                let prev = self.anvil_qsat[idx];
                if prev > 0.0 {
                    dqs_up = (qs_now - prev).max(0.0);
                }
                self.anvil_qsat[idx] = qs_now;
            }
            if qc <= 1e-12 {
                // a trace (or a round-off undershoot) goes back to the vapour, its latent heat with it
                bk[2] += qc * mass;
                a_above = 0.0;
                v_above = 0.0;
                self.m.qt[idx] += qc;
                self.m.thil[idx] -= lat * qc / (CP_D * pi);
                self.m.qa[idx] = 0.0;
                self.m.qw[idx] = 0.0;
                self.m.ca[idx] = 0.0;
                continue;
            }
            let mut a = self.m.ca[idx].clamp(1e-3, 1.0);
            // (eighth pass) the vapour this call gives back before the sublimation (E1, E2), so the sublimation sees the cell's vapour as it is
            let mut qv_add = 0.0;
            // (seventh pass) evaporation as the air warms, E1 = a dq_sat/dt (7.46): the in-cloud condensate thins, the cover stays (7.47)
            if dqs_up > 0.0 {
                let e1 = (a * dqs_up).min(qc);
                bk[2] += e1 * mass;
                qv_add += e1;
                qc -= e1;
                self.m.qt[idx] += e1;
                self.m.thil[idx] -= lat * e1 / (CP_D * pi);
            }
            // erosion of the edges (7.48-7.49)
            let qsat = if cold { self.sat.q_sat(t, p) } else { self.sat.q_sat_liq(t, p) };
            let def = (qsat - self.m.qv[idx]).max(0.0);
            let e2 = (ALPHA * a * (1.0 - a) * k_er * def * dt).min(qc);
            if e2 > 0.0 {
                let q_cld = qc / a;
                a = (a - e2 / q_cld).max(0.0);
                bk[1] += e2 * mass;
                qv_add += e2;
                qc -= e2;
                self.m.qt[idx] += e2;
                self.m.thil[idx] -= lat * e2 / (CP_D * pi);
            }
            // conversion into precipitation in the cloudy part (7.50, 7.56)
            if qc > 0.0 && a > 0.0 {
                let q_cld = qc / a;
                // F1 = 1 + b1 sqrt(P_loc), b1 = 100 (kg/m2/s)^-0.5 (7.51-7.53), P_loc the precipitation falling in over the cloud's cover (judgment:
                // the rain from above falls on the cloud's own share of the cell); the sixth pass took F1 = 1
                const B1: f64 = 100.0;
                let f1 = if self.anvil_f1 { 1.0 + B1 * sqrt(p_in.max(0.0) / a) } else { 1.0 };
                let (c0, crit) = if cold { (1.0e-3 * exp(0.03 * (t - 273.15)), QI_CRIT) } else { (C0_LIQ * f1, ql_crit / f1) };
                let rate = c0 * (1.0 - exp(-(q_cld / crit) * (q_cld / crit)));
                let to_p = qc * (1.0 - exp(-rate * dt));
                bk[4] += to_p * mass;
                qc -= to_p;
                if cold {
                    self.m.qs[idx] += to_p;
                } else {
                    self.m.qr[idx] += to_p;
                }
            }
            // (eighth pass) the ice sublimes where the cell's air is under ice saturation (`anvil_sub`): the diffusional loss of its particles,
            // dq/dt = N C 4 pi (S_i - 1) / (rho (A'' + B'')) (IFS Cy47r1 eqs. 7.34-7.36, with N C of the measured particles, `ice_fall_and_capacity`), in
            // the subliming part of the cover, A_ice2 = A_ice - A_ice1 with A_ice1 = A_ice / 2 + (q_v - q_sat,ice) / (2 b_i) (PC2, CF1; judgment: the
            // cell's mean vapour stands for the ice region's), and the cover shrinks by PC2's law, dC = A2 (1 + dq / (q A2 / C))^0.5 - A2
            if cold && self.anvil_sub && qc > 1e-12 && a > 0.0 {
                let qv = self.m.qv[idx] + qv_add;
                let qsi = self.sat.q_sat(t, p);
                if qv < qsi {
                    let qsl = self.sat.q_sat_liq(t, p);
                    let b_i = ((1.0 - self.m.rh_crit) * qsl * (1.0 - 0.5 * qc / (PC2_I * qsl))).max(1e-12);
                    let a1 = (0.5 * a + 0.5 * (qv - qsi) / b_i).clamp(0.0, a);
                    let a2 = a - a1;
                    if a2 > 0.0 {
                        let rho = self.m.grid.reference.rho[k];
                        let q_cld = qc / a;
                        let (_, ncap) = self.ice_lookup(k, t, rho * q_cld);
                        let tc = t - 273.15;
                        let ka = K_AIR0 + K_AIR1 * tc;
                        let esi = self.sat.e_ice(t);
                        let aa = L_S / (ka * t) * (L_S / (R_V * t) - 1.0);
                        let bb = R_V * t / (CHI_P / p * esi);
                        // the in-cloud ice's relative loss rate, 1/s, and the loss over the step in the subliming part, never past the ice saturation
                        let k_rel = 4.0 * std::f64::consts::PI * ncap * (1.0 - qv / qsi) / (rho * (aa + bb)) / q_cld;
                        let q2 = qc * a2 / a;
                        let ds = (q2 * (1.0 - exp(-k_rel * dt))).min(qsi - qv).max(0.0);
                        if ds > 0.0 {
                            let da = a2 * sqrt((1.0 - ds / q2).max(0.0)) - a2;
                            a = (a + da).max(0.0);
                            qc -= ds;
                            bk[3] += ds * mass;
                            self.m.qt[idx] += ds;
                            self.m.thil[idx] -= L_S * ds / (CP_D * pi);
                        }
                    }
                }
            }
            // the ice settles (the cover stays: the in-cloud ice thins; PC2, CF1): at the measured ice's mass-weighted speed (`anvil_hw`) or the IFS's
            // fixed 0.13 m/s
            v_above = 0.0;
            if cold && k > kg && qc > 0.0 && a > 0.0 {
                let dz = self.m.grid.a[idx].max(1.0);
                let v = if self.anvil_hw { self.ice_lookup(k, t, self.m.grid.reference.rho[k] * qc / a).0 } else { V_ICE };
                let out = qc * (1.0 - exp(-v * dt / dz));
                qc -= out;
                fall_in = out * mass;
                v_above = v;
            }
            if qc <= 1e-12 || a <= 0.0 {
                // what is left of a vanished cover goes back to the vapour
                bk[2] += qc.max(0.0) * mass;
                self.m.qt[idx] += qc.max(0.0);
                self.m.thil[idx] -= lat * qc.max(0.0) / (CP_D * pi);
                qc = 0.0;
                a = 0.0;
            }
            if cold {
                self.m.qa[idx] = qc;
            } else {
                self.m.qw[idx] = qc;
            }
            self.m.ca[idx] = a;
            a_above = a;
            bk[6] += a * dt;
        }
        if book {
            for (q, x) in bk.iter().enumerate() {
                self.anvil_book[ANVIL_BOOK * c + q] += x;
            }
        }
    }

    /// The reference pressure at a height, Pa.
    pub fn p_at(&self, z: f64) -> f64 {
        let r = &self.m.grid.reference;
        // between the layer mids, in log, with the lowest layer extended down by the scale of the air
        let zc = &r.zc;
        let n = zc.len();
        if z <= zc[0] {
            let h = R_D * r.t[0] / r.g;
            return r.p[0] * exp((zc[0] - z) / h);
        }
        let mut k = 0;
        while k + 2 < n && zc[k + 1] < z {
            k += 1;
        }
        let f = ((z - zc[k]) / (zc[k + 1] - zc[k])).clamp(0.0, 1.0);
        exp(log(r.p[k]) * (1.0 - f) + log(r.p[k + 1]) * f)
    }

    fn mix_momentum(&mut self, dt: f64, kz: &[f64], cdv: &[f64]) {
        self.par_columns(|a, lo, hi| {
            a.mix_momentum_range(dt, lo, hi, kz, cdv);
            Budget::default()
        });
    }

    fn mix_momentum_range(&mut self, dt: f64, lo: usize, hi: usize, kz: &[f64], cdv: &[f64]) {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let g = &self.m.grid;
        let r = &g.reference;
        let mut a = [0.0f64; NZ_MAX];
        let mut b = [0.0f64; NZ_MAX];
        let mut cc = [0.0f64; NZ_MAX];
        let mut d = [0.0f64; NZ_MAX];
        for dir in 0..2 {
            for c in lo..hi {
                let n2 = if dir == 0 { g.ie[c] as usize } else { g.inn[c] as usize };
                let open = |k: usize| if dir == 0 { g.au[k * nc + c] } else { g.av[k * nc + c] };
                let kgf = (0..nz).find(|&k| open(k) > 0.0);
                let kgf = match kgf {
                    Some(k) => k,
                    None => continue,
                };
                let n = nz - kgf;
                if n == 0 {
                    continue;
                }
                for l in 0..n {
                    let k = kgf + l;
                    let mass = r.rho[k] * open(k);
                    let g_lo = if l > 0 {
                        let kk = 0.5 * (kz[k * nc + c] + kz[k * nc + n2]);
                        r.rho_f[k] * kk / (0.5 * (r.dz[k] + r.dz[k - 1]))
                    } else {
                        0.0
                    };
                    let g_hi = if k + 1 < nz {
                        let kk = 0.5 * (kz[(k + 1) * nc + c] + kz[(k + 1) * nc + n2]);
                        r.rho_f[k + 1] * kk / (0.5 * (r.dz[k] + r.dz[k + 1]))
                    } else {
                        0.0
                    };
                    let drag = if l == 0 { r.rho[k] * 0.5 * (cdv[c] + cdv[n2]) } else { 0.0 };
                    a[l] = -dt * g_lo / mass;
                    cc[l] = -dt * g_hi / mass;
                    b[l] = 1.0 + dt * (g_lo + g_hi + drag) / mass;
                    d[l] = if dir == 0 { self.m.u[k * nc + c] } else { self.m.v[k * nc + c] };
                }
                thomas(&mut a[..n], &mut b[..n], &mut cc[..n], &mut d[..n], n);
                for l in 0..n {
                    let k = kgf + l;
                    if dir == 0 {
                        self.m.u[k * nc + c] = d[l];
                    } else {
                        self.m.v[k * nc + c] = d[l];
                    }
                }
            }
        }
    }

    /// Cloud into rain and snow, rain and snow evaporating, melting and freezing, and their fall.
    fn microphysics(&mut self, dt: f64) {
        if self.conv_mf && (self.anvil_hw || self.anvil_sub) {
            self.ensure_ice_tables();
        }
        self.par_columns(|a, lo, hi| a.microphysics_range(dt, lo, hi));
    }

    fn microphysics_range(&mut self, dt: f64, lo: usize, hi: usize) -> Budget {
        let mut bud = Budget::default();
        let (nx, ny, nz, nc) = (self.m.grid.nx, self.m.grid.ny, self.m.grid.nz, self.m.grid.nc);
        let gscale = sqrt(self.world.g / G_EARTH);
        for c in lo..hi {
            let kg = self.m.grid.kg[c];
            let a_col = self.m.grid.area(c / nx);
            // (sixth pass) the convection's anvil: its edges eroded, its ice aggregated to snow and settling (`anvil_column`)
            if self.conv_mf {
                self.anvil_column(dt, c);
            }
            // (eighth pass, `strat_pf`) the falling rain and snow's share of the cell, from the cloud's cover above by maximum-random overlap (IFS
            // Cy47r1 eq. 7.66, at least 10 % where it falls: the text after 7.67), and the cell's cloud cover; `PF_NONE` where it is off
            let mut pf = [(PF_NONE, 0.0f64); NZ_MAX];
            if self.strat_pf {
                let (mut ap, mut a_up) = (0.0f64, 0.0f64);
                for k in (kg..nz).rev() {
                    let idx = k * nc + c;
                    let a = self.rad_cover(idx, k);
                    ap = 1.0 - (1.0 - ap) * (1.0 - a.max(a_up)) / (1.0 - a_up.min(1.0 - 1e-6));
                    a_up = a;
                    if self.m.qr[idx] + self.m.qs[idx] > 0.0 {
                        ap = ap.max(PF_MIN);
                    }
                    pf[k] = (ap.clamp(0.0, 1.0), a);
                }
            }
            // ---- conversions, cell by cell ----
            for k in kg..nz {
                let idx = k * nc + c;
                let (rho, p, pi) = (self.m.grid.reference.rho[k], self.m.grid.reference.p[k], self.m.grid.reference.pi[k]);
                let (t, qv) = (self.m.t[idx], self.m.qv[idx]);
                let (mut ql, mut qi) = (self.m.ql[idx], self.m.qi[idx]);
                let (mut qr, mut qs) = (self.m.qr[idx], self.m.qs[idx]);
                let mut dth = 0.0; // change of the ice-liquid temperature, K
                let mut dqt = 0.0;
                // accretion of cloud by what falls through it
                if ql + qi > 1e-12 && (qr > 1e-12 || qs > 1e-12) {
                    let (fr, fs) = (1.0 - 1.0 / (1.0 + ACCR_RATE * dt * pow(qr.max(0.0), ACCR_EXP)), 1.0 - 1.0 / (1.0 + ACCR_RATE * dt * pow(qs.max(0.0), ACCR_EXP)));
                    // rain takes liquid cloud; snow takes ice by aggregation and liquid by riming
                    let from_l_r = ql * fr;
                    let from_i_s = qi * fs;
                    let from_l_s = (ql - from_l_r) * fs;
                    ql -= from_l_r + from_l_s;
                    qi -= from_i_s;
                    qr += from_l_r;
                    qs += from_i_s + from_l_s;
                    dth += (L_V * from_l_r + L_S * from_i_s + L_S * from_l_s) / CP_D;
                    dqt -= from_l_r + from_i_s + from_l_s;
                    bud.accretion += (from_l_r + from_i_s + from_l_s) * self.m.grid.cell_mass(k, c);
                }
                if self.conv_tau > 0.0 {
                    // the conversion of cloud into what falls, linear in the cloud water with the time tau_c (Smith & Barstad 2004, eqs. 1-4: "the conversion of
                    // cloud water to hydrometeors" at q_c / tau_c, no threshold; the time from the growth of drops and of ice to a size that falls: Roe & Baker 2006
                    // appendix B, 600-1000 s for drops, Barstad & Smith 2005 table 8, under 1000 s at the cold sites; `source notes: atmos3-orographic.md`).
                    // Above freezing the liquid becomes rain; below it the cloud becomes snow (the ice process: crystals grow on the supercooled water and rime it), so
                    // cold cloud falls at the snow's speed and drifts with the wind, over a range's crest into its lee.
                    let f = 1.0 - exp(-dt / self.conv_tau);
                    let (cl, ci) = (ql * f, qi * f);
                    ql -= cl;
                    qi -= ci;
                    if t >= T_TRIPLE {
                        qr += cl;
                        qs += ci;
                        dth += (L_V * cl + L_S * ci) / CP_D;
                    } else {
                        qs += cl + ci;
                        dth += L_S * (cl + ci) / CP_D;
                    }
                    dqt -= cl + ci;
                    bud.autoconv += (cl + ci) * self.m.grid.cell_mass(k, c);
                } else {
                    // the first pass's Kessler autoconversion above a cloud-water density threshold
                    let q0 = AUTO_LWC / rho;
                    let aut_l = (ql - q0).max(0.0) * (1.0 - exp(-AUTO_RATE * dt));
                    let aut_i = (qi - 0.25 * q0).max(0.0) * (1.0 - exp(-AUTO_RATE * dt));
                    ql -= aut_l;
                    qi -= aut_i;
                    qr += aut_l;
                    qs += aut_i;
                    dth += (L_V * aut_l + L_S * aut_i) / CP_D;
                    dqt -= aut_l + aut_i;
                    bud.autoconv += (aut_l + aut_i) * self.m.grid.cell_mass(k, c);
                }
                // melting and freezing
                if qs > 1e-14 && t > T_TRIPLE {
                    let melt = qs.min(CP_D * (t - T_TRIPLE) / L_F * (dt / TAU_MELT).min(1.0));
                    qs -= melt;
                    qr += melt;
                    dth -= L_F * melt / CP_D;
                }
                if qr > 1e-14 && t < T_FREEZE_RAIN {
                    let fr = qr * (dt / TAU_FREEZE).min(1.0);
                    qr -= fr;
                    qs += fr;
                    dth += L_F * fr / CP_D;
                }
                // (eighth pass, `strat_pf`) the IFS's evaporation of rain and sublimation of snow (Cy47r1 7.2.4 k-l): only in the clear-sky part of the
                // precipitation's share, a_P^clr = a_P - a (7.67), at the rain's density inside that share (7.71), and only up to the grid-mean
                // humidity RH_crit,EP = 0.7 + 0.3 a_P^clr / (1 - a) (7.78); the kernel stays the Kessler/WRF one below
                let (ap, a_cl) = pf[k];
                if ap != PF_NONE {
                    let a_clr = (ap - a_cl).max(0.0);
                    if (qr > 1e-14 || qs > 1e-14) && a_clr > 0.0 && a_cl < 1.0 {
                        let qvs = self.sat.q_sat(t, p);
                        let rhc = 0.7 + 0.3 * a_clr / (1.0 - a_cl);
                        let def = rhc * qvs - qv;
                        if def > 0.0 {
                            let kern = |rc: f64| -> f64 {
                                if rc <= 0.0 {
                                    return 0.0;
                                }
                                (1.6 + 124.9 * pow(rc, 0.2046)) * pow(rc, 0.525) / (2.55e8 / (p * qvs) + 5.4e5)
                            };
                            let (rc_r, rc_s) = (1e-3 * rho * qr / ap, 1e-3 * rho * qs / ap);
                            let rate = a_clr * (kern(rc_r) + kern(rc_s)) * (qvs - qv) / (1e-3 * rho * qvs);
                            let lim = def / (1.0 + L_V * L_V * qvs / (CP_D * R_V * t * t));
                            let ev = (rate * dt).min(lim).min(qr + qs);
                            let (er, es) = (ev * qr / (qr + qs), ev * qs / (qr + qs));
                            qr -= er;
                            qs -= es;
                            dqt += ev;
                            bud.rain_evap += ev * self.m.grid.cell_mass(k, c);
                            dth -= (L_V * er + L_S * es) / CP_D;
                        }
                    }
                } else if (qr > 1e-14 || qs > 1e-14) && ql + qi < 1e-9 {
                    // evaporation into air under saturation (Kessler/WRF form)
                    let qvs = self.sat.q_sat(t, p);
                    if qvs > qv {
                        let rc_r = 1e-3 * rho * qr;
                        let rc_s = 1e-3 * rho * qs;
                        let kern = |rc: f64| -> f64 {
                            if rc <= 0.0 {
                                return 0.0;
                            }
                            (1.6 + 124.9 * pow(rc, 0.2046)) * pow(rc, 0.525) / (2.55e8 / (p * qvs) + 5.4e5)
                        };
                        let deficit = qvs - qv;
                        let rate = (kern(rc_r) + kern(rc_s)) * deficit / (1e-3 * rho * qvs);
                        // never past saturation: the air cools as it drinks
                        let lp = L_V;
                        let lim = deficit / (1.0 + lp * lp * qvs / (CP_D * R_V * t * t));
                        let ev = (rate * dt).min(lim).min(qr + qs);
                        let (er, es) = (ev * qr / (qr + qs), ev * qs / (qr + qs));
                        qr -= er;
                        qs -= es;
                        dqt += ev;
                        bud.rain_evap += ev * self.m.grid.cell_mass(k, c);
                        dth -= (L_V * er + L_S * es) / CP_D;
                    }
                }
                // (seventh pass) the convection's falling rain and snow (`Model::qrc`, `qsc`): the snow melts where the air is over freezing (C17), and under
                // the column's convective cloud base, or anywhere it has drifted out of a convecting column, both evaporate into air drier than RH_cr in
                // the shaft's 5 % of the cell (C12; not inside the cell's own cloud)
                let (mut qrc, mut qsc) = (self.m.qrc[idx], self.m.qsc[idx]);
                if qsc > 1e-14 && t > T_TRIPLE {
                    let tau_m = super::mflux::TAU_MELT_M / (1.0 + 0.5 * (t - T_TRIPLE));
                    let melt = qsc.min(CP_D * (t - T_TRIPLE) / L_F * (dt / tau_m).min(1.0));
                    qsc -= melt;
                    qrc += melt;
                    dth -= L_F * melt / CP_D;
                }
                let zc_k = 0.5 * (self.m.grid.reference.zf[k].max(self.m.grid.ground[c]) + self.m.grid.reference.zf[k + 1]);
                if qrc + qsc > 1e-14 && ql + qi < 1e-9 && zc_k < self.conv_base[c] {
                    use super::mflux::{C_CONV, K_A1, K_A2, K_A3, RH_CR_LAND, RH_CR_SEA};
                    let qvs = self.sat.q_sat(t, p);
                    let rhc = if self.s.kind[c] == Kind::Land { RH_CR_LAND } else { RH_CR_SEA };
                    let def = rhc * qvs - qv;
                    if def > 0.0 {
                        // the flux falling through the layer, kg/m2/s, at the speeds of the fall below
                        let sc = sqrt(RHO_FALL_REF / rho) * gscale;
                        let flux = rho * (qrc * conv_rain_speed(rho, qrc, sc) + qsc * SNOW_FALL * sc);
                        let rate = C_CONV * K_A1 * def * pow(flux / C_CONV * sqrt(p / self.m.grid.reference.p_surface) / K_A2, K_A3);
                        let lim = def / (1.0 + L_V * L_V * qvs / (CP_D * R_V * t * t));
                        let ev = (rate * dt).min(lim).min(qrc + qsc);
                        if ev > 0.0 {
                            let er = ev * qrc / (qrc + qsc);
                            qrc -= er;
                            qsc -= ev - er;
                            dqt += ev;
                            bud.rain_evap += ev * self.m.grid.cell_mass(k, c);
                            dth -= (L_V * er + L_S * (ev - er)) / CP_D;
                            if !self.diag_conv.is_empty() {
                                self.diag_conv[DIAG_CONV * c + 6] += ev * self.m.grid.cell_mass(k, c) / self.m.grid.area(c / nx);
                            }
                        }
                    }
                }
                self.m.qrc[idx] = qrc.max(0.0);
                self.m.qsc[idx] = qsc.max(0.0);
                self.m.ql[idx] = ql;
                self.m.qi[idx] = qi;
                self.m.qr[idx] = qr.max(0.0);
                self.m.qs[idx] = qs.max(0.0);
                self.m.qt[idx] = (self.m.qt[idx] + dqt).max(0.0);
                self.m.thil[idx] += dth / pi;
            }
            // ---- fall ----
            let mut rain_sfc = 0.0;
            let mut snow_sfc = 0.0;
            // substeps so no drop crosses more than 0.9 of a cell
            let mut vmax: f64 = 0.0;
            let mut vr = [0.0f64; NZ_MAX];
            let mut vrc = [0.0f64; NZ_MAX];
            for k in kg..nz {
                let idx = k * nc + c;
                let rho = self.m.grid.reference.rho[k];
                let sc = sqrt(RHO_FALL_REF / rho) * gscale;
                let rc = 1e-3 * rho * self.m.qr[idx];
                vr[k] = if rc > 0.0 { (36.34 * pow(rc, 0.1364) * sc).min(15.0) } else { 0.0 };
                vrc[k] = conv_rain_speed(rho, self.m.qrc[idx], sc);
                vmax = vmax.max(vr[k]).max(vrc[k]).max(SNOW_FALL * sc);
            }
            let dzmin = (kg..nz).map(|k| self.m.grid.a[k * nc + c].min(self.m.grid.reference.dz[k])).fold(f64::INFINITY, f64::min).max(10.0);
            let nsub = ((vmax * dt / (0.9 * dzmin)).ceil() as usize).max(1);
            let h = dt / nsub as f64;
            for _ in 0..nsub {
                // flux down out of each cell, kg/m2/s, then update from the top down
                let mut f_in_r = 0.0;
                let mut f_in_s = 0.0;
                let (mut f_in_rc, mut f_in_sc) = (0.0, 0.0);
                for k in (kg..nz).rev() {
                    let idx = k * nc + c;
                    let rho = self.m.grid.reference.rho[k];
                    let mass = rho * self.m.grid.a[idx];
                    let sc = sqrt(RHO_FALL_REF / rho) * gscale;
                    let fr = (rho * self.m.qr[idx] * vr[k]).min(mass * self.m.qr[idx] / h);
                    let fs = (rho * self.m.qs[idx] * SNOW_FALL * sc).min(mass * self.m.qs[idx] / h);
                    self.m.qr[idx] += h * (f_in_r - fr) / mass;
                    self.m.qs[idx] += h * (f_in_s - fs) / mass;
                    f_in_r = fr;
                    f_in_s = fs;
                    let frc = (rho * self.m.qrc[idx] * vrc[k]).min(mass * self.m.qrc[idx] / h);
                    let fsc = (rho * self.m.qsc[idx] * SNOW_FALL * sc).min(mass * self.m.qsc[idx] / h);
                    self.m.qrc[idx] += h * (f_in_rc - frc) / mass;
                    self.m.qsc[idx] += h * (f_in_sc - fsc) / mass;
                    f_in_rc = frc;
                    f_in_sc = fsc;
                }
                rain_sfc += (f_in_r + f_in_rc) * h;
                snow_sfc += (f_in_s + f_in_sc) * h;
                self.conv_total[c] += (f_in_rc + f_in_sc) * h;
                if !self.diag_conv.is_empty() {
                    self.diag_conv[DIAG_CONV * c + 7] += (f_in_rc + f_in_sc) * h;
                }
            }
            // (sixth pass) the convection's rain and snow that reached the ground in this call
            rain_sfc += self.conv_rain[c];
            snow_sfc += self.conv_snow[c];
            self.conv_total[c] += self.conv_rain[c] + self.conv_snow[c];
            self.conv_rain[c] = 0.0;
            self.conv_snow[c] = 0.0;
            self.rain_rate[c] = rain_sfc / dt;
            self.snow_rate[c] = snow_sfc / dt;
            self.s.rain[c] += rain_sfc;
            self.s.snowfall[c] += snow_sfc;
            // onto the ground
            match self.s.kind[c] {
                Kind::Land => {
                    bud.rain_land += rain_sfc * a_col;
                    bud.snow_land += snow_sfc * a_col;
                    self.s.soil[c] += rain_sfc;
                    self.s.swe[c] += snow_sfc;
                    // snow falling on warm ground melts into it; the ground's heat answers in the next step
                    if self.s.soil[c] > self.s.soil_cap[c] {
                        let over = self.s.soil[c] - self.s.soil_cap[c];
                        self.s.soil[c] = self.s.soil_cap[c];
                        self.s.runoff[c] += over;
                        bud.runoff += over * a_col;
                    }
                }
                _ => {
                    bud.rain_open += (rain_sfc + snow_sfc) * a_col;
                    // snow into open water leaves the air's books with its latent heat of fusion kept (the water holds it)
                    bud.snow_heat += L_F * snow_sfc * a_col;
                }
            }
            let _ = (ny, nx);
        }
        bud
    }

    /// The large-scale ascent of the convergence zone, in flux form: a vertical mass flux `rho w0 s w~(z)` through each interface (w0 the zone's peak
    /// ascent, `s` the share of the zone over the column, `w~ = sin(pi z / z_trop)` below the world's tropopause and nothing above, zero at
    /// the ground and the lid), the air it needs from the sides coming in with the large-scale air's ice-liquid temperature and humidity
    /// and the air a divergence sends out leaving with the column's own, and the column's scalars carried up (upstream). What the
    /// first pass did, the advective form `-w ds/dz` alone, left out the convergence that brings the moist low-level air in and is the larger
    /// half of what an ascent does to a column's water. The heat and water this adds from outside the map are in the budget.
    /// The amplitude is not a free number: see `zone_ascent` (the ascent that supplies the moisture the column's radiative cooling needs condensed).
    fn large_scale(&mut self, dt: f64) {
        self.update_zone_budget(dt);
        if self.ls_dgw_l > 0.0 {
            self.ls_mf = self.dgw_flux();
        } else {
            self.ls_mf.clear();
            if self.ls_w0 <= 0.0 && self.ls_tsub <= 0.0 {
                return;
            }
        }
        self.par_columns(|a, lo, hi| a.large_scale_range(dt, lo, hi));
    }

    /// (ninth pass, `ls_dgw_l`) The large-scale air's mass flux through each column's floors, kg/m2/s ((nz + 1) per column): the settings' budget's
    /// ascent (`large_scale_range`'s profile) plus each map column's own share, by the weak pressure gradient (Romps 2012, `source notes:
    /// atmos9-sources.md` R1-R3: the steady form of his eq. 3, delta = (p - p0) / (rho L^2 alpha), which is the damped gravity wave's of Kuang 2008
    /// and Daleu et al. 2015, D3, at k = 1/L). The column's virtual temperature, smoothed over a box L wide (its environment at that scale), less the
    /// map's mean at each height gives the column's pressure anomaly hydrostatically (dp'/dz = g rho T_v' / T_v), its constant set so the column's
    /// ascent is nothing at the ground and at the ascent's top (Daleu's omega = 0 at both ends); its divergence rho delta = p' / (L^2 alpha) gives
    /// the column's mass flux from the ground up. A warm column ascends through its whole depth and draws the air under it in: the lifting below a
    /// buoyant layer that Romps found the weak temperature gradient cannot give (R2). The columns' shares are less their map mean at each floor, so
    /// the map's mean ascent stays the budget's; each column's largest |w| is held at `W_DGW_MAX` (its profile scaled). The fringe keeps the
    /// budget's ascent only.
    pub(super) fn dgw_flux(&mut self) -> Vec<f64> {
        let (nz, nc, nx, ny) = (self.m.grid.nz, self.m.grid.nc, self.m.grid.nx, self.m.grid.ny);
        let r = self.m.grid.reference.clone();
        let z_top = self.zone_top();
        let g = self.world.g;
        let mut mf = vec![0.0f64; (nz + 1) * nc];
        // the budget's ascent, every column
        let amp = self.ls_w0.max(0.0);
        for c in 0..nc {
            let zg = if self.ls_tf { self.m.grid.ground[c].min(0.9 * z_top) } else { 0.0 };
            for k in self.m.grid.kg[c] + 1..nz {
                if r.zf[k] < z_top {
                    mf[c * (nz + 1) + k] = r.rho_f[k] * amp * libm::sin(std::f64::consts::PI * (r.zf[k] - zg).max(0.0) / (z_top - zg));
                }
            }
        }
        let l = self.ls_dgw_l;
        let half = ((0.5 * l / self.spec.dx).round() as i64).max(1);
        // the virtual temperature over the map, weighted by each cell's air, smoothed over the box (periodic, in rows then columns)
        let in_map = |c: usize| self.nudge_w[c] <= 0.0;
        let mut tv_s = vec![0.0f64; nz * nc];
        let mut tv_m = vec![0.0f64; nz];
        let mut wrow = vec![0.0f64; 2 * nc];
        let mut wsm = vec![0.0f64; 2 * nc];
        for k in 0..nz {
            let (mut st, mut sw) = (0.0f64, 0.0f64);
            for c in 0..nc {
                let idx = k * nc + c;
                let wgt = if in_map(c) { self.m.grid.a[idx] } else { 0.0 };
                let tv = self.m.t[idx] * (1.0 + (1.0 / EPS - 1.0) * self.m.qv[idx] - self.m.ql[idx] - self.m.qi[idx]);
                wrow[2 * c] = wgt * tv;
                wrow[2 * c + 1] = wgt;
                st += wgt * tv;
                sw += wgt;
            }
            tv_m[k] = if sw > 0.0 { st / sw } else { 0.0 };
            // along x
            for j in 0..ny {
                for i in 0..nx {
                    let (mut a0, mut a1) = (0.0, 0.0);
                    for d in -half..=half {
                        let ii = (i as i64 + d).rem_euclid(nx as i64) as usize;
                        a0 += wrow[2 * (j * nx + ii)];
                        a1 += wrow[2 * (j * nx + ii) + 1];
                    }
                    wsm[2 * (j * nx + i)] = a0;
                    wsm[2 * (j * nx + i) + 1] = a1;
                }
            }
            // along y
            for j in 0..ny {
                for i in 0..nx {
                    let (mut a0, mut a1) = (0.0, 0.0);
                    for d in -half..=half {
                        let jj = (j as i64 + d).rem_euclid(ny as i64) as usize;
                        a0 += wsm[2 * (jj * nx + i)];
                        a1 += wsm[2 * (jj * nx + i) + 1];
                    }
                    let c = j * nx + i;
                    tv_s[k * nc + c] = if a1 > 0.0 && sw > 0.0 { a0 / a1 - tv_m[k] } else { 0.0 };
                }
            }
        }
        // each map column's own share
        let mut own = vec![0.0f64; (nz + 1) * nc];
        let ktop = (0..nz).filter(|&k| r.zc[k] < z_top).last().unwrap_or(0);
        let (mut wpk, mut held, mut ncol) = (0.0f64, 0.0f64, 0.0f64);
        let mut p = vec![0.0f64; nz];
        for c in 0..nc {
            if !in_map(c) {
                continue;
            }
            let kg = self.m.grid.kg[c];
            if kg >= ktop {
                continue;
            }
            // the pressure anomaly at the layer middles, from the top down: dp'/dz = g rho T_v' / T_v
            p[ktop] = 0.0;
            for k in (kg..ktop).rev() {
                let x = |kk: usize| r.rho[kk] * tv_s[kk * nc + c] / tv_m[kk].max(1.0);
                p[k] = p[k + 1] - g * 0.5 * (x(k) + x(k + 1)) * (r.zc[k + 1] - r.zc[k]);
            }
            let (mut ph, mut hh) = (0.0f64, 0.0f64);
            for k in kg..=ktop {
                let h = self.m.grid.a[k * nc + c];
                ph += p[k] * h;
                hh += h;
            }
            let pm = if hh > 0.0 { ph / hh } else { 0.0 };
            let base = c * (nz + 1);
            let mut peak = 0.0f64;
            for k in kg..=ktop {
                let h = self.m.grid.a[k * nc + c];
                own[base + k + 1] = own[base + k] - (p[k] - pm) * h / (l * l * self.ls_dgw_alpha);
                if k + 1 <= ktop {
                    peak = peak.max((own[base + k + 1] / r.rho_f[k + 1]).abs());
                }
            }
            own[base + ktop + 1] = 0.0;
            if peak > W_DGW_MAX {
                let f = W_DGW_MAX / peak;
                for k in kg..=ktop + 1 {
                    own[base + k] *= f;
                }
                held += 1.0;
                peak = W_DGW_MAX;
            }
            wpk += peak;
            ncol += 1.0;
        }
        // less the map's mean at each floor (over the columns with air under it)
        for k in 1..=ktop {
            let (mut sm, mut n) = (0.0f64, 0.0f64);
            for c in 0..nc {
                if in_map(c) && self.m.grid.kg[c] < k {
                    sm += own[c * (nz + 1) + k];
                    n += 1.0;
                }
            }
            let mean = if n > 0.0 { sm / n } else { 0.0 };
            for c in 0..nc {
                if in_map(c) && self.m.grid.kg[c] < k {
                    mf[c * (nz + 1) + k] += own[c * (nz + 1) + k] - mean;
                }
            }
        }
        let n = ncol.max(1.0);
        self.ls_dgw_stat[0] += wpk / n;
        self.ls_dgw_stat[1] += held / n;
        self.ls_dgw_stat[2] += 1.0;
        mf
    }

    /// (ninth pass, `ls_bl_own`) The fringe's own sea air: its lowest layer's warmth brought dry-adiabatically to the sea's pressure and its vapour,
    /// over the fringe's sea columns weighted by the nudging's pull, filtered over a world day (`ls_bl`).
    fn update_ls_bl(&mut self, dt: f64) {
        let nc = self.m.grid.nc;
        let r = &self.m.grid.reference;
        let (mut st, mut sq, mut sw) = (0.0f64, 0.0f64, 0.0f64);
        for c in 0..nc {
            if !self.s.fringe[c] || self.s.kind[c] != Kind::Sea || self.m.grid.kg[c] != 0 {
                continue;
            }
            let w = self.nudge_w[c];
            st += w * self.m.t[c] * libm::pow(r.p_surface / r.p[0], KAPPA);
            sq += w * self.m.qv[c];
            sw += w;
        }
        if sw <= 0.0 {
            return;
        }
        let (t, q) = (st / sw, sq / sw);
        if self.ls_bl[2] == 0.0 {
            self.ls_bl = [t, q, 1.0];
        } else {
            let f = 1.0 - exp(-dt / self.world.sun.day_s);
            self.ls_bl[0] += f * (t - self.ls_bl[0]);
            self.ls_bl[1] += f * (q - self.ls_bl[1]);
        }
    }

    fn large_scale_range(&mut self, dt: f64, lo: usize, hi: usize) -> Budget {
        let w0 = self.ls_w0;
        let mut bud = Budget::default();
        let (nz, nc, nx) = (self.m.grid.nz, self.m.grid.nc, self.m.grid.nx);
        let r = self.m.grid.reference.clone();
        let z_top = self.zone_top();
        let mut mf = [0.0f64; NZ_MAX + 1];
        for c in lo..hi {
            let lat = self.row_lat[c / nx];
            // (seventh pass) the settings' rain is the place's own: the whole ascent over every column
            let share = if self.ls_rain > 0.0 { 1.0 } else { self.ls_share_override.unwrap_or_else(|| self.world.ls_share(self.time, lat)) };
            let amp = w0 * share;
            let kg = self.m.grid.kg[c];
            if !self.ls_mf.is_empty() {
                // (ninth pass) each column's own (`dgw_flux`)
                mf[..=nz].copy_from_slice(&self.ls_mf[c * (nz + 1)..(c + 1) * (nz + 1)]);
            } else {
                if amp < 1e-7 && self.ls_tsub <= 0.0 {
                    continue;
                }
                for k in 0..=nz {
                    mf[k] = 0.0;
                }
                let zg = if self.ls_tf { self.m.grid.ground[c].min(0.9 * z_top) } else { 0.0 };
                for k in kg + 1..nz {
                    let z = r.zf[k];
                    if z < z_top {
                        mf[k] = r.rho_f[k] * amp * libm::sin(std::f64::consts::PI * (z - zg).max(0.0) / (z_top - zg));
                    }
                }
            }
            if self.ls_tsub > 0.0 {
                // (eleventh pass, `ls_tsub`) the trade subsidence, down through every floor over the ground
                let zg = self.m.grid.ground[c];
                for k in kg + 1..nz {
                    mf[k] -= r.rho_f[k] * self.tsub_w(r.zf[k], zg);
                }
            }
            for k in kg..nz {
                let idx = k * nc + c;
                let a = self.m.grid.a[idx];
                if a <= 0.0 {
                    continue;
                }
                let (f_lo, f_hi) = (mf[k], mf[k + 1]);
                let conv = f_hi - f_lo; // kg/m2/s the layer needs from the sides (negative: sends out)
                let mass = r.rho[k] * a;
                let up = |kk: usize, m: f64, v: &[f64]| -> f64 {
                    // the value on the interface kk (between layers kk-1 and kk) carried by the flux m: upwind
                    if m >= 0.0 { v[(kk - 1) * nc + c] } else { v[kk * nc + c] }
                };
                let (th, qt) = (self.m.thil[idx], self.m.qt[idx]);
                let (th_hi, th_lo) = (if k + 1 < nz { up(k + 1, f_hi, &self.m.thil) } else { th }, if k > kg { up(k, f_lo, &self.m.thil) } else { th });
                let (q_hi, q_lo) = (if k + 1 < nz { up(k + 1, f_hi, &self.m.qt) } else { qt }, if k > kg { up(k, f_lo, &self.m.qt) } else { qt });
                let side = |env: f64, own: f64| if conv >= 0.0 { conv * env } else { conv * own };
                let dth = dt * (-(f_hi * th_hi - f_lo * th_lo) + side(self.drv_thil[k], th)) / mass;
                let dq = dt * (-(f_hi * q_hi - f_lo * q_lo) + side(self.drv_qt[k], qt)) / mass;
                let q_new = (qt + dq).max(0.0);
                self.m.thil[idx] += dth;
                self.m.qt[idx] = q_new;
                let m_cell = self.m.grid.cell_mass(k, c);
                bud.ls_energy += m_cell * (CP_D * r.pi[k] * dth + L_V * (q_new - qt));
                bud.ls_water += m_cell * (q_new - qt);
            }
        }
        bud
    }

    /// (eleventh pass, `ls_tsub`) The trade subsidence at height `z` over ground `zg`, m/s (positive down): 0 at the ground, linear up to `ls_tsub_zb`, back to
    /// 0 at `ls_tsub_zt` (BOMEX's shape over the sea, Siebesma et al. 2003); none over ground at or above `ls_tsub_zb` (the crest is above the inversion).
    pub(super) fn tsub_w(&self, z: f64, zg: f64) -> f64 {
        let (zb, zt) = (self.ls_tsub_zb, self.ls_tsub_zt);
        if self.ls_tsub <= 0.0 || z <= zg || zg >= zb || z >= zt {
            0.0
        } else if z < zb {
            self.ls_tsub * (z - zg) / (zb - zg)
        } else {
            self.ls_tsub * (zt - z) / (zt - zb)
        }
    }

    /// (eleventh pass) The water the trade subsidence converges over the sea, kg/m2/s (J_sub, negative: it dries): sum of its mass flux times the humidity
    /// drop across each floor, as `zone_costs` does for the ascent.
    pub(super) fn tsub_water(&self) -> f64 {
        let nz = self.m.grid.nz;
        let r = &self.m.grid.reference;
        let mut j = 0.0;
        for k in 1..nz {
            let m = -r.rho_f[k] * self.tsub_w(r.zf[k], 0.0);
            if m != 0.0 {
                j += m * (self.drv_qt[k - 1] - self.drv_qt[k]);
            }
        }
        j
    }

    /// Top of the zone's ascent: the world's tropopause, m.
    pub(super) fn zone_top(&self) -> f64 {
        // (seventh pass) with the large-scale air the marine column (no `on_pull`), its own tropopause: the settings' lapse put the top at 10.5 km
        // over a 7.0 km tropopause, so the ascent lifted the isothermal upper air and cost the column 1.7 times the latent heat it converged
        if self.ls_rain > 0.0 && !self.on_pull && self.ls_trop > 0.0 {
            return self.ls_trop.clamp(3000.0, 0.95 * self.spec.top);
        }
        ((self.world.t_surface - self.world.t_strat) / self.world.lapse).clamp(3000.0, 0.95 * self.spec.top)
    }

    /// Keep the filtered budget the zone's ascent is set from, and set it. In a column the large-scale air lifts at peak speed w, the air's energy
    /// balances when the condensation heating of its rain, the ground's sensible heat and the latent heat of the water it evaporates make up for
    /// its radiative cooling and the adiabatic cooling of the ascent (the energy constraint on rain, Allen & Ingram 2002: L P + SH = -R_air, and the
    /// ascent's own cost; weak temperature gradient: the air's temperature stays the large-scale air's). The rain is the evaporation and what the
    /// ascent converges, P = E + J w; the ascent cools by S w. So L (E + J w) + SH + R_air - S w = 0 and
    ///   w = D / (L J - S),   D = -R_air - SH - L E  (the energy the radiation takes that the ground does not give back),
    /// with J (kg/m2/s of water converged per m/s of ascent) and S (W/m2 of adiabatic cooling per m/s) from the large-scale air's own profiles
    /// (`zone_costs`). Where the ground gives the air more than the radiation takes (a warm, windy sea: D < 0) the zone exists
    /// (w > 0) when the ascent's own latent gain is less than its cost, and where it does not (D > 0 and the cost over the gain: a cool sea under cooling
    /// air) the air sinks: the subsiding trade-wind regime, which the temperature nudge's weak-temperature-gradient motion already makes, so the zone adds nothing.
    /// R_air, SH and E are the map's means over a world day (the filter), so the diurnal swing does not pump the ascent. The share `s` of the zone over a
    /// column (the Hadley cell's geometry: `World::ls_share`) scales it.
    fn update_zone_budget(&mut self, dt: f64) {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let (mut r_air, mut sh, mut e, mut n) = (0.0, 0.0, 0.0, 0.0);
        for j in 0..self.spec.ny {
            for i in 0..self.spec.nx {
                let c = self.col(i, j);
                r_air += (self.m.grid.kg[c]..nz).map(|k| self.rad_heat()[k * nc + c]).sum::<f64>();
                sh += self.sh_flux[c];
                e += self.evap_rate[c];
                n += 1.0;
            }
        }
        let f = 1.0 - exp(-dt / self.world.sun.day_s);
        if self.zone_stat[3] == 0.0 {
            self.zone_stat = [r_air / n, sh / n, e / n, 1.0];
        } else {
            self.zone_stat[0] += f * (r_air / n - self.zone_stat[0]);
            self.zone_stat[1] += f * (sh / n - self.zone_stat[1]);
            self.zone_stat[2] += f * (e / n - self.zone_stat[2]);
        }
        let (r_f, sh_f, e_f) = (self.zone_stat[0], self.zone_stat[1], self.zone_stat[2]);
        let (j, s_cost) = self.zone_costs();
        let d = -r_f - sh_f - L_V * e_f;
        let denom = L_V * j - s_cost;
        let mut w = if denom.abs() > 1.0 { d / denom } else { 0.0 };
        // (seventh pass) the settings' rain over the sea: the ascent whose convergence brings what the open sea's own evaporation (the whole domain's
        // sea, filtered over a world day) does not give, w = (P_settings - E) / J
        if self.ls_rain > 0.0 {
            // (eighth pass, `ls_dom`) the whole domain's evaporation and the settings' rain over the whole map
            let dom = self.ls_dom && self.ls_rain_map > 0.0;
            let (mut es, mut ns) = (0.0f64, 0.0f64);
            for c in 0..nc {
                if dom || self.s.kind[c] == Kind::Sea {
                    es += self.evap_rate[c];
                    ns += 1.0;
                }
            }
            let e_now = es / ns.max(1.0);
            if self.ls_e_sea[1] == 0.0 {
                self.ls_e_sea = [e_now, 1.0];
            } else {
                self.ls_e_sea[0] += f * (e_now - self.ls_e_sea[0]);
            }
            let p_ls = if dom { self.ls_rain_map } else { self.ls_rain };
            // (eleventh pass) the subsidence dries the column by J_sub (< 0): the ascent converges that much more
            w = if j > 0.0 { (p_ls - self.ls_e_sea[0] - self.tsub_water()) / j } else { 0.0 };
        }
        self.ls_w0 = match self.ls_w0_override {
            Some(w) => w,
            None if self.world.ls_ascent > 0.0 => w.clamp(0.0, self.world.ls_ascent),
            None => 0.0,
        };
        self.zone_p = if self.ls_rain > 0.0 { self.ls_e_sea[0] } else { e_f } + j * self.ls_w0 + self.tsub_water();
        self.zone_gms = if j > 0.0 { s_cost / (L_V * j) } else { f64::INFINITY };
        self.zone_d = d;
    }

    /// What a unit of the zone's peak ascent (1 m/s of `w~ = sin(pi z / z_trop)`) does to a column of the large-scale air in the flux form of
    /// `large_scale`: the water it converges, kg/m2/s (J), and the heat it takes by adiabatic cooling, W/m2 (S). Their ratio, S / (L J), is the
    /// air's gross moist stability for this ascent: how much more the ascent costs in energy than the condensation of the water it converges gives back.
    pub fn zone_costs(&self) -> (f64, f64) {
        let nz = self.m.grid.nz;
        let r = &self.m.grid.reference;
        let z_top = self.zone_top();
        let mut mf = vec![0.0f64; nz + 1];
        for k in 1..nz {
            if r.zf[k] < z_top {
                mf[k] = r.rho_f[k] * libm::sin(std::f64::consts::PI * r.zf[k] / z_top);
            }
        }
        // every layer the large-scale air's own: the air that comes in is the air that is lifted, so only the flux through the interfaces acts
        let (mut j, mut s) = (0.0, 0.0);
        for k in 1..nz {
            let m = mf[k];
            if m == 0.0 {
                continue;
            }
            j += m * (self.drv_qt[k - 1] - self.drv_qt[k]);
            s += m * CP_D * r.pi[k] * (self.drv_thil[k] - self.drv_thil[k - 1]);
        }
        (j, s)
    }

    /// The old relaxation of the map's mean humidity above 1.5 km to the large-scale air's, a day (kept for comparison: it dries or
    /// moistens a column without any motion to do it).
    fn relax_moisture(&self, mean_q: &[f64], mass_k: &[f64], dt: f64) -> Vec<f64> {
        let nz = self.m.grid.nz;
        let r = &self.m.grid.reference;
        (0..nz).map(|k| if r.zc[k] >= 1500.0 && mass_k[k] > 0.0 { (self.drv_qt[k] - mean_q[k]) * dt / TAU_SOUNDING } else { 0.0 }).collect()
    }

    /// The moisture tendency of the large-scale vertical motion the temperature nudge stands for (weak temperature gradient, Sobel & Bretherton 2000):
    /// w(z) = (theta_map - theta_large-scale) / (tau dtheta_ref/dz) above 1.5 km, brought to nothing at the ground and the lid; the water it
    /// carries (upstream in flux form, the mass the ascent needs from the sides coming in with the large-scale air's humidity, the mass
    /// a descent sends out going with the map's own) is returned as the change of each layer's humidity over `dt`. Layer middles `zc`; the
    /// mean values are over the columns inside the map.
    fn wtg_moisture(&self, mean_th: &[f64], mean_q: &[f64], mass_k: &[f64], dt: f64) -> Vec<f64> {
        let nz = self.m.grid.nz;
        let r = &self.m.grid.reference;
        let mut w_mid = vec![0.0f64; nz];
        for k in 1..nz - 1 {
            if mass_k[k] <= 0.0 || r.zc[k] < 1500.0 {
                continue;
            }
            let dth_dz = ((r.theta[k + 1] - r.theta[k - 1]) / (r.zc[k + 1] - r.zc[k - 1])).max(1e-5);
            w_mid[k] = ((mean_th[k] - self.drv_thil[k]) / (TAU_SOUNDING * dth_dz)).clamp(-W_WTG_MAX, W_WTG_MAX);
        }
        // below 1.5 km the motion tapers to the ground, so the lowest layers see the convergence the ascent above needs
        let k15 = (0..nz).find(|&k| r.zc[k] >= 1500.0).unwrap_or(nz);
        if k15 < nz {
            let w15 = w_mid[k15];
            for k in 0..k15 {
                w_mid[k] = w15 * r.zc[k] / r.zc[k15];
            }
        }
        // mass flux through the interfaces, kg/m2/s (zero at the ground and the lid)
        let mut mf = vec![0.0f64; nz + 1];
        for k in 1..nz {
            mf[k] = 0.5 * (r.rho[k - 1] * w_mid[k - 1] + r.rho[k] * w_mid[k]);
        }
        let mut dq = vec![0.0f64; nz];
        for k in 0..nz {
            if mass_k[k] <= 0.0 {
                continue;
            }
            let q_up = |kk: usize, m: f64| -> f64 {
                // the humidity on the interface kk (between layers kk-1 and kk) carried by flux m: upwind
                if m >= 0.0 { mean_q[kk - 1] } else { mean_q[kk] }
            };
            let f_hi = if k + 1 < nz { mf[k + 1] * q_up(k + 1, mf[k + 1]) } else { 0.0 };
            let f_lo = if k > 0 { mf[k] * q_up(k, mf[k]) } else { 0.0 };
            let conv = (mf[k + 1] - mf[k]) / r.dz[k]; // kg/m3/s the layer needs from the sides (negative: sends out)
            let side = if conv >= 0.0 { conv * self.drv_qt[k] } else { conv * mean_q[k] };
            dq[k] = dt * (-(f_hi - f_lo) / r.dz[k] + side) / r.rho[k];
        }
        dq
    }

    /// Nudge the fringe, and the whole map's mean wind, to the large-scale air.
    /// (eighth pass) How much of the fringe's pull on the temperature and the water acts at layer `k` of column `c`: all of it above the boundary
    /// layer's top, nothing at the ground, linear in pressure between (Daleu et al. 2015's weak-temperature-gradient profile, D1: applied "from the
    /// first model level above p_b" = 850 hPa, below it "linear interpolation in pressure ... to zero at the surface"; p_b here the same share,
    /// 850/1013.25, of the column's own ground pressure). So the fringe's boundary layer is made by its own ground and sea under the large-scale air,
    /// not held to the marine column's (which put a sea's boundary layer over the fringe's land and burst into rain where it reached the map:
    /// `debug_moisture_flux`). `knob("flbl=0")`: the pull at every height, as the seventh pass.
    pub(super) fn fringe_bl(&self, k: usize, c: usize) -> f64 {
        if !self.fringe_bl_own {
            return 1.0;
        }
        let p_g = self.p_at(self.m.grid.ground[c]);
        let p_b = p_g * (850.0 / 1013.25);
        ((p_g - self.m.grid.reference.p[k]) / (p_g - p_b)).clamp(0.0, 1.0)
    }

    fn nudge(&mut self, dt: f64) {
        let (nz, nc) = (self.m.grid.nz, self.m.grid.nc);
        let nt = self.threads;
        let tau_f = 600.0;
        let r_ref = self.m.grid.reference.clone();
        // (seventh pass, `ls_q_own`) the large-scale air's water is the fringe's own: each layer's vapour and cloud, the anvil's ice and liquid and
        // its cover, as means over the fringe weighted by how hard the nudging pulls each cell (so the pull moves no water), and the falling rain
        // and snow are left to fall
        let own = self.ls_q_own;
        let mut own_mean = vec![0.0f64; 4 * nz];
        if own {
            let sums = {
                let me = &*self;
                par::block_sums(nt, nc, 5 * nz, |lo, hi, out| {
                    for k in 0..nz {
                        for c in lo..hi {
                            let w = me.nudge_w[c];
                            let idx = k * nc + c;
                            if w <= 0.0 || me.m.grid.a[idx] <= 0.0 {
                                continue;
                            }
                            let wt = w * me.fringe_bl(k, c) / tau_f / (1.0 + dt * w / tau_f) * me.m.grid.cell_mass(k, c);
                            out[5 * k] += wt * me.m.qt[idx];
                            out[5 * k + 1] += wt * me.m.qa[idx];
                            out[5 * k + 2] += wt * me.m.qw[idx];
                            out[5 * k + 3] += wt * me.m.ca[idx];
                            out[5 * k + 4] += wt;
                        }
                    }
                })
            };
            for k in 0..nz {
                let wsum = sums[5 * k + 4];
                for q in 0..4 {
                    own_mean[4 * k + q] = if wsum > 0.0 { sums[5 * k + q] / wsum } else { 0.0 };
                }
            }
            self.ls_qt = (0..nz).map(|k| own_mean[4 * k]).collect();
            self.drv_qt.copy_from_slice(&self.ls_qt);
        }
        let own_mean = &own_mean[..];
        // the fringe, toward the large-scale air
        self.par_columns(|a, lo, hi| {
            let mut b = Budget::default();
            for k in 0..nz {
                for c in lo..hi {
                    let w = a.nudge_w[c];
                    let idx = k * nc + c;
                    if w <= 0.0 || a.m.grid.a[idx] <= 0.0 {
                        continue;
                    }
                    let f_wind = dt * w / tau_f / (1.0 + dt * w / tau_f);
                    // (eighth pass, `fringe_bl`) the temperature and the water are pulled above the boundary layer only, the wind everywhere
                    let f = f_wind * a.fringe_bl(k, c);
                    let mass = a.m.grid.cell_mass(k, c);
                    // energy and water the nudge adds
                    let e_before = mass * (CP_D * r_ref.pi[k] * a.m.thil[idx] + L_V * a.m.qt[idx] - L_F * (a.m.qs[idx] + a.m.qa[idx] + a.m.qsc[idx]));
                    let w_before = mass * (a.m.qt[idx] + a.m.qr[idx] + a.m.qs[idx] + a.m.qa[idx] + a.m.qw[idx] + a.m.qrc[idx] + a.m.qsc[idx]);
                    a.m.thil[idx] += f * (a.drv_thil[k] - a.m.thil[idx]);
                    // (ninth pass, `fringe_sea_bl`) the fringe sea's boundary layer toward the marine column's (what `fringe_bl` leaves free)
                    if a.fringe_sea_bl && a.s.kind[c] == Kind::Sea && a.m.grid.kg[c] == 0 {
                        let fs = f_wind * (1.0 - a.fringe_bl(k, c));
                        a.m.thil[idx] += fs * (a.drv_thil[k] - a.m.thil[idx]);
                        a.m.qt[idx] += fs * (a.drv_qt_marine[k] - a.m.qt[idx]);
                    }
                    if own {
                        a.m.qt[idx] += f * (own_mean[4 * k] - a.m.qt[idx]);
                        a.m.qa[idx] += f * (own_mean[4 * k + 1] - a.m.qa[idx]);
                        a.m.qw[idx] += f * (own_mean[4 * k + 2] - a.m.qw[idx]);
                        a.m.ca[idx] += f * (own_mean[4 * k + 3] - a.m.ca[idx]);
                    } else {
                        a.m.qt[idx] += f * (a.drv_qt[k] - a.m.qt[idx]);
                        a.m.qr[idx] *= 1.0 - f;
                        a.m.qs[idx] *= 1.0 - f;
                        a.m.qa[idx] *= 1.0 - f;
                        a.m.ca[idx] *= 1.0 - f;
                        a.m.qw[idx] *= 1.0 - f;
                        a.m.qrc[idx] *= 1.0 - f;
                        a.m.qsc[idx] *= 1.0 - f;
                    }
                    let e_after = mass * (CP_D * r_ref.pi[k] * a.m.thil[idx] + L_V * a.m.qt[idx] - L_F * (a.m.qs[idx] + a.m.qa[idx] + a.m.qsc[idx]));
                    let w_after = mass * (a.m.qt[idx] + a.m.qr[idx] + a.m.qs[idx] + a.m.qa[idx] + a.m.qw[idx] + a.m.qrc[idx] + a.m.qsc[idx]);
                    b.nudge_energy += e_after - e_before;
                    b.nudge_water += w_after - w_before;
                    if a.m.grid.au[idx] > 0.0 {
                        a.m.u[idx] += f_wind * (a.drv_u[k] - a.m.u[idx]);
                    }
                    if a.m.grid.av[idx] > 0.0 {
                        a.m.v[idx] += f_wind * (a.drv_v[k] - a.m.v[idx]);
                    }
                }
            }
            b
        });
        // the map's mean ice-liquid temperature in each layer above 1.5 km toward the large-scale air's: the radiative cooling and the
        // large-scale motions the map is too small to make keep a sounding what it is (judgment: a day, in Earth's seconds). What this
        // nudge does to the temperature is what a large-scale vertical motion w does (the weak-temperature-gradient balance, Sobel & Bretherton
        // 2000): w dtheta/dz = (theta - theta_large-scale) / tau, so the same w carries the moisture (`wtg_moisture`): ascent where the map's air
        // is warmer than the large-scale air, which converges and lifts the moist air of the low layers; descent where it is cooler, which dries it.
        let tau_p = TAU_SOUNDING;
        let mut dth_k = vec![0.0f64; nz];
        let mut mean_th = vec![0.0f64; nz];
        let mut mean_q = vec![0.0f64; nz];
        let mut mass_k = vec![0.0f64; nz];
        {
            // mass, mass-weighted temperature and humidity of each layer over the columns inside the map (the sums in fixed blocks)
            let sums = {
                let me = &*self;
                par::block_sums(nt, nc, 3 * nz, |lo, hi, out| {
                    for k in 0..nz {
                        for c in lo..hi {
                            if me.nudge_w[c] > 0.0 {
                                continue;
                            }
                            let m = me.m.grid.cell_mass(k, c);
                            out[3 * k] += m * me.m.thil[k * nc + c];
                            out[3 * k + 1] += m * me.m.qt[k * nc + c];
                            out[3 * k + 2] += m;
                        }
                    }
                })
            };
            for k in 0..nz {
                let (mt, mq, mass) = (sums[3 * k], sums[3 * k + 1], sums[3 * k + 2]);
                mass_k[k] = mass;
                if mass > 0.0 {
                    mean_th[k] = mt / mass;
                    mean_q[k] = mq / mass;
                }
                if r_ref.zc[k] >= 1500.0 && mass > 0.0 {
                    dth_k[k] = (self.drv_thil[k] - mean_th[k]) * dt / tau_p;
                }
            }
        }
        if !self.on_pull && !self.on_interior_relax {
            // (fourth pass: the large-scale air acts only through the fringe, as the flow that brings it in)
            dth_k.iter_mut().for_each(|x| *x = 0.0);
        }
        let dq_k = if !self.on_pull && !self.on_interior_relax {
            vec![0.0; nz]
        } else if self.on_wtg {
            self.wtg_moisture(&mean_th, &mean_q, &mass_k, dt)
        } else {
            self.relax_moisture(&mean_q, &mass_k, dt)
        };
        {
            let (dth_r, dq_r) = (&dth_k[..], &dq_k[..]);
            let r_ref = &r_ref;
            self.par_columns(|a, lo, hi| {
                let mut b = Budget::default();
                for k in 0..nz {
                    for c in lo..hi {
                        if a.nudge_w[c] > 0.0 {
                            continue;
                        }
                        let idx = k * nc + c;
                        let m = a.m.grid.cell_mass(k, c);
                        if m <= 0.0 {
                            continue;
                        }
                        let q_old = a.m.qt[idx];
                        a.m.thil[idx] += dth_r[k];
                        a.m.qt[idx] = (q_old + dq_r[k]).max(0.0);
                        b.nudge_energy += m * (CP_D * r_ref.pi[k] * dth_r[k] + L_V * (a.m.qt[idx] - q_old));
                        b.nudge_water += m * (a.m.qt[idx] - q_old);
                    }
                }
                b
            });
        }
        // the map's mean wind in each layer, toward the world's wind (the push of the large-scale pressure field): judgment, 6 hours
        let tau_m = self.ls_tauw * 3600.0;
        let sums = {
            let me = &*self;
            par::block_sums(nt, nc, 4 * nz, |lo, hi, out| {
                for k in 0..nz {
                    for c in lo..hi {
                        let idx = k * nc + c;
                        if me.m.grid.au[idx] > 0.0 {
                            out[4 * k] += me.m.u[idx];
                            out[4 * k + 1] += 1.0;
                        }
                        if me.m.grid.av[idx] > 0.0 {
                            out[4 * k + 2] += me.m.v[idx];
                            out[4 * k + 3] += 1.0;
                        }
                    }
                }
            })
        };
        let mut dwind = vec![(0.0f64, 0.0f64, false); nz];
        for k in 0..nz {
            let (su, nu, sv, nv) = (sums[4 * k], sums[4 * k + 1], sums[4 * k + 2], sums[4 * k + 3]);
            if nu > 0.0 && nv > 0.0 {
                dwind[k] = ((self.drv_u[k] - su / nu) * dt / tau_m, (self.drv_v[k] - sv / nv) * dt / tau_m, true);
            }
        }
        {
            let dw = &dwind[..];
            self.par_columns(|a, lo, hi| {
                for k in 0..nz {
                    if !dw[k].2 {
                        continue;
                    }
                    for c in lo..hi {
                        let idx = k * nc + c;
                        if a.m.grid.au[idx] > 0.0 {
                            a.m.u[idx] += dw[k].0;
                        }
                        if a.m.grid.av[idx] > 0.0 {
                            a.m.v[idx] += dw[k].1;
                        }
                    }
                }
                Budget::default()
            });
        }
    }
}
