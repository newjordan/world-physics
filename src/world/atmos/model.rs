//! The dynamical core: the air as an anelastic, hydrostatic fluid under a rigid
//! lid, in layers of fixed height with the ground cutting the lowest cell of each
//! column (`super::grid`).
//!
//! Variables. Winds on the faces of the cells (Arakawa C): `u` east, `v` north;
//! the vertical mass flux through each cell's floor and roof is diagnosed from the
//! flow's convergence. In the cells: the ice-liquid potential temperature `thil`
//! (the temperature the air would have with its cloud evaporated, over the
//! reference Exner function: conserved by every change of phase and by lifting in
//! the reference air), the total water `qt` (vapour + cloud) and the rain and snow
//! `qr` and `qs`, all per kilogram of air. Temperature, vapour, liquid and ice follow from
//! `thil` and `qt` by saturation adjustment (`super::thermo::adjust`).
//!
//! The reference air has a density that falls with height (`Reference::rho`) and
//! stays put: the anelastic constraint, div(rho u) = 0, and the lid (no flow
//! through the top) make the column's mass constant. What pushes the air is the
//! pressure of the hydrostatic buoyancy (warm columns have lower pressure under
//! them) and the push of the lid: a Lagrange multiplier, a pressure solved so that
//! no column gains or loses air (`super::poisson`).
//!
//! Time stepping, forward-backward: the winds feel the buoyancy of the step's
//! start, are made divergence-free, and then carry the scalars (flux form, the
//! van Leer limiter: monotone, and the total of each scalar is conserved to
//! rounding). A step is sub-divided to keep every Courant number under 0.45.

use super::grid::Grid;
use super::par::{self, Cells};
use super::poisson::Poisson;
use super::thermo::{adjust, t_density, Moist, Sat};

#[inline]
fn vl(a: f64, b: f64) -> f64 {
    if a * b > 0.0 { 2.0 * a * b / (a + b) } else { 0.0 }
}

/// The value of a quantity on the face between cells `l` and `r`, from upwind by
/// `vel`, second order, limited.
#[inline]
fn face(vel: f64, ll: f64, l: f64, r: f64, rr: f64) -> f64 {
    if vel >= 0.0 { l + 0.5 * vl(l - ll, r - l) } else { r - 0.5 * vl(r - l, rr - r) }
}

/// Fluxes of a scalar through the east and north walls and the floors, and its new values.
#[derive(Default)]
struct AdvScratch {
    sfx: Vec<f64>,
    sfy: Vec<f64>,
    sfz: Vec<f64>,
    snew: Vec<f64>,
}

/// The damping rate of the winds' waves in each layer, 1/s: an absorbing layer under the lid, the top `WIND_SPONGE_LAYERS` layers (the top 5.5 km of the 11 km
/// the grid reaches), the rate rising as the square of the share of the way into it, to 1/`WIND_SPONGE_TAU` s at the top. Under a rigid lid the mountain waves
/// the ground sends up come back from the lid, reach 1-2 m/s rms across the whole column at a 2 km mesh, and their vertical heat flux across the stratosphere's
/// large steps cools the top layer 3 K an hour; a damping layer of the waves' own depth (judgment: a vertical wavelength, 2 pi U / N = 3 km for 10 m/s in the stratosphere
/// and 6 km in the troposphere) takes them in (Klemp & Lilly 1978's idea; the layer, the rate and the ramp are judgment: tested 4-8 layers and 100-600 s).
pub const WIND_SPONGE_LAYERS: usize = 6;
pub const WIND_SPONGE_TAU: f64 = 200.0;

pub fn wind_sponge(nz: usize) -> Vec<f64> {
    let nl = WIND_SPONGE_LAYERS.min(nz / 2);
    (0..nz)
        .map(|k| {
            if k + nl < nz {
                0.0
            } else {
                let f = (k + nl + 1 - nz) as f64 / nl as f64;
                f * f / WIND_SPONGE_TAU
            }
        })
        .collect()
}

pub struct Model {
    pub grid: Grid,
    pub sat: Sat,
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub thil: Vec<f64>,
    pub qt: Vec<f64>,
    /// Rain and snow in the air.
    pub qr: Vec<f64>,
    pub qs: Vec<f64>,
    /// (sixth pass) The convection's anvil: the ice it detrained, kg/kg of air (the cell's mean; kept apart from `qt`, so the cell's mean humidity
    /// does not evaporate it), and the share of the cell it covers (`phys::anvil_column`).
    pub qa: Vec<f64>,
    pub ca: Vec<f64>,
    /// (sixth pass) The convection's detrained liquid cloud (cumulus and the anvil's warm base), kg/kg of air, under the same cover `ca`.
    pub qw: Vec<f64>,
    /// (seventh pass) The convection's rain and snow on their way down, kg/kg of air: the mass-flux scheme's precipitation, put where it formed
    /// (less what its downdraught took), falling at the resolved rain's and snow's speeds and carried by the wind (`phys::microphysics_range`).
    pub qrc: Vec<f64>,
    pub qsc: Vec<f64>,
    /// Diagnosed by saturation adjustment.
    pub t: Vec<f64>,
    pub qv: Vec<f64>,
    pub ql: Vec<f64>,
    pub qi: Vec<f64>,
    /// Buoyancy, m/s2.
    pub b: Vec<f64>,
    /// Mass fluxes, kg/s: through each east and north wall, and up through each cell's floor (nz + 1 floors).
    pub fx: Vec<f64>,
    pub fy: Vec<f64>,
    pub mz: Vec<f64>,
    /// The lid's pressure from the last solve (the starting guess of the next).
    pub lid: Vec<f64>,
    rhs: Vec<f64>,
    pub poisson: Poisson,
    /// Scratch.
    pub pr: Vec<f64>,
    du: Vec<f64>,
    dv: Vec<f64>,
    /// Flux scratch of the scalar advection, one set for each scalar carried at once.
    scratch: Vec<AdvScratch>,
    /// Threads the loops over columns run on (1: all on the calling thread; the answer is the same for any number).
    pub threads: usize,
    /// Seconds spent so far in the parts of `dynamics`: winds, the pressure's right-hand side, the pressure solve, the winds' correction, the fluxes, the scalars' advection, the sponge, the saturation adjustment.
    pub prof: [f64; 8],
    /// Horizontal momentum diffusivity, m2/s.
    pub nu_h: f64,
    /// Relative humidity at which a cell's air makes cloud.
    pub rh_crit: f64,
    /// Switch off the Earth-turning force (for tests).
    pub coriolis: bool,
    /// Damping rate of each layer under the lid, 1/s: the top layers soak up the waves the rigid lid
    /// would send back (judgment: 1/600 s in the top layer, a third of that in the next, a tenth in the one under).
    pub sponge: Vec<f64>,
    /// Damping rate of the winds' departures from their layer's mean wind, 1/s, in the layers under the lid: the absorbing layer of the waves
    /// the rigid lid would send back down (see `wind_sponge`). The scalars' `sponge` above is the first pass's three layers.
    pub sponge_wind: Vec<f64>,
    /// The wind's sponge damps the departures from the layer's mean wind (true), or the wind itself toward zero (the first pass's, with `sponge`).
    pub sponge_to_mean: bool,
    /// Iterations and residual of the last pressure solve.
    pub last_solve: (usize, f64),
    /// Largest Courant number of the last sub-step.
    pub last_courant: f64,
    /// (eighth pass) The heat the scalars' advection gives the air, J since the start: the vertical fluxes of the liquid-ice potential temperature
    /// carry it between layers of different Exner function, so the air's enthalpy (cp pi theta_il, `Atmos::energy_total`) changes by
    /// cp (pi_upper - pi_lower) times the flux through each floor, though theta_il itself is kept. `dyn_heat` is that change; `dyn_heat_centered`
    /// the same with the floors' values the mean of the two layers (the resolved flux: the work of the buoyancy, -rho w b), so `dyn_heat` less it
    /// is the limiter's upwinding (the advection's numerical mixing of theta across the floors).
    pub dyn_heat: f64,
    pub dyn_heat_centered: f64,
}

impl Model {
    pub fn new(grid: Grid, sat: Sat) -> Model {
        let (nz, nc) = (grid.nz, grid.nc);
        let (bx, by) = grid.conductances();
        let poisson = Poisson::new(grid.nx, grid.ny, bx, by);
        let n = nz * nc;
        let dx = grid.dy;
        let mut m = Model {
            sat,
            u: vec![0.0; n],
            v: vec![0.0; n],
            thil: vec![0.0; n],
            qt: vec![0.0; n],
            qr: vec![0.0; n],
            qs: vec![0.0; n],
            qa: vec![0.0; n],
            ca: vec![0.0; n],
            qw: vec![0.0; n],
            qrc: vec![0.0; n],
            qsc: vec![0.0; n],
            t: vec![0.0; n],
            qv: vec![0.0; n],
            ql: vec![0.0; n],
            qi: vec![0.0; n],
            b: vec![0.0; n],
            fx: vec![0.0; n],
            fy: vec![0.0; n],
            mz: vec![0.0; (nz + 1) * nc],
            lid: vec![0.0; nc],
            rhs: vec![0.0; nc],
            poisson,
            pr: vec![0.0; n],
            du: vec![0.0; n],
            dv: vec![0.0; n],
            scratch: Vec::new(),
            threads: 1,
            prof: [0.0; 8],
            nu_h: 5e-5 * dx * dx,
            rh_crit: 1.0,
            coriolis: true,
            sponge: Vec::new(),
            sponge_wind: Vec::new(),
            sponge_to_mean: true,
            last_solve: (0, 0.0),
            last_courant: 0.0,
            dyn_heat: 0.0,
            dyn_heat_centered: 0.0,
            grid,
        };
        m.sponge = (0..nz).map(|k| if k + 1 == nz { 1.0 / 600.0 } else if k + 2 == nz { 1.0 / 1800.0 } else if k + 3 == nz { 1.0 / 6000.0 } else { 0.0 }).collect();
        m.sponge_wind = wind_sponge(nz);
        m.fill_reference(0.0);
        m
    }

    /// Fill every air cell with the reference atmosphere at relative humidity `rh`
    /// of liquid saturation (0 for dry), at rest.
    pub fn fill_reference(&mut self, rh: f64) {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        for k in 0..nz {
            let r = &self.grid.reference;
            let qs = self.sat.q_sat_liq(r.t[k], r.p[k]);
            for c in 0..nc {
                let i = k * nc + c;
                self.thil[i] = r.theta[k];
                self.qt[i] = rh * qs;
                self.qr[i] = 0.0;
                self.qs[i] = 0.0;
                self.qa[i] = 0.0;
                self.ca[i] = 0.0;
                self.qw[i] = 0.0;
                self.qrc[i] = 0.0;
                self.qsc[i] = 0.0;
                self.u[i] = 0.0;
                self.v[i] = 0.0;
            }
        }
        self.diagnose();
        self.refresh_fluxes();
    }

    #[inline]
    pub fn idx(&self, k: usize, c: usize) -> usize {
        k * self.grid.nc + c
    }

    /// Saturation adjustment and buoyancy in every air cell.
    pub fn diagnose(&mut self) {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        let g = self.grid.reference.g;
        let (mut t_a, mut qv_a, mut ql_a, mut qi_a, mut b_a) = (std::mem::take(&mut self.t), std::mem::take(&mut self.qv), std::mem::take(&mut self.ql), std::mem::take(&mut self.qi), std::mem::take(&mut self.b));
        {
            let me = &*self;
            let (ct, cqv, cql, cqi, cb) = (Cells::new(&mut t_a), Cells::new(&mut qv_a), Cells::new(&mut ql_a), Cells::new(&mut qi_a), Cells::new(&mut b_a));
            par::chunks(me.threads, nc, |_, lo, hi| {
                for k in 0..nz {
                    let (p, pi, tbar) = (me.grid.reference.p[k], me.grid.reference.pi[k], me.grid.reference.t[k]);
                    for c in lo..hi {
                        let i = k * nc + c;
                        // SAFETY: each chunk writes the cells of its own columns only
                        unsafe {
                            if me.grid.a[i] <= 0.0 {
                                ct.set(i, tbar);
                                cqv.set(i, 0.0);
                                cql.set(i, 0.0);
                                cqi.set(i, 0.0);
                                cb.set(i, 0.0);
                                continue;
                            }
                            let m: Moist = adjust(&me.sat, me.thil[i] * pi, me.qt[i], p, me.rh_crit);
                            ct.set(i, m.t);
                            cqv.set(i, m.qv);
                            cql.set(i, m.ql);
                            cqi.set(i, m.qi);
                            cb.set(i, g * (t_density(&m, me.qr[i] + me.qs[i] + me.qa[i] + me.qw[i] + me.qrc[i] + me.qsc[i]) - tbar) / tbar);
                        }
                    }
                }
            });
        }
        self.t = t_a;
        self.qv = qv_a;
        self.ql = ql_a;
        self.qi = qi_a;
        self.b = b_a;
    }

    /// Mass fluxes through the walls from the winds, and the vertical flux from their convergence.
    pub fn refresh_fluxes(&mut self) {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        let (mut fx, mut fy, mut mz) = (std::mem::take(&mut self.fx), std::mem::take(&mut self.fy), std::mem::take(&mut self.mz));
        {
            let me = &*self;
            let (cfx, cfy) = (Cells::new(&mut fx), Cells::new(&mut fy));
            par::chunks(me.threads, nc, |_, lo, hi| {
                for k in 0..nz {
                    let rho = me.grid.reference.rho[k];
                    for c in lo..hi {
                        let j = me.grid.row(c);
                        let i = k * nc + c;
                        // SAFETY: own cells only
                        unsafe {
                            cfx.set(i, rho * me.grid.au[i] * me.grid.dy * me.u[i]);
                            cfy.set(i, rho * me.grid.av[i] * me.grid.dxn[j] * me.v[i]);
                        }
                    }
                }
            });
        }
        // the vertical flux reads the walls of the neighbours: after every wall is set
        {
            let me = &*self;
            let (fxr, fyr) = (&fx, &fy);
            let cmz = Cells::new(&mut mz);
            par::chunks(me.threads, nc, |_, lo, hi| {
                for c in lo..hi {
                    let kg = me.grid.kg[c];
                    let (w, s) = (me.grid.iw[c] as usize, me.grid.is_[c] as usize);
                    // SAFETY: own column's interfaces only
                    unsafe {
                        for k in 0..=kg.min(nz) {
                            cmz.set(k * nc + c, 0.0);
                        }
                        let mut m = 0.0;
                        for k in kg..nz {
                            let out = fxr[k * nc + c] - fxr[k * nc + w] + fyr[k * nc + c] - fyr[k * nc + s];
                            m -= out;
                            cmz.set((k + 1) * nc + c, m);
                        }
                        // The lid takes nothing: spread whatever the solve left over the column in proportion to the layers' mass.
                        let resid = cmz.get(nz * nc + c);
                        if resid != 0.0 {
                            let total: f64 = (kg..nz).map(|k| me.grid.reference.rho[k] * me.grid.a[k * nc + c]).sum();
                            let mut cum = 0.0;
                            for k in kg..nz {
                                cum += me.grid.reference.rho[k] * me.grid.a[k * nc + c];
                                *cmz.at_mut((k + 1) * nc + c) -= resid * cum / total;
                            }
                        }
                    }
                }
            });
        }
        self.fx = fx;
        self.fy = fy;
        self.mz = mz;
    }

    /// The largest Courant number of the winds over the cells.
    pub fn courant(&self) -> f64 {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        let parts = par::chunks_map(self.threads, nc, |_, lo, hi| {
            let mut m = 0.0f64;
            for k in 0..nz {
                for c in lo..hi {
                    let i = k * nc + c;
                    if self.grid.a[i] <= 0.0 {
                        continue;
                    }
                    let mass = self.grid.cell_mass(k, c);
                    // sum of outgoing flux magnitudes over the cell's mass, per second
                    let out = self.fx[i].abs().max(self.fx[k * nc + self.grid.iw[c] as usize].abs()) + self.fy[i].abs().max(self.fy[k * nc + self.grid.is_[c] as usize].abs()) + self.mz[(k + 1) * nc + c].abs().max(self.mz[k * nc + c].abs());
                    m = m.max(out / mass);
                }
            }
            m
        });
        parts.into_iter().fold(0.0, f64::max)
    }

    /// Pressure of the hydrostatic buoyancy at each cell's middle (Pa), integrated down from the lid.
    fn buoyancy_pressure(&mut self) {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        let mut pr = std::mem::take(&mut self.pr);
        {
            let me = &*self;
            let cp = Cells::new(&mut pr);
            par::chunks(me.threads, nc, |_, lo, hi| {
                for c in lo..hi {
                    let mut p = 0.0;
                    for k in (0..nz).rev() {
                        let i = k * nc + c;
                        let r = &me.grid.reference;
                        let w = r.rho[k] * me.b[i] * r.dz[k];
                        // SAFETY: own column
                        unsafe { cp.set(i, p - 0.5 * w) };
                        p -= w;
                    }
                }
            });
        }
        self.pr = pr;
    }

    /// The winds' tendencies (pressure, Earth's turning, advection, diffusion) of the columns `lo..hi`, written into `du` and `dv`.
    fn momentum_tend(&self, lo: usize, hi: usize, du: &Cells<f64>, dv: &Cells<f64>) {
        let (nz, nc, nx) = (self.grid.nz, self.grid.nc, self.grid.nx);
        for k in 0..nz {
            let rho = self.grid.reference.rho[k];
            for c in lo..hi {
                let i = k * nc + c;
                let j = self.grid.row(c);
                let (e, w, n, s) = (self.grid.ie[c] as usize, self.grid.iw[c] as usize, self.grid.inn[c] as usize, self.grid.is_[c] as usize);
                // ---- u at the east face of c ----
                if self.grid.au[i] > 0.0 {
                    let ie = k * nc + e;
                    let mut t = -(self.pr[ie] - self.pr[i]) / (rho * self.grid.dxr[j]);
                    // advection by the walls' mass fluxes, in advective form
                    let ee = self.grid.ie[e] as usize;
                    let (uc, ue, uw) = (self.u[i], if self.grid.au[ie] > 0.0 { self.u[ie] } else { self.u[i] }, if self.grid.au[k * nc + w] > 0.0 { self.u[k * nc + w] } else { self.u[i] });
                    let uee = if self.grid.au[k * nc + ee] > 0.0 { self.u[k * nc + ee] } else { ue };
                    let uww = {
                        let ww = self.grid.iw[w] as usize;
                        if self.grid.au[k * nc + ww] > 0.0 { self.u[k * nc + ww] } else { uw }
                    };
                    let f_e = 0.5 * (self.fx[i] + self.fx[ie]);
                    let f_w = 0.5 * (self.fx[k * nc + w] + self.fx[i]);
                    let u_e = face(f_e, uw, uc, ue, uee);
                    let u_w = face(f_w, uww, uw, uc, ue);
                    // north / south neighbours of the u point
                    let un = if self.grid.au[k * nc + n] > 0.0 { self.u[k * nc + n] } else { uc };
                    let us = if self.grid.au[k * nc + s] > 0.0 { self.u[k * nc + s] } else { uc };
                    let unn = {
                        let nn = self.grid.inn[n] as usize;
                        if self.grid.au[k * nc + nn] > 0.0 { self.u[k * nc + nn] } else { un }
                    };
                    let uss = {
                        let ss = self.grid.is_[s] as usize;
                        if self.grid.au[k * nc + ss] > 0.0 { self.u[k * nc + ss] } else { us }
                    };
                    let f_n = 0.5 * (self.fy[i] + self.fy[ie]);
                    let f_s = 0.5 * (self.fy[k * nc + s] + self.fy[k * nc + self.grid.is_[e] as usize]);
                    let u_n = face(f_n, us, uc, un, unn);
                    let u_s = face(f_s, uss, us, uc, un);
                    let mass = rho * self.grid.au[i] * self.grid.dy * self.grid.dxr[j];
                    let mut adv = f_e * (u_e - uc) - f_w * (u_w - uc) + f_n * (u_n - uc) - f_s * (u_s - uc);
                    // vertical: first order upwind of the mean vertical flux
                    let m_top = 0.5 * (self.mz[(k + 1) * nc + c] + self.mz[(k + 1) * nc + e]);
                    let m_bot = 0.5 * (self.mz[k * nc + c] + self.mz[k * nc + e]);
                    if k + 1 < nz && self.grid.au[i + nc] > 0.0 {
                        adv += m_top.max(0.0) * 0.0 + (if m_top < 0.0 { m_top * (self.u[i + nc] - uc) } else { 0.0 });
                    }
                    if k > 0 && self.grid.au[i - nc] > 0.0 {
                        adv += if m_bot > 0.0 { -m_bot * (self.u[i - nc] - uc) } else { 0.0 };
                    }
                    t -= adv / mass;
                    // Earth's turning: v averaged to the u point
                    if self.coriolis {
                        let vbar = 0.25 * (self.v[i] + self.v[k * nc + e] + self.v[k * nc + s] + self.v[k * nc + self.grid.is_[e] as usize]);
                        t += self.grid.fc[j] * vbar;
                    }
                    // diffusion
                    t += self.nu_h * (ue + uw + un + us - 4.0 * uc) / (self.grid.dxr[j] * self.grid.dxr[j]);
                    // SAFETY: each chunk writes the tendencies of its own columns only
                    unsafe { du.set(i, t) };
                } else {
                    unsafe { du.set(i, 0.0) };
                }
                // ---- v at the north face of c ----
                if self.grid.av[i] > 0.0 {
                    let inn = k * nc + n;
                    let mut t = -(self.pr[inn] - self.pr[i]) / (rho * self.grid.dy);
                    let nn = self.grid.inn[n] as usize;
                    let (vc, vn, vs) = (self.v[i], if self.grid.av[inn] > 0.0 { self.v[inn] } else { self.v[i] }, if self.grid.av[k * nc + s] > 0.0 { self.v[k * nc + s] } else { self.v[i] });
                    let vnn = if self.grid.av[k * nc + nn] > 0.0 { self.v[k * nc + nn] } else { vn };
                    let vss = {
                        let ss = self.grid.is_[s] as usize;
                        if self.grid.av[k * nc + ss] > 0.0 { self.v[k * nc + ss] } else { vs }
                    };
                    let f_n = 0.5 * (self.fy[i] + self.fy[inn]);
                    let f_s = 0.5 * (self.fy[k * nc + s] + self.fy[i]);
                    let v_n = face(f_n, vs, vc, vn, vnn);
                    let v_s = face(f_s, vss, vs, vc, vn);
                    let ve = if self.grid.av[k * nc + e] > 0.0 { self.v[k * nc + e] } else { vc };
                    let vw = if self.grid.av[k * nc + w] > 0.0 { self.v[k * nc + w] } else { vc };
                    let vee = {
                        let ee = self.grid.ie[e] as usize;
                        if self.grid.av[k * nc + ee] > 0.0 { self.v[k * nc + ee] } else { ve }
                    };
                    let vww = {
                        let ww = self.grid.iw[w] as usize;
                        if self.grid.av[k * nc + ww] > 0.0 { self.v[k * nc + ww] } else { vw }
                    };
                    let f_e = 0.5 * (self.fx[i] + self.fx[inn]);
                    let f_w = 0.5 * (self.fx[k * nc + w] + self.fx[k * nc + self.grid.iw[n] as usize]);
                    let v_e = face(f_e, vw, vc, ve, vee);
                    let v_w = face(f_w, vww, vw, vc, ve);
                    let jn = (j + 1) % self.grid.ny;
                    let mass = rho * self.grid.av[i] * self.grid.dxn[j] * self.grid.dy;
                    let mut adv = f_n * (v_n - vc) - f_s * (v_s - vc) + f_e * (v_e - vc) - f_w * (v_w - vc);
                    let m_top = 0.5 * (self.mz[(k + 1) * nc + c] + self.mz[(k + 1) * nc + n]);
                    let m_bot = 0.5 * (self.mz[k * nc + c] + self.mz[k * nc + n]);
                    if k + 1 < nz && self.grid.av[i + nc] > 0.0 && m_top < 0.0 {
                        adv += m_top * (self.v[i + nc] - vc);
                    }
                    if k > 0 && self.grid.av[i - nc] > 0.0 && m_bot > 0.0 {
                        adv -= m_bot * (self.v[i - nc] - vc);
                    }
                    t -= adv / mass;
                    if self.coriolis {
                        let ubar = 0.25 * (self.u[i] + self.u[k * nc + w] + self.u[k * nc + n] + self.u[k * nc + self.grid.iw[n] as usize]);
                        t -= self.grid.fn_[j] * ubar;
                    }
                    t += self.nu_h * (ve + vw + vn + vs - 4.0 * vc) / (self.grid.dxn[j] * self.grid.dxn[j]);
                    let _ = (jn, nx);
                    unsafe { dv.set(i, t) };
                } else {
                    unsafe { dv.set(i, 0.0) };
                }
            }
        }
    }

    /// Winds: buoyancy pressure, Earth's turning, advection and diffusion.
    fn momentum(&mut self, dt: f64) {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        self.buoyancy_pressure();
        let mut du = std::mem::take(&mut self.du);
        let mut dv = std::mem::take(&mut self.dv);
        {
            let me = &*self;
            let (cdu, cdv) = (Cells::new(&mut du), Cells::new(&mut dv));
            par::chunks(me.threads, nc, |_, lo, hi| me.momentum_tend(lo, hi, &cdu, &cdv));
        }
        let mut u = std::mem::take(&mut self.u);
        let mut v = std::mem::take(&mut self.v);
        {
            let me = &*self;
            let (cu, cv) = (Cells::new(&mut u), Cells::new(&mut v));
            let (rdu, rdv) = (&du, &dv);
            par::chunks(me.threads, nc, |_, lo, hi| {
                for k in 0..nz {
                    // the damping toward zero (the first pass's lid sponge) only when the sponge is not the one that keeps the layer's mean wind
                    let a = if me.sponge_to_mean { 1.0 } else { 1.0 / (1.0 + dt * me.sponge_wind[k]) };
                    for c in lo..hi {
                        let i = k * nc + c;
                        // SAFETY: own cells
                        unsafe {
                            cu.set(i, (cu.get(i) + dt * rdu[i]) * a);
                            cv.set(i, (cv.get(i) + dt * rdv[i]) * a);
                        }
                    }
                }
            });
        }
        if self.sponge_to_mean {
            // the sponge: the waves under the lid are the winds' departures from the layer's mean wind; those are damped, the mean (the large-scale
            // air's to set) is kept
            let g = &self.grid;
            for k in 0..nz {
                if self.sponge_wind[k] <= 0.0 {
                    continue;
                }
                let f = dt * self.sponge_wind[k] / (1.0 + dt * self.sponge_wind[k]);
                for (w, face) in [(&mut u, &g.au), (&mut v, &g.av)] {
                    let (mut sum, mut wt) = (0.0, 0.0);
                    for c in 0..nc {
                        sum += w[k * nc + c] * face[k * nc + c];
                        wt += face[k * nc + c];
                    }
                    if wt > 0.0 {
                        let mean = sum / wt;
                        for c in 0..nc {
                            if face[k * nc + c] > 0.0 {
                                w[k * nc + c] -= f * (w[k * nc + c] - mean);
                            }
                        }
                    }
                }
            }
        }
        self.u = u;
        self.v = v;
        self.du = du;
        self.dv = dv;
    }

    /// Remove the divergence of each column's total flux with the lid's pressure.
    pub fn project(&mut self) {
        let t_rhs = std::time::Instant::now();
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        // out[c] = net horizontal outflow of the column, kg/s
        let mut rhs = std::mem::take(&mut self.rhs);
        rhs.clear();
        rhs.resize(nc, 0.0);
        {
            let me = &*self;
            let crhs = Cells::new(&mut rhs);
            par::chunks(me.threads, nc, |_, lo, hi| {
                for c in lo..hi {
                    let j = me.grid.row(c);
                    let w = me.grid.iw[c] as usize;
                    let s = me.grid.is_[c] as usize;
                    let js = me.grid.row(s);
                    let mut acc = 0.0;
                    for k in 0..nz {
                        let rho = me.grid.reference.rho[k];
                        let i = k * nc + c;
                        let fxe = rho * me.grid.au[i] * me.grid.dy * me.u[i];
                        let fxw = rho * me.grid.au[k * nc + w] * me.grid.dy * me.u[k * nc + w];
                        let fyn = rho * me.grid.av[i] * me.grid.dxn[j] * me.v[i];
                        let fys = rho * me.grid.av[k * nc + s] * me.grid.dxn[js] * me.v[k * nc + s];
                        acc -= fxe - fxw + fyn - fys;
                    }
                    // SAFETY: own column
                    unsafe { crhs.set(c, acc) };
                }
            });
        }
        self.prof[1] += t_rhs.elapsed().as_secs_f64();
        let t_solve = std::time::Instant::now();
        let mut lid = std::mem::take(&mut self.lid);
        self.poisson.threads = self.threads;
        self.last_solve = self.poisson.solve(&rhs, &mut lid, 1e-10, 60);
        self.prof[2] += t_solve.elapsed().as_secs_f64();
        let t_corr = std::time::Instant::now();
        let mut u = std::mem::take(&mut self.u);
        let mut v = std::mem::take(&mut self.v);
        {
            let me = &*self;
            let (cu, cv) = (Cells::new(&mut u), Cells::new(&mut v));
            let lidr = &lid;
            par::chunks(me.threads, nc, |_, lo, hi| {
                for k in 0..nz {
                    let rho = me.grid.reference.rho[k];
                    for c in lo..hi {
                        let j = me.grid.row(c);
                        let i = k * nc + c;
                        let e = me.grid.ie[c] as usize;
                        let n = me.grid.inn[c] as usize;
                        // SAFETY: own cells
                        unsafe {
                            if me.grid.au[i] > 0.0 {
                                *cu.at_mut(i) -= (lidr[e] - lidr[c]) / (rho * me.grid.dxr[j]);
                            }
                            if me.grid.av[i] > 0.0 {
                                *cv.at_mut(i) -= (lidr[n] - lidr[c]) / (rho * me.grid.dy);
                            }
                        }
                    }
                }
            });
        }
        self.u = u;
        self.v = v;
        self.lid = lid;
        self.rhs = rhs;
        self.prof[3] += t_corr.elapsed().as_secs_f64();
    }

    /// One flux-form advection step of a scalar by the current mass fluxes, in place.
    pub fn advect(&mut self, s: &mut [f64], dt: f64) {
        self.advect_multi(&mut [s], dt);
    }

    /// One flux-form advection step (van Leer limited, second order upwind) of several scalars at once by the current mass fluxes, in place: the walls'
    /// fluxes and the new values, two passes over the columns for all of them.
    pub fn advect_multi(&mut self, ss: &mut [&mut [f64]], dt: f64) {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        while self.scratch.len() < ss.len() {
            self.scratch.push(AdvScratch::default());
        }
        let mut scratch = std::mem::take(&mut self.scratch);
        for sc in scratch.iter_mut().take(ss.len()) {
            sc.sfx.resize(nz * nc, 0.0);
            sc.sfy.resize(nz * nc, 0.0);
            sc.sfz.resize((nz + 1) * nc, 0.0);
            sc.snew.resize(nz * nc, 0.0);
        }
        // fluxes of the scalar through the east and north walls and the floors
        {
            let me = &*self;
            let g = &me.grid;
            let dz = &g.reference.dz;
            let cells: Vec<(Cells<f64>, Cells<f64>, Cells<f64>)> = scratch.iter_mut().take(ss.len()).map(|sc| (Cells::new(&mut sc.sfx), Cells::new(&mut sc.sfy), Cells::new(&mut sc.sfz))).collect();
            let sr: Vec<&[f64]> = ss.iter().map(|x| &**x).collect();
            par::chunks(me.threads, nc, |_, lo, hi| {
                for (n, s) in sr.iter().enumerate() {
                    let (sfx, sfy, sfz) = (&cells[n].0, &cells[n].1, &cells[n].2);
                    for k in 0..nz {
                        for c in lo..hi {
                            let i = k * nc + c;
                            let (e, w, nn_, so) = (g.ie[c] as usize, g.iw[c] as usize, g.inn[c] as usize, g.is_[c] as usize);
                            // SAFETY: each chunk writes the fluxes of its own cells only
                            unsafe {
                                // east wall
                                sfx.set(
                                    i,
                                    if me.fx[i] != 0.0 && g.au[i] > 0.0 {
                                        let l = s[i];
                                        let r = s[k * nc + e];
                                        let ll = if g.au[k * nc + w] > 0.0 { s[k * nc + w] } else { l };
                                        let ee = g.ie[e] as usize;
                                        let rr = if g.au[k * nc + ee] > 0.0 { s[k * nc + ee] } else { r };
                                        me.fx[i] * face(me.fx[i], ll, l, r, rr)
                                    } else {
                                        0.0
                                    },
                                );
                                sfy.set(
                                    i,
                                    if me.fy[i] != 0.0 && g.av[i] > 0.0 {
                                        let l = s[i];
                                        let r = s[k * nc + nn_];
                                        let ll = if g.av[k * nc + so] > 0.0 { s[k * nc + so] } else { l };
                                        let nn = g.inn[nn_] as usize;
                                        let rr = if g.av[k * nc + nn] > 0.0 { s[k * nc + nn] } else { r };
                                        me.fy[i] * face(me.fy[i], ll, l, r, rr)
                                    } else {
                                        0.0
                                    },
                                );
                            }
                        }
                    }
                    for k in 0..=nz {
                        for c in lo..hi {
                            let m = me.mz[k * nc + c];
                            // SAFETY: own interfaces
                            unsafe {
                                sfz.set(
                                    k * nc + c,
                                    if k == 0 || k == nz || m == 0.0 || k <= g.kg[c] {
                                        0.0
                                    } else {
                                        // between layer k-1 and k
                                        let lo_v = s[(k - 1) * nc + c];
                                        let hi_v = s[k * nc + c];
                                        let dzlo = dz[k - 1];
                                        let dzhi = dz[k];
                                        let d0 = 0.5 * (dzlo + dzhi);
                                        let val = if m > 0.0 {
                                            // from below: slope at k-1
                                            let a = if k >= 2 && k - 1 > g.kg[c] { (lo_v - s[(k - 2) * nc + c]) / (0.5 * (dzlo + dz[k - 2])) } else { 0.0 };
                                            let bb = (hi_v - lo_v) / d0;
                                            lo_v + 0.5 * dzlo * vl(a, bb)
                                        } else {
                                            let a = (hi_v - lo_v) / d0;
                                            let bb = if k + 1 < nz { (s[(k + 1) * nc + c] - hi_v) / (0.5 * (dzhi + dz[k + 1])) } else { 0.0 };
                                            hi_v - 0.5 * dzhi * vl(a, bb)
                                        };
                                        m * val
                                    },
                                );
                            }
                        }
                    }
                }
            });
        }
        // the new values, from the neighbours' fluxes (all set)
        {
            let me = &*self;
            let g = &me.grid;
            let sr: Vec<&[f64]> = ss.iter().map(|x| &**x).collect();
            let mut sc_ref: Vec<(&[f64], &[f64], &[f64])> = Vec::new();
            let mut cn: Vec<Cells<f64>> = Vec::new();
            for sc in scratch.iter_mut().take(ss.len()) {
                let AdvScratch { sfx, sfy, sfz, snew } = sc;
                sc_ref.push((&sfx[..], &sfy[..], &sfz[..]));
                cn.push(Cells::new(&mut snew[..]));
            }
            par::chunks(me.threads, nc, |_, lo, hi| {
                for n in 0..sr.len() {
                    let (s, (sfx, sfy, sfz)) = (sr[n], sc_ref[n]);
                    for k in 0..nz {
                        for c in lo..hi {
                            let i = k * nc + c;
                            // SAFETY: own cells
                            unsafe {
                                if g.a[i] <= 0.0 {
                                    cn[n].set(i, s[i]);
                                    continue;
                                }
                                let (w, so) = (g.iw[c] as usize, g.is_[c] as usize);
                                let net = sfx[i] - sfx[k * nc + w] + sfy[i] - sfy[k * nc + so] + sfz[(k + 1) * nc + c] - sfz[k * nc + c];
                                cn[n].set(i, s[i] - dt * net / g.cell_mass(k, c));
                            }
                        }
                    }
                }
            });
        }
        for (n, s) in ss.iter_mut().enumerate() {
            s.copy_from_slice(&scratch[n].snew);
        }
        self.scratch = scratch;
    }

    /// Advance the dynamics by `dt` seconds (winds, then the scalars they carry), no sub-division.
    pub fn dynamics(&mut self, dt: f64) {
        let t = std::time::Instant::now();
        self.momentum(dt);
        self.prof[0] += t.elapsed().as_secs_f64();
        self.project();
        let t = std::time::Instant::now();
        self.refresh_fluxes();
        self.prof[4] += t.elapsed().as_secs_f64();
        let mut thil = std::mem::take(&mut self.thil);
        let mut qt = std::mem::take(&mut self.qt);
        let mut qr = std::mem::take(&mut self.qr);
        let mut qs = std::mem::take(&mut self.qs);
        let mut qa = std::mem::take(&mut self.qa);
        let mut ca = std::mem::take(&mut self.ca);
        let mut qw = std::mem::take(&mut self.qw);
        let mut qrc = std::mem::take(&mut self.qrc);
        let mut qsc = std::mem::take(&mut self.qsc);
        let t = std::time::Instant::now();
        // (eighth pass) the enthalpy the vertical flux of theta_il moves between layers, centered (before the advection, the old values)
        let cen = self.floor_heat(&thil, None, dt);
        self.advect_multi(&mut [&mut thil[..], &mut qt[..], &mut qr[..], &mut qs[..], &mut qa[..], &mut ca[..], &mut qw[..], &mut qrc[..], &mut qsc[..]], dt);
        let full = self.floor_heat(&thil, Some(&self.scratch[0].sfz), dt);
        self.dyn_heat += full;
        self.dyn_heat_centered += cen;
        self.prof[5] += t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        self.relax_sponge(&mut thil, dt);
        self.relax_sponge(&mut qt, dt);
        self.relax_sponge(&mut qr, dt);
        self.relax_sponge(&mut qs, dt);
        self.relax_sponge(&mut qa, dt);
        self.relax_sponge(&mut ca, dt);
        self.relax_sponge(&mut qw, dt);
        self.relax_sponge(&mut qrc, dt);
        self.relax_sponge(&mut qsc, dt);
        self.prof[6] += t.elapsed().as_secs_f64();
        for x in ca.iter_mut() {
            *x = x.clamp(0.0, 1.0);
        }
        self.thil = thil;
        self.qt = qt;
        self.qr = qr;
        self.qs = qs;
        self.qa = qa;
        self.ca = ca;
        self.qw = qw;
        self.qrc = qrc;
        self.qsc = qsc;
        let t = std::time::Instant::now();
        self.diagnose();
        self.prof[7] += t.elapsed().as_secs_f64();
    }

    /// (eighth pass) The enthalpy, J, the flux of theta_il through the floors moves over `dt`: sum of cp (pi_k - pi_(k-1)) F_k dt over the floors, with F_k the
    /// advection's own flux (`sfz`, the limiter's face values) or, without it, the mass flux times the mean of the two layers' theta_il. Summed in a fixed
    /// order (the same on any number of threads).
    fn floor_heat(&self, thil: &[f64], sfz: Option<&Vec<f64>>, dt: f64) -> f64 {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        let pi = &self.grid.reference.pi;
        let mut tot = 0.0;
        for k in 1..nz {
            let dpi = super::thermo::CP_D * (pi[k] - pi[k - 1]);
            let mut s = 0.0;
            for c in 0..nc {
                if k <= self.grid.kg[c] {
                    continue;
                }
                let i = k * nc + c;
                let m = self.mz[i];
                if m == 0.0 {
                    continue;
                }
                s += match sfz {
                    Some(f) => f[i],
                    None => m * 0.5 * (thil[i - nc] + thil[i]),
                };
            }
            tot += dpi * s * dt;
        }
        tot
    }

    /// Relax a scalar toward its mass-weighted mean over the layer in the sponge layers (the mean is kept).
    fn relax_sponge(&self, s: &mut [f64], dt: f64) {
        let nc = self.grid.nc;
        for k in 0..self.grid.nz {
            if self.sponge[k] <= 0.0 {
                continue;
            }
            let (mut sum, mut mass) = (0.0, 0.0);
            for c in 0..nc {
                let m = self.grid.cell_mass(k, c);
                sum += s[k * nc + c] * m;
                mass += m;
            }
            let mean = sum / mass;
            let f = dt * self.sponge[k] / (1.0 + dt * self.sponge[k]);
            for c in 0..nc {
                if self.grid.a[k * nc + c] > 0.0 {
                    s[k * nc + c] -= f * (s[k * nc + c] - mean);
                }
            }
        }
    }

    /// Speed of the fastest internal gravity wave the lid lets through, m/s: the
    /// first vertical mode, c = (integral of N dz) / pi over the reference air.
    pub fn wave_speed(&self) -> f64 {
        let r = &self.grid.reference;
        let mut sum = 0.0;
        for k in 0..r.nz() {
            let (lo, hi) = (k.saturating_sub(1), (k + 1).min(r.nz() - 1));
            let dth = (r.theta[hi] - r.theta[lo]) / (r.zc[hi] - r.zc[lo]);
            let n2 = (r.g / r.theta[k] * dth).max(0.0);
            sum += n2.sqrt() * r.dz[k];
        }
        sum / std::f64::consts::PI
    }

    /// Advance by `dt` in sub-steps short enough for every Courant number and the
    /// internal gravity waves: forward-backward stepping on the C grid is stable
    /// for c dt / dx under about 0.7 (judgment: held to 0.5).
    pub fn advance(&mut self, dt: f64) -> usize {
        let mut left = dt;
        let mut n = 0;
        let dmin = self.grid.dy.min(self.grid.dxr.iter().cloned().fold(f64::INFINITY, f64::min));
        let c_wave = self.wave_speed();
        while left > 1e-9 {
            let cu = self.courant().max(1e-9);
            self.last_courant = cu;
            let step = (0.4 / cu).min(0.5 * dmin / c_wave).min(left);
            self.dynamics(step);
            left -= step;
            n += 1;
        }
        n
    }

    /// Total of a per-kilogram scalar over the domain, kg of it.
    pub fn total(&self, s: &[f64]) -> f64 {
        let (nz, nc) = (self.grid.nz, self.grid.nc);
        let mut t = 0.0;
        for k in 0..nz {
            for c in 0..nc {
                t += s[k * nc + c] * self.grid.cell_mass(k, c);
            }
        }
        t
    }
}
