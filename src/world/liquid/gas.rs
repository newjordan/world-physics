//! The air over the liquids and the water in it: vapour (unseen) and mist (condensed droplets: what a steam plume is to
//! the eye), on a grid coarser than the liquids' (`r` liquid cells a side).
//!
//! - **Lift.** A parcel of air and vapour at temperature T weighs n M per volume, its moles n = p / (R T) at the region's
//!   pressure, its molar mass the mixture's of the world's air (nitrogen) and water (18 g/mol), its mist carried as
//!   weight; it is lifted by g (rho_air - rho) / rho_air (Boussinesq: the lift in the momentum only).
//! - **Flow.** The velocities on the cells' faces are carried by themselves (semi-Lagrangian), lifted, and made
//!   divergence-free (a pressure solved by red-black over-relaxation, warm-started each step), closed at rock and
//!   liquid, open to the sky at the top, the sides held at the wind.
//! - **Water.** Vapour and mist are carried in flux form, a whole number of milligrams from cell to cell (exact: what
//!   leaves the box is booked as escaped), with a turbulent mixing (judgment) and the mist settling at Stokes' speed.
//!   Each step the cell is brought to saturation: vapour over IAPWS-IF97's saturation pressure condenses to mist, mist
//!   in drier air evaporates, the latent heat warming or cooling the air. Mist settling onto rock or water comes back
//!   as water (`Back::deposits`).

use super::par::{self, Shared};
use super::props::{self, Ambient, CP_AIR, CP_VAPOUR, M_WATER, R_GAS};
use super::Region;

/// judgment: turbulent mixing of the plume with the air round it, m2/s (an eddy diffusivity of the order a plume of tens
/// of metres has; the flow resolved on the grid carries the rest).
pub const K_TURB: f64 = 0.5;
/// The plume's entrainment coefficient: the air round it drawn in at 0.12 of its rising speed (Morton, Taylor & Turner's
/// "about ... 0.12 for vertical, buoyant plumes", source notes: plume-entrainment.md). On the grid the entrainment
/// is a mixing across the plume's edge: K = ENTRAIN |w| h (judgment: the edge one cell thick), over K_TURB, for the
/// vapour, the mist, the heat and the momentum alike.
pub const ENTRAIN: f64 = 0.12;
/// The mist's droplets: effective radius 10 um, the top of Nurowska et al. 2025's 8-10 um measured in fog (steam-plume.md
/// B1; judgment: a steam plume's droplets taken as fog's).
pub const DROPLET_R_M: f64 = 10.0e-6;
/// Liquid water's density for the droplets, kg/m3 (NIST at 20 C, water-steam.md B2).
const RHO_DROP: f64 = 998.21;
/// judgment: the air's velocities are calmed by 0.1 /s (a sub-grid drag the coarse grid cannot resolve).
const CALM: f64 = 0.1;
/// Pressure iterations a step (red-black SOR), and the over-relaxation.
const ITERS: usize = 40;
const OMEGA: f32 = 1.7;

/// What the liquids give the air in a step: vapour (gas cell, milligrams, its temperature K) and heat (gas cell, J).
#[derive(Default, Debug)]
pub struct Inject {
    pub vapour: Vec<(usize, i64, f64)>,
    pub heat: Vec<(usize, f64)>,
    /// LIVE CYCLE v3: sea spray lifted with the steam (`Liquids::spray`): (gas cell, mg of liquid water, its temperature K), as mist.
    pub mist: Vec<(usize, i64, f64)>,
}

/// What the air gives back: mist settled out of a cell onto rock or water (gas cell, milligrams).
#[derive(Default, Debug)]
pub struct Back {
    pub deposits: Vec<(usize, i64)>,
}

pub struct Gas {
    /// Liquid cells a side per gas cell; the cell's side (m); cells along x, y, z (z from the region's floor).
    pub r: usize,
    pub h: f64,
    pub n: [usize; 3],
    /// Vapour and mist, mg; the air's temperature, K.
    pub vap: Vec<i64>,
    pub mist: Vec<i64>,
    pub t: Vec<f32>,
    /// Face velocities, m/s.
    pub u: Vec<f32>,
    pub v: Vec<f32>,
    pub w: Vec<f32>,
    phi: Vec<f32>,
    /// Open to the air (1) or closed by rock or liquid (0).
    pub open: Vec<u8>,
    pub t_amb: f32,
    /// Milligrams owed to the liquids (mist deposited, less than a gram), kept in the books here.
    pub carry_mg: i64,
    /// Milligrams of vapour and mist that left the box.
    pub escaped_mg: i64,
    /// WIRE v2: of `escaped_mg`, the milligrams that left through each column of gas cells (x, y) since the last `take_escaped_by_column` (the weather's
    /// hand-over: `react::wire::Wire::vapour_to_air`). Not saved: a reader takes it every step.
    pub escaped_col_mg: Vec<i64>,
    /// Runs once anything has been given to it.
    pub on: bool,
    /// Scratch for a step: each cell's turbulent mixing, m2/s.
    kt: Vec<f32>,
    /// The wind at the box's sides, m/s (east, south).
    pub wind: [f64; 2],
    /// Whether mist is brought to saturation (off for a test of the carrying alone).
    pub saturate: bool,
    /// LIVE CYCLE (`world::cycle`): the air the box stands in, by gas layer (None: one temperature, `t_amb`, and dry, as before): its temperature
    /// (K) and the vapour it holds (kg/m3) at each layer's middle. With it the vapour and mist the box carries are what the liquids gave over that
    /// air's own (the vapour goes negative where the air's own vapour condensed in the plume), a cell's lift is against its layer's air, the air
    /// coming in at the sides and the top is its layer's, a cell rising cools at the dry adiabatic rate (g / cp of the mixture: the box's pressure
    /// falls with height as the air's does) and the mixing works on a cell's departure from its layer's temperature.
    pub amb_t: Option<Vec<f32>>,
    pub amb_vap: Option<Vec<f64>>,
    /// LIVE CYCLE: the pieces `carry_heat_layered` has cut its steps into, in all (a cost diagnostic).
    pub heat_pieces: u64,
    /// LIVE CYCLE v2: the air's calming (1/s), its background mixing (m2/s), its entrainment coefficient and the pressure
    /// solve's iterations, as set (`CALM`, `K_TURB`, `ENTRAIN`, `ITERS` by default: the plume's probe varies them).
    pub calm: f64,
    pub k_turb: f64,
    pub entrain: f64,
    /// LIVE CYCLE v3: the saturation's frost guard (see `saturation`). Off: as before.
    pub frost_guard: bool,
    pub iters: usize,
    /// LIVE CYCLE v2: the box's sides open (the pressure there the air's beyond, as at the top: air is drawn in or let out through
    /// them as the plume asks, the wind set on them before) rather than held at the wind. Off by default (as before).
    pub open_sides: bool,
    /// LIVE CYCLE v2: gas cells of open air added on every side of the liquids' footprint (the box wider than the region: a plume needs room to
    /// draw air in; `pad` cells each side, set before `configure`). Their ground is the region's edge column's carried out (`Liquids::gas_open`); mist
    /// that settles on it left the box (`Liquids::deposit`). Nought by default (as before).
    pub pad: usize,
    /// LIVE CYCLE v4: the steam rises as a moist plume of its own (`mtt_rise`: Morton, Taylor & Turner's entrainment, bent over by the wind, the
    /// steam condensing along the rise and its latent heat warming the plume) and is given to the air where the plume stops rising. None: the
    /// steam goes into the first open cell over where it boiled (as before). `mtt_last` holds the last step's plumes.
    pub mtt: Option<Mtt>,
    pub mtt_last: Vec<MttRise>,
}

/// LIVE CYCLE v4: the moist plume's settings (`Gas::mtt`).
#[derive(Clone, Copy, Debug)]
pub struct Mtt {
    /// The plume's entrainment coefficient along its axis (`MTT_ALPHA`) and across it in a wind (`MTT_ALPHA_WIND`).
    pub alpha_s: f64,
    pub alpha_v: f64,
    /// The sea's level over the gas cells' floor, m (where the steam leaves the water: the plume's source).
    pub sea_z: f64,
}

/// LIVE CYCLE v4: Morton, Taylor & Turner's top-hat entrainment coefficient for a plume, 0.12: plume-entrainment.md ("about ... 0.12 for vertical,
/// buoyant plumes"); Carazzo, Kaminski & Tait 2006 (cycle4-moist-plume.md B): "measured values vary between 0.10 and 0.16 in plumes" (their
/// Table 1: Rouse et al. 1952 0.120, Papanicolaou & List 0.121-0.130, Wang & Law 0.124).
pub const MTT_ALPHA: f64 = 0.12;
/// LIVE CYCLE v4: the entrainment across a bent plume by the wind, 0.3: Folch et al. (FPLUME, cycle4-moist-plume.md A): "αv ≈ 0.3−1.0" in the
/// review, and "recent 3D numerical simulation results for small-scale eruptions under strong wind fields suggest lower values of αv, in the
/// range 0.1 − 0.3 (Suzuki and Koyaguchi, 2015)". judgment: 0.3, where the two ranges meet (a small plume in a wind of 1-2 m/s).
pub const MTT_ALPHA_WIND: f64 = 0.3;

/// LIVE CYCLE v4: one plume of a step (`Gas::mtt_rise`): its source (gas cells x, y, m, and height over the sea), its steam (kg/s) and source
/// radius (m), where its axis stopped rising (downwind m, over the sea m) and its radius there, the top of its edge over the sea (the highest
/// axis height plus the radius there), whether it left the box before it stopped (through the top, or downwind past a side), the air's temperature in it 15 m downwind and 10 m over the
/// sea (Sansone et al. 2002's sample, K: the plume's where the point is inside it, else the air's), its water condensed at the top (share), and
/// its path (s, downwind, over the sea, radius, rise speed, temperature K, vapour share, liquid share; every metre of rise).
#[derive(Clone, Debug, Default)]
pub struct MttRise {
    pub src: [f64; 3],
    pub steam_kg_s: f64,
    pub b0: f64,
    pub end_d: f64,
    pub end_z: f64,
    pub end_b: f64,
    pub top_edge: f64,
    pub left: bool,
    pub near_t: f64,
    pub near_inside: bool,
    pub condensed: f64,
    pub path: Vec<[f64; 8]>,
}

impl Gas {
    pub fn new(region: &Region, amb: &Ambient) -> Gas {
        let r = ((2.0 / region.h).round() as usize).max(1);
        let n = [region.n[0].div_ceil(r), region.n[1].div_ceil(r), region.n[2].div_ceil(r)];
        let mut g = Gas {
            r,
            h: region.h * r as f64,
            n,
            vap: Vec::new(),
            mist: Vec::new(),
            t: Vec::new(),
            u: Vec::new(),
            v: Vec::new(),
            w: Vec::new(),
            phi: Vec::new(),
            open: Vec::new(),
            t_amb: amb.t_k as f32,
            carry_mg: 0,
            escaped_mg: 0,
            escaped_col_mg: Vec::new(),
            on: false,
            kt: Vec::new(),
            wind: [0.0; 2],
            saturate: true,
            amb_t: None,
            amb_vap: None,
            calm: CALM,
            k_turb: K_TURB,
            entrain: ENTRAIN,
            frost_guard: false,
            iters: ITERS,
            open_sides: false,
            pad: 0,
            heat_pieces: 0,
            mtt: None,
            mtt_last: Vec::new(),
        };
        g.resize(n);
        g
    }

    /// WIRE v2: the vapour and mist that left the box through each column of gas cells since the last call, mg (x, y order), and nought it.
    pub fn take_escaped_by_column(&mut self) -> Vec<i64> {
        let n = self.n[0] * self.n[1];
        let mut v = std::mem::take(&mut self.escaped_col_mg);
        v.resize(n, 0);
        self.escaped_col_mg = vec![0; n];
        v
    }

    /// Set the grid: `r` liquid cells a side, and its top `nz` cells (it may rise over the liquids' region).
    pub(crate) fn save(&self, o: &mut Vec<u8>) {
        use super::put;
        put(o, &self.vap);
        put(o, &self.mist);
        put(o, &self.t);
        put(o, &self.u);
        put(o, &self.v);
        put(o, &self.w);
        put(o, &self.phi);
        put(o, &self.open);
        put(o, &[self.carry_mg, self.escaped_mg]);
        put(o, &[self.on]);
    }

    pub(crate) fn load(&mut self, r: &mut &[u8]) {
        use super::take;
        self.vap = take(r);
        self.mist = take(r);
        self.t = take(r);
        self.u = take(r);
        self.v = take(r);
        self.w = take(r);
        self.phi = take(r);
        self.open = take(r);
        let books: Vec<i64> = take(r);
        (self.carry_mg, self.escaped_mg) = (books[0], books[1]);
        self.on = take::<bool>(r)[0];
    }

    pub fn configure(&mut self, region: &Region, r: usize, nz: usize) {
        self.r = r.max(1);
        self.h = region.h * self.r as f64;
        let p = 2 * self.pad;
        let n = [region.n[0].div_ceil(self.r) + p, region.n[1].div_ceil(self.r) + p, nz.max(region.n[2].div_ceil(self.r))];
        self.resize(n);
    }

    /// The middle of a gas column on the map (x, y), m.
    pub fn col_xy(&self, region: &Region, gi: usize, gj: usize) -> (f64, f64) {
        let p = self.pad as f64;
        (region.x0 + (gi as f64 - p + 0.5) * self.h, region.y0 + (gj as f64 - p + 0.5) * self.h)
    }

    /// The gas column's liquid footprint (its column in the region's gas cells without the pad), if it lies over the region.
    pub fn inner_col(&self, region: &Region, gi: usize, gj: usize) -> Option<(usize, usize)> {
        let (ii, jj) = (gi.checked_sub(self.pad)?, gj.checked_sub(self.pad)?);
        (ii < region.n[0].div_ceil(self.r) && jj < region.n[1].div_ceil(self.r)).then_some((ii, jj))
    }

    fn resize(&mut self, n: [usize; 3]) {
        self.n = n;
        let c = n[0] * n[1] * n[2];
        self.vap = vec![0; c];
        self.mist = vec![0; c];
        self.t = vec![self.t_amb; c];
        self.u = vec![0.0; (n[0] + 1) * n[1] * n[2]];
        self.v = vec![0.0; n[0] * (n[1] + 1) * n[2]];
        self.w = vec![0.0; n[0] * n[1] * (n[2] + 1)];
        self.phi = vec![0.0; c];
        self.open = vec![1; c];
        self.kt = vec![K_TURB as f32; c];
    }

    pub fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        (k * self.n[1] + j) * self.n[0] + i
    }
    fn iu(&self, i: usize, j: usize, k: usize) -> usize {
        (k * self.n[1] + j) * (self.n[0] + 1) + i
    }
    fn iv(&self, i: usize, j: usize, k: usize) -> usize {
        (k * (self.n[1] + 1) + j) * self.n[0] + i
    }
    fn iw(&self, i: usize, j: usize, k: usize) -> usize {
        (k * self.n[1] + j) * self.n[0] + i
    }

    /// The gas cell over a liquid cell.
    pub fn cell_of_liquid(&self, _region: &Region, i: usize, j: usize, k: usize) -> Option<usize> {
        let (gi, gj, gk) = (i / self.r + self.pad, j / self.r + self.pad, k / self.r);
        (gi < self.n[0] && gj < self.n[1] && gk < self.n[2]).then(|| self.idx(gi, gj, gk))
    }

    /// The air's temperature at a point of the map, if inside.
    pub fn temperature_at(&self, region: &Region, p: [f64; 3]) -> Option<f64> {
        let f = |v: f64, o: f64, n: usize, pad: usize| {
            let c = ((v - o) / self.h).floor() + pad as f64;
            (c >= 0.0 && (c as usize) < n).then_some(c as usize)
        };
        let (i, j, k) = (f(p[0], region.x0, self.n[0], self.pad)?, f(p[1], region.y0, self.n[1], self.pad)?, f(p[2], region.z0, self.n[2], 0)?);
        Some(f64::from(self.t[self.idx(i, j, k)]))
    }

    /// Vapour and mist in the box, mg.
    pub fn totals_mg(&self) -> (i64, i64) {
        (self.vap.iter().sum(), self.mist.iter().sum())
    }

    /// The mist's density in each cell, kg/m3 (for drawing).
    pub fn mist_density(&self) -> Vec<f32> {
        let vol = self.h * self.h * self.h;
        self.mist.iter().map(|&m| (m as f64 * 1.0e-6 / vol) as f32).collect()
    }

    /// Stokes' settling speed of the droplets in the world's air, m/s: v = 2/9 (rho_p - rho_f) g r^2 / mu (steam-plume.md
    /// C1; "a good approximation for the drag on cloud droplets falling in air", C2).
    pub fn settling(amb: &Ambient) -> f64 {
        2.0 / 9.0 * (RHO_DROP - amb.air_density(amb.t_k)) * amb.g * DROPLET_R_M * DROPLET_R_M / props::MU_AIR
    }

    /// A cell's heat capacity, J/K (its air, vapour and mist).
    fn heat_cap(&self, c: usize, amb: &Ambient) -> f64 {
        let vol = self.h * self.h * self.h;
        let t = f64::from(self.t[c]);
        let mv = self.vap[c] as f64 * 1.0e-6;
        let mm = self.mist[c] as f64 * 1.0e-6;
        let n_air = (amb.p_pa * vol / (R_GAS * t) - mv / M_WATER).max(0.0);
        n_air * amb.air_molar * CP_AIR + mv * CP_VAPOUR + mm * amb.water_cp
    }

    /// LIVE CYCLE v4: warm a cell's air by `j` joules (its heat capacity: air, vapour, mist).
    pub(crate) fn warm(&mut self, c: usize, j: f64, amb: &Ambient) {
        let cap = self.heat_cap(c, amb);
        self.t[c] += (j / cap) as f32;
    }

    /// The lift on a cell, m/s2 (up).
    fn lift(&self, c: usize, amb: &Ambient, rho_amb: f64) -> f64 {
        let vol = self.h * self.h * self.h;
        let t = f64::from(self.t[c]);
        let mv = self.vap[c] as f64 * 1.0e-6;
        let mm = self.mist[c] as f64 * 1.0e-6;
        let n_tot = amb.p_pa * vol / (R_GAS * t);
        let n_v = (mv / M_WATER).min(n_tot);
        let rho = ((n_tot - n_v) * amb.air_molar + n_v * M_WATER + mm) / vol;
        amb.g * (rho_amb - rho) / rho_amb
    }

    /// Step the air `dt` seconds with what the liquids gave it.
    pub fn step(&mut self, dt: f64, open: Vec<u8>, inj: Inject, amb: &Ambient) -> Back {
        let mut back = Back::default();
        if !self.on && inj.vapour.is_empty() && inj.heat.is_empty() && inj.mist.is_empty() {
            return back;
        }
        self.on = true;
        self.open = open;
        let [nx, ny, nz] = self.n;
        // LIVE CYCLE v4: the steam as plumes of their own
        let mut inj = inj;
        if self.mtt.is_some() {
            let vap = std::mem::take(&mut inj.vapour);
            self.mtt_rise(dt, vap, amb);
        }
        // what was given: into the first open cell up from where it was given
        for (c, mg, t_in) in inj.vapour {
            let c = self.open_above(c);
            let cap = self.heat_cap(c, amb);
            let add = mg as f64 * 1.0e-6 * CP_VAPOUR;
            self.t[c] = ((cap * f64::from(self.t[c]) + add * t_in) / (cap + add)) as f32;
            self.vap[c] += mg;
        }
        for (c, mg, t_in) in inj.mist {
            let c = self.open_above(c);
            let cap = self.heat_cap(c, amb);
            let add = mg as f64 * 1.0e-6 * amb.water_cp;
            self.t[c] = ((cap * f64::from(self.t[c]) + add * t_in) / (cap + add)) as f32;
            self.mist[c] += mg;
        }
        for (c, j) in inj.heat {
            let c = self.open_above(c);
            let cap = self.heat_cap(c, amb);
            self.t[c] += (j / cap) as f32;
        }
        // what a cell holds when liquid or rock has closed it goes up to the first open cell over it
        for c in 0..self.open.len() {
            if self.open[c] != 0 || (self.vap[c] == 0 && self.mist[c] == 0) {
                continue;
            }
            let up = self.open_above(c);
            if up != c && self.open[up] != 0 {
                let (v, m) = (self.vap[c], self.mist[c]);
                let (cu, cc) = (self.heat_cap(up, amb), self.heat_cap(c, amb));
                self.t[up] = ((cu * f64::from(self.t[up]) + cc * f64::from(self.t[c])) / (cu + cc)) as f32;
                self.vap[up] += v;
                self.mist[up] += m;
                self.vap[c] = 0;
                self.mist[c] = 0;
                self.t[c] = self.t_amb;
                if let Some(p) = &self.amb_t {
                    self.t[c] = p[c / (nx * ny)];
                }
            }
        }
        if self.saturate {
            self.saturation(amb);
        }
        // the lift
        let rho_amb = amb.air_density(f64::from(self.t_amb));
        {
            let lift: Vec<f32> = if self.amb_t.is_some() {
                self.lift_layered(amb)
            } else {
                (0..nx * ny * nz).map(|c| if self.open[c] != 0 && (self.vap[c] != 0 || self.mist[c] != 0 || self.t[c] != self.t_amb) { self.lift(c, amb, rho_amb) as f32 } else { 0.0 }).collect()
            };
            for k in 1..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let (a, b) = (self.idx(i, j, k - 1), self.idx(i, j, k));
                        if self.open[a] != 0 && self.open[b] != 0 {
                            let iw = self.iw(i, j, k);
                            self.w[iw] += (dt * 0.5 * f64::from(lift[a] + lift[b])) as f32;
                        }
                    }
                }
            }
        }
        self.mixing();
        self.advect_velocity(dt);
        self.diffuse_velocity(dt);
        self.bounds();
        self.project();
        let v_s = Self::settling(amb);
        self.carry_masses(dt, v_s, &mut back);
        if self.amb_t.is_some() {
            self.carry_heat_layered(dt, amb);
        } else {
            self.carry_heat(dt);
        }
        back
    }

    /// LIVE CYCLE: the background vapour of a cell's layer, kg (nought without `amb_vap`).
    fn bg_kg(&self, c: usize) -> f64 {
        let vol = self.h * self.h * self.h;
        self.amb_vap.as_ref().map_or(0.0, |v| v[c / (self.n[0] * self.n[1])] * vol)
    }

    /// LIVE CYCLE: each open cell's lift (m/s2, up) against its own layer's air (`amb_t`, `amb_vap`), the mixture's density at the box's pressure.
    fn lift_layered(&self, amb: &Ambient) -> Vec<f32> {
        let [nx, ny, nz] = self.n;
        let vol = self.h * self.h * self.h;
        let prof = self.amb_t.as_ref().expect("a layered air");
        let rho = |t: f64, mv: f64, mm: f64| {
            let n_tot = amb.p_pa * vol / (R_GAS * t);
            let n_v = (mv / M_WATER).clamp(0.0, n_tot);
            ((n_tot - n_v) * amb.air_molar + n_v * M_WATER + mm) / vol
        };
        let ref_rho: Vec<f64> = (0..nz).map(|k| rho(f64::from(prof[k]), self.bg_kg(k * nx * ny), 0.0)).collect();
        (0..nx * ny * nz)
            .map(|c| {
                if self.open[c] == 0 {
                    return 0.0;
                }
                let k = c / (nx * ny);
                let r = rho(f64::from(self.t[c]), self.bg_kg(c) + self.vap[c] as f64 * 1.0e-6, self.mist[c].max(0) as f64 * 1.0e-6);
                (amb.g * (ref_rho[k] - r) / ref_rho[k]) as f32
            })
            .collect()
    }

    /// LIVE CYCLE: `carry_heat` in a layered air: air coming in at the box's sides and top is its layer's (`amb_t`), the mixing works on the departure
    /// from the layer's temperature, and a cell's vertical motion (its faces' mean) cools or warms it at the dry adiabatic rate, g / cp of its air.
    fn carry_heat_layered(&mut self, dt: f64, amb: &Ambient) {
        // explicit: in pieces short enough that no cell takes in more than half of itself a piece (the air coming in through its faces and the
        // mixing across them), so the hot plume's fast air cannot overshoot
        let [nx, ny, nz] = self.n;
        let mut worst = 0.0f64;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let c = self.idx(i, j, k);
                    if self.open[c] == 0 {
                        continue;
                    }
                    let mut f = 0.0;
                    for (_, side, q, open, vel) in self.faces(i, j, k) {
                        if !open {
                            continue;
                        }
                        f += (-(side as f64) * vel).max(0.0) / self.h;
                        if let Some(q) = q {
                            f += 0.5 * f64::from(self.kt[c] + self.kt[q]) / (self.h * self.h);
                        }
                    }
                    worst = worst.max(f);
                }
            }
        }
        let n = ((worst * dt / 0.5).ceil() as usize).max(1);
        self.heat_pieces += n as u64;
        for _ in 0..n {
            self.carry_heat_layered_piece(dt / n as f64, amb);
        }
    }

    fn carry_heat_layered_piece(&mut self, dt: f64, amb: &Ambient) {
        let [nx, ny, nz] = self.n;
        let t0 = self.t.clone();
        let prof = self.amb_t.clone().expect("a layered air");
        let mix = dt / (self.h * self.h);
        // the dry adiabatic lapse of the world's air, K/m: g / cp (`CP_AIR`, J/kg/K)
        let gamma = amb.g / CP_AIR;
        let mut tn = t0.clone();
        {
            let ts = Shared::new(&mut tn);
            let this = &*self;
            let prof = &prof;
            par::run(nz, &|k| {
                let ta = f64::from(prof[k]);
                for j in 0..ny {
                    for i in 0..nx {
                        let c = this.idx(i, j, k);
                        if this.open[c] == 0 {
                            continue;
                        }
                        let tc = f64::from(t0[c]);
                        let mut d = 0.0;
                        for (axis, side, q, open, vel) in this.faces(i, j, k) {
                            if !open {
                                continue;
                            }
                            // the cell or the air beyond the box (its own layer's air, or the layer over it through the top)
                            let _ = axis;
                            let (tq, tq_amb) = match q {
                                Some(q) => (f64::from(t0[q]), f64::from(prof[q / (nx * ny)])),
                                None => (ta, ta),
                            };
                            let inflow = -(side as f64) * vel;
                            if inflow > 0.0 {
                                // what comes in keeps its own temperature: carried from its level to this one, it is the departure that comes
                                d += inflow * dt / this.h * ((tq - tq_amb) - (tc - ta));
                            }
                            if let Some(q) = q {
                                d += mix * 0.5 * f64::from(this.kt[c] + this.kt[q]) * ((tq - tq_amb) - (tc - ta));
                            }
                        }
                        // the dry adiabatic: rising air cools, sinking air warms, against the layer's own lapse (`(tq_amb - ta)` above
                        // carried the layer's air in at its own temperature)
                        let w = 0.5 * f64::from(this.w[this.iw(i, j, k)] + this.w[this.iw(i, j, k + 1)]);
                        let lapse = if k + 1 < nz { (f64::from(prof[k + 1]) - ta) / this.h } else if k > 0 { (ta - f64::from(prof[k - 1])) / this.h } else { 0.0 };
                        d -= w * dt * (gamma + lapse);
                        unsafe { *ts.at(c) = (tc + d) as f32 };
                    }
                }
            });
        }
        self.t = tn;
    }

    fn open_above(&self, mut c: usize) -> usize {
        let layer = self.n[0] * self.n[1];
        while self.open[c] == 0 && c + layer < self.open.len() {
            c += layer;
        }
        c
    }

    /// Bring each cell with water in its air to saturation at IAPWS-IF97's pressure, the latent heat to its air.
    fn saturation(&mut self, amb: &Ambient) {
        let vol = self.h * self.h * self.h;
        let n = self.vap.len();
        let layered = self.amb_vap.is_some();
        let bgs: Vec<f64> = if layered { (0..n).map(|c| self.bg_kg(c)).collect() } else { Vec::new() };
        let caps: Vec<f64> = (0..n).map(|c| if self.vap[c] != 0 || self.mist[c] != 0 || (layered && self.open[c] != 0) { self.heat_cap(c, amb) } else { 0.0 }).collect();
        let vap = Shared::new(&mut self.vap);
        let mist = Shared::new(&mut self.mist);
        let tt = Shared::new(&mut self.t);
        let chunk = 4096;
        let frost = self.frost_guard;
        par::run(n.div_ceil(chunk), &|q| {
            for c in q * chunk..((q + 1) * chunk).min(n) {
                let cap = caps[c];
                if cap == 0.0 {
                    continue;
                }
                let (mv, mm, t) = unsafe { (*vap.at(c) as f64 * 1.0e-6, *mist.at(c) as f64 * 1.0e-6, f64::from(*tt.at(c))) };
                // LIVE CYCLE: the layer's own vapour with the excess the box carries
                let mv = if layered { mv + bgs[c] } else { mv };
                // excess of vapour pressure over saturation after condensing d kg (its heat to the air)
                let f = |d: f64| {
                    let tn = t + props::latent(t) * d / cap;
                    // LIVE CYCLE v3 (`Gas::frost_guard`): the air cannot be cooled past its frost by evaporating mist. Without it, where
                    // evaporating all of a cell's mist would cool it to 0 K or under, the vapour's pressure term goes negative, f(-mm)
                    // reads under saturation and all the mist evaporates, leaving the cell under 0 K (the spray's first run panicked
                    // on it; v2's `ground_steam_and_pumped_water_keep_their_own_lines...` passes through it: 22 776 g escaped
                    // the box with it, 53 877 g with the guard). A temperature under 150 K reads as saturated past bearing; over it
                    // every f is as before
                    if frost && tn < 150.0 {
                        return f64::INFINITY;
                    }
                    (mv - d) / M_WATER * R_GAS * tn / vol - props::p_sat(tn)
                };
                let d = if f(0.0) > 0.0 {
                    let (mut lo, mut hi) = (0.0, mv);
                    for _ in 0..40 {
                        let m = 0.5 * (lo + hi);
                        if f(m) > 0.0 { lo = m } else { hi = m }
                    }
                    lo
                } else if mm > 0.0 {
                    if f(-mm) <= 0.0 {
                        -mm
                    } else {
                        let (mut lo, mut hi) = (-mm, 0.0);
                        for _ in 0..40 {
                            let m = 0.5 * (lo + hi);
                            if f(m) > 0.0 { lo = m } else { hi = m }
                        }
                        hi
                    }
                } else {
                    0.0
                };
                let dmg = (d * 1.0e6).trunc() as i64;
                if dmg != 0 {
                    unsafe {
                        *vap.at(c) -= dmg;
                        *mist.at(c) += dmg;
                        *tt.at(c) = (t + props::latent(t) * dmg as f64 * 1.0e-6 / cap) as f32;
                    }
                }
            }
        });
    }

    /// A face's velocity component interpolated at a point (grid units: cell centres at +0.5).
    fn sample(field: &[f32], dims: [usize; 3], off: [f64; 3], p: [f64; 3]) -> f64 {
        let mut g = [0.0f64; 3];
        let mut i0 = [0usize; 3];
        for a in 0..3 {
            let x = (p[a] - off[a]).clamp(0.0, (dims[a] - 1) as f64);
            let f = x.floor().min((dims[a].max(2) - 2) as f64);
            i0[a] = f as usize;
            g[a] = x - f;
        }
        let at = |i: usize, j: usize, k: usize| f64::from(field[(k.min(dims[2] - 1) * dims[1] + j.min(dims[1] - 1)) * dims[0] + i.min(dims[0] - 1)]);
        let mut s = 0.0;
        for dz in 0..2 {
            for dy in 0..2 {
                for dx in 0..2 {
                    let wgt = (if dx == 1 { g[0] } else { 1.0 - g[0] }) * (if dy == 1 { g[1] } else { 1.0 - g[1] }) * (if dz == 1 { g[2] } else { 1.0 - g[2] });
                    s += wgt * at(i0[0] + dx, i0[1] + dy, i0[2] + dz);
                }
            }
        }
        s
    }

    fn vel_at(&self, u: &[f32], v: &[f32], w: &[f32], p: [f64; 3]) -> [f64; 3] {
        let [nx, ny, nz] = self.n;
        [
            Self::sample(u, [nx + 1, ny, nz], [0.0, 0.5, 0.5], p),
            Self::sample(v, [nx, ny + 1, nz], [0.5, 0.0, 0.5], p),
            Self::sample(w, [nx, ny, nz + 1], [0.5, 0.5, 0.0], p),
        ]
    }

    fn advect_velocity(&mut self, dt: f64) {
        let [nx, ny, nz] = self.n;
        let (u0, v0, w0) = (self.u.clone(), self.v.clone(), self.w.clone());
        let s = dt / self.h;
        let calm = (1.0 / (1.0 + self.calm * dt)) as f32;
        let this = &*self;
        let face = |p: [f64; 3], field: &[f32], dims: [usize; 3], off: [f64; 3]| {
            let vel = this.vel_at(&u0, &v0, &w0, p);
            let q = [p[0] - vel[0] * s, p[1] - vel[1] * s, p[2] - vel[2] * s];
            (Self::sample(field, dims, off, q) as f32) * calm
        };
        let mut un = vec![0.0f32; u0.len()];
        let mut vn = vec![0.0f32; v0.len()];
        let mut wn = vec![0.0f32; w0.len()];
        {
            let us = Shared::new(&mut un);
            let vs = Shared::new(&mut vn);
            let ws = Shared::new(&mut wn);
            par::run(nz, &|k| {
                for j in 0..ny {
                    for i in 0..=nx {
                        let ok = (i == 0 || this.open[this.idx(i - 1, j, k)] != 0) && (i == nx || this.open[this.idx(i, j, k)] != 0);
                        if ok {
                            unsafe { *us.at(this.iu(i, j, k)) = face([i as f64, j as f64 + 0.5, k as f64 + 0.5], &u0, [nx + 1, ny, nz], [0.0, 0.5, 0.5]) };
                        }
                    }
                }
                for j in 0..=ny {
                    for i in 0..nx {
                        let ok = (j == 0 || this.open[this.idx(i, j - 1, k)] != 0) && (j == ny || this.open[this.idx(i, j, k)] != 0);
                        if ok {
                            unsafe { *vs.at(this.iv(i, j, k)) = face([i as f64 + 0.5, j as f64, k as f64 + 0.5], &v0, [nx, ny + 1, nz], [0.5, 0.0, 0.5]) };
                        }
                    }
                }
                for j in 0..ny {
                    for i in 0..nx {
                        // the w face under cell k (the top face of the box is k = nz, done with the last layer)
                        for kk in [k, k + 1] {
                            if kk == k + 1 && k + 1 != nz {
                                continue;
                            }
                            let ok = kk > 0 && (this.open[this.idx(i, j, kk - 1)] != 0) && (kk == nz || this.open[this.idx(i, j, kk)] != 0);
                            if ok {
                                unsafe { *ws.at(this.iw(i, j, kk)) = face([i as f64 + 0.5, j as f64 + 0.5, kk as f64], &w0, [nx, ny, nz + 1], [0.5, 0.5, 0.0]) };
                            }
                        }
                    }
                }
            });
        }
        self.u = un;
        self.v = vn;
        self.w = wn;
    }

    /// Each cell's turbulent mixing: K_TURB and the plume's entrainment at its rising speed.
    fn mixing(&mut self) {
        let [nx, ny, nz] = self.n;
        if self.kt.len() != nx * ny * nz {
            self.kt = vec![self.k_turb as f32; nx * ny * nz];
        }
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let c = self.idx(i, j, k);
                    let w = 0.5 * (self.w[self.iw(i, j, k)] + self.w[self.iw(i, j, k + 1)]);
                    self.kt[c] = (self.k_turb + self.entrain * self.h * f64::from(w.abs())) as f32;
                }
            }
        }
    }

    /// The momentum mixed as the masses are (explicit; a face's mixing the mean of the cells beside it, closed faces
    /// held at rest).
    fn diffuse_velocity(&mut self, dt: f64) {
        let [nx, ny, nz] = self.n;
        let s = (dt / (self.h * self.h)) as f32;
        let this = &*self;
        let kc = |i: usize, j: usize, k: usize| this.kt[this.idx(i.min(nx - 1), j.min(ny - 1), k.min(nz - 1))];
        let open = |i: i64, j: i64, k: i64| i < 0 || j < 0 || i >= nx as i64 || j >= ny as i64 || k >= nz as i64 || (k >= 0 && this.open[this.idx(i as usize, j as usize, k as usize)] != 0);
        let step = |f: &[f32], d: [usize; 3], at: &(dyn Fn(usize, usize, usize) -> usize + Sync), kf: &(dyn Fn(usize, usize, usize) -> f32 + Sync), ok: &(dyn Fn(usize, usize, usize) -> bool + Sync)| -> Vec<f32> {
            let mut out = f.to_vec();
            {
                let os = Shared::new(&mut out);
                par::run(d[2], &|k| {
                    for j in 0..d[1] {
                        for i in 0..d[0] {
                            let q = at(i, j, k);
                            let c = f[q];
                            if !ok(i, j, k) {
                                unsafe { *os.at(q) = 0.0 };
                                continue;
                            }
                            let mut lap = 0.0f32;
                            if i > 0 { lap += f[at(i - 1, j, k)] - c; }
                            if i + 1 < d[0] { lap += f[at(i + 1, j, k)] - c; }
                            if j > 0 { lap += f[at(i, j - 1, k)] - c; }
                            if j + 1 < d[1] { lap += f[at(i, j + 1, k)] - c; }
                            if k > 0 { lap += f[at(i, j, k - 1)] - c; }
                            if k + 1 < d[2] { lap += f[at(i, j, k + 1)] - c; }
                            unsafe { *os.at(q) = c + s * kf(i, j, k) * lap };
                        }
                    }
                });
            }
            out
        };
        let un = step(&self.u, [nx + 1, ny, nz], &|i, j, k| this.iu(i, j, k), &|i, j, k| 0.5 * (kc(i.saturating_sub(1), j, k) + kc(i, j, k)), &|i, j, k| open(i as i64 - 1, j as i64, k as i64) && open(i as i64, j as i64, k as i64));
        let vn = step(&self.v, [nx, ny + 1, nz], &|i, j, k| this.iv(i, j, k), &|i, j, k| 0.5 * (kc(i, j.saturating_sub(1), k) + kc(i, j, k)), &|i, j, k| open(i as i64, j as i64 - 1, k as i64) && open(i as i64, j as i64, k as i64));
        let wn = step(&self.w, [nx, ny, nz + 1], &|i, j, k| this.iw(i, j, k), &|i, j, k| 0.5 * (kc(i, j, k.saturating_sub(1)) + kc(i, j, k)), &|i, j, k| k > 0 && open(i as i64, j as i64, k as i64 - 1) && open(i as i64, j as i64, k as i64));
        self.u = un;
        self.v = vn;
        self.w = wn;
    }

    /// The box's sides held at the wind; its floor closed.
    fn bounds(&mut self) {
        let [nx, ny, nz] = self.n;
        for k in 0..nz {
            for j in 0..ny {
                for i in [0, nx] {
                    let c = self.idx(i.min(nx - 1), j, k);
                    let iu = self.iu(i, j, k);
                    self.u[iu] = if self.open[c] != 0 { self.wind[0] as f32 } else { 0.0 };
                }
            }
            for i in 0..nx {
                for j in [0, ny] {
                    let c = self.idx(i, j.min(ny - 1), k);
                    let iv = self.iv(i, j, k);
                    self.v[iv] = if self.open[c] != 0 { self.wind[1] as f32 } else { 0.0 };
                }
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                let iw = self.iw(i, j, 0);
                self.w[iw] = 0.0;
            }
        }
    }

    /// Make the flow divergence-free: phi with sum over open faces (phi_nb - phi) / h^2 = div, the top open (phi = 0
    /// over it), then each face's velocity less the gradient of phi.
    fn project(&mut self) {
        let [nx, ny, nz] = self.n;
        let h = self.h as f32;
        let div: Vec<f32> = (0..nx * ny * nz)
            .map(|c| {
                if self.open[c] == 0 {
                    return 0.0;
                }
                let (i, j, k) = (c % nx, (c / nx) % ny, c / (nx * ny));
                (self.u[self.iu(i + 1, j, k)] - self.u[self.iu(i, j, k)] + self.v[self.iv(i, j + 1, k)] - self.v[self.iv(i, j, k)] + self.w[self.iw(i, j, k + 1)] - self.w[self.iw(i, j, k)]) / h
            })
            .collect();
        for _ in 0..self.iters {
            for colour in 0..2 {
                let phi = Shared::new(&mut self.phi);
                let this_open = &self.open;
                let n = self.n;
                let open_sides = self.open_sides;
                par::run(nz, &|k| {
                    for j in 0..ny {
                        let start = (colour + j + k) % 2;
                        for i in (start..nx).step_by(2) {
                            let c = (k * n[1] + j) * n[0] + i;
                            if this_open[c] == 0 {
                                continue;
                            }
                            let mut sum = 0.0f32;
                            let mut cnt = 0.0f32;
                            // LIVE CYCLE v2: the open sides' air beyond, at phi = 0
                            let mut sides = 0.0f32;
                            let mut nb = |q: usize| {
                                if this_open[q] != 0 {
                                    sum += unsafe { *phi.at(q) };
                                    cnt += 1.0;
                                }
                            };
                            if i > 0 {
                                nb(c - 1);
                            } else if open_sides {
                                sides += 1.0;
                            }
                            if i + 1 < nx {
                                nb(c + 1);
                            } else if open_sides {
                                sides += 1.0;
                            }
                            if j > 0 {
                                nb(c - nx);
                            } else if open_sides {
                                sides += 1.0;
                            }
                            if j + 1 < ny {
                                nb(c + nx);
                            } else if open_sides {
                                sides += 1.0;
                            }
                            if k > 0 {
                                nb(c - nx * ny);
                            }
                            if k + 1 < nz {
                                nb(c + nx * ny);
                            } else {
                                // the sky over the box: phi = 0
                                cnt += 1.0;
                            }
                            cnt += sides;
                            if cnt > 0.0 {
                                let target = (sum - div[c] * h * h) / cnt;
                                unsafe {
                                    let p = phi.at(c);
                                    *p += OMEGA * (target - *p);
                                }
                            }
                        }
                    }
                });
            }
        }
        // subtract the gradient on faces between open cells (and through the open top)
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let c = self.idx(i, j, k);
                    if self.open[c] == 0 {
                        continue;
                    }
                    if i + 1 < nx && self.open[c + 1] != 0 {
                        let iu = self.iu(i + 1, j, k);
                        self.u[iu] -= (self.phi[c + 1] - self.phi[c]) / h;
                    }
                    if self.open_sides {
                        // through the open sides: the air beyond at phi = 0
                        if i == 0 {
                            let iu = self.iu(0, j, k);
                            self.u[iu] -= (self.phi[c] - 0.0) / h;
                        }
                        if i + 1 == nx {
                            let iu = self.iu(nx, j, k);
                            self.u[iu] -= (0.0 - self.phi[c]) / h;
                        }
                        if j == 0 {
                            let iv = self.iv(i, 0, k);
                            self.v[iv] -= (self.phi[c] - 0.0) / h;
                        }
                        if j + 1 == ny {
                            let iv = self.iv(i, ny, k);
                            self.v[iv] -= (0.0 - self.phi[c]) / h;
                        }
                    }
                    if j + 1 < ny && self.open[c + nx] != 0 {
                        let iv = self.iv(i, j + 1, k);
                        self.v[iv] -= (self.phi[c + nx] - self.phi[c]) / h;
                    }
                    if k + 1 < nz {
                        if self.open[c + nx * ny] != 0 {
                            let iw = self.iw(i, j, k + 1);
                            self.w[iw] -= (self.phi[c + nx * ny] - self.phi[c]) / h;
                        }
                    } else {
                        let iw = self.iw(i, j, nz);
                        self.w[iw] -= (0.0 - self.phi[c]) / h;
                    }
                }
            }
        }
    }

    /// A face's flow of a mass field (mg in the step, from `a` toward the face's + side): carried by the velocity from
    /// the upwind cell and mixed by the turbulence. `vs` is an extra downward speed (the mist's settling) on z faces.
    fn face_flux(&self, m: &[i64], dt: f64, axis: usize, a: Option<usize>, b: Option<usize>, vel: f64, vs: f64) -> f64 {
        let (ma, mb) = (a.map(|c| m[c] as f64).unwrap_or(0.0), b.map(|c| m[c] as f64).unwrap_or(0.0));
        let u = if axis == 2 { vel - vs } else { vel };
        let s = u * dt / self.h;
        let adv = if s > 0.0 { s * ma } else { s * mb };
        // mixing only between open cells of the box
        let mix = match (a, b) {
            (Some(a), Some(b)) => 0.5 * f64::from(self.kt[a] + self.kt[b]) * dt / (self.h * self.h) * (ma - mb),
            _ => 0.0,
        };
        adv + mix
    }

    /// The faces of a cell: (axis, side, the cell across or None at the box's edge or a closed cell, the face's velocity).
    fn faces(&self, i: usize, j: usize, k: usize) -> [(usize, i64, Option<usize>, bool, f64); 6] {
        let [nx, ny, nz] = self.n;
        let c = self.idx(i, j, k);
        let nb = |di: i64, dj: i64, dk: i64| -> (Option<usize>, bool) {
            let (x, y, z) = (i as i64 + di, j as i64 + dj, k as i64 + dk);
            if x < 0 || y < 0 || z < 0 || x >= nx as i64 || y >= ny as i64 || z >= nz as i64 {
                // the box's edge: open at the sides and the top, closed at the floor
                return (None, z >= 0);
            }
            let q = self.idx(x as usize, y as usize, z as usize);
            if self.open[q] != 0 { (Some(q), true) } else { (None, false) }
        };
        let _ = c;
        let f = |(q, open): (Option<usize>, bool), axis, side, vel| (axis, side, q, open, vel);
        [
            f(nb(1, 0, 0), 0, 1, f64::from(self.u[self.iu(i + 1, j, k)])),
            f(nb(-1, 0, 0), 0, -1, f64::from(self.u[self.iu(i, j, k)])),
            f(nb(0, 1, 0), 1, 1, f64::from(self.v[self.iv(i, j + 1, k)])),
            f(nb(0, -1, 0), 1, -1, f64::from(self.v[self.iv(i, j, k)])),
            f(nb(0, 0, 1), 2, 1, f64::from(self.w[self.iw(i, j, k + 1)])),
            f(nb(0, 0, -1), 2, -1, f64::from(self.w[self.iw(i, j, k)])),
        ]
    }

    /// Carry the vapour and the mist (exact, in whole milligrams); mist settling onto a closed cell below is given back.
    fn carry_masses(&mut self, dt: f64, v_s: f64, back: &mut Back) {
        let [nx, ny, nz] = self.n;
        let total = nx * ny * nz;
        for which in 0..2 {
            let vs = if which == 1 { v_s } else { 0.0 };
            let m: Vec<i64> = if which == 0 { self.vap.clone() } else { self.mist.clone() };
            if m.iter().all(|&x| x == 0) {
                continue;
            }
            let this = &*self;
            // the flow through a face out of cell c (mg, positive out)
            let out_of = |c: usize, i: usize, j: usize, k: usize, f: &(usize, i64, Option<usize>, bool, f64)| -> f64 {
                let (axis, side, q, open, vel) = *f;
                if !open {
                    // closed: only the mist settles out through a floor (onto rock or water)
                    if axis == 2 && side < 0 && vs > 0.0 {
                        return vs * dt / this.h * m[c] as f64;
                    }
                    return 0.0;
                }
                let _ = (i, j, k);
                let fl = if side > 0 { this.face_flux(&m, dt, axis, Some(c), q, vel, vs) } else { -this.face_flux(&m, dt, axis, q, Some(c), vel, vs) };
                fl
            };
            let scale: Vec<f64> = {
                let mut sc = vec![1.0f64; total];
                let s = Shared::new(&mut sc);
                par::run(nz, &|k| {
                    for j in 0..ny {
                        for i in 0..nx {
                            let c = this.idx(i, j, k);
                            if this.open[c] == 0 || m[c] <= 0 {
                                continue;
                            }
                            let out: f64 = this.faces(i, j, k).iter().map(|f| out_of(c, i, j, k, f).max(0.0)).sum();
                            if out > m[c] as f64 {
                                unsafe { *s.at(c) = m[c] as f64 / out };
                            }
                        }
                    }
                });
                sc
            };
            let mut next = vec![0i64; total];
            let mut lost = vec![0i64; nz];
            let mut lost_col: Vec<Vec<(usize, i64)>> = vec![Vec::new(); nz];
            let mut dep: Vec<Vec<(usize, i64)>> = vec![Vec::new(); nz];
            {
                let nn = Shared::new(&mut next);
                let ll = Shared::new(&mut lost);
                let lc = Shared::new(&mut lost_col);
                let dd = Shared::new(&mut dep);
                par::run(nz, &|k| {
                    for j in 0..ny {
                        for i in 0..nx {
                            let c = this.idx(i, j, k);
                            if this.open[c] == 0 {
                                continue;
                            }
                            let mut v = m[c];
                            for f in this.faces(i, j, k).iter() {
                                let fl = out_of(c, i, j, k, f);
                                if fl > 0.0 {
                                    let g = (fl * scale[c]).floor() as i64;
                                    v -= g;
                                    if !f.3 {
                                        unsafe { dd.at(k).push((c, g)) };
                                    } else if f.2.is_none() {
                                        unsafe { *ll.at(k) += g };
                                        if g != 0 {
                                            unsafe { lc.at(k).push((j * nx + i, g)) };
                                        }
                                    }
                                } else if fl < 0.0 {
                                    if let Some(q) = f.2 {
                                        v += (-fl * scale[q]).floor() as i64;
                                    }
                                }
                            }
                            unsafe { *nn.at(c) = v };
                        }
                    }
                });
            }
            self.escaped_mg += lost.iter().sum::<i64>();
            if self.escaped_col_mg.len() != nx * ny {
                self.escaped_col_mg.resize(nx * ny, 0);
            }
            for lk in lost_col {
                for (c, g) in lk {
                    self.escaped_col_mg[c] += g;
                }
            }
            for d in dep {
                back.deposits.extend(d);
            }
            if which == 0 {
                self.vap = next;
            } else {
                self.mist = next;
            }
        }
    }

    /// Carry the air's temperature (advective form, so an even field stays even) and mix it; air coming in at the box's
    /// sides and top is the ambient.
    fn carry_heat(&mut self, dt: f64) {
        let [nx, ny, nz] = self.n;
        let t0 = self.t.clone();
        let amb = self.t_amb as f64;
        let mix = dt / (self.h * self.h);
        let mut tn = t0.clone();
        {
            let ts = Shared::new(&mut tn);
            let this = &*self;
            par::run(nz, &|k| {
                for j in 0..ny {
                    for i in 0..nx {
                        let c = this.idx(i, j, k);
                        if this.open[c] == 0 {
                            continue;
                        }
                        let tc = f64::from(t0[c]);
                        let mut d = 0.0;
                        for (_, side, q, open, vel) in this.faces(i, j, k) {
                            if !open {
                                continue;
                            }
                            let tq = q.map(|q| f64::from(t0[q])).unwrap_or(amb);
                            let inflow = -(side as f64) * vel;
                            if inflow > 0.0 {
                                d += inflow * dt / this.h * (tq - tc);
                            }
                            if let Some(q) = q {
                                d += mix * 0.5 * f64::from(this.kt[c] + this.kt[q]) * (tq - tc);
                            }
                        }
                        unsafe { *ts.at(c) = (tc + d) as f32 };
                    }
                }
            });
        }
        self.t = tn;
    }
}

// ───────────────────────── LIVE CYCLE v4: the moist plume ─────────────────────────

/// A moist plume's mixture at a point: dry air, vapour and liquid shares of its mass, its temperature (K).
#[derive(Clone, Copy, Debug)]
struct Mix {
    xa: f64,
    xv: f64,
    xl: f64,
    t: f64,
}

/// Enthalpy of a kilogram of the mixture at `t` (J/kg over liquid water and dry air at 0 C): the air's sensible heat, the water's as liquid, and the
/// vapour's latent heat (`props::latent`, NIST's table: vapour's enthalpy is the liquid's plus it, so its heat capacity is the liquid's plus
/// the latent heat's slope, 1.8 kJ/kg/K, as steam's).
fn mix_h(xa: f64, xv: f64, xl: f64, t: f64) -> f64 {
    let dt = t - 273.15;
    xa * CP_AIR * dt + (xv + xl) * props::CP_WATER * dt + xv * props::latent(t)
}

/// The vapour share that saturates a mixture of `xa` dry air at `t` and pressure `p` (Pa); infinite past the boil.
fn x_sat(xa: f64, t: f64, p: f64, air_molar: f64) -> f64 {
    let e = props::p_sat(t);
    if e >= p { f64::INFINITY } else { xa * (M_WATER / air_molar) * e / (p - e) }
}

/// The mixture with `xa` dry air and `xw` water whose enthalpy is `h`: the water as vapour up to saturation (Folch et al.: "if the air-water
/// mixture becomes saturated in water vapour, condensation or deposition occurs and the plume remains just saturated"), the rest liquid.
fn mix_of(xa: f64, xw: f64, h: f64, p: f64, air_molar: f64, guess: f64) -> Mix {
    let at = |t: f64| {
        let xv = xw.min(x_sat(xa, t, p, air_molar));
        (xv, mix_h(xa, xv, xw - xv, t))
    };
    let (mut lo, mut hi) = (guess - 20.0, guess + 20.0);
    while at(lo).1 > h && lo > 100.0 {
        lo -= 40.0;
    }
    while at(hi).1 < h && hi < 2000.0 {
        hi += 40.0;
    }
    for _ in 0..40 {
        let m = 0.5 * (lo + hi);
        if at(m).1 > h { hi = m } else { lo = m }
    }
    let t = 0.5 * (lo + hi);
    let (xv, _) = at(t);
    Mix { xa, xv, xl: xw - xv, t }
}

impl Gas {
    /// LIVE CYCLE v4 (`Gas::mtt`): the step's steam (gas cell, mg, its temperature) as plumes. The columns the steam leaves from are joined where
    /// they touch (side or corner) into one source each (judgment: an entry's steam rises as one plume where its sources are side by side); a
    /// source's radius is its columns' area's; it leaves at the sea's level (`Mtt::sea_z`) or the bottom of its first open cell, the higher.
    /// Each plume is integrated (`integrate`) through the box's own layered air (`amb_t`, `amb_vap`: the weather's, not the box's cells, so the
    /// plume does not rise through its own past steps twice) in the box's wind (`wind`), and its water (vapour and the liquid it condensed,
    /// whole mg, all of the steam's) goes to the open cells within its radius of where its axis stopped rising, with the steam's heat
    /// (its sensible heat into the cell, as given before, and the latent heat of the part condensed: what the cells' own saturation would
    /// release had the steam condensed in them).
    fn mtt_rise(&mut self, dt: f64, vap: Vec<(usize, i64, f64)>, amb: &Ambient) {
        self.mtt_last.clear();
        if vap.is_empty() || dt <= 0.0 {
            return;
        }
        let cfg = self.mtt.expect("on");
        let [nx, ny, nz] = self.n;
        let layer = nx * ny;
        // per column: mg, its heat (mg K), the lowest open cell
        let mut cols: std::collections::BTreeMap<usize, (i64, f64, usize)> = std::collections::BTreeMap::new();
        for &(c, mg, t_in) in &vap {
            let c = self.open_above(c);
            let e = cols.entry(c % layer).or_insert((0, 0.0, nz));
            e.0 += mg;
            e.1 += mg as f64 * t_in;
            e.2 = e.2.min(c / layer);
        }
        // join touching columns (in column order: the same on any run)
        let keys: Vec<usize> = cols.keys().copied().collect();
        let mut group: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
        let mut n_groups = 0;
        for &k in &keys {
            if group.contains_key(&k) {
                continue;
            }
            let g = n_groups;
            n_groups += 1;
            let mut stack = vec![k];
            group.insert(k, g);
            while let Some(c) = stack.pop() {
                let (i, j) = ((c % nx) as i64, (c / nx) as i64);
                for dj in -1..=1i64 {
                    for di in -1..=1i64 {
                        let (a, b) = (i + di, j + dj);
                        if a < 0 || b < 0 || a >= nx as i64 || b >= ny as i64 {
                            continue;
                        }
                        let q = b as usize * nx + a as usize;
                        if cols.contains_key(&q) && !group.contains_key(&q) {
                            group.insert(q, g);
                            stack.push(q);
                        }
                    }
                }
            }
        }
        for g in 0..n_groups {
            let members: Vec<usize> = keys.iter().copied().filter(|k| group[k] == g).collect();
            let (mut mg, mut ht, mut kmin, mut sx, mut sy) = (0i64, 0.0f64, nz, 0.0f64, 0.0f64);
            for &c in &members {
                let (m, h, k) = cols[&c];
                mg += m;
                ht += h;
                kmin = kmin.min(k);
                sx += m as f64 * ((c % nx) as f64 + 0.5) * self.h;
                sy += m as f64 * ((c / nx) as f64 + 0.5) * self.h;
            }
            if mg <= 0 {
                // (a column's books may hand in nought or less: given as before)
                let mine: Vec<(usize, i64, f64)> = vap.iter().copied().filter(|v| members.contains(&(self.open_above(v.0) % layer))).collect();
                for (c, m, t_in) in mine {
                    self.give_vapour(c, m, t_in, amb);
                }
                continue;
            }
            let t_s = ht / mg as f64;
            let src = [sx / mg as f64, sy / mg as f64, cfg.sea_z.max(kmin as f64 * self.h)];
            let b0 = (members.len() as f64 * self.h * self.h / std::f64::consts::PI).sqrt();
            let mut rise = self.integrate(&cfg, src, mg as f64 * 1.0e-6 / dt, t_s, b0, amb);
            // where it stopped: the open cells within its radius of the axis's end (the box's edge cell if it left the box)
            let (ux, uy) = self.wind_dir();
            let (ex0, ey0) = (src[0] + ux * rise.end_d, src[1] + uy * rise.end_d);
            let ex = ex0.clamp(0.5 * self.h, (nx as f64 - 0.5) * self.h);
            let ey = ey0.clamp(0.5 * self.h, (ny as f64 - 0.5) * self.h);
            // (it left the box: through its top, or downwind past its side, where the box's edge cells take its water)
            rise.left |= ex != ex0 || ey != ey0;
            let ez = (cfg.sea_z + rise.end_z).clamp(0.5 * self.h, (nz as f64 - 0.5) * self.h);
            let rb = rise.end_b.max(0.5 * self.h);
            let mut cells = Vec::new();
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let c = self.idx(i, j, k);
                        if self.open[c] == 0 {
                            continue;
                        }
                        let p = [(i as f64 + 0.5) * self.h, (j as f64 + 0.5) * self.h, (k as f64 + 0.5) * self.h];
                        if (p[0] - ex).powi(2) + (p[1] - ey).powi(2) + (p[2] - ez).powi(2) <= rb * rb {
                            cells.push(c);
                        }
                    }
                }
            }
            if cells.is_empty() {
                let (i, j, k) = (((ex / self.h) as usize).min(nx - 1), ((ey / self.h) as usize).min(ny - 1), ((ez / self.h) as usize).min(nz - 1));
                cells.push(self.open_above(self.idx(i, j, k)));
            }
            let liq = ((mg as f64 * rise.condensed).floor() as i64).clamp(0, mg);
            let lat = props::latent(rise.path.last().map_or(t_s, |p| p[5]));
            let n = cells.len() as i64;
            for (q, &c) in cells.iter().enumerate() {
                let share = |tot: i64| tot / n + i64::from((q as i64) < tot % n);
                let (m_all, m_liq) = (share(mg), share(liq));
                self.give_vapour(c, m_all, t_s, amb);
                if m_liq > 0 {
                    let cap = self.heat_cap(c, amb);
                    self.vap[c] -= m_liq;
                    self.mist[c] += m_liq;
                    self.t[c] = (f64::from(self.t[c]) + m_liq as f64 * 1.0e-6 * lat / cap) as f32;
                }
            }
            rise.condensed = liq as f64 / mg as f64;
            self.mtt_last.push(rise);
        }
    }

    /// The vapour a cell is given at its temperature (`step`'s way).
    fn give_vapour(&mut self, c: usize, mg: i64, t_in: f64, amb: &Ambient) {
        let c = self.open_above(c);
        let cap = self.heat_cap(c, amb);
        let add = mg as f64 * 1.0e-6 * CP_VAPOUR;
        self.t[c] = ((cap * f64::from(self.t[c]) + add * t_in) / (cap + add)) as f32;
        self.vap[c] += mg;
    }

    /// The wind's direction over the box (unit, gas cells' x and y), east when calm.
    fn wind_dir(&self) -> (f64, f64) {
        let u = (self.wind[0] * self.wind[0] + self.wind[1] * self.wind[1]).sqrt();
        if u < 1.0e-9 { (1.0, 0.0) } else { (self.wind[0] / u, self.wind[1] / u) }
    }

    /// The box's own air at `z` m over the gas cells' floor: temperature (K, between its layers' middles), its vapour's share of its mass, and its
    /// pressure (Pa: the floor's, less the air's weight up to `z` at that temperature).
    fn air_at(&self, z: f64, amb: &Ambient) -> (f64, f64, f64) {
        let nz = self.n[2];
        let f = (z / self.h - 0.5).clamp(0.0, (nz - 1) as f64);
        let k = (f.floor() as usize).min(nz.saturating_sub(2));
        let u = f - k as f64;
        let lerp = |a: f64, b: f64| a + (b - a) * u;
        let t = match &self.amb_t {
            Some(p) if nz > 1 => lerp(f64::from(p[k]), f64::from(p[k + 1])),
            Some(p) => f64::from(p[0]),
            None => f64::from(self.t_amb),
        };
        let p = amb.p_pa * (-amb.g * amb.air_molar * z / (R_GAS * t)).exp();
        let rho_v = match &self.amb_vap {
            Some(v) if nz > 1 => lerp(v[k], v[k + 1]),
            Some(v) => v[0],
            None => 0.0,
        };
        let rho_air = p * amb.air_molar / (R_GAS * t);
        (t, (rho_v / (rho_air + rho_v)).max(0.0), p)
    }

    /// Integrate a bent-over moist plume (top-hat, steady; Folch et al.'s FPLUME equations without particles, cycle4-moist-plume.md A) from a
    /// source of pure steam: `q0` kg/s at `t_s` K, radius `b0` m, at `src` (gas cells' x, y and height over their floor). Along its axis s:
    /// dQ/ds = 2 pi rho_a b u_e, u_e = alpha_s |U_hat - U cos theta| + alpha_v |U sin theta| (their eq. 17); dPx/ds = U dQ/ds; dPz/ds = pi g
    /// (rho_a - rho) b^2; the dry air and the water come in with the air's shares; the enthalpy with the air's, less the plume's work against
    /// gravity (Q g sin theta). The water past saturation is liquid (`mix_of`). It stops where it stops rising (its rise speed nought), at the
    /// box's top, or after 50 km of path.
    pub(crate) fn integrate(&self, cfg: &Mtt, src: [f64; 3], q0: f64, t_s: f64, b0: f64, amb: &Ambient) -> MttRise {
        use std::f64::consts::PI;
        let u_w = (self.wind[0] * self.wind[0] + self.wind[1] * self.wind[1]).sqrt();
        let top = self.n[2] as f64 * self.h;
        let (_, _, p0) = self.air_at(src[2], amb);
        let rho_s = p0 * M_WATER / (R_GAS * t_s);
        let w0 = q0 / (PI * rho_s * b0 * b0);
        // the state: mass flux, its momentum along the wind and up, its dry air and water, its enthalpy; where it is (downwind, height)
        let mut st = [q0, 0.0, q0 * w0, 0.0, q0, q0 * mix_h(0.0, 1.0, 0.0, t_s), 0.0, src[2]];
        let mut mix = Mix { xa: 0.0, xv: 1.0, xl: 0.0, t: t_s };
        let mut rise = MttRise { src: [src[0], src[1], src[2] - cfg.sea_z], steam_kg_s: q0, b0, ..Default::default() };
        let near = (15.0, cfg.sea_z + 10.0);
        let mut near_best = f64::INFINITY;
        let mut z_mark = f64::NEG_INFINITY;
        // the rates at a state, and the plume's radius, speed, mixture there
        let rates = |st: &[f64; 8], guess: f64| -> Option<([f64; 8], f64, f64, f64, Mix)> {
            let (q, px, pz, qa, qw, e, _, z) = (st[0], st[1], st[2], st[3], st[4], st[5], st[6], st[7]);
            if q <= 0.0 {
                return None;
            }
            let (ta, qv_a, p) = self.air_at(z, amb);
            let m = mix_of(qa / q, qw / q, e / q, p, amb.air_molar, guess);
            let vol = R_GAS * m.t / p * (m.xa / amb.air_molar + m.xv / M_WATER) + m.xl / RHO_DROP;
            let rho = 1.0 / vol;
            let rho_a = p / (R_GAS * ta * ((1.0 - qv_a) / amb.air_molar + qv_a / M_WATER));
            let (u, w) = (px / q, pz / q);
            let uh = (u * u + w * w).sqrt().max(1.0e-9);
            let b = (q / (PI * rho * uh)).sqrt();
            let (ct, sn) = (u / uh, w / uh);
            let ue = cfg.alpha_s * (uh - u_w * ct).abs() + cfg.alpha_v * (u_w * sn).abs();
            let dq = 2.0 * PI * rho_a * b * ue;
            let ha = mix_h(1.0 - qv_a, qv_a, 0.0, ta);
            Some(([dq, u_w * dq, PI * amb.g * (rho_a - rho) * b * b, (1.0 - qv_a) * dq, qv_a * dq, ha * dq - q * amb.g * sn, ct, sn], b, w, rho, m))
        };
        let mut s = 0.0;
        let mut z_top = src[2];
        let mut b_top = b0;
        loop {
            let Some((k1, b, w, _, m)) = rates(&st, mix.t) else { break };
            mix = m;
            if st[7] >= z_mark + 1.0 || rise.path.is_empty() {
                z_mark = st[7];
                rise.path.push([s, st[6], st[7] - cfg.sea_z, b, w, m.t, m.xv, m.xl]);
            }
            // the sample point's distance to the axis here
            let dn = ((st[6] - near.0).powi(2) + (st[7] - near.1).powi(2)).sqrt();
            if dn < near_best {
                near_best = dn;
                rise.near_inside = dn <= b;
                rise.near_t = if dn <= b { m.t } else { self.air_at(near.1, amb).0 };
            }
            if st[7] + b > z_top + b_top {
                z_top = st[7];
                b_top = b;
            }
            if w <= 0.0 || st[7] >= top || s > 5.0e4 {
                rise.left = st[7] >= top;
                rise.end_b = b;
                break;
            }
            // midpoint step: a tenth of the radius, at most 2 m
            let ds = (0.1 * b).clamp(0.05, 2.0);
            let mid: [f64; 8] = std::array::from_fn(|i| st[i] + 0.5 * ds * k1[i]);
            let Some((k2, ..)) = rates(&mid, mix.t) else { break };
            for i in 0..8 {
                st[i] += ds * k2[i];
            }
            s += ds;
            rise.end_b = b;
        }
        rise.end_d = st[6];
        rise.end_z = st[7] - cfg.sea_z;
        rise.top_edge = z_top + b_top - cfg.sea_z;
        rise.condensed = if mix.xv + mix.xl > 0.0 { mix.xl / (mix.xv + mix.xl) } else { 0.0 };
        if rise.path.last().is_none_or(|p| p[0] < s) {
            rise.path.push([s, st[6], st[7] - cfg.sea_z, rise.end_b, 0.0, mix.t, mix.xv, mix.xl]);
        }
        rise
    }
}
