//! The climate the weather averages to, worked out in a blink: the year as twelve
//! seasons, and in each the moist air the world's wind brings in over the sea
//! followed across the map in a line (a column of air from the ground to 5 km), losing
//! water where it is lifted, cooled and made to condense and gaining it over open water and wet ground.
//!
//! Each column carries vapour `w` and cloud water `c` (kg/m2). Crossing a cell of width `dx` at speed `u` takes
//! `tau = dx / u`. Over the cell:
//!  * it evaporates `e tau` (the sea and lakes by the bulk law, the land by its wetness times the same);
//!  * the vapour above `RH_MAX` of what the air could hold there (`w_sat`: the saturation vapour of the column from the
//!    ground to the moisture layer's top at the cell's own height and warmth, so a column lifted over a range holds less
//!    and the excess condenses: orographic rain, and the lee's descent dries) becomes cloud water;
//!  * cloud water falls as rain at `1 / TAU_RAIN` (it is carried on in the meantime: the rain falls downwind of where it
//!    was made, the shadow's reach);
//!  * only `eff` of the water a column holds over `RH_MAX` (92 %) of what it could hold condenses in a crossing (the rest is in the
//!    air that does not rise the whole height of the ground under it);
//!  * on top of that, the rain of the large-scale convergence the map is too small to make (`p_bg` mm a year, the zone's seasons);
//!    `p_bg` and `eff` are the two numbers fitted to the median and the 95th percentile of the world's own rain over the map (`fit_quantiles`);
//!  * cloud water in air that has dried under `RH_MAX` evaporates back.
//! The wind is the world's: its quarter and speed (`Air::from`, `Air::wind`), and the directions the passing weather
//! gives it (`sim::Atmos::update_driver`), a handful of samples weighted by how often. Temperature of each cell is the
//! warmth of its ground (the world's year-mean) plus the answer of its sea or land to the year's swing of sunlight at the
//! map's latitude (heat capacity against the damping of the air's radiation and turbulence).
//!
//! Judgments (each where used): `TAU_RAIN`, the moisture layer's 5 km, the wind in it
//! being the 10 m wind and a half as much again, the exchange coefficient.

use super::sim::World;
use super::surface::Kind;
use super::thermo::*;
use libm::{cos, exp, sin};
use std::f64::consts::PI;

pub const TAU_RAIN: f64 = 1800.0;
/// The humidity (share of what the air could hold) at which a column makes cloud (judgment: a little over the marine air's 0.85).
pub const RH_MAX: f64 = 0.92;
pub const LAYER_TOP: f64 = 5000.0;
/// Exchange coefficient for water vapour over open water (judgment: 1.2e-3).
pub const C_E: f64 = 1.2e-3;
/// Damping of a warm or cool anomaly of the skin by the air's radiation and turbulence, W/m2/K (judgment).
pub const LAMBDA: f64 = 15.0;
pub const SEASONS: usize = 12;

pub struct StatsGround<'a> {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    /// Row 0 southernmost.
    pub height: &'a [f64],
    pub kind: &'a [Kind],
    /// Year-mean warmth of the ground, K.
    pub t_year: &'a [f64],
    /// Share of the open-water evaporation the ground gives its air (0 dry rock, 1 swamp), land only.
    pub wet: &'a [f64],
}

pub struct ClimateStats {
    pub nx: usize,
    pub ny: usize,
    /// Rain, mm a year, and snow among it (mm of water), by cell.
    pub rain_year: Vec<f64>,
    pub snow_year: Vec<f64>,
    /// Rain by season, mm, [season * n + cell]; temperature by season, K.
    pub rain_season: Vec<f64>,
    pub temp_season: Vec<f64>,
    pub temp_year: Vec<f64>,
    /// The two fitted numbers: the large-scale convergence's rain (mm a year) and the share of the water over `RH_MAX` that condenses in a crossing.
    pub p_bg: f64,
    pub eff: f64,
}

struct Tables {
    /// Saturation vapour of the column from `h` up to the layer's top, kg/m2, against height (rows) and warmth anomaly (columns).
    hs: usize,
    ts: usize,
    w: Vec<f64>,
}

const H_STEP: f64 = 100.0;
const T_MIN: f64 = -25.0;
const T_STEP: f64 = 1.0;
const T_N: usize = 61;

fn tables(sat: &Sat, world: &World, zf: &[f64]) -> Tables {
    let r = reference(sat, zf, world.g, world.p_surface, world.t_surface, world.lapse, world.t_strat);
    let hs = (LAYER_TOP / H_STEP) as usize + 1;
    let mut w = vec![0.0; hs * T_N];
    for ih in 0..hs {
        let h = ih as f64 * H_STEP;
        for it in 0..T_N {
            let dt = T_MIN + it as f64 * T_STEP;
            // integrate rho q_sat dz over 50 m steps from h to the top, at the reference temperature shifted by dt
            let mut z = h + 25.0;
            let mut tot = 0.0;
            while z < LAYER_TOP {
                let (t, p, rho) = ref_at(&r, z);
                let q = sat.q_sat_liq(t + dt, p);
                tot += rho * q * 50.0;
                z += 50.0;
            }
            w[ih * T_N + it] = tot;
        }
    }
    Tables { hs, ts: T_N, w }
}

fn ref_at(r: &Reference, z: f64) -> (f64, f64, f64) {
    let n = r.nz();
    let mut k = 0;
    while k + 2 < n && r.zc[k + 1] < z {
        k += 1;
    }
    let f = ((z - r.zc[k]) / (r.zc[k + 1] - r.zc[k])).clamp(-0.5, 1.5);
    (r.t[k] + (r.t[k + 1] - r.t[k]) * f, exp(libm::log(r.p[k]) * (1.0 - f) + libm::log(r.p[k + 1]) * f), r.rho[k] + (r.rho[k + 1] - r.rho[k]) * f)
}

impl Tables {
    fn w_sat(&self, h: f64, dt: f64) -> f64 {
        let x = (h / H_STEP).clamp(0.0, (self.hs - 1) as f64 - 1e-9);
        let y = ((dt - T_MIN) / T_STEP).clamp(0.0, (self.ts - 1) as f64 - 1e-9);
        let (i, j) = (x as usize, y as usize);
        let (fx, fy) = (x - i as f64, y - j as f64);
        let g = |a: usize, b: usize| self.w[a * self.ts + b];
        g(i, j) * (1.0 - fx) * (1.0 - fy) + g(i + 1, j) * fx * (1.0 - fy) + g(i, j + 1) * (1.0 - fx) * fy + g(i + 1, j + 1) * fx * fy
    }
}

/// The directions the passing weather turns the wind to (radians off the world's quarter) and how often, from the
/// driver's own waves.
pub fn direction_samples(world: &World) -> Vec<(f64, f64)> {
    let day = 86_400.0;
    let ph = |k: u32| super::hash01(world.seed, k) * 2.0 * PI;
    let bins = [-0.6, -0.3, 0.0, 0.3, 0.6];
    let mut count = [0.0f64; 5];
    for i in 0..2000 {
        let t = i as f64 * 0.37 * day;
        let dir = 0.45 * sin(2.0 * PI * t / (4.1 * day) + ph(3)) + 0.25 * sin(2.0 * PI * t / (9.5 * day) + ph(4));
        let b = bins.iter().enumerate().min_by(|a, b| (a.1 - dir).abs().partial_cmp(&(b.1 - dir).abs()).unwrap()).unwrap().0;
        count[b] += 1.0;
    }
    let tot: f64 = count.iter().sum();
    bins.iter().zip(count.iter()).map(|(&b, &c)| (b, c / tot)).collect()
}

/// Everything about a map that does not depend on the two fitted shares: the year's warmth, the saturation table and the order of
/// the cells along each wind direction.
pub struct Prepared<'a> {
    world: &'a World,
    g: &'a StatsGround<'a>,
    sat: Sat,
    tab: Tables,
    temp_season: Vec<f64>,
    temp_year: Vec<f64>,
    dirs: Vec<(f64, f64, f64, Vec<usize>)>,
}

impl<'a> Prepared<'a> {
    pub fn new(world: &'a World, g: &'a StatsGround<'a>) -> Prepared<'a> {
        let sat = Sat::new();
        let zf = stretched_levels(16, 150.0, 11000.0);
        let tab = tables(&sat, world, &zf);
        let (nx, ny) = (g.nx, g.ny);
        let n = nx * ny;
        let year = world.sun.year_s;
        // ---- temperature through the year ----
        let lat = world.lat;
        let q_mean = world.sun.annual_mean(lat);
        let omega = 2.0 * PI / year;
        let mut temp_season = vec![0.0; SEASONS * n];
        let mut temp_year = vec![0.0; n];
        let q_of: Vec<f64> = (0..SEASONS).map(|m| world.sun.daily_mean(year * (m as f64 + 0.5) / SEASONS as f64, lat)).collect();
        for c in 0..n {
            let (cap, albedo) = match g.kind[c] {
                Kind::Sea => (super::surface::SEA_C, 0.06),
                Kind::Lake => (super::surface::LAKE_C, 0.07),
                Kind::Land => (super::surface::LAND_C * 20.0, 0.18), // land holds the year's swing in a deeper skin than the day's (judgment: 6 m... no: 20 skins, 4 m of damp soil)
            };
            // response of a slab to a harmonic forcing at the year's frequency: amplitude over sqrt(lambda^2 + (omega C)^2), lagged
            let damp = LAMBDA * LAMBDA + (omega * cap) * (omega * cap);
            for m in 0..SEASONS {
                let ang = 2.0 * PI * (m as f64 + 0.5) / SEASONS as f64;
                // the forcing's annual harmonic (the semi-annual one at the equator is small and handled by the same damping at twice the frequency)
                let mut dt = 0.0;
                for (k, harmonic) in [1.0f64, 2.0].iter().enumerate() {
                    let (mut a, mut b) = (0.0, 0.0);
                    for (mm, q) in q_of.iter().enumerate() {
                        let an = 2.0 * PI * (mm as f64 + 0.5) / SEASONS as f64;
                        a += (q - q_mean) * cos(harmonic * an) * 2.0 / SEASONS as f64;
                        b += (q - q_mean) * sin(harmonic * an) * 2.0 / SEASONS as f64;
                    }
                    let d = LAMBDA * LAMBDA + (harmonic * omega * cap) * (harmonic * omega * cap);
                    let _ = (damp, k);
                    // T'' (t) = ((lambda f - omega C f') ... ) : solve C dT/dt = F - lambda T for F = (1 - albedo)(a cos + b sin)
                    let (fa, fb) = ((1.0 - albedo) * a, (1.0 - albedo) * b);
                    let wc = harmonic * omega * cap;
                    let (ta, tb) = ((LAMBDA * fa + wc * fb) / d, (LAMBDA * fb - wc * fa) / d);
                    dt += ta * cos(harmonic * ang) + tb * sin(harmonic * ang);
                }
                temp_season[m * n + c] = g.t_year[c] + dt;
            }
            temp_year[c] = (0..SEASONS).map(|m| temp_season[m * n + c]).sum::<f64>() / SEASONS as f64;
        }
        // ---- the wind's directions and the cells' order along each ----
        let (bu, bv) = match world.wind_from {
            0 => (1.0, 0.0),
            1 => (-1.0, 0.0),
            2 => (0.0, -1.0),
            _ => (0.0, 1.0),
        };
        let mut dirs = Vec::new();
        for (off, weight) in direction_samples(world) {
            let (cd, sd) = (cos(off), sin(off));
            let (ux, uy) = (bu * cd - bv * sd, bu * sd + bv * cd);
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&a, &b| {
                let pa = (a % nx) as f64 * ux + (a / nx) as f64 * uy;
                let pb = (b % nx) as f64 * ux + (b / nx) as f64 * uy;
                pa.partial_cmp(&pb).unwrap()
            });
            dirs.push((ux, uy, weight, order));
        }
        Prepared { world, g, sat, tab, temp_season, temp_year, dirs }
    }

    /// The year's rain with the two shares: the marching of the moist columns.
    pub fn run(&self, p_bg: f64, eff: f64) -> ClimateStats {
        let (world, g, sat, tab) = (self.world, self.g, &self.sat, &self.tab);
        let (nx, ny) = (g.nx, g.ny);
        let n = nx * ny;
        let year = world.sun.year_s;
        let temp_season = &self.temp_season;
        let u_col = world.wind_speed * 1.25;
        let tau = g.dx / u_col;
        let mut rain_season = vec![0.0; SEASONS * n];
        let mut snow_year = vec![0.0; n];
        let t_ref0 = world.t_surface;
        let season_s = year / SEASONS as f64;
        // the large-scale convergence's rain: p_bg mm a year averaged over the year, in each season in proportion to how much the convergence
        // zone lies over the map (`World::ls_share`), the same on every cell
        let shares: Vec<f64> = (0..SEASONS).map(|m| world.ls_share(year * (m as f64 + 0.5) / SEASONS as f64, world.lat)).collect();
        let share_mean = (shares.iter().sum::<f64>() / SEASONS as f64).max(1e-6);
        for m in 0..SEASONS {
            let bg = p_bg * shares[m] / share_mean / SEASONS as f64;
            for c in 0..n {
                rain_season[m * n + c] += bg;
            }
            for (ux, uy, weight, order) in &self.dirs {
                let (ux, uy, weight) = (*ux, *uy, *weight);
                let mut w = vec![0.0; n];
                let mut cl = vec![0.0; n];
                // the sea air entering the map
                let t_sea = t_ref0 + (0..n).filter(|&c| g.kind[c] == Kind::Sea).map(|c| temp_season[m * n + c] - g.t_year[c]).next().unwrap_or(0.0);
                let w_in = world.rh_marine * tab.w_sat(0.0, t_sea - t_ref0);
                let c_in = 0.0;
                for &c in order.iter() {
                    let (x, y) = ((c % nx) as f64, (c / nx) as f64);
                    // upstream point, one cell back
                    let (px, py) = (x - ux, y - uy);
                    let (wu, cu) = if px < 0.0 || py < 0.0 || px > (nx - 1) as f64 || py > (ny - 1) as f64 {
                        (w_in, c_in)
                    } else {
                        let (i, j) = (px.floor() as usize, py.floor() as usize);
                        let (fx, fy) = (px - i as f64, py - j as f64);
                        let (i1, j1) = ((i + 1).min(nx - 1), (j + 1).min(ny - 1));
                        let bl = |a: &[f64]| a[j * nx + i] * (1.0 - fx) * (1.0 - fy) + a[j * nx + i1] * fx * (1.0 - fy) + a[j1 * nx + i] * (1.0 - fx) * fy + a[j1 * nx + i1] * fx * fy;
                        (bl(&w), bl(&cl))
                    };
                    let h = g.height[c];
                    let dt = temp_season[m * n + c] - (t_ref0 - world.lapse * h);
                    let w_s = tab.w_sat(h, dt).max(1e-6);
                    // evaporation
                    let beta = match g.kind[c] {
                        Kind::Sea | Kind::Lake => 1.0,
                        Kind::Land => g.wet[c],
                    };
                    let rho1 = world.p_surface / (R_D * temp_season[m * n + c]);
                    let qs_sfc = sat.q_sat_liq(temp_season[m * n + c], world.p_surface * exp(-world.g * h / (R_D * 280.0)));
                    let rh = (wu / w_s).clamp(0.0, 1.5);
                    let e = (rho1 * C_E * world.wind_speed * qs_sfc * (1.0 - rh).max(0.0) * beta).max(0.0);
                    let mut wv = wu + e * tau;
                    let mut cw = cu;
                    // condensation of what the air cannot hold
                    let cap = RH_MAX * w_s;
                    if wv > cap {
                        let cond = eff * (wv - cap);
                        cw += cond;
                        wv -= cond;
                    } else if cw > 0.0 {
                        // cloud into dry air evaporates
                        let back = cw.min(cap - wv);
                        cw -= back;
                        wv += back;
                    }
                    let mut rain = 0.0;
                    // fall of the cloud
                    let fall = cw * (1.0 - exp(-tau / TAU_RAIN));
                    cw -= fall;
                    rain += fall;
                    w[c] = wv;
                    cl[c] = cw;
                    // mm in the season: the rate (kg/m2/s) times its seconds
                    let amount = rain / tau * season_s * weight;
                    rain_season[m * n + c] += amount;
                    if temp_season[m * n + c] - world.lapse * 0.0 < T_TRIPLE {
                        snow_year[c] += amount;
                    }
                }
            }
        }
        let rain_year: Vec<f64> = (0..n).map(|c| (0..SEASONS).map(|m| rain_season[m * n + c]).sum()).collect();
        ClimateStats { nx, ny, rain_year, snow_year, rain_season, temp_season: self.temp_season.clone(), temp_year: self.temp_year.clone(), p_bg, eff }
    }
}

impl ClimateStats {
    pub fn compute(world: &World, g: &StatsGround, p_bg: f64, eff: f64) -> ClimateStats {
        Prepared::new(world, g).run(p_bg, eff)
    }

    /// Fit `p_bg` and `eff` so the mean annual rain over the sea cells is `target_sea` and over the land cells `target_land`
    /// (mm), by alternating bisections, and compute with them.
    pub fn fit(world: &World, g: &StatsGround, target_sea: f64, target_land: f64) -> ClimateStats {
        let prep = Prepared::new(world, g);
        let (p_bg, eff) = ClimateStats::fit_shares(&prep, g, target_sea, target_land);
        prep.run(p_bg, eff)
    }

    /// The two shares, fitted on `prep`.
    pub fn fit_shares(prep: &Prepared, g: &StatsGround, target_sea: f64, target_land: f64) -> (f64, f64) {
        let mean_of = |s: &ClimateStats, land: bool| {
            let (mut t, mut n) = (0.0, 0.0f64);
            for c in 0..s.rain_year.len() {
                if (g.kind[c] == Kind::Land) == land && (land || g.kind[c] == Kind::Sea) {
                    t += s.rain_year[c];
                    n += 1.0;
                }
            }
            t / n.max(1.0)
        };
        let (mut p_bg, mut eff) = (500.0, 0.3);
        for _ in 0..3 {
            // the sea's rain rises with the large-scale convergence's
            let (mut lo, mut hi) = (0.0, 6000.0);
            for _ in 0..14 {
                let mid = 0.5 * (lo + hi);
                if mean_of(&prep.run(mid, eff), false) < target_sea {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            p_bg = 0.5 * (lo + hi);
            // the land's rises with the share that condenses
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..12 {
                let mid = 0.5 * (lo + hi);
                if mean_of(&prep.run(p_bg, mid), true) < target_land {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            eff = 0.5 * (lo + hi);
        }
        (p_bg, eff)
    }

    /// The two numbers fitted to the *distribution* of the world's rain over the map: `p_bg` to its median and `eff` to its 95th percentile
    /// (the heaviest rain is the orographic: the windward slopes), by alternating bisections.
    pub fn fit_quantiles(prep: &Prepared, target_q50: f64, target_q95: f64) -> (f64, f64) {
        let quant = |v: &[f64], q: f64| {
            let mut w = v.to_vec();
            w.sort_by(|a, b| a.partial_cmp(b).unwrap());
            w[((w.len() - 1) as f64 * q) as usize]
        };
        let (mut p_bg, mut eff) = (500.0, 0.01);
        for _ in 0..3 {
            let (mut lo, mut hi) = (0.0, 6000.0);
            for _ in 0..14 {
                let mid = 0.5 * (lo + hi);
                if quant(&prep.run(mid, eff).rain_year, 0.5) < target_q50 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            p_bg = 0.5 * (lo + hi);
            // eff spans orders of magnitude: bisect its logarithm
            let (mut lo, mut hi) = (-8.0f64, 0.0f64);
            for _ in 0..14 {
                let mid = 0.5 * (lo + hi);
                if quant(&prep.run(p_bg, 10f64.powf(mid)).rain_year, 0.95) < target_q95 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            eff = 10f64.powf(0.5 * (lo + hi));
        }
        (p_bg, eff)
    }
}
