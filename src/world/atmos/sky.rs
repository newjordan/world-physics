//! The whole planet's sky for orbit views: a climatological circulation and cloud
//! worked out from the world's own numbers, evaluated where it is asked (no grid to
//! step), the coarse companion of the realm's weather (`super::sim`).
//!
//! What it is. A kinematic sky: the winds, the cloud and the rain are functions of
//! latitude, longitude, height and time built from the world's rotation, size, pull,
//! air, warmth, tilt and year, and the ground's height and sea. It is not a simulated
//! circulation: no pressure field is stepped round the globe. The structure that follows
//! from the world's numbers:
//!  * the convergence zone follows the sun's declination through the sea's heat capacity (`World::itcz_lat`: lagging it by two months, reaching half its swing)
//!    and is as wide as the world's Hadley cell (`World::hadley_half_width`, Held & Hou from the world's own light gradient: 6.4 degrees
//!    on seed 22's fast, big world, where Earth's is about 20): deep cloud and rain there;
//!  * clear subtropical belts flank it, with low stratocumulus over their cool seas;
//!  * the zonal jets: spaced by the Rhines scale pi sqrt(U / beta) (beta = 2 omega cos(lat) / a), which
//!    on a world that turns 2.7 times as fast and is 1.2 times as wide as ours is a dozen
//!    jets to the planet, so the sky is banded; the surface winds are easterly in the tropics and alternate with them;
//!  * storm-track cloud on the jets' flanks in waves of six round the globe, drifting with the jets;
//!  * hill and mountain cloud over high ground.
//! Judgments: every amplitude (jet speed 25 m/s, cloud water, wave number) and the shapes of the bands.

use super::sim::World;
use super::thermo::*;
use libm::{cos, exp, sin, sqrt};
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct GlobeSky {
    pub world: World,
    pub time: f64,
    /// Longitude offset of the cloud pattern in each latitude band (radians): the jets have carried it.
    phase: Vec<f64>,
    /// The ground: height above the sea (negative: sea) in cells of `ground_n` by `ground_n / 2`, row 0 the south pole.
    ground: Vec<f32>,
    ground_n: usize,
}

fn hash(a: i32, b: i32, c: i32, seed: u32) -> f64 {
    let mut h = (a as u32).wrapping_mul(0x27d4_eb2d) ^ (b as u32).wrapping_mul(0x1656_67b1) ^ (c as u32).wrapping_mul(0x9e37_79b9) ^ seed.wrapping_mul(0x85eb_ca6b);
    h ^= h >> 15;
    h = h.wrapping_mul(0x2c1b_3c6d);
    h ^= h >> 12;
    h = h.wrapping_mul(0x297a_2d39);
    h ^= h >> 15;
    f64::from(h) / 4_294_967_296.0
}

/// Smooth value noise in [0, 1) on the sphere's lat-lon plane, `cells` per radian.
fn vnoise(x: f64, y: f64, t: f64, seed: u32) -> f64 {
    let (xi, yi, ti) = (x.floor() as i32, y.floor() as i32, t.floor() as i32);
    let (fx, fy, ft) = (x - f64::from(xi), y - f64::from(yi), t - f64::from(ti));
    let s = |f: f64| f * f * (3.0 - 2.0 * f);
    let (sx, sy, st) = (s(fx), s(fy), s(ft));
    let mut acc = 0.0;
    for (dt, wt) in [(0, 1.0 - st), (1, st)] {
        for (dy, wy) in [(0, 1.0 - sy), (1, sy)] {
            for (dx, wx) in [(0, 1.0 - sx), (1, sx)] {
                acc += wt * wy * wx * hash(xi + dx, yi + dy, ti + dt, seed);
            }
        }
    }
    acc
}

impl GlobeSky {
    /// `ground(lat, lon)` gives the height of the ground above the sea in metres (negative under the sea) at the radians given.
    pub fn new(world: World, ground: &dyn Fn(f64, f64) -> f64) -> GlobeSky {
        let n = 128;
        let mut g = vec![0.0f32; n * (n / 2)];
        for j in 0..n / 2 {
            let lat = -PI / 2.0 + (j as f64 + 0.5) / (n / 2) as f64 * PI;
            for i in 0..n {
                let lon = -PI + (i as f64 + 0.5) / n as f64 * 2.0 * PI;
                g[j * n + i] = ground(lat, lon) as f32;
            }
        }
        GlobeSky { world, time: 0.0, phase: vec![0.0; 181], ground: g, ground_n: n }
    }

    pub fn ground_height(&self, lat: f64, lon: f64) -> f64 {
        let n = self.ground_n;
        let j = (((lat + PI / 2.0) / PI * (n / 2) as f64) as usize).min(n / 2 - 1);
        let i = (((lon + PI) / (2.0 * PI) * n as f64).rem_euclid(n as f64) as usize).min(n - 1);
        f64::from(self.ground[j * n + i])
    }

    fn omega(&self) -> f64 {
        2.0 * PI / self.world.sun.day_s
    }

    /// Spacing of the zonal jets in latitude, radians: the Rhines scale pi sqrt(U / beta) over the radius, U 25 m/s (judgment),
    /// beta at 30 degrees.
    pub fn jet_spacing(&self) -> f64 {
        let beta = 2.0 * self.omega() * cos(30f64.to_radians()) / self.world.radius;
        PI * sqrt(25.0 / beta) / self.world.radius
    }

    /// Zonal-mean zonal wind, m/s, at a latitude and height: easterly in the tropics (-U cos(2 pi lat / spacing)), growing to its
    /// full strength with height.
    pub fn zonal_wind(&self, lat: f64, z: f64) -> f64 {
        let lam = self.jet_spacing();
        let amp = 25.0 * (0.25 + 0.75 * libm::tanh(z / 4000.0));
        // the jets weaken toward the poles
        let env = 0.4 + 0.6 * cos(lat).powi(2);
        -amp * env * cos(2.0 * PI * lat / lam)
    }

    /// Meridional wind: toward the convergence zone at the ground, away from it high up, inside twice the Hadley cell's width.
    pub fn meridional_wind(&self, lat: f64, z: f64) -> f64 {
        let w = self.world.hadley_half_width();
        let d = lat - self.world.itcz_lat(self.time);
        let shape = exp(-(d / (2.0 * w)).powi(2)) * sin(PI * d / (2.0 * w)).signum() * (1.0 - exp(-(d / w).abs()));
        // toward the zone at the ground (-sign), away from it above 6 km
        let up = if z < 6000.0 { -1.0 } else { 0.6 };
        2.5 * up * shape * if z < 6000.0 { 1.0 - z / 9000.0 } else { 1.0 }
    }

    /// Surface temperature, K: the local radiative balance of the sun's light (the world's albedo and the grey greenhouse that makes
    /// the world's own global warmth), pulled half way to the global mean by the transports of heat the winds make.
    pub fn surface_temp(&self, lat: f64) -> f64 {
        let w = &self.world;
        let q_mean = w.sun.annual_mean(lat);
        let q_glob = w.sun.flux / 4.0;
        let a = 0.3;
        let t_glob = w.t_surface;
        // local radiative temperature relative to the global mean's: T ~ Q^(1/4)
        let t_rad = t_glob * (q_mean / q_glob).max(0.05).powf(0.25);
        t_glob + 0.55 * (t_rad - t_glob) - 0.0 * a
    }

    /// Advance the sky by `dt` seconds: the pattern drifts with the jets.
    pub fn step(&mut self, dt: f64) {
        self.time += dt;
        let n = self.phase.len();
        for j in 0..n {
            let lat = -PI / 2.0 + (j as f64 + 0.5) / n as f64 * PI;
            // drift of the cloud at the jets' middle height
            let u = self.zonal_wind(lat, 5000.0) * 0.6;
            self.phase[j] += u * dt / (self.world.radius * cos(lat).max(0.05));
        }
    }

    fn phase_at(&self, lat: f64) -> f64 {
        let n = self.phase.len();
        let x = ((lat + PI / 2.0) / PI * n as f64 - 0.5).clamp(0.0, n as f64 - 1.001);
        let (i, f) = (x as usize, x - (x as usize) as f64);
        self.phase[i] * (1.0 - f) + self.phase[i + 1] * f
    }

    /// Cloud cover (0 to 1) of deep and storm cloud and the low cloud, at a point, and their texture.
    fn cover(&self, lat: f64, lon: f64) -> (f64, f64, f64) {
        let w = &self.world;
        let hw = w.hadley_half_width();
        let itcz = w.itcz_lat(self.time);
        let sea = self.ground_height(lat, lon) <= 0.0;
        let lon_p = lon - self.phase_at(lat);
        let scale = 7.0;
        // clusters of the convergence zone
        let n1 = vnoise(lon_p * scale, lat * scale * 1.6, self.time / 40_000.0, w.seed);
        let n2 = vnoise(lon_p * scale * 3.0, lat * scale * 4.8, self.time / 15_000.0, w.seed ^ 7);
        let band = exp(-((lat - itcz) / hw).powi(2));
        let deep = band * ((n1 * 1.25 + 0.35 * n2 - 0.25).clamp(0.0, 1.0)) * if sea { 1.0 } else { 0.8 };
        // storm tracks on the jets' flanks: where the zonal wind's shear is strongest, waves of six round the globe
        let lam = self.jet_spacing();
        let track = {
            // the track meanders: its latitude is bent by planetary waves of five round the globe
            let bend = 0.28 * lam * sin(5.0 * lon_p + 2.0 * n1 + 6.0 * lat / lam) + 0.18 * lam * sin(9.0 * lon_p + 3.0 * n2);
            let x = ((lat + bend) / lam * 2.0 * PI).rem_euclid(2.0 * PI);
            // the cloud lies where the jet curves (sin^2 about the flank)
            let flank = sin(x).abs();
            let env = (flank - 0.35).max(0.0) / 0.65;
            let wave = 0.5 + 0.5 * sin(6.0 * lon_p + 4.0 * (lat / lam) + 3.0 * n1);
            // none within two and a half Hadley widths of the zone: that is the subtropical high
            let away = (((lat - itcz).abs() / hw - 2.5) / 2.0).clamp(0.0, 1.0);
            env * wave * (0.5 + 0.5 * n2) * away
        };
        // low cloud of the cool subtropical seas
        let dd = (lat - itcz).abs();
        let sub = if dd > 1.1 * hw && dd < 3.0 * hw && sea { 0.45 * vnoise(lon_p * scale * 2.0, lat * scale * 3.0, self.time / 30_000.0, w.seed ^ 3) } else { 0.0 };
        let oro = (self.ground_height(lat, lon) / 3000.0).clamp(0.0, 1.0) * 0.5 * vnoise(lon * 40.0, lat * 40.0, 0.0, w.seed ^ 11);
        // cloud only where the raw cover passes a threshold: broken cover, gaps between systems
        let shape = |v: f64| {
            let t = ((v - 0.28) / 0.55).clamp(0.0, 1.0);
            t * t * (3.0 - 2.0 * t)
        };
        (shape(deep + 0.8 * track + oro), sub.clamp(0.0, 1.0), n1)
    }

    /// The air at a latitude and longitude (radians) and height (m above the sea).
    pub fn air_at(&self, lat: f64, lon: f64, z: f64) -> super::api::Air {
        let (deep, low, _) = self.cover(lat, lon);
        self.air_with_cover(lat, lon, z, deep, low)
    }

    fn air_with_cover(&self, lat: f64, _lon: f64, z: f64, deep: f64, low: f64) -> super::api::Air {
        let w = &self.world;
        let ts = self.surface_temp(lat);
        let tp = (ts - w.lapse * z).max(w.t_strat);
        let p = w.p_surface * exp(-w.g * z / (R_D * 0.5 * (ts + tp)));
        let rho = p / (R_D * tp);
        // deep cloud fills 0.5 to 9 km, strongest low; low cloud 0.6 to 1.5 km
        let deep_prof = if z < 500.0 || z > 9500.0 { 0.0 } else { (1.0 - ((z - 3500.0) / 5500.0).abs()).max(0.0) };
        let low_prof = if (600.0..1500.0).contains(&z) { 1.0 - ((z - 1050.0) / 450.0).abs() } else { 0.0 };
        let q = 2.5e-4 * deep * deep_prof * (1.0 + 0.5 * deep) + 1.2e-4 * low * low_prof;
        let ice = if tp < T_TRIPLE { ((T_TRIPLE - tp) / (T_TRIPLE - T_HOM)).clamp(0.0, 1.0) } else { 0.0 };
        let u = self.zonal_wind(lat, z);
        let v = self.meridional_wind(lat, z);
        super::api::Air {
            wind: [u, v, 0.0],
            temp: tp,
            pressure: p,
            density: rho,
            vapour: 0.0,
            rh: 0.0,
            cloud_liquid: q * (1.0 - ice),
            cloud_ice: q * ice,
            rain: 0.0,
            snow: 0.0,
        }
    }

    /// Condensed water density, kg/m3, at a point: what a cloud renderer draws.
    pub fn cloud_density(&self, lat: f64, lon: f64, z: f64) -> f64 {
        let a = self.air_at(lat, lon, z);
        a.cloud_liquid + a.cloud_ice
    }

    /// Rain and snow reaching the ground at a point, mm of water an hour (rain, snow).
    pub fn precip_at(&self, lat: f64, lon: f64) -> (f64, f64) {
        let (deep, low, _) = self.cover(lat, lon);
        let rate = 5.0 * deep * deep + 0.1 * low;
        if self.surface_temp(lat) - self.world.lapse * self.ground_height(lat, lon).max(0.0) < T_TRIPLE { (0.0, rate) } else { (rate, 0.0) }
    }
}

impl GlobeSky {
    /// The planet from space over (`lat0`, `lon0`), orthographic, `px` across: ground, then cloud by its optical depth, lit by the star as it
    /// stands in the world's day and year (night side dark).
    pub fn picture_disc(&self, px: usize, lat0: f64, lon0: f64) -> super::viz::Image {
        use super::viz::Image;
        let mut img = Image::new(px, px, [4, 5, 9]);
        let (sl, cl) = (sin(lat0), cos(lat0));
        for py in 0..px {
            for ix in 0..px {
                let x = (ix as f64 + 0.5) / px as f64 * 2.0 - 1.0;
                let y = 1.0 - (py as f64 + 0.5) / px as f64 * 2.0;
                let r2 = x * x + y * y;
                if r2 >= 1.0 {
                    continue;
                }
                let zc = sqrt(1.0 - r2);
                // inverse orthographic projection
                let lat = (zc * sl + y * cl).asin();
                let lon = lon0 + libm::atan2(x, zc * cl - y * sl);
                let lon = (lon + PI).rem_euclid(2.0 * PI) - PI;
                let h = self.ground_height(lat, lon);
                let mut col = if h <= 0.0 {
                    [20.0, 55.0, 95.0]
                } else {
                    let t = (h / 3500.0).clamp(0.0, 1.0);
                    [80.0 + 90.0 * t, 110.0 + 40.0 * t, 60.0 + 100.0 * t]
                };
                // ice at the poles and on the cold ground
                let ts = self.surface_temp(lat) - self.world.lapse * h.max(0.0);
                if ts < 268.0 {
                    let f = ((268.0 - ts) / 12.0).clamp(0.0, 1.0);
                    col = [col[0] + (235.0 - col[0]) * f, col[1] + (240.0 - col[1]) * f, col[2] + (248.0 - col[2]) * f];
                }
                // cloud optical depth over the vertical
                let mut tau = 0.0;
                let mut z = 250.0;
                let (deep, low, _) = self.cover(lat, lon);
                while z < 11_000.0 {
                    let a = self.air_with_cover(lat, lon, z, deep, low);
                    tau += (150.0 * a.cloud_liquid + 54.0 * a.cloud_ice) * 500.0;
                    z += 500.0;
                }
                let a = 1.0 - exp(-tau / 3.0);
                let bright = 250.0 - 60.0 * (1.0 - exp(-tau / 25.0));
                col = [col[0] + (bright - col[0]) * a, col[1] + (bright - col[1]) * a, col[2] + (bright + 4.0 - col[2]) * a];
                let mu = self.world.sun.cos_zenith(self.time, lat, lon);
                let lit = 0.04 + 0.96 * (mu.max(0.0)).powf(0.7);
                let limb = 0.5 + 0.5 * zc;
                img.put(ix, py, [(col[0] * lit * limb).clamp(0.0, 255.0) as u8, (col[1] * lit * limb).clamp(0.0, 255.0) as u8, (col[2] * lit * limb).clamp(0.0, 255.0) as u8]);
            }
        }
        img
    }
}
