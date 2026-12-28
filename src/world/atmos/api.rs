//! What a renderer and the game ask of the weather: the air at any point, the sky's light and time, what falls
//! and lies on the ground in each cell, and the cloud as a field to draw.
//!
//! Map coordinates are the world's: `mx` metres east of the map's west edge, `my` metres south of its north edge, `z`
//! metres above the sea. Everything is a look-up in the last step's state (trilinear between cell middles and layer middles),
//! cheap enough to call per pixel or per particle.

use super::sim::Atmos;
use super::surface::Kind;
use super::thermo::*;

/// The air at a point.
#[derive(Clone, Copy, Debug, Default)]
pub struct Air {
    /// Wind, m/s: east, north, up.
    pub wind: [f64; 3],
    /// Temperature, K; pressure, Pa; density of the air, kg/m3.
    pub temp: f64,
    pub pressure: f64,
    pub density: f64,
    /// Vapour as specific humidity (kg/kg), relative humidity (0 to 1+ against the saturation of liquid water or ice as cloud has it).
    pub vapour: f64,
    pub rh: f64,
    /// Condensed water in cloud and falling, kg per cubic metre of air.
    pub cloud_liquid: f64,
    pub cloud_ice: f64,
    pub rain: f64,
    pub snow: f64,
}

/// What falls on and lies on a cell of the ground.
#[derive(Clone, Copy, Debug, Default)]
pub struct Ground {
    /// Rain and snow falling now, mm of water an hour.
    pub rain_mm_h: f64,
    pub snow_mm_h: f64,
    /// Snow lying, mm of water; the soil's water as a share of what it holds (land), and the skin's temperature, K.
    pub snow_depth_mm: f64,
    pub soil_wetness: f64,
    pub skin_temp: f64,
    /// Rain and snow fallen since the start, mm of water.
    pub rain_total_mm: f64,
    pub snow_total_mm: f64,
}

/// The sun and the time.
#[derive(Clone, Copy, Debug, Default)]
pub struct Sky {
    /// Where in the world's day it is, 0 to 1 (0.5 is noon at the map's middle at time zero), and the world's day in hours.
    pub day_fraction: f64,
    pub day_hours: f64,
    /// Where in the year, 0 to 1 from the equinox; the sun's declination, radians; its elevation above the horizon at the point, radians
    /// (negative at night); light on a flat surface at the top of the air, W/m2.
    pub year_fraction: f64,
    pub declination: f64,
    pub sun_elevation: f64,
    pub toa_flux: f64,
}

/// A regular grid of cloud: condensed water (liquid and ice) in kg/m3, `nx` by `ny` by `nz` over the map and from the sea to `top`.
pub struct CloudGrid {
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub top: f64,
    /// Row-major with x fastest, then y (from the north, as a map is drawn), then z up.
    pub water: Vec<f32>,
    /// Share of it that is ice.
    pub ice_share: Vec<f32>,
}

impl Atmos {
    /// The fractional grid position of a map point: (i, j) as cell middles at integers (j from the south).
    fn grid_pos(&self, mx: f64, my: f64) -> (f64, f64) {
        let dx = self.spec.dx;
        let fx = mx / dx - 0.5 + self.x0 as f64;
        let fy = (self.spec.ny as f64 * dx - my) / dx - 0.5 + self.y0 as f64;
        (fx.clamp(0.0, self.m.grid.nx as f64 - 1.0001), fy.clamp(0.0, self.m.grid.ny as f64 - 1.0001))
    }

    /// Height of the layer middles over one column, with the lowest at the middle of its air.
    fn zmid(&self, c: usize, k: usize) -> f64 {
        let r = &self.m.grid.reference;
        0.5 * (r.zf[k].max(self.m.grid.ground[c]) + r.zf[k + 1])
    }

    /// The (layer, fraction) pair that brackets height `z` over column `c`, clamped to the open layers.
    fn bracket(&self, c: usize, z: f64) -> (usize, usize, f64) {
        let kg = self.m.grid.kg[c];
        let nz = self.m.grid.nz;
        if z <= self.zmid(c, kg) {
            return (kg, kg, 0.0);
        }
        for k in kg..nz - 1 {
            let (a, b) = (self.zmid(c, k), self.zmid(c, k + 1));
            if z <= b {
                return (k, k + 1, (z - a) / (b - a));
            }
        }
        (nz - 1, nz - 1, 0.0)
    }

    /// Cell-middle wind of a column at layer `k`.
    fn wind_cell(&self, c: usize, k: usize) -> (f64, f64) {
        let nc = self.m.grid.nc;
        let (w, s) = (self.m.grid.iw[c] as usize, self.m.grid.is_[c] as usize);
        let idx = k * nc + c;
        let u = match (self.m.grid.au[k * nc + w] > 0.0, self.m.grid.au[idx] > 0.0) {
            (true, true) => 0.5 * (self.m.u[k * nc + w] + self.m.u[idx]),
            (true, false) => self.m.u[k * nc + w],
            (false, true) => self.m.u[idx],
            _ => 0.0,
        };
        let v = match (self.m.grid.av[k * nc + s] > 0.0, self.m.grid.av[idx] > 0.0) {
            (true, true) => 0.5 * (self.m.v[k * nc + s] + self.m.v[idx]),
            (true, false) => self.m.v[k * nc + s],
            (false, true) => self.m.v[idx],
            _ => 0.0,
        };
        (u, v)
    }

    /// Vertical velocity at layer `k`'s middle of column `c`, m/s.
    fn w_cell(&self, c: usize, k: usize) -> f64 {
        let nc = self.m.grid.nc;
        let r = &self.m.grid.reference;
        let a = self.m.grid.area(c / self.m.grid.nx);
        0.5 * (self.m.mz[k * nc + c] / (r.rho_f[k] * a) + self.m.mz[(k + 1) * nc + c] / (r.rho_f[k + 1] * a))
    }

    /// The air at a point of the map and height above the sea.
    pub fn air_at(&self, mx: f64, my: f64, z: f64) -> Air {
        let (fx, fy) = self.grid_pos(mx, my);
        let (i0, j0) = (fx.floor() as usize, fy.floor() as usize);
        let (tx, ty) = (fx - i0 as f64, fy - j0 as f64);
        let nx = self.m.grid.nx;
        let nc = self.m.grid.nc;
        let mut out = Air::default();
        let weights = [((i0, j0), (1.0 - tx) * (1.0 - ty)), ((i0 + 1, j0), tx * (1.0 - ty)), ((i0, j0 + 1), (1.0 - tx) * ty), ((i0 + 1, j0 + 1), tx * ty)];
        let r = &self.m.grid.reference;
        for ((i, j), w) in weights {
            if w <= 0.0 {
                continue;
            }
            let c = j * nx + i;
            let (k0, k1, f) = self.bracket(c, z);
            let at = |k: usize, v: &[f64]| v[k * nc + c];
            let mix = |a: f64, b: f64| a * (1.0 - f) + b * f;
            let (u0, v0) = self.wind_cell(c, k0);
            let (u1, v1) = self.wind_cell(c, k1);
            let t = mix(at(k0, &self.m.t), at(k1, &self.m.t));
            let p_ref = (r.p[k0].ln() * (1.0 - f) + r.p[k1].ln() * f).exp() * ((self.zmid(c, k0) * (1.0 - f) + self.zmid(c, k1) * f - z) * 0.0 + 1.0);
            // pressure at the height itself: the reference's, carried hydrostatically from the layer's middle, plus the buoyancy's
            let zl = self.zmid(c, k0) * (1.0 - f) + self.zmid(c, k1) * f;
            let p = p_ref * (r.g * (zl - z) / (R_D * t)).exp() + mix(self.m.pr[k0 * nc + c], self.m.pr[k1 * nc + c]);
            let qv = mix(at(k0, &self.m.qv), at(k1, &self.m.qv));
            let rho = p / (R_D * t * (1.0 + (1.0 / EPS - 1.0) * qv));
            out.wind[0] += w * mix(u0, u1);
            out.wind[1] += w * mix(v0, v1);
            out.wind[2] += w * mix(self.w_cell(c, k0), self.w_cell(c, k1));
            out.temp += w * t;
            out.pressure += w * p;
            out.density += w * rho;
            out.vapour += w * qv;
            out.rh += w * qv / self.sat.q_sat(t, p).max(1e-12);
            // (sixth pass) the convection's detrained cloud with it (never under nothing: the advection's round-off)
            out.cloud_liquid += w * rho * (mix(at(k0, &self.m.ql), at(k1, &self.m.ql)) + mix(at(k0, &self.m.qw), at(k1, &self.m.qw)).max(0.0));
            out.cloud_ice += w * rho * (mix(at(k0, &self.m.qi), at(k1, &self.m.qi)) + mix(at(k0, &self.m.qa), at(k1, &self.m.qa)).max(0.0));
            // (seventh pass) the convection's falling rain and snow with it
            out.rain += w * rho * (mix(at(k0, &self.m.qr), at(k1, &self.m.qr)) + mix(at(k0, &self.m.qrc), at(k1, &self.m.qrc)).max(0.0));
            out.snow += w * rho * (mix(at(k0, &self.m.qs), at(k1, &self.m.qs)) + mix(at(k0, &self.m.qsc), at(k1, &self.m.qsc)).max(0.0));
        }
        out
    }

    /// Condensed water (cloud liquid and ice), kg/m3, at a point: what a cloud renderer draws.
    pub fn cloud_density(&self, mx: f64, my: f64, z: f64) -> f64 {
        let a = self.air_at(mx, my, z);
        a.cloud_liquid + a.cloud_ice
    }

    /// Extinction of light by the cloud at a point, 1/m (liquid droplets of 10 um and ice crystals of 30 um: the radiation's own).
    pub fn cloud_extinction(&self, mx: f64, my: f64, z: f64) -> f64 {
        let a = self.air_at(mx, my, z);
        self.rad.ext_l * a.cloud_liquid + self.rad.ext_i * a.cloud_ice + 0.5 * (a.rain + a.snow) * 1.0
    }

    /// Wind at a point, m/s: east, north, up.
    pub fn wind_at(&self, mx: f64, my: f64, z: f64) -> [f64; 3] {
        self.air_at(mx, my, z).wind
    }

    /// What falls and lies on the ground of the map cell holding a point.
    pub fn ground_at(&self, mx: f64, my: f64) -> Ground {
        let (fx, fy) = self.grid_pos(mx, my);
        let c = (fy.round() as usize) * self.m.grid.nx + fx.round() as usize;
        Ground {
            rain_mm_h: self.rain_rate[c] * 3600.0,
            snow_mm_h: self.snow_rate[c] * 3600.0,
            snow_depth_mm: self.s.swe[c],
            soil_wetness: if self.s.soil_cap[c] > 0.0 { self.s.soil[c] / self.s.soil_cap[c] } else { 0.0 },
            skin_temp: self.s.t_g[c],
            rain_total_mm: self.s.rain[c],
            snow_total_mm: self.s.snowfall[c],
        }
    }

    /// Ground height the weather sees at a point, m.
    pub fn ground_height_at(&self, mx: f64, my: f64) -> f64 {
        let (fx, fy) = self.grid_pos(mx, my);
        self.s.height[(fy.round() as usize) * self.m.grid.nx + fx.round() as usize]
    }

    /// Whether the cell under a point is sea, lake or land.
    pub fn kind_at(&self, mx: f64, my: f64) -> Kind {
        let (fx, fy) = self.grid_pos(mx, my);
        self.s.kind[(fy.round() as usize) * self.m.grid.nx + fx.round() as usize]
    }

    /// The sun and the time at a point.
    pub fn sky_at(&self, mx: f64, my: f64) -> Sky {
        let (fx, fy) = self.grid_pos(mx, my);
        let (i, j) = (fx.round() as usize, fy.round() as usize);
        let mu = self.world.sun.cos_zenith(self.time, self.row_lat[j], self.col_lon[i]);
        Sky {
            day_fraction: ((self.time / self.world.sun.day_s) + 0.5).rem_euclid(1.0),
            day_hours: self.world.sun.day_s / 3600.0,
            year_fraction: (self.time / self.world.sun.year_s).rem_euclid(1.0),
            declination: self.world.sun.declination(self.time),
            sun_elevation: std::f64::consts::FRAC_PI_2 - mu.clamp(-1.0, 1.0).acos(),
            toa_flux: self.world.sun.flux * mu.max(0.0),
        }
    }

    /// The cloud over the map on a regular grid for a renderer's 3D texture.
    pub fn cloud_grid(&self, nx: usize, ny: usize, nz: usize, top: f64) -> CloudGrid {
        let (w, h) = (self.spec.nx as f64 * self.spec.dx, self.spec.ny as f64 * self.spec.dx);
        let mut water = vec![0.0f32; nx * ny * nz];
        let mut ice = vec![0.0f32; nx * ny * nz];
        for kz in 0..nz {
            let z = (kz as f64 + 0.5) / nz as f64 * top;
            for jy in 0..ny {
                for ix in 0..nx {
                    let a = self.air_at((ix as f64 + 0.5) / nx as f64 * w, (jy as f64 + 0.5) / ny as f64 * h, z);
                    let tot = a.cloud_liquid + a.cloud_ice;
                    let i = (kz * ny + jy) * nx + ix;
                    water[i] = tot as f32;
                    ice[i] = if tot > 0.0 { (a.cloud_ice / tot) as f32 } else { 0.0 };
                }
            }
        }
        CloudGrid { nx, ny, nz, top, water, ice_share: ice }
    }
}
