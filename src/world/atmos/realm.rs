//! The weather over the realm: the weather of `super::sim` set up from the world's
//! settings (`super::super::settings`): gravity, the weight and warmth of the air,
//! its lapse rate, the day, year, tilt and starlight, the world's own wind, and the
//! ground of the map (height, water, cover, depth of soil, the year's warmth of each cell).

use super::sim::{Atmos, CoreGround, Spec, World};
use super::surface::Kind;
use super::thermo::{EARTH_COLUMN_KG_M2, G_EARTH};
use super::sun::Sun;
use crate::world::chem::climate::{albedo, effective_temp_k, S0_W_M2};
use crate::world::ecology::{Cover, Soil};
use crate::world::geology::Rock;
use crate::world::geology::{Water, H, W};
use crate::world::settings::Settings;

/// Earth's radius, m (the settings give the world's as thousandths of it).
const EARTH_RADIUS_M: f64 = 6.371e6;

/// Where on the planet the map lies.
#[derive(Clone, Copy, Debug)]
pub struct Place {
    pub lat_deg: f64,
    pub lon_deg: f64,
}

impl Place {
    /// Seed 22's realm, from `Planet::realm_at` (-4.577 N, 54.375 E): the globe's history put it there.
    pub const SEED_22: Place = Place { lat_deg: -4.577, lon_deg: 54.375 };
}

/// The world's numbers as the weather needs them.
pub fn world_of(s: &Settings, place: Place) -> World {
    let w = &s.world;
    let a = &s.air;
    let g = G_EARTH * f64::from(w.gravity) / 1000.0;
    let p_surface = f64::from(w.air) / 1000.0 * EARTH_COLUMN_KG_M2 * g;
    let t_surface = (f64::from(a.warm) + 2731.0) / 10.0;
    // the skin temperature of the world's air: its effective temperature over 2^(1/4) (a grey atmosphere's top, the
    // radiative-equilibrium temperature of air that absorbs nothing of the star and cools to space), with the world's
    // flux and the albedo Caldeira & Kasting's fit gives it at its own warmth
    let solar_rel = f64::from(w.flux) / 1000.0;
    let t_eff = effective_temp_k(solar_rel, albedo(f64::from(w.warmth)));
    let t_strat = t_eff / 2f64.powf(0.25);
    let sun = Sun::of(f64::from(w.year), f64::from(w.day), f64::from(w.tilt), f64::from(w.flux), S0_W_M2);
    let radius = EARTH_RADIUS_M * f64::from(w.radius) / 1000.0;
    let lapse = f64::from(a.lapse) / 10.0 / 1000.0;
    World {
        circ: World::circulation_of(&sun, g, radius, t_surface, t_strat, lapse),
        g,
        p_surface,
        t_surface,
        lapse: f64::from(a.lapse) / 10.0 / 1000.0,
        t_strat,
        sun: Sun::of(f64::from(w.year), f64::from(w.day), f64::from(w.tilt), f64::from(w.flux), S0_W_M2),
        lat: place.lat_deg.to_radians(),
        radius: EARTH_RADIUS_M * f64::from(w.radius) / 1000.0,
        wind_from: a.from,
        wind_speed: f64::from(a.wind) / 10.0,
        rh_marine: 0.85,
        ls_ascent: 0.05,
        seed: s.seed,
        // the chemistry's present air for seed 22 (the carbon thermostat: `docs/WORLD-EROSION.md`, "Seed 22's present (0.3 m/yr, 282.6 K, 252 ppm)");
        // the makeup's process notes take 281 ppm (`makeup/process.rs`): the two disagree; this is the chemistry's
        co2_ppm: 252.0,
        ocean_q: super::sim::OCEAN_Q,
    }
}

/// Linear red, green and blue albedo of the bare face of each rock, of sand and of regolith: the planet renderer's own table
/// (`crates/glass/examples/planet_film/terrain.rs`, `look`; its judgment: broadband albedos in the ranges of the USGS spectral library's rock and soil
/// spectra, hues from the CPU renderer's `rock_rgb`). The world is lifeless: its ground is rock, sand and the regolith weathered from the rock.
pub fn rock_rgb(r: Rock) -> [f64; 3] {
    match r {
        Rock::Gneiss => [0.24, 0.215, 0.21],
        Rock::Schist => [0.17, 0.18, 0.15],
        Rock::Seafloor => [0.07, 0.07, 0.075],
        Rock::Granite => [0.36, 0.29, 0.26],
        Rock::Basalt => [0.085, 0.08, 0.085],
        Rock::Tuff => [0.33, 0.28, 0.22],
        Rock::Sandstone => [0.42, 0.29, 0.17],
        Rock::Shale => [0.14, 0.135, 0.13],
        Rock::Limestone => [0.44, 0.42, 0.36],
        Rock::Chalk => [0.68, 0.66, 0.60],
        Rock::Peat => [0.06, 0.045, 0.03],
        Rock::Coal => [0.04, 0.04, 0.04],
        Rock::Salt => [0.72, 0.68, 0.66],
        Rock::Ironstone => [0.26, 0.11, 0.06],
        Rock::Slate => [0.09, 0.10, 0.115],
        Rock::Marble => [0.62, 0.62, 0.63],
        Rock::Quartzite => [0.48, 0.45, 0.38],
        Rock::Breccia => [0.30, 0.20, 0.13],
    }
}
/// Sand's and regolith's colour in the same table.
pub const SAND_RGB: [f64; 3] = [0.47, 0.40, 0.29];
pub const REGOLITH_RGB: [f64; 3] = [0.30, 0.245, 0.175];

/// The bare ground of one settings cell (x, y on the settings' map): its colour (linear albedo) and roughness length (m). The surface rock
/// (`Settings::rock_under` at no depth); where the cell has soil, the renderer's rule: regolith keeps three quarters of its parent rock's colour, and
/// the rock shows through where the soil is under 0.6 m (the soil's depth is `Cell::earth`, cm); sand is sand; salt pans and ice are what they are.
/// Roughness (judgment, the values the first pass's table gave the same bare grounds): bare rock and scree 0.05 m, sand and regolith 0.01 m,
/// salt and ice 0.001 m. The settings' `cover` (forest, grass and the rest) is the ecology's, not this lifeless world's ground, and is not used.
pub fn bare_ground(s: &Settings, x: i32, y: i32) -> ([f64; 3], f64) {
    let c = s.cell(x, y);
    match c.cover {
        Cover::Ice => return ([0.65; 3], 0.001),
        Cover::SaltPan => return (rock_rgb(Rock::Salt), 0.001),
        _ => {}
    }
    let rock = rock_rgb(s.rock_under(x, y, 0));
    match c.soil {
        Soil::Bare => (rock, 0.05),
        Soil::Sand => (SAND_RGB, 0.01),
        Soil::Salt => (rock_rgb(Rock::Salt), 0.001),
        _ => {
            let soil = [0.75 * rock[0] + 0.25 * REGOLITH_RGB[0], 0.75 * rock[1] + 0.25 * REGOLITH_RGB[1], 0.75 * rock[2] + 0.25 * REGOLITH_RGB[2]];
            let t = (f64::from(c.earth) / 100.0 / 0.6).clamp(0.0, 1.0);
            ([rock[0] + (soil[0] - rock[0]) * t, rock[1] + (soil[1] - rock[1]) * t, rock[2] + (soil[2] - rock[2]) * t], 0.01)
        }
    }
}

/// Broadband albedo of a colour of linear albedo: the mean of the three (judgment: the renderer's three are broadband values already).
pub fn broadband(rgb: [f64; 3]) -> f64 {
    (rgb[0] + rgb[1] + rgb[2]) / 3.0
}

/// The bare ground's colour of each map cell of `dx_m` (the settings' cells' mean over the land in it; row 0 the southernmost).
pub fn ground_rgb_of(s: &Settings, dx_m: f64) -> Vec<[f64; 3]> {
    let n = (dx_m / 1000.0).round().max(1.0) as i32;
    let (nx, ny) = ((W / n) as usize, (H / n) as usize);
    let mut out = vec![[0.06; 3]; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let (mut sum, mut cnt) = ([0.0f64; 3], 0.0f64);
            for dy in 0..n {
                for dx in 0..n {
                    let (x, y) = (i as i32 * n + dx, H - 1 - (j as i32 * n + dy));
                    if matches!(s.cell(x, y).water, Water::Sea | Water::Lake) {
                        continue;
                    }
                    let (rgb, _) = bare_ground(s, x, y);
                    for q in 0..3 {
                        sum[q] += rgb[q];
                    }
                    cnt += 1.0;
                }
            }
            if cnt > 0.0 {
                out[j * nx + i] = [sum[0] / cnt, sum[1] / cnt, sum[2] / cnt];
            }
        }
    }
    out
}

/// The map's ground cut to cells of `dx_m` (a whole number of the settings' kilometres), row 0 the southernmost.
pub fn core_of(s: &Settings, dx_m: f64) -> (CoreGround, usize, usize) {
    let n = (dx_m / 1000.0).round().max(1.0) as i32;
    let (nx, ny) = ((W / n) as usize, (H / n) as usize);
    let mut g = CoreGround { kind: vec![Kind::Sea; nx * ny], height: vec![0.0; nx * ny], albedo: vec![0.06; nx * ny], z0: vec![1e-4; nx * ny], soil_cap: vec![0.0; nx * ny], t_deep: vec![0.0; nx * ny] };
    for j in 0..ny {
        for i in 0..nx {
            let (mut sea, mut lake, mut land) = (0, 0, 0);
            let (mut hs, mut ws, mut al, mut z0, mut cap, mut cnt_land) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for dy in 0..n {
                for dx in 0..n {
                    // map y runs south; row j counts from the south
                    let (x, y) = (i as i32 * n + dx, H - 1 - (j as i32 * n + dy));
                    let c = s.cell(x, y);
                    ws += f64::from(c.warm) / 10.0 + 273.15;
                    match c.water {
                        Water::Sea => sea += 1,
                        Water::Lake => {
                            lake += 1;
                            hs += f64::from(c.level.max(0));
                        }
                        _ => {
                            land += 1;
                            hs += f64::from(c.height.max(0));
                            let (rgb, r) = bare_ground(s, x, y);
                            al += broadband(rgb);
                            z0 += r;
                            // soil water the ground holds: 150 kg/m2 a metre of soil (judgment), the bare ground 20, a metre at most
                            cap += if matches!(c.soil, crate::world::ecology::Soil::Bare) { 20.0 } else { (f64::from(c.earth) / 100.0).clamp(0.1, 2.0) * 150.0 };
                            cnt_land += 1.0;
                        }
                    }
                }
            }
            let tot = (n * n) as f64;
            let k = j * nx + i;
            g.t_deep[k] = ws / tot;
            g.kind[k] = if land as f64 >= 0.5 * tot || (land > 0 && land >= sea && land >= lake) { Kind::Land } else if lake > sea { Kind::Lake } else { Kind::Sea };
            let solid = (land + lake).max(1) as f64;
            g.height[k] = if g.kind[k] == Kind::Sea { 0.0 } else { hs / solid };
            if cnt_land > 0.0 {
                g.albedo[k] = al / cnt_land;
                g.z0[k] = z0 / cnt_land;
                g.soil_cap[k] = cap / cnt_land;
            }
            if g.kind[k] == Kind::Land && cnt_land == 0.0 {
                g.albedo[k] = 0.15;
                g.z0[k] = 0.1;
                g.soil_cap[k] = 100.0;
            }
        }
    }
    (g, nx, ny)
}

impl Atmos {
    /// The weather over a realm of the settings at `dx_m` a column (1000, 2000, 4000...), the map at `place`.
    pub fn realm(s: &Settings, place: Place, dx_m: f64) -> Atmos {
        let (core, nx, ny) = core_of(s, dx_m);
        let mut a = Atmos::new(world_of(s, place), Spec::new(nx, ny, dx_m), &core);
        a.paint_ground(&ground_rgb_of(s, dx_m));
        // (seventh pass) the large-scale circulation from the settings: the realm's sea's rain sets the large-scale ascent (`Atmos::ls_rain`), the
        // large-scale air's water is the fringe's own (`ls_q_own`), and the large-scale air at the sea is the settings' warmth of the air over the
        // sea (the large-scale sea `SEA_AIR_DT` warmer: the settings' warmth is the air's, `World::t_surface`)
        let (rain, warm) = sea_rain_and_warmth(s);
        a.ls_rain = rain / a.world.sun.year_s;
        // (eighth pass) the settings' rain over the whole map, land and sea (`ls_dom`: the budget of the realm's own cells)
        a.ls_rain_map = map_rain(s) / a.world.sun.year_s;
        a.ls_q_own = true;
        a.ls_ocean = true;
        a.ls_sea = warm + super::sim::SEA_AIR_DT;
        a.update_driver();
        a.initial_state();
        a
    }
}

/// (eighth pass) The settings' rain over all the map's cells, land, lakes and sea, mm a world year (kg/m2).
pub fn map_rain(s: &Settings) -> f64 {
    let (mut r, mut n) = (0.0, 0.0);
    for y in 0..H {
        for x in 0..W {
            r += f64::from(s.cell(x, y).rain);
            n += 1.0;
        }
    }
    if n > 0.0 { r / n } else { 0.0 }
}

/// The settings' rain over the map's sea, mm a world year (kg/m2), and the year's warmth of the air over it, K: the means over the settings'
/// sea cells of the map.
pub fn sea_rain_and_warmth(s: &Settings) -> (f64, f64) {
    let (mut r, mut t, mut n) = (0.0, 0.0, 0.0);
    for y in 0..H {
        for x in 0..W {
            let c = s.cell(x, y);
            if matches!(c.water, Water::Sea) {
                r += f64::from(c.rain);
                t += f64::from(c.warm) / 10.0 + 273.15;
                n += 1.0;
            }
        }
    }
    if n > 0.0 { (r / n, t / n) } else { (0.0, 288.0) }
}

use super::stats::{ClimateStats, Prepared, StatsGround};

/// How the fast climate compares with the settings' own cells.
#[derive(Clone, Debug)]
pub struct ClimateCheck {
    /// Mean annual rain over the map, mm: the world's and the model's.
    pub rain_world: f64,
    pub rain_model: f64,
    /// Root-mean-square difference of the annual rain per 1 km cell, mm, and its share of the world's mean.
    pub rain_rmse: f64,
    /// Correlation of the two rain maps, cell by cell and after a box blur of 3 km each way (the world's rain has noise of its own).
    pub rain_corr: f64,
    pub rain_corr_blur: f64,
    /// Mean and root-mean-square difference of the year-mean warmth (model less world), K.
    pub warm_bias: f64,
    pub warm_rmse: f64,
    /// Mean half-swing of the year's warmth over the map, K: the world's and the model's.
    pub swing_world: f64,
    pub swing_model: f64,
    /// The mean rain over land cells and over sea cells, mm: world, then model.
    pub rain_land: (f64, f64),
    pub rain_sea: (f64, f64),
    pub p_bg: f64,
    pub eff: f64,
}

fn corr(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..a.len() {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma).powi(2);
        sbb += (b[i] - mb).powi(2);
    }
    sab / (saa * sbb).sqrt().max(1e-12)
}

/// A box blur `r` cells each way (for the tests' pattern correlation).
pub fn blur_pub(a: &[f64], nx: usize, ny: usize, r: usize) -> Vec<f64> {
    blur(a, nx, ny, r)
}

fn blur(a: &[f64], nx: usize, ny: usize, r: usize) -> Vec<f64> {
    let mut out = vec![0.0; a.len()];
    for j in 0..ny {
        for i in 0..nx {
            let (mut s, mut c) = (0.0, 0.0);
            for dj in j.saturating_sub(r)..=(j + r).min(ny - 1) {
                for di in i.saturating_sub(r)..=(i + r).min(nx - 1) {
                    s += a[dj * nx + di];
                    c += 1.0;
                }
            }
            out[j * nx + i] = s / c;
        }
    }
    out
}

/// The year's climate of the settings' map by the fast mode, fitted so its mean rain is the world's, with the check against the
/// settings' own cells. Rows of the arrays (and of the returned stats) run from the south.
/// (tenth pass) What the latitude and the season physics give where the settings hold fixed numbers: the half-swing of the year's warmth over the sea (the
/// sea's mixed layer) and over the land (the soil the year's wave reaches, `surface::land_layers`), K, at the place's latitude and the world's tilt and
/// year (`sim::season_half_swing`); the lapse of the large-scale marine column over its first 3 km, K/m (`Atmos::column_lapse`), against the settings'
/// `Air::lapse`. Evidence in `docs/WORLD-ATMOS.md`, the tenth pass; the settings' own numbers are not changed here.
#[derive(Clone, Copy, Debug)]
pub struct DerivedAir {
    pub swing_sea: f64,
    pub swing_land: f64,
    pub lapse_column: f64,
    pub lapse_settings: f64,
}

pub fn derived_air(s: &Settings, place: Place) -> DerivedAir {
    let w = world_of(s, place);
    let (_, _, c_year) = super::surface::land_layers(w.sun.day_s, w.sun.year_s);
    let a = Atmos::realm(s, place, 8000.0);
    DerivedAir {
        swing_sea: super::sim::season_half_swing(&w, super::surface::SEA_C, super::stats::LAMBDA),
        swing_land: super::sim::season_half_swing(&w, c_year, super::stats::LAMBDA),
        lapse_column: a.column_lapse(0.0, 3000.0),
        lapse_settings: w.lapse,
    }
}

pub fn climate_of(s: &Settings, place: Place) -> (ClimateStats, ClimateCheck) {
    let world = world_of(s, place);
    let (core, nx, ny) = core_of(s, 1000.0);
    // wetness of the ground: what it drinks of what the air could drink (the world's own water book)
    let n = nx * ny;
    let mut wet = vec![0.5; n];
    let mut rain_world = vec![0.0; n];
    let mut warm_world = vec![0.0; n];
    let mut swing_world = vec![0.0; n];
    for j in 0..ny {
        for i in 0..nx {
            let c = s.cell(i as i32, H - 1 - j as i32);
            let k = j * nx + i;
            wet[k] = (f64::from(c.drunk) / f64::from(c.thirst.max(1))).clamp(0.05, 1.0);
            rain_world[k] = f64::from(c.rain);
            warm_world[k] = f64::from(c.warm) / 10.0 + 273.15;
            swing_world[k] = f64::from(c.swing) / 10.0;
        }
    }
    let ground = StatsGround { nx, ny, dx: 1000.0, height: &core.height, kind: &core.kind, t_year: &core.t_deep, wet: &wet };
    // the two numbers are fitted to the median and the heaviest twentieth of the settings rain on the map itself (some seconds, once); a year of it afterwards is a tenth of a second
    let prep = Prepared::new(&world, &ground);
    let quant = |q: f64| {
        let mut w = rain_world.clone();
        w.sort_by(|a, b| a.partial_cmp(b).unwrap());
        w[((w.len() - 1) as f64 * q) as usize]
    };
    let (p_bg, eff) = ClimateStats::fit_quantiles(&prep, quant(0.5), quant(0.95));
    let st = prep.run(p_bg, eff);
    let warm_diff: Vec<f64> = (0..n).map(|k| st.temp_year[k] - warm_world[k]).collect();
    let mut swing_model = 0.0;
    for k in 0..n {
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for m in 0..super::stats::SEASONS {
            let t = st.temp_season[m * n + k];
            lo = lo.min(t);
            hi = hi.max(t);
        }
        swing_model += 0.5 * (hi - lo);
    }
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let (mut lw, mut lm, mut nl, mut sw, mut sm, mut ns) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for k in 0..n {
        if core.kind[k] == super::surface::Kind::Land {
            lw += rain_world[k];
            lm += st.rain_year[k];
            nl += 1.0;
        } else if core.kind[k] == super::surface::Kind::Sea {
            sw += rain_world[k];
            sm += st.rain_year[k];
            ns += 1.0;
        }
    }
    let rmse = (rain_world.iter().zip(st.rain_year.iter()).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / n as f64).sqrt();
    let check = ClimateCheck {
        rain_world: mean(&rain_world),
        rain_model: mean(&st.rain_year),
        rain_rmse: rmse,
        rain_corr: corr(&rain_world, &st.rain_year),
        rain_corr_blur: corr(&blur(&rain_world, nx, ny, 3), &blur(&st.rain_year, nx, ny, 3)),
        warm_bias: mean(&warm_diff),
        warm_rmse: (warm_diff.iter().map(|d| d * d).sum::<f64>() / n as f64).sqrt(),
        swing_world: if std::env::var("ATMOS_DERIVED_AIR").is_ok() {
            // (tenth pass, off) the swing the latitude and the seasons give, by the cell's kind (`derived_air`), in place of the settings' fixed one
            let d = derived_air(s, place);
            (0..n).map(|k| if core.kind[k] == super::surface::Kind::Land { d.swing_land } else { d.swing_sea }).sum::<f64>() / n as f64
        } else {
            mean(&swing_world)
        },
        swing_model: swing_model / n as f64,
        rain_land: (lw / nl.max(1.0), lm / nl.max(1.0)),
        rain_sea: (sw / ns.max(1.0), sm / ns.max(1.0)),
        p_bg: st.p_bg,
        eff: st.eff,
    };
    (st, check)
}
