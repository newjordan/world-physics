//! The voxel planet: the whole world as cubes, from its metal core to its air, with the realm's own ground set into
//! it where the globe's history put the realm.
//!
//! Every voxel is answered from the simulation, a point at a time, made when asked:
//!
//! - **The frame.** Voxels are cubes of `Spec::vox_m` in a frame whose origin is the planet's middle (x, y, z; z
//!   through the north pole). A voxel's middle is a radius and a direction. The sea's surface is the sphere of the
//!   world's radius (`globe::Facts::radius_m`): every height below is against it.
//! - **Away from the realm** the ground is the globe's (`super::globe`) at the present: its height is the grid cells'
//!   heights weighed by nearness (`Globe::height_at`, smooth across the cube's faces; a cell's side is the radius times
//!   0.0226 x 64 / n: 171 km at n = 64 on seed 22's 7581 km world, 86 km at n = 128; this ground is as coarse as the
//!   plates that made it, and says so), the sea stands over ground under the sea's sphere, and the column under the
//!   ground is the nearest cell's kind of crust with each layer's thickness weighed like the height over the cells of that
//!   kind: on
//!   sea floor its sediment, any arc crust built on it, the ridge's crust (`Parcel::crust_m`), then mantle; on a
//!   continent its sediment, then its crust (judgment: the upper third granite, the rest gneiss, after Rudnick & Gao
//!   2003's upper, middle and lower crust, `continental-crust.md` 1a), then mantle.
//! - **The realm** (240 x 176 km, `super::voxel`) is laid on the sphere about the place the globe chose for it
//!   (`Planet::realm_at`) by the azimuthal equidistant projection: a point's distance and bearing from the realm's
//!   middle along the sphere are its metres east and north on the realm's map, so the flat map wraps the curved ground
//!   (at its corners the sphere falls 1.7 km under the map's plane on an Earth-sized world; the projection keeps every
//!   height radial). Inside the map every voxel down to the realm's floor (`voxel::Spec::z_floor_m`) is the realm's
//!   own (`Voxels::column` / `Voxels::mat_in`: its beds, rivers, lakes and caves, exactly); under that floor it is the
//!   globe's column.
//! - **The seam.** Outside the map, for `SEAM_M` (judgment), the ground's height goes linearly from the map's edge
//!   height (its nearest edge point) to the globe's; the rock under it is the globe's. This is a made-up blend and only
//!   that: the realm's ground and the globe's are two simulations at 1 km and ~80 km that do not yet share a history.
//! - **The deep** (PREM, Dziewonski & Anderson 1981, Shearer's Table A.1, `source notes: prem.md`). Under the crust
//!   the upper mantle; the transition zone from the 400 and the lower mantle from the 670, which are olivine's phase
//!   changes and so are PRESSURES: 13.4 and 23.8 GPa, at depths P / (rho g) with this world's gravity and the mean
//!   density of PREM's column above each (3418 and 3625 kg/m3, derived there). The liquid outer core under the core's
//!   radius (judgment: Earth's 3480 km over 6371 km times the cube root of the world's core share over Earth's 325
//!   thousandths, `Home::core`, the same densities assumed), and the solid inner core at PREM's 1221.5 / 3480 of that
//!   (judgment: where a core freezes needs its temperature, not modelled).
//! - **The margins** (version 6, `Planet::margin_at`): each grid cell's ground is land, shelf, slope or deep floor
//!   (`globe::Margin`); the shelf is sea no deeper than the 140 m break, built by the sediment the rivers lay to the
//!   shelf's level over a rifted margin's stretched crust (`globe::Parcel::beta`). The column's sediment layer there is
//!   that fill; `Column::margin` carries the class to `makeup` through `globe_rock_at`.
//! - **The globe's chemistry** (`Planet::globe_rock_at`). A point of the globe's crust says which layer it is in, the
//!   parcel's history (`globe::Column`: its age, the epoch whose ridge made its floor, its sediment and the arc-made
//!   share of its crust and sediment) and what of the layer the history makes: the floor is the MORB its epoch's ridge
//!   made (`chem::ridge` on the world's mantle at that epoch's T_P), arc crust and the arc-made share of a continent's
//!   crust and sediment the arc's primary melt (`chem::arc`; judgment: the present epoch's, the arc crust's own epochs
//!   are not kept apart). The rest (the first continents' crust and its sediment) is the realm's mean of the rock:
//!   judgment, the globe does not make that crust. `el_of_oxides` turns an analysis into element moles for `makeup`.

use std::sync::{Arc, OnceLock};

use super::chem::oxide::{Ox, Oxides};
use super::cosmos::Cosmos;
use super::geology::{Rock, H, W};
use super::globe::{self, angle, cross, dot, norm, Chem, Column, Globe, Hash, Kind, Margin, V3};
use super::matter::{El, ELS, N_EL};
use super::settings::Settings;
use super::voxel::{self, rock_mat, Chunk, Mat, Voxels, AIR, CHUNK, CORE, INNER_CORE, LOWER_MANTLE, MANTLE, SEA, TRANSITION};

/// judgment: the blend from the realm's edge to the globe's ground, m.
pub const SEAM_M: f64 = 30_000.0;
/// PREM's 400 and 670 pressures, Pa, and the mean density of the column above each, kg/m3 (prem.md); the inner core's
/// radius over the core's (1221.5 / 3480).
pub const P_400: f64 = 13.4e9;
pub const P_670: f64 = 23.8e9;
pub const RHO_ABOVE_400: f64 = 3418.0;
pub const RHO_ABOVE_670: f64 = 3625.0;
pub const ICB_RATIO: f64 = 1221.5 / 3480.0;
/// Earth's surface gravity, m/s2 (the cosmos's `Home::gravity` is thousandths of it).
pub const G_EARTH: f64 = 9.80665;
/// Earth's core over its mean radius (3480 / 6371 km) and its core share (thousandths, `Home::core` for ours).
pub const EARTH_CORE_RATIO: f64 = 3480.0 / 6371.0;
pub const EARTH_CORE_SHARE: f64 = 325.0;

/// The voxels' size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spec {
    pub vox_m: f64,
}

impl Default for Spec {
    fn default() -> Self {
        Spec { vox_m: 4.0 }
    }
}

/// Where a point falls against the realm's map.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Where {
    /// On the map, at metres east and south of its north-west corner.
    Realm(f64, f64),
    /// Within the seam: the nearest edge point (metres) and how far out, 0..1.
    Seam(f64, f64, f64),
    Globe,
}

pub struct Planet {
    pub globe: Globe,
    pub realm: Voxels,
    pub spec: Spec,
    pub radius_m: f64,
    pub core_m: f64,
    pub inner_core_m: f64,
    /// The depths of the 400 and the 670 under the sea's sphere on this world, m.
    pub d400_m: f64,
    pub d670_m: f64,
    /// The realm's middle on the sphere, and its east and north there.
    pub realm_at: V3,
    pub east: V3,
    pub north: V3,
    /// The continental parcel the realm stands on (its place through the history is in the globe's snapshots).
    pub realm_parcel: u32,
    heights: Vec<f64>,
    /// Per grid cell: what its ground is (`globe::Margin`: land, shelf, slope, deep floor; version 6).
    margins: Vec<Margin>,
    /// Per grid cell: sediment, continental (or arc) crust and the sea floor's own crust, m.
    layers: Vec<[f64; 3]>,
    hash: Hash,
    /// The globe's chemistry per epoch (`Chem::of_seed` of the globe's seed), made when first asked.
    chem: OnceLock<Chem>,
}

/// Which layer of the globe's column a point is in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GlobeLayer {
    Sediment,
    /// Arc crust built on sea floor.
    ArcCrust,
    /// A continent's crust: its upper third (granite) and the rest (gneiss).
    UpperCrust,
    LowerCrust,
    /// The sea floor's own crust, from its ridge.
    Floor,
    Mantle,
}

/// What the globe's history says a point of its crust is made of.
#[derive(Clone, Debug)]
pub struct GlobeRock {
    pub layer: GlobeLayer,
    /// The voxel material `Planet::mat_at` gives the point.
    pub mat: Mat,
    /// The parcel's history.
    pub col: Column,
    /// The chemistry the history makes and its share of the layer (oxide wt%, H2O in it): the floor's MORB (share 1),
    /// arc crust's melt (share 1), the arc melt in a continent's crust or sediment (the arc-made share). The rest of the
    /// layer is the first continents' crust: the realm's mean of `mat`'s rock. None in the mantle.
    pub made_of: Option<(Oxides, f64)>,
}

impl Planet {
    /// The seed's planet: its globe run on an `n`-cell face, the realm's voxels, and the realm set in.
    pub fn of_seed(seed: u32, n: usize, spec: Spec) -> Planet {
        let globe = Globe::of_seed(seed, n);
        let realm = Voxels::new(Settings::of(seed), voxel::Spec { vox_m: spec.vox_m, ..voxel::Spec::default() });
        let home = Cosmos::of_with(seed, super::cosmos::Disc::Sossi2022).home;
        Planet::new(globe, realm, spec, home.core as f64, G_EARTH * home.gravity as f64 / 1000.0)
    }

    pub fn new(globe: Globe, realm: Voxels, spec: Spec, core_share: f64, gravity: f64) -> Planet {
        let heights = globe.heights();
        let margins = globe.margins_of(&heights);
        let layers = globe.owner.iter().map(|&k| { let q = &globe.parcels[k as usize]; [q.sed_m(), q.thick_m(), if q.kind == Kind::Ocean { q.crust_m } else { 0.0 }] }).collect();
        let hash = Hash::of(&globe.grid.centre, 2.0 * globe.grid.spacing());
        let radius_m = globe.facts.radius_m;
        let core_m = radius_m * EARTH_CORE_RATIO * (core_share / EARTH_CORE_SHARE).cbrt();
        let (cell, parcel) = realm_cell(&globe, &heights, &realm.s, present_lat_deg(globe.seed));
        let realm_at = globe.grid.centre[cell];
        // east along the line of latitude, north toward the pole (at a pole: x and y)
        let z = [0.0, 0.0, 1.0];
        let e = cross(z, realm_at);
        let east = if dot(e, e) > 1e-12 { norm(e) } else { [1.0, 0.0, 0.0] };
        let north = cross(realm_at, east);
        let (d400_m, d670_m) = (P_400 / (RHO_ABOVE_400 * gravity), P_670 / (RHO_ABOVE_670 * gravity));
        Planet { globe, realm, spec, radius_m, core_m, inner_core_m: core_m * ICB_RATIO, d400_m, d670_m, realm_at, east, north, realm_parcel: parcel, heights, margins, layers, hash, chem: OnceLock::new() }
    }

    /// The map's size, metres.
    pub fn map_m() -> (f64, f64) {
        (f64::from(W) * voxel::CELL_M, f64::from(H) * voxel::CELL_M)
    }

    /// The direction of a point of the realm's map (metres east and south of its north-west corner): the inverse of
    /// `where_is`.
    pub fn dir_of_map(&self, mx: f64, my: f64) -> V3 {
        let (mw, mh) = Planet::map_m();
        let (ew, ns) = (mx - 0.5 * mw, 0.5 * mh - my);
        let dist = (ew * ew + ns * ns).sqrt();
        if dist < 1e-9 {
            return self.realm_at;
        }
        let th = dist / self.radius_m;
        let t = norm([ew * self.east[0] + ns * self.north[0], ew * self.east[1] + ns * self.north[1], ew * self.east[2] + ns * self.north[2]]);
        norm([th.cos() * self.realm_at[0] + th.sin() * t[0], th.cos() * self.realm_at[1] + th.sin() * t[1], th.cos() * self.realm_at[2] + th.sin() * t[2]])
    }

    /// A direction's place against the realm's map.
    pub fn where_is(&self, d: V3) -> Where {
        let th = angle(self.realm_at, d);
        let (ew, ns) = if th < 1e-15 {
            (0.0, 0.0)
        } else {
            let t = [d[0] - self.realm_at[0] * th.cos(), d[1] - self.realm_at[1] * th.cos(), d[2] - self.realm_at[2] * th.cos()];
            let tl = dot(t, t).sqrt();
            let s = th * self.radius_m / tl;
            (dot(t, self.east) * s, dot(t, self.north) * s)
        };
        let (mw, mh) = Planet::map_m();
        let (mx, my) = (0.5 * mw + ew, 0.5 * mh - ns);
        if (0.0..mw).contains(&mx) && (0.0..mh).contains(&my) {
            return Where::Realm(mx, my);
        }
        let (ex, ey) = (mx.clamp(0.0, mw - 1e-6), my.clamp(0.0, mh - 1e-6));
        let out = ((mx - ex).powi(2) + (my - ey).powi(2)).sqrt();
        if out < SEAM_M { Where::Seam(ex, ey, out / SEAM_M) } else { Where::Globe }
    }

    /// The globe's ground height at a direction, m against the sea.
    pub fn globe_height(&self, d: V3) -> f64 {
        self.globe.height_at(&self.heights, &self.hash, d)
    }

    /// The ground's height at a direction (the realm's, the seam's blend or the globe's), m against the sea.
    pub fn ground_m(&self, d: V3) -> f64 {
        match self.where_is(d) {
            Where::Realm(mx, my) => self.realm.column(mx, my, false).ground,
            Where::Seam(ex, ey, f) => (1.0 - f) * self.realm.surface_m(ex, ey) + f * self.globe_height(d),
            Where::Globe => self.globe_height(d),
        }
    }

    /// What fills the point `p` (metres from the planet's middle).
    pub fn mat_at(&self, p: V3) -> Mat {
        let r = dot(p, p).sqrt();
        if r < self.core_m {
            return if r < self.inner_core_m { INNER_CORE } else { CORE };
        }
        let depth = self.radius_m - r;
        if depth > self.d670_m {
            return LOWER_MANTLE;
        }
        if depth > self.d400_m {
            return TRANSITION;
        }
        let d = [p[0] / r, p[1] / r, p[2] / r];
        let z = r - self.radius_m;
        match self.where_is(d) {
            Where::Realm(mx, my) => {
                if z >= self.realm.spec.z_floor_m {
                    let col = self.realm.column(mx, my, true);
                    return self.realm.mat_in(&col, z);
                }
                let top = self.realm.column(mx, my, false).ground;
                self.globe_column(d, top, z)
            }
            Where::Seam(ex, ey, f) => {
                let g = (1.0 - f) * self.realm.surface_m(ex, ey) + f * self.globe_height(d);
                if z > g {
                    return if z <= 0.0 { SEA } else { AIR };
                }
                self.globe_column(d, g, z)
            }
            Where::Globe => {
                let g = self.globe_height(d);
                if z > g {
                    return if z <= 0.0 { SEA } else { AIR };
                }
                self.globe_column(d, g, z)
            }
        }
    }

    /// The globe's column at a direction whose ground stands at `top`, read at height `z` (under the ground).
    fn globe_column(&self, d: V3, top: f64, z: f64) -> Mat {
        self.globe_layer(d, top, z).0
    }

    /// The globe's column at a direction whose ground stands at `top`, read at height `z` (under the ground): the
    /// material and the layer.
    fn globe_layer(&self, d: V3, top: f64, z: f64) -> (Mat, GlobeLayer) {
        let q = self.globe.parcel_at(d);
        let l = self.layers_at(d);
        let mut depth = top - z;
        let sed = l[0];
        if depth < sed {
            return (rock_mat(if q.kind == Kind::Continent { Rock::Sandstone } else { Rock::Shale }), GlobeLayer::Sediment);
        }
        depth -= sed;
        let crust = l[1];
        let floor = l[2];
        match q.kind {
            Kind::Continent => {
                if depth < crust / 3.0 {
                    (rock_mat(Rock::Granite), GlobeLayer::UpperCrust)
                } else if depth < crust {
                    (rock_mat(Rock::Gneiss), GlobeLayer::LowerCrust)
                } else {
                    (MANTLE, GlobeLayer::Mantle)
                }
            }
            Kind::Ocean => {
                if depth < crust {
                    // arc crust built on the floor: its lavas and ash
                    (rock_mat(Rock::Tuff), GlobeLayer::ArcCrust)
                } else if depth < crust + floor {
                    (rock_mat(Rock::Seafloor), GlobeLayer::Floor)
                } else {
                    (MANTLE, GlobeLayer::Mantle)
                }
            }
        }
    }

    /// The globe's chemistry per epoch (made on first use: one ridge and one arc melting per distinct mantle
    /// temperature of the history).
    pub fn chem(&self) -> &Chem {
        self.chem.get_or_init(|| Chem::of_seed(self.globe.seed))
    }

    /// Give the planet its chemistry (a globe run on other facts than its seed's, such as `Facts::earth`, takes
    /// `Chem::earth`). False if it already had one.
    pub fn set_chem(&self, c: Chem) -> bool {
        self.chem.set(c).is_ok()
    }

    /// What the globe says the point `p` (metres from the planet's middle) is made of, if it is in the globe's crust or
    /// the mantle above the 400 (None in the realm's own voxels, the air, the waters and the deep).
    pub fn globe_rock_at(&self, p: V3) -> Option<GlobeRock> {
        let r = dot(p, p).sqrt();
        if r < self.core_m || self.radius_m - r > self.d400_m {
            return None;
        }
        let d = [p[0] / r, p[1] / r, p[2] / r];
        let z = r - self.radius_m;
        let top = match self.where_is(d) {
            Where::Realm(mx, my) => {
                if z >= self.realm.spec.z_floor_m {
                    return None;
                }
                self.realm.column(mx, my, false).ground
            }
            Where::Seam(ex, ey, f) => (1.0 - f) * self.realm.surface_m(ex, ey) + f * self.globe_height(d),
            Where::Globe => self.globe_height(d),
        };
        if z > top {
            return None;
        }
        let (mat, layer) = self.globe_layer(d, top, z);
        let col = self.globe.column_at(d);
        let chem = self.chem();
        let now = chem.arc.len().saturating_sub(1);
        let made_of = match layer {
            GlobeLayer::Floor => {
                let e = col.floor_epoch.min(chem.morb.len().saturating_sub(1));
                let mut m = chem.morb[e];
                m.0[Ox::H2O as usize] = chem.morb_h2o_wt[e];
                Some((m, 1.0))
            }
            GlobeLayer::ArcCrust => Some((chem.arc[now], 1.0)),
            GlobeLayer::UpperCrust | GlobeLayer::LowerCrust => Some((chem.arc[now], col.crust_arc_share)),
            GlobeLayer::Sediment => Some((chem.arc[now], col.sed_arc_share)),
            GlobeLayer::Mantle => None,
        };
        Some(GlobeRock { layer, mat, col, made_of })
    }

    /// What the globe's ground is at a direction (version 6): land, shelf (the sea no deeper than the 140 m break, its
    /// floor the sediment rivers laid to the shelf's level), the continental slope and rise, or the deep floor; its grid
    /// cell's class (`Globe::margins_of`). Inside the realm's map the ground is the realm's own; this still says the
    /// globe's cell under it.
    pub fn margin_at(&self, d: V3) -> Margin {
        self.margins[self.globe.grid.cell_of(d)]
    }

    /// The globe's layers at a direction (sediment, continental or arc crust, the floor's own crust; m), weighed over the
    /// cells of the nearest cell's kind of crust by nearness as `Globe::height_at` weighs heights.
    pub fn layers_at(&self, d: V3) -> [f64; 3] {
        let s = self.globe.grid.spacing();
        let kind = self.globe.parcel_at(d).kind;
        let (mut num, mut den) = ([0.0f64; 3], 0.0);
        for k in self.hash.within(&self.globe.grid.centre, d, 1.5 * s) {
            // only cells of the same kind of crust: a continent's crust is not an arc on the sea floor beside it
            if self.globe.parcels[self.globe.owner[k as usize] as usize].kind != kind {
                continue;
            }
            let t = angle(self.globe.grid.centre[k as usize], d) / (1.5 * s);
            let w = (1.0 - t * t).max(0.0).powi(2);
            for i in 0..3 {
                num[i] += w * self.layers[k as usize][i];
            }
            den += w;
        }
        if den > 0.0 { [num[0] / den, num[1] / den, num[2] / den] } else { self.layers[self.globe.grid.cell_of(d)] }
    }

    /// The voxel coordinate range that holds the planet (its air's top is the highest ground plus a margin).
    pub fn half_extent(&self) -> i32 {
        (((self.radius_m + 12_000.0) / self.spec.vox_m).ceil()) as i32
    }

    /// A voxel's middle, metres from the planet's middle.
    pub fn metres(&self, x: i32, y: i32, z: i32) -> V3 {
        let v = self.spec.vox_m;
        [(f64::from(x) + 0.5) * v, (f64::from(y) + 0.5) * v, (f64::from(z) + 0.5) * v]
    }

    /// One chunk of `CHUNK`^3 voxels at chunk coordinates (voxel = chunk x CHUNK + local), x fastest.
    pub fn chunk(&self, cx: i32, cy: i32, cz: i32) -> Chunk {
        let n = CHUNK as i32;
        let mut mats = vec![AIR; CHUNK * CHUNK * CHUNK];
        // a chunk wholly outside the highest ground, or wholly inside the core, is answered without a lookup
        let v = self.spec.vox_m;
        let half = 0.5 * f64::from(n) * v * 3f64.sqrt();
        let mid = self.metres(cx * n + n / 2, cy * n + n / 2, cz * n + n / 2);
        let rm = dot(mid, mid).sqrt();
        if rm - half > self.radius_m + 12_000.0 {
            return Chunk { at: (cx, cy, cz), mats };
        }
        if rm + half < self.inner_core_m {
            return Chunk { at: (cx, cy, cz), mats: vec![INNER_CORE; CHUNK * CHUNK * CHUNK] };
        }
        for lz in 0..n {
            for ly in 0..n {
                for lx in 0..n {
                    let p = self.metres(cx * n + lx, cy * n + ly, cz * n + lz);
                    mats[((lz as usize) * CHUNK + ly as usize) * CHUNK + lx as usize] = self.mat_at(p);
                }
            }
        }
        Chunk { at: (cx, cy, cz), mats }
    }
}

/// The realm's latitude now where another system already fixed it (degrees north): seed 22's weather stands the map at
/// -4.577 (`atmos::realm::Place::SEED_22`, read off an earlier globe), and the settings' climate is that of the wet
/// tropics. ONE HISTORY keeps that fact: the globe must put the realm there today (version 6's free choice on seed 22
/// at n = 64 was 35.4 N, 100.5 E). Other seeds have none.
pub fn present_lat_deg(seed: u32) -> Option<f64> {
    (seed == 22).then_some(super::atmos::realm::Place::SEED_22.lat_deg)
}

/// Where the realm stands: the continental land cell whose neighbourhood (its cell and two rings round it) has the
/// realm's own share of land nearest, ties to the lower cell (judgment: the realm's map is mostly land with a coast;
/// the globe's land around it should be too). With a latitude (`present_lat_deg`), only cells whose centre lies
/// within half a cell's spacing of it are candidates (the nearest latitude's cells if none does).
pub fn realm_cell(g: &Globe, heights: &[f64], s: &Arc<Settings>, lat: Option<f64>) -> (usize, u32) {
    let (mut land, mut all) = (0usize, 0usize);
    for y in 0..H {
        for x in 0..W {
            all += 1;
            if s.cell(x, y).height > 0 {
                land += 1;
            }
        }
    }
    let want = land as f64 / all.max(1) as f64;
    let ok = |c: usize| g.parcels[g.owner[c] as usize].kind == Kind::Continent && heights[c] > 0.0;
    // the band of the latitude: half a spacing, or the nearest the candidates reach
    let band = lat.map(|l| {
        let half = 0.5 * g.grid.spacing().to_degrees();
        let off = (0..g.grid.centre.len()).filter(|&c| ok(c)).map(|c| (globe::lat_lon(g.grid.centre[c]).0 - l).abs()).fold(f64::INFINITY, f64::min);
        (l, half.max(off + 1e-9))
    });
    let mut best: Option<(f64, usize)> = None;
    for c in 0..g.grid.centre.len() {
        if !ok(c) {
            continue;
        }
        if let Some((l, w)) = band {
            if (globe::lat_lon(g.grid.centre[c]).0 - l).abs() > w {
                continue;
            }
        }
        let ring = &g.grid.ring2[c];
        let (mut la, mut aa) = (0.0, 0.0);
        for &k in ring {
            aa += g.grid.sr[k as usize];
            if heights[k as usize] > 0.0 {
                la += g.grid.sr[k as usize];
            }
        }
        let score = (la / aa - want).abs();
        if best.is_none_or(|b| (score, c) < b) {
            best = Some((score, c));
        }
    }
    let c = best.map(|b| b.1).unwrap_or(0);
    (c, g.parcels[g.owner[c] as usize].id)
}

/// The realm's place on the sphere at each snapshot of the globe's history (latitude, longitude, degrees), while its
/// parcel existed.
pub fn realm_track(p: &Planet) -> Vec<(f64, Option<(f64, f64)>)> {
    (0..p.globe.snaps.len()).map(|k| (p.globe.snaps[k].0, p.globe.place_then(p.realm_parcel, k).map(globe::lat_lon))).collect()
}

#[cfg(test)]
#[path = "../../tests/world/voxel_planet__tests.rs"]
mod tests;

/// An oxide analysis (wt%) as element mole fractions in `matter::ELS` order (summing to 1), as `makeup`'s compositions
/// hold them: each oxide's moles (wt over its formula's molar mass) times its cations and its oxygens.
pub fn el_of_oxides(ox: &Oxides) -> [f64; N_EL] {
    let ix = |e: El| ELS.iter().position(|&x| x == e).expect("an element of the table");
    let mut el = [0.0f64; N_EL];
    for o in super::chem::oxide::OXES {
        let w = ox.get(o);
        if w <= 0.0 {
            continue;
        }
        let mol = w / o.molar_mass();
        let cation = match o {
            Ox::SiO2 => El::Si,
            Ox::TiO2 => El::Ti,
            Ox::Al2O3 => El::Al,
            Ox::Fe2O3 | Ox::FeO => El::Fe,
            Ox::MnO => El::Mn,
            Ox::MgO => El::Mg,
            Ox::CaO => El::Ca,
            Ox::Na2O => El::Na,
            Ox::K2O => El::K,
            Ox::P2O5 => El::P,
            Ox::Cr2O3 => El::Cr,
            Ox::NiO => El::Ni,
            Ox::H2O => El::H,
            Ox::CO2 => El::C,
            Ox::S => El::S,
            Ox::Cl => El::Cl,
        };
        let (c, ox_n) = o.cations_oxygens();
        el[ix(cation)] += mol * f64::from(c);
        el[ix(El::O)] += mol * f64::from(ox_n);
    }
    let t: f64 = el.iter().sum();
    if t > 0.0 {
        for v in el.iter_mut() {
            *v /= t;
        }
    }
    el
}
