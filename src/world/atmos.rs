//! The world's weather: wind, cloud, rain, snow, fog and storms, driven by the world's own
//! pull, air, warmth, day, year, tilt, starlight and ground. Method, sources, judgments, costs, the data
//! API and what is not done are in `docs/WORLD-ATMOS.md`.
//!
//!  * `Atmos` (`sim`, `phys`, `model`): the realm's weather, a coarse 3D atmosphere stepped by `step(dt)` on the machine's threads (`par`);
//!    `Atmos::realm(settings, place, dx_m)` builds it from the settings (`realm`).
//!  * `hadley`: the world's large-scale circulation from its own rotation, size, pull and sun (Held & Hou), which sets where its convergence zone lies.
//!  * `ClimateStats` (`stats`): the fast climate-statistics mode, a year of the realm's rain and warmth in a blink.
//!  * `GlobeSky` (`sky`): the whole planet's sky for orbit views.
//!  * `api`: what a renderer reads: `Atmos::air_at`, `cloud_density`, `cloud_extinction`, `wind_at`, `ground_at`,
//!    `sky_at`, `cloud_grid`.
pub mod api;
pub mod coare;
pub mod grid;
pub mod hadley;
pub mod mflux;
pub mod phys;
pub mod radiation;
pub mod rce;
pub mod sim;
pub mod sky;
pub mod stats;
pub mod surface;
pub mod model;
pub mod orographic;
pub mod par;
pub mod poisson;
pub mod realm;
pub mod sun;
pub mod thermo;
pub mod viz;

pub use api::{Air, CloudGrid, Ground, Sky};
pub use sim::{Atmos, Budget, CoreGround, Spec, World};
pub use sky::GlobeSky;
pub use stats::{ClimateStats, StatsGround};
pub use surface::{Kind, Surface};

/// A number in [0, 1) from a seed and a key: the weather's fixed dice (a plain integer hash, judgment).
pub fn hash01(seed: u32, key: u32) -> f64 {
    let mut h = seed.wrapping_mul(0x9e37_79b9) ^ key.wrapping_mul(0x85eb_ca6b);
    h ^= h >> 15;
    h = h.wrapping_mul(0x2c1b_3c6d);
    h ^= h >> 12;
    h = h.wrapping_mul(0x297a_2d39);
    h ^= h >> 15;
    f64::from(h) / 4_294_967_296.0
}

#[cfg(test)]
#[path = "../../tests/world/atmos__tests.rs"]
mod tests;
