//! Live erosion: the ground wearing, moving and rebuilding in game time, with the world's own physics and its mass and composition
//! kept exactly. Method, laws, sources, judgments, costs, interfaces and what is not done: `docs/WORLD-EROSION.md`.
//!
//! One `Patch` (a raster window of the ground: bedrock, and the loose cover on it as integer masses by rock and grain class) is
//! run by `Erosion` under a `Climate` (the runoff, wind, warmth, waves and uplift on it) by these processes, each its own file:
//!
//!  * `slope`: weathering of rock to regolith (Heimsath et al. 2005's soil production, the world's), creep of the cover (the
//!    world's D), failure of ground steeper than the threshold hillslope, with the debris's run-out (Lucas et al. 2014).
//!  * `fluvial`: stream-power incision of bedrock (the world's K, m and n, `chem::river`) and the erosion-deposition equation for
//!    the sediment (Davy & Lague 2009 as SPACE writes it), in three grain classes with Ferguson & Church's settling, Soulsby &
//!    Whitehouse's threshold and Wong & Parker's / Engelund & Hansen's capacity: rivers carry, sort and drop.
//!  * `solute`: carbonate and evaporite dissolution from the world's kinetics (`chem::karst`), the solutes counted.
//!  * `frost`: frost shattering in the -8 to -3 C window.
//!  * `aeolian`: saltation flux by wind speed (Kok et al. 2012), its relaxation, the topography's shear, the slip face: dunes.
//!  * `coast`: waves from the wind and fetch, CERC longshore transport along the shore, cliffs cut by waves.
//!  * `route`, `facet`: priority-flood routing with D-infinity (Tarboton 1997) or multiple-direction sharing, drained area, discharge,
//!    channels and still water.
//!  * `ground`: the `GroundSource` / `Forcing` interfaces, the realm adapter (`RealmSource`) and the voxels' edit layer (`Overlay`).
//!  * `wire`: the finished lanes: `mechanics` (cover friction, each rock's threshold slope), `makeup` (mixing compositions) and `grain`
//!    (`GrainSync`: the patch's changes as mine/place edits with the mass kept exactly).
//!
//! Two modes of one set of laws: `Erosion::run_years` (fast-forward over years to millennia: the mean forcing and its
//! distribution) and `Erosion::run_event` (a storm, a wind: seconds to days at the same laws at that instant).

pub mod aeolian;
pub mod coast;
pub mod engine;
pub mod facet;
pub mod fluvial;
pub mod frost;
pub mod ground;
pub mod route;
pub mod slope;
pub mod solute;
pub mod types;
pub mod wire;

pub use engine::{Climate, Erosion, LawRock, Mode, Params, StepStats, Switches};
pub use ground::{Forcing, GroundSource, Loaded, Overlay, RealmSource, Window};
pub use types::*;

#[cfg(test)]
#[path = "../../tests/world/erosion__tests.rs"]
mod tests;
