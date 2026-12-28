//! Differential granularity: one world, held as fine or as coarse as each place needs, the cells nested like
//! matryoshka dolls, and edited with exact mass accounting. Design, costs and judgments: `docs/WORLD-GRAIN.md`.
//!
//! - `cell`: cells (`2^l` m, from 1/16 m up), the domain, shapes, the integer mass units.
//! - `content`: what a cell holds (one thing, or a mixture), `Mix`.
//! - `ground`: the world function the cells are generated from (`RealmGround`, `PlanetGround`).
//! - `tree`: `Grain`, the store; queries (`sample`, `mix`, `view`), generation, merge, stats.
//! - `edit`: `mine`, `place`, `restore` and the books (`Edited`).
//! - `lod`: `refine`, `pyramid`, `focus` (with a node cap), cached mixtures (`summarise`).
//! - `view`: `grid`/`chunk`, dense blocks for meshing and physics.
//! - `codec`: `save_region`/`load_region`, the edits per region.

mod cell;
mod codec;
mod content;
mod edit;
mod ground;
mod lod;
mod tree;
mod view;

pub use cell::{dist2_to_box, edge_m, vol_units, Cell, Cls, Domain, Shape, LEVEL_BASE, LEVEL_MIN, MASS_PER_KG, UNITS_PER_M};
pub use codec::GrainError;
pub use content::{key, unkey, Content, Key, Mix, MixPart, Part, VOID};
pub use edit::{Edited, Op, Scoop, ScoopCell};
pub use ground::{Ground, PlanetGround, RealmGround, ATMOSPHERE_M, PLANET_HALF_M};
pub use lod::{Focus, FocusReport, Plan};
pub use tree::{Cfg, CellView, Grain, Src, Stats};
pub use view::Grid;

#[cfg(test)]
#[path = "../../tests/world/grain__tests.rs"]
mod tests;
