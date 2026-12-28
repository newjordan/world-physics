//! The world's chemistry: what every piece of rock, water and air is made of,
//! and the balanced reactions that move matter between them.
//!
//! State is phases in whole moles (minerals by formula, glass and fluids by
//! element), so the element book closes by construction. Rates may be real
//! numbers; what becomes state is rounded to whole moles and applied as a
//! balanced reaction. Transcendentals go through the pure-Rust `libm` crate
//! only, so host and wasm run the same code. Every constant cites the source
//! it was read from; a constant without one is marked as a judgment.
//! Design: the original design notes, 6a.

pub mod oxide;
pub mod phase;
pub mod name;
pub mod lava;
pub mod melt;
pub mod sea;
pub mod rate;
pub mod layer;
pub mod primary;
pub mod mantle;
pub mod magma;
pub mod reaction;
pub mod weather;
pub mod quench;
pub mod karst;
pub mod caves;
pub mod tube;
pub mod speleo;
pub mod clock;
pub mod river;
pub mod ground;
pub mod climate;
pub mod brine;
pub mod deposit;
pub mod norm;
pub mod island;
pub mod ore;
pub mod flex;
pub mod heat;
pub mod thermo;
pub mod ridge;
pub mod arc;
pub mod realm;
pub mod realm_globe;
pub mod planet;
pub mod denude;
pub mod crust;
pub mod zones;
pub mod trace;
pub mod gems;
pub mod anatexis;

#[cfg(test)]
#[path = "../../tests/world/chem__tests.rs"]
mod tests;
