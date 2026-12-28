//! Reproducible planetary simulations. Start with [world::geology] or [world::makeup::process].
pub mod world;
pub mod strata;
pub const HOME_TILE: (i32, i32) = (144, 104);
pub const KEEP: (i32, i32, i32, i32) = (119, 67, 28, 28);
pub const MAP_W: i32 = 240;
pub const MAP_H: i32 = 176;
pub fn hash(x: i32, y: i32, s: u32) -> u32 {
    let mut h = (x as u32).wrapping_mul(0x27d4_eb2d)
        ^ (y as u32).wrapping_mul(0x1656_67b1)
        ^ s.wrapping_mul(0x9e37_79b9);
    h ^= h >> 15;
    h = h.wrapping_mul(0x85eb_ca6b);
    h ^= h >> 13;
    h = h.wrapping_mul(0xc2b2_ae35);
    h ^ (h >> 16)
}
