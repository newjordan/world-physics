//! Cells, the domain they live in, the shapes edits cut with, and the integer units the mass accounting is done in.
//!
//! A cell is `(l, x, y, z)`: edge `2^l` metres, its minimum corner at `(x, y, z) * 2^l` in the frame (the realm's map
//! frame, `x` east, `y` south, `z` up against the sea, or the planet's centred frame). The base voxel (`voxel::Spec`,
//! 4 m) is level 2 and its cells coincide with `Voxels::chunk`'s exactly: voxel `x` covers `[4x, 4x + 4)` and the realm's
//! floor (-6000 m) is a multiple of 4. Levels run from `LEVEL_MIN` (1/16 m) up.
//!
//! MASS IS INTEGER. The finest cell is `2^-12 m^3` (`LEVEL_MIN`): a "volume unit". A composition's density is taken
//! to the nearest milligram per cubic metre (`Grain::rho`), so a cell's mass is `volume units x rho` in units of
//! `2^-12 mg`: `MASS_PER_KG` of them to the kilogram. Sums of integers are exact, so a coarse cell's mass is exactly its
//! children's, whatever order they are added in. (judgment: density rounded to 1 mg/m3, a relative error of ~1e-9 for
//! rock and 1e-6 for air; the planet's whole mass, ~6e24 kg, is 2^114 of these units and fits a u128.)

use std::cmp::Ordering;

/// The finest level: 1/16 m.
pub const LEVEL_MIN: i8 = -4;
/// The base voxel's level (4 m): the realm's own resolution.
pub const LEVEL_BASE: i8 = 2;
/// Finest units to the metre.
pub const UNITS_PER_M: f64 = 16.0;
/// Mass units to the kilogram: `2^12` volume units to the m3 times `1e6` mg to the kg.
pub const MASS_PER_KG: f64 = 4096.0e6;

/// A cell's edge, metres (exact: a power of two).
pub fn edge_m(l: i8) -> f64 {
    f64::from_bits(((1023 + i64::from(l)) as u64) << 52)
}

/// Volume units in a whole cell of level `l`.
pub fn vol_units(l: i8) -> u128 {
    1u128 << (3 * (i32::from(l) - i32::from(LEVEL_MIN)))
}

/// One cell of the nested grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Cell {
    pub l: i8,
    pub x: i32,
    pub y: i32,
    pub z: i32,
}

impl PartialOrd for Cell {
    fn partial_cmp(&self, o: &Cell) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Cell {
    fn cmp(&self, o: &Cell) -> Ordering {
        (self.l, self.z, self.y, self.x).cmp(&(o.l, o.z, o.y, o.x))
    }
}

impl Cell {
    pub fn new(l: i8, x: i32, y: i32, z: i32) -> Cell {
        Cell { l, x, y, z }
    }

    /// The cell of level `l` holding a point (metres).
    pub fn of_point(p: [f64; 3], l: i8) -> Cell {
        let e = edge_m(l);
        Cell { l, x: (p[0] / e).floor() as i32, y: (p[1] / e).floor() as i32, z: (p[2] / e).floor() as i32 }
    }

    pub fn edge(self) -> f64 {
        edge_m(self.l)
    }

    pub fn min_m(self) -> [f64; 3] {
        let e = self.edge();
        [f64::from(self.x) * e, f64::from(self.y) * e, f64::from(self.z) * e]
    }

    pub fn max_m(self) -> [f64; 3] {
        let e = self.edge();
        [(f64::from(self.x) + 1.0) * e, (f64::from(self.y) + 1.0) * e, (f64::from(self.z) + 1.0) * e]
    }

    pub fn centre_m(self) -> [f64; 3] {
        let e = self.edge();
        [(f64::from(self.x) + 0.5) * e, (f64::from(self.y) + 0.5) * e, (f64::from(self.z) + 0.5) * e]
    }

    pub fn parent(self) -> Cell {
        Cell { l: self.l + 1, x: self.x >> 1, y: self.y >> 1, z: self.z >> 1 }
    }

    /// The child in octant `o` (bit 0 east, bit 1 south, bit 2 up).
    pub fn child(self, o: usize) -> Cell {
        Cell { l: self.l - 1, x: self.x * 2 + (o & 1) as i32, y: self.y * 2 + ((o >> 1) & 1) as i32, z: self.z * 2 + ((o >> 2) & 1) as i32 }
    }

    /// Which octant of its parent this cell is.
    pub fn octant(self) -> usize {
        ((self.x & 1) | ((self.y & 1) << 1) | ((self.z & 1) << 2)) as usize
    }

    /// The cell of level `l >= self.l` that holds this one.
    pub fn ancestor(self, l: i8) -> Cell {
        let s = u32::from((l - self.l).max(0) as u8);
        Cell { l: l.max(self.l), x: self.x >> s, y: self.y >> s, z: self.z >> s }
    }

    /// Whether `o` is this cell or lies inside it.
    pub fn contains(self, o: Cell) -> bool {
        o.l <= self.l && o.ancestor(self.l) == self
    }

    /// Minimum corner in finest units.
    pub fn fine_lo(self) -> [i64; 3] {
        let s = (i32::from(self.l) - i32::from(LEVEL_MIN)) as u32;
        [i64::from(self.x) << s, i64::from(self.y) << s, i64::from(self.z) << s]
    }

    /// One past the maximum corner, finest units.
    pub fn fine_hi(self) -> [i64; 3] {
        let s = (i32::from(self.l) - i32::from(LEVEL_MIN)) as u32;
        [(i64::from(self.x) + 1) << s, (i64::from(self.y) + 1) << s, (i64::from(self.z) + 1) << s]
    }
}

/// The box of the frame that holds anything: cells are only counted where they overlap it. In finest units, `[lo, hi)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Domain {
    pub lo: [i64; 3],
    pub hi: [i64; 3],
}

impl Domain {
    /// The box of metres (rounded outward to the finest unit).
    pub fn of_metres(lo: [f64; 3], hi: [f64; 3]) -> Domain {
        Domain { lo: lo.map(|v| (v * UNITS_PER_M).floor() as i64), hi: hi.map(|v| (v * UNITS_PER_M).ceil() as i64) }
    }

    /// The part of a cell inside the domain, finest units, or `None` where they do not overlap.
    pub fn clip(&self, c: Cell) -> Option<([i64; 3], [i64; 3])> {
        let (clo, chi) = (c.fine_lo(), c.fine_hi());
        let lo = [clo[0].max(self.lo[0]), clo[1].max(self.lo[1]), clo[2].max(self.lo[2])];
        let hi = [chi[0].min(self.hi[0]), chi[1].min(self.hi[1]), chi[2].min(self.hi[2])];
        (lo[0] < hi[0] && lo[1] < hi[1] && lo[2] < hi[2]).then_some((lo, hi))
    }

    /// A cell's volume inside the domain, volume units.
    pub fn vol(&self, c: Cell) -> u128 {
        match self.clip(c) {
            Some((lo, hi)) => (hi[0] - lo[0]) as u128 * (hi[1] - lo[1]) as u128 * (hi[2] - lo[2]) as u128,
            None => 0,
        }
    }

    pub fn lo_m(&self) -> [f64; 3] {
        self.lo.map(|v| v as f64 / UNITS_PER_M)
    }

    pub fn hi_m(&self) -> [f64; 3] {
        self.hi.map(|v| v as f64 / UNITS_PER_M)
    }
}

/// How a shape meets a box.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cls {
    Outside,
    Cut,
    Inside,
}

/// What an edit cuts with. A cell is taken when its middle lies in the shape (a cell wholly inside is taken whole).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape {
    /// `[lo, hi)` in metres.
    Box { lo: [f64; 3], hi: [f64; 3] },
    Sphere { c: [f64; 3], r: f64 },
}

impl Shape {
    pub fn contains(&self, p: [f64; 3]) -> bool {
        match *self {
            Shape::Box { lo, hi } => (0..3).all(|k| p[k] >= lo[k] && p[k] < hi[k]),
            Shape::Sphere { c, r } => (0..3).map(|k| (p[k] - c[k]).powi(2)).sum::<f64>() <= r * r,
        }
    }

    /// How the box `[lo, hi)` meets the shape.
    pub fn classify(&self, lo: [f64; 3], hi: [f64; 3]) -> Cls {
        match *self {
            Shape::Box { lo: a, hi: b } => {
                if (0..3).any(|k| hi[k] <= a[k] || lo[k] >= b[k]) {
                    Cls::Outside
                } else if (0..3).all(|k| lo[k] >= a[k] && hi[k] <= b[k]) {
                    Cls::Inside
                } else {
                    Cls::Cut
                }
            }
            Shape::Sphere { c, r } => {
                let (mut near, mut far) = (0.0f64, 0.0f64);
                for k in 0..3 {
                    let n = (c[k].clamp(lo[k], hi[k]) - c[k]).abs();
                    let f = (c[k] - lo[k]).abs().max((hi[k] - c[k]).abs());
                    near += n * n;
                    far += f * f;
                }
                if near > r * r {
                    Cls::Outside
                } else if far <= r * r {
                    Cls::Inside
                } else {
                    Cls::Cut
                }
            }
        }
    }

    /// The box that holds the shape.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        match *self {
            Shape::Box { lo, hi } => (lo, hi),
            Shape::Sphere { c, r } => ([c[0] - r, c[1] - r, c[2] - r], [c[0] + r, c[1] + r, c[2] + r]),
        }
    }

    pub fn volume_m3(&self) -> f64 {
        match *self {
            Shape::Box { lo, hi } => (0..3).map(|k| hi[k] - lo[k]).product(),
            Shape::Sphere { r, .. } => 4.0 / 3.0 * std::f64::consts::PI * r * r * r,
        }
    }
}

/// Squared distance from a point to a box (0 inside).
pub fn dist2_to_box(p: [f64; 3], lo: [f64; 3], hi: [f64; 3]) -> f64 {
    (0..3).map(|k| (p[k].clamp(lo[k], hi[k]) - p[k]).powi(2)).sum()
}
