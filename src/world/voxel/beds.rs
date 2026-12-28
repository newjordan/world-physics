//! Where a height lies in the bed pile, for the drawing of bedding: the structural datum the beds hang from. Read
//! only; nothing here changes the ground or what fills it.

use super::{Column, Voxels, EPOCHS};

/// The mean height of the pile's bed contacts at a point: the surface the beds run parallel to (judgment: one datum
/// for the whole pile, the mean of its epoch tops, so fine bedding is continuous across a contact).
fn datum(cs: &[((i32, i32), f64); 4], tops: &[[f64; EPOCHS + 1]]) -> f64 {
    let mut d = 0.0;
    for (k, &(_, w)) in cs.iter().enumerate() {
        d += w * tops[k].iter().sum::<f64>() / (EPOCHS + 1) as f64;
    }
    d
}

impl Voxels {
    /// A height measured from the beds' datum, m: the coordinate bands of rock run along (so they tilt and fold with
    /// the world's own beds).
    pub fn strat(&self, col: &Column, mx: f64, my: f64, z: f64) -> f64 {
        if col.tops.len() == 4 {
            return z - datum(&col.cs, &col.tops);
        }
        self.strat_at(mx, my, z)
    }

    /// `strat` where no column has been made.
    pub fn strat_at(&self, mx: f64, my: f64, z: f64) -> f64 {
        let cs = self.corners(mx, my);
        let tops: Vec<[f64; EPOCHS + 1]> = cs.iter().map(|&((x, y), _)| self.tops(x, y)).collect();
        z - datum(&cs, &tops)
    }
}
