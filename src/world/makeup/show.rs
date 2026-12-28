//! What the eye can be told about the makeup beyond a voxel's composition: how far a point is from the vein plane that
//! `in_vein` fills, so a vein can be drawn as the thin sheet it is rather than as a metre of blocks. Read only.

use super::{hash3, unit, CompId, Makeup, VEIN_CELL_M, VEIN_HALF_M, VEIN_SHARE};

impl Makeup {
    /// For a point `depth_m` under its ground: the signed distance (m) to the nearest vein plane of its 60 m cell and
    /// the vein's composition, where the column has a lode at that depth. The same planes as `in_vein`.
    pub fn vein_near(&self, mx: f64, my: f64, z: f64, depth_m: f64) -> Option<(f64, CompId)> {
        let ci = self.column_of(mx, my)?;
        let (id, d0, d1) = self.cols[ci as usize].lode?;
        if depth_m < d0 - 3.0 || depth_m > d1 + 3.0 {
            return None;
        }
        let c = VEIN_CELL_M;
        let (ix, iy, iz) = ((mx / c).floor() as i64, (my / c).floor() as i64, (z / c).floor() as i64);
        let per_cell = (VEIN_SHARE * c / (2.0 * VEIN_HALF_M)).max(0.0);
        let sets = per_cell.ceil() as u64;
        let mut best: Option<f64> = None;
        for k in 0..sets {
            let h = hash3(ix, iy, iz, (self.seed as u64) << 32 ^ (ci as u64) << 8 ^ k);
            if unit(h) > per_cell / sets as f64 {
                continue;
            }
            let (a, b) = (unit(hash3(ix, iy, iz, h ^ 1)) * std::f64::consts::TAU, (unit(hash3(ix, iy, iz, h ^ 2)) * 2.0 - 1.0).acos());
            let n = [a.cos() * b.sin(), a.sin() * b.sin(), b.cos()];
            let o = [(ix as f64 + unit(hash3(ix, iy, iz, h ^ 3))) * c, (iy as f64 + unit(hash3(ix, iy, iz, h ^ 4))) * c, (iz as f64 + unit(hash3(ix, iy, iz, h ^ 5))) * c];
            let d = (mx - o[0]) * n[0] + (my - o[1]) * n[1] + (z - o[2]) * n[2];
            if best.is_none_or(|b: f64| d.abs() < b.abs()) {
                best = Some(d);
            }
        }
        best.map(|d| (d, id))
    }
}
