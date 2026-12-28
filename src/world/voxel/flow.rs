//! What the water at a point of the map is doing: the channel that runs there (the same nodes, anchor and widths as
//! `Voxels::fine_channel` cuts) and how far the point is from the shore of the sea. Read only: nothing here shapes the
//! ground.

use super::{inside, Voxels, ACR_C, ACR_E, CELL_M, H_ANCHOR, Q_ANCHOR, W, W_ANCHOR};

/// A running channel at a point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Channel {
    /// The way it runs, a unit vector in map metres (x east, y south).
    pub dir: [f64; 2],
    /// Its water line's fall per metre along it.
    pub slope: f64,
    /// Its discharge (m3/s), width and middle depth (m).
    pub q: f64,
    pub width: f64,
    pub depth: f64,
}

impl Voxels {
    /// The channel running at or beside a point (within its half width and `reach` more), if any; the biggest wins.
    /// None without the fine ground.
    pub fn channel_at(&self, mx: f64, my: f64, reach: f64) -> Option<Channel> {
        let f = self.fine.as_ref()?;
        let (key, _) = self.fine_weights(mx, my).into_iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
        let t = self.tile(key)?;
        let k = t.node(mx, my)?;
        let n = t.n as i64;
        let (ki, kj) = ((k as i64) % n, (k as i64) / n);
        let mut best: Option<Channel> = None;
        for dj in -1..=1 {
            for di in -1..=1 {
                let (i, j) = (ki + di, kj + dj);
                if i < 0 || j < 0 || i >= n || j >= n {
                    continue;
                }
                let m = (j * n + i) as usize;
                let r = t.recv[m] as usize;
                if r == m {
                    continue;
                }
                let (ax, ay) = t.xy(m);
                let (bx, by) = t.xy(r);
                let len = ((bx - ax).powi(2) + (by - ay).powi(2)).sqrt();
                let slope = (f64::from(t.z[m] - t.z[r]) / len).max(1.0e-4);
                let a = f64::from(t.area[m]);
                if a < ACR_C * slope.powf(ACR_E) {
                    continue;
                }
                let (cx, cy) = ((ax / CELL_M).floor() as i32, (ay / CELL_M).floor() as i32);
                if !inside(cx, cy) {
                    continue;
                }
                let q = f.q_spec[(cy * W + cx) as usize] * a;
                let width = W_ANCHOR * (q / Q_ANCHOR).sqrt();
                if width < 0.5 {
                    continue;
                }
                let tt = (((mx - ax) * (bx - ax) + (my - ay) * (by - ay)) / (len * len)).clamp(0.0, 1.0);
                let d = ((mx - ax - tt * (bx - ax)).powi(2) + (my - ay - tt * (by - ay)).powi(2)).sqrt();
                if d > width / 2.0 + reach {
                    continue;
                }
                if best.is_none_or(|b| q > b.q) {
                    let depth = H_ANCHOR * (q / Q_ANCHOR).powf(0.35);
                    best = Some(Channel { dir: [(bx - ax) / len, (by - ay) / len], slope, q, width, depth });
                }
            }
        }
        best
    }

    /// How far a point is from the sea's shore on the fine ground, m: positive out to sea, negative on land, capped at
    /// `fine::SHORE_CAP_M`; between the tile's nodes. None without the fine ground.
    pub fn shore_m(&self, mx: f64, my: f64) -> Option<f64> {
        let (key, _) = self.fine_weights(mx, my).into_iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
        let t = self.tile(key)?;
        if t.shore.len() != t.z.len() {
            return None;
        }
        let k = t.node(mx, my)?;
        let n = t.n;
        let (ax, ay) = t.xy(k);
        let (bx, _) = t.xy((k + 1).min(t.z.len() - 1));
        let dx = (bx - ax).abs().max(1.0);
        let (i, j) = (k % n, k / n);
        let (tx, ty) = ((mx - ax) / dx, (my - ay) / dx);
        let (i1, ux) = if tx >= 0.0 { ((i + 1).min(n - 1), tx) } else { (i.saturating_sub(1), -tx) };
        let (j1, uy) = if ty >= 0.0 { ((j + 1).min(n - 1), ty) } else { (j.saturating_sub(1), -ty) };
        let (ux, uy) = (ux.min(1.0), uy.min(1.0));
        let s = |i: usize, j: usize| f64::from(t.shore[j * n + i]);
        Some((s(i, j) * (1.0 - ux) + s(i1, j) * ux) * (1.0 - uy) + (s(i, j1) * (1.0 - ux) + s(i1, j1) * ux) * uy)
    }
}
