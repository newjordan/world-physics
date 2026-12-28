//! Tarboton 1997's triangular facets: the direction water (and debris) goes over a raster surface as ONE continuous angle, not one of
//! eight.
//!
//! At every node the eight triangles it makes with its neighbours (a cardinal neighbour `e1` and the diagonal neighbour `e2` that
//! touches it) each have a steepest descent, `s1 = (e0 - e1) / d1`, `s2 = (e1 - e2) / d2`, direction `psi = atan(s2 / s1)` from the
//! cardinal edge toward the diagonal one, magnitude `sqrt(s1^2 + s2^2)`; where `psi` falls outside the triangle's 0 to 45 deg the
//! steepest is along the nearer edge (Tarboton 1997 Eq. 1-5 and Table 1: `source notes: flow-routing.md`). The node's direction
//! is the steepest of the eight; the flow of the node is shared between the two neighbours that edge pair names, in proportion to
//! how close the angle is to each (`p_e1 = (45 deg - psi) / 45 deg`, `p_e2 = psi / 45 deg`), so a slope that runs at 17 deg to a grid
//! row sends 62 % to the row's neighbour and 38 % to the diagonal one, and a slope along the grid sends all of it one way (D8 and
//! D-infinity agree there). The gradient it reports is the surface's true steepest gradient (not the steepest of eight neighbour
//! differences, which reads a diagonal slope up to 8 % low).
//!
//! Both neighbours of a share are strictly lower than the node (an interior angle needs `s1 > 0` and `s2 > 0`; an edge angle needs its
//! edge to fall), so any order of falling height is a valid order of flow: every receiver comes before its donors.

use std::f64::consts::{FRAC_PI_4, SQRT_2};

/// The eight facets: the cardinal neighbour and the diagonal one beside it, as (di, dj) offsets.
pub const FACETS: [((i64, i64), (i64, i64)); 8] = [
    ((1, 0), (1, 1)),
    ((1, 0), (1, -1)),
    ((0, 1), (1, 1)),
    ((0, 1), (-1, 1)),
    ((-1, 0), (-1, 1)),
    ((-1, 0), (-1, -1)),
    ((0, -1), (1, -1)),
    ((0, -1), (-1, -1)),
];

/// The steepest descent from a node.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Facet {
    /// The gradient (rise over run, positive downward) and the two slope components of the facet it is on.
    pub s: f64,
    pub s1: f64,
    pub s2: f64,
    /// The neighbours the flow is shared between (cardinal first, diagonal second) and their shares (sum one; the second is 0
    /// where the flow lies along the cardinal edge).
    pub a: usize,
    pub b: usize,
    pub wa: f64,
    pub wb: f64,
    /// The angle from the cardinal edge toward the diagonal one, rad, 0 to pi/4 (where the flow lies exactly along an edge, 0 or
    /// pi/4), and whether it was clamped to an edge.
    pub psi: f64,
    pub edge: bool,
}

impl Facet {
    /// The fall of the node (m) that brings its gradient down to `sc`: for a slope inside a facet the cardinal slope `s1` falls
    /// to `sqrt(sc^2 - s2^2)`; along an edge the slope along it falls to `sc`.
    pub fn cut_to(&self, sc: f64, dx: f64) -> f64 {
        if self.s <= sc {
            return 0.0;
        }
        if self.edge {
            let l = if self.wb >= 1.0 { SQRT_2 } else { 1.0 };
            return (self.s - sc) * l * dx;
        }
        let rest = (sc * sc - self.s2 * self.s2).max(0.0).sqrt();
        ((self.s1 - rest) * dx).max(0.0)
    }
}

/// The steepest facet of node `(i, j)` of a raster `z` (`nx` by `ny`, spacing `dx`), or `None` where nothing falls (a pit, a
/// flat). Facets that need a node outside the raster are not used.
pub fn steepest(z: &[f64], nx: usize, ny: usize, dx: f64, i: usize, j: usize) -> Option<Facet> {
    steepest_by(|k| z[k], nx, ny, dx, i, j)
}

/// `steepest` over heights given node by node (EROSION v5's run-out reads the ground with the debris it has laid on it).
#[inline]
pub fn steepest_by(z: impl Fn(usize) -> f64, nx: usize, ny: usize, dx: f64, i: usize, j: usize) -> Option<Facet> {
    let (nxi, nyi) = (nx as i64, ny as i64);
    let (ii, jj) = (i as i64, j as i64);
    let k = j * nx + i;
    let e0 = z(k);
    let mut best: Option<Facet> = None;
    for &((ci, cj), (di, dj)) in &FACETS {
        let (ai, aj, bi, bj) = (ii + ci, jj + cj, ii + di, jj + dj);
        if ai < 0 || aj < 0 || ai >= nxi || aj >= nyi || bi < 0 || bj < 0 || bi >= nxi || bj >= nyi {
            continue;
        }
        let (a, b) = ((aj * nxi + ai) as usize, (bj * nxi + bi) as usize);
        let (e1, e2) = (z(a), z(b));
        let s1 = (e0 - e1) / dx;
        let s2 = (e1 - e2) / dx;
        let mut psi = s2.atan2(s1);
        let (s, edge) = if psi < 0.0 {
            psi = 0.0;
            (s1, true)
        } else if psi > FRAC_PI_4 {
            psi = FRAC_PI_4;
            ((e0 - e2) / (SQRT_2 * dx), true)
        } else {
            (s1.hypot(s2), false)
        };
        if s <= 0.0 {
            continue;
        }
        if best.is_none_or(|f| s > f.s) {
            let wb = psi / FRAC_PI_4;
            best = Some(Facet { s, s1, s2, a, b, wa: 1.0 - wb, wb, psi, edge });
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plane_along_the_grid_goes_one_way_and_at_17_deg_shares_62_38() {
        let (n, dx) = (5usize, 10.0);
        // the plane falls toward +x: all of it to the east neighbour
        let z: Vec<f64> = (0..n * n).map(|k| 100.0 - 0.3 * dx * (k % n) as f64).collect();
        let f = steepest(&z, n, n, dx, 2, 2).unwrap();
        assert!((f.s - 0.3).abs() < 1e-12 && f.wa > 0.999_999 && f.wb < 1e-9, "{f:?}");
        // the plane falls 17 deg off +x (toward +y): 17/45 of the flow goes to the diagonal neighbour
        let g: f64 = 0.3;
        let a = 17.0f64.to_radians();
        let z: Vec<f64> = (0..n * n).map(|k| 100.0 - g * dx * ((k % n) as f64 * a.cos() + (k / n) as f64 * a.sin())).collect();
        let f = steepest(&z, n, n, dx, 2, 2).unwrap();
        assert!((f.s - g).abs() < 1e-9, "the true gradient {}", f.s);
        assert!((f.wb - 17.0 / 45.0).abs() < 1e-9 && (f.wa - 28.0 / 45.0).abs() < 1e-9, "shares {} {}", f.wa, f.wb);
    }
}
