//! ONE GROUND (`Settings::one_ground`, off by default): the realm's last grounds lifted and lowered by the mantle's flow (DYNAMIC TOPOGRAPHY) toward
//! the sealed settings' 1 km map (`settings::Settings::cells`, `Cell::height`), the ground the voxels and the player stand on, as far as a sourced
//! dynamic topography reaches, and no further. A child module of `realm` (it reads the realm's own fields); `ground_next` calls it.
//!
//! WHY. The realm makes its own end ground from its columns' isostasy (THE GROUND), a separate history from the settings' geology: over seed 22
//! the two differ by 596 m rms on the cells land in both, and land and sea agree on only 65 % of the cells (GROUND AGREEMENT,
//! `target/planet-cache/ground1/stats-before.txt`). The settings are sealed: the realm moves, by physics only.
//!
//! WHAT MOVES IT (v2, 12-03; v1 moved every column by a free offset of its reference and pasted the settings' sub-column relief on the map: not
//! physics, retired). On Earth the surface departs from the isostasy of its crust and lithosphere by DYNAMIC TOPOGRAPHY: the mantle's flow
//! pushes the plate up over upwellings and pulls it down over downwellings ([D19]: "Most is isostatic, controlled by thickness and density
//! variations within the crust and lithosphere, but a substantial proportion arises from forces exerted by underlying mantle convection").
//! Sources quoted in `source notes: one-ground-v2.md`:
//!  * THE FIELD is a normal stress on the plate's base, kept as `Realm::steer_m` (m: the stress over `rho_m g`, what it lifts a dry column by under
//!    local isostasy), and laid in the isostasy as a load (`GroundCol::dm_dyn_kg_m2 = -rho_m F`): the realm's own plate (`flex::Plate`'s weights)
//!    carries it, so the plate filters it (T&S 3.117, flexure.md B4) and a sea column rises by `rho_m / (rho_m - rho_w)` of it as its water
//!    goes (the sea's own response). It is NOT rock: no mole enters the book, a column's crust and beds are its history's (a sea floor lifted
//!    stays an oceanic column), and the field is booked per steered ground as what it did (`SteerRow::realized_m`): the mantle-flow term
//!    that stands beside GDH1 on a sea floor ([HW14]: residual depth is the departure from the age-depth curve).
//!  * ITS SHAPE. Observed dynamic topography has its shortest wavelengths at ~10^3 km ([H16] "typical peak amplitudes of ±1 km and wavelengths
//!    of approximately 10 3 km"; [D19] power falls tenfold by ~10^3 km): `DT_LAMBDA_MIN_M`. The window is 240 x 176 km, a fifth of that, so over
//!    it the field is a quadratic surface (judgment: a band-limited field's Taylor polynomial over a window this much shorter than its
//!    wavelength), held to Bernstein's bounds of a field band-limited at `k = 2 pi / lambda_min`: |grad F| <= k A, |second derivatives| <= k^2 A.
//!  * ITS SIZE. [H16]'s observed peak, ±1 km water-loaded (`DT_AMP_WL_M`): the same stress lifts a dry surface by `(rho_m - rho_w) / rho_m` of it,
//!    so |F| <= A = 1000 (rho_m - rho_w) / rho_m. Its RATE: Hollyday et al. 2024's "> 100 m Myr-1" (`DT_RATE_MAX_MM_YR`): the field's change at
//!    a steered ground is scaled down whole (it stays smooth) if any column's realized change over the epoch would pass it.
//!  * WHEN. The last `Settings::one_ground_epochs` grounds (default 1, the end ground, picked on seed 22 at N = 32: the columns' end miss rms
//!    1199 m against 1382 m with 2 grounds, 1250 m with 3 and 1325 m off; with 2 the last epoch played on a ground moved toward a target its
//!    own change then left). The epochs before keep their own physics; the last epoch's ground water (solved on the end ground) stands on it. At a steered ground the physics' own ground is solved first (with the field so
//!    far: the free ground); the field is then moved toward the share `1 / j` of the miss (`j` the steered grounds left counting this one: of
//!    the histories that end on the target the least sum of squared rates, re-solved every epoch), the move being the weighted least-squares
//!    quadratic field (weights: what a unit of field lifts each column, 1 dry, `rho_m / (rho_m - rho_w)` wet) held to the bounds above.
//!  * THE TARGET of a column is the settings' height at the column's own cell; a settings sea cell stands at most at the sea's 0.
//!  * WHAT IT DOES NOT REACH is reported, never forced: the miss left at the end (`SteerRow::left_rms_m`, `one_ground_fit`). A target more than a
//!    ±1 km field of 10^3 km wavelength allows (the NE plateau's +2 to +3 km over the realm's sea floor is a plume swell's height: TS02 p.28
//!    "widths of about 1000 km and anomalous elevations of up to 3 km") stays the realm's own: MANTLE PLUMES' to cause.
//!  * WITH ONE HISTORY (`Settings::globe`). Independent switches: the globe's hold of the continental mean is solved first, on the ground less the
//!    field (the hold measures the continental columns' mean less `steer_m`); the field then moves the columns from there.
//!
//! [H16] Hoggard, White & Al-Attar 2016, Nature Geoscience 9, 456-463. [D19] Davies et al. 2019, Nature Geoscience 12, 845-850. [HW14] Hoggard &
//! White 2014, EGU2014-16088.

use super::*;

/// [H16]: the observed peak amplitude of dynamic topography, water-loaded, m ("typical peak amplitudes of ±1 km").
pub const DT_AMP_WL_M: f64 = 1000.0;
/// [H16], [D19]: the shortest wavelength observed dynamic topography carries, m ("wavelengths of approximately 10 3 km").
pub const DT_LAMBDA_MIN_M: f64 = 1.0e6;
/// Hollyday et al. 2024 (one-ground.md 1): the fastest change of dynamic topography, mm/yr ("> 100 m Myr-1").
pub const DT_RATE_MAX_MM_YR: f64 = 0.1;

/// The sealed settings' end ground the realm is steered to (`World::ground_target`): per map cell, the height over the sea (m, a settings sea
/// cell at most 0) and whether the settings hold sea there (`Water::Sea`).
#[derive(Clone, Debug, PartialEq)]
pub struct GroundTarget {
    pub height: Vec<i16>,
    pub sea: Vec<bool>,
}

impl GroundTarget {
    /// The settings' 1 km map as the realm's target.
    pub fn of_settings(s: &crate::world::settings::Settings) -> GroundTarget {
        use crate::world::geology::Water;
        let height = s.cells.iter().map(|c| if c.water == Water::Sea { c.height.min(0) } else { c.height }).collect();
        let sea = s.cells.iter().map(|c| c.water == Water::Sea).collect();
        GroundTarget { height, sea }
    }
}

/// The bounds of the field (`steer_m`, m of mantle): the amplitude, the gradient (1) and the second derivatives (1/m) Bernstein allows a
/// field band-limited at `DT_LAMBDA_MIN_M` of that amplitude, at mantle density `rho_m`.
pub fn dt_bounds(rho_m: f64) -> (f64, f64, f64) {
    let a = DT_AMP_WL_M * (rho_m - RHO_SEA) / rho_m;
    let k = 2.0 * std::f64::consts::PI / DT_LAMBDA_MIN_M;
    (a, k * a, k * k * a)
}

/// A quadratic field over the window: `c[0] + c[1] x + c[2] y + c[3] x^2 + c[4] x y + c[5] y^2`, x and y in m from the window's centre.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Quad {
    pub c: [f64; 6],
}

impl Quad {
    fn basis(x: f64, y: f64) -> [f64; 6] {
        [1.0, x, y, x * x, x * y, y * y]
    }
    pub fn at(&self, x: f64, y: f64) -> f64 {
        Self::basis(x, y).iter().zip(&self.c).map(|(b, c)| b * c).sum()
    }
    /// The largest |gradient| over the rectangle |x| <= hx, |y| <= hy (convex in x, y: at a corner).
    pub fn grad_max(&self, hx: f64, hy: f64) -> f64 {
        let c = &self.c;
        let mut m = 0.0f64;
        for (x, y) in [(-hx, -hy), (-hx, hy), (hx, -hy), (hx, hy)] {
            let gx = c[1] + 2.0 * c[3] * x + c[4] * y;
            let gy = c[2] + c[4] * x + 2.0 * c[5] * y;
            m = m.max((gx * gx + gy * gy).sqrt());
        }
        m
    }
    /// The spectral norm of the (constant) second-derivative matrix.
    pub fn curv(&self) -> f64 {
        let (a, b, d) = (2.0 * self.c[3], self.c[4], 2.0 * self.c[5]);
        let m = 0.5 * (a + d);
        let r = (0.25 * (a - d) * (a - d) + b * b).sqrt();
        (m + r).abs().max((m - r).abs())
    }
}

/// Weighted least squares of `v` on the quadratic's terms `free` (the others held at `q`'s), over the points `(x, y)` with weights `w`.
fn quad_fit(pts: &[(f64, f64)], v: &[f64], w: &[f64], q: Quad, free: &[usize]) -> Quad {
    let k = free.len();
    let mut a = vec![vec![0.0f64; k]; k];
    let mut b = vec![0.0f64; k];
    for (i, &(x, y)) in pts.iter().enumerate() {
        let bs = Quad::basis(x, y);
        let held: f64 = (0..6).filter(|j| !free.contains(j)).map(|j| bs[j] * q.c[j]).sum();
        let r = v[i] - held;
        for p in 0..k {
            b[p] += w[i] * bs[free[p]] * r;
            for s in 0..k {
                a[p][s] += w[i] * bs[free[p]] * bs[free[s]];
            }
        }
    }
    // Gauss-Jordan with partial pivoting (6 x 6 at most); a singular direction keeps 0
    let mut x = vec![0.0f64; k];
    let mut m: Vec<Vec<f64>> = (0..k).map(|p| a[p].iter().copied().chain(std::iter::once(b[p])).collect()).collect();
    for col in 0..k {
        let piv = (col..k).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs())).unwrap();
        if m[piv][col].abs() < 1.0e-30 {
            continue;
        }
        m.swap(col, piv);
        let p = m[col][col];
        for e in col..=k {
            m[col][e] /= p;
        }
        for r in 0..k {
            if r != col && m[r][col] != 0.0 {
                let f = m[r][col];
                for e in col..=k {
                    m[r][e] -= f * m[col][e];
                }
            }
        }
    }
    for p in 0..k {
        x[p] = if m[p][p].abs() > 0.5 { m[p][k] } else { 0.0 };
    }
    let mut out = q;
    for (p, &j) in free.iter().enumerate() {
        out.c[j] = x[p];
    }
    out
}

/// The field nearest (weighted least squares) to `want` that the sources allow: a quadratic with second derivatives under `curv_max`, gradient
/// under `grad_max` over the window (half sides `hx`, `hy`) and |value| under `amp` at the points and the window's corners. The bounds are met
/// in that order, each by scaling the terms it limits and refitting the lower ones. Returns the field and which bounds held it back
/// (curvature, gradient, amplitude).
pub fn dt_project(pts: &[(f64, f64)], want: &[f64], w: &[f64], hx: f64, hy: f64, (amp, grad_max, curv_max): (f64, f64, f64)) -> (Quad, [bool; 3]) {
    let mut hit = [false; 3];
    let mut q = quad_fit(pts, want, w, Quad::default(), &[0, 1, 2, 3, 4, 5]);
    let cv = q.curv();
    if cv > curv_max {
        hit[0] = true;
        let s = curv_max / cv;
        for j in 3..6 {
            q.c[j] *= s;
        }
        q = quad_fit(pts, want, w, q, &[0, 1, 2]);
    }
    let g = q.grad_max(hx, hy);
    if g > grad_max {
        hit[1] = true;
        let s = grad_max / g;
        for j in 1..6 {
            q.c[j] *= s;
        }
        q = quad_fit(pts, want, w, q, &[0]);
    }
    let corners = [(-hx, -hy), (-hx, hy), (hx, -hy), (hx, hy)];
    let range = |q: &Quad| pts.iter().chain(corners.iter()).map(|&(x, y)| q.at(x, y)).fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(v), hi.max(v)));
    let (lo, hi) = range(&q);
    if hi - lo > 2.0 * amp {
        hit[2] = true;
        let s = 2.0 * amp / (hi - lo);
        for j in 1..6 {
            q.c[j] *= s;
        }
    }
    let (lo, hi) = range(&q);
    if hi > amp || lo < -amp {
        hit[2] = true;
        q.c[0] -= if hi > amp { hi - amp } else { lo + amp };
    }
    (q, hit)
}

/// What the mantle's flow did at one steered ground.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SteerRow {
    /// The ground's index (`Realm::height`'s: `EPOCHS` is the end of the history) and the share of the miss it was to close (`1 / j`).
    pub t: usize,
    pub share: f64,
    /// The free ground (the physics with the field so far) against the target, over the columns: rms and largest miss, m.
    pub miss_rms_m: f64,
    pub miss_max_m: f64,
    /// The field after this ground (`steer_m`, m of mantle): its quadratic, its least and greatest value over the columns, its largest gradient
    /// and second derivative over the window, and the bounds it is held to (amplitude m, gradient, 1/m); which bounds held it back
    /// (curvature, gradient, amplitude) and whether the rate did.
    pub field: Quad,
    pub field_min_m: f64,
    pub field_max_m: f64,
    pub grad: f64,
    pub curv: f64,
    pub bounds: (f64, f64, f64),
    pub held: [bool; 3],
    pub rate_held: bool,
    /// THE MANTLE-FLOW TERM of every column: what the field lifts it by at this ground, m (the ground with the field less the same ground
    /// without it, at the ground's sea level; a sea column's water answers in it). Not rock: the book does not carry it.
    pub realized_m: Vec<f64>,
    /// Its largest |value|, m, against `DT_AMP_WL_M`.
    pub realized_max_m: f64,
    /// The realized term's change at this ground, as rates over the epoch, mm/yr: median, 90th percentile, largest; columns over the rate bound.
    pub rate_p50_mm_yr: f64,
    pub rate_p90_mm_yr: f64,
    pub rate_max_mm_yr: f64,
    pub over_rate: usize,
    /// The roughness of the realized change: rms of the difference between neighbouring columns' changes (4-neighbours), m.
    pub step_rough_m: f64,
    /// After the move: the columns' miss of the share they were to reach and of the whole target: rms and largest, m.
    pub left_share_rms_m: f64,
    pub left_rms_m: f64,
    pub left_max_m: f64,
}

impl Realm {
    /// Whether the realm is steered to the settings' ground (the flag on, a target given, the realm making its own ground).
    pub fn steer_on(&self) -> bool {
        self.set.one_ground && self.set.physics() && self.world.ground_target.is_some()
    }

    /// At ground `t_next`: the share of the miss it is to close, `None` if not steered.
    pub fn steer_share(&self, t_next: usize) -> Option<f64> {
        if !self.steer_on() {
            return None;
        }
        let k = self.set.one_ground_epochs.clamp(1, EPOCHS);
        let g0 = EPOCHS + 1 - k;
        if t_next < g0 || t_next > EPOCHS {
            return None;
        }
        Some(1.0 / (EPOCHS - t_next + 1) as f64)
    }

    /// The target of every column (m over the sea): the settings' height at its cell.
    pub fn steer_target(&self) -> Vec<f64> {
        let tg = self.world.ground_target.as_ref().expect("a target");
        self.cols.iter().map(|c| f64::from(tg.height[c.cell])).collect()
    }

    /// The columns' places from the window's centre, m, and the window's half sides, m.
    fn steer_points(&self) -> (Vec<(f64, f64)>, f64, f64) {
        let (hx, hy) = (f64::from(W) * 500.0, f64::from(H) * 500.0);
        let pts = self.cols.iter().map(|c| ((f64::from(c.at.0) + 0.5) * 1000.0 - hx, (f64::from(c.at.1) + 0.5) * 1000.0 - hy)).collect();
        (pts, hx, hy)
    }

    /// Steer ground `t_next` (called by `ground_next` once the physics' own ground of the epoch is solved, with the inputs it was solved from, the
    /// field so far laid in them): move the field, solve the ground again, book what the field does. `ground`, `d` and `sea` are the pass's,
    /// updated in place; `sea_add` is the globe's sea change (0 without it).
    pub(super) fn steer_ground(&mut self, t_next: usize, inputs: &mut [GroundCol], gset: GroundSet, sea_add: f64, ground: &mut Ground, d: &mut Vec<f32>, sea: &mut f64) {
        let Some(share) = self.steer_share(t_next) else { return };
        // a ground made again (a test that changes a pile after the history asks `ground_next` for the same time once more): the mantle's flow at
        // that time is what it was, already laid in `inputs`; it is not moved again
        if self.steer_rows.iter().any(|r| r.t == t_next) {
            return;
        }
        let n = self.cols.len();
        let rho_m = gset.rho_m;
        let tgt = self.steer_target();
        let miss_free: Vec<f64> = (0..n).map(|c| tgt[c] + *sea - ground.z_m[c]).collect();
        // what a metre of field lifts a column by: 1 dry, rho_m / (rho_m - rho_w) where the water over it answers (wet now and wet wanted)
        let wet = rho_m / (rho_m - RHO_SEA);
        let lift: Vec<f64> = (0..n).map(|c| if ground.z_m[c] < *sea && tgt[c] + *sea - (1.0 - share) * miss_free[c] < *sea { wet } else { 1.0 }).collect();
        let before = self.steer_m.clone();
        let weights: Vec<f64> = lift.iter().map(|l| l * l).collect();
        let (pts, hx, hy) = self.steer_points();
        let bounds = dt_bounds(rho_m);
        let yrs = self.set.epoch_years;
        let allowed = DT_RATE_MAX_MM_YR * 1.0e-3 * yrs;
        // what this ground is to reach, over the sea: the free ground's height and the share of its miss
        let want_rel: Vec<f64> = (0..n).map(|c| ground.z_m[c] - *sea + share * miss_free[c]).collect();
        // ROUNDS: the window's sea answers the field (a lifted sea floor displaces the window's water and the sea rises over every column:
        // `sea_for` keeps the window's volume), so the field is fitted to the heights over the sea the ground then has: each round moves the
        // field by the miss left over the lift, projects it on the sources' fields, lays it and solves the ground and the sea again; the round
        // with the least weighted miss is kept (judgment: 8 rounds at most, stopping when the field moves under 0.5 m)
        let state0 = (ground.clone(), d.clone(), *sea);
        // (the field left as it was is a candidate too: the move is kept only where it brings this ground nearer)
        let score0: f64 = (0..n).map(|c| weights[c] * ((want_rel[c] - (ground.z_m[c] - *sea)) / lift[c]).powi(2)).sum();
        let q_before = self.steer_rows.last().map_or(Quad::default(), |r| r.field);
        let mut best: Option<(f64, Vec<f64>, Quad, [bool; 3], bool, Ground, Vec<f32>, f64)> = Some((score0, before.clone(), q_before, [false; 3], false, state0.0.clone(), state0.1.clone(), state0.2));
        let mut field = before.clone();
        for _round in 0..8 {
            let want: Vec<f64> = (0..n).map(|c| field[c] + (want_rel[c] - (ground.z_m[c] - *sea)) / lift[c]).collect();
            let (q, held) = dt_project(&pts, &want, &weights, hx, hy, bounds);
            let mut next: Vec<f64> = pts.iter().map(|&(x, y)| q.at(x, y)).collect();
            // the rate: the change at this ground, scaled down whole where a column's would pass the bound (as a dry column's: the wet
            // columns' lift is answered in the realized rates below)
            let step_max = (0..n).map(|c| ((next[c] - before[c]) * lift[c]).abs()).fold(0.0, f64::max);
            let rate_held = step_max > allowed;
            let mut qq = q;
            if rate_held {
                let sc = allowed / step_max;
                for c in 0..n {
                    next[c] = before[c] + sc * (next[c] - before[c]);
                }
                // (the field stays the quadratic: the old one plus the scaled change, fitted exactly at the points)
                qq = quad_fit(&pts, &next, &vec![1.0; n], Quad::default(), &[0, 1, 2, 3, 4, 5]);
            }
            let moved = (0..n).map(|c| (next[c] - field[c]).abs()).fold(0.0, f64::max);
            field = next;
            // lay it and solve the ground again (the sea moves with the map)
            for c in 0..n {
                inputs[c].dm_dyn_kg_m2 = -rho_m * field[c];
            }
            *sea = state0.2;
            for _ in 0..2 {
                *ground = isostasy(inputs, &GroundSet { sea_m: *sea, ..gset });
                *d = self.datum_map(&ground.z_m);
                *sea = self.sea_for(d) + sea_add;
            }
            let score: f64 = (0..n).map(|c| weights[c] * ((want_rel[c] - (ground.z_m[c] - *sea)) / lift[c]).powi(2)).sum();
            if best.as_ref().is_none_or(|b| score < b.0) {
                best = Some((score, field.clone(), qq, held, rate_held, ground.clone(), d.clone(), *sea));
            }
            if moved < 0.5 {
                break;
            }
        }
        let (_, field, qq, held, rate_held, g_best, d_best, sea_best) = best.expect("a round");
        for c in 0..n {
            inputs[c].dm_dyn_kg_m2 = -rho_m * field[c];
        }
        *ground = g_best;
        *d = d_best;
        *sea = sea_best;
        self.steer_m = field.clone();
        // the mantle-flow term: the same ground without the field, at the same sea level
        let mut bare: Vec<GroundCol> = inputs.to_vec();
        for g in bare.iter_mut() {
            g.dm_dyn_kg_m2 = 0.0;
        }
        let without = isostasy(&bare, &GroundSet { sea_m: *sea, ..gset });
        let realized: Vec<f64> = (0..n).map(|c| ground.z_m[c] - without.z_m[c]).collect();
        let prev: Vec<f64> = self.steer_rows.last().map_or(vec![0.0; n], |r| r.realized_m.clone());
        let step: Vec<f64> = (0..n).map(|c| realized[c] - prev[c]).collect();
        let mut rates: Vec<f64> = step.iter().map(|s| (s / yrs * 1000.0).abs()).collect();
        rates.sort_by(f64::total_cmp);
        let pct = |q: f64| rates.get(((rates.len() as f64 - 1.0) * q).round() as usize).copied().unwrap_or(0.0);
        let nx = (W / self.set.grid_n.max(1)) as usize;
        let (mut rough, mut pairs) = (0.0f64, 0usize);
        for c in 0..n {
            if (c % nx) + 1 < nx && c + 1 < n {
                rough += (step[c] - step[c + 1]).powi(2);
                pairs += 1;
            }
            if c + nx < n {
                rough += (step[c] - step[c + nx]).powi(2);
                pairs += 1;
            }
        }
        let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len().max(1) as f64).sqrt();
        let left: Vec<f64> = (0..n).map(|c| tgt[c] + *sea - ground.z_m[c]).collect();
        let left_share: Vec<f64> = (0..n).map(|c| left[c] - (1.0 - share) * miss_free[c]).collect();
        self.steer_rows.push(SteerRow {
            t: t_next,
            share,
            miss_rms_m: rms(&miss_free),
            miss_max_m: miss_free.iter().fold(0.0, |a: f64, m| a.max(m.abs())),
            field: qq,
            field_min_m: field.iter().copied().fold(f64::MAX, f64::min),
            field_max_m: field.iter().copied().fold(f64::MIN, f64::max),
            grad: qq.grad_max(hx, hy),
            curv: qq.curv(),
            bounds,
            held,
            rate_held,
            realized_max_m: realized.iter().fold(0.0, |a: f64, m| a.max(m.abs())),
            realized_m: realized,
            rate_p50_mm_yr: pct(0.5),
            rate_p90_mm_yr: pct(0.9),
            rate_max_mm_yr: pct(1.0),
            over_rate: rates.iter().filter(|&&r| r > DT_RATE_MAX_MM_YR + 1.0e-12).count(),
            step_rough_m: (rough / pairs.max(1) as f64).sqrt(),
            left_share_rms_m: rms(&left_share),
            left_rms_m: rms(&left),
            left_max_m: left.iter().fold(0.0, |a: f64, m| a.max(m.abs())),
        });
    }

    /// The mantle-flow term of column `c` at ground `t` (m; 0 at a ground the field did not act on).
    pub fn dyn_at(&self, t: usize, c: usize) -> f64 {
        self.steer_rows.iter().find(|r| r.t == t).map_or(0.0, |r| r.realized_m[c])
    }

    /// The END ground against the settings' (`World::ground_target`), over every cell of the map: (cells whose land and sea agree, the cells,
    /// rms of height less target over all cells, rms over the cells land in both, largest |difference|), `None` without a target or an end ground.
    pub fn one_ground_fit(&self) -> Option<(usize, usize, f64, f64, f64)> {
        let tg = self.world.ground_target.as_ref()?;
        let h = self.height.get(EPOCHS)?;
        let n = h.len();
        let (mut agree, mut s_all, mut s_land, mut n_land, mut worst) = (0usize, 0.0f64, 0.0f64, 0usize, 0.0f64);
        for i in 0..n {
            let land_r = h[i] > 0;
            agree += usize::from(land_r == !tg.sea[i]);
            let dz = f64::from(h[i]) - f64::from(tg.height[i]);
            s_all += dz * dz;
            worst = worst.max(dz.abs());
            if land_r && !tg.sea[i] {
                s_land += dz * dz;
                n_land += 1;
            }
        }
        Some((agree, n, (s_all / n as f64).sqrt(), (s_land / n_land.max(1) as f64).sqrt(), worst))
    }
}

// ---------------------------------------------------------------------------------------------------------------------------------------
// THE GLOBE'S CRUST (ONE GROUND v3, 12-04; `Settings::globe_crust`, off by default)
// ---------------------------------------------------------------------------------------------------------------------------------------
//
// WHY. The realm's crust kind is the old geology's: seven seeded plates (`geology/plates.rs` `Tectonics::raise`, a heart and six round it, one
// or two of them sea floor by the cosmos's `Given::oceans`), one kind per plate for all 24 epochs (`World::plate_crust`, `Column::crust`).
// The globe that chose the realm (`voxel_planet::realm_cell`) is a separate history and the realm never read its crust: ONE HISTORY
// (`realm_globe.rs`) takes from it which seams run, the rates, the sea and the continental mean, and keeps "the map's seams ... the old
// geology's geometry" and its kinds. Seed 22: the old geology's plate 6 (seeded at (215, 43)) is sea floor and covers the NE quarter, with a
// diverging seam to the craton (plate 0) that is a ridge in all 24 epochs (with ONE HISTORY off); its floor turns over each epoch and stands
// at GDH1's young depth (~-2,400 m). The globe, followed in the realm's own frame (the realm's parcel's place, the frame turned with the
// plate it rides, exact: `GlobeCrust::live`), has CONTINENT under the whole NE quarter at all 25 grounds, and under the whole footprint
// at the present (four cells: the realm's own parcel 23.3 km thick, stretched beta 2.13, 16 m; its west 26.8 km, 536 m; the two north 46
// and 44 km, 2,487 and 2,053 m). Not a projection, not a sampled boundary: the realm's kinds are another layout's.
//
// WHAT CHANGES (switch on). Before the realm's world is made (`World::of_seed`) the old geology's plates take the globe's kind:
//  * each plate is continental (`Crust::Terrane` if it was sea floor; a craton or terrane keeps its own) where the globe's PRESENT crust is
//    continental over most of the plate's cells on the map, else sea floor (`GlobeCrust::kind_now`, area majority on the record's raster).
//    The stated rule: the globe's cell (171 km at n = 64) is the map's size, so it says the kind; the old geology's plate boundaries,
//    1 km lines, say where within the map a kind changes (the refinement). The present's kind, because the realm's columns keep one kind for
//    the history in a frame fixed to the continents (THE FLOOR) and its end ground is the one the settings and the globe give;
//  * the seams' downgoing plate is the old geology's own rule again (`plates.rs`: at a converging seam the sea-floor plate goes under, two
//    lands collide), so a plate made continent has no ridge strip, no trench, no turnover and no arc over it; it is shortened at a converging
//    seam as THE OROGEN does any continent;
//  * THE GLOBE'S THICKNESS: the globe's cell (171 km) is the map's size, so it gives the ground's mean over it (ONE HISTORY's rule, there one
//    number for the window) and the realm the relief within. Here the globe's continental cells under the map (each cell's own height
//    against its sea: its isostasy of its own crust column, its thickening, its rifting and the rift's heat, its erosion) are read at the
//    window's scale, their least-squares quadratic over the map (`window_quad`; the window is narrower than a cell, so that is what the globe
//    resolves over it), at every ground: the start ground's continental cells stand at it plus the old map's relief within it (the old map
//    less its own quadratic; a plate made continent, which was sea floor in the old map, has none), and at every later ground
//    (`Realm::hold_globe_crust`, which replaces ONE HISTORY's scalar hold) each continental column's reference moves by the globe's
//    quadratic less the realm's ground's, solved with the sea (up to 6 rounds, to 0.5 m). No rock moves: the crust the realm does not carry
//    stands as the globe's, as under ONE HISTORY. A plate made sea floor starts at GDH1's depth for `Settings::ocean_age_myr`.
//    Seed 22: the realm's own parcel's cell rifts at -56 Myr (beta 2.13, 52.6 -> 23.3 km) and stands at 16 m today, the cells north of it at
//    2,053 and 2,487 m, west 536 m: the NE corner of the map lies across the first two.
// The rest is the realm's own physics, unchanged: the columns' books are laid as every column of their kind (exact), the old geology's later
// maps (`World::above[t > 0]`) stay the comparison they were. NOT IN IT: the globe's crust changes kind under the footprint over the history
// (seed 22: sea floor in the SW and S in grounds 0-12 and 20, closed by the present): a realm column keeps one kind (no rifting of a
// continental column, no accretion of a sea-floor one); the realm's hot spot (the old geology's, in the NE) keeps its sea-floor shield shape.

/// The record's raster step, km: the globe's cell is 171 km at n = 64, so an 8 km raster resolves every cell edge to a raster step.
pub const CRUST_STEP_KM: i32 = 8;
/// The record's raster: points at `CRUST_STEP_KM * i + CRUST_STEP_KM / 2` km east and south of the map's NW corner.
pub const CRUST_GW: usize = (W / CRUST_STEP_KM) as usize;
pub const CRUST_GH: usize = (H / CRUST_STEP_KM) as usize;

/// The kept records of the globe's crust under the realm: (seed, n, text).
const CRUST_KEPT: [(u32, usize, &str); 1] = [(22, 64, include_str!("realm_ground/seed22-n64-crust.txt"))];

/// The globe's crust under the realm's footprint, in the realm's own frame, at the 25 grounds (the start and each epoch's end).
#[derive(Clone, Debug, PartialEq)]
pub struct GlobeCrust {
    pub seed: u32,
    pub n: usize,
    pub parcel: u32,
    pub version: u32,
    pub digest: u64,
    /// The carried frame's turn from east at the start, degrees (diagnostics).
    pub turn_deg: f64,
    /// Per ground, per raster point (row-major, `CRUST_GW` x `CRUST_GH`): 1 continent, 0 sea floor.
    pub kind: Vec<Vec<u8>>,
    /// Per ground, per raster point: the globe's height there against its sea (the cell's), m.
    pub height_m: Vec<Vec<f64>>,
    /// Per ground, per raster point: the continental crust's thickness of the cell's parcel, m (0 on sea floor).
    pub thick_m: Vec<Vec<f64>>,
    /// Per ground, per raster point: the globe's continental height (the section's doc), m; NaN where no continental cell is near.
    pub cont_h_m: Vec<Vec<f64>>,
}

impl GlobeCrust {
    /// `kept`, parsed once per process.
    pub fn kept_ref(seed: u32) -> Option<&'static GlobeCrust> {
        static K: std::sync::OnceLock<Vec<(u32, Option<GlobeCrust>)>> = std::sync::OnceLock::new();
        K.get_or_init(|| CRUST_KEPT.iter().map(|k| (k.0, GlobeCrust::kept(k.0))).collect()).iter().find(|k| k.0 == seed).and_then(|k| k.1.as_ref())
    }

    /// The kept record of a seed, if any (and only if this globe made it: same model version).
    pub fn kept(seed: u32) -> Option<GlobeCrust> {
        CRUST_KEPT.iter().filter(|k| k.0 == seed).find_map(|k| GlobeCrust::parse(k.2)).filter(|g| g.version == crate::world::globe::MODEL_VERSION)
    }

    /// The raster point nearest map cell (x, y).
    pub fn at(x: i32, y: i32) -> usize {
        let i = (x / CRUST_STEP_KM).clamp(0, CRUST_GW as i32 - 1) as usize;
        let j = (y / CRUST_STEP_KM).clamp(0, CRUST_GH as i32 - 1) as usize;
        j * CRUST_GW + i
    }

    /// The globe's kind at the present ground at map cell (x, y): continent?
    pub fn cont_now(&self, x: i32, y: i32) -> bool {
        self.kind.last().is_some_and(|k| k[Self::at(x, y)] == 1)
    }

    /// `cont_h_m` of ground `k` at map cell (x, y), bilinear between the raster points (a NaN point is left out).
    pub fn cont_h_at(&self, k: usize, x: i32, y: i32) -> f64 {
        let s = f64::from(CRUST_STEP_KM);
        let fx = ((f64::from(x) + 0.5) / s - 0.5).clamp(0.0, (CRUST_GW - 1) as f64);
        let fy = ((f64::from(y) + 0.5) / s - 0.5).clamp(0.0, (CRUST_GH - 1) as f64);
        let (i0, j0) = (fx.floor() as usize, fy.floor() as usize);
        let (i1, j1) = ((i0 + 1).min(CRUST_GW - 1), (j0 + 1).min(CRUST_GH - 1));
        let (ax, ay) = (fx - i0 as f64, fy - j0 as f64);
        let (mut num, mut den) = (0.0, 0.0);
        for (i, j, w) in [(i0, j0, (1.0 - ax) * (1.0 - ay)), (i1, j0, ax * (1.0 - ay)), (i0, j1, (1.0 - ax) * ay), (i1, j1, ax * ay)] {
            let v = self.cont_h_m[k][j * CRUST_GW + i];
            if v.is_finite() && w > 0.0 {
                num += w * v;
                den += w;
            }
        }
        if den > 0.0 { num / den } else { f64::NAN }
    }

    /// The globe's height at map cell (x, y) at ground `k` where its crust there is continent (its cell's own height, against its sea), else NaN:
    /// what the window's quadratic of the globe is fitted to (THE GLOBE'S THICKNESS).
    pub fn cell_h_at(&self, k: usize, x: i32, y: i32) -> f64 {
        let r = Self::at(x, y);
        if self.kind[k][r] == 1 { self.height_m[k][r] } else { f64::NAN }
    }

    /// Run the seed's globe on an `n`-cell face, choose the realm's parcel as the planet does, and follow it through the history: at every
    /// ground the globe's crust under the map's raster, in the realm's frame. The frame: the realm's parcel's place, and a point 100 km off
    /// it turned each step about the pole of the plate the parcel rides (rigid, as the globe moves its parcels), the turn at the end taken
    /// so that today's frame is east and north at the parcel (`realm_globe::map_point`'s): the map is fixed to its continent.
    pub fn live(seed: u32, n: usize) -> GlobeCrust {
        use crate::world::globe::{self, Facts, Globe, Kind, V3};
        use crate::world::settings::Settings as WorldSettings;
        use crate::world::voxel_planet::{present_lat_deg, realm_cell};
        // the parcel, chosen on the finished globe (as `Drive::live`)
        let done = Globe::of_seed(seed, n);
        let h_done = done.heights();
        let (_, parcel) = realm_cell(&done, &h_done, &WorldSettings::of(seed), present_lat_deg(seed));
        let digest = done.facts.digest();
        drop(done);
        let mut g = Globe::start(seed, n, Facts::of_seed(seed));
        let r_km = g.facts.radius_m * 1e-3;
        let spacing = g.grid.spacing();
        let t0 = -(EPOCHS as f64) * globe::EPOCH_MYR;
        let sub = |a: V3, b: V3| -> V3 { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] };
        let off = |p: V3, d: V3, km: f64| -> V3 { globe::norm([p[0] + d[0] * km / r_km, p[1] + d[1] * km / r_km, p[2] + d[2] * km / r_km]) };
        let east_of = |p: V3| globe::norm(globe::cross([0.0, 0.0, 1.0], p));
        // per ground: (p, f, kind, h, thick, cont mask) of every grid cell
        struct Snap {
            p: V3,
            f: V3,
            kind: Vec<u8>,
            h: Vec<f64>,
            thick: Vec<f64>,
        }
        let find = |g: &Globe| g.parcels.iter().position(|q| q.id == parcel);
        let mut state: Option<(V3, V3)> = find(&g).map(|i| (g.parcels[i].p, off(g.parcels[i].p, east_of(g.parcels[i].p), 100.0)));
        let mut rot: Option<(V3, f64)> = find(&g).map(|i| (g.plates[g.parcels[i].plate as usize].pole, g.plates[g.parcels[i].plate as usize].omega));
        let mut snaps: Vec<Option<Snap>> = Vec::new();
        g.run_each_mut(|g, dt| {
            state = match (find(g), state, rot) {
                (Some(i), Some((p, f)), Some((pole, om))) => {
                    let (p2, f2) = (globe::rotate(p, pole, om * dt), globe::rotate(f, pole, om * dt));
                    let now = g.parcels[i].p;
                    let d = sub(now, p2);
                    Some((now, globe::norm([f2[0] + d[0], f2[1] + d[1], f2[2] + d[2]])))
                }
                (Some(i), _, _) => Some((g.parcels[i].p, off(g.parcels[i].p, east_of(g.parcels[i].p), 100.0))),
                (None, _, _) => None,
            };
            rot = find(g).map(|i| (g.plates[g.parcels[i].plate as usize].pole, g.plates[g.parcels[i].plate as usize].omega));
            let k = ((g.now - t0) / globe::EPOCH_MYR).round();
            if k >= 0.0 && (g.now - (t0 + k * globe::EPOCH_MYR)).abs() < 1e-6 && k as usize == snaps.len() {
                let h = g.heights();
                let q = |c: usize| &g.parcels[g.owner[c] as usize];
                let nc = g.grid.centre.len();
                snaps.push(state.map(|(p, f)| Snap {
                    p,
                    f,
                    kind: (0..nc).map(|c| u8::from(q(c).kind == Kind::Continent)).collect(),
                    h,
                    thick: (0..nc).map(|c| q(c).thick_m()).collect(),
                }));
            }
        });
        let last = snaps.last().and_then(|s| s.as_ref()).expect("the realm's parcel stands today");
        let (east, p) = (east_of(last.p), last.p);
        let north = globe::cross(p, east);
        let u = globe::norm(sub(last.f, p));
        let theta = globe::dot(u, north).atan2(globe::dot(u, east));
        let hash = globe::Hash::of(&g.grid.centre, 1.5 * spacing);
        let mut gc = GlobeCrust { seed, n, parcel, version: globe::MODEL_VERSION, digest, turn_deg: f64::NAN, kind: Vec::new(), height_m: Vec::new(), thick_m: Vec::new(), cont_h_m: Vec::new() };
        for (k, s) in snaps.iter().enumerate() {
            let s = s.as_ref().expect("the realm's parcel stands at every ground");
            // the frame at this ground: east = the carried direction turned back by theta
            let u = globe::norm(sub(s.f, s.p));
            let u = globe::norm(sub(u, [s.p[0] * globe::dot(u, s.p), s.p[1] * globe::dot(u, s.p), s.p[2] * globe::dot(u, s.p)]));
            let v = globe::cross(s.p, u);
            let (c, sn) = (theta.cos(), theta.sin());
            let e = [c * u[0] - sn * v[0], c * u[1] - sn * v[1], c * u[2] - sn * v[2]];
            let nv = [sn * u[0] + c * v[0], sn * u[1] + c * v[1], sn * u[2] + c * v[2]];
            if k == 0 {
                gc.turn_deg = globe::dot(e, east_of(s.p)).clamp(-1.0, 1.0).acos().to_degrees();
            }
            let (mut kind, mut hh, mut th, mut ch) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for j in 0..CRUST_GH {
                for i in 0..CRUST_GW {
                    let ek = f64::from(CRUST_STEP_KM) * (i as f64 + 0.5) - 0.5 * f64::from(W);
                    let nk = 0.5 * f64::from(H) - f64::from(CRUST_STEP_KM) * (j as f64 + 0.5);
                    let q = globe::norm([s.p[0] + (e[0] * ek + nv[0] * nk) / r_km, s.p[1] + (e[1] * ek + nv[1] * nk) / r_km, s.p[2] + (e[2] * ek + nv[2] * nk) / r_km]);
                    let cell = g.grid.cell_of(q);
                    kind.push(s.kind[cell]);
                    hh.push(s.h[cell]);
                    th.push(s.thick[cell]);
                    {
                        let (mut num, mut den) = (0.0, 0.0);
                        for kk in hash.within(&g.grid.centre, q, 1.5 * spacing) {
                            let kk = kk as usize;
                            if s.kind[kk] != 1 {
                                continue;
                            }
                            let d = globe::angle(g.grid.centre[kk], q) / (1.5 * spacing);
                            let w = (1.0 - d * d).max(0.0).powi(2);
                            num += w * s.h[kk];
                            den += w;
                        }
                        ch.push(if den > 0.0 { num / den } else { f64::NAN });
                    }
                }
            }
            gc.kind.push(kind);
            gc.height_m.push(hh);
            gc.thick_m.push(th);
            gc.cont_h_m.push(ch);
        }
        gc
    }

    /// The record as text (what `parse` reads).
    pub fn record_text(&self) -> String {
        let mut o = String::from("# ONE GROUND v3: the globe's crust under the realm, in the realm's frame (chem/realm_ground.rs). Made by GlobeCrust::live; do not edit.\n");
        o.push_str(&format!(
            "seed {} n {} parcel {} version {} digest {:016x} step_km {} gw {} gh {} turn_deg {:.6}\n",
            self.seed, self.n, self.parcel, self.version, self.digest, CRUST_STEP_KM, CRUST_GW, CRUST_GH, self.turn_deg
        ));
        let f = |v: f64| if v.is_finite() { format!("{v:.0}") } else { "-".to_string() };
        o.push_str("# per ground k (0 the start, k the end of epoch k-1): kind (1 continent) per raster point, row-major from the NW\n");
        for (k, v) in self.kind.iter().enumerate() {
            o.push_str(&format!("kind {k} {}\n", v.iter().map(|&x| char::from(b'0' + x)).collect::<String>()));
        }
        for (k, v) in self.height_m.iter().enumerate() {
            o.push_str(&format!("height {k} {}\n", v.iter().map(|&x| f(x)).collect::<Vec<_>>().join(" ")));
        }
        for (k, v) in self.thick_m.iter().enumerate() {
            o.push_str(&format!("thick {k} {}\n", v.iter().map(|&x| f(x)).collect::<Vec<_>>().join(" ")));
        }
        for (k, v) in self.cont_h_m.iter().enumerate() {
            o.push_str(&format!("cont_h {k} {}\n", v.iter().map(|&x| f(x)).collect::<Vec<_>>().join(" ")));
        }
        o
    }

    /// Read a record (`record_text`); None if it is not one of this raster.
    pub fn parse(text: &str) -> Option<GlobeCrust> {
        let mut lines = text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
        let head: Vec<&str> = lines.next()?.split_whitespace().collect();
        let get = |k: &str| head.iter().position(|&x| x == k).and_then(|i| head.get(i + 1)).copied();
        if get("step_km")?.parse::<i32>().ok()? != CRUST_STEP_KM || get("gw")?.parse::<usize>().ok()? != CRUST_GW || get("gh")?.parse::<usize>().ok()? != CRUST_GH {
            return None;
        }
        let mut gc = GlobeCrust {
            seed: get("seed")?.parse().ok()?,
            n: get("n")?.parse().ok()?,
            parcel: get("parcel")?.parse().ok()?,
            version: get("version")?.parse().ok()?,
            digest: u64::from_str_radix(get("digest")?, 16).ok()?,
            turn_deg: get("turn_deg")?.parse().ok()?,
            kind: Vec::new(),
            height_m: Vec::new(),
            thick_m: Vec::new(),
            cont_h_m: Vec::new(),
        };
        let nums = |w: &[&str]| -> Option<Vec<f64>> { w.iter().map(|x| if *x == "-" { Some(f64::NAN) } else { x.parse().ok() }).collect() };
        let np = CRUST_GW * CRUST_GH;
        for l in lines {
            let w: Vec<&str> = l.split_whitespace().collect();
            match *w.first()? {
                "kind" => {
                    let v: Vec<u8> = w.get(2)?.bytes().map(|b| b - b'0').collect();
                    (v.len() == np && v.iter().all(|&x| x <= 1)).then_some(())?;
                    gc.kind.push(v);
                }
                "height" => gc.height_m.push(nums(&w[2..]).filter(|v| v.len() == np)?),
                "thick" => gc.thick_m.push(nums(&w[2..]).filter(|v| v.len() == np)?),
                "cont_h" => gc.cont_h_m.push(nums(&w[2..]).filter(|v| v.len() == np)?),
                _ => return None,
            }
        }
        (gc.kind.len() == EPOCHS + 1 && gc.height_m.len() == EPOCHS + 1 && gc.thick_m.len() == EPOCHS + 1 && gc.cont_h_m.len() == EPOCHS + 1).then_some(gc)
    }

    /// Per plate of the old geology: whether the globe's present crust is continental over most of its cells on the map (None for a plate
    /// with no cell on the map).
    pub fn kind_now(&self, g: &Geology) -> Vec<Option<bool>> {
        let mut votes = vec![(0usize, 0usize); g.tect.plates.len()];
        for y in 0..H {
            for x in 0..W {
                let p = usize::from(g.tect.plate[(y * W + x) as usize]);
                if self.cont_now(x, y) {
                    votes[p].0 += 1;
                } else {
                    votes[p].1 += 1;
                }
            }
        }
        votes.iter().map(|&(c, o)| (c + o > 0).then_some(c > o)).collect()
    }
}

/// A map cell's centre in the window's frame (`Realm::steer_points`'): m east and south of the map's middle.
fn cell_xy_m(i: usize) -> (f64, f64) {
    let (x, y) = (i as i32 % W, i as i32 / W);
    ((f64::from(x) + 0.5) * 1000.0 - f64::from(W) * 500.0, (f64::from(y) + 0.5) * 1000.0 - f64::from(H) * 500.0)
}

/// THE GLOBE'S SCALE over the window: the least-squares quadratic of `v` over the points `use_` marks (None for fewer than 6 of them or a
/// non-finite value among them). The window (240 x 176 km) is narrower than the globe's cell (171 km at n = 64) and its smoothing kernel
/// (`Globe::height_at`: 1.5 cells), so what the globe resolves over it is this polynomial (judgment: the same reading as the mantle flow's field).
pub fn window_quad(pts: &[(f64, f64)], v: &[f64], use_: &[bool]) -> Option<Quad> {
    let idx: Vec<usize> = (0..pts.len()).filter(|&k| use_[k]).collect();
    if idx.len() < 6 || idx.iter().any(|&k| !v[k].is_finite()) {
        return None;
    }
    let p: Vec<(f64, f64)> = idx.iter().map(|&k| pts[k]).collect();
    let w: Vec<f64> = idx.iter().map(|&k| v[k]).collect();
    Some(quad_fit(&p, &w, &vec![1.0; idx.len()], Quad::default(), &[0, 1, 2, 3, 4, 5]))
}

/// What the globe's hold did at one ground (`Realm::hold_globe_crust`): the largest and the rms move of the continental columns' reference, m.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CrustHoldRow {
    pub t: usize,
    pub rounds: usize,
    pub moved_max_m: f64,
    pub moved_rms_m: f64,
    /// The globe's field over the continental columns, and the realm's ground's quadratic before the hold: mean, m.
    pub globe_mean_m: f64,
    pub realm_mean_m: f64,
}

impl Realm {
    /// THE GLOBE'S CRUST is on for this realm (the switch, and a kept record of its seed).
    pub fn globe_crust_on(&self) -> bool {
        self.set.globe_crust && GlobeCrust::kept_ref(self.seed).is_some()
    }

    /// THE GLOBE'S THICKNESS (`ground_next`, the switch on; it replaces ONE HISTORY's hold of the continental mean, which is its constant
    /// term): at every ground, the continental columns' ground over the sea, read at the globe's scale (its window quadratic, `window_quad`), is
    /// the globe's: the window quadratic of the globe's continental cells' own heights under the map (`GlobeCrust::cell_h_at`: each cell's
    /// isostasy of its own crust column, its thickening, rifting, the rift's heat and its erosion; the cell is the map's size, so it gives its
    /// mean); the realm keeps the relief within it. Each continental column's reference
    /// (`Column::seed_m`) moves by the two quadratics' difference, the ground and the window's sea are solved again, up to 6 rounds (stopping
    /// under 0.5 m: ONE HISTORY's rule). No rock moves: the crust the realm does not carry stands as the globe's (as ONE HISTORY's hold).
    pub(super) fn hold_globe_crust(&mut self, t_next: usize, inputs: &mut [GroundCol], gset: GroundSet, sea_add: f64, ground: &mut Ground, d: &mut Vec<f32>, sea: &mut f64) {
        let Some(gc) = GlobeCrust::kept_ref(self.seed) else { return };
        let k = t_next.min(EPOCHS);
        let n = self.cols.len();
        let cont: Vec<bool> = (0..n).map(|c| self.cols[c].crust != Crust::Ocean).collect();
        let (pts, _, _) = self.steer_points();
        let glob: Vec<f64> = (0..n).map(|c| gc.cell_h_at(k, self.cols[c].at.0, self.cols[c].at.1)).collect();
        let Some(q_g) = window_quad(&pts, &glob, &glob.iter().map(|v| v.is_finite()).collect::<Vec<_>>()) else { return };
        let steer = self.steer_on();
        let mut row = CrustHoldRow { t: t_next, ..CrustHoldRow::default() };
        let mut total = vec![0.0f64; n];
        for round in 0..6 {
            // the ground over the sea (with ONE GROUND on: without the mantle flow's term, as ONE HISTORY's hold reads it)
            let rel: Vec<f64> = (0..n).map(|c| ground.z_m[c] - *sea - if steer { self.steer_m[c] } else { 0.0 }).collect();
            let Some(q_r) = window_quad(&pts, &rel, &cont) else { return };
            if round == 0 {
                let nc = cont.iter().filter(|&&x| x).count().max(1) as f64;
                row.globe_mean_m = (0..n).filter(|&c| cont[c]).map(|c| q_g.at(pts[c].0, pts[c].1)).sum::<f64>() / nc;
                row.realm_mean_m = (0..n).filter(|&c| cont[c]).map(|c| q_r.at(pts[c].0, pts[c].1)).sum::<f64>() / nc;
            }
            let dz: Vec<f64> = (0..n).map(|c| if cont[c] { q_g.at(pts[c].0, pts[c].1) - q_r.at(pts[c].0, pts[c].1) } else { 0.0 }).collect();
            if dz.iter().fold(0.0f64, |a, v| a.max(v.abs())) < 0.5 {
                break;
            }
            row.rounds = round + 1;
            for c in 0..n {
                if cont[c] {
                    self.cols[c].seed_m += dz[c];
                    total[c] += dz[c];
                    inputs[c].z_ref_m += dz[c];
                    inputs[c].water_ref_m = (-(self.cols[c].seed_m + self.globe_off_m)).max(0.0);
                }
            }
            for _ in 0..2 {
                *ground = isostasy(inputs, &GroundSet { sea_m: *sea, ..gset });
                *d = self.datum_map(&ground.z_m);
                *sea = self.sea_for(d) + sea_add;
            }
        }
        let nc = cont.iter().filter(|&&x| x).count().max(1) as f64;
        row.moved_max_m = total.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        row.moved_rms_m = ((0..n).filter(|&c| cont[c]).map(|c| total[c] * total[c]).sum::<f64>() / nc).sqrt();
        crust_rows().lock().unwrap_or_else(|e| e.into_inner()).push((self.seed, self.set.grid_n, row));
    }
}

/// The holds' rows of every realm this process played (diagnostics only: the realm's struct is not this module's to extend): (seed, grid N, row).
pub fn crust_rows() -> &'static std::sync::Mutex<Vec<(u32, i32, CrustHoldRow)>> {
    static R: std::sync::Mutex<Vec<(u32, i32, CrustHoldRow)>> = std::sync::Mutex::new(Vec::new());
    &R
}

/// What `lay_globe_crust` changed: per plate (old kind, new kind) and the cells whose start height it set.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GlobeCrustLaid {
    pub plates: Vec<(Crust, Crust)>,
    pub cells_set: usize,
}

/// THE GLOBE'S CRUST (`Settings::globe_crust`): the old geology's plates take the globe's present kind, the seams' downgoing plate follows,
/// and a plate whose kind changed starts at the globe's height (see the section's doc). `None` (nothing changed) for a seed with no kept record.
pub fn lay_globe_crust(g: &mut Geology, above: &mut [Vec<i16>], seed: u32, set: &Settings) -> Option<GlobeCrustLaid> {
    let gc = GlobeCrust::kept(seed)?;
    let kinds = gc.kind_now(g);
    let mut laid = GlobeCrustLaid::default();
    for (p, k) in kinds.iter().enumerate() {
        let old = g.tect.plates[p].crust;
        let new = match (k, old) {
            (Some(true), Crust::Ocean) => Crust::Terrane,
            (Some(false), Crust::Craton | Crust::Terrane) => Crust::Ocean,
            _ => old,
        };
        g.tect.plates[p].crust = new;
        laid.plates.push((old, new));
    }
    // the seams: plates.rs's own rule of the downgoing plate, on the new kinds
    for s in &mut g.tect.seams {
        for age in 0..2 {
            let (ca, cb) = (g.tect.plates[usize::from(s.a)].crust, g.tect.plates[usize::from(s.b)].crust);
            s.under[age] = match (s.regime[age], ca, cb) {
                (Regime::Converge, Crust::Ocean, _) => Some(s.a),
                (Regime::Converge, _, Crust::Ocean) => Some(s.b),
                _ => None,
            };
        }
    }
    // the start ground at the globe's scale: every continental cell's height is the globe's continental field there (its window quadratic,
    // `window_quad`) plus the old map's relief within it (the old map less its own quadratic over the continental cells); a cell of a plate made
    // continent has no relief of its own in the old map (it was sea floor): the globe's field alone. A plate made sea floor starts at GDH1's
    // depth for `Settings::ocean_age_myr`.
    let floor0 = -flex::seafloor_depth_m(flex::DepthModel::Gdh1, set.ocean_age_myr);
    if let Some(a0) = above.first_mut() {
        let cont: Vec<usize> = (0..N).filter(|&i| g.tect.plates[usize::from(g.tect.plate[i])].crust != Crust::Ocean).collect();
        let pts: Vec<(f64, f64)> = cont.iter().map(|&i| cell_xy_m(i)).collect();
        let glob: Vec<f64> = cont.iter().map(|&i| gc.cell_h_at(0, i as i32 % W, i as i32 / W)).collect();
        let kept_old: Vec<bool> = cont.iter().map(|&i| laid.plates[usize::from(g.tect.plate[i])].0 != Crust::Ocean).collect();
        let old: Vec<f64> = cont.iter().map(|&i| f64::from(a0[i])).collect();
        let q_g = window_quad(&pts, &glob, &glob.iter().map(|v| v.is_finite()).collect::<Vec<_>>());
        let q_o = window_quad(&pts, &old, &kept_old);
        for (k, &i) in cont.iter().enumerate() {
            let (x, y) = pts[k];
            let within = if kept_old[k] { old[k] - q_o.as_ref().map_or(old[k], |q| q.at(x, y)) } else { 0.0 };
            if let Some(q) = &q_g {
                a0[i] = (q.at(x, y) + within).round().clamp(-30000.0, 30000.0) as i16;
                laid.cells_set += 1;
            }
        }
        for i in 0..N {
            let (old, new) = laid.plates[usize::from(g.tect.plate[i])];
            if old != new && new == Crust::Ocean {
                a0[i] = floor0.round() as i16;
                laid.cells_set += 1;
            }
        }
    }
    Some(laid)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/realm_ground__tests.rs"]
mod tests;
