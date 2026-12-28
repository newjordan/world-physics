//! What fails when the game changes the ground: structural integrity for edits, incremental and bounded.
//!
//! `settle` takes a voxel accessor (a closure over positions) and the cells the game just changed, reads the box
//! round them once, and decides, pass by pass, what falls:
//!
//! - ORPHANS: a solid not joined to the rest of the ground (the box's sides and floor stand for the ground beyond it).
//! - ROOFS AND SLABS: a solid with nothing under it (a "hanging" cell) is the underside of a slab spanning the opening below.
//!   Its span along each axis runs to the abutments (a solid with ground under it) or to a free edge. Abutments both
//!   sides on one axis: a beam, `s = 0.5 q L2 / t2` (clamped ends); on both axes: a clamped rectangular plate,
//!   `s = beta(b/a) q a2 / t2`, `beta` Roark's table (1.0: 0.3078 ... 2.0: 0.4974, infinite: 0.5); one abutment: a
//!   cantilever, `s = 3 q L2 / t2`. `q = rho g t` is the slab's own weight (plus what lies on it), `t` its thickness
//!   (the stack of solid above the cell, capped at the span: a loosened zone of one span, judgment after Terzaghi's rock-load
//!   idea), and the slab fails when `s` passes the rock mass's tensile strength (Hoek-Brown, `GSI`).
//! - PENDANTS: a cell hanging by nothing but the cell above it: its weight over its section against the tensile strength.
//! - PILLARS AND WALLS: a free-standing column carries the weight above it and the tributary share of the roofs it
//!   holds up; it crushes when that passes the rock mass's compressive strength times Obert and Duvall's shape factor
//!   `0.778 + 0.222 w/h`.
//! - LOOSE GROUND (sand, regolith, rubble) has no tensile strength: with nothing under it, it falls; beside a lower
//!   ground it slumps until its slope is its angle of repose.
//!
//! What falls lands: the rubble drops straight down to the first ground under it and heaps there, bulked (the rock's volume
//! times `Params::bulking`, its mass unchanged, its composition the rock's own), then slides down the heap's slopes to the
//! angle of repose over the real ground, never into rock and never past a ceiling. A heap that reaches a roof holds it up,
//! which is how a real collapse stops (the rubble fills the void it made). Mass is conserved to the last kilogram
//! (`Collapse::balance`): what falls = what lies in heaps + what left the box.
//!
//! Cost: the box is `(2 reach + 1)^3` cells read once (plus the load above, `cover` cells a column); a pass visits each
//! cell a few times; piles relax a few hundred sweeps at most. `Collapse::examined` and `passes` report what was done.

use std::collections::HashMap;
use std::sync::Arc;

use super::{Mechanics, Props, REPOSE_RUBBLE_DEG, RockMass};
use crate::world::makeup::CompId;
use crate::world::voxel::{Mat, is_solid};

/// A voxel position: x, y, z (z up).
pub type P3 = [i32; 3];

/// What the accessor tells about a voxel.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cell {
    pub mat: Mat,
    pub comp: CompId,
}

/// Where a roof cannot fall because the rock above the opening has formed a natural arch: a place's answer to "is this cell
/// outside the loosened zone of the opening under it?" (Protodyakonov's pressure arch, after Szechy 1970, in Garrard 1981 ch. 7:
/// the rock above an opening of span 2b stands on an arch of height b / f, and only the rock under the arch loads the roof;
/// where the cover is under 2.5 spans "arching does not occur"). A cell for which `holds` is true is not failed as a slab, an
/// overhang or a pendant roof (it hangs from the arch); orphans, crushed pillars and loose ground are not asked. `p` is a voxel
/// position of the settle's lattice and `vox_m` its edge.
pub trait Arch: Send + Sync + std::fmt::Debug {
    fn holds(&self, p: P3, vox_m: f64) -> bool;
}

/// The rules of one settle.
#[derive(Clone, Debug)]
pub struct Params {
    /// A voxel's edge, m.
    pub vox_m: f64,
    /// The world's gravity, m/s2.
    pub gravity: f64,
    /// How far from an edit the box reaches, voxels each way.
    pub reach: i32,
    /// How far above the box the load is read, voxels.
    pub cover: i32,
    /// Geological Strength Index of natural rock (Hoek): 60 blocky, 75 massive.
    pub gsi: f64,
    /// Bulking of fallen rock (volume of rubble over volume of rock).
    pub bulking: f64,
    pub max_passes: u32,
    /// The most cells a box may hold; `reach` shrinks to fit.
    pub cell_cap: usize,
    /// Natural arches over openings (`Arch`): none by default (a roof is checked as a flat slab, which is the conservative
    /// reading: the engine's behaviour for an edit made by a player is unchanged).
    pub arch: Option<Arc<dyn Arch>>,
    /// How far, in voxels, a loose surface read off whole cells may stand over the line of repose from its lower neighbour
    /// before it slumps. A column of loose cells reaches the highest cell whose middle lies under the true surface, so its top
    /// is within half a cell of that surface; two neighbours' tops differ from the true slope by at most one cell. 0 (the
    /// default) is the strict reading used for a player's edit; 1 reads a heap that was sampled onto the lattice
    /// (`world::cave_mature`) without calling its stairs a slide.
    pub loose_tol: f64,
}

impl Params {
    pub fn new(vox_m: f64, gravity: f64) -> Params {
        Params { vox_m, gravity, reach: 12, cover: 16, gsi: 65.0, bulking: super::BULKING_ROCK, max_passes: 64, cell_cap: 150_000, arch: None, loose_tol: 0.0 }
    }
}

/// Why a cell fell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Why {
    /// Cut off from the ground.
    Orphan,
    /// A roof or slab spanning too far for its thickness.
    Roof,
    /// An overhang past its reach.
    Cantilever,
    /// A cell hanging by the one above it past its tensile strength.
    Pendant,
    /// A pillar or wall crushed.
    Crush,
    /// Loose ground with nothing under it.
    Loose,
    /// Loose ground slumped to its angle of repose.
    Slump,
}

/// One voxel that fell (or slumped): where it was, what it was, its mass.
#[derive(Clone, Copy, Debug)]
pub struct Fall {
    pub at: P3,
    pub comp: CompId,
    pub mat: Mat,
    pub kg: f64,
    pub why: Why,
    /// Demand over capacity at the moment it failed (stress over strength; 0 for orphans and slumps).
    pub ratio: f64,
    /// For a roof or an overhang: the span that counted and the thickness (m); 0 for the rest.
    pub span_m: f64,
    pub thick_m: f64,
}

/// A heap: on the floor cell `at` (the first free cell above its ground), `height_m` high over that cell's column, of these
/// compositions (kilograms of each).
#[derive(Clone, Debug)]
pub struct Landing {
    pub at: P3,
    pub height_m: f64,
    pub kg: Vec<(CompId, f64)>,
}

/// What a settle found.
#[derive(Clone, Debug, Default)]
pub struct Collapse {
    pub fallen: Vec<Fall>,
    pub landed: Vec<Landing>,
    /// Mass that left the box (kg).
    pub escaped_kg: f64,
    pub passes: u32,
    /// Cells of the box read and the cells read above it for the load.
    pub examined: usize,
    pub box_lo: P3,
    pub box_hi: P3,
}

impl Collapse {
    /// Kilograms that fell, and kilograms in heaps plus escaped (they are equal).
    pub fn balance(&self) -> (f64, f64) {
        let fell: f64 = self.fallen.iter().map(|f| f.kg).sum();
        let lies: f64 = self.landed.iter().flat_map(|l| l.kg.iter()).map(|x| x.1).sum::<f64>() + self.escaped_kg;
        (fell, lies)
    }

    /// The heaps as voxels: for each cell a heap fills, its position, its composition (the largest share) and how full of
    /// rubble the cell is (0..1 of its volume).
    pub fn voxels(&self, vox_m: f64) -> Vec<(P3, CompId, f64)> {
        let mut out = Vec::new();
        for l in &self.landed {
            let Some(&(comp, _)) = l.kg.iter().max_by(|a, b| a.1.total_cmp(&b.1)) else { continue };
            let n = (l.height_m / vox_m).ceil() as i32;
            for i in 0..n {
                let fill = (l.height_m / vox_m - f64::from(i)).clamp(0.0, 1.0);
                if fill > 0.0 {
                    out.push(([l.at[0], l.at[1], l.at[2] + i], comp, fill));
                }
            }
        }
        out
    }
}

// ───────────────────────── the plates and beams ─────────────────────────

/// Roark's coefficient for a rectangular plate clamped on all four edges under a uniform load, the stress at the middle of
/// the long edge `s = beta q b2 / t2` (b the short side), by the ratio of the long side to the short
/// (engineersedge.com's copy of Roark 7th ed., Table A: 1.0 0.3078, 1.2 0.3834, 1.4 0.4356, 1.6 0.4680, 1.8 0.4872,
/// 2.0 0.4974, infinity 0.5000, which is the clamped beam's `q L2 / 2 t2`).
pub fn plate_beta(ratio: f64) -> f64 {
    const T: [(f64, f64); 7] = [(1.0, 0.3078), (1.2, 0.3834), (1.4, 0.4356), (1.6, 0.4680), (1.8, 0.4872), (2.0, 0.4974), (3.0, 0.5000)];
    let r = ratio.max(1.0);
    for w in T.windows(2) {
        if r <= w[1].0 {
            let f = (r - w[0].0) / (w[1].0 - w[0].0);
            return w[0].1 * (1.0 - f) + w[1].1 * f;
        }
    }
    0.5
}

/// How a slab is held.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hold {
    /// Clamped on both ends of one axis (a beam) of the given span.
    Beam,
    /// Clamped on all four sides.
    Plate,
    /// Held at one end only.
    Cantilever,
    /// Held by the cell above it alone.
    Pendant,
}

/// A roof checked.
#[derive(Clone, Copy, Debug)]
pub struct RoofCheck {
    pub hold: Hold,
    /// The bending (tensile) stress at the worst place, Pa, and the rock mass's tensile strength, Pa.
    pub stress: f64,
    pub strength: f64,
    /// The thickness that counted, m (the stack capped at the span).
    pub thick_eff: f64,
    /// The span that counted, m.
    pub span: f64,
}

impl RoofCheck {
    /// Strength over stress: above 1 it stands.
    pub fn factor(&self) -> f64 {
        if self.stress <= 0.0 { f64::INFINITY } else { self.strength / self.stress }
    }
}

/// The slab theory in one place: a slab of `thick_m` (the whole stack above the opening), density `rho`, over an opening
/// `span_a` by `span_b` m long (the run of hanging cells along each axis), at gravity `g`, of a rock mass with tensile
/// strength `sigma_t`. `a_held`, `b_held`: how many ends of the run on that axis are abutments (0, 1, 2). The load goes the
/// way that stresses the slab least: a beam clamped at both ends of one axis, a clamped plate on all four sides, a
/// cantilever from one abutment; with no abutment, or an overhang of one voxel (below what the lattice resolves, the corner
/// of a sloping ceiling, a corbel as deep as it is long), the cell hangs by its own weight on its section.
pub fn roof_check(rho: f64, g: f64, thick_m: f64, span_a: f64, span_b: f64, a_held: u8, b_held: u8, vox_m: f64, sigma_t: f64) -> RoofCheck {
    // stress of a mechanism of coefficient beta over span l: beta rho g l2 / t, t the stack capped at the span
    let one = |hold: Hold, beta: f64, l: f64| -> RoofCheck {
        let t = thick_m.min(l).max(vox_m.min(thick_m));
        RoofCheck { hold, stress: beta * rho * g * l * l / t, strength: sigma_t, thick_eff: t, span: l }
    };
    let mut cand: Vec<RoofCheck> = Vec::new();
    if a_held == 2 {
        cand.push(one(Hold::Beam, 0.5, span_a));
    }
    if b_held == 2 {
        cand.push(one(Hold::Beam, 0.5, span_b));
    }
    if a_held == 2 && b_held == 2 {
        let (s, lg) = if span_a <= span_b { (span_a, span_b) } else { (span_b, span_a) };
        cand.push(one(Hold::Plate, plate_beta(lg / s), s));
    }
    let pend = RoofCheck { hold: Hold::Pendant, stress: rho * g * vox_m, strength: sigma_t, thick_eff: vox_m, span: vox_m };
    for (held, span) in [(a_held, span_a), (b_held, span_b)] {
        if held >= 1 {
            cand.push(if span >= 2.0 * vox_m - 1e-9 { one(Hold::Cantilever, 3.0, span) } else { pend });
        }
    }
    cand.into_iter().min_by(|a, b| a.stress.total_cmp(&b.stress)).unwrap_or(pend)
}

/// Obert and Duvall's pillar strength factor (NIOSH IC 9526-style quote: `S = sigma_p (0.778 + 0.222 w/h)`).
pub fn pillar_factor(w_over_h: f64) -> f64 {
    0.778 + 0.222 * w_over_h
}

/// The stress round a flat elliptical opening of horizontal semi-axis `a` and vertical `b` in ground under a vertical
/// stress `sv` and horizontal `sh` (Inglis 1913): at the end of the horizontal axis (the wall) `sv (1 + 2a/b) - sh`,
/// at the top of the vertical axis (the crown) `sh (1 + 2b/a) - sv` (negative: tension). Pa.
pub fn opening_stress(a: f64, b: f64, sv: f64, sh: f64) -> (f64, f64) {
    (sv * (1.0 + 2.0 * a / b) - sh, sh * (1.0 + 2.0 * b / a) - sv)
}

// ───────────────────────── the settle ─────────────────────────

/// A heap's ingredient.
#[derive(Clone, Copy, Debug)]
struct Ent {
    comp: CompId,
    kg: f64,
    /// Mass per volume of the heap, kg/m3.
    rho: f64,
}

#[derive(Clone, Debug, Default)]
struct Pile {
    ents: Vec<Ent>,
    /// Tangent of the angle of repose (the gentlest of the ingredients').
    tan: f64,
}

impl Pile {
    fn vol(&self) -> f64 {
        self.ents.iter().map(|e| e.kg / e.rho).sum()
    }
    fn kg(&self) -> f64 {
        self.ents.iter().map(|e| e.kg).sum()
    }
    fn add(&mut self, e: Ent, tan: f64) {
        if self.ents.is_empty() {
            self.tan = tan;
        } else {
            self.tan = self.tan.min(tan);
        }
        match self.ents.iter_mut().find(|x| x.comp == e.comp && (x.rho - e.rho).abs() < 1e-9) {
            Some(x) => x.kg += e.kg,
            None => self.ents.push(e),
        }
    }
}

const DIRS8: [(i32, i32); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)];

struct Eng<'a> {
    mech: &'a Mechanics,
    p: &'a Params,
    org: P3,
    n: [i32; 3],
    cells: Vec<Cell>,
    solid: Vec<bool>,
    loose: Vec<bool>,
    /// Load and thickness above the box top, per column.
    cov_p: Vec<f64>,
    cov_t: Vec<f64>,
    rm: HashMap<CompId, RockMass>,
    piles: HashMap<(i32, i32, i32), Pile>,
    fallen: Vec<Fall>,
    escaped: f64,
    area: f64,
}

impl<'a> Eng<'a> {
    fn ix(&self, x: i32, y: i32, z: i32) -> usize {
        ((z * self.n[1] + y) * self.n[0] + x) as usize
    }
    fn inside(&self, x: i32, y: i32, z: i32) -> bool {
        x >= 0 && y >= 0 && z >= 0 && x < self.n[0] && y < self.n[1] && z < self.n[2]
    }
    fn props(&self, i: usize) -> &Props {
        self.mech.props(self.cells[i].comp)
    }
    fn rock_mass(&mut self, comp: CompId) -> RockMass {
        let gsi = self.p.gsi;
        let mech = self.mech;
        *self.rm.entry(comp).or_insert_with(|| mech.props(comp).rock_mass(gsi, 0.0))
    }
    fn is_solid_at(&self, x: i32, y: i32, z: i32) -> bool {
        if !self.inside(x, y, z) {
            // beyond the sides and the floor is the ground; above the top is the cover (nothing is asked there)
            return z < self.n[2];
        }
        self.solid[self.ix(x, y, z)]
    }

    /// The pile that holds up a cell with nothing solid under it, if one reaches it.
    fn pile_under(&self, x: i32, y: i32, z: i32) -> bool {
        let mut k = z - 1;
        while k >= 0 && !self.solid[self.ix(x, y, k)] {
            k -= 1;
        }
        let fk = k + 1;
        match self.piles.get(&(x, y, fk)) {
            Some(p) => f64::from(fk) * self.p.vox_m + p.vol() / self.area >= f64::from(z) * self.p.vox_m - 0.25 * self.p.vox_m,
            None => false,
        }
    }

    /// Whether the cell at (x, y, z) has nothing solid (or heaped) under it. The box's floor is ground.
    fn hanging(&self, x: i32, y: i32, z: i32) -> bool {
        if z == 0 {
            return false;
        }
        !self.solid[self.ix(x, y, z - 1)] && !self.pile_under(x, y, z)
    }

    // ── what the box holds above a cell ──

    /// The stack of solid cells above (and including) (x, y, z): its count within the box, whether it reaches the box top,
    /// and the weight over a unit area of the cells above this one, Pa.
    fn stack(&self, x: i32, y: i32, z: i32) -> (i32, bool, f64) {
        let mut k = z;
        let mut w = 0.0;
        while k < self.n[2] && self.solid[self.ix(x, y, k)] {
            if k > z {
                w += self.props(self.ix(x, y, k)).density * self.p.gravity * self.p.vox_m;
            }
            k += 1;
        }
        let top = k >= self.n[2];
        if top {
            w += self.cov_p[(y * self.n[0] + x) as usize];
        }
        (k - z, top, w)
    }

    // ── a pass: who fails ──

    fn failures(&mut self) -> Vec<(usize, Why, f64, f64, f64)> {
        let (nx, ny, nz) = (self.n[0], self.n[1], self.n[2]);
        let v = self.p.vox_m;
        let g = self.p.gravity;
        let mut fail: HashMap<usize, (Why, f64, f64, f64)> = HashMap::new();

        // ORPHANS: breadth-first from the ground (the box's sides, floor, and top where a cover stands on it)
        let mut seen = vec![false; self.cells.len()];
        let mut q: Vec<(i32, i32, i32)> = Vec::new();
        for z in 0..nz {
            for y in 0..ny {
                for x in 0..nx {
                    let edge = x == 0 || y == 0 || z == 0 || x == nx - 1 || y == ny - 1 || (z == nz - 1 && self.cov_t[(y * nx + x) as usize] > 0.0);
                    let i = self.ix(x, y, z);
                    if edge && self.solid[i] && !seen[i] {
                        seen[i] = true;
                        q.push((x, y, z));
                    }
                }
            }
        }
        while let Some((x, y, z)) = q.pop() {
            for (dx, dy, dz) in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)] {
                let (a, b, c) = (x + dx, y + dy, z + dz);
                if self.inside(a, b, c) {
                    let j = self.ix(a, b, c);
                    if self.solid[j] && !seen[j] {
                        seen[j] = true;
                        q.push((a, b, c));
                    }
                }
            }
        }
        for z in 0..nz {
            for y in 0..ny {
                for x in 0..nx {
                    let i = self.ix(x, y, z);
                    if self.solid[i] && !seen[i] {
                        fail.insert(i, (Why::Orphan, 0.0, 0.0, 0.0));
                    }
                }
            }
        }

        // hanging cells: loose falls; rock is a slab, an overhang or a pendant
        let cap = 64;
        for z in 1..nz {
            for y in 0..ny {
                for x in 0..nx {
                    let i = self.ix(x, y, z);
                    if !self.solid[i] || fail.contains_key(&i) || !self.hanging(x, y, z) {
                        continue;
                    }
                    if self.loose[i] {
                        fail.insert(i, (Why::Loose, 0.0, 0.0, 0.0));
                        continue;
                    }
                    // span along an axis: count the hanging rock cells through (x, y, z) (the roof may step up from one cell to
                    // the next and stays one slab), and what ends the run: a wall (an abutment) or air (a free end)
                    let run = |dx: i32, dy: i32| -> (i32, bool) {
                        let (mut a, mut b, mut zc) = (x, y, z);
                        let mut c = 0;
                        loop {
                            a += dx;
                            b += dy;
                            if c >= cap || !self.inside(a, b, zc) {
                                return (c, true);
                            }
                            let j = self.ix(a, b, zc);
                            if self.solid[j] {
                                if !self.loose[j] && self.hanging(a, b, zc) && !fail.contains_key(&j) {
                                    c += 1;
                                    continue;
                                }
                                return (c, !self.loose[j]);
                            }
                            // air at this level: the ceiling steps up here, or the slab ends
                            if zc + 1 < nz {
                                let up = self.ix(a, b, zc + 1);
                                if self.solid[up] && !self.loose[up] && self.hanging(a, b, zc + 1) && !fail.contains_key(&up) {
                                    zc += 1;
                                    c += 1;
                                    continue;
                                }
                            }
                            return (c, false);
                        }
                    };
                    let (xl, xl_ab) = run(-1, 0);
                    let (xr, xr_ab) = run(1, 0);
                    let (yl, yl_ab) = run(0, -1);
                    let (yr, yr_ab) = run(0, 1);
                    let (lx, ly) = (f64::from(xl + xr + 1) * v, f64::from(yl + yr + 1) * v);
                    let xh = u8::from(xl_ab) + u8::from(xr_ab);
                    let yh = u8::from(yl_ab) + u8::from(yr_ab);
                    let (n, top, _) = self.stack(x, y, z);
                    let mut thick = f64::from(n) * v;
                    if top {
                        thick += self.cov_t[(y * nx + x) as usize];
                    }
                    let comp = self.cells[i].comp;
                    let st = self.rock_mass(comp).sigma_t;
                    let rho = self.props(i).density;
                    let chk = roof_check(rho, g, thick, lx, ly, xh, yh, v, st);
                    if chk.stress > chk.strength && !self.arch_holds(x, y, z) {
                        fail.insert(
                            i,
                            (
                                match chk.hold {
                                    Hold::Cantilever => Why::Cantilever,
                                    Hold::Pendant => Why::Pendant,
                                    _ => Why::Roof,
                                },
                                chk.stress / chk.strength.max(1.0),
                                chk.span,
                                chk.thick_eff,
                            ),
                        );
                    }
                }
            }
        }

        // PENDANT COLUMNS: a column of rock free on all four sides hanging from the cell above its top
        for y in 0..ny {
            for x in 0..nx {
                let mut z = 1;
                while z < nz {
                    let i = self.ix(x, y, z);
                    if self.solid[i] && !self.loose[i] && !fail.contains_key(&i) && self.hanging(x, y, z) && self.all_open(x, y, z) {
                        // the column up from here while it stays free-sided
                        let mut k = z;
                        let mut w = 0.0;
                        while k < nz && self.solid[self.ix(x, y, k)] && self.all_open(x, y, k) {
                            w += self.props(self.ix(x, y, k)).density * g * v;
                            k += 1;
                        }
                        if k < nz && self.solid[self.ix(x, y, k)] {
                            let st = self.rock_mass(self.cells[self.ix(x, y, k - 1)].comp).sigma_t;
                            if w > st {
                                for kk in z..k {
                                    let j = self.ix(x, y, kk);
                                    fail.insert(j, (Why::Pendant, w / st.max(1.0), 0.0, 0.0));
                                }
                            }
                        }
                        z = k.max(z + 1);
                    } else {
                        z += 1;
                    }
                }
            }
        }

        // PILLARS AND WALLS
        for z in 0..nz {
            for y in 0..ny {
                for x in 0..nx {
                    let i = self.ix(x, y, z);
                    if !self.solid[i] || self.loose[i] || fail.contains_key(&i) || !self.any_open(x, y, z) {
                        continue;
                    }
                    // along each axis: the run of solid through the cell, whether a void ends it each side
                    let ax = |dx: i32, dy: i32| -> (f64, bool, f64) {
                        let l = self.scan(x, y, z, -dx, -dy);
                        let r = self.scan(x, y, z, dx, dy);
                        let w = f64::from(l.0 + r.0 + 1);
                        let bounded = l.1 && r.1;
                        (w, bounded, if bounded { w + f64::from(l.2 + r.2) / 2.0 } else { w })
                    };
                    let (wx, bx, tx) = ax(1, 0);
                    let (wy, by, ty) = ax(0, 1);
                    if !bx && !by {
                        continue;
                    }
                    let ratio = (if bx { tx / wx } else { 1.0 }) * (if by { ty / wy } else { 1.0 });
                    let (_, _, w_above) = self.stack(x, y, z);
                    let own = self.props(i).density * g * v;
                    let sv = (w_above + own / 2.0) * ratio;
                    let w_m = v * if bx && by {
                        wx.min(wy)
                    } else if bx {
                        wx
                    } else {
                        wy
                    };
                    // pillar height: the cells above and below that have a face on a void too
                    let mut h = 1;
                    let mut k = z + 1;
                    while k < nz && self.solid[self.ix(x, y, k)] && self.any_open(x, y, k) && h < 32 {
                        h += 1;
                        k += 1;
                    }
                    k = z - 1;
                    while k >= 0 && self.solid[self.ix(x, y, k)] && self.any_open(x, y, k) && h < 32 {
                        h += 1;
                        k -= 1;
                    }
                    let cm = self.rock_mass(self.cells[i].comp).sigma_cm;
                    let allow = cm * pillar_factor(w_m / (f64::from(h) * v));
                    if sv > allow {
                        fail.insert(i, (Why::Crush, sv / allow, 0.0, 0.0));
                    }
                }
            }
        }
        let mut out: Vec<(usize, Why, f64, f64, f64)> = fail.into_iter().map(|(i, (w, r, l, t))| (i, w, r, l, t)).collect();
        out.sort_by_key(|x| x.0);
        out
    }

    /// Whether a natural arch holds the roof cell at a local position (`Params::arch`).
    fn arch_holds(&self, x: i32, y: i32, z: i32) -> bool {
        match &self.p.arch {
            Some(a) => a.holds([self.org[0] + x, self.org[1] + y, self.org[2] + z], self.p.vox_m),
            None => false,
        }
    }

    /// Whether every one of the four lateral neighbours of a cell is free (the cell stands alone in its layer).
    fn all_open(&self, x: i32, y: i32, z: i32) -> bool {
        [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().all(|&(dx, dy)| !self.is_solid_at(x + dx, y + dy, z))
    }

    /// Whether any of the four lateral neighbours is free (the cell has a face on a void).
    fn any_open(&self, x: i32, y: i32, z: i32) -> bool {
        [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|&(dx, dy)| !self.is_solid_at(x + dx, y + dy, z))
    }

    /// Along an axis from a solid cell: how many solid cells follow, whether a void ends them (inside the box), and how
    /// wide that void is (capped).
    fn scan(&self, x: i32, y: i32, z: i32, dx: i32, dy: i32) -> (i32, bool, i32) {
        let cap = 16;
        let (mut a, mut b) = (x, y);
        let mut c = 0;
        loop {
            a += dx;
            b += dy;
            if c >= cap || !self.inside(a, b, z) {
                return (c, false, 0);
            }
            if self.solid[self.ix(a, b, z)] {
                c += 1;
                continue;
            }
            let mut void = 1;
            let (mut a2, mut b2) = (a + dx, b + dy);
            while void < cap && self.inside(a2, b2, z) && !self.solid[self.ix(a2, b2, z)] {
                void += 1;
                a2 += dx;
                b2 += dy;
            }
            return (c, true, void);
        }
    }

    // ── removing cells and landing them ──

    fn local(&self, i: usize) -> (i32, i32, i32) {
        let nx = self.n[0] as usize;
        let ny = self.n[1] as usize;
        ((i % nx) as i32, ((i / nx) % ny) as i32, (i / (nx * ny)) as i32)
    }

    /// The floor under (x, y, z): the index of the first free cell above the first ground below, or None if the column is
    /// open to the box's floor (the heap leaves the box).
    fn floor_under(&self, x: i32, y: i32, z: i32) -> Option<i32> {
        let mut k = z - 1;
        while k >= 0 {
            if self.solid[self.ix(x, y, k)] {
                return Some(k + 1);
            }
            k -= 1;
        }
        None
    }

    fn land(&mut self, x: i32, y: i32, z: i32, comp: CompId, kg: f64, rho: f64, tan: f64) {
        match self.floor_under(x, y, z) {
            Some(fk) => self.piles.entry((x, y, fk)).or_default().add(Ent { comp, kg, rho }, tan),
            None => self.escaped += kg,
        }
    }

    fn remove(&mut self, fails: &[(usize, Why, f64, f64, f64)]) -> Vec<(i32, i32)> {
        // free every failing cell first, then land each
        let mut info: Vec<(i32, i32, i32, CompId, f64, f64, f64)> = Vec::new();
        let mut cols: Vec<(i32, i32)> = Vec::new();
        for &(i, why, ratio, span_m, thick_m) in fails {
            let (x, y, z) = self.local(i);
            let c = self.cells[i];
            let pr = self.mech.props(c.comp);
            let kg = pr.density * self.p.vox_m.powi(3);
            let loose = self.loose[i];
            let (rho, tan) = if loose {
                (pr.density, pr.loose.map(|l| l.repose_deg).unwrap_or(REPOSE_RUBBLE_DEG).to_radians().tan())
            } else {
                (pr.density / self.p.bulking, REPOSE_RUBBLE_DEG.to_radians().tan())
            };
            self.fallen.push(Fall { at: [self.org[0] + x, self.org[1] + y, self.org[2] + z], comp: c.comp, mat: c.mat, kg, why, ratio, span_m, thick_m });
            self.solid[i] = false;
            self.loose[i] = false;
            info.push((x, y, z, c.comp, kg, rho, tan));
            cols.push((x, y));
        }
        for (x, y, z, comp, kg, rho, tan) in info {
            self.land(x, y, z, comp, kg, rho, tan);
        }
        cols.sort_unstable();
        cols.dedup();
        cols
    }

    // ── loose ground that stands steeper than its repose beside ground that was taken ──

    /// For the columns just changed: the loose cells of their neighbours (and of themselves) that stand above the line of
    /// repose from a lower neighbouring column's surface are made movable (they join the heaps). Repeats while new columns
    /// are disturbed.
    fn slump_existing(&mut self, touched: Vec<(i32, i32)>) {
        let mut work = touched;
        let mut rounds = 0;
        while !work.is_empty() && rounds < 60 {
            rounds += 1;
            let mut next: Vec<(i32, i32)> = Vec::new();
            for &(tx, ty) in &work {
                for &(dx, dy) in &DIRS8 {
                    let (cx, cy) = (tx + dx, ty + dy);
                    if cx < 0 || cy < 0 || cx >= self.n[0] || cy >= self.n[1] {
                        continue;
                    }
                    let d = self.p.vox_m * if dx != 0 && dy != 0 { std::f64::consts::SQRT_2 } else { 1.0 };
                    // the neighbour's loose cells above the changed column's surface, and the changed column's own above its neighbour's
                    if self.try_slump(cx, cy, tx, ty, d) {
                        next.push((cx, cy));
                    }
                    if self.try_slump(tx, ty, cx, cy, d) {
                        next.push((tx, ty));
                    }
                }
            }
            next.sort_unstable();
            next.dedup();
            // heaps made this round relax before the next round looks at the new surfaces
            self.relax(60);
            work = next;
        }
    }

    /// The loose column (cx, cy) beside the lower column (tx, ty), a horizontal `d` apart: its top loose cells above the
    /// line of repose from the lower one's surface join a heap. True if any did.
    fn try_slump(&mut self, cx: i32, cy: i32, tx: i32, ty: i32, d: f64) -> bool {
        let v = self.p.vox_m;
        // the column's highest solid cell, if loose
        let mut zt = self.n[2] - 1;
        while zt >= 0 && !self.solid[self.ix(cx, cy, zt)] {
            zt -= 1;
        }
        if zt < 0 || !self.loose[self.ix(cx, cy, zt)] || self.solid[self.ix(tx, ty, zt)] {
            return false;
        }
        // the lower column's surface under that height
        let mut k = zt;
        while k >= 0 && !self.solid[self.ix(tx, ty, k)] {
            k -= 1;
        }
        let surf_t = f64::from(k + 1) * v + self.piles.get(&(tx, ty, k + 1)).map(|p| p.vol() / self.area).unwrap_or(0.0);
        let top = f64::from(zt + 1) * v + self.piles.get(&(cx, cy, zt + 1)).map(|p| p.vol() / self.area).unwrap_or(0.0);
        let comp = self.cells[self.ix(cx, cy, zt)].comp;
        let tan = self.mech.props(comp).loose.map(|l| l.repose_deg).unwrap_or(REPOSE_RUBBLE_DEG).to_radians().tan();
        if top - surf_t <= tan * d + self.p.loose_tol * v + 1e-9 {
            return false;
        }
        let first = (((surf_t + tan * d) / v).floor() as i32).max(0);
        let mut zz = zt;
        let mut conv: Vec<(CompId, f64, f64, f64)> = Vec::new();
        while zz >= first && zz >= 0 {
            let i = self.ix(cx, cy, zz);
            if !(self.solid[i] && self.loose[i]) {
                break;
            }
            let c = self.cells[i];
            let pr = self.mech.props(c.comp);
            let kg = pr.density * v.powi(3);
            let tan_c = pr.loose.map(|l| l.repose_deg).unwrap_or(REPOSE_RUBBLE_DEG).to_radians().tan();
            self.fallen.push(Fall {
                at: [self.org[0] + cx, self.org[1] + cy, self.org[2] + zz],
                comp: c.comp,
                mat: c.mat,
                kg,
                why: Why::Slump,
                ratio: 0.0,
                span_m: 0.0,
                thick_m: 0.0,
            });
            self.solid[i] = false;
            self.loose[i] = false;
            conv.push((c.comp, kg, pr.density, tan_c));
            zz -= 1;
        }
        // the heap sits on the ground the converted cells stood on
        let moved = !conv.is_empty();
        for (comp, kg, rho, tan_c) in conv {
            self.piles.entry((cx, cy, zz + 1)).or_default().add(Ent { comp, kg, rho }, tan_c);
        }
        moved
    }

    // ── heaps sliding to their angle of repose ──

    fn ceiling_m(&self, x: i32, y: i32, fk: i32) -> f64 {
        let mut k = fk;
        while k < self.n[2] {
            if self.solid[self.ix(x, y, k)] {
                return f64::from(k) * self.p.vox_m;
            }
            k += 1;
        }
        f64::INFINITY
    }

    fn relax(&mut self, max_iter: usize) {
        let v = self.p.vox_m;
        for _ in 0..max_iter {
            let mut keys: Vec<(i32, i32, i32)> = self.piles.keys().copied().collect();
            keys.sort_unstable();
            let mut worst = 0.0f64;
            for key in keys {
                let (x, y, fk) = key;
                for &(dx, dy) in &DIRS8 {
                    let src = match self.piles.get(&key) {
                        Some(p) if p.vol() > 1e-12 => p,
                        _ => break,
                    };
                    let h = src.vol() / self.area;
                    let tan = src.tan;
                    let s = f64::from(fk) * v + h;
                    let d = v * if dx != 0 && dy != 0 { std::f64::consts::SQRT_2 } else { 1.0 };
                    let (nx2, ny2) = (x + dx, y + dy);
                    // the neighbour's ground under the surface of this heap
                    // the box's sides are ground beyond it: a heap does not spill out over them
                    let (fk2, outside) = if nx2 < 0 || ny2 < 0 || nx2 >= self.n[0] || ny2 >= self.n[1] {
                        continue;
                    } else {
                        let zi = ((s / v - 1e-9).floor() as i32).clamp(0, self.n[2] - 1);
                        if self.solid[self.ix(nx2, ny2, zi)] && s / v < f64::from(self.n[2]) {
                            continue;
                        }
                        let mut k = zi;
                        while k >= 0 && !self.solid[self.ix(nx2, ny2, k)] {
                            k -= 1;
                        }
                        (k + 1, false)
                    };
                    let (s2, cap2) = if outside {
                        (f64::from(fk2) * v, f64::INFINITY)
                    } else {
                        let h2 = self.piles.get(&(nx2, ny2, fk2)).map(|p| p.vol() / self.area).unwrap_or(0.0);
                        let ceil2 = self.ceiling_m(nx2, ny2, fk2);
                        (f64::from(fk2) * v + h2, ceil2 - f64::from(fk2) * v - h2)
                    };
                    let ds = s - s2;
                    let allowed = tan * d;
                    if ds > allowed + 1e-9 {
                        let t = ((ds - allowed) / 2.0).min(h).min(cap2.max(0.0));
                        if t > 1e-12 {
                            self.move_height(key, (nx2, ny2, fk2), t, outside, h, tan);
                            worst = worst.max(t);
                        }
                    }
                }
                // a heap that fills past its ceiling pushes the rest to the lowest neighbour with room
                self.overflow(key);
            }
            if worst < 1e-4 {
                break;
            }
        }
        // drop empty heaps
        self.piles.retain(|_, p| p.vol() > 1e-9 * self.area);
    }

    fn move_height(&mut self, from: (i32, i32, i32), to: (i32, i32, i32), t: f64, outside: bool, h: f64, tan: f64) {
        let f = (t / h).min(1.0);
        let src = match self.piles.get_mut(&from) {
            Some(p) => p,
            None => return,
        };
        let mut moved: Vec<Ent> = Vec::new();
        for e in src.ents.iter_mut() {
            let m = e.kg * f;
            e.kg -= m;
            moved.push(Ent { comp: e.comp, kg: m, rho: e.rho });
        }
        src.ents.retain(|e| e.kg > 1e-12);
        if outside {
            self.escaped += moved.iter().map(|e| e.kg).sum::<f64>();
            return;
        }
        let dst = self.piles.entry(to).or_default();
        for e in moved {
            dst.add(e, tan);
        }
    }

    fn overflow(&mut self, key: (i32, i32, i32)) {
        let v = self.p.vox_m;
        let (x, y, fk) = key;
        let (h, tan) = match self.piles.get(&key) {
            Some(p) => (p.vol() / self.area, p.tan),
            None => return,
        };
        let cap = self.ceiling_m(x, y, fk) - f64::from(fk) * v;
        if h <= cap + 1e-9 {
            return;
        }
        let mut best: Option<((i32, i32, i32), f64, f64)> = None;
        for &(dx, dy) in &DIRS8 {
            let (a, b) = (x + dx, y + dy);
            if a < 0 || b < 0 || a >= self.n[0] || b >= self.n[1] {
                continue;
            }
            let zi = (fk).clamp(0, self.n[2] - 1);
            if self.solid[self.ix(a, b, zi)] {
                continue;
            }
            let mut k = zi;
            while k >= 0 && !self.solid[self.ix(a, b, k)] {
                k -= 1;
            }
            let fk2 = k + 1;
            let h2 = self.piles.get(&(a, b, fk2)).map(|p| p.vol() / self.area).unwrap_or(0.0);
            let room = self.ceiling_m(a, b, fk2) - f64::from(fk2) * v - h2;
            let s2 = f64::from(fk2) * v + h2;
            if room > 1e-9 && best.map(|bb| s2 < bb.1).unwrap_or(true) {
                best = Some(((a, b, fk2), s2, room));
            }
        }
        if let Some((to, _, room)) = best {
            let t = (h - cap).min(room);
            self.move_height(key, to, t, false, h, tan);
        }
    }
}

/// Settle the ground after an edit: read the box round `edits` through `get`, find what fails, drop it, heap it.
///
/// `get` answers any voxel position with its material and composition (water and air are non-solid by `Mat`); it is
/// called once for each cell of the box and for the cells above its columns. `edits` are the cells the game changed
/// (removed or added); they are the box's centres.
pub fn settle<F: FnMut(P3) -> Cell>(mech: &Mechanics, mut get: F, edits: &[P3], p: &Params) -> Collapse {
    if edits.is_empty() {
        return Collapse::default();
    }
    let mut reach = p.reach.max(2);
    let (mut lo, mut hi);
    loop {
        lo = [i32::MAX; 3];
        hi = [i32::MIN; 3];
        for e in edits {
            for a in 0..3 {
                lo[a] = lo[a].min(e[a] - reach);
                hi[a] = hi[a].max(e[a] + reach);
            }
        }
        let cells = (0..3).map(|a| (hi[a] - lo[a] + 1) as usize).product::<usize>();
        if cells <= p.cell_cap || reach <= 2 {
            break;
        }
        reach -= 1;
    }
    let n = [hi[0] - lo[0] + 1, hi[1] - lo[1] + 1, hi[2] - lo[2] + 1];
    let total = (n[0] * n[1] * n[2]) as usize;
    let mut cells = Vec::with_capacity(total);
    let mut solid = Vec::with_capacity(total);
    let mut loose = Vec::with_capacity(total);
    for z in 0..n[2] {
        for y in 0..n[1] {
            for x in 0..n[0] {
                let c = get([lo[0] + x, lo[1] + y, lo[2] + z]);
                let s = is_solid(c.mat);
                let l = s && mech.props(c.comp).loose.is_some();
                cells.push(c);
                solid.push(s);
                loose.push(l);
            }
        }
    }
    // the load above the box: where a column's top cell is solid, read upward while it stays solid
    let mut cov_p = vec![0.0; (n[0] * n[1]) as usize];
    let mut cov_t = vec![0.0; (n[0] * n[1]) as usize];
    let mut read_above = 0usize;
    for y in 0..n[1] {
        for x in 0..n[0] {
            let top = ((n[2] - 1) * n[1] + y) * n[0] + x;
            if !solid[top as usize] {
                continue;
            }
            for k in 1..=p.cover {
                let c = get([lo[0] + x, lo[1] + y, hi[2] + k]);
                read_above += 1;
                if !is_solid(c.mat) {
                    break;
                }
                cov_p[(y * n[0] + x) as usize] += mech.props(c.comp).density * p.gravity * p.vox_m;
                cov_t[(y * n[0] + x) as usize] += p.vox_m;
            }
        }
    }
    let mut e = Eng {
        mech,
        p,
        org: lo,
        n,
        cells,
        solid,
        loose,
        cov_p,
        cov_t,
        rm: HashMap::new(),
        piles: HashMap::new(),
        fallen: Vec::new(),
        escaped: 0.0,
        area: p.vox_m * p.vox_m,
    };
    let mut touched: Vec<(i32, i32)> = edits.iter().filter(|c| (0..3).all(|a| c[a] >= lo[a] && c[a] <= hi[a])).map(|c| (c[0] - lo[0], c[1] - lo[1])).collect();
    touched.sort_unstable();
    touched.dedup();
    let mut passes = 0;
    while passes < p.max_passes {
        passes += 1;
        e.slump_existing(touched);
        e.relax(400);
        let fails = e.failures();
        if fails.is_empty() {
            break;
        }
        touched = e.remove(&fails);
    }
    e.relax(600);
    let mut landed: Vec<Landing> = e
        .piles
        .iter()
        .map(|(&(x, y, fk), p)| Landing {
            at: [lo[0] + x, lo[1] + y, lo[2] + fk],
            height_m: p.vol() / e.area,
            kg: p.ents.iter().map(|en| (en.comp, en.kg)).collect(),
        })
        .collect();
    landed.sort_by_key(|l| (l.at[2], l.at[1], l.at[0]));
    let _ = e.piles.values().map(|p| p.kg()).sum::<f64>();
    Collapse { fallen: e.fallen, landed, escaped_kg: e.escaped, passes, examined: total + read_above, box_lo: lo, box_hi: hi }
}
